"""End-to-end tests for :func:`karyoscope.core.build.build_database`.

These invoke the real ``hks`` binary and are skipped when it is not on PATH.
The genome is intentionally tiny and ``s`` small so construction is fast.
"""

from __future__ import annotations

import logging
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from karyoscope.core.build import _prepare_feature_set, build_database
from karyoscope.core.buildspec import BuildSpec, FeatureSetSpec
from karyoscope.core.io.hks import run_hks_lookup
from karyoscope.exceptions import BuildError
from karyoscope.manifest import validate_database_layout

requires_hks = pytest.mark.skipif(shutil.which("hks") is None, reason="hks binary not on PATH")


@pytest.fixture
def tiny_inputs(tmp_path: Path) -> dict:
    rng = random.Random(7)
    chr1 = "".join(rng.choice("ACGT") for _ in range(600))
    chr2 = "".join(rng.choice("ACGT") for _ in range(400))
    genome = tmp_path / "genome.fa"
    genome.write_text(f">chr1\n{chr1}\n>chr2\n{chr2}\n")

    repeat_bed = tmp_path / "repeat.bed"
    repeat_bed.write_text(
        "chr1\t0\t150\tLINE\n"
        "chr1\t100\t250\tSINE\n"  # overlaps LINE
        "chr1\t400\t500\tLINE\n"
        "chr2\t50\t200\tSINE\n"
    )
    priority = tmp_path / "repeat.priority.txt"
    priority.write_text("LINE 1 categorized\nSINE 2 categorized\nnonrepeat 3 categorized\n")

    gene_bed = tmp_path / "gene.bed"
    gene_bed.write_text("chr1\t0\t300\texon\nchr1\t300\t600\tintron\nchr2\t0\t400\texon\n")
    return {
        "genome": genome,
        "repeat_bed": repeat_bed,
        "priority": priority,
        "gene_bed": gene_bed,
    }


@requires_hks
def test_build_database_end_to_end(tmp_path: Path, tiny_inputs: dict) -> None:
    spec = BuildSpec(
        id="HKS_tiny",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        s=11,
        threads=2,
        mem_gigas=2,
        feature_sets=[
            FeatureSetSpec(
                name="repeat",
                bed=tiny_inputs["repeat_bed"],
                background="nonrepeat",
                priority=tiny_inputs["priority"],
            ),
            FeatureSetSpec(name="gene", bed=tiny_inputs["gene_bed"]),
        ],
    )
    db_root = tmp_path / "db"

    result = build_database(spec, db_root, register=True, force=True)

    db_dir = db_root / "HKS_tiny"
    assert result.db_dir == db_dir.resolve()
    assert result.registered

    # Layout is well-formed and features.tsv is correctly absent.
    manifest = validate_database_layout(db_dir)
    assert manifest.features is None
    assert manifest.feature_sets == ["repeat", "gene"]

    # Expected artifacts exist; the working dir was cleaned up.
    for rel in (
        "manifest.yaml",
        "hierarchy.tsv",
        "colors.tsv",
        "index/features.hksb",
        "index/features.repeat.hksf",
        "index/features.repeat.hierarchy.txt",
        "index/features.gene.hksf",
        "index/features.gene.hierarchy.txt",
    ):
        assert (db_dir / rel).is_file(), rel
    assert not (db_dir / "_build_work").exists()

    # Modes: repeat has a priority file -> priority; gene defaults to fixed.
    modes = {fr.name: fr.mode for fr in result.feature_sets}
    assert modes == {"repeat": "priority", "gene": "fixed"}
    # Gap-fill created the background leaf where the repeat BED left gaps.
    assert "nonrepeat" in dict((fr.name, fr) for fr in result.feature_sets)["repeat"].leaves

    # The index is queryable: annotate the genome and confirm priority resolution.
    out_tsv = tmp_path / "lookup.tsv"
    run_hks_lookup(
        base_path=db_dir / "index/features.hksb",
        feature_set_file=db_dir / "index/features.repeat.hksf",
        k=11,
        input_path=tiny_inputs["genome"],
        output_path=out_tsv,
        report_query_names=True,
        capture=True,
    )
    text = out_tsv.read_text()
    assert "LINE" in text and "SINE" in text and "nonrepeat" in text
    # No k-mer should be a miss: the base index was built from this genome.
    assert "\tnone\n" not in text


@requires_hks
def test_build_variable_k_from_bed_supports_multi_k_query(
    tmp_path: Path, tiny_inputs: dict
) -> None:
    """A variable-k build from mode-A BED input is queryable at k < s.

    This is the whole point of variable-k: one index answers a k-sweep. It works
    for BED input because the base is built from the generated per-feature FASTAs
    (so every feature run starts at a sequence start with a dummy node).
    """
    spec = BuildSpec(
        id="HKS_vk",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        s=11,
        threads=2,
        mem_gigas=2,
        feature_sets=[FeatureSetSpec(name="gene", bed=tiny_inputs["gene_bed"], variable_k=True)],
    )
    db_root = tmp_path / "db"
    result = build_database(spec, db_root, register=True, force=True)
    assert result.feature_sets[0].mode == "variable-k"

    db_dir = db_root / "HKS_vk"
    manifest = validate_database_layout(db_dir)
    assert manifest.kmer.type == "variable"

    # Query the same index at k = s and at k < s; both must succeed and label.
    for k in (11, 7):
        out_tsv = tmp_path / f"lookup_k{k}.tsv"
        run_hks_lookup(
            base_path=db_dir / "index/features.hksb",
            feature_set_file=db_dir / "index/features.gene.hksf",
            k=k,
            input_path=tiny_inputs["genome"],
            output_path=out_tsv,
            report_query_names=True,
            capture=True,
        )
        text = out_tsv.read_text()
        assert "exon" in text and "intron" in text, f"k={k}: {text[:200]}"


@requires_hks
def test_annotate_k_sweep_on_variable_k_index(tmp_path: Path, tiny_inputs: dict) -> None:
    """`annotate(k=...)` runs a k-sweep on a variable-k index and tags outputs."""
    from karyoscope.core.annotate import annotate
    from karyoscope.exceptions import KaryoscopeError

    spec = BuildSpec(
        id="HKS_vk",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        s=11,
        threads=2,
        mem_gigas=2,
        feature_sets=[FeatureSetSpec(name="gene", bed=tiny_inputs["gene_bed"], variable_k=True)],
    )
    db_root = tmp_path / "db"
    build_database(spec, db_root, register=True, force=True)

    out = tmp_path / "sweep"
    for query_k in (11, 7):
        annotate(
            input_path=tiny_inputs["genome"],
            output_dir=out,
            db_root=db_root,
            db_id="HKS_vk",
            feature_sets=["gene"],
            smooth=False,
            bgzip=False,
            k=query_k,
        )
        tagged = out / f"genome.HKS_vk.k{query_k}.gene.presmoothed.bed"
        assert tagged.is_file(), f"missing {tagged}"
        assert "exon" in tagged.read_text()

    # A k above the index maximum is rejected.
    with pytest.raises(KaryoscopeError, match="exceeds"):
        annotate(
            input_path=tiny_inputs["genome"],
            output_dir=out,
            db_root=db_root,
            db_id="HKS_vk",
            feature_sets=["gene"],
            smooth=False,
            bgzip=False,
            k=99,
        )


@requires_hks
def test_build_refuses_existing_dir_without_force(tmp_path: Path, tiny_inputs: dict) -> None:
    from karyoscope.exceptions import BuildError

    spec = BuildSpec(
        id="HKS_tiny",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        s=11,
        threads=2,
        mem_gigas=2,
        feature_sets=[FeatureSetSpec(name="gene", bed=tiny_inputs["gene_bed"])],
    )
    db_root = tmp_path / "db"
    build_database(spec, db_root, register=False, force=False)
    with pytest.raises(BuildError, match="already exists"):
        build_database(spec, db_root, register=False, force=False)


@requires_hks
def test_failed_build_removes_the_partial_database(tmp_path: Path, tiny_inputs: dict) -> None:
    """A failed build must not block the re-run.

    It used to leave an unusable half-database behind, so the obvious next
    move -- fix the input, run the same command again -- hit "database
    directory already exists ... Pass --force", about a directory that never
    held a working database.
    """
    db_root = tmp_path / "db"
    # Siblings whose priorities are neither all-equal nor all-distinct: an
    # HKS constraint, checked during preparation.
    bad_priority = tmp_path / "bad.priority.txt"
    bad_priority.write_text("LINE 1 categorized\nSINE 1 categorized\nnonrepeat 2 categorized\n")
    spec = BuildSpec.from_flags(
        db_id="HKS_fail",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        priorities={"repeat": bad_priority},
        s=11,
    )
    with pytest.raises(BuildError):
        build_database(spec, db_root, register=False)
    assert not (db_root / "HKS_fail").exists()

    # The re-run with a valid spec now succeeds without --force.
    good = BuildSpec.from_flags(
        db_id="HKS_fail",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        s=11,
    )
    result = build_database(good, db_root, register=False)
    assert result.db_dir.is_dir()
    validate_database_layout(result.db_dir)


@requires_hks
def test_keep_intermediates_preserves_a_failed_build(tmp_path: Path, tiny_inputs: dict) -> None:
    # The escape hatch for inspecting a build that failed late.
    db_root = tmp_path / "db"
    bad_priority = tmp_path / "bad.priority.txt"
    bad_priority.write_text("LINE 1 categorized\nSINE 1 categorized\nnonrepeat 2 categorized\n")
    spec = BuildSpec.from_flags(
        db_id="HKS_keep",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        priorities={"repeat": bad_priority},
        s=11,
    )
    with pytest.raises(BuildError):
        build_database(spec, db_root, register=False, keep_intermediates=True)
    assert (db_root / "HKS_keep").is_dir()


def _prepare(spec, tmp_path):
    """Run just the per-feature-set preparation, without hks or samtools.

    The priority checks live here, ahead of any HKS call, so testing at this
    level keeps them covered on a machine that has neither tool — which is every
    CI runner. Gap-fill would shell out to `samtools faidx`, so the `.fai` is
    written directly instead.
    """
    fai = Path(str(spec.sequence) + ".fai")
    if not fai.is_file():
        offset = 0
        rows = []
        for block in spec.sequence.read_text().split(">")[1:]:
            head, _, seq = block.partition("\n")
            seq = seq.replace("\n", "")
            offset += len(head) + 2
            rows.append(f"{head.split()[0]}\t{len(seq)}\t{offset}\t{len(seq)}\t{len(seq) + 1}")
            offset += len(seq) + 1
        fai.write_text("\n".join(rows) + "\n")
    work = tmp_path / "work"
    work.mkdir(exist_ok=True)
    return _prepare_feature_set(spec.feature_sets[0], spec=spec, index_dir=work, work_dir=work)


def test_priority_file_must_name_every_node(tmp_path: Path, tiny_inputs: dict) -> None:
    """An unlisted node would take priority 0 -- the BEST priority -- and win.

    The node most easily forgotten is the gap-fill leaf, because `build` adds it
    to the hierarchy itself and so it never appears in a hand-written hierarchy
    file. Left unlisted it outranks every real feature.
    """
    prio = tmp_path / "missing_background.priority.txt"
    prio.write_text("LINE 1 categorized\nSINE 2 categorized\n")  # no `nonrepeat`
    spec = BuildSpec.from_flags(
        db_id="HKS_missing_prio",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        priorities={"repeat": prio},
        s=11,
    )
    with pytest.raises(BuildError) as excinfo:
        _prepare(spec, tmp_path)
    message = str(excinfo.value)
    assert "background" in message
    assert "gap-fill" in message


def test_priority_file_need_not_name_the_root(tmp_path: Path, tiny_inputs: dict) -> None:
    """`categorized` is never a child, so its priority is never compared."""
    prio = tmp_path / "complete.priority.txt"
    prio.write_text("LINE 1 categorized\nSINE 2 categorized\nbackground 3 categorized\n")
    spec = BuildSpec.from_flags(
        db_id="HKS_root_exempt",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        priorities={"repeat": prio},
        s=11,
    )
    prepared = _prepare(spec, tmp_path)
    assert prepared.priorities_path is not None


def test_flatten_order_is_not_held_to_the_sibling_rule(tmp_path: Path, tiny_inputs: dict) -> None:
    """It never reaches HKS; its values only sort labels before k-mer extraction.

    A mixed sibling group would be rejected in a `priority:` file, where `plca`
    needs it to stay associative.
    """
    order = tmp_path / "order.txt"
    order.write_text("LINE 1 categorized\nSINE 1 categorized\nnonrepeat 2 categorized\n")
    spec = BuildSpec.from_flags(
        db_id="HKS_flat_order",
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        flatten_orders={"repeat": order},
        s=11,
    )
    prepared = _prepare(spec, tmp_path)
    assert prepared.priorities_path is None  # no priority file -> no HKS priorities


# --- single-child hierarchy nodes ------------------------------------------


def _hierarchy_spec(
    tmp_path: Path,
    tiny_inputs: dict,
    db_id: str,
    edges: str,
    *,
    priority: str | None = None,
    collapse: bool = False,
) -> BuildSpec:
    hierarchy = tmp_path / f"{db_id}.hierarchy.txt"
    hierarchy.write_text(edges)
    priorities = {}
    if priority is not None:
        priority_file = tmp_path / f"{db_id}.priority.txt"
        priority_file.write_text(priority)
        priorities = {"repeat": priority_file}
    return BuildSpec.from_flags(
        db_id=db_id,
        version="1.0.0",
        sequence=tiny_inputs["genome"],
        feature_beds={"repeat": tiny_inputs["repeat_bed"]},
        hierarchies={"repeat": hierarchy},
        priorities=priorities,
        collapse_single_child=collapse,
        s=11,
    )


#: `Transposon` has the single child `LINE` and is not a BED label.
_SINGLE_CHILD_EDGES = "LINE Transposon\nTransposon categorized\nSINE categorized\n"
#: `SINE` has the single child `LINE` but is a BED label, so it has sequence.
_LABELLED_PARENT_EDGES = "LINE SINE\nSINE categorized\n"
#: Priorities for `_SINGLE_CHILD_EDGES`. `LINE` beats `SINE` only through
#: `Transposon`: the two are compared as children of `categorized`, 1 against 2.
#: `LINE`'s own 5 would lose.
_SINGLE_CHILD_PRIORITIES = "LINE 5\nTransposon 1\nSINE 2\nbackground 3\n"


def _single_child_warnings(caplog: pytest.LogCaptureFixture) -> list[str]:
    return [r.getMessage() for r in caplog.records if "exactly one child" in r.getMessage()]


def test_single_child_node_without_sequence_warns(
    tmp_path: Path, tiny_inputs: dict, caplog: pytest.LogCaptureFixture
) -> None:
    spec = _hierarchy_spec(tmp_path, tiny_inputs, "HKS_single_child", _SINGLE_CHILD_EDGES)
    with caplog.at_level(logging.WARNING, logger="karyoscope.core.build"):
        prepared = _prepare(spec, tmp_path)
    (message,) = _single_child_warnings(caplog)
    assert "feature set 'repeat'" in message
    assert "1 hierarchy node will be assigned 0 k-mers" in message
    assert "include the corresponding label:" in message
    assert "This node is not assigned any sequence and has exactly one child" in message
    assert "Transposon (only child: LINE)" in message
    assert "--collapse-single-child" in message
    assert "collapse_single_child: true" in message
    # A warning only: the node stays in the hierarchy.
    assert ("Transposon", "categorized") in prepared.edges
    assert prepared.collapsed == []


def test_single_child_node_with_its_own_sequence_does_not_warn(
    tmp_path: Path, tiny_inputs: dict, caplog: pytest.LogCaptureFixture
) -> None:
    spec = _hierarchy_spec(tmp_path, tiny_inputs, "HKS_labelled_parent", _LABELLED_PARENT_EDGES)
    with caplog.at_level(logging.WARNING, logger="karyoscope.core.build"):
        _prepare(spec, tmp_path)
    assert _single_child_warnings(caplog) == []


def test_single_child_root_does_not_warn(
    tmp_path: Path, tiny_inputs: dict, caplog: pytest.LogCaptureFixture
) -> None:
    """The root is required, so there is nothing to remove.

    Naming the background under `Genome` leaves `categorized` with one child.
    """
    spec = _hierarchy_spec(
        tmp_path,
        tiny_inputs,
        "HKS_single_child_root",
        "LINE Genome\nSINE Genome\nbackground Genome\nGenome categorized\n",
    )
    with caplog.at_level(logging.WARNING, logger="karyoscope.core.build"):
        _prepare(spec, tmp_path)
    assert _single_child_warnings(caplog) == []


def test_single_child_warning_lists_at_most_twenty_nodes(
    tmp_path: Path, tiny_inputs: dict, caplog: pytest.LogCaptureFixture
) -> None:
    chain = "".join(f"N{i} N{i + 1}\n" for i in range(25))  # N1..N25: one child each
    spec = _hierarchy_spec(
        tmp_path,
        tiny_inputs,
        "HKS_long_chain",
        "LINE N0\n" + chain + "N25 categorized\nSINE categorized\n",
    )
    with caplog.at_level(logging.WARNING, logger="karyoscope.core.build"):
        _prepare(spec, tmp_path)
    (message,) = _single_child_warnings(caplog)
    assert "26 hierarchy nodes will be assigned 0 k-mers" in message
    assert "include the corresponding labels:" in message
    assert "These nodes are not assigned any sequence and have exactly one child" in message
    assert message.count("(only child: ") == 20
    assert "... and 6 more" in message


def test_collapse_single_child_removes_the_node_without_warning(
    tmp_path: Path, tiny_inputs: dict, caplog: pytest.LogCaptureFixture
) -> None:
    spec = _hierarchy_spec(
        tmp_path, tiny_inputs, "HKS_collapse", _SINGLE_CHILD_EDGES, collapse=True
    )
    with caplog.at_level(logging.WARNING, logger="karyoscope.core.build"):
        prepared = _prepare(spec, tmp_path)
    assert _single_child_warnings(caplog) == []
    assert prepared.collapsed == ["Transposon"]
    assert prepared.edges == [
        ("LINE", "categorized"),
        ("SINE", "categorized"),
        ("background", "categorized"),
    ]
    # The files HKS and the database read agree with it.
    assert "Transposon" not in prepared.hierarchy_txt.read_text()
    assert "Transposon" not in prepared.node_colors


def test_collapse_single_child_keeps_a_node_with_its_own_sequence(
    tmp_path: Path, tiny_inputs: dict
) -> None:
    spec = _hierarchy_spec(
        tmp_path, tiny_inputs, "HKS_collapse_labelled", _LABELLED_PARENT_EDGES, collapse=True
    )
    prepared = _prepare(spec, tmp_path)
    assert prepared.collapsed == []
    assert ("LINE", "SINE") in prepared.edges


def test_collapse_single_child_gives_the_child_the_removed_priority(
    tmp_path: Path, tiny_inputs: dict
) -> None:
    spec = _hierarchy_spec(
        tmp_path,
        tiny_inputs,
        "HKS_collapse_priority",
        _SINGLE_CHILD_EDGES,
        priority=_SINGLE_CHILD_PRIORITIES,
        collapse=True,
    )
    prepared = _prepare(spec, tmp_path)
    assert prepared.priorities_path is not None
    written = dict(line.split() for line in prepared.priorities_path.read_text().splitlines())
    assert "Transposon" not in written
    assert written["LINE"] == "1"  # Transposon's, not its own 5
    assert (written["SINE"], written["background"]) == ("2", "3")


def _node_kmer_counts(db_dir: Path, feature_set: str, k: int) -> dict[str, int]:
    """`hks node-stats` counts at one k: `{label: count}`."""
    out = subprocess.run(
        [
            "hks",
            "node-stats",
            "--index",
            str(db_dir / "index" / "features.hksb"),
            "--feature-set-file",
            str(db_dir / "index" / f"features.{feature_set}.hksf"),
        ],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    counts: dict[str, int] = {}
    for line in out.splitlines()[1:]:
        row_k, label, count = line.split("\t")
        if int(row_k) == k:
            counts[label] = int(count)
    return counts


@requires_hks
@pytest.mark.parametrize(
    ("db_id", "edges", "node", "holds_kmers"),
    [
        ("HKS_single_child_e2e", _SINGLE_CHILD_EDGES, "Transposon", False),
        ("HKS_labelled_parent_e2e", _LABELLED_PARENT_EDGES, "SINE", True),
    ],
)
def test_single_child_node_kmer_count_matches_the_warning(
    tmp_path: Path, tiny_inputs: dict, db_id: str, edges: str, node: str, holds_kmers: bool
) -> None:
    """The warning's claim, checked against the index HKS builds.

    A single-child node holds k-mers exactly when it has sequence of its own.
    """
    spec = _hierarchy_spec(tmp_path, tiny_inputs, db_id, edges)
    db_root = tmp_path / "db"
    build_database(spec, db_root, register=False)
    counts = _node_kmer_counts(db_root / db_id, "repeat", k=11)
    assert counts["LINE"] > 0
    assert (counts.get(node, 0) > 0) is holds_kmers


@requires_hks
def test_collapse_single_child_changes_no_kmer_label(tmp_path: Path, tiny_inputs: dict) -> None:
    """With priorities, the collapsed build labels every k-mer as the full one does.

    `LINE` and `SINE` overlap in the BED, so they share k-mers, and which of the
    two wins them depends on the priority `LINE` is compared with. The third
    build is the same collapse written by hand with `LINE` left at its own
    priority: there `SINE` wins the shared k-mers, so the counts differ.
    """
    collapsed_by_hand = "LINE categorized\nSINE categorized\n"
    own_priority = "LINE 5\nSINE 2\nbackground 3\n"
    variants = {
        "full": (_SINGLE_CHILD_EDGES, _SINGLE_CHILD_PRIORITIES, False),
        "collapsed": (_SINGLE_CHILD_EDGES, _SINGLE_CHILD_PRIORITIES, True),
        "own_priority": (collapsed_by_hand, own_priority, False),
    }
    db_root = tmp_path / "db"
    counts = {}
    for name, (edges, priority, collapse) in variants.items():
        db_id = f"HKS_{name}"
        spec = _hierarchy_spec(
            tmp_path, tiny_inputs, db_id, edges, priority=priority, collapse=collapse
        )
        build_database(spec, db_root, register=False)
        counts[name] = _node_kmer_counts(db_root / db_id, "repeat", k=11)

    assert counts["full"].pop("Transposon", 0) == 0
    assert "Transposon" not in counts["collapsed"]
    assert counts["collapsed"] == counts["full"]
    assert counts["own_priority"]["LINE"] < counts["full"]["LINE"]
    assert counts["own_priority"]["SINE"] > counts["full"]["SINE"]
