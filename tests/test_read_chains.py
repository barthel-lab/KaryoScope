"""``karyoscope read-chains``: inputs, the command line it builds, and a real run.

The checks on the inputs and the lookup of the ``kst_read_calls`` binary run
in the default pass. The runs through the real binary are ``integration``:
they need ``kst_read_calls`` (``cargo build --release`` in
``native/kst_read_calls``), ``karyozip`` and ``bgzip``.
"""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from karyoscope.cli import main
from karyoscope.core import read_chains as rc
from karyoscope.core.external import ToolNotFoundError
from karyoscope.core.io import karyozip as kmz

CYTO_DB_ID = "HKS_tiny_cytoband"

FEATURES = "featureID\tcytoband\n1\t1p36.33\n2\t1p36.32\n3\t2q11.1\n"
HIERARCHY = (
    "feature_set\tchild\tparent\n"
    "cytoband\t1\tcategorized\n"
    "cytoband\t1p36\t1\n"
    "cytoband\t1p36.33\t1p36\n"
    "cytoband\t1p36.32\t1p36\n"
    "cytoband\t2\tcategorized\n"
    "cytoband\t2q11\t2\n"
    "cytoband\t2q11.1\t2q11\n"
)
MANIFEST = f"""\
id: {CYTO_DB_ID}
version: "1.0.0"
karyoscope_min_version: "0.1.0"
index:
  type: hks
  basename: index/features
hierarchy: hierarchy.tsv
features: features.tsv
colors: colors.tsv
kmer:
  size: 31
  type: fixed
  max_size: 31
feature_sets:
  - cytoband
"""

#: Four reads, named by rank. Read 1 joins 1p36.33 to 2q11.1 across four novel
#: positions. Read 3 has no run of 20 positions with a band. Read 4 leaves
#: 1p36.33 for 1p36.32 and comes back.
CYTOBAND_ROWS = (
    "1\t0\t100\t1p36.33\n1\t100\t104\tnovel\n1\t104\t200\t2q11.1\n"
    "2\t0\t150\t1p36.32\n"
    "3\t0\t10\t1p36.33\n3\t10\t60\tnovel\n"
    "4\t0\t60\t1p36.33\n4\t60\t90\t1p36.32\n4\t90\t160\t1p36.33\n"
)
#: Read 2 is plus on one half and minus on the other. Read 3 has no strand rows.
STRAND_ROWS = (
    "1\t0\t100\tplus\n1\t100\t104\tnovel\n1\t104\t200\tminus\n"
    "2\t0\t70\tplus\n2\t70\t150\tminus\n"
    "4\t0\t50\tminus\n4\t50\t60\tboth\n4\t60\t160\tminus\n"
)


MIN20 = ("--min-segment", "20")


def _have_binary() -> bool:
    try:
        rc.read_chains_binary()
    except ToolNotFoundError:
        return False
    return True


requires_tools = pytest.mark.skipif(
    not _have_binary() or shutil.which("karyozip") is None or shutil.which("bgzip") is None,
    reason="needs kst_read_calls, karyozip and bgzip",
)


@pytest.fixture
def cytoband_db_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A database root holding one installed, tiny cytoband database."""
    from karyoscope.installed import InstalledRecord, now_iso, record_install

    db_root = tmp_path / "karyoscope_db"
    db_dir = db_root / CYTO_DB_ID
    db_dir.mkdir(parents=True)
    monkeypatch.setenv("KARYOSCOPE_DB", str(db_root))
    (db_dir / "manifest.yaml").write_text(MANIFEST)
    (db_dir / "features.tsv").write_text(FEATURES)
    (db_dir / "hierarchy.tsv").write_text(HIERARCHY)
    (db_dir / "colors.tsv").write_text("feature_set\tfeature\tcolor\n")
    # The layout check wants the index files to exist. Nothing here opens them.
    (db_dir / "index").mkdir()
    for name in ("features.hksb", "features.cytoband.hksf", "features.cytoband.hierarchy.txt"):
        (db_dir / "index" / name).write_bytes(b"")
    record_install(
        db_root,
        CYTO_DB_ID,
        InstalledRecord(
            version="1.0.0",
            installed_at=now_iso(),
            source_url="file://test/tiny_cytoband",
            source_sha256="0" * 64,
            directory=CYTO_DB_ID,
        ),
    )
    return db_root


def _fake_kst(path: Path, *, merged: bool) -> Path:
    """A file with a .kst header and nothing else: enough for the input checks."""
    flag = (1 << 58) if merged else 0
    path.write_bytes(b"KST00001" + bytes(8) + flag.to_bytes(8, "little"))
    return path


@pytest.fixture
def real_tracks(cytoband_db_root: Path, tmp_path: Path) -> tuple[Path, Path]:
    """The two tracks of the four reads, written by the real karyozip."""
    db_dir = cytoband_db_root / CYTO_DB_ID
    cyto_bed, strand_bed = tmp_path / "cyto.bed", tmp_path / "strand.bed"
    cyto_bed.write_text(CYTOBAND_ROWS)
    strand_bed.write_text(STRAND_ROWS)
    cyto = kmz.compress(
        inputs=[cyto_bed],
        output=tmp_path / f"reads.{CYTO_DB_ID}.kst",
        features=db_dir / "features.tsv",
        hierarchy=db_dir / "hierarchy.tsv",
    )
    strand = kmz.compress(inputs=[strand_bed], output=tmp_path / "reads.DB.strand.kst")
    return cyto, strand


def _lines(path: Path) -> list[str]:
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt") as h:
            return h.read().splitlines()
    return path.read_text().splitlines()


# --- the binary --------------------------------------------------------


def test_binary_env_override_wins(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fake = tmp_path / "kst_read_calls"
    fake.write_text("")
    monkeypatch.setenv(rc.ENV_OVERRIDE, str(fake))
    assert rc.read_chains_binary() == str(fake)


def test_binary_env_override_to_nothing_is_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv(rc.ENV_OVERRIDE, str(tmp_path / "missing"))
    with pytest.raises(ToolNotFoundError, match=rc.ENV_OVERRIDE):
        rc.read_chains_binary()


def test_binary_found_on_path_then_in_the_source_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.delenv(rc.ENV_OVERRIDE, raising=False)
    built = tmp_path / "built"
    monkeypatch.setattr(rc, "_editable_install_candidate", lambda: built)
    monkeypatch.setattr(rc.shutil, "which", lambda name: "/on/path/kst_read_calls")
    assert rc.read_chains_binary() == "/on/path/kst_read_calls"
    monkeypatch.setattr(rc.shutil, "which", lambda name: None)
    assert rc.read_chains_binary() == str(built)


def test_binary_missing_says_how_to_build_it(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(rc.ENV_OVERRIDE, raising=False)
    monkeypatch.setattr(rc, "_editable_install_candidate", lambda: None)
    monkeypatch.setattr(rc.shutil, "which", lambda name: None)
    with pytest.raises(ToolNotFoundError, match="cargo build --release"):
        rc.read_chains_binary()


# --- names and command line ---------------------------------------------


def test_output_names_carry_the_minimum_segment() -> None:
    out = rc.output_paths(Path("chains/S1"), 2000)
    assert out.counts == Path("chains/S1.band_counts.tsv")
    assert out.calls == Path("chains/S1.read_calls.min2000.tsv.gz")
    assert out.segments == Path("chains/S1.read_segments.min2000.tsv.gz")
    # A sample name with a dot keeps all of it.
    assert rc.output_paths(Path("HG008.T"), 20).calls == Path("HG008.T.read_calls.min20.tsv.gz")


def test_build_command() -> None:
    out = rc.output_paths(Path("o/S"), 20)
    cmd = rc.build_command(
        binary="kst_read_calls",
        cytoband_kst=Path("c.kst"),
        strand_kst=Path("s.kst"),
        features=Path("db/features.tsv"),
        hierarchy=Path("db/hierarchy.tsv"),
        feature_set="cytoband",
        outputs=out,
        min_segment=20,
        min_strand=3,
        threads=4,
    )
    assert cmd[0] == "kst_read_calls"
    pairs = dict(zip(cmd[1::2], cmd[2::2], strict=True))
    assert pairs == {
        "--cyto": "c.kst",
        "--strand": "s.kst",
        "--features": "db/features.tsv",
        "--hier": "db/hierarchy.tsv",
        "--set": "cytoband",
        "--min-seg": "20",
        "--min-strand": "3",
        "--threads": "4",
        "--counts": "o/S.band_counts.tsv",
        "--calls": "o/S.read_calls.min20.tsv.gz",
        "--segments": "o/S.read_segments.min20.tsv.gz",
    }
    with_rows = rc.build_command(
        binary="b",
        cytoband_kst=Path("c.kst"),
        strand_kst=Path("s.kst"),
        features=Path("f"),
        hierarchy=Path("h"),
        feature_set="cytoband",
        outputs=out,
        min_segment=20,
        min_strand=3,
        threads=1,
        max_rows=1000,
    )
    assert with_rows[-2:] == ["--max-rows", "1000"]


# --- input checks --------------------------------------------------------


def _reduce(db_root: Path, cyto: Path, strand: Path, out: Path, **kw: object) -> None:
    rc.reduce_read_chains(
        cytoband_kst=cyto,
        strand_kst=strand,
        db_dir=db_root / CYTO_DB_ID,
        output_prefix=out,
        **kw,  # type: ignore[arg-type]
    )


def test_a_bed_is_refused(cytoband_db_root: Path, tmp_path: Path) -> None:
    bed = tmp_path / "reads.cytoband.bed"
    bed.write_text(CYTOBAND_ROWS)
    strand = _fake_kst(tmp_path / "s.strand.kst", merged=False)
    with pytest.raises(rc.ReadChainsError, match=r"not a \.kst file"):
        _reduce(cytoband_db_root, bed, strand, tmp_path / "o")


def test_the_same_file_twice_is_refused(cytoband_db_root: Path, tmp_path: Path) -> None:
    cyto = _fake_kst(tmp_path / "c.kst", merged=True)
    with pytest.raises(rc.ReadChainsError, match="same file"):
        _reduce(cytoband_db_root, cyto, cyto, tmp_path / "o")


def test_swapped_or_wrong_shape_tracks_are_refused(cytoband_db_root: Path, tmp_path: Path) -> None:
    merged = _fake_kst(tmp_path / "c.kst", merged=True)
    per_set = _fake_kst(tmp_path / "s.strand.kst", merged=False)
    other_merged = _fake_kst(tmp_path / "c2.kst", merged=True)
    with pytest.raises(rc.ReadChainsError, match="cytoband track must be the merged"):
        _reduce(cytoband_db_root, per_set, merged, tmp_path / "o")
    with pytest.raises(rc.ReadChainsError, match="strand track must be the per-set"):
        _reduce(cytoband_db_root, merged, other_merged, tmp_path / "o")


def test_an_unknown_feature_set_is_refused(cytoband_db_root: Path, tmp_path: Path) -> None:
    merged = _fake_kst(tmp_path / "c.kst", merged=True)
    per_set = _fake_kst(tmp_path / "s.strand.kst", merged=False)
    with pytest.raises(rc.ReadChainsError, match="feature set 'region' is not in"):
        _reduce(cytoband_db_root, merged, per_set, tmp_path / "o", feature_set="region")


def test_the_run_gets_the_database_files_and_makes_the_output_folder(
    cytoband_db_root: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    merged = _fake_kst(tmp_path / "c.kst", merged=True)
    per_set = _fake_kst(tmp_path / "s.strand.kst", merged=False)
    seen: list[list[str]] = []
    monkeypatch.setattr(rc, "read_chains_binary", lambda: "kst_read_calls")
    monkeypatch.setattr(rc, "require_tool", lambda name, **kw: name)
    monkeypatch.setattr(rc, "run_tool", lambda cmd, **kw: seen.append(list(cmd)))
    out = rc.reduce_read_chains(
        cytoband_kst=merged,
        strand_kst=per_set,
        db_dir=cytoband_db_root / CYTO_DB_ID,
        output_prefix=tmp_path / "new" / "S1",
        threads=2,
    )
    assert (tmp_path / "new").is_dir()
    assert out.segments.name == "S1.read_segments.min2000.tsv.gz"
    (cmd,) = seen
    db_dir = cytoband_db_root / CYTO_DB_ID
    assert cmd[cmd.index("--features") + 1] == str(db_dir / "features.tsv")
    assert cmd[cmd.index("--hier") + 1] == str(db_dir / "hierarchy.tsv")
    assert cmd[cmd.index("--min-seg") + 1] == "2000"


def test_cli_reports_a_bad_input_without_a_traceback(
    cli_runner: CliRunner, cytoband_db_root: Path, tmp_path: Path
) -> None:
    per_set = _fake_kst(tmp_path / "s.strand.kst", merged=False)
    result = cli_runner.invoke(
        main,
        ["read-chains", "-c", str(per_set), "-s", str(per_set), "-o", str(tmp_path / "o")],
    )
    assert result.exit_code == 1
    assert "Error: the cytoband and the strand track are the same file" in result.output


# --- real runs -------------------------------------------------------------


@pytest.mark.integration
@requires_tools
def test_real_run_writes_chains_and_counts(
    cli_runner: CliRunner, cytoband_db_root: Path, real_tracks: tuple[Path, Path], tmp_path: Path
) -> None:
    cyto, strand = real_tracks
    prefix = tmp_path / "chains" / "S1"
    result = cli_runner.invoke(
        main,
        ["read-chains", "-c", str(cyto), "-s", str(strand), "-o", str(prefix), "-t", "2", *MIN20],
    )
    assert result.exit_code == 0, result.output
    out = rc.output_paths(prefix, 20)
    assert all(f"Wrote {p}" in result.output for p in (out.counts, out.calls, out.segments))
    # Every row counts towards its label, the short ones and the novel ones too.
    assert dict(line.split("\t") for line in _lines(out.counts)) == {
        "1p36.33": "240",
        "1p36.32": "180",
        "2q11.1": "96",
        "novel": "54",
    }
    # Read 3 has no run of 20 positions with a band and is left out. Read 2 has
    # both strands (x). Read 4 keeps its three segments in read order.
    assert _lines(out.calls) == [
        "1\t1p36.33:+,2q11.1:-",
        "2\t1p36.32:x",
        "4\t1p36.33:-,1p36.32:-,1p36.33:-",
    ]
    # label:start-end:plus:minus:both:novel
    assert _lines(out.segments) == [
        "1\t1p36.33:0-100:100:0:0:0,2q11.1:104-200:0:96:0:0",
        "2\t1p36.32:0-150:70:80:0:0",
        "4\t1p36.33:0-60:0:50:10:0,1p36.32:60-90:0:30:0:0,1p36.33:90-160:0:70:0:0",
    ]


@pytest.mark.integration
@requires_tools
def test_real_run_minimum_segment_drops_short_runs_and_joins_what_is_left(
    cytoband_db_root: Path, real_tracks: tuple[Path, Path], tmp_path: Path
) -> None:
    cyto, strand = real_tracks
    out = rc.reduce_read_chains(
        cytoband_kst=cyto,
        strand_kst=strand,
        db_dir=cytoband_db_root / CYTO_DB_ID,
        output_prefix=tmp_path / "S1",
        min_segment=50,
        threads=1,
    )
    # Read 4: the 30 positions of 1p36.32 no longer count, so the two runs of
    # 1p36.33 around them are one segment from 0 to 160.
    assert _lines(out.calls) == ["1\t1p36.33:+,2q11.1:-", "2\t1p36.32:x", "4\t1p36.33:-"]
    assert _lines(out.segments)[2] == "4\t1p36.33:0-160:0:150:10:0"
