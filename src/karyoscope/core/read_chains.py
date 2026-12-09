"""Per-read chains of cytoband segments from the ``.kst`` tracks of a read set.

``annotate --format kst`` on reads writes one row per run of k-mer positions
per read: hundreds of millions of rows for one long-read sample. A karyotype
from reads needs far less of it. For each read it needs the few long runs of
one cytoband label, in read order, each with the strand it was read on. Two
neighbouring runs of a read that are not neighbours in the reference are a
junction.

The ``kst_read_calls`` binary (``native/kst_read_calls``) makes that in one
pass over two tracks of the same read set:

* the **cytoband** track, a merged ``.kst`` of a cytoband database, smoothed
  on read by the karyozip library (the same function as ``karyozip decompress
  --smooth``)
* the **strand** track, the per-set ``.kst`` of a ``strand`` feature set

and writes three files:

* ``<prefix>.band_counts.tsv`` -- ``label<TAB>k-mer positions`` over every row
  of the smoothed cytoband track (the dosage of each band)
* ``<prefix>.read_calls.min<N>.tsv.gz`` -- ``rank<TAB>label:s,label:s,...`` per
  read with at least one segment, ``s`` one of ``+ - x .``
* ``<prefix>.read_segments.min<N>.tsv.gz`` -- ``rank<TAB>label:start-end:p:m:b:n,...``
  with the k-mer positions the strand track labels plus, minus, both and novel
  inside each segment, so a new strand rule is a pass over this file and not a
  new decode of both tracks

``rank`` is the leading number of the read name ``annotate`` wrote, i.e. the
order of the reads in the input.

This module finds the binary, checks the inputs and runs it. The binary is
looked up like ``get_featureIDs``:

1. ``$KARYOSCOPE_KST_READ_CALLS`` -- explicit override.
2. ``kst_read_calls`` on ``$PATH``.
3. ``<repo>/native/kst_read_calls/target/release/kst_read_calls`` -- the
   editable-install path after ``cargo build --release``.
"""

from __future__ import annotations

import logging
import os
import shutil
from dataclasses import dataclass
from pathlib import Path

from karyoscope.core.external import ToolNotFoundError, require_tool, run_tool
from karyoscope.core.io.karyozip import is_kst, kst_holds_feature_ids
from karyoscope.exceptions import KaryoscopeError
from karyoscope.manifest import validate_database_layout

logger = logging.getLogger(__name__)

BINARY_NAME = "kst_read_calls"

#: Environment variable users can set to override the binary location.
ENV_OVERRIDE = "KARYOSCOPE_KST_READ_CALLS"

#: Shortest run of one cytoband label that counts as a segment, in k-mer
#: positions (about base pairs). 2000 suits HiFi reads; a 150 bp read needs 20.
DEFAULT_MIN_SEGMENT = 2000

#: Fewest plus (or minus) k-mer positions inside a segment for it to get a strand.
DEFAULT_MIN_STRAND = 3

DEFAULT_FEATURE_SET = "cytoband"


class ReadChainsError(KaryoscopeError):
    """The read chains could not be made from the inputs given."""


@dataclass(frozen=True)
class ReadChainsOutputs:
    """The three files one run writes."""

    counts: Path
    calls: Path
    segments: Path


def output_paths(prefix: Path, min_segment: int = DEFAULT_MIN_SEGMENT) -> ReadChainsOutputs:
    """Where a run with this ``prefix`` and ``min_segment`` writes.

    ``min_segment`` is part of the two per-read names because it decides their
    content; the band counts do not depend on it.
    """
    stem = str(prefix)
    return ReadChainsOutputs(
        counts=Path(f"{stem}.band_counts.tsv"),
        calls=Path(f"{stem}.read_calls.min{min_segment}.tsv.gz"),
        segments=Path(f"{stem}.read_segments.min{min_segment}.tsv.gz"),
    )


def _editable_install_candidate() -> Path | None:
    """A developer-built binary in the source tree, if there is one."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        candidate = parent / "native" / BINARY_NAME / "target" / "release" / BINARY_NAME
        if candidate.is_file():
            return candidate
    return None


def read_chains_binary() -> str:
    """Return the path of the ``kst_read_calls`` binary.

    Raises
    ------
    ToolNotFoundError
        If none of the three lookups finds it.
    """
    env_value = os.environ.get(ENV_OVERRIDE)
    if env_value:
        if Path(env_value).is_file():
            logger.debug("using %s from %s=%s", BINARY_NAME, ENV_OVERRIDE, env_value)
            return env_value
        # A path that was set and is wrong is a user error worth surfacing
        # rather than silently falling through.
        raise ToolNotFoundError(
            f"{ENV_OVERRIDE} is set to {env_value!r}, but no file exists there. "
            f"Either unset {ENV_OVERRIDE} or point it at the {BINARY_NAME} binary."
        )
    on_path = shutil.which(BINARY_NAME)
    if on_path:
        logger.debug("using %s from $PATH at %s", BINARY_NAME, on_path)
        return on_path
    built = _editable_install_candidate()
    if built is not None:
        logger.debug("using %s from source tree at %s", BINARY_NAME, built)
        return str(built)
    raise ToolNotFoundError(
        f"{BINARY_NAME!r} was not found. To fix this, choose one of:\n"
        "  - Build it from source (needs a Rust toolchain and a C compiler):\n"
        f"      cargo build --release --manifest-path native/{BINARY_NAME}/Cargo.toml\n"
        f"  - Set the {ENV_OVERRIDE} environment variable to an explicit binary path."
    )


def build_command(
    *,
    binary: str,
    cytoband_kst: Path,
    strand_kst: Path,
    features: Path,
    hierarchy: Path,
    feature_set: str,
    outputs: ReadChainsOutputs,
    min_segment: int,
    min_strand: int,
    threads: int,
    max_rows: int | None = None,
) -> list[str]:
    """The ``kst_read_calls`` command line for one run."""
    cmd = [
        binary,
        "--cyto",
        str(cytoband_kst),
        "--strand",
        str(strand_kst),
        "--features",
        str(features),
        "--hier",
        str(hierarchy),
        "--set",
        feature_set,
        "--min-seg",
        str(min_segment),
        "--min-strand",
        str(min_strand),
        "--threads",
        str(threads),
        "--counts",
        str(outputs.counts),
        "--calls",
        str(outputs.calls),
        "--segments",
        str(outputs.segments),
    ]
    if max_rows:
        cmd += ["--max-rows", str(max_rows)]
    return cmd


def _check_tracks(cytoband_kst: Path, strand_kst: Path) -> None:
    for role, path in (("cytoband", cytoband_kst), ("strand", strand_kst)):
        if not path.is_file():
            raise ReadChainsError(f"the {role} track {path} does not exist")
        if not is_kst(path):
            raise ReadChainsError(
                f"the {role} track {path.name} is not a .kst file; "
                "annotate the reads with `karyoscope annotate --format kst`"
            )
    if cytoband_kst.resolve() == strand_kst.resolve():
        raise ReadChainsError("the cytoband and the strand track are the same file")
    if not kst_holds_feature_ids(cytoband_kst):
        raise ReadChainsError(
            f"{cytoband_kst.name} is a per-set track; the cytoband track must be the merged "
            "<input>.<db>.kst that `annotate --format kst` writes when every feature set of "
            "the database is annotated"
        )
    if kst_holds_feature_ids(strand_kst):
        raise ReadChainsError(
            f"{strand_kst.name} is a merged track; the strand track must be the per-set "
            "<input>.<db>.strand.kst"
        )


def reduce_read_chains(
    *,
    cytoband_kst: Path,
    strand_kst: Path,
    db_dir: Path,
    output_prefix: Path,
    feature_set: str = DEFAULT_FEATURE_SET,
    min_segment: int = DEFAULT_MIN_SEGMENT,
    min_strand: int = DEFAULT_MIN_STRAND,
    threads: int = 8,
    max_rows: int | None = None,
) -> ReadChainsOutputs:
    """Write the band counts and per-read chains of one read set.

    Parameters
    ----------
    cytoband_kst
        The merged ``.kst`` of the reads against the cytoband database.
    strand_kst
        The per-set ``.kst`` of the reads against a ``strand`` feature set.
    db_dir
        Directory of the cytoband database: its ``features.tsv`` decodes the
        merged track and its ``hierarchy.tsv`` smooths it.
    output_prefix
        Path and name stem of the three output files.
    feature_set
        The set of the cytoband database to read.
    min_segment, min_strand
        See :data:`DEFAULT_MIN_SEGMENT` and :data:`DEFAULT_MIN_STRAND`.
    max_rows
        Read only this many rows of each track (a quick look at a big sample).

    Raises
    ------
    ReadChainsError
        If an input is not what the reduction needs.
    ToolNotFoundError
        If ``kst_read_calls`` or ``bgzip`` is missing.
    """
    if min_segment < 1 or min_strand < 1 or threads < 1:
        raise ReadChainsError("min_segment, min_strand and threads must be at least 1")
    _check_tracks(cytoband_kst, strand_kst)
    manifest = validate_database_layout(db_dir)
    if feature_set not in manifest.feature_sets:
        raise ReadChainsError(
            f"feature set {feature_set!r} is not in {manifest.id!r}: {manifest.feature_sets!r}"
        )
    if manifest.features is None:
        raise ReadChainsError(
            f"database {manifest.id!r} has no features.tsv, which decodes the merged cytoband track"
        )
    binary = read_chains_binary()
    # The binary writes its two .gz files through bgzip.
    require_tool("bgzip", install_hint="Install with: conda install -c bioconda htslib")
    outputs = output_paths(output_prefix, min_segment)
    outputs.counts.parent.mkdir(parents=True, exist_ok=True)
    cmd = build_command(
        binary=binary,
        cytoband_kst=cytoband_kst,
        strand_kst=strand_kst,
        features=db_dir / manifest.features,
        hierarchy=db_dir / manifest.hierarchy,
        feature_set=feature_set,
        outputs=outputs,
        min_segment=min_segment,
        min_strand=min_strand,
        threads=threads,
        max_rows=max_rows,
    )
    run_tool(cmd)
    return outputs
