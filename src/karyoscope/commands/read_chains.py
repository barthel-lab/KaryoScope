"""``karyoscope read-chains`` -- per-read chains of cytoband segments from two ``.kst`` tracks.

The step between ``annotate --format kst`` on a read set and a karyotype from
reads: it reduces the cytoband and the strand track of the reads to, per read,
the long runs of one cytoband label in read order with their strand, and to
the k-mer total of each band. See :mod:`karyoscope.core.read_chains`.
"""

from __future__ import annotations

import logging
from pathlib import Path

import click

from karyoscope import paths
from karyoscope.core.read_chains import (
    DEFAULT_FEATURE_SET,
    DEFAULT_MIN_SEGMENT,
    DEFAULT_MIN_STRAND,
    reduce_read_chains,
)
from karyoscope.cpus import resolve_threads
from karyoscope.exceptions import KaryoscopeError
from karyoscope.installed import resolve_database

logger = logging.getLogger(__name__)


@click.command(
    help="Reduce the cytoband and strand .kst tracks of a read set to per-read chains.",
    no_args_is_help=True,
)
@click.option(
    "--cytoband",
    "-c",
    "cytoband_kst",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="The merged <input>.<db>.kst of the reads against the cytoband database "
    "(`annotate --format kst`).",
)
@click.option(
    "--strand",
    "-s",
    "strand_kst",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    required=True,
    help="The per-set <input>.<db>.strand.kst of the same reads "
    "(`annotate --format kst --feature-set strand`).",
)
@click.option(
    "--output-prefix",
    "-o",
    "output_prefix",
    type=click.Path(dir_okay=False, path_type=Path),
    required=True,
    help="Path and name stem of the outputs: <prefix>.band_counts.tsv, "
    "<prefix>.read_calls.min<N>.tsv.gz and <prefix>.read_segments.min<N>.tsv.gz.",
)
@click.option(
    "--db",
    "db_id",
    default=None,
    help="The cytoband database the --cytoband track was annotated against. Its "
    "features.tsv decodes the track and its hierarchy.tsv smooths it. Defaults to "
    "the unique installed database.",
)
@click.option(
    "--feature-set",
    "feature_set",
    default=DEFAULT_FEATURE_SET,
    show_default=True,
    help="The feature set of --db to read.",
)
@click.option(
    "--min-segment",
    type=click.IntRange(min=1),
    default=DEFAULT_MIN_SEGMENT,
    show_default=True,
    help="Shortest run of one cytoband label that counts as a segment, in k-mer positions "
    "(about base pairs). 2000 suits HiFi reads; use 20 for 150 bp reads.",
)
@click.option(
    "--min-strand",
    type=click.IntRange(min=1),
    default=DEFAULT_MIN_STRAND,
    show_default=True,
    help="Fewest plus (or minus) k-mer positions inside a segment for it to get a strand.",
)
@click.option(
    "--threads",
    "-t",
    type=int,
    default=0,
    show_default=True,
    help="Threads for decoding and smoothing. 0 = auto (the CPUs this process may "
    "actually use: a SLURM allocation or CPU affinity, not the machine's core count).",
)
@click.option(
    "--max-rows",
    type=click.IntRange(min=1),
    default=None,
    help="Read only the first N rows of each track, for a quick look at a large sample.",
)
@click.option(
    "--db-root",
    "db_root_arg",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Override the database root directory (default: $KARYOSCOPE_DB or ~/.karyoscope/db/).",
)
def cmd(
    cytoband_kst: Path,
    strand_kst: Path,
    output_prefix: Path,
    db_id: str | None,
    feature_set: str,
    min_segment: int,
    min_strand: int,
    threads: int,
    max_rows: int | None,
    db_root_arg: Path | None,
) -> None:
    """Write the band counts and the per-read chains of one read set.

    \b
    Example (HiFi reads, a cytoband database and a strand feature set):
        karyoscope annotate -i reads.fastq.gz --db HKS_human_CHM13_cytoband --format kst
        karyoscope annotate -i reads.fastq.gz --db HKS_human_CHM13_v2 \\
            --feature-set strand --format kst
        karyoscope read-chains \\
            -c reads.HKS_human_CHM13_cytoband.kst \\
            -s reads.HKS_human_CHM13_v2.strand.kst \\
            --db HKS_human_CHM13_cytoband -o chains/SAMPLE
    """
    try:
        _, db_dir = resolve_database(paths.ensure_db_root(db_root_arg), db_id)
        outputs = reduce_read_chains(
            cytoband_kst=cytoband_kst,
            strand_kst=strand_kst,
            db_dir=db_dir,
            output_prefix=output_prefix,
            feature_set=feature_set,
            min_segment=min_segment,
            min_strand=min_strand,
            threads=resolve_threads(threads),
            max_rows=max_rows,
        )
    except KaryoscopeError as e:
        raise click.ClickException(str(e)) from e
    for path in (outputs.counts, outputs.calls, outputs.segments):
        click.echo(f"Wrote {path}")
