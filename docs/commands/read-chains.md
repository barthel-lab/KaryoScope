# karyoscope read-chains

Reduce the cytoband and strand `.kst` tracks of a read set to per-read chains of cytoband segments, alignment-free.

## Synopsis

```
karyoscope read-chains -c CYTOBAND.kst -s STRAND.kst -o PREFIX [OPTIONS]
```

## Description

[`annotate --format kst`](annotate.md#compact-output---format-kst) on reads writes one row per run of k-mer positions per read. One long-read sample is hundreds of millions of rows. A karyotype from reads needs far less of it: for each read, the few long runs of one cytoband label, in read order, each with the strand the read crosses it on. Two neighbouring runs of one read that are not neighbours in the reference are a junction. The k-mer total of each band is its dosage.

`read-chains` makes both in one pass over two tracks of the same reads:

- the **cytoband** track, the merged `<input>.<db>.kst` of a cytoband database. It is smoothed on read by the karyozip library, the same function as `karyozip decompress --smooth`.
- the **strand** track, the per-set `<input>.<db>.strand.kst` of a `strand` feature set (labels `plus`, `minus`, `both`, `novel`).

A **segment** is a run of one label of at least `--min-segment` positions whose label is a band of a chromosome arm (`1p36.33`, `Xq21`, ...). A later run of the same label as the last segment extends it, also across shorter runs of other labels in between. Its strand comes from the strand rows of the same read inside it, with `p` plus positions and `m` minus positions:

| strand | rule |
| --- | --- |
| `+` | `p` ≥ `--min-strand` and `p` > 4 `m` |
| `-` | `m` ≥ `--min-strand` and `m` > 4 `p` |
| `x` | `p` and `m` both ≥ `--min-strand` |
| `.` | anything else |

The work is done by the `kst_read_calls` binary in [`native/kst_read_calls`](../../native/README.md). On one Revio cell of 23 Gb (46 million smoothed rows) it takes 9 seconds and 0.5 GB with 16 threads.

## Output

| File | Content |
| --- | --- |
| `<prefix>.band_counts.tsv` | `label<TAB>k-mer positions` over every row of the smoothed cytoband track, `novel` and the short runs included. |
| `<prefix>.read_calls.min<N>.tsv.gz` | `rank<TAB>label:s,label:s,...` per read with at least one segment, in read order. |
| `<prefix>.read_segments.min<N>.tsv.gz` | `rank<TAB>label:start-end:p:m:b:n,...` for the same reads: the positions of each segment on the read and the k-mer positions the strand track labels plus, minus, both and novel inside it. A new strand rule is a pass over this file, not a new decode of both tracks. |

`rank` is the leading number of the read name that `annotate` wrote, which is the order of the reads in the input. `<N>` is `--min-segment`.

## Options

| Option | Description |
| --- | --- |
| `-c, --cytoband FILE` | The merged `<input>.<db>.kst` of the reads against the cytoband database. [required] |
| `-s, --strand FILE` | The per-set `<input>.<db>.strand.kst` of the same reads. [required] |
| `-o, --output-prefix PATH` | Path and name stem of the three outputs. The folder is created. [required] |
| `--db TEXT` | The cytoband database of `--cytoband`. Its `features.tsv` decodes the track and its `hierarchy.tsv` smooths it. Defaults to the unique installed database. |
| `--feature-set TEXT` | The feature set of `--db` to read. [default: `cytoband`] |
| `--min-segment N` | Shortest run of one label that counts as a segment, in k-mer positions (about base pairs). 2000 suits HiFi reads. Use 20 for 150 bp reads. [default: 2000] |
| `--min-strand N` | Fewest plus (or minus) positions inside a segment for it to get a strand. [default: 3] |
| `-t, --threads N` | Threads for decoding and smoothing. 0 = the CPUs this process may use. [default: 0] |
| `--max-rows N` | Read only the first N rows of each track, for a quick look at a large sample. |
| `--db-root DIRECTORY` | Override the database root directory. |

## Requirements

- `kst_read_calls`, built with `cargo build --release --manifest-path native/kst_read_calls/Cargo.toml` (a Rust toolchain and a C compiler with OpenMP). It is found through `$KARYOSCOPE_KST_READ_CALLS`, then `$PATH`, then the source tree.
- `bgzip` on `PATH`, which writes the two `.gz` files.

## Example

```bash
karyoscope annotate -i reads.fastq.gz --db HKS_human_CHM13_cytoband --format kst
karyoscope annotate -i reads.fastq.gz --db HKS_human_CHM13_v2 --feature-set strand --format kst
karyoscope read-chains \
    -c reads.HKS_human_CHM13_cytoband.kst \
    -s reads.HKS_human_CHM13_v2.strand.kst \
    --db HKS_human_CHM13_cytoband \
    -o chains/SAMPLE
```

## See also

- [`karyoscope annotate`](annotate.md) writes the two tracks.
