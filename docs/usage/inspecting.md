# Inspecting

Check what a file holds, confirm it is intact, and run quality control.

## info

```bash
# summary: variant, paired, quality, headers, blocks, records
bqtools info reads.cbq

# record count per file: <count>\t<path>
bqtools info *.cbq --view num

# metadata entries, one KEY=VALUE per line (<path>\tKEY=VALUE for several files)
bqtools info reads.cbq --view meta

# block index (vbq/cbq)
bqtools info reads.cbq --view index
```

For cbq, the summary ends with a composition table: for each attribute (sequences, headers, qualities, ...) the codec(s) it was stored with, its stored and decoded size, the compression ratio, and its share of the file. Overhead is the file header, block headers and index. `--view json` carries the same numbers under `columns`.

```bash
# per-block codecs, sizes and ratios (cbq only)
bqtools info reads.cbq --view blocks
```

Version 1 cbq files did not record the decoded size of headers, so their ratio shows `n/a`, and their header-length column is reported as `other`.

For scripts, use `--view num`, `--view meta` or `--view json`. The default table prints counts with `_` separators.

```bash
# total reads across files
bqtools info *.cbq --view num | awk '{s += $1} END {print s}'

# one field with jq
bqtools info reads.cbq --view json | jq '.[0].num_records'
```

## verify

[`verify`](../commands/verify.md) prints `<checksum>\t<records>\t<path>`. The checksum ignores record order, so files written by parallel encoders still compare equal.

```bash
bqtools verify reads.cbq

# compare files: one line per input, equal checksums (first column) mean the same content
bqtools verify a.cbq b.cbq
```

```bash
# ignore header differences
bqtools verify reads.cbq --skip-headers

# only R1
bqtools verify sample.cbq -s 1
```

!!! note
    Encoding bq/vbq replaces `N` with a random base by default, so two encodes of the same input differ. Encode with `--policy a` for a deterministic result. bq never stores headers.

!!! warning
    The checksum (`xxh3-64`) catches corruption and reordering, not deliberate tampering.

## qc

FastQC-style modules. Writes `summary.md` plus one TSV per module and segment (`base_quality_R1.tsv`, `gc_content_R2.tsv`, `gc_content_R3.tsv` for an index read, ...) to `-o`. Single-end input only gets `_R1` files; `overrepresented_sequences_*.tsv` is only written if a sequence passes the threshold.

```bash
# all modules into ./qc
bqtools qc reads.cbq -o qc

# first 100k records, skip the slow modules
bqtools qc reads.cbq -o qc --span ..100000 --skip-dup-levels --skip-overrepresented

# also write summary.json
bqtools qc reads.cbq -o qc --json
```
