# Decoding

Get FASTQ, FASTA, or TSV back out, subsample, merge, and reverse complement.

## Decode

Format and compression are inferred from the `-o` extension. On stdout the default is FASTQ (FASTA when the file has no qualities); `-f t` gives TSV.

```bash
# FASTQ, gzip-compressed
bqtools decode reads.cbq -o reads.fastq.gz

# FASTA
bqtools decode reads.cbq -o reads.fa

# FASTQ to stdout
bqtools decode reads.cbq | head
```

## Paired files

Paired records are interleaved unless split with [`--prefix`](../commands/decode.md#decode--prefix).

```bash
# writes sample_R1.fq.gz and sample_R2.fq.gz
bqtools decode sample.cbq --prefix sample -f q -c g

# only R1
bqtools decode sample.cbq -o sample_R1.fastq.gz -s 1
```

Records with more segments split into one file each: `{prefix}_R1`, `{prefix}_R2`, `{prefix}_R3`, ... A file whose `segments` metadata entry names its segments (e.g. written with `encode --meta segments=R1,R2,I1`) is split into `{prefix}_R1`, `{prefix}_R2`, `{prefix}_I1` instead.

## Peek

```bash
# first 10 records
bqtools decode reads.cbq --span ..10

# records 1000..2000 (0-based, end-exclusive)
bqtools decode reads.cbq --span 1000..2000 -o slice.fq
```

## Subsample

Each record is kept with probability [`-F`](../commands/sample.md#sample--fraction), so output size is approximate. Use [`-n`](../commands/sample.md#sample--num) instead for an exact count. Output options match `decode`.

```bash
# ~10% of reads
bqtools sample reads.cbq -F 0.1 -o subset.fastq.gz

# exactly 1000 reads
bqtools sample reads.cbq -n 1000 -o subset.fastq.gz

# same seed, same records, at any thread count
bqtools sample reads.cbq -F 0.1 -S 7 -o subset.fq

# paired into subset_R1.fq / subset_R2.fq
bqtools sample sample.cbq -F 0.5 --prefix subset -f q

# into a new cbq file, from any input
bqtools sample reads.cbq -F 0.1 -o subset.cbq
```

## Concatenate

```bash
bqtools cat lane1.cbq lane2.cbq -o merged.cbq
```

!!! note
    Inputs may mix variants (bq, vbq, cbq) but need the same number of segments per record. The output is cbq, keeping qualities and headers only if every input has them. Record order is not preserved.

## Reverse complement

The output is cbq, whatever the input variant.

```bash
# every segment
bqtools revcomp sample.cbq -o sample.rc.cbq

# only R2 (-t: segments acted on; -s would select the segments written)
bqtools revcomp sample.cbq -o sample.rc.cbq -t 2
```

!!! tip
    `cat` and `revcomp` never write binary to stdout on their own. Use `--pipe` to stream.
