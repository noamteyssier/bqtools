# Encoding

Convert FASTQ, FASTA, or SAM/BAM/CRAM to BINSEQ. Input format and compression (gzip/zstd) are auto-detected.

## Single and paired files

```bash
# single-end
bqtools encode reads.fastq -o reads.cbq

# paired-end: pass R1 then R2
bqtools encode sample_R1.fastq.gz sample_R2.fastq.gz -o sample.cbq

# without -o, the name is derived from the input (here: sample.cbq)
bqtools encode sample_R1.fastq.gz sample_R2.fastq.gz
```

## More than two reads per record

[`--segments`](../commands/encode.md#encode--segments) stores up to 8 reads per record in cbq, e.g. R1, R2 and the index reads. Files are read in order, one segment each; `-o` is required.

```bash
bqtools encode sample_R1.fq.gz sample_R2.fq.gz sample_I1.fq.gz --segments 3 -o sample.cbq

# interleaved: every 3 consecutive records form one
bqtools encode interleaved.fq -I --segments 3 -o sample.cbq
```

Every command handles any number of segments.

## Metadata

[`--meta`](../commands/encode.md#encode--metadata) adds `KEY=VALUE` entries to a cbq file's metadata section (repeatable; keys are unique and keep their order). [`info`](inspecting.md#info) lists them. The `segments` key names the segments, comma-separated in order: `decode --prefix` and `grep --prefix` use those names for their files.

```bash
bqtools encode sample_R1.fq.gz sample_R2.fq.gz sample_I1.fq.gz --segments 3 \
    --meta sample=S1 --meta segments=R1,R2,I1 -o sample.cbq
```

The variant comes from [`-m`](../commands/encode.md#encode--mode), else the `-o` extension, else `cbq`.

```bash
# extension picks the variant
bqtools encode reads.fastq -o reads.bq

# -m wins over the extension
bqtools encode reads.fastq -o reads.out -m cbq
```

## Streams

With no input path, `encode` reads stdin. `-o` is required.

```bash
# decompress with any tool and stream in
zstdcat reads.fastq.zst | bqtools encode -o reads.cbq

# interleaved FASTQ (alternating R1/R2) becomes a paired file
bqtools encode interleaved.fastq -I -o sample.cbq
```

## SAM/BAM/CRAM

```bash
# detected from the extension
bqtools encode aligned.bam -o reads.cbq

# non-standard extension: set the format with -fb
bqtools encode aligned.bam.tmp -fb -o reads.cbq

# paired alignments must be name-sorted; -I pairs consecutive records
samtools sort -n -o sorted.bam aligned.bam
bqtools encode sorted.bam -I -o sample.cbq
```

!!! note
    SAM/BAM/CRAM needs the `htslib` feature (on by default). Stdin works for `.cbq` and `.vbq`; `.bq` needs a file path.

## Headers, qualities, and genomes

```bash
# drop headers
bqtools encode reads.fastq -o reads.cbq -H

# drop quality scores
bqtools encode reads.fastq -o reads.cbq -Q

# genomes and long references: 4-bit vbq that keeps Ns and headers
bqtools encode genome.fa -o genome.vbq -A
```

!!! note
    [`-A`](../commands/encode.md#encode--archive) does not change the variant. Pair it with a `.vbq` output or `-m vbq`.

!!! tip
    Genomes have few, long records. A small [`-b`](../commands/encode.md#encode--batch-size) (e.g. `-b 2`) spreads them across threads.

## CBQ codecs

Each cbq column is compressed with its own codec. By default sequences and headers use zstd at [`-l`](../commands/encode.md#encode--level), or are stored raw when zstd saves less than 8% (typical for short-read sequence, which then decodes faster), and quality scores use whichever of zstd and the phrase codec is smaller on the start of the input. That choice is made once, so every block uses the same codec.

```bash
# tokenize read names: Illumina-style headers shrink ~4x, decode a little slower
bqtools encode reads.fastq -o reads.cbq --header-codec nametok

# force a quality codec: auto (default), zstd, phrase, or trie (faster decode)
bqtools encode reads.fastq -o reads.cbq --quality-codec trie
```

Commands that rewrite BINSEQ files (`cat`, `sample`, `split`, `revcomp`) write cbq with these defaults, not the input's codecs. [`info`](inspecting.md#info) shows what each file used.

## Many files

More than two inputs are each encoded to their own output, in parallel.

```bash
# one output per file
bqtools encode *.fastq.gz

# one output per R1/R2 pair
bqtools encode *.fastq.gz --paired

# everything into one file
bqtools encode *.fastq.gz --paired --collate -o run.cbq

# paths listed one per line
bqtools encode --manifest files.txt --paired
```

!!! warning
    Exactly two inputs are always treated as one R1/R2 pair. A glob that matches two single-end files encodes one paired file.

## Directories

```bash
# every FASTX file under ./run, written next to its input
bqtools encode --recursive ./run

# pairs only, at most two levels deep
bqtools encode --recursive --paired --depth 2 ./run
```

See the [encode reference](../commands/encode.md) for every flag.
