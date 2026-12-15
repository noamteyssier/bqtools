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

[`--meta`](../commands/encode.md#encode--metadata) adds `KEY=VALUE` entries to a cbq file's metadata section (repeatable; keys are unique and keep their order). [`info`](inspecting.md#info) lists them.

```bash
bqtools encode sample_R1.fq.gz sample_R2.fq.gz sample_I1.fq.gz --segments 3 \
    --meta sample=S1 --meta segments=R1,R2,I1 -o sample.cbq
```

bqtools stores any key and value as-is. It reads one key itself:

| Key | Value | Used by |
|---|---|---|
| `segments` | One name per segment, comma-separated in order (e.g. `R1,R2,I1`). Names must be unique and usable in file names. | `decode --prefix` and `grep --prefix` name their files after it; `-s/--seg`, `grep -e SEG:…` and `--seg-file SEG:…` accept the names. Without it, segments are `R1`..`RN`. |

`encode` rejects a `segments` value that does not give one name per segment. A file from another writer with an invalid value is still read: bqtools warns and uses `R1`..`RN`.

`cat`, `sample`, `split` and `revcomp` keep the input's entries when they write cbq (`cat` keeps the entries every input stores with the same value, and warns about the rest; SAM headers are [merged](#sambamcram)). Their `--meta KEY=VALUE` sets an entry on the output, replacing the input's value for that key. To change a file's metadata, rewrite it:

```bash
bqtools cat sample.cbq --meta sample=S2 -o renamed.cbq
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

The output keeps each record's tags (`CB`, `UB`, `MM`, ...) in `.cbq` files. `cat`, `sample`, `split` and `revcomp` carry them along; FASTQ, FASTA and TSV output drops them. With `-I`, a record stores the tags of both mates together. Where the mates differ on a tag (often `NM` or `MD`), only the first mate's value is kept, with a warning.

The header's `@HD`, `@RG`, `@PG` and `@CO` lines are stored in the file's `sam_header` [metadata](#metadata) entry. `@HD` loses its sort order (`SO`, `GO`, `SS`), and `@SQ` lines are not stored. `cat` merges the headers of its inputs. If two inputs have different `@HD` lines, or define the same `@RG` or `@PG` `ID` differently, the first is kept, with a warning.

```bash
# print the stored header
bqtools info reads.cbq --view json | jq -r '.[0].metadata[] | select(.[0] == "sam_header")[1]'

# drop tags and header
bqtools encode aligned.bam -o reads.cbq --skip-tags
```

!!! note
    SAM/BAM/CRAM needs the `htslib` feature (on by default). Stdin works for `.cbq` and `.vbq`; `.bq` needs a file path.

## Headers, qualities, and genomes

```bash
# drop headers
bqtools encode reads.fastq -o reads.cbq -H

# drop quality scores
bqtools encode reads.fastq -o reads.cbq -Q
```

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
# every FASTQ file under ./run, written next to its input
bqtools encode -M <(find ./run -name '*.fastq.gz')

# pairs only, at most two levels deep
bqtools encode --paired -M <(find ./run -maxdepth 2 -name '*.fastq.gz')
```

See the [encode reference](../commands/encode.md) for every flag.
