# Changelog

## 0.7.0 (unreleased)

Builds on binseq 0.12 and CBQ format version 2. New cbq files need bqtools 0.7 (binseq 0.12) to read; version 1 files stay readable.

### Features

- `info` on cbq shows a composition table: codec(s), stored and decoded size, compression ratio and share of the file for each attribute, plus overhead; `--view json` adds `columns`, `file_size`, `other_bytes`, `overhead_bytes`, `writer` and `unknown_attributes`
- `info` shows the library that wrote a cbq file and warns about attributes written by a newer binseq
- `info --view blocks` (formerly `--show-headers`) prints a per-block table (codec, stored, decoded, ratio) instead of debug output
- `encode --quality-codec auto|zstd|phrase|trie` and `--header-codec auto|zstd|nametok` choose cbq column codecs
- cbq records can hold up to 8 segments (e.g. R1, R2 and index reads): `encode --segments N` takes N files per record, or N consecutive records with `-I`. `decode --prefix` writes one file per segment (`_R1` .. `_RN`), and `cat`, `sample`, `split`, `revcomp` and `verify` keep every segment. `grep` and `split` match positional patterns in any segment and `grep` writes every segment. `qc` reports every segment (`_R3` files, ...). `pipe` makes one FIFO per segment (`{R3}` in `-x`/`-X` templates)
- `info` on cbq shows the segment count under "Layout" and the file's metadata entries in their own "Metadata" block
- `encode --meta KEY=VALUE` (repeatable) writes entries to the cbq metadata section. A `segments` entry (e.g. `segments=R1,R2,I1`) names the segments: `decode --prefix` and `grep --prefix` write `{prefix}_I1` etc. (encode rejects a `segments` entry that does not give one unique name per segment; on read, invalid names fall back to `R1`..`RN` with a warning)
- `cat`, `sample`, `split` and `revcomp` keep the input's cbq metadata; `cat` keeps the entries every input stores with the same value and warns about the rest
- `cat`, `sample`, `split` and `revcomp` take `--meta KEY=VALUE` (repeatable, cbq output) to set an entry on the output, replacing the input's value for that key
- `info --view meta` prints the cbq metadata entries, one `KEY=VALUE` per line (`<path>\tKEY=VALUE` with several inputs)
- per-record tags in cbq files (binseq 0.12) are kept by `cat`, `sample`, `split` and `revcomp`, and `info` lists their codecs and sizes. `verify` includes them in the checksum (`--skip-tags` to leave them out); checksums of files without tags are unchanged. FASTQ/FASTA/TSV output drops them
- `encode` stores the tags of SAM/BAM/CRAM input in cbq files, byte for byte (`--skip-tags` to leave them out). With `-I`, a record stores the tags of both mates together; where they differ on a tag, the first mate's value is kept, with a warning
- `encode` stores the `@HD` (without its sort order), `@RG`, `@PG` and `@CO` header lines of SAM/BAM/CRAM input in the `sam_header` metadata entry of cbq files (`--skip-tags` leaves them out too). `cat` merges the headers of its inputs. `info` shows a line count for multi-line metadata values, and `info --view meta` prints their newlines as `\n`
- `info` scans cbq block headers on all CPUs (`-T` to limit) with readahead off: several times faster on large files
- `decode`, `grep`, `qc`, `verify` and `sample --fraction` read a cbq stream from stdin with `-` (e.g. `curl … | bqtools decode -`); on a stream `--span` needs an end bound. `revcomp`, `split`, `pipe`, `sample --num` and binseq output from `sample` still need a file
- `grep -e/--pattern SEG:PATTERN` and `grep`/`split --seg-file SEG:PATH` search one segment, or several: `SEG` is a 1-based index, a `segments` metadata name, or a comma list (`-e 1:ACGT`, `-e I1:ACGT`, `-e 1,3:ACGT`)
- `grep -o out.cbq` writes the matching records to a cbq file (tags and metadata kept; `--meta KEY=VALUE` sets entries), from any file input
- `-s/--seg` selects the segments **written**, by index or name, as a comma list (`-s 3`, `-s R1,I1`); `all` (the default) keeps every segment. It applies to FASTX and BINSEQ output alike in `decode`, `grep`, `sample`, `cat`, `revcomp` and `split` (BINSEQ output needs cbq, whose `segments` entry then names the kept segments), and selects what `verify` checksums
- `-t/--target` selects the segments **acted on**: where `grep`/`split` search positional and `--file` patterns (default: any segment; `SEG:` patterns keep their own segments), and which segments `revcomp` reverse complements (default: all)

### Migrating from 0.6

| 0.6 | 0.7 |
| --- | --- |
| `decode`/`sample -m 1`, `verify -M 1` | `-s 1` |
| `grep -m 1` (searched and wrote R1) | `grep -t 1 -s 1` (`-s` alone only selects what is written) |
| `revcomp -M 2` | `revcomp -t 2` |
| `--mate both` | `--seg all` (the default) |
| `grep -r PAT`, `grep -R PAT` | `grep -e 1:PAT`, `grep -e 2:PAT` |
| `grep`/`split --sfile F`, `--xfile F` | `--seg-file 1:F`, `--seg-file 2:F` |
| `decode reads.cbq` printing TSV | `decode reads.cbq -f t` (stdout is now FASTQ) |
| `cat`/`revcomp`/`sample`/`split` keeping the input's mode | cbq by default; `-o out.vbq` for vbq input |
| `split --basepath DIR` | `split -o DIR` |
| `encode -A` | dropped; cbq keeps Ns, headers and qualities by default |
| `encode -p a`, `-S 4`, `-u` | `--policy a`, `--bitsize 4`, `--uncompressed` |
| `encode -r DIR`, `--depth 2` | `encode -M <(find DIR -maxdepth 2 -name '*.fq.gz')` |
| `encode gs://bucket/x.fq.gz` (`gcs` feature) | download first, e.g. `gcloud storage cp` |
| `info -n`, `-j`, `--show-index`, `--show-headers` | `info --view num`, `json`, `index`, `blocks` |
| `verify --json` key `mate` | `seg` |

### Changes

- **Breaking:** `grep -r/--reg1`, `-R/--reg2`, and `grep`/`split --sfile`/`--xfile` are removed: use `-e 1:PATTERN`, `-e 2:PATTERN`, `--seg-file 1:PATH`, `--seg-file 2:PATH`
- **Breaking:** `--mate` (`-m` in `decode`/`grep`/`sample`, `-M` in `revcomp`/`verify`) is now `-s/--seg`, and its `both` value is `all`. `verify --json` reports it as `seg`
- **Breaking:** `cat`, `revcomp`, `sample` and `split` write cbq (with default codec settings) whatever the input mode, unless `-o` ends in `.bq`/`.vbq`, which needs input of that mode. `split` always writes cbq. `cat` accepts inputs of mixed modes that have the same segment count, and keeps qualities, headers and flags only if every input stores them
- **Breaking:** `decode`, `grep` and `sample` write FASTQ to stdout by default (FASTA for files without qualities) instead of TSV; use `-f t` for TSV
- **Breaking:** `encode -A/--archive` is removed. The bq/vbq-only `--policy`, `--bitsize` and `--uncompressed` lose their short flags (`-p`, `-S`, `-u`) and are hidden from `--help`
- **Breaking:** `split --basepath` is now `-o/--outdir`
- **Breaking:** `encode -r/--recursive` and `--depth` are removed: list the files in a manifest instead, e.g. `encode -M <(find DIR -name '*.fq.gz')`
- **Breaking:** `info --num`, `--json`, `--show-index` and `--show-headers` are replaced by `--view num|json|index|blocks` (default `summary`). `grep`/`split --no-dfa` is hidden from `--help`
- **Breaking:** the `gcs` feature and `gs://` inputs are removed, until cloud (GCS/S3) input gets dedicated support
- `encode` runs on binseq's FASTX encoder. `--ordered --collate` now keeps input order across files (before, groups ran concurrently, so it didn't). `--segments N -I` works for N > 2. A file count that is not a multiple of `--segments` is refused. The log reads the record count back from the output file, and the separate "Skipped N records" line is gone

- cbq output decides its quality codec once from the start of the input, so all threads write the same codec (not yet for SAM/BAM/CRAM input)
- `info --view json` no longer has `compression_level` for cbq (it is per column now; see `columns[].codecs`); `paired` is replaced by `segments`, and `metadata` lists the key-value pairs
- `qc` summary and `--json` show the segment count (`segments`) instead of `paired`
- writing bq and vbq is deprecated (binseq 0.12) and logs a warning; reading them stays supported

### Fixes

- `cat` on cbq accepts inputs that differ only in format version, writer or compression level

### Dependencies

- `binseq` 0.11 → 0.12
- drop `walkdir`

## 0.6.1

### Features

- `sample -n` keeps an exact number of records, chosen uniformly at random within `--span`. It conflicts with `-F` and is reproducible with `--seed`

### Fixes

- `encode` uses `paraseq` 0.6.1 and tests multithreaded SAM input
- `verify` corruption test tries several offsets instead of one

### Dependencies

- `paraseq` 0.6.0 → 0.6.1
- add `fixedbitset`

## 0.6.0

A dependency-refresh and internal cleanup release, with a grep engine consolidation, a few bug fixes, and a few new flags (`pipe --span`, `qc --json`, BINSEQ output for `sample`). Also, `encode` no longer logs an `error!` line before bailing, so those errors now print once, via `anyhow`. The work landed as stacked PRs (#7–#80) on `dev-0.6.0`.

### Features

- `pipe` supports `--span` to restrict processing to a range of records (#80)
- `qc --json` also writes `summary.json` with an overview and per-module summaries (#95)
- `sample -o out.{bq,vbq,cbq}` writes a BINSEQ file, keeping the input mode (#101)
- `verify` accepts multiple inputs and prints one line per file (#106)

### Fixes

- `grep` rejects extended patterns on single-end input instead of accepting them
- `grep` fuzzy matching skips empty sequences
- `pipe` errors when the output path already exists and is not a fifo. Symlinks are not followed (#76)
- `grep` skips blank lines in plain-text pattern files instead of matching every record (#93)
- `grep` rejects `-c` with `-C`, `-F` and `-P` (#99)
- `encode` rejects `--pipe` in batch mode and removes the partial output of a failed single encode (#94)
- `revcomp`, `decode`, `split` and `grep` validate `--span` before creating output (#96)
- `verify` errors when the skip flags leave no fields the file stores (#97)
- `info --show-headers` skips non-CBQ inputs with a warning instead of panicking (#98)
- `pipe --help` no longer renders `{n}` as a line break (#100)
- `split --xfile` is rejected on single-end input (#102)
- `encode` reads SAM/BAM/CRAM from stdin (#105)

### Dependencies

- upgrade dependencies, with no breaking changes (#7)
  - `binseq` 0.9.6 → 0.10.0
  - `xxhash-rust` 0.8.18 → 0.8.19
- drop `is-terminal` in favor of `std::io::IsTerminal` (#8)
- drop `num_cpus` in favor of `std::thread::available_parallelism`, which falls back to 1 (#9)
- drop `parking_lot` in favor of `std::sync::Mutex` (#10)
- move `niffler` to `dev-dependencies`, since only test helpers use it (#11)
- drop `nix` in favor of `libc` for fifo creation (#76)
- drop `memmap2`, and with it an `unsafe` mmap. `cat` now copies the file tail with `seek` + `io::copy` (#28)

### Internal refactors

Behavior is unchanged. The changes remove duplicated code and simplify each subcommand.

- **shared plumbing**
  - inline the gzip and zstd passthrough helpers into `compress_passthrough` (#13)
  - simplify `match_output` (#14) and `create_fifos` (#16)
  - dedupe the `BoxedWriter` alias (#15)
  - use `fs::create_dir_all` instead of `make_directory` (#17)
  - inline single-use fuzzy helpers (#18)
  - simplify the output option accessors (#19) and input helpers (#20)
  - add a shared writer builder based on the input header (#34)
  - add a shared placeholder quality fill (#22)
  - add `SplitWriter::write_batch` (#21)
- **decode and sample**
  - simplify decode writers and options (#23)
  - build `sample` on the decode processor (#25)
- **cat**
  - share the header check across formats (#27)
- **info**
  - `--num` reads the record count directly instead of building the full info (#29)
  - add a `section()` banner helper (#29)
- **verify**
  - accumulate the checksum atomically (#31)
  - simplify record hashing (#32) and field and mate labels (#33)
- **revcomp**
  - simplify record building (#36)
- **pipe**
  - build record pairs once (#38)
  - simplify consumer spawning (#39) and the processor (#40)
  - trim helpers (#41)
- **encode**
  - dedupe `encode_collection` calls (#43)
  - simplify the encoder processor (#44)
  - drop the debug interval counter (#45)
  - share the first-records length probe (#46)
  - share the writer builder and finish step (#47)
  - simplify file queueing (#48) and output naming (#49)
  - drop duplicate error logs before bailing (#50)
- **split**
  - simplify setup (#52)
  - share alias binning across splitters (#53)
  - simplify the processor (#54)
- **grep** (#63–#77)
  - share one pattern engine between `-P` and `split`, and run the filter on it
  - share pattern sets and the aho-corasick builder between `grep` and `split`
  - write colored output through the shared record writer
  - store match ranges in a vec, use atomics for shared counts, and simplify range parsing and slicing
  - drop the pattern collection drain and unused `pattern_strings`
- **cli**
  - resolve `--span` through `InputBinseq::range`
- **qc**
  - build modules directly from `QcOptions` and delete `qc/config.rs` (#56)
  - share TSV writing and stats (#57)
  - share read-pair plumbing (#58)
  - collapse module dispatch (#59)
  - trim leftovers (#60)

### Tests and docs

- share test helpers for pipe (#42), split (#55), sample, and encode (`testutils`, #26)
- reuse the decode helper across tests (#24)
- merge revcomp tests (#37)
- fold encode specialization tests into one (#51)
- trim the info record count test (#30)
- add tests covering encode output naming
- add grep behavior guardrail tests and a `bench_grep` timing example
- use lowercase "htslib" in docs
