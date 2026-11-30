# Roadmap

Updated 2026-11-30. PairedEndMerger implements an original, ungapped,
quality-aware merging method (see [method](src/method.md)). External tools are
used only to compare outputs during validation, never as sources of code.

| Milestone | Status |
| --- | --- |
| M0 Scaffold | Complete: metadata, source structure, tests, MIT license |
| M1 Method contract | Complete: [method specification](src/method.md); defaults not yet calibrated |
| M2 Single-pair merger | Complete: rational consensus oracle, independent offset oracle, known fragments |
| M3 Streaming FASTQ | Complete: FASTX/gzip streaming, mate IDs, accounting, staged outputs, rollback |
| M4 Validation | Partial: synthetic truth tables and one public real-read comparison; broad calibration pending |
| M5 Performance | Partial: ordered bounded parallel batches; profiling, memory and scaling benchmarks pending |
| M6 Usability and release | Partial: Documenter, CI (Julia 1.10/1, Linux/Windows), JET/Aqua clean; CLI and registration pending |

## Scope

Accept R1/R2 in their original orientations, find a supported ungapped overlap,
compute a consensus and its qualities, and account for every input pair. The
target is substitution-dominated short reads. Indel-aware merging is a separate
future decision: do not silently align through indels or claim long-read support.

| Layer | Location | Responsibility |
| --- | --- | --- |
| Configuration | `src/options.jl` | Validate parameters independently of input files |
| Pair API | `src/merge.jl` | Input contract, orientation, orchestration and result |
| Overlap search | `src/overlap.jl` | Enumerate and rank ungapped candidate offsets |
| Consensus | `src/consensus.jl` | Base calls and quality calculation |
| File API | `src/fastq.jl` | FASTX records, pairing, bounded batches, statistics and outputs |

Keep the exhaustive search as the correctness reference: any faster search
or prefilter must be compared with it for lost or changed merges.

## Remaining work

### Validation (M4)

- Truth-labelled synthetic fragments across insert lengths, GC content,
  repeats, quality profiles and substitution rates, including non-overlapping
  and shuffled mates. Report false merges, missed merges and consensus errors,
  not only percent merged.
- More public real paired-end amplicon datasets after primer removal; keep
  private data out of the repository.
- Calibrate or justify the defaults (`min_score`, `min_score_gap`, mismatch
  limits) against simulated false-merge rates.
- Distinguish fixture coverage, measured agreement and proven guarantees.

### Performance (M5)

- Follow `benchmark/README.md`: profile parsing, decompression, search,
  consensus and writing before optimizing.
- Show identical results at 1/2/4 threads and bounded memory on growing inputs.

### Usability and release (M6)

- A CLI using the same options, exiting nonzero on malformed input or I/O failure.
- Choose a release version and check General registry rules before registration.
  Tags, releases and registration are separate decisions.
