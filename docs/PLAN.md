# Implementation plan

Status: **Native pair/file merger implemented; initial external comparison complete.**
Updated 2026-11-29. The user authorized continued development and a local Git
commit; remote publication remains outside this request.

| Milestone | Current evidence and remaining work |
| --- | --- |
| M0 | Complete: metadata, source structure, tests and documentation |
| M1 | Native specification in `METHOD.md`; VSEARCH 2.32.0 pinned; broad calibration pending |
| M2 | Implemented with rational consensus oracle, independent offset oracle and known fragments |
| M3 | FASTX/gzip streaming, IDs, accounting, staged outputs and handled-error rollback implemented |
| M4 | Pinned synthetic/public DADA2 comparisons, explained consensus differences and containment regression; broad calibration pending |
| M5 | Bounded parallel batches and ordering tests; profiling/memory/scaling benchmarks pending |
| M6 | Documentation updated; CLI, CI, package quality tools and integration pending |

## Scope and architecture

Build an independent Julia package for direct paired-end merging of short
reads. Accept R1/R2 in their original orientations, find a supported overlap,
compute a consensus and its qualities, and account for every input pair.
The first implementation targets substitution-dominated short reads and
ungapped overlaps. Indel-aware merging is a separate future decision; do not
silently align through indels or claim long-read support.

The user explicitly chose a specialized package, overriding the earlier
workspace preference against new small packages. Keep existing packages
unchanged. Add to the shared integration environment only after external
validation and dependency checks.

| Layer | Initial location | Responsibility |
| --- | --- | --- |
| Configuration | `src/options.jl` | Validate parameters independently of input files |
| Pair API | `src/merge.jl` | Input contract, orientation, orchestration and result |
| Overlap search | `src/overlap.jl` (M2) | Enumerate/rank ungapped candidate offsets |
| Consensus | `src/consensus.jl` (M2) | Base calls and quality calculation |
| File API | `src/fastq.jl` | FASTX records, pairing, bounded batches and outputs |
| Reporting | `src/stats.jl` (M3) | Counts, rejection reasons and overlap distributions |

Start with a transparent reference implementation. Optimize only after it
provides an independent correctness oracle for faster code. Do not add
NucleotideSearch or Dada2 as dependencies merely to reuse their aligners;
ungapped merging and post-denoising alignment have different requirements.

## M0 - Loadable scaffold

- [x] Package metadata, module, documented API placeholders and validated options.
- [x] Tests for configuration, consensus, overlap geometry and file error handling.
- [x] README, implementation plan and validation/benchmark protocols.
- [ ] License selection, if/when distribution is requested.

The initial scaffold has been extended with FASTX/CodecZlib dependencies and
functional pair/file APIs. No upstream code has been copied or translated.

## M1 - Freeze the scientific and API contracts

Deliver a written method specification before implementing the merger:

1. Define accepted alphabet, lowercase normalization, empty-read policy,
   ambiguous-base handling and quality byte ranges for both encodings.
2. Define candidate offsets, overlap length, ordinary versus staggered
   geometry, overhang clipping, and handling of contained/equal-length reads.
3. Define the scoring model, minimum evidence for an overlap, repetitive
   sequences, tied/near-tied candidates and deterministic tie breaking.
   Mismatch limits alone must not serve as evidence of a unique overlap.
4. Specify the quality-aware consensus model and its assumptions: error
   probabilities, agreement/disagreement, equal-quality ties, ambiguous calls,
   rounding, output cap and encoding. A candidate model is posterior base
   probability under independent errors and a symmetric substitution model;
   assess its limitations and VSEARCH differences explicitly.
5. Define `MergeResult` and `MergeStats`, stable rejection reasons, malformed
   input exceptions and invariants. Accepted results have equal sequence and
   quality lengths; rejected results have no fabricated consensus. Every
   successfully processed input pair is accepted or rejected exactly once.
6. Review the provisional defaults against simulated false-merge rates and
   intended amplicon lengths. Record them as native settings; introduce a
   VSEARCH preset only if its semantics have been verified.
7. Select a VSEARCH release, record exact version/platform/command/checksum,
   and define the comparison scope. Do not promise byte equality in advance.

**Acceptance:** hand-worked overlap/consensus examples, a documented result
schema and rejection vocabulary, and an explicit policy for each edge case.

## M2 - Correct single-pair merger

- Validate sequence/quality lengths and alphabets before computation.
- Reverse-complement R2 and reverse its qualities exactly once.
- Enumerate feasible ungapped offsets exhaustively in the initial reference
  implementation; score, reject ambiguity, apply thresholds and clip geometry.
- Implement consensus separately from candidate selection.
- Cover exact overlap, mismatches at different qualities, boundary overlap,
  no overlap, repeated sequence, Ns, unequal lengths and staggered pairs.
- Use an independent small brute-force oracle and synthetic fragments with
  known coordinates; include unrelated pairs as negative controls.

**Acceptance:** deterministic results; correct coordinates, bases and qualities;
no acceptance caused merely by high qualities on unrelated reads; boundary
and randomized comparisons with the independent oracle all pass. Rejecting
an indel example does not prove universal indel detection: document the limit.

## M3 - Streaming FASTQ and recoverable output handling

- Add FASTX 2 and a gzip backend with explicit compat bounds. Use FASTX for
  parsing and writing; gzip detection follows file contents, not only suffixes.
- Read mates in lockstep, accepting conventional `/1` and `/2` identifiers
  and Illumina mate fields under a documented normalization rule. Mismatched
  IDs, truncated records or unequal record counts are fatal input errors.
- Preserve full headers and the original orientation/quality encoding of
  rejected reads. Document the merged header and output encoding.
- Reserve distinct output paths; detect collisions between inputs, outputs,
  unmerged mates and aliases before opening output files. Refuse overwrite.
- Stage all outputs next to their destinations and publish only after success.
  Roll back files created by the call on handled failures. A multi-file rename
  is not an atomic transaction across process termination or power loss;
  state that limit instead of promising crash-atomic publication.
- Return counts and rejection reasons; keep memory bounded by batch size,
  maximum read length and workers, independently of the number of pairs.

**Acceptance:** plain/gzip round trips; empty inputs; corrupt/truncated gzip;
mate desynchronization; colliding paths; existing files; failure during output
publication; complete cleanup on handled errors. Verify
`pairs_in == pairs_merged + pairs_rejected` for successful runs.

## M4 - External and scientific validation

- Follow `validation/README.md`; use VSEARCH as an executable oracle without
  making it a runtime dependency.
- Compare pair decisions, orientation, sequence, quality bytes and output order
  separately. Record intentional differences with minimal reproductions.
- Generate truth-labelled fragments across insert lengths, GC content,
  repeats, quality profiles and substitution rates. Include non-overlapping
  fragments and shuffled/unrelated mates. Measure false merges, missed merges
  and consensus error, not only percent merged.
- Run a real paired-end amplicon sample after primer removal. Keep private
  input data outside published fixtures; publish reproducible synthetic cases.
- Distinguish fixture coverage, measured agreement and proven guarantees.

**Acceptance:** a reproducible versioned comparison with no unexplained
differences, truth-based accuracy/error tables, and a documented real-data
check. State which settings and cases were actually validated.

## M5 - Parallelism and measured performance

- Add bounded ordered batches and worker-local reusable buffers; a failed
  worker must stop producers, await other workers and clean up outputs.
- Keep file order and biological decisions independent of thread count.
- Profile before choosing prefilters, compressed I/O acceleration or SIMD.
  Any prefilter must be compared with the exhaustive reference for lost merges.
- Follow `benchmark/README.md`; measure parsing, decompression, search,
  consensus and writing as well as the complete workflow.

**Acceptance:** identical results at 1/2/4 threads; propagated worker failures;
bounded-memory evidence on increasing pair counts; reproducible throughput,
wall time, allocation and peak-memory results for equivalent work.

## M6 - Usability, integration and release readiness

- Add a CLI only after the library/file APIs stabilize; use the same options
  and exit nonzero on malformed input or I/O failure.
- Add Documenter and CI on Windows/Linux, Julia 1.10 and current stable;
  pin third-party actions by reviewed commit and document actual support.
- Run package tests, documentation examples, Aqua, JET and ExplicitImports;
  resolve findings or explain reachable limits. Check registration naming
  rules and name collisions using the current General registry.
- Add to `integration/packages.jl` only when merging works and dependencies
  are settled; verify joint loading without modifying other package projects.
- Reconcile the README/status/defaults with the implemented behavior and
  decide version and license before distribution. A VSEARCH source port would
  require a separate license review; output comparison alone is the current plan.

**Acceptance:** tested API/CLI examples, CI matrix passing, package checks
reviewed and validation scope published. Creating a public repository, commit,
push, tag, release or registry submission remains a separately requested action.

## Recommended order

Next: expand synthetic calibration and compare more real paired-end datasets
(M4), then profile memory/throughput (M5). Do not claim
external compatibility or publish before the corresponding checks pass.
