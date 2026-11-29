# Changelog

## 0.1.0-DEV

- Fix containment clipping to preserve valid R1 prefixes and oriented R2
  suffixes, using the inferred physical insert boundaries.
- Add pinned VSEARCH 2.32.0 acquisition/comparison tools, synthetic edge cases
  and a public 1,500-pair DADA2 fixture comparison. Document intentional
  equal-quality consensus differences rather than claiming complete parity.
- Implement exhaustive ungapped overlap search with quality-aware likelihood
  evidence, explicit ambiguous-overlap rejection and optional staggered clipping.
- Add posterior base consensus, configurable output quality cap and explicit
  Phred+33/+64 input/output encoding.
- Add FASTX-based streaming of plain/gzip paired FASTQ, mate checks, statistics,
  separate unmerged outputs and ordered bounded parallel batches.
- Stage outputs and publish without overwrite using filesystem hard links;
  roll back files created by the call on handled publication errors.
- Add independent consensus/overlap oracles, known-fragment and negative-control
  tests, compression/error/rollback tests and reproducible synthetic evaluation.
- Document the native method and remaining external-validation/release work.

Experimental defaults remain uncalibrated. Complete VSEARCH parity, broad
real-data calibration, indel alignment, a CLI and release infrastructure remain
outside the implemented scope.
