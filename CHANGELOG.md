# Changelog

## 0.1.0-DEV

- Add MIT license, Documenter site (home, method, validation, API) and
  GitHub Actions for tests (Julia 1.10/1, Linux/Windows), documentation,
  CompatHelper and TagBot. The method specification moves to
  `docs/src/method.md`.
- Assert accepted consensus strings when writing merged records, so JET
  static analysis reports no possible errors.
- State that the method is original; VSEARCH appears only as an external
  comparison in `validation/`.
- Fix containment clipping to preserve valid R1 prefixes and oriented R2
  suffixes, using the inferred physical insert boundaries.
- Add validation tools comparing outputs with an external merger (VSEARCH
  2.32.0, used only as a reference executable) on synthetic edge cases and a
  public 1,500-pair DADA2 fixture. Document intentional equal-quality
  consensus differences.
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

Experimental defaults remain uncalibrated. Broad real-data calibration,
indel alignment, a CLI and registration remain outside the implemented scope.
