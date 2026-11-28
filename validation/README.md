# Validation protocol (planned)

Native-method tests and a reproducible synthetic evaluation were run on
2026-11-28 (Windows, Julia 1.13.4, FASTX 2.2.0, CodecZlib 0.7.9).
No VSEARCH comparison or real-data biological validation has been run.

Run `julia --project=. validation/synthetic.jl 1000`. Seed 20261128, 90-base
random fragments, 65-base reads with 40-base true overlap:

| Scenario | Pairs | Accepted | Consensus differs from truth | Wrong offset |
| --- | ---: | ---: | ---: | ---: |
| Exact reads | 1000 | 1000 | 0 | 0 |
| Independent 1% substitutions, Q20 | 1000 | 999 | 744 | 0 |
| Unrelated mates | 1000 | 0 | 0 | 0 |

Consensus differences include N calls at conflicting equal-quality positions
and errors in regions covered by only one read. This is not denoising; a
correct offset does not imply an error-free consensus. The small simulation
does not establish a population false-merge rate or validated defaults.

Both the direct suite (with bounds checking) and isolated `Pkg.test()` passed
**1800/1800** assertions with four Julia threads. Tests compare consensus with
exact rational posterior enumeration and
overlap scores with an independent coordinate-based oracle. File tests cover
compression, IDs/counts, output preservation, rollback and ordered 1/2/4-thread
results. No external compatibility is inferred from these checks. Julia 1.10,
Linux, real reads and VSEARCH have not yet been tested.

Use a pinned release of [VSEARCH](https://github.com/torognes/vsearch) and its
[`--fastq_mergepairs` documentation](https://torognes.github.io/vsearch/dev/commands/vsearch-fastq_mergepairs.1.html)
as the first external reference. The linked development manual can change;
archive the matching release documentation/version with each comparison.
Do not infer compatibility from similarly named options or defaults.

Record executable version, SHA-256, operating system, full command line,
fixture-generation seed, fixture checksums and option mapping. Store generated
comparisons under ignored `validation/results/`. Future redistributable test
fixtures must be synthetic or explicitly public, with their provenance.

Compare independently:

1. Accepted/rejected pairs and corresponding read identifiers.
2. Consensus sequence, strand and length.
3. Decoded qualities and encoded FASTQ bytes.
4. Order of merged and unmerged outputs, and preservation of rejected mates.
5. Counts and diagnostics where the two tools expose comparable information.

Cover exact/short/long/no overlaps; threshold boundaries; mismatches at unequal
and equal qualities; repeated/low-complexity sequences; ambiguous bases;
contained/staggered reads; unequal read lengths; unrelated mates; empty and
malformed inputs; plain/gzip files; and multiple thread counts.

Supplement tool agreement with truth-labelled synthetic fragments and real
data. Report false merges and consensus errors alongside merge yield.
An intentional difference needs a minimal fixture and a written explanation;
an unexplained difference blocks a compatibility claim.
