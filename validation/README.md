# Validation and external comparison

PairedEndMerger implements its own method (see `docs/src/method.md`); no code
from other mergers was copied or translated. VSEARCH is used here only as an
independently developed executable whose outputs are compared with ours.

Native-method tests and a reproducible synthetic evaluation were run on
2026-11-28 (Windows, Julia 1.13.4, FASTX 2.2.0, CodecZlib 0.7.9).
On 2026-11-29 this was extended with a pinned VSEARCH comparison on synthetic
reads and one public real-read fixture. This is a comparison of implementations,
not broad biological calibration or a claim of complete VSEARCH compatibility.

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

The 2026-11-29 direct suite (with bounds checking) and isolated `Pkg.test()`
both passed **1807/1807** assertions with four Julia threads. Tests compare consensus with exact rational
posterior enumeration and overlap scores with an independent coordinate-based
oracle. File tests cover
compression, IDs/counts, output preservation, rollback and ordered 1/2/4-thread
results. Julia 1.10 and Linux have not yet been tested.

## Pinned external oracle

Use the official [VSEARCH 2.32.0 release](https://github.com/torognes/vsearch/releases/tag/v2.32.0).
The Windows x86-64 archive includes the matching manual. Acquire it with
`powershell -NoProfile -ExecutionPolicy Bypass -File validation/get_vsearch.ps1`.
The script verifies these SHA-256 values before returning the executable path:

```
vsearch-2.32.0-win-x86_64.zip
50ead8474607a325c9021bae890f10d0fa296489d5c266a4dc621e23b98637cf
bin/vsearch.exe
309190c6299a027e9e66366ca24aaa3fa27ef81cc235c8023271c7e8448bc65d
```

`compare_vsearch.jl` requires version 2.32.0, records binary/input checksums and
full commands in `metadata.toml`, and writes `pairs.tsv`, `summary.tsv`, logs
and native/external FASTQ outputs. Result directories must not already exist.
It verifies external pair accounting and byte-identical merged/unmerged outputs
at 1 and 4 VSEARCH threads, and native file/pair API equivalence.

```sh
julia --project=. --threads=4 validation/compare_vsearch.jl .tmp/vsearch-oracle/vsearch-2.32.0-win-x86_64/bin/vsearch.exe validation/results/synthetic
```

The default corpus has 100 pairs each of: exact overlap, equal-quality mismatch,
unequal-quality mismatch, one N, staggered reads, containment, minimum overlap,
repeats, Q0 reads and unrelated mates (seed 20261129). Set environment variable
`PEM_ALLOW_STAGGER=true` to repeat with staggered merging enabled.

Append two input paths to compare existing paired FASTQ files instead. IDs must
be identical and unique across mates in this comparison harness. The real-read
check used `sam1F.fastq.gz` and `sam1R.fastq.gz` from the public
[DADA2 extdata fixture](https://github.com/benjjneb/dada2/tree/b61fe2e90115be08e78a01a16af89fd21402ca42/inst/extdata).
They are not redistributed in this package and were used unmodified. Checksums:

```
sam1F.fastq.gz f670b674d9a066314760a7ff0b3850264602b0050d19692438c3fe179efa6544
sam1R.fastq.gz ee11adfb81fb0cb4f972b92bedb91a9e94ac694d2900ade4111421ad220d7372
```

Comparison settings: Phred+33, overlap >=20, <=5 mismatches and <=10%, output
overlap quality cap 41, minimum read/merged length 1, maximum Ns 1000 and input
quality cap 93 in VSEARCH. Native minimum evidence 10 and score gap 3 have no
claimed VSEARCH equivalent. Native defaults match the listed common thresholds.

| Dataset | Pairs | Native accepted | VSEARCH accepted | Shared accepted | Same sequence and qualities |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synthetic, staggered disabled | 1000 | 600 | 600 | 600 | 500 |
| Synthetic, staggered enabled | 1000 | 700 | 700 | 700 | 600 |
| Public DADA2 reads, staggered disabled | 1500 | 693 | 693 | 693 | 692 |

All acceptance decisions agree in these comparisons. The synthetic differences
are exactly the 100 equal-quality mismatch pairs: the native posterior has
equal modes and emits N/Q0, while VSEARCH selects a concrete base. The sole
real-fixture difference is the same policy: an A/G conflict at equal Q11,
merged position 208, becomes N/Q0 natively and G/Q3 in VSEARCH.

The first comparison exposed a containment bug in the initial native method:
intersection-only clipping discarded a valid R1 prefix or oriented R2 suffix.
Output now spans the inferred insert from R1's start to oriented R2's end.
Known-coordinate regression tests cover both containment directions and both
opposite-end overhangs. Containment and staggered synthetic outputs now agree
with VSEARCH under their respective permissions.

Other intentional contract differences remain: native input checks validate
mate IDs, and rejected native records preserve original N quality bytes.
VSEARCH's manual describes positional pairing and normalizes N qualities to Q0.
These checks do not establish agreement across all quality encodings, options,
platforms, insert lengths or sequencing technologies; no reference truth is
available for the public reads.

## Further validation

For further comparisons, consult [VSEARCH](https://github.com/torognes/vsearch) and its
[`--fastq_mergepairs` documentation](https://torognes.github.io/vsearch/dev/commands/vsearch-fastq_mergepairs.1.html)
to map options. The linked development manual can change;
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
