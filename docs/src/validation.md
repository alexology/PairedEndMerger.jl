# Validation

The full protocol, scripts and checksums are in
[`validation/README.md`](https://github.com/alexology/PairedEndMerger.jl/blob/main/validation/README.md).
This page summarizes what has been checked and what has not.

## Test suite

The test suite (1807 assertions) compares the consensus with exact rational
posterior enumeration and overlap scores with an independent coordinate-based
oracle. It covers known-coordinate fragments, unrelated-mate negative controls,
contained and staggered geometries, plain/gzip files, mate identifiers,
accounting, failure cleanup, publication rollback and identical output at
1, 2 and 4 threads. CI runs it on Linux and Windows with Julia 1.10 and the
current release.

## Synthetic truth

`validation/synthetic.jl` (seed 20261128): 90-base random fragments, 65-base
reads, 40-base true overlap.

| Scenario | Pairs | Accepted | Consensus differs from truth | Wrong offset |
| --- | ---: | ---: | ---: | ---: |
| Exact reads | 1000 | 1000 | 0 | 0 |
| Independent 1% substitutions, Q20 | 1000 | 999 | 744 | 0 |
| Unrelated mates | 1000 | 0 | 0 | 0 |

Consensus differences include N calls at conflicting equal-quality positions
and errors in regions covered by only one read. A correct offset does not
imply an error-free consensus, and this small simulation does not establish a
population false-merge rate.

## Comparison with an external merger

PairedEndMerger's method is its own; no code from other mergers was copied or
translated. To check behavior against an established, independently developed
tool, outputs were compared with **VSEARCH 2.32.0** (`--fastq_mergepairs`,
official Windows release, checksum-verified). VSEARCH is not a dependency.
Settings: Phred+33, overlap ≥ 20, ≤ 5 mismatches and ≤ 10%, output quality
cap 41.

| Dataset | Pairs | PairedEndMerger accepted | VSEARCH accepted | Both accepted | Identical sequence and qualities |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synthetic edge cases, stagger disabled | 1000 | 600 | 600 | 600 | 500 |
| Synthetic edge cases, stagger enabled | 1000 | 700 | 700 | 700 | 600 |
| Public DADA2 reads (`sam1F`/`sam1R`) | 1500 | 693 | 693 | 693 | 692 |

All acceptance decisions agree. Every sequence difference is an equal-quality
base conflict: PairedEndMerger's posterior has two equal modes and emits N/Q0,
whereas VSEARCH selects a concrete base. Other intentional differences:
PairedEndMerger validates mate identifiers and keeps original N quality bytes
in unmerged records.

These comparisons do not establish agreement across all options, quality
encodings, insert lengths or sequencing technologies, and no reference truth
exists for the public reads.

## Not yet validated

- Broad calibration of the defaults on real data.
- Throughput, memory and scaling benchmarks (`benchmark/README.md`).
- Indels: unsupported, and an indel pair is not guaranteed to be rejected.
