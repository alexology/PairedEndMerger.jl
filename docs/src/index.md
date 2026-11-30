# PairedEndMerger.jl

Specialized paired-end read merging in native Julia for short-read amplicon
and metabarcoding workflows.

This package is part of an experimental effort to use AI to port
bioinformatics and quantitative ecology packages to Julia, with the goal of
creating a unified environment for high performance scientific computing.
High performance is a goal, not a measured guarantee.

!!! warning "Experimental"
    Version 0.1.0-DEV. The merging method is original to this package and its
    defaults are not yet calibrated. Indel alignment is unsupported. The
    package merges raw reads; it does not denoise ASVs or concatenate
    non-overlapping reads.

## Features

- Exhaustive ungapped overlap search with quality-aware likelihood evidence
  and explicit rejection of ambiguous overlaps ([Method](method.md)).
- Posterior base consensus with computed qualities; Phred+33 or Phred+64.
- Streaming plain or gzip FASTQ through FASTX, mate identifier checks,
  per-reason statistics and optional unmerged outputs.
- Ordered, bounded parallel batches: output is identical at every thread count.
- Outputs are never overwritten; files are staged and published only on success.

## Installation

The package is not registered. With Julia 1.10 or later:

```julia
using Pkg
Pkg.add(url="https://github.com/alexology/PairedEndMerger.jl")
```

## Merging one pair

Reads are given in their original sequencer orientations; R2 is
reverse-complemented internally.

```@example pair
using PairedEndMerger

fragment = "ACGTTGCATGCAAGTCCGATAGCTTACGGATCCATGACTGGTACCAGTTGACCTAGGCATTCAGGATCCTAGCATGCTAGTCAGTA"
revcomp(s) = map(c -> Dict('A'=>'T','C'=>'G','G'=>'C','T'=>'A')[c], reverse(s))

r1 = fragment[1:65]
r2 = revcomp(fragment[end-64:end])
q = "I"^65

result = merge_pair(r1, q, r2, q)
(result.merged, result.overlap, result.sequence == fragment)
```

## Merging FASTQ files

```julia
using PairedEndMerger

options = MergeOptions(min_overlap=20, max_mismatches=5,
                       max_mismatch_rate=0.1, min_score=10, min_score_gap=3)

stats = merge_fastq("R1.fastq.gz", "R2.fastq.gz", "merged.fastq.gz";
                    options=options,
                    unmerged=("unmerged_R1.fastq.gz", "unmerged_R2.fastq.gz"),
                    threads=4, batch_size=512)
stats.pairs_merged, stats.reasons
```

Start Julia with `--threads=4` to use four workers. Output directories must
exist and destinations must not; gzip output follows the `.gz` suffix.

## License

MIT.
