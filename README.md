# PairedEndMerger.jl

[![CI](https://github.com/alexology/PairedEndMerger.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/alexology/PairedEndMerger.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://alexology.github.io/PairedEndMerger.jl/dev/)

Specialized paired-end read merging in native Julia for short-read amplicon
and metabarcoding workflows.

This package is part of an experimental effort to use AI to port
bioinformatics and quantitative ecology packages to Julia, with the goal of
creating a unified environment for high performance scientific computing.
High performance is a goal, not a measured guarantee.

## Status

**Experimental 0.1.0-DEV.** Single-pair merging and streaming FASTQ/gzip
processing are implemented. The native method uses exhaustive ungapped
overlap search, quality-aware evidence and posterior consensus. It rejects
ambiguous overlaps, checks paired identifiers, and can save unmerged mates.
Bounded batches support ordered parallel computation.

The method is original to this package: no code from other mergers has been
copied or translated. Synthetic tests cover geometry, qualities, an
independent overlap oracle, negative controls, file errors, output rollback
and thread equivalence. Defaults are provisional. For comparison only, outputs
were checked against an established merger (VSEARCH 2.32.0) on synthetic
cases and 1,500 public paired reads; see [validation](validation/README.md).
This is **not a calibrated false-merge guarantee**. Indel alignment is
unsupported. This merges raw reads; it does not denoise ASVs or concatenate
disjoint reads.

See the [documentation](https://alexology.github.io/PairedEndMerger.jl/dev/),
the [method and API contracts](docs/src/method.md) and the
[roadmap](docs/PLAN.md).

## Installation

Requires Julia 1.10 or later. The package is not registered; install it from
GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/alexology/PairedEndMerger.jl")
```

## Usage

Start Julia with `--threads=4` to use four workers.

```julia
using PairedEndMerger

options = MergeOptions(min_overlap=20, max_mismatches=5,
                       max_mismatch_rate=0.1, min_score=10, min_score_gap=3)

# Original sequencer orientations; R2 is reverse-complemented internally.
pair = merge_pair(sequence1, quality1, sequence2, quality2; options=options)
if pair.merged
    println(pair.sequence)
else
    println(pair.reason)
end

stats = merge_fastq("R1.fastq.gz", "R2.fastq.gz", "merged.fastq.gz";
                    options=options,
                    unmerged=("unmerged_R1.fastq.gz", "unmerged_R2.fastq.gz"),
                    threads=4, batch_size=512)
@assert stats.pairs_in == stats.pairs_merged + stats.pairs_rejected
```

Accepted alphabet: A/C/G/T/N, case-insensitive. Quality encoding is explicit
(`phred_offset=33` or `64`); output uses that offset. Full R1 descriptions are
retained for merged reads. Unmerged records keep their original headers,
orientation and quality bytes. Input gzip is detected from magic bytes;
output compression follows the `.gz` suffix. FASTX supports four-line FASTQ.

Output directories must exist. Existing destinations are refused. Files are
staged and published without overwrite, with rollback on handled failures.
Publication requires filesystem hard links (tested on NTFS), and is not
transactional across process crashes. `threads` cannot exceed Julia's worker
thread count. The library closes streams and awaits workers on errors.

Dependencies are FASTX 2 and CodecZlib 0.7.

## License

MIT; see [LICENSE](LICENSE).
