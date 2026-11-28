"""
    PairedEndMerger

Specialized paired-end read merging in Julia.

Ungapped, quality-aware pair merging and bounded streaming FASTQ processing.
See `docs/METHOD.md` for assumptions and `docs/PLAN.md` for validation status.
"""
module PairedEndMerger

import FASTX
using CodecZlib: GzipDecompressorStream, GzipCompressorStream

export MergeOptions, MergeResult, MergeStats, merge_pair, merge_fastq

include("options.jl")
include("consensus.jl")
include("overlap.jl")
include("merge.jl")
include("fastq.jl")

end # module PairedEndMerger
