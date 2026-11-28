using PairedEndMerger
using Test
using Random: MersenneTwister, rand
import FASTX
using CodecZlib: GzipCompressorStream, GzipDecompressorStream

include("options.jl")
include("pairs.jl")
include("fastq.jl")
