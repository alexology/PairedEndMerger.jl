# Uniform prior; independent symmetric substitution errors. Q0 is uninformative.
const BASES = UInt8[0x41, 0x43, 0x47, 0x54]
const COMPLEMENTS = Dict(0x41 => 0x54, 0x43 => 0x47, 0x47 => 0x43,
                         0x54 => 0x41, 0x4e => 0x4e)

function validated_read(sequence::AbstractString, quality::AbstractString, options)
    isascii(sequence) && isascii(quality) || throw(ArgumentError("reads must contain ASCII only"))
    seq = collect(codeunits(uppercase(sequence)))
    qual = collect(codeunits(quality))
    length(seq) == length(qual) || throw(ArgumentError("sequence and quality lengths differ"))
    all(b -> b in (0x41, 0x43, 0x47, 0x54, 0x4e), seq) ||
        throw(ArgumentError("sequence alphabet must be A/C/G/T/N"))
    all(q -> options.phred_offset <= q <= 126, qual) ||
        throw(ArgumentError("quality byte outside configured Phred encoding"))
    seq, Int.(qual) .- options.phred_offset
end

@inline function likelihood(base::UInt8, q::Int)
    base == 0x4e && return (0.25, 0.25, 0.25, 0.25)
    e = min(0.75, exp10(-q / 10))
    ntuple(i -> BASES[i] == base ? 1 - e : e / 3, 4)
end

@inline function evidence(a, qa, b, qb)
    pa = likelihood(a, qa); pb = likelihood(b, qb)
    log(4 * sum(pa[i] * pb[i] for i in 1:4))
end

function consensus_base(a, qa, b, qb, cap)
    pa = likelihood(a, qa); pb = likelihood(b, qb)
    weights = ntuple(i -> pa[i] * pb[i], 4)
    top = maximum(weights)
    count(==(top), weights) == 1 || return (0x4e, 0)
    index = findfirst(==(top), weights)::Int
    # Sum alternatives directly to avoid 1-p cancellation at high qualities.
    error_probability = sum(weights[i] for i in 1:4 if i != index) / sum(weights)
    q = min(cap, round(Int, -10 * log10(error_probability)))
    BASES[index], q
end
