"""
    MergeResult

Single-pair outcome. `merged`, `reason`, `sequence`, `quality`, `overlap`,
`mismatches`, `offset` and `score` describe the decision. Rejected pairs have
`nothing` for sequence/quality; candidate diagnostics may still be populated.
`offset` is the zero-based start of reverse-complemented R2 relative to R1.
See `docs/METHOD.md` for rejection reasons and scoring.
"""
struct MergeResult
    merged::Bool
    reason::Symbol
    sequence::Union{Nothing,String}
    quality::Union{Nothing,String}
    overlap::Int
    mismatches::Int
    offset::Int
    score::Float64
end

reject(reason, c::Candidate) = MergeResult(false, reason, nothing, nothing,
                                          c.overlap, c.mismatches, c.offset, c.score)

"""
    merge_pair(sequence1, quality1, sequence2, quality2; options=MergeOptions())

Merge an ungapped pair in original sequencer orientations, returning
`MergeResult`. R2 is reverse-complemented internally with its quality order.
ASCII A/C/G/T/N (case-insensitive) and explicit Phred encoding are required.
Malformed input throws `ArgumentError`; ordinary non-merges return a reason.
Empty valid reads return `:too_short`. Native experimental method: no VSEARCH
parity or calibrated false-merge guarantee is claimed.
"""
function merge_pair(sequence1::AbstractString, quality1::AbstractString,
                    sequence2::AbstractString, quality2::AbstractString;
                    options::MergeOptions=MergeOptions())
    a, qa = validated_read(sequence1, quality1, options)
    reverse_seq, reverse_qual = validated_read(sequence2, quality2, options)
    b = [COMPLEMENTS[x] for x in Iterators.reverse(reverse_seq)]
    qb = reverse(reverse_qual)
    min(length(a), length(b)) >= options.min_overlap ||
        return MergeResult(false, :too_short, nothing, nothing, 0, 0, 0, -Inf)
    c, runner_up = best_overlap(a, qa, b, qb, options)
    c = c::Candidate
    c.score >= options.min_score || return reject(:low_score, c)
    c.score - runner_up > 1e-10 && c.score - runner_up >= options.min_score_gap ||
        return reject(:ambiguous, c)
    c.mismatches <= options.max_mismatches &&
        c.mismatches / c.overlap <= options.max_mismatch_rate ||
        return reject(:too_many_mismatches, c)
    # R1's start and oriented R2's end anchor the physical insert. R1 may
    # read through its right end even when R2 starts inside R1 (containment).
    staggered = c.offset < 0
    staggered && !options.allow_stagger && return reject(:staggered, c)
    first = 0
    last = c.offset + length(b)
    seq = UInt8[]; qual = UInt8[]
    sizehint!(seq, last - first); sizehint!(qual, last - first)
    for coordinate in first:(last - 1)
        i = coordinate + 1; j = coordinate - c.offset + 1
        if 1 <= i <= length(a) && 1 <= j <= length(b)
            base, q = consensus_base(a[i], qa[i], b[j], qb[j], options.max_quality)
        elseif 1 <= i <= length(a)
            base, q = a[i], qa[i]
        else
            base, q = b[j], qb[j]
        end
        base == 0x4e && (q = 0)
        push!(seq, base); push!(qual, UInt8(q + options.phred_offset))
    end
    MergeResult(true, :merged, String(seq), String(qual), c.overlap,
                c.mismatches, c.offset, c.score)
end
