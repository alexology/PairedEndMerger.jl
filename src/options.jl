"""
    MergeOptions(; min_overlap=20, max_mismatches=5, max_mismatch_rate=0.1,
                   allow_stagger=false, phred_offset=33, min_score=10.0,
                   min_score_gap=3.0, max_quality=41)

Immutable native-method settings. Both mismatch limits must pass; N counts as
a mismatch even against N. `min_score` is the minimum overlap log likelihood
ratio against unrelated uniform bases. `min_score_gap` is the required lead
over the second candidate; exact ties are always rejected. `max_quality`
caps computed overlap qualities, not original non-overlap qualities.

`phred_offset` is 33 or 64. A reverse-read overhang left of R1 is rejected
unless `allow_stagger`. Output spans R1's start through oriented R2's end;
read-through beyond these insert boundaries is clipped, preserving valid
single-read flanks in contained pairs. Defaults are provisional, not a VSEARCH
preset. See `docs/METHOD.md`.
"""
struct MergeOptions
    min_overlap::Int
    max_mismatches::Int
    max_mismatch_rate::Float64
    allow_stagger::Bool
    phred_offset::Int
    min_score::Float64
    min_score_gap::Float64
    max_quality::Int

    function MergeOptions(; min_overlap::Integer=20, max_mismatches::Integer=5,
                          max_mismatch_rate::Real=0.1, allow_stagger::Bool=false,
                          phred_offset::Integer=33, min_score::Real=10.0,
                          min_score_gap::Real=3.0, max_quality::Integer=41)
        for (name, value) in ((:min_overlap, min_overlap), (:max_mismatches, max_mismatches),
                              (:phred_offset, phred_offset), (:max_quality, max_quality))
            value isa Bool && throw(ArgumentError("$name must be an integer, not Bool"))
            typemin(Int) <= value <= typemax(Int) || throw(ArgumentError("$name is out of range"))
        end
        min_overlap > 0 || throw(ArgumentError("min_overlap must be positive"))
        max_mismatches >= 0 || throw(ArgumentError("max_mismatches must be nonnegative"))
        isfinite(max_mismatch_rate) && 0 <= max_mismatch_rate <= 1 ||
            throw(ArgumentError("max_mismatch_rate must be finite and in [0, 1]"))
        phred_offset in (33, 64) || throw(ArgumentError("phred_offset must be 33 or 64"))
        for (name, value) in ((:min_score, min_score), (:min_score_gap, min_score_gap))
            isfinite(value) && 0 <= value <= floatmax(Float64) ||
                throw(ArgumentError("$name must be finite and nonnegative"))
        end
        0 <= max_quality <= 126 - phred_offset ||
            throw(ArgumentError("max_quality is outside the output encoding range"))
        new(Int(min_overlap), Int(max_mismatches), Float64(max_mismatch_rate),
            allow_stagger, Int(phred_offset), Float64(min_score), Float64(min_score_gap), Int(max_quality))
    end
end
