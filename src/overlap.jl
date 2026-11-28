struct Candidate
    offset::Int
    overlap::Int
    mismatches::Int
    score::Float64
end

function best_overlap(a, qa, b, qb, options)
    best = nothing
    runner_up = -Inf
    for offset in (options.min_overlap - length(b)):(length(a) - options.min_overlap)
        first = max(0, offset); last = min(length(a), offset + length(b))
        last - first >= options.min_overlap || continue
        mismatches = 0; score = 0.0
        for coordinate in first:(last - 1)
            i = coordinate + 1; j = coordinate - offset + 1
            mismatches += a[i] != b[j] || a[i] == 0x4e
            score += evidence(a[i], qa[i], b[j], qb[j])
        end
        candidate = Candidate(offset, last - first, mismatches, score)
        if best === nothing || score > best.score
            best !== nothing && (runner_up = best.score)
            best = candidate
        else
            runner_up = max(runner_up, score)
        end
    end
    best, runner_up
end
