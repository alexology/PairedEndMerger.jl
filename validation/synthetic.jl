# Reproducible smoke evaluation with known fragments, substitutions and unrelated mates.
# Run: julia --project=. validation/synthetic.jl [pairs_per_scenario]
using PairedEndMerger: merge_pair
using Random: MersenneTwister, rand

reverse_complement(s) = String([Dict('A'=>'T', 'C'=>'G', 'G'=>'C', 'T'=>'A')[c] for c in reverse(s)])

function mutate(rng, s, rate)
    String([rand(rng) < rate ? rand(rng, filter(!=(c), collect("ACGT"))) : c for c in s])
end

function evaluate(count)
    count > 0 || throw(ArgumentError("pairs_per_scenario must be positive"))
    rng = MersenneTwister(20261128)
    println("scenario\tpairs\taccepted\twrong_consensus\twrong_geometry")
    for (label, rate, related) in (("exact", 0.0, true), ("substitutions_1pct", .01, true),
                                    ("unrelated", 0.0, false))
        accepted = wrong = geometry = 0
        for _ in 1:count
            truth = String(rand(rng, collect("ACGT"), 90))
            a = mutate(rng, truth[1:65], rate)
            b = related ? reverse_complement(mutate(rng, truth[26:90], rate)) :
                          String(rand(rng, collect("ACGT"), 65))
            q = rate == 0 ? 'I' : '5'
            result = merge_pair(a, string(q)^65, b, string(q)^65)
            if result.merged
                accepted += 1
                wrong += !related || result.sequence != truth
                geometry += !related || result.offset != 25
            end
        end
        println(join((label, count, accepted, wrong, geometry), '\t'))
    end
end

evaluate(isempty(ARGS) ? 1000 : parse(Int, only(ARGS)))
