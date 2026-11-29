rc(s) = String([Dict('A'=>'T', 'C'=>'G', 'G'=>'C', 'T'=>'A', 'N'=>'N')[c] for c in reverse(s)])
const FRAGMENT = "ACGTTGCAAGTCCTGATCGATGGCATACCTGAGTCAAGCGTACGATGTCAGCCTAGATCG"

@testset "Pair geometry and rejection contract" begin
    a = FRAGMENT[1:45]; b = FRAGMENT[16:60]
    result = merge_pair(a, "I"^45, rc(b), "I"^45)
    @test result.merged
    @test result.reason == :merged
    @test result.sequence == FRAGMENT[1:60]
    @test result.overlap == 30
    @test result.offset == 15
    @test result.mismatches == 0
    @test result.quality == "I"^15 * "J"^30 * "I"^15
    @test merge_pair(lowercase(a), "I"^45, lowercase(rc(b)), "I"^45).sequence == result.sequence
    @test merge_pair("", "", "", "").reason == :too_short
    @test merge_pair("A"^30, "I"^30, "C"^30, "I"^30).reason == :low_score
    @test merge_pair("N"^30, "I"^30, "N"^30, "I"^30).reason == :low_score
    @test merge_pair("A"^30, "!"^30, "T"^30, "!"^30).reason == :low_score
    @test merge_pair("A"^30, "I"^30, "T"^30, "I"^30).reason == :ambiguous

    # Force exactly one full-length candidate, isolating mismatch/consensus rules.
    changed = collect(a); changed[20] = changed[20] == 'A' ? 'C' : 'A'
    changed = String(changed)
    options = MergeOptions(min_overlap=45, max_mismatch_rate=0.1)
    mismatch = merge_pair(a, "I"^45, rc(changed), "I"^45; options=options)
    @test mismatch.merged
    @test mismatch.mismatches == 1
    @test mismatch.sequence[20] == 'N'
    @test mismatch.quality[20] == '!'
    @test merge_pair(a, "I"^45, rc(changed), "I"^45;
                     options=MergeOptions(min_overlap=45, max_mismatches=0)).reason == :too_many_mismatches
    @test merge_pair(a, "I"^45, rc(changed), "I"^45;
                     options=MergeOptions(min_overlap=45, max_mismatch_rate=0)).reason == :too_many_mismatches
    q = collect("I"^45); q[45 - 20 + 1] = '+'
    preferred = merge_pair(a, "I"^45, rc(changed), String(q); options=options)
    @test preferred.sequence == a
    @test preferred.quality[20] > '!'
    ambiguous = collect(a); ambiguous[20] = 'N'
    resolved = merge_pair(a, "I"^45, rc(String(ambiguous)), "I"^45; options=options)
    @test resolved.sequence == a
    @test resolved.quality[20] == 'I'
    both_n = merge_pair(String(ambiguous), "I"^45, rc(String(ambiguous)), "I"^45; options=options)
    @test both_n.sequence[20] == 'N'
    @test both_n.quality[20] == '!'
    @test both_n.mismatches == 1
    @test merge_pair(a, "I"^45, rc(a), "I"^45;
                     options=MergeOptions(min_overlap=46)).reason == :too_short
    @test merge_pair("A"^40, "I"^40, "T"^30, "I"^30;
                     options=MergeOptions(min_score_gap=0, allow_stagger=true)).reason == :ambiguous

    # The insert spans R1's start to oriented R2's end, including single-read flanks.
    inner = a[8:37]
    contained = merge_pair(a, "I"^45, rc(inner), "I"^30)
    @test contained.merged
    @test contained.sequence == a[1:37]
    @test contained.quality == "I"^7 * "J"^30
    clipped = merge_pair(a, "I"^45, rc(inner), "I"^30;
                          options=MergeOptions(allow_stagger=true))
    @test clipped.merged
    @test clipped.sequence == a[1:37]
    @test merge_pair(inner, "I"^30, rc(a), "I"^45).reason == :staggered
    negative = merge_pair(inner, "I"^30, rc(a), "I"^45;
                           options=MergeOptions(allow_stagger=true))
    @test negative.merged
    @test negative.offset == -7
    @test negative.sequence == a[8:45]
    @test negative.quality == "J"^30 * "I"^8

    staggered_forward = FRAGMENT[11:55]
    staggered_reverse = FRAGMENT[1:45]
    @test merge_pair(staggered_forward, "I"^45, rc(staggered_reverse), "I"^45).reason == :staggered
    both_overhangs = merge_pair(staggered_forward, "I"^45, rc(staggered_reverse), "I"^45;
                                options=MergeOptions(allow_stagger=true))
    @test both_overhangs.sequence == FRAGMENT[11:45]
    @test length(both_overhangs.quality) == 35

    # Quality order of R2 reverses along with the sequence, including the overhang.
    q2 = "5"^15 * "I"^30
    reversed_quality = merge_pair(a, "I"^45, rc(b), q2)
    @test reversed_quality.quality[end-14:end] == "5"^15
    uncapped_end = merge_pair(a, "]"^45, rc(b), "I"^45)
    @test uncapped_end.quality[1:15] == "]"^15
    encoded64 = merge_pair(a, "h"^45, rc(b), "h"^45;
                            options=MergeOptions(phred_offset=64))
    @test encoded64.sequence == result.sequence
    @test Int.(codeunits(encoded64.quality)) .- 64 == Int.(codeunits(result.quality)) .- 33
    for (s, q) in (("AC", "I"), ("AR", "II"), ("Aé", "II"), ("AC", " I"), ("AC", "I\x7f"))
        @test_throws ArgumentError merge_pair(s, q, "AC", "II")
    end
    @test_throws ArgumentError merge_pair("AC", "!!", "GT", "!!"; options=MergeOptions(phred_offset=64))
end

@testset "Consensus against rational posterior enumeration" begin
    # Independent exact arithmetic for Q multiples of 10; enumerate latent bases.
    for a in "ACGTN", b in "ACGTN", qa in (0, 10, 40, 90), qb in (0, 20, 40, 90)
        function probability(call, truth, q)
            call == 'N' && return big(1)//4
            e = min(big(3)//4, big(1)//big(10)^(q ÷ 10))
            call == truth ? 1 - e : e/3
        end
        weights = [probability(a, t, qa)*probability(b, t, qb) for t in "ACGT"]
        winners = findall(==(maximum(weights)), weights)
        base, q = PairedEndMerger.consensus_base(UInt8(a), qa, UInt8(b), qb, 93)
        if length(winners) != 1
            @test (base, q) == (UInt8('N'), 0)
        else
            index = only(winners)
            p_error = sum(weights[j] for j in 1:4 if j != index) / sum(weights)
            @test base == UInt8("ACGT"[index])
            @test q == min(93, round(Int, -10*log10(BigFloat(p_error))))
        end
    end
end

@testset "Known fragments and unrelated negative controls" begin
    rng = MersenneTwister(84217)
    for _ in 1:150
        fragment = String(rand(rng, collect("ACGT"), 90))
        result = merge_pair(fragment[1:65], "I"^65, rc(fragment[26:90]), "I"^65)
        @test result.merged
        @test result.sequence == fragment
        @test result.offset == 25
        @test result.overlap == 40
    end
    false_merges = 0
    for _ in 1:150
        a = String(rand(rng, collect("ACGT"), 65))
        b = String(rand(rng, collect("ACGT"), 65))
        result = merge_pair(a, "I"^65, b, "I"^65)
        false_merges += result.merged
        @test result.merged || (result.sequence === nothing && result.quality === nothing)
    end
    @test false_merges == 0
end

@testset "Independent overlap score enumeration" begin
    rng = MersenneTwister(913)
    for _ in 1:80
        a = rand(rng, collect("ACGTN"), 14)
        b = rand(rng, collect("ACGTN"), 11)
        qa = rand(rng, (0, 10, 40), 14); qb = rand(rng, (0, 10, 40), 11)
        # Coordinate dictionaries and latent-base enumeration avoid production indexing.
        scores = Tuple{Float64,Int,Int}[]
        for offset in -20:20
            ca = Dict(i-1 => (a[i], qa[i]) for i in eachindex(a))
            cb = Dict(i-1+offset => (b[i], qb[i]) for i in eachindex(b))
            shared = sort!(collect(intersect(keys(ca), keys(cb))))
            length(shared) >= 5 || continue
            score = 0.0
            for coordinate in shared
                x, qx = ca[coordinate]; y, qy = cb[coordinate]
                p(call, q, truth) = call == 'N' ? 0.25 :
                    call == truth ? 1-min(.75, 10.0^(-q/10)) : min(.75, 10.0^(-q/10))/3
                score += log(sum(p(x,qx,t)*p(y,qy,t)/.25 for t in "ACGT"))
            end
            push!(scores, (score, offset, length(shared)))
        end
        sort!(scores; by=first, rev=true)
        candidate, second = PairedEndMerger.best_overlap(UInt8.(a), qa, UInt8.(b), qb,
                                                        MergeOptions(min_overlap=5))
        @test candidate.score ≈ scores[1][1] atol=1e-12
        @test second ≈ scores[2][1] atol=1e-12
    end
end
