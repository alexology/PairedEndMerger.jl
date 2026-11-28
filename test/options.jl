@testset "Configuration boundaries" begin
    @test MergeOptions(min_overlap=1, max_mismatches=0).min_overlap == 1
    @test MergeOptions(max_mismatch_rate=0).max_mismatch_rate == 0
    @test MergeOptions(max_mismatch_rate=1).max_mismatch_rate == 1
    @test MergeOptions(phred_offset=64, max_quality=62).phred_offset == 64
    for value in (0, -1, true, big(typemax(Int)) + 1)
        @test_throws ArgumentError MergeOptions(min_overlap=value)
    end
    for value in (-1, false)
        @test_throws ArgumentError MergeOptions(max_mismatches=value)
    end
    for value in (-0.01, 1.01, NaN, Inf, -Inf)
        @test_throws ArgumentError MergeOptions(max_mismatch_rate=value)
    end
    for value in (0, 32, 65, true)
        @test_throws ArgumentError MergeOptions(phred_offset=value)
    end
    for value in (-1, Inf, NaN)
        @test_throws ArgumentError MergeOptions(min_score=value)
        @test_throws ArgumentError MergeOptions(min_score_gap=value)
    end
    @test_throws ArgumentError MergeOptions(max_quality=94)
    @test_throws ArgumentError MergeOptions(phred_offset=64, max_quality=63)
end
