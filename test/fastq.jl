fq(id, seq, qual="I"^length(seq)) = "@$id\n$seq\n+\n$qual\n"

function gzip_file(path, content)
    raw = open(path, "w")
    stream = GzipCompressorStream(raw)
    try
        write(stream, content)
    finally
        close(stream)
    end
end

function gunzip_file(path)
    stream = GzipDecompressorStream(open(path, "r"))
    try
        read(stream, String)
    finally
        close(stream)
    end
end

@testset "FASTQ/gzip, mate identity, ordering and accounting" begin
    mktempdir() do dir
        a = FRAGMENT[1:45]; b = rc(FRAGMENT[16:60])
        input1 = fq("one/1 note", a) * fq("two 1:N:0:ATCG", "AAAA", "1234") * fq("three", a)
        input2 = fq("one/2 note", b) * fq("two 2:N:0:ATCG", "CCCC", "5678") * fq("three", b)
        r1 = joinpath(dir, "r1.data"); r2 = joinpath(dir, "r2.fastq.gz")
        gzip_file(r1, input1) # Gzip detection must ignore the filename.
        write(r2, input2)    # A .gz suffix must not force decompression.
        expected = merge_pair(a, "I"^45, b, "I"^45)
        reference = nothing
        for threads in unique([1, min(2, Threads.nthreads()), min(4, Threads.nthreads())])
            merged = joinpath(dir, "merged$threads.fastq.gz")
            unmerged = (joinpath(dir, "u1-$threads.fastq"), joinpath(dir, "u2-$threads.fastq.gz"))
            stats = merge_fastq(r1, r2, merged; unmerged=unmerged, threads=threads, batch_size=2)
            @test (stats.pairs_in, stats.pairs_merged, stats.pairs_rejected) == (3, 2, 1)
            @test stats.reasons == Dict(:too_short => 1)
            @test stats.overlaps == Dict(30 => 2)
            bytes = gunzip_file(merged)
            @test bytes == fq("one/1 note", expected.sequence, expected.quality) *
                           fq("three", expected.sequence, expected.quality)
            reference === nothing ? (reference = bytes) : (@test bytes == reference)
            @test read(unmerged[1], String) == fq("two 1:N:0:ATCG", "AAAA", "1234")
            @test gunzip_file(unmerged[2]) == fq("two 2:N:0:ATCG", "CCCC", "5678")
            snapshot = read(merged)
            @test_throws ArgumentError merge_fastq(r1, r2, merged)
            @test read(merged) == snapshot
        end
        output = joinpath(dir, "merged-only.fastq")
        stats = merge_fastq(r1, r2, output; batch_size=1)
        @test stats.pairs_in == stats.pairs_merged + stats.pairs_rejected
        @test read(output, String) == reference
        @test_throws ArgumentError merge_fastq(r1, r2, r1)
        @test_throws ArgumentError merge_fastq(r1, r1, joinpath(dir, "out"))
        @test_throws ArgumentError merge_fastq(r1, r2, joinpath(dir, "new");
                                               unmerged=(joinpath(dir, "new"), joinpath(dir, "u")))
    end
end

@testset "Failures leave no partial outputs or staging files" begin
    good = fq("read/1", FRAGMENT[1:45]); mate = fq("read/2", rc(FRAGMENT[16:60]))
    cases = [
        (good, ""),
        (good, replace(mate, "read/2" => "other/2")),
        (good, replace(mate, "read/2" => "read/1")),
        (replace(good, "read/1" => "read 2:N:0:ATCG"), replace(mate, "read/2" => "read 2:N:0:ATCG")),
        (good * fq("bad/1", "AR", "II"), mate * fq("bad/2", "GT", "II")),
        (good, "@read/2\nACGT\n+\nII\n"),
        (good, "@read/2\nACGT\n+\n"),
    ]
    for (one, two) in cases
        mktempdir() do dir
            r1 = joinpath(dir, "r1"); r2 = joinpath(dir, "r2")
            write(r1, one); write(r2, two)
            before = sort(readdir(dir))
            for threads in unique([1, min(2, Threads.nthreads())])
                @test_throws Exception merge_fastq(r1, r2, joinpath(dir, "out.gz");
                    unmerged=(joinpath(dir, "u1"), joinpath(dir, "u2")),
                    batch_size=1, threads=threads)
                @test sort(readdir(dir)) == before
                @test read(r1, String) == one
                @test read(r2, String) == two
            end
        end
    end
    mktempdir() do dir
        r1 = joinpath(dir, "r1"); r2 = joinpath(dir, "r2")
        gzip_file(r1, good); gzip_file(r2, mate)
        bytes = read(r2); write(r2, bytes[1:div(length(bytes), 2)])
        @test_throws Exception merge_fastq(r1, r2, joinpath(dir, "out"))
        @test sort(readdir(dir)) == ["r1", "r2"]
    end
    mktempdir() do dir
        r1 = joinpath(dir, "r1"); r2 = joinpath(dir, "r2")
        gzip_file(r1, good); gzip_file(r2, mate)
        bytes = read(r2); bytes[end-7] = xor(bytes[end-7], 0x01)
        write(r2, bytes)
        @test_throws Exception merge_fastq(r1, r2, joinpath(dir, "out"))
        @test sort(readdir(dir)) == ["r1", "r2"]
    end
end

@testset "Concatenated gzip members and empty unmerged streams" begin
    mktempdir() do dir
        r1 = joinpath(dir, "r1"); r2 = joinpath(dir, "r2")
        one = joinpath(dir, "member1"); two = joinpath(dir, "member2")
        a = FRAGMENT[1:45]; b = rc(FRAGMENT[16:60])
        gzip_file(one, fq("first/1", a)); gzip_file(two, fq("second/1", a))
        write(r1, vcat(read(one), read(two)))
        gzip_file(one, fq("first/2", b)); gzip_file(two, fq("second/2", b))
        write(r2, vcat(read(one), read(two)))
        unmerged = (joinpath(dir, "u1.gz"), joinpath(dir, "u2.gz"))
        stats = merge_fastq(r1, r2, joinpath(dir, "out.gz"); unmerged=unmerged)
        @test stats.pairs_in == stats.pairs_merged == 2
        @test isempty(gunzip_file(unmerged[1]))
        @test isempty(gunzip_file(unmerged[2]))
    end
end

@testset "Empty files, argument errors and publication rollback" begin
    mktempdir() do dir
        r1 = joinpath(dir, "r1"); r2 = joinpath(dir, "r2")
        write(r1, ""); gzip_file(r2, "")
        out = joinpath(dir, "empty.gz")
        stats = merge_fastq(r1, r2, out)
        @test stats.pairs_in == stats.pairs_merged == stats.pairs_rejected == 0
        @test isempty(gunzip_file(out))
        for kwargs in ((threads=0,), (threads=Threads.nthreads()+1,), (batch_size=0,), (threads=true,))
            @test_throws ArgumentError merge_fastq(r1, r2, joinpath(dir, "unused"); kwargs...)
        end
        @test !ispath(joinpath(dir, "unused"))
        temp1 = joinpath(dir, "temp1"); temp2 = joinpath(dir, "temp2")
        output1 = joinpath(dir, "first"); output2 = joinpath(dir, "existing")
        write(temp1, "one"); write(temp2, "two"); write(output2, "keep")
        @test_throws Exception PairedEndMerger.publish_outputs([temp1, temp2], [output1, output2])
        @test !ispath(output1)
        @test read(output2, String) == "keep"
        @test read(temp1, String) == "one"
        @test read(temp2, String) == "two"
    end
end
