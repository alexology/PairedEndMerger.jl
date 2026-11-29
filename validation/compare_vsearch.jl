# Compare native-method decisions, sequences and qualities with pinned VSEARCH.
# Usage: julia --project=. validation/compare_vsearch.jl VSEARCH OUTPUT_DIR [R1 R2]
# Without R1/R2, generate a seeded synthetic corpus. Outputs must not exist.
using PairedEndMerger: MergeOptions, merge_pair, merge_fastq
using Random: MersenneTwister, rand
using SHA: sha256
using TOML: print as print_toml
using CodecZlib: GzipDecompressorStream
import FASTX

const VSEARCH_VERSION = "2.32.0"
const SYNTHETIC_SEED = 20261129
const COMPLEMENT = Dict('A'=>'T', 'C'=>'G', 'G'=>'C', 'T'=>'A', 'N'=>'N')
revcomp(s) = String([COMPLEMENT[c] for c in reverse(s)])

function load_records(path)
    raw = open(path, "r")
    stream = raw
    reader = nothing
    try
        magic = read(raw, 2); seekstart(raw)
        magic == UInt8[0x1f, 0x8b] && (stream = GzipDecompressorStream(raw))
        reader = FASTX.FASTQ.Reader(stream)
        [(id=String(FASTX.identifier(r)), description=String(FASTX.description(r)),
          sequence=FASTX.sequence(String, r), quality=String(FASTX.quality(r))) for r in reader]
    finally
        close(reader === nothing ? stream : reader)
    end
end

function save_records(path, records)
    writer = FASTX.FASTQ.Writer(open(path, "w"))
    try
        for r in records
            write(writer, FASTX.FASTQ.Record(r.id, r.sequence, r.quality))
        end
    finally
        close(writer)
    end
end

function corpus(directory; count=100)
    rng = MersenneTwister(SYNTHETIC_SEED)
    r1 = NamedTuple[]; r2 = NamedTuple[]
    for group in ("exact", "mismatch_equal", "mismatch_unequal", "one_N", "staggered",
                  "contained", "short_overlap", "repeat", "uninformative", "unrelated")
        for replicate in 1:count
            fragment = String(rand(rng, collect("ACGT"), 90))
            a = fragment[1:65]; b = fragment[26:90]
            qa = "I"^65; qb = "I"^65
            if group in ("mismatch_equal", "mismatch_unequal", "one_N")
                bases = collect(b)
                bases[12] = group == "one_N" ? 'N' : rand(rng, filter(!=(bases[12]), collect("ACGT")))
                b = String(bases)
                if group == "mismatch_unequal"
                    quals = collect(qb); quals[12] = '+'; qb = String(quals)
                end
            elseif group == "staggered"
                a = fragment[11:75]; b = fragment[1:65]
            elseif group == "contained"
                b = fragment[11:55]; qb = "I"^45
            elseif group == "short_overlap"
                b = fragment[46:90]; qb = "I"^45
            elseif group == "repeat"
                a = "AC"^32 * "A"; b = a
            elseif group == "uninformative"
                qa = "!"^65; qb = qa
            elseif group == "unrelated"
                b = String(rand(rng, collect("ACGT"), 65))
            end
            id = "$(group)_$(replicate)"
            push!(r1, (id=id, sequence=a, quality=qa))
            push!(r2, (id=id, sequence=revcomp(b), quality=reverse(qb)))
        end
    end
    path1 = joinpath(directory, "R1.fastq"); path2 = joinpath(directory, "R2.fastq")
    save_records(path1, r1); save_records(path2, r2)
    path1, path2
end

file_sha(path) = open(path) do io
    bytes2hex(sha256(io))
end

function compare(binary, directory, inputs=nothing; allow_stagger=false)
    binary = abspath(binary); directory = abspath(directory)
    isfile(binary) || throw(ArgumentError("VSEARCH executable does not exist"))
    ispath(directory) && throw(ArgumentError("comparison directory must not exist"))
    mkpath(directory)
    versionfile = joinpath(directory, "version.txt")
    open(versionfile, "w") do io
        run(pipeline(`$binary --version`; stdout=io, stderr=io))
    end
    occursin("v$VSEARCH_VERSION", read(versionfile, String)) ||
        throw(ArgumentError("expected VSEARCH $VSEARCH_VERSION"))
    r1, r2 = inputs === nothing ? corpus(directory) : abspath.(inputs)
    a = load_records(r1); b = load_records(r2)
    length(a) == length(b) || throw(ArgumentError("input pair counts differ"))
    length(unique(r.id for r in a)) == length(a) || throw(ArgumentError("duplicate forward IDs"))
    all(a[i].id == b[i].id for i in eachindex(a)) ||
        throw(ArgumentError("comparison requires identical unique R1/R2 IDs"))

    commands = String[]
    for threads in (1, 4)
        merged = joinpath(directory, "vsearch-t$threads.fastq")
        args = [binary, "--fastq_mergepairs", r1, "--reverse", r2,
                "--fastqout", merged,
                "--fastqout_notmerged_fwd", joinpath(directory, "unmerged-t$threads-R1.fastq"),
                "--fastqout_notmerged_rev", joinpath(directory, "unmerged-t$threads-R2.fastq"),
                "--fastq_minovlen", "20", "--fastq_maxdiffs", "5", "--fastq_maxdiffpct", "10",
                "--fastq_minlen", "1", "--fastq_minmergelen", "1", "--fastq_maxns", "1000",
                "--fastq_ascii", "33", "--fastq_qmax", "93", "--fastq_qmaxout", "41",
                "--threads", string(threads)]
        allow_stagger && push!(args, "--fastq_allowmergestagger")
        cmd = Cmd(args); push!(commands, repr(cmd))
        open(joinpath(directory, "vsearch-t$threads.log"), "w") do io
            run(pipeline(cmd; stdout=io, stderr=io))
        end
    end
    external = Dict(r.id => r for r in load_records(joinpath(directory, "vsearch-t1.fastq")))
    rejected1 = load_records(joinpath(directory, "unmerged-t1-R1.fastq"))
    rejected2 = load_records(joinpath(directory, "unmerged-t1-R2.fastq"))
    getproperty.(rejected1, :id) == getproperty.(rejected2, :id) || error("external unmerged mates differ")
    rejected_ids = getproperty.(rejected1, :id)
    length(unique(rejected_ids)) == length(rejected_ids) || error("duplicate external rejected ID")
    isempty(intersect(keys(external), rejected_ids)) || error("external accepted/rejected IDs overlap")
    Set([collect(keys(external)); rejected_ids]) == Set(r.id for r in a) ||
        error("external output does not account for every input pair")
    for prefix in ("vsearch", "unmerged")
        suffixes = prefix == "vsearch" ? ("",) : ("-R1", "-R2")
        for suffix in suffixes
            read(joinpath(directory, "$prefix-t1$suffix.fastq")) ==
                read(joinpath(directory, "$prefix-t4$suffix.fastq")) ||
                error("external output differs by thread count")
        end
    end
    options = MergeOptions(allow_stagger=allow_stagger)
    native_path = joinpath(directory, "native.fastq")
    native_stats = merge_fastq(r1, r2, native_path; options=options,
        unmerged=(joinpath(directory, "native-unmerged-R1.fastq"),
                  joinpath(directory, "native-unmerged-R2.fastq")),
        threads=min(4, Threads.nthreads()))
    native_records = Dict(r.id => r for r in load_records(native_path))
    native_stats.pairs_in == length(a) || error("native pair accounting differs")
    # Totals: pairs, native, external, both, sequence differences, quality differences.
    totals = Dict{String,Vector{Int}}()
    open(joinpath(directory, "pairs.tsv"), "w") do io
        println(io, "id\tnative_reason\tvsearch_merged\tsequence_equal\tquality_equal\toffset\toverlap")
        for i in eachindex(a)
            result = merge_pair(a[i].sequence, a[i].quality, b[i].sequence, b[i].quality; options=options)
            saved = get(native_records, a[i].id, nothing)
            result.merged == (saved !== nothing) || error("native file/pair decisions differ")
            if result.merged
                (result.sequence, result.quality) == (saved.sequence, saved.quality) ||
                    error("native file/pair consensus differs")
            end
            v = get(external, a[i].id, nothing)
            both = result.merged && v !== nothing
            sequence_equal = both && result.sequence == v.sequence
            quality_equal = both && result.quality == v.quality
            group = inputs === nothing ? replace(a[i].id, r"_\d+$" => "") : "real_fixture"
            for key in (group, "TOTAL")
                counts = get!(totals, key, zeros(Int, 6))
                counts .+= [1, result.merged, v !== nothing, both,
                            both && !sequence_equal, both && !quality_equal]
            end
            println(io, join((a[i].id, result.reason, v !== nothing, both ? string(sequence_equal) : "NA",
                             both ? string(quality_equal) : "NA", result.offset, result.overlap), '\t'))
        end
    end
    open(joinpath(directory, "summary.tsv"), "w") do io
        println(io, "group\tpairs\tnative_merged\tvsearch_merged\tboth_merged\tsequence_differences\tquality_differences")
        for key in sort!(collect(keys(totals)))
            println(io, join([key; string.(totals[key])], '\t'))
        end
    end
    metadata = Dict("vsearch_version"=>VSEARCH_VERSION, "binary_sha256"=>file_sha(binary),
                    "R1_sha256"=>file_sha(r1), "R2_sha256"=>file_sha(r2),
                    "julia_version"=>string(VERSION), "platform"=>string(Sys.MACHINE),
                    "allow_stagger"=>allow_stagger, "synthetic_seed"=>SYNTHETIC_SEED,
                    "commands"=>commands, "pair_count"=>length(a))
    open(joinpath(directory, "metadata.toml"), "w") do io
        print_toml(io, metadata)
    end
    print(read(joinpath(directory, "summary.tsv"), String))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) in (2, 4) || error("usage: compare_vsearch.jl VSEARCH OUTPUT_DIR [R1 R2]")
    compare(ARGS[1], ARGS[2], length(ARGS) == 4 ? (ARGS[3], ARGS[4]) : nothing;
            allow_stagger=get(ENV, "PEM_ALLOW_STAGGER", "false") == "true")
end
