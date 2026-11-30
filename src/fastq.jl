"""
    MergeStats

File-run summary: `pairs_in`, `pairs_merged`, `pairs_rejected`,
`reasons::Dict{Symbol,Int}` (rejections only), `overlaps::Dict{Int,Int}`
(accepted overlaps only). `pairs_in == pairs_merged + pairs_rejected`.
"""
struct MergeStats
    pairs_in::Int
    pairs_merged::Int
    pairs_rejected::Int
    reasons::Dict{Symbol,Int}
    overlaps::Dict{Int,Int}
end

function open_reader(path)
    raw = open(path, "r")
    stream = raw
    try
        magic = read(raw, 2); seekstart(raw)
        magic == UInt8[0x1f, 0x8b] && (stream = GzipDecompressorStream(raw))
        FASTX.FASTQ.Reader(stream)
    catch
        close(stream)
        rethrow()
    end
end

function mate_key(record, expected)
    fields = split(FASTX.description(record))
    isempty(fields) && throw(ArgumentError("empty read identifier"))
    id = fields[1]
    if endswith(id, "/1") || endswith(id, "/2")
        last(id) == '0' + expected || throw(ArgumentError("wrong mate suffix: $id"))
        id = chop(id; tail=2)
    end
    if length(fields) >= 2 && (startswith(fields[2], "1:") || startswith(fields[2], "2:"))
        first(fields[2]) == '0' + expected || throw(ArgumentError("wrong Illumina mate field"))
    end
    isempty(id) && throw(ArgumentError("empty normalized read identifier"))
    id
end

function output_paths(r1, r2, output, unmerged)
    inputs = [abspath(r1), abspath(r2)]
    all(isfile, inputs) || throw(ArgumentError("both input files must exist"))
    samefile(inputs...) && throw(ArgumentError("R1 and R2 must be distinct files"))
    outputs = unmerged === nothing ? [abspath(output)] : abspath.([output, unmerged...])
    keys = String[]
    for path in outputs
        isdir(dirname(path)) || throw(ArgumentError("output directory does not exist: $path"))
        (ispath(path) || islink(path)) && throw(ArgumentError("output already exists: $path"))
        key = joinpath(realpath(dirname(path)), basename(path))
        push!(keys, Sys.iswindows() ? lowercase(key) : key)
    end
    length(unique(keys)) == length(keys) || throw(ArgumentError("output paths collide"))
    outputs
end

function merge_batch(batch, options, threads)
    results = Vector{MergeResult}(undef, length(batch))
    function work(indices)
        for i in indices
            a, b = batch[i]
            results[i] = merge_pair(FASTX.sequence(String, a), String(FASTX.quality(a)),
                                    FASTX.sequence(String, b), String(FASTX.quality(b)); options=options)
        end
    end
    if threads == 1
        work(eachindex(batch))
    else
        width = cld(length(batch), threads)
        @sync for start in 1:width:length(batch)
            let indices = start:min(start + width - 1, length(batch))
                Threads.@spawn work(indices)
            end
        end
    end
    results
end

# Kept separately so publication failure and rollback can be tested directly.
function publish_outputs(temporary, outputs)
    published = Int[]
    try
        for i in eachindex(outputs)
            # Atomic create-if-absent on the same filesystem, without overwrite.
            hardlink(temporary[i], outputs[i])
            push!(published, i)
        end
    catch
        for i in reverse(published)
            isfile(outputs[i]) && samefile(temporary[i], outputs[i]) && rm(outputs[i])
        end
        rethrow()
    end
    nothing
end

"""
    merge_fastq(r1, r2, output; options=MergeOptions(), unmerged=nothing,
                threads=1, batch_size=512)

Stream paired FASTQ using FASTX, detecting gzip input by magic bytes. Outputs
ending in `.gz` are compressed. `unmerged` optionally supplies two R1/R2 output
paths. Rejected records preserve original orientation, headers and qualities;
merged headers retain the full R1 description. Returns `MergeStats`.

Checks identifiers, mate suffixes/Illumina fields and record counts. Refuses
existing outputs and aliases. Files are staged next to their destinations and
published by create-if-absent hard links (requires filesystem hard-link support),
with rollback on handled publication errors. Process crashes are not transactional.
`threads` must be in `1:Threads.nthreads()`. Ordered bounded batches give the
same output at every thread count. Readers/writers close on handled errors.
"""
function merge_fastq(r1::AbstractString, r2::AbstractString, output::AbstractString;
                     options::MergeOptions=MergeOptions(),
                     unmerged::Union{Nothing,Tuple{AbstractString,AbstractString}}=nothing,
                     threads::Integer=1, batch_size::Integer=512)
    !(threads isa Bool) && 1 <= threads <= Threads.nthreads() ||
        throw(ArgumentError("threads must be in 1:Threads.nthreads()"))
    !(batch_size isa Bool) && 1 <= batch_size <= typemax(Int) ||
        throw(ArgumentError("batch_size must be a positive Int"))
    outputs = output_paths(r1, r2, output, unmerged)
    temporary = String[]; readers = Any[]; writers = Any[]
    reasons = Dict{Symbol,Int}(); overlaps = Dict{Int,Int}()
    total = accepted = 0
    try
        push!(readers, open_reader(r1)); push!(readers, open_reader(r2))
        for path in outputs
            temp, raw = mktemp(dirname(path)); push!(temporary, temp)
            stream = raw
            try
                if endswith(lowercase(path), ".gz")
                    stream = GzipCompressorStream(raw)
                    # Enter write mode so even zero accepted records get a gzip member.
                    write(stream, UInt8[])
                end
                push!(writers, FASTX.FASTQ.Writer(stream))
            catch
                close(stream)
                rethrow()
            end
        end
        while true
            batch = Tuple{FASTX.FASTQ.Record,FASTX.FASTQ.Record}[]
            for _ in 1:batch_size
                a = iterate(readers[1]); b = iterate(readers[2])
                (a === nothing) == (b === nothing) ||
                    throw(ArgumentError("paired record counts differ after $(total + length(batch)) pairs"))
                a === nothing && break
                mate_key(a[1], 1) == mate_key(b[1], 2) ||
                    throw(ArgumentError("mate identifiers differ at pair $(total + length(batch) + 1)"))
                push!(batch, (a[1], b[1]))
            end
            isempty(batch) && break
            results = merge_batch(batch, options, Int(threads))
            for i in eachindex(batch)
                a, b = batch[i]; result = results[i]
                total += 1
                if result.merged
                    accepted += 1
                    overlaps[result.overlap] = get(overlaps, result.overlap, 0) + 1
                    # Accepted results always carry strings; assert for inference.
                    record = FASTX.FASTQ.Record(FASTX.description(a), result.sequence::String,
                                                result.quality::String)
                    write(writers[1], record)
                else
                    reasons[result.reason] = get(reasons, result.reason, 0) + 1
                    if unmerged !== nothing
                        write(writers[2], a); write(writers[3], b)
                    end
                end
            end
        end
        # Compression/footer/flush failures abort publication.
        for writer in writers
            close(writer)
        end
        for reader in readers
            close(reader)
        end
        publish_outputs(temporary, outputs)
    finally
        # Attempt every close without masking an active exception.
        for resource in Iterators.flatten((writers, readers))
            try
                close(resource)
            catch
            end
        end
        for path in temporary
            ispath(path) && rm(path)
        end
    end
    MergeStats(total, accepted, total - accepted, reasons, overlaps)
end
