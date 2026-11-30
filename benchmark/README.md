# Benchmark protocol (planned)

No benchmarks have been run and no speed claim is made for the scaffold.

Benchmark only after M4 correctness validation. Compare equivalent work:
the same inputs/options, quality consensus, compression, merged/unmerged
outputs and thread counts. Confirm result agreement before interpreting time.

Measure both fresh-process wall time (including startup/compilation) and warm
steady-state throughput. Record Julia and comparison-tool versions, machine/CPU/RAM,
storage, compression, input checksums, pair counts and read-length distribution.
Use repeated runs and report medians and variation, not the best run alone.

Track pairs/second, wall time, Julia allocations and process peak resident
memory (including the process tree where relevant). Separate parsing,
decompression, overlap search, consensus and writing in profiling. Increase
pair counts at fixed read lengths and batch settings to check bounded memory.

Include overlapping, non-overlapping and repetitive pairs; plain/gzip input;
1/2/4 threads; and both merged-only and merged-plus-unmerged output.
Store generated measurements in ignored `benchmark/results/`.
