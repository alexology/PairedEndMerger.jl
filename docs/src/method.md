# Method

Version 0.1.0-DEV, updated 2026-11-30. This is an independent, experimental
method designed and written for this package; it is not derived from the
source code of any other merger. Defaults have not been calibrated for
general amplicon use. See the [Validation](validation.md) page for tests and
external comparisons.

## Input and geometry

Accept ASCII A/C/G/T/N, normalize lowercase to uppercase, and validate the
quality length and every encoded score before searching. Other IUPAC codes
and non-ASCII input throw `ArgumentError`. Phred+33 accepts Q0-Q93; Phred+64
accepts Q0-Q62. Empty valid reads return `:too_short`.

R2 is supplied in original sequencer orientation. Its sequence is reverse
complemented and its quality order reversed once. Let R1 occupy `[0,n1)` and
oriented R2 occupy `[d,d+n2)`. Enumerate every integer offset with at least
`min_overlap` shared positions, including contained and staggered geometries.
This is exhaustive ungapped search, quadratic in read length in the worst case.
There is no prefilter and no indel alignment or universal indel detection.

The inferred physical insert spans `[0,d+n2)`: R1's sequencer start anchors
the left end and R2's sequencer start anchors the right end. Preserve all bases
inside those boundaries, including regions covered by only one read. Clip
R1 beyond the right end and oriented R2 before the left end. In particular,
an R2 contained inside R1 retains R1's valid prefix; an R1 contained inside
oriented R2 retains R2's valid suffix.

An oriented R2 starting left of R1 (`d < 0`) is staggered and is rejected
unless `allow_stagger=true`. A right R1 overhang alone does not require this
permission. When both reads overrun their opposite insert boundaries the
output happens to be their intersection. Do not fall back to another offset
merely to satisfy geometry or mismatch thresholds. This supersedes the initial
2026-11-28 intersection-only containment policy, which discarded valid flanks.

## Evidence and candidate selection

For observed base x and quality Q, use `e = min(0.75, 10^(-Q/10))` and a
four-element likelihood vector L: `L(x)=1-e`, other bases `e/3`. N has likelihood
`1/4` for every true base, regardless of its supplied quality. Q0 is therefore
uninformative rather than strong evidence for a different base.

For each shared position compute `log(4 * sum(L1(t)*L2(t), t in ACGT))`.
Sum these terms over the overlap. This is the natural log likelihood ratio
for a shared latent base versus two unrelated bases, assuming a uniform base
prior, independent symmetric substitution errors and independent positions.
It is a model score, not a calibrated probability that an overlap is correct.
GC bias, repeats and correlated sequencing errors can violate the model.

Rank **all** offsets with sufficient overlap by this score, before applying
biological thresholds. Evaluate the best in this order:

1. Minimum score (`min_score=10`).
2. Lead over second-best (`min_score_gap=3`); ties within `1e-10` are always
   ambiguous even if the gap option is zero. The runner-up includes candidates
   that would fail mismatch/geometry limits. A sole candidate has no competitor.
3. Maximum mismatch count and rate (`5` and `0.1`, both required). N against
   any base, including N, counts as a mismatch; the denominator is full overlap.
4. Permission for oriented R2 to extend left of R1.

Defaults are conservative starting settings, not scientifically validated
error controls. Highly repetitive reads often fail the score-gap check; this
does not guarantee rejection of every false overlap.

## Consensus

In the overlap, posterior weights are `w(t)=L1(t)*L2(t)` under the uniform
prior. Emit the unique maximum-posterior base; equal maxima emit N/Q0.
For a unique winner, compute `P(error)=sum(other weights)/sum(all weights)`
directly to avoid cancellation, and round `-10*log10(P(error))` to the nearest
integer (ties to even), capped at `max_quality` (default 41).
One N contributes no evidence, so the other observation determines the call.
Two Ns or uninformative observations produce N/Q0. Outside the overlap retain
the contributing read's quality without the computed-quality cap; output N
always receives Q0. Output uses the configured input offset.

For example, two agreeing Q40 calls give a computed quality rounding to Q85
before the default cap. Two conflicting Q40 calls have equal modes and give
N/Q0. Independent errors are an assumption; these are model qualities and can
be overconfident when errors are correlated.

## Results and file behavior

`MergeResult` exposes `merged`, `reason`, `sequence`, `quality`, `overlap`,
`mismatches`, `offset` and `score`. Successful sequence/quality strings have
equal byte lengths. Rejections carry `nothing` for both strings; candidate
diagnostics remain available. `:too_short` has zero coordinates/counts and
score `-Inf` because no candidate was evaluated.

| Reason | Meaning |
| --- | --- |
| `:merged` | Pair accepted |
| `:too_short` | A read is shorter than the required overlap |
| `:low_score` | Best candidate lacks the required evidence |
| `:ambiguous` | Best candidate does not sufficiently outrank its competitor |
| `:too_many_mismatches` | Best candidate fails count or rate limit |
| `:staggered` | Best candidate puts oriented R2's start left of R1 |

Malformed records, invalid alphabet/quality, wrong mate labels, mismatched IDs
or record counts abort the whole file run. Pairing uses first whitespace-delimited
IDs, removes and validates `/1` versus `/2`, and validates recognized Illumina
`1:`/`2:` second fields. Other description text is preserved but not matched.

The FASTX reader accepts four-line FASTQ; wrapping is unsupported. Detect gzip
input by magic bytes. Compress output only for a `.gz` suffix. Merged records
retain the full R1 description. Unmerged records retain headers, original
orientation and quality bytes; line endings are normalized by FASTX.

`MergeStats` accounts for every processed pair exactly once. Rejection reasons
sum to `pairs_rejected`, accepted overlap counts sum to `pairs_merged`.
Bounded batches cap queued records/results; workers own their pair computation
and never write files. Results are written serially in original order. Worker
exceptions are awaited and propagated, with cleanup of staged outputs.

All destinations must have existing parent directories. Existing paths,
symlinks and duplicate normalized outputs are refused. Stage next to each
destination, close streams, then publish by hard-link creation, which refuses
to overwrite a racing existing file. Roll back links created by this call if
a subsequent publication fails, leaving preexisting files untouched. This
requires filesystem hard-link support (tested on Windows NTFS); it is not a
transaction across process termination or power loss. Rollback can also fail
under external permission changes; no crash recovery journal is implemented.
