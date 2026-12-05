# Performance: a cache of recently prepared reads

**Date:** 2026-12-05
**Branch:** `read-cache`, from `perf-psp` at f87cf6cd
**Scope:** the generic walk's prepared read stream (`PreparedSampleReads` in
`src/locus_generation/pileup/generator.rs`), under `generate-psps` and `call-from-alignments`
**Verdict:** works and changes no output. **Adopted by the owner together with flank-from-main**
(section 5): with the census flanks walked on the main stream, the cache reaches them too, and the
two together save 7.1% (BAM) and 5.7% (CRAM) of `generate-psps`' instructions. The "not
recommended" of section 4 was measured before that change and no longer holds.

---

## Summary

Idea L1 of the psp performance review (`perf_psp_2026-12-05.md`) was that each read is prepared
about twice, and that a cache of recently prepared reads would save about a tenth of the walking
thread. Built and measured, the cache saves less, because most of the second preparations were
the census flank walk's, which another branch is removing by feeding the census from the main
walk:

- **Where the second preparations are.** On HG002 chromosome 20 at 30 reads a position, the
  main walk prepares 17.3 million reads for about 12.9 million distinct ones: 4.4 million second
  preparations, about one read in three, not one in one. The census flank walk prepares about 9 million more
  (these counts are from a build with counters in the cache; the review's own counters gave
  25.2 million for both walks together).
- **What the cache takes.** The main walk's cache serves 4.3 million of those 4.4 million.
- **What that is worth.** `call-from-alignments`, which has no flank walk, runs 1.8% fewer
  instructions on BAM and 1.5% fewer on CRAM. `generate-psps` runs 3.6% (BAM) and 3.2% (CRAM)
  fewer, but about two thirds of that is the flank walk's cache, which goes away with the other branch.
  Even a cache costing nothing to fill or read could not save more than about 60 G instructions
  on chromosome 20 (4.4 million second preparations at about 14,000 instructions a preparation), 2.5% of
  `call-from-alignments`.
- **Memory.** About 600 bytes a held read, and a stream holds the reads around one segment
  boundary: about 13 reads per unit of depth at its peak, capped at 2,048 reads (about 1.2 MB).
  Measured: +6 MB peak footprint on tomato315 (315 samples at 3×), as the model predicts.
  Predicted: about 50 MB for kimura's 2,169 tomato samples at 3×; 75–300 MB typical, 1.2 GB
  worst case, for 1,000 samples at 30×.

Every output is byte-identical: the oracle's 66 checksums, and the chromosome 20 psp bodies and
VCFs (without `##` lines).

## 1. What was built (commit 6e5e2a18)

**The key: a read's serial in its cursor.** Each file cursor numbers its reads 0, 1, 2, … in the
order it decoded them. It needs no per-read field: the cursor's kept set holds a run of
consecutive serials, so one counter (the serial of the first kept read) gives every read's. A
sample cursor adds the file's index. A read served again to a later segment is a copy from the
kept set, so it carries the same serial, and two reads with the same serial are copies of one
decoded read. Preparation depends only on the read and the reference, so a preparation found by
serial is exactly what preparing the copy again would give. This is why the output cannot
change, whatever the cache keeps or drops: keeping less only costs reuse.

**What is kept.** A segment is served the reads ending at or after its start, plus, to its left,
the look-ahead's context reads and the clip rule's lead-in, which end at most a few hundred bases
before it. So the stream keeps a prepared read only if the read ends no more than 300 bases
before its own segment's end (or after it), and drops it when a segment begins more than 300
bases after the read's end. Over chromosome 20, a reach of 300 bases kept every read a later
segment reused; 5,000 bases gave not one reuse more (4,300,568 either way, measured without the cap), and 0 bases gave
2,811,566.

**The cap.** At most 2,048 reads a stream. Past that, reads are not kept and are prepared again
if served again.

**Tests.** A cursor's replayed read keeps its serial, a read decoded again after a jump gets a new
one, and no serial names two reads; the same for a merged two-file sample; a read served to two
segments is prepared once (5 preparations for 5 reads; 8 with the cache disabled); a declined
read served to two segments is still counted by both.

## 2. Instructions, wall and memory

HG002 chromosome 20 at 30 reads a position (64.4 Mb, 93,673 typed regions), the review's scripts.
The base is `perf-psp`'s final binary (915daa69, the code of f87cf6cd). `generate-psps` BAM: two
runs each; the rest one run each.

| run | input | instructions | wall | peak footprint | max resident |
|---|---|---|---|---|---|
| generate-psps | BAM | 3,334–3,335 G → 3,214 G (−3.6%) | 128.7–142.6 → 124.8–129.0 s | 305–306 → 301–305 MB | 461–473 → 488–492 MB |
| generate-psps | CRAM | 3,821 G → 3,700 G (−3.2%) | 137.3 → 135.9 s | 382 → 395 MB | 535 → 535 MB |
| call-from-alignments, 4 threads | BAM | 2,371 G → 2,328 G (−1.8%) | 110.7 → 110.0 s | 139 → 138 MB | 186 → 190 MB |
| call-from-alignments, 4 threads | CRAM | 2,874 G → 2,831 G (−1.5%) | 97.5 → 94.0 s | 206 → 199 MB | 268 → 266 MB |

Another agent was measuring on the laptop at the same time, so wall times moved by up to 15% run
to run (the base's BAM `generate-psps` took 128.7 s once and 142.6 s once); instructions agree to
about 1 in 1,000 and are the measure. Max resident varies by up to 30 MB between identical runs
(review §Summary); peak footprint is the steadier memory figure, and moved by −7 to +13 MB. The +13 MB (CRAM
`generate-psps`, one run each) is more than the cache can hold — two streams of at most 2,048
reads, about 2.5 MB — so it is the allocator or the noise, not the cache; the review saw
378–382 MB for this run on one binary.

The instructions saved in `call-from-alignments` (43 G on both inputs) are the main walk's.
`generate-psps` saves 120 G: the same 43 G or so from its main walk, and the rest from its census
flank walk, whose 92,756 regions each re-prepare the reads around them. When the census is fed
from the main walk instead, that part goes, and `generate-psps` keeps about the main walk's 43 G.

The oracle's inputs, 4 threads, base and cache alternated, three runs each (ranges over the
three). The VCFs are identical.

| step | samples, depth | instructions | peak footprint | max resident |
|---|---|---|---|---|
| tomato315 call-from-alignments | 315 at about 3× | 92.9–93.1 G → 90.7–90.8 G (−2.5%) | 503–504 → 509–510 MB | 527–529 → 534–535 MB |
| tomato63 call-from-alignments | 63, 2.4× to 30× | 258.3–258.4 G → 254.0–254.1 G (−1.7%) | 3,942–4,015 → 3,975–4,081 MB | 4,108–4,173 → 4,140–4,239 MB |
| hg002 call-from-alignments | 1 at about 290×, 317 kb | 222.5 G → 221.8 G (−0.3%) | 192–194 → 192–199 MB | 266–268 → 242–286 MB |
| hg002 generate-psps | 1 at about 290×, 317 kb | 322.2 G → 319.9 G (−0.7%) | 220–233 → 227–230 MB | 294–319 → 294–317 MB |

**tomato315 is where the memory shows**: its peak footprint rose by 6 MB in all three pairs
(5–7 MB), against a predicted 6.7 MB — the sum of the 315 streams' measured high waters, from
the counting build. tomato63's predicted 4.2 MB is inside its run-to-run spread of 70 MB. At
290× the gain is small: the oracle's 50 HG002 regions have few segment boundaries, and a stream
there sits near the 2,048-read cap.

## 3. Memory model

**Bytes a held read.** A held read is a `PreparedRead` plus its key: about 520 bytes of content
measured on chromosome 20 (two 150-byte arrays for bases and qualities, the CIGAR, the read
name, and about 170 bytes of fixed fields), about 600 bytes with the allocator's rounding and
the tree's nodes.

**Reads held a sample.** The reads around one segment boundary: those ending within 300 bases
before it, those crossing it, and those the walk pulled past it, which is roughly the depth
times (300 + read length + the pull) / read length. Measured as the most a stream held at once
(its high water), and as the spread over segment boundaries on chromosome 20:

| data | depth | high water a sample | per unit of depth |
|---|---|---|---|
| tomato315 (315 samples) | about 3× | 41 on average, 130 at most | about 14 |
| tomato3x (1 sample) | about 3× | 44 | about 15 |
| tomato63 (63 samples) | 2.4× to 30×, mean about 11× | 129 on average, 372 at most | about 12 |
| HG002 chr20 | 30× | 128–511 at 93% of boundaries; 13,080 at the worst pile-up uncapped | 4 to 17 typical |
| HG002 oracle regions | about 290× | 3,075 | about 11 |

So **a stream holds about 13 reads per unit of depth at its peak, at most 2,048**: about
8 KB a sample per unit of depth, capped at 1.2 MB. Only pile-ups reach the cap at 30×: 81 of
46,837 boundaries on chromosome 20 held more than 2,048 uncapped. At 290× a stream sits near
the cap and loses some reuse there.

**Across a cohort.** `call-from-alignments` holds one stream per sample at once, and walks the
samples over the same segment, so their peaks fall at the same places. The total is at most the
number of samples times one sample's high water:

| cohort | per sample | total |
|---|---|---|
| kimura tomato, 2,169 samples at about 3× | 41 reads typical peak, 130 worst seen (25–80 KB) | about 50 MB; 170 MB if every sample peaked as tomato315's worst |
| 1,000 samples at 30× | 128–511 reads at a typical boundary (75–300 KB) | 75–300 MB typical; 1.2 GB at a pile-up that fills every sample's cap |

The kimura cohort is the tomato set the fit reports measure on (2,169 to 2,176 accessions, about
3 reads a position, e.g. `ng_stutter_per_read_group_2026-11-03.md`); it runs `generate-psps` one
sample at a time, where the cache costs one stream's share, under 100 KB.

**Against what the cursor already holds.** Nearly every read a stream keeps is also held by its
cursor, which drops a read only when a segment begins after the read's end (the cache keeps
reads up to 300 bases longer), in a type of about the same size. So at the worst
pile-up the cache at most doubles the decoded reads in memory, and away from pile-ups it adds a
fraction of them.

## 4. Recommendation (before the flank change; superseded by section 5)

**Do not merge, unless a 1.5–2% saving is worth its cost to the owner.** The saving that remains
once the census flank walk is fed from the main walk is 1.5% (CRAM) to 1.8% (BAM) of
`call-from-alignments`' instructions on HG002 at 30×, with no wall-time change visible above
the noise, against the 3% bar set for it. Memory is not the obstacle: about 50 MB at kimura's
scale, and a cap that bounds the worst case at 1.2 MB a sample. The cost is code: a serial in
both cursors, a `ServedRead` threaded through the stream, and the cache with its two constants,
about 120 lines with their documentation, plus four tests.

The review's estimate of "about a tenth" assumed every read was prepared twice by the walk that
outlives the flank change. In the main walk alone a read is prepared about 1.34 times, so even a
free cache is capped at about 2.5% of `call-from-alignments`. At 3× (tomato315) it saves 2.5%,
at 290× (the oracle's HG002 regions) 0.3%.

If it is merged, it should be measured again after the flank change lands: with the flank walk
gone, `generate-psps`' own gain should fall to about the main walk's 43 G.

## 5. Combined with flank-from-main (branch `perf-combined`)

flank-from-main (de12b0a7) walks the census's flank regions on the main read stream instead of a
second walk. Merged with this branch (merge 13f4642d, no conflict), the cache serves those
regions as it serves any segment: they are started the same way, on the same stream. So the
reads a flank region shares with the segments around it are prepared once. Section 4's
estimate assumed the opposite: that removing the flank walk would remove the flank part of the
gain. Instead the flank regions' re-preparations remain, on the main stream, and the cache now
takes them.

HG002 chromosome 20 at 30 reads a position, and tomato315; instructions retired, peak footprint in
brackets; 4 threads; one run each, tomato315 two. Every output is identical across the four
builds (the oracle's 66 checksums on the combination; chromosome 20 psp and VCF bodies and
tomato315 VCFs on all four).

| run | perf-psp (f87cf6cd) | cache | flank | both | both against flank |
|---|---|---|---|---|---|
| generate-psps, BAM | 3,334.5 G (293 MB) | 3,218.6 G, −3.5% (293) | 3,273.5 G, −1.8% (296) | **3,099.3 G, −7.1%** (285) | −5.3% |
| generate-psps, CRAM | 3,820.5 G (384 MB) | 3,700.1 G, −3.2% (363) | 3,777.2 G, −1.1% (359) | **3,601.7 G, −5.7%** (356) | −4.6% |
| call-from-alignments, BAM | 2,370.8 G (139 MB) | 2,327.6 G, −1.8% (139) | 2,373.7 G, +0.1% (139) | 2,331.0 G, −1.7% (139) | −1.8% |
| tomato315 call-from-alignments (315 samples at 3×) | 92.7–92.8 G (502–504 MB) | 90.6 G, −2.3% (510–511) | 93.1–93.2 G, +0.4% (504–506) | 91.0–91.1 G, −1.8% (510) | −2.3% |

- **In `generate-psps` the two add up.** Flank alone saves 61 G on BAM; the cache on top of it
  saves 174 G more, against 116 G for the cache alone.
- **In `call-from-alignments`**, which has no flank walk, flank changes nothing and the cache
  saves about 1.8%, as in section 2.
- **Memory** moves only as section 3 predicts: +6 MB on tomato315; on chromosome 20 the
  combination's peak is equal or lower (285 against 293 MB on BAM, 356 against 384 MB on CRAM).
- **Code:** the combination adds 713 lines to `src/` and removes 144, exactly the sum of the two
  branches (cache 340 and 28, flank 373 and 116); about 155 of the cache's lines are tests.

**Recommendation: take both** — adopted by the owner. Section 4's "do not merge" held only for
the cache measured before the flank change.

## Commits

| commit | change |
|---|---|
| 6e5e2a18 | the cache: read serials in the cursors, `RecentlyPreparedReads` in the stream, four tests |
| 2bdc6599 | this report |
| 13f4642d | merge of flank-from-main (branch `perf-combined`) |
| (this) | section 5: the four-way measurement and the corrected recommendation |

`cargo test --lib --tests` passed (5,447 library tests), `cargo clippy --lib --tests` adds no
warning, and the oracle's `--identity` shows all 66 checksums matching. The experiment build
with counters is kept as `tmp/patches/experiment_with_counters.patch` (not committed).
