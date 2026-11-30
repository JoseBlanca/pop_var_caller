# STR-edge fix 2 beside long repeats: telling a SNP haplotype from a deletion's reads cut short (2026-11-30)

**Question.** Fix 2 keeps a substitution as a haplotype of its own, rather than re-reading its
reads as a deletion cut short, when it has at least half as many complete reads as the deletion
(and, since f1843cba, the deletion has six or more). The previous report
(`str_edge_fix2_low_depth_2026-11-30.md`) found that at 30× and 50× this still writes alleles no
haplotype carries beside long repeats, where a third to a half of a deletion's reads stop inside
the repeat, and that no read count separates those from the real case. This report measures two
ways to separate them, and asks whether the stuttering benchmark's and tomato's remaining wrong
alleles are the same problem.

**Answer, in three sentences.** Asking how many of the deletion's reads the repeat beside it
should cut short separates the two on every dataset with truth: on GIAB HG002's tandem-repeat
regions it removes all ten wrong sites fix 2 writes at 30× and 50× (six loci, four of them wrong
at both depths) and keeps the motivating case,
so against no fix 2 at all the sites turned right / wrong go from 0/0, 2/0, 7/4, 7/6 at 5×, 10×,
30×, 50× to 1/0, 2/0, 5/0, 4/0. Judging each read by whether it runs on past the repeat does no
better when replayed from the alignments (it keeps two of the losses and, in one form, loses the
motivating case) and needs a new field carried from the read walk through the psp file. The
stuttering benchmark's chr1:813,131 and tomato's SL4.0ch06:14,511,632 are a different mechanism
— one haplotype that the aligner wrote two ways, not reads that stopped early — and neither
direction fixes them.

The candidate is commit `45aab8a4` on branch `cq-fix2-early-stop`. It changes output on HG002 and
tomato and moves none of the gate's outputs; it is the owner's decision.

## 1. The mechanism

Fix 2 lives in `reread_spellings_cut_short` (`src/run/records.rs:287` on the branch), in the
closure `haplotype_of_its_own` (`:380`). A *spelling* there is an allele whose bases are exactly a
deletion followed by the reference past the locus (or preceded by the reference before it). Two
kinds of reads show it:

- **a real haplotype**, such as HG002 chr10:28,797,709, where a `G>A` joins a flank to an `A` run
  and so spells the 7-base deletion followed by the run;
- **a deletion carrier's read cut short**: a read that stopped too close to the deletion for the
  aligner to place a gap, laid straight across the reference instead.

**Where a carrier's read can be cut short.** Past the locus, a carrier's sequence is the reference
shifted by the deleted length. While the reference matches itself under that shift — inside the
run or repeat the deletion slides along — a read laid straight across shows no mismatch, and the
aligner has no reason to open a gap. Call that stretch the deletion's **slide stretch**. A read
that ends inside the slide stretch, or a few bases past it (the aligner soft-clips a short
mismatching tail rather than pay for a gap), is cut short; a read that runs on further is aligned
with the gap. So the share of a deletion's reads that are cut short is roughly

> (slide stretch + a reach of a few bases) ÷ (the number of places a read can end and still
> cover the spelling),

about 9 + 11 bases in 144 (1 read in 7) at chr10's `A15`, and about 4 reads in 9 beside a
60-base run. **The half-as-many test assumes cut-short reads are a small minority, and beside a
long repeat they are not.** That is the whole of the high-depth failure: HG002 chr1:239,974,936
shows 10 spelling reads against 14 deletion reads beside slide stretches of 10 and 22 bases on
its two sides, where the expected cut-short share is about 1 in 3 (so 10 of 24 has a chance of
about 3 in 10), and the truth is the deletion alone.

**The two failures the task names that are not this.** At the stuttering benchmark's
chr1:813,131 and at tomato's SL4.0ch06:14,511,632 the slide stretch is zero bases, so the
geometry predicts almost no cut-short reads, and yet the spelling has nearly as many reads as the
deletion (14 against 15; 360 against 395 pooled over 63 accessions). The reads explain why.
In the stuttering benchmark's sim027 and sim032, every read with the spelling's `T` at 813,133
spans the whole `(ATTTTT)n` segment and carries a 4-base insertion further on (`59M4I87M`,
`38M4I108M`, 12 such reads), while other reads of the same haplotype show the 2-base deletion
(`93M2D57M`). The truth allele is the `AA` deletion together with one extra repeat unit: the
aligner wrote it either as "deletion, then a 6-base insertion" or as "substitution, then a
4-base insertion". Tomato's ch06 is the same, as the previous report found by hand (`24M1I125M`
against `1I16M2D16M2I`). **These are one haplotype aligned two ways.** No test on where reads
stop can see that, because these reads do not stop early.

## 2. How it was measured

**A research build** of `main` (f1843cba) chose fix 2's decision at run time and logged every
locus where it was asked, with both counts, each border's slide stretch, the expected share and
the binomial chance. The patch is
`doc/devel/reports/reviews/str_edge_fix2_early_stop_2026-11-30/research_switch.patch`
(environment variables in its new file `src/run/records/fix2_research.rs`). Built in the
`profiling` profile with native cargo; every run `call-from-alignments --defaults --threads 4`.

**Arms**, each scored against `off`:

| arm | fix 2 keeps the spelling when |
|---|---|
| `off` | never (before fix 2) |
| `main` | half as many reads as the deletion, and the deletion has 6 or more (f1843cba) |
| `share` | half as many, and the binomial chance of that many cut-short reads is below 1 in 100, at the share (slide stretch + 5) ÷ (151 − spelling length), the two borders' shares added |
| `share + length` | as `share`, with the reach growing by one base per deleted base: (slide stretch + 5 + deleted length) |
| **candidate** | `share + length`, and the spelling's reads at least twice the expected number; no floor (the commit) |
| `per-read` | replayed from the BAM: some sample has 2 or more spelling reads that rule out the deletion cut short (§4), and half as many as the deletion |

**Data.**

- *HG002*: GIAB's tandem-repeat benchmark v1.0.1, all 50,000 Tier 1 regions, at 5×, 10×, 30× and
  50× (`benchmarks/ssr_hg002/bam/`; 148-base novoalign reads), called as the benchmark suite calls
  pvc (`--call-satellites --refine-genotypes off`), with the gate's GRCh38 repeat catalog. About
  25 seconds a run.
- *Tomato*: the 63 accessions of `benchmarks/tomato1/crams` (no BAQ, 150–151-base reads, about 10
  reads a position) over the 80 benchmark regions (8 Mb). About 130 seconds a run. No truth.
- *Stuttering benchmark*: the 50 samples × 15× cohort simulated for the STR-edge report
  (`examples/ng_str_stutter_benchmark.rs`, `design=pcr`, minimap2), read from the
  `cq-str-edge-fixes` worktree's `tmp/stutter/pcr_50_15`.

**The per-site scorer** (`sitecmp.py` in the support folder) replaces the one lost with the
previous worktree. It takes the records two arms do not write identically (same position, REF
and called allele sequences; QUAL, GQ and FILTER ignored — every HG002 record written is PASS), widens
each to every overlapping record of either arm and of the truth until nothing more overlaps, and
rebuilds each set's two haplotype sequences over that stretch; an unphased genotype offers every
assignment of its alleles to the two haplotypes and the best match is taken. A site's score is how
many of the two called haplotypes are a truth haplotype (0–2) and how many are called but are not.
An arm is *better* at a site with more right, or as many right and fewer wrong. Like the previous
scorer, it charges a site for every difference from the truth inside it, so it is only for
comparing arms on the same sites. It reproduces the previous report's `main` against `off` at 5×
and 10× (0/0, 2/0); at 30× it counts 7/4 where that report had 7/5.

**Tomato** is compared by genotypes changed (`gtdiff.py`), with the loci read in the log.

## 3. Option 1 — the expected share of cut-short reads: measured, works

**HG002, sites better / worse than `off`:**

| arm | 5× | 10× | 30× | 50× | net over the four |
|---|---|---|---|---|---|
| `main` (fix 2 + floor of 6) | 0 / 0 | 2 / 0 | 7 / 4 | 7 / 6 | +6 |
| `share` | 1 / 0 | 2 / 0 | 6 / 0 | 4 / 3 | +10 |
| `share + length` | 1 / 0 | 2 / 0 | 5 / 0 | 4 / 0 | +12 |
| **candidate** | **1 / 0** | **2 / 0** | **5 / 0** | **4 / 0** | **+12** |
| candidate with the floor of 6 kept | 0 / 0 | 1 / 0 | 5 / 0 | 4 / 0 | +10 |
| `share + length`, read length taken as 100 | 1 / 0 | 1 / 0 | 2 / 0 | 2 / 0 | +6 |
| `share + length`, chance below 1 in 20 | 1 / 0 | 3 / 0 | 6 / 0 | 4 / 0 | +14 |

How many loci the test decides: fix 2 was asked at 80, 148, 309 and 437 loci at the four depths;
`main` keeps the spelling at 0, 5, 29 and 31 of them, the candidate at 1, 5, 8 and 12.

**What the share test fixes.** All ten of `main`'s losses at 30× and 50× (six loci):

- beside long repeats, where the expected share is 3 to 4 in 10: chr1:239,974,936 (10 against 14,
  slide stretches 10 and 22), chr17:70,035,175 (11 against 15, 42), chr1:64,356,009 (10 against
  15, 42);
- long deletions beside short stretches, which the plain `share` arm still kept at 50×:
  chr2:107,004,987 (a 24-base deletion, 7 against 10, stretch 9), chr9:130,111,686 (24 bases,
  13 against 14, stretch 15), chr20:61,726,814 (18 bases, 10 against 17, stretch 8). **Adding the
  deleted length to the reach is what removes these three.** It follows from how aligners score:
  a gap costs an opening penalty plus one per base, so the longer the deletion, the more matching
  bases past the stretch a read needs before the gap beats a soft clip. The per-base term was
  chosen after seeing these three sites, so it is fitted to them; tomato and the stuttering
  benchmark, which it was not fitted on, are in §6.

**What it gives up.** Five of `main`'s gains, all real SNP haplotypes beside long stretches where
the counts cannot be told from the deletion cut short: chr6:72,910,557 (7 against 13, stretch 41)
at 30× and 50×, chr5:52,469,441 (5 against 10, a 9-base deletion) at 30×, chr3:155,458,385
(stretch 31) and chr9:7,195,127 (stretch 32) at 50×. There they fall back to the behaviour before
fix 2. It kept the motivating chr10:28,797,709 (7 against 9, expected share 1 in 7, chance about 4 in
1,000) and gains chr20:34,899,471 at 5× (4 against 4 beside no stretch, chance about 1 in 1,200),
which the floor of six gave up.

**Why there is no floor.** The binomial carries the small counts itself. With the smallest
possible share, about 1 in 21 (no stretch, a 2-base deletion), 2 spelling reads against 2 have a
chance of about 1 in 80 of being all cut short and are re-read; 3 against 3 have about 1 in 500
and are kept. Each of the four count pairs the floor's test pins (1/2, 2/2, 2/4, 3/5 beside
chr10's run) is still re-read. At 5× and 10× the candidate wrote no site worse than `off`, and
one more right than the floor allowed.

**The two choices fitted on HG002**: the significance, 1 in 100 (1 in 20 gains two more sites
and loses none here, but was tried after seeing the data, so the stricter value is the
candidate), and the reach per deleted base (above). The effect guard — the spelling must have at
least twice the expected number of reads — was not tuned: it exists for cohorts of thousands,
where any small excess over an approximate share becomes significant. It changes no HG002 or
stuttering-benchmark decision, and one tomato locus (§6).

## 4. Option 2 — judging each read: measured by replay, does no better, costs more

**What it would test.** A read that shows the spelling and then continues past the slide stretch
in a way a deletion carrier could not, cannot be the deletion cut short. Three ways to say
"in a way a carrier could not" were replayed from the BAM at every locus fix 2 was asked
(`perread.py`), then fed back to the research build, which kept the spelling exactly at the loci
where some sample had two such reads and the half-as-many test held:

- *match*: the read's alignment runs on past the stretch matching the reference, no indel;
- *contra*: the read's bases past the border, soft clips included, differ from a deletion
  carrier's at two or more positions;
- *extent*: the read reaches past the stretch plus the reach (5 + deleted bases), soft clips
  included.

*Match* confirms almost nothing (0 of 13 spelling reads at chr20:34,899,471 at 30×), because a
real haplotype often differs from the reference again past the border — chr10's SNP haplotype
also carries a longer `A` run. The other two, sites better / worse than `off`:

| arm | 5× | 10× | 30× | 50× | net |
|---|---|---|---|---|---|
| per-read *contra* | 1 / 0 | 4 / 0 | 5 / 2 | 5 / 2 | +11 |
| per-read *extent* | 1 / 0 | 4 / 0 | 5 / 1 | 4 / 1 | +12 |
| candidate (option 1) | 1 / 0 | 2 / 0 | 5 / 0 | 4 / 0 | +12 |

The per-read rules gain two more sites at 10×, where the counts are too small for the binomial;
but both keep chr17:70,035,175 at 30× and 50×, and *contra* also keeps chr1:64,356,009. At chr17
the spelling's reads are not the deletion's at all: they are the *other* haplotype's `TA`
insertion cut short (truth: `ATT>A` on one haplotype, an insertion of `TA` and a `T>A` on the
other). They do contradict the deletion, so a per-read test against the deletion alone keeps
them. *Extent* also loses the motivating chr10:28,797,709, because in the BAM only 2 of the
merge's 7 spelling reads show the spelling before the STR-edge rules rewrite them; the replay
cannot model that, which also makes these numbers a rough guide rather than a measurement of an
implementation.

**What it would take.** The read walk already holds each read's aligned start and end while it
folds the read (`FoldedReadState`, `src/locus_generation/pileup/open_record.rs:751–755`, filled
at `:2295`); they are dropped when the reads become rows (`keyed_observations_counting`, `:900`).
A per-row count of reads that run on past a reference-defined threshold, or a per-row minimum
aligned end, would need: the field on the walk's observation, the fast single-base path
(`try_ordinary_column`, `src/locus_generation/pileup/fast_column.rs:202`), two new psp lists and
a format version bump (`FORMAT_VERSION`, `src/psp/header.rs:497`; an old psp would no longer be
readable), summing in the merge, and an answer for the merge path that rebuilds rows one read at
a time where a locus spans several of a sample's records. The precedent, the low-quality read
count of 5fa16f66, touched 56 files. The *contra* rule needs the bases past the border as well,
which no row keeps. **Hundreds of lines and a psp format change, for a rule that measured no
better.**

## 5. Option 3 — drop fix 2's re-read exception entirely

`off` is that arm. `main` is 6 sites better than it over the four depths and the candidate 12, so
fix 2 earns its place once it is told when its counts can be trusted. Dropping it also gives up
chr10:28,797,709, the case it was written for.

## 6. Tomato and the stuttering benchmark

**Stuttering benchmark, 50 samples × 15×.** Fix 2 was asked at 18 loci; `main` and the candidate
write identical VCFs. Both keep chr1:813,131's `CAT` (14 reads against 15, slide stretch 0,
expected share 1 in 21), so sim027 and sim032 stay `CAA/CAT` where the truth and `off` have the
deletion — the two-alignments case of §1, which this test does not address.

**Tomato, 63 accessions over 8 Mb.** Genotypes changed against `off`: `main` 136 at 21 records,
the candidate 118 at 15. The candidate re-reads 7 of the about 30 loci `main` keeps: six beside
slide stretches of 20 to 47 bases (for example SL4.0ch01:15,042,932, 8 against 8 beside 47 bases;
SL4.0ch12:14,134,593, 5 against 10 beside 36) — the shape the share test exists for — and a
10-base deletion beside a 4-base stretch with 6 reads against 9 (SL4.0ch10:51,996,808); and one
more through the effect guard, SL4.0ch02:39,723,766 (18 against 29, where about 10 of the 47 are
expected cut short). SL4.0ch06:14,511,632 is unchanged: 59 genotypes still carry fix 2's
`GGTTTCC` (360 against 395 reads, no slide stretch). Without a truth set, which side is right at
the 7 tomato loci is not measured.

**What would fix the two-alignments case.** The reads showing the spelling carry a compensating
indel further along the same read, so that the read's net length change equals the deletion's
plus the indel the deletion's own reads carry. Seeing that needs the read's later indel at the
generic locus — per-read information the merge does not have either — or a merge of the two
spellings where the STR record and the generic record meet (`src/run/edge_deletion_gathering.rs`,
which works on finished records). It is a separate item.

## 7. The options ranked

| | option | fixes | risks | cost | across the range |
|---|---|---|---|---|---|
| 1 | **share test with the length reach and the effect guard (candidate)** | all 10 HG002 losses at 30×/50×; tomato's 7 long-repeat loci; keeps chr10 | gives up 5 real SNPs beside long repeats (back to before fix 2); read length is a constant 150; two values fitted on HG002 | about 120 lines in one file; a reference fetch of 150 more bases a side at loci that have a deletion and three or more alleles | see below |
| 2 | share test, floor of 6 kept | the same at 30×/50× | gives up chr20 at 5× and one 10× site | the same | at 3× to 5× falls back to before fix 2 everywhere |
| 3 | per-read evidence | most of the same; 2 more at 10× | keeps another haplotype's cut-short reads (chr17); the *extent* form loses chr10 | walk-to-merge field, psp format bump, hundreds of lines | needs reads that reach past the stretch: none beside a run as long as a read |
| 4 | `main` as it is | — | 4 to 6 invented alleles at 30×/50× on HG002 | none | grows with depth and cohort size |
| 5 | drop fix 2 | the losses | loses chr10 and every gain | none | — |

None of them fixes the two-alignments case (stuttering chr1:813,131, tomato ch06).

**The candidate across the range.**

- *One sample at 3 to 5 reads*: the smallest share the model gives is about 1 in 21 (no stretch, a
  2-base deletion), and there two spelling reads always have a chance above 1 in 100 of being cut
  short, so they are re-read as before fix 2; three against three can be kept beside no stretch
  (chance about 1 in 500). HG002 5×: one locus kept (chr20, right), none wrong.
- *One sample at hundreds of reads*: the binomial is powerful, so the decision rests on the
  modelled share and the effect guard. A spelling never has more reads than the deletion (an
  existing guard), so at most half of the two alleles' reads; the effect guard asks for twice the
  expected share. **Past an expected share of a quarter — a slide stretch of about a quarter of a
  read — the spelling is always re-read**, whatever the depth, which loses a real SNP there as
  before fix 2 (HG002 chr6:72,910,557, beside 41 bases).
- *Thousands of samples*: the counts are pooled, as now; a common SNP haplotype is kept when it
  passes the half-as-many test and the share test; a rare one against a common deletion already
  fails the half-as-many test. The effect guard is what keeps a small error in the modelled share
  from becoming significant at 100,000 reads. The binomial sums one term per read, which is
  negligible at a locus where fix 2 is asked.
- *Read length*: no read length reaches the merge, so 150 is a constant
  (`READ_LENGTH_FOR_THE_CUT_SHORT_SHARE`, `src/run/records.rs:227`). Longer reads (long-read
  data) make the true share smaller, so the test re-reads more than needed — safe. Reads shorter
  than 150 make it larger, so the test keeps on less evidence than it should: at 100-base reads
  the true share is half as large again as modelled. Measured the other way round (100 assumed on
  148-base reads) it cost half the gains and wrote nothing wrong. Carrying each sample's read
  length to the merge would remove the constant; it is the same plumbing as option 3, much
  smaller (one number a sample, in the psp header).

## 8. The candidate commit

`45aab8a4`, `src/run/records.rs` and its tests only:

- `deletion_reads_cut_short_share` (`:537`) — the slide stretch on each border the spelling
  matches, the reach, and the share;
- `too_many_to_be_the_deletion_cut_short` (`:579`) with `binomial_upper_tail` (`:594`, through
  `crate::float` so every platform gives the same bits);
- the four constants at `:227–247`; the floor `MIN_DELETION_READS_FOR_THE_RATIO` is removed;
- the flank fetched for a locus with a deletion allele grows by 150 bases (`:322`).

Its output equals the research build's candidate arm byte for byte on HG002 at all four depths.

**Tests.** `a_snp_against_a_deletion_beside_a_long_run_is_reread` (10 against 14 beside a 60-base
run re-read; the same counts beside chr10's 15-base run kept) and
`a_snp_against_a_deletion_is_judged_on_the_pooled_reads` (pooled 9 against 12 kept, pooled 3
against 6 re-read) fail on f1843cba and pass here; `the_cut_short_share_follows_the_stretch_and_both_borders`
pins the share and a 30,000-read case. `cargo test --lib --tests`: 5,325 library tests and the
integration tests pass.

**Gate.** `./scripts/code_quality_oracle.sh --identity` on the commit before its comment-only
amend: exit 0, all 66 checksums equal to the baseline: no gate output moves. Timing was not measured; the change adds work only at
loci with a deletion allele, three or more alleles, and a spelling — a few hundred per HG002 run.

## 9. Recommendation

1. **Adopt the candidate (`45aab8a4`)**, owner's decision since it changes output. It removes
   every invented allele fix 2 writes on HG002's tandem-repeat regions at 30× and 50× (ten sites),
   keeps the case fix 2 was written for, gains one site at 5×, and at the 7 tomato loci it changes
   re-reads spellings beside 20- to 47-base repeats, the shape it targets. What it gives up is five
   real SNP haplotypes beside long repeats, which go back to the pre-fix-2 call.
2. **Do not build the per-read field for this.** Replayed, it does not beat the share test, it
   cannot see another haplotype's cut-short reads, and it costs a psp format change.
3. **Open a separate item for one haplotype aligned two ways** (stuttering chr1:813,131, tomato
   SL4.0ch06:14,511,632); it is not an early-stop problem.
4. **If the read-length constant is a concern**, carry each sample's read length to the merge
   (one number a sample) rather than lowering the constant.

## 10. What this does not cover

- **Cohorts larger than 63 real samples.** The effect guard is argued, not measured, at thousands.
- **Reads other than about 150 bases**, except the one HG002 run with 100 assumed.
- **The whole-genome HG002 benchmark and the other GIAB samples** were not run; all HG002 figures
  are over the 50,000 tandem-repeat regions, one sample.
- **Tomato has no truth**; §6's verdicts on its 7 changed loci are not measured.
- **The per-read numbers are a replay from the BAM**, which does not apply the STR-edge rules the
  merge applies (chr10 shows 2 spelling reads in the BAM, 7 in the merge).

## 11. Held-out check (asked for after the candidate was committed)

**Why.** The reach per deleted base and the significance of 1 in 100 were chosen on the same
50,000 tandem-repeat regions they were scored on. This checks the candidate, unchanged
(`45aab8a4`: 1 in 100, the same reach, read length 150), on HG002 sites it was not tuned on.

**The set, fixed before any run.** The tandem-repeat benchmark's alignments cover only its
50,000 regions, so no held-out tandem-repeat reads exist on the laptop. The only other HG002
reads here are `benchmarks/human_genome_bottle/crams/HG002_reads_selected_1000_rg.cram` (the
same 148-base novoalign reads, about 300×, over 1,000 random GIAB benchmark regions). The held-out
set is those 1,000 regions minus every one within 1,000 bases of any of the 50,000, each clipped to
GIAB v4.2.1's HG002 confident regions: 892 intervals, 3.94 Mb (`heldout_regions.py`,
deterministic; the BED's md5 was `f2e0b93a1778d3c68a05f4140c8554e8` before any call was made).
The truth is GIAB v4.2.1's HG002 small-variant truth, since the tandem-repeat truth covers only the
50,000 regions. Depths: `samtools view -s 42.<fraction>` (seed 42), each fraction the target
depth over the measured mean depth of 301.44 over the set. Arms and scorer as in §2: `off` and
`main` from the research build, the candidate from the release build of `45aab8a4`
(`run_heldout.sh`).

**Criterion, stated by the coordinator before the run:** the candidate holds if, summed over the
four depths, its net (right − wrong) is at least `main`'s, and at no depth does it have more wrong
sites than `main`.

| arm | 5× | 10× | 30× | 50× | net |
|---|---|---|---|---|---|
| fix 2 asked at (loci) | 1 | 5 | 14 | 18 | |
| `main` | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 1 | −2 |
| candidate | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 |

**Verdict: holds** (net 0 against −2; wrong sites 0, 0, 0, 0 against 0, 0, 1, 1). The candidate
turns no site wrong.

`main`'s loss is chr7:125,386,722 at 30× and 50×: the truth is a homozygous 18-base deletion
(`TATATGTGATATATAATAC>T`), and `main` keeps a spelling of it cut short (10 reads against 14 at
30×, 16 against 18 at 50×) beside a 23-base slide stretch, writing an allele no haplotype carries.
The candidate expects about 36 reads in 100 of that deletion to be cut short there and re-reads
them — the long-repeat shape of §1.

**What the check cannot show.** These regions are random, not tandem repeats, so fix 2 is asked
at 1 to 18 loci instead of 80 to 437, and the candidate's VCFs are byte-identical to `off`'s at all
four depths: it neither gained nor lost a site. The check confirms that the candidate removes
`main`'s one held-out error and adds none; it cannot confirm that the candidate's gains over `off`
on the tuning set (chr10:28,797,709 and the others in §3) carry over to new tandem repeats. That
would need HG002 reads over tandem-repeat regions outside the 50,000 (GIAB's full alignments,
not on the laptop).

## Files

In `doc/devel/reports/reviews/str_edge_fix2_early_stop_2026-11-30/`:

- `research_switch.patch` — the research build (apply to f1843cba);
- `run_hg002.sh`, `run_tomato.sh`, `run_stutter.sh` — one arm on each dataset (`PVC=` picks the
  binary, the remaining arguments are environment settings for the research build);
- `score_hg002.sh`, `sitecmp.py` — the per-site scorer against the GIAB truth;
- `perread.py` — the per-read replay and the keep lists it hands the research build;
- `gtdiff.py` — genotype changes between two cohort VCFs;
- `heldout_regions.py`, `run_heldout.sh` — the held-out set of §11 and one arm on it.

The scripts expect the GRCh38 and tomato repeat catalogs in `<worktree>/tmp/catalog/` (copies of
the gate's), and the stuttering cohort in the `cq-str-edge-fixes` worktree's
`tmp/stutter/pcr_50_15` (`STUTTER_DIR=` to point elsewhere); that cohort is not committed.
