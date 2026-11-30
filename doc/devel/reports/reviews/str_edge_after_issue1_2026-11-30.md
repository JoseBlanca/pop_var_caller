# STR edges after the issue 1 fix: what is still called wrong, and why

Research on branch `research-str-edge`, from `code-quality` at 24175298 (which is `main` 8bdc5a48
plus one documentation commit). No code was changed. It follows
`doc/devel/reports/reviews/issue1_str_neighbour_split_2026-11-28.md`, which analysed GitHub
issue 1, and the fix merged at 3a2ad0db (`src/locus_generation/tract_edge.rs`).

## 1. The findings

**Most of the fix's remaining losses on HG002 are not the shape the issue reporter warned
about.** Of the 14 tracts the fix turned from right to wrong at 30× or 50×, the DNA the fix
writes is the truth's at 2 (the truth set is wrong there), 4 were already wrong before the fix,
and 8 are real losses with six different causes, one of which is that shape (§4). Against them, the fix
turned 23 tracts from wrong to right at 30× and 21 at 50×.

**A SNP that completes a repeat unit is rarely wrong after the fix.** On HG002, 88 tracts at
30× have a flank SNP that extends the repeat *and* a length change on the same haplotype; the
fix calls 15 more of them right. 196 have the SNP with no length change; the fix lost 1 of them to
this shape (chr7:100,179,264, at 30× only). The reads alone cannot tell the two apart (§3.2), but the reads
of one sample together can: at chr7 only 7 in 58 reads that carry the SNP also carry the extra
base, which is the stutter of the 18-base run the SNP creates, against all of them at the
reporter's case 1.

**Both tomato63 sites are wrong because the gate's tomato reads carry BAQ**, the base-quality
rewrite pvc does not support (`doc/user/methods.md:127–131`). On the same reads without BAQ,
the fix calls both sites right (§5). The site the request calls 5505539 is 3505539.

**Three of the four "similar situations" are rare or already handled** (§6). Indels in the
right flank that a mirror of rule 1 would move are a tenth as common as on the left, mostly
single reads, and at two of the ten tracts with two or more such reads the truth has a real
flank deletion that the mirror would pull into the tract. Separate repeat tracts are never
closer than 15 bases. Bundles show the issue 1 shape as often per locus as single tracts do, so
extending the fix to them would reach about a tenth as many loci again.

### The fixes, ranked

Ranked by what each corrects for what it costs. Each is described in the section named.

| # | fix | what it corrects | cost | risk |
|---|---|---|---|---|
| 1 | The benchmark's tract list starts one base early; flag two truth-set errors (§4.1, §4.8) | Scores, not calls: 2 tracts scored wrong that the reads and the parents say are right; SNPs on the base before a tract charged to the tract | Hours, in `benchmarks/` | None to the caller; published tract numbers move |
| 2 | The gate's tomato16, tomato63 and tomato1 steps read BAQ'd CRAMs; switch them to `crams_nobaq` (§5) | Every indel result on those steps is on unsupported input | Hours; a new baseline, which needs the owner | None to the caller |
| 3 | A read whose alignment starts on a generic record's first base is counted as the reference for an insertion spelled in front of that base (§4.5) | chr1:204,112,502 at both depths | Small, in the generic path | Low; needs a test of the claimed-junction insertion |
| 4 | The merge with a widened STR record matches alleles by their first bases, so a SNP that joins a homopolymer pairs with a deletion (§4.7, §5.2) | chr10:28,797,709 (with its re-read partials), tomato 3505539 on BAQ input | Small to medium, in `edge_deletion_gathering.rs` and the re-read of partial reads | Medium; the pairing rules were tuned on HG002 chr20 |
| 5 | Rule 2 splits an insertion whose remainder is one misread base (§4.3) | chr17:7,312,110, and two low-confidence calls | Small, in `tract_edge.rs` | Real: the obvious guard also refuses a true `CT` remainder (chr1:204,112,502); measure before adopting |
| 6 | Reads of one haplotype that stop before the pinning mismatch are not moved and count the length change in the flank (§4.6) | chr9:83,662,274 | Medium | Low |
| 7 | The stutter of a read whose flank SNP lengthens the run is looked up at the tract's reference length (§3.5) | chr7:100,179,264 | Medium to high: a psp field and a per-read lookup in the STR emission | Medium; affects every tract with a unit-completing SNP |
| 8 | The flank remainder after a split is genotyped alone and is often too weak to call (§4.4) | 2 tracts whose DNA was wrong before the fix too | High: carry the remainder in the STR allele, as flank deletions already are | High; it is the representation change the issue report deferred |
| — | Not recommended: a mirror of rule 1 in the right flank (§6.1), and the homopolymer guard already measured and reverted (67028cf4) | | | |

**Fixes 5 to 7 were then measured on the stuttering benchmark (§7), and none is worth building
now.** Both guards proposed for fix 5 break more genotypes than they mend (1 gained against 11
lost at 50 samples × 15×). The shapes of fixes 6 and 7 did not cost a genotype there, though
the benchmark understates 7.

## 2. How this was measured

**Builds.** Two copies of `pvc`, each from `git archive` into the worktree's `tmp/`, built with
native cargo in the `profiling` profile (release code without link-time optimisation):

- *before the fix*: e8634420, the first parent of the fix's merge 3a2ad0db;
- *after the fix*: 24175298.

**HG002 tandem-repeat benchmark.** GIAB's HG002 tandem-repeat truth over its 50,000 Tier 1
regions, at 30× and 50×, called the way the benchmark suite calls pvc
(`benchmarks/suite/lib/callers.py:45–56` with `--call-satellites`,
`benchmarks/suite/bench/hg002_tr.py:34`): `call-from-alignments --defaults --call-satellites
--refine-genotypes off --threads 4`. Each run took 35 seconds. The tracts are the `ssr_locus`
rows of `pvc dev type-regions` over the regions, as the suite makes them.

The scorer is `benchmarks/lib/tract_qual_experiment.py`, which rebuilds both copies of the DNA
from each side's records and compares them. It compares over two windows, and this report
uses both:

- **the tract comparison**: the tract's own bases;
- **the neighbourhood comparison**: the tract and ten bases either side
  (`GENOTYPE_REACH`, line 169), which also sees an event written just outside the tract.

The scorer writes a per-tract verdict for the first only. A scratch copy of it also wrote the
second; nothing else changed, and its self-test passes. The totals reproduce the fix's report
exactly: neighbourhood +17 tracts at 30× and +13 at 50×, tract comparison −21 at 30×.

**Per-read evidence** came from `pvc generate-psps` over the regions concerned, then
`pvc dev inspect-psp` (what each read showed) and `pvc call-from-psps --explain-loci`
(candidates, likelihoods and each record's fate), and from `samtools view` on the BAMs. The
scratch scripts are under the worktree's `tmp/`, which git ignores.

**Tomato.** The gate's 63 accessions (`scripts/code_quality_oracle.sh:173`, the `crams`
directory) over SL4.0ch01:3,410,001–3,415,000 and 3,503,001–3,508,000, `--defaults`; the calls
at both sites equal the gate's recorded VCF. The same run on `crams_nobaq` (the same reads
without BAQ) is the comparison in §5.

## 3. Problem 1: a SNP that completes a repeat unit

### 3.1 What the reads look like

*A unit-completing SNP* is a flank substitution whose new base is the one the repeat would have
there, so the run in that haplotype is longer than the catalogued tract. *Joined run* below
means that longer run.

| site | the truth | reads that carry the SNP: with the length change / without | reads without the SNP |
|---|---|---|---|
| Reporter's case 1, P1_02: `G907C` before `(AC)9` | `1\|0`: the SNP plus one `AC` on the same haplotype | 5 / 0 (all spanning reads) | 9, none with an insertion |
| HG002 chr7:100,179,263 `G>T` before `T13` | `0\|1`: the SNP alone, so a `T18` run | at 300×: 7 / 51 (12%); at 30×: 1 / 3 | at 300×: 83, 2 of them one `T` longer (2.4%) |
| HG002 chr9:114,630,279 `T>C` before `(ATCC)9` | `1\|0`: the SNP alone | at 300×: 64 / 0; at 30×: 7 / 0 | at 300×: 71, none longer |

Counts are reads whose alignment covers the repeat and a few bases either side; reads that stop
inside it are left out, which is why the 30× counts are small.

At chr7, both haplotypes stutter, and the haplotype with the SNP stutters about five times as
often: its run is 18 bases, not 13. Seven reads in 58 is what an 18-base run's stutter looks
like. All of the reporter's carrier reads carry the extra unit, which is what a real allele
looks like.

### 3.2 Why one read cannot tell them apart

A chr7 read from the SNP haplotype that slipped one `T` reads `…TTTTTTTTTTTTTTTTTTT GGG…` (19
`T`s). A read from a haplotype that really carried the SNP and one more `T` reads exactly the
same bases. The mapper writes both the same way: one `T` inserted at the left-most place in the
run, which is before the SNP, so the mismatch pins it in the flank. Rule 1 moves both onto the
tract. The read carries no information about which haplotype produced it. **What differs is the
proportion of the SNP haplotype's reads that carry the extra base**, and that is a property of
the reads together, not of any one of them.

### 3.3 chr9:114,630,279 is a truth-set error, not a caller error

The fix writes the SNP plus two `ATCC` units on one haplotype, which the truth does not have. The
reads and the GIAB small-variant truth both say the fix is right:

- at 300×, all 64 spanning reads that carry the SNP also carry the two extra units;
- in GIAB v4.2.1 (`benchmarks/giab/all_bench_regions/vcfs/`), HG004, the mother, is homozygous
  for the same haplotype (`C>CCATCCA` at 114,630,278 and `T>TCC` at 114,630,279, both `1/1`),
  so HG002 must carry it on one copy. v4.2.1 has no call for HG002 there.

The same holds at chr2:199,167,450 (§4.8). The commit that reverted the homopolymer guard
(67028cf4) counted chr9 as a loss; it is not one.

### 3.4 How often it happens

From the truth set and the reference: every tract with a truth SNP within one repeat unit
before it whose new base continues the repeat, split by whether a haplotype carrying the SNP
also carries a length change in the joined run. Neighbourhood comparison, HG002, 30×:

| truth | tracts | right before the fix | right after | turned right | turned wrong |
|---|---|---|---|---|---|
| SNP and a length change | 88 | 38 | 53 | 15 | 1 (chr10:28,797,709, §4.7) |
| SNP alone | 196 | 116 | 115 | 2 | 3 |

Of the three turned wrong where the truth has the SNP alone, only chr7 is this mechanism:
chr9:114,630,280 is the truth's error and chr9:83,662,274 is §4.6. At 50×, chr7 is right after
the fix too, and the shape loses nothing. A guard that refused the move at homopolymers was
measured before the merge and turned 7 tracts wrong for the 1 it fixed (67028cf4): 42 of the 88
above are homopolymers, and the fix turned 7 of those right.

Tracts beside a unit-completing SNP with no length change are wrong in about one case in three
(62 of 180 compared, both builds), against about one in ten for tracts overall. I did not look
into why.

### 3.5 What could tell them apart

| evidence | what it needs | one sample | about 3 reads a position | thousands of samples |
|---|---|---|---|---|
| **The stutter of the joined run.** A read whose flank continues the repeat is scored with the slippage of the longer run | Each observation records how many flank bases beside the tract continue the repeat in that read. The STR emission looks its slippage up at the joined length | Works: decided per read | Works, but one or two reads cannot separate a 13% stutter from a real allele either way | Works; cost grows with reads only |
| **Co-occurrence within a sample** (read-backed phasing): of the reads that carry the SNP, the share that carry the length change | Per sample, reads counted by SNP present and tract length; a real allele gives nearly all, stutter the joined run's rate | Works at 30× and above: chr7 is 7 in 58 at 300×, 1 in 4 at 30× | Fails: the SNP haplotype has one or two reads | Works per sample; can be pooled (next row) |
| **Allele frequencies across the cohort**: a real SNP-plus-length allele is carried whole by its carriers; stutter is a small share in every SNP carrier | The co-occurrence counts above, summed over SNP carriers | Absent | Works once enough carriers are pooled | Strongest; it is the existing cohort prior's job once the counts exist |
| **Scoring candidate haplotypes against all reads**, as HipSTR does: the haplotypes are the flank SNP with each tract length, and every read is aligned to each | A haplotype aligner on the STR path, which today compares tract spellings only (`src/locus_generation/ssr.rs:894`, `measure_reads`) | Works | Works as well as the stutter model allows | Candidate haplotypes multiply with the cohort's SNPs and lengths; HipSTR caps them |

**Where it would live.** The slippage of a tract is chosen once per tract, keyed by its period and
its reference repeat count (`src/calling/inference/repeat_tract_parameters.rs:290–320`,
`gather_for_locus`). The first idea moves that choice to the observation: the STR path would
record the joined-run length beside each observation, as it records a flank deletion today
(`FlankDeletion`, `src/locus_generation/mod.rs:646`), which is a psp format change, and the
emission would look up slippage per observation rather than per tract. The co-occurrence test
would sit in STR candidate selection (`src/calling/allele_candidates/ssr.rs`), refusing a length
allele whose reads all carry a unit-completing SNP and number no more than the joined run's
stutter predicts. It needs the same per-read SNP flag. Candidate selection is the wrong place
for one sample at low depth, where it cannot tell; the emission is right at every depth.

**My recommendation is not to build any of these yet.** The shape cost one tract at one depth on
HG002, and the fix gained 15 at the same depth. Measure it first where it may be common: a
cohort with many unit-completing SNPs (the stuttering benchmark, which plants a SNP near one
segment in ten).

## 4. Problem 2: the tracts the fix turned wrong on HG002

The fix's report listed 10 tracts at 30× and 9 at 50× whose tract comparison went from right to
wrong and whose neighbourhood comparison is wrong after the fix. My runs give the same lists,
12 tracts across the two depths. Two more turned wrong in the neighbourhood comparison only. All
14, with the cause of each:

| tract (1-based) | lost at | before the fix | after | cause | § |
|---|---|---|---|---|---|
| chr9:114,630,280–315 `(ATCC)9` | 30×, 50× | SNP only | SNP + 2 units | truth-set error | 3.3 |
| chr2:199,167,451–486 `(CA)18` | 50×, neighbourhood | | +3/+4 units | truth-set error | 4.8 |
| chr7:100,179,264–276 `T13` | 30× | 13/13 | 13/14 | joined run's stutter moved onto the tract | 3 |
| chr17:7,312,110–129 `T20` | 30×, 50× | 20/27 | 26/27 | rule 2 splits a misread last base | 4.3 |
| chr6:10,870,621–637 `A17` | 30× | 17/20, GQ 3 | 17/19, GQ 4 | rule 2, one read, on a near coin-flip call | 4.3 |
| chr10:38,115,067–116 `(GT)25` | 50× | 22/27, GQ 3 | 22/26, GQ 19 | rule 2, one read, on a near coin-flip call | 4.3 |
| chr1:168,123,538–579 `(AC)21` | 30×, 50× | wrong | wrong | remainder dropped for low quality | 4.4 |
| chr6:160,587,752–799 `(TG)24` | 30× | wrong | wrong | remainder dropped for low quality | 4.4 |
| chr9:26,105,013–056 `(TG)22` | 30×, 50× | wrong | wrong | remainder outside the benchmark region | 4.4 |
| chr8:17,009,368–409 `(TA)21` | 30×, 50× | wrong | wrong, same DNA | split of an insertion that is not a repeat | 4.4 |
| chr1:204,112,502–527 `(CA)13` | 30×, 50× | right | flank remainder `0/1`, truth `1/1` | reads starting at the record counted as reference | 4.5 |
| chr9:83,662,274–313 `(AC)20` | 30×, 50× | right | one deletion counted twice | reads that stop before the mismatch not moved | 4.6 |
| chr10:28,797,709–723 `A15` | 30×, 50×, neighbourhood | right | an allele 6 bases short | the merge with a widened record | 4.7 |
| chr14:99,685,318–325 `C8` | 50× | right | plus a `0/1` SNP at QUAL 4.2 | a junk read's insertion moved | 4.7 |

"Wrong" in the before-the-fix column means the neighbourhood comparison was already wrong.

### 4.1 One base of every tract in the score is the flank's

`pvc dev type-regions` writes 0-based, half-open rows (`src/cli/typed_regions.rs:363–365`), and
the suite subtracts one more from the start (`benchmarks/suite/bench/hg002_tr.py:104`). So every
tract the suite scores starts on the flank's last base: chr7's tract is scored from 100,179,263,
the SNP. A SNP on that base counts against the tract comparison. It does not move the
neighbourhood comparison, which is why this report leans on that one.

### 4.2 The joined run's stutter (chr7)

§3. At 30× the tract saw 7 complete reads of `T13` and 1 of `T14` before the fix. Rule 1 moves one
more read's extra `T` past the SNP, so it now sees 6 and 2. Two in eight is more than the model
allows for a `T13` run's stutter, so it calls a `T14` allele, at GQ 6.

### 4.3 Rule 2 splits an insertion whose last base is a misread

Rule 2 cuts an insertion on the tract's last base after its leading whole units. When the
remainder is one base, that base is often a misread rather than a flank event:

- **chr17:7,312,110, `T20`, truth 20/27.** At 300×, 19 of the 30 reads that carry the longer
  allele show 26 `T` and then an `A`; the other 11 show 27 `T`. A misread at the end of a long
  homopolymer is the likelier story: the truth has 27 `T` and no extra `A`, and no generic
  record for that `A` was called. The base build was right because it counted these reads at the
  reference length.
- **chr6:10,870,621, `A17`, truth 17/20,** and **chr10:38,115,067, `(GT)25`, truth 22/27.** In
  each, one read with an edge insertion (`AG`, `GTGC`) now counts one unit longer. The calls
  had GQ 3 to 4 and turned on that read.

**A guard and its risk.** Refusing the split when the remainder is one base would have kept all
three. Refusing it when the remainder is no longer than one unit and differs from a unit by one
base would also refuse chr1:204,112,502, where the remainder `CT` is real on both haplotypes.
Either needs measuring on both HG002 depths and the stuttering benchmark before adoption.

### 4.4 Rule 2 is right, and the remainder is lost

In four tracts the truth has a length change *and* a few flank bases on the same haplotype.
Rule 2 now gives the units to the tract, which is right, and the remainder to the generic path.
None of the four had the right DNA before the fix either.

- **chr1:168,123,538 `(AC)21`.** The remainder `AT` has 4 reads in 16 at 30×. The generic record
  is `0/1` at QUAL 5.3, which the artifact correction lowers to 0, below `--min-site-quality`.
- **chr6:160,587,752 `(TG)24`.** Remainder `TTTC`, 5 reads in 16 at 30×, QUAL 4.4, dropped the
  same way. At 50× it is called, and the neighbourhood comparison is right.
- **chr9:26,105,013 `(TG)22`.** The benchmark region ends on the tract's last base, so the
  generic record that would hold the remainder `TA` lies outside the analysed ground. Before the
  fix the whole insertion was lost the same way.
- **chr8:17,009,368 `(TA)21`.** Reads carry `TATG` inserted after the tract; the truth writes the
  haplotype as 13 SNPs and a deletion further on, which the reads do not support. Rule 2 takes
  `TA` off the front as a unit. Both builds write the same DNA.

The general repair is to genotype the units and the remainder as one allele (§1, fix 8). That is
the "widen the STR record over a flank variant" option of the issue report (its §4(b)), with the
remainder recorded per read as flank deletions already are.

### 4.5 Reads that start on the generic record's first base (chr1:204,112,502)

The truth has `CA CA CT` on one haplotype and `CA CA CA CA CT` on the other. After the fix the
tract is right (15/17), and the remainder `CT` is a generic record called `0/1` from 20 reads
against 3; it should be `1/1`. The 3 reads all start at 204,112,528, the record's first base: one
with no clipping, one with `T` soft-clipped and one with `CT` soft-clipped. The insertion is
written in front of that base (the claimed junction insertion), so these reads cannot show it,
and two of them carry it in their clipped bases. They are counted as the reference. Before the
fix the same 3 reads sat in one multi-allelic record with both whole insertions, where they did
not change the call.

### 4.6 One haplotype, two treatments (chr9:83,662,274)

A `TA` repeat runs into this `(AC)20` tract, and one haplotype has a 2-base deletion at 83,662,267
with a mismatch at 83,662,275. Rule 1 moves the deletion onto the tract in every read that
reaches the mismatch. Reads that stop before 83,662,275 have no mismatch to trade and are left
alone. The deletion is then counted on the tract (`(AC)19`, from 5 reads) and in the flank (4
reads), which is the double count of the reporter's case 3, recreated by the rule. Treating such
reads as partial for both records would prevent it; the existing handling of reads inside an
indel's slide range (7a1e2417) is the place to extend.

### 4.7 Interactions with other machinery

- **chr10:28,797,709, `A15`.** One haplotype has a 7-base deletion that crosses the tract's left
  edge, so the STR record is widened over the flank. The other has `G>A` on the flank's last base (joining the
  flank's `AAAAA` to the tract) and two more `A`. After rule 1 that haplotype's 7 reads spell
  the SNP alone in the flank, `TAAAAAA`. Because a run of `A` continues past the generic
  record's end, the re-read of reads cut short (`src/cohort_observation.rs:330–343`,
  `sequence_may_run_on_past`) treats them as possibly the deletion allele followed by the tract:
  the explain table gives them `may_run_on_past=right` and fits them only to the deletion. The
  SNP allele is left with no complete read and is not a candidate; the deletion is called `1/1`;
  the merge then writes the second haplotype as `A17`, six bases shorter than the truth's `A23`.
- **chr14:99,685,318, `C8`.** In a C-rich stretch, one read with a 22-base insertion 14 bases
  before the tract (CIGAR `93M22I21M12S`) was in the generic record before the fix and made it
  span 99,685,304–317. After the fix it is not there, so the record shrinks to single bases, and
  3 reads with `C` for the flank's last `G` become their own SNP, called `0/1` at QUAL 4.2. The
  benchmark region also ends inside the tract.

### 4.8 chr2:199,167,450 is a truth-set error too

The truth writes `+CACACACA` homozygous. At 300×, 53 spanning reads carry 3 extra units and 39
carry 4; GIAB v4.2.1 calls HG002 `1/2` for exactly those two insertions, and HG003 the same. The
fix writes +3/+4, which is what the reads and v4.2.1 say.

## 5. Problem 3: the two tomato63 sites

### 5.1 The gate's tomato reads carry BAQ

The tomato16, tomato63 and tomato1 steps of the gate read `benchmarks/tomato1/crams`
(`scripts/code_quality_oracle.sh:173`), whose headers record `samtools calmd -A`. On those reads
the base qualities beside an indel are rewritten towards 0: SRS3394696's reads read
`0 0 0 0 0 3 3 4 5 6 8 11` along the `T` run where the same reads in `crams_nobaq` read 36. pvc
does not support such input (`doc/user/methods.md:127–131`). Only the gate's tomato3x and
tomato285 steps read `crams_nobaq` (lines 46–47).

### 5.2 3505539 (SRS3394696, a 13-`T` run)

Reference `C G A T T T A T8 G G` (3,505,533–3,505,549). On the reads without BAQ, 9 of SRS3394696's 13
spanning reads show `C G A` then 13 `T`: the `A` at 3,505,539 read as `T` (joining `TTT` to the
`T8` tract) and one `T` more. Two show 14 `T`, one 12 and one another spelling.

**Why the 13-`T` allele is not offered.** It is not a candidate-selection rule. On the BAQ'd
reads, the STR path stores no observation for the reads that carry the length change: a complete
tract must clear a base-quality gate (`src/locus_generation/ssr/classify.rs:988–1004`), and
those reads' `T` run is at quality 0 to 11. The psp holds 2 complete reads at `T8` and 4
partial ones, against 15 complete reads on the same reads without BAQ. With no observation there
is no candidate.

**Why the fix writes "`A` deleted, `T8`", `1/1`.** Another sample's reads delete the `A`, so the
STR record is widened over it. The generic record holds SRS3394696's SNP (`TA>TT` at
3,505,538–539, `1/1` from 14 reads). The merge pairs a generic allele with the STR allele that
"spells" it, and checks only that the STR allele *starts with* the generic allele's bases inside
the widened record (`src/run/edge_deletion_gathering.rs:157–171`). In a homopolymer the deletion
allele `T8` also starts with `T` at 3,505,539, so the SNP is paired with the deletion. This is
a defect of its own, independent of BAQ; I saw it at this site only.

**On the reads without BAQ** the fix calls SRS3394696 `2/2` at the generic record (`TT`, the
SNP) and `2/2` at the tract (`T9`, from 11 complete reads), which spells 13 `T`: right. The build
before the fix calls `2/3`, half right.

### 5.3 3412469 (SRS3394702 and SRS3394663, an `ATA` insertion)

Reference `A A A C T A T10 G` (3,412,466–3,412,482). SRS3394702's 21 and SRS3394663's 11 carrier
reads have the insertion, which the mapper wrote as `TAA` after the `C` at 3,412,469 in nearly
every read.

**Why they are genotyped `0/0`.** On the BAQ'd reads the likelihood of SRS3394702's reads is the
same, −18.1567, for every genotype over the reference, `CTAA` and `CTAATA`; SRS3394663's is
−7.7595 for all ten genotypes. The reads' error, taken from the lowest base quality near the
locus, is so high that they favour no allele, and the prior then picks `0/0`. This is the BAQ
input, not a genotyping or prior defect, and not issue 1: before the fix the same reads made the
whole record fall below QUAL 1.

**The non-reference calls in samples "with no reads there"** are SRS3394695 and SRS3394707. They
have 18 and 8 reads, showing a different allele: `A>T` at 3,412,471 (joining the `T` before it
to the tract) and one more `T`, which rule 1 writes as the SNP `CTT` plus `T11` on the tract. On
the BAQ'd reads their likelihoods for `CTAA`, `CTAATA` and `CTT` are equal to four decimals
(−12.4766), so the prior chose `CTAATA`, the cohort's commonest. `CTT` is then dropped from the
written record because no genotype names it, which is why their AD is `0,0`.

**On the reads without BAQ** the fix writes the record with all three alleles and calls
SRS3394702 `0/2` and SRS3394663 `2/2` for the insertion, and SRS3394695 and SRS3394707 `3/3` for
the SNP with `T11` on the tract, which is what their reads spell. The build before the fix calls
the insertion right too, in a wider record, and SRS3394695 `3/4` (one copy with the extra `T`,
one without), where all 14 of its spanning reads carry it.

## 6. Problem 4: similar situations the fix does not cover

Counted on HG002 at 30×, reads with mapping quality 20 or more, over the 21,416 tracts of the
benchmark regions.

### 6.1 The right flank

A mirror of rule 1 would move an indel in the right flank, within 15 bases and with a mismatch
between it, leftward onto the tract's last base, when that adds no mismatch.

| | reads | tracts | tracts with 2 or more reads |
|---|---|---|---|
| left flank, rule 1 as built | 1,061 (761 insertions, 300 deletions) | 323 | 84 |
| right flank, the mirror | 125 (56 insertions, 69 deletions) | 84 | 10 |

Tracts are summed over insertions and deletions, so a tract with both is counted twice.

The mapper places a gap at the left-most of equal-scoring places, so the right-flank shape is
about a tenth as common, and mostly single reads. Of the 10 tracts with two or more reads:

- 7 are right before and after the fix;
- at 2 (chr3:192,538,257 and chr2:61,596,385) the truth has a real deletion in the right flank
  next to real SNPs, which the mirror would pull into the tract;
- 1 is not scored.

**Not recommended.**

### 6.2 Indels between two close tracts

On this ground no two separate tracts are closer than 15 bases: all 49 pairs closer than 16 are
exactly 15 apart. A gap of 15 is inside both tracts'
reach, so one indel there can be rewritten for both. The truth has an indel in the gap at 15 of
the 49 pairs, and the fix changed no verdict at any of them. The consistency hole is real in
principle: each tract's STR path applies only its own tract's rewrite, while the generic walk
applies both (`src/locus_generation/pileup/genome_walk.rs:1120`). It is not seen here.

### 6.3 Bundles and satellites

Both paths skip the rewrite there (`src/locus_generation/ssr.rs:844`). The benchmark regions
hold 2,665 bundles (11% of repeat loci) and 280 satellites. Reads with the rule 1 shape beside a
bundle's edge: 86 reads at 33 bundles, 8 of them with two or more reads; beside a satellite, 37
reads at 2. Per locus that is 1.2% of bundles against 1.5% of tracts, so extending the fix to
bundles would reach about 33 more loci on this ground, a tenth of the 323. Rule 2 needs a period,
which a bundle has only per member. The scorer scores tracts only, so the effect on bundle calls
is not measured.

### 6.4 Interrupted repeats

2,278 of the 21,416 tracts are not pure (their unit is broken at least once). On the 806 of them
the truth calls variant, the tract comparison is right 82% of the time against 89% for pure
tracts, before and after the fix; the fix changed them by −1 (tract comparison) and +2
(neighbourhood). An interruption inside a tract does not change which path owns an indel, so
I found no ownership defect particular to them. The gap in accuracy is a separate question.

## 7. Measured on the stuttering benchmark

Fixes 5, 6 and 7 of §1 were each seen at one or three HG002 tracts. This section counts how
often their shapes occur on the simulated stuttering benchmark, where every genotype is known,
and what the proposed fix for shape 5 would gain and lose there.

### 7.1 The answer

| shape | | 50 samples × 15× | 1 sample × 30× | 1 sample × 3× |
|---|---|---|---|---|
| **5. A misread last base taken as units** (§4.3) | loci with it, per 1,000 STR segments | 33 (100 of 3,000) | 1.5 (18 of 12,000) | 0.08 (1 of 12,000) |
| | genotypes at those loci, wrong | 13 of 103 | 0 of 18 | 1 of 1 |
| | turned right by refusing a one-base remainder | 0 (1 right one turned wrong) | 0 (none changed) | 0 (none changed) |
| | turned right by refusing a one-error remainder | 1 (11 right ones turned wrong) | 0 (none changed) | 0 (1 wrong one changed, still wrong) |
| **6. Reads that stop before the pinning mismatch** (§4.6) | loci with it | 0 | 0 | 0 |
| **7. A SNP that completes a unit, no length change** (§3) | loci with it, per 1,000 STR segments | 0.3 (1 of 3,000; 25 genotypes carry it) | 0.08 (1 of 12,000) | 0.08 (the same locus) |
| | genotypes carrying it, wrong | 0 of 25 | 0 of 1 | 0 of 1 |

A *genotype* is one sample at one STR segment, scored right when both of its called sequences
over the segment and 30 bases either side are the truth's (the benchmark's own scorer). Over the
whole 50-sample run, 7,079 of its 150,000 genotypes are wrong.

**Shape 5 is common in a stuttering cohort and costs almost nothing.** One locus in 30 has a read
whose rule 2 remainder is one misread base, but refusing the split fixes at most 1 genotype in
the 150,000, and the second guard of §4.3 breaks 11 right ones to do it. The 13 wrong genotypes at
those loci are 12 long homopolymers and dinucleotides with several length alleles (`G30`, `T24`,
`(AT)21`) and one pentanucleotide: the segments whose long alleles give rule 2 the most
insertions to split, and the hardest to call anyway. They are wrong at 1 in 8 against 1 in 15 for
variant genotypes overall, but the split is not what makes them wrong, since refusing it fixes at
most one.

**Refusing the split does harm because it sends the read back to the reference length.** At
segment 380 (`(CA)28`, a sample whose truth is `(CA)34` on both copies), one read shows 33 units
and then `CT`. With the split, the tract counts it as 33 units, one unit short, which the stutter
model absorbs: the call is `(CA)34` twice, GQ 16. With the second guard the whole insertion goes
to the flank, the tract counts the read as `(CA)28`, and the call becomes `(CA)28/(CA)34` at GQ 4.
The first guard, which refuses only a one-base remainder, changes too few reads to matter either
way.

**Shapes 6 and 7 are close to absent here, partly by construction** (§7.3). Rule 1 moved some
read at 258 of the 3,000 segments in the 50-sample run, but at 301 of the 314 sample-and-segment
pairs it moved a single read: a misread pinned that read's indel, not a flank variant shared by a
haplotype. No read that carries a moved indel stops short of the mismatch anywhere.

### 7.2 How this was measured

**Builds.** `pvc` and the simulator from 084fa185 (`code-quality`), in the `profiling` profile,
with native cargo. A second, scratch copy of `pvc` adds one test to rule 2
(`split_a_right_edge_insertion_at_the_units`), chosen at run time, for the two guards §4.3 names:

- *refuse a one-base remainder*: no split when one base would be left on the edge;
- *refuse a one-error remainder*: no split when the remainder is no longer than one unit and
  differs from the repeat's next bases at exactly one base. It also refuses chr1:204,112,502's
  real `CT`.

The scratch copy is not committed; nothing in `src/` changed.

**Cohorts.** `examples/ng_str_stutter_benchmark.rs` with `design=pcr`:

- 50 samples at 15×, the benchmark's default genome: 4 Mb, 3,000 STR segments, 500 bundles;
- one sample at 30× and the same sample at 3×: 16 Mb with 12,000 STR segments and no bundles,
  four times the segments so that a rare shape has a chance to appear in one sample.

Reads were mapped with minimap2 (`-ax sr`), as the benchmark does. Each build called each cohort
with `call-from-alignments --defaults --threads 4`, and the calls were scored with
`benchmarks/suite/lib/stutter_score_callers.py`. STR bundles are not scored here.

**Shapes.** A script replays rules 1 and 2 of `tract_edge.rs` on every read's alignment (the
mapper already places each gap at its left-most position, so the caller's left-alignment is not
replayed) and counts, per sample and segment:

- shape 5: reads that rule 2 splits and whose remainder meets either guard's test;
- shape 6: reads whose left-flank indel equals one that rule 1 moves in another read of the same
  sample, but whose alignment stops before the bases rule 1 would move it past;
- shape 7: from the truth, an allele whose only difference from a pure-length allele is a SNP
  in the left flank that continues the repeat, on an allele of the reference length.

### 7.3 What the benchmark cannot show

- **A SNP that continues the repeat is about ten times rarer than on HG002.** The simulator
  plants a flank SNP beside one segment in ten, anywhere within 30 bases, so 14 of the 12,000
  segments have such an allele (1.2 per 1,000), against 284 of HG002's 21,416 tracts (13 per
  1,000, §3.4).
- **Shape 7's mechanism is not simulated.** The simulator stutters an allele at the rate for its
  own repeat count, not the longer run the SNP makes (`examples/ng_str_stutter_benchmark.rs`,
  lines 3367–3373: `repeats: allele.repeats`). So a SNP-alone haplotype stutters no more than its
  neighbours, which is exactly what the caller assumes. Zero errors here says nothing about chr7.
- **Shape 6 needs a flank indel on a haplotype that also has a flank mismatch.** The simulator's
  flanks carry no repeat, and the only indels it plants by a segment are deletions across the
  edge, so the shape can arise only from a unit-completing SNP plus a length change: 1 locus in
  the 50-sample run, where no read stopped short.
- **Misreads are substitutions drawn per base from its quality.** HG002 chr17:7,312,110 has 19 of
  30 long-allele reads ending `T26 A`, a systematic error after a long homopolymer, which the
  simulator does not make. And the simulator plants no real insertion beside a tract, so the risk
  §4.3 named (a real remainder refused) cannot occur here; the harm measured above is a
  different one.

### 7.4 Recommendation

- **Shape 5: do not build either guard.** Refusing a one-base remainder gained nothing and lost
  1 genotype; refusing a one-error remainder gained 1 and lost 11. If chr17 is to be fixed, the
  read should leave the tract count altogether, as a partial read does, not return to the
  reference length; at one HG002 tract it is not worth building now.
- **Shape 6: not worth fixing now.** It occurred nowhere here, and at one tract (chr9:83,662,274)
  in 21,416 on HG002.
- **Shape 7: not worth fixing now, and this benchmark cannot settle it.** HG002 lost 1 of its 196
  tracts with the shape (§3.4). Measuring it on simulated data would first need the simulator to
  stutter a SNP-joined run at its joined length.

## 8. What this does not cover

- **One sample.** Every HG002 number is one high-coverage sample; the tomato sites are one
  cohort of 63 at about 11 reads a sample. Fixes 5 to 7 were counted on the stuttering benchmark
  (§7); nothing else here measures it, and nothing measures a cohort of hundreds.
- **3× and below.** HG002 was called at 30× and 50× only. The co-occurrence evidence of §3.5
  fails there by construction.
- **Bundles and satellites** are counted (§6.3), not scored.
- **The `profiling` builds** are release code without link-time optimisation. The totals match the
  fix's report exactly, so I take the builds as equivalent.
