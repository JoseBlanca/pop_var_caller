# STR-edge fix 2 at low depth: does it call false SNPs? (2026-11-30)

**Question.** The review of changes since 2026-11-26
(`code_quality_2026-11-26/review2_changes_since_review.md`, finding 3) traced, without running
it, a way STR-edge fix 2 could call a SNP that is not there in one sample read a few times. This
report runs it: on a minimal fixture, on GIAB HG002 at 5×, 10×, 30× and 50×, on the tomato
cohort at about 10× and 3×, and on the stuttering benchmark.

**Answer, in three sentences.** Yes: fix 2 writes an allele no haplotype carries when a sample
holds two reads of a deletion that stopped early against two to four complete ones — HG002 at
5× has two such sites (GQ 17 and 6), and the fixture reproduces it at GQ 32 to 34. But low
depth is the smaller half of the problem: at 30× and 50× fix 2 also keeps reads cut short when
they are a third to a half of a deletion's carriers, which happens beside a long repeat, and no
count can tell those from the real haplotype fix 2 was built for. A floor of six complete
deletion reads, pooled over the cohort, removes the low-count failures at every depth at a
small cost and is committed on this branch (`90b16d1a`); the high-count failures need a
different test and are left to the owner.

## 1. What fix 2 does, and the shape under test

`reread_spellings_cut_short` (`src/run/records.rs:253` on `main`) handles reads the mapper laid
straight across the reference because they stopped too close to an indel to place a gap. Such a
read of a deletion carrier, stopping inside the run the deletion slides along, covers the whole
locus and spells the deletion followed by the run — which reads as a substitution. The function
moves those reads to *partial* evidence: reads that count for every allele whose carriers would
have shown the same bases.

Fix 2 (`0e1c16e0`, merged in `8e512229`) added an exception for deletions: a substitution
spelling with at least half as many complete reads as the deletion is kept as a haplotype of
its own (`src/run/records.rs:332–341` on `main`, the closure `haplotype_of_its_own`). The case
it was built for is HG002 chr10:28,797,708, where one haplotype carries a 7-base deletion and
the other a `G>A` joining the flank to an `A` run; the `G>A` had 7 complete reads against the
deletion's 9, and re-reading them lost the second haplotype.

The concern: the counts are pooled over the cohort and trusted at any size. One sample
homozygous for the deletion, read three times, one read cut short: 1 against 2 passes.

Two terms used below:

- **cut-short read**: a read of the deletion that the mapper laid straight across the locus and
  that therefore spells the substitution;
- **the ratio**: fix 2's test, spelling reads × 2 ≥ deletion reads.

## 2. How it was measured

**A research build.** A scratch copy of `pvc` (not committed; the patch is
`tmp/research_switch.patch` in this worktree, which git ignores) chose fix 2's behaviour at run
time and logged every locus where the ratio was asked, with the cohort-wide and per-sample counts:

| mode | the ratio is trusted when |
|---|---|
| `on` | always (fix 2 as merged, `main` 9568b041) |
| `off` | never (before fix 2) |
| `pooled4`, `pooled6` | the deletion has at least 4 / 6 complete reads over the cohort |
| `sample3` | per sample: that sample's deletion has at least 3 complete reads, and that sample's counts pass the ratio |

Built in the `profiling` profile with native cargo; every run `call-from-alignments --defaults
--threads 4`.

**Data.**

- *Fixture*: one 2 kb contig with `C ATCGGA ATCGGT`, one sample, 100-base reads written by hand
  (`tmp/fixture/make.py`): complete deletion reads with a 6-base gap, and cut-short reads that
  stop at the end of the slide and spell `A>T` at its last base.
- *HG002*: GIAB's tandem-repeat benchmark, its 50,000 Tier 1 regions, at 5×, 10×, 30× and 50×
  (`benchmarks/ssr_hg002/bam/`), called as the benchmark suite calls pvc (`--call-satellites
  --refine-genotypes off`).
- *Tomato*: the 63 accessions of `benchmarks/tomato1/crams` (no BAQ, about 10 reads a position)
  over the 80 benchmark regions (8 Mb); the same 63 downsampled to 30% of their reads
  (`samtools view -s 1.3`, about 3×); one accession alone at about 3× (SRR7279529) and one at
  about 10× (SRR7279481).
- *Stuttering benchmark* (`examples/ng_str_stutter_benchmark.rs`, `design=pcr`): the 50 samples
  × 15× and 1 sample × 30× cohorts simulated for the STR-edge report
  (`str_edge_after_issue1_2026-11-30.md` §7), and the 1 × 30× sample downsampled to 10% (3×).

**Scoring.** The tract scorer (`benchmarks/lib/tract_qual_experiment.py`, with
`--truth-errors`, tract and tract ±10 bases) moved by at most 1 tract in 7,343 between any two
modes at any depth, because most of the records fix 2 changes lie outside the catalogued tracts.
So a second scorer (`tmp/scripts/sitecmp.py`) takes every record the modes do not write
identically, widens it to every overlapping record of the calls and of the truth, rebuilds both
haplotype sequences from each side (an unphased call offers every assignment), and counts, per
site, how many of the two called haplotypes are in the truth and how many are not. A site is
*better* under a mode than under `off` when it gets more haplotypes right, or as many with fewer
false ones. Tomato has no truth: there the counts are of changed genotypes, with sites inspected
by hand.

## 3. Does the shape produce wrong calls?

### 3.1 The fixture: yes, from two cut-short reads

One sample, alleles `CATCGGAATCGG` (reference), `CATCGG` (deletion) and `CATCGGTATCGG` (the
cut-short spelling). Reads given as reference / complete deletion / cut short:

| reads | fix 2 (`on`) | before fix 2 (`off`) |
|---|---|---|
| 0 / 2 / 1 | `1/1`, GQ 5 | `1/1`, GQ 7 |
| 0 / 2 / 2 | **`1/2`, GQ 33** — the second allele is the spelling | `1/1`, GQ 10 |
| 0 / 3 / 2 | **`1/2`, GQ 34** | `1/1`, GQ 12 |
| 0 / 4 / 2 | **`1/2`, GQ 32** | `1/1`, GQ 15 |
| 2 / 2 / 1 | `0/1`, GQ 38 | `0/1`, GQ 66 |
| 2 / 2 / 2 | **`0/1` with the spelling as ALT**, GQ 4 — the deletion is gone | `0/1` deletion, GQ 65 |

**The review's exact case, one cut-short read, does not produce a false call**: candidate
selection admits an allele only when some sample shows it in two reads
(`src/calling/allele_candidates/generic.rs:17`), so the single read is left out and only the
genotype quality drops. **Two cut-short reads do**, and with a confident GQ. A real SNP read
that stops at the same base is identical to a cut-short read in what the merge keeps, so the
fixture cannot be made to distinguish them: 2 SNP reads against 4 deletion reads give exactly
the 0 / 4 / 2 row.

How often a sample holds two cut-short reads depends on the share of the deletion's carriers
that stop inside the slide. In the HG002 logs below that share runs from about one in ten (a
short run) to about a half (beside a long repeat).

### 3.2 HG002: at 5× two false alleles; at 30× and 50× more, and of a different kind

Fix 2 against no ratio, on the tandem-repeat regions. *Asked* is the number of loci where the
ratio was consulted; *kept with 2 or more reads* is where it kept a spelling that candidate
selection can admit.

| depth | asked | kept, 2+ spelling reads | sites better | sites worse |
|---|---|---|---|---|
| 5× | 82 | 10 | 1 | 2 |
| 10× | 151 | 24 | 6 | 3 |
| 30× | 335 | 56 | 7 | 9 |
| 50× | 476 | 61 | 8 | 7 |

**At 5× both losses are the review's shape**, one sample with two cut-short reads:

- chr1:231,886,865, truth `CCT>C` heterozygous: fix 2 writes `1/2` with `CTT`, GQ 17, from 2
  reads against 4; before it, `1/1` at GQ 5 (wrong too, but with no invented allele).
- chr2:106,069,167, truth `TCTTTTTTC>T` heterozygous: fix 2 writes `1/2` with `TCTTTCTTT`, GQ 6,
  from 2 against 2; before it, `1/1` at GQ 10.

The gain is chr20:34,899,471, where the truth is a homozygous `T>C` and the reads are 4 against
4: fix 2 keeps the SNP haplotype (`1|2`, one haplotype right), and without it the SNP is lost.

**At 30× and 50× most losses are not low-count.** The counts at the losing sites against the
gaining ones, at 30×:

| | spelling reads / deletion reads |
|---|---|
| fix 2 right (gains) | 10/15, 7/9 (chr10:28,797,702, the motivating case), 11/12, 13/19, 5/10, 11/17, 7/13 |
| fix 2 wrong, 6 or more deletion reads | 10/15, 10/14, 11/15, 5/9, 5/9 |
| fix 2 wrong, fewer than 6 deletion reads | 1/2, 1/2, 3/3, and 2/3 with 3/3 at one locus |

The two rows overlap completely: no count and no ratio separates them. At chr1:239,974,936 the
truth is a homozygous `AGGAC>A`; the 10 reads of the spelling start inside the 40-base `(GGAA)n`
repeat before the locus, so the mapper could not anchor the gap on their left (the 30× BAM
shows `148M` reads starting at 239,974,922–931 beside `106M4D42M`-style ones). Fix 2 writes
`1/2` with an invented allele; before it, the call was right.

### 3.3 The stuttering benchmark: the same high-count failure

- **1 sample at 3× and at 30×**: the ratio was never asked; every mode writes the same VCF.
- **50 samples at 15×**: asked at 18 loci, and one changes a genotype. At chr1:813,131 the truth
  is the STR segment's edge deletion of `AA`, heterozygous in sim027 and sim032; the deletion's
  reads that stop inside the 66-base `(ATTTTT)n` segment spell `CAT`, 14 of them against 15
  complete. Fix 2 writes both samples `CAA/CAT`, an invented allele in place of the deletion;
  before it, both were `CAA/C`, right.

### 3.4 Tomato: few changes, and the one large one is a misalignment

| data | records | ratio asked | kept, 2+ reads | genotypes changed by fix 2 |
|---|---|---|---|---|
| 1 accession, 3× | — | 2 | 0 | 0 |
| 1 accession, 10× | — | 11 | 0 | 0 (QUAL at 2 records) |
| 63 accessions, 3× | 169,894 | 304 | 33 | 104, at 16 records |
| 63 accessions, 10× | 187,534 | 923 | 71 | 141, at 24 records |

At the 3× cohort, 48 of the 104 changed genotypes are one record, SL4.0ch06:14,511,632
`GTTTTT`, where fix 2 adds the allele `GTTTCC` (98 reads against the deletion `GTTT`'s 113). By
hand, in SRR7279497: the reads spelling `GTTTCC` carry the 2-base deletion, but the mapper wrote
them as a 1-base insertion 16 bases before (`24M1I125M`, `55M1I94M`) and then mismatches, where
other reads of the same haplotype read `1I16M2D16M2I`. So the "SNP" is one haplotype aligned two
ways, not a second haplotype, and fix 2's allele is most likely wrong there. Before fix 2 these
reads counted as the deletion. Without a truth set this is a judgement, not a measurement.

## 4. The guards measured

Sites better / worse than with no ratio at all (`off`), HG002 tandem-repeat regions:

| mode | 5× | 10× | 30× | 50× | sum of (better − worse) |
|---|---|---|---|---|---|
| `on` (fix 2) | 1 / 2 | 6 / 3 | 7 / 9 | 8 / 7 | +1 |
| `pooled4` | 1 / 1 | 3 / 2 | 7 / 5 | 8 / 6 | +5 |
| **`pooled6`** | **0 / 0** | **2 / 0** | **7 / 5** | **7 / 6** | **+5** |
| `sample3` | 1 / 1 | 3 / 2 | 7 / 7 | 8 / 6 | +3 |

- **The floor of six removes every low-count loss**, at 30× too (four sites there had 2 or 3
  complete reads of a rare deletion). At 5× it gives up chr20:34,899,471, the only gain; at 10× it gives
  up four of six gains. Four keeps chr1:231,886,865's false allele at 5× (2 against 4).
- **No floor touches the high-count losses** (chr1:239,974,936, chr2:107,004,987,
  chr17:70,035,175 and others at 30×/50×; the stuttering benchmark's chr1:813,131).
- **Per sample is worse than pooled.** It loses more than the pooled floor at 30×, and on the
  tomato 3× cohort it undoes 87 of fix 2's 104 genotype changes, because few accessions alone
  reach three deletion reads: it discards exactly the cohort evidence fix 2 pools.
- **Tomato and the stuttering benchmark barely see the pooled floor**: on the 63 accessions it
  keeps 98 of fix 2's 104 genotype changes at 3× and 136 of 141 at 10×, including
  SL4.0ch06:14,511,632; on the 50 × 15× stutter cohort its output equals fix 2's.

**Across the range.** One sample at 3× to 5×: the deletion rarely has six complete reads, so
the spelling is re-read as before fix 2 — the SNP haplotype of chr20 is given up, which the
task allowed; a confident invented allele is not written. One sample at 30× and above, and any
cohort: the pooled count passes six and the ratio decides as in fix 2. A cohort of thousands
behaves like one deep sample: the floor no longer matters, and the high-count failure remains
— in a cohort it lands on every carrier with two or more cut-short reads.

## 5. Gate

`./scripts/code_quality_oracle.sh --identity` on `90b16d1a`: exit 1, two outputs move, as a
change of output should.

- `tomato63/from_alignments.vcf`: at SL4.0ch01:3,450,738 the third alternative allele, carried
  by one sample, changes from `TTCTTTTTTTTT` (a cut-short spelling) to `TTTTTTTTT`; at
  SL4.0ch01:13,894,879 QUAL moves from 168.5 to 197.7. No genotype index changes.
- `tomato1/from_alignments.vcf`: QUAL and GQ at SL4.0ch01:33,016,423 and SL4.0ch10:52,005,629
  (both up; genotypes unchanged).

HG002, tomato3x, tomato315 and tomato16 are byte-identical. The baseline was not re-recorded.

## 6. Recommendation

1. **Adopt the floor of six (`90b16d1a`)**, owner's decision since it changes output. It removes
   the confident invented alleles the review predicted at low depth (two at HG002 5×, four at
   30×), costs one gain at 5× and four at 10×, and leaves the tomato and stuttering cohorts all
   but untouched. Its sum over the four HG002 depths is +5 sites against +1 for fix 2 alone.
2. **Treat the high-count failure as its own problem.** The ratio assumes cut-short reads are
   "the few"; beside a long repeat they are a third to a half, and then neither the ratio nor a
   floor separates them from a real haplotype (§3.2's table). Two directions, neither measured:
   - **set the bar from the geometry**: the share of a deletion's carriers that can be cut short
     is about the length of sequence past the locus that the deletion's carriers match the
     reference over, divided by the read length (about 15/150 at chr10's `A15`, about 40/148 at
     chr1:239,974,936, about 66/150 at the stuttering benchmark's chr1:813,131); keep the
     spelling only when its reads clearly exceed that share of the two alleles' reads;
   - **decide per read**: a read that runs on past that stretch in agreement with the reference
     cannot be the deletion cut short. The merge does not keep where a read ends, so this is the
     larger change.
   Neither fixes tomato's SL4.0ch06:14,511,632, where both spellings are one haplotype aligned two
   ways.
3. **Do not use the per-sample floor.**

## 7. What this does not cover

- **Cohorts of more than 63 real samples**; the stuttering benchmark's 50 × 15× is the only
  simulated cohort, and its simulator plants few deletions beside runs (the ratio was asked at 18
  loci).
- **HG002 30× and 50× were run here, on the laptop**: 35 seconds a run over the tandem-repeat
  regions, so nothing was left for rick. The whole-genome `giab_genome` benchmark was not run; the
  guard's effect there is not measured.
- **Tomato has no truth set**: §3.4's verdict on SL4.0ch06:14,511,632 rests on reading one
  accession's alignments.
- The site scorer charges a site for every difference from the truth inside it, including ones
  fix 2 has nothing to do with; it is used only to compare modes on the same sites.
