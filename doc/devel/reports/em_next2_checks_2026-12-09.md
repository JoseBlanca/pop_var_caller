# Checks of `em-next2` and the base-quality measurements, 8–9 December 2026

Working notes as they stood on 9 December 2026, moved here unedited on 2 January 2027 from an
uncommitted copy of section 2 of `doc/devel/todo.md`. "Running", "awaiting owner" and "next" describe that
day, not today; the current state of each topic is in `doc/devel/todo.md`. Paths under `tmp/` are
scratch files that were never committed.

## em-next2: first batch of the read-error model correction

- **status:** waiting for owner — checks judged 2026-12-08 except tomato_100's speed; merge decision
  and the tomato extra heterozygous calls to discuss
- **branch:** `em-next2` (2cbdf156), on top of `overdispersion` = `mate-overlap` + `lowdepth-gt` (with
  the convergence fix) + `em-next` + `candidate-main`; laptop and rick worktrees `pop_var_caller-em-next2`
- **what it is:** the arithmetic-mean multiplier; the misread after a run; indel errors charged the
  multiplier; the low-base-quality test off; the fit weighing each read by its quality (the 3x
  knife-edge fix) and its convergence fix; overlapping mates counted once; the multiplier from the
  owner's truncated fit; calling uses the fit's error-prone class only where it is a determined
  minority at least twice as noisy (interim rule, see topic 3); `--defaults` multiplier 2.0 → 1.0
- **measured:** HG002 chr20, SNPs missed at candidate-main's false counts 547 / 3,937 / 37,210 at
  30x / 10x / 3x (candidate-main 547 / 4,527 / 37,919); tomato heterozygous calls in homozygous
  blocks 18,340 (candidate-main 14,837). Reports: `em_next2_build_2026-12-07.md`,
  `lowdepth_genotype_prior_2026-12-07.md`, `mate_overlap_2026-12-07.md`,
  `error_model_run_misread_2026-12-06.md`, `multiplier_verification_2026-12-06.md`
- **decision (owner, 2026-12-08):** do not merge yet; find the cause of the extra heterozygous calls
  first, fix on the branch, re-run the 30x checks, then merge.
- **next:** analyse the tomato extra heterozygous calls with the owner;
  read tomato_100's speed rows when `~/run_en2_tomato.log` ends
- **bug found by those runs (2026-12-07):** at the trio's 300x the parameter fit refused to write its
  file: a misread-after-run cell where no wrong read showed the run's base got a standard error of
  exactly 0. Fixed on `em-next2` 66b55eda (half-read correction where the plain variance is zero;
  calling unchanged). The trio and tandem-repeat group re-runs on that commit in rick worktree
  `pop_var_caller-em-next2-fix` (log `~/run_en2fix_trtrio.log`, inputs hard-linked from
  `pop_var_caller-em-next2`); the other six groups keep running on 2cbdf156.
- **decision needed:** accept the interim class rule for this batch, with topic 3 as its replacement
  (recommended: yes)
- **whole genome, measured on rick (2026-12-07):** at 10x, SNPs missed beyond DeepVariant at its
  33,035 false calls: 5,610 with `--defaults`, 7,400 with the fit (em-next 9,250 / 11,004;
  candidate-main 17,098 / 20,114). At 5x pvc misses fewer SNPs than DeepVariant at DeepVariant's
  128,969 false calls: 843,429 with `--defaults`, 846,196 with the fit, against 864,084. The 1,736
  indels em-next lost at 10x with defaults are back: 59,089 missed, candidate-main 59,504.
  Numbers in the main checkout's `tmp/longrep_cmp/genome_run/main10x.txt`.
- **trio and tandem-repeat re-run on 66b55eda (2026-12-07):** where 2cbdf156 also has rows, identical
  (1,972 values). Trio at 300x now runs: same as main but one more false SNP in HG004 with
  `--defaults`; Mendelian errors 1 in both. GIAB tandem-repeat regions, SNPs missed at main's false
  count: about even with `--defaults`; with the fit, 136 more at 5x and 226 more at 10x, even at 30x and
  300x. Unthresholded, em-next2 makes about twice main's false SNP calls with the fit (30x: 1,014
  against 522) and misses 293 fewer. The rerun's exit 2 comes only from input-stamp checks (inputs
  hard-linked from another worktree); every pvc step ran.
- **whole genome 30x, measured on rick (2026-12-08), vcfeval genotype match, HG002:**
  - `--defaults`: SNPs missed at main's 10,545 false calls 26,383 (main 26,748); at DeepVariant's
    8,253, 29,651 (main 29,665). Indels missed 7,472 (main 7,792), false 4,338 (4,317). Better.
  - with the fit: false SNPs 13,901 against main's 7,863, missed 25,324 against 30,342. At main's
    7,863 false calls em-next2 misses 31,903 SNPs, **1,561 more than main**; at DeepVariant's 8,253,
    30,727 against 30,342 (+385). Indels missed 7,254 (main 7,902), false 3,984 (3,865). Worse on SNPs.
  - Of the 6,408 positions where em-next2 makes a false SNP and main does not, main wrote no record at
    5,912. 5,843 of those are em-next2 heterozygous calls, 3,251 of them below QUAL 20.
  - Line `emnext2_30` in `tmp/longrep_cmp/genome_run/main10x.txt`.
- **depth series, measured on rick (2026-12-08), joined on source path** (`tmp/en2_judge/`):
  - HG002 chr20, SNPs missed at main's false count: `--defaults` better at every depth (5x 19,247
    against 19,293; 10x 3,743 / 3,863; 30x 418 / 432; full 354 / 366). With the fit better at 5x
    (19,228 / 19,593) and 10x (3,946 / 4,144), worse at 30x (536 / 516) and full depth (439 / 397).
    Indels equal or better everywhere.
  - GIAB panel, HG002/HG003/HG004, 5x to 300x: SNPs and indels missed equal or fewer at every
    depth (with the fit up to 20 fewer at 5x), false calls within 6 per depth summed over 3 samples.
  - Simulated inbreeding cohort, 50 samples: at 3x equal (false variant genotypes 249 against 233
    with `--defaults`, 226 / 216 with the fit; homozygotes called heterozygous within 9). False
    variant genotypes (an alt genotype where nothing was planted) rise at 5x-15x: `--defaults` 600 /
    411 at 5x, 618 / 228 at 10x, 69 / 25 at 15x; with the fit 368 / 320, 183 / 119, 14 / 8. Equal at
    30x.
- **simulated STRs, measured on rick (2026-12-08):** equal. Summed over the 16 conditions, right calls
  455,902 against 455,920 with `--defaults` and 461,390 / 461,374 with the fit; false calls +34 and
  +14 of about 470,000 genotypes.
- **tomato speed (2026-12-08, tomato_100 still running, due about 19:30):** calling within 5 in 100 of
  main at 1-50 samples (the arm calling 3 genome pieces at once and joining them: 0.85-1.06 of
  main's wall time). The parameter fit
  varies from 0.19 to 2.0 of main's time with no direction (2 samples 328 s against 1,742 s; 10
  samples 1,605 s against 786 s).
- **tomato extra heterozygous calls (2026-12-08):** call-by-call table of the 3,659 heterozygous calls
  em-next2 makes inside tomato1's homozygous blocks (full depth, 63 samples, no contamination fitted)
  where windowed-f's base build makes none: `tmp/en2_judge/extra_t63f.tsv` (script `extra_hets.py`).
  The earlier build wrote the same record in 2,897 of them (2,203 called homozygous alternative, 410
  homozygous reference), so the low-base-quality penalty, which only lowers QUAL, can account for at
  most the 640 whose record it did not write. 9 of 3,141 SNPs lengthen a G/C run. SRS3394709 has 982.
  With contamination fitted (`extra_t63f_contam.tsv`): 2,435 extra calls, same record before in
  1,689 (1,057 homozygous alternative), no record before in 634; SRS3394709 has 101. To analyse with
  the owner.
- **cause of the tomato homozygous-alternative → heterozygous calls (2026-12-08):** the error
  multiplier. 20 typical calls (1 reference read, 7-9 alternative, reference read at Phred 36, 12
  samples) re-run with `--explain-loci` in both builds (VCFs reproduced exactly;
  `tmp/en2_judge/explain/`): the genotype prior barely moves (median 2.73 → 2.62 natural-log units
  for 1/1 over 0/1); the read evidence moves 1.7 units toward 0/1 at every site and flips all 20.
  Fitted multipliers on tomato1: earlier build median 6.37 (2.05-11.73), em-next2 median 1.09
  (0.23-1.94); em-next2's noisy-site class (3.3 in 100 positions at about 7x) adds little here.
  Arithmetic checks to 0.05 units. Open: how often a confidently homozygous-alternative tomato
  sample shows a reference read, per read and by base quality, measured directly.
- **measured (2026-12-08), tomato1 alignments, samtools mpileup without BAQ, `tmp/en2_judge/rates/`
  (script `rates.py`):** (1) where no plant varies (120,001 positions, 63 samples), observed over
  stated disagreement: Q14 1.3x, Q21 1.1x, Q27 1.3x, Q32 1.9x, Q36 3.4x (57.8 million Q36 bases).
  (2) where both builds call 1/1 with GQ >= 30 and DP >= 15 inside a homozygous block (156,492
  sample-sites), reads showing the reference base: Q36 8.5 in 1,000, about flat from Q27 to Q36,
  29 times a third of the invariant Q36 rate; every sample 2.3 to 13 in 1,000 (median 5.1) at Q >= 27.
  (3) the mirror, alternative reads at confident 0/0 where the cohort carries the allele: Q36 1.6 in
  1,000, median sample 1.4. Both rates rise with the cohort frequency of the other allele (Q36 ref
  reads at hom-alt sites: 1.9 in 1,000 when the reference allele is at 0.25-0.5 in the cohort, 3.8
  at 0.5-0.75, 11.6 at >= 0.75; not a single straight line).
- **correction (2026-12-08), positions chosen from the reads, not from VCF records**
  (`rates/rules.tsv`, script `rules.py`, every 40th base, 63 samples): Q36 disagreements per 100,000
  reads: no rule 380; drop a sample's position when it has >= 2 disagreeing reads 36.9; drop a
  position when any sample has >= 2 reads of the same non-reference base 25.8 (stated 25.1). Observed
  over stated with the cohort rule: Q14 1.10, Q21 0.87, Q27 0.83, Q32 0.88, Q36 1.03; with the
  per-sample rule Q14 1.10, Q21 0.89, Q27 0.93, Q32 1.09, Q36 1.47. **The earlier 3.4x for Q36 came
  from positions that no VCF record marked but whose reads disagree in several samples.** So tomato
  qualities are about honest, recalibration would not remove the extra calls, and the foreign reads
  at variable sites (5-9 in 1,000) are the cause.
- **owner (2026-12-08):** the recalibration's only concern is a proper recalibration; if a proper
  recalibration creates more false heterozygotes, that is another module's problem. Recalibration
  must not depend on the contamination module (sequencing batches are often unknown).
- **cohort rule against cohort size (2026-12-08, `rates/cohort_size2.tsv`, script
  `cohort_size2.py`):** the 10 deepest samples (23 reads a position) counted, each position dropped
  when the sample itself or any of k-1 helper samples has >= 2 reads of one non-reference base.
  Q36 observed over stated: alone 1.38, 2 samples 1.37, 5 1.30, 10 1.25, 20 1.19, 54 1.11 (three
  random helper orders within 0.03). Q32 1.08 → 0.94, Q27 0.93 → 0.86, Q21 0.99 → 0.95, Q14 1.16 →
  1.13. Smooth, no threshold; few samples help little.
- **same at 3x (every sample thinned to 3 reads a position; `rates/cohort_size3x.tsv`):** the rule
  fails. Q36 alone 3.68, cohort of 54 2.10; Q32 2.11 → 1.47; Q27 1.43 → 1.18; Q14 1.34 → 1.30.
  **Companions' reads pooled** (drop when they show one non-reference base >= 2 times in all;
  `rates/cohort_pooled.tsv`): at 3x Q36 1.58 with 54, Q27 1.00; at full depth it overcorrects (Q36
  0.94, Q27 0.73 with 54, a third of the Q36 reads dropped), because errors cluster at positions:
  dropping where companions err also drops where the counted sample errs. (Later: not shown — the
  extra dropped positions could equally hold reads from other plants or duplicated copies.)
- **companions tested instead of counted (2026-12-08, `cohort_tested.py`, `cohort_tested_loose.py`):**
  drop when the companions show one non-reference base beyond a Poisson tail of their predicted
  misreads. Margin 4, tail 1 in 1,000: full depth Q36 1.21 with 54, 3x 2.21. No margin, tail 1 in
  100: full depth Q36 1.06, Q27 0.85; 3x Q36 1.72, Q27 1.09. With the plain rule (1.11 / 2.10) and
  pooling (0.94 / 1.58) the full-depth Q36 value runs 0.94-1.21 with the threshold and never settles;
  at 3x no rule gets below 1.58. Rules cannot remove a sample's own variants seen in one read at 3x.
- **model fitted per quality with genotype shares (2026-12-08, `tmp/en2_judge/qfit.py`, results
  `qfit/fit.tsv`):** truncated likelihood conditional on the plain rule; exact on simulation and
  unbiased at 3x with 1.5 million positions. On tomato, 10 samples pooled, alone: full depth Q36 1.38
  (same as counting, all qualities within 0.06); 3x Q36 2.92-3.01 (counting 3.66-3.79), with
  companions 2.0. At 3x the het share collapses (≤ 2 in 1,000, against 1-5 in 100 at full depth):
  hets cannot be told from misreads. Owner (2026-12-08): recalibration cannot be done correctly at
  3x, and a lone 3x sample cannot be called accurately anyway. Per sample at full depth Q36 runs
  0.93-2.56; two of ten samples are 1.3-2.6 at every quality. Proposed: drop the model; count per read
  group and quality after the plain rule; below a depth still to be measured (thinning series 5/10/15),
  keep the stated qualities.
- **depth series (2026-12-08, `tmp/en2_judge/depth_series.py`, `qfit/depth_series_summary.txt`):**
  counting after the plain rule, 10 samples pooled, alone, Q36 by depth 3/5/8/10/15/full(~23):
  3.72/2.65/2.14/1.92/1.64/1.38; with 53 companions 2.11/1.63/1.41/1.30/1.21/1.11; Q14 alone
  1.35 … 1.23/1.16. Within 0.1 of full depth at 15 reads for Q14, Q27 (0.11) and Q36 with companions;
  not reached for Q32 or Q36 alone. Still falling 15 → 23 in 9 of 10 samples, so full depth is not
  a fixed target. Q14's 3x excess (8 per 1,000 reads) is 13× Q36's (6 per 10,000): not foreign reads;
  likely clustered real misreads dropped by the rule at depth (inference). Proposed next: error rate
  from overlapping mates (same molecule, so no variant / contamination / paralog; depth-independent).
  Tomato: 1 pair in 100 overlaps, 1-4 bases in 1,000 double-read. Fallback if it fails: count with
  companions, recalibrate only ≥ 15 reads a position. Awaiting owner.
- **overlapping-mates test (2026-12-08, `tmp/en2_judge/mates.py`, `mates_summ.py`, results
  `mates/`):** owner sceptical (few samples have overlaps; overlaps sit at read ends). Fails all
  three criteria. 10 samples pooled, mates ÷ stated: Q36 5.01 (1,858 misreads), Q32 5.54, Q27 2.66,
  Q21 3.88, Q14 2.83; counting (own pileup, plain rule) 1.41/1.11/0.93/0.97/1.17. Counting on bases
  inside overlaps: Q14 1.84 (337 misreads) vs 1.17 elsewhere; Q36 1.45 from only 12. Mates exceed
  counting on the same bases (Q14 2.83 vs 1.84), so read ends do not explain it. Candidate causes:
  strand-specific systematic errors recurring at a position (dropped by the rule; then a site effect,
  topic 3) or alignment artefacts near indels. Proposed diagnostic: recurrence, indel distance,
  strand per mate disagreement. Fallback plan on hold until then. Awaiting owner.
  Owner (2026-12-08): mates dropped.
- **owner's idea: count the dropped positions (2026-12-08, `tmp/en2_judge/qfit2.py`, results
  `qfit/fit2_hethom.tsv`, `qfit/fit3_hethom_comp.tsv`):** the fit uses kept positions and the number
  of dropped ones (censored likelihood), classes clean / het / hom. Simulated: exact without
  contamination (≤ 0.05 at 20x); a class for a base in a few reads in 100 absorbs the Q36 misreads
  (Q36 → 0 at 3x); without it, 2/100 positions at 3/100 push Q36 to 2.3-2.8× truth. Tomato, 10
  samples pooled, Q36 at 3/5/10/15/full: alone, model 2.70/2.31/1.87/1.66/1.43 (counting
  3.71/2.64/1.91/1.64/1.38); with the 53 others thinned alike dropping positions, model
  1.93/1.60/1.34/1.24/1.16, counting 2.10/1.66/1.32/1.21/1.11. With the others at 15 reads every
  quality within 0.1 of full depth (model ≤ 0.08; counting 0.06-0.10, Q36 exactly 0.10); 10 fails.
  Per sample at 15 with the others, Q36: 8 of 10 within 0.06, two 0.19 and 0.21. Proposed: counting
  with the others, cut-off 15, stated qualities below; model not built. Awaiting owner.
  Owner (2026-12-08): counting, cut-off 15 reads a position (rule 1).
- **how many other samples (2026-12-08, `tmp/en2_judge/cohort_k.py`, `rates/cohort_k.tsv`):** 10
  deepest samples, cohorts of 1/2/5/10/20/54 drawn at random, reference = full-depth count with all
  others. Phred error at 15 reads, Q36: not recalibrating 0.90, alone 1.54, 5 → 1.16, 10 → 0.89,
  20 → 0.63. Q14-Q32 beat the stated value alone (Q32 1.07 vs 1.24, Q27 0.80 vs 1.59).
- **own group or any sample (2026-12-08, `cohort_group.py`, `rates/cohort_group.tsv`; groups from
  ~/analyses/tomato25 labels, checks only):** at 15 reads, Q36, slc_ecu own group 1/2/5/10 →
  1.57/1.46/1.13/0.79 against not recalibrating 0.88; other groups 1.73/1.61/1.36/1.07. SP own
  2.04/1.82/1.31 (5 exist) vs 2.26. Rule 2 proposed and accepted by the owner (2026-12-09): buckets
  stated better than 1 in 2,000 recalibrated only with ≥ 10 other members of the genetic group (from
  the clustering tool); worse buckets always.
- **SP's high Q36 (2026-12-09, `sp_checks.py`, `sp/`):** Q36 mismatches per 100,000 rise 1.25-1.9×
  within 5 bp of a sample's difference from the reference (same base or indel in ≥ 2 reads). SP has
  50-59 in 100 of its Q36 bases within 20 bp of one (cultivated 21-42); skipping those takes SP from
  41/43 to 32/36 (stated 25), cultivated move 1-5. Bases carried by another group appear 1-5 in
  10,000 reads above background, no more in SP than in slc_ecu 511-513; too small for the Q36 excess.
  Owner (2026-12-09): skip positions within 20 bp of a difference in the counting; re-measure the
  group-size rule with the skip (`cohort_group_skip.py`, running).
- **skip withdrawn; read filter instead (2026-12-09, `nm_check.py`, `rf_measure.py`, `rf_score.py`,
  `rates/rf2hq.tsv`):** SP's excess sits on reads with ≥ 5 other differences (95-161 per 100,000 vs
  17-26 on reads with ≤ 2); earlier counts used MAPQ 0 reads the caller drops. With the caller's
  reads and the filter (≤ 2 other differences, indels once, mismatches only at BQ ≥ 30), alone at 15
  reads beats the stated quality at every quality (Q36 0.25 vs 0.76); group members add 0.06-0.22.
  Owner (2026-12-09): rule 2 dropped, rule 1 at 15 kept; plan written:
  `doc/devel/ng/impl_plan/base_quality_recalibration.md` (draft, awaiting owner).

