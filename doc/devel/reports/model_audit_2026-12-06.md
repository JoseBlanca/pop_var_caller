# Which rules in calling were tuned on the overcharged read error, and what each does on the corrected model (2026-12-06)

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. See [`todo.md`](../todo.md), topic 2.

*Branch `model-audit` from `error-model` (`04f682ab`: candidate-main `eca1d428` plus step 1, the
arithmetic-mean base-quality multiplier, and step 2, the fit's second class of site in calling).
Approved by the owner on 2026-12-06. Nothing is merged or pushed.*

**The question.** From 2026-08-24 to 2026-12-06 the fitted base-quality multiplier — the factor
each read's reported error probability is multiplied by before calling charges it — divided by the
geometric mean of the reads' error instead of the arithmetic mean, and came out six to nine times
too large (HG002: 6.04 against a measured 0.665; `multiplier_verification_2026-12-06.md`). Rules
tuned on calls made with it may have been tuned to undo its effects. The owner's principle is that
a penalty applied after the model must not patch the model's errors. This report lists every such
rule (§1), switches each off in turn on the corrected model (§2), and says which should go, which
stay, and which need a new value (§3).

**The answer, in short** (HG002 chromosome 20, one sample, at about 30, 10 and 3 reads a position;
63 tomato accessions at full depth and at about 3x):

- **Should go: the low-base-quality test.** Step 2's noisy class now models the repeated errors it
  was built for. Off, the corrected model misses 22 fewer SNPs at 30x and 18 fewer at 10x at
  candidate-main's false-call counts; tomato gains 194 heterozygous calls inside homozygous blocks
  at full depth (1 in 100).
- **Should be reversed: indel errors charged without the multiplier.** The rule was made because the
  old multiplier of about six overcharged indels; at 0.5 it overcharges them instead. Scaled again:
  23 more true indels at 10x and 40 more at 3x, with fewer false ones.
- **Needs a new value: `--defaults`' multiplier**, 2.0 → 1.0 with a stated second class of site:
  fewer false SNPs at every depth, 58 fewer missed at 10x and 23 at 3x at those counts, 12 more at
  30x. The class's numbers are a choice, not yet tuned.
- **Keep: the strand test at weight 4, the allele-balance step and the allele-balance test** — each
  reads something the likelihood does not, and each costs true calls when removed at 10x. The step
  meets the test its spec set for it.
- **The 30x gap stays**: no combination reaches candidate-main's 547 missed SNPs at 138 false; the
  recommended set reaches 598 (the built arm 625). It sits in the model, not in the penalties.
- **Tomato's extra heterozygous calls inside homozygous blocks are not made by the penalties.** They
  are mostly a second haplotype in a minority of reads, called heterozygous at a genotype quality of
  about 6 because one inbreeding coefficient per sample cannot tell a homozygous block from a
  heterozygous one. Setting every sample's coefficient to 0.99 removes them all at full depth; the
  windowed estimator should answer most of the question.

## 1. The audit

### 1.1 Two facts that decide most rows

**A run under `--defaults` never used the geometric mean.** It multiplies each read's reported
error by a stated constant, `DEFAULT_ERROR_PROBABILITY_MULTIPLIER`: one until 2026-10-22, two since
(`bbc757c9`). The benchmark scripts call with `--defaults` unless told otherwise (since
2026-08-30), and `estimate-parameters` only exists since 2026-09-05. So most rules below were tuned
at one or two times the reported error, not at six. Against the corrected fit — about 0.5 on HG002,
about 1 on tomato — two is still two to four times too much, so "tuned under `--defaults`" means
"tuned on an error charged two to four times too high", not "tuned on the right error".

**The multiplier scales the whole charged error of a substitution, not only its base-quality part.**
A read's charged error is the multiplier times its minted error, and the minted error is the larger
of its base-quality error, its mapping error and, since fix 1, its chance of having been placed from
another copy (`fill_generic_emissions`, `src/calling/likelihood/generic.rs`). Rules that act through
mapping quality are therefore exposed too. Indel errors are the exception: they are charged the
minted error unscaled (row 11).

### 1.2 The table

"Multiplier when tuned" is what the calls the rule was tuned on were charged: *geometric* (fitted,
about 6), *defaults 2* or *defaults 1* (stated), or *none* (the rule does not read calls).
"Compensates" asks whether the rule's measured benefit could be explained by what steps 1 and 2 now
model: **reference reads overcharged** (step 1: an overcharged reference read made a variant read
look stronger relative to it, and a heterozygote weaker) and **errors repeated at one site** (step
2: reads that misread the same base at a noisy position, which the likelihood used to count as
independent evidence).

| # | rule | where | set when, on what | multiplier when tuned | compensates for something steps 1–2 now model? | independent reason |
|---|---|---|---|---|---|---|
| 1 | **Low-base-quality test (BQPEN)**: charges a site whose variant reads carry more base qualities below Phred 20 than its reference reads; weight 1, prior 30 reads at 2 in 100, the strand test's ramp | `low_base_quality_penalty`, `src/calling/quality/artifact_correction.rs`; `LOW_BASE_QUALITY_BELOW` = 20, `src/locus_generation/mod.rs`; spec `low_base_quality.md`, `calling_quality.md` §6.6 | `5fa16f66`, 2026-11-01; HG002 chr20 30x and 5x, GIAB tandem repeats, 62 tomato accessions at ~3x against GATK | defaults 2 | **Yes, largely.** It exists for "false SNPs the sequencer made by misreading the same base in many reads beside G and C runs, which the likelihood counts as independent evidence" — exactly the repeated error at one site that step 2's noisy class now models in the likelihood | Partly: it reads the variant reads' own base qualities, which the noisy class does not (the class is a per-read-group rate, blind to which reads at the site are poor) |
| 2 | **Strand and read-position test**: weight 4 on a beta-binomial tail, prior worth 10 reads | `strand_and_read_position_penalty`, `STRAND_PENALTY_WEIGHT`, `EXPECTED_SHARE_PRIOR_READS`; spec `calling_quality.md` §6.5, §6.7 | weight `32fe0152`, 2026-10-07: GIAB trio 100 regions each at 5–300x, 63 tomato accessions at ~3x; read-position half live 2026-11-01 | defaults 1 (inferred: the scripts' default then; neither spec nor commit names the arm); §6.7's tomato arm geometric | **Partly.** The weight was chosen so `quality − 4 × tail` does not grow with depth; that trade rests on the site quality's growth per variant read (~30 Phred at the time), which the multiplier sets. Its targets — reads from a paralogous copy, recurrent context errors — overlap step 2's noisy class | **Yes**: strand and position of the variant reads relative to the reference reads is information the likelihood does not use at all |
| 3 | **Strand ramp** (no power at ≤ 3 variant reads, full at ≥ 7), shared by rows 1 and 2 | `BIAS_RAMP_NO_POWER_BELOW`, `BIAS_RAMP_FULL_POWER_AT`; `calling_quality.md` §6.2 | production `959c5c41`, June 2026, GIAB HG002; ported `7949641a`, 2026-08-30 | production's own error model | No | Yes: a statistical-power argument about the test, independent of the error charged |
| 4 | **Allele-balance test**: two-sided binomial tail on a deficit of variant reads against the called genotypes' expectation; skipped at an expected share ≥ 0.9 | `allele_balance_penalty`, `ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE`; `calling_quality.md` §6.2 | production, ported 2026-08-30 | production's | No: it was ported, not tuned | **Yes**: reads in from a paralogous copy present a variant fraction below one half, which a per-read likelihood cannot see |
| 5 | **Allele-balance step**: no allele-balance charge where the cohort shows the variant in 2–3 fragments and every carrier is heterozygous | `allele_balance_step_applies`, `ALLELE_BALANCE_NO_POWER_AT_OR_BELOW` = 3, `ALLELE_BALANCE_STEP_FEWEST_FRAGMENTS` = 2; `calling_quality.md` §6.2 "Interim" box | `085ff4bc`/`9de89c54`, 2026-12-06; HG002 chr20 3/10/30x, tomato 1/63/315 samples (`ab_step_2026-12-06.md`) | geometric (motivated by the fitted run; also measured under defaults 2) | **Yes, by its own spec**: "The step compensates mostly for the inflated base-quality error multiplier, not for a fault in the test." The spec sets the test to re-run: keep it only if it gives more than 2 true calls per false one at 10x and costs nothing at 30x | A power argument (a split of 2–3 reads cannot be judged), which row 3 already makes for the strand test |
| 6 | **`--defaults` multiplier 2.0**, and `--defaults` having no second class of site | `DEFAULT_ERROR_PROBABILITY_MULTIPLIER`, `src/calling/likelihood/mod.rs`; `parameters_file.md` §8 | 1.0 from `2003a2a1` (2026-08-31); 2.0 from `bbc757c9`, 2026-10-22: GIAB chr22, trio summed, 5–300x | swept directly | **Its justification does**: it stopped at 2 rather than the fitted value because "the fitted values above are three to eight times larger" — geometric fits. The corrected fit is 0.37–0.50 on HG002 and a median 0.95–0.98 on tomato | It is a stated constant for runs with no fit; it needs a value, not a removal |
| 7 | **Site-quality prior on the cohort allele count**: the fitted spectrum seed `(α_ref, θ)` | `SpectrumSeed`, `src/calling/genotype_prior/mod.rs`; `calling_quality.md` §5.4, `calling_priors.md` §2.3, §4 | August 2026 (seed as prior); arrangement fix `2cf71346`, 2026-11-06 | none: θ is fitted by the pre-pass; the 11-06 change fixed a double count | No | Yes: a fitted prior, not a tuned constant |
| 8 | **QUAL output threshold 1** (`--min-site-quality`) | `DEFAULT_MIN_SITE_QUALITY`, `src/run/records.rs`; `site_quality_threshold.md` | `86409cbc`, 2026-10-06; GIAB trio 5–300x, 50 tomato accessions at ~3x | defaults 1 (inferred) | Its effect does: how many weak calls sit just above or below 1 depends on the charged error. The value itself is a "nearly zero" floor | Yes |
| 9 | **No-read fill GQ cutoff 9** (refinement; off by default) | `NO_READ_MIN_GENOTYPE_QUALITY`, `src/neighbour_evidence/refine.rs`; `neighbour_evidence_pass.md` §4.2 | `909ea135`, 2026-11-08; refine_sim cohorts of 100–400 samples on rick (`no_read_fill_gq_2026-11-08.md`) | geometric (refine_sim fits parameters) | Indirectly: the posteriors it thresholds were made with overcharged reads, which makes heterozygotes less confident | Yes (a fill confidence cutoff); its value needs a re-measure, not removal. Not measured here (refinement is off by default) |
| 10 | **Fix 1, misplacement term**: X = 0.03, π = 1e-4, quality floor 20 | `src/read/misplacement.rs` `DEFAULT_MODEL`, `MIN_COUNTED_QUALITY`; `dv_gap_misplace_v2_2026-12-05.md` | 2026-12-04/05; HG002 chr20 30/10/3x, tandem repeats, tomato 63 | defaults 2 (one fitted arm) | **Exposed**: the misplacement probability sits inside the minted error and is multiplied by the scale, so under the corrected fit (0.5) it is charged a quarter of what it was tuned at | Yes: reads placed from another copy are a real mechanism; its strength needs re-checking |
| 11 | **Indel errors charged unscaled** | `WrongReadCharge::OneIndelAway`, `src/calling/likelihood/generic.rs`; `read_likelihoods.md` §3.5 (amended 2026-10-21) | `f800df67`, 2026-10-21 (`ng_generic_indel_error_2026-10-21.md`) | geometric: the reason given was that the fitted multiplier of 6.2–6.4, measured on substitutions, overcharged indels | **Yes, and the direction is now reversed**: at a multiplier of 0.5 an indel error is charged twice what a substitution error is | The rates are fitted from substitutions only, so an indel error has no fitted scale — that reason stays |
| 12 | **Fix 2, partial rescore** at indels of 10 bases or more | `DEFAULT_MIN_INDEL_LEN`, `src/locus_generation/pileup/partial_rescore.rs` | `ee86904d`, 2026-12-05; HG002 chr20 10/30x, tomato | defaults 2 | No: a length switch on which reads are rescored | Yes |
| 13 | **Fix A, mapping-quality contrast**: spread floor 10, uniform over MAPQ 0–60 | `LOCUS_SPREAD_FLOOR`, `MAPQ_VALUES`, `src/calling/likelihood/mapping_contrast.rs` | `e13b4e8c`, 2026-12-05; HG002 chr20 30x and 5x, tomato (`fixA_badly_mapped_minority_2026-12-05.md`) | defaults 2 | Its term sits outside the scaled error; the defect it targets was sized under defaults 2 | Yes; "chosen, not fitted" |
| 14 | **Hidden-duplication filter**: allele dispersion ρ = 0.0015, fitted σ₀ | `src/paralog/model_params.rs`; `hidden_paralog_filter.md` §11 | `7259848b`, 2026-10-21 (1,096 GIAB heterozygotes at 300x) | none: scores coverage and read split, never read likelihoods | No | Yes |
| 15 | **Shared-difference rule's gate** 1e-3 (built, not adopted) | `DEFAULT_GATE`, `src/run/paralog_filter/shared_differences.rs`; `hidden_paralog_filter.md` §12 | `697cbc0d`/`eca1d428`, 2026-12-06; HG002 chr19–22 3/10/30x, both arms | mixed | Only through which neighbouring variants get called | Yes |
| 16 | **STR path** stutter and error terms, outlier weight 0.07 | `src/calling/likelihood/ssr*.rs`, `stutter_rates.rs` | outlier weight `a10d98ad`, 2026-10-18 | **not exposed**: the STR path charges a fitted per-stratum substitution rate, never the base-quality multiplier | No | Yes |
| 17 | `MAX_CHARGED_ERROR` = ½, `SHIFT_PRIOR_PHRED` = 60, read admission (MAPQ 20, mismatch BQ floor 10) | `generic.rs`, `src/read/shift_check.rs`, `src/bam/alignment_input.rs` | 2026-10-31; 2026-12-03 (defaults 2); April–May 2026 | — | No: a correctness bound, a cap applied before the multiplier, and pre-existing admission rules | Yes |

### 1.3 What the table says

Five rows are candidates for compensation, and are what §2 switches off: the low-base-quality test
(row 1), the strand test's weight (row 2), the allele-balance step and the allele-balance test
(rows 4–5), the `--defaults` multiplier (row 6), and the unscaled indel error (row 11). Row 10
(fix 1) is exposed through the scale but has a mechanism of its own; it is not switched off here
because its gain was measured in this week's work on the same data and no switch was asked for.
Rows 7, 12–17 do not depend on the size of the charged error, or depend on it only through which
calls exist. Row 9 is real but sits in refinement, which is off by default.

## 2. The ablation on the corrected model

### 2.1 How it was measured

Every arm is one `call-from-psps` run with the psps and the fitted parameters the `error-model`
branch made (steps 1 and 2), so only calling changes between arms. Each rule is switched off or
re-weighted by a measurement switch (commit `a255aa11`; none changes a default):

| switch | effect |
|---|---|
| `--low-base-quality-weight 0` (existing flag) | the low-base-quality test charges nothing |
| `PVC_STRAND_WEIGHT=w` | the strand and read-position test at weight `w` (built: 4) |
| `PVC_AB_STEP=off` | the allele-balance step exempts nothing |
| `PVC_AB=off` | the allele-balance test charges nothing (the step with it) |
| `PVC_SCALE_INDEL_ERRORS=on` | an indel error is charged the scaled error, as a substitution is |
| `PVC_DEFAULTS_MULTIPLIER=m` | a `--defaults` run charges `m` times the reported error (built: 2) |
| `PVC_DEFAULTS_NOISY_SHARE=w`, `PVC_DEFAULTS_NOISY_RATIO=r` | a `--defaults` run gets a second class of site at share `w`, charged `r` times the ordinary multiplier |

**Data.** HG002 chromosome 20 (one human sample, novoalign) at about 30, 10 and 3 reads a
position, scored by vcfeval against GIAB v4.2.1 inside its confident regions, genotype required to
match, `--call-satellites`. Tomato: 63 accessions over the output-check gate's 80 regions, at full
depth (about 10 reads a position) and thinned to about 3, which have no truth; heterozygous calls
are placed by the sample's state in the owner's introgression blocks (100 kb resolution, 54 of the
63 accessions listed). Laptop, 4 threads a run. The arm "built" reproduces the `error-model`
report's step-2 calls byte for byte at 30x.

**The main comparison is missed calls at candidate-main's false count**: on each arm's quality
curve, the missed calls at the largest quality threshold whose false calls do not exceed
candidate-main's total (138 false SNPs at 30x, 820 at 10x, 4,686 at 3x). It answers "with the same
number of false calls as today's caller, how many true ones does this arm miss?" — the `error-model`
report's measure. A negative Δ is better than candidate-main. The comparison was checked at four or
five other false-call budgets for the arms the recommendation rests on (§2.3); the ranking holds at
each, except where noted.

### 2.2 HG002, fitted parameters: SNPs

| arm | 30x missed / false | 30x missed at equal false (Δ) | 10x missed / false | 10x missed at equal false (Δ) | 3x missed / false | 3x missed at equal false (Δ) |
|---|---|---|---|---|---|---|
| candidate-main | 547 / 138 | 547 | 4,527 / 820 | 4,527 | 37,919 / 4,686 | 37,919 |
| **steps 1+2 as built** | 574 / 181 | 625 (+78) | 4,151 / 1,259 | 4,529 (+2) | 37,664 / 4,842 | 37,723 (−196) |
| low-base-quality test off | 517 / 218 | 603 (+56) | 4,135 / 1,314 | 4,511 (−16) | 37,662 / 4,853 | 37,723 (−196) |
| low-base-quality test at weight ½ | 539 / 184 | 603 (+56) | 4,144 / 1,273 | 4,527 (+0) | 37,663 / 4,844 | 37,722 (−197) |
| strand test off | 486 / 239 | 653 (+106) | 4,137 / 1,324 | 4,571 (+44) | 37,664 / 4,848 | 37,723 (−196) |
| strand test at weight 1 | 495 / 204 | 607 (+60) | 4,141 / 1,307 | 4,568 (+41) | 37,664 / 4,846 | 37,723 (−196) |
| strand test at weight 2 | 510 / 194 | 588 (+41) | 4,142 / 1,283 | 4,534 (+7) | 37,664 / 4,844 | 37,722 (−197) |
| strand test at weight 3 | 542 / 186 | 599 (+52) | 4,145 / 1,268 | 4,539 (+12) | — | — |
| allele-balance step off | 610 / 156 | 638 (+91) | 4,353 / 1,151 | 4,747 (+220) | 37,665 / 4,833 | 37,730 (−189) |
| allele-balance test off | 501 / 191 | 568 (+21) | 4,147 / 1,456 | 4,612 (+85) | 37,664 / 4,848 | 37,734 (−185) |
| low-BQ off, strand at 2 | 478 / 251 | 633 (+86) | 4,124 / 1,397 | 4,547 (+20) | 37,662 / 4,857 | 37,722 (−197) |
| low-BQ off, strand at 3 | 494 / 235 | 610 (+63) | 4,131 / 1,349 | 4,513 (−14) | 37,662 / 4,854 | 37,722 (−197) |
| low-BQ off, allele balance off | 465 / 234 | 584 (+37) | 4,132 / 1,510 | 4,602 (+75) | 37,662 / 4,859 | 37,733 (−186) |
| low-BQ off, strand at 2, allele balance off | 442 / 279 | 597 (+50) | 4,123 / 1,595 | 4,617 (+90) | 37,662 / 4,864 | 37,733 (−186) |
| indel errors scaled | 574 / 181 | 625 (+78) | 4,150 / 1,259 | 4,528 (+1) | 37,664 / 4,842 | 37,723 (−196) |

(The strand-weight-3 run at 3x was not scored in time; every strand arm at 3x lands within one
SNP of the built one.)

**Where to look.**

- **At 3x nothing but the allele-balance rules moves the SNPs by more than 2**, because the strand
  and low-base-quality tests are ramped in from 4 variant reads and reach full weight at 7: few
  variants at 3x have that many. Switching off the allele-balance test or its step costs 7 to 11
  SNPs.
- **Switching off the low-base-quality test helps at 10x and 30x**: 16 fewer missed than
  candidate-main at 10x where the built arm misses 2 more, and 22 fewer missed than the built arm
  at 30x. Checked at other false budgets: at 30x it misses 3 to 42 fewer than the built arm at
  every budget from 120 to 200 false SNPs; at 10x 14 to 18 fewer at 820, 1,000 and 1,259 false
  SNPs, and 1 more at 700.
- **Switching off the strand test hurts at both depths** (+28 against the built arm at 30x, +42 at
  10x), and so does weight 1. Weight 2 is better than 4 at 30x (37 fewer missed, and fewer at every
  budget) and 5 worse at 10x; weight 3 sits between.
- **The allele-balance step earns its place**: without it 13 more SNPs are missed at 30x and 218
  more at 10x. That meets the spec's own condition for keeping it (§3).
- **The allele-balance test splits by depth**: without it 57 fewer SNPs are missed at 30x, and 83
  more at 10x and 11 more at 3x.
- **Combinations do not add.** Low-BQ off with strand at 2 is worse at 30x (633) than either alone
  (603, 588); the quality curve's shape near 138 false SNPs decides, and two discounts removed
  together let more false SNPs past the same threshold.
- **No arm closes the 30x gap.** The best, the allele-balance test off, misses 568 at 138 false SNPs
  against candidate-main's 547, and it costs 85 at 10x.

### 2.3 HG002, fitted parameters: indels

| arm | 30x missed / false | 30x at equal false (Δ) | 10x missed / false | 10x at equal false (Δ) | 3x missed / false | 3x at equal false (Δ) |
|---|---|---|---|---|---|---|
| candidate-main | 150 / 87 | 150 | 1,488 / 549 | 1,488 | 6,811 / 925 | 6,811 |
| steps 1+2 as built | 150 / 89 | 152 (+2) | 1,480 / 546 | 1,480 (−8) | 6,806 / 924 | 6,806 (−5) |
| low-base-quality test off | 146 / 89 | 148 (−2) | 1,478 / 547 | 1,478 (−10) | 6,806 / 924 | 6,806 (−5) |
| **indel errors scaled** | 147 / 89 | 147 (−3) | **1,457 / 541** | **1,457 (−31)** | **6,766 / 909** | **6,766 (−45)** |

Every other arm moves indels by at most 6 missed and 7 false at any depth.

**Charging an indel error the scaled error, as a substitution is, finds 23 more true indels at 10x
and 40 more at 3x than the built arm, with 5 and 15 fewer false ones**, and changes no SNP by more
than one. The rule it reverses — indel errors unscaled, 2026-10-21 — was made because a scale of
6.2 to 6.4 multiplied an indel error to 30–95 in 10,000 where HG002's measured indel error rate
outside repeats is 0.4 in 10,000 (`ng_generic_indel_error_2026-10-21.md`). At the corrected scale of
0.5 the unscaled charge is the larger of the two, so the rule now overcharges indel errors twice
over against substitutions, which is the reverse of its intent.

### 2.4 HG002, `--defaults`

The reference here is candidate-main under `--defaults` (multiplier 2, no second class), which the
corrected build reproduces exactly (row "2.0"). The stated class used is a share of 2 in 100
positions at 15 times the ordinary multiplier — between the fitted HG002 class (1.2 to 3.7 in 100 at
23 to 32 times) and the fitted tomato one (2.0 to 3.3 in 100 at a median 7 to 9 times); it is a
choice, not a fit. Two columns per depth: this arm's missed at the reference's false count, and,
for an arm with fewer false calls than the reference, the reference's missed at **this arm's**
false count (in brackets) — the fair comparison when the arm is the stricter one.

| `--defaults` arm | 30x missed / false | 30x: arm vs reference at equal false | 10x missed / false | 10x: arm vs reference | 3x missed / false | 3x: arm vs reference |
|---|---|---|---|---|---|---|
| multiplier 2.0, no class (as built) | 454 / 194 | 454 vs 454 | 4,173 / 1,133 | 4,173 vs 4,173 | 37,689 / 4,754 | 37,689 vs 37,689 |
| 1.0, no class | 428 / 307 | 483 vs 454 | 4,038 / 1,752 | 4,231 vs 4,173 | 37,629 / 5,024 | 37,698 vs 37,689 |
| 0.5, no class | 421 / 469 | 515 vs 454 | 3,989 / 3,016 | 4,320 vs 4,173 | 37,605 / 5,469 | 37,719 vs 37,689 |
| 2.0 with the class | 756 / 123 | 756 vs (646) | 4,580 / 815 | 4,580 vs (4,520) | 37,855 / 4,552 | 37,855 vs (37,878) |
| **1.0 with the class** | **587 / 142** | **587 vs (575)** | **4,234 / 971** | **4,234 vs (4,292)** | **37,698 / 4,712** | **37,698 vs (37,721)** |
| 0.5 with the class | 476 / 190 | 476 vs (459) | 4,076 / 1,350 | 4,159 vs 4,173 | 37,630 / 4,932 | 37,683 vs 37,689 |
| 1.0 with the class, low-BQ off, strand at 2 | 495 / 193 | 495 vs (457) | 4,208 / 1,038 | 4,208 vs (4,224) | 37,694 / 4,723 | 37,694 vs (37,714) |

**Where to look:** the bold row. A multiplier of one with the stated class makes 52, 162 and 42
fewer false SNPs than the built `--defaults` at 30x, 10x and 3x; at those stricter points it misses
58 fewer SNPs than the built `--defaults` would at 10x and 23 fewer at 3x, and 12 more at 30x.
Lowering the multiplier without a class (rows 1.0 and 0.5) only trades false calls for true ones at
a worse rate at every depth. Indels move by at most 4 in any of these arms.

### 2.5 Tomato: heterozygous calls by block state

Every PASS record's heterozygous genotypes, placed by the sample's state in the owner's blocks
(not only at records both call sets share, as the `error-model` report's table counts them, so the
numbers differ slightly from its §4).

**63 accessions at about 3x:**

| arm | records | het in heterozygous blocks | het in mixed blocks | **het in homozygous blocks** | het outside any block |
|---|---|---|---|---|---|
| candidate-main | 162,201 | 18,311 | 5,257 | **7,564** | 20,097 |
| steps 1+2 as built | 165,215 | 19,529 | 5,798 | **10,102** | 24,192 |
| low-base-quality test off | 165,733 | 19,552 | 5,804 | 10,179 | 24,356 |
| strand test off | 167,233 | 19,597 | 5,826 | 10,743 | 25,322 |
| strand test at weight 2 | 166,092 | 19,563 | 5,815 | 10,420 | 24,707 |
| strand test at weight 3 | 165,643 | 19,548 | 5,809 | 10,267 | 24,424 |
| allele-balance step off | 165,212 | 19,529 | 5,798 | 10,098 | 24,192 |
| allele-balance test off | 165,228 | 19,531 | 5,799 | 10,103 | 24,199 |
| low-BQ off, strand at 2 | 166,729 | 19,583 | 5,826 | 10,508 | 24,949 |
| low-BQ off, allele balance off | 165,745 | 19,553 | 5,805 | 10,183 | 24,363 |
| indel errors scaled | 165,168 | 19,521 | 5,794 | 10,096 | 24,202 |
| every sample's F set to 0.99 | 164,059 | 16,304 | 4,517 | 7,318 | 18,942 |
| F 0.99, low-BQ off, strand at 2 | 165,340 | 16,320 | 4,524 | 7,557 | 19,312 |

**63 accessions at full depth:**

| arm | records | het in heterozygous blocks | het in mixed blocks | **het in homozygous blocks** | het outside any block |
|---|---|---|---|---|---|
| candidate-main | 180,100 | 27,370 | 8,697 | **14,837** | 38,073 |
| steps 1+2 as built | 182,652 | 27,815 | 9,031 | **19,050** | 43,637 |
| low-base-quality test off | 183,262 | 27,838 | 9,048 | 19,244 | 44,044 |
| strand test off | 186,057 | 27,916 | 9,114 | 20,946 | 46,803 |
| strand test at weight 2 | 184,101 | 27,867 | 9,071 | 19,887 | 45,027 |
| strand test at weight 3 | 183,364 | 27,841 | 9,053 | 19,437 | 44,311 |
| allele-balance step off | 182,644 | 27,813 | 9,029 | 19,049 | 43,634 |
| allele-balance test off | 182,710 | 27,820 | 9,033 | 19,102 | 43,667 |
| low-BQ off, strand at 2 | 184,774 | 27,891 | 9,091 | 20,136 | 45,576 |
| low-BQ off, allele balance off | 183,315 | 27,842 | 9,049 | 19,266 | 44,074 |
| indel errors scaled | 182,635 | 27,818 | 9,022 | 19,040 | 43,659 |
| every sample's F set to 0.99 | 181,661 | 26,892 | 8,372 | 14,834 | 36,628 |
| F 0.99, low-BQ off, strand at 2 | 183,507 | 26,932 | 8,409 | 15,553 | 37,643 |

**Where to look:** the homozygous-block column. **No penalty is behind the extra heterozygous
calls**: switching any of them off adds heterozygous calls inside homozygous blocks, or moves them
by 4 or fewer. The strand test does the most work there, and almost all of it outside heterozygous
blocks: at full depth it removes 1,896 heterozygous calls inside homozygous blocks and 101 inside
heterozygous ones. The allele-balance rules and the indel switch move fewer than 10 calls in any
column at 3x. Setting every sample's inbreeding coefficient to 0.99 (the fitted values are a median
of 0.98, from 0.97 to 0.99) is the only arm that brings the homozygous blocks back to
candidate-main's count (14,834 against 14,837 at full depth, 7,318 against 7,564 at 3x). At full
depth it is selective: it removes 4,216 heterozygous calls inside homozygous blocks (22 in 100) and
923 inside heterozygous ones (3 in 100). At 3x it is not: 2,784 inside homozygous blocks (28 in 100)
against 3,225 inside heterozygous ones (17 in 100), because at two or three reads the prior decides
most genotypes wherever they are.

### 2.6 Tomato: what the new heterozygous calls inside homozygous blocks are

At full depth steps 1 and 2 write 4,304 heterozygous genotypes inside homozygous blocks that
candidate-main did not (on 3,623 records): at 2,579 candidate-main called the sample homozygous
for a non-reference allele, at 653 homozygous reference, and 1,072 sit on records candidate-main did
not write. At 3x the same counts are 2,583 genotypes: 1,248, 660 and 675. `homhets.py` lists each
one with its site's evidence.

**From the calls (all 4,304 at full depth, against the 14,746 heterozygous calls in homozygous
blocks that candidate-main already made):**

| | new under steps 1+2 | already in candidate-main |
|---|---|---|
| reference reads in the sample, median (quartiles) | **1** (1–3) | 4 (2–8) |
| variant reads, median (quartiles) | 5 (2–8) | 6 (4–11) |
| genotype quality, median (quartiles) | **6** (4–10) | 52 (22–99) |
| most common (reference, variant) reads | 1 and 6 or more: 1,108 | 3+ and 6+: 5,851 |
| other samples called carrying the variant, median | 7 | 9 |
| distance to the nearest other record, median | 11 bases | 11 bases |
| low-base-quality penalty above zero | 2,572 of 4,304 | 8,637 of 14,746 |

So the typical new call is **a sample that carries the variant on 5 or more reads with one read
showing the reference, called heterozygous at a genotype quality of 6**. Under candidate-main the
one reference read was charged about six times its reported error, cheap to explain as a misread,
and the sample was called homozygous. Charged its real error, one Phred-36 read is a misread about
1 time in 13,000, and the model — given an inbreeding coefficient of 0.98 — prefers a
heterozygote, without confidence. The variant itself is usually shared (a median of 7 other samples
carry it) and sits in a dense stretch of differences (a median of 11 bases to the next record):
introgressed sequence, as the blocks say.

**From the reads (80 new and 80 old calls drawn at random among SNPs, full-depth alignments, only
reads pvc admits).** For each, the reference-allele reads were compared with the variant reads'
haplotype: the other differences from the reference, within 100 bases, that at least two variant
reads carry (`sitereads.py`, `sitereads_summ.py`).

| what the reference-allele reads are | new | old |
|---|---|---|
| **another haplotype**: they carry 30 in 100 or fewer of the variant reads' other differences | **32** | 39 |
| the variant reads' own haplotype, the reference base only here (70 in 100 or more shared) | 9 | 15 |
| in between | 9 | 11 |
| no other difference nearby to tell (an isolated SNP) | 25 | 13 |
| variant reads mostly below Phred 20 | 5 | 1 |
| no admitted reference read | 0 | 1 |

And the share of the site's reads that show the reference allele, at full depth:

| reference-read share | below 15 in 100 | 15–35 | 35–65 (a heterozygote's) | above 65 |
|---|---|---|---|---|
| new | **29** | 24 | 20 | 7 |
| old | 5 | 30 | 36 | 9 |
| new at 3x, read at full depth | 27 | 20 | 14 | 19 |

**What they look like.**

- **Repeated sequencing errors are the minority.** The pattern a repeated misread leaves — the
  reference base on reads that otherwise carry the variant haplotype, or variant reads of poor
  quality — is 14 of the 80 new calls (9 + 5). The base qualities at the site are a median of 36
  on both alleles.
- **The largest group is a second haplotype present in a minority of the reads.** At 32 of 80 the
  reference-allele reads are a different haplotype from the variant reads; half of those carry at
  most one other difference (reference-like sequence), the rest a third divergent one. Combined
  with the read shares — 29 of 80 new calls have fewer than 15 in 100 reference reads at full depth,
  where a heterozygote would show about half — most look like **reads from somewhere else**: a
  duplicated copy of the region, or DNA from another sample. Neither is a base error; both are
  outside what the read-error model describes.
- **About a quarter could be real heterozygosity.** 20 of 80 show a heterozygote's balance at full
  depth. A homozygous block is called at 100 kb, so a short heterozygous stretch inside one is
  possible; so is a duplication whose two copies differ.
- **Mapping quality does not separate them**: the variant and reference reads both have a median
  mapping quality of 60 at the sampled sites, and the cohort's mean variant-read mapping quality is
  a median 1 lower than the reference reads' at the new calls (0.7 at the old).

**So the remaining heterozygous calls inside homozygous blocks are mostly not repeated errors, and
the penalties are not the place to remove them.** The model gives them a genotype quality of about
6 because its only defence against a second haplotype in a minority of reads is the genotype prior,
whose inbreeding coefficient is one number per sample for the whole genome.

### 2.7 The recommended set together

The low-base-quality test off and indel errors scaled, with the strand test at 4 and both
allele-balance rules kept (§3), on the same psps and parameters:

| HG002 chr20 | 30x missed / false | 30x at equal false (Δ) | 10x missed / false | 10x at equal false (Δ) | 3x missed / false | 3x at equal false (Δ) |
|---|---|---|---|---|---|---|
| SNPs, candidate-main | 547 / 138 | 547 | 4,527 / 820 | 4,527 | 37,919 / 4,686 | 37,919 |
| SNPs, steps 1+2 as built | 574 / 181 | 625 (+78) | 4,151 / 1,259 | 4,529 (+2) | 37,664 / 4,842 | 37,723 (−196) |
| **SNPs, recommended set** | 517 / 217 | **598 (+51)** | 4,134 / 1,314 | **4,510 (−17)** | 37,662 / 4,853 | **37,723 (−196)** |
| indels, candidate-main | 150 / 87 | 150 | 1,488 / 549 | 1,488 | 6,811 / 925 | 6,811 |
| indels, steps 1+2 as built | 150 / 89 | 152 (+2) | 1,480 / 546 | 1,480 (−8) | 6,806 / 924 | 6,806 (−5) |
| **indels, recommended set** | 144 / 89 | **146 (−4)** | 1,455 / 542 | **1,455 (−33)** | 6,765 / 909 | **6,765 (−46)** |

Under `--defaults`, a multiplier of one with the stated class, the low-base-quality test off and
indels scaled (at a multiplier of one, scaling an indel changes nothing) makes 157, 994 and 4,719
false SNPs at 30x, 10x and 3x, against 194, 1,133 and 4,754 for the built `--defaults`; at those
false counts it misses 535, 4,216 and 37,694 SNPs where the built `--defaults` misses 506, 4,253
and 37,721 (+29, −37, −27). Indels move by at most 3.

Tomato, heterozygous calls inside homozygous blocks: 19,234 at full depth and 10,173 at 3x (built:
19,050 and 10,102; candidate-main 14,837 and 7,564); inside heterozygous blocks 27,840 and 19,544.
With every sample's F at 0.99 as well: 14,921 and 7,358 inside homozygous blocks, 26,909 and 16,302
inside heterozygous ones.

## 3. Recommendation

**The penalties are not what costs the corrected model at 30x, and they are not what adds the
heterozygous calls in tomato's homozygous blocks.** Of the six rules switched off, one has become
harmful and should go, one compensated for the old multiplier in the opposite direction and should
be reversed, one stated constant needs a new value, and three keep an independent reason and their
values.

### 3.1 Should go

**1. The low-base-quality test (BQPEN), weight 1 → 0 (off by default).** It was built for errors
the sequencer repeats at one base in many reads, which the likelihood counted as independent
evidence; step 2's noisy class now models exactly that in the likelihood, from a fitted rate. With
both in place the same sites are discounted twice, as the `error-model` report found at its 30x
losses. Switched off on HG002 it misses 22 fewer SNPs than the built arm at 30x and 18 fewer at
10x at candidate-main's false counts (fewer at every budget checked, but one at 10x), and nothing
changes at 3x; indels move by 2. The cost is in tomato: 194 more heterozygous calls inside
homozygous blocks at full depth (1 in 100 more) and 77 at 3x, and 23 and 23 more inside
heterozygous blocks. Its independent reason — it reads which reads at the site are poor, where the
noisy class is a rate per read group — is real, but on these data it does not pay. **The flag
`--low-base-quality-weight` should stay**, so a run that wants it can still ask.

### 3.2 Should be reversed

**2. Indel errors charged unscaled (`read_likelihoods.md` §3.5, amended 2026-10-21) → charge them
the scaled error again.** The rule existed because a multiplier of about six overcharged indel
errors; at the corrected 0.5 the unscaled charge is twice the scaled one, the reverse of its intent.
Scaled, the corrected build finds 23 more true indels at 10x and 40 more at 3x than the built arm
with 5 and 15 fewer false, and 3 more at 30x; no SNP moves by more than one, and in tomato no count
of heterozygous calls moves by more than 22. **What does not go away** is the reason underneath: the
multiplier is fitted from substitutions only and says nothing measured about indel errors. Scaling
indels again is the better of the two choices on these data, not a measurement of indel error; a
fitted indel rate is the real answer, and is not part of this work.

### 3.3 Needs a new value

**3. `--defaults`: multiplier 2.0 and no second class → 1.0 with a stated second class** (2 in 100
positions at 15 times the ordinary multiplier). The value 2 was justified against fitted multipliers
of 3 to 8, which were the geometric mean's; the corrected fits are 0.37 to 0.50 on HG002 and a
median 0.95 to 0.98 on tomato. With the class, a multiplier of one makes fewer false SNPs at every
depth (142 against 194 at 30x, 971 against 1,133 at 10x, 4,712 against 4,754 at 3x) and, at those
stricter points, misses 58 fewer SNPs at 10x and 23 fewer at 3x than the built `--defaults` would,
and 12 more at 30x (§2.4). Lowering the multiplier without a class is worse at every depth. Of the
three numbers, the multiplier of one is the arithmetic fits' round middle; **the class's share and
ratio are a choice between the HG002 and tomato fits and have not been tuned** — that is the
measurement to make before adopting it. On tomato `--defaults` cannot be judged this way: a
defaults run declares every sample's inbreeding coefficient zero, so it writes 280,000
heterozygous calls inside homozygous blocks in every arm.

### 3.4 Keep, with an independent reason

**4. The strand and read-position test, weight 4.** It reads the strand and the position in the
read of the variant reads against the reference reads at the same site, which nothing in the
likelihood uses. Switched off it costs 28 SNPs at 30x and 42 at 10x against the built arm, and in
tomato it is the rule doing the most work against stray heterozygous calls: at full depth it removes
1,896 inside homozygous blocks and 101 inside heterozygous ones. **Re-tuned with both halves live,
4 is still the right weight**: 2 gains 37 SNPs at 30x but costs 5 at 10x and adds 837 heterozygous
calls inside tomato's homozygous blocks at full depth (318 at 3x); 3 sits between; 1 is worse than
4 at both HG002 depths. The ramp (no power at 3 or fewer variant reads, full at 7) is a statement
about the test's power and stays.

**5. The allele-balance step, as built.** The spec labelled it interim and set its own test: keep it
only if, on the corrected model, it gives more than 2 true calls for each false one at 10x and costs
nothing at 30x, at equal false calls on HG002 chromosome 20. It does: at candidate-main's false
counts it misses 218 fewer SNPs at 10x and 13 fewer at 30x than the same build without it, and 7
fewer at 3x. Counted on every written call instead, it gives 202 fewer missed SNPs for 108 more
false at 10x, 1.9 to 1 — just under the spec's 2 to 1; the spec asks for the comparison at equal
false calls, and there it passes clearly. On the corrected model its reason is the strand ramp's — a split of two or three
fragments cannot be judged — not the multiplier. **The "Interim" box in `calling_quality.md` §6.2
can be replaced by these numbers.**

**6. The allele-balance test.** It sees reads mapped in from another copy, which present fewer
variant reads than a heterozygote should; a per-read likelihood cannot. Switched off it misses 83
more SNPs at 10x and 11 more at 3x, and 57 fewer at 30x. Kept, because the 10x loss is the larger,
**but the 30x figure says the test charges true heterozygotes too much at depth**: it subtracts the
Phred of a p-value, which a true heterozygote pays about 2 Phred of on average (nothing when it
shows at least half variant reads) and 10 or more about one time in twenty. A likelihood ratio
between "a heterozygote at one half" and "an artefact at a lower fraction" would charge a true
heterozygote little; that is a design change, not a re-tuning, and is not built here.

### 3.5 Not measured here, and why

- **Fix 1, the misplacement term**, sits inside the scaled error, so under the corrected fit it is
  charged about a quarter of what it was tuned at under `--defaults` (2.0 against 0.5). It has a
  mechanism of its own and was measured this week on the same data; re-measuring its strength on the
  corrected model is the next check, not a removal.
- **The no-read fill cutoff (GQ 9)** was set on fitted refine_sim runs, so on overcharged reads;
  refinement is off by default. Re-measure it when refinement is next run.
- **The QUAL output threshold, the site-quality prior, fix 2, fix A, the hidden-duplication filter
  and the STR path** do not depend on the size of the charged error (§1.2).

### 3.6 The 30x gap

**No combination closes it.** The recommended set misses 598 SNPs at candidate-main's 138 false
ones, against candidate-main's 547 and the built arm's 625. The best single arm, the allele-balance
test off, reaches 568 and costs 85 at 10x. The gap is in the model, not in the penalties: step 1
alone misses 769 there (`error_model_steps_1_2_2026-12-06.md` §3.2), because the false SNPs that
candidate-main's overcharged reads held below its threshold get a confident quality once each read
is charged its real error; step 2 recovers 144 of the 222, and the recommended set 27 more. What
remains is a question about the noisy class — how strong it is (1.2 in 100 positions at 32 times on
HG002 at 30x), and that it is mixed per sample where the fit's class is per position — and belongs
with step 2, not with the penalties.

At 10x and 3x the recommended set is at or better than candidate-main on SNPs (−17, −196) and
better on indels (−33, −46). At 30x it is 51 SNPs worse and 4 indels better.

### 3.7 Tomato's heterozygous calls inside homozygous blocks

**The penalties do not cause them and should not be used to remove them** (§2.5). They come from
step 1: a single reference read beside five or more variant reads, charged its real error, is no
longer cheap enough to call a misread, and the sample is called heterozygous at a genotype quality
of about 6 (§2.6). Reading the sites, most are not repeated errors (14 of 80 sampled) but a second
haplotype in a minority of the reads (32 of 80 by haplotype, 29 of 80 with fewer than 15 in 100
reference reads at full depth), and about a quarter could be real heterozygosity.

**The windowed inbreeding estimator (branch `windowed-f`) should answer most of it.** The model's
defence against a minority second haplotype in an inbred plant is the genotype prior, and its
inbreeding coefficient is one number per sample: a median 0.98, which leaves a heterozygote 2 in 100
of its outbred prior everywhere, inside homozygous blocks too. Raising every sample to 0.99 brings
the homozygous blocks back to candidate-main's count exactly at full depth (14,834 against 14,837)
while costing 3 in 100 of the heterozygous calls inside heterozygous blocks; a windowed estimate
should do better on both sides, since it can sit near its ceiling inside a homozygous block and
lower inside a heterozygous one. Two limits to expect:

- **The fitted coefficient is capped at 0.99** (`FITTED_INBREEDING_CAP`), which is the value this
  test used. A windowed estimate at the cap reproduces this arm inside homozygous blocks, no more.
- **At 3x a single number cannot be selective**: F at 0.99 everywhere removes 28 in 100 of the
  heterozygous calls inside homozygous blocks but 17 in 100 inside heterozygous ones, because at two
  or three reads the prior decides most genotypes. Whether a windowed estimate is sharp enough at 3x
  to separate the two is the question for that branch.

What a better prior cannot reach is the minority second haplotype itself — reads from a duplicated
copy or from another sample. The contamination fit (off by default) and the hidden-duplication
filter are the parts of the caller built for those; whether either catches these sites has not been
measured.

## 4. Reproduce

Scripts in `scripts/model_audit/` (copies of the ones run from the worktree's `tmp/`, with that
directory's paths): `arm.sh` (one calling arm on the `error-model` branch's psps and parameters,
switches as environment variables), `batch1.sh` to `batch3.sh` (the three rounds of arms),
`score.sh` (vcfeval), `table_hg.py` and `summ_hg.sh` (missed at candidate-main's false count),
`tomhet.py` and `summ_tom.sh` (heterozygous calls by block state), `homhets.py` and
`analysis_summ.py` (each heterozygous call inside a homozygous block, with its evidence),
`sitereads.py`, `sitereads_summ.py` and `minorfrac.py` (read-level evidence at sampled sites). The
binaries: `pvc_audit` and `pvc_audit2` built from this branch (the second adds the indel switch,
commit `a255aa11`), `pvc_base` the `error-model` branch's build of candidate-main `eca1d428`.
