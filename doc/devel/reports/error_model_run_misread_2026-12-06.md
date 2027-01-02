# The misread of the base after a run, on the SNP/indel path (2026-12-06)

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. The same misread is handled in `main` another way, by the run-length class of the base-quality recalibration ([`context_errors_2026-12-11.md`](implementations/context_errors_2026-12-11.md)). See [`todo.md`](../todo.md), topic 2.

*Branch `error-model`, on top of `33982dff` (the step-3 report). Owner-approved line of work
(correct the read-error model, no post-hoc patches); nothing is merged or pushed. Measured on the
laptop, 4 threads a run. HG002 chromosome 20 is one human sample (novoalign, HiSeq 2500) at about
30, 10 and 3 reads a position, scored by vcfeval against GIAB v4.2.1 inside its confident regions,
genotype required to match. Tomato is 63 accessions over the output-check gate's 80 regions, at full
depth (about 10 reads a position) and thinned to about 3, with no truth: each heterozygous call is
placed by the sample's state in the owner's introgression blocks. "Missed at equal false" is the
step-3 report's measure: SNPs missed at the largest QUAL cut whose false SNPs do not exceed
candidate-main's (`eca1d428`) — 138 at 30x, 820 at 10x, 4,686 at 3x; candidate-main's own misses
are 547, 4,527 and 37,919.*

## 1. Answer

**The SNP/indel path now charges a poor read more for showing the base of the run it was just
sequenced through, from a table each read group fits for itself.** It closes most of the 30x gap
and gains at every depth.

| HG002 chr20, fitted | 30x | 10x | 3x |
|---|---|---|---|
| SNPs missed at equal false, before (`33982dff`) | 598 | 4,510 | 37,723 |
| **SNPs missed at equal false, with the term** | **551** | **4,365** | **37,666** |
| candidate-main | 547 | 4,527 | 37,919 |
| SNPs missed / false, all calls, before → with | 517 / 217 → 515 / 163 | 4,134 / 1,314 → 4,127 / 1,046 | 37,662 / 4,853 → 37,666 / 4,663 |
| indels missed at equal false, before → with | 146 → 143 | 1,455 → 1,455 | 6,765 → 6,765 |

- **30x is 551, four short of the goal of 547**; 10x and 3x are better than both the build before and
  candidate-main. The QUAL cut that holds 30x to 138 false SNPs falls from 11.6 to 5.6.
- **Of the 80 false SNPs between QUAL 1 and 11.6 that forced the old cut**, 45 are now below QUAL 1
  or not written, 22 sit between 1 and 5.6, and 13 at 5.6 or more.
- **Under `--defaults`** (30x): 665 → 527 missed at equal false; 445 / 234 → 446 / 178 missed /
  false over all calls.
- **Tomato**: 63 accessions at full depth, refitted: heterozygous calls inside the owner's homozygous blocks 18,046 → 18,025, inside heterozygous blocks 27,774 → 27,769. The ~3x cohort was still running at hand-back (not measured on the fitted build; with HG002's built-in factors it gave 9,233 → 9,180 and 19,317 → 19,259).
- **Cost**: calling retires 2.4 to 4.7 in 100 more instructions on HG002 and peaks 5 to 19 MB
  higher; writing the psps, 1 to 3 in 100 more.
- **It is not the STR path's table** (§5). That table starts at runs of 8 bases and is an excess
  over a flat rate, blind to base quality; on this path, which scores each pool of reads at its own
  quality, it would charge again what the quality already says, and two of the 45 removed false SNPs
  lie after a run of 8 or more.

## 2. What the reads show

Every read at 8 million positions GIAB calls invariant on chromosome 20 at 30x (mapping quality 20
or more, at least 10 bases from any truth variant), walked in the read's sequencing direction
(`scripts/error_model_run_misread/run_context_pileup_fine.py`). For each base, the run of one base
the read met right before it; for the wrong bases, whether they show that run's base or one of the
other two. **The factor is how many times the run's base is as likely as either other wrong base**,
`2 · run's base / other wrong`; one means the run makes no difference.

| run before the base, in bases | Phred 0–9 | 10–14 | 15–19 | 20–24 | 25–29 | 30–34 | 35–39 | 40+ |
|---|---|---|---|---|---|---|---|---|
| 1 (just the base before) | 1.9 | 1.3 | 1.4 | 1.3 | 1.0 | 0.9 | 0.9 | 1.1 |
| 2 | 3.0 | 1.8 | 2.9 | 3.4 | 1.0 | 0.8 | 1.0 | 1.1 |
| 3 | 3.7 | 2.8 | 4.8 | 7.5 | 1.5 | 1.0 | 1.0 | 1.3 |
| 4 | 3.8 | 4.8 | 7.9 | 11.3 | 2.8 | 1.1 | 1.1 | 1.7 |
| 5 | 4.2 | 8.5 | 11.0 | 18.2 | 1.9 | 2.1 | 1.3 | 1.5 |
| 8 or more | 10.2 | 29.6 | 21.3 | 19.2 | 6.0 | 1.5 | 0.6 | 0.7 |

**Where to look:** down a column the factor grows with the run's length; along a row it is large
below Phred 25 and about one from Phred 30 on (the cells after runs of 5 or more at Phred 30 or
better rest on 1 to 57 wrong reads each). **The other two wrong bases keep the share their quality
predicts**: below Phred 40, their observed rate over a third of the reported error is 0.24 to 0.43
after runs of 3 to 5 bases, as it is with no run before the base (0.25 to 0.43). So the run's base adds to a poor read's error; it does
not move error from elsewhere.

**The strand that crossed the run is the one affected.** Reads reaching the same base from the other
side, before the run, show the run's base no more often than either other wrong base: the same
ratio, computed for them, is 0.4 to 1.0 below Phred 30 after runs of 3 and 4 bases.

**Why the sites cluster.** A pool of reads at one site misreading the same way is what the second
class of site (the noisy class, `read_likelihoods.md` §3.3) and this term explain between them: the
noisy class says the site is error-prone, this term says which base the errors become.

## 3. What was built

**The term** (`read_likelihoods.md` §3.5, amended 2026-12-06). For a read showing allele `o`, scored
against a copy of allele `b` one substitution away: the run the read met before the substituted base
is read off `b` with the reference beside the locus, in the read's direction. If `o` shows the run's
base there, at an ordinary position the copy's charge is `factor · ε / 3` instead of `ε / 3`, capped
at `1 − ε`; at a noisy position the noisy charge is split `factor : 1 : 1` among the three wrong
bases, `ε_noisy · factor / (factor + 2)`. The factor is the read group's, for the run's length class
(1, 2, 3, 4, 5, 6–7, 8 or more) and the observation's base-quality class (Phred below 10, 10–19,
20–24, 25–29, by the geometric mean of its reads' reported error; 30 or better is never charged). An
observation the factor applies to is scored per direction, forward reads and reverse reads apart;
every other observation is scored as before, to the bit.

**Why it adds at an ordinary position and splits at a noisy one.** At an ordinary position, the
measurement of §2 says the run's base comes on top of the ordinary error. The noisy class's rate was
fitted from every mismatch at noisy positions, these included, so adding to it would count them
twice. **The factor has to reach the noisy class all the same**: applied at ordinary positions alone
(an arm of the prototype), it raised the heterozygote's likelihood at the low-quality false SNPs
while the reference homozygote stayed explained by the noisy class, and some of those calls' QUAL
went up (chr20:32,536,970 from 5.5 to 6.6). Missed at equal false at 30x, with the built-in table:

| prototype arm (built-in table, HG002 fitted parameters) | 30x | 10x | 3x |
|---|---|---|---|
| before | 598 | 4,510 | 37,723 |
| runs of 3 or more, ordinary positions only | 596 | 4,489 | 37,700 |
| runs of 1 or more, ordinary positions only | 586 | 4,417 | 37,696 |
| runs of 3 or more, both classes | 558 | 4,419 | 37,692 |
| **runs of 1 or more, both classes** (built) | **549** | **4,353** | **37,666** |

So the rule takes runs from one base, which the data favour at every depth, and lets each read
group's fit decide what a run of one or two is worth.

**The misplacement term** (fix A) is a share of reads placed here from elsewhere, outside the
genotype's own term; the factor is inside it, on the reads that were placed right. They do not
overlap.

**The fit.** The census counts, per read group, at every generic position it walks and per read
direction: reads in poor pools that had just crossed a run of each length class, those showing the
run's base, and those showing either other wrong base (census format 7). A position where a pool at
Phred 30 or better shows a non-reference base is left out — the guard against true variants, which
leaves the misread alone because good pools show none. `estimate-parameters` turns each cell into a
factor with its binomial standard error, charges one where the factor is not two standard errors
above one, and gives a cell with fewer than 50 wrong reads the built-in factor, marked `defaulted`.
The factors go to the parameters file's `[run_base_misread]` (format 12); **a file of format 11 or
older is refused by a calling run**, naming `format_version` and saying to run `estimate-parameters`
again.

**HG002 chromosome 20 at 30x fits** (these are the built-in factors; pools, not single bases, so the
classes sit differently from §2's table):

| run before the base | Phred 0–9 | 10–19 | 20–24 | 25–29 |
|---|---|---|---|---|
| 1 | 2.05 | 1.49 | 1.11 | 1 |
| 2 | 3.36 | 3.98 | 1.31 | 1 |
| 3 | 3.81 | 6.19 | 1.65 | 1 |
| 4 | 4.14 | 9.81 | 2.21 | 1 |
| 5 | 4.67 | 11.84 | 2.18 | 1 |
| 6–7 | 5.58 | 27.74 | 5.50 | 1.34 |
| 8 or more | 11.90 | 64.89 | 13.39 | 5.99 |

Every cell rests on at least 623 wrong reads at 30x, 270 at 10x and 75 at 3x, so no HG002 cell falls
back to the default. Five cells at Phred 25–29 are charged one: their factors are within two
standard errors of it. Tomato's fitted factors are much smaller than HG002's: the median over 63 accessions at Phred 10–19 is 1.23 after a run of 2, 1.44 after 3 and 2.25 after 8 or more (HG002: 3.98, 6.19, 64.89); runs of one base are charged one; 15 to 25 of each read group's 28 cells are fitted, the rest defaulted.

**Range.** The factors are per read group, pooled over the genome, so one sample and a thousand are
the same in kind; the scoring is per observation. At three reads a site, two or three poor reads
continuing a run are what the factor makes cheap to dismiss; a true heterozygote with good variant
reads is untouched at any depth, because its variant pool is at Phred 30 or better. **What it can
cost**: a true variant whose every variant read is poor, whose variant base continues a run, on
the strand that crossed it — which the 3x figure bounds: 4 more true SNPs missed over all calls.

## 4. Measured

### 4.1 HG002

| HG002 chr20 | 30x | 10x | 3x |
|---|---|---|---|
| SNPs missed at equal false, before → fitted | 598 → **551** | 4,510 → **4,365** | 37,723 → **37,666** |
| QUAL cut at candidate-main's false count, before → fitted | 11.6 → 5.6 | — | — |
| indels missed at equal false | 146 → 143 | 1,455 → 1,455 | 6,765 → 6,765 |
| `--defaults`, SNPs missed at equal false | 665 → 527 | not run | not run |
| `--defaults`, indels missed at equal false | 177 → 172 | not run | not run |

### 4.2 Tomato

| 63 accessions, heterozygous calls | in homozygous blocks | in heterozygous blocks | records |
|---|---|---|---|
| full depth, before → fitted | 18,046 → 18,025 | 27,774 → 27,769 | 182,606 → 182,584 |
| ~3x, before → fitted | not finished at hand-back | — | — |
| ~3x, before → HG002 built-in factors (prototype `pvc_rb3`) | 9,233 → 9,180 | 19,317 → 19,259 | 165,144 → 165,046 |

### 4.3 Cost

Instructions retired and peak resident memory of `call-from-psps`, before (`33982dff`'s build,
`pvc_final`) and with the term (`pvc_rb5`), same machine, 4 threads:

| | instructions, billions | peak memory, MB |
|---|---|---|
| HG002 30x | 339 → 347 (+2.4 in 100) | 194 → 213 |
| HG002 10x | 269 → 281 (+4.7 in 100) | 193 → 205 |
| HG002 3x | 213 → 222 (+4.2 in 100) | 206 → 211 |
| tomato 63, full depth | 3,143 → 3,155 (+0.4 in 100) | 442 → 473 |

`generate-psps` (the census count): HG002 30x 3,182 → 3,207 billion instructions (+0.8 in 100),
10x +1.9, 3x +3.1 in 100.

## 5. Why not the STR path's table

- **It starts at runs of 8.** Of the 80 low-quality false SNPs at 30x, two follow a run of 8 or
  more; most follow runs of 2 to 6, often with a run of the same base on each side
  (`GGGG T GGGG`).
- **It is an excess over a flat rate**, blind to base quality: the STR path scores a tract against
  one fitted rate, and the table adds what reads through a run misread beyond it. The SNP/indel path
  scores each pool at its own reported quality, which already marks most of these bases as poor
  (§2: the effect is below Phred 25); adding the excess would charge that twice, and at Phred 30 or
  better, where the excess still applies in the STR table, there is nothing to charge.
- **What is shared** is the rule's shape: the run is read off the carried allele, with the reference
  beside the locus, in the read's direction, and an observation is scored once per direction. The
  table on this path is a factor on the share of a pool's own error that goes to the run's base.

## 6. Code and spec

- `src/misread_context.rs`: `RunBaseFactors` (the table and its built-in values), `run_before_base`
  (the rule for calling), `runs_before_along` (the same rule along the reference, for the count),
  `quality_class`, `run_length_class`.
- `src/calling/likelihood/generic.rs`: `RunBaseContext` and `fill_run_base_contexts` (once per locus,
  per allele pair and direction); `WrongReadChargeTable::with_run_base_contexts`; the direction split
  and the two charges in `assemble_genotype_log_likelihood_row`. `ReadGroupCalibration::run_base` and
  `run_base_factors` (`likelihood/mod.rs`); the per-observation factors in `GenericRowScratch`.
- `src/run/records.rs`: the 8 reference bases either side of every generic locus, which the rule
  reads.
- `src/parameter_estimation/misread_after_runs.rs`: `RunBaseCounts` in each read group's misread
  counts, the count with its guard, `fit_run_base`. Census format 6 → 7 (`census_file.rs`).
- `src/run/census_fit.rs`, `src/calling/run_parameters.rs`: the fit reaches each read group's
  calibration (`RunParameters::with_run_base`).
- `src/calling/parameters_file/`: `[run_base_misread]`, format 11 → 12, validation, refusal of older
  files for calling, the writer, the golden files.
- Tests: the term against a hand-computed row; the strand that crossed the run; no change, to the
  bit, away from a run of the read's base and for good pools; the split at a noisy position; the
  contexts; the rule and its walk along a sequence agreeing; the count, its guard, the fit; the census
  and parameters-file round trips; a format-11 file refused for calling. Cross-platform checksums
  re-recorded (the same on Linux and macOS).
- Spec: `read_likelihoods.md` §3.5, amended 2026-12-06 (built); cross-references in
  `str_context_error.md` §5, `str_context_error_fit.md` §3.6 and `parameters_file.md` §3.6.

## 7. What is left

- **30x is four SNPs short.** Several of the 13 false SNPs that remain at QUAL 5.6 or more are not
  this misread at all: their variant reads are good (chr20:25,333,076, three `A` reads at Phred 36
  to 41 among 17; chr20:45,237,232, two `C` reads at Phred 31 and 33 among 11), so no model of poor
  bases reaches them.
- **The bases further after a long run** (the STR table's 2nd to 20th bases) are not charged here.
- **The noisy class was fitted without this term.** Some of its share is positions this term now
  explains; refitting the class with the term in the fit's model would make the two consistent. Not
  done.

## 8. Reproduce

`scripts/error_model_run_misread/`: `run_context_pileup.py` and `run_context_pileup_fine.py` with
`analyse.py` (§2), `chain.sh` (one case: psps, fit, calls, score) and `all.sh` (every case).
Scoring and the missed-at-equal-false measure are `scripts/error_model_step3/score.sh` and
`roc_at.py`; tomato block counts `tomhet.py`. Builds in the worktree's `tmp/bin/`: `pvc_final`
(before), `pvc_rb2` and `pvc_rb3` (the prototype arms, with a measurement switch for the shortest
run, since removed), `pvc_rb5` (the commit).
