# em-next2, first batch of the model corrections: the truncated calibration fit, and when calling gets a second class of site

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. On 2026-12-08 the owner had asked not to merge it until the extra heterozygous calls in tomato were explained ([`em_next2_checks_2026-12-09.md`](em_next2_checks_2026-12-09.md)). See [`todo.md`](../todo.md), topic 2.

*2026-12-07, branch `em-next2` (from `overdispersion` = `mate-overlap` + `lowdepth-gt` with the
convergence fix 50eb5e71 / 12d5873f). HG002 chromosome 20 at 3×, 10× and 30×, one sample; tomato1,
63 accessions at full depth over 80 regions (8 Mb). Scripts and runs under `tmp/` of the
`em-next2` and `overdispersion` worktrees.*

## Answer

**The read-quality multiplier is now fitted only on positions with few disagreeing reads, with a
likelihood that knows about the cut.** On a simulated library whose qualities are exact it returns
**0.9985 ± 0.0037**, with no second class. On HG002 it returns **0.609 at 30×, 0.610 at 10× and
0.673 at 3×**, against 0.665 measured from the truth (mismatches seen over errors claimed at every
truth-homozygous position). On tomato the 63 accessions' multipliers have a median of **1.08**
(half between 0.91 and 1.22).

**Calling without the error-prone class is better on HG002 and worse on tomato, so the class is
kept where it is a determined minority far noisier than ordinary reads, and dropped otherwise.**

| HG002 chr20, SNPs missed at candidate-main's false count | 30× (138 false) | 10× (820) | 3× (4,686) |
|---|---:|---:|---:|
| class as fitted today (this stack, before this batch) | 561 | 3,975 | 37,212 |
| no class, multiplier 0.665 (truth) | 542 | 3,908 | 37,210 |
| **no class, truncated multiplier (what em-next2 does on HG002)** | **547** | **3,937** | **37,210** |
| no class, truncated at a fifth of the depth (0.666) | 542 | | |

| HG002 chr20, indels missed at a matched false count | 30× (89 false) | 10× (545) | 3× (901) |
|---|---:|---:|---:|
| class as fitted today | 215 | 1,462 | 6,770 |
| no class, 0.665 | 141 | 1,467 | 6,765 |

| tomato1, 63 accessions, heterozygous calls by the sample's block state | in homozygous blocks | in heterozygous blocks | outside any block |
|---|---:|---:|---:|
| class as fitted today | 18,446 | 27,781 | 40,846 |
| no class, today's multipliers | 20,916 | 27,944 | 48,642 |
| no class, truncated multipliers | 20,608 | 27,912 | 47,761 |
| **class kept, truncated multipliers (what em-next2 does on tomato)** | **18,340** | **27,769** | **40,704** |

**Where to look:** in the tomato table, the homozygous-block column. Heterozygous calls there are
mostly false, because the owner's blocks say the plant is homozygous. Dropping the class adds
2,268 of them (18,340 to 20,608) and leaves the heterozygous-block column where it was. In the
HG002 tables every row without the class misses fewer variants than the row with it.

**So the earlier result no longer holds on HG002.** Before quality weighting, the run-base misread
model and the one-fragment rule for overlapping mates, adding the class recovered 144 SNPs at 30×.
On this stack the class as the fit now finds it costs 14 SNPs at 30× (561 against 547) and 38 at
10×. The reason is visible in the fitted numbers: on HG002 alone the fit puts **43 to 50 in 100
positions** in the class, at under three times the ordinary rate. That is the ordinary positions
cut in two, not a tail. On tomato the cohort's fit finds **3.3 in 100 positions at about six
times** the ordinary rate, which is a tail, and handing it to calling keeps those 2,268 false
heterozygotes out.

**The rule built** (`run/census_fit.rs`, `handed_noisy_share`; spec
`parameter_prepass_generic.md` §2.2): calling gets the fit's class only where the fit determined
it, it holds at most 1 in 10 positions, and its rate is at least twice the ordinary rate calling
charges (median over read groups). HG002 fails the second test at 10× and 30× and has no class at
3×; tomato passes all three.

**`--defaults` multiplier: one** (was two). It is the middle of the measured libraries rounded:
HG002 0.61 to 0.67, tomato median 1.08, the simulated library 1.00. The old two was chosen when the
multiplier divided by the geometric mean of the claimed errors; since 2026-12-06 it divides by the
arithmetic mean, about ten times larger, so two no longer meant what it was chosen to mean. Calling
under `--defaults` at one against two was not measured.

## 1. The truncated fit

**What it does.** For each read group, keep the positions of depth `n` where at most
`K(n) = max(1, ⌊n/10⌋)` reads disagree with the reference, and fit the multiplier `m` and three
genotype shares by maximising each kept position's likelihood divided by the chance it would have
been kept. A disagreeing read is charged `m` times its claimed error; a reference read `1 − m·ē`,
`ē` the read group's mean claimed error. Heterozygotes stay in the mixture: at three reads half of
them are kept, at thirty almost none, and the division accounts for both. Spec:
`doc/devel/ng/spec/parameter_prepass_generic.md` §2.2; code:
`src/parameter_estimation/joint/truncated_multiplier.rs`.

**Its result depends on the cut, because the excess is spread thinly.**

| HG002 chr20, fitted multiplier | cut a twentieth of the depth | **a tenth (built)** | a fifth |
|---|---:|---:|---:|
| 30× | 0.538 | **0.609** | 0.666 |
| 10× | 0.604 | **0.610** | 0.644 |
| 3× (cut is one read at every depth) | 0.669 | **0.673** | 0.676 |

Standard errors are 0.002 at 30×, 0.003 at 10×, 0.006 at 3×. A tenth is where 10× and 30× agree.
Section 3 shows why no cut finds a fixed number: the excess of errors over what the qualities claim
is not held by a few positions, it is spread over many in small amounts.

**Calling barely depends on the choice.** At 30×, 0.609 misses 547 and 0.666 misses 542 (both
without a class).

**Checks.** Seven unit tests in the module: exact qualities return 1 within 0.05; 1 in 100
positions wrong a third of the time do not move the multiplier; at three reads a position the fit
holds; heterozygotes at 1 in 20 positions at three reads are taken by their share, not by the
multiplier. The simulated library from `multiplier_verification_2026-12-06.md` §5 (3 Mb, about 27
reads a position, qualities exact) returns 0.9985 ± 0.0037 from 2.0 million kept positions, 982
cut.

## 2. Calling arms

All arms call the same psps (the `mate-overlap` walk) and change only the parameters file. The
"class as fitted today" arm is the fit of the `overdispersion` branch: the quality-weighted fit
with its convergence fix, before this batch. HG002 parameters: share 0.43 at 30× (noisy multiplier
1.43, ordinary 0.0003), 0.50 at 10×, no class at 3×. Tomato: share 0.033, noisy multiplier median
6.7, ordinary median 0.94.

The tomato arm "class kept, truncated multipliers" was first made by writing today's share and
each read group's noisy multiplier into the truncated fit's file. **The committed build was then run
end to end** (fit, then call): HG002 gives 547, 3,937 and 37,210 with no class at any depth, and
tomato hands on 3.3 in 100 positions at a median 5.9 times the truncated ordinary rate and gives
18,340 / 27,769 / 40,704, the same counts as the arm. The tomato fits started from the earlier
fit's numbers (`--start-from`), which changes where the fit starts and not what it maximises.

## 3. How much overdispersion remains, and what it is (second priority, measured)

This repeats the August measurement (`../ng/research/noise_model_overdispersion_2026-08-10.md`)
under the current read model. Positions: HG002 chromosome 20, GIAB-confident, at least 10 bases from
any truth variant, and among the fit's census positions (1.74 million). The reads were taken from
`samtools mpileup` with pvc's admission and its overlapping-mate rule. They agree with pvc's own
census at 1,737,606 of 1,737,652 positions; at 3 or more disagreeing reads, 404 of 405. Also the
HG002 300× panel (the August data, 553,062 positions).

**Positions with `k` disagreeing reads, observed over expected.** "Per-read model" charges each
read its own claimed error times one multiplier (0.667, which makes the expected total equal the
observed). "Flat" is one rate for every read, the August model.

| k | 10×: observed | per-read model | flat | 30×: observed | per-read model | flat |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 36,838 | 0.93 | 0.90 | 96,104 | 0.89 | 0.82 |
| 2 | 1,790 | 1.77 | 3.6 | 7,931 | 1.13 | 1.8 |
| 3 | 287 | 5.7 | 68 | 1,891 | 2.3 | 17 |
| 4 | 80 | 23 | 2,950 | 736 | 5.3 | 350 |
| 5 | 29 | 115 | 200,000 | 369 | 14 | 11,000 |
| 6+ | 9 | 490 | 10⁷ | 444 | 66 | 10⁶ |

**Charging each read its own quality removes most of the August excess and not all of it.** At 30×
the per-read model expects 998 positions with 3 or more disagreeing reads where 3,440 are seen;
the flat rate expects 111. A per-quality calibration (each quality bin at its own observed rate)
barely changes this: 64 expected at k = 3 at 10× against 50. So the residual is not a miscalibrated
quality scale. It is positions where the errors repeat.

**What those positions are.** At 30×, of the 3,440 positions with 3 or more disagreeing reads,
3,243 have disagreeing reads averaging below Phred 20, or at most one at Phred 20 or more; 181 are
in another copy (GIAB segmental duplication, low mappability, or depth 1.6 times the median, taken
first); 16 are high-quality errors (4 one-strand, 4 beside a run, 3 in a tandem repeat, 5 with no
feature). Only 288 of the 3,440 have a quarter or more of their reads disagreeing. Excess
measured against the per-read model, by context:

| 30×, k ≥ 3 | positions | observed | expected | 10×: observed | expected |
|---|---:|---:|---:|---:|---:|
| another copy | 80,632 | 181 | 54 | 57 | 9 |
| beside a homopolymer of 4+ | 95,829 | 450 | 81 | 49 | 4 |
| tandem repeat | 50,054 | 259 | 77 | 30 | 3 |
| low-quality site (more than 1 in 5 reads below Phred 20) | 17,546 | 1,964 | 602 | 257 | 36 |
| none of these | 1,494,168 | 586 | 184 | 12 | 1 |

**The excess is error-like, not duplication-like:** low disagreeing fractions, poor bases, and at
positions whose other reads are poor too. At 300× the per-read model fits: 13,980 positions with
k = 3 against 15,714 expected, 5,930 with 6 or more against 4,032.

**The per-position error factor, deconvolved.** Each position's error rate was modelled as the
read group's rate times a factor drawn from a free distribution on a grid (1/256 to 512), fitted by
expectation-maximisation. "Above 2×" is the share of positions whose factor exceeds two.

| | median factor | 90th percentile | above 2× | above 5× | above 10× |
|---|---:|---:|---:|---:|---:|
| 300× panel | 0.84 | 1.41 | 5.8 in 100 | 7 in 10,000 | 7 in 10,000 |
| 30× | 0.84 | 2.38 | 12.5 in 100 | 7 in 10,000 | 7 in 10,000 |
| 10× | 0.84 | 2.38 | 11.8 in 100 | 2 in 10,000 | 2 in 10,000 |
| 300×, low-quality sites | 1.19 | 2.38 | 27 in 100 | 4 in 100 | 4 in 100 |
| 300×, another copy | 0.71 | 1.68 | 5.9 in 100 | 2 in 1,000 | 2 in 1,000 |
| 300×, beside a run of 4+ | 1.00 | 1.68 | 4.5 in 100 | 4 in 1,000 | 3 in 1,000 |
| 300×, none of these | 0.84 | 1.41 | 3.9 in 100 | 1 in 10,000 | 1 in 10,000 |

At 300× the factor is measured almost directly (300 reads a position): the raw ratio of
disagreeing reads to expected exceeds 2 at 18 in 100 positions, 5 at 1.5 in 100 and 10 at 13 in
10,000, which is the deconvolved distribution plus counting noise. At 10× and 30× the grid's
shape is poorly determined: the free fit from three starts ends 47 to 105 log-likelihood units apart
after 4,000 passes.

**Model comparison** (log-likelihood of the same positions' reads, reference homozygous by the
truth; higher is better):

| model | parameters | 10× | 30× | 300× |
|---|---:|---:|---:|---:|
| one class | 0 | −195,143 | −586,601 | −1,839,118 |
| two classes (ordering enforced, best of 4 starts) | 2 | −194,675 | −583,662 | −1,820,929 |
| gamma-distributed factor (the beta-binomial's counterpart) | 1 | −194,722 | −583,295 | −1,817,882 |
| free grid, 1/256 to 512 | 68 | −194,567 | −582,476 | −1,813,251 |
| free grid, 0.25 to 64 (the owner's range) | 25 | −194,592 | −582,498 | −1,814,039 |

**The two-class fit is not identified.** Its four starts end at different answers: at 30×, (clean
1.0, noisy 16, share 0.5 in 100) at −584,733 and (clean 0.21, noisy 1.7, share 52 in 100) at
−583,662, the best. The best two-class answer splits the body, as pvc's fit does on HG002. A gamma
factor with shape 1.6 to 2.8 beats it at 30× and 300× with one parameter fewer.

**Conclusion of this section: (ii) and (iii) both, small.** The residual is a continuous spread of
per-position error rates, mostly at poor-quality bases, not a separate population. About 1 in 10
positions runs at two to three times the read group's rate and fewer than 1 in 1,000 above five
times; the duplication-like positions (another copy, a quarter or more reads disagreeing) are a
small part of the excess at 3+ reads (181 of 3,440 at 30×). That is why a two-class model on one
sample splits the ordinary positions rather than finding a tail, and why the truncated fit's answer
moves with the cut.

**Tomato (step 4 of the original question) was not repeated at the position level**: the pooled
63-sample pileup was not built for lack of time. The cohort's own fit is the evidence that tomato
differs: a class of 3.3 in 100 positions at about six times the rate, which a one-sample HG002 fit does
not show.

## 4. What changed in the code

- `src/parameter_estimation/joint/truncated_multiplier.rs` (new): the truncated fit, seven tests.
- `src/run/census_fit.rs`: `CohortFit::truncated_multipliers`; `parameters_from_the_fit` charges
  `m × ē` per read group and hands on the class only by `handed_noisy_share`; four tests of that
  rule.
- `src/calling/likelihood/mod.rs`, `src/calling/parameters_file/defaults.rs`:
  `DEFAULT_ERROR_PROBABILITY_MULTIPLIER` 2.0 → 1.0.
- `src/parameter_estimation/joint/census_file.rs`: a no-op `.min()` clippy flagged (bytes
  unchanged).
- Spec: `parameter_prepass_generic.md` §2.2 (new) and a note at §2.1.

**Nothing was removed from calling.** A branch that removes calling's class entirely,
`em-next2-noclass` (23 files, about 1,160 lines deleted, a parameters file holding the old keys
refused with a message), compiles and passes every test but the two fit digests. It is not merged,
because tomato needs the class.

## 5. Tests, digests, oracle

- **Tests:** `./scripts/dev.sh cargo test --lib --tests` passes in the Linux container: 5,527 unit
  tests and every integration test, `tests/module_architecture` among them.
- **Clippy:** clean but for the two pre-existing warnings in the vendored `noodles-cram`.
- **Cross-platform digests:** two moved, each a fit of a cohort with sequencing errors (its
  parameters file and the calls made with it), because the multipliers written now come from the
  truncated fit. Re-recorded; the new values are the same on arm64 macOS and in the arm64 Linux
  container. The other digests did not move.
- **Code-quality oracle** (`scripts/code_quality_oracle.sh --identity`): runs to completion, all
  23 steps, in 220 s. Every output differs from the recorded baseline, as it must: the baseline is
  `main`'s, and this branch also carries the `mate-overlap` walk (one observation per overlapping
  read pair), which changes every psp. No baseline was re-recorded; that belongs to the merge into
  `main`.

## 6. Files

- `em-next2` worktree `tmp/`: `fit.sh` (the truncated fit at a chosen cut), `fits.txt`, `runs/`.
- `overdispersion` worktree `tmp/od/`: `extract.py` (pileup with pvc's mate rule), `mask.py`,
  `odlib.py`, `analyze.py` (section 3), `calib.py` (per-quality calibration), `arm.sh` /
  `arm2.sh` (calling arms), `arms/`, `tarms/` (tomato arms), `runs/*/an.json` (section 3's numbers).
