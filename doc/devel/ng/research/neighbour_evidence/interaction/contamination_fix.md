# Excess heterozygosity read as contamination: the fix

Branch `contam-free-het`, commit d0a0267c (on the prototype cc0f0d6d). Measured 2026-12-02 on
the cohorts of [results.md](results.md) and on a new F2 with 12 chromosomes.

## 1. The problem

`estimate-parameters --sequencing-batches FILE` fits, for each library, the share of its reads
that come from another sample of its batch (the *contamination share*). It does so after each
sample's inbreeding coefficient F is fitted, and conditional on it: the sample's own genotypes are
drawn with its F, and the contaminant's at F = 0. A share is kept only if it explains the
library's reads clearly better than none: twice the gain in log-likelihood (the *likelihood
ratio*) must reach 10.83, which chance passes once in a thousand.

F is fitted as an excess of homozygotes and cannot go below 0. A sample more heterozygous than the
cohort's allele frequencies predict — an F2 plant, an F1 — therefore has extra heterozygotes that
its own genotypes cannot hold, and the only other explanation the fit offers is another sample's
reads. On a simulated F2 of 98 plants (4 contigs, one crossover each a meiosis), none
contaminated:

- at 2×, 18 plants were fitted at 11–48%, and wrong genotypes after refinement rose from 568
  (contamination off) to 830;
- at 15×, the 5 most heterozygous plants (true F −0.59 to −0.77) were fitted at the 0.5 bound, and
  wrong genotypes rose from 29 to 598.

At 15× it is worse than at 2× because, at a share of one half, a homozygous sample mixed with a
homozygote for the other allele gives exactly the reads of a heterozygote.

## 2. The fix: a second test with the sample's heterozygosity set free

The fit keeps its test as shipped and adds a second one. A share is reported only if:

1. **as before**, with the sample's genotypes drawn at its fitted F, the share beats no
   contamination by a likelihood ratio of 10.83; and
2. **new**, with the sample's homozygote excess left free between −1 and its fitted F — in the
   model with the share and in the model without it — the share still adds a likelihood ratio of
   2.71.

The share reported is the first test's, so every contaminated sample the shipped fit found and
the fix keeps comes back at the same value.

Why this separates the two explanations. A contaminant at a few percent puts its alleles on a few
percent of a sample's reads; a heterozygote puts them on half. Given the freedom to be more
heterozygous, an F2 plant's extra heterozygotes are explained by heterozygosity, and the share
then adds nothing (ratios between −2 and 0.6 on every F2 plant the shipped fit flagged). A sample
truly contaminated at 2–5% still has reads with a small minority allele that no genotype explains,
so the share keeps adding.

Why 2.71 and not 10.83 for the second test. The first test has already established that something
beyond the sample's F explains the reads; the second only asks whether a heterozygote excess
explains them as well. 2.71 is the ratio a share bounded at zero exceeds by chance once in twenty.
At two or three reads a position the two explanations barely part (§4), and a bar of 10.83 there
loses the contaminated samples the shipped fit finds.

What the fix costs: one more search over the sample's heterozygosity, done only for libraries that
pass the first test, so a clean cohort pays nothing.

## 3. Measured

### 3.1 How the numbers were obtained

Two builds of pvc were run over the cohorts on rick:

- a **diagnostic build** (the prototype with a print, branch `contam-het-diag` on rick, not for
  merging), which reports for every library the share and likelihood ratio with heterozygosity held
  at F, with it free, and for heterozygosity alone. One run of it gives the answer of every candidate
  rule (`rules.py` reads its output), since the contamination fit runs once after the rest of the
  fit has converged and feeds nothing back;
- the **fix** itself (commit d0a0267c), built on rick; its run over the cohorts (`armfit.sh`, call set
  `twotest`) did not take place, see below.

The prototype (cc0f0d6d, call set `hetfree`) is the single test of §4.

**The fix's own run over the cohorts was not made.** It was built on rick, but rick was needed for
other work before it started. Its contamination shares follow from the diagnostic runs and the
prototype's, because the fix can only remove a share the shipped fit reports, never add or move
one: where both tests pass it reports the shipped share, otherwise 0. The tables below mark these
values *derived*. Per-library tables: [results/contamfix_rules.txt](results/contamfix_rules.txt)
(the diagnostic runs), [results/contamfix_shares.txt](results/contamfix_shares.txt) (shipped fit and
prototype against the truth), [results/agg_snp_contamfix.tsv](results/agg_snp_contamfix.tsv)
(scores).

### 3.2 False contamination on the F2

Plants of the clean F2s fitted above 0.5%, and on those plants the ratio of the fix's second test:

| cohort | shipped fit | second-test ratio on those plants (needs 2.71) | fix |
|---|---|---|---|
| F2, 4 contigs, 2× | 18 of 98 plants at 11–48% | −2.0 to 0.6 | none |
| F2, 4 contigs, 15× | 5 plants at the 0.5 bound | 0 | none |
| F2, 12 chromosomes, 2× | 3 plants at 18–22% | −0.3 to 0.2 | none |
| F2, 12 chromosomes, 15× | none | — | none |

A ratio slightly below 0 means the diagnostic build's search stopped a little short of the model
without a share; the fix's own search starts from the first test's answer and cannot do so. The
prototype also flags none of these plants.

### 3.3 Detection of real contamination

Each contaminated cohort has 10 samples at 5% and 10 at 2%, with 80 clean samples beside them.

| cohort | shipped fit | prototype | fix |
|---|---|---|---|
| outbred 15× | 5%: 3.1–6.3%; 2%: 0.8–2.3% | 5%: 2.9–6.2%; 2%: 0.8–2.3% | as shipped (derived) |
| lines 15× | 5%: 2.9–5.8%; 2%: 0.7–2.6% | the same | as shipped (derived) |
| lines + hybrids 15× | 5%: 3.0–5.9%; 2%: 0.7–2.6% | the same | as shipped (derived) |
| outbred, lines at 2× | all 20 at 0 | all 20 at 0 | all 20 at 0 (derived) |

At 15× all 60 contaminated samples passed the prototype's test, a ratio of 10.83 with
heterozygosity free. The fix's second test asks the same question with a bar of 2.71, so all 60
pass it and keep the shipped share.

### 3.4 Clean cohorts

No clean sample is fitted above 0 by the shipped fit or by the prototype in any cohort. That covers
the clean outbred and lines cohorts at 15× and the 80 clean samples of each contaminated cohort at
2× and 15×. Since the fix only removes shares, it flags none either.

### 3.5 Wrong genotypes

Wrong SNP genotypes after refinement, over all 100 samples, at the truth's biallelic SNPs
(`score.py`):

| cohort | contamination off | shipped fit | prototype | fix |
|---|---:|---:|---:|---:|
| F2 2× | 568 | 830 | 609 | as prototype (derived) |
| F2 15× | 29 | 598 | 29 | as prototype (derived) |
| F2, 12 chromosomes, 2× | 1,359 | 1,374 | — | as contamination off (derived) |
| F2, 12 chromosomes, 15× | 27 | 27 | — | 27 (derived) |
| lines 15×, contaminated | 434 | 29 | 28 | as shipped (derived) |
| lines + hybrids 15×, contaminated | 437 | 28 | 27 | as shipped (derived) |
| outbred 15×, contaminated | 274 | 105 | 121 | as shipped (derived) |
| outbred 15×, clean | 67 | 67 | 70 | as shipped (derived) |
| lines 15×, clean | 4 | 4 | 4 | as shipped (derived) |

Two pairs in this table have the same contamination shares but different counts:

- F2 at 2×: 609 with the prototype against 568 with contamination off, with every share 0 in both;
- outbred 15× contaminated: 121 with the prototype against 105 with the shipped fit, with shares
  equal to within 0.002.

These are separate runs of the whole parameter fit, which do not converge to identical numbers
(the prototype's runs started from the shipped fit's numbers; the others from scratch). Differences
of this size, up to 41 genotypes, are therefore run-to-run spread, not an effect of
the contamination fit.

### 3.6 The unit tests

All 27 tests of `parameter_estimation::joint::contamination` pass, and the 502 of
`parameter_estimation`. The two low-depth spiked tests the prototype failed pass unchanged, with
the same shares as before (0.077 for the 5% plant at 2×, 0.014 for the 3% plant at 3×), since the
fix reports the first test's share.

One test is new: five plants of forty heterozygous at 80% or more of the segregating positions
(their frequencies predict about a third), at 2×, 3×, 15× and 30×, must come back clean. The
shipped fit put them at 0.25–0.32 at 2×, 0.32–0.35 at 3× and 0.39–0.40 at 15×; the fix at 0.
(With one such plant alone the fit refuses it as standing apart from the panel, a separate answer,
which is why the test has five.)

## 4. Tried and rejected

**The prototype: one test, with heterozygosity free.** A share was kept only if it beat the best
heterozygosity at share 0 by 10.83. It clears every F2 plant and keeps 15× detection, but it loses
contaminated samples at low depth. On the unit-test panels:

| sample | ratio, heterozygosity at F | ratio, heterozygosity free | ratio, heterozygosity alone |
|---|---:|---:|---:|
| 5% contaminated, 2×, 40 plants | 14.8 | 8.4 | 6.4 |
| 3% contaminated, 3×, four diverged groups | 17.5 | 3.5 | 27.7 |

At two or three reads a position, a stray read and a heterozygote's read look alike, so freeing
heterozygosity takes most of the contamination signal. In the second panel heterozygosity alone
explains the reads *better* than contamination (27.7 against 17.5): the sample's own frequencies
are read from its position among the panel, contaminant and all, and part of the contaminant's
alleles are already in them. Even clean samples there gain from free heterozygosity (ratios up to
11 at share 0), since a fitted frequency is never exact.

On the 100-sample simulated cohorts the prototype's loss did not show, because the shipped fit
already found nothing at 2× there: those cohorts have 4 Mb of genome and only 390–950 markers (the
unit-test panel at 2× has about 1,560 with reads), and at 2× no contaminated sample passed 10.83. A real genome has far more markers, and there the
shipped fit's low-depth detection is worth keeping.

**Heterozygosity must beat contamination (report the share only if the first test's ratio exceeds
that of heterozygosity alone).** Clears the F2, but loses the 3% diverged-panel sample (17.5 against
27.7).

**Letting the F fit itself go below 0.** Not needed: the fix gives the contamination fit the freedom
it needs without changing F, which the calling prior and refinement both read. A negative F would
also take the same low-depth contamination signal, for the same reason as the prototype, and its
effect on calling in every cohort would need its own measurement.

**Reporting "not identified"** when the two explanations cannot be told apart. The second test does
this in effect, but answers 0, which is what calling should use: a sample whose reads a
heterozygote excess explains is best called as uncontaminated.

## 5. A realistic F2

The simulated F2 has 4 contigs with one crossover each, so each plant inherits few independent
pieces and its heterozygosity varies widely. A 12-chromosome F2 (same simulator, `contigs=12`,
3.6 Mb, cohort `f2c12`) narrows the spread: the lowest true F is −0.43 (−0.77 with 4 contigs) and
the fifth lowest −0.31 (−0.67).

- At 2× the shipped fit flags 3 plants (true F −0.25 to −0.41) at 18–22%, and wrong genotypes after
  refinement rise from 1,359 to 1,374. All three have a ratio of at most 0.2 with heterozygosity
  free; the fix clears them.
- At 15× the shipped fit flags no plant; wrong genotypes are 27 with contamination on and off.

So with a realistic genome the defect is smaller: it remains at 2× and disappears at 15×. At 15× the
shipped fit pushed plants to the bound only below a true F of about −0.6, which 12 chromosomes did
not produce in 98 plants. A species with fewer chromosomes, or a larger F2 with more plants in
its tails, can still reach it.

## 6. Recommendation

**Merge the fix (`contam-free-het`, d0a0267c).** It removes every false contamination measured on
the F2s, at 2× and 15×, with 4 contigs and with 12 chromosomes. On every other cohort it reports
exactly the shipped shares, so it cannot make another case worse. All 27 contamination unit tests
pass, including the two low-depth spiked tests the prototype failed, with their old values.

What is left:

1. **The fix's own run** over the grid (`armfit.sh <cohort> twotest`, PVC set to the fix's build,
   already built on rick in `~/pop_var_caller-contam-fix`). It would confirm the derived columns. The
   one thing it can show that the derivation cannot is a contaminated sample whose second-test ratio
   sits between 2.71 and 10.83 at 15×; none of the 60 does, since all passed 10.83.
2. **The diagnostic runs on the contaminated cohorts** (`diag.sh`) were skipped for the same reason.
   They would give the margin by which real contamination at 15× clears the second test.
3. **The F2 fits that start from an earlier run's numbers converge very slowly at 15×**: 200 passes
   over three hours, against 17 minutes from scratch. This is outside contamination; `armfit.sh` now
   fits from scratch by default.
4. **`doc/user/methods.md`**: its paragraph "A sample much more heterozygous than the cohort
   predicts reads as contaminated" describes the shipped behaviour. With the fix merged it should
   change; the proposed text is in the report to the owner.
