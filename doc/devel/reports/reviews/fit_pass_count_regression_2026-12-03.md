# Why the SNP/indel fit now takes three times as many passes on the natural_F0 cohort (2026-12-03)

**What this is.** On rick, `pvc estimate-parameters` for the refine_sim `natural_F0` cohort (400
simulated samples, 100 each at 30×, 10×, 5× and 2×, a 4 Mb genome) used to finish its last stage —
the SNP/indel fit on every position, from the best of its three starts — in 20 to 22 passes over
the data (commits 8f635ece to 909ea135, 5 to 8 November). At 6e3ef365 (3 December) the same stage
is at pass 81 after 8 h 20 min and still not finished. This report finds the change responsible,
explains the mechanism, and recommends a fix.

**Answer.**

- **The cause is fix A's flank window (merge 67562442, 2 December), through the data, not through
  the fit's code.** Fix A widens every STR locus over 6 flank bases on each side; those bases leave
  the generic ground, so the positions the SNP/indel fit learns from (its *census*) lose them —
  about 1 position in 90 (§2). The fit's code changes since 909ea135 play no part: today's build
  with the window set to 0 reads the old build's evidence to the read, and converges in the old
  build's 16 passes to the old build's values (§3). On `main` the culprit is merge 67562442; on its
  branch, `ffb1f8b4` first widened the ground (at 15 bases) and `536381df` set it to 6.
- **The positions removed were the ones that anchored the fit's "mismapped" class.** The fit
  allows a small minority of positions where reads from two stretches of genome pile up together
  and disagree with the reference more often, with one share for the class and one error rate a
  library. At the first pass, the positions beside repeats were put in that class about 28 times as
  often as the rest; with them gone the class shrinks by a third, and each library's error rate in
  it rests on a handful of reads. The fit then throws those rates against their lower bound and
  climbs them back slowly: 34 of 100 libraries end at the bound, against 5 before, and the
  finishing passes gain 0.2 to 0.6 log-likelihood units each for twenty passes, where the old fit's
  gains halved every pass (§4).
- **On a 100-sample reproduction started from the same point, the old build converges in 16
  passes and today's in 37** (35 min against 62 min at 3 threads). On rick's 400 samples it is 22
  passes against more than 81 (§3).
- **The numbers calling reads move little; the mismapped rates move a lot** (§5). Ordinary-position
  error rates move by a median 0.13 of a standard error (largest 0.59), the allele-frequency shapes
  and invariant share by under 0.09, the homozygote excesses by at most 0.44. The mismapped rates
  move by a median 2 standard errors and the class's share from 2.0 to 1.4 positions in 10,000.
  These are differences in the answer, from different data — not a fit stopping short.
- **Recommended fix: one mismapped-position error rate for the cohort instead of one a library**
  (§6). Nothing outside the fit reads that rate; calling uses the ordinary-position rate. Cost:
  about one to two days, most of it moving the rate from the per-sample blocks of the information
  matrix to the cohort's parameters, plus re-recorded digests and a re-measure on rick. No
  prototype was built.

## 1. What was measured

Every fit below reads the same simulated reads. The measurements were made on the laptop, at 2 or
3 threads a run while other jobs shared the machine, so **pass counts are the measure, not wall
time**.

**The reproduction**: 100 of the 400 samples, the first 25 of each depth group (sim000–024 at 30×,
sim100–124 at 10×, sim200–224 at 5×, sim300–324 at 2×). Each fit is **started from the same
point**, the 400-sample answer of 909ea135 (`--start-from`), so it runs only the stage that
regressed — the fit on every position — and every build starts that stage from identical numbers.
From a cold start the 100-sample subset spends its first hour in the three starts on every 7th
position, where the old and new data have unrelated difficulties of their own (one start of the
old data ground through 125 passes of Newton steps a few thousandths long), and that noise hid the
stage of interest.

**psps per build.** A psp written by one build is refused by another: the census records a digest
of the positions it kept, and fix A changes which positions are kept. So every build was given psps
written by itself from the 100 BAMs (909ea135 and 6e3ef365: the psps the benchmark wrote on rick).

Scripts and logs: `tmp/fit_slowdown/` in the main checkout (not committed): `build_at.sh`,
`gen.sh`, `run_warm.sh`, `trace_summary.py`, `compare_fits.py`, and `runs/<label>/` with each
fit's log and per-pass trace (`PVC_JOINT_FIT_TRACE`).

## 2. What fix A changed in the census

Fix A (`536381df`, within merge 67562442) widens each STR segment and bundle by up to
`STR_WINDOW_FLANK_BP` = 6 bases on each side (`region_typing::widen_str_ground`). The widened bases
are typed as STR ground, so the generic walk no longer writes them, and the SNP/indel census, drawn
from the generic walk, no longer holds them. For sim000, the psp's loci fall from 3,869,556
(c45e3dc2, the commit before the merge) to 3,827,649 (67562442): 41,907 fewer, 1.1%.

The first commit that widened the ground was `ffb1f8b4` (WIP, 15 bases) on the `cq-fix-a-window`
branch; `536381df` set the window to 6. On `main` the change arrived as one merge, 67562442.

## 3. Which commit: the builds side by side

Each row is one build fitting the 100 samples from psps it wrote itself, started from the same
point. *Log-likelihood after pass 1* is the first pass's, from identical starting numbers, so equal
values mean equal data.

| Build | What it is | Non-reference reads in the evidence | Log-likelihood after pass 1 | Passes to converge |
|---|---|---|---|---|
| 909ea135 | 8 November, last good benchmark | 4,050,680 | −34,475,132.149 | 16 |
| c45e3dc2 | `main` just before fix A | 4,050,993 | −34,477,513.984 | 16 |
| 67562442 | the merge of fix A | 4,047,843 | −34,454,854.847 | not run to the end: its trace is 6e3ef365's, bit for bit, over the 7 passes run |
| 6e3ef365 | today's `main` | 4,047,843 | −34,454,854.847 | 37 |
| 6e3ef365, window 0 | today's `main` with `STR_WINDOW_FLANK_BP` set to 0, psps rewritten | 4,050,680 | −34,475,132.149 | 16 |

Three things to read off it:

- **The step from 16 passes to 37 happens at the merge of fix A.** c45e3dc2, one commit
  before, converges in 16, as 909ea135 does; 67562442 runs the same fit as today's build, to the
  bit, over the 7 passes compared.
- **The window alone accounts for it.** Today's build with the window set to 0 writes psps whose
  evidence is the old build's to the read (4,050,680 non-reference reads both), starts from the
  old log-likelihood to the third decimal, and converges in 16 passes, to values within 0.0002
  standard errors of the old build's on every parameter (largest difference: 0.00012 standard
  errors, a mismapped-position error rate).
- **The fit's own changes since 8 November do not matter here.** Between 909ea135 and 6e3ef365 the
  fit gained the homozygote-excess fix (B2), the halved Beta-shape step and the stricter SQUAREM
  jump; with the old data they reproduce the old fit to within 0.0002 standard errors and the same
  16 passes. c45e3dc2's data differ slightly from both (313 more non-reference reads, probably from the
  STR-edge rules added after 8 November that fix A removed again; not checked), and that fit also converges in 16.

On the full 400-sample cohort on rick the same stage took 20 to 22 passes up to 909ea135 and is at
pass 81 at 6e3ef365, still gaining 0.3 log-likelihood units a pass. The wall time grew by more
than the pass count because the new run uses 8 threads where the old used 30: a pass costs 4 min
25 s against 1 min 48 s.

## 4. The mechanism

**What the mismapped class is.** Besides ordinary positions, the SNP/indel fit allows a small share
of *mismapped* positions — places where reads from two stretches of genome pile up together, so
reads disagree with the reference more often than sequencing errors explain. The class has one
share for the cohort and **one error rate per library** (read group): 100 numbers in this
reproduction, 400 on the full cohort. Nothing outside the fit reads those rates; calling uses the
ordinary-position rate.

**The positions fix A removed carried a large part of that class.** After the first pass, from
identical starting numbers, the class holds 2.05 positions in 10,000 with the old data and 1.59 in
10,000 with the new. Taking the census to have lost positions in the same proportion as the psp
lost loci (1.1%), the removed positions — the 6 bases either side of each repeat — were put in the
mismapped class about 44 times in 10,000, some 28 times as often as the positions that remain.
That fits what those positions are: reads misaligned at a repeat's edge show mismatches beside it
in every sample, which is exactly the pattern the class describes. They gave each library's
mismapped rate something consistent to measure, around 0.006 in most libraries.

**Without them the rates are barely determined, and the fit throws them about.** With the new data
the class holds about 1.35 positions in 10,000, and a library's rate in it rests on the few reads it has at those positions. The trace shows what follows:

- **A third of the libraries end up at the rate's lower bound, 1 in 10,000** — below their own
  ordinary-position rate of about 17 in 10,000, so for them the "mismapped" class is the *cleaner*
  one. When the fit stops that is 34 of 100 libraries (12 at 2×, 9 at 5×, 9 at 10×, 4 at
  30×). The old fit
  ends with 5, all at 2×.
- **Rates are thrown to that bound and climb back slowly.** sim008, a 30× library, starts at
  0.0059. The SQUAREM jump at pass 5 takes it to 0.00011; after a partial recovery the next
  steps take it down again, to 0.00015 at pass 8; from pass 16 it climbs back by 10 to 30% a pass, reaching
  0.0064 at pass 30 —
  the old fit's value for the same library is 0.0066, which it never left by more than 6%.
  Where a rate's log-likelihood behaves like a count times the log of the rate, a Newton step
  from far below its peak at most about doubles it, because the curvature grows as the rate
  shrinks; a 40-fold climb therefore costs many passes.
- **The stopping rule waits for all of them.** The fit stops when the log-likelihood the remaining
  Newton step promises falls below 0.01 units. With dozens of rates crawling back, each pass gains
  0.2 to 0.6 units and the promise stays between 0.1 and 0.3, where in the old fit it fell from 0.30 to
  0.011 in four passes. On rick's 400 samples it sat between 0.07 and 0.16 from pass 40 to pass
  81.

So the regression is not a bug in the fit's step rule that fix A exposed by chance: fix A made a
set of 100 to 400 parameters nearly unidentified, and the fit's finishing steps, which work in the
rates' natural scale and clamp at their bounds, handle nearly unidentified rates badly.

## 5. Do the fitted numbers differ?

Today's fit (6e3ef365 on its own psps) against the old (909ea135 on its own), both converged, on
the 100-sample reproduction. Each difference is in units of the old fit's standard error for that
parameter; *median* and *largest* are over the 100 libraries or samples where there is one a
library or sample.

| Parameters | Median difference | Largest difference |
|---|---|---|
| Ordinary-position error rate (100 libraries) — calling reads it | 0.13 | 0.59 (sim114: 0.001733 → 0.001727) |
| Homozygote excess (100 samples) — calling reads it | 0 (most sit at 0 in both) | 0.44 (sim021: 0.032 → 0.013) |
| Allele-frequency shapes a, b | 0.06, 0.008 | — |
| Invariant share | 0.09 | — |
| Duplicated share, carrier shapes | under 0.04 | — |
| Mismapped-position error rate (100 libraries) | 2.05 | 6.1 (sim006: 0.0070 → 0.0001, the bound) |
| Mismapped share (no standard error) | 2.0 → 1.4 positions in 10,000 | — |

**These are differences in the answer, not in how close the fit got to it**: the two fits read
different data — the new census no longer holds the bases beside repeats — and both met the same
stopping rule. The numbers calling uses move by less than one standard error. The mismapped rates
move by several, and a third of them now sit at their bound, which is §4's point: the data no
longer determine them.

For comparison, today's build with the window set to 0 returns the old build's values to within
0.00012 standard errors on every parameter (§3).

## 6. Recommended fix

**Recommended: one mismapped-position error rate for the whole cohort, in place of one a
library.** The class describes positions — two stretches of genome read as one — and how often
reads disagree there is set mostly by how different the two stretches are, which every library
sees alike. Shared, the rate is measured from every read at every position in the class, a few
hundred positions times the whole cohort's depth, instead of from the handful one 2× library has.
The 100 to 400 nearly unidentified directions of §4 go, and with them the reason the finishing
steps crawl.

Across the range the caller has to cover:

- **One sample**: one library, so one rate — the fit is what it is today.
- **Thousands of samples**: one number, better determined the more samples there are, where the
  per-library rates grow in number and stay as poorly determined each as now.
- **Low depth**: the case that breaks today (12 of 25 libraries at 2× end at the bound) is the one
  that gains most, since a 2× library's own rate was never measurable.
- **What is given up**: a library whose mismapped positions really are noisier than another's
  keeps that only through its ordinary-position rate. Nothing outside the fit reads the mismapped
  rate, so calling loses nothing directly; the ordinary rates, which calling does read, would move
  by about as much as §5 shows the data change moved them, and that has to be measured.

**Cost.** About one to two days, most of it in the information matrix:

- `Parameters`: the per-library `noisy` vector becomes one number (or stays a vector held equal);
  `coordinates`/`with_coordinates` and the trace names follow.
- The maximisation step: the shared rate is maximised over the read tallies summed across
  libraries — a few lines in `maximisation.rs`.
- The information sums and the Newton/standard-error solve (`fit/information.rs`,
  `fit/standard_errors.rs`): the rate moves from each sample's diagonal block to the cohort's edge
  of the arrow (9 cohort parameters instead of 8), so its score and curvature are summed across
  samples and its cross terms with each sample's ordinary rate and homozygote excess become
  cohort–sample terms. The arrow elimination already handles cohort parameters; this adds one.
- The parameters file can keep its per-read-group `mismapped_error_rate` column and write the
  shared value in every row, so no format change is needed.
- Tests and fixtures: the fit's tests that name a library's mismapped rate, the cross-platform
  digests and the code-quality oracle's fitted parameters files are re-recorded.
- Measurement: this reproduction (expected back to about 16 passes), the gate cohorts
  (`scripts/code_quality_oracle.sh`), and natural_F0 at 400 samples on rick.

**Two cheaper options, and why not them:**

- **Leave the mismapped rates out of the stopping rule.** A few hours. But the rates still move,
  and the ordinary rates move with them: between passes 16 and 30 of the new fit, sim008's
  ordinary rate drifted from 0.00171404 to 0.00171331, about 0.1 of its standard error, while its
  mismapped rate climbed tenfold. The fit would stop short of the maximum on the numbers calling
  reads.
- **Take the finishing Newton step on the rates' logarithm**, so a rate thrown near its bound
  returns in a few passes rather than by doublings. A day or two in the bounded solve, and it
  helps any rate near a bound; but it leaves the rates as poorly determined as now, and the jumps
  that throw them about would remain. Worth considering after the model change, not instead of it.

**Not recommended: undoing fix A's effect on the census** (counting the window's flank positions
in the census although the generic walk no longer writes them). The census would then describe
positions calling never scores at the generic path, and the fit would be anchored by an accident of
where repeats sit.
