# Two-alignments fix A: why the one-sample 3× parameter fit got dearer (2026-12-01)

**What this is.** The code-quality gate measured fix A (`two_alignments_fix_a_window_2026-12-01.md`,
branch `cq-fix-a-window`) against main defa9247. One step got dearer: `estimate-parameters` on
tomato3x, one tomato accession at about 3 reads a position over 400 kb, retired 25.5% more
instructions (631.7 → 792.8 billion). This report finds where those instructions go, says whether
the cost grows with depth or cohort size, and says whether it can be removed without changing
output.

**Answer.**

- **All of the extra cost is in the SNP/indel fit, and it comes from more passes, not dearer
  ones.** On tomato3x the fit ran 50 passes over the data with A against 41 with main. A pass costs
  0.8% less with A (12.36 against 12.46 billion instructions for a plain pass), because A moves the
  6 flank bases beside each repeat from the SNP/indel evidence to the STR record. Nothing outside
  the passes got dearer: the census reading, the repeat-tract fit and the rest took 32.9 billion
  instructions with A against 34.1 with main.
- **The extra passes are the fit wandering along a flat direction**, not a property of A. At one
  sample and 3 reads a position the data barely separate the share of positions that are mismapped
  from those positions' error rate. With A's slightly different evidence, the first start walks
  further along that ridge before it stops (27 passes against 18), and the third start settles on a
  separate, lower maximum instead of joining the first, so it runs its own final pass.
- **It does not scale with depth or cohort size, and it goes the other way as often as not.** With
  one sample, A's fit costs 0.9% less at 30 reads a position and 0.8% less at about 290 (HG002,
  same number of passes), and 8.9% less at 5 (HG002 subsampled: 44 passes against 48). With 16
  tomato samples it costs 8.5% less (111 passes against 119).
- **No change that keeps the output removes it.** The passes are the fit's own iterations; fewer
  of them means a different stopping point and different fitted numbers. No code was changed; this
  report is the only commit.

## 1. Where the instructions go

### 1.1 Method

Both binaries ran `estimate-parameters` on the same command as the gate's tomato3x step, each on
the psp its own `generate-psps` wrote from accession SRR7279529 over the gate's first four tomato
regions, at 3 threads. The main binary is the code-quality worktree's build of defa9247; A's is the
`cq-fix-a-window` worktree's build of c68be940 (the last commit there touching `src`).

To split the instructions by stage, a temporary build of each wrapped the function that makes one
pass over the SNP/indel evidence (`expectation_pass_every`) with a read of the process's
instructions retired before and after, and printed the difference. These builds wrote
byte-identical parameters files to the uninstrumented ones; the instrumentation was not committed.
A sampled CPU profile (samply) of the uninstrumented binaries showed the same split: the pass
function and what it calls hold 92% of the CPU samples with main and 93% with A.

### 1.2 tomato3x, one sample at about 3 reads a position

A pass is one of three kinds. A **plain pass** computes the likelihood and the sums the next
parameter values come from. A **judging pass** also sums the curvature of the likelihood, which the
fit uses to decide whether it has converged; once a start is close, the first pass of every cycle
is a judging pass. A **final pass** runs once at the values a start returns, if that start competes
to be the answer, and keeps what the standard errors are computed from.

| | main | A |
|---|---|---|
| instructions, whole run | 631.85 bn | 792.77 bn |
| instructions in the passes | 597.7 bn | 759.9 bn |
| instructions outside the passes | 34.1 bn | 32.9 bn |
| plain passes | 27, 12.46 bn each | 27, 12.36 bn each |
| judging passes | 13, 18.66 bn each | 21, 18.52 bn each |
| final passes | 1, 18.77 bn | 2, 18.63 bn each |
| passes, by start (1 / 2 / 3) | 18 / 11 / 11 | 27 / 11 / 10 |
| positions in the SNP/indel evidence | 396,889 | 393,731 |

The 160.9 billion more instructions are 8 more judging passes (about 148 billion) and one more
final pass (about 19 billion), less the 0.8% A saves on every pass.

### 1.3 Why there are more passes

**The first start walks further along a flat ridge.** The fit's trace (`PVC_JOINT_FIT_TRACE`)
shows both binaries' first start on the same path for 11 passes. From pass 12 both are within one
log-likelihood unit of their maximum, and the remaining passes trade one parameter against
another: the share of positions that are mismapped rises while the error rate at mismapped
positions falls. Main's start gains 0.71 units over its last 7 passes and stops with the mismapped
share at 0.026. A's gains 0.90 units over 16 passes and stops at 0.049. The fit reports no
standard error for the mismapped share in either run, because its uncertainty is wider than the
parameter's whole range: the data do not fix it, so how far the fit walks before its stopping rule
is met is a matter of the exact numbers.

**The third start settles somewhere else.** With main, starts 2 and 3 stop early because they are
heading where start 1 converged. With A, start 3 converges on its own maximum, 33 log-likelihood
units below start 1's (−13,841.2 against −13,807.9). It does not agree with start 1, so it competes,
and a competing start runs a final pass. Start 1 still wins, as with main.

Neither effect involves the STR path. The repeat-tract fit took 71 ms with A against 131 ms with
main on this sample, and its census is read in the same time.

## 2. Whether it scales

The pass count depends on how well the data fix the parameters, which A does not change; the cost
of one pass depends on the number of positions and samples, which A lowers by under 1%. So across
the range the effect is a small, consistent saving per pass and a pass count that moves either way.
Measured at 3 threads with the instrumented builds:

| input | main | A | change | passes, main → A |
|---|---|---|---|---|
| tomato3x, 1 sample, about 3 reads a position | 631.9 bn | 792.8 bn | +25.5% | 41 → 50 |
| HG002 subsampled to about 5 reads a position, 1 sample | 705.4 bn | 642.8 bn | −8.9% | 48 → 44 |
| HG002 subsampled to about 30, 1 sample | 590.3 bn | 584.7 bn | −0.9% | 41 → 41 |
| HG002, about 290, 1 sample | 739.0 bn | 733.3 bn | −0.8% | 42 → 42 |
| tomato16, 16 samples, about 11 reads a sample | 3,648.4 bn | 3,337.6 bn | −8.5% | 119 → 111 |

Passes include final passes (HG002 at 290: three starts of 13 passes, each converged, plus three
final passes; tomato16: 47 / 36 / 35 against 47 / 30 / 33, plus one final pass). The HG002 rows use
the gate's 50 regions (317 kb); the subsets are `samtools view -s` draws of 10% and 1.7% of the
gate's HG002 reads over those regions. The tomato3x and tomato16 figures match the gate's (+25.5%
and −8.5%).

At thousands of samples the per-pass saving stays below 1% and the pass count varies as here; the
gate does not fit more than 16 samples, and this report did not measure more.

## 3. What could remove it

Only changes to the fit's stopping rule or its starts would remove these passes, and each would
change the fitted numbers:

- **Stop a start earlier along a ridge the data do not determine** — for instance, treat a
  parameter whose standard error spans its whole range as settled. That changes where the first
  start stops, so the mismapped share and the error rates in the parameters file move.
- **Drop a start that has converged below the best one before its final pass.** It cannot win, so
  its final pass is wasted, but its log-likelihood is only known from that pass. Running the pass
  without the information sums would save about a third of that pass, 6 billion instructions here
  (under 1%), and change no output; it was judged not worth the code.

Neither is specific to fix A: main has the same exposure on other inputs, as HG002 at 5 reads a
position shows in the other direction. **The recommendation is to accept the tomato3x figure as
noise in the pass count** and, if the gate's threshold for this step is to stay meaningful, to
judge it against a spread that includes such pass-count swings rather than five runs of one build.
