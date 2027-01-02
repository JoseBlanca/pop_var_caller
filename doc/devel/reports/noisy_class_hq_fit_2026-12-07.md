# Calling's noisy class, fitted on high-quality disagreements

> Copied on 2027-01-02 from branch `noisy-hq` (commit 766ff37b), which was not merged. Calling in `main` reads no second class of site, so this fit has no use there today. See [`todo.md`](../todo.md), topic 7.

*2026-12-07, branch `noisy-hq` from `lowdepth-gt` (007f8c1d). HG002 chromosome 20 at 3×, 10× and 30×,
one sample, parameters estimated from the run; tomato, 63 accessions over 80 regions at full depth
and thinned to about 3×. Scripts and runs under `tmp/` of the worktree. Follows
`noisy_class_contents_2026-12-07.md` §5, recommendation 1.*

## Answer

**Built and made the default. On HG002 it restores 30× and leaves 3× and 10× where they were; on the
tomato cohort it adds heterozygous calls, more of them where they are likely wrong.**
`estimate-parameters` now runs the SNP/indel fit twice. The main fit is unchanged. The second fit
leaves out every disagreeing read below Phred 20, and calling takes only that fit's share of noisy
positions and its noisy rates. The ordinary multiplier, the prior and everything else still come
from the main fit.

Missed SNPs at candidate-main's false-SNP count (vcfeval, genotype must match, GIAB confident
regions):

| depth (false SNPs) | candidate-main | em-next | lowdepth-gt | lowdepth-gt, em-next's calibration | **this branch** |
|---|---:|---:|---:|---:|---:|
| 30× (138) | 547 | 523 | 582 | 521 | **518** |
| 10× (820) | 4,527 | 4,052 | 4,026 | 4,014 | **4,041** |
| 3× (4,686) | 37,919 | 50,131 | 37,108 | 37,111 | **37,111** |

At 30× the branch is the best of the five. At 10× it is 15 SNPs behind lowdepth-gt and 27 behind the
swapped calibration. The diagnosis measured a spread of 49 SNPs in 4,000 between calibration arms
with no order by share or multiplier, so 15 to 27 is within it. At 3× nothing moves.

**What calling now receives** (HG002 chromosome 20):

| depth | noisy share | noisy-site multiplier | ordinary multiplier | lowdepth-gt's share / multiplier |
|---:|---:|---:|---:|---|
| 30× | 0.00054 | 14.4 | 0.68 | 0.00033 / 41.2 |
| 10× | 0.0011 | 11.8 | 0.70 | 0.00011 / 29.2 |
| 3× | 0.0015 | 7.8 | 1.40 | 0.5 / 1.40 (one class) |

**Tomato, 63 accessions: the class shrinks by 10 to 30 times and heterozygous calls rise.** Here the
main fit's class was large (2.2 in 100 positions at full depth, 3 in 1,000 at about 3×); the second
fit finds 8 and 3 in 10,000. Heterozygous calls inside the owner's homozygous blocks, where a
heterozygous call is most likely wrong, rise by 309 at about 3× and 158 at full depth; inside his
heterozygous blocks, by 202 and 43; outside every block, by 1,305 and 1,413 (§4). That leans the
wrong way, and undoes what lowdepth-gt had gained there (−159 and −67 in the homozygous blocks).
**A likely explanation, not measured: on a cohort the main fit's larger class was suppressing
errors the high-quality fit does not see, such as poor bases repeated at one position across
samples, and this change hands calling a class too small for them.** Whether to keep it as the default is the owner's
call; the evidence is one human sample (a gain at 30×, nothing elsewhere) against one plant cohort
(a loss at both depths).

**Cost.** The second fit adds 15 to 28 seconds to `estimate-parameters` at one sample on
chromosome 20 (69 → 90 s at 30×). On tomato it adds a fit of about the main fit's
length when the main fit converges: 22 minutes at about 3× (main fit 27 minutes, both with other
runs on the machine), and 27 minutes at full depth, where the main fit itself hits its pass limit and
takes about 4 hours. **That 4-hour main fit is lowdepth-gt's, not this branch's** (em-next's took 20
minutes on the same cohort): the quality-weighted fit of e100319b does not converge there, a problem
to look at whatever is decided about this change.

Commits: `d7772c4b` (code, tests, spec) and this report's.

## 1. What was built

**The second fit.** The same model as the main fit (`parameter_prepass_joint_fit.md` §3.1), run on
the same census, from the same starting points, with one change: a disagreeing census entry whose
reads average below Phred 20 is left out, together with the depth it occupied, as reads on an indel
always are. An entry is one sample's reads showing one base at one position. Reads that agree with
the reference are never left out. The second fit estimates no contamination and keeps no
per-position lists.

**What calling takes from it.** The share of noisy positions, and each read group's noisy rate. A
read group's noisy-site multiplier is that noisy rate over the read group's mean claimed error
(the same divisor as its ordinary multiplier), and never below the ordinary multiplier. The second
fit's ordinary rate is not used: it describes the reads at Phred 20 or better only (multiplier 0.05
at 30×, against 0.68 from every read). A share the second fit does not determine — no standard
error, or within two of them of zero — gives calling no noisy class, the rule of d18419d6.

**Where it is specified.** `parameter_prepass_joint_fit.md` §3.1.2 (new, 2026-12-07), with
amendments to `read_likelihoods.md` §3.3, `parameters_file.md` §3.3 and `calling_priors.md` §4.3.
The parameters file's format does not change. Its `noisy_site_share` and `noisy_site_multiplier`
now hold the second fit's numbers; `[snp_indel_fit]` still reports the main fit. The run's log
names the second fit's lines "SNP/indel fit on high-quality disagreements" and ends with one line
saying what calling's noisy class is.

**Tests.** Unit tests of the split fit:

- `disagreeing_reads_below_the_line_are_held_out_with_their_depth` and
  `an_entry_exactly_at_the_line_stays` (the evidence cursor): an entry averaging Phred 10 leaves the
  reads scored, the reference count and the candidate alleles; one at Phred 35, one at exactly 20
  and one with no recorded quality stay.
- `the_high_quality_fits_ordinary_rate_does_not_move_the_class`, and the two existing tests of
  `noisy_sites_of` rewritten for the two fits: the multiplier is the second fit's noisy rate over the
  main fit's ordinary rate.
- In `its_read_group_and_its_coefficient_are_written_defaulted`: a second fit whose share is not
  determined gives no read group a class, though the main fit determined its own, and leaves every
  ordinary multiplier as it was.

The whole suite passes (5,518 library tests and every integration test). It includes one fix outside
the change: e100319b had made the parameter fit import calling's cap on a charged error, a cycle
`tests/module_architecture.rs` refuses. The cap is now a constant of the fit, and a test holds it
equal to calling's.

## 2. One decision the request left open: the second fit weighs reads by quality

The diagnosis's quick test fitted the second class with the old quality-blind read model. The
built fit charges the reads it keeps their own claimed quality, as the main fit does. Two reasons:

- **Its noisy rate is then in calling's units.** Calling charges a read at a noisy position the
  noisy-site multiplier times the read's own claimed error. A fit that charges the same is
  estimating that multiplier; a quality-blind one estimates a flat rate that is then divided by the
  mean claimed error as though it were one.
- **The built fit is the main fit with one setting changed**, not a second read model to keep.

Both were measured on the same psps, with everything else held:

| depth | quality-blind: share / multiplier / missed at matched false | quality-weighted (built) |
|---:|---|---|
| 30× | 0.00049 / 20.0 / 518 | 0.00054 / 14.4 / 518 |
| 10× | 0.0012 / 16.0 / 4,023 | 0.0011 / 11.8 / 4,041 |

The 18 SNPs at 10× are within the spread above. The weighted fit's multipliers sit below the 16–20
the diagnosis named as the target; at 30× that costs nothing measured.

## 3. HG002 in detail

**Indels**, missed at candidate-main's false-indel count (87 / 549 / 925 at 30× / 10× / 3×):

| depth | candidate-main | em-next | lowdepth-gt | lowdepth-gt, em-next's calibration | this branch |
|---:|---:|---:|---:|---:|---:|
| 30× | 150 | 142 | 146 | 144 | 144 |
| 10× | 1,488 | 1,455 | 1,475 | 1,464 | 1,475 |
| 3× | 6,811 | 7,877 | 6,803 | 6,759 | 6,803 |

The noisy class is fitted from substitutions and an indel error keeps its ordinary charge in both
classes (`read_likelihoods.md` §3.3), so indels move by at most 2.

**Unfiltered**, every call (missed / false SNPs):

| depth | lowdepth-gt | lowdepth-gt, em-next's calibration | this branch |
|---:|---|---|---|
| 30× | 518 / 169 | 492 / 157 | 425 / 186 |
| 10× | 3,708 / 1,386 | 3,825 / 995 | 3,713 / 1,337 |
| 3× | 37,108 / 4,669 | 37,111 / 4,650 | 37,111 / 4,647 |

The 10× unfiltered false count stays near lowdepth-gt's, about 340 above em-next's calibration.
The diagnosis found those extra false SNPs almost all below QUAL 10, and half of their high-quality
ones to be the two mates of one fragment counted as two reads (`noisy_class_contents_2026-12-07.md`
§4). Neither the main fit's class nor this one covers that; it is the separate fix the diagnosis
recommended.

**At 3× the second fit finds a class where the main fit finds none.** The main fit's share sits at a
half with both rates equal, which is one class. The second fit, on the high-quality disagreements
alone, returns 15 positions in 10,000 at a multiplier 5.6 times the ordinary one, with a standard
error that passes the determined test. Calling's result does not change (37,111 missed against
37,108 without a class).

## 4. Tomato

Lowdepth-gt's psps, `estimate-parameters` and `call-from-psps` at 4 threads; heterozygous genotype
calls on PASS records counted by the accession's state in the owner's introgression blocks
(`tomhet.py`; `tmp/introgressions/work/blocks.tsv` of the main checkout).

**The full-depth run was not run end to end.** Lowdepth-gt's main fit takes about 4 hours on this
cohort at full depth: the finish on every position stops at its 200-pass limit for all three starts
(lowdepth-gt `tmp/tomato/t63f_q1/params.log`; em-next's fit took 20 minutes). This branch's main fit
is lowdepth-gt's, unchanged. So the full-depth parameters were assembled from lowdepth-gt's file and
the second fit run alone with the diagnostic binary (`PVC_FIT_HOLD_OUT_BELOW_PHRED=20`, weighted —
the same code path), taking each read group's noisy multiplier as the larger of that fit's and the
main fit's ordinary multiplier, as `noisy_sites_of` does (`tmp/tomato/splice.py`). The run of the
branch's own binary was stopped after its main fit had run 50 minutes. The 3× run is the branch's
binary end to end.

**What calling receives**, over the 63 read groups:

| run | noisy share | noisy-site multiplier, median (range) | ordinary multiplier, median |
|---|---:|---|---:|
| ~3×, lowdepth-gt | 0.0031 | 27.0 (3.4–41.5) | 1.09 |
| ~3×, this branch | 0.00031 | 11.7 (0.9–74.8) | 1.09 |
| full, lowdepth-gt | 0.0221 | 9.3 (1.8–12.3) | 0.99 |
| full, this branch | 0.00076 | 7.2 (1.6–31.1) | 0.99 |

At ~3× read group 0's noisy multiplier is 1.02 against an ordinary 1.02: for some read groups the
second fit's noisy rate falls below the main fit's ordinary rate and the ratio is held at one.

**Heterozygous calls by block state:**

| run | records | het in het blocks | in mixed | in hom blocks | outside every block |
|---|---:|---:|---:|---:|---:|
| ~3×, em-next | 165,123 | 19,303 | 5,680 | 9,217 | 22,133 |
| ~3×, lowdepth-gt | 165,007 | 19,174 | 5,604 | 9,058 | 21,183 |
| ~3×, this branch | 165,454 | 19,376 | 5,714 | **9,367** | 22,488 |
| full, em-next | 182,586 | 27,769 | 8,984 | 18,031 | 40,429 |
| full, lowdepth-gt | 182,516 | 27,750 | 8,977 | 17,964 | 39,536 |
| full, this branch | 182,796 | 27,793 | 8,998 | **18,122** | 40,949 |

Against lowdepth-gt the branch adds, at about 3×, 309 heterozygous calls in homozygous blocks for
202 in heterozygous ones; at full depth, 158 for 43. It is above em-next in the homozygous blocks at
both depths (+150, +91). Most of the added calls fall outside every block, where the block state
says nothing about them.

**Why the tomato class is so much smaller.** Not measured here. On HG002 the main fit's noisy
positions were 86 in 100 poor-quality clusters, which the second fit is built to ignore. On tomato
the main fit's class at full depth holds 2.2 in 100 positions even with reads weighed by quality, so
most of it is something else; the cohort sees a position's errors in 63 samples at once, and the
second fit, which drops each sample's poor reads, may be dropping the very repeats that made those
positions noisy. Classifying the tomato class's positions, as `noisy_class_contents_2026-12-07.md`
did for HG002, would answer it.

## 5. Range

- **One sample.** The second fit determined a class at every HG002 depth, 3× included. Where it
  does not, calling scores every locus as ordinary, and the log says so.
- **Many samples.** On 63 tomato accessions the second fit determined a class at both depths, 10
to 30 times smaller than the main fit's, and calling gave more heterozygous calls in homozygous
blocks (§4). The expectation in `parameter_prepass_joint_fit.md` §3.1.2 that more samples give a
better-determined class holds for its standard error; it says nothing about whether the class is
the one calling needs, and on this cohort it appears not to be.
- **Not measured.** A cohort between 63 and thousands of samples, and depths above 30×. The cost
  grows with the main fit's: the second fit reads the same positions, and at one sample it
  converged faster than the main fit at every depth.

## Files

- `tmp/chr20/chain.sh`, `tmp/chr20/runs/hg{30,10,3}/`: this branch's parameters, calls and vcfeval
  on the lowdepth-gt psps (census version 8; this branch does not change the census).
- `tmp/probe/`: the quality-blind against quality-weighted comparison of §2, run with the
  lowdepth-gt diagnostic binary (`PVC_FIT_HOLD_OUT_BELOW_PHRED=20`, with and without
  `PVC_FIT_UNWEIGHTED`), and its calling arms.
- `tmp/tomato/run.sh`, `tmp/tomato/t63{f,x3f}_hq/`: tomato runs; `tmp/tomato/diag_hq.sh` the
  full-depth second fit run alone with the diagnostic binary.
- The measurement binary `tmp/bin/pvc` was built from d7772c4b's code before the charged-error cap
  was moved and the files formatted; neither changes what it computes.
