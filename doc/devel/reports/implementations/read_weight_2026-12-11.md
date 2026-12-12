# A read from another copy of the sequence, weighed rather than charged as a misread (2026-12-11)

*Branch `read-weight` from `principled` (`a83f4491`), head `425afeb3` plus this report. Not merged. Spec:
[`read_likelihoods.md`](../../ng/spec/read_likelihoods.md) §2.1, §2.3 and §10, amended on this
branch.*

## 1. The answer

Before this branch, a read that probably came from another copy of the sequence (a paralog or a
segmental duplication) was charged as a misread: its chance of being misplaced, `m`, was folded
into its error as `max(base error, mapping error, m)`. A misread still argues for a heterozygote,
so a read the model was sure came from elsewhere still pulled the call toward `0/1`.

The branch gives each read a weight instead. A read counts in full where it belongs and costs
every genotype the same where it does not:

```text
log Lg(g)  =  Σ_reads  log[ (1 − m_r) · this_sample(r | g)  +  m_r · u ]      u = 1
```

What it does, on HG002 (one sample) scored by vcfeval in genotype mode inside the GIAB confident
regions, over 151 Mb (§3):

| depth | false SNPs | missed SNPs | missed, at equal false calls | true het SNPs lost / gained | of the 694 false hets, turned hom |
|---|---|---|---|---|---|
| 30x | 1,727 → 1,625 | 4,192 → 4,198 | 78 fewer | 68 / 2 | 59 |
| 10x | 5,028 → 4,943 | 14,737 → 14,789 | 34 more | 61 / 1 | 1 |
| 3x | 12,651 → 12,635 | 101,518 → 101,535 | 7 more | 19 / 6 | 0 |

Indels barely changed: at 30x one more false indel (260 → 261) and the same 636 missed; at 10x
and 3x no change.

- **At 30x it is a gain.** It removes 102 false SNPs for 6 more missed ones; at an equal number
  of false calls it misses 78 fewer. 59 of the 694 false heterozygotes become the correct `1/1`.
- **At 10x and 3x it is a trade, not a gain.** It removes false SNPs and misses about as many
  true ones; at an equal number of false calls it misses 34 more SNPs at 10x and 7 more at 3x.
- **On tomato** (63 accessions, about 3 reads a position) heterozygous SNP calls inside stretches
  where an accession is otherwise homozygous fall from 18,113 to 17,336 (777 fewer, 4.3%), while
  those inside heterozygous stretches fall by 102 (24,601 to 24,499). But 2,983 reference
  genotypes inside homozygous stretches become no-calls (§7).
- **Counting a read's reference bases at its sample's homozygous variants against it** (off by
  default, §6) is the best arm at 30x — 373 fewer missed SNPs than the baseline at equal false
  calls, 169 of the 694 corrected — but neutral at 10x and a loss at 3x (92 more missed).
- **It costs 13 to 19% more psp on disk** (§9), and nothing measurable in time.

The two decisions this leaves for the owner are in §10.

## 2. What was built

Six commits, each with its tests:

1. **`a11c4c1a` — the weight.** `m_r` is computed per read as before
   (`src/read/misplacement.rs`), no longer folded into the error, and carried to the likelihood.
   The generic path's row (`src/calling/likelihood/generic.rs`) applies the mixture above. The
   STR path is untouched.
2. **`64a2490b` — reads that saw part of a locus** carry the weight too, so a misplaced partial
   read is neutral between genotypes.
3. **`67fa410d` — a read composed from several sightings** takes the weight of its sighting most
   likely to be misplaced, not an average over all of them.
4. **`8c48f306` — `pvc inspect-psp`** shows each observation's weight sums (columns version 4).
5. **`a7e99216` — three groups and fine sums** (§4 explains why both were needed).
6. **`a474f523` — the error floor**: a read's error is floored at `min(m, 1/1000)` (§4).

**How the psp carries it.** An observation pools reads that show the same sequence in the same
read group; their errors are already summed as `q_sum` and scored at the geometric mean. The
mixture is not additive in `m`, so each observation also keeps its reads in three groups:

- *likely misplaced*: `m > ½` — the number of reads and the sum of `ln(1 − m)`;
- *doubtful*: `1/1000 ≤ m ≤ ½` — the number of reads and the sum;
- *placed*: the rest — the sum only (its count is the remainder).

Each group is scored at its geometric mean of `1 − m`. Sums are kept in steps of 2⁻³² of a
natural log (`SummedLnPlaced`, `src/types.rs`). The record field is `observation-misplacement`;
the format version stays 1.5, which the owner approved for this field.

**Switches, all experiments and off unless set:**

- `PVC_READ_WEIGHT=off` — every read scored as placed (`m = 0`); the error floor stays.
- `PVC_READ_WEIGHT_U=reference` — `u` is the other copy's view of the base (§5).
- `PVC_MISPLACE_REF_AT_HOM=on` — counts a read's reference bases at its column's homozygous
  variants against it (§6).
- `PVC_DUMP_READ_WEIGHTS=<path>` — writes each read's error and `ln(1 − m)` at one-base columns,
  for the pooling check in §4.

**Tests.** The full suite passes (5,671 tests). Three digests changed and were re-recorded; diffed
against `PVC_READ_WEIGHT=off`, the only call changes are three heterozygotes supported by 2 reads
in 20, at GQ 5 to 7, that became `0/0`, plus lower PL and QUAL values elsewhere.

## 3. HG002 by depth

**Setup.** HG002 CRAMs at 30x, 10x and 3x, one sample, called with the same fixed parameters
(`fitted12.parameters.toml`) by the baseline (`a83f4491`) and by this branch. The regions are
151.4 Mb in 3,350 intervals: 150 random 1-Mb windows, plus 1 kb either side of three site lists:

- the 694 false heterozygous SNPs that motivated the branch (*the 694*);
- 1,500 true heterozygous SNPs with a low share of alternative reads (a control: these must not
  be lost);
- 1,446 sites called correctly by an earlier change (a second control).

Each arm is scored by vcfeval in genotype mode inside the GIAB confident regions. "At equal false
calls" means: rank each arm's calls by QUAL, cut the arm with more false calls at the other's
count, and compare the missed counts there.

**30x.** False SNPs 1,727 → 1,625 (102 fewer); missed 4,192 → 4,198 (6 more). At 1,625 false
calls the baseline misses 4,276 and the branch 4,198 (78 fewer). At 4,198 missed, the baseline
makes 1,720 false calls and the branch 1,625 (95 fewer). Of the 694, 669 are called by either arm;
59 turn from `0/1` to `1/1`, and none go the other way. The cost: of the 1,500 low-share true
heterozygotes, 18 become no-calls; over all regions the branch loses 68 true heterozygous SNPs
and finds 2 the baseline missed.

**10x.** False SNPs 5,028 → 4,943 (85 fewer); missed 14,737 → 14,789 (52 more). At 4,943 false
calls the baseline misses 14,755, the branch 14,789 (34 more). At 14,789 missed, the baseline
makes 4,940 false calls and the branch 4,943. One of the 694 turns from `0/1` to `1/1`.

The 61 true heterozygous SNPs the branch loses are marginal calls: two alternative reads in about
ten, baseline QUAL between 1.9 and 4.9, and the alternative reads at `m` near 1 in 1,000. With
`u = 1` such a read is credited less than the old misread charge credited it (§5).

**3x.** False SNPs 12,651 → 12,635; missed 101,518 → 101,535. At equal false calls the branch
misses 7 more; at equal missed it makes 79 more false calls. None of the 694 change: at 3x only
295 of them are called by either arm, and most (221) as `1/1` already. True het SNPs: 19 lost, 6
gained.

**What the weight does alone.** `PVC_READ_WEIGHT=off` on the final build keeps the error floor
and drops the weight. At 10x it makes 5,210 false SNPs and misses 14,689; switching the weight on
removes 267 false SNPs and loses 100 true ones (to 4,943 and 14,789).

## 4. Pooling, and the three defects it took to get right

**How close the pooled row comes to the read-by-read mixture.** `PVC_DUMP_READ_WEIGHTS` wrote
every read's error and `m` at the one-base columns of the 30x run where two or more reads show a
non-reference base. For each column, `tmp/rw/pooling4.py` computes the three genotype
likelihoods twice — each read on its own, and pooled as pvc pools them — and compares the two
contrasts that decide a call (`0/1` against `1/1`, and `0/1` against `0/0`):

| 30x, 2,466,309 columns | median | 99th percentile | 99.9th percentile | largest | columns off by more than 0.1 nats | columns whose best genotype changes |
|---|---|---|---|---|---|---|
| pooling of `m` alone | 0.015 | 3.4 | 12.2 | 142 | 652,432 | 136 |
| pooling of `m` and of the error | 0.48 | 5.3 | 21.1 | 188 | 2,145,262 | 8,420 |

(All in natural-log units of the larger of the two contrasts' differences.) The first row isolates
what this branch adds: it scores each read at its own `m` but its observation's pooled error,
against pvc's pooled `m`. The second row adds the pooling of errors into `q_sum`, which the
baseline already did.

- **The pooling this branch adds changes the best genotype at 136 columns in 2.47 million** (about
  1 in 18,000), 126 of them among the 261,547 columns where some read has `m` above 1 in 1,000.
  The pooling of errors that the baseline already does changes it at 8,420, sixty times as many.
- **Where it is off, it is off by a lot.** One column in a hundred moves by more than 3.4 nats.
  The cause is the placed group: inside it `m` ranges from about 1 in 10 million to 1 in 1,000,
  and for a read showing the variant under `0/0` the term `(1 − m)·own + m` is of the same size
  as `m`, because `own` is the read's error over three and the floor keeps that error at `m` or
  above. Scoring every read at the group's
  mean `m` then overstates the smallest and understates the largest.
- **The worst columns are in collapsed duplications at high depth**: all five worst lie in
  chr2:90.82–90.87 Mb, with 262 to 435 reads at a site where 30x expects about 30.

Splitting the placed group further (for example at 1 in 100,000) would shrink the first row; it
was not built, because it would cost another sum per observation and the best genotype changes at
1 column in 18,000.

**Three defects, found while chasing an excess of false SNPs at 10x.** The first build
(`a11c4c1a`) made about 300 more false SNPs at 10x than the baseline. Partial reads and composed
reads were checked first and changed nothing (commits 2 and 3 are kept because they are right,
not because they moved the count). The causes were:

1. **Rounding.** The first build summed `ln(1 − m)` in steps of 1/4096, the step `q_sum` uses.
   A placed read has `m` near one in a million, so its `ln(1 − m)` rounded to zero and the
   placed group was scored as if `m = 0`. Steps of 2⁻³² keep one in a million as about 4,300
   steps.
2. **One doubtful read raised its whole group.** With two groups split at `m = ½`, one read at
   `m = 1/100` among twenty placed ones gave all twenty a geometric-mean `m` near 1 in 2,000.
   The doubtful group keeps it apart.
3. **Losing the old floor on the error.** This was the cause of most of the excess. The old
   `max(base error, mapping error, m)` also put a floor of `m` under every read's error. Without
   it, a read whose base quality and mapping quality claim an error of 1 in 10 million (a
   recalibrated base above Q60 at MAPQ 70) pulls the geometric-mean error of its observation
   down for every read beside it, and two alternative reads in ten become a confident
   heterozygote. Flooring the error at `min(m, 1/1000)` restores the old charge for nearly every
   read and removed about 300 false SNPs at 10x (5,251 at `a7e99216`, 4,943 at `a474f523`).
   Above 1/1000 the floor stops, because charging a likely-misplaced read as a misread as well
   would bring back the pull toward the heterozygote that the weight removes.

## 5. `u = reference`: the other copy's view

The spec (§2.1) chose `u = 1`, a misplaced read equally likely under every genotype. The
alternative is that the other copy shows the reference with probability 0.97 and any given other
base with 0.01. Run at 10x on the final build:

| 10x | false SNPs | missed SNPs | missed at equal false | true het SNPs lost / gained |
|---|---|---|---|---|
| `u = 1` (default) | 4,943 | 14,789 | 34 more than baseline | 61 / 1 |
| `u = reference` | 5,124 | 14,705 | 28 more than baseline | 8 / 32 |

`u = reference` keeps the marginal heterozygotes `u = 1` loses, because a misplaced read showing
the variant is still credited to it. For the same reason it makes 181 more false SNPs than
`u = 1`: those are the reads from another copy that the weight was built to neutralise. Neither
value beats the baseline at equal false calls. `u = 1` stays the default.

## 6. Counting reference bases at homozygous variants

`PVC_MISPLACE_REF_AT_HOM=on` counts a read showing the reference at a column its sample calls
homozygous for a variant as an unexplained difference, raising that read's `m`. The idea: a read
from another copy shows that copy's reference base at the sample's own homozygous variants, so
those bases mark it as foreign. Measured on the build before the error floor (`a7e99216`), against
the same build without it and against the baseline:

| | false SNPs | missed SNPs | of the 694, turned hom | true het SNPs lost / gained (against baseline) |
|---|---|---|---|---|
| 30x baseline | 1,727 | 4,192 | — | — |
| 30x, `a7e99216` | 1,638 | 4,177 | 57 | 50 / 7 |
| 30x, `a7e99216` + switch | 1,515 | 4,065 | 165 | 74 / 7 |
| 10x baseline | 5,028 | 14,737 | — | — |
| 10x, `a7e99216` | 5,251 | 14,751 | 1 | 46 / 24 |
| 10x, `a7e99216` + switch | 5,245 | 14,754 | 17 | 103 / 24 |

- **At 30x it is the largest gain on the branch**: 123 fewer false SNPs and 112 fewer missed than
  the same build without it, and nearly three times as many of the 694 corrected (165 against 57).
  A corrected `0/1` → `1/1` counts once as a false call removed and once as a missed call found,
  which is why both columns fall. At 30x it also gains 5 true indels (631 missed against 636).
- **At 10x it does nothing for the totals** (6 fewer false, 3 more missed) and loses about twice as
  many true heterozygotes (103 against 46). A likely reason, not checked: at 10x a column is
  called homozygous on fewer reads, so more reads are marked foreign by mistake.

**On the final build (`a474f523`, with the error floor)** the pattern holds, and at 3x it turns
into a loss:

| | false SNPs | missed SNPs | missed at equal false, against baseline | of the 694, turned hom | true het SNPs lost / gained |
|---|---|---|---|---|---|
| 30x, final | 1,625 | 4,198 | 78 fewer | 59 | 68 / 2 |
| 30x, final + switch | 1,500 | 4,086 | 373 fewer | 169 | 96 / 2 |
| 10x, final | 4,943 | 14,789 | 34 more | 1 | 61 / 1 |
| 10x, final + switch | 4,933 | 14,795 | 3 more | 17 | 121 / 1 |
| 3x, final | 12,635 | 101,535 | 7 more | 0 | 19 / 6 |
| 3x, final + switch | 12,700 | 101,598 | 92 more | 2 | 96 / 6 |

(Baselines: 1,727 and 4,192 at 30x; 5,028 and 14,737 at 10x; 12,651 and 101,518 at 3x.) At 30x
the switch also gains 17 true indels at equal false calls (630 missed against the baseline's
647).

**The switch's value depends on depth**: at 30x it nearly triples the corrected false
heterozygotes and is the best arm measured; at 10x it is neutral on the totals and doubles the
lost true heterozygotes; at 3x it adds 49 false and 80 missed SNPs. It stays an off-by-default
switch (§10).

## 7. Tomato

63 accessions at about 3 reads a position over the 80 benchmark regions, each arm with its own
parameter fit. Calls are classed by the stretch they fall in: stretches where an accession is
homozygous at the surrounding sites, stretches where it is heterozygous, mixed, and none. A
heterozygous call inside a homozygous stretch is mostly an error, since these accessions are
largely inbred.

| heterozygous calls | baseline | branch | change |
|---|---|---|---|
| SNPs in homozygous stretches | 18,113 | 17,336 | −777 |
| SNPs in heterozygous stretches | 24,601 | 24,499 | −102 |
| indels and others in homozygous stretches | 3,552 | 3,231 | −321 |
| indels and others in heterozygous stretches | 2,857 | 2,814 | −43 |
| STRs in homozygous stretches | 757 | 753 | −4 |

Inside homozygous stretches the genotype changes are (baseline → branch, counts of
sample-site genotypes):

- SNP `0/0` → no call: 2,983; no call → `0/0`: 422;
- SNP `0/1` → `1/1`: 392; `0/1` → `0/0`: 226; `0/1` → no call: 214;
- SNP `1/1` → no call: 324;
- other variants `0/0` → no call: 1,360.

The branch removes heterozygous calls about seven times as often inside homozygous stretches as
inside heterozygous ones (777 against 102). The cost is genotypes lost to no-call: a reference or
homozygous genotype resting on two or three reads, some with `m` above 1/1000, no longer has the
confidence to be called. Where those sites lie (duplicated or not) was not checked.

## 8. Across the input range

- **One sample.** The weight needs no cohort: `m` comes from the read's own differences against
  its sample's columns. HG002 is a one-sample run.
- **Thousands of samples.** Each observation grows from 56 to 88 bytes in memory, and the psp by
  13 to 19%; both scale linearly with samples, as before. The likelihood does three mixture terms
  per pooled observation instead of one; its time at many samples was not measured (the tomato
  runs were not timed under equal load).
- **A few reads a position.** Little changes: at 3x HG002 moves by fewer than 20 calls either way,
  and on tomato the main visible effect is genotypes going to no-call (§7). When a site has two or
  three reads, removing one read's weight removes much of the evidence.
- **Tens to hundreds of reads.** The effect grows with depth (§3). Above 30x it was not measured.
  Pooling's error grows with the spread of `m` inside a group, which depth does not widen but
  makes more likely to be sampled.

## 9. Costs

| | baseline | branch | growth |
|---|---|---|---|
| psp, HG002 30x | 1,621,892,424 B | 1,922,185,530 B | +18.5% |
| psp, HG002 10x | 998,207,028 B | 1,145,639,269 B | +14.8% |
| psp, HG002 3x | 555,128,122 B | 625,583,918 B | +12.7% |
| psp, tomato (63 samples) | 3,442,803,382 B | 4,084,382,049 B | +18.6% |
| one generic observation in memory | 56 B | 88 B | +32 B |

Times: the walks took 5,052 s on the baseline and 4,801 s on the branch at 30x, 1,889 s and
1,684 s at 10x, 210 s and 232 s at 3x; the calls 56 to 65 s in every arm; these ran side by side on a shared machine, so a few
percent either way is noise. The coarse sums of the first build cost 0.6 to 2.4% of psp; the fine
sums cost the rest.

## 10. For the owner

1. **Merge the weight or not.** Recommendation: merge, with `u = 1`. At 30x it is a clear gain
   (78 fewer missed SNPs at equal false calls, 59 of the 694 corrected); on tomato it removes 777
   heterozygous calls inside homozygous stretches against 102 inside heterozygous ones. Against
   that: at 10x it misses 34 more SNPs at equal false calls, all of them marginal heterozygotes at
   QUAL under 5; at 3x 7 more; and on tomato 2,983 reference genotypes become no-calls, which this
   project prefers to wrong calls but is still lost information.
2. **`PVC_MISPLACE_REF_AT_HOM`.** Recommendation: keep it off by default, and decide separately
   whether to build a depth-aware form of it. It is the best arm measured at 30x (373 fewer missed
   SNPs at equal false calls) and a loss at 3x (92 more) (§6). A form that marks a read foreign
   only where the sample's homozygous call rests on enough reads might keep the 30x gain; it was
   not built.
3. **If merged, the psp grows by 13 to 19%.** Coarser steps for the doubtful and misplaced groups
   would claw back some of that; the placed group needs the fine step.

## 11. Files

- Code: `src/read/misplacement.rs`, `src/calling/likelihood/generic.rs`, `src/types.rs`,
  `src/psp/record.rs`, `src/cohort_observation.rs`, `src/cli/inspect_psp.rs`.
- Scripts and raw outputs on rick: `~/pop_var_caller-read-weight/tmp/rw/` (`run_arm2.sh`,
  `score_region.sh`, `compare.py`, `pooling4.py`) and `tmp/tomato/`. Copies of the scripts in this
  worktree's `tmp/rw/`.
