# Population structure: how much it distorts the fitted inbreeding coefficient and contamination today, and whether runs of homozygosity resist it (2026-12-07)

> Copied on 2027-01-02 from branch `pop-structure` (commit e43268cc), which was not merged. The problem it measures led to the genetic groups ([`cohort_groups_2026-12-08.md`](cohort_groups_2026-12-08.md)), built separately and in `main` since 2027-01-02. See [`todo.md`](../todo.md), topic 8.

*Branch `pop-structure` (from `candidate-main` at `165dbe91`). Nothing merged or pushed. Measured on
simulated cohorts only, on the laptop, release builds, 4 threads a pvc run. **Owner decision during
the work (2026-12-07):** population structure is a general problem of the allele-frequency prior and
will be tackled after the em-next and inbreeding work, so this report measures and stops. A
measurement switch written before that decision is described in §6; its numbers are given only as a
reference for what structure costs. The two solution families for later are in §7 and in
[`../ng/spec/population_structure_prior.md`](../ng/spec/population_structure_prior.md).*

Every figure names its cohort, its size and its depth. All are simulations over 3 Mb (the
structured cohorts) or 6 Mb (the donor cohort) of tomato sequence; they are facts about those
corners, not properties of pvc.

## 1. Answer

**Inbreeding coefficient.** pvc fits each sample's coefficient as its homozygote excess against the
cohort's pooled allele frequencies. That is `F_IT` (the individual against the whole cohort), and it
reads structure as inbreeding:

- **Three groups at `F_ST` 0.25, 48 samples, 10x:** outbred samples (truth 0) are fitted at 0.07 to
  0.26. That is what they truly show against the pooled frequencies (0.12 to 0.22, computed from the
  true genotypes), so the fit is right about the quantity it measures. The smallest group (C, 10
  samples) comes out highest (0.17 to 0.26).
- **A donor introgression shared by most of the cohort, 38 samples:** outbred samples (truth 0) are
  fitted at 0.77 to 0.79 at 10x and 0.76 to 0.79 at 3x; at 10 samples, 0.79 to 0.82. Most of their
  sites are donor sites they do not carry.
- **The same donor cohort deflates as well as inflates.** Inbred lines heterozygous for donor blocks
  over 12 to 17 in 100 of the stretch (about 0.85 autozygous) are fitted at 0.28 to 0.45 at 10x: the
  dense, rare donor alleles in their blocks are far more heterozygosity than the pooled frequencies
  predict, and one genome-wide number cannot hold both.
- **No structure (`F_ST` 0, 48 samples, 10x):** outbred samples 0.00 to 0.03, inbred samples track
  their autozygous share (0.22 to 1.00 against 0.21 to 1.00). The estimator itself is sound.

**Contamination.** In cohorts of 38 and 48 samples structure invents none: no clean sample came
back above 0.005 at 3x or 10x. **In the ten-sample donor cohort at 10x it does**: the two outbred
samples come back at 0.0077 and 0.0070 (truth 0), and drawing their own genotypes with their excess
against their own ancestry instead of today's 0.81 takes both to 0 — today's inflated coefficient
under-predicts their real heterozygotes, and the fit reads the difference as another sample's reads.
Structure also **hides** contamination from a relative:

- **`F_ST` 0.25, 48 samples, 10x:** a contaminant from another group is recovered (0.02 → 0.021 and
  0.021, 0.03 → 0.030); one from the sample's own group is underestimated by about a third (0.05 →
  0.034 and 0.036). Without structure the same plan returns 0.045 and 0.049.
- **The donor cohort's 10x overestimate (0.06 → 0.089 and 0.091) is reproduced and is not caused by
  structure or by the contaminant's inbreeding.** Drawing the sample's own genotype with its excess
  against its own ancestry gives 0.085 and 0.088; drawing the contaminant as an inbred line gives
  0.081 and 0.082; both, 0.079 and 0.081. The cause is still open.

**Runs of homozygosity (the windowed estimator, branch `windowed-f`) resist structure where it is
spread over the genome and not where it is concentrated:**

- **`F_ST` 0.25, 48 samples, 10x:** outbred samples are put 0.00 to 0.01 autozygous (truth 0), but
  the non-autozygous state's coefficient `F_naz` takes the structure instead (0.13 to 0.29, close to
  the pooled excess). The segments resist; `F_naz` does not.
- **Donor cohort, 38 samples:** outbred samples are put 0.38 to 0.41 autozygous at 10x and 0.45 to
  0.52 at 3x, with `F_naz` 0.71 to 0.76 and 0.53 to 0.62. Every outbred sample fails the windowed
  estimator's reliability rule (at most 5 state switches a megabase) and is called with today's
  pooled coefficient, so the segments do no harm in calling, and no good.
- **Lines with heterozygous donor blocks** are the windowed estimator's strength: autozygous share
  0.83 to 0.88 (truth about 0.85), against today's 0.28 to 0.45. At 3x it finds 13,535 of their
  19,360 true heterozygotes against today's 11,406, with fewer false ones (118 against 173).

**What structure costs in genotypes today** (true heterozygotes found, with the coefficient against
each sample's own ancestry from §6 as the reference):

| cohort | depth | class | true hets | today | with the ancestry coefficient | false hets today → reference |
|---|---|---|---|---|---|---|
| donor, 38 | 3x | outbred (3) | 6,544 | 3,567 | 3,910 | 45 → 171 |
| donor, 38 | 10x | outbred (3) | 6,544 | 6,287 | 6,349 | 17 → 41 |
| `F_ST` 0.25, 48 | 10x | outbred (18) | 22,282 | 21,556 | 21,606 | 49 → 81 |
| `F_ST` 0, 48 | 10x | outbred (18) | 29,382 | 28,524 | 28,524 | 62 → 62 |

At 10x the inflated coefficient costs 1 in 100 of an outbred sample's heterozygotes. At 3x in the
donor cohort it costs 5 in 100 (343 of 6,544). Lowering the coefficient alone buys them back at a
price: one more false heterozygote for every three true ones found at 3x (126 for 343), one for every
two or three at 10x (24 for 62; 32 for 50 at `F_ST` 0.25), because calling still scores each sample
against the pooled frequencies. In the lines with heterozygous donor blocks at 3x the same change
finds 2,118 more true heterozygotes for 1,004 more false ones, where the windowed estimator finds
2,129 more with 55 fewer false ones. **Changing the coefficient alone is not the fix; the frequencies
calling uses have to change with it** (§7).

**One sample** is untouched: alone, a sample has no cohort to be structured against. It is scored
as an outcrosser whatever its truth (today's behaviour), contamination is not estimated, and the
switch of §6 changes nothing in the parameters file (§5; donor cohort, two samples at 10x and 3x).

**Recommendation for the later work.** Fix the allele-frequency prior, not the coefficient: give
calling, the inbreeding estimate, contamination and the windowed estimator's emissions one per-sample
frequency (§7). The continuous family, which contamination already runs, handles admixed samples and
small groups without extra rules; the group family is simpler to explain and to store in calling.
Separately, trace the donor cohort's 10x contamination overestimate, which this work rules two causes
out of.

## 2. The simulated cohorts

### 2.1 Three groups at a chosen `F_ST` (`benchmarks/pop_structure_sim/simulate.py`)

- **Sequence:** 3 Mb of the tomato reference (`SL4.0ch01` 8,000,001–11,000,000, the second half of
  the stretch the stray-reads simulation used).
- **Variants:** 1.5 a kb, independent, 15 in 100 indels. Each has an ancestral frequency drawn
  uniformly from 0.05 to 0.95; each group's frequency is drawn from it by the Balding–Nichols model,
  `Beta(p(1 − F)/F, (1 − p)(1 − F)/F)` at `F = F_ST`.
- **48 samples, in groups A (24), B (16) and C (10):**

| class | samples | what it is |
|---|---|---|
| inbred | 22 (10 A, 7 B, 5 C) | segments of mean length 1 Mb, each autozygous with chance `F` drawn from 0.95 to 0.99 |
| outbred | 18 (8, 6, 4) | two independent haplotypes everywhere |
| admixed | 3 (2 A×B, 1 B×C) | outbred; each haplotype in 1 Mb segments from one of two groups |
| contaminated | 5 | inbred, with a share `c` of reads from another sample: `conA1` 0.02 from an inbred line of C, `conA2` 0.05 from an inbred line of A, `conB1` 0.02 from an inbred line of A, `conB2` 0.05 from an outbred sample of B, `conC1` 0.03 from an inbred line of A |

- **Truth per sample** (`samples.tsv`): the planted coefficient, the realised autozygous share, and
  the inbreeding the true genotypes show against the group's true frequencies and against the
  cohort's pooled frequency (`1 − H_obs/H_exp`).
- **Ten-sample cohort:** `inbA01 inbA02 inbB01 inbC01 outA01 outB01 outC01 admAB1 conA1 conB2`.
- **Reads:** the stray-reads simulation's read model (150 bp pairs, fragments about 350 bases, base
  errors drawn from Q37/Q25/Q12), 30x, mapped with minimap2, thinned to 10x and 3x.
- **Run:** `F_ST` 0.25 and 0 (and 0.05, planned and not run, §8).

### 2.2 The donor cohort (branch `stray-reads`, round 2)

The 38-sample cohort of `stray_reads_simulation_2026-12-07.md` §2, from its BAMs, with its simulator
copied as `donor_cohort_simulate.py`: 6 Mb, background variants 1 a kb in clusters; a **shared donor**
haplotype with 6.8 variants a kb that each of the 12 inbred lines carries on both chromosomes in a
random 40 in 100 of the 150 kb tiles; inbred lines (`inb`, 0.97), outbred (`out`), F1 hybrids
(`f1h`), inbred lines heterozygous for two dense introgressed blocks (`ihb`), lines heterozygous in
60 in 100 of tiles (`mos`), contaminated libraries (`con`, 0.005, 0.02, 0.06, each from an inbred
line) and stray-site samples (`sty`). The outbred samples carry no donor, so at donor sites (most of
the sites) they are homozygous for the reference while the cohort carries the donor allele at 0.1 to
0.2. Ten-sample cohort: `inb01 inb02 inb05 out01 out02 mos04 ihb02 f1h01 con02a con06a`.

### 2.3 What was run

For each cohort, depth and cohort size (`benchmarks/pop_structure_sim/queue.sh`):

1. `estimate-parameters` with every sample in one sequencing batch (so contamination is fitted),
   switch off: **today's** coefficient and contamination;
2. the same with `PVC_POP_STRUCTURE=on` (§6), started from the first fit's answer;
3. `call-from-psps` with each parameters file;
4. the windowed estimator (`windowed-f` at `2e782290`,
   `PVC_AUTOZYGOSITY=estimate-and-call`) on the first parameters file.

Calls are scored per sample allele against the truth (`score.py`, as in the stray-reads report):
*found* is a true heterozygote called heterozygous, *false* a true homozygote called heterozygous.

## 3. The inbreeding coefficient against the truth

Ranges over each class. *Autozygous (truth)* is the realised autozygous share; *vs pooled (truth)*
the inbreeding the true genotypes show against the cohort's pooled frequency (`F_IT`); *today* the
fitted homozygote excess; *vs ancestry* the excess against each sample's own frequency (§6), a
reference; *windowed* the windowed estimator's autozygous share and `F_naz`, and how many samples its
reliability rule sent back to today's coefficient.

### 3.1 `F_ST` 0.25, 48 samples, 10x

| class | n | autozygous (truth) | vs pooled (truth) | today | vs ancestry | windowed autozygous | `F_naz` | fallback |
|---|---|---|---|---|---|---|---|---|
| admixed | 3 | 0.00 | −0.01 to 0.05 | 0.00 to 0.10 | 0.00 to 0.01 | 0.00 | 0.02 to 0.12 | 0 |
| contaminated | 5 | 0.54 to 1.00 | 0.60 to 1.00 | 0.46 to 0.96 | 0.36 to 0.98 | 0.54 to 1.00 | 0.20 to 0.99 | 0 |
| inbred | 22 | 0.75 to 1.00 | 0.79 to 1.00 | 0.77 to 1.00 | 0.72 to 1.00 | 0.75 to 0.99 | 0.14 to 0.99 | 0 |
| outbred | 18 | 0.00 | 0.12 to 0.22 | 0.07 to 0.26 | 0.00 to 0.03 | 0.00 to 0.01 | 0.13 to 0.29 | 0 |

By group, outbred samples today: A (24 samples) 0.07 to 0.17, B (16) 0.17 to 0.20, C (10) 0.17 to
0.26. At 10 samples, 10x: outbred 0.16 to 0.28 today (truth against pooled 0.14 to 0.17), windowed
autozygous 0.00, `F_naz` 0.20 to 0.34.

### 3.2 `F_ST` 0, 48 samples, 10x

| class | n | autozygous (truth) | vs pooled (truth) | today | windowed autozygous | `F_naz` |
|---|---|---|---|---|---|---|
| admixed | 3 | 0.00 | −0.04 to −0.02 | 0.00 | 0.00 | 0.03 to 0.05 |
| contaminated | 5 | 1.00 | 1.00 | 0.81 to 0.97 | 1.00 | 0.99 |
| inbred | 22 | 0.21 to 1.00 | 0.22 to 1.00 | 0.22 to 1.00 | 0.21 to 0.99 | 0.03 to 0.99 |
| outbred | 18 | 0.00 | −0.03 to 0.03 | 0.00 to 0.03 | 0.00 to 0.01 | 0.02 to 0.07 |

At 10 samples, 10x: outbred 0.00 to 0.04 today (truth against pooled −0.02 to 0.00), windowed
autozygous 0.00, `F_naz` 0.10 to 0.12; the one contaminated library fitted, at 0.05, came back at
0.052 (the other was refused).

Contaminated lines are fitted low (0.81 to 0.97 for 1.00) in every cohort: the contaminant's reads
look like heterozygotes to the joint fit.

### 3.3 Donor cohort, 38 and 10 samples

Truth: inbred 0.97; outbred 0; `ihb` about 0.85 (0.97 outside blocks covering 0.12 to 0.17 of the
stretch); `mos` about 0.56 (0.97 outside heterozygous tiles covering 0.43).

| cohort | depth | class | n | today | vs ancestry | windowed autozygous | `F_naz` | fallback |
|---|---|---|---|---|---|---|---|---|
| 38 | 10x | outbred | 3 | 0.77 to 0.79 | 0.23 to 0.31 | 0.38 to 0.41 | 0.71 to 0.76 | 3 |
| 38 | 10x | inbred, het blocks | 3 | 0.28 to 0.45 | 0.02 to 0.09 | 0.83 to 0.88 | 0.00 | 0 |
| 38 | 10x | mixed blocks | 5 | 0.00 to 0.31 | 0.00 to 0.27 | 0.57 to 0.85 | 0.00 | 1 |
| 38 | 10x | F1 hybrid | 3 | 0.00 to 0.24 | 0.00 | 0.33 to 0.47 | 0.00 | 3 |
| 38 | 10x | inbred | 12 | 1.00 | 1.00 | 1.00 | 0.00 to 0.99 | 0 |
| 38 | 3x | outbred | 3 | 0.76 to 0.79 | 0.21 to 0.34 | 0.45 to 0.52 | 0.53 to 0.62 | 3 |
| 38 | 3x | inbred, het blocks | 3 | 0.31 to 0.47 | 0.03 to 0.12 | 0.83 to 0.88 | 0.00 | 0 |
| 10 | 10x | outbred | 2 | 0.81 to 0.82 | 0.36 to 0.39 | 0.63 to 0.65 | 0.34 to 0.41 | 2 |
| 10 | 3x | outbred | 2 | 0.79 to 0.80 | 0.35 to 0.41 | 0.51 to 0.58 | 0.42 to 0.51 | 2 |

The `mos` samples whose second chromosome is another inbred line (`mos01`, `mos02`) read 0.83 to 0.85
autozygous in the windowed estimator: two lines of one cohort share most alleles, so their tiles look
homozygous; the truth there is not autozygosity but it is not heterozygosity either.

## 4. Contamination against the truth

Today's fraction, then the same fit with the sample's own genotype drawn with its excess against its
own ancestry, with the contaminant drawn as inbred (its batch's mean excess), and both. All from one
fit, logged by the measurement switch; *today* is also the parameters file's value.

### 4.1 Structured cohorts, 10x

| cohort | sample | contaminant | planted | today | own excess vs ancestry | contaminant inbred | both |
|---|---|---|---|---|---|---|---|
| `F_ST` 0.25, 48 | conA1 | inbred line of C | 0.02 | 0.0207 | 0.0211 | 0.0207 | 0.0211 |
| | conA2 | inbred line of A (own group) | 0.05 | 0.0356 | 0.0359 | 0.0357 | 0.0360 |
| | conB1 | inbred line of A | 0.02 | 0.0212 | 0.0217 | 0.0212 | 0.0217 |
| | conB2 | outbred sample of B (own group) | 0.05 | 0.0344 | 0.0323 | 0.0349 | 0.0326 |
| | conC1 | inbred line of A | 0.03 | 0.0301 | 0.0307 | 0.0301 | 0.0306 |
| `F_ST` 0.25, 10 | conA1 | | 0.02 | 0.0215 | 0.0217 | 0.0215 | 0.0217 |
| | conB2 | | 0.05 | 0.0319 | 0.0284 | 0.0321 | 0.0285 |
| `F_ST` 0, 48 | conA1 | | 0.02 | 0.0191 | (no axis) | 0.0191 | |
| | conA2 | | 0.05 | 0.0451 | | 0.0452 | |
| | conB1 | | 0.02 | 0.0197 | | 0.0197 | |
| | conB2 | | 0.05 | 0.0492 | | 0.0486 | |
| | conC1 | | 0.03 | 0.0247 | | 0.0247 | |

Clean samples: 0 of 43 above 0.005 in each 48-sample cohort; 0 of 8 at 10 samples (4 refused for
supplying most of their own fitted frequency). **A contaminant from the sample's own group is a
relative, and the per-sample frequency already expects much of what it brings**: the fraction is a
third low at `F_ST` 0.25 and right at `F_ST` 0.

### 4.2 Donor cohort

| cohort | depth | sample | planted | today | own excess vs ancestry | contaminant inbred | both |
|---|---|---|---|---|---|---|---|
| 38 | 10x | con005a / b | 0.005 | 0.0000 / 0.0036 | 0.0000 / 0.0034 | 0.0000 / 0.0037 | 0.0000 / 0.0035 |
| | | con02a / b | 0.02 | 0.0321 / 0.0300 | 0.0320 / 0.0294 | 0.0311 / 0.0295 | 0.0311 / 0.0290 |
| | | con06a / b | 0.06 | 0.0889 / 0.0907 | 0.0851 / 0.0875 | 0.0812 / 0.0824 | 0.0793 / 0.0811 |
| 38 | 3x | con02a / b | 0.02 | 0.0181 / 0.0190 | 0.0111 / 0.0121 | 0.0176 / 0.0185 | 0.0108 / 0.0118 |
| | | con06a / b | 0.06 | 0.0527 / 0.0539 | 0.0304 / 0.0314 | 0.0510 / 0.0520 | 0.0294 / 0.0302 |
| 10 | 10x | con02a | 0.02 | 0.1151 | 0.1129 | 0.0924 | 0.0966 |
| | | con06a | 0.06 | 0.0887 | 0.0843 | 0.0811 | 0.0796 |
| 10 | 3x | con02a | 0.02 | 0.0091 | 0.0000 | 0.0090 | 0.0000 |
| | | con06a | 0.06 | 0.0397 | 0.0134 | 0.0389 | 0.0130 |

Clean samples: 0 of 32 above 0.005 at 38 samples (1 refused). **At 10 samples, 10x, the two outbred
samples come back contaminated: `out01` 0.0077 and `out02` 0.0070 today, 0 with their own genotypes
drawn at their excess against their own ancestry** (0.36 to 0.39 instead of 0.81 and 0.82). The
other clean samples are refused (5, for supplying more than half of their own fitted frequency) or at
0. At 3x the same two are at 0 in both arms.

- **The 10x overestimate is not structure and not the contaminant's inbreeding.** The stray-reads
  report suspected that drawing the contaminant with no inbreeding, while the planted one is an inbred
  line, pushes the fraction up. Drawing it with its batch's mean excess (about 0.8 here) lowers 0.089
  to 0.081: a tenth of the excess of 0.03, not the cause.
- **At 3x, a lower own coefficient costs the fraction.** With the sample's excess against its own
  ancestry (0.21 for `con06a` against 0.56 today), more of the contaminant's reads are read as the
  sample's own heterozygotes: 0.053 becomes 0.030.
- **At 10 samples, 10x, `con02a` (0.02) came back at 0.115**, nearly six times the truth. One case;
  not traced.

## 5. One sample

Donor cohort, `out01` and `inb01`, alone, at 10x and 3x, switch off and on: four pairs of fits. In
every pair the parameters files are identical apart from comments. The sample is scored as an
outcrosser (no coefficient fitted: "nobody said how inbred this sample is"), whatever its truth (0 for
`out01`, 0.97 for `inb01`), which is today's behaviour at one sample. Contamination is not estimated:
a sequencing batch of one is refused, so no batch was declared. The switch logs that it kept the
pooled excess ("too few samples to place anyone in the cohort"). One sample is therefore unchanged.

## 6. The measurement switch (not a design; written before the owner deferred the work)

`PVC_POP_STRUCTURE=on` measures each sample's homozygote excess against the contamination fit's
per-sample frequencies (each sample's frequency at a marker read off a line through its coordinates
on the cohort's axes of variation), offers it to calling as the coefficient, uses it in the
contamination fit, and logs the contamination fraction under the four combinations of §4. Three
additions to the contamination fit's model: axes are kept only where their eigenvalue in the samples'
similarity matrix, with each sample's self-similarity set to zero, stands 1.5 times above Wigner's
noise edge; the expected allele copies are recomputed twice against each sample's own frequency; a
sample supplying more than half of its own fitted frequency keeps its pooled excess. Code:
`src/parameter_estimation/joint/contamination/ancestry_excess.rs`, two unit tests (two diverged
groups: outbred samples below 0.06, inbred above 0.85; no structure: every sample keeps its pooled
excess).

**Axes kept** (eigenvalue against noise edge):

| cohort | axes | largest eigenvalues / edge |
|---|---|---|
| `F_ST` 0, 48, 10x | 0 | 2,219, 1,968 / 1,957 (×1.5 = 2,936) |
| `F_ST` 0.25, 48, 10x | 2 | 37,972, 25,007, 567 / 1,979 |
| `F_ST` 0.25, 10, 10x | 2 | 6,938, 3,864, 132 / 785 |
| donor, 38, 10x | 4 (the cap) | 287,983 … 67,389 / 4,169 |
| donor, 10, 10x | 3 | 13,642, 4,007, 2,870 / 766 |
| `F_ST` 0, 10, 10x | **2 (false)** | 1,614, 1,343, 1,137 / 760 |

At `F_ST` 0 and 48 samples no axis is kept, so every sample keeps today's coefficient and the calls
are identical to today's (§1's table). At `F_ST` 0.25 it finds the two axes three groups span. **At
`F_ST` 0 and ten samples it keeps two axes that are not structure** (eigenvalues 2.1 and 1.8 times the
edge): the Wigner edge is an asymptotic one, and with ten samples, two of them contaminated, it is too
low. The coefficients hardly move there (outbred 0.00 to 0.03 against 0.00 to 0.04 today), but a
small cohort needs a stricter test — a permutation null, or the Tracy–Widom distribution of the
largest eigenvalue — before either family of §7 is built on it.

**What it does not do:** in the donor cohort the outbred samples' coefficient falls from 0.78 to
0.23–0.31, not to 0, because four axes cannot place every tile's donor carriers. And with calling
still on pooled frequencies, lowering the coefficient adds one false heterozygote for every two or
three true ones it finds (§1). **Cost:** the measurement added no measurable time to a 38-sample fit at 10x
(375 s with it, 386 s without, on a laptop at load 40 to 100).

## 7. Two solution families for later

Both start from a principal-component analysis of each sample's expected allele copies at biallelic
sites read from the psps; details and their behaviour across the input range are in
[`population_structure_prior.md`](../ng/spec/population_structure_prior.md) §2.

1. **Groups (the owner's proposal): cluster the samples on the leading axes into genetic groups, one
   allele-frequency prior per group.** Simple to state and to store in calling (one count vector per
   group). **Admixed samples** belong to no group: assigned to one, they carry the other group's
   alleles at half their copies where the groups differ, read as rare there, so their excess goes
   negative and their calls of those alleles are penalised. Soft membership (a mixture of the groups'
   frequencies weighted by ancestry proportions, `ADMIXTURE`'s model) handles them and turns this
   family into the next one. Small groups need shrinkage towards the pooled frequency: estimating
   frequencies within groups of twelve added about 0.015 to every contamination fraction
   (`contamination_grain_decomposition_2026-08-20.md`).
2. **Continuous (what the contamination fit already runs): each sample's frequency at a site is a
   line in its coordinates on the axes, fitted from every sample** (`PCAngsd`, `verifyBamID2`).
   **Admixed samples** sit between their sources on the axes and get an intermediate frequency at
   every site, with no threshold. No group is ever small; the risk moves to a sample alone at the
   end of an axis (its frequency is its own echo), which the contamination fit already measures as
   leverage. It needs a rule for how many axes (four is too many at ten samples; §6's noise edge is
   one), and in calling a line per locus fitted inside the calling loop.

**Either way the frequency has to change everywhere it is used, together**: the coefficient (the
excess becomes `F_IS`), calling's prior (or `F_IS` over-predicts heterozygotes where groups differ, as
§1's false heterozygotes show), contamination (already per-sample for the sample's own genotype), and
the windowed estimator's emissions (whose `F_naz` absorbs structure, §3).

## 8. What was not run, and open problems

- **`F_ST` 0.05** was simulated (reads and BAMs exist) but not fitted; **30x** was not fitted for any
  cohort; **`F_ST` 0.25 at 3x** was still running when this was written. The laptop ran at load 40 to 100 and a 48-sample fit took 20 to 45 minutes, and the owner
  asked to stop. The runs left are listed in §9's commands.
- **tomato1, tomato2 and HG002** were not run (the owner narrowed the work to the simulations).
  `benchmarks/pop_structure_sim/real_data.sh` holds the commands.
- **The donor cohort's contamination overestimate at 10x** (0.089 for 0.06; 0.115 for 0.02 at ten
  samples) has two causes ruled out here and none found.
- **Contamination from a relative is underestimated by about a third** at `F_ST` 0.25.

## 9. Files and commands

- `benchmarks/pop_structure_sim/simulate.py`: the structured cohort (`plan <ref> <out> <seed> <F_ST>`,
  `reads`, `samples`).
- `donor_cohort_simulate.py`: the stray-reads cohort's simulator (branch `stray-reads`), for its
  sample names.
- `run.sh`, `queue.sh`: plan, reads, thinning, catalog, psps, fits, calls, the windowed estimator,
  single samples.
- `score.py`, `genotypes.py`, `fitted.py`, `report_tables.py`, `donor_tiles.py`: scoring and tables.
- `real_data.sh`: the tomato and HG002 fits, not run.
- Runs (not committed): `tmp/sim/fst025`, `tmp/sim/fst005`, `tmp/sim/fst0` and `tmp/donor` in this
  worktree (`runs/<depth>/<cohort>/`).

```text
SEED=7 run.sh tmp/sim/fst025 none plan 0.25; run.sh tmp/sim/fst025 none reads; run.sh ... ladder
queue.sh tmp/sim/fst025 <pvc> <windowed pvc> outA01,inbA01 "10x 3x 30x"
score_all.sh tmp/sim/fst025
uv run --no-project python report_tables.py tmp/sim/fst025 tmp/sim/fst0 tmp/donor
```
