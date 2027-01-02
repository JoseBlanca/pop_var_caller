# The read-error model, steps 1 and 2: the arithmetic multiplier and the second class of site (2026-12-06)

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. See [`todo.md`](../todo.md), topic 2.

*Branch `error-model` from `candidate-main` (`eca1d428`). Both steps are built, tested and committed;
nothing is merged or pushed. Measured on the laptop at 4 threads a run: HG002 chromosome 20 (one
human sample) at about 3, 10 and 30 reads a position with parameters estimated, scored by vcfeval
against GIAB v4.2.1 with the genotype required to match; the tomato inputs of the output-check gate
(63 accessions over 80 regions at full depth and thinned to about 3x, and one sample at about 3x),
which have no truth; and a simulated sample whose base qualities are exact. Every figure below
names its data, depth and sample count. Step 3, refitting the strand and base-quality penalties, is
not started.*

## 1. Answer

**Step 1 alone does what the verification predicted, and is not usable alone.** The multiplier on
each read's reported error falls about tenfold (HG002: 6.04 to 0.50 at 30x, 5.96 to 0.50 at 10x,
4.41 to 0.37 at 3x; 63 tomato accessions at 3x: median 6.53 to 0.98). False SNPs then rise
fourfold at 10x (820 to 3,531) and 3.7-fold at 30x (138 to 516). At the same number of false SNPs as
candidate-main it misses 358 more SNPs at 10x and 222 more at 30x, and 113 fewer at 3x.

**Step 2 recovers 10x and 3x but not 30x.** Scoring each locus as the mixture of the fit's two
classes of site, at equal false SNPs against candidate-main:

| HG002 chr20, one sample | SNPs missed / false, candidate-main | step 1 | step 2 | missed at candidate-main's false count: step 1 / step 2 |
|---|---|---|---|---|
| 30x | 547 / 138 | 421 / 516 | 574 / 181 | 769 / **625 (+78)** |
| 10x | 4,527 / 820 | 3,997 / 3,531 | 4,151 / 1,259 | 4,885 / **4,529 (+2)** |
| 3x | 37,919 / 4,686 | 37,625 / 5,954 | 37,664 / 4,842 | 37,806 / **37,723 (−196)** |

Indels move by at most 13 missed and 7 false at any depth (§3.1). These agree with the PVC_MIX
prototype and with the multiplier-check branch's own measurement (+8, −197, +80).

**The 30x loss is a named open problem, and the penalties are where it sits.** Of the 50 SNPs
candidate-main finds at 30x and step 2 misses, 37 are true heterozygotes with 6 to 15 variant reads
removed by the site-quality cut (QUAL below 1). The three penalties subtract the same Phred in both
arms at every one of them; what changes is the quality before them, which step 2 lowers by a median
of 14.7 Phred (84.5 to 66.1, 49 sites), and the penalties — median 58 Phred, mostly the strand test
and the low-base-quality test — then take it below 1. Candidate-main kept these calls by a median
margin of 10.5 Phred. Step 2's noisy class already discounts a site where several reads repeat one
error, and the strand and low-base-quality tests discount the same sites again (§5). That is step 3.

**On tomato (63 accessions at about 3x), the two steps together change 12,266 genotypes. Per
genotype, they move calls toward heterozygous 11 times as often inside the owner's heterozygous
blocks as inside his homozygous ones (11.9 against 1.1 in 1,000) — but inside homozygous blocks
the movement is still toward heterozygous, not away (1,908 toward, 16 away), so the block check
the cross-review asked for is passed only in rate, not in direction (§4).** Step 2's own effect on
top of step 1 is in the expected direction: it removes 814 heterozygous calls, 2.0 in 100 of those
outside the blocks and 1.9 in 100 inside homozygous blocks against 0.4 in 100 inside heterozygous
blocks. The full-depth cohort's runs had not finished when this was written.

**A simulated sample with no clustered errors is not harmed.** The fit splits it into two classes
anyway (38 in 100 positions, at 1.5 times the ordinary rate — a fit defect, reported by the
multiplier-check branch), and the resulting mixture is mild: 1,500 true heterozygotes at 30x,
candidate-main misses 2, step 1 none, step 2 one; no build makes a false call (§3.3).

**Cost.** The walk retires within ±1% of the instructions it did (HG002 30x +1.0%, 3x −0.5%;
63 accessions at 3x −0.3%), peak memory moves by at most 4 MB, and a psp grows by 729 bytes a read
group (the histogram's 94 counters). Calling with the mixture retires 0.3% to 2% more instructions
than step 1 alone at 10x and 30x, peak memory within 9 MB (§6).

## 2. What was built

### 2.1 Step 1: the arithmetic denominator (commits `a6d373dc`, `f4ac83c6`, `c3462773`, `ce42e635`)

The multiplier is `fitted ordinary error rate ÷ arithmetic mean of 10^(−BQ/10)` over the reads the
fitted rate counts (`multiplier_verification_2026-12-06.md`).

- **Counted in the walk.** At each position a region owns, every read showing a base there adds its
  raw base quality to its read group's histogram — 94 integer counters, Phred 0 to 93 — before the
  mate-overlap rule rewrites an overlapping pair's qualities and before the depth cap. Both walk
  paths count: the general path before its mate rule, the scalar path for an ordinary column once
  it has emitted. Positions outside the region (the halo a region walks past its end) are not
  counted, so no position is counted twice; satellites handed to the ordinary path by
  `--call-satellites` are left out, as the census already leaves out their loci.
- **Carried in the census** (census format 6), merged exactly in any shard order, in place of the
  old fixed-point sum of log minted errors. **psp format 1.4**; a 1.3 psp is refused with the reason.
- **Read by the fit**: `ReadGroupCalibration::from_fitted_rate` divides by the histogram's
  arithmetic mean. The type lives in `src/reported_base_qualities.rs`, so that the walk does not
  depend on the fit (a module cycle the architecture test refuses).
- **Spec**: `read_likelihoods.md` §3.2 amended, dated, pointing to the verification report;
  `calling_prerequisites.md`'s accumulator step marked superseded.
- **Tests**: the histogram's arithmetic and order-independence; both mates counted at their own
  quality and a left-out stretch counting nothing in the walk; a whole psp's census counting each
  ordinary read-position once; the calibration identities restated for the arithmetic mean; the
  multiplier-check branch's test (cherry-picked from `b669eb6f`) with its assertion flipped — reads
  with exact qualities now get the likelihood's best multiplier, within 0.004 of one.

### 2.2 Step 2: the second class of site in calling (commit `4eab2d7b`)

The fit models a position as ordinary or noisy: one cohort-wide share `w` of noisy positions and,
per read group, an ordinary and a noisy error rate (`parameter_prepass_generic.md` §2.1).

- **Each sample's genotype row** is `log[(1 − w)·exp(row_ordinary) + w·exp(row_noisy)]`. The noisy
  row charges each read `min(noisy multiplier × ε̄, ½)`; the noisy multiplier is the read group's
  ordinary multiplier times its ratio of noisy to ordinary rate. Indel errors stay at the minted
  error in both classes, and partial reads are scored once, at the ordinary charge. Without a
  noisy class the row is built exactly as before, to the bit (tested).
- **The mixture is per sample.** The fit's class belongs to the position and is shared by every
  sample; mixing inside each sample's row treats it as independent per sample, which keeps the
  genotype model factored by sample. At one sample the two are the same.
- **What gets no fitted class** — the decision the task asked for, in `read_likelihoods.md` §3.3's
  amendment:

  | case | charged |
  |---|---|
  | `--defaults`, or a run that fitted nothing | no second class: every locus ordinary, as before |
  | a fit whose share is not strictly between 0 and 1, or that measured no read group | no second class |
  | a read group the fit measured | its own ratio, warrant `fitted_here` |
  | a read group the fit did not measure | the median ratio of the measured ones on its own multiplier, `borrowed` |
  | a read group whose noisy rate came out below its ordinary rate | a ratio of one |

  One sample gets a class whenever the fit produces one, which it does from one census (one
  tomato sample at 3x: 2.6 in 100 positions at 13.8 times the ordinary rate). The class is not
  built from depth, so it does not need many reads a position; at 300 reads it does not saturate,
  because tens of variant reads are far more than a noisy rate of a few in a hundred explains.
- **Parameters file format 11**: `base_quality_calibration.noisy_site_share` and each row's
  `noisy_site_multiplier`, both or neither, validated. **A format-10 file still reads, and a
  calling run refuses it when any multiplier in it is `fitted_here` or `borrowed`**, because those
  divided by the geometric mean and would charge every read about ten times its error under this
  build; `defaulted` and `supplied` multipliers pass. `parameters_file.md` §3.3 amended.
- **Tests**: the mixture against a hand-computed two-class row; the per-read-group derivation (own
  ratio, ratio floored at one, borrowed median, no class without a measured read group or a usable
  share); the new keys' validation; the format-10 refusal.

**Between the two commits** the build writes format-10 files carrying arithmetic multipliers, which
the step-2 build then refuses as old. Steps 1 and 2 are meant to land together.

## 3. HG002 chromosome 20

One sample (`HG002.30x.seed42.bam`, novoalign; the 10x and 3x files are it thinned to a third and a
tenth), `--call-satellites`, parameters estimated by each build from its own psps. vcfeval inside
GIAB v4.2.1's confident regions, genotype must match, every written call.

### 3.1 Missed and false, SNPs and indels

| depth | arm | multiplier | noisy share, ratio | SNPs missed / false | indels missed / false |
|---|---|---|---|---|---|
| 30x | candidate-main | 6.04 | — | 547 / 138 | 150 / 87 |
| 30x | step 1 | 0.50 | — | 421 / 516 | 148 / 94 |
| 30x | step 2 | 0.50 | 1.22 in 100, 32.4 | 574 / 181 | 150 / 89 |
| 10x | candidate-main | 5.96 | — | 4,527 / 820 | 1,488 / 549 |
| 10x | step 1 | 0.50 | — | 3,997 / 3,531 | 1,475 / 553 |
| 10x | step 2 | 0.50 | 1.28 in 100, 30.4 | 4,151 / 1,259 | 1,480 / 546 |
| 3x | candidate-main | 4.41 | — | 37,919 / 4,686 | 6,811 / 925 |
| 3x | step 1 | 0.37 | — | 37,625 / 5,954 | 6,805 / 924 |
| 3x | step 2 | 0.37 | 3.75 in 100, 22.9 | 37,664 / 4,842 | 6,806 / 924 |

### 3.2 At equal false calls

Read off vcfeval's quality curve: each arm's missed calls at the largest threshold whose false
count does not exceed candidate-main's total.

| depth | SNPs: candidate-main | step 1 | step 2 | indels: candidate-main | step 1 | step 2 |
|---|---|---|---|---|---|---|
| 30x (138 false SNPs, 87 false indels) | 547 | 769 | 625 | 150 | 160 | 152 |
| 10x (820, 549) | 4,527 | 4,885 | 4,529 | 1,488 | 1,506 | 1,480 |
| 3x (4,686, 925) | 37,919 | 37,806 | 37,723 | 6,811 | 6,805 | 6,806 |

**Where to look:** the step-2 column against candidate-main's. At 10x it is level (+2), at 3x it
misses 196 fewer SNPs, and at 30x it misses 78 more.

**Genotype errors at shared SNP sites** (a truth heterozygote called `1/1` is a false negative and a
false positive at one position):

| depth | truth het called `1/1`: candidate-main / step 1 / step 2 | truth `1/1` called het: candidate-main / step 1 / step 2 |
|---|---|---|
| 30x | 3 / 1 / 2 | 31 / 50 / 39 |
| 10x | 469 / 422 / 422 | 50 / 93 / 88 |
| 3x | 4,070 / 4,123 / 4,117 | 220 / 73 / 62 |

At 10x step 2 recovers 47 heterozygotes and calls 38 more homozygotes heterozygous — the
cross-review's no-go condition ("homozygotes called heterozygous rise faster than heterozygotes are
recovered") is not met, narrowly. At 30x it recovers 1 and adds 8, which does meet it, on few sites.
At 3x the trade runs the other way: 47 more heterozygotes called `1/1`, 158 fewer homozygotes
called heterozygous. The homozygotes called heterozygous come from step 1: a reference read, now
charged its real error, outweighs one or two variant reads less often.

### 3.3 The simulated sample with exact qualities

The multiplier-check branch's sample A: a random 3 Mb genome, 1,500 heterozygous SNPs, 30x of
2 × 150 reads whose qualities are exact (Phred 20, 35, 40) and with no clustered errors, so the
right multiplier is one and no position is noisy.

| arm | multiplier | noisy share, multiplier at a noisy site | truth SNPs missed | false calls | false at GQ ≥ 20 |
|---|---|---|---|---|---|
| candidate-main | 4.20 | — | 2 | 0 | 0 |
| step 1 | 0.84 | — | 0 | 0 | 0 |
| step 2 | 0.84 | 38 in 100, 1.26 | 1 | 0 | 0 |

The fit puts 38 in 100 positions in a noisy class at 1.5 times the ordinary rate on a sample that
has none, and its ordinary rate comes out 17% below the truth (0.96 against 1.16 per thousand), as
the multiplier-check branch reported. **Step 2 inherits that**: here the class is so close to the
ordinary one that it changes almost nothing, and a sample that clean at 30x is easy whatever the
model. What it does on a shallow clean sample has not been measured.

## 4. Tomato

No truth. Genotypes compared at records both call sets write; each changed genotype is placed by the
sample's state in the owner's introgression blocks (`tmp/introgressions/work/blocks.tsv`, 100 kb
resolution; 54 of the 63 accessions are listed).

### 4.1 63 accessions thinned to about 3x, 80 regions

Fitted multipliers: candidate-main median 6.53 (2.04 to 12.02), steps 1 and 2 median 0.98 (0.21 to
1.86); noisy share 1.97 in 100.

| | records written | changed genotypes at shared records | largest classes |
|---|---|---|---|
| candidate-main → step 1 | 162,201 → 166,077 | 12,994 | `0/0`→`1/1` 5,321; `0/0`→`0/1` 4,334; `1/1`→`0/1` 3,135 |
| candidate-main → step 2 | 162,201 → 165,215 | 12,266 | `0/0`→`1/1` 5,258; `0/0`→`0/1` 3,925; `1/1`→`0/1` 2,875 |
| step 1 → step 2 | 166,077 → 165,215 | 944 | `0/1`→`0/0` 528; `0/1`→`1/1` 286; `1/1`→`0/0` 122 |

**By block state, candidate-main → step 2:**

| state | genotypes | toward het | away from het | between non-het | het calls before → after | toward het per 1,000 genotypes |
|---|---|---|---|---|---|---|
| heterozygous block | 86,905 | 1,030 | 2 | 35 | 18,287 → 19,315 | 11.9 |
| mixed block | 43,340 | 439 | 5 | 88 | 5,252 → 5,686 | 10.1 |
| homozygous block | 1,706,169 | 1,908 | 16 | 3,071 | 7,535 → 9,427 | 1.1 |
| outside blocks | 7,711,969 | 3,225 | 14 | 2,152 | 19,971 → 23,182 | 0.4 |

**Where to look:** the last column says heterozygous blocks gain heterozygous calls ten times as
fast per genotype as homozygous blocks — the expected ranking. The "away from het" column says
nothing moves away from heterozygous inside homozygous blocks: their heterozygous calls grow by 25
in 100 (7,535 to 9,427), faster in proportion than inside heterozygous blocks (6 in 100). Most of
that is step 1 (the corrected multiplier makes one or two variant reads enough for a
heterozygote). Step 2 alone (step 1 → step 2) only removes heterozygous calls: 199 inside
homozygous blocks (1.9 in 100 of their heterozygous calls), 486 outside (2.0 in 100), 83 inside
heterozygous blocks (0.4 in 100) — the expected direction.

### 4.2 One sample at about 3x (SRR7279529, 4 regions)

Multiplier 3.41 → 0.34; noisy share 2.6 in 100 at 13.8 times. Both steps write the same 242
records plus 5, and change no genotype at the shared ones; only QUAL moves.

### 4.3 63 accessions at full depth

*Filled in by the coordinator after the runs finished (2026-12-06, `tomcmp.py`, candidate-main
against step 2).*

**The wrong direction inside homozygous blocks is larger at full depth than at 3x.** Records go
from 180,105 to 182,657; 9,985 genotypes change at shared records: `1/1`→`0/1` 4,647, `0/0`→`0/1`
3,700, `0/0`→`1/1` 1,513, and fewer than 60 of each other kind.

| block state | genotypes | toward het | away from het | het calls before → after | toward het per 1,000 |
|---|---|---|---|---|---|
| heterozygous | 97,074 | 337 | 2 | 27,339 → 27,674 (+1%) | 3.5 |
| mixed | 49,004 | 234 | 2 | 8,678 → 8,910 | 4.8 |
| homozygous | 1,900,183 | 3,232 | 8 | **14,756 → 17,980 (+22%)** | 1.7 |
| outside any block | 8,561,349 | 4,253 | 46 | 37,837 → 42,044 (+11%) | 0.5 |

Per genotype the rate is still highest inside heterozygous blocks, but in counts most new
heterozygous calls land where the owner's blocks say the plant is homozygous: 3,232 there against
337 inside heterozygous blocks. Combined with §4.1, the step-1 correction makes stray variant reads
win heterozygous calls in inbred tomato at every depth; step 2 does not undo it.

## 5. The 30x shortfall: what is seen

At 30x, 50 SNPs candidate-main finds are missed by step 2:

| what step 2 wrote there (every site written, `--min-site-quality 0`) | sites |
|---|---|
| a heterozygote whose QUAL fell below 1 after the penalties; largest penalty the strand test | 23 |
| the same, largest the low-base-quality test | 11 |
| the same, largest the allele-balance test | 3 |
| truth `1/1` called `0/1` (1 to 4 reference reads against 7 to 16 variant reads) | 6 |
| a heterozygote written, at a phased neighbour vcfeval scores apart | 4 |
| no record | 3 |

At the 49 sites with a record in both arms (from `--explain-loci`, which prints the quality before
the penalties):

- **the penalties are identical in both arms** at all 39 heterozygotes cut, because they are
  computed from the reads' strand, position and base-quality counts and not from the model;
- **the quality before the penalties is a median 14.7 Phred lower in step 2** (84.5 against 66.1;
  quartiles 10.1 and 26.5; range 1.9 to 56.7). These are heterozygotes on 6 to 15 variant reads,
  and under the noisy class those reads are a plausible repeated error under `0/0`, which costs the
  heterozygote quality;
- **candidate-main kept them by a median of 10.5 Phred** after penalties of a median 58.

So the noisy class and the strand and low-base-quality tests now discount the same sites twice:
each says "these variant reads may be an artefact", one in the likelihood and one after it. Step 3
— refitting those two penalties against a model that already has the noisy class — is where this
belongs. Nothing here says by how much they should shrink.

## 6. Cost

Instructions retired are the comparable measure; wall times were taken on a laptop shared with other
agents.

| run | candidate-main | steps 1 and 2 |
|---|---|---|
| generate-psps, HG002 30x / 10x / 3x | 3,150 / 1,322 / 745 billion instructions | 3,182 / 1,328 / 741 (+1.0%, +0.5%, −0.5%) |
| generate-psps, 63 accessions at 3x | 4,519 billion | 4,507 (−0.3%) |
| peak memory, generate-psps | 280 / 263 / 252 MB (HG002 30x / 10x / 3x) | 284 / 261 / 258 MB |
| psp size, HG002 30x | 663,635,501 bytes | 663,636,230 (+729 bytes, one read group) |
| call-from-psps, HG002 30x / 10x / 3x | 346 / 282 / 220 billion | step 1: 340 / 283 / 223; step 2: 347 / 283 / 214 |
| peak memory, call-from-psps | 149 / 140 / 140 MB | step 2: 146 / 145 / 149 MB |

estimate-parameters is unchanged apart from the histogram's mean: the fit is the same.

## 7. Open, for the owner

1. **The 30x shortfall (§5)** — step 3, as planned.
2. **`--defaults` gets no second class.** It still charges the stated multiplier of 2.0, chosen on
   the old model. A stated default class (for example the HG002 and tomato fits: 1 to 4 in 100
   positions at 7 to 32 times) would be a new stated constant; not built.
3. **The fit splits a clean sample into two classes** (§3.3). Step 2 makes that defect reach calling;
   on the one clean sample measured it did no harm.
4. **The mixture is per sample** where the fit's class is per position for the whole cohort (§2.2).
   A cohort-level class would need the class inside the cohort's site model.
5. **`doc/user/methods.md`** still says the claimed rate is a geometric mean of the minted error. It
   is the owner's text, so it is left for the owner.

## 8. Reproduce

Scripts under the worktree's `tmp/`: `run.sh` (one stage of one case with one build), `score.sh`
(vcfeval on HG002), `roc_at.py` (missed at another arm's false count), `gtclass.py` (genotype
errors at shared sites), `diag30.py` (sites one arm finds and another misses, with penalties),
`synth_score.py` (the simulated sample), `tomcmp.py` (tomato genotype changes by block state).
Builds: `tmp/bin/pvc_base` (candidate-main `eca1d428`), `pvc_s1` (`f4ac83c6`), `pvc_s2`
(`4eab2d7b`). Inputs: `tmp/in/` (hard links to the HG002 BAMs, the GIAB files and catalogs used by
the model-layer1 analysis, the thinned tomato BAMs, and the simulated sample).
