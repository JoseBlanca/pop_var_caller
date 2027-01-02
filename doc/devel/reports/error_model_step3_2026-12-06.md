# The read-error model, step 3: the audit's two changes, the noisy class decided by the cohort, and what is left of the 30x gap (2026-12-06)

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. See [`todo.md`](../todo.md), topic 2.

*Branch `error-model`, fast-forwarded to `model-audit` (`13fd4a81`) and continued: `43f0ba2c` (Part 1),
`95a1279f` (per-position mixing), `d18419d6` (an undetermined class is no class), `2bbc5cbc` (doc
comments). Owner-approved on 2026-12-06; nothing is merged or pushed. Measured on the laptop at 4 threads a run. HG002
chromosome 20 is one human sample (novoalign) at about 30, 10 and 3 reads a position, with the
parameters the `error-model` branch fitted, scored by vcfeval against GIAB v4.2.1 inside its
confident regions, genotype required to match. Tomato is 63 accessions over the output-check gate's
80 regions, at full depth (about 10 reads a position) and thinned to about 3, with no truth: each
heterozygous call is placed by the sample's state in the owner's introgression blocks (100 kb
resolution, 54 of the 63 accessions listed). Every figure names its data, depth and sample count.*

**The comparison used throughout** is the `error-model` report's: on each arm's quality curve, the
SNPs it misses at the largest quality threshold whose false SNPs do not exceed candidate-main's
(`eca1d428`) — 138 false SNPs at 30x, 820 at 10x, 4,686 at 3x. "Missed at equal false" below means
that number; candidate-main's own are 547, 4,527 and 37,919.

## 1. Answer

**Part 1 — the two approved changes are committed (`43f0ba2c`) and reproduce the audit exactly.**
The low-base-quality test is off by default and indel errors are charged the scaled error again.
HG002 chromosome 20, fitted:

| | 30x | 10x | 3x |
|---|---|---|---|
| SNPs missed / false, all calls | 517 / 217 | 4,134 / 1,314 | 37,662 / 4,853 |
| **SNPs missed at equal false** (candidate-main) | **598** (547) | **4,510** (4,527) | **37,723** (37,919) |
| indels missed at equal false (candidate-main) | 146 (150) | 1,455 (1,488) | 6,765 (6,811) |

Tomato, heterozygous calls inside homozygous blocks: 19,234 at full depth and 10,173 at about 3x
(candidate-main 14,837 and 7,564); inside heterozygous blocks 27,840 and 19,544 (27,370 and 18,311).

**Part 2 — three findings, two changes kept, and the 30x gap located but not closed.**

| change, cumulative | 30x missed at equal false | 10x | 3x | tomato het calls in homozygous blocks, full / ~3x | in heterozygous blocks, full / ~3x |
|---|---|---|---|---|---|
| candidate-main | 547 | 4,527 | 37,919 | 14,837 / 7,564 | 27,370 / 18,311 |
| Part 1 (`43f0ba2c`) | 598 | 4,510 | 37,723 | 19,234 / 10,173 | 27,840 / 19,544 |
| **a. noisy class mixed per position** (kept) | 598 | 4,510 | 37,723 | **18,046 / 9,233** | 27,774 / 19,317 |
| **b. an undetermined class is no class** (kept) | 598 | 4,510 | 37,723 | 18,046 / 9,233 | 27,774 / 19,317 |
| b'. the class's share or ratio changed (not kept) | 586 at best | 4,526 or worse | 37,755 or worse | not run | not run |

- **a. Per position, the cohort decides whether a site is error-prone (kept).** One sample is
  unchanged to the byte, as it must be. In the 63 tomato accessions it removes 1,188 heterozygous
  calls inside homozygous blocks at full depth (6 in 100 of them) against 66 inside heterozygous
  blocks (2 in 1,000), and 940 against 227 at about 3x (9 in 100 against 1 in 100). On the GIAB trio
  thinned to 10x it removes 2 false SNPs and loses none; at 300x nothing moves. It costs 2 to 4 in
  100 more instructions in calling on tomato (§2).
- **b. The class's fitted strength is measured blind to base quality, but calling needs it that
  strong (not changed).** In calling's own terms — each read's reported error times a multiplier —
  the same 3 million GIAB-invariant positions at 30x hold a second class of 0.5 in 100 positions at
  4 times the ordinary rate, not 1.2 at 32; at 10x and 3x none at all. Yet charging calling that
  milder class lets the false SNPs back (514 at 30x against 217), and a sweep of share and ratio
  around the fit finds the fitted values best at 10x and 3x. The fitted class works as a guard
  against rare artefacts, not as a measurement of the bulk (§3).
- **b. The class the fit invented on uniform data is a fitting artefact of non-identification, now
  dropped (kept).** On the simulated sample with exact qualities the data gain under one
  log-likelihood unit from a second class, and the fit gives its share no standard error; a share
  not two standard errors clear of zero is now handed to no read group, and the run charges the
  share-weighted rate instead. The simulated sample's multiplier goes from 0.835 to 0.999 (truth:
  1), it misses no SNP (one before), and no real fit changes (§3.4).
- **c. The 30x gap is not lost heterozygotes losing quality; it is 79 extra low-quality false SNPs,
  most of them a base misread as the run beside it (open).** The 50 heterozygotes lost at equal
  false calls get a median QUAL of 7.2 here against 5.8 under candidate-main; they are lost because
  this build must cut at QUAL 11.6 to get down to 138 false SNPs, where candidate-main cuts at 1.3.
  What forces the higher cut is 79 false SNPs between QUAL 1 and 11.6, and **45 of them (57 in 100)
  put the base of an adjacent run of three or more into the read** — `TGGG` read as `GGGG` — against
  5 in 100 of true SNPs. The STR path already models this misread from fitted counts
  (`str_context_error_fit.md`); the SNP/indel path does not. Suppressing such calls below QUAL 30
  would bring the 30x figure to about 558, 11 from candidate-main — an upper bound, not a build (§4).

## 2. The noisy class mixed per position (commit `95a1279f`)

### 2.1 What changed, and how it fits the cohort model

Step 2 scored each sample's reads as `(1 − w)·L_ord + w·L_noisy`, sample by sample. The fit's class
belongs to the position — a site is error-prone for every read and every sample — and the fit scores
a position as `(1 − w)·Π_s L_ord(s) + w·Π_s L_noisy(s)` (`parameter_prepass_generic.md` §2.1).
Mixing inside each sample lets each sample call its own reads noisy even where the other 62 show the
position is clean, and lets a sample keep a heterozygote where every other sample shows the same
stray reads.

**The cohort model in calling stays factored by sample**, so the per-position mixture enters through
each sample's genotype row. With samples independent given the class, sample `s`'s genotype
likelihood under the per-position mixture is its own two class rows mixed at the weight the *other*
samples give the noisy class:

```text
ŵ₋ₛ = w·Π_{t≠s} M_noisy(t) / [ (1 − w)·Π_{t≠s} M_ord(t)  +  w·Π_{t≠s} M_noisy(t) ]
```

where `M_c(t)` is sample `t`'s reads' likelihood under class `c`, summed over its genotypes at a
stand-in prior (each non-reference copy 1 in 1,000; the frequency loop's own estimate does not exist
yet when rows are built). Leaving `s` out keeps its own reads from being counted twice. **At one
sample `ŵ₋ₛ` is `w`, so the row is step 2's to the bit**, and the code returns before touching it
(tested). The re-mix runs after the rows are assembled, once a locus (once a pass when contamination
is fitted), in `mix_noisy_class_by_position`; spec `read_likelihoods.md` §3.3, amended 2026-12-06.

**At a thousand samples** it is linear: one sum over each sample's genotypes per class, a
leave-one-out difference of the two totals, and three rows of `genotypes` numbers kept per sample
(the two classes and the rest of the row). **What stays approximate**: the stand-in prior, and the
site quality's fold, which multiplies the re-mixed rows, so a cohort that does not settle the class
is scored between the two classes rather than as their exact mixture. At 63 samples most positions
are settled one way.

### 2.2 Measured

**HG002, one sample:** the file the switch arm wrote is byte-identical to Part 1's at 30x, and the
committed build's are identical at 30x, 10x and 3x. The missed-at-equal-false figures are therefore
Part 1's: 598, 4,510 and 37,723.

**63 tomato accessions, heterozygous calls by block state, every PASS record:**

| depth | build | records | het in heterozygous blocks | het in mixed blocks | het in homozygous blocks | het outside any block |
|---|---|---|---|---|---|---|
| full | candidate-main | 180,100 | 27,370 | 8,697 | 14,837 | 38,073 |
| full | Part 1 | 183,255 | 27,840 | 9,041 | 19,234 | 44,063 |
| full | **per position** | 182,606 | 27,774 | 8,985 | **18,046** | 40,467 |
| ~3x | candidate-main | 162,201 | 18,311 | 5,257 | 7,564 | 20,097 |
| ~3x | Part 1 | 165,704 | 19,544 | 5,799 | 10,173 | 24,368 |
| ~3x | **per position** | 165,144 | 19,317 | 5,690 | **9,233** | 22,167 |

**Where to look:** the homozygous-block column against the heterozygous-block one. At full depth the
change removes 1,188 heterozygous calls where the owner's blocks say the plant is homozygous (6 in
100 of them) and 66 where they say it is heterozygous (2 in 1,000); at about 3x 940 (9 in 100)
against 227 (1 in 100). It closes a quarter of the gap Part 1 opened in homozygous blocks at full
depth (4,397 calls) and a third of it at 3x (2,609).

**The GIAB trio** (HG002, HG003, HG004 over the mendelian benchmark's 100 regions, 452 kb, three
samples, each scored against its own GIAB truth, genotype required to match; one fit per depth):

| depth | build | SNPs missed / false, HG002 | HG003 | HG004 | indels missed / false, each sample |
|---|---|---|---|---|---|
| ~10x (thinned to 1 in 30) | Part 1 | 8 / 5 | 11 / 6 | 5 / 5 | 3 / 2, 3 / 2, 3 / 3 |
| ~10x | per position | 8 / 4 | 11 / 5 | 5 / 5 | the same |
| ~300x | both | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |

About 500 truth variants a sample, so this is a check that nothing breaks, not a measurement of gain.

**Cost** (instructions retired by `call-from-psps`, as built after moving the per-sample sums into
the row assembly): 63 accessions at full depth 3,025 → 3,143 billion (+3.9 in 100), at about 3x
1,811 → 1,853 billion (+2.3 in 100); HG002 30x within 0.2 in 100; peak memory within 21 MB.

## 3. The class's strength

### 3.1 The fit's class against the reads

The question was whether the fit overstates the class — 1.2 in 100 positions at 32 times the
ordinary rate on HG002 at 30x. To check it against the reads, every admitted read (mapping quality
20 or more, no duplicates) was tallied at 3 million positions drawn in 10 kb windows inside chr20's
GIAB confident regions, at least 10 bases from any truth variant (`noisy_pileup.py`), at each of the
three depths, and two models were fitted to the tallies by EM:

- **blind to base quality**, as the fit is: every read at a position wrong at one rate per class;
- **in calling's terms**: a position's expected mismatches are a class multiplier times the sum of
  its reads' reported errors, `10^(−BQ/10)` — the model calling charges with.

| HG002 chr20, 3 million GIAB-invariant positions | blind to base quality: share, ratio (gain over one class) | in calling's terms: share, ratio (gain) | the fit in pvc: share, ratio |
|---|---|---|---|
| 30x | 0.50 in 100, 37 (22,934 log-likelihood units) | 0.51 in 100, **4.2** (510) | 1.22 in 100, 32 |
| 10x | 0.41 in 100, 39 (2,947) | **none** (0) | 1.28 in 100, 30 |
| 3x | 0.84–2.05 in 100, 18–24 (227–229) | **none** (0) | 3.75 in 100, 23 |

(At 3x the blind fit lands at two nearly equal optima depending on the start. "None" means EM from
two starts returned one rate; the multiplier then comes out 0.66, the verification report's 0.665.)

**What the table says.** The fit's *ratio* is what the reads give when base quality is ignored; its
share is two to three times the confident regions' (the fit's census positions include harder
ground). **But calling applies the ratio on top of each read's own base quality**, and most of what a
base-quality-blind model calls "noisy" is positions full of low-quality bases, which calling already
charges read by read: the per-quality-bin rates at the noisy positions are 4 to 55 times the
ordinary positions' (`noisy_em.py`), and 78 in 100 of the noisy positions' mismatches have a
reported quality below 10. Charged in calling's terms, the bulk of that excess disappears: the
second class shrinks to 0.5 in 100 at 4 times at 30x, and to nothing at 10x and 3x. Fitting four
classes at 30x leaves one more: 25 positions in a million at 16 times (23 log-likelihood units).

### 3.2 But calling needs the strong class

Each arm below is the Part 1 build with the fitted parameters file edited (`mkparams.py`): the noisy
share and the ratio of noisy to ordinary multiplier.

| HG002 chr20, SNPs missed at equal false | 30x | 10x | 3x |
|---|---|---|---|
| **fitted** (1.22 / 1.28 / 3.75 in 100; ratio 32 / 30 / 23) | **598** | **4,510** | **37,723** |
| no second class | 915 | 5,203 | 37,810 |
| share 0.5 in 100, ratio 4.2 (calling's terms at 30x) | 722 | 4,892 | 37,803 |
| fitted share, ratio 4.2 | 746 | 4,821 | 37,783 |
| share 0.5 in 100, fitted ratio | 586 | 4,526 | 37,755 |
| share 0.25 in 100, fitted ratio | 587 | 4,541 | 37,775 |
| fitted share, ratio doubled | 761 | 4,556 | 37,730 |
| share 0.5 in 100, ratio doubled | 779 | 4,560 | 37,762 |
| share 0.25 in 100, ratio doubled | 769 | 4,594 | 37,778 |

**Where to look:** the fitted row against each column's best. At 10x and 3x nothing beats the fitted
values. At 30x a share of 0.25 to 0.5 in 100 misses 11 to 12 fewer SNPs, and the same change costs
16 to 31 at 10x and 32 to 52 at 3x. A mild ratio — what the reads give in calling's terms — lets the
false SNPs back: 514 false SNPs at 30x against 217, 3,527 at 10x against 1,314 (all calls). So the
fitted class is not a measurement of the bulk of positions in calling's terms; **it works as a guard
against rare artefacts** — the rare tail the four-class fit glimpses, which no two-point fit of the
bulk can place. That guard is why it has to be strong, and why it also discounts some true
heterozygotes at 30x. Changing the class's two numbers does not close the gap; neither is changed.

### 3.3 Indels

Indels hardly move: at equal false calls every arm of §3.2 is within 3 missed of the fitted one at
every depth, except no second class at 30x (167 missed against 146).

### 3.4 The class on uniform data (commit `d18419d6`)

**Why the fit invents a class there.** A two-class mixture of one rate is not identified: any share
at a ratio near one fits as well as a single class. On the simulated sample (one sample, 3 Mb, 1,500
heterozygous SNPs, 30x, qualities exact, errors independent) the reads themselves gain 0.9
log-likelihood units from a second class (2.5 million positions, `noisy_em.py`), and pvc's fit
returned 38 in 100 positions at 1.5 times with **no standard error on the share** — a point on a
flat ridge, and an ordinary rate 17 in 100 below the truth (0.96 against 1.16 per 1,000) because the
ridge trades the two rates against each other. It is not a coding defect in the fit; it is a fit
asked for a class the data do not contain.

**The rule.** A noisy share that has no standard error, or sits within two standard errors of zero,
is handed to no read group (`JointFit::noisy_class_is_determined`), and the run then charges each
read group the share-weighted rate `(1 − w)·clean + w·noisy` — what a model-free count measures, and
what spec §2.1 says a sample emits — instead of the clean rate of an arbitrary split. The run log says
so.

| simulated sample, 30x | multiplier (truth 1) | noisy class in calling | truth SNPs missed of 1,500 | false calls |
|---|---|---|---|---|
| step 2 / Part 1 | 0.835 | 38 in 100 positions, at 1.5 times the ordinary multiplier | 1 | 0 |
| class dropped, clean rate kept | 0.835 | none | 0 | 0 |
| **class dropped, share-weighted rate** (committed) | **0.999** | none | 0 | 0 |

**No real fit changes.** HG002's share has a standard error at every depth (1.22 ± 0.016 in 100 at
30x, 3.75 ± 0.63 at 3x), and refitting all three depths with the rule wrote parameters files
identical to step 2's. Tomato's share is 3.28 ± 0.014 in 100 at full depth and 1.97 ± 0.014 at 3x
(from the step-2 fit logs; the 25-minute refits were not repeated). A test cohort of four drawn
samples over 2,000 positions had its class fall within two errors of zero and was enlarged to 20,000
positions so that it still tests a borrowed class.

## 4. What still costs the 30x calls

### 4.1 Where the 51 SNPs go

Part 1 at 30x reaches 138 false SNPs only at QUAL 11.6. Scored at that cut (`lost.py`), 61 truth SNPs
that candidate-main finds are missed and 7 that it misses are found. Read through `--explain-loci`
in both builds (`explain_cmp.py`):

| the 61 lost | sites |
|---|---|
| heterozygote written at QUAL below 11.6 | 50 generic, 1 repeat tract |
| written at QUAL 11.6 or more but not matched — truth `1/1` called `0/1` (1 to 4 reference reads beside 7 to 16 variant reads) | 6 |
| written, matched differently at a repeat tract | 4 |

**The 50 heterozygotes are not losing quality.** They show a median of 5 variant reads (quartiles 4
to 7) in a median share of 24 in 100, and are charged a median 16.4 Phred by the allele-balance test
and 14.8 by the strand test. Their QUAL is a median **5.8 under candidate-main and 7.2 here**; the
quality before the penalties is 50 and 43. All 50 pass candidate-main's cut of 1.3 and fail this
build's 11.6. **What moves the cut is the false SNPs**: 79 between QUAL 1 and 11.6 here, of which
candidate-main gave 9 a QUAL of 1.3 or more; the other 70 it held below its cut or did not write.

### 4.2 What the low-quality false SNPs are

They typically show 2 or 3 variant reads among 8 to 25, all on one strand, at QUAL 3 to 10, with no
penalty: the strand test has no power below 4 variant reads, and the allele-balance step exempts 2
or 3 fragments. Their sequence context:

| SNP calls at 30x | put the base of an adjacent run of 3 or more into the read |
|---|---|
| **false, QUAL 1 to 11.6** | **45 of 79 (57 in 100)** |
| false, QUAL 11.6 or more | 14 of 137 (10 in 100) |
| true, QUAL below 11.6 | 4 of 81 (5 in 100) |
| true, every tenth | 361 of 7,031 (5 in 100) |

So the low-quality false SNPs are mostly **the misread the STR path already models**: a base just
after a run of one base, read as the run's base, by reads sequenced through the run
(`str_context_error_fit.md`; the table is fitted per read group from the census, and charged only
on the STR path). Candidate-main held these below QUAL 1 by charging every read six times its
reported error; corrected, the generic path has no term that recognises them.

**What a generic-path version could buy, as an upper bound:** dropping every run-extending SNP call
below QUAL 30 (55 false, 7 true) brings Part 1 at 30x to 558 missed at 138 false — 11 from
candidate-main's 547 — at a cut of QUAL 5.5. A model would not drop them outright; it would charge
the reads sequenced through the run the fitted misread rate, so this is the most it could give, and
what it does at 10x and 3x is unmeasured.

### 4.3 What is left

- **The misread after a run on the SNP/indel path** (§4.2): the largest identified cause, with a
  fitted table already built. Not built here.
- **Truth homozygotes called heterozygous** (6 of the 61): one or a few reference reads, now charged
  their real error, outweigh the homozygote — step 1's effect, which the `error-model` report
  measured at every depth.
- **The guard is blunt**: a strong second class discounts true heterozygotes with low-quality
  variant reads along with the artefacts (§3.2). A class fitted in calling's own terms, with a tail
  class for the rare strong artefacts, is the principled form; the four-class fit above sizes the
  tail at 25 positions in a million on HG002. Not built.

## 5. Reproduce

Scripts in `scripts/error_model_step3/` (copies of the ones run from the worktree's `tmp/step3/`,
with that directory's paths): `p1.sh` (Part 1, every case), `arm.sh` (one calling arm, switches as
environment variables), `score.sh` (vcfeval on HG002), `roc_at.py` and `summ.sh` (missed at
candidate-main's false count), `tomhet.py` (tomato heterozygous calls by block state), `mkparams.py`
(a fitted parameters file with the noisy share or ratio changed), `b1.sh` and `b3.sh` (§3.2), `b2.sh`
(§2, with the measurement switch `PVC_NOISY_MIX=position` the commit replaced by the built
behaviour), `final.sh` (the committed build, every case), `noisy_pileup.py`, `noisy_em.py`,
`noisy_em_bq.py` and `noisy_em_k.py` (§3.1), `fitfix.sh` (§3.4), `lost.py` and `explain_cmp.py`
(§4), `trio/trio.sh` and `trio/trio_score.sh` (§2.2). Builds in `tmp/bin/`: `pvc_p1` (Part 1),
`pvc_mixpos` (Part 1 with the switch), `pvc_fix2` (with the determined-class rule), `pvc_final`
(both; built before the share-weighted rate gained its binomial error, which only a fit with an
undetermined class reads).
