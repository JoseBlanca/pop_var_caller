# One inbreeding coefficient per genome, against tomato samples with heterozygous introgressions (2026-12-06)

pvc's genotype prior gives each sample one inbreeding coefficient F for the whole genome. Selfed
tomato lines are close to F = 1, but many carry stretches bred in from wild species, and where
such a stretch sits on one chromosome copy only, the line is heterozygous there. This report
measures what the single number does to those samples and to their calls, and sketches the
windowed estimator that would replace it.

Everything here is measured with candidate-main (`eca1d428`) on two local tomato inputs. Every
figure names the input, the depth and the sample count it comes from.

## 1. Answer

**Question 1. Does one F per genome hurt samples with heterozygous blocks?** Yes. The genome-wide
F lands between two very different local values, and in hybrids it collapses to zero.

- **tomato1, 63 runs, 80 regions of 100 kb (8 Mb).** The 10 runs whose sample carries a
  heterozygous block inside the regions are the 8 lowest fitted F of 63 and two of the next four
  (0.34 to 0.94, against 0.93 to 0.99 for the rest). Over the sites inside their heterozygous
  blocks F is 0 in 8 of the 10, at full depth and at about 3x alike. Over the sites outside every
  block it is 0.83 to 0.99 in nine of them, and 0.36 in the tenth, which is heterozygous well beyond
  its marked blocks. One run, for example, is fitted at 0.81 while its blocks say 0.00 and
  the rest of its genome says 0.99 (§3.1).
- **tomato2, 59 cultivated samples, 160 regions of 200 kb (32 Mb), about 5x.** Four samples
  (three modern cultivars and one intermediate) with heterozygous blocks on 5 to 12 chromosomes are fitted at F = 0.000, 0.000, 0.006
  and 0.11. The simulation's collapse is therefore real at genome scale, in tomato hybrids. Their
  200 kb windows are split: in each of these samples, 38 to 69 of 160 windows have F of 0.9 or
  more and 47 to 90 have F below 0.5 (§3.2).

**Question 2. What does it cost in calls?** At about 3x, a lot of heterozygotes; at full depth,
little.

- **tomato1 thinned to about 3x, 63 runs, scored against the same runs at full depth.** I fed pvc
  an F per 100 kb window, estimated from the 3x data. The window's own value replaced the
  genome-wide one only where it was lower. This found **4,230 more true heterozygotes and called
  349 more false ones**. Among the genotypes the two runs both called and that differ, the
  windowed run is right in 4,231 and the genome-wide run in 347 (§4.3).
- **Inside the heterozygous blocks of the 10 runs** that is 2,030 more of 24,619 true
  heterozygotes found (16,436 to 18,466), for 112 more false ones (§4.3).
- **At full depth (tomato1, 63 runs)** the same switch adds 1,179 heterozygous calls inside
  heterozygous blocks, a 4 % rise (26,851 to 28,030). It gains most in shallow runs: in a 3x run
  scored against the 17x run of the same plant, it finds 470 more true heterozygotes, for 122 more
  false ones (§4.4).
- **Setting F = 0 for the whole sample is not the fix.** At 3x it finds 2,147 more true
  heterozygotes inside the blocks, but it makes 25,000 false heterozygotes outside them in the
  same 10 runs (§4.2).
- **In the collapsed tomato2 hybrids (about 5x, no truth available)**, a windowed F removes 99 %
  of the heterozygous calls inside the homozygous blocks of the two samples that have such blocks
  (2,102 to 39). The owner's block calls say those calls should be near zero (§4.5).

**Recommendation: build the windowed coefficient.** It should have two states per sample: an
autozygous state with a high F and a non-autozygous state with its own fitted F, assigned per
window by a hidden Markov model. It cannot come from the parameter census, which keeps about 2.6
positions per kb. It needs a per-sample count of heterozygous evidence per window, taken where
every position is read: either in `generate-psps` or in a first pass of `call-from-psps`. The
same model gives a single sample a coefficient, where today it gets none (§5). The switch used
to measure all this, `PVC_LOCAL_INBREEDING`, is committed as a research prototype. It reads the
windows from a table; nothing in pvc estimates them yet.

## 2. Data and method

### 2.1 Inputs

| name | samples | regions | mean depth per sample | source |
|---|---|---|---|---|
| tomato1, full depth | 63 runs of 57 plants (PRJNA454805, mostly wild cerasiforme) | 80 × 100 kb, 8 Mb | 2.5 to 29, median 10.7 | `benchmarks/tomato1/crams`; psps and parameters from `pop_var_caller-candidate/tmp/tom/t63f` |
| tomato1, about 3x | the same 63, each thinned with `samtools view -s` | the same | 0.7 to 8.7, median 3.3 | `pop_var_caller-candidate/tmp/tom/t63x3f` |
| tomato2, full depth | 59 cultivated samples (PRJNA353161) | 160 × 200 kb, 32 Mb | 4.4 to 14.1, median 5.7 | `benchmarks/tomato2/bams`; psps and parameters made here |

"Mean depth" is a sample's mean `DP` over the PASS biallelic SNP records of its calls.

**The blocks** are the owner's tomato25 introgression calls, at 100 kb resolution
(`tmp/introgressions/work/blocks.tsv`, described in `tomato_introgression_patterns_2026-12-06.md`).
A block is *het* when at most 30 % of its wild-marker calls are homozygous, *hom* at 70 % or more,
and *mixed* in between. Runs are matched to tomato25 samples through `bench_sample_map.tsv`.
Samples carrying a heterozygous block inside the regions:

- **tomato1, 10 runs.** SRS3394606, SRS3394707, SRS3394598, SRS3394701, SRS3394699, SRS3394698,
  SRS3394697, SRS3394695, SRS3394641, and SRS3394641's second run SRR7279529. Each has 7 kb to
  1.28 Mb of heterozygous block in the 8 Mb.
- **tomato2, 7 samples.** SRS1839220 (4.7 Mb), SRS1839250 (2.3 Mb), SRS1839258 (2.0 Mb),
  SRS1839375 (1.0 Mb), and SRS1839221, SRS1839242 and SRS1839372 (0.2 Mb each).

These blocks only see wild-origin segments. A sample can also be heterozygous over stretches
where two cultivated haplotypes differ, and the marker rule does not call those. They fall in the
"none" class below.

### 2.2 How F is measured in windows

pvc fits F as each sample's **homozygote excess**: how much less heterozygous the sample is than
its cohort's allele frequencies predict. This happens inside the joint fit and gives one number per
sample. To evaluate the same quantity on any subset of sites, I rebuilt it outside pvc
(`scripts/local_inbreeding/windowed_f.py`).

At each biallelic SNP with alternative-allele frequency p, the genotype prior is

```text
0/0: (1−p)²(1−F) + (1−p)F        0/1: 2p(1−p)(1−F)        1/1: p²(1−F) + pF
```

For a set of sites, F is the value on a grid in [0, 0.9999] that maximises the sum, over the
sites, of the log of the genotype likelihoods (the VCF's `PL`) weighted by this prior. Each site's
p is fitted jointly with every sample's genome-wide F, then held fixed while F is re-fitted on
each subset. `PL` does not depend on the prior, so the F of the call run does not leak into the
estimate. STR records and records that did not PASS are left out.

**It reproduces pvc's fitted coefficient.** Over all sites, my estimate is within 0.02 of the
value in the parameters file for 59 of 63 runs at full depth (mean difference 0.008, largest
0.039). The figures are 49 of 63 at 3x (mean 0.012) and 55 of 59 tomato2 samples (mean 0.009).

### 2.3 Changing F in pvc

- **Whole-sample overrides.** A copy of the parameters file with chosen samples' values changed in
  `[inbreeding]`, fed back through `call-from-psps --parameters`
  (`scripts/local_inbreeding/set_inbreeding.py`).
- **Per-window coefficients.** These go through a new experiment switch. `PVC_LOCAL_INBREEDING`
  names a table of `run_sample, contig, start, end, F`. Each sample at a locus takes the F of the
  window that holds the locus's first base, or else the file's value
  (`src/calling/local_inbreeding.rs`). It applies at the two points where calling reads a
  sample's F: the frequency loop's rows and the final pass's leave-one-out prior.
  - A table that gives every window its sample's file value reproduces the unset run byte for byte
    on tomato1 at both depths. That checks the sample and contig order.
  - With the switch unset, nothing changes, and the calling tests pass (1,323).

**The two binaries.** The candidate binary (`pvc_cand`, built at 13:11 today, before `eca1d428`) made the
whole-sample arms of §4.1 and §4.2. It differs from `eca1d428` in the shared-difference filter's
version, so every comparison in §4.3 to §4.5 uses this branch's build for both of its arms.

## 3. Question 1: the coefficient, genome-wide and in windows

### 3.1 tomato1

The 10 runs with heterozygous blocks: pvc's fitted F, and my estimate over three sets of each
sample's sites. *Outside* means the sites in no block of that sample. *Het block* means the sites
inside its heterozygous blocks.

| run | het block in regions | depth full / 3x | pvc F, full | outside, full | het block, full | pvc F, 3x | outside, 3x | het block, 3x |
|---|---|---|---|---|---|---|---|---|
| SRS3394641 | 600 kb | 17.7 / 5.4 | 0.815 | 0.988 | 0.005 | 0.808 | 0.997 | 0.000 |
| SRS3394641 (2nd run) | 600 kb | 3.0 / 0.9 | 0.795 | 0.991 | 0.000 | 0.804 | 0.996 | 0.000 |
| SRS3394699 | 100 kb | 13.2 / 4.0 | 0.873 | 0.967 | 0.000 | 0.897 | 0.979 | 0.000 |
| SRS3394606 | 100 kb | 25.2 / 7.7 | 0.941 | 0.984 | 0.000 | 0.945 | 0.994 | 0.000 |
| SRS3394698 | 200 kb | 9.8 / 3.0 | 0.889 | 0.925 | 0.000 | 0.894 | 0.947 | 0.000 |
| SRS3394707 | 478 kb | 15.1 / 4.6 | 0.757 | 0.845 | 0.000 | 0.769 | 0.870 | 0.000 |
| SRS3394695 | 100 kb | 14.0 / 4.3 | 0.823 | 0.830 | 0.000 | 0.834 | 0.855 | 0.000 |
| SRS3394697 | 1,277 kb | 15.6 / 4.7 | 0.338 | 0.360 | 0.000 | 0.329 | 0.385 | 0.000 |
| SRS3394701 | 300 kb | 16.7 / 5.1 | 0.930 | 0.962 | 0.490 | 0.952 | 0.980 | 0.510 |
| SRS3394598 | 7 kb | 6.8 / 2.0 | 0.905 | 0.911 | 0.715 (134 sites) | 0.926 | 0.929 | 1.000 (81 sites) |

- **Inside the heterozygous blocks F is 0** in 8 of 10 runs, at both depths. Depth does not
  blur this: at 3x the heterozygous blocks still hold 1,100 to 26,000 informative sites per run.
  SRS3394701 (0.49) has blocks next to mixed ones. SRS3394598's block overlaps the regions by 7 kb.
- **The genome-wide value is pulled down by the blocks.** For SRS3394641 and SRS3394699 the
  outside value (0.97 to 0.99) is the cohort's typical one, and the blocks alone pull the fitted
  value to 0.81 to 0.87. For SRS3394695, SRS3394697 and SRS3394707 the outside value is low too
  (0.36 to 0.85): they are heterozygous over stretches the marker rule does not call.
- **Per 100 kb region the separation holds.** Of the 38 regions lying in heterozygous blocks, 32
  have F below 0.5 at full depth and 32 at 3x (median 0.000 both). Of the 3,554 regions of the 53
  runs without heterozygous blocks, 31 are below 0.5 at full depth and 14 at 3x, and the median is
  1.000.

### 3.2 tomato2

The cultivated cohort shows the collapse the simulation predicted. These are fitted F values and
my estimates, at full depth (about 5x).

| sample | group | het / hom / mixed block in regions | het blocks genome-wide | pvc F | outside | het block | windows with F ≥ 0.9 / < 0.5 (of 160) |
|---|---|---|---|---|---|---|---|
| SRS1839250 | modern | 2.3 / 0 / 0 Mb | 60 Mb, 7 chromosomes | 0.000 | 0.000 | 0.000 | 38 / 81 |
| SRS1839375 | modern | 1.0 / 0 / 0 Mb | 34 Mb, 5 chromosomes | 0.000 | 0.000 | 0.000 | 56 / 61 |
| SRS1839258 | modern | 2.0 / 0.2 / 0 Mb | 56 Mb, 7 chromosomes | 0.006 | 0.675 | 0.000 | 62 / 47 |
| SRS1839220 | MIM | 4.7 / 0.8 / 0.6 Mb | 120 Mb, 12 chromosomes | 0.113 | 0.290 | 0.000 | 45 / 90 |
| SRS1839242 | modern | 0.2 / 0 / 2.2 Mb | 6 Mb (+58 Mb mixed) | 0.205 | 0.710 | 0.000 | 69 / 52 |
| SRS1839221 | *S. lycopersicum*, no group | 0.2 / 10.0 / 0 Mb | 3 Mb | 0.899 | 0.855 | 0.100 | 126 / 18 |
| SRS1839372 | MIM | 0.2 / 2.2 / 0 Mb | 2 Mb | 0.926 | 0.944 | 0.000 | — |

(MIM: the owner's class between *S. pimpinellifolium* and cultivated tomato.)

The first four carry heterozygous wild blocks on 5 to 12 chromosomes and few or no homozygous ones. That is
the pattern of an F1 hybrid between two lines carrying different resistances. Even their unmarked
background is heterozygous in about half the windows, which is why "outside" is low too. One F
per genome cannot describe a genome that is homozygous in a third of its windows and
heterozygous in half. The fit picks about 0, and the third that is homozygous is then called with
an outbred prior.

The modern samples' blocks in these regions are a fair sample of their genomes. SRS1839250 has
2.3 Mb of heterozygous block in 32 Mb (7 %), against 60 Mb in about 780 Mb (8 %) genome-wide.
The collapse is not an artefact of a small region set, as the simulation's 4 Mb was.

## 4. Question 2: the cost in calls

### 4.1 What is used as truth

- **Inside a heterozygous block**, more heterozygous calls is the expected direction. **Inside a
  homozygous block**, heterozygous calls should be rare: the owner's call set gives 0.03
  heterozygous SNVs per kb there, against 5.9 homozygous.
- **For the thinned tomato1 runs, the same runs at full depth.** The truth genotype is taken only
  where two full-depth runs, one with the fitted F and one with F = 0 for every sample, agree and
  both have GQ ≥ 20. That way the truth leans on neither prior. The thinned reads are a subset of
  the full-depth reads, so an artefact present in both (a misplaced read, a collapsed paralog)
  counts as right. The truth is therefore a check on the prior, not on read placement.
- **For SRS3394641's second run (3x at full depth)**, the first run of the same plant (17.7x),
  under the same agreement rule.
- **tomato2** has no truth. Its numbers are counts with the block zygosity as partial truth.

Records are SNP and indel records (STR records excluded), PASS only.

### 4.2 F = 0 for the whole sample: a wrong fix

tomato1 at 3x, the 10 runs with heterozygous blocks. Run A uses the fitted F; run B sets these
10 runs to F = 0 and leaves the other 53 alone. Counts are summed over the 10 runs and scored
against full depth.

| sites | true hets | found, fitted F | found, F = 0 | true hom-alt | called het, fitted F | called het, F = 0 |
|---|---|---|---|---|---|---|
| het blocks | 24,651 | 16,422 | 18,569 | 4,911 | 16 | 631 |
| mixed blocks | 7,215 | 4,259 | 5,150 | 4,066 | 8 | 454 |
| hom blocks | 2,901 | 1,416 | 1,864 | 70,339 | 122 | 14,264 |
| outside blocks | 19,716 | 11,978 | 13,691 | 83,669 | 80 | 10,958 |

- **Inside the heterozygous blocks**, F = 0 is the better prior. It finds 2,147 more true
  heterozygotes for 615 more false ones.
- **Outside them**, F = 0 turns 25,000 true homozygotes into heterozygotes, one in six of those
  sites. At one or two reads the prior decides the genotype: one variant read is twice as likely
  from a homozygote, but at F = 0 the prior favours a heterozygote whenever p < 1/2.

The reverse whole-sample change was also measured: raising each of the 10 runs to its "outside"
value. At sites outside every block it removes 43 false heterozygotes and loses 279 true ones (at
3x).
So the genome-wide value is not too low for these samples' backgrounds. It is too high inside
their heterozygous windows, and only there.

### 4.3 A windowed F, at 3x

tomato1 at 3x, all 63 runs. F is estimated per 100 kb benchmark region, from the 3x data alone
(§2.2), and capped at 0.99. Two rules were tried:

- **windowed** — every window takes its own estimate;
- **lowered only** — a window takes its own estimate only where it is below the sample's
  genome-wide F, and the genome-wide value otherwise. This lowers F where a window is
  heterozygous and never raises it.

Scored against full depth. "Het-block runs" are the 10 runs of §2.1; "other runs" are the 53
others.

| runs | sites | true hets | found, genome-wide | found, windowed | found, lowered only | true hom-alt | called het, genome-wide | windowed | lowered only |
|---|---|---|---|---|---|---|---|---|---|
| het-block | het blocks | 24,619 | 16,436 | 18,448 | 18,466 | 4,882 | 16 | 118 | 128 |
| het-block | mixed blocks | 7,202 | 4,259 | 4,947 | 4,959 | 4,048 | 7 | 67 | 70 |
| het-block | hom blocks | 2,936 | 1,434 | 1,361 | 1,482 | 69,956 | 119 | 22 | 122 |
| het-block | outside blocks | 19,735 | 12,014 | 13,006 | 13,129 | 82,640 | 80 | 91 | 156 |
| other | all | 15,649 | 3,602 | 3,981 | 4,057 | 511,972 | 201 | 201 | 219 |

Genotypes called in both runs that differ, over all 63 runs (`tmp/trans_t63x3f_*.tsv`):

| rule | changed | windowed right | genome-wide right | het gained, right / wrong | het lost, was right / was wrong |
|---|---|---|---|---|---|
| windowed | 5,163 | 4,512 | 637 | 4,229 / 348 | 293 / 276 |
| lowered only | 4,589 | 4,231 | 347 | 4,230 / 349 | 2 / 5 |

- **Lowering F where a window is heterozygous finds 4,348 more true heterozygotes** (37,745 to
  42,093 of 70,141), for 349 more false ones (272 at true homozygous-alternative sites, 77 at
  true homozygous-reference ones). That cuts the heterozygotes missed at 3x by 13 % (32,396 to
  28,048). The 53 runs without marked blocks gain too (3,602 to 4,057): they also have unmarked
  heterozygous windows.
- **Raising F in windows (the windowed rule) adds little beyond that on tomato1.** It turns 293
  right heterozygotes into homozygotes and 276 wrong ones. It also turns about 6,000 confident
  reference genotypes into no-calls at sites with one or more reads. That side effect was not
  pursued.
- **Where a genotype has no reads**, the no-read fill also moves between reference and no-call
  (7,555 to 10,805 sites). Those moves are left out of the "called in both" counts.

### 4.4 Full depth

tomato1 at full depth, all 63 runs, the lowered-only rule against the genome-wide F (SNP and
indel records):

| sites | het calls, genome-wide | het calls, lowered only | hom → het | ref → het |
|---|---|---|---|---|
| het blocks | 26,851 | 28,030 | 950 | 224 |
| mixed blocks | 8,247 | 8,714 | 293 | 150 |
| hom blocks | 14,172 | 15,104 | 571 | 250 |
| outside blocks | 37,136 | 40,540 | 1,313 | 1,948 |

No heterozygote becomes homozygous. The gain sits in the shallow runs. SRS3394606 at 25x gains
13 heterozygous calls in its blocks under F = 0 (1,412 to 1,425). SRS3394641's second run, at
3.0x, gains 1,237 (2,423 to 3,660).

Against its 17.7x first run, the lowered-only rule finds 470 more of 3,685 true heterozygotes in
the shallow run's heterozygous blocks (2,228 to 2,698), for 122 more false ones (2 to 124). Outside
the blocks it changes 9 genotypes.

### 4.5 tomato2: the collapsed hybrids

Full depth (about 5x), the 7 samples with heterozygous blocks, the windowed rule against the
fitted F. Where the fitted F is about 0, lowering cannot help, so this is the rule that applies.

| sample | sites | het calls, fitted F | het calls, windowed |
|---|---|---|---|
| SRS1839220 (F 0.113) | hom blocks | 1,578 | 36 |
| SRS1839258 (F 0.006) | hom blocks | 524 | 3 |
| SRS1839220 | het blocks | 30,037 | 30,803 |
| SRS1839258 | het blocks | 15,824 | 15,824 |
| SRS1839220 | outside blocks | 29,884 | 26,320 |
| SRS1839250 (F 0.000) | outside blocks | 44,316 | 43,072 |

- **Inside the two samples' homozygous blocks, 2,102 heterozygous calls drop to 39.** The block
  zygosity says almost all of the 2,102 were false. Before the change that was about 2 heterozygous calls (SNPs and
  indels) per kb of homozygous block; the owner's set has 0.03 heterozygous SNVs per kb there.
- **Outside the blocks the hybrids lose 1 to 12 % of their heterozygous calls.** Without truth I
  cannot say how many of those were right. The windows with F ≥ 0.9 are homozygous by these
  samples' own likelihoods.

## 5. Question 3: a windowed estimator

### 5.1 What the measurements ask of it

- **Two states, not a lowered cap.** On selfed lines with a few heterozygous blocks (tomato1),
  lowering F in heterozygous windows is all that is needed. On hybrids (tomato2) the genome-wide F
  is already 0, and the gain comes from raising it in homozygous windows. One model has to do
  both: an **autozygous** state (both copies from one ancestor, F high) and a **non-autozygous**
  state, each with its own F, and every window assigned a probability of each.
- **Close to the spec's runs-of-homozygosity design.** `parameter_prepass_generic.md` §6.1 already
  specifies a two-state hidden Markov model over windows, each state with its own genotype
  frequencies fitted freely. The difference is what the states feed. There, the share of the
  genome in the autozygous state was the sample's single F. Here, each window's state
  probability gives the window's F:

  ```text
  F(window) = P(autozygous | data) · F_in + (1 − P(autozygous | data)) · F_out
  ```

  F_in and F_out are the homozygote excess measured over each state's windows, with F_in capped at
  0.99 as today. F_out keeps the structure component the spec wants in the prior
  (`calling_priors.md` §7); a pure runs estimate would drop it.
- **Window size: 100 kb, with the model doing the smoothing.** At 100 kb a heterozygous block is
  unmistakable at 3x in tomato1, which has about 1,500 cohort variant sites per window. The
  windows in heterozygous blocks hold 70 to 1,283 heterozygous calls (10th to 99th percentile).
  The background windows of runs without blocks hold 0 to 13 (median to 99th percentile). The
  owner's blocks have a median length of 400 kb (heterozygous) and 500 kb (all), so 100 kb
  resolves most of them. The model's transition probability can be set from a typical segment
  length of about 1 Mb. That keeps one noisy window from switching state: 14 of 3,554 background
  windows came out below 0.5 at 3x.

### 5.2 Where its input comes from

**Not from the parameter census.** The joint fit keeps about 2 million positions genome-wide
(`generic_target`), about 2.6 per kb of tomato. `remove_histogram_route.md` records that a census
window held a quarter of one heterozygote at that budget, which is why the runs estimator went.
Even a heterozygous block, at 5.6 heterozygous SNVs per kb, leaves about 15 kept heterozygotes per
Mb, a third of them visible at 3x.

**From a per-sample count over every position.** Per 100 kb window and per sample, three counts
are enough for the model's emissions: positions read, positions where the reads show both a
reference and a non-reference base at good quality, and positions showing only non-reference
bases. They can be accumulated in either of two places:

- **in `generate-psps`**, which reads every position of one sample on its own, as the spec's
  "needs only this sample" asks; or
- **in a first, read-only pass of `call-from-psps`** over each sample's psp.

The model then runs once per sample in `estimate-parameters`, using the cohort's fitted error
rates to say how much heterozygous evidence an error produces. The prototype's estimator (§2.2)
used genotype likelihoods and per-site frequencies from a finished call run instead, which needs
a whole calling pass first. It was the quickest way to measure the effect, not the design.

### 5.3 One sample

Today a single sample gets no fitted F: the excess is written `defaulted` at 0, and the sample is
called with an outbred prior. The two-state model needs no cohort to place the windows, because
it reads the sample's own density of heterozygous evidence. Inside a heterozygous block that
density is hundreds of times the background (§5.1).

What a single sample cannot have is a measured F_out, since the excess needs cohort frequencies.
I would offer F_in at the cap (0.99) in autozygous windows and F_out = 0 elsewhere. That is the
runs-of-homozygosity reading the spec chose for this reason. It is still untested here: I did
not run a single-sample case.

### 5.4 Thousands of samples

- **Counts.** About 7,800 windows of 100 kb cover the 780 Mb tomato genome. Three 32-bit counts
  per window come to 94 KB per sample, next to the 1.14 MB a sample already hands from the
  pre-pass to calling. At 5,000 samples that is 470 MB on disk.
- **The model.** It runs one sample at a time, so its memory does not grow with the cohort.
- **Calling.** Each sample's states can be stored as segments, a run of windows with one state.
  The modern samples carry a median of 23 blocks, so about 50 segments each. At 5,000 samples that
  is about 6 MB in memory. Calling walks loci in order, so a cursor per sample makes the lookup
  constant time. The prototype's linear scan over a sample's windows is fine at 80 windows and
  would not be at 7,800.
- **The parameters file** would grow by about 2 KB a sample, 10 MB at 5,000. A separate file may
  be better.

### 5.5 Prototype status

- **What is built.** `PVC_LOCAL_INBREEDING` reads per-window F from a table and nothing more.
- **What is not built.** The estimator in §5.2 and §5.3 is not built. I stopped at the switch
  because questions 1 and 2 answer the "build it or not" question with it.
- **What the windowed numbers here are.** All of them come from my offline estimator plus the
  switch. A built version should be measured again on the same two inputs and scored the same
  way.

## 6. Range, and what this does not cover

- **Depth.** The effect is large at 3x and small at 10x and above, where reads outweigh the
  prior. The same 3x run gains 1,237 heterozygous calls in its blocks under F = 0, against 13 for a
  25x run. Hundreds of reads were not tested. The prior matters less there, so a windowed F should
  change little.
- **Cohort size.** 59 and 63 samples. At one sample, see §5.3. At thousands, see §5.4.
- **Species.** Only tomato: selfed lines and their hybrids. On an outbred cohort, such as the
  GIAB trio, the windowed F should sit near F_out everywhere, and the change should be small.
  That was not measured.
- **Truth.** The 3x truth is the same reads at full depth, so errors shared by both pass as right.
  tomato2 has no truth at all.
- **Regions.** Benchmark regions are 100 or 200 kb and scattered, so each window in §4 is a whole
  region. A genome-wide build would tile windows and see blocks cut by window edges.

## 7. Files and commits

Branch `local-inbreeding`, from candidate-main `eca1d428`.

- `src/calling/local_inbreeding.rs`, and the two call sites in
  `src/calling/inference/summarise_condition.rs` — the `PVC_LOCAL_INBREEDING` switch.
- `scripts/local_inbreeding/`:
  - `run.sh` — psps, parameters and calls;
  - `blocks_in_regions.py` — block overlap with the benchmark regions;
  - `windowed_f.py` — F per sample over block classes and per region, from `PL`;
  - `set_inbreeding.py` — whole-sample overrides in a parameters file;
  - `make_table.py` — the switch's table, rules `ident`, `win` and `winlow`;
  - `compare_arms.py` and `summarise_arms.py` — genotype moves between two runs, by block class;
  - `truth_check.py`, `score_3x.sh`, `score_all.py`, `summarise_scores.py` and `transitions.py` —
    scoring against the deeper run.
- **Outputs.** These are under the worktree's `tmp/` and not committed: the call runs
  (`tmp/{t63f,t63x3f,t2f}/calls/<arm>/`), the estimates (`tmp/wf_*.tsv`) and the scores
  (`tmp/score*.tsv`, `tmp/cmp_*.tsv`, `tmp/trans_*.tsv`).
