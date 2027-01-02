# Why pvc calls homozygous-variant beside reference reads, and what in the genotype model should change (2026-12-06)

*Branch `model-layer1` from `fixA-main` (2bb6c1a2). Research with a prototype; adoption is the owner's
decision. Measured on the laptop: HG002 chromosome 20 at about 3x, 10x and 30x (one human sample), and
the tomato inputs the output-check oracle uses (one accession, 63 accessions at about 10x and thinned
to about 3x, and one sample at 3x), all with parameters estimated. Every figure below comes from runs
listed in §11.*

## 1. Answer

**On HG002 the inflated base-quality multiplier is the cause; on tomato it is the multiplier and the
inbreeding prior together.** pvc's model has two layers: a likelihood of the reads under each
genotype, and a prior on genotypes. A homozygous-variant call beside reference reads wins when the
likelihood charges those reference reads too little for being errors, or when the prior favours
homozygotes strongly, or both.

- **HG002 at 10x.** Of 97 true heterozygotes called `1/1` on chr20:10–20 Mb, **77 have no reference
  read at all** in pvc's evidence: no model can call them heterozygous. Of the 20 that have one or two
  reference reads, the prior favours the heterozygote in every one (by 0.83 natural-log units; HG002's
  inbreeding is 0), so the likelihood alone puts them at `1/1`. With the multiplier corrected (§3), 12
  of the 20 are called `0/1`. The other 8 have a reference read at base quality 6 to 13, one mapped far worse than the variant reads, or one
  reference read against 8 to 14 variant reads, where `1/1` is the better explanation under any
  calibration. Turning fix A off moves 1 of the 20; the built-in multiplier of 2.0 moves 7.
- **Tomato.** At the seven samples where the allele-balance step exposed `1/1` calls beside reference
  reads (§2.2), the prior favours `1/1` by 2.3 to 5.1 units, because the fitted inbreeding is 0.95 to
  0.997. The fitted multiplier then makes the reference reads nearly free: 2 and 4 reference reads cost
  `1/1` less than 1 unit more than `0/1`. With the multiplier corrected, those two samples are called
  `0/1`; the five with one reference read stay `1/1`, because their reads are poor (base quality 14,
  mapping quality 9 to 41) and the prior outweighs one poor read.

**The multiplier: the geometric-mean denominator is a bug against the spec's own stated intent.** The
spec asks that the average error the model charges a read group equal the error rate the parameter fit
measured. The fitted rate is an arithmetic rate (the fraction of reads that show a wrong base), so the
denominator has to be the arithmetic mean of the reads' reported error, leaving out the overlapping
mates the read walk silences. Dividing by the geometric mean instead makes the model expect **11.4
times as many erroneous reads as the fit counted on HG002, and 5.8 to 11.6 times (median 6.8) on the
63 tomato accessions.** The corrected multiplier is 0.52 on HG002 at 10x and 30x (fitted: 5.95 and
6.04) and 0.19 to 1.63, median 0.93, on tomato (fitted: 2.05 to 11.73, median 6.37).

**Correcting the multiplier alone is not an improvement, because the inflation is doing a second job.**
At 10x on HG002 it trades 905 fewer missed SNPs for 2,158 more false ones, almost all heterozygous
calls on 2 to 4 variant reads at sites with no variant. The inflated multiplier was the model's only
defence against an error that repeats in several reads at one site. **The parameter fit already
measures that**: beside the ordinary error rate it fits a second, noisier class of site (1.2 to 3.7 in
100 positions, at 7 to 32 times the ordinary rate), and calling ignores it. Scoring each locus as the
mixture of the two classes, with the corrected multiplier, gives on HG002 (SNPs, missed / false):

| depth | as built (fitted multiplier) | corrected multiplier | corrected multiplier and the two classes |
|---|---|---|---|
| 30x | 579 / 184 | 448 / 493 | 610 / 197 |
| 10x | 4,996 / 836 | 4,091 / 2,994 | 4,388 / 1,178 |
| 3x | 37,923 / 4,686 | 37,621 / 5,932 | 37,661 / 4,831 |

That is 266 fewer SNP errors at 10x and 117 fewer at 3x, and 44 more at 30x; indels move by at most 10.
On chromosome 20 at 10x, true heterozygotes called `1/1` beside reference reads fall from 68 to 21, and
true homozygotes called `0/1` rise from 49 to 86 (§6). On tomato, `1/1` calls beside reference reads
fall by 4,146 of 47,226 in the 63-accession cohort and by 2,461 of 13,168 at 3x; no truth exists there
to say which are right (§6.2).

**The inbreeding prior is applied as the spec writes it, but the estimate feeding it is not the one the
spec asks for** (§4). The fitted coefficient is now the homozygote excess, which the spec warns passes
any deficit of observed heterozygotes straight into the prior; it is not capped at 0.99 as the spec
says, so at 3x 29 of 63 accessions sit above 0.99 and one at 0.999995; and it rises as depth falls
(higher at 3x in 52 of 63 accessions). A single sample gets no fitted coefficient at all.

**With the allele-balance step on top, the tomato problem mostly goes away without the "every carrier
heterozygous" patch** (§8). Without the patch, on the current model the step adds 6 `1/1` calls beside
1 to 3 variant reads to the 3x cohort; on the corrected model with the two classes it adds 1. On HG002
the patch changes nothing: the step adds one homozygous call in all, at 10x on more than 3 variant reads.

**What I would change** (§10): divide by the arithmetic mean, carry the fit's two classes of site into
calling, and cap the fitted inbreeding at 0.99 as the spec says. Then the allele-balance penalty becomes
a filter that removes about as many false calls as true ones at 10x, instead of removing true
heterozygotes 9 times in 10 (§7).

## 2. Why `1/1` wins: the decomposition

**Method.** pvc's decision log (`--explain-loci`) prints every genotype's likelihood. This branch adds
each genotype's prior and posterior beside it (commit 4ea86769, §9), so a call splits into two gaps:
`L(1/1) − L(0/1)`, what the reads say, and `P(1/1) − P(0/1)`, what the prior assumes, both in natural-log
units. Positive favours `1/1`; the call goes to the larger sum. Each cause is then removed in turn by a
rerun: the multiplier corrected (§3), inbreeding set to 0, fix A off (`PVC_FIXA=off`).

### 2.1 HG002 at 10x

chr20:10–20 Mb from the reads the 10x analysis used (`snp_breakdown_10x/data/reads/chr20_10M.bam`), with
the genome run's fitted parameters (multiplier 6.15) and `--min-site-quality 0 --hidden-dup-tag`, so
every call is visible before the penalties. Biallelic loci at GIAB v4.2.1 heterozygotes called `1/1`:

| reference reads in pvc's evidence | sites | median likelihood gap | prior gap | `0/1` with the multiplier corrected | with fix A off | with the built-in 2.0 |
|---|---|---|---|---|---|---|
| 0 | 77 | +2.77 | −0.83 | 0 | 0 | 0 |
| 1 | 18 | +2.07 | −0.83 | 11 | 1 | 6 |
| 2 | 2 | +2.27 | −0.83 | 1 | 0 | 1 |

**Where to look:** the prior gap is −0.83 everywhere: the prior favours the heterozygote at every site.
HG002's inbreeding coefficient is 0 (one sample, nothing fitted), so the prior's only asymmetry is the
2:1 heterozygote-to-homozygote ratio of a random-mating prior. Every `1/1` here is the likelihood's.

- **No reference read** (77). Two to ten variant reads and nothing else, for example chr20:12,176,198,
  where all 6 reads at the position carry T. A heterozygote shows no reference read in 6 reads 1 time
  in 64; the likelihood correctly prefers `1/1`.
- **One reference read** (18). chr20:14,249,859 has 11 variant reads and one reference read at base
  quality 35. With the fitted multiplier the reference read costs `1/1` 7.4 units, and the 12 reads cost
  `0/1` 12 × ln 2 = 8.3, so `1/1` leads by 0.97 and the prior's 0.83 does not overturn it (GQ 3.3). With
  the corrected multiplier the reference read costs 9.8, `0/1` leads by 1.46, and the call is `0/1`.
- **The 8 that stay `1/1`** have a reference read at base quality 6, 7 or 13 (chr20:16,046,828,
  19,933,681, 17,962,149, 18,329,527), a reference read mapped at 32 against variant reads at 63 to 70
  that fix A discounts (12,756,584), or one reference read against 8 to 14 variant reads (10,943,155,
  18,905,551). Those are the calls the reads support.

The 10x analysis reported that 71 in 100 of its 1,906 heterozygotes called homozygous had one reference
read. That set is the genome-wide calls DeepVariant got right and pvc did not, counted from the reads at
mapping quality 20 or more; the 97 here are every such call in 10 Mb, counted from pvc's evidence.

### 2.2 Tomato

The seven samples at which the allele-balance step (`ab-step`) exposed a `1/1` call beside reference
reads, one in the 63-accession cohort and six in the same cohort thinned to about 3x. Parameters as
estimated there; reruns over the regions holding the sites:

| site | sample | reads (ref, alt) | as built: likelihood / prior | multiplier corrected | inbreeding 0 | fix A off |
|---|---|---|---|---|---|---|
| ch05:511,154 (full depth) | SRS3394702 | 2, 2 | −0.19 / +3.76 → `1/1` | −5.01 → `0/1` | → `0/1` | `1/1` |
| ch07:45,322,781 (3x) | SRS3394701 | 4, 3 | −0.73 / +2.30 → `1/1` | −9.20 → `0/1` | → `0/1` | `1/1` |
| ch04:43,755,668 (3x) | SRS3394702 | 1, 3 | +1.28 / +4.32 → `1/1` | −0.03 → `1/1` | → `0/1` | `1/1` |
| ch05:509,255 (3x) | SRS3394701 | 1, 2 | +0.58 / +2.30 → `1/1` | −1.80 → `1/1` | → `0/1` | `1/1` |
| ch10:58,207,042 (3x) | SRS3394685 | 1, 2 | −0.27 / +4.26 → `1/1` | −2.37 → `1/1` | → `0/1` | `1/1` |
| ch11:42,741,995 (3x) | SRS3394701 | 1, 3 | +1.07 / +2.30 → `1/1` | −1.21 → `1/1` | → `0/1` | `1/1` |
| ch12:24,901,075 (3x) | SRS3394663 | 1, 3 | +1.30 / +5.12 → `1/1` | +1.38 → `1/1` | → `0/1` | `1/1` |

(Likelihood and prior gaps are `1/1` minus `0/1`. The prior gap does not change when the multiplier is
corrected; setting inbreeding to 0 makes it −4.0 to −5.3 and flips every call.)

- **The multiplier makes reference reads almost free.** At ch05:511,154 the two reference reads leave
  `1/1` only 0.19 units below `0/1` in likelihood: the reads are charged as though they were nearly
  uninformative. This read group's fitted multiplier is 10.3. Corrected (to 1.29), `1/1` falls 5.0 units
  below `0/1` and the prior's 3.76 no longer wins.
- **The prior decides the five one-read sites, and the reads are poor.** The reads at ch04:43,755,668 are
  three variant reads at base quality 14 or mapping quality 15 to 41 and one reference read at base
  quality 14; at ch12:24,901,075, variant reads at base quality 14 and reference reads at mapping quality
  1 to 42. With inbreeding at 0.95 to 0.997 a homozygote is 10 to 170 times likelier a priori than a
  heterozygote, and one reference read at base quality 14 (a 1-in-25 error claim) does not outweigh that.
  That is what the prior is for; whether the fitted inbreeding is right is §4.
- **Fix A plays no part at these sites, and neither does contamination**, which is off by default.

## 3. The multiplier

### 3.1 What the spec intends

`read_likelihoods.md` §3.2 states the rule: *"ng charges each read the error probability the read
carries, rescaled by one number per read group so that the average over that read group's admitted
reads equals the rate the pre-pass measured."* The rate is the pre-pass's `ε`: *"a read over a
reference copy shows some other base with probability ε"* (`parameter_prepass_generic.md` §2), fitted
from counts of reads showing each allele. That is a per-read probability, and its maximum-likelihood
estimate is the fraction of reads that are wrong. So the property the scale exists for is about
counts: **the number of wrong reads the model expects should equal the number the fit counted.**

### 3.2 Why the geometric mean breaks it

The model charges a read that shows a wrong base `scale × ε_read` (divided among the bases it could have
become). The wrong reads it expects over N reads are therefore `scale × Σ ε_read` = `scale × N ×
arithmetic mean of ε`. Setting that equal to the fit's `rate × N` gives

```text
scale  =  fitted error rate  /  arithmetic mean of the reads' minted error
```

Built from the geometric mean instead, `scale × arithmetic mean` comes out at `rate × (arithmetic mean
/ geometric mean)`: the model expects that ratio times too many errors. Reported qualities are spread
out, a few bases near Phred 2 to 14 among many at 35 to 41, so the arithmetic mean is far above the
geometric one.

The code (`ReadGroupCalibration` in `src/calling/likelihood/mod.rs`) and the spec give three reasons for
the geometric mean. None holds:

1. **"There is nowhere a per-read ε survives to be averaged."** True of the walk as built: an observation
   keeps the sum of its reads' log errors, not of their errors. But that is a gap in what is carried, not
   a property of the model. The walk mints each read's error before the fold and could sum it there.
2. **"The model charges an observation the geometric mean, so the scale must match it."** An observation
   pools the reads of one allele in one read group at one locus. The reads that are errors form their own
   small observations, one or two reads each, so they are charged close to their own error. The reference
   observation's geometric mean is charged to reads that are not errors under the genotypes being
   compared. What the scale has to match is the expected number of errors, and that is a sum of per-read
   errors.
3. **"The arithmetic mean is mostly overlapping mates."** The walk silences the losing mate of an
   overlapping pair by setting its base quality to 0, an error of exactly one. Those reads are 1.0 to 1.1
   in 100 read-positions on HG002 and 77 in 100 of the arithmetic sum. That argues for **leaving the
   silenced mates out of the arithmetic mean**, not for switching to the geometric one: without them the
   arithmetic mean is still 10.7 to 11.6 times the geometric on HG002.

### 3.3 Measured

`tmp/ml/minted_means.py` mints each read's error as the walk does at a single-base position (the worse
of base-quality error and mapping-quality error, reads at mapping quality 20 or more, no duplicates or
secondary alignments) and sums both means. Its geometric mean reproduces the walk's own: 3.20 in 10,000
on HG002 against the 3.12 to 3.17 implied by the fitted rates and multipliers.

| data | read-positions | geometric mean (silenced mates as 1) | arithmetic mean, silenced mates left out | ratio | silenced mates |
|---|---|---|---|---|---|
| HG002 30x, chr20:12–14 Mb | 62.7 million | 2.90 in 10,000 | 31.1 in 10,000 | 10.7 | 1.04 in 100 |
| HG002 30x, chr20, four more 2 Mb windows | 244.3 million | 3.27 in 10,000 | 37.9 in 10,000 | 11.6 | 1.10 in 100 |
| tomato, 63 accessions, about 10 million each | 665 million | 1.5 to 6.8 in 10,000 (median 4.5) | 9.5 to 56 in 10,000 (median 29) | 5.8 to 11.6 (median 6.8) | 0.16 in 100 |

The fitted rate does match the arithmetic picture. On HG002 at 10x it is 18.6 in 10,000, against 36.5 in
10,000 claimed by the qualities (arithmetic, mates left out): the reads are about half as error-prone
as their qualities say, as the 10x analysis measured directly (0.69). **Corrected multipliers**, the
fitted multiplier divided by the ratio (11.43 over the 10 Mb on HG002; each accession's own on tomato):

| | fitted multiplier | corrected |
|---|---|---|
| HG002 chr20, 30x / 10x / 3x | 6.04 / 5.95 / 4.41 | 0.53 / 0.52 / 0.39 |
| tomato, 63 accessions | 2.05 to 11.73, median 6.37 | 0.19 to 1.63, median 0.93 |
| tomato, one accession (SRR7279481) | 6.92 | 0.99 |

The 3x value on HG002 is lower because the fit's rate there is lower (14.0 in 10,000 against 18.6 and
18.9); the qualities are the same reads'.

**The prototype supplies these corrected multipliers through the parameters file** (`warrant =
"supplied"`), rather than computing them in `estimate-parameters`. Computing them needs a per-read sum
of `ε` carried from the walk's fold to the census beside the log sum, which means a field on every
observation (118 struct literals) and a psp format change, and the HG002 psps would have had to be
regenerated. The calling effect is the same either way: only the multiplier's value changes.

## 4. The inbreeding prior

**The mixture is applied as `calling_priors.md` §3.2 writes it.** At a one-carrier tomato site the
prior gap `1/1` − `0/1` should be about `ln(F / (2(1 − F)))`; for SRS3394702 at F = 0.988 that is 3.7,
and the decision log shows 3.76. The other samples agree to within the cohort term, which adds the
other samples' copies.

**The estimate it is given is not the one the spec asks for**, in three ways:

1. **It is the homozygote excess, not the runs-of-homozygosity estimate.** `calling_priors.md` §7 chose
   the runs estimator for the prior precisely because the excess, `1 − observed / expected
   heterozygosity`, *"passes any bias in observed heterozygosity through at full size"*, and because it
   needs a cohort. The runs estimator was removed (`fitted_inbreeding_of` in
   `src/parameter_estimation/joint/fit/inbreeding.rs` says so), and the excess now feeds the prior.
2. **It is not capped at 0.99.** The spec (§7) and `InbreedingF`'s documentation say the fitted path
   clamps at 0.99, 20 Phred, *"which evidence can overcome"*. Nothing does: 8 of 63 accessions are above
   0.99 at full depth and 29 of 63 at 3x, one at 0.999995, which charges every heterozygote about 12
   units, 53 Phred.
3. **It rises as depth falls.** The same 63 accessions thinned to 3x come out higher in 52 of 63, by a
   median of 0.0065, which shrinks `1 − F`, the heterozygote's share, by a median factor of 1.57. Fewer
   reads give fewer visible heterozygotes, and the excess reads that as inbreeding. So the prior pushes
   hardest toward homozygotes exactly where the reads are thinnest.

**Do the values look right?** For cultivated tomato, inbreeding of 0.95 to 0.99 is plausible: the
accessions are selfed. SRS3394697 at 0.34 looks like a hybrid. The ab-step report found blocks of
heterozygous calls, 121 to 199 each, in accessions with fitted inbreeding near 0.98: introgressed
segments are heterozygous locally while the coefficient is one number for the genome
(`calling_priors.md` §7 accepts that). At one sample, nothing is fitted and the coefficient is written
`defaulted` at 0: the one-accession tomato run calls with an outbred prior.

**Should a strong prior be able to override reference reads?** With a calibrated likelihood it cannot
override clean ones, and that is the right behaviour. Two reference reads at Phred 35 put `1/1` about
17 units below `0/1` with the corrected multiplier, against a prior of 3.9 at F = 0.99. With one poor
reference read (Phred 14, mapping quality under 40) the corrected likelihood favours `0/1` by 0 to 2.4
units (§2.2), and there the prior should win: in a selfed
line a single doubtful read is more often an error than a heterozygote. A floor on heterozygosity is
already in the spec, the 0.99 cap; it needs enforcing, not replacing. A contamination term would not
help: contamination explains reference reads beside a homozygote, so it makes `1/1` cheaper, not
dearer.

## 5. The multiplier corrected alone

| depth | SNPs missed / false, as built | multiplier corrected | indels missed / false, as built | multiplier corrected |
|---|---|---|---|---|
| 30x | 579 / 184 | 448 / 493 | 151 / 88 | 150 / 94 |
| 10x | 4,996 / 836 | 4,091 / 2,994 | 1,521 / 547 | 1,507 / 549 |
| 3x | 37,923 / 4,686 | 37,621 / 5,932 | 6,811 / 925 | 6,805 / 924 |

(vcfeval, genotype must match, inside GIAB's confident regions, every written call; the HG002 runs use
the `ab-step` agent's psps and fits.)

**Where to look:** the false SNPs. At 10x they rise by 2,158 while missed SNPs fall by 905. The 2,213
new false records are 2,181 heterozygous calls (and 30 homozygous), on 2 variant reads at 828 sites, 3 at 1,023 and 4 at
243, with QUAL 1.1 to 514 (median 7.2). At equal false SNPs the corrected run misses more: at 836 false
SNPs it misses 5,379 against 4,996. So the ranking got worse, not only the threshold.

**The reason is in what the inflated multiplier was charging.** An independent-error model with the
true per-read error says two or three reads with the same wrong base at one site is very unlikely, so
it calls a heterozygote there. Real errors repeat: a context the polymerase or the sequencer gets wrong,
reads from a paralogous copy. Multiplying every read's error by 6 made a few repeated errors affordable
under `0/0`, at the price of making single errors six times too cheap, which is what lets one reference
read beside variant reads pass as an error (§2).

**An htslib-style error dependence does not fix it** (`PVC_ERR_DEP`, commit 3b7801f7, weighting the
j-th wrong read at one site by 0.83^j as bcftools does). At 10x it restores the curve (missed / false
SNPs 4,219 / 1,738), but at 30x it misses 777 SNPs and 417 indels against 579 and 151, because its
weights stop growing at about six reads: at 30x a real heterozygote's 10 variant reads count as about five
errors under `0/0`, and the allele-balance penalty then removes it. The built-in multiplier arm with the
same dependence misses 2,012 SNPs at 30x.

## 6. The fit's second class of site, in calling

**What the fit already measures.** The parameter fit models each position as one of two classes
(`parameter_prepass_generic.md` §2.1): ordinary positions, at the ordinary error rate, and a small share
where reads disagree much more often, the "mismapped" class. Its fitted values:

| | share of positions in the noisy class | noisy rate / ordinary rate |
|---|---|---|
| HG002 chr20, 30x / 10x / 3x | 1.22 / 1.29 / 3.75 in 100 | 32.4 / 30.4 / 22.9 |
| tomato 63 accessions, full / 3x | 3.28 / 1.97 in 100 | median 7.2 / 9.2 (2.6 to 17.2) |
| tomato one accession / one sample at 3x | 1.39 / 2.61 in 100 | 16.7 / 13.8 |

Calling uses only the ordinary rate. **The prototype** (`PVC_MIX=w,R`, commit 93b14c1a) scores each
sample's reads at each locus under both classes and mixes them: weight `1 − w` with the charged errors
as they are, weight `w` with every substitution error `R` times larger. `w` and `R` are the fit's values
above (tomato: the median ratio over read groups). Indel errors stay at the minted error in both
classes, because both rates are fitted from substitutions; scaling them too raised missed indels at
10x from 1,511 to 1,737. A single error is charged about as before, at the ordinary rate; two or three wrong reads at one
site become affordable through the noisy class, and at 30x ten wrong reads in 43 are still far too many
for it, so the term does not saturate the way the htslib weights do.

### 6.1 HG002

| depth | SNPs missed / false, as built | corrected + two classes | missed SNPs at the as-built false count | indels missed / false, as built | corrected + two classes |
|---|---|---|---|---|---|
| 30x | 579 / 184 | 610 / 197 | 580 against 640 | 151 / 88 | 152 / 89 |
| 10x | 4,996 / 836 | 4,388 / 1,178 | 4,996 against 4,883 | 1,521 / 547 | 1,511 / 544 |
| 3x | 37,923 / 4,686 | 37,661 / 4,831 | 37,923 against 37,739 | 6,811 / 925 | 6,806 / 924 |

**Where to look:** the fourth column compares the two at the same number of false SNPs, read off
vcfeval's quality curve. The prototype misses 113 fewer at 10x and 184 fewer at 3x, and 60 more at 30x.

Genotype errors at shared sites (true heterozygotes called `1/1`, true homozygotes called `0/1`), whole
chromosome 20:

| depth | het called `1/1`, as built (with a reference read) | corrected + two classes | hom called `0/1`, as built | corrected + two classes |
|---|---|---|---|---|
| 30x | 4 (2) | 3 (1) | 26 | 33 |
| 10x | 468 (68) | 421 (21) | 49 | 86 |
| 3x | 4,061 (39) | 4,108 (3) | 219 | 60 |

At 10x the 47 heterozygotes recovered are paid for with 37 more homozygotes called `0/1`. These are true
homozygotes with one reference read beside 3 to 14 variant reads; at eight such sites sampled from the
multiplier-corrected run, that read has base quality 7 to 35 in the 30x reads. At 3x the trade runs the other way: 159 fewer homozygotes
called `0/1`.

The defaults arm does not change: `--defaults` charges a stated multiplier of 2.0, not one computed
through the denominator, and has no fit to take the two classes from. Its runs from the same psps
reproduce the `ab-step` agent's base exactly (SNPs 486 / 236, 4,444 / 1,111, 37,686 / 4,754).

### 6.2 Tomato

No truth. Counts are carrier genotypes in written records; "1/1 beside reference reads" is a
homozygous-alternative call at a biallelic record with at least one reference read.

| case | variant records, as built → prototype | `1/1` beside reference reads (of which on 1–3 variant reads) | heterozygous calls | genotypes changed at shared records |
|---|---|---|---|---|
| 63 accessions | 180,617 → 183,378 | 47,226 (2,899) → 43,080 (2,287) | 81,115 → 91,840 | 11,845: `1/1`→`0/1` 4,331, `0/0`→`0/1` 3,674, `0/0`→`1/1` 1,311 |
| 63 accessions at 3x | 162,583 → 165,720 | 13,168 (5,077) → 10,707 (3,869) | 47,712 → 55,670 | 13,256: `0/0`→`1/1` 4,904, `0/0`→`0/1` 3,685, `1/1`→`0/1` 2,590 |
| one accession (inbreeding 0, not fitted) | 17,299 → 17,520 | 333 (29) → 290 (13) | 1,191 → 1,408 | 58: `1/1`→`0/1` 45 |
| one sample at 3x (the oracle's) | 241 → 247 | 0 → 0 | 25 → 31 | 0 |

The multiplier corrected without the two classes adds more heterozygotes: 96,219 in the full cohort,
1,824 in the one accession (against 1,191). The two classes take back 4,379 and 416 of them, the same
direction as HG002's false calls.

## 7. Which penalties compensate for the model

On chr20:10–20 Mb at 10x, the calls the three penalties remove (QUAL at least 1 before them, below 1
after), inside the confident regions, by the largest penalty. "At a truth variant" means GIAB has a
variant at the position:

| model | penalty | removed at a truth variant | removed with no truth variant |
|---|---|---|---|
| as built | allele balance | 90 | 9 |
| as built | strand | 3 | 3 |
| as built | low base quality | 2 | 1 |
| corrected + two classes | allele balance | 43 | 39 |
| corrected + two classes | strand | 3 | 19 |
| corrected + two classes | low base quality | 1 | 13 |

- **As built, the allele-balance penalty removes real variants 9 times in 10.** The fitted multiplier
  leaves a 2-variant-read heterozygote at QUAL 3 to 18, and the penalty finishes it. It is compensating
  for the multiplier only in the sense that it absorbs the multiplier's damage; it is not removing what
  the model got wrong.
- **With the corrected model it removes about as many false calls as true ones** (39 and 43), and the
  strand and low-base-quality penalties become the main defence (32 false, 4 true).
- **The corrected model does not replace any penalty.** None of the 99 calls the allele-balance penalty
  removes as built has QUAL below 1 under the corrected model before its penalties. In the other
  direction, of the 71 false calls the corrected model's penalties remove, the as-built model alone
  already holds 45 below QUAL 1: that is the inflated multiplier doing a penalty's job.

## 8. The allele-balance step on top

The `ab-step` agent's version 2 (fragments counted, applied only where every carrier is heterozygous;
commits 085ff4bc and 9de89c54), built with this branch's switches in a scratch worktree, plus a switch
`PVC_AB_STEP_HOM=allow` that drops the heterozygous-carrier condition.

**Tomato, records the step adds over the same model without it:**

| case | model | patch on: added (`1/1` beside ref reads, ≤3 variant reads) | patch off: added (`1/1` beside ref reads, ≤3 variant reads) |
|---|---|---|---|
| 63 at 3x | as built | 2 (0) | 10 (6) |
| 63 at 3x | corrected + two classes | 2 (0) | 5 (1) |
| 63 accessions | as built | 5 (0) | 6 (1) |
| 63 accessions | corrected + two classes | 19 (0) | 20 (1) |
| one accession | as built / prototype | 50 / 91 (0) | 50 / 91 (0) |
| one sample at 3x | as built / prototype | 1 / 0 (0) | 1 / 0 (0) |

The six as-built 3x additions are the sites of §2.2. On the prototype only one remains in each cohort
(SL4.0ch03:1,898,436, `1/1` on 1 reference and 1 variant read; SL4.0ch12:18,043,241, 1 and 2). So the
corrected model removes most of what the patch is for, but not all of it: a one-read `1/1` in a highly
inbred sample is still exempted without the patch. I would keep the patch.

**HG002, SNPs missed / false:**

| depth | as built + step (`ab-step` v2) | prototype | prototype + step | missed SNPs at v2's false count: v2 / prototype + step |
|---|---|---|---|---|
| 30x | 546 / 192 | 610 / 197 | 571 / 221 | 547 / 613 |
| 10x | 4,531 / 878 | 4,388 / 1,178 | 4,167 / 1,271 | 4,531 / 4,496 |
| 3x | 37,915 / 4,692 | 37,661 / 4,831 | 37,660 / 4,834 | 37,915 / 37,733 |

The patch changes nothing on HG002: of the 834, 358 and 37 records the step adds at 10x, 30x and 3x, one
carries a homozygous call (at 10x, on more than 3 variant reads), and the rest are heterozygous. Against the as-built model with the step, the prototype with the step is
level at 10x (35 fewer missed at equal false calls), better at 3x (182 fewer), and worse at 30x (66 more).

## 9. Range of inputs, and cost

- **One sample to many.** The multiplier correction is per read group and needs nothing from a cohort.
  The two classes are fitted per run; at one sample the fit still produces them (one tomato accession:
  1.39 in 100 at 16.7 times). The inbreeding cap matters only where inbreeding is fitted, which today is
  only in a cohort.
- **Depth.** The prototype helps most at 3x (184 fewer missed SNPs at equal false calls) and costs at
  30x (60 more). At 30x the false calls it adds are few (13), and what it loses is missed calls; I have
  not looked at which. Nothing above 30x was run.
- **Instructions and memory.** Calling with the two classes retires 1 to 3 in 100 more instructions
  (HG002 30x: 347 billion against 343 for the corrected multiplier alone; tomato 63 accessions: 3,004
  against 2,911 billion as built) and peak memory moves by at most 15 MB.

## 10. What I would change

1. **Build the scale from the arithmetic mean of the minted error, silenced mates left out.** That is
   what the spec's own rule needs (§3). It needs a per-read error sum carried from the fold to the
   census, and a psp format change.
2. **Carry the fit's two classes of site into the SNP/indel likelihood**, from the parameters file, per
   read group, as the prototype does with one value per run. Without it, step 1 alone adds 2,158 false
   SNPs at 10x (§5). The spec section to change is `read_likelihoods.md` §3.3, and §10's deferred
   "pooled-error discount" is the slot it fills.
3. **Cap the fitted inbreeding at 0.99**, as `calling_priors.md` §7 already says the fitted path does,
   and reopen the choice of estimator: the excess rises as depth falls (§4).
4. **Keep the allele-balance step's heterozygous-carrier condition** (§8).

Steps 1 and 2 together are a change of model, not a tuning: the total SNP errors they give on HG002 are
266 fewer at 10x, 117 fewer at 3x and 44 more at 30x, and on tomato they change about 12,000 carrier
genotypes per cohort with no truth to judge them. I recommend them because they make the model's
numbers mean what the spec says they mean, and because they turn the allele-balance penalty from a
source of missed heterozygotes into a filter (§7). The 30x cost should be understood before adoption.

What this did not cover: per-quality recalibration (the 10x analysis found base quality 35 overstates
its error 2.4-fold and 41 understates it 1.5-fold; one multiplier cannot fix both); the walk's
overlapping-mate rule, which leaves the silenced mate in an observation's read count with an error of
one and so raises the charge on its partners; and a cohort with real truth.

## 11. Files and commits

Commits on `model-layer1`:

- 4ea86769 — the decision log prints each genotype's prior and posterior (`src/run/explain.rs`,
  `explain_loci.md` §4.1).
- 3b7801f7 — experiment switch `PVC_ERR_DEP` (§5).
- 93b14c1a — experiment switch `PVC_MIX` (§6); 70793642 keeps the unset path bit-identical to
  `fixA-main` (checked: the same VCF on HG002 chr20 at 10x).

Not committed, under the worktree's `tmp/ml/`: `minted_means.py` (§3.3) with `hg002_means.tsv` and
`tomato_means.tsv`; `rewrite_params.py` (corrected multipliers and inbreeding in a parameters file) and
the parameter files under `params/`; `run10m.sh`, `runtom.sh`, `runhg.sh`, `runtomfull.sh`, `score.sh`,
`vsum.sh`, `roc_at.py` (runs and scoring); `explain_parse.py`, `decomp10m.py`, `decomp_tom.py` (§2);
`gtconf.py` (§6.1); `tomcmp.py` (§6.2); `pen_table.py` (§7); `stepadd.py`, `stepall.sh` (§8). Outputs
under `runs/` (10 Mb at 10x), `tom/` (tomato sites), `hg/<depth>/<arm>/` and `tomfull/<case>/<arm>/`.
The allele-balance step builds are on the scratch branch `model-layer1-abstep` (worktree
`../pop_var_caller-model-layer1-ab`).
