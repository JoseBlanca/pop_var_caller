# Fitting the floor before the inbreeding segments (design note, 2026-12-17)

For the owner's review; nothing here is built.

## 1. The problem

Without `--sequencing-batches`, the read-stray model estimates each deep sample's contamination
from its floor. The floor is the rate at which its best-mapped reads, mate in place, disagree with
a homozygous genotype; three times it estimates the share of reads from another individual (the
foreign share, `read_stray.md` §5). At 30x that estimate is as good as the contamination model's:
10 % planted, 11.6–14.0 % from the floor, 11.0–14.3 % from the contamination model.

**But the floor arrives too late.** `call-from-psps` works in two passes over the cohort:

1. **The first pass** writes, for each sample at each two-allele SNP site, the likelihood of its
   reads under the three genotypes. The inbreeding segments are fitted from those likelihoods
   once the pass ends. In the same walk the pass gathers the reads the floor is fitted from.
2. **The calling pass** calls with the segments and with the floor's foreign share.

So the first pass scores each read as if the sample were clean. A contaminated sample then looks
heterozygous where it is not, its segments switch between inbred and not inbred dozens of times a
megabase, and the run refuses to call. In the structured simulation at 30x with 10 % contamination,
inbC04's segments switched 31 times a megabase (the limit is 5) whether the floor was fitted or
not. The contamination model does not have this problem because it is fitted earlier, in
`estimate-parameters`, and the first pass reads it.

**The goal:** have the foreign share known when the first pass scores the reads, so the segments
are fitted under the same contamination calling will use.

**What this cannot change.** Below 15x mean depth a sample's floor is not fitted from its own reads
at all, and in a cohort it is fitted only at settled sites, where contamination from the other
samples cannot be seen (plan, "Settled sites and the floor as contamination"). At 10x and 3x the
runs without batches refused for that reason too, and no reordering helps them. Below 15x, the
contamination model with `--sequencing-batches` stays the only way to handle contamination.

## 2. What the floor needs, and where it is available

A deep sample's floor is fitted from its own reads alone (the own-reads route): at a bounded,
hashed sample of the sites its reads cover, each site's reads counted by read group and read class
(mapping-quality band × where the mate is), with genotype weights fitted over the sample's sites
(`misplacement_table::fit_own_reads`). The foreign share then needs one more number: how often a
contaminant lacks a variant this sample carries on both copies, which in a cohort is read from the
cohort's allele frequencies at the sample's homozygous sites.

| stage | sees each read's class? | sees the cohort? | runs before the segments? |
|---|---|---|---|
| `generate-psps` (one sample at a time) | yes: every read, as the psp is written | no | yes |
| `estimate-parameters` | **no**: it reads only each psp's census, a summary written by `generate-psps` that keeps allele counts at about 2 million hashed positions, without read classes | yes, at those positions | yes |
| `call-from-psps` first pass | yes | yes | no: the segments are fitted from this pass |

So nothing that runs before the segments has both the read classes and the walk the fit uses
today.

## 3. Options

### A. Fit the floor in `estimate-parameters`, from the census

`generate-psps` already holds every read with its class as it writes the psp, and the sample's
own-reads route needs nothing else. It would keep the same bounded site sample the first pass keeps
(`SiteSample`: at most a fixed number of sites per tier, hashed) and write it into the census.
`estimate-parameters` would run `fit_own_reads` on it per read group, take the foreign share's
cohort term from the census's allele counts, and write the deep samples' tables, floors and
foreign shares into the parameters file. The first pass would then read them like the
contamination model's share.

- **For:** contamination becomes a parameter fitted where the other parameters are fitted, and every
  later stage (the first pass, the segments, calling) sees the same number. The first pass would
  also score reads with the fitted table rather than the aligner's mapping quality, so the segments
  and the calls would rest on the same read model. It costs no extra walk.
- **Against:** the census format changes, so every psp must be regenerated (this branch already
  requires that for psp 1.7). The table would be fitted in two places: deep samples in
  `estimate-parameters`, shallow cohort samples (the settled-sites route, which never gives a
  foreign share) still in the first pass, because settled sites need the cohort's genotypes.
- **Later, optional:** with the share known before the joint fit, it could enter that fit, so the
  error rates and the homozygote excess are fitted under contamination. Today the contamination
  model is fitted after them and does not feed back (`joint/fit.rs` 2159–2207), so this is a
  separate change, to be measured on its own.

### B. A second walk in `call-from-psps`, before the first pass

A floor pass walks the cohort and gathers only the deep samples' sites; the floor and foreign share
are fitted; then the first pass runs as now but scores reads with them.

- **For:** no format change; it reuses the existing collector almost unchanged; small to build.
- **Against:** one more walk on every run. On HG002 at 30x the first pass takes 20 minutes, the
  calling pass 24 and `estimate-parameters` 7, so a full extra walk adds about 40 % to a run.
  A floor-only walk computes less (no frequency loop, no emission file), but decoding the psps is a
  large share of the time, so I would not count on much less.

### Rejected

- **Rescoring the first pass's likelihoods after the floor is fitted.** The emission file keeps
  three numbers per sample and site; the foreign share mixes into each read's likelihood before
  the reads are multiplied together, so the three numbers cannot be corrected afterwards, and
  keeping every read's class per site instead would be far larger than the emission file.
- **Letting a run with untrustworthy segments call anyway**, or turning the segments off for that
  sample. It hides the contamination rather than modelling it, and the segments' refusal is the
  only place the run says the sample is contaminated.

## 4. Recommendation

**Build B first, as a research switch, to measure; build A only if B pays.**

B is the cheapest way to answer the question that matters: does knowing the foreign share before
the segments stop the refusals and give good calls? If it does not, A would be a format change for
nothing. If it does, A is the production design: it costs no extra walk, and it makes contamination
a fitted parameter like the contamination model's.

**Measurements for B** (rick, the structured simulation and HG002, each against the arms already
run):

1. 30x, 10 % contamination in three samples, no batches: do the runs now call; the false
   heterozygotes in the contaminated samples, against the contamination model with batches.
2. 30x, 2–5 % contamination in five samples, no batches: the same, against the arm that already
   called.
3. F2 at 30x: the calls unchanged (the hybrids' shares are under 0.4 %).
4. HG002 30x: calls nearly unchanged (its share is about 0.1 %), and the run time.

## 5. Questions for the owner

1. Is B-then-A the right order, or go straight to A?
2. For A: is regenerating every psp acceptable (it already is for psp 1.7)?
3. For A: should the foreign share enter the joint fit (error rates, homozygote excess) in the same
   change, or later and measured on its own? I recommend later.

## 6. Option B measured (2026-12-17, 9ee1a59f, `PVC_FLOOR_FIRST=on`)

*The switch was removed the same day, when option A was built
(`../impl_plan/read_stray_floor_in_census.md` §5.5); this section is the record of what it measured.*

Re-calls on rick from the psps and fitted parameters already there (`tmp/rs/share/rick_floor_first.sh`),
no batches, read-stray model on, 8 threads.

**10 % contamination at 30x** (inbA04, inbC04, outA02; structured simulation). Without the extra
walk the run refused (inbC04's segments switched 31 times a megabase). With it, it calls: 27
samples with segments, 21 not inbred, none untrustworthy. False heterozygotes (truth homozygous,
called heterozygous) in the three contaminated samples, against the contamination model with
batches: inbA04 6 against 10, inbC04 5 against 10, outA02 38 against 47. outA02 finds 1,048 of its
1,077 true heterozygotes against 1,057. The 43 uncontaminated samples: 21,750 true heterozygotes
found against 21,751.

**2–5 % contamination at 30x** (the run without the walk already called): the five contaminated
samples' false heterozygotes 3 → 2; everything else identical.

**F2 at 30x**: identical calls (80,134 true heterozygotes found, 522 false heterozygotes).

**HG002 at 30x**: vcfeval identical in both modes. Time: the first pass 14.5 minutes, the extra walk
14.7, the calling pass 16.0; the extra walk adds about half to `call-from-psps`.

**Reading.** Knowing the foreign share before the segments removes the refusal and gives calls at
least as good as the contamination model's with batches, at 30x. It changes nothing where there is
no contamination. The cost of B is one full walk; option A would remove it.
