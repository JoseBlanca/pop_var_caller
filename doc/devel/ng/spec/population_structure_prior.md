# Population structure and the allele-frequency prior: the problem and two solution families (2026-12-07; not adopted)

> Copied on 2027-01-02 from branch `pop-structure` (commit e43268cc), which was not merged. **Not built: a design note, not a description of pvc.** The genetic groups built afterwards take up the idea of §2.1 with shares of each group in each sample ([`cohort_groups_prior.md`](../impl_plan/cohort_groups_prior.md)); they are in `main` since 2027-01-02. See [`todo.md`](../../todo.md), topic 8.

*A design note, measured in
[`../../reports/population_structure_2026-12-07.md`](../../reports/population_structure_2026-12-07.md).
**Owner decision, 2026-12-07:** population structure is a general problem of the allele-frequency
prior, to be tackled after the em-next and inbreeding work. Nothing here is to be built until then.
Branch `pop-structure` holds a measurement switch (§4) that was written before that decision; it is
not a design and is not meant to be merged.*

## 1. The problem

pvc's allele frequencies are pooled over the whole cohort: the joint fit's frequency density
([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §2.1), calling's genotype prior
([`calling_priors.md`](calling_priors.md) §6), and the homozygote excess offered to calling as each
sample's inbreeding coefficient (`fitted_inbreeding_of`;
[`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §5).

In a cohort made of groups whose allele frequencies differ — landraces from several regions, wild
and cultivated material, an introgression that most lines carry and a few do not — every sample is
less heterozygous than the pooled frequencies predict, whether or not its parents were related. This
is the Wahlund effect. In Wright's terms the pooled excess is `F_IT`, the individual against the
total, while a pedigree or a run of homozygosity measures something close to `F_IS`, the individual
against its own group: `1 − F_IT = (1 − F_IS)(1 − F_ST)`.

[`calling_priors.md`](calling_priors.md) §7 argues that `F_IT` is what a prior built on pooled
frequencies wants, and that the gap costs about one Phred at `F_ST` 0.2. That argument holds on
average over sites. It does not hold site by site: one number applied at every site penalises a
sample's heterozygotes everywhere for a deficit that sits at the sites where groups differ. Where
structure is concentrated — a donor segment most of the cohort carries — the report measures an
outbred sample's coefficient at 0.77 to 0.79 against a truth of 0.

**The contamination fit already does not use pooled frequencies** for the sample's own genotype
([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.4.2): each sample's frequency
at a marker is a straight line through its coordinates on the cohort's axes of genetic variation
(`verifyBamID2`'s construction). It does take its inbreeding coefficient from the pooled excess.

## 2. Two solution families

Both start from the same evidence: biallelic sites read from the psps (the census, or calling's
first pass), each sample's expected allele copies at each, and a principal-component analysis of
those copies.

### 2.1 Groups: cluster the samples, one prior per group (the owner's proposal)

PCA on the biallelic psp observations; cluster the samples on the leading axes into genetic groups;
fit one allele-frequency prior per group (the frequency density and, in calling, the
leave-one-out cohort counts), and judge each sample against its own group's.

- **Inbreeding** becomes the excess against the group: `F_IS`.
- **Contamination**: the sample's own genotype at its group's frequency; the contaminant at its
  batch's.
- **Calling**: each group's concentration from its own members' expected copies.
- **Admixed samples.** A sample between two groups belongs to neither. Hard assignment puts it in
  one, and at sites where the two groups differ it carries the other group's alleles at about half
  its copies, which its assigned group calls rare: its excess goes *negative* (more heterozygous than
  predicted) and its rare-allele calls are penalised. Soft assignment — membership weights, the prior
  a weighted mixture of the groups' frequencies — handles it, and is `ADMIXTURE`'s model; at that
  point the family meets §2.2.
- **Small groups.** A group of two or three samples has frequencies estimated from four to six
  copies. The contamination fit measured this: estimating frequencies within groups of twelve added
  about 0.015 to every sample's fraction, worse than ignoring structure
  (`reports/contamination_grain_decomposition_2026-08-20.md`). A group prior needs shrinkage towards
  the pooled frequency, with the weight set by the group's size.
- **Cost.** Clustering is cheap once the axes exist; the per-group priors cost one density fit per
  group, or one fit with a per-group term. Calling holds one count vector per group per locus.

### 2.2 Continuous: each sample's frequency from its place on the axes (what contamination does)

Each sample keeps a few coordinates on the leading axes. At each site, the frequency is a straight
line in those coordinates fitted from every sample's expected copies, with the slopes shrunk to zero
where they are indistinguishable from noise (`fitted_lines`). A sample's frequency is the line read
at its own coordinates. This is `PCAngsd`'s individual allele frequency and `verifyBamID2`'s
contamination model, and it is what pvc's contamination fit runs today.

- **Admixed samples** sit between their source groups on the axes, so they get an intermediate
  frequency at every site, without a threshold or an assignment.
- **No group is ever small**, because every site's line is fitted from every sample. The cost moves
  to the sample alone at the end of an axis, whose frequency is mostly its own echo; the
  contamination fit measures that per sample as its *leverage* and refuses above one half.
- **How many axes.** Contamination takes four whatever the cohort. At ten samples four axes give
  every sample a fair-share leverage of one half, the refusal threshold. A rule from the data is
  needed: keep an axis only where its eigenvalue stands above sampling noise (§4).
- **Calling** would need each sample's frequency at every locus: a line per locus, fitted from the
  samples' expected copies inside the calling loop (samples × axes² a locus), replacing the
  leave-one-out cohort counts in `fill_sample_concentration`.
- **Cost.** The similarity matrix is samples² × markers (40 s on one thread at 2,000 samples and
  35,000 markers, contamination module doc). Bounded by capping the markers, or by fitting the axes on
  at most 1,000 samples and projecting the rest.

### 2.3 What both owe across the input range

| input | what each should do |
|---|---|
| one sample | no cohort, no axes: today's prior, the coefficient declared or `Defaulted` 0, contamination refused (`NoPanel`). |
| 2 to 7 samples | too few for a marker (8 samples with reads): today's pooled prior, and the log says so. |
| a cohort without structure | no axis above noise: today's pooled prior, exactly. |
| 3 reads a position | expected copies are posterior means, so thin samples contribute little to the axes; the copies must be recomputed against each sample's own frequency (as `PCAngsd` iterates), or the lines flatten towards the pooled frequency. |
| thousands of samples | the cost bound of §2.2 (and the same matrix for §2.1). |

## 3. What the windowed estimator should take from it

The windowed estimator ([`local_autozygosity.md`](local_autozygosity.md), branch `windowed-f`)
scores each site against the cohort's frequency with the sample left out. Structure therefore reads
as its non-autozygous coefficient `F_naz` and, where it is concentrated, as autozygous segments in
samples that do not carry another group's introgression. Either family's per-sample frequency should
replace the pooled leave-one-out frequency in both states' emissions.

## 4. The measurement switch on branch `pop-structure`

`PVC_POP_STRUCTURE=on` makes `estimate-parameters` measure each sample's homozygote excess against
the contamination fit's per-sample frequencies (family §2.2), with three additions: axes kept only
where their eigenvalue, in the similarity matrix with each sample's self-similarity set to zero,
stands 1.5 times above Wigner's noise edge `2·s·√n`; the expected copies recomputed twice against
each sample's own frequency; and a sample whose leverage is above one half keeping its pooled
excess. It offers that excess to calling, uses it in the contamination fit, and logs the
contamination fraction under four combinations (own excess pooled or against ancestry; contaminant
drawn with no inbreeding or with its batch's mean). `PVC_CONTAMINANT_INBREEDING=batch` sets the
second on its own. Code: `parameter_estimation::joint::contamination::ancestry_excess`.
