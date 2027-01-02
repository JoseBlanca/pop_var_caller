# Implementation plan: the floor fitted in `estimate-parameters`, from the census

*Plan, 2026-12-17, branch `read-stray`. Builds option A of
[`../research/read_stray_floor_before_segments.md`](../research/read_stray_floor_before_segments.md)
§3, approved by the owner after option B's measurements (§6 there). Spec:
[`../spec/read_stray.md`](../spec/read_stray.md) §3.3, §3.5, §5, §6, §10. Built 2026-12-17, in
three steps; each step's departures are in §3.6a, §4.7 and §5.9.*

*The three variables this plan used to write the fit's sites to a file (`PVC_MISPLACEMENT_SITES`,
`PVC_MISPLACEMENT_KEPT_SITES`, `PVC_MISPLACEMENT_DUMP`) were removed on 2027-01-02, their
measurements done. Their code is at 50d5d9f3.*

## 1. What this builds

### 1.1 The problem, and the fix the owner chose

A deep sample's contamination without sequencing batches comes from its **floor**: the rate at which
its best-mapped reads (the top mapping-quality band, mate in place) show the reference base at sites
where the sample is homozygous for the alternative. Divided by `E[1 − p]`, the chance that the other
individual lacks a variant this sample carries on both copies, the floor gives the **foreign share**
`s`, the share of the sample's reads that came from someone else (`read_stray.md` §5.2;
`foreign_share`, `src/parameter_estimation/misplacement_table.rs:685-687`).

Today both are fitted at the end of `call-from-psps`'s **first pass**, the walk over the cohort that
also writes the likelihoods the **inbreeding segments** (stretches of genome where a sample's two
copies are identical by descent) are fitted from. That walk scores every read as if the sample were
clean (`src/cli/call_from_psps.rs:807-833` gives it every table absent). A sample with 10 % of
another sample's reads then looks heterozygous where it is not, its segments switch state 31 times a
megabase against a limit of 5, and the run refuses to call (design note §1).

The research switch `PVC_FLOOR_FIRST=on` (commit 9ee1a59f) walks the first pass twice, the second
time scored with the fitted tables and shares. It removed the refusal and changed nothing on clean
data, at the cost of about half the time of `call-from-psps` on HG002 at 30x (design note §6).

**This plan moves the deep samples' fit earlier, into `estimate-parameters`, so the one first pass
already knows `s`.** `generate-psps` keeps, in each psp's census, the same bounded sample of sites
the first pass keeps today; `estimate-parameters` fits the table, the floor and the foreign share
from it and writes them into the parameters file; the first pass scores with them. No walk is added.

### 1.2 Who gets which estimator

The owner's rule: the estimator is chosen per sample, not per run. A sample is **deep** at a mean
depth of 15 reads a position or more (`MIN_MEAN_DEPTH_FOR_OWN_READS`, `misplacement_table.rs:691`;
`SampleRoute::of`, `misplacement_table.rs:709-720`), and **shallow** below that.

| sample | batches given (`--sequencing-batches`) | no batches |
|---|---|---|
| deep | **the floor's `s` on SNP/indel reads** (today: the contamination model's `c`); the contamination model's `c` on repeat-tract reads, as today | the floor's `s` (today the same, but known only after the segments) |
| shallow, in a cohort | the contamination model's `c`, as today | nothing, as today |
| shallow, alone | the contamination model refuses a sample alone in its batch, as today | nothing, as today |

Today the choice is one switch for the whole run: `contamination_fitted` is passed to
`FirstPassCollector::finish` (`src/calling/misplacement_collector.rs:336-340`) from
`!numbers.parameters.view().contamination_is_absent()` (`call_from_psps.rs:855-859`), and the read
likelihood takes `s` only where the run has no contamination at all (`src/calling/likelihood/
generic.rs:1159-1166` and `1408-1412`).

**Repeat-tract reads keep `c`.** The repeat-tract likelihood reads only the contamination mixture;
`s` has never reached it (`foreign_share` appears only in `generic.rs` under `src/calling/
likelihood/`). Leaving the contamination fit itself unchanged therefore keeps a deep sample's
repeat-tract reads covered when batches are given; §7, question 3, asks whether to keep that.

Shallow cohort samples keep their table from **settled sites** (sites where the rest of the sample's
genetic group is homozygous with a prior of 0.999 or more, `read_stray.md` §3.3) in the first pass:
that route needs the other samples' genotypes, which only the first pass has. It never gives a
foreign share (§10 Q4 of the spec).

### 1.3 What does not change

- **Direct mode** (`call-from-alignments`). It has no first pass and sets every table absent
  whatever the parameters file holds (`src/cli/call_from_alignments.rs:597-607`), so it never reads
  `[misplacement]`; its walk writes no census (it builds no `CensusPlan`). With every table absent
  the read likelihood has no foreign share for any read group, so the per-read-group choice of step
  3 reduces to today's contamination branch. Its outputs stay byte-identical; step 3's tests check
  it.
- **Psps written without the read-stray model** (`PVC_READ_STRAY=off`). Their observations carry
  no read classes, so the census gathers nothing, `estimate-parameters` writes no `[misplacement]`
  rows, and the first pass gathers nothing, as today.
- **The contamination fit** in `estimate-parameters` (`src/parameter_estimation/joint/fit.rs:
  2159-2207`). Unchanged, deep samples included.
- **The fit itself**: `fit_own_reads` (`misplacement_table.rs:417-469`) with its set-aside rounds
  and its handling of fingerprinted reads, `table_of` (`misplacement_table.rs:584-664`) and
  `foreign_share` are called as they are, on the same kind of site sample.

## 2. Vocabulary

- **Read class.** A read's mapping-quality band (MAPQ / 10, or the top band at the read group's
  highest MAPQ) crossed with where its mate is (in place, elsewhere, unpaired), and, since the
  fingerprint prototype, whether it carries the other copy's **fingerprint** (a difference shared by
  two read pairs at a position that is not the sample's own variant, `read_stray.md` §3.5). It is
  stored as one byte per class in each psp observation; codes 0 to 80 are unfingerprinted, 81 to 161
  fingerprinted (`src/read/read_class.rs:214-233`; `misplacement_table.rs:58-68`).
- **Site sample.** A deep read group's sites, kept to a bound: two tiers (sites where every read is
  in the top band, sites with a read below it), at most 50,000 sites each. A site is kept when a hash
  of its position falls below its tier's cutoff; when a tier overflows, the cutoff halves. Each kept
  site stands for `2⁶⁴ / cutoff` sites of its tier (`SiteSample`, `misplacement_table.rs:739-797`;
  `SITES_KEPT_PER_TIER`, `:696`).
- **Census.** What `generate-psps` writes at the end of each psp (its trailer) for
  `estimate-parameters` to fit from: allele counts at about 2 million positions chosen alike in
  every sample, repeat-tract lengths, and per-read-group totals (`src/parameter_estimation/joint/
  census.rs:1-36`; `src/run/gatherer.rs:187`). It is organised as a directory of **sections**, one
  per read group and kind, read one at a time (`census.rs:1153-1186`; `census_file.rs:1-50`).

## 3. Step 1 — `generate-psps`: the census carries each read group's site sample

### 3.1 Where the counts are gathered

**Everything the site sample needs is in hand where `generate-psps` feeds the census.** The gatherer
hands each locus to the census at its yield point, as the locus leaves the walk for the psp
(`src/run/gatherer.rs:818-827`). Each observation of that locus carries:

| what the fit needs | where it is on the observation |
|---|---|
| the read group | `SequenceObservation::read_group` (`src/locus_generation/mod.rs:576`) |
| the reads by class, fingerprint included | `SequenceObservation::classes`, a `ReadClassSplit` (`mod.rs:602-607`); a fingerprinted read is already in a class code of 81 or more |
| the allele | `SequenceObservation::bases` against `SampleLocusObservations::reference_bases` |
| the base error | `SequenceObservation::q_sum` (`.nats()`), divided by `num_obs` |

The class codes are fixed when the psp is written: the read group's top MAPQ comes from the
recalibration's first pass, which runs before the walk (`gatherer.rs:481-499`), and the fingerprint
is decided by the walk itself (`impl_plan/read_stray_fingerprint.md`, step 3). So the counts the
census keeps are the counts the first pass reads back from the psp. Nothing is missing.

**Gather in the gatherer, not in `CensusWriter::add_locus`.** The census writer is also fed the
flank bases beside each repeat tract, walked for the census alone (`gatherer.rs:851-858`); calling
treats those bases as repeat-tract ground and the first pass never scores them. The gatherer's yield
point sees only the loci the psp stores. So the gatherer holds an
`Option<MisplacementSiteGatherer>`, `Some` exactly where the census is built and the walk runs under
the read-stray model, offers it each yielded locus beside `census.add_locus`, and hands its sites to
the census evidence at `write_psp` (`gatherer.rs:642-645`), the way `with_misread_after_runs`
attaches the misread counts (`census.rs:1647`).

### 3.2 Which sites

The first pass offers a deep sample's fit every **two-allele SNP site** of the cohort: a one-base
ordinary locus whose candidate alleles, after calling's selection, are the reference and one other
base (`src/run/callers/two_allele_sites.rs:61-63`, `92-96`), kept only if the cohort's frequency
loop puts half a copy of the alternative or more there (`carries_the_alternative`,
`src/calling/local_inbreeding/first_pass.rs:45-47`; `two_allele_sites.rs:145-151`). The sample's
reads are counted by `class_reads_of` (`misplacement_collector.rs:18-67`).

`generate-psps` sees one sample and has no fitted error model, so it applies the same rule as a run
of that sample alone would, less the frequency test:

1. an ordinary (not repeat-tract) locus one base long;
2. among the non-reference single bases shown by complete reads, **exactly one** reaches calling's
   admission bar for that sample, `max(2 reads, ⌈2 % of the reads compared with the reference⌉)`
   (`MinAltReads::reached_by`, `src/cohort_observation.rs:775`; the same rule calling applies per
   sample, `src/calling/allele_candidates/generic.rs:13-20`);
3. the sample's reads showing the reference base count as reference, those showing that base as
   alternative, per read group and class, with the class's error the read-weighted mean of
   `exp(q_sum / num_obs)` over its observations, exactly as `class_reads_of` computes it.

The key that decides whether a site is kept is the first pass's own,
`splitmix64((contig << 40) ^ position)` (`misplacement_collector.rs:243`), so a site the two routes
both see is kept or dropped by both.

**How this differs from the cohort's first pass**, and why it is accepted:

- A cohort's first pass also offers sites where only *other* samples carry the alternative, which
  this sample shows as reference homozygotes. The census route does not see them. The table's rates
  are learned at alternative homozygotes only (spec §3.3, amended 2026-12-14), so this changes the
  fitted genotype weights and the stray-read share at reference homozygotes, not `t_k` or the floor
  directly. HG002, a run of one sample, is already fitted without such sites.
- Without the frequency test, sites with two error reads at the same base pass the bar. At 30x
  they are a minority of the sites (an estimate: about 1 site in 10) and fit as reference
  homozygotes.
- A locus that the cohort merges into something wider (an indel in another sample next to it) or
  that is multi-allelic in the cohort is a two-allele site here.

Step 2's measurement compares the floors from both routes; §7, question 1.

### 3.3 Types

The site sample as the census keeps it is `SiteSample` with the hash keys dropped. Keeping the
cutoff rather than the weight keeps the weight bit-identical to today's (`into_sites`,
`misplacement_table.rs:784-796`).

```rust
// src/parameter_estimation/misplacement_table.rs

/// **A deep read group's sites as the census keeps them**: each tier's kept sites and the cutoff
/// that kept them. What `SiteSample` holds once no more sites will be offered.
#[derive(Debug, Clone, PartialEq)]
pub struct SampledSites {
    /// Sites with every read at the top MAPQ, then sites with a read below it.
    pub tiers: [SampledTier; 2],
}

#[derive(Debug, Clone, PartialEq)]
pub struct SampledTier {
    /// Keys below this were kept; `None` while every site offered was.
    pub cutoff: Option<u64>,
    /// Each kept site's reads, one entry a class, sorted by class; in the order offered.
    pub sites: Vec<Vec<ClassReads>>,
}

impl SiteSample {
    /// The kept sites without their keys.
    pub fn finish(self) -> SampledSites;
}

impl SampledSites {
    /// The fit's sites: prior `SitePrior::Shared`, each weighted by the sites it stands for. The
    /// same values, in the same order, as `SiteSample::into_sites` gives today.
    pub fn fit_sites(&self) -> Vec<FitSite>;
}

// src/calling/misplacement_collector.rs (or a new src/run/misplacement_sites.rs)

/// **The sites one sample offers its own-reads fit, gathered as its psp is written** (§3.2).
pub struct MisplacementSiteGatherer { /* one SiteSample a read group, scratch */ }

impl MisplacementSiteGatherer {
    pub fn new(read_groups: usize) -> Self;
    /// Offer one locus as the walk yields it; anything but a two-allele one-base site is ignored.
    pub fn offer(&mut self, locus: &SampleLocusObservations);
    /// Each read group's sites, keyed by the sample's own read-group id.
    pub fn finish(self) -> BTreeMap<ReadGroupId, SampledSites>;
}
```

**One function forms the class reads for both routes.** The averaging of the error inside
`class_reads_of` moves into a helper that adds one observation's classes into a
`Vec<(ReadGroupId, ClassReads)>`, taking the allele, read group, read count, `q_sum` in nats and the
`ReadClassSplit`. `class_reads_of` and the gatherer both call it, so the two routes cannot drift.

In the census (`census.rs:1153-1186`):

```rust
pub enum SectionKey {
    Generic(ReadGroupId),
    Ssr(ReadGroupId, Stratum),
    /// One read group's site sample for the misplacement fit (read_stray.md §3.3).
    MisplacementSites(ReadGroupId),
}

pub enum Section {
    Generic(GenericEvidence),
    Ssr(SsrEvidence),
    MisplacementSites(SampledSites),
}

impl SampleCensusEvidence {
    pub fn with_misplacement_sites(self, by_group: BTreeMap<ReadGroupId, SampledSites>) -> Self;
}
```

A section, not part of the header: the header is read for every sample before anything is decoded
so that an unpoolable cohort is refused after a few hundred bytes a sample (`census_file.rs:21-24`),
and a few megabytes a read group would break that. The new kind sorts after the two existing ones,
so ordinary positions and tracts keep their order. The non-test matches on the two kinds in
`census.rs` (around lines 1163-1193, 1295-1299, 1785-1827, 1861-1934) each get the third arm;
`with_generic` and `with_strata` ask for their own keys and are unaffected. **Present for every
declared read group or for none**: every psp of a cohort is walked under one read-stray mode
(a mixed cohort is refused, `src/run/psp_caller.rs:274-291`), so every sample answers the same
questions, which is the census's rule (`census/writer.rs`, `finish`).

**All samples, deep or shallow.** The gatherer does not look at the sample's depth; which samples
take the own-reads route is decided in one place, `estimate-parameters`. §7, question 4.

### 3.4 Serialization and versions

Little-endian, as the rest of the census (`census_file.rs:26-41`). Directory key tag `2`, then the
read group as `u32` (`encode_key`/`decode_key`, `census_file.rs:303-316`, `784-800`). The section:

```text
  sites kept per tier   u32       50,000 (SITES_KEPT_PER_TIER), so a census kept under another bound
                                  is judged stale rather than read
  then, for each of the two tiers:
    cutoff present      u8        0 or 1
    cutoff              u64       only where present
    sites               u32
    then, for each site:
      classes           u8        how many entries follow (at most 162)
      then, for each class:
        class           u8        the class code
        reference       u32       reads
        alternative     u32       reads
        error           f64       the class's base error, as the first pass computes it
```

`u32` counts because the walk's per-position read cap is an option (`DEFAULT_MAX_READS_PER_POSITION`
is 1,000, `src/locus_generation/pileup/mod.rs:317`, and `generate-psps` takes another,
`src/cli/generate_psps.rs:154`); `f64` error so that the fit from the census and the fit from the
first pass can be compared bit for bit.

**Versions.** The census version goes from 5 to 6 (`VERSION` and the literal beside it,
`census_file.rs:93`, `103`). Every psp must be written again with `generate-psps`; the existing
staleness check already names the psps and the command (`src/run/census_freshness.rs:30-41`). The
psp format itself does not change: the census is the trailer and is versioned on its own.

### 3.5 Size

Measured on the 63 Mb of HG002 at 30x that the fingerprint work used (`tmp/rs/sd/full.sites.tsv`,
every site the one-sample first pass offered, one read group): 112,605 sites; 76,021 in the top tier
with 1.36 classes a site, 36,584 in the lower tier with 4.20.

Genome-wide both tiers overflow, so each holds between 25,000 and 50,000 sites. A class entry is
17 bytes and a site has one count byte, so a read group's section is at most

```text
top tier     50,000 × (1 + 1.36 × 17) = 1.21 MB
lower tier   50,000 × (1 + 4.20 × 17) = 3.62 MB
             ------------------------------------
                                        4.8 MB, and at least half that
```

HG002 has one read group, so its census grows by 2.4 to 4.8 MB. The repeat-tract half alone is
already 4.61 MB a sample on HG002 (`census.rs:405`). A shallow sample offers fewer classes a site and
fewer sites pass the admission bar, so less. The bound is per read group and does not grow with
depth or cohort size.

In `estimate-parameters` one read group's decoded sites take about 15 MB (100,000 `FitSite`s, each
a vector of about three `ClassReads`), held only while that read group is fitted.

### 3.6 Tests

- **The site rule**, on hand-built loci: a one-base locus with the reference and one admitted base
  gives one site with each read group's classes; a second admitted base, an indel, a repeat tract or
  a locus without classes gives none; an alternative below the bar is ignored.
- **The two routes form the same reads**: for observations drawn at random, the gatherer's class
  reads equal `class_reads_of` on the same observations, error included, to the bit.
- **`SampledSites`**: `finish` then `fit_sites` equals `into_sites` on the same offers, below and
  above the bound, to the bit.
- **The census round trip**: a census with misplacement sections encodes and decodes to itself;
  read section by section from a file it equals the same census held in memory (the existing pair
  of tests, extended); the version literal is 6; a version-5 census is refused as an older format;
  a section written under another sites-per-tier bound is refused.
- **Flanks stay out**: a gatherer test over a walk with census-only flank loci offers none of them.
- **Against the first pass, end to end, on one sample**: on a small read-stray fixture below the
  bound, every site the one-sample first pass offers (`PVC_MISPLACEMENT_SITES`) is in the census's
  sample with the same counts and error. The census holds more sites, the ones the frequency test
  drops (§3.2).

### 3.6a Built (2026-12-17): where the build departs from §3.1–§3.6

Step 1 is built: `src/run/misplacement_sites.rs` (the gatherer), the section and its codec in
`census.rs` and `census_file.rs`, `SampledSites` and `add_class_reads` in `misplacement_table.rs`.
Four departures:

1. **The admission bar is calling's, 10 %, not 2 %.** §3.2 quotes `max(2 reads, ⌈2 % …⌉)`, which
   is the merge's rule (`MinAltReads::DEFAULT`). Calling's per-sample rule, the one the first pass
   applies through `select_generic`, is `DEFAULT_MIN_ALLELE_SUPPORT`
   (`src/calling/allele_candidates/mod.rs:183`): a floor of 2 and a share of 10 %. The gatherer
   uses that constant. Below 21 compared reads a sample the two agree.
2. **"Exactly one" counts every non-reference sequence, not only single bases.** A one-base
   locus where an insertion's spelling also reaches the bar has three candidates in calling and is
   passed over by the first pass (`two_allele_sites.rs:92-96`), so the gatherer passes it over too.
3. **`MisplacementSiteGatherer::new` takes the read groups' ids, not a count**, so that the map
   `finish` returns is keyed by exactly the ids the census writer keys its sections by.
4. **`PVC_MISPLACEMENT_SITES` stays in the first pass** for now; the gatherer writes no dump. Step 3
   removes the first pass's own-reads arm and can move the dump then.

The end-to-end test (§3.6, last item) drives the first pass's own walk
(`PspVariantCaller::walk_two_allele_snp_sites`) over a one-sample psp of the varying fixture with
sequencing errors, rather than `PVC_MISPLACEMENT_SITES`, which fires only for a sample of 15x or
more. The flank test cannot discriminate on that fixture: its flanks are walked, but none of them
is a site.

### 3.7 What step 1 hands step 2

```rust
impl CohortCensusEvidence {
    /// A band of samples' site samples, for the length of the call: entry `s` is sample
    /// `samples.start + s`'s read groups (run-wide ids) with their sites; empty for a census
    /// written without the read-stray model.
    pub fn with_misplacement_sites<R>(
        &mut self,
        samples: std::ops::Range<usize>,
        f: impl FnOnce(&[Vec<(ReadGroupId, &SampledSites)>]) -> R,
    ) -> Result<R, CensusError>;
}
```

The same scoped shape as `with_generic` (`census.rs:2240-2263`): decoded inside the call, dropped
when it returns. A band rather than one sample so step 2 can fit several samples in parallel.

Step 1 is complete without step 2: nothing reads the sections outside tests, and every other output
of `generate-psps` and of the later commands is unchanged apart from the census bytes.

## 4. Step 2 — `estimate-parameters`: the deep read groups' tables, floors and foreign shares

### 4.1 Each read group's route and shape

`estimate-parameters` opens the psps as a cohort, headers included (`OpenedCensuses::cohort`,
`src/cli/estimate_parameters.rs:797-813`). The route of each sample (from the header's
`base_quality_recalibration.mean_depth`) and the shape of each read group (top MAPQ, whether paired)
are read the way the first pass reads them now (`MisplacementPlan::of`,
`src/cli/call_from_psps/misplacement.rs:39-76`). That code moves to a function both commands call,
so the two cannot disagree about which samples are deep.

**Two numberings meet here.** The census keys a read group by its index in its psp header; the
cohort's evidence renumbers them run-wide in declared-ID order (`OpenedCensuses::cohort`'s comment,
`estimate_parameters.rs:798-802`); the parameters file names a read group by sample and header index
(`parameters_file.md` §3.4a). The row is written under the header index, looked up through the
declared ID.

### 4.2 The fit

After `fit_a_cohort` (`estimate_parameters.rs:624-634`), for each deep sample, for each read group:

```text
sites   = sampled.fit_sites()
fit     = fit_own_reads(&sites, shape.top_mapq)                        misplacement_table.rs:417
table   = table_of(&fit, &the sample's read groups' fits, top_mapq, paired)       :584
floor   = table.floor            (None where the top class holds under 100 reads)
s       = foreign_share(floor, E[1 − p] of the sample)                             :685
```

This is `FirstPassCollector::finish`'s own-reads arm (`misplacement_collector.rs:362-404`) with
`contamination_fitted` gone: `s` is computed wherever there is a floor. Samples are fitted in
parallel, a band at a time; `PVC_MISPLACEMENT_DUMP` moves here with the fit
(`misplacement_collector.rs:69-102`).

### 4.3 `E[1 − p]` from the census

Today the first pass averages, over the sites where the sample's own reads give the
alternative homozygote a likelihood share of 0.999 or more, one minus the cohort's frequency of the
alternative with this sample left out (`misplacement_collector.rs:276-282`; the frequency is
`frequency_without_sample`, `src/calling/local_inbreeding/model.rs:1278`). With one sample it is 1/3
(`REFERENCE_IN_FOREIGN_UNMEASURED`, `misplacement_collector.rs:147`).

`estimate-parameters` has the cohort's allele counts at the census's kept positions. At each, in the
order the contamination fit already uses (`major_alleles`, `pool_one_sample`,
`src/parameter_estimation/joint/contamination.rs:970`, `1001`):

1. the cohort's common alternative base and each sample's reads on it and depth, read groups pooled;
2. a pooled frequency `p` of that base from every sample's genotype likelihoods (binomial, at each
   read group's fitted error rate), by the same fixed point the dosage uses (`dosage_of`,
   `contamination.rs:1034`);
3. for each sample whose own likelihoods give the alternative homozygote a share of 0.999 or more
   (the first pass's bar, `misplacement_collector.rs:143`), `1 − frequency_without_sample(p, N,
   likelihoods)`, summed with a count.

Positions where the whole cohort is homozygous alternative count too, with `1 − p` near zero: they
are two-allele sites in the first pass and lower its average. Nothing is held per sample per
position: one pass adds every sample into position-length totals, a second reads each sample's
homozygous positions, as the contamination fit's marker pass does (`markers`, `contamination.rs:687-712`).

**How many positions it rests on.** About 1 in 1,500 positions of a human genome is a homozygous
alternative SNP (an estimate from about 1.5 million such SNPs in 3.1 Gb), so a human sample has about
1,000 among 2 million kept positions. The first pass used every such site of the genome. §7,
question 2.

Computed inside the joint fit, where the ordinary-position sections are already lent once, beside
the contamination fit (`fit.rs:2159-2207`):

```rust
// src/parameter_estimation/joint/reference_in_foreign.rs

/// **`E[1 − p]` of one sample** (read_stray.md §5.2): the cohort's mean frequency of the reference
/// allele, the sample left out, at the kept positions where the sample's own reads make it
/// homozygous for the alternative.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReferenceInForeign {
    /// The mean; `REFERENCE_IN_FOREIGN_UNMEASURED` (1/3) where `positions` is 0 or the cohort
    /// holds one sample.
    pub expected: f64,
    /// The positions it was averaged over.
    pub positions: u64,
}

pub(super) fn reference_in_foreign_over(
    samples: &[SampleGenericSections<'_>],
    cap: DepthCap,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
) -> Vec<ReferenceInForeign>;
```

`JointFit` gains `reference_in_foreign: Vec<ReferenceInForeign>`, one a sample in the cohort's
order. `REFERENCE_IN_FOREIGN_UNMEASURED` moves to `misplacement_table.rs` beside `foreign_share`.

### 4.4 The parameters file

The file already has a `[misplacement]` section (`src/calling/parameters_file/mod.rs:1387-1451`;
spec `parameters_file.md` §3.4a), written today only by the first pass. **`estimate-parameters` now
writes one row per read group of every deep sample**, with its classes, and nothing for shallow
samples. Format 14 becomes **15** (`FORMAT_VERSION`, `mod.rs:302`), adding to
`MisplacementReadGroupRow`:

| key | type | meaning |
|---|---|---|
| `fitted_by` | string, `estimate_parameters` or `first_pass` | which command wrote the row. Missing reads as `first_pass`, which is what every format-14 row is. |
| `expected_reference_in_foreign` | number, optional | `E[1 − p]` the foreign share was divided by; written on `estimate_parameters` rows |
| `reference_in_foreign_positions` | integer, optional | the positions it was averaged over |

Existing keys keep their meaning, per read group: `fitted_from` is `own_reads` or `no_floor` on an
`estimate_parameters` row; `foreign_share_from` is `floor` wherever `s` is written, also when batches
were given (`contamination` then describes a shallow read group whose slot `c` fills).

**Validation** (`src/calling/parameters_file/validate.rs`, beside the format check at `:1223`): an
`estimate_parameters` row has `fitted_from` `own_reads` or `no_floor`; a `first_pass` row in a
format-15 file never has `own_reads` and never a `foreign_share`; one row per read group.

### 4.5 Tests

- **`E[1 − p]`**: a hand-built cohort of censuses where one sample is homozygous alternative at
  positions of planted frequencies gives the mean computed by hand; one sample alone, or no such
  position, gives 1/3 with a count of 0; a position homozygous alternative in every sample counts
  with `1 − p` near 0.
- **The fit from the census equals the fit from the same sites**: `fit_own_reads` on
  `SampledSites::fit_sites()` after an encode and decode equals the fit on the sites before, to the
  bit.
- **The command, end to end** on a small read-stray cohort fixture with one deep and one shallow
  sample: the file holds `estimate_parameters` rows for the deep sample's read groups and none for
  the shallow one; rows are in sample-name and header order; a psp set walked without the read-stray
  model gives no `[misplacement]`.
- **The file**: format 15 round-trips the new keys; a format-14 section reads with `fitted_by =
  first_pass`; each validation refusal has a test.

### 4.6 What step 2 hands step 3

The parameters file's `[misplacement]` section, read as today into
`crate::calling::parameters_file::Misplacement`, with one filter added:

```rust
impl Misplacement {
    /// The rows `estimate-parameters` wrote, with their classes: the deep read groups' tables,
    /// floors and foreign shares.
    pub fn fitted_by_estimate_parameters(&self) -> Misplacement;
}

pub const FITTED_BY_ESTIMATE_PARAMETERS: &str = "estimate_parameters";
pub const FITTED_BY_FIRST_PASS: &str = "first_pass";
```

Step 2 is complete without step 3: today's first pass scores with every table absent and then
writes the whole section with its own fit (`misplacement::write_into`,
`call_from_psps/misplacement.rs:166-171`), replacing the new rows. The calls of a full run are
unchanged; what changes is the file `estimate-parameters` writes.

### 4.7 Built (2026-12-17): where the build departs from §4.1–§4.6

Step 2 is built: `src/cli/estimate_parameters/misplacement.rs` (the fit and the rows),
`src/parameter_estimation/joint/reference_in_foreign.rs` (`E[1 − p]`), the format-15 keys, their
validation and `Misplacement::fitted_by_estimate_parameters` in `src/calling/parameters_file/`, and
`OpenPspCohort::misplacement_shapes` (`src/run/psp_caller.rs`), which `MisplacementPlan::of` now
reads too. Departures:

1. **`call-from-psps` reads only the `first_pass` rows until step 3** (`fitted_by_first_pass`,
   `src/cli/call_from_psps.rs`). §4.6 says the first pass replaces the new rows, which holds where
   the autozygosity step runs. A calling pass that runs without it (`PVC_AUTOZYGOSITY=off`, a file
   at another ploidy, or `PVC_AUTOZYGOSITY=use` on an `estimate-parameters` file) reads the file
   as `estimate-parameters` wrote it, and would have scored deep read groups with their tables.
2. **One validation rule waits for step 3**: that a `first_pass` row in a format-15 file never says
   `own_reads` and never holds a foreign share. The first pass still writes such rows for deep
   samples, into the format-15 file `estimate-parameters` wrote; with the rule, the calling pass
   would refuse its own first pass's file. The format-14 refusal of §7, question 5, is also step
   3's, in the reader.
3. **`E[1 − p]` is measured only where it is wanted**: `JointFitConfig::reference_in_foreign_for`
   names the deep samples, and a run with none, or a cohort of one, skips it. The frequency `p`
   starts at the read share with the error taken out and is refined by at most 5 rounds of the
   fixed point, stopping once no position moves by 10⁻⁴; each sample is scored at the mean of its
   read groups' fitted error rates (its sections are pooled), with likelihoods taken in logs.
4. **A row's `sites` is the number of sites the census's sample stands for** (each kept site times
   its weight), where the first pass wrote the sites offered. The two are equal wherever the
   sample stayed under its bound.
5. **`foreign_share_from` on an `estimate_parameters` row without `s`** is `contamination` where the
   contamination fit measured that read group, `none` otherwise.
6. **Bands are runs of consecutive deep samples, at most 8**, so a shallow sample's sites are never
   decoded.
7. **`PVC_MISPLACEMENT_DUMP` is written by both commands until step 3**: `estimate-parameters`
   dumps each deep read group's sites; the first pass still dumps its own.
8. **The end-to-end test does not walk a cohort without the read-stray model**: `PVC_READ_STRAY` is
   read once a process. Such a census keeps no sites, and the command then writes no section,
   the same path as a cohort with no deep sample.
9. **`--call-satellites` now changes the parameters file**: a walk that stores the satellite keeps
   the sites inside it in the site sample, so `psps_written_with_call_satellites_fit_to_the_same_file_as_without`
   compares `[misplacement]` on its own (same rows, no fewer sites) and the rest of the file whole.
10. **The checksums in `src/cli/cross_platform_digests.rs` were re-recorded**: the parameters
    files differ only in `format_version` and the section's note (put back, the old checksums
    return), and the VCFs only in the parameters file's md5 on the `##pvcParameters` line.
11. **The leave-one-out frequency moved to `parameter_estimation::leave_one_out`**: `E[1 − p]`
    reads `frequency_without_sample`, and `parameter_estimation` may not import from `calling`
    (`tests/module_architecture.rs`). `calling::local_inbreeding::model` re-exports both functions,
    so its callers are unchanged.

**Not done here**: the census-side amendments of §6 (`parameter_prepass_joint_records.md` §5,
§6.2, and `psp_census_pair.md`'s version table) belong to step 1; step 3 made them.

## 5. Step 3 — `call-from-psps` scores the first pass with the deep tables

### 5.1 The first pass

Where the psps were walked under the read-stray model, the first pass builds its
`ReadStrayParameters` from `numbers.misplacement.fitted_by_estimate_parameters()` through the
existing `ReadStrayParameters::from_section` (`src/calling/read_stray.rs:141`) instead of `absent`
(`call_from_psps.rs:813-831`). Deep read groups are then scored with their table, which also turns
the mapping-quality contrast off for them (`read_stray.md` §7), and with `s`; shallow read groups
with every entry absent, as now. A `first_pass` row left in the file by an earlier run is ignored
here.

**A deep read group with no `estimate_parameters` row is refused**, naming the sample and saying to
run `estimate-parameters` with this build: a new `ReadStrayParametersError` variant. This is the
answer for a format-14 file (§7, question 5).

### 5.2 The collector and the section

- `FirstPassCollector` keeps only the settled-sites route. Its own-reads arm (`sampled`,
  `sampled_sites`, `reference_in_foreign`, `misplacement_collector.rs:159-164`, `276-298`) and
  `contamination_fitted` go; `finish(shapes)` fits the shallow cohort read groups.
- `section_of` (`call_from_psps/misplacement.rs:92-158`) builds the section from the file's
  `estimate_parameters` rows, copied as they are, and the collector's rows, marked `first_pass`, in
  the same order as today: sample name, then header index. `foreign_share_from` is decided per read
  group (`floor` where the row has `s`; `contamination` where the run's contamination section
  measured that read group; `none` otherwise) instead of from the run-wide bool at `:111-117`.
- `write_into` replaces the section as now; the `estimate_parameters` rows go back unchanged, so a
  second run of `call-from-psps` on the same file reads the same deep tables.

### 5.3 The estimator chosen per read group in the read likelihood

At `generic.rs:1162-1166` and `1408-1412` the condition becomes the read group's own:

```rust
// The floor's s where the read group has one; otherwise the contamination mixture's c, which is
// zero for a read group the contamination fit did not measure (read_stray.md §5.1, amended).
let foreign_share = stray.and_then(|tables| tables.foreign_share(observation.read_group));
```

The row already uses one mixture or the other, never both (`match foreign_share`, `generic.rs:1208`,
`1463`): with `s`, `(1 − s) · own + s · u`; without, `(1 − c) · own + c · q(o)`. So a deep read group
whose contamination was also fitted (batches given) has its `c` ignored on SNP/indel reads, and no
read counts twice. Its `c` still applies at repeat tracts. The run-wide machinery that sizes the
contaminant tables (`src/calling/inference/summarise_condition.rs:2317-2322`, `2583-2591`,
`2876-2879`) is untouched: it depends on whether any read group has `c`, which does not change.

### 5.4 The inbreeding segments' fingerprint

The segments file is bound to a digest of the parameters file without `[autozygosity]` and
`[misplacement]` (`parameters_digest_of`, `src/cli/call_from_psps/autozygosity.rs:236-242`), because
both were written by the first pass. The deep rows now shape the segments and come from
`estimate-parameters`, so the digest keeps the `estimate_parameters` rows and drops only the
`first_pass` ones. A new `estimate-parameters` run then makes segments fitted under the old floors
stale, as any other change to its numbers does.

### 5.5 `PVC_FLOOR_FIRST`

**Removed.** The first pass now scores with the deep tables on its only walk, which is what the
switch's second walk did; the two differ only in where the tables were fitted. Going with it:
`floor_first_from_environment` and its call (`call_from_psps.rs:482`, `499-521`, `572-585`) and
`Pass::First::scored_with_tables` (`:589-601`, `:813-821`, `:846-853`). The design note's §6 remains
the record of what it measured. `PVC_MISPLACEMENT_SITES` moves to the gatherer (step 1).

### 5.6 Direct mode

No change to `call_from_alignments.rs`. With every table absent (`:597-607`), `foreign_share` is
`None` for every read group, so §5.3's line gives the contamination branch everywhere, as today.

### 5.7 Tests

- **The row**: a read group with `s`, in a run whose contamination mixture gives other read groups
  `c`, is scored with `s` and its own `c` ignored; a read group without `s` is scored with `c`; a
  run with no `s` anywhere gives rows identical to today's.
- **The first pass reads the deep tables**: a fixture cohort with one deep sample: the first pass's
  emission for the deep sample equals the one computed with its `ReadStrayParameters` from the file,
  and differs from the one with every table absent where the sample's `s` is planted large.
- **A deep sample without a row is refused**, naming the sample and `estimate-parameters`.
- **The section**: `estimate_parameters` rows survive the first pass unchanged; `first_pass` rows
  are replaced on a second run; `foreign_share_from` per read group in a batched run with one deep
  and one shallow sample is `floor` and `contamination`.
- **The segments' fingerprint**: changing a deep row's floor changes it; changing a settled-sites
  row does not.
- **Unchanged outputs**: the repository's oracle checksums under `PVC_READ_STRAY=off`, and direct
  mode's, are the old ones.
- The collector's two existing tests (`misplacement_collector.rs:452-553`) keep passing with the
  `contamination_fitted` argument removed.

### 5.8 Measurements (on rick, after asking)

The four arms of the design note's §6, from regenerated psps, against option B's numbers:

1. 30x, 10 % contamination in three samples, no batches: the run calls; false heterozygotes in
   inbA04, inbC04 and outA02 near option B's 6, 5 and 38.
2. 30x, 2 to 5 % in five samples: near option B (3 → 2).
3. F2 at 30x: calls as before (80,134 true heterozygotes found, 522 false).
4. HG002 30x: vcfeval as before; `call-from-psps` time near the 14.5-minute first pass plus the
   16-minute calling pass, without the 14.7-minute second walk; `estimate-parameters` time, with
   the fit's share of it.

And two the design note did not run:

5. The structured simulation at 30x **with** batches: the deep samples now on `s` instead of `c`;
   false heterozygotes against the batched arm of §6.
6. **The two routes side by side**: each deep read group's floor and `s` from step 2 against those
   today's first pass fits on the same psps, on the structured simulation and HG002. This is the
   check on §3.2 and §4.3.

### 5.9 Built (2026-12-17): where the build departs from §5.1–§5.7

Step 3 is built: the per-read-group choice in `src/calling/likelihood/generic.rs`, the first pass's
rows and the refusal in `src/cli/call_from_psps.rs` and `src/cli/call_from_psps/misplacement.rs`,
the settled-sites-only collector in `src/calling/misplacement_collector.rs`, the fingerprint in
`src/cli/call_from_psps/autozygosity.rs`, and the format-15 rule in
`src/calling/parameters_file/validate.rs`. `PVC_FLOOR_FIRST` and `Pass::First::scored_with_tables`
are gone. Departures:

1. **The refusal judges the file's content, and a file a calling run wrote is not refused.** §5.1
   refuses every deep read group without an `estimate_parameters` row. Two repository tests hand
   back as `--parameters` the file a calling run logs, which never carries `[misplacement]`; the
   first pass then adds the shallow rows, and the calling pass would have refused the file the
   first pass had just written. So the rule (`refuse_a_file_without_the_deep_rows`) refuses a file
   of a format before 15; a deep read group whose only row another command wrote (the section an
   earlier build's first pass left); and a deep read group with no row where the section holds
   `estimate_parameters` rows for others (a file fitted for other psps). A deep read group with no
   row, in a section without `estimate_parameters` rows or a file without the section, is scored
   with its table absent, as under `--defaults`. The cost: a format-15 file `estimate-parameters`
   wrote over psps walked *without* the read-stray model, used with psps walked again *under* it,
   is not caught. Both passes apply the rule, and since it reads only the file, they agree.
2. **The refusal also runs on the calling pass**, not only the first pass, so a run with the
   autozygosity step off is refused the same way.
3. **The calling pass reads every row**, `first_pass` and `estimate_parameters` alike (§5.1 names
   only the first pass's filter): after a first pass the section holds the deep rows unchanged and
   this run's shallow rows.
4. **`FirstPassCollector::offer` lost its contig and position arguments**: they keyed the deep
   samples' site sample, which the collector no longer keeps. `finish` returns outcomes for the
   shallow read groups only, and `ReadGroupOutcome` has no foreign share.
5. **The dumps** (§4.7 item 7, §3.6a item 4): `PVC_MISPLACEMENT_DUMP` is written by
   `estimate-parameters` alone (`dump_fit_sites` moved to `src/cli/estimate_parameters/misplacement.rs`),
   the only place deep read groups are fitted. `PVC_MISPLACEMENT_SITES` moved to the gatherer
   (`src/run/misplacement_sites.rs`) and now writes every sample's offered sites during
   `generate-psps`, shallow samples included, with each sample's own read-group ids.
6. **The first-pass test (§5.7, second item) compares two first passes, not a pass against a
   hand-built emission.** On the deep-plus-shallow fixture of step 2's end-to-end test, a file with
   `s = 0.3` planted on the deep rows moves the deep sample's emission likelihoods and leaves the
   shallow sample's byte-identical (`the_first_pass_scores_a_deep_sample_with_its_foreign_share`).
   Recomputing the emission from `ReadStrayParameters` would re-run the same code path. **No
   segments' switch count is shown**: no repository fixture is contaminated, and the fixture's 600
   bases hold too few sites for segments.
7. **`TheRunsNumbers` carries the file's format version** (`parameters_format`), for the format-14
   refusal; `None` under `--defaults`.
8. **The checksums in `src/cli/cross_platform_digests.rs` were re-recorded**, all six. In the three
   parameters files only the `[misplacement]` rows moved: every sample of these fixtures is deep, so
   the rows are now the `estimate_parameters` ones (with `fitted_by`, `E[1 − p]` and its position
   count; `sites` the sample's own sites, 1 to 3, where the first pass counted the cohort's, 2 or
   21). Every row was and is `no_floor`, with no table and no `s`. In the three VCFs only the
   `##pvcParameters` md5 moved. Direct mode has no checksum of its own there; `mode_equivalence`'s
   tests, which require direct mode and psp mode to write the same VCF, pass unchanged.

### 5.10 Measured on rick (2026-12-18, be986714 against 62832742 and the earlier runs)

Every psp regenerated (census 6); read-stray model on. Scores are SNP calls from
`benchmarks/cohort_groups/structured_sim/score.py`; "false" is a true homozygote called heterozygous.

**Structured simulation, 30x (48 samples).**

| cohort | option A, no batches | option A, batches | extra walk (9ee1a59f) | old route, no batches | contamination model, batches |
|---|---|---|---|---|---|
| 10 %: false in the 8 contaminated samples | 54 | 44 | 51 | refused | 73 |
| 10 %: true hets found, of 1,562 | 1,529 | 1,528 | 1,528 | — | 1,537 |
| 2–5 %: false in the 5 contaminated samples | 3 | 2 | 2 | 3 | 7 |
| clean samples: false (both cohorts) | 5 | 5 | 5 | 5 | 5 |

The 10 % cohort calls without batches (27 samples with segments, 21 not inbred); 62832742's first pass on
the same psps still refuses (inbC04, 31.1 switches a megabase).

**F2 at 30x (50 samples).** 522 false hets in every arm; 80,134 true found (80,135 with batches).

**Foreign shares, census against the first pass, same psps (2–5 %).** conA1 2.55 / 2.56 %, conA2 3.86 / 4.02 %,
conB1 2.33 / 2.35 %, conB2 4.07 / 4.13 %, conC1 3.41 / 3.51 %: at most 4 % of the share apart. Floors differ
by more than 1 Phred in 3 of 48 samples, all clean with floors near 1e-4 or below (admBC1 7.4 Phred: share
0.005 % against 0.03 %); the census keeps about 2,400 sites a sample against the first pass's 3,660.
On the 10 % cohort the census gives 13.5, 12.2 and 11.3 %, against 14.0, 13.0 and 11.6 % from the first
pass's floor in the earlier run.

**HG002 30x (vcfeval, confident regions, SNP+indel).**

| run | allele mode: false | missed | F | genotype mode: false | missed |
|---|---|---|---|---|---|
| option A (be986714) | 6,370 | 36,426 | 0.9945 | 10,757 | 37,484 |
| 62832742 on the same psp (first-pass table) | 6,822 | 35,138 | 0.9946 | — | — |
| previous run (dc7bf9d8 psps) | 6,822 | 35,138 | 0.9946 | 11,375 | 36,361 |

62832742 reproduces the previous run exactly, so the whole change is the table fitted from the census:
452 fewer false, 1,288 more missed. Floor 0.042 % against 0.037 % (0.55 Phred). But the lower classes
differ by 0.9–3.4 Phred: mate-in-place classes higher in the census fit (MAPQ 50–59: 2.80e-2 against
1.40e-2), mate-elsewhere classes lower, and the top class with the mate elsewhere 4.0e-3 against 1.9e-3.
The census also holds about 30 % more reads in the MAPQ 20–29 classes (395,465 against 305,469 with mate
in place) at a similar top-class count (37.3 M against 37.5 M). So the two routes do not see the same
reads at low mapping quality, which the end-to-end test of §3.6 (a fixture without low-MAPQ reads)
could not catch. Not yet diagnosed.

**Time and size, HG002.** generate-psps 5 h 59 min (5 h 46 min before); census 17.8 MB (14.9 MB before);
estimate-parameters 7 min; call-from-psps 43.8 min (first pass 22.4) against 43.6 min for the previous
run and 36.3 min for 62832742 on the same machine the same day — no second walk. The simulations:
E[1 − p] 37–39 s, call-from-psps 78–114 s.

### 5.11 The census sites go through the first pass's site test (2026-12-19)

**The cause.** The census admits more sites than the first pass it replaced: on HG002 30x chr20,
233,456 against 105,452, the first pass's a strict subset with the same reads by class at every
shared site. The extra sites are those the first pass's last test drops: it keeps a two-allele site
only where the frequency loop puts half a copy of the alternative or more
(`carries_the_alternative`, `src/calling/local_inbreeding/first_pass.rs`; applied at
`src/run/callers/two_allele_sites.rs`). §3.2 left that test out because `generate-psps` has no
fitted error model, and estimated the sites it would let through at about 1 in 10; they were more
than half. They look like sequencing errors, such as 20 reference reads and 3 alternative ones.
Fitted as sites, they moved HG002's lower-MAPQ classes by 1 to 3.4 Phred (§5.10: 452 fewer false
calls, 1,288 more missed).

**The fix (the owner's option A).** `estimate-parameters` applies the test to each deep read group's
census sites before fitting its table (`src/calling/census_site_copies.rs`, called from
`src/cli/estimate_parameters/misplacement.rs`). Each site is scored as the first pass of a run of
the sample alone scored it: the evidence goes through calling's own `two_allele_site_likelihoods`
under the run's fitted calibration, contamination and prior seed, with the read-stray tables absent
and every sample at `F = 0`, and the answer through `carries_the_alternative`. The census format
does not change. A progress line per read group says how many sites were kept and dropped;
`PVC_MISPLACEMENT_KEPT_SITES=<path>` writes the kept sites in the columns of `generate-psps`'s
`PVC_MISPLACEMENT_SITES`, except that the census keeps no position: the contig column is `.` and
the position column is the site's index among the read group's census sites.

**One assumption had to be added.** The census keeps one base error a class, the read-weighted
mean of the reference and alternative reads' errors; calling scores the two alleles' reads each at
their own. Scored at the mean, a site whose alternative reads are of low quality has them scored
better than they are: 15 reads at Q35 and 5 at Q10 become 20 reads at Q16 and the site is kept,
where calling drops it. So the mean is split back: the reference reads are put at the read group's
typical error (the median class error at its sites where four reads in five or more show the
alternative, which are homozygous for it), and the alternative reads take the rest of the mean. On
the test fixture below, scoring at the mean kept 3 of the 5 sites the first pass drops (5 reads at
Q10, 4 at Q15 and 3 at Q20, each among reads at Q35); with the split, none.

**How close it is to the first pass, measured on a fixture.** A one-sample psp of the varying cohort
with seven positions where 2 to 5 of the 20 reads show one wrong base at Q10 to Q35, three
positions where all 20 do, and the sample's own heterozygous site
(`run::gatherer`, `the_census_sites_the_site_test_keeps_are_the_first_pass_s`). The census keeps 11
sites; `walk_two_allele_snp_sites` offers 6; the census's sites the test keeps are those 6, reads and
error to the bit. The probe's shapes, one top-MAPQ class at one error (`census_site_copies` tests):
20 reference and 3 alternative reads give 0.76 copies at Q30 (kept), 0.003 at Q20 and 0 at Q13;
20 and 5 give 1.00, 0.99 and 0.03; 26 and 3 give 0.05, 0 and 0.

**What still differs from the first pass**, none of it measured on a real sample yet:

1. **Per-class mean errors**, split back by the assumption above. Where the reference reads are
   the low-quality ones, their error is charged to the alternative reads; with several
   alternative reads that keeps the site (10 and 10, two reference reads at Q10, puts the
   alternative reads at Q17), so only sites with few alternative reads can be lost this way.
2. **One MAPQ a class**: each read is put at its class's middle MAPQ (the read group's top MAPQ for
   the top class), so the MAPQ contrast between a class's reference and alternative reads is lost.
3. **No per-read misplacement weight**: the psp's `ln(1 − d)` sums are not in the census, so every
   read counts as placed by its own copy.
4. **One read group at a time.** The census keeps each read group's sites apart and without
   positions, so a sample with several libraries is scored on each library's reads alone. A site
   where a library shows no alternative read is dropped from that library's sites even when the
   sample carries the alternative. HG002 has one read group; a deep sample spread over many
   shallow read groups (several reads a position each) would lose many real heterozygous sites
   this way, and the measurement on such a sample is still to make. The repository fixtures give
   every alternative read of sample `one` to its first read group, so its second read group's row
   now counts 0 sites.
5. **The cohort.** The first pass kept a site where any sample of the cohort carried half a copy,
   so a sample homozygous for the reference there was offered it. The census never kept such
   sites, and this test, which sees one sample, cannot put them back. For the same reason a
   contaminated read group's contaminant frequency is taken from the sample's own reads, not from
   its sequencing batch.

**Checksums** (`src/cli/cross_platform_digests.rs`), all six re-recorded. In the three parameters
files only `[misplacement]` rows' `sites` moved: sample `one`'s second read group from 1 to 0
(item 4 above), and in the 21-sample cohort ten further samples' from 2 or 3 to 1, each keeping its
heterozygous site and losing the sites where the fixture's scattered errors put two reads of one
wrong base (18 and 2, 15 and 2, all at Q35). Every row was and is `no_floor`, so nothing is scored
differently; with the test made to keep every site, the old checksums return. In the three VCFs only
the `##pvcParameters` md5 moved.

**Still to do: measure on rick** — HG002 chr20 against 62832742's first pass, comparing the kept
sites (`PVC_MISPLACEMENT_KEPT_SITES` against the first pass's `PVC_MISPLACEMENT_SITES` at that
commit) and the table.

### 5.12 The filter measured on rick (2026-12-19, 3774f26c)

**chr20, HG002 30x**: the misplacement table fitted from the filtered census against the first pass's
(62832742) and the unfiltered census's, on the same psp. Below the top MAPQ the filtered table is within
0.3 Phred of the first pass's in every class (unfiltered: up to 1.6 Phred). The two top-MAPQ values did not
move with the filter: the floor 3.65e-4 against 2.86e-4 (1.1 Phred), the top class with the mate elsewhere
1.58e-3 against 1.41e-3 (0.5 Phred). Likely cause, not checked: the census's bounded sample is drawn before
the filter, so after it the fit reads 48,790 sites where the first pass reads 105,452.

**HG002 30x, whole genome** (vcfeval, confident regions, SNP+indel, all calls):

| table | allele mode: false | missed | F | genotype mode: false | missed |
|---|---|---|---|---|---|
| census, unfiltered (be986714) | 6,370 | 36,426 | 0.9945 | 10,757 | 37,484 |
| first pass (62832742; previous run) | 6,822 | 35,138 | 0.9946 | 11,375 | 36,361 |
| census, filtered (3774f26c) | 7,208 | 34,592 | 0.9946 | 11,877 | 35,931 |

Floor 0.033 % (first pass 0.037 %, unfiltered 0.042 %). The filtered census lands on the other side of the
first pass: 386 more false, 546 fewer missed. Across the three tables F stays at 0.9945–0.9946 while the
false and missed counts move by a few hundred to a thousand: the calls follow the table's sampling of sites
more than the fit's precision suggests. estimate-parameters 411 s; call-from-psps 33 min 51 s (rick at
load 8 from other work).

**The structured simulations with the filter** (2026-12-20, from option A's psps): every score of §5.10 is
unchanged. 10 %: 54 false hets in the 8 contaminated samples without batches, 44 with; 2–5 %: 3 and 2; clean
samples 5; F2 522 false, 80,134 true found. Foreign shares within 0.01 point of §5.10's (inbA04 13.53 %,
inbC04 12.24 %, outA02 11.29 %, conA2 3.85 %). The filter matters where the census holds error-like sites;
these simulations' deep samples have few.

## 6. Spec amendments

| document | section | amendment |
|---|---|---|
| `read_stray.md` | §3.3, "Where it is fitted" | Deep samples: fitted in `estimate-parameters` from a site sample each psp's census keeps; the amendment of 2026-12-13 against the census stands for the 2 million shared positions, which this does not use. Shallow cohort samples: the first pass, as now. Replaces "In the first build, the first pass's own likelihoods use the stated values": the first pass scores deep read groups with their tables. |
| `read_stray.md` | §5.1 | The slot is chosen per read group: `s` wherever the read group has one, `c` otherwise; batches no longer decide it for a deep sample. Repeat-tract reads take `c` only. |
| `read_stray.md` | §5.2 | `E[1 − p]` in a cohort is averaged over the census's kept positions, not every two-allele site. |
| `read_stray.md` | §6 table | `t_k`, `h_k`, `φ`, `s`: "`estimate-parameters` (deep samples), `call-from-psps`'s first pass (shallow cohort samples)". |
| `read_stray.md` | §9, unit test 5 | "Where batches are declared and contamination fitted, `s` is absent" becomes: a read group with `s` is scored with `s` alone, one without it with `c` alone. |
| `read_stray.md` | §11 reuse map | The fit's sites: the census's site sample for deep samples. |
| `parameters_file.md` | §3.4a | Written by two commands; the `fitted_by` key and the two `E[1 − p]` keys; format 15; `foreign_share_from` per read group; the segments' fingerprint keeps `estimate_parameters` rows. |
| `parameters_file.md` | §3.4 | A deep read group may carry both a measured `c` and a floor `s`; SNP/indel reads take `s`. |
| `parameter_prepass_joint_records.md` | §5, §6.2 | A third section kind, one per read group, holding the misplacement site sample; census version 6. |
| `psp_census_pair.md` | the version table near line 188 | Version 6. |

The parameters-file format history in `src/calling/parameters_file/mod.rs:298-302` gains version 15,
and the census version history in `census_file.rs:84-89` gains 6.

## 7. Risks and open questions for the owner

1. **The census route sees a different set of sites than a cohort's first pass** (§3.2): the
   sample's own variant sites without the frequency test, and without the cohort's sites where only
   others carry the alternative. *Recommendation:* accept it, and let measurement 6 decide. The
   floor is learned from alternative homozygotes only, which both routes see alike; HG002, the
   case the floor was tuned on, is already a run of one sample. If the floors differ by more than
   about 1 Phred at the top class, the frequency test can be added in `estimate-parameters` with the
   fitted error rates, without touching the census.
2. **`E[1 − p]` rests on about 1,000 positions of a human sample instead of every homozygous site.**
   A mean of values between 0 and 1 over 1,000 positions is known to a few per cent of itself, and
   `s` inherits that. *Recommendation:* accept it, and write the position count into the row so a
   thin estimate is visible. If measurement 6 shows `s` moving by more than 10 % of itself, the
   remedy is more positions: the other samples' counts at a deep sample's own homozygous sites are
   not in any census, so `E[1 − p]` can only be averaged over positions every census keeps. Widening
   that set is a separate change.
3. **A deep sample with batches keeps `c` at repeat tracts and uses `s` elsewhere.** The alternative
   is to leave deep samples out of the contamination fit (a new not-identified reason), which
   removes all contamination modelling from their repeat-tract reads. *Recommendation:* keep the
   contamination fit unchanged. It also leaves `c` in the file beside `s`, a check of one against
   the other on every batched run.
4. **The census gathers the site sample for every sample, shallow ones too** (2.4 to 4.8 MB a read
   group at most; less at low depth). The alternative is to gather only at 15x or more, which saves
   that space on shallow cohorts but puts the 15x threshold into `generate-psps` as well, and a
   later change to it would make every psp stale. *Recommendation:* gather for every sample.
5. **A parameters file of format 14 with read-stray psps.** It has no `estimate_parameters` rows,
   so the first pass has no deep tables. Falling back to today's behaviour would keep the own-reads
   code in the first pass for one release. *Recommendation:* refuse, naming `estimate-parameters`.
   Every psp has to be written again for census 6 anyway, and `estimate-parameters` with it.
6. **The fingerprint's later design** (`read_stray_fingerprint.md`, step 6) moves the decision of
   which reads are fingerprinted from the walk to calling. The census keeps the walk's class codes,
   so its site sample would then hold the prototype's classes. The floor pools fingerprinted and
   unfingerprinted top-class reads (`table_of`, `misplacement_table.rs:592-604`), so the floor and
   `s` are not affected; the fingerprinted classes' own rates would be. *Recommendation:* nothing
   now; step 6's plan says how the census learns the decision.
7. **Should `s` enter the joint fit** (error rates and the excess of homozygotes, now that it is
   known before them)? The owner's earlier answer was later and measured on its own (design note
   §5, question 3). *Recommendation:* not in this build.
8. **Per-chromosome `call-from-psps` jobs** (`--regions`) each fit their own tables today, from their
   own chromosome. With this build every job reads the same genome-wide deep tables from the file;
   shallow cohort tables are still fitted per job. *Recommendation:* no action; recorded because it
   changes the deep tables of such runs.
9. **The time of the fit moves to `estimate-parameters`.** It is the same fit on the same bound the
   first pass runs today, which there runs one read group after another
   (`misplacement_collector.rs:355-371`); here it runs a band of samples in parallel. Measured in
   measurement 4. *Recommendation:* no action unless it is slow.
