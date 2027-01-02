# ng — the hidden-duplication filter: dropping calls that a collapsed paralog explains better than a variant

*Status: draft, 2026-09-06 — the design settled with the owner in the conversation preparing this
port. Built: `src/paralog/` and `src/run/paralog_filter/`. Consumes [`window_coverage.md`](window_coverage.md), which produces the numbers
this scores. The statistics are production's, ported unchanged: the model is
[`doc/devel/specs/hidden_paralog_filter.md`](../../specs/hidden_paralog_filter.md), reformulated
for one sample up by
[`hidden_paralog_single_sample_scoring.md`](../../architecture/hidden_paralog_single_sample_scoring.md);
this document does not re-derive either and cites them where the model is meant. Implementation
plan: [`../impl_plan/hidden_paralog_filter.md`](../impl_plan/hidden_paralog_filter.md). No
architecture document: §3's type blocks are the code shape the plan cites. This is
[`ng_proposal.md`](ng_proposal.md)'s step 11a.*

---

## 1. What this is

**A filter that removes calls better explained by two reference-collapsed gene copies piling their
reads onto one position than by a real variant.** A hidden duplication shows two footprints — a
sample's read depth around the locus is about twice its one-copy level, and the fixed difference
between the two copies reads out as a heterozygote — and the strongest evidence is the two together:
*the heterozygous samples are the over-covered ones.* Production's spec §1–§3 says why coverage is
the one signal that does not also flag an introgression, and this document takes that as settled.

Per written record, the filter computes a likelihood ratio between two stories over every sample's
coverage and allele counts, estimates from the whole run how common paralogs are, turns each ratio
into a probability, and drops — or, on request, tags — the records above a false-discovery cut the
operator sets. Default target: about 1 record in 100 of those removed was a real variant.

**What ng changes about production's filter is where its numbers come from and when they are
known, not what it computes.** Production fits each sample's coverage model at reader-open from a
histogram the pileup stored, scores every record inline, and spills once. ng has no stored
histogram: [`window_coverage.md`](window_coverage.md) accumulates it during the calling pass, so the
model exists only when that pass ends, and the filter becomes three passes over the called records
instead of two (§2). In exchange it runs identically in both modes.

### 1.1 Goals

1. **Production's statistic, bit for bit** — the same per-locus likelihood ratio on the same
   inputs, so the tomato2 validation and the single-sample reformulation carry over.
2. **Both modes, one path.** Direct mode and psp mode run the same three passes on the same
   numbers.
3. **One sample to several thousand, three reads to three hundred**, each end with a stated
   behaviour (§4).
4. **Drop by default; tag on request.** A dropped record leaves its parameters in the header; a
   tagged one carries its score.
5. **Every written record is scored, on coverage and allele balance**, repeat tracts included
   (§3.2). Repeat tracts are first-class.
6. **Memory flat in the record count and in the sample count**: one record in hand at a time,
   plus per-sample constants and one number per record.
7. **Off means off**: with the filter disabled the run writes byte for byte what it writes today.

### 1.2 Non-goals, and what this does not do

- **No new statistics, with two exceptions.** The likelihood ratio, the prior's estimation, the
  FDR curve are copied from `src/paralog/`, and every record goes through them as production's
  biallelic SNPs do. The exceptions are the allele term's dispersion (§3.2, adopted 2026-10-21)
  and the duplication rate estimated per window of the genome rather than once for all of it
  (§3.3, adopted 2026-10-23).
  Production's binomial was tuned on tomato2 at about six reads a sample; at 300x it was checked
  only for overall accuracy on the 100-region GIAB panel, which holds too few duplicated sites to
  show what the split does there.
- **No mapping-quality term in the score.** `MQDIFF` is already an INFO field
  ([`vcf_output.md`](vcf_output.md) §6) and stays a downstream signal, for production's reason:
  it is shared with introgression.
- **No per-sample inbreeding derivation.** ng's parameters file already carries a fitted
  coefficient per sample ([`parameters_file.md`](parameters_file.md) §3.5); the filter reads it.
- **No histogram in the psp** — [`window_coverage.md`](window_coverage.md) §8.
- **It does not decide which loci exist.** The keep rule and everything before a record is
  built are the merge's ([`cohort_merge.md`](cohort_merge.md) §4.3).

### 1.3 Vocabulary

The model's terms — relative copy number, σ₀, the SFS prior, `F`, the empirical-Bayes prior π,
FDR and q-value — are defined in production's spec §0 and are used here with those meanings.
Three that this document adds:

- **The spill** — an ephemeral file, written once and read twice, holding every record the run
  would have written together with what the filter needs to score it. It exists because a
  record's verdict depends on every other record's score (§2).
- **Pass one, two, three** — the calling pass that writes the spill; the scoring pass that reads
  it, computes every likelihood ratio and calibrates; the writing pass that reads it again and
  applies the verdict.
- **A generic locus** and **a repeat tract** — the project's existing pair. A generic locus is
  anything that is not a tract: a SNP of any allele count, an insertion, a deletion. Both are
  scored on coverage *and* allele balance (§3.2); the pair matters to the spill only for the
  writer's ordering rule (§3.4).

---

## 2. Where it sits — three passes, and why not two

**The verdict on the first record depends on the last record's score.** The prior π is fitted by
an EM over every record's likelihood ratio, and the FDR cut is a quantile of the resulting
posteriors, so no record can be dropped or tagged until all have been scored. Production's module
doc says it in one line: the filter "cannot fit in the current single streaming pass"
(`d9e7b076:src/var_calling/paralog_filter/mod.rs`). Something must hold the
records between scoring and verdict; production holds them in a spill file, and so does ng (§3.4).

**Production scores inline and needs one spill read; ng cannot, and needs two.** Production's
per-sample coverage model is fitted at reader-open from the psp's stored histogram, so a worker
scores each record as it is called and the spill carries the ratio
(`d9e7b076:src/var_calling/paralog_filter/write_pass.rs`). In ng the
histogram is complete only when the calling pass ends ([`window_coverage.md`](window_coverage.md)
§1), so:

| pass | reads | does | holds |
|---|---|---|---|
| **one** — calling | the sources, as today | writes each record and its per-sample window pairs to the spill; the cache accumulates the histograms | the cache's per-sample state |
| *between* | the histograms | fits each sample's coverage model | one model per sample |
| **two** — scoring | the spill | scores every record; folds each ratio into the LR histogram; estimates π; builds the FDR curve; resolves the cut | one `f64` per record |
| **three** — writing | the spill | applies the verdict to each record and writes the survivors | one record |

The extra pass is one sequential read of a file about the size of the VCF, which the owner priced
as small beside the psps. The trailer histogram would buy it back and is deferred for the reason
[`window_coverage.md`](window_coverage.md) §8 gives.

**Both modes reach the filter through one function.** Direct mode and psp mode already share
[`call_cohort_from_sources_handing_each_record_over`, `callers.rs`](../../../../src/run/callers.rs),
which hands each assembled record to a sink in genome order. With the filter on, that sink is the
spill writer; with it off, the VCF writer as today. The histograms come out of the cache with the
sources when that function returns.

---

## 3. The design

### 3.1 The per-sample coverage model — production's fit, copied

**What one copy's depth looks like in this sample, as a function of GC** — the one-copy depth
level, a GC-bias multiplier, and σ₀, the scatter of a one-copy window's relative depth. Fitted per
sample from its histogram by `SingleCopyCoverageModel::fit`, `coverage_model.rs` (`d9e7b076:src/paralog/coverage_model.rs`),
copied into ng with its configuration and its tests. Its defaults — the single-copy band
`0.4..1.6`, the minimum bin count 50, the smoothing window, the mode/median guard `[0.5, 1.5]`,
the overflow guard at a fifth — are **inherited from the tomato2 prototype and production, not
re-measured**.

**σ₀ is the band's spread plus the reads' own noise** (2026-11-01). The fit measures the
spread of one-copy windows as 1.4826 times the median absolute deviation of relative depth
inside the single-copy band, and adds in quadrature the variance a window's mean depth has from
which reads landed in it: for reads of span `L` in a window of `W` bases at one-copy depth `d`,
`L·(W − L/3) / (W²·d)` while `L ≤ W` (0.27/d for 150-base reads), and `(L − W/3) / (L·d)` past it.
`L` is the sample's mean read span, the depth it reported summed over the rises in that depth
(`CoverageByGcHistogram::mean_read_span`); with no rise at all the term is left out.

*Why.* A window's mean depth averages over the reads covering it, not over its 500 positions —
about three reads at 1×, ten at 3× — and the band `0.4..1.6` cuts away exactly the tails that
noise produces (44 windows in 100 fall outside it on a tomato accession at 1×). Without the term σ₀
came out 0.22 where the windows scatter by 0.78, every sample's ordinary depth noise read as extra
copies, and on 57 tomato accessions at 1× the filter fitted a duplication rate of 0.95 and dropped
95 records in 100. The term is 0.27 at 1×, 0.009 at 30× and 0.0009 at 300×, against a band
spread near 0.17² = 0.03 on a deep sample, so it acts where depth is low and nowhere else. The
measurements are in `doc/devel/reports/ng_dup_filter_read_sampling_2026-11-01.md`.

**A rejected fit is not an error.** The fit refuses a sample it cannot anchor — no windows, a
peak in the bottom bin, a mode/median ratio outside the guard, too many windows past the
histogram's range — and production carries such a sample as *absent*: it contributes no coverage
evidence to any record (`d9e7b076:src/var_calling/paralog_filter/prepass.rs`). ng
does the same, and **the run report names each rejected sample and the reason**, so a run over a
cohort whose fits all failed says so rather than silently filtering nothing.

**When**: once, between pass one and pass two, from the histograms
[`window_coverage.md`](window_coverage.md) §3.5 hands over.

### 3.2 What is scored, and with what — decision: every record, on coverage and its read split

Per record, per sample, the scorer takes four numbers
(`SampleObservation`, `locus_score.rs` (`d9e7b076:src/paralog/locus_score.rs`)): the relative
copy number, the ALT reads, the total reads, and the sample's inbreeding coefficient.

- **Relative copy number** = the sample's window mean depth at the locus, divided by the model's
  expected one-copy depth at the window's GC
  (`relative_copy_number`, `coverage_model.rs` (`d9e7b076:src/paralog/coverage_model.rs`)).
  The pair comes from the spill; **a sample with an absent pair, or no model, is absent** from
  the record's score.

  **One depth for the whole locus, however many positions it occupies — and the stored number
  already is one.** What each record carries per sample is the *mean* read depth of the window
  centred on its first base ([`window_coverage.md`](window_coverage.md) §3.5), so it is a
  per-position figure already and nothing has to be divided by the span. The window is 500 bases
  wide, so for a SNP, an indel or an ordinary tract the choice of base inside the span moves the
  window by a fraction of a percent of its width. It is a real approximation for a long deletion,
  where the choice of end moves the window appreciably and where the deletion itself depresses
  depth across its own span in exactly the samples carrying it — which is not a duplication
  signal. That is why D4 counts deletions apart from tracts.
- **Inbreeding coefficient** — ng's own, per sample: the parameters file's `[inbreeding]` row,
  fitted per sample from runs of homozygosity by the pre-pass and exposed as
  [`RunParameters::inbreeding_coefficient_by_sample`, `run_parameters.rs`](../../../../src/calling/run_parameters.rs).
  Production replaced its per-individual estimate with one cohort number because the
  heterozygosity proxy it had was divergence-contaminated (single-sample doc §5); ng has the
  quantity production wanted, and the copied scorer already takes it as a per-sample slice.
- **ALT and total reads — this is where the record's kind enters, and it is the one decision
  here that goes beyond production.** Production scores only **biallelic SNPs** — one reference
  base, one single-base alternative — and never flags anything else
  (`is_biallelic_snp`, `calibrate.rs` (`d9e7b076:src/var_calling/paralog_filter/calibrate.rs`)),
  because its allele term models a SNP: a real heterozygote sits near half, a collapsed copy's
  difference at `m/T`. The owner's ruling is that repeat tracts are first-class and the filter
  must apply to them.

  **Every record is scored on both signals, repeat tracts included** (owner, 2026-10-10; first
  decided 2026-10-08 on branch `tract-ceiling`, which called each STR segment both ways and was not
  merged — this rule was ported from it alone):
  `alt_reads =` the sum of every alternative's reads, `total_reads = AD[0] + alt_reads`, from the
  record's sample column ([`SampleReadCounts::allele_reads`, `vcf/mod.rs`](../../../../src/vcf/mod.rs)),
  however the record was called. A sample with `total_reads == 0` is absent from the score, as in
  production. **Alternatives are pooled**, which the H2 story permits unchanged: it asks whether
  the non-reference share sits at some whole `m/T`, and two copies of three carrying two
  *different* non-reference bases give the same two-thirds as two copies carrying one.

  **Why a repeat tract's split is read, though slippage smears it.** The scorer's allele half
  compares two stories about *which allele a read carries*: under a real heterozygote the reads
  split near half, under a collapsed duplication at some whole `m/T`. Both assume a read's allele
  is observed correctly, and at a repeat tract it is not always: slippage during amplification
  makes a read report a tract one or two units from the molecule it came from. Until 2026-10-08 a
  tract was therefore scored on coverage alone — the same likelihood with the allele counts
  marginalised out (owner, 2026-09-07). But the STR path spells a segment whole, so a SNP inside
  a segment is written as part of an STR record's alleles, and scoring that record on coverage alone
  takes away the allele evidence the same SNP would have as a generic record — above all the
  homozygous-alternative veto, since a sample confidently carrying only the alternative is close to
  impossible under a collapsed duplication. Measured on branch `tract-ceiling`, whose combined STR
  records carried those SNPs the same way: on 63 tomato accessions, 135 SNP genotypes GATK also
  calls were lost to STR records the filter dropped (at SL4.0ch02:14821092 the STR record's
  likelihood ratio was 7.8; the generic record for the same SNP passed); scored from the split, 10
  were. What it does on main's own STR records is measured in the port's report. The run calling every STR segment as generic ground,
  which scored every segment from its split, had been the best of the routings measured on tomato
  and on GIAB's STR segments.

  **Stutter moves reads between the two counts, and the score allows for it** — see *What stutter
  moves* below (2026-12-31). Until then the filter allowed 1 read in 100 to disagree with a
  homozygote everywhere, and took the rest for an extra copy.

  **Why not production's rule.** A collapsed duplication leaves the same coverage footprint at a
  tract as at a SNP, and a filter that never looked at tracts would leave every such tract in the
  file while dropping its SNP neighbours. **What is unmeasured**: whether the depth of the wide
  kinds is biased — and the two wide kinds are biased *differently*, so they are counted separately
  (step D4). A tract's observation depth runs below its read depth
  ([`window_coverage.md`](window_coverage.md) §3.1); a deletion depresses depth across its own span
  in the samples that carry it, by construction.

- **How the split is scored.** Under both stories, a sample's split is scored as a
  beta-binomial with the story's share as its mean and a fixed dispersion ρ = 0.0015: the
  correlation between two reads at one site. A real heterozygote's reads do not split like
  independent coin tosses at exactly ½; library amplification, mapping and the local sequence
  make some sites lean one way. On clean GIAB ground at 300x the lean widens the binomial's
  variance by 1.5 (ρ 0.0012 to 0.0017 in three samples), and no heterozygote of 1,096 fell
  below an ALT share of 0.35. The same ρ applies to the homozygotes' error share ε and to every
  collapsed configuration's `m/T`, because read sampling does not depend on which copy a read
  came from. ρ is fixed: below 30 reads it widens the binomial by under 5% and cannot be
  measured, and the three samples agree. It becomes fitted, per sample from records at ALT
  shares 0.25 to 0.75 with 50 reads or more, if a second high-depth dataset with a different
  library preparation scatters more than twice as widely.

  **What the split may say on its own.** At high depth a split that a single copy cannot
  produce is evidence of another copy's reads even at normal window depth, and the filter
  removes such records: on GIAB at 300x every false SNP it removed sat at 0.70 to 1.28 copies.
  The dispersion bounds that evidence to about 1/ρ reads' worth (670) and no more. It is not set
  larger to make depth the gate again, for the reason production's §7 kept the depth likelihood
  Normal: the tail is the signal. Introgressions stay safe because they are single copy, so
  their reads split like any heterozygote's, which is what the one-copy story now describes.

  **What it costs, stated.** A real heterozygote whose short reads include another copy's
  reads (a sample-specific duplication, a long tandem repeat) looks like a false call to one
  sample's depth and split, and may be removed. GIAB's own short-read callers are filtered at
  such sites. At one sample nothing in this score separates the two.

  *Adopted by the owner 2026-10-21 (§11); until then the split was a strict binomial, as in
  production.*

- **What stutter moves between reference and alternative** (built 2026-12-31). A read that
  stuttered shows another length than its molecule. If that length is a listed allele, `AD` counts
  the read there; if not, the read is in no `AD` entry and the filter never sees it. So the filter
  needs two shares per sample and record, not the stutter level:

  - `s_ref`: of the counted reads of reference molecules, the share counted to an alternative;
  - `s_alt`: of the counted reads of alternative molecules, the share counted to the reference.

  At a run of 18 Gs where 20 reads in 100 lose or gain a base, a record that lists 17 and 18 has an
  `s_ref` of about 0.15 (only the losses are listed); one that lists 17, 18 and 19 has about 0.18;
  and one that lists 18 and 10 has almost none.

  **Where they come from.** Calling already computes how probable each listed allele's bases are in a
  read of each other listed allele: the STR read model, with the stutter fitted for the read
  group, the motif length and the molecule's own repeat count (`read_likelihoods.md` §4). The shares are
  that model with no wrong bases in it, `E(shown | molecule)`, for the alleles the record writes:

  ```text
  s_ref = Σ_{j ≠ ref} E(j | ref) / Σ_j E(j | ref)
  s_alt = Σ_a w_a E(ref | a) / Σ_a w_a Σ_j E(j | a)        a over the alternatives, j over all alleles
  ```

  Where calling has no fitted stutter for a class it uses a default model, and so does this.
  `w_a` says which alternative the sample's alternative molecules are: the expected copies of each in
  the sample's genotype posterior, or the cohort's where the posterior holds no alternative at all.
  Two alternatives differ much here: one base short of the reference loses many reads to it,
  eight bases short loses none. **A sample with several read groups** gets the mean of its
  groups' shares, weighted by the reads each group has in `AD`.

  **How they enter the score.** With ε = 0.01, the allowance for wrong bases and wrong mapping, which stays:

  | who | expected alternative share, before | now |
  |---|---|---|
  | homozygous reference | ε | ε + s_ref (1 − 2ε) |
  | heterozygote | ½ | ½ (1 − s_alt) + ½ s_ref |
  | homozygous alternative | 1 − ε | 1 − ε − s_alt (1 − 2ε) |
  | extra copy, m of T alternative | m/T | (m/T)(1 − s_alt) + (1 − m/T) s_ref |

  Both stories get the same allowance, with or without segments. With both shares at zero the score is
  the previous one, bit for bit: every SNP and indel outside an STR segment, every flank record
  (§3.8), and every STR record whose alleles differ only by substitutions. (A SNP written out of an STR
  record's flank bases shows that record's score, so its `PARALOG_LR` can change.)

  **At very high stutter** `s_ref + s_alt` approaches 1, every row of the table has the same share, and the
  read split says nothing: only depth is left. **At one read a sample** the shares change the score
  little per sample, and over a cohort they add up.

  **What it does not correct.** The stutter is the one fitted for the class (read group, motif length, repeat
  count), not this locus's own. A locus that stutters well above its class still shows some excess.

- **What the samples with one copy may show, in a run with duplicated segments**
  ([`segments_file.md`](segments_file.md); built 2026-12-27). In production's duplication story every
  sample without the extra copy shows the reference. In a run with segments the samples without it
  have a genotype like any other sample's, `0/0`, `0/1` or `1/1`, in the proportions that the
  allele's frequency and the sample's inbreeding give; the frequency is integrated over, as in the
  real-variant story (`ParalogModelParams::one_copy_samples_carry_either_allele`). At
  SL4.0ch01:6,044,394, 21 of 63 tomato accessions are `T/T`, 18 are `C/C`, and 22 are heterozygous at
  1.8 times the usual depth: production's story cannot explain the 18 and keeps the site, and this one
  removes it.

  **When it is used:** duplicated segments were looked for when the parameters were fitted, whether any
  was found or not. They are not in a cohort of fewer than five samples, or with `estimate-parameters
  --no-duplicated-segments`, and there the filter is production's.
  Until 2026-12-31 any file changed the model: for three tomato accessions, one without a single
  segment took the records that pass from 2,631 to 2,186. `resume-calling` takes the same decision
  from its scratch directory.

  **A sample left out in its duplicated segment** has no reads in the record, so it is absent from the
  score, like any sample with `total_reads == 0`.

- **A record with no alternative allele is not scored.** A refused tract written `ALT .` with
  every sample no-called ([`vcf_output.md`](vcf_output.md) §8) establishes nothing to flag.

**The score itself** is `score_locus_for_paralogy`, `locus_score.rs` (`d9e7b076:src/paralog/locus_score.rs`)
with its per-pass `ParalogScorePrecompute` (`d9e7b076:src/paralog/locus_score.rs`), copied. Its
constants — the carrier copy numbers `{3, 4, 6, 8}`, the winsor cap at four copies, the grids,
the pseudocount — are production's (`d9e7b076:src/paralog/mod.rs`),
**prototype-tuned on tomato2 and inherited**. A record with no usable sample is unscored, which is
*kept, never flagged*: its ratio is `NaN`, which the histogram refuses to fold and the verdict
never flags (`ParalogCalibration::flags`, `calibrate.rs` (`d9e7b076:src/var_calling/paralog_filter/calibrate.rs`)).

### 3.3 From scores to a cut — production's prior and FDR, then a rate per window

**The run-wide rate.** Pass two folds every finite ratio into a fixed-size histogram of ratios
(`ParalogLrHistogram`, `prior.rs` (`d9e7b076:src/paralog/prior.rs`)), estimates π from it by
EM (`ParalogPrior::estimate`, `prior.rs` (`d9e7b076:src/paralog/prior.rs`)), builds the
tail-FDR curve over the same bins (`ParalogFdrCurve`, `prior.rs` (`d9e7b076:src/paralog/prior.rs`)),
and resolves the least-stringent ratio at which the FDR meets the target
(`lr_threshold_for_fdr`, `prior.rs` (`d9e7b076:src/paralog/prior.rs`)). All copied. When the
EM does not converge the prior falls back to `0.03`
(`DEFAULT_FALLBACK_PARALOG_PRIOR`, `calibrate.rs` (`d9e7b076:src/var_calling/paralog_filter/calibrate.rs`)),
the run warns, and the header says so.

**Pass two also keeps every record's ratio in memory** — one `f64` per record, in spill order —
so pass three applies the cut to the value the histogram was built from rather than re-scoring.
That is production's own argument for storing the ratio: the cut then matches the histogram *by
construction*. Forty megabytes at five million records, flat in the sample count.

**A rate per window — the default since 2026-10-23.** Hidden duplications cluster: long stretches
of a genome hold almost none and a few hold many. One run-wide π is therefore too high in the
clean stretches, where it lifts real variants over the cut, and too low in the dense ones. So pass
two re-estimates the rate locally
([`windowed_prior.rs`](../../../../src/paralog/windowed_prior.rs)):

1. **Each contig is cut into bins of 10,000 bases**, and every record in a bin shares one rate.
2. **A bin's rate is estimated from the records within half a window of the bin's centre** —
   25,000 bases either side at the default window of 50,000 (`--hidden-dup-window`, §3.6) — by
   the same EM that gives π.
3. **The estimate is pulled toward a typical window's rate**, as if 10 extra records sat in every
   window at that rate. A window holding few records keeps about the typical rate; one holding
   hundreds keeps its own. The typical rate is found by doing this once with π as the anchor and
   taking the median of the bins' rates; every bin is then estimated again, pulled toward that
   median. Where windows hold too few records to move far from π, the median stays near π and the
   filter behaves as with π as the anchor. *Since 2026-11-01; until then the anchor was π itself.*
4. **Each record's posterior is σ(LR + logit π_b)**, with π_b its own bin's rate. That is the
   `PARALOG_POST` written (§3.5).
5. **The cut** ranks the records by posterior, highest first, and flags the longest run from the
   top whose mean chance of being a real variant, `1 − posterior`, is at or below the target;
   records with equal posteriors are taken or left together. With one rate everywhere this flags
   what the histogram cut above flags, apart from records within about one histogram bin of it.

Pass two keeps each record's contig and position for this (12 bytes a record), then one posterior
(8 bytes a record) until pass three — flat in the sample count. The time grows with the window,
not the cohort: each occupied bin's EM runs over the records in its window. The `##paralogFilter`
line (§3.5) gains `window=`, `shrink=` (the pull, in records), `pull_to=` (the typical window's
rate every window was pulled toward) and `post_cut=` (the posterior the cut resolved to, `none`
where nothing is flagged); in a windowed run `post_cut` decides, and `pi` and `lr_cut` are the
run-wide values, which decide nothing on their own. The two rounds of bin rates double the
windowed step's time.

**Why (the owner's decision, 2026-10-23).** On GIAB HG002 chromosome 22, called as one sample, the
run-wide π is 0.13 to 0.16, while the same EM gives 0.0003 to 0.005 inside GIAB's trusted regions
and 0.33 to 0.43 outside them; inside the trusted regions 31 to 80 of every 100 records the
run-wide filter removed were real variants, against a target of 1 in 100. With 50,000-base windows,
HG002, HG003 and HG004 summed (hap.py, with pvc_eval agreeing) gained 192, 100, 48 and 17 true calls
at 5x, 10x, 30x and 300x, while false calls fell by 6 and 7 at 5x and 10x and rose by 10 and 7 at 30x
and 300x. On a simulated genome with hidden duplications absent from the reference, introgressions
and uneven coverage, one sample caught more duplication artifacts at every depth (502 → 764 of
1,401 at 3x, 2,057 → 2,418 of 2,604 at 30x) and removed fewer real variants at 100x (59 → 38); a
cohort of 20 at 3x removed fewer real variant genotypes (4,129 → 3,083), at the cost of 13 more at
10x (55 against 42 of 195,796).

**What was not tuned.** The pull of 10 records (`LOCAL_PRIOR_SHRINK_RECORDS`) and the cut rule
(`tail_fdr_posterior_cut`) are the values those measurements were taken at. The one other cut
measured — flag a posterior above the one the run-wide cut stands for — was dropped. Windows of
20,000 to 100,000 bases behaved alike; nothing outside that range was tried.

**Why the anchor is a typical window's rate (2026-11-01).** π is a mixture: on HG002 chromosome
20 one record in seven is duplication-like, nearly all outside GIAB's trusted regions, so π is
0.145 there while the median window's rate is 0.018. Pulling 10 records toward π gave every clean
window a rate of about 0.02 to 0.03 whatever its own records said (0.003 to 0.017), which lifted
moderate ratios over the cut. With the median as the anchor, HG002 called alone and scored by
vcfeval inside the trusted regions gained 33, 15 and 7 true calls at 5x, 10x and 30x and 4, 1 and 2
false ones; on clean ground the true SNPs removed fell from 79 to 53, 55 to 41 and 13 to 6, and on
GIAB's low-mappability and segmental-duplication ground the false SNPs removed went from 21 to 18,
17 to 16 and 83 to 83. HG002, HG003 and HG004 over their 100 benchmark regions at 5x to 300x, where
π is at or near zero, wrote the same calls and verdicts. On 57 tomato accessions at about 3x the
rule unflagged 13 of 22,864 records and flagged none new. The simulated genome and the chromosome-22
trio behind the paragraph above were not re-run: their data is not on the machine that measured
this ([report](../../reports/ng_dup_filter_misses_2026-11-01.md) §7).

**A window of 0 is the filter as it was before 2026-10-23**: every record's posterior uses the
run-wide π, the histogram cut decides, and the header line carries no windowed fields. It is there
to reproduce a run made before that date, or to compare the two on one's own data.

### 3.4 The spill — a framed binary file of finished lines

**Pass one writes, for each record the run would have written, a framed entry holding the
record's VCF line as the encoder produced it and what the scorer needs beside it.**

```text
entry :=
  body_bytes      varint     -- the compressed length of the body's frame
  body            one zstd frame, holding:
    contig          varint     -- the three fields the writer's ordering check reads
    position        varint     -- (`place_of`, writer.rs)
    is_repeat_tract u8         -- 0 or 1
    window_record_offset i8    -- 0 for an ordinary record; for a window record's flank changes
                                  (§3.8), the window record's place less this entry's
    line            bytes      -- length-prefixed; the record's line, no newline
    samples         varint     -- the run's sample count, dense
    per sample:
      gc_fraction   u32        -- an f32's bits; NaN = absent
      mean_depth    u32        -- an f32's bits
      ref_reads     varint     -- AD[0]
      alt_reads     varint     -- every alternative's reads, summed (§3.2)
    stutters        u8         -- 1 where stutter moves reads in some sample; 0 = no rows follow
    per sample, only where stutters is 1:
      s_ref         u16        -- the two shares of §3.2, in units of 1/65535
      s_alt         u16
  fragments_bytes varint     -- the compressed length of the fragments' frame; 0 = none
  fragments       one zstd frame: the record's reads that reach another record
                             (read phase spec §4.1), sample and fragment as steps
```

The field-by-field layout, the fragments' included, is in
[`spill.rs`](../../../../src/run/paralog_filter/spill.rs)'s header.

**The tract flag is there for the writer's ordering rule only** — a tract may share a position
with the generic locus owning its anchor base. Every record's samples have one shape (§3.2). Until
2026-10-09 a tract could be spilled with its window alone, and the flag also chose that shape.

**Why the line and not the record.** The record type has ten fields behind a constructor that
asserts every parity between them ([`VcfRecord::new`, `vcf/mod.rs`](../../../../src/vcf/mod.rs));
a codec over it is ten field codecs and a reconstruction that must satisfy every assertion, and a
field the record gains later is a field the codec silently drops. The line is the record's own
bytes: pass three writes them back unchanged except for the two columns the verdict touches, so
byte-identity for every unflagged record holds by construction, and nothing about the record's
shape has to be mirrored. The per-sample side fields are the four numbers the scorer reads,
written so the scorer never parses text.

**The codec is hand-rolled over the psp's varint primitives**
(`encode_u64_leb128`, `psp/varint.rs` (`d9e7b076:src/psp/varint.rs`)), with **the encoder
destructuring its input exhaustively** — the codebase's idiom for a struct that must not gain a
field silently ([`cohort_merge/mod.rs`](../../../../src/run/cohort_merge/mod.rs)'s `render`;
`d9e7b076:src/var_calling/types.rs`) — and **floats written by bit pattern**, so
an absent pair survives. **No manifest, no layout check, no version**: the file is created, read
twice and deleted inside one run, and its only reader is the process that wrote it. That is the
owner's ruling, and the distinction from the psp — a user-facing artifact that has to interpret
itself — is the reason.

**Where it lives**: `<output>.paralog-spill.tmp`, beside the output on the same filesystem, in the
convention the writer already uses for `<output>.tmp`. **Deleted when the run ends, success or
failure**, by a guard that runs on every exit path the process reaches; a run killed from outside
leaves it, as it leaves `<output>.tmp`.

**Each entry is compressed, as two zstd frames** (2026-11-12). Until then the file was not
compressed, on the owner's ruling that it was about the VCF's size and not worth it unless easy.
Carrying each record's reads for the genotype refinement (read phase spec §4.1) changed the size:
on 2,176 tomato samples an entry came to about 213 kB, a projected 25 to 30 TB for the genome. A
frame per entry is compressed by the thread that encodes the entry, not by the one thread that
writes in genome order, and the reads are a frame of their own so pass two steps over them without
inflating them. Measured on 6,000 real entries, an entry compresses to about 42 kB at zstd level 1
(the table in `spill.rs`).

**Alternatives that lost.** *Serde with a binary codec crate*: it would work, and what it buys —
a field cannot be forgotten — the destructure already gives without a new dependency in a manifest
where every entry carries a justification. *The VCF as its own spill*: it rewrites the file anyway,
so the I/O is the same, and it makes an uncalibrated VCF a thing that exists on disk and can be
consumed by mistake. *Holding records in memory*: the entry is per sample per record, so it is the
cohort size times the record count.

**Spill format 2 (2026-12-01)** adds `window_record_offset` (§3.8); a resume point written by a
build with format 1 is refused. **Format 5 (2026-12-31)** adds the two stutter shares: one byte a
record, and four bytes more a sample, before compression, at the STR records where stutter moves reads.

### 3.5 Pass three — the verdict, and what the file says

Per entry, in spill order, with its ratio from pass two:

- **flagged** ⇔ the ratio is finite and its posterior is at or above the windowed cut (§3.3), or,
  at a window of 0, its tail FDR is at or below the target
  (`flags`, `calibrate.rs` (`d9e7b076:src/var_calling/paralog_filter/calibrate.rs`));
- **dropped** if flagged and `--paralog-filter-tag` is not given: the line is not written and
  the drop is counted;
- **tagged** if flagged and the flag is given: the `FILTER` column becomes `hiddenParalog`, or
  `<existing>;hiddenParalog` where the record already carried a filter, and the line is written;
- **written unchanged** otherwise — except that every scored record, flagged or not, gains two
  INFO fields.

**The two INFO fields**, on every record with a finite ratio, absent on an unscored one:

```text
##INFO=<ID=PARALOG_LR,Number=1,Type=Float,Description="Log likelihood ratio of a hidden paralog over a real variant, from coverage and allele balance across samples">
##INFO=<ID=PARALOG_POST,Number=1,Type=Float,Description="Posterior probability that this locus is a hidden paralog, under the paralog rate fitted around it (over the whole run where --hidden-dup-window is 0)">
##FILTER=<ID=hiddenParalog,Description="Better explained by a reference-collapsed duplication than by a variant; tail FDR at or below the run's target">
```

`PARALOG_POST` is the id [`vcf_output.md`](vcf_output.md) §6 reserved for this document. In a
windowed run (the default, §3.3) it is the posterior under the rate of the record's own window.
The
ratio is written so that a run that drops can be audited against one that tags.

**A `PARALOG_LR` below about −35 is rounding, not evidence.** The score of a duplication that only
some samples carry needs the probability that at least one sample carries it, and the code takes one
minus the probability that none does. When that second number is 1 to all the digits the computer
keeps, what is left is rounding, about 10⁻¹⁶, whose logarithm is about −37. Six GIAB samples all
`1/1` gave −37.3 where an exact sum gives −111, and the value changes with the order of the samples.
So values in this range say only that a duplication explains the site far worse than a variant does;
they do not rank sites. No call or filter changes, because the probability of a duplication is
written as 0 either way
([finding 6](../../reports/reviews/bug_hunt_by_running_2027-01.md)).

**The header carries the run's calibration**, production's line with one addition:

```text
##paralogFilter=target_fdr=0.0100;pi=0.031250;lr_cut=4.2117;em_converged=true;samples_with_coverage_model=61/63;window=50000;shrink=10;pull_to=0.018439;post_cut=0.987654
```

Production writes the first four (`paralog_provenance`, `write_pass.rs` (`d9e7b076:src/var_calling/paralog_filter/write_pass.rs`))
because a dropped record leaves no per-record trace; the fifth says how much of the cohort the
coverage evidence rested on. The last four are the windowed rate's (§3.3): the window in bases,
the pull in records, the typical window's rate it pulls toward, and the posterior the cut resolved
to (`none` where nothing is flagged). In a windowed run `post_cut` decides, and `pi` and `lr_cut`
are the run-wide values; a run at a window of 0 writes the first five only. ng's header writes
its meta lines as `##key=value`
([`header_text`, `header.rs`](../../../../src/vcf/header.rs)); this is one more.

**The writer gains one entry point**: write a line whose contig, position and tract-ness are
given, running the same ordering check `write_record` runs
([`writer.rs`](../../../../src/vcf/writer.rs)). Patching the line touches columns seven and
eight only — `FILTER` and `INFO`, tab-separated, both always present in ng's records — and a
record whose `INFO` is `.` has it replaced rather than appended to.

**The run report** gains: records dropped as hidden paralogs, or tagged; samples whose coverage
model was rejected, each with its reason; π, the cut, and whether the EM converged.

### 3.6 The command line

| flag | default | meaning |
|---|---|---|
| `--paralog-fdr <f>` | `0.01` | the target false-discovery rate among the records removed; `0` turns the filter off |
| `--paralog-filter-tag` | off | keep flagged records, on the `hiddenParalog` filter, instead of dropping them |
| `--hidden-dup-window <BASES>` | `50000` | added 2026-10-22, default raised from `0` (owner, 2026-10-23): estimate π per window of this width rather than once for the genome; `0` is the one genome-wide π. See `src/paralog/windowed_prior.rs` |

Both on `call-from-psps` and `call-from-alignments`
(`CallFromPspsArgs`, `call_from_psps.rs` (`d9e7b076:src/pop_var_caller_exp/call_from_psps.rs`)),
under an `Advanced` heading beside the merge's knobs. The window and histogram parameters
([`window_coverage.md`](window_coverage.md) §3.6) are not exposed in this document's scope; they are
compiled defaults until a measurement says one needs to move.

**Off means the spill is never created and the sink is the VCF writer**, so a run with
`--paralog-fdr 0` is the run before this work, byte for byte.

### 3.7 The types

```rust
/// One sample's four numbers at one record, or absent.
/// Production's `SampleObservation`, copied — the scorer's input.
pub struct SampleObservation {
    pub relative_copy_number: f64,
    pub alt_reads: u32,
    pub total_reads: u32,
    pub inbreeding_coefficient: f64,
    /// What stutter moves between the two counts (§3.2); zero outside STR records.
    pub stutter: StutterShares,
}

/// What pass two needs from pass one, per sample, for the whole run.
pub struct ParalogScoringContext {
    /// One fitted model per sample, `None` where the fit was rejected (§3.1).
    coverage_models: Vec<Option<SingleCopyCoverageModel>>,
    /// The parameters file's coefficient per sample (§3.2).
    inbreeding: Vec<f64>,
    /// σ₀ per sample, `NaN` where absent — the scorer's parallel slice.
    single_copy_depth_sd: Vec<f64>,
    /// Production's per-pass tables, built once. **One departure from production:** the `N`
    /// of the SFS floor `1/2N` counts only the samples with a coverage model. A sample with no
    /// model says nothing at any record, so counting it moved every ratio when a sample with no
    /// reads joined the run (read-transform oracle, 2026-11-01).
    precompute: ParalogScorePrecompute,
}

/// One spill entry, as §3.4 lays it out.
pub struct SpillEntry {
    pub contig: ContigId,
    pub position: Position,
    pub is_repeat_tract: bool,
    /// `Some(offset)` at a window record's flank changes (§3.8): the window record is the entry
    /// `offset` places away.
    pub window_record_offset: Option<i8>,
    pub line: Vec<u8>,
    /// One per sample, in the run's order: both signals; a sample at zero total reads is
    /// absent from the score, as in production (§3.2).
    pub samples: Vec<SpilledSample>,
}

pub struct SpilledSample {
    pub window: WindowCoverage,   // the pair, NaN = absent
    pub ref_reads: u32,
    pub alt_reads: u32,           // every alternative's reads, summed
    pub stutter: StutterShares,   // the two shares of §3.2, two bytes each
}

/// What pass two settles for pass three. Production's `ParalogCalibration`, copied,
/// plus the per-record ratios in spill order.
pub struct ParalogVerdicts {
    pub calibration: ParalogCalibration,
    pub ratios: Vec<f64>,
}
```

---

### 3.8 A window record's flank changes — judged apart from its repeat (2026-12-01)

**The problem.** Since fix A, an STR record covers its repeat and up to six flank bases on each
side, its *window* (`str_bundle_loci.md` §7.2), so a SNP in those flank bases is written inside the
STR record's alleles instead of as a record of its own. The filter judges a record whole. Where the
repeat's read split looks like a collapsed duplication, the window record is dropped and a
well-supported flank SNP goes with it. On 63 tomato accessions this dropped 11 window records with
flank changes `main` wrote as records of their own and kept; at SL4.0ch04:47,169,678 a `T>G` in 24
accessions with 139 carrier reads went with a window record at a likelihood ratio of 3.9.

**The rule.** For each window record, pass one also parks its flank changes as records of their
own, one a side — what the SNP/indel path would have written there — right beside the window record
(`run/paralog_filter/flank_changes.rs`). Pass two scores them on their own read split, and leaves them
out of the fit of how common duplications are, since they are another spelling of a record already
counted. Pass three writes a flank record **only where its window record is flagged**, and then
judges it as any record: dropped (or tagged) if its own score is over the cut. A window record the
filter keeps is written as before and its flank records are not written.

**Why this, and not testing the flank part and the repeat part of the window record separately.**
Either way, a flagged repeat with an unflagged flank change has to produce a record holding the
flank change alone, so the flank record is needed in both designs. Writing it only when the window
record is flagged leaves every kept window record as it was, adds no rule for a flagged flank part
inside a kept record, and reproduces what `main` does in the one case that differs: the repeat
dropped, the flank SNP judged on its own reads.

**What a flank record holds.** An allele's flanks are its first and last bases at the reference's
flank lengths, the cut candidate selection makes; the distinct flanks of one side are the record's
alleles, trimmed to the columns where some allele differs from the reference, so only substitutions
come out. Its reads are the reads that hold that flank whole, crossing or partial, by the bases they
show — the reads candidate selection already tallies for the flank-and-repeat rule. Each sample's
genotype is its window genotype with each allele replaced by its flank; `PL` takes the best
likelihood and `GP` the summed posterior of the window genotypes that become each flank genotype;
`GQ` and `QUAL` come from those posteriors (`QUAL` no higher than the window record's); `FILTER` is
the window record's.

**An allele with no flank** — one whose runs the run parse does not place exactly between the two
cuts (an indel in a flank: its first bases are not its flank) — becomes no flank allele. Its
carriers are not called in the flank record. For `QUAL` it counts as carrying no change on this
side: the chance that no sample carries one sums, per sample, the window posteriors of genotypes
whose every allele has the reference flank or no flank, so such an allele lowers `QUAL` and never
raises it. A window genotype holding it goes to no flank genotype: its posterior is left out of
`GP` and of the called genotype's `GQ` rather than shared out, and a sample with more than 0.0005 of
its posterior there — enough to move `GP` at the three places it is written — has no `GP` or `PL`.
(Until 2026-12-05 one such allele anywhere in the window dropped every sample's rows and set
`QUAL` to 0; review `code_review_str_flanks_2026-12-05.md`.)

**Left out.** A window record widened over generic records (`str_edge_deletion_alleles.md` §5.8); and
a right-flank change on the window's last base, whose record would share a position with a deletion
starting just past the window, which the writer refuses.

**Written one record per base, and in place of the window's own flank bases** (2026-12-02). The
writer's last step splits every window record into a repeat record and one record per changed
flank base (`vcf_output.md` §3.4). A flank record written here is marked for that step (an internal
`INFO` flag it removes): it is written one record per base, and the window's own records at the
bases it covers are not, so no base is written twice. In tag mode the window's repeat record is
written tagged beside it; in drop mode only it remains.

**Placement.** A flank record at the window record's own position is parked before it, since the
writer lets a SNP/indel record and a repeat tract share a position only in that order; every other
one after it. Both are pure functions of the record, so the spill and the file do not depend on the
thread count.

**Low-quality flank bases.** The STR generator writes a window-flank base read below Phred 20 as
unknown (`N`) where it differs from the reference's base there (one that agrees keeps its letter,
since 2026-12-02), and the flank tallies count such a read for the one flank it agrees with, or for
none. Until 2026-12-01 it wrote the reference's letter there; in a homozygous carrier one or two
low-quality alternative bases then counted as reference reads, which removed the
homozygous-alternative veto §3.2 relies on (SL4.0ch01:15,078,668 `T>C`: ratio 8.6 against `main`'s
−72.6). With the base written as unknown, the window record there is no longer flagged (ratio
−28.7), and on the tomato cohort 7 of the 11 windows that change measured keep their flank change:
4 because their window record is kept, 3 through flank records. Of the other 4, one is a widened
record, and at three the flank record is flagged on its own reads. Measured in
`reports/reviews/two_alignments_fix_a_final_2026-12-01.md` and
`reports/reviews/two_alignments_fix_a_final2_2026-12-01.md`.

## 4. One sample and three thousand, three reads and three hundred

- **One sample.** No gate and no branch: the single-sample reformulation removed the
  minimum-sample count, and the score self-gates — when coverage cannot tell one copy from two,
  both stories fit the data equally and the ratio sits near zero, which never crosses a cut
  (single-sample doc §3). The SFS prior's grid degenerates to one point at `N = 1`
  (`[1/2N, 1 − 1/2N]` is `[½, ½]`); **the plan runs one sample explicitly** (step D1) because the
  copied precompute has not been exercised there. Calibration is soft — the ratio distribution is
  less bimodal, so π is noisier and the fallback fires more often — and the header says which
  happened. The rate per window (§3.3) needs no cohort: every GIAB figure behind it is one sample
  called alone, and on the simulated genome one sample at 3x caught 764 of 1,401 duplication
  artifacts with it against 502 without.
- **Three thousand samples.** Per record: 3,000 spill sample entries (about 20 bytes each) and a
  score over 3,000 samples, on one thread in pass two. The precompute tables are
  `grid points × samples`. Nothing is held across records but the ratios. **Pass two's wall at
  that size is unmeasured**; the plan measures it at 63 and reports (step D2), and parallelising
  the scoring is deferred until that number exists (§7). The rate per window adds 20 bytes a
  record and a cost that grows with the window, neither with the cohort; the largest cohort it
  was measured on is 20 simulated samples.
- **Three reads a position.** σ₀ is large, the score self-gates, and the filter removes little;
  the tomato slice at this depth is the plan's first real run. A heterozygote's allele balance
  from three reads is weak evidence and the model already weighs it as such. The allele term's
  dispersion (§3.2) barely acts here (the variance factor is 1.003 at three reads); over a cohort
  the small per-sample changes add up: on 59 tomato accessions at about five reads a sample it
  un-flags 37 of 2,914 records, all within 0.75 of the cut.
- **Three hundred reads a position.** The histogram's depth axis scales with the sample
  ([`window_coverage.md`](window_coverage.md) §3.4), so the fit is not rejected for range as
  production's was on a 100× human sample. HG002 is the plan's check that the fit accepts and the
  verdicts are sane (step D3). **Until 2026-10-17 that scale came from the run's first 10,000
  windows**, and a GIAB run over chromosome 22 alone at 201–223 reads a position had every
  sample's fit refused for range; the scale is fitted from every window since
  ([report](../../reports/ng_coverage_depth_scale_2026-10-17.md)). **At this depth the split
  alone can decide a record at normal window depth, and that is intended** (§3.2): it is how the
  filter removes false calls on duplicated ground whose extra reads did not raise the window's
  depth. The dispersion caps how far. The rate per window removed fewer real variants here too:
  at 100x on the simulated genome, 38 instead of 59 for one sample; at 300x on GIAB, 17 more true
  calls and 7 more false ones over the trio.

## 5. Cross-cutting concerns

- **Memory** — one spill entry in hand at a time in passes one and three; the ratios (8 bytes a
  record) and the per-sample context through pass two, and with the rate per window a contig and
  position (12 bytes a record) in pass two and a posterior (8 bytes a record) until pass three. The
  histograms are
  [`window_coverage.md`](window_coverage.md)'s and are dropped once the models are fitted.
- **Time** — two sequential reads of a VCF-sized file, and one score per record. Unmeasured; the
  plan reports pass shares on the tomato slice.
- **Errors** — a spill write or read failure is a `RunError` naming the file; a rejected fit is
  a reported fact, not an error; EM non-convergence is a warning with a fallback. A run that
  fails after pass one deletes its spill on the way out.
- **Concurrency** — none in passes two and three; they are sequential by design and the output
  is a function of the spill's order, which is genome order. Scoring in parallel is deferred (§7).
- **Determinism** — the standing oracle: byte-identical output at any thread count, with the
  filter on and off. Passes two and three cannot break it, but **the windows the records carry
  into the spill can**: they are measured during calling, whose building regions narrow as the
  thread count grows. Until 2026-11-01 a record beside ground dropped for depth could carry an
  absent window at some counts and a real one at others (`window_coverage.md` §3.3); on HG002
  chr20 at 30x that left 9 more records unscored at two threads, which moved the fitted rate
  from 0.145137 to 0.145070 and every record's `PARALOG_POST` in its fifth or sixth digit. The
  oracle therefore compares one thread with several counts, not one.

## 6. Traps — what will bite the coder

1. **~~Do not skip a zero-read sample at a repeat tract.~~** *Struck, 2026-10-09.* It guarded the
   coverage-alone score of a tract, whose samples carried no read counts; every record now carries
   them (§3.2), so a sample at zero total reads is one that observed nothing, everywhere.
2. **~~The SNP test reads the record's alleles before padding.~~** *Struck, 2026-09-07.* Which
   signals a record carries was decided by `is_repeat_tract`, and since 2026-10-09 every record
   carries both (§3.2), so no test looks at an allele at all and there is nothing to get
   wrong about `VcfRecord::alleles()` being the span's own sequences while `REF`/`ALT` gain an
   anchor base at encode time.
3. **`F` per sample, and the slice's length is the cohort's.** The scorer returns a neutral
   score on a length mismatch rather than failing (`d9e7b076:src/paralog/locus_score.rs`).
   Build the slice from the parameters file in the run's sample order and assert the length.
4. **`NaN` is *unscored*, and it must stay `NaN` through the spill, the ratio vector and the
   verdict.** Any step that turns it into zero makes a record with no evidence look neutral and
   fold it into π.
5. **Byte-identity is by construction only for the columns the verdict does not touch.** The
   oracle is: filter on, at a target no record reaches, then strip the two INFO keys — the result
   must equal the filter-off file exactly (§9).
6. **The writer's ordering check must still run in pass three**, from the three head fields the
   entry carries; bypassing `write_record` must not bypass its check.
7. **A pre-existing `FILTER` value is joined, not replaced.** A record on `EMNoConv` that is
   also flagged carries both, `;`-separated, which the VCF grammar allows and ng's header
   declares.

## 7. Reuse map

| what | existing code | how it is reused |
|---|---|---|
| the model constants and grids | `d9e7b076:src/paralog/mod.rs` | copied into `src/paralog/`, production untouched |
| the coverage model fit | `d9e7b076:src/paralog/coverage_model.rs` with its tests | copied; reads ng's histogram type, which is production's shape |
| the per-locus score and its precompute | `d9e7b076:src/paralog/locus_score.rs` with its tests | copied; **the parity oracle is bit-identical ratios against production's on identical synthetic inputs** |
| the prior, the EM, the FDR curve | `d9e7b076:src/paralog/prior.rs` with its tests | copied |
| the calibration and the verdict | `ParalogCalibration`, `flags`, `posterior`, `calibrate.rs` (`d9e7b076:src/var_calling/paralog_filter/calibrate.rs`) | copied |
| the header line | `paralog_provenance`, `write_pass.rs` (`d9e7b076:src/var_calling/paralog_filter/write_pass.rs`) | copied, one field added |
| the spill's framing idea | `d9e7b076:src/var_calling/paralog_filter/spill.rs` | the shape (length-framed, written once, read twice, deleted) is kept; the payload is §3.4's, not production's record codec |
| the varint codec | `d9e7b076:src/psp/varint.rs` | called as-is |
| the sink both modes share | [`call_cohort_from_sources_handing_each_record_over`, `callers.rs`](../../../../src/run/callers.rs) | the filter is a sink; the function does not change |
| the inbreeding coefficients | [`RunParameters::inbreeding_coefficient_by_sample`, `run_parameters.rs`](../../../../src/calling/run_parameters.rs) | read as-is |
| the reference draft of the maths | `benchmarks/tomato2/src/build_paralog_lr.py`, `build_paralog_eb.py`, `build_gc_normalization.py` | what production was validated against; not an oracle for ng |

**What is not an oracle**: production's filter on the same slice. Its depth is raw depth where
ng's is observation depth, its `F` is one cohort number where ng's is per sample, and it scores
SNPs only. The plan runs both on the tomato slice as a *sanity comparison* — the flagged sets
should mostly agree — and reports the difference rather than chasing it.

## 8. Deferred, with a recommended home

- **The score's power at tracts and indels**, and whether the tract depth caveat biases it. Home: the plan's D4 measurement first; if it flags nothing or flags wildly, the
  decision in §3.2 comes back here.
- **~~A tract-aware allele term.~~** *Built 2026-12-31* (§3.2, *What stutter moves*): the generic
  term, with the reads stutter moves between reference and alternative allowed for. The stuttering
  benchmark ([`str_stutter_benchmark.md`](str_stutter_benchmark.md)) is to be run on it.
- **A locus that stutters more than its class.** The shares come from the class's fit. Home: here, if
  a benchmark shows real repeats still dropped.
- **Scoring pass two in parallel.** Home: the plan's D2 measurement decides whether it is worth
  a step.
- **A mapping-quality rescue of the diverging-paralog blind spot** — production's spec §7 names
  it and keeps it out of the score. Home: a separate filter, if ever.
- **Streaming compression of the spill** — one writer and one reader, if it proves easy.

## 9. Resolved decisions & open questions

- **Three passes, not two — resolved** (§2). The trailer alternative is
  [`window_coverage.md`](window_coverage.md) §8's.
- **A spill, not memory and not the VCF — resolved** (§3.4).
- **Lines in the spill, not records — resolved** (§3.4).
- **Drop by default, tag on a flag — resolved** (the owner, 2026-09-06). Production drops with
  no escape hatch.
- **`F` per sample from the parameters file — resolved** (§3.2).
- **Every record scored — resolved** (the owner, 2026-09-07). It is the same likelihood with the
  allele counts marginalised out where they are not read, and the owner's ruling is that tracts
  are first-class. Step D4 still counts what it flags by kind and can send it back.
- **Where the line falls — resolved, after two wrong drafts** (the owner, 2026-09-07). The first
  draft split biallelic SNPs from everything else, which was the shape of production's test rather
  than a reason. The second split one genomic position from more than one, and the owner refuted
  it: **once the depth of a multi-position locus is taken as one number for the whole span, span
  distinguishes nothing** — and a deletion's reads report their allele as directly as a SNP's, so
  it never distinguished the allele signal either. The rule is **repeat tract against everything
  else** (§3.2), because slippage is what actually stops a read reporting its allele, and it
  happens at tracts and nowhere else. Multiallelic SNPs, insertions and deletions all carry the
  allele signal. Two things fall out: the decision needs no look at the record's alleles, which
  strikes trap 2; and it needs no new field, because `is_repeat_tract` is already in the entry for
  the writer's ordering rule.
- **~~Scoring a tract on coverage alone~~** *(superseded 2026-10-08/09, below)* **is a deferral, not a verdict on its evidence** (the owner,
  2026-09-07: *"at least as a first approximation, because the STR loci with stuttering are very
  noisy"*). §8's tract-aware allele term is the piece that would use it, and D4's counts say
  whether it is worth building.
- **An STR record is scored from its read split — resolved** (the owner, 2026-10-10, ported from
  branch `tract-ceiling` where it was decided 2026-10-08; §3.2). It replaces the coverage-alone
  rule of the entry above.
- **OPEN — `N = 1`.** Leaning: the copied code handles it; step D1 is the check.

## 10. How we know it works

- **Bit-identical ratios**: ng's copied scorer against production's on identical synthetic
  inputs, over the copied tests and a randomised differential.
- **Off is byte-identical**: `--paralog-fdr 0` reproduces the pre-filter VCF on the run fixtures
  and the tomato slice.
- **Unflagged is byte-identical**: filter on at an unreachable target, the two INFO keys **and
  the filter's four header lines** stripped, equals the filter-off file. The four are the
  `##paralogFilter=` line and the three declarations §3.5 gives.

  **Amended 2026-09-07 (the owner), because as first written this could not pass.** §3.5's
  declarations are emitted only on a run where the filter ran — they have to be, or the *first*
  oracle above breaks on the header alone, and that one is what the whole plan rests on. So the
  on-run's header carries four lines the off-run's does not, and stripping `INFO` keys does not
  remove them. The two oracles as first written were incompatible; this is the one that gives
  way, because what it is really asserting is that **the filter changes no record it does not
  flag**, and the header is not a record.
- **Tag equals drop plus the tagged**: the drop-mode file is the tag-mode file with every
  `hiddenParalog` line removed.
- **Mode equivalence with the filter on**: direct mode and psp mode produce the same file
  ([`scripts/ng_mode_equivalence_oracle.sh`](../../../../scripts/ng_mode_equivalence_oracle.sh)).
- **The spill round-trips**: encode → decode equality on entries with absent pairs, `NaN`
  preserved by bits.
- **The ends of the range run**: one tomato accession; six over the two 100 kb intervals
  (`50d5d9f3:scripts/ng_fit_stage_end_to_end.sh`'s
  ground); HG002. Each reports records dropped, samples rejected, and π.

## 11. The allele term's dispersion — adopted 2026-10-21

*The owner adopted ρ = 0.0015 on 2026-10-21. Evidence:
[`ng_dup_filter_allele_balance_2026-10-21.md`](../../reports/ng_dup_filter_allele_balance_2026-10-21.md).
The text now lives in §1.2, §3.2 and §4.*

**What prompted it.** At 300x the filter removed real heterozygotes at a window depth of about one
copy, on their read split alone (report §2.2). Production's spec §7 says "a lone heterozygote at
*normal* coverage is kept", and the single-sample architecture §3 says the score self-gates because
"the reads are few". Neither holds at high depth, and neither sentence describes ng's filter. With a
strict binomial the highest score a split alone could reach at one copy's depth was 0.7 at 30 reads,
43 at 300 and 209 at 1,000; with the dispersion it is 0.7, 23 and 53.

**What was not changed.** No mapping-quality term (§1.2 stands). No change to the depth
likelihood, the configurations, the prior, or the cut. A larger dispersion that would make depth the
gate again was measured and declined (report §5.2).

## 12. The shared-difference rule — built 2026-12-06, on in every run

*Built on branch `foreign-diff`; version 2 of "called" (below) is the built-in behaviour, the
owner's choice on 2026-12-06. Evidence:
[`low_share_hets_linkage_2026-12-06.md`](../../reports/low_share_hets_linkage_2026-12-06.md) §1, §9
(the analysis) and [`foreign_diff_2026-12-06.md`](../../reports/foreign_diff_2026-12-06.md) (the
build and its measurements).*

**What it removes.** A heterozygous call two or more of whose variant read pairs share one
difference from the reference at a position where the run calls no variant, at a record whose
`PARALOG_POST` is at least 1 in 1,000. Reads from another copy of the sequence carry that copy's
own differences, and reads of a real variant do not, so two variant read pairs sharing an uncalled
difference mark the call as made by another copy. The rule alone removes more true calls than false
ones (on HG002 at 30x, chromosomes 19–22, every heterozygous SNP call: 964 true against 457 false);
`PARALOG_POST`, which this filter already writes on every record, says where the sequence is
duplicated, and the gate is what makes the rule pay.

**Where each half is computed.**

1. **The walk lists** (`src/locus_generation/pileup/shared_differences.rs`). The misplacement
   look-ahead already compares every read with the reference; each read leaves it carrying its
   substitutions at base quality 20 or more (`PreparedRead::differences`). At admission the walk
   files them under the read's pair. At each locus, for each non-reference sequence two or more
   read pairs show, it lists the positions within 800 bases of the locus, and outside it, where two
   or more of those pairs show the same base
   (`SequenceObservation::shared_differences`, at most 32, the nearest kept). **A pair's reads that
   start after the locus's last base are not counted**: they have not reached the walk when the
   locus is handed over, and holding loci back for them would hold every locus behind. The list
   depends only on the reads, so it is the same at any thread count and wherever a region starts.
2. **The list travels**: in the psp, as the body field `observation-shared-differences`
   (format 1.3); in the merge, as `SampleSupport::shared_differences`, from a sequence a sample's
   record showed whole (an allele composed read by read across several records carries none); on
   the record, as `VcfRecord::het_shared_differences` — for each sample whose genotype holds the
   reference and one alternative shown by two or more reads, that alternative's list; on the spill,
   beside the samples (since spill format 3). Only the positions travel: which read pair shows
   which of them is in the psp too (format 1.7), and calling drops it on reading.
3. **Pass three decides** (`src/run/paralog_filter/shared_differences.rs`). A listed position
   is **called** when a record the run parked covers it, `POS` to the end of `REF` — **whether or
   not this filter flags that record** (a window record's flank changes count where they are
   written). Pass two keeps every record's place for it: the contig and position the windowed rate
   keeps already, and the `REF` length, 4 bytes a record more. **The rule reads no verdict of its
   own**, so the order records are decided in cannot matter.

   *Why a flagged record counts as a call (version 2; the owner's choice, 2026-12-06).* Where this
   filter flags most records of a stretch, the few it keeps sit among positions that would read as
   uncalled, and counting flagged records as no call (version 1) would remove them for the filter's
   verdicts on their neighbours rather than for their own reads. The two versions measured:

   | | version 1 | version 2 |
   |---|---|---|
   | HG002 chr19–22, 30x: false / true heterozygous SNP calls removed (merge candidate) | 204 / 16 | 192 / 7 |
   | HG002 chr19–22, ~10x (merge candidate) | 105 / 9 | 89 / 9 |
   | simulation, sample-only duplications: false calls left at copy differences, one sample at 10x / 30x, cohort of 30 at 3x | 851 / 83 / 153 | 927 / 186 / 242 |
   | simulation: true introgression variants removed, any cell | 0 or 1 | 0 or 1 |
   | 63 tomato accessions at ~3x, parameters estimated: records removed by version 1 only, with five or more homozygous carriers | 85 of 312 | — |

   Version 1 removes about 15 more false calls on HG002, and more of a copy present only in the
   sample in the simulation: when pvc calls some of the copy's differences and this filter flags
   them, version 1 leaves them uncalled, so the reads that share them still count against the copy's
   other calls. Its cost is in thin inbred cohorts, where a real variant is mostly homozygous: the 85
   tomato records have no truth, but variant reads that map almost as well as the reference reads in
   several homozygous accessions look like real variants, and a hidden duplication large enough to
   matter is caught in a cohort by the filter itself. HG002 figures from
   [`merge_candidate_2026-12-06.md`](../../reports/merge_candidate_2026-12-06.md) (the step and the
   rule together; [`foreign_diff_2026-12-06.md`](../../reports/foreign_diff_2026-12-06.md) §3.2 has
   them without the step); simulation figures from `sim_dup_introgression_2026-12-06.md` (branch
   `sim-dup-introg`).

**Where the run did not look (2026-12-06).** A listed position outside the regions the run walked
is **unknown**: it neither makes the call fail nor counts as called. With `--regions`, pvc writes
no record outside the regions, but the reads over a call near a region's edge reach past it, so a
real neighbouring variant there used to read as uncalled and the rule removed the call. On GIAB's
tandem-repeat benchmark (HG002, 50,000 regions averaging 122 bases) at 5x, the rule removed 78 true
calls and 7 false ones; of the 64 true calls removed that match a truth variant by position, 62 had
an uncalled true variant on the same chromosome copy within 800 bases, and for only 8 of them did
one lie inside the regions. Calling the same regions widened by 800 bases and scoring only the
originals, the rule removed 0 true and 4 false calls
([`combined_tr_shift_2026-12-06.md`](../../reports/combined_tr_shift_2026-12-06.md) §4).

How it is decided. Pass three holds the regions the run walked beside each record's place (the
regions `--regions` named, or the regions the psps were written over), and asks of a listed
position, in this order: does a record cover it (called); does a walked region hold it (uncalled,
the call fails); otherwise unknown. Each is a binary search, nothing is allocated per call, and no
verdict feeds another. A resumed run reads the regions from its resume manifest; a manifest written
before they were kept has none, and every position then counts as walked, as before.

**A sample is not judged** when none of its listed positions is uncalled inside the walked regions
and at least one lies outside them. It leaves the count of samples the rule can judge rather than
counting as passing: its reads say nothing about the positions that would decide it, and counted as
passing, samples near a region's edge would outvote, on no evidence, the samples whose reads do show
an uncalled difference inside the region. At one sample nothing differs: an unjudged sample is kept
either way.

A run over whole contigs walks every position a read can show, so there nothing changes. Measured
on HG002 chromosome 20 (30x BAM thinned to 10x, 4 threads): the VCF body is byte-identical before
and after, with `--regions` naming the whole chromosome and without `--regions`. On 10,843 regions
of about 120 bases centred on every fifth GIAB heterozygous variant of chromosome 20 (1.3 Mb), the
rule removed, before and after, labelled by the GIAB truth (inside its confident regions):

| | before: false / true | after: false / true |
|---|---|---|
| 5x (30x thinned) | 19 / 400 | 1 / 1 |
| 10x | 4 / 100 | 0 / 0 |
| 5x, gate open (a gate of 0) | 28 / 585 | 1 / 1 |

The windows are a deliberately hard case — every one holds a true heterozygote, with others within
reach of its reads — so the counts show the defect's size there, not a rate to expect elsewhere.

**One sample to thousands.** A read pair belongs to one sample, so lists are per sample. A record
goes when the samples failing the test are at least a quarter of the samples the rule can judge
there, and at least one. At one sample that is the per-sample rule. The quarter is unmeasured in a
cohort: chosen between the share of false heterozygotes behind the gate that fail (70 in 100 at
30x, 45 in 100 at 10x on HG002) and of true ones (1.4 in 100 at 30x). **Pooling read pairs across
samples** — a paralog's differences sit at the same positions in every carrier, so ten carriers at
3x would give about one sample at 30x — needs the shared positions per read pair rather than per
sample, and is not built.

**Three reads to hundreds.** At about 3x two variant read pairs over one position are rare, and the
rule removes little: on HG002, 14 false and 6 true of 44,595 heterozygous SNP calls on chromosomes
19–22. At 30x it removes 205 false and 8 true of 142,716 (both without the allele-balance step). Nothing in it grows with depth but the list's
computation, which runs only on sequences two or more pairs show.

**What it costs.** One empty `Vec` on every prepared read and one boxed slice on every sequence
observation, empty but where a variant's pairs share differences; the walk's store holds the
differing reads of about 1,800 bases a sample; the psp adds one byte a record and the list where
there is one; pass two adds 4 bytes a record.

**Removed or tagged.** As this filter: dropped by default, written on `FILTER` `foreignDiff` under
`--hidden-dup-tag`. A record this filter flags is never also judged by the rule. The run report
counts what the rule did on its own line.

**No switch of its own.** The gate is fixed at 0.001. The experiment switch that set it or turned the
rule off (`PVC_FOREIGN_GATE`) was removed on 2027-01-02, and with it a second rule, on the share of a
sample's variant read pairs that carry an uncalled difference (`PVC_FOREIGN_SHARE`; measured and
rejected, [`read_stray_fingerprint.md`](../impl_plan/read_stray_fingerprint.md), "The share rule"); the
code of both is at 50d5d9f3. The switch between the two definitions of "called"
(`PVC_FOREIGN_FLAGGED_CALLED`) was removed when the owner chose version 2.
