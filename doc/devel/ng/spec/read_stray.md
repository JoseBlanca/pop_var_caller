# ng — reads that did not come from this sample's copies of this locus

*Spec, revised 2026-12-13, branch `read-stray`. Approved by the owner on 2026-12-13, with the
open questions settled in §10. It replaces the draft of the same day built around a per-site "stray copy",
which the measurements rejected (§1.3; the draft is kept as `tmp/rs/read_stray_draft1_stray_copy.md`).
Amends [`read_likelihoods.md`](read_likelihoods.md) §2.1–§2.3 (the third term) and §3.6
(contamination), [`parameters_file.md`](parameters_file.md) §3.3–§3.4, and
[`psp_file_format.md`](psp_file_format.md). Measurements behind it:
[`../../reports/implementations/read_stray_phase1_2026-12-13.md`](../../reports/implementations/read_stray_phase1_2026-12-13.md),
called *the phase-1 report* below.*

## 1. What this is

### 1.1 The problem

A read at a locus can come from somewhere other than this sample's own two copies of the locus:

| where the read came from | what the aligner says | how often, measured |
|---|---|---|
| **another copy the reference holds** (a gene family, a segmental duplication) | a low mapping quality (MAPQ) | rises steeply as MAPQ falls; §1.2 |
| **another individual's DNA** (contamination) | an ordinary MAPQ | the same share at every MAPQ |
| **a copy the sample carries and the reference lacks** (a hidden duplication) | an ordinary MAPQ | a few sites, each with a large share of reads |

pvc uses MAPQ today, but far below what it is worth. A read's MAPQ enters its error as
`max(base error, 10^(−MAPQ/10))` (`minted_ln_read_error`,
`src/locus_generation/pileup/open_record.rs:4030-4036`). It also enters the read weight's chance of
being misplaced, discounted about 90-fold for a read without other differences
(`src/read/misplacement.rs:183-191`). Both take the aligner's number as calibrated. It is not.

### 1.2 What was measured

**The aligner overstates its confidence, and by how much depends on the read group.** On HG002 at
30x (novoalign, MAPQ up to 70), a read's chance of showing the other allele at a homozygous site,
by stated MAPQ (phase-1 report §3.7):

| stated MAPQ | 20–29 | 30–39 | 40–49 | 50–59 | 60–69 | 70 |
|---|---:|---:|---:|---:|---:|---:|
| observed, Phred | 14.4 | 20.7 | 25.6 | 27.7 | 31.4 | 34.0 |
| mate elsewhere, Phred | 8.1 | 16.5 | 14.5 | 16.0 | 19.5 | 27.3 |

On tomato at about 3x (minimap2, MAPQ up to 60), after each CRAM's own rate at MAPQ 60 is
subtracted, the excess at MAPQ 20–29 ranges from 30 to 300 per 1,000 reads across 13 BioProjects.
Within a project, CRAMs differ too, and a CRAM's rate repeats across two independent halves of the
sites: Spearman correlation 0.37 to 0.81 (phase-1 report §3.9). **So the rate belongs to the read
group**, and has to be measured on its own reads.

**A rate measured on the sample's own reads improves calls.** On HG002 at 30x, the 50,589 sites
with reads below MAPQ 60 and a truth genotype were called with the stated MAPQ and with a table
fitted without the truth (phase-1 report §3.8). Confident wrong calls fell from 6,807 to 5,509, and
confident right calls rose from 38,051 to 38,789. True heterozygotes made homozygous rose from 8 to 20.

**The fit recovers the truth.** The fitted rates match those measured with the GIAB truth within
about 1 Phred in 11 of 12 classes, once the 3 in 100 truth homozygous sites whose reference reads
are 20% or more of the site are set aside. Those look like hidden duplications, and the fit sets
them aside on its own by calling them heterozygous.

### 1.3 What was rejected, and why

- **A per-site "stray copy" told apart by the reads' signs** (mate placement, other differences,
  MAPQ). Measured truth-free on 11,128 unbalanced HG002 sites, it removed about as many true
  heterozygotes as wrong calls, and made 1,322 true heterozygotes confidently wrong (phase-1 report
  §3.6). The reason is **reference bias**. In duplicated sequence, a true heterozygote's
  alternative reads map worse than its reference reads (the minority allele is the alternative at
  91 in 100 of them). So a true heterozygote shows the same signature as misplaced reads: an
  unbalanced allele on lower-MAPQ reads.
- **A catalog of the reference's duplications.** What is a duplication depends on what the mapper
  can tell apart: the same read is ambiguous without its mate and placed with it (owner,
  2026-12-13). MAPQ is the mapper's own statement of that, so MAPQ is the signal.

### 1.4 Goals

1. **Each read's chance of being misplaced comes from a table measured on its read group**, by MAPQ
   class and mate placement, instead of from the aligner's number taken as calibrated.
2. **The share that is the same at every MAPQ is kept apart from the share that grows as MAPQ
   falls.** The first is the sample's (contamination, its own genotype differences from its group);
   the second is the mapper's (misplacement).
3. **At every depth and cohort size, the table is either measured or written as absent**, and an
   absent table leaves the stated MAPQ in force.
4. **Contamination is covered without sequencing batches**, and no read is counted twice where the
   batch-based contamination fit also runs (§5).

**Measures of success:**

- QUAL and GQ calibration by region (observed against claimed Phred, `tmp/rs/calib.py`);
- the 1,483 homozygous-alternative sites called heterozygous where DeepVariant is right or silent;
- SNPs missed at DeepVariant's false count;
- the contaminated libraries of the structured simulation without batches (440 false heterozygotes
  today; 11 with batches).

### 1.5 Non-goals

- **Telling a reference-biased true heterozygote from misplaced reads at one sample.** Measured
  (§1.3), they look the same in that sample's reads. This design gives each read an honest weight;
  it does not settle those sites. A cohort can, because a copy's difference recurs in every sample
  at a similar share and a real allele does not. That is the hidden-duplication filter's ground
  (`hidden_paralog_filter.md`).
- **Hidden duplications.** The same filter's subject. They appear here only as sites the fit must
  not learn from (§3.3).
- **The QUAL formula, the site prior and the artifact penalties.** The phase-1 report finds the
  overconfidence in the likelihoods (§3 there).
- **The STR path.** Its third term (`read_likelihoods.md` §4.5) is untouched.

## 2. Vocabulary

- **MAPQ class.** A read's stated MAPQ in a band: 20–29, 30–39, 40–49, 50–59, 60 up to one below the
  read group's highest MAPQ, and the highest MAPQ itself. The highest value is a class of its own
  because aligners give it to reads they consider unique (novoalign 70, BWA and minimap2 60), and
  it behaves differently from its neighbours in both aligners measured. Reads below 20 are dropped
  by the read filter, as now.
- **Mate placement.** *In place*: the read is paired, its mate is mapped on the same contig, and the
  fragment is 1 to `B` bases long, where `B` is the read group's fragment-length bound (§6).
  *Elsewhere*: any other paired read. *Unpaired*: a read from a single-end library.
- **Read class.** A MAPQ class and a mate placement together.
- **Misplacement table.** Per read group, for each read class, the chance `t_k` that a read of class
  `k` was placed here from another copy the reference holds.
- **The floor.** Per read group, the share of its reads that disagree with their site's genotype at
  the top MAPQ class: misreads, contamination and, in a cohort, the sample's own genotype
  differences from its group. It is the same at every MAPQ. The table holds only what rises above
  it.
- **Settled site.** A site whose genotype for this sample is near certain *before the sample's own
  reads are counted*: from the other samples of its genetic group (§3.3). In a deep sample no site is
  settled beforehand: the genotype is decided from the reads of all its read groups together (§3.3,
  amendment of 2027-01-02).
- **Absent.** Not measured. The stated value is used in its place, and the parameters file says so
  (`parameters_file.md` §5).
- Terms from the rest of pvc as before: the **read weight** `m_r`, the **third term** with `u = 1`, an
  **observation** (the walk's pooling of reads that show the same allele in one read group), the
  **psp** (`read_likelihoods.md` §2.1–§2.3).

## 3. The misplacement table

### 3.1 How a read is weighed

A read keeps the read weight's form (`read_likelihoods.md` §2.1 as amended 2026-12-11;
`src/calling/likelihood/generic.rs:1076-1081`):

```text
row term of read r  =  (1 − m_r) · this_sample(r | g)  +  m_r · u,        u = 1

m_r  =  1 − (1 − a_r) · (1 − d_r)
a_r  =  t_k                 the read group's table at the read's class k, if measured
     =  10^(−MAPQ_r/10)     the stated value, if the table is absent
d_r  =  as today            a copy the aligner could not see: π_d with the read's other
                            differences (misplacement.rs:183-208), and the reference base at
                            its sample's homozygous variants (§4)
```

`a_r` is no longer discounted by the read's matches: the table measured what a read of that class
actually does, matches included.

**The whole row, today and after.** Today a read scores (`read_likelihoods.md` §2.1, §3.6;
`generic.rs:1011-1021`, `1070-1081`):

```text
today:  (1 − m_A) · [ (1 − m_r) · ((1 − c) · own + c · q(o))  +  m_r · u ]  +  m_A
        m_r from 10^(−MAPQ/10) and π_d, both discounted by the read's matches; MAPQ also in own's error
        c only with --sequencing-batches; m_A from the mapping-quality contrast
```

After this spec:

```text
after:  (1 − m_r) · ((1 − f) · own + f · v(o))  +  m_r · u
        m_r = 1 − (1 − a_r)(1 − d_r)      a_r from the read group's table (§3.2); d_r as today plus §4
        f, v(o) = c, q(o) with batches;   s, u without (§5)
        own's error: base error only;      m_A = 0 where the table is fitted (§7)
```

So the term keeps its two slots. One is a share that is the same for every read of the read group
(foreign reads). The other is a chance per read that grows as MAPQ falls (misplaced reads). What
changes is where each number comes from.

**MAPQ leaves the read's error.** The error becomes the base error alone, from the recalibrated
table (`base_quality_recalibration.md` §3.4), floored as now at `min(m_r, 1/1000)`
(`misplacement.rs:610-634`). Otherwise MAPQ would count twice, once as an error and once as `a_r`.

> **AMENDED 2026-12-14 (owner-approved): what a read from elsewhere shows.** `u = 1` scored a read
> from elsewhere as showing whichever allele it showed with certainty. That is the same as saying
> the other copy, or the foreign DNA, carries every allele at once. Under the read-stray model it
> is replaced in both slots:
>
> - **Misplaced reads share the other copy's base at the site.** With chance `1 − δ` the other
>   copy carries the reference here, and every misplaced read shows the reference. With chance `δ`
>   it carries a variant, and every misplaced read shows a variant. `δ` is the misplacement model's
>   divergence between copies, 3 in 100 (`src/read/misplacement.rs`). Per genotype the sample's row
>   is the mixture of the two:
>
>   ```text
>   L(g) = (1 − δ) · Π_r [ (1 − m_r)·this_sample(r|g) + m_r·[o_r = ref] ]
>        +      δ  · Π_r [ (1 − m_r)·this_sample(r|g) + m_r·[o_r ≠ ref] ]
>   ```
>
>   This keeps what `u = 1` was chosen for in the 2026-12-11 amendment
>   (`read_likelihoods.md` §2.1). In a duplication where the other copy differs, every misplaced
>   read carries the variant and they are explained together, for one factor of `δ`. A true
>   heterozygote whose variant reads are well placed is no longer explained away read by read: a
>   misplaced-variant explanation now costs `δ` once. The rejected per-read alternative (the
>   reference copy's view, `X/3` per read) treated the reads as independent, and so left a
>   duplication's variant reads almost as strong as placed ones. A partial read counts as showing
>   the reference when the reference is compatible with it, and a variant when a variant is.
>   The mixture is per sample. In a cohort the other copy is the same for every sample, so this
>   counts `δ` once a sample rather than once a site.
> - **A foreign read shows a variant with the contaminant's frequency `q`, and the reference with
>   `1 − q`.** Without batches the contaminant's frequency at the site is not fitted, so `q` is a
>   constant, 1 in 3, the value measured below. A frequency per site (the cohort's, left one out)
>   would be the better value and is not built. With batches the contamination term's `q(o)`
>   applies as before.
>
> Measured on HG002 at 30x with the table learned from AA sites only and the §3.3 set-aside rule.
> Errors are SNPs, false calls plus missed, against GIAB v4.2.1:
>
> | | 50 random 1-Mb windows | 63 Mb including the neighbourhoods of the baseline's false calls |
> |---|---|---|
> | model off | 397 | 14,014 |
> | `u = 1` | 409 | 10,942 |
> | foreign `q` only | 398 | 11,081 |
> | site mixture only | 404 | 11,108 |
> | both | 394 | 11,338 |
>
> The two change little in number: each trades false calls for missed ones about one for one.
> They are adopted because they are the model `s` and `t_k` were fitted under. The fit reads a
> foreign read at an AA site as showing the reference with `E[1 − p]`, not 1, and it measures
> misplaced reads at AA sites as showing the reference. The site mixture scores each row twice; on
> one sample at 63 Mb the calling step took 16 s either way.

### 3.2 What the table holds

For each read group, one value per read class, `t_k`, with:

- its warrant: `fitted`, or `absent` with the stated value used;
- the reads and the settled sites it was measured on.

The top MAPQ class with the mate in place keeps its stated value: the floor is measured there
(§3.3, §5), so it cannot also be read as misplacement.

**Classes are pooled when too thin.** A class with fewer than 100 reads at settled sites borrows
the rate of the same class over the sample's read groups, then of its read group's MAPQ class over
every mate placement. If those fall short too, it is absent. *(Amended 2027-01-02: until then the
mate placements came first, the order of the run-class correction
(`base_quality_recalibration.md` §3.5). Where the mate lies moves the rate more than the lane does.
In the tomato SRS3394685 at 17 reads a position, reads of MAPQ 20 to 29 with the mate elsewhere are
misplaced 17 times in 100 and those with the mate in place 2. Split in 8 read groups, all eight of these
classes fell under 100 reads and took the second number.)* A sample with one read group has no
other read groups to borrow from, so nothing changes for it.

**The table never claims a read is better placed than the aligner says.** Where the fit gives
`t_k < 10^(−MAPQ_mid/10)` at the class's middle MAPQ, the stated value is kept. The middle is taken
over the mapping qualities the class can hold: its band of ten, cut at the read group's top MAPQ
and at the lowest MAPQ the walk admitted (20 by default, recorded in the psp's header as
`read-filter-min-mapq`), so a walk that admits reads from 5 has its band 0–9 read at 7, not 4.5. On HG002 at 30x
every fitted class was above its stated value. On tomato, the classes that came out below it were
within counting noise of zero excess. The rule stops a thin class from claiming better placement
than the aligner does.

### 3.3 Where it is fitted

> **Amendment, 2026-12-24 (owner's decision): the first pass runs in `estimate-parameters`.**
> The walk over the psps described below, with the inbreeding segments it serves, moved from the
> start of `call-from-psps` to the end of `estimate-parameters` (`local_autozygosity.md` §2, §6).
> Where this document says "`call-from-psps`'s first pass" read "the first pass, which
> `estimate-parameters` runs after its fits". What the pass computes did not change. Every
> `[misplacement]` row, the deep samples' and the shallow ones', is now written by
> `estimate-parameters`, and `call-from-psps` reads them all and writes none. The rows keep
> their mark of what fitted them (`fitted_by`).

**In `call-from-psps`'s first pass**, per read group. That is the walk over the psps that the
windowed inbreeding already makes before calling (`local_autozygosity.md` §2; on by default since
2026-12-13). It goes through calling's own merge, holds every two-allele SNP site of the cohort with
every sample's observations, and, where the cohort is split, each genetic group's expected copies
of the alternative allele. The table is written into the run's parameters file as a
`[misplacement]` section, as that step writes `[autozygosity]` (§6). The pass runs wherever the run
has a parameters file at ploidy 2, whether or not the windowed inbreeding is on.

*Amended 2026-12-13, while planning.* The first version of this spec put the fit in the parameter
pre-pass (`estimate-parameters`). That command reads only each psp's census: about 2 million
positions chosen alike in every sample (`parameter_prepass_census_sites.md` §5). A sample has a few
thousand variant sites among them, against the 110,000 the prototype fitted on, and a class holding
a few reads in 100 would have tens of reads. Widening the census for this would duplicate what the
first pass already reads.

*Not in the recalibration's first pass either.* That pass runs before the psp is written, one
sample at a time, so it cannot see the other samples a shallow sample depends on.

**In the first build, the first pass's own likelihoods use the stated values** (every table
absent), and so do the windowed inbreeding's segments, which are fitted from them. The table then
applies to calling. Fitting the segments again with the table is a later change, if the
measurements ask for it.

> **AMENDED 2026-12-17 (owner-approved, `impl_plan/read_stray_floor_in_census.md`): a deep
> sample's table is fitted in `estimate-parameters`, from a site sample its census keeps.** A
> sample of mean depth 15 or more is fitted from its own reads alone, so it needs no other sample's
> genotypes and no walk through calling. `generate-psps` keeps, in each psp's census, the same
> bounded sample of two-allele SNP sites the first pass keeps (one section a read group, census
> version 6), and `estimate-parameters` fits each deep read group's table, floor and foreign share
> from it, writing them as `[misplacement]` rows marked `fitted_by = "estimate_parameters"` (§6).
> The amendment of 2026-12-13 against the census still holds for the 2 million positions every
> sample keeps alike: this uses a separate, per-read-group sample of the sample's own sites, not
> those positions. **Shallow cohort samples are fitted in the first pass, as before**: their
> settled sites need the other samples' genotypes, which only the first pass has.
>
> **The first pass scores deep read groups with their tables** (step 3 of that plan, built
> 2026-12-17). This replaces, for deep samples, the paragraph above ("In the first build, the
> first pass's own likelihoods use the stated values"): the first pass reads the
> `estimate_parameters` rows, so a deep read group's reads are scored with its table (and the
> mapping-quality contrast is off for them, §7) and with its foreign share `s`, and the windowed
> inbreeding's segments are fitted from those likelihoods. A shallow read group is still scored
> with its table absent on the first pass, where its table is fitted. The first pass writes the
> section back with the `estimate_parameters` rows unchanged and its own rows replacing any an
> earlier run left. A parameters file whose section lacks an `estimate_parameters` row for a read
> group of a deep sample, or of a format before 15, is refused for psps walked under this model,
> with a message to run `estimate-parameters` again (plan §5.1, §7 question 5;
> `parameters_file.md` §3.4a).
>
> **A command that runs no first pass reads every row the file holds** (added 2026-12-20, review
> finding 16): since 2026-12-24 that is every calling command, `call-from-psps` and
> `call-from-alignments` alike. So the shallow samples' rows an earlier first pass wrote are used, and
> where none was written a shallow read group is scored with its table absent. The rows are part of
> the parameters file the user passes, each marked with what fitted it, so this is a property of
> that input, not of the run's history: the same command over the same file and psps gives the same
> calls. Reading only the `estimate_parameters` rows instead would discard tables already fitted,
> and the two calling commands read the file alike either way.

> **AMENDED 2026-12-20 (owner's decision of 2026-12-14, on merging into `principled`): the
> settled-sites route compares each shallow sample with the pooled cohort, not with its genetic
> group.** `principled` removed the first pass's group copies with the windowed inbreeding's
> group-frequency switch, so the prior below is the cohort's leave-one-out frequency
> (`frequency_without_sample_unbounded`, `src/parameter_estimation/leave_one_out.rs`), the cohort
> taken as one group. That stays until read-stray builds its own group frequencies. In a diverse
> cohort this settles fewer sites than the table below describes.

**The model** (prototype `tmp/rs/em_fit.py`, phase-1 report §3.8) is fitted at biallelic SNP sites
of the sample:

- Each site's genotype is unknown, with a prior (below).
- A read of class `k` is misplaced with chance `t_k`. Otherwise it shows its genotype's allele,
  with its base error.
- A heterozygote shows its alternative allele with a chance `h_k` per class, which lets reference
  bias grow as MAPQ falls. *(Replaced 2026-12-25, accepted 2026-12-26: the chance is one half in
  every class; amendment below.)*
- A misplaced read shows the reference base at a homozygous-alternative site. That is what makes
  `t_k` measurable there: the other copy usually carries the reference base where this sample's
  own copy has changed. At a reference-homozygous site, and in a heterozygote, the base a misplaced
  read shows is fitted, one number each.
- The fit is EM over the sites (but see the amendments of 2026-12-14 and 2026-12-25 below: the
  rate's step uses the AA genotype only, and the fit stops when its numbers stop moving).

> **AMENDED 2026-12-14 (owner-approved): `t_k` is learned from the homozygous-alternative genotype
> only.** Each round counts a class's expected misplaced reads under the AA genotype alone, and
> divides by the reads the AA genotype holds in that class (each site's reads weighted by its AA
> posterior). The other two genotypes still take part in the EM, so a site's genotype stays
> uncertain, but they no longer teach `t_k`:
>
> - **In a heterozygote, misplacement and the het's own alternative share are one quantity.** A
>   misplaced read showing the alternative with chance `v_RA` and a placed read showing it with
>   `h_k` give the same read distribution for many pairs of values, so the fit cannot tell them
>   apart, and `t_k` drifts.
> - **At a reference homozygote the site exists only because alternative reads were seen.** The
>   first pass scores two-allele sites, which are sites where some read disagreed with the
>   reference, so misplaced reads showing the alternative are over-represented there. `v_RR` went
>   to 1 and pulled `t_k` up.
>
> Measured on HG002 at 30x (`novoalign`), 50 random 1-Mb windows, one read group. As built, the fit
> gave the top class (MAPQ 70, mate in place) 3.07 in 1,000 (25.1 Phred). Counted from AA only it
> gives 3.4 in 10,000 (34.7). The phase-1 truth at MAPQ 70 was 38 to 40 Phred (§1.2). Calls in the
> windows' confident regions, SNPs, against GIAB v4.2.1: model off 108 false, 289 missed, 156 wrong
> genotypes; on as built 31, 1,090, 45; on with this rule 65, 396, 98. Over the full 63 Mb, which
> adds the neighbourhoods of the baseline's false calls, the as-built floor was 7 in 1,000 and the
> foreign share 2 in 100, so a duplication-rich region set the table for the whole genome.
>
> The 20 % set-aside rule for settled sites (below) is unchanged.

> **AMENDED 2026-12-25: the fit stops when its numbers stop moving, not on its log-likelihood.**
> With `t_k` learned from the AA genotype only, the rounds are no longer a plain
> expectation–maximisation. The genotype weights, `h_k`, `v_RR` and `v_RA` still take the EM step
> of the likelihood of all the reads, but `t_k` takes its step from the AA share of the reads and
> ignores what the RR and RA sites say about it. So the rounds do not climb the likelihood of all
> the reads, and a round can lower it: a rate set from the AA sites makes the reads at the other
> sites less probable until `v_RR`, `v_RA` and `h_k` follow it. The point the rounds come to rest
> at is the one this section describes: each `t_k` agrees with the reference reads its class shows
> at the sites believed AA, and the other numbers are the best fit of all the reads given those
> rates. It is not the maximum of that likelihood.
>
> Until this amendment the fit stopped when the log-likelihood gained less than 1 part in 10
> million in a round, which a fall always does. On ten sites built for it (five settled AA with 20
> reference reads in 200, five settled RR with 8 alternative reads in 200) the log-likelihood went
> −888.6, −517.4, −518.7 and the fit stopped after three rounds with `v_RR` at 0.898; its rounds
> come to rest at 0.394.
>
> **The rule now** (`fit_read_group`, `FittedNumbers::largest_change_to`): the fit has converged
> when one round moves
>
> - no `t_k` by more than 1 part in 10,000 of itself, which is 0.0004 Phred (rates are used as
>   Phred values, so the move is counted as a ratio),
> - no genotype weight and not `v_RR` by more than 1 in 10,000,
> - and, for every class heterozygotes hold reads of, the chance that a heterozygote's read
>   carries the alternative allele, `(1 − t_k)·h_k + t_k·v_RA`, by no more than 1 in 10,000.
>
> `h_k` and `v_RA` are watched through that sum and not one by one because the reads fix only the
> sum (first bullet of the amendment of 2026-12-14): the rounds slide along the pairs of values
> that give it for as long as they are run. Watched one by one, every fit runs to its cap.
>
> **A real fit does not come to rest, and the tolerance is set above what is left moving.** The
> slide is not exactly free: reads differ in base error, so the likelihood has a gentle slope along
> it, `v_RA` wanders up it, and the rates of thin classes follow. On HG002 at 30x (chromosomes 20
> to 22, bwa-mem2, one read group, 29,631 sites after the first set-aside) the top class's rate
> was the same to seven digits from round 20 on; a class holding 143 reads at AA sites still moved
> by 2 parts in a million a round at round 300 and by 1 at round 974, with `v_RA` gone from 0.42
> to 0.71 and still rising. That class moved 0.2 in 100 in those 950 rounds, and its rate rests on
> about 3 misplaced reads. With the tolerance at 1 in a million that fit ran to the cap; at 1 in
> 10,000 it stops after round 14.
>
> The cap is 300 rounds; a fit that reaches it is written as its last round left it and
> `estimate-parameters` warns, naming the sample and read group. The log-likelihood the fit
> reports is that of the numbers it returns and takes no part in stopping. Report, with what the
> change moved in real tables and calls: `doc/devel/reports/misplacement_fit_stop_rule_2026-12-25.md`.
>
> **Closed by the next amendment** (accepted 2026-12-26): `h_k` and `v_RA` are no longer
> fitted, so the stop test watches the rates, the genotype weights and `v_RR`, and needs no
> special case.

> **AMENDED 2026-12-25, ACCEPTED BY THE OWNER 2026-12-26: a heterozygote is stated to be half and half, the
> floor is fitted only at sites whose reads all have the top MAPQ, and a floor the reads do not
> support is not used.** Merged into `principled` 2026-12-26; report, with the measurements:
> `doc/devel/reports/misplaced_reads_and_heterozygotes_2026-12-25.md`.
>
> **What went wrong.** On tomato SRS3394598 the fit said that 48 and 50 in 100 of the
> best-placed reads of its two read groups were misplaced. A real heterozygote then
> scored as an alternative homozygote with half its reads misplaced, and calling lost it. The rates
> did not start the error; the heterozygote's fitted share did. A plant genome holds thousands of
> sites where the sample has more copies than the reference, and there the alternative is in a
> tenth to a third of the reads. No genotype of the model describes them. They went to RA, being
> nearest it, and their many reads drew `h_k` down: in SRS3394568 to 0.24 after one round and 0.10
> at the end. With RA describing sites at one read in ten, a true heterozygote was nearer AA with a
> high rate; each one AA took raised the rate and made AA fit the next one better.
>
> **What is built** (`fit_own_reads`):
>
> 1. **A heterozygote shows the alternative in half its reads, in every class, misplaced or not.**
>    `h_k` and `v_RA` are gone. The genotype is by definition one copy of two, neither number was
>    used outside the fit, and the reads could not tell them apart (amendment of 2026-12-14).
> 2. **The floor `φ` is fitted at the sites where every read has the top MAPQ.** A foreign read is
>    as likely at one site as at another, so those sites measure it as well as any. A collapsed
>    repeat's sites usually hold some reads of lower MAPQ. With point 1 alone, read groups
>    of SRS3394549, SRS3394594 and SRS3394598 still ran to a floor of 0.7 to 0.9.
> 3. **The other classes' rates are fitted at every site, with the floor's class held at `φ`.**
> 4. **The set-aside test judges a site at the foreign share `s = φ / E[1 − p]`**, not at `φ`.
>    `φ` averages over sites where the other individual carries the allele and sites where it does
>    not; at the second kind the foreign reads showing the reference are `s` of the reads. Judged at
>    `φ`, those sites of a simulated human at 200 reads were set aside as duplications.
> 5. **A floor is not used when the reads do not support it** (`MeasuredFloor::doubt`): when fits
>    started at a rate of 0.001 and of 0.25 end more than 1 Phred apart, or when `s` would be one
>    half or more. In the second case most reads would be another individual's, and the model, which
>    takes the sample's own reads to be the majority, does not describe the sample. The row says
>    `fitted_from = "floor_not_credible"`, holds no floor, no `s` and no classes, so calling uses
>    the stated MAPQ; the log names the sample and the reason; its rates are not lent to the
>    sample's other read groups.
>
> **What it does not do.** A read group with about 5 reads a site cannot tell a heterozygote from
> a homozygote with one misplaced read, and in a genome full of collapsed repeats its floor comes
> out high. With half the reads of the tomato dumps drawn at random, SRS3394549's first read group
> went from 0.003 to 0.038, which the test of point 5 lets through; both of SRS3394598's went, at
> half or a quarter, to about 0.3, which it catches. The route (table below) is chosen by the
> *sample's* depth, so a deep sample split over many lanes can hold such read groups. *(Solved for
> those samples by the next amendment: the genotypes are now judged from all the sample's reads.
> This paragraph took the fault for one of genomes full of collapsed repeats. It was not: HG002's floor
> reached 0.0086 at 4.4 reads in each read group and 0.098 at 2.2.)*

> **AMENDED 2027-01-02 (owner's decision of that day): a deep sample's genotypes are decided from all
> its reads, and each read group counts its own misplaced reads.** Reports: what was wrong,
> [`sample_over_several_read_groups_2027-01-02.md`](../../reports/reviews/sample_over_several_read_groups_2027-01-02.md);
> what was built and measured, [`lanes_fix_2027-01.md`](../../reports/reviews/lanes_fix_2027-01.md).
>
> **What went wrong.** Each read group of a sample was fitted alone. A site was kept for it only where
> its own reads carried half a copy of the alternative or more, and the site's genotype was decided
> from those reads. With two reads at a heterozygote, a read group shows the reference alone a quarter of the
> time, and those sites were dropped; the others passed for homozygotes with a misplaced read.
> HG002 at 17.5 reads a position in 8 read groups came out with 22 to 29 foreign reads in 100, and
> 2,874 of its 4,089 true heterozygous SNPs were lost.
>
> **What is built.** Lanes do differ, so each read group keeps its own rates and its own floor:
>
> 1. **The psp keeps one set of sites a sample** (`run::misplacement_sites`), at most 50,000 a tier
>    however many read groups it has, and each read group's section holds its reads at them with the
>    sites' numbers. A site is in the top tier when every read of the *sample* has the top MAPQ of
>    its read group.
> 2. **A site is kept where the sample carries the alternative** (`CensusSiteScorer`): the reads of
>    every read group are scored together, each at its own read group's calibration.
> 3. **One fit a sample** (`fit_own_reads`). A round decides each site's genotype from all the reads,
>    each at its own read group's rate, and then counts each read group's misplaced reads apart. The
>    genotype weights and `v_RR` are the sample's.
> 4. **A site is set aside on all its reads**, each expected to be misplaced as often as its own read
>    group's are.
> 5. **The reads of a class at a site share one base error, the sample's mean** (`sites_of_a_sample`).
>    With a mean for each read group, a lone low-quality misread explained itself, where among 17
>    reads it counts as misplaced, so the rates fell as the read groups grew in number. In the tomato
>    SRS3394685 at 17 reads the floor was 6.4 in 10,000 in one read group and 0.8 to 3.1 in eight.
>    With the shared error it is 2.6 to 7.0.
> 6. **A read group's reads are counted once**, so a class with fewer than 100 reads of its own
>    still borrows, as §3.2 says.
> 7. **A read group with fewer than 100 reads of the top class at alternative homozygotes gets no
>    floor**, as before (`no_floor`): calling uses its stated MAPQ and no foreign share. HG002 at 17.5
>    reads with 24 such read groups, each 0.2% of its reads, loses 1 of 4,089 true heterozygous SNPs.
>    Lending them the sample's floor was tried before point 5 was built, and as many were lost with it
>    as without it, 3.
>
> **A read group that is another individual's altogether** is marked `floor_not_credible`. Until now
> it was fitted alone, agreed with itself and looked clean. It is marked, not taken out of the calls.
>
> A sample with one read group gets the same numbers as before, to the bit.

**Which sites the table is learned from, by depth.** One rule decides, and the threshold is the
one the recalibration uses:

| the sample | genotype prior at a site | sites `t_k` is learned from |
|---|---|---|
| mean depth 15 or more | the run's site prior | every biallelic SNP site of the sample |
| below 15, in a cohort | the leave-one-out allele frequency of the sample's genetic group: the first pass's group copies with the sample's own expected copies taken out (as built, the pooled cohort's: §3.3, amendment of 2026-12-20) | settled sites only: prior for one genotype ≥ 0.999 |
| below 15, alone | — | none: the table is absent |

- **Deep samples learn from their own reads.** On HG002 at 30x this recovers the truth within
  about 1 Phred (§1.2).
- **Shallow samples cannot.** At about 3 reads a site, one stray reference read is explained
  almost as well by calling the site heterozygous. The 3x fit put almost no misplacement on reads
  with the mate in place: 25 to 35 Phred, against a truth of 13 to 19. Restarting from the 30x
  values and constraining the shape did not change that (phase-1 report §3.8).
- **With genotypes known from outside, 3 reads are enough.** With the 30x fit's genotypes fixed,
  the 3x reads recovered the in-place rates within about 1 Phred at five of the six MAPQ classes.
- **Uninformed sites must not feed the table.** Learning from them too put 23.8 Phred at MAPQ 70,
  against 39.1.
- **In a diverse cohort, settled sites come from the genetic group, not the whole cohort.** In the
  2,176-sample tomato cohort, a 1 Mb region held one biallelic SNP with a fitted frequency of 0.95
  or more. Within single BioProjects, 6 to 2,600 sites per Mb were near-fixed, depending on the
  project (phase-1 report §3.9).

**Sites the fit sets aside.** Any site where two or more of the sample's reads disagree with the
settled genotype and they are 20% or more of its reads is left out. *(Amended 2027-01-02: of the
sample's reads; until then, of each read group's, so a duplication whose four reference reads fell
in four read groups was kept.)* *(Amended 2026-12-13, while
building: the rule first had no count. At three reads a site, one misplaced read is a third of
the site, so every site that showed misplacement was set aside, and planted 3x rates were fitted
as zero.)* A misplacement rate does not produce such a
share; a hidden duplication or a wrong settled genotype does. In the deep-sample fit the EM does
this on its own (§1.2); for settled sites it is an explicit rule.

> **AMENDED 2026-12-14 (owner-approved): the deep-sample fit has an explicit rule too.** The EM
> does not set these sites aside on its own once `t_k` is learned from AA sites only. A site with
> 20 % or more reference reads goes to the heterozygote and teaches nothing anyway. A site with a
> few reference reads stays AA and puts them all into `t_k`. So a deep sample's site is left out
> when it looks homozygous for the alternative and **two or more of its reads, from 5 % up to
> 20 % of them, show the reference** (`own_reads_site_teaches`). At MAPQ 70 about one read in
> 10,000 is misplaced, so two in 40 almost never are. That is a copy the reference lacks.
>
> Measured on HG002 at 30x, the top class's rate (MAPQ 70, mate in place), against a phase-1
> truth of 38 to 40 Phred:
>
> | rule | 50 random 1-Mb windows | 63 Mb, duplication-rich |
> |---|---|---|
> | none | 34.7 | 30.0 |
> | 2 or more reference reads at MAPQ 70, under 20 % | 36.4 | 32.6 |
> | **2 or more reference reads, 5 % to 20 %** | **36.9** | **35.0** |
> | 2 or more reference reads, 10 % to 20 % | 34.9 | 31.9 |
>
> The fit still reads more misplacement where duplications are dense, by about 2 Phred at the top
> class. Some of that is real: there, MAPQ-70 reads are misplaced more often. A fourth site state,
> a hidden duplication with a free reference share, was tried and rejected: over the 63 Mb it took
> up to half the sites, true heterozygotes among them. The rule's cost: on the windows the MAPQ
> 20–29 class is fitted at 17.2 Phred against a truth near 13.9.

> **AMENDED 2026-12-14, second time (owner-approved to build and test): the set-aside test is
> against the fit, not a fixed share.** The 5 % bound cut contamination out along with
> duplications. A sample with 10 % of another person's reads shows the reference in about 3 to 5 %
> of the reads at its AA sites, and the 5 % rule set aside the upper half of those sites, so the
> foreign share stopped rising past 5 % contamination. The rule now asks whether the site's
> reference reads are improbable under the rates already fitted (`site_improbable_under_aa`): a
> site is left out when it has two or more reference reads, under 20 % of the site, and the
> Poisson chance of that many from the fitted rates plus a third of the sequencing error is below
> 1 in 1,000. The fit is then redone without those sites, up to 5 rounds, until the set stops
> changing (`fit_own_reads`). Contamination raises every AA site's reference share a little and
> the fitted rate follows it; a duplication raises a few sites' share a lot and they stay out.
>
> Measured on HG002 at 30x with HG003 reads mixed in, same pipeline, 50 random 1-Mb windows. The
> expected rise in the foreign share is about 3 × c × 0.14, where 0.14 is HG003's reference share
> at HG002's AA sites:
>
> | HG003 reads | expected s | s, 5 % rule | s, fit-based rule |
> |---|---|---|---|
> | 0 % | — | 6.5e-4 | 7.5e-4 |
> | 2 % | 8.5e-3 | 8.0e-3 | 1.05e-2 |
> | 5 % | 2.1e-2 | 1.32e-2 | 2.38e-2 |
> | 10 % | 4.3e-2 | 1.36e-2 | 4.31e-2 |
>
> The cost is on the duplication side. The top class is fitted at 36.2 Phred on the windows
> (36.9 with the 5 % rule) and 31.9 Phred on the 63 Mb (35.0).
>
> **Open, not settled by this amendment:** with s fitted correctly at 10 % contamination, 1,687
> true SNPs go uncalled on the windows against 297 with the model off. Most of the extra are true
> heterozygotes whose uncorrected quality falls to 15 to 70 and then the fixed Phred penalties of
> `artifact_correction.rs` (allele balance, strand and read position) take it to 0.

**The floor is removed before `t_k` is read off.** The table's top class (MAPQ maximum, mate in
place) measures the read group's floor `φ`. Every other class's `t_k` is its fitted rate minus
`φ`, and not below the stated value (§3.2). Measured on tomato: at a project's near-fixed sites, a
CRAM's own MAPQ-60 reads show the reference 4 to 46 times per 1,000, because accessions differ from
their group at some of them. That share is the same at every MAPQ, and the excess above it is what
grows as MAPQ falls (phase-1 report §3.9).

### 3.4 What the psp carries

**Today** an observation keeps its reads' MAPQ only as a sum and a sum of squares (`mapq_sum`,
`mapq_sum_sq`, `src/calling/likelihood/mod.rs:1596-1650`). It keeps their read weights in three
pooled groups (`MisplacementSums`, `src/types.rs:585-596`).

**Decision:** each observation's reads are split by read class, and each class keeps its read
count, the sum of its reads' MAPQ, and its `MisplacementSums` for `d_r`. Since the table is fitted
after the walk, `a_r` is formed at calling from the class, and `m_r` with it. Where the table is
absent, `a_r` is the stated value at the class's mean MAPQ. Most observations hold one class. The
split is stored sparsely, so an observation pays only for the classes it has.

**A read followed across several records keeps its own class** *(2027-01-02, psp format 1.9)*. Where
a sample has several records inside one site, the merge follows each read from one to the next, and
the read needs one class. Until then it took the class of the first record where all the reads
sharing its bases had the same one, and failing that the commonest. On 63 tomato samples over 1 Mb
that gave 478,012 of the 7,798,000 reads followed, 6 in 100, a class that was not theirs.
Each observation now also lists which of its reads are not of its commonest class
(`SequenceObservation::singled_out`), so the read takes its own. Two overlapping mates are one read,
and where their classes differ it takes the one with the lower MAPQ. Where the table is absent,
`a_r` is taken at the mean MAPQ of the reads of that class, at the record with the fewest of them.

**The walk writes the read error and `d_r` without MAPQ.** The error is summed into each
observation's `q_sum` as the psp is written, so it cannot wait for the table. Likewise `d_r`'s
misplacement weight no longer carries the MAPQ term, and the error floor of §3.1 is taken from
`d_r` alone, since `a_r` is not known yet.

The header gains, per read group:

- its highest MAPQ, which defines the top class;
- its fragment-length bound `B`;
- whether the read group is paired.

The psp format moves from 1.5 (`src/psp/header.rs:530`) to 1.6, and a 1.5 psp is refused, as with
earlier bumps.

*Rejected:* exact MAPQ per observation. It would cost more than the classes and add nothing the
fit can measure: at 3x, a class of ten MAPQ values already holds only a few hundred reads per read
group over 10 Mb.

### 3.5 The other copy's fingerprint as a third key of the read class: measured and removed

> **Not part of pvc.** A read class is MAPQ band × mate placement, and nothing more. This section is
> the proposal of 2026-12-15, kept for its measurements. A prototype was built behind the research
> switches `PVC_FINGERPRINT_OWN`, `PVC_FINGERPRINT_FLOOR` and `PVC_FINGERPRINT_SET_ASIDE`. Over the
> HG002 genome at 30 reads a position, every variant of it lost two to five times as many true SNPs
> as it removed false ones ([`../impl_plan/read_stray_fingerprint.md`](../impl_plan/read_stray_fingerprint.md)),
> so it was rejected, and its code was removed on 2027-01-02 (it is in commit 50d5d9f3). The
> measurements below are from `tmp/rs/probe/probe.py`, `probe2.py` and `probe3.py`, run on rick
> (`~/read-stray-work/rs2/probe/`).

**The idea.** A read from another copy of the sequence carries that copy's sequence over its whole
length, not only at the site being called. Where the other copy differs from the reference near
the site, the stray read shows that difference too. The sample's own reads do not, because the
difference is not on either of the sample's chromosomes at this locus. Two stray reads from the
same copy show the same difference, so it is shared. A sequencing error is not: it turns up in one
read.

```text
position          100        130
reference          C          G
read 1             T          G      the sample's own read (the sample is T/T at 100)
read 2             T          G      own read
read 3             C          A      stray: shows the reference at 100, and the other copy's A at 130
read 4             C          A      stray: the same A at 130
```

Reads 3 and 4 share an `A` at 130, where the sample has no variant. That `A` is the other copy's
**fingerprint**, and it marks both reads as probably from elsewhere. Two conditions keep the
sample's own reads from being taken for strays: another read must show the same difference (so it
is sequence, not a misread), and the sample must have no variant at that position (the reads of a
real heterozygote all share that chromosome's other heterozygous variants).

**What was measured.** HG002 at 30x, the 63 Mb rich in duplications (§3.3), GIAB v4.2.1. Three
sets of sites: the 2,446 that GIAB calls homozygous for the alternative and that have 2 or more
reference reads, 3,000 such sites with none, and 3,000 heterozygotes. Each read's substitutions
at base quality 20 or more within 100 bases of the site; positions of GIAB variants left out.

| reads | reads counted | carry a shared difference | not in a proper pair | soft-clipped |
|---|---|---|---|---|
| reference reads at the first set: strays, since the sample is homozygous for the alternative and HG002 is not contaminated | 13,286 | 35 % | 19 % | 11 % |
| … of them at MAPQ 70, the read group's top | 3,364 | 43 % | 34 % | 17.5 % |
| alternative reads at the same sites | 37,360 | 0.9 % | 1.7 % | 7.3 % |
| alternative reads at the clean homozygous sites | 77,023 | 0.3 % | 2.1 % | 4.9 % |
| reads at the heterozygotes, either allele | 83,505 | 0.3 to 0.8 % | 1.6 to 2.3 % | 3 to 5 % |

So a fingerprint is about 40 to 100 times as frequent among strays as among the sample's own reads,
and it is there for strays the aligner placed with full confidence. Its absence says little: two
strays in three carry none, because within 100 bases the other copy matches this one.

**How much it can clean, and what deciding "the sample's own variants" costs.** Setting aside every
read with a fingerprint, and counting the first set's sites still holding 2 or more reference
reads (2,188 before) and the heterozygotes whose minor allele drops under 2 reads or 20 % of the
site:

| the sample's own variants taken from | strays marked (of 13,286) | sites cleaned (of 2,188) | heterozygotes harmed (of 3,000) |
|---|---|---|---|
| the GIAB truth (the ceiling) | 4,691 | 609 | 3 |
| pvc's own calls (whole-genome run of 2026-12-14, `genome2`) | 3,708 | 506 | 19 |
| the reads at the site: a difference shown by under a quarter of the reads covering it | 2,007 | 337 | 41 |

The 19 come from real variants pvc did not call nearby: the sample's own reads then carry an
"uncalled" shared difference. At the 63 Mb's heterozygotes, which sit in duplication-rich sequence,
that is 6 in 1,000; elsewhere it should be fewer, unmeasured.

**Decision: the read class gains a third key, `fingerprint` (yes / no).** A class is now MAPQ band ×
mate placement × fingerprint, and everything the table does follows without a new term:

- **The fit** (§3.3) learns `t_k` for fingerprinted classes on their own. On the numbers above they
  should come out near 1 in 3 at every MAPQ. The fingerprinted strays then stop raising the rates of
  the ordinary classes, which is the job the set-aside rules of §3.3's amendments have done only
  in part. The set-aside rule stays; how many sites it still sets aside is measured.
- **The read likelihood** (§3.1) is unchanged: `a_r = t_k` at the read's class, so a fingerprinted
  read is weighed as probably from elsewhere. It is a probability, not a deletion: a heterozygote
  with plenty of reads survives one wrongly marked read, where setting the read aside would not.
- **Thin classes pool as in §3.2**, the fingerprinted classes among themselves: by MAPQ band over
  mate placements, then over every MAPQ band, then over the sample's read groups. A fingerprinted
  class still short of 100 reads is absent, and its reads take the stated value, which is today's
  treatment. That is what a shallow sample gets (§8).

**When a read has a fingerprint.** At a site, a read has one when its pair shows a substitution at
base quality 20 or more, within 800 bases of the site and outside it, that at least one other read
pair showing **the same sequence at the site** shows too, at a position where the sample has no
variant (below). Pairs, not reads, because a pair's two mates come from one place; 800 bases, the
reach the walk already lists (`SHARED_DIFFERENCE_REACH`). Both differ from the measurement above
(single reads, 100 bases), so the fingerprinted share of strays should be higher than 35 %; it is
measured, not assumed.

**Where the sample's own variants come from: `call-from-psps`'s first pass.** The pass already
scores every two-allele SNP site of the cohort for every sample (§3.3). A listed position is the
sample's own when the first pass gives the sample a non-reference genotype there with posterior
1/2 or more. It is foreign when the first pass scored it and gave the reference, or when no site
was scored there at all. It counts as the sample's own, so no fingerprint, wherever the first pass
cannot say: outside the regions walked, and at a site it does not score (a multi-allelic site, an
indel, a repeat tract). That errs towards today's treatment.

How the first pass's genotypes reach the fit, which runs at the pass's end, and calling, which runs
after, is the plan's choice. Two shapes keep memory bounded by the 800-base reach per sample: hold
each site until the walk is 800 bases past it, or write each sample's non-reference positions to a
file beside the parameters and stream it in step with the walk (about 4 bytes a variant: some 15 MB
for a human sample at 30x).

The first pass's genotypes are rougher than the final calls the 19 above were measured with: they
come before the table is fitted, under the stated MAPQ (§3.3). Whether that harms more
heterozygotes is measured (§9).

**What the walk and the psp carry.** The walk already lists, for each non-reference sequence two or
more read pairs show, the positions within 800 bases where two or more of those pairs share a
substitution (`src/locus_generation/pileup/shared_differences.rs`; at most 32, the nearest kept;
`hidden_paralog_filter.md` §12). Two changes:

1. **The reference sequence is listed too.** The strays this section is for show the reference at
   the site.
2. **Each read knows which listed positions its pair carries.** An observation's class split
   (§3.4) gains, for its reads whose pair carries one or more listed positions, the set as a mask
   over the observation's list (32 bits). Reads that carry none, nearly all of them, are stored as
   today. The fingerprint is decided at calling, from the mask and the first pass's genotypes, so
   the psp does not depend on anything fitted.

The psp format moves to 1.7; a 1.6 psp is refused, as with earlier bumps. *(The rules that read
the masks were measured and removed, and format 1.9 of 2027-01-02 no longer holds them.)*

**Contamination is fingerprinted too.** A contaminant's reads come from another person's
haplotypes, so they show that person's own variants nearby, shared among them. Two people differ at
about one position in 1,000, so a good share of a contaminant's read pairs will carry one; how many
is unmeasured. So the fingerprint marks reads that are not from the
sample's two chromosomes, whether they came from another copy or another person. For the read
likelihood that is right: both are reads from elsewhere. For the foreign share it means **the floor
`φ` is read over the top MAPQ class with the mate in place, fingerprinted and not together** (§5.2).
Read over the unfingerprinted class alone it would miss the contamination the fingerprint takes
away. The HG003 mixes of §3.3 are the test.

**The shared-difference filter stays as it is.** It uses the same lists differently: it removes a
heterozygous call two of whose variant read pairs share an uncalled difference, behind a gate on the
paralog posterior (`hidden_paralog_filter.md` §12). This section weighs reads at every site,
including the reference reads at a homozygous variant, which the filter never sees. Whether the
filter is still needed once the table has the key is measured, and is a separate decision.

*Rejected:*

- **Setting fingerprinted reads aside.** It cannot be undone by the rest of the evidence: the 19
  heterozygotes above lose their reads outright, where under a rate they keep the call when their
  other reads are clear.
- **Deciding the sample's own variants from the reads at the site** (a difference shown by under a
  quarter of the reads covering it). It cleans 337 sites against 506 and harms 41 heterozygotes
  against 19: where strays are a fifth of a site or more, their shared difference looks like one of
  the sample's own heterozygotes.
- **Soft clipping and a proper-pair flag as keys too.** Both are more frequent among strays (table
  above). The mate-placement key (§2) may already hold most of the second, since "elsewhere" and "not
  a proper pair" overlap; how much is measured before either is added.

## 4. Reference bases at homozygous variants

**Decision: on**, inside `d_r` (`reference_at_homozygous_variants`, `src/read/misplacement.rs`).
Measured against leaving them out, which was removed with its switch on 2027-01-02 (the code is in
commit 50d5d9f3), on HG002 at 30x (phase-1 report §4):

- it turns 210 of the 1,483 homozygous-alternative sites called heterozygous to `1/1`;
- it costs 11 true heterozygotes;
- QUAL and GQ calibration do not change.

It is depth-aware already: each counted base is weighted by the chance a column of that depth
could confirm a homozygous variant (`confirmation_at`). Its effect at about 3x is unmeasured (§9,
test 6).

## 5. The floor, and contamination without batches

### 5.1 One slot per read group

Each read group has one foreign share and one estimator that fills it:

| | batches declared (`--sequencing-batches`) | no batches (the default) |
|---|---|---|
| estimator | the contamination fit, unchanged (`src/parameter_estimation/joint/fit.rs:2178-2207`) | §5.2 |
| what a foreign read shows | the batch's frequency of the allele, `q(o)` (`read_likelihoods.md` §3.6) | `u = 1` |
| row | `(1 − c) · own + c · q(o)`, as now | `(1 − s) · own + s · u` |

**No read counts twice.** Where the contamination fit has run, `s` is absent for that read group,
not added to `c`. The misplacement table measures only what rises above the floor (§3.3), so a
foreign read, which shows up at every MAPQ, is never read as misplaced.

> **AMENDED 2026-12-17 (owner-approved, `impl_plan/read_stray_floor_in_census.md` §1.2, §5.3): the
> estimator is chosen per read group, not by whether batches were declared.** A read group with
> `s` (a deep sample's, fitted by `estimate-parameters` wherever its floor is measured) is scored
> `(1 − s) · own + s · u` on its SNP and indel reads, and its contamination `c`, if the batch-based
> fit also measured it, is not read there. A read group without `s` is scored
> `(1 − c) · own + c · q(o)`, with `c` zero where the contamination fit did not measure it. So
> batches no longer decide the slot for a deep sample, and still no read counts twice.
>
> | sample | batches declared | no batches |
> |---|---|---|
> | deep (15 reads a position or more) | `s` on SNP/indel reads; `c` on repeat-tract reads | `s` |
> | shallow, in a cohort | `c` | nothing |
> | shallow, alone | refused by the contamination fit, as before | nothing |
>
> **Repeat-tract reads take `c` only** (owner's decision, plan §7 question 3): the repeat-tract
> likelihood reads the contamination mixture and never `s`. The contamination fit itself is
> unchanged, deep samples included, so a batched run carries both `c` and `s` for a deep read group,
> one a check on the other.

### 5.2 The share from the floor

At a deep sample's homozygous-alternative sites, its reads at the top class showing the reference
base are:

```text
φ  =  misread rate into the reference base  +  s · E[1 − p]  +  hidden duplications
```

- **The misread rate** comes from the read group's recalibrated table, so it is known.
- **Hidden duplications** are kept out by the set-aside rule of §3.3 and, since 2026-12-25 (accepted
  2026-12-26), by reading `φ` only at sites whose reads all have the top MAPQ. On HG002 at MAPQ 60, the sites over
  10% hold 9 in 100 of the reference reads at homozygous-alternative calls. Single stray reads hold
  80 in 100 (phase-1 report §3.5).
- **`E[1 − p]`** is the chance the contaminant lacks a variant this sample carries on both copies.
  In a cohort it is the cohort's frequency. At one sample it is the site prior's expectation,
  `α_ref / (α_ref + α_alt + 2)`, about a third at the stated human prior. Soft: a neutral spectrum
  stands in for the contaminant's population.

  > **AMENDED 2026-12-17 (`impl_plan/read_stray_floor_in_census.md` §4.3): for a deep sample in a
  > cohort, `E[1 − p]` is averaged over the census's kept positions**, not every two-allele site of
  > the cohort: the positions where the sample's own reads give the alternative homozygote 0.999 of
  > the likelihood or more, at each the cohort's frequency of the reference allele with the sample
  > left out (`src/parameter_estimation/joint/reference_in_foreign.rs`). The other samples' reads
  > at a deep sample's own homozygous sites are in no census, so these are the only positions
  > every census holds. A human sample has about 1,000 such positions among the 2 million kept;
  > the row records the count (`reference_in_foreign_positions`), so a thin estimate is visible.

**What one sample can see.** HG002, which has no known contamination, has `φ` of 0.11 to 0.15 per
1,000 at MAPQ 70. A 2% contaminant would add about 6 per 1,000, so a share well under 1% is visible
at one sample at 30x. At 3x the same sites hold a tenth of the reads, so the share is about three
times less precise; a 2% contaminant is still far above the floor. Neither depth was measured with
a contaminated sample; the structured simulation is the test (§9).

**Kept from the contamination fit:**

- the estimate is made jointly with the genotypes;
- the check against hybrids applies: a share is reported only if a heterozygote excess does not
  explain the same reads as well (`doc/user/methods.md`, "Contamination");
- below the depth where the share can be told from heterozygosity, `s` is absent, not a fitted zero.

**In a shallow cohort sample, `φ` mixes contamination with the sample's own differences from its
group** (§3.3). The two cannot be told apart from the floor alone. There `s` is absent unless the
batch-based fit runs (§10 Q4).

## 6. Where each number is fitted

| number | grain | fitted by | when not identified | soft? |
|---|---|---|---|---|
| `t_k`, the misplacement table | read group | `estimate-parameters` (deep samples, from the census's site sample) and `call-from-psps`'s first pass (shallow cohort samples), EM of §3.3 | absent: stated MAPQ | — |
| `h_k`, a heterozygote's alternative share | — | stated, one half (2026-12-25, accepted 2026-12-26; fitted per class before) | — | used only by the fit |
| `φ`, the floor | read group | the same EM, top class, in the same two places; for a deep sample at the sites whose reads all have the top MAPQ (2026-12-25, accepted 2026-12-26) | absent, and so is the table; `floor_not_credible` where it was fitted and is not used | — |
| `s`, foreign share from the floor | read group | §5.2: `estimate-parameters` for deep samples, with `E[1 − p]` from the census; taken per read group wherever present, batches or not (§5.1) | absent | `E[1 − p]` at one sample |
| `B`, the fragment-length bound | read group | recalibration's first pass: the 99.9th percentile of proper pairs' fragment lengths | 1,500 bases | yes |
| `π_d`, copies the aligner could not see | sample | as today | `1 × 10⁻⁴` | yes |

**The parameters file gains** a `[misplacement]` section: per read group, the table by class with
each entry's warrant and read count; the floor; the foreign share and which estimator filled it.
Same shape as the other sections (`parameters_file.md` §3.3).

## 7. Boundaries with the other modules

- **The mapping-quality contrast** (`src/calling/likelihood/mapping_contrast.rs`) gives a minority
  allele's reads a chance `m_A` of being from elsewhere when they map well below the majority's.
  Its prior is the aligner's `10^(−MAPQ/10)`, which `a_r` now replaces. Leaving it unchanged would
  count MAPQ twice. **Decision for the first build:** where the read group's table is fitted, `m_A`
  is zero. Where the table is absent, it runs as now. §10 Q1 says what
  would add a contrast built on `a_r`.
  *(Amended 2027-01-02: the mapping quality of both alleles is averaged over all the sample's read
  groups. Until then the minority allele's was averaged within each, so the same reads divided into
  more read groups were discounted more:
  [report](../../reports/reviews/lanes_fix_2027-01.md).)*
- **The hidden-duplication filter** (`hidden_paralog_filter.md`) judges a locus across the cohort.
  It is where a reference-biased heterozygote is told from a recurring copy (§1.5).
- **Base-quality recalibration** (`base_quality_recalibration.md`) is unchanged, apart from its
  first pass also measuring `B` and each read group's highest MAPQ.
- **Contamination** with batches is unchanged (§5.1).

## 8. Across the range

- **Ploidy other than 2.** The fit's genotypes are diploid, so every table is absent and the
  stated MAPQ is used, as for a shallow sample alone.
- **One sample, deep.** The table and the floor come from its own reads. HG002 at 30x is the test.
- **One sample, shallow.** No table (stated MAPQ) and no foreign share. MAPQ leaves the read's error
  in every case, so this sample's low-MAPQ reads count for more than today until a table exists.
  §10 Q2 gives the reason and the check.
- **A cohort, shallow samples.** Each read group's table is learned at sites its genetic group
  settles. This depends on the groups: without them, a diverse cohort settles too few sites and the
  table is absent.
- **Thousands of samples.** Everything is per read group and fitted from that read group's reads,
  so cost grows linearly. The fit is small: the prototype, in Python, fitted 2.7 million reads at
  110,000 sites within the few minutes each run took (not timed separately).
- **300 reads a position.** The deep-sample fit applies. The risk is the one this caller already
  carries (`read_likelihoods.md` §3.8): a misfitted rate multiplied over 300 reads. HG002 at 300x is
  the test.

## 9. How we know it works

**Unit tests:**

1. **Today's outputs can be restored.** A psp written and called with `PVC_READ_STRAY=off` keeps
   MAPQ in the read's error and in the misplacement weight as now, and skips `a_r`, the table and
   `s`. Its outputs equal principled's to the bit: the oracle's checksums under `off` are the old
   ones. With the variable unset, every table absent, and a class whose reads share one MAPQ, the
   row equals one built read by read with `a_r` at that MAPQ, to the tolerance of
   `read_likelihoods.md` §2.3.
2. A read's MAPQ enters once: with a fitted table, the error has no MAPQ term and `m_A = 0`.
3. A pooled observation split by class equals its reads scored one by one, to the tolerance of
   `read_likelihoods.md` §2.3.
4. The EM recovers a planted table from simulated reads at 30x, and at 3x with settled sites; at 3x
   without them, it reports the table absent.
5. Where batches are declared and contamination fitted, `s` is absent (no double count).
   *Amended 2026-12-17 (§5.1):* a read group with `s` is scored with `s` alone, its `c` ignored; a
   read group without `s` is scored with `c` alone; a run with no `s` anywhere gives the rows it
   gave before `s` existed.
6. At three reads a position, a true heterozygote's lone reference read gets a reference-at-homozygous
   count no larger than `confirmation_at` at depth 3, and the call keeps `0/1`.

**Measurements**, each against principled at the same depth and regions:

| data | depths | what must move | what must not |
|---|---|---|---|
| HG002, the handoff's sites plus random windows | 5x, 10x, 15x, 30x; 300x on chromosomes 1–22 | calibration in low-mappability and segmental-duplication regions; the 1,483 | true heterozygotes lost; SNPs missed at DeepVariant's false count |
| HG002 downsampled to 3x, as one sample | 3x | nothing beyond what §8 states: the table absent | — |
| structured simulation, no batches | 3x, 10x, 30x | the 5 contaminated libraries' false heterozygotes | clean libraries' calls; their `s` (absent or 0) |
| tomato, within genetic groups | about 3x | tables fitted; each read group's table repeats across halves of its settled sites | calls inside heterozygous stretches |
| refine_sim F2 | 1x, 2x | nothing: no foreign share fitted on hybrids | — |

## 10. Decisions on the questions the first draft left open

Settled 2026-12-13; the owner delegated them. Each names the measurement that would reopen it.

- **Q1. A mapping-quality contrast built on `a_r`: not in the first build.** Where a table is
  fitted, `m_A` is zero (§7). The contrast could add one thing a table cannot: a site whose reads
  all map worse than their class's average. Whether that exists in practice is measured on HG002 at
  30x by running the first build with the contrast on and off. It is reopened only if the contrast
  removes confident wrong calls that the table leaves.
- **Q2. A shallow sample alone: MAPQ leaves the read's error there too.** One rule everywhere: the
  error is the base error, and MAPQ enters as `a_r`, at its stated value when the table is absent.
  The two treatments are close in size. A read at MAPQ 20 today has an error of 1 in 100; after,
  its own error is its base error, and 1 in 100 of its weight goes to `u = 1`. What differs is that
  `a_r` is no longer discounted for a read without other differences, so such reads count for
  somewhat less than today. HG002 downsampled to 3x, as one sample, is the check (§9). If its
  calibration worsens, read groups without a table go back to today's error and discount, and
  nothing else changes.
- **Q3. The allele-balance penalty is unchanged.** Its share of the calibration gain is measured
  again once the table is in. A penalty that the table makes redundant is a separate change.
- **Q4. A shallow cohort without batches: `s` is absent in this build.** The floor there mixes
  contamination with the sample's own differences from its group, and nothing in this design tells
  them apart. Fitting contamination against the sample's genetic group, as if the group were a
  batch, is a separate topic. The structured simulation at 3x without batches measures what is
  left uncovered.
- **Q5. Read length and insert size are not class keys.** Each read group has its own table. A
  cohort with read groups too thin for their own table is what would reopen it; the pooling of
  §3.2 covers thin classes until then.

## 11. Reuse map

| what | existing code | change |
|---|---|---|
| read weight | `src/read/misplacement.rs` (`ln_odds`, the look-ahead) | `a_r` moves to calling; `d_r` keeps its form and gains §4 |
| read error | `minted_ln_read_error`, `open_record.rs:4030-4036` | base error alone |
| pooled weights | `MisplacementSums`, `src/types.rs:585-596` | split by read class |
| the row | `src/calling/likelihood/generic.rs` (`assemble_genotype_log_likelihood_row`) | forms `m_r` from the class and the table |
| mapping-quality contrast | `src/calling/likelihood/mapping_contrast.rs` | off where a table is fitted |
| mate position | `src/read/aligned_read.rs:158-168` | read into the class |
| first pass | `src/base_quality_recalibration/` | also measures `B` and the top MAPQ |
| the fit's sites | deep samples: the census's site sample, gathered by `src/run/misplacement_sites.rs` and fitted in `src/cli/estimate_parameters/misplacement.rs`; shallow cohort samples: the first pass, run by `estimate-parameters` (`src/cli/estimate_parameters/inbreeding_segments.rs`, `src/calling/local_inbreeding/first_pass.rs`) | keeps each sample's reads by class at two-allele SNP sites |
| genetic groups | not built: removed on `principled` 2026-12-14 (§3.3, amendment of 2026-12-20); the pooled `frequency_without_sample_unbounded` (`src/parameter_estimation/leave_one_out.rs`) stands in | will supply the leave-one-out group frequency |
| writing a section into `--parameters` | `with_autozygosity`, `write_replacing` (`autozygosity.rs`) | the same for `[misplacement]` |
| contamination fit | `src/parameter_estimation/joint/contamination.rs`, `fit.rs:2178` | unchanged; `s` fills the other branch |
| prototypes | `tmp/rs/em_fit.py`, `em_extract.py`, `tomato_*.py` | the EM and the floor rule, to port |
