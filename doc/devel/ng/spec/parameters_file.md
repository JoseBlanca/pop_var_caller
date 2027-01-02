# ng — the run's parameters as a file

*Design spec, 2026-08-28. **No code yet — this settles the design.** It fills the entry
[`run_streaming.md`](run_streaming.md) §10 defers when it says "the parameters file's format —
what the user supplies in direct mode and the fit writes in psp mode. Its own spec, **on direct
mode's critical path**".*

*Reads on: [`run_streaming.md`](run_streaming.md) (the two modes and where in each the parameters
arrive); [`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) and its siblings (what
each number means and how it is estimated); [`read_likelihoods.md`](read_likelihoods.md) §3.6 and
§4.4 (what contamination and a parameter's warrant do to a score). Read by: the emission step,
which prints what the run used beside what it called.*

---

## 1. What this is

Before ng can score a single read it needs a set of numbers that no locus can supply: how far to
trust each library's own base qualities, how much of each library's DNA came from somebody else,
how inbred each sample is, how variable the population is, and how often a read slips a repeat in
each kind of tract. Today those numbers exist only in memory — `RunParameters`
([`run_parameters.rs`](../../../../src/calling/run_parameters.rs)) assembles them from the
pre-pass and calling reads them through a borrowed view. **Nothing writes them down, and nothing
can read them in.**

This document settles the file that does both: a **TOML** file, one per run, holding every number
calling runs on, together with what each number's warrant is and which inputs it was fitted from.

### 1.1 Why a run needs one at all

Three things follow from having it, and the first is a mode:

- **A run can be handed its parameters instead of fitting them.** That is the whole of direct
  mode: the alignment files go straight to a VCF, with no pre-pass and no psp, because the numbers
  the fit would have produced were supplied. Without this file that mode cannot run
  ([`run_streaming.md`](run_streaming.md) §2), which is why it sits on that mode's critical path.
  Running a caller this way is normal practice — freebayes and GATK are usually run against a
  published parameter set whose chemistry does not change week to week.
- **Every run can say what it ran on.** A genotype called at a contamination fraction of 3 in 100
  and one called at zero are different claims about the same reads, and nothing in the genotype
  says which it was ([`read_likelihoods.md`](read_likelihoods.md) §3.6). The file is where the run
  records that, in a form a person can read and a later run can re-use.
- **A cohort can be re-called without re-fitting.** The fit is the expensive stage; a parameters
  file lets a re-run skip it.

### 1.2 Goals

1. **Round-trip exactly.** What the fit produced, written and read back, gives the same genotypes.
   Not "close enough": the two-mode oracle ([`run_streaming.md`](run_streaming.md) §12) compares
   VCFs, and a parameter that survives a write to five decimal places will show up there as a
   changed call.
2. **Every number carries its warrant.** Fitted here, borrowed from a neighbouring grain, supplied,
   or defaulted — the four states `Provenance`
   ([`parameter_estimation/mod.rs`](../../../../src/parameter_estimation/mod.rs)) already
   names. A value without its warrant is a number nobody can judge.
3. **A person can read it and change one line.** A user who wants to raise one library's error rate
   should not need a tool, a schema, or this document.
4. **It cannot be silently paired with the wrong inputs.** A parameters file fitted against a
   different reference, or against a different set of samples, must fail by name rather than
   produce a plausible VCF.
5. **Degrade across the committed range.** One sample to several thousand (`CLAUDE.md`). **Two of
   the file's axes grow with the cohort** — one row per sample, and one row per (read group ×
   stratum × ploidy) for the repeat-tract substitution rate — and §9 prices both. The second is
   the larger by two orders of magnitude at 3,000 samples, and §9 says what is and is not settled
   about it.

### 1.3 Non-goals, and what this document does not do

- **It does not define how any number is estimated.** That is step 4's eight documents, starting at
  [`parameter_prepass.md`](parameter_prepass.md). This document only carries their results.
- **It does not replace the census.** The census holds *evidence*; this file holds *the fitted
  numbers that evidence produced*. Where the census lives and how it is rebuilt is
  [`parameter_prepass_joint_records.md`](parameter_prepass_joint_records.md) §6.
- **It does not fix key names or the TOML tree.** It fixes what is stored, in what unit, with what
  warrant, and what a reader must refuse. The exact spelling belongs to the companion architecture
  doc.
- **It does not decide what the VCF header prints.** What an output stage does with the run's
  parameters is the emission step's decision, not this one's.
- **It does not cover per-locus provenance.** Which rung of the tract ladder a repeat tract's
  prior came from, and how many of its scoring cells fell back to a stated constant, are properties
  of that tract and ride on `RepeatTractProvenance`, not on the run.

### 1.4 Vocabulary

- **read group** — one `@RG` line: reads from one library on one lane. The grain the base-error
  and contamination numbers are fitted at, because chemistry is a property of the preparation
  rather than of the plant.
- **slippage group** — the set of read groups whose reads are drawn under one set of repeat-slip
  numbers. Declared by the run, not inferred; `StratumFits::slippage_group_of`
  ([`stratum_fits.rs`](../../../../src/parameter_estimation/joint/stratum_fits.rs)).
- **stratum** — a (motif period, reference repeat count) class of repeat tract. Tomato SL4.00 holds
  462,701 STR loci in 141 of them at the STR path's calling floors
  ([`parameter_prepass_joint_records.md`](parameter_prepass_joint_records.md) §6).
- **warrant** — what a number entitles a score to claim: fitted, borrowed, supplied, or defaulted.
- **the fit** — psp mode's middle stage, which turns the cohort's census files into these numbers.

---

## 2. The spine: a number, its warrant, and what a write does to it

**Every number in this file is a value plus a warrant plus a count of what was behind it.** That
shape already exists: `Estimate<T>` is `{ value, provenance, observations }`
([`parameter_estimation/mod.rs`](../../../../src/parameter_estimation/mod.rs)), and the
warrant has four states, ranked weakest-last:

| warrant | what it means |
|---|---|
| `FittedHere` | estimated from this grain's own data |
| `Borrowed` | too little data at this grain, so the mean of the sample's other read groups was taken |
| `Supplied` | the run was handed this value rather than fitting it |
| `Defaulted` | nothing could be fitted and nothing was supplied, so a stated constant was used |

The ladder is not this document's invention and `Supplied` is not added for it — both are already
in the enum, and `Supplied` already sits *below* `Borrowed`, on the stated grounds that a number
the run was handed says nothing about this data where a borrowed one is at least a measurement of a
neighbouring grain.

**Consumers combine warrants; they do not branch on them**
([`read_likelihoods.md`](read_likelihoods.md) §4.4). A score resting on one fitted and one borrowed
parameter is a borrowed score. So the warrant changes what a run *reports*, never what it
*computes* — which is what makes the next decision safe.

### 2.1 Decision: the file preserves the warrant, and mismatched files are demoted to `Supplied`

A number the fit called `FittedHere` was fitted from *some* cohort's data. Read back into a run
over *that same* cohort it is still a fitted number; read into a run over a different one it is a
number somebody handed over. The file can tell those apart, because §6 binds it to the inputs it
was fitted from.

**So: a parameters file records the warrant the fitting run assigned. A reader keeps that warrant
where the file's binding matches the run's inputs, and demotes every number to `Supplied` where it
does not.** A number a person typed in has no fitted warrant to begin with and is `Supplied`
already.

*The alternative — demote on every read, on the grounds that a file is always something handed
over — was rejected because it breaks the two-mode oracle.* The same cohort called in direct mode
from a file and in psp mode from the fit in memory would then report different warrants for
identical genotypes, and the run-parameter block is exactly the thing an output stage prints. The
oracle would have to be told to ignore a difference that is real.

**Trap for the coder:** demotion is per-file, not per-number. A file whose binding does not match
is demoted wholesale — there is no state in which some of its numbers are fitted and others are
not because of the binding. Per-number differences come only from what the fit itself recorded.

---

## 3. What the file holds

Section by section, and every one of them is a field of `RunParameters`
([`run_parameters.rs`](../../../../src/calling/run_parameters.rs)) except the identity block,
which is new here.

### 3.1 Identity and binding

What the numbers were fitted from: the reference's content digest, the ordered list of sample
names, the read-group table (id, `@RG ID`, library name, sample), and the census recording terms
the fit ran under. §6 says what each refuses.

### 3.2 The run's ploidy

One integer. It is a property of the run rather than of the fit, and it is written so that a
supplied file cannot be paired with a run at a different ploidy without saying so.

### 3.3 Per read group — the base-quality calibration

> **Amended 2026-12-09 (owner).** Every psp of format 1.4 carries a recalibration table
> ([`base_quality_recalibration.md`](base_quality_recalibration.md)), so the multiplier is always 1
> and the default of 2.0 below no longer applies. The multiplier's warrant says it is 1 because a
> table was applied. That is a **fifth warrant state** beside the four of §2, which needs its own
> spelling in the file, a place in the ranking that decides which warrant survives a merge (ranked
> with `Fitted`: both are measured on the run's own data), and the spelling test updated. The table
> itself lives in the psp header and the run report, not in this file. The file written after
> recalibration is **format 12**, and a run refuses any earlier format, since its fitted multiplier
> would count the table's errors twice. (On the `bq-recal` branch alone it was format 11; it became
> 12 when `bq-recal` merged into `principled`, where format 11 had already added
> `[population_structure]`.)
>
> **Amended 2026-12-12.** **Format 13** adds an optional `[autozygosity]` section, each sample's
> fitted model of autozygosity along its genome, written only when the windowed inbreeding runs
> ([`local_autozygosity.md`](local_autozygosity.md) §4.3). No calling run reads a genotype prior
> from it; `call-from-psps` reads whether it has rows, and two numbers of each untrustworthy
> sample's row for its warning. On that date a run read format 12 and 13 (today 12 to 15, as
> the `[misplacement]` section below says); a format-12 file carrying the section is refused,
> naming it.
>
> **Amended 2026-12-24.** `estimate-parameters` writes the section, since it now estimates the
> inbreeding segments, and no calling run writes into a parameters file. The section also says
> whether the segments were estimated: one row a sample when they were, `by_sample = []` when
> `estimate-parameters` left the step out, and no section in a file written before that date,
> which `call-from-psps` refuses at ploidy 2 unless it is told `--no-inbreeding-segments`
> ([`local_autozygosity.md`](local_autozygosity.md) §4.3). The format number did not change.
>
> **Amended 2027-01-01.** The section always names the segments file written with the parameters file,
> by digest (`segments_file = "<16 hex digits>"`), and `call-from-psps` reads that file from beside it.
> No row (`by_sample = []`) now says that the samples were fitted without their duplicated segments,
> which were found before the fits. A row a sample says that duplicated segments were not looked for, and
> that each sample's inbreeding along its genome was estimated after the fits. A file without
> `segments_file` is refused at ploidy 2, unless the run is told `--no-inbreeding-segments`
> ([`segments_file.md`](segments_file.md) §5). The format number did not change. The fingerprint of this
> file that the segments file used to carry, mentioned below, is gone.

**One multiplier on each read's own reported error probability**, per read group, with its warrant
and the number of observations behind it.

**A read group with no usable rate gets the default scale of §8, 2.0, marked `Defaulted` — never a
fitted zero.**
A zero scale charges every read of that library the error floor, which is maximal confidence about
every base, drawn from a fit that found no errors at all. `ReadGroupCalibration::from_fitted_rate`
refuses it and the assembly takes `ReadGroupCalibration::defaulted` instead
([`run_parameters.rs`](../../../../src/calling/run_parameters.rs), module documentation). The
file must be able to express that state, which is why the warrant travels with the value rather
than being inferred from it: a scale of exactly 2.0 is a legitimate fitted answer as well as the
default.

### 3.4 Per read group — contamination, and the batching it was drawn against

**Contamination is absent or measured, and never a fitted zero.** Three states, and the file has to
keep them apart:

- **the whole run is uncontaminated** — no read group identified any fraction. The read likelihood
  computes its plain formula, which is the simple case for that model rather than the weak one
  ([`read_likelihoods.md`](read_likelihoods.md) §3.6). Expressed as **absence**: the contamination
  table is not written at all.
- **measured and found clean** — a fraction of zero with non-zero evidence counts.
- **measured and non-zero** — a fraction, with its evidence counts.

Only the counts tell the second from the third; `ContaminationView::was_measured` is the predicate,
and where *some* read group identified a fraction, **every** read group needs an entry. `Option<T>`
is absence and never a sentinel — a missing table means the first state, and a zero never means the
first.

Beside it goes **the sequencing batching**: who was sequenced alongside whom, which is the
population a contaminating read is drawn from. It is written even where no contamination was
fitted, because it is a fact about the run rather than about the fit.

**The grain is the read group, and a row names both its read group and its library.** A
preparation sequenced over several lanes gives several read groups sharing one library name, and
two lanes of one preparation can carry genuinely different fractions, because index hopping happens
on a flowcell and not in a tube. A per-sample row would have to pick one fraction or average two,
and both throw away the distinction the grain exists for
(`run_report.rs`, since removed).

*Amended 2026-12-17 ([`impl_plan/read_stray_floor_in_census.md`](../impl_plan/read_stray_floor_in_census.md)
§5.3; [`read_stray.md`](read_stray.md) §5.1).* **A deep read group may carry both a measured `c` here
and a floor's foreign share `s` in `[misplacement]`** (§3.4a), when sequencing batches were declared:
the contamination fit runs on every sample of a batch, deep ones included. Its SNP and indel reads
are then scored with `s` and not `c`; its repeat-tract reads with `c`, which is all the repeat-tract
likelihood reads. The two side by side are a check of one estimate against the other.

### 3.4a Per read group — the misplacement table (`[misplacement]`, formats 14 and 15)

*Added 2026-12-13 ([`read_stray.md`](read_stray.md) §3, §5, §6).* For each read group:

- **the table**: for each read class (MAPQ class and mate placement, `read_stray.md` §2), the chance
  `t_k` that a read of that class was placed here from another copy, with its warrant and the reads
  and settled sites it was measured on. A class that is not measured is **absent** and calling
  uses the stated MAPQ for it; a class that borrowed a pooled rate (`read_stray.md` §3.2) says
  which pool;
- **the floor** `φ`, absent where the table is;
- **the foreign share without batches** `s`, with which estimator filled the read group's foreign
  slot: `contamination` (then `s` is absent and §3.4 holds the share), `floor`, or neither.

*Amended 2026-12-24: the first pass named below runs in `estimate-parameters`, after its fits,
no longer in `call-from-psps`; both kinds of row are written by `estimate-parameters`, into its
own output, and keep their `fitted_by` mark.*

The section is written by `call-from-psps`'s first pass into the run's `--parameters` file, as
`[autozygosity]` is. **A row names its read group by its sample and its index among that sample's
read groups**, in the psp header's order, and rows go in sample-name order, so the section does not
depend on the order the psps were named in (the run's own read-group numbering does). The
autozygosity fingerprint leaves the section out, as it leaves out `[autozygosity]`: both are
written by the same pass. **A missing section means every read group's table is absent**, the
run's state before this section existed. A run reads formats 12 to 15; a file of an earlier format
that carries the section is refused, naming it.

*Amended 2026-12-17, format 15 ([`impl_plan/read_stray_floor_in_census.md`](../impl_plan/read_stray_floor_in_census.md)
§4.4).* **Two commands write the section.** `estimate-parameters` writes one row for each read group
of every sample of mean depth 15 or more, fitted from the site sample its census keeps, and nothing
for shallower samples; `call-from-psps`'s first pass writes the rest. Each row says which:

| key | type | meaning |
|---|---|---|
| `fitted_by` | `estimate_parameters` or `first_pass` | which command wrote the row. Missing reads as `first_pass`, which every format-14 row is; a first-pass row is written without it. |
| `expected_reference_in_foreign` | number in (0, 1] | `E[1 − p]`, what the floor was divided by for `s` (`read_stray.md` §5.2). On `estimate_parameters` rows only. |
| `reference_in_foreign_positions` | integer | the census positions `E[1 − p]` was averaged over; 0 where it is the stated 1/3. On `estimate_parameters` rows only. |

On an `estimate_parameters` row `fitted_from` is `own_reads` or `no_floor`, and `foreign_share_from`
is `floor` wherever `s` is written, also when sequencing batches were declared; otherwise
`contamination` where the contamination fit measured the read group, and `none`. `sites` there is
the number of sites the census's sample stands for (each kept site times its weight), which equals
the sites offered wherever the sample stayed under its bound. A file is refused for an
`estimate_parameters` row in a file stamped before 15, one with another `fitted_from`, one missing
either `E[1 − p]` key or with `E[1 − p]` outside (0, 1], a `first_pass` row carrying either key, a
`fitted_by` that is neither word, and two rows for one read group.

*Amended 2026-12-25, accepted by the owner 2026-12-26 ([`read_stray.md`](read_stray.md) §3.3).* **A third
`fitted_from` on an `estimate_parameters` row, `floor_not_credible`**: a floor was fitted and is not
used, because the reads do not decide it or because it would make half the reads or more another
individual's. The row holds no floor, no `foreign_share` and no classes, and calling scores the
read group as it scores a `no_floor` one, at the stated MAPQ. A file whose `floor_not_credible` row
holds a floor or a foreign share is refused. The format number stays 15: a build before this one
refuses the new word by name, and reads every other file as before.

*Amended 2026-12-17 (step 3 of that plan, §5).* **The first pass scores deep read groups with the
`estimate_parameters` rows, and writes the section back with them unchanged**: its own rows, one for
each read group of a shallow cohort or lone sample, replace any `first_pass` rows an earlier run
left. Calling reads every row. The rest of this subsection's rules, as they now stand:

- **From format 15, a `first_pass` row is a shallow sample's**: its `fitted_from` is never
  `own_reads` and it never holds a `foreign_share`; a file breaking either is refused, naming the
  key. A format-14 file, whose first pass fitted every sample, keeps both.
- **`foreign_share_from` is decided per read group.** On a `first_pass` row it is `contamination`
  where the run's contamination section measured that read group and `none` otherwise (a shallow
  sample takes no `s`, `read_stray.md` §10 Q4). On an `estimate_parameters` row it is as above.
- **The autozygosity fingerprint keeps the `estimate_parameters` rows** and leaves out the
  `first_pass` ones: the first pass scored the deep samples with the first, so they shaped the
  segments, and a new `estimate-parameters` fit makes segments fitted under the old rows stale. The
  `first_pass` rows are written by the pass that fits the segments, before the fingerprint is taken.
  A section with no `estimate_parameters` row is left out whole, as before.
- **A file that lacks the deep samples' rows is refused for psps walked under the read-stray
  model**, with a message naming the sample and read group and saying to run `estimate-parameters`
  with this build: a file of a format before 15; a deep read group (mean depth 15 or more) whose
  row another command wrote and no `estimate_parameters` row, which is the section an earlier
  build's first pass left; and a deep read group with no row where the section holds
  `estimate_parameters` rows for others, a file fitted for other psps. **A deep read group with no
  row in a section without `estimate_parameters` rows is not refused, nor is a file without the
  section**: `estimate-parameters` writes a row for every deep read group, so such a file was
  written by a calling run (the parameters file a run logs carries no `[misplacement]`), handed
  back as `--parameters`, perhaps with the shallow rows a first pass then added. That run, like a
  `--defaults` run, scores every deep read group with its table absent. The rule reads the file's
  content alone, so the first pass and the calling pass judge a file alike.

### 3.5 Per sample — the inbreeding coefficient

One number a sample, in the run's sample order. The fit keys them by sample *name*; the file writes
the name beside the value, because the order is the run's and a file that carried only an order
would be silently wrong against a re-ordered sample list. At least one is required.

**This is the file's only cohort-sized axis** — one row a sample, so 3,000 rows at the top of the
committed range (§9).

**This file is the only way a coefficient reaches a calling run.** `call-from-psps` and
`call-from-alignments` take no flag for it: they either read this table or run on `--defaults`.
So the three things a coefficient can be are resolved once, by `estimate-parameters`, and the
**warrant on the row is what says which** (`DeclaredInbreeding::of_each_sample_over`):

| warrant | what it means | where it comes from |
|---|---|---|
| `supplied` | somebody said | `estimate-parameters --inbreeding` |
| `fitted_here` | this cohort's fit measured it | each sample's homozygote excess |
| `defaulted` | nobody said and nothing was fitted | zero |

**A stated coefficient overrides a fitted one** (owner, 2026-08-27): a user who knows how their
material was bred knows it whatever the cohort size. *That is the opposite order from
`Provenance::weaker_of`, which ranks `supplied` below `fitted_here` — deliberately, because that
ranking answers what a **derived** value may claim rather than which number to take.*

**`defaulted` is also what a single-sample run gets even though its fit ran**, because one genome's
totals cannot identify a homozygote excess: it comes back zero whatever the truth, and the file must
not report that as a measurement. **And the fitted rung is circular** — the excess is measured
against allele frequencies the same fit produced — which is stated rather than corrected, since the
estimator that carried no such dependence was removed on 2026-09-11
([`impl_plan/remove_histogram_route.md`](../impl_plan/remove_histogram_route.md)).

### 3.5a Per sample — the cohort's genetic groups (`[population_structure]`, format 11)

**How many genetic groups the cohort splits into, and each sample's share in each**, fitted by
`estimate-parameters` ([`impl_plan/cohort_groups_prior.md`](../impl_plan/cohort_groups_prior.md);
the method is `src/genetic_groups/`). A sample's *share* in a group is its estimated fraction of
ancestry from it; a sample's shares sum to one.

```toml
[population_structure]
groups = 3
markers = 4912
eigenvalues_over_noise_edge = [2.072, 1.163, 0.35, ...]
rounds = 37
converged = true
fst_between_groups = [0.214, 0.187, 0.096]
break_even_fst = [0.031, 0.044, 0.047]
by_sample = [
    { sample = "SRS3394549", membership = [0.0201, 0.0099, 0.97] },
    ...
]
```

- **`groups` and `by_sample` are what calling reads**: each sample's genotype prior is built from
  the other samples weighted by the groups it shares with them (plan §4). With two or more groups every sample of the run has one row, keyed by name as
  `[inbreeding]` is, and a file whose rows do not name every sample once, or whose shares are not
  fractions summing to one within 1 in 1,000, is refused.
- **One group is written with no rows**, and `reason` says why: fewer than 15 samples, fewer
  than 100 markers, a ploidy other than two, no axis of variation above the noise, or groups found
  that differ too little to be worth separate priors (below). Calling then
  judges every sample against the cohort pooled, exactly as before this section existed. A file
  with no section at all is read the same way.
- **The other keys are informational** and nothing reads them: `markers`, the markers the fit used
  (one per stretch of genome); `eigenvalues_over_noise_edge`, the leading eigenvalues of the samples'
  similarity matrix with its diagonal set to zero, each divided by the edge an axis must clear (1.5
  times the largest eigenvalue pure noise reaches), so each above 1 is an axis of variation, up to
  six, and K axes give K + 1 groups;
  `rounds` and `converged`, how the share fit ended; `merged`, how many times two groups were
  joined as too alike; `inbreeding_against_groups = true`, that each fitted coefficient in
  `[inbreeding]` was measured against the sample's own groups' frequencies (plan §5) rather than
  taken from the homozygote excess, which pooling the groups inflates; and `break_even_fst`, the
  F_ST each pair had to reach. Where the groups were merged into one, it is the last pair's. A
  calling run that reads the file writes these back unchanged.
- **`fst_between_groups` is read by calling** where there are two or more groups (amended
  2026-12-11): each pair of the final groups' F_ST, pairs in order (1, 2), (1, 3), …, (2, 3), ….
  The exact posterior solves each group's F_ST from the ancestral population from it
  (`calling_exact_posterior_groups.md` §3). A split must carry one value a pair, each a fraction in
  [0, 1], or the file is refused. Where the groups were merged into one, it holds the last pair's
  and nothing reads it.
- **Groups are kept apart only where that gives their samples a better prior** (owner, 2026-12-09).
  A group's frequency is estimated from its own samples, so a split trades the pooled frequency's
  bias for the group's noise. The break-even is the F_ST at which the two cost the same, computed
  from how much information the group's reads carry: about 0.05 for groups of 16 samples at 3x,
  0.016 for groups of 50, 0.15 for groups of 5 (simulated). A pair below it is merged and the
  shares refitted.

### 3.6 The ordinary-site prior's seed

Three values: the reference concentration, the total alternative concentration, and which regime
they were derived under (`SpectrumSeed`,
[`genotype_prior/mod.rs`](../../../../src/calling/genotype_prior/mod.rs)).

**Written as the seed, not as the moments it came from.** The seed is built once per run by
`RunParameters::seed_from_moments` from two integrals of the fitted frequency density, and what
varies per locus is only how it is spread across that locus's alleles
([`calling_priors.md`](calling_priors.md) §2.3). Writing the moments instead would mean the reader
re-deriving the seed, and any change to that derivation would silently re-interpret every existing
file. The moments may be written *beside* it for a human, marked as informational.

*Amended 2026-10-16 (owner), format 4:* they are, in `[ordinary_site_prior.fitted_density]` — the
density's four numbers, the share segregating above 1%, `Hexp` and the mean alternative frequency,
with errors and a mark on the numbers the data do not separate — and the duplicated class's numbers
in `[duplicated_positions]`. No run reads either; what they hold and how they are validated is
[`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §2.1.3.

*Amended 2026-10-17 (code review of steps C–D):* that section said nothing else is checked; one
thing is. **Either table in a file whose `format_version` is below 4 is refused**, naming the table:
such a file cannot say which format it was written in. This is the refusal the reader already gives
a format-3 key in a file stamped 1 or 2.

*Amended 2026-11-02, format 7:* a third informational table, `[repeat_tracts_left_out]` — the
repeat tracts the stutter fit left out because their reads come from more copies than the reference
holds, by depth and by the stutter tail, one row per stratum with the run's settings above them
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.6.1). No run reads it; a calling run
carries it into the file it writes back, and a file stamped below 7 that holds it is refused naming
it, as above.

*Amended 2026-11-03, format 8:* `[misread_after_runs]`, each read group's misread excess after
runs ([`str_context_error_fit.md`](str_context_error_fit.md) §5). Calling reads it; a file stamped 7
or below is read with the table absent, and every read group then scores under the built-in table.

*Amended 2026-11-03, format 9* (written as format 8 on its branch, and renumbered when the branch
was merged after the misread table, 2026-11-06): `repeat_tracts.stutter_multiplier_by_read_group`,
each read group's stutter relative to its slippage group's class rates, one row a read group and
motif length ([`str_library_stutter.md`](str_library_stutter.md) §7). Unlike the informational
tables, calling reads it. A format-9 file has a row for every read group with a slippage group at
every motif length with a slip rate, `defaulted` at one where the fit did not fit the read group
apart; a missing, doubled or non-positive row is refused, as is the table in a file stamped below 9.
A file stamped 8 or below is read with every multiplier one.

*Amended 2026-11-07, format 10:* `[snp_indel_fit]`, the SNP/indel fit's own numbers exactly as it
returned them — the mismapped share, the density's four numbers, each read group's ordinary and
mismapped error rates, each sample's homozygote excess
([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.3.3). Informational: no
calling run reads it, and a calling run carries it into the file it writes back. It exists because
the rest of the file holds these numbers only as calling reads them — the ordinary rate as a
calibration multiplier, the excess as an inbreeding coefficient `--inbreeding` may replace, the
density only on the fitted-curve rung — and the mismapped share and mismapped rates not at all,
while `estimate-parameters --start-from` needs them unconverted. Only rows the fit fitted are
written; a read group or sample reported at a default is left out. Its shares and excesses must lie
between 0 and 1, the two position shares sum to at most 1, its error rates lie strictly between 0
and 1, its shapes are positive, and it holds one row a sample and one a read group that
`fitted_from.read_groups` lists; the table in a file stamped below 10 is refused naming it, and a
file stamped 9 or below is read without it.

**An alternative total of exactly zero is a real answer** — a fully invariant cohort — and is not
floored on the way in or out; the flooring belongs to the per-locus expansion.

### 3.7 Repeat tracts — slippage, length spectra, and the substitution rate

The largest section, and the one whose axes matter:

- **which slippage group each read group's reads are drawn under** — the run's own declaration.
- **per (stratum × slippage group): the slippage numbers**, with the warrant on each. The axis is
  the *slippage group*, not the read group (`StratumRow`,
  [`stratum_fits.rs`](../../../../src/parameter_estimation/joint/stratum_fits.rs)), which is
  what stops this section growing with the number of libraries.
- **per stratum: the fitted length spectrum and its concentration** — the tract ladder's top rung.
  **Only a stratum fitted on its own tracts has one.** A stratum furnished from its period's
  slippage curves carries no length spectrum at all, by construction, and that absence is what the
  middle rung exists to answer. So absence here is data, not a hole.
- **per motif period: one pooled length spectrum** — the middle rung, present only where the run
  asked for it.
- **the run's stated concentration** — the bottom rung: the median fitted concentration where any
  stratum was fitted, and `STATED_FLAT_CONCENTRATION`
  ([`stratum_fits.rs`](../../../../src/parameter_estimation/joint/stratum_fits.rs), 10.0 since 2026-10-17, 1.0 before)
  where none was. **Since format 5 (2026-10-18) the second rung — a stratum's own shares with no
  concentration — has its own key, `fallback_between_locus_share_with_own_shares`**: the same
  median where there is one, and `STATED_OWN_SHARES_CONCENTRATION` (1.0) where there is none. A
  file without the key holds both rungs at `fallback_between_locus_share`.
- **per stratum: the substitution rate** inside the tract.

### 3.8 The constants no fit produces

**Written explicitly, so that a run's inherited numbers are visible and editable rather than buried
in the binary.** The one that exists today is the share of repeat-tract reads that came from
nowhere the model can explain: `DEFAULT_OUTLIER_WEIGHT`
([`likelihood/ssr.rs`](../../../../src/calling/likelihood/ssr.rs)). **It is 0.07 since format 6
(2026-10-18)**; it was 0.01, inherited from the existing caller, until 2026-09-03, then 0.05, then
0.20. Each value was chosen by a sweep against genotype accuracy and none is a measurement: counted
literally, the share of reads nothing explains is 1 to 5 in 1,000
(`doc/devel/ng/research/str_outlier_share_phase1_2026-10-18.md`). A `defaulted` weight records the
built-in of the build that wrote the file, so a file stamped before format 6 says 0.20; a run that
reads it takes today's built-in, as `defaulted` asks.

**Marking it soft is the point of writing it down.** A number that appears in a file the user can
edit is a number the project has admitted is a guess; one that only appears in the source reads as
a decision.

### 3.9 What the run counted as a repeat

**`[repeat_routing]` — the thresholds the run used to decide which stretches of the reference are
repeat tracts and which are ordinary sequence** ([`run_ssr_observations.md`](run_ssr_observations.md)
§2). A repeat catalog is built below every floor a caller routes on, deliberately, so a run picks
its own line inside that gap; two runs over the same reference and the same catalog can therefore
analyse different ground, and nothing else in this file would say so.

**A property of the run, not of the fit — so it is a section of its own and not part of
`[fitted_from]`.** `[fitted_from]` answers *where did these numbers come from*, and every mismatch
in it either refuses the file or demotes it (§6). This answers *what did this run treat as a
repeat*, which is the same kind of fact as the ploidy of §3.2: written so that a supplied file
cannot be paired with a run that routed differently without the difference being on the record.

**Nine values, spelled as the flags that set them.** Six have flags on
`call-from-alignments` — `min_copies` (six integers, one per period 1 to 6), `min_period`,
`max_period`, `max_str_len`, `max_str_bundle_len`, `min_purity`. Three do not, and are written anyway because a record
that omitted them would not say what the run actually asked the catalog for: `min_flank_bp`, which
is pinned at the catalog's own floor because the rows below it were never written; `min_score`,
which gates a scanner's output and so gates nothing in a run that reads a file; and
`bundle_threshold`, the distance within which two tracts are one bundle rather than two loci.

```toml
[repeat_routing]
min_copies = [8, 6, 6, 6, 5, 4]
min_period = 1
max_period = 6
max_str_len = 100
max_str_bundle_len = 100
min_purity = 0.8
min_flank_bp = 15
min_score = 0
bundle_threshold = 15
```

**`max_str_bundle_len` was added 2026-10-11** ([`str_bundle_loci.md`](str_bundle_loci.md) §5.2): an
STR bundle whose hull is longer than it is a satellite. A file written before then has no such key,
which says nothing about the cap, so a run compares it only when the file records one. The two
census digests a fit writes for the routing criteria and for the catalog's build settings (§6) are
taken over those criteria's printed form, which now includes the cap, so a census written before
the change no longer matches one written after, and a file fitted before it is demoted (§6) by a run
whose census was built after.

**Absent means the file does not say**, which is §5's rule and not a new one: a file written by a
build older than this section, or one a person wrote by hand, records no routing, and a reader must
not read that as *the defaults*. It is a sixth row of §5's table.

#### A difference is reported and never refused

**Decided 2026-09-02 (owner)** — the ruling
[`run_ssr_observations.md`](run_ssr_observations.md) §2.3 records: *"The user could supply any
priors to the caller; it is their decision to use the same routing criteria or not."*

So a run handed a parameters file whose `[repeat_routing]` differs from its own **says so and calls
on**. Nothing refuses, and nothing is demoted to `Supplied` — unlike the census mismatch of §6,
which demotes because the numbers were fitted elsewhere. These numbers were not: they are as
warranted as they ever were, and only the ground they are applied to has moved.

**What the user is taking on, in one sentence**, because the report cannot be read without it: a
tract this run admits but the fit's own selection did not is scored from strata fitted over other
loci, or from the stated defaults — and the per-cell warrants already label which.

---

## 4. Decision: TOML, not JSON

**TOML.** Three reasons, and the first is that the repo already made this choice:

- **Production's psp header is TOML** — a length-prefixed plain-text body, parsed with the `toml`
  crate ([`src/psp/header.rs:10-12,42`](../../../../src/psp/header.rs)) — and ng's psp inherits
  that deliberately: its header "stays plain text so that `head` and a TOML parser can read it, as
  production's does" ([`psp_record_encoding.md`](psp_record_encoding.md) §1.3). A run's two
  user-readable artefacts would otherwise be in two different formats, for no gain.
- **Comments.** Goal 3 is a person changing one line, and what a person needs beside a number is
  where it came from and what moving it costs. In TOML that is a comment. In JSON it has to become
  another field, which then has to be parsed, validated, and kept in step with the value it
  describes — and a stale annotation is worse than none.
- **The dependency already exists.** No second parser, no second failure mode.

**What it costs.** The per-sample axis (§3.5) is an array of tables, which is TOML's most verbose
shape. Write each sample's row as a single inline table on one line, and the numeric rows of §3.7
as arrays of arrays rather than arrays of tables; both stay readable and neither needs a custom
encoder.

*JSON was the alternative considered.* It round-trips floats with the same care and has better
tooling outside this repo. It loses on both of the first two points, and the second is decisive:
this file's whole design puts a warrant beside every value, and a format that cannot annotate makes
every annotation into schema.

**Floats must round-trip exactly** (goal 1). TOML's float is an IEEE 754 double, so the values fit;
whether the crate's serializer emits enough digits to recover each one **has not been checked here**
and is a thing to establish before trusting it — §13's first test is what holds it, not this
sentence. If it does not, the fix is a serializer that formats floats for round-trip and not a
different file format.

---

## 5. Absent, zero, and default are three different claims

The failure this section exists to prevent is a reader that collapses them, and it is the one most
likely to cost a day. In one place:

| what is true | how the file says it | what a reader must not do |
|---|---|---|
| no read group identified any contamination | the contamination table is absent | write zeros for every read group |
| a read group was measured and is clean | fraction 0, evidence counts non-zero | read it as unmeasured |
| a read group's error rate could not be fitted | a stated scale, warrant `Defaulted`: §8's 2.0 in a run that fitted nothing, and the pre-pass's stated error rate over the library's own mean reported error in a run that fitted other read groups | read the stated scale as a fitted answer |
| a stratum was furnished from its period's curves | no length spectrum entry | fall back silently to the flat rung without saying so |
| a read group has no reads in a stratum | no row for that (stratum × slippage group) | write a zero slip rate |
| the file does not say what its run counted as a repeat | `[repeat_routing]` is absent (§3.9) | read it as the defaults |

**The rule underneath all five rows:** `Option<T>` is absence, never a sentinel, and a warrant is
carried rather than inferred from the value.

---

## 6. What the file is bound to, and what it refuses

The file names the inputs its numbers were fitted from, and a run reading it compares. This is the
same shape the census already uses one level down — a census file names the psp it was built from
by digesting that psp's header fields, and mismatches fail naming the field that differs
([`parameter_prepass_joint_records.md`](parameter_prepass_joint_records.md) §6.1) — pointed at a
different object.

Four bindings, and each has a failure attached:

- **the reference's content digest.** A parameters file fitted against a different assembly gives a
  plausible VCF with wrong repeat strata. **Refuse.**
- **the sample list, by name — and *not* in order** (the owner's ruling of 2026-09-04). The
  inbreeding coefficients are per sample and the file carries names for exactly this reason
  (§3.5). A file listing samples the run does not have, or missing ones it does: **refuse**,
  naming the samples on both sides.

  **Order is immaterial and must be**, because a run's sample order is *first-seen over the
  alignment files it was given* — so the same cohort handed over in another order lists its
  samples differently, and a file fitted on that cohort is still the right file. Each of the
  file's rows is put where *this run* wants it rather than where the file lists it. An earlier
  draft compared the two lists position by position and refused a re-ordered file; the reasoning
  was right about the danger — a plant handed its neighbour's coefficient, which nothing
  downstream could see — and wrong about the remedy.
- **the read-group table, joined on the sample and the `@RG ID`.** Not on the row's place, and
  not on the file's own read-group number: those numbers are the file's internal axis, which
  every other section joins on, and the run's are assigned first-seen over its input files. A
  lane the run has and the file does not, or the reverse: **refuse**, naming it by plant and id.
  A matched lane whose *library* differs is refused too, naming both.

  **The pair and not the id alone**, because an `@RG ID` is unique within a sample and nothing
  makes it unique across them — which is what a cohort looks like when one pipeline aligned every
  sample. That the file's own numbers are dense over `0..n` remains a rule, and it is
  `validate`'s: a gap there drops the highest read group entirely and surfaces as a panic at
  whichever locus first carries one of that library's reads
  ([`run_parameters.rs`](../../../../src/calling/run_parameters.rs), module documentation).
- **the census recording terms the fit ran under.** These identify *which* census produced the
  numbers. They are recorded in the census file rather than in the psp header, because several
  different censuses can be built from one psp
  ([`parameter_prepass_joint_records.md`](parameter_prepass_joint_records.md) §6.1) — a psp has no
  single census to name. **A mismatch here is not a refusal**: the numbers are still numbers, and
  the run demotes the whole file to `Supplied` (§2.1) and carries on.

**The first three refuse and the fourth demotes**, and the line between them is whether the file
can still be *interpreted*. A file against another reference cannot: its strata mean something
else. A file fitted from a different census of this same cohort can — it is simply less warranted.

---

## 7. When it is written, and where

> **Superseded 2026-10-16** by [`command_line.md`](command_line.md) §7 (owner's ruling): a
> calling run no longer writes a parameters file beside its VCF. Only `estimate-parameters` writes
> one, because only it produces parameters. A calling run records the numbers it scored with in
> its log instead, as a parameters file between two marker lines, so the three purposes below —
> a run reproducible from its own output, a defaults run auditable, an edit that starts from
> something — are served from the log. The text below is kept as the record of the earlier design.

**Every run writes the parameters file it used, beside its VCF, whatever the numbers came from.**
One writer, three sources — a file the user supplied, the defaults in the binary, or the fit — and
after assembly the run cannot tell them apart, which is the point.

Three things this buys, and the third is what makes §8 workable:

- **A run is reproducible from its own output.** The file beside a VCF re-runs that VCF.
- **A defaults run is auditable.** The numbers a run guessed are on disk in the same form as
  numbers it fitted.
- **Editing starts from something.** A user who wants to change one number copies the file their
  run just wrote and changes a line, rather than composing one from this document.

**Writing is unconditional.** An earlier proposal made it a flag that could be switched off; there
is no case for that flag — the file is small beside a VCF (§9) and the run that most needs its
parameters recorded is the one whose operator did not think to ask.

---

## 8. Decision: the defaults live in the binary, not in a shipped file

**Owner's decision, 2026-08-28.** A user choosing to run without a fit should not have to find a
file on disk. So the default for every parameter is a named `pub const` in the source with its
origin recorded beside it, in this repo's existing convention, and "run with defaults" is a flag
rather than a path.

*The alternative — ship a defaults file and make it the only source — was rejected on ergonomics:
it makes the simplest run depend on locating an installed artefact.* What that alternative was
protecting is kept by §7 instead: because every run writes out what it used, a defaults run still
produces the file, so the defaults are inspectable and editable without ever being something the
user has to find first.

**Not every parameter has an honest default, and the file must not hide which.** Three cases:

- **has one**: the base-quality calibration scale (2.0, a stated constant — below), the
  repeat-tract outlier weight (0.07, a swept constant, §3.8), the flat concentration (1.0). All
  marked `Defaulted`.
- **absence is the default**: contamination. A run told nothing about contamination is
  uncontaminated, which is a real model state and not a guess (§3.4).
- **has one, and it has to be measured before it exists** — decided 2026-08-28: the
  per-(stratum × slippage group) slippage numbers. **The defaults are fitted from the GIAB HG002
  alignments** and compiled in like the others.

**The base-quality scale is 2.0 — owner's decision, 2026-10-22.** Every read's reported error
probability is doubled, which claims that Illumina base qualities are optimistic by about a factor
of two. It was 1.0 until then, chosen as the value at which the model does nothing; that rationale
no longer holds, because 1.0 also makes a claim — that the qualities are right — and every fitted
scale measured here refutes it (6 to 8 on GIAB at 5× to 30×, 12 to 17 at 300×). **The measurement
behind 2.0:** on GIAB chr22, HG002, HG003 and HG004 summed against the v4.2.1 truth, 2.0 rather
than 1.0 removes 1,513 false calls for 486 true ones lost at 5×, 1,263 for 427 at 10×, 334 for 15
at 30×, and 241 for one true call gained at 300×; above 2.0, each further step at 5× and 10× removes
about one false call per true call lost, so 2.0 is where the trade stops paying. **It is one human
trio, one library each, one chromosome**, and it applies to every `--defaults` run of any species,
none of which was measured.

**The slippage default is the softest number in the file, and it should be read that way.** It is
one individual, one library preparation, one genome, standing in for every chemistry a run might use
— where the base-quality scale is one factor on numbers every library reports for itself, and
contamination's default is a real model state. A tomato PCR library taking a human PCR-free slip
rate is a guess in a way that a scale of two on its own reported qualities is not. Two
consequences:

- the default is marked `Defaulted` like the rest, and its origin — which alignments, at what
  depth, on which date — is written into the file as a comment beside it, so a user can see what
  they are inheriting without opening this document;
- **the measurement does not exist yet.** Nothing in this repo has fitted slippage from HG002 for
  this purpose. Until it does, a run without slippage numbers has no defaults to fall back on, and
  the fallback behaviour is whatever `StratumFits` already does with an absent
  `(stratum, slippage group)` row — see §12, question 1.

---

## 9. Cross-cutting concerns

**Size. Corrected 2026-08-28, on rows measured from the built shape** — an earlier version of this
paragraph counted three axes and missed the largest one.

**Four axes, and two of them grow with the cohort.** One row per read group (§3.3, §3.4), one row
per sample (§3.5), one row per (stratum × slippage group) (§3.7) — and **one row per (read group ×
stratum × ploidy)**, which is the grain the repeat-tract substitution rate is fitted and stored at
(`StratumKey`, [`repeat_strata.rs`](../../../../src/parameter_estimation/repeat_strata.rs)). §3.7's phrase
"per stratum: the substitution rate" understates it: the rate is per read group as well, because
how often a base misreads inside a tract is a property of the chemistry.

Tomato SL4.00 has 141 strata at the STR path's calling floors, and a run usually has one slippage
group. Measured on the one-row-a-line inline form: **146 bytes an inbreeding row, 146 a
substitution-rate row.** At the top of the committed range — 3,000 samples, one library each:

| axis | rows | size |
|---|---|---|
| per sample (§3.5) | 3,000 | **0.44 MB** |
| per (read group × stratum × ploidy) (§3.7) | up to 3,000 × 141 | **up to 62 MB**, and 6 MB where one stratum in ten carries a fitted rate |

So the per-sample axis is what the old paragraph said it was — a few hundred kilobytes, negligible
beside the VCF, still openable in an editor. **The substitution rate is not**, and how large it
gets is set by how many (read group × stratum) pairs a cohort actually fits a rate for, which
nothing here has measured. A row exists only where one was fitted.

**What follows for a design, and it is not settled here.** At a few dozen samples the file is a few
megabytes and nothing needs doing. At a thousand it is the largest artefact a run writes that is
not a VCF. Two ways out if it matters — pooling the rate across read groups, which throws away a
chemistry distinction the fit makes, or writing this one table in a form that is not one line a
row — both cost something §1.2's goals ask for, and neither should be chosen before somebody counts
the fitted pairs on a real cohort.

**Memory.** Read once at run start into `RunParameters`, which is "assembled once, before any locus
is called, and never written afterwards"
([`run_parameters.rs`](../../../../src/calling/run_parameters.rs)). The file's parsed form is
dropped after assembly; nothing holds the TOML tree during calling.

**Concurrency.** None. The file is read before any worker starts and written after the last locus
is emitted. It is the one part of a run with no parallelism to get wrong.

**Errors.** Every refusal in §6 names the field and the two values that differ, in the shape the
census's own refusal already uses. A malformed file fails at read with a line number, which is what
using an existing parser buys.

---

## 10. Reuse map

| what | existing code | how it is reused |
|---|---|---|
| the numbers themselves | `RunParameters` ([`run_parameters.rs`](../../../../src/calling/run_parameters.rs)) | the file is its serialised form; the four assembly rules become §3 and §5 unchanged |
| value + warrant + count | `Estimate<T>`, `Provenance` ([`parameter_estimation/mod.rs`](../../../../src/parameter_estimation/mod.rs)) | written as-is; `Supplied` already exists for this file's sake |
| what a run used, for an output | `RunParameterReport` (`run_report.rs`, since removed) | was to become a *view over* the parameters file; it has been removed, and a calling run now writes the parameters file itself into its log |
| TOML parse/emit | the `toml` crate, already a dependency of the psp header ([`src/psp/header.rs`](../../../../src/psp/header.rs)) | no new dependency |
| binding by digest, and refusing on mismatch | the census file's identity block ([`census_file.rs`](../../../../src/parameter_estimation/joint/census_file.rs)) | the same shape one level up (§6) |

**Parity oracle:** the two-mode comparison already required by
[`run_streaming.md`](run_streaming.md) §12 — the same cohort, called in psp mode from the fit in
memory and in direct mode from the file that fit wrote, must give the same VCF.

---

## 11. Deferred, with a recommended home

- **What the VCF header prints from this file.** The emission step's document. This one settles
  what is available, not what is shown.
- **A command that writes the defaults without running a caller.** Useful and cheap, but it is a
  command-surface question and belongs with the rest of `pvc`'s subcommands, whose
  names kebab-case from their enum variants
  ([`cli/command_line.rs`](../../../../src/cli/command_line.rs)).
- **Merging two parameters files** — for instance taking one cohort's chemistry with another's
  population numbers. No use for it has arisen; if one does, it belongs in this document rather
  than in a tool.
- **A version field's migration policy.** The file carries a version from the start; what a reader
  does with an older one is deferred until there is an older one.

---

## 12. Open questions

1. **Where the default slippage numbers come from — RESOLVED 2026-08-28 (owner): fit them from the
   GIAB HG002 alignments and compile them in.** This replaces the earlier framing, which asked
   whether a run without slippage should refuse to call repeat tracts or fall back to the tract
   ladder's bottom rung; with a measured default there is a third answer, and it is the one that
   lets a defaults run call tracts at all.

   **What is still owed, and it is work rather than a decision:** the measurement. Which strata it
   covers, at what depth, and what happens at a stratum HG002 does not populate — a repeat class
   that is rare in one human genome but common in a plant — are the fit's questions and belong in a
   report beside the other parameter measurements
   ([`../research/`](../research/)). Until that report exists, §8's third bullet has no numbers
   behind it, and a run with no slippage falls through to whatever `StratumFits` does with an
   absent `(stratum, slippage group)` row today
   ([`stratum_fits.rs`](../../../../src/parameter_estimation/joint/stratum_fits.rs)) —
   behaviour that already exists for partially-fitted runs and that nobody has traced. **Trace it
   before writing the reader**, because if it silently produces a score rather than refusing, the
   gap between "no default yet" and "default compiled in" is invisible in the output.
2. **Whether the ordinary-site prior's moments are written beside the seed — OPEN.** §3.6 writes
   the seed because it is what calling reads. The moments are what a human can interpret.
   **Leaning: write both, with the moments marked informational and ignored on read.** The risk is
   a user editing the moments and expecting the seed to follow. Confirm before code.
   **Resolved 2026-10-16 (owner): both**, as the leaning said — the informational table of §3.6's
   amendment, whose comment says a calling run reads none of it.
3. **Whether the read-group table belongs in this file at all — OPEN.** It is not a fitted number;
   it is run identity, and the alignment files already carry it. It is here because §6 needs
   something to check the dense read-group axis against. **Leaning: keep it, as identity rather
   than as parameters**, in its own section so nobody mistakes it for something to edit.

---

## 13. How we know it works

1. **Round-trip.** A `RunParameters` assembled from a real fit, written and read back, is equal to
   the original — every float, every warrant, every count. This is goal 1 and it is the test the
   whole design rests on.
2. **The two-mode oracle.** The same cohort called in psp mode from the fit in memory, and in
   direct mode from the file that fit wrote, gives the same VCF
   ([`run_streaming.md`](run_streaming.md) §12).
3. **Each of §5's five rows is a test.** A file with an absent contamination table gives an
   uncontaminated run; one with a zero fraction and non-zero counts gives a measured-and-clean read
   group; a `Defaulted` scale does not read back as fitted, even at a value a fit could give. These are the states a reader
   collapses, so each needs a fixture where collapsing them changes an answer — not merely a
   fixture where they differ.
4. **Each of §6's three refusals fires, and names the field.** A file against another reference,
   one with a sample the run does not have, one with a gap in the read-group ids.
5. **The fourth binding demotes rather than refuses**, and the demotion is visible in the run's
   report: same genotypes, every warrant `Supplied`.
6. **A hand-written minimal file runs.** Someone writes the smallest file that calls a cohort — no
   contamination, defaults where allowed — from this document alone, and it works. That is goal 3,
   and it is the only test here that cannot be automated.
