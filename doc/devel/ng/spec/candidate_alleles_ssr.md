# ng step 6 at a repeat tract — choosing the tract sequences a locus is called over


> **⚠ 2026-08-26 — the repeat tract's genotype prior no longer indexes its seed by the
> cohort's modal repeat count**, so every sentence below that justifies carrying the mode
> *for the prior* has lost its reason. The seed is now the fitted **length spectrum** the
> joint repeat fit produces per stratum, indexed by whole-repeat offset from the
> **reference** tract length, which every locus already knows
> ([`../spec/population_diversity.md`](../spec/population_diversity.md) §4.2; built by step
> E2e of [`../impl_plan/calling_loop.md`](../impl_plan/calling_loop.md)). Handing the mode
> where the reference length belongs is now a measured error: it moves 0.595 of the prior's
> mass off the reference length onto 0.091 on `seed_ssr`'s own fixture. **Whether selection
> should still carry the mode is undecided and is this document's to settle** — it may have
> uses of its own; what it no longer has is this one.
*Design spec, 2026-08-24. **Built: `src/calling/allele_candidates/ssr.rs`.** Second of two documents on
candidate selection. It inherits everything in
[`candidate_alleles.md`](candidate_alleles.md) — the support rule, the cap and its ranking, the
verdict, the reference at index 0, where it runs — and replaces only what a repeat tract needs
replaced. **Read that one first**; this document does not restate it. The types and signatures
are [`../arch/candidate_alleles_ssr.md`](../arch/candidate_alleles_ssr.md).*

*Reads on: [`locus_generation_ssr.md`](locus_generation_ssr.md) — the observations this narrows;
[`cohort_merge.md`](cohort_merge.md) §4.2. Read by: [`calling_priors.md`](calling_priors.md) §5,
which lays the prior's mass over the same ladder this builds, and
[`read_likelihoods.md`](read_likelihoods.md) §4.5, whose junk term is spread over the lengths this
candidate set can reach.*

*Production's equivalent is
`d9e7b076:src/ssr/cohort/candidate_set.rs` with
`d9e7b076:src/ssr/cohort/rung_ladder.rs`. Everything said about them is a
record of what they do, not a proposal to change them — `src/ssr/` was frozen production, deleted on 2026-09-13; the paths above name it at commit
`d9e7b076`, the last that held it.*

---

## 1. What this is

**At an ordinary locus the merge has already unified every sample's observations into one flat
table, and selection is a bar and a cap over it. At a repeat tract that is not enough, because the
alleles are not unordered.** A tract of 11 repeats is adjacent to one of 10 and one of 12 and far
from one of 4, and both the genotype prior and the stutter model are written on that ordering.
Selection here therefore has structure: sequences are grouped by how many repeats they carry, each
sample nominates which groups to promote, and the sequences inside a promoted group each face the
support rule.

### 1.1 Goals, beyond the ones inherited

1. **Produce a candidate set the genotype prior can index.** The prior's mass falls off
   geometrically with distance from the cohort's modal repeat count
   ([`calling_priors.md`](calling_priors.md) §5.1), so the grouping by repeat count is the prior's
   own index and not an implementation choice.
2. **Offer both spellings of one repeat length where the reads show both.** An interrupted repeat
   — two tract sequences of the same length differing by an interior base — is a real allele class
   and the read likelihood already separates the two by about 28 Phred per distinguishing base
   ([`read_likelihoods.md`](read_likelihoods.md) §4.6).

### 1.2 Non-goals

Everything in [`candidate_alleles.md`](candidate_alleles.md) §1.2, plus: **this does not model
stutter.** Which tract lengths a polymerase can slip to is the read likelihood's
([`read_likelihoods.md`](read_likelihoods.md) §4.2); selection only decides which observed
sequences are worth scoring.

### 1.3 Vocabulary

- **tract sequence** — the bases a read showed across the repeat tract, as the locus generator
  minted them ([`SequenceObservation`](../../../../src/locus_generation/mod.rs)). An ng repeat
  allele **is** a sequence, never a repeat count: two alleles of the same length can differ inside
  ([`locus_generation_ssr.md`](locus_generation_ssr.md) §3).
- **rung** — all the observed tract sequences carrying the same number of repeats, grouped. The
  set of occupied rungs at a locus is its **ladder**. Production's word, and it is used here
  because [`calling_priors.md`](calling_priors.md) §5.1 already writes the prior on it.
- **spanning reads** — a sample's reads that crossed the whole tract and so name a length. A read
  that ran out inside it does not, and is held apart (§8).

---

## 2. What this needed from the merge

> *Built since.* `CohortObservation` carries the locus kind (`pub kind: LocusKind`,
> `src/cohort_observation.rs`), and with it the motif. The first two paragraphs describe the code
> of 2026-08-24.

**The merge closes repeat-tract loci but the assembled observation cannot key a ladder.** Closing
handles them deliberately — a tract is exempt from the span cap, and the exemption is exhaustive
on the locus kind so a new kind is a compile error rather than a silent default
([`close.rs:110-125`](../../../../src/run/cohort_merge/close.rs)). But the assembled
`CohortObservation` carries only the region, the allele table and the per-sample rows
([`build.rs:922-929`](../../../../src/run/cohort_merge/build.rs)): **it drops the locus kind,
and with it the motif.** Without the motif there is no period, and without a period there are no
repeat counts and no ladder.

**That is one field on the merge's own type and it is the merge's to add**, not this step's. It is
stated here because it is the scheduling fact: the ordinary path of
[`candidate_alleles.md`](candidate_alleles.md) is buildable today and this document is not.

**A second thing is already in place and worth knowing**, because an earlier reading of this
module said otherwise: the merge's per-sample rows are keyed on `(allele, read group)`, not pooled
([`SupportedAllele`, `build.rs:1089`](../../../../src/run/cohort_merge/build.rs)). The stutter
model is fitted per read group, so the STR emission needs them apart, and it has them. **The
support rule pools them back** — it counts reads, and a read is a read whichever lane it came from
— which is deliberate and is the one place pooling is correct
([`SampleSupport::pooled_support_for`, `:1070`](../../../../src/run/cohort_merge/build.rs)).

---

## 3. The ladder — ported, and why

**A rung is keyed by repeat count: the tract sequence's length in bases divided by the motif's,
rounded down.** Production keys it exactly so
(`d9e7b076:src/ssr/cohort/rung_ladder.rs:291-320`) and ng keeps it, because
the prior's geometric seed is indexed by the same quantity and the two must land on the same
integer ([`calling_priors.md`](calling_priors.md) §5.1). **Inside a rung, sequences stay separate
by exact bytes** — the grouping is for nomination and for the prior, never a merge of evidence.

**One inconsistency in production is not ported.** Its periodicity gate measures a read's tract in
**bases** while the ladder keys in **units**
(`d9e7b076:src/ssr/cohort/candidate_set.rs:114-145` against
`d9e7b076:src/ssr/cohort/rung_ladder.rs:301`), so a 13-base read at a
dinucleotide is judged out of frame by the gate and then pooled onto rung 6 with the 12-base
reads, where it counts toward that rung's totals. ng measured both in units while it had the
gate, and has had none since 2026-10-22 (§7). Recorded as a fact about the code, not as a
criticism of a caller that works.

---

## 4. Which rungs a sample nominates

**Decision: a sample nominates every repeat count whose spanning reads clear the inherited support
rule, and the two best-supported of those are promoted — with, when it resolved fewer than its
ploidy, its own lengths below the bar (only if it resolved a non-reference length and not the
reference) and then the `±1` neighbours.**

```text
a sample s nominates repeat count L  ⟺
        spanning_reads_s(L) ≥ max( 2,  ceil( 0.05 × spanning_reads_s ) )

promote the top `ploidy` by support;
if fewer than `ploidy` cleared it, some did, and the reference length did not:
    also promote s's best-read lengths below the bar, up to `ploidy` in all
if still fewer than `ploidy`: also promote each nominated L's occupied ±1 neighbours
```

The `±1` rescue is production's and is kept for its reason: a sample whose two copies the reads
could not resolve is more likely to carry a neighbour of what it did resolve than anything else,
and "occupied" keeps it honest — a neighbour is added only where some sample's reads actually
reached that length
(`d9e7b076:src/ssr/cohort/candidate_set.rs:221`). **Nothing here invents a
length.**

**Lengths below the bar, when fewer lengths are resolved than copies** (2026-12-05). Before the
rescue, a sample whose reads resolved a non-reference length and not the reference, and fewer
lengths than its ploidy, also promotes the lengths its own reads reached too seldom to clear the
bar — most reads first, ties to the shorter (on an STR bundle, the lexicographically smaller vector
of run counts) — until it has `ploidy` of them. Only a length with a spelling the read model can
score is promoted. These count as lengths the sample's reads earned (§5), so each keeps its best
spelling, and the likelihood decides whether it is a copy or stutter. A sample that resolved the
reference, or nothing, promotes nothing this way: in the first its odd read is far more often
stutter, and in the second no copy is accounted for. Where the sample filled its ploidy this way
the rescue does not run for it. It is a single-sample, low-depth gain: on GIAB HG002's
tandem-repeat benchmark it finds a few hundred more indels at 5× and 10× with slightly fewer false
indel records, and is neutral at 30× and in cohorts. **Its cost is wrong genotypes at truly
homozygous samples**, which meet "fewer lengths resolved than copies" too: at 5×, 73 tracts right
before are now called heterozygous where the truth is homozygous (50 at 10×), against 183 tracts
newly right (102 at 10×)
(`put_forward_lengths_below_the_bar` in `src/calling/allele_candidates/ssr.rs` has the numbers
and what it does across the input range;
`doc/devel/reports/implementations/x1c_v2_2026-12-05.md` the measurement).

### 4.1 What is replaced, and what it costs — measured

**Production nominates a repeat count only if its read count exceeds *both* neighbouring counts by
more than three reads** (`is_clear_peak`,
`d9e7b076:src/ssr/cohort/rung_ladder.rs:274-288`, `prominence = 3` at
`d9e7b076:src/ssr/cohort/candidate_set.rs:83`). Two consequences follow
from the predicate itself, before any data:

- **A sample heterozygous for two adjacent repeat counts has no clear peak.** With the two lengths
  at similar read counts, neither exceeds the other by three. The rescue does not save it, because
  it iterates over the peaks that *were* found and there are none
  (`d9e7b076:src/ssr/cohort/candidate_set.rs:239-258`) — so such a sample
  nominates nothing at all and the locus falls back to whatever other samples and the reference
  supply.
- **It is an absolute read count with no depth term**, so it binds only at the shallow end: a
  sample needs four reads at one length with both neighbours empty to nominate anything, and at
  300 reads a clear peak is never in doubt.

**And a one-repeat difference is the commonest heterozygote at a tract**, so this is not a corner.

*Measured 2026-08-24 on GIAB HG002 (`benchmarks/ssr_hg002/`), real reads through production's own
Stage-1 pileup over the 13,272-tract Tier catalog, scored against the assembly-derived truth
genotypes. **Of HG002's heterozygous tracts, 51% carry their two copies one repeat apart.** The
table gives the fraction of tracts where **both** true repeat counts are offered as candidates.*

| HG002 coverage | tracts scored | median spanning reads | production's rule | the rule of §4 |
|---|---|---|---|---|
| 5× | 179 | 4 | 33% | 100% |
| 10× | 3,858 | 8 | 35% | 98% |
| 20× | 11,365 | 16 | 45% | 98% |
| 30× | 12,593 | 23 | 50% | 98% |
| 50× | 12,846 | 39 | 60% | 98% |
| 300× | 12,905 | 229 | 78% | 97% |

*The 5× row rests on 179 tracts — the rest were refused by the depth gate of §6 — and is
indicative only. Homozygous tracts score 99.9–100% under both rules, which is the control: a
broken truth join would fail those too, and the rule fails only where the mechanism above predicts
it will.*

**The replacement is cheaper as well as better, which is unusual enough to state.** At 300×
production offers 1.65 candidate repeat counts per tract of which 0.52 are neither true allele nor
reference; the rule of §4 offers 1.28 of which 0.15 are. At 30× the two are level on cost — 1.28
candidates each — and 48 points apart on recall. **This is not a trade.**

**Why tomato could not have found this, and it matters because tomato is where this project's
repeat-tract work has been done.** The panel is an extreme selfer — apparent `F_IS` about 0.82
([`calling_priors.md`](calling_priors.md) §5.1) — so heterozygotes of any kind are rare and
adjacent-length ones rarer still. **The one measurement that looks like it contradicts §4.1 was
made there**: production's own drop attribution, on the tomato panel in July 2026, put "the
variant was never nominated as a candidate" at 3 of 108 confident real misses
([`ssr_emission_drop_attribution_2026-07-08.md`](../../reports/ssr_emission_drop_attribution_2026-07-08.md)).
**That 3% is a fact about a selfing panel, not about the mechanism.** HG002 is outbred and about
72 tandem repeats in 100 are heterozygous there
([`calling_priors.md`](calling_priors.md) §5.3).

---

## 5. Two spellings of one repeat length

**Decision: a second sequence on an occupied rung faces the same support rule as everything else —
no representative is privileged and no recurrence bar applies.**

```text
a tract sequence q survives  ⟺  ∃ sample s :
        reads_s(q) ≥ max( 2, ceil( 0.05 × spanning_reads_s ) )
```

That is the inherited rule of [`candidate_alleles.md`](candidate_alleles.md) §3 asked of the
*sequence* rather than of the rung. The rungs decide which lengths are in play (§4); within a
promoted length, every spelling stands on its own reads.

**Production does something different and it cannot work below three samples.** It promotes the
rung's best-supported sequence unconditionally and makes any sibling clear all three of: 8 reads,
**3 distinct samples**, and 10% of that rung's reads
(`d9e7b076:src/ssr/cohort/candidate_set.rs:169-191`, constants at
`d9e7b076:src/ssr/cohort/candidate_set.rs:86-88`). The three-sample term is an absolute
constant with no cohort-size clamp, so **at one and two samples no second spelling can ever be
promoted** — the mechanism is simply absent. Production clamps the *other* recurrence constant for
small cohorts and not this one
(`d9e7b076:src/ssr/cohort/driver.rs:368`), so the omission is visible in its own
code.

*Measured 2026-08-24, same HG002 runs, scored at **sequence** level: each haplotype's tract
sequence reconstructed from the reference tract plus the phased truth VCF's edits inside it, then
looked for among the candidates each rule offers. "Shown by some read" is the ceiling the evidence
allows — a rule cannot offer a sequence no read carried.*

At 300×, of 11,978 tracts scored:

| class | tracts | production | the rule of §5 | shown by some read |
|---|---|---|---|---|
| homozygous | 11,283 | 99.8% | 99.8% | 99.9% |
| heterozygous, different repeat length | 399 | 72.4% | 86.0% | 90.0% |
| **heterozygous, same repeat length, different spelling** | **296** | **35.1%** | **86.1%** | **93.6%** |

**The same-length class is 43% of HG002's heterozygous tracts — 296 of 695 — and production offers
both spellings at about a third of them.** The third it does reach are the ones where one copy
happens to equal the reference tract, which is seeded free; the other copy is covered by the rung's
representative, and the representative is the only sequence per rung a single-sample run can get.
Production's figure is flat across the whole coverage ladder — 33% at 10×, 38% at 30×, 35% at 300×
— because the limit is structural rather than evidential.

**One exception: a length the reads earned keeps one spelling** (owner, 2026-10-10). Where some
sample's own reads nominated a length (§4, before the `±1` rescue) but sequencing errors split
them across spellings so that no spelling reached the bar, the length's best-supported spelling
is admitted — the most reads, then the one closest to a pure run of the motif, then the lexically
smaller. Without it the length §4 said was real is lost: on the stuttering benchmark at one
sample and 15×, a 5-base repeat whose sample had lost two copies showed it on three reads, two of
them with one wrong base, so three spellings of one read each and no candidate. The reads that
carry an error still count for the admitted spelling through §4.3's substitution term of
[`read_likelihoods.md`](read_likelihoods.md). A rescued neighbour, which no sample's reads
earned, gets nothing from this; nor does a length the reference tract or an admitted spelling
already stands for.

**A sequence with no whole repeat is never admitted**, by any rule (owner, 2026-10-10). The tract
model cannot score it, and admitted it stopped the whole locus one step later, at the driver's
conversion to non-zero repeat counts — taking every sample's real alleles with it. On the
stuttering benchmark three soft-clipped reads spelled a 6-base repeat as empty, and the segment
was lost.

**The rule of §5 costs fewer candidates, not more:** 1.26 sequences per tract at 300× against
production's 1.57.

**Why the share is 5% here too.** Sweeping it at 300×: 2% reaches 88.5% on the same-length class
at 1.46 candidates per tract, 5% reaches 86.1% at 1.26, 10% reaches 85.8% at 1.22, 20% reaches
84.5% at 1.20. **The knee is between 2% and 5%, and 5% is chosen so that one number governs both
paths** ([`candidate_alleles.md`](candidate_alleles.md) §3.3 settles the same value on the
ordinary path). It costs 2.4 points of same-length recall against 2% at 300× and nothing at all at
30× and below, where the floor binds.

**This answers a question the genotype prior was holding open.** [`calling_priors.md`](calling_priors.md)
§5.2 asks how a rung's prior weight divides between two alleles that sit on it, and could not be
answered while it was unknown whether both are ever selected. They are, at about 86% of the tracts
where the reads allow it. **Leaning, and it is that document's decision, not this one's: divide the
rung's weight evenly**, because the support rule has already established both are real and
weighting the division by reads would count the same evidence the likelihood is already using.

---

## 6. The gates that are not ported

**Two of production's three locus gates read the cohort, and one is measured badly broken at a
single sample.** [`candidate_alleles.md`](candidate_alleles.md) §3.2 makes reading the cohort
disqualifying; this section is what that costs in ported code.

**The depth gate is dropped entirely.** `min_cohort_depth = 10` is a **sum over the cohort**
(`cohort_depth`, `d9e7b076:src/ssr/cohort/candidate_set.rs:94-100`,
constant at `d9e7b076:src/ssr/cohort/candidate_set.rs:84`), so the same tract is refused
alone and admitted in company. *Measured on HG002 as a single sample, 13,272 tracts:*

| coverage | median spanning reads | tracts refused as `LowDepth` |
|---|---|---|
| 5× | 4 | 13,091 (98.6%) |
| 10× | 8 | 9,359 (70.5%) |
| 20× | 16 | 1,649 (12.4%) |
| 30× | 23 | 369 (2.8%) |
| 50× | 39 | 90 (0.7%) |
| 300× | 229 | 22 (0.2%) |

At 63 tomato accessions at 3 reads a position the same gate passes almost everything, because the
sum is about 190. **Depth is asked once, upstream, per sample, by the merge's keep rule**
([`cohort_merge.md`](cohort_merge.md) §4.3), and asking it again here with a cohort denominator is
the drift the merge itself retired in August. There is no depth verdict
([`candidate_alleles.md`](candidate_alleles.md) §6.2).

**The three sibling constants are dropped**, replaced by §5's rule: `min_same_length_reads = 8`,
`min_same_length_samples = 3` and `min_same_length_fraction = 0.10`. Two of the three read the
cohort and the middle one is dead below three samples.

**The cap of 24 and its refusal are dropped**, replaced by a cap of 32 with
truncation ([`candidate_alleles.md`](candidate_alleles.md) §4). Production's is checked against a
set that grows monotonically with cohort size and refuses the locus outright
(`d9e7b076:src/ssr/cohort/candidate_set.rs:272-276`), so at a large panel it
refuses loci for being polymorphic rather than for being bad.

---

## 7. The periodicity verdict — removed (owner, 2026-10-22)

**A repeat tract is always genotyped.** Selection has no verdict of its own beyond the two it
inherits ([`candidate_alleles.md`](candidate_alleles.md) §6.2), and a read whose length is not a
whole number of motif units from the reference tract's is a read like any other: nomination counts
it on the rung its length floors to (§3), and the read likelihood scores it with the stutter
model's part-repeat regime or, failing that, the junk term
([`read_likelihoods.md`](read_likelihoods.md) §4.2, §4.5) — as it already did at every tract the
check let through.

**What the check was.** Until 2026-10-22 a periodicity check ran before everything in §4 and §5.
A read was *off the grid* when its tract length differed from the reference tract's by something
other than a whole number of motif units. A sample was non-periodic when more than a tenth of its
spanning reads were off the grid, and at least two of them; a read showing a deletion across the
tract's edge never counted. When no sample was periodic the tract was refused as `NotPeriodic`:
it was called over the reference tract alone, so it wrote no record, and the run report listed it.
The tenth was production's `max_out_of_frame_frac`, inherited and never measured (§12, Q1).

**Why it was removed.** Measured on GIAB chr22 at 30×, HG002, HG003 and HG004 called together and
scored with hap.py against the GIAB v4.2.1 truth: switching the check off gained 33 true indels and
4 true SNPs, for 4 more false calls in total. In HG002 every one of the 12 tracts it refused
carried a true variant that DeepVariant calls correctly, and 3 of them were homozygous. A typical
one is chr22:19052415, a `CA` repeat of 13 units: 13 reads at the reference length and 12 one unit
shorter, a clean heterozygous deletion, refused for 3 reads carrying a 5-base insertion that the
aligner had placed at the read's very end (CIGARs `127M5I16M` and `129M5I14M`).

**The refusal recorded here on 2026-10-03 is no longer made.** HG002's `chr1:206,838,725`, a
75-base `CCTTC` tract whose truth is a 1/2 of one and two units shorter, was refused for 8 of its
55 spanning reads off the grid, five of them reads the mapper spelled six bases longer near the
read's end. Whether it is now genotyped right has not been measured. The details are in
`doc/devel/ng/research/giab_unexplained_fn_2026-10-03.md` §2.

**An STR bundle lost the same check earlier**, on 2026-10-12
([`str_bundle_loci.md`](str_bundle_loci.md) §7.2), for the same kind of reason: real alleles whose
length change is not whole units.

---

## 8. What this path does *not* owe, and what it decides for others

**No leftover pool.** [`candidate_alleles.md`](candidate_alleles.md) §5 exists because the
SNP/indel likelihood needs the error mass of reads matching no candidate. **This path needs none:**
a read no allele explains is already carried by the junk term, spread uniformly over the tract
lengths the stutter model can reach from the candidate set
([`read_likelihoods.md`](read_likelihoods.md) §4.5, and `reachable_length_count` in
[`../arch/read_likelihoods.md`](../arch/read_likelihoods.md) §4.1). A read at an unselected length
lands there by construction.

**But the candidate set is that term's denominator, which is a coupling worth naming.** Widen the
set and the junk floor per length falls; narrow it and the floor rises. This is why a candidate may
not be added between two passes of the frequency loop
([`calling_em_loop.md`](calling_em_loop.md) §4's table) and why a discovery round that would
overflow the cap is refused rather than allowed to evict
([`candidate_alleles.md`](candidate_alleles.md) §6.3).

**Partial reads are read here only where they single out one sequence (§8.1, adopted
2026-10-13).** A read that ran out inside a tract gives a lower bound on the length, not a length,
and the merge holds it on its own axis
([`PartialObservation`, `build.rs:1130`](../../../../src/run/cohort_merge/build.rs)). Such a
read nominates no rung and counts toward no denominator — the treatment
`reads_compared_with_reference` gives it upstream — unless its bases fit exactly one sequence of
the table, when §8.1 counts it as a read of that sequence. **One consequence belongs to the merge,
not here, and is already booked there:** a sample carrying an allele too long for a read to span
shows no complete observation, so the merge's variability filter reads it as *nothing varied*, and
"one line of the rule has to change for that to mean what it says, and only on this path"
([`build.rs:1025-1034`](../../../../src/run/cohort_merge/build.rs)).

### 8.1 A partial read that singles out one sequence counts (adopted 2026-10-13)

*Proposed 2026-10-12 and measured behind an environment switch; adopted by the owner on
2026-10-13 from the measurement below, after a code review, as the only behaviour — there is no
switch. Built in `src/calling/allele_candidates/deciding_partial_reads.rs`, for STR segments and STR
bundles alike ([`str_bundle_loci.md`](str_bundle_loci.md) §7.6). Review:
`doc/devel/reports/reviews/str_partial_read_nomination_2026-10-13.md`.*

**Why.** At low depth a sample's second allele is often shown by fewer than two crossing reads,
so it never clears the floor of two reads and is never offered. At one simulated sample, PCR, 5×,
the bundle caller got 99 of 208 variant cells right against the generic path's 115, and this is
the reason the implementation report gives. Partial reads are about half of the reads at a repeat,
and before this rule they scored candidates but nominated none.

**What a partial read can say.** It cannot spell an allele: it stops before one end. But it can
rule alleles out. Read from the flank it held, its bases either are what a carrier of an allele
would show — the allele, then the reference flank past it — or are not. A read that ended inside
the repeat fits every allele long enough to hold what it showed, so it usually decides nothing. A
read that ran past the repeat's far end into the flank fits only the alleles of exactly the length
it crossed.

**The rule reads the table, not every allele there could be.** A read that ended inside the
repeat, longer than every sequence of the table but one, fits that one alone and counts for it,
though a longer allele no crossing read spelled would fit it as well. That is the closed reading
the precise rule below gives, kept deliberately (pinned by
`a_read_ending_inside_the_repeat_past_every_shorter_allele_counts_for_the_longest`); its risk is
a sample carrying an expansion too long to cross, whose partial reads would then count for the
longest spelled sequence. Requiring a counted read to show at least one flank base would remove
that, and would also stop bundle reads that end inside the hull from counting; it is unmeasured
(open question 1 of the review).

**The rule, in plain words.** *When a partial read fits exactly one of the sequences the locus's
crossing reads spelled, it counts as one more read of that sequence for its sample: in that
sequence's reads and in the sample's total, wherever the support rule is asked.* A partial read
that fits two or more sequences, or none, counts nowhere. A sample whose reads all ended inside
the locus can therefore reach the bar on two partial reads alone, provided a crossing read of some
sample spelled the sequence they single out.

**Precisely.** For a partial read of sample `s` showing bases `w`, held on flank `h`
(`HeldFlank::of_witness`), and an allele `a` of the merge's table with flank deletion `(dl, dr)`:

```text
fits(w, a)  ⟺  h = Left  and  a ++ right_flank[dr..]        starts with w
             or  h = Right and  left_flank[..len − dl] ++ a   ends with w
the read counts for a  ⟺  a is the only allele of the table that w fits
```

The comparison is exact, so a read with a sequencing error fits nothing and counts for nothing.
A read showing more flank bases than the stored flank holds (15 by default) fits nothing either;
it would have anchored on them and been a crossing read. Each counted read is added to `s`'s
support row for `(a, the read's group)`, on a copy of the locus, before the support rule, the
ladder, the top-`ploidy` cut, the discovery pre-pass and admission run, and the cap's "this sample
earned it" test asks the bar over the same copy.

**What the counted reads do not reach.** The leftover's read count and error mass — the reads no
written allele explains, which the record's `DP` adds — are taken from the merge's own rows, because
the record adds every partial read to `DP` separately; as first built they came from the copy, and
a partial read that counted for a refused stutter sequence was in `DP` twice. The read likelihood is
handed the merge's own rows and partials; a partial read is never scored as complete.

**Where selection and the read model compare a partial read differently.** At a bundle the read
model walks a partial read through the allele and then the far flank, exactly as the rule above
does. At a segment it does not read the flank: it stretches the candidate to the read's length and
compares the read's flank bases with repeat letters. So a read that counted for a segment allele
because it showed the flank past it is scored by the genotyper as a slightly longer repeat with a
mismatch. The rule still offers the allele; how much the read then weighs in calling it is the
segment read model's question, recorded as a separate change.

**Why this lets alleles in without letting stutter in.** A stutter product's partial reads reach
the flank as often as its crossing reads cross it, so the reads that single out a stutter
sequence are in about the same proportion as its crossing reads. The counted partial reads enter
the denominator as well as the numerator, so the share of a sample's reads a stutter sequence
holds stays where it was, and at depth the share is what refuses it. What changes is the floor at
low depth: one crossing read and one deciding partial read now make two.

**Two limits.**

- **The allele must have been spelled by a crossing read, in some sample.** An allele too long
  for any read to cross gets nothing from this: no partial read can spell it, and a lower bound
  longer than every candidate names no sequence to count for.
- **No partial read counts at a locus where some allele is a deletion across the edge.** A partial
  read records no flank deletion, so a carrier's partial read is spelled as if its flank were
  whole, and it can fit exactly a crossing read the delimiter spelled the same wrong way. As first
  built, without this limit, one `AGC` segment at 50 samples, PCR, 30× lost 18 right calls: the
  edge deletion was carried by 18 samples, 85 of their partial reads singled out a misspelling
  shown by a single crossing read, and admitting it turned every carrier's call wrong.

**Measured, 2026-10-12.** The stuttering benchmark's simulated runs, true stutter, no fit, the
same psps called with the rule off ("off", the selection before this section) and on. A cell is one sample at one segment or bundle;
"right / wrong / missed" are over cells whose truth carries a variant, "false" over cells whose
truth carries none. The 3× runs are the 30× runs' reads subsampled to one in ten.

| run | segments: right / wrong / missed; false — off | on | bundles: off | on |
|---|---|---|---|---|
| 1 sample, PCR, 3× (1,237 / 208 variant cells) | 310 / 180 / 747; 5 | 317 / 179 / 741; 5 | 58 / 29 / 121; 0 | 62 / 28 / 118; 0 |
| 1 sample, PCR, 5× | 607 / 204 / 426; 9 | 615 / 206 / 416; 9 | 99 / 29 / 80; 0 | 108 / 28 / 72; 0 |
| 1 sample, PCR-free, 5× | 589 / 171 / 477; 4 | 598 / 171 / 468; 4 | 91 / 33 / 84; 0 | 94 / 34 / 80; 0 |
| 1 sample, PCR, 30× | 1,223 / 9 / 5; 1 | 1,225 / 8 / 4; 0 | 207 / 1 / 0; 0 | 207 / 1 / 0; 0 |
| 50 samples, PCR, 3× (about 63,700 / 10,760) | 32,289 / 12,838 / 18,585; 2,071 | 32,575 / 12,840 / 18,309; 2,080 | 5,911 / 1,874 / 2,972; 180 | 6,047 / 1,847 / 2,868; 189 |
| 50 samples, PCR, 5× (61,913 / 10,495) | 43,416 / 9,128 / 9,369; 1,451 | 43,529 / 9,114 / 9,268; 1,458 | 7,929 / 1,181 / 1,385; 82 | 7,985 / 1,176 / 1,334; 84 |
| 50 samples, PCR, 30× (61,670 / 10,435) | 61,066 / 293 / 311; 56 | 61,066 / 293 / 311; 57 | 10,407 / 11 / 17; 1 | unchanged |

GIAB HG002, 30×, one sample, PCR-free, per benchmark region (a region with a truth variant is
right, wrong or missed; one without is a false call when a non-reference genotype is written over
it):

| HG002 30× | off | on |
|---|---|---|
| bundles (1,131 with a variant, 1,342 without) | 862 / 151 / 118; 20 | 876 / 148 / 107; 21 |
| segments (7,076 with a variant, 13,107 without) | 6,075 / 757 / 244; 92 | 6,088 / 753 / 235; 94 |

**What it means.** At one sample and 5× the bundles gain 9 right cells in 208 under PCR (99 to
108; the generic path's 115) and 3 under PCR-free; segments gain 8 and 9 in 1,237. At 50 samples
and 3× it moves 286 segment cells and 136 bundle cells from missed or wrong to right, for 9 more
false calls on each ground among about 86,000 and 14,000 cells without a variant. At 30× it
changes almost nothing: no bundle cell at 50 samples, one more false call at segments, and on
HG002 two flips each way between right and a wrong heterozygote — 1 more false call at bundles
and 2 at segments, against 14 and 13 more right. So it does not let stutter in at depth; nor
does it close the low-depth gap: 72 of the 208 bundle cells are still missed at one sample, PCR,
5×. Not yet traced, and the likeliest reason: a second allele no crossing read of any sample
spelled, which this rule cannot reach (the first limit above).

*Adopted as the default, 2026-10-13, and checked against the measurement.* With the switch removed
and the review's fixes in, the same runs called again reproduce the switch-on VCFs: at one
sample, PCR, 5× byte for byte; at 50 samples, PCR, 5× every genotype, allele and `AD` is the same,
and only `DP` moves — down, in 1,653 sample cells of 1,154 records, by 1,668 reads in all, which is
the double count the review found (a partial read that counted for a refused sequence was in `DP`
twice). The scoring above reads genotypes only, so its numbers stand.

---

## 9. One sample and a thousand, three reads and three hundred

**At one sample everything in §4 and §5 still works**, which is the point of removing the three
cohort-denominated constants: the ladder is that sample's histogram, its two best-supported
lengths are promoted, and every spelling on them faces the same rule. §5's table is a
single-sample measurement.

**At three reads a position the ladder is nearly empty and the reference carries the locus.** A
sample with 3 spanning reads clears the rule at one length at most, so it nominates at most one
rung; the candidate set is the reference plus that. This is the same collapse
[`candidate_alleles.md`](candidate_alleles.md) §7 describes and it has the same answer — the union
across samples is what recovers a length one accession could not resolve. On the tomato panel the
share is inert and the rule is a count of 2.

**At three hundred reads the share does the work.** §5's sweep is that measurement: at 300× moving
the share from 2% to 5% cuts candidates per tract from 1.46 to 1.26.

**At a thousand samples the ladder widens with the cohort**, as the ordinary path's table does
([`candidate_alleles.md`](candidate_alleles.md) §4.2), and the cap of six is what bounds it. **A
repeat tract is where that cap is most likely to bind**, because a tract genuinely carries more
alleles than a SNP does — this is the one place the extrapolation of that document's Q2 is most
likely to come true, and §12's Q2 here records it as the same open question seen from this side.

---

## 10. Reuse map

| what | existing code | how ng reuses it |
|---|---|---|
| the rung ladder — keying by repeat count, sequences kept apart inside a rung | `build_rungs`, `d9e7b076:src/ssr/cohort/rung_ladder.rs:291` | **ported**, with the frame inconsistency of §3 corrected |
| per-sample nomination and top-`ploidy` selection | `assemble_candidates`, `d9e7b076:src/ssr/cohort/candidate_set.rs:194` | **shape ported, predicate replaced** (§4.1) |
| the `±1` neighbour rescue and its `occupied` test | `d9e7b076:src/ssr/cohort/candidate_set.rs:239-258`, `d9e7b076:src/ssr/cohort/candidate_set.rs:221` | **ported unchanged** |
| the union across samples, deduplicated by exact bytes | `d9e7b076:src/ssr/cohort/candidate_set.rs:223-227` | ported; the linear `contains` scan is replaced by a set, since the cap is now checked after a bar rather than after an unbounded union |
| the periodicity measure | `is_periodic`, `d9e7b076:src/ssr/cohort/candidate_set.rs:114` | **not ported**: ported per sample at first, then removed (owner, 2026-10-22; §7) |
| the reference tract seeded as allele 0 before any gate | `d9e7b076:src/ssr/cohort/candidate_set.rs:200-202` | ported; it is the inherited invariant ([`candidate_alleles.md`](candidate_alleles.md) §6.1) |
| the depth gate, the three sibling constants, the cap of 24 | `d9e7b076:src/ssr/cohort/candidate_set.rs:80-90` | **not ported** (§6) |

**The oracle is a differential, not a parity test, and that is deliberate.** Three of production's
rules are being replaced on purpose, so byte-identical output is impossible by construction and a
parity test with an escape clause has no failing state. Instead: build the selector so the peak
test, the depth gate and the sibling constants are switchable; with them switched **in**, require
it to reproduce production's candidate set on the tomato panel exactly; then switch them **out**
and report what moved, against the numbers in §4.1 and §5. That has a failing state at both ends.

---

## 11. Deferred, with a recommended home

- **How a rung's prior weight divides between two spellings** — to
  [`calling_priors.md`](calling_priors.md) §5.2, whose question it is. §5 gives it the fact it was
  waiting for and a leaning.
- **The merge's variability filter at a tract too long for a read to span** — already booked at
  [`build.rs:1025-1034`](../../../../src/run/cohort_merge/build.rs) and left there (§8).
- **Carrying the locus kind and motif on `CohortObservation`** — to
  [`cohort_merge.md`](cohort_merge.md), whose type it is (§2). This document cannot be built until
  it lands.
- **A purity adjustment on a candidate's stutter level** — not this step's at all; recorded at
  [`read_likelihoods.md`](read_likelihoods.md) §4.6 as deferred there, and repeated here only so
  that nobody reads §3's rung keying as the place it should live.

---

## 12. Resolved decisions and open questions

**Resolved.**

1. **The ladder is ported**, keyed by repeat count, because the genotype prior is written on the
   same index (§3).
2. **The peak test is not ported.** Measured: production offers both alleles of an
   adjacent-length heterozygote at 33–78% depending on coverage, against 97–100% for the support
   rule, with fewer candidates (§4.1).
3. **Both spellings of one length face the same support rule**, with no privileged representative
   and no recurrence bar. Measured: 35% against 86% at 300× on the class that is 43% of HG002's
   heterozygous tracts (§5).
4. **The share is 5%, one number for both paths** (§5).
5. **The depth gate, the three sibling constants and the cap of 24 are dropped** (§6).
6. **There is no periodicity verdict.** It was ported per sample and removed on 2026-10-22, when
   it was measured refusing real variants (§7).

**Open.**

- **Q1 — the periodicity threshold of 10%. SETTLED 2026-10-22 by removing the check** (owner;
  §7). It was inherited from production and never measured; when it was, on GIAB chr22 at 30×,
  every tract it refused in HG002 carried a true variant.
- **Q2 — how many alleles may a repeat tract be called over? SETTLED at 32** (owner's decision,
  2026-08-24), against the sibling document's six. A tract carries more real alleles than a SNP
  does and the ladder widens with the cohort, so this is where
  [`candidate_alleles.md`](candidate_alleles.md) §4.2's extrapolation is most likely to come true;
  six was inherited from a SNP/indel setting with nothing behind it for tracts.

  **32 costs 528 diploid genotypes a sample a locus** — a locus over `A` alleles has `A(A+1)/2`,
  so six is 21 and 32 is 528, and the calling loop scores every sample against every genotype.
  That is the price, and it is the reason the number is 32 rather than HipSTR's effective ceiling:
  64 alleles would be 2,080.

  **What decided it is that HipSTR has no such limit at all.** Its `gen_candidate_seqs`
  ([`HaplotypeGenerator.cpp:175-235`](../../../../HipSTR/src/SeqAlignment/HaplotypeGenerator.cpp))
  keeps every tract sequence passing an admission test — one sample showing it with ≥2 reads *and*
  ≥20% of that sample's reads, or a cohort-level 5% test — and **never ranks or truncates**. The
  1,000 of `MAX_TOTAL_HAPLOTYPES` is a later safety check on the product across flank and repeat
  blocks, and when it trips HipSTR abandons the locus. So HipSTR controls the count purely by
  strict admission; 32 with truncation plus §4.1's missing-genotype rule keeps more loci callable
  than either that or production's refusal at 24.

  **Still not measured, and the measurement is still owed:** the only STR benchmark with a truth
  set is one sample. *What would confirm 32:* the tomato panel's tracts routed through the merge
  once §2's field exists, histogramming candidates per tract at 1, 4, 16 and 63 accessions. If
  that histogram's tail reaches 32 at 63 accessions, the number is too low for a large panel.

  **What the other STR callers allow, since it is the one piece of evidence available before that
  run** (read 2026-08-24 from the vendored trees; the owner asked for it against this question):

  | caller | budget at one tract | above it |
  |---|---|---|
  | **ng, as specified** | **6 alleles counting the reference — 5 alternatives** | truncate to the best six (§4.1) |
  | production's repeat-tract path | 24 candidates (`d9e7b076:src/ssr/cohort/candidate_set.rs:272-276`) | **refuse the locus**, every sample no-called |
  | **HipSTR** | **1,000 haplotypes** (`MAX_TOTAL_HAPLOTYPES`, [`genotyper_bam_processor.h:110`](../../../../HipSTR/src/genotyper_bam_processor.h)) | **abandon the locus** — "Aborting genotyping of the locus as too many candidate haplotypes were found" ([`seq_stutter_genotyper.cpp:609`](../../../../HipSTR/src/seq_stutter_genotyper.cpp)) |

  **HipSTR's thousand is not a thousand tract lengths, and the conversion is the useful part.** Its
  haplotype is a combination across blocks — left flank × the repeat block × right flank — and the
  cap is on the product (`ncombs_` is `nopts_` multiplied over the blocks,
  [`Haplotype.cpp:124-140`](../../../../HipSTR/src/SeqAlignment/Haplotype.cpp)). Each flank
  contributes at most `MAX_FLANK_HAPLOTYPES = 4` and contributes 1 when the flank is invariant, so
  the repeat block's own budget runs from **1,000 tract sequences** where both flanks are fixed
  down to **62** where both are maximally variable. **So ng's five alternatives sit somewhere
  between 12 and 200 times tighter than HipSTR's**, and roughly four times tighter than
  production's 24.

  **That comparison is weaker than it looks in one direction and stronger in another.** Weaker:
  HipSTR's cap and production's are both set where they are *never meant to bind* — both refuse the
  locus when they do, which is the behaviour §4.1 rejects, so their numbers are safety valves and
  not statements about how many alleles a tract carries. Stronger: ng's six is a **working part**
  at a tract in a way it is not at a SNP, and it is the only one of the three that stays useful
  when it binds. **The number still has to be chosen against a measurement rather than against
  these three**, and the measurement above is what would do it. *The cap's value is a field of
  `SsrSelectionConfig::shared`, so a different default for this path costs no code — only a second
  constant and a reason.*
- **Q3 — everything in §4.1 and §5 is one human sample.** The cohort axis is untested on this path
  entirely, because `benchmarks/ssr_hg002/` is single-sample by construction and the tomato panel
  has no repeat-tract truth set. **Leaning: ship as specified** — every rule here is per-sample by
  design, so the cohort enters only through the union, which cannot lose an allele. *What would
  settle it:* a multi-sample repeat-tract truth set, which this project does not have.

---

## 13. How we know it works

- **Unit, the ladder:** two sequences of the same length land on one rung and stay distinct inside
  it; a sequence whose length is not a whole number of motif units lands on the floored rung and
  is counted there once, not twice.
- **Unit, nomination:** a sample with 150 reads at length 10 and 150 at length 11 nominates both —
  the case production's peak test cannot nominate at all, and the single most important test in
  this document.
- **Unit, the rescue:** a sample resolving one length nominates its occupied `±1` neighbours and
  not its unoccupied ones.
- **Unit, spellings:** a rung carrying a pure sequence at 200 reads and an interrupted one at 20,
  in a run of one sample, yields both — production yields only the first, and the test asserts the
  difference rather than the value.
- **Unit, no cohort term:** adding a sample that shows only the reference tract changes neither
  the candidate set nor any other sample's nomination. This is the property that fails first if a
  cohort denominator creeps back in.
- **Unit, one sample:** every rule above produces the same answer with a cohort of one that it
  produces for that sample inside a cohort of sixty-three.
- **Unit, reads off the grid:** a tract carrying reads a part of a unit away from the reference
  length is still selected over, and the alleles its other reads support are admitted (§7).
- **Differential, the oracle:** §10's two runs — reproduce production exactly with the old rules
  switched in, then report the move.
- **Regression, the definition of done:** HG002 at 30× through the whole caller with real
  candidates, scoring at least the 98% adjacent-length recall of §4.1 and the 86% same-length
  recall of §5. The harness for both produced every number in this document on 2026-08-24:
  production's `ssr-pileup` into `examples/ssr_slip_dump.rs` (both since removed; read the example
  at `6799e37c~1:examples/ssr_slip_dump.rs`), scored against
  `benchmarks/ssr_hg002/truth/`.
