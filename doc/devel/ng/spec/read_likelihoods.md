# ng — the read likelihood models

*Design spec draft, 2026-08-19. **Built: `src/calling/likelihood/`.** Second of three documents
on variant calling; the first is the **genotype prior**
([`calling_priors.md`](calling_priors.md)) and the third is the **EM loop** that ties them together
([`calling_em_loop.md`](calling_em_loop.md)). This document defines what the prior gets multiplied by: the caller adds
the two in log space and normalises, and the result is the posterior ng emits.*

*Reads on: [`cohort_merge.md`](cohort_merge.md) — what a cohort observation is, which is this
document's input; [`parameter_prepass.md`](parameter_prepass.md) and its two path siblings
[`parameter_prepass_generic.md`](parameter_prepass_generic.md) and
[`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) — every parameter this model consumes and
none of which it fits; [`alignment.md`](alignment.md) §5.1 and §5.2 — the sequence comparison this
model composes, and the stutter distribution the two documents share;
[`locus_generation_ssr.md`](locus_generation_ssr.md) §3 — what an STR allele is and what a read that
saw only part of a tract claims. Production's equivalent code is
`d9e7b076:src/var_calling/per_group_merger.rs` and
`d9e7b076:src/var_calling/posterior_engine.rs` (SNP/indel) and
`d9e7b076:src/ssr/cohort/read_model/` (STR). Everything said about
those files is a record of what they do, not a proposal to change them — `src/ssr/` and
`src/var_calling/` were frozen production, deleted on 2026-09-13; the paths above name them at
commit `d9e7b076`, the last that held them.*

---

## 1. What this is

**Given that this sample's two copies of this locus are such-and-such, how probable are the reads we
actually saw here?** That is the whole question. The answer is one number per candidate genotype per
sample, in log space, and it is written `Lg` — the **genotype likelihood**. It is built out of a
smaller number, `Lr` — the **read likelihood**, the probability that one copy of one allele produced
one observed sequence.

The caller adds `Lg` to the log-prior of [`calling_priors.md`](calling_priors.md) and normalises
across genotypes. The prior says what is likely before any read is looked at; this says what the
reads change.

*(Notation: `Lr` and `Lg`, never `Q`. `Q` means Phred throughout this project and a second meaning
would collide with it. Where production's code calls the read likelihood `Qᵣ`, this document renames
it on quotation.)*

There are two of these models, because there are two kinds of locus and reads go wrong at them in
different ways:

- **At an ordinary site**, a read can show a base the individual does not carry. One rate covers it.
- **At a repeat tract**, a read can also show a whole repeat more or fewer than the individual
  carries, because the copying enzyme slipped. That is **stutter**, it happens thousands of times
  more often than a base misread, and a model with one substitution rate has nowhere to put it.

**This model fits nothing: it is a pure function of the numbers it is handed and the reads it is
shown.** Every number in it — the per-read-group error rate; the four numbers the parameters fit measures per
stratum, which are how often a read slips, which way, how far, and the substitution rate inside a
tract; and the contamination fractions — is fitted before calling starts
([`parameter_prepass.md`](parameter_prepass.md) §1). §7 lists each one and where it comes from, and
what this document decides is the *shape* the numbers are used in.

**"Fits nothing" is not the same as "everything stays frozen", and an earlier version of this
sentence blurred the two.** Whether the caller *re-estimates* a parameter between its own iterations
and hands this model a new value is the EM loop document's decision, not this one's, and it is a real
decision rather than a formality: **production's STR caller re-fits two of the seven stutter
parameters per locus**, in up to three rounds, shrunk toward the pre-pass's per-stratum value
(`d9e7b076:src/ssr/cohort/em.rs:69`). §6.1 sorts every parameter into what must stay
frozen, what is genuinely a candidate for re-estimation, and what the caller re-estimates without
this model ever seeing it — which is what the EM document will need.

### 1.1 Goals

1. **One formula for both paths, differing in one term.** Both are the same formula (§2), and
   what changes is the **emission** — the answer to *how does one copy of one allele produce one
   observed sequence*, which is a base-quality term at an ordinary site and a slippage term at a
   repeat tract.
2. **Exactly computable from what the merge hands over.** A cohort observation is a distinct observed
   sequence with a count, the ids of the reads that showed it, and a few *summed* per-read
   quantities (§1.4). The ids let each read's haplotype be built; what is summed away is each read's
   quality. **A likelihood that treats an observation's reads as interchangeable when their
   qualities differ is wrong by an amount nobody measured.** §2.3 makes that a contract and §12
   makes it a test.
3. **A read carries a base quality, and the pre-pass fits an error rate. They are different
   things, and the model uses both.** A base quality is the sequencer's claim about one read, and it
   is the only number that says this read is better than that one. The fitted rate covers everything
   else that makes a read show an allele the sample does not carry — a mismapped read, a chimera,
   contamination — and it was measured on this data rather than claimed by the machine. §3.2 keeps
   both: the base qualities say which reads differ, the fitted rate says how large the errors are.
4. **Degrade across the committed range** — one sample to several thousand, a few reads a position
   to several hundred (`CLAUDE.md`, *What this caller has to work on*). §6 answers both ends of both
   axes, and the answer at one sample is *unchanged*, not *degraded*: the read likelihood is a
   per-sample quantity and no part of it should need a cohort. Production's STR model breaks that in
   one place — it spreads its outlier weight over the distinct sequences the whole cohort showed —
   and §4.5 is about it.
5. **Ploidy-generic and multi-allelic from the first line of code**, for the same reason the prior
   is: the biallelic-diploid shortcut is what production had to unpick, and the general form costs a
   loop bound.
6. **A pure function.** Same evidence and same parameters give the same numbers at any thread count,
   in any order.

### 1.2 Non-goals, and what this document does not do

- **It does not fit anything.** See above. If a number in this document has no named source in the
  pre-pass, that is a defect in this document.
- **It does not choose the candidate alleles.** That is candidate generation
  ([`ng_proposal.md`](ng_proposal.md) step 6). This model scores the alleles it is handed.
- **It does not run the EM, and it does not compute a posterior or a genotype.** Those are the third
  document's. This one defines a function; that one decides when it is called and with what.
- **It does not decide whether a site is emitted or what its QUAL is.** Emission is a separate
  question from genotyping ([`ng_proposal.md`](ng_proposal.md) step 11). What this document owes
  emission is a **data likelihood** that is comparable between loci — which is why §3.3 keeps a term
  that cancels in genotyping and §4.5's open question matters more to emission than to calls.
- **It does not align reads.** The comparison of two sequences under a per-base error rate belongs
  to the alignment module ([`alignment.md`](alignment.md) §5.1) and this model composes it. §7 draws
  the line, because [`alignment.md`](alignment.md) §5.2 already draws it from the other side and the
  two documents must not disagree.
- **It does not use phasing, linkage, or the reads at any neighbouring locus.** Each locus is scored
  on its own reads. `chain_ids` — the id of every read folded into an observation — is what lets the
  merge build each read's haplotype across the several records one locus can span, and what a later
  step would chain loci with. **Nothing in this model reads it**, and §1.4 says what that does and
  does not cost.

### 1.3 Vocabulary

Six terms do real work below. Three are this project's and three are borrowed.

- **observation** — one distinct sequence the reads showed at a locus, with the number of reads that
  showed it. **Not one read**, and not one allele: the identity is
  `(bases, read witness, read group)`, so the same sequence seen by a read that spanned the whole
  locus and by one that saw part of it is two observations
  ([`locus_generation/mod.rs`](../../../../src/locus_generation/mod.rs)).
- **complete** and **partial** observation — a read that showed the whole locus pins what the
  sample carries there; a read that entered the locus and ran off its own end proves only that the
  locus is *at least* what it showed. The statistician's word for the second is **censored**: the
  value is known to exceed a threshold, not known. §5 is about them.
- **stutter** — the copying enzyme adding or dropping whole repeats before sequencing, so a
  read reports a tract one repeat longer or shorter than the DNA it came from. At tomato dinucleotide
  tracts a read is nearly five times as likely to have lost a repeat as to have gained one — 2,438
  reads against 501 ([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §3).
- **the anatomy of a repeat locus**, fixed here and used nowhere else in this document with any other
  words. The **motif** is the short sequence that repeats — `CA` — and its length in bases is the
  **period**. One copy of the motif inside the run is a **repeat**, and how many there are is the
  **repeat count**. The run of them is the **tract**, and the unique sequence either side of it is
  the **flank**. *(These are the repo's own words: `Motif`, `period()`, `left_flank`/`right_flank`,
  and `tract` throughout. "Repeat unit" is a third name for the motif and this document does not use
  it; nor does it say "track", which is a different word.)*
- **a whole-repeat change** and **a part-repeat change** — a read's length differs from the allele's
  by a whole number of repeats, or it does not. The first is slippage; the second is an ordinary
  small insertion or deletion, is rarer, and gets its own parameters. **These are what HipSTR calls
  *in frame* and *out of frame*, and this document does not use those words** — *frame* is borrowed
  from coding sequence, it says nothing about repeats to a reader who has not met it, and it was read
  here as meaning *inside the tract* against *in the flanks*, which is a different distinction
  entirely. The parameter table in §4.2 carries HipSTR's field names for whoever ports from it.
- **stratum** — one *(motif period, repeat count)* cell. The pre-pass fits the four slippage numbers
  per read group per stratum, because how much a tract slips depends on how many repeats it has more
  than on anything else: 9 reads in 10,000 below four repeats against 2 in 100 at six or more
  ([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4, §5).
- **read group** — one `@RG`, one lane, one chemistry. It is the grain at which noise is a
  property of the data ([`parameter_prepass.md`](parameter_prepass.md) §1.1), and §2.3 explains why
  the merge must not collapse it.

### 1.4 What the evidence actually is, and why that decides the shape

The cohort merge hands over, per sample per locus, a list of
observations, and each carries
([`locus_generation/mod.rs`](../../../../src/locus_generation/mod.rs)):

| field | what it holds |
|---|---|
| `bases` | the sequence those reads showed, projected onto the locus span |
| `read_witness` | whole locus, or which stretch of it |
| `read_group` | which lane |
| `num_obs` | how many reads showed it |
| `chain_ids` | **the id of every read folded here**, one per read or per read pair, the reference-matching ones named too — **generic path only; empty on the STR path**, which does not phase ([`locus_generation/mod.rs:358`](../../../../src/locus_generation/mod.rs)) |
| `q_sum` | the **sum over those reads of the logarithm of each read's error probability** |
| `num_fwd`, `mapq_sum`, `mapq_sum_sq`, `placed_left` | strand, mapping-quality and read-position moments, for the site filters |

**On the generic path every read is named, so a read's haplotype can still be built.** `chain_ids`
carries the id of every read folded into an observation, the ones matching the reference included, so
one cohort locus spanning several of a sample's records can be walked record by record and each
read's own stretch of sequence stitched back together. **On the STR path the list is empty**, and
costs nothing there: a tract is one record, so there is nothing to stitch. That is what the merge's open question about compound alleles turns
on — whether a sample's two nearby changes sat on the same molecule or on opposite ones
([`cohort_merge.md`](cohort_merge.md) §14, question 2).

**What the merge does not keep is each read's quality.** Base and mapping quality arrive summed over
the reads folded together, and the list of names is carried beside them rather than being part of
what separates one observation from another — so nothing says which named read carried which
quality.

**So the constraint on this model is about quality, not about reads.** It may use `num_obs` and
`q_sum` freely. It may not use a **non-linear** function of a per-read quality, because `q_sum`
recovers only the **geometric mean** of the reads' error probabilities — `exp(q_sum / num_obs)` — and
the geometric mean is not the arithmetic mean. On an observation half at Phred 30 and half at Phred
20, the geometric mean is 3.2 in a thousand and the arithmetic mean is 5.5 in a thousand: a factor of
1.7.

**Which mean a term wants depends on the term, and the difference is not always a defect.**
Production's contamination path substitutes the geometric mean for every read's own error
(`d9e7b076:src/var_calling/posterior_engine.rs:1531`), and **that is the
right substitution for the term that dominates**, which is worth stating so that nobody "fixes" it. A
read the genotype cannot explain contributes `log ε` plus a constant, so adding the logs and taking
the geometric mean are the same arithmetic — identical to the last bit with contamination switched
off, and 0.14 nats apart under this configuration: 20 reads none of which the genotype explains, a 3%
contamination fraction, and the contaminant carrying that allele at 1 in 1,000. **The gap grows with
how often the contaminant carries it** — 1.13 nats at 1 in 100, 1.89 at 1 in 2. The term that wants the **arithmetic** mean is the one for reads the genotype *does* explain,
`log(1 − ε)`, and it is worth 0.05 nats over those same 20 reads — a fifth of a Phred. **ng does not
carry the substitution because §3.3 drops the term it would have appeared in, not because it is
wrong.** *(Since 2026-10-31 §3.3 carries `1 − ε`, from the geometric mean; §3.3's amendment and §2.3
give what that costs.)*

§2.3 turns this into a contract and §3.3 shows the SNP/indel formula that satisfies it exactly — it
is not a coincidence that freebayes' expression has the shape it has.

---

## 2. One formula, two emissions

### 2.1 The shared formula

**A read arrives one of three ways: it copied one of the individual's own allele copies faithfully
enough, it copied one of them and something went wrong, or it did not come from this individual's
copies of this locus at all.** The third possibility is what stops one strange read from ruling out
a genotype, and every caller has some version of it. Writing that down for a genotype `g` whose copy
counts are `k_a` over a ploidy `P`:

```text
log Lg(g)  =  Σ_o  n_o · log[ (1 − λ) · Σ_a (k_a / P) · Lr(o | a)  +  λ · U(o) ]
```

- `o` ranges over the sample's observations at this locus; `n_o` is how many reads showed `o`.
- `k_a / P` is the chance a read was copied from a copy of allele `a` — the reads are assumed to be
  drawn from the individual's copies in proportion to how many there are.
- `Lr(o | a)` is the **emission**: the probability that one copy of allele `a` produces observation
  `o`. This is the only part that differs between the two paths.
- `λ` is the chance a read did **not** come from this individual's copies of this locus, and `U(o)`
  is what such a read shows.

**The third term is literally two likelihoods added, weighted by how often each happens** — one for
the read having come from this sample, one for it having come from somewhere else — which is
production's shape and freebayes' shape both. Written out at a contamination fraction `c`, it is
`(1 − c) × P(read | this sample's genotype) + c × P(read | the contaminating population)`
(`d9e7b076:src/var_calling/posterior_engine.rs:1555`). §2.2 says what
plays the part of `λ` and `U` on each path.

**Two quite different things put a read in that third term, and only one of them cancels.** The
distinction is worth pinning down before either path is read, because the same algebra behaves
differently in the two cases:

- **A read no candidate allele could have produced at all** — junk, a read from a paralogous tract,
  a chimera. Its emission is zero under *every* allele, so the bracket collapses to `λ·U(o)` for
  every genotype alike, the term is the same number in every row, and it **drops out** when the
  caller normalises. That is what stops one strange read from ruling a genotype out and turning the
  sample's whole row into nothing.
- **A read the candidates *can* produce, arriving from a contaminating individual.** Here the
  bracket still contains the genotype through `P(read | this sample's genotype)`, so the term
  **does not cancel** — and it must not. What it does is soften the read's pull: a handful of reads
  carrying an allele this sample does not have is no longer forced to be either an error or
  evidence of heterozygosity, because there is a third explanation with a measured weight.

> **AMENDED 2026-12-11 (owner-approved, branch `read-weight`): on the SNP/indel path the third
> term also carries reads placed here from another copy of the sequence, each with its own
> weight.** Every read arrives with `m_r`, the chance it was placed here from elsewhere
> (`src/read/misplacement.rs`: the aligner's mapping error plus a prior of 1 in 10,000 for a copy
> the reference lacks, updated by the read's differences that its sample's own columns do not
> explain). The row is
>
> ```text
> log Lg(g)  =  Σ_reads  log[ (1 − m_r) · this_sample(r | g)  +  m_r · u(r) ]
> ```
>
> where `this_sample(r | g)` is the bracket above (the read's own copies and contamination) with
> the read's error back to its base error and its mapping error, and `u(r)` is what a read from
> elsewhere shows. **A read with `m_r = 1` costs every genotype the same, which is what discarding
> it would do; at `m_r = 0` it counts in full.** Until this amendment `m_r` was folded into the
> read's error as `max(base error, mapping error, m_r)`, and a misread still favours a
> heterozygote: at a homozygous-alternative site a reference read at `m = ½` cost `ln(1/6)` under
> `1/1` and `ln(1/3)` under `0/1`, so a read the model was sure came from elsewhere still argued for
> the heterozygote by 0.69 natural-log units
> ([`het_balance_2026-12-11.md`](../../reports/implementations/het_balance_2026-12-11.md) §2.3).
>
> **`u(r)` is 1 for every allele**, the value the mapping-quality contrast already uses
> (`src/calling/likelihood/mapping_contrast.rs`), and the same at one sample and at a thousand.
> Two other values were considered and are not the default:
>
> - *The reference copy's view* — the other copy shows the reference with `1 − X` and a given
>   other base with `X/3`, `X` the copy's divergence (3 in 100). It makes a misplaced read showing
>   the reference nearly neutral and leaves a misplaced read showing a variant almost as strong as
>   a placed one: at `m = 0.9` such a read still favours the heterozygote over `0/0` by 1.9 units,
>   more than the misread treatment it replaces (0.69). That is the read that makes a false
>   heterozygote in a segmental duplication, which the misplacement term was built for. Measured
>   (the implementation report, §5) and removed on 2027-01-02; its code is in 50d5d9f3, with the
>   switches that turned the read weight and the mapping-quality contrast off.
> - *Other samples' frequency* — the contamination term's `q(o)`. It has the same defect at a
>   variant only this sample shows, which is where a paralog's difference is, and needs the
>   frequency loop at every locus. Not built.
>
> The row combines the read's weight with the mapping-quality contrast's per-observation `m_A` as
> two independent chances of having come from elsewhere:
> `(1 − m_A)·[(1 − m_r)·this_sample + m_r·u] + m_A`. **Everything here is the SNP/indel path's**;
> the STR path's third term (§4.5) is unchanged, and its observations carry no read weight.

> **AMENDED 2026-12-13 (owner-approved, branch `read-stray`; [`read_stray.md`](read_stray.md)):
> MAPQ enters the row once, as a measured chance of misplacement, and a foreign share without
> batches sits beside contamination.** The row becomes
>
> ```text
> log Lg(g)  =  Σ_reads  log[ (1 − m_r) · ((1 − f) · own(r | g) + f · v(r))  +  m_r · u ]
>
> m_r  =  1 − (1 − a_r) · (1 − d_r)
> a_r  =  t_k, the read group's misplacement table at the read's class k, where fitted;
>         10^(−MAPQ/10) at the class's mean MAPQ where the table is absent
> d_r  =  π_d updated by the read's other differences and by its reference bases at its
>         sample's homozygous variants (src/read/misplacement.rs)
> f, v =  c, q(o) where batches are declared and contamination fitted (§3.6);
>         s, u where no batches are declared and the floor gives s (read_stray.md §5)
> ```
>
> - **The read's own error is its base error alone.** MAPQ leaves it: it is in `a_r`. Before, it
>   was counted twice, in the error and in `m_r`.
> - **`a_r` is not discounted by the read's matches**, because the table measured what reads of
>   that class actually do, matches included. Only `d_r` is updated by the read's differences.
> - **The mapping-quality contrast's `m_A` is zero where the read group's table is fitted.** Its
>   prior is the stated MAPQ, which `a_r` replaces. Where the table is absent it runs as before.
> - **`PVC_READ_STRAY=off`** restores the row of the 2026-12-11 amendment above, to the bit.

### 2.2 What each path plugs in

| | SNP/indel path | STR path |
|---|---|---|
| what an observation is | the projected allele sequence over the locus span | the tract sequence the read showed |
| `Lr(o \| a)` | the read is right with probability `1 − ε`, and wrong with probability `ε`, shared out over what a wrong read could show (§3.5) | how likely a slip of this size is, times how well the letters match once the candidate is stretched to the read's length (§4.2, §4.3) |
| `ε` from | the read's own quality, rescaled to the read group's fitted rate (§3.2) | the fitted substitution rate for this read group and stratum ([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §1.1) |
| `λ` from | this read group's contamination fraction, or zero (§3.6) | a fixed outlier weight (§4.5) |
| `U(o)` | the contaminating population's frequency for this allele's class | uniform over what could have been seen (§4.5) |
| what the third term carries | contamination | reads no allele explains, **and** contamination — three components, §4.5.1 |

**The SNP/indel path uses the third term for contamination; the STR path uses it for reads no allele
explains, and for contamination when that is switched on.** The SNP/indel path needs no term for
unexplained reads: one is charged as an error, which is a large negative number rather than a zero,
so no genotype's likelihood collapses and nothing has to be floored. Contamination at a repeat tract
is modelled by no existing caller — not production, HipSTR or GangSTR — and §4.5.1 specifies it,
builds it, and turns it **on by default**, for the reason §3.6 gives.

### 2.3 The aggregation contract

**The formula in §2.1 has a logarithm outside a sum, and that is where an implementation quietly goes
wrong.** `log` of a mixture is not a sum of `log`s, so an observation's `n_o` reads may be pooled into
one term **only if every one of them would have got the same number**. The reads in one observation
already share their bases, their witness and their read group, so the only thing that can differ
between them is their quality — which is why this contract is about quality and about nothing else
(§1.4). Two rules follow, and both are requirements on other components, not on this one:

1. **The merge must keep `read_group` as part of an observation's identity.** Two reads showing the
   same sequence from two lanes have different error rates and must not be pooled. The evidence type
   already keys on it; [`cohort_merge.md`](cohort_merge.md) §4.2 describes a sample's moments being
   summed "where two of its own observations projected onto the same allele", and this document
   requires that the summing stop at the read-group boundary. On a single-library sample — which is
   most of them — this costs nothing. **Built 2026-08-23**
   ([`calling_prerequisites.md`](../impl_plan/calling_prerequisites.md) B1): the merge's rows are
   one per `(allele, read group)`, ascending. The sentence §4.2 of the merge's own spec still
   carries is the one that was corrected here, and it is corrected there too.
2. **Anything else that varies read by read must enter as a term that is exactly additive in
   `q_sum`, or not at all.** §3.3's formula is built to satisfy this and §12's ninth test pins it:
   compute the likelihood from a list of made-up reads and from the aggregate of those same reads,
   and require the two to agree.

   > **AMENDED 2026-10-31 (owner): this rule now holds for reads of one quality, not for reads of
   > mixed quality.** §3.3's amendment puts `1 − ε` and a cap at a half inside the logarithm, and
   > neither is additive in `q_sum`. Reads of one quality still pool exactly, to a relative
   > `4.3 × 10⁻¹⁴`, because the fold's geometric mean is then each read's own error. Reads of mixed
   > quality do not: alternating Phred 93 and Phred 1, the fold sits up to 0.69 nats a read from the
   > reads scored singly. The trade was made because without it a read minted near an error of one
   > argued against the allele it showed; §3.3's amendment gives the measurements on both sides.
   > The paragraphs below describe the rule as it stood until then.

   > **They agree to a relative 2 × 10⁻¹⁴, not bit for bit — corrected 2026-08-24, measured while
   > building the row** ([`calling_read_likelihoods.md`](../impl_plan/calling_read_likelihoods.md)
   > B2). This paragraph used to say *"This one **is** bitwise: §3.3's formula sums the same terms in
   > the same order either way"*, and the second half is what is wrong: the two forms are **not** the
   > same sequence of additions. A read at a time accumulates `q_r + log scale − log m`, where the
   > fold accumulates `Σ q_r + n·log scale − n·log m` once, and floating-point addition is not
   > associative.
   >
   > **The disagreement grows with depth, so a unit-in-the-last-place count is the wrong bound.** A
   > first version of this correction quoted 2 ulps from a sweep that stopped at seven reads. Widened
   > to the depths this caller commits to, the count goes past a hundred at 300 reads a position —
   > it is repeated summation, so it grows with how much is summed. What does not grow is the
   > *relative* size, and that is what the specification and the test now bound: **2 × 10⁻¹⁴ over
   > 1,080 combinations**, read counts from 2 to 300, five quality profiles including all-equal at
   > Phred 93, three read-group scales and two ploidies. *(Widened at C1, 2026-08-24, from 864
   > combinations over four profiles: the fifth is every read at Phred 1, which is the only one
   > whose **fold** is charged an error above a half — every other profile's geometric mean sits far
   > below it however poor its single reads are. Without it no fixture could tell a capped charge
   > from an uncapped one, and the ceiling §3.6 forbids could be reintroduced with the suite green.
   > The worst measured disagreement over the widened sweep is 1.0 × 10⁻¹⁴, so the bound is
   > unchanged.)*
   >
   > **The requirement itself is untouched, and the two claims are worth keeping apart.** What this
   > contract asks is that pooling not change the answer *because of the model* — that no term be a
   > non-linear function of a per-read quality, since `q_sum` recovers only the geometric mean
   > (§1.4). §3.3's formula satisfies that exactly, and that is the thing worth testing. What is not
   > exact is the summation order, and nothing in genotyping can see it: 2 × 10⁻¹⁴ relative is
   > 10⁻¹⁰ Phred at the depths where it is largest.
   >
   > **A shape does exist that would make the single-observation case exact, and it is refused for a
   > stated reason.** Accumulating the read *counts* — integers, so their sums are exact — per
   > `(read group, spread class)` and per copy count, then multiplying each logarithm in once at the
   > end, is bitwise exact wherever each `(allele, read group)` has one observation; a reviewer
   > implemented it and measured zero disagreement over four million comparisons. **It buys nothing
   > beyond that corner**: with two or more observations the per-read form sums flat where the fold
   > sums a tree, and the row cannot recover a grouping the fold has already consumed — the merge's
   > own `q_sum` is itself a tree sum. And it costs `genotypes × read groups × 2` accumulators held
   > across the observation walk, which is scratch §8's no-allocation contract does not provide. **So
   > the exactness is not available in general, and buying it in the corner is not worth the
   > contract.**
   >
   > **A single fixture will often agree to the last bit**, which is why this was stated too strongly
   > in the first place: the row's first aggregation test does, and it took a sweep to show that was
   > luck rather than arithmetic.

**What this contract costs, stated plainly.** A read's mapping quality cannot enter as its own
`λ` — the natural and correct treatment, since a mismapped read is exactly a read that came from
somewhere else — because `log[(1 − λ_r)x + λ_r U]` is not additive in `λ_r` and the merge holds only
the sum and sum-of-squares of mapping quality. So mapping error is folded into the read's error
probability instead, at the moment the observation is minted, which is what production does
(`d9e7b076:src/pileup/walker/open_record.rs:793`). §10 records the per-read
mixture as deferred and says what it would cost to enable.

> **AMENDED 2026-12-11: the per-read misplacement weight of §2.1 is pooled by a third rule, and the
> psp carries what it needs (format 1.5).** `log[(1 − m_r)x + m_r u]` is not additive in `m_r`
> either, so an observation carries, beside `q_sum`, its reads split into three groups — likely
> misplaced (`m > ½`), doubtful (`1/1000 ≤ m ≤ ½`) and placed (the rest) — with the number of
> reads in the first two and `Σ ln(1 − m)` over each of the three, kept in steps of 2⁻³² of a
> natural log (`MisplacementSums` and `SummedLnPlaced`, `src/types.rs`; the record field
> `observation-misplacement`). **3. Within each group the reads are scored at the group's
> geometric mean of `1 − m`.** The fine step is needed because a placed read's `ln(1 − m)` is
> about one millionth, which a step of 1/4096 rounds to nothing; the doubtful group is needed
> because one read at `m = 1/100` among twenty placed ones otherwise raises all twenty. That is exact where
> the reads of a group share one `m`, which is the common case at both ends: nearly every read
> that agrees with its columns has `m` near one in a million, and the reads from one other copy
> carry about the same differences. Where a group's reads differ, pooling moves the row by the
> amount the implementation report measures (§4: the pooled row against the row scored read by
> read). The split at one half is what keeps a pool of twenty placed reads and two misplaced ones
> from being scored as twenty-two reads each a tenth misplaced. The merge sums the groups when it
> adds whole sequences; a read composed across records is counted once, in the group its own
> `ln(1 − m)` puts it in (amendment of 2027-01-02, below). Mapping quality itself still enters as before, through the read's
> error: `m` includes the aligner's mapping error as its prior, so it is counted twice, as a
> misread and as a chance of being elsewhere, as it was before this amendment.
>
> **The read's error is also floored at `min(m, 1/1000)`** (`error_floor_from_misplacement`,
> `src/read/misplacement.rs`). Pooling by the geometric mean of the error lets one read whose
> qualities claim an error of one in ten million lower the error charged to every read in its
> observation; the floor keeps the error the misplacement term charged before this amendment for
> every read up to one in a thousand. Above that the weight alone carries the chance, because
> charging a likely-misplaced read as a misread as well would bring back the pull toward the
> heterozygote that the weight removes.

> **AMENDED 2027-01-02: a read followed across several records keeps its own chance (psp format
> 1.9).** Where a sample has several records inside one site, the merge composes an allele for each
> read from what the read showed at each record, and each read must then bring one `m_r`. The
> observations pool their reads, so until this amendment the read took the mean `ln(1 − m)` of the
> reads sharing its bases, at the record where that mean was lowest. One read from elsewhere among
> seven then gave all seven a chance above one half, and the sample's genotype likelihoods came out
> nearly equal
> ([`flat_likelihoods_with_good_reads_2027-01-02.md`](../../reports/reviews/flat_likelihoods_with_good_reads_2027-01-02.md)).
>
> Each observation now lists the reads that stand out (`SequenceObservation::singled_out`,
> `src/locus_generation/singled_out.rs`): those with `m` above one in a thousand, each with its own
> `ln(1 − m)`. A composed read takes its own value where it is listed, and the mean of the placed
> group where it is not; the reads of that group all have `m` below one in a thousand, so the mean
> moves none of them by more than that. **Two overlapping mates are one read** here as elsewhere,
> seen at some records through one mate and at some through the other, and the fragment takes the
> worse of its two mates' values, as it takes the worse quality. A site that is one record in the
> sample uses the sums of its observations as before.

> **AMENDED 2026-12-13 ([`read_stray.md`](read_stray.md) §3.4; psp format 1.6): the groups are
> kept per read class.** A read class is a MAPQ class (20–29, 30–39, 40–49, 50–59, 60 up to one
> below the read group's top MAPQ, and the top MAPQ) with the mate's placement (in place,
> elsewhere, unpaired). Each observation keeps, for each class its reads fall in, their number,
> the sum of their MAPQ, and the three groups above for `d_r`. `a_r` is formed at calling, because
> the table is fitted after the psp is written; the row multiplies each group's `1 − d` by the
> class's `1 − a`. MAPQ no longer enters the read's error, so the double count the paragraph above
> names is gone, and the floor of the next paragraph is taken from `d_r` alone. A pooled group is
> exact where its reads share one `d` and one MAPQ; a class spans ten MAPQ values, and where the
> table is absent its stated value is taken at the class's mean.

### 2.4 Why this is one document and not two

The two emissions have no mathematics in common. The formula around them does, and so do five decisions that would
drift if they were written twice: how observations are aggregated (§2.3), the copy-weighted mixture
that makes the model ploidy-generic, the treatment of reads that saw only part of the locus (§5), the
no-allocation contract (§8), and determinism. Production writes a copy-weighted mixture wrapped in one logarithm per observation twice over —
`d9e7b076:src/var_calling/posterior_engine.rs:1475` and
`d9e7b076:src/ssr/cohort/likelihood.rs:75` — without either half
knowing about the other. **They are not the same expression**, and §2.2 says how they differ: only
the STR one carries a term for reads no allele explains, only the SNP/indel one carries
contamination. §3 and §4 are each self-contained enough that a
coder implementing one need not read the other.

---

## 3. The SNP/indel emission

### 3.1 What a read's error probability is, and what every other caller does with it

**Two different numbers both answer to the name "error rate", and the owner's question is the right
one: they are not the same quantity.**

- **A base quality** is the sequencing instrument's own claim about one base of one read. It is per
  read, it is the only thing that distinguishes one read from another, and it describes the
  sequencing chemistry and nothing else.
- **The pre-pass's fitted rate `ε`** is the rate at which an admitted read shows an allele the
  individual does not carry, *whatever put it there*
  ([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2): the sequencer misreading a
  base, but also a polymerase misincorporating during amplification, two fragments joining into a
  chimera, a base damaged before sequencing, DNA from another individual, a read from a paralogous
  locus mismapped here. It is per read group, it is measured from the data rather than claimed, and
  it cannot tell one read from another.

**The first is precise and incomplete; the second is complete and undifferentiated.** So the question
is not which to believe. It is how to use both.

**What the four reference callers do.** All four vendored callers use the read's own base quality in
the likelihood, and all four refuse to take it as reported. What differs is the device.

| | uses per-read base quality | how it refuses to trust it as reported |
|---|---|---|
| **freebayes** | yes — per observation | combines it with mapping quality into one number, `1 − (1 − ε_base)(1 − ε_map)` ([`DataLikelihood.cpp:77`](../../../../freebayes/src/DataLikelihood.cpp)); then multiplies the whole error term by a **read-dependence factor**, default 0.9, so the error evidence from many reads is discounted about a tenth ([`Parameters.cpp:475`](../../../../freebayes/src/Parameters.cpp)) |
| **GATK** | yes — every cell of the pair-HMM is `1 − ε(Q)` on a match and `ε(Q)/3` on a mismatch ([`LoglessPairHMM.java:89`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/pairhmm/LoglessPairHMM.java)) | **refits the quality from data** (below); squashes qualities below Phred 18 to the minimum ([`PairHMM.java:31`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/pairhmm/PairHMM.java)); and caps how much any one read may discriminate between two alleles at Phred 45, on the grounds that the read might have come from elsewhere in the genome ([`LikelihoodEngineArgumentCollection.java:109`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/LikelihoodEngineArgumentCollection.java), applied at [`AlleleLikelihoods.java:441`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/genotyper/AlleleLikelihoods.java)) |
| **bcftools / samtools** | yes | recomputes each base's quality from a local realignment (BAQ — on by default in its *partial* form,
over problematic regions only; `--full-BAQ` applies it everywhere), **caps it at Phred 60** and at Phred 30 to 50 under the per-platform profiles, lowers a base toward its neighbours' quality, and downweights the *n*-th read supporting the same base and strand geometrically — the MAQ dependency coefficient ([`mpileup.c:1382`](../../../../bcftools/mpileup.c), [`errmod.c:77`](../../../../htslib/errmod.c)) |
| **HipSTR** | yes, in its read-to-haplotype alignment, capped at Phred 41 ([`base_quality.h`](../../../../HipSTR/src/base_quality.h)) | — |
| **GangSTR** | **no** — its enclosing-read likelihood is a geometric stutter term with no quality in it at all ([`enclosing_class.cpp:63`](../../../../GangSTR/src/enclosing_class.cpp)) | — |
| **ours, today** | yes — per read, the worse of the lowest base quality across the locus window and the mapping quality (`d9e7b076:src/pileup/walker/open_record.rs:793`) | nothing; the reported quality is used as reported |

**GATK's device is the interesting one, because it is the fitted-rate idea done properly.** Base
quality recalibration counts, over the whole genome, how often a base actually mismatched, split by
**read group × reported quality × sequence context × position in the read**
([`StandardCovariateList.java`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/recalibration/covariates/StandardCovariateList.java)),
and writes the empirical rate back onto each base. So GATK ends up with a per-read number whose
*scale* is measured and whose *shape* is the instrument's. **What it costs is a catalogue of known
variants**: without one, every real heterozygous site counts as a mismatch and the recalibration
learns that the sequencer is far worse than it is. GATK makes that catalogue a required argument,
not an optional one
([`BaseRecalibrator.java:108`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/tools/walkers/bqsr/BaseRecalibrator.java)).
**A tomato panel does not have one**, and neither does any of the species this caller is meant to
serve, which is why ng cannot simply adopt it.

### 3.2 The decision: keep the read's own number, set its scale from the fit

> **Amended 2026-12-09 (owner): a per-quality recalibration replaces the fitted scale.** Each read
> group gets a table, measured on its own reads before the psp is written, that gives each stated
> base quality its measured error; the walk charges a base the table's error, and **the scale below
> is 1 for every read group that has a table**, identity tables included
> ([`base_quality_recalibration.md`](base_quality_recalibration.md)). The fitted rate the scale
> divided by turned out to measure mostly reads that are not misreads: reads below mapping quality
> 20 and reads with many other differences from the reference (that document, §2.3). Every psp of
> format 1.4 carries a table and older psps are refused, so **the fitted scale and its default of
> 2.0 no longer apply anywhere**; the rest of this section records them as built, as history.
> Errors that only an indel could have made are unaffected either way.

**ng charges each read the error probability the read carries, rescaled by one number per read group
so that the average over that read group's admitted reads equals the rate the pre-pass measured.**

```text
ε_read(after)  =  ε_read(as minted) × scale(read group)

                       fitted error rate for this read group
scale  =  ────────────────────────────────────────────────────────────────
          geometric mean, over that group's admitted reads, of ε as minted
```

**Except an error that only an indel could have made**, which §3.5's 2026-10-21 amendment charges
at the minted error, unscaled: the fitted rate is learned from substitutions and says nothing about
indels.

> **Written per read, applied per observation — the caller never holds a per-read `ε` at all.**
> The merge keeps, for each allele in each read group at each locus, how many reads support it and
> the **sum of their log error probabilities**; the reads themselves are gone from there on (§1.4).
> From those two numbers exactly one average is recoverable — `exp(q_sum / num_obs)`, the geometric
> mean — and that is what §3.3 charges. So the line above states an intent, not a mechanism: in the
> code the scale is **one addition of `log scale` per observation**, and nothing is multiplied read
> by read.
>
> **The two are the same arithmetic**, which is why the line above is still true of the result:
> `exp(Σ ln(s·ε) / n) = s · exp(Σ ln ε / n)`. Scaling every read and scaling their geometric mean
> are one operation, so the aggregation costs nothing.
>
> **And this is the sharper form of the correction recorded below (owner, 2026-08-24).** An earlier
> version of this section asked for the **arithmetic** mean of the per-read `ε`. That was not a
> worse choice than the geometric mean — **it was not a choice at all**, because nowhere in the
> model does a per-read `ε` survive to be averaged that way. Reading the sentence above as a
> per-read mechanism is what made it look reachable.

**Why this and not either half alone.** The base qualities carry the only information that
distinguishes one read from another, and at three reads a position that distinction is the whole
call: a locus with one alternative read at Phred 40 and one at Phred 13 are not the same evidence,
and a single fitted rate says they are. The fitted rate carries the only information about the
error sources the instrument cannot see — mismapping, chimeras, index hopping, damage — and it is
the number that was actually measured on this data rather than asserted by the machine. The scale
keeps the shape from the first and the size from the second.

**This is GATK's benefit without GATK's requirement, and the reason it is available to us is the
pre-pass's central decision.** GATK needs a variant catalogue because it identifies mismatches by
masking known sites; the pre-pass instead sums over the unknown genotype rather than choosing one
([`parameter_prepass.md`](parameter_prepass.md) §3), so it measures the same rate with no catalogue
at all. The recalibration is coarser than GATK's — one scale per read group against GATK's four-way
covariate table — and that is the honest trade: the covariates GATK conditions on need per-base
counts this pre-pass does not keep, and [`parameter_prepass_generic.md`](parameter_prepass_generic.md)
§2 works through why a quality axis in its histograms is not affordable.

**It cannot double-count, and the reason is that the scale is a ratio.** Production's minted per-read
number already contains mapping error, because it takes the worse of base and mapping quality. If
mapping error is already in the per-read numbers, their mean is already nearer the fitted rate, so
the scale comes out nearer one and adds nothing further. Whatever the per-read number already
captures, the scale supplies only the remainder.

**What it asks of the pre-pass — two numbers per read group.** A running sum of the per-read
**log** error probability, and the count of reads it was summed over. Two scalars per read group,
no new traversal, and **already carried**: an observation's `q_sum` is that sum over its own reads
and `num_obs` is that count, so the accumulator adds up numbers the walk has already produced
rather than minting anything.

> **The average is the geometric mean, and an earlier version of this section asked for the
> arithmetic one (corrected 2026-08-24, owner).** It said "a running sum of the per-read error
> probability", which is a sum of `ε` and not of `ln ε`, and nothing carries that — the walk sums
> the logarithms and throws the individual reads away, and `Σ ε` cannot be recovered from `Σ ln ε`.
> Supplying it would have meant a second accumulation at fold time and a new field on every
> observation.
>
> **Taking the geometric mean instead is not a concession, it is the self-consistent choice**, and
> the reason is what the scale is applied *to*. The model charges an observation
> `exp(q_sum / num_obs)` — a geometric mean — and production does the same, clamped
> (`d9e7b076:src/var_calling/posterior_engine.rs:1536`; production has no
> recalibration at all, so there is nothing there to copy but the quantity). A scale built from an
> arithmetic mean and applied to a geometric one would not make the calibrated property hold in the
> model's own terms, so paying for the arithmetic sum would buy an inexactness rather than remove
> one.
>
> **The two are not the same number, and they are twenty-five to forty-four times apart on real
> reads** (measured 2026-08-24, `0f9281c5~1:examples/ng_minted_error_means.rs`; report
> [`ng_prereq_closeout_two_averages_2026-08-24.md`](../../reports/implementations/ng_prereq_closeout_two_averages_2026-08-24.md)).
>
> | | tomato, 63 accessions, 2.5× to 28.6× | HG002, 100 benchmark regions, 300× |
> |---|---|---|
> | read-positions | 5,485,730,235 | 172,616,054 |
> | geometric mean of `ε` | 5.982 × 10⁻⁴ (Phred 32.2) | 2.905 × 10⁻⁴ (Phred 35.4) |
> | arithmetic mean of `ε` | 1.505 × 10⁻² (Phred 18.2) | 1.282 × 10⁻² (Phred 18.9) |
> | ratio | **25.2** | **44.1** |
>
> Per read group on tomato the ratio runs 22.7 to 37.0, median 24.4 over 63 accessions — **no read
> group anywhere near one**. Building the scale from the arithmetic mean would therefore have
> divided every charged error by 25 to 44: **14 to 16 Phred**, every read treated as that much
> cleaner than the pre-pass measured it to be.
>
> **And the arithmetic mean is not measuring the chemistry.** A read's minted error is the *worse*
> of its base and mapping qualities, and the mate-overlap rule silences the losing mate of an
> overlapping pair by giving it base quality Phred 0 — an error probability of exactly one, on a
> read that still counts. `ln 1 = 0`, so such a read adds nothing to the log sum and a whole unit to
> the probability sum. Measured: **9 read-positions in 1,000 on HG002 carry `ε = 1`, and they are
> 73% of Σ ε**; on tomato, 7 in 1,000 and 47%. So the arithmetic mean is mostly a measurement of how
> often mates overlap. That is a second, independent reason for the geometric mean, and it does not
> depend on the self-consistency argument above.

> **Amended 2027-01-02: nothing accumulates these sums any more.** Base-quality recalibration
> charges each read its corrected error as it is walked, every read group's scale is 1
> ([`base_quality_recalibration.md`](base_quality_recalibration.md) §3.4), and the totals the census
> kept for the scale's denominator were removed with census version 7. The two requirements and the
> measurements below describe the scale as it was.

Two requirements on them, and the second is easy to get wrong:

- **The per-read quantity summed must be computed by the same function the locus generator mints
  with**, or the scale calibrates against a different definition of "how wrong is this read" than the
  one it is applied to. §12's tenth test calls that function from both sides on the same read.
- **The sum must run over exactly the reads the surviving error-rate estimate was fitted from.** The
  error rate is one of the three quantities the pre-pass fits **twice** — once after each sample's
  walk from the read-group histogram, and once at the gather from the census sites — with which
  estimate is kept still open ([`parameter_prepass.md`](parameter_prepass.md) §1.3, §4.1). *An
  earlier version of this section named only the histogram, which was wrong.* **So the accumulator is
  per route and both routes need one**, exactly as both routes are built today: the histogram route
  sums over the sites its histogram counts, the census route
  ([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.1) over the census sites its
  fit reads. Whichever route §4.1's comparison keeps, its accumulator goes with it and the other is
  deleted with the other fit. **A scale whose numerator and denominator come from different site sets
  is not a calibration**, because the two sets do not have the same quality profile — the census
  sites are chosen and the histogram's are not.

  **The per-position depth cap does divide them, and by 3 parts in 100 on the deepest real sample
  we have.** The histogram route thins every position to at most
  [`MAX_BINNED_DEPTH`](../../../../src/parameter_estimation/depth_bins.rs) = 124 reads
  before fitting; the accumulator thins nothing. *An earlier version of this paragraph said the two
  were undivided, and gave the per-site argument as the reason. The per-site argument is right and
  it is not the whole of it.*

  **Per site, the cap is harmless**: the draw is hypergeometric on counts and never looks at a
  read's quality, so the mean log error over the kept reads has the same expectation as over all of
  them. **Across sites, it re-weights.** A 500-read position casts 500 votes in the denominator and
  124 in the population the numerator was fitted from, so the two averages weight deep positions
  differently — and deep positions are not a random sample of the genome, they are where reads pile
  up from elsewhere and where mapping quality collapses.

  **The size, measured rather than argued** (`0f9281c5~1:examples/ng_minted_error_means.rs`, 2026-08-24). On
  HG002's 100 benchmark regions at 300×, where the cap fires at essentially every position — the fit
  sees 70,288,390 of 172,616,054 read-positions, 41 in 100 — the denominator's geometric mean is
  2.9055 × 10⁻⁴ against 2.9862 × 10⁻⁴ with each position thinned to the cap first. **The
  re-weighting moves it by 2.7%, which is 0.12 Phred.** On the 63-accession tomato cohort at 10× to
  28.6× it moves it by nothing at all: on the deepest accession 228,468,065 of 228,492,796
  read-positions are under the cap, and the mean moves by a factor of 1.0000.

  **So the divergence is real, bounded at the top of the depth range, and unmeasured beyond 300×.**

  **Decided (owner, 2026-08-24): the average stays over every read, and the accumulator does not
  thin.** The two options were to thin the average at the same cap, which makes the two counts
  identical and costs a multiply per site, or to leave it and carry 3 parts in 100 at 300×.

  **The reason is what the scale is applied to.** At calling time the caller charges *every* read,
  not a thinned subsample, so the average the scale is calibrated against should be over every read.
  Thinning would make this section's requirement literally true at the price of making the
  calibrated property — the average charged error equals the measured rate — wrong by the same
  2.7%. Both options are 2.7% wrong about something; this one is wrong about the population the
  numerator was fitted over, which is a question about **the fit's weighting across sites** and
  belongs to the fit rather than to a second place that cancels it.

  **What it costs to revisit**: one multiply per site and a re-run. Below about 124 reads a position
  the two answers are identical, so on tomato-like data the choice is free, and nothing observable
  moves until the read likelihood consumes the scale
  ([`calling_read_likelihoods.md`](../impl_plan/calling_read_likelihoods.md) A2).

  **The census route cannot supply either number as it stands**, and that is a fact about its
  records rather than about this requirement: its per-position unit is a depth code and a sparse
  list of non-reference allele counts
  ([`parameter_prepass_joint_records.md`](parameter_prepass_joint_records.md)), with no quality in
  it at all. So its accumulator waits on §4.1's comparison — if that route wins, the records gain a
  quality field; if the histogram route wins, nothing is owed.

**This does not reopen the pre-pass's decision about base qualities, and it is worth saying why.**
[`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2 decides that base qualities are
not modelled *inside the fit*, and its argument is exact: letting `ε` vary by base quality destroys
the `(depth, alternative count)` sufficient statistic the whole estimator rests on. Nothing here
varies `ε` inside the fit. The scale is one scalar computed after the fit, from an accumulator that
sits beside the fitted object rather than inside it, and it is used only downstream. Both statements
are true at once.

*(One sentence elsewhere needs its scope narrowed rather than its meaning changed.
[`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.4.1 rules out the third of
`verifyBamID2`'s sources of upward bias in the contamination estimate on the grounds that "ng fits
one error rate and does not read base qualities at all". That stays true of **the fit**, which is
what biases the estimate, and stops being true of **the caller**. The edit is not made here.)*

**At the ends of the range.** The fitted rate is pooled over hundreds of millions of base
observations, so it is equally well determined at 3 reads a position and at 300, and it exists at
one sample as readily as at a thousand — it is a property of a read group, and one sample has read
groups. **Where the pre-pass emits no rate** — too little data — the scale is the stated default,
2.0 since 2026-10-22 (owner's decision; [`parameters_file.md`](parameters_file.md) §8 gives the
measurement), so every read's reported error is doubled. **That must be visible in the run's output**, because a run calibrated against
a measurement and a run trusting the instrument are otherwise indistinguishable.

**A sample whose noise is off the end of the ladder is not that case, and this paragraph used to
say it was** *(corrected 2026-08-24, owner, while the read likelihood's A2 was building the scale
against this section)*. Two of five real alignments ask for a noisier class than the pre-pass's
model covers and are refused it — tomato SRR7279482 and SRR7279483, at 0.42% and 0.49% of sites —
and what they get is **the one-rate answer**, not no answer
([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2.1: *"such a sample gets the
one-rate answer it would have had before this milestone, and the caller can see that it did"*).
What is `None` for them is `site_noise`, and `site_noise_off_the_ladder` says which kind of `None`
it is. So their calibration is built from a measurement and its provenance is a fitted one; **what
is open about them is what that measurement is worth, which is Q1 (§11) and not this paragraph.**

### 3.3 The formula

**AMENDED 2026-10-31 (owner): a read is scored as the average over the genotype's copies, and the
error it is charged is capped at a half.** The formula below this amendment is the one it replaces,
kept because the rest of this document argues from it.

**What went wrong.** The formula below gives a read the genotype explains `k/P`, with no `(1 − ε)`,
and a read it cannot explain `ε/m`, uncapped. That is sound while `ε` is small. When a read's minted
error is near one, the second number matches or beats the first, and **the read argues against the
allele it shows**. On the tomato panel at SL4.0ch06:14571014, sample SRS3394712's eight reads all
showed `CTTCCCA` with a minted error of 0.84, because the base beside the inserted `C` was at Phred 0
to 2 in every one of them. The row it got was `0/0` −1.38, `1/1` 0.00 and `0/2` **+4.16**: a
genotype carrying neither copy of the reads' allele scored above the one carrying two, and above
zero. 60 of the panel's 61 samples were called `0/2` there. The tomato alignments had BAQ written
over their qualities, which pvc does not support, but nothing about the defect needs BAQ: a read
gets an error near one from any base at Phred 0 to 2 inside the locus window, and from the losing
mate of an overlapping pair, which the read walk sets to Phred 0.

**The formula.** For a genotype `g` with copy counts `k_b` over ploidy `P`:

```text
log Lg(g)  =   Σ  n_o · log own(o | g)   +  q_sum_other
               o

own(o | g) =   Σ  (k_b / P) · e(o | b)
               b

e(o | a(o)) = 1 − ε_o                        ← a copy of the read's own allele read it correctly
e(o | b)    = ε_o / m(a(o), b)               ← a copy of another allele, misread into this one
              (the minted ε, unscaled, where a(o) and b are one indel apart — §3.5)

ε_o = min( scale_{r(o)} · exp(q_sum_o / n_o),  ½ )
```

`m` and the indel rule are now properties of the **allele pair**, applied copy by copy, where before
they were properties of the whole genotype ("every carried allele one substitution away"). The two
agree on every homozygote. On a genotype mixing alleles that differ from the read in different
ways, the old rule charged the scaled error with no spread, which was the most generous charge on
offer: at the tomato site it is what put `0/2` first.

**Why a half.** Below it, `1 − ε` is at least every pair's charge, since `m ≥ 1`, so a copy of the
read's own allele never lowers a genotype's score and a read can never argue against the allele it
shows. At the cap, a read whose alleles differ with no spread says nothing. One substitution away,
it still favours its own allele threefold, which is right: three wrong bases were on offer and it
showed this one. **Every row is then at or below zero**, which the formula below did not
guarantee: it scored 10,550 of 1.56 million rows above zero over 100 kb of the tomato panel.

**What it bought, measured.** On HG002's chromosome 20 under `--defaults`, scored by vcfeval against
GIAB v4.2.1, false positives fell from 4,640 to 4,616 at 5×, 2,100 to 2,077 at 10× and 483 to 477
at 30×, and false negatives rose by one at each depth; the calls that changed were nearly all SNPs.
On a simulated cohort with known genotypes and overlapping read pairs, from 1 to 1,000 samples and
3× to 100×, it was never worse in any cell. Up to 100 samples, wrong genotypes fell from 3,799 to
3,728 of 64,400 calls; at 1,000 samples and 3× they fell from 8,830 to 8,668 of 70,000. Every
change was at 3× or 5×; at 10× and above nothing moved by more than two calls. **So the gain is
small and one-directional, and it lands at low depth**, where a single poor read can carry a call.
Run time on chromosome 20 did not change.

**What it costs: pooling is no longer exact** — §2.3's second rule, amended the same day. `1 − ε`
wants each read's own error, and a fold carries only the geometric mean, which is far below the
arithmetic one when qualities are mixed. The cap binds on single reads the fold averages below it.
Measured on the row's own sweeps:

- **reads of one quality pool exactly**: the fold's geometric mean is then every read's error, and
  the row from the fold matches the row from the single reads to a relative `4.3 × 10⁻¹⁴` over read
  counts 2 to 300 — floating-point order only;
- **reads of mixed quality do not**: alternating Phred 93 and Phred 1, the fold sits up to **0.69
  nats a read** from scoring the reads one at a time, worst under a genotype carrying none of their
  allele, where one at a time the cap binds on every Phred-1 read.

**So, pooled, the amendment acts where most of a pool's reads are poor** — the case that produced
the defect — and a pool with a few poor reads among good ones is scored very nearly as the formula
below scored it. That is what the measurements above measured. The exact property the formula
below had, that pooling never changes the answer, is given up.

**Ends of the range.** Nothing is estimated, so the rule is the same at one sample and at a
thousand. At three reads a position a poor read is a third of the evidence, and that is where it
moved calls; at 300 the reads it neutralises are outvoted either way. A fitted scale raises how
often the cap binds: fits run from 2.7 to 19.6 on GIAB and tomato, and at 19.6 any read minted
worse than 1 in 39 is capped.

**The formula this amendment replaced.** **A read either shows something the genotype can produce,
in which case it is charged only for which copy it came from, or it does not, in which case it is
charged for being wrong.** For a genotype `g`
with copy counts `k_a` over ploidy `P`, at a locus whose allele table has `A` alleles:

```text
log Lg(g)  =   Σ         n_o · log( k_{a(o)} / P )                     ← the reads it explains
            o : k_{a(o)} > 0

            +  Σ         [ q_sum_o  +  n_o · ( log scale_{r(o)} − log m(a(o), g) ) ]
            o : k_{a(o)} = 0                                            ← the reads it calls errors

            +  q_sum_other                                              ← the pooled leftover
```

- `a(o)` is the allele the observation's bases match, `r(o)` its read group.
- `q_sum_o` is the observation's summed log error, straight off the evidence.
- `scale` is §3.2's per-read-group calibration; in log space it is one addition per observation.
  **It is left out when the genotype could have produced the observation only through one
  insertion or deletion** — §3.5's closing amendment says why (2026-10-21).
- `m(a, g)` is how many things a wrong read could have shown, which §3.5 settles.
- `q_sum_other` is the pool of reads matching no allele in the table. It is the same for every
  genotype so it cancels in genotyping, and it is **kept** because the data likelihood also feeds
  emission and QUAL, where an absolute value is compared between loci.

**A sample with no reads gives zero for every genotype and needs no branch** — an empty sum is
zero — so such a sample is decided by the prior alone, which is the right answer and not a special
case.

**Two approximations live in this formula and both have a size.**

- **A read that the genotype explains is not charged for being right** *(removed 2026-10-31: §3.3's
  amendment charges `1 − ε`, from the geometric mean, which is the smaller of the two means and so
  overstates `1 − ε` by at most the size worked out here)*. The exact term is
  `log(k_a/P) + log(1 − ε)` and the second half is dropped, because recovering it needs the
  *arithmetic* mean of `ε` over the observation's reads and `q_sum` gives the geometric mean (§1.4).
  The omission is `−n·ln(1 − ε)` nats for a genotype explaining `n` reads at rate `ε` — which is
  `n·ε` **and a little more**, not `n·ε` at most; this said "at most" and had the inequality the
  wrong way round until 2026-08-24. What matters is the *difference* between two genotypes, which
  is the difference in how many reads each explains. At 20 reads with 2 of them alternative, at an error rate of 1 in a thousand, that
  difference is 0.002 nats — a hundredth of a Phred. At 300 reads and a poor library at 1 in 20, comparing a heterozygote
  explaining all 300 against a reference homozygote explaining 285, it is **0.77 nats, 3.3 Phred**
  — the 0.75 this used to quote is the linearisation `15 × 0.05`, and the exact value is 2.6%
  larger.
  **So it is negligible at good chemistry and small but real at bad chemistry and high depth**, and
  it always favours the genotype that explains more reads.
- **Every read supporting one allele is charged the same, whatever its own quality**, once it is on
  the error side. That is exactly what `q_sum` encodes and it is not an approximation at all: the
  sum of logs is the log of the product, which is what a labelled-read likelihood wants.

**How this compares with freebayes, term by term.** freebayes' default branch is the closest thing
in any other caller to the formula above, and the two agree on more than they differ on. Setting
them side by side is the quickest way to see what is genuinely new here and what is inherited
([`DataLikelihood.cpp:135`](../../../../freebayes/src/DataLikelihood.cpp),
[`:138`](../../../../freebayes/src/DataLikelihood.cpp),
[`:162`](../../../../freebayes/src/DataLikelihood.cpp)):

| | freebayes, default branch | this document |
|---|---|---|
| a read the genotype explains | `log(k_a / P)`, no `(1 − ε)` factor | **the same** until 2026-10-31; since then the average over the genotype's copies, `1 − ε` from a copy of the read's allele (§3.3's amendment) |
| a read the genotype cannot explain | `log[ 1 − (1 − ε_base)(1 − ε_map) ]` | `log[ max(ε_base, ε_map) ] + log scale − log m` (no `log scale` for an indel error, §3.5) |
| combining base and mapping error | a **sum** — the read is wrong if either is | the **worse of the two**, which is production's mint |
| which base's quality, on a multi-base allele | the **average** over the allele's bases, and the **minimum** across alleles merged into one haplotype ([`Allele.cpp:158`](../../../../freebayes/src/Allele.cpp), [`AlleleParser.cpp:3154`](../../../../freebayes/src/AlleleParser.cpp)) | the **minimum** across the whole locus window (`d9e7b076:src/pileup/walker/open_record.rs:944`) |
| where the error mass goes | nowhere — the full `ε` is charged | divided by 3 for a plain substitution (§3.5) |
| calibration against a measured rate | none | the per-read-group scale (§3.2) |
| pooled-error discount | the read-dependence factor, 0.9 | none — deferred (§10) |
| multinomial coefficient | none in this branch; present in `--legacy-gls` | none (§3.4) |

**Two of those rows are differences of size rather than of kind, and both are small.** Summing the
base and mapping error rather than taking the worse of the two differs by at most a factor of 2 —
0.69 nats, 3 Phred — and only when the two are within a few times of each other; where one dominates,
which is the ordinary case, they agree to within a percent. Taking the minimum quality across the
locus window rather than the average within an allele is the more conservative of the two, charging a
larger error probability and so making an unexplained read cheaper to dismiss, which favours the
reference; how much depends on how variable quality is across a locus's bases and has not been
measured here.

**The rows that are differences of kind are the scale, the divisor and the discount** — the first is
new, the second follows the pre-pass's own noise model rather than freebayes, and the third is
something freebayes has that we do not.

### 3.4 The multinomial coefficient production inherited — dropped

**Production's SNP/indel likelihood carries a term this formula does not**
(`d9e7b076:src/var_calling/per_group_merger.rs:1948`):
`log(N!) − Σ_a log(n_a!)` summed over the alleles the genotype carries, where `N` is how many reads
those alleles account for. It comes from freebayes — but from freebayes' `--legacy-gls` branch
([`DataLikelihood.cpp:155`](../../../../freebayes/src/DataLikelihood.cpp)), and **freebayes' default
branch has no such term**, returning a plain sum of per-observation logarithms
([`:162`](../../../../freebayes/src/DataLikelihood.cpp); the default is set at
[`Parameters.cpp:459`](../../../../freebayes/src/Parameters.cpp)).

**It is not a normalisation that either model wants.** Over labelled reads — which is what the
evidence is, since each read carries its own error probability — there is no combinatorial
coefficient at all. Over unlabelled counts there is one, but it runs over *every* allele including
the ones called errors, is therefore the same for every genotype, and cancels. Production's runs over
a subset that changes with the genotype, so it is neither, and it does not cancel.

**What it does, with its size.** For a diploid heterozygote at `n` reads split with a fraction `f` on
one allele, the coefficient adds about `n · H(f)` nats, where `H` is the binary entropy; for a
homozygote it adds nothing. Worked at 20 reads with 2 of them alternative at Phred 30, comparing a
reference homozygote against a heterozygote and including the genotype prior at a diversity of 1 in
a thousand. **Both rows charge a wrong read the full `ε`, which is production's setting and not this
document's, so that the coefficient is the only thing that differs between them:**

| | reference homozygote favoured by |
|---|---|
| without the coefficient | 6.96 nats — **30 Phred** |
| with the coefficient (production) | 1.71 nats — **7 Phred** |

**Two alternative reads in twenty at Phred 30 is the canonical false-positive shape**, and the
coefficient turns a clear reference call into a coin flip. At a balanced heterozygote the coefficient
instead adds 12.1 nats at 20 reads and 205 nats at 300 — 53 and 890 Phred of extra confidence in a
call that was already going to be made.

**It contributes to the recorded depth inflation of QUAL without being the mechanism behind it**, and
the difference matters because dropping the coefficient will not cure that defect. The recorded
diagnosis is the *error* term: false-positive sites carry a persistent alternative fraction of about
20 in 100, so their alternative-read count rises linearly with coverage and the heterozygote's
advantage is dominated by `N_alt · (−ln ε)`, linear in depth — the false-positive QUAL median running
1 → 3 → 150 from 5× to full
([`../reports/qual_fp_depth_inflation_2026-06-10.md`](../../reports/qual_fp_depth_inflation_2026-06-10.md)).
The coefficient's `n·H(f)` sits on top of that and is the smaller part at a 20-in-100 fraction.
**The shipped cure was an allele-balance penalty at VCF encode** — which is where the parenthesis
below says allele balance belongs.

*(One property is genuinely lost by dropping it, and it should be named rather than discovered later.
Because `n·H(f)` is largest at `f = ½`, the coefficient makes an unbalanced heterozygote score worse
than a balanced one — a 60:40 split at 300 reads loses 6.0 nats, 26 Phred, against 50:50. That is a
real allele-balance test, and it is arriving through a term with no probabilistic reading. Allele
balance belongs in the site filters, where production already computes it
(`d9e7b076:src/vcf/qual_refine.rs`), and where it can be
calibrated. It does not belong in the likelihood by accident.)*

**Decision: ng does not carry the coefficient.** This changes genotypes against production, so it is
not free: §12's thirteenth test runs both forms over the same merged records and reports which
genotypes move, so the change is attributed rather than asserted.

### 3.5 Where a wrong read's probability goes

A read that the genotype cannot produce is wrong. **But wrong how?** If the individual carries `A` at
this base and the read shows `C`, the chance of that particular misread is not the chance of any
misread — there were three bases it could have gone to.

The three callers answer differently. GATK divides by three
([`LoglessPairHMM.java:90`](../../../../gatk/src/main/java/org/broadinstitute/hellbender/utils/pairhmm/LoglessPairHMM.java));
freebayes and production divide by nothing; production's own STR substitution term divides by three
(`d9e7b076:src/ssr/cohort/pair_hmm.rs`), so the two halves of production disagree
with each other. The pre-pass's noise model is explicit that the denominator is three — *"three bases
to go wrong into, one to come back to"*
([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2).

**The size is `log 3` per wrong read — 1.10 nats, 4.8 Phred** — and it does not cancel, because how
many reads a genotype calls wrong varies by genotype. Dividing by three makes a wrong read *less*
probable, so calling a read wrong costs more and the divisor **favours the heterozygote**: at §3.4's
2-in-20 example it moves the comparison 2.2 nats, about 10 Phred, that way — the same order as the
coefficient and in the opposite direction.

**Together the two changes take that configuration from production's 7 Phred for the reference
homozygote to 21 Phred**, which is where the two specified choices land it: 4.76 nats, with the
dropped coefficient worth +5.25 nats towards the reference and the divisor worth −2.20 back.

**Decision: `m(a, g) = 3` when the observation differs from every allele the genotype carries by
substitution at exactly one position, and `m = 1` otherwise.** The first case is a plain substitution
and three is the physical fact. The second case includes insertions, deletions and multi-position
differences, where there is no finite set of things a wrong read could have shown and any divisor
would be invented; leaving the mass unspread is the conservative choice, and conservative here means
favouring the reference, which is the direction a caller should err in when its model runs out.

**`m` is a property of the allele pair, not of the read**, so it is computed once per
`(allele, genotype)` and costs nothing per read. The classification uses the projected sequences the
merge already unified, which is why unification by exact byte match is sound only because indels were
left-aligned upstream ([`cohort_merge.md`](cohort_merge.md) §4.2).

**AMENDED 2026-10-21 (owner): §3.2's scale applies to substitution errors, not to indel errors**
([`../../reports/ng_generic_indel_error_2026-10-21.md`](../../reports/ng_generic_indel_error_2026-10-21.md)).

**Why.** The scale is the pre-pass's fitted error rate divided by the reads' mean minted error
(§3.2), and the fitted rate is learned from reads that disagree with the reference at generic sites
— nearly all of them by a substitution. Indel errors are far rarer. Measured on HG002 at 300× over
invariant GIAB ground, a read shows an indel the sample does not carry 0.4 times in 10,000 where
there is no repeat, 1.6 at a 4-base homopolymer, 8.3 at a 7-base one and 12.8 at a 5-copy
dinucleotide. The minted error already charges such a read about 5 in 10,000. A fitted scale — 6.2
to 6.4 on HG002 at 10× and 30×, 14 at 300× — multiplies that to 30 to 95 in 10,000, so a fitted
run explains a real indel's reads away as errors. On three GIAB samples it missed 61 generic indels
at 5× where `--defaults` missed 50, 26 against 18 at 10×, 10 against 7 at 30×, and nothing in the
fitted file but the scale moved them.

**Decision.** When **every** allele a genotype carries differs from the observed allele by exactly
one insertion or deletion — one contiguous run of bases present in one sequence and absent from the
other, everything either side identical — the wrong read is charged its minted error **without the
scale**: `q_sum_o + n_o · (− log m)`, with `m = 1` as before. Every other wrong read keeps the
scaled charge: a substitution, several substitutions, and a genotype whose carried alleles differ
from the observed one in mixed ways (one by an indel, another by a substitution), where neither
reading is clearly right and the scaled charge is the one already validated. The classification is a
property of the allele pair, computed beside `m` once per `(allele, genotype)`.

**Ends of the range.** Nothing is estimated, so the rule behaves the same at one sample and at a
thousand, at 3 reads a position and at 300. **It holds at any scale, below one as well as above**:
the argument is that the fitted rate carries no information about indels in either direction, so a
read group whose substitutions come out better than its qualities claim does not make its indel
errors rarer either. (Every fit seen so far is above one: 2.7 to 19.6 on GIAB and tomato.) A `--defaults` run had a scale of 1 when this amendment
was made, so for it the amendment changed nothing; since 2026-10-22 its scale is 2, and the
amendment keeps its indel errors at the minted error while its substitutions are doubled. On the
three GIAB samples the amendment restored the defaults' generic
indel counts at every depth from 5× to 300× and left every SNP count at the fitted run's; on tomato
at about 3× it moved 46 generic indel records and 43 genotypes among 6,888, with no truth set to
score them against.

**What it is not.** The minted error is a base quality, which is not an indel rate: it overstates
indel error outside repeats about tenfold and understates it at 7-base homopolymers and 5-copy
dinucleotides by up to twofold. That is the `--defaults` behaviour, and what replaces it is a fitted
indel-error curve per read group (§10). Partial reads that no allele fits keep the scaled charge
(§5.3).

### 3.6 Contamination

**Some of a sample's reads come from someone else's DNA**, and the pre-pass estimates how many —
**per read group**, from the census sites
([`parameter_prepass_cohort.md`](parameter_prepass_cohort.md) §5). **Per read group and not per
sample** (owner, 2026-08-19): contamination is DNA from another individual mixed into a *library*,
and two libraries of one sample can carry different amounts of it, so it takes the grain
[`parameter_prepass.md`](parameter_prepass.md) §1.1 gives every property of the chemistry. *(That is
finer than per sample, not a departure from it: the earlier ruling that contamination is a property
of the sample rather than of the locus (§3.6 below) is about a different axis and both hold.)*

**The estimator produces that grain, and did not until 2026-08-20.** ng fits a contamination fraction
inside the joint route
([`joint/contamination.rs`](../../../../src/parameter_estimation/joint/contamination.rs), wired
into that fit, with an `estimate-contamination` subcommand that hands the same estimator to somebody
comparing methods). It is still off by default. **It gave one number per sample and now gives one per
read group**, as do [`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.1 and §3.4;
only [`parameter_prepass_cohort.md`](parameter_prepass_cohort.md) §5's route defers an estimator at
all, and that is the other of the two routes §4.1 there is comparing.

**So this section no longer records an approximation.** It used to say: *a per-sample estimate is
applied to every read group of that sample* — exact where a second seedling was in the tube before
the libraries were split off it, wrong where a neighbouring library on the run hopped its index into
one of them. Both causes are real, only the second can make two libraries of one plant differ, and
only the read-group grain can express it. The fraction this document consumes is now fitted at the
grain it consumes.

**An objection this section used to make was wrong, and is kept here so nobody makes it again.** It
argued that splitting a sample's reads by read group *"would hand every fit less data"*, citing the
measured cost of partitioning a panel — about **+0.015** on every sample's fraction, enough to put 41
to 47 of 50 clean samples over a 1% threshold. **That measurement is about splitting the *panel* to
estimate allele *frequencies* from a twelfth of it, and nothing in this change splits the panel.**
Ancestry belongs to the individual, so each sample's coordinates and its fitted frequency are still
computed from all of its reads and from every sample in the cohort; the only thing that takes the
finer grain is the read count one fraction is fitted from
([`../reports/contamination_grain_decomposition_2026-08-20.md`](../reports/contamination_grain_decomposition_2026-08-20.md)
decomposes it parameter by parameter, with the code behind each row).

**And the split costs less than the depth it appears to give away**
([`../reports/contamination_read_group_grain_2026-08-20.md`](../reports/contamination_read_group_grain_2026-08-20.md)).
A plant with two libraries, one carrying 6% stray reads and one clean, returns **0.0628 and 0.0008**
per library against **0.0307 for both** at the old grain. And a library holding three reads a position
returns 0.026 when it is the plant's only library, 0.046 when it is half of a six-read plant and 0.057
when it is a quarter of a twelve-read plant, against a planted 0.060 — the same reads in the library
being measured each time. What limits the estimate is how well the plant's genotype and the panel's
frequencies are known, and neither of those changes grain. **A plant sequenced from one library
returns the identical number at either grain**, which is every sample of every benchmark cohort here.

**What this document must not lose.** `c` below can now be four different things and a consumer cannot
act on them alike: fitted from that read group's own reads; fitted from every read of the plant and
copied onto it, which is what a plant with one library gets and what the sample grain gives; or a
number near zero because **nothing could be measured**, which is not the same claim as *measured
clean*. The parameters carry, beside each fraction, how many markers that read group had a read at,
how many reads it had there, and which of the first two it was. **A library with too little evidence
returns a fraction near zero rather than a refusal** — the likelihood barely moves with `c` and the
search keeps zero, which is the right default for a value this term multiplies — and those counts are
what tell it from a library that was measured and found clean.

That is §2.1's third term with a real `U`:

```text
log Lg(g)  =  Σ_o  n_o · log[ (1 − c) · own(o | g)  +  c · q(o) ]
```

- `c` is this read group's contamination fraction, zero when the parameters fit emits none.
- `own(o | g)` is what §3.3's formula computes per read, as a probability rather than a logarithm:
  `k_a/P` for an explained observation, `ε̄ / m` for a wrong one — **since 2026-10-31 the average
  over the genotype's copies of `1 − ε` and the pair's charge, with `ε` capped at a half** (§3.3's
  amendment). The identity at `c = 0` below still holds against the amended §3.3, and is still
  checked; its log-space oracle is replaced by an independent per-copy one.
- `q(o)` is **the contaminating population's frequency of the allele this observation shows, at this
  locus** — read off the caller's own frequency estimate for the samples sequenced in the same batch
  as this one, and recomputed every iteration as that estimate moves (owner, 2026-08-24).

> **`q(o)` used to be three numbers — the frequency of an allele *class*, reference against
> substitution against insertion-or-deletion — averaged over the census sites and emitted by a
> side-pass in the parameter pre-pass. That is deleted (owner, 2026-08-24), and the reason is worth
> keeping, because the old shape looks reasonable.**
>
> **The class split is not a modelling requirement. It is what a caller does when it has no
> per-locus frequency to use.** Production splits by class because it has no population frequency
> for an arbitrary alternative allele and has to fall back on a class average
> (`d9e7b076:src/var_calling/contamination_estimation.rs`,
> `q_b_per_batch`, a three-entry simplex per sequencing batch). **This caller has the frequency**:
> it is the same per-locus allele frequency the genotype prior reads and the loop re-estimates, so
> the honest `q(o)` is that number and the classes disappear with the ignorance that motivated them.
>
> **Three consequences, all of them simplifications.** The pre-pass owes nothing here — no
> side-pass, nothing new in the census, and the census's fifth allele code (which lumps indels with
> `N` and spanning deletions and so cannot cleanly answer "how often is a contaminant read an
> indel") never has to. There is no new estimator to design, which matters because ng's
> contamination fit produces no per-read posterior that a read came from the contaminant, so
> production's estimator could not have been ported anyway. And the answer is per locus rather than
> per run, which is strictly more information at the place it is used.
>
> **One consequence that is not a simplification, and it contradicts a sentence below.** §6.1's
> first tier says the contaminated likelihood is computed once per sample per locus and read
> unchanged by every iteration. **That stops being true**: the fraction `c` stays frozen, and
> `q(o)` moves with the loop. This does not reopen the ruling that *contamination* never enters the
> loop — that ruling is about `c`, which is a property of the library and of nothing else. It is the
> second half of the mixture that is a property of the locus, and a per-locus quantity is what a
> per-locus loop is for.
>
> **Which samples' frequency.** The batch, not the whole cohort: a contaminant is most likely a
> neighbour on the same run, and the run already declares who was sequenced beside whom
> ([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §1.6, whose default is one
> batch holding everything — so a run that declares no batches gets the cohort frequency and loses
> nothing it had).
>
> **Owner:** the read likelihood builds this; nothing is owed by the parameter pre-pass.

**At `c = 0` this is §3.3 exactly, and that is worth checking rather than asserting.** For an
observation the genotype explains, `own` is `k_a/P` and the term is `n_o·log(k_a/P)` — §3.3's first
line. For one it cannot, `own` is `ε̄/m`, and because `ε̄` is `exp(q_sum/n_o)` by construction,
`n_o·log ε̄` **is** `q_sum_o` — §3.3's second line. **The identity is exact algebra and the arithmetic
is not**: §8 evaluates the mixture in probability space and takes one logarithm, so the round trip
through `exp(q_sum/n_o)` and back costs a few units in the last place. **So there is no second code
path and no discontinuity to guard, and the agreement is to a stated tolerance rather than bitwise**
— a few ulp, which §12's eleventh test fixes. *(Production does keep a `c = 0` branch, and this is
why it can afford to: its two forms differ algebraically, so it has a real discontinuity to jump
rather than a rounding one.)* *(Production has one, and falls back to its precomputed
non-contaminated value whenever `c` is zero rather than relying on the two agreeing
(`d9e7b076:src/var_calling/posterior_engine.rs:1509`) — because its `own`
carries an extra `(1 − ε)` factor and divides the error mass by the allele count less one, floored at
one, so its two forms
genuinely differ. ng's do not.)*

**What turning it on does cost, with its size.** Once `c` is above zero the logarithm sits outside a
sum, so the reads pooled into one observation can no longer each carry their own error probability
and §1.4's geometric mean is substituted for them. Measured on 20 reads none of which the genotype
explains, half at Phred 30 and half at Phred 20 — a deliberately wide spread — at a 3% contamination
fraction, with the contaminant carrying that allele at 1 in 1,000: **0.14 nats, six-tenths of a
Phred**. It is zero at `c = 0`, it grows with `c`, and **it grows with the contaminant's own frequency
for the allele — 1.13 nats at 1 in 100 and 1.89 at 1 in 2.** So it is small where a contaminant allele
is rare and not where it is common.

**Decision: on by default, wherever the parameters fit emits a contamination fraction above its own
floor.** The estimator that produces it is built and currently switched off (§3.6 above), so what
this decides is what the caller does with the number once that estimator is turned on; where no
fraction is emitted, `c` is zero and the formula is §3.3's at every locus. **A read group whose
fraction rests on almost no evidence also arrives near zero** rather than as a refusal (§3.6), so the
gate is on the value and the evidence counts beside it, never on the value alone. *An earlier version of this section said off by default, "exactly as production has it",
which was a habit rather than an argument.* Three reasons to switch it on. The fraction is one of the parameters fit's named
outputs, and an output the caller declines to consume is one that should not have been produced. The failure it prevents — a contaminated sample called
heterozygous for its contaminant's allele — is a genotype error we know how to avoid. And it is free
where it is not needed: a read group the pre-pass puts at or below its floor gets `c = 0` and the
formula above *is* §3.3, so a clean cohort is untouched by the default.

**The one direction to watch is an overestimated fraction**, which suppresses real heterozygotes by
attributing their alternative reads to the contaminant. `verifyBamID2`'s recorded failure runs the
other way — a true 10% contamination returned as 2.9% when the frequencies came from the wrong
population ([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.4.2) — so the known
failure mode is the safe one here. **The run's output must still carry the fraction used, per
sample**, because a genotype computed at `c = 0.03` and one at `c = 0` are otherwise
indistinguishable.

**The repeat-tract path defaults on too**, for the reason that decides both: contamination is a
property of the sample and not of the marker, so a library carrying another individual's DNA carries
it at repeat tracts as well. What differs there is only how well the *second* half of the mixture is
known — the locus's own allele frequency here, a stand-in built from the prior's seed there — and
§4.5.1 bounds what that costs.

**At one sample there is no contamination estimate** — it is a comparison between samples
([`parameter_prepass.md`](parameter_prepass.md) §1.1) — so `c` is absent and §3.3 is what runs. That
is *emit it as absent*, not *silently fit a zero*.

**The fraction belongs here and not to the EM loop; the frequency beside it does belong to the
loop.** `c` *is* estimated from the cohort, but it is estimated **before** calling and frozen: one
constant per library, unchanged however the caller iterates. **`q(o)` is the other half of the
mixture and it is not a constant** — it is the contaminating population's frequency for the allele
this observation shows, at this locus, which is the loop's own estimate and moves with it
(corrected 2026-08-24; the paragraph this replaces said both halves were frozen and that the
contaminated likelihood was computed once per sample per locus).

**So the two halves sit in different tiers, and that is the whole of the change.** The fraction is
§6.1's first tier, frozen before the loop starts, exactly as production fills its mixture table once
and never touches it again (`d9e7b076:src/var_calling/posterior_engine.rs:2361` — the
mixture branch's own comment; `let did_mixture` is on 2367).
The frequency is recomputed per iteration alongside the frequency the genotype prior already reads,
which costs a lookup rather than a fit. **Production's arrangement is not available to us and does
not need to be**: it freezes both because its second half is a three-entry class average with
nothing per-locus in it, and ours is the locus's own number.

**Decided, and it closes a door rather than leaving one open (owner, 2026-08-19): contamination
never enters the EM loop.** How contaminated a sample is is a property of that sample — of its
library and of how it was handled — and not of any locus, so there is nothing about it for a
per-locus loop to re-estimate.

**Retracted 2026-08-24, and kept here because it argued the opposite of what this section now
decides.** The paragraph that stood here said: *the one half that could in principle have varied is
the contaminant's allele frequency … that route is closed by the same ruling*, on the grounds that
letting it move would cost the model the property that makes it cheap. **The owner opened that route
the same day** — `q(o)` is the locus's own frequency and moves with the loop — and the cost argument
does not survive contact with what actually moves: the **emission** reads no frequency, so it is
still computed once per `(sample, observation, candidate)`, and what changes per iteration is one
multiply and one add inside a logarithm the row was taking anyway. What is genuinely given up is
narrower and worth naming: **a caller may no longer cache a whole row across iterations wherever
contamination is on.**

Production uses one frequency per allele *class* — reference, substitution alternative,
insertion-or-deletion alternative — averaged over the census sites, and freebayes likewise uses per
read-group constants ([`Contamination.h`](../../../../freebayes/src/Contamination.h)). **ng follows
neither**, and the correction block above says why: those are what a caller does when it has no
per-locus frequency, and this caller has one.

> **AMENDED 2026-12-13 ([`read_stray.md`](read_stray.md) §5): one foreign share per read group,
> filled by one of two estimators.** Where batches are declared (`--sequencing-batches`), this
> section's fit fills it as before. Where they are not, a share `s` is read off the read group's
> floor: the share of its reads at the top MAPQ class that disagree with their site's genotype,
> less its misread rate. Such a read shows `u = 1`, not `q(o)`. `s` is absent, not a fitted zero,
> where the contamination fit has run (no read is counted twice), below the depth where it cannot
> be told from heterozygosity, and in a shallow sample of a cohort, where the floor also holds the
> sample's own differences from its group.

### 3.7 Positions that are not the kind of position the model assumes — and why the repair is not here

**Everything so far assumes that every position of the genome goes wrong at the same rate** — one
rate per read group, applied wherever that read group's reads land (§3.2). **Some positions do not,
and not because of the sequencer.** A stretch the sample carries twice and the reference once
collects two copies' reads at a single place, so a fixed share of them disagree with the reference at
every depth; a read from a similar sequence elsewhere in the genome lands here; the local sequence is
hard to read or hard to map.

**How much that misses has been measured, on HG002's confident regions.** At the 550,976 positions
the benchmark records no variant of any kind, **818 carry three or more alternative reads where one
rate predicts 29**. Those 818 have to be explained somehow, and the only genotype in the model that
can explain them is the heterozygote — so the surplus came back as heterozygosity, at **1.41 times
the benchmark's count** ([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2.1).

**Decision: this model does not carry a class for them, and the reason is that it cannot see the one
thing that would separate them from real heterozygotes** (owner, 2026-08-19). A read likelihood is
handed one locus. From the reads at that locus alone, a position where half the reads disagree
because the sample carries two copies and a position where half the reads disagree because the sample
is heterozygous are **the same distribution** — the parameters fit says so in as many words, which is
why it refuses to widen its own noisy class toward a half
([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2.1). Adding a latent class here
would ask the likelihood to tell apart two things its evidence cannot distinguish, and it would pay
for the attempt at every ordinary locus.

**What can tell them apart is depth, and depth is not this model's to see.** A collapsed duplication
carries about twice the sample's own median coverage for that GC content. Depth is roughly
independent of allele frequency, so selecting on it does not select on the thing being measured —
which is the same argument [`calling_priors.md`](calling_priors.md) §4.1 makes for choosing census
positions, and which the project has already proved the hard way from the other side: **a class that
identifies these positions by how heterozygous they look took the tomato panel's median accession
from 0.867 heterozygous positions per kilobase to 0.064 — 93% of them — to clear an artefact worth
about 11%** ([`../reports/duplicated_class_on_real_reads_2026-08-14.md`](../reports/duplicated_class_on_real_reads_2026-08-14.md)).

**Home: the site filter that runs after genotyping** — step 11a of
[`ng_proposal.md`](ng_proposal.md), where production already hard-drops on a hidden-paralog
likelihood ratio and where coverage is available. That step sees the whole genome's depth and this
model sees one locus, so the signal that works lives there and not here.

**What this model consumes instead is the single rate the parameters fit already emits**, the
share-weighted average of its clean and noisy rates — the chance a read disagrees with the reference
at a position drawn at random. That is the number §3.2 calibrates against, so nothing above changes.
**What it costs is stated rather than hidden:** at a position of the noisy kind the model is
over-confident, and the 818 in 550,976 above are the size of the class on one high-coverage human
sample. Whether that reaches the *calls* — as against the parameter fit, where it was measured — is
what the site filter's own validation has to answer.

*(Two different classes have been proposed in this project and it is worth not confusing them. The
**clean/noisy pair** is fitted and kept: three numbers per read group, and the parameters fit uses
them internally to stop the surplus above landing on heterozygosity
([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.1). The **duplicated class**
is a separate, more aggressive one that was measured on real reads and **ships off**, for exactly the
reason this section gives ([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §2.2).
What this section decides is narrower than either: that the *read likelihood* carries neither.)*

### 3.8 What this model gives up at three reads, and what it must not break at three hundred

**At 3 reads a position** the likelihood is nearly flat and the prior decides. Under the model as
specified, one alternative read of three at Phred 30 favours a heterozygote over a reference
homozygote by 5.93 nats — 26 Phred — while the prior at a diversity of 1 in a thousand favours the
homozygote by 6.91 nats, so the call is a reference homozygote by **0.98 nats, about 4 Phred**.
**Move the per-read error rate to 1 in 20 and the same three reads favour the heterozygote by only
2.01 nats, and the call is reference by 4.89 nats — 21 Phred.**

Read that pair the right way round, because the direction surprises people: **a worse error rate
makes the reference call more confident**, since the alternative read is cheaper to explain away. So
at this depth the model's answer turns on the prior and on the *scale* of the error rate, and barely
at all on its per-read resolution — which is the argument for §3.2's calibration being the half that
matters here, and the per-read half being what matters at depth. It is also why a mis-set error rate
at 3 reads a position moves calls silently in whichever direction it is wrong.

**At 300 reads a position** — the GIAB trio's depth is about 313 reads a sample, where a true
heterozygote shows about 156 alternative reads ([`cohort_merge.md`](cohort_merge.md) §4.3) — the
likelihood is overwhelming and the prior is irrelevant. What breaks at this end is not the arithmetic
but the assumption that reads are independent given the genotype: 300 reads multiply any
misspecification 300 times. The two devices the reference callers use against exactly this are
freebayes' read-dependence factor, which discounts the pooled error evidence by about a tenth
([`Parameters.cpp:475`](../../../../freebayes/src/Parameters.cpp)), and samtools' dependency
coefficient, which downweights the *n*-th read supporting the same base and strand geometrically
([`errmod.c:77`](../../../../htslib/errmod.c)). **ng has neither, and neither does production.**
Recorded as deferred (§10) rather than adopted, because a flat
discount is a knob with no reading and nothing here has measured what it should be set to.

---

## 4. The STR emission — Model A

### 4.1 Why this model, and what the comparison actually measured

**Three read likelihood models were implemented behind one interface and scored against synthetic
data with known genotypes.** The winner is the one this document specifies, and the numbers rather
than the verdict are what is worth carrying
([report](../../reports/implementations/ssr_stutter_scoring_model_bakeoff_2026-06-24.md), 16 samples,
3 loci, depth 60, parameters taken from the truth so the models are compared and not the estimators):

| | genotype concordance | calibration error, messy data | time to score |
|---|---|---|---|
| **Model A** — whole-repeat and part-repeat slips priced apart, HipSTR's shape | 1.0000 on all three data sets | **0.0001** | 34 ms |
| **Model B** — stutter summed outside a substitution alignment, the incumbent | 1.0000 on all three data sets | 0.0166 | 8,522 ms |
| **Model C** — one alignment with a cheap whole-repeat gap and a stiff single-base gap | 0.0208 on part-repeat data | 0.9769 | 682 ms |

**Read the table carefully, because the headline is not concordance.** A and B tie at perfect
concordance, so the comparison did not separate them on accuracy at that depth. What separates them
is calibration — how well the model's stated confidence matches how often it is right, where A is
**166 times closer** on the messiest data — and cost, where A is **250 times cheaper** on the same
data. The timings are from a debug build, so the ratio is trustworthy and the absolute numbers are
not. The cost matters because in production's STR pileup the read likelihood is about three quarters
of self-time.

**Model C's failure is a warning this document inherits.** Folding stutter into the alignment — one
score, two gap prices — let part-repeat reads pull the genotype: 2 loci in 100 called correctly on
part-repeat data. That is the reason §4.2 and §4.3 are two separate factors and not one alignment,
and [`alignment.md`](alignment.md) §4.2 records the same result from the aligner's side.

**The rule at a repeat tract is that the mapper's alignment is not trusted, and the read is aligned
again.** What is taken from it is only where the read landed and how much of it was
clipped, which decides whether the read reaches this locus at all. The tract's length is then read off
an alignment this pipeline computed. **So what this model scores is always a sequence somebody
measured, and never a repeat count read off the reference**; the shortcut that would have counted
repeats instead of measuring them was considered and parked.

**Some reads are allowed to skip the alignment**
([`ssr.rs:858`](../../../../src/locus_generation/ssr.rs)). If a read's CIGAR carries only matches —
no indel and no clip — its aligned span brackets the whole window, and its bases over that window are
**byte-identical to the reference**, then it copied the reference across the tract. Its repeat count
is the reference's and its tract sits where the reference's tract sits, so aligning it would spend a
full dynamic-programming pass rediscovering a span already known. **This is an exact shortcut and not
an approximation:** it returns the span the alignment would have returned, so the observation reaching
§4.2 is the same sequence with the same witness either way.

**The exception is narrow, and two cases that look like it are not.** A read carrying so much as one
substitution inside the tract is aligned. So is any read at a locus where the reference's own repeat
run carries on past the tract region typing drew, because there the measurement answers *at least this
long* rather than a length. And the base-quality gate runs on the skipped reads like every other:
skipping the alignment skips *where the tract is*, not *whether the read is good enough to count*.

**It is worth having because most reads at most tracts are that read.** On tomato at three reads a
position it takes 4 reads in every 9 out of the aligner — 57,507 of 132,069 over 24 spans of
chromosome 1. The saving shrinks as a panel diverges from the reference, and the correctness argument
does not depend on its size.

### 4.2 The stutter distribution

**How likely is it that a copy of an allele `L` bases long produced a read showing `L + Δ` bases?**
That is the whole of this section, and it is a genetics model — a statement about how a polymerase
slips — rather than an alignment algorithm. **It belongs to this document.**
[`alignment.md`](alignment.md) §5.2 used to set out the same distribution, because a candidate
repeat-aware aligner there would consume it too, and said outright that it is *"not an alignment
algorithm"*. §7 below fixes the ownership, and **that section was repointed here on 2026-08-24**
(plan step E1): it now names this section as the owner and keeps only what this one does not
carry.

**The distribution has two regimes and that split is its defining structure.**

- **A whole-repeat change** — `Δ` is a whole number of repeats. This is slippage: the common event, its size
  measured in repeats.
- **A part-repeat change** — `Δ` is not a whole number of repeats. This is an ordinary small insertion or
  deletion, or an interruption; it is rarer and its size is measured in base pairs.

Each regime splits again by direction, because losing repeats is more common than gaining them — at
tomato dinucleotides by a factor of 4.9, 2,438 reads against 501
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §3).

**Seven numbers say what a read shows.** Five of them split the reads copied from one allele into the
kinds of length they can carry — the allele's own, a whole repeat longer or shorter, part of a repeat
longer or shorter — and those five sum to one. The other two say, within each kind of change, how
much of it is a single step rather than several. HipSTR's field names are in brackets, for anyone
reading the two side by side:

| name | what it is |
|---|---|
| `same_length_share` [`log_equal_`] | the share of reads showing the allele's own length — neither longer nor shorter |
| `whole_repeat_longer_share`, `whole_repeat_shorter_share` [`in_up_`, `in_down_`] | the share of reads a whole repeat longer, and the share a whole repeat shorter — at any size |
| `whole_repeat_one_step_share` [`in_geom_`] | **of the reads that slipped by whole repeats**, the share that moved by exactly one |
| `part_repeat_longer_share`, `part_repeat_shorter_share` [`out_up_`, `out_down_`] | the same two shares, for reads longer or shorter by part of a repeat |
| `part_repeat_one_step_share` [`out_geom_`] | **of the reads that changed by part of a repeat**, the share that moved by exactly one base |

The five shares are one distribution over what a read can show, so the same-length share is
whatever the four change shares leave:
```text
same_length_share = 1 − whole_repeat_longer_share − whole_repeat_shorter_share
                     − part_repeat_longer_share  − part_repeat_shorter_share
```

**The distribution.** Write `Δ` for the read's length change in base pairs and `p` for the repeat
motif's length:

```text
a whole-repeat change  (Δ divisible by p), n = Δ/p repeats:
    n = 0   →  same_length_share
    n > 0   →  whole_repeat_longer_share  · whole_repeat_one_step_share · (1 − whole_repeat_one_step_share)^(n − 1)
    n < 0   →  whole_repeat_shorter_share · whole_repeat_one_step_share · (1 − whole_repeat_one_step_share)^(|n| − 1)

a part-repeat change   (Δ not divisible by p), e = Δ − Δ/p  (truncated division):
    e > 0   →  part_repeat_longer_share  · part_repeat_one_step_share · (1 − part_repeat_one_step_share)^(e − 1)
    e < 0   →  part_repeat_shorter_share · part_repeat_one_step_share · (1 − part_repeat_one_step_share)^(|e| − 1)
```

**Read a one-step share as: of the reads that moved at all, this fraction moved by exactly one step —
one repeat on the whole-repeat branch, one base on the part-repeat branch.** A
larger value concentrates the mass on one-repeat slips; HipSTR ships 0.95, and that is exactly how to
read it — **nineteen slips in twenty are one repeat**.

**It is a share of the slips, not a multiplier applied at each step, and the two are complements.** A
parameter expressed as the chance of *carrying on* to the next step is `1 − this`; production's
`StutterShape` stores that complement and calls it `decay`
(`d9e7b076:src/ssr/cohort/read_model/hipstr.rs` converts, `geom = 1 − decay`).
**Getting the two the wrong way round inverts the size distribution — large slips become the common
ones — and nothing crashes**, which is why this name says *share* rather than anything that could be
read as a rate of decline. It is also why §12's fourth test exists.

**Two ways to check which one a number is, without reading anyone's source.** The mean slip size is
`1 / this share`, so 0.95 means an average slip of 1.05 repeats and 0.05 would mean an average of
twenty. And HipSTR's own model calls the quantity the *no further step* probability, deriving the
per-step multiplier from it as the complement — the field is called `geom` after the distribution
rather than after the number, which is how this gets read backwards.

**Why part-repeat sizes are re-indexed.** The part-repeat geometric is indexed by `Δ − Δ/p` rather
than by `Δ` so that its support has no gaps: at period 3 the part-repeat values 1, 2, 4, 5, 7 map to
1, 2, 3, 4, 5. Without it the geometric would be evaluated at indices that skip the multiples,
distorting the distribution. It is **not** about double counting — the two regimes are disjoint by
construction, since a change is part-repeat precisely when it is not a multiple of the period.

**Which regime applies is decided by arithmetic and never by what was inserted.** Inserting a `C`
into a poly-A tract is classified as one repeat of slippage exactly as inserting an `A` is. The
composition is caught, but through §4.3's substitution term rather than through the part-repeat
branch. **At period 1 this catches roughly three of every four single-base insertions**, and
[`alignment.md`](alignment.md) §4.2 works through what it costs.

**A slip can land in more than one place.** In a pure repeat, adding a repeat anywhere gives the same
sequence and there is nothing to choose. In an interrupted repeat the placements give genuinely
different sequences, so the model enumerates them and averages with equal weight. **ng enumerates for
whole-repeat slips only and resizes a part-repeat change at the tract's end in a single placement**,
which is production's split and is stated here because otherwise a coder has to guess; it is a
simplification of the same class as the fixed part-repeat share below. **A slip that
cannot be reached from the allele at all — contracting away more repeats than exist — scores zero.**
That leaves the allele's distribution summing to less than one, which under-scores short alleles
relative to long ones. **The size depends entirely on that share and is not always small.** The
shortest tract the copy floors admit is four repeats, at hexamers
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §5.1.1), so the unreachable tail there is a
contraction of four repeats or more. At a slippage level of 2 in 100 and HipSTR's shipped one-step share
of 0.95, that tail is about **2 parts in a million**; at a one-step share of 0.5 — a stress value, not
a fitted one — it is about **2 parts in a thousand**, a thousandfold difference. *(An earlier version
called 0.5 "production's fallback decay". It is not: production's only coded 0.5 fallback is
`DEFAULT_G0_FALLBACK_P` (`d9e7b076:src/ssr/cohort/param_estimation.rs:167`),
the **genotype prior's** pseudocount decay, a different model. Production codes no fallback for the
stutter one-step share.)* **So it must be computed
and reported per candidate rather than assumed negligible**, and it is one more reason the step
chance is a fitted parameter and not a default. It is the same shape of defect that made Model C
collapse: a model that quietly loses mass on some candidates and not others is comparing them on
different scales.

**Slips beyond a cutoff score zero and the read falls to §4.5's outlier term.** Production applies
one constant, 10, to the *repeat* count on the whole-repeat branch and to the re-indexed *base-pair* count on the part-repeat branch
(`d9e7b076:src/ssr/cohort/param_estimation.rs:21`) — one number on two
scales. **ng carries two cutoffs, named for what they count**, because 10 repeats at a hexamer is 60 base
pairs and 10 base pairs is not the same claim.

**Their values, because §1.2 says a number with no named source is a defect in this document.**
Neither is fitted and neither has a source in the parameters fit, so both are **inherited from
production at 10 and declared inherited rather than measured** — `max_whole_repeat_slip = 10`
repeats, `max_part_repeat_slip = 10` base pairs. Production's own comment calls its 10 "a provisional
choice", so these are two named constants awaiting a measurement, not findings. **What should set
them is the mass they discard**, which the builder already computes per candidate for §12's fifth
test.

**Where the parameters come from.** All of them from the pre-pass, per read group per stratum
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §1.1): the level — how often a read slips at
all — supplies the four direction shares once split by the fitted direction ratio, and the fitted
fall-off supplies the two one-step shares. **Two of the seven are placeholders in production and must be
recorded as such rather than mistaken for fitted values**: the part-repeat share is a fixed 5% of
the whole-repeat share (`d9e7b076:src/ssr/cohort/read_model/hipstr.rs`), and the
whole-repeat and part-repeat one-step shares are tied to one number where HipSTR keeps them independent.
The follow-up that would replace the first — binning part-repeat reads separately, as HipSTR does —
is recorded in the model comparison's report (§4.1) and in [`alignment.md`](alignment.md) §5.2,
**not** in the parameters fit's own specification;
§10 gives the second a home.

**Licence.** HipSTR is GPL-2 and this project is not, so **the vendored tree is not a source to
implement from** — the rule [`locus_generation_ssr.md`](locus_generation_ssr.md) §3 already carries.
**The source is the manuscript HipSTR itself asks to be cited by** — Willems, Zielinski, Yuan,
Gordon, Gymrek and Erlich, *Genome-wide profiling of heritable and de novo STR variations*, **Nature
Methods 2017** (`nmeth.4267`), named in that project's own README. **Whether its text carries enough
to reimplement the distribution is not something this repository can establish**, so the operative
source for a coder is §4.2 above, which sets the distribution out in full precisely so that nobody
has cause to open that tree.

**Do not treat production's port as a cleared second source until someone establishes that it is
one.** `d9e7b076:src/ssr/cohort/read_model/hipstr.rs` implements this distribution
and §9's reuse map ports from it — but its own header says it *"mirrors
`HipSTR/src/stutter_model.cpp::log_stutter_pmf`"*, and a test is named for mirroring the HipSTR
formula. That wording may describe only what the code is equivalent to, and it may describe where the
code came from; nobody now remembers which. **Provenance is what a licence question turns on, so it
has to be settled rather than assumed** — and if it was written from the source, the port is a
rewrite from the paper rather than a copy forward. Either way the header should end up saying which.

*(For contrast, the alignment module's per-base-quality emissions and flank gap costs came from
Dindel — Albers et al. 2011 — and there is no ambiguity there, because **Dindel's source is not
vendored in this repository at all**, so the publication is the only place they could have come
from.)*

### 4.3 The substitution term

**Once the candidate has been stretched to the read's length, the only thing left to explain is
which letters differ.** That comparison is the alignment module's, not this one's
([`alignment.md`](alignment.md) §5.1): two equal-length sequences scored under one flat error rate,
`(1 − ε)` per matching base and `ε/3` per mismatching one, with gaps confined to a couple of bases at
either end.

**Each of the two factors answers one question and is unable to answer the other's, and that is
deliberate.** The stutter factor decides **how long** the read is: it has already stretched or
trimmed the candidate to the read's own length before the comparison starts. The substitution factor
then decides **which letters**, over two sequences that are the same length by construction — so
there is nothing left for it to insert or delete.

**The reason to keep them apart is that otherwise there would be two explanations for one
observation.** Suppose the substitution factor could also delete a few bases in the middle of a
tract. Then a read one repeat shorter than the candidate could be explained twice over: as a
polymerase slip, or as a deletion during sequencing. Both would fit, and **nothing in the data would
say which** — so raising the slippage rate and lowering the sequencing-indel rate would describe the
reads exactly as well as the reverse. The parameters fit measures those as two separate numbers
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §1.1), and it can only do that because each
one explains something the other cannot.

*(The alignment module enforces the same separation on its own side, for callers that hand it two
sequences of different lengths: a gap may only sit within a couple of bases of either end, which is
slop for a fuzzy extraction boundary rather than an allowance for real indels
([`alignment.md`](alignment.md) §5.1). **This composition never reaches that branch**, since the
stutter factor equalises the lengths first — which is exactly why that document warns the branch will
ship untested if nobody drives it deliberately.)*

**The error rate is the pre-pass's STR substitution rate for this read group and stratum, and it is
deliberately not the SNP path's.** The two are separate parameters that are never tied
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §1.1): each is the error parameter of its own
model, absorbing whatever that model cannot otherwise explain, and forcing one number to carry both
would make each model wrong in a way neither could report. Where a stratum barely slips the two
models describe nearly the same thing and the two rates must agree to within a quarter-Phred, which
is that document's §4.5 and is a test rather than an aspiration.

**This path uses the fitted rate and not the reads' own qualities, and the reason is not that the
qualities are missing — it is that they are the wrong quantity.** The evidence does carry a summed
per-read error on this path too, filled by the STR generator and recorded there as unconsumed
([`locus_generation_ssr.md`](locus_generation_ssr.md) §3). But **what it carries is a per-*read*
number — the chance that this read is wrong somewhere — and the substitution term needs a per-*base*
rate**, applied once for each of the tract's twenty or forty bases. Those are different quantities
and one does not stand in for the other: a read's error probability is roughly the sum of its bases',
so using it per base would overcharge by the tract's length.

**On the SNP/indel path the per-read number is exactly what is wanted**, because an observation there
is one allele and the question is whether the read shows the wrong one. Inside a tract the question
is per base. **That is the whole of the difference between §3.2's answer and this one**, and it is
why the two paths disagree without either being inconsistent.

Two further reasons point the same way. The fitted rate is measured **inside tracts**, where reported
base quality is systematically worse and therefore least trustworthy
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.1). And it is fitted per stratum, so it
already conditions on the one covariate that matters most here. §10 keeps the door open for a
per-base treatment if the evidence's shape ever changes.

### 4.4 Which stratum a candidate belongs to

**A read's chance of slipping is a property of the tract it was copied from, and that is the
candidate allele, not the reference.** So the stutter parameters are looked up by the **candidate's**
motif period and repeat count, and they therefore differ between the candidates at one locus. A
candidate of 6 repeats and one of 12 at the same tract are drawn from different strata and slip at
measurably different rates — slippage rises about 1.3-fold per repeat count over the measured range,
and at tomato dinucleotides reaches 15.0% at 12 to 15 repeats
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.3, §4).

Production already does this, by a linear function of the candidate's repeat count rather than a table
lookup (`d9e7b076:src/ssr/cohort/em.rs:385`). ng uses the table, because the table is
what the pre-pass emits.

**The consequence a coder must not miss: the stutter parameters cannot be hoisted out of the
candidate loop.** They are per `(read group, candidate)`, not per locus. What *can* be hoisted is the
lookup, which is a small table indexed by period and repeat count.

**A stratum whose numbers were borrowed rather than fitted is used exactly as a fitted one**, with no
branch and no down-weighting — a borrowed value is the best estimate available and treating it as
second-class would mean inventing a discount. **But the provenance travels**: the locus's output
carries the weakest provenance of any parameter that entered it, so a genotype resting on a direction
split borrowed from two repeat counts away is distinguishable in the run's output from one resting on
a fit. At the bottom of the repeat-count range most direction splits *will* be borrowed and that is
the pre-pass's design working: reaching enough slipped reads to fit one there takes about
310,000 loci for a direction split and about 880,000 for a fall-off, against tomato's 1.73 million in
total
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.5).

### 4.5 The third term on this path: reads nothing explains, and reads from someone else

**Some reads at a repeat tract are explained by no allele at all** — a read from a paralogous tract
elsewhere, a chimera, a somatic length in a long tract, a read whose delimiter anchored wrongly.
Without somewhere to put them, one such read drives every candidate genotype's likelihood to zero.
§2.1's third term is where they go: with weight `λ` a read is drawn from a junk distribution instead
of from the individual's alleles.

**Production sets `λ` to 0.01 and spreads it uniformly over `D`, the number of distinct sequences the
whole cohort showed at that locus** (`d9e7b076:src/ssr/cohort/em.rs:393`). **ng
inherited the 0.01 and declared it inherited**: it is not fitted, the parameters fit has no source
for it, and §1.2 requires that be said rather than left blank. *Since then the value has been set by
sweeps against genotype accuracy — 0.05 and 0.20 on 2026-09-03, **0.07 on 2026-10-18** — and is
still not fitted; `doc/devel/ng/research/str_outlier_share_plan.md` is the program to fit it.* **`D` is the defect.** A single sample showing two distinct sequences gets a junk floor of 0.005; a 63-accession
panel showing twenty gets 0.0005, ten times lower. So a sample's own genotype likelihood changes when
an unrelated sample is added to the run, which is not a property a per-sample likelihood may have.

**Be precise about how much it moves, because the honest answer is "less than it looks".** For a read
that no candidate explains, the junk term is the same under every genotype and cancels when the
caller normalises. It does not cancel for a read that the candidates explain *weakly* — one whose
emission is near the floor — where the floor sets how much that read's weak preference counts. And it
does not cancel at all in the **data likelihood**, which emission and QUAL read as an absolute number
compared between loci, so a locus called in a large cohort and the same locus called alone are scored
on different scales. **The size at genotyping is unmeasured** and open question 4 (§11) is how to
measure it.

**Decision: the junk distribution is a property of the locus, not of the cohort** (owner,
2026-08-19). It is **uniform over the tract lengths the stutter model's support reaches from any
candidate at this locus** — a count this model computes from the candidate set alone, without asking
what any sample showed. That keeps the read likelihood a per-sample function at every cohort size,
which goal 4 requires and which nothing else in this document breaks. *An earlier version left this
as a leaning while §6 and §9 already described it as decided; the inconsistency was the reviewer's
finding, and this is the side it is resolved on.* **Open question 4 (§11) survives as the size
measurement only** — how much production's cohort-wide denominator was actually moving.

#### 4.5.1 Contamination at a repeat tract — built, on by default, and measured

**A contaminating read at a tract is not junk: it shows a length that is a real allele in some
individual, and often a common one.** Today it has to be explained as slippage where the stutter
model can reach it — inflating the apparent slip rate — or fall to the outlier floor where it cannot.
The first is how a contaminated sample gets called heterozygous for its contaminant's allele, and it
is the same failure the SNP path's mixture exists to prevent (§3.6).

**No caller models it — not ng, not production, not HipSTR, not GangSTR** (checked: `contamin`
appears nowhere in GangSTR's source). **It is nonetheless not a new term**, only the third term with
its two ways of not coming from this sample kept apart:

```text
log Lg(g)  =  Σ_o  n_o · log[ (1 − λ − c) · Σ_a (k_a/P) · Lr(o | a)
                            +      λ      · uniform over the reachable lengths
                            +      c      · seed(o) ]

λ    the outlier weight — reads no allele explains (§4.5), unchanged
c    this read group's contamination fraction, from the pre-pass
seed the prior's own belief about which lengths this tract can be — the stratum's fitted
     length spectrum, normalised to a distribution over lengths
```

**Three components rather than two, and folding them together would be wrong.** A junk read can show
anything, so its distribution is flat and its term cancels between genotypes (§4.5); a contaminating
read shows a *plausible* length, so its distribution is peaked and its term does not cancel. Adding
`c` to `λ` and keeping one flat distribution would give the contaminant's reads the junk treatment,
which is what the model already does and what this section exists to stop. `1 − λ − c` is floored
positive; at the values in play — `λ` of 1 in 100 and `c` of 1 to 3 in 100 — it is nowhere near the
floor.

**Why the fraction may be carried over from ordinary sites.** How contaminated a sample is is a
property of its DNA and not of the locus, so the per-read-group estimate the pre-pass fits from the
census sites applies at a tract though no tract is in that census
([`parameter_prepass_cohort.md`](parameter_prepass_cohort.md) §2, §5). **One caveat, and it wants measuring rather than
assuming.** The fraction is a share of *reads*, and at a repeat tract a read has to earn its place
before it counts: it must carry both ends of the tract with a few bases of unique sequence on each
side. A read that runs out inside the tract says only *at least this long* (§5), and one that falls
entirely inside says nothing and is thrown away. **How often a read manages that depends on how long
the tract is** — so if the contaminating individual's allele is longer than this sample's, its reads
qualify less often and the contaminant is under-represented among the reads the model scores; if it
is shorter, over-represented. **The direction is clear in each case; what nobody has measured is
which case is commoner across a genome, or by how much.**

**Where the second half of the mixture comes from, and why it is harder here.** The mixture needs two
things: how *often* a read comes from the contaminant, which is the fraction above, and **what such a
read shows**. At an ordinary site the second one is three numbers — how often the contaminating
population carries the reference, a substitution, an insertion or deletion — and the parameters fit
measures them. **At a tract a contaminating read shows a tract length, so what is needed is a list of
how common each length is at this locus**, and no two tracts have the same list.

**Two requirements, and the obvious source meets only one.** The list has to be **specific to this
locus**, since the lengths in play differ at every tract; and it has to be **fixed before the
caller's loop starts**, because contamination is frozen and must not move from one pass to the next
(§3.6). The cohort's own fitted allele frequencies at the locus are the natural answer to the first
— they are precisely how common each length is in this panel — and they fail the second, because
they are what the caller rewrites on every pass.

**So the list comes from the genotype prior's starting shape**
([`population_diversity.md`](population_diversity.md) §4.2, which superseded
[`calling_priors.md`](calling_priors.md) §5.1 on 2026-08-26): the **length spectrum** the joint
repeat fit produced for this tract's stratum, indexed in whole repeat units either side of the
*reference* tract length. It is specific to the locus, because the reference length it is indexed
from is that locus's own; and it is fitted before calling starts rather than taken from the caller's
estimates, so it does not move
while the caller iterates. **Both requirements met, and neither by accident.**

**What is weaker here than at ordinary sites, and how much weaker.** At a SNP both halves of the
mixture are measured: the fraction, and the frequency of the allele the observation shows. At a tract
only the fraction is, and the seed stands in for the second half — so the term assumes the contaminant was
drawn from the same population as the cohort. **That assumption is bounded by `c` and it is not the
one `verifyBamID2` was built to remove.** An earlier version of this section cited that tool's
recorded failure — a true 10% contamination returned as 2.9% when the allele frequencies came from
the wrong population
([`parameter_prepass_joint_fit.md`](parameter_prepass_joint_fit.md) §3.4.2) — as though it applied
here. It does not: that failure is in *estimating* the fraction, which happens at ordinary sites by
the proper method and is already done by the time this term runs. What a wrong seed can spoil is only
the *application*, and its whole weight is `c`.

**So work through what a wrong seed actually does.** If the contaminant's lengths are unlike the
cohort's mode, its reads simply are not covered by the seed and fall to the outlier floor instead —
which is where they go today, so nothing is lost. If the seed puts mass on the mode and the sample's
own modal reads are partly attributed to the contaminant, at most `c` of their weight moves, and it
moves equally for every genotype that carries the mode. **The realistic failure is therefore small
and bounded, which is why this is on rather than off.**

**It costs one number inside a logarithm that is already being taken**, and it costs this path
nothing in exactness — the SNP mixture forces per-read qualities to collapse into one number per
observation (§1.4), and this path already uses a flat fitted rate per stratum, so it gives up nothing
it was using.

**Decision: on by default wherever the pre-pass emits a fraction above its floor, the same rule as
§3.6, and kept on unless a measurement shows it harming calls** (owner, 2026-08-19). **The reason is
that contamination is a property of the sample and not of the marker.** If a library carries another
individual's DNA, that DNA is at the repeat tracts as much as at the SNPs, and a caller that corrects
for it at one and not the other is treating one number as two. The weaker half of the mixture here is
the seed, not the fraction, and the paragraph above bounds what a wrong seed can cost.

**Built behind the model seam all the same**, so the measurement can be run against a build with it
off. §12's item 17 is that measurement and open question 7 (§11) says what would switch it off.

### 4.6 Two alleles of the same length

**ng stores an STR allele as the sequence the reads showed, not as a repeat count**, because two
alleles of the same length can differ by an interior substitution — an interrupted repeat — and a
count cannot tell them apart ([`locus_generation_ssr.md`](locus_generation_ssr.md) §3).

**The emission handles this correctly and needs no decision.** §4.2's stutter factor depends only on
the length change, so both same-length alleles get the same one; §4.3's substitution factor compares
the read's letters against each candidate's own letters, so a read carrying the interruption scores
higher against the interrupted allele and lower against the pure one, by `log(3(1−ε)/ε)` per
distinguishing base — at an error rate of 1 in 200, 6.4 nats or 28 Phred. **So the read likelihood
separates them and the genotype prior does not**: the prior's seed is indexed by repeat count, so
both alleles land on the same length class and the sibling document leaves how to divide that class
open as its own third question ([`calling_priors.md`](calling_priors.md) §5.2, which
[`population_diversity.md`](population_diversity.md) did not settle either). Nothing here needs to
wait for that answer.

**One thing does need care.** The placement enumeration of §4.2 is what makes an interrupted
candidate's slip land in several distinct sequences, and the interruption also changes how much the
tract slips at all — production carries a purity factor on the level for exactly that
(`d9e7b076:src/ssr/cohort/em.rs:387`). The pre-pass fits its strata over loci of mixed
purity and **emits no purity of its own** — `SsrSegment::purity_fraction()` is region typing's
measure, which that document uses to say when its rate comparison is valid, and §4.4's list of what
the walk emits does not contain it
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.5), so **the level a candidate gets is the
stratum's, unadjusted for that candidate's own purity**, and the adjustment production applies has no
fitted source here. Recorded as deferred (§10) rather than invented.

> **NOTE 2026-11-07.** Looking an interrupted segment's candidates up at the class of its longest
> pure run was built and measured, changed no genotypes beyond noise on tomato2 or HG002, and was
> not adopted ([`str_interrupted_tracts.md`](str_interrupted_tracts.md) §3). The fit now learns each
> class from pure segments only (§2 there), so the level an interrupted candidate gets is a pure
> segment's of its length.

### 4.7 What this model gives up at three reads, and at three hundred

**At 3 reads a locus** — tomato's depth — a tract of six repeats or more slips at 2.0%
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §5 — **that rate is HG002's, pooled over
periods; tomato's own has not been quoted here**), so **about one locus in seventeen shows a single
slipped read and the other sixteen show none.** The stutter parameters therefore barely move
a genotype at this depth: what decides it is the substitution term, the candidate set, and the prior.
That is worth knowing before anyone attributes a tomato result to the stutter model.

**At 300 reads a locus** the same tract shows about 6 slipped reads, and the stutter parameters are
what separates a genuine heterozygote whose two alleles differ by two repeats from a homozygote read
with two repeats of stutter. **This is where the model earns its keep, and it is also where the two
placeholders of §4.2 bite hardest**: at 300 reads a locus carries about 0.3 part-repeat reads at
production's fixed 5% share of a 2% level, so the part-repeat parameters remain thinly exercised
even at depth, while the whole-repeat ones are measured 6 reads at a time per locus and thousands of loci
at a time in the fit.

**Below the copy floors the model describes the data badly and says so.** Tracts under four repeats
are 19.9% of loci, produce 1.7% of all slippage, and **58.5% of even that is not a whole-repeat
change** — an ordinary small indel, which this model has nowhere to put
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §5). Those tracts are excluded from the STR
path upstream by the copy floors, and this section exists so that nobody lowers a floor without
knowing that the model on the other side of it is mostly describing the wrong thing.

### 4.8 A property this model should have and has never been tested for

**Where a tract does not slip, sending it down the STR path should cost time and not accuracy**
(owner, 2026-08-19). The two paths would then differ only in what they cost to run, and the choice of
which one a locus goes down would stop being a choice about how well it gets called. **Nothing has
tested that**, and the property is worth writing down because the things that would break it are
knowable in advance.

**One of the two halves is already required elsewhere.** Where a stratum barely slips, this path's
noise model *is* the SNP/indel path's, so their two substitution rates have to meet to within a
quarter-Phred or one of them is wrong — that is the parameters fit's own requirement, not an
aspiration ([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.5). If the rates agree and the
genotypes still do not, the difference is in the models rather than in the numbers.

**Four things could put the two paths apart at zero slippage, and the first is structural.**

- **One path charges error per base and the other per read.** The STR path scores the whole tract
  base by base, so a read differing at two bases of a 20-base tract pays `(ε/3)²`. The SNP/indel path
  charges a read one error probability however many bases it differs at, because its per-read number
  is the worst base quality across the locus (§3.1). At an error rate of 1 in 200 those are
  **1,970 times apart at two mismatches — 33 Phred — and 61 Phred at three**. **Neither is obviously
  the right one:** per base is the more faithful model, per read is the approximation that survives
  the merge's aggregation (§2.3). At one mismatch the two agree to within a Phred, which is why this
  has never shown up.
- **The outlier term has no counterpart on the SNP/indel path** (§2.2). It reweights every read by
  about 1 in 100, which mostly cancels between genotypes and does not exactly.
- **The candidate sets are built differently** — a rung ladder against the observed alleles — so the
  two paths need not even be choosing between the same genotypes.
- **The priors differ deliberately** and are not this document's to reconcile: the STR prior is
  centred on the cohort's modal length and the SNP/indel prior privileges the reference, for reasons
  [`calling_priors.md`](calling_priors.md) §5 argues at length. **So the property has to be stated
  about accuracy and not about agreement** — the two paths should call *correctly* at the same rate,
  not identically.

**Open question 8 (§11) carries it, and §12's item 18 is the measurement.**

---

## 5. Reads that saw only part of the locus

### 5.1 What a partial observation claims, and why it has been thrown away until now

A read that entered the locus and ran off its own end shows a prefix or a suffix of what the sample
carries. It does not say what the sample carries; it says the sample carries **at least** this.
Production discards these outright at repeat tracts, counting them and moving on
(`d9e7b076:src/ssr/pileup/locus_tally.rs:91`). **HipSTR does not** — its own
documentation says a read that does not fully extend across the repeat still gives a lower bound and
that HipSTR uses it. So the censored term below has a precedent in a working caller, and what is new
here is carrying it on the generic path as well. ng's locus generators keep them,
and [`locus_generation_ssr.md`](locus_generation_ssr.md) §3 calls that *"the one place this path is
new rather than a port"* — and then hands the modelling here: *"whether and how a likelihood uses a
lower bound — the censored term — is the caller's to design"*.

**This document designs it and turns it on.** Two reasons. The evidence is not small: on chromosome 1
of one tomato accession the generator recorded 7,085 such observations (`SRR7279503`; what share of
all observations that is has not been measured, and whoever builds this should measure it first).
And it is the only route to alleles longer than a read, which is otherwise a whole class of variation
this caller cannot see.

**The danger is precise and must be designed against: a partial scored as though it were complete
mis-scores as a *short* allele**, because its bases are a prefix of the truth. That is why
`complete_observations()` exists as a deliberate guard on the evidence type
([`locus_generation/mod.rs`](../../../../src/locus_generation/mod.rs)) and why the sections below
are careful that a lower bound produces a likelihood that is **never smaller** than the complete
read's on the same bases — which is what stops it from reading as evidence *for* a short allele.

> **That safety property is not the same as "less discriminating", and an earlier version of this
> section conflated the two** *(corrected 2026-08-25, owner, after §5.2's form was built and
> measured)*. A lower bound can separate two candidates **further** than a complete read does; §5.2
> now says when and by how much. What it can never do is score below the complete read, and that is
> the property this paragraph is about.

### 5.2 Scoring a read that ran out inside a tract

**This section says how to put a number on *at least this long*.** §4.2's stutter distribution
answers a question a partial read cannot ask: *how probable is it that this allele produced a tract
of exactly this length?* A read that ran out gives no exact length. What it gives is a floor — the
tract is at least as long as the stretch the read got through — so the question becomes **how
probable is it that this allele produced a tract of at least that length**, and the answer is the
stutter distribution added up over every length at or above the floor.

**That sum is closed-form and finite**, because §4.2's two cutoffs bound the distribution's support,
so nothing is approximated by taking it. The only approximation in this section is a separate one and
the last part of this section says what it costs.

A partial observation shows `ℓ` base pairs of tract and stops. Under §4.2, for a candidate `a` of
length `L`:

```text
Lr(partial of length ℓ | a)  =  Σ            P_stutter(Δ | a) · subst( the ℓ bases | first ℓ bases of a stretched by Δ )
                                Δ : L + Δ ≥ ℓ
```

**In words: sum the stutter distribution over every length change that would still leave the tract at
least as long as what the read saw, weighting each by how well the letters matched.**

> **Amended (2026-10-21): an allele that deletes flank bases on the side the read runs towards** is
> compared as its stretched spelling **followed by the flank it leaves there**, the condition becomes
> `(L + Δ) + |flank left| ≥ ℓ`, and the sum is always taken in full
> ([`str_edge_deletion_alleles.md`](str_edge_deletion_alleles.md) §5.6). Without it a partial read
> that ran into that flank was priced as slippage, and homozygous edge deletions were called
> heterozygous. Every other candidate keeps the formula above.

> **Changed (2026-10-12): "the first ℓ bases" holds for a read that held the left flank only.** A
> read that held the right flank shows the **end** of its carrier's tract, and is compared with the
> last `ℓ` bases of `a` stretched by `Δ`. Everything above is applied to the mirror image: the
> read, the candidate and the motif written back to front, so a part-repeat change is resized at
> the tract's start rather than its end, and a whole-repeat slip is placed in each run as found
> from the right. The motif written back to front is the copy the candidate **ends** on, reversed:
> for a candidate of whole copies that is the motif reversed, but `CACACAC` under `CA` ends on
> `AC`, so its mirror image is in phase with `CA` (added in review, 2026-10-12). The side is read
> off the read's witness — flush with the left border only, or with the right border only. **A
> witness covering the whole tract cannot say**: the read ran past the far border from one side or
> the other, and two such reads of the same bases are one observation (`locus_generation_ssr.md`
> §3). Such a read is scored from both sides, each weighted one half. A witness touching neither
> border is not a read the generator makes; it means the tract length is not the one the witness
> was laid on, and the row stops rather than score it.
>
> **Changed again (2026-10-12, when the STR-bundle branch was merged): a whole-tract witness's side
> is recorded.** From psp format 2.1 the generator writes down the flank a read held wherever its
> witness covers the whole locus (`SequenceObservation::held_flank`), at segments as at STR
> bundles, so such a read is scored from that flank alone; the witness still decides wherever it
> touches one border only. The one-half-each mixture is kept for a psp written before 2.1, which
> carries no side. The row decides the side (`HeldFlank::of_witness`) and hands the emission a
> definite one; at a bundle the same mirror image is taken run by run (`str_bundle_loci.md` §7.6),
> and a bundle of one run scores a read from either flank as a segment does.
>
> *Why.* Until this change every partial read was compared with the start of the candidate. A
> `CA` tract read from the right showing `ACACA` was compared with `CACAC` — five mismatches,
> about 4 in 10¹⁸ against every candidate — so the read fell to the outlier term. On one
> simulated sample (PCR, 30×), 14,175 of 22,661 right-flank partial reads at segments were compared
> out of phase: none at period 1, half at period 2, three in four at periods 4 to 6. That was 27 in
> 100 of all partial observations at segments. Found in review on the STR-bundle branch
> (`str_bundles_partial_reads_2026-10-12.md`, M4); the before-and-after measurement is in
> `reports/implementations/str_partial_read_phase_2026-10-12.md`.

**The factorised form, which is what to implement.** For a pure repeat every reachable stretching
agrees on the first `ℓ` bases, because stretching appends or trims at the tract's end, so the
substitution factor comes out of the sum:

```text
Lr(partial of length ℓ | a)  ≈  subst( the ℓ bases | first ℓ bases of a's own tiling )
                                 ×  P( tract length ≥ ℓ | a )
```

**and the tail probability is a closed form**, because a geometric's tail is a geometric. Writing
`n₀` for the smallest whole-repeat count satisfying `L + n₀·p ≥ ℓ` and `e₀` for the smallest
part-repeat index satisfying the same:

```text
P( length ≥ ℓ | a )  =  Σ over the whole-repeat terms from n₀ upward, capped at the repeat cutoff
                      + Σ over the part-repeat terms from e₀ upward, capped at the base-pair cutoff
```

Both sums are finite, because §4.2's cutoffs truncate the support, so **the tail is an exact finite
sum and not an approximation at all.** Only the factorisation is approximate.

**The size of the factorisation, and when to pay for the exact form.** It is exact for a pure tract.
For an interrupted candidate the placements give different first-`ℓ` bases, and the error is bounded
by the spread of the substitution factor across placements — at most `log(3(1−ε)/ε)` per
distinguishing base inside the witnessed prefix, the same 6.4 nats §4.6 quotes at an error rate of 1
in 200. **So: use the factorised form on pure candidates and the exact sum on interrupted ones.** The
exact sum costs one substitution evaluation per reachable length change, which is at most the repeat
cutoff plus the base-pair cutoff, and interrupted candidates are the minority.

**Three properties this form has and a coder should check they still hold after any change.**

1. **A partial never scores *below* the complete observation of the same bases.** Its tail contains
   the complete read's own term and every longer stretching besides, so it can only be larger — and
   where the read's length admits one stretching alone the two meet exactly. **This is the safety
   property §5.1 needs**: a lower bound can never be mistaken for evidence of a short allele.
2. **A partial that could have come from every candidate contributes the same to every genotype and
   drops out**, which is what should happen to a read that saw too little to say anything.
3. **Among candidates the read *outgrew* — both shorter than the stretch it got through — a partial
   and a complete observation separate them by very nearly the same amount.** Above the read's own
   length the geometric is memoryless, so the tail is proportional to the point probability and the
   two log-likelihood ratios cancel down to one number. What breaks the exact equality is the
   part-repeat branch, whose re-indexing does not line its terms up with the whole-repeat ones:
   measured over two parameter rows, three read lengths and six candidate pairs, the two separations
   differ by at most **0.043 nats against a separation of 3.149** — 1.4 parts in a hundred — and the
   partial is the larger at that cell.

> **What this section used to claim, and why it is wrong** *(corrected 2026-08-25, owner; found by
> measuring it at plan step G1)*. It said *"a partial is always less discriminating than a complete
> observation of the same bases, because a tail probability varies less between candidates than a
> point probability does"*. **That is false whenever the two candidates straddle the stretch the read
> got through**, and the failure is structural rather than a matter of parameters.
>
> Take a read that got through ten bases of tract, against a candidate holding eight bases and one
> holding twelve. Under the twelve-base candidate the partial needs **nothing to have happened at
> all** — the tract is at least ten because it is twelve — so it collects the same-length share,
> which is most of the distribution. Under the eight-base one it needs an expansion, which is rare.
> The complete read of those same ten bases needs a one-repeat change either way, and those two
> shares differ only by the fitted direction ratio. Measured at motif `CA`, an error rate of 1 in
> 1,000 and a slippage level of 2 in 100 split 83:17 toward contraction: the **partial separates the
> two candidates by 5.661 nats, the complete read by 1.586**.
>
> **The theorem the old sentence was reaching for is the data-processing inequality, which bounds
> *expected* discrimination** — the average over reads the model would produce. The old sentence
> stated the pointwise version of an averaged result, and the pointwise version does not hold.
>
> **This is real information rather than a defect**: a lower bound rules out everything below it,
> which is exactly the evidence §5.1 turned these reads on to collect. Both facts are asserted by
> tests in `calling/likelihood/ssr_emission.rs` rather than left in prose here, so neither can go
> stale silently.

### 5.3 Scoring a read that saw only part of an ordinary locus

A partial observation here covers **a set of positions** inside the locus span and nothing outside
it. Its bases cannot be compared against a whole-span allele — that comparison would report a read
agreeing with the reference over everything it saw as non-reference, which is the trap the evidence
type's own documentation names.

> **A set of runs, not one run, and this section used to say the singular throughout** *(corrected
> 2026-08-24, owner; found while the read likelihood's Milestone A was built against it)*. The
> generic fold mints witnesses **with holes in them**, so `WitnessedLocusPositions`
> ([`witness.rs`](../../../../src/locus_generation/witness.rs)) is a *set* of half-open runs and
> not an offset and a length — its own documentation says two numbers "can only describe a hole by
> swallowing it".
>
> **One consequence a coder must not miss, and one this paragraph drew and was wrong about.**
>
> The one that holds: **the two axes are not interchangeable**. The witness counts *locus
> positions* while the observation's bases are what the read showed over them, so the two lengths
> differ by the net indel the read carried — a read carrying a two-base insertion and a two-base
> deletion inside the stretch comes back with as many bases as positions and is still not a
> positional match for any of them (`PartialObservation::bases`). **The witness may never index the
> bases.**
>
> **The one that does not: there is no gather, and scoring needs no buffer** *(corrected
> 2026-08-24 at D1, which was built against this paragraph and found it had no work to do)*. This
> said the restricted projection could not be a subslice of the allele's bases and so needed a
> buffer sized by the widest witness, which
> [`calling_read_likelihoods.md`](../impl_plan/calling_read_likelihoods.md) D1 owed a home. **It
> follows from reading the rule below as a positional restriction, and it is not one.** An allele
> is the whole locus *as a carrier has it*, so a read from a carrier shows the start or the end of
> that carrier's own sequence, and the comparison is against the allele's **prefix** or **suffix** —
> nothing is assembled. `WitnessedLocusPositions`' own `is_flush_left`/`is_flush_right` are
> documented as exactly those two constraints, which is the shape the rule really has. What a
> witness with a hole costs is not a gather but an unknown *split point*: the read's bases divide
> into a prefix and a suffix somewhere the hole swallowed, so the test is that some split works.
>
> The aggregation argument below is unaffected: a *set* of runs is part of the observation's
> identity exactly as a single run would be, so every read pooled into one observation witnessed the
> same positions and gets the same verdict.

**The rule: an allele is compatible with a partial observation when the sequence a carrier of that
allele has, read from the border the read is anchored at, starts with the read's bases.** A carrier's
sequence does not stop at the locus's border. After the allele comes the reference beyond the locus,
because every allele replaces the same reference span and leaves what follows it alone. So:

- **a read flush to the left border** is compared against **the allele followed by the reference to
  the right of the locus**, and its bases must be a prefix of that;
- **a read flush to the right border** is compared against **the reference to the left of the locus
  followed by the allele**, and its bases must be a suffix of that;
- **a read that witnessed both borders**, as one run or as two, is compared against the allele alone,
  as before. It crossed both borders, so whatever it showed inside the locus lies between the two
  flanks it matched, and no flank base can be among its bases.

  > *Made true 2026-10-06.* On the generic path a border is the record's own first or last
  > position, and until then an indel's record covered only its left-most placement. Inside a
  > repeat a reference read could reach that border and stop partway along the repeat, where a
  > carrier shows the same bases, and still be compared as complete. On GIAB HG002 at 300× that
  > made five homozygous indels heterozygous. The record now reaches the indel's right-most
  > placement (`locus_generation_pileup.md` §4), so a read that crossed it has crossed the whole
  > stretch the indel can slide along.

**A read the mapper laid straight across a longer allele is compared as a read flush to one border
(2026-10-06).** A read that ends a few bases into an inserted copy cannot be placed with a gap, so
the mapper aligns it across the reference and the start of the copy comes out as substitutions. It
covers every position of the locus, so it arrives complete, as an allele of its own that no
haplotype carries. At GIAB HG003 chr15:96140584, 34 reads showed exactly the first 46 bases of a
24-base insertion that 107 reads carried whole, and the homozygous insertion was called `1/2`. So
before candidate selection, an alternative allele **at least as long as the reference** (substitutions
alone, or an insertion shorter than the other allele's) whose bases are exactly the start of another allele followed by the reference past the
locus, or exactly its end preceded by the reference before it, has its complete reads turned into
partial ones covering the whole locus and marked with that border
(`PartialObservation::sequence_may_run_on_past`; `reread_spellings_cut_short` in `run/records.rs`).
They are then compared exactly as a read flush to that border is, above. Four guards: the longer
allele needs at least as many complete reads across the cohort; the two must differ in length by
two bases or more, because a one-base shift inside a homopolymer is invisible, so a real SNP just
before one spells the start of a one-base insertion (without this guard, a SNP GATK calls in 52 of
63 tomato accessions, SL4.0ch12:18047655, was re-read); the reference is never re-read; and a
substitution spelling that is the longer allele without its insertion, with at least half its
reads, is a haplotype of its own (added 2026-10-30, below).
The length rule is not optional: a deletion's allele is a prefix of the reference's whenever it
removes the locus's last bases, and without it 20 true deletions at 300× were lost. A spelling
longer than the reference is re-read only against a longer allele: it is a read that began inside
an inserted copy, which the mapper fitted with fewer inserted bases (GIAB HG002 chr1:243535155,
37 reads spelling a 19-base insertion as 7 bases, exactly the last 56 bases of the 68-base allele;
the homozygous insertion was called `1/2`). Admitting these changed only that site on GIAB, fixed
at 10×, 30× and 300× (missed / false 201 / 309 → 200 / 308, 50 / 165 → 49 / 164, 41 / 43 → 40 /
42), and 49 of 225,894 tomato records, neutral against GATK there (an allele GATK also calls 2,500
→ 2,498 sample genotypes, one it does not 3,897 → 3,913).

Measured on the three GIAB samples, each over its own 100 regions (missed / false calls, vcfeval
against v4.2.1): 5× 746 / 315 unchanged; 10× 202 / 310 → 201 / 309; 30× 54 / 168 → 50 / 165; 300×
44 / 45 → 41 / 43. Every site that changed was fixed, none broken; the report's three sites
(HG003 chr15:96140584, HG004 chr9:11024723 and chr15:65223392) are all among them. On 63 tomato accessions at about 3× it
changes 23 of 225,917 records; at those loci, against GATK HaplotypeCaller run on the same CRAMs
(vcfeval per sample, an allele in either zygosity counting as agreement), 87 variant genotypes GATK
does not call are removed and 62 it does call are lost, some of the latter at sites where neither
build writes a record within 150 bases, i.e. vcfeval matching a neighbouring haplotype differently.

**A substitution spelling the longer allele also carries is a haplotype, not a read cut short
(2026-10-30).** A read cut short at the right border spells the start of the longer allele laid
over the reference, so from the first base where it departs from the reference it shows the
inserted copy, while the longer allele ends with the reference there. A read of a haplotype that
carries the longer allele's substitutions but not its insertion departs at those substitutions,
and the longer allele, carrying them after its insertion, ends with exactly that stretch. At GIAB
HG002 chr22:37788634 a heterozygous `AACA` insertion and a homozygous `G>A` 12 bases on share one
13-base record; the 16 reads of the substitution alone spell exactly the first 13 bases of the 18
carrying both, were re-read as those cut short, and the heterozygote was called `1/1` (DeepVariant:
23 and 17 reads). At chr22:17595058 (`GTTTTT` beside `GTTTTTTT`) the same re-read was held off only
by the read-count guard, 19 to 18.

The sequences cannot settle it alone: at a homozygote carrying both changes, reads cut short spell
exactly what the substitution alone would. The reads' number can. Reads cut short are the carriers
whose read stopped inside the insertion's reach, a minority (34 against 107 at HG003
chr15:96140584, the case the rule was written for), while one heterozygote's two haplotypes bring
about as many each. So a spelling as long as the reference, against an allele longer than it, is
not re-read when the longer allele ends with the spelling from its first departure from the
reference on (at the left border: starts with it through its last departure) **and** the spelling
has at least half as many complete reads (`is_the_longer_allele_without_its_insertion`). Read by
read the two are distinct — a read of the substitution haplotype carries on along the reference
past the border, where one cut short has stopped — but the walk does not store how far a read ran
past a record. Two cases stay unresolved: a substitution haplotype with fewer than half the longer
allele's reads (sampling at low depth), and one whose substitution lies before the insertion inside
a run the insertion extends, which is a read cut short base for base.

Measured on HG002 chr22 against v4.2.1 with hap.py, every build calling from the same stored
evidence (missed / false indels): 30× 170 / 76 → 169 / 73, SNPs unchanged; 5× 1,885 / 505 →
1,884 / 503, one homozygous SNP lost (chr22:23873331, two reads on each haplotype, where the
genotype prior picks `0/1` over the `1/2` the reads favour). On 29 tomato accessions at about 3×
over SL4.0ch01:1–10 Mb it changes 20 of 207,606 records; read by hand against GATK's joint calls,
about 9 sample genotypes move towards GATK and about 4 away, the losses where a substitution
extends a homopolymer the insertion also lengthens and single reads pass the half-the-reads test.

**A spelling one base apart is re-read where its reads lie on the cut side (2026-12-20).** The
guard above left every one-base case alone, and with it the reads of a one-base indel cut short
beside a homopolymer, which the caller then counted as a second allele (GIAB HG002
chr1:208,493,696: a homozygous one-base deletion after six `T`, three reads cut short spelling a
substitution). The sequences cannot tell the two apart; where the reads lie can. A read cut short
stops within a few bases of the indel, so nearly all of it lies on one side of the locus; reads of
a real SNP lie on both sides about equally. A one-base spelling is re-read when it has fewer than
half the other allele's complete reads across the cohort and, **in the sample**, at least three in
four of its complete reads lie on the side a read cut short lies on (one, two and three reads must
all lie there). The second condition is judged sample by sample, so a carrier of a real SNP keeps
its reads while another sample's cut-short reads are re-read. It uses the count the walk already
stores for the read-position penalty (reads with at least half their length left of the locus),
which is coarser than "stops within a few bases". The three-in-four allowance comes from that
site, where a fourth read has four mismatches of its own; it is not fitted.

Measured on chr16 and chr19 to 22 of HG002 and HG06807 (bwa-mem2, each against its assembly
truth, `doc/devel/reports/day_2026-12-19_indels.md` §6), change in false / missed indel records:
30× −18 / −21 and −24 / −36; 10× −24 / −24 and −19 / −26; SNP records change by at most 6. Two
deep human samples; not measured on a cohort or below 10×. With one or two reads the condition is
met by half and a quarter of real SNPs' read sets by chance, which the half-the-reads condition
limits only where the other allele has reads. `PVC_INDEL_READ_END=off` restores the guard for
every one-base case, for a comparison run.

**Since 2026-12-22 most reads cut short past an indel are changed before they are counted, and
this rule meets the rest.** The read-level indel rule ([`indel_read_end.md`](indel_read_end.md))
re-reads each read end, while a sample's reads are collected, against the indels other reads of
that sample write with a gap, and rewrites or soft-clips it. The reads that reach this rule as a
spelling cut short are those it left alone, chiefly the reads of a sample in which no read writes
the indel. With the read-level rule on, a spelling two bases or more apart is also re-read sample by
sample, by the three-in-four test above, and no longer in every sample; `indel_read_end.md` §5
gives the reason and the table of what each value of `PVC_INDEL_READ_END` turns on.

**The flank matters only when the read showed more bases than the allele has.** While the read's
bases fit inside the allele, the extended comparison and the comparison against the allele alone
give the same answer. So the reference beyond the locus has to be read only for a locus that has
such a read. At most it is as many bases as the longest such read showed beyond the shortest allele,
which is bounded by the widest locus the merge builds.

> **What this rule used to say, and what it cost** *(corrected 2026-10-03, owner; found by a user
> tracing GIAB false negatives)*. It compared the read's bases against the allele alone: *"the
> allele's projection, restricted to the positions the read witnessed, equals the read's bases"*.
> **That is wrong for every allele shorter than what the read showed, and a deletion's allele is
> usually its single anchor base.**
>
> Take the deletion `CTTACAT → C` at chr1:21,684,679. The sequence after it is `TTAAG…`. A read from
> the deletion's carrier that ends three bases after the anchor shows `CTTA`. A mapper does not open
> a six-base gap to place three bases. It aligns the read straight across, where `CTTA` matches the
> reference without a single mismatch, so the read reaches the locus as a partial flush left with
> bases `CTTA`. Against the reference allele `CTTACAT`, `CTTA` is a prefix, so it is compatible.
> Against the deletion's allele `C` it is not, since `CTTA` cannot be a prefix of one base. **So a
> read from the deletion counted as evidence for the reference.** Under the homozygous-deletion
> genotype it was charged as a sequencing error, about 6 log-likelihood units at base quality 30,
> against the 0.7 units the heterozygous genotype pays for it.
>
> Each complete read carrying the deletion favours the homozygous genotype by only 0.7 units, so
> about one such partial for every nine complete deletion reads is enough to tip the call to
> heterozygous. GIAB HG002 at 300× has 27 of them at this locus, against 232 complete deletion reads
> and no complete reference read. It was called `0/1` with GQ 99. At chr1:106,818,720
> (`GACTTAAA → G`) the deleted bases repeat in the right flank, so a read from the deletion stays
> mismatch-free for seven bases. 32 of them gave `0/1`, GQ 99, against 219 complete deletion reads.
> Under the extended comparison, `CTTA` is a prefix of both `CTTACAT` and `C` followed by `TTAAG…`,
> so it says nothing. A read that showed `CTTAA` is now evidence *for* the deletion, which is what it
> is.
>
> The error grows with depth, because the number of such reads grows with it, while the cost of
> each stays the same. At one sample and three reads a position, a locus rarely has enough of them
> to move a call. At several hundred, it routinely does.

Then, for genotype `g`:

```text
term(o | g)  =  Σ  ( k_a / P )   over the alleles a in g that are compatible with o
```

and if no allele in `g` is compatible, the observation is charged as an error exactly as in §3.3,
with `m = 1`, because a multi-position difference has no finite set of wrong outcomes to divide by.

> **AMENDED 2026-10-31 (owner), with §3.3: a partial is scored as the average over the genotype's
> copies too.** With `c` of the `P` copies compatible, `term(o | g) = (c/P)·(1 − ε) + (1 − c/P)·ε`,
> `ε` capped at a half and charged with `m = 1`. A partial compatible with every copy now adds
> `ln(1 − ε)` a read rather than nothing — the same under every genotype it fits, so it still
> separates none of them.

**That charge keeps §3.2's scale even where §3.5's 2026-10-21 amendment drops it for a complete
read.** Deciding that a fragment differs from a carried allele by one indel and nothing else would
mean aligning the fragment against the allele, and the partial rule deliberately compares bytes at
witnessed positions instead. The measured cost of leaving it is none: with complete reads alone
exempted, every generic indel the scale had cost on three GIAB samples came back (§3.5).

**This is exactly aggregable**, which is why it is the rule chosen: the witnessed positions are
already part of an observation's identity
([`locus_generation/mod.rs`](../../../../src/locus_generation/mod.rs) — `read_witness` carries
them, as a canonical set of runs), so every read pooled into one observation witnessed the same
positions and gets the same compatibility verdict.

**What it gives up.** A partial that is compatible with two of the genotype's alleles contributes
`(k_a + k_b)/P`, which is 1 for a diploid heterozygote — no information, correctly. A read that
witnessed one base of a ten-base deletion says almost nothing and is scored as saying almost nothing.
A read that ran past where the deletion's allele ends, into the reference beyond it, is evidence for
the deletion and is scored as such.
**The model gains nothing at ordinary sites, where nearly every read spans the single position, and
gains at exactly the loci where reads run out: long deletions and wide overlapping-variant groups.**

### 5.4 Where partial reads exist at all, and what that means for the merge

**Two separate things get confused here**, so they are separated first. **Scoring partial reads at a
locus the merge already built** is what §5.2 and §5.3 specify. **Letting partial reads rescue a locus
the merge would otherwise discard** is a change to the merge's own rule, and §5.4.2 concludes it
should not be made on the generic path.

**Correction, 2026-08-21: an earlier version of this section said the first of those "needs nothing
from any other component: the evidence is there". It is not there.** The merge's collation drops
every observation whose witness is not `Complete` before projecting it onto an allele
([`cohort_merge/build.rs:1351`](../../../../src/run/cohort_merge/build.rs)), and its projection
panics rather than pad one ([`:323`](../../../../src/run/cohort_merge/build.rs)). So a cohort
observation as built carries no partial reads at all, and §5.2 and §5.3 have nothing to read.
**This is a second requirement on the merge, alongside the read-group one of §2.3, and §7's table
carries it:** a partial observation must survive collation, keyed by the stretch it witnessed, and
projected over that stretch rather than the whole locus span. It changes no locus's existence — that
is §5.4.2's separate question, still answered *no* — only what evidence a built locus hands on.
**Where it bites hardest is the repeat path**, where §5.4.1's bottom row shows over half the reads at
a 60-base tract are partial and an allele longer than a read can only ever be witnessed partially.

#### 5.4.1 A read is partial only where the locus is wide on the reference

**The witness is measured in the locus's reference positions**
([`witness.rs`](../../../../src/locus_generation/witness.rs)), and that single fact decides which
variant classes have partial reads at all. For reads of length `L` over a locus covering `W`
reference bases, with read starts uniform, the share of overlapping reads that are partial is
`(2W − 2)/(L + W − 1)`. At 150-base reads:

| locus reference width | share of overlapping reads that are partial |
|---:|---:|
| 1 | **none** |
| 10 | 11 in 100 |
| 30 | 32 in 100 |
| 50 — the widest generic locus ng builds | 49 in 100 |
| 100 — the widest repeat tract the segmentation admits | 80 in 100 |

**So on the SNP/indel path partial reads barely exist, and where they exist they are mostly
reference reads.** Three consequences, and each follows from the table rather than from judgement:

- **A single-base substitution has none.** Its locus is one reference base wide.
- **An insertion has none either, and that is not obvious.** An insertion's reference span is its
  anchor base, however long the inserted sequence
  ([`cohort_merge.md`](cohort_merge.md) §3.1) — width stays 1, so every read covering the anchor is
  complete. *(A read that ran out inside a long inserted sequence is a different problem — a
  truncated allele sequence, not a partial witness — and it belongs to read preparation, not here.)*

  > *Out of date.* Since 2026-09-11 an insertion's record covers `inserted_len + 1` positions, and
  > since 2026-10-06 it reaches the first base past the insertion's right-most placement in a
  > repeat (`locus_generation_pileup.md` §4). So an insertion does have partial reads now: reads that
  > stop before the far side of the record, which is the ground they needed to cross to tell the
  > insertion from the reference.
- **A deletion has them, and they come from both alleles.** A read whose alignment carries the
  deletion crosses every deleted reference position without spending a single read base. So it
  reaches the far side of the locus far more cheaply than a reference read does, and it is complete.
  **But a read from the deletion's carrier that ends a few bases past the anchor carries no deletion
  in its alignment**: the mapper aligns it straight across, because a gap costs more than the few
  bases it would place. That read is partial, and its bases past the anchor are the reference
  *beyond* the deletion. So the partial reads at a deletion are a mix of reference reads and
  deletion reads that the mapper could not place. Telling them apart is what §5.3's comparison
  against the allele followed by the flank is for.
  
  > *Corrected 2026-10-03 (owner).* This bullet used to say the partial reads at a deletion "carry
  > the reference allele preferentially", and §5.3's comparison against the allele alone was
  > consistent with that belief. On GIAB HG002 at 300× it turned homozygous deletions into
  > heterozygous calls (§5.3).

**The repeat path is where the table's bottom row lives, and it is the opposite case.** A tract's
locus is as wide as the tract — up to 100 bases — so over half of the overlapping reads are partial
at a 60-base tract, and **an allele longer than a read can only ever be witnessed partially.** That
is not a corner: it is the whole class of expanded repeats.

#### 5.4.2 So the merge's rule stays as it is on the generic path

The merge decides whether to build a locus at all by asking whether some single sample showed enough
reads disagreeing with the reference, and it excludes partial reads from both halves of that question
— because comparing a partial's shorter bases against the whole locus's reference bases would call a
faithful partial non-reference
([`locus_generation/mod.rs`](../../../../src/locus_generation/mod.rs), `non_reference_reads`).

**An earlier version of this section recommended changing that, and §5.4.1 says why it was wrong.**
The classes where the rule could lose a real variant for want of partial evidence are the classes
that have no partial reads (substitutions, insertions) or whose partial reads carry the reference
(deletions). **The rule is a cost bet and it is a good one** — on one 100 kb tomato interval,
assembling the surviving loci cost 170 ms of a 425 ms single-threaded merge
([`cohort_merge.md`](cohort_merge.md) §4.3) — and nothing in §5.4.1 argues for paying more of it.

**The filter applies to repeat tracts too** (owner, 2026-08-19): a catalogue tract no sample varied
at is discarded like any other locus, and being in the catalogue buys it nothing. **One line of the
rule has to change for that to mean what it says, and only on this path.**

A read that runs off its own end inside a tract stays `Partial` even when its witnessed run covers
every position of the locus — the saturation is a placement convention and not a claim to have seen
the whole tract, which
[`witness.rs`](../../../../src/locus_generation/witness.rs) states outright: *"a reach that
saturates says the read ran out"*. **So a sample carrying an allele too long for a read to span shows
no complete observation at all**, and the filter, which counts complete observations only, reads that
as *nothing varied here*. **Not varying and carrying an allele too long to measure would be the same
answer**, and the second is precisely the class §5's censored term exists to reach.

**The repair is the restricted comparison §5.3 already needs:** count a partial as non-reference when
its bases differ from the reference **over the stretch it witnessed**, and count it in the
denominator on the same terms, so the rule's two halves keep counting the same reads. The witness
carries the offset and the length, so nothing new has to be computed. It changes no verdict at a
tract any sample spans, because a spanning sample reaches the bar on its complete reads alone; it
changes the verdict only where every read carrying the allele ran out, which is the one case at
issue.

---

## 6. What varies per locus, what does not, and what happens at one sample and at a thousand

**As specified here, nothing in this model varies with the cohort, and that is a property to defend
rather than an accident.** The read likelihood is a per-sample question — *given this sample's
genotype, how probable are this sample's reads* — and every parameter it reads is fitted per read
group, per sample, or per stratum. Adding a sample to a run must not change any other sample's
likelihood. **§6.1's second tier is the one thing that would break it**, and that is why it is set
out rather than left to be discovered.

| what | grain | changes with the locus? | changes with the cohort? |
|---|---|---|---|
| per-read-group error rate and its calibration scale | read group | no | no |
| slippage level, direction split, fall-off, STR substitution rate | read group × stratum | **yes** — through the candidate's stratum (§4.4) | no — **as this document specifies them**, and the first three are a live candidate for per-locus re-estimation, which would change that answer (§6.1) |
| the contamination **fraction** | read group | no | fitted from the cohort, then **frozen**; absent at one sample |
| the contaminating population's frequency for the allele an observation shows, `q(o)` | **locus × sequencing batch** | **yes** | **yes** — it is the loop's own estimate, re-read every iteration (§3.6, corrected 2026-08-24). *This row said "frozen" alongside the fraction until the read likelihood's A2 was built against it.* |
| the allele table and the candidate set | locus | yes | yes — the merge unifies across samples |
| the outlier term's spread | — | should be per locus | **is per cohort today, and §4.5 is why that is wrong** |

### 6.1 What must stay frozen, what the EM loop may re-estimate, and what it re-estimates elsewhere

**Three tiers, and only the middle one is open.**

**Tier one — frozen for the whole run, and this document requires it.** The per-read-group error rate
and its calibration scale, the STR substitution rate, and the contamination **fraction**. *(Corrected
2026-08-24 at the read likelihood's A2: this said "the contamination fraction and the contaminating
population's frequencies", and §3.6's own correction of the same day moves the second half into tier
three. Only the fraction is frozen.)* **The fraction is frozen by a ruling and for its own reason** —
how contaminated a *library* is is a property of that library and not of any locus, so a per-locus
loop has nothing about it to re-estimate (§3.6, owner, 2026-08-19). **For the rest the reason is not tidiness,
it is selection.** The caller only ever sees
the loci that survived the merge's variability filter — positions selected precisely for carrying
non-reference reads. An error rate re-fitted from those loci would be an error rate measured on the
sites least representative of the genome, and it would come back enormous. That is the same class of
defect the pre-pass exists to remove, arriving from the other end
([`parameter_prepass.md`](parameter_prepass.md) §2). **A caller that re-estimates its own noise rate
from the sites it kept is measuring its own selection.**

**Tier two — frozen per run as this document specifies them, and a genuine candidate for per-locus
re-estimation.** The stutter shape — the direction split and the fall-off — and the slippage level.
**The case for adapting them is real, and both reference implementations do it — HipSTR far more
thoroughly than this document had it.** Its expectation-maximization re-estimates **all six stutter
parameters per locus**, jointly with the genotypes: both direction shares and the one-step share, in
each of the whole-repeat and part-repeat branches, and therefore the same-length share as well since
that is what the four direction shares leave. It starts from a fixed guess and iterates until nothing
moves ([`em_stutter_genotyper.cpp`](../../../../HipSTR/src/em_stutter_genotyper.cpp), the model
rebuilt at each pass; *an earlier version of this paragraph said three parameters, which was wrong*).
**Production adapts less: the shape and the level, in up to three rounds**, each shrunk toward the
parameters fit's per-stratum value by 50 pseudo-counts for the shape and 20 slipped reads for the
level, with the rounds settable to zero to keep the seed
(`d9e7b076:src/ssr/cohort/em.rs:69`). **ng as specified here adapts none of them.** So the
three implementations sit at three points on one axis, and this document picks the frozen end
knowingly rather than by omission. The case for it is that a tract can behave unlike
its stratum for reasons the stratum cannot see — an interruption, a nearby indel, somatic instability
([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §4.6).

**Decision: ship frozen, build the seam, and settle it on a measurement rather than on this
paragraph** (owner, 2026-08-19). *An earlier version argued the case from three properties. Only one
of them was a reason; the other two were hypotheses dressed as objections, and they are recast below
as things to measure.*

**The one that is a constraint rather than a hypothesis.** The stutter parameters arrive through the
per-call context and nothing in §4.2 asks where they came from, so the EM loop can turn per-locus
adaptation on without touching this model. **That has to stay true** — it is what lets the two be
compared in one build — and it is the whole of what this document requires.

**What was wrongly offered as an objection: that a per-locus refit makes the read likelihood
cohort-dependent.** It does, and **the model is already cohort-dependent in the same way**: the
per-stratum numbers are fitted from the whole cohort's walk. A refit at the locus differs in *how
much evidence stands behind each number*, not in kind, and depending on the evidence is what an
estimator is for. **The genuine concern is narrower**: parameters re-estimated from the very reads
being genotyped can fit that locus's noise rather than its chemistry, and how badly is a number
nobody has.

**The axis along which it would fail is reads at the locus, not cohort size.** At 300 reads on one
sample there is plenty at a tract to fit from; at 3 reads across 63 accessions there is not, and the
shrinkage exists to refuse the attempt. So a single deep sample may well recover a locus's own
parameters where a wide shallow panel cannot — which is the opposite of how the cohort-dependence
framing made it sound.

**The hypothesis to test, stated so it can be wrong** (owner): most loci will land close to their
stratum's fitted values, and a minority will sit a long way off — and it is that minority the
adaptation exists for. **The measurement is §12's item 19**, on the two benchmarks the STR path
already has: HG002's tandem-repeat benchmark, where the truth is an assembly rather than another
caller, and tomato's recurrence-based standard
([`silver_standard.py`](../../../../benchmarks/ssr_tomato1/scripts/silver_standard.py)), where the
truth is weaker but the depth is 3 reads a position and the panel is 63 accessions — between them
they cover both ends of the axis that matters.

*Leaning, and it is a leaning about order rather than about the answer: measure adaptation against
§4.2's two placeholders first* — a part-repeat share fixed at 5% and two one-step shares tied to one
value are known misspecifications of this same emission, and un-nailing them is already scheduled
work, so a per-locus refit measured before them would be fitting around a defect.

**Tier three — re-estimated every iteration.** The per-locus allele frequencies. They enter the
**prior** as expected allele copies summed over the other samples
([`calling_priors.md`](calling_priors.md) §6), and **one term of §2.1 reads them too**: `q(o)`, the
contaminating population's frequency for the allele an observation shows, over the samples in that
sample's sequencing batch (§3.6, corrected 2026-08-24).

*(This paragraph said "and this model never sees it … no term of §2.1 reads them", which the same
day's correction to §3.6 makes false. It is corrected here at the read likelihood's A2, which was
building the tier table onto the types.)*

**What the separation still buys, and what it no longer buys.** The **emission** — the expensive part,
the answer to how one copy of one allele produced one observed sequence — reads no frequency, so it is
still computed once per `(sample, observation, candidate)` and reused across every iteration, which is
the difference between a cheap EM and an expensive one. What moves per iteration is one multiply and
one add inside a logarithm the row was taking anyway. **A caller that caches whole rows rather than
emissions no longer may**, wherever contamination is on.

**One sample.** Everything above except contamination is available and unchanged. Contamination is a
comparison between samples and does not exist at one, so `c` is absent and §3.3's formula runs — the
non-contaminated path, not a contaminated path with a fitted zero. **The single-sample case is
therefore the *simple* case for this model, not the weak one.** Where it is weak is upstream and
downstream: the candidate set is thinner and the prior carries more of the call
([`calling_priors.md`](calling_priors.md) §6).

**A thousand samples.** Nothing here grows with the cohort. What grows is the number of alleles the
merge unifies at a locus, which is capped, and the number of genotypes, which grows as
`C(A + P − 1, P)` — 21 at six alleles and a diploid, 126 at a tetraploid. The per-sample cost is
`observations × genotypes` multiply-adds and nothing else, so the model is linear in cohort size with
no shared state, which is what lets the EM document parallelise it however it likes.

**Three reads a position.** §3.8 and §4.7 give each path's answer. In one sentence: the likelihood is
nearly flat, the prior decides, and what matters about this model there is the *scale* of its error
rates rather than their per-read resolution.

**Three hundred reads a position.** The likelihood is overwhelming and the prior is irrelevant. What
matters is that the model's misspecifications are multiplied 300 times: the positions §3.7 hands to
the site filter, and §4.2's two placeholder parameters, are the named ones, and §3.8 records that ng has no general
overdispersion device where freebayes and samtools both have one.

---

## 7. Who owns what

**This boundary is already recorded in two other documents from their own side, and the three must
say the same thing.**

| the thing | owner | this model's relation to it |
|---|---|---|
| measuring a read's repeat tract — the ruler | [`alignment.md`](alignment.md) §4.2 | consumes the measurement; never re-measures |
| comparing two equal-length sequences under one flat error rate | [`alignment.md`](alignment.md) §5.1 | **composes** it as §4.3's factor |
| the stutter distribution — how likely a length change is | **this document**, §4.2 | [`alignment.md`](alignment.md) §5.2 used to set it out, because a candidate aligner there would consume it, while stating it is not an alignment algorithm. **Both edits were made on 2026-08-24** (plan step E1): that section is repointed here, the way [`cohort_merge.md`](cohort_merge.md) repointed [`run_streaming.md`](run_streaming.md) §10, and its *in frame* / *out of frame* wording is now §1.3's. It keeps three things this document does not carry — the *clamps carry weight* trap, HipSTR's two parameter rows as matched sets, and the grain the parameters belong to |
| every parameter | [`parameter_prepass.md`](parameter_prepass.md) and its two path siblings | reads them frozen; **fits nothing** |
| the evidence — observations, counts, summed moments | [`cohort_merge.md`](cohort_merge.md) | consumes it, and placed **two** requirements on it: **keep read group in the identity** (§2.3) — **built 2026-08-23**, rows are one per `(allele, read group)` — and **let a partial observation survive collation**, keyed and projected over the stretch it witnessed, because the built merge discards it and §5 has nothing to score without it (§5.4, corrected 2026-08-21), which is still owed. Neither changes which loci get built — an earlier draft asked for that third change and §5.4.2 withdrew it |
| which alleles are candidates | candidate generation, [`ng_proposal.md`](ng_proposal.md) step 6 | scores what it is handed |
| the genotype prior | [`calling_priors.md`](calling_priors.md) | added to this in log space by the third document |
| when this is called, with which candidates, and how the results are combined | the EM loop document | defines the function only |
| **which parameters are re-estimated between the caller's iterations** | the EM loop document | this document sorts them into three tiers (§6.1) and specifies the frozen behaviour as the default; it does not decide the middle tier |

**One interface correction, and it matters before any code is written.** The step sketch in
[`ng_step_interfaces.md`](../arch/ng_step_interfaces.md) §7 proposes
`read_log_lik(read, allele, params)` — one read at a time. **There are no reads at this point in the
pipeline** (§1.4). The interface is one distinct observation with a count, and the outer call returns
a whole genotype row, because §2.1's junk term puts a logarithm around a sum over alleles and a
per-allele function cannot express it.

---

## 8. Cross-cutting concerns

**Numerics.** Everything in log space at the genotype level; the inner mixture of §2.1 is evaluated
in probability space and logged once, which is where the single `log` per observation per genotype
goes. Every probability that could reach zero before a logarithm is floored, so an impossible
observation yields a finite, very negative number and one read cannot turn a sample's whole row into
`NaN`. Production floors the per-allele error rate into `[1e-12, 0.5]`
(`d9e7b076:src/var_calling/contamination_estimation.rs:1449`) and
the stutter geometrics into `(0.01, 0.99)`
(`d9e7b076:src/ssr/cohort/read_model/hipstr.rs`); ng carries both, as named
constants with their reasons rather than as bare numbers.

**Determinism.** The model is a pure function of (frozen parameters, observations, candidate
alleles). No RNG, no clock, no thread-dependent iteration, no accumulation whose result depends on
order — the sum over observations must run in a fixed order, which the merge already guarantees by
sorting observations by bytes. This is the same requirement byte-identical output at any worker count
already imposes ([`run_streaming.md`](run_streaming.md) §12).

**Cost and memory.** Per sample per locus, `observations × genotypes` inner terms on the SNP/indel
path. On the STR path the emission is evaluated once per `(observation, candidate)` and reused across
every genotype containing that candidate — **the caching is not an optimisation, it is what makes the
cost `observations × candidates` instead of `observations × genotypes`**, a factor of **3.5** at six
candidates and a diploid. *(Corrected 2026-08-24 at the read likelihood's A2, which was copying the
figure into a doc comment: this said a factor of 10, and a diploid at six candidates has 21
genotypes — §6.1 two paragraphs below says so — which is 3.5 times six, not ten. The factor is
`(candidates + 1)/2` at a diploid, so it reaches ten at 19 candidates; at a tetraploid's 126
genotypes it is 21.)* **Nothing may allocate inside the per-sample loop.** The caller hands in
scratch sized by candidate count and observation count and the model fills it; production lifted
exactly these buffers out of its own iteration after a profile put the allocator's self-time at about
16% of cycles (`d9e7b076:src/var_calling/posterior_engine.rs:1874`). The
STR path additionally needs a placement buffer and a substitution-alignment buffer, both per worker.

**Errors.** The model has no failure mode of its own that is not a caller bug: a genotype table that
disagrees with the allele count, a negative count, a parameter outside its declared range, a
candidate whose stratum is not in the table. These are assertions, and the structural ones must hold
in release — production asserts the analogous invariant because a scratch array too short for the allele count
would otherwise be indexed out of bounds silently
(`d9e7b076:src/var_calling/per_group_merger.rs:1963`).

**Provenance.** The model does not branch on it (§4.4). It **propagates** it: the weakest provenance
of any parameter that entered a locus travels onto that locus's output, so a call resting on borrowed
or defaulted parameters is distinguishable from one resting on fitted ones without re-running
anything.

---

## 9. Reuse map

| what | production code | how ng reuses it |
|---|---|---|
| the SNP/indel closed form | `d9e7b076:src/var_calling/per_group_merger.rs:1948` | **shape ported, two terms changed** — the multinomial coefficient dropped (§3.4), the error mass divided by three where the alleles differ by one substitution (§3.5) |
| the per-read error probability | `d9e7b076:src/pileup/walker/open_record.rs:793`, `d9e7b076:src/pileup/walker/open_record.rs:944` | ported — the worse of the lowest base quality across the window and the mapping quality — and then rescaled per read group (§3.2) |
| the read-group calibration scale | — | **new**; production has nothing to port because it never fitted an error rate |
| the contamination mixture | `d9e7b076:src/var_calling/posterior_engine.rs:1475` | ported as §3.6, with its geometric-mean substitution recorded as a known cost rather than inherited silently |
| the STR stutter distribution | `d9e7b076:src/ssr/cohort/read_model/hipstr.rs` | **ported**, with the two placeholder parameters named as placeholders, the slip cutoff split into two constants — one counting repeats, one counting bases — and *in frame* / *out of frame* renamed (§1.3, §4.2) |
| the substitution comparison | `d9e7b076:src/ssr/cohort/pair_hmm.rs` | belongs to the alignment module; composed, not ported here (§4.3, §7) |
| the placement enumeration for interrupted candidates | `d9e7b076:src/ssr/cohort/stutter.rs` | ported |
| the copy-weighted mixture with an outlier floor | `d9e7b076:src/ssr/cohort/likelihood.rs:75` | **ported as §2.1's shared formula, for both paths**, with the outlier spread made per-locus rather than per-cohort (§4.5) |
| the censored term | — | **new** (§5); production discards partial observations on both paths |
| the swappable model interface | `d9e7b076:src/ssr/cohort/read_model/mod.rs` | shape ported — the seam is what let production swap models with zero test re-baselining, and §4.5.1 needs it |
| Model B, the comparator | `d9e7b076:src/ssr/cohort/read_model/classic.rs` | **test-only**, exactly as production keeps it: an independent implementation is worth more as an oracle than as an alternative |

---

## 10. Deferred, with a recommended home

- **A per-read mismapping mixture.** *Built 2026-12-11 for the read-misplacement probability
  (§2.1 and §2.3, amended), not for mapping quality alone; the paragraph below is the deferral as
  written.* The right treatment of a mismapped read is §2.1's third term with
  a per-read weight, not a larger error probability. It cannot be expressed against the current
  evidence (§2.3), and enabling it means either splitting an observation's identity by mapping-quality
  band — which multiplies the table — or carrying per-read mapping quality to the caller. GATK's cap
  on per-read discrimination is the cheap approximation of the same idea and could be adopted first.
  **Home:** here, once someone measures how much mapping quality varies within an observation; the
  evidence already carries `mapq_sum_sq`, so the spread is free to report today.
- **A fitted indel-error rate on the SNP/indel path**, by repeat unit and copy count, per read group
  — what §3.5's 2026-10-21 amendment stands in for by charging an indel the read's unscaled minted
  error. The STR path's slippage curve is its upper half and already fits it without a truth set: on
  one HG002 sample at 10× it gives 19, 50, 121, 203 and 274 slipped reads in 10,000 at homopolymers
  of 8 to 12, against 22, 50, 130, 194 and 292 measured on invariant ground. Below the routing floor
  it needs the census to count indel reads at generic sites by repeat context, and a flat term where
  there is no repeat. **The prize, measured with a fixed table in its place**: 8 fewer missed generic
  indels at 10× over HG002's 5 Mb for 3 more false ones, 2 fewer for 1 more at 30×, none at 300×
  ([`../../reports/ng_generic_indel_error_2026-10-21.md`](../../reports/ng_generic_indel_error_2026-10-21.md)
  §4). **Home:** [`parameter_prepass_generic.md`](parameter_prepass_generic.md) and the census.
- **A general overdispersion device** — freebayes' read-dependence factor or samtools' dependency
  coefficient (§3.8). **Home:** here, but only once the site filter of §3.7 exists, because
  the two repair the same symptom and one of them names its mechanism.
- **A per-base error rate on the STR path.** The evidence carries a per-read error probability, which is the wrong unit for a per-base substitution term (§4.3); carrying per-base qualities to the caller would make the question askable. The moments as filled are unconsumed
  ([`locus_generation_ssr.md`](locus_generation_ssr.md) §3), and HipSTR does use them. **Home:** here,
  behind the model seam, if a measurement shows the fitted per-stratum rate losing calls the qualities
  would have made.
- **A part-repeat stutter estimator**, replacing production's fixed 5% share, and **untying the
  whole-repeat and part-repeat one-step shares**, which production ties and HipSTR does not (§4.2).
  **Home: unowned, and that is the finding.** The follow-up is named in the model comparison's report
  and in [`alignment.md`](alignment.md) §5.2, but
  [`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) has never claimed it — its part-repeat reads
  go to a guard bucket it calls a diagnostic rather than a parameter. **Somebody must claim it before
  it can be scheduled**, and the parameters fit is the right owner. This document's obligation is to keep
  the two parameters separate in the model so the estimator has somewhere to land.
- **A purity adjustment on the slippage level** for an interrupted candidate (§4.6). **Home:** the
  interrupted-repeat work, which has to say what an interruption is for genotyping before it can say
  what it does to slippage. *One form of it measured and not adopted, 2026-11-07:
  [`str_interrupted_tracts.md`](str_interrupted_tracts.md) §3.*
- **Alleles longer than a read**, by counting reads that fall entirely inside a tract — GangSTR's
  approach. **Home:** already claimed, and **deferred rather than rejected** on our data
  ([`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §7); §5's censored term is the cheaper half
  of the same capability and is being built.

---

## 11. Open questions

**Q1 — what the calibration scale does on a sample whose noise is off the pre-pass's ladder.** Two of
five real alignments ask for a noisier class than the model covers and are refused, at 0.42% and
0.49% of sites, and what they are asking for fits a duplication the reference does not carry
([`parameter_prepass_generic.md`](parameter_prepass_generic.md) §2.1). Such a sample gets a one-rate
answer, and §3.2 would then scale that library's charged errors by a ratio computed against a rate that is
itself absorbing an artefact. *Leaning: scale anyway and report it,* because the alternative — trusting
the instrument on the sample we have most reason to distrust — is worse, and because the refusal is
already reported. **Settled by:** fitting the scale on those two tomato accessions and on three that
were not refused, and comparing the four numbers; if the refused samples' scales sit far from the
others, the scale needs a floor and a ceiling rather than a free ratio.

**Q2 — closed, 2026-08-19 (owner).** It asked whether the read likelihood should carry a second class
of position for the ones that disagree with the reference far more than one rate predicts. **It should
not**, and §3.7 gives the reason: from one locus's reads a duplicated position and a heterozygous
position are the same distribution, so a latent class here would be asked to separate two things its
evidence cannot separate, and every ordinary locus would pay for the attempt. The signal that does
separate them is depth, which the site filter has and this model does not.

**What moved rather than closed is the work.** These positions are still real — 818 in 550,976 on
HG002 — and still have to be dealt with. **Home:** step 11a's artifact filter
([`ng_proposal.md`](ng_proposal.md)), whose own validation has to show what they cost the calls; the
1.41 figure is a fact about a parameter fit, and a fit that comes back wrong and a genotype that
comes back wrong are different claims.

**Q3 — is dividing the error mass by three right for a substitution and by nothing for everything
else?** §3.5 sizes the choice at 1.10 nats, 4.8 Phred, per wrongly-explained read, and the two halves
of production already disagree about it. *Leaning: as specified* — three where the physics gives
three, one where nothing does. **Settled by:** GIAB HG002, single sample, at 5× and at full
depth, with the divisor forced to one everywhere as the comparator — the same instrument
[`calling_priors.md`](calling_priors.md) §2.2 uses, so the two documents' effects are read off one
bench; the indel half of the truth set is what would show the second
branch mattering.

**Q4 — how much does the outlier floor's cohort-wide denominator actually move a genotype?** §4.5
shows it is a tenfold difference in the floor between one sample and a 63-accession panel, and argues
it cancels for reads no candidate explains and not for reads the candidates explain weakly.
*Leaning: fix it regardless of size*, because a per-sample likelihood that depends on other samples
violates goal 4 and the fix is cheap. **Settled by:** re-calling the HG002 tandem-repeat bundle and
one tomato interval with the cohort-wide denominator and with a per-locus one, and counting genotypes
that move; if the answer is zero, the fix is still made and the measurement is what lets it be made
without a re-baselining argument.

**Q5 — closed on the generic path, 2026-08-19, and reopened as a different question on the repeat
path.** It asked whether partial reads should count towards the merge's decision to build a locus.
**On the SNP/indel path: no**, and §5.4.1 gives the mechanism rather than a preference — a
substitution's locus is one reference base wide and has no partial reads, an insertion's reference
span is its anchor base and has none either, and a deletion's partial reads carry the reference
preferentially because a deletion-carrying read crosses the deleted positions without spending read
bases. There is no class left for the change to rescue, and the rule it would loosen is a cost bet
worth 170 ms of a 425 ms merge on one 100 kb tomato interval.

**On the repeat path the filter applies too** (owner, 2026-08-19) — a catalogue tract no sample
varied at is discarded like any other locus. **What is left is not a question but a consequence, and
§5.4.2 carries it:** because a read that ran out stays `Partial` however much of the tract it
covered, a sample whose allele is too long for a read to span shows no complete observation, and a
filter counting complete observations only cannot tell that sample from one that did not vary. The
fix is to test a partial against the reference over the stretch it witnessed, in both halves of the
rule. **Home:** [`cohort_merge.md`](cohort_merge.md) §4.3, as a one-rule amendment on the repeat
path. **Worth measuring afterwards rather than before:** how many catalogue tracts change verdict,
which the STR benchmark bundle answers, since alleles that long are common there and rare at
tomato's tract lengths.

**Q6 — closed, 2026-08-19.** It asked whether the STR substitution term should use the reads' own
qualities the way §3.2 does. It should not, and the reason is a unit mismatch rather than a
preference: the evidence carries a per-**read** error probability and the term needs a per-**base**
rate (§4.3). The two are not interchangeable, and the fitted per-stratum rate is the per-base
quantity, measured inside tracts where the reported qualities are least trustworthy. **What remains
open is a different question with its own home:** whether a per-base treatment would be worth the
evidence shape it needs. §10 records it as deferred rather than open, because nothing can settle it
until someone decides to carry per-base qualities to the caller, and nothing else in this document
wants them.

**Q7 — does modelling contamination at a repeat tract help, and is the cohort's own modal length a
good enough stand-in for what a contaminant shows?** §4.5.1 builds it and turns it on. Two things
are unknown and only the first is cheap. *Does it move genotypes at all* — at the 1 to 3 in 100
contamination that gets flagged in practice, against an outlier weight already set at 1 in 100, the
term may be swamped by the floor it sits beside. *And is the second distribution right* — the seed is the
stratum's own fitted length spectrum, so a contaminant from another population is mis-attributed
toward wherever this cohort's tracts of that shape sit, the direction in which this term hurts rather
than helps. **Leaning: keep it on, and switch it off only
on evidence of harm** — contamination is a property of the sample rather than of the marker, so
correcting for it at ordinary sites and not at repeat tracts would treat one number as two.
**Settled by:** §12's item 17, in that order — the simulated panel first, because it is runnable
today and gives exact truth, and the planted GIAB mixture second, because it needs reads we do not
hold.

**Q8 — where a tract does not slip, does the STR path call as well as the SNP/indel path would?**
§4.8 states the property and names the four things that could break it, the largest being that one
path charges a read's error per base and the other per read — 33 Phred apart at two mismatches over a
20-base tract, and 61 at three. *Leaning: it should hold, and if it does not the per-base/per-read
split is where to look first*, because it is structural, it is the only one of the four whose size is
already known, and it is the one that grows with tract length. **Settled by:** §12's item 18.
**Consequence if it fails:** the copy floors stop being a tuning choice about which loci are worth
the compute and become a correctness boundary, which is a much stronger claim than anything
[`parameter_prepass_ssr.md`](parameter_prepass_ssr.md) §5.1 makes for them.

---

## 12. How we know it works

**Unit tests, each pinning a property rather than a value.** The first three are properties
production already tests and ng's port should carry across
(`d9e7b076:src/ssr/cohort/read_model/hipstr.rs`).

1. **A read matching its allele is dominated by the same-length term.** A read identical to a candidate scores at
   least `same_length_share × (1 − ε)^length` and within 5% of it.
2. **Direction and size are ordered as fitted.** With a contraction-biased direction split, a read
   one repeat short outscores one a repeat long; and one repeat outscores two.
3. **A whole repeat beats a single stray base.** A read a whole repeat longer scores above one a
   single base longer — **whenever the part-repeat share times its one-step share is below the
   whole-repeat product**. *Not simply "at any part-repeat share below the whole-repeat one", which
   suffices only while the two one-step shares are tied:* a whole-repeat share of 0.02 at a one-step
   share of 0.1 gives 0.002, against a part-repeat share of 0.019 at 0.95 giving 0.018 — nine times
   higher, both inside §8's clamps. Production ties them and §10 schedules untying them, so the test
   must survive that.
4. **The stutter distribution sums to one.** Over the full untruncated support, for every period from
   1 to 6 and for direction splits from symmetric to 5:1, the seven parameters produce a
   distribution summing to 1 to floating-point tolerance. **No production test pins this**, and it is
   the test that catches a mis-set same-length share, a one-step share read as its complement, and an
   part-repeat re-indexing off by one — all three of which are silent.
5. **Truncation removes a stated mass, and the builder reports it.** With the cutoffs applied, sum
   the distribution over its whole reachable support and subtract from one; the builder's *reported*
   loss must equal that to floating-point tolerance, for every candidate length, every period, and
   one-step shares across the clamped range. **The test pins that the loss is computed and surfaced,
   not that it is small** — *an earlier version compared it against "a named bound" and named none,
   which is unrunnable.* Its size is a property of the parameters, running from 2 in a million to 2 in
   a thousand across that range (§4.2).
6. **The junk term cancels for a read nothing explains.** For an observation whose emission is zero
   under every candidate, the difference between any two genotypes' log-likelihoods is what it is
   with that observation removed, **to within a stated number of units in the last place** — and
   **sweep rather than take one fixture**, over several candidate counts, because a narrow one will
   agree to the bit by luck. *This asked for bitwise agreement until 2026-08-25, and no
   implementation of §2.1's formula can give it: the junk term is added to each genotype's running
   total, and `(a + k) − (b + k)` is not `a − b` in floating point however carefully `k` is
   computed.*
   
   *Measured at plan step H1, and **the unit matters more than the number**. Units in the last
   place **of the difference between two genotypes** measure the true rounding error scaled by
   `|entry| / |separation|`, and that ratio is set by how many junk reads there are: one fixture
   reports 16 at three junk reads and 3,072 at three hundred, with nothing about the row having
   changed. Relative to **the entries' own magnitude**, where the rounding actually happens, the
   worst disagreement is one `f64::EPSILON` and stays there — which is the same relative bound
   item 8 above means. A two-candidate fixture agrees bitwise, which is the luck item 9 warns
   about in its own words, so the test sweeps candidate counts and junk read counts. The property
   is real; the unit was wrong, the same correction items 8 and 9 already carry.*
7. **Ploidy generality.** At ploidy 2 the copy mixture reproduces a biallelic calculation done by
   hand. At ploidy 4, with every observation matching one allele, a genotype carrying two copies each
   of two alleles scores **between** the two homozygous quadruples; where the observations are split
   between those alleles it scores **above both**, which is the whole reason a mixed genotype is
   callable. *An earlier version asserted the between-ness at every split, which is false:* one read
   on each allele, emission 0.9 on a match and 0.001 otherwise, gives the mixed genotype −1.59 nats
   against −7.01 for either homozygote. Pin both cases; the second is the one a wrong copy weighting
   breaks.
8. **Order independence.** Permuting the observations, and permuting the candidates, moves no
   genotype's log-likelihood by more than the summation order costs — the same relative bound as
   test 9. *This said "by a single bit" until 2026-08-24, and it is false for the same reason test 9's
   claim was: permuting the observations **is** changing the summation order, measured at one unit in
   the last place on the row's own fixture.* **What the property is really about is that the row
   imposes no order of its own** — it must not sort, bucket or re-group behind the caller, because
   the caller always hands it the merge's order and that is what makes a run reproducible at any
   worker count.
9. **The aggregation contract holds.** Build a list of individual reads with different error
   probabilities; compute the SNP/indel likelihood by looping over those reads; compute it again from
   the counts and summed logs the merge would have produced; require the two to agree **to within
   two units in the last place**, and **sweep rather than take one fixture** — over several read
   counts, quality spreads, read-group scales and ploidies, because a single fixture will often agree
   to the last bit and that is luck rather than arithmetic. *This asked for bitwise agreement until
   2026-08-24; §2.3 carries the correction and the measurement.* This is the test that would have
   caught §1.4's geometric-mean substitution, and it is the reason §3.3's formula is shaped the way
   it is. *Amended 2026-10-31 with §2.3: the agreement is now required for reads of one quality, and
   for reads of mixed quality the gap is measured and bounded (0.69 nats a read at worst on the
   Phred 93/1 alternation) so that a change making it worse fails.*
10. **The calibration scale reproduces the fitted rate.** Given a read group's minted per-read error
    probabilities and the pre-pass's fitted rate, the scaled probabilities' mean equals the fitted
    rate to floating-point tolerance. A second assertion checks the definitional requirement of §3.2:
    the quantity the pre-pass averaged and the quantity the locus generator mints are computed by
    the *same function*, checked by calling it from both sides on the same read.
11. **The contamination mixture is the plain formula at zero.** With every contamination fraction
    set to zero, the mixture of §3.6 returns §3.3's log-likelihood **to within a few units in the
    last place** — the tolerance stated as a constant in the test, not chosen per case — for every
    genotype, at several allele counts and quality spreads. *Not bitwise: §3.6's identity is exact
    algebra, and §8's evaluation order puts an `exp`/`log` round trip between the two forms.* This is what lets contamination default
    on: it pins that a clean sample is untouched, and it fails the moment anyone reintroduces
    production's extra `(1 − ε)` factor or its allele-count divisor into `own`. *Since 2026-10-31
    the oracle is §3.3's amended per-copy formula, classifying each allele pair from its bases, and
    the test fails instead if the cap is removed or the pair's charge is read from the wrong
    homozygote.*
12. **The censored tail is a complement.** For every candidate and every period, the probability that
    the tract is at least `ℓ` plus the probability that it is shorter must sum to **the truncated
    distribution's own total mass** — one minus the loss test 5 reports — to floating-point tolerance.
    **Not to 1**: §4.2 makes slips beyond the cutoffs score zero, and that loss runs from 2 in a
    million to 2 in a thousand depending on the one-step share, orders above any tolerance. *An
    earlier version said 1, which a correct implementation must fail.* And where the constraint admits exactly one length change, the censored
    likelihood equals the complete likelihood at that change, bit for bit — which is the test of the
    tail arithmetic rather than of the tolerance.
13. **A partial never scores below a complete observation, and separates outgrown candidates
    alike.** Two assertions, replacing one that was false. **(a)** For the same bases, the partial's
    likelihood is at least the complete observation's under every candidate — the safety property
    §5.1 needs, and the one that stops a lower bound reading as evidence for a short allele.
    **(b)** For two candidates the read **outgrew**, both shorter than the stretch it got through,
    the log-likelihood ratio between them is the same for the partial and the complete observation
    to within a stated bound — measured at 0.043 nats against a separation of 3.149 on the module's
    fitted row.

    *An earlier version asked that the partial's ratio never exceed the complete one's, on any pair
    of candidates. §5.2's correction box works through why that is false where the candidates
    straddle the witnessed length: measured, the partial separates them by 5.661 nats against 1.586.
    A correct implementation must fail the old form of this test, so a third assertion pins the
    counterexample with its two sizes.*

**The change measurements, which are not tests but must be run before adoption.**

13a. **The two averages of a read's error — DONE, 2026-08-24.** Per read group on a real cohort,
    the geometric and the arithmetic mean of the minted per-read error over the sites the
    error-rate histogram counts, and the ratio between them. Not a unit test, because the property
    is about a walk over real reads and no fixture can stand in for one:
    `0f9281c5~1:examples/ng_minted_error_means.rs`. **Result: 25.2 on the 63-accession tomato cohort and 44.1
    on HG002 at 300×** — §3.2 carries the table and what it means. The same run is what checks
    §3.2's site-set requirement on real data: the reads the accumulator counts and the reads the
    walk emitted at those loci agreed exactly, 172,616,054 on HG002 and on all 63 tomato
    accessions.

14. **The dropped multinomial coefficient.** Compute both forms over the same merged records and
    report which genotypes move and by how much, on GIAB HG002 at 5× and at full depth. §3.4 argues
    from arithmetic; this is what turns the argument into a number. **A change to §3.3 that does not
    move anything on this bench has not been tested by anything that matters.**
15. **The end-to-end regression, SNP/indel path.** GIAB single-sample genotype accuracy at true
    variants, and the count of true homozygous-variant sites called heterozygous — the same two
    numbers [`calling_priors.md`](calling_priors.md) §12 uses, so the prior's effect and the
    likelihood's are read off one bench and can be attributed apart.
16. **The end-to-end regression, STR path.** The GIAB HG002 tandem-repeat bundle, scored on genotype
    accuracy given detection (`benchmarks/ssr_hg002/src/prior_genotype_accuracy.py`). **It is a
    regression guard, not a discriminating test**: production's STR caller reaches 64% of
    truth-variant loci at 50× and 28% at 15×, and the loci it reaches are the well-covered ones where
    the read likelihood is sharp and every model agrees. It will catch a change that breaks STR
    genotyping and it will not say whether this model is the right one at low depth. That gap is the
    state of the evidence, not an oversight.

17. **Does contamination at a repeat tract earn its place?** Two rungs, and the first is runnable
    today. **Simulated:** the generator that chose Model A already builds a cohort with known
    genotypes (`d9e7b076:src/ssr/cohort/sim.rs`); add a contaminating individual at a
    known fraction and score genotype concordance and calibration with §4.5.1 on and off, sweeping
    the fraction over 0, 1, 3 and 10 in 100 and the depth over the committed range. It is the same
    harness that produced §4.1's table, so the comparison is on proven ground. **Planted on real
    reads:** mix reads from an unrelated GIAB sample into HG002 at those same fractions and score
    against the HG002 tandem-repeat benchmark. **That second rung needs a sample we do not hold** —
    `benchmarks/ssr_hg002/` is HG002 alone — so it is an acquisition to schedule rather than a run to
    queue, and the contaminant must be **unrelated**: a trio member shares half its alleles and would
    measure the easiest case as though it were the general one. **What would switch it off:** the term is on by
    default, so this measurement is looking for harm rather than for benefit — a loss of concordance
    at a fraction the pre-pass would flag, or any movement at all at a fraction of zero, where
    §12's item 11 says there must be none.

18. **Does the STR path lose anything at a tract that does not slip?** Take the loci whose fitted
    slippage level is at or near zero — short tracts, and any stratum the parameters fit puts below a
    named threshold — and call them **both ways**: down the STR path, and down the SNP/indel path by
    treating the tract as an ordinary stretch of genome. **Score each against truth rather than
    against each other**, because §4.8 makes the property about accuracy and the two priors differ on
    purpose. Two data sets: the simulator, where truth is exact and the slippage level can be set to
    zero outright; and HG002's tandem-repeat benchmark, where the short tracts are real. **What it
    would show:** if the STR path is the weaker one, report the loci that moved and how many bases
    their reads differ at — §4.8 predicts the gap is concentrated where a read differs at two bases
    or more.

19. **Do the stutter parameters want to be fitted per locus?** Fit them per locus and compare against
    the frozen per-stratum values, on both STR benchmarks and at several depths.
    **First, the distribution of the disagreement** — for every locus with enough reads to fit,
    how far its own fitted values sit from its stratum's. The hypothesis is that most land close and
    a minority sit a long way off; **report the shape of that distribution, not its mean**, because
    the whole case for adaptation rests on the tail.
    **Then, whether it changes calls, and where.** Score both ways against truth: HG002's
    tandem-repeat benchmark, where truth is an assembly and depth can be subsampled down a ladder;
    and tomato's recurrence-based standard
    ([`silver_standard.py`](../../../../benchmarks/ssr_tomato1/scripts/silver_standard.py)), at 3
    reads a position over 63 accessions. **The depth ladder is the experiment**, not a robustness
    check: adaptation should help where a locus has reads to spare and hurt where it does not, so
    report accuracy against reads-at-the-locus and find where the two curves cross.
    **And sweep the shrinkage**, since it is the knob that trades the two off — production's 50
    pseudo-counts for the shape and 20 slipped reads for the level are inherited values nobody here
    has measured. **What would settle it:** adaptation is adopted if it beats the frozen values at
    some depth and does not lose to them at any, with the shrinkage that achieves both named.

20. **The scale reaches substitution errors and not indel errors** (§3.5, amended 2026-10-21). At
    one locus with a reference, an insertion and a SNP, under a scale of 4: a read showing the
    insertion is charged its unscaled error under the reference homozygote; a read showing the SNP
    is charged the scaled error divided by three; a read showing the reference under a genotype
    carrying the insertion and the SNP — one an indel away, one a substitution away — keeps the
    scaled charge. At a scale of 1 every row equals the formula before the amendment. And end to
    end: GIAB single-sample calls, fitted, keep the fitted run's SNP counts and the `--defaults`
    run's generic-indel counts at 5×, 10×, 30× and 300×.
