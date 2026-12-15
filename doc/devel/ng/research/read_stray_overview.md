# Why a read can disagree with the genotype, and what pvc does about each cause

*Working note, 2026-12-15. The work it describes is on branch `read-stray`, not yet merged; the
commits named below are on that branch. It follows an outline by the owner, corrected and
extended, and ends with what has been built and tried so far. Figures are on
HG002 at 30x unless a section says otherwise.*

---

## 1. The processes that put a "wrong" base in a read

A read at a position can show a base that the sample's genotype does not explain. Five processes
do it.

1. **Real polymorphism.** The read is right and the genotype is what we want to find.

2. **Sequencing and library errors.** Mostly covered by the base quality, but not entirely. The
   sequencer's base quality is miscalibrated, and differently after a run of the same base (G/C
   runs). This is why pvc recalibrates base qualities from the sample's own reads. Some library
   errors also have a shape the base quality cannot show: one strand only, or always near the
   read's end. The artifact tests (strand, read position, low base quality) are for those.

3. **Reads from another copy that the reference holds** (*manifest duplication*).
   The reference has two or more similar copies (a gene family, a segmental duplication). The
   aligner puts a read from copy B on copy A. It knows it may be wrong and says so with a low
   MAPQ.But:
   - **MAPQ covers it only in part.** The aligner overstates its confidence, and by how much
     differs between read groups. Measured on HG002: reads at MAPQ 20–29 disagree with a
     homozygous genotype about 1 time in 28, where the stated MAPQ promises 1 in 300. On tomato
     the excess at MAPQ 20–29 ranges from 30 to 300 per 1,000 reads across BioProjects. So the
     true rate has to be measured on each read group's own reads (how: §2.1).
   - **A second signal is the mate.** A read whose mate maps elsewhere (another contig, or too
     far away) is misplaced far more often than one whose mate is in place: at MAPQ 70, about
     1 read in 540 against 1 in 2,500.

4. **Reads from a copy the sample carries and the reference lacks** (*hidden
   duplication*). The reads have normal MAPQ, because the aligner sees only one place for them.
   They are not quite invisible, though. Two signals remain:
   - **coverage**: the region holds twice the sample's one-copy depth;
   - **in a cohort, recurrence**: every sample carrying the extra copy looks heterozygous at a
     similar allele share, and those are the over-covered samples.
   This is what pvc's hidden-duplication filter scores (coverage and allele balance together).

5. **Contamination**: reads from another individual's DNA. Normal MAPQ, normal base quality.

## 2. The signals we have

The outline lists base quality, MAPQ, coverage and GC%. Corrections and additions:

- **GC% is not a signal about reads.** It corrects coverage: depth depends on a window's GC
  content, so the one-copy depth is modelled as a function of GC before coverage is compared
  with it. It enters through coverage only.
- **Mate placement** (in place, elsewhere, unpaired): a strong sign of a misplaced read (§1.3).
- **The read's other differences from the reference.** A read from another copy tends to carry
  that copy's other differences too. pvc already uses this for the misplacement weight.
- **Allele balance**: the share of reads showing each allele at a site, against the share the
  genotype expects (half at a heterozygote).
- **Strand and position in the read**: artifacts often sit on one strand or near the read's end.
- **The other samples** (a cohort only): what genotype they have at the site, the allele
  frequency, and whether the same unbalanced pattern recurs in every sample.

### 2.1 How a read group's true misplacement rate is measured

**In one paragraph.** At sites where the sample is homozygous for the variant, misplaced reads show
up as unexpected reference reads. Counted by MAPQ and mate class, with the floor taken off, that
gives each class's misplacement rate. A deep sample alone has to find those sites from its own
reads; in a cohort, the other samples give the genotype.

**Why misplaced reads show the reference: a toy genome.** A 32-base reference with a duplication:
copy A at positions 5–12 and copy B at 21–28. The copies differ only at their 5th base (G in copy
A at position 9, C in copy B at position 25). Reads are 6 bases long.

```text
position   1234 56789012 34567890 12345678 9012
reference  TTCA GCATGGAC AATCCGTA GCATCGAC TCAG
                copy A            copy B
```

Take position 6, the 2nd base of copy A: C in the reference, and C at the same place in copy B
(position 22).

*Case 1: the sample is homozygous for a variant at position 6 (C→T on both chromosomes).* Its
copy B is like the reference.

```text
position   1234 56789012 34567890 12345678 9012
maternal   TTCA GTATGGAC AATCCGTA GCATCGAC TCAG
paternal   TTCA GTATGGAC AATCCGTA GCATCGAC TCAG
                 ^
```

| read | came from | sequence | where the aligner puts it | base at position 6 |
|---|---|---|---|---|
| 1 | copy A, positions 5–10 | `GTATGG` | copy A (1 mismatch there, 2 at copy B) | **T**: agrees with T/T |
| 2 | copy B, positions 21–26 | `GCATCG` | copy B (exact match) | does not cover position 6 |
| 3 | copy B, positions 21–26, with a sequencing error at its 5th base (C read as G) | `GCATGG` | **copy A**: exact match there, 1 mismatch at copy B; low MAPQ, because copy B is so close | **C**: a reference base where the sample is T/T |

Read 3 is misplaced, and it shows: the genotype is T/T, so a C at position 6 is a disagreement.

*Case 2: the same, but the sample is homozygous reference at position 6.*

```text
maternal   TTCA GCATGGAC AATCCGTA GCATCGAC TCAG
paternal   TTCA GCATGGAC AATCCGTA GCATCGAC TCAG
```

Read 3 is the same `GCATGG`, placed on copy A again, showing C at position 6. Now the genotype
is C/C, so the C agrees: the read is misplaced, and nothing at position 6 shows it.

So a misplaced read carries the other copy's base, and the other copy almost always has the
reference base (about 97 times in 100). At a homozygous-reference site misplaced reads hide; at a
homozygous-variant site every one of them stands out. (The sequencing error in read 3 is only the
simplest way to make the aligner choose wrongly in a toy; in real data a read from a
near-identical copy is misplaced for many reasons, and the low MAPQ is the aligner saying it may
have been.)

**No single read is attributed to the other copy; the measure is a rate.** A reference read at a
homozygous-variant site can also be a sequencing error or a contaminant's read. So the
disagreements are counted over every such site in the genome, per read class.

**The general form: disagreement with a known genotype, counted by read class.** Take sites where the
sample's genotype is known without using the read in question. Every read there that shows the
other allele is a disagreement. Count the disagreements per read class (MAPQ band × mate
placement) and divide by the reads of that class: with a known genotype, counted by read class.** Take sites where the
sample's genotype is known without using the read in question. Every read there that shows the
other allele is a disagreement. Count the disagreements per read class (MAPQ band × mate
placement) and divide by the reads of that class:

- **at the top MAPQ, mate in place**, the disagreement rate is the *floor*: misreads the base
  quality does not explain, plus foreign reads. Nothing in it depends on MAPQ;
- **at lower classes**, the rate rises above the floor. The excess is the misplacement rate of
  that class. On HG002 it goes from about 1 in 2,500 at the top class to 1 in 28 at MAPQ 20–29.

So the whole method rests on one question: **where is the genotype known?**

- **In a cohort**, at sites where the other samples make this sample's genotype near certain
  (*settled* sites). The sample's own reads are then free to be judged.
- **A deep sample alone**, at sites its own reads make homozygous for the variant: the only
  sites where misplaced reads show, as the toy genome above shows.
- **Pairing is a separate signal, used in every case.** It only sorts the reads into classes: a
  read whose mate maps elsewhere is misplaced far more often, so it gets its own rate.
- **A shallow sample alone**: its reads cannot fix its genotype, so nothing is measured, and the
  aligner's MAPQ is used as it is.

The weak point is the deep sample: "homozygous for the variant by its own reads" can be wrong.
A hidden duplication looks exactly like a variant-homozygous site with too many reference reads,
and if it is counted, it inflates the measured rates (§7).

### 2.2 Reference bias: a distortion of two signals, not a source of wrong bases

In duplicated sequence, a real heterozygote's variant reads match the reference less well than
its reference reads. Two signals are bent by that:

- **MAPQ and mate placement**: the aligner gives the variant reads lower MAPQ, or places them, or
  their mates, elsewhere;
- **allele balance**: some variant reads are placed on the other copy, or filtered out, so the
  variant is under-represented.

No read shows a wrong base. But the result is that a **real** heterozygote there carries the same
signature as a site fed by misplaced reads: too few variant reads, and those at low MAPQ.
Measured on 11,128 unbalanced HG002 sites, a per-site test built on that signature removed about
as many true heterozygotes as wrong calls. This is the main reason one sample alone cannot tell
a duplication from a real variant at some sites (§9).

## 3. How each process shows in the signals

| process | MAPQ | mate | coverage | allele balance | where in the genome | across samples |
|---|---|---|---|---|---|---|
| real heterozygote | normal; lower for the variant reads in duplicated sequence (reference bias) | in place | normal | near half | anywhere; clustered in introgressions | follows inheritance |
| sequencing error | normal | in place | normal | a few reads, the error's own base | everywhere, more after base runs | independent |
| read from a copy the reference holds | low, but not as low as it should be | often elsewhere | normal or raised | low variant share | duplicated regions | similar in every sample |
| read from a copy the reference lacks | normal | in place | about double | often far from half, e.g. 10–20 % reference at a site that looks homozygous | segments | similar share in each carrier, and the carriers are the over-covered samples |
| contamination | normal | in place | normal | small shifts at every site | everywhere, evenly | per sample or per library, not per site |

Comments on each point of the outline, in its order:

- **"Contamination raises the low-rate observations evenly along the genome."** Right, with one
  detail: a foreign read shows a different base only where the contaminant's genotype differs
  from the sample's. At a site homozygous for the variant, a foreign read shows the reference
  about 1 time in 3 (the contaminant's chance of carrying the reference there). So the even rate
  pvc measures, the *floor*, is about a third of the contamination share. The floor also holds
  the misreads no base quality explains.

- **"In a cohort, contamination is easier to see at sites variable in other samples, and the base
  seen is the other samples' allele."** Right, and that is exactly what the batch-based
  contamination model does (`--sequencing-batches`): it scores each read against the cohort's
  allele frequency. It is off by default, because it needs the user to declare which samples
  were sequenced together. Without batches, read-stray measures the share from the floor instead.

- **"The cutoff discarding sites with fewer than 2 variant reads may cut out most of the
  contamination signal."** Partly. The cutoff decides which sites become candidates: an allele
  needs 2 reads (and a minimum share) in some sample. A sample's lone foreign read at a site where
  nobody carries a variant is not kept. But two things limit the loss:
  - the floor is measured at sites homozygous for the variant, from their *reference* reads.
    Those sites are candidates anyway, so the cutoff does not remove the signal used;
  - in a cohort, a site variable in other samples is a candidate, and every sample's reads there
    are kept, including a homozygous-reference sample's single foreign read.
  What the cutoff does lose is the signal at sites invariant in the cohort. That signal is not
  needed to call anything.

- **"Manifest duplications create sites that look heterozygous, with a somewhat higher rate than
  contamination, more visible at lower MAPQ, restricted to some segments that accumulate
  heterozygotes."** Right, and the rate difference is large: at MAPQ 20–29 about 1 read in 28,
  against a floor of about 1 in 2,700. Two additions. The other copy carries the same base for
  every misplaced read at a site, so its reads are not independent: all of them show the
  reference, or all show the same variant. And reference bias (§2.2) makes some real
  heterozygotes look the same.

- **"Hidden duplications cause the same pattern, without the MAPQ signal."** Right for MAPQ, with
  two signals left: coverage, and in a cohort the recurrence across carriers (§1.4). A typical
  single-sample shape: a site that looks homozygous for the variant, with 10 to 20 % of its reads
  showing the reference.

- **"Legitimate variable regions can also accumulate heterozygotes: introgressions."** Right, and
  this is why coverage matters: an introgression has normal coverage and a duplication does not.
  The hidden-duplication filter is built on that contrast.

## 4. The ideal likelihood model, and an amendment

The outline proposes

```text
L(read | genotype) = real variable locus + sequencing error + contamination
                   + manifest duplications + hidden duplication
```

The idea is right: a mixture, each term weighted by the chance that the read came from that
process. One part has to change. **A duplication is a property of the site, not of the read.**
The misplaced reads at a site all come from the same other copy, so they share its base. And a
hidden duplication changes how many copies the sample has, which changes what every read at the
site can show. So those two belong in the genotype, not in a per-read sum:

```text
per read r (independent once the site's state is fixed):
  row(r | g, site state) =  (1 − m_r) · [ (1 − s) · own(r | g, base error) + s · foreign(r) ]
                           +       m_r · other_copy(r | site state)

per site:
  L(reads | g) = Σ over site states  P(state) · Π_r row(r | g, state)
```

- `own(r | g, base error)`: the read comes from the sample's own copies, with the recalibrated
  base error. This covers real variation and sequencing error together.
- `s`: the share of foreign reads (contamination). It is the same for every read of the read
  group. `foreign(r)` is the chance a foreign read shows this base: the contaminant's allele
  frequency, from the cohort where there is one, and 1 in 3 otherwise.
- `m_r`: the chance this read was placed here from another copy the reference holds. It depends
  on the read's class (MAPQ band and mate placement) and is measured per read group.
- **site state**: what the other copy carries at this position, the reference (chance 97 in 100)
  or a variant (3 in 100). Every misplaced read at the site shows the same base.
- **A hidden duplication is a further site state**: the sample carries an extra copy, so its
  genotype has four copies, not two, and the expected depth doubles. It is scored on coverage
  as well as reads. Today it is a separate filter that runs after calling, not part of the
  genotype likelihood.

## 5. What pvc did before read-stray

- **MAPQ entered twice**: in the read's error, as `max(base error, 10^(−MAPQ/10))`, and in a
  misplacement weight discounted for reads with no other differences. Both trusted the aligner's
  number.
- **Contamination** was modelled only with `--sequencing-batches`, which is off by default.
- **Hidden duplications**: a filter after calling, on coverage and allele balance across samples.
  A second filter, `foreignDiff`, drops a heterozygote whose variant reads share a difference
  from the reference where no variant is called.
- **Artifact penalties** lower the site quality by a set amount when the allele balance, the
  strand and read-position pattern, or the base qualities look like an artifact.

## 6. What read-stray has built, step by step

1. **A misplacement table per read group** (spec approved 2026-12-13). For each read class (MAPQ
   band × mate placement), the chance that a read of that class was placed here from another
   copy. It replaces the aligner's MAPQ, and MAPQ leaves the read's error.
2. **The floor and the foreign share.** The rate at the top MAPQ, mate in place, is the floor,
   the same at every MAPQ. Three times the floor gives the foreign share `s` (contamination),
   so contamination is covered without batches.
3. **Where the table is fitted.**
   - In a cohort: at each sample's *settled* sites, where the other samples make the genotype
     near certain.
   - A deep sample alone: from its own reads, at sites its reads make homozygous for the variant.
   - A shallow sample alone: not fitted. The table is written as absent, the aligner's MAPQ is
     used, and pvc behaves as before. Checked on HG002 chr20 at 5x and 10x: no table, and output
     identical.
4. **Amended 2026-12-14**: misplaced reads at a site share the other copy's base (the site state
   of §4), and a foreign read shows a variant 1 time in 3.

## 7. The problem we are on now: which sites may teach a deep sample's fit

A deep sample alone fits its table on sites that look homozygous for the variant: every reference
read there must be a misplaced read, a foreign read or a misread. **A hidden duplication breaks
that.** It is a site that looks homozygous for the variant with 10 to 20 % reference reads, all
at normal MAPQ. If it stays in the fit, the fitted rates rise, and the model then explains away
real heterozygotes as misplaced reads.

So such sites must be set aside. Two rules have been tried:

| rule | what it sets aside | outcome |
|---|---|---|
| **fixed share** (commit 3bb61229) | a site that looks homozygous for the variant with 2 or more reference reads, 5 to 20 % of them | Removes the duplications. But under contamination every site has extra reference reads, so it also sets aside the contaminated sites: on HG002 mixed with HG003 the foreign share stopped near 1.4 % whatever the true contamination |
| **against the fit** (commit 2bf6b2a9) | a site whose reference reads are improbable under the fitted rates; refit, repeat | Keeps contaminated sites, as intended. But its first fit includes the duplications, which raise the low-MAPQ rates, which then excuse the duplications: on 63 Mb rich in duplications it set aside 256 sites, against 1,189 for the fixed share, and its rates ended near those of no rule at all |

Whole genome, HG002 30x, counted in GIAB's confident regions:

| | model off | fixed share | against the fit |
|---|---|---|---|
| false SNPs | 8,959 | 6,169 | 5,350 |
| missed SNPs | 23,107 | 25,438 | 26,717 |
| true SNPs with a wrong genotype | 2,931 | 2,527 | 2,307 |

Every SNP lost is a heterozygote. Of the SNPs the second rule loses beyond the first, most carry
variant reads at MAPQ 30–59.

**Proposed next step (not yet tried):** start the test from a fit that cannot be poisoned. The
top class uses the floor, measured on sites whose reads are all top MAPQ; contamination raises
it, so contaminated sites still pass. The lower classes start from the aligner's stated chance;
against it, 3 reference reads in 24 at MAPQ 20–49 is improbable, so a duplication is set aside.
Then refit and test again, as now.

## 8. A side problem: the artifact penalties under contamination

Contamination produces many sites whose allele balance looks wrong, and the allele-balance
penalty then drops real variants. On HG002 mixed with 10 % HG003 (laptop windows) the penalties
cost 1,687 missed SNPs, against 545 with the penalties off. Two attempts:

- **The penalties as odds** (real variant against artifact, with a prior): not adopted. At equal
  numbers of true SNPs dropped, it was no better than the penalties.
- **Penalties weakened by the fitted foreign share** (full up to 0.3 %, then scaled down): built
  behind a research switch, off by default. With 2 % contamination it recovers 157 SNPs for 94
  more false sites. Without contamination the output is unchanged. Not adopted; the threshold
  was chosen on the same mixes it was measured on.

## 9. What one sample cannot do

At one sample, a reference-biased true heterozygote and a site fed by misplaced reads look alike
in the reads (§2.2). The model gives each read an honest weight, but it does not settle those
sites. A cohort can, because a copy's difference recurs in every sample at a similar share and a
real allele does not. Coverage helps at any cohort size, for hidden duplications only.
