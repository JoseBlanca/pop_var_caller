# Review: how a site's quality and a read's likelihood are computed (2026-12-24)

Branch `principled` at f1916c5a, reviewed before it goes to `main`. Worktree
`pop_var_caller-review-quality`, branch `review-quality`.

## Summary

**No defect that changes a call on real data was found in this area.** Two small defects, both
fixed without changing any call; one comment that no longer matched the code; and five places
where the three quality penalties and the genotype likelihood treat the same reads differently,
which are design questions for the owner and are described with a recommendation, not built.

What was read, line by line, outside the test modules:

- `src/calling/quality/artifact_correction.rs` — the three penalties taken from a site's quality
  (allele balance, written `ABPEN` in the VCF; strand or side of the read, `SPPEN`; low base
  quality, `BQPEN`), and the research version behind `PVC_ARTIFACT_ODDS`;
- `src/calling/quality/mod.rs` (unchanged from `main`);
- `src/calling/inference/summarise_condition.rs`, the part that counts the reads the penalties
  are given;
- `src/calling/read_stray.rs` — the tables of how likely a read of each kind is to belong
  elsewhere in the genome;
- `src/calling/likelihood/generic.rs` from the genotype row to the partial reads,
  `likelihood/mapping_contrast.rs`, and what `principled` added to `likelihood/mod.rs` and
  `calling/scratch.rs`;
- `src/read/quality_errors.rs`, `src/read/read_class.rs`, and the misplacement sums in
  `src/types.rs`.

Read but not editable under this review's brief: the pileup code that sets each read's
low-quality flag and its side (`src/locus_generation/pileup/`).

**What earlier reviews had covered, and is not repeated here.** None had read these files line
by line. Their findings that touch them: a read with a misplacement chance of exactly one gave a
row of minus infinity (fixed in 3b8008ec); the other-copy mixture builds each sample's row twice
(left, under 5 in 100 of calling time); the base-quality penalty reads qualities after the
homopolymer rewrite (kept by the owner, `todo.md` topic 16); a read group with no reads (fixed
b13f82df).

**How it was reviewed.** One reader, in sequence. The review skill prescribes one subagent per
category in parallel; that was not done because the laptop allows one heavy build at a time and
another review was building.

## Findings

| # | Severity | Where (at f1916c5a) | What | Outcome |
|---|---|---|---|---|
| 1 | Minor | `src/calling/likelihood/generic.rs:1398` | A partial read without recorded read classes is scored as mapping quality 0 when the read-stray tables are in force: it says nothing, or costs 690 natural-log units | fixed, calls unchanged |
| 2 | Minor (speed) | `src/calling/likelihood/generic.rs:1223`, `:1477` | `exp` of each read group's misplacement term is taken again for every genotype | fixed, same numbers |
| 3 | Nit | `src/calling/quality/artifact_correction.rs:14`, `:23`, `:434` | Module comment says two tests and nine counts (there are three and thirteen); a comment says a clamp can never apply, and it can above a million pooled reads | comments corrected |
| 4 | Report only | `src/calling/likelihood/generic.rs:940`, `:1095`, `:1105` | Three small vectors allocated for every sample at every site | not changed |
| 5 | Report only | `src/calling/quality/artifact_correction.rs:600`, `:856` | The strand and base-quality tests cost time in proportion to the pooled variant reads: 2 ms a site at 500,000 | not changed |
| 6 | Report only | `src/read/read_class.rs:631` | A read-class count is added without a guard against overflow, which no input reaches | not changed |

Design questions (section "Questions for the owner"): A to E.

Nothing was found under these heads, each of which was looked for: a `panic!`, `expect` or
assertion that a legal input reaches; a result that depends on the number of threads or on the
order of the samples; a penalty or a quality that is negative, infinite or not a number.

### 1. A partial read without read classes is scored as mapping quality 0

A *partial* read is one that covers only part of a multi-base site, so it is compatible with
several alleles. Under the read-stray model each group of reads is weighed by the chance that
the aligner placed it correctly, taken from the read group's table, or from the reads' stated
mapping quality where the table has no entry. A partial carries no mapping-quality sum of its
own: the sum lives in its read classes. `score_partials` passed a sum of zero, and
`stated_ln_placed(reads, 0)` reads that as mapping quality 0: a read certainly from elsewhere.

**Input.** Site `ACG` → `TTG`, one sample, three partial reads showing `TT` over the first two
bases, each with an error chance of e⁻⁷, no classes recorded, tables absent. Without the
read-stray model the row (reference homozygote, heterozygote, variant homozygote) is
`[-21.0, -2.08, -0.003]`. With it, before the fix, `[0, 0, 0]`: the three reads said nothing.
Under the other-copy mixture each such read costs a genotype that explains it 690 units.

**Reach.** Not from files `pvc` writes: a walk under the read-stray model records classes for
every read, partials included (`src/locus_generation/pileup/open_record.rs`). It is reached only
by evidence built without classes, which is what the unit tests and any future caller of
`GenericSampleEvidence::new` without `with_class_rows` do. Complete reads already had the right
behaviour in that case (one class at the observation's own mean mapping quality); partials did
not, and the comment above the code described the complete reads' behaviour.

**Fix.** Without classes a partial's reads count as placed by the aligner and are weighed by
their own misplacement sums, as without the model. Test
`a_partial_without_classes_counts_as_placed_by_the_aligner`, which failed with `[0, 0, 0]`
against `[-21.0, -2.08, -0.003]`.

### 2. `exp` taken once per genotype where once per observation serves

For each observation (the reads of one allele in one read group) the row adds, for each genotype
and each of up to three groups of reads, `reads × ln(placed × own + (1 − placed) × elsewhere)`,
where `placed = exp(ln_placed)`. `placed` does not depend on the genotype and was computed inside
the genotype loop: nine `exp` calls for a diploid two-allele site where three serve, and the row
is built twice under the other-copy mixture. The same in `score_partials`, once per copy count.

**Fix.** Computed once per observation. Same function on the same arguments, so every number is
the same to the last bit; the module's 104 tests pin the rows. No timing was taken (rick was not
to be timed and the laptop was shared), so the size of the gain is not claimed.

### 3. Comments that no longer match the code

- The module comment of `artifact_correction.rs` describes two tests and "the nine pooled
  counts". There are three tests since the low-base-quality one, and thirteen counts.
- `EXPECTED_SHARE_FLOOR` (one in a million) is described as a clamp that cannot apply. It applies
  when the called genotypes expect less than one variant read in a million pooled reads. Example:
  1,500,000 pooled reads, genotypes expecting 1 variant read, 1 seen. The share is moved from
  0.67 to 1 in a million; the observed count sits at the most likely value either way and the
  penalty is 0. So the clamp is harmless and the comment was wrong about when it applies.

### 4. Three vectors allocated for every sample at every site (not changed)

`assemble_genotype_log_likelihood_row` allocates the row for "the other copy shows the variant"
(`:940`, new in `principled`, already reported by the read-stray review and left), and
`assemble_row_with` allocates `homozygote_of` (`:1095`) and `per_copy` (`:1105`), both one entry
per allele and both already in `main`. Under the mixture `assemble_row_with` runs twice, so five
allocations a sample a site. They could live in `GenericRowScratch`. Left: the earlier review
measured the whole of this step under 5 in 100 of calling time, and moving them touches the
scratch type the other reviews are editing.

### 5. The strand and base-quality tests take time in proportion to the pooled variant reads (not changed)

The beta-binomial tail sums over outcomes. Measured on the laptop, test build, one tail against
about 100 reference reads: 90 µs at 30,000 variant reads, 1.7 ms at 500,000, 2.1 ms at
1,500,000. A site has three such tails. 500,000 pooled variant reads is a variant common in 5,000
samples at 100 reads each; a genome with a million such sites would spend about an hour and a
half of one core here. Nothing at the cohort sizes run so far. The allele-balance test does not
have this: its closed form agreed with the exact sum to nine digits from 10,000 to 1,500,000
reads, shares from 0.001 to 0.5, and takes microseconds.

### 6. A count added without an overflow guard (not changed)

`ReadClassTally::add` adds `u32` read counts with `+=`. A sample would need four thousand
million reads in one class at one site. Mentioned because the neighbouring sums saturate.

## The leads

### Lead 1: the three penalties at the edges

Checked against their comments and `doc/devel/ng/spec/calling_quality.md` §6 and
`low_base_quality.md`. The arithmetic is as documented in every case below; a test
(`every_penalty_is_finite_from_one_read_to_a_cohorts_worth`, 864 combinations of counts, each at
three starting qualities) now holds it.

| case | allele balance | strand or side | low base quality |
|---|---|---|---|
| 0 variant reads | 0 (returns before any arithmetic) | 0 | 0 |
| 1 variant read | charged as at any depth | 0 | 0 |
| 2 or 3 variant reads | 0 when they come from 2 or 3 fragments (overlapping mates are one fragment) and no carrier is called homozygous; otherwise charged | 0 | 0 |
| 4 to 6 | full | a quarter, a half, three quarters | the same ramp |
| 7 or more | full | full | full |
| every carrier homozygous | not applied when the genotypes expect 9 in 10 reads or more to be variant | compared with the prior alone when there are no reference reads: an even split worth 10 reads, so 7 of 7 variant reads on one strand cost 49.6 (test `seven_variant_reads_on_one_strand_and_no_reference_read_cost_about_fifty`) | prior alone: 2 low-quality reads in 100, worth 30 reads |
| sample with no reads | adds nothing to any count | same | same |
| sample not called | its reads are in no count | same | same |
| three or more alleles | variant reads of the most-read variant allele, against what the genotypes expect of that allele, out of the reads of all alleles | reference reads against the most-read variant allele; the other alleles' reads are not in it | same as strand |
| 300,000 reads of each allele | finite; agrees with the exact sum | finite; slow (finding 5) | finite; slow |

The penalties can exceed the quality they are taken from. The result is then 0, never negative:
`correct_site_quality` takes the larger of the difference and zero. A tail that came back as
not-a-number would be read as no penalty; none did in the 864 combinations.

"Exactly 3" and "exactly 7": at 3.0 the ramp is 0 and at 7.0 it is 1; the counts are whole
numbers of reads except the strand and side counts, which are fractional when a read is shared
between mates, and those do not enter the ramp.

### Lead 2: which reads each penalty counts, at HG002 chr2:196,526,641

The alignment has 25 reads: 16 with A (5 forward, 11 reverse), 9 with T (7 forward, 2 reverse).
The two reverse T reads have mapping quality 16 and 14.

1. **Reads below mapping quality 20 are dropped when reads are filtered, before the pileup.**
   Neither the likelihood nor any penalty sees the two reverse T reads. All three penalties and
   the likelihood therefore work on the same 23 reads: 16 A, 7 T all forward. In this the three
   penalties are consistent with each other and with the likelihood.
2. **Which samples.** Only samples that received a genotype. A sample left uncalled adds its
   reads to no penalty.
3. **Which reads of those.** Reads that cover the whole site and show one of the alleles the
   site is called over. Partial reads, and reads of an allele that was dropped as a candidate,
   are in the likelihood (the second as a sum of unexplained reads) and in no penalty.
4. **Overlapping mates.** One fragment is one read in all three penalties and in the likelihood,
   under the default rule that merges the two mates' evidence. The allele-balance rule "three
   variant fragments or fewer are not charged" counts fragments explicitly, so it holds under
   `PVC_MATE_OVERLAP=sum` too; the strand and base-quality ramp count reads, which under that
   switch counts a fragment twice.
5. **Base quality.** The low-base-quality penalty counts a read as low when the lowest quality
   *the sequencer stated* among the read's bases inside the site is from 1 to 19, after the
   homopolymer rewrite and after the mate rule, and not after recalibration. Quality 0 is not
   counted: it marks the mate that lost an overlap. The likelihood uses the recalibrated error
   of the same base. So a read whose stated quality is 15 but whose read group's recalibrated
   error is that of quality 25 is "low" for the penalty and good for the likelihood.
6. **Mapping quality and misplacement.** Every read is one read in the penalties. The likelihood
   weighs each read by its chance of belonging here. At this site the 7 T reads have mapping
   qualities 25 to 46 and one to three other mismatches; the likelihood already trusts them less
   than the A reads, and the penalties then count them in full: 7 of 7 on one strand against
   16 on both (penalty 98.7), and 7 of 23 against an expected half (10.3).

The site loses its call for the reason the 12-23 report gives, the filter in point 1, and that
is a property of where the mapping-quality limit is applied, not a slip in the penalties' code.
Points 3, 5 and 6 are the inconsistencies; they are questions A to C below.

### Lead 3: how a read's chance of being misplaced enters the likelihood

For a group of reads with chance `m` of belonging elsewhere, a genotype's chance of each read is
`(1 − m) × (what the genotype gives) + m × (what a read from elsewhere shows)`, with
`1 − m = (1 − a)(1 − d)`: `a` the aligner's share, from the read group's fitted table for the
read's class, and `d` from the read's own mismatches, stored in the psp.

- **Chance 0**: the formula is the one without the model, to the last bit (test
  `with_no_misplacement_the_site_mixture_leaves_the_row_alone`; and
  `variant_reads_of_any_misplacement_chance_never_count_against_the_variant`, added here).
- **Chance 1**: `1 − m` is floored at 1e-300 (`LEAST_CHANCE_PLACED_HERE`), so a row is finite.
  Such a read says nothing where reads from elsewhere may show anything, and costs up to 690
  units in the mixture row that contradicts it.
- **Above one half**: there is no cap, and none is needed. The read's term is
  `(1 − m) × own + constant`, which rises with `own` for every `m` below 1, so a variant read
  never counts *against* the variant, however doubtful. The new test checks this at 0.01, 0.3,
  0.5, 0.6, 0.9 and 0.999: what four variant reads add to the heterozygote falls at each step
  and stays above zero. The fit caps a table entry at 0.9.
- **A read group with no fitted row**: gets the aligner's own statement, `10^(−MAPQ/10)` at the
  class's mean mapping quality (`stated_ln_placed`, `src/calling/read_stray.rs:322`), which is
  documented, and not zero. A deep sample with no row is refused at the start
  (`NoRowForADeepReadGroup`). The one route to "mapping quality 0" by accident was finding 1.
- **What the 12-23 mapping-quality report saw** (a true homozygote with reads at mapping quality
  5 to 19 called heterozygous) is this formula working as written: each read is discounted on
  its own, so many doubtful variant reads still add up. Seen in the new test's first version:
  four reference reads and four variant reads at chance 0.5 favour the reference homozygote over
  the heterozygote by 1.15 units. A matter of the model, not of the code.

### Lead 4: panics, thread count, sample order, allocations

- **Panics.** The assertions in this area guard states the types already exclude or that the
  caller checks first: the read-group count in `with_read_stray`; allele index below the allele
  count; pooled reads no larger than depth in `pool_allele_reads`, safe because both are rounded
  the same way. `as_penalty` always receives a finite value. None reachable by a legal input.
- **Thread count and sample order.** The penalties' counts are summed over samples in the
  cohort's fixed sample order inside one site, by one thread. The read counts are whole numbers;
  the strand and side counts are fractional and so depend on the order of the sum, which is
  fixed. Nothing in the likelihood row reads a global that a run changes, apart from
  `record_run_foreign_share`, set once before calling (reported by the earlier review).
- **Allocations.** Findings 2 and 4.

## Questions for the owner

None of these was built.

**A. Penalties count every read in full; the likelihood weighs it by its chance of belonging
here.** At a site in duplicated sequence the variant reads are the doubtful ones, the likelihood
discounts them, and the strand and balance tests then treat the same few reads as full evidence
of an artifact. The 12-23 report measured the simplest remedy, keeping reads without top mapping
quality out of the penalties' counts, on five chromosomes: 104 true SNPs back for 15 false in
HG002, 56 for 16 in HG06807. *Recommendation*: when the penalties are next opened, add each read
to the counts with weight `1 − m`, the same number the likelihood uses, and not a threshold on
mapping quality: one quantity for both, no new constant. The owner has said the penalties stay
as they are for now, so this is for the record.

**B. Low base quality is judged on the stated quality by the penalty and on the recalibrated
error by the likelihood.** Already ruled (`todo.md` topic 16, closed). Recorded only because
lead 2 asked what each uses. *Recommendation*: leave.

**C. Partial reads and reads of dropped alleles are in the likelihood and in no penalty.** At a
multi-base site whose variant reads mostly end inside it, the likelihood can call on reads no
penalty examines. *Recommendation*: leave until a site shows it; I did not find one, and
counting partial reads needs a rule for which allele a partial belongs to.

**D. Where a read group has no fitted table, mapping quality enters twice.** The aligner's share
comes from the stated mapping quality, and the older comparison of each allele's mapping
qualities with the other's (`mapping_contrast.rs`) stays on. This is the spec's decision
(`read_stray.md` §7) for shallow samples that cannot support a table. *Recommendation*: leave,
and measure it only if a cohort of shallow samples shows variants lost at lower mapping
quality.

**E. At a site with three or more alleles the penalties compare different sets of reads.**
Allele balance divides the main variant allele's reads by the reads of all alleles; strand and
base quality compare it with the reference reads only. At a site where two variant alleles are
both real and no sample is reference, the strand test has no reference reads and falls back on
its prior. *Recommendation*: leave; each choice is defensible on its own and the alternative
(all other alleles' reads as the comparison) would mix real and artifact reads.

## Proposed changes to `doc/devel/todo.md` (not made here)

- Under the penalties topic: add question A with the 12-23 figures and the `1 − m` weighting as
  the candidate.
- A new small item for finding 5, to be opened only when a cohort of thousands at high depth is
  run.
- Nothing to close.

## Fixes applied and how they were checked

| Finding | Commit | Test |
|---|---|---|
| 1, partial read without classes | 22b91a6d | `a_partial_without_classes_counts_as_placed_by_the_aligner`: failed before (`[0, 0, 0]`), passes after |
| lead 3, no code change | 4d91569d | `variant_reads_of_any_misplacement_chance_never_count_against_the_variant`: passes before and after |
| 2, `exp` once per observation | 01e2a456 | no new test; the rows are pinned by the module's existing tests |
| 3, comments; lead 1 tests | aa6e5617 | `every_penalty_is_finite_from_one_read_to_a_cohorts_worth` and `seven_variant_reads_on_one_strand_and_no_reference_read_cost_about_fifty`: pass before and after |

**The calls are the same before and after, record for record.** On rick, psp files were written
once for chromosomes 1, 2, 5, 17 and 20 of HG002 and of HG06807 at 30x with the build of
f1916c5a, and one parameters file was fitted per sample with it. Both builds then called from
those same files with that same parameters file (`PVC_READ_STRAY=on`, one thread a sample). The
checksum is the sha256 of the VCF without its `##` header lines.

| sample | records | f1916c5a | with the four commits |
|---|---|---|---|
| HG002 | 475,544 | `b996bfce…f375a9` | `b996bfce…f375a9` |
| HG06807 | 583,517 | `ca150a10…090559` | `ca150a10…090559` |

Since nothing changes a call, no accuracy was scored and nothing was run at 10x or 3x.

Full suite on the laptop, `./scripts/dev.sh cargo test --lib --tests`: 5,937 passed, 0 failed,
16 ignored. `cargo clippy --lib --tests`: no warning in the touched files.
