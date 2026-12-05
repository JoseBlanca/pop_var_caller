# Code review: x1c (2026-12-05)

**Scope.** Branch `x1c-v2`, `git diff 07a3b8fa 9e05013d`: the X1c change, which lets a repeat-locus sample
put forward lengths its reads reached too seldom to clear the candidate bar. New function
`put_forward_lengths_below_the_bar` (`src/calling/allele_candidates/ssr.rs:849`), called from
`promote_rungs_for_cohort_by` (`ssr.rs:950`); spec `candidate_alleles_ssr.md` §4; implementation report
`doc/devel/reports/implementations/x1c_v2_2026-12-05.md`. All line numbers are at 9e05013d.

**Review worktree:** `/Users/jose/devel/pop_var_caller-review-x1c` (detached at 9e05013d), holding two
test functions added at the end of the "lengths put forward from below the bar" block in `ssr.rs`.

## Overall view

The function is small, correct for the cases its tests cover, deterministic, and a faithful port of the
experiment (`PVC_EXP_SINGLETON=3` in 5c2b7034). One real defect: it can spend a sample's free slot on a
length that has no spelling the caller can score, which loses the length the rule exists to find and also
switches off the `±1` rescue for that sample (confirmed by a failing test). The rest are claims in the
docs that the code or the numbers do not support: the cap that could bind in a cohort is 32, not six; and
the report says the new heterozygous errors at homozygous truth "replace" earlier errors, which cannot be
true for that class. Recommendation: fix the scorability filter; correct the two claims; then the change
is fit to merge, with the 300× run the report already lists still owed.

## Findings

### Major

- `src/calling/allele_candidates/ssr.rs:873` — **[Major]** A length with no scorable spelling can take the slot, losing the real one and stopping the rescue
- **Confidence:** High (confirmed by a failing test)
- **Problem:** The candidate filter is only `sample_reads_per_rung[rung] > 0`. A rung can hold no spelling
  admission will ever accept: on a segment, a spelling with no whole repeat (`repeat_count_of_bases == 0`,
  refused by `SelectionGround::can_score`, `ssr.rs:1167`) — admission's own comment cites three
  soft-clipped reads that spelled a segment as empty. Such a rung sits at repeat count 0, so it is the
  *shortest* rung and wins every tie. Input: reference 3 repeats; the sample shows 5 reads at 4 repeats,
  1 read spelled `A` (0 repeats), 1 read at 7 repeats; diploid, bar 2 reads. The rule promotes `[0, 4]`;
  admission finds nothing scorable on rung 0; 7 repeats is never put forward; and because the sample now
  counts as filled, the rescue does not run for it either.
  Test `review_x1c_unscorable_zero_repeat_rung_takes_the_slot` in the review worktree:
  ```
  promoted: [0, 4]
  panicked at src/calling/allele_candidates/ssr.rs:3145:9:
  seven repeats should be put forward, got [[65, 84, 65, 84, 65, 84], [65, 84, 65, 84, 65, 84, 65, 84]]
  ```
  Before this change the same rung was harmless: it mattered only if it cleared the bar.
- **Why it matters:** At 5–10×, where the rule earns its gain, one stray read at a non-scorable length
  silently cancels it. The same applies to a rung whose only spellings hold an unknown base
  (`has_unknown_base`) — Needs verification that such a rung can occur apart from a real length.
- **Suggested fix:** Put forward only rungs that hold a spelling `can_score` accepts. The cheapest form
  on segments is to skip repeat count 0; the general form passes a per-rung "scorable" flag (computed once
  per locus from `ground.can_score`) into the function:
  ```rust
  .filter(|&rung| sample_reads_per_rung[rung] > 0 && rung_is_scorable[rung])
  ```
  and add the test above to the suite.

- `doc/devel/reports/implementations/x1c_v2_2026-12-05.md:111` (also `ssr.rs:808`, spec
  `candidate_alleles_ssr.md:156`) — **[Major]** The cost is described as "replacing errors that were
  already wrong"; for one of the two error classes it cannot be
- **Confidence:** High on the logic; the locus overlap itself is Needs verification
- **Problem:** The report says the 78 (5×) and 55 (10×) extra "tracts called heterozygous where the truth
  is homozygous" are "loci that were already wrong (a homozygous call where the truth is heterozygous),
  now wrong the other way". At those tracts the truth is homozygous, so a previous homozygous call was
  most likely right. The code explains the class: every homozygous sample meets "fewer resolved lengths
  than its ploidy", so the condition the docs call "a copy is plainly missing" is met at *every*
  homozygous non-reference sample, and any stutter read becomes a candidate. At four reads with one
  stutter read, a heterozygote explains the reads with likelihood 0.5⁴ = 0.0625, a homozygote with
  0.95³ × 0.05 ≈ 0.043 at 5% stutter, so the heterozygote wins. The experiment's report (5c2b7034, §6.4)
  says "same loci, a different wrong genotype" without a count. The spec's "without more false calls"
  holds for record counts only.
- **Why it matters:** The owner reads the cost as "no new wrong genotypes", which the measurement does
  not show; "tracts right" rose by 94 net, but within it some tracts that were right are now wrong.
- **Suggested fix:** Count, from the existing vcfeval outputs, how many of the het-where-truth-hom tracts
  under x1c-v2 were right under main; state that number in the report and the doc comment. Reword "a copy
  is plainly missing" to "fewer lengths resolved than copies", which is what the code tests.

### Minor

- `src/calling/allele_candidates/ssr.rs:813` (also report line 211) — **[Minor]** The cohort paragraph
  names the cap as six; the repeat path's cap is 32 (`DEFAULT_MAX_CANDIDATE_ALLELES_SSR`, `ssr.rs:419`,
  used by `at_ploidy` at `ssr.rs:491` and by the run at `src/run/callers.rs:593`). Fix the text; the
  cohort risk is genotype-table width (A(A+1)/2), not displacement — see question 4.

- `src/calling/allele_candidates/ssr.rs:950` and `ssr.rs:1600-1611` — **[Minor]** The rule also runs
  on STR bundles (`select_ssr_bundle` calls `promote_rungs_for_cohort_by` at `ssr.rs:1693`), which neither
  the doc comment, the report, the spec nor `select_ssr_bundle`'s list of generalised rules mentions. On a
  bundle a rung key numbers a run-count vector in lexicographic order, so "ties to the shorter" means
  "lexicographically smaller vector", not shorter. Either state that it applies to bundles and was
  measured with them (the HG002 run includes bundles if they occur there — Needs verification), or keep
  it to segments.

### Nits

- `ssr.rs:840`: "ties to the shorter repeat count" — true on segments only (see the bundle finding).
- Experiment report §6.4, quoted by this report: "They replace X1b's homozygous-for-heterozygous errors"
  should read main's.

## The six questions

**1. Does the rule do what the report says in every case?** Yes, except the scorability defect above.
- *Ploidy 1:* any resolved length makes `promoted.len() >= copies`; returns at once (`ssr.rs:861`).
- *Ploidy > 2:* fills up to `ploidy`; a tetraploid with two resolved non-reference lengths takes two
  more. A tetraploid that resolved the reference plus one other takes none — consistent with the stated
  condition.
- *Several resolved non-reference lengths:* fine; only the reference condition and the count matter.
- *"Reference" means the reference length*, not sequence: a sample that resolved a same-length spelling
  with an interior SNP counts as having resolved the reference and puts nothing forward. Consistent with
  the docs.
- *Below-bar lengths that include the reference:* the reference rung is eligible when a read reached it
  (`> 0` filter; the interned zero-read reference rung is correctly skipped).
- *Ties:* `max_by_key((reads, Reverse(rung)))` over distinct rungs is a total order; most reads, then the
  smaller rung. Matches the experiment's sort.

**2. The rescue stops for a sample whose copy was filled by the reference.** Intended and, in effect,
nearly harmless. A rescued rung admits only spellings that cleared the bar in some sample
(`ssr.rs:1263-1266`); at one sample such a spelling would have made its rung clear the bar for this sample
already, so the rescue admits nothing new there. In a cohort it matters only when another sample cleared
the bar on that spelling yet truncated it out of its own top `ploidy`, and the discovery pre-pass usually
admits that sequence anyway. Taking the reference as the second copy is what the reads say, so dropping
the neighbour guess is coherent. Not a defect — but it makes the scorability defect worse, because a
wasted slot also costs the rescue.

**3. Up to 29 of 300 reads put forward.** The port did not change the rule: the experiment filtered
`sample_reads_per_rung[rung] >= 1` with no upper limit, so "singleton" was already a misnomer there. At
up to 19 spanning reads the bar is 2 and "below the bar" *is* one read; the two rules differ only above
20 spanning reads, where 30× and chromosome 20 measured neutral. I would keep the bar-based rule rather
than restrict it to one read: at high depth a long allele can have far fewer spanning reads than a short
one (fewer reads cross a longer repeat), and such a copy with, say, 20 of 300 reads is exactly what the
rule rescues and a one-read limit would lose. The cost at 300 reads is one candidate the likelihood should
reject; the strongest stutter peak can, however, take the one free slot ahead of a weaker real long
allele. The 300× run the report lists is the check, and should be done before adoption.

**4. Can the cap now push out a better-supported allele at thousands of samples?** No. The cap ranks by
`compare_best_first` (`src/calling/allele_candidates/mod.rs:1175`): first the best share among samples
whose reads *cleared the bar*, then how many cleared it, then cohort reads. A length put forward from
below the bar has share 0 and 0 samples clearing, so it ranks below every bar-clearing allele and is cut
first. It competes only with other earned-but-below-bar spellings (the older "errors split the reads"
case), on cohort reads; a stutter peak that hundreds of samples put forward can outrank such a spelling
from one sample. And the cap is 32, not six. Cutting one does not set any sample to missing:
`earned_reads_cut_by_the_cap` counts only reads that cleared the bar for that sample
(`mod.rs:937-942`, at 9e05013d). The real cohort cost is width: every added candidate grows the genotype table
quadratically for every sample.

**5. Determinism.** Integer keys only, a total order over distinct rungs, no floats, and each sample is
decided on its own reads before an OR into the cohort's flags. Independent of sample order, thread count
and platform.

**6. Why false `1/2` calls rose (74 → 298 at 5×, 226 → 403 at 10×) while false indels fell.** Truth
(reference, L); at 5× no read spans the reference copy; two reads at L and one stutter read at L±1.
Before: candidates {reference, L}; the rescue promotes the L±1 rung but admits nothing, its one spelling
having cleared no bar; with no reference read the likelihood calls L/L — one false record. Now L±1 is
earned and admitted, and L/(L±1) explains every read, so the call is `1/2` — still one false record at the
same locus. The net fall in false records comes from loci where the truth is (L, L′) and L′ is now offered.
That part is the known coin-flip at about four reads and not a code defect. The het-where-truth-hom rise
is the same mechanism at a truly homozygous sample, and is a new error class (Major finding 2).

## Out of scope

- `promote_rungs_for_sample` (`ssr.rs:595`) can also resolve an unscorable zero-repeat rung that clears
  the bar, which then counts toward the sample's `ploidy` and suppresses the rescue. Pre-existing; the
  same fix (a per-rung scorable flag) would cover both.

## Tests run

`CARGO_BUILD_JOBS=3 cargo test --lib calling::allele_candidates::ssr::tests::review_x1c` in the review
worktree:
- `review_x1c_unscorable_zero_repeat_rung_takes_the_slot` — FAILED (output above), confirming Major 1.
- `review_x1c_strong_stutter_at_300_reads_is_put_forward` — passed: with 271 reads at 4 repeats and 29 at
  5, 5 repeats is promoted and admitted, as the doc comment says.
