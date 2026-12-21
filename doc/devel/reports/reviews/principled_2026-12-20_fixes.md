# Fixes from the review of what entered `principled` on 2026-12-20

*Branch `review-principled`, 14 commits on top of `principled` ad0be32c. Not merged, not pushed.
The findings and the decision for each are in
[`principled_2026-12-20_evaluation.md`](principled_2026-12-20_evaluation.md); the numbers below
are that file's.*

The whole suite passes at 1944eb19 (`cargo test --lib --tests`: 5,802 library tests, 14 ignored,
plus the integration tests), and `cargo clippy --all-targets -D warnings` is clean.

## 1. What was fixed

| # | commit | fix | test that failed before |
|---|---|---|---|
| 1 | b99a3a38 | `call-from-alignments` builds the misplacement tables from the parameters file's `[misplacement]` rows, as `call-from-psps` does | `mode_equivalence::one_cohort_called_both_ways_under_misplacement_tables_gives_one_vcf` |
| 2 | 26954cfc | the one-base re-read happens only in a sample with at least as many complete reads of the longer allele as of the spelling | `a_lone_snp_read_is_not_reread_for_a_deletion_its_sample_does_not_carry` |
| 5 | 97aa2017 | a one-base match no longer stops a spelling from being re-read as a longer allele cut short | `a_one_base_match_does_not_block_a_two_base_reread` |
| 6 | 0793ffa7 | the low-base-quality penalty is spared only by an indel allele the record writes | `an_indel_candidate_no_genotype_names_does_not_spare_the_low_base_quality_penalty` |
| 3 | a6d4f22f | a class's 100-read bar counts the reads it was seen in, not the reads multiplied by the site's sampling weight | `a_class_of_two_sampled_reads_is_not_fitted_on_its_own` |
| 22 | d47a69ff | a fit with no site that has reads stops after one round | `a_fit_with_no_sites_stops_at_once` |
| 8 | 02d9c006 | the Poisson tail is computed as one minus the lower sum when the count is at or below the mean | `a_site_below_its_expected_reference_count_is_not_improbable` |
| 9 | b13f82df | a read group with no read on the first pass's blocks takes the fallback read-class shape | `a_read_group_with_no_read_on_the_blocks_gets_the_fallback_shape` |
| 13 | 3b8008ec | a read's chance of being placed here is never below 10⁻³⁰⁰, so the row stays finite | `reads_placed_nowhere_of_both_alleles_leave_a_finite_row` |
| 21 | b1f9be59 | two disagreeing Phred-0 mates are charged no less than their own error | `two_disagreeing_phred_0_mates_are_charged_no_less_than_their_own_error` |
| 11 | 4c2f09e7 | `PVC_INDEL_READ_END`, `PVC_LBQ_SNPS_ONLY` and `PVC_CLIP_MISMATCH` refuse a value they do not name; `PVC_INDEL_READ_END` is parsed in one place | one parser test each |
| 12 | 9c697282 | the census refuses a site whose base error is not in [0, 1], NaN included | `misplacement_sites_of_another_shape_are_refused` (extended) |
| 23 | 3f18909c | documentation brought up to the day's defaults | — |
| 24 | 1944eb19 | two guard tests | they pass, as guards |

## 2. What changes in the output, measured on the laptop

Input: the 16 tomato accessions over `SL4.0ch01:3,406,886–3,506,886` (2.4 to 30 reads a
position), psps, fit and both calls regenerated with autozygosity off, as in the code-quality gate.

**The two routes now give one VCF.** Before fix 1 the psp route and the direct route differed in
3,346 lines; at 1944eb19 they differ in none (1,780 records each). Only the direct route moved.

**The psp route changes at 4 of 1,780 records.** Each change was traced to its commit by calling
the same psps with binaries built at each commit:

| position | record | change | fix |
|---|---|---|---|
| 3,426,207 | TG → T | sample SRS3394710, 8 reference reads and none of the deletion: `0/0` either way; PL 0,13,220 → 0,24,234, GQ 56 → 67. One of its reads had been re-read as the deletion cut short; it now counts for the reference | 2 |
| 3,493,243 | ATTG → ATT, ATTTG | sample SRS3394713, 7 reads of the insertion and none of the deletion: `2/2` either way; PL 252,225,222,24,21,0 → 222,222,222,21,21,0. QUAL 985.4 → 955.7 | 2 |
| 3,452,993 | multi-base SNP record | BQPEN 6.9 now applied; QUAL 321.0 → 314.1 | 6 |
| 3,453,187 | TG → TA | BQPEN 0.0 now written; QUAL unchanged | 6 |

No genotype changed. Fix 5 moved nothing in this region. The psp files differ in bytes from the
earlier run, but calling the new psps with the unfixed binary gives the old VCF, so that difference
does not reach the calls. Fixes 3, 8, 9, 13 and 21 act only where this region does not reach:
whole-genome sampling weights, sites above about 1,000 reads, read groups without reads, a
table chance of 1, Phred-0 mates.

## 3. What still needs measuring on rick

None of this was run on rick. The runs that would show the fixes' effect, on HG002 and HG06807:

- **Fix 1.** A `call-from-alignments` run with the fitted parameters file, compared against the
  `call-from-psps` VCF of the same samples: they should now be identical. Any earlier direct-route
  result on a deep sample was called without the tables.
- **Fix 3.** Whole-genome `estimate-parameters`: compare the `[misplacement]` rows before and after.
  Classes seen in fewer than 100 reads now fall back to the pooled rate instead of keeping a rate
  of their own. Then compare SNP and indel precision and recall against DeepVariant.
- **Fix 5.** Indel calls at loci with both a one-base and a longer indel allele.
- **Fix 6.** QUAL of SNP records whose indel candidate no genotype names; the penalty now applies
  there, so QUAL can only fall.
- **Fix 8.** Only the 300× corner: the sites a deep read group sets aside.
- **Fix 2** changes nothing at one sample, so the HG002 and HG06807 single-sample results stand; it
  needs a cohort run.

## 4. Deferred

Findings 4, 7, 10, 14–19 and 25 are in `doc/devel/todo.md`, topic 14, each with what it needs.
Also deferred there: the parameters-file note in `to_toml.rs` still says the model is off by
default. Changing it changes the bytes of the parameters file, which three cross-platform digest
tests and one round-trip test pin, so it belongs with the next deliberate format change.
Findings 20 and 26 are left as they are.

## 5. After the report: measured on rick (2026-12-20, evening)

The owner allowed rick after this report was written. Runs in `~/dv-gap-day/review/` on rick:
HG002 and HG06807, 30x, single sample each, the harness's quick region set (311 Mb), read-stray
model on.

**Fix 1 holds.** `call-from-alignments` with the parameters file the psp route had fitted, against
that route's `call-from-psps` VCF:

| binary | sample | records | lines that differ from the psp route |
|---|---|---|---|
| 48e3c4cd (fixed) | HG002 | 476,959 | **0** |
| 48e3c4cd (fixed) | HG06807 | 585,337 | **0** |
| ad0be32c (before) | HG002 | 482,597 | 853,987 |
| ad0be32c (before) | HG06807 | 589,417 | 1,038,983 |

Before the fix, the direct route wrote about 5,600 (HG002) and 4,100 (HG06807) more records than the
psp route, and most of their lines differ: it scored every read as if no read could be misplaced.
Each direct run took 38 to 49 minutes at 3 threads.

**Accuracy on the psp route, fixed (48e3c4cd) against before (ad0be32c), same psps, scored
against the truth sets:** every error count moves by at most 2. HG002 genotype mode: false SNPs
1,186 → 1,187, missed SNPs 3,373 → 3,372, false indels 537 → 538, missed indels 1,202 → 1,201.
HG06807: false SNPs 2,768 → 2,767, missed SNPs 7,987 → 7,989, indels unchanged (1,209 false,
3,587 missed). So at one sample the fixes neither help nor hurt measurably; as §3 says, fix 2 needs
a cohort to act at all.

**Fix 3, whole genome** (run `rv-fix-genome` against `re-base-genome` on rick, the same
whole-genome psps, 2026-12-21). HG06807's `[misplacement]` rows are identical. HG002's differ in
four rows, all for unpaired reads of read group 0, the classes whose reads, multiplied by the
sites' sampling weights, came to 700 to 1,350 but were fewer than 100 reads seen. Each now takes
the rate pooled with the paired reads of its MAPQ part instead of a rate of its own:

| MAPQ part | before | after |
|---|---|---|
| 2 | 0.089, fitted on its own | 0.030, pooled over mates |
| 3 | 3.5 in 10,000, stated by MAPQ | 107 in 10,000, pooled over mates |
| 4 | 3.5 in 100,000, stated | 39 in 10,000, pooled |
| 5 | 3.5 in 1,000,000, stated | 24 in 10,000, pooled |

Accuracy over the whole genome, genotype mode, fixed against before: HG002 false SNPs 7,419 →
7,420, missed SNPs 27,495 → 27,497, indels unchanged (3,966 false, 8,557 missed); HG06807 false
SNPs 18,760 → 18,752, missed SNPs 53,032 → 53,042, indels unchanged (8,988 false, 25,495 missed).
HG06807's 8 fewer false and 10 more missed SNPs are 14 of 18 in repeats; its tables did not
change, so they come from the other fixes (5 and 6 act at loci with indel alleles).
