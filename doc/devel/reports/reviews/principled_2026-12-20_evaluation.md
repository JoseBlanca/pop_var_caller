# Evaluation: the review of what entered `principled` on 2026-12-20

*Branch `review-principled` from `principled` ad0be32c. Four reviews, beside this file:*

| review | scope |
|---|---|
| [`day_ports_mate_overlap_and_calling_rules_2026-12-20.md`](day_ports_mate_overlap_and_calling_rules_2026-12-20.md) | two overlapping mates counted as one read (psp 1.8); the one-base re-read and the low-base-quality penalty at calling (`src/run/records.rs`) |
| [`day_ports_indel_read_end_and_clips_2026-12-20.md`](day_ports_indel_read_end_and_clips_2026-12-20.md) | the read-level indel rule (`PVC_INDEL_READ_END=reads`) and soft clips in the misplacement weight (`PVC_CLIP_MISMATCH`), both off by default |
| [`read_stray_fit_2026-12-20.md`](read_stray_fit_2026-12-20.md) | the read-stray merge 092cb7b2, where the misplacement tables are fitted and stored |
| [`read_stray_calling_2026-12-20.md`](read_stray_calling_2026-12-20.md) | the same merge, where calling uses the tables; and whether the merge resolution lost anything |

*The reviewers read the code without building it and wrote a unit test for each finding they could
show with one. I compiled and ran all 16 at ad0be32c: each did what its review predicted. 14 fail,
and the 2 written as guards pass. So every finding below marked "test" is demonstrated, not
reasoned.*

## 1. Checks run on the whole program

The reviews read code. These runs check properties no reading can, on the soak build of ad0be32c
(release optimisation with debug assertions and overflow checks). Inputs: 16 tomato accessions over
one 100 kb region (`SL4.0ch01:3,406,886–3,506,886`), at 2.4 to 30 reads a position, a mean of about
11; and GIAB HG002 at about 290 reads a position over the first 50 benchmark regions (317 kb). Both
are the code-quality gate's inputs. Scripts in this worktree's `tmp/review/`.

| property | how | result |
|---|---|---|
| output does not depend on the thread count | `scripts/run_invariance_oracle.sh` on the 16 samples: fit, psp route and direct route at 1, 2, 3 and 6 threads | identical: 925 fit lines, 1,779 and 1,786 VCF records, 28,352 window rows |
| output does not depend on file order | the same script, files given in reverse | identical |
| output does not depend on read order | every alignment file rewritten with the reads that share a start in reverse order (`tmp/review/permute_ties.sh`; 54 to 4,024 reads moved per tomato sample, 517,602 of 673,534 in HG002), called directly | identical on both, with the defaults and again with `PVC_INDEL_READ_END=reads PVC_CLIP_MISMATCH=confirmed` |
| a region split changes nothing | the same script, the BED called line by line and joined | identical |
| **the two routes give one VCF** | the same script: `call-from-psps` against `call-from-alignments` with one parameters file | **differ in 3,545 lines** — finding 1 below |
| the cost of counting mates once | psp generation for HG002 at 290×, both mate rules, twice each | 27.3 s (`sum`) against 27.3 and 27.5 s (default): no measurable cost |

So the thread-count and read-order questions the brief listed as never checked come back clean, in
a cohort, at 3× and at 290×. What is still unchecked: thousands of samples (the largest here is
16), and a run on rick at ad0be32c itself.

## 2. The findings that survive, most severe first

"Default" means the finding changes what a run does with no switch set. "Output" says whether
fixing it moves calls. Decisions: **fix** now on this branch, **defer** to `doc/devel/todo.md`, or
**leave**.

| # | severity | finding | where | shown by | default | decision |
|---|---|---|---|---|---|---|
| 1 | Major | `call-from-alignments` ignores the misplacement tables `estimate-parameters` fitted for deep samples, so the two routes call from different numbers | `cli/call_from_alignments.rs:597–608` | measured: 3,346 lines apart, everything regenerated under one environment; 0 with `PVC_READ_STRAY=off`; 0 with the `[misplacement]` section deleted | yes | **fix** |
| 2 | Major | In a cohort, a sample's lone read of a real SNP beside a common one-base deletion is re-read as the deletion cut short, though the sample has no read of the deletion | `run/records.rs:410–414`, `:479–503` | test | yes | **fix** |
| 3 | Major | A class's 100-read bar is compared with reads multiplied by the site's sampling weight (up to about 64), so a class seen in two reads keeps a rate of its own, fitted at about 0.5 | `parameter_estimation/misplacement_table.rs:249`, `:488`, `:604`, `:629` | test | yes, whole genome only | **fix** |
| 4 | Major | A sample is "deep" by its whole depth, but each read group is fitted from its own reads: a 30× sample on eight lanes is fitted at about 4 reads a site, where the spec measured the fit to fail | `run/psp_caller.rs:307`, `run/misplacement_sites.rs:139–146`, `cli/estimate_parameters/misplacement.rs:196` | reasoned | yes, multi-lane samples | **defer**: needs a decision on what "deep" means, and an HG002 run split by lane |
| 5 | Minor | Turning the one-base re-read on can block a re-read the two-base rule made before | `run/records.rs:450–466` | test | yes | **fix** |
| 6 | Minor | The low-base-quality penalty is spared when any *candidate* allele is an indel; the spec and the doc say any *written* allele | `run/records.rs:322–336`, `:951–953` | reasoned; the code path is plain | yes | **fix** |
| 7 | Minor | A pair whose first mate spans a deletion record can be represented by a mate that covers only its last base, losing a reference read | `pileup/open_record.rs:3843–3873`, `genome_walk.rs:2311–2316` | test | yes | **defer**: needs a rule for which mate stands for a pair across a wide record |
| 8 | Minor | The Poisson tail sums 200 terms, so a deep site with fewer reference reads than expected is set aside as improbable | `misplacement_table.rs:501–517` | test | yes, sites above ~1,000 reads | **fix** |
| 9 | Minor | A read group with no read on the first pass's blocks gets top MAPQ 0 and "unpaired", not the documented fallback shape | `read/read_class.rs:351–365`, `base_quality_recalibration/position.rs:202` | test | yes, rare | **fix** |
| 10 | Minor | `E[1 − p]` counts a position no other sample covers as 1/4 | `joint/reference_in_foreign.rs:172–182`, `leave_one_out.rs:12–13` | test | yes | **defer**: at one sample *every* position is such a position, so the proposed fix would make every one-sample foreign share unmeasured and move HG002's calls; what one sample alone should give is a design question |
| 11 | Minor | A mistyped `PVC_INDEL_READ_END`, `PVC_LBQ_SNPS_ONLY` or `PVC_CLIP_MISMATCH` silently runs the default; `PVC_INDEL_READ_END` is parsed in two places with two meanings | `run/records.rs:276–281`, `:318–321`; `read/indel_read_end.rs:90–93`; `read/misplacement.rs:325–332` | reasoned | no | **fix** |
| 12 | Minor | A site's base error read from the census is not checked, so a NaN reaches the fit and the parameters file | `joint/census_file.rs` (`decode_misplacement_sites`) | reasoned | no | **fix** |
| 13 | Minor | A read with zero chance of being placed here, in a sample showing both alleles, makes every genotype −∞ under the other-copy mixture | `calling/likelihood/generic.rs:950–959` | test | no: needs a table chance of 1 | **fix** |
| 14 | Minor | A psp records neither the mate rule nor `PVC_INDEL_READ_END=reads`, so a cohort can mix files written under different rules | `pileup/mod.rs:370–373`, `psp/header.rs` | reasoned | no | **defer**: a header key, or removing the switches once the 3× measurement is done |
| 15 | Minor | The fit stops at the first round whose likelihood falls, though its update is not a true EM step | `misplacement_table.rs:292` | reasoned | yes | **defer**: needs measuring |
| 16 | Minor | With autozygosity off, `call-from-psps` scores shallow samples with rows an earlier first pass wrote into the same `--parameters` file | `cli/call_from_psps.rs:496`, `:807` | reasoned | no | **defer** |
| 17 | Minor | Re-thinning a psp record reads the read-stray mode from the environment, not from the psps | `run/psp_source/read_cap.rs:144` | reasoned | no | **defer** |
| 18 | Minor | Performance at scale: decoding band of 8 samples whatever their read-group count (~1 GB at 16 lanes); the parameters file's split is quadratic in rows; the mixture builds each generic row twice | `cli/estimate_parameters/misplacement.rs:43`; `parameters_file/mod.rs:1494–1508`; `generic.rs:925–948` | reasoned | yes | **defer**: measure first |
| 19 | Minor | The check against hybrids before a foreign share is reported (spec §5.2) is not built; the deep threshold of 15 reads was never measured for this fit | `read_stray.md:696`; `misplacement_table.rs:700` | — | — | **defer** |
| 20 | Minor | The barred-mate list costs grow with the square of the overlapping pairs at a column | `pileup/open_record.rs:3844`, `:3852–3862` | measured: no cost at 290× | — | **leave** |
| 21 | Nit | Two disagreeing Phred-0 mates are charged ½, less than their own error of 1 | `pileup/genome_walk.rs:2438–2440` | test | Phred-0 bases only | **fix** |
| 22 | Nit | A fit with no sites runs all 300 rounds (the count reaches no output) | `misplacement_table.rs:292` | test | no | **fix** |
| 23 | Nit | Stale documentation: the model "off by default" (`misplacement.rs:41`, `:241–243`, `parameters_file/mod.rs:704–708`, `to_toml.rs:663`); "a zeroed mate" (`cohort_observation.rs:516–522`, `locus_generation_pileup.md:665`); `open_record.rs:1937`; a literal `26` for `TOP_MAPQ_PART` (`call_from_psps/misplacement.rs:265`) | — | — | no | **fix** |
| 24 | Nit | Two guards that pass today: the table's class indices equal the read-class codes; equal disagreeing mates keep the first mate's base in either stream order | — | tests | no | **fix**: add the tests |
| 25 | Minor | Nine findings that need `PVC_INDEL_READ_END=reads` or `PVC_CLIP_MISMATCH` on (review 2, all reasoned or tested there) | review 2 | tests A1–A3, B1 | no | **defer**: conditions for adopting either switch |
| 26 | Nit | Research-only or proposed-spec items: a fingerprinted class with no entry; `record_run_foreign_share` is process-wide; `add_pairs` drops bits; the set-aside loop compares counts not sites; the masks leave out the reference | reviews 3, 4 | — | no | **leave** |

### Findings discarded or corrected

- **Finding 2's consequence is narrower than its review says.** The review says the re-read read
  "becomes evidence for the deletion". A re-read row becomes a partial read, which counts for every
  allele whose sequence starts with its bases: the deletion *and* the SNP's own spelling. It stops
  being evidence for the reference, not for the SNP. A wrong genotype still follows when the SNP
  allele loses its last complete read in the cohort, so the finding stands.
- **The direct-route difference is not caused by the day's changes.** All three restoring values
  set leaves the routes 3,346 lines apart, as without them; read-stray off brings them to 0.

## 3. What fixing changes in the output, and what needs a run on rick

| # | output moves | where it shows |
|---|---|---|
| 1 | `call-from-alignments` with a parameters file holding `[misplacement]` rows, which every `estimate-parameters` run writes for samples of 15 reads a position or more. `call-from-psps` is unchanged | every direct-route run on HG002 and HG06807 with a fitted file |
| 2 | cohort runs only: a sample with fewer complete reads of the longer allele than of the spelling is not re-read. **No change at one sample**, so the HG002 and HG06807 single-sample results stand | multi-sample runs (tomato) |
| 3 | the misplacement tables of whole-genome deep samples, where sites are sampled with weights above 1 | HG002 and HG06807, whole genome |
| 5 | loci with both a one-base and a longer indel allele | HG002 and HG06807 indels |
| 6 | QUAL at SNP records whose indel candidate no genotype names | HG002 and HG06807 SNPs, QUAL |
| 8 | the sites a deep read group sets aside, above about 1,000 reads with a class rate above 0.2 | 300× corner; not in the 30× runs |
| 9 | read groups with no read on the first pass's blocks | rare |
| 21 | records with two disagreeing Phred-0 mates | rare |
