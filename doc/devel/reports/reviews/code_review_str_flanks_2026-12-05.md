# Code review: STR records and flank handling, ab1ccee6..fa13b81c (2026-12-05)

Area `str_flanks`. Scope: the STR window of 6 flank bases and what grew around it — the writer's
split of an STR record into a repeat record and flank records (`src/vcf/str_split.rs`), the
flank-and-repeat candidates (`src/calling/allele_candidates/flank_and_repeat_candidates.rs` and
their use in `ssr.rs`), the flank-change prior (`src/calling/genotype_prior/flank_change.rs`), the
hidden-duplication filter's flank records (`src/run/paralog_filter/flank_changes.rs`, passes one to
three), the window masking in `src/locus_generation/ssr.rs`, the widening in `region_typing`, the
analysed-region growth in `src/run/segments.rs`, and the removal of `tract_edge.rs` and
`tract_edge_length_changes.rs`. Every citation is at fa13b81c.

**Overall.** The area is in good shape for how much it changed. The split, the prior and the
candidates each do what their commit and report say, are deterministic (no iteration over a
`HashMap`, sorted `BTreeSet` output, `crate::float` for every transcendental), and are tested on
their main shapes. I found one defect that writes a wrong value, confirmed by a failing test: a
flank record written for a flagged window gets `QUAL` 0 whenever any allele of the window has an
indel in a flank. The rest are smaller: an ordering choice that matters only at large cohorts, a
missing guard, a prior that double-charges one shape of multi-allelic flank, and counting and
performance notes.

## Major

- `src/run/paralog_filter/flank_changes.rs:380` — **[Major]** One allele that does not cut cleanly
  sets the flank record's `QUAL` to 0 and drops its `GP`/`PL`
- **Confidence:** High — confirmed by a failing test.
- **Problem:** `flank_rows` returns `None` for every sample as soon as *any* window allele has no
  flank (`flank_of_allele` holds a `None`, i.e. `cuts_cleanly` is false: an indel in a flank). With
  no rows, `log_probability_reference` is 0 for every sample (line 325–327), so `log_no_carrier`
  stays 0 and the site quality at line 262 is `−10·log₁₀(1) = 0`. Concrete input: a window record
  with alleles `CAGAAAAAAAATCG` (reference), `CTGAAAAAAAATCG` (left-flank SNP, clean) and
  `CAAAAAAAAATCG` (flank deletion, unclean); one sample called `1/1` at posterior 0.999. The left
  flank record calls the sample `1/1` and is written with `QUAL` 0. The writer's split then
  atomises it (`str_split.rs:549`), and its pieces' `QUAL` is the minimum of that 0 and the
  posteriors it cannot read, so 0 again.
- **Why it matters:** these are exactly the records written because the filter dropped (or tagged)
  their window, so they carry the only call of a well-supported flank SNP there. A `QUAL` of 0 on a
  confident homozygous call is wrong, and any downstream `QUAL` filter removes it.
- **Test:** `review_an_unclean_allele_does_not_zero_the_flank_record_quality`, appended to
  `src/run/paralog_filter/flank_changes/tests.rs` in worktree
  `/Users/jose/devel/pop_var_caller-review-str_flanks`. Output:
  `a sample homozygous for the flank SNP at posterior 0.999, yet QUAL 0`.
- **Suggested fix:** compute the no-carrier probability from the window rows directly instead of
  from the folded rows, so an unclean allele does not throw the whole row away. For each sample,
  sum the window posteriors of genotypes whose every allele has flank 0 *or* no flank. That counts
  an unclean allele as carrying no change on this side, which is the cautious reading for `QUAL`.
  Use the folded rows only where they exist:
  ```rust
  // in flank_column, replacing the rows-based log_probability_reference
  let log_probability_reference = column.genotype_rows.as_ref().map_or(0.0, |rows| {
      let table = GenotypeTable::build(rows.ploidy, flank_of_allele.len());
      let p: f64 = table.view().genotype_allele_counts()
          .chunks_exact(flank_of_allele.len())
          .zip(rows.posteriors.iter())
          .filter(|(counts, _)| counts.iter().zip(flank_of_allele)
              .all(|(&copies, flank)| copies == 0 || matches!(flank, None | Some(0))))
          .map(|(_, &p)| p)
          .sum();
      crate::float::ln(p.max(f64::MIN_POSITIVE))
  });
  ```
  The open question for the owner: should a sample carrying an unclean allele count towards
  "no carrier" (as above), or should the record fall back on the window's `QUAL` when any rows are
  missing? Either is better than 0.

## Minor

- `src/calling/allele_candidates/ssr.rs:1226` — **[Minor]** Offered flank-and-repeat sequences fill
  the cap's leftover room in byte order, not by support
- **Confidence:** Medium (the order is certain; how often the room runs out is not measured).
- **Problem:** `combined` comes from `flank_and_repeat_candidates`, whose output is a `BTreeSet`
  sorted by bases (`flank_and_repeat_candidates.rs:103`). Where more sequences are offered than the
  room left, the loop admits the ones whose bases sort first, so an `A`-rich misread pairing can
  take the last slot ahead of a pairing many samples' reads support.
- **Why it matters:** each sample contributes its own pairings, so the number offered grows with
  the cohort. At one to a few dozen samples the room rarely runs out; at thousands it can, and the
  outcome would then depend on spelling. That is the large-cohort end of the range in `CLAUDE.md`.
- **Suggested fix:** return each offered sequence with the number of samples (or carrier reads)
  that offered it, and admit by that count descending, bases as the tie-break. That is still
  deterministic at any thread count.

- `src/calling/allele_candidates/ssr.rs:1226` — **[Minor]** `combined` skips `can_score`, so a
  sequence holding an unknown base could be admitted
- **Confidence:** Low. Needs verification.
- **Problem:** every other admission path filters on `ground.can_score` (line 1142), which refuses a
  sequence holding `N` (line 1035). The offered sequences do not pass through it. Their flanks never
  hold `N` (`FlankTally::agreed` excludes them), but their repeat part is a crossing read's, taken
  from `standing` or a part that cleared the bar. A merge-table sequence with a sequencer `N` inside
  the repeat that reached the bar would be paired and admitted.
- **Suggested fix:** `if !ranked_table_indices.contains(&index) && ground.can_score(observation, index as usize)`.
  A unit test with two reads showing the same `N` inside the repeat decides whether it can happen.

- `src/calling/genotype_prior/flank_change.rs:101` — **[Minor]** A change is a whole flank
  spelling, so a base two alleles share is charged twice
- **Confidence:** High on the arithmetic; the effect on calls is not measured.
- **Problem:** `seen` keys a change by `(side, whole flank bases)`. Take allele 1 with left flank
  SNP X, and allele 2 with X and a second SNP Y. These are two changes: X (carriers {1}, 1 base)
  and XY (carriers {2}, 2 bases). Genotype 1/2 pays three base charges for two distinct bases, and
  the cohort relaxation `c` of X ignores allele 2's carriers. The module says "once per change, not
  once per copy", and that holds for the common shape: one flank SNP with several repeat lengths
  is one spelling, one change.
- **Suggested fix:** key changes per substituted base (side, column, letter) where the flank keeps
  the reference length, keeping the whole spelling only for a flank of another length. Low
  priority: it needs two different flank changes on one side of one window.

- `src/run/records.rs:837` — **[Minor]** Flank reads are built and carried for every bundle record,
  whether or not the hidden-duplication filter runs
- **Confidence:** Medium. Needs verification of how many records are in flight at once.
- **Problem:** `flank_reads_by_sample` makes one `SampleFlankReads` per covering sample (two `Vec`s
  of boxed byte strings plus counts, about 70 bytes before contents) for every STR bundle record.
  Only pass one of the filter reads it (`flank_changes.rs:185`). In a run that writes straight to
  the VCF it is built, held until the record is written, and dropped unread.
- **Why it matters:** the size grows with covering samples × bundle records in flight. At
  thousands of samples that is about 200 KB a record, and no memory estimate in the run (for
  example refinement's 1,350 bytes a walked record) counts it.
- **Suggested fix:** build it only when the filter parks records
  (`CalledRecordSink::ParkedOnTheSpill`), or drop samples whose `covering` is 0.

- `src/parameter_estimation/joint/census/writer.rs:530` (536381df, cda14209) — **[Minor]** A sample that carries a flank change leaves the stutter
  census at that tract
- **Confidence:** Medium.
- **Problem:** `add_tract` skips every read whose window flank differs from the reference wherever
  known. All the reads of a sample homozygous for a flank SNP are skipped, as are the
  flank-changed haplotype's reads in a heterozygote. That is the right call for the per-base
  denominator, but it also removes those reads from the length offsets. Their repeat slips just as
  often, so dropping them makes the census sample smaller without making it more accurate.
- **Question that decides it:** is excluding carriers from the offsets intended? If not, compare
  the read's flanks against the sample's own flank spelling, or cut the flanks by the run parse
  (as `flank_change.rs` does) and keep the read's tract.

## Nits

- `src/vcf/str_split.rs:250–255` — inside one round, a line can be degraded twice from a stale
  `placed` list (three records at one position: the middle one is degraded for each pair). It then
  skips its trimmed form, which might have fitted. Rebuild `placed` after each degradation, or
  degrade at most once per owner per round.
- `src/vcf/str_split.rs:131–132` — the comment says a line that steps back "is written as it came",
  but it starts a new cluster and can still be split or trimmed; only its *order* is kept.
- `src/region_typing/mod.rs:885` — `ssr_bundle_bp` now counts the widened region (hull plus up to
  12 window bases), while the segment branch above was changed to count the tract alone. The two
  counters no longer measure the same thing. The test at `mod.rs:3198` pins the widened figure, so
  this looks deliberate; a one-line note on `TypedRegionCounts::ssr_bundle_bp` would say so.
- `src/vcf/str_split.rs:124, 357–373` — every line in the file is decoded to a `String`, split into
  owned fields and rejoined by `strip_internal`, including lines with no internal key. The report
  measured +1.0% instructions at 315 samples. Checking `contains(INTERNAL_PREFIX)` on the raw line
  before splitting would skip almost all of that work.
- `src/vcf/writer.rs:206` — where the header declares no `PS` (ploidy other than two), the split
  writes a heterozygous window's pieces unphased. The haplotype linkage the window carried is then
  lost. That is expected, but `vcf_output.md` §3.4 could say so.

## Removed files

`tract_edge.rs` and `tract_edge_length_changes.rs`: nothing in `src` still names either, the
`AdjacentTract` plumbing went with them, and 3b0bfd97's lone-misread demotion (reviewed in the
previous round) went too. What they did still matters in one place. Issue 1's rules now apply
nowhere, including the sides of a segment that typing could not widen: `widen_str_ground` widens a
side by `min(6, gap − 15)`, so a repeat 15 to 20 bases from the next feature gets a partial window
or none. The window report (`two_alignments_fix_a_window_2026-12-01.md` §4) records this and
measured no change. No test now pins issue 1's behaviour at an unwidened side. The catalogue cases
are the only guard.

## Checked and fine

- `str_split`: the cluster boundaries, the fold of `GP` (sum), `PL` (best, renormalised) and `AD`
  over window genotypes; `REPCN` reordered to the written `GT` order through a non-monotone allele
  map; phase from an unphased window (each window allele is one haplotype, so pieces taken from it
  are phased); the `covered` positions in tag and drop mode; the empty-repeat anchor refused when
  the base before the repeat varies.
- `flank_change.rs`: the charge is ≤ 0 (θ ≤ 1), is added only on a seeded pass, and is cleared per
  locus in `prepare_for_locus` (`scratch.rs:344`). The leave-one-out `c` matches the loop's.
  At one sample it is `ln θ`.
- Spill offsets in `entries_for` point back at the window record for both "before" and "after"
  entries. Flank records stay out of the histogram, the bin rates and the posterior cut.
- `grown_over_str_ground`: growth cannot reach the next STR region, because STR regions never
  overlap. Regions that touch are merged. The two-runs-both-call trade-off is documented.
- `widen_str_ground`: two widened neighbours cannot overlap while `window ≤ clearance`.
- `table_with_offered` and `resolve_unknown_spellings` append to the table without renumbering, so
  every index taken before an append stays valid. `flank_deletion_of` returns `NONE` past the end of
  the table.

## Out of scope

None found that rises to a blocker.

## Cross-category observations

- `src/run/paralog_filter/pass_two.rs` / `windowed_prior.rs` — the bin-rate bisection (520f5cd8) is
  the duplication filter's, not this area's; I read it only for how flank records are excluded.
