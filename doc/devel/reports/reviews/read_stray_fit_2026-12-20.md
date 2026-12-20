# Code review: the read-stray model's fitting half, 2026-12-20

*First code review of the read-stray model, merged into `principled` by 092cb7b2 (first parent 31467a48,
second a446169c). This half covers where the numbers are measured, fitted and stored: the read class
(`src/read/read_class.rs`), the read's own weight under `ReadStray::On` (`src/read/misplacement.rs`,
without the soft-clip switch and the indel read-end hook), `prepared_read.rs`, `quality_errors.rs`,
the first pass's shape measurement (`base_quality_recalibration/first_pass.rs`, `position.rs`), the
table's fit (`parameter_estimation/misplacement_table.rs`), the census's site sample (census version 6:
`joint/census.rs`, `census_file.rs`, `run/misplacement_sites.rs`), `E[1 − p]`
(`joint/reference_in_foreign.rs`, `leave_one_out.rs`, `joint/fit.rs`), the deep read groups' fit in
`estimate-parameters` (`cli/estimate_parameters/misplacement.rs`), the `[misplacement]` section of the
parameters file (format 15), and psp 1.6/1.7 (`psp/record.rs`, `header.rs`, `recalibration_section.rs`,
`locus_generation/pileup/shared_differences.rs`, the class tally in `open_record.rs`). Line numbers are
at HEAD of `review-principled` (ad0be32c). Nothing was built or run: every finding is reasoned from the
code, and each test below is written to be run, not yet run.*

## Summary

**The arithmetic is careful: every probability is formed in log space, the class code is a tested
bijection, the psp and census encodings refuse what no walk writes, and the fit is deterministic. Two
defects change the default path's tables.** A sample is called deep, and fitted from its own reads
alone, by its whole depth, but each read group is fitted from its own reads only, so a 30x sample
sequenced over eight lanes is fitted at about 4 reads a site, the depth the spec says this fit
cannot handle. And the bar of 100 reads a class needs before it keeps its own rate is compared
against reads *weighted by how many sites each kept site stands for*, so on a whole genome a class
seen in two reads can pass it and be fitted at a chance of one half.

| severity | finding | where | shown by |
|---|---|---|---|
| Major | Deep is judged per sample; the fit runs per read group on that group's reads alone | `psp_caller.rs:307`, `misplacement_sites.rs:139–146`, `estimate_parameters/misplacement.rs:156–197` | reasoned; spec's own measurement |
| Major | The 100-read bar counts reads multiplied by the site sample's weight (up to ~64 on a genome) | `misplacement_table.rs:249`, `:262`, `:604`, `:629`, `:488` | test A |
| Minor | The fit stops at the first round whose likelihood falls; the rate update is not an EM step, so that can be early | `misplacement_table.rs:292` | reasoned |
| Minor | The Poisson tail is summed over 200 terms only; a site far below its expected reference count is set aside | `misplacement_table.rs:501–517` | test B |
| Minor | A read group with no read on the first pass's blocks gets top MAPQ 0 and "unpaired", not the fallback shape | `read_class.rs:351–365`, `position.rs:202` | test C |
| Minor | `E[1 − p]` counts positions no other sample covers, each as 1/4 | `reference_in_foreign.rs:172–182`, `leave_one_out.rs:12–13`, `:42–46` | test D |
| Minor | The spec's check against hybrids before a foreign share is reported is not built | spec §5.2 (`read_stray.md:696`) | — |
| Minor | `estimate-parameters` decodes eight samples at a time whatever their read-group count | `estimate_parameters/misplacement.rs:43` | reasoned |
| Minor | A census site's base error is not checked on decode; NaN reaches the fit and the TOML | `census_file.rs` (decode of the sites section) | reasoned |
| Minor | `Misplacement::fitted_by` is quadratic in rows × class rows | `parameters_file/mod.rs:1494–1508` | reasoned |
| Minor | The deep threshold of 15 was not measured for this fit | `misplacement_table.rs:700` | — |
| Minor | Research only: an absent fingerprinted class is scored at its stated MAPQ, below its plain class | `calling/read_stray.rs:288–300` | reasoned |
| Nit | The set-aside loop stops when the *count* repeats, not the set | `misplacement_table.rs:462` | — |
| Nit | A fit with no site runs all 300 rounds | `misplacement_table.rs:292` | test E |
| Nit | Stale "off by default" and "under `PVC_READ_STRAY=on`" docs | `misplacement.rs:41`, `:241–243`; `parameters_file/mod.rs:704–708`; `to_toml.rs:663` | — |
| Nit | The table's class indices duplicate `ReadClassCode`'s with no test tying them | `misplacement_table.rs:57–74` | test F (a guard) |

## Findings

### Major

- `src/run/psp_caller.rs:307`, `src/run/misplacement_sites.rs:139–146`,
  `src/cli/estimate_parameters/misplacement.rs:156–197` — **[Major] A sample is judged deep by its
  whole depth, but each of its read groups is fitted from that read group's reads alone**
- **Confidence:** High that the code does this; the size of the harm is reasoned, not measured.
- **Problem:** the route is `SampleRoute::of(recalibration.mean_depth, samples)` (`psp_caller.rs:307`),
  the sample's mean over every read group. The census keeps a separate site sample for each read group
  (`misplacement_sites.rs:139–146`, one `FitSite` per read group holding that group's reads only, with
  `SitePrior::Shared`), and `estimate-parameters` fits each one alone (`fit_own_reads(&sites, …)`,
  `estimate_parameters/misplacement.rs:196`). The genotype each site is fitted against is therefore inferred from that read
  group's reads only. A 30x sample sequenced over eight lanes (one read group a lane, the usual layout)
  is "deep", yet each lane's fit sees about 4 reads a site.
- **Why it matters:** this is the case the spec rules out. §3.3 (`read_stray.md:354–356`): "At about 3
  reads a site, one stray reference read is explained almost as well by calling the site
  heterozygous. The 3x fit put almost no misplacement on reads with the mate in place: 25 to 35 Phred,
  against a truth of 13 to 19." The spec's own definition of a settled site (`read_stray.md:121`) takes
  the genotype "from the sample's own other read groups when they are deep", which this code does not
  do. The scorer that filters the sites first has the same limit and its doc says so
  (`census_site_copies.rs`, "One read group at a time"; plan `read_stray_floor_in_census.md:838–844`,
  which records the lost sites but not the fit's depth). HG002, the data every measurement here was
  made on, has one read group, so nothing measured so far would show it.
- **A note on testing it:** a simulation will not show it. In `simulate` the model is exactly the fit's
  own, and the rate learned from AA sites is a fixed point in expectation at any depth, so a planted
  table is recovered at 4 reads a site given enough sites. The failure at 3x was on real reads, where
  reference bias and copies the reference lacks make the model wrong. The check is a measurement:
  HG002 30x split into eight read groups by a hash of the read name, fitted as is, against the
  one-read-group table.
- **Suggested fix**, in order of cost: (a) judge the route per read group, by each read group's own
  depth (sum of its reads over the first pass's positions), so a lane under 15x goes to the
  settled-sites route; cheap, but in a single-sample run it leaves every lane without a table. (b) Key
  the census sites by position across the sample's read groups (the key, `misplacement_sites.rs:121`,
  is already the same in every read group) and give each read group's site the genotype weights from
  the sample's other read groups, `SitePrior::Settled`-like; this is what the spec's definition of a
  settled site asks for, and costs the census a position key per site.

- `src/parameter_estimation/misplacement_table.rs:249`, `:262`, `:604`, `:629`, `:488` — **[Major] The
  100-read bar counts reads multiplied by the site sample's weight**
- **Confidence:** High (test A should fail as the code stands).
- **Problem:** a deep read group's sites are a sample: each tier keeps at most 50,000 sites, and each
  kept site stands for `2⁶⁴ / cutoff` sites (`weight_of_a_site_kept_below`, `:822`), a power of two. The
  E-step multiplies the posterior by that weight (`:249`) before it counts a class's reads
  (`aa_reads`, `:262`), so `ClassFit::reads` is a weighted count, though its doc (`:170–171`) says
  "each site's reads times its AA posterior". `table_of` then compares it with `MIN_CLASS_READS = 100`
  for the floor (`:604`) and for each class (`:629`, and the pooled fallbacks after it), and
  `site_improbable_under_aa` does the same (`:488`). On a human genome at 30x, about 3 million
  two-allele SNP sites fall in the top-MAPQ tier, so each kept site there weighs about 64; the other
  tier weighs less but still several. A class seen in two reads at the fit's sites then counts 128.
- **Concrete input:** 2,001 alternative-homozygous sites of 30 top-class reads, weight 64, one of them
  with two MAPQ 30–39 reads whose mate is elsewhere, one showing the reference. The class is
  `Fitted` at a chance of about 0.5, from those two reads.
- **Why it matters:** the classes that are thin at the fit's sites are the rare ones: MAPQ bands with
  the mate elsewhere, unpaired reads in a paired library, and every fingerprinted class. Each gets a
  chance from a handful of reads and applies it to every read of that class in the genome. The spec's
  rule (§3.2, `read_stray.md:235`) is about reads, and its pooling order exists for exactly these
  classes. The class rows also record the weighted count as `reads`, so the file overstates the
  evidence.
- **Suggested fix:** carry an unweighted count beside the weighted one: in the E-step add
  `posterior_unweighted[2] · reads` to a second vector, store it as `ClassFit::reads_seen`, and compare
  that with `MIN_CLASS_READS` at `:488`, `:604`, `:629`–`:638`; keep the weighted counts for the rate
  itself. Write `reads_seen` to the class row. Cost: one vector in the fit, one field; it changes the
  tables of whole-genome deep samples, so the cross-platform pins move.
- **Test A**, in `parameter_estimation::misplacement_table::tests` (uses the module's own items):

  ```rust
  /// Review: a class seen in two reads at the fit's sites does not keep its own rate, however many
  /// sites each kept site stands for.
  #[test]
  fn review_a_class_of_two_sampled_reads_is_not_fitted_on_its_own() {
      let top = class_index(TOP_MAPQ_PART, IN_PLACE);
      let thin = class_index(3, 1); // MAPQ 30–39, mate elsewhere
      let read = |class, reference, alternative| ClassReads {
          class,
          reference,
          alternative,
          error: 1e-3,
      };
      // A tier whose cutoff halved six times: each kept site stands for 64.
      let weight = 64.0;
      let mut sites: Vec<FitSite> = (0..2_000)
          .map(|_| FitSite {
              prior: SitePrior::Shared,
              reads: vec![read(top, 0, 30)],
              weight,
          })
          .collect();
      sites.push(FitSite {
          prior: SitePrior::Shared,
          reads: vec![read(top, 0, 30), read(thin, 1, 1)],
          weight,
      });
      let fit = fit_read_group(&sites);
      let table = table_of(&fit, &[&fit], 60, true);
      let entry = table.entries[thin];
      assert!(
          entry.is_none_or(|e| e.warrant == ClassWarrant::Stated),
          "two reads at the fit's sites ({:?}), yet {entry:?}",
          fit.classes[thin]
      );
  }
  ```

  Expected today: `Some(TableEntry { chance: ≈0.5, warrant: Fitted, reads: 128.0 })`. With the fix the
  class, its MAPQ band and the sample all hold two reads, so the entry is `None`.

### Minor

- `src/parameter_estimation/misplacement_table.rs:292` — **[Minor] The fit stops at the first round whose
  likelihood falls, and with the rate learned from AA sites alone a fall can come early**
- **Confidence:** Medium (reasoned).
- **Problem:** the loop breaks when `ln_likelihood − last < 1e-7 · |ln_likelihood|`, which is also true
  whenever the likelihood *falls*. In true EM it never falls. Here the misplacement rate is updated from
  the AA genotype alone (spec amendment of 2026-12-14), which is not the step that maximises the
  likelihood: the spec reports that the likelihood-maximising fit put the top class at 3 in 1,000 and
  the AA-only rule at 3.4 in 10,000. Moving the rate toward the AA-only value from the start of 1 in
  1,000 moves it away from the likelihood's maximum, so once the other parameters have settled, a round
  can lower the likelihood and end the fit before the rate has converged.
- **Why it matters:** the reported rate would then depend on the starting value and on how fast the
  other parameters settle, not only on the data. The HG002 figures in the spec were made with this
  code, so they include whatever this does.
- **Suggested fix:** stop on the largest relative change of the rates (and shares) between rounds, not
  on the likelihood; keep the likelihood for the report. A test: record `fit.rounds` on the 30x
  simulation and assert the rates move less than 1e-6 relative between the last two rounds, which
  needs the fit to expose its last change (a field on `ReadGroupFit`).

- `src/parameter_estimation/misplacement_table.rs:501–517` — **[Minor] The Poisson tail is cut at 200
  terms, so a site with fewer reference reads than expected is set aside**
- **Confidence:** High (test B should fail).
- **Problem:** `poisson_at_least(k, mean)` sums the terms from `k` to `k + 199`. Where the mean lies above
  `k + 200` it misses nearly all of the mass, and returns about `P(k ≤ X < k + 200)`, tiny, for what is
  really close to 1. `site_improbable_under_aa` then sets the site aside as improbable.
- **Concrete input:** a class fitted at 0.3, a site with 300 reference and 1,700 alternative reads of
  that class. The expected reference count is about 600; `P(X ≥ 300)` is about 1, but the function
  returns about 2 in 100,000, below `SET_ASIDE_TAIL`.
- **Why it matters:** it needs a class rate above about 0.2 and a site of a thousand reads or more, so
  it sits in the 300x corner the caller has to handle. Cheap to fix.
- **Suggested fix:** return 1 when `mean ≥ k` (the only question asked is "is `k` improbably high"),
  or sum until the terms fall past the mode.
- **Test B**, in `parameter_estimation::misplacement_table::tests` (uses `fit_with`):

  ```rust
  /// Review: a site with half the reference reads its class rate predicts is not improbable.
  #[test]
  fn review_a_site_below_its_expected_reference_count_is_not_improbable() {
      let tail = poisson_at_least(300, 600.0);
      assert!(tail > 0.99, "P(X ≥ 300) at mean 600 is {tail}");
      let k = class_index(2, IN_PLACE);
      let fit = fit_with(&[(k, 10_000.0, 0.3)]);
      let reads = [ClassReads {
          class: k,
          reference: 300,
          alternative: 1_700,
          error: 1e-3,
      }];
      assert!(!site_improbable_under_aa(&reads, &fit, 60));
  }
  ```

- `src/read/read_class.rs:351–365`, `src/base_quality_recalibration/position.rs:202`,
  `first_pass.rs:168–169` — **[Minor] A read group with no read on the first pass's blocks gets top MAPQ 0
  and "unpaired", not the fallback shape its doc promises**
- **Confidence:** High (test C should fail).
- **Problem:** the first pass registers every declared read group before counting
  (`first_pass.rs:168–169`), which pushes an empty `MappingTally` (`position.rs:202`). Its shape is
  `top_mapq: 0` (`unwrap_or(0)`, `read_class.rs:360`) and `paired: 0 > 0 = false` (`:363`).
  `ReadGroupShape::FALLBACK`'s doc (`read_class.rs:203–205`) says read groups "the first pass met no
  read of" get top MAPQ 60 and paired. The same shape comes out for a read group whose every read has
  MAPQ 255.
- **Why it matters:** with a top of 0 every read is `MapqClass::Top` (`read_class.rs:141`), so the read
  group's reads lose their MAPQ bands; with `paired = false` the floor is read from the top *unpaired*
  class (`misplacement_table.rs:590`), which a paired library does not fill, so the read group gets no
  table, and at calling each observation is scored at the stated chance of its reads' *mean* MAPQ, so a
  MAPQ-20 read among nine at 60 is charged as if at 56. The read groups this happens to are the ones
  with too few reads to reach the first pass's sample of the genome, so the reads affected are few.
- **Suggested fix:** in `MappingTally::shape`, return `ReadGroupShape::FALLBACK` when no read was counted
  (`top_mapq.is_none()`), or drop the read group from `shapes()` so `misplacement_shapes` gives it the
  fallback.
- **Test C**, in `base_quality_recalibration::position::tests` (uses `GROUP_A`):

  ```rust
  /// Review: a read group the first pass met no read of is classed against the fallback shape.
  #[test]
  fn review_a_read_group_with_no_read_on_the_blocks_gets_the_fallback_shape() {
      let mut tally = SampleTally::default();
      tally.add_read_group(GROUP_A);
      let (group, shape) = tally.shapes()[0];
      assert_eq!(group, GROUP_A);
      assert_eq!(shape, ReadGroupShape::FALLBACK);
  }
  ```

  Expected today: `top_mapq: 0, paired: false`.

- `src/parameter_estimation/joint/reference_in_foreign.rs:172–182`,
  `src/parameter_estimation/leave_one_out.rs:12–13`, `:42–46` — **[Minor] `E[1 − p]` counts a position no
  other sample covers, as 1/4**
- **Confidence:** High (test D should fail).
- **Problem:** `E[1 − p]` is the chance a contaminant lacks a variant the deep sample carries on both
  copies; it is averaged over the census positions where the sample's reads say alternative
  homozygote, each position contributing one minus the cohort's frequency with the sample left out.
  Where only the sample itself has reads, `covered` is 1, `frequency_without_sample_unbounded` returns
  the frequency unchanged (`leave_one_out.rs:42–46`, no one is left), about 1, and the clamp to
  `[1/(4N), 1 − 1/(4N)]` with `N = 1` (`:12–13`) turns it into 0.75. The position counts as 1/4. The
  clamp also biases small cohorts generally: with `N = 2`, a position both samples are homozygous at
  counts 1/8 instead of near 0.
- **Why it matters:** a deep sample beside shallow ones meets such positions wherever the shallow
  samples have no read (5 in 100 positions at 3x, more at 1x). `s = φ / E[1 − p]`, so a mean pulled
  toward 1/4 changes the foreign share. The effect is a weighted mix and modest; it is wrong at
  one sample's worth of evidence, which the design principles single out.
- **Suggested fix:** skip positions with `covered[index] < 2` in the final loop; consider the unbounded
  leave-one-out there, guarding the division in `foreign_share` (already `max(1e-12)`, then capped at ½).
- **Test D**, in `parameter_estimation::joint::reference_in_foreign::tests` (uses `section`, `measured`,
  `DEPTH`):

  ```rust
  /// Review: a position no other sample has reads at says nothing about another person's alleles.
  #[test]
  fn review_a_position_no_other_sample_covers_is_not_counted() {
      let edges = DepthBinEdges::for_census();
      // Sample 1 walked position 1 only, all reference; position 0 it never reached.
      let mut depth = PackedDepthCodes::never_walked(2);
      depth.set(1, DepthCode::Binned(edges.bin_for(DEPTH)));
      let other = GenericEvidence::from_parts(depth, Vec::new());
      // Sample 0: homozygous for the alternative at position 0, reference at position 1.
      let out = measured(&[section(&[30, 0]), other], &[true, false]);
      assert_eq!(
          out[0],
          ReferenceInForeign::UNMEASURED,
          "no other sample has reads where sample 0 is homozygous: {:?}",
          out[0]
      );
  }
  ```

  Expected today: `expected: 0.25, positions: 1`.

- spec `read_stray.md:696` — **[Minor] The check against hybrids is not built.** §5.2 keeps from the
  contamination fit "a share is reported only if a heterozygote excess does not explain the same reads
  as well". `rows_of` (`estimate_parameters/misplacement.rs:264–266`) writes `foreign_share` wherever
  there is a floor. The floor is read at homozygous-alternative sites, where heterozygosity does not
  enter directly, so the check may well be unnecessary; but nothing says so. Either build it or amend
  §5.2 to say why the floor-based share does not need it.

- `src/cli/estimate_parameters/misplacement.rs:43` — **[Minor] The decoding band is eight samples,
  whatever their read-group count.** Its doc sizes it as "a band of eight single-library samples holds
  about a quarter of a gigabyte". `with_misplacement_sites` decodes every read group of the band at
  once (`census.rs`, `CohortCensusEvidence::with_misplacement_sites`). By the doc's own figure, eight
  samples of 16 lanes each hold about 128 read groups, near 1 GB decoded before the fit's per-thread
  copies (`fit_sites` clones every site, `fit_own_reads` clones the kept ones each round). Reasoned,
  not measured. Fix: cut bands by read groups (or by section bytes from the census directory).

- `src/parameter_estimation/joint/census_file.rs`, `decode_misplacement_sites` — **[Minor] A site's base
  error is not checked on decode.** Structure is refused when wrong, values are not: a NaN or negative
  `error` from a damaged file goes into `read_probabilities`, gives a NaN likelihood that never meets
  the stop rule (300 rounds), and NaN rates; `format!("{:?}")` then writes `NaN` into the TOML
  (`to_toml.rs`, `a_misplacement_class_row`), which TOML does not accept, so the failure surfaces as
  an unreadable parameters file far from its cause. Fix: refuse an error outside `(0, 1)` or not
  finite as `CensusError::Malformed`, as the structure checks do.

- `src/calling/parameters_file/mod.rs:1494–1508` — **[Minor] `fitted_by` scans every read-group row for
  every class row.** At a thousand samples of five read groups with about 20 class rows each, that is
  100,000 × 5,000 comparisons of a sample name and an index, done each time the first pass or calling
  splits the section. Reasoned. `ReadStrayParameters::from_section` (`calling/read_stray.rs:170–181`,
  the other half's code) has the same shape over samples. Fix: build a `BTreeSet<(&str, u32)>` of the
  kept rows first.

- `src/parameter_estimation/misplacement_table.rs:700` — **[Minor] The deep threshold of 15 is the
  recalibration's, not measured for this fit.** The spec's evidence is 30x (works) and 3x (fails);
  §9 lists 5x, 10x and 15x for HG002, and I found no record of those runs. At exactly 15.0 the route is
  `OwnReads` (`>=`, `:722`), and the mean depth is the first pass's reads a position after the mate
  rule, so a sample at "15x" by the sequencer's count may land either side. Worth one downsampled run
  at 10x and 15x before the threshold is treated as settled.

- `src/calling/read_stray.rs:288–300` with `misplacement_table.rs:633–637` — **[Minor, research switch
  only] An absent fingerprinted class is scored at its stated MAPQ, below its plain class's fitted
  rate.** `ln_aligner_placed` falls back to `stated_ln_placed` where the table has no entry. A
  fingerprinted read is more likely misplaced than its unfingerprinted neighbour, yet where its class
  had no reads at the fit's sites it is scored at, say, 3.5 in 10,000 (MAPQ 34.5) while the plain
  MAPQ 30–39 class is fitted at 3 in 100. Off by default: reads are fingerprinted only under
  `PVC_FINGERPRINT_OWN` (`shared_differences.rs:52–80`). Fix when the fingerprint is adopted:
  fall back to the unfingerprinted class's entry.

### Nits

- `misplacement_table.rs:462` — the set-aside loop stops when the *number* set aside equals the last
  round's, while its doc (`:399–400`) says "until the sites kept stop changing". Two different sets of the
  same size end the loop. Compare a sorted list of indices, or say "count" in the doc.
- `misplacement_table.rs:292` — with no site, `ln_likelihood` is 0 every round and `0 − 0 < 0` is false,
  so the fit runs all 300 empty rounds. Harmless; a read group with no site is common (every
  `no_floor` row). **Test E**, in `misplacement_table::tests`:

  ```rust
  #[test]
  fn review_a_fit_with_no_sites_stops_at_once() {
      assert!(fit_read_group(&[]).rounds < MAX_ROUNDS);
  }
  ```

- Stale documentation, from before `ReadStray::DEFAULT` became `On`: `misplacement.rs:41` ("Off by default
  until calling reads the table") and `:241–243`; `parameters_file/mod.rs:704–708` ("read by calling
  under `PVC_READ_STRAY=on` … calling reads the first pass's rows only, until step 3", which was built);
  the file's own note, `to_toml.rs:663` ("Read by calling under PVC_READ_STRAY=on"), which also leaves
  out the `pooled_over_fingerprinted` warrant.
- `misplacement_table.rs:57–74` repeat `ReadClassCode`'s layout (`read_class.rs:224–243`) — 26 for the
  top part, 3 placements, the fingerprint offset — with nothing tying them; `calling/read_stray.rs:222`
  repeats it a third time. A guard, **test F**, in `misplacement_table::tests` (passes today):

  ```rust
  #[test]
  fn review_the_table_s_class_indices_are_the_read_class_codes() {
      use crate::read::read_class::{MatePlacement, ReadClassCode};
      assert_eq!(CLASSES, ReadClassCode::COUNT);
      assert_eq!(FINGERPRINTED, usize::from(ReadClassCode::FINGERPRINT_OFFSET));
      assert_eq!(PLACEMENTS, MatePlacement::COUNT);
      assert_eq!(IN_PLACE, MatePlacement::InPlace.index());
      assert_eq!(UNPAIRED, MatePlacement::Unpaired.index());
      assert_eq!(
          class_index(TOP_MAPQ_PART, IN_PLACE),
          usize::from(ReadClassCode::TOP_IN_PLACE.0)
      );
      assert_eq!(
          class_index(TOP_MAPQ_PART, UNPAIRED),
          usize::from(ReadClassCode::TOP_UNPAIRED.0)
      );
  }
  ```

- `shared_differences.rs:175` — `annotate` skips the reference sequence, so the psp's 1.7 masks cover
  variant sequences only, while spec §3.5 item 1 (`read_stray.md:573`) says the reference is listed too.
  §3.5 is still marked proposed and the fingerprint prototype has its own path
  (`fingerprinted_chains`, which does include the reference); the spec should say which the psp holds.

## Across the range

- **One sample, deep.** Fitted from its own reads; `E[1 − p]` is the stated 1/3 (`reference_in_foreign.rs:84`),
  so `s = 3φ`. Sound, subject to the per-read-group finding when the sample has several lanes.
- **One sample, shallow.** `ShallowAlone`: no row, every table absent, MAPQ stated. Sound, as the spec says.
- **At the threshold.** One function decides deep or not for both commands
  (`OpenPspCohort::misplacement_shapes`, `psp_caller.rs:288`), so `estimate-parameters` and the first
  pass cannot disagree; a file lacking a deep read group's `estimate_parameters` row is refused
  (`call_from_psps/misplacement.rs:49–90`). Exactly at 15.0 a sample is deep. The threshold itself is
  unmeasured for this fit (Minor above), and "deep" should be a property of the read group (Major above).
- **3 reads a site.** Not this half's fit except through the multi-lane case. The settled-site counts
  (`SettledTally`) are unweighted, so the weighting finding does not reach them.
- **Hundreds of reads.** The EM's arithmetic is in logs and floored at `1e-300`; the only failure found is
  the Poisson tail (Minor above).
- **Thousands of samples, hundreds of read groups.** Per read group the census keeps at most 100,000
  sites, about 17 bytes a class entry on disk, so a few MB a read group; the fit is per read group and
  runs in parallel. The parameters file grows by about 150 bytes a class row, so 1,000 samples of five
  read groups and ~20 classes is near 15 MB of TOML. The decoding band and the quadratic row filter
  (Minors above) are the two places that grow faster than linearly or without a bound in read groups.

## What I checked and found sound

- **Read class.** `ReadClassCode` is a bijection over the 162 codes and its test enumerates them
  (`read_class.rs:817–878`); bands stop one below the top (Bowtie2's 42, novoalign's 70); MAPQ 255 is
  left out of the top and classed with it; MAPQ 250–254 fall in band 25 (`:249`); `quantile_of` is the
  ⌈q·n⌉-th length; `scaled_to` keeps the classes summing to the cap by largest remainder, ties by code,
  and its test covers every cap 0–15.
- **The read's weight under `On`** (`misplacement.rs:855–873`): `d` carries `π` alone, the error is the
  base error floored at `min(d, 1/1000)`; `misplaced_of_odds` and `placed_of_odds` never overflow and
  clamp to `[−30, 0]`.
- **psp 1.6/1.7.** The read-class field writes a default class once a record and lists only the
  observations that differ; the decoder refuses unknown codes, unsorted or repeated classes, an
  observation listed twice, and classes not summing to the observation's reads and MAPQ
  (`record.rs`, `decode_read_classes`); masks are refused past their list's width or beyond one a read.
  Varint readers on both sides (`record.rs:2141`). A 1.5 or 1.6 psp is refused (`header.rs`).
- **Census version 6.** The site section is refused under another bound, with a bad cutoff flag, more
  sites than the bound, more classes than exist, or a class past them; a version-5 census is refused;
  the fit from a decoded section equals the fit from memory to the bit (test in `census_file.rs`).
- **The site sample.** Inclusion depends only on a hash of the position (`misplacement_sites.rs:121`), so
  the sample does not depend on read order; each kept site's weight is the inverse of its inclusion
  chance, so the fit sees the genome's proportions.
- **Determinism.** One sequential walk a sample feeds the gatherer (`gatherer.rs:856`); the read groups
  are fitted independently in parallel and sorted before writing (`estimate_parameters/misplacement.rs:205`,
  `:241`); maps are `BTreeMap`; every `ln`, `exp`, `powf` goes through `crate::float`. Nothing found that
  depends on thread count, hash-map order or sample order beyond the cohort's fixed order.
- **The table.** The floor is taken off every class, no class goes below the aligner's stated chance at
  its middle MAPQ, the top in-place class keeps its stated value, a read group without a floor has no
  entry at all, and the pooling order is the spec's (§3.2, §3.5).
- **Parameters format 15.** A format-14 file reads its rows as the first pass's; validation refuses an
  `estimate_parameters` row in a format-14 file, without its `E[1 − p]`, or with one outside (0, 1], a
  first-pass row claiming `own_reads` or a share from format 15, and two rows for one read group.
  Calling refuses a chance outside [0, 1] and a share outside [0, ½] (`calling/read_stray.rs:184–240`).
- **`E[1 − p]`** is measured once a run inside the joint fit from sections already lent, holds about 30
  bytes a position, and is skipped for a cohort of one.

## Out of scope

`src/calling/read_stray.rs` and the likelihood that reads the table belong to the other half; two
remarks on it are above because they follow from this half's output.

## Overall view

The fitting code is tidy and its encodings are defended well; most of the open risk is in what the
fit is fed. The weighting finding is a one-field fix with a test. The per-read-group finding is a
design question the spec already answered ("from the sample's own other read groups"), and the code
should follow it before a multi-lane deep sample is trusted; it needs one measurement on HG002 split
into lanes to size it. The rest are small: a stop rule, a truncated tail, an empty read group's shape,
a leave-one-out with no one left.
