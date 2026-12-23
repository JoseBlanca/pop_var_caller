# Code review: the route that fits the parameters file, 2026-12-23

*What `principled` added over `main` where the parameters file is fitted and stored:
`src/calling/parameters_file/`, `src/parameter_estimation/joint/`,
`src/parameter_estimation/misplacement_table.rs`, `src/cli/estimate_parameters/`,
`src/calling/census_site_copies.rs`, `src/calling/misplacement_collector.rs` and
`src/run/misplacement_sites.rs`: 7,562 lines added and 1,440 removed in 38 files
(`git diff main..principled --stat`). Line numbers are at `principled` 29ed3dc4. Branch
`review-params`. Tests were compiled and run in the dev container; the two probe tests quoted
below were pasted into the module, run, and removed.*

**Terms.** A read is **misplaced** when the aligner put it here though it came from another copy
the reference holds. `estimate-parameters` fits, for each read group of a sample read at 15 reads
a position or more (a **deep** sample), a **misplacement table**: for each **read class** — a band
of ten mapping qualities (20–29, 30–39, …) crossed with where the read's mate lies — the chance
that a read of that class is misplaced. It is measured at sites where the sample looks homozygous
for a variant: a misplaced read there shows the reference base. The rate of the top mapping
quality with the mate in place is the **floor**; three times the floor is the read group's
**foreign share**, its contamination. The sites come from a sample of at most 100,000 a read
group that `generate-psps` stores in the psp (the **census sites**). A sample under 15 reads a
position gets no row from `estimate-parameters`: in a cohort `call-from-psps`'s first pass fits it
from the other samples' genotypes, and alone it is scored at the mapping quality the aligner
states.

## 1. What earlier reviews covered, and what this one read

| code | covered by | read here |
|---|---|---|
| `misplacement_table.rs` (the fit, the table, the site sample) | `read_stray_fit_2026-12-20.md`, line by line; its tests run in `principled_2026-12-20_evaluation.md`; fixes a6d4f22f, d47a69ff, 02d9c006 | again, for the three leads |
| `joint/census.rs`, `census_file.rs` (census version 6), `run/misplacement_sites.rs` | the same review; fix 9c697282 | the panics only |
| `cli/estimate_parameters/misplacement.rs` | the same review (the floor fitted from the census, commit 62832742, is part of the merge 092cb7b2 it reviewed; it does not postdate it) | again, in full |
| `joint/reference_in_foreign.rs`, `leave_one_out.rs` | the same review (finding 10, deferred) | skipped |
| `calling/misplacement_collector.rs`, `calling/read_stray.rs` | `read_stray_calling_2026-12-20.md` | the collector's use of the table only |
| `joint/genetic_groups.rs`, `fit/inbreeding.rs`, the groups in `parameters_file/` | `genetic_groups_2026-12-21.md`, every test run | skipped |
| `joint/contamination.rs`, `joint/fit.rs` | the changes are the genetic groups' plumbing (reviewed 2026-12-21) and `E[1 − p]`'s | the diff, no finding |
| `parameters_file/` format 14 and 15: `validate.rs`, `to_toml.rs`, `mod.rs` | the fit review checked the format rules (who wrote a row, which format), not the values | in full for `[misplacement]` |
| **`calling/census_site_copies.rs`** (the test each census site passes before the fit) | **no review**: named in the fit review, not in its scope | in full |

## 2. Summary

**Nothing found here changes a call of a default run. One finding is a weakness of the fit that
moves calls when the parameters are fitted on part of a genome, and it is not fixed because the
fix is a design choice.** The misplacement fit gives every read the same say, so a few hundred
sites of extreme depth can set a class's rate: in a test, 300 such sites among 20,300 move the
20–29 band's chance from 0.020 to 0.081.

| # | severity | finding | where | shown by | fixed |
|---|---|---|---|---|---|
| 1 | Major | A class's rate is the ratio of two read counts over every site, so sites with many reads of a class decide it; nothing bounds what one site or one region contributes, and the rule that sets sites aside judges them against a fit they have already moved | `misplacement_table.rs:265–294`, `:434–486`, `:494–514` | probe test (fails) | no: §5, a design choice |
| 2 | Minor | A band's stated chance is read at the middle of 0–9, 10–19, …, whatever the lowest mapping quality the walk admitted. Under `PVC_MIN_MAPQ=5` the band of 5–9 is held at 0.35, above the 0.32 the aligner states for its worst read | `misplacement_table.rs:599–608`, `:641–644`; `census_site_copies.rs:368–377` | probe test (fails) | yes |
| 3 | Minor | `estimate-parameters` writes nothing in its log about misplacement when it fits no table: a cohort with no deep sample, or a deep read group left without a floor | `cli/estimate_parameters.rs:689–701`; `estimate_parameters/misplacement.rs:206–217` | test of the new lines | yes |
| 4 | Minor | No number of `[misplacement]` is checked when the file is validated, and the section's writer spells a `NaN` as `NaN`, which TOML cannot read. I found no legal input that produces one | `parameters_file/validate.rs:1245–1350`; `to_toml.rs:1957–1993` | test (fails) | yes |
| 5 | Nit | Each read group's row scans every fitted read group for those of its sample: 25,000 read groups make 625 million comparisons. The first pass's collector does the same | `estimate_parameters/misplacement.rs:249–253`; `misplacement_collector.rs:182–187` | reasoned | no |

## 3. Findings

### 1. [Major] A few hundred deep sites set a class's rate

- **Where:** `src/parameter_estimation/misplacement_table.rs:265–294` (the counts and the rate),
  `:434–486` (`fit_own_reads`), `:494–514` (`site_improbable_under_aa`).
- **What the code does.** Each round, a class's rate is
  `misplaced[k] / aa_reads[k]` (`:293`): the reads of class `k` expected to be misplaced, over the
  reads of class `k`, both summed over every site and weighted by the chance that the site is
  homozygous for the variant (`:275–276`). A site with 60 reads of the class counts 60 times a
  site with one. An ordinary site at 30 reads a position holds none or one read of mapping
  quality 20–29; a site inside a pile of reads holds dozens. So the pile's sites are most of the
  class's reads while being few of its sites.
- **Why the set-aside rule does not stop it.** `fit_own_reads` fits on every site first, then
  sets aside each site whose reference reads are improbable *under that fit* (`:445`, `:513`). The
  first fit already carries the pile's rate, so the pile's sites are probable under it. This is
  the weakness `read_stray_overview.md` §7 names ("its first fit includes the duplications … which
  then excuse the duplications"). A site is also judged only when its reference reads are under
  20 in 100 (`:498`); above that it is taken for a heterozygote and contributes little.
- **Probe**, in `parameter_estimation::misplacement_table::tests`:

  ```rust
  #[test]
  fn review_probe_a_pile_of_deep_sites_sets_the_class_rate() {
      let top = class_index(TOP_MAPQ_PART, IN_PLACE);
      let low = class_index(2, IN_PLACE);
      let read = |class, reference, alternative| ClassReads { class, reference, alternative, error: 1e-3 };
      let site = |reads| FitSite { prior: SitePrior::Shared, reads, weight: 1.0 };
      // 20,000 homozygous sites at 30 reads: one read of MAPQ 20-29 each, the reference in 1 of 50.
      let mut sites: Vec<FitSite> = (0..20_000)
          .map(|i| site(vec![read(top, 0, 29), if i % 50 == 0 { read(low, 1, 0) } else { read(low, 0, 1) }]))
          .collect();
      let chance = |sites: &[FitSite]| {
          let fit = fit_own_reads(sites, 60);
          table_of(&fit, &[&fit], 60, true).entries[low].expect("fitted").chance
      };
      let without = chance(&sites);
      // 300 sites of a pile: 160 reads, 60 of them MAPQ 20-29, 9 of those showing the reference.
      sites.extend((0..300).map(|_| site(vec![read(top, 0, 100), read(low, 9, 51)])));
      let with = chance(&sites);
      assert!(with < 1.2 * without, "without {without}, with {with}");
  }
  ```

  Result at 29ed3dc4: `without 0.0197, with 0.0813`. Fifteen sites in a thousand carry 47 in 100
  of the class's reads and quadruple its chance; none is set aside (9 reference reads where the
  poisoned fit expects 4.9 has a chance of about 6 in 100, above the bar of 1 in 1,000).
- **On real data** (measured by the dv-gap session, `day_2026-12-22_readend2_genome.md` §4, not
  here): HG06807 at 30x fitted on chr16, 19, 20, 21 and 22. In the 50,000 bases beside chr16's
  centromere (chr16:46,370,000–46,420,000), 487 sites hold 28,275 reads of the 20–29 band, where
  the whole of chr16 counts 23,039 after weighting by genotype. A change to the reads that took
  43 of chr16's 54,223 sites out of the fit, 14 of them in this pile, moved the band's chance by
  a sixth and, through it, some hundreds of calls. On the genome the same change moved the
  chance from 0.02860 to 0.02863.
- **Across the range.** *One sample or thousands:* the same, because each read group is fitted
  alone; a cohort does not steady a deep sample's table. *Genome against part of it:* the pile's
  share of a class's reads falls as the region grows, which is why the genome's table is steady
  and five chromosomes' is not. *3 reads a position:* the fit does not run (finding 3 covers what
  the log says). *Cost:* not a concern. HG002's genome fit read 77,911 census sites and took 0.5 s
  (rick, run `rs-s500-genome`, `estimate.stderr`); the sites are capped at 100,000 a read group
  and decoded eight samples at a time, so 5,000 deep samples are about 40 minutes of one core.
- **Not fixed.** See §5 for the options and a recommendation.

### 2. [Minor] A band's stated chance ignores the lowest mapping quality admitted

- **Where:** `misplacement_table.rs:599–608` (`stated_chance`), used at `:508` and `:644`;
  `census_site_copies.rs:368–377` (`class_mapq`, a second copy of the same middle).
- **Problem.** The table never scores a class below the aligner's stated chance at "the class's
  middle MAPQ" (`read_stray.md` §3.2), and the middle is computed from the band's nominal edges:
  band 0 is 0–9, middle 4.5, stated chance `10^−0.45 = 0.355`. The walk drops reads under a
  limit, 20 by default, so by default bands 0 and 1 are empty and band 2 starts exactly at 20:
  nothing is wrong. With the limit at 5 (`PVC_MIN_MAPQ=5`), band 0 holds reads of 5 to 9 only,
  whose own stated chances are 0.32 down to 0.13. The fit measured them below 0.355, so both
  samples' rows were replaced by 0.355: reads the aligner itself calls misplaced 13 to 32 times
  in 100 were scored as misplaced 35 times in 100.
- **Is it a defect or a placeholder?** A defect in a corner no default run reaches. Nothing in the
  code marks 0.35 as provisional; the band's middle was written when no read under 20 existed.
  It is also wrong for any limit that is not a multiple of ten (a limit of 25 leaves 25–29 in a
  band stated at 24.5).
- **Probe:** `assert!(stated_chance(0, 60) <= 10^−0.5)` fails: 0.3548 against 0.3162.
- **Fix (built):** the lowest mapping quality a walk admitted is already in its psp's header
  (`read-filter-min-mapq`). The fit reads it from there and takes each band's middle over the
  mapping qualities the band can hold: 7 for a band of 5–9, a stated chance of 0.2. A band wholly
  under the limit gets no entry. Under the default limit every value is the same to the bit.
- **What a better value would be** is §5, question 2.

### 3. [Minor] `estimate-parameters` is silent when it fits no table

- **Where:** `src/cli/estimate_parameters.rs:689–701`; `estimate_parameters/misplacement.rs:206–217`.
- **Problem.** The only lines about misplacement are written when a section exists. For a cohort
  with no deep sample `section_from_the_census` returns `None` (`:220–222`) and the log says
  nothing: not that no table was fitted, nor what calling will use. A deep read group whose top
  class holds under 100 reads gets a row saying `no_floor` and a log line that gives only its
  count of sites. `call-from-psps` does print a line a read group
  (`misplacement: HG002 read group 0: shallow_alone over 0 sites; floor absent …`, seen in rick's
  10x runs), but only when its first pass runs, and `call-from-alignments` prints none.
- **Concrete input:** HG002 at 10x, alone: `estimate-parameters` logs no line containing
  "misplacement".
- **Fix (built):** one line for a run with no deep sample, saying which numbers calling then uses
  (the aligner's mapping quality for a sample alone; the first pass's fit in a cohort); one for
  deep samples whose psps keep no sites; one for each deep read group without a floor.

### 4. [Minor] The numbers of `[misplacement]` are not validated, and a `NaN` is written unreadable

- **Where:** `parameters_file/validate.rs:1245–1350` checks who wrote each row and which format,
  and of the values only `expected_reference_in_foreign`; `to_toml.rs:1957–1993` writes `floor`,
  `foreign_share`, `chance` and `reads` with `{:?}`, not with the file's own `a_toml_float`.
- **Problem.** `estimate-parameters` validates the file it built before writing it
  (`a_file_the_next_run_can_read`), so that a file the next run would refuse is never written. A
  `NaN` floor or chance passes that check, is written as `NaN`, and TOML reads `nan` only: the run
  ends well and leaves a file no command can open. Calling's own reader
  (`ReadStrayParameters::from_section`) refuses a chance outside [0, 1] and a share outside
  [0, ½], without the row's place in the file, and never reads the floor's value or a class's
  reads.
- **Could not be reached from a legal input.** The census refuses a base error that is not a
  probability (9c697282), every probability in the fit is floored at 10⁻³⁰⁰ before its logarithm,
  and a rate is a ratio of sums that are positive where it is taken. The finding is the missing
  guard, shown on a section built in a test.
- **Fix (built):** `validate` refuses a floor or a chance that is not in [0, 1], a share not in
  [0, ½], a negative count of reads, and any of them `NaN` or infinite, naming the key. The
  section's writer spells its floats as the rest of the file does, so a `NaN` is written `nan`
  and read back to that refusal; this matters for `call-from-psps`'s first pass, which writes its
  rows into the file without validating it first (`call_from_psps/misplacement.rs:242–247`). A
  number that is a number is written in the same bytes as before.

### 5. [Nit] A scan of every read group for each read group

`rows_of` (`estimate_parameters/misplacement.rs:249–253`) collects each read group's siblings by
filtering every fitted read group, and `FirstPassCollector::finish`
(`misplacement_collector.rs:182–187`) does the same. At 5,000 samples of five lanes that is 625
million comparisons, under a second. The rows are already sorted by sample, so one pass would do.
Left as it is.

## 4. The leads

1. **The 0.35 of the 5–9 band** is finding 2: a defect outside the default, fixed without moving
   a default value.
2. **The table moving with the region** is finding 1. The log question is finding 3.
3. **The limit of 15 reads a position.** One function decides it for both commands
   (`OpenPspCohort::misplacement_shapes`, `run/psp_caller.rs:288`), from the mean depth written in
   the psp's header, and `generate-psps` stores the census sites for every sample whatever its
   depth (`run/gatherer.rs:541–547`), so nothing is decided twice.
   - *Exactly at the limit:* `>=` (`misplacement_table.rs:755`), so 15.0 is deep. No test said
     so; `a_sample_at_exactly_fifteen_reads_a_position_is_deep` now does.
   - *A cohort with samples on both sides:* the deep ones get `estimate_parameters` rows, the
     shallow ones none; the first pass later adds theirs and leaves the deep rows untouched.
     Covered end to end by `a_deep_samples_read_groups_get_rows_and_a_shallow_samples_none`.
   - *Read back:* a file written by `main` says format 10; this build reads 12 to 15 and refuses
     it naming `format_version` and the reason (`validate.rs:559–590`). `main` refuses a format-15
     file the same way. A format-14 file (an older `principled`) is read, its rows taken as the
     first pass's, and then refused by `call-from-psps` for psps walked under the misplacement
     model, because it cannot hold a deep sample's rows (`call_from_psps/misplacement.rs:57–62`).
     A deep read group with no row, in a file that holds rows for others, is refused naming the
     sample. Each has a test. I found no case that is read wrongly instead of refused.
   - *Not checked here:* whether 15 is the right limit. That is topic 14, item 19, still open.
4. **Panics a legal input can reach:** none found. The `expect`s and index reads in the fit rest
   on the census's own decode checks (a class index below 162, a read group the header declares)
   or on values clamped just before. A sample with no reads gives a read group with no site, an
   empty fit and a `no_floor` row; a single sample gives `E[1 − p]` its stated 1/3; a region with
   no variant site gives the same empty fit; a fit that does not converge stops at 300 rounds and
   is used; `NaN` is finding 4.

**Thread count and input order.** Nothing new. The read groups are fitted in parallel, each from
its own sites in the order the walk stored them, and the rows are sorted before they are written;
the review of 2026-12-20 ran the whole fit at 1, 2, 3 and 6 threads and with the files reversed
and got identical files.

## 5. Questions for the owner

1. **How should the misplacement fit be protected from one pile of reads?** Options:
   (a) *Leave out sites far deeper than the read group's usual site.* A site with several times
   the usual number of reads is, by pvc's own reasoning elsewhere, not one copy, and the overview
   (§7) already says sites fed by a second copy must not teach the fit. The census site keeps its
   reads, so `estimate-parameters` can apply it with no change to the psp. It needs one number
   (how many times the usual depth) and a measurement.
   (b) *Start the set-aside test from a fit that cannot be poisoned,* the "proposed next step" of
   the overview §7: judge sites first against the aligner's stated chances, then refit.
   (c) *Fit only on the genome.* True today in practice, and free, but a run on a few chromosomes
   or on an exome then carries a table set by its worst region.
   **Recommendation: (a)**, measured first on the five chromosomes and on the genome, because it
   uses a signal the fit ignores today (depth) and removes exactly the sites that moved the table.
   §6 holds what was measured for it.
2. **What should a band be held to at least?** Today (and after the fix): the stated chance at the
   middle of the band. A band of 5–9 spans stated chances from 0.32 to 0.13, so any single number
   over- or under-states some of its reads. Two alternatives: the stated chance at the band's top
   (0.13: "never better than the aligner says of the best read in the band"), or narrower bands
   under 20. Both change the tables of default runs at 20–29 too if applied to every band.
   **Recommendation:** keep the middle; if reads under 20 are admitted one day, split 5–19 into
   bands of five first.

## 6. Measured on rick

See the end of this file; added after the review was first committed.
