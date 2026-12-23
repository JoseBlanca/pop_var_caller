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
moves calls when the parameters are fitted on part of a genome, and it is not fixed: the fix
that was tried, measured in §6, did not make the table steady.** The misplacement fit gives every
read the same say, so a few hundred sites of extreme depth can set a class's rate: in a test, 300
such sites among 20,300 move the 20–29 band's chance from 0.020 to 0.081. Leaving such sites out
by their depth removes that, but on real data the table fitted on five chromosomes still differs
from the genome's by up to a factor of two, so the piles are only part of why the table moves.

| # | severity | finding | where | shown by | fixed |
|---|---|---|---|---|---|
| 1 | Major | A class's rate is the ratio of two read counts over every site, so sites with many reads of a class decide it; nothing bounds what one site or one region contributes, and the rule that sets sites aside judges them against a fit they have already moved | `misplacement_table.rs:265–294`, `:434–486`, `:494–514` | probe test (fails) | no: a fix was built and measured (§6), kept off this branch |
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
- **Not fixed on this branch.** A depth rule was built and measured (§6). It does what the test
  asks, and on real data it helps one sample and hurts the other, so it is parked on branch
  `review-params-depth-rule` (one commit, marked not for merge). §5 has the recommendation.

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
2. **The table moving with the region** is finding 1, and §6 measures it: with the same build,
   HG06807's chance for the 20–29 band is 0.013 fitted on five chromosomes and 0.029 fitted on
   the genome. Deep piles are one cause and not the only one. The log question is finding 3.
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

1. **What should be done about a misplacement table that depends on the region it was fitted
   on?** Measured in §6: a band's chance fitted on five chromosomes is between 0.4 and 2.3 times
   the genome's. Three options were considered.
   (a) *Leave out sites far deeper than the read group's usual site.* Built and measured (§6).
   It removes the piles (on HG06807's genome, 3 sites in 100, which held 27 in 100 of the 20–29 band's
   reads), but the five-chromosome table is then no closer to the genome's on both samples, and
   the calls moved in opposite directions: HG002 lost 73 SNP errors, HG06807 gained 73.
   (b) *Start the set-aside test from a fit that cannot be poisoned,* the "proposed next step" of
   the overview §7. Not built. It answers the same piles as (a), so the same measurement
   suggests it would not steady the table either.
   (c) *Treat a parameters file as valid for the region it was fitted on, and fit on the genome
   for genome calls.* True today in practice, and free.
   **Recommendation: (c) now, and do not merge (a) as it stands.** What §6 shows is that a mapping
   quality band does not have one misplacement chance over a genome: the chance depends on which
   repeats and duplications the region holds. That is a question about the model (should the
   chance depend on the region kind, or on what the census says of each site?), not about which
   sites to drop, and it belongs with topic 13 in `todo.md`. If (a) is wanted for its own sake
   (a site with twice the usual depth is not one copy, whatever it does to the scores), it needs
   the genome calls measured first: on the genome it doubles two of the mate-elsewhere classes of
   HG06807 (§6), and that run was not made here.
2. **What should a band be held to at least?** Today (and after the fix): the stated chance at the
   middle of the band. A band of 5–9 spans stated chances from 0.32 to 0.13, so any single number
   over- or under-states some of its reads. Two alternatives: the stated chance at the band's top
   (0.13: "never better than the aligner says of the best read in the band"), or narrower bands
   under 20. Both change the tables of default runs at 20–29 too if applied to every band.
   **Recommendation:** keep the middle; if reads under 20 are admitted one day, split 5–19 into
   bands of five first.

## 6. Measured on rick

All runs: HG002 and HG06807 at 30x (bwa-mem2), chr16, 19, 20, 21 and 22 (311 Mb), misplacement
model on (`PVC_READ_STRAY=on`), one thread, the harness of `~/dv-gap-day/harness/` and its
scoring against each sample's dipcall truth. The psp files were written once, by `principled`
29ed3dc4, and every build below read the same ones. Run directories:
`~/dv-gap-day/harness/runs/rvq-{0,a,b}-quick-{HG002,HG06807}`.

### 6.1 The three fixes change no fitted value and no call

`principled` 29ed3dc4 against this branch at 32d24ecc (findings 2, 3 and 4 fixed):

| sample | parameters file as fitted | parameters file after calling | VCF records | VCF without its `##` lines |
|---|---|---|---|---|
| HG002 | identical bytes | identical bytes | 475,544 in both | identical bytes |
| HG06807 | identical bytes | identical bytes | 583,517 in both | identical bytes |

This is all five chromosomes, not only chr21. "Identical bytes" is an equal SHA-256.

### 6.2 The depth rule (branch `review-params-depth-rule`, not on this branch)

The rule: `estimate-parameters` leaves out of a deep read group's misplacement fit every census
site holding more reads than the larger of twice the read group's typical site and the count one
copy exceeds 1 time in 1,000 (the repeat fit's own depth rule). At 30x that is a site of more
than 50 to 56 reads.

**What it leaves out.**

| sample | fitted on | census sites | left out as too deep | reads of the 20–29 band, mate in place, before → after |
|---|---|---|---|---|
| HG002 | five chromosomes | 64,762 | 2,780 | 50,109 → 32,441 |
| HG002 | genome | 77,939 | 1,350 | 499,022 → 320,087 |
| HG06807 | five chromosomes | 60,324 | 4,409 | 60,656 → 36,102 |
| HG06807 | genome | 76,755 | 2,329 | 419,700 → 305,907 |

So 2 to 7 sites in 100 held 27 to 40 in 100 of that band's reads: the concentration finding 1
describes is real on both samples and on the genome too.

**The calls, five chromosomes, against the same build without the rule** (records; a right
allele with a wrong genotype counts as one false and one missed):

| sample | type | false without → with | missed without → with | change in false | change in missed |
|---|---|---|---|---|---|
| HG002 | SNP | 1,114 → 1,105 | 3,377 → 3,313 | −9 | −64 |
| HG002 | indel | 523 → 524 | 1,112 → 1,109 | +1 | −3 |
| HG06807 | SNP | 2,519 → 2,488 | 8,023 → 8,127 | −31 | +104 |
| HG06807 | indel | 1,166 → 1,164 | 3,402 → 3,400 | −2 | −2 |

Counting only whether the allele is present: HG002 SNP −6 false, −61 missed; HG06807 SNP −23
false, +113 missed; indels within 3 either way. Of HG06807's 137 newly missed SNPs, 91 are in
segmental duplications and 43 in low-mappability regions; of its 108 false SNPs removed, 85 are in
segmental duplications. HG002 gets better by 73 SNP errors and HG06807 worse by 73.

**Does the rule make the five-chromosome table the genome's?** The chance of the four bands below
the top one, mate in place, fitted on five chromosomes and on the genome (the genome psp files
are those of run `rv-psps-genome`; only `estimate-parameters` was run on them, no calling):

| sample | band | five chr., without | genome, without | ratio | five chr., with | genome, with | ratio |
|---|---|---|---|---|---|---|---|
| HG06807 | 20–29 | 0.0131 | 0.0286 | 0.46 | 0.0239 | 0.0299 | 0.80 |
| HG06807 | 30–39 | 0.0069 | 0.0094 | 0.74 | 0.0120 | 0.0089 | 1.35 |
| HG06807 | 40–49 | 0.00081 | 0.00202 | 0.40 | 0.00115 | 0.00125 | 0.93 |
| HG06807 | 50–59 | 0.0027 | 0.0012 | 2.28 | 0.0018 | 0.0008 | 2.23 |
| HG002 | 20–29 | 0.0291 | 0.0284 | 1.03 | 0.0480 | 0.0338 | 1.42 |
| HG002 | 30–39 | 0.0113 | 0.0102 | 1.11 | 0.0121 | 0.0133 | 0.91 |
| HG002 | 40–49 | 0.0049 | 0.0035 | 1.41 | 0.0020 | 0.0021 | 0.96 |
| HG002 | 50–59 | 0.0012 | 0.0023 | 0.53 | 0.00085 | 0.0024 | 0.36 |

A ratio of 1 would be a table that does not depend on the region. With the rule the ratio is
nearer 1 in five rows of eight and farther in three; the worst row stays near 2.2 and HG002's
20–29 band goes from 1.03 to 1.42. **The rule does not make the table steady.** The classes hold
13,000 to 145,000 reads on five chromosomes, so differences of this size are not sampling noise:
the chance that a read of a given mapping quality is misplaced differs between these five
chromosomes and the rest of the genome.

**On the genome the rule also moves the table:** HG06807's mate-elsewhere classes go from 0.043 to
0.085 (band 20–29) and from 0.021 to 0.042 (band 30–39), and its 40–49 mate-elsewhere class falls
back to the aligner's stated value. What that does to genome calls was not measured.

**Not measured:** genome calls with the rule; any depth other than 30x; a cohort.
