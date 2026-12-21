# Code review: the read-stray model at calling (merge 092cb7b2), 2026-12-20

*Scope: the calling half of the read-stray merge into `principled` (merge 092cb7b2, first parent
31467a48, second a446169c). Covered: how the misplacement tables, the foreign share and the
other-copy mixture are used when reads are scored (`src/calling/likelihood/generic.rs`,
`src/calling/read_stray.rs`), how each command chooses its tables (`src/cli/call_from_psps.rs`,
`src/cli/call_from_psps/misplacement.rs`, `src/cli/call_from_alignments.rs`), the first pass's
collector for shallow samples (`src/calling/misplacement_collector.rs`,
`src/run/callers/two_allele_sites.rs`), and the merge-side plumbing (`src/run/cohort_merge/build.rs`,
`src/run/psp_source/read_cap.rs`, `src/run/paralog_filter/`, `src/cohort_observation.rs`). The
fitting half (`read_class.rs`, `misplacement_table.rs`, the census, `estimate-parameters`, the
parameters file) is another reviewer's, and was read here only for its inputs. Line numbers are at
HEAD ad0be32c. Nothing was built or run: every finding below is reasoned from the code unless it
says otherwise. The one test written for this review is in §3.2 and has not been run.*

## Vocabulary

- **Read-stray model.** Calling's model of reads that sit in a sample's pileup but did not come
  from this sample's copies of the locus. Each read gets a chance `m` of having come from
  elsewhere, made of two parts: the aligner's share `a` (from a fitted table, or from the read's
  MAPQ where no table was fitted) and the unseen-copy share `d` (from the read's differences,
  computed during the walk and stored in the psp).
- **Misplacement table.** For one read group, the chance that a read of each *read class* (a band
  of MAPQ crossed with where its mate lies) was misplaced. Fitted by `estimate-parameters` for
  samples read at 15 reads a position or more (**deep samples**), and by `call-from-psps`'s first
  pass for the others (**shallow samples**). A table that was never fitted is **absent**, and its
  reads are scored at the chance their MAPQ states.
- **Foreign share `s`.** For one read group, the share of its reads that came from another
  individual (contamination), fitted from the table's floor by `estimate-parameters`, deep
  samples only.
- **Other-copy mixture `δ`.** A read placed here from elsewhere shows the other copy's base; that
  base is the reference with chance `1 − δ` and a variant with chance `δ` (`δ = 0.03` by default).
- **The first pass.** `call-from-psps`'s walk that runs before calling when the autozygosity step
  is on; it now also fits the shallow samples' tables.

## Summary

**The two calling routes score deep samples' reads under different numbers, and that is the
whole of the measured difference between them.** `call-from-alignments` sets every table absent
whatever the parameters file holds (`call_from_alignments.rs:597–608`); `call-from-psps` scores
with the file's `[misplacement]` rows (`call_from_psps.rs:783–815`). On the 16-sample tomato
cohort, every sample at 15x or more therefore has its reads scored at the fitted table, with the
mapping-quality contrast off and the fitted foreign share in one route, and at stated MAPQ, with
the contrast on and no foreign share in the other. Because `s` enters every read of those samples,
nearly every record's PLs move. The implementation plans say direct mode ignores the tables; the
spec does not, and the plans' reason — "this command has no first pass to fit a table in" — has
not been true of the deep samples' tables since they moved into `estimate-parameters`
(2026-12-17). I rank it Major as a design defect that needs the owner's decision, not as a coding
error.

Nothing else found changes a default-path answer on the data the caller has been run on. One
path gives a genotype row of `−∞` for every genotype (§3.2): it needs a read whose chance of being
placed here is exactly zero, which the default fit cannot produce (it caps chances at 0.9) but a
hand-edited file can. The other-copy mixture doubles the cost of every generic-locus row and
allocates on each one (§3.3).

| severity | finding | where | confirmed |
|---|---|---|---|
| Major | Direct mode ignores the `[misplacement]` rows `estimate-parameters` wrote, so the two routes call different numbers | `call_from_alignments.rs:597–608` against `call_from_psps.rs:783–815` | measured by the owner (3,346 differing lines on, 0 off); cause reasoned |
| Minor | A read with no chance of being placed here, at a sample showing both alleles, makes every genotype `−∞` under the other-copy mixture | `generic.rs:950–959`, `:1217`, `:1470`; `read_stray.rs:234` | test written, not run |
| Minor | The other-copy mixture assembles every generic row twice and allocates a vector per row | `generic.rs:925–948` | reasoned |
| Minor | With autozygosity off, `call-from-psps` scores shallow samples with rows a previous run's first pass wrote into `--parameters`, so the same command over the same file gives different calls before and after any first pass | `call_from_psps.rs:807`, `:496` | reasoned |
| Minor | Re-thinning psp records reads the read-stray mode from the environment, not from the psps' headers | `read_cap.rs:144` | reasoned |
| Nit | `record_run_foreign_share` is process-global state, set only in `call-from-psps` (research switch only) | `read_stray.rs:205`, `artifact_correction.rs:1265–1292` | — |
| Nit | `ReadStray`'s doc says "Off by default" above `DEFAULT = On` | `src/read/misplacement.rs:241`, `:254` | — |
| Nit | `report_lines` tests `mapq_part == 26` instead of naming `TOP_MAPQ_PART` | `call_from_psps/misplacement.rs:265` | — |
| Nit | `add_pairs` drops a pair's bits at positions the first-seen list lacks (share rule, off by default) | `cohort_observation.rs:223–239` | — |

## 1. The route difference

### 1.1 What the two commands do

**`call-from-alignments`** (`src/cli/call_from_alignments.rs:597–608`):

```rust
if crate::read::misplacement::ReadStray::from_environment()
    == crate::read::misplacement::ReadStray::On
{
    numbers
        .parameters
        .set_read_stray(crate::calling::read_stray::ReadStrayParameters::absent(
            read_groups.len(),
        ));
}
```

Every read group gets an absent table and no foreign share, whatever `numbers.misplacement`
(the file's `[misplacement]` section, read at `calling_run.rs:1723`) holds.

**`call-from-psps`** (`src/cli/call_from_psps.rs:783–815`): where the psps were walked under the
model, it refuses a file without the deep rows (`:789`), then builds the tables from the section
with `ReadStrayParameters::from_section` — on the calling pass from **every** row (`:807`), on the
first pass from the `estimate_parameters` rows only (`:806`).

With `PVC_AUTOZYGOSITY=off` only the calling pass runs (`call_from_psps.rs:465`), so the
deep samples' tables and foreign shares from `estimate-parameters` are used, and the shallow
samples' tables are absent (unless an earlier run wrote first-pass rows, §3.4).

### 1.2 What that changes in a read's score

For a read group whose table is in the file, three things differ between the routes, all in
`assemble_row_with` (`generic.rs:996–1238`):

| | `call-from-psps` | `call-from-alignments` |
|---|---|---|
| aligner share `a` of a class | the table's entry (`read_stray.rs:288–300`) | stated MAPQ at the class's mean (`read_stray.rs:316–323`) |
| mapping-quality contrast | off: `table_fitted` is true (`generic.rs:1130–1135`) | on |
| foreign share | the fitted `s` replaces the contamination term for every read (`generic.rs:1164`, `:1206–1209`) | none: contamination `c`, zero without batches |

The third is the one that reaches nearly every record: `s` mixes every read of a deep sample with
what a foreign read shows (`1 − q` or `q`, `q = 1/3`), at every site. That moves the least likely
genotype's PL by about one unit at almost every record and more where the deep samples carry the
variant (the 647 against 801), and it moves the hidden-paralog filter's fitted `π` because its
input — the records' qualities and genotypes — moved.

### 1.3 Why this is the whole difference

The owner's measurement: with everything regenerated under one environment and autozygosity off,
3,346 differing VCF lines with the model on and none with `PVC_READ_STRAY=off`. Under `off`,
`call-from-alignments` sets no tables (the `if` above is false) and `call-from-psps` sets none
either (`cohort.read_stray()` is `Off`, `psp_caller.rs:320–346`), so both score as principled did.
Under `on`, everything else read-stray adds is the same in both routes:

- **The unseen-copy share `d`.** Computed by the walk in both routes under the same mode, and
  stored per class in the psp; the merge sums classes the same way in both
  (`cohort_merge/build.rs`, `class_of_one_read`).
- **The read classes.** Formed against each read group's shape from the base-quality
  recalibration's first pass (`run/recalibration.rs:42–47`), which both routes run.
- **`δ` and `q`.** `ReadStrayParameters::absent` and `from_section` read the same environment
  defaults (`read_stray.rs:96–115`, `:124–130`).
- **Re-thinning** (`read_cap.rs`) happens only in `call-from-psps` and only for psps written under
  a looser read cap than the run's (`needs_thinning`, `read_cap.rs:56–61`); fresh psps are never
  thinned.

So the tables are the only number one route has and the other does not. I have not confirmed
this by running; the decisive check is cheap: call from the psps with a copy of the parameters
file whose `[misplacement]` section has been deleted. If the VCF then equals the direct-mode VCF,
this is the cause. (`refuse_a_file_without_the_deep_rows` accepts a format-15 file without the
section, `call_from_psps/misplacement.rs:59–61`.)

### 1.4 By design or a defect

**The implementation plans intend it; the spec does not say it; and the plans' reason has
lapsed.**

- `doc/devel/ng/impl_plan/read_stray.md:204` (milestone E): "`call-from-alignments` follows
  `PVC_READ_STRAY`, with every table absent because it has no first pass."
- `doc/devel/ng/impl_plan/read_stray_floor_in_census.md:66–71` (§1.3) and `:644` (§5.6): direct
  mode "sets every table absent whatever the parameters file holds … so it never reads
  `[misplacement]`", listed under *What does not change*.
- The spec (`doc/devel/ng/spec/read_stray.md`) never mentions direct mode. Its §6 table says the
  deep tables and `s` are fitted by `estimate-parameters`, and its §8 says of one deep sample:
  "The table and the floor come from its own reads."

When milestone E was written, every table came from `call-from-psps`'s first pass, so "no first
pass, no table" was true. The 2026-12-17 change moved the deep tables into `estimate-parameters`,
which writes them into the parameters file that `call-from-alignments` already reads and binds
to its read groups (`calling_run.rs:1680–1686`); the plan kept direct mode unchanged without
re-examining its reason. Today a user who runs `estimate-parameters` and calls from the
alignments with its file gets a deep sample called without the table and foreign share that were
fitted for it. That is a different answer from the same numbers, and it breaks the byte-identity between
the two routes that held on 2026-12-14 and that the owner checks routinely.

**Recommended fix (owner's decision).** Give direct mode the rows `call-from-psps`'s calling
pass reads: after `call_from_alignments.rs:596`, where `numbers.misplacement` is `Some`, build the
tables with `ReadStrayParameters::from_section(section, &samples)`, `samples` from
`read_groups.read_groups_per_sample()` exactly as `call_from_psps.rs:800–804` does, and fall back
to `absent` where there is no section. About 20 lines.

- **Risk.** `from_section` names read groups by sample and index in the sample's read-group list;
  in `call-from-psps` that list is the psp header's order, in direct mode the alignment headers'.
  They should agree because the psp header is written from the same alignment header, but a test
  should pin it. Direct mode has no depth before it walks, so it cannot run
  `refuse_a_file_without_the_deep_rows`; it would accept a file without deep rows and score those
  read groups absent, which is what it does now.
- **Cost.** Direct-mode outputs move; `cross_platform_digests.rs` pins for direct mode need
  re-recording.
- **The alternative** is to keep direct mode as it is and write in the spec that the two routes
  agree only under `PVC_READ_STRAY=off`. Then the parity tests between routes have to run under
  `off`, and a direct-mode user loses the deep fit.

**A test that pins parity** belongs in `src/cli/call_from_psps/tests.rs` beside the existing
route-parity tests, with a fixture cohort that has one sample deep enough for an
`estimate_parameters` row. I have not written it in full: it needs the fixture builders in
`src/cli/test_fixtures.rs` and a run of `estimate-parameters`, whose signatures I could not check
without compiling.

## 2. What the merge resolution did

Checked against the merge message's four decisions:

- **Group-frequency path removed.** `FirstPassCollector` holds no group shares
  (`misplacement_collector.rs:52–57`); `MisplacementPlan::collector` passes none
  (`call_from_psps/misplacement.rs:148–155`); `TwoAlleleSiteLikelihoods` carries `class_reads` and
  no `group_copies` (`local_inbreeding/first_pass.rs:21–28`); `frequency_without_sample_from_groups`
  is gone (no match in `src/`). The leave-one-out frequency moved to
  `parameter_estimation/leave_one_out.rs`; `frequency_without_sample` there is principled's
  function exactly (clamping the unbounded value to `[0, 1]` and then to `[1/(4N), 1 − 1/(4N)]` is
  the old single clamp).
- **Shallow samples compared with the pooled cohort only.** `offer` uses
  `alternative_copies / copies_scored` (`misplacement_collector.rs:114`). As the spec's §8 warns,
  in a structured cohort this settles fewer sites than group frequencies would; that is the
  owner's accepted cost.
- **Untrustworthy samples at their fitted coefficient.** Nothing in the read-stray code refuses a
  sample; the plan reads `inbreeding_by_sample` as the calling pass does (`call_from_psps.rs:819–842`).
- **First-pass report lines through `tracing`.** `call_from_psps.rs:492–494`; no `eprintln` in
  the read-stray calling files.

`Pass::First { then_calls }` and the run log are kept beside `misplacement_plan`
(`call_from_psps.rs:553–571`, `:1066`). I found nothing from either parent lost in the files in
scope.

## 3. Other findings

### 3.1 (Major) Direct mode ignores the fitted tables

See §1.

### 3.2 (Minor) A row of `−∞` for every genotype

**Where.** `generic.rs:940–959` mixes two rows: one in which reads placed here from elsewhere
show the reference (`Elsewhere::ShowsReference`), one in which they show a variant. In each, such
a read contributes `ln(contrast_here · (placed · this_sample + (1 − placed) · shows) +
contrast_elsewhere)` (`:1217`, partials `:1470`), with `shows` 1 or 0.

**What goes wrong.** If `placed` is exactly 0 and the contrast is 0 (it is 0 wherever the table is
fitted, `:1130–1135`), a variant read gives `ln(0)` in the reference row and a reference read gives
`ln(0)` in the variant row. A sample with such reads of both alleles therefore has `−∞` in both
rows, and the mixture at `:955` keeps `−∞` for every genotype. Before the 2026-12-14 amendment
`shows` was `u > 0`, so the same reads gave a finite row. A row of `−∞` everywhere tells calling
nothing about the sample and, once normalised, gives `NaN` posteriors unless something downstream
catches it (I did not trace every consumer).

**When `placed` is 0.**

- A table entry of chance 1.0: `from_section` accepts it (`read_stray.rs:234`, range `0..=1`), so a
  hand-edited or foreign file reaches it. The fit itself caps chances at 0.9
  (`misplacement_table.rs:87`), so a file `estimate-parameters` wrote cannot.
- A read at MAPQ 0 with no table: `stated_ln_placed(1, 0)` is `−∞` (`read_stray.rs:382`, its own
  test). The default MAPQ floor of 20 keeps such reads out; `PVC_MIN_MAPQ=0` lets them in.
- `ln(1 − d)` below about −745, where `exp` underflows: a read with several hundred unexplained
  differences, which the mismatch-fraction filter removes for short reads.

So it is off the default path today. **Fix:** refuse a chance of 1 in `from_section` (bound it as
the fit does), and floor `shows` at the smallest positive double in the two `Elsewhere` arms, or
floor `placed`. A few lines; no default output moves.

**Test** (module `calling::likelihood::generic::tests::read_stray_rows`, appended; uses that
module's `locus`, `diploid`, `observation`, `at_mapq`, `merge_row`, `linked`, `fitted`,
`stray_row`, and its imports `ReadClassSplit`, `ReadClassCode`, `MisplacementSums`,
`SupportedAllele`; run without `PVC_READ_STRAY_SITE` set):

```rust
/// **Review 2026-12-20.** Reads of both alleles whose chance of being placed here is zero leave
/// a row that still ranks the genotypes: under the other-copy mixture each such read is
/// impossible in one of the two rows, and both rows become −∞ for every genotype.
#[test]
fn review_reads_placed_nowhere_of_both_alleles_leave_a_finite_row() {
    let alleles = locus(&[b"A", b"C"]);
    let table = diploid(2);
    let both = linked(&[
        at_mapq(observation(0, 0, 5, -15.0), 60),
        at_mapq(observation(1, 0, 5, -15.0), 60),
    ]);
    let rows: Vec<SupportedAllele> = both
        .iter()
        .map(|observation| {
            merge_row(
                observation,
                ReadClassSplit::of_class(
                    ReadClassCode::TOP_IN_PLACE,
                    observation.num_reads,
                    observation.mapq_sum,
                    MisplacementSums::NONE,
                ),
            )
        })
        .collect();
    let evidence = GenericSampleEvidence::new(&both, 0.0, &[]).with_class_rows(&rows);
    // A chance of 1, which `from_section` accepts from a file.
    let tables = fitted(&[(ReadClassCode::TOP_IN_PLACE, 1.0)]);
    assert!(
        tables.site_divergence().is_some(),
        "run without PVC_READ_STRAY_SITE: the mixture is the default"
    );

    // As before the amendment: reads from elsewhere at `u`, a finite row.
    let uniform = stray_row(
        &evidence,
        &alleles,
        &table,
        ContaminationMixture::uncontaminated(),
        &tables.clone().with_uniform_elsewhere(),
    );
    assert!(uniform.iter().all(|value| value.is_finite()), "{uniform:?}");

    // Under the mixture: fails today, every entry −∞.
    let mixed = stray_row(
        &evidence,
        &alleles,
        &table,
        ContaminationMixture::uncontaminated(),
        &tables,
    );
    assert!(mixed.iter().all(|value| value.is_finite()), "{mixed:?}");
}
```

Expected today: the first assertion passes, the second fails with a row of `-inf`.

### 3.3 (Minor) The other-copy mixture doubles each generic row's cost

`assemble_genotype_log_likelihood_row` (`generic.rs:903–960`) calls `assemble_row_with` twice
under the default `δ`, once per `Elsewhere` arm, and allocates a fresh
`vec![LogProb(0.0); out.len()]` (`:940`) each time. Both happen once per sample per generic locus,
on every run with the model on. At a thousand samples that is a thousand allocations and twice the
per-read work per locus; the read loop was the hot path in earlier perf reviews. Two cheaper
shapes: keep the second row in `GenericRowScratch` (no allocation), and compute both arms in one
pass over the observations, since only `misplaced_shows` differs between them (`:1167`, `:1410`).
Risk: low; the rows must stay bit-identical, which the existing read-stray row tests check. Not
measured.

### 3.4 (Minor) Shallow rows from an earlier run reach a later run with autozygosity off

The first pass writes the shallow samples' rows into the user's `--parameters` file
(`call_from_psps.rs:496`). The calling pass reads every row (`:807`) whether or not this command
ran a first pass. So `call-from-psps` with `PVC_AUTOZYGOSITY=off` over the same psps and the
"same" file calls shallow samples with absent tables before any autozygosity run and with fitted
tables after one. The file records it (`fitted_by = "first_pass"`), and the `[autozygosity]`
section already works this way, so this may be acceptable; but anyone comparing runs needs to know
it, and it also widens §1's difference by the shallow samples whenever the file has been through a
first pass. Fix options: read only `estimate_parameters` rows where this command ran no first pass;
or say so in `read_stray.md` §3.3. One line either way.

### 3.5 (Minor) Re-thinning reads the mode from the environment

`read_cap.rs:144` scales an observation's whole misplacement sums only when
`ReadStray::from_environment()` is `On`. In `call-from-psps` the mode is the psps'
(`psp_caller.rs:320`), not the environment's. With `PVC_READ_STRAY=off` set at calling over psps
walked under the model, the per-class sums are scaled (`:150`, `read_class.rs:555`) but the
whole-observation sums are not. Calling reads the class sums where classes exist
(`generic.rs:1344–1355`), so this only reaches observations without classes, and only in psps that
need re-thinning. Fix: pass the cohort's mode into `thin_to_read_cap`.

### 3.6 Nits

- `record_run_foreign_share` (`read_stray.rs:205`) stores the run's mean `s` in a process-wide
  atomic (`artifact_correction.rs:1265`), read only under `PVC_PENALTY_CONTAMINATION_SCALE=on`.
  It is set by `from_section` alone, so direct mode never sets it, and in a test binary one
  test's value leaks into the next. Research path only.
- `src/read/misplacement.rs:241` says the model is "Off by default until calling reads the
  table"; `:254` makes it `On`. (Outside both halves' file lists; noted for whoever owns it.)
- `call_from_psps/misplacement.rs:265` compares `mapq_part == 26`; `TOP_MAPQ_PART`
  (`misplacement_table.rs:61`) says it.
- `AlleleSharedDifferences::add_pairs` (`cohort_observation.rs:223–239`) re-indexes a later
  sequence's masks onto the first-seen position list and drops bits at positions that list
  lacks. Only the share rule reads the masks, off by default. The shift `1 << to` cannot overflow:
  `to` indexes a list of at most `MAX_SHARED_DIFFERENCES` (32) positions.

## 4. Across the range

- **One sample.** `SampleRoute::of(depth, 1)` makes a shallow sample `ShallowAlone`: the collector
  gives it no tally and `section_of` writes a row with no floor (`misplacement_collector.rs:89–94`,
  `call_from_psps/misplacement.rs:180–183`). It is scored at stated MAPQ with no foreign share,
  as spec §8 says. A deep single sample gets its table and `s` from `estimate-parameters` in
  `call-from-psps` — and, per §1, not in direct mode, which is the one-sample route a user is most
  likely to take.
- **3 reads a position.** A shallow sample's table comes only from settled sites, which need a
  cohort; at one shallow sample there is none, by design.
- **Thousands of samples.** The collector holds three vectors of `CLASSES` floats per read group
  (`SettledTally`, `misplacement_table.rs:948–967`), fixed in size; the first pass's per-site
  `class_reads` is one small vector per sample per site, dropped after `offer`. The calling-side
  tables are one `Option<Vec<Option<f64>>>` per read group. `from_section`, `section_of` and
  `report_lines` find rows by linear search over names, about 5 × 10⁷ string comparisons once per
  run at 1,000 samples with ~54 class rows each — seconds at most. `report_lines` logs one line
  per read group, a thousand lines in the run log. The per-read cost is §3.3.
- **Hundreds of reads.** No new per-read state beyond a `SmallVec` of at most three groups per
  class (`generic.rs:1291`).

## 5. Checked and found sound

- **`ReadStrayParameters`** (`read_stray.rs`): a table exists only where the section has a floor
  for the read group; class rows of a read group without one are records only (`:241–243`).
  Out-of-range chances and shares, unknown classes and unknown read groups are refused. An
  unknown read group in `of` panics with the count (`:302–312`), and `set_read_stray` and
  `with_read_stray` assert the count matches the run's read groups (`run_parameters.rs:485–494`,
  `likelihood/mod.rs`), so a mismatch cannot index silently.
- **Fingerprinted class codes** land in their own half (`read_stray.rs:229–234`), covered by
  `a_fingerprinted_class_row_is_its_own_class`.
- **The row arithmetic** at `generic.rs:1206–1220` matches spec §3.1: `(1 − m)·((1 − s)·own +
  s·u_foreign) + m·u_elsewhere`, with `ln(1 − m) = ln(1 − a) + ln(1 − d)` per class
  (`read_stray_groups`, `:1302–1346`), and `s` replacing `c` per read group, never both.
- **The mixture's log-sum** (`:950–959`) guards the both-`−∞` case against `NaN`; §3.2 is about
  what that case means, not about the arithmetic.
- **Determinism.** The first pass hands sites to the collector in genome order on one thread
  (`two_allele_sites.rs:38–40`, `merge_and_call_streaming`), so its float sums do not depend on
  `--threads`. `section_of` sorts rows by sample and read group; the census site sample keys on a
  hash of the position (`misplacement_sites.rs`), not on arrival order; maps are `BTreeMap`s.
  `class_of_one_read` breaks ties by order and class (`cohort_merge/build.rs`).
- **The fingerprint of the segments** leaves out first-pass rows and keeps
  `estimate_parameters` rows (`autozygosity.rs:203–212`), with its own test.
- **The refusal of an old file** (`call_from_psps/misplacement.rs:49–89`) is applied identically on
  both passes, reading the file alone.
- **Partials** (`score_partials`, `generic.rs:1367–1480`) apply the same per-read-group `s` and
  the same `Elsewhere` arm, with compatibility standing in for allele identity.
- **The share-of-pairs rule** (`paralog_filter/shared_differences.rs`) is off unless
  `PVC_FOREIGN_SHARE` is set and panics on an unknown value; `rewrite_genotypes` handles
  multi-digit alleles and phased separators (its test covers `0/12` and `1|0`). The spill reader
  bounds the mask count (`spill.rs`, `MAX_PAIR_MASKS`).

## 6. Test coverage

- No test compares the two routes under the read-stray model with a deep sample in the parameters
  file; the existing route-parity checks pass because their fixtures have no `[misplacement]` rows
  or run under the defaults. That is how §1 went unseen until the tomato run.
- No test exercises the both-`−∞` case (§3.2).
- The first pass's collector is tested end to end on synthetic sites, including the deep sample
  beside a shallow one and a site not settled (`misplacement_collector.rs:230–364`); the census
  side is tested against the first pass's offered sites (`gatherer.rs` tests).
