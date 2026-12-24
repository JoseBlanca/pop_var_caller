# Code review: the hidden-duplication filter and the inbreeding along the genome, 2026-12-24

*Review of two parts of branch `principled` at f1916c5a, before that branch goes to `main`.
**Part 1** is the hidden-duplication filter: what `git diff main..principled` adds under
`src/run/paralog_filter/` and `src/paralog/`, and all of `src/paralog/locus_score.rs`, the function
that scores one record. **Part 2** is the inbreeding along the genome
(`src/calling/local_inbreeding/`, `src/cli/call_from_psps/autozygosity.rs`), which was reviewed on
2026-12-20 and is not reviewed again: this document checks that review's fixes, its open items and
what entered since. Line numbers are at f1916c5a. Every finding names the test or the input that
shows it; a finding that was only reasoned says so. Scratch for the runs is under `tmp/rvd/` of the
review's worktree (`../pop_var_caller-review-dupfilter`, branch `review-dupfilter`).*

## Summary

**Neither part has a defect that changes a call.** The scorer does what its comments and the spec
say, it returns a finite score from one sample to 5,000 and from 3 reads a sample to 100,000, and
on the 16-sample tomato gate the calls are the same at 1, 2, 3 and 6 threads and with the samples
given in reverse order. Every fix of the 2026-12-20 review of the inbreeding step is at head with
its test, and no commit has touched that step since.

Three small defects were found, all in the files the inbreeding step writes and reads, and all
three are fixed. Two questions are for the owner: one new (the filter's two frequency grids were
sized for tens of samples and penalise rare variants and rare duplications at thousands), one
already open (the inbreeding chain across a long gap), for which this review gives a
recommendation.

| # | severity | finding | where | shown by | state |
|---|---|---|---|---|---|
| 1 | Minor | The check that a segments file belongs to this run's psps depends on the order the psps are named in. Naming the same files in another order under `PVC_AUTOZYGOSITY=use` is refused as "a psp set other than this run's" | `src/cli/call_from_psps/autozygosity.rs:300–329` | unit test, §2.1 | fixed |
| 2 | Minor | When the lock beside the parameters file cannot be created — the file sits in a directory the run cannot write to — the message is "creating the lock …: permission denied". It does not say that the default run writes there, nor what to do | `src/cli/call_from_psps/autozygosity.rs:138–162` | unit test, §2.2 | fixed |
| 3 | Nit | The segments-file reader accepts three malformed shapes: a contig named `sample` is refused as a broken sample line; a block with more segment lines than its count is read; a second block for a sample silently replaces the first | `src/calling/local_inbreeding/segments.rs:330–400` | three unit tests, §2.3 | fixed |
| 4 | Medium, design | The filter integrates the variant's frequency over 200 evenly spaced values, and the duplication's frequency over 40 values from 0.004 to 0.6. At 5,000 samples a duplication carried by one sample scores −30 where a grid reaching 1 in 10,000 gives about +3, and a real variant in 10 samples loses 11.5 log units of support | `src/paralog/model_params.rs:32–45`; `src/paralog/locus_score.rs:323–356` | measured with the scorer, §1.4 | owner's decision; not built |
| 5 | Medium, design (open since 2026-12-20) | Across a gap longer than both fitted segment lengths the inbreeding chain swaps state instead of forgetting it | `src/calling/local_inbreeding/model.rs:326–340` | the 2026-12-20 review's test | owner's decision; recommendation in §2.5 |
| 6 | Minor (cannot be fixed in the files this review may edit) | When the segment fit fails, the emission file of the first pass stays beside the parameters file | `src/cli/call_from_psps.rs:505–516` | read in the code, not run | described, §2.6 |
| 7 | Process | The stored baseline of `scripts/code_quality_oracle.sh` was recorded 165 commits ago: at head 59 of its 69 outputs differ from it, so the gate cannot say "identical" for any change | `scripts/code_quality_oracle.baseline` | ran it at head, §3 | described; the review compared against its own run at head |

**The three leads of Part 1.**

1. *Samples that do not carry the variant, and are deep, raise the score.* Reproduced with the
   scorer alone, and it is what the model says, not an accident of the code (§1.1). Whether that
   depth should count is the owner's decision and nothing was changed.
2. *Does the result depend on the `--regions` boundary, the thread count or the sample order?*
   Regions: yes, by design. Threads: no. Sample order: no in the written output; the score itself
   moves in its thirteenth digit (§1.2).
3. *Does every depth the filter uses count overlapping mates once, as the caller does?* Yes for
   everything outside repeats. Inside a short tandem repeat neither the caller nor the filter
   applies the mate rule: both count the two mates as two reads. That is one already-open item,
   not a disagreement between filter and caller (§1.3).

## What the earlier reviews covered and what they left

| review | what it read of these two parts | what it left |
|---|---|---|
| `windowed_inbreeding_2026-12-20.md` | All of Part 2: the model, the emission and segments files, the step's driver. Seven fixes, each with a test | The items now listed in spec `local_autozygosity.md` §7 (the long-gap swap, the per-chromosome recipe, fewer than five samples, `off` and the misplacement tables, the fit's memory, what the fingerprint leaves out) |
| `read_stray_calling_2026-12-20.md` | In Part 1, only the research rule that counts read pairs shared between two variants (`PVC_FOREIGN_SHARE`, off by default) and the bound on what it stores per record | The scorer, the three passes, the local rate, the range ends |
| `review_principled_2026-12-21` (merged a77ffe17) | Nothing in `src/paralog/` or `src/run/paralog_filter/` | — |
| `psp_route_2026-12-23.md` | The environment switches of both parts (a mistyped value is now refused at the start); ran the lock (a second job is refused and told the procedure); ran the `estimate` then `use` procedure; measured the filter's dependence on regions (39 fewer sites kept when 16 tomato samples are called region by region) | The scorer and the filter's arithmetic; the segments reader; the order of the psps under `use` |

So before this review nobody had read `src/paralog/locus_score.rs` for `principled`, nor run the
filter at the ends of the range.

## 1. The hidden-duplication filter

### How it works, in the terms used below

For every record the filter compares two explanations of what the samples show. *Real variant*:
every sample has one copy of this stretch, so every sample's depth should be near its usual depth,
and a heterozygote's reads split one to one. *Hidden duplication*: some samples carry extra copies
that the reference lacks, reads from all copies pile onto this one place, so a carrier is deeper
than usual and the "variant" is a difference between copies, seen in a fixed fraction of the
carrier's reads. The score, written as `PARALOG_LR`, is the logarithm of how much better the
second explanation fits than the first: above zero favours duplication.

A sample's depth enters as *copies*: the depth of the 500 bases around the record divided by that
sample's fitted one-copy depth. The score is then turned into a probability with the rate of
duplications fitted on the run and adjusted by the records within 25,000 bases either side, and
records above a cut chosen for the asked false-discovery rate are flagged.

### 1.1 Lead 1: deep samples that do not carry the variant

**Reproduced, and it follows from the model.** The scorer was given 300 samples at 3 reads each,
one of them a carrier (23 of 23 reads show the variant, one copy of depth):

| the other samples | score |
|---|---|
| all at one copy of depth | −23.8 |
| four of them (0 of 8 reads show the variant) at two copies | −23.7 |
| the same four at four copies | **+185.7** |

Four samples with no read of the variant move the record from "real, firmly" to "duplication,
firmly", on their depth alone.

Why: under the real-variant explanation every sample must sit at one copy, and a sample at four
copies is far out on that curve whatever its reads say (`locus_score.rs:477`, the term
`ln_normal(copies, 1, σ₀)` added for every sample). Under the duplication explanation a sample may
carry the duplication with the differing base on only one of its copies — one in eight for the
largest case the scorer tries (`enumerate_carrier_configs`, `locus_score.rs:634–661`). Eight reads
with none showing the variant cost that explanation about one log unit. So at low depth "does not
carry the variant" and "carries the duplication, variant not sampled" cannot be told apart from the
reads, and the depth decides.

**The code does what its comment and the spec say** (`hidden_paralog_filter.md` §3.2, §5): the
depth of every usable sample enters both explanations; no sample is left out for having no variant
read. This is the owner's decision to make and nothing was changed. What the review can add is
where the effect comes from, because it bounds the options: the depth of a non-carrier only speaks
for a duplication *of this record* if the duplication's two copies differ at this base in that
sample too. A deep stretch that many samples share and one sample's private variant inside it are
two different events, and the scorer has no way to say so.

### 1.2 Lead 2: regions, threads, sample order

**Run:** `scripts/run_invariance_oracle.sh` on the 16-sample tomato gate, two 100,000-base regions,
filter and inbreeding step on (log `tmp/rvd/invariance.log`). Every comparison came back the same:

- **Threads.** Calls from psps at 1 thread against 2, 3 and 6: the same 3,026 records, byte for
  byte, and the same 48,608 window depths. The same on the route from alignments (3,041 records).
  In the code, the local rates are summed in position order whatever the thread count
  (`windowed_prior.rs:277`, the sort; `:317–328`, a parallel map that keeps the bins' order).
- **Sample order.** The psps given last to first: the same records once the sample columns are put
  back in name order. The score is *not* identical to the last bit, because the samples are
  multiplied in the order given: for 300 samples the two orders gave 110.08542644610111 and
  110.08542644610156. `PARALOG_LR` is written to four decimals and the probability to six, so the
  output does not move. A test now holds the difference below 1e-9.
- **Regions: the result depends on them, by design.** The one-copy depth of each sample, the rate
  of duplications, the typical window's rate and the cut are all fitted on the records of the run.
  A run over one chromosome fits them on that chromosome. The psp-route review measured it: 39
  fewer sites kept when the gate is called region by region. With the filter off the calls are the
  same whole or region by region (3,063 records, the oracle's last line).
- **The 50,000-base windows do not depend on where a region starts.** They are laid on a fixed grid
  of 10,000-base bins counted from the contig's first base (`windowed_prior.rs:297–301`), not from
  the region's. What changes at a region's edge is which records exist to fill them: a record
  within 25,000 bases of the edge sees only the records on its side.

### 1.3 Lead 3: are overlapping mates counted once everywhere the filter looks?

When the two mates of a read pair overlap, the caller keeps one observation for the bases they
share (default since 24fb193f). The filter uses three depths, and each was traced to where it is
counted:

| depth the filter uses | where it comes from | counts a pair once? |
|---|---|---|
| reads showing the variant and total reads of each sample | the record's own read counts | yes outside repeats |
| depth of the 500 bases around the record | `window_coverage/depth.rs:84–190`: reads compared with the reference plus reads dropped by the per-position cap | yes outside repeats |
| the sample's one-copy depth | fitted on the same window depths | yes outside repeats |

The mate rule runs at each position before the per-position cap
(`locus_generation/pileup/genome_walk.rs:1537`), so the reads kept, the reads the cap drops and
the reads compared with the reference are all counted after it. Numerator and yardstick are
counted the same way.

**The exception is inside short tandem repeats.** The repeat path (`src/locus_generation/ssr.rs`,
`ssr/`) has no mate rule, so both the read counts of a repeat record and the depth at its
positions count two overlapping mates as two reads. Filter and caller agree with each other there
— both count reads — but a 500-base window that is largely repeat is deeper, relative to the
one-copy depth, than the same window would be elsewhere. `doc/devel/todo.md` already lists "The
STR path still counts overlapping mates twice (open)", about 1 read in 100 at 30x. This review did
not measure what it does to the filter; it is named here so the item is not thought to be about
the caller alone.

### 1.4 Finding 4: the two frequency grids at thousands of samples (owner's decision)

The real-variant explanation averages over the variant's frequency on **200 evenly spaced values**
between 1/2N and 1 − 1/2N (N samples). The duplication explanation averages over the fraction of
samples carrying the duplication on **40 evenly spaced values from 0.004 to 0.6**
(`model_params.rs:32–45`, values inherited from the prototype, which ran on 63 samples).

At 63 samples the first grid's spacing, 0.005, is below the lowest frequency, 1 in 126. At 5,000
samples the lowest frequency is 1 in 10,000 and the next grid value is 0.005 — fifty times higher —
so every frequency between 1 and 50 copies in 10,000 is represented by one of two values far from
it. The second grid cannot represent a duplication rarer than 4 samples in 1,000 at all.

**Measured with the scorer**, 5,000 samples at 30 reads, all at one copy unless said, comparing the
default grids with a finer one (4,000 values) and with a duplication grid that starts at 1/2N:

| the record | default score | what the finer grid changes |
|---|---|---|
| real variant, one heterozygote | −43.0 | duplication side +31.9: about **−10** |
| real variant, 10 heterozygotes | −38.2 | real side +11.5, duplication side +13.2 |
| real variant, 25 heterozygotes | −74.0 | real side +9.3 |
| duplication in one sample (two copies, 20 of 60 reads) | **−30.3** | duplication side +31.9, real side −1.3: about **+2.9** |
| duplication in 10 samples | +85.4 | real side +11.5, duplication side +13.2 |

The fourth row is the one that matters: a duplication private to one sample among 5,000 is scored
as firmly real because no value of the grid lets one sample in 5,000 carry it. At 300 samples the
lower end, 0.004, is close to one carrier (1 in 300), so the 300-accession tomato results are not
affected by this.

**Not built**, for two reasons: it changes calls, and the right spacing is a modelling choice.
**Recommendation:** space both grids evenly in the logarithm of the frequency from 1/2N upwards,
with the number of values fixed (the cost per record is proportional to it, and the tables hold
48 bytes for each value and sample: 48 MB at 200 values and 5,000 samples). Then measure on the
300-accession cohort and on a simulated cohort of thousands before adopting it.

### 1.5 The ends of the range

| input | what the code does | how checked |
|---|---|---|
| one sample | scores it; −5.97 at 3 reads and one copy. A record no sample can score gets no score and is kept | scorer run; existing test `no_usable_samples_is_neutral` |
| 5,000 samples, 3 and 300 reads | finite: −40.1 and −192.6. The two explanations multiply one factor a sample and go back to logarithms every 16 samples, sample by sample if a product underflows (`locus_score.rs:510–527`, `:602–622`) | new test `the_score_is_finite_from_one_sample_to_thousands_at_3_and_300_reads` |
| 3,000 samples at 100,000 reads | finite, −1,758 | scorer run |
| memory at thousands of samples | per record, a few numbers a sample; fixed tables of 48 bytes × 200 × N and 32 bytes × 40 × N: 54 MB at 5,000 samples. The spill file holds one record at a time in memory | read in the code |
| a window with no variant | has no bin and no rate; nothing reads it (`windowed_prior.rs:297–301` builds bins only where a record is) | existing test `with_no_scored_record_the_anchor_is_the_run_wide_rate` |
| a contig shorter than a window; the last, partial window; a record at position 0 | a window never uses the contig's length: it is the records within 25,000 bases of the bin's centre on the same contig, and the left edge stops at 0 | new test `a_window_does_not_reach_into_another_contig` |
| a 500-base depth window with too few covered positions | the sample has no depth at that record and is left out of its score | existing tests in `window_coverage` |

### 1.6 Aborts a legal input can reach

None found. The `assert!`, `expect` and `panic!` outside tests in `src/paralog/` and
`src/run/paralog_filter/` were listed and read. They are of three kinds: slices built together
that must have one length (`windowed_verdicts`, `windowed_prior.rs:262–265`); values the passes
write and read back themselves through the spill file; and the two research switches, whose values
are now checked at the start of the run (`src/cli/environment_switches.rs`, the fix of the
psp-route review). A sample with no coverage model, a record with more variant reads than total
reads, a σ₀ of zero and a mismatched table are each turned into "not scored"
(tests `score_stays_finite_when_alt_exceeds_total`, `degenerate_sigma0_sample_is_dropped_not_nan`,
`mismatched_sigma0_length_is_neutral`).

### 1.7 Two things worth knowing that are not defects

- **The filter uses each sample's genome-wide inbreeding coefficient; the caller uses the
  coefficient of the segment the record is in.** The spec says so (`hidden_paralog_filter.md`
  §3.2). In a sample that is mostly autozygous, a heterozygote inside one of its few
  non-autozygous segments is called with a low coefficient and then scored by the filter with a
  high one, under which a heterozygote is less expected and a duplication more.
- **The per-pair lists for the research rule are stored in the spill file even with the rule off.**
  Bounded (2^20 a record) and off the output.

## 2. Inbreeding along the genome

### What the 2026-12-20 review fixed, at head

| fix | commit | its test, run at head |
|---|---|---|
| A sample asked for twice is read twice; a file cut inside a chunk's first word is refused | ad67adad | `a_sample_asked_for_twice_is_read_twice`, `a_file_cut_inside_a_chunks_first_word_is_refused` |
| Switches a megabase divided by the stretch they were counted on | e9ef9f59 | `switches_a_megabase_are_divided_by_the_stretch_they_were_counted_on` |
| Segments reader: mixture range, outcome word, last block's count | 77fc9d8e | `a_mixture_outside_zero_to_one_is_refused`, `an_unknown_outcome_is_refused`, `the_last_block_is_held_to_its_segment_count` |
| A second run estimating with one parameters file is refused | 6943a575 | `a_second_run_estimating_with_one_parameters_file_is_refused` |
| The fit's memory per site, 110 → 73 bytes | a856e1aa | none of its own; it changes no result |
| Spec text | 8a50d0e8 | — |

All six commits are ancestors of f1916c5a and the seven tests pass (331 tests of the two parts
pass, 0 fail). **Nothing entered after that review:** `git log a77ffe17..f1916c5a` over
`src/calling/local_inbreeding/` and `src/cli/call_from_psps/autozygosity.rs` is empty.

**The lock's message tells the user what to do** when another run holds it: it names the
parameters file, says why two runs cannot share it, and gives the procedure — estimate once with
`PVC_AUTOZYGOSITY=estimate`, call each part with `=use`, or set `=off`
(`autozygosity.rs:99–106`). What it did not cover is the lock failing for another reason: finding 2.

### 2.1 Finding 1: the same psps in another order are "another psp set" (fixed)

A segments file carries two digests so that calling can refuse segments made for other data: one
of the parameters file, one of the psps. The psp digest hashed each file's sample name and footer
**in the order the run named them** (`fingerprint_of`, `autozygosity.rs:300–329`; spec §4.3 said
"in the run's order").

**Input:** estimate once with `--psp a.psp --psp b.psp`, then call a chromosome under
`PVC_AUTOZYGOSITY=use` with `--psp b.psp --psp a.psp` — a shell glob in one job and a file list in
the other is enough. The second run is refused: *"computed from a psp set other than this run's"*.
The remedy the message implies is to estimate again, which is the expensive pass. Nothing about the
segments depends on the order: they are looked up by sample name, and the oracle shows the calls
do not depend on it either (§1.2).

**Test:** `the_psp_set_digest_does_not_depend_on_the_order_of_the_psps` writes two psps and asks
for the digest in both orders; before the fix the two differ.

**Fix:** the per-file entries are sorted before hashing. **Consequence:** a segments file written
before the fix for two or more samples whose psps were not named in sample-name order no longer
matches and must be estimated again. A one-sample file (HG002, HG06807) is unchanged.

### 2.2 Finding 2: a lock that cannot be created (fixed)

With `--parameters` and ploidy 2, the default run estimates segments and writes three files beside
the parameters file, the lock first. **Input:** a parameters file in a directory the run cannot
write to (a shared, read-only results directory). The run stops with *"creating the lock
/shared/cohort.parameters.toml.autozygosity.lock: Permission denied"*. A user who only asked for
calls is not told that calling writes beside the parameters file, nor that `PVC_AUTOZYGOSITY=off`
or a copy of the file elsewhere gets them going.

**Test:** `a_lock_that_cannot_be_created_says_what_to_do` (a parameters path in a directory that
does not exist) checks the message names the lock, says the step writes beside the parameters file
and gives `PVC_AUTOZYGOSITY=off`. **Fix:** an error of its own for the two lock failures. The same
message serves a file system that has no locks, which was not reproduced here.

### 2.3 Finding 3: three malformed segments files the reader accepted or misread (fixed)

The segments file is written by `pvc`, so these need a hand-edited or damaged file; the reader
already refuses several such shapes (fix 77fc9d8e) and these three complete it.

| input | before | after |
|---|---|---|
| a reference whose contig is named `sample` | its segment lines are taken for sample lines: refused, "a sample line has five fields" | read as segments (a segment line has three fields) |
| a block that says 1 segment and holds 2 | read, both segments used | refused |
| two blocks for one sample | the second replaces the first without a word | refused |

Tests: `a_contig_named_sample_is_a_segment_line`, `a_block_longer_than_its_segment_count_is_refused`,
`a_second_block_for_a_sample_is_refused`.

### 2.4 The open items of spec §7, one by one

None of them is a defect this review could settle inside the files it may edit; each is restated
with what the review adds.

| open item | what this review adds |
|---|---|
| the chain swaps state across a long gap | recommendation, §2.5 |
| the per-chromosome recipe in `doc/user/recipes.md` | still describes a procedure the code refuses; the working one is `estimate` once, then `use`. Finding 1 removes one way that procedure failed. The user guide is the owner's |
| below five samples the first pass and the fit still run though every sample comes out `not_inbred` | unchanged |
| `off` fits no first-pass misplacement table | unchanged; a decision |
| the fit's memory, 73 bytes a site for each sample being fitted, one sample a thread | unchanged; a decision |
| the fingerprint leaves out the regions and the run options that shape the first pass | still so. Needs the options passed down from `src/cli/call_from_psps.rs`, which this review may not edit. With finding 5 it matters more: segments estimated on one set of regions are accepted for another |

### 2.5 Finding 5: the long gap (owner's decision; recommendation)

The chain has three states: autozygous, not autozygous, and a cluster of false heterozygotes inside
autozygous ground. Between two sites `d` bases apart it leaves a state with probability
`1 − exp(−d/ℓ)`, ℓ being that state's fitted segment length (`model.rs:326–340`). When `d` is much
longer than both lengths that probability is 1 for both states: the chain is *certain to be in the
other state*, where it should have forgotten where it was and sit at each state's long-run share.
With both lengths at 300,000 bases, the chance of being autozygous 5 million bases after an
autozygous site comes out as 6 in 100 million instead of the long-run share. The 2026-12-20
review's failing test is kept at
`../pop_var_caller-review-principled/tmp/review/tests_autozyg/long_gap_forgets_the_state.rs`.

**Where it bites:** a cohort called over regions megabases apart (exome-like targets, or the
benchmark's region lists), and centromeres with no kept site. The shortest length the fit may
choose is 50,000 bases, so any gap above roughly 150,000 bases is affected to some degree. It does
not bite one human sample (never judged inbred) nor a single region.

**Not built**: it changes the model and its fit, and neither measurement this review could run
would show it — the tomato gate is one region and the human samples are single.

**Recommendation:** the exact two-state form for the autozygous/not-autozygous pair,
`P(az → not az) = (1 − π)·(1 − exp(−d·(1/ℓ_az + 1/ℓ_naz)))` with π the autozygous long-run share,
and the cluster state nested inside autozygous as now. It equals today's value for short gaps and
tends to the long-run share for long ones. The cost is that the length update of the fit no longer
has a one-dimensional closed form; a two-dimensional search over the two lengths on the same
expected counts replaces it. Judge it on a simulated inbred cohort called over regions a megabase
apart: today's form should show fitted lengths inflated there. The cheap alternative, restarting
the chain at every gap above some length, throws away what a 200,000-base gap still tells and adds
a constant with no principle behind it.

### 2.6 Finding 6: the emission file after a failed fit (not editable here)

The first pass writes an emission file beside the parameters file — about 3 bytes a site and
sample, gigabytes for a large cohort — and the run removes it after the fit
(`src/cli/call_from_psps.rs:513–516`). The fit's call two lines above returns early on any error,
so a fit that fails leaves the file. By then the parameters file has also been rewritten with the
first pass's misplacement tables (`:498–503`), which is harmless: the fingerprint leaves those rows
out. **Read in the code, not run.** The fix is to remove the file on the error path too; it is in
a file this review may not edit.

### 2.7 Is the code ready for a command-line option for the mode?

The psp-route review (§3) proposes an option in place of `PVC_AUTOZYGOSITY`. Not built. The code is
nearly ready: the variable is read in one function (`mode_from_environment`,
`autozygosity.rs:166–195`) that returns "asked for this mode", "off" or "nothing said", and one
place consumes it (`call_from_psps.rs:463–472`). Three things an option needs beyond a field in the
arguments:

- **`--output` is required even under `estimate`**, which writes no calls. The option should make
  it optional there, or `estimate` should be a mode that refuses `--output`.
- **Three error messages name the variable** through the constant `MODE_VARIABLE`
  (`autozygosity.rs:41`; four after the fix of finding 2). They must name the option instead.
- **The oracle and the invariance script set the variable** (`PVC_AUTOZYGOSITY=off` in both), as
  does the row in `src/cli/environment_switches.rs`.

## 3. How the fixes were checked

- **Tests.** Five new tests fail before their fix and pass after
  (`tmp/rvd/test_before.log`); four more hold behaviour that was right and untested (the scorer at
  thousands of samples and under a reversed sample order; a window at a contig's end; the local
  rate under a reversed record order).
- **Calls unchanged, tomato.** `scripts/code_quality_oracle.sh --identity` at head and after the
  fixes, digests compared with each other, because the stored baseline is stale (finding 7).
- **Calls unchanged, human.** HG002 and HG06807 at 30x, the stored psps of the five-chromosome
  runs on rick, one copy of the fitted parameters file each, `call-from-psps` with the default
  inbreeding step and `PVC_READ_STRAY=on`, built from f1916c5a and from the fixed branch; SHA-256
  of the VCF without its `##` lines.

### 3.1 The fixes and their measurements

| finding | commit | test that fails before |
|---|---|---|
| 3, segments reader | 9673fc2b | `a_contig_named_sample_is_a_segment_line`, `a_block_longer_than_its_segment_count_is_refused`, `a_second_block_for_a_sample_is_refused` |
| 2, lock message | 084baaa6 | `a_lock_that_cannot_be_created_says_what_to_do` |
| tests at the ends of the range (no code change) | 6d5cdde8 | — (four tests that pass before and after) |
| 1, order of the psps | 6a083b36 | `the_psp_set_digest_does_not_depend_on_the_order_of_the_psps` |

**No call changed.**

- **Tomato, the oracle's six cohorts** (16, 63 and 1 accession over 100,000 bases, the 3x and 15x
  sets, and the HG002 fixture): 68 of the 69 output digests are the same at f1916c5a and at
  6a083b36, every VCF among them. The one that differs is the segments file of the 16-accession
  run, and in it one line, `##psp-set-digest=` (bb692e314529af09 → 070b5a383b8f3772): the
  oracle names its psps in the order of the alignment files, which is not sample-name order. That
  is the consequence of fix 1 stated in §2.1.
- **Finding 1 end to end**, 16 tomato accessions: `PVC_AUTOZYGOSITY=estimate` with the psps in
  one order, then `=use` with them reversed. The build at f1916c5a stops with *"… was computed
  from a psp set other than this run's (file bb692e314529af09, run d3518e30da77915b): estimate the
  segments again for this run"*. The fixed build calls, and its 1,782 records are those of the
  default run once the sample columns are put in name order.
- **Human, five chromosomes at 30x** (chr16, chr19, chr20, chr21, chr22; rick, stored psps, one
  parameters file a sample, both builds):

  | sample | records | SHA-256 of the VCF without `##` lines, f1916c5a | 6a083b36 |
  |---|---|---|---|
  | HG002 | 476,949 | 4d54dd37…fa4339 | the same |
  | HG06807 | 585,312 | 0e7d95fc…56e9 | the same |

  The two segments files are also byte-identical between the builds (one sample each, so fix 1
  does not move their digest).
- **The whole suite** (`cargo test --lib --tests`) at 6a083b36: 5,942 passed, 0 failed, 16
  ignored.

## 4. What should change in documents this review may not edit

- **`doc/devel/todo.md`**: add finding 4 (frequency grids at thousands of samples) and finding 6
  (emission file after a failed fit); under the long-gap item, the recommendation of §2.5; under
  "The STR path still counts overlapping mates twice", that it also reaches the filter's window
  depth (§1.3); a line that the oracle's baseline needs recording on `principled`'s head
  (finding 7); under the command-line option for the mode, the three points of §2.7.
- **`doc/user/recipes.md`**, the large-cohort recipe: `PVC_AUTOZYGOSITY=estimate` once, then `use`
  for each chromosome (already asked for by the psp-route review); the psps may now be named in any
  order.
- **Spec `local_autozygosity.md` §4.3** is edited by the fix of finding 1 ("in the run's order"
  becomes "sorted").
