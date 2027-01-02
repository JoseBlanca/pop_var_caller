# Would the tests catch a defect in segment detection or in the January performance work? 2027-01-02

*Branch `cruft-mutants`, from `cruft-removal` at fec08499. Item 2.7 of
`doc/devel/cleanup_plan_2027-01.md`. Only tests were added; no line of program code changed. What was
only read and not run says so.*

## Summary

**226 deliberate wrong changes were tried, one at a time. The tests there were before caught 88 of
them, and new tests catch 96 more. Of the other 42, 16 cannot change a result that matters (judged by
reading the code) and 26 are still not caught; they are listed below.**

| code | tried | caught before | caught by new tests | cannot matter | still not caught |
|---|---|---|---|---|---|
| segment detection (`src/segment_detection`) | 114 | 54 | 52 | 0 | 8 |
| inbreeding at calling (`src/calling/local_inbreeding`) | 8 | 6 | 2 | 0 | 0 |
| performance work merged in January 2027 | 38 | 25 | 7 | 4 | 2 |
| left uncaught by the review of 2026-12-25 | 66 | 3 | 35 | 12 | 16 |
| **all** | **226** | **88** | **96** | **16** | **26** |

**No bug was found** that makes a call, a parameter or a segment wrong. One approximation in segment
detection is described below: correcting it would change outputs, so it was left for a decision.

81 tests were added, all in the library; the slowest takes 0.6 s, and all but three under 0.2 s. Each was seen to fail with its wrong change and to pass without it.

## How it was done

All the wrong changes were compiled at once into a copy of the source, each behind a switch read from an
environment variable, so that the program was built once and not 226 times. The copy is untracked; no switch is in the
branch's `src`.

Each change was run against the tests of its module. **The survivors outside segment detection were then
run against the tests of `cli::`, `run::` and the census, not against the whole library**: the whole
library took over 8 minutes a run at two threads, and those modules hold the tests that run whole
commands. Those left from the review of 2026-12-25 had already passed the whole library in that
review. The tests in `tests/` were not run with any wrong change.

**41 of the 52 changes to segment detection counted as caught by new tests may also be caught by one of
its 11 slowest old tests**, which were not run with them: they take about 95 seconds a change. So "caught
before" is a lower bound for that row. Of the 26 survivors of its quick tests that were run against the
slow ones, 7 were caught.

## Segment detection

The old tests plant a segment, run the detection and look for the segment. They caught most changes
that break the search, and few that only bias it. Examples of what passed them, and fails a test now:

- the depth expected at a rare GC content, known from a few windows, was taken as certain;
- a contig began with the shares of inbred and other genome swapped;
- a dense cluster of heterozygotes was as likely inside inbred genome as outside;
- windows without reads counted as time spent in a state;
- psps of two different references were taken together.

**Still not caught: 8.** All are inside `PieceState::judge_sample` (`src/segment_detection/fit.rs`) or the
rounds that call it, whose effect needs a whole detection to see. All passed the slow tests too.

| change | line |
|---|---|
| after an empty window, the next is still judged by the depth before it | fit.rs:559 |
| false heterozygotes not expected outside the listed sites | fit.rs:596 |
| each carrier of a duplication pays for its differences as the first does | fit.rs:685 |
| the rounds on depth alone do not start from the depth | fit.rs:711 |
| the samples in which a duplication could end are miscounted | fit.rs:741 |
| the samples called and the evidence they give are added, not the larger taken | fit.rs:754 |
| half steps in the first rounds and not in the last | fit.rs:775 |
| the second pass starts from the last rates | mod.rs:572 |

**For a decision: reads' sampling noise is counted twice in the depth model.** How many reads fall in a
window varies by chance. `OneCopyDepth::fit` takes that variance off the fitted spread once
(`depth.rs:281-283`), but the spread it starts from is the width of the observed peak, which already holds
it, with the same variance added again (`src/paralog/coverage_model.rs:760-761`). It is then added a
further time when a window is judged (`depth.rs:326`). Measured with reads placed at random, one-copy windows
deviate less than the model says: the mean squared deviation, which should be 1, is 0.40 at 30 reads a
base, 0.91 at 1 read and 1.12 at 0.3. So at high depth the depth says less than it could until the
first round has fitted each sample's own scatter, which corrects it for one copy (read, not measured) and
only roughly for other numbers of copies. The comment at `depth.rs:278` shows that the code's author knew
of the repeated term. The new test checks 0.3 and 1 read only, so it does not fix the value at 30.

## Performance work of January 2027

One survivor was real and no test saw it: **the permission to pass over positions before a census region,
kept for the next region** (`src/locus_generation/pileup/genome_walk.rs:1175`). On one tomato sample over
the first benchmark regions it changes the psp; every test passed. It has a test now.

Also caught now: carriage returns in a reference read as bases; positions of every contig drawn with the
first contig's name; a product of probabilities too small for a number; an STR starting at a region's last base.

Not caught: reads that end before a region reported as silent over it, a counter in the log
(genome_walk.rs:1424), and frequencies without a share credited in the fit (`expectation.rs:899`).

Cannot matter: an open record before a region no longer stops the passing over (genome_walk.rs:1412): the
test that walks 300 random regions both ways, and one tomato psp, come out the same. Rows left out of a
catalog are matched by their own span afterwards (`segments.rs:234`). Qualities above 93 are not valid in a
BAM (`shift_check.rs:402`). `container.rs:738` changes only memory and speed.

## The list of 2026-12-25

66 of its 181 were tried, the ones judged most likely to change a call, a parameter or an error. 35 have a
test now. Among them: log-likelihoods not rescaled, which stops the run on a very deep sample; four
alleles at ploidy 4 sent to a computation that stops the run; a sample's likelihoods written under another
sample where an earlier one is uncallable; the reference and alternative seeds swapped in a cohort of
several groups; both mates counted as a fragment; the run before a base measured the wrong way in reverse
reads; the least similar pair of groups merged and not the closest.

**Still not caught: 16.** They also pass the tests of `cli::`, `run::` and the census, which run whole
commands; they were not run through the comparison of outputs below.

- Exact posterior with groups, `exact_posterior/groups.rs` 499, 525, 612, 797, 1106, 1162, 1410 and 1411:
  where the points of the integral go, and its two ends. The posteriors stayed within the tests' 1 in 10,000.
- Three alleles or more, `minor_alleles.rs` 269, 326, 388, 396 and 530: the starting shares, and haploids.
- `local_inbreeding/model.rs:685`: the fit takes every site and not every k-th (time, and the last digits).
- `read_class.rs:320`: a read group with as many paired reads as unpaired counted as paired.
- `genetic_groups/mod.rs:413`: the axes not weighted before the first grouping.

One more, `model.rs:1101` (a genotype's frequency may reach 0), fails only the two tests that compare
checksums of a whole run.

## What the comparison of outputs catches

`scripts/code_quality_oracle.sh --identity` was run with the switched program. With no change on, all 71
checksums match. Then, for changes no test caught at that point:

- **four of the eight changes to segment detection still not caught** (`fit.rs` 596, 685, 711 and 754), one
  at a time: each changes the segments, the parameters and the calls of the 16 tomato samples, and nothing
  else. The other four were not run. So the comparison of outputs does guard this code, against a change
  that was not meant, though it cannot say which output is right.
- **five changes of the performance work at once** (`genome_walk.rs` 1175, 1412 and 1424, `segments.rs:234`,
  `expectation.rs:899`): every psp, parameters file and most of the VCFs differ. Tried apart, in `generate-psps` on one
  tomato sample, only line 1175 changes the psp; whether `expectation.rs:899` changes the parameters
  was not separated.

## Left out

- The other 115 of the 181, among them all 50 in `misplacement_table.rs` and `read/misplacement.rs`.
- `src/run/misplacement_sites.rs`, `src/cli/estimate_parameters/misplacement.rs`,
  `src/calling/likelihood/mapping_contrast.rs` and `src/run/cohort_merge`, which other work was changing.
- Changes that could only alter a log message or the speed were not written.

## Checks on the clean branch

`cargo test --lib --tests`: 6,239 library tests pass, 0 fail, 8 are ignored; every test in `tests/` passes.
`cargo clippy --all-targets` gives only the two old warnings of `vendor/noodles-cram`; the documentation
builds with warnings as errors; the touched files pass `rustfmt --check`.
