# Review: the shift check at a reach of 500 bases, and the abort in `call-from-psps` on a cohort in groups

Date: 2026-12-23. Code reviewed: branch `principled` at `9b47eaa5`. Every line number below is
a line of that commit.

Two unrelated areas were reviewed, because both have to be right before `principled` goes to
`main`:

1. **The shift check** (`src/read/shift_check.rs`, and its caller in `src/read/left_align.rs`).
   For every read with a mismatch it asks whether moving one end of the read along the
   reference would explain the mismatch, and if so lowers the quality of the bases explained.
   Until today it tried moves of up to 60 bases; commit `9b47eaa5` made 500 the default.
2. **The stop in `call-from-psps`** on the 300-accession tomato cohort, "sample row N's
   posterior has no mass", reported in dv-gap's `doc/devel/reports/day_2026-12-20_cohort_check.md`.

This was one reviewer reading the code and running tests against it, not the twelve-category
review of the `rust-code-review` skill. A finding marked *demonstrated* has a test or a measured
input behind it; one marked *read, not demonstrated* was found by reading and no input was run.

## Summary

- **The cohort stop is reproduced and explained**, and it is two defects, not one. Both are in
  the code that calls a site with three or more alleles on a cohort split in genetic groups.
  Neither is the defect that commit `cfc4c59c` fixed.
  - A sample with shares in several groups, at a site with three alleles, gets a *negative*
    likelihood when its row of the membership file sums to slightly more than one, or when
    the third allele is so rare that its share is below what a 64-bit number can hold next
    to 1. The run then stops with the message the cohort showed. Where it does not stop it
    can call the sample wrong with full confidence (finding 1).
  - A second, different stop, `lgamma requires x > 0, got 0`, was found on the way: any
    cohort in groups, mixed samples or not, at a site whose third allele has a prior weight
    of 1e-12, which is what a repeat locus gives a length nobody carries (finding 2).
- **The shift check at 500 bases is correct as far as this review could test**: the reference
  window is right at both ends of a contig and on contigs shorter than the margin, the
  reference cache is not re-read, and the cost grows in proportion to the reach, not faster.
  What it found is a cost that can be halved with no change of output (finding 3), one defect
  that predates the longer reach and whose fix, measured, made calls slightly worse and is not
  proposed (finding 4), and tests, switches and comments that still describe a reach of 60
  (findings 5, 6, 10).
- Three questions are for the owner and nothing was built for them (findings 7, 8, 9).

## Findings

| # | Severity | Where | What | Status |
|---|---|---|---|---|
| 1 | critical | `calling/inference/exact_posterior/groups.rs:1216`, `:1225`; `minor_alleles.rs:625-626` | A sample in several groups gets a negative likelihood at a three-allele site: the run stops, or the sample is called wrong | demonstrated |
| 2 | critical | `groups.rs:658`, `:1281` | `lgamma requires x > 0, got 0` at a three-allele site with one allele's prior at 1e-12 | demonstrated |
| 3 | medium | `read/shift_check.rs:272-301` | The check's first, cheap test costs twice what it needs to | demonstrated (timing) |
| 4 | medium | `read/shift_check.rs:328`, `:341` | Bases of quality below 10 count towards the shortest part of a read that may be moved, so a real SNP beside a low-quality read end is capped every time | demonstrated in simulation; the fix measured worse on real reads and is not proposed |
| 5 | medium | `read/shift_check.rs:99-137` | A mistyped value of a shift-check switch is not reported: a mistyped prior turns the check off | demonstrated |
| 6 | medium | `read/shift_check.rs:387-411`, `:558-583`, `:601-613` | No test runs the check at the default reach and shortest moved part (500 and 10) | read |
| 7 | medium, owner's decision | `cli/generate_psps.rs:908`; `psp/header.rs` | A psp file does not record the reach it was written with | read |
| 8 | medium, owner's decision | `exact_posterior.rs:619`; `groups.rs:1247`; `minor_alleles.rs:796` | One sample with a degenerate computation stops the whole run | read |
| 9 | low, owner's decision | `genetic_groups/membership.rs:146` | A membership row that sums to 0.999 or 1.001 is accepted and used as it is | read |
| 10 | low | `read/shift_check.rs:20`, `:44-47`, `:94-97`, `:139-157`; `read/left_align.rs:244-247` | Comments that describe a reach of 60, an experiment, or a read that fetches no reference | read |
| 11 | low | `read/left_align.rs:208-222` | A read within 500 bases of a contig's end fetches its reference twice; moves towards the end are not tried | read |
| 12 | low | `locus_generation/pileup/open_record.rs` (release-only test) | `cargo test --release --lib` does not compile | demonstrated |
| 13 | note | `read/shift_check.rs` | Cost on reads of 10,000 bases | measured |

---

## Part 2 first: the stop in `call-from-psps`

### What the cohort run showed

From `day_2026-12-20_cohort_check.md`: 9 of 11 runs on 300 tomato accessions stopped at
`groups.rs`, in `write_posterior`, reached through `fill_mixed`, `fill_posteriors`,
`integrate_minor_total` and `run_minor_alleles_together`. The totals printed were *negative*,
from −7.5 to −9.7e44. About 95 of the 300 samples had shares in more than one group. Rounding
every sample's membership to a single group made all the runs finish. The stop was seen at
`f0ddb1cc`, which contains `cfc4c59c`, and at `ad0be32c`, which does not.

**So `cfc4c59c` is not this.** That commit fixed a total of zero (every term underflowed, the
moments were 0/0). The cohort's totals are negative, and the stop persisted with that commit
in.

### Finding 1 (critical): a mixed sample at a three-allele site gets a negative likelihood

**The path.** At a site with three alleles the caller treats the two rarer ("minor") alleles
together first, then splits them: it computes, for each sample, the *share* of each minor
allele among the minor copies, a number between 0 and 1. With two minor alleles the two
shares sum to one.

Three lines take a small number as "one less a number near one":

- `groups.rs:1216` and `:1225`. For a sample with shares in several groups (a *mixed*
  sample), its prior for carrying no copy of an allele is computed as
  `1 − 2·mean + square`, where `mean` is the average, over its groups, of the allele's
  frequency weighted by the sample's group shares. The shares are used as read from the
  membership file. A row that sums to 1.0005 gives a `mean` of up to 1.0005.
- `minor_alleles.rs:625`. The second minor allele's share is set to `1 − (the first's)`.

The first allele's share is read from that prior. When the prior says "more than one", the
second allele's share is negative. The next step multiplies the sample's genotype likelihoods
by these shares (`minor_alleles.rs:432`), so the sample's likelihood of carrying one copy of
the second allele is negative, and the sum over genotypes can be negative. `write_posterior`
(`groups.rs:1247`) then stops the run.

**Input 1, a membership row that sums above one.** Twelve samples in two groups. Seven show
20 reads of the reference allele, four show 20 reads of allele 1. Sample 1 shows 15 reads of
the reference and 15 of allele 2, and nobody else carries allele 2. Sample 1's membership row
is `0.6005, 0.4`: it sums to 1.0005, inside the 0.001 the membership loader accepts
(`membership.rs:24`). Prior weights of the three alleles: 5, 0.3 and 1e-12; drift (F_ST) 0.2
in both groups.

Result at `9b47eaa5` with finding 2 fixed: sample 1's share of allele 2 comes out as
−0.0005, and the run stops with

```
sample row 1's posterior has no mass: -2634570195105352000000000
```

The same happens at 300, 1,000, 2,000 and 4,000 samples. **It does not need a prior weight of
1e-12.** With 300 samples and an ordinary prior weight for allele 2:

| allele 2's prior weight | smallest excess of the row's sum over 1 that stops the run |
|---|---|
| 0.001 | 0.00001 |
| 0.0001 | 0.000001 |
| 0.000001 | 0.0000001 (the smallest tried) |

The rule behind the table: the run stops when the row's excess over one is larger than the
share allele 2 would have without this sample's own reads, which is about its prior weight
divided by the number of minor-allele copies in the cohort. A membership file written with
five or six decimals has rows that sum to 1.00001 or 1.000001, so a cohort of a few hundred
samples meets the condition at every three-allele site where a mixed sample is the only
carrier of the third allele. That fits 9 runs of 11 stopping, and it fits all runs finishing
once every sample is in a single group (the mixed path is then never taken).

*What was not checked:* the cohort's membership file and psp files are not available here, so
the row sums of the real file and the site of each stop were not looked at. The reproduction
has the same message, the same call path and the same sign as the cohort's; it is not proof
that every one of the nine stops is this input.

**Input 2, a row that sums to one, in a large cohort.** The same cohort with sample 1's row
`0.6, 0.4`, or `0.6000000000000002, 0.4` (one unit in the last place above 0.6, which a
membership file normalised by a program can hold). Allele 2's share without sample 1's own
reads is 1.8e-15 at 300 samples and 2.2e-16 at 4,000: at that size "one less the first
share" is the rounding error of the first share. Results at `9b47eaa5` with finding 2 fixed:

| samples | sample 1's row | sample 1's reads (ref, allele 1, allele 2) | result | right answer |
|---|---|---|---|---|
| 1,000 | 0.6000000000000002, 0.4 | 0, 0, 30 | stops: `posterior has no mass: -1.9e49` | 2/2 |
| 2,000 | 0.6000000000000002, 0.4 | 0, 0, 30 | stops: `-1.85e49` | 2/2 |
| 2,000 | 0.6, 0.4 | 0, 0, 30 | **called 1/2, posterior 1.0** | 2/2 |
| 4,000 | 0.6000000000000002, 0.4 | 15, 0, 15 | **called 0/0, posterior 0.99997** | 0/2 |
| 4,000 | 0.6000000000000002, 0.4 | 0, 0, 30 | posterior spread over 0/0, 0/1, 1/1 | 2/2 |

The two rows in bold are the worse failure: no stop, and a confident wrong genotype. The same
sample with all its membership in one group is called right at every size (posterior above
0.999 on the right genotype).

Input 2 needs a prior weight near the floor of 1e-12, which is what a repeat locus gives an
allele length its fitted distribution puts no mass on (`MIN_ALT_CONCENTRATION`). It is the
"thousands of samples" end of the range the caller is meant to cover.

**The fix (built).** Compute each small quantity directly as a sum of terms that cannot be
negative, never as one less its complement:

- In `fill_mixed`, keep for each group the averages of `p²`, `p(1−p)` and `(1−p)²` of its
  allele frequency `p`. The sample's prior for 0, 1 and 2 copies is built from these three,
  and the prior for no copy no longer comes from a subtraction. The sample's group shares
  are divided by their sum, so a row of 1.0005 is an average again.
- In `integrate_shares`, sum the second minor allele's share from the same prior table as the
  first's, from its other end.

With both, every case above gives a posterior above 0.99 on the right genotype, the shares
stay inside 0 to 1, and the existing tests of the grouped computation against a dense-grid
integral still pass at their tolerances.

This changes numbers only for samples with shares in more than one group (and, in the last
digits, the second minor allele's share at three-allele sites). Single-sample and
single-group runs, which is what the HG002 and HG06807 benchmarks are, do not go through
`fill_mixed`; the three-allele change was checked by the existing tests and the full suite.

### Finding 2 (critical): `lgamma requires x > 0, got 0`

**The path.** To integrate over an allele's frequency, the code places points along the
frequency axis, and near the two ends it places them at `end_width × s` from the end, for a
list of small `s`. At the upper end the point is `p = 1 − end_width × s` (`groups.rs:658`).
When the prior weight on that side is 1e-12 the end is extremely narrow, `end_width × s` is
below 1.1e-16, and `p` rounds to exactly 1. The group's drift distribution at that point is a
Beta with second parameter `(1 − p) × concentration = 0`, and `lgamma(0)` (`groups.rs:1281`)
stops the run.

**Input.** Twelve samples, every one wholly in one of two groups: eight with 20 reads of the
reference allele, four with 20 reads of allele 1, none with allele 2. Prior weights 5, 0.3
and 1e-12, F_ST 0.2. At `9b47eaa5` the run stops with

```
thread ... panicked at src/genetics.rs:60:5:
lgamma requires x > 0, got 0
```

It stops for every membership tried, mixed or not. In a random search of 5,000 small cohorts
with repeat-like prior weights, 1,582 stopped this way.

**Why the cohort runs mostly showed the other message.** This needs a prior weight at the
1e-12 floor on a three-allele site in a cohort with groups; finding 1 needs only a membership
row that sums above one. Whether any of the 9 stopped runs showed this message is not in the
report of 2026-12-20, which quotes only "no mass".

**The fix (built).** Carry the point's distance from 1 (`end_width × s`) alongside `p`, and
use it for the Beta's second parameter. The distance is exact where `1 − p` is zero.
After it: 0 stops in the same 5,000 cohorts.

### Finding 8 (owner's decision): one degenerate sample stops the whole run

Three `assert!`s stop the program when a sample's posterior sums to zero, a negative number
or a non-number: `exact_posterior.rs:619`, `groups.rs:1247`, `minor_alleles.rs:796`. They
did their job here: without them finding 1 would have written negative probabilities into a
VCF. But a run on 300 samples and a whole genome was lost to one sample at one site, nine
times.

**Recommendation, not built:** keep the three checks, and replace the stop with: that sample
is written as not called (`./.`) at that site, the site is counted, and the run's log ends
with the count and the first few positions. A count above zero is a defect to report, and the
other 299 samples and the rest of the genome are still called. It is the owner's decision
because it trades a loud stop for a quiet no-call, and because a no-call has to be threaded
through the code that writes records (which the other reviewer is working in).

### Finding 9 (owner's decision): membership rows that do not sum to one

`membership.rs:146` accepts a row whose sum is within 0.001 of one and keeps it as written.
After the fix of finding 1 the mixed sample's average uses the shares divided by their sum.
One other use still takes them as written: the sample's reads are counted in each group in
proportion to its share (`groups.rs:1075`), so a row of 1.0005 counts the sample's reads
1.0005 times. That is harmless in size.

**Recommendation, not built:** divide each row by its sum when the file is loaded, so every
later use sees shares that sum to one, and keep the 0.001 check as the test for a malformed
file. Three lines; it changes the last digits of every mixed sample's numbers.

---

## Part 1: the shift check at a reach of 500 bases

### What was checked and found right

- **Contig start.** The window starts at `max(read start − 500, 1)` (`left_align.rs:208`) and
  the check skips any move that would take the read's first base before the window
  (`shift_check.rs:275`). A read at position 1 is checked against moves to the right only.
- **Contig end, and contigs shorter than the margin.** The first fetch asks for 500 bases
  past the read; where the contig ends sooner the reference reports the contig's length and
  the window is fetched again up to it (`left_align.rs:215-220`). A contig shorter than
  1,000 bases plus the read gets a window that is the whole contig.
- **The cache of fetched reference.** The reader keeps reference behind the position being
  walked for 5,000 bases (`max_record_span`) and drops older reference every 64,000 bases.
  A margin of 500 stays inside what is kept, so nothing is read from disk twice.
- **Nothing grows faster than the reach.** The work for one read is (number of mismatches ×
  number of moves) for the cheap test, plus (moves that pass it × read length) for the full
  pass. Both are proportional to the reach. Measured on 54,378 real reads (HG002, 30x,
  chr20, 30,355 of them with a mismatch), release build, time per read in the check alone:

  | reach, shortest moved part | time a read | reads with a base capped |
  |---|---|---|
  | 60, 8 | 0.67 µs | 180 |
  | 250, 10 | 1.88 µs | 219 |
  | 500, 10 | 3.41 µs | 249 |
  | 2,000, 10 | 12.60 µs | 328 |

- **Copying the wider window** costs 0.28 µs a read at a margin of 500 against 0.07 µs at 60
  (every read pays it, with or without a mismatch). A two-step fetch, narrow first, was
  considered and is not worth building against 3.4 µs for the check.
- **The chance-match arithmetic.** A part of `n` bases matches some shifted copy by chance
  with probability about `2 × reach × 4^-n`. At 500 and 10 that is 1 in 1,000. Simulated in
  sequence with no repeats, a true SNP on a read's last base, of 4,000 reads: 3 capped at
  (500, 10), against 55 at (500, 8) and 2 at (60, 8). The default pair is consistent with the
  arithmetic.
- **The range of inputs.** The check works on one read at a time, so cohort size and depth
  do not enter it, except through cost, which is per read.

### Finding 3 (medium): the cheap test costs twice what it needs to

`shift_check.rs:272-301` loops over the moves (1,000 at a reach of 500) and, inside, over
the read's mismatches, looking up each mismatch's neighbours again for every move. Turning
the two loops around — one mismatch at a time, its neighbours gathered once, then a walk
along the reference window — gives the same answer for every move.

Measured on the same 54,378 reads, release build: 3.41 µs a read before, 1.80 µs after at
(500, 10); 0.67 to 0.45 µs at (60, 8); 12.60 to 6.34 µs at (2,000, 10). A digest of every
quality the check leaves is identical before and after at all four settings. **Built**, with
a test that compares it against the plain loop on random reads.

### Finding 4 (medium, predates the longer reach): low-quality bases count as moved bases

The check will not move a part of a read shorter than 10 aligned bases, because a shorter
part matches somewhere by chance too often. But it counts *aligned* bases
(`shift_check.rs:328`, `:341`), and bases of quality below 10 are ignored when the move is
scored. Ten ignored bases are ten bases that match anywhere.

**Input.** A 150-base read in sequence with no repeat, a true SNP of quality 35 on its last
base, the other 11 bases of that end at quality 5. Of 4,000 such reads, the SNP's quality is
capped (to about 20) in **4,000**, at a reach of 60 as well as 500. With the SNP nine bases
from the end: 2,732 of 4,000 at a reach of 60, 4,000 at 500. With every base at quality 35:
3 of 4,000.

**How much it matters on real reads.** Counting only bases of quality 10 or more towards the
ten: on the 54,378 HG002 reads the number of reads with a capped base goes from 249 to 247.
Two reads in 54,378.

**Built, measured, and not proposed.** Counting only bases of quality 10 or more changes
calls, so it was built as its own commit and measured on rick against the same build without
it: five chromosomes (16, 19, 20, 21, 22), both samples, one parameters file for both builds.
Records, genotype mode:

| depth | sample | false SNPs added | false SNPs removed | missed SNPs | indels |
|---|---|---|---|---|---|
| 30x | HG002 | 6 | 0 | no change | no change |
| 10x | HG002 | 9 | 2 | no change | no change |
| 3x | HG002 | 9 | 0 | no change | no change |
| 30x, 10x, 3x | HG06807 | 0 | 0 | no change | no change |

(HG002's false SNPs before the change: 1,109 at 30x, 5,407 at 10x, 21,232 at 3x.) No true
SNP was gained at any depth. On HG06807 not one scored call differs.

So on real reads the defect *helps*, by a handful of calls, and the reason is visible in the
reads. At chr22:44594658 in HG002 at 30x the reference is T, the truth has no variant, and 3
of 14 reads show G. In each of the three the G has a passable quality (18, 20, 31) and sits
where the read's qualities have collapsed: most of the 14 bases either side of it are at
quality 5 to 10. Of the 24 false SNPs added over the three depths, 12 are T>G and 5 more A>C or C>G.
This is a known sequencing artefact, a base read as G inside a read end that has lost its
signal, and nothing else in the caller charges it. The shift check charges it by accident:
the unscored bases make the G a part that some shift explains.

**Recommendation:** leave the rule as it is, and say so beside the constant (done, comment
only). The simulated input stands, and a true SNP in such a read end is capped the same way,
but none was found among the calls of two samples at three depths. The right place for the
artefact is a term of its own: a base whose neighbours' qualities have collapsed is worth
less than its stated quality. That belongs with the base-quality recalibration, which
already has a class for a base that extends a run. The commit is kept on the branch
`review-shift-scored-bases` (`488508d6`), not on `review-shift`.

### Finding 5 (medium): a mistyped switch is not reported

`shift_check.rs:99-137`. The three switches `PVC_SHIFT_PRIOR_PHRED`, `PVC_SHIFT_REACH` and
`PVC_SHIFT_MIN_SPAN` are read once a process. A value that does not parse is handled
silently:

- `PVC_SHIFT_PRIOR_PHRED=6O` (letter O) turns the check **off**: the parse fails, the result
  is "no prior", and "no prior" is what `off` means (`:103`).
- `PVC_SHIFT_REACH=5000` or `=abc` runs at 500; `PVC_SHIFT_MIN_SPAN=0` runs at 10.

The other research switches in the crate (`PVC_CLIP_MISMATCH`, `PVC_INDEL_READ_END`,
`PVC_MIN_MAPQ`) stop with a message on such a value, after the review of 2026-12-20: a
measurement run with a mistyped switch must not pass as the run it was meant to be.
**Built**: the same rule for these three.

### Finding 6 (medium): no test runs the default reach and shortest moved part

The test helpers `run` (`:387`) and `capped_among` (`:558`) call
`cap_shift_explained_bases`, whose reach is whatever the process's `PVC_SHIFT_REACH` says
(500 by default), and hand it a reference window of 60 bases either side and a shortest
moved part of 8. So the tests run a reach of 60 only because the window is too narrow for
more, and they change behaviour if the switch is set in the environment. The test of the
chance-match rate (`:601`) checks `2·60·4^-8`. Nothing checks the pair the caller ships with.
**Built**: the helpers name their reach, and two tests run at the defaults.

### Finding 7 (owner's decision): a psp file does not say what reach it was written with

The shift check runs in `generate-psps` and its result is baked into the psp file as base
qualities. `call-from-psps` never runs it. So a psp file written at a reach of 60 and called
with today's build gives the calls of a reach of 60, and nothing says so: the psp header's
`parameters` map is written empty (`cli/generate_psps.rs:908`), and the psp format version
was not raised by `9b47eaa5`. Every psp file written before today is such a file. The same
holds for every `PVC_*` research switch that acts in `generate-psps`.

Two smaller things in the same place: `tests/cross_platform_digests.rs` was not re-recorded
by `9b47eaa5` and its comments still name the shortest moved part of 8; and a cohort called
from psp files written on different days mixes reaches silently.

**Recommendation, not built:** write the reach, the shortest moved part and the prior into
the psp header's `parameters` map (three entries; older readers ignore them), and have
`call-from-psps` print a warning when the psp files of one run disagree, or disagree with
the running build's defaults. Do not raise the format version: old files stay readable and
are only less good. It is the owner's decision because it is a change to what a psp file
records.

### Finding 10 (low): comments that describe an earlier state

- `shift_check.rs:20`: the module text says a read's part is "moved by up to 60 bases".
- `:44-47` and `:139-157`: `MAX_SHIFT` and `MIN_SHIFTED_SPAN` are documented as "the reach"
  and "the fewest aligned bases" with a note that they are no longer the default; they are
  now used only by tests and by the text that explains how 8 was chosen at 60.
- `:94-97`: the prior's switch "goes when the check is adopted or dropped". It is adopted.
- `left_align.rs:244-247`: "A read with no indel costs one CIGAR scan. No reference is
  fetched". Since the shift check, every read fetches its window.

**Built**: the comments corrected.

### Finding 11 (low): reads within 500 bases of a contig's end

Two things, both small.

- *Cost.* Such a read asks for a window past the contig's end, gets an error value, and
  asks again (`left_align.rs:210-220`). On a genome with a few hundred contigs that is a few
  thousand reads. On an assembly of many thousand short contigs (shorter than 1,000 bases
  plus a read) it is every read. Not measured; the second fetch is a copy from memory.
- *Moves towards the end are not tried.* A move is tried only if the *whole* read, moved,
  stays inside the window (`shift_check.rs:275`), although only a part of the read is moved.
  Away from contig ends the window is wide enough for this never to matter. Within 500 bases
  of an end, a move of the read's inner part towards the end is skipped when the read's
  outer end would leave the contig.

**Recommendation:** leave both. Not built.

### Finding 12 (low): the release-only test does not compile

`cargo test --release --lib` fails at `9b47eaa5` with `E0063: missing field misplacement`,
in a test of `open_record.rs` that is compiled only without debug assertions. The field was
added to the struct and the test was not updated, because the default test run never builds
it. **Built**: the two initialisers given the field.

### Note 13: reads of 10,000 bases

Simulated in sequence with no repeats, release build, time in the check for one read:

| read | reach 60 | reach 500 |
|---|---|---|
| 150 bases, 5 errors in 1,000, quality 35 | 0.7 µs | 4.3 µs |
| 250 bases, same | 1.2 µs | 7.2 µs |
| 10,000 bases, 1 error in 1,000, quality 30 | 23 µs | 67 µs |
| 10,000 bases, 1 in 100, quality 20 | 74 µs | 491 µs |
| 10,000 bases, 5 in 100, quality 12 | 308 µs | 2,414 µs |

(Before finding 3's change, which about halves the right-hand column.) Per base, a 250-base
read costs the same as a 150-base read. A 10,000-base read at one error in 100 costs about
ten times as much per base as a short read, because the cost follows the number of
mismatches times the reach, and such a read has 100 mismatches. For 30x of a human genome
in such reads (9 million reads) that is about 75 minutes of one core at a reach of 500,
before finding 3. No read was wrongly capped in these simulations (at most 2 of 20,000 short
reads, 0 of 200 long ones).

Whether the check should run at all on long reads is a question for when long reads are a
supported input: its premise, an aligner that prefers mismatches to a gap near a read's end,
was measured on short reads only.

### Already known to the owner, not a finding

The prior that a read's end is misplaced (1 in a million a read) was chosen when the check
tried 120 moves; it now tries 1,000 and the prior was not changed. `day_2026-12-23_repsnp.md`
measured priors of 66 and 69 at a reach of 250 and 500 and discusses it.

---

## What was built

Branch `review-shift`, from `principled` at `9b47eaa5`. One commit a finding.

| Finding | Commit | Test that fails before and passes after |
|---|---|---|
| 12, release-only test | `235a5dfb` | `cargo test --release --lib` did not compile; it does |
| 2, `lgamma(0)` | `63cb9865` | `an_allele_seeded_at_the_floor_does_not_stop_a_cohort_in_groups` |
| 1, mixed sample | `2493955a` | `a_mixed_sample_whose_membership_row_sums_above_one_is_called`, `a_mixed_sample_alone_in_carrying_an_allele_is_called_in_a_cohort_of_thousands` |
| 3, cost of the cheap test | `f9dbca03` | `the_cheap_test_mismatch_by_mismatch_gives_what_shift_by_shift_gave` (an equivalence test: it passes on both sides by construction) |
| 6, tests at the defaults | `2cb93492` | two new tests at (500, 10); they pass before too, the finding is a gap in the tests |
| 5, mistyped switches | `6fa85ca8` | `a_mistyped_switch_is_an_error_not_the_default` (the functions it tests did not exist before) |
| 10, comments | `ef57ec3b` | none, comments only |
| 1, guard for the one-group path | `27f24172` | passes on both sides; pins a path the fix of finding 1 also touched |
| 4, scored bases | `488508d6` on branch `review-shift-scored-bases` | `bases_too_poor_to_be_scored_do_not_count_towards_the_shortest_moved_part`; **measured worse, not proposed** |

Not built, with a recommendation each: findings 7, 8, 9 (owner's decisions), 11 and 13.

**The whole test suite** (`cargo test --lib --tests`, in the container) at the head of
`review-shift`: 5,927 passed, 0 failed, 16 ignored (5,928 with the commit of finding 4). `cargo clippy --lib --tests` reports
nothing in the crate.

**No output changes outside cohorts with groups.** The commits on `review-shift` change calls
only where a sample has shares in several genetic groups, or at three-allele sites in the
last digits of a share. For reads and psp files, checked on rick: chromosome 21 of HG002 and
of HG06807 at 10x was written to a psp file with the build of `9b47eaa5`, twice, and with the
build of `review-shift`, and called with one parameters file.

| sample | records called | calls from the three psp files |
|---|---|---|
| HG002 | 61,936 | identical, every field of every record |
| HG06807 | 80,009 | identical, every field of every record |

The three psp files of a sample have the same size to the byte (303,967,959 and 261,992,679)
but not the same bytes, and that is so between the two files written by the *same* build as
well: a psp file carries something that differs from run to run, so the files themselves
cannot be compared, and the calls made from them were. (The build compared was the branch's
code before two edits that silence lint warnings, one of them inside a test.)

**Time in the shift check**, laptop, release build, 54,378 reads of HG002 (30x, chr20), one
thread, best of three:

| reach, shortest moved part | `9b47eaa5` | `review-shift` |
|---|---|---|
| 60, 8 | 0.67 µs a read | 0.45 µs |
| 250, 10 | 1.88 µs | 1.04 µs |
| 500, 10 (the default) | 3.41 µs | 1.80 µs |
| 2,000, 10 | 12.60 µs | 6.34 µs |

The digest of every quality the check leaves on those reads is the same on both sides at each
setting. The time of a whole `generate-psps` was not measured: the laptop has no human
reference catalog, and rick was running the accuracy suite, so nothing was timed there. The
15% that the longer reach added to read collection (`day_2026-12-23_repsnp.md`) should fall
to about half of that; that is an expectation, not a measurement.
