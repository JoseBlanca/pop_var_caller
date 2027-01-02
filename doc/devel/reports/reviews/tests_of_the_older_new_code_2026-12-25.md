# Would the tests of the older new code catch a defect in it? 2026-12-25

*Branch `principled` at 577af825. Worktree `../pop_var_caller-review-tests2`, branch
`review-tests2`, eight commits of tests, 3e04ded3 to 2ea93a99, and the commit that adds this
report; no line of program code is changed. It follows the method and the form of
`tests_of_the_new_code_2026-12-25.md`, for the modules that review did not touch. Every count
below was measured in this review by running the tests, unless the sentence says it was read or
computed and not run. All runs were on the laptop, in the dev container, without `--release`.*

## Summary

**I made 877 small deliberate wrong changes, one at a time, to six areas of the program: the
exact genotype posterior, the inbreeding-segment model, the base-quality recalibration, the
misplaced-read tables, the genetic groups and the quality correction. 587 made some test
fail before this review: 509 a test of their own module, 78 only a test elsewhere
in the library. 290 made none fail. After this review 672 make a test fail.
Of the remaining 205, 24 cannot change a result and 181 are gaps that are listed
here and not closed.**

Four things were found on the way that are not about tests. None is corrected: each either
changes results or is a question of what the result should be.

- **A defect in the stopping rule of the misplacement fit**
  (`src/parameter_estimation/misplacement_table.rs:308`, `fit_read_group`). The fit stops at the
  first round whose log-likelihood rises by less than 1 part in 10 million, **and a round where
  it falls counts as such a round**. It can fall, because one of the fit's updates is, on
  purpose, not the one that raises the likelihood (the rate of a class is learned from sites
  homozygous for the alternative allele alone). On a fixture of ten sites the fit stops after 3
  of its 300 rounds with one fitted value at 0.898 where its own equations settle at 0.394 (§4.1,
  measured). What it does to a real table was not measured.
- **At a site with three or more alleles the posterior differs from the integral over every
  allele's frequency by up to 0.37** on cohorts of two to six shallow samples (§1.3, measured on
  75 small cohorts). The spec says the method is an approximation and measures it by counting
  calls that differ; it gives no figure for the probabilities, which become GQ and QUAL.
- **With genetic groups, the posterior is further from the dense-grid reference than the 1 in
  10,000 the tests assert, once the groups have unequal F_ST and the samples uneven shares**: in
  8 of 160 drawn cohorts, by up to 1 in 1,000, and a grid 2.5 times finer gives the same
  differences (§1.2, measured).
- **Without groups, at 200 samples the two-allele posterior is off by up to 4 in 10,000** from
  the exact integral under a seed of `[0.9, 0.05]` (16 of 4,200 drawn cohorts above 1 in 10,000;
  §1.1, measured). The tests assert 1 in 10,000 at 20 samples.

And two things about the tests themselves:

- **The mathematics of the inbreeding-segment model was held only by checksums.** Of the 65
  wrong changes to `src/calling/local_inbreeding/model.rs` that its own 35 tests let through,
  51 were noticed only by the five tests that compare the checksum of a whole run's
  output (`src/cli/cross_platform_digests.rs`). A checksum says a result moved; it does not say
  which result is right, and it is the thing a person re-records after a change they believe
  in. 44 of the 65 now also fail a test whose expected value is worked a second way
  (every path of states through seven sites listed and weighed; closed forms).
- **The misplacement fit's own equations were held by nothing outside the fit's two
  recover-what-was-planted tests**, which accept 1.5 Phred: 52 wrong changes to
  `misplacement_table.rs` passed its tests and every other test run. 20 now fail a test.

**41 tests were added**, in 11 files, 1,659 lines; tests only. **Final test run on the clean
tree:** 6,070 library tests passed, none failed, 15 ignored; every other test binary passed
(last section).

How a wrong change was tried: as in the earlier review, a line was replaced by a plausible wrong
one, behind a switch read from an environment variable in a temporary helper that was never
committed, the module's tests were run once for each change, and the line was put back. Every
change that passed its module's tests was then run against the library's tests (all but two
slow modules, see "What was not covered"). `git status` is clean and `grep -rn "crate::w(" src`
finds nothing. The list of the changes, each with its file, line, the text replaced and what it
does, is `tmp/muts/*.py` in the worktree (untracked).

**More changes were tried than the few dozen a module that were asked for** (877, not about
200), so the list of what is left is long. It is given in full, by file and line; what each
would do to a run is said per group of changes, not per change.

## Counts by file

*Caught by its module's tests*: a test under the module path given to `cargo test` failed.
*Caught only elsewhere*: the module's tests passed and a test elsewhere in the library failed;
*of those only by checksums*: every failing test seen was one of the five in
`cross_platform_digests.rs`. *Caught now*: no test failed before and one added by this review
does. *Cannot change a result*: argued in the section of the file.

| file | tried | caught by its module's tests | caught only elsewhere | of those only by checksums | caught now | cannot change | still a gap |
|---|---|---|---|---|---|---|---|
| src/calling/inference/exact_posterior.rs | 64 | 41 | 1 | 1 | 10 | 12 | 0 |
| src/calling/inference/exact_posterior/groups.rs | 98 | 58 | 0 | 0 | 15 | 2 | 23 |
| src/calling/inference/exact_posterior/minor_alleles.rs | 67 | 43 | 0 | 0 | 5 | 1 | 18 |
| src/calling/inference/summarise_condition.rs | 21 | 16 | 1 | 0 | 0 | 0 | 4 |
| **1 exact posterior** | 250 | 158 | 2 | 1 | 30 | 15 | 45 |
| src/calling/local_inbreeding/model.rs | 95 | 30 | 51 | 51 | 8 | 0 | 6 |
| src/calling/local_inbreeding/emission_file.rs | 22 | 11 | 4 | 4 | 0 | 0 | 7 |
| **2 inbreeding segments** | 117 | 41 | 55 | 55 | 8 | 0 | 13 |
| src/base_quality_recalibration/table.rs | 50 | 37 | 0 | 0 | 4 | 1 | 8 |
| src/base_quality_recalibration/first_pass.rs | 19 | 10 | 2 | 0 | 0 | 0 | 7 |
| src/base_quality_recalibration/position.rs | 20 | 17 | 0 | 0 | 0 | 0 | 3 |
| src/base_quality_recalibration/read_differences.rs | 16 | 9 | 0 | 0 | 0 | 0 | 7 |
| src/read/quality_errors.rs | 15 | 14 | 0 | 0 | 0 | 0 | 1 |
| src/read/read_class.rs | 45 | 27 | 4 | 1 | 0 | 0 | 14 |
| **3 base-quality recalibration** | 165 | 114 | 6 | 1 | 4 | 1 | 40 |
| src/parameter_estimation/misplacement_table.rs | 100 | 44 | 4 | 0 | 20 | 1 | 31 |
| src/read/misplacement.rs | 69 | 37 | 8 | 5 | 2 | 3 | 19 |
| src/calling/read_stray.rs | 17 | 9 | 2 | 0 | 0 | 0 | 6 |
| **4 misplaced reads** | 186 | 90 | 14 | 5 | 22 | 4 | 56 |
| src/genetic_groups/mod.rs | 20 | 9 | 0 | 0 | 3 | 0 | 8 |
| src/genetic_groups/inbreeding.rs | 19 | 14 | 0 | 0 | 2 | 2 | 1 |
| src/genetic_groups/separation.rs | 22 | 10 | 0 | 0 | 8 | 0 | 4 |
| src/genetic_groups/axes.rs | 13 | 9 | 0 | 0 | 0 | 0 | 4 |
| src/calling/genotype_prior/group_cohort.rs | 12 | 12 | 0 | 0 | 0 | 0 | 0 |
| **5 genetic groups** | 86 | 54 | 0 | 0 | 13 | 2 | 17 |
| src/calling/quality/artifact_correction.rs | 73 | 52 | 1 | 1 | 8 | 2 | 10 |
| **6 quality correction** | 73 | 52 | 1 | 1 | 8 | 2 | 10 |
| **all** | 877 | 509 | 78 | 63 | 85 | 24 | 181 |

Line numbers below are those of the tree at 577af825 (the tests were added after the code in
each file, so the program lines did not move).

## 1. The exact genotype posterior

### 1.1 Two alleles, no groups (`exact_posterior.rs`)

23 of 64 wrong changes passed the module's tests. The tests compared the posterior with the
exact integral at an absolute tolerance of 1 in 10,000 to 1 in 100,000, on cohorts of at most 20
samples without inbreeding and 6 with it, and never read the random-mating prior the module
also returns. Four tests were added (`exact_posterior/tests.rs`, module `review_2026_12_25`):

- **Inbred cohorts of 40 and 200 samples, one deep sample alone, and a tight seed, in the
  posterior and in the prior**, against the Gauss–Jacobi integral the file already had, at 1 in
  100,000. Seven cohorts, chosen from 4,200 drawn ones as those where the module as written is
  within 1 in a million and a wrong change is not. It catches the peak's width taken without its
  square root (off by 4 in 1,000), the two derivatives of an inbred sample's read probability
  that find the peak (7 in 100), the step taken where the curvature is positive (4 in 100) and
  the weights of a cell's three points (8 in 10,000 and 3 in 1,000).
- **A row of log-likelihoods of −2,000** gives what the same row shifted to zero gives. Without
  the scaling by the row's largest entry every likelihood underflows to zero and the run stops
  on "no mass". A real run reaches −745 at about 1,000 reads of a heterozygote.
- **A seed that changes in one half only** rebuilds the end rules.
- **Rows handed in by copies with their own by-descent likelihood** (the entry point the
  three-allele method uses), against the integral written out from the definition.

**Cannot change a result (12).** Line 367, the cap of the end pieces' width at 0.25: the width
is 0.01 divided by the number of chromosomes, never above 0.01, so `END_WIDTH_MAX` is never
reached; the constant could go. Lines 588 and 463 undo each other's absence: a piece of a cell
of negative length gets a weight that is not a number, and such points are skipped. Lines 329
and 544, the floor of 1e-300 under a read probability: at ploidy 2 no point is nearer an end
than about 1e-9 times the end width, and a read probability there is far above 1e-300. Line 228
changes a row's scale by a factor that cancels. Lines 366, 397, 412, 422, 452 and 453 move or
add points of the integral without changing what is integrated: over the 4,200 drawn cohorts the
largest error was unchanged in five of them and smaller in the sixth (measured).

**Seen while measuring, not a test gap.** Over the 4,200 cohorts (7 seeds, 1 to 200 samples, 0
to 150 reads, allele frequency 0 to 0.97, inbreeding 0 to 0.99) the module is within 1 in 10,000
of the exact integral in 4,184. The 16 others are all at 200 samples: 6 at about 3 reads a
sample with no real variant under seeds `[0.9, 0.05]` and `[0.5, 0.5]` (largest 4.3 in 10,000),
and 10 with no reads at all under a flat seed (1.0 in 10,000). Under the default seed
`[1, 0.001]` none is above 1 in 10,000. The spec's bound was measured at smaller cohorts; I
recommend measuring it at 200 and 1,000 samples before quoting it for them.

### 1.2 With genetic groups (`exact_posterior/groups.rs`)

40 of 98 wrong changes passed. The existing tests give every group the same F_ST, split every
mixed sample evenly between groups 0 and 1, list the genotypes in copy order, and never read the
expected copies of a sample that has reads. Five tests were added (`groups/tests.rs`): groups of
unequal F_ST; samples split unevenly between two and three groups, with the expected copies
checked against the posterior; mixed samples that alone carry a rare allele, at both ends of the
frequency; another order of the genotype table and a seed changed in one half; and rows handed
in by copies with a by-descent likelihood, checked by an identity (an inbred row equals an
outbred row with other likelihoods, for every other sample). They catch, among others, every
group given the first group's F_ST (off by 6 in 100), a share ignored in a group's end evidence
(0.38), a homozygote counted as one copy, and the table's order ignored.

**The module is less accurate than its tests say, on cohorts they do not draw.** With F_ST of
0.1 and 0.3 in two groups, or 0.3, 0.05 and 0.15 in three, and mixed samples at shares such as
0.8/0.2 and 0.2/0.5/0.3, I drew 160 cohorts of 15 samples (ten streams of 16). In 8 the largest
difference from the dense-grid reference was above 1 in 10,000: 1.6, 5.1, 3.9, 1.6, 10.5, 5.7,
9.2 and 2.1 in 10,000. The rows concerned are mostly samples wholly in one group. With the
reference's grid raised from 800 by 3,000 cells to 2,000 by 7,000 the three differences
re-measured were the same to two figures, so the reference is not the side that is off. The
test added uses one stream of the ten where every cohort is within 2 in 100,000, and says so.
**Candidate results:** the dense grid's and the module's. **Recommendation:** find which piece
of the grouped integral loses the accuracy (the first suspect is a group's peak being narrower
than its cells when its F_ST is far from the others') before the grouped posterior is measured
on real data again; the fixture is `shares_of` and `Draws(85)` in the new test module.

**Cannot change a result (2).** Line 341: a sample wholly in one group computed as a mixed one
gets the same posterior, because the mixed computation keeps the first two moments and the
genotype prior needs no more. Line 248: a row's scale.

### 1.3 Three alleles or more (`exact_posterior/minor_alleles.rs`)

24 of 67 passed. The tests compare with fixtures written by the Python prototype of the same
method, at 1 in 10,000, and with a closed form for one sample alone. Two tests were added
(`minor_alleles/tests.rs`) that compare with **the integral over every allele's frequency**,
worked in the test by expanding the integrand into monomials and integrating each against the
Dirichlet in closed form (exact for the six samples or fewer it is used on). On the five
cohorts they use the method is within 8 in 100,000 to 7 in 10,000 of it. They catch the
by-descent likelihood replaced by the lumped "two minor copies", two terms of a share's
by-descent part, the inbreeding applied twice in the share integral, and one preliminary pass
instead of five (which names the wrong major allele in one cohort: off by 0.99). Cannot change a
result (1): line 825, a binomial coefficient computed without its symmetry short cut.

**The method against that integral, where it is not close.** Over 45 three-allele and 30
four-allele small cohorts (two to six samples, one to eight reads) the largest difference is
0.37 at three alleles and 0.34 at four. The clearest case, under the seed fitted on tomato
(`α_ref` 4.75, 0.0054 for each alternative), no inbreeding:

| sample | reads (ref, alt 1, alt 2) | pvc: 0/0, 0/1, 0/2 | integral: 0/0, 0/1, 0/2 |
|---|---|---|---|
| A | 2, 2, 0 | 0.386, 0.612, 0.003 | 0.101, 0.893, 0.007 |
| B | 2, 0, 2 | 0.386, 0.003, 0.612 | 0.101, 0.007, 0.893 |

Alone, either sample is a heterozygote at 0.91 (the one-sample closed form, which pvc matches).
A second sample carrying *another* alternative allele lowers pvc's heterozygote to 0.61, and the
integral's only to 0.89. With five reference-only samples of four reads added the two figures
are 0.51 and 0.78. At 20 reads a sample they agree. The call is the same in all of these; the
GQ is not (about 4 against about 10 in the table). **Candidate results:** the method's, which is
what the spec describes and the prototype reproduces, and the integral's. **The spec does not
say which is right for the probabilities**: `calling_multiallelic_posterior.md` §7 counts calls
that differ from the exact integral (at most 6 in a few thousand) and has no figure for the
posterior. **Recommendation:** add that figure to §7 from the fixture above (the helper
`exact_by_expansion` is now in the test file), and decide from it whether GQ at multi-allelic
sites of small shallow cohorts needs the method changed. Nothing was changed.

### 1.4 Where the driver hands sites to it (`summarise_condition.rs`)

5 of 21 passed the module's tests; one of those fails a test elsewhere. The four left are in
the list below; three are about which sites go to which computation (a site of one candidate, a
site of four alleles at a ploidy above two), one writes first-pass rows to the wrong samples
when a sample is uncallable.

## 2. The inbreeding-segment model

`src/calling/local_inbreeding/model.rs`: 65 of 95 passed the 35 tests of the module, which are
all of one kind: simulate a sample, fit, and check that most sites come out on the right side.
Eleven tests were added in the same file:

- **the transitions and the long-run shares by hand** for segments of 40 and 90 kb and clusters
  of 3 kb every 60 kb, and every row summing to one;
- **the emissions by hand** for reads that say nothing, reads only a homozygote explains and
  reads only a heterozygote explains, under the cohort's frequencies and under the sample's own;
- **the forward–backward pass, the expected counts of the fit, and what `fit_sample` reports**
  (the probability handed to calling with the site's own reads left out, the realised shares,
  switches a megabase, sites a megabase, decided share) **against a list of all 2,187 paths of
  states through seven sites**, each weighed by its probability;
- **closed forms** for the segment length and the false-heterozygote rate that best explain
  given counts; **the single-share fit and the not-inbred fit at their likelihood's maximum**,
  the likelihood written out in the test; **the evidence of inbreeding by hand**.

**What the checksums still hold alone.** Of the 65, 51 failed a checksum test and no other
before; 44 of the 65 now fail one of the tests above, 8 of them changes that nothing noticed
before. Four of the changes only a checksum notices return a bound of a search at once where
the search would end within one part in 10¹⁴ of it (lines 541, 544, 562, 565): they move a
result in its last figures, and no test with a reasoned value can see them. Six changes are
still noticed by nothing (list below): the thinning of sites above 300,000, which no test
reaches; which start is reported as second best; and four in the single-share fit under the
sample's own genotype frequencies.

**Read, not measured.** The three fits count a sample's own genotypes in two ways. The
not-inbred fit (line 1218) weighs a site by the chance its reads are not a false heterozygote;
the segment fit (line 484) and the single-share fit (line 1117) do not. With the false
heterozygote rate at most 0.01 the difference is small unless real heterozygotes are rarer than
that, which is the inbred line the own-frequency fit exists for. The own-frequency fit is used
to judge a sample not inbred only (`judge_sample`), so no segment depends on it.

`emission_file.rs`: 11 of 22 passed its tests, 4 of those fail a checksum test, 7 are left: the
size checks on reading (lines 279, 320, 359), the byte count reported (135, 211) and the
flushing of chunks (156, 163). A truncated or foreign file would be read as far as it goes;
nothing was added here.

## 3. The base-quality recalibration

The least was done here: two tests (`base_quality_recalibration/table.rs`), for a run class's
corrected table by hand, with its cap, and for quality 0 not being counted. Cannot change a
result (1): `table.rs` line 285, quality 0 corrected too, because its cap is its stated error of 1. What is left is in
the list: in `table.rs` the class with exactly 100 mismatches (two changes), the pooled
correction taken against the read group's table instead of the pooled one (line 217), the pooled
counts left empty (249), and the fit's weights and degrees of freedom (365, 438); in
`first_pass.rs` the block's borders and the read's strand and ends; in `read_differences.rs` the
clips and short reads; in `read_class.rs` the fragment tallies and the rounding of shares.
**Each of these would move a read group's table or a read's class a little and no test would
say so**; none was shown to change a call. `read_class.rs` line 180, the fragment bound taken as
the default of 1,500 instead of the read group's own, is the one I would test first: it decides
which reads count as placed away from their mate.

## 4. Reads placed here from elsewhere

### 4.1 The fit stops where its likelihood falls

`fit_read_group` (`misplacement_table.rs:219`) ends a round with

    if !any_reads || ln_likelihood - last < CONVERGED_RELATIVE_GAIN * ln_likelihood.abs() { break; }

A fall is a gain below the threshold, so it ends the fit. The fit is not a plain
expectation–maximisation: a class's rate `m` is learned from the sites homozygous for the
alternative allele only (spec §3.3, amended 2026-12-14), so a round can lower the likelihood of
the other sites by more than it raises that of these.

**Fixture** (one class, reads of error 0.003): five sites settled on the alternative homozygote
with 20 reference reads in 200 each, and five settled on the reference homozygote with 8
alternative reads in 200 each. The log-likelihood by round, worked in a test from the model's
formulas: −888.6 at the start, −517.4, then −518.6, and the fit stops, `rounds` = 3 of 300. It
returns the rate 0.0991, which is right, and `v_RR`, the share of misplaced reads that show the
alternative at a reference-homozygous site, at **0.898**. The value at which the fit's own
update leaves it unchanged is **0.394** (40 alternative reads against 960: `A/R = 40/960` with
`A = (1 − m)e/3 + m·v`, `R = (1 − m)(1 − e) + m(1 − v)`), and the log-likelihood there is −496.6,
19 above where the fit stopped. With 50 homozygous-alternative sites instead of 5 the likelihood
does not fall and the fit reaches 0.394; that is the fixture the new test uses.

**Candidate results:** 0.898 as returned, or 0.394. **What it changes in a run:** `v_RR` and
`v_RA` are not written to the table, but they set each site's genotype probabilities in the next
round, and the class rates and the heterozygote's alternative share are learned from those; a
fit stopped early leaves all of them where they were. On four simulated read groups of the
file's own tests (2,000 to 20,000 sites at 15 to 60 reads) the fit ran 9 or 10 rounds and the
worst class was 0.6 to 1.4 Phred from its planted rate; whether those stops were falls was not
measured. **Recommendation:** stop on the size of the gain (`(ln_likelihood - last).abs()`), or
on the parameters no longer moving, and measure the tables before and after on one deep sample.
It was not changed here: it moves fitted tables, and the checksums with them. Also seen: the
`ln_likelihood` the fit reports is the one computed before its last update, not that of the
parameters it returns (−518.7 reported, −515.6 at what is returned).

### 4.2 The tests added

`misplacement_table.rs` (five): the rate at sites settled on the alternative homozygote in closed
form, **with site weights** (sites that stand for 64 count 64 times in the rate and once in the
reads seen); a rate stopping at its bounds; `v_RR` in closed form; the genotype weights as the
shares of the sites that share them; the set-aside rule by hand, with the Poisson chance, the
base error added to the rate, the two guards, and a thin class judged by the aligner's stated
chance. `read/misplacement.rs` (two): the one-column test's homozygote having half the
heterozygote's prior, and the confirmation chance read at the nearest whole depth.

**Cannot change a result (4).** `read/misplacement.rs` lines 1171, 1173 and 1174, three details
of the one-column test: for every whole number of reads up to 300 and every count shown, the
decision is the same with and without the change (computed outside the code, from the formula).
`misplacement_table.rs` line 275, the alternative reads left out of a class's misplaced count:
at a site homozygous for the alternative a misplaced read shows the reference, so their share
of the count is zero.

What is left in `misplacement_table.rs` is the heterozygote's part of the fit (lines 280 to 301,
372, 373: with one class the heterozygote's share and its stray share are not separately
determined, so no closed form was found), the pooling of thin classes over mates and read
groups (663 to 711), which settled sites teach (404 to 438), the sampling of sites (856, 863)
and the tally (983). In
`read/misplacement.rs` it is the clip confirmation and the walk over a read's bases; in
`calling/read_stray.rs` the checks of a table read from a parameters file.

## 5. The genetic groups

Six tests were added: in `separation.rs`, **F_ST and the break-even worked from their
definitions** for three groups of known genotypes over 70 markers, a sample split between two
groups (it carries the square of its share), a group with no reads (variance 1/4), and a
break-even of zero; in `inbreeding.rs`, the spread as a standard deviation and a sample's
frequency without its own copies by hand; in `mod.rs`, a sample's expected copies at a marker
and the two counts of markers. `group_cohort.rs`: all 12 changes were caught before.

**Cannot change a result (2).** `inbreeding.rs` line 247, the prior not divided by the number of
samples: every later use divides by the same total. Line 274, the cap at 0.99: the grid the
coefficient is averaged over ends at 0.99 (`GRID_POINTS` is 100 and the last point is 99/100),
so the cap is never reached.

Left: in `mod.rs` the thresholds taken at exactly their value (three), the order of the groups,
the axes scaled by their eigenvalue (line 413) and which pair is tested for merging (430); in
`axes.rs` the choice between the two eigensolvers and the count of pairs.

## 6. The quality correction

`artifact_correction.rs`: 21 of 73 passed. The file says of itself that a battery of this kind
was run on it before, and it shows: most of what passed is a short cut whose removal changes
nothing. Four tests were added: a count that is not whole weighed between its neighbours, the
two-sided binomial tail and the upper beta-binomial tail by hand, and **the corrected quality
from the spec's formula** on the factors (`w = n + (1 − n)·A`, with the rates of the kinds that
apply only). Cannot change a result (2): line 230, which the file's own comment explains, and
line 872, the two ways of summing the same tail.

## What is left, by file and line

The description is that of the wrong change; the code as it stands is the opposite.

**`src/calling/inference/exact_posterior/groups.rs`** (23)

| line | the wrong change that no test notices |
|---|---|
| 424 | group end width not floored at one sample |
| 453 | group scan weight loses the cell width |
| 499 | leave-one-out total removes a whole sample, not its share |
| 509 | a group with no member keeps no scan cell |
| 525 | left neighbour of a reached cell not kept (group) |
| 612 | group Newton gradient not weighted by share |
| 616 | group Newton gradient loses the measure's term |
| 645 | ancestral end width for haploid count |
| 653 | ancestral left end exponent |
| 683 | ancestral scan weight loses the cell width |
| 685 | ancestral Newton start ignores the seed |
| 712 | cells kept only by the all-groups curve |
| 765 | ancestral cell middle point loses half-width |
| 797 | curve with a group left out leaves none out |
| 978 | every member of a group written as wholly in it |
| 984 | own reads removed whole, not by share (wholly-in rows) |
| 988 | same at the ends |
| 1106 | lower end p*q moment becomes p |
| 1107 | lower end q*q moment |
| 1162 | rescue of an underflowed sum dropped |
| 1166 | rescue: near-end coefficient |
| 1410 | end polynomial of the near homozygote |
| 1411 | end polynomial of the het loses x^2 |

**`src/calling/inference/exact_posterior/minor_alleles.rs`** (18)

| line | the wrong change that no test notices |
|---|---|
| 192 | two alleles: the share of one given to the major allele |
| 258 | likelihood rows not scaled |
| 269 | home group is the smallest share |
| 308 | starting frequencies not normalised |
| 318 | preliminary genotype prior ignores frequencies |
| 326 | samples with no reads counted in the preliminary copies |
| 337 | preliminary posterior: outbred part not scaled by 1-F |
| 341 | preliminary by-descent term loses the frequency |
| 361 | preliminary frequency numerator loses the seed |
| 388 | group copies not weighted by share |
| 395 | starting shares from the cohort even for a sample wholly in a group |
| 476 | grouped: by-descent likelihood replaced by collapsed hom-minor |
| 530 | share polynomial degree not raised to 2 for haploids |
| 577 | share integral applies F twice (groups) |
| 620 | other allele's second moment numerator |
| 655 | equal split of the rest counts one allele too many |
| 712 | share by-descent taken at share 0 |
| 755 | two different minors: not symmetrised |

**`src/calling/inference/summarise_condition.rs`** (4)

| line | the wrong change that no test notices |
|---|---|
| 1046 | seed swapped (groups) |
| 2741 | multi-allele sites follow the two-allele switch |
| 2751 | four alleles at ploidy above two sent to the exact posterior |
| 2907 | first pass: rows written to the wrong samples when one is uncallable |

**`src/calling/local_inbreeding/model.rs`** (6)

| line | the wrong change that no test notices |
|---|---|
| 695 | the fit never thins sites |
| 739 | second best is the third |
| 1105 | single value: rate sites use the not-inbred emission twice |
| 1117 | single value: genotype counts not weighted |
| 1122 | single value: last iteration kept |
| 1135 | single value: own frequencies not floored |

**`src/calling/local_inbreeding/emission_file.rs`** (7)

| line | the wrong change that no test notices |
|---|---|
| 156 | never flushed until the end |
| 163 | an empty chunk is written |
| 211 | byte count ignores chunks |
| 135 | byte count ignores the header |
| 279 | any file accepted as an emission file |
| 320 | site block length not checked |
| 359 | sample slice length not checked |

**`src/base_quality_recalibration/table.rs`** (8)

| line | the wrong change that no test notices |
|---|---|
| 191 | a class with exactly 100 mismatches not measured from the group |
| 217 | pooled class correction relative to the group's table |
| 249 | pooled all-bases counts empty |
| 256 | pooled class with exactly 100 mismatches not measured |
| 259 | pooled all-bases table built when no class needs it |
| 365 | fit weights ignore the scatter |
| 381 | basis not scaled by 10 |
| 438 | degrees of freedom not reduced by the three coefficients |

**`src/base_quality_recalibration/first_pass.rs`** (7)

| line | the wrong change that no test notices |
|---|---|
| 78 | block start can never be the last possible |
| 191 | reference evicted up to the block's start |
| 239 | positions tallied past the block's end |
| 256 | both mates add their fragment length |
| 300 | no base is at a read end |
| 305 | run class measured as if forward |
| 313 | insertions and soft clips do not advance the read |

**`src/base_quality_recalibration/position.rs`** (3)

| line | the wrong change that no test notices |
|---|---|
| 136 | mean depth of no positions is 0/0 |
| 250 | a base's own difference always taken off the read-end count |
| 257 | a mismatch below quality 30 is tallied as a match |

**`src/base_quality_recalibration/read_differences.rs`** (7)

| line | the wrong change that no test notices |
|---|---|
| 122 | a deletion is at the read end only by the base after it |
| 126 | a skip does not advance the reference |
| 143 | a hard clip hides the soft clip beside it |
| 157 | leading soft clip counted as aligned bases |
| 159 | a wholly clipped read has an end range |
| 163 | end range runs past a short reverse read |
| 165 | end range runs into the leading clip of a short read |

**`src/read/quality_errors.rs`** (1)

| line | the wrong change that no test notices |
|---|---|
| 185 | quality 0 scaled too |

**`src/read/read_class.rs`** (14)

| line | the wrong change that no test notices |
|---|---|
| 141 | mapq 255 is not top |
| 179 | top mapq fixed at 60 |
| 180 | fragment bound fixed at 1500 |
| 249 | bands above 25 not folded |
| 295 | fingerprint added twice |
| 335 | both mates add a fragment |
| 335 | fragment length 0 recorded |
| 371 | a tie counts as paired |
| 379 | quantile rank rounded down |
| 544 | remainders ignored when handing out the rest |
| 549 | the rest goes to the smallest remainders |
| 563 | misplacement sums not scaled |
| 580 | merged entries lose the second mapq sum |
| 581 | merged entries lose the second misplacement |

**`src/parameter_estimation/misplacement_table.rs`** (31)

| line | the wrong change that no test notices |
|---|---|
| 121 | mapq part of a fingerprinted class |
| 133 | the first fingerprinted class is plain |
| 280 | stray sums leave out the heterozygotes |
| 285 | het alternative share counts misplaced reads |
| 286 | het own reads count misplaced ones |
| 296 | het share not held in 0.05 to 0.95 |
| 301 | stray share not held off 0 and 1 |
| 306 | genotype weights not floored |
| 326 | sites without reads counted |
| 372 | het reference probability loses the error term |
| 373 | het alternative probability loses the error term |
| 404 | settled hom-ref sites do not teach |
| 405 | hom-ref site judged by its reference reads |
| 409 | two disagreeing reads set any site aside |
| 438 | one round of setting aside |
| 470 | classes of no reads kept |
| 531 | tail always by the complement |
| 663 | unpaired read group takes its floor from in-place reads |
| 677 | floor judged by weighted reads |
| 689 | fingerprinted classes pooled over plain mates |
| 692 | the floor class is given its own excess |
| 696 | floor class reports no reads |
| 704 | a class with no read pooled over mates |
| 706 | plain classes pooled over the fingerprinted |
| 711 | a class with no read pooled over read groups |
| 749 | pooled rate not bounded |
| 856 | a key equal to the cutoff kept |
| 863 | thinning keeps a key equal to the cutoff |
| 983 | unclassed reads and empty classes added |
| 1053 | sites that should be set aside are counted |
| 1080 | misplaced count is the rate |

**`src/read/misplacement.rs`** (19)

| line | the wrong change that no test notices |
|---|---|
| 726 | a read's own gap confirms its clip |
| 727 | gap confirms only within 5 bases |
| 728 | no other read needed to confirm |
| 765 | bases over a reference N counted |
| 806 | a read that is all clip is compared |
| 812 | adaptor boundary base counted (forward) |
| 813 | adaptor ignored on reverse reads |
| 819 | left clip compared with the bases after it |
| 852 | clip bases counted at any quality |
| 879 | columns not forgotten when the queue empties |
| 925 | first as-aligned base left out |
| 958 | left clip charged though the end was rewritten |
| 968 | clip bases not added to the counted |
| 1016 | last column kept when the queue empties |
| 1022 | incoming read on the oldest's last base waits |
| 1052 | bases the read does not cover counted |
| 1057 | column judged with the read itself |
| 1166 | depth below shown not raised |
| 1183 | empty column judged |

**`src/calling/read_stray.rs`** (6)

| line | the wrong change that no test notices |
|---|---|
| 191 | foreign share above one half accepted |
| 212 | run foreign share is the sum |
| 210 | run foreign share never recorded |
| 229 | mapq part past the last accepted |
| 240 | chance outside 0 to 1 accepted |
| 137 | uniform-elsewhere keeps the foreign frequency |

**`src/genetic_groups/mod.rs`** (8)

| line | the wrong change that no test notices |
|---|---|
| 168 | dosage with no reads is p, not 2p |
| 356 | groups ordered by falling frequency sum |
| 364 | exactly the fewest markers is too few |
| 375 | a sample with exactly 50 markers with reads does not place |
| 377 | exactly 15 placing samples is too few |
| 413 | axes not scaled by their eigenvalue |
| 430 | the most separated pair is the one tested and merged |
| 432 | a pair exactly at the margin is merged |

**`src/genetic_groups/inbreeding.rs`** (1)

| line | the wrong change that no test notices |
|---|---|
| 196 | a group with no other sample: 0/0 |

**`src/genetic_groups/separation.rs`** (4)

| line | the wrong change that no test notices |
|---|---|
| 106 | negative cost not floored |
| 117 | variance above 1/4 allowed |
| 155 | information: het prior loses its 2 |
| 173 | merged information weighted by share |

**`src/genetic_groups/axes.rs`** (4)

| line | the wrong change that no test notices |
|---|---|
| 73 | one sample is given axes |
| 87 | one eigenvalue fewer computed |
| 106 | pairs counted as samples squared |
| 138 | always the full eigensolver |

**`src/calling/quality/artifact_correction.rs`** (10)

| line | the wrong change that no test notices |
|---|---|
| 208 | a total below one read is tested |
| 234 | the mode treated as below |
| 284 | tail not capped at one |
| 290 | at-most over the whole range computed by the beta |
| 315 | at-least zero computed by the beta |
| 395 | expected share exactly 0.9 tested |
| 515 | no alternative read still tested for strand |
| 624 | the mode is given a tail (beta-binomial) |
| 715 | mode of a tie is the upper |
| 1103 | low-quality artifact uniform over all shares |

## What was not covered

- **Two modules of the library were not run against the changes that survived**:
  `parameter_estimation::joint` and `neighbour_evidence`, which take 198 and 49 seconds a run.
  A change counted here as caught by nothing may fail a test there. Every other library test
  was run for every change that passed its module's tests.
- **For 78 changes "caught only elsewhere" is known from the first four failing tests only**,
  so "only by checksums" may include a few that a fifth test also catches.
- **The test binaries under `tests/` were not run against the changes**, only against the final
  tree. `tests/inbreeding_segments.rs` may catch some of what is listed for the segment model.
- Six changes whose switch number was used twice by mistake and three whose text did not match
  the file are left out of every count.
- The base-quality recalibration got two tests; its first pass and read classes got none.
- No real data was read. Nothing was trained or tuned against a truth set. rick was not used. No
  golden file or checksum was re-recorded. `doc/user/` was not edited.

## Final test run

`./scripts/dev.sh cargo test --lib --tests` on the tree at 2ea93a99, with every deliberate
change removed (this report and the entry in `doc/devel/todo.md` were added after it and change
no code). Every test binary passed, none failed. The library:

    test result: ok. 6070 passed; 0 failed; 15 ignored; 0 measured; 0 filtered out; finished in 268.12s

Before the review the same binary gave 6,029 passed, 0 failed, 15 ignored: 41 library tests
more. The other binaries: `call_from_psps_recorded_settings` 9 passed,
`call_from_psps_regions_refusal` 1, `every_read_filtered_out` 2, `inbreeding_segments` 15,
`module_architecture` 4 passed and 1 ignored, `ng_calling_loop_calls_genotypes` 19,
`ng_candidate_selection_truth_recall` 4, `ng_repeat_catalog_differential` 14, `source_commit` 1,
and the two examples 2 and 27.
