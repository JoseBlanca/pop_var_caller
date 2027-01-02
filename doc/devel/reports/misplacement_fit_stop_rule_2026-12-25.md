# The misplacement fit's stop rule: what was wrong, the fix, and what it moves (2026-12-25)

Branch `misplacement-fit`, made from `principled` at 5dce7d48. Not merged, not pushed.

The misplacement fit (`fit_read_group`, `src/parameter_estimation/misplacement_table.rs`) gives
each read group of a deep sample its table of how often a read of each class (mapping-quality
band and mate placement) was placed at a site from another copy of the sequence
(`doc/devel/ng/spec/read_stray.md` §3). The review of the same day
(`reviews/tests_of_the_older_new_code_2026-12-25.md` §4.1) found that the fit ends at the first
round whose log-likelihood falls. This report says why it can fall, what the fit stops on now, and
what the change moves in real tables and calls.

## Answer

**The fault is real on real data, and what it cost there was small.** All figures below were
measured (rick, binaries of 5dce7d48 and of the fix, same psp files) unless marked otherwise.

- **What the rounds maximise: nothing single.** Every number but the rates takes the
  expectation–maximisation step of the likelihood of all the reads; a class's rate is set from
  the reads of alternative homozygotes only, as the spec requires. A round that moves a rate can
  therefore lower the likelihood of all the reads (§1).
- **The old rule stopped real fits on such a fall.** On HG002 at 30 reads a position
  (chromosomes 20 to 22) all 4 fits of its one read group ended on a fall, after 7 or 8 rounds.
  On 16 tomato accessions at full depth, 6 of 37 fits did (4 of 20 read groups), and 16 more ran
  to the cap of 300 rounds and said nothing (§5).
- **The fit now stops when a round moves no number the reads determine by more than 1 in
  10,000** (a rate by that share of itself), the 300-round cap stays as the guard, and a fit that
  reaches it is named in a warning (§3). The update itself is unchanged.
- **Tables.** HG002 at 30: the floor (the rate of the best-placed reads) went from 2.2628 to
  2.2440 in 10,000, 0.8 in 100 lower (0.036 Phred); the other 14 class rows moved by 0.17 in 100
  or less. Tomato: 19 of 20 fitted read-group rows and all 184 of their class rows differ; the
  largest move of a class row is 1.8 in 100 (0.08 Phred), the median 0.03 in 100. The two shallow
  sets (HG002 at 10, the tomato accessions at 3) do not run this fit, and their parameters files
  are the same bytes.
- **Calls.** HG002 at 30: no genotype changed; 4 records more of QUAL 3 or less; one missed SNP
  fewer (1,343 → 1,342) and one false indel more (242 → 243) against truth. Tomato at full depth:
  25,321 records both ways, no genotype differs, GQ differs by 1 in 27 of 405,136 genotypes.
  HG002 at 10 and tomato at 3: identical calls (§6).
- **Time.** The misplacement stage of `estimate-parameters` went from 0.6 s to 0.9 s on HG002 at
  30; the whole command (154 to 174 s) did not change beyond its run-to-run spread. On the tomato
  set the fit now runs 1,584 rounds in all where it ran 6,115 (§7).
- **Still open, with a recommendation** (§3, last paragraph): real fits creep without end along a
  direction the reads barely fix, so the tolerance is what ends them. Fitting a heterozygote's
  chance of showing the alternative as one number per class would remove the creep; that is a
  change of the model, not made here.

## 1. What a round does, and why the log-likelihood can fall

The model has, for each read class `k`, a rate `m_k` (the chance a read was misplaced) and `h_k`
(the share of a heterozygote's placed reads that carry the alternative allele); two numbers for
what a misplaced read shows, `v_RR` at a reference homozygote and `v_RA` at a heterozygote (at an
alternative homozygote it shows the reference); and three genotype weights for the sites whose
genotype is not given from outside.

A round works out, under the current numbers, each site's genotype probabilities and each read's
chance of being misplaced, and then resets every number from those counts:

- the genotype weights, `h_k`, `v_RR` and `v_RA` take the expectation–maximisation (EM) step of
  the likelihood of all the reads. With the rates held, such a step never lowers that likelihood;
- a rate `m_k` is the class's misplaced reads counted under the alternative homozygote (AA),
  divided by the reads that genotype holds. This is the EM step taken on the AA share of the reads
  only. What the RR and RA sites say about `m_k` is left out on purpose: the spec's amendment of
  2026-12-14 found that in a heterozygote `m_k` and `h_k` cannot be told apart, and that RR sites
  enter the fit only because alternative reads were seen at them, so both pull the rate up.

**So the rounds do not climb one quantity.** A plain EM would set `m_k` from all three genotypes
and could not lower the likelihood. This fit sets `m_k` from one of them, and the value that suits
the AA sites can make the reads at RR and RA sites less probable than they were. `v_RR`, `v_RA`
and `h_k` then follow over the next rounds, and the likelihood recovers; but in the round of the
jump it can fall.

**Where the rounds come to rest** is the point the spec describes: each rate agrees with the
reference reads its class shows at the sites believed AA, and the other numbers are the best fit
of all the reads given those rates. It is not the maximum of the likelihood of all the reads. The
update is what the spec says; nothing in it was changed.

## 2. The built case

One class, reads of base error 0.003. Five sites whose genotype is given as AA, each with 20
reference reads in 200; five given as RR, each with 8 alternative reads in 200.

| round | log-likelihood at the round's start | `m` after | `v_RR` after |
|---|---|---|---|
| 1 | −888.6 | 0.0500 | 0.965 |
| 2 | −517.4 | 0.0981 | 0.957 |
| 3 | −518.7 | 0.0991 | 0.898 |
| 4 | −515.6 | 0.0991 | 0.788 |
| 5 | −509.3 | 0.0991 | 0.643 |
| … | | | |
| 15 (stops) | −496.6 | 0.0991 | 0.394 |

The rate is fixed by the AA sites: 100 reference reads in 1,000 give `m` = (0.1 − 0.001)/0.999 =
0.0991, reached in three rounds. `v_RR` starts at 0.5, is pushed towards 1 in the first round
(with `m` still at 0.001 almost every misplaced read expected at an RR site is one showing the
alternative), and then has to come down to 0.394, the value at which 40 alternative reads in 1,000
are what a rate of 0.0991 predicts. Between rounds 2 and 3 the rate's jump costs the RR sites more
than `v_RR` has yet recovered, and the log-likelihood falls by 1.3.

- **Before:** the fit stopped after round 3 of 300 and returned `v_RR` = 0.898. The log-likelihood
  it reported, −518.7, was that of the numbers round 3 started from, not of the ones returned
  (−515.6).
- **After:** 15 rounds, `v_RR` = 0.39385 against a closed form of 0.39382; the log-likelihood
  reported is −496.6, that of the numbers returned.

Test: `the_fit_goes_on_through_a_round_that_lowers_the_likelihood`, which failed before the fix
with "0.898 against 0.394, after 3 rounds".

## 3. The stop rule

**The fit has converged when one round moves none of the numbers the reads determine by more than
1 in 10,000** (`CONVERGED_CHANGE`, `FittedNumbers::largest_change_to`):

- a rate `m_k`: by 1 part in 10,000 of itself. Rates go from 1 in 10 million to 9 in 10 and
  are used as Phred values, so a move is counted as a ratio; 1 part in 10,000 is 0.0004 Phred;
- a genotype weight, and `v_RR`: by 1 in 10,000;
- for every class heterozygotes hold reads of, the chance that a heterozygote's read carries the
  alternative allele, `(1 − m_k)·h_k + m_k·v_RA`: by 1 in 10,000.

The cap stays at 300 rounds. A fit that reaches it returns what its last round left, marked
`converged: false`, and `estimate-parameters` writes a warning naming the sample and read group
(before, a fit at the cap said nothing). The log-likelihood takes no part in stopping. It is still
reported, now computed for the numbers returned (one more pass over the sites), and its doc
comment says the fit does not maximise it and that it can fall.

**Why `h_k` and `v_RA` are watched through one sum and not one by one.** The first version of the
fix watched every fitted number, and every fit ran to the cap, the built case included. The reads
of heterozygotes fix only the sum above: a misplaced read showing the alternative with chance
`v_RA` and a placed one showing it with `h_k` give the same reads for many pairs of values (the
spec says so in the amendment of 2026-12-14, as the reason the rate is not learned there). The
rounds slide along those pairs without end. On the file's simulated read group of 6,000 sites at
30 reads, `v_RA` was still moving by 6 in 100,000 a round after 280 rounds and each `h_k` by 1 in
100,000 against it, while the log-likelihood was the same to four decimals and no rate had moved
by 1 part in 10 billion since round 20. Neither number is written to the table or used outside
the fit. This is also what the measurement recorded in `doc/devel/todo.md` on 2026-12-23 ran
into: "stopping when no fitted value moves by more than 1 in a million" ran "up to 300 rounds
instead of 5".

**Why 1 in 10,000 and not smaller: a real fit does not come to rest.** The tolerance was first
set at 1 in a million, before any real table was fitted, and on the simulated read groups that
cost six rounds. On HG002 at 30 reads a position, three of the four fits then ran to the cap. The
slide above is exact only in the simulation; in real reads `v_RA` drifts upwards and takes the
rates of thinly read classes with it. Replaying the 29,631 sites of HG002's second fit on the
laptop (measured): the top class's rate was the same to seven digits from round 20 on, while a
class of 143 reads still moved by 2 parts in a million a round at round 300 and by 1 at round
974, 0.2 in 100 in all, with `v_RA` gone from 0.42 to 0.71. That class's rate rests on about 3
misplaced reads, so the drift is far inside what the reads can say about it. At 1 in 10,000 the
same fit stops after round 14, with its best-measured rate 6 parts in 100,000 from where it
stays.

**The tolerance was not chosen against truth or against any call.** It was chosen from the
replay above, by the size of the rounds' moves, before any call was made with the table.

**Recommended, not done (it changes the model, and the task was the stop rule):** the creep
exists because `h_k` and `v_RA` are two numbers where the reads fix one. Fitting the heterozygote's
chance of showing the alternative as one number per class, or holding `v_RA` at a stated value,
would give the rounds a resting point, and the tolerance could then be as small as wanted. Until
then the returned rates of thin classes depend on the tolerance at the level quoted above, 0.2 in
100 for a class of 143 reads.

## 4. Tests

In `misplacement_table.rs`, module `review_2026_12_25`:

| test | what it holds |
|---|---|
| `the_fit_goes_on_through_a_round_that_lowers_the_likelihood` | the built case: the three log-likelihoods, the old rule stopping at 0.898 on a fall, the fit now at 0.3938 and `converged`, the reported log-likelihood −496.6 |
| `where_the_likelihood_only_rises_the_fit_ends_where_it_did` | 50 AA sites in place of 5, where no round lowers the likelihood: the rate is the same to 1 part in a million, `v_RR` 0.39401 before and 0.39385 now (closed form 0.39382) |
| `a_fit_stopped_by_the_round_cap_says_so` | the built case cut at 3 rounds reports 3 rounds and `converged: false`; left to run it converges under the cap; a fit with no reads stops after one round, converged |
| `the_largest_change_is_of_the_numbers_the_reads_determine` | the stop test by hand: a rate's move as a ratio, a weight's and `v_RR`'s as a difference, `h_k` and `v_RA` through the sum, a class without heterozygote reads not watched |
| `on_the_simulated_read_groups_the_fit_converges_under_the_cap` | four simulated read groups: converged, and no class with 100 reads moved by 0.05 Phred from where the old rule left it |

The old rule is kept in the tests only (`fit_stopped_on_the_likelihood_gain`), over the same
round functions, so "before" in these tests is computed and not recorded.

**Rounds before and after on the fixtures** (measured, test output with `--nocapture`):

| fixture | rounds before | rounds after | old rule stopped on a fall | largest move of a class rate |
|---|---|---|---|---|
| built case (5 AA + 5 RR sites) | 3 | 15 | yes | none (`v_RR` 0.898 → 0.394) |
| 50 AA + 5 RR sites | 13 | 15 | no | under 1 part in a million |
| simulated, 6,000 sites at 30 reads | 10 | 12 | no | under 0.0001 Phred |
| simulated, 2,000 sites at 15 reads | 9 | 11 | no | 0.0001 Phred |
| simulated, 20,000 sites at 60 reads | 10 | 12 | no | under 0.0001 Phred |
| simulated, 6,000 sites at 300 reads | 9 | 11 | no | under 0.0001 Phred |

## 5. The real tables

Measured on rick, binary built from 5dce7d48 ("before") against the fix ("after"), on the same
psp files (written once, by the "after" build; the "before" build reads them without remark, the
fix does not touch read preparation). Four data sets; default settings, so the misplaced-read
model is on.

| data | samples | read groups fitted by `fit_read_group` | `[misplacement]` rows that differ |
|---|---|---|---|
| HG002, 30 reads a position, chromosomes 20 to 22 (bwa-mem2) | 1 | 1 | 1 read-group row of 1, 15 class rows of 15 |
| HG002, 10 reads a position, chromosomes 20 to 22 | 1 | 0 | none: the two parameters files are the same bytes |
| 16 tomato accessions, 7 to 40 reads a position, 2 Mb of chromosome 1 | 16 | 20 (10 samples) | 19 read-group rows of 28, 184 class rows of 194 |
| the same 16 at about 3 reads a position | 16 | 0 | none: the two parameters files are the same bytes |

**Two of the four sets do not run this fit at all**, so nothing in them can move. A sample under
15 reads a position has no fit of its own: alone, its table is absent (HG002 at 10); in a cohort,
its rates are counted in closed form at the sites the other samples settle (`SettledTally`, the 16
accessions at 3). The fix reaches only read groups of samples at 15 reads or more.

### 5.1 HG002 at 30 reads a position

One read group; 60,351 census sites offered, 29,801 kept. The fit runs four times: once on every
kept site and then three more as sites that look like a copy the reference lacks are set aside
(29,801, then 29,631, 29,610 and 29,608 sites).

| fit | rounds before | old rule stopped on a fall | rounds after | converged |
|---|---|---|---|---|
| every kept site | 7 | yes | 14 | yes |
| after the first set-aside | 7 | yes | 14 | yes |
| after the second | 8 | yes | 15 | yes |
| after the third | 8 | yes | 15 | yes |

**Every one of the four fits had stopped on a fall.** In the first, the log-likelihood rose to
−5,357,534 at round 6 and was −5,357,771 at round 7; the old rule ended it there, with the top
class's rate at 6.446 in 1,000 where the rounds go on to 6.419.

What the fall cost the table was small. The rows as written, before and after:

| row | before | after | change | Phred before → after |
|---|---|---|---|---|
| **floor** (top mapping quality, mate in place) | 2.2628 in 10,000 | 2.2440 in 10,000 | −0.83 in 100 | 36.454 → 36.490 |
| foreign share (floor divided by 1/3) | 6.788 in 10,000 | 6.732 in 10,000 | −0.83 in 100 | |
| MAPQ 40–49, mate elsewhere (1,150 reads) | 0.045805 | 0.045882 | +0.17 in 100 | 13.391 → 13.384 |
| top MAPQ, mate elsewhere (16,320 reads) | 0.0020572 | 0.0020591 | +0.09 in 100 | 26.867 → 26.863 |
| MAPQ 40–49, mate in place (78,119 reads) | 0.0018607 | 0.0018615 | +0.05 in 100 | 27.303 → 27.301 |
| MAPQ 20–29, mate in place (27,900 reads) | 0.020446 | 0.020438 | −0.04 in 100 | 16.894 → 16.896 |

The floor moved most, 0.036 Phred. The other 14 class rows moved by 0.17 in 100 or less (0.007
Phred or less); most of their move is the floor's, which is subtracted from each class's fitted
rate. No row changed its warrant (8 fitted, 6 pooled over mate placements, 1 at the aligner's
stated value, before and after), and the set-aside kept one site fewer in its first round (29,631
against 29,632). The inbreeding segments, which are fitted from likelihoods scored with the table,
came out the same: HG002 not inbred, no segment. In its `[autozygosity]` row the fitted
autozygous share went from 0.223062 to 0.223038 and the pass kept 230,660 sites in place of
230,654.

### 5.2 Sixteen tomato accessions at full depth

Ten of the 16 samples are at 15 reads a position or more and are fitted from their own reads: 20
read groups, 1,264 to 5,247 sites each. The table has 28 read-group rows (20 from these fits, 8
from the first pass for the six shallow samples) and 194 class rows.

| | before | after |
|---|---|---|
| fits run (each read group is refitted as sites are set aside) | 37 | 37 |
| fits that stopped on a fall of the log-likelihood | 6, in 4 read groups | none (the rule does not look at it) |
| fits that reached the cap of 300 rounds | 16, in 8 read groups, silently | 0 |
| rounds of a fit | 12 to 300 | 13 to 232 |
| rounds in all | 6,115 | 1,584 |

**The old rule failed both ways here.** In 6 fits it stopped early on a fall, as on HG002. In 16
it never stopped: the likelihood kept gaining more than 1 part in 10 million a round along the
creep of §3, and the fit ran out its 300 rounds without a word in the log. So part of what moves
in this table is the opposite of HG002's case: for 8 read groups the new rule stops *earlier* on
the creep than the old one did.

What moved (compared row by row, `[misplacement]` of the two parameters files):

- **read-group rows:** 19 of the 20 fitted ones differ, none of the 8 first-pass rows. The floor
  moves by 0.03 in 100 at the median and 0.28 in 100 at most (SRS3394549, read group 0: 1.6405
  → 1.6452 in 1,000, 0.012 Phred);
- **class rows:** all 184 rows of the fitted read groups differ in some field, 157 of them in the
  chance that is used at calling; the 10 first-pass rows do not. The chance moves by 0.03 in 100
  at the median (0.0014 Phred), 0.41 in 100 at the 95th percentile (0.018 Phred) and 1.8 in 100 at
  most. That largest one is SRS3394551, read group 1, MAPQ 50–59, mate elsewhere, 495 reads:
  0.015232 → 0.015509, 18.172 → 18.094 Phred; its read group is one whose old fits ran to the cap;
- no row changed its warrant.


## 6. The calls

`call-from-psps` with each binary and its own parameters file, on the same psp files.

**HG002 at 30 reads a position, chromosomes 20 to 22** (measured):

- 232,732 records before, 232,736 after. The 4 new ones are heterozygous calls of QUAL 1.1 to 3.0
  (two SNPs and two deletions).
- No genotype changed. Five records at chr20:57,661,954–57,662,010 are written with the other
  phase (`0|1` for `1|0`, one of them newly phased); they are one phased block turned over.
- GQ differs in 286 of 232,732 genotypes: up by 1 in 282, down by 1 in 4.
- QUAL differs in 183,248 records, by 0.4 at the median, 1 at the 95th percentile, 7.1 at most.
  The foreign share enters every read's likelihood, so most records move a little.

Against the harness's truth (dipcall assembly of HG002, inside its confident region within GIAB
v4.2.1's, scored by RTG vcfeval as `~/dv-gap-day/harness/score.sh` does, the region cut to
chromosomes 20 to 22), records:

| HG002 30x, chr20–22 | false SNPs | missed SNPs | false indels | missed indels |
|---|---|---|---|---|
| before, genotype must match | 390 | 1,343 | 242 | 475 |
| after, genotype must match | 390 | 1,342 | 243 | 475 |
| DeepVariant 1.10.0 (stored) | 269 | 1,123 | 170 | 383 |
| before, allele only | 309 | 1,262 | 94 | 469 |
| after, allele only | 309 | 1,261 | 95 | 469 |
| DeepVariant, allele only | 206 | 1,057 | 50 | 274 |

One true SNP more is found and one false indel more is called. Truth was used to count these and
for nothing else.

**HG002 at 10 reads a position** (measured): the calls are the same, 220,891 records, every line
identical. For reference, genotype must match: 2,173 false and 8,635 missed SNPs, 1,159 false and
3,230 missed indels, before and after; DeepVariant 1,618 and 8,664, 1,170 and 3,333.

**Sixteen tomato accessions at full depth** (measured; no truth for these): 25,321 records before
and after. No genotype differs. GQ differs in 27 of 405,136 genotypes (down by 1 in 19, up by 1
in 8). QUAL differs in 2,356 records, by 0.1 at the median and 0.5 at most.

**The same 16 at 3 reads a position** (measured): the calls are the same, 19,728 records, every line identical.


## 7. Time

`estimate-parameters` on HG002 at 30 reads a position, chromosomes 20 to 22, 4 threads, on rick
while other jobs kept its load near 20 (measured, three runs each):

| | whole command, seconds | the misplacement stage, as the log reports it |
|---|---|---|
| before | 155, 165, 174 | 0.6 s, 0.6 s, 0.6 s |
| after | 170, 162, 154 | 0.9 s, 0.9 s, 0.7 s |

The stage does 58 rounds in place of 30, and one more pass over the sites per fit for the
log-likelihood it reports. A round over 29,631 sites takes about 5 ms (measured on the laptop, in
a test build, replaying the sites the fit received). The whole command does not change beyond its
run-to-run spread of about 10 seconds. The first version of the fix, with the tolerance at 1 in a
million, ran three of the four fits to 300 rounds and the stage took 7.4 s.

On the 16 tomato accessions at full depth (measured, 4 threads, one run each, load 21 to 23):
860 s before, 927 s after. **The 67 s are not this fit's.** By the log's timestamps the fits that
come before the misplacement stage (SNP/indel, repeats, misreads after runs; none touched here)
ended 842 s after the start before and 907 s after; from there to the last misplacement line
took 11 s in both runs, and that span holds the census pass as well as the fits. So on this set
the stage's time did not change at the log's one-second resolution, while its rounds fell from
6,115 to 1,584. One run each cannot say more about the whole command than that its spread here
is some tens of seconds.

The two shallow sets do not run the fit: HG002 at 10, 130 and 124 s before, 114 s after; the 16
accessions at 3, 1,958 s of processor time before and 1,992 s after (the two were run with 2 and
4 threads, so only processor time compares).

## 8. The same stop test in other fits

Every loop under `src/parameter_estimation`, `src/calling/local_inbreeding` and
`src/genetic_groups` that ends on a test was read. Five others end on a signed gain of a
log-likelihood, so a fall ends them too:

| loop | stop test | does a round always raise what it watches? | at its cap |
|---|---|---|---|
| inbreeding segments, `fit_from` (`local_inbreeding/model.rs:984`) | gain under 0.01 | with the cohort's allele frequencies, yes but for each chromosome's first site; with the sample's own genotype frequencies (cohorts under 5 samples) no: they are counted from the non-autozygous state only | 60 iterations, silent |
| `fit_single_value` (`model.rs:1125`) | gain under 0.01 | the same; only tests call it | 200, silent |
| `fit_not_inbred` (`model.rs:1227`) | gain under 0.01 | with cohort frequencies yes; with own frequencies two steps are taken together and can overshoot | 200, silent |
| admixture shares, `fit_admixture` (`genetic_groups/admixture.rs:118`) | gain under 1 part in a million | yes (plain EM; shares floored at 1 in a million and renormalised) | 500; returns `converged`, and marks a fall as converged |
| inbreeding prior over a grid, `posterior_means` (`genetic_groups/inbreeding.rs:248`) | gain under 1e-9 | yes (plain EM on weights) | 10,000, silent |

None was changed. The three inbreeding loops are not the same fault: each **keeps the best
iterate it has seen and returns that**, so a fall can end them early but cannot return numbers
worse than ones already visited, which is what happened here. The last two are plain EM, where a
fall can only come from rounding. **Recommended, for the owner:** look at `fit_from` under the
sample's own genotype frequencies (cohorts of fewer than 5 samples), where one number is learned
from part of the evidence as it is here; it already records each iteration's log-likelihood, so
whether it stops on a fall on real data can be read from its trace. Whether any of the five does
was not measured.

The other loops read stop on something else and are not affected: the SNP/indel fit (Newton
decrement, negative values rejected), the repeat fit (largest parameter move under 1e-5, cap
logged), the frequency loop of calling (absolute frequency change), the reference-in-foreign
frequency (largest move under 1e-4), and several Newton and bisection searches that stop on a
step or a slope. `fit_own_reads` in this file stops its set-aside rounds when the *number* of
sites set aside repeats, not the set, and says nothing at its cap of 5 (review of 2026-12-20,
a nit there); not changed.

## 9. Checksums and golden files

None moved. The full suite (`./scripts/dev.sh cargo test --lib --tests`, on the fix commit:
6,173 passed, 0 failed, 16 ignored over 14 test binaries; the library's own line is "6075
passed; 0 failed; 15 ignored") passes with the stored values of `src/cli/cross_platform_digests.rs`
untouched: its cohorts have no sample at 15 reads a position, so no read group of theirs is
fitted by this function, and the golden parameters files hold no `[misplacement]` section.

## 10. What was not measured

- A whole genome. HG002 was fitted on chromosomes 20 to 22 (29,801 sites); a genome has about
  twenty times the sites, and the bound on the site sample then weights them.
- A sample with several read groups, a single-end library, reads carrying the other copy's
  fingerprint (none of the read groups here had any), and a contaminated sample, where the floor
  is the number of interest.
- A cohort that mixes deep and shallow samples beyond the 16 accessions here.
- How far the rates would still move if the rounds were run until `v_RA` stops. On HG002 the
  replay was run to round 974 (spec §3.3, amendment of 2026-12-25): the best-measured rate did not move
  in its seventh digit, a class of 143 reads moved 0.2 in 100.
- Whether the five loops of §8 stop on a fall on real data.
- HG06807, the second benchmark sample.

## 11. Where things are

- Code and tests: `src/parameter_estimation/misplacement_table.rs`,
  `src/cli/estimate_parameters/misplacement.rs` (the warning at the cap, and the rounds in the
  log line of each read group).
- Spec: `doc/devel/ng/spec/read_stray.md` §3.3, amendment of 2026-12-25.
- On rick, `~/dv-gap-day/misplacement-fit/`: `bin/` (the binaries `pvc-before`, `pvc-after2`,
  and `pvc-trace2`, which is `after2` plus a line a fit on stderr under `PVC_FIT_TRACE`, from the
  branch `misplacement-fit-trace`, for measurement only), `data/<set>/` (psp files, parameters
  files, calls, scores, logs), `results2.tsv` (every step's exit status and seconds), the scripts.
  The tomato table "after" was first written by `pvc-trace2`; `pvc-after2` run on the same psp
  files gave the same bytes (`data/tom/after2.check/`).
  `pvc-after` and `pvc-trace` are the first version of the fix (tolerance 1 in a million).

