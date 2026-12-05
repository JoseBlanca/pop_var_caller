# Review decisions applied, 2026-12-05

Branch `review-decisions-2026-12-05`, from main ea0203c4. These are the owner's decisions on the
findings of three reviews of that day: `reviews/code_review_fits_2026-12-05.md`,
`reviews/code_review_str_flanks_2026-12-05.md` and `reviews/code_review_reads_regions_cli_2026-12-05.md`.
Each one changes output, and the owner approved each change. Every item has a test that fails
without its fix. For items 1 and 2 the reviewers' own tests showed the failure. For the rest the
failure follows from what the test asserts: the old behaviour gives the old value.

Measurements are on simulated panels (item 1) and on the code-quality oracle's outputs (items 2
to 4: tomato at about 3 to 11 reads a position, 1 to 315 samples, and GIAB HG002 at about 290). The
oracle was run once per commit, and its outputs were compared with main's (the baseline recorded
at fa13b81c, whose `src/` is main's).

## 1. Contamination: the sample leaves its own batch's frequency

**Change.** A sample's contaminant frequency is now the mean dosage of the other samples in its
declared sequencing batch, `(batch sum − own dosage) / 2(k − 1)`, as calling already draws it.
Until now the sample itself was counted in. A batch of one has nobody left to average. It was
already refused as *not identified* (`AloneInItsBatch`) before the frequency is read. A debug
assertion and a unit test now pin that.

**Measured** on the review's panel: 40 samples of one population, 12,000 markers, and sample 0
given 5% foreign reads. Batches are runs of k consecutive samples.

| reads a position | batch size | spiked sample | clean samples: median / max | clean above 0.01 |
|---:|---:|---:|---:|---:|
| 2 | 2 | 0.034 | 0 / 0 | 0 of 38 |
| 2 | 3, 5, 10, 40 | 0 | 0 / 0 | 0 |
| 3 | 2, 3, 5, 10, 40 | 0.040 – 0.042 | 0 / 0 | 0 |
| 8 | 2, 3, 5, 10, 40 | 0.052 – 0.054 | 0 / 0 | 0 |
| 15 | 2, 3, 5, 10, 40 | 0.049 – 0.050 | 0 / 0 | 0 |

With the sample counted in, every clean sample in a batch of two to five came back at 0.5 at 2×.
At 3×, a batch of ten still had 27 of 38 clean samples above 0.01.

**What it costs.** At 2× the spiked sample is lost in every batch except a pair, which is the loss
the owner accepted. Two existing tests also lose their sample at **3×**, where it had been found
with the sample counted in:

| test panel | counted in (before) | left out (now) |
|---|---|---|
| 3% sample, four diverged groups, one batch of 40 | 0.0166 at 3× | 0 at 3×; 0.0195 at 5×, 0.0264 at 8×, 0.0293 at 15×, 0.0278 at 30× |
| 5% sample, one position in 20 segregating | 0.0759 at 2×, 0.0446 at 3×, 0.0476 at 30× | 0 at 2× and 3×; 0.0467 at 30× |

Both tests now check detection where it still holds (5× for the first, 30× for the second), and
they still require every clean sample to be at 0 at every depth. The 5% sample in a batch of 20
(`a_plant_contaminated_within_its_declared_batch_is_found`, 3×) is still found: 0.0413 against
its batch and 0.0178 against everyone. Until now those figures were 0.060 and 0.023.

**New tests.** Clean samples in batches of two and of five stay below 0.01 at 3×. The batch
frequency leaves the sample out. The table above is kept as an ignored test (`small_batch_table`).

**Minor finding 2: the 10.83 bar is per library (report only, no change).** A one-in-a-thousand
bar applied to each of 2,000 libraries would expect about two clean libraries over it, *if* the
clean likelihood ratio has a chi-square tail. Nothing measured here contradicts a lighter tail:
across the 760 clean fits of the table above, none was kept, and the earlier 360 clean fits
reached at most 8.4. That still falls short of the measurement the reviewer asks for: the clean
ratio's tail over a few thousand fits at 2× and 3×, before choosing between a bar that rises with
the library count and a sentence saying why per library is intended.

## 2. A flank record's QUAL with an allele that has an indel in a flank

**Change.** A flank record is written when the hidden-duplication filter flags its window record.
Until now, if any window allele could not be cut into flank, repeat and flank (an indel in a
flank), the record got QUAL 0 and every sample lost its GP and PL. Now each window genotype is
folded on its own:

- **QUAL**: the chance that no sample carries the flank change. It sums the posteriors of the
  window genotypes whose every allele has the reference flank or no flank. An allele with no flank
  counts as not carrying the change.
- **GQ**: only genotypes whose alleles all have a flank count towards the called flank genotype.
  The rest is not credited to the call, so it never raises a quality.
- **GP/PL**: these are well defined only where the posterior on genotypes holding an allele with no
  flank is negligible, because that allele's flank bases, and so that posterior's flank genotype,
  are unknown. They are written where that posterior is at most 0.0005, below what GP shows at
  three decimals. Otherwise the sample has none, as before.

**Test.** The reviewer's case: a sample homozygous for a clean flank SNP at posterior 0.999 now
gets QUAL above 20 (it was 0), with GP written. A second test puts 0.30 of the posterior on the
unclean allele and checks QUAL 20, GQ 5.2 and no GP.

**Effect on the oracle: none.** No oracle VCF line changed at this commit, so no flagged window in
these runs held such an allele.

## 3. `--regions`: a region touching a repeat's flank window calls the repeat

**Change.** A requested region that overlaps an STR region anywhere, the up to six flank-window
bases included, now grows over the whole STR region. Until now a region reaching only the window
gave those bases up, and nobody called them. Two runs whose regions meet inside an STR region both
call it. `doc/user/calling.md` says so: a repeat within six bases of a cut is called by both.

**Test.** The case that pinned the old behaviour, `span(0, 60, 95)`, now grows to 60..=135 (it was
cut to 60..=85). A region inside the window calls the STR region (it was dropped). A region ending
just before the STR region is left alone.

**Effect on the oracle.** One record more in each of two runs, both repeats beside a region edge:
HG002 `chr1:109147073 T>TT` (homozygous, QUAL 2866, 141 of 145 reads; both calling routes) and
tomato1 `SL4.0ch08:49021436` (a deletion of eight `TA` copies, QUAL 55). Nothing else moved.

## 4. STR bundle findings 2, 3, 4 and 6

- **Finding 2: offered sequences admitted by support.** Window sequences built from a flank and a
  repeat seen apart now come with the number of samples that offered each, most first, bases
  breaking ties. Where the cap's room runs out, it goes to the best-supported sequence. The test
  has a right-flank SNP offered by two samples and a left-flank SNP offered by one. The
  right-flank SNP is offered first and is the one admitted with room for one. By bases, the left
  one sorted first.
- **Finding 3: an unknown base is refused.** Offered sequences now pass `can_score`, as every
  other candidate does. Test: a repeat part two reads share with a sequencer `N` is offered and not
  admitted.
- **Finding 4: a flank change is one base.** The flank-change prior keys a change by side, column
  and letter in a flank of the reference's length, and by the whole flank for one of another
  length. Test: alleles with SNP X and with X plus Y. Their heterozygote pays two charges (it paid
  three), and X's cohort term counts the copies of both alleles.
- **Finding 6: flank-SNP reads stay in the stutter census.** A read whose window flank bases differ
  from the reference's is kept where the run parse against the locus's reference runs gives it
  flanks of the reference's length either side (a substitution), and the runs span exactly the
  tract. A flank indel is left out as before, because cutting the flanks off by position would
  charge it to the repeat. **The per-base denominator keeps these reads too.** That model compares
  the tract's bases with the reference tract's base for base and never looks at the flank, so a
  flank substitution adds to neither the differences nor the bases compared. Test: reads with a
  left- or right-flank SNP are counted (one of them a unit short), and one with a base inserted in
  the flank is not.

**Effect on the oracle.** Findings 2 and 3 changed nothing measurable. Finding 4 (with 2 and 3)
moved only small numbers: 9 records of tomato63 had their QUAL raised by at most 2% (581.8 to
593.4 the largest), and in tomato16 one record's GP moved in the third decimal. No record, GT or
FILTER changed. Finding 6 moves the fitted parameters, because the census now holds more reads,
and through them the calls of every fitted run:

| run | records with a QUAL change | of them STR | median / largest relative change | GT changes |
|---|---:|---:|---:|---:|
| tomato16 (fitted, 16 samples) | 96 of 1,779 | 78 | 0.5% / 65% | 1 cell |
| HG002 (fitted, one sample) | 17 of 453 | 17 | 0.4% / 5.9% | 0 |
| tomato3x (fitted, one sample at 3×) | 8 of 246 | 8 | 0.1% / 0.4% | 0 |

Every psp of the fitted runs differs too, since generate-psps writes the census. The runs with
`--defaults` (tomato63, tomato1, tomato315) are not touched by finding 6. The tomato16 GT change
is one sample at the `TA` repeat SL4.0ch01:3505499, from 3/3 at GQ 3 to 4/4 at GQ 22, on 4 reads.
The largest relative QUAL change there is two low-quality STR insertions (133.7 to 92.8 and 122.4
to 80.2).

## Cross-platform digests

Re-recorded on arm64 macOS only. **Linux still needs checking.** Both pairs in
`cli::cross_platform_digests` (`WITH_ERRORS_*` and `OF_21_SAMPLES_*`, fitted parameters and VCF)
moved with finding 6 and with nothing else. In the fitted file only the lines the stutter census
feeds moved: the period-2 tract's `bases_compared` went from 320 to 340 in each read group, and
with it its STR error rate, slippage share, stutter multipliers, between-locus share and
`typical_depth` (65 to 66).

## For the owner

- Item 1 also loses contamination at **3×** on two panels where it was found before (table above).
  Only the 2× loss was accepted. If the 3× loss is not acceptable, the reviewer's fallback is to
  shrink the leave-one-out frequency towards the panel line by batch size.
- `doc/user/methods.md` quotes figures measured with the sample counted in. The batch example now
  reads 4.1% against its batch and 1.8% against the whole cohort; this commit updates those two.
  The paragraph "The estimate is biased low" (2.6% at 30×, 1.0% at 3×) comes from a panel not rerun
  here, and at 3× it may now be 0. It needs a remeasure, or a sentence, in the owner's words.
- The oracle baseline (`scripts/code_quality_oracle.baseline`) is not re-recorded on this branch.
  It moves with items 3 and 4 as listed above, and should be recorded after the merge.
