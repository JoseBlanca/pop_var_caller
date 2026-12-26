# Heterozygotes taken for misplaced reads: the cause, the fix, and what it changes (2026-12-25)

Branch `floor-hets`, on top of `misplacement-fit` (which is on `principled` 5dce7d48); merged
2026-12-26, when the owner accepted the model change (`ng/spec/read_stray.md` §3.3, amendment of
2026-12-25). All figures were measured for this report unless a line says otherwise; the runs are
on rick, and no setting was chosen by looking at a truth set.

## Answer

**The fit of misplaced reads took heterozygotes for homozygotes with up to half their reads
misplaced, because it was also free to choose what a heterozygote looks like. Stating that a
heterozygote shows the alternative in half its reads, and measuring the misplaced share only where
every read is placed with full confidence, cures it.** On 63 tomato accessions (chromosome 1, 0 to
30 Mb, full depth):

| | `main` | before | stop rule alone | fix |
|---|---:|---:|---:|---:|
| read groups with a misplaced share of 0.2 or more, of 72 | — | 11 | 11 | **0** |
| with 0.01 to 0.2 | — | 17 | 17 | **0** |
| largest share | — | 0.50 | 0.58 | **0.006** |
| confident heterozygous SNPs in the 18 accessions concerned | 67,435 | 13,248 | 13,271 | **76,407** |
| confident homozygous SNPs in the same | 270,314 | 267,113 | 268,224 | 263,314 |

- **The stop-rule branch alone neither helps nor hurts** (section 3).
- **HG002 and HG06807 are not worse at the same number of false calls**, but at the default cut
  the fix lets 19 and 95 more false SNPs through and misses 16 and 59 fewer (section 6).
- **Real contamination is still found**: HG002 with 1, 5 and 10 in 100 reads of HG06807 reads 1.25,
  5.4 and 10.3 in 100, where 1.2, 5.7 and 11.3 are expected (section 7).
- **Two things to know.** In 12 of the accessions the fix has a side effect on the inbreeding
  segments, and up to 13 in 100 of the homozygotes `main` is sure of drop under quality 30
  (section 5). And read groups of about 5 reads a position are still not safe in such a genome
  (section 8).

## 1. A real site

SL4.0ch01:155288 `C>T` in the tomato accession SRS3394568: 10 reads show the reference, 11 the
alternative. That is what a heterozygote looks like.

| build | genotype | genotype quality |
|---|---|---:|
| `main` | `0/1` | 99 |
| `principled`, before | `1/1` | 16 |
| stop rule alone | `1/1` | 16 |
| fix | `0/1` | 99 |

Before the fix, the parameters file said that 27 in 100 of this read group's best-placed reads
(top mapping quality, mate in place) belong to another place or another plant. With that number an
alternative homozygote is expected to show the reference in about a quarter of its reads or more,
and 10 of 21 is no longer strange.

## 2. The cause

`estimate-parameters` learns, for each read group of a sample with 15 reads a position or more, how
often a read is misplaced. It looks at the sites where the sample is homozygous for the
alternative: a read there showing the reference should not be there. Which sites those are is not
known, so the fit works out both together, giving each site a chance of being reference homozygote,
heterozygote and alternative homozygote.

**It also fitted how often a heterozygote's reads show the alternative, and that is where it went
wrong.** This table follows the fit on the real sites of one read group of SRS3394598 (its second,
39,457 sites). "Balanced sites" are the 10,566 of 10 reads or more whose alternative share is
between 0.4 and 0.6.

| after round | heterozygote's alternative share, fitted | misplaced reads, fitted | balanced sites held as heterozygote | as alternative homozygote |
|---:|---:|---:|---:|---:|
| 1 | 0.31 | 0.009 | 100 in 100 | 0 |
| 3 | 0.30 | 0.11 | 100 | 0 |
| 5 | 0.28 | 0.24 | 92 | 7 |
| 10 | 0.15 | 0.42 | 29 | 57 |
| 20 | 0.11 | 0.51 | 10 | 76 |
| 63 (end) | 0.11 | 0.58 | 6 | 77 |

1. The accession has thousands of sites where it holds more copies of a sequence than the reference
   does. The reads of all the copies pile up on the one, and a difference in one copy of four shows
   in a quarter of the reads. In this read group 14,213 of the 33,965 sites of 10 reads or more
   show the alternative in under a third of their reads; only 1,144 show it in all.
2. No genotype of the model describes such a site. The heterozygote is the nearest, so it takes
   them, and its fitted share goes down to meet them: 0.31 after one round.
3. A real heterozygote, at one half, is now badly described by "heterozygote". An alternative
   homozygote with many misplaced reads describes it better. Each heterozygote taken that way raises
   the misplaced share, which makes the next one easier to take.

HG002 does not fall into this: 4,790 of its 28,914 such sites are under a third and 7,653 show the
alternative in every read. Its heterozygote's share was fitted at 0.38, pulled down too, but the
fit held.

**A second contribution** comes from sites with some reads of lower mapping quality, which is where
collapsed copies mostly are. At sites whose reads all have the top mapping quality even the old fit
gave shares of 0.0004 to 0.006 in most read groups; with the other sites it did not.

**Other steps, looked at for the same fault:**

- **The fit of shallow samples** (under 15 reads a position) is not affected. It takes genotypes
  from the other samples. Over 138 such read groups in the full, 10-read and 3-read runs of
  `tomato-singletons` its largest share is 0.0058, the median 0.0007.
- **The inbreeding segments** are fitted from likelihoods that use these shares, so they were fitted
  with the bad ones. Nothing in that step needed changing; its input did.

## 3. Does the stop-rule branch alone help?

**No, and it does not hurt.** With the same psp files, 11 of the 72 read groups have a share of 0.2 or
more and 17 one of 0.01 to 0.2, as before. In 71 of them the share moves by under 5 in 100 of itself;
in SRS3394598's second read group it goes from 0.50 to 0.58, because the fit now runs until it
settles and it settles higher. Of 41,850,900 genotypes at the records both runs hold, 1,136 differ.
Confident heterozygotes in the 18 accessions: 13,248 → 13,271.

One accession moves for another reason: SRS3394576's inbreeding segments, not trusted before, are
trusted, and its confident homozygous SNPs in the first 6 Mb go from 5,947 to 6,435. Its two shares
moved by less than 1 in 1,000 of themselves, so it sits at the edge of that decision.

## 4. The options, and the one built

Each was run on the sites `estimate-parameters` really used, for 21 tomato read groups (11
accessions) and HG002, with a Python copy of the fit that gives the Rust fit's numbers.

| option | result |
|---|---|
| A heterozygote's share stated at one half, nothing else | cures SRS3394568 (0.27 → 0.0007); read groups of SRS3394549, SRS3394594 and SRS3394598 go to 0.7–0.9 |
| the same, and leaving implausible sites out from the first round | cures most; one read group each of SRS3394549 and SRS3394598 still at 0.72 and 0.85 |
| the same, and a site with 20 in 100 or more reference reads never counts as homozygote | bounded at 0.08, but the shares of low-mapping-quality reads, which do reach 20 in 100, come out too small |
| only sites of 10 reads or more | worse: deep sites are the collapsed ones |
| a fourth kind of site, "any share" | takes the real misplaced reads too: HG002's share goes to 0 |
| **A heterozygote's share stated at one half, and the best-placed reads' share measured only at sites where every read has the top mapping quality** | **0.0001 to 0.006 in all 21, and the same value from two very different starts** |

**Built: the last.** Its two halves are facts about the data, not tuned numbers. A heterozygote is
one copy of two. A read from another plant is as likely at one site as at the next, so the sites
free of doubtful reads measure it as well as any, while a collapsed copy's sites mostly do hold
doubtful reads. The shares of the lower mapping qualities are then fitted at every site, with the
best-placed reads' share held.

**When the reads do not support a share, it is not used.** The fit is run from a share of 0.001 and
again from 0.25. If the two end more than 1 Phred apart, or if the share would make half the reads or
more another individual's, the read group's row says `floor_not_credible` and holds no number,
the log names the sample and says why, and calling uses the aligner's own mapping quality. The one
half is where the model stops making sense, since it takes the sample's own reads to be the
majority; the 1 Phred is a tolerance of ours. None of the 72 tomato read groups, nor either human,
was refused; the rule is a guard.

## 5. Tomato: 63 accessions, chromosome 1, 0 to 30 Mb, full depth

"Before" is `~/dv-gap-day/tomato-singletons/runs/A/principled.full` (577af825, the same program code
as 5dce7d48); `main` is a08fbea1 from the same place. Counted: SNPs outside STR segments with one
alternative allele, PASS, genotype quality 30 or more. (The report that found the fault,
`tomato_low_depth_singletons_2026-12-25.md`, used a slightly different filter, so its counts differ
by a few in 100.)

**Confident SNP genotypes in the first 6 Mb**, the 18 accessions with a share of 0.01 or more
before:

| accession | largest share, before → fix | het: `main` | before | stop rule | fix | hom: `main` | before | stop rule | fix |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SRS3394598 | 0.50 → 0.003 | 3,622 | 39 | 39 | 3,697 | 2,269 | 1,415 | 1,414 | 2,652 |
| SRS3394594 | 0.39 → 0.003 | 103 | 4 | 4 | 208 | 2,908 | 2,871 | 2,868 | 2,771 |
| SRS3394549 | 0.37 → 0.002 | 112 | 0 | 0 | 219 | 2,107 | 1,998 | 1,995 | 1,813 |
| SRS3394568 | 0.27 → 0.001 | 3,467 | 50 | 50 | 3,573 | 1,716 | 1,783 | 1,782 | 1,671 |
| SRS3394560 | 0.23 → 0.001 | 91 | 9 | 9 | 160 | 2,136 | 2,139 | 2,138 | 2,045 |
| SRS3394597 | 0.21 → 0.001 | 86 | 5 | 5 | 182 | 2,673 | 2,633 | 2,633 | 2,467 |
| SRS3394550 | 0.20 → 0.002 | 131 | 5 | 5 | 240 | 2,182 | 2,163 | 2,158 | 1,971 |
| SRS3394638 | 0.15 → 0.001 | 114 | 39 | 40 | 144 | 4,307 | 4,282 | 4,281 | 4,196 |
| SRS3394561 | 0.12 → 0.001 | 87 | 46 | 46 | 165 | 2,956 | 2,971 | 2,971 | 2,809 |
| SRS3394615 | 0.11 → 0.001 | 404 | 496 | 495 | 583 | 5,730 | 5,556 | 5,553 | 5,559 |
| SRS3394589 | 0.11 → 0.001 | 89 | 32 | 32 | 181 | 2,798 | 2,770 | 2,772 | 2,550 |
| SRS3394576 | 0.11 → 0.003 | 228 | 225 | 234 | 328 | 6,416 | 5,947 | 6,435 | 5,999 |
| SRS3394558 | 0.10 → 0.002 | 130 | 153 | 153 | 218 | 6,189 | 5,954 | 5,954 | 5,966 |
| SRS3394559 | 0.08 → 0.001 | 268 | 318 | 318 | 352 | 7,722 | 7,571 | 7,571 | 7,564 |
| SRS3394563 | 0.08 → 0.001 | 132 | 121 | 121 | 271 | 3,287 | 3,254 | 3,254 | 3,159 |
| SRS3394606 | 0.06 → 0.002 | 349 | 391 | 392 | 457 | 10,198 | 9,961 | 9,961 | 9,944 |
| SRS3394570 | 0.06 → 0.001 | 277 | 341 | 341 | 400 | 6,651 | 6,133 | 6,133 | 6,162 |
| SRS3394571 | 0.02 → 0.0005 | 252 | 289 | 289 | 372 | 13,124 | 11,264 | 11,265 | 11,506 |
| the 18 together | | 9,942 | 2,563 | 2,573 | 11,750 | 85,369 | 80,665 | 81,138 | 80,804 |
| the 22 others of 15 reads or more | | 5,007 | 6,537 | 6,543 | 7,428 | 220,176 | 217,115 | 217,117 | 216,340 |
| the 23 under 15 reads | | 6,398 | 10,165 | 10,175 | 10,539 | 357,945 | 361,130 | 361,116 | 361,148 |

**Are they the same heterozygotes as `main`'s?** Of the 3,756 `main` is sure of in SRS3394598 (here
with positions of several alternatives), the build before gave 50 a confident heterozygote and the
fix gives 3,659. In SRS3394568, 60 and 3,544 of 3,592.

**The three real homozygotes that had lost their records are back:**

| site | accession | reads, reference and alternative | `main` | before | fix |
|---|---|---|---|---|---|
| 1587913 `G>A` | SRS3394594 | 0, 15 | `1/1`, 55 | no record | `1/1`, 42 |
| 4496836 `A>G` | SRS3394594 | 0, 25 | `1/1`, 85 | no record | `1/1`, 78 |
| 2038390 `A>G` | SRS3394598 | 0, 18 | `1/1`, 41 | no record | `1/1`, 71 |

(4496836 was handed over as SRS3394598's; that accession has 16 reference reads there.)

**How much changes in the file:** of 664,317 allele lines before, 286 go and 4,981 come; 46,261 of
41,833,953 genotypes at shared lines differ.

**The fix finds more heterozygotes than `main`**, 76,407 against 67,435 over 30 Mb. Whether the
extra ones are real is not known: there is no truth set, and collapsed copies look alike to both.

**The side effect: confident homozygotes.** `estimate-parameters` also finds the stretches of each
genome that are inbred, and marks a sample `untrustworthy` when they change state too often to be
believed; that sample is then called at one coefficient for the whole genome. With the
heterozygotes gone, ten of these accessions looked like clean inbred lines, at coefficients of 0.95
to 0.98. With them back, those ten are marked `untrustworthy` (SRS3394549, 550, 560, 561, 563,
568, 589, 594, 597 and 638), and so is SRS3394566, which is not among the 18; SRS3394598 goes the
other way; 43 of the 63 samples are
now, against 33. In a stretch believed inbred a homozygote needs fewer reads to be certain, so many
fall under quality 30: in SRS3394549, of the 2,161 homozygotes `main` is sure of, 281 are still
called homozygous but under 30, against 82 before (60 had no record before, 3 now). That the segments
are the cause is read from the pattern: accessions whose segments did not change keep their counts
(SRS3394558, 559, 606, 615), and SRS3394576 moved by 8 in 100 with its segments alone (section 3).
It was not tested by switching them off. **Recommended follow-up:** why a mostly inbred line with
collapsed copies is judged untrustworthy; the scattered false heterozygotes of those copies are the
likely reason.

## 6. Human: 30 reads a position, chromosomes 16, 19, 20, 21 and 22

Errors against each sample's truth set, genotype must match:

| | false SNPs | missed SNPs | false indels | missed indels |
|---|---:|---:|---:|---:|
| **HG002** DeepVariant | 699 | 2,676 | 355 | 871 |
| before | 1,113 | 3,377 | 521 | 1,097 |
| stop rule alone | 1,113 | 3,377 | 522 | 1,097 |
| fix | 1,132 | 3,361 | 525 | 1,096 |
| **HG06807** DeepVariant | 1,918 | 7,088 | 964 | 3,090 |
| before | 2,523 | 8,014 | 1,169 | 3,374 |
| stop rule alone | 2,524 | 8,013 | 1,169 | 3,374 |
| fix | 2,618 | 7,955 | 1,171 | 3,364 |

**The fix lets more low-quality calls through: 95 more false SNPs and 59 fewer missed in HG06807,
19 more and 16 fewer in HG002. It does not separate true from false any worse.** Comparing the two
at the same number of false SNPs, by raising the QUAL cut:

| | false SNPs | missed, before | missed, fix |
|---|---:|---:|---:|
| HG002 | 1,087 | 3,377 | 3,372 |
| HG002 | 760 | 3,779 | 3,767 |
| HG002 | 543 | 4,638 | 4,639 |
| HG002 | 326 | 10,198 | 10,245 |
| HG06807 | 2,502 | 8,014 | 7,996 |
| HG06807 | 1,751 | 8,827 | 8,799 |
| HG06807 | 1,251 | 11,923 | 11,587 |
| HG06807 | 750 | 47,188 | 42,852 |

The reason is the share of another individual's reads that calling assumes: 6.6 in 10,000 → 4.8 in
HG002, 10.4 → 5.0 in HG06807. Weak evidence is discounted a little less.

What changes in the files: HG002, of 475,627 records 15 go and 260 come (31 of them at QUAL 20 or
more), and 14 of the shared ones change genotype, phase aside. HG06807, of 583,797 records 107 go
and 641 come (85 at QUAL 20 or more), and 27 change genotype. QUAL moves in 401,257 and 496,291
records, by 15 and 40 at the median.

## 7. Does it still measure real contamination?

**Real reads.** HG002's chromosome 20 at 30 reads a position with HG06807's reads added, so that
they are 0, 1, 5 and 10 in 100 of the total. HG06807 shows the reference at 0.376 of HG002's
homozygous SNP alternatives (26,154 sites, both truth sets), and one sample alone has to assume a
third, so a perfect answer reads 1.13 times the planted share, plus what clean HG002 shows.

| planted | expected | before | stop rule | fix |
|---:|---:|---:|---:|---:|
| 0 | — | 0.07 in 100 | 0.07 | 0.06 |
| 1 | 1.2 | 1.29 | 1.29 | 1.25 |
| 5 | 5.7 | 5.46 | 5.46 | 5.43 |
| 10 | 11.3 | 11.80 | 11.78 | 10.26 |

SNPs on chromosome 20, false / missed, before → fix: 139 / 467 → 134 / 484 with none added;
113 / 782 → 114 / 785 at 1; 143 / 2,346 → 136 / 2,323 at 5; 333 / 5,636 → 336 / 4,839 at 10.

**Reads moved by hand** (Python copy of the fit; the real sites with some alternative reads turned
into reference reads, the other plant lacking a third of the alleles). Share found, in 100, with 0,
5 and 10 planted. The old fit gives 50 at every level in the first three accessions.

| read group | 0 | 5 | 10 |
|---|---:|---:|---:|
| SRS3394549, first | 0.6 | 5.5 | 9.6 |
| SRS3394568, first | 0.2 | 5.0 | 9.3 |
| SRS3394598, first | 0.3 | 7.4 | 13.9 |
| SRS3394594, first | 0.04 | 3.4 | 6.7 |
| SRS3394599, first | 1.4 | 6.0 | 10.5 |
| SRS3394605, first | 0.7 | 6.1 | 10.8 |
| HG002 | 0.06 | 5.1 | 9.8 |

**Simulated samples** (the unit test): an outbred plant with four collapsed sites for each
heterozygote, an inbred line, a human at 30 and at 200 reads a position; 0, 1, 5 and 10 planted.
The fix finds 0 to 0.0, 1.0 to 1.1, 4.8 to 5.3 and 9.5 to 10.4. The old fit gives 50 for the plant
at every level and 26 to 33 for the inbred line.

## 8. What the fix does not do

**A read group with about 5 reads a position is still not safe in a genome like tomato's.** At 5
reads, one heterozygote in five shows one reference read or none, and passes for a homozygote with a
misplaced read. Keeping a random half of the reads of the tomato sites (Python copy):

| read group, reads at its median site | all reads | half | a quarter |
|---|---:|---:|---:|
| SRS3394549, first (7) | 0.003 | 0.038 | 0.114 |
| SRS3394560, first (10) | 0.0002 | 0.007 | 0.069 |
| SRS3394598, first (10) | 0.002 | 0.309 | 0.272 |
| SRS3394598, second (18) | 0.003 | 0.005 | 0.289 |
| SRS3394599, first (11) | 0.005 | 0.004 | 0.003 |
| HG002 (30) | 0.0002 | 0.0004 | 0.0005 |

The 0.3 values are refused by the rule of section 4; 0.04 to 0.1 are not. A sample needs 15 reads
a position to take this path, but that is the sample's depth: one sequenced over four lanes, each
its own read group, can have 4 in each. The repair is to judge a site's genotype from all of the
sample's reads. The psp keeps these sites one read group at a time without their positions, so it
needs a change of the census format. **Recommended as the next step on this subject, not done.**

**Not measured:** a whole genome; samples over 30 reads a position on real data; other plants; a
tomato mixed with another tomato's real reads; indels and STR segments in tomato; which of tomato's
recovered heterozygotes are real, since there is no truth set for it.

## 9. Tests

`collapsed_repeats_do_not_turn_heterozygotes_into_misplaced_reads` simulates a plant at 8 reads a
position with no misplaced read. On the old code its share is 0.200 and its foreign share is the cap,
0.5; now it is 0.0005 (both run). Others hold the shares found with contamination planted, that the
share is read where every read has the top mapping quality, when a share is refused, that a refused
one is neither written nor lent to the sample's other read groups, and that a parameters file
holding both the refusal and a number is rejected. `cargo test --lib --tests`: 6,178 passed, 0 failed, 16 ignored.

## 10. Where things are

The fix was measured with the binary of b31925a8; the commits after it change tests, comments and
documents only. Scripts, runs and binaries: rick `~/dv-gap-day/floor-hets/` (`scripts/`, `runs/`, `an/`, `bin/`).
The psp files and mixed BAMs (48 GB) were deleted after the runs; `an/deleted_files.txt` lists them
and `scripts/` remakes them. 1.9 GB is left.
