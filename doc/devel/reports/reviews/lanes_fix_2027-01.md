# A sample spread over several read groups: the fixes, measured

*2027-01-02, branch `lanes-fix`, from `read-own-chance` (f4cf8a6a7). It builds fixes A and B of
[`sample_over_several_read_groups_2027-01-02.md`](sample_over_several_read_groups_2027-01-02.md) §8.
"Before" is f4cf8a6a7 and "after" is fb7c95b39. Scripts: [`lanes_fix_2027-01/`](lanes_fix_2027-01/).*

## 1. The result

**The same reads now give nearly the same calls in one read group or in many.** HG002 at 17.5 reads a
position, called with fitted parameters, has 4,089 true heterozygous SNPs in one read group.

| read groups | before | after |
|---|---:|---:|
| 8, dealt at random | 1,215 | 4,084 |
| 24, its real lanes | 898 | 4,088 |
| 12, its real flow cells | 375 | 4,087 |

- **False SNPs**: 30 in one read group; 30 to 35 after, in any of the splits. Before: up to 387.
- **One read group**: parameters and calls are unchanged, in every sample and cohort tested.
- **Contamination is still found**, in every read group or in one alone.
- **All psps must be made again.** This uses the unreleased format 1.9, so it is not a second change.
- **No decision is needed to merge.** Section 8 lists what remains open.

**The loss was worse on real lanes than the first report found on random ones**, because HG002's reads
come from 24 lanes. A BAM with one read group a lane would have lost more than seven in ten true
heterozygous SNPs, at 17.5 or 29.1 reads, with no warning.

## 2. What was built

Terms used below:

- **Floor**: how often a read group's best-mapped reads show the reference where the sample is
  homozygous for the alternative.
- **Foreign share**: the share of a read group's reads taken to come from another individual. It is read off the floor:
  three times it in a sample called alone.
- **Read class**: a band of mapping quality plus where the read's mate lies.

**A. Calling: the mapping-quality comparison** (61eb5ef7a). Where the reads of the minority allele map
worse than those of the main allele, calling discounts them. Both alleles are now averaged over all the
sample's read groups (`fill_mismapped_shares`, `src/calling/likelihood/mapping_contrast.rs`). The
minority allele was averaged in each read group alone.

**B. `estimate-parameters`: one genotype a site** (1bef424d4). All the sample's reads decide whether it
carries the alternative at a site, and which genotype it has. Each read group then counts only its own
misplaced reads, and keeps its own rates (`fit_own_reads`,
`src/parameter_estimation/misplacement_table.rs`). No read is counted twice. The psp keeps one set of
sites for the sample, and for each read group its reads at those sites.

**Two more changes were needed**, because after A and B the tomato *gained* heterozygotes as the read
groups grew in number: 278 more in 8 read groups than in one, at 16.7 reads (fb7c95b39).

- **Base errors.** The fit used the mean base error of a read group's reads at a site. A read alone in
  its read group has its own error, so a low-quality misread explained itself and the floor fell, from 6.4 in 10,000 to
  between 0.8 and 3.1. The reads of a class at a site now share the sample's mean.
- **Classes with few reads.** A class with under 100 reads borrowed the rate of all its read group's
  reads of that mapping quality, wherever their mates lay. But reads whose mate lies elsewhere are
  misplaced far more often: 17 in 100 against 2, in this tomato at mapping quality 20 to 29. A class
  now borrows first from the same class in the sample's other read groups.

**Samples under 15 reads a position, in a cohort** (26182549f). These learn from sites whose genotype the other
samples settle. A site is left out when too many reads disagree with that genotype. All the sample's
reads now decide this, not each read group's. It changed the number of sites kept (31 to 29 in one read group of
HG003) and **no call in any cohort measured**. It is kept so that one rule holds everywhere.

## 3. HG002 against the truth

1,000 GIAB intervals, 5.08 Mb, `vcfeval`, genotype must match: 4,168 heterozygous SNPs, 701
heterozygous indels. In brackets, lost and gained against one read group. 4a and 4b are two random
deals. "A" is fix A alone.

**Fitted parameters**

| depth | read groups | het SNPs before | A | after | het indels before | after | false SNPs before | after |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 29.1 | 1 | 4,130 | 4,130 | 4,130 | 687 | 687 | 25 | 25 |
| | 4a | 4,121 (−9) | 4,121 | 4,130 (0) | 686 | 686 | 21 | 28 (−1 +4) |
| | 8 | 3,922 (−208) | 3,922 | 4,131 (+1) | 674 | 687 | 8 | 25 (−2 +2) |
| | 12 flow cells | 3,079 (−1,051) | | 4,131 (−1 +2) | 622 | 686 | 73 | 26 (−1 +2) |
| | 24 lanes | 1,164 (−2,966) | | 4,133 (+3) | 484 | 686 | 446 | 26 (+1) |
| 17.5 | 1 | 4,089 | 4,089 | 4,089 | 663 | 663 | 30 | 30 |
| | 2 | 4,075 (−14) | 4,075 | 4,090 (+1) | 663 | 663 | 28 | 30 |
| | 4a | 3,913 (−176) | 3,913 | 4,090 (+1) | 652 | 663 | 24 | 30 |
| | 4b | 3,951 (−138) | 3,951 | 4,088 (−3 +2) | 654 | 662 | 24 | 31 (−1 +2) |
| | 8 | 1,215 (−2,874) | 1,215 | 4,084 (−7 +2) | 471 | 664 | 263 | 35 (+5) |
| | 12 flow cells | 375 (−3,714) | | 4,087 (−3 +1) | 409 | 664 | 387 | 35 (−1 +6) |
| | 24 lanes | 898 (−3,191) | | 4,088 (−3 +2) | 442 | 664 | 307 | 33 (−2 +5) |
| | 96 | 2,899 (−1,190) | | 4,088 (−3 +2) | 580 | 664 | 69 | 34 (−2 +6) |
| 9.7 | 1 | 3,759 | 3,759 | 3,759 | 556 | 556 | 97 | 97 |
| | 4a | 3,757 (−2) | 3,759 (0) | 3,759 (0) | 556 | 556 | 93 | 93 |
| | 8 | 3,756 (−3) | 3,758 (−1) | 3,758 (−1) | 555 | 555 | 91 | 91 |

True homozygotes change by at most 1 in 2,680 SNPs, and none of the 426 indels, after the fix. At 9.7
reads the sample is under the 15 this fit needs, so only A acts.

**`--defaults`**: only A acts, and the later builds give the same records as A. At every depth and
split it recovers all the lost true heterozygous SNPs (1 to 4 before, 0 after). False SNPs are within
1 of one read group at 29.1 and 17.5 reads (up to 2 fewer with lanes and with 96), and 4 to 6 fewer at 9.7.

**What remains is chance.** In 8 read groups at 17.5 reads, about one misplaced read per read group sets each
floor, so the floors scatter from 0 to 7 in 10,000. Their mean is 2.5, and one read group gives 2.7.
I tried pulling each floor toward the sample's mean, by editing the parameters files. With 8 read
groups the loss fell from 7 to between 0 and 5; with the 24 lanes it stayed at 2 to 4. It would also
spread one contaminated lane's floor over the clean ones. I did not build it.

## 4. Tomato SRS3394685

No truth set. Heterozygous SNPs written over 8 Mb, where many are probably false. The aim is the
number of one read group.

| depth | | 1 | 2 | 4a | 4b | 8 |
|---:|---|---:|---:|---:|---:|---:|
| 28.6, fitted | before | 1,590 | 1,532 | 1,503 | 1,470 | 1,487 |
| | A and B only | 1,590 | 1,621 | 1,653 | 1,653 | 1,704 |
| | after | 1,590 | 1,573 | 1,566 | 1,569 | 1,595 |
| 16.7, fitted | before | 1,869 | | 1,924 | | 1,622 |
| | A and B only | 1,869 | | 1,988 | | 2,147 |
| | after | 1,869 | | 1,838 | | 1,903 |
| 28.6, `--defaults` | before | 2,122 | 2,112 | 2,095 | 2,064 | 2,066 |
| | after | 2,122 | 2,123 | 2,120 | 2,121 | 2,120 |
| 16.7, `--defaults` | before | 2,721 | | 2,607 | | 2,574 |
| | after | 2,721 | | 2,703 | | 2,722 |
| 9.3, `--defaults` | before | 2,978 | | 2,887 | | 2,875 |
| | after | 2,978 | | 2,966 | | 2,970 |

With fitted parameters, individual sites still move. With 8 read groups at 16.7 reads, 81 heterozygotes appear
and 46 vanish of 1,869.

## 5. Cohorts

**The GIAB trio**, 100 intervals, called together. True heterozygous variants with fitted parameters,
and false calls:

| 17.5 reads a position | sample | 1 read group | before | after |
|---|---|---:|---:|---:|
| HG002 in 8, parents in 1 | HG002 | 333; 1 false | 331; 3 | 332; 1 |
| HG002 in its real lanes | HG002 | 333; 1 | 323; 8 | 333; 2 |
| all three in 8 | HG002 | 333; 1 | 330; 2 | 332; 1 |
| | HG003 | 294; 2 | 290; 0 | 295; 3 |
| | HG004 | 334; 1 | **253; 20** | 334; 1 |

- Spreading HG002 alone changed nothing in its parents, before or after.
- At 9.7 reads the splits lost at most 1 true heterozygote before, and none after.
- HG002 loses fewer here than alone, but HG004 loses a quarter.

**Ten tomatoes, four of them sequenced twice**: SRS3394641, SRS3394687, SRS3394688 and
SRS3394712, each run its own read group. Heterozygous SNPs, one read group against two:

| | 1 read group | before | after |
|---|---:|---:|---:|
| SRS3394641, `--defaults` | 5,764 | 5,745 | 5,754 |
| SRS3394641, fitted | 4,584 | 4,572 | 4,578 |
| SRS3394687, fitted | 224 | 232 | 232 |
| SRS3394688, fitted | 189 | 196 | 187 |
| SRS3394712, fitted | 224 | 224 | 224 |

With only two read groups the loss was already small.

## 6. Contamination, mixtures and other checks

**Mixtures.** I replaced 5 or 10 in 100 read pairs of one sample with another's, in every read group or in
one. Estimated foreign share, in %:

| | 1 read group | all read groups | only the second: in it | in the others |
|---|---:|---:|---:|---:|
| tomato, 4 groups, 5% | 11 | 11 to 12 | 11 | 0.1 to 0.2 |
| tomato, 4 groups, 10% | 22 | 21 to 22 | 22 | 0.1 to 0.2 |
| HG002 with HG004, 8 groups, 10% | 4.3 | 0.7 to 5.7 | 5.8 | 0 to 0.75 |

- **The estimate in the contaminated read group agrees with that of one read group.** Before, the HG002 mixture in one
  of 8 read groups gave 20 to 47% in the clean ones and no usable floor in another.
- The share is about twice the truth in the tomato and half of it in HG002 and HG004, who are child and
  mother. One read group gives the same, so this is not new: a lone sample assumes how often the other
  individual shows the reference.
- HG002's test holds few reads (100 intervals), hence its spread.

**A read group that belongs to another plant is now marked.** I joined, by mistake at first, runs of
SRS3394687 and SRS3394638 as one sample. They disagree at 712 of 3,891 SNPs where both are homozygous; the
real pairs disagree at none. Before, each run agreed with itself and got a low floor. Now the first is
marked `floor_not_credible` in the parameters file and the log. It is not taken out: the
sample has 1,774 heterozygous SNPs (build before the last change) where the right pair has 232.

**Read groups with very few reads.** One with under 100 usable reads gets no floor, as before. With 24
read groups of 0.2% of HG002's reads beside a large one, 1 true heterozygote of 4,089 is lost. Giving
them the sample's floor was tried before the last change, when 3 were lost; 3 were still lost. I kept the present rule.

**One read group gives the same as before.** HG002 at 29.1 and 17.5 reads and the tomato at 28.6 and 16.7
have identical records, and identical parameters but for the digest of the psps. So do the trio
at both depths and the ten tomatoes (102,038 records). At 9.7 and 9.3 reads the identity was checked on the build
without the last change, which does not reach a lone sample under 15 reads.

**One file or several.** HG002 in 8 files of one read group each gives the same records and parameters
as in one file of 8.

**Tests.** The whole suite passes (6,154 library tests, and the integration tests); `clippy` gives no new warning. Each fix has
a test that fails without it. Six recorded checksums of whole runs moved: one read group of the test
sample keeps a site it lost (`sites` from 0 to 1). No record changed. `scripts/code_quality_oracle.sh` was not run.

## 7. Cost

| | psp size | instructions, `generate-psps` | `estimate-parameters` | calling |
|---|---:|---:|---:|---:|
| one read group | −0.1 to −0.6% | 0 to +0.2% | 0 to +0.1% | 0 to +1% |
| 8 or 24 read groups | −0.2 to −0.8% | −0.4 to 0% | −2.1 to +5.1% | 0 to +1% |

HG002 at 29.1 and 17.5 reads, tomato at 28.6 and 16.7. Peak memory stays within the spread between runs. In the ten-tomato cohort `estimate-parameters`
took 135 s against 144 to 148. Seconds were taken while other programs ran, and at 2 threads for some runs and 4 for others, so I do not compare them further. No inner
loop of calling was made longer, except that A averages over the read groups of a sample once for each minority allele.

**`estimate-parameters` is very slow for a sample in hundreds of read groups**, before and after. HG002 at 17.5 reads:

| read groups | fitted numbers | passes, first start | time of a pass that also collects the slopes' products |
|---:|---:|---:|---:|
| 1 | 11 | 21 | 0.25 s |
| 24 | 57 | 20 | 0.55 s |
| 96 | 201 | 22 | 3.0 s |
| 400 | 809 | 117 | 42 s |

- **Why.** The SNP/indel fit has two numbers for each read group and nine for the rest. At each position it adds the
  product of every pair of them (`InformationSums::add_position`,
  `src/parameter_estimation/joint/fit/information.rs`), although only a few read groups have a read
  there. So the cost of such a pass grows with the square of the read groups. With 400, most passes
  are of this kind and more are needed.
- **It is not from these fixes.** They do not touch that code, and with 96 read groups both builds take
  12.83 million million instructions. The run with 400 was stopped after 1 h 47 min, in its second of three starts.

## 8. Open

- **The square growth above** matters only for a sample in about 100 read groups or more. Skipping the read
  groups without reads at a position should remove most of it. Not built.
- **Per-lane floors scatter** when each rests on a few misplaced reads (section 3).
- **Not measured:**
  - HG002 at 298 reads;
  - the second random deal and the split in two, except for HG002 at 17.5 reads and the tomato at
    28.6: dropped to save time;
  - a cohort of more than ten samples;
  - lanes of very different quality. The real lanes here are HG002's, recovered from the read names,
    and the tomato's repeated runs. No alignment file on this computer declares several read groups.

**Proposed wording for `doc/user/error_sources.md`**, which I did not change, in the section on misplaced reads and contamination:

> A sample may be split over several read groups, one a lane for instance. pvc decides its genotypes
> from all its reads, and estimates each read group's error rates from its own reads. Where a read
> group does not agree with the rest of its sample, its row in the parameters file says
> `floor_not_credible` and the log names it: check that it belongs to that sample.
