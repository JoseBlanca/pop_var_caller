# One sample spread over several read groups loses true heterozygotes (2027-01-02)

Item 2.2c of the [cleanup plan](../../cleanup_plan_2027-01.md); defect 1 of
[the open findings](open_findings_2027-01.md). pvc at cdc6c0c7. Nothing was fixed. The scripts and the
experimental patch are in
[`sample_over_several_read_groups_2027-01-02/`](sample_over_several_read_groups_2027-01-02/).

## Answer

**Yes. The same reads of HG002 give fewer true heterozygotes when they are spread over several read
groups, and with few reads in each group the loss is severe.** It is a defect, and there are two causes.

1. **With fitted parameters**, `estimate-parameters` overestimates how many reads are foreign. It
   drops, for each read group, the heterozygous sites where that read group happened to show only the
   reference. The sites it keeps look like homozygotes with misplaced reads. At 17.5 reads a position
   in 8 read groups, 2,874 of the 4,089 true heterozygous SNPs called from one read group are lost.
2. **With or without fitted parameters**, calling judges whether the reads of the minority allele map
   badly separately in each read group. This costs 0 to 4 true heterozygous SNPs of about 4,100 in
   HG002, and 1 to 5 in 100 of the heterozygous SNPs of the tomato. Which of the tomato's are real is not known.

**How much is lost depends on the reads in each read group, not on the number of groups.** With 75
reads in each there is no loss. With 7 to 15, it is 3 to 14 heterozygous SNPs of about 4,100. With 4, it is 138 to 208.

## 1. The test

**Data.** HG002 (novoalign) over 1,000 GIAB intervals, 5.08 Mb, against the GIAB v4.2.1 truth: 4,168
heterozygous SNPs, 701 heterozygous indels. Tomato SRS3394685 (run SRR7279540), the deepest usable accession of
`tomato1`, over 8 Mb. It is an inbred line: about 1,600 heterozygous SNPs for 28,000 homozygous.
It has no truth set.

**The deal.** A hash of the read name and a seed assigns each pair to one of 2, 4 or 8 read groups of
the same sample and library (`deal.py`). Only the read-group tag and the `@RG` lines change. The four-group deal was made
twice, with two seeds. Lower depths are random subsets of the pairs, the same subset for every
deal. Measured depths: HG002 298, 29.1, 17.5 and 9.7 reads a position; tomato 28.6, 16.7 and 9.3.

**The runs.** `generate-psps`, then `call-from-psps --defaults`; and `estimate-parameters`, then
`call-from-psps --parameters`. HG002 ran with `--call-satellites`, as in the benchmark suite. HG002 was scored
with `vcfeval`; the genotype must match.

**Not run:** HG002 at 298 reads with 2 or 8 groups or the second seed. Four groups of 75 reads showed no loss,
and each run took over 8 minutes, so I stopped there.

## 2. HG002 against the truth (measured)

Each cell gives the true variants called with the right genotype, and in brackets those lost and gained
against one read group. 4a and 4b are the two seeds.

**Fitted parameters**

| depth | groups | reads in each | het SNPs, of 4,168 | het indels, of 701 | hom SNPs, of 2,680 | false SNPs |
|---:|---:|---:|---:|---:|---:|---:|
| 298 | 1 | 298 | 4,134 | 698 | 2,667 | 9 |
| | 4a | 75 | 4,135 (−0 +1) | 698 | 2,666 (−1) | 10 |
| 29.1 | 1 | 29 | 4,130 | 687 | 2,649 | 25 |
| | 2 | 15 | 4,127 (−3) | 686 (−1) | 2,649 | 24 |
| | 4a | 7.3 | 4,121 (−9) | 686 (−1) | 2,649 | 21 |
| | 4b | 7.3 | 4,127 (−3) | 686 (−1) | 2,650 (+1) | 21 |
| | 8 | 3.6 | **3,922 (−208)** | 674 (−13) | 2,652 (+3) | 8 |
| 17.5 | 1 | 17.5 | 4,089 | 663 | 2,649 | 30 |
| | 2 | 8.7 | 4,075 (−14) | 663 | 2,649 | 28 |
| | 4a | 4.4 | **3,913 (−176)** | 652 (−11) | 2,649 | 24 (−14 +8) |
| | 4b | 4.4 | **3,951 (−138)** | 654 (−9) | 2,649 | 24 (−12 +6) |
| | 8 | 2.2 | **1,215 (−2,874)** | 471 (−192) | 2,624 (−25) | 263 (−24 +257) |
| 9.7 | 1 | 9.7 | 3,759 | 556 | 2,631 | 97 |
| | 4a | 2.4 | 3,757 (−2) | 556 | 2,631 | 93 |
| | 4b | 2.4 | 3,757 (−2) | 555 (−1) | 2,631 | 96 |
| | 8 | 1.2 | 3,756 (−3) | 555 (−1) | 2,631 | 91 |

At 9.7 reads the sample is under the 15 that this fit requires, so it is not made and the large loss is absent.

**`--defaults`**: no true heterozygous indel and no true homozygote changes at any depth. Heterozygous SNPs lost (none gained), and
false SNPs:

| depth | 1 group | 2 | 4a | 4b | 8 |
|---:|---|---|---|---|---|
| 298 | 4,138; 11 false | not run | −0; 11 | not run | not run |
| 29.1 | 4,132; 23 false | −0; 23 | −1; 22 | −1; 21 | −2; 22 |
| 17.5 | 4,090; 33 false | −2; 31 | −3; 29 | −4; 31 | −3; 29 |
| 9.7 | 3,763; 95 false | −1; 97 | −2; 91 | −2; 94 | −2; 89 |

**Genotypes that differ.** SNPs outside STRs, 17.5 reads, fitted, one group against 4a: of 4,052
written `0/1`, 181 have no record and 8 become `1/1`; no other genotype changes. With 8 groups it is
2,636 and 257, and 29 of the `1/1` have no record. No run wrote a `./.` in place of a genotype. STR heterozygotes change
by at most 4 in any HG002 run: 533 against 534 here.

**The calls that survive are weaker too.** Median change in heterozygous SNPs that both runs call, fitted
parameters. The `PL` is that of the second most likely genotype:

| | `PL` | `QUAL` |
|---|---:|---:|
| 29.1 reads, 4a / 4b | −49 / −30 | −56 / −34 |
| 29.1 reads, 8 groups | −242 | −276 |
| 17.5 reads, 4a / 4b | −87 / −84 | −104 / −100 |
| 17.5 reads, 8 groups | −192 | −266 |
| `--defaults`, 29.1, 17.5 and 9.7 reads | 0 to −1 | 0 to −0.8 |

**Chance or systematic?** Both seeds lose, and neither gains, true heterozygotes at 29.1, 17.5 and 9.7 reads.
Between the two seeds at 17.5 reads the totals differ by 38; against one group they fall by 138 and 176.

## 3. Tomato (measured; no truth)

Heterozygous SNPs written:

| | 1 group | 2 | 4a | 4b | 8 |
|---|---:|---:|---:|---:|---:|
| 28.6 reads, `--defaults` | 2,122 | 2,112 | 2,095 | 2,064 | 2,066 |
| 16.7 reads, `--defaults` | 2,721 | 2,634 | 2,607 | 2,614 | 2,574 |
| 9.3 reads, `--defaults` | 2,978 | 2,907 | 2,887 | 2,887 | 2,875 |
| 28.6 reads, fitted | 1,590 | 1,532 | 1,503 | 1,470 | 1,487 |
| 16.7 reads, fitted | 1,869 | 1,829 | 1,924 | 1,901 | 1,622 |
| 9.3 reads, fitted | 2,829 | 2,756 | 2,731 | 2,738 | 2,729 |

- **What they become**, 28.6 reads, fitted, 4a: of the 1,590, 94 have no record and 30 become `1/1`;
  31 appear where there was no record and 6 were `1/1`. Indels: 205 to 198 heterozygotes. STRs: 130 in both.
- **Homozygotes barely move**: about 20 of the 28,000 homozygous SNPs in that comparison.
- **Many of these heterozygotes are probably false.** The losses I looked at cluster within a few kilobases, as
  in copies that the reference collapses. So these numbers show that the call
  depends on the read-group tags, not that true variants are lost.
- **Part of the loss is indirect.** With `--defaults` at 28.6 reads (4a), 31 of the 50 lost SNPs and indels
  lose their own evidence. The final filter removes 19, 17 of them by the rule `foreignDiff`, whose answer
  depends on which neighbouring variants were called.

## 4. Cause 1: the foreign share, with fitted parameters

**What the code does.** For a sample of 15 reads a position or more, `estimate-parameters` learns for
each read group how often its best-placed reads show the reference where the sample is homozygous for
the alternative (the *floor*). Three times the floor, in a single sample, is the read group's *foreign
share*: the fraction of its reads taken to come from another individual.

1. The sample's total depth opens this path (`src/run/psp_caller.rs:329`).
2. `generate-psps` chooses the sites from all the sample's reads (`src/run/misplacement_sites.rs:137`), but keeps
   each read group's reads apart, without the position (the loop at line 81).
3. `estimate-parameters` drops a site unless **that read group's reads alone** carry half a copy of the
   alternative or more (`src/cli/estimate_parameters/misplacement.rs:180`; added in 3774f26c). The module says so
   itself (`src/calling/census_site_copies.rs:47-51`).
4. The fit then decides each site's genotype from the same few reads (line 193).

At a heterozygote with 2 reads in a read group, a quarter of the time both show the reference, half the time one does, and a quarter
of the time none. Step 3 removes the first kind. What is left has too many alternative reads for a
heterozygote, and fits better as a homozygote with a misplaced read.

**Measured floors**, in reads per 10,000:

| reads in the group | HG002 floor | foreign share |
|---:|---:|---:|
| 29 and 17.5 (one group) | 1.3 and 2.7 | 0.04 and 0.08% |
| 15 | 1.4 to 2.2 | under 0.1% |
| 8.7 | 4.6 to 7.3 | 0.1 to 0.2% |
| 7.3 | 0 to 22 | 0 to 0.7% |
| 4.4 | 29 to 86 | 0.9 to 2.6% |
| 3.6 | 120 to 240 | 4 to 7% |
| 2.2 | 720 to 980 | 22 to 29% |

The guard that rejects a floor that is not credible let all of these through.

**Tests of the cause**, at 17.5 reads:

| change | 4a: het SNPs lost | 8 groups: lost |
|---|---:|---:|
| none | 176 | 2,874 |
| every group gets the floor and foreign share fitted on one group | **0** | **0** |
| every group gets the other misplacement numbers of that fit, keeping its own floor | 176 | 2,873 |

- **Step 3 is what raises the floor.** With that test switched off, the floors in 4 and 8 groups fall from
  29–86 and 720–980 to 0.001, the lower bound of the fit. That is not a fix: a floor of zero would hide
  contamination, and the test exists to remove sites that are sequencing errors.
- **Correction to what was believed.** The open findings and `read_stray.md` §3.3 (lines 452-460) tie the
  fault to genomes full of collapsed repeats, and say HG002 stays at 0.0005 or less at a quarter of its reads.
  In the program HG002 reaches 0.0086 at 4.4 reads and 0.098 at 2.2. The earlier figure came from a Python
  copy of the fit that thinned the reads. I infer that it did not repeat step 3 on the thinned reads; I did
  not check that script.

**In the tomato two errors oppose each other.** At 28.6 reads and 4 groups (4a) the floor comes out *lower* than in
one group (2.0 to 3.1 against 8.2 in 10,000), which adds heterozygotes. The misplaced shares of reads of low mapping
quality come out higher, which removes them. Giving back only the first gives
1,435 heterozygous SNPs, only the second 1,656, both 1,560; one group gives 1,590.

## 5. Cause 2: the mapping-quality comparison, mostly with `--defaults`

**What the code does.** Where the reads of the minority allele map much worse than those of the main
allele, calling takes them as possibly from another copy and discounts them
(`src/calling/likelihood/mapping_contrast.rs`). The main allele's mapping quality is averaged over the
sample's read groups (line 118). **The minority allele's is averaged within each read group** (lines
165-169). The discount grows much faster than the gap in mapping quality, so splitting the reads leaves one group with only the worst-mapped read, and
that read is nearly ignored.

It is not used for a read group whose misplacement numbers were fitted. It acts with `--defaults`, and with
fitted parameters under 15 reads a position.

**Test of the cause.** With the minority allele averaged over the sample's read groups, as the main allele is
(`--defaults`):

| | today: lost, gained | averaged over the sample |
|---|---|---|
| HG002 17.5 reads, true het SNPs, 2 / 4a / 4b / 8 groups | −2 / −3 / −4 / −3 | 0 / 0 / 0 / 0 |
| HG002 29.1 reads, 4a / 4b / 8 | −1 / −1 / −2 | 0 / 0 / 0 |
| tomato 9.3 reads, het SNPs written, 4a / 4b | 2,887 / 2,887 | 2,966 / 2,983 (one group: 2,978) |
| tomato 16.7 reads, 4a / 4b / 8 | 2,607 / 2,614 / 2,574 | 2,703 / 2,706 / 2,722 (one group: 2,721) |
| tomato 28.6 reads, 4a / 4b / 8 | 2,095 / 2,064 / 2,066 | 2,120 / 2,121 / 2,120 (one group: 2,122) |

What remains, up to about 30 tomato SNPs lost and as many gained, has no main direction. I did not trace it.
**Base-quality recalibration is not behind it**: with one table for the whole sample, the fitted tomato run (28.6 reads, 4a) gives 1,571
heterozygous SNPs against 1,572 without.

## 6. Three sites, read by read

**chr2:793294 `A>G`, HG002 at 17.5 reads, fitted. True heterozygote, lost in 4 groups.** 16 reads, all of mapping
quality 70:

| read group | reference reads | alternative reads | foreign share |
|---|---:|---:|---:|
| 1 | 1 | 4 | 2.5% |
| 2 | 2 | 3 | 0.9% |
| 3 | 2 | 1 | 1.7% |
| 4 | 3 | 0 | 2.6% |

Natural log of the probability of the reads, from `--explain-loci`:

| | `0/0` | `0/1` | `1/1` | QUAL before penalties | strand penalty | result |
|---|---:|---:|---:|---:|---:|---|
| one group | −63.7 | −11.1 | −58.6 | 198.5 | 107.6 | `0/1`, QUAL 90.9 |
| 4 groups | −41.7 | −11.1 | −35.4 | 103.0 | takes it to 0 | no record |
| 8 groups | −20.3 | −11.2 | −15.6 | 10.2 | takes it to 0 | no record |

The heterozygote explains the reads equally well in all three. What changes is how surprising 8 reference reads are in a
homozygote. With one group each costs about 7.3 units; with 2% of foreign reads, about 4.4.

**chr2:801474 `T>C`, HG002 at 17.5 reads, `--defaults`. True heterozygote, lost in 4b.** The 6 reference reads
have a mean mapping quality of 67. The 3 alternative reads have 70, 31 and 27, each in a different read group.

- One group: their mean is 43. I compute a chance of about 0.0004 that they belong elsewhere: `0/1`, `GQ` 41.
- 4 groups: judged one by one, the chance is 0 for the first, about 0.17 for the second and about 0.7 for the
  third. `0/0` goes from −22.7 to −12.2, and pvc calls `0/0` with `GQ` 3.6: no record.

**SL4.0ch08:30930489 `T>C`, tomato at 28.6 reads, `--defaults`. Lost in 4a without any change in its own evidence.**
24 reference and 8 alternative reads; the likelihoods move by under 0.2 and QUAL from 121.5 to 121.2. The filter
`foreignDiff` removes it. That rule looks for differences shared by the variant reads where no variant is
called. The neighbour at 30930384 (20 and 4 reads) has no record in 4a, and the same rule removes those at
30930404, 30930432 and 30930459. I infer that losing the first set off the others; I did not trace the rule.

## 7. Defect or sound consequence?

**Both are defects.** Fitting each read group separately is sound: lanes do differ. But the genotype of a site
belongs to the sample, and both steps judge it, or its reads, from one lane. In cause 1 that biases the number, always towards
losing heterozygotes in HG002; it is not only noise. In cause 2 the two alleles are averaged in
different ways. `read_stray.md` line 121 already says that a site's genotype should come from the sample's other read groups when they are deep.

## 8. Proposed fixes (both change calls: the owner decides)

**A. Mapping-quality comparison: average the minority allele over the sample's read groups.** About ten lines in
`fill_mismapped_shares`; the patch has a version. It changes no psp and no run where each
sample has one read group. Effect measured in section 5. **Recommended now.**

**B. Foreign share: judge each site from all the sample's reads**, in the test of step 3 and in the fit's choice of
genotype, and still count each read group's own misplaced reads. The psp must keep, for each read
group's site, the sample's other reads there. That needs a new psp version, so stored psps would
have to be written again. **Recommended, together with any other pending change of the psp.**

A rough prototype gives every read group all the sample's reads, and includes fix A:

| fitted parameters | today | prototype | one group |
|---|---:|---:|---:|
| HG002 17.5 reads, 8 groups, true het SNPs | 1,215 | 4,085 | 4,089 |
| HG002 17.5 reads, 4a / 4b | 3,913 / 3,951 | 4,085 / 4,084 | 4,089 |
| HG002 29.1 reads, 8 groups | 3,922 | 4,127 | 4,130 |
| HG002 29.1 reads, 4a / 4b | 4,121 / 4,127 | 4,126 / 4,125 | 4,130 |
| tomato 28.6 reads, het SNPs written, 4a / 4b / 8 | 1,503 / 1,470 / 1,487 | 1,572 / 1,560 / 1,586 | 1,590 |
| tomato 16.7 reads, 4a / 4b / 8 | 1,924 / 1,901 / 1,622 | 1,848 / 1,846 / 1,857 | 1,869 |

It still loses 4 or 5 true heterozygotes. I infer that this is the prototype's fault: it counts the same reads once
for each read group, so classes with too few reads pass the minimum of 100 and get a number. With the
floor of one group and nothing else changed, the loss at 17.5 reads is 0 (section 4).

**C. Until B is built: give no fitted foreign share to a read group with fewer than 15 reads a position of its own.**
Such a read group would be treated as one whose floor is not credible. It needs no new psp. Emulated by editing the
parameters files, with fix A, true heterozygous SNPs:

| | today | C with A | one group |
|---|---:|---:|---:|
| 17.5 reads, 2 / 4a / 4b / 8 groups | 4,075 / 3,913 / 3,951 / 1,215 | 4,089 in all four (5 lost, 5 gained) | 4,089 |
| 29.1 reads, 4a / 4b / 8 | 4,121 / 4,127 / 3,922 | 4,132 in all three (1 lost, 3 gained) | 4,130 |

**Its cost:** such a sample also loses the fitted numbers for reads of low mapping quality. In the tomato at 28.6 reads,
4 groups, heterozygous SNPs rise from 1,503 to 2,022, near the 2,122 of `--defaults`; many are
probably false. And contamination would not be measured in those samples. I recommend C only if B has to wait,
since today's loss gives no warning.

## 9. Not covered

- **A cohort.** Every run had one sample. From the code, a deep sample's floor is fitted from its own reads in a
  cohort too, so I expect the same loss. Samples under 15 reads take another path, not tested.
- **Real lanes**, which differ in quality and insert size. Here the groups are random parts of one library.
- **`--max-depth`** (1,000) applies to each read group, so a sample in several groups can keep a pile-up that one
  group would drop. Read from the option's help, not measured.
- Whether the tomato heterozygotes lost are real.
