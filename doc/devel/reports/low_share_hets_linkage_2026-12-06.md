# Do the reads of a low-share variant follow one haplotype? HG002, four chromosomes, 30x (2026-12-06)

*Analysis only; no change to pvc. It tests one hypothesis raised by
[`dv_gap_snp_breakdown_2026-12-05.md`](dv_gap_snp_breakdown_2026-12-05.md) (§1, §4.2, §5 C). pvc is
main plus fix A (`tmp/bin/pvc_fixA`), run with `--defaults --call-satellites --min-site-quality 0
--hidden-dup-tag`. All figures are one sample, HG002, at 30x, on chromosomes 19, 20, 21 and 22. §6
estimates how the information falls at 10x and 3x by thinning the reads; nothing here was measured in
a cohort.*

## 1. Answer

**The hypothesis is right about true variants and too weak to rescue them.**

- **True low-share heterozygotes follow one haplotype.** Take every true one pvc misses where two or
  more of its variant read pairs also cover a confident heterozygous neighbour: 155 sites. At all 155,
  the variant read pairs show the same allele at that neighbour. At 138 of them, no read pair that
  shows the reference base at the candidate carries that neighbour allele either. The variant sits on
  one chromosome copy, and the low share comes from that copy having few reads at the site.
- **Most false candidates look linked too, so linkage separates them poorly.** A false candidate
  usually has only two variant read pairs, and two read pairs land on the same copy half the time by
  chance. Of the 1,714 false candidates with two or more linked variant read pairs, 1,274 pass the
  same-allele test.
- **Linkage can be used at about half of the true sites.** 295 of the 530 true heterozygotes pvc
  misses have a variant read pair that reaches a confident neighbour. Only 67 reach a linkage
  test at odds of 1 in 20. At 3x the test almost never has the reads it needs (§6).

**The best rescue rule is small.** It calls a candidate pvc misses when the linkage test passes and
no two variant read pairs share a difference that pvc wrote no variant for (§2 defines both). Over
the four chromosomes it recovers 54 true heterozygotes and adds 32 false calls. That is 22 fewer
errors, or about 320 genome-wide if the four chromosomes' share of truth SNPs (6.8 in 100) holds.
Outside low-mappability sequence and segmental duplications the same rule gives 42 true against 12
false. **Linkage explains about 1 in 10 of the true low-share hets pvc misses, not the gap to
DeepVariant.**

**The second half of the hypothesis is the stronger finding.** A false variant's reads carry
differences that belong to neither haplotype. Take pvc's own low-share calls on the four chromosomes:
4,915 true, 381 false. A call is removed if two or more of its variant read pairs share a difference
at a position where pvc wrote no variant. That removes 230 of the 381 false calls and 92 true ones.
Inside low-mappability sequence and segmental duplications it removes 214 false against 58 true.
Applied there only, and if the four chromosomes are representative, that is about 2,300 fewer errors
genome-wide. This run
already has the misplacement term (fix 1), which counts each read's unexplained mismatches on its
own. Requiring two variant reads to share the same difference catches what that term leaves.

**pvc already writes a value that can replace GIAB's strata** (§9). It is `PARALOG_POST`, the
hidden-duplication filter's probability that the record is a duplication. Remove a call only when
it fails the shared-difference test *and* its `PARALOG_POST` is at least 1 in 1,000. Applied to
every heterozygous SNP pvc calls on the four chromosomes at 30x, that removes 252 false calls and 38
true ones. The GIAB-strata version removes 358 false and 214 true. The value is on every record and
needs no new estimate. The gain falls to 143 false against 30 true at 10x, and to almost nothing at
3x, where the shared-difference test rarely has two variant read pairs over one position.

**pvc has the evidence for the linkage test, but not at the step that removes the call** (§7). It
keeps each read pair's allele at every written record and uses read pairs to phase, but only after
calling, and only for records that passed the quality gate. A removed candidate never becomes a record.

## 2. Data and method

**Candidates.** A *low-share candidate* is a position inside GIAB v4.2.1's confident regions where
two or more reads show one non-reference base and that base is under 30 in 100 of the reads. Only
reads at mapping quality 20 or more and bases at base quality 20 or more count. The candidates come
from `bcftools mpileup`, not from pvc, so they include sites where pvc proposed nothing and sites its
genotype prior held at 0/0. A candidate is **true** when the truth has that SNP as a heterozygote.
It is **false** when no truth variant covers the position. Other truth genotypes are left out.

**pvc's status.** pvc main plus fix A was run on each chromosome with `--min-site-quality 0
--hidden-dup-tag`, so a default run's output is the records at QUAL 1 or more that are not tagged
`hiddenDup`. A candidate is a **pvc call** when that default output has it, and a **pvc miss**
otherwise. A miss can mean no record, a record removed below QUAL 1, or a `hiddenDup` tag.

**Reads.**
- chr20: the chr20 benchmark's BAM (novoalign, 30x).
- chr19, chr21 and chr22: streamed from rick's 30x CRAM, the input of the genome runs (read-only
  `samtools view`).

Two different alignments of one sample give the same picture (§5).

**Read pairs.** The two mates of a pair come from one molecule. The unit here is the **read pair**,
which is also the unit pvc phases with. A pair shows an allele at a position when one mate reads it
at base quality 20 or more. When both mates read it and disagree, the pair shows nothing there.
Reads flagged duplicate, secondary, supplementary or QC-fail are dropped, as are reads below mapping
quality 20, as pvc drops them.

**Neighbours.** A *neighbour* is one of the sample's confident heterozygous SNPs as pvc calls them,
not as the truth has them. It must be in the default output with GQ 30 or more, the same rule
pvc's read phasing uses, and its own variant share must be 0.3–0.7. Neighbours within 800 bases of
the candidate are used. The share limit matters. Without it, a neighbour can be a paralog difference
carried by the very read pairs under test. In the first chr20 run (pvc 07a3b8fa), dropping the limit
raised the false candidates passing rule D (below) from 166 to 234, and the true ones only from 39
to 50.

**The counts at one neighbour.** Among read pairs covering both the candidate and the neighbour:

| | shows the neighbour allele most variant pairs show (the variant's copy) | shows the neighbour's other allele, or a third base |
|---|---|---|
| shows the variant at the candidate | a | b |
| shows the reference at the candidate | c | d |

A true heterozygote on one copy gives b = 0 and c = 0, up to sequencing errors. A variant made by
errors lands on read pairs at random, whatever their copy.

**Linkage p-value.** Suppose the variant read pairs were a random draw from all read pairs covering
both sites. The p-value is the chance that at least `a` of them would still show the variant's copy
(a one-sided Fisher exact test on the table), doubled because that copy was chosen as the majority.
Each candidate uses the neighbour with the smallest p-value.

**Foreign difference.** A *foreign difference* is a base that differs from the reference, at base
quality 20 or more, within 800 bases of the candidate, at a position where pvc's default output has
no record, and shown by **two or more** of the candidate's variant read pairs. It is the trace of the
other copy's own differences.

**The rules**, each a set of candidates it keeps:

| rule | keeps a candidate when |
|---|---|
| A | at least 1 variant read pair reaches a neighbour |
| B | at least 2 variant read pairs reach one neighbour |
| C | B, and all of them show one neighbour allele (b = 0) |
| D | C, and no reference read pair shows that allele (c = 0), with d ≥ 1 |
| E | linkage p-value at most 0.05 |
| F | no foreign difference |

E and F were fixed before chr19, chr21 and chr22 were looked at. D was chosen from chr20.

## 3. How the reads at true and false candidates look

Among pvc's misses with two or more variant read pairs reaching a neighbour (rule B):

| | candidates | variant pairs split across both copies (b > 0) | reference pairs on the variant's copy (c > 0) | median a | median c | median d |
|---|---|---|---|---|---|---|
| true | 155 | 0 | 17 | 2 | 0 | 6 |
| false | 1,714 | 440 | 1,075 | 2 | 2 | 4 |

**Where to look:** the b column is 0 for every true site, and the c column is 0 at 138 of 155. Those
are the two things a real variant on one copy predicts. The median `a` is 2 in both rows. Two
variant read pairs land on one copy half the time by chance, which is why 1,274 of the 1,714 false
candidates show b = 0 as well.

## 4. Separation: four chromosomes, pvc main plus fix A

Each cell is the number of candidates the rule keeps.

| rule | pvc misses: true | pvc misses: false | pvc calls: true | pvc calls: false |
|---|---|---|---|---|
| all candidates | 530 | 17,169 | 4,915 | 381 |
| A: a variant pair reaches a neighbour | 295 | 3,976 | 3,336 | 260 |
| B: ≥ 2 variant pairs reach one neighbour | 155 | 1,714 | 2,206 | 214 |
| C: B, all on one copy | 155 | 1,274 | 2,205 | 206 |
| D: C, no reference pair on that copy | 133 | 405 | 2,156 | 163 |
| E: linkage p ≤ 0.05 | 67 | 201 | 1,351 | 154 |
| F: no foreign difference | 418 | 13,294 | 4,823 | 151 |
| D and F | 100 | 104 | 2,111 | 39 |
| E and F | 54 | 32 | 1,321 | 34 |

**Reading the misses columns as a rescue rule** (call the candidates the rule keeps):
- **Linkage alone does not pay.** D keeps 133 true against 405 false; E 67 against 201.
- **Linkage with no foreign difference is close to even or slightly positive.** D and F give 100
  against 104. E and F give 54 against 32, 22 fewer errors.
- **Without linkage, F alone is useless as a rescue rule**: 418 true against 13,294 false.
- **By what pvc did** at the misses, E and F keep: QUAL removed below 1, 21 true against 11 false; no
  record, 31 against 17; `hiddenDup`, 2 against 4.

**Reading the calls columns as a removal rule** (remove the calls the rule does not keep):
- **Rule F removes 230 false calls and 92 true ones**, 138 fewer errors.
- **Rules A–E are no use for removal.** For example, removing the calls that fail C would take out 8
  false calls and 1 true one, but only among calls with two linked variant pairs.

**By kind of sequence** (GIAB low mappability or segmental duplication, against the rest):

| | misses: true | misses: false | calls: true | calls: false |
|---|---|---|---|---|
| low mappability or segdup: all | 198 | 2,398 | 684 | 319 |
| … E and F keep | 12 | 20 | | |
| … F keeps | | | 626 | 105 |
| elsewhere: all | 332 | 14,771 | 4,231 | 62 |
| … E and F keep | 42 | 12 | | |
| … F keeps | | | 4,197 | 46 |

- **The rescue works outside duplicated sequence.** There, E and F recover 42 true against 12 false.
  Inside, they give 12 against 20.
- **The removal works inside it.** There, F removes 214 false calls and 58 true ones. Elsewhere it
  removes 16 false and 34 true, a net loss.

**By variant read count** at pvc's misses, D and F keep 22 true against 63 false where the candidate
has 2 variant reads. They keep 16 against 2 at 5 reads, and 28 against 4 at 6 or more.

## 5. The same on each chromosome

| chromosome (reads) | misses: true / false | E and F rescue: true / false | … outside low mappability and segdup | calls: true / false | F removes: true / false | … inside low mappability and segdup |
|---|---|---|---|---|---|---|
| chr20 (novoalign BAM) | 149 / 4,707 | 14 / 7 | 12 / 6 | 1,419 / 99 | 33 / 76 | 23 / 69 |
| chr19 (genome CRAM) | 204 / 6,936 | 22 / 8 | 16 / 2 | 1,740 / 123 | 30 / 73 | 18 / 68 |
| chr21 (genome CRAM) | 76 / 2,092 | 12 / 8 | 9 / 1 | 751 / 60 | 7 / 26 | 4 / 26 |
| chr22 (genome CRAM) | 101 / 3,434 | 6 / 9 | 5 / 3 | 1,005 / 99 | 22 / 55 | 13 / 51 |

**Where to look:** the "F removes" column gives 2.3 to 3.7 false calls for every true one on all four
chromosomes and both alignments. The rescue's sign is positive on three chromosomes and negative on
chr22, which is what a gain of a few sites a chromosome looks like.

**Against the pvc before the DV-gap fixes.** The same analysis with pvc 07a3b8fa's calls (chr20 from
yesterday's rerun, the other three from the genome run's VCF) gives similar figures:
- E and F rescue 51 true against 34 false;
- F removes 291 false calls and 94 true ones.

Between the two builds (fixes 1 and 2 on main, and fix A), pvc's false low-share calls on these
chromosomes fell from 471 to 381. F still finds 230 of those that remain.

## 6. How it falls with depth

The read pairs were thinned at random, by a hash of the read name, to a third (about 10x) and a
tenth (about 3x), five times each. At a thinned depth a neighbour counts only if the kept read pairs
still show its variant allele twice and its reference allele once. This stands in for "pvc would
still call it a confident heterozygote", and is generous at 3x. Each cell gives the share of the 30x
candidates, as a mean over the five thinnings: 5,445 true heterozygotes and 17,550 false candidates,
calls and misses together.

| depth | true: ≥ 2 variant pairs left | true: a variant pair reaches a neighbour | true: ≥ 2 reach one | true: linkage p ≤ 0.05 | false: a variant pair reaches a neighbour |
|---|---|---|---|---|---|
| 30x | 100 in 100 | 67 in 100 | 43 in 100 | 26 in 100 | 24 in 100 |
| ~10x | 60 in 100 | 42 in 100 | 15 in 100 | 3 in 100 | 11 in 100 |
| ~3x | 12 in 100 | 10 in 100 | 2 in 100 | 0 (about 1 site in 5,445) | 3 in 100 |

- **The linkage test is a 30x tool.** It needs two variant read pairs and a few read pairs over both
  sites. At 10x it can pass at 3 in 100 true sites, and at 3x at none.
- **The foreign-difference test needs two variant read pairs**, which 60 in 100 true candidates keep
  at 10x and 12 in 100 at 3x. So it fades the same way, but more slowly.
- **What reach does not depend on depth.** The read length is 148 bases. Two-thirds of true low-share
  hets have a confident neighbour within one read pair at 30x. That is a property of the genome's
  heterozygosity, here HG002's. A less heterozygous sample, or an inbred line such as most of the
  tomato cohort, has fewer neighbours to use.
- **At one sample and 3x the answer is "no evidence"**, and the rule must then leave the call as it
  is. In a cohort, read pairs are per sample, so the test is per sample too. The haplotypes that
  genotype refinement builds from the cohort are a possible substitute at low depth. That was not
  measured.

## 7. What pvc already has, and where a test could go

**What exists** (phase from reads, merged as 0019f331 and 88f93350):
- **Capture.** In the cohort merge, pvc records each read's allele, by the read's chain id, at every
  cohort locus (`src/run/cohort_merge/build.rs`, the capture in `AlleleTable::assemble`'s emit
  callback). The two mates of a pair share one chain id, so the unit is the read pair, as here.
- **The quality gate drops the evidence.** In the calling worker, a locus whose corrected quality is
  below `--min-site-quality` returns before its read alleles are asked for (`src/run/callers.rs`,
  the `BelowMinimumSiteQuality` return just above `read_alleles_for_record`). A removed candidate
  therefore carries no read alleles past calling.
- **Read pairs are assembled after calling.** Records arrive in genome order at the fragment keeper,
  which holds records within 1,000 bases and keeps read pairs seen at two or more records
  (`src/run/fragment_keeper.rs`).
- **A link's log-odds** use HapCUT2's weight, with odds of 199 to 1 to make a link and GQ 30 at both
  ends (`src/read_phase/link.rs`). The read-phase stage of the VCF writer then phases PASS
  heterozygotes with GQ 30 or more (`src/vcf/read_phase_stage.rs`). At most 32 read alleles a sample
  are kept at each record, which loses nothing at a low-share site's 2–6 variant read pairs.

**Where a linkage test could go.** The test needs the candidate's read alleles and its neighbours'.
Neither is in hand where the call is removed: the artifact correction and the quality gate run on
one locus at a time, in parallel workers. The natural home is the fragment keeper, or a step right
after it:
- a borderline locus passes the gate as a provisional record carrying its read alleles and the
  quality it had before the correction;
- the keeper decides it once the neighbours within 1,000 bases have arrived.

The `--min-site-quality 0` path already writes such loci, so the change is in what travels with them,
not in what calling computes. "Borderline" here means quality taken to zero by the allele-balance
penalty, or heterozygote just behind 0/0 under the prior.

**Where a foreign-difference test could go.** pvc keeps read alleles only at records, so it cannot
see a read's differences at positions it wrote nothing for. The misplacement term (fix 1,
`src/read/misplacement.rs`) already counts each read's differences that no variant of the sample
explains. That count is per read. Requiring the same difference in two variant reads at one column
is a column-level test, and it belongs where the misplacement term's counts are made: in the generic
walk, where every read's mismatches are visible.

## 8. Limits and risks

- **The gains are small and rest on few sites.** The rescue's 22 fewer errors are 54 sites against
  32. The genome-wide figures scale four chromosomes by their share of truth SNPs, which assumes
  they are typical.
- **F's 2,300 is an estimate from 230 false calls**, and it removes 92 true calls on the way. Inside
  duplicated sequence it is 214 against 58. Outside, it is a net loss (16 against 34), so it needs a
  pvc-native stand-in for "duplicated sequence"; §9 tests them.
- **F depends on pvc's own output.** A removed call becomes a "foreign" position for its neighbours,
  so applying F changes the input it reads. A build must decide this once, on the calls before F.
- **Labels.** "False" means no truth variant at the position inside confident regions. Some false
  candidates that pass D and F, with perfect linkage, may be variants the truth lacks, or
  duplications carried on one copy only. They were not examined one by one.
- **Not the gap to DeepVariant.** DeepVariant misses 9 in 100 of the heterozygotes with share below
  0.25, pvc 26 in 100 (yesterday's §4.2). Linkage reaches about 1 in 10 of pvc's true low-share
  misses. Most of DeepVariant's advantage must come from elsewhere.

## 9. A stand-in pvc has for "duplicated sequence"

**The question.** The removal rule, F, pays inside GIAB's low-mappability and segmental-duplication
regions and loses outside them (§4). pvc cannot read those regions. Something pvc computes must say
where the rule applies.

**The candidates for that role.** Each is a gate: F removes a call only where the gate also says
"duplicated".
- **Mapping quality of all reads at the site, any quality:** mean, median, the share below 30, the
  share below 60, and the share at 0.
- **The variant reads' mapping quality against the site's:** pvc's `MQALT` minus `MQREF`, and the
  variant reads' mean minus the mean of all reads.
- **Depth against the sample's typical depth:** reads at the site over the median `DP` of the
  default run's SNP records on that chromosome.
- **The hidden-duplication filter's values.** Each record gets `PARALOG_LR`, the log-likelihood ratio
  of a duplication against a real variant, from coverage and allele balance. It also gets
  `PARALOG_POST`, the probability of a duplication once that ratio is combined with the duplication
  rate of the record's 50-kb window (`src/paralog/windowed_prior.rs`). The window's rate itself is
  not written. It can be recovered as `σ(logit PARALOG_POST − PARALOG_LR)`, and I tested it too.
- **F as a graded strength** instead of "2 or more variant read pairs share a difference": the
  number of shared differences, and the share of variant read pairs carrying one.

**Method.**
- Thresholds were chosen on chr19 and chr22, to remove the most false calls net of true ones, and are
  reported on chr20 and chr21. chr20 is the other alignment (§2).
- The population is the same as §4's "pvc calls": the low-share candidates that pvc main plus fix A
  writes in a default run.
- The read features were re-extracted for those calls (`scripts/feature_reads.py`) and reproduce
  §4's split exactly: F removes 230 false and 92 true.

### 9.1 Which gate comes closest to the GIAB split

Calls removed, false against true. The "inside / outside" columns split the test chromosomes'
removals by GIAB strata.

| gate on F | threshold (chosen on chr19 + chr22) | chr19 + chr22: false / true | chr20 + chr21: false / true | … inside GIAB strata | … outside |
|---|---|---|---|---|---|
| none (F alone) | | 128 / 52 | 102 / 40 | 95 / 27 | 7 / 13 |
| GIAB strata (the oracle) | | 119 / 31 | 95 / 27 | 95 / 27 | 0 / 0 |
| **`PARALOG_POST`** | **≥ 0.0001** | **107 / 14** | **99 / 12** | **94 / 9** | **5 / 3** |
| `MQALT` − `MQREF` | ≤ −0.2 | 100 / 18 | 84 / 17 | 84 / 14 | 0 / 3 |
| variant reads' mean MAPQ − site's | ≤ −0.08 | 101 / 19 | 82 / 16 | 82 / 13 | 0 / 3 |
| site mean MAPQ | ≤ 69.7 | 106 / 21 | 94 / 28 | 94 / 25 | 0 / 3 |
| share of reads below MAPQ 60 | ≥ 0.026 | 100 / 21 | 90 / 26 | 90 / 23 | 0 / 3 |
| depth / typical depth | ≥ 0.85 | 114 / 25 | 83 / 17 | 82 / 10 | 1 / 7 |
| 50-kb window's duplication rate | ≥ 0.0003 | 120 / 27 | 102 / 40 | 95 / 27 | 7 / 13 |
| share below MAPQ 30, share at MAPQ 0, median MAPQ | (best on chr19 + chr22 was no gate) | 128 / 52 | 102 / 40 | | |
| share of variant pairs with a shared difference | ≥ 0.17 | 128 / 52 | 100 / 40 | 93 / 27 | 7 / 13 |
| best pair: depth ratio ≥ 0.96, or share of variant pairs with a shared difference ≥ 0.8 | | net 94 removed | 87 / 12 | 84 / 8 | 3 / 4 |

**Where to look:** the bold row against the oracle row, in the test columns.
- **`PARALOG_POST` does better than the GIAB split**, at 99 false against 12 true, against 95
  against 27. It removes as many false calls inside the strata, and spares the true calls there that
  the strata would remove: 9 against 27.
- **The mapping-quality gates match the oracle's net but not more.** Each removes about 82–94 false
  calls against 16–28 true.
- **The window's rate is no gate.** Every F-failing call on the test chromosomes passes its
  threshold, so it removes what F alone removes. A whole 50-kb window is too coarse; the record's own
  ratio does the work in `PARALOG_POST`.
- **F as a graded strength adds nothing.** The best threshold on chr19 and chr22 is "any shared
  difference", which is F itself.
- **No pair of gates beats `PARALOG_POST` alone.** The best pair reaches 87 false against 12 true.

**`PARALOG_POST` on its own is not the rule.** As a removal rule without F, at 0.01 or more it removes
240 false and 457 true heterozygous calls at 30x (four chromosomes, every heterozygous SNP call).
At 0.1 or more it removes 117 false and 60 true. F picks which records to touch; `PARALOG_POST`
says whether the sequence is duplicated.

**The gate's value is not sharp.** Among the 322 low-share calls F would remove:

| `PARALOG_POST` | false | true |
|---|---|---|
| at most 0.00001 | 14 | 30 |
| 0.00001–0.0001 | 10 | 36 |
| 0.0001–0.001 | 35 | 18 |
| 0.001–0.01 | 53 | 6 |
| 0.01–0.1 | 51 | 2 |
| above 0.1 | 67 | 0 |

The chosen 0.0001 sits where the false calls start to outnumber the true. 0.001 gives up some false
calls to spare more true ones. It holds better at 10x (§9.2), so both are carried below.

### 9.2 Every heterozygous call, and lower depth

§9.1 used the low-share candidates. A build would apply the rule to every call, so it was rerun on
every heterozygous biallelic SNP pvc writes in confident regions (`scripts/depth_eval.py`). For 10x
and 3x the reads were thinned with `samtools view -s` (a fraction of read pairs, by read name), and
pvc main plus fix A was rerun on the thinned reads. So at each depth both the calls and
`PARALOG_POST` are what pvc gives at that depth.

| depth | het calls: true / false | F alone: false / true removed | F, `PARALOG_POST` ≥ 0.0001 | F, `PARALOG_POST` ≥ 0.001 | F, GIAB strata (oracle) |
|---|---|---|---|---|---|
| 30x | 141,853 / 865 | 457 / 964 | 327 / 102 | 252 / 38 | 358 / 214 |
| ~10x | 128,818 / 2,148 | 285 / 343 | 220 / 130 | 143 / 30 | 215 / 53 |
| ~3x | 43,223 / 1,373 | 23 / 26 | 23 / 23 | 20 / 12 | 18 / 8 |

Split by chromosome set, gate at 0.001: chr19 and chr22 give 129 false against 27 true at 30x, chr20 and
chr21 give 123 against 11. At 10x they give 49 against 18 and 94 against 12; at 3x 8 against 4 and
12 against 8.

- **At 30x, applied to every heterozygous call,** F with `PARALOG_POST` ≥ 0.001 removes 252 of pvc's
  865 false heterozygous calls on these chromosomes, against 38 true ones. That is 214 fewer errors,
  about 3,150 genome-wide if the four chromosomes are typical (§8). The 0.0001 gate removes more on
  both sides: 327 false and 102 true.
- **F without a gate is a net loss on every call**: 457 false against 964 true. Most of those true
  calls are ordinary heterozygotes next to an unwritten difference, and the gate is what spares them.
- **At 10x the 0.001 gate still pays**, 143 against 30. The 0.0001 gate weakens to 220 against 130.
  `PARALOG_POST` is noisier at 10x, so the lower threshold lets in more true calls.
- **At 3x the rule has almost nothing to act on**: it removes 20 false and 12 true of 44,596 calls.
  Two variant read pairs over the same foreign position are rare at that depth.
- **The 0.001 threshold was not chosen on chr19 and chr22 alone.** The training run picked 0.0001.
  I carry 0.001 because the depth table shows the lower threshold failing at 10x. Treat it as a
  second choice made with all four chromosomes in view.

### 9.3 Where it would sit in pvc, and what a cohort changes

**Where.** `PARALOG_POST` is computed in the hidden-duplication filter's pass two, and written in pass
three as the spilled records go to the VCF (`src/run/paralog_filter/pass_three.rs`). Pass three is
also where each record's read pairs travel, in the spill entry. So it is the natural place for the
rule. It runs whenever the filter is on, which is the default (`--hidden-dup-fdr 0.01`). What is
missing is F's input. The shared-difference count needs every variant read's differences at
positions pvc wrote nothing for, which only the walk sees. It would be counted there, beside the
misplacement term, and carried on the record as one small number, much like `q_sum` is today.

**One sample, and few reads.** `PARALOG_POST` exists at one sample: these runs are one sample. At
3x, F rarely fires (§9.2), so the rule leaves the call alone rather than guessing. That is the
behaviour the input range asks for.

**A cohort.** Not measured; one sample is all there is here. Two things should help:
- `PARALOG_LR` already pools coverage and allele balance across samples, so the gate gets stronger
  with more samples.
- A paralog's differences sit at the same positions in every sample that carries the paralog. So F
  can pool across samples: count variant read pairs from *any* sample that show the same foreign
  difference. At 3x a sample has about one variant read pair at a site. Ten samples carrying the
  paralog would give F about as many read pairs as one sample at 30x.

That pooled form is the upper bound, reached when every sample carries the paralog. A paralog
carried by a few samples gives fewer read pairs. A cohort of thousands needs the count kept per
record, not per read, to stay flat in memory. The per-sample form measured here is what a one-sample
run gets.

## 10. Files

All under `tmp/low_share_linkage/`:
- `scripts/mpileup_chr20.sh`, `prep_chr20.py`, `prep_pileup.py`: chr20 candidates, labels and the
  07a3b8fa status.
- `scripts/fetch_reads.sh`: chr19, chr21, chr22 from rick's CRAM into `data/`. `data/truth.vcf.gz`
  and `confident.bed` are copies of the genome benchmark's truth.
- `scripts/genome_chrom.py`: the same for chr19/21/22, with 07a3b8fa's genome VCF.
- `scripts/run_fixA.sh`: pvc main plus fix A on the four chromosomes, into `fixA/<chrom>/`.
- `scripts/fixA_chrom.py`: status, neighbours and read-pair alleles from the fix A runs.
- `scripts/linkage.py`: read-pair alleles at the candidate and its neighbours, and foreign
  differences.
- `scripts/measures.py`: the a/b/c/d counts, the linkage p-value and the thinning.
- `scripts/evaluate_all.py` (`fixA` argument for the fix A runs): every table above. The output is in
  `work/evaluate_all_fixA_out.txt` (§3–§6), and `work/evaluate_all_out.txt` for 07a3b8fa.
- `work/eval_all_fixA.parquet`: one row per candidate with every measure.
- §9: `scripts/feature_reads.py` (reads and foreign differences at pvc's low-share calls),
  `scripts/proxies.py` (§9.1; output `work/proxies_out.txt`, `work/proxy_single.csv`,
  `work/proxy_pairs.csv`), `scripts/thin_runs.sh` (thinned reads and pvc runs into
  `thin/<depth>/<chrom>/`), `scripts/depth_eval.py` and `scripts/depth_summary.py` (§9.2; output
  `work/depth_summary_out.txt`).
