# What the old fit's noisy class held, and what calling needs from it

> Copied on 2027-01-02 from branch `em-next2` (commit 66b55eda), which was not merged. `em-next2` was set aside for the base-quality recalibration, which is in `main` since 2027-01-02. Calling in `main` reads no second class of site. See [`todo.md`](../todo.md), topic 2.

*2026-12-07, branch `lowdepth-gt` (e100319b and the report 8bab155b). HG002 chromosome 20 at 30× and
10×, one sample. Follows `lowdepth_genotype_prior_2026-12-07.md` §6. Scripts and runs under
`tmp/noisy/` of the worktree; the diagnostic switches are uncommitted (§6).*

## Answer

**At 30×, 86 in 100 of the noisy-class positions were clusters of poor-quality bases; at 10× it was 66 in
100.** These are positions where the reads that disagree with the reference are mostly below Phred 20.
Reads from another copy of the sequence came next, at 12 in 100 (30×) and 31 in 100 (10×). Repeated
high-quality errors at a position of normal copy number were under 1 in 100 at both depths: 108 positions
at 30× and 22 at 10×. True variants, and positions within 10 bp of a true indel, made up 1 in 100 at
30× and 2 in 100 at 10×. Stray reads from another person can account for a few positions at most.

**Calling needs a noisy class, but a smaller and better-behaved one, and the noisy-site multiplier
decides the 30× result, not the share.** At 30×, every calibration whose noisy-site multiplier is
16–20 misses 510–521 SNPs at 138 false ones. Every calibration whose multiplier is 41 misses 582–593,
whatever the share. The quality-weighted fit hands calling a multiplier of 41, because it fits the
class on almost no positions (share 0.0003). At 10× all arms fall within 3,999–4,048 missed at
820 false, a spread of 1 in 100.

**Recommendation.** Fit calling's noisy class on high-quality disagreements only, beside the
quality-weighted ordinary class:

- Leave out of the noisy-class fit the reads below Phred 20 that disagree with the reference.
- Take the share and the noisy-site multiplier from that fit.
- Keep the weighted fit's ordinary error multiplier, which is fitted on all reads, as calling sees
  them.

Tested quickly, this misses **518** SNPs at 30× (em-next's calibration 521, the weighted fit's 582)
and **4,023** at 10× (4,014 and 4,026). It restores 30×, and at 10× it changes nothing beyond noise.
The 10× unfiltered false count (1,285 against em-next's 995) sits almost entirely below QUAL 10 (§4).

## 1. Method

**The old fit, reproduced.** The worktree's binary, with the read weighting switched off
(`PVC_FIT_UNWEIGHTED`), was run on this branch's psps. It returns em-next's noisy share to every
digit: 0.012143 at 30×, 0.012655 at 10×. The noisy-site multiplier is 16.3 at 30× and 15.2 at 10×,
each against an ordinary multiplier of 0.50. Each census position's noisy-class posterior, its
duplicated-class posterior, its genotype posteriors and the disagreeing reads (allele, count, summed
claimed Phred) were dumped (`PVC_DUMP_CENSUS_POSTERIORS`).

**Where the noisy mass sits.** The census holds 2.0 million positions. At 30× the class holds 24,313
positions' worth of posterior. Half of that (12,125) is on the 15,274 positions with a posterior of
0.5 or more. A fifth (4,685) is spread over the 1.87 million positions with no disagreeing read,
where each carries 0.0025. At 10× most of the mass is spread out: 14,594 of 25,338 sits on positions
with no disagreeing read, and only 3,011 positions reach 0.5. The classification below takes the
positions at 0.5 or more. Repeated at 0.1, it moves no class share by more than 4 in 100 at 30× or
13 in 100 at 10× (`tmp/noisy/c{30,10}_0.1.*`).

**Each position was given the first class that fits, in this order:**

1. **True variant at the position.** GIAB holds a record at the position.
2. **Within 10 bp of a true indel.**
3. **Another copy.** Any one of: duplicated-class posterior above 0.5; inside a GIAB segmental
   duplication; inside GIAB's low-mappability stratum (v3.3, `GRCh38_lowmappabilityall`); depth at
   least 1.6 times the sample median (30 at 30×, 10 at 10×); disagreeing reads at mean mapping
   quality below 40; more than 20 in 100 of reads at mapping quality 0.
4. **Poor-quality bases.** The disagreeing reads average below Phred 20, or at most one of them is at
   Phred 20 or better.
5. **High-quality, one strand.** At least three disagreeing reads, strand split p < 0.01.
6. **High-quality, beside a run of 4 or more.**
7. **High-quality, in a GIAB tandem repeat or homopolymer.**
8. **High-quality, no feature.**

Base and mapping qualities come from `samtools mpileup -B -Q0 -q0 -s` on the BAM the psps were made
from.

## 2. The classification

| class | 30×: positions | share | 10×: positions | share | model in pvc that covers it |
|---|---:|---:|---:|---:|---|
| poor-quality bases | 13,198 | 0.864 | 1,979 | 0.657 | **the weighted read model** (fit since e100319b; calling before it) |
| another copy | 1,804 | 0.118 | 927 | 0.308 | **hidden-duplication filter** and **misplacement term** in calling; not the fit's duplicated class (0 positions above 0.5) |
| within 10 bp of a true indel | 93 | 0.006 | 10 | 0.003 | none in the fit; the generic path has no reassembly |
| true variant at the position | 38 | 0.002 | 60 | 0.020 | none: mis-assigned; the weighted fit gives them back (below) |
| no SNP read in the pileup | 33 | 0.002 | 13 | 0.004 | unclassified (indel disagreements, or reads samtools filters) |
| high-quality, in a tandem repeat | 37 | 0.002 | 12 | 0.004 | **run-base misread factors** / STR path, in part |
| high-quality, beside a run of 4+ | 18 | 0.001 | 3 | 0.001 | **run-base misread factors** |
| high-quality, one strand | 1 | 0.000 | 0 | — | calling's strand penalty (`SPPEN`) |
| high-quality, no feature | 52 | 0.003 | 7 | 0.002 | **noisy class** only (stray reads among them, at most a few) |
| **all** | **15,274** | | **3,011** | | |

**Poor-quality bases.** Of the 30× positions in this class, 10,763 have disagreeing reads averaging
below Phred 10. Most (9,708) hold one or two disagreeing reads in about 30. Under one error rate a read
group, two disagreements showing the same base in 30 reads are rare enough to need the noisy class;
with each read charged its own claimed error, they are not. Two measurements show this class is
covered:

- **The weighted fit** puts these positions back as ordinary reference. Their heterozygote mass falls
  from 121 to 4 at 30× and from 173 to 6 at 10×.
- **Calling** makes a non-reference call at 1 of the 13,198 positions at 30× and 2 of the 1,979 at
  10×, under either calibration.

**Another copy.** At 30× the 1,804 positions split by the first test they meet:

| test | positions |
|---|---:|
| segmental duplication | 868 |
| low mappability | 828 |
| depth at least 1.6× the median | 89 |
| low mapping quality | 19 |

1,056 of the 1,804 also have poor-quality disagreeing reads. The fit's duplicated class claims none
of these positions. At one sample it cannot tell an extra copy from a heterozygote, the limit the
earlier report already noted. With the noisy class gone, the weighted fit hands these positions to
the heterozygotes: heterozygote mass rises from 31 to 129 at 30× and from 50 to 139 at 10×. That is
part of the excess heterozygosity left after the fix (`lowdepth_genotype_prior_2026-12-07.md` §4,
"outside the confident regions").

**True variants mis-assigned.** The old fit put 38 true variants into the noisy class at 30× and 60 at
10×. The weighted fit returns genotype mass to them: 19 of 38 at 30× and 50 of 60 at 10×.

**Stray reads.** The stray-reads report measured HG002 at `π` = 0.0035: 3.5 sites in 1,000 carry a
second genome at about 0.14 of the reads (`stray_reads_2026-12-07.md` §3). Such a site shows as a
disagreement only where that genome differs from HG002, about 1 site in 1,000. So 2.0 million census
positions hold about 7 stray-read positions. At 30× each would show about four high-quality reads.
They fit among the 52 "no feature" positions and cannot be more than that. The stray-read term is off
at one sample in any case.

**High-quality repeated errors** are under 1 in 100 at both depths. 55 of the 108 at 30× sit beside a
run or in a repeat, where the run-base misread factors and the STR path apply.

## 3. What calling uses the noisy class for

At 30×, missed SNPs at 138 false ones change with the calibration as follows. All arms use this
branch's psps and prior, and change only the three calibration numbers (`tmp/noisy/arms.sh`):

| arm | noisy share | noisy-site multiplier | ordinary multiplier | missed at 138 false | missed / false, unfiltered |
|---|---:|---:|---:|---:|---|
| weighted fit (this branch) | 0.00033 | 41.2 | 0.68 | 582 | 582 / 169 |
| em-next's calibration (report's swap; repeated here) | 0.0121 | 16.3 | 0.50 | 521 | 492 / 157 |
| old share and multiplier, new ordinary | 0.0121 | 16.3 | 0.68 | 521 | 490 / 154 |
| new share and multiplier, old ordinary | 0.00033 | 41.2 | 0.50 | 591 | 521 / 178 |
| weighted share, multiplier 20 | 0.00033 | 20.0 | 0.68 | 521 | 437 / 180 |
| high-quality-only share, multiplier 41 | 0.00049 | 41.2 | 0.68 | 593 | 534 / 166 |
| share 0.003, multiplier 16.3 | 0.003 | 16.3 | 0.68 | 510 | 461 / 169 |
| **fitted on high-quality disagreements** | **0.00049** | **20.0** | **0.68** | **518** | 444 / 178 |

**The noisy-site multiplier sets the result.** With a multiplier of 16–20, every share from 0.0003 to
0.012 misses 510–521. With 41, every share misses 582–593. The ordinary multiplier (0.50 or 0.68)
moves nothing.

**Why the multiplier rises to 41.** The weighted fit finds 0.0003 of positions noisy: about 650 in a
2-million-position census. Its multiplier is fitted on those few positions, the most extreme ones
left. A multiplier of 41 lets the class absorb only clusters far louder than ordinary noise. It stops
lowering the QUAL of the moderate ones, at QUAL 5–15. That raises the QUAL threshold for 138 false
SNPs from 5.5 to 8.2, which drops the true SNPs between the two thresholds.

**What the extra false SNPs at 30× are.** 26 false SNPs reach QUAL 5.5 only under the weighted
calibration:

| class | false SNPs |
|---|---:|
| poor-quality bases (off-census positions with half or more of the reads disagreeing, e.g. 13 G of 20 at mean Phred 15) | 9 |
| another copy | 8 |
| true variants with the wrong genotype | 4 |
| high-quality, beside a run | 3 |
| other | 2 |

## 4. 10×

| arm | noisy share | noisy-site multiplier | ordinary | missed at 820 false | missed / false, unfiltered |
|---|---:|---:|---:|---:|---|
| weighted fit (this branch) | 0.00011 | 29.2 | 0.70 | 4,026 | 4,026 / 1,386 |
| em-next's calibration | 0.0127 | 15.2 | 0.50 | 4,014 | 3,825 / 995 |
| old share and multiplier, new ordinary | 0.0127 | 15.2 | 0.70 | 3,999 | 3,827 / 970 |
| new share and multiplier, old ordinary | 0.00011 | 29.2 | 0.50 | 4,048 | 3,693 / 1,577 |
| share 0.003, multiplier 15.2 | 0.003 | 15.2 | 0.70 | 4,038 | 3,744 / 1,155 |
| **fitted on high-quality disagreements** | **0.0012** | **16.0** | **0.70** | **4,023** | 3,726 / 1,285 |

At a matched false count the arms span 49 SNPs in 4,000, with no order by share or multiplier. **The
391 false SNPs the weighted calibration adds at 10× hardly cost anything at a matched count.**
401 false SNPs appear only under the weighted calibration. 370 of them have QUAL below 10, under
the threshold any comparison at 820 false uses. Of the 401:

| class | false SNPs |
|---|---:|
| high-quality, no feature | 198 |
| poor-quality bases | 116 |
| another copy | 45 |
| beside a run | 26 |
| in a tandem repeat | 12 |
| other | 4 |

The typical one is 2 disagreeing reads in 9 or 10 at Phred 25–35.

**Many of those two-read sites are one fragment.** At 130 of the 236 high-quality ones, the two
disagreeing reads are the two mates of one read pair, overlapping at the position. A library or PCR
error is in both mates, so this is one observation, not two. The 30× BAM holds the 10× reads; at
177 of the 236 positions it shows the same two reads and no more.

The walker's mate-overlap rule gives the agreeing pair the sum of both base qualities on one mate
(e.g. Phred 60) and Phred 0 on the other. Both still count as reads (`genome_walk.rs`,
`resolve_mate_overlap_at_pos`). Calling and the fit pool an allele's reads by the geometric mean of
their errors. So a Phred 60 mate and a Phred 0 mate pool as two reads at Phred 30, the same as two
independent reads, and the record's `AD` counts 2 (chr20:969,500, `AD` 7,2). Among the 30× noisy
positions with a high-quality disagreeing read, 83 of 544 were one fragment.

None of the models covers this. The old noisy class only hid it, at low QUAL. It is outside this
question and is not fixed here: it changes the census and the calls at every depth.

## 5. Recommendation

1. **Fit calling's noisy class on high-quality disagreements**, as above. The quick test fits the old
   flat-rate two-class model with every disagreeing read below Phred 20 left out of the counts and of
   the depth. That fit's own ordinary multiplier (0.05 at 30×, 0.05 at 10×) describes the high-quality
   reads only, so calling must not use it. Calling keeps the weighted fit's ordinary multiplier,
   fitted on all reads.

   The first measure of success is the noisy-site multiplier, not the share. It should stay near the
   16–20 that the old class and the high-quality fit both give, not the 29–41 the weighted fit gives.
   A simpler alternative with the same 30× effect is to bound the noisy-site multiplier when the share
   is tiny: "weighted share, multiplier 20" misses 521.
2. **Expect it to restore 30× and not to move 10× beyond noise.** Measured: 518 against 521 at 30×,
   4,023 against 4,014 at 10×.
3. **Not measured.** 3× (the weighted fit has one class there, and the high-quality-only fit was not
   run), the tomato cohort, and the range beyond one sample. At many samples the noisy class is fitted
   from far more positions, so its multiplier should run off less. That still needs checking before
   any default changes.
4. **Separately: count an overlapping, agreeing mate pair as one read** (§4). That is the source of
   most two-read high-quality false SNPs at 10×, now that nothing hides them.

## 6. Files and diagnostic switches

- Uncommitted in the worktree, for diagnosis only:
  - `src/cli/estimate_parameters.rs`: the census dump, now with each disagreeing allele's summed
    claimed Phred, and `PVC_FIT_UNWEIGHTED` (the old read model).
  - `src/parameter_estimation/joint/fit.rs`: `PVC_FIT_HOLD_OUT_BELOW_PHRED=<q>` holds out
    disagreeing census entries whose mean claimed Phred is below `q`, as the fit already holds out
    indel reads.
  - The binary is `tmp/noisy/pvc_diag`, built natively, like the worktree's other binaries, so that it
    can read the psps and BAMs in the other worktrees.
- `tmp/noisy/`:
  - `unw{30,10}.tsv`, `hq{30,10}.tsv`: census dumps; `*.params.toml`: the parameter files.
  - `classify.py`: the classes; `c{30,10}_{0.5,0.1}.detail.tsv`: one row per position.
  - `altnames.py`: the one-fragment check; `reasons.py`: the another-copy breakdown.
  - `arms.sh` and `arms/`: the calling arms.
- `tmp/strata/`: the GIAB v3.3 stratifications for chromosome 20 (segmental duplications, low
  mappability, tandem repeats and homopolymers).
