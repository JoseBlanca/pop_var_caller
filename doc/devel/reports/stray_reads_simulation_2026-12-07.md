# Stray reads in simulation: does the fitted term find what was planted, and leave real heterozygotes alone? (2026-12-07)

> Copied on 2027-01-02 from branch `stray-reads` (commit 9b51eb7c), which was not merged. `main` treats reads from another individual with a different model ([`read_stray.md`](../ng/spec/read_stray.md), 2026-12-20). The contamination overestimated at 10x is still open. See [`todo.md`](../todo.md), topics 5, 6 and 13.

*Branch `stray-reads` at `8fe63ff2` (the stray-read term of `read_likelihoods.md` §3.6.1, rates
fitted by `estimate-parameters`, switched on in calling with `PVC_STRAY_READS=on`). Nothing merged
or pushed. One simulated cohort of 38 samples over 6 Mb of real tomato sequence
(SL4.0ch01:5,000,001–11,000,000), simulated at 30 reads a position and thinned to 10 and 3. Run on
the laptop, 4 threads a pvc run, release build of `8fe63ff2`. Scripts in
`benchmarks/stray_reads_sim/`.*

## 1. Answer

**Where the fit keeps a rate, the term does what it should, and it leaves every sample without
stray reads alone. On the 6 contaminated samples it removes 4,015 of 4,060 false heterozygotes at
30x for 4 true ones. At 10x it removes 6,752 of 8,408 for 29, and at 3x 2,057 of 6,490 for 11. On
the 26 samples with no stray reads (inbred, outbred, F1 hybrids, lines with heterozygous blocks,
lines with "mixed" blocks) no class moves by more than 17 genotypes at any depth.** The fit is
what limits it:

- **At 30x it recovers the planted rates.** A background share of 0.02 comes back at 0.028 to
  0.030, and 0.06 at 0.059 and 0.073. A site share of 0.01 comes back at 0.013 and 0.018, and
  0.03 at 0.031 and 0.027.
- **At 10x it overestimates contamination by about half and halves the larger site share.**
- **At 3x it keeps contamination at 0.02 and 0.06 (0.018 to 0.054) and no site share at all.**
- **The smallest planted rates are not seen at any depth.** A background share of 0.005 comes back
  at 0 or 0.003, and a site share of 0.003 at 0 or 0.002.

**A sample like tomato2's SRS1839242 is not explained by real heterozygosity.** Five samples carry
6,000 to 18,000 real heterozygotes in "mixed" blocks over about 45 in 100 of the stretch, in four
of them with alleles common in the cohort. All five come back with background share 0 and site
share 0 at 3x, 10x and 30x. In this simulation heterozygous blocks do not produce a fitted
contamination fraction, so SRS1839242's 0.061 needs reads from another genome: real contamination,
or a seed lot of two plants.

**One false site share in 102 fits of samples without stray reads.** This is the pilot cohort at
10x (§6): a line with two heterozygous introgressed blocks got 0.079, which cost 7 of its 7,280
true heterozygotes. The fix I proposed and measured (the site share must also survive
heterozygosity set free locally) leaves it unchanged, and the cause is not found.

**Recommendation.** The simulation supports the term for cohorts at 10x and above, and finds no
harm at 3x: there the fit keeps only contamination of 2 in 100 or more. Before adoption:

1. Fix the 10x overestimate of the background share.
2. Find the cause of the false site share.
3. Make a refused run say so in the call log.

The term has no answer for the smallest rates (0.005 contamination, 0.003 of sites): at 6 Mb the
fit does not see them at any depth.

### Rate recovery (round 2: 38 samples, 6 Mb, each depth fitted on its own)

Each cell holds the two samples planted at that rate.

| planted | 3x | 10x | 30x |
|---|---|---|---|
| background share `c` 0.005 | 0, 0 | 0, 0.0036 | 0, 0.0031 |
| `c` 0.02 | 0.018, 0.019 | 0.032, 0.030 | 0.028, 0.030 |
| `c` 0.06 | 0.053, 0.054 | 0.089, 0.091 | 0.059, 0.073 |
| site share `π` 0.003 (read share 0.20 to 0.23) | 0, 0 | 0, 0 | 0.0019, 0 |
| `π` 0.01 (0.18 to 0.19) | 0, 0 | 0.013, 0.015 | 0.013, 0.018 |
| `π` 0.03 (0.17 to 0.18) | 0, 0 | 0.017, 0.023 | 0.031, 0.027 |
| `π` fitted to the contaminated samples (planted 0) | 0 | 0 | 0.042 and 0.020 at `c` 0.06, 0 elsewhere |
| 26 samples without stray reads: `c` | 0 in 75 fits, 3 refused | | |
| the same: `π` | 0 in 74 fits; inb05 at 30x 0.0008; 3 refused | | |

### Genotypes, term off → on (38 samples, 6 Mb; SNPs and indels together)

"Found" means a true heterozygote called heterozygous. "False" means a true homozygote of either
kind called heterozygous.

| class (samples) | | 3x | 10x | 30x |
|---|---|---|---|---|
| contaminated (6) | true hets 388: found | 209 → 198 | 367 → 338 | 382 → 378 |
| | false | 6,490 → 4,433 | 8,408 → 1,656 | 4,060 → 45 |
| stray sites (6), inside the stray windows | false | 312 → 312 | 511 → 249 | 640 → 150 |
| stray sites (6), outside them | true hets 448: found | 228 → 228 | 421 → 411 | 444 → 431 |
| inbred (12) | true hets 542: found / false | 247 → 247 / 133 → 132 | 502 → 502 / 42 → 42 | 535 → 535 / 9 → 7 |
| outbred (3) | 6,544: found / false | 3,676 → 3,675 / 111 → 112 | 6,329 → 6,329 / 48 → 48 | 6,505 → 6,505 / 3 → 3 |
| F1 hybrids (3) | 51,465: found / false | 36,418 → 36,425 / 5,419 → 5,432 | 50,099 → 50,097 / 239 → 238 | 51,081 → 51,081 / 80 → 80 |
| inbred, heterozygous blocks (3), in the blocks | 19,187: found | 11,676 → 11,677 | 18,639 → 18,638 | 19,143 → 19,143 |
| mixed blocks (5), in the heterozygous tiles | 68,012: found | 40,506 → 40,523 | 64,905 → 64,905 | 67,457 → 67,457 |
| mixed blocks (5), elsewhere | false | 937 → 937 | 139 → 138 | 6 → 7 |

## 2. The simulated cohort

`benchmarks/stray_reads_sim/simulate.py`. Built on the sample-only duplication and introgression
simulator of the branch `sim-dup-introg` (`benchmarks/suite/lib/dupintrog.py`), keeping its read
model and its background variant model and adding the samples this question needs.

- **The stretch.** 6 Mb of the tomato reference.
- **Background variants.** 1 a kb, in clusters carried together, each cluster at a frequency drawn
  uniformly between 0.05 and 0.95; 32 in 100 are indels.
- **Reads.** 150 bp pairs, fragments around 350 bases, base errors drawn from each base's quality
  (85 in 100 bases at Q37, 12 at Q25, 3 at Q12), mapped with minimap2.
- **Depth.** Each sample is simulated at 30 reads a position, then thinned to 10x and 3x with
  `samtools view -s`. Contamination and stray-read shares survive the thinning.
- **Read groups.** Every sample is one read group.

| class | samples | what it is | stray reads planted |
|---|---|---|---|
| inbred | 12 (`inb01`–`inb12`) | inbreeding coefficient 0.97 | none |
| outbred | 3 | inbreeding coefficient 0 | none |
| F1 hybrid | 3 | one chromosome from each of two inbred lines: 14,000 to 21,000 heterozygotes | none |
| inbred, heterozygous blocks | 3 | heterozygous for two of three introgressed blocks (300 to 600 kb, 6.8 donor variants a kb), 12 to 17 in 100 of the stretch | none |
| mixed blocks | 5 | inbred line heterozygous in a random 60 in 100 of the 150 kb tiles outside the blocks (about 2.5 Mb). The second chromosome there is another inbred line's (`mos01`, `mos02`), a donor nobody else carries (`mos03`), or the shared donor (`mos04`, `mos05`). 6,000 to 18,000 heterozygotes | none |
| contaminated | 6 | inbred line whose library holds a share `c` of reads from another inbred line, everywhere | `c` = 0.005, 0.02, 0.06 (two samples each) |
| stray sites | 6 | inbred line with 3 kb windows covering a share `π` of the stretch. In each window one chromosome of another inbred line adds a share `f` of the reads: 0.1 with chance 0.61, 0.3 with 0.34, 0.4 with 0.05 (the spread measured on tomato1, `stray_reads_2026-12-07.md` §8.1) | `π` = 0.003, 0.01, 0.03 (two samples each) |

**The shared donor.** This is a distant haplotype with 6.8 variants a kb over every tile outside
the blocks. Each inbred line carries it on both chromosomes in a random 40 in 100 of the tiles,
like an introgression common in a cultivated cohort. Its alleles therefore sit at cohort
frequencies of about 0.1 to 0.2. This is what makes the mixed-block samples a hard case for a
contamination fit: their extra heterozygotes carry alleles the rest of the cohort has. The
contaminants and the stray genomes are inbred lines, so they carry the shared donor too.

**Round 1 was a pilot without the shared donor** (36 samples). Its 10x fit is used in §6. Its 3x
and 30x runs were stopped when round 2 replaced it.

**The pipeline** (`run.sh`): `repeat-catalog`, `generate-psps` per sample, then
`estimate-parameters` on the cohort, then `call-from-psps` twice with the same parameters file,
once with `PVC_STRAY_READS=off` and once with `=on`. Contamination is off by default (no
`--sequencing-batches`), so with the term off calling has no contamination term either. With it
on, the background share comes from the stray-read fit.

**Scoring** (`score.py`, `summarise.py`). Calls with FILTER PASS or `.` and the truth are both
split into one record per alternative allele and left-aligned (`bcftools norm -m -any -a`). The
unit is one sample's genotype for one allele. A truth heterozygote with no record, or with a
missing genotype, counts as not found. Each count is kept per sample and per stretch of that
sample: a tile or block heterozygous by design, a stray window, or elsewhere.

## 3. Rate recovery in detail

`rates.py` against each depth's parameters file (§1's table).

- **Contamination (`c`) is overestimated at 10x by about half**: 0.030 to 0.032 for 0.02, and
  0.089 to 0.091 for 0.06. At 30x the estimate is close for 0.02 (0.028 to 0.030) and 0.06 (0.059
  and 0.073), and at 3x it is close but low (0.018 to 0.019, 0.053 to 0.054). This simulation
  contaminates each library with one inbred line, which is homozygous at every site. The model
  draws the contaminant's genotype at each site from the cohort's frequency with no inbreeding, so
  it expects half of the contaminant's alternative alleles in one copy. That would push the fit
  upward. It does not explain why 10x is off and 30x is not, which I have not traced.
- **The site share (`π`)** is recovered at 30x for 0.01 and 0.03, and at 10x for 0.01. It is
  halved at 10x for 0.03, and refused at every depth for 0.003. At 3x the fit keeps no site share
  at all (the cohort mean is 0.0005). That matches tomato1 at about 3x, where 4 of 61 read groups
  kept one.
- **The read-share weights.** At 30x the fit puts 0.62 of the weight on the shares 0.10 and 0.15,
  where 0.61 of the planted windows sit (0.1). It puts 0.31 on 0.20 and 0.25 for the 0.39 planted
  at 0.3 and 0.4, above the fit's ceiling of 0.25. At 10x the weight leans to the top share (0.29
  on 0.25), and at 3x it is near uniform.
- **Contamination at 6 in 100 is partly read as stray sites at 30x** (`π` 0.042 and 0.020 beside
  `c` 0.059 and 0.073). It costs nothing measurable: the two samples keep 134 of 138 true
  heterozygotes, and 21 false heterozygotes remain of 3,819.
- **Samples without stray reads.** In 78 fits (26 samples × 3 depths) `c` is never above zero.
  `π` is above zero once, at 0.0008 (inb05 at 30x, gain 11.3): the inbred class's false
  heterozygotes go from 9 to 7 and its true ones are unchanged. Three fits are refused because the
  sample "supplies most of its own fitted allele frequency" (inb03 at every depth, inb04 at 30x).
  inb03 is the only line homozygous for the 600 kb block.
- **The existing hybrid guard does the work.** Without it, the F1s and the shared-donor mixed
  samples would keep a site share: their first-test gains at 10x are 18.1, 5.7 and 74.9 for the
  F1s and 65.2 and 34.0 for `mos04` and `mos05`. The guard sets their heterozygosity free and
  removes all five.

## 4. Genotypes in detail

`summarise.py` per depth.

### Contaminated samples, per planted rate (2 samples each)

| `c` | | 3x | 10x | 30x |
|---|---|---|---|---|
| 0.005 | true hets found (of 126) | 70 → 70 | 122 → 122 | 125 → 125 |
| | false hets | 420 → 420 | 75 → 44 | 5 → 3 |
| 0.02 | found (of 124) | 66 → 59 | 113 → 99 | 120 → 119 |
| | false | 1,696 → 988 | 1,253 → 197 | 236 → 21 |
| 0.06 | found (of 138) | 73 → 69 | 132 → 117 | 137 → 134 |
| | false | 4,374 → 3,025 | 7,080 → 1,415 | 3,819 → 21 |

Contaminated inbred lines carry few true heterozygotes (about 65 each), so the loss looks large in
proportion. In count it is 29 true heterozygotes at 10x for 6,752 false ones removed: 1 lost for
every 230 removed. All of the 10x loss is in the four samples whose `c` came back 1.5 times too high.
**At 0.005 there is nothing to remove at 30x (5 false heterozygotes with the term off), and at 3x
the fit does not see it.**

### Stray-site samples, per planted share (2 samples each)

| `π` | | 3x | 10x | 30x |
|---|---|---|---|---|
| 0.003 | found (of 155) | 67 → 67 | 149 → 149 | 153 → 151 |
| | false | 38 → 37 | 28 → 28 | 29 → 21 |
| 0.01 | found (of 129) | 73 → 73 | 121 → 114 | 129 → 122 |
| | false | 124 → 124 | 181 → 101 | 216 → 65 |
| 0.03 | found (of 171) | 92 → 92 | 158 → 155 | 169 → 165 |
| | false | 224 → 224 | 328 → 135 | 397 → 66 |

At 30x the term removes 79 in 100 of the false heterozygotes in these 6 samples (642 → 152) for
13 true heterozygotes of 455. The true heterozygotes it loses sit outside the stray windows: a
sample-wide site share also charges the sample's real heterozygotes elsewhere.

### Samples without stray reads

Across the three depths no class of the 26 samples moves by more than 17 genotypes. The largest
moves are at 3x: the F1 hybrids find 7 more true heterozygotes and make 13 more false ones (of
5,419), and the mixed blocks find 17 more true heterozygotes. With the term on, calling at 3x
assembles every row against the loop's frequency and the fitted background shares; that changes
the cohort frequencies other samples are scored against, even where a sample's own rates are zero.

## 5. A sample like SRS1839242

**The question.** tomato2's SRS1839242 is fitted at a background share of 0.061, and its blocks are
mostly "mixed" (22 mixed and 9 heterozygous in the owner's analysis). Could heavy real
heterozygosity in mixed blocks, with no contamination, make the fit hand out a contamination
fraction?

**The simulated cases.** Five samples:

- `mos01` and `mos02`: heterozygous in 60 in 100 of tiles, the second chromosome another inbred
  line's (6,000 to 7,000 heterozygotes, cohort-frequency alleles);
- `mos03`: the same with a private donor (18,000 heterozygotes, alleles no one else has);
- `mos04` and `mos05`: the same with the shared donor (18,000 heterozygotes, alleles at cohort
  frequency 0.1 to 0.2).

**What the fit returns.** At 3x, 10x and 30x every one of them has background share 0 and site
share 0. Their fitted inbreeding coefficients are 0 to 0.34 (mos03 0.90 at 3x). Their calls with
the term on are within 17 genotypes of the term off at every depth (§4).

**What that means.** In this simulation real heterozygosity, however heavy and however common its
alleles, does not produce a fitted contamination fraction. SRS1839242's 0.061 therefore needs
reads from another genome. Two candidates fit "mixed" blocks:

- **contamination by another accession**;
- **a seed lot of two plants sequenced together**: a second genotype at a fixed share of every
  site, which is contamination by another name.

The simulation cannot tell these apart, and it does not need to: in both, the minority reads
are not the plant's own genotype. Whether the owner wants a pooled accession's minority genotype
called is a separate question.

## 6. The one false site share, and a proposed fix that did not work

**The case.** In the round-1 pilot (36 samples, no shared donor) at 10x, `ihb02` came back with a
site share of 0.079 and a gain of 35.5. `ihb02` is an inbred line heterozygous for two blocks
covering 1 Mb (7,280 heterozygotes), and no stray reads were planted. Its inbreeding coefficient
was fitted at 0.000. With the term on it lost 7 of its 7,280 true heterozygotes and made 2 fewer
false ones (52 → 50). The same fit also gave `con005a` (contaminated at 0.005) a site share of
0.019 instead of a background share.

**The proposed fix: a guard for local heterozygosity.** The existing hybrid guard sets the
sample's heterozygosity free genome-wide: one inbreeding coefficient, searched down to −1. A line
homozygous except in a few blocks cannot be described by one coefficient. The fix let each marker
come instead from a heterozygosity-rich stretch, scored with frequency one half and no inbreeding,
mixed with the fitted prior at a share searched over [0, 1]. The site share had to add the same
bar (2.71) over that model too. It ran behind `PVC_STRAY_LOCAL_GUARD=on`. The patch is
`benchmarks/stray_reads_sim/local_guard_not_adopted.patch`; it is not in the tree.

**Measured.**

- **Pilot at 10x, the case it was for:** `ihb02` keeps exactly 0.0787. The fit is identical in
  every read group.
- **Round 2 at 3x, 10x and 30x:** every fitted rate is identical to the fit without it, so no true
  rate was lost. The fit times are 418 s against 440 s at 3x, 410 s against 414 s at 10x, and
  605 s against 1,136 s at 30x. Other work shared the machine, so the 30x difference is load, not
  the guard.

**Why it did not work.** A dump of the evidence for `ihb02`'s 4,453 covered markers shows what
drives the share. 41 markers favour a stray genome by more than 3 to 1. They are sites with a
lopsided minority, such as 10 alternative reads of 12, 2 of 11 and 5 of 18. Only 71 markers show
both alleles at all, and 44 of the 58 with 8 reads or more are lopsided (2.9 would be if they were
heterozygotes). So the share is not driven by the sample's heterozygotes, and freeing them changes
nothing. Counted on the VCF, `ihb02`'s lopsided minorities at homozygous sites are no more common
than a clean inbred line's (112 and 14 against `inb05`'s 174 and 18). The only extra is 227
lopsided heterozygotes inside its blocks, about 5 in 100 of them.

**What I have not found** is why this one fit tips over the bar and the others do not. The
fitted inbreeding coefficient of 0.000 for a line that is 83 in 100 homozygous is the first
suspect: it changes every marker's prior and the weight a lopsided site carries. The comparison
that would settle it is the same dump for a clean inbred line and for `ihb02` with its inbreeding
coefficient held at the truth. It was not run. **Not adopted, and the misassignment is open**:
1 in 102 fits of samples without stray reads, costing 1 in 1,000 of that sample's true
heterozygotes.

## 7. One sample

`run.sh single` on `sty03a` (`π` 0.03) and `con06a` (`c` 0.06), each alone, at 10x and 3x. The
fit writes `not_measured = "there is no panel to compare against"` for the read group in
`[stray_reads]`, and calling with `PVC_STRAY_READS=on` writes the same records as with it off (md5
of the records identical in all four runs). The fit log says only "cohort site share 0.0000", and
the call log says nothing about the term. **A user reading the logs alone cannot tell the term was
refused.** The reason is in the parameters file.

## 8. Other things the simulation showed

- **Outbred samples are fitted as inbred under population structure.** The three samples drawn
  with no inbreeding come back at 0.78 to 0.80 in round 2, against 0.28 to 0.29 in round 1. Round
  2 adds the shared donor, which the outbred samples do not carry, so at its sites they look like
  an excess of homozygotes against the cohort's frequency. This is the inbreeding fit, not the
  stray-read term, and it is outside this report's question; the stray-read fit uses this
  coefficient as the sample's prior.
- **Cost.** `estimate-parameters` on 38 samples over 6 Mb: 440 s at 3x, 414 s at 10x and 1,136 s at
  30x wall clock on 4 threads, peak memory 280 to 306 MB. Calling with the term on takes up to 5 s
  longer than off (13.1 s against 12.8 s at 3x, 32.7 s against 30.3 s at 10x, 31.0 s against 25.9 s
  at 30x).
  The laptop's load was 30 to 40 throughout, so these times are rough.

## 9. Files and commands

- `benchmarks/stray_reads_sim/simulate.py`: the cohort (`plan`), each sample's reads (`reads`).
- `benchmarks/stray_reads_sim/run.sh`: plan, reads, mapping, depth ladder, catalog, psps, fit,
  calls off and on, and the single-sample run.
- `benchmarks/stray_reads_sim/run_variant.sh`: a fit and an `on` call under extra environment
  variables (used for the guard of §6).
- `benchmarks/stray_reads_sim/score.py`, `summarise.py`, `rates.py`: scoring, the per-class
  tables, and fitted against planted rates.
- `benchmarks/stray_reads_sim/local_guard_not_adopted.patch`: the guard of §6 with the marker dump
  used to diagnose it.
- Runs (not committed) in the worktree's `tmp/srsim2/` (round 2) and `tmp/srsim/` (the pilot):
  `runs/<depth>/params.toml`, `calls_{off,on}.vcf.gz`, `score_{off,on}.tsv`, `params_guard.toml`,
  `single_<sample>/`; the pilot's `runs/10x/params_r1_{base,guard}.toml` and `dump_ihb02.tsv`.

To rerun, with the reference stretch at `<work>/sim/reference.fa`:

```text
run.sh <work> <pvc> plan; run.sh <work> <pvc> reads; run.sh <work> <pvc> ladder; run.sh <work> <pvc> catalog
for d in 10x 3x 30x; do for s in psps fit call; do run.sh <work> <pvc> $s $d; done; done
uv run python score.py <work>/sim <work>/sim/reference.fa <work>/runs/<d>/calls_<arm>.vcf.gz <work>/runs/<d>/score_<arm>.tsv
uv run python summarise.py <work> 3x 10x 30x
uv run python rates.py <work>/sim <work>/runs/<d>/params.toml
```
