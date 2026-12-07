# Fix A: reads of a minority allele that map far worse than the sample's other reads (2026-12-05)

*Experimental branch `fixA-on-combined` (6c8fca35, with the fix-B switch in 7020b34f), built on
`dvgap-combined` (08054859: main 07a3b8fa plus fixes 1 and 2). Not merged. Every chromosome-20 figure is
one sample, HG002, scored by vcfeval with the genotype required to match, inside GIAB v4.2.1's
confident regions. The cohort and low-depth checks are the code-quality oracle's tomato cases, which have
no truth set.*

## 1. Answer

**Fix A removes 42 of the 764 SNP errors on HG002 chromosome 20 at 30x, and costs 1 missed indel.** False
SNPs fall from 270 to 236 and missed SNPs from 494 to 486. At 5x it removes 40 SNP errors. In the
tomato cohorts it never makes a homozygous call out of one or two reads; what it does there is drop a
few low-quality heterozygous calls whose variant reads map worse than the reference reads.

**Fix B, admitting reads of mapping quality 5 to 19, adds 10 more SNP corrections on top of A at 30x
and costs 1 more indel error.** At low depth in a single tomato sample it writes 75 new homozygous calls
from two reads each, none of which fix A can examine. I do not recommend B as a default.

**Recommendation:** A is worth a whole-genome run on rick (section 7). B is not, beyond a side arm.

## 2. What the defect is

At a homozygous site in duplicated or low-mappability sequence, a few reads from another copy of the
sequence (a paralog) map here and show the reference base. On HG002 at 30x, the typical such site has 13
variant reads at mapping quality 63 to 70 and 3 reference reads at 24 to 32. pvc calls it heterozygous
(`doc/devel/reports/dv_gap_snp_breakdown_2026-12-05.md` §4.2): 2,342 times genome-wide, against
DeepVariant's 946.

**Why pvc's read model gets it wrong.** The model already uses each read's mapping quality: a read's
error probability is the worse of its base quality and its mapping quality
(`doc/devel/ng/spec/read_likelihoods.md` §3.1). A reference read at mapping quality 28 is therefore
wrong with probability 1.6 in 1,000. Under the homozygous genotype `1/1` each such read is an error,
costing about 7.5 natural-log units; three of them cost about 22. Under `0/1` the 16 reads cost about 11.
The heterozygote wins by about 11 units.

**Why fix 1 does not help.** Fix 1, the read-misplacement term, raises a read's error from the
mismatches the sample's own calls do not explain. The reference reads at these sites carry none (a
median of 0 to 1 each). With no mismatches, a read at mapping quality 24 keeps misplacement odds of
`10^(−2.4) + 10⁻⁴`, about 4 in 1,000, which barely changes its charge.

**Why trusting the aligner's number less does not help either.** The 2026-12-03 analysis found that
changing how much pvc trusts absolute mapping quality changes nothing, because in segmental duplications
the aligner is too confident about every read alike (`tmp/dv_gap/genome/REPORT.md`). What separates
these homozygotes is a **contrast inside one sample at one site**: the reference reads map far worse
than the variant reads at the same position. Among pvc's genome-wide heterozygous calls whose reference
reads are 30 in 100 or fewer and map 15 or more units worse, 810 are truth homozygotes and 59 true
heterozygotes.

## 3. The design

**In words.** A read either belongs to this locus or was placed here from somewhere else. Its mapping
quality is evidence between the two, but only when compared with the mapping quality of reads that do
belong here. The reads of the sample's most-read allele show what belonging here looks like. A read of
another allele whose mapping quality sits far below theirs is more likely to have come from elsewhere.
Such a read says nothing about the genotype, so it should not be able to make one.

**As a formula.** Each complete observation (one allele, one read group, its reads pooled) gets `m`,
the chance its reads were placed here from elsewhere:

```text
m  = π·LR / (1 − π + π·LR)
π  = 10^(−q/10)                        the aligner's own claim, at the observation's mean mapping quality q
LR = f_M(q) / f_L(q)                   how much likelier q is among misplaced reads than among reads that belong here
f_L = normal(mean of the most-read allele's reads,  spread = max(that allele's own spread, 10))
f_M = uniform over 0..60
```

The read model's per-observation term changes from `ln(mixture)` to `ln((1 − m)·mixture + m)`. The
added `m` does not depend on the genotype, so a read with `m` near one counts equally for every
genotype and stops deciding between them.

**Where `m` is zero, the row is unchanged bit for bit:**
- for the reads of the most-read allele, which define the reference;
- for every read when the top two alleles are tied: one variant read and one reference read discount
  nothing;
- where `LR` is 1 or less. At the spread floor of 10, that is any deficit below about 13 units.

**Where it lives.** `src/calling/likelihood/mapping_contrast.rs` computes `m`, from the two mapping-quality
sums every observation already carries in the psp (`mapq_sum`, `mapq_sum_sq`); no format change.
`GenericObservation` gains those two sums. `fill_generic_emissions` fills one `m` per observation, and
`assemble_genotype_log_likelihood_row` uses it. Only the SNP/indel path is affected. Partial
observations, reads that end inside the locus, are not discounted.

**It extends the spec's deferred item rather than inventing a rule.** `read_likelihoods.md` §10 names a
per-read mismapping mixture as the right treatment of a mismapped read, and says it was blocked because
an observation keeps only the sum and sum of squares of mapping quality. A normal distribution's
likelihood needs only those two sums, which is why this form fits the existing evidence. Scoring each
observation at its mean mapping quality keeps the aggregation contract (§2.3): `m` is one number per
observation.

**How it relates to fix 1.** Fix 1 acts per read, in the walk, from mismatches; this acts per sample,
at the locus, from mapping-quality contrast. Fix 1 cannot see the contrast, because at the point it
scores a read the reads have not yet been sorted onto alleles. The two compose: fix 1's larger error
enters the mixture, and `m` sits beside it.

**Experiment switches, not interfaces.** `PVC_FIXA=off` switches the term off; `PVC_FIXA_SPREAD` sets
the spread floor; `PVC_MIN_MAPQ` sets the read filter's mapping-quality floor (fix B). No user-facing
flag was added.

## 4. HG002 chromosome 20

Same inputs and command as `dvgap-combined`'s measurements: the benchmark's 30x BAM,
`call-from-alignments --defaults --call-satellites --threads 4`. Every arm except "main" is the same
binary with different switches.

| arm | SNP false | SNP missed | SNP errors | indel false | indel missed |
|---|---|---|---|---|---|
| main 07a3b8fa (earlier run) | 302 | 493 | 795 | 105 | 163 |
| **dvgap-combined (base)** | **270** | **494** | **764** | **103** | **151** |
| A | 236 | 486 | 722 | 103 | 152 |
| B alone | 274 | 489 | 763 | 105 | 152 |
| A + B | 234 | 478 | 712 | 104 | 153 |
| A, spread floor 7 | 226 | 489 | 715 | 102 | 152 |
| A, spread floor 15 | 253 | 492 | 745 | 103 | 151 |

**What A changed inside the confident regions** (a wrong genotype counts once as false and once as
missed in vcfeval's totals):
- 11 truth homozygotes that pvc had called heterozygous are now `1/1`: 22 errors removed;
- 24 false heterozygous calls are gone. These are the same mechanism in mirror image: the variant reads
  were the minority and mapped far worse than the reference reads;
- 3 true heterozygotes are lost, at 19,6 / 18,5 / 19,5 reference/variant reads, whose variant reads map at
  30 to 36 against 59 to 70 for the reference reads. A fourth record at one of them, an indel, is lost
  with it;
- 1 new false SNP.

**On the genome-wide list.** 29 of the analysis's 1,485 "truth homozygous, pvc heterozygous" sites lie on
chromosome 20. The analysis ran on rick's CRAM, a different alignment of the same reads; on this BAM the
base already calls 13 of them `1/1`, 14 heterozygous and writes nothing at 2. **A turns 4 of the 14 into
`1/1`**, leaving 10.

**The spread floor.** A smaller floor discounts more: 7 removes 7 more SNP errors than 10, and 15 removes
23 fewer. I kept 10, because the floor was not chosen on this sample and the gain from 7 rests on 7 sites
of one chromosome.

**Outside the confident regions,** where nothing can be scored, A removes 257 heterozygous calls and turns
41 heterozygous calls homozygous. 16 of those 41 rest on 1 reference read and 2 variant reads at mapping
quality 20 or more, which at 30x means the rest of the reads were filtered out.

## 5. Low depth and cohorts

**HG002 chromosome 20 at 5x** (the same BAM subsampled to 17 in 100 reads, `samtools view -s 42.17`):

| arm | SNP false | SNP missed | indel false | indel missed |
|---|---|---|---|---|
| base | 3,490 | 19,171 | 929 | 4,116 |
| A | 3,447 | 19,174 | 927 | 4,116 |
| A + B | 3,452 | 19,162 | 928 | 4,112 |

Inside the confident regions A removes 45 false SNPs and creates 2, fixes 4 missed SNPs and creates 7.
Over the whole chromosome it drops 6 true heterozygous calls and turns 2 into `1/1`. Of the 21 calls it
turns into `1/1`, 8 are truth homozygotes, 2 true heterozygotes, and 11 are outside the truth set. 7 of the 21 rest on 1 reference and
2 variant reads; they were already variant calls, and A changed the genotype, not whether a variant is
called.

**At one or two reads of each allele.** A tie for the top allele discounts nothing, so one reference
read and one variant read are scored exactly as before. With two variant reads at 60 and one reference
read at 25, the reference read gets `m` ≈ 0.37. The evidence moves from about 4.8 natural-log units for
`0/1` to about 0.8 for `1/1`: weak either way, so the genotype prior decides and the genotype quality
stays low. A single read can never be discounted against a single read.

**Tomato, from the code-quality oracle** (same binary, `PVC_FIXA=off` against the default; genotype
changes per sample):

| case | what it is | records | genotypes changed |
|---|---|---|---|
| tomato3x | one accession at about 3 reads a position, 400 kb | 246 → 241 | 5 heterozygous calls removed |
| tomato315 | 315 samples at about 3x, 30 kb | 774 → 773 | 1 record removed (with its 264 `0/0` and 48 `./.`); 5 `0/1` → `0/0`; 2 `0/1` → `1/1`, at 1,7 and 1,5 reads |
| tomato63 | 63 accessions at about 10x, two regions | 5,231 → 5,225 | 25 `0/1` removed, 10 `0/1` → `0/0`, 6 `0/1` → `1/1` (at 3,15, 3,12, 2,16, 1,8, 1,11 reads) |
| tomato1 | one accession, 8 Mb | 17,851 → 17,761 | 91 heterozygous calls removed, 9 `0/1` → `1/1` |
| tomato16, hg002 (290x) | | unchanged | none (tomato16's refined output: 1) |

**No homozygous call was made from one or two reads in any cohort.** The 5 calls removed in tomato3x are
typical of what A removes: QUAL 4 to 10, 2 variant reads at mapping quality 37 to 42 against 3 to 6
reference reads at 60, four of them within 13 bases of each other, which is how reads from another copy
look. In tomato315 the refined output (`--refine-genotypes`) changes 1,106 of 243,810 genotypes, nearly
all imputed ones with no reads (`1/1` ↔ `./.`), carried by the 1 record and the frequency shifts.

**A thousand samples.** The comparison is inside one sample and reads nothing pooled, so it is the same
computation at one sample as at a thousand, and it costs one pass over each sample's observations at a
locus. No cohort quantity enters, so a cohort cannot make it fire more or less often.

**B in the cohorts is a different story.** With `PVC_MIN_MAPQ=5`, tomato1 gains 178 homozygous calls,
75 of them from 2 reads and 46 from 3, all newly admitted reads; tomato3x gains 3 homozygous calls from 2
reads each; tomato63 changes 5,346 genotypes. A cannot temper these: where every read shows the variant
there is no minority to discount.

## 6. Risks

- **True heterozygotes whose variant reads map worse.** 3 lost on chromosome 20 at 30x; at 5x, 6 dropped and 2 turned `1/1`. A variant
  near a paralogous sequence variant can make its own reads map worse than the reference reads; A then
  treats them as misplaced. This is the price of the 24 false calls removed by the same mechanism.
- **The spread floor of 10 and the uniform 0–60 are chosen, not fitted.** The floor moves the result
  (section 4). An aligner whose mapping quality runs to 70, or that spreads its values differently, moves
  where `LR` crosses 1. Every number here comes from BWA-style alignments of one human sample and of the
  tomato panel.
- **The most-read allele is the reference for belonging here.** Where a paralog contributes more reads
  than the locus itself, the paralog's allele becomes the reference and the locus's own reads are
  discounted instead. A does not create that error, but it can reinforce it.
- **Calls outside the confident regions move and cannot be scored**: 257 heterozygous calls removed and
  41 turned homozygous at 30x.
- **Partial observations are not discounted.** A misplaced read that ends inside the locus still counts
  fully.
- **The test suite and the cross-platform digests did not change**: their fixtures give every read the
  same mapping quality, so `m` is zero throughout. The two new tests are the only ones exercising `m`.

## 7. Whole-genome run on rick

Branch `fixA-on-combined`, commit 7020b34f. **Fix A is on by default; no flag or variable is needed**, and
the command is the benchmark suite's `pvc_defaults` arm unchanged. Arms worth running:

| arm | environment |
|---|---|
| A (on dvgap-combined) | none |
| base, same binary | `PVC_FIXA=off` |
| A + B (optional) | `PVC_MIN_MAPQ=5` |

The fix-B arm would test whether B's 10 SNP corrections on chromosome 20 hold genome-wide; the tomato
results above argue against making B a default whatever it shows.

## 8. Verification

- `cargo test --lib --tests`: 5,438 library tests and the integration tests pass; clippy is clean on all
  targets.
- New tests: `mapping_contrast::tests` (7: the defect's shape, equal and near-equal mapping quality left
  alone, a tie, the majority never discounted, pooling over read groups, a wide spread discounting less,
  mapping quality 0) and `generic::tests::a_reference_minority_mapping_far_worse_than_the_variant_reads_is_discounted`,
  which checks the row term against the hand-computed `ln((1 − m)·own + m)` and that `1/1` overtakes
  `0/1` only with the contrast.
- Cross-platform digests: unchanged, not re-recorded.

## 9. Files

All under the worktree's `tmp/` (not committed):
- `chr20/run.sh`, `series.sh`, `series5x.sh`, `sites.sh`: the runs and the 29-site check; each arm's
  directory holds its VCF, log and vcfeval output.
- `scripts/diff_arms.py` (errors fixed and created between two arms), `scripts/gt_changes.py` (genotype
  changes with read counts), `scripts/oracle_cmp.py` (tomato comparison).
- `cq_off_outputs/`, `cq_on_outputs/`, `cq_ab_outputs/`: the oracle's outputs for each arm.
