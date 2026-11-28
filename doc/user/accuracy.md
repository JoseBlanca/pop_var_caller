# Accuracy

pvc's accuracy has been compared with that of other tools on:

- real human data from Genome in a Bottle (GIAB), and
- simulations.

The tools used in the comparison were:

- GATK 4.6.0.0, HaplotypeCaller and joint genotyping;
- freebayes 1.3.6;
- DeepVariant 1.10.0;
- GLnexus 1.4.1;
- HipSTR 0.6.2;
- Beagle 4.1 and STITCH 1.8.5.

## Summary

Each line is one benchmark; the sections below give the full results.

- **HG002, one human genome, 5× to 50×.** DeepVariant makes the fewest errors at 30× and 50×. At
  30× it gets 28,246 variants wrong, pvc 41,653, GATK 46,719 and freebayes 62,721. At 5× pvc
  calls the most false SNPs: 15,236, against 4,726 to 8,239 for the others.
- **The GIAB trio, 452 kb, 5× to about 300×.** At 5× the four callers get about as many
  genotypes wrong, but GATK and DeepVariant leave about 150 SNP genotypes missing and pvc 12.
  From 30× up no caller makes more than 1 Mendelian error, except DeepVariant's 5 at about 300×.
- **Simulated STRs with PCR stutter, 50 samples at 30×.** pvc gets 99% of the variant genotypes
  right and calls 1 false variant per 1,000 reference genotypes; the other four tools get 93% to
  95% right and call 16 to 124.
- **Simulated STRs without PCR stutter.** The callers are closer: at 30× in 50 samples pvc gets
  100% right, the others 94% to 98%. In one sample GATK is level with pvc.
- **GIAB's tandem-repeat benchmark, HG002, 5× to about 300×.** From 5× to 50×, pvc gets 46% to
  89% of the STR genotypes right, DeepVariant 0 to 2 points fewer, and GATK, freebayes and HipSTR
  fewer still. At about 300× DeepVariant and GATK are ahead, 91% against pvc's 90%.
- **Imputation, simulated cohorts of 100 samples a group at 1× to 10×.** In the outbred group at
  2×, pvc misses 1,392 of the variant genotypes with reads, STITCH 1,878 and GATK + Beagle 7,917;
  but pvc calls 348 false variants there, against 123 for STITCH. In the F2 at 1×, STITCH misses
  fewer than pvc, 513 against 1,187. On smaller simulated cohorts, of 10 to 50 samples, the results are in
  [When it runs](neighbour_evidence.md#when-it-runs).
- **Simulated inbreeding, 50 samples, F from 0 to 1, at 3×.** pvc gets 84.6% of the
  non-reference genotypes right, GATK 64.6% and DeepVariant 65.0%. In the outbred group, though,
  pvc calls 1,127 homozygotes heterozygous, GATK 9 and DeepVariant 120.
- **Real tomato data.** There is no truth set for it, so this page gives no accuracy figure for
  it.

## How pvc was run and scored

pvc version 909ea135 throughout, except the imputation section, measured on b25f1b87. Every other tool was run as its documentation recommends, and
freebayes's calls are kept at QUAL ≥ 20.

| results | how pvc was run | how the calls were scored |
|---|---|---|
| HG002 whole genome, GIAB trio | psp mode, parameters estimated from the run's own samples; imputation off; `--call-satellites` (off by default) | pvc_eval 0.1.0 compares each sample's genotype at each locus with GIAB's truth, in its confident regions; only `PASS` calls count. RTG vcfeval 3.13 as a check. Mendelian errors are counted from the calls alone. |
| GIAB tandem repeats | the same | the project's own scorer: both of the sample's sequences over each repeat, compared as repeat lengths |
| simulated STRs | psp mode, parameters estimated, stutter included; imputation off | the project's own scorer: both sequences over the STR and 30 bases either side |
| imputation | psp mode, parameters estimated; imputation forced on (`--refine-genotypes on`), and off for comparison | pvc_eval, each sample's genotype split by whether it had reads |
| simulated inbreeding | psp mode with F estimated; psp mode with F = 0.9 stated; direct mode with `--defaults` (F = 0); imputation off; `--call-satellites` | each sample's genotype at every planted SNP |

`--call-satellites` makes pvc call the SNPs and short indels inside repeats longer than 100
bases, which it otherwise leaves uncalled, so that the comparison covers the same ground as the
other callers.

## HG002, whole genome

GIAB sample HG002 over chromosomes 1 to 22 (2.9 Gb), scored against GIAB's v4.2.1 truth set in
its confident regions. The reads were downsampled at random from GIAB's 300× data to 5×, 10×, 30×
and 50×. pvc version 909ea135.

![False positives against false negatives in HG002 over chromosomes 1 to 22, 5× to 50×: SNPs, and indels, STRs and complex variants together](figures/errors_giab_genome_scatter_snps_other.svg)

*Each line corresponds to one caller, joining its results from 5× to 50×; the size of each mark
is the read depth. The axes are on a log scale. The bottom-left corner is the best.*

**SNPs**

| depth | pvc: false · missed | GATK: false · missed | freebayes: false · missed | DeepVariant: false · missed |
|---|---|---|---|---|
| 5× | 15,236 · 792,885 | 6,674 · 805,833 | 4,726 · 1,025,646 | 8,239 · 764,125 |
| 10× | 10,078 · 194,707 | 10,409 · 174,078 | 4,056 · 352,568 | 9,194 · 146,913 |
| 30× | 4,869 · 24,421 | 13,936 · 18,921 | 5,882 · 28,065 | 5,235 · 16,151 |
| 50× | 4,174 · 18,892 | 15,830 · 15,696 | 6,854 · 18,649 | 3,691 · 13,741 |

**Other variants**

| depth | pvc: false · missed | GATK: false · missed | freebayes: false · missed | DeepVariant: false · missed |
|---|---|---|---|---|
| 5× | 3,119 · 244,409 | 2,343 · 254,179 | 1,335 · 314,752 | 2,924 · 235,614 |
| 10× | 3,811 · 81,070 | 3,219 · 89,740 | 1,302 · 148,283 | 3,869 · 68,083 |
| 30× | 1,403 · 10,960 | 2,474 · 11,388 | 1,786 · 26,988 | 842 · 6,018 |
| 50× | 1,009 · 6,977 | 2,904 · 5,522 | 2,227 · 14,520 | 520 · 3,418 |

*A false variant is a variant called where the truth is reference; a missed variant is one where
the truth has a variant and the call does not give its genotype. There were about 2,984,000 true
SNPs and about 708,000 other true variants: indels, STRs and complex variants (740,000 to 758,000
for freebayes, which writes nearby SNPs and indels as one complex record).*

The same counts as recall and precision. **Recall** is the share of true variants whose genotype
the call gives. **Precision** is the share of the variants called right among those called right
or called where the truth is reference; a wrong genotype at a true variant counts against recall
only, so this precision is a little higher than hap.py's or vcfeval's. Each cell gives recall,
then precision:

| depth | variants | pvc | GATK | freebayes | DeepVariant |
|---|---|---|---|---|---|
| 5× | SNPs | 0.734 · 0.993 | 0.730 · 0.997 | 0.656 · 0.998 | 0.744 · 0.996 |
| 10× | SNPs | 0.935 · 0.996 | 0.942 · 0.996 | 0.882 · 0.998 | 0.951 · 0.997 |
| 30× | SNPs | 0.992 · 0.998 | 0.994 · 0.995 | 0.991 · 0.998 | 0.995 · 0.998 |
| 50× | SNPs | 0.994 · 0.999 | 0.995 · 0.995 | 0.994 · 0.998 | 0.995 · 0.999 |
| 5× | other | 0.655 · 0.993 | 0.641 · 0.995 | 0.58 · 0.997 | 0.667 · 0.994 |
| 10× | other | 0.885 · 0.994 | 0.873 · 0.995 | 0.80 · 0.998 | 0.904 · 0.994 |
| 30× | other | 0.985 · 0.998 | 0.984 · 0.996 | 0.96 · 0.998 | 0.992 · 0.999 |
| 50× | other | 0.990 · 0.999 | 0.992 · 0.996 | 0.98 · 0.997 | 0.995 · 0.999 |

*freebayes's recall on the other variants has two digits only, because its number of true
variants is known only to lie between 740,000 and 758,000.*

DeepVariant makes the fewest mistakes at 30× and 50×, and pvc the next fewest. At 5× pvc calls
the most false variants. At 10× it calls about as many as GATK and DeepVariant, but misses more
SNPs than both.

## The GIAB trio

The child HG002 and the parents HG003 and HG004, called together over 100 regions (452 kb) where
the truth sets of all three are confident. Counts are summed over the three samples. pvc version
909ea135.

![False positives against false negatives in the GIAB trio, called jointly, at 5×, 10×, 30× and about 300×: SNPs, and indels, STRs and complex variants together; below them, the genotypes left missing](figures/errors_giab_trio_scatter_snps_other.svg)

*Each line corresponds to one caller, joining its results from 5× to about 300×. The size of each
mark is the read depth. The first panel counts the SNPs; the second the indels, STRs (a change in
the number of copies of a repeat unit) and complex variants (several changes written as one
record) together. The bottom panel counts the genotypes the caller left missing (`./.`) at each
depth, all kinds of variant together; a missing genotype is counted only there, not as a false
positive or a false negative.*

At 5× and 10×, pvc gets about as many genotypes wrong as the other callers, but leaves almost
none missing. At 5×, each caller gives the wrong genotype for between about 180 and 260 of the
trio's true SNP genotypes. Besides those, GATK and DeepVariant leave about 150 missing, pvc
about 12. The same holds for the other variants: at 5× each caller gets 45 to 66 wrong, and GATK
and DeepVariant leave another 22 and 37 missing, pvc 1.

**Mendelian errors.** In a trio, a child's genotype must be possible given the parents': a child
`1/1` cannot have a `0/0` parent. A genotype that breaks this rule is a mistake in at least one of
the three, whichever the truth is, so the count needs no truth set.

SNPs:

| depth | pvc | GATK | freebayes | DeepVariant |
|---|---|---|---|---|
| 5× | 68 of 574 | 58 of 428 | 62 of 510 | 61 of 445 |
| 10× | 13 of 649 | 9 of 610 | 10 of 604 | 9 of 621 |
| 30× | 1 of 655 | 0 of 668 | 0 of 626 | 0 of 667 |
| ~300× | 0 of 627 | 0 of 671 | 0 of 640 | 5 of 661 |

Indels:

| depth | pvc | GATK | freebayes | DeepVariant |
|---|---|---|---|---|
| 5× | 13 of 75 | 18 of 60 | 11 of 65 | 9 of 47 |
| 10× | 5 of 82 | 7 of 74 | 4 of 79 | 4 of 69 |
| 30× | 1 of 87 | 1 of 78 | 1 of 102 | 1 of 79 |
| ~300× | 1 of 115 | 1 of 79 | 1 of 92 | 1 of 78 |

At 5× the share of SNP sites with an error is about the same for the four callers: one in seven
to one in nine. Above 5× the error rates fall quickly for every caller, and from 30× up all four
callers have almost none.

The trio's regions are small, 452 kb, so these counts are small too: from 0 to 68 a cell. A
difference of a few errors between two callers says little.

## STRs

### Simulated STRs

The simulation is based on a 4 Mb genomic region with 3,000 STRs, 500 for each motif length from
1 to 6 bases. Reads are drawn from it through a stutter model, then mapped with minimap2. The
simulation is run twice: once with PCR stutter, where a read often gains or loses a repeat unit,
and once with the much lower stutter of a PCR-free library. Each is called with 1 sample and
with 50, at 5×, 15×, 30× and 60×.

pvc version 909ea135 estimated its parameters, stutter included, from the run's own reads.
freebayes's calls are kept at QUAL ≥ 20. HipSTR ran at its defaults.

![False positives against false negatives in simulated homopolymers, 50 samples, with PCR stutter and PCR-free, 5× to 60×; under each, the genotypes left missing](figures/errors_stutter_homopolymers_50s.svg)

*Homopolymers in 50 samples, with and without PCR stutter. Each line is one caller, joining its
results from 5× to 60×. The size of each mark is the read depth. The panel under each counts the
genotypes the caller left missing (`./.`) at each depth; a missing genotype is counted only
there, not as a false positive or a false negative. False positives are counted among the 15,275
reference genotypes, false negatives among the 9,725 variant genotypes. The bottom-left corner is
the best. Both panels have the same log scales. pvc version 909ea135.*

With PCR stutter, in 50 samples, pvc's F1 over all STRs is 0.96 at 15× and 0.99 at 30×; the
others are between 0.83 and 0.94. In one sample pvc also has the best F1 from 15× on. Without
PCR stutter the callers are closer: in 50 samples pvc is ahead by 0.01 to 0.03 from 15× on, and
in one sample GATK is level with it. However, pvc gets these F1 results leaving no genotype
missing from 15× on, while at 30× DeepVariant leaves 3,600 to 12,600 missing and GATK about 370.
DeepVariant's missing genotypes are mostly at homopolymers where the truth is reference.

**PCR stutter.** Share right, then false calls per 1,000:

| samples | depth | pvc | GATK | freebayes | DeepVariant | HipSTR |
|---|---|---|---|---|---|---|
| 1 | 5× | 42% · 4 | 45% · 28 | 28% · 13 | 41% · 47 | nothing called |
| 1 | 15× | 86% · 4 | 84% · 112 | 64% · 41 | 83% · 179 | nothing called |
| 1 | 30× | 96% · 2 | 92% · 174 | 84% · 79 | 91% · 182 | nothing called |
| 1 | 60× | 99% · 1 | 93% · 219 | 93% · 128 | 94% · 88 | nothing called |
| 50 | 5× | 72% · 18 | 45% · 25 | 56% · 88 | 40% · 28 | 62% · 63 |
| 50 | 15× | 95% · 5 | 88% · 92 | 88% · 132 | 85% · 94 | 89% · 30 |
| 50 | 30× | 99% · 1 | 94% · 119 | 95% · 124 | 94% · 80 | 93% · 16 |
| 50 | 60× | 100% · 0 | 96% · 125 | 97% · 121 | 96% · 28 | 94% · 11 |

**PCR-free.** Share right, then false calls per 1,000:

| samples | depth | pvc | GATK | freebayes | DeepVariant | HipSTR |
|---|---|---|---|---|---|---|
| 1 | 5× | 45% · 3 | 44% · 3 | 27% · 2 | 42% · 7 | nothing called |
| 1 | 15× | 90% · 3 | 90% · 3 | 67% · 1 | 89% · 22 | nothing called |
| 1 | 30× | 98% · 0 | 99% · 4 | 89% · 1 | 98% · 11 | nothing called |
| 1 | 60× | 100% · 0 | 100% · 2 | 97% · 1 | 99% · 0 | nothing called |
| 50 | 5× | 75% · 10 | 48% · 2 | 59% · 12 | 43% · 3 | 66% · 22 |
| 50 | 15× | 97% · 1 | 92% · 6 | 92% · 15 | 90% · 7 | 92% · 5 |
| 50 | 30× | 100% · 0 | 98% · 4 | 97% · 7 | 98% · 2 | 94% · 1 |
| 50 | 60× | 100% · 0 | 99% · 2 | 99% · 3 | 98% · 0 | 94% · 0 |

In these tables each genotype is one STR in one sample. Each cell gives two numbers:

- the share of the variant genotypes called **right**: both of the sample's sequences over the
  STR, and 30 bases either side, are the truth's;
- the **false calls** per 1,000 reference genotypes: a variant called where the sample has none.

With PCR stutter, the callers without a stutter model tend to call stutter as variants. At 30× in
50 samples, GATK and freebayes call a variant at about 120 of every 1,000 reference genotypes,
DeepVariant at 80, HipSTR at 16 and pvc at 1. More reads do not help them: GATK's false calls
rise with depth, in one sample from 28 per 1,000 at 5× to 219 at 60×.

Without PCR stutter, every caller makes few false calls, at most 22 per 1,000.

### GIAB STRs

Sample HG002 over the 50,000 regions (6.1 Mb) of GIAB's tandem-repeat benchmark v1.0.1. pvc
version 909ea135.

At each depth, how many of the 6,995 repeats where the truth carries a variant each caller
genotypes right, compared as repeat lengths:

| depth | pvc | DeepVariant | GATK | freebayes | HipSTR |
|---|---|---|---|---|---|
| 5× | 46% | 45% | 39% | 36% | 15% |
| 10× | 70% | 69% | 62% | 56% | 46% |
| 15× | 80% | 79% | 72% | 66% | 61% |
| 20× | 85% | 83% | 77% | 71% | 67% |
| 30× | 88% | 87% | 82% | 77% | 73% |
| 50× | 89% | 89% | 86% | 81% | 76% |
| ~300× | 90% | 91% | 91% | 87% | 77% |

freebayes's calls are kept at QUAL ≥ 20, as in the simulated STRs.

### HG002, whole genome

The STRs of the whole-genome benchmark above, of about 532,600 true STR variants:

| depth | pvc: false · missed | GATK: false · missed | freebayes: false · missed | DeepVariant: false · missed |
|---|---|---|---|---|
| 5× | 2,876 · 191,098 | 1,051 · 204,515 | 745 · 242,144 | 1,922 · 185,459 |
| 10× | 3,487 · 64,801 | 1,447 · 77,050 | 712 · 117,273 | 2,922 · 55,838 |
| 30× | 1,136 · 7,584 | 1,784 · 9,538 | 895 · 21,150 | 590 · 4,310 |
| 50× | 759 · 4,406 | 2,145 · 4,072 | 1,143 · 10,359 | 341 · 2,069 |

pvc calls the most false STR variants at 5× and 10×. DeepVariant makes the fewest mistakes at
30× and 50×.

At 5× and 10× most of the missed STR variants are heterozygotes: few reads cross the STR, so
often only one of the two alleles is seen. Of the 532,600 true STR variants, about 341,300 are
heterozygous and 191,300 homozygous. At 5× every caller misses about half of the heterozygotes
(47% to 63%), but only 12% to 15% of the homozygotes, and 86% to 89% of each caller's missed STR
variants are heterozygotes. About three in four of these (73% to 79%) are called homozygous for
the reference allele. At 10× the callers miss 14% to 31% of the heterozygotes and 3% to 5% of
the homozygotes.

## Imputation: genotype refinement and filling

pvc can use the other samples' haplotypes at the surrounding loci to refine each
sample's genotypes or to fill missing data. It works out which samples' haplotypes the sample's
two copies resemble along the genome, and uses that information as priors. The approach is
similar to that of Beagle and STITCH. The technical pages, and the option that turns it on
(`--refine-genotypes`), call this imputation *refinement*; it is off by default.

Three cohorts are simulated over one 4 Mb genome, with reads mapped by minimap2:

- **an F2**: two inbred parents at 30× and 100 F2 plants at 1×, with one crossover a contig in each
  meiosis, so crossovers are about 80 times denser than on a real tomato chromosome;
- **an outbred population** of 400 samples, drawn with a coalescent simulation (msprime), 100
  samples each at 30×, 10×, 5× and 2×;
- **a selfing population**, the same design with the samples selfed to F = 0.9.

The tools compared:

- **pvc** b25f1b87, with refinement forced on (`--refine-genotypes on`);
- **GATK + Beagle**: Beagle 4.1 (27Jan18.7e1) run on GATK's 4.6.0.0 calls, first to call genotypes from
  GATK's genotype likelihoods, then to phase them;
- **STITCH** 1.8.5, which calls genotypes from the reads at GATK's SNP sites.

Beagle and STITCH were given the simulation's true recombination rate and, in the two
populations, its true effective size. STITCH calls only SNPs, so the tables count SNPs only.

![False positives against false negatives on SNPs for pvc with the refinement on and off, GATK + Beagle and STITCH, in the F2 at 1× and in the outbred and selfing populations at 2× to 30×; under each, the genotypes left missing](figures/errors_refine_sim_snps.svg)

*SNPs only, because STITCH calls only SNPs; genotypes with and without reads summed. GATK alone,
which fills no genotype, is in the tables below; pvc with the refinement off is the paler blue
line. In the F2 each caller is one point, its 100 plants at 1×, and the panel under it has one
column per caller for the genotypes it left missing (`./.`). In the two populations each line is
one caller, joining its groups of 100 samples from 2× to 30×; the size of each mark is the read
depth, and the panel under each counts the genotypes left missing at each depth. A missing
genotype is counted only there, not as a false positive or a false negative. The bottom-left
corner is the best. The axes are on a log scale; in the F2 they start at 100. pvc version
b25f1b87.*

Each table cell gives three counts of one sample's genotype at one SNP, in this order:

- **missed**: the truth has a variant and the call does not give its genotype;
- **false**: a variant called where the truth is reference;
- **no call**: the genotype left missing (`./.`).

Genotypes are split by whether the sample had any mapped read over the SNP. In the 30× groups
every tool makes at most 9 errors of the first two kinds, so those rows are left out.

**F2**, the 100 plants at 1× (37,637 true heterozygous genotypes):

| reads | pvc | GATK | GATK + Beagle | STITCH |
|---|---|---|---|---|
| with reads | 1,187 · 128 · 7 | 9,921 · 169 · 30,827 | 27,161 · 224 · 0 | 513 · 409 · 4,027 |
| without reads | 180 · 13 · 7,251 | 69 · 0 · 45,574 | 18,309 · 172 · 0 | 373 · 227 · 3,185 |

**Outbred population**, 100 samples a group (about 36,500 true heterozygous genotypes a group):

| depth | reads | pvc | GATK | GATK + Beagle | STITCH |
|---|---|---|---|---|---|
| 10× | with reads | 193 · 23 · 0 | 722 · 65 · 3,360 | 190 · 73 · 0 | 265 · 8 · 3,906 |
| 5× | with reads | 556 · 136 · 1 | 5,488 · 209 · 11,144 | 1,786 · 278 · 0 | 946 · 56 · 11,522 |
| 5× | without reads | 4 · 2 · 364 | 1 · 0 · 2,297 | 47 · 6 · 0 | 21 · 1 · 475 |
| 2× | with reads | 1,392 · 348 · 7 | 11,874 · 142 · 24,547 | 7,917 · 498 · 0 | 1,878 · 123 · 28,997 |
| 2× | without reads | 114 · 4 · 3,001 | 18 · 0 · 41,191 | 1,723 · 163 · 0 | 453 · 23 · 10,889 |

**Selfing population, F = 0.9**, 100 samples a group (about 3,500 true heterozygous genotypes a
group):

| depth | reads | pvc | GATK | GATK + Beagle | STITCH |
|---|---|---|---|---|---|
| 10× | with reads | 28 · 10 · 0 | 159 · 59 · 2,057 | 107 · 75 · 0 | 147 · 10 · 1,225 |
| 5× | with reads | 195 · 44 · 0 | 595 · 205 · 4,855 | 584 · 274 · 0 | 538 · 110 · 4,790 |
| 5× | without reads | 2 · 2 · 72 | 1 · 0 · 2,028 | 12 · 7 · 0 | 8 · 5 · 185 |
| 2× | with reads | 384 · 157 · 2 | 1,134 · 152 · 15,866 | 1,815 · 466 · 0 | 959 · 254 · 12,105 |
| 2× | without reads | 80 · 25 · 698 | 13 · 0 · 38,737 | 345 · 130 · 0 | 182 · 36 · 4,422 |

**pvc with the refinement off and on**, the same SNP genotypes, with and without reads summed;
each cell gives the count with the refinement off, then on:

| cohort, depth | missed | false | no call |
|---|---|---|---|
| F2, 1× | 13,468 → 1,367 | 1,792 → 141 | 41,335 → 7,258 |
| outbred, 2× | 12,220 → 1,506 | 797 → 352 | 34,899 → 3,008 |
| outbred, 5× | 5,006 → 560 | 313 → 138 | 1,972 → 365 |
| outbred, 10× | 727 → 194 | 82 → 23 | 59 → 11 |
| selfing, 2× | 1,709 → 464 | 73 → 182 | 32,687 → 700 |
| selfing, 5× | 730 → 197 | 70 → 46 | 1,727 → 72 |

At 30× the refinement changes no count by more than 5.

![pvc's missed, false and missing SNP genotypes with the refinement off and on, in the F2 at 1× and in the outbred and selfing populations at 2×](figures/errors_refine_on_off.svg)

*The table's counts as bars, at each cohort's lowest depth: one panel per kind of error, each with
its own scale, starting at 0. The paler bar is the refinement off, the darker one on. For
reference, the counts are out of 110,300 SNP genotypes in the F2 (100 plants), 266,400 in the
outbred group and 245,200 in the selfing group (100 samples each).*

**Phase**, over all the samples of each cohort. A heterozygote is phased right when its two alleles
are written in the truth's order. A wrong link is a switch between two consecutive phased
heterozygotes of one sample: one copy's alleles cross over to the other. STITCH, as run here,
writes no phase, and GATK phases a few hundred heterozygotes at most.

| cohort | true heterozygotes | phased right, pvc | phased right, Beagle | wrong links, pvc | wrong links, Beagle |
|---|---|---|---|---|---|
| F2 | 37,637 | 26,015 | 6,750 | 5 of 23,683 | 2,100 of 6,387 |
| outbred | 145,951 | 125,916 | 135,247 | 15 of 100,369 | 5,443 of 133,654 |
| selfing | 14,206 | 11,833 | 13,667 | 11 of 10,595 | 236 of 13,006 |

- **With reads, pvc leaves almost no genotype uncalled. It misses the fewest variants in the two
  populations; in the F2 STITCH misses fewer.** In the outbred 2× group pvc misses 1,392 variant
  genotypes, STITCH 1,878, Beagle 7,917 and GATK 11,874; pvc leaves 7 uncalled, against about
  25,000 for GATK and 29,000 for STITCH. In the F2, STITCH misses 513, pvc 1,187 and Beagle
  27,161, but STITCH leaves 4,027 uncalled and pvc 7.
- **Without reads, pvc fills most genotypes and gets few of them wrong; Beagle fills all of them
  and gets more wrong.** In the outbred 2× group pvc leaves 3,001 uncalled and gets 118 wrong,
  Beagle leaves none and gets 1,886 wrong, and STITCH leaves 10,889 and gets 476 wrong. In the F2
  STITCH fills more than pvc, leaving 3,185 uncalled against pvc's 7,251, but gets 600 wrong
  against pvc's 193; Beagle gets 18,481 wrong. GATK fills nothing.
- **In the outbred population pvc calls more false variants than STITCH, but fewer than
  Beagle.** With reads, pvc calls 348 false variants at 2×, 136 at 5× and 23 at 10×; STITCH 123,
  56 and 8; Beagle 498, 278 and 73. The refinement more than halves pvc's false variants: with it
  off, pvc calls 797, 313 and 82. In the selfing population pvc calls fewer than STITCH at 2× and
  5×, 157 and 44 against 254 and 110, and in the F2 it calls the fewest: 128, against 224 for
  Beagle and 409 for STITCH.
- **Beagle phases more heterozygotes; pvc's phase almost never switches.** In the outbred
  population Beagle phases 135,247 of the 145,951 heterozygotes right and pvc 125,916, but Beagle
  switches copies at about 4 links in 100 and pvc at about 1.5 in 10,000 (15 of 100,369). In the F2
  pvc phases 26,015 of the 37,637 heterozygotes right and Beagle 6,750, and Beagle switches at
  about one link in three (2,100 of 6,387).

These results come from 102 and 400 samples at 1× to 30×. They do not show how the refinement
behaves in a cohort of a few samples.

## Simulated inbreeding: does a wrong F cost genotypes?

A caller that assumes every sample is outbred expects heterozygotes in proportions an inbred
sample does not have. At low depth, where a heterozygote and a homozygote can look alike, that
expectation decides many genotypes. pvc estimates each sample's inbreeding coefficient F from
the data and uses it as the genotype prior; GATK and DeepVariant take no F.

The test is a simulated tomato population: 50 samples over 5 Mb of chromosome 1, 10 samples at
each of F = 0, 0.25, 0.5, 0.75 and 1, all called together. Every group has the same SNPs, one
per kilobase, at the same allele frequencies, so F is the only difference between the groups.
Reads are 150 bp PCR-free pairs simulated at 30×, then downsampled to each lower depth. Every
sample has about 5,000 SNP genotypes, about 250,000 in all.

pvc ran three ways:

- **F estimated**, its full pipeline;
- **F = 0**, its defaults, which take every sample as outbred;
- **F = 0.9 stated** for every sample, the opposite mistake for the outbred groups.

pvc version 909ea135.

**pvc's estimate of F.** The mean of the 10 estimates in each group, with the lowest and highest,
against the F the simulation actually produced:

| simulated F | true F | 3× | 10× | 30× |
|---|---|---|---|---|
| 0 | 0.005 | 0.007 (0 to 0.06) | 0.009 (0 to 0.04) | 0.010 (0 to 0.04) |
| 0.25 | 0.252 | 0.237 (0.21 to 0.28) | 0.242 (0.21 to 0.27) | 0.241 (0.20 to 0.28) |
| 0.5 | 0.500 | 0.496 (0.44 to 0.56) | 0.501 (0.46 to 0.53) | 0.499 (0.46 to 0.53) |
| 0.75 | 0.751 | 0.759 (0.73 to 0.79) | 0.753 (0.73 to 0.79) | 0.752 (0.73 to 0.79) |
| 1 | 1.000 | 1.000 (1.00 to 1.00) | 1.000 (1.00 to 1.00) | 1.000 (1.00 to 1.00) |

**Non-reference genotypes right**, over all 50 samples: the genotypes right among those that
carry an alternative allele in the truth or in the call.

| depth | pvc, F estimated | pvc, F = 0 | pvc, F = 0.9 stated | GATK | DeepVariant |
|---|---|---|---|---|---|
| 3× | 84.6% | 79.2% | 83.0% | 64.6% | 65.0% |
| 5× | 94.2% | 92.0% | 93.5% | 85.2% | 85.5% |
| 10× | 99.0% | 98.9% | 98.8% | 97.6% | 97.1% |
| 15× | 99.6% | 99.6% | 99.5% | 99.4% | 98.9% |
| 30× | 99.8% | 99.7% | 99.8% | 99.7% | 99.8% |

**Homozygotes called heterozygous at 3×**, in each group of 10 samples (about 50,000 genotypes a
group):

| simulated F | pvc, F estimated | pvc, F = 0 | GATK | DeepVariant |
|---|---|---|---|---|
| 0 | 1,127 | 1,159 | 9 | 120 |
| 0.25 | 513 | 1,902 | 7 | 226 |
| 0.5 | 40 | 2,599 | 12 | 279 |
| 0.75 | 36 | 3,306 | 15 | 365 |
| 1 | 1 | 4,122 | 15 | 458 |

**Errors at 15× in the two most inbred groups**: each row is one caller, pvc with F estimated,
and its marks count the 10 samples' genotypes of each kind of mistake:

| mark | kind of mistake |
|---|---|
| ✕ | **a variant called where the truth is reference**: a false positive |
| ○ | **the truth has a variant and the call does not give its genotype**: a missed variant, or a heterozygote called homozygous, or the wrong alternative allele |
| • | **no genotype**: the caller left the sample's genotype missing (`./.`) |

![Errors at 15× in the 10 samples simulated at F = 1](figures/errors_inbreeding_f1.svg)

![Errors at 15× in the 10 samples simulated at F = 0.75](figures/errors_inbreeding_f075.svg)

**Errors against F.** Every error in each group, summed over its 10 samples, split into
genotypes called wrong (a variant where the truth is reference, or a variant's genotype wrong)
and genotypes left missing. Each caller has a solid line for its wrong genotypes and a paler,
dashed one for its missing ones. If a caller's model ignored F at a cost, its lines would fall
more steeply with F than another's, or rise. Each depth has its own scale.

![Wrong and missing genotypes against the group's F, at 15× and 30×](figures/errors_inbreeding_by_f.svg)

At lower depths the counts are larger, and pvc makes about half as many errors as the other two,
or fewer. Every error in the group's 10 samples, wrong and missing together:

| depth | F | pvc | GATK | DeepVariant |
|---|---|---|---|---|
| 3× | 0 | 8,167 | 16,637 | 15,186 |
| 3× | 1 | 2,613 | 6,871 | 5,583 |
| 5× | 0 | 3,048 | 7,652 | 7,156 |
| 5× | 1 | 461 | 1,744 | 1,589 |
| 10× | 0 | 461 | 1,282 | 1,363 |
| 10× | 1 | 100 | 347 | 535 |

- **pvc estimates F well even at 3 reads a position.** Each group's mean is within 0.015 of
  the true F at every depth, and every sample's estimate is within about 0.06 of its group's.
- **Assuming the samples are outbred costs pvc genotypes in the inbred ones.** At 3×, with F = 0
  pvc calls 4,122 homozygotes heterozygous in the fully inbred group; with F estimated, 1. The
  cost falls with depth: at 15× it is 30 against 0.
- **Stating a wrong F costs much less than ignoring it.** With F = 0.9 stated for every sample,
  pvc calls 55% of the outbred group's heterozygotes right at 3×, against 71% with F estimated.
  Over all samples it still gets more right than with F = 0 (83.0% against 79.2%).
- **GATK and DeepVariant call few homozygotes heterozygous at 3×, but leave many genotypes
  missing.** In the outbred group at 3×, pvc calls 1,127 homozygotes heterozygous, GATK 9 and
  DeepVariant 120. But over all groups at 3×, GATK leaves 17,955 of the 45,056 heterozygotes without a genotype and
  DeepVariant 15,117; pvc leaves 2,267. Most of the gap at 3× and 5× is these missing genotypes.
  At 30× pvc and DeepVariant get 99.8% right, GATK 99.7%.
- **At 15×, pvc makes the fewest errors in both groups.** Adding the three marks, at F = 1 pvc
  makes 82 errors, GATK 169 and DeepVariant 266; at F = 0.75, 96, 189 and 292. pvc also gets the
  fewest planted SNPs wrong (53 against 102 for DeepVariant at F = 1, 73 against 111 at
  F = 0.75), and DeepVariant calls a variant where nothing was planted 144 and 152 times; pvc
  never does.

