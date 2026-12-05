# Medium indels: letting reads that stop inside the locus count (dvgap-partial, 2026-12-04)

*Fix 2 of `tmp/dv_gap/genome/REPORT.md` §6 (mechanism in §4.2), under `tmp/dv_gap/genome/FIX_BRIEF.md`.
Branch `dvgap-partial` from ef721367 (main plus the SNP shift-check fix). Laptop only, 4 threads a run.
Every baseline number below is ef721367 run by me on the same laptop; no number is copied from another
report. HG002 figures are one sample at 10× or 30×; tomato figures are 63 accessions at a mean of about
10 reads a position (2.4 to 30), and one accession at about 3×.*

## 1. Answer

**Recommended for the rick run: variant 5, `PVC_EXP_PARTIAL=5`, commit 3cfda890.** It adds to the reads
pvc already treats as partial at a medium-indel locus the bases their soft clips carry. It removes about
two in five of the sampled medium indels pvc missed and costs 2 to 3 more instructions in 100. It
makes no new false call on the sampled sites, chromosome 20 or 140 random windows; on the
tandem-repeat benchmark at 10× it adds 13 (§3.4).

- **What it does.** At a generic locus holding an allele 10 or more bases longer or shorter than the
  reference, a read that stops inside the locus keeps the bases the mapper soft-clipped past the point
  where it stopped. A read whose alignment ends just outside the locus but whose clipped bases reach into
  it is added the same way. Both stay *partial* observations: pvc's existing rule for partial reads
  compares their bases with each candidate allele and the reference beside it. No allele is proposed,
  no read becomes a complete read, and the psp format (1.2) does not change.
- **Sampled misses.** Of the 250 medium indels the genome report sampled from those pvc missed and
  DeepVariant called (outside repeat tracts and segmental duplications), 104 are now called right; the
  baseline, rerun here, got 2 right. Scaled to the 912 such misses genome-wide, that is about 380.
- **Chromosome 20 at 30×.** Indel errors fall from 270 to 256: 14 fewer, all in medium and 2–9-base
  indels. SNPs and 1-base indels are unchanged.
- **Tandem-repeat benchmark.** At 30× indel errors fall from 3,405 to 3,379 and missed SNPs by 42. At
  10× indel errors rise from 6,130 to 6,145 and missed SNPs by 17 (§3.4). Tracts right are unchanged at
  both depths, except one more period-2+ tract right at 30×.
- **Tomato cohort.** Medium-indel records rise from 1,464 to 1,540. The new sample genotypes are mostly
  homozygous: heterozygous calls at medium indels fall by 398 and homozygous ones rise by 791. SNP calls
  do not change at all.
- **Cost.** Instructions +2.4% on chromosome 20 at 30×, +0.9% on the tomato cohort, +1.0% on one tomato
  sample at 3×. Peak memory unchanged.

**The pair-HMM the brief proposed works but is not worth it here.** Scoring each read whole against the
candidate haplotypes (variant 1) recovers fewer of the sampled misses (86 against 104) and costs three
times the walk's CPU on chromosome 20 (271 s against 98 s). The partial-read rule pvc already has does
the same job once the clipped bases are given to it.

## 2. What was built

### 2.1 Where the evidence was being lost

At HG002 chr3:72,271,438, a heterozygous 22-base duplication, the locus pvc builds is 27 reference
bases wide because the insertion can sit anywhere along the duplicated unit. Twelve reads cross all
27 positions: 3 show the duplication and 9 the reference, and the heterozygote leads the reference by
3.6 natural-log units, short of the roughly 6 the genotype prior asks for. pvc writes nothing.

Eleven more reads stop inside the locus. Four of them start one base into it with 2 to 22 bases
soft-clipped before their alignment, and those clipped bases are the end of the first copy of the unit:
the duplication. pvc kept only the aligned part of each read, which fits both alleles, so all four said
nothing.

The genome report found the same at its 250 sampled misses: a median of 3 reads show the indel, and 12
of 24 cross the locus whole.

With variant 5 the four clipped reads count for the duplication, and pvc writes 0/1 at QUAL 103.

### 2.2 The change (variant 5)

The walk builds each sample's loci one at a time and releases each as soon as it has passed it. A locus
qualifies when one of its alleles differs in length from the reference by 10 bases or more and at least
one read crossed the whole locus showing it. The 10 is the size class the genome report found
under-supported (§4.2); it is a switch, `PVC_EXP_PARTIAL_MIN_LEN`, not a fitted value.

1. **A qualifying locus is held** until the walk is one read length past it, so that every read whose
   soft clip could reach back into it has been read. Loci closed after it wait behind it, so the output
   order does not change. Reads that left the walk's active set are kept for as long as a held or open
   locus could need them.
2. **Two kinds of read are looked at again:**
   - a read that is partial at the locus, anchored at one border, with a soft clip on the side where it
     stopped;
   - a read whose alignment ends before the locus, or starts after it, with a soft clip reaching into it.
     A read already counted at the locus, or whose mate is, is not added again.
3. **The read's bases from the border it holds** are taken: the aligned bases inside the locus and the
   clipped bases beyond them, each clipped base given the position it would have had. At most the longest
   allele plus 20 bases are kept.
4. **They are kept only if they fit** the reference, or one of the locus's long alleles, exactly:
   - for a read held on the left, the allele followed by the reference after the locus must start with
     the bases;
   - for a read held on the right, the reference before the locus followed by the allele must end with
     them.

   This is the same test pvc's calling step applies to partial reads (`read_likelihoods.md` §5.3). Bases
   that fit neither are left as the walk minted them.
5. **The read stays partial.** Its bases are longer and its witness (which border it touches) is
   unchanged; a read added from its clip alone is given a witness of one position at the border its
   alignment holds. Calling then scores it as it scores every partial read. A partial read counts in the
   genotype likelihood but not in the allele depths, in the two-read bar an allele must clear to become a
   candidate, or in the strand, read-position and base-quality tests that correct the site quality.

Code: `src/locus_generation/pileup/partial_rescore.rs` (the module notes describe all six variants),
`open_record.rs` (`wants_partial_rescore`, `extend_partials_with_clips`), `genome_walk.rs` (the hold).
With `PVC_EXP_PARTIAL` unset the walk is main's: VCF records identical on the sampled sites, and
`cargo test --lib locus_generation::pileup` passes (287 tests, 4 of them new).

**psp mode.** `generate-psps` then `call-from-psps` gives the same VCF as `call-from-alignments` with
the switch on (one tomato sample, 80 regions, byte-identical records). The psps stay format 1.2: what
changed is which bases a partial observation carries.

## 3. Measured

Errors are vcfeval records with the genotype required to match: *false* are records pvc wrote that the
truth does not have, *missed* are truth records pvc did not reproduce. A wrong genotype counts once each
way. Cells are false / missed.

### 3.1 The sampled sites

The genome report's read slices: 2,396 sampled sites, each ±300 bases, scored inside GIAB's confident
regions (2,769 intervals).

| arm | SNP | indel 1 base | indel 2–9 | indel ≥ 10 |
|---|---|---|---|---|
| baseline | 2,023 / 2,149 | 48 / 121 | 49 / 192 | 5 / 277 |
| **variant 5** | **2,023 / 2,149** | **48 / 121** | **49 / 192** | **5 / 173** |
| variant 2 (no fit test) | 2,023 / 2,158 | 48 / 121 | 49 / 192 | 8 / 173 |
| variant 6 (5, and convert) | 2,024 / 2,147 | 42 / 120 | 46 / 192 | 10 / 157 |
| variant 1 (pair-HMM) | 2,024 / 2,158 | 48 / 121 | 49 / 192 | 9 / 188 |

The 250 sampled medium-indel misses, by what pvc had done with each (the genome report's §4.2 table),
and how many each variant now calls right:

| what the baseline did | sites | variant 5 | variant 6 |
|---|---|---|---|
| called the reference | 99 | 55 | 58 |
| called it, then the artifact correction took its quality below 1 | 62 | 46 | 45 |
| wrote a different allele | 44 | 5 | 11 |
| too few reads to propose the allele | 41 | 0 | 7 |
| locus too wide | 4 | 0 | 0 |
| **total** | **250** | **104** | **119** |

No other sampled site changed under variant 5: the SNP false, missed and wrong-genotype sites, the true
SNP calls, and the 200 missed small indels are all as before.

### 3.2 Chromosome 20 at 30×

The whole chromosome, GIAB v4.2.1 confident regions.

| arm | SNP | indel 1 | indel 2–9 | indel ≥ 10 | indel errors |
|---|---|---|---|---|---|
| baseline | 300 / 493 | 40 / 41 | 56 / 69 | 11 / 53 | 270 |
| **variant 5** | **300 / 493** | **40 / 41** | **54 / 68** | **11 / 42** | **256** |
| variant 2 | 300 / 493 | 40 / 41 | 53 / 67 | 11 / 42 | 254 |
| variant 6 | 301 / 493 | 40 / 41 | 53 / 68 | 13 / 41 | 256 |
| variant 1 | 300 / 493 | 40 / 41 | 54 / 68 | 12 / 45 | 260 |

By context (GIAB's union of segmental duplications and low-mappability regions, against the rest):

| arm | SNP, segdup/low-map | SNP, rest | indel, segdup/low-map | indel, rest |
|---|---|---|---|---|
| baseline | 224 / 393 | 76 / 100 | 15 / 39 | 92 / 124 |
| variant 5 | 224 / 393 | 76 / 100 | 15 / 38 | 90 / 113 |
| variant 6 | 225 / 393 | 76 / 100 | 15 / 38 | 91 / 112 |

The 140 random 50-kb windows (7 Mb): variant 5's errors are identical to the baseline's in every class.

### 3.3 The tandem-repeat benchmark (HG002, `hg002_tr`)

| depth | arm | SNP | indel 1 | indel 2–9 | indel ≥ 10 | indel errors | tracts right: homopolymer; period ≥ 2 |
|---|---|---|---|---|---|---|---|
| 30× | baseline | 723 / 10,922 | 256 / 335 | 725 / 756 | 296 / 1,037 | 3,405 | 3,601 / 3,836; 2,945 / 3,313 |
| 30× | **variant 5** | 722 / 10,880 | 256 / 332 | 721 / 752 | 300 / 1,018 | **3,379** | 3,601 / 3,836; 2,946 / 3,314 |
| 30× | variant 6 | 723 / 10,919 | 246 / 333 | 711 / 756 | 326 / 1,006 | 3,378 | 3,601 / 3,836; 2,946 / 3,314 |
| 10× | baseline | 893 / 12,931 | 420 / 921 | 978 / 2,099 | 310 / 1,402 | 6,130 | 2,962 / 3,438; 2,412 / 3,003 |
| 10× | **variant 5** | 893 / 12,948 | 424 / 922 | 981 / 2,100 | 315 / 1,403 | **6,145** | 2,962 / 3,438; 2,412 / 3,003 |
| 10× | variant 6 | 893 / 12,930 | 416 / 921 | 973 / 2,099 | 354 / 1,378 | 6,141 | 2,962 / 3,438; 2,412 / 3,003 |

(The baseline's SNP counts are below the 2026-12-03 brief's: ef721367 is later than 6e3ef365 and carries
the SNP shift-check fix.)

### 3.4 Where variant 5 makes things worse: messy repeats at 10×

At 10× on the tandem-repeat regions variant 5 adds 13 false records; the one it removes is replaced by
another at the same position. The four I examined share one shape. In an impure repeat the reads support a long allele that clears no bar (one
complete read) and a *spelling* of the same haplotype written as substitutions, of the reference's
length, that does (two complete reads). A read's clipped bases fit the long allele and, read against
the reference beyond the locus, the spelling as well. At calling only the spelling is a candidate, so
the clipped reads support it.

- **Example.** HG002 chr18:66,244,969, a GGTA repeat. The long allele is a 16-base deletion with one
  complete read. The spelling is 44 bases with GGTA→GATA changes and two complete reads. Three clipped
  reads fit both, and the 0/1 spelling is written at QUAL 28; it is not in the truth.

Converting such reads into complete reads of the long allele (variant 6) lets the long allele become a
candidate, which helps some of these loci and creates others (10× false medium indels 310 → 354).

### 3.5 Tomato (no truth; behaviour only)

63 accessions over the 80 regions of `benchmarks/tomato1` (8 Mb), `call-from-alignments --defaults`.
Counts are (record, sample) pairs.

| arm | medium-indel records | carriers | heterozygous | homozygous | singleton records | other indel records | SNP records; heterozygous |
|---|---|---|---|---|---|---|---|
| baseline | 1,464 | 22,689 | 9,416 | 13,273 | 125 | 22,142 | 163,342; 290,159 |
| **variant 5** | 1,540 (+76) | 23,082 (+393) | 9,018 (−398) | 14,064 (+791) | 147 (+22) | 22,133 (−9) | identical |
| variant 2 | 1,541 (+77) | 23,101 (+412) | 9,002 (−414) | 14,099 (+826) | 147 (+22) | 22,134 (−8) | identical |
| variant 6 | 1,569 (+105) | 23,560 (+871) | 9,245 (−171) | 14,315 (+1,042) | 145 (+20) | 22,104 (−38) | 163,343; 290,175 |

Of variant 5's 76 new medium-indel records, 51 are carried by more than one accession. The other 25
are singletons, 15 of them homozygous; the 15 I listed show 2 to 14 indel reads, and no reference read at
13 of them. Heterozygous calls go down, not up. Tomato accessions are inbred, so a fall in
heterozygous calls at the same sites is what a correct change should do.

**One accession at about 3×** (SRR7279529, 80 regions, alone):

| arm | medium-indel records | other indel records | SNP records |
|---|---|---|---|
| baseline | 77 | 2,191 | 15,284 |
| variant 5 | 78 | 2,191 | 15,284 |
| variant 6 | 105 | 2,191 | 15,283 |

The fitted arm for the same accession is in §6. The cohort's fitted arm was not run.

### 3.6 Cost

Same laptop, same state, 4 threads; instructions retired from `/usr/bin/time -l`.

| run | baseline: wall s; instructions; peak memory | variant 5 | variant 1 |
|---|---|---|---|
| chromosome 20, 30× | 98.3 s; 2.144 × 10¹²; 172 MB | 98.6 s; 2.196 × 10¹² (+2.4%); 172 MB | 271.5 s; 6.527 × 10¹² (+204%); 190 MB |
| tomato, 63 accessions | 192 s; 7.840 × 10¹²; 9.76 GB | 169 s; 7.908 × 10¹² (+0.9%); 9.74 GB | not run |
| tomato, 1 accession at 3× | 5.6 s; 0.0947 × 10¹²; 435 MB | 5.5 s; 0.0956 × 10¹² (+1.0%); 440 MB | not run |
| 140 random 50-kb windows, 30× | 0.313 × 10¹² | 0.318 × 10¹² (+1.5%) | not run |

Wall time moves by more than the instruction count between repeated runs, so read the instructions.

- **Per sample.** In the tomato cohort the extra work is about 1.1 × 10⁹ instructions per accession
  over 8 Mb (68 × 10⁹ over 63). At 30× on chromosome 20 it is 51 × 10⁹, about 2.3 s at the walk's rate.
  Scaled to a 30× genome that is roughly 2 minutes on top of about 80 (an estimate from chromosome 20,
  not measured).
- **How much is done.** On chromosome 20, 3,163 loci qualified and 23,916 reads were looked at again;
  in the tomato cohort, 14,932 loci and 49,049 reads. I did not profile which part of the work costs
  most.
- **Cohort size.** The cost is per sample and per qualifying locus, so it grows linearly with the
  cohort.

## 4. Why the long-repeat Experiment W failed on tomato, and why this does not repeat it

W re-genotyped long impure repeats by scoring whole reads against haplotypes built from the reads
themselves. On tomato its heterozygous calls rose by 40% (by 200% in the fitted arm). The extra calls
came from changes pvc had set aside below its two-read candidate bar: two reads in one sample, or one in
each of two samples, now carried a second haplotype. Its per-locus arm, which proposed nothing new,
still raised heterozygous calls by 7%. One likely reason, which W did not test: its pair-HMM priced an
indel in a read at a sequencing gap rate, far below the rate at which reads slip in those repeats.

Variant 5 avoids both causes:

- **It proposes nothing.** The candidate bar sees exactly the complete reads it saw before, because an
  extended read stays partial.
- **It prices nothing new.** A read's bases are judged by the same exact-match rule as every other
  partial read, and its error is the one the walk already minted for it.

Variant 6, which turns some reads complete, does move the candidate bar. It is the variant that adds 28
medium indels to one accession at 3× and 105 records to the cohort. I do not recommend it without truth
at 3×.

## 5. Variants tried and set aside

| variant | what it does | sampled misses fixed | chr20 indel errors | why set aside |
|---|---|---|---|---|
| 1 | pair-HMM, reads that cross the allele become complete | 86 | 260 | 3× the walk's CPU; it cannot use a read that still stops inside a wide allele, which is the commonest case (chr3:72,271,438's four clipped reads) |
| 1, first form | as 1, keeping the read's own bases even when they spelled no candidate | 87 | — | made a new 11-base allele from reads carrying a neighbouring insertion (chr3:196,591,599); 9 true SNPs lost |
| 2 | every clip added, no fit test | 104 | 254 | 4 new false records on the slices (2 removed), each a spelling supported where the true allele was not a candidate; 9 true SNPs lost at chr3:196,591,600 |
| 3 | 1, then 2 | 120 | — | the cost of 1 |
| 4 | 2, and reads fitting exactly one allele (of any with two complete reads) become complete | 116 | 254 | 7 more false medium indels on the slices; 10× tandem-repeat indel errors +25 |
| 6 | 5, and reads fitting exactly one of the reference and the long alleles become complete | 119 | 256 | moves the candidate bar: +28 medium indels at one 3× accession, untested against truth; 10× tandem-repeat false medium indels 310 → 354 |

## 6. The range

- **One sample.** HG002 is one sample; every human figure above is that case. The change is per read and
  needs no cohort.
- **About 3 reads a position.** At one tomato accession at 3× variant 5 adds one medium indel in 8 Mb. A
  read whose clip carries the indel is as rare at 3× as any read, and at 3× a locus rarely has the
  complete read the rule requires before it looks.
  - **Fitted arm** (parameters estimated from that sample's own psp, then `call-from-psps
    --parameters`): 78 medium-indel records with and without the change; one genotype moves from
    heterozygous to homozygous, and nothing else changes.
- **Hundreds of reads.** Not measured. The hold keeps every read for one read length past a qualifying
  locus, so memory grows with depth; at 1,000 reads a position that is a few thousand reads, a few MB.
- **Thousands of samples.** Each sample is walked on its own, so the cost per sample is what §3.6 gives.

## 7. The other cases the brief asked about (not changed)

- **Homopolymer read-through** (genome report §4.4, chr1:244,961,254). Not this mechanism. The reads
  there cross the locus; the trouble is that the same haplotype is spelled two ways, as a 1-base
  insertion and as a substitution of the next base, and pvc keeps both as candidates. That is the domain
  of `reread_spellings_cut_short`, which deliberately skips 1-base length differences. Variant 5 does not
  look at 1-base indels.
- **STR bundles and period 3–6 tracts** (§3.2). The same idea applies — those loci also rest on a few
  complete reads while most reads stop inside the repeat — but on the repeat-tract path
  (`locus_generation/ssr`), which builds its partial reads its own way, from the flank a read holds.
  Whether its soft-clipped bases reach the stutter model is not something this change touches; it is a
  separate change on a separate path.
- **The remaining sampled misses.** 41 of the 250 never became candidates: the indel had fewer than two
  complete reads. Only a change to the candidate bar reaches them (variant 6 reaches 7). The artifact
  correction still removes 16 of the 62 it removed before.

## 8. Risks

1. **Wrong spellings get support in impure repeats** (§3.4): +15 indel errors at 10× on the
   tandem-repeat regions. The fault is that the right allele is not a candidate; the clipped reads only
   make the wrong one more confident.
2. **The hold changes the walk's order of work.** Loci are released later, never in a different order,
   and with the switch off nothing is held. A region's last loci are re-scored with the reads the region
   holds, not those beyond its end.
3. **Untested:** depths above 30×, read lengths other than 148–150, many read groups in one sample, and
   the trio.

## 9. What to run on rick

Branch `dvgap-partial`, commit **3cfda890**, environment `PVC_EXP_PARTIAL=5` (unset is main's
behaviour). Worth running: the whole HG002 genome at 30× (to check the ~380 estimate and the false-call
count by context), `hg002_tr` at 5× and 300×, the trio, `stutter_sim` (the repeat path is untouched, so its tract scores should not move), `refine_sim` (cohort, low depth), and the tomato panel with the fitted arm.

## 10. My view

Variant 5 is a small, safe gain: it does what the genome report asked for on the cases it described, by
handing pvc's existing partial-read rule the bases the mapper clipped, at no measurable memory and a few
percent of CPU. It is not the 500–900 errors the report estimated: on the sampled misses it reaches 104
of 250, and the misses it cannot reach need either a candidate the reads never proposed or a change to
the two-read bar, which is where W went wrong.

I would not adopt it before the whole-genome run confirms that the false calls stay flat outside the
tandem-repeat ground. I would also not pursue the pair-HMM on the generic path: here it was slower and
found less.
