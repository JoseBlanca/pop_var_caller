# How an STR record that holds a flank variant should be written (2026-12-02)

**The question.** Since fix A (merge 67562442) pvc calls each STR repeat together with up to six
reference bases on each side of it (the *window*), and writes the result as one record. A SNP or a
small indel within six bases of a repeat is therefore written as part of the STR record's alleles,
not as a record of its own. At chr1:15,977,333 on HG002, for example, fix A writes

    chr1 15977333 TCTTTCTTTTTTTTTTTTTTAGATGG  TCTCTCTTTTTTTTTTTTTTAGATGG,TCTCTCTTTTTTTTTTTTTTTAGATGG  1/2

where the GIAB truth writes a homozygous SNP (`T>C` at 15,977,336) and a heterozygous one-base
insertion in the T run. Both describe the same two DNA sequences, but a tool that compares
variants one record at a time (bcftools `isec`/`annotate`, a GWAS pipeline joining on
`CHROM:POS:REF:ALT`, the suite's per-tract scorer) does not find the SNP or the insertion in the
first spelling. This report asks which output form keeps what the joint call gains while letting
such tools read it, builds five forms and measures them.

**Answer.** Write each window record as **separate records — one over the repeat, one for each
flank base that changed — with every record trimmed to its changed bases, and phased together
where a sample is heterozygous in two of them** ("split and trimmed" below). On HG002 at 30× it:

- lets a one-record-at-a-time comparison find 532 more of the truth's SNPs (9,690 against 9,158)
  and 498 more of its indels (9,216 against 8,718), which brings the SNPs back to where they were
  before fix A (9,634) and the indels to within 81 of it (9,297);
- removes most of the 400 extra false indel calls that the benchmark suite's vcfeval reported
  after fix A (1,472 at 30×, against 1,954 for fix A's form and 1,554 before fix A); most of them
  were the window record reaching across the edge of an evaluation region (§3.4);
- scores 163 of the 198 tracts that the suite's per-tract scorer marked wrong after fix A while
  vcfeval called them right, against 0 for fix A's form. With that scorer's corrected readout
  (`--tract-readout covering`, branch cq-fix-a-tr-regression) fix A's own form already scores 186
  of them, so this is no longer a reason to change the form; under the corrected readout the split
  scores the same homopolymer tracts as the joint form and 30 fewer longer-repeat tracts at 30×
  (2,964 against 2,994), all of them tracts the truth spells differently near the repeat's edge
  (§3.6);
- leaves every haplotype-level score unchanged (the haplotypes over each tract ±15 bases and the
  atomised score agree within 5 tracts), which is the check that nothing the joint call decided
  was lost.

It costs about 4% more records (21,180 against 20,342 at 30×) and the file is 11% smaller (the
six flank bases are no longer repeated in every allele). It gives up three things (§5): the repeat
record's `REF` no longer spells the whole repeat (`REPCN`, `RU` and `PERIOD` still do), each
record's `PL` is a summary of the joint likelihoods rather than the joint likelihoods themselves,
and 96 false flank SNPs that fix A hid inside STR alleles at 30× now show as false SNP calls of
their own. About 4% of window records (354 of 8,907 at 30×), those with an indel in a flank,
stay joint, trimmed.

## 1. The forms

All forms carry the same calls; they differ only in how the window record is written. Every
form was produced from the same pvc run: a build of `main` (9cf8421b) that also writes, on every
window record, where the repeat lies inside the window and each allele's repeat part (§1.3). The
forms are then written from that VCF by `record_form.py` (beside this report), so their
differences are the output form alone. One form, the split, was also built inside pvc (§4).

### 1.1 What was compared

| form | what a window record becomes |
|---|---|
| **joint** (fix A, `main`) | one record over the whole window, as now |
| **trimmed joint** | the same record with the bases all its alleles share at either end removed, keeping one base where an allele would be empty (the usual VCF trimming); at chr1:15,977,333: `TTC > CTC, CTCT` at 15,977,336 |
| **joint + repeat alleles in INFO** | the joint record, plus `REPSTART`, `REPEND` (the repeat's reference span) and `REPSEQ` (each allele's bases between the window's two flanks) |
| **split** | a repeat record over the repeat proper, `REF` its reference bases, alleles the distinct repeat parts, `REPCN` as an STR segment wrote it before fix A; plus one record per flank base where some allele differs from the reference |
| **split and trimmed** | the split, each record then trimmed as in the second row: at chr1:15,977,333, `T>C` at 15,977,336 (`1/1`) and `T>TT` at 15,977,339 (`0/1`) |
| *split with flank indels* | the split, where a record with an indel in a flank is also split, by aligning each allele to the window's reference |

`bcftools norm -f` (trim and left-align every record) applied to the joint form was also scored;
it scores as the trimmed joint form does, within 10 at every count, and is not shown.

### 1.2 How a split record is built from the joint record

A window allele is cut into its left flank (its first *L* bases, *L* the window's left flank
length), its repeat part, and its right flank (its last *R* bases), as candidate selection cuts it.

- **Alleles.** The repeat record's alleles are the distinct repeat parts, the reference's first; a
  flank record's alleles are the distinct bases in that column. Two window alleles that differ only
  in a flank become one repeat allele. **A multi-allelic window gives a multi-allelic repeat record
  and, where two alleles carry different bases in one flank column, a multi-allelic SNP** (`T>A,G`).
- **Genotype.** Each window allele a sample carries, replaced by its part.
- **Phase.** Where a sample is heterozygous in two or more of a window's records, those records
  are written phased: `a|b`, copy 0 holding the parts of the window genotype's first allele, and
  `PS` the position of the sample's first heterozygous record of the window. A sample homozygous in
  a record, or heterozygous in only one, is written unphased. The phase is the joint call's, not a
  read-backed one: it says which flank variant the caller put on the same haplotype as which
  repeat allele, which is exactly what the joint record said. At 30× 939 records gain a phase this
  way.
- **`GP`**: each record genotype's probability is the sum of the window genotypes' that become it,
  which is the exact marginal probability. **`GQ`** follows from it, so it is at least the window
  record's `GQ`.
- **`PL`**: each record genotype takes the best likelihood of the window genotypes that become it
  (a profile, not a sum: a sum needs a prior over the other parts, which the file does not hold).
- **`AD`**: the window alleles' reads, summed over those that become each allele. Built inside pvc
  (§4), a flank record counts instead every read that holds the flank whole, including reads that
  stop inside the repeat; at chr1:15,977,336 that is 15 reads against 10.
- **Site quality** (`QUAL`): how unlikely it is that no sample carries a non-reference allele of
  this record, from the summed probabilities, capped at the window record's `QUAL`. At
  chr1:15,977,333 the insertion gets 27.6 where the window record had 253.2; the 253 came from the
  homozygous SNP, which keeps it.
- **`FILTER`, `PARALOG_LR`, `PARALOG_POST`**: the window record's (but see §2.1 for the
  hidden-duplication filter).
- **`STR`, `RU`, `PERIOD`, `REPCN`**: on the repeat record only. A window with one run writes
  `REPCN`, as the segment did before fix A; a window with several runs keeps `REPCNB`.
- **A record that varies in no allele is not written.** A window whose variation is all in a flank
  writes no repeat record, as a repeat with no variant was not written before fix A.

**Two flank variants.** In the split forms each flank base that changes is its own record, so two
SNPs two bases apart become two phased SNP records. (pvc's existing flank records, written for the
hidden-duplication filter, are one record per side trimmed to the changed columns; §4 uses those,
and two SNPs then become one record such as `ACG>TCA`. The recommended form writes one record per
base.)

**A flank indel.** An allele with a base inserted or deleted in a flank has no clean cut: its
first *L* bases hold a repeat base. Such a record is written joint, trimmed. That is 209, 321, 354
and 341 window records at 5×, 10×, 30× and 50× (3.6% to 4.0%). Splitting them by aligning each
allele to the reference (the italic form) scores 13 more of the 198 tracts at 30× and finds 71
more truth SNPs, but 36 fewer truth indels than the split and trimmed form (§3.1) and writes 77
more unmatched indel calls; it is not recommended without a closer look.

**When a split is refused** and the record is written joint and trimmed: no clean cut (above);
a record widened over generic records (fix A's edge-deletion merge, which carries no window cut);
and an empty repeat part where the base before the repeat itself varies, which would need two
records to describe one base.

### 1.3 The annotation, as a form of its own

`REPSTART`, `REPEND` and `REPSEQ` (src/vcf/encode.rs, `repeat_proper`) are the information the
split needs. Written into every window record they are also the third form: the joint record,
plus enough for an STR-aware reader to recover the repeat-only alleles. They do nothing for a tool
that compares records one at a time, and every score below is unchanged by them. They cost 15% of
the file at 30× (1,231,253 bytes against 1,066,473), because `REPSEQ` spells every allele's repeat
again.

## 2. What the split does to the parts of pvc around the output

### 2.1 The hidden-duplication filter

The filter judges a record on its reads: how many show the reference and how many an alternative,
against how many a single-copy locus should have. A window record is judged whole.

**Recommended: keep judging the window record whole, and split after the verdict.** The window's
reads are the evidence the call was made on, and a flank SNP judged alone has fewer of them.

- The window record is kept: its pieces are written with its verdict.
- The window record is flagged, drop mode: as now. The repeat record goes with it, and the flank
  SNPs are written by the existing flank records (src/run/paralog_filter/flank_changes.rs), each
  judged on its own reads.
- The window record is flagged, tag mode: the repeat record is written tagged; the flank pieces
  are the existing flank records, judged on their own reads. They replace the split's own flank
  records rather than being written beside them, which today's tag mode does (both a tagged
  window record and its flank records) and the split cannot (two records at one position).

The build inside pvc (§4) did something simpler: every flank piece judged on its own reads, kept
or not. On HG002 (one sample) it changed little: 69 records dropped against 71.

**Not measured**: tomato, where the filter flagged 49 window records with a flank change in the
earlier fix A reports; that is where these rules matter.

### 2.2 Phase from reads

pvc phases heterozygous records from reads that span two of them, after encoding. STR records and
flank records carry no read alleles, so it never phases them; but it writes `.` into the `PS` of
every column it did not phase itself, which would erase the split's phase. The build in §4 changes
that one line to keep a `PS` already written (src/vcf/read_phase_stage.rs, `with_phase`).

### 2.3 Refinement and imputation (`--refine-genotypes`, off by default)

Refinement rewrites the genotype of each written record from its neighbours' evidence, record by
record, and writes its own phase. Applied to split records it would refine the repeat and its flank
SNP independently, and could give a sample a flank SNP and a repeat allele that no window allele
carries together, or drop one of them.

**Recommended: split as the writer's very last step**, after refinement and after phase from
reads, from the encoded line. Refinement then refines the joint record, as now, and the split
writes what it decided. `record_form.py` shows the split can be made from the line alone, given
the three annotation fields of §1.3, which the line would carry until the last step and then
drop (or keep, for STR tools). The cost is that the flank records' `AD` is the window alleles'
reads (as in §1.2), not the reads over the flank. The build in §4 splits earlier, in the
filter's first pass, and does not handle refinement.

### 2.4 Psp mode, the gate's byte-identity, and the spec

The split acts on finished records, so psps, parameter files and the fit are unchanged. Every VCF
changes, so the gate's digests and src/cli/cross_platform_digests.rs need re-recording.
doc/user/vcf.md ("STR records") and doc/devel/ng/spec/vcf_output.md need the form written down.

## 3. Measurements on HG002

HG002 at 5×, 10×, 30× and 50× over the GIAB tandem-repeat benchmark v1.0.1 (50,000 regions,
6.09 Mb), one sample, called as the fix A reports did (`hg002_run.sh`: `--defaults`,
`--call-satellites`, refinement off, two threads). The four depths are one sample's subsamples, so
the series covers depth, not cohort size. Scorers (`score.sh`):

- **the per-tract scorer**, benchmarks/lib/tract_qual_experiment.py unmodified: tracts whose own
  bases come out right, and tracts right over the tract ±10 bases;
- **the atomised score** and **haplotypes over tract ±15** (two_alignments_common_scoring), which
  rebuild each haplotype from all nearby records and so do not depend on how records are spelled;
- **vcfeval** as the suite runs it (PASS records carrying a variant, `--ref-overlap`, the 50,000
  regions), genotype match and allele match, split into SNPs and other records by allele length;
- **one at a time** (`exact_match.py`): truth and calls both through `bcftools norm -f -m -any`
  (split multi-allelic records, trim, left-align), then matched on `CHROM:POS:REF:ALT`, as a tool
  joining records would. A truth variant is *found* if a PASS call carries the same allele, *same
  dosage* if the sample has as many copies of it.

Full tables at every depth: `results/hg002_all_forms.md` (`before fix A` is `main` at c72e8e66,
the calls the fix A reports used).

### 3.1 The headline at 30×

| measure (30×) | before fix A | joint (now) | trimmed joint | split | **split and trimmed** | split with flank indels |
|---|---|---|---|---|---|---|
| the 198 tracts, scored right by the per-tract scorer | 192 | 0 | 0 | 163 | **163** | 176 |
| per-tract scorer: tracts right, homopolymer / longer (of 3,944 / 3,397) | 3,545 / 2,922 | 3,490 / 2,888 | 3,490 / 2,888 | 3,584 / 2,872 | **3,584 / 2,872** | 3,607 / 2,879 |
| … right over tract ±10 | 3,556 / 2,948 | 3,587 / 2,990 | 3,587 / 2,990 | 3,605 / 2,989 | **3,605 / 2,989** | 3,604 / 2,988 |
| atomised: tracts with every change within 10 bases right | 3,611 / 3,008 | 3,661 / 3,053 | 3,661 / 3,053 | 3,661 / 3,053 | **3,661 / 3,053** | 3,661 / 3,053 |
| haplotypes over tract ±15 (15,169 cases, 30,338 haplotypes): right / invented / missed | 29,579 / 605 / 452 | 29,620 / 569 / 422 | 29,622 / 565 / 421 | 29,624 / 562 / 420 | **29,625 / 561 / 419** | 29,624 / 562 / 420 |
| one at a time: truth SNPs found (same dosage) | 9,634 (9,316) | 9,158 (8,829) | 9,205 (8,873) | 9,677 (9,351) | **9,690 (9,364)** | 9,761 (9,425) |
| … truth indels found (same dosage) | 9,297 (8,913) | 8,718 (8,371) | 9,084 (8,729) | 9,200 (8,851) | **9,216 (8,868)** | 9,180 (8,828) |
| … SNP calls / indel calls matching no truth variant | 868 / 2,810 | 840 / 2,866 | 829 / 2,992 | 1,123 / 2,828 | **1,117 / 2,849** | 1,143 / 2,926 |
| vcfeval genotype match, SNPs: false / missed | 921 / 11,270 | 877 / 11,129 | 932 / 11,129 | 1,055 / 11,060 | **1,079 / 11,058** | 1,074 / 11,042 |
| … indels and other records: false / missed | 1,554 / 2,263 | 1,954 / 2,145 | 1,463 / 2,145 | 1,834 / 2,117 | **1,472 / 2,117** | 1,874 / 2,106 |
| records | 20,375 | 20,342 | 20,342 | 21,180 | **21,180** | 21,423 |
| file size, bgzip, bytes | 994,692 | 1,066,473 | 953,054 | 982,657 | **946,933** | 985,352 |

(The joint record with the repeat alleles in INFO scores exactly as the joint form on every row,
at 1,231,253 bytes.)

### 3.2 The 198 tracts

These are the tracts the benchmark run of 2026-12-02 found right before fix A and wrong after,
where vcfeval found no error (`tmp/bench_rick_2026-12-02/fixA_right_before_wrong_after.30x.vcfeval.tsv`
in the main checkout). The per-tract scorer reduces each record to one edit against the reference
and reads only the tract's own bases; a window record whose edit starts at a flank SNP before the
tract puts all its bases outside the tract, so the tract reads as having lost its insertion. The
split writes the flank SNP and the repeat change apart, and 163 come right (176 with flank indels
split too). Trimming alone does not help: the trimmed joint record still starts at the SNP. With the scorer's corrected readout (§3.6) the joint form already scores 186 of them, and the
split 184: these tracts were mostly the scorer's, not the form's.

Of the 26 still not right after the split, most carry an indel in a flank (left joint) or are
spelled by fix A as a flank SNP plus a repeat change where the truth writes one deletion across
the repeat's end (chr10:56,390,085 is one).

### 3.3 One record at a time

This is the comparison the question was about. At every depth the split forms find more of the
truth's SNPs and indels than the joint form:

| truth variants found, SNPs / indels | 5× | 10× | 30× | 50× |
|---|---|---|---|---|
| before fix A | 6,942 / 5,126 | 8,882 / 7,722 | 9,634 / 9,297 | 9,644 / 9,453 |
| joint (now) | 6,655 / 5,007 | 8,463 / 7,311 | 9,158 / 8,718 | 9,180 / 8,849 |
| trimmed joint | 6,689 / 5,228 | 8,507 / 7,624 | 9,205 / 9,084 | 9,227 / 9,220 |
| **split and trimmed** | **7,005 / 5,314** | **8,947 / 7,749** | **9,690 / 9,216** | **9,715 / 9,364** |

The split also shows SNP calls that match no truth SNP: 277 more than the joint form at 30× (1,117
against 840). Of the 295 such SNPs that only the split writes, 96 have no truth record within three
bases: they are false flank SNPs (the fix A reports counted 77 more false flank variants at 30×
than before fix A), hidden until now inside an STR allele that was itself unmatched. The other 199
sit within three bases of a truth record that writes the same DNA differently, typically a
deletion across the repeat's end.

Before fix A pvc still found 81 more truth indels at 30×. That gap is in the calls, not the form:
fix A spells some repeat-end changes as a flank SNP plus a repeat change (the 199 above), and no
output form re-spells them.

### 3.4 vcfeval, and the indel false calls the suite reported after fix A

The benchmark run reported that fix A raised vcfeval's false indel calls on this ground at 30× from
1,556 to 1,953. The same rise is here (1,554 to 1,954), and it is mostly form:

| indel and other false calls, 30× | all | of which the record crosses the edge of an evaluation region |
|---|---|---|
| before fix A | 1,554 | 73 |
| joint (now) | 1,954 | 623 |
| trimmed joint | 1,463 | 62 |
| split | 1,834 | 445 |
| **split and trimmed** | **1,472** | **68** |

The 50,000 evaluation regions often start or end inside a repeat. vcfeval takes a call record that
overlaps a region; the truth writes the same change as a short record left-aligned onto the base
before the repeat, outside the region, where it is not taken. A call record that starts six bases
before the repeat and runs into the region is then a false call whatever it says (chr1:12,614,697:
the region starts at 12,614,718, inside a 21-base T run; the truth's `CT>C` at 12,614,702 is outside
it). Trimming each record to its changed bases puts it where the truth's record is. That is also why
the untrimmed split (whose repeat record spans the whole repeat) keeps 445 of them.

vcfeval's **missed** counts are the fairer comparison between forms, because they count truth
records, which are the same in every form: the split forms miss 69 to 71 fewer SNPs and 28 fewer
indels at 30× than the joint form, because a joint record that is right about the repeat and wrong
about its flank SNP is all wrong to vcfeval, and a split one is half right. The **false** counts
count call records, so they rise with the number of records: a window record wrong in both its
flank and its repeat is one false call joint and two split.

### 3.5 The other depths

Every row of `results/hg002_all_forms.md` moves the same way at 5×, 10× and 50× as at 30×. The
per-tract scorer's tracts right, homopolymer / longer, joint against split and trimmed: 2,053 /
1,470 against 2,115 / 1,460 at 5×; 2,911 / 2,344 against 2,999 / 2,323 at 10×; 3,547 / 2,926
against 3,643 / 2,910 at 50×. The longer-repeat column loses 10 to 21 tracts at every depth: the
scorer reads only the tract's own bases, and for these tracts the split spelling places part of a
change just outside the tract where the joint spelling placed it inside (chr10:56,390,085). The ±10
reading, which looks a little past the tract, loses 1 to 3; the atomised score loses none.

### 3.6 The per-tract scorer with the corrected readout

Branch cq-fix-a-tr-regression (b8fbd462) gives the per-tract scorer `--tract-readout covering`: it
reads a little more than the tract wherever a record reaches past it, so a record starting at a
flank SNP no longer puts its bases outside what is read. Its scorer, read from that worktree
unchanged, on every form (`score_covering.sh`, `results/hg002_covering_readout.txt`):

| tracts right, homopolymer / longer | 5× | 10× | 30× | 50× |
|---|---|---|---|---|
| before fix A | 1,981 / 1,423 | 2,922 / 2,359 | 3,543 / 2,928 | 3,613 / 2,961 |
| joint (now) | 2,104 / 1,513 | 2,995 / 2,427 | 3,602 / 2,994 | 3,662 / 3,033 |
| trimmed joint | 2,104 / 1,513 | 2,995 / 2,427 | 3,602 / 2,994 | 3,662 / 3,033 |
| split / **split and trimmed** | 2,113 / 1,499 | 3,008 / 2,401 | 3,602 / 2,964 | 3,663 / 3,004 |
| split with flank indels | 2,112 / 1,499 | 3,008 / 2,403 | 3,598 / 2,966 | 3,660 / 3,006 |
| split inside pvc (§4) | 2,113 / 1,499 | 3,007 / 2,399 | 3,602 / 2,963 | 3,663 / 3,003 |

Under this readout the joint form scores 186 of the 198 tracts of §3.2, the split 184. The split
keeps the homopolymers (0 to +13) and loses 14 to 30 longer-repeat tracts at every depth. The
lost tracts are spelled differently, not called differently: the haplotype and atomised scores do
not move. At chr1:195,837,020 the split writes `G>A` at 195,837,020 and a `CA` insertion inside
the repeat, where the truth writes the insertion at 195,837,017 before the same SNP; the
covering readout reads the joint record whole and the split pieces apart. The right-over-±10
reading is unchanged by the new readout (3,587 / 2,990 joint, 3,605 / 2,989 split at 30×).

### 3.7 The trio

GIAB HG002 with its parents HG003 and HG004, the suite's 100 trio regions, called jointly:
742 records, of which 48 are window records. Mendelian errors (a child genotype that cannot take
one allele from each parent): 0 SNP and 1 indel in the joint, trimmed joint and split forms alike.
Too few window records to tell the forms apart; it shows the split writes consistent genotypes
across three samples.

## 4. Built inside pvc, and what it costs

The split form was also built into pvc (src/run/str_record_form.rs), switched on with
`PVC_STR_RECORD_FORM=split`, in the hidden-duplication filter's first pass (and in the writer when
the filter is off). It differs from the recommended form in three ways, all simplifications of the
experiment: its flank records are the filter's existing ones (one per side, not one per base), it
leaves a record it cannot split joint and untrimmed, and it splits before refinement (§2.3). It
refuses 39 more records than the prototype at 30×: a right-flank change on the window's last base,
which the writer's ordering rule does not let it place.

On HG002 at 30× it scores 152 of the 198 tracts (prototype 163), finds 9,549 truth SNPs and 9,176
truth indels (prototype, untrimmed split: 9,677 and 9,200), and writes 20,998 records.

**Cost.** The gate (scripts/code_quality_oracle.sh, three passes, `CQ_BIN` at this build) was run
twice: with the build writing the joint form plus its annotation, and with the same build and
`PVC_STR_RECORD_FORM=split`. Both differ from the baseline in every VCF (14 files), by design; in
neither did two passes of one build disagree. The machine was loaded (1-minute load 7 to 8 from
other sessions), so wall times are not comparable and instruction counts are the measure. The
split costs at most 0.6% more instructions in any step against the joint build (tomato315
call-refined, 545.1 against 541.8 billion; tomato315 call-from-psps +0.4%, tomato16 call-refined
+0.3%, every other step within ±0.2%). The annotation itself changes no step by more than 0.2%
against the gate's baseline. Splitting as a last step on text lines, as recommended, re-parses
each window record's line once; it was not built, but `record_form.py` does the same work.

## 5. What the recommended form gives up

1. **The repeat record's `REF` is no longer the whole repeat.** After trimming, an insertion in a
   15-base T run is `T>TT` at the run's first base. `REPCN` (copies of the unit in each called
   allele), `RU` and `PERIOD` still describe the repeat. A reader that wants the repeat's span can
   be given it in two INFO integers (`REPSTART`, `REPEND`, §1.3) at little cost; `REPSEQ` is not
   needed. The untrimmed split keeps `REF` = the repeat, and pays for it with 362 more false indel
   calls under vcfeval at 30×, all at region edges (§3.4).
2. **The joint likelihoods.** Each record's `PL` is a profile over the window genotypes; the
   likelihood of a particular combination of flank SNP and repeat allele is no longer in the file.
   The called combination is (the phase), and `GP` and `GQ` are exact marginals.
3. **Hidden false flank SNPs become visible ones.** 96 at 30×. They were errors before; they now
   count as false SNP calls instead of as one wrong STR allele.
4. **Flank indels stay joint**: about 4% of window records.

Across the input range: the marginal `GP`, `PL` and `AD` are per sample and per record, so the
work grows linearly with samples and does not depend on depth. At one shallow sample the phase
written is the caller's joint call, not read-backed, and is as uncertain as that call was; `GQ` on
the pieces is at least the window record's. Measured on one sample at 5× to 50× and on a
three-sample trio only; tomato (63 accessions at about 3×) was not run.

## 6. Recommendation

The reason to change the form is what tools outside pvc see — the one-record-at-a-time comparison
(§3.3) and vcfeval (§3.4) — not the suite's per-tract scorer, whose corrected readout already reads
fix A's form right and scores the split 30 longer-repeat tracts lower at 30× (§3.6).

Adopt **split and trimmed**, built as the writer's last step (after refinement and phase from
reads), with the hidden-duplication filter judging the window record whole (§2.1). Before merging:

- build it there (the experiment's pvc build splits earlier and per side, §4);
- run tomato, for the filter rules of §2.1 and for many samples;
- decide whether to keep `REPSTART`/`REPEND` on the repeat record for STR tools;
- re-record the gate's baseline and the cross-platform digests; write the form in doc/user/vcf.md
  and doc/devel/ng/spec/vcf_output.md.

## Files

Beside this report, in `str_record_form_2026-12-02/` (paths inside point at the
`cq-str-record-form` worktree's `tmp/srf/`):

- `hg002_run.sh` — calls HG002 at one depth;
- `record_form.py` — writes every form from a VCF carrying the annotation of §1.3 (`joint`, `trim`,
  `split`, `splittrim`, `splitall`, `splitanchor`, `annot`), with the rules of §1.2;
- `make_forms.sh`, `score.sh`, `vcfeval.sh`, `exact_match.py`, `summary.py` — the forms and the
  scorers of §3; `mendel.py` — §3.7;
- `results/` — the tables.

Code on the branch (not to merge as is): src/vcf/encode.rs and src/vcf/header.rs (the annotation),
src/run/str_record_form.rs, src/run/paralog_filter/pass_one.rs and pass_three.rs (the split inside
pvc), src/vcf/read_phase_stage.rs (keep a phase already written), src/vcf/mod.rs
(`TractAnnotation::repeat_only`).
