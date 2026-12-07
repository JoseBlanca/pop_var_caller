# The shared-difference rule, built and measured: HG002 at 30x, 10x and 3x, and three tomato cohorts (2026-12-06)

*Branch `foreign-diff`, from `fixA-main` (main plus fix A). Not merged; adoption is the owner's
decision. It builds the removal rule that
[`low_share_hets_linkage_2026-12-06.md`](low_share_hets_linkage_2026-12-06.md) §9 proposed. HG002
figures are one sample, on chromosomes 19–22, scored against GIAB v4.2.1 inside its confident regions.
Tomato figures have no truth. Spec: [`hidden_paralog_filter.md`](../ng/spec/hidden_paralog_filter.md)
§12.*

## 1. Answer

**What the rule does.** It removes a heterozygous call when two or more of its variant read pairs
share one difference from the reference at a position where pvc calls no variant, and the record's
`PARALOG_POST` is at least 1 in 1,000. `PARALOG_POST` is the probability, which the
hidden-duplication filter already writes on every record, that the record comes from a duplicated
stretch. Reads from another copy of the sequence carry that copy's own differences, and reads of a
real variant do not. The rule therefore looks for differences the variant's reads share that no
call explains.

**HG002, every heterozygous SNP call** (false calls removed / true calls removed):

| depth | het SNP calls: true / false | the analysis's rule | branch, analysis's definition of "called" | branch as shipped |
|---|---|---|---|---|
| 30x, chr19 + 21 + 22 | 97,835 / 656 | 173 / 30 | 152 / 15 | **146 / 7** |
| 30x, chr19–22 | 141,851 / 865 | 252 / 37 | 213 / 17 | **205 / 8** |
| ~10x, chr19–22 | 128,810 / 2,145 | 143 / 30 | 127 / 21 | **112 / 21** |
| ~3x, chr19–22 | 43,222 / 1,373 | 20 / 12 | 19 / 7 | **14 / 6** |

- **At 30x the shipped rule removes 205 of the 865 false heterozygous SNP calls on the four
  chromosomes, and 8 true ones.** If the four are typical (6.8 in 100 of GIAB's SNPs, the analysis's
  figure), that is about 2,900 fewer errors genome-wide.
- **At 10x it removes 112 false against 21 true**, and at 3x 14 against 6: at 3x two variant read
  pairs rarely meet over one position.
- **It reproduces the analysis's counting**: where the two read the same calls at the same
  probability, the walk's list and the analysis's Python agree at 292 false and 60 true calls
  removed, and disagree at 11 false and 20 true (§4). It removes fewer calls than the analysis for two
  reasons: it does not count a read pair's mate when the mate starts after the variant, and its
  runs were at the default site-quality floor, which moves `PARALOG_POST` a little.

**"Called" counts a record the hidden-duplication filter flags** (§3.2). The analysis counted it as
no call. Counted that way, on 63 tomato accessions over 80 regions the rule removed 1,407 records,
22 of them with five or more homozygous carriers — and a real variant in inbred lines is mostly
homozygous. Counting flagged records as calls, it removes 924, two of them with five or more
homozygous carriers. On HG002 that costs 15 false calls removed at 10x.

**Tomato.** It removes 9 of 1,787 records in tomato16, 35 of 5,225 in tomato63, 6 of 773 in
tomato315, and 924 of 185,932 in tomato63 over all 80 regions. Nearly all are heterozygous in a few
accessions and homozygous in none, their variant reads map 11 units of mapping quality worse than the
reference reads, and they carry large strand penalties: the profile of reads placed from elsewhere
(§6).

**Real introgressions.** On the coordinator's tomato introgression windows, each sample called alone,
the rule removes 5 of 3,140 heterozygous calls inside heterozygous introgressions (all at one locus),
against 20 of 284 in matched background windows (§7).

**Cost.** About 1 in 100 more instructions; peak memory 3 to 5 MB more on HG002 chr20 at 30x (about
175 against 172 MB), none at 10x, and 8 MB more on 315 tomato samples (520 against 511 MB); psps 0.8
in 100 larger (§8).

**Recommendation.** Adopt it, gated as shipped, once the owner's simulation (§7) has run on this
branch. It removes 26 false heterozygotes for every true one at 30x, 5 at 10x and 2 at 3x, and what
it removes in tomato looks like misplaced reads. It does not reach a duplication whose
differences pvc calls one and all, and outside GIAB's confident regions it removes 2,648 SNP calls on
the four chromosomes at 30x that nothing here can score (§5).

## 2. What was built

The rule needs two things that live in different places:

1. **Which differences a variant's read pairs share** can only be counted where every read's
   differences are seen: in the walk over the reads.
2. **Which of those positions carry a call** is known only once every record exists: in the
   hidden-duplication filter's third pass, which also has `PARALOG_POST`.

So the walk lists and the filter decides.

| step | what it does | where |
|---|---|---|
| the misplacement look-ahead | already compares every read with the reference; now hands each read on with its substitutions at base quality 20 or more | `src/read/misplacement.rs`, `PreparedRead::differences` |
| the walk | files each read's differences under its read pair; at each locus, for each non-reference sequence two or more pairs show, lists the positions within 800 bases where two or more of those pairs show the same base (at most 32, the nearest kept) | `src/locus_generation/pileup/shared_differences.rs`, `SequenceObservation::shared_differences` |
| the psp | a new body field, `observation-shared-differences`; format 1.3, and a 1.2 psp is refused | `src/psp/record.rs`, `src/psp/header.rs` |
| the merge and calling | carry each allele's list per sample (`SampleSupport`), renumber it to the written alleles, and put on the record the list of each sample whose genotype is the reference plus one alternative shown by two or more reads | `src/run/cohort_merge/build.rs`, `src/run/records.rs`, `src/vcf/assemble.rs` |
| the spill | carries the record's lists to the filter; spill format 3 | `src/run/paralog_filter/spill.rs`, `pass_one.rs` |
| pass two | keeps each record's `REF` length beside the contig and position it keeps already | `src/run/paralog_filter/pass_two.rs` |
| pass three | decides: a sample fails when a listed position has no parked record over it; a record goes when its `PARALOG_POST` reaches the gate and at least a quarter of the samples it can judge fail | `src/run/paralog_filter/shared_differences.rs`, `pass_three.rs` |

**Removed or tagged** as the hidden-duplication filter is: dropped by default, written with `FILTER`
`foreignDiff` under `--hidden-dup-tag`. A record the filter flags is not judged again. The run log
gives the rule's count on its own line.

**Two experiment switches**, not an interface: `PVC_FOREIGN_GATE` sets the gate or turns the rule
off, and `PVC_FOREIGN_FLAGGED_CALLED=0` makes a flagged record no call.

**Tests.** 15 new: the walk's list (6: a shared difference listed, one pair's two mates not a share,
the locus and distant positions left out, a later mate left out, one sequence from two read groups,
what the store forgets), the rule (7: a call, a covering record, a flagged neighbour under both
definitions, a window record's flank changes, the cohort quarter, nothing listed, another contig),
the psp and spill round trips with damaged input refused (2); 12 byte fixtures of the psp and the
spill moved with the layouts. `cargo test --lib --tests`: 5,471 library tests and every integration
test passed.
`cargo clippy --lib --tests`: clean. The cross-platform VCF digests were re-recorded after checking
that the new `##FILTER` line alone moved them.

## 3. The choices

### 3.1 Which reads of a pair count

The analysis counted both mates of every variant read pair. The walk hands a locus over once it has
passed it, and the mate that starts after the locus has not reached the walk yet. Holding loci back
until it does would hold every locus behind them, which is memory per sample a cohort of thousands
cannot afford. **The walk counts the reads of a pair that start at or before the locus's last base**:
the read over the locus, and its mate when the mate came first. This depends only on the reads, never
on when the walk handed the locus over, so the list is the same at any thread count.

Measured in Python on the analysis's own inputs, the loss is small (false / true removed at 30x, gate
1 in 1,000, chromosomes 19–22):

| reads of the pair counted | removed |
|---|---|
| both mates (the analysis) | 252 / 38 |
| those starting at or before the variant (built) | 233 / 30 |
| only those over the variant | 200 / 15 |

### 3.2 "A position where pvc called no variant"

Removing a call makes its position uncalled for its neighbours, so a definition read off the rule's
own output would depend on the order calls are decided in. The candidates measured, false / true
removed at gate 1 in 1,000, both mates counted:

| a position is called when | 30x | ~10x | ~3x |
|---|---|---|---|
| the run's output has a record there (the analysis) | 252 / 38 | 143 / 30 | 20 / 12 |
| any parked record covers it, flagged or not | 237 / 23 | 125 / 30 | 14 / 8 |
| the sample's own reads call it by a one-column test (misplacement's "explained") | 157 / 17 | 41 / 8 | 0 / 0 |
| fewer than 20 in 100 of the reads there show it | 242 / 50 | 103 / 32 | 4 / 1 |
| a record with `PARALOG_POST` below the gate covers it (mates as built) | 300 / 661 | 233 / 1,167 | 126 / 3,552 |

- **A per-sample test in the walk does not work.** The one-column test calls a difference shown by 2
  reads of 3 a variant, so at 3x nothing is ever uncalled; at 10x it finds 41 of 143. That is why the
  decision moved to the filter's third pass, where the records exist.
- **"Proposed as a candidate" is not available**: pvc's walk writes every covered position and
  candidates are chosen in the cohort stage, where a paralog's differences shown by 2 reads of 30 are
  proposed too, which would leave nothing uncalled.
- **Discounting neighbours that are themselves suspect fails badly**: a true heterozygote in
  duplicated sequence has duplicated neighbours too.

**The build counts every parked record as a call, flagged by the hidden-duplication filter or not.**
The rule then reads no verdict of the filter's or its own, and the set it judges against is fixed
before any decision. The analysis's definition, where a flagged record is no call, was built first
and measured on the same runs:

| | analysis's definition | flagged records count (shipped) |
|---|---|---|
| HG002 30x, chr19 + 21 + 22 | 152 / 15 | 146 / 7 |
| HG002 30x, chr19–22 | 213 / 17 | 205 / 8 |
| HG002 ~10x, chr19–22 | 127 / 21 | 112 / 21 |
| HG002 ~3x, chr19–22 | 19 / 7 | 14 / 6 |
| tomato63, 80 regions: records removed | 1,407 | 924 |
| … with 5 or more homozygous carriers | 22 | 2 |

On tomato, the analysis's definition removed the few records the filter kept inside stretches where
it flagged nearly everything. At SL4.0ch01:18,837,507 every neighbouring record from 18,837,019 to
18,837,584 but one is flagged; the record is at QUAL 9,963, heterozygous in 8 accessions and homozygous in 11, every read
at mapping quality 60. Whatever that stretch is, removing this record follows from the filter's
verdict on its neighbours, not from its own reads. With flagged records counted as calls it is kept.

### 3.3 One sample to thousands

A read pair belongs to one sample, so the lists are per sample. A record is removed when **at least a
quarter of the samples the rule can judge there fail** (judged: heterozygous for one alternative,
shown by two or more reads), and at least one. At one sample that is the per-sample rule.

The quarter is a choice, not a measurement: behind the gate on HG002, 70 in 100 false heterozygotes
fail at 30x and 45 in 100 at 10x, against 1.4 in 100 true ones at 30x. With a few carriers, one
failing carrier of four removes the record; with hundreds, a real variant whose carriers fail by
chance at 1.4 in 100 is kept, and a duplication whose carriers fail together is removed.

**Pooling across samples is not built.** A paralog's differences sit at the same positions in every
carrier, so ten carriers at 3x would give about the read pairs one sample has at 30x. Pooling needs
each read pair's differences at the decision, not each sample's shared list, and that is a larger
change than this one.

## 4. Reproducing the analysis

Runs: pvc on the analysis's reads, `--defaults --call-satellites --hidden-dup-tag`, gate set to 1 in
10,000 so that both gates can be read off `PARALOG_POST`. Calls are labelled with the analysis's
table (`het_calls_rule.parquet`): true where GIAB has the heterozygote, false where it has no variant.

**The counting agrees.** Over the 30x calls where both runs give `PARALOG_POST` of at least 1 in
10,000 (478 false, 10,462 true), the branch's list and the analysis's Python, counting the same reads
of each pair, both remove 292 false and 60 true calls, both keep 175 false and 10,382 true, and
disagree on 11 false and 20 true.

**The numbers it gives** (analysis's definition of "called", false / true removed):

| depth | gate | the analysis | branch | removed by both |
|---|---|---|---|---|
| 30x | 1 in 10,000 | 327 / 101 | 295 / 70 | 292 / 60 |
| 30x | 1 in 1,000 | 252 / 37 | 213 / 17 | 212 / 16 |
| ~10x | 1 in 10,000 | 220 / 130 | 213 / 103 | 193 / 98 |
| ~10x | 1 in 1,000 | 143 / 30 | 127 / 21 | 122 / 20 |
| ~3x | 1 in 10,000 | 23 / 23 | 25 / 14 | 21 / 14 |
| ~3x | 1 in 1,000 | 20 / 12 | 19 / 7 | 18 / 7 |

Of the 40 false calls at 30x that the analysis removes and the branch does not, 19 are found only
through a mate that starts after the variant (§3.1). Most of the rest sit near the gate: the
analysis ran at `--min-site-quality 0`, which puts more records into the hidden-duplication filter's
fit and moves `PARALOG_POST` — chr19:21,085,606, for example, is at 0.00102 there and 0.00074 here.

**The overfitting check.** With the gate at 1 in 1,000, chromosomes 19 and 22 (where the analysis
chose its threshold) give 115 false against 14 true at 30x, chromosomes 20 and 21 give 98 against 3;
at 10x, 43 against 11 and 84 against 10. The gate of 1 in 10,000 gives 151 / 42 and 144 / 28 at 30x,
92 / 49 and 121 / 54 at 10x: it removes more true calls at 10x than at 30x on both halves, which is
why 1 in 1,000 is shipped.

**chr20 at 30x.** The chr20 BAM the analysis read was deleted with its worktree during this work and
later restored; the shipped rule was run on the restored copy, so its four-chromosome figure uses
the same reads as the analysis. The chr20 runs of §5 read chr20 from the genome CRAM on rick instead,
a different alignment, which is why their counts differ from the analysis's chr20.

**The shipped rule's split** at gate 1 in 1,000, 30x: chromosomes 19 and 22 give 114 false against 6
true, chromosomes 20 and 21 give 91 against 2.

**What the removed calls are**, analysis's definition: at 30x, 209 of the 213 false calls removed lie
in GIAB's low-mappability or segmental-duplication strata, and 13 of the 17 true ones. At 10x the
true calls removed are mostly low-share (16 of 21 below 30 in 100 of the reads) and mostly outside
those strata (16 of 21).

## 5. SNPs and indels on chromosome 20

vcfeval, genotype must match, GIAB v4.2.1 confident regions, chromosome 20 read from rick's genome
CRAM; "flag off" is the analysis's definition of "called".

| depth, parameters | SNPs false / missed: base | flag off | **shipped** | indels false / missed: base | shipped |
|---|---|---|---|---|---|
| 30x, `--defaults` | 196 / 480 | 155 / 486 | **157 / 484** | 115 / 195 | 115 / 195 |
| 30x, fitted | 136 / 578 | 101 / 583 | **101 / 581** | 116 / 219 | 116 / 219 |
| ~10x, `--defaults` | 1,109 / 4,435 | 1,051 / 4,441 | **1,062 / 4,441** | 597 / 1,430 | 596 / 1,430 |
| ~10x, fitted | 834 / 4,992 | 775 / 5,000 | **780 / 5,000** | 545 / 1,517 | 543 / 1,517 |

- **SNPs: 35 to 54 fewer false calls at every setting, for 3 to 8 more missed.** At 30x with fitted
  parameters, 136 false SNP calls become 101 and 578 missed become 581.
- **Indels hardly move**: at most 2 fewer false calls, none more missed. The rule applies to indel
  records as to SNPs, but two read pairs sharing an uncalled difference behind the gate is rarer at
  an indel.
- The fitted parameters were estimated by the base build from the same chromosome's psp, and both
  builds called with that one file.

The first 30x run, before that BAM was deleted (novoalign BAM, defaults, analysis's definition): SNPs
false 236 → 173, missed 486 → 488; indels false 102 → 99, missed 151 → 152. The 66 errors removed
were 63 false SNPs and 3 false indels; the 3 created were 2 true SNPs and 1 true insertion
(chr20:34,985,587).

**Outside the confident regions** there is no truth. There the shipped rule removes 2,648 of 47,536
SNP records on the four chromosomes at 30x (about 1 in 18), against 201 of 223,661 inside. For the
heterozygous ones, DeepVariant's calls on the same reads are a second opinion, not a truth: it calls
the same heterozygote at 815 of 2,648 removed (31 in 100) and nothing at 1,758 (66 in 100), against
3,733 of 5,045 (74 in 100) heterozygotes the rule keeps behind the same gate.

## 6. Tomato

Oracle cohorts, `--defaults --hidden-dup-tag`, about 11 reads a sample at a called record; tomato315
is 315 copies at about 3x. No truth: what follows is what the removed records look like.

| cohort | records not flagged by the filter | removed | het genotypes removed | removed records with any homozygous carrier |
|---|---|---|---|---|
| tomato16 (16 accessions, 100 kb) | 1,787 | 9 | 9 of 844 | 0 |
| tomato63 (63 accessions, 200 kb) | 5,225 | 35 | 180 of 6,034 | 3 |
| tomato315 (315 samples at 3x, 30 kb) | 773 | 6 | 81 of 12,460 | 0 |
| tomato63, all 80 regions (8 Mb) | 185,932 | 924 | 3,587 of 298,243 | 6 in 100 |

- **They are heterozygous in a few accessions and homozygous in none.** Over the 80 regions the
  removed records have a median of 2 heterozygous and 0 homozygous carriers; 94 in 100 have no
  homozygous carrier. The records kept have a median of 1 and 3, and 16 in 100 have none. In inbred
  lines a real variant is mostly homozygous.
- **Their variant reads map worse and lean to one strand.** Median `MQDIFF` (variant reads' mean
  mapping quality minus the reference reads') −11.4 against 0.0 for the records kept; median strand
  and read-position penalty 61 Phred against 21.
- **Spot checks agree.** At SL4.0ch01:3,467,454 in tomato16 the one carrier's variant reads share
  differences at 3,467,427 and 3,467,434 that no record covers; one variant read maps at 29. At
  3,499,324–3,499,665 in tomato63, seven removed records are each heterozygous in 2 to 5 accessions
  and homozygous in none; at five of them the variant reads map 10 to 23 units below the reference
  reads, and all seven carry strand penalties of 74 to 352 Phred.

**Do they cluster, as an introgression would make them?** They cluster, but not in the way an
introgression would. Over the 80 regions, 10 regions of 100 kb hold 475 of the 924 removals, and 16
regions hold 20 or more. Those 16 hold 1,408 to 7,383 records each, against a median of 2,256 over all 80, so
they include the densest; what the rule takes there has the same profile as elsewhere. In SL4.0ch10:5.40–5.50 Mb, 3,839 records, 51
removed: median 3 heterozygous carriers, none homozygous, `MQDIFF` −15. In SL4.0ch01:30.01–30.11
Mb, the most homozygous-rich of them (1 heterozygous genotype for every 7 homozygous), 43 removed:
median 2 heterozygous, none homozygous. A real introgressed variant there would be homozygous in the
accessions that carry the introgression.

## 7. The two cases the owner raised

**A copy present only in the sample** (a copy-number gain, or presence/absence variation). Its reads
map at full mapping quality to the one reference copy, so the misplacement and mapping-quality terms
do not see them, and the copy's differences look like low-share heterozygotes at extra depth.

- *The gate.* `PARALOG_POST` comes from depth and allele balance across samples, not from mapping
  quality, so a copy the reference lacks raises it as a copy the reference holds does. The analysis's
  HG002 data hold almost only the second kind (GIAB's confident regions exclude most of the sample's
  own copy-number changes), so this is the argument, not a measurement.
- *The test.* The rule fires only where some of the copy's differences carry no record. **If pvc calls
  every difference of the copy, as false heterozygotes, each explains the others and the rule removes
  none of them.** The analysis's definition (a flagged record is no call) helps exactly there, since
  the filter's flags would leave the survivors uncalled neighbours; that is the same mechanism that
  removed the homozygous-rich tomato records in §3.2, so the two cases pull in opposite directions.
  As shipped, the rule leaves such a copy to the hidden-duplication filter.
- At 3x the copy's differences are rarely called (two of three reads would need to agree), so the rule
  sees them as uncalled and fires where two variant pairs reach one of them.

**Dense real variants on one haplotype** (a hybrid, or an introgression). The variant read pairs of a
real variant there share the haplotype's other variants, and if pvc misses one of those the rule sees
an uncalled shared difference.

- *How the definition limits it.* A difference counts as called when any record the run parked
  covers it — any quality above the site floor, flagged by the filter or not. So a neighbour is
  "missed" only when pvc wrote no record at all there.
- *The gate.* `PARALOG_POST` stays low on a stretch whose depth and allele balance look like one copy,
  as an introgression's do; the dense tomato regions of §6 removed 51 of 3,839 and 43 of 2,275
  records, with the misplaced-read profile.
- *Measured on real introgressions.* The coordinator's windows
  (`tmp/introgressions/test_regions.tsv` in the main checkout,
  [`tomato_introgression_patterns_2026-12-06.md`](tomato_introgression_patterns_2026-12-06.md)):
  wild-origin blocks where a sample carries about 5 to 6 variants a kilobase, heterozygous or
  homozygous, and matched background windows of the same samples. Each of the 9 samples whose reads
  are on the laptop was called alone over its own windows (38 of the 46; the 8 of SRS3394598 are on
  rick), `--defaults --hidden-dup-tag`, gate 1 in 1,000:

  | window | windows | records | heterozygous calls | removed, as shipped | removed, analysis's definition |
  |---|---|---|---|---|---|
  | heterozygous introgression | 7 (1.2 Mb) | 4,673 | 3,140 | 5 | 5 |
  | homozygous introgression | 13 (2.2 Mb) | 13,808 | 517 | 34 | 40 |
  | matched background | 18 (3.2 Mb) | 1,335 | 284 | 20 | 20 |

  **Inside heterozygous introgressions, where nearly every call is a real heterozygote on one
  haplotype, the rule removes 5 of 3,140 heterozygous calls (16 in 10,000)**, against 20 of 284 in the
  background (7 in 100). The 5 are one locus: five calls within 53 bases at SL4.0ch08:61,418,164–217
  in one sample, each from 2 to 4 variant reads, `PARALOG_POST` 0.08 to 0.14 — a small duplicated
  stretch or a real cluster; nothing here tells which. Every removal in a homozygous introgression is
  a heterozygous call there, where the sample is homozygous for the wild haplotype; at SL4.0ch01:
  3,407,945–3,407,982, for example, five of them have variant reads mapping 25 units below the
  reference reads. Single samples are the hardest case for the rule (no cohort quarter to protect a
  real variant), so this is the corner the owner's concern points at.
- *What is not covered.* A 3x cohort is the weak point named in the brief: there, a real neighbour
  shown by a single read per sample is not written, and two pairs sharing it would make it read as
  uncalled. tomato315, 315 samples at 3x over 30 kb, removed 6 records, all heterozygous in 12 to 15
  samples with none homozygous; that is too small a region to say more.

A simulation of both cases is being set up separately to run on this branch. For the copy present
only in the sample, until it has, the above is argument, not measurement.

## 8. Cost

| | base | branch |
|---|---|---|
| HG002 chr20 30x (genome CRAM), defaults: instructions retired | 2.337 × 10¹² | 2.360 × 10¹² (+1.0 in 100) |
| … peak memory footprint | 173.7 MB | 176.8 MB |
| … fitted parameters: peak memory footprint | 170.2 MB | 175.3 MB |
| HG002 chr20 ~10x, defaults: instructions retired | 8.596 × 10¹¹ | 8.703 × 10¹¹ (+1.3 in 100) |
| … peak memory footprint | 139.4 MB | 138.2 MB |
| tomato63, 200 kb: instructions | 2.579 × 10¹¹ | 2.601 × 10¹¹ (+0.9 in 100) |
| … peak memory footprint | 3,979 MB | 3,978 MB |
| tomato315, 30 kb: instructions | 9.327 × 10¹⁰ | 9.422 × 10¹⁰ (+1.0 in 100) |
| … peak memory footprint | 511 MB | 520 MB |
| tomato16 psps, 100 kb | 12,421,965 bytes | 12,518,650 bytes (+0.8 in 100) |

Wall time is not compared: another agent's builds and runs shared the laptop, at load averages of 17
to 90. Instructions retired hardly move with load.

Where the memory goes, by design: an empty `Vec` (24 bytes) on every prepared read and a boxed slice
(16 bytes) on every sequence observation, empty except at variants whose pairs share differences; the
walk's store holds only the reads that differ from the reference, for about 1,800 bases behind the
earliest locus still open; pass two keeps 4 bytes a record (`REF` length) beside the 12 the windowed
duplication rate keeps already; the spill entry adds two bytes a record and the lists of the samples
that have one.

## 9. Risks across the range

- **One sample, few reads.** At 3x the rule removes 14 false and 6 true heterozygous SNP calls of
  44,595 on HG002: it leaves most calls alone, as it should when there is no evidence.
- **One sample, hundreds of reads.** Not measured. A variant's list grows with the reads, up to 32
  positions; the decision asks only whether one carries no record. A deep sample shows more sequencing
  errors twice, but two read pairs sharing the same error base at the same position stays rare until
  depths far above 30x; a run at 300x should be checked before adoption is taken to cover it.
- **Thousands of samples.** Per sample the list is computed in that sample's walk and travels as a few
  bytes; per record, pass three checks only the listed samples. The quarter (§3.3) is unmeasured in a
  cohort.
- **Records the rule removes outside GIAB's confident regions** cannot be scored: 2,648 SNP records at
  30x on four chromosomes, two-thirds of the heterozygous ones not called by DeepVariant (§5).
- **What a removed call takes with it.** In tag mode a tagged record no longer anchors read-backed
  phase, so neighbours' phase sets change, as with the filter's own tags (seen in tomato315: phase
  only, every genotype unchanged).

## 10. Commits

On `foreign-diff`:

- `697cbc0d` the rule: walk, psp, merge, record, spill, passes two and three, tests, spec §12;
- `0610f02f` the experiment switch for "flagged records count as calls";
- `23cc6d8a` flagged records count as calls by default;
- this report.

## 11. Files

Under the worktree's `tmp/` (not committed):

- `exp/defs.py`, `exp/sum_defs.py`: the definition and mate measurements of §3 on the analysis's
  inputs.
- `runs/run_branch.sh`, `runs/eval_branch.py`, `runs/cmp_tags.py`: the HG002 runs of §4 (`runs/branch/`
  with the analysis's definition, `runs/flagcalled/` as shipped) and their scoring;
  `runs/all_tagged.py` and `runs/dv_outside.py` for §5's outside-region counts.
- `chr20/run.sh`, `chr20/score.sh`: §5's runs (`chr20/v2/`), the first 30x pair in `chr20/base/` and
  `chr20/branch/`.
- `runs/run_tomato.sh`, `runs/tomato_eval.py`, `runs/t63_summary.py`, `runs/t63_regions.py`: §6.
- `introg/run.sh`, `introg/eval.py`, `introg/removed_flag1.txt`: the introgression windows of §7.
