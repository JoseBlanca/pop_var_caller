# Issue 1: part of an STR's length change is written in the record next door

GitHub issue 1, analysed on branch `code-quality` at e2c1b005 (equal to `main`). No code was
changed. The owner allowed our own `pvc` to be run on the reporter's files. The coordinator ran
all three cases on e2c1b005, and each reproduced the reported records exactly
(`/Users/jose/devel/pop_var_caller/tmp/issue1/runs/case*/records.txt`). For this report I read the
psps with `pvc dev inspect-psp`, and the reporter's BAMs with `samtools view`, as data. Nothing in
the download was executed.

## 1. The finding

**Which path counts a read's extra repeat units depends on where that read's alignment puts the
insertion, and the alignment can legitimately put it a few bases outside the repeat.** That
happens when the read differs from the reference a base or two from the repeat's edge. Then the
mapper can write the same read in two ways that score the same: the insertion inside the repeat
with a mismatch in the flank, or the insertion in the flank with the mismatch moved. minimap2 picks
the left-most one, which puts the insertion in the flank. pvc decides ownership from the
alignment's coordinates: an indel in the repeat's own bases, or exactly on its edge, is the STR
path's, and anything further out is the generic path's. So those reads' extra units go to the
generic record. Three outcomes follow:

- **The STR record misses the units** when every read of the haplotype was aligned that way (cases
  1 and 2).
- **Both records count them** when some reads of the haplotype were aligned the other way, or were
  measured by the STR path's own realignment (case 3).
- **Nothing ties the two records together.** STR records carry no read identities, so they are
  never phased.

All three cases match this read by read (§3). The reads, as the BAMs hold them:

| case | haplotype the simulator wrote | how minimap2 aligned its reads | what each path counted |
|---|---|---|---|
| 1, P1_02 and P1_09 | SNP `G907C` plus one extra `AC` unit | 2-base insertion after 905, mismatch at 907 (all 8 such reads) | generic: `AAG>AACAC` at 905; STR: 9 units, the reference length |
| 2, P1_17 | 15 `A` plus a `CTC` insertion after 60071 | `ATCT` inserted after 60070 (the tract's last base), mismatch `T>C` at 60071 (all 4 reads) | generic: `TCAAC>ATCTCCAAC` at 60071; STR: 14 `A`, the reference length |
| 3, P1_16 | SNP `A35845C` plus three extra `AT` units | `CGATAT` inserted after 35844, mismatch `G>T` at 35846 (4 reads); two more reads soft-clipped at 35847 | generic: `GAG>GCGATATAT` at 35844 (4 reads); STR: 10 units from the 2 clipped reads, 7 units from the other 4 |

## 2. The mechanism, step by step

### 2.1 The ground is split at the tract's edge

Region typing cuts the genome into non-overlapping pieces. An STR tract (the catalogued repeat,
first to last base) is one piece, and each flank belongs to a neighbouring generic piece
(`doc/devel/ng/spec/typed_regions.md` §2.2, lines 190–199). The STR path calls the tract and the
generic path calls the flanks. Every rule below exists to give each read event to exactly one of
them.

### 2.2 Each path reads the read through a different alignment

- **The generic path left-aligns every read** before its walk (`LeftAlignPreparer`, built at
  `src/run/walker.rs:1659–1664`; `src/read/left_align.rs:1–19`). The left-alignment is a port of
  GATK's. It moves an indel only past bases that match both the reference and the read
  (`src/alignment/indel_norm.rs:16–19`), so **it never moves an indel past a mismatch**. In all
  three cases a mismatch sits between the mapper's insertion and the tract, so left-alignment
  leaves the mapper's placement unchanged.
- **The STR path keeps the mapper's own CIGAR.** For a read whose CIGAR has an indel and spans the
  tract plus one base on each side, the tract's spelling is the read bases that the CIGAR places
  over the tract (`tract_span_from_input`, `src/locus_generation/ssr/read_region.rs:153–215`;
  called from `src/locus_generation/ssr/classify.rs:153–178`). Moving STR reads' indels to their
  left-most place was tried and removed: it changed no call
  (`src/locus_generation/ssr/slide_reach.rs:25–29`).
- **Reads with no indel in the CIGAR**, soft-clipped ones among them, are spelled by the STR path's
  own realignment of the read over the tract and its flanks (`classify.rs:245` onward). That
  realignment knows nothing about where the generic path put anything.

### 2.3 The one-base rules at the edge

The **junction convention** decides an insertion that sits exactly on the line between flank and
tract (`read_region.rs:129–145`):

- **Left edge**, an insertion anchored on the flank's last base: it is the tract's unless its last
  inserted base equals that flank base (`read_region.rs:194`). The generic path drops the same
  insertion. An insertion anchored on a generic region's last base opens no record
  (`src/locus_generation/pileup/open_record.rs:3060`) and is left out of the allele's spelling
  (`open_record.rs:2048–2056`; the rule is at `open_record.rs:2588–2630`).
- **Right edge**, an insertion anchored on the tract's last base: it is the tract's only when its
  last inserted base equals the tract's last base. One function decides this for both paths
  (`right_junction_insertion_extends_the_repeat`, `src/locus_generation/mod.rs:665–680`). When it
  says no, the generic region after the tract claims the insertion and spells it in front of its
  first base (`claimed_junction_insertion`, `open_record.rs:2684–2697`).

**Any indel anchored further out than that is ordinary generic territory.** Its record spans the
insertion plus one base (`record_span`, `open_record.rs:2871–2878`), cut at the region's last base,
and folds in every other event of the read inside that span, a mismatch included.

### 2.4 Why the mapper puts the insertion outside

minimap2 scores the two spellings of case 1 and case 3 identically: one gap of the same length and
one mismatch either way. Between equal-scoring alignments it takes the one with the gap furthest
left, which is in the flank. The coordinates confirm it. Every carrier read's insertion is
anchored at 905 in case 1 and at 35844 in case 3 (§3). The record's span then follows from
`record_span`. Case 1 gives 905–907 (`AAG`). Case 3 gives 35844–35850 cut at 35846 (`GAG`). Both
are what the reporter got.

Case 2 is a different shape that ends in the same place. The haplotype differs from the reference
by an extra `A` and, two bases later, a `CTC` insertion. minimap2's short-read scoring charges a gap
of *k* bases 12 + 2*k*, a mismatch 8, and a match +2. Two gaps (1 and 3 bases) cost 14 + 18 = 32.
One 4-base gap plus a mismatch costs 20 + 8 + 2 (the match lost) = 30. So the mapper writes one
insertion, `ATCT`, anchored on the tract's last base, followed by a mismatch. The insertion's last
base `T` is not the tract's `A`, so the shared rule gives all four bases, the repeat's `A`
included, to the flank (`mod.rs:675–680`). The rule judges an insertion whole, by its last base.
It has no way to give the leading unit to the tract and the rest to the flank.

### 2.5 What the earlier fixes cover, and where this case falls through

| fix | what it settled | why these cases escape it |
|---|---|---|
| Junction convention and the no-allele rule at a generic region's last base (owner ruling 2026-09-02, `open_record.rs:2612–2617`; tests in `src/run/tract_junction_ownership.rs`) | An insertion on the edge has one owner | Cases 1 and 3 are anchored 2 or 3 bases before the edge. Case 2 is on the edge but mixes a repeat unit with flank bases |
| "REF reads inside indel slides" (7a1e2417; `doc/devel/reports/ng_ref_reads_in_repeats_2026-10-17.md`) | Reads that stop inside an indel's slide range; the claimed junction insertion's span | §3.1 and §5 of that report leave open the case where the mapper's placement is pinned by a mismatch ("mechanism B"), which is this one |
| "STR edge deletion as one allele" (a87ce7b6) | A **deletion** crossing the edge becomes one STR allele with its flank bases | The spec lists insertions across the edge as not covered and unmeasured (`doc/devel/ng/spec/str_edge_deletion_alleles.md:679–680`) |
| "No `*` allele: overlapping records merged" (1b46e6f9) | Generic records **overlapping a widened** STR record are merged into it | Only an STR record with a flank deletion is widened, and only overlap is tested (`src/run/edge_deletion_gathering.rs:288–308`). These records touch without overlapping, and the STR record is not widened |
| "STR partial-flank rule" (495ec4c3) | Partial reads against an edge-deletion allele | Deletions only |
| Tract-accuracy program, counter-arm `l4_v2` | Tried taking the STR spelling from the realignment instead, to repair "the mapper places an ambiguous indel outside the tract" (`doc/devel/ng/research/tract_accuracy_program_report.md:498–506`) | Rejected: it repaired some loci and broke twice as many. The case it targeted is this one |

## 3. Each example checked against the mechanism

The counts are reads, from the psps (`pvc dev inspect-psp`) and the BAMs. *Anchor* is the last
reference base before an insertion.

**Case 1, `(AC)9` at 908–925, flank `…G A A G` at 904–907.**

- P1_02 has `1|0`: one haplotype with `G907C` and 10 units. All 5 of its reads with an insertion
  are anchored at 905. The generic record at 905–907 has 5 reads of `AACAC` and 10 of `AAG`. The
  STR record has 14 complete reads at 9 units and 1 at 10, so it is called `0/0`. Consistent.
- P1_09 has `1|4`: ALT1 is `G907C` with 10 units, and ALT4 is 10 units with no SNP. Of its ten
  reads with an insertion, 3 are anchored at 905 (ALT1) and 7 at 907, on the junction (ALT4). The
  junction reads' last inserted base `C` differs from the flank `G`, so the STR path counts them:
  7 reads at 10 units. The 3 ALT1 reads count 9 units on the STR path and carry `AACAC` on the
  generic path. The call is 9/10 against a truth of 10/10. Consistent: the ALT1 unit went to the
  generic record only.

**Case 2, `A14` at 60057–60070, followed by `T C A A C`.**

- P1_17 has `3|3` at the repeat (15 `A` on both haplotypes) and `0|1` for the `CTC` insertion. The
  haplotype without `CTC` has its extra `A` placed inside the run, and the STR path counts it: 6
  complete reads at 15. All 4 reads of the haplotype with `CTC` carry `ATCT` anchored at 60070, with
  read `C` at 60071. The STR path measures those 4 at 14 `A`. The generic record at 60071–60075
  has exactly 4 reads of `ATCTCCAAC`. The STR call is 14/15 against a truth of 15/15. Consistent:
  the generic record only.
- P1_18 (14 `A` plus `CTC`) has no extra `A` on its `CTC` haplotype. Its 6 reads carry `TCTCCAA`,
  the plain insertion, and its STR call 14/15 is right. Consistent.

**Case 3, `(AT)7` at 35847–35860, flank `G G A G` at 35843–35846.**

- P1_16 has `1|0` for `A35845C` and `3|0` at the repeat: one haplotype with the SNP and 10 units.
  Four of its reads carry `CGATAT` anchored at 35844, with read `T` at 35846. They give the
  generic record 4 reads of `GCGATATAT`, and the STR path measures them at 7 units. Two further
  reads of the same haplotype start at 35847 with 13 and 16 bases soft-clipped. Their CIGAR has no
  indel, so the STR path's own realignment spells them, at 10 units. The STR record therefore has
  8 complete reads at 7 and 2 at 10, called 7/10 at GQ 25. That is right, and it rests on 2 reads.
  The generic record says `0|1` with the same +3 units. **Both records count the extra units,
  from different reads of one haplotype.**
- P1_08 (10 units, no SNP) has all 7 of its insertion reads anchored at 35846, on the junction.
  The STR path counts them: 7 reads at 10 units, called 7/10, which is right. The generic path
  drops the insertion and counts those reads as the reference at 35844–35846 (AD `18,0`).
  Consistent.

## 4. Fix options

**Two terms used below.**

- *Equal-edit move*: moving an indel past one or more mismatches, without changing how many
  mismatches the read has over the bases crossed. Left-alignment cannot do this (§2.2). minimap2
  treats the two placements as equally good.
- *Junction split*: cutting an insertion that sits on the tract's edge where the repeat's units
  stop, so the units go to the tract and the remaining bases to the flank.

### (a) The reporter's rule: an indel whose range of equivalent placements reaches the tract is the STR's

- **What it changes.** Ownership would follow the indel's slide range, not its anchor.
- **It does not fix cases 1 and 3 as stated.** With "equivalent" meaning exact shifts, the
  insertion in case 1 can sit at 905 or 906 and no further, and the one in case 3 only at 35844.
  Neither reaches the tract, because the mismatch stops the slide, exactly as it stops
  left-alignment. It reaches the tract only if "equivalent" allows an equal-edit move, and then it
  is option (d).
- **For case 2 it would make things worse.** The `ATCT` insertion sits on the edge, so the rule
  would hand all four bases to the STR path. The STR allele would then carry `TCT`, which is flank
  sequence, and the generic record would keep only the mismatch. It would also undo the
  right-edge claim, which was measured to fix 22 tracts called silent and 26 whose allele was never
  offered on HG002 at 30× (`open_record.rs:2666–2672`).
- **Range.** It is computed from the reference, so it is the same at every cohort size and depth.

### (b) Widen the STR record over an adjacent SNP or small variant

- **What it changes.** The gathering pass would also merge generic records that touch an STR
  record, and STR records with no flank deletion.
- **It fixes the representation, not the counts.** In case 1 the merged allele would be the true
  haplotype, `AACAC` followed by `(AC)9`, but only if each sample's two copies are paired right.
  In case 3 it would spell +6 units, because the +3 counted twice would be added twice.
- **The pairing has to be guessed.** The pass pairs by whether an STR allele spells the generic
  allele (`edge_deletion_gathering.rs:139–183`). An STR allele that does not reach the flank spells
  nothing, so a sample heterozygous at both records falls back to the cohort's majority pairing,
  with a lowered GQ. The spec rejected joining loci after they are built for this reason
  (`str_edge_deletion_alleles.md:70–74`).
- **Range.** At one sample a double heterozygote has no cohort to pair from. At thousands the
  pairing is the population's, not the sample's.
- **The version that works records the flank bases per read**, as edge deletions already do with
  `FlankDeletion` (`mod.rs:636–660`). That means a new psp field and changes to candidates,
  likelihood and the census. It is a representation follow-up, after (d).

### (c) Phase the STR record with its neighbour

- **What it changes.** STR observations would have to name their reads. Today they name none
  (`doc/devel/ng/spec/neighbour_evidence_read_phase.md:194–197`), so this needs a psp format change.
- **It fixes neither defect.** The STR record's `REPCN` stays wrong in cases 1 and 2 and doubled in
  case 3. Phase only helps a reader who knows to add the neighbour's allele to the STR record's.
  Not recommended for this issue.

### (d) Recommended: move the length change to the tract's edge, in one function both paths call

Two rules, each a small change to code that already exists:

1. **Equal-edit move (cases 1 and 3).** Take an indel anchored in a flank, within the flank the STR
   locus holds (15 bases by default), with only mismatches between it and the tract's edge. Move
   it onto the edge if that leaves the read's mismatch count over the crossed bases unchanged. The
   existing junction convention then decides as today. In case 1 the read becomes `G907C` plus an
   insertion on the 907/908 edge, which the tract owns. In case 3 it becomes `A35845C` plus an
   insertion on the 35846/35847 edge, which the tract owns. Both are the truth's own events.
2. **Junction split (case 2).** Replace the whole-insertion test at `mod.rs:675–680` with a split:
   the leading whole units of a right-edge insertion are the tract's, the rest the flank's, and the
   mirror rule applies at the left edge. Case 2 becomes 15 `A` on the STR record, and the generic
   record gets `TCT` plus the mismatch, which spells `TCTCCAAC`. That is exactly the allele the
   other sample's reads already show.

**It has to be one function called on both sides,** as the existing right-edge rule is, or the two
paths will drift apart and count the event twice or not at all:

- on the STR side, before `tract_span_from_input`;
- on the generic side, where the walk already knows its junctions (`JunctionAtRegionStart` and
  the region's last base, `open_record.rs:2632–2645`).

Both sides then have to see the same CIGAR. Since the generic path left-aligns and the STR path
does not, the function should left-align first. Left-aligning on the STR side has already been
measured to change no call (`slide_reach.rs:25–29`).

- **What it costs.** A few base comparisons for each read with an indel within 15 bases of a tract
  edge. No format change and no new parameter.
- **Risk.**
  - It settles every ambiguous placement in the STR's favour. That matches the owner's ruling of
    2026-09-02 ("the A belongs to the str").
  - A read with a real flank indel *and* a sequencing error of exactly the right base between it
    and the tract would be moved too. Such reads are rare, and at depth the reads without the error
    outvote them.
  - The SNP stays a separate generic record beside the STR record, unphased with it. An
    allele-exact comparison against a truth that writes them as one record still needs to compare
    haplotypes. That is (b)'s job, later.
- **Range.**
  - It decides per read, from the read and the reference only, so the answer is the same in a
    cohort of one or of thousands, and the cost grows only with the number of reads.
  - At about 3 reads a position it gains the most. Today case 3's carrier reads are split between
    the two records, so at 3× each record sees about one read and both calls are coin-flips.
    After the fix every carrier read lands on the STR record.
  - At several hundred reads, error-driven moves add minor STR alleles at roughly the per-base
    error rate. The existing candidate floors are there for that.
- **What guards it.**
  - The five ownership tests in `src/run/tract_junction_ownership.rs` (lines 326, 386, 442, 531
    and 613) must stay green. Rule 2 must leave the pure-foreign `GG` and pure-unit `AT` cases
    unchanged.
  - The unit tests of `read_region.rs`, `slide_reach.rs`, `alignment/indel_norm/tests.rs` and the
    left-alignment parity file `src/read/left_align_parity.rs`.
  - Measurements:
    - the stuttering benchmark (`examples/ng_str_stutter_benchmark.rs`). One segment in ten gets
      an allele with a SNP within 30 bases of an edge (lines 168 and 221), and its truth writes the
      SNP and the length change as one record. This is very likely the reporter's setup.
    - HG002's tandem-repeat benchmark at 30× and 50×, where the junction rules were measured.
    - the tomato check.
    - the code-quality oracle (`scripts/code_quality_oracle.sh`). The output will change, so its
      baseline needs re-recording with the owner's approval.

## 5. Testing it without the reporter's BAMs

**The fixture already exists:** `src/run/tract_junction_ownership.rs`. It writes a small reference
and an indexed BAM of reads whose CIGAR and sequence the test states (`junction_read`, line 209;
`a_sample_of`, line 221). It declares the tract in the typed ground (`ground_with_the_tract`, line
150) and calls the sample end to end through `AlignedFilesVariantCaller`. Its assertion is the one
this issue needs: exactly one variant locus, which is the tract, with the right length
(`variant_loci`, line 272). Three new tests in that style would each fail on e2c1b005:

1. **Case 1 shape.** A reference whose flank ends `…G A A G` before an `AC` tract. Four reads
   copying case 1's minimap2 alignment: a 2-base insertion anchored 3 bases before the tract, and a
   `C` at the flank's last base.
   - After the fix: a tract locus 2 bases longer, plus a SNP-only locus at the flank's last base.
   - Today: a generic locus with the insertion, and a tract at the reference length.
2. **Case 2 shape.** An `A` homopolymer followed by `T C A A C`. Four reads with `ATCT` inserted on
   the tract's last base and a `C` at the next base.
   - After the fix: a tract one `A` longer, plus a flank locus spelling `TCTCCAAC`.
   - Today: a tract at the reference length, and a flank locus spelling `ATCTCCAAC`.
3. **Case 3 shape.** Flank `G G A G` before an `AT` tract. In one sample, four reads with `CGATAT`
   anchored 3 bases before the tract plus a mismatch on the flank's last base, and four reads of
   the same haplotype written as the SNP plus the insertion on the edge.
   - After the fix: exactly one locus with the length change (the tract, +6 bases), plus a SNP-only
     locus.
   - Today: two variant loci both carrying +6.

The reference windows and read shapes can be copied from the cases themselves. The windows are
the reporter's `reference.fa` around each tract (positions in §3). The CIGARs and inserted bases
are listed in §1 and come from the BAMs (`samtools view`). The module's existing reference has the
wrong flank bases for cases 1 and 3, so each test needs its own reference. The module already
builds its reference from constants (`chr1_bases`, line 94), so that is a small change.

**A cheap measurement to go with it:** count generic indel records that end at an STR record's
`POS−1` or start at its `END+1`, on any VCF. This is what the reporter counted (36 loci over 24
cohorts). Run before and after on the stuttering benchmark and the tomato check.
