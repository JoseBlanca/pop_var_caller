# Review: the base qualities the shift check lowers, on read ends the indel rule rewrites

*Added on merging, 2026-12-24: the owner made the correction the default. `PVC_SHIFT_RESTORE=off`
gives the behaviour this report calls "off"; where the text below says "off by default" it
describes the branch as measured. A psp records the setting as
`read-preparation-rewritten-ends-regain-quality`.*

Date: 2026-12-24. Code: branch `shift-restore`, two commits on top of `principled` at `d65fb00b`.
Every count and every table below was measured for this review, on rick, with one binary built
from that branch. Nothing is merged.

Two steps act on a read before the pileup sees it, and this review is about how they meet:

- **The shift check** (`src/read/shift_check.rs`) looks at one read alone. Where part of the read
  matches the reference better moved along it by 1 to 500 bases, it lowers the base quality of
  each mismatch the move would remove. It changes no alignment.
- **The read-level indel rule** (`src/read/indel_read_end.rs`; specification
  `doc/devel/ng/spec/indel_read_end.md`) runs after it. A read that ends a few bases past an indel
  is often aligned straight on, without the gap. Where another read of the sample writes that
  indel with a gap and the end fits it (laid with the indel, every base of the end is the
  reference's or a substitution the sample's other reads show), the rule rewrites the end's
  alignment to carry the indel. Where the end fits the indel and also reads as substitutions the
  sample carries, it cannot tell which, and soft-clips the end.

The specification as it stands on `principled` (§7) says, from reading the code, that the rule
never gives back a quality the shift check lowered, and that the effect had not been measured.

## Answer

**It is true, it is common, and giving the qualities back recovers missed indels.** The rule
changes the alignment of a read end and leaves the base qualities as the shift check wrote
them. So a read that the rule has just turned into a read supporting an indel can carry, on the
bases whose alignment the rule changed, qualities lowered because those bases did not fit the
alignment the read no longer has. §1 shows one such read; the counts and the effect on calls
follow it in §2.

**The correction** built here, off unless `PVC_SHIFT_RESTORE=on` is set: when the rule rewrites
an end, the bases whose alignment it changes take back the quality they had before the shift
check. **Recommendation: make it the default** (§8).

## 1. One read end where it happens

HG002 at 3 reads a position, chromosome 20. The sample's truth set (its dipcall assembly calls)
has a homozygous deletion of nine
bases at 844,439 (`TGCCCAGGTC>T`: one of two copies of `GCCCAGGTC`). Two reads cross it. One is
aligned with the gap (`118M 9D 30M`). The other, `HISEQ1:24:H9TKDADXX:2:1215:15033:38621`
(reverse strand, mapping quality 60), comes from a molecule that begins seven bases before the
gap. bwa-mem2 aligned it without the gap, as `148M` from 844,442, so that its first seven bases
lie on the second copy:

```
                844,430  439                        844,466
reference       TGCTCAGGTTGCCCAGGTCGCCCAGGTCTTTTTTCTC
read with gap   TGCTCAGGTT---------GCCCAGGTCTTTTTTCTC      118M 9D 30M
as aligned                  TCAGGTTGCCCAGGTCTTTTTTCTC      148M from 844,442
                            ^     ^                        two mismatches: T on C at 844,442 and 844,448
as rewritten       TCAGGTT---------GCCCAGGTCTTTTTTCTC      7M 9D 141M from 844,433: no mismatch
```

1. **The shift check** sees the two mismatches, stated qualities 30 and 34. Moved nine bases
   along the reference, the read's first bases match. Two mismatches explained by one move leave
   almost no chance that the bases lie where the aligner put them: **both qualities are lowered
   to 0.**
2. **The indel rule** finds the deletion the other read writes, sees that this end fits it, and
   rewrites the alignment to `7M 9D 141M`. The two `T` now lie on the reference's `T` at 844,433
   and 844,439. **Their quality is still 0.**

The read now carries the deletion, with a base of quality 0 on the deletion's own anchor
position (844,439, the base before the gap, where the deletion's record starts). That matters because of how the pileup weighs a read: **a read's observation of a
record is charged the lowest base quality among the read's bases inside the record**
(`min_bq_for_read`, `src/locus_generation/pileup/open_record.rs`), and quality 0 is an error
probability of 1. So this read, which shows the deletion exactly as the other one does, says
nothing about it.

What that does to the call, in the runs of §6: without the correction pvc writes **no record**
at this site (a missed homozygous deletion). With it, pvc calls the deletion `1/1` on two reads,
QUAL 27.

The same thing at 30 reads a position, where it changes no call: HG002 chromosome 21, a
homozygous three-base deletion in a `CTT` repeat at 39,494,228. Read
`HISEQ1:18:H8VC6ADXX:1:1104:12639:6038` ends 15 bases past it, aligned `148M` with one mismatch.
The shift check lowers that base from 40 to 14; the rule rewrites the end to `133M 3D 15M`,
where the base matches the reference, at quality 14. (Qualities here are those the pileup
uses, after base-quality recalibration has given a base that extends a run the quality measured
for its run length.) Eighteen other reads write the gap there, and the call is the same with and
without the correction.

## 2. The answer in numbers

**How often.** About one read end in five that the rule rewrites holds a base the shift check
had lowered: on chromosome 21 at 30 reads a position, 4,948 of 23,238 rewritten ends in HG002
and 4,250 of 22,492 in HG06807. On the five chromosomes measured (chr16, chr19 to chr22) that is
29,460 read ends in HG002 and 25,438 in HG06807 at 30 reads a position, and 2,016 and 1,792 at 3
reads a position (§4). Of the lowered bases on those ends, 99 in 100 either match the reference
once the end is rewritten or are bases of the insertion itself.

**Does giving the qualities back move calls.** Yes, a few, nearly all indels, and nearly all in
one direction: missed indels are found. The table counts VCF records on five chromosomes, each
sample against its own assembly truth. It is in genotype mode: a call counts as right only with
the right genotype, so a right allele with a wrong genotype is one false and one missed record.
*Off* is the branch's binary with the switch off, which calls as `principled` does; *on* is the
same binary with the correction. §6 has the table that asks only for the allele, and the
record-by-record changes.

| reads a position | sample | type | false, off | false, on | change | missed, off | missed, on | change |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 30 | HG002 | SNP | 1,113 | 1,113 | 0 | 3,377 | 3,377 | 0 |
| 30 | HG002 | indel | 523 | 521 | −2 | 1,112 | 1,097 | −15 |
| 30 | HG06807 | SNP | 2,525 | 2,523 | −2 | 8,017 | 8,013 | −4 |
| 30 | HG06807 | indel | 1,170 | 1,169 | −1 | 3,405 | 3,375 | −30 |
| 3 | HG002 | SNP | 21,232 | 21,232 | 0 | 170,688 | 170,688 | 0 |
| 3 | HG002 | indel | 4,220 | 4,222 | +2 | 31,554 | 31,540 | −14 |
| 3 | HG06807 | SNP | 30,063 | 30,063 | 0 | 217,119 | 217,119 | 0 |
| 3 | HG06807 | indel | 6,388 | 6,394 | +6 | 45,089 | 45,080 | −9 |

So the correction removes 17 and 31 indel errors at 30 reads a position (of 1,635 and 4,575)
and 12 and 3 at 3 reads a position (of 35,774 and 51,477), and 6 SNP errors in one of the four
sample-and-depth comparisons. It is a small gain: about 1 indel error in 100 at 30 reads a
position, and fewer than 1 in 1,000 at 3.

## 3. What the code does

**What is lowered.** The read's base qualities, in place, in read preparation (the step that
turns an alignment record into the read the pileup uses, `PreparedRead`): `cap_bases_explained_within` writes into `AlignedRead::qual`, which is moved into
`PreparedRead::bq_baq` (`check_shift` and `prepare_read`, `src/read/left_align.rs`). Only bases
that are a mismatch as aligned and a match after the move are touched.

**To what value.** To `−10 log10 p`, where `p` is the chance that the read is misaligned by
that move: it comes from the qualities of all the mismatches the move removes and creates, and
from a prior of one in a million for the gap. One mismatch of quality 35 explained alone gives
20; two give a value near zero. On HG002's chromosome 21, of the 7,578 lowered bases on
rewritten ends, 4,551 were lowered below 10, 1,140 to between 10 and 19, and 1,887 to 20 or
more. The mean loss is 27 Phred points a base.

**Whether the original can be recovered.** Not at `principled`: the quality is overwritten and
the prepared read keeps no other copy. The first commit of this branch adds one
(`PreparedRead::shift_lowered`: for each lowered base, its index and the quality it would have
had). It is empty for a read the check did not touch, which is 99 reads in 100: on HG002's
chromosome 21, of the 22,555,971 times a read reached the rule, 280,907 were a read with a
lowered base (both figures count a read each time it passes, §7).

**What the rule does with it.** Nothing: `apply_right` and `apply_left` rewrite the CIGAR, the
read's start or end and its list of substitutions, and never `bq_baq`. The specification's claim
is correct.

## 4. How often

Counted with the logging the first commit adds: with `PVC_INDEL_READ_END_LOG` set, the rule
prints one line for
each changed end that holds a lowered base (the read before, after, and the bases). The
read-collection step (`generate-psps`) passes many reads through the rule more than once, so the
lines repeat; **every figure here is of distinct read ends** (§7 has the size of the
repetition).

Five chromosomes (chr16, chr19 to chr22), without the correction (it changes none of these
counts):

| reads a position | sample | rewritten ends holding a lowered base | lowered bases on them | match the reference as rewritten | inserted | still differ | clipped ends holding a lowered base | lowered bases on them |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 30 | HG002 | 29,460 | 40,472 | 28,798 | 11,218 | 456 | 28,097 | 39,368 |
| 30 | HG06807 | 25,438 | 34,077 | 24,024 | 9,727 | 326 | 22,658 | 33,330 |
| 3 | HG002 | 2,016 | 2,712 | 1,993 | 692 | 27 | 1,412 | 1,973 |
| 3 | HG06807 | 1,792 | 2,365 | 1,713 | 639 | 13 | 1,165 | 1,751 |

- *match* : the base is the reference's base where the rewritten alignment lays it.
- *inserted* : the base is one of the inserted bases of the insertion the end was rewritten to.
- *still differ* : the base is aligned and still differs from the reference. The rule rewrites
  an end only if every such base is a substitution the sample's other reads show
  (`indel_read_end.md` §3.4).

As a share of all the ends the rule changes, measured on chromosome 21 at 30 reads a position
(a separate run that logs every changed end):

| sample | ends rewritten | of which hold a lowered base | ends clipped | of which hold a lowered base |
|---|---:|---:|---:|---:|
| HG002 | 23,238 | 4,948 (21 in 100) | 6,459 | 2,960 (46 in 100) |
| HG06807 | 22,492 | 4,250 (19 in 100) | 7,299 | 3,401 (47 in 100) |

## 5. The correction

Second commit, behind `PVC_SHIFT_RESTORE=on`, off by default, registered in the table of
environment switches (`src/cli/environment_switches.rs`).

**A rewritten end.** Every base whose alignment the rewrite changes takes back the quality it
would have without the shift check. Those are the bases between the indel and the end of the
read: at a read's right end, every base after the last one before the gap; at its left end,
every base before the first one after the gap (in §1, the seven bases `TCAGGTT`). The inserted
bases are among them, and so are bases the aligner had soft-clipped at that end, which the
rewrite aligns. A base that still differs from the reference after the rewrite gets its quality
back too: the rule only rewrites an end when the sample's other reads show that substitution.
The reason: a lowered quality says "this base may not lie where the alignment puts it". The
rewrite has replaced that alignment for exactly those bases, on the evidence of another read
that writes the indel, so the statement no longer describes them. The read's other bases keep
what the check gave them, because they still lie where the aligner put them.

**A clipped end: nothing is given back, and that is deliberate.** The rule clips an end when it
cannot tell the indel from a substitution the sample also carries. The clipped bases leave the
alignment and support neither the indel nor the substitution. The pileup does read soft-clipped
bases in one place: at a SNP that one aligned read shows, a read whose soft clip covers the
position can count as a second read showing it (`clipped_snp_evidence.rs`). It takes the clipped
base at the position it would have if the alignment simply continued without a gap. That is the
aligner's own placement of those bases, the one the shift check judged, so the lowered quality
is still the right one.

**Tests** (`src/read/indel_read_end.rs`, `shift_check.rs`, `left_align.rs`): a rewritten right
end and a rewritten left end take back the quality on the bases laid anew and on no other;
without the switch they keep the lowered one; a clipped end keeps it with the switch on; the
counts of §4 on two built reads; the shift check lists what it lowered, and the next read
prepared with the same reused buffers does not get that list; the switch refuses a value that is
neither `on` nor `off`. The whole suite passes on rick
(`cargo test --lib --tests`, 5,905 passed, none failed), and `cargo clippy` reports nothing in
the files touched.

## 6. Does it move calls

One binary, two arms: the switch off and on. Each arm collected its reads from the alignments
(`generate-psps` on the CRAM), because the change acts there. **Both arms were called with one
parameters file per sample and depth**, fitted once on the off arm's reads, so nothing fitted
differs between them. The 3-reads-a-position alignments are the subsample of the same CRAM files
that the earlier 3x comparisons on rick used (`~/dv-gap-day/together/cram3x/`). Scoring is that
of the measuring scripts in `~/dv-gap-day/harness/`: RTG vcfeval against each sample's dipcall
assembly truth, inside dipcall's confident region within GIAB v4.2.1's HG002 region.

Genotype mode is the table of §2 (there a right allele with a wrong genotype counts as one
false and one missed record).

Record by record, genotype mode (*fixed*: an error of the off arm that the on arm does not make;
*introduced*: the reverse):

| reads a position | sample | type | false: fixed | false: introduced | missed: fixed | missed: introduced |
|---:|---|---|---:|---:|---:|---:|
| 30 | HG002 | SNP | 0 | 0 | 0 | 0 |
| 30 | HG002 | indel | 4 | 2 | 15 | 0 |
| 30 | HG06807 | SNP | 2 | 0 | 4 | 0 |
| 30 | HG06807 | indel | 8 | 7 | 32 | 2 |
| 3 | HG002 | SNP | 0 | 0 | 0 | 0 |
| 3 | HG002 | indel | 1 | 3 | 14 | 0 |
| 3 | HG06807 | SNP | 0 | 0 | 0 | 0 |
| 3 | HG06807 | indel | 0 | 6 | 9 | 0 |

Allele mode (only the presence of the allele counts). Its missed indels in HG06807 are more than
in genotype mode, in both arms; the scoring tool compares alleles differently in the two modes,
and the harness's earlier runs show the same:

| reads a position | sample | type | false, off | false, on | change | missed, off | missed, on | change |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 30 | HG002 | SNP | 800 | 800 | 0 | 3,126 | 3,126 | 0 |
| 30 | HG002 | indel | 212 | 212 | 0 | 1,059 | 1,047 | −12 |
| 30 | HG06807 | SNP | 1,734 | 1,733 | −1 | 7,612 | 7,612 | 0 |
| 30 | HG06807 | indel | 540 | 546 | +6 | 3,910 | 3,889 | −21 |
| 3 | HG002 | SNP | 1,231 | 1,231 | 0 | 150,549 | 150,549 | 0 |
| 3 | HG002 | indel | 220 | 220 | 0 | 27,574 | 27,559 | −15 |
| 3 | HG06807 | SNP | 2,765 | 2,765 | 0 | 189,701 | 189,701 | 0 |
| 3 | HG06807 | indel | 279 | 280 | +1 | 38,878 | 38,864 | −14 |

What the tables say:

- **SNPs do not move**, except in HG06807 at 30 reads a position, in genotype mode: 2 false SNP
  records gone and 4 missed ones found, all inside repeats, none introduced. The four found are
  heterozygous SNPs at chr22:19,161,135 to 19,161,161 whose allele was already called (allele
  mode does not change there); the same run newly calls an insertion at 19,161,161 that the
  truth does not have, one of the six false alleles below.
- **Missed indels are found in all four runs**: 15, 32, 14 and 9 records, against 0, 2, 0 and 0
  newly missed. At 30 reads a position those found are mostly long: of HG002's 15, 13 are
  insertions or deletions of 6 to 44 bases. A long indel is the case where many reads end before
  they have crossed it, so the rewritten ends are a larger part of its evidence.
- **The false indel records that appear are of two kinds.**
    - At 3 reads a position, 3 and 6 false records introduced in genotype mode, but none and 1
    introduced in allele mode. So all but one are a true allele now called, with the wrong
    genotype: with two or three reads at a site, the genotype is often wrong when the allele
    is right.
    - In HG06807 at 30 reads a position, 6 false alleles introduced in allele mode (none fixed),
    all heterozygous calls, five in repeats and one in a region of low mappability, QUAL 3.5 to
    41 (four of them under 20). Against them, 23 missed alleles found and 2 newly missed. In
    HG002 no false allele is introduced at either depth.

**The parameters were the same in both arms.** The fitted file is byte-identical between the
arms of each sample and depth. One thing each arm still works out for itself at calling: whether
the sample has inbred segments. In all eight calls (two arms, two samples, two depths) the
answer was the same: not inbred, no segments.

## 7. What was not measured

- **A cohort.** Both samples were called alone. The rule sees one sample's reads at a time, so
  which ends are rewritten does not depend on the cohort, but what the restored qualities do to
  a joint call was not run.
- **Depths between 3 and 30, and above 30.** The shift check and the rule both act read by
  read; the effect on calls was measured at these two depths only.
- **The whole genome.** Five chromosomes, 311 Mb.
- **Tomato**, or any data that is not human Illumina 150-base pairs.
- **Run time.** Not timed apart; the change adds one comparison a read and one short list to the
  reads the shift check touched.
- **Why reads pass through the rule more than once.** On HG002's chromosome 21 at 30 reads a
  position the rule judged reads 22.6 million times, and the alignment file holds 8.3 million
  primary reads there. The same read end can appear up to 34 times in the log, each time judged
  from the alignment the aligner gave it. I counted distinct ends and did not look for the
  cause. It does not affect the comparison of the two arms; it may be read-collection time
  spent twice.

## 8. Recommendation

**Make it the default.** Three reasons:

1. **It is the consistent reading of what the shift check means.** A lowered quality is the
   check's doubt that a base lies where the alignment puts it. Once the rule has moved the base,
      that doubt is about a placement the read no longer has. Keeping it means the misalignment
   is corrected and still held against the read.
2. **Measured, it finds missed indels at both depths in both samples and loses almost none**
      (70 records found against 2 newly missed, over the two samples and two depths). What it
   costs is 6 new false indel alleles in one sample at 30 reads a position (QUAL 3.5 to 41),
   and at 3 reads a position a few true alleles called with the wrong genotype.
3. **It adds nothing the user has to set.** As the default, the rule would simply do this, and
   `PVC_SHIFT_RESTORE=off` would remain for comparison runs. The time it takes was not measured
   apart; the work added is one comparison a read.

The gain is small, about 1 indel error in 100 at 30 reads a position and less at 3, so nothing
is lost by waiting either. **If the
owner prefers evidence from the whole genome or from a cohort first, the switch can stay off
and be turned on in the next genome run**; that run needs the reads collected again
(`generate-psps`), because the change acts on the reads and a psp file written without it holds
the lowered qualities.

**The alternative I do not recommend is to drop it.** Missed indels were found at both depths
in both samples, and the present behaviour has no argument for it other than that nobody had
looked.

If it becomes the default, `indel_read_end.md` §7 and §10 should say so. On this branch they
were changed, in the commit that adds this report, to say what was measured and that the
switch exists.

## 9. Where things are

- Branch `shift-restore` (worktree `../pop_var_caller-shift-restore`), not merged:
  - `Read-level indel rule: count the bases of changed ends whose quality the shift check
        lowered`: the list of lowered bases kept on each read, and the counts. No call changes.
  - `Read-level indel rule: a rewritten end can take back the qualities the shift check lowered
    (PVC_SHIFT_RESTORE=on, off by default)`.
- On rick, `~/dv-gap-day/shift-restore/`: the source (`src/`), the binary (`bin/pvc-sr`), the
  scripts (`sr_run.sh` runs the two arms, `sr_count.sh` and `sr_each.sh` the chromosome 21
  counts, `sr_tally.py` and `sr_each_tally.py` count distinct ends), the logs.
- Runs, in `~/dv-gap-day/harness/runs/` ("quick" is the harness's name for the five
  chromosomes): `sr-off-quick` and `sr-on-quick` (30 reads a position), `sr-off-quick-3x` and
  `sr-on-quick-3x`. Each holds `table.txt`, the calls, vcfeval's output
  and, in `<sample>/generate.stderr`, the lines of the changed ends. The record-by-record
  comparisons are `~/dv-gap-day/shift-restore/diff-off-to-on.txt` and `diff-off-to-on-3x.txt`.
