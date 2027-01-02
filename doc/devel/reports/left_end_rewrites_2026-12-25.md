# Two corrections to how the read-end rule judges a read's left end, built behind a switch and measured

*2026-12-25. Branch `left-end`, two commits on top of `review-tests` 60d8cf47: bbfd8a39
(correction 1) and 67030906 (correction 2). Not merged, not pushed. Both corrections are off
unless `PVC_INDEL_READ_END_LEFT` is set.*

***What was adopted (owner, 2026-12-25).** Correction 1 is now the rule's behaviour, with no
switch. Correction 2 is not in the code: as built it loses a true deletion at 30 reads a position
(§ on correction 2), and the version that accepts the substitution at either of its two places is
not built. `PVC_INDEL_READ_END_LEFT` no longer exists. The code this report measured, with the
switch and both corrections, is kept under the local tag `archive/left-end-switch` (9e96fa18).
The rest of this report is as it was written, before that decision.*

*Every count below was measured for this report on the machine `rick`, with the binary built
from 67030906, unless the sentence says it was read from the code. The data: HG002 and HG06807,
Illumina reads aligned with bwa-mem2, each sample called alone, on chromosomes 16, 19, 20, 21
and 22 (311 Mb, about a tenth of the genome), at 30 reads a position and at 10 (the 30× reads
thinned). That is one corner of what pvc is for: two human samples, one aligner, no cohort,
nothing under 10 reads a position and nothing over 30.*

The read-end rule (`doc/devel/ng/spec/indel_read_end.md`, `src/read/indel_read_end.rs`) looks
at each end of each read for an insertion or deletion that another read of the sample writes
with a gap and that explains the end's mismatches or its soft clip. It then rewrites the end to
carry the indel, leaves it as the aligner wrote it, or soft-clips it. The review of the rule's
tests (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md` §7.1 and §7.2) found two
cases where a read's left end is left as aligned and the mirror-image right end is rewritten.
This report confirms both, builds a correction for each, and measures them.

## Answer

**Both are defects: in each, the rule judges a left end against an indel placed where the
rewrite no longer writes it.** My recommendation differs between the two.

**Correction 1 (the stretch bounds the deletion where it is written): adopt.** It is one
expression, the spec's own reason supports it, and it does what it was meant to. At
HG06807 chr19:35,516,842 at 10 reads a position, a read that begins inside a repeat is rewritten
from `5S146M` to `5M3D146M` and a deletion the sample carries, missed today, is called. It
rewrites 548 more left ends in HG002 at 30 reads a position, beside the 67,923 the rule rewrites
today, and 349 in HG06807. Against truth it moves no record in HG002 and five in HG06807 (three
errors gone, two new; §5).

**Correction 2 (the fit lays the bases where the rewrite lays them): do not adopt as built.**
The defect is real: at HG06807 chr20:48,898,498 at 10 reads a position it is why a deletion and
the SNP two bases after it are both missed, and the correction finds both. At 10 reads a
position it finds 7 records missed today in HG06807 and loses none. But at 30 reads a position
it also loses a true 34-base deletion and its SNP at HG06807 chr19:3,193,130, which the rule
calls today, and the reason is in the correction itself: a substitution inside a repeat is the
same base of the molecule at the written place and at the slid place, most reads there show it
at the slid place, and correction 2 asks only the written one (§3). At 30 reads a position the
count against truth comes out one record worse in HG06807 and unchanged in HG002. It also
changes about four times as many left ends as correction 1 in HG002 at 30× (3,017 against 733),
most of them new soft clips in satellite DNA where no truth exists to judge them. A version that
accepts the substitution at either place is the natural next step; it was not built.

**Time:** no difference that the measurement can see (§6).

Neither correction can become the default with the switch kept unless a psp records it (§8).

## 1. What differs between the two ends

Three terms, as the spec uses them:

- the **anchor** of an indel is the reference base just before it;
- reads reach the rule with each indel written at the **leftmost** of its equivalent places, so
  inside a repeat the anchor is the base before the repeat;
- an indel can be **slid** right through its repeat: a deletion of one `A` in a run of ten is
  the same molecule whichever `A` is called the deleted one.

At a right end the rule lays the read's bases beyond the anchor as the indel would place them
and tests them there. At a left end it first slides the indel right as far as the repeat goes,
to find the last base of the read that the indel moves; it tests the read's bases against the
slid indel; and, since commit 34ccf11c, it then writes the indel **at the anchor**, where other
reads write it. The bases between the anchor and the slid place are left where the aligner put
them. Read from `apply_left`: for a deletion of `len` bases slid by `slide`, the rewritten read
is `before` aligned bases ending at the anchor, the deletion, and the rest of the read from
`anchor + len + 1` on, unchanged.

Both defects are places where the judgement of the left end still speaks of the slid indel
although the rewrite no longer writes it there.

## 2. Correction 1: where a left end asks whether a deletion lies in the stretch being walked

### The defect

The pileup walk covers the genome one stretch at a time, and a generic stretch ends where a
tandem-repeat segment begins. A read end is not rewritten to a deletion that reaches outside
the stretch (spec §3.9), because the walk would cut the deletion at the stretch's last base and
the tandem-repeat path, which reads its own reads as the aligner wrote them, would not see it.

The right end asks this of the deletion as written: the bases `anchor + 1` to `anchor + len`.
The left end asked it of the deletion as slid: up to `anchor + slide + len`
(`judge_left`, the call of `deletion_is_the_walks`).

**Confirmed with the review's fixture.** Ten `A` at reference positions 150 to 159; three reads
write the deletion of one `A` after 149; one read ends inside the run and one begins inside it.
With the stretch ending at 150, 155 or 158 the right end is rewritten to `90M 1D 12M` and the
left end stays `102M`. With the stretch ending at 159 or later both are rewritten; ending at
149, neither. (Test
`with_the_correction_a_left_end_is_bounded_by_the_ground_where_its_deletion_is_written`, which
asserts the default too.)

**What the spec says.** It does not name the slid place. §3.3 says "a deletion that reaches
outside the stretch the pileup walk is covering is skipped", and §3.9 gives the reason: the
walk stops a deletion at the last base of its stretch. The deletion the walk meets is the one
the rewrite wrote, after the anchor. There is a second reason for a left end, read from
`apply_left`: the rewritten read is the same as the aligned read at every position from
`anchor + len + 1` on. A tandem-repeat segment that begins inside the repeat, to the right of
the stretch, therefore sees the same bases at the same positions whether or not the left end
was rewritten. The right end, which the rule already rewrites in this situation, does move the
bases that lie in the next segment.

So this is a defect: a rewrite the rule intends, missed.

### The correction

One expression in `judge_left`: under `PVC_INDEL_READ_END_LEFT=ground` the left end asks
whether `anchor + len` lies inside the stretch. Commit bbfd8a39.

### A real site

**HG06807, chr19:35,516,842, at 10 reads a position.** The reference there is `AAAAC`, four
`AAC` and nine `A`:

    35,516,838  CTC AAAAC AAC AAC AAC AAC AAAAAAAAA CTTG
                    841   846 849 852 855 858

On one chromosome copy the sample has one `AAC` fewer (truth: `AAAC>A` at 35,516,842, `1|0`).
Reads that cross the repeat write that as a 3-base deletion after 35,516,842, the leftmost
place: for example `93M3D58M` from 35,516,750. One read begins inside the repeat (read
`A00325:426:HTTMGDSX2:2:1126:13648:34835`, first of its pair):

| | first aligned base | CIGAR |
|---|---:|---|
| as bwa-mem2 aligned it | 35,516,846 | `5S146M` |
| today | 35,516,846 | `5S146M` |
| with correction 1 | 35,516,838 | `5M3D146M` |

Its five clipped bases are `CTCAA`, the reference's bases at 35,516,838 to 842: the five bases
before the deletion. Its 146 aligned bases match the reference and stay where they were. The
deletion can be slid 14 bases to the right, where it would end at 35,516,859. Today the rule
does not try this left end; with correction 1 it does, so the stretch being walked ends
somewhere from 35,516,845 to 35,516,858. (Inferred from the two outcomes. I did not read the
repeat catalog to see where the next segment begins.)

The call: today the VCF has no record at the site, and the truth's deletion is counted as
missed. With correction 1 there is `chr19 35516842 AAACAACAAC AAACAAC`, `0/1`, QUAL 7.6, with 7
reads for the reference and 2 for the deletion, and the deletion is counted as found. This is
the one record that correction 1 moves in the count against truth at this depth (§5).

### How many read ends

Distinct left ends whose outcome differs between *today* and *correction 1*, on the five
chromosomes. In brackets, those whose first aligned base lies in the region the calls are scored
in. For scale, the last two rows give what the rule does today.

| left ends | HG002 30× | HG06807 30× | HG002 10× | HG06807 10× |
|---|---:|---:|---:|---:|
| as aligned today, rewritten with correction 1 | 548 [143] | 349 [166] | 135 [42] | 106 [52] |
| as aligned today, clipped with correction 1 | 75 [8] | 42 [11] | 11 [5] | 10 [5] |
| rewritten today, clipped with correction 1 in at least one stretch | 76 [4] | 27 [5] | 6 [1] | 8 [2] |
| any other change | 34 [6] | 21 [4] | 4 [1] | 3 [0] |
| *left ends rewritten today* | 67,923 | 63,830 | 20,494 | 20,001 |
| *left ends clipped today* | 23,884 | 18,717 | 5,135 | 4,649 |

So correction 1 rewrites about 8 more left ends for every 1,000 the rule rewrites today in HG002
at 30× (548 against 67,923) and about 5 in HG06807 (349 against 63,830).

The second and third rows are not rewrites. An end that is now tried against a deletion it was
not tried against before can fit it and be clipped by the weighing of spec §3.6, and an end that
fitted one deletion can now fit two, which the weighing clips unless the sample carries exactly
one of them. Both follow from the rule as specified once the deletion is tried.

**A second real site, at 30 reads a position: HG002, chr21:16,747,653.** The sample lacks 20
bases on both chromosome copies (truth `1|1`). Six left ends that begin inside the repeat are
left as aligned today and are rewritten with correction 1, for example `148M` from 16,747,656
becomes `18M20D130M` from 16,747,636. The call is `1/1` in both arms; the reads counted for the
deletion go from 17 to 23 and QUAL from 562.8 to 739.1.

## 3. Correction 2: where the fit of a left end lays the read's bases

### The defect

An end *fits* an indel when every base the indel moves is the reference's base where the indel
lays it, or a substitution the sample carries there (spec §3.4). The left end tested this with
the indel slid: all the read's first bases laid to end at `anchor + slide`. The rewrite lays
them differently (§1): the bases between the anchor and the slid place stay where the aligner
put them, `len` positions to the right of where the fit tested them. Inside a repeat the
reference has the same base at both places, so the two layouts agree for every base that
matches the reference. They disagree for a base that does not: a substitution inside the
repeat.

**Confirmed with the review's fixture.** The same ten `A`. The molecule lacks one `A` and has a
`C` in the run; the three reads that write the deletion show the `C` at 154. The read that ends
in the run is rewritten to `90M 1D 12M` and keeps the `C` at 154. The read that begins in the
run is aligned `102M` from 149 and shows the `C` at 154 as aligned; the fit lays it on 153,
where no read shows a `C`; the end does not fit and stays as aligned. (Test
`with_the_correction_a_left_end_keeps_a_substitution_inside_the_repeat_of_its_deletion`.) The
same happens at an insertion, which the review did not try: eleven `A` for ten and a `C` at
154; the right end is rewritten to `90M 1I 13M`, the left end stays as aligned (test
`…_of_its_insertion`).

**What the spec says.** §3.4: "Lay the read's bases beyond the indel as the indel would place
them." The rewrite places them with the indel at the anchor. §3.5 judges a substitution by the
reads that show it away from their ends; on the chromosome copy that carries the indel those
reads write the gap, at the leftmost place, so they show the substitution at the position the
rewrite gives it and not at the slid one. So this too is a defect.

**The defect has a second face, which the review did not describe.** An end whose bases fit
only against the slid indel is, today, taken as fitting, and is then rewritten or clipped on a
layout the rewrite does not produce. The module's test
`a_left_end_with_no_base_before_a_deletion_does_not_fit_it` holds such a read: two bases of it
are substitutions the sample carries at 152 and 153, six positions left of where the rewrite
would leave them (161 and 162), where only one of the two is carried. Today the read "fits" and
is clipped. Laid as written it does not fit and stays as aligned.

### The correction

Under `PVC_INDEL_READ_END_LEFT=fit` (`ground+fit` sets both corrections), commit 67030906:

- the fit is tested with the bases laid as the rewrite lays them: the bases before the indel
  to end at the anchor, and the bases between the indel as written and the slid place where
  the aligner put them. For a deletion, and for an insertion written at its anchor. A read
  that begins inside the inserted bases is written differently (spec §3.4, last case) and is
  judged as before;
- the mismatches the indel is asked to explain, and those weighed as "the end as aligned"
  (spec §3.6), are the ones on bases the rewrite moves. A substitution on a base that both
  readings lay at the same place speaks for neither. Without this the fixture's read would be
  clipped, not rewritten: its `C` at 154 is a carried substitution of the end as aligned.

It is a larger change than correction 1: it changes which ends fit, in both directions.

### A real site

**HG06807, chr20:48,898,498, at 10 reads a position.** The reference has seven `A` at
48,898,492 to 498 and seven `T` at 499 to 505:

    48,898,488  CTAC AAAAAAA TTTTTTT AATTAG

On one chromosome copy the sample lacks one `T` and has `G` for the next (truth: `AT>A` at
48,898,498 and `T>G` at 48,898,500, both `1|0`). Two reads that are not marked as duplicates
cross the run and write it so: `94M1D57M` from 48,898,405 and `58M1D93M` from 48,898,441, each
with the deletion after 498 and `G` at 500. One read begins inside the run of `A` (read
`A00325:426:HTTMGDSX2:2:2521:3387:36573`, second of its pair); its first bases are
`AAAAAGTTTTT`:

| | first aligned base | CIGAR | its `G` lies on |
|---|---:|---|---:|
| as bwa-mem2 aligned it | 48,898,495 | `151M` | 48,898,500 |
| today, and with correction 1 | 48,898,495 | `151M` | 48,898,500 |
| with corrections 1 and 2 | 48,898,494 | `5M1D146M` | 48,898,500 |

As aligned, the read's fifth `A` lies on the `T` of 48,898,499 and its `G` on 500. Today the
fit slides the deletion to the end of the run of `T` and lays the read's first six bases one
position to the left: the `G` on 499, where no read shows a `G`. The end does not fit. Laid as
the rewrite lays it, the five `A` go on 494 to 498 and the `G` stays on 500, where the two
reads above show it: the end fits and is rewritten.

The call: today, and with correction 1, the VCF has no record there, and the truth's deletion
and SNP are both counted as missed. With correction 2 there is
`chr20 48898498 ATTTTTTT AGTTTTT`, `0/1`, QUAL 8.5, with 7 reads for the reference and 3 for
the allele, which spells the deletion and the `G` together; both truth records are counted as
found. Two reads were not enough to write the record and the third was.

This is the fixture of the review at a real site: a one-base deletion in a run and a
substitution inside the run.

### How many read ends

Distinct left ends whose outcome differs between *correction 1* and *corrections 1 and 2*, in
the same form as §2.

| left ends | HG002 30× | HG06807 30× | HG002 10× | HG06807 10× |
|---|---:|---:|---:|---:|
| as aligned, now rewritten | 568 [27] | 634 [121] | 158 [6] | 187 [45] |
| as aligned, now clipped | 1,897 [0] | 508 [0] | 458 [0] | 128 [0] |
| rewritten, now clipped in at least one stretch | 153 [0] | 90 [4] | 51 [0] | 21 [3] |
| rewritten, now as aligned | 45 [0] | 40 [8] | 10 [0] | 11 [2] |
| clipped, now rewritten | 73 [0] | 80 [10] | 14 [0] | 5 [1] |
| clipped, now as aligned | 15 [0] | 26 [0] | 8 [1] | 9 [0] |
| any other change | 266 [5] | 158 [2] | 80 [0] | 47 [0] |

Three things to read in this table.

**Most of the changed ends lie outside the region the calls are scored in.** In HG002 at 30×,
32 of 3,017 changed ends begin inside it; in HG06807, 145 of 1,536. The count against truth
(§5) therefore says nothing about most of what correction 2 does.

**The largest row is new clips, and they are in satellite DNA beside two centromeres.** Of
HG002's 1,897 at 30×, 1,272 begin in chr16:46–47 Mb, 501 in chr16:34–35 Mb and 107 in
chr20:31–32 Mb. For 1,684 of the 1,897 (and 445 of HG06807's 508) the log of the weighing says
the same thing: the end fits a deletion of 20 bases or more that the sample does not carry, and
every mismatch of the end as aligned is a substitution the sample carries. Row 1 of spec §3.6
would leave such an end as aligned, except that it excludes indels of 20 bases or more, so the
end falls to row 4 and is clipped. These ends did not fit with the bases laid at the slid place
and do fit laid as the rewrite lays them. Whether clipping them is right is a question about the
20-base limit in satellite DNA, which this report did not look into; no truth covers those
places.

**The newly rewritten ends are the case the correction was built for.** In HG002 at 30×, 386 of
the 568 (HG06807: 435 of 634) fit exactly one deletion shorter than 20 bases, which the sample
carries. Insertions are rare: 7 of HG06807's 634.

**Correction 2 also takes rewrites away, and one of them loses a true deletion: HG06807,
chr19:3,193,130, at 30 reads a position.** The reference has a 34-base unit two and a bit times.
On one chromosome copy the sample lacks one unit and has `G` for `C` in what is left (truth: a
34-base deletion at 3,193,130 and `C>G` at 3,193,182, both `0|1`). One read writes it so:
`58M34D93M` from 3,193,073, with its `G` on 3,193,182. Many more reads of that copy cross the
place without a gap, and in those the same `G` lies one unit to the left: 15 of the 31 reads
over 3,193,148 show `G` there, against 8 of the 31 over 3,193,182 (duplicates excluded, any
base quality). Three reads begin after the deleted unit with a soft clip, for example read
`A00325:426:HTTMGDSX2:2:1560:25672:9752`, `24S127M` from 3,193,165, with `G` on 3,193,182.

| | what the fit asks of the `G` | the three left ends | the record at 3,193,130 |
|---|---|---|---|
| today, and with correction 1 | laid on 3,193,148: the sample carries a `G` there | rewritten to the deletion | deletion and `G` in one allele, `0|1`, QUAL 281.2, 4 reads for it and 8 for the reference |
| with corrections 1 and 2 | laid on 3,193,182, where the rewrite leaves it: not carried | as aligned | no record |

So the argument of "What the spec says" above has a gap. It assumed that the reads of the copy
with the indel write the gap and so show the substitution at the written place. Here most of
them do not write the gap, and they show it at the slid place. In a repeat the two places are
the same base of the same molecule. Correction 2 as built asks only the written place; today's
rule asks only the slid place. Neither asks both. A rule that accepted the substitution when the
sample carries it at either place was not built and not measured.

## 4. How the calls were measured

The design is that of `doc/devel/reports/reviews/shift_check_qualities_on_rewritten_ends_2026-12-24.md`
§6.

- **Three arms, one binary** (67030906): the switch unset (*today*), `ground` (*correction 1*),
  `ground+fit` (*corrections 1 and 2*). `PVC_READ_STRAY=on` in all, which is also the default.
- **Each arm collected its reads from the alignments** (`generate-psps` on the CRAM, with
  `--call-satellites` as the harness runs it), because the corrections act where reads are
  prepared.
- **One parameters file per sample and depth**, fitted by `estimate-parameters` on the *today*
  arm and used for all three arms, so nothing fitted differs between arms. The three calls were
  made with `--no-inbreeding-segments`: the segments file is fitted on one psp, and the
  command's help says it is refused beside another (I did not try it). `estimate-parameters` found both samples not inbred,
  with no segments, at both depths.
- **Scoring** as the harness on rick does it (`~/dv-gap-day/harness/score.sh`, copied): RTG
  vcfeval against each sample's dipcall truth made from its assembly, inside dipcall's
  confident region within GIAB v4.2.1's HG002 region. Counts are VCF records. In *genotype
  mode* a right allele with a wrong genotype counts as one false and one missed record; in
  *allele mode* only the allele's presence counts. DeepVariant 1.10.0 on the same reads was
  scored by the harness earlier, the same way.
- **Low depth is 10 reads a position**, the harness's own thinned alignments, because
  DeepVariant is scored there. The 3-reads-a-position alignments exist on rick but DeepVariant
  was never run on them, so that depth was not run.
- **The read ends** come from `PVC_INDEL_READ_END_LOG=each`, which prints one line for each end
  the rule changes. A read that crosses the edge of a stretch is judged once in each stretch,
  so I counted distinct ends (read name, position and side), not lines.
- **Truth was used only to count.** Nothing in either correction was fitted or chosen against
  it.

## 5. The calls against truth

**The size of what is being changed.** False and missed records of pvc today, with DeepVariant
on the same reads beside it, genotype mode, on the five chromosomes. The *today* arm at 30×
gives the same four counts for each sample as the harness's run of the day before, so the arm
is the caller as it stands.

| sample, depth | | false SNP | missed SNP | false indel | missed indel |
|---|---|---:|---:|---:|---:|
| HG002, 30× | pvc today | 1,113 | 3,377 | 521 | 1,097 |
| | DeepVariant | 699 | 2,676 | 355 | 871 |
| HG06807, 30× | pvc today | 2,523 | 8,013 | 1,169 | 3,375 |
| | DeepVariant | 1,918 | 7,088 | 964 | 3,090 |
| HG002, 10× | pvc today | 5,402 | 19,290 | 2,618 | 7,301 |
| | DeepVariant | 3,804 | 19,395 | 2,528 | 7,474 |
| HG06807, 10× | pvc today | 8,863 | 24,512 | 3,790 | 11,705 |
| | DeepVariant | 5,531 | 24,248 | 3,925 | 12,653 |

**What each correction moves**, genotype mode: errors of the arm before that the arm after does
not make (*fixed*) and the reverse (*new*). A cell without a number is 0 fixed and 0 new.

| sample, depth | step | false SNP | missed SNP | false indel | missed indel |
|---|---|---|---|---|---|
| HG002, 30× | correction 1 | | | | |
| | correction 2 | | | | |
| HG002, 10× | correction 1 | | | | |
| | correction 2 | | | | |
| HG06807, 30× | correction 1 | | 1 new | 1 fixed, 1 new | 1 fixed |
| | correction 2 | | 1 fixed, 1 new | 1 fixed, 1 new | 1 fixed, 2 new |
| HG06807, 10× | correction 1 | | | | 1 fixed |
| | correction 2 | | 5 fixed | | 2 fixed |

In HG002 neither correction changes one scored record, in either mode, at either depth. In
HG06807 the totals after both corrections are: at 30×, missed SNPs 8,013 to 8,014 and the other
three counts unchanged; at 10×, missed SNPs 24,512 to 24,507 and missed indels 11,705 to 11,702.
In allele mode the same two steps give, at 30×, correction 1: 1 new missed SNP and 1 new false
indel; correction 2: 1 new missed SNP and 1 new missed indel; at 10×, the same records as in
genotype mode, all fixed.

DeepVariant's counts do not move, so against it: no change in HG002; in HG06807 at 10×, 8 fewer
missed records out of the 36,217 pvc misses today; at 30×, one more.

**The records, one by one** (HG06807; the kind of region is the harness's).

Correction 1:

- chr19:35,516,842, 10×: the missed deletion of §2, found. Repeat.
- chr16:47,860,057 and 47,860,060, 30×: a false indel gone and a missed indel found, in one
  repeat. Three left ends beginning at 47,860,081 with a soft clip are rewritten to a 20-base
  deletion after 47,860,060.
- chr21:39,534,482 and 39,534,493, 30×: a new false indel and a new missed SNP (`T>C`), eleven
  bases apart. I did not read the reads at this site.

Correction 2:

- chr20:48,898,498 and 48,898,500, 10×: the deletion and SNP of §3, found.
- chr19:22,703,029 (a 40-base deletion) with the SNPs at 22,703,096 and 22,703,113,
  chr19:2,553,658 (SNP) and chr20:23,711,965 (SNP), 10×: found. Four of these seven records of correction 2 at 10× are in
  segmental duplications and three in repeats.
- chr20:20,939,447, 20,939,506 and 20,939,514, 30×: a false indel gone, a missed indel and a
  missed SNP found.
- chr19:3,193,130 and 3,193,182, 30×: the deletion and SNP of §3, lost.
- chr16:47,860,057 and 47,860,060, 30×: the two records correction 1 had fixed come back as
  errors. With the bases laid as written, the three ends fit two deletions the sample carries,
  not one, and the weighing clips them (at 47,860,108).

**Records that change at all**, scored or not, between arms (VCF lines on the five chromosomes;
HG002 at 30× has 475,626 today). Each changed record is counted once, under the first column
that applies.

| sample, depth | step | new record | record gone | genotype changed | read counts changed | only quality or phase changed |
|---|---|---:|---:|---:|---:|---:|
| HG002, 30× | correction 1 | 3 | 2 | 0 | 43 | 23 |
| | correction 2 | 6 | 5 | 1 | 185 | 35 |
| HG06807, 30× | correction 1 | 4 | 2 | 0 | 63 | 18 |
| | correction 2 | 8 | 10 | 1 | 204 | 46 |
| HG002, 10× | correction 1 | 0 | 0 | 0 | 20 | 12 |
| | correction 2 | 6 | 4 | 0 | 79 | 14 |
| HG06807, 10× | correction 1 | 3 | 0 | 0 | 31 | 4 |
| | correction 2 | 10 | 2 | 1 | 84 | 16 |

Correction 2 changes about three times as many records as correction 1, and at 30× in HG06807
it removes more records (10) than it adds (8).

## 6. Time

**No difference that the measurement can see.** The requirement was "not measurably slower".

The cleanest comparison: `generate-psps` on chromosome 21 of HG002 at 30 reads a position,
without the rule's log, four processes started together on rick (32 cores, Xeon E5-2667 v4,
shared with two other jobs that night), three times, the second and third pinned to 8 cores
and with the order of starting changed. The fourth process is the binary from before the two commits.
User CPU seconds:

| | before the commits | today (switch unset) | correction 1 | corrections 1 and 2 |
|---|---:|---:|---:|---:|
| first run | 719.5 | 725.0 | 720.7 | 731.3 |
| second run | 624.4 | 619.9 | 620.1 | 619.9 |
| third run | 615.6 | 634.4 | 628.6 | 624.0 |
| mean | 653.2 | 659.8 | 656.5 | 658.4 |

The first two columns run the same code on the same reads and differ by up to 3% within a run
(615.6 against 634.4), and the first run took 17% longer than the third. The arms with a correction
fall inside that: their means are below the *today* arm's. A difference under about 3% would
not show here.

The full runs (five chromosomes, with the log of every changed end, three arms at a time) agree.
User CPU seconds for `generate-psps`, today / correction 1 / corrections 1 and 2: HG002 30×
4,403.6 / 4,471.5 / 4,509.9; HG06807 30× 4,952.1 / 5,043.0 / 5,067.4; HG002 10× 1,854.8 /
1,751.5 / 1,864.8; HG06807 10× 1,934.3 / 2,013.9 / 1,929.2. At 30× the arms are ordered, 1.5% to
2.4% apart; at 10× they are not, and arms differ by up to 6% in either direction. Those runs
shared the machine with a test suite that took its load to 50, and were pinned to 8 cores part
of the way through the 10× runs.

In the code, correction 1 changes one addition. Correction 2 does the same comparisons over the
same bases at other positions, for ends that reach the fit; 154,945,048 read ends were judged in
HG002 at 30× in both arms. Memory was not measured; neither correction allocates.

## 7. With the switch unset the output is unchanged

Measured on chromosome 21 of HG002 at 30 reads a position. Two binaries read the same
alignments with no switch set: one built from `review-tests` 60d8cf47, before the two commits,
and one from 67030906.

- **The psp files** are the same size, 524,783,951 bytes, and differ in 46 bytes, all between
  byte 262,823 and byte 263,558, in the header: 37 characters of the build's commit, the 4 that
  differ between the two binaries' file names and the 5 that differ between the two output
  directories' names (both names were chosen with the same length so that this comparison could
  be made). Every byte after the header is the same.
- **The calls**, made from each psp with one parameters file: the 65,357 VCF records are the
  same bytes (`cmp` on everything but the `##` header lines).

In the code, with the switch unset each changed expression computes the value it computed
before: `explains_until` equals `pivot`, the position asked of the stretch is
`anchor + slide + len`, and the new branches of the fit are not taken. The assertions of the module's 68 earlier
tests pass unchanged.

## 8. What adopting a correction would need

- **A recorded setting.** A psp records the 13 settings its reads were prepared with
  (`src/run/read_preparation_provenance.rs`), and `call-from-psps` refuses a cohort whose files
  disagree. `PVC_INDEL_READ_END_LEFT` is not among them: two psps written under different
  values look alike to pvc. That is acceptable for a measurement and not for a default. If a
  correction is adopted as the default with the switch kept for comparison runs, the switch
  needs a 14th recorded setting; if it is adopted and the switch deleted, it needs none.
- **The spec.** §3.3 and §3.9 of `indel_read_end.md` should say that the stretch bounds the
  deletion as written, at both ends. For correction 2, §3.3 (the pivot), §3.4 (deletion and
  insertion at a left end) and §3.6 ("the end as aligned … the fit with the rightmost pivot")
  describe the slid layout and would be rewritten.
- **The test that documents today's behaviour.** The second half of
  `a_left_end_with_no_base_before_a_deletion_does_not_fit_it` asserts the clip that correction
  2 removes.

## 9. What was not measured

- **Any cohort.** Each sample was called alone. What "the sample carries" means with many
  samples (spec §8.2) was not exercised.
- **Depths other than 10 and 30 reads a position.** Not 3, where one read is often all there
  is, and not above 30.
- **The rest of the genome.** Five chromosomes, 311 Mb.
- **Another aligner, another species, another read length.** bwa-mem2 on human Illumina reads
  only. Where a soft clip is left and where a gap is written are the aligner's choices, and
  both corrections act on exactly those ends.
- **Most of what correction 2 changes.** 32 of the 3,017 left ends it changes in HG002 at 30×
  begin inside the scored region (§3). The new clips in satellite DNA were counted and their
  cause read from the rule's log; whether they are right was not judged.
- **Correction 2 without correction 1.** The value `fit` exists and is tested, but only
  `ground` and `ground+fit` were run on rick.
- **The calls with inbreeding segments.** All arms were called with `--no-inbreeding-segments`;
  both samples were found not inbred, so I expect no difference, but it was not run.
- **Two sites named in §5 whose reads I did not read**: chr21:39,534,482 (correction 1's new
  errors) and chr20:20,939,447 (correction 2's fixes at 30×).
- **Where the next tandem-repeat segment begins at chr19:35,516,842**: inferred from the two
  outcomes, not read from the catalog.
- **A rule that accepts a substitution at the written place or the slid one**: not built.

## 10. Tests

`./scripts/dev.sh cargo test --lib --tests` on the tree of this report's commit (run when this
section alone was still to be written):

    test result: ok. 6008 passed; 0 failed; 15 ignored; 0 measured; 0 filtered out; finished in 127.52s

for the library, and every integration test passing: `call_from_psps_recorded_settings` 6,
`call_from_psps_regions_refusal` 1, `inbreeding_segments` 10, `module_architecture` 4 (1
ignored), `ng_calling_loop_calls_genotypes` 19, `ng_candidate_selection_truth_recall` 4,
`ng_repeat_catalog_differential` 14, and the two examples' tests, 2 and 27.

`read::indel_read_end` has 73 tests, 5 of them new, and one earlier test gained a stanza:

- for correction 1, `with_the_correction_a_left_end_is_bounded_by_the_ground_where_its_deletion_is_written`;
- for correction 2, `with_the_correction_a_left_end_keeps_a_substitution_inside_the_repeat_of_its_deletion`,
  `…_of_its_insertion`, `with_the_correction_a_carried_substitution_before_the_indel_still_clips_a_left_end`,
  and the stanza in `a_left_end_with_no_base_before_a_deletion_does_not_fit_it`;
- for the switch, `the_left_end_corrections_are_off_unless_named`, and the rows of the table in
  `src/cli/environment_switches.rs`.

Each test of a correction asserts an outcome that the rule gives only with the switch set, and
beside it the outcome with the switch unset.

## 11. Where things are

- **Code:** worktree `../pop_var_caller-left-end`, branch `left-end`. `src/read/indel_read_end.rs`
  (`LeftEndCorrections`, `judge_left`), `src/read/misplacement.rs`,
  `src/locus_generation/pileup/generator.rs`, `src/cli/environment_switches.rs`.
- **The switch:** `PVC_INDEL_READ_END_LEFT` = unset or `off`, `ground`, `fit`, `ground+fit`.
  Any other value stops the run.
- **On rick, `~/dv-gap-day/left-end/`, 44 GB**, all of it made for this report:
  - `runs/` (36 GB): one directory per depth and arm, `{10x,30x}-{today,ground,groundfit}`, 7.8
    GB each at 30× and 4.2 GB at 10×, each with `HG002/` and `HG06807/` holding the psp, the
    log of the rule (`generate.stderr`), the calls and the vcfeval output; `table.txt` and
    `errors.tsv.gz` per arm; `diff_vs_*.tsv.gz` and `diff-*.txt` for the records that change;
  - `trial/`, `trial2/` and `trial3/` (2.0 GB each): chromosome 21 of HG002, for §6 and
    §7;
  - `src/` and `src-before/` (1.1 GB each): the clones at 67030906 and 60d8cf47 with their
    builds; `bin/` (205 MB): the two binaries;
  - `ends/`, `sites/`, `post-10x.txt`, `post-30x.txt`: the counts of §2, §3 and §5;
  - the scripts (`lib.sh`, `gen.sh`, `est.sh`, `call.sh`, `main.sh`, `timing.sh`, `post.sh`,
    `ends.py`, `sites.py`, `why.py`) and `h/`, a copy of the harness's scoring scripts.

  Nothing was deleted. The psp files and the rule's logs are most of the 44 GB and are needed
  only to redo the counts.
