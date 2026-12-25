# ng — read ends that cross an indel the aligner did not write (the read-level indel rule)

*Spec, written 2026-12-24 from the code at `principled` e416ac89. **Status: BUILT, and the default
since 2026-12-22** (owner, "at least temporarily", commit c4cf81f0). The rule was built and
measured before it had a specification; this document describes what the code does, with every
constant and limit, so that the rule can be judged and rebuilt from here. Where a day report or a
review disagrees with the code, the code is described and the disagreement is listed in §11.*

*It belongs with [`read_preparation.md`](read_preparation.md) (the step before it),
[`read_likelihoods.md`](read_likelihoods.md) §5.3 (the re-read at calling that shares its switch,
§5 here) and [`psp_file_format.md`](psp_file_format.md) (§6 here). Code:
`src/read/indel_read_end.rs`. Review:
[`../../reports/reviews/read_level_indel_rule_2026-12-23.md`](../../reports/reviews/read_level_indel_rule_2026-12-23.md).
The measurements are in day reports that live on the branch `dv-gap`
(`doc/devel/reports/` and `doc/devel/ng/research/deepvariant_gap_overview.md` there), not on
`principled`; §9 names each.*

## 1. The problem

**A read that ends a few bases past an insertion or deletion is usually aligned without the gap.**
An aligner opens a gap only when the bases beyond it pay for it. bwa-mem charges 6 for opening a
gap and 1 for each base of it, and earns 1 for each matching base, so a read that goes on for only
a few bases past an indel scores better laid straight on. Its last bases then either show as
mismatches or are left out of the alignment: a *soft clip*, bases the aligner kept in the record
but did not align.

**One site: HG002, chr7:143,341,571.** The sample carries a 3-base deletion there on both
chromosome copies, inside a run of `AAT` units, and 28 bases further on, just past the run, the
substitution `T>A` at chr7:143,341,599, also on both copies. At 30 reads a position, 29 of the 40
reads at the deletion are aligned with it as a gap (bwa-mem2). Three reads that end a few bases
past the run are not:

| read begins | as aligned by bwa-mem2 | what the molecule carries |
|---:|---|---|
| 143,341,450 | 144 bases without a gap, to 143,341,593; last 4 bases soft-clipped | the 3-base deletion, and `A` at 143,341,599 |
| 143,341,451 | 143 bases without a gap; last 5 soft-clipped | the same |
| 143,341,453 | 141 bases without a gap; last 7 soft-clipped | the same |

Inside a run of repeated units a missing unit does not show until the run ends: up to there the
read's bases match the reference without a gap. The aligner laid these three reads so and
soft-clipped their last 4 to 7 bases. As aligned, each of them runs across the place of the
deletion with no gap, and none of them reaches the substitution.

Laid with the deletion, each read's last bases move three positions on, match the reference, and
show `A` at 143,341,599. With the rule the three reads are rewritten so, and a fourth read end
with them. Called on the 1,000 bases around the site (30 reads a position, pvc at 240d60b8,
measured by the session that worked on the gap to DeepVariant, report `day_2026-12-23_readend4.md`
§2.1): the deletion goes from 28 reads to 33, the `A` from 33 to 36.

**What it costs when the reads are not moved.** A read laid straight across an indel covers every
position of the indel's locus, so the caller does not take it for a read that saw only part of the
locus. It counts as a whole read of the reference, or of a substitution allele that no chromosome
carries. At HG002 chr10:89,873,736 the sample carries a 12-base insertion on both copies; without
the rule 5 reads count for the reference and 21 for the insertion and the call is `0/1`, with the
rule 2 and 25 and the call is `1/1` (30 reads a position, pvc at 77d516b1, report
`day_2026-12-22_readend_merged.md` §5.2).

**The same site shows why the readings have to be weighed.** One read at chr7:143,341,571 (it
begins at 143,341,454) is aligned by bwa-mem2 with a *4-base* deletion after 143,341,592 instead.
For a read that ends there, "3 bases deleted, then `T>A`" and "4 bases deleted 21 bases further
on, no substitution" spell the same bases. The three clipped ends fit both. The rule as it was
first made the default (c4cf81f0) moved them to the 4-base deletion, which put the reference's
`T` under their base at 143,341,599: three reads of `A` became three reads of `T`, and the
homozygous substitution was called `0/1` at QUAL 993. 29 reads write the 3-base deletion and one
writes the 4-base one. The rule as it stands counts them before it chooses (§3.5, §3.6).

## 2. What the rule does, and where it runs

**The rule.** For each end of each read, the rule looks for an indel that *another read of the
same sample writes with a gap* and that explains the end's mismatches or its soft clip. An end
that such an indel explains has two or more *readings*: as the aligner wrote it, and one for each
indel it fits. The sample's other reads weigh the readings. The rule then does one of three
things: it rewrites the end's alignment to carry the indel; it leaves the end as the aligner wrote
it; or, when the sample's reads do not say which reading is right, it soft-clips the end at the
indel, so that the read no longer crosses the indel's locus and counts for no allele there.

**Where it runs.** On the generic path only, the SNP/indel caller
([`glossary.md`](glossary.md)), while one sample's reads are collected: in `generate-psps` and in
the first half of `call-from-alignments`. The order for one read is:

1. **Read preparation** ([`read_preparation.md`](read_preparation.md)): the read's own indels are
   left-aligned, and the shift check (§7) may lower some base qualities.
2. **The look-ahead** (`MisplacementLookahead`, `src/read/misplacement.rs`): the step that holds
   each read back until the stream has passed the read's last base, so that every read overlapping
   it has arrived. It compares each read with the reference and keeps, for each position, how many
   reads cover it and how many show each substitution. It exists to weigh reads that may come from
   another copy of their sequence; the rule uses its counts.
3. **The rule** judges the read when the look-ahead lets it go, and may change its alignment.
4. **The look-ahead weighs the read** as it then stands (§3.7).
5. **The pileup walk**, which records what each read shows at each position, receives the read.

The read is changed before the pileup walk sees it. Nothing is taken back later and no candidate
allele is withdrawn: the substitution allele that a cut end would have made is never recorded.

**What it does not touch.** The STR path fetches its own reads and classifies them as the aligner
wrote them, so the rule changes no read there (§3.9, first limit). The rule never changes a base
or a base quality, never drops a read, and never consults another sample.

**The switch.** `PVC_INDEL_READ_END`, an environment variable, checked when the command starts
and read once. It also sets two re-reads made at calling (§5). **It is read where reads are
collected**: by `generate-psps`, which writes the value into the psp, and by
`call-from-alignments`. `call-from-psps` does not read it: it takes the value its psp files
record (§6).

| value | the rule, while reads are collected | at calling: a spelling one base apart | at calling: a spelling two bases or more apart |
|---|---|---|---|
| unset, empty, `on`, `reads` (**the default**) | on | re-read sample by sample | re-read sample by sample |
| `reads-only` | on | never re-read | re-read sample by sample |
| `one-base` (the default from 2026-12-20 to 2026-12-22) | off | re-read sample by sample | re-read in every sample |
| `off` (as before 2026-12-20) | off | never re-read | re-read in every sample |

Any other value is refused before the run reads anything (`IndelReadEndSetting::parse`,
`indel_read_end.rs:168–178`; `src/cli/environment_switches.rs:113`). `PVC_INDEL_READ_END_LOG`, set
to anything, prints for each sample and chromosome how many reads were judged and how many ends
were rewritten and clipped; set to `each`, it also prints one line per end that fits an indel and
one per end changed.

## 3. The rule, step by step

A bare line number, such as `:415`, is a line of `src/read/indel_read_end.rs` at e416ac89; lines
of other files carry the file's name.

Terms used below, each as the code uses it:

- **An indel a read writes**: an insertion or a deletion in the read's own alignment (its CIGAR),
  with at least one aligned base before it. The rule keeps each as: the reference base before it
  (its *anchor*), its length, and for an insertion its bases.
- **A read end**: at the right, the read's last aligned run of bases and the soft clip after it;
  at the left, the first aligned run and the soft clip before it. Hard clips are skipped over.
- **A mismatch**: an aligned base that is not the reference's base. Bases other than `A`, `C`,
  `G`, `T`, in the read or in the reference, never count as equal.
- **Interior**: a position is interior to a read when it lies 20 aligned bases or more from both
  of the read's aligned ends (`INTERIOR_MARGIN`).

### 3.1 What the rule knows when it judges a read

The rule keeps three things for one sample's read stream, filled as each read enters the
look-ahead (`observe`, `indel_read_end.rs:415–476`):

- **The indels the sample's reads write**, each with the number of reads that write it (its
  *writers*). An indel is recorded only if it is 1 to 100 bases long (`MAX_EVENT_LEN`) and has an
  aligned base before it; an insertion also needs an aligned base after it, because an insertion
  that a read's alignment begins or ends in may be only part of a longer one. Two insertions are
  the same indel when they have the same anchor, length and bases.
- **The substitutions the sample's reads show**, at base quality 20 or more: for each position and
  base, how many reads show it, and how many of those show it at an interior position.
- **The depth at each position**: the reads covering it with a base of quality 20 or more, as the
  look-ahead counts them (`note_depth`, `:488–509`). It is known from the read's first aligned
  base to 20 bases past its last, as the aligner wrote them, and for the 20 bases before its first
  where a read judged earlier covered them.

A read is judged when the look-ahead releases it, which is when a later read starts past its last
base. By then every read overlapping it has been recorded. Reads that end before the stretch being
walked but overlap its first reads are recorded too and never judged (§3.9).

A read with no indel recorded between 662 bases before its first aligned base and its last
aligned base is not examined further (`reread`, `:588–598`). For any other read the rule copies
the reference from 602 bases before the read to 602 bases after it, shortened at the contig's
first and last base (`:599–626`).

### 3.2 Which ends are examined

An end is examined only if, as aligned, it shows something an indel could explain
(`judge_right`, `:842–855`; `judge_left`, `:1041–1053`):

- a mismatch in its aligned run, at any base quality; or
- a soft clip that, laid straight on from the aligned end with no gap, differs from the reference
  in at least one base.

**An end that matches the reference is never touched, clipped or not.** Inside a run of one base a
clip that equals the reference fits with an indel and without it, and says nothing.

Two more conditions:

- the operation next to the end's clip must be a run of aligned bases; a read whose alignment
  begins or ends in an insertion or deletion is not judged at that end;
- a left end with a soft clip longer than 300 bases is left alone (`MAX_LEAD_CLIP`, `:1031`),
  which bounds how far left a rewritten read can start (§3.8).

The right end is judged first and changed first; the left end is then judged on the read as the
right end's change left it.

### 3.3 Which indels are tried on an end

For the right end, every recorded indel (`:860–879`):

- whose anchor lies inside the end's aligned run; and
- that lies within 60 bases of the read's last aligned base (`END_REACH`), the distance taken
  from the place nearest the read's end. Reads reach the rule with their indels written at the
  leftmost of the equivalent places, so inside a repeat the written place is the repeat's start.
  An indel written further back than 60 bases is tried when, moved right through the repeat it
  lies in, it comes within 60 bases; it may be moved by up to 100 bases (`MAX_SLIDE`). A deletion
  moves one base on while the base it would take in equals the base it would give back; an
  insertion while the next reference base equals the inserted base it rotates past
  (`slide_through_repeat`, `:732–749`).

For the left end, every recorded indel (`:1054–1086`):

- whose first reference base after it, as written, lies inside the end's aligned run and no more
  than 60 bases after the read's first aligned base. The anchor itself may lie up to 201 bases
  before the read's first aligned base;
- the rule then moves the indel right through its repeat as far as it goes inside the run, by up
  to 100 bases, and calls the first reference base after the moved indel the *pivot*: the read's
  bases from the pivot on stay where the aligner put them, and those before it are laid anew. A
  pivot before the read's first aligned base is not tried, nor one at that base when the read has
  no leading clip.

At both ends:

- a mismatch or a differing clip must lie beyond the indel (after it at the right end, before the
  pivot at the left), or the indel explains nothing and is skipped;
- **a deletion that reaches outside the stretch the pileup walk is covering is skipped**
  (`walk_within`, `:389–398`; §3.9).

### 3.4 When an end fits an indel

Lay the read's bases beyond the indel as the indel would place them, the soft clip included. The
end *fits* the indel when **every one of those bases is the reference's base there, or a
substitution the sample carries** (§3.5) (`fits_from`, `:717–725`). A substitution is accepted
only at a position whose depth the rule knows, which is up to 20 bases beyond the read's aligned
end as the aligner wrote it.

Until 2026-12-23 the test asked for the reference's base alone. A read end that carries an indel
and, beyond it, a substitution on the same chromosome copy then did not fit its own indel and was
free to fit another: the three ends of §1.

The cases, by kind of indel:

- **Deletion, right end:** the read's bases after the anchor are laid from the first base after
  the deleted ones.
- **Deletion, left end:** the read's bases before the pivot are laid to end at the base before the
  deleted ones. The read must have at least one base at or before the anchor as other reads write
  it; a read with none reads as the reference from its first base on and does not show the
  deletion.
- **Insertion, the read goes on past the inserted bases:** the read's bases next to the anchor
  must equal the inserted bases, and the rest must fit as above.
- **Insertion, the read stops inside the inserted bases:** the read's bases must equal the part of
  the insertion they would cover. Such an end fits, and is marked as stopping *inside* the
  insertion; it is never rewritten, only clipped (§3.6). An end already soft-clipped exactly where
  the insertion is written is skipped: the pileup walk already takes it as a read that saw part of
  the insertion.
- **Insertion, left end, the read begins inside the inserted bases as other reads write them:**
  the read has no base at the written anchor. It can still carry the insertion after its own
  first base, which is the same haplotype written further along the repeat, but only when the read
  has at least two insertion lengths of bases before the pivot; then the record the pileup walk
  opens for the read's placement lies inside the record of the written placement, and both are one
  allele of one locus. With fewer bases the end is marked as stopping inside the insertion
  (`:1116–1138`). Before 2026-12-22 every such read was rewritten with the insertion after its own
  first base; in a tandem duplication the same insertion then stood at one position per read
  start, and at HG06807 chr3:69,128,075 a SNP 41 bases on was lost inside the locus they chained
  into.

### 3.5 "The sample carries it"

One test is used throughout, for substitutions and for indels: the look-ahead's one-position
genotyper, `column_calls_variant(shown, depth)` (`src/read/misplacement.rs:1144–1154`). It compares
three genotypes at one position, given `shown` reads with the variant among `depth` reads:
homozygous reference, heterozygous and homozygous variant, with prior probabilities 1 − 1.5θ, θ
and θ/2, where θ = 1 in 1,000 is the expected heterozygosity (`COLUMN_HETEROZYGOSITY`), and a wrong
read at 1 in 1,000 (`PLACED_ERROR`) spread over the three other bases. The sample *carries* the
variant when the heterozygote or the homozygous variant is more probable than the reference.

**No count is fitted to a depth.** The number of reads the test asks for follows from the depth:

| depth at the position | reads that must show the variant |
|---:|---:|
| 1 | 1 |
| 2 to 13 | 2 |
| 14 to 24 | 3 |
| 25 to 36 | 4 |
| 60 | 7 |
| 100 | 10 |
| 300 | 27 |
| 1,000 | 88 |

(Computed from the formula for this document; the first four rows agree with the module's
documentation and with `day_2026-12-23_readend4.md` §3, the rows for 60, 100 and 300 with the
review.)

**For a substitution** (`substitution_is_carried`, `:658–674`; `shifted_base_is_carried`,
`:690–705`):

- `shown` is the number of reads that show it at an interior position, at base quality 20 or
  more, the read being judged left out. A read that shows a substitution within 20 bases of its
  own end may itself be an end cut short past an indel, so it is no witness that the substitution
  exists apart from the indel.
- `depth` is the depth at the position less the reads that show the substitution within 20 bases
  of their end. Those reads are taken out of both counts.

**For an indel** (`indel_is_carried`, `:758–765`):

- `shown` is its writers;
- `depth` is the depth at its anchor, or at the judged read's nearest aligned base when the
  anchor lies outside the read. That depth counts every read there, also those that end too close
  to the indel to write it with a gap, so the test asks more of an indel than of a substitution.
  It is used only to tell an indel that one or two reads write in a deep column from one the
  sample shows throughout.

**The 20-base margin holds only for indels shorter than 20 bases.** bwa-mem writes a gap of *L*
bases when the read goes on for more than about *L* bases past it. Past a 24-base insertion a read
that ends 22 bases on is still laid without the gap and shows the inserted bases as mismatches 20
bases from its end: it looks like a witness of substitutions and is an end cut short. So where an
end fits an indel of 20 bases or more, the witnesses are not trusted to say the sample carries the
substitutions apart from the indel (`witnesses_are_no_cut_ends_of`, `:1379–1381`; used in §3.6).
Measured before this limit was added, on five chromosomes at 30 reads a position: a 22-base
insertion (HG002 chr20:62,605,022), a 24-base insertion (HG06807 chr16:86,383,743) and a 32-base
deletion (HG06807 chr21:44,373,539) were lost, each read as substitutions
(`day_2026-12-23_readend4.md` §5).

### 3.6 The readings, and how they are weighed

For an end that fits at least one indel, the rule collects (`judge_right`, `:862–972`;
`judge_left`, `:1055–1220`):

- **the fits**: how many indels the end fits, how many of those the sample carries, and the
  length of the longest;
- **the end as aligned**: its mismatches beyond the indel nearest the middle of the read (the
  leftmost fit at a right end, the fit with the rightmost pivot at a left end), each asked whether
  the sample carries it; and its soft clip, laid straight on. A clip *reads as carried
  substitutions* when it is 20 bases or shorter, every base of it is the reference's or a
  substitution the sample carries, and at least one is a substitution
  (`clip_shows_carried_substitutions`, `:808–830`). Every base, not any: the aligner did not
  choose this reading, so it has to hold for the whole clip. A clip longer than 20 bases is not
  asked, because past a read's last base the depth is known for 20 bases only.

From these, two statements about the end as aligned:

- *something the sample carries speaks for it*: at least one of its mismatches is a carried
  substitution, or its clip reads as carried substitutions;
- *the sample's substitutions explain all of it*: the first statement holds, every mismatch is a
  carried substitution, and the clip, if there is one, reads as carried substitutions.

The decision, in the order the code takes it:

| # | condition | what is done |
|---|---|---|
| 1 | the sample's substitutions explain all of the end as aligned, **and** the sample carries none of the indels it fits, **and** every indel it fits is shorter than 20 bases | **left as the aligner wrote it** |
| 2 | it fits exactly one indel; nothing the sample carries speaks for the end as aligned; the read does not stop inside the inserted bases | **rewritten** to that indel |
| 3 | it fits several indels; the sample carries exactly one of them; nothing the sample carries speaks for the end as aligned; the read does not stop inside the inserted bases | **rewritten** to the one the sample carries |
| 4 | anything else | **soft-clipped** at the indel |

Row 4 covers: the read stops inside the inserted bases; the end fits several indels and the
sample carries none of them or more than one; something the sample carries speaks for the end as
aligned and the sample carries an indel too, or an indel it fits is 20 bases or longer, or the
substitutions explain only part of the end.

What each row is for:

- **Row 1** keeps a read of the sample's SNP from being taken away because one other read is
  aligned with a gap nearby. At HG06807 chr6:41,643,532 (`G>A` on both copies inside a repeat of
  `GGAA` and `GGAG` units) seven reads show the `A` at interior positions and no read shows `G`;
  one read is aligned with an 8-base insertion nine bases before, in a column of 18. Four reads
  that end within 20 bases past the SNP fit that insertion. Before row 1 existed they were
  clipped, the `A` fell from 13 reads to 9 and `1/1` became `0/1`
  (`day_2026-12-23_readend4.md` §1).
- **Row 2** is the plain case: one indel explains the end and nothing else does. One read
  writing the indel is enough here.
- **Row 3** is the three ends of §1: of the two deletions they fit, the sample carries the 3-base
  one (29 writers of 40 reads) and not the 4-base one (1 of 39).
- **Row 4**: a clipped end crosses neither allele's locus and counts for neither.

Where the clip is put (row 4):

- **right end:** after the anchor of the leftmost indel the end fits, so the read keeps its bases
  through that anchor. An end that already stops there is left unchanged.
- **left end:** at the rightmost pivot of the indels it fits when none was chosen; at the chosen
  indel's pivot when a carried substitution or a clip that reads as carried substitutions lies
  before it; at the base after the written anchor when the read stops inside the inserted bases.
  An end that already starts there is left unchanged.

### 3.7 What is changed in the read

**A rewritten right end** (`apply_right`, `:976–1026`). The last aligned run and the clip after
it are replaced by: the run up to the anchor, the deletion or insertion, and one run of aligned
bases holding everything after it, the former soft clip included. The read's last aligned
position moves on by the deletion's length and the former clip's, or back by the insertion's
length less the former clip's.

**A rewritten left end** (`apply_left`, `:1224–1329`). The clip before the first run and the run
are replaced by: aligned bases up to the anchor, the indel written where other reads write it (or
after the read's first base, in the last case of §3.4), and the rest of the run. The read's start
moves left by the deletion's length and the former leading clip's, or right by the insertion's
length less the clip's. A rewrite that would start before the contig's first base is not made.

**A clipped end.** The bases beyond the clip point become a soft clip; the read's start or end
moves to the clip point.

**In all three**, the read's bases and base qualities stay as they were, and the new alignment
uses the same number of read bases as the old one. The read's list of substitutions, which the
pileup walk uses later, is cut at the indel and filled again for the bases laid anew: a rewritten
end keeps, as a mismatch, any substitution the sample carries beyond the indel (at base quality
20 or more).

**The read's weight is computed after the change, from the part of the read the rule left as the
aligner wrote it** (`release_to_read_ends`, `src/read/misplacement.rs:522–543`; `weigh`,
`misplacement.rs:899–971`). The look-ahead gives each read a chance of having come from another
copy of its sequence, from the read's substitutions that no variant of the sample explains, and floors the
read's error by it. A read moved to a deletion no longer has the mismatches the deletion
explains, and the bases of an end the rule clipped are not counted, as those of a clip the
aligner made are not. Before 2026-12-23 the read was weighed first: in the review's test a read
with six such mismatches kept an error floor of 1 in 1,000, where the same molecule aligned with
the gap by the aligner gets 1 in 28,000.

### 3.8 The order reads are handed on in

The pileup walk needs reads in the order of their starts. A rewritten or clipped left end moves
the read's start: left by up to 400 bases (a deletion of 100 and a leading clip of 300,
`MAX_START_SHIFT`), or right.

So judged reads wait in a queue kept in start order (`queue`, `:537–564`; `pop`, `:569–580`). The
read at the front is handed to the pileup walk when one of these holds:

- the last read judged started, as the aligner wrote it, 400 bases or more after the front read's
  start: no read still to come can be given an earlier start;
- the stream of the stretch has ended;
- **more than 20,000 judged reads are waiting** (`MAX_WAITING_READS`): the oldest is handed on
  whatever may still come.

After the third case a read judged later could be given a start before a read already handed on.
It is not: **its left end stays as the aligner wrote it** (`:1290–1294`). Its right end is judged
as usual.

The queue holds about 400 × depth / read length reads: 80 at 30 reads a position and 150-base
reads. The cap is reached only above about 7,500 reads a position with 150-base reads
(20,000 × 150 / 400).

Reads that start at one position keep the order they arrived in. The decision for a read depends
on the reads overlapping it and on nothing else, so it does not depend on the number of threads
nor on the order in which reads with one start arrive (tested: the review fed nine reads in both
orders and compared every field).

### 3.9 Limits

**A deletion that reaches outside the stretch being walked is not tried.** Both ends ask this
of the deletion as the rewrite writes it, after the base other reads write it after, and not of
any other place the deletion could take inside a repeat (the left end asked it of the deletion
slid to the far end of its repeat until 2026-12-25;
`doc/devel/reports/left_end_rewrites_2026-12-25.md`). The pileup walk covers
the genome one stretch at a time (the generator's code calls each a *segment*); the stretches are
fixed by the repeat catalog and, in a `--regions` run, by the regions asked for, and a generic
stretch ends where an STR segment's ground begins. The pileup walk stops a deletion at the last
base of its own stretch and leaves the rest to the STR path, which fetches its own reads and reads
them as the aligner wrote them. A read the rule rewrote carries the deletion only on the generic
path, so the STR path would not see it and the generic path's piece would be written alone: at
HG002 chr19:49,469,604 the last 9 bases of a 19-base deletion, with 16 reads
(`day_2026-12-21_delrepeat.md` §3). Until the STR path is given the rewritten reads, such an end
is left as the aligner wrote it. Insertions are not bounded: an insertion lies between two bases
and the pileup walk does not cut it.

**Everything is forgotten at the start of each stretch** (`reset`, `:361–372`; called from
`src/locus_generation/pileup/generator.rs:1086–1090`): the indels, the substitutions, the depths
and the queue. A read that crosses the boundary between two stretches is judged once in each,
from its alignment as the aligner wrote it. Two consequences, neither reproduced as a wrong call:

- reads that end before the first read reaching into the stretch are not recorded, so an indel
  only they write is not proposed;
- reads that end just before the stretch are recorded and never judged in it.

**Contig ends.** A rewrite that would start before base 1 is not made. The reference copied for a
read stops at the contig's last base; a position outside it equals no base, so no fit reaches
past either end. (Before 2026-12-23 a right end within 602 bases of a contig's end was compared
against at most 16 bases of reference past the read, and on a contig shorter than about 1,200
bases right ends were hardly ever re-read.)

**The look-ahead's own cap.** The look-ahead releases its oldest read early once it holds more
than 20,000 (`MAX_HELD_READS`, `src/read/misplacement.rs:139`). Such a read is judged before every
read overlapping it has been recorded.

**An indel shown only by soft clips is not proposed.** At least one read must write it with a
gap.

**If the reference cannot be read** for another reason than the contig's end, the read is left
unjudged and nothing is reported.

### 3.10 Constants

| name | value | what it is | where the value comes from |
|---|---:|---|---|
| `END_REACH` | 60 bases | how far from a read's aligned end an indel is looked for | the reach of the experiment the rule was first measured against; longer than the stretch bwa-mem leaves without a gap, or clips, past a 50-base deletion. Not fitted |
| `MAX_EVENT_LEN` | 100 bases | the longest indel recorded and tried | the widest locus the generic path builds (`--max-locus-span`'s default) |
| `MAX_SLIDE` | 100 bases | how far an indel is moved right through a repeat to meet a read's end | not stated in the code |
| `INTERIOR_MARGIN` | 20 bases | how far from both its ends a read must show a substitution to be a witness of it; the longest clip read as substitutions; how far past a read's ends depths are kept | at that distance bwa-mem's scores open the gap of a short indel. Argued from bwa-mem's scoring, not fitted |
| `MAX_LEAD_CLIP` | 300 bases | a left end with a longer leading clip is left alone | bounds `MAX_START_SHIFT` |
| `MAX_START_SHIFT` | 400 bases | the furthest left of its start a rewritten read can start | `MAX_EVENT_LEN` + `MAX_LEAD_CLIP` |
| `MAX_WAITING_READS` | 20,000 reads | the cap on the queue of judged reads | the look-ahead's own cap, `MAX_HELD_READS`, sized by memory |
| `JUDGED_KEPT` | 256 reads | the queue's capacity kept across stretches; above it the memory is given back | ordinary depth without a new allocation |
| `MIN_COUNTED_QUALITY` | 20 | the base quality from which a substitution and a covering base are counted | the look-ahead's (`misplacement.rs:109`). It is compared with the quality after base-quality recalibration (owner, 2026-12-21) |
| `COLUMN_HETEROZYGOSITY`, `PLACED_ERROR` | 1 in 1,000 each | the prior and the read error of the test of §3.5 | the look-ahead's (`misplacement.rs:115`, `:120`): diploid, whatever ploidy and diversity the run declares |

All in `src/read/indel_read_end.rs:100–136` unless a file is named. None is a command-line
option, and none was fitted to a truth set.

## 4. What the rule does not decide

- **Whether the indel is real.** One read writing an indel proposes it. A read end that fits one
  indel and has a mismatch nothing else explains is moved to it (§3.6, row 2), also when that
  indel is one read's sequencing or alignment error. The read then counts for a false allele.
  Three of 20 newly false indel records read at 30 reads a position were of this kind (§9.2).
- **Which haplotype a read belongs to.** The readings are weighed variant by variant. Where the
  sample carries an indel and a substitution that explain the same end, the end is clipped (§10).

## 5. The re-read at calling, which shares the switch

A second, older rule acts at calling, on one locus at a time, and treats the same reads from the
other side: [`read_likelihoods.md`](read_likelihoods.md) §5.3, `reread_spellings_cut_short`
(`src/run/records.rs:253–269`). It looks at an alternative allele whose bases are exactly the
start, or the end, of a longer allele laid over the reference (a *spelling* of that allele cut
short), and turns the reads counted for it into reads that saw only part of the locus. It works on
the read counts the psp holds, for the whole cohort, and so reaches the reads the read-level rule
could not: those of a sample in which no read writes the indel with a gap.

The switch sets two of its behaviours (the table of §2):

- **A spelling one base apart in length from the longer allele** is re-read, sample by sample,
  where at least three in four of the sample's reads of the spelling lie on the side a read cut
  short lies on, and only when the spelling has fewer than half the longer allele's reads across
  the cohort (`OneBaseReread`, `records.rs:347–355`). This is the *one-base re-read*, the
  default since 2026-12-20 and still on under the default setting.
- **A spelling two bases or more apart** is re-read in every sample when the read-level rule is
  off, and sample by sample by the same three-in-four test when it is on (`LongerReread`,
  `records.rs:290–299`). The reason for the change: the every-sample re-read is held back by a
  count (the longer allele needs at least as many reads across the cohort as the spelling), and
  that count leans on the cut-short reads themselves, which are counted for the spelling. With the
  read-level rule on they have been moved to the indel or clipped, the counts shift, and what is
  left of the spelling, which can be a real haplotype, is re-read whole. At HG06807
  chr14:73,937,068 (a `CA` deletion on one copy and a SNP on the other, 16 and 20 reads) four of
  the SNP's reads were clipped as ambiguous, the counts tied at 16, the SNP's 16 remaining reads
  were re-read as the deletion cut short, and `1|2` became `1/1`.

**No read end is handled twice.** An end the read-level rule rewrote or clipped does not reach
calling as a whole read of the spelling. The rows the calling re-read meets hold only the reads
the read-level rule left alone.

## 6. The psp file

A psp holds, for one sample, what the pileup walk recorded: per position, the alleles seen and the
reads counted for each. It holds no reads. The rule acts before the pileup walk, so what a psp
holds depends on whether the rule ran when it was written.

**The psp records the rule it was written under** (since 2026-12-24): `generate-psps` writes the
value of the switch in force, by name (`reads`, `reads-only`, `one-base` or `off`), as
`read-preparation-indel-read-end` in the header's `[writer.parameters]`, among the settings its
reads were prepared with ([`run_streaming.md`](run_streaming.md) §6.1;
`src/run/read_preparation_provenance.rs`). The psp format version did not change.

**Calling takes the rule from the files, not from its own environment.** `call-from-psps` reads
the key from every file and hands the value to the re-read at calling
(`CallingSettings::read_end_rule`, `src/run/callers.rs`; `reread_spellings_cut_short`,
`src/run/records.rs`). `PVC_INDEL_READ_END` set for a `call-from-psps` run changes nothing. So
the two halves of the table of §2 cannot disagree for a file that records the rule:

| the psp was written | it is called |
|---|---|
| with `reads` (the default) or `reads-only` | with a spelling two bases or more apart re-read sample by sample |
| with `one-base` or `off` | with that spelling re-read in every sample, as when it was written |

**A psp with no record is taken as written under `one-base`**, the default from 2026-12-20 to
2026-12-22: the read-level rule off, the one-base re-read on, the longer re-read in every sample.
Such a file was written before 2026-12-24. The format this pvc reads dates from 2026-12-20, so
the file is from one of those four days, written under `one-base` or, from the 22nd, under
`reads`; it cannot say which. `one-base` reads it as written before the rule, and for a file of
the 22nd to the 24th that is wrong: the every-sample re-read then runs on reads the rule already
moved, the combination that made the wrong call at HG06807 chr14:73,937,068 (§5). The run warns,
naming the files, and says to write them again.

**One rule for a cohort.** Calling re-reads a locus for all samples at once, so the files of one
run must share the rule. Refused before anything is called, with the files named
([`run_streaming.md`](run_streaming.md) §6.2):

- files that record different rules;
- files with no record beside files that record anything but `one-base`.

Files with no record and files that record `one-base` are called together.

**To get the rule's effect on a sample, its psp has to be written again from the alignments.**
`call-from-alignments` collects and calls in one process, reads the switch once, and behaves as
before this change.

Shown by tests, not by a measurement on real data: the binary writes the psp of a sample with a
deletion on one chromosome copy and, on the other, the substitution that spells the deletion cut
short (16 reads each). Written under the default it is called with both alleles, also when the
calling run is told `one-base`; written under `one-base`, or with its record taken away, the
substitution is re-read and not called (`tests/call_from_psps_recorded_settings.rs`).

## 7. The shift check

The shift check (`src/read/shift_check.rs`; it has no specification file of its own) answers a
neighbouring question about the same aligner behaviour. For one read with a mismatch, alone, it
asks whether part of the read matches the reference better when moved along it by 1 to 500 bases,
which is what a missing or extra repeat unit looks like. If so it lowers the base quality of
every base that the move turns from a mismatch into a match. It changes no alignment and consults
no other read.

How the two meet, in the code at e416ac89:

- **Order.** The shift check runs first, in read preparation
  (`src/read/left_align.rs`, `check_shift`). The rule sees the read with the qualities the shift
  check left.
- **The rule's tests of bases ignore quality.** Whether an end is examined (§3.2) and whether it
  fits (§3.4) compare bases at any quality, so an end whose mismatches the shift check has already
  marked down is still examined and can still be rewritten or clipped.
- **The rule's counts use quality 20 or more.** A mismatch the shift check lowered below 20 is
  not counted among the reads that show a substitution, nor in the depth. So a read end the shift
  check recognised is no witness that the sample carries the substitution it shows.
- **The rule gives back a quality the shift check lowered, on the bases it lays anew** (the
  default since 2026-12-24, owner). The lowered quality is the shift check's doubt about a
  placement the read no longer has once the rule moves it. Without this, a read rewritten to the
  indel kept, on the bases that now match, the lowered qualities: about one rewritten end in
  five holds such a base (chromosome 21, HG002 and HG06807, 30 reads a position), and a read
  whose anchor base was at quality 0 said nothing about the indel it shows. A clipped end is
  given nothing back. `PVC_SHIFT_RESTORE=off` leaves the qualities lowered; a psp records which
  (`read-preparation-rewritten-ends-regain-quality`). Counts, the reasoning and the measured
  effect on calls:
  `doc/devel/reports/reviews/shift_check_qualities_on_rewritten_ends_2026-12-24.md`.
- **Reach.** The shift check reaches 500 bases and any gap length, in repeats, with no need for
  another read. The rule reaches indels of 100 bases or fewer within 60 bases of a read's end,
  anywhere, and needs one read that writes the gap.

Measured together: the review's runs on five chromosomes (§9.4) had both at their defaults. Over
the whole genome the rule with the weighing of §3.6 and the shift check at 500 bases were each
measured against the same baseline and not together (`deepvariant_gap_overview.md` §5).

## 8. The range: one sample to thousands, 3 reads a position to hundreds

Everything measured is in §9: two human samples, one at a time, one aligner, at 30, 10 and 3
reads a position. The rest of this section is read from the code unless it says "measured".

### 8.1 Depth

**About one read a position.** The rule needs two reads over one indel: one that writes it with a
gap and one that ends just past it. Where that happens the end is rewritten if it fits one indel
and clipped if it fits two. Elsewhere the rule does nothing and the reads are as the aligner wrote
them. Not measured.

**3 reads a position (measured, §9.1 and §9.3).** Hardly any variant is carried by the test of
§3.5: an indel written by one read of three is not, and a substitution usually needs two reads
that show it away from their ends. So the weighing has little to act on: the rule rewrites an end
that fits one indel and clips one that fits two. On five chromosomes it finds about 500 and 600 missed indels
in the two samples and adds 87 and 136 false indel records; counted by allele only, the false
records added are 7 and 13, so nearly all of them are true indels written with a wrong genotype
(inferred from the two ways of scoring; no site at this depth was read).

**10 reads a position (measured).** Two reads carry a variant, and every row of §3.6 applies.

**30 reads a position (measured).** Four reads are needed, and an indel that one or two reads
write is told from one the sample shows throughout.

**300 reads a position (not measured).** The test asks for 27 reads of 300, about one read in
eleven, so a heterozygous variant is carried and a variant a few reads show is not. Two things
grow with depth and have not been measured there:

- the number of indels proposed. One read writing an indel proposes it, and at 300 reads a
  position more positions have one read with a sequencing-error indel. An end that fits exactly
  one such indel, with a mismatch nothing else explains, is moved to it (§4);
- for a long indel, the share of reads able to write it with a gap falls, while the depth at its
  anchor counts every read. The test is then harder to pass. It decides only among several fits
  (row 3) and whether an end is left as aligned (row 1, indels shorter than 20 bases only), so a
  long indel that is not "carried" is still proposed and still rewritten to under row 2.

**Thousands of reads a position** (organelle genomes, collapsed satellites, amplicons; not
measured).

- *Memory.* At most 20,000 judged reads wait in the queue, beside the 20,000 the look-ahead may
  hold. At about 1 KB a read that is about 20 MB a sample beside the look-ahead's 22 MB (the 1 KB
  is the review's estimate, not a measurement).
- *What is given up.* Above about 7,500 reads a position with 150-base reads the queue's cap
  binds: a left end that would move a read before one already handed on is left as the aligner
  wrote it (§3.8). Above about 20,000 the look-ahead's cap binds too, and a read is judged before
  all the reads overlapping it are recorded (§3.9). Right ends are judged as at any depth.
- *Time.* Nothing is quadratic in depth: for each read the rule visits the indels written within
  160 bases before its right end and from 201 bases before to 60 after its left end, and the
  number of distinct indels there is bounded by the positions.

**Run time at ordinary depth.** For nearly every read with an indel recorded nearby, about 1,350
bases of reference are copied before the rule knows whether either end has anything to explain
(§10). The genome runs at 30 reads a position took 8 h 31 min with the rule against 7 h 54 min
without, 8% more, for two samples side by side on a machine also running other jobs
(`day_2026-12-22_readend_merged.md` §1).

### 8.2 Cohort size

**The rule's state belongs to one sample's reads on one chromosome.** A sample sequenced in
several files is merged into one stream first (`src/read/input/sample_cursor.rs`), so "the sample"
is the sample: never the cohort, never one file of a sample.

**One sample.** The rule needs nothing from a cohort and works in full.

**Thousands of samples (not measured on any cohort).**

- *Memory.* The cost is per sample. In `call-from-alignments` every sample's stream is open at
  once: at 30 reads a position about 80 reads wait in each queue, about
  80 KB a sample, so about 80 MB at 1,000 samples (reasoned by the review, not measured).
- *Each sample is judged alone.* The same molecule is moved to the indel in a sample where another
  read writes the gap, and left as the aligner wrote it in a shallow sample where none does, even
  when the rest of the cohort shows the indel. That sample's cut-short reads reach calling as a
  spelling of their own, and the re-read at calling (§5), which does count across the cohort, is
  what is meant to catch them. How often it does in a cohort of shallow samples has not been
  measured.
- *A cohort can mix psps written with and without the rule* (§6).

### 8.3 Other inputs

- **Aligner.** Every measurement used bwa-mem2. The 20-base margin and the 60-base reach are
  argued from bwa-mem's scoring (gap 6 + 1 a base, match 1, clipping 5). An aligner that clips or
  opens gaps differently moves both, and none was measured. Two shapes bwa-mem does not write are
  handled and tested: a read whose clip matches the reference (tools that clip by position, such
  as primer trimming, write these) and an alignment that ends in an insertion.
- **Read length.** Measured with reads of about 150 bases. Every constant is a number of bases
  and none is a share of the read, so the 60-base reach and the 300-base limit on a leading clip
  mean something else for reads of thousands of bases. Not measured.
- **Ploidy and diversity.** The test of §3.5 is diploid with a heterozygosity of 1 in 1,000,
  whatever the run declares. In a tetraploid a variant on one of four copies shows in fewer reads
  than a diploid heterozygote, and is "carried" less often than it should be. Not measured.
- **Species.** Human only.

## 9. The measured effect

All of it: **HG002 and HG06807, each called alone**; Illumina reads aligned with bwa-mem2; scored
with RTG vcfeval against each sample's dipcall truth made from its assembly, inside dipcall's
confident region within GIAB v4.2.1's HG002 region; run on the machine `rick`. Counts are VCF
records. Unless said, *genotype mode*: a right allele with a wrong genotype counts as one false
and one missed record. *Allele mode* counts only whether the allele is present. "Five chromosomes"
is chr16 and chr19 to chr22, about a tenth of the genome; 10 and 3 reads a position are the 30×
reads thinned. Two figures joined by "and" are HG002 and then HG06807; two joined by "/" are
false / missed.

**No cohort was run with the rule, no other species, no other aligner, and no depth above 30
reads a position.**

### 9.1 The rule as first merged, against the rule off

pvc at 77d516b1, `PVC_INDEL_READ_END=reads` against the switch unset (the rule was then off by
default). Measured on 2026-12-22 by the session working on the gap to DeepVariant
(`day_2026-12-22_readend_merged.md`).

Whole genome, 30 reads a position, change in records:

| | false SNP | missed SNP | false indel | missed indel |
|---|---:|---:|---:|---:|
| HG002 | −116 | −28 | −114 | −610 |
| HG06807 | −179 | −60 | −196 | −1,197 |

For scale, indel errors (false + missed) went from 12,523 to 11,799 in HG002 and from 34,483 to
33,090 in HG06807; DeepVariant 1.10.0 on the same reads makes 8,606 and 29,639.

Those are nets. Site by site, the rule removed 226 and 499 false indel records and made 112 and
303 new ones; it removed 52 and 131 missed SNPs and made 24 and 71 new ones. Of HG06807's 303 new
false indels, 229 are in tandem repeats or homopolymers.

Five chromosomes, lower depth, change in false / missed records:

| | 10 reads, HG002 | 10 reads, HG06807 | 3 reads, HG002 | 3 reads, HG06807 |
|---|---:|---:|---:|---:|
| indel | 0 / −323 | +11 / −451 | +87 / −491 | +136 / −608 |
| SNP | −17 / −2 | −32 / −22 | −7 / −3 | −20 / −8 |

At 3 reads a position in allele mode the false indels rise by 7 and 13, not 87 and 136.

### 9.2 What the new errors were

Same runs, whole genome at 30 reads a position: 20 of the newly false indel records and 20 of the
newly missed SNPs, drawn at random, each called again on 1,000 bases and read by one reader
(`day_2026-12-22_readend_merged.md` §5).

- **Newly false indels (20):** 6 are a false allele or a wrong genotype the rule made where the
  call was right or absent. At three of the six one rewritten read end went to an indel the truth
  does not have: at HG002 chr3:25,861,244 a 2-base deletion in `TA` repeats, beside 34 reference
  reads, went from 7 reads to 8 and was written. Of the other 14, 10 are records the rule did not
  change or that were wrong already, 2 are a true allele newly called with a genotype scored as
  wrong, and 2 are other effects.
- **Newly missed SNPs (20):** 8 lost reads to ends clipped as fitting two readings; 3 had a
  rewritten end that put a reference base on the SNP; 2 had reads added to an allele that is not
  the sample's; 3 have an unchanged record beside an indel record that changed; 4 have no changed
  read within 160 bases.

### 9.3 The weighing of readings, against the rule as first merged

pvc at 240d60b8 (the rule of §3.5 and §3.6) against c4cf81f0. Measured on 2026-12-23 by the same
session, one parameters file for all runs of a depth (`day_2026-12-23_readend4.md` §4). Five
chromosomes, change in false / missed records:

| depth | sample | SNP | indel |
|---|---|---:|---:|
| 30 | HG002 | −2 / −5 | −4 / −7 |
| 30 | HG06807 | −3 / −5 | +4 / −5 |
| 10 | HG002 | −4 / −3 | −1 / −5 |
| 10 | HG06807 | −7 / −15 | 0 / −10 |
| 3 | HG002 | +1 / −7 | +2 / −7 |
| 3 | HG06807 | +8 / −19 | +9 / −12 |

At 30 reads a position that is 24 of 6,189 error records removed and 6 new in HG002, and 34 of
15,284 removed and 25 new in HG06807.

At the 20 newly missed SNPs of §9.2, called again: of the 3 with a reference base put on the SNP,
2 are right again and the third was not the rule's mistake; of the 8 with clipped ends, 1 is right
again, 2 (one locus) get 4 of their 6 lost reads back, and 5 are unchanged (§10). The 6 false
indels of the rule's own making are not reached: five are unchanged and one is worse (HG002
chr4:52,034,238, in a pile of poorly mapped reads).

**Whole genome.** `deepvariant_gap_overview.md` §5 and `doc/devel/todo.md` give, at 30 reads a
position against the rule as first merged: SNP false / missed −28 / −78 and −46 / −97; indel
−18 / −48 and −15 / −125. With it DeepVariant stays ahead by 9,168 and 14,070 SNP records and
3,127 and 3,311 indel records. The run behind them was made after `day_2026-12-23_readend4.md`
was written, which is why that report says no genome run was made: it is `r4-c-genome` in the
harness on `rick` (`~/dv-gap-day/harness/runs/`), read on 2026-12-23 by the session that
coordinated the work. The two documents above are its only record.

### 9.4 The corrections of the review

Measured on 2026-12-23 by the review, on five chromosomes at 30, 10 and 3 reads a position, one
parameters file per sample and depth (review, "Measurements of the three fixes that change
calls").

- **Six corrections were expected to change no call, and change none** (the queue's cap,
  zero-length indels, an insertion a read ends in, the contig's end, tests, comments): the VCF
  records are identical at 30 reads a position (475,502 and 583,193 records) and at 3 (244,861 and
  306,154). Not run at 10.
- **Right ends** (a clip that matches the reference is left alone; a right end reaches an indel
  written at the start of a repeat), the two together: over both samples, at 30 reads a position
  7 errors gone and 9 new, of about 21,000; at 10, 6 gone and 4 new; at 3, 1 gone and none new.
- **The weight of a changed read:** at 30 reads a position 2 errors gone and none new; at 10, 4
  gone and 1 new; at 3, none either way. QUAL moves by 1 or more at 1,001 of 475,511 records in
  HG002 at 30 reads a position.

None of the three is a gain or a loss these runs can see. They make the two ends of a read follow
one rule and weigh a read for what it shows after the change.

## 10. Open

**A psp written between 2026-12-22 and 2026-12-24 does not say the rule ran** (§6), and is
called as written before it. Nothing in such a file can settle it; it has to be written again.
(The record itself, and calling by it, are built: §6; owner, 2026-12-24.)

**The rule is the default "at least temporarily"** (owner, 2026-12-22), on the 30× genome
measurement of two human samples. It has not been measured on a cohort (§8.2).

**Ends where the sample carries both an indel and a substitution that explain them are clipped**,
and the allele they belong to loses those reads. At HG002 chr19:35,981,304 one chromosome copy
has `T>C` at both ends of a run of `TCTTC` units and the other has one more unit; ten read ends
that begin inside the run fit both, are clipped, and the SNP's allele goes from 6 reads to 2.
Each variant alone is the sample's, so the rule cannot rank the readings. Reads do show the two
SNPs together and none shows the insertion with the second SNP: weighing readings as whole
haplotypes (which variants are seen together on one read) is the proposed next step and is not
built. Five of the 20 missed SNPs of §9.2 are of this kind.

**One read end added to a false indel** (§4): not addressed by anything built.

**An end rewritten to an indel that several reads write and the sample does not carry.** At
HG06807 chr13:49,547,259 six reads are aligned with an 11-base deletion the sample does not have;
by any count of reads it is "carried", and a seventh read is moved to it.

**Rewritten reads do not reach the STR path**, so a deletion that leaves the walked stretch is not
tried (§3.9).

**A rewrite can depend on where a stretch boundary falls** (§3.9). Reasoned by the review of
2026-12-20; not reproduced as a wrong call.

**The reference copied for nearly every read** (review finding 9). A change that keeps the output:
the look-ahead already knows whether a read has any mismatch or clip, and a read with neither
needs no reference. Worth doing only with a timing before and after. The only timings are the 8%
of §8.1 and, for the first version of the rule, 2,701 s against 2,359 s to read the alignments of
five HG002 chromosomes.

**No test at the level of the pileup.** The module has 31 tests; each feeds reads to the rule or
to the look-ahead. None runs a whole locus through the pileup walk with reads the rule changes.

**Small inconsistencies the review left** (its "Nits"):

- the left end's "is this position interior" uses the right end as already rewritten, so for a
  short read a count of witnesses can be off by one;
- a mismatch at any base quality opens the test of §3.2, while every count uses quality 20 or
  more;
- a reference that cannot be read leaves the read unjudged without a word.

**Qualities lowered by the shift check are given back on a rewritten end** (§7), the default
since 2026-12-24
(`doc/devel/reports/reviews/shift_check_qualities_on_rewritten_ends_2026-12-24.md`). Measured on
five chromosomes of two samples at 30 and 3 reads a position; not on the genome or a cohort.

**`MAX_SLIDE`** (100 bases) has no stated reason in the code.

## 11. Where the sources disagree

The code at e416ac89 is what this document describes. Differences found while checking it:

- **The review's line numbers and commit names.** The review cites lines at 9b47eaa5, before its
  own corrections; the lines in this document are at e416ac89. Its commits (7e28d167, a549070e,
  97f0f436, 290a939d, c96bd514, 3d0c88a4, fe17fbd9, 897bd2c3, e9821333, 925ded2b) are those of
  the branch `review-readend`; on `principled` the same changes are e8875904, 7efa0b75, 5bca1d65,
  6d3333cd, f85e0665, ce598d5e, 32820a61, 9ab0871a, d77f5dd4 and a2ce845d.
- **The review's section on the range** says a right end visits the indels written within 60
  bases of it. That was true at 9b47eaa5; since the review's own correction a right end also
  visits those up to 100 bases further back that reach it through a repeat (§3.3).
- **The module's documentation and day reports that are not on `principled`.** The comments in
  `indel_read_end.rs` and `records.rs` cite `doc/devel/reports/day_2026-12-19_indels.md`,
  `day_2026-12-21_delrepeat.md`, `day_2026-12-21_readend2.md`, `day_2026-12-22_readend2_genome.md`,
  `day_2026-12-22_readend3.md` and `day_2026-12-23_readend4.md`. None of these files exists on
  `principled`; they are on the branch `dv-gap`.
- **The genome figures for the weighing of readings** (§9.3) are in the overview and the todo
  file, and the report they cite says no genome run was made. The run was made after that report
  was written (§9.3).
- **The fourth read end at chr7:143,341,571.** `day_2026-12-23_readend4.md` §2.1 lists a read that
  begins at 143,341,447 as "148 bases to 143,341,594, no gap" and as rewritten with the 3-base
  deletion. Under §3.2 an end is examined only if it has a mismatch or a differing clip; the
  report does not say which this read has. §1 here therefore describes the three clipped reads
  and only counts the fourth.
