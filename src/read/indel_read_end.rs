//! **A read that ends a few bases past an indel, read again against the indel other reads
//! write** — on by default since 2026-12-22; `PVC_INDEL_READ_END=one-base` or `off` turns it off
//! (`doc/devel/reports/day_2026-12-19_indels.md`, part 10).
//!
//! # The mistake
//!
//! An aligner opens a gap only when the bases beyond it pay for it. A read that ends a few
//! bases past an insertion or deletion is aligned straight on instead: its last bases appear as
//! one or two substitutions, or are soft-clipped. The walk takes that placement as given. Such
//! a read crosses the whole locus of the indel, so it is not a partial observation: it is a
//! complete observation of an allele nobody carries (a substitution), or of the reference.
//!
//! # The rule
//!
//! Each read is judged when the stream has passed its last base
//! ([`MisplacementLookahead`](super::misplacement::MisplacementLookahead) holds it until then),
//! so every read overlapping it has been seen. For each of its two ends:
//!
//! 1. **Which indels.** Those another read of this sample writes with a gap in its alignment,
//!    of [`MAX_EVENT_LEN`] bases or fewer, that lie inside the read's last (first) aligned run
//!    within [`END_REACH`] bases of its aligned end. One read writing the indel is enough.
//! 2. **Which read ends.** Only an end that, as aligned, has a mismatch after the indel or a
//!    soft clip. An end that matches the reference is never touched.
//! 3. **The test.** Laid with the indel, every base of the read from the indel to its last
//!    base, soft clip included, must equal the reference.
//! 4. **What is done.**
//!    - It fits one indel and nothing else speaks for the bases as aligned: the alignment is
//!      rewritten to carry the indel, and the walk counts the read for it.
//!    - It is ambiguous: the end is soft-clipped at the indel, so the read crosses neither
//!      allele's locus and counts for neither. Ambiguous means one of: the read stops inside
//!      the inserted bases; two different indels fit; or **a substitution the end shows as
//!      aligned is one the sample carries**, judged from the reads that show it at
//!      [`INTERIOR_MARGIN`] bases or more from both their ends (those cannot be ends cut
//!      short) by the look-ahead's own one-column test
//!      ([`column_calls_variant`](super::misplacement::column_calls_variant)). **A soft clip is
//!      read the same way**: when its bases, laid straight on from the aligned end, are all the
//!      reference's or such substitutions, the end fits the haplotype the other reads show as
//!      well as it fits the indel.
//!    - **An insertion is written where other reads write it.** A read that begins inside
//!      the inserted bases as written there (it has no base at the anchor) carries the
//!      insertion after its own first base only when that placement's record lies inside the
//!      written one's, so that both are one allele of one locus; otherwise it stops inside the
//!      inserted bases, and is clipped where the insertion is written.
//!
//! Nothing is taken back in the walk and no candidate is withdrawn, because the read is changed
//! before the walk sees it: the substitution allele a cut end would have made is never minted.
//!
//! # Depth and cohort
//!
//! No count threshold depends on depth: one read writing the indel suffices, and the
//! substitution test is a likelihood comparison on the column's own depth (one witness in a
//! column of one is a call, one in thirty is not). **Only this sample's reads are seen**: a
//! shallow sample in which no read writes the indel is left as it was, even when the cohort
//! shows the indel. An indel shown only by soft clips is not proposed.
//!
//! # Order
//!
//! A rewritten left end moves the read's start (left by the deletion's length and its leading
//! clip, right by an insertion's length or a new clip). Reads are therefore handed on through
//! a buffer kept in start order, each released once no read still to come can start before it
//! ([`MAX_START_SHIFT`]). The decision for a read depends on the reads overlapping it and on
//! nothing else, so it does not depend on the order reads that start together arrive in, nor
//! on the number of threads.
use std::collections::{BTreeMap, VecDeque};

use crate::bam::alignment_input::CigarOp;
use crate::read::PreparedRead;
use crate::read::misplacement::{MIN_COUNTED_QUALITY, column_calls_variant};
use crate::ref_seq::RawRefSeq;
use crate::types::ContigId;

/// How far from a read's aligned end an indel is looked for, in reference bases: the reach of
/// the experiment this rule was measured against (`tmp/day/indels/endfix.py`), longer than the
/// tail bwa-mem leaves ungapped or clipped past a deletion of 50 bases.
pub const END_REACH: u32 = 60;

/// The longest insertion or deletion a read end is re-read against: the generic path's widest
/// locus (`--max-locus-span`'s default).
pub const MAX_EVENT_LEN: u32 = 100;

/// A read with a longer leading soft clip has its left end left alone: with [`MAX_EVENT_LEN`]
/// it bounds how far left a rewritten read can start.
pub const MAX_LEAD_CLIP: u32 = 300;

/// The furthest left of its original start a rewritten read can start.
pub const MAX_START_SHIFT: u32 = MAX_EVENT_LEN + MAX_LEAD_CLIP;

/// A read showing a substitution this many aligned bases or more from both its ends is a
/// witness that the substitution is not a cut end's: at that distance bwa-mem's own scores
/// open the gap.
pub const INTERIOR_MARGIN: u32 = 20;

/// How far an indel is slid right through a repeat to meet a read's left end.
const MAX_SLIDE: u32 = 100;

/// **What `PVC_INDEL_READ_END` asks for**, the one switch two rules read: this module's read-level
/// rule, and the one-base re-read at calling (`run::records::OneBaseReread`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IndelReadEndSetting {
    /// `one-base`: the one-base re-read at calling alone, the default from 2026-12-20 to
    /// 2026-12-22, kept for a comparison run.
    OneBaseAtCalling,
    /// `off`: neither rule, as before 2026-12-20.
    Off,
    /// Unset, empty, `on` or `reads`: this module's rule in the read stream **and** the one-base
    /// re-read at calling. **The default since 2026-12-22**, made so by the owner "at least
    /// temporarily" on the genome measurement at 30x in two human samples
    /// (`doc/devel/reports/day_2026-12-22_readend2_genome.md`); the open defects are in
    /// `doc/devel/todo.md`, topic 25.
    /// The two act on different reads: an end this module rewrites or clips never reaches the
    /// calling as a complete read of the spelling the one-base re-read looks at, so no read end
    /// is handled twice ([`Self::rereads_ends_in_the_stream`]).
    Reads,
    /// `reads-only`: this module's rule alone, the one-base re-read off — what `reads` meant
    /// until 2026-12-21, kept for a comparison run.
    ReadsOnly,
}

impl IndelReadEndSetting {
    /// The setting a value of the variable names, `None` for unset.
    ///
    /// # Errors
    /// A value that names no setting: a mistyped restoring value must not run as the default, or
    /// a comparison run measures the default and labels it as the old rule (review 2026-12-20,
    /// finding 11).
    pub(crate) fn parse(value: Option<&str>) -> Result<Self, String> {
        match value {
            None | Some("" | "on" | "reads") => Ok(Self::Reads),
            Some("one-base") => Ok(Self::OneBaseAtCalling),
            Some("off") => Ok(Self::Off),
            Some("reads-only") => Ok(Self::ReadsOnly),
            Some(other) => Err(format!(
                "PVC_INDEL_READ_END={other} names no setting: on, reads, one-base, off or reads-only"
            )),
        }
    }

    /// The setting `PVC_INDEL_READ_END` names. Read once a process.
    ///
    /// # Panics
    /// On a value that names no setting.
    pub(crate) fn from_environment() -> Self {
        static SETTING: std::sync::OnceLock<IndelReadEndSetting> = std::sync::OnceLock::new();
        *SETTING.get_or_init(|| {
            let value = std::env::var("PVC_INDEL_READ_END").ok();
            Self::parse(value.as_deref()).unwrap_or_else(|message| panic!("{message}"))
        })
    }

    /// Whether this module's rule runs in the read stream.
    pub(crate) fn rereads_ends_in_the_stream(self) -> bool {
        matches!(self, Self::Reads | Self::ReadsOnly)
    }

    /// Whether the calling re-reads a spelling one base apart in length from the allele it was
    /// cut from (`run::records::OneBaseReread`).
    pub(crate) fn rereads_one_base_at_calling(self) -> bool {
        matches!(self, Self::OneBaseAtCalling | Self::Reads)
    }
}

/// Whether the rule is on: it is unless `PVC_INDEL_READ_END` is `one-base` or `off`. Read once a
/// process.
#[must_use]
pub fn in_force_from_environment() -> bool {
    IndelReadEndSetting::from_environment().rereads_ends_in_the_stream()
}

/// Base index 0 to 3 for `A`, `C`, `G`, `T` in either case, 4 for anything else.
fn base_index(base: u8) -> u8 {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Two bases that are both one of `A`, `C`, `G`, `T` and equal.
fn same_base(a: u8, b: u8) -> bool {
    let a = base_index(a);
    a < 4 && a == base_index(b)
}

/// An indel as its key: the 1-based reference base before it, the deleted length (0 for an
/// insertion), and for an insertion its length and a hash of its bases.
type EventKey = (u32, u32, u32, u64);

struct Event {
    /// The inserted bases; empty for a deletion.
    inserted: Vec<u8>,
}

/// What is done with one end of a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Outcome {
    /// Rewrite with a deletion of this length after `anchor`, slid `slide` bases right of the
    /// place other reads write it (left end only).
    Deletion { anchor: u32, len: u32, slide: u32 },
    /// Rewrite with an insertion of this length after `anchor`.
    Insertion { anchor: u32, len: u32, slide: u32 },
    /// Soft-clip the end at this position: the last base kept (right end) or the first (left).
    Clip { at: u32 },
}

/// How many read ends were changed, for the report.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct RereadCounts {
    pub reads: u64,
    pub rewritten: u64,
    pub clipped: u64,
}

/// The rule's state for one read stream — see the module documentation.
pub struct IndelReadEnds {
    events: BTreeMap<EventKey, Event>,
    /// `(position, base index)` → reads showing that substitution at base quality 20 or more:
    /// all of them, and those showing it [`INTERIOR_MARGIN`] bases or more from both ends.
    shown: BTreeMap<(u32, u32), (u32, u32)>,
    /// Reads covering each position from `depth_origin` on: the columns of the read being
    /// judged, [`INTERIOR_MARGIN`] positions before its first aligned base (from the reads
    /// judged before it) and as many after its last (for a soft clip laid straight on).
    depth: Vec<u32>,
    depth_origin: u32,
    reference: Vec<u8>,
    reference_origin: u32,
    /// Judged reads in start order, waiting until no later read can start before them.
    judged: VecDeque<PreparedRead>,
    /// The original start of the last read judged: no later read starts
    /// [`MAX_START_SHIFT`] before it.
    latest_start: u32,
    spare: Vec<Vec<u8>>,
    counts: RereadCounts,
    /// The first and last base the walk fed by this stream writes records for
    /// ([`walk_within`](Self::walk_within)); `None` for no bound.
    ground: Option<(u32, u32)>,
}

impl Default for IndelReadEnds {
    fn default() -> Self {
        Self::new()
    }
}

impl IndelReadEnds {
    #[must_use]
    pub fn new() -> Self {
        Self {
            events: BTreeMap::new(),
            shown: BTreeMap::new(),
            depth: Vec::new(),
            depth_origin: 0,
            reference: Vec::new(),
            reference_origin: 0,
            judged: VecDeque::new(),
            latest_start: 0,
            spare: Vec::new(),
            counts: RereadCounts::default(),
            ground: None,
        }
    }

    /// Forget everything: a new region's stream starts afresh.
    pub fn reset(&mut self) {
        while let Some((_, event)) = self.events.pop_first() {
            self.recycle(event);
        }
        self.shown.clear();
        self.depth.clear();
        self.judged.clear();
        self.latest_start = 0;
    }

    /// **The stretch the walk fed by this stream writes records for**, 1-based and inclusive: a
    /// read end is not re-read against a deletion that reaches outside it.
    ///
    /// The walk stops a deletion at the last base of its own ground
    /// (`locus_generation::pileup::open_record`, `clamped_to_region`) and leaves the rest to the
    /// tandem-repeat path beyond, which fetches its own reads and classifies them as the mapper
    /// wrote them. A read this rule rewrote carries the deletion only here, so the repeat path
    /// would not see it and the walk's piece would be written alone: at GIAB HG002
    /// chr19:49,469,604 the last 9 bases of a 19-base deletion, with 16 reads
    /// (`doc/devel/reports/day_2026-12-21_delrepeat.md` §3). **Both paths must read one alignment
    /// of a read.** Until the repeat path is given the rewritten reads, such an end is left as
    /// the mapper wrote it, which is what both paths see without this rule.
    ///
    /// Insertions are not bounded: an insertion lies between two bases and the walk does not cut
    /// it.
    pub fn walk_within(&mut self, first: u32, last: u32) {
        self.ground = Some((first, last));
    }

    /// Whether a deletion of the bases after `anchor` through `last_deleted` lies inside the
    /// walk's ground, its anchor included.
    fn deletion_is_the_walks(&self, anchor: u32, last_deleted: u32) -> bool {
        self.ground
            .is_none_or(|(first, last)| anchor >= first && last_deleted <= last)
    }

    #[must_use]
    pub fn counts(&self) -> RereadCounts {
        self.counts
    }

    fn recycle(&mut self, event: Event) {
        if event.inserted.capacity() > 0 && self.spare.len() < 64 {
            let mut inserted = event.inserted;
            inserted.clear();
            self.spare.push(inserted);
        }
    }

    /// Note a read of the stream, in stream order: the indels its alignment writes, and its
    /// substitutions (`differences`, as the look-ahead found them).
    pub fn observe(&mut self, read: &PreparedRead, differences: &[(u32, u32)]) {
        let mut ref_pos = read.alignment_start;
        let mut read_pos = 0usize;
        for op in &read.cigar {
            match *op {
                CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n) => {
                    ref_pos += n;
                    read_pos += n as usize;
                }
                CigarOp::Insertion(n) => {
                    let bases = read.seq.get(read_pos..read_pos + n as usize);
                    if let Some(bases) = bases
                        && n <= MAX_EVENT_LEN
                        && ref_pos > read.alignment_start
                    {
                        let key = (ref_pos - 1, 0, n, hash_of(bases));
                        if !self.events.contains_key(&key) {
                            let mut inserted = self.spare.pop().unwrap_or_default();
                            inserted.extend_from_slice(bases);
                            self.events.insert(key, Event { inserted });
                        }
                    }
                    read_pos += n as usize;
                }
                CigarOp::Deletion(n) => {
                    if n <= MAX_EVENT_LEN && ref_pos > read.alignment_start {
                        self.events.entry((ref_pos - 1, n, 0, 0)).or_insert(Event {
                            inserted: Vec::new(),
                        });
                    }
                    ref_pos += n;
                }
                CigarOp::Skip(n) => ref_pos += n,
                CigarOp::SoftClip(n) => read_pos += n as usize,
                CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            }
        }
        for &difference in differences {
            let entry = self.shown.entry(difference).or_default();
            entry.0 += 1;
            if is_interior(read, difference.0) {
                entry.1 += 1;
            }
        }
    }

    /// The depth of each position from the first aligned base of the next read to be judged
    /// to [`INTERIOR_MARGIN`] bases past its last: the look-ahead's columns. Those the read
    /// covers are complete when it is released; those past its end lack only the reads that
    /// start after the newest read the stream has handed in.
    ///
    /// **The columns of the [`INTERIOR_MARGIN`] positions before `origin` are kept from the
    /// reads judged before**, for a leading soft clip laid straight on
    /// ([`clip_shows_carried_substitutions`](Self::clip_shows_carried_substitutions)): the
    /// look-ahead has dropped them by now. A column only grows while the look-ahead holds it,
    /// so of two counts for one position the larger is the later one.
    pub fn note_depth(&mut self, origin: u32, depth: impl Iterator<Item = u32>) {
        let keep_from = origin.saturating_sub(INTERIOR_MARGIN);
        let kept_until = self.depth_origin.saturating_add(self.depth.len() as u32);
        if self.depth.is_empty() || keep_from >= kept_until || origin < self.depth_origin {
            self.depth.clear();
            self.depth_origin = origin;
        } else if keep_from > self.depth_origin {
            self.depth.drain(..(keep_from - self.depth_origin) as usize);
            self.depth_origin = keep_from;
        }
        let first = (origin - self.depth_origin) as usize;
        // No read judged so far covered the positions between what is kept and `origin`.
        if self.depth.len() < first {
            self.depth.resize(first, 0);
        }
        for (at, reads) in (first..).zip(depth) {
            match self.depth.get_mut(at) {
                Some(kept) => *kept = (*kept).max(reads),
                None => self.depth.push(reads),
            }
        }
    }

    /// Judge a read the look-ahead released, and queue it in start order.
    pub fn take<R: RawRefSeq + ?Sized>(&mut self, mut read: PreparedRead, reference: &R) {
        let original_start = read.alignment_start;
        self.counts.reads += 1;
        if !self.events.is_empty() {
            self.reread(&mut read, reference);
        }
        self.latest_start = self.latest_start.max(original_start);
        // Nothing before this is asked about again: reads are judged in start order. A
        // substitution is asked about up to `INTERIOR_MARGIN` bases before a read's first
        // aligned base, under its soft clip.
        let keep_from = original_start.saturating_sub(MAX_EVENT_LEN + MAX_SLIDE + 2);
        while self
            .events
            .first_key_value()
            .is_some_and(|(key, _)| key.0 < keep_from)
        {
            if let Some((_, event)) = self.events.pop_first() {
                self.recycle(event);
            }
        }
        while self
            .shown
            .first_key_value()
            .is_some_and(|(&(at, _), _)| at.saturating_add(INTERIOR_MARGIN) < original_start)
        {
            self.shown.pop_first();
        }
        let mut at = self.judged.len();
        while at > 0 && self.judged[at - 1].alignment_start > read.alignment_start {
            at -= 1;
        }
        self.judged.insert(at, read);
    }

    /// The next read in start order, once no read still to come can start before it; with
    /// `ended`, whatever is left.
    pub fn pop(&mut self, ended: bool) -> Option<PreparedRead> {
        let front = self.judged.front()?;
        if ended || front.alignment_start.saturating_add(MAX_START_SHIFT) <= self.latest_start {
            self.judged.pop_front()
        } else {
            None
        }
    }

    fn reread<R: RawRefSeq + ?Sized>(&mut self, read: &mut PreparedRead, reference: &R) {
        let reach = MAX_START_SHIFT + MAX_EVENT_LEN + MAX_SLIDE + 2;
        let lowest = read.alignment_start.saturating_sub(END_REACH + reach);
        let nearby = self
            .events
            .range((lowest, 0, 0, 0)..=(read.alignment_end, u32::MAX, u32::MAX, u64::MAX))
            .next()
            .is_some();
        if !nearby || read.alignment_end < read.alignment_start {
            return;
        }
        let origin = read.alignment_start.saturating_sub(reach).max(1);
        let span = |last: u32| u64::from(last - origin + 1);
        let contig = ContigId(read.chrom_id);
        // Past a contig's end the widest window is refused: narrower ones are tried, down to
        // the read's own span.
        let fetched = [reach, 128, 16, 0].into_iter().any(|beyond| {
            reference
                .fetch_raw_into(
                    contig,
                    u64::from(origin),
                    span(read.alignment_end.saturating_add(beyond)),
                    &mut self.reference,
                )
                .is_ok()
        });
        if !fetched {
            return;
        }
        self.reference_origin = origin;
        let mut changed = false;
        if let Some(outcome) = self.judge_right(read) {
            log_each(read, "right", outcome);
            self.apply_right(read, outcome);
            changed = true;
        }
        if let Some(outcome) = self.judge_left(read) {
            log_each(read, "left", outcome);
            self.apply_left(read, outcome);
            changed = true;
        }
        debug_assert!(
            !changed || read.length().is_ok(),
            "a rewritten CIGAR keeps the length"
        );
    }

    /// The reference base at a 1-based position; 0 (which equals no base) outside the window.
    fn ref_at(&self, position: i64) -> u8 {
        usize::try_from(position - i64::from(self.reference_origin))
            .ok()
            .and_then(|at| self.reference.get(at).copied())
            .unwrap_or(0)
    }

    /// Whether the sample carries the substitution `read` shows at `position` as aligned: the
    /// reads showing it away from their ends, `read` itself left out, against the column's
    /// reads that are not possible cut ends.
    fn substitution_is_carried(&self, read: &PreparedRead, position: u32, read_at: usize) -> bool {
        let base = u32::from(base_index(read.seq[read_at]));
        let Some(&(all, interior)) = self.shown.get(&(position, base)) else {
            return false;
        };
        let own = read.bq_baq.get(read_at).copied().unwrap_or(0) >= MIN_COUNTED_QUALITY;
        let witnesses = interior.saturating_sub(u32::from(own && is_interior(read, position)));
        if witnesses == 0 {
            return false;
        }
        let depth = position
            .checked_sub(self.depth_origin)
            .and_then(|at| self.depth.get(at as usize).copied())
            .unwrap_or(0);
        let others = depth.saturating_sub(all - interior);
        column_calls_variant(f64::from(witnesses), f64::from(others.max(witnesses)))
    }

    /// **Whether a soft clip, laid straight on from the aligned end, reads as substitutions the
    /// sample carries**: every clipped base is the reference's or a substitution that
    /// [`substitution_is_carried`](Self::substitution_is_carried), and at least one is the
    /// latter. `from` is the position the clip's first base would take, `read_from` that base's
    /// index in the read.
    ///
    /// An aligner clips a read's last few bases when they hold two substitutions as readily as
    /// when they lie past an indel. Such an end fits the indel and fits the haplotype the
    /// sample's other reads show, so it is ambiguous exactly as an end left aligned with those
    /// substitutions is. At HG06807 chr4:59,270,752 (`AC` to `GT` on both copies, inside a `GT`
    /// run) two ends clipped by 2 and 3 bases were rewritten to a 2-base deletion that 2 reads
    /// wrote, against 20 reads of the substitutions: `1/1` became `1/2`
    /// (`doc/devel/reports/day_2026-12-22_readend3.md`).
    ///
    /// **Every base, not any**: the aligner did not choose this reading, so it has to hold for
    /// the whole clip before it stands beside the indel's. A clip longer than
    /// [`INTERIOR_MARGIN`] is not asked: past a read's last base the witnesses of a substitution
    /// (reads showing it that far from their own ends) have all been seen only up to that
    /// distance, and bwa-mem does not clip that many bases for substitutions alone.
    fn clip_shows_carried_substitutions(
        &self,
        read: &PreparedRead,
        from: u32,
        read_from: usize,
        len: u32,
    ) -> bool {
        if len == 0 || len > INTERIOR_MARGIN || read_from + len as usize > read.seq.len() {
            return false;
        }
        let mut carried = false;
        for offset in 0..len {
            let (position, read_at) = (from + offset, read_from + offset as usize);
            if same_base(read.seq[read_at], self.ref_at(i64::from(position))) {
                continue;
            }
            if !self.substitution_is_carried(read, position, read_at) {
                return false;
            }
            carried = true;
        }
        carried
    }

    /// The right end: the last aligned run and the soft clip after it.
    fn judge_right(&self, read: &PreparedRead) -> Option<Outcome> {
        let (run_at, trail) = last_run(&read.cigar)?;
        let run = aligned_len(&read.cigar[run_at])?;
        let last = read.alignment_end;
        let run_start = (last + 1).checked_sub(run)?;
        let bases = read.seq.len();
        let run_read_start = bases.checked_sub((trail + run) as usize)?;
        let read_at = |position: u32| run_read_start + (position - run_start) as usize;
        // The last base of the run that differs from the reference, if any.
        let last_mismatch = (run_start..=last)
            .rev()
            .find(|&p| !same_base(read.seq[read_at(p)], self.ref_at(i64::from(p))));
        if trail == 0 && last_mismatch.is_none() {
            return None;
        }
        let lowest = run_start.max(last.saturating_sub(END_REACH));
        let mut fits = 0u32;
        let mut first: Option<Outcome> = None;
        let mut stops_inside = false;
        for (&(anchor, deleted, inserted_len, _), event) in self
            .events
            .range((lowest, 0, 0, 0)..=(last, u32::MAX, u32::MAX, u64::MAX))
        {
            if deleted > 0 && !self.deletion_is_the_walks(anchor, anchor + deleted) {
                continue;
            }
            let tail_from = read_at(anchor) + 1;
            let tail = &read.seq[tail_from..];
            if tail.is_empty() || (trail == 0 && last_mismatch.is_none_or(|p| p <= anchor)) {
                continue;
            }
            let after = i64::from(anchor) + 1;
            let matches_from = |tail: &[u8], position: i64| {
                tail.iter()
                    .enumerate()
                    .all(|(j, &base)| same_base(base, self.ref_at(position + j as i64)))
            };
            let (fit, inside) = if deleted > 0 {
                (matches_from(tail, after + i64::from(deleted)), false)
            } else if tail.len() <= inserted_len as usize {
                let already_clipped = trail as usize == tail.len();
                let same = tail
                    .iter()
                    .zip(&event.inserted)
                    .all(|(&a, &b)| same_base(a, b));
                (same && !already_clipped, true)
            } else {
                let (head, rest) = tail.split_at(inserted_len as usize);
                let same = head
                    .iter()
                    .zip(&event.inserted)
                    .all(|(&a, &b)| same_base(a, b));
                (same && matches_from(rest, after), false)
            };
            if !fit {
                continue;
            }
            fits += 1;
            if first.is_none() {
                stops_inside = inside;
                first = Some(if deleted > 0 {
                    Outcome::Deletion {
                        anchor,
                        len: deleted,
                        slide: 0,
                    }
                } else {
                    Outcome::Insertion {
                        anchor,
                        len: inserted_len,
                        slide: 0,
                    }
                });
            }
        }
        let first = first?;
        let anchor = match first {
            Outcome::Deletion { anchor, .. } | Outcome::Insertion { anchor, .. } => anchor,
            Outcome::Clip { at } => at,
        };
        // Events are visited in position order, so the first fit is the leftmost.
        let carried = (anchor + 1..=last).any(|p| {
            !same_base(read.seq[read_at(p)], self.ref_at(i64::from(p)))
                && self.substitution_is_carried(read, p, read_at(p))
        }) || self.clip_shows_carried_substitutions(
            read,
            last + 1,
            bases - trail as usize,
            trail,
        );
        if fits > 1 || stops_inside || carried {
            // An end already clipped there stays as it is.
            (anchor < last).then_some(Outcome::Clip { at: anchor })
        } else {
            Some(first)
        }
    }

    fn apply_right(&mut self, read: &mut PreparedRead, outcome: Outcome) {
        let Some((run_at, trail)) = last_run(&read.cigar) else {
            return;
        };
        let Some(run) = aligned_len(&read.cigar[run_at]) else {
            return;
        };
        let run_start = read.alignment_end + 1 - run;
        let (anchor, middle, end) = match outcome {
            Outcome::Deletion { anchor, len, .. } => {
                let tail = run - (anchor - run_start + 1) + trail;
                (
                    anchor,
                    [Some(CigarOp::Deletion(len)), Some(CigarOp::Match(tail))],
                    anchor + len + tail,
                )
            }
            Outcome::Insertion { anchor, len, .. } => {
                let tail = run - (anchor - run_start + 1) + trail - len;
                (
                    anchor,
                    [Some(CigarOp::Insertion(len)), Some(CigarOp::Match(tail))],
                    anchor + tail,
                )
            }
            Outcome::Clip { at } => {
                let tail = run - (at - run_start + 1) + trail;
                (at, [Some(CigarOp::SoftClip(tail)), None], at)
            }
        };
        let after_run = run_at + 1 + usize::from(trail > 0);
        read.cigar.splice(
            run_at..after_run,
            std::iter::once(CigarOp::Match(anchor - run_start + 1))
                .chain(middle.into_iter().flatten()),
        );
        read.alignment_end = end;
        read.differences.retain(|&(at, _)| at <= anchor);
        self.count(outcome);
    }

    /// The left end: the first aligned run and the soft clip before it.
    fn judge_left(&self, read: &PreparedRead) -> Option<Outcome> {
        let (run_at, lead) = first_run(&read.cigar)?;
        if lead > MAX_LEAD_CLIP {
            return None;
        }
        let run = aligned_len(&read.cigar[run_at])?;
        let first = read.alignment_start;
        let run_end = first + run - 1;
        let read_at = |position: u32| (lead + (position - first)) as usize;
        if read_at(run_end) >= read.seq.len() {
            return None;
        }
        let first_mismatch = (first..=run_end)
            .find(|&p| !same_base(read.seq[read_at(p)], self.ref_at(i64::from(p))));
        if lead == 0 && first_mismatch.is_none() {
            return None;
        }
        let lowest = first.saturating_sub(MAX_EVENT_LEN + MAX_SLIDE + 1);
        let mut fits = 0u32;
        let mut found: Option<(Outcome, u32)> = None;
        let mut stops_inside = false;
        let mut rightmost_pivot = 0u32;
        for (&(anchor, deleted, inserted_len, _), event) in self
            .events
            .range((lowest, 0, 0, 0)..=(first + END_REACH, u32::MAX, u32::MAX, u64::MAX))
        {
            // The first reference base after the indel, as other reads write it.
            let written_pivot = anchor + 1 + deleted;
            if written_pivot > run_end.min(first + END_REACH) {
                continue;
            }
            // Slid right through the repeat as far as it goes inside the run.
            let mut slide = 0u32;
            while slide < MAX_SLIDE && written_pivot + slide < run_end {
                let next = i64::from(anchor + slide + 1);
                let repeats = if deleted > 0 {
                    same_base(self.ref_at(next), self.ref_at(next + i64::from(deleted)))
                } else {
                    same_base(
                        self.ref_at(next),
                        event.inserted[(slide % inserted_len) as usize],
                    )
                };
                if !repeats {
                    break;
                }
                slide += 1;
            }
            let pivot = written_pivot + slide;
            if pivot < first || (lead == 0 && pivot == first) {
                continue;
            }
            if deleted > 0 && !self.deletion_is_the_walks(anchor, anchor + slide + deleted) {
                continue;
            }
            if lead == 0 && first_mismatch.is_none_or(|p| p >= pivot) {
                continue;
            }
            let head = &read.seq[..read_at(pivot)];
            let slid_anchor = i64::from(anchor + slide);
            // Whether `bases` equal the reference ending at `last` (1-based, inclusive).
            let matches_until = |bases: &[u8], last: i64| {
                let from = last + 1 - bases.len() as i64;
                from >= 1
                    && bases
                        .iter()
                        .enumerate()
                        .all(|(j, &base)| same_base(base, self.ref_at(from + j as i64)))
            };
            let inserted_at =
                |m: usize| event.inserted[(m + slide as usize) % inserted_len as usize];
            // The read's bases that lie before the indel where other reads write it, at
            // `anchor`: the slide only finds where the read's bases stop following the
            // reference, it does not say where the indel is.
            let before_written = head.len().saturating_sub(slide as usize);
            let fit = if deleted > 0 {
                // A read with no base before the written anchor reads as the reference from
                // its first base on: it does not show the deletion.
                before_written > 0 && matches_until(head, slid_anchor)
            } else if head.len() <= inserted_len as usize {
                let skipped = inserted_len as usize - head.len();
                head.iter()
                    .enumerate()
                    .all(|(m, &base)| same_base(base, inserted_at(skipped + m)))
            } else {
                let (rest, inserted) = head.split_at(head.len() - inserted_len as usize);
                let same = inserted
                    .iter()
                    .enumerate()
                    .all(|(m, &base)| same_base(base, inserted_at(m)));
                same && matches_until(rest, slid_anchor)
            };
            // **One insertion is one allele of one locus.** A read with no base at or before
            // the written anchor cannot carry the insertion there: it begins inside the inserted
            // bases (`before_written` of them are its own). It can carry it after its own first
            // base, which is the same haplotype written further along the repeat. Before
            // 2026-12-22 every such read was rewritten so. In a tandem duplication the same
            // insertion then stood at one position per read start, each with a record of its
            // own length, the locus chained across them, and a SNP 41 bases on was lost inside
            // it (HG06807 chr3:69,128,075, `doc/devel/reports/day_2026-12-22_readend3.md`).
            //
            // The walk's record for an insertion of `len` bases covers its anchor, the bases it
            // can slide over and one more, and never fewer than `len + 1`
            // (`locus_generation::pileup::open_record::indel_record_span`). The record of the
            // read's own placement ends no later than the record of the written one exactly when
            // the read has two insertion lengths of bases before the end of the slide: then both
            // are one locus and the read shows the same allele in it. Otherwise the read is the
            // rule's "stops inside the inserted bases": clipped where the insertion is written.
            let begins_inside = deleted == 0 && before_written <= inserted_len as usize;
            let inside = begins_inside && head.len() < 2 * inserted_len as usize;
            if !fit || (begins_inside && before_written == 0) || (inside && first == anchor + 1) {
                // No fit; or no base of the insertion in the read; or a read already clipped
                // where the insertion is written, which the walk takes as a partial read of it.
                continue;
            }
            fits += 1;
            rightmost_pivot = rightmost_pivot.max(pivot);
            if found.is_none() {
                stops_inside = inside;
                let outcome = if deleted > 0 {
                    Outcome::Deletion {
                        anchor,
                        len: deleted,
                        slide,
                    }
                } else {
                    Outcome::Insertion {
                        anchor,
                        len: inserted_len,
                        slide,
                    }
                };
                found = Some((outcome, pivot));
            }
        }
        let (outcome, pivot) = found?;
        let carried = (first..pivot).any(|p| {
            !same_base(read.seq[read_at(p)], self.ref_at(i64::from(p)))
                && self.substitution_is_carried(read, p, read_at(p))
        }) || (first > lead
            && self.clip_shows_carried_substitutions(read, first - lead, 0, lead));
        let clip_at = if fits > 1 {
            // Clipped at the pivot furthest right, so that no fitting indel's bases are kept.
            rightmost_pivot
        } else if carried {
            pivot
        } else if let (true, Outcome::Insertion { anchor, .. }) = (stops_inside, outcome) {
            // Clipped where the insertion is written: the read's bases from there on are the
            // reference's, and those before are the end of the inserted bases.
            anchor + 1
        } else {
            return Some(outcome);
        };
        // An end already clipped there stays as it is.
        (clip_at != first).then_some(Outcome::Clip { at: clip_at })
    }

    fn apply_left(&mut self, read: &mut PreparedRead, outcome: Outcome) {
        let Some((run_at, lead)) = first_run(&read.cigar) else {
            return;
        };
        let Some(run) = aligned_len(&read.cigar[run_at]) else {
            return;
        };
        let first = read.alignment_start;
        let (ops, start, pivot) = match outcome {
            Outcome::Deletion { anchor, len, slide } => {
                let pivot = anchor + slide + len + 1;
                let head = lead + (pivot - first);
                let rest = run - (pivot - first);
                let Some(start) = (anchor + slide + 1).checked_sub(head).filter(|&s| s >= 1) else {
                    return;
                };
                // Written where other reads write it: the read reaches the anchor
                // (`judge_left`).
                let Some(before) = (anchor + 1).checked_sub(start).filter(|&b| b >= 1) else {
                    return;
                };
                (
                    [
                        Some(CigarOp::Match(before)),
                        Some(CigarOp::Deletion(len)),
                        Some(CigarOp::Match(head - before + rest)),
                    ],
                    start,
                    pivot,
                )
            }
            Outcome::Insertion { anchor, len, slide } => {
                let pivot = anchor + slide + 1;
                let head = lead + (pivot - first);
                let rest = run - (pivot - first);
                let Some(start) = (anchor + slide + 1)
                    .checked_sub(head - len)
                    .filter(|&s| s >= 1)
                else {
                    return;
                };
                // Written where other reads write it, or after the read's first base when it
                // begins past that and its own placement stays in the same locus (`judge_left`).
                let before = anchor.max(start) - start + 1;
                (
                    [
                        Some(CigarOp::Match(before)),
                        Some(CigarOp::Insertion(len)),
                        Some(CigarOp::Match(head - len - before + rest)),
                    ],
                    start,
                    pivot,
                )
            }
            Outcome::Clip { at } => {
                // `at` lies before `first` when a read clipped further right is laid back to
                // where the insertion it begins inside is written.
                let (Some(head), Some(rest)) = (
                    (lead + at).checked_sub(first),
                    (run + first).checked_sub(at),
                ) else {
                    return;
                };
                if head == 0 || rest == 0 {
                    return;
                }
                (
                    [
                        Some(CigarOp::SoftClip(head)),
                        Some(CigarOp::Match(rest)),
                        None,
                    ],
                    at,
                    at,
                )
            }
        };
        let from = run_at - usize::from(lead > 0);
        read.cigar.splice(from..=run_at, ops.into_iter().flatten());
        read.alignment_start = start;
        read.differences.retain(|&(at, _)| at >= pivot);
        self.count(outcome);
    }

    fn count(&mut self, outcome: Outcome) {
        match outcome {
            Outcome::Clip { .. } => self.counts.clipped += 1,
            Outcome::Deletion { .. } | Outcome::Insertion { .. } => self.counts.rewritten += 1,
        }
    }
}

impl Drop for IndelReadEnds {
    /// With `PVC_INDEL_READ_END_LOG` set, say how many read ends this stream changed.
    // A measurement's diagnostic, printed only when asked for by name.
    #[allow(clippy::print_stderr)]
    fn drop(&mut self) {
        if self.counts.reads > 0 && std::env::var_os("PVC_INDEL_READ_END_LOG").is_some() {
            eprintln!(
                "indel read ends: {} reads judged, {} ends rewritten, {} ends clipped",
                self.counts.reads, self.counts.rewritten, self.counts.clipped
            );
        }
    }
}

/// With `PVC_INDEL_READ_END_LOG=each`, one line per changed read end, as it was before the
/// change.
// A measurement's diagnostic, printed only when asked for by name.
#[allow(clippy::print_stderr)]
fn log_each(read: &PreparedRead, end: &str, outcome: Outcome) {
    static EACH: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *EACH
        .get_or_init(|| std::env::var("PVC_INDEL_READ_END_LOG").is_ok_and(|value| value == "each"))
    {
        eprintln!(
            "indel read end\t{}\t{}\t{}\t{}\t{end}\t{outcome:?}\t{:?}",
            read.qname, read.chrom_id, read.alignment_start, read.alignment_end, read.cigar
        );
    }
}

/// Whether `position` lies [`INTERIOR_MARGIN`] bases or more from both aligned ends of `read`.
fn is_interior(read: &PreparedRead, position: u32) -> bool {
    position >= read.alignment_start.saturating_add(INTERIOR_MARGIN)
        && position.saturating_add(INTERIOR_MARGIN) <= read.alignment_end
}

fn aligned_len(op: &CigarOp) -> Option<u32> {
    match *op {
        CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n) if n > 0 => Some(n),
        _ => None,
    }
}

/// The index of the last operation that is not a clip, and the soft clip after it in bases.
fn last_run(cigar: &[CigarOp]) -> Option<(usize, u32)> {
    let mut trail = 0;
    for (at, op) in cigar.iter().enumerate().rev() {
        match *op {
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            CigarOp::SoftClip(n) if trail == 0 => trail = n,
            _ => return Some((at, trail)),
        }
    }
    None
}

/// The index of the first operation that is not a clip, and the soft clip before it in bases.
fn first_run(cigar: &[CigarOp]) -> Option<(usize, u32)> {
    let mut lead = 0;
    for (at, op) in cigar.iter().enumerate() {
        match *op {
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            CigarOp::SoftClip(n) if lead == 0 => lead = n,
            _ => return Some((at, lead)),
        }
    }
    None
}

/// FNV-1a over the bases, upper-cased.
fn hash_of(bases: &[u8]) -> u64 {
    bases.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &base| {
        (hash ^ u64::from(base.to_ascii_uppercase())).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read::misplacement::{DEFAULT_MODEL, MisplacementLookahead};
    use crate::read::prepared_read::phred_to_ln_perr;
    use crate::read::{MateRole, PLACEHOLDER_READ_GROUP};
    use crate::ref_seq::InMemoryRefSeq;
    use std::sync::Arc;

    /// The indel of every test lies after this base (1-based).
    const ANCHOR: u32 = 149;

    /// 400 bases without structure, in which the base after [`ANCHOR`] differs from both its
    /// neighbours, so a one-base deletion there cannot slide.
    fn bases() -> Vec<u8> {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut bases: Vec<u8> = (0..400)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect();
        // 1-based 148..=153 fixed, so that every test's premise holds by construction.
        bases[147..153].copy_from_slice(b"CAGTCA");
        bases
    }

    /// 1-based inclusive stretch of the reference.
    fn stretch(from: u32, to: u32) -> Vec<u8> {
        bases()[(from - 1) as usize..to as usize].to_vec()
    }

    fn read(name: &str, start: u32, cigar: Vec<CigarOp>, seq: Vec<u8>) -> PreparedRead {
        let end = crate::read::prepared_read::alignment_end_of(start, &cigar);
        PreparedRead {
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            chrom_id: 0,
            alignment_start: start,
            alignment_end: end,
            cigar,
            bq_baq: vec![30; seq.len()],
            seq,
            mq_log_err: phred_to_ln_perr(60),
            mapq: 60,
            is_reverse_strand: false,
            qname: Arc::from(name),
            mate_role: MateRole::Solo,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            read_group: PLACEHOLDER_READ_GROUP,
        }
    }

    /// Drive the look-ahead with the rule on, as the stream does; the reads as handed on.
    fn judged(reads: Vec<PreparedRead>) -> Vec<PreparedRead> {
        judged_within(reads, None)
    }

    /// [`judged`] with the walk's ground given, as the stream gives its segment.
    fn judged_within(reads: Vec<PreparedRead>, ground: Option<(u64, u64)>) -> Vec<PreparedRead> {
        judged_on(bases(), reads, ground)
    }

    /// [`judged_within`] on a reference of the test's own.
    fn judged_on(
        contig: Vec<u8>,
        mut reads: Vec<PreparedRead>,
        ground: Option<(u64, u64)>,
    ) -> Vec<PreparedRead> {
        reads.sort_by_key(|r| r.alignment_start);
        let reference = InMemoryRefSeq::from_contigs(vec![contig]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        if let Some((first, last)) = ground {
            lookahead.walk_read_ends_within(first, last);
        }
        let mut out = Vec::new();
        for r in reads {
            lookahead.hold(r, &reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                lookahead.release_to_read_ends(&reference);
            }
            while let Some(r) = lookahead.pop_read_end(false) {
                out.push(r);
            }
        }
        while lookahead.oldest_is_ready(true) {
            lookahead.release_to_read_ends(&reference);
        }
        while let Some(r) = lookahead.pop_read_end(true) {
            out.push(r);
        }
        assert!(
            out.is_sorted_by_key(|r| r.alignment_start),
            "handed on in start order"
        );
        for r in &out {
            assert!(r.length().is_ok(), "{}: CIGAR and bases agree", r.qname);
        }
        out
    }

    fn named<'a>(reads: &'a [PreparedRead], name: &str) -> &'a PreparedRead {
        reads.iter().find(|r| &*r.qname == name).expect("handed on")
    }

    /// A read from `from` to `to` carrying the deletion of the base after [`ANCHOR`], written
    /// with the gap.
    fn gapped(name: &str, from: u32, to: u32) -> PreparedRead {
        let mut seq = stretch(from, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, to));
        read(
            name,
            from,
            vec![
                CigarOp::Match(ANCHOR - from + 1),
                CigarOp::Deletion(1),
                CigarOp::Match(to - ANCHOR - 1),
            ],
            seq,
        )
    }

    /// One read writes a one-base deletion. A carrier ending three bases past it, laid without
    /// the gap, and a carrier starting three bases before it, laid one base to the right, are
    /// both rewritten to carry the deletion; the second starts one base earlier.
    #[test]
    fn cut_ends_are_rewritten_to_the_deletion_one_read_writes() {
        // Right end: bases 60..=149 and 151..=153, laid as 93M on 60..=152.
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let right = read("right", 60, vec![CigarOp::Match(93)], seq);
        // Left end: bases 147..=149 and 151..=250, laid as 103M on 148..=250.
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        let left = read("left", 148, vec![CigarOp::Match(103)], seq);
        let out = judged(vec![gapped("gapped", 100, 200), right, left]);
        let right = named(&out, "right");
        assert_eq!(
            right.cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(3)]
        );
        assert_eq!((right.alignment_start, right.alignment_end), (60, 153));
        assert!(right.differences.is_empty());
        let left = named(&out, "left");
        assert_eq!(
            left.cigar,
            vec![CigarOp::Match(3), CigarOp::Deletion(1), CigarOp::Match(100)]
        );
        assert_eq!((left.alignment_start, left.alignment_end), (147, 250));
        assert!(left.differences.is_empty());
        assert_eq!(named(&out, "gapped").cigar.len(), 3, "untouched");
    }

    /// **A deletion that reaches outside the walk's ground is not rewritten into a read end**: the
    /// walk would write only the part inside, and the repeat path beyond would not see the read
    /// carry it. The same reads as above, with the ground ending on the anchor (the deleted base
    /// is the first base of a repeat), starting on the deleted base, and holding both.
    #[test]
    fn an_end_is_not_reread_against_a_deletion_that_leaves_the_walks_ground() {
        let reads = || {
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
            let right = read("right", 60, vec![CigarOp::Match(93)], seq);
            let mut seq = stretch(147, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, 250));
            let left = read("left", 148, vec![CigarOp::Match(103)], seq);
            vec![gapped("gapped", 100, 200), right, left]
        };
        let anchor = u64::from(ANCHOR);
        for ground in [(1, anchor), (anchor + 1, 400)] {
            let out = judged_within(reads(), Some(ground));
            assert_eq!(
                named(&out, "right").cigar,
                vec![CigarOp::Match(93)],
                "{ground:?}"
            );
            assert_eq!(
                named(&out, "left").cigar,
                vec![CigarOp::Match(103)],
                "{ground:?}"
            );
            assert_eq!(named(&out, "left").alignment_start, 148);
        }
        let out = judged_within(reads(), Some((anchor, anchor + 1)));
        assert_eq!(
            named(&out, "right").cigar.len(),
            3,
            "the deletion lies inside"
        );
        assert_eq!(
            named(&out, "left").cigar.len(),
            3,
            "the deletion lies inside"
        );
    }

    /// Without a read that writes the indel nothing is changed, and an end that matches the
    /// reference as aligned is never changed.
    #[test]
    fn nothing_is_proposed_that_no_read_writes_and_a_clean_end_is_kept() {
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let cut = read("cut", 60, vec![CigarOp::Match(93)], seq);
        let out = judged(vec![cut.clone()]);
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(93)]);

        let clean = read("clean", 60, vec![CigarOp::Match(93)], stretch(60, 152));
        // A read with a substitution near its end that the deletion does not explain.
        let mut seq = stretch(61, 153);
        seq[91] = if seq[91] == b'A' { b'C' } else { b'A' };
        seq[92] = if seq[92] == b'G' { b'T' } else { b'G' };
        let other = read("other", 61, vec![CigarOp::Match(93)], seq);
        let out = judged(vec![gapped("gapped", 100, 200), clean, other]);
        assert_eq!(named(&out, "clean").cigar, vec![CigarOp::Match(93)]);
        assert_eq!(named(&out, "other").cigar, vec![CigarOp::Match(93)]);
    }

    /// The reference has `G` after the anchor and `T` after that. A read ending on the `G`'s
    /// position showing `T` fits the deletion; but two reads show the same `T` in their middle,
    /// with the `C` beyond it in place, so the sample carries a `G>T` SNP there. The end is
    /// soft-clipped at the deletion and counts for neither.
    #[test]
    fn an_end_that_also_fits_a_snp_the_sample_carries_is_clipped() {
        let mut seq = stretch(60, ANCHOR);
        seq.push(bases()[ANCHOR as usize + 1]);
        let cut = read("cut", 60, vec![CigarOp::Match(91)], seq);
        let snp = |name: &str, from: u32| {
            let mut seq = stretch(from, from + 99);
            seq[(ANCHOR + 1 - from) as usize] = bases()[ANCHOR as usize + 1];
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let out = judged(vec![
            gapped("gapped", 100, 200),
            cut.clone(),
            snp("snp1", 90),
            snp("snp2", 110),
        ]);
        let clipped = named(&out, "cut");
        assert_eq!(
            clipped.cigar,
            vec![CigarOp::Match(90), CigarOp::SoftClip(1)]
        );
        assert_eq!(clipped.alignment_end, ANCHOR);
        // Without the witnesses the same end is rewritten.
        let out = judged(vec![gapped("gapped", 100, 200), cut]);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(1)]
        );
    }

    /// An insertion of four bases one read writes. A carrier whose last seven bases were
    /// soft-clipped at it is rewritten; a carrier that stops two bases into the insertion is
    /// clipped there; a carrier at its left end, clipped, is rewritten and starts earlier.
    #[test]
    fn soft_clipped_ends_take_the_insertion_and_an_end_inside_it_is_clipped() {
        let inserted = b"GGAC";
        let mut seq = stretch(100, ANCHOR);
        seq.extend_from_slice(inserted);
        seq.extend(stretch(ANCHOR + 1, 200));
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(50),
                CigarOp::Insertion(4),
                CigarOp::Match(51),
            ],
            seq,
        );
        let mut seq = stretch(60, ANCHOR);
        seq.extend_from_slice(inserted);
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 3));
        let clipped = read(
            "clipped",
            60,
            vec![CigarOp::Match(90), CigarOp::SoftClip(7)],
            seq,
        );
        let mut seq = stretch(61, ANCHOR);
        seq.extend_from_slice(&inserted[..2]);
        let inside = read("inside", 61, vec![CigarOp::Match(91)], seq);
        let mut seq = stretch(147, ANCHOR);
        seq.extend_from_slice(inserted);
        seq.extend(stretch(ANCHOR + 1, 249));
        let left = read(
            "left",
            ANCHOR + 1,
            vec![CigarOp::SoftClip(7), CigarOp::Match(100)],
            seq,
        );
        let out = judged(vec![writer, clipped, inside, left]);
        assert_eq!(
            named(&out, "clipped").cigar,
            vec![CigarOp::Match(90), CigarOp::Insertion(4), CigarOp::Match(3)]
        );
        assert_eq!(named(&out, "clipped").alignment_end, ANCHOR + 3);
        assert_eq!(
            named(&out, "inside").cigar,
            vec![CigarOp::Match(89), CigarOp::SoftClip(2)]
        );
        let left = named(&out, "left");
        assert_eq!(
            left.cigar,
            vec![
                CigarOp::Match(3),
                CigarOp::Insertion(4),
                CigarOp::Match(100)
            ]
        );
        assert_eq!((left.alignment_start, left.alignment_end), (147, 249));
    }

    /// **A soft clip that reads as substitutions the sample carries is not taken for the indel.**
    /// The reference has `G` after the anchor. One read writes the deletion of that `G`. A read
    /// whose last base the aligner clipped shows there the base after the `G`, so it fits the
    /// deletion; a read whose first base was clipped shows the anchor's base, and fits it too.
    /// Without more they are rewritten. When two reads show those same bases in their middle,
    /// as substitutions of the `G`, each clipped end fits both readings and stays as it was.
    #[test]
    fn a_clipped_end_that_fits_substitutions_the_sample_carries_is_left_alone() {
        let site = (ANCHOR + 1) as usize; // 1-based position of the `G`
        let (before, after) = (bases()[site - 2], bases()[site]);
        // Right end: bases 60..=149, then the base at 151, clipped.
        let mut seq = stretch(60, ANCHOR);
        seq.push(after);
        let right = read(
            "right",
            60,
            vec![CigarOp::Match(90), CigarOp::SoftClip(1)],
            seq,
        );
        // Left end: the base at 149, clipped, then 151..=250.
        let mut seq = vec![before];
        seq.extend(stretch(ANCHOR + 2, 250));
        let left = read(
            "left",
            ANCHOR + 2,
            vec![CigarOp::SoftClip(1), CigarOp::Match(100)],
            seq,
        );
        let out = judged(vec![
            gapped("gapped", 100, 200),
            right.clone(),
            left.clone(),
        ]);
        assert_eq!(
            named(&out, "right").cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(1)]
        );
        assert_eq!(
            named(&out, "left").cigar,
            vec![CigarOp::Match(1), CigarOp::Deletion(1), CigarOp::Match(100)]
        );

        let snp = |name: &str, from: u32, base: u8| {
            let mut seq = stretch(from, from + 99);
            seq[site - from as usize] = base;
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        for (end, base, kept) in [("right", after, &right), ("left", before, &left)] {
            let out = judged(vec![
                gapped("gapped", 100, 200),
                right.clone(),
                left.clone(),
                snp("snp1", 90, base),
                snp("snp2", 110, base),
            ]);
            let judged = named(&out, end);
            assert_eq!(judged.cigar, kept.cigar, "{end}");
            assert_eq!(
                (judged.alignment_start, judged.alignment_end),
                (kept.alignment_start, kept.alignment_end),
                "{end}"
            );
        }
    }

    /// **A clip is taken for the sample's substitutions only when every clipped base fits.** As
    /// above at the right end, with two bases clipped: the base after the `G` and the one after
    /// that. Laid straight on, the first is the carried substitution and the second differs
    /// from the reference without any read showing it, so the straight reading does not hold
    /// and the end is rewritten to the deletion.
    #[test]
    fn a_clip_with_a_base_no_reading_but_the_indel_explains_is_rewritten() {
        let site = (ANCHOR + 1) as usize;
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 3));
        assert_ne!(bases()[site + 1], bases()[site], "151 and 152 differ");
        let right = read(
            "right",
            60,
            vec![CigarOp::Match(90), CigarOp::SoftClip(2)],
            seq,
        );
        let snp = |name: &str, from: u32| {
            let mut seq = stretch(from, from + 99);
            seq[site - from as usize] = bases()[site];
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let out = judged(vec![
            gapped("gapped", 100, 200),
            right,
            snp("snp1", 90),
            snp("snp2", 110),
        ]);
        assert_eq!(
            named(&out, "right").cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(2)]
        );
    }

    /// **One insertion, one position.** The sample carries a second copy of the eight bases
    /// after the anchor (a tandem duplication), which one read writes as an insertion after the
    /// anchor. The same insertion can be written anywhere in the eight bases that follow.
    ///
    /// - A read that begins two bases before the anchor, clipped by the aligner, is rewritten
    ///   with the insertion after the anchor.
    /// - A read that begins inside the first copy has no base at the anchor. Clipped where the
    ///   insertion is written, it is left alone; aligned eight bases further right with the
    ///   whole first copy in its clip, it is laid back there. Neither gets an insertion at a
    ///   position of its own.
    #[test]
    fn a_read_that_begins_inside_a_duplication_gets_no_insertion_of_its_own() {
        let copy = stretch(ANCHOR + 1, ANCHOR + 8);
        let mut seq = stretch(100, ANCHOR);
        seq.extend_from_slice(&copy);
        seq.extend(stretch(ANCHOR + 1, 200));
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(50),
                CigarOp::Insertion(8),
                CigarOp::Match(51),
            ],
            seq,
        );
        let mut seq = stretch(ANCHOR - 1, ANCHOR);
        seq.extend_from_slice(&copy);
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 98));
        let reaches = read(
            "reaches",
            ANCHOR + 1,
            vec![CigarOp::SoftClip(10), CigarOp::Match(98)],
            seq,
        );
        // The last three bases of the first copy, then the second copy and on.
        let mut seq = copy[5..].to_vec();
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 100));
        let inside = read(
            "inside",
            ANCHOR + 1,
            vec![CigarOp::SoftClip(3), CigarOp::Match(100)],
            seq.clone(),
        );
        let further = read(
            "further",
            ANCHOR + 9,
            vec![CigarOp::SoftClip(11), CigarOp::Match(92)],
            seq,
        );
        let out = judged(vec![writer, reaches, inside.clone(), further]);
        let reaches = named(&out, "reaches");
        assert_eq!(
            reaches.cigar,
            vec![CigarOp::Match(2), CigarOp::Insertion(8), CigarOp::Match(98)]
        );
        assert_eq!(reaches.alignment_start, ANCHOR - 1);
        for name in ["inside", "further"] {
            let judged = named(&out, name);
            assert_eq!(judged.cigar, inside.cigar, "{name}");
            assert_eq!(
                (judged.alignment_start, judged.alignment_end),
                (inside.alignment_start, inside.alignment_end),
                "{name}"
            );
        }
    }

    /// **Inside a longer repeat a read may carry the insertion at a place of its own.** The
    /// reference has five copies of `TTTG` after the anchor and the sample six, which one read
    /// writes as an insertion after the anchor. A read that begins with the last two bases of
    /// the first copy, clipped, shows five whole copies after them: one more than the reference
    /// has from there on. It has 22 bases before the repeat ends, more than two insertion
    /// lengths, so the insertion after its own first base opens a record inside the written
    /// one's, and the read is rewritten to carry it.
    #[test]
    fn inside_a_longer_repeat_a_read_carries_the_insertion_after_its_own_first_base() {
        let mut contig = bases();
        contig[ANCHOR as usize - 1] = b'A';
        contig[ANCHOR as usize..ANCHOR as usize + 20].copy_from_slice(&b"TTTG".repeat(5));
        contig[ANCHOR as usize + 20] = b'C';
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = of(100, ANCHOR);
        seq.extend_from_slice(b"TTTG");
        seq.extend(of(ANCHOR + 1, 200));
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(50),
                CigarOp::Insertion(4),
                CigarOp::Match(51),
            ],
            seq,
        );
        let mut seq = b"TG".to_vec();
        seq.extend(of(ANCHOR + 1, ANCHOR + 120));
        let inside = read(
            "inside",
            ANCHOR + 1,
            vec![CigarOp::SoftClip(2), CigarOp::Match(120)],
            seq,
        );
        let out = judged_on(contig.clone(), vec![writer, inside], None);
        let inside = named(&out, "inside");
        assert_eq!(
            inside.cigar,
            vec![
                CigarOp::Match(1),
                CigarOp::Insertion(4),
                CigarOp::Match(117)
            ]
        );
        assert_eq!(
            (inside.alignment_start, inside.alignment_end),
            (ANCHOR + 3, ANCHOR + 120)
        );
    }

    /// The depths of the positions before a read's first base stay from the reads judged
    /// before it, [`INTERIOR_MARGIN`] bases back; the larger of two counts for a position wins.
    #[test]
    fn depths_before_a_read_are_kept_from_earlier_reads() {
        let mut ends = IndelReadEnds::new();
        ends.note_depth(100, [5; 10].into_iter());
        ends.note_depth(105, [7, 7, 7, 7, 7, 3, 3].into_iter());
        assert_eq!(ends.depth_origin, 100);
        assert_eq!(ends.depth, [5, 5, 5, 5, 5, 7, 7, 7, 7, 7, 3, 3]);
        ends.note_depth(100 + INTERIOR_MARGIN + 4, [2].into_iter());
        assert_eq!(ends.depth_origin, 104);
        assert_eq!(ends.depth.len(), INTERIOR_MARGIN as usize + 1);
        assert_eq!((ends.depth[0], ends.depth[8], ends.depth[20]), (5, 0, 2));
        ends.note_depth(500, [9].into_iter());
        assert_eq!((ends.depth_origin, ends.depth.as_slice()), (500, &[9][..]));
    }

    /// **The rule holds reads over a bounded stretch, never the region.** A rewritten read can
    /// start up to [`MAX_START_SHIFT`] bases left of where it was laid, so a judged read waits
    /// until the stream has passed that far; with a 100-base read every 40 bases over 20,000
    /// bases, the first read is handed on after a bounded number have gone in, and the number
    /// held never grows with the region. The generator's own test of this
    /// (`the_query_is_pulled_as_the_walk_advances_not_collected_up_front`) has a 200-base
    /// fixture, which is inside the rule's reach.
    #[test]
    fn the_rule_holds_a_bounded_stretch_of_reads_not_the_region() {
        const LENGTH: u32 = 20_000;
        const READ: u32 = 100;
        const STEP: u32 = 40;
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let contig: Vec<u8> = (0..LENGTH)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect();
        let reads: Vec<PreparedRead> = (1..=LENGTH - READ)
            .step_by(STEP as usize)
            .map(|start| {
                let seq = contig[(start - 1) as usize..(start - 1 + READ) as usize].to_vec();
                read(&format!("r{start}"), start, vec![CigarOp::Match(READ)], seq)
            })
            .collect();
        let total = reads.len();
        // Every read starting within a read length, the reach and the start shift of the oldest.
        let bound = ((READ + END_REACH + MAX_EVENT_LEN + MAX_START_SHIFT) / STEP + 2) as usize;
        assert!(
            bound * 10 < total,
            "the region is far longer than the bound"
        );

        let reference = InMemoryRefSeq::from_contigs(vec![contig]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        let (mut gone_in, mut handed_on, mut most_held) = (0_usize, 0_usize, 0_usize);
        for r in reads {
            lookahead.hold(r, &reference).expect("in range");
            gone_in += 1;
            while lookahead.oldest_is_ready(false) {
                lookahead.release_to_read_ends(&reference);
            }
            while lookahead.pop_read_end(false).is_some() {
                handed_on += 1;
            }
            most_held = most_held.max(gone_in - handed_on);
        }
        while lookahead.oldest_is_ready(true) {
            lookahead.release_to_read_ends(&reference);
        }
        while lookahead.pop_read_end(true).is_some() {
            handed_on += 1;
        }
        assert_eq!(handed_on, total, "every read is handed on once");
        assert!(
            most_held <= bound,
            "{most_held} reads held at once of {total}; the bound is {bound}"
        );
    }

    /// With the rule off the look-ahead hands reads on as before.
    #[test]
    fn off_nothing_is_queued() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        assert!(!lookahead.rereads_ends());
        lookahead
            .hold(gapped("gapped", 100, 200), &reference)
            .expect("in range");
        assert!(lookahead.pop_read_end(true).is_none());
        assert!(lookahead.release().is_some());
    }

    /// **`PVC_INDEL_READ_END`'s values**: the read-level rule under everything but `one-base` and
    /// `off`; the one-base re-read at calling under everything but `off` and `reads-only`.
    #[test]
    fn the_read_level_rule_is_on_unless_one_base_or_off() {
        assert_eq!(
            IndelReadEndSetting::parse(Some("reads")),
            Ok(IndelReadEndSetting::Reads)
        );
        assert_eq!(
            IndelReadEndSetting::parse(Some("reads-only")),
            Ok(IndelReadEndSetting::ReadsOnly)
        );
        for (value, in_the_stream, one_base) in [
            (None, true, true),
            (Some(""), true, true),
            (Some("on"), true, true),
            (Some("one-base"), false, true),
            (Some("off"), false, false),
            (Some("reads"), true, true),
            (Some("reads-only"), true, false),
        ] {
            let setting = IndelReadEndSetting::parse(value).expect("a named setting");
            assert_eq!(
                setting.rereads_ends_in_the_stream(),
                in_the_stream,
                "{value:?}"
            );
            assert_eq!(setting.rereads_one_base_at_calling(), one_base, "{value:?}");
        }
        for value in [None, Some(""), Some("on")] {
            assert_eq!(
                IndelReadEndSetting::parse(value),
                Ok(IndelReadEndSetting::Reads)
            );
        }
        assert!(IndelReadEndSetting::parse(Some("Reads")).is_err());
    }
}
