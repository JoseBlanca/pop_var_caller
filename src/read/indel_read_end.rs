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
//!    within [`END_REACH`] bases of its aligned end. Reads write an indel at the leftmost of
//!    its equivalent places, so inside a repeat the place is the repeat's start: the distance
//!    is taken from the place nearest the read's end, the indel slid through the repeat by up
//!    to 100 bases, at both ends. One read writing the indel is enough.
//! 2. **Which read ends.** Only an end that, as aligned, has a mismatch after the indel or a
//!    soft clip that differs from the reference where it would lie, laid straight on. An end
//!    that matches the reference is never touched, clipped or not.
//! 3. **The test.** Laid with the indel, every base of the read from the indel to its last
//!    base, soft clip included, must be the reference's base or a substitution the sample
//!    carries. "Carries" is one test throughout: the reads that show the substitution at
//!    [`INTERIOR_MARGIN`] bases or more from both their ends (those cannot be ends cut short),
//!    put to the look-ahead's own one-column test
//!    ([`column_calls_variant`](super::misplacement::column_calls_variant)) on the column's
//!    depth. An indel is carried by the same test on the reads that write it with a gap.
//! 4. **What is done.** An end that fits an indel has two or more readings: as the aligner
//!    wrote it, and one for each indel it fits. **The sample's other reads weigh them**: a
//!    reading made of variants the sample carries stands above one that needs a variant a
//!    single read shows in a deep column.
//!    - It fits one indel and no substitution the sample carries speaks for the bases as
//!      aligned: the alignment is rewritten to carry the indel, and the walk counts the read
//!      for it. One read writing the indel is enough here: nothing else explains the end.
//!    - It fits several indels, the sample carries exactly one of them, and no carried
//!      substitution speaks for the bases as aligned: it is rewritten to that one.
//!    - **The sample's substitutions explain every base of the end as aligned** (each
//!      mismatch is carried, and a soft clip laid straight on reads as carried substitutions)
//!      **and the sample carries no indel the end fits: the end is left as the aligner wrote
//!      it.** A read of the sample's SNP is not taken from it because one other read is
//!      aligned with a gap nearby. Only when every indel it fits is shorter than
//!      [`INTERIOR_MARGIN`]: past a longer one, the reads that show a substitution that far
//!      from their ends can themselves be ends cut short (`witnesses_are_no_cut_ends_of`).
//!    - Otherwise it is ambiguous: the end is soft-clipped at the indel, so the read crosses
//!      neither allele's locus and counts for neither. That is: the read stops inside the
//!      inserted bases; or it fits several indels and the sample carries none or more than
//!      one of them; or a substitution the sample carries speaks for the bases as aligned
//!      and the sample carries the indel too, or the indel is [`INTERIOR_MARGIN`] bases or
//!      longer, or the substitutions explain only part of the end.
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
//! No count is fitted to a depth: one read writing the indel suffices to propose it, and
//! "the sample carries it" is a likelihood comparison on the column's own depth (one read in a
//! column of one is a call; two in a column of up to 13; four are needed in a column of 30).
//! So what the weighing of readings does changes with depth, by itself:
//!
//! - **At 3 reads a position** hardly any variant is carried by that test (two reads must show
//!   it away from their ends), so no reading stands above another: the rule rewrites an end
//!   that fits one indel and clips one that fits two, as it did before the weighing.
//! - **At 10** a variant two reads show is carried, and the weighing begins to act.
//! - **At 30 and above** an indel one or two reads write is told from one the sample shows
//!   throughout.
//!
//! **Only this sample's reads are seen**: a shallow sample in which no read writes the indel is
//! left as it was, even when the cohort shows the indel. An indel shown only by soft clips is
//! not proposed.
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
use crate::read::misplacement::{MAX_HELD_READS, MIN_COUNTED_QUALITY, column_calls_variant};
use crate::ref_seq::{RawRefSeq, RefSeqError};
use crate::types::ContigId;

/// How far from a read's aligned end an indel is looked for, in reference bases: the reach of
/// the experiment this rule was measured against (the report the module documentation names,
/// part 10), longer than the tail bwa-mem leaves ungapped or clipped past a deletion of 50
/// bases.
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

/// How far an indel is slid right through a repeat to meet a read's end.
const MAX_SLIDE: u32 = 100;

/// **More judged reads waiting than this and the oldest is handed on**, whatever may still come:
/// the look-ahead's own limit ([`MAX_HELD_READS`]), for the same reason. A judged read waits for
/// the stream to move [`MAX_START_SHIFT`] bases on, so the queue holds about 400 × depth / read
/// length reads: 80 at 30 reads a position and 150-base reads, 27,000 at 10,000. Reached only
/// above about 7,500 reads a position. There a read judged later is not given a start before a
/// read already handed on: its left end stays as the aligner wrote it
/// ([`IndelReadEnds::apply_left`]).
pub const MAX_WAITING_READS: usize = MAX_HELD_READS;

/// How many queue slots a [`reset`](IndelReadEnds::reset) keeps: ordinary depth without a fresh
/// allocation, and a deep pileup's high-water mark given back.
const JUDGED_KEPT: usize = 256;

/// **What `PVC_INDEL_READ_END` asks for**, the one switch two rules read: this module's read-level
/// rule, and the one-base re-read at calling (`run::records::OneBaseReread`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndelReadEndSetting {
    /// `one-base`: the one-base re-read at calling alone, the default from 2026-12-20 to
    /// 2026-12-22, kept for a comparison run.
    OneBaseAtCalling,
    /// `off`: neither rule, as before 2026-12-20.
    Off,
    /// Unset, empty, `on` or `reads`: this module's rule in the read stream **and** the one-base
    /// re-read at calling. **The default since 2026-12-22**, made so by the owner "at least
    /// temporarily" on the genome measurement at 30x in two human samples
    /// (`doc/devel/reports/day_2026-12-22_readend2_genome.md`); the open defects are in
    /// `doc/devel/todo.md`, topic 14, item 25.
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

    /// The setting as `PVC_INDEL_READ_END` spells it, which is how a psp header records it.
    /// The default is spelled `reads`, the more telling of its two names.
    pub(crate) fn spelled(self) -> &'static str {
        match self {
            Self::OneBaseAtCalling => "one-base",
            Self::Off => "off",
            Self::Reads => "reads",
            Self::ReadsOnly => "reads-only",
        }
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

/// **Whether a read end rewritten to an indel gets back the base qualities the shift check
/// lowered** on the bases laid anew. **It does, since 2026-12-24** (owner): the lowered quality is
/// the shift check's doubt about a placement the read no longer has once the rule moves it.
/// `PVC_SHIFT_RESTORE=off` leaves them lowered, for a comparison run
/// ([`IndelReadEnds::restoring_lowered_qualities`] says what it does and why).
/// Read once a process.
///
/// # Panics
/// On a value that is neither `on` nor `off`: a mistyped switch must not run as the default.
#[must_use]
pub fn restores_lowered_qualities_from_environment() -> bool {
    static RESTORES: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *RESTORES.get_or_init(|| {
        let value = std::env::var("PVC_SHIFT_RESTORE").ok();
        restores_lowered_qualities_of(value.as_deref())
            .unwrap_or_else(|message| panic!("{message}"))
    })
}

/// What a value of `PVC_SHIFT_RESTORE` asks for, `None` for unset.
///
/// # Errors
/// A value that is neither `on` nor `off`.
fn restores_lowered_qualities_of(value: Option<&str>) -> Result<bool, String> {
    match value {
        None | Some("on") => Ok(true),
        Some("off") => Ok(false),
        Some(other) => Err(format!(
            "PVC_SHIFT_RESTORE={other} names no setting: on or off"
        )),
    }
}

/// **Which corrections of the left end's judgement are in force**: what
/// `PVC_INDEL_READ_END_LEFT` asks for. None by default, which is the rule as it was measured.
///
/// The rule judges a read's right end and its left end by mirror-image steps, with one
/// difference in the code: at a left end an indel is first slid right through the repeat it lies
/// in, to find where the read's bases stop following the reference. The rewrite then writes the
/// indel where other reads write it, at the repeat's start, as the right end does. Each
/// correction below is a place where the left end's judgement still spoke of the slid indel
/// (`doc/devel/reports/left_end_rewrites_2026-12-25.md`). Each is switched alone so that it can
/// be measured alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct LeftEndCorrections {
    /// A left end asks whether a deletion lies inside the stretch the walk covers
    /// ([`IndelReadEnds::walk_within`]) of the deletion as the rewrite writes it, as the right
    /// end does, and not of the deletion slid to the far end of its repeat. Without it, where
    /// the stretch ends inside a repeat, a right end is rewritten and the mirror-image left end
    /// is left as aligned.
    pub ground_where_written: bool,
    /// The fit of a left end lays the read's bases where the rewrite lays them: the indel
    /// after its anchor, and the bases between there and the slid place left where the aligner
    /// put them. Without it the fit lays those bases with the indel slid, one indel length
    /// off, where a substitution the sample carries inside the repeat is a base no read shows:
    /// the end does not fit and stays as aligned, and the mirror-image right end is rewritten
    /// and keeps the substitution. With it the same bases are also left out of "the end as
    /// aligned" when the readings are weighed, because both readings lay them alike.
    pub fit_where_written: bool,
}

impl LeftEndCorrections {
    /// What a value of `PVC_INDEL_READ_END_LEFT` asks for, `None` for unset.
    ///
    /// # Errors
    /// A value that names no setting: a mistyped switch must not run as the default.
    pub(crate) fn parse(value: Option<&str>) -> Result<Self, String> {
        match value {
            None | Some("off") => Ok(Self::default()),
            Some("ground") => Ok(Self {
                ground_where_written: true,
                fit_where_written: false,
            }),
            Some("fit") => Ok(Self {
                ground_where_written: false,
                fit_where_written: true,
            }),
            Some("ground+fit") => Ok(Self {
                ground_where_written: true,
                fit_where_written: true,
            }),
            Some(other) => Err(format!(
                "PVC_INDEL_READ_END_LEFT={other} names no setting: off, ground, fit or ground+fit"
            )),
        }
    }

    /// The corrections `PVC_INDEL_READ_END_LEFT` names. Read once a process.
    ///
    /// # Panics
    /// On a value that names no setting.
    #[must_use]
    pub fn from_environment() -> Self {
        static CORRECTIONS: std::sync::OnceLock<LeftEndCorrections> = std::sync::OnceLock::new();
        *CORRECTIONS.get_or_init(|| {
            let value = std::env::var("PVC_INDEL_READ_END_LEFT").ok();
            Self::parse(value.as_deref()).unwrap_or_else(|message| panic!("{message}"))
        })
    }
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
    /// The reads whose alignment writes this indel with a gap.
    writers: u32,
}

/// An indel a read end fits.
#[derive(Debug, Clone, Copy)]
struct Fit {
    /// The rewrite that gives the read this indel.
    outcome: Outcome,
    /// The first reference base after the indel, slid as far as the read takes it (left end).
    pivot: u32,
    /// Left end: the first reference position whose base the rewrite leaves where the aligner
    /// laid it. The mismatches of the end as aligned that the indel is asked to explain lie
    /// before it. The pivot, unless [`LeftEndCorrections::fit_where_written`] is in force:
    /// then the first base after the indel as written.
    explains_until: u32,
    /// The read stops inside the inserted bases.
    inside: bool,
    /// The sample carries the indel ([`IndelReadEnds::indel_is_carried`]).
    carried: bool,
}

impl Fit {
    fn anchor(&self) -> u32 {
        match self.outcome {
            Outcome::Deletion { anchor, .. } | Outcome::Insertion { anchor, .. } => anchor,
            Outcome::Clip { at } => at,
        }
    }
}

/// **Which of the indels an end fits it is read with, if one**: the only one; or, of several, the
/// only one the sample carries, when nothing the sample carries speaks for the end as aligned
/// (`as_aligned_carried`). `None` when the sample's reads do not tell the fits apart.
///
/// Two indels that both explain an end are two hypotheses about one read, and the sample's other
/// reads weigh them: an indel many reads write beside one a single read writes is the sample's
/// haplotype beside one read's alignment. At HG002 chr7:143,341,599 the sample carries a 3-base
/// deletion (29 reads write it) and, 28 bases on, a substitution on the same copies; one read
/// that ends there is aligned with a 4-base deletion instead, which explains its own last bases
/// without the substitution. An end that fits both is the 3-base deletion's
/// (`doc/devel/reports/day_2026-12-23_readend4.md`).
fn chosen_of(
    fits: u32,
    first: Fit,
    carried_fits: u32,
    the_carried: Option<Fit>,
    as_aligned_carried: bool,
) -> Option<Fit> {
    if fits == 1 {
        Some(first)
    } else if carried_fits == 1 && !as_aligned_carried {
        the_carried
    } else {
        None
    }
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
    /// Reads judged that carry a base whose quality the shift check lowered
    /// ([`PreparedRead::shift_lowered`]).
    pub reads_lowered: u64,
    /// Ends rewritten to an indel with such a base among the bases laid anew, and those bases.
    pub rewritten_lowered: LoweredCounts,
    /// Ends clipped with such a base among the bases clipped, and those bases.
    pub clipped_lowered: LoweredCounts,
}

/// **The bases of changed read ends whose quality the shift check had lowered**
/// ([`crate::read::shift_check`]): the check judged them against the alignment the read arrived
/// with, and the rule then changed that alignment under them.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct LoweredCounts {
    /// Read ends with one such base or more.
    pub ends: u64,
    /// The bases.
    pub bases: u64,
    /// Those that are the reference's base where the changed alignment lays them (none at a
    /// clipped end, whose bases lie nowhere).
    pub matching: u64,
    /// The Phred points the check had taken from the bases, summed: before less after.
    pub phred_taken: u64,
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
    /// The start of the last read handed on: no read is given a start before it.
    handed_on_start: u32,
    spare: Vec<Vec<u8>>,
    counts: RereadCounts,
    /// The first and last base the walk fed by this stream writes records for
    /// ([`walk_within`](Self::walk_within)); `None` for no bound.
    ground: Option<(u32, u32)>,
    /// Whether a rewritten end gets back the qualities the shift check lowered
    /// ([`restoring_lowered_qualities`](Self::restoring_lowered_qualities)).
    restores_lowered: bool,
    /// The corrections of the left end's judgement in force
    /// ([`correcting_left_ends`](Self::correcting_left_ends)).
    left: LeftEndCorrections,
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
            handed_on_start: 0,
            spare: Vec::new(),
            counts: RereadCounts::default(),
            ground: None,
            restores_lowered: false,
            left: LeftEndCorrections::default(),
        }
    }

    /// **The same rule, giving a rewritten end back the base qualities the shift check
    /// lowered**, or not (`on`). Off in a rule just built.
    ///
    /// The shift check ([`crate::read::shift_check`]) runs first, on the read as the aligner
    /// wrote it. Where part of the read fits the reference better moved along it, the check
    /// lowers the quality of each mismatch the move would remove: the quality becomes the
    /// chance that the base lies where the alignment says. That is a statement about that
    /// alignment. When this rule then rewrites the end to carry an indel, the bases from the
    /// indel to the read's end are laid somewhere else, on the evidence of another read that
    /// writes the indel, and the statement no longer describes them: most now match the
    /// reference, and the mismatch the check charged is gone. Left lowered, they are bases of a
    /// read that supports the indel's haplotype, trusted less than the sequencer read them.
    ///
    /// With this on, every base the rewrite lays anew (from the indel to the read's end, the
    /// inserted bases and a former soft clip included) takes back the quality it would carry
    /// without the check ([`PreparedRead::shift_lowered`]), before the end's substitutions are
    /// listed again. The read's other bases keep what the check gave them: they lie where the
    /// aligner put them.
    ///
    /// **A clipped end is given nothing back.** Its bases leave the alignment, and the walk
    /// reads a soft clip, where it reads one at all, laid straight on from the aligned end
    /// (`crate::locus_generation::pileup::clipped_snp_evidence`): that is the aligner's
    /// placement of those bases, the one the check judged.
    #[must_use]
    pub fn restoring_lowered_qualities(mut self, on: bool) -> Self {
        self.restores_lowered = on;
        self
    }

    /// **The same rule with these corrections of the left end's judgement**
    /// ([`LeftEndCorrections`]). None in a rule just built.
    #[must_use]
    pub fn correcting_left_ends(mut self, corrections: LeftEndCorrections) -> Self {
        self.left = corrections;
        self
    }

    /// Forget everything: a new region's stream starts afresh.
    pub fn reset(&mut self) {
        while let Some((_, event)) = self.events.pop_first() {
            self.recycle(event);
        }
        self.shown.clear();
        self.depth.clear();
        self.judged.clear();
        // What a deep pileup grew is given back, as the look-ahead's reset does.
        self.judged.shrink_to(JUDGED_KEPT);
        self.latest_start = 0;
        self.handed_on_start = 0;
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
                    // A zero-length operation is no indel (and would divide by zero where an
                    // insertion is slid through a repeat). An insertion with no aligned base
                    // before it or after it may be only part of a longer one: the read begins or
                    // ends inside it.
                    if let Some(bases) = bases
                        && (1..=MAX_EVENT_LEN).contains(&n)
                        && ref_pos > read.alignment_start
                        && ref_pos <= read.alignment_end
                    {
                        let key = (ref_pos - 1, 0, n, hash_of(bases));
                        if let Some(event) = self.events.get_mut(&key) {
                            event.writers += 1;
                        } else {
                            let mut inserted = self.spare.pop().unwrap_or_default();
                            inserted.extend_from_slice(bases);
                            self.events.insert(
                                key,
                                Event {
                                    inserted,
                                    writers: 1,
                                },
                            );
                        }
                    }
                    read_pos += n as usize;
                }
                CigarOp::Deletion(n) => {
                    if (1..=MAX_EVENT_LEN).contains(&n) && ref_pos > read.alignment_start {
                        self.events
                            .entry((ref_pos - 1, n, 0, 0))
                            .or_insert(Event {
                                inserted: Vec::new(),
                                writers: 0,
                            })
                            .writers += 1;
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
        self.judge(&mut read, reference);
        self.queue(read, original_start);
    }

    /// **Judge a read's two ends, rewriting its alignment in place.** Returns the stretch of the
    /// reference, 1-based and inclusive, over which the read is still laid as the aligner wrote
    /// it: every position (`(0, u32::MAX)`) when neither end changed; up to the indel or the
    /// new clip at a changed right end; from the first base after it at a changed left end. The
    /// look-ahead weighs the read by its bases in that stretch alone.
    pub fn judge<R: RawRefSeq + ?Sized>(
        &mut self,
        read: &mut PreparedRead,
        reference: &R,
    ) -> (u32, u32) {
        self.counts.reads += 1;
        self.counts.reads_lowered += u64::from(!read.shift_lowered.is_empty());
        if self.events.is_empty() {
            (0, u32::MAX)
        } else {
            self.reread(read, reference)
        }
    }

    /// Queue a judged read in start order; `original_start` is its start before it was judged.
    pub fn queue(&mut self, read: PreparedRead, original_start: u32) {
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
    /// `ended`, whatever is left. With more than [`MAX_WAITING_READS`] waiting, the oldest
    /// whatever may still come.
    pub fn pop(&mut self, ended: bool) -> Option<PreparedRead> {
        let front = self.judged.front()?;
        if ended
            || front.alignment_start.saturating_add(MAX_START_SHIFT) <= self.latest_start
            || self.judged.len() > MAX_WAITING_READS
        {
            self.handed_on_start = front.alignment_start;
            self.judged.pop_front()
        } else {
            None
        }
    }

    /// [`judge`](Self::judge) for a read with an indel written near it.
    fn reread<R: RawRefSeq + ?Sized>(
        &mut self,
        read: &mut PreparedRead,
        reference: &R,
    ) -> (u32, u32) {
        let mut as_aligned = (0, u32::MAX);
        let reach = MAX_START_SHIFT + MAX_EVENT_LEN + MAX_SLIDE + 2;
        let lowest = read.alignment_start.saturating_sub(END_REACH + reach);
        let nearby = self
            .events
            .range((lowest, 0, 0, 0)..=(read.alignment_end, u32::MAX, u32::MAX, u64::MAX))
            .next()
            .is_some();
        if !nearby || read.alignment_end < read.alignment_start {
            return as_aligned;
        }
        let origin = read.alignment_start.saturating_sub(reach).max(1);
        let span = |last: u32| u64::from(last - origin + 1);
        let contig = ContigId(read.chrom_id);
        // A window that runs past the contig's end is refused, and the refusal says where the
        // contig ends: the window is then taken up to its last base. Before 2026-12-23 narrower
        // windows were tried instead (128, 16 and 0 bases past the read), so within 602 bases of
        // a contig's end a right end was compared against too little reference to fit a deletion.
        let wanted = span(read.alignment_end.saturating_add(reach));
        let fetched = match reference.fetch_raw_into(
            contig,
            u64::from(origin),
            wanted,
            &mut self.reference,
        ) {
            Ok(()) => true,
            Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
                let available = (contig_length + 1).saturating_sub(u64::from(origin));
                available > 0
                    && available < wanted
                    && reference
                        .fetch_raw_into(contig, u64::from(origin), available, &mut self.reference)
                        .is_ok()
            }
            Err(_) => false,
        };
        if !fetched {
            return as_aligned;
        }
        self.reference_origin = origin;
        if let Some(outcome) = self.judge_right(read) {
            log_each(read, "right", outcome);
            if let Some(last_as_aligned) = self.apply_right(read, outcome) {
                as_aligned.1 = last_as_aligned;
            }
        }
        if let Some(outcome) = self.judge_left(read) {
            log_each(read, "left", outcome);
            if let Some(first_as_aligned) = self.apply_left(read, outcome) {
                as_aligned.0 = first_as_aligned;
            }
        }
        debug_assert!(
            as_aligned == (0, u32::MAX) || read.length().is_ok(),
            "a rewritten CIGAR keeps the length"
        );
        as_aligned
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

    /// The reads covering `position`, where the rule was told ([`note_depth`](Self::note_depth)).
    fn depth_at(&self, position: u32) -> Option<u32> {
        position
            .checked_sub(self.depth_origin)
            .and_then(|at| self.depth.get(at as usize).copied())
    }

    /// **Whether the sample carries the substitution to the read's base `read_at` at `position`,
    /// a position the read's alignment does not give that base**: the base laid with an indel, so
    /// shifted from where the aligner put it. The test of
    /// [`substitution_is_carried`](Self::substitution_is_carried); the read is left out of the
    /// witnesses when its own alignment shows the same substitution there. Never where the
    /// column's depth is not known, which is further than [`INTERIOR_MARGIN`] bases outside the
    /// read as aligned: there the witnesses have not all been seen.
    fn shifted_base_is_carried(&self, read: &PreparedRead, position: u32, read_at: usize) -> bool {
        let base = u32::from(base_index(read.seq[read_at]));
        let Some(&(all, interior)) = self.shown.get(&(position, base)) else {
            return false;
        };
        let own = is_interior(read, position) && read.differences.contains(&(position, base));
        let witnesses = interior.saturating_sub(u32::from(own));
        let Some(depth) = self.depth_at(position) else {
            return false;
        };
        if witnesses == 0 {
            return false;
        }
        let others = depth.saturating_sub(all - interior);
        column_calls_variant(f64::from(witnesses), f64::from(others.max(witnesses)))
    }

    /// **Whether the read's bases from `read_from` on, `len` of them, laid from `position` on,
    /// are each the reference's or a substitution the sample carries.** This is what "the end
    /// fits the indel" asks of the bases beyond the indel.
    ///
    /// Until 2026-12-23 it asked for the reference's base alone. A read end that carries an
    /// indel and, beyond it, a substitution of the same chromosome copy then did not fit its own
    /// indel, and was free to fit another: at HG06807 chr3:118,599,729 (a 1-base deletion and,
    /// four bases on, `C>A`, both on both copies) an end was rewritten to a 3-base deletion one
    /// other read wrote, which put the reference's `C` under its last base, and the substitution
    /// went from `1/1` to `0/1` (`doc/devel/reports/day_2026-12-22_readend3.md` §1.4).
    fn fits_from(&self, read: &PreparedRead, read_from: usize, len: usize, position: i64) -> bool {
        position >= 1
            && (0..len).all(|j| {
                let at = position + j as i64;
                same_base(read.seq[read_from + j], self.ref_at(at))
                    || u32::try_from(at)
                        .is_ok_and(|at| self.shifted_base_is_carried(read, at, read_from + j))
            })
    }

    /// **How many bases the indel written after `anchor` can be moved right through the repeat
    /// it lies in**, `most` at most: a deletion of `deleted` bases moves one base on while the
    /// base it would take in equals the base it would give back; an insertion (`deleted` 0)
    /// while the next reference base is the inserted base it rotates past. Every such place is
    /// the same haplotype.
    fn slide_through_repeat(&self, anchor: u32, deleted: u32, inserted: &[u8], most: u32) -> u32 {
        let mut slide = 0u32;
        while slide < most {
            let next = i64::from(anchor + slide + 1);
            let repeats = if deleted > 0 {
                same_base(self.ref_at(next), self.ref_at(next + i64::from(deleted)))
            } else if inserted.is_empty() {
                false
            } else {
                same_base(self.ref_at(next), inserted[slide as usize % inserted.len()])
            };
            if !repeats {
                break;
            }
            slide += 1;
        }
        slide
    }

    /// **Whether the sample carries an indel `writers` reads write**, by the one-column test the
    /// substitutions are judged by ([`column_calls_variant`]), on the depth at `near` — the
    /// indel's anchor, or the read's nearest aligned base when the anchor lies outside the read.
    ///
    /// The depth counts every read there, also those that end too close to the indel to write
    /// it, so the test asks more of an indel than of a substitution; it is used only to tell an
    /// indel one or two reads write in a deep column from one the sample shows throughout.
    fn indel_is_carried(&self, read: &PreparedRead, writers: u32, near: u32) -> bool {
        let near = near.clamp(
            read.alignment_start,
            read.alignment_end.max(read.alignment_start),
        );
        let depth = self.depth_at(near).unwrap_or(0).max(writers);
        column_calls_variant(f64::from(writers), f64::from(depth))
    }

    /// The substitutions a rewritten end keeps beyond its indel, for the read's list of
    /// differences: the aligned bases from `from` on, `len` of them starting at the read's base
    /// `read_from`, that differ from the reference at base quality [`MIN_COUNTED_QUALITY`] or
    /// more.
    fn differences_of(
        &self,
        read: &PreparedRead,
        read_from: usize,
        len: usize,
        from: u32,
    ) -> impl Iterator<Item = (u32, u32)> {
        (0..len).filter_map(move |j| {
            let position = from + j as u32;
            let base = base_index(*read.seq.get(read_from + j)?);
            let reference = base_index(self.ref_at(i64::from(position)));
            let counted =
                read.bq_baq.get(read_from + j).copied().unwrap_or(0) >= MIN_COUNTED_QUALITY;
            (counted && base < 4 && reference < 4 && base != reference)
                .then_some((position, u32::from(base)))
        })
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
        // A soft clip that equals the reference where it would lie, laid straight on, shows
        // nothing an indel could explain: the end matches the reference, as one without a clip.
        // Inside a run of one base such a clip fits with the indel and without it.
        let clip_from = bases - trail as usize;
        let clip_differs = (0..trail).any(|j| {
            let position = i64::from(last) + 1 + i64::from(j);
            !same_base(read.seq[clip_from + j as usize], self.ref_at(position))
        });
        if !clip_differs && last_mismatch.is_none() {
            return None;
        }
        // An indel written further back than the reach is tried when, slid right through the
        // repeat it lies in, it comes within reach: a deletion in a run of 70 `A` is written at
        // the run's start, 70 bases before a read that ends just past the run. The fit below
        // needs no slide: it lays every base of the read from the written place on.
        let within_reach = last.saturating_sub(END_REACH);
        let lowest = run_start.max(within_reach.saturating_sub(MAX_SLIDE));
        let mut fits = 0u32;
        let mut first: Option<Fit> = None;
        let mut carried_fits = 0u32;
        let mut the_carried: Option<Fit> = None;
        let mut longest_fit = 0u32;
        for (&(anchor, deleted, inserted_len, _), event) in self
            .events
            .range((lowest, 0, 0, 0)..=(last, u32::MAX, u32::MAX, u64::MAX))
        {
            if deleted > 0 && !self.deletion_is_the_walks(anchor, anchor + deleted) {
                continue;
            }
            if anchor < within_reach {
                let needed = within_reach - anchor;
                if self.slide_through_repeat(anchor, deleted, &event.inserted, needed) < needed {
                    continue;
                }
            }
            let tail_from = read_at(anchor) + 1;
            let tail = &read.seq[tail_from..];
            if tail.is_empty() || (!clip_differs && last_mismatch.is_none_or(|p| p <= anchor)) {
                continue;
            }
            let after = i64::from(anchor) + 1;
            let (fit, inside) = if deleted > 0 {
                let fit = self.fits_from(read, tail_from, tail.len(), after + i64::from(deleted));
                (fit, false)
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
                let rest_from = tail_from + inserted_len as usize;
                (
                    same && self.fits_from(read, rest_from, rest.len(), after),
                    false,
                )
            };
            if !fit {
                continue;
            }
            let outcome = if deleted > 0 {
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
            };
            let fit = Fit {
                outcome,
                pivot: anchor + 1 + deleted,
                explains_until: anchor + 1 + deleted,
                inside,
                carried: self.indel_is_carried(read, event.writers, anchor),
            };
            fits += 1;
            longest_fit = longest_fit.max(deleted.max(inserted_len));
            if first.is_none() {
                first = Some(fit);
            }
            if fit.carried {
                carried_fits += 1;
                the_carried = Some(fit);
            }
        }
        // Events are visited in position order, so the first fit is the leftmost.
        let first = first?;
        let anchor = first.anchor();
        // The end as aligned, from the leftmost indel it fits on: its substitutions, and its
        // soft clip laid straight on.
        let mut substitutions = (anchor + 1..=last)
            .filter(|&p| !same_base(read.seq[read_at(p)], self.ref_at(i64::from(p))))
            .map(|p| self.substitution_is_carried(read, p, read_at(p)));
        let clip_carried =
            self.clip_shows_carried_substitutions(read, last + 1, bases - trail as usize, trail);
        let any_carried = substitutions.clone().any(|carried| carried) || clip_carried;
        let all_carried =
            any_carried && substitutions.all(|carried| carried) && (trail == 0 || clip_carried);
        log_why(
            read,
            "right",
            first,
            fits,
            carried_fits,
            any_carried,
            all_carried,
        );
        if all_carried && carried_fits == 0 && witnesses_are_no_cut_ends_of(longest_fit) {
            // The sample's own substitutions explain the end, and no indel it fits is one the
            // sample carries: it is what the aligner wrote.
            return None;
        }
        match chosen_of(fits, first, carried_fits, the_carried, any_carried) {
            Some(fit) if !fit.inside && !any_carried => Some(fit.outcome),
            // An end already clipped there stays as it is.
            _ => (anchor < last).then_some(Outcome::Clip { at: anchor }),
        }
    }

    /// Rewrite the right end. The last base the read keeps as the aligner laid it; `None` when
    /// nothing was changed.
    fn apply_right(&mut self, read: &mut PreparedRead, outcome: Outcome) -> Option<u32> {
        let (run_at, trail) = last_run(&read.cigar)?;
        let run = aligned_len(&read.cigar[run_at])?;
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
        let before = as_it_was(read);
        read.cigar.splice(
            run_at..after_run,
            std::iter::once(CigarOp::Match(anchor - run_start + 1))
                .chain(middle.into_iter().flatten()),
        );
        read.alignment_end = end;
        read.differences.retain(|&(at, _)| at <= anchor);
        // The bases laid anew or clipped: every base of the read after the anchor's.
        let after_anchor = (run - (anchor - run_start + 1) + trail) as usize;
        let changed_from = read.seq.len().saturating_sub(after_anchor);
        self.note_lowered(read, changed_from..read.seq.len(), outcome, "right", before);
        // A rewritten end can keep a substitution the sample carries beyond the indel.
        let kept = match outcome {
            Outcome::Deletion { anchor, len, .. } => Some(anchor + len + 1),
            Outcome::Insertion { anchor, .. } => Some(anchor + 1),
            Outcome::Clip { .. } => None,
        };
        if let Some(from) = kept.filter(|&from| from <= end) {
            let len = (end - from + 1) as usize;
            if let Some(read_from) = read.seq.len().checked_sub(len) {
                let mut differences = std::mem::take(&mut read.differences);
                differences.extend(self.differences_of(read, read_from, len, from));
                read.differences = differences;
            }
        }
        self.count(outcome);
        Some(anchor)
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
        // As at the right end: a clip that equals the reference where it would lie shows nothing.
        // A clip that would begin before the contig's first base does not equal it.
        let clip_differs = lead > 0
            && (first <= lead
                || (0..lead).any(|j| {
                    let position = i64::from(first - lead + j);
                    !same_base(read.seq[j as usize], self.ref_at(position))
                }));
        if !clip_differs && first_mismatch.is_none() {
            return None;
        }
        let lowest = first.saturating_sub(MAX_EVENT_LEN + MAX_SLIDE + 1);
        let mut fits = 0u32;
        let mut found: Option<Fit> = None;
        let mut carried_fits = 0u32;
        let mut the_carried: Option<Fit> = None;
        let mut longest_fit = 0u32;
        let mut rightmost_pivot = 0u32;
        let mut rightmost_explained = 0u32;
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
            let slide = self.slide_through_repeat(
                anchor,
                deleted,
                &event.inserted,
                MAX_SLIDE.min(run_end - written_pivot),
            );
            let pivot = written_pivot + slide;
            if pivot < first || (lead == 0 && pivot == first) {
                continue;
            }
            // The rewrite writes the deletion after `anchor`, wherever the slide took it
            // (`apply_left`), and that is the deletion the walk would cut at the edge of its
            // ground. Without the correction the slid deletion is asked about, as when the left
            // end wrote it slid.
            let last_deleted = if self.left.ground_where_written {
                anchor + deleted
            } else {
                anchor + slide + deleted
            };
            if deleted > 0 && !self.deletion_is_the_walks(anchor, last_deleted) {
                continue;
            }
            let head = &read.seq[..read_at(pivot)];
            // The read's bases that lie before the indel where other reads write it, at
            // `anchor`: the slide only finds where the read's bases stop following the
            // reference, it does not say where the indel is.
            let before_written = head.len().saturating_sub(slide as usize);
            // A read with no more bases than the insertion's before the written anchor begins
            // inside the inserted bases (below).
            let begins_inside = deleted == 0 && before_written <= inserted_len as usize;
            // **The fit laid as the rewrite lays it** (`LeftEndCorrections::fit_where_written`).
            // The rewrite writes the indel after `anchor` and leaves the `slide` bases between
            // there and the pivot where the aligner put them (`apply_left`). In a repeat those
            // bases equal the reference at both places, so the two layouts differ only for a
            // base that is not the reference's. Not for a read that begins inside the
            // inserted bases, whose insertion is not written at the anchor.
            let as_written = self.left.fit_where_written && !begins_inside;
            let explains_until = if as_written { written_pivot } else { pivot };
            if !clip_differs && first_mismatch.is_none_or(|p| p >= explains_until) {
                continue;
            }
            let slid_anchor = i64::from(anchor + slide);
            // Whether the read's first `len` bases, laid to end at `last` (1-based, inclusive),
            // are each the reference's or a substitution the sample carries.
            let fits_until =
                |len: usize, last: i64| self.fits_from(read, 0, len, last + 1 - len as i64);
            let inserted_at =
                |m: usize| event.inserted[(m + slide as usize) % inserted_len as usize];
            // Laid as the rewrite lays them: `before` bases to end at the anchor, and the last
            // `slide` bases of the head from `resumes` on, where the aligner put them.
            let fits_as_written = |before: usize, resumes: u32| {
                fits_until(before, i64::from(anchor))
                    && self.fits_from(
                        read,
                        head.len() - slide as usize,
                        slide as usize,
                        i64::from(resumes),
                    )
            };
            let fit = if as_written && deleted > 0 {
                before_written > 0 && fits_as_written(before_written, written_pivot)
            } else if as_written {
                // The read's bases next to the anchor are the inserted bases as other reads
                // write them, not turned by the slide.
                let before = before_written - inserted_len as usize;
                head[before..before_written]
                    .iter()
                    .zip(&event.inserted)
                    .all(|(&a, &b)| same_base(a, b))
                    && fits_as_written(before, written_pivot)
            } else if deleted > 0 {
                // A read with no base before the written anchor reads as the reference from
                // its first base on: it does not show the deletion.
                before_written > 0 && fits_until(head.len(), slid_anchor)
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
                same && fits_until(rest.len(), slid_anchor)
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
            let inside = begins_inside && head.len() < 2 * inserted_len as usize;
            if !fit || (begins_inside && before_written == 0) || (inside && first == anchor + 1) {
                // No fit; or no base of the insertion in the read; or a read already clipped
                // where the insertion is written, which the walk takes as a partial read of it.
                continue;
            }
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
            let fit = Fit {
                outcome,
                pivot,
                explains_until,
                inside,
                carried: self.indel_is_carried(read, event.writers, anchor),
            };
            fits += 1;
            longest_fit = longest_fit.max(deleted.max(inserted_len));
            rightmost_pivot = rightmost_pivot.max(pivot);
            rightmost_explained = rightmost_explained.max(explains_until);
            if found.is_none() {
                found = Some(fit);
            }
            if fit.carried {
                carried_fits += 1;
                the_carried = Some(fit);
            }
        }
        let found = found?;
        // The end as aligned, up to the rightmost indel it fits: its substitutions, and its soft
        // clip laid straight on. Up to the bases a rewrite would leave in place: the pivot, or
        // under `fit_where_written` the first base after the indel as written.
        let clip_carried =
            first > lead && self.clip_shows_carried_substitutions(read, first - lead, 0, lead);
        let mut first_carried: Option<u32> = None;
        let mut every_carried = true;
        for p in first..rightmost_explained {
            if same_base(read.seq[read_at(p)], self.ref_at(i64::from(p))) {
                continue;
            }
            if self.substitution_is_carried(read, p, read_at(p)) {
                first_carried.get_or_insert(p);
            } else {
                every_carried = false;
            }
        }
        let any_carried_before =
            |pivot: u32| clip_carried || first_carried.is_some_and(|p| p < pivot);
        let any_carried = any_carried_before(rightmost_explained);
        let all_carried = any_carried && every_carried && (lead == 0 || clip_carried);
        log_why(
            read,
            "left",
            found,
            fits,
            carried_fits,
            any_carried,
            all_carried,
        );
        if all_carried && carried_fits == 0 && witnesses_are_no_cut_ends_of(longest_fit) {
            // The sample's own substitutions explain the end, and no indel it fits is one the
            // sample carries: it is what the aligner wrote.
            return None;
        }
        let chosen = chosen_of(fits, found, carried_fits, the_carried, any_carried);
        let clip_at = match chosen {
            // Clipped at the pivot furthest right, so that no fitting indel's bases are kept.
            None => rightmost_pivot,
            Some(fit) if any_carried_before(fit.explains_until) => fit.pivot,
            // Clipped where the insertion is written: the read's bases from there on are the
            // reference's, and those before are the end of the inserted bases.
            Some(Fit {
                inside: true,
                outcome: Outcome::Insertion { anchor, .. },
                ..
            }) => anchor + 1,
            Some(fit) => return Some(fit.outcome),
        };
        // An end already clipped there stays as it is.
        (clip_at != first).then_some(Outcome::Clip { at: clip_at })
    }

    /// Rewrite the left end. The first base the read keeps as the aligner laid it; `None` when
    /// nothing was changed.
    fn apply_left(&mut self, read: &mut PreparedRead, outcome: Outcome) -> Option<u32> {
        let (run_at, lead) = first_run(&read.cigar)?;
        let run = aligned_len(&read.cigar[run_at])?;
        let first = read.alignment_start;
        let (ops, start, pivot) = match outcome {
            Outcome::Deletion { anchor, len, slide } => {
                let pivot = anchor + slide + len + 1;
                let head = lead + (pivot - first);
                let rest = run - (pivot - first);
                let start = (anchor + slide + 1).checked_sub(head).filter(|&s| s >= 1)?;
                // Written where other reads write it: the read reaches the anchor
                // (`judge_left`).
                let before = (anchor + 1).checked_sub(start).filter(|&b| b >= 1)?;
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
                let start = (anchor + slide + 1)
                    .checked_sub(head - len)
                    .filter(|&s| s >= 1)?;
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
                    return None;
                };
                if head == 0 || rest == 0 {
                    return None;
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
        if start < self.handed_on_start {
            // Only past [`MAX_WAITING_READS`]: a read that starts later has been handed on
            // already, and the reads go to the walk in start order.
            return None;
        }
        let from = run_at - usize::from(lead > 0);
        let before = as_it_was(read);
        read.cigar.splice(from..=run_at, ops.into_iter().flatten());
        read.alignment_start = start;
        read.differences.retain(|&(at, _)| at >= pivot);
        // The bases laid anew or clipped: every base of the read before the pivot's. A pivot
        // before the read's first aligned base (a clip laid back) leaves fewer than the lead.
        let changed_until = (lead + pivot).saturating_sub(first) as usize;
        self.note_lowered(read, 0..changed_until, outcome, "left", before);
        // A rewritten end can keep a substitution the sample carries before the indel: the bases
        // laid anew are those before the gap and those from it to the pivot.
        if let [
            Some(CigarOp::Match(before)),
            Some(gap),
            Some(CigarOp::Match(_)),
        ] = ops
        {
            let (read_gap, reference_gap) = match gap {
                CigarOp::Insertion(len) => (len, 0),
                CigarOp::Deletion(len) => (0, len),
                _ => (0, 0),
            };
            let resumes = start + before + reference_gap;
            let mut differences: Vec<(u32, u32)> = self
                .differences_of(read, 0, before as usize, start)
                .chain(self.differences_of(
                    read,
                    (before + read_gap) as usize,
                    pivot.saturating_sub(resumes) as usize,
                    resumes,
                ))
                .collect();
            if !differences.is_empty() {
                differences.append(&mut read.differences);
                read.differences = differences;
            }
        }
        self.count(outcome);
        Some(pivot)
    }

    /// **Count the bases of an end just changed whose quality the shift check had lowered**:
    /// `changed` is the read's bases the change laid anew or clipped, as indices into its
    /// sequence. With `PVC_INDEL_READ_END_LOG` set, one line for each such end. **At a rewritten
    /// end, under [`restoring_lowered_qualities`](Self::restoring_lowered_qualities), those
    /// bases take back the quality they had**, and are no longer listed as lowered.
    fn note_lowered(
        &mut self,
        read: &mut PreparedRead,
        changed: std::ops::Range<usize>,
        outcome: Outcome,
        end: &str,
        before: Option<(u32, Vec<CigarOp>)>,
    ) {
        let within = |at: u32| changed.contains(&(at as usize));
        if !read.shift_lowered.iter().any(|&(at, _)| within(at)) {
            return;
        }
        let clipped = matches!(outcome, Outcome::Clip { .. });
        let restores = self.restores_lowered && !clipped;
        let mut counts = LoweredCounts {
            ends: 1,
            ..LoweredCounts::default()
        };
        let mut bases = String::new();
        for &(at, quality_before) in read.shift_lowered.iter().filter(|&&(at, _)| within(at)) {
            let at = at as usize;
            let lowered_to = read.bq_baq.get(at).copied().unwrap_or(0);
            let position = reference_position_of(read, at);
            let reference = position.map_or(0, |position| self.ref_at(i64::from(position)));
            counts.bases += 1;
            counts.matching += u64::from(same_base(read.seq[at], reference));
            counts.phred_taken += u64::from(quality_before.saturating_sub(lowered_to));
            if before.is_some() {
                use std::fmt::Write as _;
                let _ = write!(
                    bases,
                    " base {at} at {} read {} reference {} quality {lowered_to} was {quality_before};",
                    position.map_or_else(|| "-".to_owned(), |position| position.to_string()),
                    char::from(read.seq[at]),
                    if reference == 0 {
                        '-'
                    } else {
                        char::from(reference.to_ascii_uppercase())
                    },
                );
            }
        }
        let total = if clipped {
            &mut self.counts.clipped_lowered
        } else {
            &mut self.counts.rewritten_lowered
        };
        total.ends += counts.ends;
        total.bases += counts.bases;
        total.matching += counts.matching;
        total.phred_taken += counts.phred_taken;
        if let Some((start, cigar)) = before {
            log_lowered(read, end, outcome, start, &cigar, &bases);
        }
        if restores {
            let PreparedRead {
                shift_lowered,
                bq_baq,
                ..
            } = read;
            shift_lowered.retain(|&(at, quality_before)| {
                let at = at as usize;
                if !changed.contains(&at) {
                    return true;
                }
                if let Some(quality) = bq_baq.get_mut(at) {
                    *quality = quality_before;
                }
                false
            });
        }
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
            let (rewritten, clipped) = (self.counts.rewritten_lowered, self.counts.clipped_lowered);
            if self.counts.reads_lowered > 0 {
                eprintln!(
                    "indel read ends, shift check: {} reads judged carry a lowered quality; \
                     {} rewritten ends hold {} lowered bases ({} match the reference as rewritten, \
                     {} Phred taken); {} clipped ends hold {} ({} Phred taken)",
                    self.counts.reads_lowered,
                    rewritten.ends,
                    rewritten.bases,
                    rewritten.matching,
                    rewritten.phred_taken,
                    clipped.ends,
                    clipped.bases,
                    clipped.phred_taken
                );
            }
        }
    }
}

/// The read's start and CIGAR before an end is changed, for the log's line: only when the log is
/// asked for and the read carries a quality the shift check lowered.
fn as_it_was(read: &PreparedRead) -> Option<(u32, Vec<CigarOp>)> {
    (!read.shift_lowered.is_empty() && logs_lowered())
        .then(|| (read.alignment_start, read.cigar.clone()))
}

fn logs_lowered() -> bool {
    static LOGS: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *LOGS.get_or_init(|| std::env::var_os("PVC_INDEL_READ_END_LOG").is_some())
}

/// With `PVC_INDEL_READ_END_LOG` set, one line per changed read end that holds a base whose
/// quality the shift check lowered: the read as it was, as it is, and those bases.
// A measurement's diagnostic, printed only when asked for by name.
#[allow(clippy::print_stderr)]
fn log_lowered(
    read: &PreparedRead,
    end: &str,
    outcome: Outcome,
    start_before: u32,
    cigar_before: &[CigarOp],
    bases: &str,
) {
    eprintln!(
        "indel read end lowered\t{}\t{}\t{end}\t{outcome:?}\twas {start_before} {cigar_before:?}\tis {} {:?}\t{}{bases}",
        read.qname,
        read.chrom_id,
        read.alignment_start,
        read.cigar,
        if read.is_reverse_strand {
            "reverse"
        } else {
            "forward"
        },
    );
}

/// The 1-based reference position the read's base `at` is aligned to; `None` for a base that is
/// inserted, clipped or past the read.
fn reference_position_of(read: &PreparedRead, at: usize) -> Option<u32> {
    let mut position = read.alignment_start;
    let mut read_at = 0usize;
    for op in &read.cigar {
        match *op {
            CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n) => {
                if at < read_at + n as usize {
                    return Some(position + (at - read_at) as u32);
                }
                position += n;
                read_at += n as usize;
            }
            CigarOp::Insertion(n) | CigarOp::SoftClip(n) => {
                if at < read_at + n as usize {
                    return None;
                }
                read_at += n as usize;
            }
            CigarOp::Deletion(n) | CigarOp::Skip(n) => position += n,
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
    }
    None
}

/// With `PVC_INDEL_READ_END_LOG=each`, one line per changed read end, as it was before the
/// change.
// A measurement's diagnostic, printed only when asked for by name.
#[allow(clippy::print_stderr)]
fn log_each(read: &PreparedRead, end: &str, outcome: Outcome) {
    if logs_each() {
        eprintln!(
            "indel read end\t{}\t{}\t{}\t{}\t{end}\t{outcome:?}\t{:?}",
            read.qname, read.chrom_id, read.alignment_start, read.alignment_end, read.cigar
        );
    }
}

/// **Whether a read that shows a substitution [`INTERIOR_MARGIN`] bases from its end cannot be
/// the cut end of an indel of `len` bases**: only for an indel shorter than that margin.
///
/// bwa-mem writes a gap of `len` bases when the read goes on for more than about `len` bases
/// past it (a gap costs 6 and 1 a base, a matching base earns 1, and leaving the end out of the
/// alignment costs 5). So past a 24-base insertion a read that ends 22 bases on is still laid
/// without the gap, and shows the inserted bases as substitutions 20 bases from its end: it
/// looks like a witness of those substitutions and is a cut end of the insertion. Where the
/// witnesses can be such ends they do not say that the sample carries the substitution apart
/// from the indel, and an end is not left as aligned on their word. Measured on five
/// chromosomes at 30x before this was asked: a 22-base and a 24-base insertion and a 32-base
/// deletion were lost, each read as substitutions
/// (`doc/devel/reports/day_2026-12-23_readend4.md`).
fn witnesses_are_no_cut_ends_of(len: u32) -> bool {
    len < INTERIOR_MARGIN
}

/// With `PVC_INDEL_READ_END_LOG=each`, one line per read end that fits an indel: what was
/// weighed.
// A measurement's diagnostic, printed only when asked for by name.
#[allow(clippy::print_stderr)]
fn log_why(
    read: &PreparedRead,
    end: &str,
    first: Fit,
    fits: u32,
    carried_fits: u32,
    any_carried: bool,
    all_carried: bool,
) {
    if logs_each() {
        eprintln!(
            "indel read end fits\t{}\t{}\t{}\t{}\t{end}\t{first:?}\tfits={fits}\tcarried_fits={carried_fits}\tsubstitution_carried={any_carried}\tall_carried={all_carried}",
            read.qname, read.chrom_id, read.alignment_start, read.alignment_end
        );
    }
}

fn logs_each() -> bool {
    static EACH: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *EACH.get_or_init(|| std::env::var("PVC_INDEL_READ_END_LOG").is_ok_and(|value| value == "each"))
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
            shift_lowered: Vec::new(),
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
        reads: Vec<PreparedRead>,
        ground: Option<(u64, u64)>,
    ) -> Vec<PreparedRead> {
        judged_restoring(contig, reads, ground, false)
    }

    /// [`judged_on`], the rule giving rewritten ends back the qualities the shift check
    /// lowered (`restores`) or not.
    fn judged_restoring(
        contig: Vec<u8>,
        reads: Vec<PreparedRead>,
        ground: Option<(u64, u64)>,
        restores: bool,
    ) -> Vec<PreparedRead> {
        judged_under(
            contig,
            reads,
            ground,
            restores,
            LeftEndCorrections::default(),
        )
    }

    /// [`judged_on`] with corrections of the left end's judgement in force.
    fn judged_correcting(
        contig: Vec<u8>,
        reads: Vec<PreparedRead>,
        ground: Option<(u64, u64)>,
        corrections: LeftEndCorrections,
    ) -> Vec<PreparedRead> {
        judged_under(contig, reads, ground, false, corrections)
    }

    fn judged_under(
        contig: Vec<u8>,
        mut reads: Vec<PreparedRead>,
        ground: Option<(u64, u64)>,
        restores: bool,
        corrections: LeftEndCorrections,
    ) -> Vec<PreparedRead> {
        reads.sort_by_key(|r| r.alignment_start);
        let reference = InMemoryRefSeq::from_contigs(vec![contig]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL)
            .with_read_ends(true)
            .with_restored_qualities(restores)
            .with_left_end_corrections(corrections);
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

    /// A read's base the shift check lowered: the quality in force is `lowered_to`, and the
    /// read remembers the 30 it was.
    fn lowered(read: &mut PreparedRead, at: usize, lowered_to: u8) {
        read.shift_lowered.push((at as u32, read.bq_baq[at]));
        read.shift_lowered.sort_unstable();
        read.bq_baq[at] = lowered_to;
    }

    /// The two cut ends of [`cut_ends_are_rewritten_to_the_deletion_one_read_writes`], each with
    /// two bases the shift check lowered to quality 3: one among the three bases the rewrite
    /// lays anew, one in the part of the read the rewrite leaves where it was.
    fn cut_ends_with_lowered_bases() -> Vec<PreparedRead> {
        // Right end: 93 bases; the rewrite lays its last three (90, 91, 92) anew.
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let mut right = read("right", 60, vec![CigarOp::Match(93)], seq);
        lowered(&mut right, 40, 3);
        lowered(&mut right, 91, 3);
        // Left end: 103 bases; the rewrite lays its first three (0, 1, 2) anew.
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        let mut left = read("left", 148, vec![CigarOp::Match(103)], seq);
        lowered(&mut left, 1, 3);
        lowered(&mut left, 60, 3);
        vec![gapped("gapped", 100, 200), right, left]
    }

    /// **A rewritten end takes back the qualities the shift check lowered, on the bases laid
    /// anew and on no other.** The check lowered them because the end fitted the reference
    /// better moved along it; the rewrite has moved it, and the bases now match the reference
    /// where they lie. The base the check lowered in the part of the read the rewrite did not
    /// touch stays lowered, and stays listed.
    #[test]
    fn a_rewritten_end_takes_back_the_qualities_the_shift_check_lowered() {
        let out = judged_restoring(bases(), cut_ends_with_lowered_bases(), None, true);
        let right = named(&out, "right");
        assert_eq!(right.cigar.len(), 3, "rewritten");
        assert_eq!(right.bq_baq[91], 30, "laid anew: as the sequencer read it");
        assert_eq!(
            right.bq_baq[40], 3,
            "where the aligner put it: as the check left it"
        );
        assert_eq!(right.shift_lowered, vec![(40, 30)]);
        let left = named(&out, "left");
        assert_eq!(left.cigar.len(), 3, "rewritten");
        assert_eq!(left.bq_baq[1], 30, "laid anew: as the sequencer read it");
        assert_eq!(
            left.bq_baq[60], 3,
            "where the aligner put it: as the check left it"
        );
        assert_eq!(left.shift_lowered, vec![(60, 30)]);
        assert!(
            right
                .bq_baq
                .iter()
                .filter(|&&quality| quality != 30)
                .count()
                == 1
                && left.bq_baq.iter().filter(|&&quality| quality != 30).count() == 1,
            "no other base is touched"
        );
    }

    /// **Without the switch nothing is given back**: the rule as it stood. The ends are
    /// rewritten and their bases keep the lowered qualities.
    #[test]
    fn without_the_switch_a_rewritten_end_keeps_the_lowered_qualities() {
        let out = judged_restoring(bases(), cut_ends_with_lowered_bases(), None, false);
        let right = named(&out, "right");
        assert_eq!(right.cigar.len(), 3, "rewritten");
        assert_eq!((right.bq_baq[91], right.bq_baq[40]), (3, 3));
        assert_eq!(right.shift_lowered, vec![(40, 30), (91, 30)]);
        let left = named(&out, "left");
        assert_eq!(left.cigar.len(), 3, "rewritten");
        assert_eq!((left.bq_baq[1], left.bq_baq[60]), (3, 3));
        assert_eq!(left.shift_lowered, vec![(1, 30), (60, 30)]);
    }

    /// **The rule counts the lowered bases it lays anew, switch or no switch**: two ends, one
    /// base each, both the reference's base as rewritten, 27 Phred points taken from each.
    #[test]
    fn the_lowered_bases_of_rewritten_ends_are_counted() {
        for restores in [false, true] {
            let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
            let mut ends = IndelReadEnds::new().restoring_lowered_qualities(restores);
            let mut reads = cut_ends_with_lowered_bases();
            reads.sort_by_key(|r| r.alignment_start);
            for read in &reads {
                ends.observe(read, &[]);
            }
            for mut read in reads {
                ends.judge(&mut read, &reference);
            }
            let counts = ends.counts();
            assert_eq!(counts.rewritten, 2);
            assert_eq!(counts.reads_lowered, 2);
            assert_eq!(
                counts.rewritten_lowered,
                LoweredCounts {
                    ends: 2,
                    bases: 2,
                    matching: 2,
                    phred_taken: 54,
                },
                "restores: {restores}"
            );
            assert_eq!(counts.clipped_lowered, LoweredCounts::default());
        }
    }

    /// **A clipped end is given nothing back.** The end of
    /// [`an_end_that_fits_a_snp_and_an_indel_the_sample_both_carries_is_clipped`], its last base
    /// lowered by the shift check: the rule clips that base, which then lies nowhere, and a soft
    /// clip is read, where it is read, laid straight on, as the aligner placed it and the check
    /// judged it. The quality stays as the check left it, with the switch on.
    #[test]
    fn a_clipped_end_keeps_the_lowered_qualities() {
        let mut seq = stretch(60, ANCHOR);
        seq.push(bases()[ANCHOR as usize + 1]);
        let mut cut = read("cut", 60, vec![CigarOp::Match(91)], seq);
        lowered(&mut cut, 90, 12);
        let snp = |name: &str, from: u32| {
            let mut seq = stretch(from, from + 99);
            seq[(ANCHOR + 1 - from) as usize] = bases()[ANCHOR as usize + 1];
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let out = judged_restoring(
            bases(),
            vec![
                gapped("gapped", 100, 200),
                gapped("gapped2", 95, 205),
                cut,
                snp("snp1", 90),
                snp("snp2", 110),
            ],
            None,
            true,
        );
        let clipped = named(&out, "cut");
        assert_eq!(
            clipped.cigar,
            vec![CigarOp::Match(90), CigarOp::SoftClip(1)]
        );
        assert_eq!(clipped.bq_baq[90], 12);
        assert_eq!(clipped.shift_lowered, vec![(90, 30)]);
    }

    /// `PVC_SHIFT_RESTORE`: on unless `off`, and a value that is neither is refused.
    #[test]
    fn the_restore_switch_is_on_unless_off() {
        assert_eq!(restores_lowered_qualities_of(None), Ok(true));
        assert_eq!(restores_lowered_qualities_of(Some("off")), Ok(false));
        assert_eq!(restores_lowered_qualities_of(Some("on")), Ok(true));
        let refused = restores_lowered_qualities_of(Some("yes")).expect_err("not a setting");
        assert!(refused.contains("PVC_SHIFT_RESTORE=yes"), "{refused}");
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
    /// with the `C` beyond it in place, so the sample carries a `G>T` SNP there. Two reads write
    /// the deletion, in a column of five: the sample carries that too. The end is soft-clipped
    /// at the deletion and counts for neither.
    #[test]
    fn an_end_that_fits_a_snp_and_an_indel_the_sample_both_carries_is_clipped() {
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
            gapped("gapped2", 95, 205),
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

    /// A contig holding a stretch of the genome between two unstructured flanks of 200 bases:
    /// the genome's base `first` is the contig's base 201.
    fn around(real: &[u8]) -> Vec<u8> {
        let flanks = bases();
        [&flanks[..200], real, &flanks[200..]].concat()
    }

    /// 1-based inclusive stretch of `sequence`.
    fn piece(sequence: &[u8], from: u32, to: u32) -> Vec<u8> {
        sequence[(from - 1) as usize..to as usize].to_vec()
    }

    /// **An end the sample's own SNP explains stays as aligned when a single read writes the
    /// indel it also fits** — HG06807 chr6:41,643,532, `G>A` on both copies inside a
    /// `GGAA`/`GGAG` repeat. One read is aligned with an 8-base insertion nine bases before the
    /// SNP. A read with the SNP that ends 8 to 20 bases past it has the same bases as a read
    /// with that insertion and no SNP. Six reads show the SNP in their middle; in a column of
    /// eleven one read's insertion is not the sample's. Until 2026-12-23 the four ends were
    /// soft-clipped at the insertion, and the SNP lost them (13 reads to 9, `1/1` to `0/1`).
    #[test]
    fn an_end_the_samples_snp_explains_stays_when_one_read_writes_the_indel() {
        const FIRST: u32 = 41_643_480;
        let contig = around(
            b"TGGGTGCCTCGTAGGTGCTTAATAAATGTTAAACCACACAGCACAGGAAGGAGGGAAGGAGGGAAGGAGG\
              GAAGGAAGGAAGGAAGGAAGGAAGGAAGGAGGGAGGGAGGGAGGGAGGGAGGGAAGGAGGGAAGGAAGGAA",
        );
        let at = |position: u32| position - FIRST + 201;
        let (anchor, snp) = (at(41_643_523), at(41_643_532));
        let mut sample = contig.clone();
        sample[(snp - 1) as usize] = b'A';
        let mut seq = piece(&contig, anchor - 40, anchor);
        seq.extend_from_slice(b"AGGAAGGA");
        seq.extend(piece(&contig, anchor + 1, anchor + 60));
        let writer = read(
            "writer",
            anchor - 40,
            vec![
                CigarOp::Match(41),
                CigarOp::Insertion(8),
                CigarOp::Match(60),
            ],
            seq,
        );
        // The four ends of the site: 8, 11, 12 and 20 bases past the SNP.
        let ends: Vec<PreparedRead> = [540, 543, 544, 552]
            .into_iter()
            .map(|last| {
                let last = at(41_643_000 + last);
                let name = format!("end{last}");
                let seq = piece(&sample, last - 89, last);
                read(&name, last - 89, vec![CigarOp::Match(90)], seq)
            })
            .collect();
        let witnesses = (0..6).map(|i| {
            let from = snp - 25 - 10 * i;
            let name = format!("witness{i}");
            let seq = piece(&sample, from, from + 99);
            read(&name, from, vec![CigarOp::Match(100)], seq)
        });
        let mut reads = vec![writer.clone()];
        reads.extend(ends.iter().cloned());
        reads.extend(witnesses);
        let out = judged_on(contig.clone(), reads, None);
        for end in &ends {
            let judged = named(&out, &end.qname);
            assert_eq!(judged.cigar, vec![CigarOp::Match(90)], "{}", end.qname);
            assert_eq!(judged.alignment_end, end.alignment_end, "{}", end.qname);
            assert_eq!(judged.differences, vec![(snp, 0)], "{}", end.qname);
        }
        // With no read showing the SNP in its middle nothing speaks for the ends as aligned, and
        // they take the insertion the one read writes.
        let mut reads = vec![writer];
        reads.extend(ends.iter().cloned());
        let out = judged_on(contig, reads, None);
        for end in &ends {
            let before = anchor - end.alignment_start + 1;
            assert_eq!(
                named(&out, &end.qname).cigar,
                vec![
                    CigarOp::Match(before),
                    CigarOp::Insertion(8),
                    CigarOp::Match(90 - before - 8)
                ],
                "{}",
                end.qname
            );
        }
    }

    /// **Past a long insertion the reads that show its bases as a substitution are cut ends too,
    /// and an end is not left as aligned on their word.** The sample carries a 24-base insertion
    /// after the anchor: a second copy of the 24 bases that follow, with one base changed. One
    /// read writes it. Four reads that end 28 bases past the anchor are laid without the gap and
    /// show the changed base as a substitution 23 bases from their end, where it counts as
    /// shown "in their middle". A read that ends 10 bases past the anchor shows the same
    /// substitution and nothing else: it stops inside the inserted bases and is clipped at the
    /// insertion, as before the readings were weighed.
    #[test]
    fn past_a_long_insertion_an_end_is_not_left_as_aligned_on_the_word_of_other_cut_ends() {
        let contig = bases();
        let mut inserted = stretch(ANCHOR + 1, ANCHOR + 24);
        inserted[4] = if inserted[4] == b'A' { b'C' } else { b'A' };
        let mut sample = stretch(1, ANCHOR);
        sample.extend_from_slice(&inserted);
        sample.extend(stretch(ANCHOR + 1, 400));
        let mut seq = stretch(100, ANCHOR);
        seq.extend_from_slice(&inserted);
        seq.extend(stretch(ANCHOR + 1, 200));
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(50),
                CigarOp::Insertion(24),
                CigarOp::Match(51),
            ],
            seq,
        );
        // Laid without the gap, a read of the sample has the sample's own coordinates.
        let straight = |name: &str, from: u32, to: u32| {
            read(
                name,
                from,
                vec![CigarOp::Match(to - from + 1)],
                piece(&sample, from, to),
            )
        };
        let mut reads = vec![writer, straight("end", 60, ANCHOR + 10)];
        reads.extend((0..4).map(|i| straight(&format!("cut{i}"), 40 + 5 * i, ANCHOR + 28)));
        let out = judged_on(contig, reads, None);
        let end = named(&out, "end");
        assert_eq!(
            end.cigar,
            vec![CigarOp::Match(ANCHOR - 59), CigarOp::SoftClip(10)]
        );
        assert_eq!(end.alignment_end, ANCHOR);
    }

    /// **Of two indels an end fits, the one the sample carries is taken, and the end keeps the
    /// sample's SNP beyond it** — HG002 chr7:143,341,599. Both copies carry a 3-base deletion
    /// inside an `AAT` repeat and, 28 bases on, `T>A`. Six reads write the deletion and show the
    /// SNP. One read that ends in the repeat is aligned with a 4-base deletion 21 bases further
    /// on, which explains its last 9 bases without the SNP. Three ends the aligner soft-clipped
    /// fit that 4-base deletion with every base the reference's, and fit the 3-base deletion
    /// with one base the sample's SNP. Until 2026-12-23 only the first counted as a fit: the
    /// ends were rewritten to the 4-base deletion and put the reference's `T` on the SNP
    /// (reference reads 1 to 4 of 37, `1/1` to `0/1` at QUAL 993).
    #[test]
    fn of_two_indels_an_end_fits_the_one_the_sample_carries_is_taken_with_its_snp() {
        const FIRST: u32 = 143_341_540;
        let contig = around(
            b"CAGAGTGAGACTCTGCCTCAAATAATAATAATTAATAATAATAATAATAATAATAATTTTAAAAAATAAT\
              AAAATAAAATGCTCAGTGAATAATCATCCAA",
        );
        let at = |position: u32| position - FIRST + 201;
        // The anchors of the two deletions, the SNP, and the last base an end reaches as aligned.
        let (three, four, snp, last) = (
            at(143_341_571),
            at(143_341_592),
            at(143_341_599),
            at(143_341_593),
        );
        // The sample's sequence: the three bases after `three` gone, `A` at the SNP. Before the
        // deletion its coordinates are the contig's.
        let mut sample = contig.clone();
        sample[(snp - 1) as usize] = b'A';
        sample.drain(three as usize..(three + 3) as usize);
        let carrier = |i: u32| {
            let (from, to) = (three - 40 - 5 * i, snp + 30 + 5 * i);
            read(
                &format!("carrier{i}"),
                from,
                vec![
                    CigarOp::Match(three - from + 1),
                    CigarOp::Deletion(3),
                    CigarOp::Match(to - three - 3),
                ],
                piece(&sample, from, to - 3),
            )
        };
        // Laid straight on, the sample's bases match the repeat up to `last`; the read with the
        // 4-base deletion goes on from there.
        let other = |i: u32| {
            let from = four - 60 - 3 * i;
            let aligned = four - from + 1;
            read(
                &format!("other{i}"),
                from,
                vec![
                    CigarOp::Match(aligned),
                    CigarOp::Deletion(4),
                    CigarOp::Match(9),
                ],
                piece(&sample, from, from + aligned + 8),
            )
        };
        let from = last - 99;
        let ends: Vec<PreparedRead> = [4, 5, 7]
            .into_iter()
            .map(|clip| {
                read(
                    &format!("end{clip}"),
                    from,
                    vec![CigarOp::Match(100), CigarOp::SoftClip(clip)],
                    piece(&sample, from, last + clip),
                )
            })
            .collect();
        let mut reads: Vec<PreparedRead> = (0..6).map(carrier).collect();
        reads.push(other(0));
        reads.extend(ends.iter().cloned());
        let out = judged_on(contig.clone(), reads.clone(), None);
        for (end, clip) in ends.iter().zip([4, 5, 7]) {
            let judged = named(&out, &end.qname);
            assert_eq!(
                judged.cigar,
                vec![
                    CigarOp::Match(three - from + 1),
                    CigarOp::Deletion(3),
                    CigarOp::Match(last - three + clip)
                ],
                "{}",
                end.qname
            );
            assert_eq!(judged.alignment_end, last + 3 + clip, "{}", end.qname);
            assert_eq!(judged.differences, vec![(snp, 0)], "the SNP is kept");
        }
        // When the sample carries the 4-base deletion as well (six reads write it), its reads do
        // not tell the two apart, and the ends are clipped at the first of them.
        reads.extend((1..6).map(other));
        let out = judged_on(contig, reads, None);
        for end in &ends {
            let judged = named(&out, &end.qname);
            assert_eq!(judged.alignment_end, three, "{}", end.qname);
            assert_eq!(
                judged.cigar.first(),
                Some(&CigarOp::Match(three - from + 1)),
                "{}",
                end.qname
            );
            assert!(matches!(judged.cigar.last(), Some(CigarOp::SoftClip(_))));
        }
    }

    /// **A left end that carries the indel and, before it, a SNP of the same copy is rewritten
    /// and keeps the SNP.** Three reads write the one-base deletion after the anchor and show a
    /// substitution two bases before it. A read that starts four bases before the deletion,
    /// laid one base to the right without the gap, fits the deletion once the substitution is
    /// taken for the sample's. Until 2026-12-23 every base before the indel had to be the
    /// reference's, and this end was left as aligned.
    #[test]
    fn a_left_end_with_the_samples_snp_before_its_indel_is_rewritten_and_keeps_it() {
        let snp = ANCHOR - 2;
        let reference = bases()[(snp - 1) as usize];
        let shown = if reference == b'A' { b'C' } else { b'A' };
        let carrier = |name: &str, from: u32, to: u32| {
            let mut carrier = gapped(name, from, to);
            carrier.seq[(snp - from) as usize] = shown;
            carrier
        };
        let mut seq = stretch(ANCHOR - 3, ANCHOR);
        seq[1] = shown;
        seq.extend(stretch(ANCHOR + 2, 250));
        let left = read("left", ANCHOR - 2, vec![CigarOp::Match(104)], seq);
        let out = judged(vec![
            carrier("carrier1", 100, 200),
            carrier("carrier2", 105, 210),
            carrier("carrier3", 110, 220),
            left,
        ]);
        let left = named(&out, "left");
        assert_eq!(
            left.cigar,
            vec![CigarOp::Match(4), CigarOp::Deletion(1), CigarOp::Match(100)]
        );
        assert_eq!(
            (left.alignment_start, left.alignment_end),
            (ANCHOR - 3, 250)
        );
        assert_eq!(left.differences, vec![(snp, u32::from(base_index(shown)))]);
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

    /// **The reads waiting to be handed on are capped** (review 2026-12-23, finding 1). 100 reads
    /// of 30 bases start at each of 300 positions, about 10,000 reads a position. Without a cap
    /// all 27,000 judged reads waited at once and none was handed on before the stream ended.
    /// Every read still comes out once, in start order.
    #[test]
    fn the_reads_waiting_to_be_handed_on_are_capped() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        let (mut judged, mut most_waiting) = (0_usize, 0_usize);
        let mut starts = Vec::new();
        for i in 0..30_000_u32 {
            let start = 1 + i / 100;
            let r = read(
                &format!("r{i}"),
                start,
                vec![CigarOp::Match(30)],
                stretch(start, start + 29),
            );
            lookahead.hold(r, &reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                lookahead.release_to_read_ends(&reference);
                judged += 1;
            }
            while let Some(r) = lookahead.pop_read_end(false) {
                starts.push(r.alignment_start);
            }
            most_waiting = most_waiting.max(judged - starts.len());
        }
        assert!(
            most_waiting <= MAX_WAITING_READS,
            "{most_waiting} judged reads waited at once"
        );
        assert!(
            most_waiting > MAX_WAITING_READS / 2,
            "the fixture reaches the cap: {most_waiting} waited"
        );
        while lookahead.oldest_is_ready(true) {
            lookahead.release_to_read_ends(&reference);
        }
        while let Some(r) = lookahead.pop_read_end(true) {
            starts.push(r.alignment_start);
        }
        assert_eq!(starts.len(), 30_000, "every read is handed on once");
        assert!(starts.is_sorted(), "in start order");
    }

    /// **Past the cap a left end is not rewritten to start before a read already handed on.**
    /// A read is handed on early at start 148; a carrier of the deletion judged after it, laid at
    /// 148 one base to the right, would be rewritten to start at 147. Its left end stays as the
    /// aligner wrote it; its right end, and the same read below the cap, are rewritten as ever.
    #[test]
    fn past_the_cap_a_left_end_keeps_the_start_the_aligner_gave_it() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let left = || {
            let mut seq = stretch(147, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, 250));
            read("left", 148, vec![CigarOp::Match(103)], seq)
        };
        let mut ends = IndelReadEnds::new();
        ends.observe(&gapped("gapped", 100, 200), &[]);
        ends.take(left(), &reference);
        assert_eq!(ends.pop(true).expect("queued").alignment_start, 147);

        let mut ends = IndelReadEnds::new();
        ends.observe(&gapped("gapped", 100, 200), &[]);
        ends.take(
            read("first", 148, vec![CigarOp::Match(50)], stretch(148, 197)),
            &reference,
        );
        // As the cap does: the oldest is handed on before the stream has moved on.
        ends.handed_on_start = ends.judged.pop_front().expect("queued").alignment_start;
        ends.take(left(), &reference);
        let kept = ends.pop(true).expect("queued");
        assert_eq!(
            (kept.alignment_start, kept.cigar.clone()),
            (148, vec![CigarOp::Match(103)])
        );
    }

    /// **A zero-length insertion or deletion in a CIGAR proposes nothing** (review 2026-12-23,
    /// finding 7). Left-alignment drops such operations, but a read prepared otherwise can carry
    /// one; recorded as an insertion of no bases, it stopped the walk with a division by zero
    /// when a left end near it was judged.
    #[test]
    fn a_zero_length_indel_operation_proposes_nothing() {
        for gap in [CigarOp::Insertion(0), CigarOp::Deletion(0)] {
            let writer = read(
                "writer",
                100,
                vec![CigarOp::Match(50), gap, CigarOp::Match(51)],
                stretch(100, 200),
            );
            let mut seq = stretch(148, 250);
            seq[0] = if seq[0] == b'A' { b'C' } else { b'A' };
            let left = read("left", 148, vec![CigarOp::Match(103)], seq);
            let mut seq = stretch(60, 152);
            seq[92] = if seq[92] == b'A' { b'C' } else { b'A' };
            let right = read("right", 60, vec![CigarOp::Match(93)], seq);
            let out = judged(vec![writer, left, right]);
            assert_eq!(named(&out, "left").cigar, vec![CigarOp::Match(103)]);
            assert_eq!(named(&out, "right").cigar, vec![CigarOp::Match(93)]);
        }
    }

    /// **An insertion a read's alignment ends in is not proposed to other reads** (review
    /// 2026-12-23, finding 8). A read laid `50M2I` shows two inserted bases and stops: the
    /// insertion may be longer. Before, a second read crossing the place was rewritten to carry
    /// those two bases as a whole insertion.
    #[test]
    fn an_insertion_a_read_ends_in_is_not_proposed_to_other_reads() {
        let mut seq = stretch(100, ANCHOR);
        seq.extend_from_slice(b"CC");
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Insertion(2)],
            seq.clone(),
        );
        let mut seq = stretch(60, ANCHOR);
        seq.extend_from_slice(b"CC");
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 4));
        let end = read("end", 60, vec![CigarOp::Match(96)], seq);
        let out = judged(vec![writer, end.clone()]);
        assert_eq!(named(&out, "end").cigar, vec![CigarOp::Match(96)]);
        // The same two bases written with an aligned base after them are an insertion.
        let mut seq = stretch(100, ANCHOR);
        seq.extend_from_slice(b"CC");
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 1));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Insertion(2), CigarOp::Match(1)],
            seq,
        );
        let out = judged(vec![writer, end]);
        assert_eq!(
            named(&out, "end").cigar,
            vec![CigarOp::Match(90), CigarOp::Insertion(2), CigarOp::Match(4)]
        );
    }

    /// **A right end near a contig's end is compared with the contig's last bases** (review
    /// 2026-12-23, finding 6). The contig has 400 bases; one read writes the deletion of base
    /// 395, and a second read of the same molecule is laid without the gap on 310..=399. Carrying
    /// the deletion it ends on base 400. Before, the reference past the read was not fetched this
    /// close to the contig's end, nothing could be compared with base 400, and the end was left.
    #[test]
    fn a_right_end_near_the_contigs_end_is_reread_against_its_last_bases() {
        let contig = bases();
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(300, 394);
        seq.extend(at(396, 400));
        let writer = read(
            "writer",
            300,
            vec![CigarOp::Match(95), CigarOp::Deletion(1), CigarOp::Match(5)],
            seq,
        );
        let mut seq = at(310, 394);
        seq.extend(at(396, 400));
        let cut = read("cut", 310, vec![CigarOp::Match(90)], seq);
        // A carrier that would end past the contig's last base fits nothing: the molecule lacks
        // base 395 and the read, laid on 311..=400, would end on base 401.
        let mut seq = at(311, 394);
        seq.extend(at(396, 400));
        seq.push(b'A');
        let past = read("past", 311, vec![CigarOp::Match(90)], seq);
        let out = judged(vec![writer, cut, past]);
        let cut = named(&out, "cut");
        assert_eq!(
            cut.cigar,
            vec![CigarOp::Match(85), CigarOp::Deletion(1), CigarOp::Match(5)]
        );
        assert_eq!(cut.alignment_end, 400);
        assert_eq!(named(&out, "past").cigar, vec![CigarOp::Match(90)]);
    }

    /// **The outcome does not depend on the order reads that start together arrive in** (review
    /// 2026-12-23). Four reads start at 100 (two write the deletion, two show a SNP at the deleted
    /// base), three at 60 (two cut ends and a clean read) and two at 148 (a cut left end and a
    /// clean read). Fed in one order and in the reverse, every read comes out with the same
    /// alignment, differences, weight and error, to the bit.
    #[test]
    fn the_outcome_does_not_depend_on_the_order_of_reads_that_start_together() {
        let reads = || {
            let snp = |name: &str| {
                let mut seq = stretch(100, 199);
                seq[(ANCHOR + 1 - 100) as usize] = bases()[ANCHOR as usize + 1];
                read(name, 100, vec![CigarOp::Match(100)], seq)
            };
            let mut seq = stretch(60, ANCHOR);
            seq.push(bases()[ANCHOR as usize + 1]);
            let cut1 = read("cut1", 60, vec![CigarOp::Match(91)], seq);
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
            let cut3 = read("cut3", 60, vec![CigarOp::Match(93)], seq);
            let clean = read("clean", 60, vec![CigarOp::Match(93)], stretch(60, 152));
            let mut seq = stretch(147, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, 250));
            let left = read("left", 148, vec![CigarOp::Match(103)], seq);
            let left_clean = read(
                "left_clean",
                148,
                vec![CigarOp::Match(103)],
                stretch(148, 250),
            );
            vec![
                gapped("g1", 100, 200),
                gapped("g2", 100, 205),
                snp("s1"),
                snp("s2"),
                cut1,
                cut3,
                clean,
                left,
                left_clean,
            ]
        };
        // `judged` sorts by start and keeps the given order among reads that start together.
        let by_name = |mut out: Vec<PreparedRead>| {
            out.sort_by(|a, b| a.qname.cmp(&b.qname));
            out.into_iter()
                .map(|r| {
                    (
                        r.qname.to_string(),
                        (r.alignment_start, r.alignment_end),
                        r.cigar,
                        r.differences,
                        (r.ln_placed.to_bits(), r.mq_log_err.to_bits()),
                    )
                })
                .collect::<Vec<_>>()
        };
        let forward = by_name(judged(reads()));
        let mut reversed = reads();
        reversed.reverse();
        assert_eq!(forward, by_name(judged(reversed)));
        // The fixture exercises the rule at both ends.
        let cigar_of = |name: &str| {
            let read = forward.iter().find(|r| r.0 == name).expect("handed on");
            read.2.clone()
        };
        assert_eq!(
            cigar_of("cut3"),
            vec![CigarOp::Match(90), CigarOp::SoftClip(3)]
        );
        assert_eq!(
            cigar_of("left"),
            vec![CigarOp::Match(3), CigarOp::Deletion(1), CigarOp::Match(100)]
        );
    }

    /// **At a contig's first bases a left end is rewritten where the contig has the bases, and
    /// left alone where it does not.** One read writes the deletion of base 5. A carrier clipped
    /// by two bases is laid back to start at base 3. A carrier clipped by six bases would start
    /// before base 1: it fits nothing and stays as it was.
    #[test]
    fn at_a_contigs_first_bases_a_left_end_never_starts_before_base_one() {
        let contig = bases();
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(1, 4);
        seq.extend(at(6, 101));
        let writer = read(
            "writer",
            1,
            vec![CigarOp::Match(4), CigarOp::Deletion(1), CigarOp::Match(96)],
            seq,
        );
        let mut seq = at(3, 4);
        seq.extend(at(6, 105));
        let short_clip = read(
            "short_clip",
            6,
            vec![CigarOp::SoftClip(2), CigarOp::Match(100)],
            seq,
        );
        let mut seq = b"ACGT".to_vec();
        seq.extend(at(3, 4));
        seq.extend(at(6, 105));
        let long_clip = read(
            "long_clip",
            6,
            vec![CigarOp::SoftClip(6), CigarOp::Match(100)],
            seq,
        );
        let out = judged(vec![writer, short_clip, long_clip.clone()]);
        let short_clip = named(&out, "short_clip");
        assert_eq!(short_clip.alignment_start, 3);
        assert_eq!(
            short_clip.cigar,
            vec![CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(100)]
        );
        let judged = named(&out, "long_clip");
        assert_eq!(judged.cigar, long_clip.cigar);
        assert_eq!(judged.alignment_start, 6);
    }

    /// **Hard clips stay where they are, and a read with nothing to re-read passes through.** A
    /// cut right end and a cut left end, each between two hard clips, are rewritten inside them.
    /// A read that is all soft clip, and a record without bases (`SEQ *`), come out unchanged.
    #[test]
    fn hard_clips_are_kept_and_reads_without_aligned_bases_pass_through() {
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let cut = read(
            "cut",
            60,
            vec![
                CigarOp::HardClip(5),
                CigarOp::Match(93),
                CigarOp::HardClip(7),
            ],
            seq,
        );
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        let left = read(
            "left",
            148,
            vec![
                CigarOp::HardClip(5),
                CigarOp::Match(103),
                CigarOp::HardClip(7),
            ],
            seq,
        );
        let all_clip = read("all_clip", 150, vec![CigarOp::SoftClip(40)], stretch(1, 40));
        let out = judged(vec![
            gapped("gapped", 100, 200),
            cut,
            left,
            all_clip.clone(),
        ]);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![
                CigarOp::HardClip(5),
                CigarOp::Match(90),
                CigarOp::Deletion(1),
                CigarOp::Match(3),
                CigarOp::HardClip(7)
            ]
        );
        assert_eq!(
            named(&out, "left").cigar,
            vec![
                CigarOp::HardClip(5),
                CigarOp::Match(3),
                CigarOp::Deletion(1),
                CigarOp::Match(100),
                CigarOp::HardClip(7)
            ]
        );
        assert_eq!(named(&out, "all_clip").cigar, all_clip.cigar);
        // A record without bases goes to the rule directly: the helper above asserts that CIGAR
        // and bases agree, which they do not for such a record.
        let no_bases = read("no_bases", 151, vec![CigarOp::Match(30)], Vec::new());
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let mut ends = IndelReadEnds::new();
        ends.observe(&gapped("gapped", 100, 200), &[]);
        ends.take(no_bases.clone(), &reference);
        assert_eq!(ends.pop(true).expect("queued").cigar, no_bases.cigar);
    }

    /// **A reset forgets the indels seen**: an indel one segment's reads write is not proposed to
    /// the next segment's reads. The same two reads without the reset are the first test above,
    /// where the cut end is rewritten.
    #[test]
    fn a_reset_forgets_the_indels_seen() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_ends(true);
        lookahead
            .hold(gapped("gapped", 100, 200), &reference)
            .expect("in range");
        lookahead.reset();
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        lookahead
            .hold(read("cut", 60, vec![CigarOp::Match(93)], seq), &reference)
            .expect("in range");
        while lookahead.oldest_is_ready(true) {
            lookahead.release_to_read_ends(&reference);
        }
        let cut = lookahead.pop_read_end(true).expect("the one read held");
        assert_eq!(cut.cigar, vec![CigarOp::Match(93)]);
        assert!(lookahead.pop_read_end(true).is_none());
    }

    /// **The module documentation's figures for "the sample carries it"**: one read in a column
    /// of one is a call, two suffice up to a column of 13, and four are needed in a column of 30.
    #[test]
    fn the_column_test_asks_for_the_reads_the_documentation_states() {
        let least = |depth: u32| {
            (0..=depth).find(|&shown| column_calls_variant(f64::from(shown), f64::from(depth)))
        };
        assert_eq!(least(1), Some(1));
        assert_eq!(least(2), Some(2));
        assert_eq!(least(13), Some(2));
        assert_eq!(least(14), Some(3));
        assert_eq!(least(30), Some(4));
    }

    /// 400 bases of `C`, `G` and `T` only, with the 1-based stretch `run` set to `A`.
    fn with_a_run(run: std::ops::RangeInclusive<u32>) -> Vec<u8> {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut bases: Vec<u8> = (0..400)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"CGT"[(state >> 33) as usize % 3]
            })
            .collect();
        bases[(*run.start() - 1) as usize..*run.end() as usize].fill(b'A');
        bases
    }

    /// **An end whose soft clip matches the reference is left alone** (review 2026-12-23,
    /// finding 4). Ten `A` at 150..=159; one read writes the deletion of one of them. A read
    /// laid on 60..=154 with three more bases clipped, the reference's own `A` at 155..=157, says
    /// nothing about the deletion: its bases fit with it and without it. Before, it was rewritten
    /// to carry the deletion. The mirror read at the left end was already left alone. A clip
    /// that differs from the reference is still re-read (`soft_clipped_ends_take_the_insertion…`).
    #[test]
    fn an_end_whose_clip_matches_the_reference_is_left_alone() {
        let contig = with_a_run(150..=159);
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(100, 149);
        seq.extend(at(151, 200));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Deletion(1), CigarOp::Match(50)],
            seq,
        );
        let right = read(
            "right",
            60,
            vec![CigarOp::Match(95), CigarOp::SoftClip(3)],
            at(60, 157),
        );
        let left = read(
            "left",
            155,
            vec![CigarOp::SoftClip(3), CigarOp::Match(100)],
            at(152, 254),
        );
        let out = judged_on(
            contig.clone(),
            vec![writer, right.clone(), left.clone()],
            None,
        );
        for kept in [&right, &left] {
            let judged = named(&out, &kept.qname);
            assert_eq!(judged.cigar, kept.cigar, "{}", kept.qname);
            assert_eq!(
                (judged.alignment_start, judged.alignment_end),
                (kept.alignment_start, kept.alignment_end),
                "{}",
                kept.qname
            );
        }
    }

    /// **Both ends reach a deletion written at the start of a long repeat** (review 2026-12-23,
    /// finding 5). 70 `A` at 141..=210, and one read writing the deletion of one `A`, which
    /// left-alignment puts after base 140. A read that starts two bases before the run, laid
    /// without the gap, was always rewritten: the left end slides the deletion to the run's far
    /// end. A read that ends two bases past the run is 71 bases from the written place, past the
    /// 60-base reach, and was left; it is the same read end mirrored, and is rewritten too. A
    /// read that ends 64 bases past the run is out of reach from every place the deletion can
    /// take, and stays.
    #[test]
    fn both_ends_reach_a_deletion_written_at_the_start_of_a_long_repeat() {
        let contig = with_a_run(141..=210);
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = at(100, 140);
        seq.extend(at(142, 260));
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(41),
                CigarOp::Deletion(1),
                CigarOp::Match(119),
            ],
            seq,
        );
        // The molecule lacks one `A`: laid without the gap on 60..=211, it differs at 210, 211.
        let mut seq = at(60, 140);
        seq.extend(at(142, 212));
        let right = read("right", 60, vec![CigarOp::Match(152)], seq);
        // The mirror: laid on 140..=300, it differs at 140.
        let mut seq = at(139, 140);
        seq.extend(at(142, 300));
        let left = read("left", 140, vec![CigarOp::Match(161)], seq);
        // Ends 64 bases past the run, laid without the gap: no place the deletion can take is
        // within 60 bases of its end.
        let mut seq = at(120, 140);
        seq.extend(at(142, 275));
        let far = read("far", 120, vec![CigarOp::Match(155)], seq);
        let out = judged_on(contig.clone(), vec![writer, right, left, far], None);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (
                139,
                vec![CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(159)]
            )
        );
        let right = named(&out, "right");
        assert_eq!(
            (right.alignment_end, right.cigar.clone()),
            (
                212,
                vec![CigarOp::Match(81), CigarOp::Deletion(1), CigarOp::Match(71)]
            )
        );
        assert_eq!(named(&out, "far").cigar, vec![CigarOp::Match(155)]);
    }

    /// **A read the rule moves to an indel is weighed as it then stands** (review 2026-12-23,
    /// finding 2). One read writes the one-base deletion; a second read of the same molecule ends
    /// six bases past it and is laid without the gap, so its last six bases are laid one base
    /// off. The rule rewrites it to carry the deletion. Weighed before the rewrite, as it was
    /// until this fix, it kept those bases as unexplained differences: an error floored at 1 in
    /// 1,000 (`mq_log_err` -6.91) and `ln_placed` -0.0027. Given to the caller already aligned
    /// with the gap, the same molecule gets -10.25 and -0.000035, and the rewritten read now
    /// gets nearly the same: it differs only by the six bases after the gap, which are not
    /// counted.
    #[test]
    fn a_read_the_rule_rewrites_is_weighed_as_it_then_stands() {
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 7));
        let laid_off = stretch(ANCHOR + 1, ANCHOR + 6);
        assert!(
            seq[90..]
                .iter()
                .zip(&laid_off)
                .filter(|(a, b)| a != b)
                .count()
                >= 4,
            "laid without the gap, the end differs from the reference"
        );
        let gapped_cigar = vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(6)];
        let cut = read("cut", 60, vec![CigarOp::Match(96)], seq.clone());
        let out = judged(vec![gapped("gapped", 100, 200), cut]);
        let rewritten = named(&out, "cut");
        assert_eq!(rewritten.cigar, gapped_cigar);

        let by_the_mapper = read("cut", 60, gapped_cigar, seq);
        let out = judged(vec![gapped("gapped", 100, 200), by_the_mapper]);
        let by_the_mapper = named(&out, "cut");
        assert!(
            by_the_mapper.mq_log_err < -10.0,
            "{}",
            by_the_mapper.mq_log_err
        );
        assert!(
            (rewritten.mq_log_err - by_the_mapper.mq_log_err).abs() < 0.25,
            "error {} against {}",
            rewritten.mq_log_err,
            by_the_mapper.mq_log_err
        );
        assert!(
            (rewritten.ln_placed - by_the_mapper.ln_placed).abs() < 1e-5,
            "weight {} against {}",
            rewritten.ln_placed,
            by_the_mapper.ln_placed
        );
    }

    /// **An end the rule soft-clips is weighed as an end the aligner clipped.** The fixture of
    /// `an_end_that_fits_a_snp_and_an_indel_the_sample_both_carries_is_clipped`: the read's last
    /// base is clipped by the rule. The same read given already clipped there gets the same
    /// weight and error, to the bit.
    #[test]
    fn an_end_the_rule_clips_is_weighed_as_an_end_the_aligner_clipped() {
        let mut seq = stretch(60, ANCHOR);
        seq.push(bases()[ANCHOR as usize + 1]);
        let snp = |name: &str, from: u32| {
            let mut seq = stretch(from, from + 99);
            seq[(ANCHOR + 1 - from) as usize] = bases()[ANCHOR as usize + 1];
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let with = |cut: PreparedRead| {
            let out = judged(vec![
                gapped("gapped", 100, 200),
                gapped("gapped2", 95, 205),
                cut,
                snp("snp1", 90),
                snp("snp2", 110),
            ]);
            named(&out, "cut").clone()
        };
        let clipped = vec![CigarOp::Match(90), CigarOp::SoftClip(1)];
        let by_the_rule = with(read("cut", 60, vec![CigarOp::Match(91)], seq.clone()));
        assert_eq!(by_the_rule.cigar, clipped);
        let by_the_aligner = with(read("cut", 60, clipped, seq));
        assert_eq!(
            by_the_rule.ln_placed.to_bits(),
            by_the_aligner.ln_placed.to_bits()
        );
        assert_eq!(
            by_the_rule.mq_log_err.to_bits(),
            by_the_aligner.mq_log_err.to_bits()
        );
    }

    // Tests added by the review of the tests of 2026-12-25
    // (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`): each pins a line of the
    // rule that could be changed without any test failing.

    /// **The qualities given back are those of the bases laid anew, to the base.** At the right
    /// end the base on the indel's anchor stays where the aligner put it and keeps what the shift
    /// check gave it; the next base, the first laid anew, takes its quality back. At the left
    /// end the last base before the indel is laid anew, and the first base after it is not.
    #[test]
    fn the_qualities_given_back_stop_at_the_indel() {
        // Right end: 93 bases. Base 89 lies on the anchor; bases 90..=92 are laid anew.
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let mut right = read("right", 60, vec![CigarOp::Match(93)], seq);
        lowered(&mut right, 89, 3);
        lowered(&mut right, 90, 3);
        // Left end: 103 bases. Bases 0..=2 are laid anew; base 3 lies on 151 before and after.
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        let mut left = read("left", 148, vec![CigarOp::Match(103)], seq);
        lowered(&mut left, 2, 3);
        lowered(&mut left, 3, 3);
        let out = judged_restoring(
            bases(),
            vec![gapped("gapped", 100, 200), right, left],
            None,
            true,
        );
        let right = named(&out, "right");
        assert_eq!(right.cigar.len(), 3, "rewritten");
        assert_eq!((right.bq_baq[89], right.bq_baq[90]), (3, 30));
        assert_eq!(right.shift_lowered, vec![(89, 30)]);
        let left = named(&out, "left");
        assert_eq!(left.cigar.len(), 3, "rewritten");
        assert_eq!((left.bq_baq[2], left.bq_baq[3]), (30, 3));
        assert_eq!(left.shift_lowered, vec![(3, 30)]);
    }

    /// **A rewritten end keeps the substitution its read shows on the base beside the indel**:
    /// at the right end the anchor's own base, at the left end the first base after the indel.
    /// Both lie where the aligner put them.
    #[test]
    fn a_rewritten_end_keeps_the_substitution_on_the_base_beside_its_indel() {
        // Right end: `C` for the reference's `A` on the anchor, base 89 of the read.
        let mut seq = stretch(60, ANCHOR);
        assert_eq!(seq[89], b'A');
        seq[89] = b'C';
        seq.extend(stretch(ANCHOR + 2, ANCHOR + 4));
        let right = read("right", 60, vec![CigarOp::Match(93)], seq);
        // Left end: `A` for the reference's `T` at 151, base 3 of the read.
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        assert_eq!(seq[3], b'T');
        seq[3] = b'A';
        let left = read("left", 148, vec![CigarOp::Match(103)], seq);
        let out = judged(vec![gapped("gapped", 100, 200), right, left]);
        let right = named(&out, "right");
        assert_eq!(
            right.cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(3)]
        );
        assert_eq!(right.differences, vec![(ANCHOR, 1)]);
        let left = named(&out, "left");
        assert_eq!(
            left.cigar,
            vec![CigarOp::Match(3), CigarOp::Deletion(1), CigarOp::Match(100)]
        );
        assert_eq!(left.differences, vec![(ANCHOR + 2, 0)]);
    }

    /// **An insertion a read's alignment begins with is not proposed to other reads**, as one
    /// it ends in is not ([`an_insertion_a_read_ends_in_is_not_proposed_to_other_reads`]): a
    /// read laid `2I51M` shows the last two inserted bases, and the insertion may be longer.
    #[test]
    fn an_insertion_a_read_begins_in_is_not_proposed_to_other_reads() {
        let mut seq = b"CC".to_vec();
        seq.extend(stretch(ANCHOR + 1, 200));
        let writer = read(
            "writer",
            ANCHOR + 1,
            vec![CigarOp::Insertion(2), CigarOp::Match(51)],
            seq,
        );
        // A read that would fit those two bases as a whole insertion after the anchor.
        let mut seq = stretch(60, ANCHOR);
        seq.extend_from_slice(b"CC");
        seq.extend(stretch(ANCHOR + 1, ANCHOR + 3));
        let crossing = read("crossing", 60, vec![CigarOp::Match(95)], seq);
        let out = judged(vec![writer, crossing]);
        assert_eq!(named(&out, "crossing").cigar, vec![CigarOp::Match(95)]);
    }

    /// **An indel is looked for up to [`END_REACH`] bases from a read's aligned end, and not one
    /// base further.** The deletion cannot slide (the base after the anchor differs from its
    /// neighbours), so the distance is the written one. A right end 60 bases past the anchor is
    /// rewritten, one 61 bases past it is not; a left end whose first aligned base lies 60
    /// bases before the first base after the deletion is rewritten, one 61 bases before is not.
    #[test]
    fn an_indel_is_looked_for_within_the_reach_of_an_end_and_no_further() {
        // A carrier of the deletion laid without the gap from 60 to `last`.
        let right = |last: u32| {
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, last + 1));
            read("right", 60, vec![CigarOp::Match(last - 59)], seq)
        };
        let judged_right = |last: u32| {
            let out = judged(vec![gapped("gapped", 80, 300), right(last)]);
            named(&out, "right").cigar.clone()
        };
        assert_eq!(
            judged_right(ANCHOR + END_REACH),
            vec![
                CigarOp::Match(90),
                CigarOp::Deletion(1),
                CigarOp::Match(END_REACH)
            ]
        );
        assert_eq!(
            judged_right(ANCHOR + END_REACH + 1),
            vec![CigarOp::Match(ANCHOR + END_REACH + 1 - 59)]
        );

        // A carrier of the deletion laid without the gap from `first` to 320: its bases before
        // the deletion lie one base to the right of where they belong.
        let left = |first: u32| {
            let mut seq = stretch(first - 1, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, 320));
            let bases = seq.len() as u32;
            read("left", first, vec![CigarOp::Match(bases)], seq)
        };
        let judged_left = |first: u32| {
            let out = judged(vec![gapped("gapped", 80, 300), left(first)]);
            let left = named(&out, "left");
            (left.alignment_start, left.cigar.clone())
        };
        // The first base after the deletion is ANCHOR + 2.
        let first = ANCHOR + 2 - END_REACH;
        assert_eq!(
            judged_left(first),
            (
                first - 1,
                vec![
                    CigarOp::Match(END_REACH),
                    CigarOp::Deletion(1),
                    CigarOp::Match(320 - ANCHOR - 1)
                ]
            )
        );
        assert_eq!(
            judged_left(first - 1),
            (
                first - 1,
                vec![CigarOp::Match(END_REACH + 1 + 320 - ANCHOR - 1)]
            )
        );
    }

    /// **A deletion of [`MAX_EVENT_LEN`] bases is proposed to other reads, and one a base longer
    /// is not.**
    #[test]
    fn a_deletion_of_the_longest_length_is_proposed_and_a_longer_one_is_not() {
        for (deleted, proposed) in [(MAX_EVENT_LEN, true), (MAX_EVENT_LEN + 1, false)] {
            let resumes = ANCHOR + deleted + 1;
            let mut seq = stretch(100, ANCHOR);
            seq.extend(stretch(resumes, resumes + 49));
            let writer = read(
                "writer",
                100,
                vec![
                    CigarOp::Match(50),
                    CigarOp::Deletion(deleted),
                    CigarOp::Match(50),
                ],
                seq,
            );
            assert_ne!(
                stretch(resumes, resumes + 5),
                stretch(ANCHOR + 1, ANCHOR + 6),
                "laid without the gap, the end differs from the reference"
            );
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(resumes, resumes + 5));
            let cut = read("cut", 60, vec![CigarOp::Match(96)], seq);
            let out = judged(vec![writer, cut]);
            let expected = if proposed {
                vec![
                    CigarOp::Match(90),
                    CigarOp::Deletion(deleted),
                    CigarOp::Match(6),
                ]
            } else {
                vec![CigarOp::Match(96)]
            };
            assert_eq!(named(&out, "cut").cigar, expected, "{deleted} bases");
        }
    }

    /// **A read that ends on the last inserted base stops inside the insertion**: it has no base
    /// after it, so nothing says the insertion ends there. It is clipped at the anchor, as a read
    /// that holds only some of the inserted bases is.
    #[test]
    fn an_end_on_the_last_inserted_base_is_clipped() {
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
        let mut seq = stretch(61, ANCHOR);
        seq.extend_from_slice(inserted);
        let whole = read("whole", 61, vec![CigarOp::Match(93)], seq);
        let out = judged(vec![writer, whole]);
        assert_eq!(
            named(&out, "whole").cigar,
            vec![CigarOp::Match(89), CigarOp::SoftClip(4)]
        );
    }

    /// **A read is no witness of its own substitutions.** A carrier of the deletion that runs 30
    /// bases past it, laid without the gap, shows its shifted bases as substitutions, and those
    /// 20 bases or more from its end count as shown away from an end. Where no other read covers
    /// them the column holds that one read. Taken as its own witness the read would vouch for
    /// its end as aligned, and the end would be clipped; it is rewritten.
    #[test]
    fn a_read_is_no_witness_of_its_own_substitutions() {
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 180));
        let cut = read("cut", 60, vec![CigarOp::Match(120)], seq);
        // As aligned the read shows at position p the reference's base of p + 1. The other read
        // ends at 152, and 159 is the last position 20 bases from the read's end at 179.
        let reference = bases();
        assert!(
            (153..=159_usize).any(|p| reference[p] != reference[p - 1]),
            "a substitution shown away from the end, in a column of this read alone"
        );
        let out = judged(vec![gapped("gapped", 100, 152), cut]);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(30)]
        );
    }

    /// A read of 100 bases from `from` showing `base` at `position`, away from both its ends.
    fn showing(name: &str, from: u32, position: u32, base: u8) -> PreparedRead {
        let mut seq = stretch(from, from + 99);
        seq[(position - from) as usize] = base;
        read(name, from, vec![CigarOp::Match(100)], seq)
    }

    /// **The left end is weighed as the right end is.** The reference has `A` on the anchor and
    /// `G` after it. A carrier of the deletion of that `G` that begins on the anchor, laid one
    /// base to the right, shows `A` for the `G`; two reads show the same `A` in their middle.
    ///
    /// - Two reads write the deletion: the sample carries the substitution and the deletion, and
    ///   the end is clipped at the deletion.
    /// - One read writes it, in a column of four: the substitution explains the whole end and
    ///   the sample does not carry the deletion, so the end stays as aligned.
    /// - Without the two reads of the substitution the end is rewritten.
    #[test]
    fn a_left_end_is_weighed_against_the_substitutions_the_sample_carries() {
        let site = ANCHOR + 1;
        let on_the_anchor = bases()[ANCHOR as usize - 1];
        let cut = || {
            let mut seq = vec![on_the_anchor];
            seq.extend(stretch(ANCHOR + 2, 250));
            read("cut", site, vec![CigarOp::Match(101)], seq)
        };
        let witnesses = || {
            [
                showing("snp1", 90, site, on_the_anchor),
                showing("snp2", 110, site, on_the_anchor),
            ]
        };
        let judged_cut = |reads: Vec<PreparedRead>| {
            let out = judged(reads);
            let cut = named(&out, "cut");
            (cut.alignment_start, cut.cigar.clone())
        };

        let [snp1, snp2] = witnesses();
        assert_eq!(
            judged_cut(vec![
                gapped("gapped", 100, 200),
                gapped("gapped2", 95, 205),
                cut(),
                snp1,
                snp2
            ]),
            (site + 1, vec![CigarOp::SoftClip(1), CigarOp::Match(100)]),
            "both carried: clipped"
        );
        let [snp1, snp2] = witnesses();
        assert_eq!(
            judged_cut(vec![gapped("gapped", 100, 200), cut(), snp1, snp2]),
            (site, vec![CigarOp::Match(101)]),
            "the substitution carried, the deletion not: as aligned"
        );
        assert_eq!(
            judged_cut(vec![gapped("gapped", 100, 200), cut()]),
            (
                ANCHOR,
                vec![CigarOp::Match(1), CigarOp::Deletion(1), CigarOp::Match(100)]
            ),
            "nothing else explains the end: rewritten"
        );
    }

    /// **A left end stays as aligned only when the sample's substitutions explain all of it.**
    /// As above with one read writing the deletion, and the carrier one base longer at its
    /// start, so that as aligned it shows two substitutions, of which the sample carries one;
    /// or with that base soft-clipped, a clip no read explains. Either way part of the end is
    /// left to the deletion alone, and the end is clipped at the deletion.
    #[test]
    fn a_left_end_the_samples_substitutions_explain_in_part_is_clipped() {
        let site = ANCHOR + 1;
        let on_the_anchor = bases()[ANCHOR as usize - 1];
        let before_the_anchor = bases()[ANCHOR as usize - 2];
        assert_ne!(before_the_anchor, on_the_anchor);
        let mut seq = vec![before_the_anchor, on_the_anchor];
        seq.extend(stretch(ANCHOR + 2, 250));
        for (cigar, start) in [
            (vec![CigarOp::Match(102)], ANCHOR),
            (vec![CigarOp::SoftClip(1), CigarOp::Match(101)], site),
        ] {
            let out = judged(vec![
                gapped("gapped", 100, 200),
                read("cut", start, cigar.clone(), seq.clone()),
                showing("snp1", 90, site, on_the_anchor),
                showing("snp2", 110, site, on_the_anchor),
            ]);
            let cut = named(&out, "cut");
            assert_eq!(
                (cut.alignment_start, cut.cigar.clone()),
                (site + 1, vec![CigarOp::SoftClip(2), CigarOp::Match(100)]),
                "as aligned: {cigar:?}"
            );
        }
    }

    /// **A right end whose substitution the sample carries and whose soft clip nothing explains
    /// is clipped at the deletion**, not left as aligned: the substitutions do not explain the
    /// whole end. The end shows `T` for the `G` after the anchor, which two reads show in their
    /// middle, and then one clipped base that differs from the reference laid straight on.
    #[test]
    fn a_right_end_whose_clip_nothing_explains_is_not_left_as_aligned() {
        let site = ANCHOR + 1;
        let reference = bases();
        let (after_the_site, two_after) = (reference[site as usize], reference[site as usize + 1]);
        assert_ne!(
            two_after, after_the_site,
            "the clipped base differs laid straight on"
        );
        let mut seq = stretch(60, ANCHOR);
        seq.extend([after_the_site, two_after]);
        let cut = read(
            "cut",
            60,
            vec![CigarOp::Match(91), CigarOp::SoftClip(1)],
            seq,
        );
        let out = judged(vec![
            gapped("gapped", 100, 200),
            cut,
            showing("snp1", 90, site, after_the_site),
            showing("snp2", 110, site, after_the_site),
        ]);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::SoftClip(2)]
        );
    }

    /// **The reads showing a substitution under a later read's leading soft clip are still
    /// counted when that read is judged.** The left end of
    /// [`a_clipped_end_that_fits_substitutions_the_sample_carries_is_left_alone`], with one more
    /// read that starts where it does and is judged before it: the substitution lies one base
    /// before both reads' first aligned base, under the clip.
    #[test]
    fn a_substitution_under_a_leading_clip_outlasts_an_earlier_read_with_the_same_start() {
        let site = ANCHOR + 1;
        let on_the_anchor = bases()[ANCHOR as usize - 1];
        let mut seq = vec![on_the_anchor];
        seq.extend(stretch(ANCHOR + 2, 250));
        let cigar = vec![CigarOp::SoftClip(1), CigarOp::Match(100)];
        let out = judged(vec![
            gapped("gapped", 100, 200),
            read(
                "first",
                ANCHOR + 2,
                vec![CigarOp::Match(100)],
                stretch(ANCHOR + 2, 250),
            ),
            read("left", ANCHOR + 2, cigar.clone(), seq),
            showing("snp1", 90, site, on_the_anchor),
            showing("snp2", 110, site, on_the_anchor),
        ]);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (ANCHOR + 2, cigar)
        );
    }

    /// **A rewritten end lists a substitution beyond its indel only at a base quality the
    /// look-ahead counts** ([`MIN_COUNTED_QUALITY`]), as every other difference of a read is
    /// listed. The end carries the deletion and, three bases on, a substitution two reads show
    /// in their middle.
    #[test]
    fn a_substitution_kept_beyond_the_indel_is_listed_only_at_a_counted_quality() {
        let position = ANCHOR + 4;
        let reference = bases();
        assert_eq!(reference[position as usize - 1], b'A');
        for (quality, listed) in [(30, vec![(position, 2)]), (MIN_COUNTED_QUALITY - 1, vec![])] {
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, ANCHOR + 7));
            // The read's base 92 lies on `position` once the deletion is written.
            seq[92] = b'G';
            let mut cut = read("cut", 60, vec![CigarOp::Match(96)], seq);
            cut.bq_baq[92] = quality;
            let out = judged(vec![
                gapped("gapped", 100, 200),
                cut,
                showing("snp1", 90, position, b'G'),
                showing("snp2", 110, position, b'G'),
            ]);
            let cut = named(&out, "cut");
            assert_eq!(
                cut.cigar,
                vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(6)]
            );
            assert_eq!(cut.differences, listed, "quality {quality}");
        }
    }

    /// **The counts say what was done to each end**: a clipped end is counted as clipped. The
    /// end of [`an_end_that_fits_a_snp_and_an_indel_the_sample_both_carries_is_clipped`].
    #[test]
    fn a_clipped_end_is_counted_as_clipped() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let site = ANCHOR + 1;
        let after_the_site = bases()[site as usize];
        let mut seq = stretch(60, ANCHOR);
        seq.push(after_the_site);
        let mut cut = read("cut", 60, vec![CigarOp::Match(91)], seq);
        let shown = [(site, u32::from(base_index(after_the_site)))];
        let mut ends = IndelReadEnds::new();
        ends.observe(&gapped("gapped", 100, 200), &[]);
        ends.observe(&gapped("gapped2", 95, 205), &[]);
        ends.observe(&cut, &shown);
        ends.observe(&showing("snp1", 90, site, after_the_site), &shown);
        ends.observe(&showing("snp2", 110, site, after_the_site), &shown);
        ends.note_depth(60, std::iter::repeat_n(5, 120));
        ends.judge(&mut cut, &reference);
        assert_eq!(cut.cigar, vec![CigarOp::Match(90), CigarOp::SoftClip(1)]);
        let counts = ends.counts();
        assert_eq!((counts.reads, counts.rewritten, counts.clipped), (1, 0, 1));
    }

    /// **A reset forgets everything the rule held**: where the last read was handed on, the
    /// substitutions shown and the depths. A new region starts at lower positions, or on another
    /// chromosome at the same ones.
    #[test]
    fn a_reset_forgets_the_start_handed_on_the_substitutions_and_the_depths() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let site = ANCHOR + 1;
        let after_the_site = bases()[site as usize];
        let shown = [(site, u32::from(base_index(after_the_site)))];

        // The region before: a read handed on from 300, two reads showing a substitution after
        // the anchor in their middle, columns 30 reads deep.
        let mut ends = IndelReadEnds::new();
        ends.take(
            read("far", 300, vec![CigarOp::Match(50)], stretch(300, 349)),
            &reference,
        );
        assert_eq!(ends.pop(true).expect("queued").alignment_start, 300);
        ends.observe(&showing("snp1", 90, site, after_the_site), &shown);
        ends.observe(&showing("snp2", 110, site, after_the_site), &shown);
        ends.note_depth(60, std::iter::repeat_n(30, 120));
        ends.reset();

        // The new region. A left end is rewritten to start at 147, before 300.
        ends.observe(&gapped("gapped", 100, 200), &[]);
        let mut seq = stretch(147, ANCHOR);
        seq.extend(stretch(ANCHOR + 2, 250));
        let mut left = read("left", 148, vec![CigarOp::Match(103)], seq);
        ends.judge(&mut left, &reference);
        assert_eq!(
            left.alignment_start, 147,
            "no start handed on is remembered"
        );
        // A right end showing the substitution of the region before is rewritten: no read of
        // this region shows it.
        let mut seq = stretch(60, ANCHOR);
        seq.push(after_the_site);
        let mut cut = read("cut", 60, vec![CigarOp::Match(91)], seq);
        ends.judge(&mut cut, &reference);
        assert_eq!(
            cut.cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(1)],
            "no substitution shown is remembered"
        );
        ends.note_depth(60, std::iter::repeat_n(1, 120));
        assert_eq!(ends.depth_at(site), Some(1), "no depth is remembered");
    }

    /// **"Away from both its ends" begins at [`INTERIOR_MARGIN`] bases, counted from each end.**
    /// An end the sample's substitution explains stays as aligned when two reads show the
    /// substitution away from their ends. One of the two shows it in its middle; the other
    /// shows it exactly 20 bases from its first aligned base, or exactly 20 from its last, and
    /// counts. One base nearer either end it could be an end cut short itself: one read is left,
    /// which is not enough beside the two reads that show the reference, and the end is
    /// rewritten.
    #[test]
    fn a_substitution_twenty_bases_from_a_reads_end_is_shown_away_from_it() {
        let site = ANCHOR + 1;
        let after_the_site = bases()[site as usize];
        let judged_cut = |second_from: u32| {
            let mut seq = stretch(60, ANCHOR);
            seq.push(after_the_site);
            let out = judged(vec![
                gapped("gapped", 100, 200),
                read("cut", 60, vec![CigarOp::Match(91)], seq),
                showing("middle", site - 50, site, after_the_site),
                showing("second", second_from, site, after_the_site),
                read("reference", 80, vec![CigarOp::Match(100)], stretch(80, 179)),
                read(
                    "reference2",
                    85,
                    vec![CigarOp::Match(100)],
                    stretch(85, 184),
                ),
            ]);
            named(&out, "cut").cigar.clone()
        };
        let as_aligned = vec![CigarOp::Match(91)];
        let rewritten = vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(1)];
        // `showing` makes 100-base reads: the second begins 20 bases before the site, then 19.
        assert_eq!(judged_cut(site - INTERIOR_MARGIN), as_aligned);
        assert_eq!(judged_cut(site - INTERIOR_MARGIN + 1), rewritten);
        // The second ends 20 bases after the site, then 19.
        assert_eq!(judged_cut(site + INTERIOR_MARGIN - 99), as_aligned);
        assert_eq!(judged_cut(site + INTERIOR_MARGIN - 100), rewritten);
    }

    /// **At the left end too, the sample's substitution keeps an end as aligned only past an
    /// indel shorter than [`INTERIOR_MARGIN`]**
    /// ([`past_a_long_insertion_an_end_is_not_left_as_aligned_on_the_word_of_other_cut_ends`]
    /// is the right end). One read writes a deletion after the anchor; a carrier that begins on
    /// the anchor, laid without the gap, shows the anchor's `A` on the last deleted base, and
    /// two reads show that `A` in their middle. Past a deletion of 19 bases the end stays as
    /// aligned; past one of 20 the two reads may be cut ends themselves, and it is clipped.
    #[test]
    fn a_left_end_past_a_deletion_of_twenty_bases_is_not_left_as_aligned() {
        for (deleted, start, cigar) in [
            (
                INTERIOR_MARGIN - 1,
                ANCHOR + INTERIOR_MARGIN - 1,
                vec![CigarOp::Match(101)],
            ),
            (
                INTERIOR_MARGIN,
                ANCHOR + INTERIOR_MARGIN + 1,
                vec![CigarOp::SoftClip(1), CigarOp::Match(100)],
            ),
        ] {
            // The last deleted base is not the anchor's `A`, and the deletion cannot slide.
            let last_deleted = ANCHOR + deleted;
            let mut contig = bases();
            contig[last_deleted as usize - 1] = b'C';
            contig[last_deleted as usize] = b'T';
            let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
            let mut seq = of(100, ANCHOR);
            seq.extend(of(last_deleted + 1, last_deleted + 50));
            let writer = read(
                "writer",
                100,
                vec![
                    CigarOp::Match(50),
                    CigarOp::Deletion(deleted),
                    CigarOp::Match(50),
                ],
                seq,
            );
            let mut seq = vec![b'A'];
            seq.extend(of(last_deleted + 1, last_deleted + 100));
            let cut = read("cut", last_deleted, vec![CigarOp::Match(101)], seq);
            let shows = |name: &str, from: u32| {
                let mut seq = of(from, from + 99);
                seq[(last_deleted - from) as usize] = b'A';
                read(name, from, vec![CigarOp::Match(100)], seq)
            };
            let out = judged_on(
                contig.clone(),
                vec![
                    writer,
                    cut,
                    shows("snp1", last_deleted - 60),
                    shows("snp2", last_deleted - 40),
                ],
                None,
            );
            let cut = named(&out, "cut");
            assert_eq!(
                (cut.alignment_start, cut.cigar.clone()),
                (start, cigar),
                "a deletion of {deleted} bases"
            );
        }
    }

    /// **A left end with a leading soft clip longer than [`MAX_LEAD_CLIP`] is left alone**, and
    /// one of exactly that length is rewritten: the limit bounds how far left a rewritten read
    /// can start, which the order reads are handed on in relies on.
    #[test]
    fn a_left_end_with_a_longer_leading_clip_than_the_limit_is_left_alone() {
        let mut state = 0x1234_5678_9abc_def1_u64;
        let mut contig: Vec<u8> = (0..1000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect();
        // The deleted base, 501, differs from both its neighbours: the deletion cannot slide.
        const BEFORE: u32 = 500;
        contig[498..503].copy_from_slice(b"CAGTC");
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let writer = || {
            let mut seq = of(450, BEFORE);
            seq.extend(of(BEFORE + 2, 550));
            read(
                "writer",
                450,
                vec![CigarOp::Match(51), CigarOp::Deletion(1), CigarOp::Match(49)],
                seq,
            )
        };
        // A carrier whose bases before the deletion the aligner clipped, `lead` of them.
        let clipped = |lead: u32| {
            let mut seq = of(BEFORE + 1 - lead, BEFORE);
            seq.extend(of(BEFORE + 2, BEFORE + 101));
            read(
                "clipped",
                BEFORE + 2,
                vec![CigarOp::SoftClip(lead), CigarOp::Match(100)],
                seq,
            )
        };
        let out = judged_on(contig.clone(), vec![writer(), clipped(MAX_LEAD_CLIP)], None);
        let rewritten = named(&out, "clipped");
        assert_eq!(
            (rewritten.alignment_start, rewritten.cigar.clone()),
            (
                BEFORE + 1 - MAX_LEAD_CLIP,
                vec![
                    CigarOp::Match(MAX_LEAD_CLIP),
                    CigarOp::Deletion(1),
                    CigarOp::Match(100)
                ]
            )
        );
        let out = judged_on(
            contig.clone(),
            vec![writer(), clipped(MAX_LEAD_CLIP + 1)],
            None,
        );
        let kept = named(&out, "clipped");
        assert_eq!(
            (kept.alignment_start, kept.cigar.clone()),
            (
                BEFORE + 2,
                vec![CigarOp::SoftClip(MAX_LEAD_CLIP + 1), CigarOp::Match(100)]
            )
        );
    }

    /// **An end the aligner already clipped where the rule would clip it is not touched, and is
    /// not counted as changed.** The sample carries the deletion (two reads write it) and the
    /// substitution the clipped base reads as (two reads show it), so the end is ambiguous; it
    /// is clipped at the deletion already. The rule reports the whole read as laid by the
    /// aligner, which is what the look-ahead then weighs it by.
    #[test]
    fn an_end_already_clipped_at_the_indel_is_not_counted_as_changed() {
        let reference = InMemoryRefSeq::from_contigs(vec![bases()]);
        let site = ANCHOR + 1;
        let (on_the_anchor, after_the_site) =
            (bases()[ANCHOR as usize - 1], bases()[site as usize]);
        // Right end: bases 60..=149, then the base at 151, clipped.
        let mut seq = stretch(60, ANCHOR);
        seq.push(after_the_site);
        let right = read(
            "right",
            60,
            vec![CigarOp::Match(90), CigarOp::SoftClip(1)],
            seq,
        );
        // Left end: the base at 149, clipped, then 151..=250.
        let mut seq = vec![on_the_anchor];
        seq.extend(stretch(ANCHOR + 2, 250));
        let left = read(
            "left",
            ANCHOR + 2,
            vec![CigarOp::SoftClip(1), CigarOp::Match(100)],
            seq,
        );
        for (end, base) in [(right, after_the_site), (left, on_the_anchor)] {
            let shown = [(site, u32::from(base_index(base)))];
            let mut ends = IndelReadEnds::new();
            ends.observe(&gapped("gapped", 100, 200), &[]);
            ends.observe(&gapped("gapped2", 95, 205), &[]);
            ends.observe(&showing("snp1", 90, site, base), &shown);
            ends.observe(&showing("snp2", 110, site, base), &shown);
            ends.note_depth(60, std::iter::repeat_n(5, 200));
            let mut judged = end.clone();
            let as_aligned = ends.judge(&mut judged, &reference);
            assert_eq!(judged.cigar, end.cigar, "{}", end.qname);
            assert_eq!(as_aligned, (0, u32::MAX), "{}", end.qname);
            let counts = ends.counts();
            assert_eq!((counts.rewritten, counts.clipped), (0, 0), "{}", end.qname);
        }
    }

    /// **A read that begins inside the inserted bases carries the insertion after its own first
    /// base when it has two insertion lengths of bases before the repeat ends, and that count
    /// includes exactly two.** The reference has `TTTGTT` after the anchor and the sample
    /// `TTTG` once more, written after the anchor. A read that begins with the last two bases of
    /// the first copy, clipped, has those two and the six of the repeat before the repeat ends:
    /// eight, twice the insertion.
    #[test]
    fn a_read_with_exactly_two_insertion_lengths_before_the_repeat_ends_carries_the_insertion() {
        let mut contig = bases();
        contig[ANCHOR as usize - 1] = b'A';
        contig[ANCHOR as usize..ANCHOR as usize + 6].copy_from_slice(b"TTTGTT");
        contig[ANCHOR as usize + 6] = b'C';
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

    /// **A substitution is weighed against the column's reads that are not possible cut ends.**
    /// Two reads show the substitution after the anchor in their middle; four reads show it on
    /// their last base, the end under judgement among them, and may be ends cut short; nine
    /// more reads cover the column. Two of the eleven that are no possible cut ends is a
    /// carried substitution (two suffice up to a column of 13), so the four ends stay as
    /// aligned. Counted against all of the column's reads, two would not be enough.
    #[test]
    fn a_substitution_is_weighed_without_the_reads_that_show_it_at_their_ends() {
        let site = ANCHOR + 1;
        let after_the_site = bases()[site as usize];
        let ending_on_the_site = |name: &str, from: u32| {
            let mut seq = stretch(from, ANCHOR);
            seq.push(after_the_site);
            read(name, from, vec![CigarOp::Match(site - from + 1)], seq)
        };
        let mut reads = vec![
            gapped("gapped", 100, 200),
            ending_on_the_site("cut", 60),
            ending_on_the_site("cut2", 61),
            ending_on_the_site("cut3", 62),
            ending_on_the_site("cut4", 63),
            showing("snp1", 90, site, after_the_site),
            showing("snp2", 110, site, after_the_site),
        ];
        for index in 0..8_u32 {
            let from = 64 + 5 * index;
            reads.push(read(
                &format!("reference{index}"),
                from,
                vec![CigarOp::Match(100)],
                stretch(from, from + 99),
            ));
        }
        let out = judged(reads);
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(91)]);
    }

    /// **A base laid with the indel beyond the columns the rule was told the depth of is not
    /// taken for a carried substitution**, whatever reads show it: those columns lie more than
    /// [`INTERIOR_MARGIN`] bases past the read as aligned, and the reads that could show the
    /// reference there have not all arrived. The end carries a 30-base deletion and, three
    /// bases past it, a substitution two reads show; laid with the deletion that base lies 27
    /// bases past the read's aligned end, and the end is left as the aligner wrote it.
    #[test]
    fn a_base_laid_beyond_the_known_depths_is_not_a_carried_substitution() {
        const DELETED: u32 = 30;
        let resumes = ANCHOR + DELETED + 1;
        let substituted = resumes + 2;
        let reference = bases();
        let base = if reference[substituted as usize - 1] == b'G' {
            b'T'
        } else {
            b'G'
        };
        let mut seq = stretch(100, ANCHOR);
        seq.extend(stretch(resumes, resumes + 49));
        seq[52] = base;
        let writer = read(
            "writer",
            100,
            vec![
                CigarOp::Match(50),
                CigarOp::Deletion(DELETED),
                CigarOp::Match(50),
            ],
            seq,
        );
        let mut seq = stretch(60, ANCHOR);
        seq.extend(stretch(resumes, resumes + 5));
        seq[92] = base;
        let cut = read("cut", 60, vec![CigarOp::Match(96)], seq);
        let out = judged(vec![
            writer,
            cut,
            showing("snp1", substituted - 60, substituted, base),
            showing("snp2", substituted - 40, substituted, base),
        ]);
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(96)]);
    }

    /// **A soft clip that equals the reference laid straight on is no reading of its own**: it
    /// does not speak for the end as aligned. The reference has `G` after the anchor and then
    /// `TT`. An end shows `T` for the `G` and then one clipped `T`, which matches the reference
    /// laid straight on and matches it with the deletion of the `G` too. No read shows the
    /// substitution, so nothing but the deletion explains the end, and it is rewritten.
    #[test]
    fn a_clip_that_matches_the_reference_does_not_speak_for_the_end_as_aligned() {
        let mut contig = bases();
        contig[ANCHOR as usize..ANCHOR as usize + 4].copy_from_slice(b"GTTA");
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = of(100, ANCHOR);
        seq.extend(of(ANCHOR + 2, 200));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Deletion(1), CigarOp::Match(50)],
            seq,
        );
        let mut seq = of(60, ANCHOR);
        seq.extend_from_slice(b"TT");
        let cut = read(
            "cut",
            60,
            vec![CigarOp::Match(91), CigarOp::SoftClip(1)],
            seq,
        );
        let out = judged_on(contig.clone(), vec![writer, cut], None);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(2)]
        );
    }

    /// **A mismatch on the anchor's own base is not explained by the indel after it.** The
    /// reference has a run of `G` after the anchor, and one read writes the deletion of one of
    /// them. An end that shows `C` on the anchor and three `G` after it fits the reference from
    /// there on with the deletion and without it: the deletion explains nothing the end shows,
    /// and the end is left alone.
    #[test]
    fn a_mismatch_on_the_anchor_is_not_taken_for_the_indel_after_it() {
        let mut contig = bases();
        contig[ANCHOR as usize - 1] = b'A';
        contig[ANCHOR as usize..ANCHOR as usize + 6].copy_from_slice(b"GGGGGG");
        contig[ANCHOR as usize + 6] = b'T';
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = of(100, ANCHOR);
        seq.extend(of(ANCHOR + 2, 200));
        let writer = read(
            "writer",
            100,
            vec![CigarOp::Match(50), CigarOp::Deletion(1), CigarOp::Match(50)],
            seq,
        );
        let mut seq = of(60, ANCHOR + 3);
        seq[89] = b'C';
        let end = read("end", 60, vec![CigarOp::Match(93)], seq);
        let out = judged_on(contig.clone(), vec![writer, end], None);
        assert_eq!(named(&out, "end").cigar, vec![CigarOp::Match(93)]);
    }

    /// **A base that is not `A`, `C`, `G` or `T` equals no base, another `N` included.** One
    /// read writes a five-base insertion with an `N` in it. A second read of the same bases
    /// that goes on for three bases past the insertion is laid without the gap. Its `N` does
    /// not equal the insertion's `N`, so the end does not fit and stays as aligned. With a `C`
    /// in place of the `N` in both reads the same end is rewritten.
    #[test]
    fn an_n_in_a_read_end_does_not_equal_the_n_of_an_insertion() {
        let reads_with = |inserted: &[u8; 5]| {
            let mut seq = stretch(100, ANCHOR);
            seq.extend_from_slice(inserted);
            seq.extend(stretch(ANCHOR + 1, 200));
            let writer = read(
                "writer",
                100,
                vec![
                    CigarOp::Match(50),
                    CigarOp::Insertion(5),
                    CigarOp::Match(51),
                ],
                seq,
            );
            let mut seq = stretch(60, ANCHOR);
            seq.extend_from_slice(inserted);
            seq.extend(stretch(ANCHOR + 1, ANCHOR + 3));
            vec![writer, read("cut", 60, vec![CigarOp::Match(98)], seq)]
        };
        let out = judged(reads_with(b"ACNGT"));
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(98)]);
        let out = judged(reads_with(b"ACCGT"));
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::Insertion(5), CigarOp::Match(3)]
        );
    }

    /// **A read is no witness of a substitution it would show, laid with the indel, at the
    /// position where its own alignment already shows it.** The sample carries the deletion of
    /// the base after the anchor and, ten bases on, `A>C` at 160, where the reference goes on
    /// with `C` at 161. A carrier laid without the gap shows the base of 161, a `C`, at 160;
    /// laid with the gap it shows the substitution's `C` there. Its own alignment is the second
    /// of two reads showing `C` at 160 away from their ends.
    ///
    /// - One other read shows it, in a column of two: one witness is not enough, the end does
    ///   not fit the deletion, and it stays as aligned. Counted as its own witness it would be
    ///   rewritten.
    /// - Two other reads show it: the end fits, and because the same `C` at 160 now speaks for
    ///   the end as aligned too, it is clipped at the deletion.
    #[test]
    fn a_read_is_no_witness_of_a_substitution_it_shows_laid_with_the_indel() {
        let mut contig = bases();
        contig[159..161].copy_from_slice(b"AC");
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        // The sample from `from` on, to the reference's base `to`: without 150, `C` at 160.
        let sample = |from: u32, to: u32| {
            let mut seq = of(from, ANCHOR);
            seq.extend(of(ANCHOR + 2, 159));
            seq.push(b'C');
            seq.extend(of(161, to));
            seq
        };
        let writer = |name: &str, from: u32, to: u32| {
            read(
                name,
                from,
                vec![
                    CigarOp::Match(ANCHOR - from + 1),
                    CigarOp::Deletion(1),
                    CigarOp::Match(to - ANCHOR - 1),
                ],
                sample(from, to),
            )
        };
        // Laid without the gap on 60..=184: 160 is 20 bases or more from both ends.
        let cut = || read("cut", 60, vec![CigarOp::Match(125)], sample(60, 185));
        let out = judged_on(
            contig.clone(),
            vec![writer("writer", 100, 220), cut()],
            None,
        );
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(125)]);
        let out = judged_on(
            contig.clone(),
            vec![
                writer("writer", 100, 220),
                writer("writer2", 95, 225),
                cut(),
            ],
            None,
        );
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::SoftClip(35)]
        );
    }

    /// **A soft clip of 21 bases is not read as substitutions, whatever the sample's reads
    /// show; one of 20 is.** One read writes the deletion of the base after the anchor. An end
    /// aligned up to the anchor has the bases that follow the deleted one soft-clipped. Two
    /// reads show, away from their ends, every base of the clip as a substitution where the
    /// clip would lie laid straight on.
    ///
    /// - A clip of 20 bases reads as the sample's substitutions, the one read's deletion is not
    ///   the sample's, and the end stays as aligned.
    /// - A clip of 21 bases is not asked: nothing speaks for the end as aligned, and it is
    ///   rewritten to the deletion.
    #[test]
    fn a_clip_longer_than_twenty_bases_is_not_read_as_substitutions() {
        let reference = bases();
        assert!(
            (ANCHOR as usize..ANCHOR as usize + 20).any(|at| reference[at] != reference[at + 1]),
            "laid straight on, the clip differs from the reference"
        );
        for clip in [20, 21] {
            let mut seq = stretch(60, ANCHOR);
            seq.extend(stretch(ANCHOR + 2, ANCHOR + 1 + clip));
            let cut = read(
                "cut",
                60,
                vec![CigarOp::Match(90), CigarOp::SoftClip(clip)],
                seq,
            );
            // The clip's bases as substitutions, on reads laid straight on.
            let shown = |name: &str, from: u32, to: u32| {
                let mut seq = stretch(from, ANCHOR);
                seq.extend(stretch(ANCHOR + 2, ANCHOR + 1 + clip));
                seq.extend(stretch(ANCHOR + 1 + clip, to));
                read(name, from, vec![CigarOp::Match(to - from + 1)], seq)
            };
            let out = judged(vec![
                gapped("gapped", 100, 200),
                cut,
                shown("shown1", 40, 250),
                shown("shown2", 55, 270),
            ]);
            let expected = if clip == 20 {
                vec![CigarOp::Match(90), CigarOp::SoftClip(20)]
            } else {
                vec![CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(21)]
            };
            assert_eq!(named(&out, "cut").cigar, expected, "a clip of {clip} bases");
        }
    }

    /// **The longest indel an end fits is the longest, not the last one found.** The reference
    /// has `GT` after the anchor and `AC` twenty bases on, and the base after the `T` is a `C`.
    /// An end that shows `AC` for the `GT` fits two deletions, each written by one read: of the
    /// twenty bases after the anchor, and of the `T` alone. Two reads show `A` and `C` there
    /// away from their ends, so the sample's substitutions explain the whole end, and the
    /// sample carries neither deletion.
    ///
    /// - With both deletions written the end is clipped at the anchor: where an end fits an
    ///   indel of 20 bases, reads showing a substitution 20 bases from their own end may be cut
    ///   ends of it, and the end is not left as aligned on their word.
    /// - With the one-base deletion alone it stays as aligned.
    ///
    /// The 20-base deletion is the first of the two the rule meets.
    #[test]
    fn the_longest_indel_a_right_end_fits_is_not_the_last_one_found() {
        let mut contig = bases();
        contig[169..171].copy_from_slice(b"AC");
        assert_eq!(&contig[149..152], b"GTC");
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let deleting = |name: &str, from: u32, anchor: u32, len: u32, to: u32| {
            let mut seq = of(from, anchor);
            seq.extend(of(anchor + len + 1, to));
            read(
                name,
                from,
                vec![
                    CigarOp::Match(anchor - from + 1),
                    CigarOp::Deletion(len),
                    CigarOp::Match(to - anchor - len),
                ],
                seq,
            )
        };
        let shown = |name: &str, from: u32| {
            let mut seq = of(from, from + 99);
            seq[(ANCHOR + 1 - from) as usize] = b'A';
            seq[(ANCHOR + 2 - from) as usize] = b'C';
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let reads = |with_the_long_one: bool| {
            let mut seq = of(60, ANCHOR);
            seq.extend_from_slice(b"AC");
            let mut reads = vec![
                read("cut", 60, vec![CigarOp::Match(92)], seq),
                deleting("short", 95, ANCHOR + 1, 1, 230),
                shown("shown1", 90),
                shown("shown2", 110),
            ];
            if with_the_long_one {
                reads.push(deleting("long", 100, ANCHOR, 20, 260));
            }
            reads
        };
        let out = judged_on(contig.clone(), reads(true), None);
        assert_eq!(
            named(&out, "cut").cigar,
            vec![CigarOp::Match(90), CigarOp::SoftClip(2)]
        );
        let out = judged_on(contig.clone(), reads(false), None);
        assert_eq!(named(&out, "cut").cigar, vec![CigarOp::Match(92)]);
    }

    /// **A left end that fits two indels**, the case of the right end in
    /// [`of_two_indels_an_end_fits_the_one_the_sample_carries_is_taken_with_its_snp`]. The
    /// reference is `C A G T C A` from 148 to 153. A read that begins at 149 with `C A G T` and
    /// goes on with the reference from 153 fits the deletion of the `G` at 150, with its first
    /// two bases laid on 148 and 149, and the deletion of the `C` at 152, with its first four
    /// laid on 148 to 151.
    ///
    /// - Each written by one read, in a column of three: the sample's reads do not tell them
    ///   apart, and the end is clipped at the base after the deletion furthest right, 153, so
    ///   that it keeps no base either deletion would move.
    /// - Three reads write the first: the sample carries it and not the other, and the end is
    ///   rewritten to it.
    /// - As the second, and two reads show away from their ends the `T` the end shows at 152:
    ///   something the sample carries speaks for the end as aligned, no deletion is chosen, and
    ///   the end is clipped at 153 as in the first case.
    #[test]
    fn of_two_indels_a_left_end_fits_the_samples_reads_choose_or_it_is_clipped_past_both() {
        assert_eq!(stretch(148, 153), b"CAGTCA");
        let mut seq = b"CAGT".to_vec();
        seq.extend(stretch(153, 250));
        let cut = || read("cut", 149, vec![CigarOp::Match(102)], seq.clone());
        let deleting = |name: &str, from: u32, deleted: u32, to: u32| {
            let mut seq = stretch(from, deleted - 1);
            seq.extend(stretch(deleted + 1, to));
            read(
                name,
                from,
                vec![
                    CigarOp::Match(deleted - from),
                    CigarOp::Deletion(1),
                    CigarOp::Match(to - deleted),
                ],
                seq,
            )
        };
        let judged_cut = |reads: Vec<PreparedRead>| {
            let out = judged(reads);
            let cut = named(&out, "cut");
            (cut.alignment_start, cut.cigar.clone())
        };
        let clipped_past_both = (153, vec![CigarOp::SoftClip(4), CigarOp::Match(98)]);

        assert_eq!(
            judged_cut(vec![
                deleting("first", 100, 150, 200),
                deleting("second", 95, 152, 205),
                cut(),
            ]),
            clipped_past_both,
            "neither carried"
        );
        let carried_first = || {
            vec![
                deleting("first", 100, 150, 200),
                deleting("first2", 90, 150, 210),
                deleting("first3", 85, 150, 215),
                deleting("second", 95, 152, 205),
                cut(),
            ]
        };
        assert_eq!(
            judged_cut(carried_first()),
            (
                148,
                vec![CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(100)]
            ),
            "the first carried, the second not"
        );
        let mut reads = carried_first();
        reads.push(showing("shown1", 90, 152, b'T'));
        reads.push(showing("shown2", 110, 152, b'T'));
        assert_eq!(
            judged_cut(reads),
            clipped_past_both,
            "the first carried, and a substitution of the end as aligned"
        );
    }

    /// **Whether the sample carries an indel written before a read's first aligned base is
    /// asked of the depth at that first base.** The reference holds two copies of 19 bases, at
    /// 150 to 168 and 169 to 187, and one read writes the deletion of one copy, which
    /// left-alignment puts after 149. A read that begins at 170, inside the second copy, has
    /// two bases soft-clipped before it: the `A` of 149 and the copy's first base. Laid
    /// straight on, the `A` lies on 168, where two reads show the same `A` away from their
    /// ends.
    ///
    /// The read fits the deletion, and its clip reads as a substitution the sample carries. The
    /// deletion is written by one read where four reads cover the read's first base, so it is
    /// not the sample's, and the end stays as aligned. The deletion's anchor, 149, lies 21
    /// bases before the read, where the rule no longer holds the depth: asked there it would
    /// find none, take the one writer for a column of one, and clip the end.
    #[test]
    fn an_indel_written_before_a_read_is_weighed_by_the_depth_at_the_reads_first_base() {
        const COPY: &[u8; 19] = b"GTCAGGCTTACGATCCTAG";
        let mut contig = bases();
        contig[148] = b'A';
        contig[149..168].copy_from_slice(COPY);
        contig[168..187].copy_from_slice(COPY);
        contig[187] = b'T';
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = of(90, 149);
        seq.extend(of(169, 260));
        let writer = read(
            "writer",
            90,
            vec![
                CigarOp::Match(60),
                CigarOp::Deletion(19),
                CigarOp::Match(92),
            ],
            seq,
        );
        let mut seq = vec![b'A', COPY[0]];
        seq.extend(of(170, 269));
        let cut = read(
            "cut",
            170,
            vec![CigarOp::SoftClip(2), CigarOp::Match(100)],
            seq,
        );
        let shown = |name: &str, from: u32| {
            let mut seq = of(from, from + 99);
            seq[(168 - from) as usize] = b'A';
            read(name, from, vec![CigarOp::Match(100)], seq)
        };
        let out = judged_on(
            contig.clone(),
            vec![writer, cut, shown("shown1", 100), shown("shown2", 120)],
            None,
        );
        let cut = named(&out, "cut");
        assert_eq!(
            (cut.alignment_start, cut.cigar.clone()),
            (170, vec![CigarOp::SoftClip(2), CigarOp::Match(100)])
        );
    }

    /// **A read with no base before a deletion, as other reads write it, does not fit it.** The
    /// reference holds two copies of nine bases, at 150 to 158 and 159 to 167, that differ in
    /// their seventh base; one read writes the deletion of the first copy, after 149. Two reads
    /// show three substitutions away from their ends: `C>T` on the third base of both copies
    /// (152 and 161) and `A>C` on the fourth base of the first (153).
    ///
    /// A read that begins on the second copy's first base, 159, shows `T` at 161 and `C` at
    /// 162. Moved back by one copy, its first six bases match the first copy but for the two
    /// substitutions the sample carries there: they read as the reference with those
    /// substitutions, deletion or no deletion. The read has no base before the deleted copy,
    /// so it does not show the deletion, and it stays as aligned. Taken as fitting, it would be
    /// clipped: the `T` at 161 is the sample's and the `C` at 162 is not.
    ///
    /// A read that begins one base earlier, with the `A` of 149 laid on 158, does have a base
    /// before the deleted copy. It fits, and is clipped at 165, past the deletion.
    #[test]
    fn a_left_end_with_no_base_before_a_deletion_does_not_fit_it() {
        let mut contig = bases();
        contig[148] = b'A';
        contig[149..158].copy_from_slice(b"GTCAGGATC");
        contig[158..167].copy_from_slice(b"GTCAGGTTC");
        contig[167] = b'A';
        let of = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut seq = of(60, 149);
        seq.extend(of(159, 250));
        let writer = read(
            "writer",
            60,
            vec![CigarOp::Match(90), CigarOp::Deletion(9), CigarOp::Match(92)],
            seq,
        );
        let shown = |name: &str, from: u32| {
            let mut seq = of(from, from + 139);
            seq[(152 - from) as usize] = b'T';
            seq[(161 - from) as usize] = b'T';
            seq[(153 - from) as usize] = b'C';
            read(name, from, vec![CigarOp::Match(140)], seq)
        };
        // From 159 on: the second copy with `T` for its third base and `C` for its fourth.
        let mut from_the_copy = of(159, 258);
        from_the_copy[2] = b'T';
        from_the_copy[3] = b'C';
        let reads = |cut: PreparedRead| {
            vec![
                writer.clone(),
                shown("shown1", 90),
                shown("shown2", 95),
                cut,
            ]
        };

        let cut = read("cut", 159, vec![CigarOp::Match(100)], from_the_copy.clone());
        let out = judged_on(contig.clone(), reads(cut), None);
        let cut = named(&out, "cut");
        assert_eq!(
            (cut.alignment_start, cut.cigar.clone()),
            (159, vec![CigarOp::Match(100)])
        );

        let mut seq = vec![b'A'];
        seq.extend(from_the_copy);
        let cut = read("cut", 158, vec![CigarOp::Match(101)], seq);
        let out = judged_on(contig.clone(), reads(cut), None);
        let cut = named(&out, "cut");
        assert_eq!(
            (cut.alignment_start, cut.cigar.clone()),
            (165, vec![CigarOp::SoftClip(7), CigarOp::Match(94)])
        );

        // **With the fit laid as the rewrite lays it** (`LeftEndCorrections::fit_where_written`)
        // the same read does not fit. The rewrite would put the deletion after 149 and leave
        // the read's `T` and `C` on 161 and 162, where the aligner put them and where a read
        // that writes the deletion of the same molecule would show them. The sample's reads
        // show the `T` at 161 and no `C` at 162, so one base has no explanation and the end
        // stays as aligned. Without the correction the fit lays the two bases on 152 and 153,
        // six bases from where the rewrite would write them.
        let mut seq = vec![b'A'];
        seq.extend(of(159, 258));
        seq[3] = b'T';
        seq[4] = b'C';
        let cut = read("cut", 158, vec![CigarOp::Match(101)], seq);
        let corrected = LeftEndCorrections {
            fit_where_written: true,
            ..LeftEndCorrections::default()
        };
        let out = judged_correcting(contig.clone(), reads(cut), None, corrected);
        let cut = named(&out, "cut");
        assert_eq!(
            (cut.alignment_start, cut.cigar.clone()),
            (158, vec![CigarOp::Match(101)])
        );
    }

    /// The reads of the two tests below: ten `A` at 150 to 159, a read that writes the deletion
    /// of one of them (left-alignment puts it after 149), and the two ends of a molecule that
    /// lacks one `A`, laid without the gap: one that ends two bases past the run and one that
    /// begins two bases before it. `run` is the nine bases the molecule has for the run.
    fn two_ends_at_a_deletion_in_a_run(contig: &[u8], run: &[u8; 9]) -> Vec<PreparedRead> {
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let molecule = |from: u32, to: u32| {
            let mut seq = at(from, 149);
            seq.extend_from_slice(run);
            seq.extend(at(160, to));
            seq
        };
        let writer = |name: &str, from: u32, to: u32| {
            read(
                name,
                from,
                vec![
                    CigarOp::Match(150 - from),
                    CigarOp::Deletion(1),
                    CigarOp::Match(to - 150),
                ],
                molecule(from, to),
            )
        };
        vec![
            writer("writer1", 100, 200),
            writer("writer2", 95, 205),
            writer("writer3", 90, 210),
            read("right", 60, vec![CigarOp::Match(102)], molecule(60, 162)),
            read("left", 149, vec![CigarOp::Match(102)], molecule(148, 250)),
        ]
    }

    const REWRITTEN_RIGHT: [CigarOp; 3] =
        [CigarOp::Match(90), CigarOp::Deletion(1), CigarOp::Match(12)];
    const REWRITTEN_LEFT: [CigarOp; 3] =
        [CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(100)];

    /// **A deletion inside a repeat, and a walk's ground that ends inside the repeat.** The
    /// deletion is written after 149 and takes the `A` at 150; it is the same haplotype
    /// anywhere up to 159.
    ///
    /// - A ground that ends at 149 does not hold the deleted base: neither end is rewritten.
    /// - A ground that ends at 159 or later holds every place the deletion can take: both ends
    ///   are rewritten, each with the deletion after 149, where the other reads write it.
    /// - **A ground that ends at 150 to 158** holds the deletion as written and not every place
    ///   it can take. The right end is rewritten. The left end is not: the rule asks whether
    ///   the deletion moved to the far end of the run lies in the ground, although it writes
    ///   the deletion after 149. This test asserts the right end only; whether the left end
    ///   should follow it is an open question
    ///   (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`, second part).
    #[test]
    fn a_ground_that_ends_inside_a_repeat_bounds_a_deletion_where_it_is_written() {
        let contig = with_a_run(150..=159);
        let reads = || two_ends_at_a_deletion_in_a_run(&contig, b"AAAAAAAAA");
        let out = judged_on(contig.clone(), reads(), Some((1, 149)));
        assert_eq!(named(&out, "right").cigar, vec![CigarOp::Match(102)]);
        assert_eq!(named(&out, "left").cigar, vec![CigarOp::Match(102)]);
        for last in [150, 155, 158] {
            let out = judged_on(contig.clone(), reads(), Some((1, last)));
            assert_eq!(named(&out, "right").cigar, REWRITTEN_RIGHT, "{last}");
        }
        for last in [159, 160, 400] {
            let out = judged_on(contig.clone(), reads(), Some((1, last)));
            assert_eq!(named(&out, "right").cigar, REWRITTEN_RIGHT, "{last}");
            let left = named(&out, "left");
            assert_eq!(left.cigar, REWRITTEN_LEFT, "{last}");
            assert_eq!(left.alignment_start, 148, "{last}");
        }
    }

    /// **With the correction, a left end is bounded by the walk's ground as the right end is**:
    /// by the deletion as it is written. The reads of the test above. Where the ground ends
    /// inside the run (at 150, 155 or 158) the deletion written after 149 lies inside it, and
    /// the left end is rewritten to it, starting one base earlier. A ground that ends at 149
    /// does not hold the deleted base, and the end stays as aligned.
    ///
    /// Without the correction the same left end stays as aligned for the three grounds that
    /// end inside the run: the rule as it was measured, asserted here so that the default
    /// cannot change unnoticed.
    #[test]
    fn with_the_correction_a_left_end_is_bounded_by_the_ground_where_its_deletion_is_written() {
        let contig = with_a_run(150..=159);
        let reads = || two_ends_at_a_deletion_in_a_run(&contig, b"AAAAAAAAA");
        let corrected = LeftEndCorrections {
            ground_where_written: true,
            ..LeftEndCorrections::default()
        };
        for last in [150, 155, 158, 159, 400] {
            let out = judged_correcting(contig.clone(), reads(), Some((1, last)), corrected);
            assert_eq!(named(&out, "right").cigar, REWRITTEN_RIGHT, "{last}");
            let left = named(&out, "left");
            assert_eq!(left.cigar, REWRITTEN_LEFT, "{last}");
            assert_eq!(left.alignment_start, 148, "{last}");
        }
        let out = judged_correcting(contig.clone(), reads(), Some((1, 149)), corrected);
        assert_eq!(named(&out, "right").cigar, vec![CigarOp::Match(102)]);
        assert_eq!(named(&out, "left").cigar, vec![CigarOp::Match(102)]);
        // A ground that begins after the anchor does not hold the deletion either.
        let out = judged_correcting(contig.clone(), reads(), Some((150, 400)), corrected);
        assert_eq!(named(&out, "left").cigar, vec![CigarOp::Match(102)]);

        for last in [150, 155, 158] {
            let out = judged_on(contig.clone(), reads(), Some((1, last)));
            let left = named(&out, "left");
            assert_eq!(left.cigar, vec![CigarOp::Match(102)], "{last}");
            assert_eq!(left.alignment_start, 149, "{last}");
        }
    }

    /// `PVC_INDEL_READ_END_LEFT` names no correction unless it says one, and refuses a value
    /// that names none.
    #[test]
    fn the_left_end_corrections_are_off_unless_named() {
        let none = LeftEndCorrections::default();
        assert!(!none.ground_where_written && !none.fit_where_written);
        let named = |value: &str| LeftEndCorrections::parse(Some(value)).expect("a setting");
        assert_eq!(
            (
                named("fit").ground_where_written,
                named("fit").fit_where_written
            ),
            (false, true)
        );
        assert_eq!(
            (
                named("ground").ground_where_written,
                named("ground").fit_where_written
            ),
            (true, false)
        );
        assert_eq!(
            (
                named("ground+fit").ground_where_written,
                named("ground+fit").fit_where_written
            ),
            (true, true)
        );
        assert_eq!(LeftEndCorrections::parse(None), Ok(none));
        assert_eq!(LeftEndCorrections::parse(Some("off")), Ok(none));
        assert!(
            LeftEndCorrections::parse(Some("ground"))
                .expect("a setting")
                .ground_where_written
        );
        for refused in ["", "on", "Ground", "slid", "fit+ground", "ground,fit"] {
            let message = LeftEndCorrections::parse(Some(refused)).expect_err(refused);
            assert!(message.contains("PVC_INDEL_READ_END_LEFT"), "{message}");
        }
    }

    /// **A right end that carries a deletion inside a repeat and a substitution inside the
    /// same repeat is rewritten and keeps the substitution.** The molecule lacks one `A` of
    /// the run and has a `C` in it; the three reads that write the deletion show the `C` at
    /// 154. The right end, laid without the gap, shows it at 153. Laid with the deletion its
    /// `C` lies on 154, a substitution the sample carries, so the end fits and is rewritten.
    ///
    /// **The left end of the same molecule is not asserted here.** As aligned it shows the `C`
    /// at 154 like the reads that write the deletion. The rule tests the fit with the deletion
    /// moved to the far end of the run, which lays the `C` on 153, where no read shows it; the
    /// end does not fit and stays as aligned, although the rewrite it would be given puts the
    /// deletion after 149 and the `C` on 154. Described in the same report.
    #[test]
    fn a_right_end_keeps_a_substitution_inside_the_repeat_its_deletion_lies_in() {
        let contig = with_a_run(150..=159);
        let out = judged_on(
            contig.clone(),
            two_ends_at_a_deletion_in_a_run(&contig, b"AAACAAAAA"),
            None,
        );
        let right = named(&out, "right");
        assert_eq!(right.cigar, REWRITTEN_RIGHT);
        assert_eq!(right.differences, vec![(154, 1)]);
    }

    const FIT_WHERE_WRITTEN: LeftEndCorrections = LeftEndCorrections {
        ground_where_written: false,
        fit_where_written: true,
    };

    /// **With the correction, a left end beside a substitution inside the repeat is rewritten
    /// and keeps the substitution, as the right end is.** The reads of
    /// `a_right_end_keeps_a_substitution_inside_the_repeat_its_deletion_lies_in`: one `A` of
    /// ten deleted, and a `C` the three reads that write the deletion show at 154. The left
    /// end, as aligned, begins at 149 and shows the `C` at 154 too.
    ///
    /// - Without the correction the fit lays the read's bases with the deletion slid to the
    ///   end of the run, the `C` on 153, where no read shows it: no fit, and the end stays
    ///   `102M` from 149 with mismatches at 149, 150 and 154.
    /// - With it the fit lays them as the rewrite does: two bases to end at 149, the deletion,
    ///   and the bases of the run where the aligner put them, the `C` on 154. The end is
    ///   rewritten to `2M 1D 100M` from 148 and its one difference is the `C`.
    ///
    /// The `C` is a substitution the sample carries on the end as aligned as well. It lies on
    /// bases the rewrite does not move, so it does not speak for one reading over the other,
    /// and the end is rewritten, not clipped.
    #[test]
    fn with_the_correction_a_left_end_keeps_a_substitution_inside_the_repeat_of_its_deletion() {
        let contig = with_a_run(150..=159);
        let reads = || two_ends_at_a_deletion_in_a_run(&contig, b"AAACAAAAA");

        let out = judged_on(contig.clone(), reads(), None);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (149, vec![CigarOp::Match(102)])
        );
        let differs: Vec<u32> = (149..=160)
            .filter(|&p| left.seq[(p - 149) as usize] != contig[(p - 1) as usize])
            .collect();
        assert_eq!(differs, vec![149, 150, 154]);

        let out = judged_correcting(contig.clone(), reads(), None, FIT_WHERE_WRITTEN);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (148, REWRITTEN_LEFT.to_vec())
        );
        assert_eq!(left.differences, vec![(154, 1)]);
        let right = named(&out, "right");
        assert_eq!(right.cigar, REWRITTEN_RIGHT);
        assert_eq!(right.differences, vec![(154, 1)]);
    }

    /// **The same at an insertion.** The molecule has eleven `A` for the run's ten, and a `C`
    /// in it; three reads write the insertion after 149, where left-alignment puts it, and
    /// show the `C` at 154. The right end, laid without the gap, is rewritten to `90M 1I 13M`
    /// and keeps the `C`. The left end, laid without the gap from 139, shows the `C` at 154
    /// as aligned.
    ///
    /// - Without the correction the fit lays the read's bases with the insertion slid to the
    ///   end of the run, the `C` on 155: no fit, and the end stays as aligned.
    /// - With it the end is rewritten to `10M 1I 101M` from 140, the insertion after 149,
    ///   and keeps the `C` at 154.
    #[test]
    fn with_the_correction_a_left_end_keeps_a_substitution_inside_the_repeat_of_its_insertion() {
        let contig = with_a_run(150..=159);
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let molecule = |from: u32, to: u32| {
            let mut seq = at(from, 149);
            seq.extend_from_slice(b"AAAAACAAAAA");
            seq.extend(at(160, to));
            seq
        };
        let writer = |name: &str, from: u32, to: u32| {
            read(
                name,
                from,
                vec![
                    CigarOp::Match(150 - from),
                    CigarOp::Insertion(1),
                    CigarOp::Match(to - 149),
                ],
                molecule(from, to),
            )
        };
        let reads = || {
            vec![
                writer("writer1", 100, 200),
                writer("writer2", 95, 205),
                writer("writer3", 90, 210),
                read("right", 60, vec![CigarOp::Match(104)], molecule(60, 162)),
                read("left", 139, vec![CigarOp::Match(112)], molecule(140, 250)),
            ]
        };
        let rewritten_right = vec![
            CigarOp::Match(90),
            CigarOp::Insertion(1),
            CigarOp::Match(13),
        ];

        let out = judged_on(contig.clone(), reads(), None);
        let right = named(&out, "right");
        assert_eq!(right.cigar, rewritten_right);
        assert_eq!(right.differences, vec![(154, 1)]);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (139, vec![CigarOp::Match(112)])
        );

        let out = judged_correcting(contig.clone(), reads(), None, FIT_WHERE_WRITTEN);
        assert_eq!(named(&out, "right").cigar, rewritten_right);
        let left = named(&out, "left");
        assert_eq!(
            (left.alignment_start, left.cigar.clone()),
            (
                140,
                vec![
                    CigarOp::Match(10),
                    CigarOp::Insertion(1),
                    CigarOp::Match(101)
                ]
            )
        );
        assert_eq!(left.differences, vec![(154, 1)]);
    }

    /// **With the correction, a substitution the sample carries on the bases a rewrite would
    /// move still speaks for the end as aligned.** The run and the deletion of the tests
    /// above, without the `C`. Three reads without the deletion show `G` at 149, the base
    /// before the run, away from their ends. A read that begins at 149, laid without the gap,
    /// shows a mismatch at 149 that is that `G`: the sample carries the substitution and the
    /// deletion, the end fits both readings, and it is clipped past the run, with the
    /// correction as without it.
    #[test]
    fn with_the_correction_a_carried_substitution_before_the_indel_still_clips_a_left_end() {
        let mut contig = with_a_run(150..=159);
        contig[147] = b'G';
        contig[148] = b'T';
        let at = |from: u32, to: u32| contig[(from - 1) as usize..to as usize].to_vec();
        let mut reads = two_ends_at_a_deletion_in_a_run(&contig, b"AAAAAAAAA");
        for (name, from) in [("shown1", 100), ("shown2", 105), ("shown3", 110)] {
            let mut seq = at(from, from + 99);
            seq[(149 - from) as usize] = b'G';
            reads.push(read(name, from, vec![CigarOp::Match(100)], seq));
        }
        for corrections in [LeftEndCorrections::default(), FIT_WHERE_WRITTEN] {
            let out = judged_correcting(contig.clone(), reads.clone(), None, corrections);
            let left = named(&out, "left");
            assert_eq!(
                (left.alignment_start, left.cigar.clone()),
                (160, vec![CigarOp::SoftClip(11), CigarOp::Match(91)]),
                "{corrections:?}"
            );
        }
    }
}
