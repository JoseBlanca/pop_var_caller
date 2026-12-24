//! Open-record formation, merging, and widening — the
//! walker's central operation. See `doc/devel/specs/pileup_walker.md`
//! §"Open-record formation and merging".
//!
//! An open record is the in-flight version of a finished locus
//! ([`SampleLocusObservations`]): its REF span and allele list grow as the walker
//! folds events into it. When the walker confirms no future event
//! can touch the record (its footprint is fully behind the walker
//! per the closure rule), it converts the open record into the
//! finished locus and yields it.
//!
//! **No longer a verbatim copy.** Transcribed from the deleted caller's
//! `src/pileup/walker/open_record.rs`, then changed: among others, the reference is
//! reached through ng's [`RefSeq`] rather than the old `MultiChromRefFetcher`, and
//! through [`RefSeq::fetch_into`] rather than `fetch`, so `widen` writes into a
//! buffer this table owns instead of allocating a `Vec<u8>` per call.

use smallvec::SmallVec;

use crate::read::quality_errors::RecalibrationTable;
use crate::ref_seq::{RefSeq, RefSeqError};
use crate::types::ChainId;
use crate::types::{ContigId, GenomeRegion, Position, ReadGroupId};

use super::DEFAULT_MAX_RECORD_SPAN;
use super::active_read_set::ActiveReads;
use super::decompose::ReadEvent;
use super::errors::WalkerError;
use super::witnessed_ref::{WitnessedRefPositions, WitnessedRefRuns};
use crate::locus_generation::{
    LocusKind, LocusLen, ReadWitness, SampleLocusObservations, SequenceObservation,
    read_placed_left,
};

/// One read the clip rule ([`partial_rescore`](super::partial_rescore)) may look at: its id and
/// fragment in the walk, and the read itself. The walk builds one from a read still active and
/// from one it kept after the read left.
#[derive(Debug, Clone, Copy)]
pub(super) struct ClipRead<'a> {
    pub read_id: u32,
    pub chain_id: ChainId,
    pub read: &'a super::PreparedRead,
}

/// A read whose kept bases passed the fit test at one locus, waiting for the choice between
/// mates. Owned, so it can live in [`ClipEvidenceScratch`] across loci.
#[derive(Debug, Clone, Copy)]
struct ClipCandidate {
    read_id: u32,
    chain_id: ChainId,
    /// Already folded here as a partial read, or added from its clip alone.
    folded: bool,
    anchor: super::partial_rescore::Anchor,
    /// Where its kept bases sit in [`ClipEvidenceScratch::kept_bases`].
    bases_from: usize,
    bases_to: usize,
    /// The lowest base quality among its kept bases, clip included.
    min_q: u8,
    /// The read minted over its kept bases: the whole contribution of a read added from its
    /// clip, and the error a folded read's must be at least as bad as.
    minted: AlleleSupportStats,
    read_group: ReadGroupId,
    /// The read's class (`read_stray.md` §2).
    class: crate::read::read_class::ReadClassCode,
}

/// Working memory for [`OpenPileupRecord::add_clip_evidence`], kept by the walk across loci.
#[derive(Debug, Default)]
pub(super) struct ClipEvidenceScratch {
    before: Vec<u8>,
    after: Vec<u8>,
    bases: Vec<u8>,
    quals: Vec<u8>,
    gap_bases: Vec<u8>,
    gap_quals: Vec<u8>,
    fit_alleles: Vec<usize>,
    folded_chains: Vec<ChainId>,
    candidates: Vec<ClipCandidate>,
    kept: Vec<bool>,
    kept_bases: Vec<u8>,
}

/// Pre-allocated capacity for `OpenPileupRecord::folded_reads` —
/// sized for typical WGS coverage so the per-record fold doesn't
/// pay 4–5 grow reallocations as contributors accumulate.
/// Previously the largest remaining alloc site by bytes (228 MB
/// on `pileup_walker_multi_op/L=5000`); see L6 in
/// `ia/reviews/perf_pileup_2026-05-10.md`.
///
/// H1 in `ia/reviews/perf_pileup_2026-05-12.md` tried swapping
/// the `AHashMap` for a sorted `Vec<(u32, FoldedReadState)>` —
/// the cumulative bench regressed 1.3 % on the mean with four of
/// eight fixtures regressing 3–12 % (worst on `multi_op/5000`,
/// +11.8 %). The `Vec` doubled-on-grow past cap 32 inflated bytes
/// (131 MB AHashMap → 166 MB Vec) and the `Vec::remove` shift on
/// re-fold was more expensive than the AHashMap probe. Reverted;
/// keep the `AHashMap` shape until a smaller-than-AHashMap
/// container (e.g. an arena-pooled map or a perfect hash on
/// dense `read_id` ranges) can be evaluated.
const RECORD_FOLDED_READS_INITIAL_CAPACITY: usize = 32;

/// A record's per-read fold state, held as a `Vec` **ordered by `read_id`**.
///
/// # Why not a hash map, this time
///
/// It was an `AHashMap<u32, FoldedReadState>`, entered once per (read × record) — about
/// 113 million times over one tomato chromosome — and closing a record collected its
/// entries into a `Vec` and sorted them, because `q_sum` is an `f64` sum and hash order is
/// seeded per process. So the walk hashed on the way in and sorted on the way out, to end
/// up with the order its reads already arrived in.
///
/// They arrive in ascending `read_id` since the active set became a queue, so a first fold
/// is a `push` at the end and closing the record is a walk over the `Vec` in place: no
/// hash, no collect, no sort.
///
/// **The shape was tried before and reverted** (−3.2 % at 30×, **+16.4 % at 300×**), and
/// the reason it failed then is the reason it works now. Reads used to arrive in the
/// active set's `swap_remove` permutation, so a fold landing anywhere but the end forced
/// `Vec::insert` to shift the tail — at 300× that is ~300 entries moved per out-of-order
/// arrival. In `read_id` order the shift is reached only by a read that was silent at one
/// position of a record's footprint (in a deletion, or on an `N`) and speaks at a later
/// one, which is rare and confined to records that stay open across positions.
///
/// A first fold is still *checked* against the last key rather than assumed, and an
/// out-of-order arrival still inserts correctly — the order is a performance property
/// here, not a correctness one. What **is** load-bearing is that iteration is ascending by
/// `read_id`: that is the determinism guarantee `keyed_observations_counting` used to buy
/// with its sort.
#[derive(Debug, Default, Clone)]
pub(super) struct FoldedReads {
    /// Ascending by the `u32` key, which is the invariant every method below preserves.
    entries: Vec<(u32, FoldedReadState)>,
}

impl FoldedReads {
    fn with_capacity(capacity: usize) -> Self {
        Self {
            entries: Vec::with_capacity(capacity),
        }
    }

    /// Where `read_id` is, or where it would go: exactly `Vec::binary_search`'s answer,
    /// with the append case — a read arriving in order, which is nearly all of them —
    /// answered by one comparison against the last key.
    fn locate(&self, read_id: u32) -> Result<usize, usize> {
        match self.entries.last() {
            Some((last_id, _)) if *last_id < read_id => Err(self.entries.len()),
            None => Err(0),
            _ => self.entries.binary_search_by_key(&read_id, |(id, _)| *id),
        }
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    fn capacity(&self) -> usize {
        self.entries.capacity()
    }

    fn clear(&mut self) {
        self.entries.clear();
    }

    fn reserve(&mut self, additional: usize) {
        self.entries.reserve(additional);
    }

    fn contains_key(&self, read_id: u32) -> bool {
        self.locate(read_id).is_ok()
    }

    fn get(&self, read_id: u32) -> Option<&FoldedReadState> {
        let index = self.locate(read_id).ok()?;
        Some(&self.entries[index].1)
    }

    /// The state at a position [`locate`](Self::locate) returned, without asking again.
    fn at(&self, index: usize) -> Option<&FoldedReadState> {
        self.entries.get(index).map(|(_, state)| state)
    }

    /// Store `state` at a position [`locate`](Self::locate) returned for `read_id`, with
    /// the table unchanged in between — which is what lets the fold ask once and write
    /// once.
    fn store_at(&mut self, slot: Result<usize, usize>, read_id: u32, state: FoldedReadState) {
        match slot {
            Ok(index) => self.entries[index].1 = state,
            // The overwhelmingly common arrival: a read the record has not seen, with an id
            // above every id it has. No shift.
            Err(index) if index == self.entries.len() => self.entries.push((read_id, state)),
            Err(index) => self.entries.insert(index, (read_id, state)),
        }
    }

    fn get_mut(&mut self, read_id: u32) -> Option<&mut FoldedReadState> {
        let index = self.locate(read_id).ok()?;
        Some(&mut self.entries[index].1)
    }

    /// Store `state` under `read_id`, keeping the order. The fold itself goes through
    /// [`locate`](Self::locate) + [`store_at`](Self::store_at) so it pays for one search;
    /// this is the form fixtures build a table with, and the clip rule
    /// ([`OpenPileupRecord::add_clip_evidence`]) puts a read back with.
    fn insert(&mut self, read_id: u32, state: FoldedReadState) {
        let slot = self.locate(read_id);
        self.store_at(slot, read_id, state);
    }

    fn remove(&mut self, read_id: u32) -> Option<FoldedReadState> {
        let index = self.locate(read_id).ok()?;
        Some(self.entries.remove(index).1)
    }

    /// The folded reads, ascending by `read_id`.
    fn iter(&self) -> impl Iterator<Item = (u32, &FoldedReadState)> {
        self.entries
            .iter()
            .map(|(read_id, state)| (*read_id, state))
    }

    fn keys(&self) -> impl Iterator<Item = u32> {
        self.entries.iter().map(|(read_id, _)| *read_id)
    }

    fn values_mut(&mut self) -> impl Iterator<Item = &mut FoldedReadState> {
        self.entries.iter_mut().map(|(_, state)| state)
    }
}

/// The support one allele bucket has accumulated — **ng's own**, and production's
/// `AlleleSupportStats` **minus
/// `placed_start`**.
///
/// `placed_left` stays because something computes on it: the read-position half of the
/// artifact correction (`calling_quality.md` §6.2). `placed_start` was merged, serialised and
/// printed by the `psp-to-pileup` dump and read by **nothing that computes** (spec §6,
/// arch §3).
///
/// # `placed_start` is gone, and this is where it went
///
/// It was reconstructed at the `PileupRecord` boundary through Milestone A, from a per-read
/// flag on [`FoldedReadState`], so the stage-1 differential could keep comparing every field
/// of every record while A2–A5 changed the fold underneath it. **B2 removed that boundary**
/// and both went with it. The removal is recorded here, which is what keeps a deliberate
/// absence distinguishable from the oversight the Milestone A review found; the projection in
/// `parity.rs` that also named it went at promotion step C1.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct AlleleSupportStats {
    /// Number of supporting reads for this allele in this record.
    pub num_obs: u32,
    /// `Σ max(ln(P_err_BQ_BAQ), ln(P_err_MQ))` over supporting reads.
    pub q_sum: f64,
    /// Reads on the forward strand among `num_obs`.
    pub fwd: u32,
    /// Reads with at least as much of their span left of this record's anchor as right of it
    /// ([`read_placed_left`], freebayes' `placedLeft`).
    pub placed_left: u32,
    /// Reads whose lowest base quality inside the record is below
    /// [`LOW_BASE_QUALITY_BELOW`](crate::locus_generation::LOW_BASE_QUALITY_BELOW).
    pub low_quality: u32,
    /// Σ mapping quality over supporting reads.
    pub mapq_sum: u32,
    /// Σ mapq² over supporting reads.
    pub mapq_sum_sq: u64,
    /// The supporting reads' chances of having been placed here from elsewhere, pooled
    /// ([`MisplacementSums`](crate::types::MisplacementSums)).
    pub misplacement: crate::types::MisplacementTally,
}

/// How the reads folded into one finished record witnessed it — the tally
/// [`OpenPileupRecord::finalise_recycling`] produces on its way past every
/// [`FoldedReadState`], resolving [`witness_of`] once against the **final**
/// footprint.
///
/// **Counts rather than the per-read runs themselves.** Since B2 the runs live on
/// the emitted [`SampleLocusObservations`], one per observation, and these counts
/// survive as the per-record census — both call sites in `genome_walk` discard
/// them, and what reads them is this module's tests and `finalise`'s own
/// `debug_assert`. What they pin is the **resolution point**: a witness read at
/// fold time is measured against a footprint the record may still outgrow, so A4
/// resolves it here, once, against the final one.
///
/// *Until the witness-representation review this doc said "only until B2 —
/// `finalise` still returns production's `PileupRecord`". B2 landed, and the return
/// has been `(SampleLocusObservations, RecordWitnessCounts)` since.*
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct RecordWitnessCounts {
    /// Folded reads that witnessed every position of the final footprint.
    pub reads_complete: u32,
    /// Folded reads that witnessed some of it but not all — one run of positions, or
    /// several with holes between them (C3).
    pub reads_partial: u32,
    /// Reads that covered this record and yielded **no observation at all** — they
    /// witnessed nothing inside the footprint (spec §1 goal 2). The size of
    /// [`OpenPileupRecord::reads_without_observation`], which is a set of read ids
    /// precisely so this number cannot be inflated by the footprint's length.
    ///
    /// **C3 narrowed it**: a read whose witness had a hole used to land here and now
    /// arrives as an observation carrying two runs.
    pub reads_without_observation: u32,
    /// Reads a depth cap truncated at **every** position of this record's footprint where
    /// they had events, so they folded nowhere — see
    /// [`OpenPileupRecord::reads_discarded_by_cap`] for why that is the quantity rather
    /// than "how often this record's columns were truncated".
    pub reads_discarded_by_cap: u32,
    /// Folded reads whose witness is **more than one run** — a read blind in the middle of
    /// this footprint, which is the case C3 stopped discarding and the whole reason for the
    /// witnessed-set representation. A subset of `reads_partial`.
    pub reads_with_holed_witness: u32,
    /// The positions inside those holes, summed over the reads: for each holed read, the
    /// distance from its first witnessed position to its last, minus what it actually
    /// witnessed.
    pub hole_positions: u32,
}

/// How much of the finished record a read witnessed, in **locus positions**.
///
/// Resolved once, at [`finalise_recycling`](OpenPileupRecord::finalise_recycling), from the read's
/// `witnessed` extent against the record's **final** footprint — never during the
/// fold, when that footprint is not yet known. A read that was a complete witness
/// when it folded becomes `Partial` after a later widen **with nothing about the
/// read having changed**, and there is no re-fold that would notice: the read may
/// have expired long before the record closed, since `expire_passed` touches no
/// open record (spec §4, §6).
///
/// The extent is **clamped into the footprint at both ends** before it is measured. That is
/// not belt-and-braces: `events_overlapping` does not clip a deletion, so a deletion
/// anchored before the record comes back whole and its run can reach past the record's end
/// (spec §8). `apply_events_into` already intersects for the extent it stores, and this
/// repeats it so a wrong `offset_in_locus` cannot arrive by another route — the two numbers
/// are only ever wrong quietly.
///
/// The clamp was **one-sided** as first written: the left edge was pulled up to
/// `record_pos` but never pushed down to `record_end_exclusive`, so an extent lying entirely
/// right of the footprint yielded an `offset_in_locus` past the end of the locus paired with
/// `positions_covered: 0` — a run of no positions, which both [`WitnessedRefPositions`] and
/// [`ReadWitness`] document as not existing. Unreachable from the fold today, because a
/// read that witnessed nothing inside a record does not fold into it; the `debug_assert`
/// says so, and the clamp means a future caller gets a truthful answer rather than that one.
///
/// # Every run is clamped, never the extent that encloses them
///
/// The input is a *set* of runs, and C2's whole content is that the clamp is applied **per
/// run**. Clamping the enclosing extent instead — first run's start against last run's end —
/// type-checks, is exact for a one-run witness, and swallows the hole in every other case:
/// the read is credited with the positions between its runs, which is the fabrication this
/// milestone exists to remove
/// ([Milestone B review](../../../../doc/devel/reports/reviews/ng_locus_witness_representation_b_2026-07-30.md) M3).
/// It is why the type offers no `start()` / `end_exclusive()` to reach for.
///
/// The sets that make it matter arrive from C3, which stopped the fold discarding a witness
/// with a hole. On DNA-seq there are none — zero in 225 million event-folds — so this is
/// written for the RNA-seq case and costs nothing on the one it is measured over.
///
/// # The `u16` narrowing is bounded by config, not by a constant
///
/// Runs are expressed in `u16`, and the narrowing is a `try_from` that panics rather than a
/// cast that clamps — see the note at the conversion. **An earlier version of this comment
/// claimed saturation was unreachable
/// because "production's `max_record_span` is 5000". That is the wrong bound**: the cap is
/// `--max-record-span`, an unbounded `u32` CLI flag, so a caller could configure a footprint
/// wider than `u16::MAX` and a partial witness inside it would report a truncated
/// `positions_covered` with no error.
///
/// **Settled: `PileupGeneratorConfig` caps `max_record_span` at `u16::MAX` and rejects more
/// (owner, 2026-07-29).** The cap costs nothing real — a locus is at most ~100 bp, and a
/// 5,000 bp record is already unreachable with Illumina reads, so the existing default is
/// generous by fifty-fold and this ceiling by six hundred. Widening the run to `u32` would
/// touch the shared locus type and the STR generator that also mints witnesses, to buy a range
/// no data can occupy. **This is the one knob where ng's constant is not simply production's**
/// — inheriting it "by name" would inherit the hazard.
///
/// So the `debug_assert` below restates an envelope
/// [`PileupGeneratorConfig::check`](super::generator::PileupGeneratorConfig::check) already
/// **enforces**, by rejecting a `max_record_span` above
/// [`MAX_RECORD_SPAN_CEILING`](super::generator::MAX_RECORD_SPAN_CEILING) before any locus is
/// walked. The assertion is what makes the two statements provably the same one.
pub(super) fn witness_of(
    witnessed: &WitnessedRefPositions,
    record_pos: u32,
    record_end_exclusive: u32,
) -> ReadWitness {
    // Ordered before it is measured: `record_end_exclusive.saturating_sub(record_pos)` reads
    // `0` on an inverted footprint, so the width check below would wave one through and the
    // failure would surface inside `u32::clamp` as "min > max" naming neither the record nor
    // the read (Milestone C review, F4).
    debug_assert!(
        record_pos <= record_end_exclusive,
        "inverted record footprint {record_pos}..{record_end_exclusive}",
    );
    debug_assert!(
        record_end_exclusive.saturating_sub(record_pos) <= u32::from(u16::MAX),
        "record footprint {record_pos}..{record_end_exclusive} is wider than a `u16` run can \
         describe; `max_record_span` needs a ceiling (C1)",
    );
    // Each run intersected with the footprint and rebased onto the locus, half-open. A run lying
    // wholly outside collapses to nothing and is dropped rather than becoming a run of no
    // positions — which is what `first < past_last` says, and **the filter is load-bearing**:
    // `from_witnessed_runs` answers `None` for the whole set on a run whose start is not before
    // its end, because that shape is a caller's mistake rather than a state (a transposed
    // offset/length pair). Handing it `(x, x)` would turn a wholly-outside run into a panic here.
    //
    // The clamp of each run's **right** edge is, since D3, also done by that constructor against
    // the locus length — so what this one still buys is the `u16::try_from` below: without it a
    // deletion reaching more than 65,535 positions past the anchor would panic rather than be
    // cut, and `events_overlapping` returns a deletion whole (spec §8).
    //
    // **The narrowing is a `try_from`, not a `LocusLen`.** Neither offset is a locus
    // *length*, and minting a `LocusLen` to borrow its saturating cast used the type as the
    // opposite of what its own doc says it exists for — two same-shaped `u16` quantities kept
    // apart so they cannot be transposed — while silently clamping where spec §3.4 asks for
    // an error or an assertion (Milestone C review, F3). The width the assertions above pin
    // is what makes the conversion infallible, and `PileupGeneratorConfig::check` is what
    // makes *that* true before any locus is walked.
    // FAST PATH — one run that already spans the whole footprint is `Complete`, and that is
    // 1,646,289 of 1,647,161 witnesses on HG002 chr1. It clamps to `0..width`, which is
    // exactly the shape `from_witnessed_runs` calls complete; short-circuiting skips three
    // `SmallVec` builds, a `sort_unstable` and a merge pass.
    {
        let width = record_end_exclusive.saturating_sub(record_pos);
        let mut runs = witnessed.runs();
        if runs.len() == 1 && width > 0 && width <= u32::from(u16::MAX) {
            // PANIC-FREE: `len() == 1` on an `ExactSizeIterator`.
            let (start, end) = runs.next().expect("exactly one run");
            if start <= record_pos && end >= record_end_exclusive {
                return ReadWitness::Complete;
            }
        }
    }
    let clamped: SmallVec<[(u16, u16); 2]> = witnessed
        .runs()
        .filter_map(|(start, end)| {
            let first = start.clamp(record_pos, record_end_exclusive);
            let past_last = end.clamp(first, record_end_exclusive);
            (first < past_last).then(|| {
                let offset = |position: u32| {
                    u16::try_from(position - record_pos).unwrap_or_else(|_| {
                        panic!(
                            "position {position} sits {} past the anchor of a footprint \
                             {record_pos}..{record_end_exclusive} that a `u16` run must \
                             describe; the config gate should have rejected this span",
                            position - record_pos,
                        )
                    })
                };
                (offset(first), offset(past_last))
            })
        })
        .collect();

    // PANIC-FREE, and the argument is the fold's, not this function's: every run stored on a
    // read is clipped into `[record_pos, record_end)` by `apply_events_into` at the moment it
    // folds, a record's anchor never moves, and a widen only extends the right — so no run
    // can lie outside the *final* footprint, and the clamp above can never empty the set. It
    // is kept because `events_overlapping` returns a deletion whole, so a run reaching past
    // the record arrives by that route and must be cut rather than believed (spec §8).
    //
    // The message names the runs and the footprint, because the bare invariant does not tell
    // a maintainer *which* of the two is wrong (Milestone C review, F4).
    //
    // **`Complete` versus `Partial` is `ReadWitness`'s decision, not this function's** (D3).
    // This is the caller that states *positions* rather than a reach, so it is the one allowed
    // to ask for the completeness test — and the test itself lives on the type, in one place,
    // beside the reach constructors that must never make it. What stays here is the part that
    // is genuinely the fold's: intersecting each run with the footprint and rebasing reference
    // positions onto the locus. The constructor's own clamp is then a no-op on this input,
    // since the loop above has already put every run inside `0..width`.
    //
    // **The `LocusLen` is honest, and this is not F3 coming back.** That finding was about
    // narrowing run *offsets* through a type that means "a locus length"; the width of a
    // finalised footprint **is** this locus's length — `finalise` emits the region
    // `record_pos ..= record_end_exclusive - 1`, whose `len()` is exactly this difference — so
    // the two are the same quantity.
    //
    // `LocusLen::from_positions` saturates at `u16::MAX`, so the delegated comparison is the
    // pre-D3 one **for every footprint the config gate admits, which is every footprint there
    // is**: `PileupGeneratorConfig::check` rejects a `max_record_span` above
    // `MAX_RECORD_SPAN_CEILING` = `u16::MAX`, and the width `debug_assert` above restates it. A
    // 65,536-wide footprint would be the one place the two disagree — a read covering 65,535 of
    // it would saturate to `Complete` — and it cannot be built. (Milestone D behaviour review,
    // which measured the disagreement rather than assuming it away.)
    let locus_len = LocusLen::from_positions(u64::from(record_end_exclusive - record_pos));
    ReadWitness::from_witnessed_runs(clamped, locus_len).unwrap_or_else(|| {
        panic!(
            "every run of {witnessed:?} fell outside the footprint \
             {record_pos}..{record_end_exclusive}, but a read that witnessed nothing inside a \
             record does not fold into it",
        )
    })
}

/// **The identity of one emitted observation** — what makes two reads the same observation.
///
/// Three parts, and the two ng adds are the point (spec §6): the bases a read showed;
/// **how much of the locus it witnessed**, because a complete witness and a partial one
/// of the same bases are different evidence; and **which read group it came from**,
/// because a per-chemistry model needs the allele × group cross *with its quality
/// moments*, which a per-group count beside one merged observation cannot give.
///
/// **Only the bases are decidable while the record is open.** Coverage is relative to a
/// footprint that grows until the record closes (A4), so the fold keys its buckets on
/// bases alone and the full identity is realised at `finalise` — which is where arch §1.2
/// puts it. That is why observations are re-derived *per read* rather than read off the per-bucket
/// totals: the witness and the group are facts about a read, not about a bucket.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ObservationKey {
    pub bases: Vec<u8>,
    pub read_witness: ReadWitness,
    pub read_group: ReadGroupId,
}

/// One read's class contribution, under its pair's chain id (the fingerprint prototype).
#[derive(Debug, Clone, Copy)]
pub(super) struct ChainClass {
    pub chain_id: crate::types::ChainId,
    pub class: crate::read::read_class::ReadClassCode,
    pub reads: u32,
    pub mapq_sum: u32,
    pub misplacement: crate::types::MisplacementTally,
}

/// One observation of a finished record, accumulated across the reads that share its
/// [`ObservationKey`].
#[derive(Debug, Clone)]
pub(super) struct KeyedObservation {
    pub key: ObservationKey,
    pub support: AlleleSupportStats,
    /// The same reads by read class (`read_stray.md` §3.4), built beside `support` from each
    /// read's contribution.
    pub classes: crate::read::read_class::ReadClassTally,
    /// **Each read's class contribution with its pair's chain id**, kept only while the
    /// fingerprint prototype is on (`PVC_FINGERPRINT_OWN`, `read_stray.md` §3.5), so the split
    /// can be rebuilt with fingerprinted pairs moved; empty otherwise, and then never allocated.
    pub chain_classes: Vec<ChainClass>,
    /// **The chain ids of every read in this observation** — the reads that agreed with the
    /// reference included (the owner's ruling of 2026-08-17).
    ///
    /// **What changed, and why the old rule could not survive.** Both production and ng
    /// used to withhold the id of a read that matched the reference — production by
    /// position (`allele_index == 0`, the REF bucket), ng per read, since observations
    /// split by witness and by read group and a reference-matching read can sit in a
    /// *partial* observation whose bases never compare equal to the reference's. The
    /// argument for withholding was that an id marks which haplotype a read came from and
    /// the reference is the default, so a default needs no tag.
    ///
    /// **The cohort merge needs the id to answer a different question: was this read
    /// here?** When a cohort locus spans several of a sample's records, a read's allele
    /// over that locus is whatever it showed at each of them — and a read that agreed with
    /// the reference at one of them had to be told apart from a read that never reached it.
    /// Without an id those two are the same absence, and the merge would either invent a
    /// reference stretch the read never saw or throw the read away
    /// (`doc/devel/ng/impl_plan/cohort_merge.md` B0).
    ///
    /// **The cost is real and was accepted rather than avoided**: an identifier per read
    /// per position, over the whole genome rather than at the positions where something
    /// varies. It is a departure from production.
    pub chain_ids: Vec<ChainId>,
}

/// One in-flight allele bucket inside an `OpenPileupRecord`.
///
/// The bucket's `chain_ids` are *not* tracked here — they are
/// derived from `OpenPileupRecord::folded_reads` at `finalise()`
/// time. Storing them on the bucket and the fold state in parallel
/// invites the two to drift on re-fold (a read leaving a bucket
/// needs both its scalar contribution and its chain id removed —
/// historically only the scalars were subtracted, leaving stale
/// chain ids behind on `num_obs == 0` buckets). Projection at
/// emit time is impossible to drift by construction.
#[derive(Debug, Clone)]
pub(super) struct OpenAllele {
    pub seq: Vec<u8>,
    pub support: AlleleSupportStats,
}

impl OpenAllele {
    fn new(seq: Vec<u8>) -> Self {
        Self {
            seq,
            support: AlleleSupportStats::default(),
        }
    }
}

/// One in-flight per-position record. Its REF span is
/// `alleles[0].seq.len()`; no separate `ref_span` field is stored.
/// `alleles[0]` is always REF — its `seq` field is the canonical
/// reference sequence under the record's footprint and is the only
/// place those bytes are stored.
#[derive(Debug, Clone)]
pub(super) struct OpenPileupRecord {
    pub chrom_id: u32,
    /// 1-based anchor position.
    pub pos: u32,
    pub alleles: Vec<OpenAllele>,
    /// Per-read fold state — the contribution this record currently
    /// holds for each read that has folded into it. Used to enforce
    /// "fold each (record, read) pair exactly once" across walker
    /// steps: at re-fold time the previous contribution is
    /// subtracted from its old bucket before the new contribution is
    /// added to the new bucket. Without this state, a read with
    /// Match events at every position inside an open record's
    /// footprint would be re-folded once per walker step inside
    /// that footprint, multiplying every five-scalar value by
    /// `ref_span` (B1 in `ia/reviews/pileup_2026-05-06.md`).
    ///
    folded_reads: FoldedReads,
    /// **How far a read must reach before it can tell this record's alleles apart**, when that
    /// is further than the footprint: 1-based, exclusive. `0` when it is not.
    ///
    /// An indel's record reaches its right-most placement ([`indel_record_span`]), so a read
    /// that stops inside the repeat does not cover the record and is a partial observation. But
    /// the footprint is stopped at the region's last base ([`clamped_to_region`]), and a region
    /// ends where repeat ground begins — exactly where the indel goes on sliding. A read that
    /// stops past the clamped end and short of the slide's covers the footprint, so it would be
    /// a complete observation of the reference although it could not have shown the indel. At
    /// GIAB HG004 chr10:68636979 (`CGTTGT>C` sliding into a `(TG)n` tract) the mapper clips every
    /// carrier read where the two haplotypes first differ, which is two bases past the clamp: 16
    /// of the 39 reference reads this record counted at 300×, and 3 of 3 at 30×, where they made
    /// the homozygous deletion `0/1`.
    ///
    /// The footprint keeps the clamp — the bases past it are the next region's — and this keeps
    /// the end the evidence needs. A read that covers the footprint but whose alignment stops
    /// short of it is not counted at this record (`keyed_observations_counting`).
    ///
    /// **Taken only from a slide two reads or more carry** ([`Self::slide_ends`]), so one read with
    /// an odd insertion cannot set reads aside for everyone. A guard, not a measured fix: what
    /// went wrong at GIAB HG004 chr10:4848077 was many reads' stutter deletions of the next
    /// tract, which `process_position` now leaves out because they change no base of the region.
    evidence_end_exclusive: u32,
    /// Each distinct end a clamped slide asked for at this record, with how many reads asked for
    /// it; resolved into `evidence_end_exclusive` when the record closes.
    slide_ends: SmallVec<[(u32, u32); 2]>,
    /// **The left-hand counterpart**: the first base a read's alignment must cover, 1-based, when
    /// that is before the record's anchor; `0` when it is not. Set by a claimed junction
    /// insertion ([`claimed_junction_insertion`]), whose record starts one base after the
    /// insertion's anchor, so a read starting on the region's first base covers the record but
    /// may have started inside the inserted copies. At GIAB HG002 chr22:36082092 in a simulated
    /// homozygote at 200×, 11 carrier reads starting inside the `GA` run were complete reference
    /// observations.
    evidence_start: u32,
    /// **The reads barred from this record because their mate already stands for the
    /// pair here** — an indel mate-overlap loser, kept out for the record's whole life
    /// rather than for the one position it lost at.
    ///
    /// # Why the walk's own removal is not enough
    ///
    /// A read pair is one molecule and leaves one observation on a record. Where two
    /// mates both report an indel at one reference position, the walk settles it there
    /// and drops the loser from that position's contributors
    /// (`genome_walk::resolve_mate_overlap_at_pos`). That was a complete answer while
    /// every indel record was one position wide: the anchor *was* the record, and the
    /// loser had nowhere else to arrive.
    ///
    /// **A record several positions wide gives it somewhere.** At the next position of
    /// the same record the loser is an ordinary matching read, so nothing drops it — and
    /// the window it folds is pulled from its own cursor across the whole record, so it
    /// carries the indel it just lost with. The pair is then counted twice, and
    /// `folded_reads` cannot catch it because the two mates are two read ids.
    ///
    /// **Scoped to the records the contest's position affected, and to no others.** Two
    /// mates can legitimately hold two observations on one record when they report
    /// *different* evidence — `parity::a_deletion_anchored_before_its_record_contributes_none_of_the_bases_it_deleted`
    /// has exactly that, one mate matching across the record's first four positions and
    /// the other resuming past its own deletion — and a bar keyed on the pair rather than
    /// on the contested position would delete one of them. The walk contested those two
    /// at a different position, belonging to a different record, and this list is empty
    /// here.
    ///
    /// Surfaced by widening insertion records (`record_span`, 2026-09-11); never specific
    /// to insertions, since a deletion's record has always been several positions wide.
    mate_overlap_losers: SmallVec<[u32; 1]>,
    /// The reads that covered this record and witnessed **nothing** inside it — every
    /// position of their window masked, `N`, or otherwise silent, so there is no
    /// observation to emit (spec §1 goal 2).
    ///
    /// **Narrowed to that at C3, and the field's name became true.** It also held reads
    /// whose witness had a *hole* in it — an interior `N`, a ref-skip — because one
    /// `Partial` run could not describe two stretches honestly. Those reads are now
    /// recorded with a two-run witness instead of discarded, which is the change this
    /// milestone exists for; what stays here is the class the name always described.
    ///
    /// **A set of read ids, and that is the whole point of the field (spec §4).**
    /// The no-observation path is reached at *every* position the record is affected
    /// at, so a counter incremented there would multiply by the footprint length —
    /// the same once-per-record-not-once-per-position bug the subtract-then-add
    /// mechanism exists to prevent, on the one path with no inherited test to catch
    /// it. Membership is idempotent; the count is taken at `finalise`.
    ///
    /// **It may now be unreachable on this path entirely — recorded, not acted on.** The
    /// Milestone C review traced the two ways in and found both closed: `process_position`
    /// skips a contributor whose event window is empty, and `refold_live_reads` only visits
    /// reads already folded, whose window over a *widening* record only grows. Every event
    /// that survives `events_overlapping` clips to a non-empty run, so `apply_events_into`
    /// cannot answer "nothing witnessed". If that holds, this counter is structurally zero
    /// on the generic path and the class it names — a read that covered a locus and said
    /// nothing usable — is real but arrives by no route the walk currently has.
    ///
    /// Left standing rather than removed: **spec §6 already owns the question** ("whether
    /// `reads_without_observation` survives at all"), and its answer needs comparing this
    /// against `reads_silent_over_footprint`, which counts the run-level version and is a
    /// different measurement. Deleting a counter on a reachability argument, without the
    /// comparison the spec asks for, is how a real class stops being counted.
    ///
    /// A `Vec` rather than a hash set for the same reason, from the other side: an empty
    /// `Vec` costs no allocation on a path that runs once per covered base and, if the
    /// argument above holds, never fills.
    ///
    /// *Invariant: membership is monotone.* The window's left edge is the record's anchor
    /// and never moves; widening only extends the right, so a read's event window over the
    /// record only grows. A read that witnessed nothing therefore cannot start witnessing
    /// something on a re-fold — asserted in `fold_read_into_record` rather than handled,
    /// because a removal path would be code no input can reach. (Before C3 the same
    /// invariant was argued the other way round: a *hole* inside the footprint stays a hole.
    /// The conclusion is unchanged; the reason is now the simpler one.)
    reads_without_observation: Vec<u32>,
    /// The reads a depth cap truncated at some position of this record's footprint —
    /// **candidates for `reads_discarded_by_cap`, not the count itself** (spec §6).
    ///
    /// # Why the obvious per-record count is wrong, and this is the correction
    ///
    /// Production counts `column_depth_truncations` on `RunSummary`: *positions* truncated,
    /// run-wide. A read can be truncated at one position of a footprint and survive at
    /// another, and **if it folds at all it folds with its whole window**, so its evidence
    /// is not subsampled. Counting truncation events per record would therefore flag
    /// records whose support is complete.
    ///
    /// What the locus type wants is "*the support counts are a subsample, not the depth*":
    /// **reads that had events inside this footprint and were truncated at every position
    /// where they did, so folded nowhere.** That is why this is a membership list resolved
    /// at `finalise` against `folded_reads` rather than a counter — a read here that folded
    /// later is not discarded, it is present.
    ///
    /// **The cap truncates in the walk, before any record is identified**, so these ids are
    /// plumbed in from `genome_walk` rather than discovered here. Two cases have no clean
    /// answer and are recorded rather than solved: a read truncated where no record is open
    /// is unattributable to any locus, and a truncated read carrying a *deletion* would have
    /// widened a record — so dropping it changes the footprint, and with it every other
    /// read's witness.
    reads_discarded_by_cap: Vec<u32>,
}

/// Record `read_id` as having yielded no observation in this record, once.
///
/// Linear membership over a `Vec`: see [`OpenPileupRecord::reads_without_observation`]
/// for why the population is small enough that this beats a set that allocates.
fn note_no_observation(reads_without_observation: &mut Vec<u32>, read_id: u32) {
    if !reads_without_observation.contains(&read_id) {
        reads_without_observation.push(read_id);
    }
}

/// What a single read currently contributes to one bucket of one
/// open record. Carries enough state to subtract the contribution
/// cleanly when the read re-folds (e.g. on widening that grows the
/// haplotype seq under the record). `chain_id` is also stored here
/// so the per-bucket chain id set can be projected at `finalise()`
/// time straight from the current fold state — see [`OpenAllele`].
///
/// **No longer `Copy` since C1**, because `witnessed` is a set rather than two `u32`s.
/// The re-place in [`refold_live_reads`] used to lift the whole state out with a `*`; it
/// now copies the four scalar facts out of a borrow and **refills the witness in place**,
/// which is what keeps a widen from allocating for a read whose witness has spilled.
#[derive(Debug, Clone)]
struct FoldedReadState {
    allele_index: usize,
    contribution: AlleleSupportStats,
    chain_id: ChainId,
    /// The read group this read was prepared in — part of the observation's
    /// identity from B1 on, so a per-library model gets the allele × group cross
    /// *with its quality moments* rather than a count beside a merged
    /// observation (spec §6). Copied off the contributor like the fields around
    /// it; ng's [`PreparedRead`](super::PreparedRead) carries it, so nothing here
    /// reconstructs anything.
    ///
    /// It carried an `#[expect(dead_code)]` until the widen re-place began rebuilding the
    /// whole state from an exhaustive destructure, which reads it — so the backstop
    /// **fired**, as designed, and was removed rather than downgraded to an `allow`. Being
    /// read is not the same as being *used*: **B1 still owes making it part of the bucket
    /// key**, and until then it is carried through the fold without changing any answer.
    read_group: ReadGroupId,
    /// The positions this read actually witnessed inside the record — the union
    /// of its event footprints, **not** its alignment span. The span is blind to
    /// `N`, adaptor-masked, ref-skipped and dropped-indel positions, all of which
    /// production fills from the reference (spec §6).
    ///
    /// Held in **absolute reference coordinates**, not relative to the footprint:
    /// the bucket a read folds into is chosen from its bases, which are fixed at
    /// fold time, while its witness is relative to a footprint that is not.
    /// Coverage is therefore resolved once, at `finalise()`, against the record's
    /// **final** footprint — by which time the read may be long gone, since
    /// `expire_passed` touches no open record (spec §4).
    ///
    /// **A1 fills this with the record's whole footprint**, which is precisely
    /// what production's fill assumes every folded read witnessed — so this step
    /// changes no answer. A2 replaces it with the extent the events actually
    /// cover, and that is where the answers move.
    ///
    /// **A3 keeps it current across a widen** (owner, 2026-07-29): `refold_live_reads`
    /// re-places every live folded read and rewrites this field, so a read sitting inside
    /// its own deletion at the widening position no longer carries an extent measured
    /// against a footprint the record has outgrown. A4 resolves `ReadWitness` from it,
    /// and would otherwise have reported a wrong depth with no error.
    ///
    /// **C1 widened it from one run to a set** ([`WitnessedRefPositions`]). Nothing it can
    /// hold has changed yet — `apply_events_into` still refuses a witness with a hole in it,
    /// so every set here holds exactly one run — but the field can now *say* two, which is
    /// what C3 needs before it can stop discarding the read that saw them.
    witnessed: WitnessedRefPositions,
    /// One past the last reference base the read's alignment covers, 1-based — how far it
    /// reached, which `witnessed` cannot say because it is clipped to the record. Compared
    /// against [`OpenPileupRecord::evidence_end_exclusive`]; a fact about the read, so a widen
    /// does not change it.
    aligned_end_exclusive: u32,
    /// The first reference base the read's alignment covers, 1-based — the left-hand
    /// counterpart of `aligned_end_exclusive`, compared against
    /// [`OpenPileupRecord::evidence_start`].
    aligned_start: u32,
    /// The read's class (`read_stray.md` §2): which entry of its observation's
    /// [`ReadClassSplit`](crate::read::read_class::ReadClassSplit) its contribution goes to. A
    /// fact about the read, so a widen does not change it.
    class: crate::read::read_class::ReadClassCode,
}

impl OpenPileupRecord {
    /// Open a fresh record at `pos` with the given initial REF
    /// sequence. The REF allele bucket is created up front (with
    /// zero observations) so the `alleles[0] == REF` invariant
    /// holds from the very start. The REF bytes are moved into the
    /// REF bucket — there is no separate copy on the record.
    ///
    /// **Tests only.** The walk opens records through
    /// [`with_fold_capacity`](Self::with_fold_capacity) so the fold table starts at the
    /// sample's observed coverage; a test that folds three reads has nothing to learn from
    /// coverage, and reading `new(chrom, pos, seq)` at a test site is worth keeping.
    #[cfg(test)]
    fn new(chrom_id: u32, pos: u32, ref_seq: Vec<u8>) -> Self {
        Self::with_fold_capacity(chrom_id, pos, ref_seq, RECORD_FOLDED_READS_INITIAL_CAPACITY)
    }

    /// As [`with_fold_capacity`](Self::with_fold_capacity), built on the containers a
    /// previously closed record handed back rather than on fresh ones.
    ///
    /// The fold table arrives already emptied and already sized by
    /// [`OpenPileupRecordTable::recycle`], which is the only producer of a
    /// [`RecordStorage`]; this only tops it up if the sample has got deeper since.
    fn on_storage(
        chrom_id: u32,
        pos: u32,
        ref_seq: Vec<u8>,
        storage: RecordStorage,
        fold_capacity: usize,
    ) -> Self {
        let RecordStorage {
            mut alleles,
            mut folded_reads,
        } = storage;
        debug_assert!(
            alleles.is_empty() && folded_reads.is_empty(),
            "recycled storage must arrive empty: {} buckets, {} folded reads",
            alleles.len(),
            folded_reads.len(),
        );
        alleles.push(OpenAllele::new(ref_seq));
        let already = folded_reads.capacity();
        if already < fold_capacity {
            folded_reads.reserve(fold_capacity - already);
        }
        Self {
            chrom_id,
            pos,
            alleles,
            reads_without_observation: Vec::new(),
            reads_discarded_by_cap: Vec::new(),
            folded_reads,
            evidence_end_exclusive: 0,
            slide_ends: SmallVec::new(),
            evidence_start: 0,
            mate_overlap_losers: SmallVec::new(),
        }
    }

    /// As `new` (tests only), with room reserved for `fold_capacity` folded reads.
    ///
    /// The walk uses this, when no closed record's containers are spare, so a record's fold
    /// table starts at the size the last closed record needed instead of a fixed guess; see
    /// [`OpenPileupRecordTable::learn_fold_size_from`]. `new` remains the form tests build
    /// records with, since a test that folds three reads has nothing to learn from.
    fn with_fold_capacity(chrom_id: u32, pos: u32, ref_seq: Vec<u8>, fold_capacity: usize) -> Self {
        Self {
            chrom_id,
            pos,
            alleles: vec![OpenAllele::new(ref_seq)],
            // Unallocated until the first read that witnesses nothing at all, which since
            // C3 almost no record sees — see the field's own note. Same for the cap list:
            // a truncated column is rare and most runs never see one at all.
            reads_without_observation: Vec::new(),
            reads_discarded_by_cap: Vec::new(),
            folded_reads: FoldedReads::with_capacity(fold_capacity),
            evidence_end_exclusive: 0,
            slide_ends: SmallVec::new(),
            evidence_start: 0,
            mate_overlap_losers: SmallVec::new(),
        }
    }

    pub fn ref_span(&self) -> u32 {
        self.alleles[0].seq.len() as u32
    }

    /// Footprint end (exclusive), in 1-based coordinates: the
    /// position one past the last reference base this record
    /// covers. `saturating_add` defends against `pos` near
    /// `u32::MAX` on multi-Gbp chromosomes — without it the
    /// returned end wraps and `drain_aged` misreads it. Mi8 in
    /// `ia/reviews/pileup_2026-05-11.md`.
    pub fn footprint_end_exclusive(&self) -> u32 {
        self.pos.saturating_add(self.ref_span())
    }

    /// Re-derive this record's observations **per read**, keyed on the full [`ObservationKey`].
    ///
    /// # Why per read, when the buckets already hold the totals
    ///
    /// Two of the three parts of an observation's identity are facts about a *read*, not a bucket. A
    /// bucket knows its bases; it does not know that one of its reads witnessed the whole
    /// footprint while another saw one position of fourteen, nor that they came from
    /// different lanes. Reading observations off the bucket totals can only ever produce the merged
    /// answer, which spec §6 says is not good enough.
    ///
    /// With one read group and every read a complete witness the result **is** the bucket
    /// totals, observation for observation and sum for sum, because every read in a bucket then shares one
    /// key. That is what "free at one read group" means, and it is what keeps the stage-1
    /// differential green across B1.
    ///
    /// # Reads are taken in `read_id` order, and **that is the determinism guarantee**
    ///
    /// `q_sum` is an `f64` sum, so which read is added first decides the last bits of every
    /// quality total. Taking them in a *fixed* order is what makes the same input emit the
    /// same bytes, which spec §7 requires.
    ///
    /// The order used to be re-established here: `folded_reads` was an `AHashMap` whose
    /// iteration order is seeded per process, so this function collected its entries and
    /// sorted them, once per covered base. It is now a [`FoldedReads`], which **is** in
    /// `read_id` order, so this walks it in place — the sort, the collect and its
    /// allocation are gone, and the guarantee moved upstream to the container.
    ///
    /// Pinned by `parity::ng_emits_the_same_bytes_in_a_second_process`, which walks the same
    /// input in two processes. Delete `finalise`'s *observation* sort and it stays green;
    /// that one buys a canonical presentation order, not determinism.
    #[cfg(test)]
    fn keyed_observations(&self, record_end_exclusive: u32) -> Vec<KeyedObservation> {
        let mut counts = RecordWitnessCounts {
            reads_complete: 0,
            reads_partial: 0,
            reads_with_holed_witness: 0,
            hole_positions: 0,
            reads_without_observation: 0,
            reads_discarded_by_cap: 0,
        };
        self.keyed_observations_counting(record_end_exclusive, &mut counts, false)
    }

    /// As `keyed_observations`, but tallying each read's witness **in the loop that already
    /// resolved it** — `finalise` used to walk `folded_reads` a second time and call
    /// `witness_of` again on every one of them for exactly these four numbers.
    ///
    /// `keep_chain_classes` keeps each read's class contribution under its chain id
    /// ([`KeyedObservation::chain_classes`]), for the fingerprint prototype.
    fn keyed_observations_counting(
        &self,
        record_end_exclusive: u32,
        witness_counts: &mut RecordWitnessCounts,
        keep_chain_classes: bool,
    ) -> Vec<KeyedObservation> {
        let mut observations: Vec<KeyedObservation> = Vec::new();
        // **Which allele bucket each observation was built from, so grouping reads compares
        // an index instead of bases.** A read's `bases` below are literally
        // `self.alleles[state.allele_index].seq`, and `find_allele_index` only ever opens a
        // new bucket when no existing one matched — so the buckets hold pairwise distinct
        // sequences and "same bases" and "same bucket" are the same statement.
        //
        // The byte compare it replaces ran once per (read × observation seen so far), which
        // at ~130× is ~130 `memcmp` calls per record for what is usually a single base, and
        // is most of what `finalise` spent in byte comparison (2.3 % of the walk together
        // with the reference-agreement compare, profile 2026-08-04). Kept beside
        // `observations` rather than inside `KeyedObservation` because it is scaffolding for
        // building the list, not part of an observation's identity — nothing downstream has
        // a bucket index to compare against.
        //
        // **Inline, because a `Vec` here measured +0.13 % at 30×.** It is one more heap
        // allocation per record on top of `observations`' own, and at 30× the byte compares
        // it saves are too few to pay for it — a record with 17 reads and one observation
        // does 17 one-byte compares. Four slots cover a record's observation count (one per
        // distinct allele × witness extent × read group); beyond that it spills and behaves
        // as the `Vec` did.
        let mut observation_alleles: SmallVec<[usize; 4]> = SmallVec::new();
        // **In place, ascending by `read_id`** — see the note above on why that order is
        // the determinism guarantee and why it no longer costs a sort.
        for (_read_id, state) in self.folded_reads.iter() {
            // The identity is compared **borrowed** and the bases cloned only when an observation is
            // genuinely new. Cloning into the key first and letting `find` compare owned
            // values costs one allocation *per read* where the observations need one *per observation* — the
            // only cost in this function that scales with depth, and measured at 2.2 % of
            // the milestone's 15.1 %. (The `Vec<u32>` and its sort are another 2.2 % and
            // stay: they are the determinism guarantee. The linear `find` itself measured
            // 0 %, and hash-keying the observations measured *worse*.)
            let bases = self.alleles[state.allele_index].seq.as_slice();
            let read_witness = witness_of(&state.witnessed, self.pos, record_end_exclusive);
            // **A read that covers the clamped footprint but stops short of where the indel
            // could still be placed saw nothing that tells the alleles apart**, and is not
            // counted here (see `evidence_end_exclusive`). Not made a partial: the clamped
            // record spells the indel by the bases inside the region only, so a carrier's
            // sequence past the footprint is not what the allele followed by the reference
            // says, and the partial rule would find the read compatible with the reference
            // alone.
            if matches!(read_witness, ReadWitness::Complete)
                && (state.aligned_end_exclusive < self.evidence_end_exclusive
                    || (self.evidence_start > 0 && state.aligned_start > self.evidence_start))
            {
                witness_counts.reads_without_observation += 1;
                continue;
            }
            match &read_witness {
                ReadWitness::Complete => witness_counts.reads_complete += 1,
                ReadWitness::Partial { positions } => {
                    witness_counts.reads_partial += 1;
                    let blind = positions.span() - positions.positions_covered();
                    if blind > 0 {
                        witness_counts.reads_with_holed_witness += 1;
                        witness_counts.hole_positions += blind;
                    }
                }
            }
            let read_group = state.read_group;
            let existing = observations.iter().zip(&observation_alleles).position(
                |(observation, &observation_allele)| {
                    observation_allele == state.allele_index
                        && observation.key.read_witness == read_witness
                        && observation.key.read_group == read_group
                },
            );
            let observation = match existing {
                Some(index) => &mut observations[index],
                None => {
                    observations.push(KeyedObservation {
                        key: ObservationKey {
                            bases: bases.to_vec(),
                            read_witness,
                            read_group,
                        },
                        support: AlleleSupportStats::default(),
                        classes: crate::read::read_class::ReadClassTally::default(),
                        chain_classes: Vec::new(),
                        chain_ids: Vec::new(),
                    });
                    // Pushed in the same step as the observation it describes, so the two
                    // stay index-for-index.
                    observation_alleles.push(state.allele_index);
                    // PANIC-FREE: pushed on the line above.
                    observations.last_mut().expect("just pushed")
                }
            };
            add_contribution(&mut observation.support, &state.contribution);
            observation.classes.add(
                state.class,
                state.contribution.num_obs,
                state.contribution.mapq_sum,
                &state.contribution.misplacement,
            );
            if keep_chain_classes {
                observation.chain_classes.push(ChainClass {
                    chain_id: state.chain_id,
                    class: state.class,
                    reads: state.contribution.num_obs,
                    mapq_sum: state.contribution.mapq_sum,
                    misplacement: state.contribution.misplacement,
                });
            }
            // **Every read folded here is named, whether it departed from the reference or
            // agreed with it** — the owner's ruling of 2026-08-17, and the whole of the
            // change: what a read's id is now used for is to say that it *was here*, and a
            // read that agreed with the reference was here just as much as one that did not.
            observation.chain_ids.push(state.chain_id);
        }
        for observation in &mut observations {
            observation.chain_ids.sort_unstable();
            observation.chain_ids.dedup();
        }
        observations
    }

    /// As [`finalise_recycling`](Self::finalise_recycling), dropping the storage it hands
    /// back. The form tests use, where one record is built and closed and there is no next
    /// one to give it to.
    #[cfg(test)]
    pub fn finalise(self) -> (SampleLocusObservations, RecordWitnessCounts) {
        let (locus, witness, _storage) = self.finalise_recycling();
        (locus, witness)
    }

    /// **Whether this record is one the clip rule looks at again**
    /// ([`partial_rescore`](super::partial_rescore)): one of its alleles differs in length from
    /// the reference by `min_indel_len` or more and a read crossed the whole record showing it.
    /// A record cut at the region's edge — one with a slide or a junction it could not reach —
    /// is left alone.
    pub(super) fn wants_clip_evidence(&self, min_indel_len: u32) -> bool {
        if self.evidence_start > 0 || !self.slide_ends.is_empty() {
            return false;
        }
        let min_len = min_indel_len as usize;
        let ref_len = self.alleles[0].seq.len();
        let long = |allele: &OpenAllele| allele.seq.len().abs_diff(ref_len) >= min_len;
        if !self.alleles.iter().skip(1).any(long) {
            return false;
        }
        let end = self.footprint_end_exclusive();
        self.folded_reads.iter().any(|(_, state)| {
            long(&self.alleles[state.allele_index])
                && matches!(
                    witness_of(&state.witnessed, self.pos, end),
                    ReadWitness::Complete
                )
        })
    }

    /// **Give the reads that stop inside this record the bases their soft clips show, and add
    /// the reads whose clips alone reach into it** — the rule in
    /// [`partial_rescore`](super::partial_rescore), which says why and what guards it.
    ///
    /// `reads` is every read the walk still holds near the record, active or kept after it
    /// left; each read appears once. A partial read keeps its witness and gains the bases its
    /// soft clip shows past the border it ran out at; a read whose clip alone reaches into the
    /// record becomes a partial flush to the border its alignment holds. Either is kept only
    /// when its bases fit, exactly, the reference or one of the long alleles a complete read
    /// showed, laid against the reference beside the record.
    ///
    /// **The reads are judged in `read_id` order whatever order they come in**, so the sums a
    /// locus carries do not depend on whether a read was still active or already kept — which
    /// differs with where the region was cut.
    pub(super) fn add_clip_evidence<'r, F: RefSeq>(
        &mut self,
        reads: impl Iterator<Item = ClipRead<'r>>,
        min_indel_len: u32,
        reference: &F,
        scratch: &mut ClipEvidenceScratch,
    ) -> Result<(), RefSeqError> {
        use super::partial_rescore::{
            Anchor, CLIP_REACH_LIMIT, WINDOW_MARGIN, bases_from_border, clipped_reach,
            read_segment, soft_clips,
        };
        use crate::locus_generation::{carrier_sequence_ends_with, carrier_sequence_starts_with};
        let pos = self.pos;
        let end = self.footprint_end_exclusive();
        let locus_len = end - pos;
        if locus_len < 2 {
            return Ok(());
        }
        let longest = self.alleles.iter().map(|a| a.seq.len()).max().unwrap_or(0);
        // The bases a read can tell alleles apart with: the longest allele and a margin of
        // flank beyond it.
        let cap = longest + WINDOW_MARGIN as usize;
        let ref_len = self.alleles[0].seq.len();
        let min_len = min_indel_len as usize;

        // The alleles a read's bases are fitted against: the reference, and every long allele
        // a complete read showed.
        let mut complete_long = vec![false; self.alleles.len()];
        for (_, state) in self.folded_reads.iter() {
            if matches!(
                witness_of(&state.witnessed, pos, end),
                ReadWitness::Complete
            ) {
                complete_long[state.allele_index] = true;
            }
        }
        scratch.fit_alleles.clear();
        scratch.fit_alleles.push(0);
        scratch
            .fit_alleles
            .extend((1..self.alleles.len()).filter(|&k| {
                complete_long[k] && self.alleles[k].seq.len().abs_diff(ref_len) >= min_len
            }));

        // The reference either side: as far as a read's kept bases reach, and as far as the
        // clipped bases between a read's alignment and the record can lie.
        let flank = (cap as u32).max(CLIP_REACH_LIMIT);
        let contig = ContigId(self.chrom_id);
        let from = pos.saturating_sub(flank).max(1);
        scratch.before.clear();
        if from < pos {
            reference.fetch_into(
                contig,
                u64::from(from),
                u64::from(pos - from),
                &mut scratch.before,
            )?;
        }
        match reference.fetch_into(contig, u64::from(end), u64::from(flank), &mut scratch.after) {
            Ok(()) => {}
            Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
                let available = (contig_length + 1).saturating_sub(u64::from(end));
                scratch.after.clear();
                if available > 0 {
                    reference.fetch_into(contig, u64::from(end), available, &mut scratch.after)?;
                }
            }
            Err(other) => return Err(other),
        }

        scratch.folded_chains.clear();
        scratch
            .folded_chains
            .extend(self.folded_reads.iter().map(|(_, s)| s.chain_id));
        scratch.folded_chains.sort_unstable();
        // **No read from its clip alone where the read cap set reads aside**: the cap keeps the
        // reads with the smallest sampling keys at each position, and a read that never had a
        // position here was never ranked, so above the cap it would add evidence the cap
        // refused to others (review finding 9).
        let capped = !self.reads_discarded_by_cap.is_empty();
        scratch.candidates.clear();
        scratch.kept_bases.clear();
        let len = LocusLen::from_positions(u64::from(locus_len));

        for clip_read in reads {
            let read = clip_read.read;
            let (left_clip, right_clip) = soft_clips(read);
            let (reach_lo, reach_hi) = clipped_reach(read);
            if reach_hi < pos || reach_lo >= end {
                continue;
            }
            // Which border the alignment holds, whether the read is already folded here, and
            // how many clipped bases lie between its alignment and the record.
            let (anchor, folded, gap) = match self.folded_reads.get(clip_read.read_id) {
                Some(state) => {
                    let ReadWitness::Partial { positions } = witness_of(&state.witnessed, pos, end)
                    else {
                        continue;
                    };
                    let anchor = match (positions.is_flush_left(), positions.is_flush_right(len)) {
                        (true, false) => Anchor::LeftAnchored,
                        (false, true) => Anchor::RightAnchored,
                        _ => continue,
                    };
                    // Only a read whose own clip lies on the side it ran out at has anything
                    // to add.
                    let clip = match anchor {
                        Anchor::RightAnchored => left_clip,
                        Anchor::LeftAnchored => right_clip,
                    };
                    if clip == 0 || positions.runs().len() != 1 {
                        continue;
                    }
                    (anchor, true, 0)
                }
                None => {
                    if capped
                        || self.mate_overlap_losers.contains(&clip_read.read_id)
                        || self.reads_without_observation.contains(&clip_read.read_id)
                        || self.reads_discarded_by_cap.contains(&clip_read.read_id)
                        || scratch
                            .folded_chains
                            .binary_search(&clip_read.chain_id)
                            .is_ok()
                    {
                        continue;
                    }
                    if read.alignment_start >= end && left_clip > 0 {
                        (Anchor::RightAnchored, false, read.alignment_start - end)
                    } else if read.alignment_end < pos && right_clip > 0 {
                        (Anchor::LeftAnchored, false, pos - 1 - read.alignment_end)
                    } else {
                        continue;
                    }
                }
            };
            if gap >= CLIP_REACH_LIMIT {
                continue;
            }
            // **The clipped bases between the alignment and the record must be the
            // reference's** (review finding 7): a read clipped because of a small indel there
            // has every kept base shifted, and in a repeat a shifted read can fit a long allele
            // exactly.
            if gap > 0 {
                let (lo, hi, expected) = match anchor {
                    Anchor::RightAnchored => (
                        end,
                        read.alignment_start - 1,
                        scratch.after.get(..gap as usize),
                    ),
                    Anchor::LeftAnchored => (
                        read.alignment_end + 1,
                        pos - 1,
                        scratch
                            .before
                            .len()
                            .checked_sub(gap as usize)
                            .map(|from| &scratch.before[from..]),
                    ),
                };
                read_segment(read, lo, hi, &mut scratch.gap_bases, &mut scratch.gap_quals);
                if expected != Some(scratch.gap_bases.as_slice()) {
                    continue;
                }
            }
            bases_from_border(
                read,
                anchor,
                pos,
                end,
                cap,
                &mut scratch.bases,
                &mut scratch.quals,
            );
            if scratch.bases.is_empty() {
                continue;
            }
            // Bases that fit neither the reference nor a long allele are left as the walk
            // minted them: they would speak for some other spelling.
            let fits = scratch.fit_alleles.iter().any(|&k| {
                let allele = &self.alleles[k].seq;
                match anchor {
                    Anchor::RightAnchored => {
                        carrier_sequence_ends_with(&scratch.before, allele, &scratch.bases)
                    }
                    Anchor::LeftAnchored => {
                        carrier_sequence_starts_with(allele, &scratch.after, &scratch.bases)
                    }
                }
            });
            if !fits {
                continue;
            }
            let min_q = scratch.quals.iter().copied().min().unwrap_or(0);
            let mapq = u32::from(read.mapq);
            let minted = AlleleSupportStats {
                num_obs: 1,
                q_sum: minted_ln_read_error(&read.quality_errors, min_q, read.mq_log_err),
                fwd: u32::from(!read.is_reverse_strand),
                placed_left: u32::from(read_placed_left(
                    u64::from(read.alignment_start),
                    u64::from(read.alignment_end),
                    u64::from(pos),
                    u64::from(pos),
                )),
                low_quality: u32::from(crate::locus_generation::is_low_base_quality(min_q)),
                mapq_sum: mapq,
                mapq_sum_sq: u64::from(mapq) * u64::from(mapq),
                misplacement: crate::types::MisplacementTally::of_read(read.ln_placed),
            };
            let bases_from = scratch.kept_bases.len();
            scratch.kept_bases.extend_from_slice(&scratch.bases);
            scratch.candidates.push(ClipCandidate {
                read_id: clip_read.read_id,
                chain_id: clip_read.chain_id,
                folded,
                anchor,
                bases_from,
                bases_to: scratch.kept_bases.len(),
                min_q,
                minted,
                read_group: read.read_group,
                class: read.class,
            });
        }
        if scratch.candidates.is_empty() {
            return Ok(());
        }

        // **One read of a fragment** (review finding 1). Two mates folded here without sharing
        // a position are both partial reads, and both may carry the indel in their clips: of
        // the two, the one whose kept bases have the higher lowest quality is extended, the
        // lower read id on a tie. A read from its clip alone was already refused when its
        // mate is folded here; of two such mates the first in read-id order is added.
        scratch.candidates.sort_unstable_by_key(|c| c.read_id);
        let candidates = &scratch.candidates;
        scratch.kept.clear();
        scratch
            .kept
            .extend(candidates.iter().enumerate().map(|(i, c)| {
                candidates[..i]
                    .iter()
                    .chain(&candidates[i + 1..])
                    .filter(|other| other.chain_id == c.chain_id && other.folded == c.folded)
                    .all(|other| {
                        if c.folded {
                            (c.min_q, std::cmp::Reverse(c.read_id))
                                > (other.min_q, std::cmp::Reverse(other.read_id))
                        } else {
                            c.read_id < other.read_id
                        }
                    })
            }));

        let border_run = |anchor: Anchor| match anchor {
            Anchor::RightAnchored => (end - 1, end),
            Anchor::LeftAnchored => (pos, pos + 1),
        };
        for (candidate, &kept) in scratch.candidates.iter().zip(&scratch.kept) {
            if !kept {
                continue;
            }
            let bases = &scratch.kept_bases[candidate.bases_from..candidate.bases_to];
            let new_index = match find_allele_index(&self.alleles, bases) {
                Some(index) => index,
                None => {
                    self.alleles.push(OpenAllele::new(bases.to_vec()));
                    self.alleles.len() - 1
                }
            };
            if candidate.folded {
                // PANIC-FREE: found folded when the candidate was made, and only this loop
                // removes folded reads, each once.
                let mut state = self
                    .folded_reads
                    .remove(candidate.read_id)
                    .expect("folded when the candidate was made");
                subtract_contribution(
                    &mut self.alleles[state.allele_index].support,
                    &state.contribution,
                );
                // **The worse of two errors** (review finding 2): what the walk minted over
                // the bases it aligned, and what the kept bases, clip included, carry. A soft
                // clip is often of low quality, and without this a short junk clip that
                // happened to fit would speak at the quality of the aligned bases beside it.
                state.contribution.q_sum = state.contribution.q_sum.max(candidate.minted.q_sum);
                state.contribution.low_quality = state
                    .contribution
                    .low_quality
                    .max(candidate.minted.low_quality);
                state.allele_index = new_index;
                add_contribution(&mut self.alleles[new_index].support, &state.contribution);
                self.folded_reads.insert(candidate.read_id, state);
            } else {
                // One position at the border it holds: flush there and not at the other.
                let witnessed =
                    WitnessedRefPositions::from_half_open_runs([border_run(candidate.anchor)])
                        .expect("a run of one position");
                add_contribution(&mut self.alleles[new_index].support, &candidate.minted);
                self.folded_reads.insert(
                    candidate.read_id,
                    FoldedReadState {
                        allele_index: new_index,
                        contribution: candidate.minted,
                        chain_id: candidate.chain_id,
                        read_group: candidate.read_group,
                        witnessed,
                        aligned_end_exclusive: u32::MAX,
                        aligned_start: 1,
                        class: candidate.class,
                    },
                );
            }
        }
        evict_unsupported_alleles(&mut self.alleles, &mut self.folded_reads);
        Ok(())
    }

    /// Convert into the finished locus ng emits: the region, the reference bytes under it,
    /// one [`SequenceObservation`] per accumulated key, and the two per-record counters.
    /// Also hand back the two containers the record was built on, so the next record can be
    /// built on them instead of allocating its own.
    ///
    /// **Coverage is resolved here, and here is the only place it can be.** A read's
    /// `witnessed` extent is absolute; what it *means* — complete witness, or one run short
    /// of it — is relative to a footprint that grows until the record closes. Resolving at
    /// fold time would answer against a footprint the record may still outgrow, and no
    /// re-fold would come back to correct it, because the read may have expired in between
    /// (spec §4).
    ///
    /// Chain ids are emitted per observation and **name every read folded into it**, the
    /// ones that agreed with the reference included — see
    /// [`KeyedObservation::chain_ids`] for the ruling that changed and what the cohort
    /// merge needs it for.
    ///
    /// `placed_start` is **gone**: ng's stats never carried it, only the old `PileupRecord`
    /// boundary did, and that boundary was removed. Nothing consumes it, and it is a pure
    /// function of the read's start against the anchor, so a later consumer re-derives it
    /// without changing the fold (spec §6).
    ///
    /// **Why the walk cares.** At most two records are open at any moment (measured, both
    /// fixtures) while 86 million pass through the table on one tomato chromosome, so the
    /// bucket list and the fold table are allocated and freed 86 million times to hold at
    /// most two of each alive. The reference bytes are *not* handed back: they leave with
    /// the emitted locus, which is the one part of a record that genuinely has to be new
    /// each time.
    ///
    /// The walk closes records through
    /// [`finalise_recycling_fingerprinted`](Self::finalise_recycling_fingerprinted); this form,
    /// without the fingerprint, is the tests'.
    #[cfg(test)]
    pub fn finalise_recycling(
        self,
    ) -> (SampleLocusObservations, RecordWitnessCounts, RecordStorage) {
        self.finalise_recycling_fingerprinted(None)
    }

    /// As [`finalise_recycling`](Self::finalise_recycling), and with `fingerprint` — the walk's
    /// shared-difference store and the sample's own variant positions — the reads of every pair
    /// carrying the other copy's fingerprint are moved to their fingerprinted classes
    /// (`read_stray.md` §3.5, the prototype of `impl_plan/read_stray_fingerprint.md` step 3).
    /// Reads, MAPQ sums and every other count are unchanged; an observation with no
    /// fingerprinted pair keeps its split as it was.
    pub(super) fn finalise_recycling_fingerprinted(
        mut self,
        fingerprint: Option<(
            &mut super::shared_differences::SharedDifferenceStore,
            &[(u32, u32)],
        )>,
    ) -> (SampleLocusObservations, RecordWitnessCounts, RecordStorage) {
        let record_pos = self.pos;
        let record_end_exclusive = self.footprint_end_exclusive();
        let chrom_id = self.chrom_id;
        self.evidence_end_exclusive = self
            .slide_ends
            .iter()
            .filter(|&&(_, reads)| reads >= MIN_READS_FOR_AN_EVIDENCE_END)
            .map(|&(end, _)| end)
            .max()
            .unwrap_or(0);
        // Every field named, no `..Default::default()`: a field added to `RecordWitnessCounts`
        // would otherwise compile here and arrive as a silent `0`.
        let mut witness_counts = RecordWitnessCounts {
            reads_complete: 0,
            reads_partial: 0,
            reads_with_holed_witness: 0,
            hole_positions: 0,
            reads_without_observation: self.reads_without_observation.len() as u32,
            // **Resolved here, not counted in the walk.** A read truncated at one position
            // of this footprint may have folded at another, and a read that folds does so
            // with its whole window — so only the ones still absent from `folded_reads` at
            // the end were actually discarded (spec §6).
            //
            // **And absent for the cap's reason, not for A5's.** "Not in `folded_reads`"
            // had two causes: the cap kept the read out, or it folded and then lost its
            // observation when its witness turned out non-contiguous. Counting the second
            // here reported one read in *both* `reads_without_observation` and
            // `reads_discarded_by_cap`, which double-counts it and tells a model the support
            // is a subsample when the truth is that a read said nothing usable. Measured at
            // 240 records in ~506,000 before this exclusion.
            //
            // **C3 removed the second cause rather than the double count**, by recording a
            // holed witness instead of dropping it — so `reads_without_observation` now holds
            // only reads that witnessed nothing at all, and the `!contains` below is the
            // statement of that rather than a live filter. Kept: it costs a membership test
            // on a `Vec` that is almost always empty, and what it prevents is a wrong number
            // rather than a crash.
            reads_discarded_by_cap: self
                .reads_discarded_by_cap
                .iter()
                .filter(|read_id| {
                    !self.folded_reads.contains_key(**read_id)
                        && !self.reads_without_observation.contains(read_id)
                })
                .count() as u32,
        };
        // **A3's eviction, checked where the buckets still exist — and D1 is why it is
        // here.** The property is "no bucket survives that no read is folded into", and it
        // is *invisible in the emitted locus*: `keyed_observations` derives observations from
        // `folded_reads`, so a stranded bucket produces no observation and leaves no trace. A parity
        // test asserted it on the emitted records, which was still meaningful while the walk
        // emitted `PileupRecord`s and stopped being so at B2; D1 mutated the code the test
        // named — moving `evict_unsupported_alleles` above the contributor fold loop, which
        // strands every bucket that loop empties — and **the whole 198-test module stayed
        // green.** That is the eleventh test on this branch that could not fail.
        //
        // A `debug_assert` rather than a test, because the invariant lives on a structure no
        // test outside this file can reach, and this way every walk in the suite checks it —
        // the census alone runs it over ~257,000 loci, and the `soak` profile keeps it armed
        // at release speed. The mutation above now fails there instead of nowhere.
        debug_assert!(
            self.alleles
                .iter()
                .skip(1)
                .all(|allele| allele.support.num_obs > 0),
            "a bucket no read is folded into survived to finalise: the eviction did not run \
             after the fold loop that emptied it. {:?}",
            self.alleles,
        );
        // **The observations come from the reads, not from the bucket totals** (B1). See
        // `keyed_observations` for why, and for what makes the two agree at one read group.
        let without_observation_before = witness_counts.reads_without_observation;
        let mut keyed = self.keyed_observations_counting(
            record_end_exclusive,
            &mut witness_counts,
            fingerprint.is_some(),
        );
        // Every folded read is resolved exactly once and lands in exactly one of three classes:
        // complete, partial, or set aside for stopping inside a slide the record could not
        // reach (`evidence_end_exclusive`), which `keyed_observations_counting` counts as reads
        // without an observation. The no-observation set is disjoint from `folded_reads` by
        // construction, its members having been removed when they produced nothing.
        let set_aside = witness_counts.reads_without_observation - without_observation_before;
        debug_assert_eq!(
            witness_counts.reads_complete + witness_counts.reads_partial + set_aside,
            self.folded_reads.len() as u32,
            "every folded read resolves to exactly one witness class",
        );

        // **Sorted into a canonical order — and this is *not* what makes the output
        // deterministic, which is worth stating because the first version of this comment
        // said it was.** Mutation-tested both ways: deleting this sort leaves
        // `ng_emits_the_same_bytes_in_a_second_process` green, while deleting
        // `keyed_observations`' `ids.sort_unstable()` fails it. Determinism is already won
        // upstream, by taking the reads in `read_id` order; first-seen observation order inherits it.
        //
        // What the sort buys is that observation order is a function of the observation's **own identity**
        // rather than of which read happened to arrive first — so the emitted order does not
        // change when an unrelated read is added, and two loci with the same evidence
        // present it the same way. That is what a consumer diffing output wants, and it is
        // what the STR generator sorts for. Belt and braces on determinism; the belt is
        // upstream.
        keyed.sort_by(|a, b| {
            a.key
                .bases
                .cmp(&b.key.bases)
                .then_with(|| {
                    a.key
                        .read_witness
                        .sort_key()
                        .cmp(&b.key.read_witness.sort_key())
                })
                .then_with(|| a.key.read_group.0.cmp(&b.key.read_group.0))
        });

        let mut chain_classes: Vec<Vec<ChainClass>> = Vec::new();
        let observations = keyed
            .into_iter()
            .map(|observation| {
                if fingerprint.is_some() {
                    chain_classes.push(observation.chain_classes);
                }
                // Exhaustively destructured on the way out, in the direction that can lose
                // information: a field added to ng's stats stops this compiling instead of
                // being silently dropped at the boundary.
                let AlleleSupportStats {
                    num_obs,
                    q_sum,
                    fwd,
                    placed_left,
                    low_quality,
                    mapq_sum,
                    mapq_sum_sq,
                    misplacement,
                } = observation.support;
                let classes = observation.classes.rounded();
                debug_assert!(
                    classes.reads() == num_obs && classes.mapq_sum() == mapq_sum,
                    "an observation's classes hold {} reads at MAPQ sum {}, against {num_obs} and \
                     {mapq_sum}",
                    classes.reads(),
                    classes.mapq_sum(),
                );
                SequenceObservation {
                    classes,
                    shared_differences: Box::default(),
                    shared_difference_masks: Box::default(),
                    flank_deletion: crate::locus_generation::FlankDeletion::NONE,
                    held_flank: None,
                    bases: observation.key.bases.into_boxed_slice(),
                    read_witness: observation.key.read_witness,
                    read_group: observation.key.read_group,
                    num_obs,
                    num_fwd: fwd,
                    q_sum: crate::types::SummedLogError::from_nats(q_sum),
                    mapq_sum,
                    mapq_sum_sq,
                    misplacement: misplacement.rounded(),
                    placed_left,
                    num_low_quality: low_quality,
                    chain_ids: observation.chain_ids,
                }
            })
            .collect();

        // `alleles[0]` is the REF bucket and its bytes are the record's reference sequence
        // — there is no separate copy, which is why this moves rather than clones.
        //
        // Taken *out of* the bucket rather than by consuming the `Vec` that holds the
        // buckets, so that `Vec` survives to be handed back below. The bytes themselves
        // cannot be: they leave with the emitted locus.
        let mut alleles = self.alleles;
        let reference_bases = std::mem::take(
            &mut alleles
                .first_mut()
                .expect("alleles[0] is created with the record and never evicted")
                .seq,
        )
        .into_boxed_slice();
        alleles.clear();
        let storage = RecordStorage {
            alleles,
            folded_reads: self.folded_reads,
        };

        let locus = SampleLocusObservations {
            chain_id_base: 0,
            // `GenomeRegion` is 1-based **inclusive**, so the end is the last covered
            // position rather than one past it (spec §6).
            region: GenomeRegion {
                contig: ContigId(chrom_id),
                start: Position(u64::from(record_pos)),
                end: Position(u64::from(record_end_exclusive.saturating_sub(1))),
            },
            reference_bases,
            observations,
            reads_without_observation: witness_counts.reads_without_observation,
            reads_discarded_by_cap: witness_counts.reads_discarded_by_cap,
            kind: LocusKind::Generic,
        };
        let mut locus = locus;
        if let Some((store, own)) = fingerprint {
            let fingerprinted = store.fingerprinted_chains(&locus, own);
            if !fingerprinted.is_empty() {
                for (observation, chains) in locus.observations.iter_mut().zip(&chain_classes) {
                    if !chains
                        .iter()
                        .any(|c| fingerprinted.binary_search(&c.chain_id).is_ok())
                    {
                        continue;
                    }
                    let mut tally = crate::read::read_class::ReadClassTally::default();
                    for c in chains {
                        let class = if fingerprinted.binary_search(&c.chain_id).is_ok() {
                            c.class.with_fingerprint()
                        } else {
                            c.class
                        };
                        tally.add(class, c.reads, c.mapq_sum, &c.misplacement);
                    }
                    observation.classes = tally.rounded();
                    debug_assert!(
                        observation.classes.reads() == observation.num_obs
                            && observation.classes.mapq_sum() == observation.mapq_sum,
                        "a fingerprinted split keeps its observation's reads and MAPQ sum"
                    );
                }
            }
        }
        (locus, witness_counts, storage)
    }
}

/// The two containers a closed record hands back, emptied but with their allocations
/// intact, so the next record opened can be built on them.
///
/// Not `Clone` and with no constructor: the only way to obtain one is to close a record,
/// which is what makes "this storage was genuinely finished with" true by construction.
#[derive(Debug)]
pub(super) struct RecordStorage {
    /// The bucket list, cleared. Its `Vec` survives; the REF bucket's bytes do not — they
    /// leave with the emitted locus.
    alleles: Vec<OpenAllele>,
    /// The fold table, **not** cleared here — [`OpenPileupRecordTable::recycle`] decides
    /// whether to keep it or let it go, because a table that grew for a deep region is a
    /// liability in a shallow one.
    folded_reads: FoldedReads,
}

/// EXPERIMENT (data_layout perf review 2026-08-04): a key-sorted `Vec` standing in for
/// the `BTreeMap`. The table holds at most **2** records at a time on both fixtures
/// (measured), so the map's node allocation and pointer chase buy nothing.
///
/// Every operation the table used off `BTreeMap` is reproduced here with the same
/// key order, so the emitted records and their order are unchanged.
#[derive(Debug, Default)]
pub(super) struct SortedRecords {
    entries: Vec<(u32, OpenPileupRecord)>,
}

impl SortedRecords {
    fn new() -> Self {
        Self {
            entries: Vec::new(),
        }
    }

    fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn clear(&mut self) {
        self.entries.clear();
    }

    fn first_key(&self) -> Option<u32> {
        self.entries.first().map(|(pos, _)| *pos)
    }

    /// Entries with key strictly below `hi`, ascending — `range(..hi)`.
    fn range_below(&self, hi: u32) -> impl Iterator<Item = (u32, &OpenPileupRecord)> {
        let end = self.entries.partition_point(|(pos, _)| *pos < hi);
        self.entries[..end].iter().map(|(pos, rec)| (*pos, rec))
    }

    /// Entries with `lo <= key <= hi`, descending — `range(lo..=hi).rev()`.
    fn range_inclusive_rev(
        &self,
        lo: u32,
        hi: u32,
    ) -> impl Iterator<Item = (u32, &OpenPileupRecord)> {
        let start = self.entries.partition_point(|(pos, _)| *pos < lo);
        let end = self.entries.partition_point(|(pos, _)| *pos <= hi);
        self.entries[start..end]
            .iter()
            .rev()
            .map(|(pos, rec)| (*pos, rec))
    }

    fn remove(&mut self, pos: &u32) -> Option<OpenPileupRecord> {
        match self.entries.binary_search_by_key(pos, |(key, _)| *key) {
            Ok(at) => Some(self.entries.remove(at).1),
            Err(_) => None,
        }
    }

    fn get(&self, pos: &u32) -> Option<&OpenPileupRecord> {
        match self.entries.binary_search_by_key(pos, |(key, _)| *key) {
            Ok(at) => Some(&self.entries[at].1),
            Err(_) => None,
        }
    }

    fn keys_first(&self) -> Option<u32> {
        self.first_key()
    }

    fn insert(&mut self, pos: u32, rec: OpenPileupRecord) {
        match self.entries.binary_search_by_key(&pos, |(key, _)| *key) {
            Ok(at) => self.entries[at].1 = rec,
            Err(at) => self.entries.insert(at, (pos, rec)),
        }
    }

    fn get_mut(&mut self, pos: &u32) -> Option<&mut OpenPileupRecord> {
        match self.entries.binary_search_by_key(pos, |(key, _)| *key) {
            Ok(at) => Some(&mut self.entries[at].1),
            Err(_) => None,
        }
    }

    fn take_values(&mut self) -> Vec<OpenPileupRecord> {
        std::mem::take(&mut self.entries)
            .into_iter()
            .map(|(_, rec)| rec)
            .collect()
    }
}

/// The set of currently-open records, keyed by anchor position.
/// Range queries (find records overlapping a given event span)
/// use the ordered structure.
#[derive(Debug)]
pub(super) struct OpenPileupRecordTable {
    /// 1-based anchor position → record.
    records: SortedRecords,
    /// Reusable scratch buffer for the per-(record, contributor)
    /// haplotype string built by [`apply_events_into`]. Hoisted
    /// here so the inner-fold's allele-equality check can run
    /// against a borrowed `&[u8]` and only `clone()` when adding a
    /// genuinely new allele. See L10/L11 in
    /// `ia/reviews/perf_pileup_2026-05-10.md`.
    allele_seq_buf: Vec<u8>,
    /// Reusable scratch buffer for the per-(record, contributor) **witnessed runs**
    /// [`apply_events_into`] accumulates, the witness's counterpart to `allele_seq_buf`
    /// and hoisted beside it for the same reason (arch §2).
    ///
    /// The fold never builds a [`WitnessedRefPositions`] from scratch: it fills this and
    /// then either [`take_from`](WitnessedRefPositions::take_from)s it into a new
    /// [`FoldedReadState`], or [`refill_from`](WitnessedRefPositions::refill_from)s an
    /// existing one — which **swaps**, so the buffer inherits the old witness's storage.
    /// That is what keeps a widen free: `refold_live_reads` rebuilds every live read's
    /// witness on **every** widen, so a move-based refill would allocate once per
    /// (read × widen) for any witness of three or more runs — the multi-junction RNA-seq
    /// case this milestone exists for (Milestone B review M2).
    witnessed_runs_buf: WitnessedRefRuns,
    /// Reusable scratch buffer for `drain_aged_into`'s "keys to
    /// remove" list. Sized to ~1 entry per call at steady state;
    /// cleared between calls so a per-call `Vec` allocation is not
    /// paid each walker step. H2 in
    /// `ia/reviews/perf_pileup_2026-05-12.md`.
    closing_keys_buf: Vec<u32>,
    /// Reusable destination for [`RefSeq::fetch_into`] in `widen` —
    /// the buffer that came free with A0's move off
    /// `MultiChromRefFetcher::fetch`, which allocated a fresh
    /// `Vec<u8>` on every widen. `open_new` does **not** use it: the
    /// bytes it fetches are moved into the record and kept, so a
    /// scratch buffer there would only add a copy.
    widen_bases_buf: Vec<u8>,
    /// Reusable scratch for the read ids `widen` re-folds. Held rather than allocated
    /// per widen, and **sorted** before use: `folded_reads` is an `AHashMap` with a
    /// per-process seed, so folding in its iteration order would make bucket *creation*
    /// order — and therefore the emitted allele order — differ run to run.
    refold_ids_buf: Vec<u32>,
    /// How many reads to make room for in a **new** record's fold table: **how many the
    /// last record to close actually held**, floored at
    /// [`RECORD_FOLDED_READS_INITIAL_CAPACITY`].
    ///
    /// The size used to be that constant alone, sized "for typical WGS coverage": right at
    /// 30×, and four times too small at the ~130× of a real whole-genome sample, where
    /// every record grew and rehashed twice before being thrown away
    /// (`hashbrown reserve_rehash`, 3.5 % of the walk, profile 2026-08-04).
    ///
    /// **Two other estimators were measured and are worse**, both because they predict a
    /// number bigger than the one that matters:
    ///
    /// - the deepest column seen so far: **+0.45 %** at 30×. One pathological column near
    ///   a repeat sets a size every later record then pays for.
    /// - the current column's depth: **+0.25 %** at 30×. Not every read covering a column
    ///   folds into the record opened there, so this over-asks by roughly a factor of two
    ///   and buys a doubled table for records that never fill it.
    ///
    /// What a closing record held is the same quantity being predicted, measured on the
    /// nearest neighbour that has it — and coverage is local, so the neighbour is a good
    /// predictor. It cannot run away either: it is bounded by what a record genuinely held.
    fold_capacity: usize,
    /// Storage handed back by closed records, waiting for the next record to be opened on.
    ///
    /// Two slots because two records are open at once at most, so at most two can be
    /// waiting; a third would mean the walk changed shape and is dropped rather than
    /// silently growing a pool.
    spare: Vec<RecordStorage>,
    /// Per-instance cap on per-record reference span, mirrors
    /// `WalkerConfig::max_record_span`. M11 in
    /// `ia/reviews/pileup_2026-05-11.md`.
    max_record_span: u32,
    /// **Whether a mate-overlap loser is any pair's worse mate, and not only an indel
    /// contest's** (`PVC_MATE_OVERLAP=fragment`, and the default rule
    /// [`FragmentPosterior`](super::MateOverlapRule::FragmentPosterior)).
    /// Two things in [`process_position`] then change, both because every pair at a position
    /// now leaves a loser and the better mate is chosen position by position:
    ///
    /// - **a record never bars both mates of one pair.** Inside a record several positions
    ///   wide the pair can lose a different mate at each; barring both would drop the fragment
    ///   from the record. The first mate barred stays barred and the other stands for the pair;
    /// - **a mate withdraws what it folded when it is barred**, not only when it next arrives
    ///   as a contributor: it is out of this position's contributors, so if the record ends
    ///   here it would otherwise leave its earlier fold beside its mate's.
    one_read_per_fragment: bool,
    /// **The first base of the region being walked**, or `None` when the table was never
    /// pointed at one (unit tests). Region-scoped: set by
    /// [`begin_region`](Self::begin_region).
    ///
    /// The walk also folds events anchored *before* the region — reads begin there — and the
    /// generator drops every record anchored outside it. A record anchored there that reaches
    /// into the region takes its first positions into a record that is then dropped, and loses
    /// whatever they held. So no record anchored before this base may reach it:
    ///
    /// - an indel anchored before it keeps its unslid width ([`indel_record_span`]): an
    ///   insertion before an `A10` tract slides to the base after it, and the SNP on that base
    ///   went with it (GIAB HG003 chr21:43019420);
    /// - a deletion whose deleted run reaches it is claimed by the region
    ///   ([`deletion_claimed_at_region_start`]);
    /// - any other event anchored before it stops short of it.
    region_first_base: Option<u32>,
}

impl Default for OpenPileupRecordTable {
    fn default() -> Self {
        Self::new()
    }
}

impl OpenPileupRecordTable {
    /// Construct with the default `max_record_span`. Used by
    /// tests; production code calls
    /// [`OpenPileupRecordTable::with_cap`] from `walker::run`.
    pub fn new() -> Self {
        Self::with_cap(DEFAULT_MAX_RECORD_SPAN)
    }

    /// Construct with an explicit per-record reference span cap.
    pub fn with_cap(max_record_span: u32) -> Self {
        Self {
            records: SortedRecords::new(),
            allele_seq_buf: Vec::new(),
            witnessed_runs_buf: WitnessedRefRuns::new(),
            closing_keys_buf: Vec::new(),
            widen_bases_buf: Vec::new(),
            refold_ids_buf: Vec::new(),
            fold_capacity: RECORD_FOLDED_READS_INITIAL_CAPACITY,
            spare: Vec::new(),
            max_record_span,
            region_first_base: None,
            one_read_per_fragment: false,
        }
    }

    /// Fold under a mate-overlap rule that leaves one read per fragment
    /// ([`MateOverlapRule::one_read_per_fragment`](super::MateOverlapRule::one_read_per_fragment)).
    /// See [`one_read_per_fragment`](Self::one_read_per_fragment).
    pub fn with_one_read_per_fragment(mut self, one_read_per_fragment: bool) -> Self {
        self.one_read_per_fragment = one_read_per_fragment;
        self
    }

    /// Point the table at a region beginning at `first_base` (1-based). See
    /// [`region_first_base`](Self::region_first_base).
    pub fn begin_region(&mut self, first_base: Option<u32>) {
        self.region_first_base = first_base;
    }

    /// Take back the storage of a record that has just been closed, for the next one to be
    /// opened on. Call it once per closed record; keeping it is optional and dropping it
    /// only costs the next record an allocation.
    ///
    /// **The fold table is kept only while it still fits the sample.** A table that grew
    /// for a deep region is not a free win in a shallow one: `finalise` scans every slot of
    /// it to read the keys out, so an oversized table is paid for at every record until it
    /// is replaced. Four times what records are currently holding
    /// ([`fold_capacity`](Self::fold_capacity)) is the point past which it is cheaper to let
    /// it go — the same "predict from the neighbour, not from the maximum" rule the sizing
    /// itself follows.
    pub fn recycle(&mut self, mut storage: RecordStorage) {
        if self.spare.len() >= 2 {
            return;
        }
        if storage.folded_reads.capacity() > 4 * self.fold_capacity {
            storage.folded_reads = FoldedReads::with_capacity(self.fold_capacity);
        } else {
            storage.folded_reads.clear();
        }
        self.spare.push(storage);
    }

    /// Note how many reads a record that is closing turned out to hold, so the next one
    /// opened starts with a table that size. See [`fold_capacity`](Self::fold_capacity).
    fn learn_fold_size_from(&mut self, closing: &OpenPileupRecord) {
        self.fold_capacity = closing
            .folded_reads
            .len()
            .max(RECORD_FOLDED_READS_INITIAL_CAPACITY);
    }

    /// Reset chromosome-scoped state in place. Used at chromosome
    /// boundaries instead of replacing `self` with a fresh
    /// `OpenPileupRecordTable::new()`, which would discard the
    /// perf-hoisted `allele_seq_buf`. The caller is expected to
    /// have drained `records` already (via `drain_all`); the
    /// debug-assert pins that contract. Mi11 in
    /// `ia/reviews/pileup_2026-05-11.md`.
    pub fn reset(&mut self) {
        debug_assert!(
            self.records.is_empty(),
            "OpenPileupRecordTable::reset called with {} records still open",
            self.records.len(),
        );
        self.records.clear();
        self.allele_seq_buf.clear();
        self.witnessed_runs_buf.clear();
        self.closing_keys_buf.clear();
        self.widen_bases_buf.clear();
        self.refold_ids_buf.clear();
    }

    /// The lowest anchor position still open, or `None` when nothing is —
    /// **ng's addition, C2 (plan 3)**, and the whole open-record half of the
    /// region walk's stop rule.
    ///
    /// The table is keyed by anchor, so "is any record anchored at or before
    /// the region's end still open?" is one `BTreeMap` first-key lookup rather
    /// than a scan. It has to be the *anchor* and not the footprint: a record
    /// anchored inside the region is the region's to emit however far past the
    /// boundary its footprint runs (spec §2).
    pub(super) fn first_open_anchor(&self) -> Option<u32> {
        self.records.keys_first()
    }

    /// Drain every record whose footprint is fully behind the
    /// walker (`pos + ref_span ≤ walker_pos`), in coordinate
    /// order. Used by the walker's `close_aged_records` step.
    ///
    /// **No early break on first not-yet-aged key.** A record at
    /// key `q < walker_pos` whose footprint extends past
    /// `walker_pos` (a wide deletion still in flight) does *not*
    /// imply later keys are also not-aged: a narrower record
    /// opened after it may have closed already. See finding Mi6
    /// in `ia/reviews/pileup_2026-05-11.md`. Iteration is bounded
    /// to keys strictly less than `walker_pos` — a record at
    /// `pos ≥ walker_pos` has `footprint_end_exclusive ≥ pos + 1
    /// > walker_pos`, so it cannot be aged this step.
    pub fn drain_aged_into(&mut self, walker_pos: u32, out: &mut Vec<OpenPileupRecord>) {
        out.clear();
        self.closing_keys_buf.clear();
        for (pos, rec) in self.records.range_below(walker_pos) {
            if rec.footprint_end_exclusive() <= walker_pos {
                self.closing_keys_buf.push(pos);
            }
        }
        out.reserve(self.closing_keys_buf.len());
        // The key buffer is lifted out and put back rather than drained in place: the loop
        // body needs `&mut self` to learn from each closing record, and the buffer's whole
        // reason for existing is that its allocation survives the call.
        let mut closing_keys = std::mem::take(&mut self.closing_keys_buf);
        for pos in closing_keys.drain(..) {
            if let Some(rec) = self.records.remove(&pos) {
                self.learn_fold_size_from(&rec);
                out.push(rec);
            }
        }
        self.closing_keys_buf = closing_keys;
    }

    /// Drain everything unconditionally (chromosome boundary or
    /// end-of-input). Records come out in coordinate order
    /// because `BTreeMap::into_values` iterates by key order.
    pub fn drain_all(&mut self) -> Vec<OpenPileupRecord> {
        self.records.take_values()
    }

    /// Find the open record (if any) whose footprint overlaps the
    /// half-open interval `[event_start, event_end)`. "Overlap"
    /// here is non-empty interval intersection — touching
    /// intervals are not overlapping. Returns the anchor position
    /// of the matched record.
    ///
    /// Precondition: `event_start < event_end`. Empty events
    /// (`event_start == event_end`) are not produced by any caller —
    /// every `ReadEvent::footprint_span()` returns ≥ 1.
    #[inline]
    pub fn find_overlapping(&self, event_start: u32, event_end: u32) -> Option<u32> {
        // **The table is usually empty**, and the ordinary-column lane asks this at every
        // covered base before it does anything else. Answering it here keeps the two
        // `partition_point` searches and the reversed scan below out of the common path, and
        // lets the whole call inline away where there is nothing open.
        if self.records.is_empty() {
            return None;
        }
        debug_assert!(
            event_start < event_end,
            "find_overlapping called with empty event [{event_start}, {event_end})",
        );
        // Candidates are records whose anchor `Q ≤ event_start`
        // (any record opened to the right of the event's start
        // would have its footprint start ≥ event_end > event_start
        // — they can't overlap). The search range is bounded by
        // `max_record_span`: a record's footprint can extend at
        // most `max_record_span` past its anchor, so any record
        // anchored before `event_start - max_record_span` cannot
        // reach `event_start`. Heterogeneous spans coexist (a
        // wide deletion record may stay open while shorter records
        // open and close around it), so an early break at the
        // first record whose footprint ends at or before
        // `event_start` would miss a wide earlier record sitting
        // behind a narrow intermediate one.
        //
        // The range bound `lo..=event_start` already guarantees
        // `q ≤ event_start`, and the precondition gives
        // `event_start < event_end`, so `q < event_end` is
        // implied. Mi8 in `ia/reviews/pileup_2026-05-09.md`.
        let lo = event_start.saturating_sub(self.max_record_span);
        for (q, rec) in self.records.range_inclusive_rev(lo, event_start) {
            if rec.footprint_end_exclusive() > event_start {
                return Some(q);
            }
        }
        None
    }

    /// Widen the record at `key` so its REF span covers up to `new_end_exclusive`, fetching
    /// the additional reference bases.
    ///
    /// **Only `alleles[0]` grows** — the record's own reference sequence. Every other bucket
    /// holds what some read witnessed, and a read's witness does not change because the
    /// window around it did (A3, spec §4). Production appends the new bases to *every*
    /// bucket, and this doc comment said so until A3 inverted the behaviour and left the
    /// sentence standing; the two paragraphs below the fetch carry the full argument.
    ///
    /// **Every live folded read is then re-placed against the wider window**
    /// (`refold_live_reads`), which is why this takes `active_reads` and `contributors`.
    /// Production re-folds only the contributors at the current walker position, so a read
    /// sitting inside its own deletion — live, in this record, no event anchored here —
    /// would otherwise keep an extent measured against a footprint the record has outgrown,
    /// and A4 resolves the witness from exactly that.
    ///
    /// Returns `true` when the record actually widened; `false` when `new_end_exclusive` was
    /// already covered (no-op). Callers use the bool to count real widen events without
    /// conflating them with fresh `open_new` calls.
    #[allow(
        clippy::too_many_arguments,
        reason = "one step of the walk, called from one place, and every argument is a \
                  different thing the walk holds — the same reasoning as `process_position`, \
                  which hands most of them down"
    )]
    fn widen(
        &mut self,
        key: u32,
        new_end_exclusive: u32,
        reference: &dyn RefSeq,
        active_reads: &ActiveReads,
        contributors: &[ReadContribution],
        region_end: Option<u32>,
        junction: Option<JunctionAtRegionStart>,
    ) -> Result<bool, WalkerError> {
        // Split-borrow so the fetch can write into `widen_bases_buf` while
        // `rec` holds a mutable borrow of `records`. `max_record_span` is
        // read through the same destructure rather than through `self`,
        // which the outstanding `records` borrow would otherwise block.
        let Self {
            records,
            allele_seq_buf,
            witnessed_runs_buf,
            widen_bases_buf,
            refold_ids_buf,
            max_record_span,
            ..
        } = self;
        let max_record_span = *max_record_span;
        // PANIC-FREE: `widen` is only called from
        // `process_position` immediately after `find_overlapping`
        // returned `Some(key)` for this key, and we hold an
        // exclusive borrow on `self.records` from that call site
        // through here. No path between the find and this lookup
        // removes the entry.
        let rec = records
            .get_mut(&key)
            .expect("widen called on absent record");
        let old_end = rec.footprint_end_exclusive();
        if new_end_exclusive <= old_end {
            return Ok(false);
        }
        let extra_len = new_end_exclusive - old_end;
        if (new_end_exclusive - rec.pos) > max_record_span {
            return Err(WalkerError::RecordTooWide {
                chrom_id: rec.chrom_id,
                pos: rec.pos,
                span: new_end_exclusive - rec.pos,
                cap: max_record_span,
            });
        }
        reference
            .fetch_into(
                ContigId(rec.chrom_id),
                u64::from(old_end),
                u64::from(extra_len),
                widen_bases_buf,
            )
            .map_err(|source| WalkerError::Fasta {
                chrom_id: rec.chrom_id,
                start: old_end,
                start_plus_len: new_end_exclusive,
                source,
            })?;
        let extra_bases = &*widen_bases_buf;

        // **Only the REF bucket grows.** `alleles[0]` is the record's own reference
        // sequence and genuinely does get longer; every other bucket holds what some
        // read witnessed, and a read's witness does not change because the window
        // around it did.
        //
        // Production appends `extra_bases` to *every* bucket, with a 25-line comment
        // above the loop proving that this reproduces what a re-fold would emit
        // ([open_record.rs:390-415](../../../../src/pileup/walker/open_record.rs#L390)).
        // That is exactly the mechanism the no-fabrication rule has to remove: it is
        // what lets an **expired** read's bucket keep growing with reference bases the
        // read never saw, retroactively, after it has left the active set. A live read
        // re-folds against the wider window at the next position it has an event
        // inside the footprint and lands wherever its bases put it; an expired one
        // keeps a bucket whose bases already say exactly what it saw (spec §4).
        //
        // **This is what makes the rule implementable at all** — production cannot
        // express it, because the bases live on the shared bucket and its
        // `FoldedReadState` holds none of its own.
        rec.alleles[0].seq.extend_from_slice(extra_bases);

        // **Every live read that had folded into this record folds again, against the
        // wider window** (owner, 2026-07-29). Production's `process_position` re-folds
        // only the *contributors* at the current walker position, and a read sitting
        // inside its own deletion has no event anchored there — so it is live, it is in
        // this record, and it does not re-fold. Production hides that by appending the
        // reference bases to every bucket; with REF-only widening it would leave the
        // read's `witnessed` extent pinned to the pre-widen footprint, and `finalise`
        // resolves the witness from exactly that. The result would be a **wrong depth**, at
        // the long-deletion loci this port exists to fix, with no error.
        //
        // Spec §4 already asserts "a live read re-folds against the wider window"; this
        // is what makes the assertion true rather than nearly true.
        //
        // **An expired read is deliberately not re-folded** — it cannot be, since its
        // cursor is gone with it, and it should not be: its bucket already says exactly
        // what it saw, and extending it is the retroactive fabrication this rule removes.
        refold_live_reads(
            rec,
            allele_seq_buf,
            witnessed_runs_buf,
            refold_ids_buf,
            active_reads,
            contributors,
            region_end,
            junction,
        );

        Ok(true)
    }

    /// Open a fresh record at `pos` with REF span `span`, fetching
    /// the reference bases from `reference`.
    fn open_new(
        &mut self,
        chrom_id: u32,
        pos: u32,
        span: u32,
        reference: &dyn RefSeq,
    ) -> Result<&mut OpenPileupRecord, WalkerError> {
        if span > self.max_record_span {
            return Err(WalkerError::RecordTooWide {
                chrom_id,
                pos,
                span,
                cap: self.max_record_span,
            });
        }
        // A fresh `Vec` rather than the table's scratch: these bytes become the
        // record's REF allele and are kept for the record's whole lifetime, so
        // fetching into a reused buffer would only add a copy out of it.
        let mut ref_seq = Vec::new();
        reference
            .fetch_into(
                ContigId(chrom_id),
                u64::from(pos),
                u64::from(span),
                &mut ref_seq,
            )
            .map_err(|source| WalkerError::Fasta {
                chrom_id,
                start: pos,
                start_plus_len: pos + span,
                source,
            })?;
        let rec = match self.spare.pop() {
            Some(storage) => {
                OpenPileupRecord::on_storage(chrom_id, pos, ref_seq, storage, self.fold_capacity)
            }
            None => {
                OpenPileupRecord::with_fold_capacity(chrom_id, pos, ref_seq, self.fold_capacity)
            }
        };
        self.records.insert(pos, rec);
        // PANIC-FREE: the entry was just inserted on the previous
        // line; no concurrent mutation is possible because `&mut self`.
        Ok(self.records.get_mut(&pos).expect("just inserted"))
    }
}

/// Build the haplotype one read presents under an open record, **emitting only
/// what its events cover**, and return the extent they covered.
///
/// # What changed, and why it is the reason this whole step exists
///
/// Production's `apply_events_to_ref_into` emits a reference byte for every
/// offset no event covered — between events, and past the last one
/// ([open_record.rs:522-531](../../../../src/pileup/walker/open_record.rs#L522),
/// [:568-573](../../../../src/pileup/walker/open_record.rs#L568)). At a six-base
/// deletion locus a read that saw only the first two bases is folded as a full
/// witness of a six-base reference haplotype it never saw. **ng emits nothing for
/// a position no event covered** (spec §4, §6).
///
/// **Reads whose events tile the footprint come out byte for byte as before** —
/// there are no gaps to fill — which is what keeps the complete class
/// parity-comparable to production and makes every other divergence a measured
/// one rather than an accident.
///
/// # `ref_seq` is still needed, and not for filling
///
/// An `Insertion`/`Deletion` arm emits the **anchor base** from the reference
/// when no `Match` already emitted it. Normally the `Match` is there and the
/// read's own base wins, so nothing is borrowed; the corner is a read whose base
/// at the anchor was dropped — `N` or adaptor-masked — while its indel at that
/// position was still emitted. It witnessed *the indel* but not *the anchor
/// base's identity*. **Recorded as a known residual, not fixed** (spec §4): it is
/// one base inside an event the read genuinely witnessed, and discarding an
/// observed indel over a masked anchor loses more than it saves.
///
/// # The extent, and the trap in computing it
///
/// The returned span is the union of the events' **reference footprints**, in
/// absolute coordinates, **intersected with `[record_pos, record_end)`**.
/// `events_overlapping` clips a `Match` to the window but returns a `Deletion`
/// **whole** whenever its footprint intersects — so a deletion anchored before
/// the record comes back with its full run, and an unclipped union would put the
/// extent's start below `record_pos` at exactly the long-deletion loci this
/// change exists to fix (spec §8).
///
/// A `Deletion` witnesses every position it deletes, not just its anchor: the
/// read is evidence that those bases are absent. That is why `footprint_span()`
/// is `deleted_len + 1` and why `bases.len()` is **not** the number of positions
/// covered — an insertion adds bases without positions, a deletion positions
/// without bases (spec §8, §13).
///
/// # An empty `witnessed_runs` means the read witnessed **nothing** inside the record
///
/// Since C3 that is the only shape it can mean. A witness with a **hole** in it —
/// an interior `N`, a ref-skip — used to answer it too: one
/// `Partial { offset_in_locus, positions_covered }` could not describe two runs honestly, so
/// the read was discarded whole and counted in `reads_without_observation`. It now comes
/// back as two runs, which is this milestone's whole point (spec §1 goal 1).
///
/// **What that changes, and where it does not.** On DNA-seq, nothing: the §8 probe measured
/// **zero** holed witnesses in 225 million event-folds, because adaptor masking and the
/// dropped-indel rule always truncate from one side and modern Illumina puts `N`s at read
/// ends. On RNA-seq it is the difference between a spliced read being recorded and vanishing:
/// a `Skip` emits no event, so an intron cannot widen a record on its own, but an indel
/// allele spanning it can — and then the junction falls inside the footprint and the read
/// witnessed two exons (spec §8).
///
/// With the second shape gone, `reads_without_observation` narrows to what its name says
/// (spec §1 goal 2). It is now hard to reach at all: every caller filters an empty event
/// window before folding, and every event that overlaps the window contributes a non-empty
/// clipped run.
///
/// # Where the runs go
///
/// Into `witnessed_runs`, a buffer the **caller** owns and this function clears on entry,
/// exactly as it does `allele_seq` (arch §2). The caller then turns it into a
/// [`WitnessedRefPositions`] with `take_from` (a first fold) or `refill_from` (a re-fold),
/// and it is that second one — a swap, not a move — that keeps a widen from allocating.
/// Returning the set from here instead would have taken the buffer's storage with it and
/// left the next read to allocate again.
///
/// *Contract:* `witnessed_runs` holds the read's runs, non-empty and non-overlapping, or is
/// **empty** when the read witnessed nothing. The clear on entry is what makes the second
/// half true, and a leak there would be silent — the witness is a third of an observation's
/// identity, so two reads would stop sharing an observation, or share one that overstates
/// what either saw.
///
/// **It returns nothing, deliberately.** It answered a `bool` alongside the buffer until the
/// Milestone C review pointed out that the two are one fact stored twice: three sites
/// reconciled the copies by hand, and the `bool` could be *ignored* — the caller then folds a
/// read that witnessed nothing, which is the exact hazard `canonicalise_runs` was reshaped to
/// close one milestone earlier ("the buffer flows through the return value so that ignoring
/// the answer cannot compile"). The rule had been applied to the helper and not to the hot
/// function it exists for. Now the buffer is the only answer, and every caller has to go
/// through `take_from` or `refill_from` to get a witness at all — both of which say
/// "nothing" in their own return type.
///
/// **Preconditions on `events`** (every caller in this module
/// satisfies them; new callers must too):
/// 1. Every event's anchor lies inside the record's footprint
///    (`event.anchor_pos() >= record_pos`), **except** a `Deletion`, which
///    `events_overlapping` may return anchored before the record, and a claimed
///    junction insertion anchored exactly one base before it, which
///    [`window_of_read`] admits so its bases can be spelled as the record's prefix.
/// 2. Events are sorted by anchor position, non-decreasing.
/// 3. At a tied anchor, events appear in the order
///    `Match → Insertion → Deletion`. The Match must come first
///    so its read base is emitted at the anchor offset before the
///    Insertion/Deletion's `consumed_until` guard suppresses the
///    REF base. The cursor's CIGAR walk satisfies this by
///    construction (the M op preceding an I/D op emits its last
///    Match before the I/D's anchored event).
/// 4. Each event's **reach** — `anchor_pos() + footprint_span()`,
///    the first position past what it witnesses — is
///    non-decreasing. Preconditions 2 and 3 do *not* imply this:
///    two `Deletion`s anchored at *a* with `deleted_len` 5 then 2
///    satisfy both and reach *a+6* then *a+3*. The cursor's CIGAR
///    walk cannot emit that — a read deletes a run once, and the
///    op after a D op starts at the far end of it — so this is a
///    demand on new callers rather than a property of the current
///    ones, and it is what makes the run below grow monotonically.
pub(super) fn apply_events_into(
    allele_seq: &mut Vec<u8>,
    witnessed_runs: &mut WitnessedRefRuns,
    record_pos: u32,
    ref_seq: &[u8],
    events: &[ReadEvent],
    // The last reference position the walk's region owns — see
    // [`inserted_past_the_regions_last_base`], which is the only thing that reads it.
    region_end: Option<u32>,
) {
    allele_seq.clear();
    allele_seq.reserve(ref_seq.len() + 8);
    witnessed_runs.clear();

    debug_assert!(
        events.windows(2).all(|w| {
            let a = (w[0].anchor_pos(), event_kind_rank(&w[0]));
            let b = (w[1].anchor_pos(), event_kind_rank(&w[1]));
            a <= b
        }),
        "apply_events_into: events must be sorted by (anchor, Match<Insertion<Deletion); got {events:?}",
    );

    // Precondition 4, asserted separately from the sort because sorting does not
    // imply it: a longer deletion behind a shorter one at the same anchor is
    // sorted and reaches backwards. This is the assertion the `run_end.max(…)`
    // below defends against in release builds.
    debug_assert!(
        events.windows(2).all(|w| {
            let a = w[0].anchor_pos().saturating_add(w[0].footprint_span());
            let b = w[1].anchor_pos().saturating_add(w[1].footprint_span());
            a <= b
        }),
        "apply_events_into: each event's reach (anchor + footprint_span) must be non-decreasing; got {events:?}",
    );

    // Skip indices already consumed by an event so an indel does not re-emit an
    // anchor base a Match has already put down.
    let mut consumed_until: u32 = 0; // ref offset (exclusive) consumed by the last event
    let ref_len = ref_seq.len() as u32;
    let record_end = record_pos.saturating_add(ref_len); // exclusive

    // The witnessed run so far, in absolute reference coordinates, half-open.
    // `None` until the first event contributes a position.
    let mut witnessed: Option<(u32, u32)> = None;

    for ev in events {
        debug_assert!(
            ev.anchor_pos() >= record_pos
                || matches!(ev, ReadEvent::Deletion { .. })
                || (matches!(ev, ReadEvent::Insertion { .. })
                    && ev.anchor_pos().saturating_add(1) == record_pos),
            "apply_events_into: event anchor {} below record_pos {}",
            ev.anchor_pos(),
            record_pos,
        );
        let offset = ev.anchor_pos().saturating_sub(record_pos);

        // The positions this event witnesses, clipped to the record. Clipping is
        // the `Deletion` trap above; without it a deletion anchored before the
        // record drags the extent's start below `record_pos`.
        let event_start = ev.anchor_pos().max(record_pos);
        let event_end = ev
            .anchor_pos()
            .saturating_add(ev.footprint_span())
            .min(record_end);
        if event_start < event_end {
            match witnessed {
                None => witnessed = Some((event_start, event_end)),
                Some((run_start, run_end)) => {
                    if event_start > run_end {
                        // **A hole: the run in hand is finished, and another begins.**
                        // The read said nothing about the positions between them, and
                        // since C3 that is something the witness can *say* rather than a
                        // reason to throw the read away. Until C3 this branch cleared
                        // `allele_seq` and answered "nothing witnessed", so a spliced read
                        // whose junction fell inside a widened record vanished from it
                        // entirely — the failure this milestone exists to fix (spec §1
                        // goal 1, §8).
                        witnessed_runs.push((run_start, run_end));
                        witnessed = Some((event_start, event_end));
                    } else {
                        // `.max()`, not a plain `event_end`: under precondition 4 the
                        // two are equal — which is why no test can tell them apart,
                        // and why deleting the `.max()` fails nothing. It is the
                        // release build's defence for the input that precondition
                        // rules out (two deletions at one anchor, the longer first),
                        // where a plain assignment would shrink the run below what
                        // the read witnessed. It defends the **stated** precondition,
                        // not the cursor's output: the cursor cannot produce that
                        // input, so the debug assertion above is where a caller that
                        // could learns so.
                        witnessed = Some((run_start, run_end.max(event_end)));
                    }
                }
            }
        }

        match ev {
            ReadEvent::Match { base, .. } => {
                if offset < ref_len {
                    allele_seq.push(*base);
                }
                consumed_until = consumed_until.max(offset + 1);
            }
            ReadEvent::Insertion { seq, .. } => {
                if ev.anchor_pos().saturating_add(1) == record_pos {
                    // **A junction insertion re-homed onto the record's first base** (see
                    // [`claimed_junction_insertion`] — `window_of_read` admits no other
                    // insertion anchored before the record). Its anchor base belongs to
                    // the repeat ground before this region, so only the inserted bases
                    // are this record's to spell, and they go down *before* the first
                    // base — whose own `Match` still emits it, `consumed_until`
                    // untouched.
                    allele_seq.extend_from_slice(seq);
                } else {
                    // Insertion sits AFTER the anchor base; the anchor
                    // base itself is unchanged (in the ref-matching
                    // sense). Emit the anchor base if not already
                    // emitted, then append the inserted bases.
                    if offset < ref_len && offset >= consumed_until {
                        allele_seq.push(ref_seq[offset as usize]);
                    }
                    // **Unless the inserted bases are past the region's last base**, where
                    // they are ground this walk was not given. The anchor base above is
                    // still emitted: the read did witness it, and it matches, which is all
                    // this region can say about that read. See
                    // [`inserted_past_the_regions_last_base`].
                    if !inserted_past_the_regions_last_base(ev, region_end) {
                        allele_seq.extend_from_slice(seq);
                    }
                    consumed_until = consumed_until.max(offset + 1);
                }
            }
            ReadEvent::Deletion {
                anchor_ref_pos,
                deleted_len,
                ..
            } => {
                // DEL: keep the anchor base, drop the next
                // `deleted_len` reference bases.
                let anchor_inside = *anchor_ref_pos >= record_pos;
                if anchor_inside && offset < ref_len && offset >= consumed_until {
                    allele_seq.push(ref_seq[offset as usize]);
                }
                let skip_until = anchor_ref_pos
                    .saturating_add(1)
                    .saturating_add(*deleted_len)
                    .saturating_sub(record_pos);
                consumed_until = consumed_until.max(skip_until);
            }
        }
    }

    // The run still open when the events ran out. Half-open in and half-open out since C1 —
    // the inclusive `RefSpan` this used to return was the one place the two conventions met,
    // and its `- 1` here paired with a `+ 1` in `witness_of`. A set is held half-open so
    // merging needs neither.
    //
    // The runs are pushed in the order the events arrive, which precondition 4 makes
    // ascending and non-overlapping — so `take_from` / `refill_from` canonicalise a set that
    // is already canonical. They still run: the precondition is a demand on callers, and a
    // caller that breaks it should get a merged set rather than a witness that lies.
    if let Some(run) = witnessed {
        witnessed_runs.push(run);
    }
}

/// Owning wrapper around [`apply_events_into`]. Kept so unit tests (and any
/// caller that isn't on the hot path) don't have to hoist two buffers manually. The
/// hot-path call in `process_position` goes through the `_into` variant against buffers
/// on `OpenPileupRecordTable`.
///
/// Returns the bases **and** the witnessed set, or `None` when the read got no observation
/// — a caller that wanted only the bases would be able to ignore the very distinction this
/// step introduces.
#[cfg(test)]
pub(super) fn apply_events(
    record_pos: u32,
    ref_seq: &[u8],
    events: &[ReadEvent],
    region_end: Option<u32>,
) -> Option<(Vec<u8>, WitnessedRefPositions)> {
    let mut out = Vec::new();
    let mut runs = WitnessedRefRuns::new();
    apply_events_into(&mut out, &mut runs, record_pos, ref_seq, events, region_end);
    Some((out, WitnessedRefPositions::take_from(&mut runs)?))
}

/// Order rank for the tied-anchor precondition on
/// [`apply_events_into`]: at the same anchor, Match must come
/// before Insertion which must come before Deletion. The cursor's
/// CIGAR walk produces this order naturally; the rank is just a
/// total order for the debug-assert.
fn event_kind_rank(ev: &ReadEvent) -> u8 {
    match ev {
        ReadEvent::Match { .. } => 0,
        ReadEvent::Insertion { .. } => 1,
        ReadEvent::Deletion { .. } => 2,
    }
}

/// The three record fields a fold mutates, split-borrowed out of an
/// [`OpenPileupRecord`] so the caller can hold `allele_seq_buf` — which lives on the
/// *table*, not the record — mutably at the same time.
///
/// Grouped rather than passed as three parameters because they always travel together
/// and always come from the same destructure: a fold that could touch the buckets
/// without being able to record a read that produced no observation would be the A5
/// defect, spelled in the type.
struct RecordFoldState<'a> {
    alleles: &'a mut Vec<OpenAllele>,
    folded_reads: &'a mut FoldedReads,
    reads_without_observation: &'a mut Vec<u32>,
    reads_discarded_by_cap: &'a mut Vec<u32>,
}

/// Fold one read into one open record, exactly once: build the haplotype its events
/// present, place it in the matching bucket, and record what it contributed.
///
/// **Idempotent by construction** — the read's prior contribution is subtracted from
/// whichever bucket it was in before the new one is added, which is what makes "each
/// (record, read) pair folds exactly once over the record's lifetime" hold across
/// re-folds. That invariant is the single thing most likely to be lost in a port: a
/// six-base footprint would otherwise count a spanning read six times.
///
/// Its sibling [`refold_live_reads`] deliberately does **not** call this: a widen re-places
/// a read without re-deciding its quality, which this function would recompute.
///
/// `bq_fallback` is `min_bq_for_read`'s answer for an **empty** window, which no caller can
/// reach: a read with no events in the window yields no observation a line below. The
/// contributor path passes the contributor's walker-position BQ anyway, because that is
/// what production passes and the parity claim is about the walk.
#[allow(
    clippy::too_many_arguments,
    reason = "one read folded into one record, and the bound the walk was given — see \
              `inserted_past_the_regions_last_base`, which is the only thing that reads it"
)]
fn fold_read_into_record(
    record: &mut RecordFoldState<'_>,
    allele_seq_buf: &mut Vec<u8>,
    witnessed_runs_buf: &mut WitnessedRefRuns,
    rec_pos: u32,
    active: &super::active_read_set::ActiveRead,
    window_events: &[ReadEvent],
    bq_fallback: u8,
    region_end: Option<u32>,
) {
    let RecordFoldState {
        alleles,
        folded_reads,
        reads_without_observation,
        // The fold does not decide what the cap removed — that is registered by
        // `process_position` after this loop, from ids the walk hands down.
        reads_discarded_by_cap: _,
    } = record;
    apply_events_into(
        allele_seq_buf,
        witnessed_runs_buf,
        rec_pos,
        &alleles[0].seq,
        window_events,
        region_end,
    );
    // **The buffer is the answer, and taking it is where "no observation" is decided.** The
    // fold used to ask `apply_events_into` for a `bool` and then take the buffer separately,
    // which stored one fact twice and let the answer be ignored (Milestone C review, F1).
    //
    // **Taking rather than refilling** because the state below is built fresh: this function
    // also runs on a *re*-fold at a later walker position, where the read's previous witness
    // is dropped by the `remove` and its storage with it — which costs nothing while a
    // witness is one or two runs, since those are inline. If a multi-junction witness ever
    // makes this path allocate, `refold_live_reads`' in-place refill is the shape to copy.
    let Some(witnessed) = WitnessedRefPositions::take_from(witnessed_runs_buf) else {
        // A5: **which** reads these were, as a per-record set. The path is reached at
        // every position the record is affected at, so a counter here would multiply
        // by the footprint length (spec §4).
        note_no_observation(reads_without_observation, active.read_id);
        // **The read witnessed nothing inside this record**, which since C3 is the only way
        // to reach here — a witness with a hole now arrives as two runs rather than as
        // nothing at all.
        //
        // **The prior contribution still has to come off first**, and the mechanism is kept
        // rather than trimmed with the case that motivated it: a bare early return would
        // strand a live contribution in a bucket for a read that has no observation, breaking
        // `chain_ids.len() <= num_obs` silently. The arrival that made it ordinary — a read
        // folding contiguously and then splitting when the window widened — is gone, and what
        // remains is a defence for a state no input reaches, which is worth its four lines
        // because the failure is a wrong number rather than a crash (spec §4).
        if let Some(prev) = folded_reads.remove(active.read_id) {
            subtract_contribution(&mut alleles[prev.allele_index].support, &prev.contribution);
        }
        return;
    };

    // PANIC-FREE, and the assert states the invariant rather than defending against it:
    // the record's left edge is its anchor and never moves and a widen only extends the
    // right, so a read's event window over the record only grows — a read that witnessed
    // nothing cannot start witnessing something on a re-fold. That is why nothing removes it
    // from the set, and why a removal path would be code no input can reach. (Before C3 the
    // same conclusion followed from "a hole inside the footprint stays a hole"; the reason is
    // now the simpler one.)
    debug_assert!(
        !reads_without_observation.contains(&active.read_id),
        "read {} folded after having been recorded as witnessing nothing at all",
        active.read_id,
    );

    let base_quality = min_bq_for_read(window_events, bq_fallback);
    let ln_q = minted_ln_read_error(
        &active.read.quality_errors,
        base_quality,
        active.read.mq_log_err,
    );
    let mapq = u32::from(active.read.mapq);
    let new_contribution = AlleleSupportStats {
        num_obs: 1,
        q_sum: ln_q,
        fwd: u32::from(!active.read.is_reverse_strand),
        // **Against the anchor base, not the record's whole stretch.** The stretch is not
        // final while reads fold — a widen extends it to the right, and a read that ended
        // before the widen never folds again — so a count taken against it would depend on
        // when the widen arrived. The anchor never moves. At a wider record every read, ref
        // or alt, has the same extra bases on its right, and the test compares the two shares
        // against each other, so the shift cancels (`calling_quality.md` §6.2).
        placed_left: u32::from(read_placed_left(
            u64::from(active.read.alignment_start),
            u64::from(active.read.alignment_end),
            u64::from(rec_pos),
            u64::from(rec_pos),
        )),
        low_quality: u32::from(crate::locus_generation::is_low_base_quality(base_quality)),
        mapq_sum: mapq,
        mapq_sum_sq: (mapq as u64) * (mapq as u64),
        misplacement: crate::types::MisplacementTally::of_read(active.read.ln_placed),
    };

    // **One lookup, not two.** This read either is already folded into this record — a
    // re-fold at a later position of the same footprint, whose old contribution has to come
    // off its bucket first — or it is arriving for the first time. Both cases end by storing
    // its state under the same key, so locating the slot once answers both questions, on a
    // table that is entered once per (read × record) and so ~113 M times over one
    // whole-genome contig.
    //
    // The removal *shape* is still available where it is genuinely a removal — the
    // no-observation path above — and only the common path changed.
    let slot = folded_reads.locate(active.read_id);
    if let Ok(index) = slot {
        // PANIC-FREE: `locate` returned `Ok`, and nothing between there and here touches
        // the table.
        let prev = folded_reads
            .at(index)
            .expect("locate returned an occupied slot");
        let prev_index = prev.allele_index;
        let prev_contribution = prev.contribution;
        subtract_contribution(&mut alleles[prev_index].support, &prev_contribution);
    }
    // Borrowed lookup; only `clone()` the bytes when adding a genuinely new allele. In
    // SNP/REF steady state every contributor lands in the same existing bucket, so the
    // clone path never fires.
    let new_index = match find_allele_index(alleles, allele_seq_buf) {
        Some(index) => index,
        None => {
            alleles.push(OpenAllele::new(allele_seq_buf.clone()));
            alleles.len() - 1
        }
    };
    add_contribution(&mut alleles[new_index].support, &new_contribution);
    let state = FoldedReadState {
        allele_index: new_index,
        contribution: new_contribution,
        chain_id: active.chain_id,
        read_group: active.read.read_group,
        witnessed,
        aligned_end_exclusive: active.read.alignment_end.saturating_add(1),
        aligned_start: active.read.alignment_start,
        class: active.read.class,
    };
    folded_reads.store_at(slot, active.read_id, state);
}

/// Re-place every **live** read already folded into this record against the window it now
/// has. Called from `widen`, immediately after `alleles[0]` grows — see the comment there
/// for why the contributor-only re-fold production does is not enough.
///
/// # It moves the read; it does not re-decide anything
///
/// The read's **`contribution` is carried across untouched** and only its bases, its
/// bucket and its `witnessed` extent are recomputed. That is not an optimisation, it is
/// the correctness argument: a widen changes *which positions the record covers*, not
/// *what quality evidence a read carried*. `q_sum` in particular encodes decisions the
/// **walk** took at earlier positions and replayed into the fold — a mate-overlap loser's
/// zeroed Match, an agree-case keeper's summed BQ — and those live on the `ReadContribution`
/// of the position they were taken at, which is long gone by the time a later widen fires.
/// Recomputing quality here would silently undo every reconciliation made earlier in the
/// record's footprint, which is exactly the failure spec §5 names: *"forget the replay and
/// reconciliation silently applies at one position out of a record's whole footprint"*.
///
/// A **contributor at this position** is skipped outright: the fold loop is about to
/// re-fold it *with* its mate-overlap replay, so re-placing it here is work whose result is
/// overwritten a moment later.
///
/// **Unpinned, and deliberately so — the honest state of this line.** Mutating the skip away
/// leaves the whole suite green, and the reason is the carry above: a contributor re-placed
/// here keeps its old contribution, and the fold loop then subtracts that and adds the
/// recomputed one, landing on the same final state. The residue is bucket *creation* order,
/// which decides the order alleles are emitted in, and buckets left transiently empty, which
/// `evict_unsupported_alleles` clears at the end of the same call. So the skip earns its
/// place on cost, not on correctness — it was load-bearing before the contribution was
/// carried, and it is kept because re-placing every contributor twice per widen is pure
/// waste. Do not read the absence of a failing test here as the absence of a reason.
///
/// An **expired** read is skipped because it cannot be reached — its cursor went with it —
/// and should not be: its bucket already says exactly what it saw, and extending it is the
/// retroactive fabrication this whole rule removes.
///
/// Reads are taken in **`read_id` order**, not `folded_reads` iteration order: that map is
/// an `AHashMap` with a per-process seed, and bucket *creation* order decides the emitted
/// allele order, so working in hash order would make the output differ run to run.
#[allow(
    clippy::too_many_arguments,
    reason = "one step of the walk, called from one place, and every argument is a \
              different thing the walk holds — the same reasoning as `process_position`, \
              which hands most of them down"
)]
fn refold_live_reads(
    rec: &mut OpenPileupRecord,
    allele_seq_buf: &mut Vec<u8>,
    witnessed_runs_buf: &mut WitnessedRefRuns,
    ids: &mut Vec<u32>,
    active_reads: &ActiveReads,
    contributors: &[ReadContribution],
    region_end: Option<u32>,
    junction: Option<JunctionAtRegionStart>,
) {
    // Already ascending: `folded_reads` is ordered by `read_id`, so the sort this used to
    // run is gone. The ids are still copied out rather than iterated in place, because the
    // loop below removes from the table it is walking.
    ids.clear();
    ids.extend(rec.folded_reads.keys());

    let rec_pos = rec.pos;
    let rec_end = rec.footprint_end_exclusive();
    let OpenPileupRecord {
        alleles,
        folded_reads,
        reads_without_observation,
        ..
    } = rec;
    for &read_id in ids.iter() {
        if contributors.iter().any(|c| c.read_id == read_id) {
            continue;
        }
        let Some(active) = active_reads.get_by_read_id(read_id) else {
            continue;
        };
        // PANIC-FREE: `read_id` was just taken from this map's keys, and nothing between
        // then and here removes an entry other than this loop — which `continue`s past
        // any id it has already handled, each id appearing once.
        //
        // **The scalars are copied out; the witness deliberately is not.** It is a set
        // since C1, so lifting the whole state out with a `*` would clone it only to drop
        // it a few lines later — the storage the refill below wants to reuse. The pattern
        // is still exhaustive, so a field added to `FoldedReadState` has to be decided here
        // rather than silently carried stale.
        let &FoldedReadState {
            allele_index: previous_allele_index,
            contribution: previous_contribution,
            chain_id: _,
            read_group: _,
            witnessed: _,
            aligned_end_exclusive: _,
            aligned_start: _,
            class: _,
        } = folded_reads
            .get(read_id)
            .expect("the id came from this record's own fold state");
        let window = window_of_read(active, rec_pos, rec_end, junction);

        apply_events_into(
            allele_seq_buf,
            witnessed_runs_buf,
            rec_pos,
            &alleles[0].seq,
            &window,
            region_end,
        );
        // **The refill is the decision, and it comes first.** It **swaps**, so the read's
        // old witness storage goes back into the buffer rather than being dropped and a
        // re-fold of a spilled witness allocates nothing however many times the record
        // widens (arch §2, Milestone B review M2). Doing it before the bucket work means
        // there is no window in which the read's witness and its `allele_index` disagree,
        // and no second copy of "did this read witness anything" to keep in step with the
        // buffer (Milestone C review, F1).
        let refilled = folded_reads
            .get_mut(read_id)
            .expect("the id came from this record's own fold state")
            .witnessed
            .refill_from(witnessed_runs_buf);
        if !refilled {
            // **Unreachable since C3, and kept as the invariant's statement.** This was
            // the arrival that made the drop ordinary rather than a corner: a read folded
            // contiguously, the record widened right across an interior gap, and the read
            // that had an observation a moment ago had none. A hole is now two runs, and a
            // widening window only *adds* events to a read already folded here — so a read
            // reaching this branch would have to have witnessed nothing, having witnessed
            // something a moment ago. The removal and the subtraction stay because the
            // failure they prevent is a live contribution stranded in a bucket, which is a
            // wrong number rather than a crash (see `fold_read_into_record`).
            note_no_observation(reads_without_observation, read_id);
            folded_reads.remove(read_id);
            subtract_contribution(
                &mut alleles[previous_allele_index].support,
                &previous_contribution,
            );
            continue;
        }

        let new_index = match find_allele_index(alleles, allele_seq_buf) {
            Some(index) => index,
            None => {
                alleles.push(OpenAllele::new(allele_seq_buf.clone()));
                alleles.len() - 1
            }
        };
        // Guarded, and not only to save work: subtracting and re-adding the same `f64`
        // into the same bucket is not the identity, and would put rounding noise into
        // `q_sum` at every widen for every read that did not move.
        if new_index != previous_allele_index {
            subtract_contribution(
                &mut alleles[previous_allele_index].support,
                &previous_contribution,
            );
            add_contribution(&mut alleles[new_index].support, &previous_contribution);
        }
        // **The destination is destructured exhaustively, not patched by assigning two
        // fields.** A re-place has to decide *every* field of the state it leaves behind.
        // Assigning `allele_index` and `witnessed` and letting the rest ride means a field
        // added to `FoldedReadState` errors at the fold literal in `fold_read_into_record`
        // and is silently carried stale here — which is precisely how `witnessed` itself
        // went wrong before A3, and the field's own doc records the consequence as "a
        // wrong depth with no error". A pattern with no `..` makes the compiler ask the
        // question at both sites; before C1 this was a whole-struct assignment, which
        // asked it the same way.
        let state = folded_reads
            .get_mut(read_id)
            .expect("the id came from this record's own fold state");
        let FoldedReadState {
            // The one the re-place still has to decide; the witness was refilled above.
            allele_index,
            witnessed: _,
            // The rest are facts about the read, which a widen does not change — see the
            // "it moves the read; it does not re-decide anything" note above.
            contribution: _,
            chain_id: _,
            read_group: _,
            aligned_end_exclusive: _,
            aligned_start: _,
            class: _,
        } = state;
        *allele_index = new_index;
    }
}

/// Drop every non-REF bucket no read is folded into, remapping the fold state.
///
/// **Required by A3's REF-only widening, not merely tidy.** Production's
/// append-to-every-bucket kept a re-folding read landing back in its *existing* bucket;
/// without it, a read that re-folds after a widen lands somewhere new and leaves the old
/// bucket behind at `num_obs == 0`. `find_allele_index` is a **linear scan with a full
/// byte compare**, run once per (record, contributor) at every position of the footprint,
/// and the comment above it — "records typically carry ≤ a few alleles" — stops being true
/// exactly at the long-deletion loci this port exists to fix (spec §7).
///
/// Called at the end of the fold rather than inside `widen`, because the empties are
/// created *by* the re-fold that a widen triggers, not by the widen itself.
///
/// `alleles[0]` is never evicted: it is the REF sequence, it is what `ref_span()`
/// measures, and production creates it with zero observations by design. The
/// counter-pressure spec §7 names is paid right here — a positional `allele_index` on
/// `FoldedReadState` has to be remapped, which is why a mapping is built rather than the
/// buckets simply retained.
fn evict_unsupported_alleles(alleles: &mut Vec<OpenAllele>, folded_reads: &mut FoldedReads) {
    if alleles.len() < 2 || alleles[1..].iter().all(|a| a.support.num_obs > 0) {
        return;
    }
    // `None` is "evicted", rather than a `usize::MAX` sentinel. The sentinel makes the
    // evicted state *representable* as an index, so a missed remap is a plausible-looking
    // subscript rather than a type error — and this project has hit that trap in release
    // twice already ([locus_generation/mod.rs:79](super::super)). With `Option` the only way
    // past it is an `expect` that says what went wrong.
    let mut mapping: Vec<Option<usize>> = Vec::with_capacity(alleles.len());
    let mut index = 0usize;
    alleles.retain(|allele| {
        let keep = index == 0 || allele.support.num_obs > 0;
        index += 1;
        // `kept` was a third counter tracking what `mapping` already knows.
        mapping.push(keep.then(|| mapping.iter().filter(|slot| slot.is_some()).count()));
        keep
    });
    for state in folded_reads.values_mut() {
        // PANIC-FREE, and the message says why: every bucket a folded read points at holds
        // that read's own `num_obs`, so it is never one of the evicted ones. Reaching the
        // `expect` would mean the fold state and the bucket totals had drifted apart.
        state.allele_index = mapping[state.allele_index].expect(
            "a folded read pointed at a bucket with no support — the fold state and the \
             bucket totals have drifted",
        );
    }
}

/// Find or create the allele bucket inside a record matching `seq`.
/// Returns the bucket index. Linear scan is fine — records
/// typically carry ≤ a few alleles.
///
/// Takes `&mut Vec<OpenAllele>` rather than `&mut OpenPileupRecord`
/// so the caller can hold an independent borrow on the record's
/// `ref_seq` (e.g. for [`apply_events_into`]) at the same time.
/// This is what lets `process_position` avoid cloning `ref_seq` per
/// affected record. Mi6 in `ia/reviews/pileup_2026-05-09.md`.
#[cfg(test)]
pub(super) fn find_or_create_allele_index(alleles: &mut Vec<OpenAllele>, seq: Vec<u8>) -> usize {
    if let Some(idx) = alleles.iter().position(|a| a.seq == seq) {
        idx
    } else {
        alleles.push(OpenAllele::new(seq));
        alleles.len() - 1
    }
}

/// Borrowed lookup variant: matches `seq` against existing alleles
/// without taking ownership. Used by the hot-path fold so the
/// caller can run an equality check against a reusable buffer and
/// only `clone()` the bytes when a genuinely new allele is added.
/// L10 in `ia/reviews/perf_pileup_2026-05-10.md`.
pub(super) fn find_allele_index(alleles: &[OpenAllele], seq: &[u8]) -> Option<usize> {
    // **One base is the case, not a case.** A record is one reference base wide unless an
    // indel widened it, and a read folding into it presents one base — so this comparison
    // is `&[u8]` against `&[u8]`, both of length one, ~113 M times over a whole-genome
    // contig. Slice equality checks the lengths and then calls the platform's `memcmp`,
    // and for a single byte the call is the whole cost.
    if let [single] = seq {
        return alleles
            .iter()
            .position(|a| matches!(a.seq.as_slice(), [candidate] if candidate == single));
    }
    alleles.iter().position(|a| a.seq.as_slice() == seq)
}

/// Process all events at `walker_pos` from the given list of
/// per-read contributions. Each contributor MUST have at least
/// one event at `walker_pos` (anchor == walker_pos); silent reads
/// (e.g. inside their own deletion or an N-skip at this pos) are
/// already filtered out by the caller.
///
/// 1. Step 3 — identify candidate records per event. Each event
///    either merges into an existing overlapping record or opens
///    a fresh one. Record keys touched here go into `affected`.
///
/// 2. Step 4-6 — for each affected record, fold every contributor
///    whose events overlap the record's footprint exactly once
///    into the matching allele bucket. The fold uses the
///    contributor's full event list (not just events_at_pos) so
///    that compound alleles spanning the whole record's footprint
///    collapse into a single allele bucket.
///
/// Records that already existed at walker_pos but were *not*
/// affected at this step are not re-folded — those reads were
/// folded at the walker step where the record was created or
/// widened, and folding again here would double-count.
/// **Whether this event's only content sits past the region's last base** — an insertion
/// anchored on that base, whose inserted bases are ground this walk was not given.
///
/// # The same bound that truncates a deletion, applied to an insertion
///
/// [`clamped_to_region`] stops a deletion's footprint at the region's last base, so a deletion
/// crossing the edge becomes the bases it removes *inside* the region and whatever removes the
/// rest is the next region's to explain. An insertion has no reference footprint of its own: its
/// anchor base is unchanged — it is there because a VCF record needs a base, not because the
/// variant touches it — and its inserted bases sit **between** the anchor and the position after
/// it. Anchored on the last base, that is entirely outside the region, so the same clamp leaves
/// nothing of it and the event contributes no allele here.
///
/// # Why it matters, measured
///
/// A run's ground is typed and **two generic regions are never adjacent** (see
/// [`WalkerState::region_end`](super::genome_walk)), so a generic region's last base always abuts
/// a repeat tract, a bundle or a satellite. Until the tract generator was wired in nothing else
/// described that ground, and the insertion was the only record of it. Now the tract path
/// describes the same event as a length change one base along, and both were written: **62 of
/// 68 new false indel calls across the three GIAB samples at 30× were one variant written
/// twice**, 57 of them a generic record sitting exactly one base before a tract record
/// (`doc/devel/reports/implementations/ng_ssr_loop_c4_2026-09-02.md`).
///
/// **The owner's ruling, 2026-09-02**, on the example above: *"the A belongs to the str, not to
/// the snp/indel. It would be different if it were an indel that crosses the boundary, but this
/// is not the case. This is an indel inside the str that happens to be coded inside the generic
/// segment, but it does not belong in there."* An indel that genuinely starts inside the generic
/// ground — one that removes the last base and continues into the tract — is untouched by this:
/// it is a deletion, its anchor is earlier, and the clamp above already gives it the part inside.
///
/// # What it costs
///
/// **An insertion at the last base of the last analysed region of a stretch is dropped and
/// nothing describes it**, because the walk is given one region at a time and cannot see whether
/// another follows. On HG002's benchmark ground at 30× that costs nothing: of the 27 insertions
/// anchored on a generic region's last base, 26 are followed by a repeat tract and one by a
/// bundle, and none sits at an edge with no successor. Of the 27, 25 are a record the tract path
/// also wrote; the two that are not are a bundle's edge, where nothing can call it either way,
/// and one tract the repeat path called as reference.
fn inserted_past_the_regions_last_base(event: &ReadEvent, region_end: Option<u32>) -> bool {
    matches!(event, ReadEvent::Insertion { .. }) && region_end == Some(event.anchor_pos())
}

/// **The junction at a region's first base**: the walked region begins immediately after
/// repeat-path ground — a tract, bundle or satellite ends on the base before it — and
/// `repeat_last_base` is that ground's last reference base, the byte the junction
/// convention compares an insertion's spelling against. `None` wherever the region's
/// left edge is anything else: a contig start, a requested-region edge, or a walk that
/// was never pointed at a region. Resolved once per region by the walker (the reference
/// is at hand there and not at region begin) and read by [`claimed_junction_insertion`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct JunctionAtRegionStart {
    /// The region's first reference position, 1-based.
    pub(super) first_base: u32,
    /// The reference base at `first_base - 1` — the repeat ground's last base.
    pub(super) repeat_last_base: u8,
}

/// **Whether this event is a junction insertion this region must claim** — the mirror of
/// [`inserted_past_the_regions_last_base`], for the region that *begins* beside the
/// repeat rather than the one that ends beside it.
///
/// # The same convention, read from the other side
///
/// A mapper anchors an insertion on the base before the inserted run, so an insertion
/// between a repeat tract's last base and the flank after it is anchored **inside the
/// tract's ground** — one base before this region's first. Who owns its bases is settled
/// by the spelling convention the tract path applies at its right junction
/// (`locus_generation/ssr.rs`, `tract_span_from_input`): the insertion is the tract's
/// when its last inserted base equals the tract's last base, because left-alignment can
/// carry it into the repeat; otherwise it is the flank's. This predicate is the exact
/// complement of that rule, so every insertion on the line is owned by one path and only
/// one: claim it here exactly when the repeat path refuses it.
///
/// # Why the claim has to reach across the region's edge
///
/// Without it the event is **nobody's**: the anchor sits outside this region, so the
/// record it opened was discarded by the generator's region clamp, and the repeat path
/// had already expelled the spelling — measured on HG002's benchmark ground at 30× as 22
/// tracts whose right answer went silent and 26 more whose allele was never offered
/// (`doc/devel/ng/research/tract_accuracy_program_report.md` §L4). The claim re-homes
/// the event onto the region's **first base**: the record covers that base alone, and
/// [`apply_events_into`] spells the inserted bases before it — the only spelling that
/// keeps the emitted locus off the repeat's ground.
///
/// # The byte comparison is the convention restated, not the working gate
///
/// The generic path's read preparer **left-aligns** every read it admits, and
/// left-alignment is what actually moves a repeat-extending insertion away from this
/// junction: spelled leftmost, it anchors at the repeat's *left* edge, where the existing
/// rules already route it. Measured end to end, disabling the byte check changes no
/// answer on this module's fixtures — an insertion whose last base equals the repeat's
/// last base does not reach the walk anchored here. The check stays because this
/// predicate states who owns the event, and an ownership rule that silently leaned on an
/// upstream normalizer would break the day a read reaches the walk unnormalized.
fn claimed_junction_insertion(event: &ReadEvent, junction: Option<JunctionAtRegionStart>) -> bool {
    let Some(junction) = junction else {
        return false;
    };
    let ReadEvent::Insertion { seq, .. } = event else {
        return false;
    };
    event.anchor_pos().saturating_add(1) == junction.first_base
        && !seq.last().is_some_and(|&last_inserted| {
            crate::locus_generation::right_junction_insertion_extends_the_repeat(
                last_inserted,
                junction.repeat_last_base,
            )
        })
}

/// **The region's first base, when this event is a deletion the region must claim** — one
/// anchored before the region whose deleted run reaches into it. `None` for every other event,
/// and wherever the table was never pointed at a region.
///
/// # Why the region has to claim it
///
/// The walk folds events anchored before its region, because reads begin there, and the
/// generator drops every record anchored outside the region. A deletion anchored on the base
/// before the region, removing the region's first base, opened a record anchored outside —
/// and every other read's base at the region's first position folded into that same record,
/// because it covered that position. The record was dropped and the position with it: no
/// record in the psp, nothing called there. Measured over the three GIAB samples' benchmark
/// regions at 300×, 98 of the 872 ordinary regions that follow repeat ground lost that base,
/// 97 of them this way; three were GIAB truth SNPs (HG002 chr1:157974730, where three reads
/// of about 200 delete the `G` after an `A16` tract).
///
/// # What the claim gives the record
///
/// The record starts on the region's first base and covers only the deleted bases inside the
/// region; [`apply_events_into`] already spells a deletion anchored before its record as those
/// bases removed, with no anchor base. This is the region's *end* rule read from the other
/// side: there a footprint is stopped at the region's last base, and the bases past it are the
/// next region's to explain (owner, 2026-09-02, `WalkerState::region_end`); here the bases
/// before the region are the previous region's, and the ones inside are this one's.
///
/// # Why at every region start and not only beside repeat ground
///
/// Unlike [`claimed_junction_insertion`], this needs no [`JunctionAtRegionStart`]. The
/// insertion claim settles which of two paths owns one event, so it has to match the repeat
/// path's spelling convention; a deletion's bases inside the region have no other owner
/// whatever lies before the edge. At a requested-region edge the lost base is lost the same
/// way and nothing else will explain it, and at a contig's first base no read can be anchored
/// before it.
fn deletion_claimed_at_region_start(
    event: &ReadEvent,
    region_first_base: Option<u32>,
) -> Option<u32> {
    let first = region_first_base?;
    let ReadEvent::Deletion {
        anchor_ref_pos,
        deleted_len,
        ..
    } = event
    else {
        return None;
    };
    let reach = anchor_ref_pos
        .saturating_add(1)
        .saturating_add(*deleted_len);
    (*anchor_ref_pos < first && reach > first).then_some(first)
}

/// The events of `read` that fold into a record at `[rec_pos, rec_end)`: everything
/// overlapping the footprint and — when the record sits on a junction's first base — the
/// junction insertion the region claims from the base before it
/// ([`claimed_junction_insertion`]).
///
/// The widened query starts one base early, so it also returns events that are **not**
/// this record's: a `Match` on the repeat's last base, or an insertion there whose
/// spelling belongs to the repeat. Those are filtered back out. A `Deletion` is kept
/// whatever its anchor — and **that keeps one class of deletion the ordinary window
/// would not have returned**, which the rule below states rather than hides.
///
/// # What the widening admits, and what it is worth
///
/// [`events_overlapping`](super::cigar_cursor::CigarCursor::events_overlapping) returns a
/// deletion when its *footprint* — the anchor plus the deleted bases — meets the queried
/// range. Over the ordinary `[rec_pos, rec_end)` that is a deletion **covering** the
/// record's own ground, which is why it must be kept: it is removing the base the record
/// sits on. Over `[rec_pos - 1, rec_end)` the same test also admits a deletion whose
/// footprint **stops at `rec_pos`** — it covers the base before this record and not this
/// one. The ordinary window would have returned nothing for such a read but its `Match`.
///
/// Kept anyway, so the read's `ln ε` here is floored by that deletion's quality proxy
/// rather than by its own base quality — at the region's first base, and at no other
/// column of the walk. **Measured over 10 Mb of tomato chromosome 1 at 103.5×**: 8,685
/// columns are a region's first base beside repeat ground, they carry 796,886 read-folds,
/// **31** of those folds keep a deletion that stopped short, and in **21** of them it
/// lowers the read's minted error — by 1 to 10 Phred points, at three columns. At the
/// worst of the three the observation's `q_sum` is −626.5 where the base's own qualities
/// alone give −638.7, 1.9% over 76 reads.
///
/// **Left as it is, on the owner's ruling of 2026-09-08**, and the reason is not that the
/// case is small. Down-weighting a read that sits beside an indel is a defensible thing to
/// do at a tract boundary, where placement is least certain; what is not defensible is
/// leaving it looking like a consequence of the ordinary window's promise, which it is
/// not. Narrowing it to `footprint reaches rec_pos` is one line and would change the
/// emitted psp at those three columns per 10 Mb — and would buy nothing else, because
/// [`fast_column`](super::fast_column) has to refuse this column regardless: the same
/// widened window can hand the fold a claimed junction insertion, which that lane has no
/// allele for.
fn window_of_read(
    active: &super::active_read_set::ActiveRead,
    rec_pos: u32,
    rec_end: u32,
    junction: Option<JunctionAtRegionStart>,
) -> super::cigar_cursor::EventsOverlapping {
    let Some(junction) = junction.filter(|junction| junction.first_base == rec_pos) else {
        return active
            .cursor
            .events_overlapping(rec_pos, rec_end, &active.read);
    };
    let mut window = active
        .cursor
        .events_overlapping(rec_pos - 1, rec_end, &active.read);
    window.retain(|ev| match ev {
        ReadEvent::Deletion { .. } => true,
        ReadEvent::Match { .. } => ev.anchor_pos() >= rec_pos,
        ReadEvent::Insertion { .. } => {
            ev.anchor_pos() >= rec_pos || claimed_junction_insertion(ev, Some(junction))
        }
    });
    window
}

/// **How many reference positions a record carrying this event has to cover** — the ground
/// every read at the locus is then asked to account for.
///
/// For a `Match` and a `Deletion` this is [`ReadEvent::footprint_span`], the positions the
/// event is itself evidence about: a match speaks for the base it sits on, and a deletion for
/// every base it removes, because a read crossing them without spending a base is evidence they
/// are absent. **An insertion is the exception, and it needs `inserted_len + 1`** where it
/// witnesses only its anchor.
///
/// # Why an insertion's record is wider than the insertion witnesses
///
/// A record's reference positions are the only ground a read is compared over. Give an
/// insertion one base and the only question ever put to a read is *do you show the reference
/// base at the anchor?* — and a read shows that base whether or not it carries the insertion,
/// because the inserted sequence sits *after* it. Two populations of read then answer
/// "reference" with no evidence for it:
///
/// - **a read that stopped at the anchor.** It had no bases left with which to show the
///   insertion, so the mapper wrote none. Over one base of ground it is a complete observation
///   equal to the reference; over `inserted_len + 1` it no longer reaches the far side and
///   becomes a partial one — compatible with both alleles and counted for neither, which is
///   what a read that saw nothing should contribute.
/// - **a read the mapper laid flat across a tandem repeat.** Where the inserted sequence is a
///   copy of a repeat unit, aligning the read against the reference with a few substitutions is
///   cheaper than opening a gap, so the CIGAR carries no insertion at all. Over one base of
///   ground its anchor base matches and it is a reference read; over `inserted_len + 1` its
///   substitutions fall inside the compared stretch and it is not.
///
/// Measured on `benchmarks/giab/per_sample` at 30×: one base of ground put 71 reads on the
/// reference at the 12 homozygous insertions ng genotyped as heterozygous, of which **one**
/// fitted the reference better than the insertion. Widening to the insertion's own length takes
/// the reads wrongly placed on the reference from 4 in 100 to 3 in 100 at a one-base insertion
/// and from 39 in 100 to 16 in 100 above thirteen bases, and ng's indel genotype agreement from
/// 276 of 297 to 283 of 295
/// (`doc/devel/reports/reviews/ng_indel_genotypes_vs_giab_2026-09-11.md`).
///
/// **This is not realignment and must not become it.** The read keeps the placement the mapper
/// gave it; the only thing that changes is how much of what it already showed gets compared.
/// Realignment stays on the repeat-tract path (owner, 2026-09-11).
///
/// # Why the width is the insertion's own length and not a constant
///
/// A read needs `inserted_len` bases past the anchor before it *could* have shown the
/// insertion, so that is exactly the ground on which "this read saw enough" becomes true. A
/// wider fixed window sets aside more reads than the evidence requires: measured at 30 bases,
/// between a quarter and a third of the reads at these sites become partial, and true
/// heterozygotes fall to between 24 and 40 reads in 100 on the reference where they should sit
/// near half — close enough to the one-in-eight point at which a genotype turns to start losing
/// real heterozygotes at low coverage.
///
/// # Why it lives here and not on `ReadEvent`
///
/// [`decompose`](super::decompose) is one of production's files, transcribed and left
/// byte-for-byte alone (a textual guard kept it so until promotion step C2). `footprint_span` there is a fact about a CIGAR
/// operation and is production's; **how wide a record has to be is ng's locus generator's
/// policy**, so it belongs in ng's own module rather than in the frozen copy.
fn record_span(event: &ReadEvent) -> u32 {
    match event {
        // `len()` is an inserted run taken from a read's CIGAR, so it is bounded by the read
        // length and cannot approach `u32::MAX`.
        ReadEvent::Insertion { seq, .. } => seq.len() as u32 + 1,
        ReadEvent::Match { .. } | ReadEvent::Deletion { .. } => event.footprint_span(),
    }
}

/// The furthest a slide is followed, in bases past the indel's left-most placement. A slide
/// this long is a repeat well past the 100-base satellite cap, which region typing never hands
/// to a generic region, so the bound only keeps one fetch small; it is not a policy.
const MAX_INDEL_SLIDE: u32 = 512;

/// **How many reference positions a record carrying this indel has to cover, once the indel's
/// equivalent placements are counted** — [`record_span`] widened to the right-most placement.
///
/// Reads reach the walk with every indel left-aligned, so the record opens at the left-most
/// placement. But inside a repeat the same indel can be written at any placement along it —
/// deleting the first `AT` of `TATATATAG` or the last gives the same haplotype — and a read
/// tells the alleles apart only once it has passed the last of them:
///
/// - **a deletion** of `L` bases slides right `s` places while the base it would uncover equals
///   the base it would remove. A read showing the reference through the right-most deleted base
///   shows more of the repeat than any carrier can, so the record needs `L + 1 + s` positions.
/// - **an insertion** slides right `s` places while its inserted sequence, read cyclically,
///   matches the reference after the anchor. A reference read is distinguishable from a carrier
///   only on the first base past the slide, so the record needs to reach `anchor + s + 1`: at
///   least `s + 2` positions, and never fewer than `record_span`'s `inserted_len + 1`.
///
/// Over the narrower record a reference read that stopped, or was soft-clipped, partway along
/// the repeat was a **complete** observation equal to the reference, though it could not have
/// shown the indel; at a homozygous indel each one costs the homozygous genotype a sequencing
/// error. Over this record it is a partial one, and the partial rule (`read_likelihoods.md`
/// §5.3) finds it compatible with every allele it could belong to.
///
/// This is the same argument [`record_span`] makes for an insertion's own length, carried to
/// the ground the evidence actually requires: no read is set aside that could have told the
/// alleles apart, and no width is added where the indel cannot slide (`s = 0` leaves
/// `record_span` unchanged). It is not realignment: every read keeps its mapper's placement.
fn indel_record_span(
    event: &ReadEvent,
    chrom_id: u32,
    reference: &dyn RefSeq,
    buf: &mut Vec<u8>,
) -> Result<u32, WalkerError> {
    let (anchor, inserted, deleted_len) = match event {
        ReadEvent::Match { .. } => return Ok(record_span(event)),
        ReadEvent::Insertion {
            anchor_ref_pos,
            seq,
            ..
        } => (*anchor_ref_pos, Some(seq.as_slice()), 0u32),
        ReadEvent::Deletion {
            anchor_ref_pos,
            deleted_len,
            ..
        } => (*anchor_ref_pos, None, *deleted_len),
    };
    let base_span = record_span(event);
    if inserted.is_some_and(<[u8]>::is_empty) || (inserted.is_none() && deleted_len == 0) {
        return Ok(base_span);
    }
    // 1-based: the first base after the anchor, through as far as the slide may be followed.
    let first = u64::from(anchor) + 1;
    let wanted = u64::from(deleted_len) + u64::from(MAX_INDEL_SLIDE) + 1;
    // `RefSeq` does not carry the contig table, so a fetch running off the contig's end is
    // retried once, stopped at the length its refusal reports.
    let fetched = match reference.fetch_into(ContigId(chrom_id), first, wanted, buf) {
        Err(RefSeqError::OutOfBounds { contig_length, .. }) if contig_length >= first => {
            let length = contig_length - first + 1;
            reference
                .fetch_into(ContigId(chrom_id), first, length, buf)
                .map(|()| length)
        }
        Err(RefSeqError::OutOfBounds { .. }) => return Ok(base_span),
        other => other.map(|()| wanted),
    };
    fetched.map_err(|source| WalkerError::Fasta {
        chrom_id,
        start: anchor.saturating_add(1),
        start_plus_len: anchor.saturating_add(1).saturating_add(wanted as u32),
        source,
    })?;
    let after_anchor = &buf[..];
    let slide = match inserted {
        Some(seq) => {
            let unit = seq.len();
            after_anchor
                .iter()
                .enumerate()
                .take_while(|&(j, &base)| base != b'N' && base == seq[j % unit])
                .count() as u32
        }
        None => {
            let len = deleted_len as usize;
            after_anchor
                .iter()
                .zip(after_anchor.iter().skip(len))
                .take_while(|&(&removed, &uncovered)| removed != b'N' && removed == uncovered)
                .count() as u32
        }
    };
    if slide == 0 {
        return Ok(base_span);
    }
    Ok(match inserted {
        Some(_) => base_span.max(slide.saturating_add(2)),
        None => base_span.saturating_add(slide),
    })
}

/// How many reads must ask for the same clamped slide end before a record keeps it as its
/// [`evidence_end_exclusive`](OpenPileupRecord::evidence_end_exclusive). Two: a lone read with an
/// odd insertion must not set reads aside for everyone, and at about three reads a position a
/// homozygous indel still brings two. Not tuned; a heterozygote at that depth often brings one,
/// and then nothing is set aside.
const MIN_READS_FOR_AN_EVIDENCE_END: u32 = 2;

/// A record's footprint end, stopped at the region's last base.
///
/// `region_end` is 1-based inclusive and the ends here are exclusive, so the bound is
/// `region_end + 1`. An event beginning past the bound is left alone: it belongs to the halo,
/// and clamping it would give it zero width instead of the width its own reads say.
fn clamped_to_region(event_start: u32, event_end: u32, region_end: Option<u32>) -> u32 {
    let Some(region_end) = region_end else {
        return event_end;
    };
    let bound = region_end.saturating_add(1);
    if event_start >= bound {
        return event_end;
    }
    event_end.min(bound)
}

#[allow(
    clippy::too_many_arguments,
    reason = "one step of the walk, and every argument is a different thing the walk holds — \
              the table, where it stands, whose chromosome, this position's contributors, what \
              the cap took, the open reads, the reference, and the region's right bound. A \
              bundle would be a second type naming the walker's own fields back to it"
)]
pub(super) fn process_position(
    open: &mut OpenPileupRecordTable,
    walker_pos: u32,
    chrom_id: u32,
    contributors: &[ReadContribution],
    truncated_by_cap: &[u32],
    // The reads dropped at this position as indel mate-overlap losers — see
    // `OpenPileupRecord::mate_overlap_losers`, which is where they are barred.
    mate_overlap_losers: &[u32],
    active_reads: &ActiveReads,
    reference: &dyn RefSeq,
    // The last reference position the walk's region owns — see `WalkerState::region_end`.
    region_end: Option<u32>,
    // The junction at the region's first base, if the region begins beside repeat ground —
    // see `WalkerState::junction`.
    junction: Option<JunctionAtRegionStart>,
) -> Result<ProcessOutcome, WalkerError> {
    let mut affected: Vec<u32> = Vec::new();
    let mut widen_count: u64 = 0;
    // Every read carrying one indel brings its own copy of the event, so the slide is worked
    // out once per distinct indel at this position, not once per read.
    let mut indel_spans: Vec<(u32, u32, Option<&[u8]>, u32)> = Vec::new();
    let mut slide_buf: Vec<u8> = Vec::new();

    // Step 3: each event either lands in an existing record (and
    // possibly widens it) or opens a fresh one.
    for contrib in contributors {
        for ev in &contrib.events_at_pos {
            // **A claimed junction insertion is re-homed onto the region's first base**
            // (`claimed_junction_insertion`): its anchor belongs to the repeat ground
            // before this region, so the record it opens or joins covers the region's
            // first base instead — one base, the insertion's own footprint — and the
            // fold spells the inserted bases before it. Every other event keeps its
            // anchor.
            let claimed = claimed_junction_insertion(ev, junction);
            // **A deletion reaching into the region from before it is the region's too**
            // (`deletion_claimed_at_region_start`): its record starts on the region's first
            // base and covers only the deleted bases inside the region.
            let claimed_deletion_start =
                deletion_claimed_at_region_start(ev, open.region_first_base);
            let event_start = if claimed {
                ev.anchor_pos().saturating_add(1)
            } else if let Some(first) = claimed_deletion_start {
                first
            } else {
                ev.anchor_pos()
            };
            if inserted_past_the_regions_last_base(ev, region_end) {
                continue;
            }
            // The width the event's own footprint gives the record from `event_start`: for a
            // claimed deletion only the part of it inside the region.
            let unslid_span = match claimed_deletion_start {
                Some(first) => ev
                    .anchor_pos()
                    .saturating_add(record_span(ev))
                    .saturating_sub(first),
                None => record_span(ev),
            };
            // **An event anchored before the region stops at the region's first base.** It is
            // in the halo, and the generator drops its record; a footprint reaching in would
            // take the region's first positions into that record and lose them with it. Only
            // an insertion the region does not claim can still reach that far here — a match
            // is one base wide, and a deletion that reaches in has been claimed above.
            let unslid_span = match open.region_first_base {
                Some(first) if event_start < first => unslid_span.min(first - event_start),
                _ => unslid_span,
            };
            // A claimed junction insertion is re-homed onto the region's first base and keeps
            // its own width there; every other indel's record reaches its right-most placement.
            let before_region = open
                .region_first_base
                .is_some_and(|first| ev.anchor_pos() < first);
            let span = match ev {
                ReadEvent::Match { .. } => unslid_span,
                // **A claimed junction insertion slides like any other** — from its anchor, one
                // base before the region, so the record that starts on the region's first base
                // needs one position fewer than the slide asks of the anchor. At GIAB HG002
                // chr22:36082092 (`T>TGAGA` after a `T10` tract, sliding through `GAGAGAG`) the
                // record kept the insertion's own five positions, and every read stopping inside
                // the `GA` run was a complete reference observation: 5 of 32 at 30× in a
                // simulated homozygote, called `0/1`.
                _ if claimed => {
                    let slid = indel_record_span(ev, chrom_id, reference, &mut slide_buf)?;
                    unslid_span.max(slid.saturating_sub(1))
                }
                _ if before_region => unslid_span,
                ReadEvent::Insertion {
                    anchor_ref_pos,
                    seq,
                    ..
                } => {
                    let key = (*anchor_ref_pos, 0, Some(seq.as_slice()));
                    match indel_spans.iter().find(|(a, d, s, _)| (*a, *d, *s) == key) {
                        Some(&(_, _, _, span)) => span,
                        None => {
                            let span = indel_record_span(ev, chrom_id, reference, &mut slide_buf)?;
                            indel_spans.push((key.0, key.1, key.2, span));
                            span
                        }
                    }
                }
                ReadEvent::Deletion {
                    anchor_ref_pos,
                    deleted_len,
                    ..
                } => {
                    let key = (*anchor_ref_pos, *deleted_len, None);
                    match indel_spans.iter().find(|(a, d, s, _)| (*a, *d, *s) == key) {
                        Some(&(_, _, _, span)) => span,
                        None => {
                            let span = indel_record_span(ev, chrom_id, reference, &mut slide_buf)?;
                            indel_spans.push((key.0, key.1, key.2, span));
                            span
                        }
                    }
                }
            };
            // `saturating_add` for `event_end` per Mi8: on
            // multi-Gbp chromosomes a raw `+` would wrap and the
            // `find_overlapping` range lookup would search the
            // wrong region.
            //
            // **Stopped at the region's last base**, so a footprint
            // never reaches into ground this walk was not given —
            // which for a generic region is always ground of another
            // *kind* (see `WalkerState::region_end`). A deletion
            // anchored on the last base is emitted as the deletion of
            // the bases inside the region, and whatever removes the
            // rest is the next region's path to explain.
            //
            // **Only where the event starts inside the region.** Past
            // it, the record belongs to the halo, is built at whatever
            // width its own reads say, and is discarded by the
            // generator's own clamp on the way out; clamping it here
            // would make it zero-width instead.
            // Where the evidence has to reach, before the region's border is applied: what the
            // record keeps as its `evidence_end_exclusive` when the clamp below cuts the slide.
            let slid_end = event_start.saturating_add(span);
            let event_end = clamped_to_region(
                event_start,
                // **`span`, not the event's own `footprint_span`.** The record's positions
                // are the ground every read here is compared over: an insertion needs its own
                // length of them ([`record_span`]), and an indel inside a repeat needs every
                // placement it could have had ([`indel_record_span`]).
                slid_end,
                region_end,
            );
            // **The slide never makes a record too wide to walk.** `RecordTooWide` is fatal,
            // and a slide is ground the evidence would like rather than ground a read
            // demands, so past the cap it stops short: the record keeps at least the width
            // `record_span` gives it, which is what the cap has always been checked against.
            // The table is keyed by anchor, so the record the event joins starts at `k`.
            let unslid_end = clamped_to_region(
                event_start,
                event_start.saturating_add(unslid_span),
                region_end,
            );
            let event_end = if event_end > unslid_end {
                let anchor = open
                    .find_overlapping(event_start, event_end)
                    .unwrap_or(event_start);
                event_end
                    .min(anchor.saturating_add(open.max_record_span))
                    .max(unslid_end)
            } else {
                event_end
            };

            let key = if let Some(k) = open.find_overlapping(event_start, event_end) {
                // PANIC-FREE: `find_overlapping` returned `Some(k)`
                // on the previous line; no mutation between then
                // and this lookup.
                let cur_end = open
                    .records
                    .get(&k)
                    .expect("just located")
                    .footprint_end_exclusive();
                if event_end > cur_end
                    && open.widen(
                        k,
                        event_end,
                        reference,
                        active_reads,
                        contributors,
                        region_end,
                        junction,
                    )?
                {
                    widen_count += 1;
                }
                k
            } else {
                // The clamped width, not the event's own: a record opened at the event's
                // footprint and never widened again would keep the reach the clamp exists to
                // remove.
                let span = event_end.saturating_sub(event_start);
                let new = open.open_new(chrom_id, event_start, span, reference)?;
                new.pos
            };
            if slid_end > event_end || claimed {
                // PANIC-FREE: `key` was just inserted or located above.
                let record = open.records.get_mut(&key).expect("just located");
                // **Only an indel whose first changed base is inside the region.** One anchored on
                // the region's last base changes nothing here: a deletion there removes the next
                // region's bases, and at the base before a `T17` tract (GIAB HG004 chr10:4848077)
                // every left-aligned stutter deletion of the tract is anchored there and slides its
                // whole length — 72 of 252 reference reads set aside at a site with no variant.
                let changes_the_region = region_end.is_none_or(|last| ev.anchor_pos() < last);
                if slid_end > event_end && changes_the_region {
                    match record
                        .slide_ends
                        .iter_mut()
                        .find(|(end, _)| *end == slid_end)
                    {
                        Some((_, reads)) => *reads += 1,
                        None => record.slide_ends.push((slid_end, 1)),
                    }
                }
                if claimed {
                    let anchor = ev.anchor_pos();
                    record.evidence_start = match record.evidence_start {
                        0 => anchor,
                        earlier => earlier.min(anchor),
                    };
                }
            }
            if !affected.contains(&key) {
                affected.push(key);
            }
        }
    }

    // Step 4-6: for each affected record (in coordinate order),
    // fold each contributor that has events overlapping the
    // record's footprint. Each (record, contributor) pair folds
    // exactly once across the record's lifetime: re-folds at
    // later walker steps subtract the prior contribution from
    // the old bucket before adding the new one.
    affected.sort_unstable();
    // Split-borrow the table fields so the inner fold can hold a
    // mutable borrow on `allele_seq_buf` simultaneously with a
    // mutable borrow on a record inside `records`. Equivalent to
    // the `OpenPileupRecord { alleles, folded_reads, .. }` split
    // below, just one level up.
    let OpenPileupRecordTable {
        records,
        allele_seq_buf,
        witnessed_runs_buf,
        closing_keys_buf: _,
        widen_bases_buf: _,
        refold_ids_buf: _,
        fold_capacity: _,
        spare: _,
        max_record_span: _,
        region_first_base: _,
        one_read_per_fragment,
    } = open;
    let one_read_per_fragment = *one_read_per_fragment;
    for key in affected {
        // PANIC-FREE: every key in `affected` was either inserted
        // by `open_new` or returned by `find_overlapping` in the
        // step-3 loop above; no path between that loop and here
        // removes records.
        let rec = records.get_mut(&key).expect("affected key must exist");
        let rec_pos = rec.pos;
        // Destructure through `&mut` so `alleles` and `folded_reads`
        // are independent mutable borrows of disjoint fields. The
        // REF sequence is read from `alleles[0].seq` — that borrow
        // ends inside each `apply_events_into` call (which writes into
        // the table's scratch buffer), leaving the rest of the inner loop
        // free to mutate `alleles[other_idx]`. This is the same
        // disjoint-borrow shape Mi6 (`pileup_2026-05-09.md`)
        // introduced, with `ref_seq` collapsed onto `alleles[0]` —
        // the bytes are no longer duplicated on the record.
        // **The bar is registered before the fold, on every record this position
        // affects.** The contest happened at this walker position, so the records it
        // reaches are the records the pair was contested inside; a loser barred here stays
        // barred for as long as the record lives, which is the whole point — the position
        // it lost at is walked past long before the record closes.
        for loser in mate_overlap_losers {
            if rec.mate_overlap_losers.contains(loser) {
                continue;
            }
            if one_read_per_fragment {
                // See `OpenPileupRecordTable::one_read_per_fragment` for both steps.
                //
                // A barred read that has since left the active set has no chain id to
                // compare, and needs none: its mate can no longer be contested against it.
                let chain_of = |read_id: u32| {
                    active_reads
                        .get_by_read_id(read_id)
                        .map(|active| active.chain_id)
                };
                let chain_id = chain_of(*loser);
                if chain_id.is_some()
                    && rec
                        .mate_overlap_losers
                        .iter()
                        .any(|&barred| chain_of(barred) == chain_id)
                {
                    continue;
                }
                if let Some(previous) = rec.folded_reads.remove(*loser) {
                    subtract_contribution(
                        &mut rec.alleles[previous.allele_index].support,
                        &previous.contribution,
                    );
                }
            }
            rec.mate_overlap_losers.push(*loser);
        }
        let OpenPileupRecord {
            alleles,
            folded_reads,
            reads_without_observation,
            reads_discarded_by_cap,
            mate_overlap_losers: barred_from_this_record,
            ..
        } = rec;
        // `saturating_add`, matching `footprint_end_exclusive()` — every other reader of
        // this quantity goes through that method, and Mi8 added the saturation there
        // because a wrapped end on a multi-Gbp chromosome yields an empty event window
        // and therefore a silently unfolded read. Open-coding a plain `+` here opted out
        // of the same defence for no reason.
        let rec_end = rec_pos.saturating_add(alleles[0].seq.len() as u32);
        let mut fold_state = RecordFoldState {
            alleles,
            folded_reads,
            reads_without_observation,
            reads_discarded_by_cap,
        };

        for contrib in contributors {
            // PANIC-FREE: every `ReadContribution` is built from
            // an entry in the active set in `walker::process_position`
            // (the same step that produces `contributors`), and
            // `process_position` runs before `expire_passed_reads`,
            // so the entry is still at the index the contributor recorded.
            // **A barred read folds nothing, and withdraws whatever it already left.**
            // It can have folded here before it lost: the record may have been opened by
            // an earlier event and this read folded into it as an ordinary match, and the
            // contribution would then sit in a bucket for a molecule its mate now stands
            // for. `fold_read_into_record`'s no-observation path does the same withdrawal
            // for the same reason.
            if barred_from_this_record.contains(&contrib.read_id) {
                if let Some(previous) = fold_state.folded_reads.remove(contrib.read_id) {
                    subtract_contribution(
                        &mut fold_state.alleles[previous.allele_index].support,
                        &previous.contribution,
                    );
                }
                continue;
            }
            let active_read = active_reads.at(contrib.active_index);
            // **The events this read shows inside this record — re-used rather than
            // re-derived when the record is one base wide and sits under the walker.**
            //
            // That is the overwhelmingly common shape: a SNP or REF record is one base,
            // opened at the position being walked, and closed one step later. For it,
            // `events_at_pos` — already computed for this read at this position, to decide
            // which records it touches — *is* the window, provided the read has no deletion
            // that could reach in from an earlier anchor. `spans_only_its_anchors` states
            // that condition and proves the equality term by term.
            //
            // The two BQ rewrites below are why this is a borrow and not a move: they
            // mutate, and `events_at_pos` belongs to the contributor. A contributor
            // carrying either one falls back to the cursor, which is the same work as
            // before — mate-overlap reconciliation is the case that pays for its own
            // window.
            // **And never for a record on a junction's first base**: its window carries a
            // claimed insertion anchored one base *before* it (`window_of_read`), which
            // `events_at_pos` at the record's own position cannot hold — reusing it here
            // would re-fold the carrying read without its insertion and quietly overwrite
            // the observation that had it.
            let reuse_events_at_pos = !contrib.bq_zero_in_window
                && contrib.bq_override_at_walker_pos.is_none()
                && rec_pos == walker_pos
                && rec_end == walker_pos.saturating_add(1)
                && junction.is_none_or(|junction| junction.first_base != rec_pos)
                && active_read.cursor.spans_only_its_anchors();
            let mut window_events = if reuse_events_at_pos {
                super::cigar_cursor::EventsOverlapping::new()
            } else {
                window_of_read(active_read, rec_pos, rec_end, junction)
            };
            if contrib.bq_zero_in_window {
                for ev in &mut window_events {
                    zero_event_bq(ev);
                }
            }
            if let Some(override_bq) = contrib.bq_override_at_walker_pos {
                // S7 mate-overlap math: the agree-case keeper's
                // walker_pos event carries the summed BQ; the
                // disagree-case winner's carries the 0.8-scaled
                // BQ. Apply only at the walker_pos anchor —
                // window events at other positions keep cursor-
                // original BQ.
                for ev in &mut window_events {
                    if ev.anchor_pos() == walker_pos
                        && let ReadEvent::Match { bq_baq, .. } = ev
                    {
                        *bq_baq = override_bq;
                    }
                }
            }

            let window_events: &[ReadEvent] = if reuse_events_at_pos {
                &contrib.events_at_pos
            } else {
                &window_events
            };

            // A contributor only folds into a record if it has
            // events overlapping the record's footprint. (No
            // events overlapping = the read doesn't observe this
            // record's REF stretch at all — it shouldn't fold.)
            if window_events.is_empty() {
                continue;
            }

            fold_read_into_record(
                &mut fold_state,
                allele_seq_buf,
                witnessed_runs_buf,
                rec_pos,
                active_read,
                window_events,
                contrib.bq_baq_at_walker_pos,
                region_end,
            );
        }

        // **The reads the cap removed at this position, registered against every record
        // affected here** (B3). Candidates, not the count: `finalise` keeps only those
        // still absent from `folded_reads`, because a read truncated at one position of a
        // footprint may fold at another — and if it folds at all, it folds with its whole
        // window. Registered *after* the fold loop, so a read that both contributed and was
        // truncated at this position could not be listed against a record it just folded
        // into. That cannot happen today (truncation removes it from `contributors` before
        // the fold ever sees it), and the ordering keeps it true if the cap ever moves.
        for &read_id in truncated_by_cap {
            note_no_observation(fold_state.reads_discarded_by_cap, read_id);
        }

        // After every contributor has folded, not before: the empty buckets are created
        // *by* the re-folds a widen triggers, and by the no-observation path above.
        // Moving this above the loop strands every bucket the fold loop empties, and no
        // fixture in this module catches that — the `debug_assert!` at the top of
        // `finalise` is what does, every walk in the suite. (It used to say a parity test
        // on the emitted records caught it; D1 mutated the code and found that it did not.)
        evict_unsupported_alleles(fold_state.alleles, fold_state.folded_reads);
    }

    Ok(ProcessOutcome { widen_count })
}

/// Side-effect counters returned by `process_position` so the
/// walker can update its run-summary fields without having to
/// inspect open-record-table state externally.
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct ProcessOutcome {
    /// Number of records that actually widened during this call.
    /// Excludes fresh `open_new` calls and re-finds where the
    /// event already fits inside the record's footprint.
    pub widen_count: u64,
}

/// Zero a `Match` event's `bq_baq` in place; leave indel
/// `bq_proxy` untouched. Used by the open-record fold when a
/// contributor is flagged as the match-only mate-overlap loser:
/// the rule (`pileup_walker.md` §"Mate overlap") zeros the
/// Match at the overlap *position*, not all events in the
/// loser's haplotype window. Indels in the same window sit at
/// different anchors and carry independent evidence.
///
/// In today's pipeline the narrowing is invisible — the
/// haplotype-level `min` in `min_bq_for_read` collapses to 0 via
/// the zeroed Match regardless. The narrow version is correct
/// against a wider class of future reductions (median, weighted)
/// and matches the spec wording. Mi3 in
/// `ia/reviews/pileup_2026-05-09.md`.
fn zero_event_bq(ev: &mut ReadEvent) {
    if let ReadEvent::Match { bq_baq, .. } = ev {
        *bq_baq = 0;
    }
}

fn add_contribution(support: &mut AlleleSupportStats, c: &AlleleSupportStats) {
    support.num_obs += c.num_obs;
    support.q_sum += c.q_sum;
    support.fwd += c.fwd;
    support.placed_left += c.placed_left;
    support.low_quality += c.low_quality;
    support.mapq_sum += c.mapq_sum;
    support.mapq_sum_sq += c.mapq_sum_sq;
    support.misplacement.add(&c.misplacement);
}

fn subtract_contribution(support: &mut AlleleSupportStats, c: &AlleleSupportStats) {
    // Saturating-style: an internal-bookkeeping bug that produced
    // a negative would otherwise wrap silently. Saturate to zero
    // in release builds and rely on the upper invariant (num_obs
    // over the record total still adds up) to surface mistakes
    // through tests.
    //
    // `debug_assert!` peer per Mi7 in
    // `ia/reviews/pileup_2026-05-11.md`: in debug builds (and
    // tests) we trip loudly on an underflow rather than letting
    // it saturate silently. `q_sum` is signed `f64` and is left
    // as a raw subtract — negatives are legal there by design.
    debug_assert!(
        support.num_obs >= c.num_obs,
        "subtract_contribution underflow on num_obs: {} -= {}",
        support.num_obs,
        c.num_obs,
    );
    debug_assert!(
        support.fwd >= c.fwd,
        "subtract_contribution underflow on fwd: {} -= {}",
        support.fwd,
        c.fwd,
    );
    debug_assert!(
        support.placed_left >= c.placed_left,
        "subtract_contribution underflow on placed_left: {} -= {}",
        support.placed_left,
        c.placed_left,
    );
    debug_assert!(
        support.low_quality >= c.low_quality,
        "subtract_contribution underflow on low_quality: {} -= {}",
        support.low_quality,
        c.low_quality,
    );
    debug_assert!(
        support.mapq_sum >= c.mapq_sum,
        "subtract_contribution underflow on mapq_sum: {} -= {}",
        support.mapq_sum,
        c.mapq_sum,
    );
    debug_assert!(
        support.mapq_sum_sq >= c.mapq_sum_sq,
        "subtract_contribution underflow on mapq_sum_sq: {} -= {}",
        support.mapq_sum_sq,
        c.mapq_sum_sq,
    );
    support.num_obs = support.num_obs.saturating_sub(c.num_obs);
    support.q_sum -= c.q_sum;
    support.fwd = support.fwd.saturating_sub(c.fwd);
    support.placed_left = support.placed_left.saturating_sub(c.placed_left);
    support.low_quality = support.low_quality.saturating_sub(c.low_quality);
    support.mapq_sum = support.mapq_sum.saturating_sub(c.mapq_sum);
    support.mapq_sum_sq = support.mapq_sum_sq.saturating_sub(c.mapq_sum_sq);
    support.misplacement.subtract(&c.misplacement);
}

/// Per-read BQ for an allele's quality contribution: min over
/// the read's events in the record's footprint. Confirmed
/// against freebayes `AlleleParser.cpp:3151-3155` (haplotype-allele
/// construction uses `min(quality)`). For a contributor with no
/// events in the window (a clean REF read), we fall back to the
/// read's BQ at the walker_pos, which is a `Match` event's
/// `bq_baq` already stamped on the contribution.
///
/// **A Phred score, not a log probability**, so that the
/// conversion and the mapping-quality floor happen in exactly one
/// place ([`minted_ln_read_error`]) whichever column path is
/// walking.
fn min_bq_for_read(window_events: &[ReadEvent], fallback_bq: u8) -> u8 {
    window_events
        .iter()
        .map(|e| match e {
            ReadEvent::Match { bq_baq, .. } => *bq_baq,
            ReadEvent::Insertion { bq_proxy, .. } => *bq_proxy,
            ReadEvent::Deletion { bq_proxy, .. } => *bq_proxy,
        })
        .min()
        .unwrap_or(fallback_bq)
}

/// **How wrong one read is at one place, as the locus generator mints it** — the worse of what
/// the instrument said about the bases and what the aligner said about the placement, in log
/// space.
///
/// `base_quality` is a Phred score, `mq_log_err` is the read's mapping quality already as
/// `ln(P_err)`, and the answer is the larger of the two log-error probabilities: a read placed
/// with one chance in a hundred of being in the wrong place cannot be trusted to one chance in
/// ten thousand however clean its bases are. **Production mints the same number by the same
/// route** — `pileup/walker/open_record.rs:792`, over a byte-identical copy of the table below
/// — and that is why §3.2 can say the per-read number "already contains mapping error".
///
/// **This exists as a named function because the generator's two column paths would otherwise
/// each have their own copy of the rule**, and the scale the pre-pass builds
/// (`fitted error rate ÷ mean minted error`,
/// `doc/devel/ng/spec/read_likelihoods.md` §3.2) is meaningless if its two halves come from two
/// definitions of "how wrong is this read". The general fold mints here; so does the
/// ordinary-column lane in `fast_column.rs`.
///
/// **The pre-pass's calibration accumulator does not call this, and does not need to**
/// ([`calibration`](crate::parameter_estimation::calibration), built 2026-08-24).
/// It sums what the fold already wrote down: an observation's `q_sum` is this answer summed over
/// that observation's own reads, so the accumulator adds up numbers that exist rather than
/// minting a second time. **That is why this stayed `pub(crate)`** — there is no consumer
/// outside `pileup` to open the path for.
///
/// **Note the units: this returns a logarithm, and the average built from it is the geometric
/// mean.** `exp(Σ q_sum / Σ num_obs)` is the mean of the per-read error *probabilities* in the
/// geometric sense, and that is what §3.2 asks for — corrected on 2026-08-24 by the owner, after
/// an earlier version of that section asked for the arithmetic mean, `Σ ε / n`. Nothing carries
/// `Σ ε`: this function's answer is summed as a logarithm and the individual reads are discarded
/// at the fold, so `Σ ε` is not recoverable. The geometric mean is also the quantity the model
/// charges an observation, so building the scale from it is what makes the calibrated property
/// hold in the model's own terms.
///
/// **The two means are not close, and the size is measured.** Over 172,616,054 read-positions on
/// HG002's 100 benchmark regions at 300×, the arithmetic mean of `ε` is **44.1 times** the
/// geometric one — Phred 18.9 against Phred 35.4. Over 5,485,730,235 on the 63-accession tomato
/// cohort at 2.5× to 28.6× it is **25.2 times**, and per read group the ratio runs 22.7 to 37.0.
///
/// **Most of that gap is this function's `max`, applied to a read the walk silenced.** The
/// mate-overlap rule gives the losing mate of an overlapping pair base quality Phred 0, so
/// `phred_to_ln_perr(0)` is `+0.0` and this returns `+0.0` — an error probability of exactly one,
/// on a read that still counts. Such a read adds nothing to a sum of logarithms and a whole unit
/// to a sum of probabilities: **9 read-positions in 1,000 on HG002 carry `ε = 1` and they are 73%
/// of Σ ε**. So an arithmetic mean of what this returns is largely a count of overlapping mates.
/// Measured by `examples/ng_minted_error_means.rs`, which summed both shapes where a read still
/// existed; that example and the census it read are deleted, and git history keeps both.
///
/// **What pins this function today** is
/// `the_two_column_paths_mint_one_reads_error_the_same_way` — that the generator's own two
/// column paths agree on one read. §12's test asking for the *scaled* probabilities' mean to come
/// back as the fitted rate belongs to the read likelihood, which is what applies the scale;
/// nothing here does.
pub(crate) fn minted_ln_read_error(
    quality_errors: &RecalibrationTable,
    base_quality: u8,
    mq_log_err: f64,
) -> f64 {
    quality_errors.ln_error(base_quality).max(mq_log_err)
}

/// One read's contribution to the current walker position. The
/// walker assembles these from its active set before calling
/// `process_position`. The contribution carries no event window —
/// the fold pulls window events lazily from the read's
/// `CigarCursor` via `read_id` lookup against the `ActiveReads`.
#[derive(Debug, Clone)]
pub(super) struct ReadContribution {
    // **No copies of the read's own scalars.** Production carried `mq_log_err`, `mapq`,
    // `is_reverse_strand` and the read group here, duplicating fields the fold could read
    // off the active read it already looks up. A3's `widen` re-fold has no contributor to
    // read them from, so the fold takes them from the read directly — which removes the
    // duplicate rather than adding a second way to reach it.
    /// Active-set local id of the contributing read. Keys the
    /// per-record `folded_reads` map (so re-folds subtract the
    /// prior contribution).
    pub read_id: u32,
    /// **Where that read sits in the active set right now** — the position
    /// [`ActiveReads::at`](super::active_read_set::ActiveReads::at) resolves with a
    /// subscript instead of a hash.
    ///
    /// The fold used to re-find the read by `read_id` through the secondary
    /// `read_id → index` map, once per (contributor × affected record). The contributor
    /// is built from that very entry a few steps earlier in the same walker step, and
    /// nothing between the two touches the active set — reads expire *after*
    /// `process_position` returns — so the index it was found at is still the index it is
    /// at.
    ///
    /// **This is the invariant the field promotes from benign to load-bearing:** no
    /// admission and no expiry may run between building a contributor list and folding
    /// it. Both happen inside `WalkerState::process_position`, and the walk's admit and
    /// expire calls sit outside it.
    pub active_index: u32,
    pub chain_id: ChainId,
    /// Events whose anchor *is* this walker_pos (used by step 3
    /// to identify candidate records). At most 2 events anchor at
    /// any walker_pos (one Match plus at most one indel), so the
    /// SmallVec keeps this list off the heap on every step.
    pub events_at_pos: super::cigar_cursor::EventsAt,
    /// BAQ-capped BQ at this walker position (the Match-event's
    /// quality, used as the fallback when the cursor's window
    /// returns no events — a clean REF read).
    pub bq_baq_at_walker_pos: u8,
    pub alignment_start: u32,
    /// SAM-flag-derived mate role. Carries through from
    /// [`PreparedRead::mate_role`](super::PreparedRead::mate_role); only
    /// [`MateRole::is_first_of_pair`](super::MateRole::is_first_of_pair) is read by the tie-break
    /// helpers (a deterministic tertiary key on equal-BQ
    /// mate-overlap positions per the spec — not a faithful proxy
    /// for "earlier alignment_start").
    pub mate_role: super::MateRole,
    /// Set by `resolve_mate_overlap_at_pos` when this contributor
    /// is the loser of a Match-only mate-overlap. The fold zeroes
    /// the BQ on every event it pulls from this contributor's
    /// cursor — equivalent to the eager design's in-place mutation
    /// of the cloned full-window event list.
    pub bq_zero_in_window: bool,
    /// Set by `resolve_mate_overlap_at_pos` (S7) on the surviving
    /// side of a Match-only mate-overlap pair: the agree-case
    /// keeper carries the *summed* BQ (capped at 200), and the
    /// disagree-case winner carries its BQ scaled by 0.8. The fold
    /// rewrites the BQ on any window event whose anchor is
    /// walker_pos to this value. Other window-event positions
    /// keep their cursor-original BQ — the override is per-position,
    /// matching our per-walker_pos resolution model rather than
    /// samtools' admission-time mutation of the entire overlap
    /// region.
    pub bq_override_at_walker_pos: Option<u8>,
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::locus_generation::WitnessedLocusPositions;
    use crate::locus_generation::pileup::tests::MockFasta;

    fn fa(s: &str) -> MockFasta {
        MockFasta::new(s)
    }

    /// The one-run witness the fold mints, spelled the way the set holds it: **half-open**,
    /// `[start, past_end)`.
    ///
    /// `RefSpan` spelled the same run with an *inclusive* end, so every expectation below
    /// gained a `+ 1` at C1 and the two conventions no longer meet anywhere in the walk.
    /// A run is passed as one pair rather than as an offset and a length for the reason
    /// `LocusLen` exists: the two are the same shape and would transpose silently.
    fn ref_run(start: u32, past_end: u32) -> WitnessedRefPositions {
        WitnessedRefPositions::from_half_open_runs([(start, past_end)])
            .expect("a non-empty half-open run")
    }

    /// A one-run partial witness on the **locus** axis, in the offset-and-length spelling
    /// these expectations were written in. C2 made `Partial`'s payload a set; the runs are
    /// still one, so the expectations say the same thing they always did.
    fn partial_run(offset_in_locus: u16, positions_covered: u16) -> ReadWitness {
        ReadWitness::Partial {
            positions: WitnessedLocusPositions::one_run_from_offset_and_length(
                offset_in_locus,
                positions_covered,
            )
            .expect("a run covering at least one position"),
        }
    }

    /// **What the mint charges a read, in numbers rather than in the expression that produced
    /// them.**
    ///
    /// The expectations are literals on purpose. Written as
    /// `phred_to_ln_perr(bq).max(mq_log_err)` they would be a character copy of the function's
    /// body, which fails only when the code changes and not when the code is wrong: had the
    /// intended rule been the *better* of the two rather than the worse, that spelling would
    /// have been written with `min` and passed.
    ///
    /// Phred 20 is one error in a hundred and Phred 40 one in ten thousand. A mapping-quality
    /// log-error of −3.0 is about one in twenty, worse than either, so it decides both of the
    /// first two rows; −12.0 is about one in 163,000 and the bases decide the next two.
    ///
    /// **Phred 0 is the last row because it is the input that is not a log probability of a
    /// small number.** It means error probability 1 — a base the instrument disclaims — and
    /// `ln 1 = 0` is the largest value the table holds, so no mapping quality can lift it. The
    /// corner is live rather than decorative: the mate-overlap rule silences the losing mate by
    /// setting exactly this quality, so a wrong answer here would move every overlapped
    /// contribution from zero to the read's mapping term.
    #[test]
    fn the_mint_charges_a_read_the_worse_of_its_two_qualities() {
        for (base_quality, mq_log_err, expected) in [
            (20u8, -3.0f64, -3.0f64),
            (40, -3.0, -3.0),
            (20, -12.0, -4.605_170_185_988_092),
            (40, -12.0, -9.210_340_371_976_184),
            (0, -3.0, 0.0),
        ] {
            assert_eq!(
                minted_ln_read_error(&RecalibrationTable::identity(), base_quality, mq_log_err),
                expected,
                "Phred {base_quality} with mapping-quality log-error {mq_log_err}",
            );
        }
    }

    /// **The two column paths charge one read the same number, run through both paths.**
    ///
    /// **This is not §12's tenth test, and the two should not be confused.** That test's two
    /// sides are the pre-pass and the locus generator, and its headline assertion is that the
    /// scaled probabilities' mean comes back as the fitted rate — neither is available until
    /// the pre-pass has an accumulator (D2). Both sides here are the generator's, so what this
    /// pins is the weaker property that can be pinned today.
    ///
    /// **It drives walks rather than calling the mint twice**, which is the whole point: the
    /// two call sites are what could drift apart, and a test that calls the shared function on
    /// both sides of its own equality would pass however either site was wired. A clean read
    /// over plain reference takes the ordinary-column path; a read carrying a deletion opens a
    /// record and takes the general fold. Both are given the same base quality and the same
    /// mapping quality, and both must come back charged the same.
    ///
    /// The two paths differ in what they hand the mint and in nothing else: the general fold
    /// takes the smallest base quality over the read's events inside the record's footprint,
    /// and the ordinary-column path takes the one base it is standing on, because the columns
    /// it accepts hold one event.
    ///
    /// **What no test can catch here, and what does catch it.** Putting the arithmetic back
    /// inline at both call sites changes no number, so nothing fails — a refactor is
    /// behaviour-preserving by construction and its reversion cannot be tested for. What is
    /// worth defending is the two spellings *drifting apart*, and this test plus the
    /// production-parity fixtures do that.
    #[test]
    fn the_two_column_paths_mint_one_reads_error_the_same_way() {
        use crate::locus_generation::pileup::tests::{MockFasta, drive_walker, snp_read};

        const BQ: u8 = 33;
        // `snp_read`'s mapping-quality log-error, which is worse than Phred 33's
        // −7.598 — so a path that dropped the floor would come back with the base term.
        const MQ_LOG_ERR: f64 = -3.0;
        // Both paths now round to the type's step, so the comparison is between the two
        // rounded values — which is the whole point: it is exact, where comparing two `f64`
        // sums needed a tolerance.
        let expected = crate::types::SummedLogError::from_nats(minted_ln_read_error(
            &RecalibrationTable::identity(),
            BQ,
            MQ_LOG_ERR,
        ));

        // An ordinary column: one read, matching the reference, nothing to reconcile.
        let clean = drive_walker(
            vec![snp_read("clean", 1, b"ACGT", &[BQ; 4])],
            MockFasta::new("ACGT"),
        );
        let ordinary = clean[1].reference_observation().q_sum;

        // A read carrying a deletion opens a record, so its contribution is folded by the
        // general path over a window rather than minted at a column.
        let mut deleting = snp_read("deleting", 1, b"AT", &[BQ; 2]);
        deleting.alignment_end = 4;
        deleting.cigar = vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(1)];
        let with_a_record = drive_walker(vec![deleting], MockFasta::new("ACGT"));
        let record = with_a_record
            .iter()
            .find(|locus| locus.reference_bases.len() > 1)
            .expect("the deletion opens a record wider than one base");
        let general = record
            .observations
            .iter()
            .find(|observed| observed.bases.len() < record.reference_bases.len())
            .map(|observed| observed.q_sum)
            .expect("the deleting read shows fewer bases than the record spans");

        assert_eq!(
            ordinary, expected,
            "the ordinary-column path charged a read at Phred {BQ} something other than the \
             worse of its two qualities",
        );
        assert_eq!(
            general, expected,
            "the general fold charged the same read differently from the ordinary column",
        );
    }

    /// **A read's recalibration table decides its charge on both column paths.** The same two
    /// walks as above, with the read's mapping term made negligible so its base term decides, run
    /// once with the identity table and once with a table that doubles every error: on the
    /// ordinary-column path and on the general fold, the doubled read is charged ln 2 more.
    #[test]
    fn a_doubled_table_doubles_the_charge_on_both_column_paths() {
        use crate::locus_generation::pileup::tests::{MockFasta, drive_walker, snp_read};
        const BQ: u8 = 33;
        let doubled = std::sync::Arc::new(RecalibrationTable::scaled_identity(2.0));
        let with_table = |mut read: PreparedRead, table: &std::sync::Arc<RecalibrationTable>| {
            read.mq_log_err = -20.0;
            read.quality_errors = std::sync::Arc::clone(table);
            read
        };
        let identity = RecalibrationTable::shared_identity();

        let ordinary = |table| {
            let read = with_table(snp_read("clean", 1, b"ACGT", &[BQ; 4]), table);
            drive_walker(vec![read], MockFasta::new("ACGT"))[1]
                .reference_observation()
                .q_sum
                .nats()
        };
        let general = |table| {
            let mut read = with_table(snp_read("deleting", 1, b"AT", &[BQ; 2]), table);
            read.alignment_end = 4;
            read.cigar = vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(1)];
            let loci = drive_walker(vec![read], MockFasta::new("ACGT"));
            let record = loci
                .iter()
                .find(|locus| locus.reference_bases.len() > 1)
                .expect("the deletion opens a record wider than one base");
            record
                .observations
                .iter()
                .find(|observed| observed.bases.len() < record.reference_bases.len())
                .map(|observed| observed.q_sum.nats())
                .expect("the deleting read shows fewer bases than the record spans")
        };
        let step = 1.0 / crate::types::SummedLogError::STEPS_PER_NAT as f64;
        for (path, identity_charge, doubled_charge) in [
            ("ordinary column", ordinary(&identity), ordinary(&doubled)),
            ("general fold", general(&identity), general(&doubled)),
        ] {
            assert!(
                (doubled_charge - identity_charge - std::f64::consts::LN_2).abs() <= step,
                "{path}: {identity_charge} with the identity, {doubled_charge} doubled",
            );
        }
    }

    /// **How the general fold picks the quality it hands the mint: the smallest in the
    /// record's window, whatever kind of event carries it.**
    ///
    /// Separate from the two tests above because it is about `min_bq_for_read` alone — a break
    /// here is a wrong reduction, not a wrong charge, and reporting it under the other names
    /// would say the wrong thing broke.
    #[test]
    fn the_general_folds_window_is_reduced_by_its_smallest_quality() {
        let match_at = |bq_baq: u8| ReadEvent::Match {
            ref_pos: 100,
            base: b'A',
            bq_baq,
        };

        // **The window's minimum is the general path's whole contribution**, so it is asserted
        // rather than left to the equality above: a record whose footprint holds a clean match
        // and a poor indel charges the read for the indel.
        //
        // **The poor event sits in the middle**, and that is the point of the third event: with
        // the indel last, a build that took the window's *last* quality rather than its
        // smallest passed this test — measured, by making that change and watching the whole
        // test stay green. Only the parity fixtures caught it. Three events pin the reduction
        // against both ends at once.
        //
        // **Each of the three event shapes is the answer once**, because the reduction reads a
        // different field out of each — `bq_baq` from a match, `bq_proxy` from either indel —
        // and a shape left out of the minimum is a read charged too little for the event that
        // should have condemned it.
        let three_shapes = |match_bq, insertion_bq, deletion_bq| {
            min_bq_for_read(
                &[
                    match_at(match_bq),
                    ReadEvent::Insertion {
                        anchor_ref_pos: 100,
                        seq: b"AC".to_vec(),
                        bq_proxy: insertion_bq,
                    },
                    ReadEvent::Deletion {
                        anchor_ref_pos: 100,
                        deleted_len: 2,
                        bq_proxy: deletion_bq,
                    },
                    match_at(30),
                ],
                0,
            )
        };
        assert_eq!(
            three_shapes(40, 25, 11),
            11,
            "the smallest quality in the window, neither the first nor the last",
        );
        assert_eq!(
            three_shapes(40, 9, 25),
            9,
            "an insertion's proxy quality counts, and is read from `bq_proxy`",
        );
        assert_eq!(three_shapes(7, 25, 11), 7, "so does a match's own quality");
        assert_eq!(
            min_bq_for_read(&[], 27),
            27,
            "a read with no event in the window is charged the quality it showed at the \
             position the walker is on",
        );
    }

    /// **A record opens with room for as many reads as the last one to close held.**
    ///
    /// This is the only check on that sizing, and it exists because the sizing's failure
    /// mode is invisible: it changes no emitted byte — that is what let it be adopted at
    /// all — so deleting the call in `drain_aged_into` would leave every dump identical
    /// and every other test green, and only show up as a slower walk on a deep sample.
    ///
    /// It asserts a **lower bound on capacity**, not a capacity: hashbrown rounds a
    /// request up to a power-of-two bucket count with load-factor headroom, and pinning
    /// the number it lands on would pin hashbrown's internals rather than this file's
    /// intent.
    #[test]
    fn a_record_opens_sized_for_what_the_last_one_to_close_held() {
        let reference = fa(&"ACGT".repeat(40));
        let mut table = OpenPileupRecordTable::new();

        let held = RECORD_FOLDED_READS_INITIAL_CAPACITY + 40;
        let first = table.open_new(0, 1, 1, &reference).expect("record at 1");
        for read_id in 0..held as u32 {
            first.folded_reads.insert(
                read_id,
                FoldedReadState {
                    allele_index: 0,
                    contribution: AlleleSupportStats::default(),
                    chain_id: 1,
                    read_group: ReadGroupId(0),
                    witnessed: WitnessedRefPositions::from_half_open_runs([(1, 2)])
                        .expect("one run of one position"),
                    aligned_end_exclusive: 2,
                    aligned_start: 1,
                    class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
                },
            );
        }

        // The record at 1 spans one base, so it has aged out by position 2.
        let mut closed = Vec::new();
        table.drain_aged_into(2, &mut closed);
        assert_eq!(closed.len(), 1, "the record at 1 should have closed");

        let next = table.open_new(0, 10, 1, &reference).expect("record at 10");
        assert!(
            next.folded_reads.capacity() >= held,
            "a record opened after one holding {held} reads has room for only {}",
            next.folded_reads.capacity(),
        );
    }

    /// **The fingerprint prototype moves the reads of fingerprinted pairs to their fingerprinted
    /// classes and changes nothing else** (`read_stray.md` §3.5): three reference pairs, two of
    /// them sharing a difference 50 bases on. Without the fingerprint, or with the difference
    /// among the sample's own variants, the split is the plain one.
    #[test]
    fn fingerprinted_pairs_move_to_their_fingerprinted_classes_at_close() {
        use super::super::shared_differences::SharedDifferenceStore;
        use crate::read::read_class::{ReadClassCode, ReadClassSplit};
        let reference = fa(&"ACGT".repeat(40));
        let close = |own: Option<&[(u32, u32)]>| -> ReadClassSplit {
            let mut table = OpenPileupRecordTable::new();
            let record = table.open_new(0, 1, 1, &reference).expect("record at 1");
            for chain_id in 1..=3u64 {
                record.folded_reads.insert(
                    chain_id as u32,
                    FoldedReadState {
                        allele_index: 0,
                        contribution: AlleleSupportStats {
                            num_obs: 1,
                            mapq_sum: 60,
                            mapq_sum_sq: 3_600,
                            ..AlleleSupportStats::default()
                        },
                        chain_id,
                        read_group: ReadGroupId(0),
                        witnessed: WitnessedRefPositions::from_half_open_runs([(1, 2)])
                            .expect("one run of one position"),
                        aligned_end_exclusive: 2,
                        aligned_start: 1,
                        class: ReadClassCode::TOP_IN_PLACE,
                    },
                );
            }
            let mut closed = Vec::new();
            table.drain_aged_into(2, &mut closed);
            let record = closed.pop().expect("the record at 1 closed");
            let mut store = SharedDifferenceStore::default();
            store.admit(0, 1, 1, vec![(51, 2)]);
            store.admit(0, 1, 2, vec![(51, 2)]);
            store.admit(0, 1, 3, vec![(60, 1)]);
            let (locus, _, _) =
                record.finalise_recycling_fingerprinted(own.map(|own| (&mut store, own)));
            assert_eq!(locus.observations.len(), 1);
            assert_eq!(locus.observations[0].num_obs, 3);
            locus.observations[0].classes.clone()
        };
        let plain = close(None);
        assert_eq!(
            plain
                .iter()
                .map(|c| (c.class, c.reads, c.mapq_sum))
                .collect::<Vec<_>>(),
            vec![(ReadClassCode::TOP_IN_PLACE, 3, 180)]
        );
        assert_eq!(close(Some(&[(0, 51)])), plain);
        let moved = close(Some(&[]));
        assert_eq!(
            moved
                .iter()
                .map(|c| (c.class, c.reads, c.mapq_sum))
                .collect::<Vec<_>>(),
            vec![
                (ReadClassCode::TOP_IN_PLACE, 1, 60),
                (ReadClassCode::TOP_IN_PLACE.with_fingerprint(), 2, 120),
            ]
        );
    }

    /// **A closed record's containers are handed to the next one, not thrown away.**
    ///
    /// Like the sizing test above, this guards something that changes no emitted byte, so
    /// nothing else would notice it break. The bucket list is the observable part — a
    /// record that grew three buckets hands back a `Vec` with room for three, and a
    /// freshly-allocated one has room only for the one bucket it was given.
    ///
    /// **What it does not cover, stated rather than implied:** it drives `recycle`
    /// directly, so it pins the mechanism and not the wiring. Deleting the single
    /// `recycle` call in `genome_walk::close_aged_records_into` leaves this green —
    /// checked, not assumed. Covering that needs a walk-level test with a way to see the
    /// table afterwards, and the failure it would catch is 86 million allocation/free
    /// pairs per chromosome rather than a wrong byte.
    #[test]
    fn a_closed_records_containers_are_reused_by_the_next_record() {
        let reference = fa(&"ACGT".repeat(40));
        let mut table = OpenPileupRecordTable::new();

        let first = table.open_new(0, 1, 1, &reference).expect("record at 1");
        for bases in [b"C".to_vec(), b"G".to_vec()] {
            let mut bucket = OpenAllele::new(bases);
            // Supported, or `finalise`'s "no bucket survives that no read is folded into"
            // assertion fires before this test can ask its own question.
            bucket.support.num_obs = 1;
            first.alleles.push(bucket);
        }
        let grown_to = first.alleles.capacity();
        assert!(grown_to >= 3, "the fixture must grow the bucket list");

        let mut closed = Vec::new();
        table.drain_aged_into(2, &mut closed);
        let (_locus, _witness, storage) = closed
            .pop()
            .expect("the record at 1 should have closed")
            .finalise_recycling();
        table.recycle(storage);

        let next = table.open_new(0, 10, 1, &reference).expect("record at 10");
        assert_eq!(
            next.alleles.capacity(),
            grown_to,
            "a record opened after a three-bucket one allocated its own bucket list",
        );
    }

    /// The floor still applies when the neighbour held almost nothing — a run of shallow
    /// records must not shrink the next one below the fixed starting size, or a return to
    /// depth pays a grow per record.
    #[test]
    fn a_shallow_neighbour_does_not_shrink_the_next_record_below_the_floor() {
        let reference = fa(&"ACGT".repeat(40));
        let mut table = OpenPileupRecordTable::new();

        table.open_new(0, 1, 1, &reference).expect("record at 1");
        let mut closed = Vec::new();
        table.drain_aged_into(2, &mut closed);
        assert_eq!(closed.len(), 1, "the record at 1 should have closed");

        let next = table.open_new(0, 10, 1, &reference).expect("record at 10");
        assert!(
            next.folded_reads.capacity() >= RECORD_FOLDED_READS_INITIAL_CAPACITY,
            "an empty neighbour dropped the next record to {}",
            next.folded_reads.capacity(),
        );
    }

    #[test]
    fn open_new_creates_record_with_ref_allele_zero_obs() {
        let mut t = OpenPileupRecordTable::new();
        let f = fa("ACGTAC");
        let rec = t.open_new(0, 1, 1, &f).unwrap();
        assert_eq!(rec.pos, 1);
        assert_eq!(rec.alleles.len(), 1);
        assert_eq!(rec.alleles[0].seq, b"A");
        assert_eq!(rec.alleles[0].support.num_obs, 0);
    }

    /// **`widen` grows the REF bucket and nothing else** (A3). Production appends the
    /// new reference bases to *every* bucket; ng appends them to `alleles[0]` alone,
    /// because that is the record's own reference sequence and the others hold what some
    /// read witnessed. The empty active set is honest here: no read has folded into this
    /// record, so there is nothing to re-fold.
    #[test]
    fn widen_extends_the_ref_bucket_and_leaves_the_others_alone() {
        let mut t = OpenPileupRecordTable::new();
        let f = fa("ACGTAC");
        let active = ActiveReads::new();
        // Open at pos 1 with span 1 ("A"), and give it a second bucket by hand.
        t.open_new(0, 1, 1, &f).unwrap();
        let rec = t.records.get_mut(&1).unwrap();
        rec.alleles.push(OpenAllele::new(b"T".to_vec()));
        rec.alleles[1].support.num_obs = 1;
        // Now widen to span 3 ("ACG").
        t.widen(1, 4, &f, &active, &[], None, None).unwrap();
        let rec = t.records.get(&1).unwrap();
        assert_eq!(rec.alleles[0].seq, b"ACG", "the REF bucket grows");
        assert_eq!(
            rec.alleles[1].seq, b"T",
            "an allele bucket holds what a read witnessed, and the window growing around \
             it does not change that — production appends `CG` here"
        );
    }

    #[test]
    fn drain_aged_emits_in_coordinate_order() {
        let mut t = OpenPileupRecordTable::new();
        let f = fa("ACGTACGTAC");
        t.open_new(0, 1, 1, &f).unwrap();
        t.open_new(0, 5, 1, &f).unwrap();
        t.open_new(0, 8, 1, &f).unwrap();
        // Walker at pos 6 — record at 1 (ends 2) and at 5 (ends 6) are aged out.
        let mut drained = Vec::new();
        t.drain_aged_into(6, &mut drained);
        assert_eq!(drained.len(), 2);
        assert_eq!(drained[0].pos, 1);
        assert_eq!(drained[1].pos, 5);
        assert_eq!(t.records.len(), 1);
    }

    #[test]
    fn drain_aged_does_not_break_early_when_a_wide_record_blocks_a_narrow_one() {
        // Heterogeneous spans: a wide deletion record sits at an
        // earlier key than a narrow record. At a walker position
        // where the narrow record is past closure but the wide one
        // is not, `drain_aged` must still return the narrow record.
        // An early break at the first "not yet aged" key would
        // miss it.
        let mut t = OpenPileupRecordTable::new();
        let f = fa(&"A".repeat(60));
        // Wide record at pos 5, span 50 → footprint [5, 55).
        t.open_new(0, 5, 50, &f).unwrap();
        // Narrow record at pos 10, span 1 → footprint [10, 11).
        t.open_new(0, 10, 1, &f).unwrap();
        // Walker at 11: narrow record should be aged out (11 >= 11);
        // wide record is still open (55 > 11).
        let mut drained = Vec::new();
        t.drain_aged_into(11, &mut drained);
        assert_eq!(
            drained.len(),
            1,
            "narrow record must drain even though the earlier wide one is still open",
        );
        assert_eq!(drained[0].pos, 10);
        assert_eq!(t.records.len(), 1, "wide record stays open");
    }

    #[test]
    fn find_overlapping_returns_record_when_event_falls_inside_footprint() {
        let mut t = OpenPileupRecordTable::new();
        let f = fa("AAAACCCCGGGG");
        // Open a deletion-shaped record at pos 1 with span 5
        // (footprint [1, 6)).
        t.open_new(0, 1, 5, &f).unwrap();
        // Event at pos 3 with span 1 (a SNP) — overlaps [1, 6).
        let key = t.find_overlapping(3, 4);
        assert_eq!(key, Some(1));
        // Event at pos 6 with span 1 — does NOT overlap (touching, not overlapping).
        let key = t.find_overlapping(6, 7);
        assert_eq!(key, None);
    }

    #[test]
    fn find_overlapping_walks_past_intermediate_narrow_record_to_wide_one() {
        // Two open records:
        //   - wide deletion at pos 5, span 50 → footprint [5, 55)
        //   - narrow SNP at pos 40, span 1 → footprint [40, 41)
        // Query for an event at pos 41 with span 1: the wide
        // record's footprint reaches into 41, so the answer must
        // be Some(5). The previous early-break terminated at the
        // narrow record because its footprint ends at 41 (≤ 41),
        // missing the wide record entirely.
        let mut t = OpenPileupRecordTable::new();
        let chrom = "A".repeat(60);
        let f = fa(&chrom);
        t.open_new(0, 5, 50, &f).unwrap();
        t.open_new(0, 40, 1, &f).unwrap();
        let key = t.find_overlapping(41, 42);
        assert_eq!(key, Some(5), "wide record at 5 must be found");
    }

    /// **The builder no longer fills.** No events means the read witnessed nothing
    /// inside this record — production emitted the whole reference sequence here, as
    /// if the read had seen every base of it.
    ///
    /// The caller never reaches this: `process_position` skips a contributor whose
    /// window is empty. It is pinned anyway because it is the fabrication in its
    /// purest form, and a re-introduced fill would show up here first.
    #[test]
    fn apply_events_with_no_events_witnesses_nothing() {
        let ref_seq = b"ACGTA";
        assert!(apply_events(100, ref_seq, &[], None).is_none());
    }

    /// **The witnessed-runs buffer is the callee's to clear, and C1 is what put a caller's
    /// buffer there to forget.** The fold hands the same `witnessed_runs_buf` to every
    /// read of every record, so a fold that only ever *pushed* would give a read the
    /// previous read's runs, merged into its witness by `canonicalise_runs`.
    ///
    /// The failure is silent twice over: nothing panics, and the witness is a third of an
    /// observation's identity, so the read either stops sharing an observation with the
    /// reads it agrees with or shares one claiming positions neither saw. `allele_seq` has
    /// carried the same contract since the port and no test named it; this names both.
    ///
    /// Both directions of the contract are asserted, because only the second one is new:
    /// a witnessed run replaces whatever was there, and a read that witnessed nothing
    /// leaves the buffer **empty**. Since the buffer is the function's only answer, these
    /// two statements are the whole of its return value.
    #[test]
    fn apply_events_into_clears_the_witness_buffer_it_was_handed() {
        let ref_seq = b"ACGTA"; // positions 100..=104
        let mut allele_seq = Vec::new();
        let mut runs = WitnessedRefRuns::new();
        // What a previous read left behind — a run that *contains* the one below, so a
        // leak reports five witnessed positions where the read saw one.
        runs.push((100, 105));

        let snp = ReadEvent::Match {
            ref_pos: 102,
            base: b'X',
            bq_baq: 30,
        };
        apply_events_into(
            &mut allele_seq,
            &mut runs,
            100,
            ref_seq,
            std::slice::from_ref(&snp),
            None,
        );
        assert_eq!(
            runs.as_slice(),
            &[(102, 103)],
            "the previous read's run must not survive into this one's witness",
        );

        apply_events_into(&mut allele_seq, &mut runs, 100, ref_seq, &[], None);
        assert!(
            runs.is_empty(),
            "a read that got no observation leaves the buffer empty for the next one",
        );
    }

    /// One `Match` inside a five-base record: the read witnessed **one** position and
    /// contributes one base — where production emitted `ACXTA`, four bases of which
    /// it invented.
    #[test]
    fn apply_events_a_lone_match_contributes_only_the_base_it_saw() {
        let ref_seq = b"ACGTA";
        let snp = ReadEvent::Match {
            ref_pos: 102,
            base: b'X',
            bq_baq: 30,
        };
        let (bases, witnessed) =
            apply_events(100, ref_seq, std::slice::from_ref(&snp), None).expect("one run");
        assert_eq!(bases, b"X");
        assert_eq!(witnessed, ref_run(102, 103));
    }

    /// Events tiling the whole footprint are **byte-identical to production** — there
    /// are no gaps to fill. This is the class the permanent differential anchors on,
    /// and the reason the change can be measured rather than merely asserted.
    #[test]
    fn apply_events_tiling_the_footprint_reproduces_productions_bytes() {
        let ref_seq = b"ACGTA";
        let events: Vec<ReadEvent> = (0..5)
            .map(|k| ReadEvent::Match {
                ref_pos: 100 + k,
                base: if k == 2 { b'X' } else { ref_seq[k as usize] },
                bq_baq: 30,
            })
            .collect();
        let (bases, witnessed) = apply_events(100, ref_seq, &events, None).expect("one run");
        assert_eq!(
            bases, b"ACXTA",
            "exactly what production emits for this read"
        );
        assert_eq!(witnessed, ref_run(100, 105));
    }

    /// **A deletion witnesses every position it deletes**, not just its anchor: the
    /// read is evidence those bases are absent. So `bases.len()` (2) is not
    /// `positions_covered` (3) — the §13 consistency check is an inequality, and an
    /// implementer who derives the extent from the byte length has rebuilt the
    /// span-versus-events confusion this step exists to remove.
    #[test]
    fn apply_events_a_deletion_witnesses_the_positions_it_deleted() {
        let ref_seq = b"ACGTA";
        let del = ReadEvent::Deletion {
            anchor_ref_pos: 100,
            deleted_len: 2,
            bq_proxy: 30,
        };
        let (bases, witnessed) =
            apply_events(100, ref_seq, std::slice::from_ref(&del), None).expect("one run");
        // The anchor base only — 101 and 102 are deleted, and 103/104 were never
        // witnessed, where production appended them from the reference ("ATA").
        assert_eq!(bases, b"A");
        assert_eq!(
            witnessed,
            ref_run(100, 103),
            "anchor plus the two deleted positions"
        );
    }

    /// A deletion **anchored before the record** contributes none of the bases it deleted,
    /// and no anchor base — the anchor belongs to another record. **And the extent is
    /// clipped to the record**: `events_overlapping` returns such a deletion *whole*, so
    /// an unclipped union would report a start below `record_pos` at exactly the
    /// long-deletion loci this change exists to fix (spec §8).
    ///
    /// The bases half is production's own defect, fixed in `5f32a62` and inherited here:
    /// the offset was computed with `saturating_sub`, which emitted `ref_seq[0]` — a base
    /// the read had *deleted* — and skipped one position too many. Reachable in
    /// production: a mate-overlap collapse in the indel regime removes the indel-carrying
    /// contributor, so no record opens at the anchor, and a later record opens inside the
    /// deleted run. Seen on real GIAB HG002 data at chr1:106,324,863.
    ///
    /// Here the record starts at 100 and the deletion is anchored at 98, removing 99–101.
    #[test]
    fn apply_events_deletion_anchored_before_the_record_emits_no_anchor_base() {
        let ref_seq = b"ACGTA"; // positions 100..=104
        let del = ReadEvent::Deletion {
            anchor_ref_pos: 98,
            deleted_len: 3,
            bq_proxy: 30,
        };
        let (bases, witnessed) =
            apply_events(100, ref_seq, std::slice::from_ref(&del), None).expect("one run");
        // 99, 100, 101 deleted. 100 and 101 lie inside the record and are witnessed as
        // absent; 102–104 the read said nothing about, where production emitted "GTA".
        assert_eq!(bases, b"");
        assert_eq!(
            witnessed,
            ref_run(100, 102),
            "clipped to the record: the anchor at 98 is not inside it"
        );
    }

    /// The whole deleted run can also fall *past* the record, so every position of it is
    /// witnessed as absent and no base is contributed.
    #[test]
    fn apply_events_deletion_anchored_before_the_record_can_consume_all_of_it() {
        let ref_seq = b"ACGTA";
        let del = ReadEvent::Deletion {
            anchor_ref_pos: 98,
            deleted_len: 20,
            bq_proxy: 30,
        };
        let (bases, witnessed) =
            apply_events(100, ref_seq, std::slice::from_ref(&del), None).expect("one run");
        assert_eq!(bases, b"");
        assert_eq!(
            witnessed,
            ref_run(100, 105),
            "clipped at the record's end, not at the deletion's"
        );
    }

    #[test]
    fn apply_events_match_before_insertion_at_same_anchor_emits_read_base_then_inserted() {
        // Tied-anchor case: Match and Insertion both anchored at
        // record_pos. The Match must come first (per the function's
        // precondition) so its read base is emitted; the Insertion
        // then appends its inserted run, with `consumed_until`
        // suppressing the would-be REF anchor push. The cursor's
        // CIGAR walk satisfies this order by construction (M op
        // before I op at the same anchor). Mi9 in
        // `ia/reviews/pileup_2026-05-09.md`.
        let ref_seq = b"ACGTA";
        let m = ReadEvent::Match {
            ref_pos: 100,
            base: b'X',
            bq_baq: 30,
        };
        let i = ReadEvent::Insertion {
            anchor_ref_pos: 100,
            seq: b"YY".to_vec(),
            bq_proxy: 30,
        };
        let (bases, witnessed) = apply_events(100, ref_seq, &[m, i], None).expect("one run");
        // Anchor: read base 'X' (not REF 'A'), then inserted "YY". The REF tail
        // production appended is gone — the read never witnessed 101–104.
        assert_eq!(bases, b"XYY");
        assert_eq!(
            witnessed,
            ref_run(100, 101),
            "an insertion's footprint is one reference position, however many bases it adds"
        );
    }

    /// **The one residual: a borrowed reference base.** The insertion's anchor base was
    /// not emitted by any `Match` — the read's own base there was dropped as `N` or
    /// adaptor-masked — so the builder supplies the reference base for that one position.
    /// Recorded, not fixed: it is one base inside an event the read genuinely witnessed,
    /// and discarding an observed indel over a masked anchor loses more (spec §4).
    ///
    /// **Pinned at one base and no more:** the tail production appended is gone.
    #[test]
    fn apply_events_an_indel_over_a_masked_anchor_borrows_exactly_one_reference_base() {
        let ref_seq = b"ACGTA";
        let ins = ReadEvent::Insertion {
            anchor_ref_pos: 100,
            seq: b"XX".to_vec(),
            bq_proxy: 30,
        };
        let (bases, witnessed) =
            apply_events(100, ref_seq, std::slice::from_ref(&ins), None).expect("one run");
        assert_eq!(bases, b"AXX", "the borrowed 'A', then the inserted run");
        assert_eq!(
            bases.iter().filter(|b| **b == b'A').count(),
            1,
            "exactly one reference base is borrowed — production emitted four more"
        );
        assert_eq!(witnessed, ref_run(100, 101));
    }

    /// **A hole in the middle is two runs — since C3, where it used to be no observation at
    /// all.**
    ///
    /// An interior `N` or a ref-skip leaves the read silent about positions inside a
    /// stretch it otherwise witnessed. Production filled the hole from the reference and
    /// folded the read as a *complete* witness; ng answered "nothing witnessed" and
    /// discarded the read whole, which on RNA-seq loses a spliced read entirely (spec §8).
    /// It now says what happened: two runs, and the bases of both.
    ///
    /// **The bases are the concatenation of what the read showed**, and that is not the
    /// fill in a new costume: production emitted a base for position 101 and 102 that no
    /// read had seen, where these four bytes are all sequenced and the witness says which
    /// positions they came from.
    #[test]
    fn apply_events_a_hole_in_the_middle_is_recorded_as_two_runs() {
        let ref_seq = b"ACGTA";
        let events = vec![
            ReadEvent::Match {
                ref_pos: 100,
                base: b'A',
                bq_baq: 30,
            },
            // 101 and 102 witnessed by nothing.
            ReadEvent::Match {
                ref_pos: 103,
                base: b'T',
                bq_baq: 30,
            },
        ];
        let (bases, witnessed) = apply_events(100, ref_seq, &events, None).expect("two runs");
        assert_eq!(bases, b"AT", "both bases the read showed, and no third");
        assert_eq!(
            witnessed.runs().collect::<Vec<_>>(),
            vec![(100, 101), (103, 104)],
            "the hole at 101..103 is held, not bridged",
        );
        assert_eq!(
            witnessed.positions_covered(),
            2,
            "two positions witnessed across a four-position span",
        );
    }

    /// **Adjacent is not a hole.** The gap check is `event_start > run_end` on a
    /// half-open run, so two neighbouring positions stay one run — an off-by-one there
    /// would send every ordinary read to the no-observation path.
    #[test]
    fn apply_events_adjacent_events_stay_one_run() {
        let ref_seq = b"ACGTA";
        let events = vec![
            ReadEvent::Match {
                ref_pos: 101,
                base: b'C',
                bq_baq: 30,
            },
            ReadEvent::Match {
                ref_pos: 102,
                base: b'G',
                bq_baq: 30,
            },
        ];
        let (bases, witnessed) = apply_events(100, ref_seq, &events, None).expect("one run");
        assert_eq!(bases, b"CG");
        assert_eq!(witnessed, ref_run(101, 103));
    }

    /// A deletion's run closes what would otherwise be a hole: the positions it deletes
    /// are witnessed, so a `Match` on its far side continues the same run.
    #[test]
    fn apply_events_a_deletions_run_bridges_to_the_match_beyond_it() {
        let ref_seq = b"ACGTA";
        let events = vec![
            ReadEvent::Deletion {
                anchor_ref_pos: 100,
                deleted_len: 2,
                bq_proxy: 30,
            },
            ReadEvent::Match {
                ref_pos: 103,
                base: b'T',
                bq_baq: 30,
            },
        ];
        let (bases, witnessed) = apply_events(100, ref_seq, &events, None).expect("one run");
        assert_eq!(bases, b"AT");
        assert_eq!(
            witnessed,
            ref_run(100, 104),
            "the deleted positions are witnessed, so 103 continues the run"
        );
    }

    // --- Precondition 4: the events' reach is non-decreasing -----
    //
    // Two `Deletion`s anchored at the same position, the longer
    // first, satisfy the sort precondition and reach backwards:
    // `deleted_len` 5 then 2 reach 106 then 103. The cursor cannot
    // emit that — a read deletes a run once — which is why the
    // `run_end.max(event_end)` that survives it is not reachable
    // from any real input, and why nothing failed when a reviewer
    // deleted the `.max()`. Both ends of the contract are pinned,
    // as `subtract_contribution`'s pair below does: in debug the
    // input trips the assertion, in release the `.max()` keeps the
    // run at what the read witnessed.
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "reach (anchor + footprint_span) must be non-decreasing")]
    fn apply_events_two_deletions_at_one_anchor_trip_the_reach_assertion_in_debug() {
        let ref_seq = b"ACGTACGTAC"; // positions 100..=109
        let events = vec![
            ReadEvent::Deletion {
                anchor_ref_pos: 100,
                deleted_len: 5,
                bq_proxy: 30,
            },
            ReadEvent::Deletion {
                anchor_ref_pos: 100,
                deleted_len: 2,
                bq_proxy: 30,
            },
        ];
        let _ = apply_events(100, ref_seq, &events, None);
    }

    #[cfg(not(debug_assertions))]
    #[test]
    fn apply_events_a_shorter_deletion_behind_a_longer_one_cannot_shrink_the_run_in_release() {
        let ref_seq = b"ACGTACGTAC"; // positions 100..=109
        let events = vec![
            ReadEvent::Deletion {
                anchor_ref_pos: 100,
                deleted_len: 5,
                bq_proxy: 30,
            },
            ReadEvent::Deletion {
                anchor_ref_pos: 100,
                deleted_len: 2,
                bq_proxy: 30,
            },
        ];
        let (bases, witnessed) = apply_events(100, ref_seq, &events, None).expect("one run");
        assert_eq!(bases, b"A", "the anchor base once, from the first deletion");
        assert_eq!(
            witnessed,
            ref_run(100, 106),
            "the run keeps the longer deletion's reach; a plain assignment would report 102",
        );
    }

    /// **A read whose witness splits in two when the record widens now stays in it — this
    /// is C3, and this fixture is the before/after.**
    ///
    /// Until C3 the read was taken back out: its witness *was* one run across the old
    /// footprint, the widen opened a hole inside the new one, and one `Partial` run could
    /// not describe two stretches honestly, so the read lost its observation and the
    /// contribution it had already made was subtracted back off the bucket. **This exact
    /// test asserted `folded == 2` on that behaviour, with `wide` absent.** It now asserts
    /// three, with `wide` present carrying a two-run witness — which is the whole change
    /// (spec §1 goal 1).
    ///
    /// **What is *not* being tested away.** The subtract-then-remove path survives C3 and
    /// still matters: a bare `continue` would leave a live contribution behind for a read
    /// with no observation, breaking `chain_ids.len() <= num_obs` silently and only on
    /// multi-base records (spec §4). C3 makes the path unreachable rather than wrong, and
    /// `finalise`'s own `debug_assert` is what pins it now.
    ///
    /// Nothing else in the suite sees this: the differential's census tolerates any
    /// difference in the allele lists by design, and the inherited tests never widen a
    /// record across a read's interior gap. So it is built by hand.
    ///
    /// ```text
    /// ref     1        5   7    ...              20      25
    /// wide    MMMMMMMMMMNMMMMMMMMMMMMMM     the N at 11 is silent
    /// opener      M--MMMMMMMMMMMMMMMMMM     D2 opens the record at 5, span 5..=7
    /// widener       M-------------MMMM      D13 widens it to 5..=20
    /// ```
    ///
    /// `wide` folds at position 5 over the three-base record (5, 6, 7 — one run). At
    /// position 7 `widener`'s deletion grows that record to sixteen bases, and `wide`'s
    /// witness over it is now `5..=10` and `12..=20`: two runs, which the record keeps.
    #[test]
    fn a_read_whose_witness_splits_when_the_record_widens_stays_in_it() {
        use super::super::{CigarOp, MateRole, PreparedRead, WalkerConfig, run};
        use crate::types::ReadGroupId;
        use std::sync::Arc;

        let contig = "ACGTACGTACGTACGTACGTACGTA"; // 25 bases
        let read =
            |qname: &str, start: u32, end: u32, cigar: Vec<CigarOp>, seq: Vec<u8>| PreparedRead {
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
                mq_log_err: -3.0,
                mapq: 60,
                is_reverse_strand: false,
                qname: Arc::from(qname),
                mate_role: MateRole::Solo,
                mate: crate::read::read_class::MateGeometry::Unpaired,
                class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
                adaptor_boundary: None,
                read_group: ReadGroupId(0),
            };

        // `wide` matches every position 1..=25 except 11, where its base is `N` and the
        // cursor emits nothing — the interior hole, and a hole its *alignment span* is
        // blind to, which is why the witness has to come from the events.
        let mut wide_seq = contig.as_bytes().to_vec();
        wide_seq[10] = b'N';
        let reads = vec![
            read("wide", 1, 25, vec![CigarOp::Match(25)], wide_seq),
            read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(18)],
                vec![b'A'; 19],
            ),
            read(
                "widener",
                7,
                24,
                vec![CigarOp::Match(1), CigarOp::Deletion(13), CigarOp::Match(4)],
                vec![b'A'; 5],
            ),
        ];

        // On ng's own locus type — the back-projection this used to go through is gone.
        let records: Vec<_> = run(reads, MockFasta::new(contig), &WalkerConfig::default())
            .map(|record| record.expect("the walk succeeds"))
            .collect();
        let widened = records
            .iter()
            .find(|locus| locus.region.start.get() == 5)
            .expect("the opener's deletion opens a record at 5");
        assert_eq!(
            widened.reference_bases.len(),
            16,
            "the widener's deletion must grow the record to 5..=20, or this fixture does \
             not reach the path it exists for"
        );

        let folded: u32 = widened
            .observations
            .iter()
            .map(|observation| observation.num_obs)
            .sum();
        assert_eq!(
            folded, 3,
            "all three reads are recorded: `opener` and `widener` as one run each, and \
             `wide` as two — where before C3 it was subtracted back out and this number \
             was 2. Record: {widened:?}"
        );
        assert_eq!(
            widened.reads_without_observation, 0,
            "and it is not counted out either — the tally means 'witnessed nothing' now, \
             and `wide` witnessed fifteen of this record's sixteen positions, on both \
             sides of its N. Record: {widened:?}"
        );

        // The `N` at reference position 11 is the hole, so `wide` witnessed 5..=10 and
        // 12..=20 — locus offsets 0..6 and 7..16 against a record anchored at 5.
        let holed = widened
            .observations
            .iter()
            .find(|observation| match &observation.read_witness {
                ReadWitness::Complete => false,
                ReadWitness::Partial { positions } => positions.runs().len() == 2,
            })
            .unwrap_or_else(|| panic!("`wide`'s two-run observation. Record: {widened:?}"));
        let ReadWitness::Partial { positions } = &holed.read_witness else {
            unreachable!("matched on Partial a line above");
        };
        assert_eq!(
            positions.runs().collect::<Vec<_>>(),
            vec![(0, 6), (7, 16)],
            "one run per side of the silent `N`, and the position it sits on in neither",
        );
        assert_eq!(
            positions.positions_covered(),
            15,
            "fifteen of the footprint's sixteen positions — the sixteenth is the hole",
        );
    }

    // -----------------------------------------------------------------
    // A3 — what `widen` does to the reads already in the record
    //
    // These drive `process_position` against the table directly rather than through
    // `run`, because the three properties A3 introduces are **not visible on a
    // `PileupRecord`**: `witnessed` is consumed at A4, a carried-over `contribution` is
    // indistinguishable from a recomputed one unless the two differ, and an evicted
    // bucket is one a comparison would drop anyway. Mutating each of the three left the
    // whole suite green, which is how they came to be written.
    // -----------------------------------------------------------------

    use super::super::chain_id_allocator::ChainIdAllocator;
    use super::super::{CigarOp, MateRole, PreparedRead};

    /// Admit reads into an active set and return it with its allocator.
    fn admitted(reads: Vec<PreparedRead>) -> (ActiveReads, ChainIdAllocator) {
        let mut active = ActiveReads::new();
        let mut chain_ids = ChainIdAllocator::new();
        for read in reads {
            active
                .admit(read, &mut chain_ids)
                .expect("the fixture reads are well formed");
        }
        (active, chain_ids)
    }

    /// The contributors at `pos`: every active read with an event anchored there, in
    /// admission order — what `genome_walk` builds, minus the mate-overlap resolution
    /// these fixtures do not need.
    fn contributors_at(active: &ActiveReads, pos: u32) -> Vec<ReadContribution> {
        active
            .iter()
            .enumerate()
            .filter_map(|(active_index, entry)| {
                let events_at_pos = entry.cursor.events_at(pos, &entry.read);
                if events_at_pos.is_empty() {
                    return None;
                }
                let bq = events_at_pos
                    .iter()
                    .find_map(|event| match event {
                        ReadEvent::Match { bq_baq, .. } => Some(*bq_baq),
                        _ => None,
                    })
                    .unwrap_or(0);
                Some(ReadContribution {
                    read_id: entry.read_id,
                    active_index: active_index as u32,
                    chain_id: entry.chain_id,
                    events_at_pos,
                    bq_baq_at_walker_pos: bq,
                    alignment_start: entry.read.alignment_start,
                    mate_role: entry.read.mate_role,
                    bq_zero_in_window: false,
                    bq_override_at_walker_pos: None,
                })
            })
            .collect()
    }

    fn plain_read(
        qname: &str,
        start: u32,
        end: u32,
        cigar: Vec<CigarOp>,
        seq: Vec<u8>,
    ) -> PreparedRead {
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
            mq_log_err: -3.0,
            mapq: 60,
            is_reverse_strand: false,
            qname: std::sync::Arc::from(qname),
            mate_role: MateRole::Solo,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            read_group: crate::types::ReadGroupId(0),
        }
    }

    /// The contig every widen fixture below walks, 25 bases.
    const WIDEN_CONTIG: &str = "ACGTACGTACGTACGTACGTACGTA";

    /// [`WIDEN_CONTIG`] with **position 10 reading `T`**, not `C`. `opener`'s four-base deletion
    /// from 6 is one whole unit of the `ACGT` repeat, so on the unbroken repeat it slides to the
    /// contig's end and its record with it (`indel_record_span`). The `T` is the first base
    /// after the deletion, so the record stays `5 ..= 9`, which is what the fixtures below are
    /// built around. Every base a read shows at 5..=9 is unchanged.
    const UNSLID_CONTIG: &str = "ACGTACGTATGTACGTACGTACGTA";

    /// The three reads the widen fixtures share.
    ///
    /// `spanner` matches every position; `opener`'s two-base deletion opens a record at 5
    /// spanning 5..=7; `widener`'s thirteen-base deletion anchored at 7 grows that record
    /// to 5..=20. At position 7 `spanner` and `widener` are contributors and `opener` is
    /// **not** — it is inside its own deletion — so the fixture holds both a read the fold
    /// loop re-folds and a read only `refold_live_reads` reaches.
    ///
    /// **The widener's matched base is `T` where the opener's is `A`, and that is
    /// load-bearing.** Both bases sit at a position where the reference reads `G`, so
    /// either is a mismatch and either opens a bucket. But with both `A` the widener folds
    /// into the very bucket the opener's re-fold has just left, refilling it in the same
    /// call — no bucket ever reaches `num_obs == 0`, and the eviction test below passes
    /// against an implementation that never evicts anything.
    fn widen_fixture_reads() -> Vec<PreparedRead> {
        vec![
            plain_read(
                "spanner",
                1,
                25,
                vec![CigarOp::Match(25)],
                WIDEN_CONTIG.as_bytes().to_vec(),
            ),
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(18)],
                vec![b'A'; 19],
            ),
            plain_read(
                "widener",
                7,
                24,
                vec![CigarOp::Match(1), CigarOp::Deletion(13), CigarOp::Match(4)],
                b"TAAAA".to_vec(),
            ),
        ]
    }

    /// The read id of the fixture read named `qname`.
    fn read_id_of(active: &ActiveReads, qname: &str) -> u32 {
        active
            .iter()
            .find(|entry| &*entry.read.qname == qname)
            .unwrap_or_else(|| panic!("{qname} is still active"))
            .read_id
    }

    /// [`widen_fixture_reads`] walked at 5 and then at 7, leaving one record at 5 that has
    /// widened once.
    fn widened_record() -> (OpenPileupRecordTable, ActiveReads) {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(widen_fixture_reads());
        let mut open = OpenPileupRecordTable::new();
        for pos in [5u32, 7] {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }
        (open, active)
    }

    /// **`witnessed` follows the record when it widens** — the property option (b) exists
    /// for, and the only observable effect it has.
    ///
    /// `opener` is inside its own deletion at position 7, so it is not a contributor
    /// there and the fold loop never revisits it. Without the live re-fold its extent
    /// would stay `5..=7`, measured against a footprint the record has outgrown — and
    /// A4 resolves `ReadWitness` from exactly that, so the read would be reported as
    /// having seen three positions of sixteen when its deletion witnessed all of them.
    /// A wrong depth, with no error.
    #[test]
    fn widening_updates_the_witnessed_extent_of_a_read_that_is_not_a_contributor() {
        let (open, active) = widened_record();
        let record = open.records.get(&5).expect("the record at 5");
        assert_eq!(
            record.alleles[0].seq.len(),
            16,
            "the widener's deletion must grow the record to 5..=20, or this fixture does \
             not reach the path it exists for"
        );
        let opener = record
            .folded_reads
            .get(read_id_of(&active, "opener"))
            .expect("the opener folded into this record at position 5");
        assert_eq!(
            opener.witnessed,
            ref_run(5, 21),
            "the opener's deletion witnesses 6 and 7 and its matches witness 8..=20, so \
             its extent covers the widened footprint whole"
        );
    }

    /// **The re-placement carries the read's contribution; it does not recompute it.**
    ///
    /// A widen changes which positions the record covers, not what quality evidence a
    /// read carried. `q_sum` in particular encodes decisions the walk took at *earlier*
    /// positions and replayed into the fold — a mate-overlap loser's zeroed Match, an
    /// agree-case keeper's summed BQ — and those live on the `ReadContribution` of the
    /// position they were taken at, which is gone by the time a later widen fires.
    ///
    /// Here the opener's contribution is stamped with a quality no recomputation could
    /// produce from its events, and it has to survive the widen unchanged.
    #[test]
    fn widening_carries_a_reads_contribution_rather_than_recomputing_it() {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(widen_fixture_reads());
        let mut open = OpenPileupRecordTable::new();
        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("opens");

        let opener_id = read_id_of(&active, "opener");
        // A quality the walk decided and the events cannot reproduce.
        const RECONCILED: f64 = -0.5;
        {
            let record = open.records.get_mut(&5).expect("the record at 5");
            let state = record
                .folded_reads
                .get_mut(opener_id)
                .expect("the opener folded");
            let was = state.contribution.q_sum;
            record.alleles[state.allele_index].support.q_sum += RECONCILED - was;
            state.contribution.q_sum = RECONCILED;
        }

        let contributors = contributors_at(&active, 7);
        process_position(
            &mut open,
            7,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("widens");

        let record = open.records.get(&5).expect("the record at 5");
        assert_eq!(
            record.alleles[0].seq.len(),
            16,
            "the record must have widened"
        );
        let opener = record
            .folded_reads
            .get(opener_id)
            .expect("the opener is still folded");
        assert_eq!(
            opener.contribution.q_sum, RECONCILED,
            "a widen re-places the read; recomputing its quality here would silently undo \
             every reconciliation the walk made earlier in this record's footprint"
        );
    }

    /// **A bucket no read is folded into is evicted, and the fold state is remapped.**
    ///
    /// With REF-only widening a re-folding read lands in a new bucket and leaves its old
    /// one behind at `num_obs == 0`. `find_allele_index` is a linear scan with a full
    /// byte compare, run once per (record, contributor) at every position of the
    /// footprint, so those accumulate against exactly the long-deletion loci this port
    /// exists to fix.
    ///
    /// The assertion is **which bucket each read sits in**, by bytes, because that is the
    /// only form that survives both ways of getting this wrong. Skipping the eviction
    /// leaves the opener's pre-widen `b"A"` bucket behind at `num_obs == 0`; skipping the
    /// *remap* leaves the opener's `allele_index` one bucket too high — pointing at the
    /// widener's, which does have support, so "every folded read points at a bucket with
    /// observations" would wave it straight through.
    #[test]
    fn widening_evicts_the_buckets_its_re_folds_emptied() {
        let (open, active) = widened_record();
        let record = open.records.get(&5).expect("the record at 5");
        assert_eq!(
            record.alleles[0].seq.len(),
            16,
            "the record must have widened"
        );

        let buckets: Vec<_> = record
            .alleles
            .iter()
            .map(|a| {
                (
                    String::from_utf8_lossy(&a.seq).to_string(),
                    a.support.num_obs,
                )
            })
            .collect();
        let bucket_of = |qname: &str| -> &OpenAllele {
            let state = record
                .folded_reads
                .get(read_id_of(&active, qname))
                .unwrap_or_else(|| panic!("{qname} folded into this record"));
            &record.alleles[state.allele_index]
        };

        assert_eq!(
            bucket_of("spanner").seq.as_slice(),
            &WIDEN_CONTIG.as_bytes()[4..20],
            "the spanner matched the widened footprint whole, so it is in REF: {buckets:?}"
        );
        assert_eq!(
            bucket_of("opener").seq.as_slice(),
            [b'A'; 14].as_slice(),
            "the opener's anchor base plus its thirteen matches beyond the deletion: \
             {buckets:?}"
        );
        assert_eq!(
            bucket_of("widener").seq.as_slice(),
            b"T".as_slice(),
            "the widener witnessed one base and deleted the rest: {buckets:?}"
        );
        assert_eq!(
            record.alleles.len(),
            3,
            "REF, the opener's and the widener's — the opener's pre-widen b\"A\" bucket \
             was emptied by its re-fold and must be gone: {buckets:?}"
        );
        assert!(
            record.alleles[1..].iter().all(|a| a.support.num_obs > 0),
            "every non-REF bucket must support a read: {buckets:?}"
        );
    }
    // -----------------------------------------------------------------
    // A4 — the witness resolved at `finalise`, against the final footprint.
    // -----------------------------------------------------------------

    /// A witness that tiles the footprint is a complete one.
    #[test]
    fn witness_of_a_witness_covering_the_whole_footprint_is_complete() {
        assert_eq!(witness_of(&ref_run(5, 21), 5, 21), ReadWitness::Complete);
    }

    /// **A witness with a hole is not complete, however far its ends reach — and this is
    /// the whole of C2.**
    ///
    /// The read touches both borders of a 5..21 footprint and is blind in the middle. Read
    /// as the extent that *encloses* its runs, that is 5..21 and the answer is `Complete`:
    /// the read is credited with fifteen positions it never saw, and the record's depth is
    /// wrong at every one of them, with nothing to raise. Read as a set, it is two runs
    /// covering six positions.
    ///
    /// **Built directly rather than folded**, and deliberately so: at C2 the fold still
    /// discarded a holed witness, so this was the one place C2's change was visible at all.
    /// C3 has since made the fold produce them — `a_read_whose_witness_splits_when_the_
    /// record_widens_stays_in_it` is that path end to end — and this stays as the unit
    /// statement of the rule, on the shape rather than on a walk. The mutation that names
    /// it: replace the per-run walk in `witness_of` with `first_start..last_end`, and this
    /// test fails while the STR dump stays byte-identical.
    #[test]
    fn witness_of_a_witness_with_a_hole_is_not_complete_however_far_its_ends_reach() {
        let spliced = WitnessedRefPositions::from_half_open_runs([(5, 8), (18, 21)])
            .expect("two runs with a hole between them");
        let witness = witness_of(&spliced, 5, 21);
        assert_ne!(
            witness,
            ReadWitness::Complete,
            "the read saw 6 of the footprint's 16 positions",
        );
        let ReadWitness::Partial { positions } = &witness else {
            unreachable!("asserted not complete a line above");
        };
        assert_eq!(
            positions.runs().collect::<Vec<_>>(),
            vec![(0, 3), (13, 16)],
            "both runs survive, rebased onto the locus",
        );
        assert_eq!(positions.positions_covered(), 6);
        assert!(
            witness.is_flush_left() && witness.is_flush_right(LocusLen::from_positions(16)),
            "flush at both borders and still partial — which is exactly why `Complete` \
             cannot be decided from the borders",
        );
    }

    /// **Each run is clamped into the footprint on its own.** A deletion anchored before the
    /// record comes back whole from `events_overlapping`, so a witness can overhang either
    /// end; clamping the enclosing extent would cut the overhang and leave the interior run
    /// untouched, which is right only by accident. Here both outer runs overhang and the
    /// middle one does not, so a clamp applied to the wrong thing shows up as a wrong middle
    /// run rather than as a wrong total.
    #[test]
    fn witness_of_clamps_each_run_rather_than_the_extent_enclosing_them() {
        let overhanging = WitnessedRefPositions::from_half_open_runs([(1, 7), (9, 12), (18, 40)])
            .expect("three runs");
        let witness = witness_of(&overhanging, 5, 21);
        let ReadWitness::Partial { positions } = &witness else {
            unreachable!("six positions of sixteen are missing");
        };
        assert_eq!(
            positions.runs().collect::<Vec<_>>(),
            vec![(0, 2), (4, 7), (13, 16)],
            "the outer two are cut at the footprint; the interior one is untouched",
        );
    }

    /// A run lying **wholly outside** the footprint contributes nothing and does not become
    /// a run of no positions — the degenerate shape both witnessed-set types forbid. It
    /// cannot arrive from the fold (every run is clipped into the record when it folds, the
    /// anchor never moves, and a widen only extends the right), which is why `witness_of`
    /// asserts rather than returns an `Option`; what is pinned here is that the *survivors*
    /// are unaffected by it.
    #[test]
    fn witness_of_drops_a_run_that_falls_outside_the_footprint_entirely() {
        let past_the_end = WitnessedRefPositions::from_half_open_runs([(9, 12), (30, 40)])
            .expect("two runs, the second beyond the record");
        assert_eq!(witness_of(&past_the_end, 5, 21), partial_run(4, 3));
    }

    /// Flush with the left border and short of the right — freebayes' prefix constraint,
    /// which `is_flush_left` has to keep being able to read off the run.
    #[test]
    fn witness_of_a_witness_flush_left_reports_a_zero_offset() {
        let witness = witness_of(&ref_run(5, 8), 5, 21);
        assert_eq!(witness, partial_run(0, 3));
        assert!(witness.is_flush_left());
        assert!(!witness.is_flush_right(LocusLen::from_positions(16)));
    }

    /// Flush with the right border — the suffix constraint, and the offset is derived
    /// rather than assumed.
    #[test]
    fn witness_of_a_witness_flush_right_reports_the_offset_it_starts_at() {
        let witness = witness_of(&ref_run(18, 21), 5, 21);
        assert_eq!(witness, partial_run(13, 3));
        assert!(!witness.is_flush_left());
        assert!(witness.is_flush_right(LocusLen::from_positions(16)));
    }

    /// **A run flush with neither border**, which is what the generic path mints and
    /// neither `from_left` nor `from_right` can express — the case
    /// [`ReadWitness`](super::super::ReadWitness)'s own note said would only be
    /// knowable when this generator produced its first run.
    #[test]
    fn witness_of_an_interior_witness_is_flush_with_neither_border() {
        let witness = witness_of(&ref_run(9, 13), 5, 21);
        assert_eq!(witness, partial_run(4, 4));
        assert!(!witness.is_flush_left());
        assert!(!witness.is_flush_right(LocusLen::from_positions(16)));
    }

    /// **An extent reaching past either border is clamped into the footprint, not
    /// believed.** `events_overlapping` does not clip a deletion — one anchored before
    /// the record comes back whole, so its run can start below `record_pos` and end past
    /// `record_end` (spec §8). Unclamped, a deletion spanning the record would report an
    /// enormous `positions_covered`, or an `offset_in_locus` that underflowed.
    #[test]
    fn witness_of_clamps_an_extent_that_overruns_the_footprint() {
        assert_eq!(
            witness_of(&ref_run(1, 41), 5, 21),
            ReadWitness::Complete,
            "a witness swallowing the footprint witnessed all of it, and nothing more"
        );
        assert_eq!(
            witness_of(&ref_run(1, 8), 5, 21),
            partial_run(0, 3),
            "the run starts at the record's own anchor, never before it"
        );
        assert_eq!(
            witness_of(&ref_run(18, 41), 5, 21),
            partial_run(13, 3),
            "and it ends at the record's own end"
        );
    }

    /// **A read that was a complete witness becomes `Partial` when the record widens
    /// under it, with nothing about the read having changed** — the whole reason
    /// the witness is resolved at `finalise` and not at the fold (spec §4, plan A4).
    ///
    /// `shortie` matches positions 5..=7 and stops. When the record spans 5..=7 that is
    /// every position it has. `widener`'s deletion then grows the record to 5..=20, and
    /// the same three positions are now three of sixteen. The read is not consulted; its
    /// `witnessed` extent is byte for byte what it was.
    #[test]
    fn a_complete_witness_becomes_observed_when_the_record_widens_under_it() {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(vec![
            plain_read(
                "shortie",
                5,
                7,
                vec![CigarOp::Match(3)],
                WIDEN_CONTIG.as_bytes()[4..7].to_vec(),
            ),
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(18)],
                vec![b'A'; 19],
            ),
            plain_read(
                "widener",
                7,
                24,
                vec![CigarOp::Match(1), CigarOp::Deletion(13), CigarOp::Match(4)],
                b"TAAAA".to_vec(),
            ),
        ]);
        let mut open = OpenPileupRecordTable::new();

        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("opens");
        let shortie_id = read_id_of(&active, "shortie");
        let narrow = {
            let record = open.records.get(&5).expect("the record at 5");
            assert_eq!(
                record.ref_span(),
                3,
                "the opener's deletion must open the record at 5..=7"
            );
            let state = record
                .folded_reads
                .get(shortie_id)
                .expect("the shortie folded at 5");
            assert_eq!(
                witness_of(
                    &state.witnessed,
                    record.pos,
                    record.footprint_end_exclusive()
                ),
                ReadWitness::Complete,
                "against a 5..=7 footprint the shortie witnessed everything"
            );
            // Cloned rather than copied out: the witness is a set since C1.
            state.witnessed.clone()
        };

        let contributors = contributors_at(&active, 7);
        process_position(
            &mut open,
            7,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("widens");

        let record = open.records.get(&5).expect("the record at 5");
        assert_eq!(
            record.ref_span(),
            16,
            "the record must have widened to 5..=20"
        );
        let state = record
            .folded_reads
            .get(shortie_id)
            .expect("the shortie is still folded");
        assert_eq!(
            state.witnessed, narrow,
            "the read saw exactly what it saw; a widen is not news about the read"
        );
        assert_eq!(
            witness_of(
                &state.witnessed,
                record.pos,
                record.footprint_end_exclusive()
            ),
            partial_run(0, 3),
            "the same extent, resolved against the footprint the record ended with"
        );
    }

    /// **`finalise` resolves every folded read against the record's final footprint**,
    /// and reports what it found. Same walk as the test above: the shortie stopped at 7,
    /// the widener started there, and only the opener's deletion carried it across the
    /// whole widened footprint.
    ///
    /// A `finalise` that answered from the *fold-time* footprint would call the shortie
    /// complete, and the number it feeds — a depth — would be wrong with no error.
    #[test]
    fn finalise_counts_the_witnesses_against_the_footprint_the_record_ended_with() {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(vec![
            plain_read(
                "shortie",
                5,
                7,
                vec![CigarOp::Match(3)],
                WIDEN_CONTIG.as_bytes()[4..7].to_vec(),
            ),
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(18)],
                vec![b'A'; 19],
            ),
            plain_read(
                "widener",
                7,
                24,
                vec![CigarOp::Match(1), CigarOp::Deletion(13), CigarOp::Match(4)],
                b"TAAAA".to_vec(),
            ),
        ]);
        let mut open = OpenPileupRecordTable::new();
        for pos in [5u32, 7] {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }

        let record = open.records.remove(&5).expect("the record at 5");
        let (_record, witness) = record.finalise();
        assert_eq!(
            witness,
            RecordWitnessCounts {
                reads_complete: 1,
                reads_partial: 2,
                reads_with_holed_witness: 0,
                hole_positions: 0,
                reads_without_observation: 0,
                reads_discarded_by_cap: 0,
            },
            "the opener's deletion witnessed 5..=20 whole; the shortie stopped at 7 and \
             the widener started there — both partials are one run, so neither is holed"
        );
    }

    /// **An insertion anchored on the region's last base contributes no allele, and the same
    /// insertion one base inside does.**
    ///
    /// An insertion's anchor base is unchanged — it is there because a record needs a base, not
    /// because the variant touches it — and its inserted bases sit between that base and the
    /// next. Anchored on the last base, that is entirely outside the region, so the bound that
    /// truncates a deletion's tail leaves nothing of it.
    ///
    /// **The second half is what stops the rule being "drop insertions".** Every insertion
    /// inside the region is ordinary SNP/indel ground and has to survive; only the one at the
    /// very edge is somebody else's — which, since two generic regions are never adjacent, is
    /// always a repeat tract's, a bundle's or a satellite's.
    ///
    /// **Written against `process_position` rather than against the generator**, because the
    /// generator's fixture reference is a run of `A`s: an inserted base there left-aligns to the
    /// contig's start, so a fixture built on it cannot tell this rule from that shift and passes
    /// either way. That version of this test was written first and deleted.
    #[test]
    fn an_insertion_anchored_on_the_regions_last_base_contributes_no_allele() {
        let reference = fa(WIDEN_CONTIG);
        // Matches 7..=9, then inserts two bases between 9 and 10, then matches 10..=12.
        let (active, _ids) = admitted(vec![plain_read(
            "inserter",
            7,
            12,
            vec![CigarOp::Match(3), CigarOp::Insertion(2), CigarOp::Match(3)],
            WIDEN_CONTIG.as_bytes()[6..9]
                .iter()
                .copied()
                .chain(*b"TT")
                .chain(WIDEN_CONTIG.as_bytes()[9..12].iter().copied())
                .collect(),
        )]);
        let contributors = contributors_at(&active, 9);
        assert!(
            contributors.iter().any(|c| c
                .events_at_pos
                .iter()
                .any(|e| matches!(e, ReadEvent::Insertion { .. }))),
            "the fixture's read really does carry an insertion anchored at 9",
        );

        let mut at_the_edge = OpenPileupRecordTable::new();
        process_position(
            &mut at_the_edge,
            9,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            Some(9),
            None,
        )
        .expect("the fixture walks cleanly");
        let alleles_of = |table: &OpenPileupRecordTable| -> Vec<Vec<u8>> {
            let mut seen: Vec<Vec<u8>> = table
                .records
                .get(&9)
                .expect("the read matches at 9, so a record is open there either way")
                .alleles
                .iter()
                .map(|allele| allele.seq.to_vec())
                .collect();
            seen.sort();
            seen
        };
        assert_eq!(
            alleles_of(&at_the_edge),
            vec![b"A".to_vec()],
            "the reference bucket and the read's allele are the same bases: the inserted ones \
             sit past the region's last base, so the record holds the \
             reference base alone and establishes no variant",
        );

        let mut inside = OpenPileupRecordTable::new();
        process_position(
            &mut inside,
            9,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            Some(10),
            None,
        )
        .expect("the fixture walks cleanly");
        // **`AC` and `ATTC`, not `A` and `ATT`.** A record covers the ground its insertion
        // could occupy (`record_span`), so a two-base insertion asks for three reference
        // positions — here clipped to two by the region's own end at 10. The reference over
        // 9..=10 is `AC`, and the read shows the anchor, its two inserted bases, and the
        // reference base at 10.
        assert_eq!(
            alleles_of(&inside),
            vec![b"AC".to_vec(), b"ATTC".to_vec()],
            "one base further in, the same insertion is ordinary SNP/indel ground and its \
             bases reach the record",
        );
    }

    // -----------------------------------------------------------------
    // B1 — the observation identity: bases, witness, read group.
    // -----------------------------------------------------------------

    /// A record at 7 spanning 7..=20, with `shortie` and `deleter` both showing the single
    /// base `G` — and showing it from **different amounts of the locus**. `shortie`'s
    /// alignment ends at 7, so it witnessed one position of fourteen; `deleter`'s deletion
    /// runs to 20, so it witnessed every one of them and still emits one base.
    ///
    /// The two share a *bucket*, because a bucket is keyed on bases alone. Whether they
    /// share an **observation** is what B1 decides.
    fn same_bases_different_witness() -> (OpenPileupRecordTable, ActiveReads) {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(vec![
            plain_read(
                "shortie",
                5,
                7,
                vec![CigarOp::Match(3)],
                WIDEN_CONTIG.as_bytes()[4..7].to_vec(),
            ),
            plain_read(
                "deleter",
                5,
                24,
                vec![CigarOp::Match(3), CigarOp::Deletion(13), CigarOp::Match(4)],
                WIDEN_CONTIG.as_bytes()[4..7]
                    .iter()
                    .copied()
                    .chain(std::iter::repeat_n(b'A', 4))
                    .collect(),
            ),
        ]);
        let mut open = OpenPileupRecordTable::new();
        let contributors = contributors_at(&active, 7);
        process_position(
            &mut open,
            7,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("the fixture walks cleanly");
        (open, active)
    }

    /// **A complete witness and a partial one of the same bases are different evidence, and
    /// stay different observations** (spec §3, §6) — even though they share one allele bucket,
    /// because a bucket is keyed on bases alone and cannot tell them apart.
    ///
    /// This is what "observations are re-derived per read, not read off the bucket totals" buys.
    /// Read the bucket and there is one observation of `G` with `num_obs == 2`; read the
    /// reads and there are two, one of which saw one position of fourteen and is a lower
    /// bound on nothing more than that.
    #[test]
    fn observations_split_a_complete_witness_from_a_partial_one_of_the_same_bases() {
        let (open, _active) = same_bases_different_witness();
        let record = open.records.get(&7).expect("the record at 7");
        assert_eq!(
            record.ref_span(),
            14,
            "the deleter's deletion must widen the record to 7..=20"
        );

        let bucket = record
            .alleles
            .iter()
            .find(|allele| allele.seq == b"G")
            .expect("both reads showed a lone `G`");
        assert_eq!(
            bucket.support.num_obs, 2,
            "and they share one bucket, which is the premise of this test"
        );

        let mut observations = record.keyed_observations(record.footprint_end_exclusive());
        observations.sort_by_key(|observation| match &observation.key.read_witness {
            ReadWitness::Complete => 0u32,
            ReadWitness::Partial { positions } => positions.positions_covered(),
        });
        let split: Vec<_> = observations
            .iter()
            .filter(|observation| observation.key.bases == b"G")
            .map(|observation| {
                (
                    observation.key.read_witness.clone(),
                    observation.support.num_obs,
                )
            })
            .collect();
        assert_eq!(
            split,
            vec![(ReadWitness::Complete, 1), (partial_run(0, 1), 1),],
            "one bucket, two observations: the deleter witnessed all fourteen positions and the \
             shortie one. Rows: {observations:?}"
        );
    }

    /// **Two read groups supporting one sequence are two observations, and they sum to what one
    /// group would have shown** (spec §13.1, fixture 5).
    ///
    /// The sum is the half that matters: splitting is only free if nothing is lost, and a
    /// per-group model reading these two observations must be able to recover the merged answer
    /// exactly — that is what makes the grain the *consumer's* choice rather than this
    /// step's guess.
    #[test]
    fn observations_split_when_two_read_groups_support_one_sequence() {
        let reference = fa(WIDEN_CONTIG);
        // Two reads, identical in every way an observation's identity can see except the lane.
        let mut first = plain_read("lane0", 5, 5, vec![CigarOp::Match(1)], b"T".to_vec());
        let mut second = plain_read("lane1", 5, 5, vec![CigarOp::Match(1)], b"T".to_vec());
        first.read_group = crate::types::ReadGroupId(0);
        second.read_group = crate::types::ReadGroupId(1);
        let (active, _ids) = admitted(vec![first, second]);
        let mut open = OpenPileupRecordTable::new();
        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("walks");

        let record = open.records.get(&5).expect("the record at 5");
        let observations = record.keyed_observations(record.footprint_end_exclusive());
        let mut alt: Vec<_> = observations
            .iter()
            .filter(|observation| observation.key.bases == b"T")
            .collect();
        alt.sort_by_key(|observation| observation.key.read_group.0);
        assert_eq!(
            alt.len(),
            2,
            "one mismatched base from two lanes is two observations: {observations:?}"
        );
        assert_eq!(
            (alt[0].key.read_group.0, alt[1].key.read_group.0),
            (0, 1),
            "and each names its own lane"
        );
        assert_eq!(
            (alt[0].support.num_obs, alt[1].support.num_obs),
            (1, 1),
            "one read each"
        );
        let bucket = record
            .alleles
            .iter()
            .find(|allele| allele.seq == b"T")
            .expect("both reads showed `T`");
        assert_eq!(
            alt[0].support.num_obs + alt[1].support.num_obs,
            bucket.support.num_obs,
            "the two observations must sum to the single-group total, or the split loses evidence"
        );
        assert_eq!(
            alt[0].support.mapq_sum + alt[1].support.mapq_sum,
            bucket.support.mapq_sum,
            "and the quality moments too — a count beside a merged observation is exactly \
             what carrying the group is meant to replace"
        );
    }

    /// **At one read group the observations are the buckets** — "free at one read group" stated as
    /// a test rather than as a hope (plan B1).
    ///
    /// The general fixture's reads all carry `ReadGroupId(0)`, so every split must come
    /// from the witness, never from the group; and where the witness does not split either, the
    /// observation count equals the bucket count with equal support. This is the property that
    /// keeps the stage-1 differential green across B1.
    #[test]
    fn observations_are_the_buckets_when_one_read_group_witnesses_completely() {
        let (open, _active) = widened_record();
        let record = open.records.get(&5).expect("the record at 5");
        let observations = record.keyed_observations(record.footprint_end_exclusive());

        for observation in &observations {
            assert_eq!(
                observation.key.read_group,
                crate::types::ReadGroupId(0),
                "this fixture has one lane, so no observation may name another"
            );
        }
        // Every bucket that supports a read has at least one observation, and the observations over a
        // bucket sum to it. Matched on **bases**, which is a bijection with the bucket —
        // `find_allele_index` never creates two buckets with the same bytes.
        for allele in record.alleles.iter() {
            if allele.support.num_obs == 0 {
                continue;
            }
            let over_bucket: u32 = observations
                .iter()
                .filter(|observation| observation.key.bases == allele.seq)
                .map(|observation| observation.support.num_obs)
                .sum();
            assert_eq!(
                over_bucket,
                allele.support.num_obs,
                "bucket {:?} has {} observations but its observations carry {over_bucket}",
                String::from_utf8_lossy(&allele.seq),
                allele.support.num_obs,
            );
        }
    }

    /// **Reads that share an observation identity are merged into one observation** — the half of B1 the
    /// three fixtures above do not test, and the half the differential is structurally
    /// blind to.
    ///
    /// `to_pileup_record` — the back-projection the suite used until Milestone D, now deleted —
    /// merged observations back together by bases before the two walkers were compared, so an
    /// `keyed_observations` that emitted one observation per read — every `num_obs == 1` — projected to
    /// exactly the same `PileupRecord` and left the whole suite green, at 20,000 soak cases as
    /// well. The projection undoes precisely the
    /// defect. So the merge has to be asserted here, on ng's own type, or not at all.
    #[test]
    fn observations_merge_the_reads_that_share_an_identity() {
        let reference = fa(WIDEN_CONTIG);
        // Three reads, same lane, same single mismatched base, all complete witnesses of a
        // one-base record: one identity, three reads.
        let (active, _ids) = admitted(
            (0..3)
                .map(|index| {
                    plain_read(
                        &format!("same{index}"),
                        5,
                        5,
                        vec![CigarOp::Match(1)],
                        b"T".to_vec(),
                    )
                })
                .collect(),
        );
        let mut open = OpenPileupRecordTable::new();
        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("the fixture walks cleanly");

        let record = open.records.remove(&5).expect("the record at 5");
        let observations = record.keyed_observations(record.footprint_end_exclusive());
        let alt: Vec<_> = observations
            .iter()
            .filter(|observation| observation.key.bases == b"T")
            .collect();
        assert_eq!(
            alt.len(),
            1,
            "three reads with one identity are one observation, not three: {observations:?}"
        );
        assert_eq!(
            alt[0].support.num_obs, 3,
            "and the observation carries all three, which is what a observation *is*"
        );
        assert_eq!(
            alt[0].chain_ids.len(),
            3,
            "each read keeps its own identity inside the observation it shares"
        );
    }

    /// **The emitted region covers exactly the record's footprint, inclusive of both ends.**
    ///
    /// Unpinned by anything before this: `to_pileup_record` — the back-projection the suite used
    /// until Milestone D, now deleted — carried the contig and the start and **discarded the
    /// end**, so the 44 inherited tests and the whole differential were blind to it — dropping the `saturating_sub(1)`, or replacing the end with
    /// `Position(0)`, left the entire library green. `region.len()` is what sizes
    /// `num_obs_along_locus`'s depth vector and what defines flush-right, so a wrong end is
    /// a wrong depth profile everywhere downstream.
    #[test]
    fn the_emitted_region_covers_the_footprint_inclusively() {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(vec![plain_read(
            "solo",
            5,
            5,
            vec![CigarOp::Match(1)],
            b"A".to_vec(),
        )]);
        let mut open = OpenPileupRecordTable::new();
        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("walks");
        let (one_base, _) = open.records.remove(&5).expect("the record at 5").finalise();
        assert_eq!(one_base.region.start.get(), 5);
        assert_eq!(
            one_base.region.end.get(),
            5,
            "a one-base record starts and ends on the same position — `GenomeRegion` is \
             inclusive of both ends (spec §6)"
        );
        assert_eq!(one_base.region.len(), 1);
        assert_eq!(
            one_base.region.len() as usize,
            one_base.reference_bases.len(),
            "the region and the reference bytes describe the same stretch"
        );

        let (widened, _) = {
            let (mut open, _active) = widened_record();
            open.records.remove(&5).expect("the record at 5").finalise()
        };
        assert_eq!(
            (widened.region.start.get(), widened.region.end.get()),
            (5, 20),
            "the widened record runs 5..=20"
        );
        assert_eq!(widened.region.len(), 16);
        assert_eq!(
            widened.region.len() as usize,
            widened.reference_bases.len(),
            "and its reference bytes are the same sixteen"
        );
    }

    /// **Every read folded into an observation is named there, the ones that agreed with
    /// the reference included** — the owner's ruling of 2026-08-17, which reverses the rule
    /// this test was written for.
    ///
    /// **This is the fixture where the two rules disagree**, which is why it is the one that
    /// changed. `shortie` matched positions 5..=7 and stopped, so it sits in a *partial*
    /// observation whose bases equal the reference over what it saw: under the old rule it
    /// carried no id, because it had departed from nothing. `deleter` witnessed the whole
    /// footprint through a deletion, so it departed and carried one under either rule.
    ///
    /// What the id now answers is not *which haplotype* but *was this read here* — the
    /// question the cohort merge asks when a locus spans several of a sample's records, and
    /// the one an absent id used to make unanswerable (`KeyedObservation::chain_ids`).
    #[test]
    fn every_read_folded_carries_its_chain_id_including_one_that_matched_the_reference() {
        let (open, active) = same_bases_different_witness();
        let record = open.records.get(&7).expect("the record at 7");
        let observations = record.keyed_observations(record.footprint_end_exclusive());

        let shortie_observation = observations
            .iter()
            .find(|observation| matches!(observation.key.read_witness, ReadWitness::Partial { .. }))
            .expect("the shortie's partial observation");
        let deleter_observation = observations
            .iter()
            .find(|observation| {
                observation.key.read_witness == ReadWitness::Complete
                    && observation.key.bases == b"G"
            })
            .expect("the deleter's complete observation");
        assert_eq!(
            shortie_observation.chain_ids.len(),
            1,
            "the shortie agreed with the reference across everything it witnessed, and is \
             named anyway — under the old rule this list was empty",
        );
        assert_eq!(
            deleter_observation.chain_ids.len(),
            1,
            "the deleter deleted thirteen reference bases, so it departed and is named too"
        );
        assert_ne!(
            shortie_observation.chain_ids, deleter_observation.chain_ids,
            "two reads, two ids — the point of naming them",
        );
        let _ = read_id_of(&active, "deleter");
    }

    // -----------------------------------------------------------------
    // B3 — reads a depth cap discarded, per record.
    // -----------------------------------------------------------------

    /// The two halves the walk hands `process_position`: the contributors that survived the
    /// column-depth cap, and the read ids it removed. Splitting them here rather than
    /// truncating a list keeps the fixtures explicit about *which* read the cap took.
    fn contributors_at_with_cap(
        active: &ActiveReads,
        pos: u32,
        capped: &[u32],
    ) -> (Vec<ReadContribution>, Vec<u32>) {
        let (kept, removed): (Vec<_>, Vec<_>) = contributors_at(active, pos)
            .into_iter()
            .partition(|contrib| !capped.contains(&contrib.read_id));
        (kept, removed.into_iter().map(|c| c.read_id).collect())
    }

    /// A record at 5 spanning 5..=9, opened by `opener`'s four-base deletion, with `capped`
    /// matching every one of those positions. Walked at 5, 6, 8 and 9, with `capped`
    /// removed by the cap at whichever of those `capped_at` names.
    fn record_with_a_capped_read(capped_at: &[u32]) -> (OpenPileupRecordTable, ActiveReads) {
        let reference = fa(UNSLID_CONTIG);
        let (active, _ids) = admitted(vec![
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(4), CigarOp::Match(16)],
                vec![b'A'; 17],
            ),
            plain_read(
                "capped",
                5,
                9,
                vec![CigarOp::Match(5)],
                WIDEN_CONTIG.as_bytes()[4..9].to_vec(),
            ),
        ]);
        let capped_id = read_id_of(&active, "capped");
        let mut open = OpenPileupRecordTable::new();
        for pos in [5u32, 6, 8, 9] {
            let capped_here: &[u32] = if capped_at.contains(&pos) {
                std::slice::from_ref(&capped_id)
            } else {
                &[]
            };
            let (contributors, truncated) = contributors_at_with_cap(&active, pos, capped_here);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &truncated,
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }
        (open, active)
    }

    /// **A read the cap removed at every position it had events is reported as discarded** —
    /// which is what "the support counts are a subsample, not the depth" means (spec §6).
    #[test]
    fn a_read_the_cap_removed_everywhere_is_reported_as_discarded() {
        let (mut open, _active) = record_with_a_capped_read(&[5, 6, 8, 9]);
        let record = open.records.remove(&5).expect("the record at 5");
        assert_eq!(
            record.ref_span(),
            5,
            "the opener's deletion must open the record at 5..=9"
        );
        let (locus, witness) = record.finalise();
        assert_eq!(
            witness.reads_discarded_by_cap, 1,
            "`capped` had events at every position of this footprint and the cap took it at \
             all of them, so it folded nowhere"
        );
        assert_eq!(
            locus.reads_discarded_by_cap, 1,
            "and the locus reports it, which is what a model reads to know the counts are a \
             subsample"
        );
    }

    /// **A read with a hole is not counted out as capped, because it is not counted out at
    /// all** — the same fixture that once produced the double count, read after C3.
    ///
    /// "Absent from `folded_reads`" used to have two causes: the cap kept the read out, or
    /// its witness turned out non-contiguous and the A5 path removed it. Counting the second
    /// as the first reported one read in *both* `reads_without_observation` and
    /// `reads_discarded_by_cap` — 240 records in ~506,000 — and the exclusion in `finalise`
    /// is what stopped it.
    ///
    /// **C3 removed the cause rather than the symptom.** `holey` is here named to the cap at
    /// every position *and* holed at 7, which before C3 was exactly the collision; it now
    /// folds, so it is absent from both counters for the plainest possible reason. The
    /// exclusion clause survives as a defence — the second cause is no longer reachable, and
    /// its `!contains` is the statement of that rather than a live filter.
    #[test]
    fn a_read_with_a_hole_is_counted_neither_as_capped_nor_as_witnessing_nothing() {
        let reference = fa(WIDEN_CONTIG);
        // `holey` matches 5..=9 with an `N` at 7, so it folds at 5 and then yields no
        // observation — A5's path. It is *also* named to the cap, which the walk would do
        // if the column were over depth.
        let (active, _ids) = admitted(vec![
            plain_read("holey", 5, 9, vec![CigarOp::Match(5)], b"ACNTA".to_vec()),
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(4), CigarOp::Match(16)],
                vec![b'A'; 17],
            ),
        ]);
        let holey_id = read_id_of(&active, "holey");
        let mut open = OpenPileupRecordTable::new();
        for pos in [5u32, 6, 8, 9] {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                std::slice::from_ref(&holey_id),
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }

        let record = open.records.remove(&5).expect("the record at 5");
        let (locus, witness) = record.finalise();
        assert_eq!(
            witness.reads_without_observation, 0,
            "since C3 the hole at 7 costs `holey` nothing — it is recorded with two runs, \
             where it used to be counted out here"
        );
        assert_eq!(
            witness.reads_discarded_by_cap, 0,
            "and it must not be reported as discarded by the cap either — it folded, so \
             the support is not a subsample"
        );
        assert_eq!(locus.reads_without_observation, 0);
        assert_eq!(locus.reads_discarded_by_cap, 0);
        assert_eq!(
            witness.reads_partial, 1,
            "`holey` is a partial witness of this footprint, not an absence from it"
        );
    }

    /// **The exclusion that keeps one read out of two counters, on the state the walk can no
    /// longer reach.**
    ///
    /// `finalise` counts a read as discarded-by-cap only when it is absent from
    /// `folded_reads` **and** absent from `reads_without_observation`. The second clause was
    /// added because 240 records in ~506,000 reported one read under both, which tells a
    /// model the support is a subsample when the truth is that a read said nothing usable.
    ///
    /// **C3 removed the cause, and left the clause unfalsifiable.** A read now reaches
    /// `reads_without_observation` only by witnessing nothing at all, which no walk produces
    /// — so deleting `&& !self.reads_without_observation.contains(read_id)` left the whole
    /// suite green (Milestone C behaviour review, F1). A guard nothing can fail is a guard
    /// nobody can refactor safely, so this reaches the state directly: the record is built by
    /// hand with one read id in **both** lists, which is exactly the shape the exclusion
    /// exists for and exactly the shape `process_position` no longer makes.
    #[test]
    fn a_read_counted_out_and_also_named_to_the_cap_is_not_reported_as_capped() {
        let mut record = OpenPileupRecord::new(0, 5, b"ACGTA".to_vec());
        note_no_observation(&mut record.reads_without_observation, 7);
        record.reads_discarded_by_cap.push(7);
        // A second read the cap really did keep out, so the counter is not merely zero.
        record.reads_discarded_by_cap.push(9);

        let (locus, witness) = record.finalise();
        assert_eq!(
            witness.reads_discarded_by_cap, 1,
            "read 9 folded nowhere and the cap is why; read 7 folded nowhere because it \
             witnessed nothing, and reporting it here would count one read twice under two \
             counters that mean different things to a model",
        );
        assert_eq!(witness.reads_without_observation, 1);
        assert_eq!(locus.reads_discarded_by_cap, 1);
        assert_eq!(locus.reads_without_observation, 1);
    }

    /// **A read the cap removed at one position but not another is *not* discarded** — the
    /// correction that makes this quantity worth having.
    ///
    /// Production counts truncated *positions*, run-wide. Counting them per record would
    /// flag this record, whose support is complete: `capped` survived the cap at 6 and, like
    /// every read that folds at all, folded with its **whole window**. Its evidence is not a
    /// subsample of anything. That is why the fold keeps a membership list and `finalise`
    /// resolves it against `folded_reads`, rather than incrementing a counter at the cap.
    #[test]
    fn a_read_the_cap_removed_at_only_some_positions_is_not_discarded() {
        let (mut open, active) = record_with_a_capped_read(&[5, 8, 9]);
        let record = open.records.remove(&5).expect("the record at 5");
        assert!(
            record
                .folded_reads
                .contains_key(read_id_of(&active, "capped")),
            "`capped` must have folded at 6, or this fixture is the other test"
        );
        let (locus, witness) = record.finalise();
        assert_eq!(
            witness.reads_discarded_by_cap, 0,
            "it was truncated at three positions of four and folded anyway; a per-position \
             counter would have reported three"
        );
        assert_eq!(locus.reads_discarded_by_cap, 0);
    }

    // -----------------------------------------------------------------
    // A5 — the no-observation path: which reads, as a set.
    // -----------------------------------------------------------------

    /// **A read folding at four positions of one record is one observation, not four** —
    /// the once-per-record-not-once-per-position property, on the fixture that used to
    /// prove it from the other side.
    ///
    /// `holey` matches 5..=9 with an `N` at 7, so it is a contributor at four of the
    /// record's five positions. Until C3 it yielded *no* observation at every one of them,
    /// and this test asserted that `reads_without_observation` counted **one** rather than
    /// four — the reason that field is a set of read ids and not a counter (spec §4).
    ///
    /// C3 made the read fold instead, so the same fixture now exercises the same property
    /// through the mechanism that always carried it: the subtract-then-add in
    /// `fold_read_into_record`, which is what makes "each (record, read) pair folds exactly
    /// once over the record's lifetime" true. Four folds, `num_obs == 1`. The set-not-a-
    /// counter statement it used to make is now vacuous by construction — nothing on this
    /// walk reaches the no-observation path at all, which is what
    /// `reads_without_observation == 0` asserts below.
    #[test]
    fn a_read_folding_at_four_positions_of_one_record_is_one_observation() {
        let reference = fa(UNSLID_CONTIG);
        // `ACNTA` over 5..=9: the reference reads `ACGTA` there, and the `N` at 7
        // makes the cursor emit nothing — a hole the read's *alignment span* is blind
        // to, which is why the witness comes from the events.
        let (active, _ids) = admitted(vec![
            plain_read("holey", 5, 9, vec![CigarOp::Match(5)], b"ACNTA".to_vec()),
            plain_read(
                "opener",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(4), CigarOp::Match(16)],
                vec![b'A'; 17],
            ),
        ]);
        let mut open = OpenPileupRecordTable::new();
        // 7 is absent on purpose: the `N` means `holey` has no event there, so the
        // walker would not stop for it either.
        for pos in [5u32, 6, 8, 9] {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }

        let record = open.records.remove(&5).expect("the record at 5");
        assert_eq!(
            record.ref_span(),
            5,
            "the opener's deletion must open the record at 5..=9, or the hole at 7 is \
             not inside the footprint and the fixture reaches nothing"
        );
        assert!(
            record.reads_without_observation.is_empty(),
            "since C3 the hole at 7 is two runs, so nothing on this walk reaches the \
             no-observation path: {:?}",
            record.reads_without_observation
        );
        let (locus, witness) = record.finalise();
        assert_eq!(witness.reads_without_observation, 0);
        assert_eq!(
            witness.reads_complete, 1,
            "the opener's deletion witnessed the whole footprint"
        );
        assert_eq!(
            witness.reads_partial, 1,
            "and `holey` witnessed four of its five positions"
        );

        let holey_observation = locus
            .observations
            .iter()
            .find(|observation| match &observation.read_witness {
                ReadWitness::Complete => false,
                ReadWitness::Partial { positions } => positions.runs().len() == 2,
            })
            .unwrap_or_else(|| panic!("`holey`'s two-run observation: {locus:?}"));
        assert_eq!(
            holey_observation.num_obs, 1,
            "**one** observation from four folds — the subtract-then-add is what makes \
             that true, and a six-base footprint would otherwise count a spanning read \
             once per position: {locus:?}"
        );
    }

    /// **A read whose witness splits when the record widens keeps its observation — on the
    /// re-fold path, which is the one the fold loop never reaches.**
    ///
    /// `holed`'s deletion covers 6 and 7, so it witnesses 5..=7 as one run and — being
    /// inside that deletion at the widening position — is **not** a contributor there. Only
    /// [`refold_live_reads`] reaches it. `widener` then grows the record to 5..=20, which
    /// brings `holed`'s `N` at 11 inside the footprint and splits its witness in two.
    ///
    /// Until C3 it left its bucket at that point and was recorded in
    /// `reads_without_observation` — a read that had an observation a moment ago suddenly
    /// had none, and this test asserted exactly that. It now stays, with both runs. The two
    /// paths that can split a witness are covered separately on purpose: the fold loop's is
    /// `a_read_whose_witness_splits_when_the_record_widens_stays_in_it`, and a fix applied
    /// to one of them only would leave the other silently dropping reads.
    #[test]
    fn a_read_whose_witness_splits_at_a_widen_keeps_its_observation() {
        let reference = fa(WIDEN_CONTIG);
        // Match(1) at 5, deletion over 6..=7, then matches from 8. Position 11 is the
        // fifth of those matched bases and is `N`.
        let mut holed_seq = vec![b'A'; 19];
        holed_seq[4] = b'N';
        let (active, _ids) = admitted(vec![
            plain_read(
                "holed",
                5,
                25,
                vec![CigarOp::Match(1), CigarOp::Deletion(2), CigarOp::Match(18)],
                holed_seq,
            ),
            plain_read(
                "widener",
                7,
                24,
                vec![CigarOp::Match(1), CigarOp::Deletion(13), CigarOp::Match(4)],
                b"TAAAA".to_vec(),
            ),
        ]);
        let mut open = OpenPileupRecordTable::new();

        let contributors = contributors_at(&active, 5);
        process_position(
            &mut open,
            5,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("opens");
        let holed_id = read_id_of(&active, "holed");
        assert!(
            open.records
                .get(&5)
                .expect("the record at 5")
                .folded_reads
                .contains_key(holed_id),
            "before the widen `holed` witnessed 5..=7 as one run and has a observation"
        );

        let contributors = contributors_at(&active, 7);
        assert!(
            !contributors.iter().any(|c| c.read_id == holed_id),
            "`holed` must be inside its own deletion at 7, or the fold loop reaches it \
             and `refold_live_reads` is not the path under test"
        );
        process_position(
            &mut open,
            7,
            0,
            &contributors,
            &[],
            &[],
            &active,
            &reference,
            None,
            None,
        )
        .expect("widens");

        let record = open.records.remove(&5).expect("the record at 5");
        assert_eq!(
            record.ref_span(),
            16,
            "the record must have widened to 5..=20"
        );
        assert!(
            record.reads_without_observation.is_empty(),
            "the widen brought the hole at 11 inside the footprint, and since C3 that is \
             something the witness says rather than a reason to drop the read: {:?}",
            record.reads_without_observation
        );
        let holed_state = record
            .folded_reads
            .get(holed_id)
            .expect("`holed` is still folded, with a witness in two runs");
        assert_eq!(
            holed_state.witnessed.runs().len(),
            2,
            "the `N` at 11 is a hole in reference coordinates: {:?}",
            holed_state.witnessed,
        );
        let (emitted, witness) = record.finalise();
        assert_eq!(witness.reads_without_observation, 0);
        assert_eq!(
            emitted
                .observations
                .iter()
                .map(|observation| observation.num_obs)
                .sum::<u32>(),
            2,
            "both `widener` and `holed` support this record — before C3 `holed`'s \
             contribution came off the bucket it was in and this was 1: {emitted:?}"
        );
    }

    /// **The REF bucket is never evicted, whatever its support.**
    ///
    /// `alleles[0]` is the record's own reference sequence: it is what `ref_span()`
    /// measures, what `widen` extends, and what `finalise` emits as the record's reference
    /// bytes. Production creates it with zero observations by design, and a record every
    /// read disagrees with keeps it at zero. Drop the `index == 0` guard and such a record
    /// loses its reference bytes — and with them its span — the moment any other bucket
    /// empties.
    ///
    /// Same walk as [`widened_record`] minus the spanner, which is the only read that
    /// matches the reference. The opener's re-fold still empties its pre-widen bucket, so
    /// the eviction genuinely runs rather than returning early.
    #[test]
    fn eviction_keeps_the_ref_bucket_even_with_no_observations() {
        let reference = fa(WIDEN_CONTIG);
        let (active, _ids) = admitted(
            widen_fixture_reads()
                .into_iter()
                .filter(|read| &*read.qname != "spanner")
                .collect(),
        );
        let mut open = OpenPileupRecordTable::new();
        for pos in [5u32, 7] {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }

        let record = open.records.get(&5).expect("the record at 5");
        let buckets: Vec<_> = record
            .alleles
            .iter()
            .map(|a| {
                (
                    String::from_utf8_lossy(&a.seq).to_string(),
                    a.support.num_obs,
                )
            })
            .collect();
        assert_eq!(
            record.alleles.len(),
            3,
            "REF, the opener's and the widener's — one bucket must have been evicted, or \
             this fixture returns early and never reaches the guard it exists for: \
             {buckets:?}"
        );
        assert_eq!(
            record.alleles[0].support.num_obs, 0,
            "no read here matches the reference, or the guard is not under test: {buckets:?}"
        );
        assert_eq!(
            record.alleles[0].seq.as_slice(),
            &WIDEN_CONTIG.as_bytes()[4..20],
            "the REF bucket must still hold the record's reference bytes: {buckets:?}"
        );
    }

    #[test]
    fn find_or_create_allele_returns_same_bucket_on_match() {
        let mut rec = OpenPileupRecord::new(0, 100, b"ACG".to_vec());
        let idx1 = find_or_create_allele_index(&mut rec.alleles, b"ACT".to_vec());
        rec.alleles[idx1].support.num_obs = 1;
        let idx2 = find_or_create_allele_index(&mut rec.alleles, b"ACT".to_vec());
        assert_eq!(idx1, idx2);
        assert_eq!(rec.alleles[idx2].support.num_obs, 1);
        // REF + ACT = 2 buckets total.
        assert_eq!(rec.alleles.len(), 2);
    }

    #[test]
    fn zero_event_bq_zeros_match_only_preserving_indel_proxies() {
        // Mate-overlap loser's BQ is zeroed across its haplotype
        // window. Per `pileup_walker.md` §"Mate overlap", the rule
        // applies to the Match event at the overlap position — the
        // loser's *indel* events (which can sit at other positions
        // in the window) carry independent evidence and must keep
        // their `bq_proxy`. Today the haplotype-level `min`
        // collapses to 0 via the zeroed Match regardless, so this is
        // invisible at output level. Pin the helper's contract here
        // so a future change to `min_bq_for_read`'s reduction (e.g.
        // median or weighted) cannot silently corrupt indel BQ
        // proxies. Mi3 in `ia/reviews/pileup_2026-05-09.md`.
        let mut m = ReadEvent::Match {
            ref_pos: 100,
            base: b'A',
            bq_baq: 25,
        };
        zero_event_bq(&mut m);
        match m {
            ReadEvent::Match { bq_baq, .. } => {
                assert_eq!(bq_baq, 0, "Match BQ must be zeroed on the overlap loser");
            }
            _ => panic!("Match shape must survive zeroing"),
        }

        let mut ins = ReadEvent::Insertion {
            anchor_ref_pos: 130,
            seq: vec![b'A', b'C'],
            bq_proxy: 25,
        };
        zero_event_bq(&mut ins);
        match ins {
            ReadEvent::Insertion { bq_proxy, .. } => {
                assert_eq!(
                    bq_proxy, 25,
                    "Insertion bq_proxy must survive — the indel sits at a different anchor than the overlap",
                );
            }
            _ => panic!("Insertion shape must survive zeroing"),
        }

        let mut del = ReadEvent::Deletion {
            anchor_ref_pos: 130,
            deleted_len: 3,
            bq_proxy: 25,
        };
        zero_event_bq(&mut del);
        match del {
            ReadEvent::Deletion { bq_proxy, .. } => {
                assert_eq!(
                    bq_proxy, 25,
                    "Deletion bq_proxy must survive — the indel sits at a different anchor than the overlap",
                );
            }
            _ => panic!("Deletion shape must survive zeroing"),
        }
    }

    // --- M18: subtract_contribution direct unit tests -----------
    //
    // The function is the most subtle correctness primitive in the
    // module: every record widen re-folds via subtract-then-add.
    // Pin the saturate-to-zero contract on the four `u32` fields
    // and the straight `f64` subtract on `q_sum`.

    // Mi7: in debug builds an underflow trips the `debug_assert!`
    // peer; in release builds the `saturating_sub` zeroes the
    // field. We pin both ends of the contract.
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "subtract_contribution underflow")]
    fn subtract_contribution_panics_on_underflow_in_debug() {
        let mut s = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 1,
            q_sum: 0.0,
            fwd: 1,
            placed_left: 0,
            low_quality: 0,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        let c = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 5,
            q_sum: 0.0,
            fwd: 0,
            placed_left: 0,
            low_quality: 0,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        subtract_contribution(&mut s, &c);
    }

    #[cfg(not(debug_assertions))]
    #[test]
    fn subtract_contribution_saturates_u32_fields_to_zero_in_release() {
        let mut s = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 1,
            q_sum: -1.0,
            fwd: 1,
            placed_left: 0,
            low_quality: 0,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        let c = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 5,
            q_sum: -1.0,
            fwd: 5,
            placed_left: 5,
            low_quality: 5,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        subtract_contribution(&mut s, &c);
        assert_eq!(s.num_obs, 0);
        assert_eq!(s.fwd, 0);
        assert_eq!(s.placed_left, 0);
        assert_eq!(s.low_quality, 0);
        // q_sum is straight f64 subtract by design (signed):
        // (-1.0) - (-1.0) = 0.0.
        assert!((s.q_sum - 0.0).abs() < 1e-12);
    }

    #[test]
    fn add_then_subtract_contribution_round_trips_for_u32_fields() {
        // The widen path subtracts the prior contribution and adds
        // the new one. When old == new, the bucket must end up
        // unchanged.
        let mut bucket = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 7,
            q_sum: -3.0,
            fwd: 4,
            placed_left: 2,
            low_quality: 0,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        let c = AlleleSupportStats {
            misplacement: crate::types::MisplacementTally::default(),
            num_obs: 1,
            q_sum: -2.0,
            fwd: 1,
            placed_left: 0,
            low_quality: 0,
            mapq_sum: 0,
            mapq_sum_sq: 0,
        };
        let snapshot = bucket;
        add_contribution(&mut bucket, &c);
        subtract_contribution(&mut bucket, &c);
        assert_eq!(bucket.num_obs, snapshot.num_obs);
        assert_eq!(bucket.fwd, snapshot.fwd);
        assert_eq!(bucket.placed_left, snapshot.placed_left);
        assert!((bucket.q_sum - snapshot.q_sum).abs() < 1e-12);
    }

    // -----------------------------------------------------------------
    // The indel slide: a record reaches the indel's right-most placement.
    // -----------------------------------------------------------------

    /// `(AT)` repeated over 4..=10 — `T` at 4, then `ATATAT`, then `G` at 11 — inside
    /// sequence that repeats nothing. Deleting the `AT` at 5..=6 gives the same haplotype as
    /// deleting any later `AT` up to 9..=10.
    const SLIDE_CONTIG: &str = "CCGTATATATGCCGCCGATC";

    /// Walk `reads` over `SLIDE_CONTIG` at 1..=12, with the table pointed at a region from
    /// `region_first_base`.
    fn walked_over_the_repeat(
        reads: Vec<PreparedRead>,
        region_first_base: Option<u32>,
    ) -> OpenPileupRecordTable {
        let reference = fa(SLIDE_CONTIG);
        let (active, _ids) = admitted(reads);
        let mut open = OpenPileupRecordTable::new();
        open.begin_region(region_first_base);
        for pos in 1u32..=12 {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                None,
                None,
            )
            .expect("the fixture walks cleanly");
        }
        open
    }

    /// The bases of `SLIDE_CONTIG` at 1-based inclusive `from..=to`.
    fn slide_bases(from: usize, to: usize) -> Vec<u8> {
        SLIDE_CONTIG.as_bytes()[from - 1..to].to_vec()
    }

    /// **A deletion in a repeat opens its record over every placement it could have**, so a
    /// reference read that stops inside the repeat is partial, not a complete vote for the
    /// reference.
    ///
    /// The deletion of `AT` at 5..=6 slides four places, to 9..=10, so the record runs from
    /// the anchor at 4 to 10: seven positions where the footprint alone gives three. `short`
    /// shows the reference through 8 and stops — two bases into the repeat a carrier would
    /// show too — and `long` shows it through 12, past the repeat. Over three positions both
    /// were complete votes for the reference; here only `long` is.
    #[test]
    fn a_deletion_in_a_repeat_opens_its_record_over_every_placement_it_could_have() {
        let open = walked_over_the_repeat(
            vec![
                plain_read(
                    "deleter",
                    1,
                    12,
                    vec![CigarOp::Match(4), CigarOp::Deletion(2), CigarOp::Match(6)],
                    [slide_bases(1, 4), slide_bases(7, 12)].concat(),
                ),
                plain_read("short", 1, 8, vec![CigarOp::Match(8)], slide_bases(1, 8)),
                plain_read("long", 1, 12, vec![CigarOp::Match(12)], slide_bases(1, 12)),
            ],
            None,
        );
        let record = open.records.get(&4).expect("the deletion's record at 4");
        assert_eq!(
            record.ref_span(),
            7,
            "4 ..= 10, the anchor through the last placement"
        );

        let observations = record.keyed_observations(record.footprint_end_exclusive());
        let witness_of_bases = |bases: &[u8]| {
            observations
                .iter()
                .filter(|observation| observation.key.bases == bases)
                .map(|observation| observation.key.read_witness.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(
            witness_of_bases(&slide_bases(4, 10)),
            vec![ReadWitness::Complete],
            "only `long` saw the reference past the repeat",
        );
        // `short` stopped at 8 and so shows `TATAT` — exactly what a carrier shows. Over three
        // positions it was a complete reference read; here it shares the carrier's bases and
        // is told apart from the deleter only by having run out.
        let mut deleter_bases = witness_of_bases(&[slide_bases(4, 4), slide_bases(7, 10)].concat());
        deleter_bases.sort_by_key(|witness| matches!(witness, ReadWitness::Partial { .. }));
        assert!(
            matches!(
                deleter_bases.as_slice(),
                [ReadWitness::Complete, ReadWitness::Partial { .. }]
            ),
            "the deleter crossed the whole record; `short` shows the same bases and is \
             partial: {deleter_bases:?}",
        );
    }

    /// **An insertion's record reaches the first base past its slide.** Inserting `AT` after
    /// the `T` at 4 matches the reference cyclically for six bases, 5..=10, so a reference read
    /// and a carrier first differ at 11, and the record runs 4..=11: eight positions where the
    /// insertion's own length gives three.
    #[test]
    fn an_insertion_in_a_repeat_reaches_the_first_base_past_its_slide() {
        let open = walked_over_the_repeat(
            vec![plain_read(
                "inserter",
                1,
                12,
                vec![CigarOp::Match(4), CigarOp::Insertion(2), CigarOp::Match(8)],
                [slide_bases(1, 4), b"AT".to_vec(), slide_bases(5, 12)].concat(),
            )],
            None,
        );
        let record = open.records.get(&4).expect("the insertion's record at 4");
        assert_eq!(record.ref_span(), 8, "4 ..= 11");
    }

    /// **An indel anchored before the region keeps the width its own bases give it.** The
    /// generator drops every record anchored outside its region, so a slid record anchored
    /// there would take the region's first positions down with it — what lost a SNP after an
    /// `A10` tract on GIAB HG003 (chr21:43019420). The region starts at 7, the first base past
    /// the deleted run: a region starting inside it would claim the deletion instead
    /// (`a_deletion_crossing_the_regions_first_base_keeps_only_its_bases_inside_the_region`).
    #[test]
    fn an_indel_anchored_before_the_region_does_not_slide_into_it() {
        let open = walked_over_the_repeat(
            vec![plain_read(
                "deleter",
                1,
                12,
                vec![CigarOp::Match(4), CigarOp::Deletion(2), CigarOp::Match(6)],
                [slide_bases(1, 4), slide_bases(7, 12)].concat(),
            )],
            Some(7),
        );
        let record = open.records.get(&4).expect("the deletion's record at 4");
        assert_eq!(record.ref_span(), 3, "the anchor and the two deleted bases");
        assert!(
            open.records.get(&7).is_some(),
            "position 7, inside the region, keeps a record of its own",
        );
    }

    /// The bases each read's observation spells in `record`, sorted.
    fn spellings(record: &OpenPileupRecord) -> Vec<Vec<u8>> {
        let mut bases: Vec<Vec<u8>> = record
            .keyed_observations(record.footprint_end_exclusive())
            .into_iter()
            .map(|observation| observation.key.bases)
            .collect();
        bases.sort();
        bases
    }

    /// No record anchored before `first` reaches it — the generator would drop that record and
    /// the region's first positions with it.
    fn assert_nothing_before_reaches(open: &OpenPileupRecordTable, first: u32) {
        for (pos, record) in open.records.range_below(first) {
            assert!(
                record.footprint_end_exclusive() <= first,
                "the record at {pos} reaches position {}, past the region's first base {first}",
                record.footprint_end_exclusive() - 1,
            );
        }
    }

    /// **A deletion anchored on the base before the region, removing the region's first base,
    /// is the region's.** `SLIDE_CONTIG`'s `TATATAT` at 4..=10 stands in for the repeat tract
    /// and the region begins on the `G` at 11, as at GIAB HG002 chr1:157974730. The deletion of
    /// that `G` used to open a record at 10, outside the region; the reference read's `G`
    /// folded into it, the generator dropped it, and position 11 had no record at all. Claimed,
    /// the record sits on 11 alone and holds both reads: the deleter's empty allele and the
    /// reference read's `G`.
    #[test]
    fn a_deletion_of_the_regions_first_base_is_claimed_by_the_region() {
        let open = walked_over_the_repeat(
            vec![
                plain_read(
                    "deleter",
                    1,
                    12,
                    vec![CigarOp::Match(10), CigarOp::Deletion(1), CigarOp::Match(1)],
                    [slide_bases(1, 10), slide_bases(12, 12)].concat(),
                ),
                plain_read(
                    "reference",
                    1,
                    12,
                    vec![CigarOp::Match(12)],
                    slide_bases(1, 12),
                ),
            ],
            Some(11),
        );
        let record = open
            .records
            .get(&11)
            .expect("a record on the region's first base");
        assert_eq!(
            record.ref_span(),
            1,
            "the one deleted base inside the region"
        );
        assert_eq!(spellings(record), vec![b"".to_vec(), b"G".to_vec()]);
        assert_nothing_before_reaches(&open, 11);
    }

    /// **A deletion crossing the region's edge keeps only its bases inside the region.** The
    /// deleter removes `TG` at 10..=11, from an anchor at 9: the `T` is the previous region's
    /// to explain and the `G` this one's, so the record is position 11 alone, spelled empty
    /// for the deleter — the owner's ruling of 2026-09-02 on a deletion crossing a tract's
    /// edge, which the region's end already applied.
    #[test]
    fn a_deletion_crossing_the_regions_first_base_keeps_only_its_bases_inside_the_region() {
        let open = walked_over_the_repeat(
            vec![
                plain_read(
                    "deleter",
                    1,
                    12,
                    vec![CigarOp::Match(9), CigarOp::Deletion(2), CigarOp::Match(1)],
                    [slide_bases(1, 9), slide_bases(12, 12)].concat(),
                ),
                plain_read(
                    "reference",
                    1,
                    12,
                    vec![CigarOp::Match(12)],
                    slide_bases(1, 12),
                ),
            ],
            Some(11),
        );
        let record = open
            .records
            .get(&11)
            .expect("a record on the region's first base");
        assert_eq!(record.ref_span(), 1);
        assert_eq!(spellings(record), vec![b"".to_vec(), b"G".to_vec()]);
        assert_nothing_before_reaches(&open, 11);
    }

    /// **A claimed deletion reaching further in covers every deleted base inside the region**,
    /// and a SNP at the region's first base lands in the same record. The deleter removes
    /// 11..=12 from an anchor at 10, and a third read shows `C` for the `G` at 11.
    #[test]
    fn a_claimed_deletion_covers_every_deleted_base_inside_the_region() {
        let open = walked_over_the_repeat(
            vec![
                plain_read(
                    "deleter",
                    1,
                    14,
                    vec![CigarOp::Match(10), CigarOp::Deletion(2), CigarOp::Match(2)],
                    [slide_bases(1, 10), slide_bases(13, 14)].concat(),
                ),
                plain_read(
                    "reference",
                    1,
                    14,
                    vec![CigarOp::Match(14)],
                    slide_bases(1, 14),
                ),
                plain_read(
                    "snp",
                    1,
                    14,
                    vec![CigarOp::Match(14)],
                    [slide_bases(1, 10), b"C".to_vec(), slide_bases(12, 14)].concat(),
                ),
            ],
            Some(11),
        );
        let record = open
            .records
            .get(&11)
            .expect("a record on the region's first base");
        assert_eq!(
            record.ref_span(),
            2,
            "11 ..= 12, the deleted bases inside the region"
        );
        assert_eq!(
            spellings(record),
            vec![b"".to_vec(), b"CC".to_vec(), b"GC".to_vec()]
        );
        assert_nothing_before_reaches(&open, 11);
    }

    /// **A deletion anchored before the region that stops short of it is not claimed** — its
    /// record stays in the halo, where the generator drops it, and the region's first base
    /// keeps a record of its own.
    #[test]
    fn a_deletion_ending_before_the_region_is_not_claimed() {
        let open = walked_over_the_repeat(
            vec![plain_read(
                "deleter",
                1,
                12,
                vec![CigarOp::Match(8), CigarOp::Deletion(2), CigarOp::Match(2)],
                [slide_bases(1, 8), slide_bases(11, 12)].concat(),
            )],
            Some(11),
        );
        assert_eq!(
            open.records.get(&8).map(OpenPileupRecord::ref_span),
            Some(3),
            "the deletion keeps its anchor at 8 and its footprint 8 ..= 10",
        );
        let record = open
            .records
            .get(&11)
            .expect("a record on the region's first base");
        assert_eq!(spellings(record), vec![b"G".to_vec()]);
    }

    /// **Without a region, nothing is claimed**: a deletion keeps its anchor, as it does in a
    /// walk that owns the whole source.
    #[test]
    fn without_a_region_a_deletion_keeps_its_anchor() {
        let open = walked_over_the_repeat(
            vec![plain_read(
                "deleter",
                1,
                12,
                vec![CigarOp::Match(10), CigarOp::Deletion(1), CigarOp::Match(1)],
                [slide_bases(1, 10), slide_bases(12, 12)].concat(),
            )],
            None,
        );
        assert_eq!(
            open.records.get(&10).map(OpenPileupRecord::ref_span),
            Some(2)
        );
        assert!(open.records.get(&11).is_none());
    }

    /// **An insertion anchored before the region that the region does not claim stops short of
    /// it.** Its record would be the inserted length plus one wide, reaching 8 + 6 − 1 = 13,
    /// and take the region's first base into a record the generator drops. Stopped at 10, the
    /// `G` at 11 keeps a record of its own.
    #[test]
    fn an_insertion_anchored_before_the_region_stops_short_of_it() {
        let open = walked_over_the_repeat(
            vec![plain_read(
                "inserter",
                1,
                12,
                vec![CigarOp::Match(8), CigarOp::Insertion(5), CigarOp::Match(4)],
                [slide_bases(1, 8), b"GGGGG".to_vec(), slide_bases(9, 12)].concat(),
            )],
            Some(11),
        );
        assert_eq!(
            open.records.get(&8).map(OpenPileupRecord::ref_span),
            Some(3)
        );
        let record = open
            .records
            .get(&11)
            .expect("a record on the region's first base");
        assert_eq!(spellings(record), vec![b"G".to_vec()]);
        assert_nothing_before_reaches(&open, 11);
    }

    // -----------------------------------------------------------------
    // Reads that stop inside an indel's slide, where the record cannot reach
    // (`doc/devel/reports/ng_ref_reads_in_repeats_2026-10-17.md`).
    // -----------------------------------------------------------------

    /// Walk `reads` over `positions` with the region's last base at `region_end` and, when
    /// given, a junction at the region's first base; return the closed record at `anchor`.
    fn walk_and_close(
        contig: &str,
        reads: Vec<PreparedRead>,
        positions: std::ops::RangeInclusive<u32>,
        region_first_base: Option<u32>,
        region_end: Option<u32>,
        junction: Option<JunctionAtRegionStart>,
        anchor: u32,
    ) -> SampleLocusObservations {
        let reference = fa(contig);
        let (active, _ids) = admitted(reads);
        let mut open = OpenPileupRecordTable::new();
        open.begin_region(region_first_base);
        for pos in positions {
            let contributors = contributors_at(&active, pos);
            process_position(
                &mut open,
                pos,
                0,
                &contributors,
                &[],
                &[],
                &active,
                &reference,
                region_end,
                junction,
            )
            .expect("the fixture walks cleanly");
        }
        open.records
            .remove(&anchor)
            .unwrap_or_else(|| panic!("a record at {anchor}"))
            .finalise()
            .0
    }

    /// Complete reads per spelling, as `(bases, reads)`, sorted.
    fn complete_reads(locus: &SampleLocusObservations) -> Vec<(Vec<u8>, u32)> {
        let mut counts: Vec<(Vec<u8>, u32)> = locus
            .observations
            .iter()
            .filter(|observation| matches!(observation.read_witness, ReadWitness::Complete))
            .map(|observation| (observation.bases.to_vec(), observation.num_obs))
            .collect();
        counts.sort();
        counts
    }

    /// The contig of the region-end fixture: `A` at 8, then twelve `T`s at 9..=20, of which the
    /// region owns 9 and 10 and an STR tract the rest.
    const SLIDE_PAST_REGION_END: &str = "ACGTACGATTTTTTTTTTTTGCAGCAGCAG";

    /// A carrier of the one-`T` deletion anchored at 8, aligned 1..=30.
    fn t_deletion_carrier(qname: &str) -> PreparedRead {
        let mut seq = SLIDE_PAST_REGION_END.as_bytes()[..8].to_vec();
        seq.extend_from_slice(&SLIDE_PAST_REGION_END.as_bytes()[9..]);
        plain_read(
            qname,
            1,
            30,
            vec![CigarOp::Match(8), CigarOp::Deletion(1), CigarOp::Match(21)],
            seq,
        )
    }

    /// A reference read aligned `1..=end`.
    fn reference_read(contig: &str, qname: &str, start: u32, end: u32) -> PreparedRead {
        plain_read(
            qname,
            start,
            end,
            vec![CigarOp::Match(end - start + 1)],
            contig.as_bytes()[start as usize - 1..end as usize].to_vec(),
        )
    }

    /// **A read that covers a record cut at the region's end, but stops short of the indel's
    /// slide, is not counted as the reference** — mechanism C of the report.
    ///
    /// The deletion at 8 slides through the `T`s to 20, so a read tells it from the reference
    /// only past 20; the record is cut to 8..=10 because the region ends at 10. `short` ends at
    /// 16: it covers the record, and on either haplotype its bases there are `ATT`.
    #[test]
    fn a_read_stopping_inside_a_slide_cut_at_the_regions_end_is_not_counted() {
        let contig = SLIDE_PAST_REGION_END;
        let locus = walk_and_close(
            contig,
            vec![
                t_deletion_carrier("carrier one"),
                t_deletion_carrier("carrier two"),
                reference_read(contig, "short", 1, 16),
                reference_read(contig, "long", 1, 30),
            ],
            1..=10,
            None,
            Some(10),
            None,
            8,
        );
        assert_eq!((locus.region.start.get(), locus.region.end.get()), (8, 10));
        assert_eq!(
            complete_reads(&locus),
            vec![(b"AT".to_vec(), 2), (b"ATT".to_vec(), 1)],
            "`long` is the one reference read: `short` stopped at 16, inside the slide",
        );
        assert_eq!(locus.reads_without_observation, 1);
    }

    /// **One read's slide does not set reads aside**: the evidence end needs two reads asking
    /// for it, so with a single carrier `short` counts as it always did.
    #[test]
    fn one_carrier_alone_sets_no_read_aside() {
        let contig = SLIDE_PAST_REGION_END;
        let locus = walk_and_close(
            contig,
            vec![
                t_deletion_carrier("carrier"),
                reference_read(contig, "short", 1, 16),
                reference_read(contig, "long", 1, 30),
            ],
            1..=10,
            None,
            Some(10),
            None,
            8,
        );
        assert_eq!(
            complete_reads(&locus),
            vec![(b"AT".to_vec(), 1), (b"ATT".to_vec(), 2)],
        );
        assert_eq!(locus.reads_without_observation, 0);
    }

    /// The contig of the junction fixture: a `T` run ending at 10 (the repeat ground before the
    /// region), then `GAGAGAG` at 11..=17, which an inserted `GA` slides through.
    const SLIDE_FROM_A_JUNCTION: &str = "ACGTTTTTTTGAGAGAGCCTTACCGTACCT";

    /// **A claimed junction insertion's record reaches its slide** — mechanism D. Inserting `GA`
    /// after the `T` at 10 can be written anywhere up to 17, so a read tells it apart only from
    /// 18. Before, the record was the insertion's own three positions, 11..=13, and `short`,
    /// ending at 15, was a complete reference read; and `starter`, which begins on the region's
    /// first base, may have begun inside the inserted copies.
    #[test]
    fn a_claimed_junction_insertion_reaches_its_slide() {
        let contig = SLIDE_FROM_A_JUNCTION;
        let carrier = |qname: &str| {
            let mut seq = contig.as_bytes()[..10].to_vec();
            seq.extend_from_slice(b"GA");
            seq.extend_from_slice(&contig.as_bytes()[10..]);
            plain_read(
                qname,
                1,
                30,
                vec![
                    CigarOp::Match(10),
                    CigarOp::Insertion(2),
                    CigarOp::Match(20),
                ],
                seq,
            )
        };
        let locus = walk_and_close(
            contig,
            vec![
                carrier("carrier one"),
                carrier("carrier two"),
                reference_read(contig, "short", 1, 15),
                reference_read(contig, "long", 1, 30),
                reference_read(contig, "starter", 11, 30),
            ],
            10..=30,
            Some(11),
            Some(30),
            Some(JunctionAtRegionStart {
                first_base: 11,
                repeat_last_base: b'T',
            }),
            11,
        );
        assert!(
            locus.region.end.get() >= 18,
            "the record reaches the first base past the slide, not 13: {:?}",
            locus.region,
        );
        let reference = &contig.as_bytes()[10..locus.region.end.get() as usize];
        let reference_reads: u32 = complete_reads(&locus)
            .iter()
            .filter(|(bases, _)| bases.as_slice() == reference)
            .map(|(_, reads)| reads)
            .sum();
        assert_eq!(
            reference_reads, 1,
            "`long` is the one reference read: `short` stops inside the slide and `starter` \
             starts at it",
        );
    }
}
