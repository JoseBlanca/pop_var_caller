//! Active-set bookkeeping: the reads currently overlapping the
//! walker's position, held so that iterating them yields **ascending
//! `read_id`**. See `doc/devel/specs/pileup_walker.md` §"Active read table"
//! and §"Active-set bookkeeping".
//!
//! **Released from `copy_fidelity.rs` at D2** — this file is no longer
//! byte-for-byte production's. What ng added: [`ActiveRead::ever_contributed`]
//! and the [`ActiveReads::silent_exits`] tally it feeds, which is what makes
//! `reads_silent_over_footprint` countable (spec §6, plan D2). Everything else
//! is still the transcription. The release table that recorded it was in
//! `copy_fidelity.rs`'s header, deleted at promotion step C2; see `d9e7b076`.
//!
//! The depth-cap change of 2026-08-05 added two more:
//! [`worst_sampling_key`](ActiveReads::worst_sampling_key) and
//! [`evict_by_read_id`](ActiveReads::evict_by_read_id), which together let the hold
//! ceiling give up a read chosen by the same rule a capped position uses instead of
//! refusing whichever read happened to arrive when the set was full.

use std::cell::Cell;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};

use crate::types::ChainId;

use super::PreparedRead;
use super::chain_id_allocator::ChainIdAllocator;
use super::cigar_cursor::CigarCursor;
use super::errors::WalkerError;

/// **A read kept after it left the active set**, for the clip rule
/// ([`partial_rescore`](super::partial_rescore)): a locus that closes after a read left can still
/// use the bases its soft clip shows. Only the three facts the rule reads, not the cursor.
#[derive(Debug, Clone)]
pub struct RetainedRead {
    pub read_id: u32,
    pub chain_id: ChainId,
    pub read: PreparedRead,
    /// The last position a locus still to be judged may start at for this read to be of use
    /// to it: the end of its clipped reach, and less than
    /// [`CLIP_REACH_LIMIT`](super::partial_rescore::CLIP_REACH_LIMIT) past its alignment.
    /// Computed once, so pruning compares a number instead of reading the CIGAR at every step.
    pub useful_until: u32,
}

impl RetainedRead {
    pub fn new(read_id: u32, chain_id: ChainId, read: PreparedRead) -> Self {
        let reach_end = super::partial_rescore::clipped_reach(&read).1;
        let useful_until = reach_end.min(
            read.alignment_end
                .saturating_add(super::partial_rescore::CLIP_REACH_LIMIT - 1),
        );
        Self {
            read_id,
            chain_id,
            read,
            useful_until,
        }
    }
}

/// One read currently in the walker's active set. The `read` field
/// is the owned `PreparedRead`; `cursor` carries the per-op offset
/// table the walker queries on demand for events at the current
/// position or in an open record's footprint window.
#[derive(Debug, Clone)]
pub struct ActiveRead {
    pub read_id: u32,
    pub read: PreparedRead,
    pub cursor: CigarCursor,
    pub chain_id: ChainId,
    /// `Some(other.read_id)` when the partner mate has also been
    /// admitted. Filled by the active-set admission code on the
    /// second-mate path.
    pub mate_read_id: Option<u32>,
    /// The read's [`sampling_key`](super::read_sampling::sampling_key), a hash of its name
    /// and mate role: smaller keys are kept first wherever the walk has to choose reads.
    ///
    /// **Stored rather than recomputed, because the two places that need it need it for
    /// every read they look at.** The per-position cap ranks every read in a column deeper
    /// than the cap, and the hold ceiling ranks every read held; recomputing hashed each
    /// read's name again at every such column, and every held read's name on every read
    /// arriving at a full set — 32,768 hashes a read. Computing it once at admission costs
    /// one hash and eight bytes a held read.
    pub sampling_key: u64,
    /// **ng's, added by D2** — whether this read has ever been a
    /// contributor at any position, which is what makes
    /// `reads_silent_over_footprint` countable.
    ///
    /// A read every one of whose bases is `N` or adaptor-masked is
    /// admitted, walked past, and expires without appearing in a
    /// single contributor list. It is therefore invisible to *both*
    /// per-locus counters — it produced no observation, but it never
    /// reached the fold that would have recorded it in
    /// `reads_without_observation` either (spec §6) — so before this
    /// flag the only honest thing to say about such a read was
    /// nothing.
    ///
    /// A [`Cell`] because the contributor loop walks the active set
    /// through `iter()` (`&self`), and taking that loop to `&mut`
    /// would put a mutable borrow of the whole set across the
    /// cursor queries it makes. One `bool` of interior mutability is
    /// the smaller change, and the walk is single-threaded (`locus_generation.md` §9).
    ///
    /// **Set before the depth cap, deliberately.** A read the cap
    /// truncates *was* a contributor; it belongs in
    /// `reads_discarded_by_cap`, and counting it as silent as well
    /// would say a read the walk saw plainly was never there.
    pub ever_contributed: Cell<bool>,
}

/// The reads overlapping the walker's position, **iterated in ascending `read_id`** —
/// which since this rewrite is a property the code has rather than one a comment claimed.
///
/// # Why a queue, and why order is worth a container change
///
/// The old shape was a `Vec<ActiveRead>` with a `read_id → index` hash map beside it, and
/// expiry removed by `swap_remove`. That is O(1) per expiry, but it moves the last entry
/// into the hole, so **from the first expiry onwards the set is a permutation of admission
/// order**. Three costs downstream were paid for that permutation: closing a record had to
/// sort its fold table to get a deterministic `f64` summation order, the fold table had to
/// be a hash map because arrivals were unordered, and the secondary index had to be
/// repaired on every expiry — a hash remove plus a hash insert — so the moved entry could
/// still be found.
///
/// A queue removes the permutation without moving reads about. Reads are admitted in
/// increasing `read_id`, so `push_back` keeps the order; and they leave in very nearly the
/// order they arrived, because `read_id` ascends with alignment start and a read's end
/// tracks its start — so an expiry is almost always `pop_front`, which moves nothing. The
/// exception is a read spanning further than one admitted after it, and it is still near
/// the front, so `VecDeque::remove` shifts the few entries before it rather than the many
/// after.
///
/// The hash index goes with it: `read_id` ascends along the queue, so a lookup by id is a
/// binary search.
///
/// **A slab and an ordered side list was tried first and measured worse** (+1.6 % at
/// ~130×, +1.1 % at 30×): parking the reads in fixed slots costs a dependent load on
/// every one of the ~130 accesses per covered base, which is a far busier path than the
/// one admission and one expiry per read that it saves.
#[derive(Debug)]
pub struct ActiveReads {
    /// Primary container, **ascending by `read_id`** — the iteration order, and the
    /// record-formation tiebreak (smaller `read_id` first) reads it directly rather than
    /// relying on a coincidence.
    reads: VecDeque<ActiveRead>,
    /// The smallest `alignment_end` any read in the queue has, or `u32::MAX` when the
    /// queue is empty — **the position before which no read can expire.**
    ///
    /// [`expire_passed`](Self::expire_passed) is called at every covered base and its
    /// answer is "nothing" at most of them, but finding that out used to mean reading
    /// `alignment_end` off every read in the set. This is the same question answered from
    /// one `u32`. Kept exact rather than as a floor: it is recomputed by the scan that
    /// runs when it does fire, and lowered by each admission, which are the only two
    /// events that can change it.
    min_alignment_end: u32,
    /// Monotonically-increasing local id, allocated on admission.
    /// Wrap is not a concern at any realistic input size (`u32`
    /// covers 4 billion reads).
    next_read_id: u32,
    /// **ng's, added by D2** — reads that left the active set having
    /// never been a contributor at any position.
    ///
    /// Counted here rather than in the walker because this is where a
    /// read *leaves*: both exits ([`expire_passed`](Self::expire_passed)
    /// and [`flush_all`](Self::flush_all)) go through one place each,
    /// and a tally kept outside would have to be told about both.
    ///
    /// **Two resets, and they disagree about this field on purpose.** It survives
    /// [`reset`](Self::reset), the chromosome-boundary one, like `next_read_id`. It is
    /// **zeroed** by [`begin_region`](Self::begin_region), because
    /// `PileupGeneratorCounts::fold_region_walk` sums it region by region and a walker now
    /// lives long enough to be asked twice.
    silent_exits: u64,
    /// **ng's** — the last reference position at which each *pair* the set holds still has
    /// both of its alignments on the reference, smallest first.
    ///
    /// One entry is pushed when a second mate is admitted while its first mate is still
    /// here, and it is dropped once the walker passes it. So the heap is non-empty exactly
    /// while some pair's two alignments could both reach the walker's column, which is the
    /// only way a column can have two contributors sharing a chain id — see
    /// [`may_have_mate_overlap_at`](Self::may_have_mate_overlap_at).
    ///
    /// **Not the same question as [`min_alignment_end`](Self::min_alignment_end)**, though
    /// both are read ends: that one is the earliest position at which *any read* can leave
    /// the set, and it gates the expiry scan; this one is the latest position at which
    /// *some pair* still has both mates present, and it gates the mate reconciliation. One
    /// is a minimum over reads and the other a minimum over pairs, and neither is
    /// derivable from the other.
    pair_overlap_ends: BinaryHeap<Reverse<u32>>,
    /// **ng's** — the reads this set holds, keyed `(chain_id, read_id)` and **ascending**.
    ///
    /// One entry per live read, the same entries as [`reads`](Self::reads) in a different
    /// order. It exists so a caller that has to emit chain ids in ascending order can walk
    /// them that way instead of collecting them and sorting: the ordinary-column lane
    /// (`fast_column`) sorted a fresh depth-sized vector at **every** covered base, which is
    /// ~560 comparisons a column and was measured at **5.7% of a 10 Mb walk's instructions**.
    /// Maintaining this costs **0.67%** of the same run — one binary search and one shift per
    /// admission and per expiry, against a sort per column.
    ///
    /// **`read_id` is in the key because `chain_id` is not unique**: the two mates of a pair
    /// share one, so the pair would otherwise have no order between them. It also makes every
    /// key distinct, so a removal finds exactly its own entry.
    ///
    /// **Ordered by insertion rather than by appending**, unlike `reads`: a second mate takes
    /// the chain id its *first* mate was given, which was minted when that mate was admitted —
    /// up to a mate-lookup window ago. So chain ids do not ascend with `read_id` and the entry
    /// belongs wherever the search puts it.
    chain_order: Vec<(ChainId, u32)>,
}

impl ActiveReads {
    pub fn new() -> Self {
        Self {
            reads: VecDeque::new(),
            min_alignment_end: u32::MAX,
            next_read_id: 0,
            silent_exits: 0,
            pair_overlap_ends: BinaryHeap::new(),
            chain_order: Vec::new(),
        }
    }

    /// The live reads as `(chain_id, read_id)`, **ascending** — see
    /// [`chain_order`](Self::chain_order).
    pub(super) fn chain_order(&self) -> &[(ChainId, u32)] {
        &self.chain_order
    }

    /// Could this column have two contributors that share a chain id?
    ///
    /// **The answer the walk actually wants is "no", and it wants it in O(1).**
    /// `resolve_mate_overlap_at_pos` runs at every covered reference base and its first act
    /// is to build one `(chain_id, index)` tuple per contributor and sort them, only to
    /// discover — at more than eight columns in ten, at both 30× and 130× — that no two
    /// share an id. That sort is depth-sized, so at 130× it orders ~130 entries 86 million
    /// times per contig to answer a question admission already settled. The
    /// ordinary-column path (`fast_column`) asks the same question and pays the same sort.
    ///
    /// **Two contributors share a chain id only if they are the two mates of one pair.**
    /// Chain ids are allocated once per fragment and *never recycled*
    /// (`chain_id_allocator.rs`), a second mate takes its first mate's id, and read ids are
    /// unique within a region — so the only way two reads in this set carry one id is that
    /// one was admitted as the other's mate. That happens at exactly one place
    /// ([`admit`](Self::admit)), where both alignments' start and end are in hand, and the
    /// interval on which the two can both reach the walker is their intersection.
    ///
    /// So [`admit`](Self::admit) records the end of that intersection and this prunes the
    /// ones the walker has passed. A `true` here is an over-approximation — the pair may be
    /// silent at this particular base, or the column may not be deep enough to include both
    /// — and costs one ordinary sorted column. A `false` is exact: no pair of this set's
    /// reads has both alignments still on the reference at `walker_pos`, so no two
    /// contributors can share an id.
    ///
    /// Takes `&mut self` because pruning is how the heap stays O(1) to consult.
    pub fn may_have_mate_overlap_at(&mut self, walker_pos: u32) -> bool {
        while let Some(&Reverse(overlap_end)) = self.pair_overlap_ends.peek() {
            if overlap_end < walker_pos {
                self.pair_overlap_ends.pop();
            } else {
                return true;
            }
        }
        false
    }

    /// Reads that left having never contributed anywhere — the run total, current at
    /// any point (ng's; see [`silent_exits`](Self::silent_exits)).
    pub fn silent_exits(&self) -> u64 {
        self.silent_exits
    }

    /// Reset all in-flight state. Called at chromosome boundaries.
    ///
    /// `silent_exits` survives, like `next_read_id`: it is a run total the walker reads
    /// into its summary. The reads themselves are always already gone — every caller
    /// runs [`flush_all`](Self::flush_all) first, which is where they are tallied — and
    /// the assertion says so, because clearing an occupied set here would drop those
    /// reads without counting them.
    pub fn reset(&mut self) {
        self.chain_order.clear();
        debug_assert!(
            self.reads.is_empty(),
            "reset() cleared {} reads that never went through flush_all, so their \
             silent-exit tally was lost",
            self.reads.len(),
        );
        self.reads.clear();
        self.min_alignment_end = u32::MAX;
        // Positions restart at 1 on the next chromosome, so an end recorded on this one
        // would read as a live overlap there. Nothing is lost by dropping them: the reads
        // they describe are gone.
        self.pair_overlap_ends.clear();
        // next_read_id keeps advancing — read ids stay unique
        // across the whole run, which makes log messages
        // unambiguous.
    }

    /// Start a fresh region's walk in this set — **ng's, D1.**
    ///
    /// A walker that lives for a chromosome reuses one active set across every region on
    /// it, where a walker rebuilt per region got a brand-new one. This puts the set back
    /// into the state that brand-new one had, keeping only the allocated capacity.
    ///
    /// **It differs from [`reset`](Self::reset) in the two fields that one deliberately
    /// preserves, and both differences matter.**
    ///
    /// - `silent_exits` is zeroed. It is documented there as a *run* total, which was true
    ///   while a run and a region were the same thing for this type;
    ///   `PileupGeneratorCounts::fold_region_walk` sums it **per region**, so a set that
    ///   carried it across regions would triangular-sum it by the region count.
    /// - `next_read_id` is zeroed, because a per-region walker restarted it at zero and the
    ///   ids are region-scoped anyway — the mate cross-links never outlive the region that
    ///   made them, and no id reaches an emitted locus.
    ///
    /// **There is no emptiness assertion, unlike `reset`.** A region can be abandoned
    /// mid-walk — `begin_segment` on a half-drained one — leaving reads in the set that
    /// never went through `flush_all`. Dropping them uncounted is exactly what dropping the
    /// per-region walker did, so this reproduces it rather than reporting it.
    pub fn begin_region(&mut self) {
        self.chain_order.clear();
        self.reads.clear();
        self.min_alignment_end = u32::MAX;
        self.next_read_id = 0;
        self.silent_exits = 0;
        // Same reason as in `reset`: `walker_pos` restarts at 1, so an end left here would
        // claim a live pair overlap over the new region's opening megabase.
        self.pair_overlap_ends.clear();
    }

    pub fn is_empty(&self) -> bool {
        self.reads.is_empty()
    }

    /// Every read in the set, **ascending by `read_id`**.
    pub fn iter(&self) -> impl Iterator<Item = &ActiveRead> {
        self.reads.iter()
    }

    /// The entry at `index` in iteration order — what
    /// [`ReadContribution::active_index`](super::open_record::ReadContribution::active_index)
    /// records, so the fold reaches a contributor's read with a subscript rather than a
    /// lookup.
    ///
    /// # Panics
    ///
    /// If `index` is past the end of the set. The only producer of such an index is
    /// `iter()`'s own enumeration inside the same walker step, which is why this is a
    /// subscript rather than an `Option`: a stale index means an admission or an expiry
    /// ran where none may, and returning `None` would let the fold quietly drop a read
    /// instead of saying so.
    pub fn at(&self, index: u32) -> &ActiveRead {
        &self.reads[index as usize]
    }

    /// Look up a read by `read_id`. Used by `open_record::refold_live_reads`, which knows
    /// only the ids its record has already folded, and by the active-set tests.
    ///
    /// A binary search, because the queue is ordered by `read_id`. The secondary
    /// `read_id → index` hash map this replaced had to be repaired on every admission and
    /// every expiry to stay true, and was read on a path that fires only when a record
    /// widens.
    pub fn get_by_read_id(&self, read_id: u32) -> Option<&ActiveRead> {
        let index = self
            .reads
            .binary_search_by_key(&read_id, |entry| entry.read_id)
            .ok()?;
        Some(&self.reads[index])
    }

    /// Number of reads currently in the set — the quantity the walk's
    /// admission cap is enforced against.
    ///
    /// **This is exactly the chain-id allocator's `active_count`**, which is why the
    /// walk can bound that counter without being able to read it: every read that
    /// enters here bumps it and every read that leaves here releases it. Was
    /// `#[cfg(test)]` until the walk began shedding at admission.
    pub fn len(&self) -> usize {
        self.reads.len()
    }

    /// Admit a read: assign a `read_id`, decompose its CIGAR,
    /// allocate a phase-chain id via `chain_ids`, and (if this is
    /// the second mate of a pair) cross-link `mate_read_id` with
    /// the first mate.
    /// Take the next read id without admitting a read: for a read the walk keeps only for its
    /// soft clip, which must sort among the admitted reads as it would have had it been
    /// admitted ([`partial_rescore`](super::partial_rescore), region edges).
    pub fn reserve_read_id(&mut self, read: &PreparedRead) -> Result<u32, WalkerError> {
        let read_id = self.next_read_id;
        self.next_read_id =
            self.next_read_id
                .checked_add(1)
                .ok_or_else(|| WalkerError::Internal {
                    detail: format!("active-set next_read_id overflowed u32 at {read_id}"),
                    qname: read.qname.to_string(),
                    chrom_id: read.chrom_id,
                    pos: read.alignment_start,
                })?;
        Ok(read_id)
    }

    pub fn admit(
        &mut self,
        read: PreparedRead,
        chain_ids: &mut ChainIdAllocator,
    ) -> Result<u32, WalkerError> {
        let read_id = self.next_read_id;
        // `checked_add` guards against the 4-billion-read case
        // where `next_read_id` would otherwise wrap silently in
        // release mode and collide with an active-set entry via
        // the `by_read_id` index. Implausible at routine
        // workloads but cheap to defend against.
        self.next_read_id =
            self.next_read_id
                .checked_add(1)
                .ok_or_else(|| WalkerError::Internal {
                    detail: format!("active-set next_read_id overflowed u32 at {read_id}"),
                    qname: read.qname.to_string(),
                    chrom_id: read.chrom_id,
                    pos: read.alignment_start,
                })?;

        let qname_for_register = read.qname.clone();
        let read_group_for_register = read.read_group;
        let (chain_id, partner_read_id) = chain_ids.allocate_for_read(&read)?;

        // Tell the chain-id allocator this fresh first-mate's read_id
        // (no-op when this is a second mate or solo read, since the
        // qname isn't in `pending_mates` in those cases).
        chain_ids.register_first_mate_read_id(
            read_group_for_register,
            &qname_for_register,
            read_id,
        );

        let cursor = CigarCursor::new(&read.cigar, read.alignment_start);
        let sampling_key = super::read_sampling::sampling_key(&read);

        let active = ActiveRead {
            read_id,
            read,
            cursor,
            chain_id,
            mate_read_id: partner_read_id,
            sampling_key,
            ever_contributed: Cell::new(false),
        };

        // Read off before the read moves into the queue — the pair-overlap interval below
        // needs both, and after the push they are behind an index.
        let alignment_start = active.read.alignment_start;
        let alignment_end = active.read.alignment_end;

        // `read_id` is `next_read_id` and strictly increases, so appending at the back is
        // what keeps the queue sorted — this push *is* the ordering guarantee.
        self.min_alignment_end = self.min_alignment_end.min(alignment_end);
        // The chain-ordered view of the same read — see `chain_order`. Inserted rather than
        // appended, because a second mate's id was minted before this read arrived.
        let chain_key = (chain_id, read_id);
        let chain_at = self.chain_order.partition_point(|entry| *entry < chain_key);
        self.chain_order.insert(chain_at, chain_key);
        self.reads.push_back(active);

        // If this was the second mate, also stitch the back-link on
        // the first mate's `ActiveRead` so either side can find the
        // other.
        if let Some(partner) = partner_read_id
            && let Ok(partner_index) = self
                .reads
                .binary_search_by_key(&partner, |entry| entry.read_id)
        {
            self.reads[partner_index].mate_read_id = Some(read_id);

            // **The one moment a pair is knowable, so the one moment to price it.**
            // Reads arrive in coordinate order, so this read starts at or after its
            // partner and the two alignments intersect on
            // `[alignment_start, min(both ends)]`. Recording that end is what lets
            // every column outside it skip the per-column search for a shared chain
            // id ([`may_have_mate_overlap_at`](Self::may_have_mate_overlap_at)).
            //
            // The interval's *start* needs no recording: admission happens only once the
            // walker has reached this read's `alignment_start`, so the pair is already
            // inside its overlap when the entry is pushed, and a read contributes to no
            // column before it is admitted.
            let overlap_end = alignment_end.min(self.reads[partner_index].read.alignment_end);
            if overlap_end >= alignment_start {
                self.pair_overlap_ends.push(Reverse(overlap_end));
            }
        }

        Ok(read_id)
    }

    /// Drop reads whose alignment ends before `walker_pos`. For
    /// each dropped read, release its phase-chain bookkeeping and
    /// update the secondary index.
    pub fn expire_passed(
        &mut self,
        walker_pos: u32,
        chain_ids: &mut ChainIdAllocator,
        mut retained: Option<&mut VecDeque<RetainedRead>>,
    ) -> Result<(), WalkerError> {
        // Front to back, removing in place, so the survivors keep their relative order and
        // the queue is still ascending by `read_id` afterwards. `VecDeque::remove` shifts
        // whichever side of the removal point is shorter, and reads expire in very nearly
        // the order they arrived, so the removal point is at or near the front and the
        // shift is short or absent — `remove(0)` only steps the head pointer.
        //
        // Single-fold-per-(record, read) is enforced by `OpenPileupRecord.folded_reads`,
        // not by per-read state here — the lazy CIGAR cursor is stateless.
        //
        // The `pending_mates` entry (if any) stays alive here: pair tracking is governed
        // by `mate_lookup_window`, not by active-set residence. The chain-id allocator's
        // `evict_stale_pending` walks the map on every subsequent `allocate_for_read` and
        // drops entries whose `seen_at` is past the window.
        //
        // **The scan only runs when something can leave.** `min_alignment_end` is the
        // earliest position any read in the set still reaches, so below it the answer is
        // "nothing expires" and the set is not touched at all. At 30× that is three
        // positions in four.
        if self.min_alignment_end >= walker_pos {
            return Ok(());
        }
        let mut next_min = u32::MAX;
        let mut i = 0usize;
        while i < self.reads.len() {
            let alignment_end = self.reads[i].read.alignment_end;
            if alignment_end >= walker_pos {
                next_min = next_min.min(alignment_end);
                i += 1;
                continue;
            }
            // PANIC-FREE: `i` is below `len` on the line above.
            let leaving = self.reads.remove(i).expect("index checked against len");
            self.forget_chain_order(leaving.chain_id, leaving.read_id);
            chain_ids.note_read_exit(leaving.read.chrom_id, walker_pos)?;
            if !leaving.ever_contributed.get() {
                self.silent_exits += 1;
            }
            // The clip rule keeps a read that left, for loci that close after it did — and
            // only a read with a soft clip, the only kind it can use.
            if let Some(retained) = retained.as_deref_mut()
                && super::partial_rescore::has_soft_clip(&leaving.read)
            {
                retained.push_back(RetainedRead::new(
                    leaving.read_id,
                    leaving.chain_id,
                    leaving.read,
                ));
            }
        }
        self.min_alignment_end = next_min;
        Ok(())
    }

    /// Drop every read unconditionally — used at chromosome
    /// boundaries and end-of-input. Releases each read's
    /// active-count slot. `walker_pos` is the walker's current
    /// locus, used only to populate `WalkerError::Internal`'s
    /// context fields if a release ever hits the panic-free path
    /// (Mi2).
    pub fn flush_all(
        &mut self,
        chain_ids: &mut ChainIdAllocator,
        walker_pos: u32,
    ) -> Result<(), WalkerError> {
        self.chain_order.clear();
        while let Some(active) = self.reads.pop_back() {
            // `pending_mates` is cleaned up by the chain-id allocator's
            // `reset()` call (which `walker::flush_chromosome_into`
            // makes right after this method); we don't touch it
            // here.
            let chrom_id = active.read.chrom_id;
            chain_ids.note_read_exit(chrom_id, walker_pos)?;
            if !active.ever_contributed.get() {
                self.silent_exits += 1;
            }
        }
        self.min_alignment_end = u32::MAX;
        Ok(())
    }

    /// **ng's, added by the depth-cap change** — the held read the ceiling should give
    /// up first, as `(sampling key, read_id)`, or `None` on an empty set.
    ///
    /// "First" means **largest sampling key**: [`read_sampling`](super::read_sampling)
    /// keeps the smallest, so the largest is the one furthest from being kept. The
    /// `read_id` is carried out with it as the eviction handle, and breaks ties in the
    /// key so two reads that hash alike are still ordered by something deterministic.
    ///
    /// **It scans the stored keys, and keeps no heap ordered by key.** A heap would cost
    /// every admission and expiry for a decision that concerns almost no read: the
    /// ceiling binds at 17 reads in 100,000 even at ~130× coverage, and at the ceiling
    /// this module now ships it binds on no real fixture at all. The scan is O(held), with
    /// no hashing (each read's key is computed once, at admission), and runs only when the
    /// set is full, which is the same condition that used to make the walk refuse the
    /// read outright.
    pub fn worst_sampling_key(&self) -> Option<(u64, u32)> {
        self.reads
            .iter()
            .map(|active| (active.sampling_key, active.read_id))
            .max()
    }

    /// **ng's, added by the depth-cap change** — remove one held read by id, releasing
    /// its active-count slot, and say whether it was there.
    ///
    /// **This is an early [`expire_passed`](Self::expire_passed), and deliberately not
    /// more than one.** The state it leaves behind — a read that folded into open
    /// records and is no longer in the set — is the state every read reaches anyway the
    /// moment the walker passes its end while a record it folded into is still open, and
    /// `refold_live_reads` has always handled it by skipping the read. So eviction adds
    /// no case to the fold; it only makes an ordinary case arrive sooner.
    ///
    /// **It does not count towards `silent_exits`.** That tally means "admitted, walked
    /// over its whole footprint, and never once contributed" — a read whose bases are
    /// all `N`. A read the ceiling took back was never walked over its footprint, so
    /// filing it there would say something untrue about the reads. The walk counts it
    /// under `reads_evicted_at_ceiling` instead.
    /// **The removal has to preserve the queue's order**, so it is `VecDeque::remove`
    /// rather than the `swap_remove` this method was first written against. The ordered
    /// queue is what lets `get_by_read_id`, `admit`'s partner lookup and the fold table's
    /// `locate()` be binary searches; a swap here would break all three, and silently —
    /// the searches would simply start missing reads.
    ///
    /// **`min_alignment_end` is deliberately left alone.** It is a lower bound on the
    /// earliest end still held, and removing a read can only push the true minimum
    /// later, so a stale value makes `expire_passed` run its scan when it need not have.
    /// That is slower and never wrong, and the alternative — rescanning the set to
    /// recompute the minimum — would put an O(held) pass on the eviction path for no
    /// correctness gain. The same reasoning covers `pair_overlap_ends`: an evicted
    /// read's pair entry stays in the heap, and a stale entry can only stop the
    /// mate-overlap skip firing, never lose a reconciliation.
    pub fn evict_by_read_id(
        &mut self,
        read_id: u32,
        chain_ids: &mut ChainIdAllocator,
        walker_pos: u32,
    ) -> Result<bool, WalkerError> {
        let Ok(idx) = self
            .reads
            .binary_search_by_key(&read_id, |entry| entry.read_id)
        else {
            return Ok(false);
        };
        let chrom_id = self.reads[idx].read.chrom_id;
        chain_ids.note_read_exit(chrom_id, walker_pos)?;
        // PANIC-FREE: `idx` came from a successful binary search over this queue.
        let removed = self.reads.remove(idx).expect("index found by search");
        self.forget_chain_order(removed.chain_id, removed.read_id);
        Ok(true)
    }
}

impl ActiveReads {
    /// Drop one read's entry from [`chain_order`](Self::chain_order).
    ///
    /// Every live read has exactly one entry and its key is unique, so the search finds it;
    /// the `if let` is what keeps a lost entry a wrong order rather than a panic, and the
    /// debug assertion below is where it is caught in a test walk.
    fn forget_chain_order(&mut self, chain_id: ChainId, read_id: u32) {
        let found = self.chain_order.binary_search(&(chain_id, read_id));
        debug_assert!(
            found.is_ok(),
            "read {read_id} left the active set with no entry in the chain-ordered index",
        );
        if let Ok(at) = found {
            self.chain_order.remove(at);
        }
    }
}

impl Default for ActiveReads {
    fn default() -> Self {
        Self::new()
    }
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::bam::alignment_input::CigarOp;
    use crate::types::ReadGroupId;

    fn solo_read(qname: &str, chrom_id: u32, alignment_start: u32, span: u32) -> PreparedRead {
        PreparedRead {
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            shift_lowered: Vec::new(),
            chrom_id,
            alignment_start,
            alignment_end: alignment_start + span - 1,
            cigar: vec![CigarOp::Match(span)],
            seq: vec![b'A'; span as usize],
            bq_baq: vec![30; span as usize],
            mq_log_err: -3.0,
            mapq: 60,
            is_reverse_strand: false,
            qname: Arc::from(qname),
            mate_role: super::super::MateRole::Solo,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            read_group: ReadGroupId(0),
        }
    }

    fn paired_read(
        qname: &str,
        is_first_mate: bool,
        alignment_start: u32,
        span: u32,
    ) -> PreparedRead {
        let mut r = solo_read(qname, 0, alignment_start, span);
        r.mate_role = if is_first_mate {
            super::super::MateRole::FirstOfPair
        } else {
            super::super::MateRole::SecondOfPair
        };
        r
    }

    #[test]
    fn admit_assigns_increasing_read_ids() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        let r0 = s.admit(solo_read("a", 0, 100, 50), &mut a).unwrap();
        let r1 = s.admit(solo_read("b", 0, 110, 50), &mut a).unwrap();
        let r2 = s.admit(solo_read("c", 0, 120, 50), &mut a).unwrap();
        assert_eq!((r0, r1, r2), (0, 1, 2));
    }

    #[test]
    fn secondary_index_maps_read_id_to_correct_entry() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        s.admit(solo_read("a", 0, 100, 50), &mut a).unwrap();
        let r1 = s.admit(solo_read("b", 0, 110, 50), &mut a).unwrap();
        let entry = s.get_by_read_id(r1).expect("must find by id");
        assert_eq!(entry.read.qname.as_ref(), "b");
    }

    /// **The chain-ordered index holds every live read, once, ascending** — through the one
    /// arrival that makes it more than an append.
    ///
    /// A second mate takes the chain id its first mate was given, so the pair's id is older
    /// than every id minted since. Here the pair is split by two solo reads: the second mate
    /// is admitted fourth and its entry belongs second. An index that appended instead of
    /// inserting would leave it last, and every observation the ordinary-column lane fills
    /// from it would come out unordered.
    #[test]
    fn the_chain_ordered_index_holds_every_live_read_once_ascending() {
        let mut set = ActiveReads::new();
        let mut chain_ids = ChainIdAllocator::new();
        set.admit(paired_read("pair", true, 100, 50), &mut chain_ids)
            .unwrap();
        set.admit(solo_read("solo_a", 0, 110, 50), &mut chain_ids)
            .unwrap();
        set.admit(solo_read("solo_b", 0, 120, 50), &mut chain_ids)
            .unwrap();
        set.admit(paired_read("pair", false, 130, 50), &mut chain_ids)
            .unwrap();

        let order = set.chain_order();
        assert_eq!(order.len(), set.len(), "one entry per live read");
        assert!(
            order.windows(2).all(|w| w[0] < w[1]),
            "the index is not ascending: {order:?}",
        );
        let pair_id = set
            .get_by_read_id(0)
            .expect("the first mate is live")
            .chain_id;
        assert_eq!(
            order.iter().filter(|(chain, _)| *chain == pair_id).count(),
            2,
            "both mates of one pair are in the index under the pair's one chain id: {order:?}",
        );

        // The two solo reads end at 159 and 169; the pair's mates end at 149 and 179.
        set.expire_passed(165, &mut chain_ids, None).unwrap();
        let order = set.chain_order();
        assert_eq!(order.len(), set.len(), "one entry per surviving read");
        assert!(
            order.windows(2).all(|w| w[0] < w[1]),
            "the index is not ascending after an expiry: {order:?}",
        );
        for entry in set.iter() {
            assert!(
                order.contains(&(entry.chain_id, entry.read_id)),
                "read {} survived the expiry with no entry in the index: {order:?}",
                entry.read_id,
            );
        }
    }

    #[test]
    fn expire_passed_drops_only_reads_behind_walker() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        let _r0 = s.admit(solo_read("short", 0, 100, 10), &mut a).unwrap(); // ends 109
        let r1 = s.admit(solo_read("long", 0, 100, 200), &mut a).unwrap(); // ends 299
        // Move walker to 150 — short is past, long still active.
        s.expire_passed(150, &mut a, None).unwrap();
        assert_eq!(s.len(), 1);
        assert!(s.get_by_read_id(r1).is_some());
    }

    #[test]
    fn expire_uses_swap_remove_and_keeps_index_consistent() {
        // Admit three reads. Expire the middle one (walker between
        // the second's end and the third's end). Verify the index
        // still resolves the remaining two correctly.
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        let r0 = s.admit(solo_read("a", 0, 100, 1000), &mut a).unwrap(); // ends 1099
        let _r1 = s.admit(solo_read("b", 0, 100, 50), &mut a).unwrap(); // ends 149
        let r2 = s.admit(solo_read("c", 0, 100, 1000), &mut a).unwrap(); // ends 1099

        s.expire_passed(200, &mut a, None).unwrap();
        assert_eq!(s.len(), 2, "middle read expired");
        assert_eq!(
            s.get_by_read_id(r0).map(|r| r.read.qname.as_ref()),
            Some("a")
        );
        assert_eq!(
            s.get_by_read_id(r2).map(|r| r.read.qname.as_ref()),
            Some("c")
        );
    }

    #[test]
    fn paired_reads_get_mate_read_id_cross_links() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        let m1 = s.admit(paired_read("p", true, 100, 50), &mut a).unwrap();
        let m2 = s.admit(paired_read("p", false, 130, 50), &mut a).unwrap();
        // Both mates should now reference each other.
        assert_eq!(s.get_by_read_id(m1).unwrap().mate_read_id, Some(m2));
        assert_eq!(s.get_by_read_id(m2).unwrap().mate_read_id, Some(m1));
    }

    /// The predicate the per-column mate-overlap skip reads. It must answer `true`
    /// **everywhere the two alignments both cover**, one position at a time — a `false`
    /// inside that span is a lost reconciliation.
    #[test]
    fn a_pair_is_visible_at_every_position_its_two_alignments_share() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        // 100..149 and 130..179 — they share 130..149.
        s.admit(paired_read("p", true, 100, 50), &mut a).unwrap();
        s.admit(paired_read("p", false, 130, 50), &mut a).unwrap();
        for pos in 100..=149 {
            assert!(
                s.may_have_mate_overlap_at(pos),
                "the pair is still on the reference at {pos}",
            );
        }
        assert!(
            !s.may_have_mate_overlap_at(150),
            "the first mate's alignment ended at 149, so nothing can share a chain id now",
        );
    }

    /// The case the skip exists for: mates that do not reach each other. Nothing is
    /// recorded at all, so every column of the walk takes the cheap exit.
    #[test]
    fn mates_whose_alignments_do_not_meet_are_never_visible() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        // 100..149 and 200..249 — disjoint.
        s.admit(paired_read("p", true, 100, 50), &mut a).unwrap();
        s.admit(paired_read("p", false, 200, 50), &mut a).unwrap();
        for pos in [100u32, 149, 150, 200, 249, 250] {
            assert!(
                !s.may_have_mate_overlap_at(pos),
                "the mates never share a position, so none can be claimed at {pos}",
            );
        }
    }

    /// Positions restart at 1 in a new region, so an overlap recorded in the old one would
    /// read as live over the new region's opening bases — the skip would simply stop
    /// firing there, which costs time rather than correctness, but the state is wrong.
    #[test]
    fn a_region_boundary_forgets_the_previous_region_s_pair_overlaps() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        s.admit(paired_read("p", true, 1_000_000, 50), &mut a)
            .unwrap();
        s.admit(paired_read("p", false, 1_000_000, 50), &mut a)
            .unwrap();
        assert!(s.may_have_mate_overlap_at(1_000_000));
        s.begin_region();
        assert!(
            !s.may_have_mate_overlap_at(1),
            "the new region's first column inherited the old region's overlap",
        );
    }

    #[test]
    fn flush_all_drops_every_active_read() {
        let mut s = ActiveReads::new();
        let mut a = ChainIdAllocator::new();
        for i in 0..5 {
            s.admit(solo_read(&format!("r{i}"), 0, 100, 50), &mut a)
                .unwrap();
        }
        assert_eq!(s.len(), 5);
        s.flush_all(&mut a, 200).unwrap();
        assert!(s.is_empty());
    }
}
