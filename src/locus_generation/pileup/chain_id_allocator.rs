//! Phase-chain identifier allocator: hands out a fresh, never-reused
//! `u64` to each read (or read pair).
//!
//! See `doc/devel/specs/phase_chain.md`. One read (or one read pair, with
//! mates collapsed via `pending_mates`) gets one identifier. The
//! identifier space is per-`.psp` file, monotonically allocated from
//! zero, and never recycled. Overflow at `u64::MAX + 1` is caught and
//! surfaced as [`WalkerError::ChainIdSpaceExhausted`] — see
//! `ia/feature_implementation_plans/unique_chain_ids.md` §"Overflow
//! guard".
//!
//! With unique ids there is no chain lifecycle to track downstream:
//! the per-record new/expired chain markers and the writer-side
//! active-set bookkeeping are gone. The allocator's remaining
//! responsibilities are (a) minting the id, (b) collapsing a read
//! pair onto one id via the `pending_mates` map, and (c) defending
//! against pathological depth via the `max_active_reads` cap that
//! lives on the walker side.
//!
//! The cap on *concurrent active reads* (`WalkerConfig::max_active_reads`)
//! is enforced here as a defensive check: if the number of active reads
//! ever exceeds the cap, [`WalkerError::ActiveReadsExhausted`] surfaces.
//! The cap is independent of, and far smaller than, the `u64`
//! identifier space.
//!
//! # ng's, from the depth-cap change of 2026-08-05 — released from `copy_fidelity.rs`
//!
//! This file was byte-for-byte production's until the owner lifted the pin
//! (*"You might copy any file from production and then change it. ng is destined to
//! replace production in the near future."*). Two constants moved and one counter
//! is new; nothing else here is ng's.
//!
//! - [`DEFAULT_MAX_ACTIVE_READS`] rose from 4,096 to 32,768. At 4,096 the walk was
//!   **refusing reads at the door** on ordinary whole-genome data — 19,725 of
//!   113,629,764 on one tomato chromosome — which left positions covered by fewer
//!   reads than the BAM had for them. That is the behaviour the owner called wrong.
//! - [`MAX_PENDING_MATES`] rose from 10,000 to 1,000,000, because at 4,096 held reads
//!   the old value could not be reached and at 32,768 it can. It is still a defence
//!   against a malformed BAM, just one sized for the walk that now exists.
//! - [`ChainIdAllocatorCounters::pending_mates_high_water`] is new, so the headroom
//!   above is a measured number rather than an assumed one.

use std::collections::VecDeque;
use std::sync::Arc;

use ahash::AHashMap;

use crate::types::{ChainId, ReadGroupId};

use super::PreparedRead;
use super::errors::WalkerError;

/// Default value for [`WalkerConfig::max_active_reads`]: hard cap on
/// the number of concurrently-active reads. Bounds *concurrent active
/// reads*, not the chain id namespace (chain ids are unique `u64`s,
/// never recycled).
///
/// [`WalkerConfig::max_active_reads`]: super::WalkerConfig::max_active_reads
pub const DEFAULT_MAX_ACTIVE_READS: u32 = 32_768;

/// Hard cap on the number of entries the `pending_mates` map will
/// hold at any time. Exceeding it surfaces as
/// [`WalkerError::PendingMatesExhausted`].
///
/// The map's natural bound under `evict_stale_pending` is
/// `(orphans per bp) × mate_lookup_window`. At realistic 30× coverage
/// with ~5 % orphan rate and a 10 kb window, peak is ~100 entries.
/// Even on pessimistic 300× coverage with 50 % orphans the peak sits
/// around 10 k. This cap catches truly malformed inputs (e.g.
/// a BAM where every paired read carries the FirstOfPair flag and no
/// second mate ever arrives) without firing on real data. Bumping
/// the constant if `mate_lookup_window` is configured much higher
/// for long-insert libraries is a one-line change.
///
/// **ng raised it from 10,000 to 1,000,000 on 2026-08-05.** While the walk held at
/// most 4,096 reads the old value was out of reach, and `PileupGeneratorConfig`
/// recorded that raising the hold ceiling past ~10,000 would put the walk straight
/// back into a hard `PendingMatesExhausted`. The hold ceiling is now 32,768, so the
/// old value is reachable and would have converted a deep region from a bad sample
/// into an aborted run. The real headroom is measured, not assumed:
/// [`ChainIdAllocatorCounters::pending_mates_high_water`] reports it, and on the
/// deepest real fixture available (~130× tomato `SL4.0ch01`, 113 M reads) it is
/// reported in `depth_cap.md`.
pub const MAX_PENDING_MATES: usize = 1_000_000;

/// Fraction of the active-read cap at which the allocator emits a
/// one-shot soft warning. Lets the user spot a pathological-coverage
/// region before the walk starts giving held reads up.
fn high_water_warn_threshold(cap: u32) -> u32 {
    cap.saturating_mul(3) / 4
}

/// State the allocator holds for a first mate whose partner has not
/// yet been admitted: which chain id was issued, the first mate's
/// `read_id` so the active-set admission code can link
/// `mate_read_id`, and where the first mate was seen so we can
/// evict stale entries past the lookup window.
/// **What pairs two mates: their read group and their name** (read phase spec §2.1). A name alone
/// is unique only within one library: a sample whose psp holds two libraries that reuse a read name
/// inside the mate window would otherwise give two molecules one chain id, which read-backed phase
/// would take for one fragment. The cost is that a pair whose two mates carry different `RG` tags,
/// legal input, is no longer paired: two reads, a loss of evidence rather than a false link.
type MateKey = (ReadGroupId, Arc<str>);

#[derive(Debug, Clone, Copy)]
pub struct PendingMate {
    pub chain_id: ChainId,
    pub first_mate_read_id: u32,
    /// Which registration this entry is, counted from the allocator's birth.
    ///
    /// **It exists to tell one registration of a qname from another**, which matters only
    /// because [`ChainIdAllocator::pending_order`] names entries by qname and a file may
    /// register the same qname twice — a completed pair, then another read with the same
    /// name. Without it the first registration's queue slot would evict the second one
    /// early, and its second mate would get a fresh chain id instead of pairing: wrong
    /// output, silently, on input that is merely malformed rather than unreadable.
    serial: u64,
}

/// One registration's place in [`ChainIdAllocator::pending_order`].
#[derive(Debug)]
struct PendingOrder {
    /// The alignment start the first mate was registered at — the queue's ordering key.
    seen_at: u32,
    /// Which registration this is, so a slot left behind by a second mate, or by an earlier
    /// registration of the same qname, is recognised and skipped. See [`PendingMate::serial`].
    serial: u64,
    key: MateKey,
}

#[derive(Debug)]
pub struct ChainIdAllocator {
    /// Next never-used chain id. Incremented on every fresh
    /// allocation via [`checked_add`](u64::checked_add) so silent
    /// wrap to zero is impossible — overflow surfaces as
    /// [`WalkerError::ChainIdSpaceExhausted`].
    next_id: u64,
    /// Count of currently-active reads. Bumped on every successful
    /// fresh allocation, decremented in [`Self::note_read_exit`].
    /// Enforced against `max_active_reads` to surface
    /// `ActiveReadsExhausted` before pathological-depth regions
    /// blow up memory.
    active_count: u32,
    /// First mates whose partner has not yet arrived. Sized for
    /// genuinely-pending pairs only — solo reads
    /// (`MateRole::Solo`) never enter this map.
    pending_mates: AHashMap<MateKey, PendingMate>,
    /// **The order [`pending_mates`](Self::pending_mates) was registered in, so that dropping
    /// the stale ones pops rather than scans.**
    ///
    /// Eviction used to be an `AHashMap::retain` over the whole map, run once per admitted
    /// read — and the map holds every first mate still inside the 10 kb lookup window, which
    /// on a 104× sample is thousands of entries. That is a full scan per read, and it was
    /// **11.3% of the walking thread**, 4.2 s of a 37 s run over 10 Mb of tomato chromosome 1.
    ///
    /// Reads arrive sorted by alignment start (`WalkerState::admit_read` refuses one that does
    /// not), and an entry's `seen_at` **is** its read's alignment start, so this queue is
    /// non-decreasing in `seen_at` by construction. Everything stale is therefore at the front,
    /// and eviction stops at the first entry that is not.
    ///
    /// **It holds entries the map no longer has**, because a second mate removes its partner
    /// from the map and not from here. Those are skipped when they reach the front, which is
    /// what `serial` is for. They cost the queue's length rather than the map's, and the window
    /// bounds both.
    pending_order: VecDeque<PendingOrder>,
    /// The serial the next registration gets — see [`PendingMate::serial`].
    next_pending_serial: u64,
    /// Bookkeeping for the run summary.
    counters: ChainIdAllocatorCounters,
    /// Set the first time the active-read count reaches
    /// `high_water_warn_threshold(max_active_reads)`. Idempotent
    /// within a run — and because `reset` (called at chromosome
    /// boundaries) deliberately preserves it, the warning fires
    /// at most once per run rather than once per chromosome.
    high_water_warned: bool,
    /// Hard cap on concurrent active reads.
    max_active_reads: u32,
    /// Per-instance pending-mate lookup window, mirrors
    /// `WalkerConfig::mate_lookup_window`.
    mate_lookup_window: u32,
    /// Per-instance pending-mates cap. Initialised from
    /// [`MAX_PENDING_MATES`]; tests can lower it via the
    /// `#[cfg(test)]` constructor so the cap path is reachable
    /// without inserting 10 000 qnames.
    pending_mates_cap: usize,
}

/// The fields of a [`ChainIdAllocator`] that [`reset`](ChainIdAllocator::reset) preserves —
/// see [`ChainIdAllocator::kept_across_regions`].
#[derive(Debug, Clone, Copy)]
pub struct KeptAcrossRegions {
    next_id: u64,
    next_pending_serial: u64,
    counters: ChainIdAllocatorCounters,
    high_water_warned: bool,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct ChainIdAllocatorCounters {
    /// Number of fresh chain ids minted (i.e., `next_id`
    /// increments). Second-mate allocations do not count.
    pub chain_allocations: u64,
    /// Peak observed value of `active_count` during the run.
    pub active_reads_high_water: u32,
    /// Number of first mates whose partner never arrived within
    /// `mate_lookup_window` and were evicted from `pending_mates`.
    pub mate_lookup_evictions: u64,
    /// **ng's** — the largest the `pending_mates` map ever got, so the headroom under
    /// [`MAX_PENDING_MATES`] is a number somebody has read rather than a number
    /// somebody has reasoned about. Updated on insertion only, which is the only
    /// place the map grows.
    pub pending_mates_high_water: u32,
}

impl ChainIdAllocator {
    /// Construct with the default cap and lookup window. Used by
    /// tests; production code calls [`ChainIdAllocator::with_caps`]
    /// from `walker::run`.
    #[cfg(test)]
    pub fn new() -> Self {
        Self::with_caps(DEFAULT_MAX_ACTIVE_READS, super::DEFAULT_MATE_LOOKUP_WINDOW)
    }

    /// Construct with explicit caps. `max_active_reads` is the
    /// hard cap on concurrent reads; `mate_lookup_window` is the
    /// pending-mate eviction distance.
    pub fn with_caps(max_active_reads: u32, mate_lookup_window: u32) -> Self {
        Self {
            next_id: 0,
            active_count: 0,
            pending_mates: AHashMap::new(),
            pending_order: VecDeque::new(),
            next_pending_serial: 0,
            counters: ChainIdAllocatorCounters::default(),
            high_water_warned: false,
            max_active_reads,
            mate_lookup_window,
            pending_mates_cap: MAX_PENDING_MATES,
        }
    }

    /// Test-only constructor that seeds [`Self::next_id`] near the
    /// `u64` ceiling so the overflow-guard tests can exercise the
    /// `ChainIdSpaceExhausted` path without literally allocating
    /// 2⁶⁴ chains.
    #[cfg(test)]
    pub(crate) fn with_next_id_for_testing(start: u64) -> Self {
        Self {
            next_id: start,
            ..Self::new()
        }
    }

    /// Test-only constructor that lowers the pending-mates cap to
    /// `cap` so the `PendingMatesExhausted` path is reachable
    /// without inserting `MAX_PENDING_MATES` qnames.
    #[cfg(test)]
    pub(crate) fn with_pending_mates_cap_for_testing(cap: usize) -> Self {
        Self {
            pending_mates_cap: cap,
            ..Self::new()
        }
    }

    /// **The id the next fresh read will get** — at a walked region's opening, that region's first
    /// id, which a minted record carries as `chain_id_base` (read phase spec §2.4).
    pub fn next_chain_id(&self) -> u64 {
        self.next_id
    }

    /// Reset to the initial state. Called at chromosome boundaries
    /// (chains do not span chromosomes per
    /// `doc/devel/specs/per_sample_pileup.md` §"Phase chain
    /// identifiers"). `next_id` is *not* reset — chain ids stay
    /// unique across the whole file.
    pub fn reset(&mut self) {
        self.active_count = 0;
        self.pending_mates.clear();
        // Cleared with the map it names, or its stale entries would evict the next
        // chromosome's registrations by qname.
        self.pending_order.clear();
        // counters, high_water_warned, max_active_reads,
        // mate_lookup_window, and crucially next_id are preserved
        // across chromosome resets — they are file-scoped.
    }

    /// **Everything [`reset`](Self::reset) keeps** — the part of the allocator that outlives a
    /// region, taken so that a walk whose records nobody keeps can be undone
    /// ([`restore_kept_across_regions`](Self::restore_kept_across_regions)).
    ///
    /// What it is for: the census walks the bases beside each repeat through the main walk's
    /// generator, for the census alone (`PileupGenerator::begin_census_only_segment`). Those
    /// regions must leave no trace in what the main walk writes, and the chain ids are the one
    /// thing a region's walk carries into the next one: without the restore, every record after
    /// the first census-only region would carry different ids.
    pub fn kept_across_regions(&self) -> KeptAcrossRegions {
        KeptAcrossRegions {
            next_id: self.next_id,
            next_pending_serial: self.next_pending_serial,
            counters: self.counters,
            high_water_warned: self.high_water_warned,
        }
    }

    /// Put back what [`kept_across_regions`](Self::kept_across_regions) took, as if the walks
    /// since had not happened. The per-region state — active count, pending mates — is left for
    /// the next region's [`reset`](Self::reset), which every region's start runs.
    pub fn restore_kept_across_regions(&mut self, kept: KeptAcrossRegions) {
        let KeptAcrossRegions {
            next_id,
            next_pending_serial,
            counters,
            high_water_warned,
        } = kept;
        self.next_id = next_id;
        self.next_pending_serial = next_pending_serial;
        self.counters = counters;
        self.high_water_warned = high_water_warned;
    }

    /// Allocate a chain id for an entering read.
    ///
    /// - First mate of a pair (`mate_role.is_paired()` true, qname
    ///   not in `pending_mates`): mint a fresh id and register the
    ///   qname. `active_count` is incremented once.
    /// - Second mate (qname found in `pending_mates`): reuse the
    ///   first mate's id; the pair shares one chain. `active_count`
    ///   is bumped a second time because both mates are now
    ///   simultaneously in the active set.
    /// - Solo read (`MateRole::Solo`): mint a fresh id; `active_count`
    ///   is incremented once.
    ///
    /// Returns `(chain_id, first_mate_read_id_if_pairing)` — the
    /// second value is `Some` only on the second-mate path, so the
    /// caller can fill `mate_read_id` cross-references in the
    /// active set.
    pub fn allocate_for_read(
        &mut self,
        read: &PreparedRead,
    ) -> Result<(ChainId, Option<u32>), WalkerError> {
        // Garbage-collect stale pending-mate entries before any
        // allocation; otherwise a long pileup of unmatched first
        // mates can grow the map until memory pressure forces a
        // hard error.
        self.evict_stale_pending(read.alignment_start);

        if read.mate_role.is_paired()
            && let Some(pending) = self
                .pending_mates
                .remove(&(read.read_group, read.qname.clone()))
        {
            // Second mate of a known pair — reuse the id. We do
            // bump `active_count` here because both mates now sit
            // simultaneously in the active set; the cap protects
            // against pathological per-position depth, not against
            // distinct chain ids.
            self.bump_active_count(read.chrom_id, read.alignment_start)?;
            self.maybe_warn_high_water(read.chrom_id, read.alignment_start);
            return Ok((pending.chain_id, Some(pending.first_mate_read_id)));
        }

        // Fresh allocation: bump active_count first (so the cap
        // surfaces before we mint a new id we'd then have to roll
        // back), then mint.
        self.bump_active_count(read.chrom_id, read.alignment_start)?;
        let chain_id = self.next_id;
        // Bump next_id with overflow check. `2^64` chain ids per
        // .psp file is astronomically beyond any realistic
        // workload, but silent wrap-around would silently merge
        // two distinct molecules into one chain id with no way to
        // detect the collision after the fact — see
        // `ia/feature_implementation_plans/unique_chain_ids.md`
        // §"Overflow guard".
        self.next_id = self
            .next_id
            .checked_add(1)
            .ok_or(WalkerError::ChainIdSpaceExhausted {
                chrom_id: read.chrom_id,
                pos: read.alignment_start,
            })?;
        self.counters.chain_allocations += 1;
        self.maybe_warn_high_water(read.chrom_id, read.alignment_start);

        if read.mate_role.is_paired() {
            // Defensive cap on the pending-mates map size. The
            // `evict_stale_pending` call at the top of every
            // `allocate_for_read` already bounds the map via the
            // mate-lookup window, so under realistic workloads
            // this check never fires. It catches truly malformed
            // inputs (every paired read flagged FirstOfPair with
            // no SecondOfPair ever arriving) before they consume
            // meaningful memory.
            if self.pending_mates.len() >= self.pending_mates_cap {
                return Err(WalkerError::PendingMatesExhausted {
                    cap: self.pending_mates_cap,
                    chrom_id: read.chrom_id,
                    pos: read.alignment_start,
                });
            }
            let serial = self.next_pending_serial;
            self.next_pending_serial += 1;
            self.pending_mates.insert(
                (read.read_group, read.qname.clone()),
                PendingMate {
                    chain_id,
                    first_mate_read_id: 0, // caller fills via `register_first_mate_read_id`
                    serial,
                },
            );
            // The second `Arc` bump this registration costs, and the whole price of the
            // queue. Against a scan of the map per read it is not close.
            self.pending_order.push_back(PendingOrder {
                seen_at: read.alignment_start,
                serial,
                key: (read.read_group, read.qname.clone()),
            });
            // **ng's.** Read after the insert, so the number reported is a size the map
            // actually reached rather than the size it was about to reach.
            let held = self.pending_mates.len() as u32;
            if held > self.counters.pending_mates_high_water {
                self.counters.pending_mates_high_water = held;
            }
        }

        Ok((chain_id, None))
    }

    /// Update a freshly-registered first mate's `PendingMate` entry
    /// with its assigned `read_id`. Called by the active-set
    /// admission code right after it has decided the new read's
    /// `read_id`.
    pub fn register_first_mate_read_id(
        &mut self,
        read_group: ReadGroupId,
        qname: &Arc<str>,
        first_mate_read_id: u32,
    ) {
        if let Some(entry) = self.pending_mates.get_mut(&(read_group, qname.clone())) {
            entry.first_mate_read_id = first_mate_read_id;
        }
    }

    /// Note that a read has exited the active set: decrement the
    /// active-read count. With unique chain ids the act of expiring
    /// a read no longer touches a chain id namespace — the id stays
    /// unique for the file — so this is just refcount-style
    /// bookkeeping for the active-read cap.
    ///
    /// `chrom_id` and `pos` are only consulted on the error path:
    /// they populate `WalkerError::Internal`'s context fields if the
    /// active-read count is asked to go below zero.
    pub fn note_read_exit(&mut self, chrom_id: u32, pos: u32) -> Result<(), WalkerError> {
        if self.active_count == 0 {
            return Err(WalkerError::Internal {
                detail: "note_read_exit called with active_count already zero".to_string(),
                qname: String::new(),
                chrom_id,
                pos,
            });
        }
        self.active_count -= 1;
        Ok(())
    }

    pub fn counters(&self) -> ChainIdAllocatorCounters {
        self.counters
    }

    /// Bump the active-read count and surface
    /// [`WalkerError::ActiveReadsExhausted`] if the new value would
    /// exceed the cap. Track the high-water mark.
    fn bump_active_count(&mut self, chrom_id: u32, pos: u32) -> Result<(), WalkerError> {
        if self.active_count >= self.max_active_reads {
            return Err(WalkerError::ActiveReadsExhausted {
                cap: self.max_active_reads,
                chrom_id,
                pos,
            });
        }
        self.active_count += 1;
        if self.active_count > self.counters.active_reads_high_water {
            self.counters.active_reads_high_water = self.active_count;
        }
        Ok(())
    }

    /// Emit a one-shot soft warning the first time `active_count`
    /// crosses 75 % of the configured ceiling, naming the region so a
    /// pathological pile-up is visible while the run is still alive.
    ///
    /// **ng rewrote what it says** (depth-cap change, 2026-08-05).
    /// Production's wording is *"the run will fail with
    /// ActiveReadsExhausted"*, which was true of production and has
    /// not been true of ng since the walk started answering a full
    /// set by giving a read back instead of aborting. Leaving it
    /// would have told an operator to expect a crash and hidden the
    /// thing that does happen — reads dropping out of the evidence,
    /// which is silent unless something says so.
    ///
    /// **It names no setting to raise, because there is none** (2026-11-26).
    /// The ceiling is `PileupGeneratorConfig::max_active_reads`, which no
    /// command offers; the earlier wording told the user to raise it. What
    /// a user can do is leave the region out of `--regions`, so the warning
    /// says that.
    fn maybe_warn_high_water(&mut self, chrom_id: u32, pos: u32) {
        let threshold = high_water_warn_threshold(self.max_active_reads);
        if !self.high_water_warned && self.counters.active_reads_high_water >= threshold {
            self.high_water_warned = true;
            tracing::warn!(
                "pileup walker is holding {}/{} reads at chrom_id={} pos={}; \
                 past {} it gives up held reads, chosen by read name, so positions in \
                 this region may be scored on fewer reads than the input holds. The \
                 limit is fixed; to avoid it, leave this region out of --regions",
                self.counters.active_reads_high_water,
                self.max_active_reads,
                chrom_id,
                pos,
                self.max_active_reads,
            );
        }
    }

    /// Drop the pending first mates the walk has passed the lookup window of.
    ///
    /// **This pops rather than scans, and the set it drops is exactly what a scan would drop.**
    /// It used to be an `AHashMap::retain` over the whole map on every admitted read; see
    /// [`pending_order`](Self::pending_order) for what that cost. The queue is non-decreasing in
    /// `seen_at`, so the first entry that is still inside the window ends the loop and every
    /// entry behind it is inside the window too.
    ///
    /// The eviction only clears the `pending_mates` entry; `active_count` stays attached to the
    /// first mate's still-live active-read entry and is released when that read exits.
    fn evict_stale_pending(&mut self, walker_pos: u32) {
        let mate_lookup_window = self.mate_lookup_window;
        while let Some(oldest) = self.pending_order.front() {
            // `saturating_add` guards `seen_at` near `u32::MAX` on multi-Gbp chromosomes.
            if walker_pos <= oldest.seen_at.saturating_add(mate_lookup_window) {
                break;
            }
            // PANIC-FREE: `front` above says there is one.
            let oldest = self
                .pending_order
                .pop_front()
                .expect("the queue has a front, just read");
            // **Only if the map still holds *this* registration.** A second mate takes its
            // partner out of the map and leaves this slot behind, and a qname registered twice
            // has two slots — in both cases the map's entry is not the one this slot names, and
            // a scan would not have dropped it either.
            let still_ours = self
                .pending_mates
                .get(&oldest.key)
                .is_some_and(|entry| entry.serial == oldest.serial);
            if still_ours {
                self.pending_mates.remove(&oldest.key);
                self.counters.mate_lookup_evictions += 1;
            }
        }
    }
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::super::MateRole;
    use super::*;
    use crate::types::ReadGroupId;

    fn make_read(qname: &str, mate_role: MateRole, alignment_start: u32) -> PreparedRead {
        PreparedRead {
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            shift_lowered: Vec::new(),
            chrom_id: 0,
            alignment_start,
            alignment_end: alignment_start + 99,
            cigar: Vec::new(),
            seq: Vec::new(),
            bq_baq: Vec::new(),
            mq_log_err: -3.0,
            is_reverse_strand: false,
            qname: Arc::from(qname),
            mate_role,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            mapq: 60,
            read_group: ReadGroupId(0),
        }
    }

    #[test]
    fn solo_read_allocates_a_fresh_id_starting_at_zero() {
        let mut a = ChainIdAllocator::new();
        let read = make_read("solo", MateRole::Solo, 100);
        let (chain_id, mate_id) = a.allocate_for_read(&read).expect("solo allocates");
        assert_eq!(chain_id, 0);
        assert_eq!(mate_id, None);
        assert!(a.pending_mates.is_empty());
    }

    #[test]
    fn ids_are_unique_and_monotonically_increasing_across_solo_reads() {
        let mut a = ChainIdAllocator::new();
        let r0 = make_read("a", MateRole::Solo, 100);
        let r1 = make_read("b", MateRole::Solo, 100);
        let r2 = make_read("c", MateRole::Solo, 100);
        let (s0, _) = a.allocate_for_read(&r0).unwrap();
        let (s1, _) = a.allocate_for_read(&r1).unwrap();
        let (s2, _) = a.allocate_for_read(&r2).unwrap();
        assert_eq!((s0, s1, s2), (0, 1, 2));
    }

    #[test]
    fn first_mate_registers_then_second_mate_reuses_id() {
        let mut a = ChainIdAllocator::new();
        let m1 = make_read("pair1", MateRole::FirstOfPair, 100);
        let (chain_id1, mate_id1) = a.allocate_for_read(&m1).expect("first mate");
        a.register_first_mate_read_id(m1.read_group, &m1.qname, 42);

        let m2 = make_read("pair1", MateRole::FirstOfPair, 200);
        let (chain_id2, mate_id2) = a.allocate_for_read(&m2).expect("second mate");
        assert_eq!(chain_id1, chain_id2, "mates must share a chain id");
        assert_eq!(mate_id1, None, "first mate has no partner registered yet");
        assert_eq!(mate_id2, Some(42), "second mate sees first mate's read_id");
        assert!(
            a.pending_mates.is_empty(),
            "pending entry consumed when second mate arrives"
        );
    }

    /// **Two libraries that reuse a read name give two molecules two ids** (read phase spec §2.1):
    /// mates pair by read group and name, so a name met again in another read group is a new read.
    #[test]
    fn a_read_name_reused_by_another_read_group_gets_its_own_id() {
        let mut a = ChainIdAllocator::new();
        let first = make_read("pair1", MateRole::FirstOfPair, 100);
        let (first_id, _) = a.allocate_for_read(&first).expect("first library's mate");
        let mut other = make_read("pair1", MateRole::FirstOfPair, 150);
        other.read_group = ReadGroupId(1);
        let (other_id, partner) = a.allocate_for_read(&other).expect("second library's read");
        assert_ne!(first_id, other_id);
        assert_eq!(partner, None);
        let mate = make_read("pair1", MateRole::FirstOfPair, 200);
        let (mate_id, _) = a
            .allocate_for_read(&mate)
            .expect("first library's second mate");
        assert_eq!(
            mate_id, first_id,
            "the mate of the same read group still pairs"
        );
    }

    #[test]
    fn released_ids_are_not_recycled() {
        // Same-id reuse is the entire bug class this design exists to
        // remove: a freed chain id must *not* surface again, even
        // after the allocator has been told the read exited.
        let mut a = ChainIdAllocator::new();
        let r1 = make_read("r1", MateRole::Solo, 100);
        let (s1, _) = a.allocate_for_read(&r1).unwrap();
        a.note_read_exit(0, 100).unwrap();
        let r2 = make_read("r2", MateRole::Solo, 100);
        let (s2, _) = a.allocate_for_read(&r2).unwrap();
        assert_ne!(s1, s2, "released ids must never be recycled");
        assert_eq!((s1, s2), (0, 1));
    }

    #[test]
    fn active_reads_cap_returns_hard_error() {
        let mut a = ChainIdAllocator::new();
        for i in 0..DEFAULT_MAX_ACTIVE_READS {
            let r = make_read(&format!("r{i}"), MateRole::Solo, 100);
            a.allocate_for_read(&r).expect("under cap");
        }
        let r = make_read("overflow", MateRole::Solo, 100);
        let err = a.allocate_for_read(&r).expect_err("must hit cap");
        assert!(
            matches!(err, WalkerError::ActiveReadsExhausted { .. }),
            "got {err:?}"
        );
    }

    /// **A qname registered a second time must not be evicted by the first registration's
    /// place in the queue**, and this is the whole reason a pending entry carries a serial.
    ///
    /// Eviction names entries by qname, so without the serial the older queue slot would find
    /// the *newer* map entry under that name and drop it. Its second mate would then get a
    /// fresh chain id instead of pairing with its partner — wrong output, silently, on input
    /// that is merely malformed rather than unreadable. A duplicate read name is exactly that
    /// kind of input.
    ///
    /// The scan this replaced could not get it wrong, because it read each map entry's own
    /// `seen_at` rather than a queue slot's.
    #[test]
    fn a_qname_registered_twice_keeps_the_second_registration() {
        let mut a = ChainIdAllocator::new();
        let window = super::super::DEFAULT_MATE_LOOKUP_WINDOW;

        // First pair, completed — so the map entry goes and its queue slot is left behind.
        let first = make_read("dup", MateRole::FirstOfPair, 100);
        a.allocate_for_read(&first).unwrap();
        let second = make_read("dup", MateRole::SecondOfPair, 150);
        a.allocate_for_read(&second).unwrap();
        assert!(a.pending_mates.is_empty(), "the pair completed");

        // The same qname again, still well inside the window, so nothing may evict it.
        let again = make_read("dup", MateRole::FirstOfPair, 200);
        let (again_chain, _) = a.allocate_for_read(&again).unwrap();
        assert_eq!(a.pending_mates.len(), 1);

        // Walk past the *first* registration's window but not the second's. The stale slot
        // reaches the front here, and must be skipped rather than taking the live entry.
        let passer = make_read("passer", MateRole::Solo, 100 + window + 1);
        a.allocate_for_read(&passer).unwrap();
        assert_eq!(
            a.pending_mates.len(),
            1,
            "the second registration is inside its own window and must still be pending",
        );
        assert_eq!(
            a.counters().mate_lookup_evictions,
            0,
            "nothing was evicted, so nothing may be counted",
        );

        // And it still pairs, which is what the whole entry was for.
        let partner = make_read("dup", MateRole::SecondOfPair, 100 + window + 2);
        let (partner_chain, first_mate) = a.allocate_for_read(&partner).unwrap();
        assert_eq!(partner_chain, again_chain, "the pair shares one chain id");
        assert!(first_mate.is_some(), "it paired rather than minting afresh");
    }

    #[test]
    fn stale_pending_mates_are_evicted_after_window() {
        let mut a = ChainIdAllocator::new();
        let m1 = make_read("orphan", MateRole::FirstOfPair, 100);
        let _ = a.allocate_for_read(&m1).unwrap();
        assert_eq!(a.pending_mates.len(), 1);

        let r2 = make_read(
            "later",
            MateRole::Solo,
            100 + super::super::DEFAULT_MATE_LOOKUP_WINDOW + 1,
        );
        a.allocate_for_read(&r2).unwrap();
        assert!(
            a.pending_mates.is_empty(),
            "orphan first mate should have been evicted"
        );
        assert_eq!(a.counters().mate_lookup_evictions, 1);
    }

    #[test]
    fn reset_clears_active_count_but_preserves_next_id_and_counters() {
        // `reset` is called at chromosome boundaries. With unique ids
        // the *id counter* must stay monotonic across the boundary —
        // otherwise the same id would surface on two chromosomes.
        let mut a = ChainIdAllocator::new();
        let r = make_read("x", MateRole::Solo, 100);
        a.allocate_for_read(&r).unwrap();
        let allocs_before = a.counters().chain_allocations;
        let next_id_before = a.next_id;
        a.reset();
        assert_eq!(a.active_count, 0);
        assert!(a.pending_mates.is_empty());
        assert_eq!(
            a.next_id, next_id_before,
            "next_id must persist across reset",
        );
        assert_eq!(a.counters().chain_allocations, allocs_before);
    }

    #[test]
    fn high_water_warning_fires_once_at_threshold_and_then_stays_set() {
        let mut a = ChainIdAllocator::new();
        let threshold = high_water_warn_threshold(DEFAULT_MAX_ACTIVE_READS);
        for i in 0..(threshold - 1) {
            let r = make_read(&format!("r{i}"), MateRole::Solo, 100);
            a.allocate_for_read(&r).expect("under threshold");
        }
        assert!(
            !a.high_water_warned,
            "must not fire before crossing the threshold"
        );

        let r = make_read("threshold", MateRole::Solo, 100);
        a.allocate_for_read(&r).expect("at threshold");
        assert!(a.high_water_warned, "must fire on reaching threshold");

        let r = make_read("post-threshold", MateRole::Solo, 100);
        a.allocate_for_read(&r).expect("past threshold");
        assert!(a.high_water_warned, "must remain set (one-shot)");
    }

    #[test]
    fn reset_preserves_high_water_warning_flag() {
        let mut a = ChainIdAllocator::new();
        let threshold = high_water_warn_threshold(DEFAULT_MAX_ACTIVE_READS);
        for i in 0..threshold {
            let r = make_read(&format!("r{i}"), MateRole::Solo, 100);
            a.allocate_for_read(&r).unwrap();
        }
        assert!(a.high_water_warned);
        a.reset();
        assert!(
            a.high_water_warned,
            "reset must preserve the one-shot warning flag across chromosomes"
        );
    }

    #[test]
    fn note_read_exit_on_empty_active_set_errors_with_locus_context() {
        let mut a = ChainIdAllocator::new();
        let err = a
            .note_read_exit(/* chrom_id */ 7, /* pos */ 12345)
            .expect_err("note_read_exit with empty active set must error");
        match err {
            WalkerError::Internal {
                detail,
                chrom_id,
                pos,
                ..
            } => {
                assert_eq!(chrom_id, 7);
                assert_eq!(pos, 12345);
                assert!(
                    detail.contains("active_count"),
                    "detail must mention the active_count invariant; got: {detail}",
                );
            }
            other => panic!("expected WalkerError::Internal, got {other:?}"),
        }
    }

    #[test]
    fn pending_mate_entry_survives_first_mate_release_for_window_matching() {
        // Pair-tracking is governed by `mate_lookup_window`, not by
        // active-set residence. After the first mate exits the
        // active set, its `pending_mates` entry must survive so a
        // later second-mate arrival within the window can still
        // match.
        let mut a = ChainIdAllocator::new();
        let m1 = make_read("pair", MateRole::FirstOfPair, 100);
        let (chain_id1, _) = a.allocate_for_read(&m1).unwrap();
        // First mate exits the active set.
        a.note_read_exit(0, 200).unwrap();
        assert_eq!(a.active_count, 0);
        assert_eq!(
            a.pending_mates.len(),
            1,
            "pending entry must outlive the first mate's release"
        );
        // Second mate arrives later (within the window); reuses
        // the first mate's chain id.
        let m2 = make_read("pair", MateRole::SecondOfPair, 200);
        let (chain_id2, partner) = a.allocate_for_read(&m2).unwrap();
        assert_eq!(chain_id1, chain_id2, "mates share the same chain id");
        assert_eq!(partner, Some(0), "second-mate path saw the first mate");
        assert!(
            a.pending_mates.is_empty(),
            "second-mate consumption clears the pending entry"
        );
    }

    // --- Overflow guard ------------------------------------------------

    #[test]
    fn allocator_errors_when_chain_id_counter_would_overflow() {
        // Seed `next_id` to `u64::MAX` via the test constructor. The
        // very next fresh allocation must error rather than wrap to
        // zero (which would silently produce colliding chain ids).
        let mut a = ChainIdAllocator::with_next_id_for_testing(u64::MAX);
        let r = make_read("at-max", MateRole::Solo, 100);
        let err = a
            .allocate_for_read(&r)
            .expect_err("must surface ChainIdSpaceExhausted at u64::MAX");
        match err {
            WalkerError::ChainIdSpaceExhausted { chrom_id, pos } => {
                assert_eq!(chrom_id, 0);
                assert_eq!(pos, 100);
            }
            other => panic!("expected ChainIdSpaceExhausted, got {other:?}"),
        }
    }

    #[test]
    fn allocator_succeeds_at_chain_id_counter_one_below_max() {
        // The off-by-one boundary: with `next_id = u64::MAX - 1` the
        // walker must successfully admit one more read (returning
        // id `u64::MAX - 1`) and only then refuse on the next
        // allocation. Pins that the `checked_add` is at the right
        // place and the test couldn't accidentally relax to
        // `wrapping_add` without failing this test.
        let mut a = ChainIdAllocator::with_next_id_for_testing(u64::MAX - 1);
        let r = make_read("at-max-minus-one", MateRole::Solo, 100);
        let (chain_id, _) = a
            .allocate_for_read(&r)
            .expect("must succeed at u64::MAX - 1");
        assert_eq!(chain_id, u64::MAX - 1);

        // The next fresh allocation would mint `u64::MAX` and try to
        // bump `next_id` to `u64::MAX + 1`, which overflows — error.
        let r2 = make_read("would-be-max", MateRole::Solo, 100);
        // Active_count is now 1; release first so the active-cap check
        // doesn't pre-empt the overflow check.
        a.note_read_exit(0, 100).unwrap();
        let err = a.allocate_for_read(&r2).expect_err("must surface overflow");
        assert!(
            matches!(err, WalkerError::ChainIdSpaceExhausted { .. }),
            "got {err:?}"
        );
    }

    // --- Pending-mates cap --------------------------------------------

    #[test]
    fn allocator_errors_when_pending_mates_cap_exceeded() {
        // Lower the pending-mates cap to a tiny number via the
        // test-only constructor so the cap path is reachable without
        // 10 000 qnames. With cap=2, the third orphan first-mate
        // admission must fail with PendingMatesExhausted.
        let mut a = ChainIdAllocator::with_pending_mates_cap_for_testing(2);
        let r0 = make_read("a", MateRole::FirstOfPair, 100);
        let r1 = make_read("b", MateRole::FirstOfPair, 101);
        a.allocate_for_read(&r0).unwrap();
        a.allocate_for_read(&r1).unwrap();
        assert_eq!(a.pending_mates.len(), 2);
        let r2 = make_read("c", MateRole::FirstOfPair, 102);
        let err = a
            .allocate_for_read(&r2)
            .expect_err("must surface PendingMatesExhausted at the cap");
        match err {
            WalkerError::PendingMatesExhausted { cap, chrom_id, pos } => {
                assert_eq!(cap, 2);
                assert_eq!(chrom_id, 0);
                assert_eq!(pos, 102);
            }
            other => panic!("expected PendingMatesExhausted, got {other:?}"),
        }
    }

    #[test]
    fn pending_mates_cap_does_not_block_second_mate_arrival() {
        // The cap check is on `pending_mates.insert`. A second-mate
        // arrival takes the existing-entry path (consumes the entry,
        // does not insert), so the cap does not fire there — even
        // with `pending_mates.len() == cap`, a second mate can still
        // resolve cleanly.
        let mut a = ChainIdAllocator::with_pending_mates_cap_for_testing(1);
        let r0 = make_read("pair", MateRole::FirstOfPair, 100);
        a.allocate_for_read(&r0).unwrap();
        assert_eq!(a.pending_mates.len(), 1);
        let r1 = make_read("pair", MateRole::SecondOfPair, 200);
        a.allocate_for_read(&r1)
            .expect("second-mate path must not hit the cap");
        assert!(a.pending_mates.is_empty());
    }
}
