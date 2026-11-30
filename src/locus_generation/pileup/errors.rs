//! Errors raised by the pileup walker. Each variant carries enough
//! context (qname, chromosome, position) to point at the offending
//! input from the error alone, per `doc/devel/specs/design_principles.md`
//! principle 6 ("typed errors at module boundaries").
//!
//! **No longer a verbatim copy — A0 (plan 3).** Copied from
//! `src/pileup/walker/errors.rs`, then changed in exactly one place:
//! [`WalkerError::Fasta`]'s source is ng's [`RefSeqError`], because ng's walker
//! fetches through [`RefSeq`](crate::ref_seq::RefSeq) rather than through
//! production's `MultiChromRefFetcher`. `copy_fidelity.rs` released this file in
//! that commit; everything else here is still production's, line for line.

use thiserror::Error;

use crate::ref_seq::RefSeqError;

#[derive(Error, Debug)]
#[non_exhaustive]
pub enum WalkerError {
    #[error(
        "out-of-order read: qname='{qname}' at (chrom_id={chrom_id}, pos={pos}) regresses from \
         (chrom_id={prev_chrom_id}, pos={prev_pos})"
    )]
    OutOfOrder {
        qname: String,
        prev_chrom_id: u32,
        prev_pos: u32,
        chrom_id: u32,
        pos: u32,
    },

    #[error(
        "read decoded zero reference bases: qname='{qname}' at (chrom_id={chrom_id}, pos={pos})"
    )]
    ZeroRefSpan {
        qname: String,
        chrom_id: u32,
        pos: u32,
    },

    /// **Unreachable from the walk.** `admit_read` enforces `max_active_reads` first, by
    /// giving up a held read or refusing the arriving one, so the allocator's count never
    /// reaches its own cap — whether that cap is `u32::MAX` (a bare `WalkerState::new`) or
    /// `max_active_reads` (the allocator the generator lends the walk). Kept as the
    /// allocator's backstop. The text names no setting, because no command offers one.
    #[error(
        "active-read cap exceeded (cap={cap}) at chrom_id={chrom_id} pos={pos}; \
         the limit is fixed, so leave this region out of --regions"
    )]
    ActiveReadsExhausted { cap: u32, chrom_id: u32, pos: u32 },

    #[error(
        "phase-chain id space exhausted at chrom_id={chrom_id} pos={pos}: \
         this .psp file has reached 2^64 unique read identifiers, the per-file \
         limit imposed by the u64 chain id encoding"
    )]
    ChainIdSpaceExhausted { chrom_id: u32, pos: u32 },

    #[error(
        "pending-mates map exceeded its defensive cap (cap={cap}) at \
         chrom_id={chrom_id} pos={pos}: more than {cap} reads are waiting for a mate \
         at once. Two inputs do this. The common one is depth — every read whose \
         partner lies further along waits here, so a region deep enough fills the map \
         with correctly-paired reads; the limit is fixed, so leave this region out of \
         --regions. The other is broken pairing (every paired read flagged \
         FirstOfPair, no SecondOfPair ever arriving), which shows up as a \
         mate_lookup_evictions count near the read count rather than near zero."
    )]
    PendingMatesExhausted { cap: usize, chrom_id: u32, pos: u32 },

    /// **Reachable on valid input.** The read filter drops a read whose own deletion would
    /// open a record wider than the cap (`read::filtering::DEFAULT_MAX_DELETION_LEN`), so
    /// with the default filter this fires only from `widen`: a deletion shorter than the
    /// limit that starts inside a record another event opened earlier, and carries it past
    /// the cap. No per-read filter can see that, because each read is acceptable on its own
    /// (code-quality FOLLOWUPS, "B5 gap"). The text says so, and names the one way round it
    /// the user has, as the other fixed-limit errors here do.
    #[error(
        "a record at chrom_id={chrom_id} pos={pos} would span {span} reference bases, past the \
         fixed limit of {cap}. The read filter drops any read whose own deletion is that wide, \
         so the record grew from overlapping events: a deletion starting inside a record that \
         another event opened earlier carried it past the limit. The limit is fixed, so leave \
         this region out of --regions"
    )]
    RecordTooWide {
        chrom_id: u32,
        pos: u32,
        span: u32,
        cap: u32,
    },

    #[error("FASTA fetch failed at chrom_id={chrom_id} for [{start}, {start_plus_len}): {source}")]
    Fasta {
        chrom_id: u32,
        start: u32,
        start_plus_len: u32,
        #[source]
        source: RefSeqError,
    },

    #[error(
        "internal invariant violated: {detail} (qname='{qname}' chrom_id={chrom_id} pos={pos})"
    )]
    Internal {
        detail: String,
        qname: String,
        chrom_id: u32,
        pos: u32,
    },

    #[error("malformed PreparedRead at qname='{qname}' (chrom_id={chrom_id}, pos={pos}): {reason}")]
    MalformedRead {
        reason: String,
        qname: String,
        chrom_id: u32,
        pos: u32,
    },
}
