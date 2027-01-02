//! ng locus generation — typed regions → a sample's loci (the shared shape).
//!
//! The middle arrow of the caller spine: region typing says *what the reference is*
//! at every position, read ingestion says *what reads a sample has*; this step joins
//! them into **loci**, a locus being a stretch of genome with one sample's evidence
//! attached. The evidence is the same kind of thing for every kind of locus — the
//! distinct sequences the reads showed, each with its support — so one type
//! ([`SampleLocusObservations`]) serves a candidate SNP, a microsatellite, and a
//! repeat cluster alike; [`LocusKind`] tags which.
//!
//! This module owns the **shared shape**: the locus type, the [`LocusGenerator`]
//! contract, the dispatcher ([`GeneratorSet`]) with its per-kind [`GeneratorSlot`]s — a
//! region kind with no generator is a slot that names the reason — and the per-sample
//! cursor bookkeeping both real generators keep ([`CursorLedger`]). Each
//! real generator plugs in from its own module: [`ssr`] holds the STR segment generator and,
//! in [`ssr::bundle`], the STR bundle generator; [`pileup`] holds the generic one. See
//! `doc/devel/ng/spec/locus_generation.md` (design) and
//! `doc/devel/ng/arch/locus_generation.md` (types & interfaces).

pub mod pileup;
pub mod ssr;
mod witness;

/// The witness vocabulary, re-exported so no consumer's import path names the file it
/// lives in (arch *Module home*).
pub use witness::{LocusLen, ReadWitness, WitnessedLocusPositions};

use crate::read::filtering::ReadFilterCounts;
use crate::read::input::cursor::CursorCounts;
use crate::read::input::sample_cursor::SampleCursor;
use crate::read::input::{IngestError, SampleIdentity, SampleReads};
use crate::ref_seq::{RawRefSeq, RefSeqError};
use crate::region_typing::packed::SpanList;
use crate::region_typing::reference_runs::ReferenceRun;
use crate::region_typing::segment_criteria::{Motif, SsrSegment};
use crate::region_typing::{BundleMember, RegionKind, TypedRegion};
use crate::types::ChainId;
use crate::types::{
    ContigId, GenomePosition, GenomeRegion, MisplacementSums, Position, ReadGroupId, SummedLogError,
};
use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;

/// One sample's locus: the stretch of genome it covers, and what that sample's reads
/// showed there.
///
/// **Owned, no lifetimes** — a cohort stage merges these across samples and a future
/// artifact writes them, so it must outlive every buffer it was built from
/// (spec §3). The evidence is uniform across kinds; [`kind`](Self::kind) is what names
/// the locus, not which fields are populated.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleLocusObservations {
    /// The stretch this locus covers — one base for a candidate SNP, several for an
    /// indel, the tract for a microsatellite.
    pub region: GenomeRegion,
    /// The reference (REF) bases over `region` — what a wider-span projection needs
    /// when samples merge.
    pub reference_bases: Box<[u8]>,
    /// The distinct sequences the reads showed, each with its support. **Observations,
    /// not alleles** — they become alleles when something calls them.
    pub observations: Vec<SequenceObservation>,
    /// Reads that covered this locus but produced no observation at all. A scalar with
    /// no positions: *no coverage* and *coverage that said nothing* are different
    /// states, and only one means "look at the mapping" (spec §3).
    pub reads_without_observation: u32,
    /// Reads a depth cap discarded. **Non-zero means the support counts are a
    /// subsample, not the depth** (spec §3).
    ///
    /// At an STR segment or bundle the cap is offered only the reads that reach the tract:
    /// a read whose alignment lies wholly in a flank is set aside before it and counted in
    /// [`reads_without_observation`](Self::reads_without_observation), where it lands too
    /// when the cap keeps it.
    pub reads_discarded_by_cap: u32,
    /// What kind of locus this is, and the extras that kind carries — read off the
    /// type, never inferred from which fields are populated.
    pub kind: LocusKind,
    /// **The first chain id the walk issued in the walked region this record came from**, so that
    /// `id − chain_id_base` is a read's rank within its region: the same number whether the region
    /// was walked alone or after other ground, in direct mode or from a psp (read phase spec §2.4).
    /// Raw ids count up across a whole walk and are not. Zero on records that name no reads (STR
    /// records) and on hand-built ones.
    pub chain_id_base: u64,
}

impl SampleLocusObservations {
    /// Read depth at each position of `region`, in order — **derived, not stored**.
    ///
    /// A [`Complete`](ReadWitness::Complete) observation counts its `num_obs` at every
    /// position; a [`Partial`](ReadWitness::Partial) run counts it over the stretch
    /// it witnessed. The returned vector has exactly `region.len()` entries.
    ///
    /// This is *observation* depth and only exact per locus: it omits reads that
    /// covered the tract but anchored no border (they are in
    /// [`reads_without_observation`](Self::reads_without_observation), a scalar with no
    /// positions), and overlapping loci on the generic path double-count if summed. The
    /// paralog filter owns both caveats (spec §3, §11).
    pub fn num_obs_along_locus(&self) -> Vec<u32> {
        let len = self.region.len() as usize;
        let mut depth = vec![0u32; len];
        for obs in &self.observations {
            // **This clamp is the guard, not a second one.** An earlier comment here
            // called the bound "a producer invariant, enforced where `ReadWitness` is
            // minted", which overstated it twice over: `Partial`'s fields are public, so
            // a run need not have come from `from_left`/`from_right` at all; and even one
            // that did was clamped against *some* `LocusLen`, which nothing ties to the
            // locus it ends up on. `ReadWitness` cannot know its own locus, so the
            // invariant is not expressible on the type — it can only be checked here,
            // against the region actually in hand.
            //
            // Clamping rather than `debug_assert`: this is a consumer-side derivation run
            // over whole cohorts, and a debug-only guard compiles out of the release build
            // this repo actually runs (a trap it has recorded hitting twice). Clamping
            // keeps the derivation total on any input.
            //
            // **Per run since C2, and that is the point of the set.** Clamping the run the
            // witness *encloses* would count depth straight through a hole — the read
            // credited with positions it never saw, at exactly the spliced loci the set
            // exists to describe. So each run is clamped and added on its own; a witness of
            // one run, which is every witness on DNA-seq, walks the same slice as before.
            match &obs.read_witness {
                ReadWitness::Complete => {
                    for slot in &mut depth[0..len] {
                        *slot = slot.saturating_add(obs.num_obs);
                    }
                }
                ReadWitness::Partial { positions } => {
                    for (start, end) in positions.runs() {
                        let from = (start as usize).min(len);
                        let to = (end as usize).min(len).max(from);
                        for slot in &mut depth[from..to] {
                            *slot = slot.saturating_add(obs.num_obs);
                        }
                    }
                }
            }
        }
        depth
    }

    #[cfg(test)]
    /// This locus's length, for the [`ReadWitness`] predicates that need it.
    ///
    /// **The one source a consumer should use.** The mint derives the same quantity from
    /// the segment it is building the locus from, before the locus exists; every reader
    /// afterwards should ask the locus rather than re-deriving from `region`, so the two
    /// cannot drift apart unnoticed. That they agree is pinned by
    /// `ssr::tests::the_mints_locus_length_is_the_emitted_regions`.
    pub fn locus_len(&self) -> LocusLen {
        LocusLen::of_region(self.region)
    }

    /// The observations a likelihood may score directly — the
    /// [`Complete`](ReadWitness::Complete) ones.
    ///
    /// A partial is a lower bound that mis-scores as a *short* allele until a censored
    /// likelihood models it (step 7), so reaching the partials is a deliberate act:
    /// this iterator is the guard (spec §3).
    pub fn complete_observations(&self) -> impl Iterator<Item = &SequenceObservation> + '_ {
        self.observations
            .iter()
            .filter(|obs| obs.read_witness == ReadWitness::Complete)
    }

    /// The last reference base this observation covers.
    ///
    /// `region.end` on every well-formed observation, and named rather than read off the
    /// field because the cohort merge groups by it: production's grouping arithmetic is
    /// `pos + max(span, 1) − 1` (`reach`, `var_calling/cohort_integration.rs`), and
    /// whoever compares ng's rule with production's should find one place where the two
    /// agree rather than an open-coded expression at each use
    /// (`doc/devel/ng/arch/cohort_merge.md` §2).
    ///
    /// **It agrees with production's answer on every region below the top of the
    /// coordinate space, and it cannot overflow.** Production's own expression saturates
    /// on both operations and cannot overflow either; what fails at the ceiling is
    /// *reaching* it from a [`GenomeRegion`], because that needs the span and
    /// [`GenomeRegion::len`] computes `end + 1` before subtracting — a debug panic at
    /// `end == u64::MAX`, and a length of 0 in the release profile, which has overflow
    /// checks off. The larger of the two ends is the same number on every input — `end`
    /// whenever the region is well formed, `start` when it is not — and reaches it in one
    /// comparison, with no span in between.
    ///
    /// **At the ceiling the two part company by one, and this form is the right one.**
    /// Production saturates the addition before subtracting, so a one-base region at
    /// `u64::MAX` reaches `u64::MAX − 1` under its expression and `u64::MAX` under this
    /// one — and the last base of that region is `u64::MAX`. Pinned by
    /// `tests::a_locus_at_the_coordinate_ceiling_reaches_its_own_end`, so nobody restores
    /// "agreement" by reintroducing the arithmetic that panics.
    ///
    /// The inverted case is worth naming because [`GenomeRegion`] has public fields and
    /// no constructor enforcing `start <= end`: reading `region.end` there would put an
    /// observation's reach *before* its own first base, and a walk keyed on "does the
    /// next position fall within the reach" would close every locus immediately.
    pub fn reach(&self) -> Position {
        self.region.end.max(self.region.start)
    }

    #[cfg(test)]
    /// Where this observation begins, genome-wide — the key the cohort merge orders on.
    ///
    /// A [`Position`] alone does not identify a base, and every consumer of this one
    /// compares it across samples and across contigs: the merge's k-way walk keys on it
    /// (`LocusCloser`) and so does the observation cache, which must know that a later
    /// contig lies beyond every position of the one before it.
    pub fn start_position(&self) -> GenomePosition {
        GenomePosition {
            contig: self.region.contig,
            position: self.region.start,
        }
    }

    /// The last base this observation covers, genome-wide — [`reach`](Self::reach) with
    /// its contig, and the sibling of `start_position`.
    pub fn reach_position(&self) -> GenomePosition {
        GenomePosition {
            contig: self.region.contig,
            position: self.reach(),
        }
    }

    /// How many reads here showed something other than the reference, and how many were
    /// compared against the reference at all — the numerator and the denominator of the
    /// cohort merge's keep rule, which asks whether a sample's non-reference reads reach a
    /// floor and a *share* of its compared reads (`doc/devel/ng/spec/cohort_merge.md` §4.3).
    /// One pass over this record's sequences gives both.
    ///
    /// **Both count the [`Complete`](ReadWitness::Complete) observations only, and that is
    /// forced by what a partial's bases are.** A partial's `bases` cover only the stretch its
    /// read witnessed, so comparing them against this locus's whole `reference_bases` would
    /// report a partial that saw less than the whole locus as non-reference — including a read
    /// that agreed with the reference over every base it actually saw. The census writer
    /// makes the same comparison over the same subset (`parameter_estimation/joint/census.rs`,
    /// `add_generic`), which is what [`SequenceObservation::matches_reference`] exists to keep
    /// in one place. The cost is that a variant witnessed only by partial reads does not reach
    /// the keep threshold. Scoring a partial needs a censored likelihood that does not exist
    /// yet (`spec/locus_generation.md` §3), so this is where the line sits today.
    ///
    /// **The denominator counts the same subset, because a share whose two halves count
    /// different reads is not a share.** The partials are excluded because the numerator
    /// cannot score them, and [`reads_without_observation`](Self::reads_without_observation)
    /// is excluded because those reads showed nothing to compare. So at a locus where most
    /// reads are partial, the denominator is far below the number of reads that covered the
    /// ground, and the share is taken of what was actually scored. A rule taking the share of
    /// *depth* would raise the bar using reads that could never have cleared it.
    ///
    /// **Both sums saturate, and it costs nothing here**: the consumer compares them against
    /// `min_alt_obs` (default 2) and against each other, so a total pinned at `u32::MAX` gives
    /// the same verdict as the true one, and reaching the cap needs four billion reads at one
    /// locus. The generic pre-pass panics on the same sum instead
    /// (`parameter_estimation/generic/depth_and_alt_reads.rs`) because its number is a
    /// histogram key, where a wrapped count would be scored as a shallow site.
    ///
    /// The pre-pass counts the numerator per site under the name `alt_reads`.
    /// *Non-reference read* is the spec's word (`spec/cohort_merge.md` §1.3); *alt* survives
    /// in `min_alt_obs`, which is production's parameter name.
    pub fn non_reference_and_compared_reads(&self) -> (u32, u32) {
        let mut non_reference = 0u32;
        let mut compared = 0u32;
        for observation in &self.observations {
            if observation.read_witness != ReadWitness::Complete {
                // **At an STR locus a partial read is compared over the end it anchored**
                // (two-alignments fix A, 2026-12-01). A repeat measured with its flank window
                // has fewer reads crossing it whole, and at a few reads a position a variant
                // seen only by partial reads would never reach the keep threshold. A read that
                // held a flank shows the start (or end) of its carrier's sequence, and it is
                // non-reference when those bases are not the reference's own start (or end).
                if matches!(self.kind, LocusKind::Generic) {
                    continue;
                }
                let Some(side) = HeldFlank::of_witness(
                    &observation.read_witness,
                    LocusLen::of_region(self.region),
                    observation.held_flank,
                ) else {
                    continue;
                };
                compared = compared.saturating_add(observation.num_obs);
                let bases = &*observation.bases;
                let reference = &*self.reference_bases;
                let agrees = bases.len() <= reference.len()
                    && observation.flank_deletion.is_none()
                    && match side {
                        HeldFlank::Left => starts_where_known(reference, bases),
                        HeldFlank::Right => ends_where_known(reference, bases),
                    };
                if !agrees {
                    non_reference = non_reference.saturating_add(observation.num_obs);
                }
                continue;
            }
            compared = compared.saturating_add(observation.num_obs);
            if !observation.matches_reference(&self.reference_bases) {
                non_reference = non_reference.saturating_add(observation.num_obs);
            }
        }
        (non_reference, compared)
    }
}

/// What the cohort merge knows about one sample's observation **before** it decides to build
/// anything.
///
/// **It lives here, beside the record it summarises, and not in the merge that reads it**, so
/// that `window_coverage` — which takes one to decide where a record reports depth — can name it
/// without importing from `run`, which imports `window_coverage`.
///
/// **These are the whole of what closing a cohort locus reads *per observation*.** Where the
/// locus opens and how far it reaches come from [`region`](Self::region); whether any sample
/// varied enough for the locus to be worth calling comes from the two counts, which are the
/// numerator and the denominator of the keep rule
/// (`cohort_observation::MinAltReads::reached_by`). Nothing else about an
/// observation is consulted until the locus has survived both verdicts and is being assembled.
///
/// **The locus's kind is deliberately not here, because it is not a fact about an
/// observation.** The width bound applies to generic loci and not to repeat tracts, whose span
/// the reference fixes — but that verdict is passed once on the closed locus, reading the kind
/// the opening observation carried, not once per member. The only per-member read of a kind is
/// a release assertion that a locus never mixes the two, which is structurally guaranteed by
/// segments being the reference's own partition. Putting a kind in this type would have cost
/// every observation a field to serve a check that cannot fire, and would have obliged a
/// summary drawn from a psp record's head to answer something that record's head does not
/// carry (the owner's ruling of 2026-09-04 keeps the tag in the body).
///
/// **Why that set has a name.** A sample whose observations are stored in a psp can answer all
/// four without decoding the evidence they describe, because a stored record's head carries
/// them (`spec/psp_file_format.md` §4.3) — so a run over stored files can decide which loci are
/// worth building before it builds any of them, and at about one position in a hundred varying,
/// most are never built at all (`spec/cohort_merge_psp_path.md` §2). While the closing walk
/// reached into each record for each fact separately, no source could supply the facts without
/// supplying the record; naming them is what lets one exist.
///
/// **Direct mode derives them from the record it is already holding**, at the cost it already
/// paid — [`of`](Self::of) is the same pair of reads and the same single walk over the
/// sequences that the closing walk made inline before this type existed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LocusSummary {
    /// **The region's three parts, held apart rather than as a `GenomeRegion`**, so that this
    /// type stays 32 bytes. A `GenomeRegion` carries four bytes of padding after its contig that
    /// no field outside it can use; held apart, the contig shares an eight-byte slot with a
    /// count. The size is not cosmetic: every held record of every sample carries one, and
    /// growing it from 32 to 40 bytes — which the discarded-read count did while it sat beside a
    /// `GenomeRegion` — cost the 63-sample tomato benchmark's calling pass 12% of its CPU
    /// (2026-09-29, measured with an unused four-byte field alone). [`region`](Self::region)
    /// puts them back together.
    contig: ContigId,
    start: Position,
    end: Position,
    /// The reads that showed something other than the reference — the keep rule's numerator.
    pub non_reference_reads: u32,
    /// The reads whose whole sequence over the locus was compared against the reference — the
    /// keep rule's denominator, and neither read depth nor the reads that merely covered the
    /// ground.
    pub reads_compared_with_reference: u32,
    /// The reads the per-position read cap discarded here — with
    /// [`reads_compared_with_reference`](Self::reads_compared_with_reference), what the
    /// coverage measurement takes as the locus's depth. **Zero from a psp written before format
    /// 1.1**, whose record heads do not carry it (`psp::RecordHead::reads_discarded_by_cap`).
    pub reads_discarded_by_cap: u32,
}

impl LocusSummary {
    /// A summary from its parts: the reference the observation covers, first base to last, and
    /// its three read counts.
    #[must_use]
    pub fn new(
        region: GenomeRegion,
        non_reference_reads: u32,
        reads_compared_with_reference: u32,
        reads_discarded_by_cap: u32,
    ) -> Self {
        Self {
            contig: region.contig,
            start: region.start,
            end: region.end,
            non_reference_reads,
            reads_compared_with_reference,
            reads_discarded_by_cap,
        }
    }

    /// The reference the observation covers, first base to last.
    #[must_use]
    pub fn region(&self) -> GenomeRegion {
        GenomeRegion {
            contig: self.contig,
            start: self.start,
            end: self.end,
        }
    }

    /// The summary of a record already in hand — direct mode's only path, and the psp path's
    /// oracle.
    ///
    /// **Both counts come from one walk of the record's sequences**, which is why they are
    /// taken together here rather than read one at a time: they filter on the same witness and
    /// read the same support, so asking separately walks the observations twice. What that
    /// saves grows with the reads at a position rather than with the cohort.
    #[must_use]
    pub fn of(observation: &SampleLocusObservations) -> Self {
        let (non_reference_reads, reads_compared_with_reference) =
            observation.non_reference_and_compared_reads();
        Self::new(
            observation.region,
            non_reference_reads,
            reads_compared_with_reference,
            observation.reads_discarded_by_cap,
        )
    }

    /// **A record its sample's source did not keep, because a read group there was deeper than
    /// the run's depth ceiling** ([`depth_ceiling`](crate::run::depth_ceiling)). It carries only
    /// where the record lay: the closing walk still chains through it, and judges any locus that
    /// takes it in as one to drop for the whole cohort.
    ///
    /// **Told apart by a pair of counts no real record can have** — more non-reference reads than
    /// reads compared, when the first is by definition a subset of the second — rather than by a
    /// field. A field would take this type past 32 bytes, which is what every held record of
    /// every sample pays for (see the note on `contig`).
    #[must_use]
    pub fn over_depth_ceiling(region: GenomeRegion) -> Self {
        Self::new(region, u32::MAX, 0, 0)
    }

    /// Whether this is the stand-in for a record over the depth ceiling
    /// ([`over_depth_ceiling`](Self::over_depth_ceiling)).
    #[must_use]
    pub fn is_over_depth_ceiling(self) -> bool {
        self.non_reference_reads > self.reads_compared_with_reference
    }

    /// Where the observation begins, as a whole-genome position.
    #[must_use]
    pub fn start_position(self) -> GenomePosition {
        GenomePosition {
            contig: self.region().contig,
            position: self.region().start.min(self.region().end),
        }
    }

    /// The last reference position the observation covers, as a whole-genome position.
    #[must_use]
    pub fn reach_position(self) -> GenomePosition {
        GenomePosition {
            contig: self.region().contig,
            position: self.reach(),
        }
    }

    /// The last reference position the observation covers.
    ///
    /// Saturating for the reason [`SampleLocusObservations::reach`] is: a region ending at the
    /// coordinate ceiling must not wrap a comparison the closing walk makes on every record.
    #[must_use]
    pub fn reach(self) -> Position {
        self.region().end.max(self.region().start)
    }
}

/// **The base quality below which a read counts as low quality** for
/// [`SequenceObservation::num_low_quality`].
///
/// Phred 20 because that is where the false SNPs it exists for separate from real ones: on HG002
/// chromosome 20 at 30×, 72 false SNPs had their variant bases average below it while the
/// reference bases at the same sites averaged 28 (`doc/devel/ng/spec/low_base_quality.md` §1).
pub const LOW_BASE_QUALITY_BELOW: u8 = 20;

/// Whether a read whose lowest base quality inside a locus is `base_quality` counts towards
/// [`SequenceObservation::num_low_quality`].
///
/// Whether a carrier of `allele` shows `bases` from the locus's left border onwards: the allele,
/// then `after`. Here rather than in calling, whose partial-read rule is its main user, because
/// the walk's clip rule asks the same question and the walk cannot depend on calling.
pub fn carrier_sequence_starts_with(allele: &[u8], after: &[u8], bases: &[u8]) -> bool {
    match bases.split_at_checked(allele.len()) {
        Some((within_allele, beyond)) => within_allele == allele && after.starts_with(beyond),
        None => allele.starts_with(bases),
    }
}

/// Whether a carrier of `allele` shows `bases` ending at the locus's right border: `before`, then
/// the allele.
pub fn carrier_sequence_ends_with(before: &[u8], allele: &[u8], bases: &[u8]) -> bool {
    match bases.len().checked_sub(allele.len()) {
        Some(beyond_len) => {
            let (beyond, within_allele) = bases.split_at(beyond_len);
            within_allele == allele && before.ends_with(beyond)
        }
        None => allele.ends_with(bases),
    }
}

/// **Phred 0 does not count.** It is what the read walk writes on the losing mate of an
/// overlapping pair, so it says the pair was counted once rather than that a base was poor; a
/// real overlap would otherwise mark a share of every allele's reads low quality.
pub fn is_low_base_quality(base_quality: u8) -> bool {
    (1..LOW_BASE_QUALITY_BELOW).contains(&base_quality)
}

/// **The letter an observation holds where its read's base is unknown.** The STR generator writes
/// it over a flank-window base read below Phred 20 that differs from the reference's base there
/// (`SsrLocus::mask_window_flanks`), and a
/// sequencer writes it where it could not call a base. Such a base says nothing about which
/// sequence the read carries, so every comparison of an observation with a sequence treats it as
/// agreeing ([`agrees_where_known`]).
pub const UNKNOWN_BASE: u8 = b'N';

/// **Whether the bases a read `shown` are `sequence`, wherever the read's base is known**: the
/// same length, and every base either the same or [`UNKNOWN_BASE`]. Two observations that differ
/// only at unknown bases agree with the same sequences, which is what makes them count as one
/// sequence for candidate selection. Only the read's unknown bases are wildcards, not the
/// sequence's: a candidate or a reference never holds one where the read has a letter.
#[inline]
pub fn agrees_where_known(shown: &[u8], sequence: &[u8]) -> bool {
    shown == sequence
        || (shown.len() == sequence.len()
            && shown
                .iter()
                .zip(sequence)
                .all(|(&read, &other)| read == other || read == UNKNOWN_BASE))
}

/// [`agrees_where_known`] for a read that stopped before the end of the sequence: whether
/// `shown` agrees with the first `shown.len()` bases of `sequence`.
pub fn starts_where_known(sequence: &[u8], shown: &[u8]) -> bool {
    shown.len() <= sequence.len() && agrees_where_known(shown, &sequence[..shown.len()])
}

/// [`starts_where_known`] from the other end: whether `shown` agrees with the last `shown.len()`
/// bases of `sequence`.
pub fn ends_where_known(sequence: &[u8], shown: &[u8]) -> bool {
    shown.len() <= sequence.len()
        && agrees_where_known(shown, &sequence[sequence.len() - shown.len()..])
}

/// Whether an observation's bases hold an [`UNKNOWN_BASE`].
pub fn has_unknown_base(shown: &[u8]) -> bool {
    shown.contains(&UNKNOWN_BASE)
}

/// One distinct `(bases, witness, read group, flank deletion, held flank)` the reads showed at a
/// locus, with the pooled support of every read that showed it.
///
/// The fields between `num_obs` and `chain_ids` are the per-read moments the SNP
/// filters read (strand bias, base-quality error, the MAPQ multi-mapper test); an STR
/// model reduces to `num_obs` alone. Modelled on production's per-allele shape
/// (`AlleleObservation` + `AlleleSupportStats`), minus `placed_start`, which no model
/// consumes (spec §6).
///
/// **One entry is not one allele.** The identity has three axes, not one —
/// `(bases, read_witness, read_group)` — so a consumer that wants per-allele totals
/// must aggregate over witness *and* group, and one that treats each entry as an
/// allele will count the same allele several times. The aggregation is exact: every
/// support field is additive, and the merged entries share their `bases` and
/// `read_witness` by construction (spec §6).
#[derive(Debug, Clone, PartialEq)]
pub struct SequenceObservation {
    /// The observed bases — allele content, in **read** coordinates.
    pub bases: Box<[u8]>,
    /// How much of the locus a read of this sequence spanned. **Part of the
    /// identity**: a [`Complete`](ReadWitness::Complete) and an
    /// [`Partial`](ReadWitness::Partial) run of the same `bases` are different
    /// evidence and stay separate entries (spec §3).
    pub read_witness: ReadWitness,
    /// Which read group — one `@RG`, i.e. one lane — these reads came from. **Part of
    /// the identity**, so an allele supported from several groups is several observations.
    ///
    /// Carried because a per-chemistry model needs the allele × group cross **with its
    /// quality moments**: a per-group count beside one merged observation gives the
    /// first and loses the second. The near-term consumer is the STR path, whose
    /// stutter level and per-base `ε` are already fit per sample group — off groups it
    /// currently has to *infer* ("data-driven soft clusters") because the evidence did
    /// not carry the real one. The read group is it (spec §6).
    ///
    /// At the **finest** grain available, deliberately: library and experiment stay a
    /// downstream fold, so picking a grain remains the modeller's decision and not this
    /// step's guess. Free where a sample has one read group, which is most of them.
    pub read_group: ReadGroupId,
    /// How many reads showed this sequence. The whole support on the STR path, and the
    /// one field every model on both paths reduces to.
    pub num_obs: u32,
    /// Reads on the forward strand — strand bias.
    pub num_fwd: u32,
    /// Σ per-read log-error over the supporting reads — the freebayes per-read error
    /// term (production's `q_sum`).
    ///
    /// **An integer count of steps of 1/4,096 of a natural log, not a float** — see
    /// [`SummedLogError`], which carries why. The rounding happens here, where the value is
    /// computed, so that a run reading these observations straight from memory and a run
    /// reading them back from a psp see the same number rather than two floats that agree to
    /// a tolerance.
    pub q_sum: SummedLogError,
    /// Σ MAPQ over the supporting reads. With `mapq_sum_sq` and `num_obs` it recovers
    /// the mean and variance the MAPQ Welch's-t multi-mapper filter reads.
    pub mapq_sum: u32,
    /// Σ MAPQ² over the supporting reads (see `mapq_sum`).
    pub mapq_sum_sq: u64,
    /// **How likely the supporting reads are to have been placed here from another copy of the
    /// sequence**, pooled into two groups ([`MisplacementSums`]). Kept apart from `q_sum`
    /// because the likelihood weighs a read by it rather than charging it as a misread
    /// (`read_likelihoods.md` §2.1, §2.3). [`MisplacementSums::NONE`] on the STR path, which does
    /// not read it.
    pub misplacement: MisplacementSums,
    /// **The same reads split by read class** (`read_stray.md` §3.4; psp 1.6): per class, how
    /// many, their MAPQ sum and their pooled misplacement weights. Summed over the classes, the
    /// reads and the MAPQ sum equal `num_obs` and `mapq_sum`; the weights equal `misplacement`
    /// to within a step per class ([`ReadClassSplit`](crate::read::read_class::ReadClassSplit)).
    /// Empty on the STR path, which carries no misplacement weight.
    pub classes: crate::read::read_class::ReadClassSplit,
    /// How many supporting reads have at least as much of their aligned span left of the locus
    /// as right of it — freebayes' `placedLeft`, decided per read by [`read_placed_left`].
    /// The read-position half of the artifact correction weighs it
    /// (`calling_quality.md` §6.2).
    ///
    /// Until 2026-11-01 this counted reads that merely *started* left of the anchor, which is
    /// nearly every read covering a position (12,510 of 12,568 at a sample of HG002 chr20
    /// loci), so the read-position test could never fire.
    ///
    /// Its sibling `placed_start` is **not** carried: no model consumes it (spec §6).
    pub placed_left: u32,
    /// How many supporting reads had a base quality below [`LOW_BASE_QUALITY_BELOW`] inside the
    /// locus — the lowest of the read's bases there, the same base quality the read's error is
    /// minted from. The low-base-quality penalty compares the variant reads' share of these with
    /// the reference reads' (`doc/devel/ng/spec/low_base_quality.md`).
    ///
    /// **Zero on the STR path**, which has no artifact penalties to feed.
    pub num_low_quality: u32,
    /// **The ids of every read folded here** — one per read, or one per read *pair* with
    /// its mates collapsed onto a single id, and deduplicated, so this is a count of reads
    /// only where no pair overlapped itself.
    ///
    /// It answers two questions, and the second is why the reference-matching reads are
    /// named too (the owner's ruling of 2026-08-17). **Which haplotype a read came from**,
    /// which is what lets a later step chain observations at neighbouring loci into one. And
    /// **whether a read was here at all**: when a cohort locus spans several of a sample's
    /// records, a read's allele over that locus is what it showed at each of them, so a read
    /// that covered a position and agreed with the reference has to be told apart from one
    /// that never reached it. Until the ruling those were the same absence, and the merge
    /// could only invent a reference stretch the read never saw or throw the read away
    /// (`doc/devel/ng/impl_plan/cohort_merge.md` B0).
    ///
    /// **An id names a read within one walk**, and a read that straddles the boundary
    /// between two walked regions is met twice and named twice. Nothing downstream links a
    /// read across such a boundary, because a segment is never cut and no locus crosses one
    /// (`doc/devel/ng/spec/run_streaming.md` §4.3).
    ///
    /// Empty on the STR path, which does not phase and does not need to: an STR locus is one
    /// record, so [`ReadWitness`] already says whether a read spanned it.
    pub chain_ids: Vec<ChainId>,
    /// **The flank bases these reads' deletion took beside an STR segment** — part of the
    /// identity, since the same spelling of the repeat with and without a flank base missing
    /// is two sequences. [`FlankDeletion::NONE`] everywhere but on an STR segment's complete
    /// observations whose own alignment carries a deletion across the segment's edge
    /// (`str_edge_deletion_alleles.md` §4, §5.1).
    pub flank_deletion: FlankDeletion,
    /// **Which flank these reads anchored, where their witness cannot say it** — part of the
    /// identity, since one sequence read from the left flank and from the right is two pieces of
    /// evidence about the carrier's repeat (`str_bundle_loci.md` §7.6).
    ///
    /// A partial witness says its side itself when it touches one border of the locus only. One
    /// that covers the whole locus does not: the classifier lays a read's reach down from the
    /// border it anchored and clamps it to the locus (`ReadWitness::from_left`), so a read that
    /// ran past the far border from either side covers every position. **Set only there**, at an
    /// STR segment and an STR bundle alike, since both compare a partial read with the end of
    /// the repeat its flank is on (`read_likelihoods.md` §5.2); `None` on every other observation
    /// — complete ones, and partials whose witness says their side. A psp written before format
    /// 2.1 carries none, and such a read is scored from both sides, one half each
    /// ([`HeldFlank::of_witness`]).
    pub held_flank: Option<HeldFlank>,
    /// **The reference positions (1-based) where two or more of the read pairs showing these
    /// bases also show one same difference from the reference** — a substitution at base
    /// quality 20 or more, within [`SHARED_DIFFERENCE_REACH`] bases of the locus and outside
    /// it, ascending, at most [`MAX_SHARED_DIFFERENCES`] of them.
    ///
    /// **Counted over every observation of these bases at the locus**, whatever its read group
    /// or witness, so each such observation carries the same list. **Empty on the reference's
    /// own bases, wherever fewer than two read pairs show these bases, and on the STR path.**
    ///
    /// Reads from another copy of the sequence carry that copy's own differences, and reads of
    /// a real variant do not. So a heterozygote whose variant read pairs share a difference at
    /// a position where the run calls no variant was likely made by another copy. Which of
    /// these positions carry a call is known only once every record is written; the
    /// hidden-duplication filter decides it then (`doc/devel/ng/spec/hidden_paralog_filter.md`
    /// §12). Counted in the walk (`pileup::shared_differences`), because only the walk sees
    /// every read's differences.
    pub shared_differences: Box<[u32]>,
    /// **Which of [`shared_differences`](Self::shared_differences) each read pair of this
    /// observation carries**: one entry per read pair, bit `i` set when the pair shows the shared
    /// substitution at the list's position `i` (32 bits, [`MAX_SHARED_DIFFERENCES`]). A pair
    /// carrying none is a zero, so the list's length is the observation's count of read pairs.
    ///
    /// **Empty wherever the list is**, and on a pair counted at an earlier observation of the
    /// same bases (a pair is listed once per locus). Filled in the walk with the list, for the
    /// share-of-pairs rule (`impl_plan/read_stray_fingerprint.md`, "the share rule"), which was
    /// measured and removed: no rule reads it, and calling drops it as it takes each record
    /// (`run::psp_source`, `run::walker`). Format 1.7.
    pub shared_difference_masks: Box<[u32]>,
}

/// How far from a locus, in bases, a difference two of its variant read pairs share is looked
/// for: the 800 the analysis that found the signature used
/// (`doc/devel/reports/low_share_hets_linkage_2026-12-06.md` §2), beyond the far end of a short
/// read pair.
pub const SHARED_DIFFERENCE_REACH: u32 = 800;

/// The most shared-difference positions one observation keeps: the nearest to the locus. Most
/// carry none or a few — the variant's neighbouring heterozygotes on the same copy, and another
/// copy's differences — and the decision asks only whether one of them carries no call, which
/// thirty-two answers wherever fewer than thirty-two neighbouring variants share the variant's
/// reads.
pub const MAX_SHARED_DIFFERENCES: usize = 32;

/// Whether a read has at least as many aligned reference bases left of a locus as right of it —
/// freebayes' `placedLeft` (`Genotype.cpp`, `basesLeft >= basesRight`, the two counted in
/// reference bases by `Allele::bpLeft` and `bpRight`).
///
/// A real variant sits at a varied place along the reads that carry it, so about half of them
/// fall each way. An artifact made near one end of the reads — a misaligned read end, a
/// low-quality tail — piles up on one side, and the read-position test catches it by
/// comparing the variant reads' share against the reference reads' (`calling_quality.md`
/// §6.2).
///
/// All four positions are 1-based and inclusive. `basesLeft = locus_start − alignment_start`
/// and `basesRight = alignment_end − locus_end`, so the comparison is the same as asking
/// whether the read's midpoint lies at or left of the locus's, which is how it is computed:
/// in sums, without a signed count. A read that ends inside the locus has a negative count on
/// its right and is placed left. A tie goes left, as freebayes' does.
pub(crate) fn read_placed_left(
    alignment_start: u64,
    alignment_end: u64,
    locus_start: u64,
    locus_end: u64,
) -> bool {
    alignment_start + alignment_end <= locus_start + locus_end
}

/// **Which flank of an STR locus a read anchored before it ran out inside the repeat** — the
/// side its bases start from. A read that held the left flank shows the start of its carrier's
/// repeat; one that held the right flank shows its end.
///
/// A partial witness says it when it touches one border of the locus only. One that covers the
/// whole locus does not: the generator lays a read's reach down from the border it anchored and
/// clamps it to the locus ([`ReadWitness::from_left`]), so a read that ran past the far border
/// from either side covers every position. There the classifier writes the side down
/// ([`SequenceObservation::held_flank`]); [`HeldFlank::of_witness`] reads both.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum HeldFlank {
    /// The flank before the repeat's first base.
    Left,
    /// The flank after the repeat's last base.
    Right,
}

impl HeldFlank {
    /// **The flank a partial read held** — the one place this is decided, for a segment and a
    /// bundle alike. The witness, on a locus of `locus_len` positions, says it first: `Left` when
    /// it is flush with the left border only, `Right` when flush with the right border only.
    /// Where it covers the whole locus it cannot, and `recorded` — the side the classifier wrote
    /// down ([`SequenceObservation::held_flank`]) — answers. The generator records a side only
    /// there, so the two never disagree on a psp it wrote; where they would, the witness wins,
    /// since it is what the read's bases were laid on.
    ///
    /// `None` where neither says — a complete read, a whole-locus witness from a psp written
    /// before format 2.1, or a witness touching neither border, which no generator mints.
    #[must_use]
    pub fn of_witness(
        witness: &ReadWitness,
        locus_len: LocusLen,
        recorded: Option<HeldFlank>,
    ) -> Option<Self> {
        let ReadWitness::Partial { positions } = witness else {
            return None;
        };
        match (
            positions.is_flush_left(),
            positions.is_flush_right(locus_len),
        ) {
            (true, false) => Some(Self::Left),
            (false, true) => Some(Self::Right),
            _ => recorded,
        }
    }
}

/// **How many flank bases a deletion running out of an STR segment removed, on each side.**
///
/// Beside a spelling of the repeat it says what a read's sequence is over a stretch wider than
/// the segment: with `left` bases missing just before the segment and `right` just after it, the
/// read's sequence over the reference from `left` bases before the segment to `right` bases after
/// it is the spelling, nothing more. The deletion is placed as far left as the sequence allows
/// — where the generic path, which left-aligns every read, puts it — so the flank bases counted
/// here are exactly the ones the generic path sees deleted (`str_edge_deletion_alleles.md` §4).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub struct FlankDeletion {
    /// Flank bases missing just before the segment's first base.
    pub left: u8,
    /// Flank bases missing just after the segment's last base.
    pub right: u8,
}

impl FlankDeletion {
    /// No flank base missing: every observation but an edge deletion's.
    pub const NONE: Self = Self { left: 0, right: 0 };

    /// Whether no flank base is missing.
    #[must_use]
    pub fn is_none(self) -> bool {
        self == Self::NONE
    }
}

/// **Whether an insertion at a repeat's right junction belongs to the repeat** — anchored on the
/// repeat's last base, with the flank after it — given the insertion's last base and the
/// repeat's.
///
/// It belongs to the repeat exactly when the two bases are equal: left-alignment can then carry
/// the insertion into the repeat, so it is repeat content; otherwise it is the flank's. **Both
/// paths ask this one function so that each such insertion is owned by exactly one of them**: the
/// STR path keeps it in the tract's spelling when this says yes (`tract_span_from_input` in
/// `ssr.rs`), and the generic path claims it when this says no (`claimed_junction_insertion` in
/// `pileup/open_record.rs`). Two copies of the comparison that drifted apart would count such an
/// insertion twice, or not at all.
///
/// **Since STR ground covers its flank window** (`region_typing::widen_str_ground`) the edge
/// this rule judges is the window's, a few bases from the repeat, where the last base is
/// usually fixed sequence; an insertion of the repeat's own units sits inside the window and
/// never reaches it.
#[inline]
pub(crate) fn right_junction_insertion_extends_the_repeat(
    last_inserted_base: u8,
    repeat_last_base: u8,
) -> bool {
    last_inserted_base == repeat_last_base
}

/// **`bases`, read as the sequence over `extent`, respelled over the wider `target` extent**:
/// the reference flank bases between the two are added on each side. `None` when `target` does
/// not contain `extent` or reaches past the flanks the locus holds.
///
/// Read by the STR read likelihood, which compares a read and an allele whose extents differ over
/// the wider of the two, and by STR candidate selection, which asks whether two alleles so
/// respelled are one misread base apart.
pub(crate) fn respelled_over(
    bases: &[u8],
    extent: FlankDeletion,
    target: FlankDeletion,
    (left_flank, right_flank): (&[u8], &[u8]),
    out: &mut Vec<u8>,
) -> Option<()> {
    let (left, right) = (usize::from(extent.left), usize::from(extent.right));
    let (to_left, to_right) = (usize::from(target.left), usize::from(target.right));
    if to_left < left
        || to_right < right
        || to_left > left_flank.len()
        || to_right > right_flank.len()
    {
        return None;
    }
    out.clear();
    out.extend_from_slice(&left_flank[left_flank.len() - to_left..left_flank.len() - left]);
    out.extend_from_slice(bases);
    out.extend_from_slice(&right_flank[right..to_right]);
    Some(())
}

impl SequenceObservation {
    /// Whether these reads showed the reference's own bases over `reference_bases`.
    ///
    /// **The one place the comparison is written** — a byte comparison, which is all it
    /// has ever been, but not open-coded at each use, because two spellings of one test
    /// are two things that can disagree (`doc/devel/ng/arch/cohort_merge.md` §2). Its
    /// callers each keep their own sum: the census writer needs the answer per read
    /// group, the generic pre-pass needs a per-site count beside a depth, and the cohort
    /// merge needs a flat total per locus. The predicate is the shared thing; the sums
    /// are not.
    ///
    /// **It is equality, not containment.** A deletion's bases are frequently a prefix of
    /// the locus's reference — `AC` where the reference reads `ACGT` — and that is a
    /// different sequence, not a shorter spelling of the same one. Pinned by
    /// `tests::matches_reference_compares_the_bases_it_is_given`, which is there because
    /// a `starts_with` in place of the `==` passed every other test in the crate.
    ///
    /// **Raw bytes, so both sides must already be canonical.** ng's reference fetch
    /// uppercases ACGT and folds everything else to N (`ref_seq.rs`), so a soft-masked
    /// reference base cannot come back lowercase and read as a variant — but that is a
    /// dependency this predicate carries rather than enforces, and it would be silent if
    /// it broke.
    ///
    /// **What still belongs to a model is which observations to ask about.** The generic
    /// pre-pass decides what counts as an alternative read for its fit — the subset, the
    /// depth cap, the read-group grain (`parameter_estimation/generic/depth_and_alt_reads.rs`,
    /// `arch/parameter_prepass_generic.md` §2.3) — and this predicate does not touch any
    /// of that. It answers one question about one observation.
    ///
    /// **`reference_bases` must cover the same stretch these `bases` do.** For a
    /// [`Complete`](ReadWitness::Complete) observation that is the whole locus's
    /// [`reference_bases`](SampleLocusObservations::reference_bases); for a
    /// [`Partial`](ReadWitness::Partial) one it is not, since a partial's bases stop
    /// where its read's witness stopped, and handing it the whole locus's reference
    /// would report a read that matched everything it saw as non-reference. Callers that
    /// cannot supply the matching stretch should stay on
    /// [`complete_observations`](SampleLocusObservations::complete_observations).
    ///
    /// **The one-base case is settled here rather than in `memcmp`.** The generic mint writes
    /// one record per covered base, so on the tomato panel a record's reference is one byte
    /// long (`examples/ng_cohort_merge_real_cost.rs` reports 1.00 bases a record over 63
    /// accessions), and slice equality on `[u8]` reaches `memcmp` through a call whatever the
    /// length. Naming the one-byte shape lets the compiler compare two bytes in place; every
    /// other length falls through to the same slice equality as before.
    pub fn matches_reference(&self, reference_bases: &[u8]) -> bool {
        // A read missing flank bases is not the reference, whatever it spells over the repeat.
        if !self.flank_deletion.is_none() {
            return false;
        }
        // An unknown base (`UNKNOWN_BASE`) agrees with the reference's: it is evidence for no
        // sequence, so it cannot make a read non-reference.
        match (&*self.bases, reference_bases) {
            ([shown], [reference]) => shown == reference || *shown == UNKNOWN_BASE,
            (shown, reference) => agrees_where_known(shown, reference),
        }
    }
}

/// The kind of locus, plus whatever that kind adds to the shared evidence fields.
///
/// `#[non_exhaustive]` because a kind's payload fills in as the generator that mints
/// it is written. Shared vocabulary (`ng_step_interfaces.md` §2); authoritative in
/// spec §3.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum LocusKind {
    /// A SNP/indel candidate site. Its evidence is the observed alleles; no extras.
    Generic,
    /// A microsatellite tract — carries the motif and the flanks the read model needs.
    Ssr(SsrDetail),
    /// An STR bundle, measured as one STR locus over its hull (`str_bundle_loci.md` §2,
    /// §6) — carries the hull's flanks and its reference runs, where stutter is priced.
    SsrBundle(SsrBundleDetail),
}

/// What an [`LocusKind::Ssr`] locus carries — grouped so a repeat's motif and flanks
/// are present or absent together, never half.
///
/// The STR generator mints these, splitting the flanks out of the reference bases it
/// fetches (spec §3; `locus_generation_ssr.md` §1).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SsrDetail {
    /// The repeat unit.
    pub motif: Motif,
    /// The reference flank left of the tract — the read model's alignment anchor.
    /// Clamped at the contig end, so it may be shorter than the right flank.
    pub left_flank: Box<[u8]>,
    /// The reference flank right of the tract (see `left_flank`).
    pub right_flank: Box<[u8]>,
}

/// What an [`LocusKind::SsrBundle`] locus carries: the hull's two flanks, as [`SsrDetail`]
/// has them, and the hull's **reference runs** (`str_bundle_loci.md` §6.1, §6.2).
///
/// **The members are not here.** They serve only as the list of motifs the runs are looked
/// for in, and once the runs are found nothing downstream reads them (§6.2). The locus's
/// [`reference_bases`](SampleLocusObservations::reference_bases) are the hull's, so each run's
/// offset is into them. The `Default` is the empty payload — no flanks, no runs — for tests
/// and fixtures; a generator always fills all three.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SsrBundleDetail {
    /// The reference flank left of the hull. Clamped at the contig end, so it may be
    /// shorter than the right flank.
    pub left_flank: Box<[u8]>,
    /// The reference flank right of the hull (see `left_flank`).
    pub right_flank: Box<[u8]>,
    /// The hull's reference runs, in hull order and never overlapping. Empty for a bundle with
    /// no stretch at the copy floor, which is still measured and called, with no stutter
    /// modelled anywhere in it.
    pub runs: Box<[ReferenceRun]>,
}

/// Generates a sample's loci from one segment of kind `S`, streaming **one locus at a
/// time**.
///
/// `S` is the segment payload the generator consumes — `SsrSegment` for the STR generator.
/// It is a parameter on the *contract*, not an associated type inside each implementation,
/// so two generators for the same kind stay interchangeable behind `Box<dyn
/// LocusGenerator<S>>` (spec §4). A generator holds its own accessors (reference, aligner,
/// scratch) as fields, so the only per-call context is the segment and the sample's reads.
pub trait LocusGenerator<S: ?Sized> {
    /// Start a new segment: reset progress. Does no gathering and cannot fail.
    fn begin_segment(&mut self, region: GenomeRegion);

    /// [`begin_segment`](Self::begin_segment), told whether the base immediately before
    /// `region.start` is repeat-path ground — a tract, bundle or satellite region of the
    /// same contig ends at `region.start - 1`. Only the dispatcher can know this, because
    /// it sees the region stream and a generator sees one region at a time.
    ///
    /// Defaulted to drop the fact, because only the generic pileup generator acts on it:
    /// an insertion anchored on that last repeat base whose spelling the repeat path
    /// refuses is the flank's to genotype, and the walk must know the neighbour exists to
    /// claim it (`pileup/open_record.rs`, `claimed_junction_insertion`). A requested-region
    /// edge is `false` — the ground before it is not this run's, and nothing may be pulled
    /// across it.
    fn begin_segment_after_repeat_ground(
        &mut self,
        region: GenomeRegion,
        adjoins_repeat_ground: bool,
    ) {
        let _ = adjoins_repeat_ground;
        self.begin_segment(region);
    }

    /// **Start a segment whose loci go to the census and nowhere else**, walked so that it
    /// leaves no trace in the loci, ids or counts of the segments walked after it — or answer
    /// `false` and begin nothing, for a generator that cannot.
    ///
    /// Only the generic pileup generator can (`PileupGenerator::begin_census_only_segment`):
    /// the census walks the bases beside each repeat as ordinary ground through it
    /// ([`SampleLocusObservationsIterator::with_census_only_regions`]).
    fn begin_census_only_segment(&mut self, region: GenomeRegion) -> bool {
        let _ = region;
        false
    }

    /// The next locus of the segment begun, or `None` once it has no more.
    ///
    /// Called repeatedly with the same `segment` until it returns `None`; returning `None`
    /// immediately is a normal outcome, not a failure. The `segment` must be the one whose
    /// region was passed to the preceding [`begin_segment`](Self::begin_segment) — the two
    /// calls are paired, and nothing in the types enforces it. `&mut self` because a
    /// generator owns reusable scratch (alignment matrices, sampling buffers) that must not
    /// be reallocated per segment.
    fn next_locus(
        &mut self,
        segment: &S,
        reads: &SampleReads,
    ) -> Result<Option<SampleLocusObservations>, LocusGenerationError>;

    /// What this generator has counted so far, beside the shared [`LocusCounts`] — or
    /// `None` if it counts nothing of its own.
    ///
    /// Readable at any point; final once the run is drained. **This exists because a
    /// boxed generator's own counters were otherwise unreachable**: `GeneratorSlot`
    /// erases the type, so the generic generator's nine counts had no reader that was
    /// not a test, and a walk that emitted nothing for a covered region counted the
    /// truncations that explained it into a struct nobody could see (Milestone C
    /// review).
    ///
    /// Defaulted to `None` so a generator with nothing to report — `NoLoci`, a test
    /// fake — says so by saying nothing.
    fn counts(&self) -> Option<GeneratorCounts<'_>> {
        None
    }

    /// **Why this generator's reader dropped reads, per read group, over the whole walk.**
    ///
    /// Kept apart from [`counts`](Self::counts) because it is a fact about the *reader* rather
    /// than about the loci — the same reason `PileupGenerator::cursor_counts` is not a field of
    /// `PileupGeneratorCounts`, whose shape the dump tools assert byte-identical against
    /// committed baselines.
    ///
    /// Spec §8 requires a run to sum these when it finishes, or drop rates under-report
    /// silently. Empty by default, so a generator with no reader of its own — `NoLoci`, a
    /// test fake — says so by saying nothing.
    fn read_filter_counts(&self) -> Vec<(Option<ReadGroupId>, ReadFilterCounts)> {
        Vec::new()
    }
}

/// What a generator counted, tagged by which generator counted it.
///
/// **The same shape [`LocusKind`] uses**, and for the same reason: a common surface
/// with a per-kind payload, where the payload's type is the kind's own. A trait
/// method cannot return an associated type through `dyn`, and a downcast would move
/// a compile-time question to run time — so the kinds are enumerated here, exactly as
/// this module already enumerates them for loci ([`LocusKind::Ssr`] carrying
/// [`SsrDetail`]) and for slots ([`GeneratorSet`] has one named field per kind).
///
/// Borrowed, not owned: a caller reads a running tally rather than taking a snapshot
/// it then has to keep fresh.
#[derive(Debug)]
#[non_exhaustive]
pub enum GeneratorCounts<'a> {
    /// The generic (SNP/indel) pileup generator's run-level counts.
    Pileup(&'a pileup::PileupGeneratorCounts),
    /// The STR generator's run-level counts.
    Ssr(&'a ssr::SsrGeneratorCounts),
}

/// **What a generator keeps about its sample's reader across chromosomes**: which sample it
/// reads, and what the cursors it has already retired did. Both generators keep one beside
/// their own cursor, which each holds differently (the generic one inside its walker).
///
/// **One sample per generator.** A cursor is opened for one sample's files and kept, so a
/// generator handed a second sample would answer it out of the first one's files — every
/// individual in a cohort reporting the first one's reads, with no error and output of exactly
/// the right shape. [`check_sample`](Self::check_sample) refuses a foreign sample
/// ([`ForeignSample`](LocusGenerationError::ForeignSample)), and a generator adopts its sample
/// only once a cursor has opened ([`adopt`](Self::adopt)), so a failed open leaves it unclaimed
/// and a retry with the same sample still works.
///
/// **A cursor's tallies die with it**, and a generator rebuilds its cursor at every chromosome
/// change, so the retiring cursor's tallies are added here at the boundary
/// ([`retire`](Self::retire)) and the live one is asked directly when a total is wanted. A
/// reader that asked only the live cursor would report the last chromosome's figures as the
/// whole walk's — every number plausible, and short.
#[derive(Default)]
pub(crate) struct CursorLedger {
    /// The sample this generator opened its first cursor for; `None` until one opens.
    sample: Option<SampleIdentity>,
    /// What the cursors of already-retired chromosomes did.
    retired_cursor_counts: CursorCounts,
    /// Why the retired chromosomes' cursors dropped reads, per read group — keyed by the read
    /// group the reads declared, `None` for reads that named none, the key
    /// [`SampleCursor::read_group_counts`] hands back.
    retired_read_group_counts: BTreeMap<Option<ReadGroupId>, ReadFilterCounts>,
}

impl CursorLedger {
    /// **The sample `reads` belong to, or a [`ForeignSample`](LocusGenerationError::ForeignSample)
    /// error naming `region` when this generator already reads another one.**
    pub(crate) fn check_sample(
        &self,
        reads: &SampleReads,
        region: GenomeRegion,
    ) -> Result<SampleIdentity, LocusGenerationError> {
        let sample = reads.identity();
        if self.sample.as_ref().is_some_and(|opened| *opened != sample) {
            return Err(LocusGenerationError::ForeignSample { region });
        }
        Ok(sample)
    }

    /// Claim the generator for `sample` — called once a cursor for it has opened.
    pub(crate) fn adopt(&mut self, sample: SampleIdentity) {
        self.sample = Some(sample);
    }

    /// Add a retiring cursor's tallies, both the totals and the per-read-group drops, to the
    /// running totals — called at a chromosome boundary, before the cursor is dropped.
    pub(crate) fn retire<R: RawRefSeq>(&mut self, retiring: &SampleCursor<R>) {
        self.retired_cursor_counts += retiring.counts();
        for (read_group, counts) in retiring.read_group_counts() {
            self.retired_read_group_counts
                .entry(read_group)
                .or_default()
                .add(&counts);
        }
    }

    /// **What the cursors did over every chromosome walked so far**: the retired ones' totals
    /// plus the `live` cursor's, if there is one.
    #[cfg(test)]
    pub(crate) fn cursor_counts<R: RawRefSeq>(
        &self,
        live: Option<&SampleCursor<R>>,
    ) -> CursorCounts {
        let mut total = self.retired_cursor_counts;
        if let Some(cursor) = live {
            total += cursor.counts();
        }
        total
    }

    /// **Why the sample's reads were dropped, per read group, over the whole walk** — the
    /// retired cursors' drops plus the `live` cursor's, in read-group order. The entries are a
    /// read group's own and are never summed together: a library with an anomalous drop rate is
    /// the signal they exist to show.
    pub(crate) fn read_filter_counts<R: RawRefSeq>(
        &self,
        live: Option<&SampleCursor<R>>,
    ) -> Vec<(Option<ReadGroupId>, ReadFilterCounts)> {
        let mut total = self.retired_read_group_counts.clone();
        if let Some(cursor) = live {
            for (read_group, counts) in cursor.read_group_counts() {
                total.entry(read_group).or_default().add(&counts);
            }
        }
        total.into_iter().collect()
    }
}

#[cfg(test)]
/// A generator that produces no loci and reports why.
///
/// One implementation covers every kind, because it ignores the segment entirely — the
/// count-only fallback every region kind with no real generator resolves to, so that "we
/// produce nothing here" is a configuration with a reason attached rather than a silent
/// gap (spec §5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NoLoci {
    /// Why this kind produces no loci — the fact the dispatcher accounts by.
    pub reason: UnhandledReason,
}

/// **Why** a kind produces no loci — a boundary we chose vs. a gap not yet filled.
///
/// Not cosmetic: the two answer different questions ("what will this caller never cover?"
/// vs "how much does it not cover *yet*?") and must not be added together (spec §5, §7).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnhandledReason {
    /// Deliberately outside the caller's scope — e.g. satellite arrays. Permanent.
    OutOfScope,
    /// No generator written yet. Temporary by construction.
    NotImplemented,
}

#[cfg(test)]
impl<S: ?Sized> LocusGenerator<S> for NoLoci {
    fn begin_segment(&mut self, _region: GenomeRegion) {}

    fn next_locus(
        &mut self,
        _segment: &S,
        _reads: &SampleReads,
    ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
        Ok(None)
    }
}

/// A fatal, run-level failure of locus generation.
///
/// `#[non_exhaustive]`; every variant wraps an upstream error — this step mints none of its
/// own. A read that yields no observation is a tallied per-read outcome, never an error; an
/// error means the run is broken (spec §6). A reference fetch can surface two ways — through
/// the upstream walk (a typed region) or a generator's own fetch
/// ([`Reference`](Self::Reference)) — and they stay distinct because they fail in different
/// places.
///
/// # Every generator failure names the region it happened over (owner, 2026-07-29)
///
/// A region is the unit of this whole step: it is what `begin_segment` takes, what the
/// counters are keyed to, and what the clamp and the halo reason about. An error that did not
/// name one could be *believed of the wrong region*, and that is not hypothetical — the
/// generic generator shipped exactly that defect, a failed read charged to the next region
/// after it had emitted all of its own loci, and the missing region is why nobody noticed
/// ([Milestone C review](../../../doc/devel/reports/reviews/ng_locus_generation_pileup_generator_c_2026-07-29.md)).
///
/// So the four generator-raised variants carry a [`GenomeRegion`] and **none of them has a
/// `#[from]` conversion**. That is the enforcement, not an oversight: with a blanket `From`, a
/// bare `?` compiles and silently produces an error with no region, which is the state this
/// change exists to make unreachable. Attaching at the `?` site costs one `map_err` and is the
/// only moment the region is known for certain.
///
/// [`RepeatCatalog`](Self::RepeatCatalog) is the exception and carries none, because the
/// region *stream* is what failed — there is no region to name, that being the point.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum LocusGenerationError {
    /// The reference's repeat catalog — where a region stream comes from — could not be
    /// read: the file is missing, describes another reference, or cannot answer the policy
    /// asked for. The first case names the command that writes one, which is the only one a
    /// person can act on.
    #[error("reading the reference's repeat catalog during locus generation")]
    RepeatCatalog(#[from] crate::repeat_catalog::RepeatCatalogError),
    /// The read query for a region could not be **opened** — a missing or unreadable
    /// index, a contig the file does not have, a region the planner rejects.
    ///
    /// Split from [`Reads`](Self::Reads) because the two are different operational
    /// problems: "the index query for this region could not be opened" is a broken
    /// input or a bad request, "the record stream broke 40 kb in" is a truncated or
    /// corrupt file. One variant rendered them identically, and its own doc used to
    /// deny that the first could happen at all.
    ///
    /// **Since D1 this also covers pointing a long-lived cursor at a region** — the same
    /// job, done once per region against a reader that stays open instead of once against
    /// a reader that is opened for it. One condition reaching here is *not* an open
    /// failure in the sense above: `CursorError::AfterFailure` says the cursor's file broke
    /// during an **earlier** region, which by the split's own logic belongs to
    /// [`Reads`](Self::Reads). It is unreachable through the generic generator, whose
    /// `failed` latch fires first and reports the original failure; if a caller ever meets
    /// it, the message it wants is the one already reported, not this one.
    #[error("the read query for {region} could not be opened")]
    OpenReadQuery {
        region: GenomeRegion,
        #[source]
        source: IngestError,
    },
    /// A generator was handed a **different sample** from the one it was opened for.
    ///
    /// **Each sample needs its own generator.** A generator opens a reader for one sample and
    /// keeps it positioned for a whole chromosome — that is what makes it fast — but it is
    /// lent a `&SampleReads` afresh on every call. Sharing one generator between samples would
    /// therefore answer every sample out of the first one's files: no error, no empty rows, and
    /// a cohort in which every individual looks identical to the first. This is that mistake,
    /// caught.
    ///
    /// It is a caller bug, not a data problem. Correct code builds a generator per sample and
    /// never sees it.
    #[error(
        "this generator was opened for another sample, so it cannot answer for {region}: \
         give each sample its own generator"
    )]
    ForeignSample { region: GenomeRegion },
    /// A read query failed **mid-stream**, or the alignment input was malformed: the
    /// open already succeeded and reads were flowing.
    #[error("read access over {region} failed during locus generation")]
    Reads {
        region: GenomeRegion,
        #[source]
        source: IngestError,
    },
    /// A reference fetch failed — a broken reference, or a region past a contig end.
    #[error("reference fetch over {region} failed during locus generation")]
    Reference {
        region: GenomeRegion,
        #[source]
        source: RefSeqError,
    },
    /// The pileup walk failed: a malformed read, reads out of coordinate order, a
    /// record wider than the span cap, or an exhausted chain-id space. Fatal and
    /// terminal for the walk that raised it
    /// (`locus_generation_pileup.md` §7).
    ///
    /// None of the variants above covers it — they name the *inputs* failing, and this
    /// names the walk over inputs it already accepted.
    #[error("the pileup walk over {region} failed")]
    Walker {
        region: GenomeRegion,
        #[source]
        source: pileup::WalkerError,
    },
    /// **The census asked for ground beside a repeat to be walked for it alone, and the run's
    /// generic slot holds no generator that can** ([`LocusGenerator::begin_census_only_segment`]).
    /// A defect in how the run was put together, not in its inputs: every run that asks builds
    /// its generic slot with the pileup generator, which can.
    #[error(
        "the census asked for {region} to be walked for it alone, and this run's generic generator cannot"
    )]
    CensusOnlyUnsupported { region: GenomeRegion },
}

/// **A region stream that cannot fail is still a fallible stream to this iterator**, and this
/// is what lets one be handed over without inventing an error it will never raise.
///
/// [`SampleLocusObservationsIterator`] takes `Result<TypedRegion, E>` because the catalog's own
/// reader is fallible. A stream read out of an already-built list is not: the failures were
/// reported when the list was built. Such a stream says so by using
/// [`Infallible`](std::convert::Infallible) as its error, and this impl is what admits it — the
/// run's `RunSegments` is the first (`src/run/walker.rs`).
impl From<std::convert::Infallible> for LocusGenerationError {
    fn from(never: std::convert::Infallible) -> Self {
        match never {}
    }
}

impl LocusGenerationError {
    #[cfg(test)]
    /// The region the failure is attributed to, or `None` for a failure of the region
    /// *stream* itself.
    ///
    /// The region a generator attaches is **the one it was working over** — the segment
    /// it was given, not the wider span it queried, since the segment is the unit a
    /// caller can act on. The one exception is a helper that only ever knows a span
    /// (the STR read fetch), which says so where it attaches.
    ///
    /// Here so a consumer — a log line, a per-region tally — can ask without matching
    /// every variant, which is what would rot the moment a variant is added.
    pub fn region(&self) -> Option<GenomeRegion> {
        match self {
            // A catalog failure is a failure of the region *stream*, so it has no region to
            // name — that being the point of keeping it apart from the rest.
            LocusGenerationError::RepeatCatalog(_) => None,
            LocusGenerationError::OpenReadQuery { region, .. }
            | LocusGenerationError::ForeignSample { region }
            | LocusGenerationError::Reads { region, .. }
            | LocusGenerationError::Reference { region, .. }
            | LocusGenerationError::Walker { region, .. }
            | LocusGenerationError::CensusOnlyUnsupported { region } => Some(*region),
        }
    }
}

/// The running tally — "no silent caps": every region and every base is accounted for, so
/// "how much genome does this caller not cover, and how much of that is temporary?" is
/// answerable from the counts alone. The base counters are the other half of why `SsrBundle`
/// and `Satellite` exist as types rather than holes (spec §7).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LocusCounts {
    /// Typed regions dispatched — the total, which partitions **exactly** into
    /// `regions_handled` plus the two unhandled counters (spec §13.2). **The bases partition
    /// the same way**, into `regions_handled_bp` and the two unhandled base counters.
    pub regions_in: u64,
    /// Regions routed to a filled generator, whatever number of loci it then emitted
    /// (including zero). With the two unhandled counters this sums to `regions_in`.
    pub regions_handled: u64,
    /// The bases those `regions_handled` regions cover — **the ground this caller spoke for**.
    ///
    /// **Added 2026-09-01, and what it makes answerable is a question the region counts alone
    /// cannot.** Typed regions differ in length by orders of magnitude, so half the regions can
    /// be a twentieth of the ground: a run reporting "9,000 of 10,000 regions handled" says
    /// nothing about how much genome it covered. With the two unhandled base counters beside
    /// it, this completes the partition in bases as `regions_handled` completes it in regions,
    /// so *what fraction of the analysed ground did this run call* has an answer.
    pub regions_handled_bp: u64,
    /// Loci emitted, across every generator. **Not** a region count — one handled region
    /// yields zero, one, or many.
    pub loci_emitted: u64,
    /// Regions that produced no loci because no generator is filled for their kind.
    /// **Temporary** by construction.
    pub unhandled_not_implemented: u64,
    /// The bases those `unhandled_not_implemented` regions cover.
    pub unhandled_not_implemented_bp: u64,
    /// Regions deliberately outside scope (satellites). **Permanent.**
    pub unhandled_out_of_scope: u64,
    /// The bases those `unhandled_out_of_scope` regions cover.
    pub unhandled_out_of_scope_bp: u64,
}

impl LocusCounts {
    /// Charge one unhandled region, of `bp` bases, to the counter its reason names — the one
    /// place the two kinds of nothing are kept apart (spec §5, §7).
    fn record_unhandled(&mut self, reason: UnhandledReason, bp: u64) {
        match reason {
            UnhandledReason::NotImplemented => {
                self.unhandled_not_implemented += 1;
                self.unhandled_not_implemented_bp += bp;
            }
            UnhandledReason::OutOfScope => {
                self.unhandled_out_of_scope += 1;
                self.unhandled_out_of_scope_bp += bp;
            }
        }
    }
}

/// One region kind's generator, or the reason it has none.
///
/// A **trait object** so a generator can be swapped per run without the dispatcher being
/// generic over each kind's concrete type — the lab's `Box<dyn _>` choice
/// (`ng_step_interfaces.md` §4). `Unfilled` carries the reason the dispatcher accounts by:
/// the `NoLoci` configuration kept as data, so plugging in a real generator is a one-line
/// change at the set (spec §5).
///
/// The trait object carries **a `Send` bound, since 2026-09-01** — the condition its own
/// earlier note named ("if a `GeneratorSet` is ever moved onto a producer thread … this
/// becomes `dyn LocusGenerator<S> + Send`") arrived with the merge's parallel cover, which
/// sweeps a calling run's walkers across threads, one thread at a time. A generator filled
/// into a slot must therefore be `Send`; none holds thread-affine state, and the compiler
/// checks it here rather than at whichever driver first crosses a thread.
pub enum GeneratorSlot<S: ?Sized> {
    /// A generator supplied for this kind.
    Generator(Box<dyn LocusGenerator<S> + Send>),
    /// No generator; account every region of this kind to the reason.
    Unfilled(UnhandledReason),
}

impl<S: ?Sized> GeneratorSlot<S> {
    /// Begin a region on this slot: reset a real generator, or account the region as
    /// unhandled. Returns whether a generator is filled, so the dispatcher knows whether
    /// there are loci to pull.
    fn begin(
        &mut self,
        region: GenomeRegion,
        bp: u64,
        counts: &mut LocusCounts,
        adjoins_repeat_ground: bool,
    ) -> bool {
        match self {
            GeneratorSlot::Generator(generator) => {
                generator.begin_segment_after_repeat_ground(region, adjoins_repeat_ground);
                true
            }
            GeneratorSlot::Unfilled(reason) => {
                counts.record_unhandled(*reason, bp);
                false
            }
        }
    }

    /// The next locus from a filled slot. An unfilled slot yields `None` — though the
    /// dispatcher never asks one, since [`begin`](Self::begin) reported it not filled.
    fn next(
        &mut self,
        segment: &S,
        reads: &SampleReads,
    ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
        match self {
            GeneratorSlot::Generator(generator) => generator.next_locus(segment, reads),
            GeneratorSlot::Unfilled(_) => Ok(None),
        }
    }

    /// What the generator in this slot has counted, or `None` — for an unfilled slot,
    /// or a generator that counts nothing of its own.
    fn counts(&self) -> Option<GeneratorCounts<'_>> {
        match self {
            GeneratorSlot::Generator(generator) => generator.counts(),
            GeneratorSlot::Unfilled(_) => None,
        }
    }

    /// Why this slot's generator dropped reads, per read group — nothing for an unfilled slot,
    /// which read none.
    fn read_filter_counts(&self) -> Vec<(Option<ReadGroupId>, ReadFilterCounts)> {
        match self {
            GeneratorSlot::Generator(generator) => generator.read_filter_counts(),
            GeneratorSlot::Unfilled(_) => Vec::new(),
        }
    }
}

/// The set of generators the dispatcher routes to — one slot per region kind — plus the
/// running tally and the one-region-at-a-time cursor.
///
/// `Satellite` has no slot: it is out of scope for the whole caller and always accounted
/// `OutOfScope` (spec §5). The other three kinds each hold a [`GeneratorSlot`]. This is the
/// `GeneratorSet` the arch left as an impl-time confirmation, pinned here; the payload type
/// for `Generic` is `()`, and `SsrBundle`'s is the bundle's members (2026-10-11).
pub struct GeneratorSet {
    ssr: GeneratorSlot<SsrSegment>,
    generic: GeneratorSlot<()>,
    /// Handed each bundle's members — the motifs its reference runs are looked for in
    /// (`str_bundle_loci.md` §6.1).
    ssr_bundle: GeneratorSlot<[BundleMember]>,
    counts: LocusCounts,
    /// The region whose generator is mid-stream, if any. `None` between regions.
    current: Option<TypedRegion>,
    /// The reach of the last repeat-path region dispatched — `Some((contig, end))` when the
    /// previously begun region was a tract, bundle or satellite, `None` after a generic
    /// one. What [`begin_region`](Self::begin_region) folds into the *next* region's
    /// begin: a generic region starting one base after this reach adjoins repeat ground,
    /// and its walk may claim a junction insertion anchored on that last repeat base
    /// (`pileup/open_record.rs`, `claimed_junction_insertion`). Kept here because the
    /// dispatcher is the only thing that sees the region stream whole.
    repeat_ground_reach: Option<(ContigId, u64)>,
}

impl GeneratorSet {
    /// A set with a generator (or a reason) chosen for each kind.
    pub fn new(
        ssr: GeneratorSlot<SsrSegment>,
        generic: GeneratorSlot<()>,
        ssr_bundle: GeneratorSlot<[BundleMember]>,
    ) -> Self {
        Self {
            ssr,
            generic,
            ssr_bundle,
            counts: LocusCounts::default(),
            current: None,
            repeat_ground_reach: None,
        }
    }

    /// A set with no real generator — every kind falls back to its `NoLoci` reason, which is
    /// what this shape ships (spec §2): `SsrSegment` / `Generic` / `SsrBundle` are
    /// `NotImplemented` until a generator is supplied; `Satellite` is always `OutOfScope`.
    pub fn all_unimplemented() -> Self {
        Self::new(
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
        )
    }

    /// The running tally — readable at any point, final once the stream is exhausted.
    pub fn counts(&self) -> &LocusCounts {
        &self.counts
    }

    #[cfg(test)]
    /// What the **STR** generator has counted, if one is filled and counts anything.
    pub fn ssr_counts(&self) -> Option<GeneratorCounts<'_>> {
        self.ssr.counts()
    }

    /// What the **generic** generator has counted, if one is filled and counts anything.
    ///
    /// One accessor per slot rather than one keyed by [`RegionKind`]: the kinds are
    /// already three named fields here, and a key would have to carry a payload
    /// (`RegionKind::SsrSegment` holds a segment) that has nothing to do with reading a
    /// tally.
    pub fn generic_counts(&self) -> Option<GeneratorCounts<'_>> {
        self.generic.counts()
    }

    /// Times the generic generator left a read out because an indel of its own would have made a
    /// record too wide to walk; zero where no such generator counts.
    #[must_use]
    pub fn reads_left_out_as_too_wide(&self) -> u64 {
        match self.generic_counts() {
            Some(GeneratorCounts::Pileup(counts)) => counts.reads_left_out_as_too_wide,
            _ => 0,
        }
    }

    /// **Why this sample's reads were dropped, per read group, summed over every generator of
    /// the set** — spec §8's finish-time tally, which a run reports.
    ///
    /// **Summed and not one accessor a slot**, unlike the three above: each generator drives a
    /// reader of its own over the same sample's files, so a read group's drops are spread
    /// across whichever generators walked its ground and no single slot holds the sample's
    /// answer. The three counts above are per-generator facts a reader compares; this is one
    /// fact about the sample.
    #[must_use]
    pub fn read_filter_counts(&self) -> Vec<(Option<ReadGroupId>, ReadFilterCounts)> {
        let mut total: std::collections::BTreeMap<Option<ReadGroupId>, ReadFilterCounts> =
            std::collections::BTreeMap::new();
        for slot_counts in [
            self.ssr.read_filter_counts(),
            self.generic.read_filter_counts(),
            self.ssr_bundle.read_filter_counts(),
        ] {
            for (read_group, counts) in slot_counts {
                total.entry(read_group).or_default().add(&counts);
            }
        }
        total.into_iter().collect()
    }

    /// **Walk `region` as ordinary ground for the census alone, appending its loci to `into`.**
    ///
    /// Driven to exhaustion here, between two regions of the stream: the previous region must
    /// be drained, and the next not yet begun. Nothing of the set's own state moves — not the
    /// tally, not which region is current, not the repeat-ground neighbour the next region is
    /// told about — and the generic generator promises the same of its own
    /// ([`LocusGenerator::begin_census_only_segment`]), so the stream's loci are what they would
    /// be without this call.
    ///
    /// # Errors
    ///
    /// The generic generator's own failures, and
    /// [`CensusOnlyUnsupported`](LocusGenerationError::CensusOnlyUnsupported) when the generic
    /// slot is unfilled or holds a generator that cannot walk a region for the census alone.
    pub fn census_only_loci(
        &mut self,
        region: GenomeRegion,
        reads: &SampleReads,
        into: &mut VecDeque<SampleLocusObservations>,
    ) -> Result<(), LocusGenerationError> {
        let GeneratorSlot::Generator(generic) = &mut self.generic else {
            return Err(LocusGenerationError::CensusOnlyUnsupported { region });
        };
        if !generic.begin_census_only_segment(region) {
            return Err(LocusGenerationError::CensusOnlyUnsupported { region });
        }
        while let Some(locus) = generic.next_locus(&(), reads)? {
            into.push_back(locus);
        }
        Ok(())
    }

    /// Begin a region: count it, and ready its generator if one is filled. Every region is
    /// counted in `regions_in`; a handled kind also in `regions_handled`, an unfilled kind in
    /// its unhandled counter. Infallible — resetting a generator cannot fail (spec §4).
    ///
    /// Call only after the previous region is drained (`next_locus` returned `None`); calling
    /// over an undrained region silently abandons its remaining loci. The iterator upholds
    /// this, which is why it is a documented contract rather than a runtime guard.
    pub fn begin_region(&mut self, region: TypedRegion) {
        self.counts.regions_in += 1;
        let bp = region.region.len();
        // Copied out (GenomeRegion is Copy) only for readability, so `region` can still move
        // into `current` below.
        let geometry = region.region;
        // Whether the base before this region is repeat-path ground: the previously
        // dispatched region was a tract, bundle or satellite and ends exactly one base
        // earlier on the same contig. Typed regions tile each contig gap-free and in
        // order, so this reads the stream rather than re-deriving the partition.
        let adjoins_repeat_ground = self.repeat_ground_reach.is_some_and(|(contig, end)| {
            contig == geometry.contig && end + 1 == geometry.start.get()
        });
        self.repeat_ground_reach = (!matches!(region.kind, RegionKind::Generic))
            .then_some((geometry.contig, geometry.end.get()));
        let filled = match &region.kind {
            RegionKind::Satellite => {
                self.counts
                    .record_unhandled(UnhandledReason::OutOfScope, bp);
                false
            }
            // **An STR segment widened over its flank window is measured as a one-member bundle
            // over its region** (`region_typing::widen_str_ground`): a read's allele is its bases
            // across the repeat and those flanks, whatever its CIGAR wrote there, and stutter is
            // priced in the repeat run found in it. One typing could not widen — a neighbouring
            // repeat feature exactly the anchor's length away on both sides — is measured alone.
            RegionKind::SsrSegment(segment) if is_widened(segment, geometry) => self
                .ssr_bundle
                .begin(geometry, bp, &mut self.counts, adjoins_repeat_ground),
            RegionKind::SsrSegment(_) => {
                self.ssr
                    .begin(geometry, bp, &mut self.counts, adjoins_repeat_ground)
            }
            RegionKind::SsrBundle { .. } => {
                self.ssr_bundle
                    .begin(geometry, bp, &mut self.counts, adjoins_repeat_ground)
            }
            RegionKind::Generic => {
                self.generic
                    .begin(geometry, bp, &mut self.counts, adjoins_repeat_ground)
            }
        };
        if filled {
            self.counts.regions_handled += 1;
            self.counts.regions_handled_bp += bp;
        }
        self.current = filled.then_some(region);
    }

    /// The next locus of the region begun by [`begin_region`](Self::begin_region), or `None`
    /// once it — or an unfilled/absent region — has no more. After a `None` the caller pulls
    /// the next region and calls `begin_region` again. Holds **one region at a time**: no
    /// buffer of loci (spec §6).
    pub fn next_locus(
        &mut self,
        reads: &SampleReads,
    ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
        let Some(region) = self.current.take() else {
            return Ok(None);
        };
        let produced = match &region.kind {
            RegionKind::SsrSegment(segment) if is_widened(segment, region.region) => {
                let member = [BundleMember::new(
                    segment.start(),
                    segment.end(),
                    segment.motif(),
                )];
                self.ssr_bundle.next(&member, reads)
            }
            RegionKind::SsrSegment(segment) => self.ssr.next(segment, reads),
            RegionKind::Generic => self.generic.next(&(), reads),
            RegionKind::SsrBundle { members } => self.ssr_bundle.next(members, reads),
            // Satellite is never made current — begin_region reports it unfilled.
            RegionKind::Satellite => Ok(None),
        }?;
        match produced {
            Some(locus) => {
                self.counts.loci_emitted += 1;
                self.current = Some(region); // more may follow; keep driving it.
                Ok(Some(locus))
            }
            None => Ok(None),
        }
    }
}

/// **Whether an STR segment's region was widened over its flanks**
/// ([`widen_str_ground`](crate::region_typing::widen_str_ground)).
fn is_widened(segment: &SsrSegment, region: GenomeRegion) -> bool {
    region.start.get() != segment.start() || region.end.get() != segment.end()
}

/// Lazily turns a typed-region stream into a sample's loci — the public surface of locus
/// generation.
///
/// Holds **no buffer of loci**: it drives the current region one locus at a time via the
/// [`GeneratorSet`], and only when that region is exhausted pulls the next from the stream,
/// so exactly one locus is resident regardless of how many a region yields (spec §6, §9).
/// Loci come out in the stream's order, which is coordinate order (spec §2).
///
/// Generic over the region stream `T` so a `Vec` can stand in for the catalog's own
/// region reader in tests. The generator set is a concrete [`GeneratorSet`] — the
/// per-run swap lives in its trait-object slots, not in a type parameter.
pub struct SampleLocusObservationsIterator<T> {
    regions: T,
    // **`generators` must be dropped before `reads`** (C4, plan 3 — the choice the
    // pileup generator's FIXME left to this step). Declaring it first is no longer
    // what enforces that: the `Drop` impl below releases it explicitly, so a future
    // edit that reorders these fields cannot silently undo the property. The order
    // is kept anyway, as the cheaper of the two mechanisms.
    //
    // Since 2026-07-28 a region stream owns its files by `Arc` rather than
    // borrowing them, so it may outlive the `SampleReads` that made it — and a
    // generator holds one such reader across `next_locus` calls. Rust drops
    // fields in declaration order: with `reads` first, a reader a generator was
    // still holding would fold its drop tally into an `AlignmentFile` that only
    // that reader owns and that is freed in the same breath. The reads already
    // emitted are unaffected and the pooled reader still goes back; what is lost
    // is the ability to *read* that tally through `SampleReads::counts` — a
    // silent under-report of drop rates, not a crash.
    //
    // **How long a generator holds one widened at D1, and the release below is
    // now the ordinary case rather than the exceptional one.** The STR generator
    // still holds a per-region stream and drops it when the region drains, so a
    // run driven to exhaustion leaves it holding nothing. The generic generator
    // holds a *cursor per chromosome*: `end_walk` clears only the region walk, so
    // the cursor survives every region and is released when the generator is.
    // Draining the run no longer empties it.
    //
    // **No test can fail if this breaks, and that is a property of the types
    // rather than an omission** — see the `Drop` impl for what it would take.
    generators: GeneratorSet,
    reads: SampleReads,
    /// Latched on clean exhaustion or a fatal error — the fused contract.
    done: bool,
    /// The regions walked for the census alone, and the loci they gave that the census has not
    /// taken yet — `None` unless [`with_census_only_regions`](Self::with_census_only_regions).
    census_only: Option<CensusOnlyRegions>,
}

/// **Ground walked for the census and for nothing else**, through the stream's own generic
/// generator ([`SampleLocusObservationsIterator::with_census_only_regions`]).
struct CensusOnlyRegions {
    /// Sorted by contig and start, not overlapping.
    regions: Arc<SpanList>,
    /// The first of `regions` not walked yet.
    next: usize,
    /// Loci walked and not yet taken. A census-only region is a few bases beside a repeat, so
    /// this holds a handful of loci at a time.
    loci: VecDeque<SampleLocusObservations>,
}

impl<T> SampleLocusObservationsIterator<T> {
    /// `regions` is the typed-region stream, `reads` the sample's reads, `generators` the set
    /// the dispatcher routes to (spec §6). (No `LocusConfig` yet — it lands when it has a
    /// field; an empty one would be a dormant lever.)
    pub fn new(regions: T, reads: SampleReads, generators: GeneratorSet) -> Self {
        Self {
            regions,
            reads,
            generators,
            done: false,
            census_only: None,
        }
    }

    /// **Also walk `regions` — ordinary ground — for the census alone**, through this stream's
    /// own generic generator, and keep their loci for
    /// [`next_census_only_locus_before`](Self::next_census_only_locus_before) rather than
    /// yielding them.
    ///
    /// What it is for: the bases beside each repeat, which calling reads as part of the repeat
    /// and the census still counts as ordinary ground (`CensusPlan::str_flanks`). Walked here,
    /// they share the stream's cursor instead of needing a second walk over the same files.
    ///
    /// **When each is walked.** Every census-only region starting at or before a region's last
    /// base is walked before that region begins, and the rest once the stream is spent. So a
    /// census-only locus is always waiting before any stream locus starting after it is
    /// yielded, which is what lets a consumer interleave the two in start order; and the
    /// regions the generic generator is pointed at stay in start order, which is what lets its
    /// cursor reuse the reads it holds. The stream's own loci, ids and tally are what they
    /// would be without this ([`GeneratorSet::census_only_loci`]).
    ///
    /// `regions` must be sorted by contig and start and not overlap.
    #[must_use]
    pub fn with_census_only_regions(mut self, regions: Arc<SpanList>) -> Self {
        self.census_only = Some(CensusOnlyRegions {
            regions,
            next: 0,
            loci: VecDeque::new(),
        });
        self
    }

    /// **The first census-only locus not yet taken, if it starts before `until`** (whatever its
    /// start when `until` is `None`) — see
    /// [`with_census_only_regions`](Self::with_census_only_regions).
    pub fn next_census_only_locus_before(
        &mut self,
        until: Option<(ContigId, Position)>,
    ) -> Option<SampleLocusObservations> {
        let census_only = self.census_only.as_mut()?;
        let due = census_only.loci.front().is_some_and(|locus| {
            until.is_none_or(|at| (locus.region.contig, locus.region.start) < at)
        });
        if due {
            census_only.loci.pop_front()
        } else {
            None
        }
    }

    /// Walk every census-only region starting at or before `through` (all of them when
    /// `None`) that has not been walked yet.
    fn walk_census_only_through(
        &mut self,
        through: Option<(ContigId, Position)>,
    ) -> Result<(), LocusGenerationError> {
        let Some(census_only) = self.census_only.as_mut() else {
            return Ok(());
        };
        while let Some(region) = census_only.regions.get(census_only.next) {
            if through.is_some_and(|at| (region.contig, region.start) > at) {
                break;
            }
            census_only.next += 1;
            self.generators
                .census_only_loci(region, &self.reads, &mut census_only.loci)?;
        }
        Ok(())
    }

    /// The running tally — current at any point, final once the stream is exhausted.
    pub fn counts(&self) -> &LocusCounts {
        self.generators.counts()
    }

    /// The generator set, for the per-generator counts the shared tally does not carry
    /// ([`GeneratorSet::generic_counts`] and its siblings).
    ///
    /// The whole set rather than three more forwarding methods: it is handed out by
    /// `&`, so a caller can read every slot's tally and change none of them.
    pub fn generators(&self) -> &GeneratorSet {
        &self.generators
    }
}

impl<T, E> Iterator for SampleLocusObservationsIterator<T>
where
    T: Iterator<Item = Result<TypedRegion, E>>,
    E: Into<LocusGenerationError>,
{
    type Item = Result<SampleLocusObservations, LocusGenerationError>;

    /// Pull loci from the current region; when it is exhausted, take the next region and
    /// begin it. A fatal error — from a generator or the upstream walk — is yielded once as
    /// `Some(Err(_))` and then the iterator is done, so `?` makes it un-ignorable rather than
    /// a silent end of stream (spec §6).
    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        loop {
            match self.generators.next_locus(&self.reads) {
                Ok(Some(locus)) => return Some(Ok(locus)),
                Err(error) => {
                    self.done = true;
                    return Some(Err(error));
                }
                Ok(None) => match self.regions.next() {
                    Some(Ok(region)) => {
                        let last_base = (region.region.contig, region.region.end);
                        if let Err(error) = self.walk_census_only_through(Some(last_base)) {
                            self.done = true;
                            return Some(Err(error));
                        }
                        self.generators.begin_region(region);
                    }
                    Some(Err(error)) => {
                        self.done = true;
                        return Some(Err(error.into()));
                    }
                    None => {
                        self.done = true;
                        if let Err(error) = self.walk_census_only_through(None) {
                            return Some(Err(error));
                        }
                        return None;
                    }
                },
            }
        }
    }
}

impl<T, E> std::iter::FusedIterator for SampleLocusObservationsIterator<T>
where
    T: Iterator<Item = Result<TypedRegion, E>>,
    E: Into<LocusGenerationError>,
{
}

impl<T> Drop for SampleLocusObservationsIterator<T> {
    /// **Release the generators while `reads` is still alive.** A generator holds
    /// a region stream that owns its files by `Arc`, and that stream folds its
    /// drop tally into an `AlignmentFile` on the way out; if `reads` — the only
    /// other holder — has gone first, the tally lands in an object nobody can
    /// read and is freed with it. Silent: no crash, no wrong locus, just a drop
    /// rate under-reported by whatever the abandoned region had counted.
    ///
    /// Field order already gives this (Rust drops fields in declaration order,
    /// and `generators` is declared first). This is here because that made the
    /// property depend on a line's *position* in a struct, guarded by a comment —
    /// and the failure is invisible, so a reorder would not announce itself. With
    /// both, the order is an optimisation and this is the guarantee.
    ///
    /// **Nothing can test it, and the reason is worth stating rather than
    /// leaving as an absence** (owner-facing decision, 2026-07-30). Observing the
    /// tally after the drop needs a second handle onto the same files;
    /// `SampleReads` is deliberately not `Clone` and does not expose them, so the
    /// test costs a widening of that type — the shape is
    /// `read::input::open_bam::tests::a_stream_outliving_every_other_handle_still_banks_its_reader_and_tally`,
    /// one layer down, where the handle exists. Deleting this impl fails no test;
    /// it is a defence, not a checked invariant, and it is cheap because the
    /// replacement set allocates nothing.
    fn drop(&mut self) {
        drop(std::mem::replace(
            &mut self.generators,
            GeneratorSet::all_unimplemented(),
        ));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::repeat_catalog::RepeatCatalogError;
    use crate::types::{ContigId, Position, ReadGroupId};

    fn region(start: u64, end: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(0),
            start: Position(start),
            end: Position(end),
        }
    }

    /// A one-run partial witness, in the offset-and-length spelling these depth fixtures
    /// were written in. C2 made `Partial`'s payload a set; a fixture that says "four
    /// positions from offset three" still reads as the constraint it is.
    fn partial_run(offset_in_locus: u16, positions_covered: u16) -> ReadWitness {
        ReadWitness::Partial {
            positions: WitnessedLocusPositions::one_run_from_offset_and_length(
                offset_in_locus,
                positions_covered,
            )
            .expect("a run covering at least one position"),
        }
    }

    /// An observation of `bases` with `num_obs` reads at a given witness — the moment
    /// fields are irrelevant to the depth derivation, so they are fixed.
    fn obs(bases: &[u8], read_witness: ReadWitness, num_obs: u32) -> SequenceObservation {
        SequenceObservation {
            misplacement: crate::types::MisplacementSums::NONE,
            classes: crate::read::read_class::ReadClassSplit::none(),
            shared_differences: Box::default(),
            shared_difference_masks: Box::default(),
            flank_deletion: crate::locus_generation::FlankDeletion::NONE,
            held_flank: None,
            bases: Box::from(bases),
            read_witness,
            read_group: ReadGroupId(0),
            num_obs,
            num_fwd: 0,
            q_sum: SummedLogError::from_nats(0.0),
            mapq_sum: 0,
            mapq_sum_sq: 0,
            placed_left: 0,
            num_low_quality: 0,
            chain_ids: Vec::new(),
        }
    }

    fn locus(region: GenomeRegion, observed: Vec<SequenceObservation>) -> SampleLocusObservations {
        SampleLocusObservations {
            chain_id_base: 0,
            region,
            reference_bases: Box::from(&b""[..]),
            observations: observed,
            reads_without_observation: 0,
            reads_discarded_by_cap: 0,
            kind: LocusKind::Generic,
        }
    }

    /// A minimal real `SampleReads` over the read-ingestion test fixtures — one indexed BAM
    /// naming one sample, opened against the fixture reference. Constructing `SampleReads`
    /// needs alignment files, so this is the cheapest honest handle; the `NoLoci` path never
    /// reads it, but the signature requires one. Returns the temp dirs so they outlive the
    /// handle.
    fn sample_reads_over_fixture() -> (tempfile::TempDir, tempfile::TempDir, SampleReads) {
        use crate::read::filtering::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference, header, indexed_bam, matching_contigs, read_named_with_length,
        };

        let (reference_dir, reference) = fixture_reference(false);
        let records = vec![read_named_with_length("r0", 0, 1, 30)];
        let (bam_dir, bam_path) = indexed_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg1", Some("NA12878"))],
            ),
            &records,
        );
        let reads =
            SampleReads::open_only_sample(&[bam_path], &reference, ReadFilterConfig::default())
                .expect("the fixture sample opens");
        (reference_dir, bam_dir, reads)
    }

    /// `NoLoci` is a `LocusGenerator` for any segment type, emits no locus, and carries its
    /// reason for the dispatcher to account by (spec §5).
    #[test]
    fn no_loci_emits_nothing_and_carries_its_reason() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let mut generator = NoLoci {
            reason: UnhandledReason::OutOfScope,
        };
        // Driven over `()` as the segment — NoLoci ignores it, as it does every kind. The
        // segment type must be named because NoLoci implements the trait for *every* `S`.
        LocusGenerator::<()>::begin_segment(&mut generator, region(1, 5));
        let out = LocusGenerator::<()>::next_locus(&mut generator, &(), &reads).unwrap();
        assert!(out.is_none(), "NoLoci produces no locus");
        assert_eq!(generator.reason, UnhandledReason::OutOfScope);
    }

    fn typed(kind: RegionKind, start: u64, end: u64) -> TypedRegion {
        TypedRegion {
            region: region(start, end),
            kind,
        }
    }

    fn an_ssr_segment(start: u64, end: u64) -> RegionKind {
        RegionKind::SsrSegment(
            SsrSegment::new("chr1".into(), start, end, Motif::new(b"AT").unwrap(), 1.0).unwrap(),
        )
    }

    fn a_bundle() -> RegionKind {
        use crate::region_typing::BundleMember;
        RegionKind::SsrBundle {
            members: vec![BundleMember::new(100, 160, Motif::new(b"AT").unwrap())]
                .into_boxed_slice(),
        }
    }

    /// Drive one region through the dispatcher to exhaustion, collecting its loci.
    fn drain_region(
        set: &mut GeneratorSet,
        region: TypedRegion,
        reads: &SampleReads,
    ) -> Vec<SampleLocusObservations> {
        set.begin_region(region);
        let mut out = Vec::new();
        while let Some(locus) = set.next_locus(reads).unwrap() {
            out.push(locus);
        }
        out
    }

    /// Every kind is accounted, and the two kinds of nothing land in **different** counters
    /// — the check that §5's distinction survives contact with code (spec §13.1, §13.3).
    #[test]
    fn all_unimplemented_accounts_every_kind_and_keeps_the_two_nothings_apart() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let mut set = GeneratorSet::all_unimplemented();

        // Distinct spans so the base counters are individually checkable.
        for region in [
            typed(RegionKind::Generic, 1, 10),      // 10 bp → NotImplemented
            typed(an_ssr_segment(20, 25), 20, 25),  // 6 bp → NotImplemented
            typed(a_bundle(), 100, 160),            // 61 bp → NotImplemented
            typed(RegionKind::Satellite, 200, 400), // 201 bp → OutOfScope
        ] {
            assert!(
                drain_region(&mut set, region, &reads).is_empty(),
                "an unimplemented set emits no loci"
            );
        }

        let counts = set.counts();
        assert_eq!(counts.regions_in, 4);
        assert_eq!(counts.regions_handled, 0);
        assert_eq!(counts.loci_emitted, 0);
        assert_eq!(counts.unhandled_not_implemented, 3);
        assert_eq!(counts.unhandled_not_implemented_bp, 10 + 6 + 61);
        assert_eq!(counts.unhandled_out_of_scope, 1);
        assert_eq!(counts.unhandled_out_of_scope_bp, 201);
        // Nothing is unaccounted for: regions_in partitions exactly (spec §13.2).
        assert_eq!(
            counts.regions_in,
            counts.regions_handled
                + counts.unhandled_not_implemented
                + counts.unhandled_out_of_scope,
        );
    }

    /// A generator emitting a fixed number of loci per segment — a stand-in for a real one,
    /// so the filled-slot path (loci counted, region *handled* not *unhandled*) is exercised
    /// even though this shape ships only `NoLoci`. Generic over the segment type so it fits
    /// any kind's slot, which is what lets one routing test distinguish the three.
    struct FixedCountGenerator {
        per_segment: u32,
        remaining: u32,
    }

    impl<S: ?Sized> LocusGenerator<S> for FixedCountGenerator {
        fn begin_segment(&mut self, _region: GenomeRegion) {
            self.remaining = self.per_segment;
        }

        fn next_locus(
            &mut self,
            _segment: &S,
            _reads: &SampleReads,
        ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
            if self.remaining == 0 {
                return Ok(None);
            }
            self.remaining -= 1;
            Ok(Some(locus(region(1, 1), Vec::new())))
        }
    }

    fn generator<S: ?Sized>(per_segment: u32) -> GeneratorSlot<S> {
        GeneratorSlot::Generator(Box::new(FixedCountGenerator {
            per_segment,
            remaining: 0,
        }))
    }

    /// Each kind reaches **its own** slot (spec §13.1). Distinguishable generators (2 / 3 / 5
    /// loci per segment) make a mis-route show up as the wrong count, which indistinguishable
    /// `NoLoci` slots could not.
    #[test]
    fn each_kind_routes_to_its_own_slot() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let mut set = GeneratorSet::new(
            GeneratorSlot::Generator(Box::new(FixedCountGenerator {
                per_segment: 2,
                remaining: 0,
            })),
            generator(3),
            generator(5),
        );

        assert_eq!(
            drain_region(&mut set, typed(an_ssr_segment(20, 25), 20, 25), &reads).len(),
            2,
            "SsrSegment → the ssr slot"
        );
        assert_eq!(
            drain_region(&mut set, typed(RegionKind::Generic, 1, 10), &reads).len(),
            3,
            "Generic → the generic slot"
        );
        assert_eq!(
            drain_region(&mut set, typed(a_bundle(), 100, 160), &reads).len(),
            5,
            "SsrBundle → the bundle slot"
        );
        assert_eq!(
            drain_region(&mut set, typed(RegionKind::Satellite, 200, 400), &reads).len(),
            0,
            "Satellite has no slot"
        );

        let counts = set.counts();
        assert_eq!(counts.regions_in, 4);
        assert_eq!(counts.regions_handled, 3);
        assert_eq!(counts.loci_emitted, 2 + 3 + 5);
        assert_eq!(counts.unhandled_out_of_scope, 1);
        assert_eq!(counts.unhandled_not_implemented, 0);
        assert_eq!(
            counts.regions_in,
            counts.regions_handled
                + counts.unhandled_not_implemented
                + counts.unhandled_out_of_scope,
        );
    }

    /// A filled slot's region is *handled*: its loci are counted and it never touches the
    /// unhandled counters — the other side of the dispatch from the NoLoci case.
    #[test]
    fn a_filled_slot_counts_its_loci_and_is_not_unhandled() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let mut set = GeneratorSet::new(
            GeneratorSlot::Generator(Box::new(FixedCountGenerator {
                per_segment: 2,
                remaining: 0,
            })),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
        );

        let loci = drain_region(&mut set, typed(an_ssr_segment(20, 25), 20, 25), &reads);
        assert_eq!(loci.len(), 2, "the generator's two loci per segment");

        let counts = set.counts();
        assert_eq!(counts.regions_in, 1);
        assert_eq!(counts.regions_handled, 1);
        assert_eq!(counts.loci_emitted, 2);
        assert_eq!(
            counts.unhandled_not_implemented, 0,
            "a handled region is not unhandled"
        );
        assert_eq!(counts.unhandled_out_of_scope, 0);
    }

    /// A generator that emits `per_segment` loci per segment, each carrying the segment's own
    /// coordinates — so the output echoes region order (for the order check) and a region
    /// yielding *several* loci is exercised through the iterator (spec §13.4).
    struct EchoGenerator {
        per_segment: u32,
        remaining: u32,
        region: Option<GenomeRegion>,
    }

    impl EchoGenerator {
        fn new(per_segment: u32) -> Self {
            Self {
                per_segment,
                remaining: 0,
                region: None,
            }
        }
    }

    impl<S: ?Sized> LocusGenerator<S> for EchoGenerator {
        fn begin_segment(&mut self, region: GenomeRegion) {
            self.remaining = self.per_segment;
            self.region = Some(region);
        }

        fn next_locus(
            &mut self,
            _segment: &S,
            _reads: &SampleReads,
        ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
            if self.remaining == 0 {
                return Ok(None);
            }
            self.remaining -= 1;
            Ok(Some(locus(
                self.region.expect("begin_segment ran first"),
                Vec::new(),
            )))
        }
    }

    fn echo_slot<S: ?Sized>(per_segment: u32) -> GeneratorSlot<S> {
        GeneratorSlot::Generator(Box::new(EchoGenerator::new(per_segment)))
    }

    /// A generator that emits one locus, then fails — so a fatal generator error *after* a
    /// locus has already been yielded is exercised (distinct from the upstream-stream error).
    struct FailAfterOneGenerator {
        emitted: bool,
    }

    impl<S: ?Sized> LocusGenerator<S> for FailAfterOneGenerator {
        fn begin_segment(&mut self, _region: GenomeRegion) {
            self.emitted = false;
        }

        fn next_locus(
            &mut self,
            _segment: &S,
            _reads: &SampleReads,
        ) -> Result<Option<SampleLocusObservations>, LocusGenerationError> {
            if !self.emitted {
                self.emitted = true;
                return Ok(Some(locus(region(1, 1), Vec::new())));
            }
            Err(LocusGenerationError::Reads {
                region: region(1, 1),
                source: IngestError::NoFiles,
            })
        }
    }

    /// The iterator drains a multi-kind stream and accounts every region, yielding nothing
    /// when all kinds are unimplemented — the shape run on its own (spec §2, §13.2, §13.3).
    #[test]
    fn the_iterator_drains_and_accounts_a_multi_kind_stream() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let regions = vec![
            Ok::<_, RepeatCatalogError>(typed(RegionKind::Generic, 1, 10)),
            Ok(typed(an_ssr_segment(20, 25), 20, 25)),
            Ok(typed(RegionKind::Satellite, 200, 400)),
        ];
        let mut iterator = SampleLocusObservationsIterator::new(
            regions.into_iter(),
            reads,
            GeneratorSet::all_unimplemented(),
        );

        assert!(
            iterator.next().is_none(),
            "an unimplemented run emits no loci"
        );

        let counts = iterator.counts();
        assert_eq!(counts.regions_in, 3);
        assert_eq!(counts.unhandled_not_implemented, 2);
        assert_eq!(counts.unhandled_out_of_scope, 1);
        assert_eq!(
            counts.regions_in,
            counts.regions_handled
                + counts.unhandled_not_implemented
                + counts.unhandled_out_of_scope,
        );
    }

    /// Emitted loci are in coordinate order across a multi-region, multi-kind stream — the
    /// output-order contract (spec §2, §13.4).
    #[test]
    fn loci_come_out_in_coordinate_order_across_kinds() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let regions = vec![
            Ok::<_, RepeatCatalogError>(typed(RegionKind::Generic, 1, 10)),
            Ok(typed(an_ssr_segment(20, 25), 20, 25)),
            Ok(typed(a_bundle(), 100, 160)),
        ];
        let set = GeneratorSet::new(
            GeneratorSlot::Generator(Box::new(EchoGenerator::new(1))),
            echo_slot(1),
            echo_slot(1),
        );
        let iterator = SampleLocusObservationsIterator::new(regions.into_iter(), reads, set);

        let starts: Vec<u64> = iterator
            .map(|item| item.unwrap().region.start.get())
            .collect();
        assert_eq!(
            starts,
            vec![1, 20, 100],
            "one locus per region, in the stream's coordinate order"
        );
    }

    /// A region yielding **several** loci streams them all, in order, before the next region
    /// — the iterator's "keep driving the same region across successive polls" branch, which
    /// spec §13.4 names explicitly.
    #[test]
    fn a_region_yielding_several_loci_streams_them_all_before_advancing() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let regions = vec![
            Ok::<_, RepeatCatalogError>(typed(RegionKind::Generic, 1, 10)), // generic slot → 3 loci at start=1
            Ok(typed(an_ssr_segment(20, 25), 20, 25)), // ssr slot → 2 loci at start=20
        ];
        let set = GeneratorSet::new(
            GeneratorSlot::Generator(Box::new(EchoGenerator::new(2))),
            echo_slot(3),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
        );
        let iterator = SampleLocusObservationsIterator::new(regions.into_iter(), reads, set);

        let starts: Vec<u64> = iterator
            .map(|item| item.unwrap().region.start.get())
            .collect();
        // The first region's 3 loci in full, then the second's 2 — none dropped, none early.
        assert_eq!(starts, vec![1, 1, 1, 20, 20]);
    }

    /// A fatal generator error — after a locus has already been yielded — is surfaced once,
    /// then the iterator fuses. Distinct from the upstream-stream error path (spec §6).
    #[test]
    fn a_generator_error_mid_region_is_fatal_and_fuses() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let regions = vec![
            Ok(typed(an_ssr_segment(20, 25), 20, 25)),
            Ok::<_, RepeatCatalogError>(typed(RegionKind::Generic, 1, 10)),
        ];
        let set = GeneratorSet::new(
            GeneratorSlot::Generator(Box::new(FailAfterOneGenerator { emitted: false })),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
            GeneratorSlot::Unfilled(UnhandledReason::NotImplemented),
        );
        let mut iterator = SampleLocusObservationsIterator::new(regions.into_iter(), reads, set);

        assert!(
            matches!(iterator.next(), Some(Ok(_))),
            "the one locus before the failure"
        );
        match iterator.next() {
            Some(Err(LocusGenerationError::Reads { .. })) => {}
            other => panic!("expected a fatal generator error, got {other:?}"),
        }
        assert!(
            iterator.next().is_none(),
            "fused after the generator error — the second region is never reached"
        );
    }

    /// A fatal upstream error is yielded once, wrapped, then the iterator is done — a failure
    /// never looks like clean end-of-stream, and the iterator is fused (spec §6).
    #[test]
    fn a_stream_error_is_fatal_and_the_iterator_fuses() {
        let (_reference_dir, _bam_dir, reads) = sample_reads_over_fixture();
        let regions = vec![
            Ok::<_, RepeatCatalogError>(typed(RegionKind::Generic, 1, 10)),
            Err(RepeatCatalogError::ContigTableMismatch {
                detail: "an injected stream failure".to_string(),
            }),
            Ok(typed(RegionKind::Generic, 20, 30)),
        ];
        let mut iterator = SampleLocusObservationsIterator::new(
            regions.into_iter(),
            reads,
            GeneratorSet::all_unimplemented(),
        );

        match iterator.next() {
            Some(Err(LocusGenerationError::RepeatCatalog(_))) => {}
            other => panic!("expected a fatal wrapped catalog error, got {other:?}"),
        }
        assert!(
            iterator.next().is_none(),
            "fused: nothing after the fatal error"
        );
        assert!(iterator.next().is_none(), "still fused on a repeated poll");
    }

    /// The types compose into a locus of each kind — a smoke test that the shared
    /// shape holds together before the contract and dispatcher land on it.
    #[test]
    fn a_locus_of_each_kind_can_be_built() {
        let generic = SampleLocusObservations {
            chain_id_base: 0,
            region: region(100, 100),
            reference_bases: Box::from(&b"A"[..]),
            observations: vec![SequenceObservation {
                misplacement: crate::types::MisplacementSums::NONE,
                classes: crate::read::read_class::ReadClassSplit::none(),
                shared_differences: Box::default(),
                shared_difference_masks: Box::default(),
                flank_deletion: crate::locus_generation::FlankDeletion::NONE,
                held_flank: None,
                bases: Box::from(&b"T"[..]),
                read_witness: ReadWitness::Complete,
                read_group: ReadGroupId(0),
                num_obs: 9,
                num_fwd: 5,
                q_sum: SummedLogError::from_nats(-12.0),
                mapq_sum: 540,
                mapq_sum_sq: 32_400,
                placed_left: 3,
                num_low_quality: 0,
                chain_ids: vec![1, 2],
            }],
            reads_without_observation: 0,
            reads_discarded_by_cap: 0,
            kind: LocusKind::Generic,
        };
        assert_eq!(generic.region.len(), 1);
        assert_eq!(generic.observations[0].num_obs, 9);

        let ssr = SampleLocusObservations {
            chain_id_base: 0,
            region: region(10_442, 10_461),
            reference_bases: Box::from(&b"ATATATATATATATATATAT"[..]),
            observations: Vec::new(),
            reads_without_observation: 3,
            reads_discarded_by_cap: 0,
            kind: LocusKind::Ssr(SsrDetail {
                motif: Motif::new(b"AT").unwrap(),
                left_flank: Box::from(&b"CCCGGG"[..]),
                right_flank: Box::from(&b"TTTAAA"[..]),
            }),
        };
        // Zero coverage is a real observation: the locus exists with an empty table.
        assert!(ssr.observations.is_empty());
        assert!(matches!(ssr.kind, LocusKind::Ssr(_)));

        let bundle = SampleLocusObservations {
            chain_id_base: 0,
            region: region(200, 260),
            reference_bases: Box::from(&b"N"[..]),
            observations: Vec::new(),
            reads_without_observation: 0,
            reads_discarded_by_cap: 0,
            kind: LocusKind::SsrBundle(crate::locus_generation::SsrBundleDetail::default()),
        };
        assert_eq!(
            bundle.kind,
            LocusKind::SsrBundle(crate::locus_generation::SsrBundleDetail::default())
        );
    }

    /// A complete and a partial observation of the *same* bases are distinct evidence,
    /// so they must not compare equal — the property the `(bases, read_witness)`
    /// dedup key rests on (spec §3).
    #[test]
    fn same_bases_differ_by_read_witness() {
        let complete = SequenceObservation {
            misplacement: crate::types::MisplacementSums::NONE,
            classes: crate::read::read_class::ReadClassSplit::none(),
            shared_differences: Box::default(),
            shared_difference_masks: Box::default(),
            flank_deletion: crate::locus_generation::FlankDeletion::NONE,
            held_flank: None,
            bases: Box::from(&b"ATATAT"[..]),
            read_witness: ReadWitness::Complete,
            read_group: ReadGroupId(0),
            num_obs: 1,
            num_fwd: 1,
            q_sum: SummedLogError::from_nats(0.0),
            mapq_sum: 60,
            mapq_sum_sq: 3_600,
            placed_left: 0,
            num_low_quality: 0,
            chain_ids: Vec::new(),
        };
        let partial = SequenceObservation {
            read_witness: ReadWitness::from_left(6, LocusLen::from_positions(6))
                .expect("a run covering at least one position"),
            ..complete.clone()
        };
        assert_ne!(complete, partial);
        assert_ne!(complete.read_witness, partial.read_witness);
    }

    /// Depth derives correctly from the read witness (spec §13.5): the vector has
    /// `region.len()` entries; a `Complete` raises every position, a left-flush run of
    /// `n` only the leftmost `n`, a right-flush run of `n` only the rightmost `n`. A
    /// 10-position locus with one complete (×3), one left-partial reaching 4 (×2), one
    /// right-partial reaching 3 (×5).
    #[test]
    fn depth_derives_from_read_witness() {
        let l = locus(
            region(1, 10),
            vec![
                obs(b"AAAAAAAAAA", ReadWitness::Complete, 3),
                obs(
                    b"AAAA",
                    ReadWitness::from_left(4, LocusLen::from_positions(10))
                        .expect("a run covering at least one position"),
                    2,
                ),
                obs(
                    b"AAA",
                    ReadWitness::from_right(3, LocusLen::from_positions(10))
                        .expect("a run covering at least one position"),
                    5,
                ),
            ],
        );
        // positions:            1  2  3  4  5  6  7  8  9 10
        //   complete ×3:        3  3  3  3  3  3  3  3  3  3
        //   left(4)  ×2:       +2 +2 +2 +2  .  .  .  .  .  .
        //   right(3) ×5:        .  .  .  .  .  .  . +5 +5 +5
        assert_eq!(l.num_obs_along_locus(), vec![5, 5, 5, 5, 3, 3, 3, 8, 8, 8],);
    }

    /// A single-base locus (a candidate SNP) has one depth position, raised by every
    /// complete observation over it.
    #[test]
    fn single_base_locus_has_one_depth_position() {
        let l = locus(
            region(42, 42),
            vec![
                obs(b"A", ReadWitness::Complete, 7),
                obs(b"T", ReadWitness::Complete, 2),
            ],
        );
        assert_eq!(l.num_obs_along_locus(), vec![9]);
    }

    /// No observations → depth is zero at every position, still `region.len()` long
    /// (the zero-coverage locus is a real one, not an absent one).
    #[test]
    fn no_observations_is_all_zero_full_length() {
        assert_eq!(
            locus(region(1, 4), Vec::new()).num_obs_along_locus(),
            vec![0; 4]
        );
    }

    /// A run claiming to reach further than the locus is long is clamped, not an
    /// out-of-bounds index — the consumer-side guard, which also survives an *unclamped*
    /// producer: an unclamped `locus_len - positions_covered` wraps to a huge offset, and
    /// this test still yields a bounded window rather than panicking.
    ///
    /// **It runs one case, not two.** Before the reshape `PartialLeft(9)` and
    /// `PartialRight(9)` on a 3-position locus were distinct values and exercised two arms;
    /// they now denote the same run, which is what
    /// `from_left_and_from_right_agree_once_the_reach_covers_the_whole_locus` states
    /// directly. The doc used to claim "both ends" and no longer does.
    #[test]
    fn a_run_reaching_beyond_the_locus_is_clamped() {
        let clamped = locus(
            region(1, 3),
            vec![obs(
                b"AAA",
                ReadWitness::from_left(9, LocusLen::from_positions(3))
                    .expect("a run covering at least one position"),
                4,
            )],
        );
        assert_eq!(clamped.num_obs_along_locus(), vec![4, 4, 4]);
    }

    /// **The clamp in `num_obs_along_locus` is the guard, and this is the input that needs
    /// it** — a witness whose runs reach past the locus *without* having come through a
    /// constructor.
    ///
    /// The test above cannot reach it: `from_left(9, LocusLen(3))` is clamped by the
    /// constructor, so the run arriving here is already `0..3` and deleting both `.min(len)`
    /// calls leaves everything green (Milestone C review). That is exactly the gap the
    /// clamp's own comment describes — `Partial`'s field is public and
    /// `WitnessedLocusPositions` cannot know which locus it ends up attached to, so a run
    /// need not have been clamped against *this* one.
    ///
    /// Unclamped, the first run indexes `depth[0..20]` on a 3-slot vector: a panic, in a
    /// release build, on a derivation run over whole cohorts. The second run is past the
    /// locus entirely and must contribute nothing rather than wrap.
    #[test]
    fn depth_clamps_a_witness_that_reaches_past_the_locus_it_is_attached_to() {
        let over_long = ReadWitness::Partial {
            positions: WitnessedLocusPositions::from_half_open_runs([(0, 20), (40, 44)])
                .expect("two runs, both overrunning a 3-position locus"),
        };
        let l = locus(region(1, 3), vec![obs(b"AAA", over_long, 4)]);
        assert_eq!(
            l.num_obs_along_locus(),
            vec![4, 4, 4],
            "the first run is cut at the locus's end and the second falls outside it",
        );
    }

    /// Depth over an **interior** run — flush with neither border. This is the case the
    /// reshape exists to represent (a read blind in the middle of a footprint: an interior
    /// `N`, a ref-skip), and the only one where a wrong window neither panics nor clamps, so
    /// it is also the only one where an off-by-one in the arm is purely silent.
    #[test]
    fn depth_over_an_interior_run_raises_only_the_witnessed_stretch() {
        let l = locus(region(1, 10), vec![obs(b"AAAA", partial_run(3, 4), 7)]);
        // positions: 1  2  3  4  5  6  7  8  9 10
        //            .  .  .  7  7  7  7  .  .  .
        assert_eq!(l.num_obs_along_locus(), vec![0, 0, 0, 7, 7, 7, 7, 0, 0, 0]);
    }

    /// **Depth over a witness with a hole raises the runs and not the gap** — the derivation
    /// C2's set exists for, and the one number that says whether the hole survived the trip
    /// from the fold to a depth profile.
    ///
    /// A spliced read witnessing positions 1–3 and 8–10 of a ten-position locus must leave
    /// 4–7 at zero. Summing over the extent that *encloses* its runs raises all ten instead,
    /// which is the read being credited with an intron it never sequenced — no panic, no
    /// clamp, just a depth that is 60 % too wide. That mutation is what this test fails
    /// under; nothing else in the suite notices it, because every witness the fold mints
    /// before C3 has one run and the two readings agree on those.
    #[test]
    fn depth_over_a_witness_with_a_hole_leaves_the_hole_at_zero() {
        let spliced = ReadWitness::Partial {
            positions: WitnessedLocusPositions::from_half_open_runs([(0, 3), (7, 10)])
                .expect("two runs"),
        };
        let l = locus(region(1, 10), vec![obs(b"AAACCC", spliced, 5)]);
        // positions: 1  2  3  4  5  6  7  8  9 10
        //            5  5  5  .  .  .  .  5  5  5
        assert_eq!(l.num_obs_along_locus(), vec![5, 5, 5, 0, 0, 0, 0, 5, 5, 5]);
    }

    /// `complete_observations()` yields only the complete entries — the guard that a
    /// partial (a lower bound) is never scored as an exact allele.
    #[test]
    fn complete_observations_excludes_partials() {
        let l = locus(
            region(1, 6),
            vec![
                obs(b"ATATAT", ReadWitness::Complete, 4),
                obs(
                    b"ATATAT",
                    ReadWitness::from_left(6, LocusLen::from_positions(6))
                        .expect("a run covering at least one position"),
                    2,
                ),
                obs(b"ATGTAT", ReadWitness::Complete, 3),
                obs(
                    b"ATAT",
                    ReadWitness::from_right(4, LocusLen::from_positions(6))
                        .expect("a run covering at least one position"),
                    1,
                ),
            ],
        );
        // Both completes, and only the completes — a partial is never scored as exact.
        let complete: Vec<&[u8]> = l
            .complete_observations()
            .map(|o| o.bases.as_ref())
            .collect();
        assert_eq!(complete, vec![&b"ATATAT"[..], &b"ATGTAT"[..]]);
        assert_eq!(l.complete_observations().count(), 2);
    }

    /// **A partial observation enters neither half of the question that decides whether a
    /// locus exists**, and that is the rule the merge's keep threshold rests on: a sample
    /// reaches the bar on its complete reads or it does not reach it.
    ///
    /// **It had no test, and it is load-bearing in two directions.** Letting partials in would
    /// build loci nobody varied at, because a partial's shorter bases compared against the
    /// locus's whole reference read as non-reference whatever the read saw
    /// (`doc/devel/ng/spec/read_likelihoods.md` §5.4.2). And the same section says the rule
    /// **must** change on the repeat path, where a sample carrying an allele too long for a
    /// read to span shows no complete observation at all and is read as quiet — so this is the
    /// line that moves when that lands, and it should move deliberately.
    ///
    /// The fixture: eight reads matching the reference and one showing something else, all
    /// nine of them partial, beside three complete reference reads. The answer counts the
    /// three and none of the nine.
    #[test]
    fn a_partial_observation_is_counted_in_neither_half_of_the_keep_rule() {
        let half_the_locus =
            ReadWitness::from_left(3, LocusLen::from_positions(6)).expect("a three-position run");
        let l = SampleLocusObservations {
            reference_bases: Box::from(&b"ATATAT"[..]),
            ..locus(
                region(1, 6),
                vec![
                    obs(b"ATATAT", ReadWitness::Complete, 3),
                    obs(b"ATA", half_the_locus.clone(), 8),
                    obs(b"GTA", half_the_locus, 1),
                ],
            )
        };

        assert_eq!(
            l.non_reference_and_compared_reads(),
            (0, 3),
            "the three complete reads are compared and agree; the nine partial ones are \
             neither compared nor counted against the reference",
        );
    }

    // ---------------------------------------------------------------
    // The two derivations the cohort merge walks on
    // (`doc/devel/ng/arch/cohort_merge.md` §2).
    // ---------------------------------------------------------------

    /// A locus with reference bases, which the depth fixtures above do not need.
    fn locus_over_reference(
        region: GenomeRegion,
        reference_bases: &[u8],
        observed: Vec<SequenceObservation>,
    ) -> SampleLocusObservations {
        SampleLocusObservations {
            reference_bases: Box::from(reference_bases),
            ..locus(region, observed)
        }
    }

    /// Production's grouping arithmetic, copied from `reach` in
    /// `var_calling/cohort_integration.rs` — what [`SampleLocusObservations::reach`] has
    /// to agree with, since the cohort merge's chaining rule is production's. It
    /// saturates on both operations, exactly as production's does.
    fn production_reach(pos: u64, span: u64) -> u64 {
        pos.saturating_add(span.max(1)).saturating_sub(1)
    }

    /// The reach is the locus's last base, and it is production's answer — checked
    /// against production's own arithmetic rather than against a copy of the result, on
    /// the two shapes the merge sees: a SNP, which covers one base, and a deletion,
    /// which covers several.
    #[test]
    fn the_reach_agrees_with_production_arithmetic() {
        let snp = locus_over_reference(region(10, 10), b"A", vec![]);
        assert_eq!(snp.reach(), Position(10));
        assert_eq!(
            snp.reach().get(),
            production_reach(snp.region.start.get(), snp.region.len())
        );

        let deletion = locus_over_reference(region(10, 14), b"ACGTA", vec![]);
        assert_eq!(deletion.reach(), Position(14));
        assert_eq!(
            deletion.reach().get(),
            production_reach(deletion.region.start.get(), deletion.region.len())
        );
    }

    proptest::proptest! {
        /// The agreement is a property of the whole well-formed domain, not of the two
        /// points the fixture above names — both of which start at 10. A `reach` that
        /// happened to be right at 10–10 and 10–14 and wrong at `start == 0`, or over a
        /// long span, passes those and fails this.
        ///
        /// Bounded below the ceiling deliberately: that is the one documented input where
        /// the two forms differ, and where production's cannot be evaluated from a
        /// `GenomeRegion` at all.
        #[test]
        fn the_reach_agrees_with_production_over_every_well_formed_region(
            start in 0u64..1_000_000,
            span in 1u64..1_000,
        ) {
            let well_formed = region(start, start + span - 1);
            let l = locus_over_reference(well_formed, b"", vec![]);
            proptest::prop_assert_eq!(
                l.reach().get(),
                production_reach(start, well_formed.len())
            );
        }
    }

    /// **A locus at the top of the coordinate space answers instead of panicking**, which
    /// is what keeps the merge's arithmetic on the saturating side of spec §11's trap.
    ///
    /// **This is the one input where the two ancestors part company**, and it parts them
    /// in two ways. `GenomeRegion::len` computes `end + 1` before subtracting, so
    /// `region(u64::MAX, u64::MAX).len()` panics with "attempt to add with overflow" in a
    /// debug build — a case that method's doc does not cover either way, since it
    /// promises saturation for an *inverted* region and says nothing about the ceiling.
    /// And production's expression, handed the span it would have, saturates the addition
    /// before subtracting and lands one short of the true last base.
    ///
    /// The assertion below is what stops someone restoring "agreement" by reintroducing
    /// arithmetic that both panics and answers `u64::MAX − 1` for a base at `u64::MAX`.
    #[test]
    fn a_locus_at_the_coordinate_ceiling_reaches_its_own_end() {
        let at_the_ceiling = locus_over_reference(region(u64::MAX, u64::MAX), b"A", vec![]);
        assert_eq!(at_the_ceiling.reach(), Position(u64::MAX));

        // Production's form, given the one-base span it would have here, is short by one.
        assert_eq!(production_reach(u64::MAX, 1), u64::MAX - 1);
    }

    /// **An inverted region does not put the reach behind the start.** `GenomeRegion`'s
    /// fields are public and nothing enforces `start <= end`, and a walk keyed on "does
    /// the next position fall within the reach" would close every locus at once if one
    /// ever answered with a base before its own first. Reading `region.end` gives 4 here;
    /// production's expression gives the start, and so does this.
    #[test]
    fn an_inverted_region_reaches_its_own_start() {
        let inverted = locus_over_reference(region(10, 4), b"", vec![]);
        assert_eq!(inverted.reach(), Position(10));
        assert!(inverted.reach() >= inverted.region.start);

        // `len()` saturates to 0 here and production's `span.max(1)` puts it back to 1,
        // so the two forms land on the start together — asserted, not claimed in prose.
        assert_eq!(
            inverted.reach().get(),
            production_reach(inverted.region.start.get(), inverted.region.len())
        );
    }

    /// The predicate is a byte comparison over the stretch it is handed — the same test
    /// the census writer used to spell inline.
    ///
    /// **Bases of a different length from the reference are what earn this test its
    /// keep**, in both directions. Two containment tests — the shape a reader reaching
    /// for "handle a partial" writes — pass everything else in the crate: replacing the
    /// `==` with `reference_bases.starts_with(&self.bases)`, or with
    /// `self.bases.starts_with(reference_bases)`, left every test in this module and
    /// every test in the census green before the three assertions below were added,
    /// because no fixture anywhere compared bases of a different length against the
    /// reference. A deletion's bases are shorter and an insertion's longer,
    /// which is the whole indel half of what this caller is for, and
    /// `non_reference_reads` is what the merge's keep threshold sums — so either mutant
    /// would have stopped an indel counting, and dropped indel-only loci below the
    /// threshold with nothing objecting.
    #[test]
    fn matches_reference_compares_the_bases_it_is_given() {
        let reference = obs(b"ACGT", ReadWitness::Complete, 3);
        let snp = obs(b"ACCT", ReadWitness::Complete, 2);
        let deletion = obs(b"AT", ReadWitness::Complete, 1);

        assert!(reference.matches_reference(b"ACGT"));
        assert!(!snp.matches_reference(b"ACGT"));
        assert!(!deletion.matches_reference(b"ACGT"));

        // Equality, not containment, and both directions of it. `ACGT` starting with
        // `AC` does not make `AC` the reference; `ACGTT` starting with `ACGT` does not
        // make the insertion the reference either.
        let trailing_deletion = obs(b"AC", ReadWitness::Complete, 1);
        let insertion = obs(b"ACGTT", ReadWitness::Complete, 1);
        let left_insertion = obs(b"TACGT", ReadWitness::Complete, 1);
        assert!(!trailing_deletion.matches_reference(b"ACGT"));
        assert!(!insertion.matches_reference(b"ACGT"));
        assert!(!left_insertion.matches_reference(b"ACGT"));

        // A different stretch is a different question, and the predicate answers the one
        // it was asked: the same bases match a reference that is those bases.
        assert!(deletion.matches_reference(b"AT"));
    }

    /// The keep rule's input: reads that differ from the reference, summed, and reads
    /// that agree contributing nothing however deep they are.
    ///
    /// The 40 reference reads are what makes this discriminating — an implementation
    /// that summed every observation, or that inverted the predicate, would answer 45 or
    /// 40 here rather than 5.
    #[test]
    fn non_reference_reads_sums_only_the_reads_that_differ() {
        let l = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![
                obs(b"ACGT", ReadWitness::Complete, 40),
                obs(b"ACCT", ReadWitness::Complete, 3),
                obs(b"AGGT", ReadWitness::Complete, 2),
            ],
        );
        assert_eq!(l.non_reference_and_compared_reads().0, 5);

        let quiet = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![obs(b"ACGT", ReadWitness::Complete, 40)],
        );
        assert_eq!(quiet.non_reference_and_compared_reads().0, 0);
    }

    /// **The denominator counts the same reads the numerator was chosen from**, which is
    /// what makes their ratio a share at all — the cohort merge's keep rule divides one
    /// by the other (`run/cohort_merge/mod.rs`, `MinAltReads`).
    ///
    /// The same fixture as above: 45 reads compared against the reference, 5 of them
    /// differing, so the share is 5 in 45. The partial is what makes this discriminating
    /// — its read covered the ground but its bases cover less than the locus, so the
    /// numerator cannot score it and the denominator must not count it. Counting it would
    /// report 55 compared reads and quietly shrink every share at a locus where reads run
    /// off the end.
    #[test]
    fn the_compared_reads_are_the_ones_the_non_reference_count_was_drawn_from() {
        let l = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![
                obs(b"ACGT", ReadWitness::Complete, 40),
                obs(b"ACCT", ReadWitness::Complete, 3),
                obs(b"AGGT", ReadWitness::Complete, 2),
                obs(
                    b"AC",
                    ReadWitness::from_left(2, LocusLen::from_positions(4))
                        .expect("a run covering at least one position"),
                    10,
                ),
            ],
        );

        assert_eq!(l.non_reference_and_compared_reads().0, 5);
        assert_eq!(l.non_reference_and_compared_reads().1, 45);

        // Reads that covered the locus and showed nothing are not compared either: they
        // are a scalar beside the observations, not an observation.
        let mut with_silent_reads = l;
        with_silent_reads.reads_without_observation = 100;
        assert_eq!(with_silent_reads.non_reference_and_compared_reads().1, 45);
    }

    /// **A partial is not counted, and the fixture says why.** This partial's read agreed
    /// with the reference over every base it saw — it simply stopped after two — so its
    /// bases are `AC` against a locus reference of `ACGT`. Counting it would report 6
    /// non-reference reads where the reads showed 2, on a locus where nothing but the
    /// witness is unusual, and at a threshold of 2 that turns ground the cohort agreed on
    /// into a built locus.
    #[test]
    fn a_partial_that_agreed_with_the_reference_is_not_counted_against_it() {
        let l = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![
                obs(b"ACGT", ReadWitness::Complete, 10),
                obs(b"ACCT", ReadWitness::Complete, 2),
                obs(
                    b"AC",
                    ReadWitness::from_left(2, LocusLen::from_positions(4))
                        .expect("a run covering at least one position"),
                    4,
                ),
            ],
        );
        assert_eq!(l.non_reference_and_compared_reads().0, 2);
    }

    /// **At an STR locus a partial read is compared over the end it held** (two-alignments fix
    /// A): a left-held read showing the reference's own first bases agrees with it, one whose
    /// bases are not the reference's start does not, and a right-held read is judged by the
    /// reference's end. A repeat measured with its flank window has few reads crossing it
    /// whole at a few reads a position, and a variant only partial reads show must still be
    /// able to reach the keep threshold.
    #[test]
    fn at_an_str_locus_a_partial_read_is_compared_over_the_end_it_held() {
        let len = LocusLen::from_positions(8);
        let l = SampleLocusObservations {
            kind: LocusKind::SsrBundle(SsrBundleDetail::default()),
            ..locus_over_reference(
                region(10, 17),
                b"GTACACAC",
                vec![
                    obs(b"GTACACAC", ReadWitness::Complete, 1),
                    obs(b"GTAC", ReadWitness::from_left(4, len).unwrap(), 3),
                    SequenceObservation {
                        held_flank: Some(HeldFlank::Left),
                        ..obs(b"GTACACACAC", ReadWitness::from_left(8, len).unwrap(), 2)
                    },
                    obs(b"GAC", ReadWitness::from_right(3, len).unwrap(), 4),
                ],
            )
        };
        // The right-held `GAC` is not the reference's end `CAC`; the long left-held read runs
        // on past the reference's length. Both count; the left-held `GTAC` agrees.
        assert_eq!(l.non_reference_and_compared_reads(), (6, 10));
    }

    /// **An unknown base is no evidence of a non-reference read**: a complete read and a left-held
    /// partial whose only differences from the reference are `N`s count as reference reads, and
    /// a read with a known letter that differs still counts as non-reference.
    #[test]
    fn an_unknown_base_does_not_make_a_read_non_reference() {
        let len = LocusLen::from_positions(8);
        let l = SampleLocusObservations {
            kind: LocusKind::SsrBundle(SsrBundleDetail::default()),
            ..locus_over_reference(
                region(10, 17),
                b"GTACACAC",
                vec![
                    obs(b"NTACACAN", ReadWitness::Complete, 2),
                    obs(b"GNAC", ReadWitness::from_left(4, len).unwrap(), 3),
                    obs(b"NAACACAC", ReadWitness::Complete, 1),
                ],
            )
        };
        assert_eq!(l.non_reference_and_compared_reads(), (1, 6));
    }

    /// The comparison behind it: only the read's unknown bases are wildcards, and lengths must
    /// agree.
    #[test]
    fn agrees_where_known_treats_only_the_reads_unknown_bases_as_wildcards() {
        assert!(agrees_where_known(b"ANGT", b"ACGT"));
        assert!(agrees_where_known(b"ANGT", b"ATGT"));
        assert!(!agrees_where_known(b"ACGT", b"ANGT"));
        assert!(!agrees_where_known(b"ANG", b"ACGT"));
        assert!(starts_where_known(b"ACGT", b"AN"));
        assert!(!starts_where_known(b"AC", b"ACG"));
        assert!(ends_where_known(b"ACGT", b"NT"));
        assert!(!ends_where_known(b"ACGT", b"NA"));
    }

    /// A locus nobody covered has no non-reference reads, and that is an answer rather
    /// than an error — the fold has to be total, since the merge asks this of every
    /// locus it walks past, most of which are quiet.
    #[test]
    fn a_locus_with_no_observations_has_no_non_reference_reads() {
        let uncovered = locus_over_reference(region(10, 13), b"ACGT", vec![]);
        assert_eq!(uncovered.non_reference_and_compared_reads().0, 0);
    }

    /// **The cost of the complete-only rule, pinned.** This partial's read *disagreed*
    /// with the reference over the two bases it saw, and its 7 reads still contribute
    /// nothing — so a variant witnessed only by partial reads never reaches
    /// `min_alt_obs`, and nothing downstream is emitted over that locus.
    ///
    /// The neighbouring partial test cannot see this: a partial that *agreed* answers 2
    /// whether partials are excluded or compared properly against their own stretch. This
    /// one separates today's rule from a partial-aware one, which is what makes it the
    /// test that will fail, loudly, when step 7's censored likelihood changes the
    /// decision.
    #[test]
    fn a_variant_seen_only_by_partial_reads_is_not_counted() {
        let l = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![obs(
                b"AT",
                ReadWitness::from_left(2, LocusLen::from_positions(4))
                    .expect("a run covering at least one position"),
                7,
            )],
        );
        assert_eq!(l.non_reference_and_compared_reads().0, 0);
    }

    /// **Saturating, not wrapping** — spec §11's trap, at the boundary that separates the
    /// two. The threshold only asks whether the total reached `min_alt_obs`, so a capped
    /// total answers that question correctly where a wrapped one answers it backwards,
    /// and `num_obs` will arrive from a file on the psp path rather than only from a walk
    /// that caps its columns.
    #[test]
    fn non_reference_reads_saturates_rather_than_wrapping() {
        let l = locus_over_reference(
            region(10, 13),
            b"ACGT",
            vec![
                obs(b"ACCT", ReadWitness::Complete, u32::MAX),
                obs(b"AGGT", ReadWitness::Complete, u32::MAX),
            ],
        );
        assert_eq!(l.non_reference_and_compared_reads().0, u32::MAX);
    }
}
