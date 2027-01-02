//! **A variant base in a soft clip, counted as a second variant read at a one-base locus**
//! (`doc/devel/reports/dv_gap_snp_breakdown_10x_2026-12-06.md` §4.3 and §5; built and measured in
//! `doc/devel/reports/softclip_rescue_2026-12-06.md`; spec:
//! `doc/devel/ng/spec/locus_generation_pileup.md` §4.1).
//!
//! # The problem
//!
//! pvc builds a candidate allele only where one sample shows it in at least two reads
//! ([`MinAltReads`](crate::cohort_observation::MinAltReads)). A read that carries a
//! substitution a few bases from its end is often not aligned through it: the mapper stops the
//! alignment before the mismatch and soft-clips the rest of the read. At 10x on HG002 about
//! 7,100 true heterozygotes genome-wide had one aligned variant read, and at 14 in 16 sampled
//! ones the second variant read carried the base in its soft clip, where the walk did not look.
//!
//! # The rule
//!
//! At a one-base locus where an aligned read of this sample shows a substitution at base quality
//! 20 or more, the walk waits until every read whose soft clip could reach the locus has arrived
//! (as the clip rule of [`partial_rescore`](super::partial_rescore) waits), and then looks at the
//! reads whose alignment ends before the locus, or starts after it, with a soft clip covering it.
//! Such a read is counted as one more read showing the substitution when all of these hold:
//!
//! - **no placement search.** A clipped base is read where the clip's ungapped continuation of
//!   the alignment puts it, exactly where the aligner left the read. Nothing is moved or
//!   searched, which keeps the generic path's policy of no realignment;
//! - **the clip otherwise matches the reference.** Every clipped base other than the one at the
//!   locus equals the reference, and there is at least [`MIN_MATCHING_CLIPPED_BASES`] such base.
//!   Bases past the read's adaptor boundary are left out of the comparison, and the base at the
//!   locus must lie before it;
//! - **the clipped base is good.** Its base quality is at least
//!   [`LOW_BASE_QUALITY_BELOW`](crate::locus_generation::LOW_BASE_QUALITY_BELOW), the generic
//!   path's threshold, and it is one of `A`, `C`, `G`, `T`;
//! - **an aligned read shows it too.** A clipped read never creates evidence alone: the same
//!   substitution must be shown by at least one aligned read of this sample at base quality 20
//!   or more. This is the guard against primer contamination or mispriming making false calls
//!   at low coverage;
//! - **clipped reads cannot outweigh aligned evidence.** At most as many clipped reads are
//!   counted for a substitution as there are aligned reads showing it;
//! - **an aligned read shows the reference too.** Clipped reads are counted only where this
//!   sample also shows the reference base in an aligned read at base quality 20 or more, so they
//!   complete heterozygotes rather than make homozygous calls of their own. The cap above does
//!   not do that alone: one aligned and one clipped variant read with no reference read is a
//!   homozygous call on two reads. On HG002 chr20 at 3x with the built-in parameters, the cap
//!   alone added 457 right homozygous calls, 161 at true heterozygotes and 3 at no variant; with
//!   this condition the rule adds 584 true heterozygous calls, 7 false ones and 1 wrong genotype;
//! - **one read of a fragment.** A read whose mate is already in the locus is not counted, and
//!   of two mates both clipped over the locus only the first is;
//! - **the read cap.** A locus where the per-position read cap set reads aside gets no read from
//!   a clip, because the cap would have had to choose among those too.
//!
//! The counted read joins the locus as a complete observation of the substitution, with the
//! clipped base's quality and the read's mapping quality, so candidate selection, the genotype
//! likelihoods and the artifact tests see it as they see an aligned read. The psp format does
//! not change.
//!
//! # Why the clip is checked over so few bases
//!
//! The mapper clips a read when the mismatch lies within a few bases of its end, so the clips
//! that carry a real substitution are short. At 10x on chr20:10–20 Mb, of the 80 true sites with
//! one aligned variant read and a clipped one, 16 had no clipped base besides the variant, 38 had
//! one or two, 25 three or four, and one had five or more. A floor of five matching bases would
//! keep one site in 80. A floor of one removes the clips that hold the variant base alone, where
//! nothing can be compared with the reference, and keeps 64. After pvc's prior and artifact
//! penalties it gave 67 more true calls and 1 more false one on that stretch, against 87 and 3
//! with no floor.
//!
//! # The switch
//!
//! `PVC_SOFTCLIP` chooses the rule ([`ClippedSnpRule::from_env`]): `off` (or `0`) is the walk
//! without it; unset, `on` or `het` is the rule above; `capped` drops the reference-read
//! condition and keeps only the cap, so clipped reads may complete homozygous calls too. Two more
//! variables exist for measurement:
//! `PVC_SOFTCLIP_MIN_MATCH` sets the floor, and `PVC_SOFTCLIP_ENDS=five` uses only the clip at
//! the read's 5′ end.
//!
//! # Region edges
//!
//! The rule uses the clip rule's hold, so a locus near a region's end holds the walk past the
//! end until it is released, and the source is asked for reads from
//! [`CLIP_REACH_LIMIT`](super::partial_rescore::CLIP_REACH_LIMIT) bases before each region's
//! start. The reads are judged in `read_id` order, so what a locus gains does not depend on
//! where the genome was cut.

use crate::locus_generation::{
    LOW_BASE_QUALITY_BELOW, LocusKind, ReadWitness, SampleLocusObservations, SequenceObservation,
    is_low_base_quality, read_placed_left,
};
use crate::ref_seq::{RefSeq, RefSeqError};
use crate::types::{ChainId, ContigId, ReadGroupId, SummedLogError};

use super::open_record::{ClipRead, minted_ln_read_error};
use super::partial_rescore::{CLIP_REACH_LIMIT, soft_clips};

/// **The fewest clipped bases, besides the one at the locus, that must match the reference.**
/// One: it refuses a clip that is the variant base alone, where nothing is checked. The module
/// note gives the measurement against higher floors.
pub(crate) const MIN_MATCHING_CLIPPED_BASES: usize = 1;

/// Which form of the rule the walk runs. See the module note.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClippedSnpRule {
    /// Clipped reads are counted only where an aligned read of this sample also shows the
    /// reference base at base quality 20 or more; `false` under `PVC_SOFTCLIP=capped`.
    pub needs_reference_read: bool,
    /// The fewest clipped bases, besides the one at the locus, that must match the reference
    /// (`PVC_SOFTCLIP_MIN_MATCH`, default [`MIN_MATCHING_CLIPPED_BASES`]).
    pub min_matching_bases: usize,
    /// Only a clip at the read's 5′ end is used — the left clip of a forward read, the right
    /// clip of a reverse one (`PVC_SOFTCLIP_ENDS=five`; by default both ends are used).
    pub five_prime_only: bool,
}

impl ClippedSnpRule {
    /// The rule the environment asks for. `PVC_SOFTCLIP` set to `off` or `0` turns it off;
    /// `capped` drops the reference-read condition; anything else, or nothing, is the rule as the
    /// module note gives it. Read when a walker is built, so a test that never sets the variables
    /// sees the default rule.
    pub(crate) fn from_env() -> Option<Self> {
        let switch = std::env::var("PVC_SOFTCLIP");
        if matches!(switch.as_deref(), Ok("off" | "0")) {
            return None;
        }
        Some(Self {
            needs_reference_read: !matches!(switch.as_deref(), Ok("capped")),
            min_matching_bases: std::env::var("PVC_SOFTCLIP_MIN_MATCH")
                .ok()
                .and_then(|value| value.parse().ok())
                .unwrap_or(MIN_MATCHING_CLIPPED_BASES),
            five_prime_only: matches!(std::env::var("PVC_SOFTCLIP_ENDS").as_deref(), Ok("five")),
        })
    }
}

impl Default for ClippedSnpRule {
    /// The rule as the module note gives it.
    fn default() -> Self {
        Self {
            needs_reference_read: true,
            min_matching_bases: MIN_MATCHING_CLIPPED_BASES,
            five_prime_only: false,
        }
    }
}

/// One base this sample's aligned reads show at the locus, other than the reference's.
#[derive(Debug, Clone, Copy)]
struct AlignedSubstitution {
    base: u8,
    /// Aligned reads showing it at base quality 20 or more, counted once a fragment: the
    /// smaller of the reads that are not low quality and the distinct fragments showing it.
    aligned_reads: u32,
    /// Clipped reads counted for it so far.
    clipped_reads: u32,
}

/// A clipped read that passed every per-read test, waiting for the cap.
#[derive(Debug, Clone, Copy)]
struct ClippedCandidate {
    read_id: u32,
    chain_id: ChainId,
    read_group: ReadGroupId,
    base: u8,
    ln_error: f64,
    fwd: bool,
    placed_left: bool,
    low_quality: bool,
    mapq: u8,
    ln_placed: f64,
    /// The read's class (`read_stray.md` §2).
    class: crate::read::read_class::ReadClassCode,
}

/// Working memory for [`add_clipped_snp_evidence`], kept by the walk across loci.
#[derive(Debug, Default)]
pub(super) struct ClippedSnpScratch {
    /// The reference from [`CLIP_REACH_LIMIT`] before the locus to as far after it.
    window: Vec<u8>,
    substitutions: Vec<AlignedSubstitution>,
    /// Every fragment already in the locus, sorted.
    chains_in_locus: Vec<ChainId>,
    candidates: Vec<ClippedCandidate>,
}

/// The substitutions an aligned read shows at a one-base locus, each with how many aligned
/// reads show it, or nothing when the rule cannot apply here: a locus wider than one base, not
/// on the generic path, where the read cap set reads aside, or whose reference base is not one
/// of `A`, `C`, `G`, `T`. When the rule needs a reference read, a locus with no aligned
/// reference read at base quality 20 or more gives nothing too.
fn aligned_substitutions(
    locus: &SampleLocusObservations,
    rule: ClippedSnpRule,
    out: &mut Vec<AlignedSubstitution>,
) {
    out.clear();
    if locus.region.start != locus.region.end
        || locus.kind != LocusKind::Generic
        || locus.reads_discarded_by_cap > 0
    {
        return;
    }
    let reference = match locus.reference_bases.first() {
        Some(base) => base.to_ascii_uppercase(),
        None => return,
    };
    if !matches!(reference, b'A' | b'C' | b'G' | b'T') {
        return;
    }
    let mut reference_reads = 0u32;
    for observation in &locus.observations {
        let [base] = *observation.bases else {
            continue;
        };
        if !matches!(observation.read_witness, ReadWitness::Complete) {
            continue;
        }
        let base = base.to_ascii_uppercase();
        let good_reads = observation
            .num_obs
            .saturating_sub(observation.num_low_quality)
            .min(observation.chain_ids.len() as u32);
        if base == reference {
            reference_reads += good_reads;
            continue;
        }
        if !matches!(base, b'A' | b'C' | b'G' | b'T') || good_reads == 0 {
            continue;
        }
        match out.iter_mut().find(|s| s.base == base) {
            Some(known) => known.aligned_reads += good_reads,
            None => out.push(AlignedSubstitution {
                base,
                aligned_reads: good_reads,
                clipped_reads: 0,
            }),
        }
    }
    if rule.needs_reference_read && reference_reads == 0 {
        out.clear();
    }
}

/// **Whether a finished locus is one the rule looks at again**: a one-base locus where an
/// aligned read of this sample shows a substitution at base quality 20 or more. Asked of every
/// locus the walk hands over while the rule is on, so it allocates nothing.
pub(super) fn wants_clipped_snp_evidence(
    locus: &SampleLocusObservations,
    rule: ClippedSnpRule,
    scratch: &mut ClippedSnpScratch,
) -> bool {
    aligned_substitutions(locus, rule, &mut scratch.substitutions);
    !scratch.substitutions.is_empty()
}

/// The clipped base a read shows at `pos`, if its soft clip covers `pos` and passes the rule's
/// per-read tests against `window` (the reference from `window_start`, 1-based): the base and
/// its quality.
fn clipped_base_at(
    read: &super::PreparedRead,
    pos: u32,
    rule: ClippedSnpRule,
    window: &[u8],
    window_start: u32,
) -> Option<(u8, u8)> {
    let (mut left_clip, mut right_clip) = soft_clips(read);
    // A forward read is sequenced from its left end, a reverse one from its right.
    if rule.five_prime_only {
        if read.is_reverse_strand {
            left_clip = 0;
        } else {
            right_clip = 0;
        }
    }
    // The clip covering `pos`: its first read index and the reference position its first base
    // would have had.
    let (first_index, first_pos, len) = if right_clip > 0
        && read.alignment_end < pos
        && pos <= read.alignment_end.saturating_add(right_clip)
    {
        (
            read.seq.len().checked_sub(right_clip as usize)?,
            read.alignment_end + 1,
            right_clip,
        )
    } else if left_clip > 0
        && pos < read.alignment_start
        && i64::from(pos) >= i64::from(read.alignment_start) - i64::from(left_clip)
    {
        (0, read.alignment_start.checked_sub(left_clip)?, left_clip)
    } else {
        return None;
    };
    if first_pos == 0 || len >= CLIP_REACH_LIMIT {
        return None;
    }
    let past_adaptor = |ref_pos: u32| match read.adaptor_boundary {
        Some(boundary) if !read.is_reverse_strand => ref_pos >= boundary,
        Some(boundary) => ref_pos <= boundary,
        None => false,
    };
    if past_adaptor(pos) {
        return None;
    }
    let mut matching = 0usize;
    let mut shown = None;
    for offset in 0..len {
        let ref_pos = first_pos + offset;
        if past_adaptor(ref_pos) {
            continue;
        }
        // A clipped base off the reference window cannot be checked, so the read is not used.
        let reference = window
            .get(ref_pos.checked_sub(window_start)? as usize)?
            .to_ascii_uppercase();
        let index = first_index + offset as usize;
        let base = read.seq.get(index)?.to_ascii_uppercase();
        if ref_pos == pos {
            shown = Some((base, *read.bq_baq.get(index)?));
        } else if base == reference && matches!(reference, b'A' | b'C' | b'G' | b'T') {
            matching += 1;
        } else {
            return None;
        }
    }
    let (base, quality) = shown?;
    (matching >= rule.min_matching_bases
        && quality >= LOW_BASE_QUALITY_BELOW
        && matches!(base, b'A' | b'C' | b'G' | b'T'))
    .then_some((base, quality))
}

/// **Count the clipped reads that show this locus's substitution** — the rule in the module
/// note. `reads` is every read the walk still holds near the locus, active or kept after it
/// left; each read appears once. Returns how many reads were added.
///
/// **The reads are judged in `read_id` order whatever order they come in**, so which reads the
/// cap keeps does not depend on whether a read was still active or already kept, which differs
/// with where the region was cut.
pub(super) fn add_clipped_snp_evidence<'r, F: RefSeq>(
    locus: &mut SampleLocusObservations,
    reads: impl Iterator<Item = ClipRead<'r>>,
    rule: ClippedSnpRule,
    reference: &F,
    scratch: &mut ClippedSnpScratch,
) -> Result<u32, RefSeqError> {
    aligned_substitutions(locus, rule, &mut scratch.substitutions);
    if scratch.substitutions.is_empty() {
        return Ok(0);
    }
    let Ok(pos) = u32::try_from(locus.region.start.get()) else {
        return Ok(0);
    };
    let window_start = pos.saturating_sub(CLIP_REACH_LIMIT).max(1);
    let contig = locus.region.contig;
    let wanted = u64::from(pos - window_start) + 1 + u64::from(CLIP_REACH_LIMIT);
    fetch_clamped(reference, contig, window_start, wanted, &mut scratch.window)?;

    scratch.chains_in_locus.clear();
    for observation in &locus.observations {
        scratch
            .chains_in_locus
            .extend_from_slice(&observation.chain_ids);
    }
    scratch.chains_in_locus.sort_unstable();

    scratch.candidates.clear();
    for clip_read in reads {
        let read = clip_read.read;
        let Some((base, quality)) = clipped_base_at(read, pos, rule, &scratch.window, window_start)
        else {
            continue;
        };
        if !scratch.substitutions.iter().any(|s| s.base == base)
            || scratch
                .chains_in_locus
                .binary_search(&clip_read.chain_id)
                .is_ok()
        {
            continue;
        }
        scratch.candidates.push(ClippedCandidate {
            read_id: clip_read.read_id,
            chain_id: clip_read.chain_id,
            read_group: read.read_group,
            base,
            ln_error: minted_ln_read_error(&read.quality_errors, quality, read.mq_log_err),
            fwd: !read.is_reverse_strand,
            placed_left: read_placed_left(
                u64::from(read.alignment_start),
                u64::from(read.alignment_end),
                u64::from(pos),
                u64::from(pos),
            ),
            low_quality: is_low_base_quality(quality),
            mapq: read.mapq,
            ln_placed: read.ln_placed,
            class: read.class,
        });
    }
    if scratch.candidates.is_empty() {
        return Ok(0);
    }
    scratch.candidates.sort_unstable_by_key(|c| c.read_id);

    let mut added = 0u32;
    for at in 0..scratch.candidates.len() {
        let candidate = scratch.candidates[at];
        // One read of a fragment: the first in read-id order.
        if scratch.candidates[..at]
            .iter()
            .any(|earlier| earlier.chain_id == candidate.chain_id)
        {
            continue;
        }
        // PANIC-FREE: a candidate's base was found among the substitutions above.
        let substitution = scratch
            .substitutions
            .iter_mut()
            .find(|s| s.base == candidate.base)
            .expect("a candidate's base is a substitution");
        if substitution.clipped_reads >= substitution.aligned_reads {
            continue;
        }
        substitution.clipped_reads += 1;
        add_to_locus(locus, &candidate);
        added += 1;
    }
    Ok(added)
}

/// Fetch `length` bases from `start` into `out`, fewer where the contig ends first.
fn fetch_clamped<F: RefSeq>(
    reference: &F,
    contig: ContigId,
    start: u32,
    length: u64,
    out: &mut Vec<u8>,
) -> Result<(), RefSeqError> {
    match reference.fetch_into(contig, u64::from(start), length, out) {
        Ok(()) => Ok(()),
        Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
            let available = (contig_length + 1).saturating_sub(u64::from(start));
            out.clear();
            if available > 0 {
                reference.fetch_into(contig, u64::from(start), available, out)?;
            }
            Ok(())
        }
        Err(other) => Err(other),
    }
}

/// Add one clipped read to the locus: into the complete observation of its base and read group,
/// made where there is none, at the place `finalise`'s order (bases, witness, read group) puts it.
fn add_to_locus(locus: &mut SampleLocusObservations, candidate: &ClippedCandidate) {
    let bases = [candidate.base];
    let found = locus.observations.binary_search_by(|o| {
        (&*o.bases, o.read_witness.sort_key(), o.read_group.0).cmp(&(
            &bases[..],
            ReadWitness::Complete.sort_key(),
            candidate.read_group.0,
        ))
    });
    let at = match found {
        Ok(at) => at,
        Err(at) => {
            locus.observations.insert(
                at,
                SequenceObservation {
                    shared_differences: Box::default(),
                    shared_difference_masks: Box::default(),
                    flank_deletion: crate::locus_generation::FlankDeletion::NONE,
                    held_flank: None,
                    bases: Box::new(bases),
                    read_witness: ReadWitness::Complete,
                    read_group: candidate.read_group,
                    num_obs: 0,
                    num_fwd: 0,
                    q_sum: SummedLogError::from_nats(0.0),
                    mapq_sum: 0,
                    mapq_sum_sq: 0,
                    misplacement: crate::types::MisplacementSums::NONE,
                    classes: crate::read::read_class::ReadClassSplit::none(),
                    placed_left: 0,
                    num_low_quality: 0,
                    chain_ids: Vec::new(),
                },
            );
            at
        }
    };
    let observation = &mut locus.observations[at];
    let mapq = u32::from(candidate.mapq);
    observation.num_obs += 1;
    observation.num_fwd += u32::from(candidate.fwd);
    // Rounded again after the addition: one more rounding of a sum already rounded once, far
    // below anything the likelihoods resolve.
    observation.q_sum = SummedLogError::from_nats(observation.q_sum.nats() + candidate.ln_error);
    observation.mapq_sum += mapq;
    observation.mapq_sum_sq += u64::from(mapq) * u64::from(mapq);
    observation.misplacement = observation.misplacement.plus_read(candidate.ln_placed);
    observation.classes = std::mem::take(&mut observation.classes).plus_read(
        candidate.class,
        candidate.mapq,
        candidate.ln_placed,
    );
    observation.placed_left += u32::from(candidate.placed_left);
    observation.num_low_quality += u32::from(candidate.low_quality);
    if let Err(slot) = observation.chain_ids.binary_search(&candidate.chain_id) {
        observation.chain_ids.insert(slot, candidate.chain_id);
    }
}
