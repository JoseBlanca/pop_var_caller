//! **What a record needs that the called locus does not carry** — the run's half of the seam
//! [`vcf::assemble`](crate::vcf::assemble) describes from the other side.
//!
//! `assemble_record` turns a [`LocusInference`] plus a [`LocusEvidenceForOutput`] into a
//! record, and its module note says the second of those is *"this module's guess at the shape
//! the stream will hand over"*. This is the stream. Everything here is read while the merge's
//! [`CohortObservation`] is still in hand, because none of it can be recovered afterwards: the
//! observation is dropped as soon as its genotypes exist, which is what calling inside the
//! builder buys (`doc/devel/ng/arch/run_streaming.md` §3.4).
//!
//! # The three numberings meet here again, and one of them is new
//!
//! [`shape_generic_locus`](crate::calling::evidence_shaping) already has to reconcile the
//! merge's covering samples, the run's sample order and the calling scratch's rows. The record
//! adds a fourth axis that is not a sample axis at all: **the merge's allele table and the
//! record's are different tables**, because candidate selection drops alleles between them. So
//! every per-allele count here is keyed by [`AlleleRemap`] and never by the merge's own index —
//! a read on an allele selection dropped belongs in `DP` and in no `AD` slot
//! (`doc/devel/ng/spec/vcf_output.md` §7), and using the merge's index would put it in the
//! wrong one instead.
//!
//! # The padding base, and why it is fetched here
//!
//! VCF cannot spell an empty allele, so a record with one is written by giving every allele a
//! flanking reference base (spec §5). **The locus does not carry that base**: the merge gathers
//! the bases of the span and no more. So it is fetched from the run's own reference — one
//! accessor for the whole run, minted beside the walkers' — at the moment the record is built,
//! which is the only moment that knows both the span and whether any allele is empty.
//!
//! **Only repeat-tract loci ever need it.** Every generic record starts at an anchor base that
//! both of its alleles keep: a deletion's reference span is the anchor plus the deleted run and
//! an insertion's is the anchor plus its own inserted length (`ReadEvent::record_span`,
//! `locus_generation/pileup/decompose.rs`), so **no allele a generic locus is called over is
//! ever empty**. A repeat-tract locus can carry an empty allele — the whole tract deleted — and
//! that is where the base is fetched. It cannot be left out: `VcfRecord::new` asserts a padding
//! base is carried **exactly** when some allele is empty, so a run that did not compute one
//! would panic at the first record that needed it rather than write a wrong one.
//!
//! **Never invented.** The caller this one replaced put the letter `N` at a span starting at a
//! contig's first base; spec §5 declines to do that, so a base that cannot be read is a run that
//! stops and says which position it could not read.

use crate::calling::allele_candidates::{AlleleRemap, SelectionVerdict, UnmatchedSupport};
use crate::calling::likelihood::generic::{
    carrier_sequence_ends_with, carrier_sequence_starts_with,
};
use crate::calling::quality::artifact_correction::correct_site_quality;
use crate::calling::{CandidateAlleles, LocusInference, ReferenceBesideLocus, SampleGenotypeCall};
use crate::cohort_observation::{CohortObservation, LocusBorder, PartialObservation};
use crate::locus_generation::{LocusKind, LocusLen, WitnessedLocusPositions};
use crate::read_phase::record_reads::RecordReadAlleles;
use crate::ref_seq::{EvictableRefSeq, RefSeq, RefSeqError};
use crate::run::cohort_merge::build::LocusReads;
use crate::types::GenomeRegion;
use crate::vcf::assemble::{LocusEvidenceForOutput, SampleEvidenceForOutput};
use crate::vcf::{
    FIRST_POSITION_OF_A_CONTIG, FilterVerdict, MapqPool, PaddingBase, TractAnnotation,
};
use crate::window_coverage::WindowCoverage;

/// **Whether this locus establishes a variant at all**, which is what decides if it reaches
/// the file (`doc/devel/ng/spec/vcf_output.md` §9).
///
/// A locus every sample was called homozygous-reference at, or no sample was called at,
/// established nothing: its absence from the file says *nothing here*, which is exactly what
/// production's generic path means by leaving it out. There is no gVCF and no reference block.
///
/// **The test is on the calls the file would write, not on the ones the loop made.** A sample
/// whose reads said nothing is written `./.` (spec §7.1) and carries no allele, so it cannot be
/// what keeps a locus in the file — which is the same rule
/// [`assemble_record`](crate::vcf::assemble::assemble_record) applies one step later.
#[must_use]
pub fn a_written_genotype_carries_an_alternative(locus: &LocusInference) -> bool {
    locus.per_sample.iter().any(|call| match call {
        SampleGenotypeCall::Missing => false,
        SampleGenotypeCall::Called {
            genotype,
            reads_were_uninformative,
            ..
        } => {
            !*reads_were_uninformative
                && genotype
                    .alleles()
                    .iter()
                    .any(|allele| !allele.is_reference())
        }
    })
}

/// The two buffers [`reference_beside_locus`] reads the flanks into, kept by a worker across
/// loci so a run allocates them once.
#[derive(Debug, Default)]
pub struct ReferenceBesideScratch {
    before: Vec<u8>,
    after: Vec<u8>,
}

/// **The reference either side of an ordinary locus, as much as its partial reads need** — what
/// a read that ran out inside the locus is compared against after the allele
/// (`doc/devel/ng/spec/read_likelihoods.md` §5.3).
///
/// A read flush to the left border shows the allele and then the reference after the locus; one
/// flush to the right shows the reference before it and then the allele. The flank is needed only
/// past the allele's end, so **each side is read as far as the longest such partial showed beyond
/// the locus's shortest allele, and not at all where none did** — the ordinary case, since most
/// loci have no partial longer than any allele. The alleles the loop is called over are always
/// among the merge's, so the shortest of the merge's bounds them all.
///
/// **A repeat tract gets nothing**: its reads are re-aligned against flanks the tract carries,
/// and this rule is the ordinary path's. A contig's end clamps the side that would run past it.
///
/// # Errors
///
/// Whatever the reference fetch refuses, other than running past the contig's end.
pub fn reference_beside_locus<'s, R>(
    reference: &R,
    observation: &CohortObservation,
    scratch: &'s mut ReferenceBesideScratch,
) -> Result<ReferenceBesideLocus<'s>, RefSeqError>
where
    R: RefSeq,
{
    scratch.before.clear();
    scratch.after.clear();
    if !matches!(observation.kind, LocusKind::Generic) {
        return Ok(ReferenceBesideLocus::NONE);
    }
    let Some(shortest_allele) = observation.alleles.iter().map(|allele| allele.len()).min() else {
        return Ok(ReferenceBesideLocus::NONE);
    };
    let locus_len = LocusLen::from_positions(observation.alleles[0].len() as u64);
    let mut needed_before = 0_usize;
    let mut needed_after = 0_usize;
    for partial in observation
        .per_sample
        .iter()
        .flat_map(|sample| &sample.partials)
    {
        let witness = &partial.witnessed_in_locus;
        let beyond_the_shortest_allele = partial.bases.len().saturating_sub(shortest_allele);
        // A row re-read after the merge is compared as a read flush to the border it is marked
        // with, whatever its witness ([`reread_spellings_cut_short`]).
        match partial.sequence_may_run_on_past {
            Some(LocusBorder::Right) => {
                needed_after = needed_after.max(beyond_the_shortest_allele);
                continue;
            }
            Some(LocusBorder::Left) => {
                needed_before = needed_before.max(beyond_the_shortest_allele);
                continue;
            }
            None => {}
        }
        // Only a single run anchored at exactly one border is compared against a flank; every
        // other shape is compared against the allele alone or against nothing.
        if witness.runs().len() != 1 {
            continue;
        }
        match (witness.is_flush_left(), witness.is_flush_right(locus_len)) {
            (true, false) => needed_after = needed_after.max(beyond_the_shortest_allele),
            (false, true) => needed_before = needed_before.max(beyond_the_shortest_allele),
            _ => {}
        }
    }

    let region = observation.region;
    if needed_before > 0 {
        let first = region.start.get();
        let start = first
            .saturating_sub(needed_before as u64)
            .max(FIRST_POSITION_OF_A_CONTIG.get());
        if start < first {
            reference.fetch_into(region.contig, start, first - start, &mut scratch.before)?;
        }
    }
    if needed_after > 0 {
        let start = region.end.get() + 1;
        match reference.fetch_into(
            region.contig,
            start,
            needed_after as u64,
            &mut scratch.after,
        ) {
            Ok(()) => {}
            Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
                let available = (contig_length + 1).saturating_sub(start);
                if available > 0 {
                    reference.fetch_into(region.contig, start, available, &mut scratch.after)?;
                }
            }
            Err(other) => return Err(other),
        }
    }
    Ok(ReferenceBesideLocus {
        before: &scratch.before,
        after: &scratch.after,
    })
}

/// **The site quality below which a called locus is not written**, by default — `--min-site-quality`.
///
/// The threshold reads the quality the record would carry: the site quality after the artifact
/// correction (`calling_quality.md` §3.5, which pins that the gate and the `QUAL` column read one
/// number). A site whose two artifact penalties outweigh its evidence is floored at zero, and
/// those are most of the false calls this caller writes.
///
/// **One, not GATK's thirty, because the site quality already grows with depth.** Measured on the
/// three GIAB samples, each over its own 100 regions (false / true calls removed): below 1 removes
/// 141 / 15 at 5×, 215 / 17 at 10×, 142 / 2 at 30× and 32 / 3 at 300×; below 30 removes 212 / 117,
/// 275 / 131, 148 / 18 and 33 / 3, so the extra cut costs more than a hundred true calls at each
/// low depth for a few dozen false ones. On 50 tomato accessions at about 3×, against GATK's joint
/// calls over all 80 regions, below 1 removes 26,696 sample genotypes GATK does not call and 382
/// it does. **Zero turns the threshold off** — no quality is below zero.
pub const DEFAULT_MIN_SITE_QUALITY: f32 = 1.0;

/// **Re-read the reads the mapper laid straight across the reference where a longer allele began**
/// — one ordinary locus, before candidate selection sees it (item 2 of the GIAB report on
/// 5d2abae4; `doc/devel/ng/spec/read_likelihoods.md` §5.3).
///
/// A read that ends a few bases into an inserted copy cannot be placed with a gap, so the mapper
/// aligns it straight across the reference, and the start of the copy comes out as substitutions.
/// It covers every position of the locus, so the merge stores it as a **complete** observation of
/// a sequence of its own — at GIAB HG003 chr15:96140584, 34 reads showing exactly the first 46
/// bases of a 24-base insertion, against 107 that carry the insertion whole. That sequence is
/// then a candidate allele no haplotype carries, and the homozygous insertion is called `1/2`.
///
/// **The rule.** An alternative allele `S` at least as long as the reference — a spelling of
/// substitutions alone, or of an insertion shorter than `A`'s — whose bases are exactly the start
/// of another allele
/// `A` followed by the reference past the locus, or exactly the end of `A` preceded by the
/// reference before it, is a spelling of `A` cut short rather than evidence of its own. Its
/// complete rows become partial rows covering the whole locus and marked to run on past that
/// border ([`PartialObservation::sequence_may_run_on_past`]), so they count for every allele a
/// carrier of which would have shown the same bases. Four guards: `A` must have at least as many
/// complete reads across the cohort as `S`, so a handful of odd reads cannot re-read a
/// well-supported allele; `A` and `S` must differ in length by two bases or more, because a
/// one-base shift inside a homopolymer is invisible and a real SNP just before one spells the
/// start of a one-base insertion; the reference is never re-read, since it is the allele every
/// genotype is measured against and the slide in the walk already covers its ambiguous reads; and
/// a substitution spelling whose departure from the reference `A` carries too, and with at least
/// half as many complete reads as `A`, is `A` without its insertion, a haplotype of its own
/// ([`is_the_longer_allele_without_its_insertion`]); where `A` is a deletion, which has no
/// insertion to take out, `S` is always re-read.
///
/// `S`'s entry in the allele table is kept with no complete reads behind it, which candidate
/// selection's admission rule then declines. A locus where nothing qualifies is left untouched,
/// which is every locus whose alleles are all one length and every locus the reference before or
/// after cannot be read for.
///
/// # Errors
///
/// Whatever the reference fetch refuses, other than running past the contig's end.
///
/// `read_end_rule` is the read-end rule the cohort's reads were collected under
/// (`indel_read_end.md` §5): it decides whether a spelling one base apart is re-read at all, and
/// whether one two bases or more apart is re-read in every sample or sample by sample. A run
/// from alignments hands in its own environment's; a run from psp files hands in what the files
/// record ([`CallingSettings::read_end_rule`](super::callers::CallingSettings)).
pub fn reread_spellings_cut_short<R>(
    reference: &R,
    observation: &mut CohortObservation,
    scratch: &mut ReferenceBesideScratch,
    read_end_rule: crate::read::indel_read_end::IndelReadEndSetting,
) -> Result<(), RefSeqError>
where
    R: RefSeq,
{
    let setting = read_end_rule;
    reread_spellings_cut_short_under(
        reference,
        observation,
        scratch,
        one_base_reread_under(setting),
        longer_reread_under(setting),
    )
}

/// What [`reread_spellings_cut_short`] does with a spelling **two bases or more** apart in length
/// from the allele it would be cut from.
///
/// The rule as written re-reads such a spelling in every sample once the allele it would be cut
/// from has at least as many complete reads across the cohort. That count guard leans on the
/// reads cut short themselves: they are counted for the spelling, so a haplotype of its own
/// (a SNP on the other chromosome copy from the indel) usually outnumbers the indel and is left
/// alone. **With the read-level rule on ([`crate::read::indel_read_end`]) the guard no longer
/// holds**: the reads cut short have been moved to the indel or clipped away, the indel's count
/// rises and the spelling's falls, and what is left of the spelling is re-read whole. At GIAB
/// HG06807 chr14:73937068 (`CATA`, a `CA` deletion on one copy and the SNP `CACA` on the other,
/// 16 and 20 reads) four of the SNP's reads were clipped as ambiguous, the counts tied at 16, and
/// the 16 remaining SNP reads were re-read as the deletion cut short: `1|2` became `1/1`
/// (`doc/devel/reports/day_2026-12-21_readend2.md`).
///
/// What tells the two apart is where the reads lie, as for the one-base case
/// ([`OneBaseReread`]): a read cut short stops within the indel's length of the locus, so it
/// lies on one side of it; a haplotype's reads lie on both sides.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LongerReread {
    /// The rule as written above: re-read in every sample. In force without the read-level rule
    /// (`PVC_INDEL_READ_END=one-base` or `off`), which was the default until 2026-12-22.
    EverySample,
    /// Re-read only **in the samples** where at least [`ON_THE_CUT_SIDE_OF_FOUR`] in four of the
    /// spelling's complete reads lie on the side a read cut short lies on. In force with the
    /// read-level rule, so by default since 2026-12-22 (not under `PVC_INDEL_READ_END=one-base`
    /// or `off`).
    WhereTheReadsLieOnTheCutSide,
}

/// The re-read of spellings two bases or more apart a `PVC_INDEL_READ_END` setting gives.
fn longer_reread_under(setting: crate::read::indel_read_end::IndelReadEndSetting) -> LongerReread {
    if setting.rereads_ends_in_the_stream() {
        LongerReread::WhereTheReadsLieOnTheCutSide
    } else {
        LongerReread::EverySample
    }
}

/// Whether [`reread_spellings_cut_short`] also re-reads a spelling one base apart in length from
/// the allele it was cut from: **yes, since 2026-12-20** (`read_likelihoods.md`, "A spelling one
/// base apart"; measured in `doc/devel/reports/day_2026-12-19_indels.md` §6). Read once a process, in
/// [`crate::read::indel_read_end::IndelReadEndSetting::from_environment`].
///
/// `PVC_INDEL_READ_END=off` restores the rule as it was, for a comparison run. So does
/// `PVC_INDEL_READ_END=reads-only`, which runs the read-level rule
/// ([`crate::read::indel_read_end`]) without this one. The default runs both, and
/// `PVC_INDEL_READ_END=one-base` runs this one alone: the
/// read-level rule changes a read before the walk counts it, so the spelling's rows this rule
/// meets hold only the reads that rule left alone (no read of the sample wrote the indel with a
/// gap), and no read is re-read twice.
///
/// The one-base re-read a `PVC_INDEL_READ_END` setting gives.
fn one_base_reread_under(
    setting: crate::read::indel_read_end::IndelReadEndSetting,
) -> OneBaseReread {
    if setting.rereads_one_base_at_calling() {
        OneBaseReread::WhereTheReadsLieOnTheCutSide
    } else {
        OneBaseReread::Never
    }
}

/// What [`reread_spellings_cut_short`] does with a spelling **one base** apart in length from the
/// allele it would be cut from.
///
/// The sequences cannot tell a read of a one-base indel cut short from a real SNP beside a
/// homopolymer: both spell the same bases inside the locus. What differs is where the read lies.
/// A read cut short stops within a few bases of the indel, so nearly all of it lies on one side of
/// the locus: left of it when it was cut at the right border, right of it when cut at the left
/// one. Reads of a real allele lie on both sides about equally. The walk stores, per allele and
/// read group, how many reads lie mostly left of the locus
/// ([`AlleleSupport::placed_left`](crate::cohort_observation::AlleleSupport::placed_left)), which
/// is half a read's length coarser than "stops within a few bases" and is the only per-read
/// position the merge keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum OneBaseReread {
    /// The rule as it was: such a spelling is never re-read.
    Never,
    /// Re-read **in the samples** where at least [`ON_THE_CUT_SIDE_OF_FOUR`] in four of the
    /// spelling's complete reads lie on the side a read cut short lies on, and only when the
    /// spelling has fewer than half the other allele's complete reads across the cohort — the
    /// share above which the rule already takes a spelling for a haplotype of its own.
    WhereTheReadsLieOnTheCutSide,
}

/// Of four complete reads of a one-base spelling in a sample, how many must lie on the side a read
/// cut short lies on for the sample's rows to be re-read. One, two and three reads must all lie
/// there; the fourth may be a read with errors of its own (at GIAB HG002 chr1:208,493,696 three
/// reads cut short and one read with four mismatches spell the same substitution). Set by that
/// argument, not fitted.
const ON_THE_CUT_SIDE_OF_FOUR: f64 = 3.0;

/// Whether the low-base-quality penalty is kept off loci with an indel allele: **yes, since
/// 2026-12-20** (`calling_quality.md` §6.6; measured in
/// `doc/devel/reports/day_2026-12-19_indels.md` §7). `PVC_LBQ_SNPS_ONLY=off` charges every locus
/// as before, for a comparison run. Read once a process.
///
/// # Panics
/// On a value other than `on` or `off`: a mistyped restoring value must not run as the default.
fn low_base_quality_for_snps_only_from_environment() -> bool {
    static SWITCH: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *SWITCH.get_or_init(|| {
        let value = std::env::var("PVC_LBQ_SNPS_ONLY").ok();
        low_base_quality_for_snps_only_under(value.as_deref())
            .unwrap_or_else(|message| panic!("{message}"))
    })
}

/// What a value of `PVC_LBQ_SNPS_ONLY` asks for, `None` for unset: the penalty for SNP loci only,
/// unless `off`.
///
/// # Errors
/// A value that is neither `on` nor `off` (review 2026-12-20, finding 11).
fn low_base_quality_for_snps_only_under(value: Option<&str>) -> Result<bool, String> {
    match value {
        None | Some("" | "on") => Ok(true),
        Some("off") => Ok(false),
        Some(other) => Err(format!(
            "PVC_LBQ_SNPS_ONLY={other} names no setting: on or off"
        )),
    }
}

/// Whether a locus with these written alleles, the reference first, is spared the low-base-quality
/// penalty when the penalty is for SNPs only: any allele of another length than the reference is
/// an indel allele, and the whole locus is spared with it.
fn low_base_quality_spares_this_locus<'a>(
    snps_only: bool,
    mut alleles: impl Iterator<Item = &'a [u8]>,
) -> bool {
    if !snps_only {
        return false;
    }
    let Some(reference) = alleles.next() else {
        return false;
    };
    alleles.any(|allele| allele.len() != reference.len())
}

/// **The alleles the record will write**, the reference first: the reference, and every
/// alternative some sample's called genotype names. A candidate no genotype names is dropped by the
/// VCF writer (`vcf::assemble`'s `drop_alternatives_no_sample_calls`), and this is the same rule,
/// including its exception: where no sample is called at all, every candidate is written.
///
/// The low-base-quality penalty is spared by an indel allele *written* (`calling_quality.md`
/// §6.6). Spared by any candidate, a false SNP beside a G or C run escaped the penalty whenever a
/// slippage indel there had reads enough to be a candidate, though no sample was called with it
/// (review 2026-12-20, finding 6).
fn alleles_the_record_writes<'a>(
    candidates: impl ExactSizeIterator<Item = &'a [u8]>,
    calls: &[SampleGenotypeCall],
) -> Vec<&'a [u8]> {
    let mut named = vec![false; candidates.len()];
    let mut any_named = false;
    for genotype in calls.iter().filter_map(|call| call.genotype()) {
        for allele in genotype.alleles() {
            if let Some(slot) = named.get_mut(usize::from(allele.get())) {
                *slot = true;
                any_named = true;
            }
        }
    }
    candidates
        .enumerate()
        .filter(|&(index, _)| index == 0 || !any_named || named[index])
        .map(|(_, allele)| allele)
        .collect()
}

/// [`reread_spellings_cut_short`] with the one-base case's setting given, not read from the
/// environment, and the longer case re-read in every sample ([`LongerReread::EverySample`]).
#[cfg(test)]
pub(crate) fn reread_spellings_cut_short_with<R>(
    reference: &R,
    observation: &mut CohortObservation,
    scratch: &mut ReferenceBesideScratch,
    one_base: OneBaseReread,
) -> Result<(), RefSeqError>
where
    R: RefSeq,
{
    reread_spellings_cut_short_under(
        reference,
        observation,
        scratch,
        one_base,
        LongerReread::EverySample,
    )
}

/// [`reread_spellings_cut_short`] with both settings given, not read from the environment.
pub(crate) fn reread_spellings_cut_short_under<R>(
    reference: &R,
    observation: &mut CohortObservation,
    scratch: &mut ReferenceBesideScratch,
    one_base: OneBaseReread,
    longer_reread: LongerReread,
) -> Result<(), RefSeqError>
where
    R: RefSeq,
{
    if !matches!(observation.kind, LocusKind::Generic) || observation.alleles.len() < 3 {
        return Ok(());
    }
    let lengths = observation.alleles.iter().map(|allele| allele.len());
    let (shortest, longest) =
        lengths.fold((usize::MAX, 0), |(lo, hi), len| (lo.min(len), hi.max(len)));
    // A spelling and the allele it was cut from differ in length, and the flank needed to tell
    // them apart is at most that difference.
    let flank = longest - shortest;
    if flank == 0 {
        return Ok(());
    }
    let mut complete_reads = vec![0_u64; observation.alleles.len()];
    for sample in &observation.per_sample {
        for row in &sample.supported {
            complete_reads[row.allele] += u64::from(row.support.num_reads);
        }
    }
    let reference_len = observation.alleles[0].len();
    fetch_flanks(reference, observation.region, flank, scratch)?;

    // **The longer alleles are tried best-supported first, ties by bases** — never in the merge
    // table's order, which is the order the samples were given. A spelling can match more than
    // one longer allele, on different borders, and the first match wins: on 63 tomato
    // accessions, SL4.0ch10:57543357's `AAAAAA` was cut short on the right in one sample order
    // and on the left in the other, and the site's QUAL moved with it.
    let mut longer_first: Vec<usize> = (0..observation.alleles.len()).collect();
    longer_first.sort_unstable_by(|&left, &right| {
        complete_reads[right]
            .cmp(&complete_reads[left])
            .then_with(|| observation.alleles[left].cmp(&observation.alleles[right]))
    });
    let mut cut_short: Vec<Option<LocusBorder>> = vec![None; observation.alleles.len()];
    // The spellings one base apart from the allele they were cut from: re-read sample by sample,
    // by where each sample's reads lie ([`OneBaseReread`]).
    // Such a spelling can fit at both borders (a deleted `G` between two `T`s spells `TT` either
    // way), so both are kept, `(right, left)`, and each sample's reads choose.
    let mut one_base_apart = vec![(false, false); observation.alleles.len()];
    // The allele each such spelling was matched against: a sample's own reads of it decide, below,
    // whether that sample's reads of the spelling can be its carriers' reads cut short.
    let mut cut_from = vec![0_usize; observation.alleles.len()];
    // The spellings two bases or more apart whose re-read each sample's reads decide the same way
    // ([`LongerReread::WhereTheReadsLieOnTheCutSide`]): `(right, left)`, the border they fit.
    let mut by_side = vec![(false, false); observation.alleles.len()];
    let longer_by_side = longer_reread == LongerReread::WhereTheReadsLieOnTheCutSide;
    for (spelling, bases) in observation.alleles.iter().enumerate().skip(1) {
        // **Never a spelling shorter than the reference.** A deletion's own allele is a prefix of
        // the reference's whenever it removes the locus's last bases, and a read carrying it
        // crossed the locus with it — trying it here re-read 20 true deletions at 300x on GIAB.
        if complete_reads[spelling] == 0 || bases.len() < reference_len {
            continue;
        }
        for &longer in &longer_first {
            let allele = &observation.alleles[longer];
            if longer == spelling
                || allele.len() == bases.len()
                || complete_reads[longer] < complete_reads[spelling]
            {
                continue;
            }
            // **Two bases or more apart in length.** A one-base indel shifts what follows by
            // one, which inside a homopolymer cannot be seen: a SNP just before a run of `A`s
            // spells exactly the start of a one-base insertion there. On 63 tomato accessions
            // that re-read a SNP GATK calls in 52 of them (SL4.0ch12:18047655).
            // With [`OneBaseReread::WhereTheReadsLieOnTheCutSide`] the one-base case is tried
            // too, under two guards of its own: fewer than half `allele`'s reads here, and, below,
            // each sample's reads lying on the side a read cut short lies on.
            let one_base_here = allele.len().abs_diff(bases.len()) < 2;
            if one_base_here
                && (one_base == OneBaseReread::Never
                    || complete_reads[spelling].saturating_mul(2) >= complete_reads[longer])
            {
                continue;
            }
            // **A spelling that carries an insertion is read only as a shorter insertion than the
            // allele it was cut from**: a read starting inside an inserted copy, which the mapper
            // fitted with fewer inserted bases. At GIAB HG002 chr1:243535155, 37 reads showed
            // exactly the last 56 bases of a 68-base allele carrying a 19-base insertion. Against
            // a shorter allele it would be a longer insertion, which no read cut short spells.
            if bases.len() > reference_len && allele.len() < bases.len() {
                continue;
            }
            // **A haplotype of its own**: spelled as `allele` without its insertion, and with
            // too many reads to be `allele`'s carriers cut short. Either alone is not enough —
            // see [`is_the_longer_allele_without_its_insertion`]. **Against a deletion, never**:
            // the deletion has no insertion to take out, and a substitution spelling it cut short
            // is re-read. The real SNP beside a real deletion that once needed an exception here
            // (GIAB HG002 chr10:28,797,709, a `G>A` joining a flank to an `A15` run) lies inside
            // that run's STR flank window now, where the STR path reads each read's bases whole
            // (two-alignments fix A, 2026-12-01; the exception and its expected share of
            // cut-short reads were removed with no HG002 tandem-repeat tract changing at 5×,
            // 10× or 30×, one at 50×).
            let haplotype_of_its_own = |border| {
                let enough_reads =
                    complete_reads[spelling].saturating_mul(2) >= complete_reads[longer];
                if allele.len() < bases.len() {
                    return false;
                }
                is_the_longer_allele_without_its_insertion(
                    bases,
                    &observation.alleles[0],
                    allele,
                    border,
                ) && enough_reads
            };
            let at_the_right = carrier_sequence_starts_with(allele, &scratch.after, bases)
                && !haplotype_of_its_own(LocusBorder::Right);
            if at_the_right && !one_base_here {
                cut_short[spelling] = Some(LocusBorder::Right);
                one_base_apart[spelling] = (false, false);
                by_side[spelling] = (longer_by_side, false);
                break;
            }
            let at_the_left = carrier_sequence_ends_with(&scratch.before, allele, bases)
                && !haplotype_of_its_own(LocusBorder::Left);
            if at_the_left || at_the_right {
                let border = if at_the_right {
                    LocusBorder::Right
                } else {
                    LocusBorder::Left
                };
                // **A one-base match does not end the search.** The first one is kept, but an
                // allele two bases or more apart that the spelling also fits is a re-read in
                // every sample, as it was before the one-base case was tried, and takes its
                // place (review 2026-12-20, finding 5).
                if one_base_here {
                    if cut_short[spelling].is_none() {
                        cut_short[spelling] = Some(border);
                        one_base_apart[spelling] = (at_the_right, at_the_left);
                        cut_from[spelling] = longer;
                    }
                    continue;
                }
                cut_short[spelling] = Some(border);
                one_base_apart[spelling] = (false, false);
                by_side[spelling] = (false, longer_by_side);
                break;
            }
        }
    }
    if cut_short.iter().all(Option::is_none) {
        return Ok(());
    }

    let positions = u16::try_from(observation.alleles[0].len())
        .expect("an ordinary locus is bounded by --max-locus-span, far inside u16");
    let whole_locus = WitnessedLocusPositions::one_run_from_offset_and_length(0, positions)
        .expect("a locus covers at least its reference base, and its length fits in u16");
    let any_one_base_apart = one_base_apart
        .iter()
        .chain(&by_side)
        .any(|&(right, left)| right || left);
    // Per allele, this sample's complete reads and how many of them lie mostly left of the locus.
    let mut reads_and_left = vec![(0.0_f64, 0.0_f64); observation.alleles.len()];
    for sample in &mut observation.per_sample {
        if any_one_base_apart {
            reads_and_left.fill((0.0, 0.0));
            for row in &sample.supported {
                reads_and_left[row.allele].0 += f64::from(row.support.num_reads);
                reads_and_left[row.allele].1 += row.support.placed_left;
            }
        }
        let mut moved = false;
        sample.supported.retain(|row| {
            let Some(mut border) = cut_short[row.allele] else {
                return true;
            };
            // Cut at the right border, the read ends just past the locus and lies left of it;
            // cut at the left border, it starts just before and lies right of it.
            let enough = |on_the_cut_side: f64, reads: f64| {
                on_the_cut_side * 4.0 >= ON_THE_CUT_SIDE_OF_FOUR * reads
            };
            // **Two bases or more apart, under the read-level rule**: this sample's reads of the
            // spelling stay as they stand unless they lie on the side a read cut short lies on
            // ([`LongerReread`]).
            let (side_right, side_left) = by_side[row.allele];
            if side_right || side_left {
                let (reads, left) = reads_and_left[row.allele];
                let on_the_cut_side = if side_right { left } else { reads - left };
                if !enough(on_the_cut_side, reads) {
                    return true;
                }
            }
            let (fits_right, fits_left) = one_base_apart[row.allele];
            if fits_right || fits_left {
                let (reads, left) = reads_and_left[row.allele];
                // **Only in a sample with reads of the allele it would be cut from.** The count
                // guard above is cohort-wide, so a common one-base indel passes it in every
                // sample; a sample with fewer complete reads of that allele than of the spelling
                // has too few carriers' reads to have been cut short, and its spelling is read as
                // it stands. At one sample the cohort guard already implies this one. Without
                // it, a sample's lone read of a real SNP beside a common deletion was re-read 1
                // time in 2, and every time where the spelling fits both borders (review
                // 2026-12-20, finding 2).
                if reads_and_left[cut_from[row.allele]].0 < reads {
                    return true;
                }
                border = if fits_right && enough(left, reads) {
                    LocusBorder::Right
                } else if fits_left && enough(reads - left, reads) {
                    LocusBorder::Left
                } else {
                    return true;
                };
            }
            sample.partials.push(PartialObservation {
                held_flank: None,
                witnessed_in_locus: whole_locus.clone(),
                read_group: row.read_group,
                bases: observation.alleles[row.allele].clone(),
                num_reads: row.support.num_reads,
                q_sum: row.support.q_sum,
                misplacement: row.support.misplacement,
                classes: row.classes.clone(),
                sequence_may_run_on_past: Some(border),
            });
            moved = true;
            false
        });
        if moved {
            // The order the merge sorts partials in, with the mark last so the key stays total:
            // a re-read row covers the whole locus, which no row the merge minted does.
            sample.partials.sort_unstable_by(|left, right| {
                (
                    &left.witnessed_in_locus,
                    left.read_group,
                    &left.bases,
                    left.sequence_may_run_on_past,
                )
                    .cmp(&(
                        &right.witnessed_in_locus,
                        right.read_group,
                        &right.bases,
                        right.sequence_may_run_on_past,
                    ))
            });
        }
    }
    Ok(())
}

/// **Whether a substitution spelling `spelling` is `longer` with its insertion taken out, rather
/// than `longer` cut short** — the guard that keeps [`reread_spellings_cut_short`] off a real
/// haplotype.
///
/// A read cut short at the right border spells the start of `longer` laid over the reference, so
/// where it first departs from the reference it shows the inserted copy, and `longer` ends with
/// the reference there instead. A read of a haplotype carrying `longer`'s substitutions but not
/// its insertion departs from the reference at those substitutions, and `longer`, which carries
/// them too after its insertion, ends with exactly that stretch. So: from the first base where
/// `spelling` departs from `reference` to its end, does `longer` end with it? At the left border
/// the same from the start, through the last base where it departs.
///
/// At GIAB HG002 chr22:37788634 the heterozygous `AACA` insertion and a homozygous `G>A` 12 bases
/// on fall in one 13-base record, `GAACAAACAAACG`. The 16 reads carrying the substitution alone
/// spell `GAACAAACAAACA`, exactly the first 13 bases of the 18 carrying both, so they were re-read
/// as those cut short and the heterozygote was called `1/1`, reads 0 and 18 where DeepVariant saw
/// 23 and 17. The spelling departs from the reference at its last base, an `A`, and the longer
/// allele ends with that `A`: a haplotype of its own. At chr22:17595058 (`GTTTTT` beside
/// `GTTTTTTT`) the same holds; there the re-read was held off only because the substitution's
/// reads outnumbered the insertion's, 19 to 18.
///
/// **The sequences alone cannot settle it, so the caller also asks for the reads.** Where every
/// carrier has both the insertion and the substitution — a homozygote — its reads cut short spell
/// exactly what the substitution alone would, and this answers yes for them too. What differs is
/// how many there are: reads cut short are the carriers whose read happened to stop inside the
/// insertion's reach, a minority of them (34 against 107 at GIAB HG003 chr15:96140584, the case
/// the re-read was written for), while two haplotypes of one heterozygote bring about as many
/// each (16 and 18 here). So [`reread_spellings_cut_short`] keeps the spelling's reads complete
/// only when this holds **and** they are at least half as many as `longer`'s. Telling the two
/// apart read by read — a read of the substitution haplotype carries on along the reference past
/// the border, where a read cut short has stopped — would need the walk to store how far each
/// read ran past a record, which it does not.
///
/// Only substitution spellings, as long as the reference, and only against a longer allele: a
/// spelling that carries an insertion has no single base where it starts to depart, and is left to
/// the rule as it was; a deletion allele has no insertion to take out, and the caller judges a
/// spelling against one by its reads alone.
fn is_the_longer_allele_without_its_insertion(
    spelling: &[u8],
    reference: &[u8],
    longer: &[u8],
    border: LocusBorder,
) -> bool {
    if spelling.len() != reference.len() || longer.len() <= spelling.len() {
        return false;
    }
    let departs = |index: &usize| spelling[*index] != reference[*index];
    match border {
        LocusBorder::Right => (0..spelling.len())
            .find(departs)
            .is_some_and(|first| longer.ends_with(&spelling[first..])),
        LocusBorder::Left => (0..spelling.len())
            .rev()
            .find(departs)
            .is_some_and(|last| longer.starts_with(&spelling[..=last])),
    }
}

/// The reference `flank` bases either side of `region`, into `scratch`, each stopped at the
/// contig's ends.
fn fetch_flanks<R>(
    reference: &R,
    region: GenomeRegion,
    flank: usize,
    scratch: &mut ReferenceBesideScratch,
) -> Result<(), RefSeqError>
where
    R: RefSeq,
{
    scratch.before.clear();
    scratch.after.clear();
    let first = region.start.get();
    let start = first
        .saturating_sub(flank as u64)
        .max(FIRST_POSITION_OF_A_CONTIG.get());
    if start < first {
        reference.fetch_into(region.contig, start, first - start, &mut scratch.before)?;
    }
    let start = region.end.get() + 1;
    match reference.fetch_into(region.contig, start, flank as u64, &mut scratch.after) {
        Ok(()) => Ok(()),
        Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
            let available = (contig_length + 1).saturating_sub(start);
            if available > 0 {
                reference.fetch_into(region.contig, start, available, &mut scratch.after)?;
            }
            Ok(())
        }
        Err(other) => Err(other),
    }
}

/// **The reference base a record with an empty allele is padded with**, or `None` where every
/// allele spells bases.
///
/// Ordinarily the base immediately to the **left** of the span, with `POS` moving one base left
/// with it. At a span starting at the contig's first base there is nothing to the left, and the
/// base immediately to the **right** is appended instead with `POS` unmoved — the VCF 4.4 rule
/// for an event at position 1 (spec §5).
///
/// `scratch` is the fetch's destination and is cleared by the fetch; it is a parameter so that
/// a run reuses one buffer over a genome rather than allocating a one-byte `Vec` per indel.
///
/// # Errors
///
/// Whatever the reference fetch refuses. The ordinary reachable cause is the FASTA becoming
/// unreadable part-way through a run; the position being out of bounds needs a span that
/// starts at a contig's first base *and* ends at its last, which no aligned read can produce —
/// a read carrying a deletion must match reference on at least one side of it.
pub fn padding_base_beside<R>(
    reference: &R,
    region: GenomeRegion,
    alleles: &CandidateAlleles,
    scratch: &mut Vec<u8>,
) -> Result<Option<PaddingBase>, RefSeqError>
where
    R: RefSeq + EvictableRefSeq,
{
    if !alleles.iter().any(<[u8]>::is_empty) {
        return Ok(None);
    }
    let at_contig_start = region.start == FIRST_POSITION_OF_A_CONTIG;
    let position = if at_contig_start {
        region.end.get() + 1
    } else {
        region.start.get() - 1
    };
    reference.fetch_into(region.contig, position, 1, scratch)?;
    let base = scratch[0];
    // **Release what the run has walked past**, so the accessor's window does not grow into a
    // resident contig over a genome. Correctness does not depend on it: an evicted position is
    // simply read again. The loci this is driven over arrive in genome order, so only a later
    // repeat tract's [`base_before_left_flank`], which lies a flank's length left of its span,
    // can ask for a base behind the one just fetched, and it is then re-read.
    reference.evict_before(position);
    Ok(Some(if at_contig_start {
        PaddingBase::Right(base)
    } else {
        PaddingBase::Left(base)
    }))
}

/// **The reference base just before a repeat-tract locus's left flank**, or `None` at a SNP or
/// indel locus, and where the flank starts at the contig's first base.
///
/// A record widened over its alleles' reach into the flanks (`str_edge_deletion_alleles.md`
/// §5.8) is padded, when an allele comes out empty, with the base before the widened span. The
/// flank the locus holds supplies that base unless the reach spends the whole flank; then the
/// base lies one past what the locus holds, and only the reference has it. Without it the record
/// would be padded on the right in the middle of a contig, which VCF does not allow and
/// [`VcfRecord::new`](crate::vcf::VcfRecord::new) refuses — that stopped the 2,174-sample tomato
/// run on 2026-10-24 at a record starting at 5,661,839.
///
/// Read before [`padding_base_beside`], which evicts behind the base it reads, and this one lies
/// further left. It is read for every repeat-tract locus with an empty candidate allele, whether
/// or not its widening turns out to need it: which reach the alleles have is only settled at
/// assembly, where the reference is no longer open. A locus with no empty allele never needs it
/// — widening only adds flank bases to an allele, so it cannot empty one.
///
/// # Errors
///
/// Whatever the reference fetch refuses; see [`padding_base_beside`].
pub fn base_before_left_flank<R>(
    reference: &R,
    region: GenomeRegion,
    alleles: &CandidateAlleles,
    scratch: &mut Vec<u8>,
) -> Result<Option<u8>, RefSeqError>
where
    R: RefSeq,
{
    let flank = match alleles.kind() {
        LocusKind::Ssr(detail) => detail.left_flank.len(),
        LocusKind::SsrBundle(detail) => detail.left_flank.len(),
        LocusKind::Generic => return Ok(None),
    } as u64;
    if !alleles.iter().any(<[u8]>::is_empty) {
        return Ok(None);
    }
    // The flank is clamped at the contig's start, so it ends right before the span and starts
    // `flank` bases earlier, at position 1 at the earliest.
    let flank_start = region.start.get().saturating_sub(flank);
    if flank_start <= FIRST_POSITION_OF_A_CONTIG.get() {
        return Ok(None);
    }
    reference.fetch_into(region.contig, flank_start - 1, 1, scratch)?;
    Ok(Some(scratch[0]))
}

/// **Which allele each of every sample's reads showed, in the candidate table's numbering** (read
/// phase spec §2.3, step 1) — asked of the merge only here, for a locus calling is about to write,
/// because asking derives the locus's alleles a second time ([`LocusReads`]). A read allele on an
/// allele candidate selection dropped is dropped with it, as its reads leave `AD` for the leftover.
/// The capture names each read allele's sample itself, so nothing here pairs lists with samples.
#[must_use]
pub fn read_alleles_for_record(
    remap: &AlleleRemap,
    reads: &LocusReads<'_, '_>,
) -> RecordReadAlleles {
    let captured = reads.read_alleles();
    RecordReadAlleles::from_merge(captured.entries, |merge_allele| {
        remap
            .candidate_for(merge_allele as usize)
            .map(|written| u32::from(written.get()))
    })
    .with_dropped_by_the_cap(captured.dropped_by_the_cap)
}

/// **The written allele a dropped spelling with unknown bases stands for**: the one candidate
/// allele it agrees with wherever its bases are known
/// ([`agrees_where_known`](crate::locus_generation::agrees_where_known)), with the same flank
/// deletion. Compared with the candidates' own bases, so a sequence candidate selection added
/// for such spellings (the reference's letters in the window's unknown bases) is one of them.
/// `None` for a spelling with no unknown base, and where two candidates agree or none does —
/// such reads are evidence for no allele over another, and `AD` leaves them out.
pub(super) fn the_one_written_allele_it_agrees_with(
    locus: &LocusInference,
    observation: &CohortObservation,
    table_index: usize,
) -> Option<usize> {
    let spelling = &observation.alleles[table_index];
    if !crate::locus_generation::has_unknown_base(spelling) {
        return None;
    }
    let deletion = observation.flank_deletion_of(table_index);
    let candidates = locus.alleles();
    let mut agreeing = candidates.iter().enumerate().filter(|&(written, bases)| {
        candidates.flank_deletion(written) == deletion
            && crate::locus_generation::agrees_where_known(spelling, bases)
    });
    let (only, _) = agreeing.next()?;
    agreeing.next().is_none().then_some(only)
}

/// **Everything a record needs that the called locus does not already carry**, gathered while
/// the cohort observation is still in hand.
///
/// The four kinds of thing it collects, and where each comes from:
///
/// - **what each sample's reads showed** — `AD` per written allele, and how many of the
///   sample's reads no written allele explains, which is `DP − ΣAD` (spec §7). Read off the
///   merge's per-sample support rows through `remap`, and off what candidate selection set
///   aside;
/// - **the cohort's mapping qualities per written allele** — the same reads `AD` counts, which
///   is why they are summed from the same rows;
/// - **the site quality after the artifact correction**, and the penalties it charged — the
///   low-base-quality one at `low_base_quality_weight` times its tail, zero leaving it off.
///   `LocusInference`'s own quality field is the **uncorrected** baseline and nothing between
///   the worker and this correction may read it as a site quality
///   (`doc/devel/ng/spec/calling_quality.md` §3.5);
/// - **the padding base**, already resolved by [`padding_base_beside`], and the base before a
///   repeat tract's left flank, by [`base_before_left_flank`], for a record widened over it.
///
/// # Panics
///
/// On a covering sample naming a run sample the inference was not called over — the merge and
/// the calling loop are handed the same run sample count, so the two disagreeing is a wiring
/// defect in the driver that built both, which is
/// [`assemble_record`](crate::vcf::assemble::assemble_record)'s reasoning for its own
/// checks and the same choice.
///
/// And on an observation whose windows and covering samples are different lengths, for the same
/// reason: the two are one sequence held twice.
#[must_use]
#[expect(
    clippy::too_many_arguments,
    reason = "the seven things a record is assembled from, plus the run's one setting the artifact \
              correction takes — a struct grouping them would exist for this signature alone"
)]
pub fn evidence_for_output(
    locus: &LocusInference,
    observation: &CohortObservation,
    remap: &AlleleRemap,
    unmatched: &[UnmatchedSupport],
    selection: SelectionVerdict,
    padding_base: Option<PaddingBase>,
    base_before_left_flank: Option<u8>,
    low_base_quality_weight: f64,
) -> LocusEvidenceForOutput {
    let written_alleles = locus.alleles().len();
    let run_sample_count = locus.per_sample.len();
    let mut samples: Vec<SampleEvidenceForOutput> = (0..run_sample_count)
        .map(|_| SampleEvidenceForOutput {
            allele_reads: vec![0; written_alleles],
            reads_no_written_allele_explains: 0,
            // **Absent until a covering sample's own pair is copied in below.** A sample that
            // covered nothing at this locus keeps it, which says the same thing its missing
            // entry in the merge's own list says.
            window_coverage: WindowCoverage::absent(),
            shared_differences: Vec::new(),
        })
        .collect();
    let mut allele_mapq = vec![
        MapqPool {
            reads: 0,
            mapq_sum: 0
        };
        written_alleles
    ];

    // **The merge's two per-sample lists are one sequence held twice**, and this is the only
    // place that indexes the second by the first's index. Both fields are public and every
    // fixture builds them separately, so a locus whose lists came apart would otherwise fail as a
    // bare bounds panic below — blaming the reader for what the builder did, which is exactly
    // what the assertion inside the loop exists to prevent for the other index.
    assert_eq!(
        observation.window_coverage.len(),
        observation.per_sample.len(),
        "the locus at {} carries {} windows and {} covering samples: the two are one sequence \
         held twice, so two lengths mean they were not built together",
        observation.region,
        observation.window_coverage.len(),
        observation.per_sample.len(),
    );

    for (covering, support) in observation.per_sample.iter().enumerate() {
        assert!(
            support.sample < run_sample_count,
            "the merge's entry {covering} at {} names run sample {} and the locus was called \
             over {run_sample_count}: both are the run's sample order, so an index past its end \
             means the two were built over different cohorts",
            observation.region,
            support.sample
        );
        let sample = &mut samples[support.sample];
        // **From sparse to dense, at the same index the support came from.** The merge's windows
        // are one per covering sample and this row set is one per run sample; `covering` is the
        // index into the first and `support.sample` into the second, which is exactly the
        // translation this loop already does for the counts.
        sample.window_coverage = observation.window_coverage[covering];
        // Renumbered as the written table numbers its alleles; an allele selection dropped
        // has nowhere to go.
        for held in &support.shared_differences {
            if let Some(written) = remap.candidate_for(held.allele) {
                sample.shared_differences.push(
                    crate::cohort_observation::AlleleSharedDifferences {
                        allele: usize::from(written.get()),
                        positions: held.positions.clone(),
                        pair_masks: held.pair_masks.clone(),
                    },
                );
            }
        }
        // Reads of a dropped spelling with unknown bases that `AD` counts for the written allele
        // they agree with; taken out of the leftover below, which counted them as dropped.
        let mut reads_of_known_spellings = 0_u32;
        for row in &support.supported {
            // **The merge's allele index is not the record's.** A row whose allele candidate
            // selection dropped has no slot to be counted in, and its reads reach `DP` through
            // the leftover below rather than through any `AD` — **unless its spelling holds an
            // unknown base** (a flank-window base read below Phred 20) and agrees with exactly
            // one written allele wherever its bases are known: those reads are that allele's.
            let written = match remap.candidate_for(row.allele) {
                Some(written) => usize::from(written.get()),
                None => match the_one_written_allele_it_agrees_with(locus, observation, row.allele)
                {
                    Some(written) => {
                        reads_of_known_spellings =
                            reads_of_known_spellings.saturating_add(row.support.num_reads);
                        written
                    }
                    None => continue,
                },
            };
            sample.allele_reads[written] =
                sample.allele_reads[written].saturating_add(row.support.num_reads);
            allele_mapq[written].reads += u64::from(row.support.num_reads);
            allele_mapq[written].mapq_sum += u64::from(row.support.mapq_sum);
        }
        // **Three kinds of read no written allele explains, and they are disjoint by
        // construction.** The leftover counts this sample's reads on sequences selection
        // dropped — a scan of the same support rows, asked by the step that dropped them. A
        // partial observation never reached the allele table at all: it says the sample carries
        // *at least* this much and is scored on its own axis. And a read removed as evidence —
        // named at some of this sample's records inside the locus and not at all of them —
        // reaches no `supported` row either, which is why the merge calls it lost depth and
        // counts it rather than leaving it to be inferred from an absence.
        //
        // **⚑ The third is a reading of spec §7, taken 2026-09-01, and the owner may overturn
        // it.** `DP` is *"every read observation the sample had at the locus, whether or not a
        // written allele explains them"*, and these reads were observed there: leaving them out
        // makes `DP` understate the depth at exactly the loci that span several of a sample's
        // records. `SampleEvidenceForOutput`'s own doc names two of the three, written before
        // this seam existed and calling its own shape provisional; `UnmatchedSupport`'s doc
        // excludes them from the *leftover* for a different reason — they carry no quality sum
        // and a read likelihood needs one — which settles the likelihood and not the file.
        // Disjointness is what makes adding them safe: the leftover is computed from
        // `supported`, and nothing these reads showed reaches it.
        let dropped = unmatched
            .get(covering)
            .map_or(0, |leftover| leftover.num_reads)
            .saturating_sub(reads_of_known_spellings);
        let partial = support.partials.iter().fold(0_u32, |total, partial| {
            total.saturating_add(partial.num_reads)
        });
        let partial = partial.saturating_add(support.reads_removed_as_evidence);
        // **Added into the row rather than assigned over it**, so this count accumulates the
        // way `allele_reads` above does. The merge holds one entry per covering sample, so
        // nothing reaches a row twice; an assignment would nonetheless keep only the last of
        // two, which is a different answer from the one the alleles beside it would give.
        sample.reads_no_written_allele_explains = sample
            .reads_no_written_allele_explains
            .saturating_add(dropped.saturating_add(partial));
    }

    let (corrected_site_quality, artifact_penalties) = match locus.artifact_test_counts() {
        Some(counts) => {
            let low_base_quality_weight = if low_base_quality_spares_this_locus(
                low_base_quality_for_snps_only_from_environment(),
                alleles_the_record_writes(locus.alleles().iter(), &locus.per_sample).into_iter(),
            ) {
                0.0
            } else {
                low_base_quality_weight
            };
            let (quality, penalties) = correct_site_quality(
                locus.uncorrected_site_quality(),
                &counts,
                low_base_quality_weight,
            );
            crate::calling::quality::artifact_correction::dump_artifact_odds(
                observation.region.contig.get() as usize,
                observation.region.start.get(),
                locus.uncorrected_site_quality(),
                &counts,
                low_base_quality_weight,
                quality,
            );
            (quality, Some(penalties))
        }
        // **A locus that gave the two tests nothing to weigh keeps its baseline**, and the
        // record says the tests did not run rather than writing two zeroed penalties, which a
        // reader could not tell from two tests that charged nothing.
        None => (locus.uncorrected_site_quality(), None),
    };

    LocusEvidenceForOutput {
        samples,
        allele_mapq,
        padding_base,
        base_before_left_flank,
        corrected_site_quality,
        artifact_penalties,
        // **Read off the called locus's own candidate table**, which is where selection
        // stamped the kind: a repeat tract's table is `LocusKind::Ssr` and carries the motif,
        // and everything the record says about the repeat — the `STR` flag, `RU`, `PERIOD`
        // and each called allele's `REPCN` — is written from that one motif.
        //
        // **An STR bundle's record is a repeat-tract record too** (`str_bundle_loci.md` §7.5): its
        // annotation carries the runs' motifs here, and the record's assembly adds each allele's
        // run counts, read off the alleles it keeps.
        repeat_tract: match locus.alleles().kind() {
            LocusKind::Ssr(detail) => Some(TractAnnotation::new(detail.motif)),
            LocusKind::SsrBundle(detail) => Some(
                TractAnnotation::bundle(
                    detail.runs.iter().map(|run| run.motif()).collect(),
                    Vec::new(),
                )
                .with_flank_reads(
                    crate::calling::allele_candidates::flank_reads_by_sample(observation, detail),
                ),
            ),
            LocusKind::Generic => None,
        },
        filter: filter_for(locus, selection),
    }
}

/// **The one verdict this record is written on**, from the loop's answer and selection's.
///
/// # A loop that did not settle outranks everything selection could say
///
/// Not a preference: [`assemble_record`](crate::vcf::assemble::assemble_record) asserts that
/// the filter is `EMNoConv` exactly when the loop failed to converge, so the two cannot be
/// reported together and the loop's answer is the one the file has to carry. A tract that was
/// truncated *and* did not converge says `EMNoConv`, and the truncation is visible in the record
/// anyway — the alternatives it kept are the alternatives it kept.
///
/// # The tract verdict is a tract's, and one more ng never mints
///
/// `tooManyAlleles` comes from repeat-tract selection
/// (`doc/devel/ng/spec/candidate_alleles_ssr.md` §6). **Production's `lowDepth` is not
/// ported**: production refuses a tract whose *cohort-summed* depth is under ten, and ng does
/// not port that gate — depth is asked once, upstream, per sample, by the merge's keep rule,
/// and there is no depth verdict on this path (§6). Its header line was removed on 2026-11-28.
///
/// # A truncated SNP/indel locus is not filtered, and that is unchanged
///
/// The ordinary path's cap cuts the lowest-ranked alternatives and calls the locus over the
/// rest; `tooManyAlleles` is spec §8's *tract* filter and stays one. What changed here is only
/// that a tract's truncation now reaches the column.
fn filter_for(locus: &LocusInference, selection: SelectionVerdict) -> FilterVerdict {
    if !locus.converged {
        return FilterVerdict::EmDidNotConverge;
    }
    match locus.alleles().kind() {
        LocusKind::Generic => FilterVerdict::Pass,
        // An STR bundle's selection gives the segment's verdicts (`str_bundle_loci.md` §7.2),
        // and they reach the column the same way.
        LocusKind::Ssr(_) | LocusKind::SsrBundle(_) => match selection {
            SelectionVerdict::Truncated { .. } => FilterVerdict::TooManyAlleles,
            _ => FilterVerdict::Pass,
        },
    }
}

#[cfg(test)]
mod tests;
