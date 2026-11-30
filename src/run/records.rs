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
use crate::float;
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

/// **The read length the share of a deletion's reads cut short is measured against**
/// ([`deletion_reads_cut_short_share`]): reads that stop inside the stretch past the locus a
/// carrier still matches the reference over are that stretch's length in this many.
///
/// A constant because no read length reaches the merge; 150 is the Illumina length of every
/// benchmark here (GIAB HG002's are 148, tomato's 150 to 151). **Shorter reads make the share
/// larger than this assumes**, so at 100-base reads the test keeps a spelling on less evidence
/// than it should; longer reads make it smaller, so the test re-reads more than it needs to.
/// Measured on HG002 with 100 here against its 148-base reads: no site turned wrong, and half of
/// the sites fix 2 turns right were re-read again.
pub const READ_LENGTH_FOR_THE_CUT_SHORT_SHARE: usize = 150;

/// **How far past the stretch a carrier's read can still run and be laid straight**, in bases,
/// before counting one more for every base the deletion removes: the aligner clips a few
/// mismatching bases rather than open a gap, and a longer gap costs more, so it takes a longer
/// run of matches past the stretch to pay for it. Without the per-base part three long
/// deletions on HG002 (18 to 24 bases) kept their cut-short spellings at 50×.
pub const CUT_SHORT_REACH_PAST_THE_STRETCH: usize = 5;

/// **How unlikely the spelling's reads must be if they were all the deletion cut short** — the
/// upper tail of a binomial over the two alleles' complete reads, at the share
/// [`deletion_reads_cut_short_share`] expects.
pub const CUT_SHORT_SIGNIFICANCE: f64 = 0.01;

/// **How many times the expected share of cut-short reads the spelling must reach**, besides
/// being significant. A cohort of thousands makes any excess over the modelled share
/// significant, and the model is an approximation; twice the share is a margin the
/// approximation cannot cover. No HG002 or stuttering-benchmark decision depends on it; on 63
/// tomato accessions one does, SL4.0ch02:39,723,766, where 18 reads against 29 pass the binomial
/// but about 10 of the 47 are expected cut short (4 genotypes change).
pub const CUT_SHORT_MIN_SHARE_MULTIPLE: f64 = 2.0;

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
/// insertion to take out, the reads decide: half as many as `A`'s, and more than `A`'s carriers
/// cut short could account for ([`too_many_to_be_the_deletion_cut_short`]).
///
/// `S`'s entry in the allele table is kept with no complete reads behind it, which candidate
/// selection's admission rule then declines. A locus where nothing qualifies is left untouched,
/// which is every locus whose alleles are all one length and every locus the reference before or
/// after cannot be read for.
///
/// # Errors
///
/// Whatever the reference fetch refuses, other than running past the contig's end.
pub fn reread_spellings_cut_short<R>(
    reference: &R,
    observation: &mut CohortObservation,
    scratch: &mut ReferenceBesideScratch,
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
    // A deletion's carriers can be cut short anywhere along the stretch past the locus they
    // still match the reference over, which can be as long as a read: measuring it needs the
    // reference that far, and only where some allele is a deletion.
    let flank = if observation
        .alleles
        .iter()
        .any(|allele| allele.len() < reference_len)
    {
        flank + READ_LENGTH_FOR_THE_CUT_SHORT_SHARE
    } else {
        flank
    };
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
            if allele.len().abs_diff(bases.len()) < 2 {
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
            // see [`is_the_longer_allele_without_its_insertion`]. Against a deletion, which has
            // no insertion to take out, the reads alone decide: its carriers cut short are those
            // whose read stopped along the stretch past the locus they still match the
            // reference over, and a substitution with more reads than that stretch explains is a
            // haplotype (GIAB HG002 chr10:28,797,709, a `G>A` joining a flank to an `A` run, 7
            // reads against the deletion's 9 beside a 9-base stretch) — while beside a long
            // repeat a third to a half of the carriers stop inside it (chr1:239,974,936 at 30x,
            // 10 against 14 beside 10 and 22 bases), and that is the deletion.
            let haplotype_of_its_own = |border| {
                let enough_reads =
                    complete_reads[spelling].saturating_mul(2) >= complete_reads[longer];
                if allele.len() < bases.len() {
                    let share = deletion_reads_cut_short_share(
                        &scratch.before,
                        &scratch.after,
                        allele,
                        bases,
                    );
                    return enough_reads
                        && too_many_to_be_the_deletion_cut_short(
                            complete_reads[spelling],
                            complete_reads[longer],
                            share,
                        );
                }
                is_the_longer_allele_without_its_insertion(
                    bases,
                    &observation.alleles[0],
                    allele,
                    border,
                ) && enough_reads
            };
            if carrier_sequence_starts_with(allele, &scratch.after, bases)
                && !haplotype_of_its_own(LocusBorder::Right)
            {
                cut_short[spelling] = Some(LocusBorder::Right);
                break;
            }
            if carrier_sequence_ends_with(&scratch.before, allele, bases)
                && !haplotype_of_its_own(LocusBorder::Left)
            {
                cut_short[spelling] = Some(LocusBorder::Left);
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
    for sample in &mut observation.per_sample {
        let mut moved = false;
        sample.supported.retain(|row| {
            let Some(border) = cut_short[row.allele] else {
                return true;
            };
            sample.partials.push(PartialObservation {
                held_flank: None,
                witnessed_in_locus: whole_locus.clone(),
                read_group: row.read_group,
                bases: observation.alleles[row.allele].clone(),
                num_reads: row.support.num_reads,
                q_sum: row.support.q_sum,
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

/// **The share of a deletion's complete-or-cut-short reads expected to be cut short** and so to
/// spell `spelling`: the deletion `deletion` followed by the reference past the locus (right
/// border), or preceded by the reference before it (left border), on whichever borders that
/// holds — reads cut short at either spell the same bases, so the two shares add.
///
/// A carrier's read laid straight across the reference keeps matching it past the locus while
/// the reference matches itself shifted by the length the deletion removes: the stretch is a run
/// or repeat the deletion slides along. A read that stops inside that stretch, or a few bases
/// past it ([`CUT_SHORT_REACH_PAST_THE_STRETCH`], one more per deleted base), gives the aligner
/// no reason to open a gap; every read that covers the spelling and runs on further is aligned
/// with the gap. So the share is that reach over the number of places a read of
/// [`READ_LENGTH_FOR_THE_CUT_SHORT_SHARE`] can end and still cover the spelling, capped at one.
#[must_use]
pub fn deletion_reads_cut_short_share(
    before: &[u8],
    after: &[u8],
    deletion: &[u8],
    spelling: &[u8],
) -> f64 {
    let shift = spelling.len() - deletion.len();
    let reach = |stretch: usize| (stretch + CUT_SHORT_REACH_PAST_THE_STRETCH + shift) as f64;
    let ends = (READ_LENGTH_FOR_THE_CUT_SHORT_SHARE + 1)
        .saturating_sub(spelling.len())
        .max(1) as f64;
    let mut share = 0.0;
    if carrier_sequence_starts_with(deletion, after, spelling) {
        let stretch = after
            .iter()
            .zip(after.iter().skip(shift))
            .take_while(|(base, shifted)| base == shifted)
            .count();
        share += reach(stretch) / ends;
    }
    if carrier_sequence_ends_with(before, deletion, spelling) {
        let stretch = before
            .iter()
            .rev()
            .zip(before.iter().rev().skip(shift))
            .take_while(|(base, shifted)| base == shifted)
            .count();
        share += reach(stretch) / ends;
    }
    share.min(1.0)
}

/// **Whether `spelling_reads` against `deletion_reads` are more than the deletion's carriers cut
/// short could account for**, when a share `share` of them is expected cut short: the spelling's
/// reads are at least [`CUT_SHORT_MIN_SHARE_MULTIPLE`] times the expected number, and a binomial
/// over all the reads gives that many or more a chance below [`CUT_SHORT_SIGNIFICANCE`].
///
/// **The test carries the small counts itself.** One sample read three to six times holding two
/// cut-short reads against two or four complete ones is likely enough at any share (2 of 4 has a
/// chance above 1 in 100 once the share passes 5%), and is re-read; the floor of six complete
/// deletion reads this replaced (f1843cba) was a stand-in for that.
#[must_use]
pub fn too_many_to_be_the_deletion_cut_short(
    spelling_reads: u64,
    deletion_reads: u64,
    share: f64,
) -> bool {
    let reads = spelling_reads + deletion_reads;
    #[allow(clippy::cast_precision_loss)]
    let expected = share * reads as f64;
    #[allow(clippy::cast_precision_loss)]
    let above_the_margin = spelling_reads as f64 >= CUT_SHORT_MIN_SHARE_MULTIPLE * expected;
    above_the_margin && binomial_upper_tail(reads, spelling_reads, share) < CUT_SHORT_SIGNIFICANCE
}

/// P(X ≥ `at_least`) for X binomial over `trials` with success chance `chance`, summed in log
/// space so thousands of samples' reads do not underflow.
fn binomial_upper_tail(trials: u64, at_least: u64, chance: f64) -> f64 {
    if at_least == 0 || chance >= 1.0 {
        return 1.0;
    }
    if chance <= 0.0 {
        return 0.0;
    }
    let (ln_chance, ln_miss) = (float::ln(chance), float::ln_1p(-chance));
    #[allow(clippy::cast_precision_loss)]
    let ln_term =
        |k: u64, ln_choose: f64| ln_choose + k as f64 * ln_chance + (trials - k) as f64 * ln_miss;
    let mut ln_choose = 0.0_f64;
    let mut tail = 0.0;
    for k in 0..=trials {
        if k > 0 {
            #[allow(clippy::cast_precision_loss)]
            {
                ln_choose += float::ln((trials - k + 1) as f64) - float::ln(k as f64);
            }
        }
        if k >= at_least {
            tail += float::exp(ln_term(k, ln_choose));
        }
    }
    tail.min(1.0)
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
        for row in &support.supported {
            // **The merge's allele index is not the record's.** A row whose allele candidate
            // selection dropped has no slot to be counted in, and its reads reach `DP` through
            // the leftover below rather than through any `AD`.
            let Some(written) = remap.candidate_for(row.allele) else {
                continue;
            };
            let written = usize::from(written.get());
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
            .map_or(0, |leftover| leftover.num_reads);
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
            let (quality, penalties) = correct_site_quality(
                locus.uncorrected_site_quality(),
                &counts,
                low_base_quality_weight,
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
            LocusKind::SsrBundle(detail) => Some(TractAnnotation::bundle(
                detail.runs.iter().map(|run| run.motif()).collect(),
                Vec::new(),
            )),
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
