//! Gathering a sample's segment summary from the loci of its walk.

use super::encoding::{EncodedBlocks, encode_head_and_tail};
use super::{AlleleReads, BlockPlace, ShownAllele, SummaryBlock};
use crate::locus_generation::{LocusKind, LocusSummary, ReadWitness, SampleLocusObservations};
use crate::types::SummedLogError;
use crate::window_coverage::depth::{EvidenceForOneRecord, for_each_reported_depth};
use crate::window_coverage::{self, WindowCoverageAccumulator, WindowCoverageConfig};

/// `ln 2` in [`SummedLogError`]'s steps: what each read showing the reference costs a heterozygote.
pub(super) const LN_2_STEPS: i64 = 2_839;

/// `ln(3/2)` in [`SummedLogError`]'s steps: half of a heterozygote's reads show its second allele,
/// and a third of misreads show any one wrong base.
pub(super) const LN_3_HALVES_STEPS: i64 = 1_661;

/// **A sample's segment summary, being gathered from the loci of its walk** in genome order.
///
/// **What it holds is small and does not grow with depth**: the open block, uncompressed; the
/// coverage model's accumulator, which is one window of positions and an 80 kB grid; and the blocks
/// behind it, compressed.
#[derive(Debug)]
pub struct SegmentSummaryGatherer {
    /// The coverage model's own accumulator, so that the depth and GC it is fitted from are the
    /// ones a calling run measures.
    coverage: WindowCoverageAccumulator,
    /// The block the walk is in; `None` before the first covered position.
    open: Option<SummaryBlock>,
    /// The blocks behind it.
    closed: EncodedBlocks,
}

impl Default for SegmentSummaryGatherer {
    fn default() -> Self {
        Self::new()
    }
}

impl SegmentSummaryGatherer {
    /// A gatherer that has seen nothing.
    #[must_use]
    pub fn new() -> Self {
        Self {
            coverage: WindowCoverageAccumulator::new(WindowCoverageConfig {
                window_bp: window_coverage::WINDOW_BP,
                gc_bins: window_coverage::GC_BINS,
                depth_bins: window_coverage::DEPTH_BINS,
                depth_range_in_medians: window_coverage::DEPTH_RANGE_IN_MEDIANS,
                min_window_positions: window_coverage::MIN_WINDOW_POSITIONS,
            }),
            open: None,
            closed: EncodedBlocks::default(),
        }
    }

    /// **Count one locus of the walk**: its depth, at the positions and by the rule of
    /// [`for_each_reported_depth`], and, on ordinary ground, its reads by allele where a
    /// heterozygote explains them better than misreads.
    ///
    /// # Panics
    ///
    /// When the loci do not come in genome order, or a locus does not carry the reference bases of
    /// its own region: both are the walk's guarantees.
    pub fn offer(&mut self, locus: &SampleLocusObservations) {
        let summary = LocusSummary::of(locus);
        let first = summary.start_position().position.get();
        let mut covered_at_the_first_base = false;
        let Ok(()) = for_each_reported_depth(
            summary,
            EvidenceForOneRecord::InHand(locus),
            |_| -> Result<_, std::convert::Infallible> {
                unreachable!("the locus is in hand, so nothing has to be built")
            },
            |at, depth| {
                let base = usize::try_from(at.position.get() - first)
                    .ok()
                    .and_then(|offset| locus.reference_bases.get(offset))
                    .copied()
                    .expect("a locus carries the reference bases of its region");
                self.coverage.observe(at.contig, at.position, base, depth);
                // The accumulator's own rule for a covered position.
                if depth > 0 && !base.eq_ignore_ascii_case(&b'N') {
                    covered_at_the_first_base |= at.position.get() == first;
                    self.block_at(BlockPlace::holding(at.contig, at.position))
                        .cover(at.position, depth);
                }
            },
        );
        // The windows go to the histogram inside the accumulator; nothing here reads them one by
        // one.
        while self.coverage.pop_ready().is_some() {}

        if covered_at_the_first_base
            && matches!(locus.kind, LocusKind::Generic)
            && !(locus.region.len() == 1 && summary.non_reference_reads == 0)
            && let Some(reads) = allele_reads_worth_storing(locus)
            && let Some(open) = self.open.as_mut()
        {
            open.allele_reads.push(reads);
        }
    }

    /// The block at `place`, opened if the walk was in an earlier one, which is then encoded.
    fn block_at(&mut self, place: BlockPlace) -> &mut SummaryBlock {
        let open = self
            .open
            .get_or_insert_with(|| SummaryBlock::empty_at(place));
        if open.place != place {
            self.closed.push(open);
            open.clear_for(place);
        }
        open
    }

    /// **The summary's bytes**, as they go in the psp's trailer after the census.
    #[must_use]
    pub fn finish(mut self) -> Vec<u8> {
        if let Some(open) = &self.open {
            self.closed.push(open);
        }
        let (_windows, histogram) = self.coverage.finish();
        encode_head_and_tail(self.closed, &histogram)
    }
}

/// **The reads of each allele at an ordinary locus's first base**, or `None` where no allele is
/// likelier to be one of a heterozygote's two than to be misreads.
///
/// **The first base alone**, because every base of ordinary ground has a locus of its own: a locus
/// widened by a deletion starts at the base before it, and the deleted bases are other loci. A read
/// that does not cover the first base is not counted here, nor is it in the depth there.
fn allele_reads_worth_storing(locus: &SampleLocusObservations) -> Option<AlleleReads> {
    let mut reads = [0u32; ShownAllele::COUNT];
    let mut log_error_steps = [0i64; ShownAllele::COUNT];
    let first_reference_base = locus.reference_bases.first();
    for observation in &locus.observations {
        let whole = match &observation.read_witness {
            ReadWitness::Complete => true,
            ReadWitness::Partial { positions } => {
                if positions.runs().next().is_none_or(|(start, _)| start > 0) {
                    continue;
                }
                false
            }
        };
        let shown = if observation.bases.first() == first_reference_base {
            // Reads that end inside the locus have not shown whether they carry the deletion.
            if whole && observation.bases.len() != locus.reference_bases.len() {
                ShownAllele::Other
            } else {
                ShownAllele::Reference
            }
        } else {
            match observation.bases.first() {
                Some(b'A') => ShownAllele::A,
                Some(b'C') => ShownAllele::C,
                Some(b'G') => ShownAllele::G,
                Some(b'T') => ShownAllele::T,
                _ => ShownAllele::Other,
            }
        } as usize;
        reads[shown] = reads[shown].saturating_add(observation.num_obs);
        log_error_steps[shown] += observation.q_sum.steps();
    }
    let reference_reads = reads[ShownAllele::Reference as usize];
    ShownAllele::ALL[1..]
        .iter()
        .any(|&allele| {
            a_heterozygote_is_likelier_than_misreads(
                reference_reads,
                reads[allele as usize],
                SummedLogError::from_steps(log_error_steps[allele as usize]),
            )
        })
        .then_some(AlleleReads {
            position: locus.region.start,
            reads,
        })
}

/// **Whether a heterozygote explains the reads of the reference and of one other allele better than
/// a homozygote for the reference whose other reads are all misreads.**
///
/// Under the heterozygote each read shows either allele with probability 1/2. Under the homozygote
/// a read shows this one wrong base with a third of its own error probability, and the reference
/// with a probability near 1, taken as 1. So, with `summed_log_error` the natural logs of the
/// allele's reads' error probabilities summed, the heterozygote is likelier when
///
/// ```text
/// allele_reads × ln(3/2) − summed_log_error  >  reference_reads × ln 2
/// ```
///
/// No number here was chosen: the depth and the reads' own error probabilities, which the walk has
/// recalibrated on this sample, decide it. In whole steps of the stored error, so every platform
/// gives the same answer.
pub(super) fn a_heterozygote_is_likelier_than_misreads(
    reference_reads: u32,
    allele_reads: u32,
    summed_log_error: SummedLogError,
) -> bool {
    allele_reads > 0
        && i64::from(allele_reads) * LN_3_HALVES_STEPS - summed_log_error.steps()
            > i64::from(reference_reads) * LN_2_STEPS
}
