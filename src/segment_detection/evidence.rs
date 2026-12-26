//! **What the summaries of a cohort say of one contig**, gathered into the form the model reads:
//! the sites where some sample is likely to differ from the reference, each sample's reads there,
//! and each sample's depth along the contig.

use rayon::prelude::*;

use super::depth::OneCopyDepth;
use super::read_split::{ReadLikelihoodTable, capped_reads, chance_unseen, odds_against_reference};
use super::{SegmentDetectionError, WINDOW_BP};
use crate::float::{ln, ln_1p};
use crate::segment_summary::{
    BLOCK_BP, BlockPlace, DEPTH_WINDOW_BP, EvidenceAtPosition, SegmentSummaryReader, ShownAllele,
    SummaryBlock,
};
use crate::types::{ContigId, Position};
use crate::window_coverage::MIN_WINDOW_POSITIONS;

const _: () = assert!(BLOCK_BP.is_multiple_of(WINDOW_BP));
const DEPTH_WINDOWS: usize = (WINDOW_BP / DEPTH_WINDOW_BP) as usize;

/// **How often a base is taken to vary between two chromosomes of the population when the sites
/// are chosen**, 1 in 1,000, before the cohort's own number is fitted. It decides which
/// positions are followed one by one in every sample; the others still count, see
/// [`SampleEvidence::unlisted_for_diverged`].
pub(super) const STARTING_DIVERSITY: f64 = 1e-3;
/// **How often two copies of a duplication are taken to differ, a base**, before it is fitted:
/// 1 in 100, the middle of the 0.5 to 2% simulated.
pub(super) const STARTING_COPY_DIVERGENCE: f64 = 0.01;

/// One base that is not the reference's at one position, followed in every sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct CandidateSite {
    /// 1-based, on the contig.
    pub position: u32,
    /// As [`ShownAllele`] numbers the bases, 1 to 4.
    pub base: u8,
}

/// One sample's evidence on one contig.
#[derive(Debug, Clone, Default)]
pub(super) struct SampleEvidence {
    /// Reads of the reference and of the site's base, a pair for each site.
    pub reads: Vec<[u8; 2]>,
    /// Depth over what one copy gives at the window's GC content, by window; NaN where the sample
    /// has too few covered bases or no fitted depth.
    pub relative_depth: Vec<f32>,
    /// Bases with a read, by window.
    pub covered: Vec<u16>,
    /// Reads at a covered base, by window.
    pub mean_reads: Vec<f32>,
    /// **How many of the window's bases would have shown a heterozygote**: the covered ones, each
    /// counted by the chance that its reads give one away.
    pub revealing_bases: Vec<f32>,
    /// The logarithm of how much likelier the reads at the positions that are not sites become
    /// when one base in 100 is a heterozygote ([`STARTING_COPY_DIVERGENCE`]).
    pub unlisted_for_diverged: Vec<f32>,
    /// The same at the rate of new variants in this cohort's size.
    pub unlisted_for_varying: Vec<f32>,
}

/// The cohort's evidence on one contig.
#[derive(Debug, Clone, Default)]
pub(super) struct ContigEvidence {
    pub windows: usize,
    pub sites: Vec<CandidateSite>,
    /// Where each window's sites start in `sites`; one more entry than windows.
    pub first_site: Vec<usize>,
    pub samples: Vec<SampleEvidence>,
}

impl ContigEvidence {
    /// Set `first_site` from the sites.
    pub(super) fn index_sites(&mut self) {
        self.first_site.clear();
        let mut at = 0;
        for window in 0..=self.windows {
            while at < self.sites.len()
                && ((self.sites[at].position - 1) / WINDOW_BP) as usize <= window.wrapping_sub(1)
                && window > 0
            {
                at += 1;
            }
            self.first_site.push(at);
        }
    }

    /// Bytes held, for reporting.
    pub(super) fn bytes(&self) -> usize {
        self.sites.len() * (size_of::<CandidateSite>() + 2 * self.samples.len())
            + self.windows * (8 + 22 * self.samples.len())
    }
}

/// One stored position of one sample: a base with reads that is not the reference's.
#[derive(Debug, Clone, Copy)]
struct ShownBase {
    /// Offset in the block times 4, plus the base less 1.
    key: u32,
    reads: [u8; 2],
}

/// One sample's reading of a block, reused from block to block.
#[derive(Debug, Default)]
struct BlockReading {
    block: SummaryBlock,
    shown: Vec<ShownBase>,
}

/// The share of G and C among the bases of each window of the contig.
#[must_use]
pub(super) fn gc_by_window(bases: &[u8]) -> Vec<f32> {
    bases
        .chunks(WINDOW_BP as usize)
        .map(|window| {
            let count = |letters: &[u8]| window.iter().filter(|b| letters.contains(b)).count();
            let strong = count(b"GCgc");
            let known = strong + count(b"ATat");
            if known == 0 {
                0.5
            } else {
                strong as f32 / known as f32
            }
        })
        .collect()
}

/// The frequencies a site is tried at when the sites are chosen, as the expected share of samples
/// that differ from the reference.
fn trial_shares(samples: usize) -> Vec<f64> {
    let mut shares = Vec::new();
    let mut share = 0.5 / samples as f64;
    while share < 0.9 {
        shares.push(share);
        share *= 2.0;
    }
    shares.push(0.95);
    shares
}

/// **Choose the block's sites**: the bases more likely to vary in this cohort than not, at a prior
/// of [`STARTING_DIVERSITY`].
fn choose_sites(
    readings: &[BlockReading],
    likelihoods: &ReadLikelihoodTable,
    shares: &[f64],
    first_position: u32,
    into: &mut Vec<CandidateSite>,
) {
    let mut shown: Vec<ShownBase> = readings
        .iter()
        .flat_map(|reading| reading.shown.iter().copied())
        .collect();
    shown.par_sort_unstable_by_key(|it| (it.key, it.reads));
    let samples = readings.len() as f64;
    let chosen: Vec<CandidateSite> = shown
        .chunk_by(|a, b| a.key == b.key)
        .filter(|group| {
            let best = shares
                .iter()
                .map(|&share| {
                    let shown: f64 = group
                        .iter()
                        .map(|it| {
                            let [het, hom] = odds_against_reference(likelihoods.of(it.reads));
                            ln(1.0 - share + share * 0.5 * (het + hom))
                        })
                        .sum();
                    shown + (samples - group.len() as f64) * ln(1.0 - share)
                })
                .fold(f64::NEG_INFINITY, f64::max);
            best + ln(STARTING_DIVERSITY) > 0.0
        })
        .map(|group| CandidateSite {
            position: first_position + group[0].key / 4,
            base: (group[0].key % 4) as u8 + 1,
        })
        .collect();
    into.extend(chosen);
}

/// One sample's block: its bases that are not the reference's.
fn read_shown_bases(reading: &mut BlockReading) {
    reading.shown.clear();
    let first = reading.block.place().first_position().get();
    for stored in reading.block.allele_reads() {
        let reference = f64::from(stored.of(ShownAllele::Reference));
        for base in 1..=4u32 {
            let reads = stored.of(ShownAllele::ALL[base as usize]);
            if reads > 0 {
                reading.shown.push(ShownBase {
                    key: (stored.position.get() - first) as u32 * 4 + base - 1,
                    reads: capped_reads(reference, f64::from(reads)),
                });
            }
        }
    }
}

/// Add one block to a sample's evidence: `sites` are the block's.
#[allow(clippy::too_many_arguments)]
fn add_block(
    sample: &mut SampleEvidence,
    reading: &BlockReading,
    sites: &[CandidateSite],
    windows: std::ops::Range<usize>,
    gc: &[f32],
    depth: Option<&OneCopyDepth>,
    likelihoods: &ReadLikelihoodTable,
    chance_of_new_variant: f64,
) {
    let block = &reading.block;
    let first = block.place().first_position().get() as u32;
    for site in sites {
        let reads = match block.evidence_at(Position(u64::from(site.position))) {
            EvidenceAtPosition::NoReads => [0, 0],
            EvidenceAtPosition::Counted(reads) => capped_reads(
                f64::from(reads.of(ShownAllele::Reference)),
                f64::from(reads.of(ShownAllele::ALL[usize::from(site.base)])),
            ),
            EvidenceAtPosition::ReferenceWithExpectedReads(reads) => capped_reads(reads, 0.0),
        };
        sample.reads.push(reads);
    }
    let base_window = windows.start;
    for window in windows.clone() {
        let inside = (window - base_window) * DEPTH_WINDOWS;
        let (mut covered, mut summed, mut revealing) = (0u32, 0u64, 0.0f64);
        for short in inside..inside + DEPTH_WINDOWS {
            let here = block.covered_positions(short);
            if here == 0 {
                continue;
            }
            covered += here;
            summed += u64::from(block.depth_sum(short));
            let reads = f64::from(block.depth_sum(short)) / f64::from(here);
            revealing += f64::from(here) * (1.0 - chance_unseen(reads));
        }
        let mean = if covered == 0 {
            0.0
        } else {
            summed as f64 / f64::from(covered)
        };
        let relative = match depth {
            Some(depth) if covered >= MIN_WINDOW_POSITIONS => {
                depth.relative(f64::from(gc[window]), mean) as f32
            }
            _ => f32::NAN,
        };
        sample.relative_depth.push(relative);
        sample.covered.push(covered as u16);
        sample.mean_reads.push(mean as f32);
        sample.revealing_bases.push(revealing as f32);
        sample.unlisted_for_diverged.push(0.0);
        sample.unlisted_for_varying.push(0.0);
    }
    let mut next = 0;
    for shown in &reading.shown {
        let site = CandidateSite {
            position: first + shown.key / 4,
            base: (shown.key % 4) as u8 + 1,
        };
        while next < sites.len() && sites[next] < site {
            next += 1;
        }
        if sites.get(next) == Some(&site) {
            continue;
        }
        let [het, _] = odds_against_reference(likelihoods.of(shown.reads));
        let window = ((site.position - 1) / WINDOW_BP) as usize;
        sample.unlisted_for_diverged[window] += ln_1p(STARTING_COPY_DIVERGENCE * het) as f32;
        sample.unlisted_for_varying[window] += ln_1p(chance_of_new_variant * het) as f32;
    }
}

/// **Read one contig from every summary**, a megabase at a time: no more than one block a sample
/// is ever decoded.
pub(super) fn read_contig(
    readers: &mut [SegmentSummaryReader],
    contig: ContigId,
    bases: &[u8],
    depths: &[Option<OneCopyDepth>],
    likelihoods: &ReadLikelihoodTable,
) -> Result<ContigEvidence, SegmentDetectionError> {
    let gc = gc_by_window(bases);
    let blocks = (bases.len() as u32).div_ceil(BLOCK_BP);
    let shares = trial_shares(readers.len());
    let chance_of_new_variant = 2.0 * STARTING_DIVERSITY / (readers.len() as f64 + 1.0);
    let mut evidence = ContigEvidence {
        windows: gc.len(),
        samples: vec![SampleEvidence::default(); readers.len()],
        ..ContigEvidence::default()
    };
    let mut readings: Vec<BlockReading> = Vec::new();
    readings.resize_with(readers.len(), BlockReading::default);
    let windows_in_block = (BLOCK_BP / WINDOW_BP) as usize;
    for number in 0..blocks {
        let place = BlockPlace { contig, number };
        readers
            .par_iter_mut()
            .zip(&mut readings)
            .try_for_each(|(reader, reading)| {
                reader.read_block(place, &mut reading.block)?;
                read_shown_bases(reading);
                Ok::<(), SegmentDetectionError>(())
            })?;
        let before = evidence.sites.len();
        choose_sites(
            &readings,
            likelihoods,
            &shares,
            place.first_position().get() as u32,
            &mut evidence.sites,
        );
        let sites = &evidence.sites[before..];
        let first = number as usize * windows_in_block;
        let windows = first..(first + windows_in_block).min(gc.len());
        evidence
            .samples
            .par_iter_mut()
            .zip(&readings)
            .zip(depths)
            .for_each(|((sample, reading), depth)| {
                add_block(
                    sample,
                    reading,
                    sites,
                    windows.clone(),
                    &gc,
                    depth.as_ref(),
                    likelihoods,
                    chance_of_new_variant,
                );
            });
    }
    evidence.index_sites();
    Ok(evidence)
}
