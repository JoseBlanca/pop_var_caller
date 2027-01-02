//! **What the summaries of a cohort say of one piece of a contig**, gathered into the form the model reads:
//! the sites where some sample is likely to differ from the reference, each sample's reads there,
//! and each sample's depth along the contig.

use std::ops::Range;

use rayon::prelude::*;

use super::cohort::{real, whole};
use super::covered_depth::true_reads_a_base;
use super::depth::OneCopyDepth;
use super::pieces::{Piece, WINDOWS_IN_BLOCK};
use super::read_split::{ReadLikelihoodTable, capped_reads, chance_unseen, odds_against_reference};
use super::{SegmentDetectionError, WINDOW_BP};
use crate::float::{exp_m1, ln, ln_1p};
use crate::segment_summary::{
    AlleleReads, BlockBuffers, BlockPlace, DEPTH_WINDOW_BP, EvidenceAtPosition,
    SegmentSummaryReader, ShownAllele, SummaryBlock,
};
use crate::types::Position;
use crate::window_coverage::MIN_WINDOW_POSITIONS;

const DEPTH_WINDOWS: usize = (WINDOW_BP / DEPTH_WINDOW_BP) as usize;

/// **How often a base is taken to vary between two chromosomes of the population when the sites
/// are chosen**, 1 in 1,000, before the cohort's own number is fitted. It decides which
/// positions are followed one by one in every sample; the others still count, see
/// [`SampleEvidence::unlisted`].
pub(super) const STARTING_DIVERSITY: f64 = 1e-3;
/// **How often two copies of a duplication are taken to differ, a base**, before it is fitted:
/// 1 in 100, the middle of the 0.5 to 2% simulated.
pub(super) const STARTING_COPY_DIVERGENCE: f64 = 0.01;

/// One allele that is not the reference's at one position, followed in every sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct CandidateSite {
    /// 1-based, on the contig.
    pub position: u32,
    /// As [`ShownAllele`] numbers them: a base, 1 to 4, or an insertion or deletion that starts after
    /// this one, 5. Every insertion and deletion at a position counts as one allele: the summary does
    /// not say which.
    pub allele: u8,
}

/// One sample's evidence on one piece of a contig.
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
    /// The positions that are not sites where the reads may well be a heterozygote's, in order.
    pub unlisted: Vec<UnlistedPosition>,
    /// By window: the sum of [`UnlistedPosition::heterozygote_odds`] at the others that are not sites, each
    /// of [`FAINT_ODDS`] at most. Of numbers so small the sum is all that matters.
    pub faint_odds: Vec<f32>,
}

/// A position where one sample shows an allele that is not the reference's, and that is not a site:
/// the cohort as a whole shows too little of it.
///
/// **Each counts whole, also where one read shows several**, unlike the sites
/// (`share_of_own_reads` in [`super::fit`]). At the sites both what a sample shows and what it does not
/// are weighed; here the bases that show nothing are one sum, each at its full price. Were the
/// positions alone given less, a place would speak the more against a second copy the denser its
/// differences: 24 of them in 500 bases, each seen by one read of three and at a tenth of its worth, would
/// count as errors. Nor is a read's word given twice: that one read comes from the other copy is one
/// chance in two, not one in two for each difference on it, so the product is less than it should be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct UnlistedPosition {
    /// 1-based, on the contig.
    pub position: u32,
    /// How many times likelier a heterozygote makes the reads than a reference homozygote does.
    pub heterozygote_odds: f32,
}

/// At odds of 1 or less, the logarithm of 1 + rate × odds is the rate times the odds to within 5 in 100 at
/// a rate of 1 in 10, the most that copies differ.
const FAINT_ODDS: f64 = 1.0;

/// The cohort's evidence on one piece of a contig. Windows are numbered from the piece's first.
#[derive(Debug, Clone, Default)]
pub(super) struct PieceEvidence {
    /// The number of the piece's first window on the contig.
    pub starts_at: usize,
    pub windows: usize,
    /// The windows this piece answers for: the others are there so that the ones at its ends are
    /// judged with what lies around them, and the neighbouring pieces answer for those.
    pub core: Range<usize>,
    pub sites: Vec<CandidateSite>,
    /// Where each window's sites start in `sites`; one more entry than windows.
    pub first_site: Vec<usize>,
    /// By window: how many of its bases can have reads ([`PieceEvidence::measure_reachable`]).
    pub reachable: Vec<f32>,
    pub samples: Vec<SampleEvidence>,
}

/// The share of a window's bases that can have reads where one sample has some, and where its reads
/// would have shown a heterozygote.
#[derive(Debug, Clone, Copy)]
pub(super) struct SeenShare {
    pub covered: f64,
    pub revealed: f64,
}

impl SampleEvidence {
    /// **What the unlisted positions of a window say of heterozygotes at each of these `rates`**: the
    /// logarithm of how much likelier the rate makes their reads than none at all does. What the rate costs
    /// at every base is counted apart, over [`SampleEvidence::revealing_bases`]. `positions` are those of
    /// [`SampleEvidence::unlisted`] in the window.
    pub(super) fn unlisted_show<const RATES: usize>(
        &self,
        window: usize,
        positions: Range<usize>,
        rates: [f64; RATES],
    ) -> [f64; RATES] {
        let faint = f64::from(self.faint_odds[window]);
        rates.map(|rate| {
            rate * faint
                + self.unlisted[positions.clone()]
                    .iter()
                    .map(|one| ln_1p(rate * f64::from(one.heterozygote_odds)))
                    .sum::<f64>()
        })
    }

    /// Whether too few of the window's bases have reads for it to have a depth.
    pub(super) fn is_empty(&self, window: usize) -> bool {
        u32::from(self.covered[window]) < MIN_WINDOW_POSITIONS
    }
}

impl PieceEvidence {
    /// Set `first_site` from the sites.
    pub(super) fn index_sites(&mut self) {
        self.first_site.clear();
        let mut at = 0;
        for window in 0..=self.windows {
            while at < self.sites.len()
                && ((self.sites[at].position - 1) / WINDOW_BP) as usize - self.starts_at
                    <= window.wrapping_sub(1)
                && window > 0
            {
                at += 1;
            }
            self.first_site.push(at);
        }
    }

    /// **Set how many bases of each window can have reads**, from all the samples: those that have some
    /// over the share that would if the reads fell at random. Reads leave bases out by chance where they
    /// are few, and at any depth where they cannot be placed; only the first kind can be seen by
    /// another sample.
    ///
    /// Reads at random leave out e^-r of the bases, for `r` reads a base, and `r` is known from the depth
    /// of the bases that have some ([`true_reads_a_base`]).
    pub(super) fn measure_reachable(&mut self) {
        let samples = &self.samples;
        self.reachable = (0..self.windows)
            .into_par_iter()
            .map(|window| {
                let (mut covered, mut at_random, mut most) = (0u64, 0i64, 0u16);
                for sample in samples {
                    let here = sample.covered[window];
                    if here > 0 {
                        covered += u64::from(here);
                        most = most.max(here);
                        let reads = true_reads_a_base(f64::from(sample.mean_reads[window]));
                        at_random += whole(-exp_m1(-reads));
                    }
                }
                if at_random <= 0 {
                    // No two reads overlap in any sample, which says nothing.
                    return WINDOW_BP as f32;
                }
                (covered as f64 / real(at_random)).clamp(f64::from(most), f64::from(WINDOW_BP))
                    as f32
            })
            .collect();
    }

    /// What `sample` has seen of a window.
    pub(super) fn seen_share(&self, sample: &SampleEvidence, window: usize) -> SeenShare {
        let reachable = f64::from(self.reachable[window]).max(1.0);
        SeenShare {
            covered: (f64::from(sample.covered[window]) / reachable).min(1.0),
            revealed: (f64::from(sample.revealing_bases[window]) / reachable).min(1.0),
        }
    }

    /// Bytes held, for reporting.
    pub(super) fn bytes(&self) -> usize {
        self.sites.len() * (size_of::<CandidateSite>() + 2 * self.samples.len())
            + self.windows * (12 + 18 * self.samples.len())
            + self
                .samples
                .iter()
                .map(|sample| sample.unlisted.len() * size_of::<UnlistedPosition>())
                .sum::<usize>()
    }
}

/// The alleles a site can have besides the reference.
const OTHER_ALLELES: u32 = ShownAllele::COUNT as u32 - 1;

/// One stored position of one sample: an allele with reads that is not the reference's.
#[derive(Debug, Clone, Copy)]
struct Shown {
    /// Offset in the block times [`OTHER_ALLELES`], plus the allele less 1.
    key: u32,
    reads: [u8; 2],
}

/// One sample's reading of a block, reused from block to block and from sample to sample.
#[derive(Debug, Default)]
struct BlockReading {
    block: SummaryBlock,
    shown: Vec<Shown>,
    buffers: BlockBuffers,
}

/// **How many samples' blocks are decoded at once.** At 3 reads a position one takes a megabyte and a half,
/// 4 GB in 2,500 samples. A cohort of more decodes each block twice: to choose the sites, which takes what
/// all the samples show, and to read each sample at them.
const SAMPLES_AT_A_TIME: usize = 128;

/// The share of G and C among each window's bases; `bases` starts where a window does.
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

/// **Choose the block's sites**: the alleles more likely to vary in this cohort than not, at a prior
/// of [`STARTING_DIVERSITY`]. `shown` is what all the `samples` show, in any order.
fn choose_sites(
    shown: &mut [Shown],
    samples: usize,
    likelihoods: &ReadLikelihoodTable,
    shares: &[f64],
    first_position: u32,
    into: &mut Vec<CandidateSite>,
) {
    shown.par_sort_unstable_by_key(|it| (it.key, it.reads));
    let samples = samples as f64;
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
            position: first_position + group[0].key / OTHER_ALLELES,
            allele: (group[0].key % OTHER_ALLELES) as u8 + 1,
        })
        .collect();
    into.extend(chosen);
}

/// Read a block of some samples, each into a reading of its own.
fn read_blocks(
    readers: &mut [SegmentSummaryReader],
    readings: &mut [BlockReading],
    place: BlockPlace,
) -> Result<(), SegmentDetectionError> {
    readers
        .par_iter_mut()
        .zip(readings)
        .try_for_each(|(reader, reading)| {
            reader.read_block(place, &mut reading.block, &mut reading.buffers)?;
            read_shown_alleles(reading);
            Ok(())
        })
}

/// One sample's block: its alleles that are not the reference's.
fn read_shown_alleles(reading: &mut BlockReading) {
    reading.shown.clear();
    let first = reading.block.place().first_position();
    for stored in reading.block.allele_reads() {
        reading.shown.extend(shown_at(stored, first));
    }
}

/// The alleles with reads at one stored position of the block that starts at `first`, those of
/// insertions and deletions included.
fn shown_at(stored: &AlleleReads, first: Position) -> impl Iterator<Item = Shown> + '_ {
    let reference = f64::from(stored.of(ShownAllele::Reference));
    let offset = (stored.position.get() - first.get()) as u32;
    (1..=OTHER_ALLELES).filter_map(move |allele| {
        let reads = stored.of(ShownAllele::ALL[allele as usize]);
        (reads > 0).then(|| Shown {
            key: offset * OTHER_ALLELES + allele - 1,
            reads: capped_reads(reference, f64::from(reads)),
        })
    })
}

/// Add one block to a sample's evidence: `sites` are the block's, `windows` its windows, numbered
/// from the piece's first, which is `starts_at` on the contig.
#[allow(clippy::too_many_arguments)]
fn add_block(
    sample: &mut SampleEvidence,
    reading: &BlockReading,
    sites: &[CandidateSite],
    windows: Range<usize>,
    starts_at: usize,
    gc: &[f32],
    depth: Option<&OneCopyDepth>,
    likelihoods: &ReadLikelihoodTable,
) {
    let block = &reading.block;
    let first = block.place().first_position().get() as u32;
    for site in sites {
        let reads = match block.evidence_at(Position(u64::from(site.position))) {
            EvidenceAtPosition::NoReads => [0, 0],
            EvidenceAtPosition::Counted(reads) => capped_reads(
                f64::from(reads.of(ShownAllele::Reference)),
                f64::from(reads.of(ShownAllele::ALL[usize::from(site.allele)])),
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
        sample.faint_odds.push(0.0);
    }
    let mut next = 0;
    for shown in &reading.shown {
        let site = CandidateSite {
            position: first + shown.key / OTHER_ALLELES,
            allele: (shown.key % OTHER_ALLELES) as u8 + 1,
        };
        while next < sites.len() && sites[next] < site {
            next += 1;
        }
        if sites.get(next) == Some(&site) {
            continue;
        }
        let [het, _] = odds_against_reference(likelihoods.of(shown.reads));
        let window = ((site.position - 1) / WINDOW_BP) as usize - starts_at;
        if het <= FAINT_ODDS {
            sample.faint_odds[window] += het as f32;
        } else {
            sample.unlisted.push(UnlistedPosition {
                position: site.position,
                heterozygote_odds: het as f32,
            });
        }
    }
}

/// **Read one piece of a contig from every summary**, a megabase and [`SAMPLES_AT_A_TIME`] at a time.
/// `bases` are the piece's.
pub(super) fn read_piece(
    readers: &mut [SegmentSummaryReader],
    piece: &Piece,
    bases: &[u8],
    depths: &[Option<OneCopyDepth>],
    likelihoods: &ReadLikelihoodTable,
) -> Result<PieceEvidence, SegmentDetectionError> {
    read_piece_by(
        SAMPLES_AT_A_TIME,
        readers,
        piece,
        bases,
        depths,
        likelihoods,
    )
}

/// [`read_piece`], with the blocks of no more than `at_a_time` samples decoded at once.
pub(super) fn read_piece_by(
    at_a_time: usize,
    readers: &mut [SegmentSummaryReader],
    piece: &Piece,
    bases: &[u8],
    depths: &[Option<OneCopyDepth>],
    likelihoods: &ReadLikelihoodTable,
) -> Result<PieceEvidence, SegmentDetectionError> {
    let gc = gc_by_window(bases);
    let shares = trial_shares(readers.len());
    let starts_at = piece.first_window();
    let mut evidence = PieceEvidence {
        starts_at,
        windows: gc.len(),
        core: piece.core_windows(gc.len()),
        samples: vec![SampleEvidence::default(); readers.len()],
        ..PieceEvidence::default()
    };
    let mut readings: Vec<BlockReading> = Vec::new();
    readings.resize_with(readers.len().min(at_a_time), BlockReading::default);
    let in_one_go = readers.len() <= at_a_time;
    let mut shown: Vec<Shown> = Vec::new();
    for (at, number) in piece.blocks.clone().enumerate() {
        let place = BlockPlace {
            contig: piece.contig,
            number,
        };
        shown.clear();
        for some in readers.chunks_mut(at_a_time) {
            let readings = &mut readings[..some.len()];
            read_blocks(some, readings, place)?;
            shown.extend(readings.iter().flat_map(|reading| &reading.shown));
        }
        let before = evidence.sites.len();
        choose_sites(
            &mut shown,
            readers.len(),
            likelihoods,
            &shares,
            place.first_position().get() as u32,
            &mut evidence.sites,
        );
        let sites = &evidence.sites[before..];
        let first = at * WINDOWS_IN_BLOCK;
        let windows = first..(first + WINDOWS_IN_BLOCK).min(gc.len());
        for ((some, samples), depths) in readers
            .chunks_mut(at_a_time)
            .zip(evidence.samples.chunks_mut(at_a_time))
            .zip(depths.chunks(at_a_time))
        {
            let readings = &mut readings[..some.len()];
            if !in_one_go {
                read_blocks(some, readings, place)?;
            }
            samples.par_iter_mut().zip(&*readings).zip(depths).for_each(
                |((sample, reading), depth)| {
                    add_block(
                        sample,
                        reading,
                        sites,
                        windows.clone(),
                        starts_at,
                        &gc,
                        depth.as_ref(),
                        likelihoods,
                    );
                },
            );
        }
    }
    evidence.index_sites();
    evidence.measure_reachable();
    Ok(evidence)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **An unlisted position is worth ln(1 + rate × odds) at whatever rate the round has**, a tenth of
    /// what it was given: its worth at 1 in 100, times the rate over 1 in 100, was 68 here.
    #[test]
    fn an_unlisted_position_is_judged_at_the_rate_of_the_round() {
        let sample = SampleEvidence {
            unlisted: vec![UnlistedPosition {
                position: 40,
                heterozygote_odds: 1e6,
            }],
            faint_odds: vec![0.5],
            ..SampleEvidence::default()
        };
        let [few, many] = sample.unlisted_show(0, 0..1, [1e-5, 0.074]);
        assert!((few - ln(11.0)).abs() < 1e-4, "{few:?}");
        assert!((many - (11.21 + 0.037)).abs() < 0.01, "{many:?}");
    }

    /// **An insertion or deletion is a site like a base is**: two copies that differ only by them
    /// were invisible, and gave false heterozygotes at every one.
    #[test]
    fn a_site_is_chosen_for_an_indel_and_for_each_base_beside_it() {
        let first = Position(1_000_001);
        let stored = [
            AlleleReads::for_tests(Position(1_000_001), [5, 0, 0, 0, 0, 6]),
            AlleleReads::for_tests(Position(1_000_750), [4, 0, 0, 5, 0, 5]),
        ];
        let mut shown: Vec<Shown> = (0..4)
            .flat_map(|_| stored.iter().flat_map(|it| shown_at(it, first)))
            .collect();
        let mut sites = Vec::new();
        choose_sites(
            &mut shown,
            4,
            &ReadLikelihoodTable::new(),
            &trial_shares(4),
            1_000_001,
            &mut sites,
        );
        let indel = ShownAllele::Other as u8;
        let found: Vec<(u32, u8)> = sites.iter().map(|it| (it.position, it.allele)).collect();
        assert_eq!(
            found,
            [
                (1_000_001, indel),
                (1_000_750, ShownAllele::G as u8),
                (1_000_750, indel)
            ]
        );
    }

    /// **Soft-masked bases count as their letters**, and unknown ones for nothing.
    #[test]
    fn soft_masked_bases_count_in_the_gc_content() {
        let mut bases = b"GgCcAaTt".repeat(50);
        bases.extend(b"gcgcatgcNN".repeat(10));
        // 200 of 400, then 60 of 80.
        assert_eq!(gc_by_window(&bases), [260.0 / 480.0]);
    }

    /// The sites chosen where one of `samples` shows these reads, and the others the reference.
    fn sites_for_one(samples: usize, reads: [u8; 2]) -> usize {
        let mut shown = vec![Shown { key: 40, reads }];
        let mut sites = Vec::new();
        choose_sites(
            &mut shown,
            samples,
            &ReadLikelihoodTable::new(),
            &trial_shares(samples),
            1,
            &mut sites,
        );
        sites.len()
    }

    /// **A site has to be likelier than not at 1 base in 1,000**: 4 reads of 16 in one sample of 10 are not
    /// enough, and 6 of 18 are. Among 5,000 samples those 6 are not either: one that is the only one to
    /// have an allele has it with a chance of 1 in 5,000.
    #[test]
    fn a_site_is_chosen_where_the_whole_cohort_makes_it_likely() {
        assert_eq!(sites_for_one(10, [12, 4]), 0);
        assert_eq!(sites_for_one(10, [12, 6]), 1);
        assert_eq!(sites_for_one(5_000, [12, 6]), 0);
    }
}
