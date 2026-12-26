//! **Finding, for each sample of a cohort, its duplicated and its inbred segments, from the
//! samples' segment summaries alone** (`doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md`
//! §4.1; results in `doc/devel/reports/segment_detection_2026-12-26.md`).
//!
//! *Not used by any command.* It is run by `examples/segment_detection.rs`.
//!
//! **A duplicated segment** is one the sample has in more copies than the reference does. Its reads
//! pile up on the one copy, so depth is higher and the differences between the copies look like
//! heterozygotes. **An inbred segment** is one where the sample's two chromosomes are one ancestral
//! copy, so it has no heterozygotes but false ones.
//!
//! The genome is cut in windows of 500 bases. In each, a sample is in one of a few states: with one
//! copy and inbred, with one copy and not inbred, in a few kilobases of misplaced
//! reads, or duplicated at one of four copy numbers
//! ([`chain`] has them all). What is known of each window comes from three places:
//!
//! - its **depth** ([`depth`]) against what one copy gives;
//! - its **reads of each allele** ([`read_split`]);
//! - **the other samples** ([`cohort`]): each site's allele frequency among those with one copy,
//!   how the copies differ among those that carry the duplication, and where their duplications
//!   start and end.
//!
//! [`fit`] goes round: the sums over samples from every sample's states, then every sample's
//! states from the sums without it. [`evidence`] reads the summaries and picks the sites.
//!
//! **What it depends on**: `segment_summary` for the data, `paralog` for one copy's depth,
//! `float` and `genetics` for the arithmetic. Nothing depends on it.

mod chain;
mod cohort;
mod depth;
mod evidence;
mod fit;
mod read_split;
mod track;

use std::path::Path;

pub use fit::CohortRates;

use crate::calling::local_inbreeding::model::{LEAST_DECIDED_SHARE, MOST_SWITCHES_PER_MB};
use crate::fasta::ChromRefFetchError;
use crate::raw_chrom_reader::RawChromReader;
use crate::segment_summary::{SegmentSummaryError, SegmentSummaryReader};
use crate::types::ContigId;
use chain::{CLUSTERS, DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM, INBRED};
use depth::OneCopyDepth;
use evidence::{ContigEvidence, STARTING_COPY_DIVERGENCE, STARTING_DIVERSITY, read_contig};
use fit::{ContigState, Round, SampleCounts, SampleRates};
use read_split::{COPIES_WHEN_DUPLICATED, ReadLikelihoodTable};

/// The windows the genome is cut in: those one copy's depth is fitted from.
pub const WINDOW_BP: u32 = crate::window_coverage::WINDOW_BP;

/// How many rounds start from depth ([`Round::DepthDecides`]): one to find the first carriers, one
/// for the rest to be judged beside them.
const ROUNDS_ON_DEPTH: usize = 2;
/// How many rounds go all the way to what they find; the ones after go half
/// ([`Round::HalfSteps`]).
const ROUNDS_OF_WHOLE_STEPS: usize = 8;

/// Why no segments were found.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentDetectionError {
    /// A summary cannot be read.
    #[error(transparent)]
    Summary(#[from] SegmentSummaryError),
    /// The reference cannot be read.
    #[error(transparent)]
    Reference(#[from] ChromRefFetchError),
    /// Two psps were made against different references.
    #[error("{sample} and {other} have different contigs; write their psps against one reference")]
    DifferentContigs { sample: String, other: String },
    /// No sample was given.
    #[error("no psp was given")]
    NoSamples,
}

/// **The numbers the detection starts from.** None is fitted to known duplications: each says what
/// is believed before any data is seen, and the fit moves on from it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DetectionSettings {
    /// How often a base differs between two copies: 1 in 100.
    pub copy_divergence_beforehand: f64,
    /// How often a duplication starts, a window: one a megabase.
    pub duplication_start_beforehand: f64,
    /// How long a duplicated segment is, in windows: 10 kb.
    pub duplication_windows_beforehand: f64,
    /// How many samples' worth of evidence the two rates above are, at each window, against the
    /// other samples' own starts and ends there: one.
    pub prior_samples: f64,
    /// How often a carrier's copies are, at a given site, not those the other carriers have, by
    /// recombination or because its duplication is another: 1 in 20.
    pub own_copy_share: f64,
    /// Over how many windows the scatter of mean depth is measured, to know how many windows of
    /// depth count as one: 20, the 10 kb a duplicated segment is long beforehand.
    pub depth_stretch_windows: usize,
    /// Multiplies that number, to see what it does: 1.
    pub depth_correlation_factor: f64,
    /// Rounds of the fit at most.
    pub most_rounds: usize,
    /// Read each contig again in every round instead of holding them all: the memory is one
    /// contig's, the time grows by the reading.
    pub hold_one_contig: bool,
}

impl Default for DetectionSettings {
    fn default() -> Self {
        Self {
            copy_divergence_beforehand: STARTING_COPY_DIVERGENCE,
            duplication_start_beforehand: 5e-4,
            duplication_windows_beforehand: 20.0,
            prior_samples: 1.0,
            own_copy_share: 0.05,
            depth_stretch_windows: 20,
            depth_correlation_factor: 1.0,
            most_rounds: 30,
            hold_one_contig: false,
        }
    }
}

/// One segment, in 1-based positions, both ends inside.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment {
    pub contig: ContigId,
    pub first: u64,
    pub last: u64,
    /// The mean probability of the state over the segment's windows.
    pub probability: f64,
    /// Duplicated segments: the mean copy number (2 is one copy on each chromosome). 2 for others.
    pub copies: f64,
    /// Depth over what one copy gives, the mean over the segment's windows that have one.
    pub relative_depth: f64,
}

/// What was found in one sample.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleSegments {
    pub sample: String,
    pub duplicated: Vec<Segment>,
    /// Inbred genome, across the duplications inside it.
    pub inbred: Vec<Segment>,
    /// The share of the one-copy genome that is inbred, times 0.99, the most a coefficient may be.
    pub inbreeding_coefficient: f64,
    /// How often inbred and non-inbred genome alternate, a megabase.
    pub switches_per_mb: f64,
    /// The share of windows whose inbreeding is decided, with a probability of 0.9 or more.
    pub decided_share: f64,
    /// The false heterozygotes a base of inbred genome.
    pub false_heterozygote_rate: f64,
    /// How many windows of depth counted as one.
    pub windows_per_depth: f64,
    /// Why the sample has no depth to judge by, and so no duplicated segment.
    pub no_depth: Option<String>,
}

impl SampleSegments {
    /// **Whether the inbred segments are to be believed**: the check calling makes of its own
    /// (`local_autozygosity.md` §3.6). An outbred sample's heterozygotes, unevenly spread, look like
    /// short inbred and non-inbred segments in turn.
    #[must_use]
    pub fn inbred_segments_are_trusted(&self) -> bool {
        self.switches_per_mb <= MOST_SWITCHES_PER_MB && self.decided_share >= LEAST_DECIDED_SHARE
    }
}

/// What was found in a cohort.
#[derive(Debug, Clone, PartialEq)]
pub struct CohortSegments {
    /// In the order the summaries were given.
    pub samples: Vec<SampleSegments>,
    pub rates: CohortRates,
    pub rounds: usize,
    /// The largest share of any sample's windows that the last round changed.
    pub last_change: f64,
    pub sites: usize,
    /// The most bytes the evidence and the states took at once.
    pub bytes_held: usize,
}

/// **Find every sample's duplicated and inbred segments.** `progress` is told each round's number,
/// rates and change.
///
/// # Errors
///
/// A summary or the reference cannot be read, or the psps are of different references.
pub fn detect_segments(
    readers: &mut [SegmentSummaryReader],
    reference: &Path,
    settings: &DetectionSettings,
    mut progress: impl FnMut(usize, &CohortRates, f64),
) -> Result<CohortSegments, SegmentDetectionError> {
    let Some(first) = readers.first() else {
        return Err(SegmentDetectionError::NoSamples);
    };
    if let Some(other) = readers
        .iter()
        .find(|reader| reader.contigs() != first.contigs())
    {
        return Err(SegmentDetectionError::DifferentContigs {
            sample: first.sample().to_owned(),
            other: other.sample().to_owned(),
        });
    }
    let mut walked: Vec<ContigId> = readers
        .iter()
        .flat_map(|reader| reader.block_places().map(|place| place.contig))
        .collect();
    walked.sort_unstable();
    walked.dedup();
    let names: Vec<(ContigId, String, u32)> = walked
        .iter()
        .map(|&contig| {
            let identity = &first.contigs()[contig.get() as usize];
            (contig, identity.name.clone(), identity.length as u32)
        })
        .collect();
    let fitted: Vec<Result<OneCopyDepth, String>> = readers
        .iter()
        .map(|reader| {
            OneCopyDepth::fit(reader.coverage_histogram()).map_err(|error| error.to_string())
        })
        .collect();
    let samples: Vec<(String, Option<String>)> = readers
        .iter()
        .zip(&fitted)
        .map(|(reader, depth)| (reader.sample().to_owned(), depth.as_ref().err().cloned()))
        .collect();
    let depths: Vec<Option<OneCopyDepth>> = fitted.into_iter().map(Result::ok).collect();
    let table = ReadLikelihoodTable::new();
    let mut read = |contig: usize| {
        let (id, name, length) = &names[contig];
        let mut fasta = RawChromReader::for_contig(reference, name)?;
        let bases = fasta.fetch(1, *length)?;
        read_contig(readers, *id, bases, &depths, &table)
    };
    let found = Fit {
        samples: &samples,
        depths: &depths,
        table: &table,
        settings,
        contigs: names.iter().map(|(id, _, _)| *id).collect(),
    };
    found.run(&mut read, &mut progress)
}

/// The fit over however many contigs `read` gives.
struct Fit<'a> {
    /// Each sample's name, and why it has no depth.
    samples: &'a [(String, Option<String>)],
    depths: &'a [Option<OneCopyDepth>],
    table: &'a ReadLikelihoodTable,
    settings: &'a DetectionSettings,
    contigs: Vec<ContigId>,
}

impl Fit<'_> {
    fn run(
        &self,
        read: &mut dyn FnMut(usize) -> Result<ContigEvidence, SegmentDetectionError>,
        progress: &mut dyn FnMut(usize, &CohortRates, f64),
    ) -> Result<CohortSegments, SegmentDetectionError> {
        let settings = self.settings;
        let mut cohort = CohortRates {
            diversity: STARTING_DIVERSITY,
            copy_divergence: settings.copy_divergence_beforehand,
            duplication_start: settings.duplication_start_beforehand,
            duplication_windows: settings.duplication_windows_beforehand,
            own_over_shared_depth: f64::INFINITY,
        };
        let mut samples = vec![SampleRates::default(); self.samples.len()];
        let mut states: Vec<Option<ContigState>> = Vec::new();
        states.resize_with(self.contigs.len(), || None);
        let mut held: Vec<Option<ContigEvidence>> = Vec::new();
        held.resize_with(self.contigs.len(), || None);
        let keeps = !settings.hold_one_contig || self.contigs.len() == 1;
        let (mut sites, mut bytes_held) = (0, 0);
        let (mut rounds, mut last_change) = (0, 1.0);
        let mut counts: Vec<Vec<SampleCounts>> = Vec::new();
        while rounds < settings.most_rounds {
            counts.clear();
            let mut parts = Vec::with_capacity(self.contigs.len());
            sites = 0;
            for contig in 0..self.contigs.len() {
                let evidence = match held[contig].take() {
                    Some(evidence) => evidence,
                    None => read(contig)?,
                };
                let state = states[contig].get_or_insert_with(|| {
                    let mut state = ContigState::unknown(&evidence);
                    state.fit_frequencies_alone(&evidence, self.table, &cohort);
                    state
                });
                counts.push(state.round(
                    &evidence,
                    self.table,
                    self.depths,
                    &cohort,
                    &samples,
                    settings,
                    if rounds < ROUNDS_ON_DEPTH {
                        Round::DepthDecides
                    } else if rounds < ROUNDS_OF_WHOLE_STEPS {
                        Round::AllEvidence
                    } else {
                        Round::HalfSteps
                    },
                ));
                parts.push(fit::parts_of(state));
                sites += evidence.sites.len();
                let now = evidence.bytes()
                    + held
                        .iter()
                        .flatten()
                        .map(ContigEvidence::bytes)
                        .sum::<usize>()
                    + states
                        .iter()
                        .flatten()
                        .map(ContigState::bytes)
                        .sum::<usize>();
                bytes_held = bytes_held.max(now);
                if keeps {
                    held[contig] = Some(evidence);
                }
            }
            rounds += 1;
            last_change =
                fit::update_from_parts(&parts, &counts, &mut cohort, &mut samples, settings);
            progress(rounds, &cohort, last_change);
            if rounds > ROUNDS_ON_DEPTH && fit::has_settled(last_change) {
                break;
            }
        }
        let mut found: Vec<SampleSegments> = self
            .samples
            .iter()
            .zip(&samples)
            .map(|((name, no_depth), rates)| SampleSegments {
                sample: name.clone(),
                duplicated: Vec::new(),
                inbred: Vec::new(),
                inbreeding_coefficient: 0.0,
                switches_per_mb: 0.0,
                decided_share: 0.0,
                false_heterozygote_rate: rates.false_heterozygote,
                windows_per_depth: rates.scatter.windows_per_depth,
                no_depth: no_depth.clone(),
            })
            .collect();
        let mut shares = vec![GenomeShares::default(); self.samples.len()];
        for (contig, state) in states.iter().enumerate() {
            let Some(state) = state else { continue };
            let evidence = match held[contig].take() {
                Some(evidence) => evidence,
                None => read(contig)?,
            };
            for (sample, track) in state.tracks.iter().enumerate() {
                add_segments(
                    &mut found[sample],
                    &mut shares[sample],
                    self.contigs[contig],
                    track,
                    &evidence.samples[sample].relative_depth,
                    &evidence.samples[sample].covered,
                );
            }
        }
        for (sample, shares) in shares.iter().enumerate() {
            let crossings: f64 = counts
                .iter()
                .map(|contig| contig[sample].moves.crossings)
                .sum();
            let one = &mut found[sample];
            one.inbreeding_coefficient =
                crate::calling::local_inbreeding::model::AUTOZYGOUS_COEFFICIENT * shares.inbred
                    / shares.one_copy.max(1.0);
            one.switches_per_mb =
                crossings / (shares.windows.max(1.0) * f64::from(WINDOW_BP) / 1e6);
            one.decided_share = shares.decided / shares.windows.max(1.0);
        }
        Ok(CohortSegments {
            samples: found,
            rates: cohort,
            rounds,
            last_change,
            sites,
            bytes_held,
        })
    }
}

/// How many windows with reads a sample has, and of what kind.
#[derive(Debug, Clone, Copy, Default)]
struct GenomeShares {
    windows: f64,
    one_copy: f64,
    inbred: f64,
    decided: f64,
}

/// A segment being read off a track.
#[derive(Debug, Clone, Copy)]
struct OpenSegment {
    first: usize,
    last: usize,
    probability: f64,
    copies: f64,
    depth: f64,
    depth_windows: f64,
}

/// Read one contig's segments off a sample's track: the runs of windows where a state is more
/// likely than not.
fn add_segments(
    found: &mut SampleSegments,
    shares: &mut GenomeShares,
    contig: ContigId,
    track: &track::StateTrack,
    relative_depth: &[f32],
    covered: &[u16],
) {
    let mut open: [Option<OpenSegment>; 2] = [None, None];
    let close = |open: &mut Option<OpenSegment>, into: &mut Vec<Segment>| {
        if let Some(segment) = open.take() {
            let windows = (segment.last - segment.first + 1) as f64;
            into.push(Segment {
                contig,
                first: segment.first as u64 * u64::from(WINDOW_BP) + 1,
                last: (segment.last as u64 + 1) * u64::from(WINDOW_BP),
                // The rounded probabilities of a window can add up to slightly more than 1.
                probability: (segment.probability / windows).min(1.0),
                copies: segment.copies / windows,
                relative_depth: segment.depth / segment.depth_windows.max(1.0),
            });
        }
    };
    for (window, states) in track.range(0, track.windows()) {
        let share = |state: usize| f64::from(states[state]) / 255.0;
        let duplicated = f64::from(cohort::duplicated(states)) / 255.0;
        let around: f64 = (DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM)
            .map(share)
            .sum();
        let inbred = share(INBRED) + share(CLUSTERS.start) + around;
        let copies = |first: usize| -> f64 {
            COPIES_WHEN_DUPLICATED
                .iter()
                .enumerate()
                .map(|(at, &copies)| f64::from(copies) * share(first + at))
                .sum()
        };
        let mean_copies = if duplicated > 0.0 {
            (copies(DUPLICATED_IN_INBRED) + copies(DUPLICATED_IN_RANDOM)) / duplicated
        } else {
            2.0
        };
        let depth = f64::from(relative_depth[window]);
        if covered[window] > 0 {
            shares.windows += 1.0;
            shares.one_copy += 1.0 - duplicated;
            shares.inbred += share(INBRED) + share(CLUSTERS.start);
            if inbred >= 0.9 || inbred <= 0.1 {
                shares.decided += 1.0;
            }
        }
        for (kind, probability, copies) in [(0, duplicated, mean_copies), (1, inbred, 2.0)] {
            if probability < 0.5 {
                let into = if kind == 0 {
                    &mut found.duplicated
                } else {
                    &mut found.inbred
                };
                close(&mut open[kind], into);
                continue;
            }
            let segment = open[kind].get_or_insert(OpenSegment {
                first: window,
                last: window,
                probability: 0.0,
                copies: 0.0,
                depth: 0.0,
                depth_windows: 0.0,
            });
            segment.last = window;
            segment.probability += probability;
            segment.copies += copies;
            if depth.is_finite() {
                segment.depth += depth;
                segment.depth_windows += 1.0;
            }
        }
    }
    close(&mut open[0], &mut found.duplicated);
    close(&mut open[1], &mut found.inbred);
}

#[cfg(test)]
mod tests;
