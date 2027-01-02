//! **Finding, for each sample of a cohort, its duplicated and its inbred segments, from the
//! samples' segment summaries alone** (`doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md`
//! §4.1; results in `doc/devel/reports/segment_detection_2026-12-26.md`).
//!
//! `pvc estimate-parameters` runs it and writes what it finds to a [`mod@file`], which
//! `estimate-parameters` and `call-from-psps` read. `examples/segment_detection.rs` runs it with other
//! settings and writes tables.
//!
//! **A duplicated segment** is one the sample has in more copies than the reference does. Its reads
//! pile up on the one copy, so depth is higher and the differences between the copies look like
//! heterozygotes. **An inbred segment** is one where the sample's two chromosomes are one ancestral
//! copy, so it has no heterozygotes but false ones.
//!
//! The genome is cut in windows of 500 bases. In each, a sample is in one of a few states: with one
//! copy and inbred, with one copy and not inbred, in a patch of another copy's reads, or duplicated at
//! one of four copy numbers ([`chain`] has them all). What is known of each window comes from three places:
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
//! **Two passes, so that memory does not grow with the genome.** The first goes round on
//! [`pieces`] spread over it, until the rates settle: how often duplications start, how long they
//! last, how each sample's depth scatters. The second takes the genome a piece at a time, through
//! the same rates round by round: it reads the piece, goes round until its states settle, keeps the segments, and
//! frees the rest.
//!
//! **What it depends on**: `segment_summary` for the data, `paralog` for one copy's depth,
//! `float` and `genetics` for the arithmetic. The commands depend on it, and nothing else.

mod chain;
mod cohort;
mod covered_depth;
mod depth;
mod evidence;
pub mod file;
mod fit;
mod pieces;
mod read_split;
mod track;

use std::path::{Path, PathBuf};

pub use fit::CohortRates;

use crate::calling::local_inbreeding::model::{
    AUTOZYGOUS_COEFFICIENT, LEAST_DECIDED_SHARE, MOST_SWITCHES_PER_MB,
};
use crate::calling::local_inbreeding::segments::changes_the_prior;
use crate::fasta::ChromRefFetchError;
use crate::raw_chrom_reader::RawChromReader;
use crate::reference_info::sibling_fai_path;
use crate::segment_summary::{SegmentSummaryError, SegmentSummaryReader};
use crate::types::ContigId;
use chain::{DENSE, DUPLICATED_IN_INBRED, FIXED, INBRED};
use depth::OneCopyDepth;
use evidence::{PieceEvidence, STARTING_COPY_DIVERGENCE, STARTING_DIVERSITY, read_piece};
use fit::{PieceState, Round, SampleCounts, SampleRates, ScratchPool};
use pieces::Piece;
use read_split::{COPIES_BY_KIND, ReadLikelihoodTable};

/// The windows the genome is cut in: those one copy's depth is fitted from.
pub const WINDOW_BP: u32 = crate::window_coverage::WINDOW_BP;

/// How many rounds let every sample teach ([`Round::AllTeach`]): one to find what each sample leans
/// to, one to add the leans up, and one for every sample to be judged with their sum. With two, a
/// patch that nearly everybody has was often lost before its sum counted.
const ROUNDS_TAUGHT_BY_ALL: usize = 3;
/// How many rounds after those start from depth ([`Round::DepthDecides`]): one to find the first
/// carriers of a duplication, one for the rest to be judged beside them.
const ROUNDS_ON_DEPTH: usize = 2;
/// How many rounds go all the way to what they find; the ones after go half
/// ([`Round::HalfSteps`]).
const ROUNDS_OF_WHOLE_STEPS: usize = 11;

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
    /// The reference has no index beside it.
    #[error("the reference has no index: {} is not there; `samtools faidx` makes one", path.display())]
    NoReferenceIndex { path: PathBuf },
    /// A contig has more bases than a position here can count.
    #[error(
        "the contig {contig} has {length} bases; the segments of one longer than 4,294,967,295 cannot be looked for"
    )]
    LongContig { contig: String, length: u64 },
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
    /// Rounds at most, in the first pass and in each piece of the second.
    ///
    /// It is 16: many cohorts never settle, and more rounds do not find more: in seven simulated cohorts of 30 to
    /// 150 samples, 30 found no carrier more in any, and up to 47 fewer of 810, in nearly twice the time.
    /// Twelve are too few: a quarter more sequence was wrongly called duplicated in two of them.
    pub most_rounds: usize,
    /// How much of the genome the first pass uses, in megabases; all of it where it has less.
    pub rates_mb: u32,
    /// How many megabases each piece of the second pass answers for.
    pub piece_mb: u32,
    /// How many megabases more it reads on either side.
    pub overlap_mb: u32,
    /// The first pass keeps its pieces in memory between rounds while they take less than this
    /// many bytes, and reads each again every round where they take more.
    pub most_bytes_held: usize,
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
            most_rounds: 16,
            rates_mb: 40,
            piece_mb: 10,
            overlap_mb: 1,
            most_bytes_held: 1_000_000_000,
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

/// An inbreeding coefficient, and the 1-based position it holds from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoefficientFrom {
    pub contig: ContigId,
    pub first: u64,
    pub coefficient: f64,
}

/// What was found in one sample.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleSegments {
    pub sample: String,
    pub duplicated: Vec<Segment>,
    /// Inbred genome, across the duplications inside it.
    pub inbred: Vec<Segment>,
    /// **The coefficient to call each place with**: each entry holds from its first position to the
    /// next entry, or to the contig's end. A window's is judged from the other windows.
    pub coefficients: Vec<CoefficientFrom>,
    /// The share of the one-copy genome that is inbred, times 0.99, the most a coefficient may be. 0 in a
    /// sample without reads, of which nothing is known and whose segments are not trusted
    /// ([`SampleSegments::inbred_segments_are_trusted`]).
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
    /// Of the first pass.
    pub rounds: usize,
    /// The largest share of any sample's windows that its last round changed.
    pub last_change: f64,
    /// The most rounds a piece of the second pass took.
    pub most_piece_rounds: usize,
    /// How many pieces had not settled after [`DetectionSettings::most_rounds`].
    pub pieces_not_settled: usize,
    pub sites: usize,
    /// The most bytes the evidence and the states took at once.
    pub bytes_held: usize,
}

/// How far the detection has come.
#[derive(Debug, Clone, Copy)]
pub enum DetectionProgress<'a> {
    /// A round of the first pass ended: its number, the rates, and the largest share of any
    /// sample's windows that it changed.
    Rates(usize, &'a CohortRates, f64),
    /// A piece of the second pass ended: how many have, of how many, and its rounds.
    Piece(usize, usize, usize),
}

/// **Find every sample's duplicated and inbred segments.**
///
/// # Errors
///
/// A summary or the reference cannot be read, or the psps are of different references. **That the
/// psps are of this reference is the caller's to check**: here contigs are looked up by name.
pub fn detect_segments(
    readers: &mut [SegmentSummaryReader],
    reference: &Path,
    settings: &DetectionSettings,
    mut progress: impl FnMut(DetectionProgress<'_>),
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
    let index = sibling_fai_path(reference);
    if !index.exists() {
        return Err(SegmentDetectionError::NoReferenceIndex { path: index });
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
            let length =
                u32::try_from(identity.length).map_err(|_| SegmentDetectionError::LongContig {
                    contig: identity.name.clone(),
                    length: identity.length,
                })?;
            Ok((contig, identity.name.clone(), length))
        })
        .collect::<Result<_, SegmentDetectionError>>()?;
    let lengths: Vec<(ContigId, u32)> =
        names.iter().map(|(id, _, length)| (*id, *length)).collect();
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
    let with_reads: std::collections::HashSet<(ContigId, u32)> = readers
        .iter()
        .flat_map(|reader| {
            reader
                .block_places()
                .map(|place| (place.contig, place.number))
        })
        .collect();
    let table = ReadLikelihoodTable::new();
    let mut read = |piece: &Piece| {
        let at = names
            .binary_search_by_key(&piece.contig, |&(contig, _, _)| contig)
            .expect("pieces are cut from these contigs");
        let (_, name, length) = &names[at];
        let (first, bases) = piece.bases(*length);
        let mut fasta = RawChromReader::for_contig(reference, name)?;
        let bases = fasta.fetch(first, bases)?;
        read_piece(readers, piece, bases, &depths, &table)
    };
    // A run over part of the genome has pieces without a read in any sample: nothing to find.
    let with_a_read = |core: u32, overlap: u32| -> Vec<Piece> {
        pieces::cut(&lengths, core, overlap)
            .into_iter()
            .filter(|piece| {
                piece
                    .core
                    .clone()
                    .any(|block| with_reads.contains(&(piece.contig, block)))
            })
            .collect()
    };
    Fit {
        samples: &samples,
        depths: &depths,
        table: &table,
        settings,
        rate_pieces: pieces::spread(
            with_a_read(RATE_PIECE_MB, 0),
            u64::from(settings.rates_mb) * 1_000_000,
            |piece| {
                let at = lengths.binary_search_by_key(&piece.contig, |&(contig, _)| contig);
                u64::from(
                    piece
                        .bases(lengths[at.expect("it was cut from one of these")].1)
                        .1,
                )
            },
        ),
        pieces: with_a_read(settings.piece_mb, settings.overlap_mb),
        scratch: ScratchPool::default(),
    }
    .run(&mut read, &mut progress)
}

/// The size of the first pass's pieces, in megabases: small, so that a few cover many places.
const RATE_PIECE_MB: u32 = 2;

/// The two passes over whatever pieces `read` gives.
struct Fit<'a> {
    /// Each sample's name, and why it has no depth.
    samples: &'a [(String, Option<String>)],
    depths: &'a [Option<OneCopyDepth>],
    table: &'a ReadLikelihoodTable,
    settings: &'a DetectionSettings,
    /// The first pass's.
    rate_pieces: Vec<Piece>,
    /// The second pass's, in genome order.
    pieces: Vec<Piece>,
    scratch: ScratchPool,
}

type ReadPiece<'r> = dyn FnMut(&Piece) -> Result<PieceEvidence, SegmentDetectionError> + 'r;
type TellProgress<'r> = dyn FnMut(DetectionProgress<'_>) + 'r;

/// The first pass's result.
struct FittedRates {
    cohort: CohortRates,
    samples: Vec<SampleRates>,
    /// The rates each round started with, and last those the first pass ended with.
    by_round: Vec<(CohortRates, Vec<SampleRates>)>,
    rounds: usize,
    last_change: f64,
    bytes_held: usize,
}

/// What a round does, by its number, in both passes.
fn kind_of(round: usize) -> Round {
    if round < ROUNDS_TAUGHT_BY_ALL {
        Round::AllTeach
    } else if round < ROUNDS_TAUGHT_BY_ALL + ROUNDS_ON_DEPTH {
        Round::DepthDecides
    } else if round < ROUNDS_OF_WHOLE_STEPS {
        Round::AllEvidence
    } else {
        Round::HalfSteps
    }
}

impl Fit<'_> {
    fn run(
        &self,
        read: &mut ReadPiece<'_>,
        progress: &mut TellProgress<'_>,
    ) -> Result<CohortSegments, SegmentDetectionError> {
        let rates = self.fit_the_rates(read, progress)?;
        self.find_the_segments(rates, read, progress)
    }

    /// **The first pass**: rounds over the pieces spread along the genome, each followed by the
    /// rates it gives.
    fn fit_the_rates(
        &self,
        read: &mut ReadPiece<'_>,
        progress: &mut TellProgress<'_>,
    ) -> Result<FittedRates, SegmentDetectionError> {
        let settings = self.settings;
        let mut fitted = FittedRates {
            cohort: CohortRates {
                diversity: STARTING_DIVERSITY,
                copy_divergence: settings.copy_divergence_beforehand,
                duplication_start: settings.duplication_start_beforehand,
                duplication_windows: settings.duplication_windows_beforehand,
                own_over_shared_depth: f64::INFINITY,
            },
            samples: vec![SampleRates::default(); self.samples.len()],
            by_round: Vec::new(),
            rounds: 0,
            last_change: 1.0,
            bytes_held: 0,
        };
        let count = self.rate_pieces.len();
        let mut states: Vec<Option<PieceState>> = Vec::new();
        states.resize_with(count, || None);
        let mut held: Vec<Option<PieceEvidence>> = Vec::new();
        held.resize_with(count, || None);
        let mut bytes_in_evidence = 0;
        while fitted.rounds < settings.most_rounds {
            fitted
                .by_round
                .push((fitted.cohort, fitted.samples.clone()));
            // Added up as they come: a genome of short contigs has thousands of pieces.
            let mut counts = vec![SampleCounts::default(); self.samples.len()];
            let mut parts = fit::RateParts::default();
            for (at, piece) in self.rate_pieces.iter().enumerate() {
                let kept = held[at].take();
                let was_kept = kept.is_some();
                let evidence = match kept {
                    Some(evidence) => evidence,
                    None => read(piece)?,
                };
                let state = states[at].get_or_insert_with(|| {
                    let mut state = PieceState::unknown(&evidence);
                    state.fit_frequencies_alone(&evidence, self.table, self.depths, &fitted.cohort);
                    state
                });
                let of_piece = state.round(
                    &evidence,
                    self.table,
                    self.depths,
                    &fitted.cohort,
                    &fitted.samples,
                    settings,
                    kind_of(fitted.rounds),
                    &self.scratch,
                );
                for (sum, more) in counts.iter_mut().zip(of_piece) {
                    sum.add(more);
                }
                for (sum, more) in parts.iter_mut().zip(state.rate_parts(&evidence)) {
                    *sum += more;
                }
                let bytes = evidence.bytes();
                let states: usize = states.iter().flatten().map(PieceState::bytes).sum();
                let others = bytes_in_evidence - if was_kept { bytes } else { 0 };
                fitted.bytes_held = fitted.bytes_held.max(others + bytes + states);
                if was_kept || others + bytes <= settings.most_bytes_held {
                    held[at] = Some(evidence);
                    bytes_in_evidence = others + bytes;
                }
            }
            fitted.rounds += 1;
            fitted.last_change = fit::update_from_parts(
                &parts,
                counts,
                &mut fitted.cohort,
                &mut fitted.samples,
                settings,
            );
            progress(DetectionProgress::Rates(
                fitted.rounds,
                &fitted.cohort,
                fitted.last_change,
            ));
            if fitted.rounds > ROUNDS_TAUGHT_BY_ALL + ROUNDS_ON_DEPTH
                && fit::has_settled(fitted.last_change)
            {
                break;
            }
        }
        fitted
            .by_round
            .push((fitted.cohort, fitted.samples.clone()));
        Ok(fitted)
    }

    /// **The second pass**: each piece solved with the rates fixed, and its segments kept.
    fn find_the_segments(
        &self,
        rates: FittedRates,
        read: &mut ReadPiece<'_>,
        progress: &mut TellProgress<'_>,
    ) -> Result<CohortSegments, SegmentDetectionError> {
        let mut found = CohortSegments {
            samples: self
                .samples
                .iter()
                .zip(&rates.samples)
                .map(|((name, no_depth), rates)| SampleSegments {
                    sample: name.clone(),
                    duplicated: Vec::new(),
                    inbred: Vec::new(),
                    coefficients: Vec::new(),
                    inbreeding_coefficient: 0.0,
                    switches_per_mb: 0.0,
                    decided_share: 0.0,
                    false_heterozygote_rate: rates.false_heterozygote,
                    windows_per_depth: rates.scatter.windows_per_depth,
                    no_depth: no_depth.clone(),
                })
                .collect(),
            rates: rates.cohort,
            rounds: rates.rounds,
            last_change: rates.last_change,
            most_piece_rounds: 0,
            pieces_not_settled: 0,
            sites: 0,
            bytes_held: rates.bytes_held,
        };
        let last = rates.by_round.len() - 1;
        let mut shares = vec![GenomeShares::default(); self.samples.len()];
        let mut open = vec![OpenSegments::default(); self.samples.len()];
        for (at, piece) in self.pieces.iter().enumerate() {
            let goes_on = at > 0 && {
                let before = &self.pieces[at - 1];
                before.contig == piece.contig && before.core.end == piece.core.start
            };
            if !goes_on {
                close_all(&mut open, &mut found.samples);
            }
            let evidence = read(piece)?;
            let mut state = PieceState::unknown(&evidence);
            state.fit_frequencies_alone(&evidence, self.table, self.depths, &rates.by_round[0].0);
            let mut rounds = 0;
            let mut settled = false;
            let mut counts = Vec::new();
            // **Each round has the rates the first pass had in its round of that number**, and the
            // last ones once those run out. Started from the last rates, borderline windows would
            // support one another from the first round: in the tomato, 1,500 more segments of a few
            // windows, at 1.2 to 1.3 times the depth. And a common duplication would pass for a
            // depth bias of the place, before any carrier is known.
            while !settled && rounds < self.settings.most_rounds.max(rates.by_round.len()) {
                let (cohort, samples) = &rates.by_round[rounds.min(last)];
                counts = state.round(
                    &evidence,
                    self.table,
                    self.depths,
                    cohort,
                    samples,
                    self.settings,
                    kind_of(rounds),
                    &self.scratch,
                );
                rounds += 1;
                settled =
                    rounds > last && fit::has_settled(fit::most_changed(&counts, evidence.windows));
            }
            found.most_piece_rounds = found.most_piece_rounds.max(rounds);
            found.pieces_not_settled += usize::from(!settled);
            found.bytes_held = found.bytes_held.max(evidence.bytes() + state.bytes());
            found.sites +=
                evidence.first_site[evidence.core.end] - evidence.first_site[evidence.core.start];
            for (sample, track) in state.tracks.iter().enumerate() {
                shares[sample].crossings += counts[sample].moves.crossings;
                add_segments(
                    &mut found.samples[sample],
                    &mut open[sample],
                    &mut shares[sample],
                    piece.contig,
                    track,
                    &evidence,
                    sample,
                );
                add_coefficients(
                    &mut found.samples[sample].coefficients,
                    piece.contig,
                    &state.inbred_from_the_others[sample],
                    &evidence,
                );
            }
            progress(DetectionProgress::Piece(at + 1, self.pieces.len(), rounds));
        }
        close_all(&mut open, &mut found.samples);
        for (one, shares) in found.samples.iter_mut().zip(&shares) {
            one.inbreeding_coefficient =
                AUTOZYGOUS_COEFFICIENT * shares.inbred / shares.one_copy.max(1.0);
            one.switches_per_mb =
                shares.crossings / (shares.windows.max(1.0) * f64::from(WINDOW_BP) / 1e6);
            one.decided_share = shares.decided / shares.windows.max(1.0);
        }
        Ok(found)
    }
}

/// The copies written for a patch, whose number its few reads do not tell: the fewest a duplication
/// has.
const COPIES_OF_A_PATCH: f64 = 3.0;

/// How many windows with reads a sample has, and of what kind.
#[derive(Debug, Clone, Copy, Default)]
struct GenomeShares {
    windows: f64,
    one_copy: f64,
    inbred: f64,
    decided: f64,
    /// Expected moves between inbred and non-inbred genome.
    crossings: f64,
}

/// A segment being read off a track, in windows of its contig.
#[derive(Debug, Clone, Copy)]
struct OpenSegment {
    contig: ContigId,
    first: usize,
    last: usize,
    probability: f64,
    copies: f64,
    depth: f64,
    depth_windows: f64,
}

impl OpenSegment {
    fn closed(self) -> Segment {
        let windows = (self.last - self.first + 1) as f64;
        Segment {
            contig: self.contig,
            first: self.first as u64 * u64::from(WINDOW_BP) + 1,
            last: (self.last as u64 + 1) * u64::from(WINDOW_BP),
            // The rounded probabilities of a window can add up to slightly more than 1.
            probability: (self.probability / windows).min(1.0),
            copies: self.copies / windows,
            relative_depth: self.depth / self.depth_windows.max(1.0),
        }
    }
}

/// A sample's duplicated and inbred segments not yet ended: the next piece may continue them.
#[derive(Debug, Clone, Copy, Default)]
struct OpenSegments {
    duplicated: Option<OpenSegment>,
    inbred: Option<OpenSegment>,
}

/// End every sample's open segments, where a contig ends or a piece is not the next one along it.
fn close_all(open: &mut [OpenSegments], found: &mut [SampleSegments]) {
    for (open, found) in open.iter_mut().zip(found) {
        let OpenSegments { duplicated, inbred } = std::mem::take(open);
        found.duplicated.extend(duplicated.map(OpenSegment::closed));
        found.inbred.extend(inbred.map(OpenSegment::closed));
    }
}

/// Add a piece's coefficients: a new one only where the prior it gives calling changes, so that
/// there are few.
fn add_coefficients(
    found: &mut Vec<CoefficientFrom>,
    contig: ContigId,
    inbred: &[f32],
    evidence: &PieceEvidence,
) {
    for window in evidence.core.clone() {
        let coefficient = AUTOZYGOUS_COEFFICIENT * f64::from(inbred[window]).min(1.0);
        let first = match found.last() {
            Some(last) if last.contig == contig => {
                if !changes_the_prior(last.coefficient, coefficient) {
                    continue;
                }
                (evidence.starts_at + window) as u64 * u64::from(WINDOW_BP) + 1
            }
            // A contig's first holds from its start, whatever the first piece with reads.
            _ => 1,
        };
        found.push(CoefficientFrom {
            contig,
            first,
            coefficient,
        });
    }
}

/// Read a piece's own segments off a sample's track: the runs of windows where a state is more
/// likely than not.
fn add_segments(
    found: &mut SampleSegments,
    open: &mut OpenSegments,
    shares: &mut GenomeShares,
    contig: ContigId,
    track: &track::StateTrack,
    evidence: &PieceEvidence,
    sample: usize,
) {
    let reads = &evidence.samples[sample];
    for (window, states) in track.range(evidence.core.start, evidence.core.end) {
        let share = |state: usize| f64::from(states[state]) / 255.0;
        let patches = f64::from(cohort::patches(states)) / 255.0;
        // A patch of another copy is written as what it is, a duplication seen in part.
        let duplicated = f64::from(cohort::duplicated(states)) / 255.0 + patches;
        let inbred_one_copy = [INBRED, FIXED, DENSE.start + INBRED]
            .map(share)
            .iter()
            .sum::<f64>();
        let inbred = chain::inbred_genome(&states.map(|p| f64::from(p) / 255.0));
        let copies: f64 = states[DUPLICATED_IN_INBRED..]
            .iter()
            .zip(COPIES_BY_KIND.iter().cycle())
            .map(|(&p, &copies)| f64::from(copies) * f64::from(p) / 255.0)
            .sum();
        let mean_copies = if duplicated > 0.0 {
            (copies + COPIES_OF_A_PATCH * patches) / duplicated
        } else {
            2.0
        };
        let depth = f64::from(reads.relative_depth[window]);
        if reads.covered[window] > 0 {
            shares.windows += 1.0;
            shares.one_copy += 1.0 - duplicated;
            shares.inbred += inbred_one_copy;
            if inbred >= 0.9 || inbred <= 0.1 {
                shares.decided += 1.0;
            }
        }
        for (open, into, probability, copies) in [
            (
                &mut open.duplicated,
                &mut found.duplicated,
                duplicated,
                mean_copies,
            ),
            (&mut open.inbred, &mut found.inbred, inbred, 2.0),
        ] {
            if probability < 0.5 {
                into.extend(open.take().map(OpenSegment::closed));
                continue;
            }
            let on_contig = evidence.starts_at + window;
            let segment = open.get_or_insert(OpenSegment {
                contig,
                first: on_contig,
                last: on_contig,
                probability: 0.0,
                copies: 0.0,
                depth: 0.0,
                depth_windows: 0.0,
            });
            segment.last = on_contig;
            segment.probability += probability;
            segment.copies += copies;
            if depth.is_finite() {
                segment.depth += depth;
                segment.depth_windows += 1.0;
            }
        }
    }
}

#[cfg(test)]
mod tests;
