//! **The fit**: the cohort's sums from every sample's states, then every sample's states from the
//! others' sums, by turns until the states settle.

use std::ops::{Deref, DerefMut};
use std::sync::{Mutex, PoisonError};

use rayon::prelude::*;

use super::chain::{
    ChainScratch, DENSE, DEPTHS, DIVERGED, DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM,
    DUPLICATED_LIKE_RANDOM, ExpectedMoves, FIXED, INBRED, Leans, NO_DEPTH, OneCopyMoves, PATCHES,
    PlaceMoves, RANDOM, STATES, empty_with_room, forward_backward, patch,
};
use super::cohort::{
    SiteExpectation, SiteRates, SiteSums, WindowSums, real, site_part, whole, window_part,
};
use super::depth::{DepthScatter, FromEachDepth, OneCopyDepth};
use super::evidence::{PieceEvidence, STARTING_DIVERSITY, SampleEvidence};
use super::read_split::{PATCH_SHARES, ReadLikelihood, ReadLikelihoodTable};
use super::track::{RoundedStates, StateTrack};
use super::{DetectionSettings, WINDOW_BP};
use crate::calling::local_inbreeding::model::LARGEST_FALSE_HETEROZYGOTE_RATE;
use crate::float::{exp, ln};
use crate::genetics::lgamma;

/// **A segment of inbred, or of non-inbred, genome is 50 kb long or more on average**, as in the
/// model of inbred segments (`local_autozygosity.md` §3.3), in windows.
const SHORTEST_SEGMENT: f64 = 50_000.0 / WINDOW_BP as f64;
/// A cluster of dense heterozygotes lasts 2 kb on average, and clusters start 500 kb apart or more:
/// the same model's starting length, and its bound.
const CLUSTER_LENGTH: f64 = 2_000.0 / WINDOW_BP as f64;
const SHORTEST_CLUSTER_GAP: f64 = 500_000.0 / WINDOW_BP as f64;

/// Rounds in which only the allele frequencies are fitted, before any state is.
const FREQUENCY_ROUNDS: usize = 6;
/// The states have settled when, in every sample, less than 1 window in 1,000 changes.
const SETTLED: f64 = 1e-3;

/// How often things happen, in the whole cohort. Fitted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CohortRates {
    /// How often a base varies between two chromosomes of the population.
    pub diversity: f64,
    /// How often a base differs between the copies of a duplication, or between a sample's own
    /// chromosome and one from a distant population. One number for both, so that the density of
    /// heterozygotes never tells one from the other: only depth and the split of the reads do.
    pub copy_divergence: f64,
    /// The chance that a duplication not in the reference starts at a given window, comparing
    /// one chromosome with the reference.
    pub duplication_start: f64,
    /// The mean length of a duplicated segment, in windows.
    pub duplication_windows: f64,
    /// How many times larger the variance of a sample's own depth along the genome is than that of
    /// the part all samples share; infinite where they share none.
    pub own_over_shared_depth: f64,
}

/// One sample's own numbers. Fitted.
#[derive(Debug, Clone, Copy)]
pub(super) struct SampleRates {
    pub moves: OneCopyMoves,
    /// How often a cluster of dense heterozygotes starts, a window, where no other sample is known.
    pub cluster_starts: f64,
    pub false_heterozygote: f64,
    pub scatter: DepthScatter,
}

impl Default for SampleRates {
    fn default() -> Self {
        Self {
            moves: OneCopyMoves {
                inbred_ends: EXPECTED_BEFOREHAND.inbred_ends,
                random_ends: EXPECTED_BEFOREHAND.random_ends,
                diverged_starts: EXPECTED_BEFOREHAND.diverged_starts,
                diverged_ends: EXPECTED_BEFOREHAND.diverged_ends,
            },
            cluster_starts: EXPECTED_BEFOREHAND.cluster_starts,
            false_heterozygote: 1e-5,
            scatter: DepthScatter {
                windows_per_depth: 2.0,
                neighbours_alike: 1.0 / 3.0,
                variance_factor: 1.0,
            },
        }
    }
}

/// The rates beforehand, each worth one event: segments of 1 Mb, a distant chromosome's block of
/// 200 kb every 10 Mb, a cluster every megabase.
const EXPECTED_BEFOREHAND: ExpectedRates = ExpectedRates {
    inbred_ends: 1.0 / 2_000.0,
    random_ends: 1.0 / 2_000.0,
    diverged_starts: 1.0 / 20_000.0,
    diverged_ends: 1.0 / 400.0,
    cluster_starts: 1.0 / 2_000.0,
};
struct ExpectedRates {
    inbred_ends: f64,
    random_ends: f64,
    diverged_starts: f64,
    diverged_ends: f64,
    cluster_starts: f64,
}

/// **What a round does with the sites.** The carriers of a duplication learn from each other
/// where the copies differ. Before any is known, each sees the others' heterozygotes as evidence
/// of a common variant, which one copy explains better, and none would ever be the first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Round {
    /// The first rounds: as [`Round::DepthDecides`], and all the samples teach where the copies of a
    /// patch would differ ([`SiteSums::taught_by_all`]).
    AllTeach,
    /// The rounds after: a duplication explains a window's sites as well as non-inbred genome does,
    /// so that depth alone decides between the two.
    DepthDecides,
    /// The sites speak too.
    AllEvidence,
    /// The last rounds: each sample's states are the mean of what the round found and what they
    /// were. All the samples are judged at once against the round before, so two that depend on
    /// each other can swap answers for ever; halfway steps meet.
    HalfSteps,
}

/// [`window_part`], where all the samples teach (`taught`) or not.
#[allow(clippy::too_many_arguments)]
fn window_part_of(
    taught: bool,
    states: &RoundedStates,
    before: Option<&RoundedStates>,
    evidence: &PieceEvidence,
    sample: &SampleEvidence,
    depth: Option<&OneCopyDepth>,
    window: usize,
    one_copy_from_the_others: Option<f64>,
    leans: Leans,
) -> WindowSums {
    let seen = evidence.seen_share(sample, window);
    let unexpectedly_empty = match depth {
        Some(depth) if sample.is_empty(window) => 1.0 - depth.chance_of_no_reads(),
        _ => 0.0,
    };
    let part = window_part(
        states,
        before,
        seen,
        f64::from(sample.relative_depth[window]),
        unexpectedly_empty,
        one_copy_from_the_others,
        leans,
    );
    if taught {
        part.taught_by_all(states, seen)
    } else {
        part
    }
}

/// [`site_part`], where all the samples teach (`taught`) or not.
fn site_part_of(
    taught: bool,
    states: &RoundedStates,
    reads: [u8; 2],
    likelihood: &ReadLikelihood,
    frequency: f64,
) -> SiteSums {
    let part = site_part(states, reads, likelihood, frequency);
    if taught && reads != [0, 0] {
        part.taught_by_all(states, reads, likelihood, frequency)
    } else {
        part
    }
}

/// What the fit holds of one piece between rounds.
#[derive(Debug, Default)]
pub(super) struct PieceState {
    /// By sample.
    pub tracks: Vec<StateTrack>,
    /// By sample and window ([`ChainScratch::inbred_from_the_others`]), from the last round.
    pub inbred_from_the_others: Vec<Vec<f32>>,
    /// By sample and window ([`ChainScratch::leans`]), from the last round; empty before the first.
    leans: Vec<Vec<Leans>>,
    /// By sample and window ([`ChainScratch::one_copy_from_the_others`]), as `leans`.
    one_copy_from_the_others: Vec<Vec<f32>>,
    sites: Vec<SiteSums>,
    /// Each site's frequency in the round before, which every sample's part was computed with.
    frequencies: Vec<f32>,
    windows: Vec<WindowSums>,
    /// Whether all the samples teach in this round ([`Round::AllTeach`]).
    taught: bool,
}

/// What one sample's pass over one piece leaves for the rates.
#[derive(Debug, Clone, Default)]
pub(super) struct SampleCounts {
    pub moves: ExpectedMoves,
    false_heterozygotes: f64,
    inbred_bases: f64,
    differences: f64,
    differing_bases: f64,
    deviations: StretchDeviations,
    /// [`PieceState::inbred_from_the_others`], for the sample.
    inbred_from_the_others: Vec<f32>,
    /// [`PieceState::leans`], for the sample.
    leans: Vec<Leans>,
    /// [`PieceState::one_copy_from_the_others`], for the sample.
    one_copy_from_the_others: Vec<f32>,
    changed_windows: f64,
    /// Windows with reads.
    windows: f64,
}

/// For [`DepthScatter`]: by stretch of windows with one copy, the mean of their
/// depths' deviations times the square root of their number, the mean of their squares, and the
/// mean product of each with the next.
type StretchDeviations = Vec<[f32; 3]>;

impl SampleCounts {
    /// Add another piece's.
    pub(super) fn add(&mut self, piece: Self) {
        let (sum, more) = (&mut self.moves, &piece.moves);
        for (sum, more) in sum.in_state.iter_mut().zip(more.in_state) {
            *sum += more;
        }
        sum.inbred_ends += more.inbred_ends;
        sum.random_ends += more.random_ends;
        sum.diverged_starts += more.diverged_starts;
        sum.diverged_ends += more.diverged_ends;
        sum.cluster_starts += more.cluster_starts;
        self.false_heterozygotes += piece.false_heterozygotes;
        self.inbred_bases += piece.inbred_bases;
        self.differences += piece.differences;
        self.differing_bases += piece.differing_bases;
        self.deviations.extend(piece.deviations);
        self.changed_windows += piece.changed_windows;
        self.windows += piece.windows;
    }
}

/// Working space of one thread.
#[derive(Debug, Default)]
struct SampleScratch {
    chain: ChainScratch,
    /// By window: false heterozygotes if inbred, heterozygotes if diverged, differences between
    /// copies if duplicated.
    expected_sites: Vec<[f64; 3]>,
    overlap: Vec<f32>,
    /// By window: the depth in copies, with the bias all samples share taken out.
    relative_depth: Vec<f64>,
    deviations: Vec<f64>,
}

impl SampleScratch {
    /// Empty what is added to window by window, with room for `windows`.
    fn start(&mut self, windows: usize) {
        self.chain.start(windows);
        empty_with_room(&mut self.expected_sites, windows);
        empty_with_room(&mut self.relative_depth, windows);
    }
}

/// **The working space of every thread, kept for the whole run**: a round over one piece takes megabytes
/// of it a thread, and asking the system for them in every round took up to a tenth of the processor time.
#[derive(Debug, Default)]
pub(super) struct ScratchPool(Mutex<Vec<SampleScratch>>);

impl ScratchPool {
    /// One that nobody is using, or a new one.
    fn borrow(&self) -> BorrowedScratch<'_> {
        // A list that can only be pushed to and popped from is whole after a panic too.
        let free = self.0.lock().unwrap_or_else(PoisonError::into_inner).pop();
        BorrowedScratch {
            scratch: free.unwrap_or_default(),
            pool: self,
        }
    }
}

/// A [`SampleScratch`] that goes back to its pool when dropped.
struct BorrowedScratch<'a> {
    scratch: SampleScratch,
    pool: &'a ScratchPool,
}

impl Deref for BorrowedScratch<'_> {
    type Target = SampleScratch;
    fn deref(&self) -> &SampleScratch {
        &self.scratch
    }
}

impl DerefMut for BorrowedScratch<'_> {
    fn deref_mut(&mut self) -> &mut SampleScratch {
        &mut self.scratch
    }
}

impl Drop for BorrowedScratch<'_> {
    fn drop(&mut self) {
        let scratch = std::mem::take(&mut self.scratch);
        let mut free = self.pool.0.lock().unwrap_or_else(PoisonError::into_inner);
        free.push(scratch);
    }
}

impl PieceState {
    /// Nothing known: every sample as likely inbred as not, and nothing duplicated.
    pub(super) fn unknown(evidence: &PieceEvidence) -> Self {
        let mut states: RoundedStates = [0; STATES];
        states[INBRED] = 127;
        states[RANDOM] = 128;
        Self {
            tracks: vec![StateTrack::uniform(states, evidence.windows); evidence.samples.len()],
            inbred_from_the_others: Vec::new(),
            leans: Vec::new(),
            one_copy_from_the_others: Vec::new(),
            sites: Vec::new(),
            frequencies: vec![0.1; evidence.sites.len()],
            windows: Vec::new(),
            taught: false,
        }
    }

    pub(super) fn bytes(&self) -> usize {
        self.sites.len() * (size_of::<SiteSums>() + 4)
            + self.windows.len() * size_of::<WindowSums>()
            + self.tracks.iter().map(StateTrack::bytes).sum::<usize>()
            + self
                .inbred_from_the_others
                .iter()
                .map(|windows| 4 * windows.len())
                .sum::<usize>()
            + self
                .leans
                .iter()
                .map(|windows| 12 * windows.len())
                .sum::<usize>()
            + self
                .one_copy_from_the_others
                .iter()
                .map(|windows| 4 * windows.len())
                .sum::<usize>()
    }

    /// **Sum the samples' parts**, every stretch of 512 windows on whichever thread is free.
    fn sum_the_samples(
        &mut self,
        evidence: &PieceEvidence,
        table: &ReadLikelihoodTable,
        depths: &[Option<OneCopyDepth>],
    ) {
        const STRETCH: usize = 512;
        let tracks = &self.tracks;
        let frequencies = &self.frequencies;
        let leans = &self.leans;
        let taught = self.taught;
        let one_copy_from_the_others = &self.one_copy_from_the_others;
        let parts: Vec<(Vec<SiteSums>, Vec<WindowSums>)> = (0..evidence.windows)
            .into_par_iter()
            .step_by(STRETCH)
            .map(|first| {
                let end = (first + STRETCH).min(evidence.windows);
                let first_site = evidence.first_site[first];
                let mut sites = vec![SiteSums::default(); evidence.first_site[end] - first_site];
                let mut windows = vec![WindowSums::default(); end - first];
                for (at, (track, sample)) in tracks.iter().zip(&evidence.samples).enumerate() {
                    let mut before = (first > 0)
                        .then(|| {
                            track
                                .range(first - 1, first)
                                .next()
                                .map(|(_, states)| *states)
                        })
                        .flatten();
                    for (window, states) in track.range(first, end) {
                        windows[window - first].add(&window_part_of(
                            taught,
                            states,
                            before.as_ref(),
                            evidence,
                            sample,
                            depths[at].as_ref(),
                            window,
                            at_window(one_copy_from_the_others, at, window),
                            lean_of(leans, at, window),
                        ));
                        before = Some(*states);
                        for site in evidence.first_site[window]..evidence.first_site[window + 1] {
                            let reads = sample.reads[site];
                            sites[site - first_site].add(&site_part_of(
                                taught,
                                states,
                                reads,
                                table.of(reads),
                                f64::from(frequencies[site]),
                            ));
                        }
                    }
                }
                (sites, windows)
            })
            .collect();
        self.sites.clear();
        self.windows.clear();
        for (sites, windows) in parts {
            self.sites.extend(sites);
            self.windows.extend(windows);
        }
    }

    fn update_frequencies(&mut self, diversity: f64) {
        self.frequencies.clear();
        self.frequencies.extend(
            self.sites
                .iter()
                .map(|site| site.frequency(diversity) as f32),
        );
    }

    /// The first rounds: allele frequencies with every sample's states unknown.
    pub(super) fn fit_frequencies_alone(
        &mut self,
        evidence: &PieceEvidence,
        table: &ReadLikelihoodTable,
        depths: &[Option<OneCopyDepth>],
        rates: &CohortRates,
    ) {
        for _ in 0..FREQUENCY_ROUNDS {
            self.sum_the_samples(evidence, table, depths);
            self.update_frequencies(rates.diversity);
        }
    }

    /// **One round**: the cohort's sums, then every sample's states judged against the others'.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn round(
        &mut self,
        evidence: &PieceEvidence,
        table: &ReadLikelihoodTable,
        depths: &[Option<OneCopyDepth>],
        cohort: &CohortRates,
        samples: &[SampleRates],
        settings: &DetectionSettings,
        kind: Round,
        scratch: &ScratchPool,
    ) -> Vec<SampleCounts> {
        self.taught = kind == Round::AllTeach;
        self.sum_the_samples(evidence, table, depths);
        let this = &*self;
        let results: Vec<(StateTrack, SampleCounts)> = (0..samples.len())
            .into_par_iter()
            .map_init(
                || scratch.borrow(),
                |scratch, sample| {
                    this.judge_sample(
                        evidence,
                        table,
                        sample,
                        depths[sample].as_ref(),
                        cohort,
                        &samples[sample],
                        settings,
                        kind,
                        scratch,
                    )
                },
            )
            .collect();
        let (tracks, mut counts): (Vec<StateTrack>, Vec<SampleCounts>) =
            results.into_iter().unzip();
        self.inbred_from_the_others = counts
            .iter_mut()
            .map(|one| std::mem::take(&mut one.inbred_from_the_others))
            .collect();
        self.leans = counts
            .iter_mut()
            .map(|one| std::mem::take(&mut one.leans))
            .collect();
        self.one_copy_from_the_others = counts
            .iter_mut()
            .map(|one| std::mem::take(&mut one.one_copy_from_the_others))
            .collect();
        self.update_frequencies(cohort.diversity);
        self.tracks = tracks;
        counts
    }

    #[allow(clippy::too_many_arguments)]
    fn judge_sample(
        &self,
        evidence: &PieceEvidence,
        table: &ReadLikelihoodTable,
        sample: usize,
        depth: Option<&OneCopyDepth>,
        cohort: &CohortRates,
        own: &SampleRates,
        settings: &DetectionSettings,
        kind: Round,
        scratch: &mut SampleScratch,
    ) -> (StateTrack, SampleCounts) {
        let reads = &evidence.samples[sample];
        let others = self.tracks.len() as f64 - 1.0;
        let site_rates = SiteRates {
            diversity: cohort.diversity,
            copy_divergence: cohort.copy_divergence,
            false_heterozygote: own.false_heterozygote,
            own_copy_share: settings.own_copy_share,
        };
        share_of_own_reads(
            evidence,
            reads,
            depth.map_or(150.0, |depth| depth.read_span),
            &mut scratch.overlap,
        );
        scratch.start(evidence.windows);
        scratch
            .chain
            .has_reads
            .extend(reads.covered.iter().map(|&bases| bases > 0));
        scratch.chain.core = evidence.core.clone();
        let mut before: Option<RoundedStates> = None;
        let mut depth_before: Option<FromEachDepth> = None;
        let mut shares_before: Option<[f64; 2]> = None;
        let mut first_unlisted = 0;
        for (window, states) in self.tracks[sample].range(0, evidence.windows) {
            let taught = self.taught;
            let rest = self.windows[window].without(&window_part_of(
                taught,
                states,
                before.as_ref(),
                evidence,
                reads,
                depth,
                window,
                at_window(&self.one_copy_from_the_others, sample, window),
                lean_of(&self.leans, sample, window),
            ));
            let relative_depth = f64::from(reads.relative_depth[window])
                / rest.shared_depth(cohort.own_over_shared_depth);
            scratch.relative_depth.push(relative_depth);
            before = Some(*states);
            let mut log = [0.0f64; STATES];
            // By genome around and share of another copy's reads: what patches say, first by depth.
            let mut patches = [[0.0f64; PATCH_SHARES]; 2];
            if let Some(depth) = depth
                && relative_depth.is_finite()
            {
                let fit = depth.fit_of(
                    relative_depth,
                    f64::from(reads.covered[window]),
                    &own.scatter,
                    depth_before.as_ref(),
                );
                patches = [fit.patch; 2];
                depth_before = Some(fit.from_each);
                scratch.chain.depth.push(fit.by_move);
                scratch.chain.depth_alone.push(fit.alone);
            } else {
                depth_before = None;
                let (by_move, alone) = match depth {
                    Some(depth) if reads.is_empty(window) => {
                        depth.of_an_empty_window(rest.chance_empty())
                    }
                    _ => (NO_DEPTH, [1.0; DEPTHS]),
                };
                scratch.chain.depth.push(by_move);
                scratch.chain.depth_alone.push(alone);
            }

            // The bases that are not sites: what they would have shown, and what little they did. A false
            // heterozygote may be at any of them, whatever the state, as at the sites.
            let chromosomes = real(rest.chromosomes).max(0.0);
            let varying = 2.0 * cohort.diversity / (chromosomes + 2.0);
            let bases = f64::from(reads.revealing_bases[window]);
            let on_contig = (evidence.starts_at + window) as u32;
            let unlisted = first_unlisted
                ..first_unlisted
                    + reads.unlisted[first_unlisted..]
                        .iter()
                        .take_while(|one| (one.position - 1) / WINDOW_BP <= on_contig)
                        .count();
            first_unlisted = unlisted.end;
            let private = |unseen: i64| {
                let own_copy = settings.own_copy_share;
                cohort.copy_divergence * (own_copy + (1.0 - own_copy) * exp(-real(unseen).max(0.0)))
            };
            // When all teach, it is what a patch would show. A distant chromosome is judged by itself:
            // taught too, it takes half the carriers of a patch, and keeps them.
            let unseen_by_distant = if taught { 0 } else { rest.unseen };
            let rates = [
                0.0,
                varying,
                private(unseen_by_distant),
                private(rest.unseen),
            ]
            .map(|rate| rate + own.false_heterozygote);
            let shown = reads.unlisted_show(window, unlisted, rates);
            let of_unlisted = |at: usize| shown[at] - rates[at] * bases;
            log[INBRED] += of_unlisted(0);
            log[RANDOM] += of_unlisted(1);
            let few_differ = of_unlisted(2);
            log[DIVERGED] += few_differ;
            let mut distant_in_random = few_differ;
            log[FIXED] += few_differ;
            let few_differ = of_unlisted(3);
            for value in &mut log[PATCHES.start..] {
                *value += few_differ;
            }

            let mut expected = [0.0; 3];
            // New differences: of a distant chromosome, between copies, and of a distant chromosome on
            // both sides.
            let mut new = [0.0; 3];
            // Differences between the copies of the other carriers.
            let mut others_differ = 0.0;
            for site in evidence.first_site[window]..evidence.first_site[window + 1] {
                let pair = reads.reads[site];
                let likelihood = table.of(pair);
                let part = site_part_of(
                    taught,
                    states,
                    pair,
                    likelihood,
                    f64::from(self.frequencies[site]),
                );
                let expectation =
                    SiteExpectation::from_the_others(&self.sites[site], &part, &site_rates);
                others_differ += expectation.others_differ;
                if pair == [0, 0] {
                    continue;
                }
                let judged = expectation.judge(likelihood, &site_rates);
                let distant = if taught {
                    SiteExpectation::from_the_others_alleles(&self.sites[site], &part, &site_rates)
                        .judge(likelihood, &site_rates)
                } else {
                    judged
                };
                let weight = f64::from(scratch.overlap[site]);
                let one_copy = judged.one_copy.map(|value| weight * ln(value));
                log[INBRED] += one_copy[0];
                log[RANDOM] += one_copy[1];
                log[DIVERGED] += weight * ln(distant.one_copy[2]);
                log[FIXED] += weight * ln(distant.fixed);
                distant_in_random += weight * ln(distant.distant_in_random);
                for (sum, value) in patches
                    .iter_mut()
                    .flatten()
                    .zip(judged.patch.as_flattened())
                {
                    *sum += weight * ln(*value);
                }
                for (sum, value) in log[DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]
                    .iter_mut()
                    .zip(judged.duplicated.as_flattened())
                {
                    *sum += weight * ln(*value);
                }
                expected[0] += judged.false_heterozygote;
                expected[1] += distant.chromosomes_differ;
                expected[2] += judged.copies_differ;
                new[0] += weight * distant.unheralded * distant.chromosomes_differ;
                new[1] += weight * judged.unheralded * judged.copies_differ;
                new[2] += weight * distant.unheralded * distant.fixed_differs;
            }
            let exposed = |unseen: i64| bases * private(unseen) / cohort.copy_divergence;
            let by_distant = exposed(unseen_by_distant);
            let differ_here = differences_shown_here(
                others_differ,
                rest.chance_shown() * f64::from(evidence.reachable[window]),
                cohort.copy_divergence,
            );
            let mean = cohort.copy_divergence;
            let any_dense = any_density(new[0], by_distant, mean, mean);
            log[DIVERGED] += any_dense;
            log[FIXED] += any_density(new[2], by_distant, mean, mean);
            // Only of a duplication, whose depth also speaks. A patch has little more than one copy's, and
            // is known by its differences alone: if having none cost nothing, all the samples together
            // would have patches wherever they show no difference.
            let by_copies = exposed(rest.unseen);
            let in_patches = any_density(new[1], by_copies, mean, mean);
            let in_duplicated = shared_by_the_carriers(
                in_patches,
                any_density(new[1], by_copies, mean, differ_here),
                real(rest.carriers).max(0.0),
            );
            for value in &mut log[PATCHES] {
                *value += in_patches;
            }
            for value in &mut log[DUPLICATED_IN_INBRED..] {
                *value += in_duplicated;
            }
            let distant = log[DIVERGED];
            log[DENSE].fill(distant);
            log[DENSE.start + RANDOM] = distant_in_random + any_dense;
            for (around, by_share) in [INBRED, RANDOM].into_iter().zip(&patches) {
                for (at, value) in by_share.iter().enumerate() {
                    log[patch(at, around)] += value;
                }
            }
            log.copy_within(
                DUPLICATED_LIKE_RANDOM..DUPLICATED_IN_RANDOM,
                DUPLICATED_IN_RANDOM,
            );
            scratch.expected_sites.push(expected);
            if matches!(kind, Round::AllTeach | Round::DepthDecides) {
                // Not as well as a distant block on both chromosomes does, which a plain inbred sample
                // looks like: nothing would then keep the duplication from spreading to all of them.
                let best = log[RANDOM].max(log[DIVERGED]);
                for value in &mut log[DUPLICATED_IN_INBRED..] {
                    *value = value.max(best);
                }
            }
            if depth.is_none() {
                // A sample whose depth cannot be read is never called duplicated, nor in part: a long patch
                // with half of the reads looks like a distant chromosome.
                for value in &mut log[PATCHES.start..] {
                    *value -= 1e3;
                }
            }
            let top = log.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            scratch
                .chain
                .emissions
                .push(log.map(|value| exp(value - top)));

            // The others' duplications start and end where this sample's is likeliest to, and so do
            // clusters of dense heterozygotes, which come from the same repeats or the same distant
            // haplotype. What was known beforehand weighs as much as `prior_samples` samples.
            let weight = settings.prior_samples;
            let chance = |events: f64, could: f64, beforehand: f64| {
                ((events + weight * beforehand) / (could.max(events) + weight)).min(0.5)
            };
            let count = |sum: i64| real(sum).max(0.0);
            let (carriers, clustered) = (count(rest.carriers), count(rest.clustered));
            let (starts, ends) = (count(rest.starts), count(rest.ends));
            let (cluster_starts, cluster_ends) =
                (count(rest.cluster_starts), count(rest.cluster_ends));
            // Those that could start are the ones that had not in the window before, and those that
            // could end the ones that had.
            let carried_before = carriers - starts + ends;
            let clustered_before = clustered - cluster_starts + cluster_ends;
            let ends = chance(ends, carried_before, 1.0 / cohort.duplication_windows);
            let cluster_ends = chance(cluster_ends, clustered_before, 1.0 / CLUSTER_LENGTH);
            let in_the_cohort = (cohort.duplication_start * harmonic(others.max(1.0))).min(0.1);
            let [dense, patch, duplication] = rest.carried_by_the_next(in_the_cohort);
            let together = [dense + patch, duplication];
            let together_before = shares_before.replace(together).unwrap_or(together);
            let cluster_enters = entering(together[0], together_before[0], cluster_ends);
            let enters = entering(duplication, together_before[1], ends);
            // **The larger of two chances, not their sum**: the samples called and the evidence of them all
            // come from the same reads. Added, where each sample's reads say little the share called
            // doubled in every round, until all were.
            let either = |one: f64, other: f64| one.max(other).min(0.5);
            let cluster_starts = chance(
                cluster_starts,
                others - carriers - clustered_before,
                own.cluster_starts,
            );
            let known_patches = (count(rest.patches) + 0.5 * weight) / (clustered + weight);
            let patches_together = cluster_enters * patch / (dense + patch).max(f64::MIN_POSITIVE);
            scratch.chain.places.push(PlaceMoves {
                starts: either(
                    chance(starts, others - carried_before, cohort.duplication_start),
                    enters,
                ),
                ends,
                cluster_starts: either(cluster_starts, cluster_enters),
                cluster_ends,
                patches: (known_patches * cluster_starts + patches_together)
                    / (cluster_starts + cluster_enters),
            });
        }
        let (_, moves) = forward_backward(&mut scratch.chain, &own.moves);
        if kind == Round::HalfSteps {
            self.tracks[sample].halve_the_way(&mut scratch.chain.posterior);
        }
        let track = StateTrack::of(&scratch.chain.posterior);
        let mut counts = SampleCounts {
            inbred_from_the_others: scratch.chain.inbred_from_the_others.clone(),
            leans: scratch.chain.leans.clone(),
            one_copy_from_the_others: scratch.chain.one_copy_from_the_others.clone(),
            moves,
            changed_windows: track.changed_windows_since(&self.tracks[sample]),
            windows: reads.covered.iter().filter(|&&bases| bases > 0).count() as f64,
            ..SampleCounts::default()
        };
        for (window, posterior) in scratch.chain.posterior.iter().enumerate() {
            let expected = scratch.expected_sites[window];
            let bases = f64::from(reads.revealing_bases[window]);
            let duplicated: f64 = posterior[DUPLICATED_IN_INBRED..].iter().sum();
            counts.false_heterozygotes += posterior[INBRED] * expected[0];
            counts.inbred_bases += posterior[INBRED] * bases;
            counts.differences += posterior[DIVERGED] * expected[1] + duplicated * expected[2];
            counts.differing_bases += (posterior[DIVERGED] + duplicated) * bases;
        }
        if let Some(depth) = depth {
            counts.deviations = deviations_of(
                depth,
                &reads.covered,
                &scratch.relative_depth,
                &scratch.chain.posterior,
                settings.depth_stretch_windows,
                &mut scratch.deviations,
            );
        }
        (track, counts)
    }

    /// The piece's part of the sums the cohort's rates are fitted from.
    pub(super) fn rate_parts(&self, evidence: &PieceEvidence) -> RateParts {
        let varying = self.sites.iter().filter(|site| site.varies()).count() as f64;
        let mut parts = [varying, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        for (sums, &reachable) in self.windows.iter().zip(&evidence.reachable) {
            parts[1] += f64::from(reachable) * variation_seen(real(sums.chromosomes));
            // Several samples starting at one window are one duplication.
            parts[2] += 1.0 - exp(-real(sums.starts));
            parts[3] += real(sums.carriers);
            parts[4] += real(sums.ends);
            // Two samples' excesses multiplied average the variance of what they share.
            let (samples, excess) = (real(sums.depth_samples), real(sums.depth_excess));
            let squared = real(sums.depth_excess_squared);
            if samples > 1.5 {
                parts[5] += excess * excess - squared;
                parts[6] += samples * (samples - 1.0);
                parts[7] += squared;
                parts[8] += samples;
            }
        }
        parts
    }
}

/// **The chance to enter something between two windows**, so that a share `before` of the samples has it
/// in the first and a share `now` in the second, when those that have it leave with a chance of `ends`.
///
/// The share itself, taken as the chance, would be paid at every window by a sample that has nothing
/// there: in a block that others have, that alone made a patch of it.
fn entering(now: f64, before: f64, ends: f64) -> f64 {
    ((now - before * (1.0 - ends)) / (1.0 - before).max(f64::MIN_POSITIVE)).clamp(0.0, 0.5)
}

/// A sample's value at a window; none before the first round.
fn at_window(values: &[Vec<f32>], sample: usize, window: usize) -> Option<f64> {
    values.get(sample).map(|windows| f64::from(windows[window]))
}

/// A sample's leans at a window: neither way before the first round.
fn lean_of(leans: &[Vec<Leans>], sample: usize, window: usize) -> Leans {
    leans
        .get(sample)
        .map_or([1.0; 3], |windows| windows[window])
}

/// **What a window's likelihood gains when the density of differences is not the same everywhere.**
/// `differences` among `bases` were judged at the cohort's mean density; here the density is drawn
/// anew for the window, from an exponential distribution, the least that can be said of it. Its mean
/// is `here`: the cohort's, or what the other carriers show of the place.
///
/// Places differ a hundredfold (in the tomato, from 2 to 190 differences a kilobase). Judged at the
/// cohort's mean, a carrier paid in every window of a duplication of few differences for those that
/// its own copy does not have.
///
/// **Only the differences at sites move the density.** The positions that are not sites are judged at the
/// cohort's mean, although at a lower density more of them would be misread bases: a window without a
/// site that differs gets both a low density and their full worth. That is an error left on purpose. With
/// them in the integral, at 3 reads, 2,600 fewer tomato windows are called that all the reads do not
/// confirm, of 5,600; but a duplication of 200 kb that 29 accessions share, at 1.8 times the depth, is lost
/// in 9 of them and broken up in the rest (1,341 windows for 4,491). What the positions add without right
/// pays there for what [`SiteExpectation::judge`] leaves out (`doc/devel/todo.md`, topic 20).
fn any_density(differences: f64, bases: f64, mean: f64, here: f64) -> f64 {
    let at_the_mean = differences * ln(mean) - mean * bases;
    let at_any =
        lgamma(differences + 1.0) - ln(here) - (differences + 1.0) * ln(1.0 / here + bases);
    at_any - at_the_mean
}

/// **How often copies differ here**, as the other carriers show it: `differ` differences, in as many
/// bases as the reads of at least one of them would have shown one at. The cohort's `mean` counts as one
/// difference more.
fn differences_shown_here(differ: f64, revealed_bases: f64, mean: f64) -> f64 {
    (1.0 + differ) / (1.0 / mean + revealed_bases)
}

/// **The carriers share the price of a place without differences.** The first of them pays it whole,
/// at the cohort's mean, and each of the rest given those before it: on average over who comes
/// first, one part in as many as they are. If each took the others' as already paid, two samples
/// could hold each other up in a duplication that neither has, and a sample alone could be held up
/// by the small doubts about many.
fn shared_by_the_carriers(for_the_first: f64, for_the_rest: f64, other_carriers: f64) -> f64 {
    let first = 1.0 / (1.0 + other_carriers);
    first * for_the_first + (1.0 - first) * for_the_rest
}

/// **How many times more bases vary in this many `chromosomes` than between one and the reference**:
/// under neutrality 1 + 1/2 + … + 1/n of them. Less than one is one seen in that share of the bases.
fn variation_seen(chromosomes: f64) -> f64 {
    if chromosomes < 1.0 {
        chromosomes.max(0.0)
    } else {
        harmonic(chromosomes)
    }
}

/// 1 + 1/2 + … + 1/`n`, to within 2 in 100 from `n` = 1 on.
fn harmonic(n: f64) -> f64 {
    ln(n + 0.5) + 0.577_215_7
}

/// Sites that vary, and what their number is divided by; duplications that start; carriers'
/// windows, and their ends; products of two samples' excess depth, and how many; excesses
/// squared, and how many.
pub(super) type RateParts = [f64; 9];

/// **Neighbouring sites within a read's length are seen by the same reads**, so together they are
/// worth less than each alone. A site's weight is one over the number of sites its reads show, a
/// neighbour counting by the share of its reads that reach both. Sites where the sample shows the
/// alternative allele and those where it does not are counted apart.
fn share_of_own_reads(
    evidence: &PieceEvidence,
    sample: &SampleEvidence,
    read_span: f64,
    weights: &mut Vec<f32>,
) {
    let sites = &evidence.sites;
    let shows = |site: usize| sample.reads[site][1] > 0;
    weights.clear();
    weights.resize(sites.len(), 1.0);
    for site in 0..sites.len() {
        for next in site + 1..sites.len() {
            let distance = f64::from(sites[next].position - sites[site].position);
            if distance >= read_span {
                break;
            }
            if shows(site) == shows(next) {
                let shared = (1.0 - distance / read_span) as f32;
                weights[site] += shared;
                weights[next] += shared;
            }
        }
    }
    for weight in weights.iter_mut() {
        *weight = 1.0 / *weight;
    }
}

/// How the depth of the one-copy genome scatters, by window and by stretch of `length` windows.
fn deviations_of(
    depth: &OneCopyDepth,
    covered: &[u16],
    relative_depth: &[f64],
    posterior: &[[f64; STATES]],
    length: usize,
    scratch: &mut Vec<f64>,
) -> StretchDeviations {
    let mut stretches = StretchDeviations::new();
    for first in (0..posterior.len()).step_by(length) {
        scratch.clear();
        for window in first..(first + length).min(posterior.len()) {
            let one_copy: f64 = posterior[window][..DUPLICATED_IN_INBRED].iter().sum();
            let relative = relative_depth[window];
            if one_copy > 0.5 && relative.is_finite() {
                // Three standard deviations at most, so that no collapsed repeat decides.
                scratch.push(
                    depth
                        .deviation(relative, f64::from(covered[window]))
                        .clamp(-3.0, 3.0),
                );
            }
        }
        if 2 * scratch.len() < length {
            continue;
        }
        let n = scratch.len() as f64;
        let sum = scratch.iter().sum::<f64>();
        let squares = scratch.iter().map(|d| d * d).sum::<f64>();
        let products = scratch.windows(2).map(|two| two[0] * two[1]).sum::<f64>();
        stretches.push([
            (sum / n.sqrt()) as f32,
            (squares / n) as f32,
            (products / (n - 1.0)) as f32,
        ]);
    }
    stretches
}

/// **How a sample's depth scatters.** If they were independent, the sum of n deviations
/// over the square root of n would scatter as one deviation does; it scatters more by this many
/// times ([`DepthScatter::windows_per_depth`]). Medians, so that duplications not yet found, up to
/// half the genome, do not count as ordinary scatter.
fn scatter_of(stretches: &mut StretchDeviations) -> Option<DepthScatter> {
    if stretches.len() < 10 {
        return None;
    }
    let middle = stretches.len() / 2;
    let mut median_of = |key: &dyn Fn(&[f32; 3]) -> f64| {
        let (_, at, _) = stretches.select_nth_unstable_by(middle, |a, b| key(a).total_cmp(&key(b)));
        key(at)
    };
    let centre = median_of(&|it| f64::from(it[0]));
    let far = median_of(&|it| (f64::from(it[0]) - centre).abs());
    let one = median_of(&|it| f64::from(it[1]));
    let next = median_of(&|it| f64::from(it[2]));
    let spread = NORMAL_SPREAD_PER_MEDIAN * far;
    (one > 0.0).then(|| DepthScatter {
        windows_per_depth: (spread * spread / one).max(1.0),
        neighbours_alike: (next / one).clamp(0.0, MOST_ALIKE),
        variance_factor: one,
    })
}

/// Neighbouring windows are never taken to tell each other's depth better than this.
const MOST_ALIKE: f64 = 0.9;

/// The standard deviation of a normal variable over the median distance from its centre.
const NORMAL_SPREAD_PER_MEDIAN: f64 = 1.4826;

/// **The rates after a round**, from the sums over the pieces (`counts` by sample);
/// returns how much the sample that changed most changed.
pub(super) fn update_from_parts(
    parts: &RateParts,
    counts: Vec<SampleCounts>,
    cohort: &mut CohortRates,
    samples: &mut [SampleRates],
    settings: &DetectionSettings,
) -> f64 {
    let mut most_changed = 0.0f64;
    let (mut differences, mut differing_bases) = (0i64, 0i64);
    let mut windows = 0.0f64;
    // Bases that vary in the cohort, as many as at the last round's diversity.
    let most_false_heterozygotes =
        LARGEST_FALSE_HETEROZYGOTE_RATE * cohort.diversity * harmonic(counts.len() as f64);
    let samples_harmonic = harmonic(samples.len() as f64);
    for (mut total, rates) in counts.into_iter().zip(samples) {
        windows = windows.max(total.windows);
        most_changed = most_changed.max(total.changed_windows / total.windows.max(1.0));
        differences += whole(total.differences);
        differing_bases += whole(total.differing_bases);
        let moves = &total.moves;
        // Each rate as if one more event had been seen, in the time it takes beforehand.
        let rate =
            |events: f64, time: f64, beforehand: f64| (events + 1.0) / (time + 1.0 / beforehand);
        let [inbred, random, diverged, fixed, ..] = moves.in_state;
        let diverged = diverged + fixed;
        rates.moves.inbred_ends = rate(moves.inbred_ends, inbred, EXPECTED_BEFOREHAND.inbred_ends)
            .min(1.0 / SHORTEST_SEGMENT);
        rates.moves.random_ends = rate(moves.random_ends, random, EXPECTED_BEFOREHAND.random_ends)
            .min(1.0 / SHORTEST_SEGMENT);
        rates.moves.diverged_starts = rate(
            moves.diverged_starts,
            inbred + random,
            EXPECTED_BEFOREHAND.diverged_starts,
        )
        .min(1.0 / SHORTEST_SEGMENT);
        rates.moves.diverged_ends = rate(
            moves.diverged_ends,
            diverged,
            EXPECTED_BEFOREHAND.diverged_ends,
        )
        .min(1.0 / SHORTEST_SEGMENT);
        rates.cluster_starts = rate(
            moves.cluster_starts,
            inbred + random + diverged,
            EXPECTED_BEFOREHAND.cluster_starts,
        )
        .min(1.0 / SHORTEST_CLUSTER_GAP);
        rates.false_heterozygote = ((total.false_heterozygotes + 1.0)
            / (total.inbred_bases + 100_000.0))
            .min(most_false_heterozygotes);
        if let Some(scatter) = scatter_of(&mut total.deviations) {
            rates.scatter = scatter;
            rates.scatter.windows_per_depth *= settings.depth_correlation_factor;
        }
    }
    let total = |part: usize| parts[part];
    cohort.diversity = ((total(0) + 1.0) / (total(1) + 1.0 / STARTING_DIVERSITY)).clamp(1e-5, 0.02);
    // The beforehand divergence weighs as much as a duplicated segment of 10 kb.
    cohort.copy_divergence = (real(differences) + 10_000.0 * settings.copy_divergence_beforehand)
        / (real(differing_bases) + 10_000.0);
    cohort.duplication_start = (total(2) + 1.0)
        / (windows * samples_harmonic + 1.0 / settings.duplication_start_beforehand);
    cohort.duplication_windows =
        ((total(3) + settings.duplication_windows_beforehand) / (total(4) + 1.0)).max(2.0);
    let shared = total(5) / total(6).max(1.0);
    let whole_variance = total(7) / total(8).max(1.0);
    cohort.own_over_shared_depth = if shared > 0.0 {
        ((whole_variance - shared) / shared).max(0.0)
    } else {
        f64::INFINITY
    };
    most_changed
}

/// **How much the sample that changed most changed in a piece of `windows` windows.** Out of all
/// the windows, not of those with reads: windows without reads change too.
pub(super) fn most_changed(counts: &[SampleCounts], windows: usize) -> f64 {
    counts
        .iter()
        .map(|one| one.changed_windows / windows.max(1) as f64)
        .fold(0.0, f64::max)
}

/// Whether a round that changed the states this much was the last one needed.
pub(super) fn has_settled(most_changed: f64) -> bool {
    most_changed < SETTLED
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn any_density_is_the_mean_over_an_exponential_distribution() {
        let mean = 0.08;
        for here in [mean, 0.008] {
            for (differences, bases) in [(0.0, 25.0), (0.0, 500.0), (2.0, 25.0), (12.0, 400.0)] {
                let step = 5e-6;
                let sum: f64 = (0..400_000)
                    .map(|at| (f64::from(at) + 0.5) * step)
                    .map(|density| {
                        step / here
                            * exp(differences * ln(density) - (bases + 1.0 / here) * density)
                    })
                    .sum();
                let expected = ln(sum) - (differences * ln(mean) - mean * bases);
                let formula = any_density(differences, bases, mean, here);
                assert!(
                    (formula - expected).abs() < 1e-3,
                    "{formula} and {expected}"
                );
            }
        }
    }

    /// **The bases that vary among few chromosomes**: in one, as many as between it and the reference; in
    /// 0.63 of one, a sample at one read, that share of them.
    #[test]
    fn the_variation_of_less_than_a_chromosome_is_its_share() {
        assert_eq!(variation_seen(0.63), 0.63);
        assert!((variation_seen(1.0) - 1.0).abs() < 0.02);
        assert!((variation_seen(4.0) - 25.0 / 12.0).abs() < 0.01);
        assert_eq!(variation_seen(-1e-6), 0.0);
    }

    /// **A place without differences costs the first carrier all that it does at the cohort's mean, and the
    /// rest what it does at the place's own**, whoever is first. Without the first's part, 6.8 Mb of the
    /// one outbred tomato accession were called duplicated for 2.2 Mb.
    #[test]
    fn a_carrier_alone_pays_whole_for_a_place_without_differences() {
        assert_eq!(shared_by_the_carriers(-2.0, -0.2, 0.0), -2.0);
        assert!((shared_by_the_carriers(-2.0, -0.2, 9.0) - -0.38).abs() < 1e-12);
    }

    #[test]
    fn the_differences_expected_are_those_the_others_show() {
        // Nobody to show any: the cohort's mean.
        assert!((differences_shown_here(0.0, 0.0, 0.08) - 0.08).abs() < 1e-12);
        // Four in 500 bases, in a cohort where 1 in 100 differ.
        assert!((differences_shown_here(4.0, 500.0, 0.01) - 5.0 / 600.0).abs() < 1e-12);
    }

    /// **A carrier pays little for having no differences of its own where the others show few**, in a
    /// cohort whose copies usually differ much. Paid in each window, it broke up a duplication of
    /// 200 kb in 29 tomato accessions at three reads.
    #[test]
    fn few_differences_cost_little_where_the_others_show_few() {
        let (mean, bases) = (0.085, 25.0);
        let cost = |here| mean * bases - any_density(0.0, bases, mean, here);
        assert!(cost(mean) > 1.0, "{}", cost(mean));
        assert!(cost(0.008) < 0.25, "{}", cost(0.008));
    }

    /// Stretches of 40 windows whose deviations these draws make, as [`deviations_of`] sums them up.
    fn stretches(mut deviation: impl FnMut(usize, usize) -> f64) -> StretchDeviations {
        (0..200)
            .map(|stretch| {
                let d: Vec<f64> = (0..40).map(|window| deviation(stretch, window)).collect();
                let n = d.len() as f64;
                let products: f64 = d.windows(2).map(|two| two[0] * two[1]).sum();
                [
                    (d.iter().sum::<f64>() / n.sqrt()) as f32,
                    (d.iter().map(|d| d * d).sum::<f64>() / n) as f32,
                    (products / (n - 1.0)) as f32,
                ]
            })
            .collect()
    }

    /// **The scatter fitted is the one the depths have.** Independent windows of twice the variance
    /// expected: each counts whole, and tells nothing of the next. Depths that hold for 4 windows, half of
    /// whose variance they are: 2.5 windows count as one, and neighbours agree by 3 in 8.
    #[test]
    fn the_scatter_of_the_depth_is_fitted() {
        let mut seed = 0u64;
        let mut normal = || {
            let mut uniform = || {
                seed += 1;
                ((crate::splitmix::splitmix64(seed) >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let (a, b) = (uniform(), uniform());
            (-2.0 * ln(a)).sqrt() * crate::float::cos(std::f64::consts::TAU * b)
        };
        let twice = scatter_of(&mut stretches(|_, _| 2f64.sqrt() * normal())).expect("enough");
        assert!((twice.variance_factor - 2.0).abs() < 0.2, "{twice:?}");
        assert!(twice.windows_per_depth < 1.4, "{twice:?}");
        assert!(twice.neighbours_alike < 0.1, "{twice:?}");
        let mut level = 0.0;
        let drifting = scatter_of(&mut stretches(|_, window| {
            if window % 4 == 0 {
                level = normal();
            }
            0.5f64.sqrt() * (level + normal())
        }))
        .expect("enough");
        assert!((drifting.variance_factor - 1.0).abs() < 0.2, "{drifting:?}");
        assert!(
            (drifting.windows_per_depth - 2.5).abs() < 0.7,
            "{drifting:?}"
        );
        assert!(
            (drifting.neighbours_alike - 0.375).abs() < 0.1,
            "{drifting:?}"
        );
    }

    /// The rates after a round of `samples` samples that each leave `counts`, and the sums `parts`.
    fn rates_after(
        parts: RateParts,
        counts: &SampleCounts,
        samples: usize,
    ) -> (CohortRates, SampleRates) {
        let mut cohort = CohortRates {
            diversity: 1e-3,
            copy_divergence: 0.01,
            duplication_start: 1e-6,
            duplication_windows: 20.0,
            own_over_shared_depth: f64::INFINITY,
        };
        let mut rates = vec![SampleRates::default(); samples];
        let _ = update_from_parts(
            &parts,
            vec![counts.clone(); samples],
            &mut cohort,
            &mut rates,
            &DetectionSettings::default(),
        );
        (cohort, rates[0])
    }

    /// **Inbred and non-inbred genome each end as often as they did**, over the time spent in each: 30
    /// ends in 30,000 inbred windows, and 30 in 6,000 of the others.
    #[test]
    fn segments_end_as_often_as_they_did_in_their_own_genome() {
        let mut counts = SampleCounts {
            windows: 36_000.0,
            ..SampleCounts::default()
        };
        counts.moves.in_state[INBRED] = 30_000.0;
        counts.moves.in_state[RANDOM] = 6_000.0;
        counts.moves.inbred_ends = 30.0;
        counts.moves.random_ends = 30.0;
        let (_, rates) = rates_after([0.0; 9], &counts, 1);
        assert!((rates.moves.inbred_ends - 1e-3).abs() < 1e-4, "{rates:?}");
        assert!((rates.moves.random_ends - 4e-3).abs() < 4e-4, "{rates:?}");
    }

    /// **False heterozygotes are fewer than the bases that vary**, though a sample that is not inbred, and
    /// was taken as inbred, shows one at every base that does.
    #[test]
    fn false_heterozygotes_are_bounded_by_the_variation() {
        let counts = SampleCounts {
            windows: 2_000.0,
            inbred_bases: 1e6,
            false_heterozygotes: 1e4,
            ..SampleCounts::default()
        };
        let (_, rates) = rates_after([0.0; 9], &counts, 1);
        assert!(rates.false_heterozygote < 1e-3, "{rates:?}");
    }

    /// **The cohort's rates are what its samples show**: copies that differ at 4 bases in 100, and
    /// duplications 50 windows long.
    #[test]
    fn copies_differ_and_duplications_last_as_the_samples_show() {
        let counts = SampleCounts {
            windows: 2_000.0,
            differences: 4_000.0,
            differing_bases: 100_000.0,
            ..SampleCounts::default()
        };
        let mut parts = [0.0; 9];
        (parts[3], parts[4]) = (50_000.0, 1_000.0);
        let (cohort, _) = rates_after(parts, &counts, 10);
        assert!((cohort.copy_divergence - 0.04).abs() < 1e-3, "{cohort:?}");
        assert!(
            (cohort.duplication_windows - 50.0).abs() < 1.0,
            "{cohort:?}"
        );
    }

    /// The sums over windows in which each of `samples` has one copy and the depth `depth_of` gives it.
    fn windows_of_one_copy(
        windows: usize,
        samples: usize,
        depth_of: impl Fn(usize, usize) -> f64,
    ) -> Vec<WindowSums> {
        let mut inbred: RoundedStates = [0; STATES];
        inbred[INBRED] = 255;
        let seen = super::super::evidence::SeenShare {
            covered: 1.0,
            revealed: 1.0,
        };
        (0..windows)
            .map(|window| {
                let mut all = WindowSums::default();
                for sample in 0..samples {
                    let depth = depth_of(window, sample);
                    all.add(&window_part(
                        &inbred, None, seen, depth, 0.0, None, [1.0; 3],
                    ));
                }
                all
            })
            .collect()
    }

    fn piece_of(windows: Vec<WindowSums>) -> (PieceState, PieceEvidence) {
        let evidence = PieceEvidence {
            windows: windows.len(),
            reachable: vec![WINDOW_BP as f32; windows.len()],
            ..PieceEvidence::default()
        };
        let state = PieceState {
            windows,
            ..PieceState::default()
        };
        (state, evidence)
    }

    /// **How much of the depth's scatter all the samples share is told from what each has alone**: here
    /// every window gives them all a tenth more or less, and each has two tenths of its own, four times
    /// the variance.
    #[test]
    fn the_part_of_the_depth_that_all_share_is_measured() {
        let sign = |bit: bool| if bit { 1.0 } else { -1.0 };
        let windows = windows_of_one_copy(64, 4, |window, sample| {
            // Every combination of the shared part and the four samples' own, as often.
            let bit = |at: usize| sign(window >> at & 1 == 1);
            1.0 + 0.1 * bit(0) + 0.2 * bit(1 + sample)
        });
        let (state, evidence) = piece_of(windows);
        let parts = state.rate_parts(&evidence);
        let (cohort, _) = rates_after(parts, &SampleCounts::default(), 4);
        let ratio = cohort.own_over_shared_depth;
        assert!((ratio - 4.0).abs() < 0.01, "{ratio}");
    }

    /// **Samples whose duplication starts at one window have one duplication**, not one each.
    #[test]
    fn samples_that_start_together_are_one_duplication() {
        let mut started = WindowSums::default();
        (started.starts, started.carriers) = (whole(12.0), whole(12.0));
        let (state, evidence) = piece_of(vec![started]);
        let starts = state.rate_parts(&evidence)[2];
        assert!((starts - 1.0).abs() < 1e-3, "{starts}");
    }

    /// **Two sites that the same reads show are worth one**, and two whose reads are others', or that show
    /// one the alternative and the other the reference, are worth two.
    #[test]
    fn sites_seen_by_the_same_reads_share_their_worth() {
        let site = |position| super::super::evidence::CandidateSite {
            position,
            allele: 1,
        };
        let evidence = PieceEvidence {
            sites: vec![site(1_000), site(1_015), site(1_020), site(3_000)],
            ..PieceEvidence::default()
        };
        let sample = SampleEvidence {
            reads: vec![[3, 3], [3, 3], [6, 0], [3, 3]],
            ..SampleEvidence::default()
        };
        let mut weights = Vec::new();
        share_of_own_reads(&evidence, &sample, 150.0, &mut weights);
        let expected = [1.0 / 1.9, 1.0 / 1.9, 1.0, 1.0];
        for (weight, expected) in weights.iter().zip(expected) {
            assert!((weight - expected).abs() < 1e-6, "{weights:?}");
        }
    }

    /// **A sample so shallow that chance leaves windows without reads says less of an empty one** than a deep
    /// sample does.
    #[test]
    fn a_shallow_samples_empty_window_says_little_of_the_place() {
        let empty_by = |reads_a_covered_base: f64| {
            let depth = OneCopyDepth::for_tests(reads_a_covered_base, 0.05);
            let sample = SampleEvidence {
                relative_depth: vec![f32::NAN],
                covered: vec![0],
                mean_reads: vec![0.0],
                revealing_bases: vec![0.0],
                ..SampleEvidence::default()
            };
            let evidence = PieceEvidence {
                windows: 1,
                reachable: vec![WINDOW_BP as f32],
                ..PieceEvidence::default()
            };
            let mut inbred: RoundedStates = [0; STATES];
            inbred[INBRED] = 255;
            let part = window_part_of(
                false,
                &inbred,
                None,
                &evidence,
                &sample,
                Some(&depth),
                0,
                None,
                [1.0; 3],
            );
            (real(part.empty), 1.0 - depth.chance_of_no_reads())
        };
        let (shallow, has_reads) = empty_by(1.1);
        assert!(has_reads < 0.9, "{has_reads}");
        assert!((shallow - has_reads).abs() < 1e-5, "{shallow} {has_reads}");
        assert!(empty_by(20.0).0 > 0.99);
    }
}
