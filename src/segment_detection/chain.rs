//! **The states a sample passes through along the genome, and their probabilities given all its
//! evidence** (a hidden Markov model over windows).

use super::read_split::COPY_NUMBERS;

/// How many states have one copy.
pub(super) const ONE_COPY_STATES: usize = 6;
/// How many states there are: those with one copy, and each duplicated copy number inside inbred
/// and inside non-inbred genome.
pub(super) const STATES: usize = ONE_COPY_STATES + 2 * COPY_NUMBERS;
/// One copy; the two chromosomes are one ancestral copy.
pub(super) const INBRED: usize = 0;
/// One copy; two independent chromosomes of the population.
pub(super) const RANDOM: usize = 1;
/// One copy; one of the two chromosomes comes from a distant population, so that heterozygotes are
/// as dense as the differences between the copies of a duplication.
pub(super) const DIVERGED: usize = 2;
/// One copy's depth over a few kilobases, and dense heterozygotes at any share of the reads, inside
/// each of the three states above: **misplaced reads**, some of another copy's that come here and
/// some of this one's that go there. The split of the reads is then that of a duplication and only
/// the depth is not.
pub(super) const CLUSTERS: std::ops::Range<usize> = 3..6;
/// The first duplicated state inside inbred genome, one for each copy number.
pub(super) const DUPLICATED_IN_INBRED: usize = ONE_COPY_STATES;
/// The first duplicated state inside non-inbred genome.
pub(super) const DUPLICATED_IN_RANDOM: usize = ONE_COPY_STATES + COPY_NUMBERS;

/// How often a sample moves between its one-copy states, each a chance per window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OneCopyMoves {
    pub inbred_ends: f64,
    pub random_ends: f64,
    pub diverged_starts: f64,
    pub diverged_ends: f64,
}

/// The chance that a duplication, or a cluster of misplaced reads, starts or ends between a window
/// and the one before: what differs from place to place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct PlaceMoves {
    pub starts: f64,
    pub ends: f64,
    pub cluster_starts: f64,
    pub cluster_ends: f64,
}

/// How many times the sample is expected to have made each move, and how many windows it spent in
/// each state it could have made it from.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct ExpectedMoves {
    pub in_state: [f64; ONE_COPY_STATES],
    pub inbred_ends: f64,
    pub random_ends: f64,
    pub diverged_starts: f64,
    pub diverged_ends: f64,
    pub cluster_starts: f64,
    /// Moves between inbred and non-inbred genome, either way.
    pub crossings: f64,
}

/// Working space, reused from sample to sample.
#[derive(Debug, Default)]
pub(super) struct ChainScratch {
    /// Each window's likelihood by state, the largest 1.
    pub emissions: Vec<[f64; STATES]>,
    /// By window, for the boundary before it.
    pub places: Vec<PlaceMoves>,
    /// By window, whether the sample has reads there: only then do its moves count. Across a stretch
    /// without reads the model moves as often as it did beforehand, whatever the sample is.
    pub has_reads: Vec<bool>,
    /// The windows whose moves count, those the piece answers for.
    pub core: std::ops::Range<usize>,
    filtered: Vec<[f64; STATES]>,
    scale: Vec<f64>,
    /// By window, the probabilities before its own evidence is looked at.
    predicted: Vec<[f64; STATES]>,
    /// **The probability that the genome is inbred at each window, judged from all the others**: what
    /// calling takes, which then looks at the window's reads itself and would count them twice.
    pub inbred_from_the_others: Vec<f32>,
    /// Each window's probability by state: the result.
    pub posterior: Vec<[f64; STATES]>,
}

type OneCopyMatrix = [[f64; ONE_COPY_STATES]; ONE_COPY_STATES];

impl OneCopyMoves {
    fn share_inbred(&self) -> f64 {
        self.random_ends / (self.random_ends + self.inbred_ends)
    }

    /// `[from][to]` over the one-copy states.
    fn matrix(&self) -> OneCopyMatrix {
        let inbred = self.share_inbred();
        let mut matrix = [[0.0; ONE_COPY_STATES]; ONE_COPY_STATES];
        matrix[INBRED][RANDOM] = self.inbred_ends;
        matrix[INBRED][DIVERGED] = self.diverged_starts;
        matrix[RANDOM][INBRED] = self.random_ends;
        matrix[RANDOM][DIVERGED] = self.diverged_starts;
        matrix[DIVERGED][INBRED] = self.diverged_ends * inbred;
        matrix[DIVERGED][RANDOM] = self.diverged_ends * (1.0 - inbred);
        for (from, row) in matrix.iter_mut().enumerate() {
            row[from] = 1.0 - row.iter().sum::<f64>();
        }
        matrix
    }
}

/// `matrix`, which has no clusters, with those that start and end at this place: at one boundary a
/// sample's genome changes or a cluster starts, not both.
fn with_clusters(matrix: &OneCopyMatrix, place: PlaceMoves) -> OneCopyMatrix {
    let mut matrix = *matrix;
    for (around, cluster) in CLUSTERS.enumerate() {
        for chance in &mut matrix[around][..CLUSTERS.start] {
            *chance *= 1.0 - place.cluster_starts;
        }
        matrix[around][cluster] = place.cluster_starts;
        matrix[cluster][around] = place.cluster_ends;
        matrix[cluster][cluster] = 1.0 - place.cluster_ends;
    }
    matrix
}

/// Which genome a one-copy state is part of: 0 inbred, 1 not. A duplication remembers it, and the
/// sample is back in it where the duplication ends.
const GENOME_AROUND: [usize; ONE_COPY_STATES] = [0, 1, 1, 0, 1, 1];
const FIRST_DUPLICATED: [usize; 2] = [DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM];
const EACH: f64 = 1.0 / COPY_NUMBERS as f64;

/// The probabilities after a boundary, from those before it.
fn step(before: &[f64; STATES], one_copy: &OneCopyMatrix, place: PlaceMoves) -> [f64; STATES] {
    let mut after = [0.0; STATES];
    let PlaceMoves { starts, ends, .. } = place;
    let mut one_copy_around = [0.0; 2];
    for from in 0..ONE_COPY_STATES {
        one_copy_around[GENOME_AROUND[from]] += before[from];
        for to in 0..ONE_COPY_STATES {
            after[to] += before[from] * one_copy[from][to] * (1.0 - starts);
        }
    }
    for around in 0..2 {
        let states = FIRST_DUPLICATED[around]..FIRST_DUPLICATED[around] + COPY_NUMBERS;
        let duplicated: f64 = before[states.clone()].iter().sum();
        after[around] += duplicated * ends * (1.0 - starts);
        let entering = (one_copy_around[around] + duplicated * ends) * starts * EACH;
        for state in states {
            after[state] = before[state] * (1.0 - ends) + entering;
        }
    }
    after
}

/// The same boundary, read backwards: the chance of what follows given each state before it.
fn step_back(after: &[f64; STATES], one_copy: &OneCopyMatrix, place: PlaceMoves) -> [f64; STATES] {
    let mut before = [0.0; STATES];
    let PlaceMoves { starts, ends, .. } = place;
    let mut entering = [0.0; 2];
    for around in 0..2 {
        let states = FIRST_DUPLICATED[around]..FIRST_DUPLICATED[around] + COPY_NUMBERS;
        entering[around] = after[states.clone()].iter().sum::<f64>() * EACH * starts;
        for state in states {
            before[state] = after[state] * (1.0 - ends)
                + ends * (after[around] * (1.0 - starts) + entering[around]);
        }
    }
    for from in 0..ONE_COPY_STATES {
        let stays: f64 = (0..ONE_COPY_STATES)
            .map(|to| one_copy[from][to] * after[to])
            .sum();
        before[from] = stays * (1.0 - starts) + entering[GENOME_AROUND[from]];
    }
    before
}

/// The share of `states` whose genome is inbred, duplicated or not.
fn inbred_genome(states: &[f64; STATES]) -> f64 {
    states[INBRED]
        + states[CLUSTERS.start]
        + states[DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]
            .iter()
            .sum::<f64>()
}

/// **Every window's probability by state, given the whole piece**, left in `scratch.posterior`;
/// returns the logarithm of the likelihood (against the emissions' scale) and the expected moves.
pub(super) fn forward_backward(
    scratch: &mut ChainScratch,
    moves: &OneCopyMoves,
) -> (f64, ExpectedMoves) {
    let windows = scratch.emissions.len();
    let one_copy = moves.matrix();
    scratch.filtered.clear();
    scratch.predicted.clear();
    scratch.inbred_from_the_others.clear();
    scratch.inbred_from_the_others.resize(windows, 0.0);
    scratch.scale.clear();
    scratch.posterior.clear();
    scratch.posterior.resize(windows, [0.0; STATES]);
    let mut expected = ExpectedMoves::default();
    if windows == 0 {
        return (0.0, expected);
    }
    let mut log_likelihood = 0.0;
    let mut before = [0.0; STATES];
    before[INBRED] = moves.share_inbred();
    before[RANDOM] = 1.0 - before[INBRED];
    for (emission, &place) in scratch.emissions.iter().zip(&scratch.places) {
        let mut now = step(&before, &with_clusters(&one_copy, place), place);
        scratch.predicted.push(now);
        let mut total = 0.0;
        for (value, likelihood) in now.iter_mut().zip(emission) {
            *value *= likelihood;
            total += *value;
        }
        let total = total.max(f64::MIN_POSITIVE);
        for value in &mut now {
            *value /= total;
        }
        log_likelihood += crate::float::ln(total);
        scratch.filtered.push(now);
        scratch.scale.push(total);
        before = now;
    }
    let mut after = [1.0; STATES];
    for window in (0..windows).rev() {
        let filtered = &scratch.filtered[window];
        let mut total = 0.0;
        for state in 0..STATES {
            let value = filtered[state] * after[state];
            scratch.posterior[window][state] = value;
            total += value;
        }
        for value in &mut scratch.posterior[window] {
            *value /= total;
        }
        let mut others = [0.0; STATES];
        for state in 0..STATES {
            others[state] = scratch.predicted[window][state] * after[state];
        }
        scratch.inbred_from_the_others[window] =
            (inbred_genome(&others) / others.iter().sum::<f64>()) as f32;
        if window == 0 {
            break;
        }
        let mut arriving = [0.0; STATES];
        for state in 0..STATES {
            arriving[state] =
                after[state] * scratch.emissions[window][state] / scratch.scale[window];
        }
        let place = scratch.places[window];
        let one_copy = with_clusters(&one_copy, place);
        let previous = &scratch.filtered[window - 1];
        let moved = |from: usize, to: usize| {
            previous[from] * one_copy[from][to] * (1.0 - place.starts) * arriving[to] / total
        };
        if !scratch.has_reads[window] || !scratch.core.contains(&window) {
            after = step_back(&arriving, &one_copy, place);
            continue;
        }
        expected.inbred_ends += moved(INBRED, RANDOM);
        expected.random_ends += moved(RANDOM, INBRED);
        expected.diverged_starts += moved(INBRED, DIVERGED) + moved(RANDOM, DIVERGED);
        expected.diverged_ends += moved(DIVERGED, INBRED) + moved(DIVERGED, RANDOM);
        for (from, to) in CLUSTERS.enumerate() {
            expected.cluster_starts += moved(from, to);
        }
        expected.crossings += moved(INBRED, RANDOM)
            + moved(RANDOM, INBRED)
            + moved(INBRED, DIVERGED)
            + moved(DIVERGED, INBRED);
        after = step_back(&arriving, &one_copy, place);
    }
    for posterior in scratch
        .core
        .clone()
        .filter(|&window| scratch.has_reads[window])
        .map(|window| &scratch.posterior[window])
    {
        for (sum, share) in expected.in_state.iter_mut().zip(posterior) {
            *sum += share;
        }
    }
    (log_likelihood, expected)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MOVES: OneCopyMoves = OneCopyMoves {
        inbred_ends: 0.01,
        random_ends: 0.03,
        diverged_starts: 0.002,
        diverged_ends: 0.02,
    };

    /// **A boundary loses no probability**, and reading it backwards gives the same joint
    /// probability as reading it forwards.
    #[test]
    fn a_boundary_keeps_the_total_and_reads_the_same_both_ways() {
        let place = PlaceMoves {
            starts: 0.1,
            ends: 0.2,
            cluster_starts: 0.05,
            cluster_ends: 0.3,
        };
        let matrix = with_clusters(&MOVES.matrix(), place);
        let mut before = [0.0; STATES];
        let mut after = [0.0; STATES];
        for state in 0..STATES {
            before[state] = (state + 1) as f64 / (STATES * (STATES + 1) / 2) as f64;
            after[state] = 1.0 / (state + 2) as f64;
        }
        let forwards = step(&before, &matrix, place);
        assert!((forwards.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        let backwards = step_back(&after, &matrix, place);
        let joint = |a: &[f64; STATES], b: &[f64; STATES]| -> f64 {
            a.iter().zip(b).map(|(x, y)| x * y).sum()
        };
        assert!((joint(&forwards, &after) - joint(&before, &backwards)).abs() < 1e-12);
    }

    /// **The sample is back in the genome it left where a duplication ends**: inbred before,
    /// inbred after, with nothing said in between about inbreeding.
    #[test]
    fn a_duplication_remembers_the_genome_around_it() {
        let mut scratch = ChainScratch {
            core: 0..60,
            ..ChainScratch::default()
        };
        for window in 0..60 {
            let mut emission = [1e-6; STATES];
            if (20..40).contains(&window) {
                emission[DUPLICATED_IN_INBRED..].fill(1.0);
            } else if window < 20 {
                emission[INBRED] = 1.0;
            } else {
                emission[INBRED] = 1.0;
                emission[RANDOM] = 1.0;
            }
            scratch.emissions.push(emission);
            scratch.has_reads.push(true);
            scratch.places.push(PlaceMoves {
                starts: 0.001,
                ends: 0.05,
                cluster_starts: 0.001,
                cluster_ends: 0.25,
            });
        }
        forward_backward(&mut scratch, &MOVES);
        let inside: f64 = scratch.posterior[30][DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]
            .iter()
            .sum();
        assert!(inside > 0.99, "{inside}");
        assert!(scratch.posterior[41][INBRED] > 0.95);
    }

    /// **A window's own evidence does not reach the probability judged from the others**: one window
    /// that says non-inbred, inside inbred genome, is inbred by its neighbours and not by itself.
    #[test]
    fn a_window_is_judged_from_the_others_without_its_own_evidence() {
        let run = |own: f64| {
            let mut scratch = ChainScratch {
                core: 0..41,
                ..ChainScratch::default()
            };
            for window in 0..41 {
                let mut emission = [1e-9; STATES];
                emission[INBRED] = if window == 20 { own } else { 1.0 };
                emission[RANDOM] = if window == 20 { 1.0 } else { 0.5 };
                scratch.emissions.push(emission);
                scratch.has_reads.push(true);
                scratch.places.push(PlaceMoves {
                    starts: 0.001,
                    ends: 0.05,
                    cluster_starts: 0.001,
                    cluster_ends: 0.25,
                });
            }
            forward_backward(&mut scratch, &MOVES);
            (
                scratch.posterior[20][INBRED],
                scratch.inbred_from_the_others[20],
            )
        };
        let (agreeing, agreeing_others) = run(1.0);
        let (against, against_others) = run(1e-6);
        assert!(agreeing > 0.9 && against < 0.1, "{agreeing} {against}");
        assert!(agreeing_others > 0.9);
        assert!((agreeing_others - against_others).abs() < 1e-6);
    }
}
