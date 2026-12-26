//! **The states a sample passes through along the genome, and their probabilities given all its
//! evidence** (a hidden Markov model over windows).

use super::read_split::COPY_NUMBERS;

/// How many states there are: four with one copy, and each duplicated copy number inside inbred
/// and inside non-inbred genome.
pub(super) const STATES: usize = 4 + 2 * COPY_NUMBERS;
/// One copy; the two chromosomes are one ancestral copy.
pub(super) const INBRED: usize = 0;
/// One copy; two independent chromosomes of the population.
pub(super) const RANDOM: usize = 1;
/// One copy; one of the two chromosomes comes from a distant population, so that heterozygotes are
/// as dense as the differences between the copies of a duplication.
pub(super) const DIVERGED: usize = 2;
/// One copy; a few kilobases of dense heterozygotes inside inbred genome, from misplaced reads.
pub(super) const CLUSTER: usize = 3;
/// The first duplicated state inside inbred genome, one for each copy number.
pub(super) const DUPLICATED_IN_INBRED: usize = 4;
/// The first duplicated state inside non-inbred genome.
pub(super) const DUPLICATED_IN_RANDOM: usize = 4 + COPY_NUMBERS;

/// How often a sample moves between its one-copy states, each a chance per window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OneCopyMoves {
    pub inbred_ends: f64,
    pub random_ends: f64,
    pub diverged_starts: f64,
    pub diverged_ends: f64,
    pub cluster_starts: f64,
    pub cluster_ends: f64,
}

/// The chance that a duplication starts, or ends, between a window and the one before.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DuplicationMoves {
    pub starts: f64,
    pub ends: f64,
}

/// How many times the sample is expected to have made each move, and how many windows it spent in
/// each state it could have made it from.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct ExpectedMoves {
    pub in_state: [f64; 4],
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
    pub duplication: Vec<DuplicationMoves>,
    filtered: Vec<[f64; STATES]>,
    scale: Vec<f64>,
    /// Each window's probability by state: the result.
    pub posterior: Vec<[f64; STATES]>,
}

impl OneCopyMoves {
    fn share_inbred(&self) -> f64 {
        self.random_ends / (self.random_ends + self.inbred_ends)
    }

    /// `[from][to]` over the four one-copy states.
    fn matrix(&self) -> [[f64; 4]; 4] {
        let inbred = self.share_inbred();
        let from_inbred = self.inbred_ends + self.diverged_starts + self.cluster_starts;
        let from_random = self.random_ends + self.diverged_starts;
        [
            [
                1.0 - from_inbred,
                self.inbred_ends,
                self.diverged_starts,
                self.cluster_starts,
            ],
            [
                self.random_ends,
                1.0 - from_random,
                self.diverged_starts,
                0.0,
            ],
            [
                self.diverged_ends * inbred,
                self.diverged_ends * (1.0 - inbred),
                1.0 - self.diverged_ends,
                0.0,
            ],
            [self.cluster_ends, 0.0, 0.0, 1.0 - self.cluster_ends],
        ]
    }
}

/// Which genome a one-copy state is part of: 0 inbred, 1 not. A duplication remembers it, and the
/// sample is back in it where the duplication ends.
const GENOME_AROUND: [usize; 4] = [0, 1, 1, 0];
const FIRST_DUPLICATED: [usize; 2] = [DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM];
const EACH: f64 = 1.0 / COPY_NUMBERS as f64;

/// The probabilities after a boundary, from those before it.
fn step(
    before: &[f64; STATES],
    one_copy: &[[f64; 4]; 4],
    duplication: DuplicationMoves,
) -> [f64; STATES] {
    let mut after = [0.0; STATES];
    let DuplicationMoves { starts, ends } = duplication;
    let mut one_copy_around = [0.0; 2];
    for from in 0..4 {
        one_copy_around[GENOME_AROUND[from]] += before[from];
        for to in 0..4 {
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
fn step_back(
    after: &[f64; STATES],
    one_copy: &[[f64; 4]; 4],
    duplication: DuplicationMoves,
) -> [f64; STATES] {
    let mut before = [0.0; STATES];
    let DuplicationMoves { starts, ends } = duplication;
    let mut entering = [0.0; 2];
    for around in 0..2 {
        let states = FIRST_DUPLICATED[around]..FIRST_DUPLICATED[around] + COPY_NUMBERS;
        entering[around] = after[states.clone()].iter().sum::<f64>() * EACH * starts;
        for state in states {
            before[state] = after[state] * (1.0 - ends)
                + ends * (after[around] * (1.0 - starts) + entering[around]);
        }
    }
    for from in 0..4 {
        let stays: f64 = (0..4).map(|to| one_copy[from][to] * after[to]).sum();
        before[from] = stays * (1.0 - starts) + entering[GENOME_AROUND[from]];
    }
    before
}

/// **Every window's probability by state, given the whole contig**, left in `scratch.posterior`;
/// returns the logarithm of the likelihood (against the emissions' scale) and the expected moves.
pub(super) fn forward_backward(
    scratch: &mut ChainScratch,
    moves: &OneCopyMoves,
) -> (f64, ExpectedMoves) {
    let windows = scratch.emissions.len();
    let one_copy = moves.matrix();
    scratch.filtered.clear();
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
    for (emission, &duplication) in scratch.emissions.iter().zip(&scratch.duplication) {
        let mut now = step(&before, &one_copy, duplication);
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
        if window == 0 {
            break;
        }
        let mut arriving = [0.0; STATES];
        for state in 0..STATES {
            arriving[state] =
                after[state] * scratch.emissions[window][state] / scratch.scale[window];
        }
        let duplication = scratch.duplication[window];
        let previous = &scratch.filtered[window - 1];
        let moved = |from: usize, to: usize| {
            previous[from] * one_copy[from][to] * (1.0 - duplication.starts) * arriving[to] / total
        };
        expected.inbred_ends += moved(INBRED, RANDOM);
        expected.random_ends += moved(RANDOM, INBRED);
        expected.diverged_starts += moved(INBRED, DIVERGED) + moved(RANDOM, DIVERGED);
        expected.diverged_ends += moved(DIVERGED, INBRED) + moved(DIVERGED, RANDOM);
        expected.cluster_starts += moved(INBRED, CLUSTER);
        expected.crossings += moved(INBRED, RANDOM)
            + moved(RANDOM, INBRED)
            + moved(INBRED, DIVERGED)
            + moved(DIVERGED, INBRED);
        after = step_back(&arriving, &one_copy, duplication);
    }
    for posterior in &scratch.posterior {
        for state in 0..4 {
            expected.in_state[state] += posterior[state];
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
        cluster_starts: 0.004,
        cluster_ends: 0.25,
    };

    /// **A boundary loses no probability**, and reading it backwards gives the same joint
    /// probability as reading it forwards.
    #[test]
    fn a_boundary_keeps_the_total_and_reads_the_same_both_ways() {
        let duplication = DuplicationMoves {
            starts: 0.1,
            ends: 0.2,
        };
        let matrix = MOVES.matrix();
        let mut before = [0.0; STATES];
        let mut after = [0.0; STATES];
        for state in 0..STATES {
            before[state] = (state + 1) as f64 / 78.0;
            after[state] = 1.0 / (state + 2) as f64;
        }
        let forwards = step(&before, &matrix, duplication);
        assert!((forwards.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        let backwards = step_back(&after, &matrix, duplication);
        let joint = |a: &[f64; STATES], b: &[f64; STATES]| -> f64 {
            a.iter().zip(b).map(|(x, y)| x * y).sum()
        };
        assert!((joint(&forwards, &after) - joint(&before, &backwards)).abs() < 1e-12);
    }

    /// **The sample is back in the genome it left where a duplication ends**: inbred before,
    /// inbred after, with nothing said in between about inbreeding.
    #[test]
    fn a_duplication_remembers_the_genome_around_it() {
        let mut scratch = ChainScratch::default();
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
            scratch.duplication.push(DuplicationMoves {
                starts: 0.001,
                ends: 0.05,
            });
        }
        forward_backward(&mut scratch, &MOVES);
        let inside: f64 = scratch.posterior[30][DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]
            .iter()
            .sum();
        assert!(inside > 0.99, "{inside}");
        assert!(scratch.posterior[41][INBRED] > 0.95);
    }
}
