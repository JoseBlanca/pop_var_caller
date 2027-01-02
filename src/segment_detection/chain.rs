//! **The states a sample passes through along the genome, and their probabilities given all its
//! evidence** (a hidden Markov model over windows).

use super::read_split::{DUPLICATED_KINDS, NONE_HERE, PATCH_SHARES};
use crate::calling::local_inbreeding::model::AUTOZYGOUS_COEFFICIENT;

/// How many states have one copy.
pub(super) const ONE_COPY_STATES: usize = PATCHES.end;
/// The first of them, the genomes without a cluster of heterozygotes.
pub(super) const GENOMES: usize = 4;
/// Those a cluster can be inside of: [`INBRED`] and [`RANDOM`]. A distant chromosome's alleles are known
/// from its other carriers. A cluster beside one would explain any site that disagrees, at less than the
/// cost of the block not being there.
pub(super) const GENOMES_WITH_CLUSTERS: usize = 2;
/// How many states there are: those with one copy, and those of a duplication inside inbred and
/// inside non-inbred genome.
pub(super) const STATES: usize = DUPLICATED_IN_RANDOM + DUPLICATED_KINDS;
/// One copy; the two chromosomes are one ancestral copy.
pub(super) const INBRED: usize = 0;
/// One copy; two independent chromosomes of the population.
pub(super) const RANDOM: usize = 1;
/// One copy; one of the two chromosomes comes from a distant population, so that heterozygotes are
/// as dense as the differences between the copies of a duplication.
pub(super) const DIVERGED: usize = 2;
/// One copy; both chromosomes are one copy of the distant one: **an introgressed block that
/// inbreeding has fixed**. Inbred genome, whose alleles are known from whoever else carries the
/// block.
pub(super) const FIXED: usize = 3;
/// Dense heterozygotes at half the reads over a few kilobases, inside inbred genome and inside
/// non-inbred: **a short stretch where the two chromosomes are distant**, or that half of another copy's
/// reads reach, which looks the same.
pub(super) const DENSE: std::ops::Range<usize> = GENOMES..GENOMES + GENOMES_WITH_CLUSTERS;
/// Dense heterozygotes over a few kilobases, at the share of the reads that **another copy's gives
/// when only some of its reads are placed here** (the copies are too different elsewhere),
/// inside the same two. A duplication too, seen in patches.
///
/// By share of the reads ([`super::read_split::PATCH_READ_SHARES`]), then by genome around
/// ([`patch`]). **A patch has one share from its start to its end**: chosen anew in each window, it cost
/// a patch some evidence in every one, and patches of 5 windows or more passed for a distant
/// chromosome.
pub(super) const PATCHES: std::ops::Range<usize> =
    DENSE.end..DENSE.end + PATCH_SHARES * GENOMES_WITH_CLUSTERS;
/// The state of a patch at the share numbered `share`, inside the genome `around`.
pub(super) const fn patch(share: usize, around: usize) -> usize {
    PATCHES.start + share * GENOMES_WITH_CLUSTERS + around
}
/// The state of the cluster numbered `cluster` of [`CLUSTERS`], inside the genome `around`.
const fn cluster_state(cluster: usize, around: usize) -> usize {
    DENSE.start + cluster * GENOMES_WITH_CLUSTERS + around
}
/// The genome that a cluster is inside of.
const fn around_cluster(state: usize) -> usize {
    (state - DENSE.start) % GENOMES_WITH_CLUSTERS
}
/// The clusters there can be inside each genome: [`DENSE`], and [`PATCHES`] at each share.
const CLUSTERS: usize = 1 + PATCH_SHARES;
/// The first duplicated state inside inbred genome, one for each kind, where the reference copy's
/// two alleles are alike.
pub(super) const DUPLICATED_IN_INBRED: usize = ONE_COPY_STATES;
/// **The first duplicated state inside inbred genome that looks as one inside non-inbred genome
/// does**, one for each kind. Extra copies that differ from carrier to carrier look like a reference
/// copy with two alleles, and over a long duplication that added up to certainty that the genome
/// around it is not inbred. As a state of its own, which holds from the duplication's start to its
/// end, it says so once, by a factor of two at most.
pub(super) const DUPLICATED_LIKE_RANDOM: usize = DUPLICATED_IN_INBRED + DUPLICATED_KINDS;
/// The first duplicated state inside non-inbred genome, where the reference copy's two alleles are two
/// draws, one for each kind.
pub(super) const DUPLICATED_IN_RANDOM: usize = DUPLICATED_LIKE_RANDOM + DUPLICATED_KINDS;

/// **The depths a state can have**: one copy's, a patch's, one for each number of copies of a
/// duplication ([`super::read_split::COPIES_BY_KIND`] has each number twice), and that of a place
/// the sample has no copy of ([`NONE_HERE`]).
pub(super) const DEPTHS: usize = PATCH_DEPTH + 1 + COPY_NUMBERS + 1;
pub(super) const COPY_NUMBERS: usize = NONE_HERE / 2;
pub(super) const NONE_HERE_DEPTH: usize = DEPTHS - 1;
pub(super) const ONE_COPY_DEPTH: usize = 0;
pub(super) const PATCH_DEPTH: usize = 1;

/// The depth of each state, looked up at every move of the chain.
const DEPTH_OF: [usize; STATES] = {
    let mut depths = [ONE_COPY_DEPTH; STATES];
    let mut state = PATCHES.start;
    while state < STATES {
        depths[state] = if state < ONE_COPY_STATES {
            PATCH_DEPTH
        } else {
            match (state - ONE_COPY_STATES) % DUPLICATED_KINDS {
                NONE_HERE => NONE_HERE_DEPTH,
                kind => PATCH_DEPTH + 1 + kind % COPY_NUMBERS,
            }
        };
        state += 1;
    }
    depths
};

const fn depth_of(state: usize) -> usize {
    DEPTH_OF[state]
}

/// The likelihood of a window's depth `[in the window before][in this one]`.
pub(super) type DepthByMove = [[f64; DEPTHS]; DEPTHS];

/// A window whose depth says nothing.
pub(super) const NO_DEPTH: DepthByMove = [[1.0; DEPTHS]; DEPTHS];

/// How often a sample moves between its one-copy states, each a chance per window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct OneCopyMoves {
    pub inbred_ends: f64,
    pub random_ends: f64,
    pub diverged_starts: f64,
    pub diverged_ends: f64,
}

/// The chance that a duplication, or a cluster of dense heterozygotes ([`DENSE`] or [`PATCHES`]),
/// starts or ends between a window and the one before: what differs from place to place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct PlaceMoves {
    pub starts: f64,
    pub ends: f64,
    pub cluster_starts: f64,
    pub cluster_ends: f64,
    /// The share of clusters that are [`PATCHES`] of another copy, and not [`DENSE`].
    pub patches: f64,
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
    /// Each window's likelihood by state, the largest 1, without what its depth says of the number of
    /// copies.
    pub emissions: Vec<[f64; STATES]>,
    /// What its depth says, given the state of the window before; and with nothing known of it.
    pub depth: Vec<DepthByMove>,
    pub depth_alone: Vec<[f64; DEPTHS]>,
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
    /// **The probability of one copy at each window, judged from all the others**: whether its depth can
    /// tell what the place gives everybody ([`super::cohort::WindowSums::shared_depth`]). Judged from
    /// the window too, the carriers of a duplication would count as one copy just where the place gives
    /// so little that they look it.
    pub one_copy_from_the_others: Vec<f32>,
    /// By window: how many times likelier its own evidence is with [`DENSE`] heterozygotes, with
    /// [`PATCHES`] of another copy, and with a duplication, than in the genome that the other
    /// windows say the sample has there.
    pub leans: Vec<Leans>,
    /// Each window's probability by state: the result.
    pub posterior: Vec<[f64; STATES]>,
}

/// Empty `values`, with room for `windows` and no more than the longest piece has needed.
pub(super) fn empty_with_room<T>(values: &mut Vec<T>, windows: usize) {
    values.clear();
    values.reserve_exact(windows);
}

impl ChainScratch {
    /// Empty what [`forward_backward`] takes and what it adds to, with room for `windows`.
    pub(super) fn start(&mut self, windows: usize) {
        empty_with_room(&mut self.emissions, windows);
        empty_with_room(&mut self.depth, windows);
        empty_with_room(&mut self.depth_alone, windows);
        empty_with_room(&mut self.places, windows);
        empty_with_room(&mut self.has_reads, windows);
        empty_with_room(&mut self.filtered, windows);
        empty_with_room(&mut self.scale, windows);
        empty_with_room(&mut self.predicted, windows);
        empty_with_room(&mut self.posterior, windows);
    }
}

type GenomeMatrix = [[f64; GENOMES]; GENOMES];

impl OneCopyMoves {
    fn share_inbred(&self) -> f64 {
        self.random_ends / (self.random_ends + self.inbred_ends)
    }

    /// `[from][to]` over the genomes.
    fn matrix(&self) -> GenomeMatrix {
        let inbred = self.share_inbred();
        let mut matrix = [[0.0; GENOMES]; GENOMES];
        matrix[INBRED][RANDOM] = self.inbred_ends;
        // A distant chromosome is on both sides where the genome is inbred, and on one where it is not:
        // on both as often as the rest of the sample's genome is inbred, where it starts and where it
        // ends.
        for from in [INBRED, RANDOM] {
            matrix[from][DIVERGED] = self.diverged_starts * (1.0 - inbred);
            matrix[from][FIXED] = self.diverged_starts * inbred;
        }
        matrix[FIXED][INBRED] = self.diverged_ends * inbred;
        matrix[FIXED][RANDOM] = self.diverged_ends * (1.0 - inbred);
        matrix[RANDOM][INBRED] = self.random_ends;
        matrix[DIVERGED][INBRED] = self.diverged_ends * inbred;
        matrix[DIVERGED][RANDOM] = self.diverged_ends * (1.0 - inbred);
        for (from, row) in matrix.iter_mut().enumerate() {
            row[from] = 1.0 - row.iter().sum::<f64>();
        }
        matrix
    }
}

/// **The moves between one-copy states at one boundary.** A cluster starts from the genome around it
/// and ends in it, so those moves are kept apart from the ones between genomes.
struct OneCopyStep {
    /// `[from][to]`, without clusters.
    genomes: GenomeMatrix,
    /// By genome around: the chance that each of [`CLUSTERS`] starts.
    starts: [[f64; CLUSTERS]; GENOMES_WITH_CLUSTERS],
    ends: f64,
}

impl OneCopyStep {
    /// `matrix`, with the clusters that start and end at this place: at one boundary a sample's genome
    /// changes or a cluster starts, not both.
    fn at(matrix: &GenomeMatrix, place: PlaceMoves) -> Self {
        let mut genomes = *matrix;
        let starts = [INBRED, RANDOM].map(|around| cluster_starts(GENOME_AROUND[around], place));
        for (genomes, starts) in genomes.iter_mut().zip(&starts) {
            let any: f64 = starts.iter().sum();
            for chance in genomes {
                *chance *= 1.0 - any;
            }
        }
        Self {
            genomes,
            starts,
            ends: place.cluster_ends,
        }
    }

    /// The chance that each of [`CLUSTERS`] starts inside this genome; none can beside a distant chromosome.
    fn starts_in(&self, genome: usize) -> impl Iterator<Item = &f64> {
        self.starts.get(genome).into_iter().flatten()
    }

    /// **Which clusters one that goes on can turn into, and how likely**: dense heterozygotes into a
    /// patch, a patch into dense heterozygotes. Where most samples have dense heterozygotes, one that has
    /// none pays for it; without this, one in a patch would not, and patches would be the way out.
    fn turns(&self, from: usize) -> impl Iterator<Item = (usize, f64)> {
        let around = around_cluster(from);
        let clusters = if DENSE.contains(&from) {
            1..CLUSTERS
        } else {
            0..1
        };
        let starts = self.starts[around];
        clusters.map(move |cluster| (cluster_state(cluster, around), starts[cluster]))
    }
}

/// Which genome a one-copy state is part of: 0 inbred, 1 not. A duplication remembers it, and the
/// sample is back in it where the duplication ends.
const GENOME_AROUND: [usize; ONE_COPY_STATES] = {
    let mut around = [0; ONE_COPY_STATES];
    let mut state = 0;
    while state < ONE_COPY_STATES {
        around[state] = if state < GENOMES {
            [0, 1, 1, 0][state]
        } else {
            around_cluster(state)
        };
        state += 1;
    }
    around
};
/// The duplicated states by the genome around them; one is as likely as another.
const DUPLICATED: [std::ops::Range<usize>; 2] = [
    DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM,
    DUPLICATED_IN_RANDOM..STATES,
];

/// **Where a sample is once a duplication ends**: back in the genome around it, or in a cluster
/// inside that genome, as the window that holds the duplication's last bases looks.
fn where_a_duplication_ends(around: usize, place: PlaceMoves) -> [(usize, f64); 1 + CLUSTERS] {
    let starts = cluster_starts(around, place);
    std::array::from_fn(|to| match to {
        0 => (around, 1.0 - starts.iter().sum::<f64>()),
        cluster => (cluster_state(cluster - 1, around), starts[cluster - 1]),
    })
}

/// **How often dense heterozygotes, and patches of another copy at each share, start here** in inbred
/// genome (0) and in non-inbred (1). Inbred genome has no two chromosomes to differ, so there only the
/// few heterozygotes inbreeding leaves can be real: dense ones are another copy's reads.
fn cluster_starts(around: usize, place: PlaceMoves) -> [f64; CLUSTERS] {
    let real = [1.0 - AUTOZYGOUS_COEFFICIENT, 1.0][around];
    let mut starts = [place.cluster_starts * place.patches / PATCH_SHARES as f64; CLUSTERS];
    starts[0] = place.cluster_starts * (1.0 - place.patches) * real;
    starts
}

/// The probabilities after a boundary, from those before it.
fn step(
    before: &[f64; STATES],
    one_copy: &OneCopyStep,
    place: PlaceMoves,
    depth: &DepthByMove,
) -> [f64; STATES] {
    let mut after = [0.0; STATES];
    let PlaceMoves { starts, ends, .. } = place;
    // What can enter a duplication, by the depth it comes from.
    let mut free = [[0.0; DEPTHS]; 2];
    for from in 0..ONE_COPY_STATES {
        let by_depth = &depth[depth_of(from)];
        free[GENOME_AROUND[from]][depth_of(from)] += before[from];
        let here = before[from] * (1.0 - starts);
        if from < GENOMES {
            for (to, chance) in one_copy.genomes[from].iter().enumerate() {
                after[to] += here * chance * by_depth[depth_of(to)];
            }
            for (cluster, chance) in one_copy.starts_in(from).enumerate() {
                let to = cluster_state(cluster, from);
                after[to] += here * chance * by_depth[depth_of(to)];
            }
        } else {
            let around = around_cluster(from);
            after[around] += here * one_copy.ends * by_depth[depth_of(around)];
            let mut stays = 1.0;
            for (to, chance) in one_copy.turns(from) {
                after[to] += here * (1.0 - one_copy.ends) * chance * by_depth[depth_of(to)];
                stays -= chance;
            }
            after[from] += here * (1.0 - one_copy.ends) * stays * by_depth[depth_of(from)];
        }
    }
    for around in 0..2 {
        let states = DUPLICATED[around].clone();
        let each = 1.0 / states.len() as f64;
        for state in states.clone() {
            let ended = before[state] * ends;
            free[around][depth_of(state)] += ended;
            for (to, share) in where_a_duplication_ends(around, place) {
                after[to] += ended * (1.0 - starts) * share * depth[depth_of(state)][depth_of(to)];
            }
        }
        for state in states {
            let own = depth_of(state);
            let entering: f64 = (0..DEPTHS)
                .map(|from| free[around][from] * depth[from][own])
                .sum();
            after[state] =
                before[state] * (1.0 - ends) * depth[own][own] + entering * starts * each;
        }
    }
    after
}

/// The same boundary, read backwards: the chance of what follows given each state before it.
fn step_back(
    after: &[f64; STATES],
    one_copy: &OneCopyStep,
    place: PlaceMoves,
    depth: &DepthByMove,
) -> [f64; STATES] {
    let mut before = [0.0; STATES];
    let PlaceMoves { starts, ends, .. } = place;
    // By the depth it is entered from.
    let mut entering = [[0.0; DEPTHS]; 2];
    for around in 0..2 {
        let states = DUPLICATED[around].clone();
        let each = 1.0 / states.len() as f64;
        for (from, entering) in entering[around].iter_mut().enumerate() {
            let sum: f64 = states
                .clone()
                .map(|to| after[to] * depth[from][depth_of(to)])
                .sum();
            *entering = sum * each * starts;
        }
        for state in states {
            let own = depth_of(state);
            let left: f64 = where_a_duplication_ends(around, place)
                .iter()
                .map(|&(to, share)| after[to] * share * depth[own][depth_of(to)])
                .sum();
            before[state] = after[state] * (1.0 - ends) * depth[own][own]
                + ends * (left * (1.0 - starts) + entering[around][own]);
        }
    }
    for from in 0..ONE_COPY_STATES {
        let by_depth = &depth[depth_of(from)];
        let stays: f64 = if from < GENOMES {
            let genomes = one_copy.genomes[from].iter().enumerate();
            let clusters = one_copy
                .starts_in(from)
                .enumerate()
                .map(|(cluster, chance)| (cluster_state(cluster, from), chance));
            genomes
                .chain(clusters)
                .map(|(to, chance)| chance * after[to] * by_depth[depth_of(to)])
                .sum()
        } else {
            let around = around_cluster(from);
            let (mut stays, mut goes_on) = (1.0, 0.0);
            for (to, chance) in one_copy.turns(from) {
                goes_on += chance * after[to] * by_depth[depth_of(to)];
                stays -= chance;
            }
            goes_on += stays * after[from] * by_depth[depth_of(from)];
            one_copy.ends * after[around] * by_depth[depth_of(around)]
                + (1.0 - one_copy.ends) * goes_on
        };
        before[from] = stays * (1.0 - starts) + entering[GENOME_AROUND[from]][depth_of(from)];
    }
    before
}

/// The share of `states` whose genome is inbred, duplicated or not.
pub(super) fn inbred_genome(states: &[f64; STATES]) -> f64 {
    states
        .iter()
        .zip(GENOME_AROUND)
        .filter(|&(_, around)| around == 0)
        .map(|(share, _)| share)
        .chain(&states[DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM])
        .sum()
}

/// Dense heterozygotes, patches of another copy, a duplication.
pub(super) type Leans = [f32; 3];

/// [`ChainScratch::leans`] of one window, from what the other windows say of its state.
fn leans_of(
    others: &[f64; STATES],
    emission: &[f64; STATES],
    depth_alone: &[f64; DEPTHS],
) -> Leans {
    let emission: [f64; STATES] =
        std::array::from_fn(|state| emission[state] * depth_alone[depth_of(state)]);
    let mut around = [f64::MIN_POSITIVE; 2];
    let (mut one_copy, mut weight) = (0.0, f64::MIN_POSITIVE);
    for state in 0..GENOMES {
        around[GENOME_AROUND[state]] += others[state];
        one_copy += others[state] * emission[state];
        weight += others[state];
    }
    let one_copy = one_copy / weight;
    let total = around[0] + around[1];
    let mean = |values: &[f64]| values.iter().sum::<f64>() / values.len() as f64;
    let dense = [emission[DENSE.start], emission[DENSE.start + 1]];
    let patches = [INBRED, RANDOM].map(|around| {
        let by_share: [f64; PATCH_SHARES] = std::array::from_fn(|at| emission[patch(at, around)]);
        mean(&by_share)
    });
    let duplicated = [
        mean(&emission[DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]),
        mean(&emission[DUPLICATED_IN_RANDOM..]),
    ];
    let [mut dense, patches, duplicated] = [dense, patches, duplicated].map(|by_genome| {
        let here = (around[0] * by_genome[0] + around[1] * by_genome[1]) / total;
        (here / one_copy.max(1e-300)).clamp(1e-9, 1e9) as f32
    });
    // A sample that carries the distant chromosome here shows heterozygotes only where it is not
    // inbred.
    let real = (1.0 - AUTOZYGOUS_COEFFICIENT * around[0] / total) as f32;
    dense = 1.0 - real + real * dense;
    [dense, patches, duplicated]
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
    scratch.one_copy_from_the_others.clear();
    scratch.one_copy_from_the_others.resize(windows, 1.0);
    scratch.leans.clear();
    scratch.leans.resize(windows, [1.0; 3]);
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
    for ((emission, &place), depth) in scratch
        .emissions
        .iter()
        .zip(&scratch.places)
        .zip(&scratch.depth)
    {
        let moves = OneCopyStep::at(&one_copy, place);
        scratch
            .predicted
            .push(step(&before, &moves, place, &NO_DEPTH));
        let mut now = step(&before, &moves, place, depth);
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
        scratch.one_copy_from_the_others[window] =
            (others[..ONE_COPY_STATES].iter().sum::<f64>() / others.iter().sum::<f64>()) as f32;
        scratch.leans[window] = leans_of(
            &others,
            &scratch.emissions[window],
            &scratch.depth_alone[window],
        );
        if window == 0 {
            break;
        }
        let mut arriving = [0.0; STATES];
        for state in 0..STATES {
            arriving[state] =
                after[state] * scratch.emissions[window][state] / scratch.scale[window];
        }
        let place = scratch.places[window];
        let depth = &scratch.depth[window];
        let one_copy = OneCopyStep::at(&one_copy, place);
        let previous = &scratch.filtered[window - 1];
        let moved = |from: usize, to: usize, chance: f64| {
            previous[from]
                * chance
                * (1.0 - place.starts)
                * depth[depth_of(from)][depth_of(to)]
                * arriving[to]
                / total
        };
        if !scratch.has_reads[window] || !scratch.core.contains(&window) {
            after = step_back(&arriving, &one_copy, place, depth);
            continue;
        }
        let crossed = |from: usize, to: usize| moved(from, to, one_copy.genomes[from][to]);
        expected.inbred_ends += crossed(INBRED, RANDOM);
        expected.random_ends += crossed(RANDOM, INBRED);
        for distant in [DIVERGED, FIXED] {
            expected.diverged_starts += crossed(INBRED, distant) + crossed(RANDOM, distant);
            expected.diverged_ends += crossed(distant, INBRED) + crossed(distant, RANDOM);
        }
        for around in 0..GENOMES_WITH_CLUSTERS {
            for (cluster, &chance) in one_copy.starts_in(around).enumerate() {
                expected.cluster_starts += moved(around, cluster_state(cluster, around), chance);
            }
        }
        expected.crossings += crossed(INBRED, RANDOM)
            + crossed(RANDOM, INBRED)
            + crossed(INBRED, DIVERGED)
            + crossed(DIVERGED, INBRED)
            + crossed(RANDOM, FIXED)
            + crossed(FIXED, RANDOM);
        after = step_back(&arriving, &one_copy, place, depth);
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
            patches: 0.5,
        };
        let matrix = OneCopyStep::at(&MOVES.matrix(), place);
        let mut before = [0.0; STATES];
        let mut after = [0.0; STATES];
        for state in 0..STATES {
            before[state] = (state + 1) as f64 / (STATES * (STATES + 1) / 2) as f64;
            after[state] = 1.0 / (state + 2) as f64;
        }
        let forwards = step(&before, &matrix, place, &NO_DEPTH);
        assert!((forwards.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        // Whatever the depth says of each move.
        let depth: DepthByMove = std::array::from_fn(|from| {
            std::array::from_fn(|to| 0.3 + (from * 7 + to * 3) as f64 / 11.0)
        });
        let forwards = step(&before, &matrix, place, &depth);
        let backwards = step_back(&after, &matrix, place, &depth);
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
            scratch.depth.push(NO_DEPTH);
            scratch.depth_alone.push([1.0; DEPTHS]);
            scratch.places.push(PlaceMoves {
                starts: 0.001,
                ends: 0.05,
                cluster_starts: 0.001,
                cluster_ends: 0.25,
                patches: 0.5,
            });
        }
        forward_backward(&mut scratch, &MOVES);
        let inside: f64 = scratch.posterior[30][DUPLICATED_IN_INBRED..DUPLICATED_IN_RANDOM]
            .iter()
            .sum();
        assert!(inside > 0.99, "{inside}");
        assert!(scratch.posterior[41][INBRED] > 0.95);
    }

    /// **A patch has one share of the reads from its start to its end.** Here one share explains every
    /// window twice as well as a distant chromosome does, and the others badly. The mean over shares,
    /// taken in each window, would be behind the distant chromosome in all of them.
    #[test]
    fn a_long_patch_keeps_its_share() {
        let mut scratch = ChainScratch {
            core: 0..60,
            ..ChainScratch::default()
        };
        for window in 0..60 {
            let mut emission = [1e-6; STATES];
            if (20..40).contains(&window) {
                emission[DIVERGED] = 0.5;
                emission[PATCHES].fill(0.05);
                for around in 0..GENOMES_WITH_CLUSTERS {
                    emission[patch(1, around)] = 1.0;
                }
            } else {
                emission[INBRED] = 1.0;
            }
            scratch.emissions.push(emission);
            scratch.has_reads.push(true);
            scratch.depth.push(NO_DEPTH);
            scratch.depth_alone.push([1.0; DEPTHS]);
            scratch.places.push(PlaceMoves {
                starts: 0.001,
                ends: 0.05,
                cluster_starts: 0.001,
                cluster_ends: 0.25,
                patches: 0.5,
            });
        }
        forward_backward(&mut scratch, &MOVES);
        let posterior = &scratch.posterior[30];
        assert!(posterior[patch(1, INBRED)] > 0.9, "{posterior:?}");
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
                scratch.depth.push(NO_DEPTH);
                scratch.depth_alone.push([1.0; DEPTHS]);
                scratch.places.push(PlaceMoves {
                    starts: 0.001,
                    ends: 0.05,
                    cluster_starts: 0.001,
                    cluster_ends: 0.25,
                    patches: 0.5,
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

    /// A piece whose windows have these `likelihoods` by state, at a place where little starts.
    fn a_piece(likelihoods: Vec<[f64; STATES]>) -> ChainScratch {
        let windows = likelihoods.len();
        ChainScratch {
            emissions: likelihoods,
            depth: vec![NO_DEPTH; windows],
            depth_alone: vec![[1.0; DEPTHS]; windows],
            places: vec![
                PlaceMoves {
                    starts: 0.001,
                    ends: 0.05,
                    cluster_starts: 0.001,
                    cluster_ends: 0.25,
                    patches: 0.5,
                };
                windows
            ],
            has_reads: vec![true; windows],
            core: 0..windows,
            ..ChainScratch::default()
        }
    }

    /// A window that can only be in `states`, one as likely as another.
    fn only(states: &[usize]) -> [f64; STATES] {
        let mut likelihood = [1e-15; STATES];
        for &state in states {
            likelihood[state] = 1.0;
        }
        likelihood
    }

    /// **Where the reads say nothing, the genome is inbred as often as it is over the long run**, from
    /// the first window to the last: inbred genome that ends at 1 window in 100, and starts at 3, is
    /// three quarters of the whole.
    #[test]
    fn windows_that_say_nothing_are_inbred_as_often_as_the_genome() {
        let mut piece = a_piece(vec![[1.0; STATES]; 50]);
        for place in &mut piece.places {
            (place.starts, place.cluster_starts) = (0.0, 0.0);
        }
        let moves = OneCopyMoves {
            diverged_starts: 0.0,
            ..MOVES
        };
        forward_backward(&mut piece, &moves);
        for (window, posterior) in piece.posterior.iter().enumerate() {
            let inbred = inbred_genome(posterior);
            assert!((inbred - 0.75).abs() < 1e-9, "{inbred} at {window}");
        }
    }

    /// **A distant chromosome is on both sides as often as the sample's genome is inbred**: three
    /// times in four here, where its reads do not say which.
    #[test]
    fn a_distant_chromosome_is_on_both_sides_as_often_as_the_genome_is_inbred() {
        let windows = (0..30).map(|window| match window {
            10..20 => only(&[DIVERGED, FIXED]),
            _ => only(&[INBRED, RANDOM]),
        });
        let mut piece = a_piece(windows.collect());
        forward_backward(&mut piece, &MOVES);
        let both = piece.posterior[15][FIXED];
        assert!((both - 0.75).abs() < 1e-6, "{both}");
    }

    /// **Dense heterozygotes that look as much like a distant chromosome as like a patch of another
    /// copy's reads are the patch where the genome is inbred**, which has no two chromosomes to differ;
    /// elsewhere one is as likely as the other.
    #[test]
    fn a_cluster_inside_inbred_genome_is_another_copys() {
        let dense_in = |around: usize| {
            let windows = (0..30).map(|window| match window {
                14..16 => only(&[DENSE.start + around, patch(0, around)]),
                _ => only(&[around]),
            });
            let mut piece = a_piece(windows.collect());
            // As often patches as not, and a patch at any share.
            forward_backward(&mut piece, &MOVES);
            let [dense, patch] =
                [DENSE.start + around, patch(0, around)].map(|state| piece.posterior[15][state]);
            dense / patch
        };
        assert!(dense_in(INBRED) < 0.1, "{}", dense_in(INBRED));
        assert!(dense_in(RANDOM) > 1.0, "{}", dense_in(RANDOM));
    }

    /// **Dense heterozygotes are patches as often as the place says.**
    #[test]
    fn a_cluster_is_a_patch_as_often_as_the_place_says() {
        let mut all = vec![DENSE.start + RANDOM];
        all.extend((0..PATCH_SHARES).map(|share| patch(share, RANDOM)));
        let windows = (0..30).map(|window| match window {
            15 => only(&all),
            _ => only(&[RANDOM]),
        });
        let mut piece = a_piece(windows.collect());
        for place in &mut piece.places {
            place.patches = 0.9;
        }
        forward_backward(&mut piece, &MOVES);
        let dense = piece.posterior[15][DENSE.start + RANDOM];
        assert!((dense - 0.1).abs() < 1e-6, "{dense}");
    }

    /// **The moves a sample is expected to have made are the ones it made**, where its windows leave no
    /// doubt, and only those at windows that have reads and that the piece answers for.
    #[test]
    fn the_expected_moves_of_a_clear_path_are_its_moves() {
        let path = |window: usize| match window {
            10..20 | 24..30 => RANDOM,
            20..24 => DENSE.start + RANDOM,
            40..50 => FIXED,
            60..70 => DIVERGED,
            _ => INBRED,
        };
        let moves_of = |core: std::ops::Range<usize>, without_reads: &[usize]| {
            let mut piece = a_piece((0..80).map(|window| only(&[path(window)])).collect());
            piece.core = core;
            for &window in without_reads {
                piece.has_reads[window] = false;
            }
            forward_backward(&mut piece, &MOVES).1
        };
        let check = |found: &ExpectedMoves, expected: &ExpectedMoves| {
            let all = |moves: &ExpectedMoves| {
                let mut all = moves.in_state.to_vec();
                all.extend([
                    moves.inbred_ends,
                    moves.random_ends,
                    moves.diverged_starts,
                    moves.diverged_ends,
                    moves.cluster_starts,
                    moves.crossings,
                ]);
                all
            };
            for (found, expected) in all(found).iter().zip(all(expected)) {
                assert!((found - expected).abs() < 1e-3, "{found} {expected}");
            }
        };
        let mut expected = ExpectedMoves {
            inbred_ends: 1.0,
            random_ends: 1.0,
            diverged_starts: 2.0,
            diverged_ends: 2.0,
            cluster_starts: 1.0,
            // To non-inbred and back, and to a distant chromosome on one side and back.
            crossings: 4.0,
            ..ExpectedMoves::default()
        };
        for window in 0..80 {
            expected.in_state[path(window)] += 1.0;
        }
        check(&moves_of(0..80, &[]), &expected);
        // The piece answers from window 15 to 45: one crossing, one start each of a cluster and of a
        // distant chromosome. The start of the cluster is at a window without reads.
        let mut expected = ExpectedMoves {
            random_ends: 1.0,
            diverged_starts: 1.0,
            crossings: 1.0,
            ..ExpectedMoves::default()
        };
        for window in (15..45).filter(|&window| window != 20) {
            expected.in_state[path(window)] += 1.0;
        }
        check(&moves_of(15..45, &[20]), &expected);
    }

    /// **An inbred sample without heterozygotes does not speak against a distant chromosome in the
    /// others**: it would have none though it carried it on both sides. One that is not inbred does.
    #[test]
    fn an_inbred_sample_says_little_of_a_distant_chromosome_in_the_others() {
        let dense_lean = |genome: usize| {
            let mut windows = vec![only(&[genome]); 41];
            windows[20] = [1.0; STATES];
            windows[20][DENSE].fill(1e-6);
            let mut piece = a_piece(windows);
            forward_backward(&mut piece, &MOVES);
            piece.leans[20][0]
        };
        let (inbred, not_inbred) = (dense_lean(INBRED), dense_lean(RANDOM));
        assert!(inbred > 0.9 && not_inbred < 0.01, "{inbred} {not_inbred}");
    }
}
