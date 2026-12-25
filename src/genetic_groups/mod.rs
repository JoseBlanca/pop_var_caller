//! **Genetic groups: how a cohort splits into groups of related samples, and each sample's share
//! in each.**
//!
//! A cohort of landraces from several regions, or of wild and cultivated material, is not one
//! population: its pooled allele frequencies describe none of its groups. This module finds the
//! groups from genotype likelihoods at a set of markers, so it works at a few reads a position, and
//! gives each sample a share in each group, summing to one. A sample of mixed ancestry gets shares
//! in several.
//!
//! Method and measurements: `doc/devel/reports/cohort_groups_2026-12-08.md`; how pvc uses it:
//! `doc/devel/ng/impl_plan/cohort_groups_prior.md`.
//!
//! 1. **The samples' similarity matrix** over the markers ([`similarity`]).
//! 2. **How many axes of variation stand above noise**: the Wigner rule ([`axes`]). `K` axes give
//!    `K + 1` groups; no axis, one group.
//! 3. **Hard groups** by k-means on the axes ([`kmeans`]), as the starting point of
//! 4. **each sample's shares**, by `NGSadmix`'s EM on the likelihoods ([`admixture`]).
//! 5. **Groups too alike to be worth separate priors are merged** ([`separation`]): the pair
//!    whose F_ST is the smallest multiple of its break-even, where below one, is joined and the shares refitted, until every pair clears
//!    it or one group is left.
//!
//! [`thinning`] keeps one marker per stretch of genome before any of this, and is the caller's to
//! apply. Nothing here knows about psps, censuses or read groups: the input is a table of
//! likelihoods.
//!
//! **Vocabulary.** The *cohort* is every sample of the run; a *group* is one of the genetic groups
//! it splits into; a sample's *share* in a group is its estimated fraction of ancestry from it.

pub mod admixture;
pub mod axes;
pub mod inbreeding;
pub mod kmeans;
pub mod membership;
pub mod separation;
pub mod similarity;
pub mod thinning;

pub use axes::AxesAboveNoise;
pub use membership::{GroupMembership, GroupMembershipError, WHOLE_COHORT};
pub use separation::GroupPair;

/// **Genotype likelihoods at a set of markers**: for each marker, its pooled allele frequency, and
/// for each sample the likelihood of its reads under zero, one and two copies of the allele.
///
/// Diploid by construction. A sample with no reads at a marker has three equal likelihoods there.
/// Held as `f32`, scaled so each sample's largest is one: 12 bytes a sample a marker, 120 MB at
/// 5,000 markers and 2,000 samples.
#[derive(Debug, Clone, PartialEq)]
pub struct MarkerLikelihoods {
    samples: usize,
    pooled: Vec<f64>,
    likelihoods: Vec<[f32; 3]>,
}

impl MarkerLikelihoods {
    /// An empty table for `samples` samples.
    #[must_use]
    pub fn new(samples: usize) -> Self {
        Self {
            samples,
            pooled: Vec::new(),
            likelihoods: Vec::new(),
        }
    }

    /// Adds a marker: its pooled frequency and one likelihood triple a sample, in sample order.
    ///
    /// # Panics
    ///
    /// When `pooled` is not inside `(0, 1)` or `row` does not hold one triple a sample.
    pub fn push(&mut self, pooled: f64, row: &[[f32; 3]]) {
        assert!(
            pooled > 0.0 && pooled < 1.0,
            "a pooled frequency inside (0, 1)"
        );
        assert_eq!(row.len(), self.samples, "one likelihood triple a sample");
        self.pooled.push(pooled);
        self.likelihoods.extend_from_slice(row);
    }

    #[must_use]
    pub fn samples(&self) -> usize {
        self.samples
    }

    #[must_use]
    pub fn markers(&self) -> usize {
        self.pooled.len()
    }

    #[must_use]
    pub fn pooled(&self, marker: usize) -> f64 {
        self.pooled[marker]
    }

    /// One marker's triples, one a sample.
    #[must_use]
    pub fn of_marker(&self, marker: usize) -> &[[f32; 3]] {
        &self.likelihoods[marker * self.samples..(marker + 1) * self.samples]
    }

    /// How many markers each sample has reads at (likelihoods that are not all equal).
    #[must_use]
    pub fn markers_with_reads(&self) -> Vec<usize> {
        let mut counts = vec![0; self.samples];
        for marker in 0..self.markers() {
            for (count, likelihood) in counts.iter_mut().zip(self.of_marker(marker)) {
                if likelihood[0] != likelihood[1] || likelihood[1] != likelihood[2] {
                    *count += 1;
                }
            }
        }
        counts
    }

    /// **How many markers each sample's reads say something about its inbreeding at**: those where
    /// its heterozygote's likelihood is not the mean of its two homozygotes'.
    ///
    /// Where it is the mean, the likelihood of the reads under the inbreeding prior,
    /// `(1−F)·[L(0)q² + L(1)·2pq + L(2)p²] + F·[L(0)q + L(2)p]`, has the same value in both brackets,
    /// so does not depend on `F`. That is so at every marker with one read (the read is equally
    /// likely from either copy of a heterozygote) and with none; with two or more reads it is not.
    /// The margin, a thousandth of the triple's largest, is far above `f32` rounding and far below
    /// the quarter a second read opens.
    #[must_use]
    pub fn markers_informative_about_inbreeding(&self) -> Vec<usize> {
        let mut counts = vec![0; self.samples];
        for marker in 0..self.markers() {
            for (count, l) in counts.iter_mut().zip(self.of_marker(marker)) {
                let largest = l[0].max(l[1]).max(l[2]);
                if (l[1] - 0.5 * (l[0] + l[2])).abs() > 1e-3 * largest {
                    *count += 1;
                }
            }
        }
        counts
    }

    /// The same markers for `samples` only, in that order.
    #[must_use]
    pub fn of_samples(&self, samples: &[usize]) -> Self {
        let mut out = Self::new(samples.len());
        let mut row = Vec::with_capacity(samples.len());
        for marker in 0..self.markers() {
            let all = self.of_marker(marker);
            row.clear();
            row.extend(samples.iter().map(|&s| all[s]));
            out.push(self.pooled[marker], &row);
        }
        out
    }

    /// Each sample's expected copies of the allele at `marker` under Hardy–Weinberg at the pooled
    /// frequency, written over `out`.
    pub fn dosages(&self, marker: usize, out: &mut [f64]) {
        let p = self.pooled[marker];
        let prior = [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p];
        for (slot, likelihood) in out.iter_mut().zip(self.of_marker(marker)) {
            let weights = [
                f64::from(likelihood[0]) * prior[0],
                f64::from(likelihood[1]) * prior[1],
                f64::from(likelihood[2]) * prior[2],
            ];
            let total = weights[0] + weights[1] + weights[2];
            *slot = if total > 0.0 {
                (weights[1] + 2.0 * weights[2]) / total
            } else {
                2.0 * p
            };
        }
    }
}

/// How the groups are fitted.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupFitConfig {
    /// The most axes kept, so at most one more group: bounds the cost of the EM.
    pub max_axes: usize,
    /// How far above Wigner's edge `2s√N` an eigenvalue must stand to be an axis. **1.5, not 1.0**
    /// (owner, 2026-12-10): 1.0 found three groups at F_ST 0.25 in cohorts of 15 and 20 that 1.5
    /// missed, but the goal is groups different enough to change the prior, not every split that
    /// can be detected (`cohort_groups_prior.md` §11.2).
    pub noise_margin: f64,
    /// **Fewer samples than this give one group without looking: 15** (owner, 2026-12-10). At 10
    /// samples, groups found at F_ST 0.25 gained no true heterozygotes at 3x and gave one outbred
    /// sample an inbreeding coefficient of 0.33: a group of about five shallow samples gives too
    /// noisy a frequency (`cohort_groups_prior.md` §11.2).
    pub min_samples: usize,
    /// Fewer markers than this give one group.
    pub min_markers: usize,
    /// **A sample with reads at fewer markers than this does not place the groups**: it is left
    /// out of the axes and the hard groups, does not count towards `min_samples`, and starts the
    /// share fit at the cohort's group proportions, which its few reads then move little. Left in,
    /// a sample with no reads sits at the centre of the axes, lowers the noise edge, and is handed
    /// whichever group k-means puts it in — a confident share in an arbitrary group.
    pub min_markers_with_reads: usize,
    /// The EM stops after this many rounds…
    pub max_rounds: u32,
    /// …or once a round raises the log-likelihood by less than this fraction of itself.
    pub tolerance: f64,
    /// k-means seedings tried; the best is kept.
    pub kmeans_starts: usize,
    /// **A pair of groups is kept apart only where its F_ST is at least this many times its
    /// break-even** ([`separation`]); below it, the two are merged. One is where separate
    /// frequencies start to give a closer prior than a merged one.
    pub split_margin: f64,
    /// How many segments the caller cuts the genome into, keeping one marker in each
    /// ([`thinning`]). Not read here.
    pub segments: u64,
}

impl Default for GroupFitConfig {
    fn default() -> Self {
        Self {
            max_axes: 6,
            noise_margin: 1.5,
            min_samples: 15,
            min_markers: 100,
            min_markers_with_reads: 50,
            max_rounds: 500,
            tolerance: 1e-6,
            kmeans_starts: 20,
            split_margin: 1.0,
            segments: 5_000,
        }
    }
}

/// Why a cohort was given one group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OneGroupReason {
    /// Fewer samples with reads at enough markers to place the groups
    /// ([`GroupFitConfig::min_markers_with_reads`]) than [`GroupFitConfig::min_samples`].
    TooFewSamples {
        samples: usize,
        needed: usize,
    },
    TooFewMarkers {
        markers: usize,
        needed: usize,
    },
    /// The likelihoods are diploid; a run at another ploidy is not fitted.
    NotDiploid {
        ploidy: u8,
    },
    NoAxisAboveNoise,
    /// Groups were found, and merged into one because they differ too little to give their samples
    /// a better prior than the pooled one ([`GroupFitConfig::split_margin`]).
    GroupsTooAlike,
}

impl std::fmt::Display for OneGroupReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::TooFewSamples { samples: 1, needed } => write!(
                f,
                "one sample with reads enough to place the groups, and the fit needs {needed}"
            ),
            Self::TooFewSamples { samples, needed } => write!(
                f,
                "{samples} samples with reads enough to place the groups, and the fit needs \
                 {needed}"
            ),
            Self::TooFewMarkers { markers, needed } => {
                write!(f, "{markers} markers, and the fit needs {needed}")
            }
            Self::NotDiploid { ploidy } => {
                write!(
                    f,
                    "ploidy {ploidy}; groups are fitted for diploid runs only"
                )
            }
            Self::NoAxisAboveNoise => {
                write!(f, "no axis of variation stands above the noise")
            }
            Self::GroupsTooAlike => write!(
                f,
                "the groups found differ too little to give their samples a better prior than \
                 the pooled one"
            ),
        }
    }
}

/// What the fit found.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupFit {
    /// Markers the fit was given; `None` where it stopped before choosing any.
    pub markers: Option<usize>,
    /// The Wigner rule's eigenvalues and edge; `None` where the fit stopped before computing them.
    pub axes: Option<AxesAboveNoise>,
    /// How far apart the final groups are; where the groups were merged into one, the last two's.
    /// Empty where no shares were fitted.
    pub pairs: Vec<GroupPair>,
    /// How many times two groups were merged.
    pub merged: usize,
    pub outcome: GroupOutcome,
}

#[derive(Debug, Clone, PartialEq)]
pub enum GroupOutcome {
    OneGroup(OneGroupReason),
    Groups {
        membership: GroupMembership,
        /// The EM's rounds, and whether it stopped because the log-likelihood stopped rising.
        rounds: u32,
        converged: bool,
        /// **Each sample's inbreeding coefficient against its groups' frequencies**
        /// ([`inbreeding`]), in sample order: its posterior mean under the prior the cohort's
        /// likelihoods give.
        inbreeding: Vec<inbreeding::SampleInbreeding>,
    },
}

impl GroupFit {
    /// A fit stopped before looking, for `reason`.
    #[must_use]
    pub fn one_group(markers: Option<usize>, reason: OneGroupReason) -> Self {
        Self {
            markers,
            axes: None,
            pairs: Vec::new(),
            merged: 0,
            outcome: GroupOutcome::OneGroup(reason),
        }
    }

    /// The membership, where there is more than one group.
    #[must_use]
    pub fn membership(&self) -> Option<&GroupMembership> {
        match &self.outcome {
            GroupOutcome::Groups { membership, .. } => Some(membership),
            GroupOutcome::OneGroup(_) => None,
        }
    }

    /// How many groups: one where none was found.
    #[must_use]
    pub fn group_count(&self) -> usize {
        self.membership().map_or(1, GroupMembership::group_count)
    }
}

/// **The order to number `groups` groups in**, `order[new] = old`: by each group's allele
/// frequency summed over the markers, lowest first. One number a group, so the order is a total
/// one; two distinct groups' sums differ by far more than the last bits a different order of the
/// samples moves them by.
fn order_by_frequencies(frequencies: &[f64], groups: usize) -> Vec<usize> {
    let mut sums = vec![0.0; groups];
    for row in frequencies.chunks(groups) {
        for (sum, frequency) in sums.iter_mut().zip(row) {
            *sum += frequency;
        }
    }
    let mut order: Vec<usize> = (0..groups).collect();
    order.sort_by(|&a, &b| sums[a].total_cmp(&sums[b]));
    order
}

/// **The cohort's genetic groups and each sample's shares**, from `table`.
#[must_use]
pub fn fit_genetic_groups(table: &MarkerLikelihoods, config: &GroupFitConfig) -> GroupFit {
    let markers = table.markers();
    if markers < config.min_markers {
        return GroupFit::one_group(
            Some(markers),
            OneGroupReason::TooFewMarkers {
                markers,
                needed: config.min_markers,
            },
        );
    }
    let with_reads = table.markers_with_reads();
    let placing: Vec<usize> = (0..table.samples())
        .filter(|&s| with_reads[s] >= config.min_markers_with_reads)
        .collect();
    if placing.len() < config.min_samples {
        return GroupFit::one_group(
            Some(markers),
            OneGroupReason::TooFewSamples {
                samples: placing.len(),
                needed: config.min_samples,
            },
        );
    }
    // The axes and the hard groups from the samples with reads enough to place them.
    let placed = if placing.len() == table.samples() {
        None
    } else {
        Some(table.of_samples(&placing))
    };
    let placing_table = placed.as_ref().unwrap_or(table);
    let samples = placing.len();
    let mut dosages = vec![0.0; samples];
    let matrix = similarity::similarity_matrix(samples, markers, |marker, row| {
        placing_table.dosages(marker, &mut dosages);
        similarity::centre_and_scale(placing_table.pooled(marker), &dosages, row);
    });
    let axes = axes::axes_above_noise(&matrix, samples, config.max_axes, config.noise_margin);
    let kept = axes.kept();
    if kept == 0 {
        return GroupFit {
            markers: Some(markers),
            axes: Some(axes),
            pairs: Vec::new(),
            merged: 0,
            outcome: GroupOutcome::OneGroup(OneGroupReason::NoAxisAboveNoise),
        };
    }
    let mut groups = kept + 1;
    let mut points = vec![0.0; samples * kept];
    for (axis, vector) in axes.vectors.iter().enumerate() {
        let scale = axes.leading_eigenvalues[axis].max(0.0).sqrt();
        for (sample, x) in vector.iter().enumerate() {
            points[sample * kept + axis] = x * scale;
        }
    }
    let hard = kmeans::kmeans(&points, kept, groups, config.kmeans_starts);
    let mut start = vec![None; table.samples()];
    for (&sample, &group) in placing.iter().zip(&hard) {
        start[sample] = Some(group);
    }
    let mut merged = 0;
    let (mut fit, mut pairs) = loop {
        let fit =
            admixture::fit_admixture(table, &start, groups, config.max_rounds, config.tolerance);
        let pairs = separation::group_pairs(table, &fit.shares, &fit.frequencies, groups);
        let closest = pairs
            .iter()
            .min_by(|a, b| a.over_break_even().total_cmp(&b.over_break_even()))
            .expect("at least two groups");
        if closest.over_break_even() >= config.split_margin {
            break (fit, pairs);
        }
        merged += 1;
        if groups == 2 {
            return GroupFit {
                markers: Some(markers),
                axes: Some(axes),
                pairs,
                merged,
                outcome: GroupOutcome::OneGroup(OneGroupReason::GroupsTooAlike),
            };
        }
        // The closer pair's starting members become one group, the last group takes the freed
        // number, and the shares are refitted from there.
        let [keep, gone] = closest.groups;
        for slot in start.iter_mut().flatten() {
            if *slot == gone {
                *slot = keep;
            } else if *slot == groups - 1 {
                *slot = gone;
            }
        }
        groups -= 1;
    };
    // **The groups are numbered by their frequencies, not by the order the samples came in.**
    // k-means starts from samples in the run's order, so the same cohort listed another way found
    // the same groups under other numbers, and the parameters file's membership columns and pairs'
    // F_ST came out permuted (review `genetic_groups_2026-12-21.md`, test B2).
    let order = order_by_frequencies(&fit.frequencies, groups);
    if order.iter().enumerate().any(|(new, &old)| new != old) {
        fit.shares = fit
            .shares
            .chunks(groups)
            .flat_map(|row| order.iter().map(|&old| row[old]))
            .collect();
        fit.frequencies = fit
            .frequencies
            .chunks(groups)
            .flat_map(|row| order.iter().map(|&old| row[old]))
            .collect();
        pairs = separation::group_pairs(table, &fit.shares, &fit.frequencies, groups);
    }
    // **Four decimals**: a share is an estimate from a few thousand markers, and the digits past
    // the fourth are noise a reader of the parameters file would have to look past. Rounding moves
    // a row's sum by at most `groups × 0.00005`, inside the tolerance a membership allows.
    let rows: Vec<Vec<f64>> = fit
        .shares
        .chunks(groups)
        .map(|row| {
            row.iter()
                .map(|share| (share * 1e4).round() / 1e4)
                .collect()
        })
        .collect();
    // **Each group's F_ST rounded as the parameters file writes it** (three decimals,
    // `census_fit.rs`), so a run that fits and calls in one go calls as one that reads the file.
    let pair_fst: Vec<f64> = pairs
        .iter()
        .map(|pair| (pair.fst.clamp(0.0, 1.0) * 1e3).round() / 1e3)
        .collect();
    let membership = GroupMembership::try_new(groups, &rows)
        .expect("the EM's shares are fractions summing to one")
        .with_fst_between_groups(&pair_fst)
        .expect("one F_ST a pair of the final groups");
    let inbreeding =
        inbreeding::inbreeding_against_groups(table, &fit.shares, &fit.frequencies, groups);
    GroupFit {
        markers: Some(markers),
        axes: Some(axes),
        pairs,
        merged,
        outcome: GroupOutcome::Groups {
            membership,
            rounds: fit.rounds,
            converged: fit.converged,
            inbreeding,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::float;
    use crate::splitmix::splitmix64;

    /// A deterministic stream of uniform draws.
    struct Draws(u64);

    impl Draws {
        fn uniform(&mut self) -> f64 {
            self.0 = splitmix64(self.0);
            (self.0 >> 11) as f64 / (1_u64 << 53) as f64
        }

        /// A Beta draw by the ratio of two Gamma draws (Marsaglia–Tsang, with the boost for
        /// shapes below one).
        fn beta(&mut self, a: f64, b: f64) -> f64 {
            let x = self.gamma(a);
            let y = self.gamma(b);
            x / (x + y)
        }

        fn gamma(&mut self, shape: f64) -> f64 {
            if shape < 1.0 {
                let u = self.uniform().max(1e-300);
                return self.gamma(shape + 1.0) * float::powf(u, 1.0 / shape);
            }
            let d = shape - 1.0 / 3.0;
            let c = 1.0 / (9.0 * d).sqrt();
            loop {
                let z = self.normal();
                let v = float::powi(1.0 + c * z, 3);
                if v <= 0.0 {
                    continue;
                }
                let u = self.uniform();
                if float::ln(u) < 0.5 * z * z + d - d * v + d * float::ln(v) {
                    return d * v;
                }
            }
        }

        fn normal(&mut self) -> f64 {
            let u = self.uniform().max(1e-300);
            let v = self.uniform();
            (-2.0 * float::ln(u)).sqrt() * float::cos(std::f64::consts::TAU * v)
        }

        fn poisson(&mut self, mean: f64) -> u32 {
            let limit = float::exp(-mean);
            let mut product = self.uniform();
            let mut count = 0;
            while product > limit {
                product *= self.uniform();
                count += 1;
            }
            count
        }
    }

    /// A cohort drawn at the level of read counts, as the report's simulator draws it: each
    /// marker's ancestral frequency from a U-shaped Beta, each group's from it by Balding–Nichols
    /// at `fst`, each sample's two copies from its group, Poisson reads at `depth`, 1% read error.
    /// Only markers whose pooled read share is between 0.05 and 0.95 are kept.
    pub(super) fn drawn_cohort(
        groups: &[usize],
        fst: f64,
        depth: f64,
        markers: usize,
        seed: u64,
    ) -> (MarkerLikelihoods, Vec<usize>) {
        let mut draws = Draws(seed);
        let error = 0.01;
        let truth: Vec<usize> = groups
            .iter()
            .enumerate()
            .flat_map(|(g, &n)| std::iter::repeat_n(g, n))
            .collect();
        let samples = truth.len();
        let mut table = MarkerLikelihoods::new(samples);
        let mut row = vec![[0.0_f32; 3]; samples];
        while table.markers() < markers {
            let ancestral = draws.beta(0.3, 0.3).clamp(0.005, 0.995);
            let frequencies: Vec<f64> = (0..groups.len())
                .map(|_| {
                    if fst <= 0.0 {
                        ancestral
                    } else {
                        let a = ancestral * (1.0 - fst) / fst;
                        let b = (1.0 - ancestral) * (1.0 - fst) / fst;
                        draws.beta(a, b)
                    }
                })
                .collect();
            let (mut alt_total, mut depth_total) = (0_u32, 0_u32);
            for (i, &g) in truth.iter().enumerate() {
                let copies = u32::from(draws.uniform() < frequencies[g])
                    + u32::from(draws.uniform() < frequencies[g]);
                let share = match copies {
                    0 => error,
                    1 => 0.5,
                    _ => 1.0 - error,
                };
                let n = draws.poisson(depth);
                let k = (0..n).filter(|_| draws.uniform() < share).count() as u32;
                alt_total += k;
                depth_total += n;
                let likelihood =
                    |p: f64| float::powi(p, k as i32) * float::powi(1.0 - p, (n - k) as i32);
                let raw = [likelihood(error), likelihood(0.5), likelihood(1.0 - error)];
                let top = raw.iter().copied().fold(0.0_f64, f64::max);
                row[i] = raw.map(|x| (x / top) as f32);
            }
            let pooled = f64::from(alt_total) / f64::from(depth_total.max(1));
            if (0.05..=0.95).contains(&pooled) {
                table.push(pooled, &row);
            }
        }
        (table, truth)
    }

    /// Whether every sample's largest share falls in the group of its true group-mates and of no
    /// one else.
    fn recovers(fit: &GroupFit, truth: &[usize]) -> bool {
        let Some(membership) = fit.membership() else {
            return false;
        };
        let largest: Vec<usize> = (0..truth.len())
            .map(|i| {
                let row = membership.shares_of(i);
                (0..row.len())
                    .max_by(|&a, &b| row[a].total_cmp(&row[b]))
                    .expect("at least two groups")
            })
            .collect();
        (0..truth.len())
            .all(|i| (0..truth.len()).all(|j| (largest[i] == largest[j]) == (truth[i] == truth[j])))
    }

    #[test]
    fn three_distinct_groups_at_three_reads_are_found() {
        let (table, truth) = drawn_cohort(&[20, 16, 12], 0.25, 3.0, 3000, 11);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(
            fit.group_count(),
            3,
            "{:?}",
            fit.axes.as_ref().map(|a| &a.leading_eigenvalues)
        );
        assert!(
            recovers(&fit, &truth),
            "each sample's largest share in its own group"
        );
        let GroupOutcome::Groups { converged, .. } = fit.outcome else {
            unreachable!()
        };
        assert!(converged);
    }

    #[test]
    fn outbred_samples_in_groups_measure_outbred_against_their_groups() {
        // Pooled, three groups at F_ST 0.25 look inbred by about the F_ST; against their own
        // groups' frequencies they are outbred.
        let (table, _) = drawn_cohort(&[20, 16, 12], 0.25, 3.0, 3000, 11);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        let GroupOutcome::Groups { inbreeding, .. } = &fit.outcome else {
            panic!("three groups")
        };
        let coefficients: Vec<f64> = inbreeding.iter().map(|f| f.coefficient).collect();
        let mean = coefficients.iter().sum::<f64>() / coefficients.len() as f64;
        assert!(mean < 0.05, "mean {mean}: {coefficients:?}");
    }

    #[test]
    fn a_sample_without_reads_gets_the_cohorts_proportions_not_a_group() {
        let (drawn, truth) = drawn_cohort(&[20, 16, 12], 0.25, 3.0, 3000, 11);
        let mut table = MarkerLikelihoods::new(drawn.samples());
        for marker in 0..drawn.markers() {
            let mut row = drawn.of_marker(marker).to_vec();
            row[0] = [1.0; 3];
            table.push(drawn.pooled(marker), &row);
        }
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(fit.group_count(), 3);
        let membership = fit.membership().expect("three groups");
        let mut shares = membership.shares_of(0).to_vec();
        shares.sort_by(|a, b| b.total_cmp(a));
        for (share, proportion) in shares.iter().zip([20.0 / 47.0, 16.0 / 47.0, 11.0 / 47.0]) {
            assert!(
                (share - proportion).abs() < 0.03,
                "{shares:?}: the cohort's proportions among the placed samples"
            );
        }
        // Every other sample is still placed in its own group.
        let largest = |i: usize| {
            let row = membership.shares_of(i);
            (0..3)
                .max_by(|&a, &b| row[a].total_cmp(&row[b]))
                .expect("three")
        };
        for i in 1..truth.len() {
            for j in 1..truth.len() {
                assert_eq!(largest(i) == largest(j), truth[i] == truth[j]);
            }
        }
    }

    #[test]
    fn one_population_is_one_group() {
        let (table, _) = drawn_cohort(&[48], 0.0, 3.0, 3000, 12);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(
            fit.outcome,
            GroupOutcome::OneGroup(OneGroupReason::NoAxisAboveNoise),
            "{:?}",
            fit.axes
                .as_ref()
                .map(|a| (&a.leading_eigenvalues, a.noise_edge))
        );
    }

    #[test]
    fn groups_too_alike_to_change_the_prior_are_merged_into_one() {
        // Three groups of 16 at F_ST 0.02 and 3x: the Wigner rule finds axes, but each pair sits
        // below its break-even (about 0.05 at this size and depth).
        let (table, _) = drawn_cohort(&[16, 16, 16], 0.02, 3.0, 5000, 21);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(
            fit.outcome,
            GroupOutcome::OneGroup(OneGroupReason::GroupsTooAlike)
        );
        assert_eq!(fit.merged, 2);
        assert!(fit.pairs[0].over_break_even() < 1.0, "{:?}", fit.pairs);
    }

    #[test]
    fn a_small_cohort_or_few_markers_is_one_group_without_looking() {
        let (table, _) = drawn_cohort(&[3, 3], 0.25, 3.0, 500, 13);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(
            fit.outcome,
            GroupOutcome::OneGroup(OneGroupReason::TooFewSamples {
                samples: 6,
                needed: 15
            })
        );
        let (table, _) = drawn_cohort(&[10, 10], 0.25, 3.0, 50, 14);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        assert_eq!(
            fit.outcome,
            GroupOutcome::OneGroup(OneGroupReason::TooFewMarkers {
                markers: 50,
                needed: 100
            })
        );
    }

    #[test]
    fn the_answer_is_the_same_at_any_number_of_threads() {
        // 80 samples, so the axes go through the Krylov solver too.
        let (table, _) = drawn_cohort(&[40, 40], 0.1, 3.0, 1500, 15);
        let at = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("a pool")
                .install(|| fit_genetic_groups(&table, &GroupFitConfig::default()))
        };
        let one = at(1);
        assert_eq!(one.group_count(), 2);
        assert_eq!(one, at(4));
    }

    /// A cohort whose samples are read at their own depths, `depths[i]` reads a marker on average,
    /// and inbred at their own coefficients, `inbreeding[i]`; otherwise drawn as [`drawn_cohort`]
    /// draws one at F_ST `fst` above zero.
    fn drawn_cohort_with_depths(
        truth: &[usize],
        groups: usize,
        fst: f64,
        depths: &[f64],
        inbreeding: &[f64],
        markers: usize,
        seed: u64,
    ) -> MarkerLikelihoods {
        let mut draws = Draws(seed);
        let error = 0.01;
        let samples = truth.len();
        let mut table = MarkerLikelihoods::new(samples);
        let mut row = vec![[0.0_f32; 3]; samples];
        while table.markers() < markers {
            let ancestral = draws.beta(0.3, 0.3).clamp(0.005, 0.995);
            let frequencies: Vec<f64> = (0..groups)
                .map(|_| {
                    let a = ancestral * (1.0 - fst) / fst;
                    let b = (1.0 - ancestral) * (1.0 - fst) / fst;
                    draws.beta(a, b)
                })
                .collect();
            let (mut alt_total, mut depth_total) = (0_u32, 0_u32);
            for (i, &g) in truth.iter().enumerate() {
                let p = frequencies[g];
                // An outbred sample draws no number for its inbreeding, so it draws as it did
                // before samples could be inbred.
                let copies = if inbreeding[i] > 0.0 && draws.uniform() < inbreeding[i] {
                    2 * u32::from(draws.uniform() < p)
                } else {
                    u32::from(draws.uniform() < p) + u32::from(draws.uniform() < p)
                };
                let n = draws.poisson(depths[i]);
                let k = (0..n)
                    .filter(|_| draws.uniform() < read_share(copies, error))
                    .count() as u32;
                alt_total += k;
                depth_total += n;
                row[i] = binomial_likelihoods(k, n, error);
            }
            let pooled = f64::from(alt_total) / f64::from(depth_total.max(1));
            if (0.05..=0.95).contains(&pooled) {
                table.push(pooled, &row);
            }
        }
        table
    }

    fn read_share(copies: u32, error: f64) -> f64 {
        match copies {
            0 => error,
            1 => 0.5,
            _ => 1.0 - error,
        }
    }

    /// `k` reads on the allele among `n`, under zero, one and two copies, scaled to a largest of 1.
    fn binomial_likelihoods(k: u32, n: u32, error: f64) -> [f32; 3] {
        let likelihood = |p: f64| float::powi(p, k as i32) * float::powi(1.0 - p, (n - k) as i32);
        let raw = [0, 1, 2].map(|c| likelihood(read_share(c, error)));
        let top = raw.iter().copied().fold(0.0_f64, f64::max);
        raw.map(|x| (x / top) as f32)
    }

    #[test]
    fn a_marker_says_something_about_inbreeding_only_with_two_or_more_reads() {
        let mut table = MarkerLikelihoods::new(1);
        for (k, n) in [
            (0, 0),
            (0, 1),
            (1, 1),
            (0, 2),
            (1, 2),
            (2, 2),
            (0, 30),
            (15, 30),
        ] {
            table.push(0.5, &[binomial_likelihoods(k, n, 0.01)]);
        }
        assert_eq!(table.markers_with_reads(), vec![7]);
        assert_eq!(table.markers_informative_about_inbreeding(), vec![5]);
    }

    /// Three groups at F_ST 0.25 of 16 samples each at 3x, and twelve more samples of group 0,
    /// four each at 0.5x, 0.2x and 0.05x, on 5,000 markers, each sample inbred at `inbreeding(i)`;
    /// each sample's (coefficient, standard error), in sample order.
    fn coefficients_with_shallow_samples(inbreeding: impl Fn(usize) -> f64) -> Vec<(f64, f64)> {
        let mut truth: Vec<usize> = (0..48).map(|i| i / 16).collect();
        truth.extend(std::iter::repeat_n(0, 12));
        let depths: Vec<f64> = (0..60)
            .map(|i| match i {
                0..48 => 3.0,
                48..52 => 0.5,
                52..56 => 0.2,
                _ => 0.05,
            })
            .collect();
        let f: Vec<f64> = (0..60).map(inbreeding).collect();
        let table = drawn_cohort_with_depths(&truth, 3, 0.25, &depths, &f, 5000, 61);
        let fit = fit_genetic_groups(&table, &GroupFitConfig::default());
        let GroupOutcome::Groups { inbreeding, .. } = &fit.outcome else {
            panic!("groups expected: {:?}", fit.outcome)
        };
        let out: Vec<(f64, f64)> = inbreeding
            .iter()
            .map(|f| (f.coefficient, f.standard_error))
            .collect();
        let rounded: Vec<String> = out[44..]
            .iter()
            .map(|(f, se)| format!("{f:.3} ± {se:.3}"))
            .collect();
        println!("last four 3x samples, then 0.5x, 0.2x, 0.05x: {rounded:?}");
        out
    }

    /// **An outbred shallow sample is not measured as inbred.** Each sample's own maximum put the
    /// 0.2x samples at F 0.29, 0.25, 0 and 0.18 and one 0.05x sample at 0.99 (review,
    /// 2026-12-21); under the cohort's prior every sample comes out below 0.02.
    #[test]
    fn outbred_shallow_samples_take_the_cohorts_outbred_coefficient() {
        let measured = coefficients_with_shallow_samples(|_| 0.0);
        for (i, (f, _)) in measured.iter().enumerate() {
            assert!(*f < 0.05, "sample {i}: {f}");
        }
    }

    /// **Nor an inbred one as outbred**: every sample drawn at F 0.9, and every shallow one, the 0.05x
    /// samples included, comes out within 0.01 of it. The 3x samples average within 0.01 of it too;
    /// one of them, sample 31, comes out at 0.86 ± 0.016 from its own reads, which show both alleles
    /// at 252 of its markers with two or more reads where the other 3x samples show 182 to 218.
    #[test]
    fn inbred_shallow_samples_take_the_cohorts_inbred_coefficient() {
        let measured = coefficients_with_shallow_samples(|_| 0.9);
        for (i, (f, _)) in measured.iter().enumerate().skip(48) {
            assert!((f - 0.9).abs() < 0.01, "sample {i}: {f}");
        }
        let deep = measured[..48].iter().map(|(f, _)| f).sum::<f64>() / 48.0;
        assert!((deep - 0.9).abs() < 0.01, "{deep}");
    }

    /// **Selfers beside outcrossers**: alternate samples at F 0.9 and 0. The prior has mass at
    /// both, so a sample whose reads can tell the two apart — every one at 0.5x and 0.2x here —
    /// comes out at its own; at 0.05x, with four or five markers holding two reads, they cannot,
    /// and the coefficient lands between with a standard error that says so.
    #[test]
    fn a_mixed_cohorts_shallow_samples_land_on_their_own_kind_where_reads_allow() {
        let truth = |i: usize| if i.is_multiple_of(2) { 0.9 } else { 0.0 };
        let measured = coefficients_with_shallow_samples(truth);
        for (i, (f, _)) in measured.iter().enumerate().take(56) {
            assert!((f - truth(i)).abs() < 0.1, "sample {i}: {f}");
        }
        for (i, (_, se)) in measured.iter().enumerate().skip(56) {
            assert!(*se > 0.2, "sample {i}: standard error {se}");
        }
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
    mod review_2026_12_25 {
        use super::*;

        /// **A sample's expected copies of the allele at a marker, by hand**, at a pooled
        /// frequency of 0.3: with no reads `2p` = 0.6; with reads only a heterozygote explains,
        /// 1; with reads that leave the reference homozygote and the heterozygote equally
        /// likely, `2pq / (q² + 2pq)` = 0.42/0.91. And **what counts as reads**: a triple whose
        /// last entry alone differs is one with reads; a heterozygote likelihood within a
        /// thousandth of the homozygotes' mean says nothing about inbreeding, a quarter does.
        #[test]
        fn dosages_and_the_counts_of_markers_are_the_ones_worked_by_hand() {
            let mut table = MarkerLikelihoods::new(4);
            table.push(0.3, &[[1.0; 3], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 0.5]]);
            let mut dosages = [0.0; 4];
            table.dosages(0, &mut dosages);
            let want = [0.6, 1.0, 0.42 / 0.91, (0.42 + 2.0 * 0.5 * 0.09) / (0.49 + 0.42 + 0.5 * 0.09)];
            for (got, want) in dosages.iter().zip(want) {
                assert!((got - want).abs() < 1e-12, "{dosages:?} against {want}");
            }
            assert_eq!(table.markers_with_reads(), [0, 1, 1, 1]);
            table.push(0.3, &[[1.0, 0.5004, 0.0], [1.0, 0.25, 0.0], [1.0, 0.5, 0.0], [0.2, 0.2, 0.2]]);
            assert_eq!(table.markers_informative_about_inbreeding(), [0, 2, 1, 1]);
        }
    }
}

#[cfg(test)]
mod separation_probe {
    use super::tests::drawn_cohort;
    use super::*;

    #[test]
    #[ignore = "a measurement, printed"]
    fn pair_fst_against_break_even() {
        for &(sizes, depth) in &[
            (&[16_usize, 16, 16][..], 3.0),
            (&[16, 16, 16][..], 10.0),
            (&[50, 50, 50][..], 3.0),
            (&[5, 5, 5][..], 3.0),
        ] {
            for fst in [0.0, 0.01, 0.02, 0.05, 0.10, 0.25] {
                let (table, truth) = drawn_cohort(sizes, fst, depth, 5000, 21);
                let start: Vec<Option<usize>> = truth.iter().map(|&g| Some(g)).collect();
                let fit = admixture::fit_admixture(&table, &start, sizes.len(), 500, 1e-6);
                let pairs = separation::group_pairs(&table, &fit.shares, &fit.frequencies, 3);
                let full = fit_genetic_groups(&table, &GroupFitConfig::default());
                println!(
                    "sizes {sizes:?} depth {depth} fst {fst}: {} | fitted groups {} merged {}",
                    pairs
                        .iter()
                        .map(|p| format!("{:.3}/{:.3}", p.fst, p.break_even))
                        .collect::<Vec<_>>()
                        .join(" "),
                    full.group_count(),
                    full.merged
                );
            }
        }
    }
}

#[cfg(test)]
mod margin_probe {
    use super::tests::drawn_cohort;
    use super::*;

    #[test]
    #[ignore = "a measurement, printed"]
    fn groups_invented_without_structure() {
        for &n in &[10_usize, 15, 20, 30, 48] {
            for margin in [1.5, 1.0] {
                let config = GroupFitConfig {
                    noise_margin: margin,
                    ..GroupFitConfig::default()
                };
                let (mut axes_found, mut kept) = (0, 0);
                for seed in 0..20 {
                    let (table, _) = drawn_cohort(&[n], 0.0, 3.0, 2000, 100 + seed);
                    let fit = fit_genetic_groups(&table, &config);
                    if fit.axes.as_ref().is_some_and(|a| a.kept() > 0) {
                        axes_found += 1;
                    }
                    if fit.group_count() > 1 {
                        kept += 1;
                    }
                }
                println!(
                    "n {n} margin {margin}: axes in {axes_found}/20, groups kept in {kept}/20"
                );
            }
        }
    }

    /// The fit of `table` with its samples listed in `order`.
    fn fitted_in_order(table: &MarkerLikelihoods, order: &[usize]) -> GroupFit {
        fit_genetic_groups(&table.of_samples(order), &GroupFitConfig::default())
    }

    /// The largest difference between two fits' shares, sample by sample, with fit `b`'s samples in
    /// `order` and its groups matched to `a`'s by least total difference; `None` where the group
    /// counts differ.
    fn largest_share_difference(a: &GroupFit, b: &GroupFit, order: &[usize]) -> Option<f64> {
        if a.group_count() != b.group_count() {
            return None;
        }
        let (Some(ma), Some(mb)) = (a.membership(), b.membership()) else {
            return Some(0.0);
        };
        let groups = ma.group_count();
        let samples = order.len();
        // b's row for a's sample s is at the position of s in `order`.
        let mut position = vec![0; samples];
        for (at, &s) in order.iter().enumerate() {
            position[s] = at;
        }
        let mut used = vec![false; groups];
        let mut matched = vec![0; groups];
        for (g, slot) in matched.iter_mut().enumerate() {
            let h = (0..groups)
                .filter(|&h| !used[h])
                .min_by(|&x, &y| {
                    let d = |h: usize| -> f64 {
                        (0..samples)
                            .map(|s| (ma.shares_of(s)[g] - mb.shares_of(position[s])[h]).abs())
                            .sum()
                    };
                    d(x).total_cmp(&d(y))
                })
                .unwrap();
            used[h] = true;
            *slot = h;
        }
        Some(
            (0..samples)
                .flat_map(|s| {
                    let matched = &matched;
                    let position = &position;
                    (0..groups).map(move |g| {
                        (ma.shares_of(s)[g] - mb.shares_of(position[s])[matched[g]]).abs()
                    })
                })
                .fold(0.0, f64::max),
        )
    }

    #[test]
    fn the_same_cohort_in_another_order_gets_the_same_groups() {
        let mut differences = Vec::new();
        for (sizes, fst, seed) in [
            (&[20_usize, 16, 12][..], 0.25, 11_u64),
            (&[16, 16, 16][..], 0.05, 21),
            (&[40, 40][..], 0.10, 15),
            (&[30, 10, 8][..], 0.04, 31),
        ] {
            let (table, _) = drawn_cohort(sizes, fst, 3.0, 3000, seed);
            let n = table.samples();
            let identity: Vec<usize> = (0..n).collect();
            let reversed: Vec<usize> = (0..n).rev().collect();
            // A fixed shuffle: multiply by a unit modulo n.
            let step = (1..n)
                .find(|s| (n % s != 0) && gcd(*s, n) == 1 && *s > n / 3)
                .unwrap();
            let shuffled: Vec<usize> = (0..n).map(|i| (i * step + 7) % n).collect();
            let base = fitted_in_order(&table, &identity);
            for (name, order) in [("reversed", &reversed), ("shuffled", &shuffled)] {
                let other = fitted_in_order(&table, order);
                let diff = largest_share_difference(&base, &other, order);
                println!(
                    "{sizes:?} fst {fst}: {name}: groups {} vs {}, merged {} vs {}, largest share difference {diff:?}, pairs {:?} vs {:?}",
                    base.group_count(),
                    other.group_count(),
                    base.merged,
                    other.merged,
                    base.membership().map(|m| m.fst_between_groups().to_vec()),
                    other.membership().map(|m| m.fst_between_groups().to_vec()),
                );
                differences.push((sizes.to_vec(), name, diff));
            }
        }
        assert!(
            differences.iter().all(|(_, _, d)| *d == Some(0.0)),
            "{differences:?}"
        );
    }

    fn gcd(a: usize, b: usize) -> usize {
        if b == 0 { a } else { gcd(b, a % b) }
    }

    #[test]
    fn the_groups_are_numbered_the_same_whatever_the_sample_order() {
        let (table, _) = drawn_cohort(&[20, 16, 12], 0.25, 3.0, 3000, 11);
        let n = table.samples();
        let identity: Vec<usize> = (0..n).collect();
        // A fixed shuffle: i ↦ (17·i + 7) mod 48.
        let shuffled: Vec<usize> = (0..n).map(|i| (i * 17 + 7) % n).collect();
        let base = fitted_in_order(&table, &identity);
        let other = fitted_in_order(&table, &shuffled);
        let (a, b) = (base.membership().unwrap(), other.membership().unwrap());
        // Sample `shuffled[k]` of the base is row `k` of the other.
        let first_row_differing = (0..n).find(|&k| a.shares_of(shuffled[k]) != b.shares_of(k));
        println!(
            "pairs' F_ST {:?} vs {:?}; first row differing: {:?}",
            a.fst_between_groups(),
            b.fst_between_groups(),
            first_row_differing
                .map(|k| (a.shares_of(shuffled[k]).to_vec(), b.shares_of(k).to_vec()))
        );
        assert_eq!(
            first_row_differing, None,
            "each sample's row, group by group"
        );
        assert_eq!(a.fst_between_groups(), b.fst_between_groups());
    }
}
