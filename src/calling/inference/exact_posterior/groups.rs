//! **The exact posterior for a cohort split into genetic groups**: the two-level model of
//! `doc/devel/ng/spec/calling_exact_posterior_groups.md`.
//!
//! A site has one ancestral frequency `p₀` of the alternative allele, with the locus's seed as its
//! prior. Each group's frequency drifts from it: `p_g | p₀ ~ Beta(p₀·c_g, (1 − p₀)·c_g)`, with
//! `c_g = (1 − f_g)/f_g` and `f_g` the group's F_ST from the ancestral population. Given `p₀` the
//! groups are independent, so every integral is over one frequency at a time:
//!
//! ```text
//! E_g(p)   = Π_j m_j(p)^(Q_jg)                         group g's evidence (Q: shares)
//! I_g(p₀)  = ∫ Beta(p; p₀·c_g, (1 − p₀)·c_g) · E_g(p) dp
//! sample i wholly in g:   prior_i(p) ∝ R_g(p) · E_g(p) / m_i(p)
//! R_g(p)   = ∫ Beta(p₀; α_alt, α_ref) · Π_{h≠g} I_h(p₀) · Beta(p; p₀·c_g, (1 − p₀)·c_g) dp₀
//! ```
//!
//! **Exact for a sample wholly in one group** (a share of at least [`WHOLLY_IN_ONE_GROUP`]). A
//! sample with shares in several groups enters each group's evidence raised to its share, and its
//! own prior comes from the first two moments of its mixed frequency `Σ_g Q_g·p_g` (spec §4.2).
//!
//! **Diploid only**: the groups fit refuses any other ploidy, so a split cohort is always diploid.
//!
//! # The points (spec §5)
//!
//! - **Each group's points** follow its evidence alone, under a flat prior on the frequency:
//!   a Newton-located peak with [`PEAK_POINTS`](super::PEAK_POINTS) Gauss–Legendre points, and
//!   [`SCAN_CELLS`](super::SCAN_CELLS) cells kept where some member's curve with its own reads
//!   taken out reaches [`KEEP_TOLERANCE`](super::KEEP_TOLERANCE) of its total. On each end,
//!   `[0, e_g]` and `[1 − e_g, 1]`, the evidence is a straight line between its two values, and
//!   the integral against the drift Beta is exact from the Beta's incomplete moments.
//! - **The ancestral points** follow the seed times every group's `I_g`: the seed's Gauss–Jacobi
//!   ends, a peak found by Newton's method on finite differences (the end masses' derivative in
//!   `p₀` has no closed form), and scan cells kept where the curve, or the curve with any one
//!   group's `I_g` left out, reaches the tolerance.
//!
//! **Nothing allocates once the scratch has grown to the largest locus.**

use super::{
    END_CHROMOSOMES, END_POINTS, END_WIDTH_MAX, KEEP_TOLERANCE, NEWTON_STEPS, PEAK_SIGMAS,
    READ_PROBABILITY_FLOOR, SCAN_CELLS, cell_rule, expit, jacobi_unit, log_beta_kernel, logit,
    peak_rule,
};
use crate::calling::quality::reads_said_nothing;
use crate::float;
use crate::genetic_groups::membership::GROUP_FST_RANGE;
use crate::genetics::{lgamma, regularised_incomplete_beta};
use crate::types::{InbreedingF, LogProb};

/// A sample whose largest share reaches this is wholly in that group (spec §4.2).
pub(crate) const WHOLLY_IN_ONE_GROUP: f64 = 0.999;
/// The step, in `z = logit p₀`, of the finite differences the ancestral peak's Newton steps use.
const ANCESTRAL_STEP: f64 = 1e-3;
/// The most pieces a group's peak is cut into where the drift Beta is narrower than the evidence.
const PEAK_PIECES_MAX: usize = 8;
/// Genotypes at a diploid two-allele site.
const GENOTYPES: usize = 3;
/// Incomplete moments kept at each end: `r = 0..=3`, enough for a straight line times a quadratic.
const MOMENTS: usize = 4;

/// What one sample's row holds, as the caller hands it over.
pub(crate) struct GroupedSampleRow<'a> {
    /// The sample's genotype log-likelihoods, in the genotype table's order.
    pub(crate) log_likelihoods: &'a [LogProb],
    /// Its inbreeding coefficient.
    pub(crate) inbreeding: InbreedingF,
    /// Its share in each group, summing to one.
    pub(crate) shares: &'a [f64],
}

/// One sample's row already arranged by alternative copies, as a diploid locus with more than
/// two alleles hands it over once its minor alleles are taken together
/// (`calling_multiallelic_posterior.md` §3.2).
pub(crate) struct GroupedCopiesRow<'a> {
    /// Likelihoods of 0, 1 and 2 alternative copies (the minor alleles together), on any common
    /// scale.
    pub(crate) likelihood_by_copies: [f64; GENOTYPES],
    /// The likelihood of two alternative copies identical by descent, on that scale.
    pub(crate) all_alternative_by_descent: f64,
    /// Its inbreeding coefficient.
    pub(crate) inbreeding: f64,
    /// Whether the sample's reads said nothing here.
    pub(crate) uninformative: bool,
    /// Its share in each group, summing to one.
    pub(crate) shares: &'a [f64],
}

/// A row's likelihoods by alternative copies, and its all-alternative likelihood under identity
/// by descent.
#[derive(Clone, Copy)]
struct RowLikelihood {
    by_copies: [f64; GENOTYPES],
    all_alternative_by_descent: f64,
}

/// One group's points and everything computed on them at one site.
#[derive(Default, Debug)]
struct GroupPoints {
    /// The rows with a share in this group, and those shares.
    members: Vec<usize>,
    member_shares: Vec<f64>,
    /// `e_g`: the width of each end piece.
    end_width: f64,
    /// One entry a point: its frequency, `ln p` and `ln(1 − p)`.
    frequency: Vec<f64>,
    ln_frequency: Vec<f64>,
    ln_complement: Vec<f64>,
    /// One entry a point: `ln` of its quadrature weight with respect to `dp`, `−∞` where the
    /// point was only scanned.
    log_weight: Vec<f64>,
    /// One entry a point: its weight as a scan point under the flat prior, `−∞` elsewhere.
    scan_log_weight: Vec<f64>,
    /// `points × members`: `ln m_j(p)`.
    log_read_probability: Vec<f64>,
    /// One entry a point: `ln E_g(p) = Σ_j Q_jg · ln m_j(p)`.
    log_evidence: Vec<f64>,
    /// `4 × members`: `ln m_j` at `0`, `e_g`, `1 − e_g` and `1`.
    end_log_read_probability: Vec<f64>,
    /// `ln E_g` at the same four frequencies.
    end_log_evidence: [f64; 4],
    /// `ancestral points × points`: `ln` of the drift Beta's density at each point.
    log_drift: Vec<f64>,
    /// One entry an ancestral point: the drift Beta's incomplete moments on the two ends,
    /// `∫₀^e Beta · p^r` then `∫_{1−e}^1 Beta · (1 − p)^r`, `r = 0..=3`.
    end_moments: Vec<[f64; 2 * MOMENTS]>,
    /// One entry an ancestral point: `ln I_g(p₀)`.
    log_integral: Vec<f64>,
    /// One entry a member: its log total over the evaluated points, for the scan.
    leave_one_out_total: Vec<f64>,
}

/// The per-worker working space, grown to the largest locus and never shrunk.
#[derive(Default, Debug)]
pub(crate) struct GroupedExactPosteriorScratch {
    /// `rows × 3`, by alternative copies: each sample's likelihoods, divided by their largest.
    likelihood: Vec<f64>,
    /// One entry a row: its likelihood of two alternative copies identical by descent, on the
    /// same scale; the homozygote's own entry at a two-allele locus.
    all_alternative_by_descent: Vec<f64>,
    inbreeding: Vec<f64>,
    uninformative: Vec<bool>,
    /// `rows × groups`.
    shares: Vec<f64>,
    /// One entry a row: the group it is wholly in, if any.
    home: Vec<Option<usize>>,
    groups: Vec<GroupPoints>,
    /// One entry a group: `c_g = (1 − f_g)/f_g`.
    drift_concentration: Vec<f64>,
    /// One entry an ancestral point: its frequency, its weight in the integral (`−∞` where only
    /// scanned) and as a scan point, all up to one constant the normalisation removes.
    ancestral_frequency: Vec<f64>,
    ancestral_log_weight: Vec<f64>,
    ancestral_scan_log_weight: Vec<f64>,
    /// Working rows, reused.
    work: Vec<f64>,
    work_second: Vec<f64>,
    /// `rows × genotypes`, in the genotype table's order: the answer.
    posterior: Vec<f64>,
    /// `rows × 2`: expected copies of the reference and the alternative.
    expected_copies: Vec<f64>,
    /// `rows × 3`: each sample's random-mating genotype prior given every other sample,
    /// `[E(1 − p)², E 2p(1 − p), E p²]` over its own frequency with its own reads left out.
    random_mating_prior: Vec<f64>,
    /// The seed's Gauss–Jacobi end rules, which every site of a run shares.
    end_rules: Option<([f64; 2], SeedEndRules)>,
    rows: usize,
}

type SeedEndRules = (
    ([f64; END_POINTS], [f64; END_POINTS]),
    ([f64; END_POINTS], [f64; END_POINTS]),
);

impl GroupedExactPosteriorScratch {
    /// Every sample's posterior over the genotypes of a diploid two-allele locus, in a cohort
    /// split into `drift_fst.len()` groups.
    ///
    /// `alternative_copies[g]` is how many alternative copies genotype `g` of the table carries;
    /// `seed` is `[α_ref, α_alt]`; `drift_fst[g]` is group `g`'s F_ST from the ancestral
    /// population, already inside [`GROUP_FST_RANGE`].
    ///
    /// # Panics
    ///
    /// On fewer than two groups, a seed that is not two positive numbers, no rows, a row whose
    /// widths disagree with the table or the groups, or an F_ST outside its range.
    pub(crate) fn compute<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = GroupedSampleRow<'a>>,
        alternative_copies: &[u32],
        seed: [f64; 2],
        drift_fst: &[f64],
    ) {
        let [alpha_ref, alpha_alt] = seed;
        assert!(
            alpha_ref.is_finite() && alpha_ref > 0.0 && alpha_alt.is_finite() && alpha_alt > 0.0,
            "the seed concentration is two positive numbers, got {seed:?}"
        );
        let group_count = drift_fst.len();
        assert!(
            group_count >= 2,
            "a split cohort has at least two groups, got {group_count}"
        );
        assert_eq!(
            alternative_copies.len(),
            GENOTYPES,
            "a diploid two-allele locus has three genotypes"
        );
        assert!(rows.len() > 0, "a locus is called on at least one sample");
        self.set_drift(drift_fst);
        self.load(rows, alternative_copies, group_count);
        for g in 0..group_count {
            self.place_group_points(g);
        }
        self.place_ancestral_points(alpha_ref, alpha_alt);
        self.fill_posteriors(alternative_copies);
    }

    /// The same computation on rows already arranged by alternative copies, each with its own
    /// all-alternative likelihood under identity by descent. The answer is
    /// [`Self::random_mating_prior`] alone: the posterior and expected copies this also writes
    /// weigh the inbred all-alternative term by the row's last entry, and are not to be read.
    ///
    /// # Panics
    ///
    /// As [`Self::compute`], and on a row whose largest likelihood is not positive and finite.
    pub(crate) fn compute_from_copies<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = GroupedCopiesRow<'a>>,
        seed: [f64; 2],
        drift_fst: &[f64],
    ) {
        let [alpha_ref, alpha_alt] = seed;
        assert!(
            alpha_ref.is_finite() && alpha_ref > 0.0 && alpha_alt.is_finite() && alpha_alt > 0.0,
            "the seed concentration is two positive numbers, got {seed:?}"
        );
        let group_count = drift_fst.len();
        assert!(
            group_count >= 2,
            "a split cohort has at least two groups, got {group_count}"
        );
        assert!(rows.len() > 0, "a locus is called on at least one sample");
        self.set_drift(drift_fst);
        self.clear_rows();
        for row in rows {
            let largest = row
                .likelihood_by_copies
                .iter()
                .copied()
                .fold(row.all_alternative_by_descent, f64::max);
            assert!(
                largest > 0.0 && largest.is_finite(),
                "a row of likelihoods by copies with no positive finite entry"
            );
            self.likelihood
                .extend(row.likelihood_by_copies.iter().map(|l| l / largest));
            self.all_alternative_by_descent
                .push(row.all_alternative_by_descent / largest);
            self.push_row_rest(row.inbreeding, row.uninformative, row.shares, group_count);
        }
        self.finish_rows(group_count);
        for g in 0..group_count {
            self.place_group_points(g);
        }
        self.place_ancestral_points(alpha_ref, alpha_alt);
        self.fill_posteriors(&[0, 1, 2]);
    }

    /// Sample `row`'s random-mating genotype prior given every other sample, by alternative
    /// copies 0, 1, 2. Sums to one.
    pub(crate) fn random_mating_prior(&self, row: usize) -> [f64; GENOTYPES] {
        let r = &self.random_mating_prior[row * GENOTYPES..(row + 1) * GENOTYPES];
        [r[0], r[1], r[2]]
    }

    /// Sample `row`'s posterior, in the genotype table's order.
    pub(crate) fn posterior(&self, row: usize) -> &[f64] {
        &self.posterior[row * GENOTYPES..(row + 1) * GENOTYPES]
    }

    /// Sample `row`'s expected copies of `[reference, alternative]`: zero where its reads said
    /// nothing.
    pub(crate) fn expected_copies(&self, row: usize) -> [f64; 2] {
        [
            self.expected_copies[2 * row],
            self.expected_copies[2 * row + 1],
        ]
    }

    /// How many points each group's integral and the ancestral integral used at the last site.
    #[cfg(test)]
    pub(crate) fn points_used(&self) -> (Vec<usize>, usize) {
        (
            self.groups
                .iter()
                .map(|g| g.log_weight.iter().filter(|w| w.is_finite()).count())
                .collect(),
            self.ancestral_log_weight
                .iter()
                .filter(|w| w.is_finite())
                .count(),
        )
    }

    fn set_drift(&mut self, drift_fst: &[f64]) {
        self.drift_concentration.clear();
        for &f in drift_fst {
            assert!(
                (GROUP_FST_RANGE.0..=GROUP_FST_RANGE.1).contains(&f),
                "a group's F_ST {f} is outside {GROUP_FST_RANGE:?}"
            );
            self.drift_concentration.push((1.0 - f) / f);
        }
    }

    fn clear_rows(&mut self) {
        self.likelihood.clear();
        self.all_alternative_by_descent.clear();
        self.inbreeding.clear();
        self.uninformative.clear();
        self.shares.clear();
        self.home.clear();
    }

    /// A row's inbreeding coefficient, whether its reads said nothing, its shares and its home
    /// group: everything but its likelihoods.
    fn push_row_rest(
        &mut self,
        inbreeding: f64,
        uninformative: bool,
        shares: &[f64],
        group_count: usize,
    ) {
        assert_eq!(shares.len(), group_count, "one share a group");
        self.inbreeding.push(inbreeding);
        self.uninformative.push(uninformative);
        self.shares.extend_from_slice(shares);
        let (top, top_share) =
            shares
                .iter()
                .enumerate()
                .fold((0, f64::NEG_INFINITY), |best, (g, &s)| {
                    if s > best.1 { (g, s) } else { best }
                });
        self.home
            .push((top_share >= WHOLLY_IN_ONE_GROUP).then_some(top));
    }

    /// Each group's members and their shares, once every row is in.
    fn finish_rows(&mut self, group_count: usize) {
        self.rows = self.inbreeding.len();
        self.groups.resize_with(group_count, GroupPoints::default);
        for (g, group) in self.groups.iter_mut().enumerate() {
            group.members.clear();
            group.member_shares.clear();
            for row in 0..self.rows {
                let share = self.shares[row * group_count + g];
                if share > 0.0 {
                    group.members.push(row);
                    group.member_shares.push(share);
                }
            }
        }
    }

    fn load<'a>(
        &mut self,
        rows: impl Iterator<Item = GroupedSampleRow<'a>>,
        alternative_copies: &[u32],
        group_count: usize,
    ) {
        self.clear_rows();
        for row in rows {
            assert_eq!(
                row.log_likelihoods.len(),
                GENOTYPES,
                "one log-likelihood a genotype"
            );
            let largest = row
                .log_likelihoods
                .iter()
                .map(|l| l.get())
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                largest.is_finite(),
                "a genotype log-likelihood row with no finite entry"
            );
            let start = self.likelihood.len();
            self.likelihood.resize(start + GENOTYPES, 0.0);
            for (genotype, l) in row.log_likelihoods.iter().enumerate() {
                self.likelihood[start + alternative_copies[genotype] as usize] =
                    float::exp(l.get() - largest);
            }
            self.all_alternative_by_descent
                .push(self.likelihood[start + GENOTYPES - 1]);
            self.push_row_rest(
                row.inbreeding.get(),
                reads_said_nothing(row.log_likelihoods),
                row.shares,
                group_count,
            );
        }
        self.finish_rows(group_count);
    }

    fn row_likelihood(&self, row: usize) -> RowLikelihood {
        let l = &self.likelihood[row * GENOTYPES..(row + 1) * GENOTYPES];
        RowLikelihood {
            by_copies: [l[0], l[1], l[2]],
            all_alternative_by_descent: self.all_alternative_by_descent[row],
        }
    }

    // ------------------------------------------------------------------ each group's points

    fn place_group_points(&mut self, g: usize) {
        let mut group = std::mem::take(&mut self.groups[g]);
        group.frequency.clear();
        group.ln_frequency.clear();
        group.ln_complement.clear();
        group.log_weight.clear();
        group.scan_log_weight.clear();
        group.log_read_probability.clear();
        group.log_evidence.clear();
        let summed: f64 = group.member_shares.iter().sum();
        group.end_width = (END_CHROMOSOMES / (2.0 * summed.max(1.0))).min(END_WIDTH_MAX);
        let end_width = group.end_width;

        // The four end values.
        group.end_log_read_probability.clear();
        for (slot, p) in [0.0, end_width, 1.0 - end_width, 1.0]
            .into_iter()
            .enumerate()
        {
            let mut evidence = 0.0;
            for (&row, &share) in group.members.iter().zip(&group.member_shares) {
                let lm = float::ln(
                    read_probability(&self.row_likelihood(row), self.inbreeding[row], p)
                        .max(READ_PROBABILITY_FLOOR),
                );
                group.end_log_read_probability.push(lm);
                evidence += share * lm;
            }
            group.end_log_evidence[slot] = evidence;
        }

        // The scan: each cell's midpoint, under the flat prior (density p(1 − p) in z).
        let z_low = logit(end_width);
        let z_high = logit(1.0 - end_width);
        let cell_width = (z_high - z_low) / SCAN_CELLS as f64;
        let mut best = (f64::NEG_INFINITY, 0.0);
        for cell in 0..SCAN_CELLS {
            let z = z_low + (cell as f64 + 0.5) * cell_width;
            let p = expit(z);
            let scan = float::ln(cell_width) + log_beta_kernel(p, 1.0, 1.0);
            let t = self.add_group_point(&mut group, p, f64::NEG_INFINITY, scan);
            let curve = group.log_evidence[t] + log_beta_kernel(p, 1.0, 1.0);
            if curve > best.0 {
                best = (curve, z);
            }
        }

        // The peak. Where the drift Beta is narrower than the evidence's peak (an F_ST below what
        // the merge rule keeps for a group this informative), the peak's interval is cut into
        // pieces as many as the ratio of the two widths, each with its own points.
        let fst = 1.0 / (1.0 + self.drift_concentration[g]);
        let peak = self
            .group_newton_peak(&group, best.1, z_low, z_high)
            .and_then(|(mode, curvature)| {
                let sigma = 1.0 / (-curvature).sqrt();
                let low = (mode - PEAK_SIGMAS * sigma).max(z_low);
                let high = (mode + PEAK_SIGMAS * sigma).min(z_high);
                let p = expit(mode);
                let drift_sigma = (fst / (p * (1.0 - p))).sqrt();
                let pieces = (sigma / drift_sigma)
                    .ceil()
                    .clamp(1.0, PEAK_PIECES_MAX as f64) as usize;
                (high > low).then_some((low, high, pieces))
            });
        if let Some((low, high, pieces)) = peak {
            let (nodes, weights) = peak_rule();
            let width = (high - low) / pieces as f64;
            for piece in 0..pieces {
                let piece_low = low + piece as f64 * width;
                let half = 0.5 * width;
                for (x, w) in nodes.iter().zip(weights) {
                    let p = expit(piece_low + half * (1.0 + x));
                    let lw = float::ln(w * half) + log_beta_kernel(p, 1.0, 1.0);
                    self.add_group_point(&mut group, p, lw, lw);
                }
            }
        }
        let peak = peak.map(|(low, high, _)| (low, high));

        // The cells some member's own-reads-out curve reaches.
        let members = group.members.len();
        let points = group.frequency.len();
        group.leave_one_out_total.clear();
        for (index, &share) in group.member_shares.iter().enumerate() {
            let value = |t: usize| {
                group.log_evidence[t] - share * group.log_read_probability[t * members + index]
                    + group.scan_log_weight[t].max(group.log_weight[t])
            };
            let largest = (0..points).map(value).fold(f64::NEG_INFINITY, f64::max);
            let sum: f64 = (0..points).map(|t| float::exp(value(t) - largest)).sum();
            group.leave_one_out_total.push(largest + float::ln(sum));
        }
        let threshold = float::ln(KEEP_TOLERANCE);
        let mut reached = [false; SCAN_CELLS];
        for (cell, reached) in reached.iter_mut().enumerate() {
            *reached = members == 0
                || group
                    .member_shares
                    .iter()
                    .enumerate()
                    .any(|(index, &share)| {
                        group.log_evidence[cell]
                            - share * group.log_read_probability[cell * members + index]
                            + group.scan_log_weight[cell]
                            - group.leave_one_out_total[index]
                            > threshold
                    });
        }
        let (cell_nodes, cell_weights) = cell_rule();
        for cell in 0..SCAN_CELLS {
            let keep = reached[cell]
                || (cell > 0 && reached[cell - 1])
                || (cell + 1 < SCAN_CELLS && reached[cell + 1]);
            if !keep {
                continue;
            }
            let low = z_low + cell as f64 * cell_width;
            let high = low + cell_width;
            let pieces: [(f64, f64); 2] = match peak {
                Some((peak_low, peak_high)) if high > peak_low && low < peak_high => {
                    [(low, peak_low), (peak_high, high)]
                }
                _ => {
                    // The whole cell: the midpoint is a point already; only its weight changes.
                    let half = 0.5 * cell_width;
                    let p = group.frequency[cell];
                    group.log_weight[cell] =
                        float::ln(cell_weights[1] * half) + log_beta_kernel(p, 1.0, 1.0);
                    for j in [0, 2] {
                        let p = expit(low + half * (1.0 + cell_nodes[j]));
                        let lw = float::ln(cell_weights[j] * half) + log_beta_kernel(p, 1.0, 1.0);
                        self.add_group_point(&mut group, p, lw, f64::NEG_INFINITY);
                    }
                    [(0.0, 0.0), (0.0, 0.0)]
                }
            };
            for (piece_low, piece_high) in pieces {
                if piece_high - piece_low > 1e-9 {
                    let half = 0.5 * (piece_high - piece_low);
                    for (x, w) in cell_nodes.iter().zip(cell_weights) {
                        let p = expit(piece_low + half * (1.0 + x));
                        let lw = float::ln(w * half) + log_beta_kernel(p, 1.0, 1.0);
                        self.add_group_point(&mut group, p, lw, f64::NEG_INFINITY);
                    }
                }
            }
        }
        self.groups[g] = group;
    }

    /// Add one point to `group`, with its members' `ln m_j(p)` and the group's evidence there;
    /// returns its index.
    fn add_group_point(
        &self,
        group: &mut GroupPoints,
        p: f64,
        log_weight: f64,
        scan: f64,
    ) -> usize {
        let mut evidence = 0.0;
        for (&row, &share) in group.members.iter().zip(&group.member_shares) {
            let lm = float::ln(
                read_probability(&self.row_likelihood(row), self.inbreeding[row], p)
                    .max(READ_PROBABILITY_FLOOR),
            );
            group.log_read_probability.push(lm);
            evidence += share * lm;
        }
        group.frequency.push(p);
        group.ln_frequency.push(float::ln(p));
        group.ln_complement.push(float::ln_1p(-p));
        group.log_weight.push(log_weight);
        group.scan_log_weight.push(scan);
        group.log_evidence.push(evidence);
        group.frequency.len() - 1
    }

    /// The mode in `z` of `ln E_g(p) + ln p(1 − p)` and its second derivative, or `None` where it
    /// has no interior maximum.
    fn group_newton_peak(
        &self,
        group: &GroupPoints,
        start: f64,
        z_low: f64,
        z_high: f64,
    ) -> Option<(f64, f64)> {
        let mut z = start;
        let mut curvature = 0.0;
        for _ in 0..NEWTON_STEPS {
            let p = expit(z);
            let (mut first, mut second) = (0.0, 0.0);
            for (&row, &share) in group.members.iter().zip(&group.member_shares) {
                let (value, d1, d2) = read_probability_derivatives(
                    &self.row_likelihood(row),
                    self.inbreeding[row],
                    p,
                );
                let value = value.max(READ_PROBABILITY_FLOOR);
                first += share * d1 / value;
                second += share * (d2 * value - d1 * d1) / (value * value);
            }
            let q = p * (1.0 - p);
            let gradient = (1.0 - 2.0 * p) + q * first;
            curvature = -2.0 * q + q * ((1.0 - 2.0 * p) * first + q * second);
            let step = if curvature < 0.0 {
                -gradient / curvature
            } else {
                gradient.signum()
            };
            let step = step.clamp(-2.0, 2.0);
            z = (z + step).clamp(z_low, z_high);
            if step.abs() < 1e-6 {
                break;
            }
        }
        (curvature < 0.0 && z > z_low && z < z_high && curvature.is_finite())
            .then_some((z, curvature))
    }

    // ------------------------------------------------------------------ the ancestral points

    fn place_ancestral_points(&mut self, alpha_ref: f64, alpha_alt: f64) {
        self.ancestral_frequency.clear();
        self.ancestral_log_weight.clear();
        self.ancestral_scan_log_weight.clear();
        for group in &mut self.groups {
            group.log_drift.clear();
            group.end_moments.clear();
            group.log_integral.clear();
        }
        let (a, b) = (alpha_alt, alpha_ref);
        let end_width = (END_CHROMOSOMES / (2.0 * self.rows as f64)).min(END_WIDTH_MAX);
        let (left, right) = self.seed_end_rules(alpha_ref, alpha_alt);

        // 1. The two ends, against the seed's own pile-up.
        let (t, w) = left;
        for j in 0..END_POINTS {
            let p = end_width * t[j];
            let lw = float::ln(w[j]) + a * float::ln(end_width) - float::ln(a)
                + (b - 1.0) * float::ln_1p(-p);
            self.add_ancestral_point(p, lw, lw);
        }
        let (s, w) = right;
        for j in 0..END_POINTS {
            let p = 1.0 - end_width * s[j];
            let lw = float::ln(w[j]) + b * float::ln(end_width) - float::ln(b)
                + (a - 1.0) * float::ln(p);
            // **A point that rounds to 1 keeps its distance from 1.** Under a seed whose
            // reference concentration is tiny (an STR allele at the seed's floor of 1e-12) the
            // rule's first nodes are that small, `1 − e·s` is exactly 1, and a drift Beta whose
            // second parameter is `(1 − p₀)·c = 0` has no density: `lgamma(0)` stopped the run.
            // The distance is `e·s`, known exactly. Every point below 1 keeps `1 − p₀` and its
            // bits.
            let complement = if p < 1.0 { 1.0 - p } else { end_width * s[j] };
            self.add_ancestral_point_at(p, complement, lw, lw);
        }

        // 3, first half: the scan.
        let z_low = logit(end_width);
        let z_high = logit(1.0 - end_width);
        let cell_width = (z_high - z_low) / SCAN_CELLS as f64;
        let scan_start = self.ancestral_frequency.len();
        let mut best = (f64::NEG_INFINITY, z_low);
        for cell in 0..SCAN_CELLS {
            let z = z_low + (cell as f64 + 0.5) * cell_width;
            let p = expit(z);
            let t = self.add_ancestral_point(
                p,
                f64::NEG_INFINITY,
                float::ln(cell_width) + log_beta_kernel(p, a, b),
            );
            let curve = log_beta_kernel(p, a, b) + self.groups_log_integral_at(t);
            if curve > best.0 {
                best = (curve, z);
            }
        }

        // 2. The peak, by Newton's method on finite differences.
        let peak = self
            .ancestral_newton_peak(a, b, best.1, z_low, z_high)
            .and_then(|(mode, curvature)| {
                let sigma = 1.0 / (-curvature).sqrt();
                let low = (mode - PEAK_SIGMAS * sigma).max(z_low);
                let high = (mode + PEAK_SIGMAS * sigma).min(z_high);
                (high > low).then_some((low, high))
            });
        if let Some((low, high)) = peak {
            let (nodes, weights) = peak_rule();
            let half = 0.5 * (high - low);
            for (x, w) in nodes.iter().zip(weights) {
                let p = expit(low + half * (1.0 + x));
                let lw = float::ln(w * half) + log_beta_kernel(p, a, b);
                self.add_ancestral_point(p, lw, lw);
            }
        }

        // 3, second half: cells the curve reaches, or the curve with any one group left out.
        let points = self.ancestral_frequency.len();
        let variants = self.groups.len() + 1;
        // On the stack for up to fifteen groups, which every fitted split is (the fit stops at
        // seven); a file naming more takes a buffer of its own rather than stopping the run
        // (review 2026-12-20).
        let mut on_the_stack = [f64::NEG_INFINITY; 16];
        let mut on_the_heap = Vec::new();
        let totals: &mut [f64] = if variants <= on_the_stack.len() {
            &mut on_the_stack[..variants]
        } else {
            on_the_heap.resize(variants, f64::NEG_INFINITY);
            &mut on_the_heap
        };
        for (variant, total) in totals.iter_mut().enumerate() {
            let value = |t: usize| self.ancestral_curve(t, variant);
            let largest = (0..points).map(value).fold(f64::NEG_INFINITY, f64::max);
            let sum: f64 = (0..points).map(|t| float::exp(value(t) - largest)).sum();
            *total = largest + float::ln(sum);
        }
        let threshold = float::ln(KEEP_TOLERANCE);
        let mut reached = [false; SCAN_CELLS];
        for (cell, reached) in reached.iter_mut().enumerate() {
            let t = scan_start + cell;
            *reached = (0..variants)
                .any(|variant| self.ancestral_scan_curve(t, variant) - totals[variant] > threshold);
        }
        let (cell_nodes, cell_weights) = cell_rule();
        for cell in 0..SCAN_CELLS {
            let keep = reached[cell]
                || (cell > 0 && reached[cell - 1])
                || (cell + 1 < SCAN_CELLS && reached[cell + 1]);
            if !keep {
                continue;
            }
            let low = z_low + cell as f64 * cell_width;
            let high = low + cell_width;
            match peak {
                Some((peak_low, peak_high)) if high > peak_low && low < peak_high => {
                    for (piece_low, piece_high) in [(low, peak_low), (peak_high, high)] {
                        if piece_high - piece_low > 1e-9 {
                            let half = 0.5 * (piece_high - piece_low);
                            for (x, w) in cell_nodes.iter().zip(cell_weights) {
                                let p = expit(piece_low + half * (1.0 + x));
                                let lw = float::ln(w * half) + log_beta_kernel(p, a, b);
                                self.add_ancestral_point(p, lw, f64::NEG_INFINITY);
                            }
                        }
                    }
                }
                _ => {
                    let half = 0.5 * cell_width;
                    let t = scan_start + cell;
                    let p = self.ancestral_frequency[t];
                    self.ancestral_log_weight[t] =
                        float::ln(cell_weights[1] * half) + log_beta_kernel(p, a, b);
                    for j in [0, 2] {
                        let p = expit(low + half * (1.0 + cell_nodes[j]));
                        let lw = float::ln(cell_weights[j] * half) + log_beta_kernel(p, a, b);
                        self.add_ancestral_point(p, lw, f64::NEG_INFINITY);
                    }
                }
            }
        }
    }

    /// `Σ_g ln I_g` at ancestral point `t`.
    fn groups_log_integral_at(&self, t: usize) -> f64 {
        self.groups.iter().map(|g| g.log_integral[t]).sum()
    }

    /// The ancestral curve at point `t` under its integral or scan weight, with group
    /// `variant − 1` left out (`variant` 0: every group).
    fn ancestral_curve(&self, t: usize, variant: usize) -> f64 {
        let w = self.ancestral_scan_log_weight[t].max(self.ancestral_log_weight[t]);
        self.left_out_sum(t, variant) + w
    }

    fn ancestral_scan_curve(&self, t: usize, variant: usize) -> f64 {
        self.left_out_sum(t, variant) + self.ancestral_scan_log_weight[t]
    }

    fn left_out_sum(&self, t: usize, variant: usize) -> f64 {
        let all = self.groups_log_integral_at(t);
        if variant == 0 {
            all
        } else {
            all - self.groups[variant - 1].log_integral[t]
        }
    }

    /// Add an ancestral point: every group's drift densities, end moments and `ln I_g` there.
    fn add_ancestral_point(&mut self, p0: f64, log_weight: f64, scan: f64) -> usize {
        self.add_ancestral_point_at(p0, 1.0 - p0, log_weight, scan)
    }

    /// [`Self::add_ancestral_point`] with `1 − p₀` given, for a point so near 1 that the
    /// subtraction would lose it.
    fn add_ancestral_point_at(
        &mut self,
        p0: f64,
        complement: f64,
        log_weight: f64,
        scan: f64,
    ) -> usize {
        for (g, group) in self.groups.iter_mut().enumerate() {
            let c = self.drift_concentration[g];
            let start = group.log_drift.len();
            group.log_drift.resize(start + group.frequency.len(), 0.0);
            let (log_integral, moments) = log_drift_integral(
                &group.frequency,
                &group.ln_frequency,
                &group.ln_complement,
                &group.log_weight,
                &group.log_evidence,
                &group.end_log_evidence,
                group.end_width,
                p0,
                complement,
                c,
                Some(&mut group.log_drift[start..]),
            );
            group.end_moments.push(moments);
            group.log_integral.push(log_integral);
        }
        self.ancestral_frequency.push(p0);
        self.ancestral_log_weight.push(log_weight);
        self.ancestral_scan_log_weight.push(scan);
        self.ancestral_frequency.len() - 1
    }

    /// `ln Beta(p₀; a, b) + Σ_g ln I_g(p₀)` in `z`, up to a constant, at a probe that is not kept.
    fn ancestral_log_integrand(&self, z: f64, a: f64, b: f64) -> f64 {
        let p0 = expit(z);
        let mut total = log_beta_kernel(p0, a, b);
        for (g, group) in self.groups.iter().enumerate() {
            total += log_drift_integral(
                &group.frequency,
                &group.ln_frequency,
                &group.ln_complement,
                &group.log_weight,
                &group.log_evidence,
                &group.end_log_evidence,
                group.end_width,
                p0,
                1.0 - p0,
                self.drift_concentration[g],
                None,
            )
            .0;
        }
        total
    }

    fn ancestral_newton_peak(
        &self,
        a: f64,
        b: f64,
        start: f64,
        z_low: f64,
        z_high: f64,
    ) -> Option<(f64, f64)> {
        let h = ANCESTRAL_STEP;
        let mut z = start;
        let mut curvature = 0.0;
        for _ in 0..NEWTON_STEPS {
            let centre = self.ancestral_log_integrand(z, a, b);
            let up = self.ancestral_log_integrand(z + h, a, b);
            let down = self.ancestral_log_integrand(z - h, a, b);
            let gradient = (up - down) / (2.0 * h);
            curvature = (up - 2.0 * centre + down) / (h * h);
            let step = if curvature < 0.0 {
                -gradient / curvature
            } else {
                gradient.signum()
            };
            let step = step.clamp(-2.0, 2.0);
            z = (z + step).clamp(z_low, z_high);
            if step.abs() < 1e-6 {
                break;
            }
        }
        (curvature < 0.0 && z > z_low && z < z_high && curvature.is_finite())
            .then_some((z, curvature))
    }

    fn seed_end_rules(&mut self, alpha_ref: f64, alpha_alt: f64) -> SeedEndRules {
        let stale = self
            .end_rules
            .as_ref()
            .is_none_or(|(seed, _)| *seed != [alpha_ref, alpha_alt]);
        if stale {
            let left = jacobi_unit(0.0, alpha_alt - 1.0, false);
            let right = jacobi_unit(alpha_ref - 1.0, 0.0, true);
            self.end_rules = Some(([alpha_ref, alpha_alt], (left, right)));
        }
        self.end_rules.as_ref().expect("filled above").1
    }

    // ------------------------------------------------------------------ the posteriors

    fn fill_posteriors(&mut self, alternative_copies: &[u32]) {
        self.posterior.clear();
        self.posterior.resize(self.rows * GENOTYPES, 0.0);
        self.expected_copies.clear();
        self.expected_copies.resize(self.rows * 2, 0.0);
        self.random_mating_prior.clear();
        self.random_mating_prior.resize(self.rows * GENOTYPES, 0.0);
        let ancestral = self.ancestral_frequency.len();
        // W_l: the ancestral weight times every group's I_g, over the kept points.
        let mut joint = std::mem::take(&mut self.work);
        joint.clear();
        for t in 0..ancestral {
            joint.push(self.ancestral_log_weight[t] + self.groups_log_integral_at(t));
        }
        for g in 0..self.groups.len() {
            self.fill_wholly_in_group(g, &joint, alternative_copies);
        }
        for row in 0..self.rows {
            if self.home[row].is_none() {
                self.fill_mixed(row, alternative_copies);
            }
        }
        self.work = joint;
    }

    /// The members wholly in group `g`: `R_g` at the group's points and on its ends, then each
    /// member's own posterior.
    fn fill_wholly_in_group(&mut self, g: usize, joint: &[f64], alternative_copies: &[u32]) {
        let taken = std::mem::take(&mut self.groups[g]);
        let group = &taken;
        let points = group.frequency.len();
        let ancestral = joint.len();
        // u_l = W_l − ln I_g(l): every group but g.
        let largest_u = (0..ancestral)
            .filter(|&t| joint[t].is_finite())
            .map(|t| joint[t] - group.log_integral[t])
            .fold(f64::NEG_INFINITY, f64::max);
        let mut log_r = std::mem::take(&mut self.work_second);
        log_r.clear();
        log_r.resize(points, 0.0);
        for (k, slot) in log_r.iter_mut().enumerate() {
            let mut sum = 0.0;
            for (t, (&w, &integral)) in joint.iter().zip(&group.log_integral).enumerate() {
                if !w.is_finite() {
                    continue;
                }
                let u = w - integral - largest_u;
                sum += float::exp(u + group.log_drift[t * points + k]);
            }
            *slot = largest_u + float::ln(sum.max(f64::MIN_POSITIVE));
        }
        let mut end_r = [0.0; 2 * MOMENTS];
        for ((&w, &integral), moments) in joint
            .iter()
            .zip(&group.log_integral)
            .zip(&group.end_moments)
        {
            if !w.is_finite() {
                continue;
            }
            let u = float::exp(w - integral - largest_u);
            for (r, m) in end_r.iter_mut().zip(moments) {
                *r += u * m;
            }
        }
        let members = group.members.len();
        for (index, (&row, &share)) in group.members.iter().zip(&group.member_shares).enumerate() {
            if self.home[row] != Some(g) {
                continue;
            }
            // Each point's log weight, own reads out.
            let value = |k: usize| {
                log_r[k] + group.log_weight[k] + group.log_evidence[k]
                    - share * group.log_read_probability[k * members + index]
            };
            let end_value = |slot: usize| {
                largest_u + group.end_log_evidence[slot]
                    - share * group.end_log_read_probability[slot * members + index]
            };
            let reference = (0..points)
                .filter(|&k| group.log_weight[k].is_finite())
                .map(value)
                .chain((0..4).map(end_value))
                .fold(f64::NEG_INFINITY, f64::max);
            let f = self.inbreeding[row];
            let mut prior = [0.0; GENOTYPES];
            let mut random_mating = [0.0; GENOTYPES];
            for k in 0..points {
                if !group.log_weight[k].is_finite() {
                    continue;
                }
                let e = float::exp(value(k) - reference);
                let genotype = genotype_prior(group.frequency[k], f);
                for (slot, gp) in prior.iter_mut().zip(genotype) {
                    *slot += e * gp;
                }
                let genotype = genotype_prior(group.frequency[k], 0.0);
                for (slot, gp) in random_mating.iter_mut().zip(genotype) {
                    *slot += e * gp;
                }
            }
            let line = |slot_at_end: usize, slot_inside: usize| {
                let at_end = float::exp(end_value(slot_at_end) - reference);
                let inside = float::exp(end_value(slot_inside) - reference);
                (at_end, (inside - at_end) / group.end_width)
            };
            let (alpha, beta) = line(0, 1);
            add_end(&mut prior, alpha, beta, &end_r[..MOMENTS], f, false);
            add_end(
                &mut random_mating,
                alpha,
                beta,
                &end_r[..MOMENTS],
                0.0,
                false,
            );
            let (alpha, beta) = line(3, 2);
            add_end(&mut prior, alpha, beta, &end_r[MOMENTS..], f, true);
            add_end(
                &mut random_mating,
                alpha,
                beta,
                &end_r[MOMENTS..],
                0.0,
                true,
            );
            let likelihood = self.row_likelihood(row).by_copies;
            let uninformative = self.uninformative[row];
            self.write_posterior(row, prior, likelihood, uninformative, alternative_copies);
            let weights: f64 = random_mating.iter().sum();
            for (slot, value) in self.random_mating_prior[row * GENOTYPES..(row + 1) * GENOTYPES]
                .iter_mut()
                .zip(random_mating)
            {
                *slot = value / weights;
            }
        }
        self.work_second = log_r;
        self.groups[g] = taken;
    }

    /// A sample with shares in several groups: the second moments of its mixed frequency `π` and
    /// of `1 − π`, with its own tempered evidence taken out of every group it has a share in.
    ///
    /// **Three moments, each a sum of terms never negative**: `E[π²]`, `E[π(1 − π)]` and
    /// `E[(1 − π)²]`. The means follow by addition, `E[π] = E[π²] + E[π(1 − π)]`, and nothing is
    /// ever taken as one minus something else. Until 2026-12-23 only `E[π]` and `E[π²]` were
    /// kept and the reference side was `1 − 2E[π] + E[π²]`: where the alternative is all but
    /// fixed (a share integral whose other allele has the seed's floor of 1e-12), that
    /// difference is the rounding of its terms, zero or negative, and the sample that alone
    /// carries the other allele was given a prior of nothing for it, or a negative likelihood
    /// that stopped the run (`shift_check_and_group_posterior_abort_2026-12-23.md`).
    fn fill_mixed(&mut self, row: usize, alternative_copies: &[u32]) {
        /// What is kept for each group at each ancestral point: `ln Z`, then `E[p²]`,
        /// `E[p(1 − p)]` and `E[(1 − p)²]` of the group's frequency.
        const KEPT: usize = 4;
        let group_count = self.groups.len();
        let ancestral = self.ancestral_frequency.len();
        let mut log_z = std::mem::take(&mut self.work_second);
        log_z.clear();
        log_z.resize(ancestral * group_count * KEPT, 0.0);
        for (g, group) in self.groups.iter().enumerate() {
            let share = self.shares[row * group_count + g];
            // Members are pushed in row order ([`Self::finish_rows`]), so the list is sorted: a
            // binary search, where a scan made a cohort of mostly mixed samples quadratic.
            let index = group.members.binary_search(&row).ok();
            let members = group.members.len();
            let points = group.frequency.len();
            let w = group.end_width;
            for t in 0..ancestral {
                let at = (t * group_count + g) * KEPT;
                let out = &mut log_z[at..at + KEPT];
                if share == 0.0 || index.is_none() || !self.ancestral_log_weight[t].is_finite() {
                    out[0] = group.log_integral[t];
                    continue;
                }
                let index = index.expect("checked above");
                let evidence = |k: usize| {
                    group.log_evidence[k] - share * group.log_read_probability[k * members + index]
                };
                let end_evidence = |slot: usize| {
                    group.end_log_evidence[slot]
                        - share * group.end_log_read_probability[slot * members + index]
                };
                let term =
                    |k: usize| group.log_drift[t * points + k] + group.log_weight[k] + evidence(k);
                let m = &group.end_moments[t];
                let n = &m[MOMENTS..];
                // Each end's evidence is a straight line in `x` (`x = p` on the lower end,
                // `x = 1 − p` on the upper), so the integral of the line times a polynomial is
                // `α·lead + β·next`: the polynomial's own moment and its moment times `x`. In
                // the order kept: 1, p², p(1 − p), (1 − p)².
                let lower = [
                    (m[0], m[1]),
                    (m[2], m[3]),
                    (m[1] - m[2], m[2] - m[3]),
                    (m[0] - 2.0 * m[1] + m[2], m[1] - 2.0 * m[2] + m[3]),
                ];
                let upper = [
                    (n[0], n[1]),
                    (n[0] - 2.0 * n[1] + n[2], n[1] - 2.0 * n[2] + n[3]),
                    (n[1] - n[2], n[2] - n[3]),
                    (n[2], n[3]),
                ];
                let interior = |reference: f64| {
                    let mut sums = [0.0; KEPT];
                    for k in 0..points {
                        if !group.log_weight[k].is_finite() {
                            continue;
                        }
                        let e = float::exp(term(k) - reference);
                        let p = group.frequency[k];
                        let q = 1.0 - p;
                        sums[0] += e;
                        sums[1] += e * p * p;
                        sums[2] += e * p * q;
                        sums[3] += e * q * q;
                    }
                    sums
                };
                let reference = (0..points)
                    .filter(|&k| group.log_weight[k].is_finite())
                    .map(term)
                    .chain((0..4).map(end_evidence))
                    .fold(f64::NEG_INFINITY, f64::max);
                let mut sums = interior(reference);
                {
                    let e0 = float::exp(end_evidence(0) - reference);
                    let ee = float::exp(end_evidence(1) - reference);
                    let (alpha, beta) = (e0, (ee - e0) / w);
                    for (sum, (lead, next)) in sums.iter_mut().zip(lower) {
                        *sum += alpha * lead + beta * next;
                    }
                    let e1 = float::exp(end_evidence(3) - reference);
                    let e1e = float::exp(end_evidence(2) - reference);
                    let (alpha, beta) = (e1, (e1e - e1) / w);
                    for (sum, (lead, next)) in sums.iter_mut().zip(upper) {
                        *sum += alpha * lead + beta * next;
                    }
                }
                let mut reference = reference;
                // **Where every term underflowed against that reference**, scale by the largest
                // term with the drift's mass at the ends counted. The reference above takes the
                // ends' evidence without the drift: where a narrow drift puts almost no mass at
                // an end whose evidence is large (a large group showing one allele, F_ST near its
                // 0.001 floor), every term fell below e^−745, `Z` was 0 and the moments 0 / 0,
                // which stopped the run (review 2026-12-20,
                // `exact_posterior_groups_multiallelic_2026-12-20.md`). An end contributes
                // `e_end · (lead − next/w) + e_in · next/w`, two terms never negative; the larger
                // is within a factor 2 of the whole. Only this case is rescaled, so every `Z`
                // that was normal keeps its bits.
                if !sums[0].is_normal() {
                    // Each end as sums of terms never negative, each `exp(ln e + ln c − ref)`:
                    // the drift's end moments can be subnormal, and a factor `e^(ln e − ref)`
                    // taken on its own then overflows.
                    let near_far = |(lead, next): (f64, f64)| (lead - next / w, next / w);
                    let ln_or_none = |x: f64| {
                        if x > 0.0 {
                            float::ln(x)
                        } else {
                            f64::NEG_INFINITY
                        }
                    };
                    let (lo_end, lo_in) = (end_evidence(0), end_evidence(1));
                    let (up_end, up_in) = (end_evidence(3), end_evidence(2));
                    let (lower_z, upper_z) = (near_far(lower[0]), near_far(upper[0]));
                    let rescaled = (0..points)
                        .filter(|&k| group.log_weight[k].is_finite())
                        .map(term)
                        .chain([
                            lo_end + ln_or_none(lower_z.0),
                            lo_in + ln_or_none(lower_z.1),
                            up_end + ln_or_none(upper_z.0),
                            up_in + ln_or_none(upper_z.1),
                        ])
                        .fold(f64::NEG_INFINITY, f64::max);
                    if rescaled.is_finite() {
                        reference = rescaled;
                        let piece = |ln_e: f64, c: f64| {
                            if c > 0.0 {
                                float::exp(ln_e + float::ln(c) - reference)
                            } else {
                                0.0
                            }
                        };
                        sums = interior(reference);
                        for ((sum, lower), upper) in sums.iter_mut().zip(lower).zip(upper) {
                            let (near, far) = near_far(lower);
                            *sum += piece(lo_end, near) + piece(lo_in, far);
                            let (near, far) = near_far(upper);
                            *sum += piece(up_end, near) + piece(up_in, far);
                        }
                    }
                }
                let z = sums[0];
                out[0] = reference + float::ln(z.max(f64::MIN_POSITIVE));
                // A moment is never negative; a rounding below zero is zero.
                out[1] = (sums[1] / z).max(0.0);
                out[2] = (sums[2] / z).max(0.0);
                out[3] = (sums[3] / z).max(0.0);
            }
        }
        // Average the moments of π = Σ_g Q_g·p_g over p₀. The groups are independent given p₀,
        // so a product's mean is the means' product across two groups and the group's own
        // second moment within one: `(Σ a)(Σ b) − Σ a·b + Σ own`, the cross terms of two sums.
        let weight = |t: usize| {
            self.ancestral_log_weight[t]
                + (0..group_count)
                    .map(|g| log_z[(t * group_count + g) * KEPT])
                    .sum::<f64>()
        };
        let largest = (0..ancestral)
            .filter(|&t| self.ancestral_log_weight[t].is_finite())
            .map(weight)
            .fold(f64::NEG_INFINITY, f64::max);
        let shares = &self.shares[row * group_count..(row + 1) * group_count];
        // The shares as weights that sum to one: a membership file is accepted with rows that
        // sum to one within a tolerance, and a mixed frequency is an average.
        let share_total: f64 = shares.iter().sum();
        let (mut total, mut alternative, mut reference) = (0.0, 0.0, 0.0);
        let (mut both_alternative, mut one_of_each, mut both_reference) = (0.0, 0.0, 0.0);
        for t in 0..ancestral {
            if !self.ancestral_log_weight[t].is_finite() {
                continue;
            }
            let w = float::exp(weight(t) - largest);
            let (mut p, mut q) = (0.0, 0.0);
            let (mut pp, mut pq, mut qq) = (0.0, 0.0, 0.0);
            for (g, &share) in shares.iter().enumerate() {
                if share == 0.0 {
                    continue;
                }
                let share = share / share_total;
                let at = (t * group_count + g) * KEPT;
                let (own_pp, own_pq, own_qq) = (log_z[at + 1], log_z[at + 2], log_z[at + 3]);
                let (own_p, own_q) = (own_pp + own_pq, own_pq + own_qq);
                p += share * own_p;
                q += share * own_q;
                pp += share * share * (own_pp - own_p * own_p);
                pq += share * share * (own_pq - own_p * own_q);
                qq += share * share * (own_qq - own_q * own_q);
            }
            total += w;
            alternative += w * p;
            reference += w * q;
            both_alternative += w * (p * p + pp).max(0.0);
            one_of_each += w * (p * q + pq).max(0.0);
            both_reference += w * (q * q + qq).max(0.0);
        }
        self.work_second = log_z;
        let f = self.inbreeding[row];
        let prior = [
            ((1.0 - f) * both_reference + f * reference) / total,
            (1.0 - f) * 2.0 * one_of_each / total,
            ((1.0 - f) * both_alternative + f * alternative) / total,
        ];
        let likelihood = self.row_likelihood(row).by_copies;
        let uninformative = self.uninformative[row];
        self.write_posterior(row, prior, likelihood, uninformative, alternative_copies);
        let random_mating = [both_reference, 2.0 * one_of_each, both_alternative];
        let weights: f64 = random_mating.iter().sum();
        for (slot, value) in self.random_mating_prior[row * GENOTYPES..(row + 1) * GENOTYPES]
            .iter_mut()
            .zip(random_mating)
        {
            *slot = value / weights;
        }
    }

    fn write_posterior(
        &mut self,
        row: usize,
        prior: [f64; GENOTYPES],
        likelihood: [f64; GENOTYPES],
        uninformative: bool,
        alternative_copies: &[u32],
    ) {
        let mut by_copies = [0.0; GENOTYPES];
        let mut total = 0.0;
        for k in 0..GENOTYPES {
            by_copies[k] = prior[k].max(0.0) * likelihood[k];
            total += by_copies[k];
        }
        assert!(
            total > 0.0 && total.is_finite(),
            "sample row {row}'s posterior has no mass: {total}"
        );
        let out = &mut self.posterior[row * GENOTYPES..(row + 1) * GENOTYPES];
        for (genotype, slot) in out.iter_mut().enumerate() {
            *slot = by_copies[alternative_copies[genotype] as usize] / total;
        }
        if !uninformative {
            let alternative = (by_copies[1] + 2.0 * by_copies[2]) / total;
            self.expected_copies[2 * row] = 2.0 - alternative;
            self.expected_copies[2 * row + 1] = alternative;
        }
    }
}

/// `ln I_g(p₀)` for one group, and the drift Beta's end moments; with `drift`, the Beta's log
/// density at each of the group's points is written there.
#[allow(
    clippy::too_many_arguments,
    reason = "one group's points, its ends, and the ancestral frequency with its distance from 1"
)]
fn log_drift_integral(
    frequency: &[f64],
    ln_frequency: &[f64],
    ln_complement: &[f64],
    log_weight: &[f64],
    log_evidence: &[f64],
    end_log_evidence: &[f64; 4],
    end_width: f64,
    p0: f64,
    complement: f64,
    concentration: f64,
    mut drift: Option<&mut [f64]>,
) -> (f64, [f64; 2 * MOMENTS]) {
    let a = p0 * concentration;
    let b = complement * concentration;
    let log_beta = lgamma(a) + lgamma(b) - lgamma(concentration);
    let reference = log_evidence
        .iter()
        .zip(log_weight)
        .filter(|(_, w)| w.is_finite())
        .map(|(e, _)| *e)
        .chain(end_log_evidence.iter().copied())
        .fold(f64::NEG_INFINITY, f64::max);
    // Interior: Σ_k Beta(p_k) · w_k · E(p_k), relative to exp(reference), with its own maximum.
    let mut largest = f64::NEG_INFINITY;
    for k in 0..frequency.len() {
        let density = (a - 1.0) * ln_frequency[k] + (b - 1.0) * ln_complement[k] - log_beta;
        if let Some(out) = drift.as_deref_mut() {
            out[k] = density;
        }
        if log_weight[k].is_finite() {
            largest = largest.max(density + log_weight[k] + log_evidence[k] - reference);
        }
    }
    let mut interior = 0.0;
    if largest.is_finite() {
        for k in 0..frequency.len() {
            if log_weight[k].is_finite() {
                let density = (a - 1.0) * ln_frequency[k] + (b - 1.0) * ln_complement[k] - log_beta;
                interior +=
                    float::exp(density + log_weight[k] + log_evidence[k] - reference - largest);
            }
        }
    }
    let moments = end_moments(end_width, a, b);
    let e = |slot: usize| float::exp(end_log_evidence[slot] - reference);
    let left = e(0) * moments[0] + (e(1) - e(0)) / end_width * moments[1];
    let right = e(3) * moments[MOMENTS] + (e(2) - e(3)) / end_width * moments[MOMENTS + 1];
    let ends = left.max(0.0) + right.max(0.0);
    let log_ends = if ends > 0.0 {
        float::ln(ends)
    } else {
        f64::NEG_INFINITY
    };
    let log_interior = if largest.is_finite() {
        float::ln(interior) + largest
    } else {
        f64::NEG_INFINITY
    };
    let total = float::log_sum_exp_2(log_interior, log_ends);
    assert!(
        total.is_finite(),
        "a group's evidence integrates to nothing at p0 = {p0}"
    );
    (reference + total, moments)
}

/// The drift Beta's incomplete moments on the two ends: `∫₀^e Beta(a, b) · p^r` and
/// `∫_{1−e}^1 Beta(a, b) · (1 − p)^r`, for `r = 0..=3`. The upper end is the lower end of
/// `Beta(b, a)`, which keeps it clear of `1 − I`'s cancellation.
fn end_moments(end_width: f64, a: f64, b: f64) -> [f64; 2 * MOMENTS] {
    let mut out = [0.0; 2 * MOMENTS];
    for (side, (first, second)) in [(a, b), (b, a)].into_iter().enumerate() {
        let mut ratio = 1.0;
        for r in 0..MOMENTS {
            out[side * MOMENTS + r] =
                ratio * regularised_incomplete_beta(end_width, first + r as f64, second);
            ratio *= (first + r as f64) / (first + second + r as f64);
        }
    }
    out
}

/// Add an end's share of the genotype prior: the integral of `(α + β·x)·P(genotype | p, F)`
/// against the end's moments of `x`, where `x = p` on the lower end and `x = 1 − p` on the upper.
fn add_end(
    prior: &mut [f64; GENOTYPES],
    alpha: f64,
    beta: f64,
    moments: &[f64],
    f: f64,
    upper: bool,
) {
    // P(genotype) as a polynomial in x, coefficients of x⁰, x¹, x².
    let towards_x_zero = [1.0, -(2.0 - f), 1.0 - f]; // the homozygote of the allele x = 0 means
    let heterozygote = [0.0, 2.0 * (1.0 - f), -2.0 * (1.0 - f)];
    let towards_x_one = [0.0, f, 1.0 - f];
    let polynomials = if upper {
        [towards_x_one, heterozygote, towards_x_zero]
    } else {
        [towards_x_zero, heterozygote, towards_x_one]
    };
    for (slot, poly) in prior.iter_mut().zip(polynomials) {
        let mut value = 0.0;
        for (power, c) in poly.iter().enumerate() {
            value += c * (alpha * moments[power] + beta * moments[power + 1]);
        }
        *slot += value;
    }
}

/// `P(genotype | p, F)` for 0, 1 and 2 alternative copies.
fn genotype_prior(p: f64, f: f64) -> [f64; GENOTYPES] {
    let q = 1.0 - p;
    [
        (1.0 - f) * q * q + f * q,
        (1.0 - f) * 2.0 * p * q,
        (1.0 - f) * p * p + f * p,
    ]
}

/// `m(p) = Σ_k P(k | p, F) · L(k)` for a diploid sample, the inbred all-alternative term read
/// at the row's own likelihood under identity by descent. Where that is the homozygote's own
/// entry (every two-allele locus), the original grouping of the sum is kept, so two-allele sites
/// keep their bits.
fn read_probability(row: &RowLikelihood, f: f64, p: f64) -> f64 {
    let l = &row.by_copies;
    let by_descent = row.all_alternative_by_descent;
    if by_descent.to_bits() == l[2].to_bits() {
        let g = genotype_prior(p, f);
        g[0] * l[0] + g[1] * l[1] + g[2] * l[2]
    } else {
        let g = genotype_prior(p, 0.0);
        let outbred = g[0] * l[0] + g[1] * l[1] + g[2] * l[2];
        (1.0 - f) * outbred + f * (l[0] * (1.0 - p) + by_descent * p)
    }
}

/// `m(p)` and its first two derivatives in `p`.
fn read_probability_derivatives(row: &RowLikelihood, f: f64, p: f64) -> (f64, f64, f64) {
    let l = &row.by_copies;
    let by_descent = row.all_alternative_by_descent;
    let q = 1.0 - p;
    let outbred = l[0] * q * q + 2.0 * l[1] * p * q + l[2] * p * p;
    let d1 = 2.0 * ((l[1] - l[0]) * q + (l[2] - l[1]) * p);
    let d2 = 2.0 * (l[2] - 2.0 * l[1] + l[0]);
    let value = (1.0 - f) * outbred + f * (l[0] * q + by_descent * p);
    (
        value,
        (1.0 - f) * d1 + f * (by_descent - l[0]),
        (1.0 - f) * d2,
    )
}

#[cfg(test)]
mod tests;
