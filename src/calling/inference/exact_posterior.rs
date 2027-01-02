//! **Every sample's genotype probabilities at a two-allele site, from the exact leave-one-out
//! posterior** — what the frequency loop approximates, computed directly
//! (`doc/devel/ng/spec/calling_exact_posterior.md`).
//!
//! For sample `i` and a genotype carrying `k` copies of the alternative allele:
//!
//! ```text
//! P(k | every read) ∝ L_i(k) · ∫ Beta(p; α_alt, α_ref) · Π_{j≠i} m_j(p) · P(k | p, F_i) dp
//! m_j(p)            = Σ_k P(k | p, F_j) · L_j(k)
//! P(k | p, F)       = (1 − F) · C(m, k) p^k (1 − p)^(m−k) + F · ([k = 0](1 − p) + [k = m] p)
//! ```
//!
//! with `p` the population frequency of the alternative allele, `L_j(k)` sample `j`'s reads'
//! likelihood of the genotype, `F` its inbreeding coefficient and `m` the ploidy. The Beta is the
//! locus's seed concentration. **No iteration**: the other samples enter through their reads,
//! never through their own posteriors, so a sample's reads cannot come back to it through the
//! cohort — the loop's *echo* (`doc/devel/reports/freq_loop_2026-12-10.md`).
//!
//! # The integral, and why its points are chosen per site
//!
//! The integral is a sum over points in `p` (`doc/devel/reports/gauss_quadrature_2026-12-11.md`).
//! No fixed set of points serves the whole range: at a thousand samples the cohort's posterior over
//! `p` at a common variant is a peak a few hundredths wide, and 40 fixed points move genotype
//! probabilities by up to 0.3. So the points are chosen at each site from the site's own cohort
//! posterior, and **shared by every sample there**, which keeps leaving one sample out a
//! subtraction:
//!
//! 1. **The two ends**, `[0, p_e]` and `[1 − p_e, 1]` with `p_e` a hundredth of one chromosome's
//!    share: [`END_POINTS`] Gauss–Jacobi points each, weighted by the Beta's own pile-up there.
//!    Most of the seed's mass is against zero.
//! 2. **The peak**: Newton's method on the cohort's log posterior in `z = logit p` finds its mode
//!    and width `σ`; [`PEAK_POINTS`] Gauss–Legendre points cover the mode ± [`PEAK_SIGMAS`]`·σ`.
//! 3. **The rest** of `[p_e, 1 − p_e]`, cut into [`SCAN_CELLS`] equal cells in `z`. A cell is kept,
//!    with three Gauss–Legendre points, where some sample's leave-one-out density at its midpoint
//!    reaches [`KEEP_TOLERANCE`] of that sample's total, or a neighbouring cell's does — which
//!    catches the second hump a sample's own reads can leave behind when they are taken out.
//!
//! Measured against the exact answer (Gauss–Jacobi with `n + 1` points, exact for `n` samples)
//! on simulated cohorts of 5 to 1,000 samples: every genotype probability within 8 in 100,000,
//! at about 28 points a site.
//!
//! **Nothing allocates once the scratch has grown to the largest locus.**

use crate::calling::quality::reads_said_nothing;
use crate::float;
use crate::types::{InbreedingF, LogProb};

/// Points at each end of `[0, 1]`.
pub(crate) const END_POINTS: usize = 4;
/// The ends' width, in chromosomes: `p_e = END_CHROMOSOMES / (ploidy × samples)`.
const END_CHROMOSOMES: f64 = 0.01;
/// The widest an end piece may be, whatever the cohort.
const END_WIDTH_MAX: f64 = 0.25;
/// Gauss–Legendre points across the peak.
pub(crate) const PEAK_POINTS: usize = 24;
/// The peak's points cover the mode ± this many of its widths.
const PEAK_SIGMAS: f64 = 7.0;
/// Equal cells in `z` the rest of the range is cut into.
pub(crate) const SCAN_CELLS: usize = 12;
/// Gauss–Legendre points in a kept cell. Three, so the midpoint the scan evaluated is one.
const CELL_POINTS: usize = 3;
/// A cell is kept where some sample's leave-one-out density reaches this share of its total.
const KEEP_TOLERANCE: f64 = 1e-10;
/// Newton steps for the peak's mode, at most.
const NEWTON_STEPS: usize = 10;
/// The floor a sample's read probability `m_j(p)` is held at, so its logarithm is finite.
const READ_PROBABILITY_FLOOR: f64 = 1e-300;

/// The per-worker working space, grown to the largest locus and never shrunk.
#[derive(Default, Debug)]
pub(crate) struct ExactPosteriorScratch {
    /// `rows × (ploidy + 1)`: each sample's likelihood of carrying `k` alternative copies, divided
    /// by its largest.
    likelihood: Vec<f64>,
    /// One entry a row: the sample's inbreeding coefficient.
    inbreeding: Vec<f64>,
    /// One entry a row: its likelihood of carrying only alternative copies **identical by
    /// descent**, divided by the same largest. At a two-allele locus it is the all-alternative
    /// homozygote's own entry; a row collapsed from more alleles carries its own
    /// (`calling_multiallelic_posterior.md` §3.2).
    all_alternative_by_descent: Vec<f64>,
    /// One entry a row: whether the sample's reads said nothing here.
    uninformative: Vec<bool>,
    /// One entry a point: its frequency.
    frequency: Vec<f64>,
    /// One entry a point: its log weight in the integral, `−∞` where the point was only scanned.
    log_weight: Vec<f64>,
    /// One entry a point: its log weight as a scan point (the mass of its cell), `−∞` elsewhere.
    scan_log_weight: Vec<f64>,
    /// `points × rows`, point-major: `ln m_j(p)`.
    log_read_probability: Vec<f64>,
    /// One entry a point: `Σ_j ln m_j(p)`.
    cohort_log_read_probability: Vec<f64>,
    /// `points × (ploidy + 1)`: the binomial genotype probabilities at each point.
    binomial: Vec<f64>,
    /// One entry a row: the log of the sample's leave-one-out total, for the scan.
    leave_one_out_total: Vec<f64>,
    /// One entry a point: one sample's leave-one-out log density, reused sample by sample.
    leave_one_out: Vec<f64>,
    /// `ploidy + 1` entries each: working rows for the Bernstein recurrences.
    bernstein_work: Vec<f64>,
    bernstein_lower: Vec<f64>,
    bernstein_lower2: Vec<f64>,
    /// `rows × genotypes`, in the genotype table's order: the answer.
    posterior: Vec<f64>,
    /// `rows × 2`: each sample's expected copies of the reference and the alternative.
    expected_copies: Vec<f64>,
    /// `rows × (ploidy + 1)`: each sample's **random-mating genotype prior given every other
    /// sample**, `E[C(m, k) p^k (1 − p)^(m − k)]` over `p` with its own reads left out, by
    /// alternative copies `k`. What a locus with more alleles builds its own prior from.
    random_mating_prior: Vec<f64>,
    /// `0, 1, …, ploidy`: the copies of each entry of a row handed over by copies.
    copies_in_order: Vec<u32>,
    /// The Gauss–Jacobi end rules for the last seed, which every site of a run shares.
    end_rules: Option<EndRules>,
    ploidy: usize,
    rows: usize,
}

/// The two ends' points for one seed: nodes in `[0, 1]` and normalised weights.
#[derive(Clone, Debug)]
struct EndRules {
    alpha_ref: f64,
    alpha_alt: f64,
    /// Left end: `t` in `[0, 1]` (the frequency is `p_e · t`), weights summing to one, for the
    /// weight `t^(α_alt − 1)`.
    left: ([f64; END_POINTS], [f64; END_POINTS]),
    /// Right end: `s` in `[0, 1]` (the frequency is `1 − p_e · s`), weights summing to one, for
    /// the weight `s^(α_ref − 1)`.
    right: ([f64; END_POINTS], [f64; END_POINTS]),
}

/// What one sample's row holds, as the caller hands it over.
pub(crate) struct SampleRow<'a> {
    /// The sample's genotype log-likelihoods, in the genotype table's order.
    pub(crate) log_likelihoods: &'a [LogProb],
    /// Its inbreeding coefficient.
    pub(crate) inbreeding: InbreedingF,
}

/// One sample's row already arranged by alternative copies: what a locus with more than two
/// alleles hands over once its minor alleles are taken together
/// (`calling_multiallelic_posterior.md` §3.2).
pub(crate) struct CopiesRow<'a> {
    /// `ploidy + 1` likelihoods, by copies of the alternative (the minor alleles together), on
    /// any common scale.
    pub(crate) likelihood_by_copies: &'a [f64],
    /// The likelihood of carrying only alternative copies identical by descent, on that scale.
    pub(crate) all_alternative_by_descent: f64,
    /// Its inbreeding coefficient.
    pub(crate) inbreeding: f64,
    /// Whether the sample's reads said nothing here.
    pub(crate) uninformative: bool,
}

impl ExactPosteriorScratch {
    /// Every sample's posterior over the genotypes of a two-allele locus.
    ///
    /// `alternative_copies[g]` is how many copies of the alternative allele genotype `g` of the
    /// table carries; `seed` is the locus's concentration, `[α_ref, α_alt]`.
    ///
    /// # Panics
    ///
    /// On a seed that is not two positive numbers, on no rows, and on a row whose width is not
    /// the genotype count.
    pub(crate) fn compute<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = SampleRow<'a>>,
        alternative_copies: &[u32],
        ploidy: usize,
        seed: [f64; 2],
    ) {
        let [alpha_ref, alpha_alt] = seed;
        assert!(
            alpha_ref.is_finite() && alpha_ref > 0.0 && alpha_alt.is_finite() && alpha_alt > 0.0,
            "the seed concentration is two positive numbers, got {seed:?}"
        );
        assert!(ploidy >= 1, "a ploidy is at least one");
        let genotypes = alternative_copies.len();
        assert_eq!(
            genotypes,
            ploidy + 1,
            "a two-allele locus of ploidy {ploidy} has {} genotypes, the table {genotypes}",
            ploidy + 1
        );
        let row_count = rows.len();
        assert!(row_count > 0, "a locus is called on at least one sample");
        self.load(rows, alternative_copies, ploidy);
        self.place_points(alpha_ref, alpha_alt);
        self.fill_posteriors(alternative_copies);
    }

    /// The same computation on rows already arranged by alternative copies, each with its own
    /// all-alternative likelihood under identity by descent. The answer is
    /// [`Self::random_mating_prior`] alone: the posterior and expected copies this also writes
    /// weigh the inbred all-alternative term by the row's last entry, not by its own likelihood
    /// (kept so two-allele sites keep their bits), and are not to be read.
    ///
    /// # Panics
    ///
    /// As [`Self::compute`], and on a row whose width is not `ploidy + 1` or whose largest
    /// likelihood is not positive and finite.
    pub(crate) fn compute_from_copies<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = CopiesRow<'a>>,
        ploidy: usize,
        seed: [f64; 2],
    ) {
        let [alpha_ref, alpha_alt] = seed;
        assert!(
            alpha_ref.is_finite() && alpha_ref > 0.0 && alpha_alt.is_finite() && alpha_alt > 0.0,
            "the seed concentration is two positive numbers, got {seed:?}"
        );
        assert!(ploidy >= 1, "a ploidy is at least one");
        assert!(rows.len() > 0, "a locus is called on at least one sample");
        let width = ploidy + 1;
        self.ploidy = ploidy;
        self.likelihood.clear();
        self.inbreeding.clear();
        self.uninformative.clear();
        self.all_alternative_by_descent.clear();
        for row in rows {
            assert_eq!(
                row.likelihood_by_copies.len(),
                width,
                "one likelihood a copy count"
            );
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
            self.inbreeding.push(row.inbreeding);
            self.uninformative.push(row.uninformative);
        }
        self.rows = self.inbreeding.len();
        self.bernstein_work.resize(width, 0.0);
        self.bernstein_lower.resize(width, 0.0);
        self.bernstein_lower2.resize(width, 0.0);
        let mut copies = std::mem::take(&mut self.copies_in_order);
        copies.clear();
        copies.extend(0..width as u32);
        self.place_points(alpha_ref, alpha_alt);
        self.fill_posteriors(&copies);
        self.copies_in_order = copies;
    }

    /// Sample `row`'s random-mating genotype prior given every other sample, by alternative
    /// copies `0..=ploidy`: `E[C(m, k) p^k (1 − p)^(m − k)]` with its own reads left out. Sums to
    /// one.
    pub(crate) fn random_mating_prior(&self, row: usize) -> &[f64] {
        let width = self.ploidy + 1;
        &self.random_mating_prior[row * width..(row + 1) * width]
    }

    /// Sample `row`'s posterior, in the genotype table's order.
    pub(crate) fn posterior(&self, row: usize) -> &[f64] {
        let width = self.ploidy + 1;
        &self.posterior[row * width..(row + 1) * width]
    }

    /// Sample `row`'s expected copies of `[reference, alternative]`: zero where its reads said
    /// nothing, as the loop holds them (`calling_em_loop.md` §7).
    pub(crate) fn expected_copies(&self, row: usize) -> [f64; 2] {
        [
            self.expected_copies[2 * row],
            self.expected_copies[2 * row + 1],
        ]
    }

    /// How many points the last site's integral used.
    #[cfg(test)]
    pub(crate) fn points_used(&self) -> usize {
        self.log_weight.iter().filter(|w| w.is_finite()).count()
    }

    fn load<'a>(
        &mut self,
        rows: impl Iterator<Item = SampleRow<'a>>,
        alternative_copies: &[u32],
        ploidy: usize,
    ) {
        let width = ploidy + 1;
        self.ploidy = ploidy;
        self.likelihood.clear();
        self.inbreeding.clear();
        self.uninformative.clear();
        self.all_alternative_by_descent.clear();
        for row in rows {
            assert_eq!(
                row.log_likelihoods.len(),
                width,
                "one log-likelihood a genotype: {width} genotypes and a row of {}",
                row.log_likelihoods.len()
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
            self.likelihood.resize(start + width, 0.0);
            for (genotype, l) in row.log_likelihoods.iter().enumerate() {
                let k = alternative_copies[genotype] as usize;
                self.likelihood[start + k] = float::exp(l.get() - largest);
            }
            self.all_alternative_by_descent
                .push(self.likelihood[start + ploidy]);
            self.inbreeding.push(row.inbreeding.get());
            self.uninformative
                .push(reads_said_nothing(row.log_likelihoods));
        }
        self.rows = self.inbreeding.len();
        self.bernstein_work.resize(width, 0.0);
        self.bernstein_lower.resize(width, 0.0);
        self.bernstein_lower2.resize(width, 0.0);
    }

    /// Add one point: its frequency, its weight in the integral and as a scan point, and every
    /// sample's `ln m_j(p)` there.
    fn add_point(&mut self, p: f64, log_weight: f64, scan_log_weight: f64) {
        let width = self.ploidy + 1;
        let start = self.binomial.len();
        self.binomial.resize(start + width, 0.0);
        bernstein(p, self.ploidy, &mut self.binomial[start..start + width]);
        let mut cohort = 0.0;
        for row in 0..self.rows {
            let lm = float::ln(
                self.read_probability_at(row, start, p)
                    .max(READ_PROBABILITY_FLOOR),
            );
            self.log_read_probability.push(lm);
            cohort += lm;
        }
        self.frequency.push(p);
        self.log_weight.push(log_weight);
        self.scan_log_weight.push(scan_log_weight);
        self.cohort_log_read_probability.push(cohort);
    }

    /// `m_j(p)` for sample `row`, from the binomial row starting at `binomial_start`.
    fn read_probability_at(&self, row: usize, binomial_start: usize, p: f64) -> f64 {
        let width = self.ploidy + 1;
        let l = &self.likelihood[row * width..(row + 1) * width];
        let b = &self.binomial[binomial_start..binomial_start + width];
        let outbred: f64 = l.iter().zip(b).map(|(l, b)| l * b).sum();
        let f = self.inbreeding[row];
        if f == 0.0 {
            outbred
        } else {
            (1.0 - f) * outbred + f * (l[0] * (1.0 - p) + self.all_alternative_by_descent[row] * p)
        }
    }

    fn clear_points(&mut self) {
        self.frequency.clear();
        self.log_weight.clear();
        self.scan_log_weight.clear();
        self.log_read_probability.clear();
        self.cohort_log_read_probability.clear();
        self.binomial.clear();
    }

    fn place_points(&mut self, alpha_ref: f64, alpha_alt: f64) {
        self.clear_points();
        let (a, b) = (alpha_alt, alpha_ref);
        let chromosomes = (self.ploidy * self.rows) as f64;
        let end_width = (END_CHROMOSOMES / chromosomes).min(END_WIDTH_MAX);
        let rules = self.end_rules_for(alpha_ref, alpha_alt).clone();

        // 1. The two ends. ∫_0^{p_e} p^{a−1} g dp = (p_e^a / a) Σ w_j g(p_e t_j), and the
        //    rest of the Beta, (1 − p)^{b−1}, is part of g; the right end likewise.
        let (t, w) = rules.left;
        for j in 0..END_POINTS {
            let p = end_width * t[j];
            let lw = float::ln(w[j]) + a * float::ln(end_width) - float::ln(a)
                + (b - 1.0) * float::ln_1p(-p);
            self.add_point(p, lw, lw);
        }
        let (s, w) = rules.right;
        for j in 0..END_POINTS {
            let p = 1.0 - end_width * s[j];
            let lw = float::ln(w[j]) + b * float::ln(end_width) - float::ln(b)
                + (a - 1.0) * float::ln(p);
            self.add_point(p, lw, lw);
        }

        // 3, first half. The scan: each cell's midpoint, weighted by its cell's mass for the scan.
        let z_low = logit(end_width);
        let z_high = logit(1.0 - end_width);
        let cell_width = (z_high - z_low) / SCAN_CELLS as f64;
        let scan_start = self.frequency.len();
        let mut best = (f64::NEG_INFINITY, z_low);
        for cell in 0..SCAN_CELLS {
            let z = z_low + (cell as f64 + 0.5) * cell_width;
            let p = expit(z);
            let log_density = log_beta_kernel(p, a, b);
            self.add_point(p, f64::NEG_INFINITY, float::ln(cell_width) + log_density);
            let cohort = self.cohort_log_read_probability[scan_start + cell] + log_density;
            if cohort > best.0 {
                best = (cohort, z);
            }
        }

        // 2. The peak.
        let peak = self
            .newton_peak(a, b, best.1, z_low, z_high)
            .and_then(|(mode, curvature)| {
                let sigma = 1.0 / (-curvature).sqrt();
                let low = (mode - PEAK_SIGMAS * sigma).max(z_low);
                let high = (mode + PEAK_SIGMAS * sigma).min(z_high);
                (high > low).then_some((low, high))
            });
        if let Some((low, high)) = peak {
            self.add_legendre(low, high, peak_rule(), a, b, true);
        }

        // 3, second half. Each sample's leave-one-out total over every point evaluated so far,
        // then the cells some sample's density reaches.
        let points = self.frequency.len();
        self.leave_one_out_total.clear();
        for row in 0..self.rows {
            let mut largest = f64::NEG_INFINITY;
            for t in 0..points {
                let w = self.scan_log_weight[t].max(self.log_weight[t]);
                let v = self.cohort_log_read_probability[t]
                    - self.log_read_probability[t * self.rows + row]
                    + w;
                largest = largest.max(v);
            }
            let mut sum = 0.0;
            for t in 0..points {
                let w = self.scan_log_weight[t].max(self.log_weight[t]);
                let v = self.cohort_log_read_probability[t]
                    - self.log_read_probability[t * self.rows + row]
                    + w;
                sum += float::exp(v - largest);
            }
            self.leave_one_out_total.push(largest + float::ln(sum));
        }
        let mut reached = [false; SCAN_CELLS];
        let threshold = float::ln(KEEP_TOLERANCE);
        for (cell, reached) in reached.iter_mut().enumerate() {
            let t = scan_start + cell;
            *reached = (0..self.rows).any(|row| {
                self.cohort_log_read_probability[t] - self.log_read_probability[t * self.rows + row]
                    + self.scan_log_weight[t]
                    - self.leave_one_out_total[row]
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
            match peak {
                Some((peak_low, peak_high)) if high > peak_low && low < peak_high => {
                    // The parts of the cell outside the peak's interval, each with its own points.
                    for (piece_low, piece_high) in [(low, peak_low), (peak_high, high)] {
                        if piece_high - piece_low > 1e-9 {
                            self.add_legendre(piece_low, piece_high, cell_rule(), a, b, false);
                        }
                    }
                }
                _ => {
                    // The whole cell: its midpoint is already a point, so only the weight changes,
                    // and the two outer points are added.
                    let half = 0.5 * cell_width;
                    let t = scan_start + cell;
                    let p = self.frequency[t];
                    self.log_weight[t] =
                        float::ln(cell_weights[1] * half) + log_beta_kernel(p, a, b);
                    for j in [0, 2] {
                        let z = low + half * (1.0 + cell_nodes[j]);
                        let p = expit(z);
                        let lw = float::ln(cell_weights[j] * half) + log_beta_kernel(p, a, b);
                        self.add_point(p, lw, f64::NEG_INFINITY);
                    }
                }
            }
        }
    }

    /// Gauss–Legendre points over `[low, high]` in `z`; with `scanned`, each also counts in the
    /// scan's totals.
    fn add_legendre(
        &mut self,
        low: f64,
        high: f64,
        rule: LegendreRule,
        a: f64,
        b: f64,
        scanned: bool,
    ) {
        let half = 0.5 * (high - low);
        for (x, w) in rule.0.iter().zip(rule.1) {
            let p = expit(low + half * (1.0 + x));
            let lw = float::ln(w * half) + log_beta_kernel(p, a, b);
            self.add_point(p, lw, if scanned { lw } else { f64::NEG_INFINITY });
        }
    }

    /// The cohort posterior's mode in `z` and its second derivative there, or `None` where it
    /// has no interior maximum (Newton ran to an edge, or the curvature is not negative).
    fn newton_peak(
        &mut self,
        a: f64,
        b: f64,
        start: f64,
        z_low: f64,
        z_high: f64,
    ) -> Option<(f64, f64)> {
        let m = self.ploidy;
        let mf = m as f64;
        let mut z = start;
        let mut curvature = 0.0;
        for _ in 0..NEWTON_STEPS {
            let p = expit(z);
            bernstein(p, m, &mut self.bernstein_work[..=m]);
            if m >= 1 {
                bernstein(p, m - 1, &mut self.bernstein_lower[..m]);
            }
            if m >= 2 {
                bernstein(p, m - 2, &mut self.bernstein_lower2[..m - 1]);
            }
            let (mut first_sum, mut second_sum) = (0.0, 0.0);
            for row in 0..self.rows {
                let l = &self.likelihood[row * (m + 1)..(row + 1) * (m + 1)];
                let f = self.inbreeding[row];
                let outbred: f64 = l
                    .iter()
                    .zip(&self.bernstein_work[..=m])
                    .map(|(l, b)| l * b)
                    .sum();
                let mut d1: f64 = (0..m)
                    .map(|k| (l[k + 1] - l[k]) * self.bernstein_lower[k])
                    .sum::<f64>()
                    * mf;
                let mut d2 = if m >= 2 {
                    (0..m - 1)
                        .map(|k| (l[k + 2] - 2.0 * l[k + 1] + l[k]) * self.bernstein_lower2[k])
                        .sum::<f64>()
                        * mf
                        * (mf - 1.0)
                } else {
                    0.0
                };
                let mut value = outbred;
                if f != 0.0 {
                    let by_descent = self.all_alternative_by_descent[row];
                    value = (1.0 - f) * outbred + f * (l[0] * (1.0 - p) + by_descent * p);
                    d1 = (1.0 - f) * d1 + f * (by_descent - l[0]);
                    d2 *= 1.0 - f;
                }
                let value = value.max(READ_PROBABILITY_FLOOR);
                first_sum += d1 / value;
                second_sum += (d2 * value - d1 * d1) / (value * value);
            }
            let q = p * (1.0 - p);
            let gradient = a * (1.0 - p) - b * p + q * first_sum;
            curvature = -(a + b) * q + q * ((1.0 - 2.0 * p) * first_sum + q * second_sum);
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

    fn fill_posteriors(&mut self, alternative_copies: &[u32]) {
        let m = self.ploidy;
        let width = m + 1;
        let points = self.frequency.len();
        self.posterior.clear();
        self.posterior.resize(self.rows * width, 0.0);
        self.expected_copies.clear();
        self.expected_copies.resize(self.rows * 2, 0.0);
        self.random_mating_prior.clear();
        self.random_mating_prior.resize(self.rows * width, 0.0);
        self.leave_one_out.resize(points, 0.0);
        let mut by_copies = [0.0_f64; 64];
        let mut random_mating = [0.0_f64; 64];
        assert!(
            width <= by_copies.len(),
            "ploidy {m} is above what this module handles"
        );
        for row in 0..self.rows {
            let mut largest = f64::NEG_INFINITY;
            for t in 0..points {
                let v = self.cohort_log_read_probability[t]
                    - self.log_read_probability[t * self.rows + row]
                    + self.log_weight[t];
                self.leave_one_out[t] = v;
                largest = largest.max(v);
            }
            let f = self.inbreeding[row];
            by_copies[..width].fill(0.0);
            random_mating[..width].fill(0.0);
            for t in 0..points {
                if !self.log_weight[t].is_finite() {
                    continue;
                }
                let e = float::exp(self.leave_one_out[t] - largest);
                let binomial = &self.binomial[t * width..(t + 1) * width];
                for k in 0..width {
                    by_copies[k] += e * (1.0 - f) * binomial[k];
                    random_mating[k] += e * binomial[k];
                }
                if f != 0.0 {
                    let p = self.frequency[t];
                    by_copies[0] += e * f * (1.0 - p);
                    by_copies[m] += e * f * p;
                }
            }
            // The binomial terms sum to one at every point, so their total is the weights' total.
            let weights: f64 = random_mating[..width].iter().sum();
            for (slot, value) in self.random_mating_prior[row * width..(row + 1) * width]
                .iter_mut()
                .zip(&random_mating[..width])
            {
                *slot = value / weights;
            }
            let l = &self.likelihood[row * width..(row + 1) * width];
            let mut total = 0.0;
            for k in 0..width {
                by_copies[k] *= l[k];
                total += by_copies[k];
            }
            assert!(
                total > 0.0 && total.is_finite(),
                "sample row {row}'s posterior has no mass: total {total}"
            );
            let out = &mut self.posterior[row * width..(row + 1) * width];
            for (genotype, slot) in out.iter_mut().enumerate() {
                *slot = by_copies[alternative_copies[genotype] as usize] / total;
            }
            if !self.uninformative[row] {
                let alternative: f64 = (0..width).map(|k| k as f64 * by_copies[k] / total).sum();
                self.expected_copies[2 * row] = m as f64 - alternative;
                self.expected_copies[2 * row + 1] = alternative;
            }
        }
    }

    fn end_rules_for(&mut self, alpha_ref: f64, alpha_alt: f64) -> &EndRules {
        let stale = self
            .end_rules
            .as_ref()
            .is_none_or(|r| r.alpha_ref != alpha_ref || r.alpha_alt != alpha_alt);
        if stale {
            let left = jacobi_unit(0.0, alpha_alt - 1.0, false);
            let right = jacobi_unit(alpha_ref - 1.0, 0.0, true);
            self.end_rules = Some(EndRules {
                alpha_ref,
                alpha_alt,
                left,
                right,
            });
        }
        self.end_rules.as_ref().expect("filled above")
    }
}

/// `C(m, k) p^k (1 − p)^(m − k)` for `k = 0..=m`, by de Casteljau's recurrence, which never
/// subtracts.
fn bernstein(p: f64, m: usize, out: &mut [f64]) {
    debug_assert_eq!(out.len(), m + 1);
    out[0] = 1.0;
    for degree in 1..=m {
        out[degree] = p * out[degree - 1];
        for k in (1..degree).rev() {
            out[k] = (1.0 - p) * out[k] + p * out[k - 1];
        }
        out[0] *= 1.0 - p;
    }
}

/// `ln(p^a (1 − p)^b)`: the Beta density in `z = logit p`, up to its normalising constant,
/// which every point shares and the posterior's normalisation removes.
fn log_beta_kernel(p: f64, a: f64, b: f64) -> f64 {
    a * float::ln(p) + b * float::ln_1p(-p)
}

fn logit(p: f64) -> f64 {
    float::ln(p / (1.0 - p))
}

fn expit(z: f64) -> f64 {
    1.0 / (1.0 + float::exp(-z))
}

/// Gauss–Legendre nodes and weights on `[−1, 1]`, ascending, as constants: the same bits on every
/// platform, with no maths library at start-up (numpy's `leggauss`, to the last digit `repr` prints;
/// checked by `the_legendre_tables_integrate_every_power_they_should`).
type LegendreRule = (&'static [f64], &'static [f64]);

const PEAK_NODES: [f64; PEAK_POINTS] = [
    -0.9951872199970213,
    -0.9747285559713095,
    -0.9382745520027328,
    -0.8864155270044011,
    -0.820001985973903,
    -0.7401241915785544,
    -0.6480936519369755,
    -0.5454214713888396,
    -0.4337935076260451,
    -0.3150426796961634,
    -0.1911188674736163,
    -0.06405689286260563,
    0.06405689286260563,
    0.1911188674736163,
    0.3150426796961634,
    0.4337935076260451,
    0.5454214713888396,
    0.6480936519369755,
    0.7401241915785544,
    0.820001985973903,
    0.8864155270044011,
    0.9382745520027328,
    0.9747285559713095,
    0.9951872199970213,
];
const PEAK_WEIGHTS: [f64; PEAK_POINTS] = [
    0.012341229799986784,
    0.028531388628933684,
    0.04427743881741942,
    0.059298584915436534,
    0.07334648141108027,
    0.08619016153195343,
    0.09761865210411409,
    0.10744427011596573,
    0.11550566805372571,
    0.12167047292780352,
    0.1258374563468285,
    0.1279381953467523,
    0.1279381953467523,
    0.1258374563468285,
    0.12167047292780352,
    0.11550566805372571,
    0.10744427011596573,
    0.09761865210411409,
    0.08619016153195343,
    0.07334648141108027,
    0.059298584915436534,
    0.04427743881741942,
    0.028531388628933684,
    0.012341229799986784,
];
const CELL_NODES: [f64; CELL_POINTS] = [-0.7745966692414834, 0.0, 0.7745966692414834];
const CELL_WEIGHTS: [f64; CELL_POINTS] =
    [0.5555555555555555, 0.888888888888889, 0.5555555555555555];

fn peak_rule() -> LegendreRule {
    (&PEAK_NODES, &PEAK_WEIGHTS)
}

fn cell_rule() -> LegendreRule {
    (&CELL_NODES, &CELL_WEIGHTS)
}

/// Gauss–Jacobi points for the weight `(1 − x)^α (1 + x)^β` on `[−1, 1]`, mapped to `[0, 1]`
/// and with weights summing to one: [`END_POINTS`] of them, for the two end pieces.
fn jacobi_unit(alpha: f64, beta: f64, flip: bool) -> ([f64; END_POINTS], [f64; END_POINTS]) {
    let (nodes, weights) = jacobi_rule(END_POINTS, alpha, beta, flip);
    let mut n = [0.0; END_POINTS];
    let mut w = [0.0; END_POINTS];
    n.copy_from_slice(&nodes);
    w.copy_from_slice(&weights);
    (n, w)
}

/// `n` Gauss–Jacobi points for the weight `(1 − x)^α (1 + x)^β` on `[−1, 1]`, mapped to
/// `[0, 1]`, with weights summing to one (Golub–Welsch). Without `flip`, the unit coordinate is
/// `t = (1 + x)/2`, so `t^β` is the singular factor; with it, `s = (1 − x)/2`, so `s^α` is.
///
/// Allocates: it runs once per seed, not per site.
fn jacobi_rule(n: usize, alpha: f64, beta: f64, flip: bool) -> (Vec<f64>, Vec<f64>) {
    let s = alpha + beta;
    let mut diagonal = vec![0.0; n];
    let mut off = vec![0.0; n];
    diagonal[0] = (beta - alpha) / (s + 2.0);
    for k in 1..n {
        let kf = k as f64;
        let two_k_s = 2.0 * kf + s;
        diagonal[k] = (beta * beta - alpha * alpha) / (two_k_s * (two_k_s + 2.0));
        // b_k² = 4k(k+α)(k+β)(k+α+β) / ((2k+s)²(2k+s+1)(2k+s−1)); at k = 1 the last factor of
        // each side is the same (1 + s), which cancels — and is zero at s = −1.
        let tail = if k == 1 {
            1.0
        } else {
            (kf + s) / (two_k_s - 1.0)
        };
        off[k] = (4.0 * kf * (kf + alpha) * (kf + beta) * tail
            / (two_k_s * two_k_s * (two_k_s + 1.0)))
            .sqrt();
    }
    let mut first_row = vec![0.0; n];
    first_row[0] = 1.0;
    tridiagonal_eigen(&mut diagonal, &mut off, &mut first_row);
    let total: f64 = first_row.iter().map(|v| v * v).sum();
    let nodes = diagonal
        .iter()
        .map(|x| {
            if flip {
                0.5 * (1.0 - x)
            } else {
                0.5 * (1.0 + x)
            }
        })
        .collect();
    let weights = first_row.iter().map(|v| v * v / total).collect();
    (nodes, weights)
}

/// Eigenvalues of the symmetric tridiagonal matrix (`diagonal`, `off[1..]` below it) into
/// `diagonal`, and the first component of each eigenvector into `first_row` (implicit QL).
fn tridiagonal_eigen(diagonal: &mut [f64], off: &mut [f64], first_row: &mut [f64]) {
    let n = diagonal.len();
    // shift the sub-diagonal so off[i] couples i and i+1
    for i in 1..n {
        off[i - 1] = off[i];
    }
    off[n - 1] = 0.0;
    for l in 0..n {
        let mut iterations = 0;
        loop {
            let mut m = l;
            while m + 1 < n {
                let dd = diagonal[m].abs() + diagonal[m + 1].abs();
                if off[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iterations += 1;
            assert!(
                iterations < 60,
                "the tridiagonal eigenproblem did not converge"
            );
            let mut g = (diagonal[l + 1] - diagonal[l]) / (2.0 * off[l]);
            let mut r = (g * g + 1.0).sqrt();
            g = diagonal[m] - diagonal[l] + off[l] / (g + r.copysign(g));
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut i = m;
            let mut underflow = false;
            while i > l {
                i -= 1;
                let f = s * off[i];
                let b = c * off[i];
                r = (f * f + g * g).sqrt();
                off[i + 1] = r;
                if r == 0.0 {
                    diagonal[i + 1] -= p;
                    off[m] = 0.0;
                    underflow = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = diagonal[i + 1] - p;
                r = (diagonal[i] - g) * s + 2.0 * c * b;
                p = s * r;
                diagonal[i + 1] = g + p;
                g = c * r - b;
                let z = first_row[i + 1];
                first_row[i + 1] = s * first_row[i] + c * z;
                first_row[i] = c * first_row[i] - s * z;
            }
            if underflow {
                continue;
            }
            diagonal[l] -= p;
            off[l] = g;
            off[m] = 0.0;
        }
    }
}

pub(crate) mod groups;
pub(crate) mod minor_alleles;

#[cfg(test)]
mod tests;
