//! The per-locus hidden-paralog scoring function (Q3).
//!
//! [`score_locus_for_paralogy`] asks, at one locus, which of two stories
//! better explains all the samples' coverage and allele counts:
//!
//! - **H1 — a real, single-copy variant.** The allele frequency `p` is
//!   marginalised under the folded site-frequency-spectrum prior
//!   `∝ 1/(p(1−p))` on `[1/2N, 1−1/2N]`; per sample the genotype prior is the
//!   Wright inbreeding-adjusted HWE with the sample's `F`, the allele factor
//!   is a beta-binomial over `vaf ∈ {ε, ½, 1−ε}` (see [`AlleleFactor`]), and coverage is
//!   `~ Normal(1, σ₀)`
//!   *independent of genotype*.
//! - **H2 — a hidden (reference-collapsed) paralog.** Per carrier
//!   configuration `(T, m)` (total copies `T ∈ {3,4,6,8}`, keeping only the
//!   single-PSV `m = 1` and balanced `m ≈ T/2`), a carrier has coverage
//!   `~ Normal(T/2, σ₀·√(T/2))` and `vaf = m/T < 1`; a non-carrier is
//!   single-copy REF. Carrier vs non-carrier follows the Wright dosage HWE in
//!   the carrier frequency `q`, marginalised over `configuration × q`.
//!
//! The result is `paralog_log_likelihood_ratio = logL(H2) − logL(H1)`, a
//! **pure** likelihood ratio (nothing added — MQDiff is shared with
//! introgression and stays a VCF INFO field, spec §2–§3), so the prior/FDR
//! step (Q5) can treat it as a Bayes factor. Both hypotheses are *marginal*
//! (log-sum-exp over their grids, not maximised — averaging charges each
//! hypothesis for its flexibility). Because every H2 carrier has `vaf < 1`, a
//! confidently hom-alt sample is near-impossible under H2 — the hom-alt veto
//! falls out for free.
//!
//! Faithful to the prototype `benchmarks/tomato2/src/build_paralog_lr.py`,
//! with the production divergences settled in arch Premise 2 / spec §5:
//! per-sample σ₀ (from each sample's [`SingleCopyCoverageModel`]), the
//! folded-SFS `p` prior, and MQDiff excluded from the score.
//!
//! [`SingleCopyCoverageModel`]: crate::paralog::SingleCopyCoverageModel
//!
//! ---
//!
//! **ng's copy, released from the textual guard on 2026-09-09.** Everything above and below
//! this note began as `src/paralog/locus_score.rs`, line for line and byte for byte, and
//! **one function no longer is**: [`log_add_exp`] skips its `log1p` where the series of
//! `ln(1 + x)` is already exact in the sum it goes into. `log1p` was 52.6% of the
//! hidden-duplication filter's scoring pass and that pass was 31% of a `call-from-psps` run.
//! The textual guard released this file (and was itself deleted with production); **what
//! replaced the textual guarantee is the numeric one**, below. The model's constants are the
//! tomato2 prototype's, inherited and **not re-measured**
//! (`doc/devel/ng/spec/hidden_paralog_filter.md` §3.2, plan step A2).
//!
//! **Nothing else here may drift, and the release does not license it to.** A second departure
//! wants the same treatment this one got: a reason that is a measurement, a bound derived from
//! the arithmetic rather than from a sweep, and the differential below re-read afterwards.
//!
//! **The second departure (2026-09-14): every `exp`, `ln` and `ln_1p` here goes through
//! [`crate::float`]**, the libm crate, so the score is the same on macOS and Linux; production
//! used the platform's library. The reason is `doc/devel/implementation_plans/portable_float.md`,
//! and the measurements are its step A2 and A3 reports. The differential's widest gap over its 800
//! randomised loci went from exactly zero to 3.6e-12 nats, and it is pinned at 1e-10.
//!
//! **The third departure (2026-10-21) changes the statistic, and the owner ruled it**: every
//! allele factor, under both stories, is a beta-binomial with dispersion
//! [`DEFAULT_ALLELE_DISPERSION`](super::DEFAULT_ALLELE_DISPERSION) where production's was a strict
//! binomial, because the binomial let one site's split count for more evidence the deeper the site
//! was read, without limit (`doc/devel/reports/ng_dup_filter_allele_balance_2026-10-21.md`). At zero
//! dispersion the factor is production's binomial from production's own logarithms, and the
//! differential below runs there.
//!
//! **The fourth departure (2026-11-05): both hypotheses multiply a group of samples' terms as
//! probabilities and take one logarithm a group**, where production took an `exp` and a `log1p`
//! a sample — see [`h1_log_likelihood`] and [`SAMPLES_A_PRODUCT`]. The reason is a measurement:
//! the scoring pass was 13.7 s of a 108 s `call-from-psps` run on 59 tomato2 samples, almost all
//! of it those calls, and is 3.0 s after it. The bound is the arithmetic's: a group's product of
//! sixteen terms, each between its floor and three, carries about sixteen roundings where the
//! sums carried two a sample, a few times 1e-16 of a log-likelihood of hundreds; and a group
//! whose product is not a normal number is summed a sample at a time as before.
//! `the_products_over_groups_give_the_log_space_sums` holds both to the old sums within 1e-9
//! nats on loci built to reach that fallback, and the differential's widest gap went from
//! 3.6e-12 to 7.3e-12 nats. The VCF of that run is unchanged.
//!
//! **The fifth departure (2026-12-31): the alternative share every story expects of a sample allows
//! for the reads stutter moves between its reference and alternative counts**
//! ([`StutterShares`], spec §3.2). A sample none of whose reads stutter moves is scored with the
//! factors precomputed for the pass, so its terms are the same bits as before.
//!
//! **What proves the copy computes what it was copied from is not this file's tests.**
//! They are production's, transcribed, so they pass on both trees whatever either does.
//! `production_parity.rs` feeds ng's copy the randomised inputs production was run on, and
//! compares against production's answers frozen in `testdata/production_parity_answers.tsv` — at
//! cohort sizes 1, 2, 10 and 63, with absent samples, zero-read samples and degenerate σ₀
//! among them — and asserts the two counts equal exactly and the likelihood ratio and both
//! log-likelihoods **within 1e-9 nats**, a wall derived from the series' truncation term.
//! **The gap it measures was exactly zero** until the maths moved to libm on 2026-09-14, and is
//! now 7.3e-12 nats. **One sample is in that set deliberately** (spec §4): the
//! folded site-frequency-spectrum grid degenerates to a single point at `N = 1`, and
//! nothing had exercised the copied precompute there.

use super::ParalogModelParams;
use crate::float;
use crate::genetics::{
    PROBABILITY_FLOOR, lgamma, linear_grid_point, sfs_grid_point, wright_genotype_log_priors,
};
use crate::stutter_shares::StutterShares;

/// One sample's evidence at a locus — built for *every* locus scored, not
/// only known paralogs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SampleObservation {
    /// Window depth expressed in copies (`1.0 = one copy`; from the
    /// [`SingleCopyCoverageModel`]). Winsorised to
    /// `params.max_relative_copy_number` inside the scorer.
    ///
    /// [`SingleCopyCoverageModel`]: crate::paralog::SingleCopyCoverageModel
    pub relative_copy_number: f64,
    /// Reads supporting the ALT allele(s) (`AD` alt).
    pub alt_reads: u32,
    /// Total reads at the site (`AD` sum).
    pub total_reads: u32,
    /// The sample's inbreeding coefficient `F` (selfer ↔ outbred), `[0, 0.99]`.
    pub inbreeding_coefficient: f64,
    /// What stutter moves between `alt_reads` and the reference's reads here.
    pub stutter: StutterShares,
}

/// All samples' evidence at one locus. `samples[i] == None` means sample `i`
/// has no usable data here; the slice length is the cohort size `N` (used
/// for the SFS floor `1/2N`).
#[derive(Debug, Clone, Copy)]
pub struct LocusObservations<'a> {
    /// Per-cohort-sample evidence, `None` where unusable.
    pub samples: &'a [Option<SampleObservation>],
}

/// The paralog verdict for one locus.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParalogScore {
    /// `logL(H2) − logL(H1)`: a *pure* likelihood ratio. `> 0` favours a
    /// hidden paralog, `< 0` a real single-copy variant.
    pub paralog_log_likelihood_ratio: f64,
    /// Samples with usable data that entered the score.
    pub samples_used: usize,
    /// Confident hom-alt carriers (`vaf > homalt_vaf_threshold` and
    /// `total_reads >= homalt_min_depth`) — the hom-alt veto signal.
    pub confident_homalt_carriers: usize,
    /// `logL(H1)` — log P(data | real variant). Exposed for the parity check.
    pub log_likelihood_real_variant: f64,
    /// `logL(H2)` — log P(data | hidden paralog). Exposed for the parity check.
    pub log_likelihood_hidden_paralog: f64,
}

impl ParalogScore {
    /// The neutral verdict for a locus with no usable samples: a zero
    /// likelihood ratio (neither hypothesis is favoured).
    fn neutral() -> Self {
        Self {
            paralog_log_likelihood_ratio: 0.0,
            samples_used: 0,
            confident_homalt_carriers: 0,
            log_likelihood_real_variant: 0.0,
            log_likelihood_hidden_paralog: 0.0,
        }
    }
}

/// `0.5·ln(2π)` — the constant term of a Normal log-density.
const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_7;

/// A usable sample paired with its one-copy relative-depth SD (σ₀). Formed
/// once in [`score_locus_for_paralogy`] after validation (coverage
/// winsorised, `alt_reads ≤ total_reads`, σ₀ finite and `> 0`) so both
/// likelihood functions see a consistent, already-checked pair.
#[derive(Debug, Clone, Copy)]
struct UsableSample {
    observation: SampleObservation,
    single_copy_depth_sd: f64,
    /// The sample's original index in the cohort-length `observations.samples`
    /// slice — used to index the precomputed per-sample log-prior tables, which
    /// are keyed by cohort position (not by the compacted `usable` position).
    cohort_index: usize,
}

/// One H2 carrier configuration `(T, m)`: the coverage mean `T/2`, its σ
/// scale `√(T/2)`, and the allele factor for `vaf = m/T`.
#[derive(Debug, Clone, Copy)]
struct CarrierConfig {
    coverage_mean: f64,
    coverage_sigma_factor: f64,
    /// `m/T`: the share of the carrier's copies that are the alternative.
    alternative_copies_share: f64,
    allele: AlleleFactor,
}

/// **How one story scores a sample's read split at one allele share**, with everything that does
/// not depend on the read counts computed once per pass.
///
/// A beta-binomial with mean `vaf` and read-to-read correlation `ρ`
/// ([`ParalogModelParams::allele_dispersion`]): `ln B(k + a, n − k + b) − ln B(a, b)` with
/// `a = vaf·s`, `b = (1 − vaf)·s`, `s = (1 − ρ)/ρ`. At `ρ = 0` it is production's strict binomial,
/// computed from production's own logarithms, so a zero dispersion reproduces production's score
/// bit for bit. Both forms leave out the binomial coefficient, which is the same under every story
/// and cancels in the ratio.
#[derive(Debug, Clone, Copy)]
struct AlleleFactor {
    log_vaf: f64,
    log1m_vaf: f64,
    /// `None` is the strict binomial.
    beta: Option<BetaShape>,
}

/// The beta-binomial's shape for one allele share, and the `ln B(a, b)` it subtracts.
#[derive(Debug, Clone, Copy)]
struct BetaShape {
    alt: f64,
    reference: f64,
    total: f64,
    log_beta: f64,
}

impl AlleleFactor {
    /// `log_vaf` and `log1m_vaf` are passed rather than derived from `vaf`, because
    /// `ln(1 − (1 − ε))` is not `ln ε` in floating point and production used the latter.
    fn new(vaf: f64, log_vaf: f64, log1m_vaf: f64, dispersion: f64) -> Self {
        let beta = (dispersion > 0.0).then(|| {
            let total = (1.0 - dispersion) / dispersion;
            let alt = vaf * total;
            let reference = (1.0 - vaf) * total;
            BetaShape {
                alt,
                reference,
                total,
                log_beta: lgamma(alt) + lgamma(reference) - lgamma(total),
            }
        });
        Self {
            log_vaf,
            log1m_vaf,
            beta,
        }
    }

    /// The log-likelihood of `alt_reads` ALT and `ref_reads` REF reads at this share.
    fn log_likelihood(&self, alt_reads: f64, ref_reads: f64) -> f64 {
        match self.beta {
            None => alt_reads * self.log_vaf + ref_reads * self.log1m_vaf,
            Some(shape) => {
                lgamma(alt_reads + shape.alt) + lgamma(ref_reads + shape.reference)
                    - lgamma(alt_reads + ref_reads + shape.total)
                    - shape.log_beta
            }
        }
    }
}

/// Per-pass, locus-**invariant** scoring inputs, built once and reused for every
/// locus in a calibrate / write pass.
///
/// Everything here is a pure function of the model params and the cohort's
/// per-sample inbreeding coefficients `F` — both fixed across all loci in a
/// pass — so recomputing it per locus (as the scorer used to) is wasted work.
/// The two dominant terms are the genotype/carrier log-prior **tables**, indexed
/// by `[grid_point][cohort_sample]`: `wright` (H1's Wright HWE genotype
/// log-priors at each SFS grid point) and `carrier_probs` (H2's carrier /
/// non-carrier log-probabilities at each carrier-frequency grid point). Both are
/// keyed by the sample's **original cohort index**, because a locus's usable
/// samples are a variable-length subset (some drop out per locus).
///
/// Build it once with [`ParalogScorePrecompute::new`] from the same
/// `ParalogModelParams` and cohort-length inbreeding slice the pass uses, then
/// pass `&self` to [`score_locus_for_paralogy`]. Because the values stored are
/// the exact logarithms the old inline code produced (same grids, same `F`,
/// same helper functions), the per-locus likelihood ratio is **bit-identical**
/// to recomputing them.
#[derive(Debug, Clone)]
pub struct ParalogScorePrecompute {
    /// Cohort size `N` the tables were built for (the SFS floor `1/2N` and the
    /// table strides depend on it); a locus whose cohort size differs is a
    /// precondition failure (neutral score), never a silently-truncated table.
    cohort_size: usize,
    // --- scalar params the per-locus winsor / hom-alt veto still needs ---
    max_relative_copy_number: f64,
    homalt_vaf_threshold: f64,
    homalt_min_depth: u32,
    // --- H1 (real single-copy variant) ---
    /// Number of SFS grid points (`params.allele_freq_prior.n_points`).
    sfs_points: usize,
    /// Per SFS grid point: the (un-normalised) folded-SFS log-weight
    /// `-(ln p + ln(1−p))`. Length `sfs_points`.
    sfs_log_weight: Vec<f64>,
    /// Wright genotype log-priors `(hom-ref, het, hom-alt)`, row-major
    /// `[sfs_point * cohort_size + cohort_sample]`.
    wright: Vec<[f64; 3]>,
    /// The same priors as probabilities, `exp` of [`wright`](Self::wright), for the products
    /// [`h1_log_likelihood`] takes over a group of samples.
    wright_probabilities: Vec<[f64; 3]>,
    /// H1 genotype allele factors `[hom-ref ε, het ½, hom-alt 1−ε]` — depend only on `ε` and
    /// the dispersion.
    allele_h1: [AlleleFactor; 3],
    // --- H2 (hidden paralog) ---
    /// The kept carrier configurations `(T, m)`.
    configs: Vec<CarrierConfig>,
    /// Number of carrier-frequency grid points (`params.carrier_freq_grid.n_points`).
    carrier_freq_points: usize,
    /// Carrier / non-carrier log-probabilities `(log P(non-carrier), log
    /// P(carrier))`, row-major `[carrier_freq_point * cohort_size +
    /// cohort_sample]`.
    carrier_probs: Vec<(f64, f64)>,
    /// The same as probabilities, `exp` of [`carrier_probs`](Self::carrier_probs), for the
    /// products [`h2_log_likelihood`] takes over a group of samples.
    carrier_probabilities: Vec<(f64, f64)>,
    /// `ε`, the share of a homozygote's reads expected to show the other allele through a wrong
    /// base or a wrong placement.
    pseudocount_vaf: f64,
    /// The beta-binomial's dispersion, for the factors a stuttering sample needs of its own.
    allele_dispersion: f64,
    /// The one-copy samples' genotype priors when they may carry either allele, row-major
    /// `[allele_frequency_point * cohort_size + cohort_sample]`, at
    /// [`ONE_COPY_FREQUENCY_POINTS`] frequencies; empty under production's model.
    one_copy_genotype_priors: Vec<[f64; 3]>,
}

/// **At how many frequencies of the alternative allele among the one-copy samples
/// [`polymorphic_duplication_log_likelihood`] is evaluated.** They are evenly spaced in
/// `ln(p / (1 − p))` between `1/2N` and `1 − 1/2N`, where H1's prior `1/(p(1 − p))` is flat, so
/// every point weighs the same.
const ONE_COPY_FREQUENCY_POINTS: usize = 24;

impl ParalogScorePrecompute {
    /// Build the per-pass tables from the model params and the cohort's
    /// per-sample inbreeding coefficients (`inbreeding[i]` is sample `i`'s `F`,
    /// `0.0` for an absent/outbred sample). `inbreeding.len()` is the cohort size
    /// `N` — every locus scored with this precompute must have the same cohort
    /// size (its `observations.samples.len()`).
    ///
    /// `samples_able_to_score` is the `N` of the SFS floor `1/2N`: the samples
    /// that can contribute an observation at all, which leaves out a sample with
    /// no coverage model. Counting such a sample would move every ratio when a
    /// sample with no reads joins the run. It is floored at one, so a run where
    /// no sample can score still builds a grid (every locus scores neutral).
    pub fn new(
        params: &ParalogModelParams,
        inbreeding: &[f64],
        samples_able_to_score: usize,
    ) -> Self {
        let cohort_size = inbreeding.len();
        let eps = params.pseudocount_vaf;
        let dispersion = params.allele_dispersion;
        let (ln_eps, ln_1m_eps, ln_half) = (float::ln(eps), float::ln(1.0 - eps), float::ln(0.5));

        // H1 SFS grid + Wright table.
        let sfs_points = params.allele_freq_prior.n_points;
        let inv2n = 1.0 / (2.0 * samples_able_to_score.max(1) as f64);
        let mut sfs_log_weight = Vec::with_capacity(sfs_points);
        let mut wright = Vec::with_capacity(sfs_points * cohort_size);
        for i in 0..sfs_points {
            let p = sfs_grid_point(i, sfs_points, inv2n);
            sfs_log_weight.push(-float::ln(p * (1.0 - p)));
            for &f in inbreeding {
                let (log_homref, log_het, log_homalt) = wright_genotype_log_priors(p, f);
                wright.push([log_homref, log_het, log_homalt]);
            }
        }

        // H2 carrier configs + carrier-frequency table.
        let configs = enumerate_carrier_configs(params);
        let grid = params.carrier_freq_grid;
        let carrier_freq_points = grid.n_points;
        let mut carrier_probs = Vec::with_capacity(carrier_freq_points * cohort_size);
        for iq in 0..carrier_freq_points {
            let q = linear_grid_point(iq, carrier_freq_points, grid.lo, grid.hi);
            for &f in inbreeding {
                // Wright dosage HWE: P(non-carrier) = (1−q)² + F·q(1−q), floored
                // exactly as the old inline code did so the logarithm is identical.
                let p_noncarrier =
                    ((1.0 - q) * (1.0 - q) + f * q * (1.0 - q)).max(PROBABILITY_FLOOR);
                carrier_probs.push((
                    float::ln(p_noncarrier),
                    float::ln((1.0 - p_noncarrier).max(PROBABILITY_FLOOR)),
                ));
            }
        }

        let mut one_copy_genotype_priors = Vec::new();
        if params.one_copy_samples_carry_either_allele {
            let highest_logit = float::ln((1.0 - inv2n) / inv2n);
            for i in 0..ONE_COPY_FREQUENCY_POINTS {
                let logit =
                    linear_grid_point(i, ONE_COPY_FREQUENCY_POINTS, -highest_logit, highest_logit);
                let p = 1.0 / (1.0 + float::exp(-logit));
                for &f in inbreeding {
                    let (homref, het, homalt) = wright_genotype_log_priors(p, f);
                    one_copy_genotype_priors.push([homref, het, homalt].map(float::exp));
                }
            }
        }

        Self {
            cohort_size,
            max_relative_copy_number: params.max_relative_copy_number,
            homalt_vaf_threshold: params.homalt_vaf_threshold,
            homalt_min_depth: params.homalt_min_depth,
            sfs_points,
            sfs_log_weight,
            wright_probabilities: wright.iter().map(|priors| priors.map(float::exp)).collect(),
            wright,
            allele_h1: [
                AlleleFactor::new(eps, ln_eps, ln_1m_eps, dispersion),
                AlleleFactor::new(0.5, ln_half, ln_half, dispersion),
                AlleleFactor::new(1.0 - eps, ln_1m_eps, ln_eps, dispersion),
            ],
            configs,
            carrier_freq_points,
            carrier_probabilities: carrier_probs
                .iter()
                .map(|&(noncarrier, carrier)| (float::exp(noncarrier), float::exp(carrier)))
                .collect(),
            carrier_probs,
            pseudocount_vaf: eps,
            allele_dispersion: dispersion,
            one_copy_genotype_priors,
        }
    }

    /// **The allele factors of a one-copy sample's three genotypes**, homozygous reference first.
    ///
    /// Where stutter moves reads in this sample, the expected alternative share is `ε` and `1 − ε`
    /// with the moved reads added (spec §3.2): a read of a reference molecule is counted to an
    /// alternative with probability `s`, and `ε` then acts on what the read shows, which gives
    /// `ε + s(1 − 2ε)`.
    fn one_copy_alleles(&self, sample: &SampleObservation) -> [AlleleFactor; 3] {
        if sample.stutter == StutterShares::NONE {
            return self.allele_h1;
        }
        let eps = self.pseudocount_vaf;
        let from_reference = sample.stutter.reference_as_alternative();
        let from_alternative = sample.stutter.alternative_as_reference();
        [
            eps + from_reference * (1.0 - 2.0 * eps),
            0.5 * (1.0 - from_alternative) + 0.5 * from_reference,
            1.0 - eps - from_alternative * (1.0 - 2.0 * eps),
        ]
        .map(|share| self.allele_at(share))
    }

    /// **The allele factor of a carrier of `config`**: its copies' reads, each moved as stutter
    /// moves the reads of its allele.
    fn carrier_allele(&self, config: &CarrierConfig, sample: &SampleObservation) -> AlleleFactor {
        if sample.stutter == StutterShares::NONE {
            return config.allele;
        }
        let alternative = config.alternative_copies_share;
        self.allele_at(
            alternative * (1.0 - sample.stutter.alternative_as_reference())
                + (1.0 - alternative) * sample.stutter.reference_as_alternative(),
        )
    }

    /// The factor at one expected alternative share, held within `[ε, 1 − ε]`: a wrong base or a
    /// wrong placement is always possible.
    fn allele_at(&self, share: f64) -> AlleleFactor {
        let share = share.clamp(self.pseudocount_vaf, 1.0 - self.pseudocount_vaf);
        AlleleFactor::new(
            share,
            float::ln(share),
            float::ln(1.0 - share),
            self.allele_dispersion,
        )
    }
}

/// Score one locus for paralogy. `single_copy_depth_sd` holds each sample's
/// σ₀ (one-copy relative-depth SD), indexed parallel to
/// `observations.samples`; `precompute` holds the per-pass locus-invariant
/// tables built once via [`ParalogScorePrecompute::new`] (for the same model
/// params + cohort inbreeding). Pure: same inputs → same output, no state.
pub fn score_locus_for_paralogy(
    observations: &LocusObservations,
    single_copy_depth_sd: &[f64],
    precompute: &ParalogScorePrecompute,
) -> ParalogScore {
    let cohort_size = observations.samples.len();
    // A σ₀ slice or precompute table out of step with the observations would
    // silently truncate the cohort via the `zip` / table indexing below (the SFS
    // floor `1/2N` still counts the dropped sample), so a mismatch is a hard
    // precondition failure → neutral, not a plausible-but-wrong score.
    if cohort_size == 0
        || precompute.configs.is_empty()
        || single_copy_depth_sd.len() != cohort_size
        || precompute.cohort_size != cohort_size
    {
        return ParalogScore::neutral();
    }

    // Winsorise coverage and pair each usable sample with its σ₀ + cohort index,
    // dropping samples whose σ₀ is degenerate (an unfit coverage model → `≤ 0` or
    // non-finite would make the Normal term `NaN`).
    let cmax = precompute.max_relative_copy_number;
    // Presized to the cohort (the max possible usable count) so the push loop
    // below never reallocates — DHAT showed the un-presized `Vec::new()` grew
    // through ~5 reallocations per locus, the bulk of the scorer's per-locus
    // allocation count (wall-negligible, but free to remove).
    let mut usable: Vec<UsableSample> = Vec::with_capacity(cohort_size);
    let mut confident_homalt_carriers = 0usize;
    for (cohort_index, (obs, &sigma0)) in observations
        .samples
        .iter()
        .zip(single_copy_depth_sd.iter())
        .enumerate()
    {
        let Some(mut sample) = *obs else { continue };
        if !(sigma0.is_finite() && sigma0 > 0.0) {
            continue;
        }
        // A malformed record with `alt_reads > total_reads` would underflow the
        // `total_reads − alt_reads` ref count; clamp once so both likelihoods
        // see a coherent pair.
        sample.alt_reads = sample.alt_reads.min(sample.total_reads);
        sample.relative_copy_number = sample.relative_copy_number.clamp(0.0, cmax);
        // `total_reads > 0` guards the `homalt_min_depth == 0` config (with the
        // default `5` it is already implied).
        if sample.total_reads >= precompute.homalt_min_depth
            && sample.total_reads > 0
            && f64::from(sample.alt_reads) / f64::from(sample.total_reads)
                > precompute.homalt_vaf_threshold
        {
            confident_homalt_carriers += 1;
        }
        usable.push(UsableSample {
            observation: sample,
            single_copy_depth_sd: sigma0,
            cohort_index,
        });
    }
    if usable.is_empty() {
        return ParalogScore::neutral();
    }

    let log_likelihood_real_variant = h1_log_likelihood(&usable, precompute);
    // **A duplication is as likely to sit where the one-copy samples all show the reference as
    // where they differ among themselves**: nothing says which beforehand, so the two are
    // averaged.
    let mut log_likelihood_hidden_paralog = h2_log_likelihood(&usable, precompute);
    if !precompute.one_copy_genotype_priors.is_empty() {
        log_likelihood_hidden_paralog = log_add_exp(
            log_likelihood_hidden_paralog,
            polymorphic_duplication_log_likelihood(&usable, precompute),
        ) + float::ln(0.5);
    }

    ParalogScore {
        paralog_log_likelihood_ratio: log_likelihood_hidden_paralog - log_likelihood_real_variant,
        samples_used: usable.len(),
        confident_homalt_carriers,
        log_likelihood_real_variant,
        log_likelihood_hidden_paralog,
    }
}

/// H1 — real, single-copy variant. Coverage is `Normal(1, σ₀)` independent of
/// genotype (a constant added once); the allele/genotype term is marginalised
/// over `p` under the folded-SFS prior. The Wright genotype log-priors and the
/// SFS log-weights are read from `precompute` (locus-invariant), not recomputed.
fn h1_log_likelihood(usable: &[UsableSample], precompute: &ParalogScorePrecompute) -> f64 {
    // Per-sample allele factor per genotype, and the genotype-independent
    // coverage term summed once. Each sample's factors are also kept as
    // probabilities scaled so the largest is one, its logarithm `top` set aside.
    let mut coverage_term = 0.0;
    let mut tops = 0.0;
    let allele_by_genotype: Vec<([f64; 3], [f64; 3], f64)> = usable
        .iter()
        .map(|sample| {
            let obs = &sample.observation;
            coverage_term += ln_normal(obs.relative_copy_number, 1.0, sample.single_copy_depth_sd);
            let k = f64::from(obs.alt_reads);
            let nk = f64::from(obs.total_reads - obs.alt_reads);
            let allele_h1 = precompute.one_copy_alleles(obs);
            let logs = [
                allele_h1[0].log_likelihood(k, nk),
                allele_h1[1].log_likelihood(k, nk),
                allele_h1[2].log_likelihood(k, nk),
            ];
            let top = logs[0].max(logs[1]).max(logs[2]);
            tops += top;
            (logs, logs.map(|log| float::exp(log - top)), top)
        })
        .collect();

    // Marginalise p under the folded SFS `1/(p(1−p))` on `[1/2N, 1−1/2N]`:
    //   logL1 = LSE_p( summed1[p] + logw_p ) + coverage,
    // with `logw_p` the normalised prior. We accumulate the numerator LSE
    // (`summed1[p] + raw_logw_p`) and the normaliser LSE (`raw_logw_p`)
    // online, so `LSE_num − LSE_norm` is the p-marginal without a p vector.
    //
    // **A sample's term is the logarithm of a sum of three products**, and it is
    // taken once a group of samples rather than once a sample: the group's
    // terms multiplied as probabilities, then one logarithm. A group whose
    // product is not a normal number — a prior floored to 1e-300, or a factor
    // underflowing at hundreds of reads — is summed a sample at a time in
    // log space instead, as every group was before.
    let cohort_size = precompute.cohort_size;
    let mut lse_num = LogSumExp::new();
    let mut lse_norm = LogSumExp::new();
    for i in 0..precompute.sfs_points {
        let raw_logw = precompute.sfs_log_weight[i];
        let base = i * cohort_size;
        let mut summed = tops;
        for (samples, alleles) in usable
            .chunks(SAMPLES_A_PRODUCT)
            .zip(allele_by_genotype.chunks(SAMPLES_A_PRODUCT))
        {
            let mut product = 1.0;
            for (sample, (_, scaled, _)) in samples.iter().zip(alleles) {
                let w = precompute.wright_probabilities[base + sample.cohort_index];
                product *= w[0] * scaled[0] + w[1] * scaled[1] + w[2] * scaled[2];
            }
            if product.is_normal() {
                summed += float::ln(product);
            } else {
                for (sample, (logs, _, top)) in samples.iter().zip(alleles) {
                    let w = precompute.wright[base + sample.cohort_index];
                    summed += log_sum_exp3(w[0] + logs[0], w[1] + logs[1], w[2] + logs[2]) - top;
                }
            }
        }
        lse_num.push(summed + raw_logw);
        lse_norm.push(raw_logw);
    }

    lse_num.value() - lse_norm.value() + coverage_term
}

/// **How many samples' terms [`h1_log_likelihood`] and [`h2_log_likelihood`] multiply before
/// taking one logarithm.** An `h1` term is at most 3 and at least the prior of the genotype the
/// reads favour; an `h2` term at most one and at least the smaller of a carrier frequency's two
/// probabilities. Sixteen of them stay a normal number unless one of those is below about 1e-19 —
/// far below any but a floored one, which is what the fallback is for.
const SAMPLES_A_PRODUCT: usize = 16;

/// H2 — hidden paralog. Per `(configuration, q)`, each sample is a mixture of
/// non-carrier (single-copy REF) and carrier `(T, m)`; marginalised flat over
/// `configuration × q`. The carrier / non-carrier log-probabilities (per `q`,
/// per sample) are read from `precompute` (locus-invariant), not recomputed.
fn h2_log_likelihood(usable: &[UsableSample], precompute: &ParalogScorePrecompute) -> f64 {
    let configs = &precompute.configs;
    let n_configs = configs.len();

    // Per-sample non-carrier base term (coverage 1, VAF ε) and the carrier
    // branch per configuration (coverage T/2, VAF m/T). `carrier_branch` is a
    // row-major `[sample][config]` table with stride `n_configs`.
    let mut noncarrier_base = Vec::with_capacity(usable.len());
    let mut carrier_branch = vec![0.0f64; usable.len() * n_configs];
    for (s, sample) in usable.iter().enumerate() {
        let obs = &sample.observation;
        let sigma0 = sample.single_copy_depth_sd;
        let c = obs.relative_copy_number;
        let k = f64::from(obs.alt_reads);
        let nk = f64::from(obs.total_reads - obs.alt_reads);
        let [shows_the_reference, _, _] = precompute.one_copy_alleles(obs);
        noncarrier_base.push(ln_normal(c, 1.0, sigma0) + shows_the_reference.log_likelihood(k, nk));
        for (j, config) in configs.iter().enumerate() {
            let cov = ln_normal(
                c,
                config.coverage_mean,
                sigma0 * config.coverage_sigma_factor,
            );
            let allele = precompute.carrier_allele(config, obs).log_likelihood(k, nk);
            carrier_branch[s * n_configs + j] = cov + allele;
        }
    }

    // Marginalise over configuration × q (flat prior): logL2 = LSE(g) − ln|g|,
    // g[config,q] = Σ_s logaddexp(P(noncarrier|q)+base, P(carrier|q)+carrier).
    // The (q, sample) carrier / non-carrier log-probabilities are precomputed
    // (Wright dosage HWE, floored) and read from `precompute.carrier_probs`.
    //
    // **As in [`h1_log_likelihood`], a group of samples' terms is multiplied as
    // probabilities and one logarithm taken.** Each sample's two branches are
    // scaled by the larger, `top`, so the carrier and non-carrier factors are at
    // most one and one of them is exactly one: a term then lies between the
    // smaller of the two frequency probabilities and one, whatever the depth. A
    // group whose product is not a normal number is summed in log space.
    let mut tops = vec![0.0; n_configs];
    let mut scaled = vec![(0.0, 0.0); usable.len() * n_configs];
    for (s, base) in noncarrier_base.iter().enumerate() {
        for (j, top_sum) in tops.iter_mut().enumerate() {
            let carrier = carrier_branch[s * n_configs + j];
            let top = base.max(carrier);
            *top_sum += top;
            scaled[s * n_configs + j] = (float::exp(base - top), float::exp(carrier - top));
        }
    }
    let cohort_size = precompute.cohort_size;
    let mut lse = LogSumExp::new();
    let mut cells = 0usize;
    for iq in 0..precompute.carrier_freq_points {
        let qbase = iq * cohort_size;
        for (j, &top_sum) in tops.iter().enumerate() {
            let mut acc = top_sum;
            for (group, samples) in usable.chunks(SAMPLES_A_PRODUCT).enumerate() {
                let first = group * SAMPLES_A_PRODUCT;
                let mut product = 1.0;
                for (s, sample) in (first..).zip(samples) {
                    let (noncarrier, carrier) =
                        precompute.carrier_probabilities[qbase + sample.cohort_index];
                    let (scaled_noncarrier, scaled_carrier) = scaled[s * n_configs + j];
                    product *= noncarrier * scaled_noncarrier + carrier * scaled_carrier;
                }
                if product.is_normal() {
                    acc += float::ln(product);
                } else {
                    for (s, sample) in (first..).zip(samples) {
                        let (log_noncarrier, log_carrier) =
                            precompute.carrier_probs[qbase + sample.cohort_index];
                        let a = log_noncarrier + noncarrier_base[s];
                        let b = log_carrier + carrier_branch[s * n_configs + j];
                        acc += log_add_exp(a, b)
                            - noncarrier_base[s].max(carrier_branch[s * n_configs + j]);
                    }
                }
            }
            lse.push(acc);
            cells += 1;
        }
    }

    lse.value() - float::ln(cells as f64)
}

/// **H2 where the one-copy samples may carry either allele**: a sample without the duplication has
/// a genotype like any sample's at a real variant, in the proportions the alternative's frequency
/// `p` and the sample's inbreeding give; a carrier is as in [`h2_log_likelihood`]. Averaged over
/// the configuration, the carrier frequency `q` and `p`.
///
/// **Given that at least one of the samples scored carries it.** Without that condition a
/// duplication nobody carries is exactly a real variant, and every real variant would be half
/// explained by it. So each point leaves out the case of no carrier, and is divided by the
/// probability of having one.
///
/// **A ratio below about −35 is rounding, not evidence.** The case of no carrier is left out by
/// taking one minus its share of the point. Where that share is 1 to every digit an `f64` keeps,
/// what is left is rounding, about 1e-16, whose logarithm is about −37. Six GIAB samples all
/// `1/1` gave −37.3 where adding the same terms without the subtraction gives −111, and the
/// number changes with the order of the samples. Between −24 and −34 the order moved it by
/// 0.0001 to 0.015. No call and no filter changes: the probability of a duplication is written
/// as 0 either way (`doc/devel/reports/reviews/bug_hunt_by_running_2027-01.md`, finding 6).
fn polymorphic_duplication_log_likelihood(
    usable: &[UsableSample],
    precompute: &ParalogScorePrecompute,
) -> f64 {
    let configs = &precompute.configs;
    let cohort_size = precompute.cohort_size;
    // The one-copy term of each sample at each `p`, and each carrier configuration's (row-major
    // `[config][sample]`), as probabilities over the sample's largest.
    let mut tops = 0.0;
    let mut one_copy = vec![[0.0; ONE_COPY_FREQUENCY_POINTS]; usable.len()];
    let mut carrier = vec![0.0; configs.len() * usable.len()];
    let mut copies = Vec::with_capacity(configs.len());
    for (s, sample) in usable.iter().enumerate() {
        let obs = &sample.observation;
        let sigma0 = sample.single_copy_depth_sd;
        let alt = f64::from(obs.alt_reads);
        let reference = f64::from(obs.total_reads - obs.alt_reads);
        let depth = ln_normal(obs.relative_copy_number, 1.0, sigma0);
        let genotypes = precompute
            .one_copy_alleles(obs)
            .map(|allele| depth + allele.log_likelihood(alt, reference));
        copies.clear();
        copies.extend(configs.iter().map(|config| {
            ln_normal(
                obs.relative_copy_number,
                config.coverage_mean,
                sigma0 * config.coverage_sigma_factor,
            ) + precompute
                .carrier_allele(config, obs)
                .log_likelihood(alt, reference)
        }));
        let top = genotypes
            .iter()
            .chain(&copies)
            .fold(f64::NEG_INFINITY, |most, &log| most.max(log));
        tops += top;
        let genotypes = genotypes.map(|log| float::exp(log - top));
        for (i, term) in one_copy[s].iter_mut().enumerate() {
            let prior = precompute.one_copy_genotype_priors[i * cohort_size + sample.cohort_index];
            *term = (0..3).map(|g| prior[g] * genotypes[g]).sum::<f64>();
        }
        for (j, log) in copies.iter().enumerate() {
            carrier[j * usable.len() + s] = float::exp(log - top);
        }
    }

    // **Every `p` is worked out at once, a sample at a time**: the same products in the same order
    // as one `p` at a time, laid out so the compiler does several in one instruction. This is the
    // filter's inner loop, `carrier frequencies × configurations × p × samples` steps a record.
    let mut lse = LogSumExp::new();
    let mut cells = 0usize;
    let log_one_copy = log_products(usable.len(), |s| one_copy[s]);
    let mut without_it = vec![[0.0; ONE_COPY_FREQUENCY_POINTS]; usable.len()];
    let mut with_it = vec![0.0; usable.len()];
    let mut all = vec![[0.0; ONE_COPY_FREQUENCY_POINTS]; configs.len()];
    for iq in 0..precompute.carrier_freq_points {
        let frequencies = &precompute.carrier_probabilities[iq * cohort_size..][..cohort_size];
        let [log_no_carrier] =
            log_products(usable.len(), |s| [frequencies[usable[s].cohort_index].0]);
        let log_some_carrier = float::ln((-float::exp_m1(log_no_carrier)).max(PROBABILITY_FLOOR));
        for ((sample, terms), without) in usable.iter().zip(&one_copy).zip(&mut without_it) {
            let (none, _) = frequencies[sample.cohort_index];
            *without = terms.map(|term| none * term);
        }
        for (copies, all) in carrier.chunks(usable.len()).zip(&mut all) {
            for ((sample, copies), with) in usable.iter().zip(copies).zip(&mut with_it) {
                let (_, some) = frequencies[sample.cohort_index];
                *with = some * copies;
            }
            *all = log_products(usable.len(), |s| {
                without_it[s].map(|without| without + with_it[s])
            });
        }
        for (i, log_terms) in log_one_copy.iter().enumerate() {
            for all in all.iter().map(|all| all[i]) {
                // What is left of `all` once the case of no carrier is taken out.
                let share = -float::exp_m1((log_no_carrier + log_terms - all).min(0.0));
                if share > 0.0 {
                    lse.push(all + float::ln(share) - log_some_carrier);
                }
                cells += 1;
            }
        }
    }
    tops + lse.value() - float::ln(cells as f64)
}

/// **The logarithm of a product of one term a sample, for `N` products at once**: `terms(s)` is
/// sample `s`'s term in each. One logarithm is taken a group of [`SAMPLES_A_PRODUCT`] samples; a
/// group whose product is not a normal number is summed in log space.
#[inline]
fn log_products<const N: usize>(samples: usize, terms: impl Fn(usize) -> [f64; N]) -> [f64; N] {
    let mut logs = [0.0; N];
    for first in (0..samples).step_by(SAMPLES_A_PRODUCT) {
        let group = first..(first + SAMPLES_A_PRODUCT).min(samples);
        let mut products = [1.0; N];
        for s in group.clone() {
            let terms = terms(s);
            for (product, term) in products.iter_mut().zip(terms) {
                *product *= term;
            }
        }
        let group_logs = float::ln_each(products);
        for (i, log) in logs.iter_mut().enumerate() {
            *log += if products[i].is_normal() {
                group_logs[i]
            } else {
                group
                    .clone()
                    .map(|s| float::ln(terms(s)[i].max(PROBABILITY_FLOOR)))
                    .sum()
            };
        }
    }
    logs
}

/// Enumerate the kept H2 carrier configurations: for each `T`, the single-PSV
/// (`m = 1`) and balanced (`m ≈ T/2`) copy configurations with `1 ≤ m ≤ T−2`.
fn enumerate_carrier_configs(params: &ParalogModelParams) -> Vec<CarrierConfig> {
    let mut out = Vec::new();
    for &t in &params.carrier_copy_numbers {
        if t < 3 {
            continue; // needs 1 ≤ m ≤ T−2, so T ≥ 3
        }
        let coverage_mean = f64::from(t) / 2.0;
        let coverage_sigma_factor = coverage_mean.sqrt();
        let mut ms = [1u32, t / 2];
        ms.sort_unstable();
        let mut last = None;
        for &m in &ms {
            if Some(m) == last || m < 1 || m > t - 2 {
                continue;
            }
            last = Some(m);
            let vaf = f64::from(m) / f64::from(t);
            out.push(CarrierConfig {
                coverage_mean,
                coverage_sigma_factor,
                alternative_copies_share: vaf,
                allele: AlleleFactor::new(
                    vaf,
                    float::ln(vaf),
                    float::ln(1.0 - vaf),
                    params.allele_dispersion,
                ),
            });
        }
    }
    out
}

/// A Normal log-density `ln N(x; μ, σ)`. `σ` must be `> 0`.
fn ln_normal(x: f64, mu: f64, sigma: f64) -> f64 {
    let z = (x - mu) / sigma;
    -0.5 * z * z - float::ln(sigma) - LN_SQRT_2PI
}

/// `ln(exp(a) + exp(b))`, stable and `−∞`-safe.
///
/// **The `log1p` is skipped where its own series is within a rounding of it**, and that is this
/// file's one departure from production's arithmetic (see the module header). Writing the tail
/// as `hi + ln(1 + x)` with `x = exp(lo − hi) ≤ 1`, the series `x − x²/2 + x³/3` differs from
/// `ln(1 + x)` by less than `x⁴/4`, which at the threshold here is under 1e-16 — below half a
/// unit in the last place of the sum for any log-likelihood of magnitude 1 or more.
///
/// **Below half a unit in the last place is not the same as identical, and the test says which it
/// is.** An error that small still moves the rounded answer where the exact one sits within it of a
/// boundary, so the two spellings land on the same `f64` or on its neighbour, never further: the
/// test `the_series_shortcut_lands_on_log1ps_double_or_its_neighbour` sweeps `x` from the threshold
/// down to the smallest normal double against eight magnitudes of `hi` and measures **fewer than 1
/// pair in 500** landing on the neighbour.
///
/// **On the inputs a real cohort produces it does not move at all**, which is the claim that
/// matters and is measured next door: `production_parity`'s differential scores 800 randomised loci
/// at cohort sizes 1, 2, 10 and 63 through this tree, against production's frozen answers, and the
/// widest gap on any field was **exactly zero** before the maths moved to libm (3.6e-12 nats
/// from 2026-09-14, 7.3e-12 since 2026-11-05). On the 63-accession tomato cohort the VCF, the
/// 29,212 records dropped, the fitted duplication rate and the cut are all unchanged.
///
/// **Why it is worth a departure**: `log1p` was **52.6% of the hidden-duplication filter's
/// scoring pass** and `exp` a further 16.2%, measured by sampling the real command on 63 tomato
/// accessions, and the two are called `carrier frequency points × configurations × samples`
/// times a locus from [`h2_log_likelihood`] alone. Skipping the `log1p` where the series is
/// exact took the pass from 6.7 s to 3.8 s and the whole command's instructions retired down
/// 5.3%, with the VCF and the filter's cut unchanged.
fn log_add_exp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    let x = float::exp(lo - hi);
    if x < SERIES_INSTEAD_OF_LOG1P_BELOW {
        return hi + x * (1.0 - x * (0.5 - x * (1.0 / 3.0)));
    }
    hi + float::ln_1p(x)
}

/// Where `ln(1 + x)` stops being worth a `log1p` call, because its cubic series is already
/// exact in the sum it is added to.
///
/// **Chosen from the error term, not from a sweep**: the series truncates at `x⁴/4`, and
/// `1.4e-4` is where that reaches 1e-16. It is deliberately an order of magnitude inside what
/// the argument allows — a log-likelihood here runs to hundreds, whose last place is 1e-14 —
/// so that the claim survives a locus with an unusually small `hi`.
const SERIES_INSTEAD_OF_LOG1P_BELOW: f64 = 1.4e-4;

/// `ln(exp(a) + exp(b) + exp(c))`, stable.
fn log_sum_exp3(a: f64, b: f64, c: f64) -> f64 {
    log_add_exp(log_add_exp(a, b), c)
}

/// Online log-sum-exp accumulator: fold values in one at a time without
/// materialising the vector, tracking the running max and rescaled sum.
#[derive(Debug, Clone, Copy)]
struct LogSumExp {
    max: f64,
    sum: f64,
}

impl LogSumExp {
    fn new() -> Self {
        Self {
            max: f64::NEG_INFINITY,
            sum: 0.0,
        }
    }

    fn push(&mut self, x: f64) {
        if x == f64::NEG_INFINITY {
            return;
        }
        if x > self.max {
            self.sum = self.sum * float::exp(self.max - x) + 1.0;
            self.max = x;
        } else {
            self.sum += float::exp(x - self.max);
        }
    }

    fn value(&self) -> f64 {
        if self.max == f64::NEG_INFINITY {
            f64::NEG_INFINITY
        } else {
            self.max + float::ln(self.sum)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::paralog::DEFAULT_ALLELE_DISPERSION;

    const SIGMA0: f64 = 0.26;

    fn obs(rel: f64, alt: u32, total: u32, f: f64) -> Option<SampleObservation> {
        Some(SampleObservation {
            relative_copy_number: rel,
            alt_reads: alt,
            total_reads: total,
            inbreeding_coefficient: f,
            stutter: StutterShares::NONE,
        })
    }

    /// Build a default-params precompute from the samples' per-sample `F`
    /// (absent sample → outbred `0.0`) — the same cohort inbreeding the
    /// production driver feeds [`ParalogScorePrecompute::new`].
    fn precompute_from(samples: &[Option<SampleObservation>]) -> ParalogScorePrecompute {
        let inbreeding: Vec<f64> = samples
            .iter()
            .map(|o| o.map_or(0.0, |s| s.inbreeding_coefficient))
            .collect();
        ParalogScorePrecompute::new(
            &ParalogModelParams::default(),
            &inbreeding,
            inbreeding.len(),
        )
    }

    /// The model of a run whose carriers are left out in their duplicated segments.
    fn either_allele() -> ParalogModelParams {
        ParalogModelParams {
            one_copy_samples_carry_either_allele: true,
            ..Default::default()
        }
    }

    fn score(samples: &[Option<SampleObservation>]) -> ParalogScore {
        let sds = vec![SIGMA0; samples.len()];
        score_locus_for_paralogy(
            &LocusObservations { samples },
            &sds,
            &precompute_from(samples),
        )
    }

    /// **Both hypotheses' sums a sample at a time in log space** — what
    /// [`h1_log_likelihood`] and [`h2_log_likelihood`] computed before they multiplied
    /// groups of samples as probabilities — for the test below.
    fn log_space_sums(usable: &[UsableSample], precompute: &ParalogScorePrecompute) -> (f64, f64) {
        let (mut lse_num, mut lse_norm) = (LogSumExp::new(), LogSumExp::new());
        for i in 0..precompute.sfs_points {
            let mut summed = 0.0;
            for sample in usable {
                let (k, nk) = reads_of(sample);
                let w = precompute.wright[i * precompute.cohort_size + sample.cohort_index];
                let a = precompute
                    .allele_h1
                    .map(|factor| factor.log_likelihood(k, nk));
                summed += log_sum_exp3(w[0] + a[0], w[1] + a[1], w[2] + a[2]);
            }
            let raw_logw = precompute.sfs_log_weight[i];
            lse_num.push(summed + raw_logw);
            lse_norm.push(raw_logw);
        }
        let h1 = lse_num.value() - lse_norm.value();
        let mut lse = LogSumExp::new();
        let mut cells = 0;
        for iq in 0..precompute.carrier_freq_points {
            for config in &precompute.configs {
                let mut acc = 0.0;
                for sample in usable {
                    let (k, nk) = reads_of(sample);
                    let (c, sigma0) = (
                        sample.observation.relative_copy_number,
                        sample.single_copy_depth_sd,
                    );
                    let (log_noncarrier, log_carrier) =
                        precompute.carrier_probs[iq * precompute.cohort_size + sample.cohort_index];
                    let noncarrier =
                        ln_normal(c, 1.0, sigma0) + precompute.allele_h1[0].log_likelihood(k, nk);
                    let carrier = ln_normal(
                        c,
                        config.coverage_mean,
                        sigma0 * config.coverage_sigma_factor,
                    ) + config.allele.log_likelihood(k, nk);
                    acc += log_add_exp(log_noncarrier + noncarrier, log_carrier + carrier);
                }
                lse.push(acc);
                cells += 1;
            }
        }
        (h1, lse.value() - float::ln(f64::from(cells)))
    }

    fn reads_of(sample: &UsableSample) -> (f64, f64) {
        let obs = &sample.observation;
        (
            f64::from(obs.alt_reads),
            f64::from(obs.total_reads - obs.alt_reads),
        )
    }

    fn ln_normal_terms(usable: &[UsableSample]) -> f64 {
        usable
            .iter()
            .map(|sample| {
                ln_normal(
                    sample.observation.relative_copy_number,
                    1.0,
                    sample.single_copy_depth_sd,
                )
            })
            .sum()
    }

    /// [`polymorphic_duplication_log_likelihood`] as it was first written, one combination of
    /// frequencies and configuration at a time: the reference for the test below.
    fn one_combination_at_a_time(
        usable: &[UsableSample],
        precompute: &ParalogScorePrecompute,
    ) -> f64 {
        let configs = &precompute.configs;
        let cohort_size = precompute.cohort_size;
        // The one-copy term of each sample at each `p`, and each carrier configuration's, as
        // probabilities over the sample's largest.
        let mut tops = 0.0;
        let mut one_copy = vec![0.0; ONE_COPY_FREQUENCY_POINTS * usable.len()];
        let mut carrier = vec![0.0; configs.len() * usable.len()];
        for (s, sample) in usable.iter().enumerate() {
            let obs = &sample.observation;
            let sigma0 = sample.single_copy_depth_sd;
            let alt = f64::from(obs.alt_reads);
            let reference = f64::from(obs.total_reads - obs.alt_reads);
            let depth = ln_normal(obs.relative_copy_number, 1.0, sigma0);
            let genotypes = precompute
                .one_copy_alleles(obs)
                .map(|allele| depth + allele.log_likelihood(alt, reference));
            let copies: Vec<f64> = configs
                .iter()
                .map(|config| {
                    ln_normal(
                        obs.relative_copy_number,
                        config.coverage_mean,
                        sigma0 * config.coverage_sigma_factor,
                    ) + precompute
                        .carrier_allele(config, obs)
                        .log_likelihood(alt, reference)
                })
                .collect();
            let top = genotypes
                .iter()
                .chain(&copies)
                .fold(f64::NEG_INFINITY, |most, &log| most.max(log));
            tops += top;
            let genotypes = genotypes.map(|log| float::exp(log - top));
            for i in 0..ONE_COPY_FREQUENCY_POINTS {
                let prior =
                    precompute.one_copy_genotype_priors[i * cohort_size + sample.cohort_index];
                one_copy[i * usable.len() + s] =
                    (0..3).map(|g| prior[g] * genotypes[g]).sum::<f64>();
            }
            for (j, log) in copies.iter().enumerate() {
                carrier[j * usable.len() + s] = float::exp(log - top);
            }
        }
        // The logarithm of a product of one term a sample, one logarithm a group of samples.
        let log_product = |term: &dyn Fn(usize) -> f64| {
            let mut log = 0.0;
            for first in (0..usable.len()).step_by(SAMPLES_A_PRODUCT) {
                let group = first..(first + SAMPLES_A_PRODUCT).min(usable.len());
                let product: f64 = group.clone().map(term).product();
                log += if product.is_normal() {
                    float::ln(product)
                } else {
                    group
                        .map(|s| float::ln(term(s).max(PROBABILITY_FLOOR)))
                        .sum()
                };
            }
            log
        };

        let mut lse = LogSumExp::new();
        let mut cells = 0usize;
        let log_one_copy: Vec<f64> = one_copy
            .chunks(usable.len())
            .map(|terms| log_product(&|s| terms[s]))
            .collect();
        for iq in 0..precompute.carrier_freq_points {
            let frequencies = &precompute.carrier_probabilities[iq * cohort_size..][..cohort_size];
            let log_no_carrier = log_product(&|s| frequencies[usable[s].cohort_index].0);
            let log_some_carrier = float::ln((-libm::expm1(log_no_carrier)).max(PROBABILITY_FLOOR));
            for (terms, log_terms) in one_copy.chunks(usable.len()).zip(&log_one_copy) {
                for copies in carrier.chunks(usable.len()) {
                    let all = log_product(&|s| {
                        let (none, some) = frequencies[usable[s].cohort_index];
                        none * terms[s] + some * copies[s]
                    });
                    // What is left of `all` once the case of no carrier is taken out.
                    let share = -libm::expm1((log_no_carrier + log_terms - all).min(0.0));
                    if share > 0.0 {
                        lse.push(all + float::ln(share) - log_some_carrier);
                    }
                    cells += 1;
                }
            }
        }
        tops + lse.value() - float::ln(cells as f64)
    }

    /// **Working out every allele frequency at once moves no bit**, at cohort sizes on both sides
    /// of a group of samples, with absent samples, with stutter, with fully inbred samples whose
    /// floored priors take the log-space branch, and from 0 to 300 reads.
    #[test]
    fn every_allele_frequency_at_once_gives_the_bits_of_one_at_a_time() {
        let mut state = 1_u64;
        let mut draw = |below: u32| {
            state = crate::splitmix::splitmix64(state);
            u32::try_from(state >> 40).expect("24 bits") % below
        };
        for cohort in [1_usize, 2, 15, 16, 17, 63, 130] {
            for (depth, inbreeding) in [(4, 0.0), (12, 0.9), (40, 0.99), (301, 1.0)] {
                let mut samples: Vec<_> = (0..cohort)
                    .map(|_| {
                        let total = draw(depth);
                        let alt = draw(total + 1);
                        obs(f64::from(draw(250)) / 100.0, alt, total, inbreeding)
                    })
                    .collect();
                for sample in samples.iter_mut().skip(1).step_by(7) {
                    *sample = None;
                }
                for sample in samples.iter_mut().step_by(5).flatten() {
                    sample.stutter = StutterShares::new(0.1, 0.05);
                }
                let inbreeding = vec![inbreeding; cohort];
                let precompute = ParalogScorePrecompute::new(&either_allele(), &inbreeding, cohort);
                let usable: Vec<UsableSample> = samples
                    .iter()
                    .enumerate()
                    .filter_map(|(cohort_index, sample)| {
                        sample.map(|observation| UsableSample {
                            observation,
                            single_copy_depth_sd: SIGMA0,
                            cohort_index,
                        })
                    })
                    .collect();
                let now = polymorphic_duplication_log_likelihood(&usable, &precompute);
                let before = one_combination_at_a_time(&usable, &precompute);
                assert_eq!(
                    now.to_bits(),
                    before.to_bits(),
                    "{cohort} samples under {depth} reads: {now} for {before}"
                );
            }
        }
    }

    /// **The products over groups of samples give the log-space sums**, to the
    /// 1e-9 nats production parity allows — on an ordinary locus, where every
    /// group's product is a normal number, and on the two kinds that underflow
    /// and are summed in log space instead: every sample fully inbred with deep
    /// heterozygous reads, so the reads favour the genotype whose prior is
    /// floored to 1e-300 (`h1`); and a carrier-frequency grid starting at zero,
    /// so the carriers' probability there is floored (`h2`).
    #[test]
    fn the_products_over_groups_give_the_log_space_sums() {
        let ordinary: Vec<_> = (0..40)
            .map(|i| obs(1.0 + 0.02 * f64::from(i % 5), i % 7, 20, 0.9))
            .collect();
        let inbred_hets: Vec<_> = (0..40).map(|_| obs(1.0, 150, 300, 1.0)).collect();
        let mut carriers: Vec<_> = (0..20).map(|_| obs(2.0, 100, 200, 0.0)).collect();
        carriers.extend((0..20).map(|_| obs(1.0, 0, 100, 0.0)));
        let from_zero = ParalogModelParams {
            carrier_freq_grid: crate::paralog::GridSpec::new(0.0, 0.5, 5)
                .expect("a well-formed grid"),
            ..ParalogModelParams::default()
        };
        for (case, samples, params) in [
            ("ordinary", &ordinary, ParalogModelParams::default()),
            ("inbred hets", &inbred_hets, ParalogModelParams::default()),
            ("ordinary, either allele", &ordinary, either_allele()),
            ("inbred hets, either allele", &inbred_hets, either_allele()),
            ("carriers, grid from zero", &carriers, from_zero),
        ] {
            let inbreeding: Vec<f64> = samples
                .iter()
                .map(|o| o.map_or(0.0, |s| s.inbreeding_coefficient))
                .collect();
            let precompute = ParalogScorePrecompute::new(&params, &inbreeding, inbreeding.len());
            let usable: Vec<UsableSample> = samples
                .iter()
                .enumerate()
                .map(|(cohort_index, o)| UsableSample {
                    observation: o.expect("every sample observed"),
                    single_copy_depth_sd: SIGMA0,
                    cohort_index,
                })
                .collect();
            let (h1, h2) = log_space_sums(&usable, &precompute);
            let h1_gap =
                (h1_log_likelihood(&usable, &precompute) - h1 - ln_normal_terms(&usable)).abs();
            let h2_gap = (h2_log_likelihood(&usable, &precompute) - h2).abs();
            assert!(
                h1_gap < 1e-9 && h2_gap < 1e-9,
                "{case}: h1 off by {h1_gap}, h2 by {h2_gap}"
            );
        }
    }

    /// **A duplication carried by a third of an inbred cohort, where the one-copy samples hold
    /// both alleles** (SL4.0ch01:6044394, 21 `T/T`, 22 heterozygous at 1.8 times the depth,
    /// 18 `C/C`) is a duplication; the same reads at one copy's depth are a real variant, and so
    /// is a variant with no heterozygote.
    #[test]
    fn a_duplication_over_a_polymorphic_site_is_found() {
        let locus = |hets: usize, depth: f64, reads: u32, f: f64| {
            let mut samples = vec![obs(1.0, 0, 20, f); 21];
            samples.extend(vec![obs(depth, reads / 2, reads, f); hets]);
            samples.extend(vec![obs(1.0, 20, 20, f); 18]);
            samples
        };
        let cohort = |hets, depth, reads, f| {
            let samples = locus(hets, depth, reads, f);
            let inbreeding = vec![f; samples.len()];
            score_locus_for_paralogy(
                &LocusObservations { samples: &samples },
                &vec![SIGMA0; samples.len()],
                &ParalogScorePrecompute::new(&either_allele(), &inbreeding, samples.len()),
            )
            .paralog_log_likelihood_ratio
        };
        // Production's model cannot explain the 18 and keeps the site.
        let old = score(&locus(22, 1.8, 36, 0.95));
        assert!(old.paralog_log_likelihood_ratio < -20.0);
        assert!(cohort(22, 1.8, 36, 0.95) > 20.0);
        assert!(cohort(0, 1.0, 20, 0.95) < -1.0);
        assert!(cohort(22, 1.0, 20, 0.3) < -1.0);
    }

    /// A cohort of confident hom-alt samples at normal coverage: H2 can never
    /// produce `VAF = 1` (every carrier config has `vaf < 1`), so the pure LR
    /// is driven strongly negative — the hom-alt veto — and the diagnostic
    /// counter records every carrier.
    #[test]
    fn confident_homalt_forces_negative_lr() {
        let samples: Vec<_> = (0..30).map(|_| obs(1.0, 20, 20, 0.9)).collect();
        let s = score(&samples);
        assert!(
            s.paralog_log_likelihood_ratio < 0.0,
            "LR = {}",
            s.paralog_log_likelihood_ratio
        );
        assert_eq!(s.confident_homalt_carriers, 30);
        assert_eq!(s.samples_used, 30);
    }

    /// Excess-coverage carriers (2× depth, balanced VAF) mixed with
    /// single-copy REF non-carriers: H1 must pay the Normal(1, σ₀) coverage
    /// penalty for every 2× window, which H2 explains for free — so the LR is
    /// positive. Coverage is the introgression-safe primary signal.
    #[test]
    fn excess_coverage_carriers_force_positive_lr() {
        let mut samples: Vec<_> = (0..15).map(|_| obs(2.0, 10, 20, 0.0)).collect();
        samples.extend((0..15).map(|_| obs(1.0, 0, 20, 0.0)));
        let s = score(&samples);
        assert!(
            s.paralog_log_likelihood_ratio > 0.0,
            "LR = {}",
            s.paralog_log_likelihood_ratio
        );
        assert_eq!(s.confident_homalt_carriers, 0);
    }

    /// Excess heterozygosity at *normal* coverage (an introgression profile):
    /// H2 would need 2× coverage to call the hets carriers, which the depth
    /// contradicts, so the LR stays negative regardless of the allele
    /// pattern — the model does not flag introgressions.
    #[test]
    fn normal_coverage_excess_het_stays_negative() {
        let mut samples: Vec<_> = (0..15).map(|_| obs(1.0, 10, 20, 0.0)).collect();
        samples.extend((0..15).map(|_| obs(1.0, 0, 20, 0.0)));
        let s = score(&samples);
        assert!(
            s.paralog_log_likelihood_ratio < 0.0,
            "LR = {}",
            s.paralog_log_likelihood_ratio
        );
    }

    /// Coverage is the primary signal: the same allele pattern at 2× depth
    /// scores strictly higher than at 1× depth.
    #[test]
    fn higher_coverage_raises_lr() {
        let het_1x: Vec<_> = (0..30).map(|_| obs(1.0, 10, 20, 0.0)).collect();
        let het_2x: Vec<_> = (0..30).map(|_| obs(2.0, 10, 20, 0.0)).collect();
        let lr_1x = score(&het_1x).paralog_log_likelihood_ratio;
        let lr_2x = score(&het_2x).paralog_log_likelihood_ratio;
        assert!(lr_2x > lr_1x, "1x LR {lr_1x} should be < 2x LR {lr_2x}");
    }

    /// The reported LR is exactly `logL(H2) − logL(H1)` and both diagnostic
    /// likelihoods are finite.
    #[test]
    fn lr_equals_difference_of_diagnostics() {
        let samples: Vec<_> = (0..25)
            .map(|i| obs(1.0 + (i % 2) as f64, 5, 20, 0.1))
            .collect();
        let s = score(&samples);
        assert!(s.log_likelihood_real_variant.is_finite());
        assert!(s.log_likelihood_hidden_paralog.is_finite());
        let diff = s.log_likelihood_hidden_paralog - s.log_likelihood_real_variant;
        assert!((s.paralog_log_likelihood_ratio - diff).abs() < 1e-12);
    }

    /// The scoring function is deterministic — identical inputs give bit-equal
    /// outputs (a prerequisite for the reproducible calibration pass).
    #[test]
    fn scoring_is_deterministic() {
        let samples: Vec<_> = (0..20).map(|i| obs(1.0, i, 20, 0.2)).collect();
        assert_eq!(score(&samples), score(&samples));
    }

    /// A locus with no usable samples (empty, or all `None`) returns the
    /// neutral verdict rather than a `NaN`.
    #[test]
    fn no_usable_samples_is_neutral() {
        assert_eq!(score(&[]).paralog_log_likelihood_ratio, 0.0);
        let none: Vec<Option<SampleObservation>> = vec![None; 5];
        let s = score(&none);
        assert_eq!(s.paralog_log_likelihood_ratio, 0.0);
        assert_eq!(s.samples_used, 0);
    }

    /// `None` samples are skipped and `samples_used` counts only usable ones;
    /// the SFS floor `1/2N` still uses the full cohort length.
    #[test]
    fn none_samples_are_skipped() {
        let samples = vec![obs(1.0, 10, 20, 0.0), None, obs(2.0, 5, 20, 0.0), None];
        let s = score(&samples);
        assert_eq!(s.samples_used, 2);
    }

    /// The hom-alt veto counter respects both thresholds: a high VAF below
    /// `homalt_min_depth`, or a moderate VAF at high depth, does not count.
    #[test]
    fn confident_homalt_counter_respects_thresholds() {
        let samples = vec![
            obs(1.0, 4, 4, 0.0),   // VAF 1.0 but depth 4 < 5 → not counted
            obs(1.0, 19, 20, 0.0), // VAF 0.95 ≥ 0.9, depth 20 → counted
            obs(1.0, 15, 20, 0.0), // VAF 0.75 < 0.9 → not counted
            obs(1.0, 20, 20, 0.0), // VAF 1.0, depth 20 → counted
        ];
        let s = score(&samples);
        assert_eq!(s.confident_homalt_carriers, 2);
    }

    /// The default carrier configurations are the single-PSV + balanced set
    /// `(3,1),(4,1),(4,2),(6,1),(6,3),(8,1),(8,4)` = 7 configs, with the
    /// expected `T/2` means and `m/T` VAFs.
    #[test]
    fn default_carrier_configs_are_the_seven_expected() {
        let configs = enumerate_carrier_configs(&ParalogModelParams::default());
        assert_eq!(configs.len(), 7);
        let means: Vec<f64> = configs.iter().map(|c| c.coverage_mean).collect();
        assert_eq!(means, vec![1.5, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0]);
        // VAF = exp(log_vaf); check the balanced m≈T/2 configs are ½.
        let vafs: Vec<f64> = configs
            .iter()
            .map(|c| float::exp(c.allele.log_vaf))
            .collect();
        assert!((vafs[1] - 0.25).abs() < 1e-12); // (4,1)
        assert!((vafs[2] - 0.5).abs() < 1e-12); // (4,2)
        assert!((vafs[6] - 0.5).abs() < 1e-12); // (8,4)
    }

    /// `ln N(x; μ, σ)` matches the closed form at the mean and one σ out.
    #[test]
    fn ln_normal_matches_closed_form() {
        // At the mean: −ln(σ√2π).
        assert!(
            (ln_normal(1.0, 1.0, 0.5) - (-float::ln(0.5f64 * (2.0 * std::f64::consts::PI).sqrt())))
                .abs()
                < 1e-12
        );
        // One σ out drops by exactly ½.
        let d = ln_normal(1.0, 1.0, 0.5) - ln_normal(1.5, 1.0, 0.5);
        assert!((d - 0.5).abs() < 1e-12);
    }

    /// **The series shortcut lands on `log1p`'s double or on its neighbour, and never
    /// further** — the claim that lets [`log_add_exp`] skip the call. ng's own test, not
    /// production's, because this is the one place the two trees differ.
    ///
    /// **The sweep is over the quantity the shortcut is chosen by**, `x = exp(lo − hi)`, and it
    /// runs the threshold itself, the decade below it, and down to where `x` underflows —
    /// because the shortcut's error grows with `x` and the threshold is its worst case. Each
    /// `x` is paired with an `hi` from 1 to 1,000 nats: a log-likelihood here runs to hundreds,
    /// and the claim is about the *sum*, so the smallest plausible `hi` is where it is hardest.
    ///
    /// **Units in the last place, not a relative tolerance, and the count of disagreements is
    /// pinned as well as their size.** A tolerance alone would pass on a shortcut that was
    /// merely close everywhere; what is promised here is stronger and narrower — at most the
    /// neighbouring double, and rarely even that. Raising the threshold one decade takes the
    /// disagreement rate past 1 in 20 and the size assertion starts failing, which is how the
    /// threshold was fixed.
    #[test]
    fn the_series_shortcut_lands_on_log1ps_double_or_its_neighbour() {
        let (mut checked, mut differing, mut widest_ulp) = (0_u32, 0_u32, 0_i64);
        let mut x = SERIES_INSTEAD_OF_LOG1P_BELOW;
        while x > f64::MIN_POSITIVE {
            for hi in [-1000.0, -100.0, -10.0, -1.0, 1.0, 10.0, 100.0, 1000.0] {
                let shortcut: f64 = hi + x * (1.0 - x * (0.5 - x * (1.0 / 3.0)));
                let with_log1p: f64 = hi + float::ln_1p(x);
                let apart_in_ulp = (shortcut.to_bits() as i64 - with_log1p.to_bits() as i64).abs();
                assert!(
                    apart_in_ulp <= 1,
                    "at x {x:e} added to {hi}: the series gives {shortcut} and log1p gives \
                     {with_log1p}, {apart_in_ulp} units in the last place apart — the series \
                     is meant to land on the same double or its neighbour, never further",
                );
                checked += 1;
                differing += u32::from(apart_in_ulp != 0);
                widest_ulp = widest_ulp.max(apart_in_ulp);
            }
            x /= 2.0;
        }
        // The halving runs from the threshold to the smallest normal double, so the count is a
        // property of `f64` and of the threshold rather than of a loop bound someone chose.
        assert!(
            checked > 8_000,
            "the sweep should reach from the threshold to the smallest normal double; it \
             checked only {checked} pairs"
        );
        // **The honest figure, and it is why the threshold is where it is.** Below about
        // 1 in 500 of these pairs land on the neighbouring double rather than the same one —
        // the truncated term is under half a unit in the last place, which makes the two agree
        // except where the exact answer sits within that of a rounding boundary. Raising the
        // threshold one decade takes this past 1 in 20 and the assertion above starts failing.
        assert!(
            differing * 500 < checked,
            "{differing} of {checked} pairs landed on a different double, which is more than \
             1 in 500; the threshold is too high for the series being used"
        );
        assert_eq!(
            widest_ulp, 1,
            "the sweep should find at least one neighbouring double"
        );
    }

    /// `log_add_exp` is `−∞`-safe and matches the naive form where stable.
    #[test]
    fn log_add_exp_is_stable_and_neg_inf_safe() {
        assert_eq!(log_add_exp(f64::NEG_INFINITY, -3.0), -3.0);
        assert_eq!(log_add_exp(-3.0, f64::NEG_INFINITY), -3.0);
        let naive = float::ln(float::exp(1.0) + float::exp(2.0));
        assert!((log_add_exp(1.0, 2.0) - naive).abs() < 1e-12);
    }

    /// The online `LogSumExp` matches a batched log-sum-exp and returns `−∞`
    /// for an empty accumulation.
    #[test]
    fn log_sum_exp_accumulator_matches_batch() {
        let xs = [-2.0, 0.5, 3.0, -10.0];
        let mut lse = LogSumExp::new();
        for &x in &xs {
            lse.push(x);
        }
        let max = xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let batch = max + float::ln(xs.iter().map(|x| float::exp(x - max)).sum::<f64>());
        assert!((lse.value() - batch).abs() < 1e-12);
        assert_eq!(LogSumExp::new().value(), f64::NEG_INFINITY);
    }

    /// A malformed record with `alt_reads > total_reads` is clamped at the
    /// source (no `u32` underflow), so the LR stays finite.
    #[test]
    fn score_stays_finite_when_alt_exceeds_total() {
        let samples: Vec<_> = (0..25).map(|_| obs(1.0, 30, 20, 0.0)).collect();
        let s = score(&samples);
        assert!(
            s.paralog_log_likelihood_ratio.is_finite(),
            "LR = {}",
            s.paralog_log_likelihood_ratio
        );
    }

    /// A degenerate σ₀ (`0.0` / non-finite) from an unfit sample is dropped
    /// rather than propagating a `NaN` through the Normal coverage term.
    #[test]
    fn degenerate_sigma0_sample_is_dropped_not_nan() {
        let samples: Vec<_> = (0..25).map(|_| obs(1.0, 10, 20, 0.0)).collect();
        let mut sds = vec![SIGMA0; samples.len()];
        sds[0] = 0.0;
        sds[1] = f64::NAN;
        let s = score_locus_for_paralogy(
            &LocusObservations { samples: &samples },
            &sds,
            &precompute_from(&samples),
        );
        assert!(s.paralog_log_likelihood_ratio.is_finite());
        assert_eq!(s.samples_used, 23); // two degenerate σ₀ samples dropped
    }

    /// A σ₀ slice out of step with the observations is a precondition failure:
    /// the score is neutral, not a silently-truncated cohort.
    #[test]
    fn mismatched_sigma0_length_is_neutral() {
        let samples: Vec<_> = (0..25).map(|_| obs(1.0, 10, 20, 0.0)).collect();
        let sds = vec![SIGMA0; samples.len() - 1]; // one short
        let s = score_locus_for_paralogy(
            &LocusObservations { samples: &samples },
            &sds,
            &precompute_from(&samples),
        );
        assert_eq!(s.paralog_log_likelihood_ratio, 0.0);
        assert_eq!(s.samples_used, 0);
    }

    /// Absolute-value numerical parity anchor: a single sample on collapsed
    /// grids (one SFS point → p = ½, one q point → q = ½, T = 4) makes both
    /// marginals hand-computable. Pins the *magnitude* of logL1/logL2, which
    /// the sign-only tests cannot — a constant offset in either would slip by.
    #[test]
    fn reduced_grid_matches_hand_computed_likelihoods() {
        use crate::paralog::{GridSpec, SfsPriorSpec};
        let params = ParalogModelParams {
            allele_freq_prior: SfsPriorSpec { n_points: 1 },
            carrier_freq_grid: GridSpec {
                lo: 0.5,
                hi: 0.5,
                n_points: 1,
            },
            carrier_copy_numbers: vec![4],
            // The hand derivation below is production's binomial.
            allele_dispersion: 0.0,
            // And its duplication, in which the one-copy samples show the reference.
            one_copy_samples_carry_either_allele: false,
            ..Default::default()
        };
        // One sample: rel 1.0, 5 alt of 10, F = 0, σ₀ = 0.26.
        let samples = [obs(1.0, 5, 10, 0.0)];
        let precompute = ParalogScorePrecompute::new(&params, &[0.0], 1);
        let s = score_locus_for_paralogy(
            &LocusObservations { samples: &samples },
            &[SIGMA0],
            &precompute,
        );
        // Hand-derived from ln N + binomial-allele + Wright priors (see the
        // module's H1/H2 formulas): logL1 ≈ −7.1965, logL2 ≈ −11.3157.
        assert!(
            (s.log_likelihood_real_variant - (-7.196484)).abs() < 2e-3,
            "logL1 = {}",
            s.log_likelihood_real_variant
        );
        assert!(
            (s.log_likelihood_hidden_paralog - (-11.315711)).abs() < 2e-3,
            "logL2 = {}",
            s.log_likelihood_hidden_paralog
        );
        assert!(
            (s.paralog_log_likelihood_ratio - (-4.119227)).abs() < 2e-3,
            "LR = {}",
            s.paralog_log_likelihood_ratio
        );
    }

    /// Config enumeration on odd and sub-3 `T`: `T = 2` is skipped (needs
    /// `1 ≤ m ≤ T−2`), `T = 5 → m ∈ {1,2}`, `T = 7 → m ∈ {1,3}`.
    #[test]
    fn enumerate_carrier_configs_handles_odd_and_small_t() {
        let params = ParalogModelParams {
            carrier_copy_numbers: vec![2, 5, 7],
            ..Default::default()
        };
        let configs = enumerate_carrier_configs(&params);
        let vafs: Vec<f64> = configs
            .iter()
            .map(|c| float::exp(c.allele.log_vaf))
            .collect();
        assert_eq!(configs.len(), 4);
        assert!((vafs[0] - 1.0 / 5.0).abs() < 1e-12);
        assert!((vafs[1] - 2.0 / 5.0).abs() < 1e-12);
        assert!((vafs[2] - 1.0 / 7.0).abs() < 1e-12);
        assert!((vafs[3] - 3.0 / 7.0).abs() < 1e-12);
    }

    /// One sample's ratio at the given dispersion, σ₀ 0.092 (a 300x GIAB sample's), `F = 0`.
    fn one_sample_ratio(dispersion: f64, alt: u32, total: u32, rel: f64) -> f64 {
        let params = ParalogModelParams {
            allele_dispersion: dispersion,
            ..Default::default()
        };
        let samples = [obs(rel, alt, total, 0.0)];
        score_locus_for_paralogy(
            &LocusObservations { samples: &samples },
            &[0.092],
            &ParalogScorePrecompute::new(&params, &[0.0], 1),
        )
        .paralog_log_likelihood_ratio
    }

    /// **The beta-binomial factor is the product it abbreviates.** Checked against the
    /// rising-factorial form `Σ ln(a+i) + Σ ln(b+j) − Σ ln(s+l)`, which uses no `ln Γ`, so a wrong
    /// shape (swapped `a` and `b`, `s` off by one) cannot pass by sharing the code's mistake.
    #[test]
    fn the_beta_binomial_factor_matches_its_rising_factorial_form() {
        for &(vaf, dispersion, alt, reference) in &[
            (0.5, 0.0015, 59.0, 186.0),
            (1.0 / 3.0, 0.0015, 3.0, 4.0),
            (0.01, 0.02, 2.0, 30.0),
            (0.99, 0.0015, 0.0, 0.0),
        ] {
            let factor = AlleleFactor::new(vaf, float::ln(vaf), float::ln(1.0 - vaf), dispersion);
            let s = (1.0 - dispersion) / dispersion;
            let (a, b) = (vaf * s, (1.0 - vaf) * s);
            let rising = |start: f64, count: f64| -> f64 {
                (0..count as u32)
                    .map(|i| float::ln(start + f64::from(i)))
                    .sum()
            };
            let expected = rising(a, alt) + rising(b, reference) - rising(s, alt + reference);
            let got = factor.log_likelihood(alt, reference);
            assert!(
                (got - expected).abs() < 1e-8,
                "vaf {vaf} ρ {dispersion} {alt}/{reference}: {got} vs {expected}"
            );
        }
    }

    /// **At zero dispersion the factor is production's binomial, bit for bit.**
    #[test]
    fn at_zero_dispersion_the_factor_is_the_binomial() {
        let (log_vaf, log1m_vaf) = (float::ln(0.25), float::ln(0.75));
        let factor = AlleleFactor::new(0.25, log_vaf, log1m_vaf, 0.0);
        assert_eq!(
            factor.log_likelihood(7.0, 30.0).to_bits(),
            (7.0 * log_vaf + 30.0 * log1m_vaf).to_bits()
        );
    }

    /// **The split's evidence stops growing with depth, and nothing else moves.**
    ///
    /// The defect the dispersion fixes (report `ng_dup_filter_allele_balance_2026-10-21.md` §2.3):
    /// with a strict binomial, a one-copy sample's REF-heavy split scored in proportion to its read
    /// count, so at 1,000 reads a 0.2 share scored 154 with no excess depth at all. With the default
    /// dispersion it scores about 52. At 3 reads and for a site at one and a half copies (detection
    /// by depth) the two agree within a tenth.
    #[test]
    fn the_default_dispersion_caps_the_split_and_leaves_low_depth_and_depth_detection_alone() {
        let binomial = one_sample_ratio(0.0, 200, 1_000, 1.0);
        let default = one_sample_ratio(DEFAULT_ALLELE_DISPERSION, 200, 1_000, 1.0);
        assert!(binomial > 150.0, "binomial {binomial}");
        assert!((40.0..60.0).contains(&default), "default {default}");

        for &(alt, total, rel) in &[(1, 3, 1.0), (15, 30, 1.5)] {
            let (b, d) = (
                one_sample_ratio(0.0, alt, total, rel),
                one_sample_ratio(DEFAULT_ALLELE_DISPERSION, alt, total, rel),
            );
            assert!((b - d).abs() < 0.1, "{alt}/{total} at {rel}: {b} vs {d}");
        }
    }

    /// **The score is a finite number from one sample to five thousand, at 3 reads a sample and
    /// at 300.** The two hypotheses multiply one factor a sample; the products are kept from
    /// underflowing by going back to logarithms every few samples, and this holds them to it at
    /// the cohort sizes and depths the caller is meant for. A cohort where nobody carries the
    /// variant, and one where every tenth sample is a heterozygote.
    #[test]
    fn the_score_is_finite_from_one_sample_to_thousands_at_3_and_300_reads() {
        for cohort in [1usize, 2, 16, 17, 300, 5_000] {
            for reads in [3u32, 300] {
                for carrier_every in [usize::MAX, 10] {
                    let samples: Vec<_> = (0..cohort)
                        .map(|i| {
                            let carries = carrier_every != usize::MAX && i % carrier_every == 0;
                            let alt = if carries { reads / 2 } else { 0 };
                            obs(1.0 + 0.05 * (i % 3) as f64, alt, reads, 0.0)
                        })
                        .collect();
                    let scored = score(&samples);
                    assert_eq!(scored.samples_used, cohort);
                    for value in [
                        scored.paralog_log_likelihood_ratio,
                        scored.log_likelihood_real_variant,
                        scored.log_likelihood_hidden_paralog,
                    ] {
                        assert!(
                            value.is_finite(),
                            "{cohort} samples at {reads} reads: {scored:?}"
                        );
                    }
                }
            }
        }
    }

    /// **Listing the samples in another order moves the score only in its last digits.** The
    /// samples are multiplied in the order given, so the score is not the same to the last bit;
    /// `PARALOG_LR` is written to four decimals, and this holds the difference far below that.
    /// (The frequency grid's lower end is set by the count of samples, not their order.)
    #[test]
    fn the_samples_order_moves_the_score_by_less_than_it_is_written_to() {
        let samples: Vec<_> = (0..300u32)
            .map(|i| {
                let reads = 3 + (i * 7) % 40;
                let alt = if i % 11 == 0 { reads / 2 } else { 0 };
                obs(
                    0.6 + 0.01 * (i % 90) as f64,
                    alt,
                    reads,
                    0.1 * (i % 4) as f64,
                )
            })
            .collect();
        let reversed: Vec<_> = samples.iter().rev().copied().collect();
        let (forward, backward) = (score(&samples), score(&reversed));
        let moved =
            (forward.paralog_log_likelihood_ratio - backward.paralog_log_likelihood_ratio).abs();
        assert!(moved < 1e-9, "the ratio moved by {moved}");
    }

    // -----------------------------------------------------------------
    // What stutter moves between the two counts (spec §3.2)
    // -----------------------------------------------------------------

    /// The same samples, `stutter` moving reads in each of them.
    fn stuttering(
        samples: &[Option<SampleObservation>],
        reference_as_alternative: f64,
        alternative_as_reference: f64,
    ) -> Vec<Option<SampleObservation>> {
        samples
            .iter()
            .map(|sample| {
                sample.map(|sample| SampleObservation {
                    stutter: StutterShares::new(reference_as_alternative, alternative_as_reference),
                    ..sample
                })
            })
            .collect()
    }

    /// The ratio under `params`, for samples of one inbreeding coefficient each their own.
    fn ratio_under(params: &ParalogModelParams, samples: &[Option<SampleObservation>]) -> f64 {
        let inbreeding: Vec<f64> = samples
            .iter()
            .map(|o| o.map_or(0.0, |s| s.inbreeding_coefficient))
            .collect();
        score_locus_for_paralogy(
            &LocusObservations { samples },
            &vec![SIGMA0; samples.len()],
            &ParalogScorePrecompute::new(params, &inbreeding, samples.len()),
        )
        .paralog_log_likelihood_ratio
    }

    /// **Homozygotes at a repeat that stutters are not carriers of an extra copy.** Fifty
    /// homozygous-reference samples each show 6 of 30 reads of the alternative, one repeat
    /// shorter; five heterozygotes and five homozygotes for the alternative make the variant. At
    /// one copy's depth throughout, there is no duplication here. Told nothing about the repeat,
    /// the score takes the 6 reads for a copy of a duplicated region (the first assertion is the
    /// defect of 2026-12-31); told that stutter moves a fifth of a reference molecule's reads, it
    /// does not. Under both models of the one-copy samples.
    #[test]
    fn homozygotes_at_a_stuttering_repeat_are_not_a_duplication() {
        let mut samples = vec![obs(1.0, 6, 30, 0.0); 50];
        samples.extend(vec![obs(1.0, 14, 30, 0.0); 5]);
        samples.extend(vec![obs(1.0, 28, 30, 0.0); 5]);
        for params in [ParalogModelParams::default(), either_allele()] {
            let untold = ratio_under(&params, &samples);
            let told = ratio_under(&params, &stuttering(&samples, 0.2, 0.05));
            assert!(untold > 20.0, "untold: {untold}");
            assert!(told < -2.0, "told: {told}");
        }
    }

    /// **The two shares are not each other's.** The same homozygous-reference samples, showing 6 of
    /// 30 reads of the alternative: explained where the reference's reads are the ones that move,
    /// and not where the alternative's are.
    #[test]
    fn each_share_belongs_to_its_own_allele() {
        let mut samples = vec![obs(1.0, 6, 30, 0.0); 50];
        samples.extend(vec![obs(1.0, 28, 30, 0.0); 5]);
        let right = ratio_under(&either_allele(), &stuttering(&samples, 0.2, 0.02));
        let swapped = ratio_under(&either_allele(), &stuttering(&samples, 0.02, 0.2));
        assert!(right < -2.0, "right: {right}");
        assert!(swapped > 20.0, "swapped: {swapped}");
    }

    /// **A duplication at a stuttering repeat is still found**, by its depth: a third of the
    /// samples at twice the depth with one copy in four carrying the shorter allele, whose reads
    /// stutter adds to; the others show stutter alone.
    #[test]
    fn a_duplication_at_a_stuttering_repeat_is_still_found() {
        // Carriers: (1/4)(1 − 0.05) + (3/4)(0.2) = 0.39 of 60 reads. The others: 0.2 of 30.
        let mut samples = vec![obs(2.0, 23, 60, 0.0); 20];
        samples.extend(vec![obs(1.0, 6, 30, 0.0); 40]);
        for params in [ParalogModelParams::default(), either_allele()] {
            let told = ratio_under(&params, &stuttering(&samples, 0.2, 0.05));
            assert!(told > 20.0, "told: {told}");
        }
    }

    /// **Where stutter leaves the two alleles' reads alike, the reads say nothing**: with half of
    /// each allele's reads counted to the other, every story expects the same split, and the score
    /// is the depth's alone, whatever the split was.
    #[test]
    fn at_the_highest_stutter_only_the_depth_is_scored() {
        let cohort = |alt: u32| {
            let mut samples = vec![obs(1.0, alt, 30, 0.0); 20];
            samples.extend(vec![obs(1.5, 30 - alt, 30, 0.0); 5]);
            samples
        };
        let depth_only = ratio_under(&either_allele(), &stuttering(&cohort(0), 0.5, 0.5));
        for alt in [3, 10, 15, 30] {
            let ratio = ratio_under(&either_allele(), &stuttering(&cohort(alt), 0.5, 0.5));
            // A stored half is 32,768 units of 65,535, eight parts in a million over a half.
            assert!(
                (ratio - depth_only).abs() < 0.02,
                "{alt}: {ratio} against {depth_only}"
            );
        }
    }

    /// **Samples whose reads stutter does not move are scored with the bits they always were**,
    /// also beside samples whose reads it does: a share of zero is the precomputed factor, and the
    /// formula at zero is the same number.
    #[test]
    fn a_share_of_zero_is_the_factor_without_stutter() {
        let samples = [obs(1.0, 3, 20, 0.0)];
        let precompute = precompute_from(&samples);
        let sample = samples[0].expect("a sample");
        // One unit of the stored share on either side: next to nothing, through the formula.
        let next_to_nothing = SampleObservation {
            stutter: StutterShares::from_units([1, 1]),
            ..sample
        };
        let (without, with) = (
            precompute.one_copy_alleles(&sample),
            precompute.one_copy_alleles(&next_to_nothing),
        );
        for (genotype, (without, with)) in without.iter().zip(&with).enumerate() {
            assert_eq!(
                without.log_likelihood(3.0, 17.0).to_bits(),
                precompute.allele_h1[genotype]
                    .log_likelihood(3.0, 17.0)
                    .to_bits()
            );
            let moved = with.log_likelihood(3.0, 17.0) - without.log_likelihood(3.0, 17.0);
            assert!(moved.abs() < 0.02, "{genotype}: {moved}");
        }
    }

    /// **Finite over the caller's range with stutter from slight to total**: one sample to
    /// thousands, one read to 300, shares up to one.
    #[test]
    fn the_score_is_finite_with_any_stutter() {
        for cohort in [1usize, 17, 3_000] {
            for reads in [1u32, 300] {
                for (from_reference, from_alternative) in [
                    (1e-4, 0.0),
                    (0.2, 0.05),
                    (0.5, 0.5),
                    (0.95, 0.9),
                    (1.0, 1.0),
                ] {
                    let samples: Vec<_> = (0..cohort)
                        .map(|i| obs(1.0, if i % 3 == 0 { reads / 2 } else { 0 }, reads, 0.0))
                        .collect();
                    let samples = stuttering(&samples, from_reference, from_alternative);
                    let ratio = ratio_under(&either_allele(), &samples);
                    assert!(
                        ratio.is_finite(),
                        "{cohort} samples, {reads} reads, {from_reference} and \
                         {from_alternative}: {ratio}"
                    );
                }
            }
        }
    }

    /// **A product too small to be a number has its own logarithm all the same**: 16 samples of 1e-30
    /// each, beside 16 whose product is an ordinary number.
    #[test]
    fn the_logarithm_of_a_product_is_right_where_the_product_is_not_a_number() {
        let [small, usual] = log_products(20, |_| [1e-30, 0.5]);
        assert!((small - 20.0 * float::ln(1e-30)).abs() < 1e-9, "{small}");
        assert!((usual - 20.0 * float::ln(0.5)).abs() < 1e-9, "{usual}");
    }
}
