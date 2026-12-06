//! **The two-state model of autozygosity along one sample's chromosomes**
//! (`doc/devel/ng/spec/local_autozygosity.md` §3).
//!
//! At every site the sample is either *autozygous* — its two copies are one ancestral copy, so its
//! genotype prior uses the capped coefficient [`AUTOZYGOUS_COEFFICIENT`] — or *non-autozygous*,
//! with a coefficient of its own fitted here. The state is hidden; a hidden Markov model along each
//! chromosome infers, at every site, the probability of each state from every *other* site's
//! genotype likelihoods. Everything here is arithmetic on numbers handed in: no file, no thread, no
//! global.

use crate::parameter_estimation::joint::fit::FITTED_INBREEDING_CAP;

/// **The coefficient the autozygous state's genotype prior uses**: the fitted-coefficient cap,
/// 0.99, which charges a heterozygote 20 Phred — a gap reads can overcome
/// (`calling_priors.md` §7). Not fitted: fitting it would reopen the 53-Phred penalty the cap
/// exists to prevent.
pub const AUTOZYGOUS_COEFFICIENT: f64 = FITTED_INBREEDING_CAP;

/// **Below this many samples the cohort's allele frequency is not used** and the non-autozygous
/// state takes the sample's own genotype frequencies instead (spec §3.2). With four samples, a
/// site's frequency without the sample is set by three genomes, and most of a cohort-frequency
/// model's power is the frequency's.
pub const FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES: usize = 5;

/// **The shortest expected segment length the fit may reach, in bases** (spec §3.4). Left free, an
/// outbred sample's fit reached autozygous segments of 4.8 kb and called a chance run of ten
/// homozygous sites autozygous at probability 0.92 (one simulated sample, a site a kb, 10 reads).
/// Autozygosity that short is old enough that the population's allele frequencies already carry
/// it; the segments this model is for — introgressed blocks and the stretches two parental lines
/// share — are hundreds of kilobases long (median 400 kb among the owner's heterozygous tomato
/// blocks, `tomato_introgression_patterns_2026-12-06.md`).
const SHORTEST_SEGMENT_BP: f64 = 5e4;
/// The longest, in bases: longer than any chromosome.
const LONGEST_SEGMENT_BP: f64 = 1e9;

/// **The fit stops when an iteration raises the log-likelihood by less than this**, in natural-log
/// units, or after [`MOST_ITERATIONS`] (spec §3.4).
const CONVERGED_GAIN: f64 = 0.01;
const MOST_ITERATIONS: usize = 60;

/// **The starting points** (spec §3.4): the autozygous share of the genome, crossed with how long
/// one autozygous segment plus one non-autozygous segment is, in bases.
const STARTING_AUTOZYGOUS_SHARES: [f64; 3] = [0.1, 0.5, 0.9];
const STARTING_CYCLE_LENGTHS_BP: [f64; 2] = [3e5, 3e6];

/// **The longest gap a site's weight in the realised share stands for**, in bases. Region-restricted
/// runs leave megabases between sites at each region's edge, and an uncapped weight let those
/// edge sites decide the share (measured: 0.52 on a tomato2 sample whose sites were 91 % above
/// 0.9). Ten times the typical gap between sites at one variant a kilobase.
const LARGEST_WEIGHTED_GAP_BP: f64 = 10_000.0;

/// The two states, as indices into every two-entry array here.
const AUTOZYGOUS: usize = 0;
const NON_AUTOZYGOUS: usize = 1;

/// **One chromosome's sites, as one sample's model reads them.**
///
/// Parallel vectors, one entry a site, in increasing position. The likelihoods are the sample's
/// reads under 0, 1 and 2 copies of the alternative allele, scaled so the largest is 1; equal
/// entries mean the reads say nothing. `frequencies` is the alternative allele's cohort frequency
/// with this sample left out (spec §3.2); it is unused when the model reads the sample's own
/// genotype frequencies.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ChromosomeSites {
    /// The contig's index in the reference.
    pub contig: u32,
    /// 1-based positions, strictly increasing.
    pub positions: Vec<u64>,
    /// The alternative allele's frequency without this sample, inside `(0, 1)`.
    pub frequencies: Vec<f64>,
    /// `L(0/0), L(0/1), L(1/1)`, each in `[0, 1]`, the largest 1.
    pub likelihoods: Vec<[f64; 3]>,
}

impl ChromosomeSites {
    /// How many sites this chromosome holds.
    #[must_use]
    pub fn len(&self) -> usize {
        self.positions.len()
    }

    /// Whether it holds none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }
}

/// **Where the non-autozygous state's genotype frequencies come from** (spec §3.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenotypeFrequencySource {
    /// Hardy–Weinberg proportions at the cohort's frequency, mixed with the inbred branch at the
    /// fitted coefficient — five samples or more.
    CohortFrequency,
    /// The sample's own genotype frequencies at the candidate sites, fitted here — fewer than
    /// five samples, including one.
    OwnGenotypeFrequencies,
}

/// **One sample's fitted model** (spec §3.4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AutozygosityFit {
    /// How long, on average, an autozygous segment lasts, in bases.
    pub autozygous_segment_bp: f64,
    /// How long a non-autozygous segment lasts, in bases.
    pub non_autozygous_segment_bp: f64,
    /// The non-autozygous state's inbreeding coefficient. Fitted under
    /// [`GenotypeFrequencySource::CohortFrequency`]; 0 otherwise, since without a cohort there is
    /// no expected heterozygosity to measure a deficit against.
    pub non_autozygous_coefficient: f64,
    /// **The probability that a site shows a heterozygote whatever the state** — misplaced reads,
    /// collapsed paralogs, errors — fitted per sample (spec §3.2).
    pub false_heterozygote_rate: f64,
    /// The non-autozygous state's genotype frequencies under
    /// [`GenotypeFrequencySource::OwnGenotypeFrequencies`]; unused otherwise.
    pub own_genotype_frequencies: [f64; 3],
    /// Which of the two sources the model read.
    pub source: GenotypeFrequencySource,
    /// The log-likelihood of the sample's sites under this fit, natural log.
    pub log_likelihood: f64,
    /// The second-best starting point's log-likelihood: equal to `log_likelihood` (within the
    /// stopping gain) when every start reached the same answer.
    pub second_best_log_likelihood: f64,
    /// Iterations the kept start ran.
    pub iterations: usize,
}

impl AutozygosityFit {
    /// **The chain's long-run autozygous share**: the fraction of an endless genome from this
    /// chain that would lie in the autozygous state.
    #[must_use]
    pub fn long_run_autozygous_share(&self) -> f64 {
        self.autozygous_segment_bp / (self.autozygous_segment_bp + self.non_autozygous_segment_bp)
    }

    /// The coefficient the genotype prior uses where the autozygous state has probability
    /// `autozygous_probability`.
    #[must_use]
    pub fn coefficient_at(&self, autozygous_probability: f64) -> f64 {
        autozygous_probability * AUTOZYGOUS_COEFFICIENT
            + (1.0 - autozygous_probability) * self.non_autozygous_coefficient
    }
}

/// **The fit, and at every site the autozygous state's probability given every other site.**
#[derive(Debug, Clone, PartialEq)]
pub struct SampleAutozygosity {
    /// The fitted model.
    pub fit: AutozygosityFit,
    /// Per chromosome, in the order the sites were handed in: each site's probability of the
    /// autozygous state given every site but itself (spec §3.4).
    pub leave_one_out_autozygous_probability: Vec<Vec<f64>>,
    /// **Each starting point's climb**: per start, per iteration, the log-likelihood and the
    /// parameters it was computed at (autozygous segment, non-autozygous segment, coefficient).
    /// For diagnosis only.
    pub start_traces: Vec<Vec<IterationTrace>>,
    /// **The share of the sample's sites in the autozygous state**, each site weighted by the
    /// distance to the next site on its chromosome (half the gap either side): the realised
    /// autozygous fraction of the stretch the sites span.
    pub realised_autozygous_share: f64,
}

/// One iteration of one start: the log-likelihood and the parameters it was computed at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IterationTrace {
    pub log_likelihood: f64,
    pub autozygous_segment_bp: f64,
    pub non_autozygous_segment_bp: f64,
    pub non_autozygous_coefficient: f64,
    pub false_heterozygote_rate: f64,
}

/// What every site contributes to both states' emissions, precomputed once: the emission is
/// `base + coefficient · slope` under the cohort-frequency source, because the genotype prior is
/// linear in the coefficient.
struct SiteTerms {
    base: f64,
    slope: f64,
}

fn cohort_site_terms(frequency: f64, likelihoods: [f64; 3]) -> SiteTerms {
    let p = frequency;
    let q = 1.0 - p;
    let random_mating = [q * q, 2.0 * p * q, p * p];
    let inbred = [q, 0.0, p];
    let mut base = 0.0;
    let mut slope = 0.0;
    for genotype in 0..3 {
        base += likelihoods[genotype] * random_mating[genotype];
        slope += likelihoods[genotype] * (inbred[genotype] - random_mating[genotype]);
    }
    SiteTerms { base, slope }
}

/// The two states' emissions at one site, the false heterozygote mixed in (spec §3.2).
fn emissions_at(
    parameters: &ModelParameters,
    site_terms: &SiteTerms,
    likelihoods: [f64; 3],
) -> [f64; 2] {
    let rate = parameters.false_heterozygote_rate;
    state_emissions(parameters, site_terms, likelihoods)
        .map(|emission| (1.0 - rate) * emission + rate * likelihoods[1])
}

/// The two states' emissions at one site before the false heterozygote is mixed in.
fn state_emissions(
    parameters: &ModelParameters,
    site_terms: &SiteTerms,
    likelihoods: [f64; 3],
) -> [f64; 2] {
    match parameters.source {
        GenotypeFrequencySource::CohortFrequency => [
            site_terms.base + AUTOZYGOUS_COEFFICIENT * site_terms.slope,
            site_terms.base + parameters.non_autozygous_coefficient * site_terms.slope,
        ],
        GenotypeFrequencySource::OwnGenotypeFrequencies => {
            let pi = parameters.own_genotype_frequencies;
            let non_autozygous =
                likelihoods[0] * pi[0] + likelihoods[1] * pi[1] + likelihoods[2] * pi[2];
            let one_allele_draw =
                likelihoods[0] * (pi[0] + pi[1] / 2.0) + likelihoods[2] * (pi[2] + pi[1] / 2.0);
            [
                AUTOZYGOUS_COEFFICIENT * one_allele_draw
                    + (1.0 - AUTOZYGOUS_COEFFICIENT) * non_autozygous,
                non_autozygous,
            ]
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct ModelParameters {
    segment_bp: [f64; 2],
    false_heterozygote_rate: f64,
    non_autozygous_coefficient: f64,
    own_genotype_frequencies: [f64; 3],
    source: GenotypeFrequencySource,
}

impl ModelParameters {
    fn long_run_share(&self) -> [f64; 2] {
        let autozygous =
            self.segment_bp[AUTOZYGOUS] / (self.segment_bp[AUTOZYGOUS] + self.segment_bp[1]);
        [autozygous, 1.0 - autozygous]
    }

    /// `T[from][to]` across a gap of `distance` bases.
    fn transitions(&self, distance: f64) -> [[f64; 2]; 2] {
        let leave_autozygous = -crate::float::exp_m1(-distance / self.segment_bp[AUTOZYGOUS]);
        let leave_non_autozygous =
            -crate::float::exp_m1(-distance / self.segment_bp[NON_AUTOZYGOUS]);
        [
            [1.0 - leave_autozygous, leave_autozygous],
            [leave_non_autozygous, 1.0 - leave_non_autozygous],
        ]
    }
}

/// Scratch for one chromosome's forward-backward pass, reused across iterations.
#[derive(Default)]
struct ForwardBackward {
    /// The state's probability at a site given the sites before it (before the site's emission).
    predicted: Vec<[f64; 2]>,
    /// Given the sites up to and including it.
    filtered: Vec<[f64; 2]>,
    /// The scaled probability of the sites after it, given the state at it.
    backward: Vec<[f64; 2]>,
    /// Each site's emissions.
    emissions: Vec<[f64; 2]>,
    /// The forward pass's normaliser at each site.
    scale: Vec<f64>,
}

/// The expected counts one iteration's M-step needs, summed over chromosomes.
#[derive(Default)]
struct ExpectedCounts {
    /// Σ over gaps of P(stay in s) · gap, per state.
    stay_distance: [f64; 2],
    /// (gap, P(leave s across it)) for gaps where leaving has any weight, per state.
    leaves: [Vec<(f64, f64)>; 2],
    /// (base, slope, L(0/1), P(non-autozygous)) per site, for the coefficient's update.
    non_autozygous_sites: Vec<(f64, f64, f64, f64)>,
    /// (autozygous emission, non-autozygous emission — both before the false heterozygote —,
    /// L(0/1), P(autozygous)) per site, for the false-heterozygote rate's update.
    false_heterozygote_sites: Vec<(f64, f64, f64, f64)>,
    /// Expected genotype counts in the non-autozygous state, for the own-frequency update.
    non_autozygous_genotypes: [f64; 3],
}

#[allow(
    clippy::needless_range_loop,
    reason = "each site reads several parallel arrays and its neighbour, which an index says plainly"
)]
fn forward_backward(
    parameters: &ModelParameters,
    sites: &ChromosomeSites,
    site_terms: &[SiteTerms],
    scratch: &mut ForwardBackward,
) -> f64 {
    let n = sites.len();
    scratch.predicted.clear();
    scratch.filtered.clear();
    scratch.emissions.clear();
    scratch.scale.clear();
    scratch.backward.clear();
    scratch.backward.resize(n, [1.0, 1.0]);
    let mut log_likelihood = 0.0;
    let mut previous_filtered = [0.0; 2];
    for i in 0..n {
        let predicted = if i == 0 {
            parameters.long_run_share()
        } else {
            let t = parameters.transitions((sites.positions[i] - sites.positions[i - 1]) as f64);
            [
                previous_filtered[0] * t[0][0] + previous_filtered[1] * t[1][0],
                previous_filtered[0] * t[0][1] + previous_filtered[1] * t[1][1],
            ]
        };
        let emission = emissions_at(parameters, &site_terms[i], sites.likelihoods[i]);
        let joint = [predicted[0] * emission[0], predicted[1] * emission[1]];
        let scale = (joint[0] + joint[1]).max(f64::MIN_POSITIVE);
        let filtered = [joint[0] / scale, joint[1] / scale];
        log_likelihood += crate::float::ln(scale);
        scratch.predicted.push(predicted);
        scratch.filtered.push(filtered);
        scratch.emissions.push(emission);
        scratch.scale.push(scale);
        previous_filtered = filtered;
    }
    for i in (0..n.saturating_sub(1)).rev() {
        let t = parameters.transitions((sites.positions[i + 1] - sites.positions[i]) as f64);
        let next = scratch.backward[i + 1];
        let emission = scratch.emissions[i + 1];
        let scale = scratch.scale[i + 1];
        let weighted = [emission[0] * next[0], emission[1] * next[1]];
        scratch.backward[i] = [
            (t[0][0] * weighted[0] + t[0][1] * weighted[1]) / scale,
            (t[1][0] * weighted[0] + t[1][1] * weighted[1]) / scale,
        ];
    }
    log_likelihood
}

#[allow(
    clippy::needless_range_loop,
    reason = "each site reads several parallel arrays and its neighbour, which an index says plainly"
)]
fn accumulate_expected_counts(
    parameters: &ModelParameters,
    sites: &ChromosomeSites,
    site_terms: &[SiteTerms],
    scratch: &ForwardBackward,
    counts: &mut ExpectedCounts,
) {
    let n = sites.len();
    for i in 0..n {
        let posterior = [
            scratch.filtered[i][0] * scratch.backward[i][0],
            scratch.filtered[i][1] * scratch.backward[i][1],
        ];
        let total = posterior[0] + posterior[1];
        let non_autozygous = if total > 0.0 {
            posterior[1] / total
        } else {
            0.5
        };
        counts.non_autozygous_sites.push((
            site_terms[i].base,
            site_terms[i].slope,
            sites.likelihoods[i][1],
            non_autozygous,
        ));
        let before_mixing = state_emissions(parameters, &site_terms[i], sites.likelihoods[i]);
        counts.false_heterozygote_sites.push((
            before_mixing[0],
            before_mixing[1],
            sites.likelihoods[i][1],
            1.0 - non_autozygous,
        ));
        if parameters.source == GenotypeFrequencySource::OwnGenotypeFrequencies {
            let pi = parameters.own_genotype_frequencies;
            let l = sites.likelihoods[i];
            let joint = [l[0] * pi[0], l[1] * pi[1], l[2] * pi[2]];
            let sum = joint[0] + joint[1] + joint[2];
            if sum > 0.0 {
                for genotype in 0..3 {
                    counts.non_autozygous_genotypes[genotype] +=
                        non_autozygous * joint[genotype] / sum;
                }
            }
        }
        if i == 0 {
            continue;
        }
        let distance = (sites.positions[i] - sites.positions[i - 1]) as f64;
        let t = parameters.transitions(distance);
        let before = scratch.filtered[i - 1];
        let emission = scratch.emissions[i];
        let after = scratch.backward[i];
        let scale = scratch.scale[i];
        for from in 0..2 {
            let stay = before[from] * t[from][from] * emission[from] * after[from] / scale;
            let to = 1 - from;
            let leave = before[from] * t[from][to] * emission[to] * after[to] / scale;
            counts.stay_distance[from] += stay * distance;
            if leave > 1e-12 {
                counts.leaves[from].push((distance, leave));
            }
        }
    }
}

/// **The segment length that maximises the expected transition log-probability** for one state:
/// `−stay_distance/ℓ + Σ leave · ln(1 − exp(−gap/ℓ))`, by bisection on its derivative in `ln ℓ`,
/// which falls monotonically.
fn best_segment_length(stay_distance: f64, leaves: &[(f64, f64)]) -> f64 {
    let derivative_at = |length: f64| {
        // d/d(ln ℓ) of the objective.
        let mut value = stay_distance / length;
        for &(gap, leave) in leaves {
            let x = gap / length;
            // d/d(ln ℓ) ln(1 − e^{−x}) = −x e^{−x} / (1 − e^{−x}) = −x / (e^{x} − 1)
            value -= leave * x / crate::float::exp_m1(x).max(f64::MIN_POSITIVE);
        }
        value
    };
    let (mut low, mut high) = (
        crate::float::ln(SHORTEST_SEGMENT_BP),
        crate::float::ln(LONGEST_SEGMENT_BP),
    );
    if derivative_at(crate::float::exp(low)) <= 0.0 {
        return SHORTEST_SEGMENT_BP;
    }
    if derivative_at(crate::float::exp(high)) >= 0.0 {
        return LONGEST_SEGMENT_BP;
    }
    for _ in 0..50 {
        let middle = 0.5 * (low + high);
        if derivative_at(crate::float::exp(middle)) > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    crate::float::exp(0.5 * (low + high))
}

/// **The non-autozygous coefficient that maximises
/// `Σ w · ln((1 − r)(base + F · slope) + r · L(0/1))`** over `[0, AUTOZYGOUS_COEFFICIENT]`, `r` the
/// false-heterozygote rate — concave in `F`, so bisection on the derivative.
fn best_non_autozygous_coefficient(sites: &[(f64, f64, f64, f64)], rate: f64) -> f64 {
    let derivative_at = |coefficient: f64| {
        sites
            .iter()
            .map(|&(base, slope, heterozygote, weight)| {
                weight * (1.0 - rate) * slope
                    / ((1.0 - rate) * (base + coefficient * slope) + rate * heterozygote)
                        .max(f64::MIN_POSITIVE)
            })
            .sum::<f64>()
    };
    let (mut low, mut high) = (0.0, AUTOZYGOUS_COEFFICIENT);
    if derivative_at(low) <= 0.0 {
        return 0.0;
    }
    if derivative_at(high) >= 0.0 {
        return AUTOZYGOUS_COEFFICIENT;
    }
    for _ in 0..40 {
        let middle = 0.5 * (low + high);
        if derivative_at(middle) > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// **The largest false-heterozygote rate the fit may reach**: one site in a hundred showing a
/// heterozygote whatever the state. The rate is there to absorb artifacts — the inbred tomato2
/// samples fit 2e-5 to 1e-3 — and left free to 0.2 it reached 0.15 on a tomato2 hybrid
/// (SRS1839220), where it let the autozygous state explain stretches that are heterozygous at
/// one site in seven, which calling would then have called at `F = 0.99`. A partial deficit of
/// heterozygotes is the non-autozygous coefficient's to fit.
const LARGEST_FALSE_HETEROZYGOTE_RATE: f64 = 0.01;

/// Where the false-heterozygote rate starts: one site in a thousand.
const STARTING_FALSE_HETEROZYGOTE_RATE: f64 = 1e-3;

/// **The false-heterozygote rate that maximises `Σ_s P(s) · ln((1 − r) E_s + r · L(0/1))`** over
/// `[0, LARGEST_FALSE_HETEROZYGOTE_RATE]` — concave in `r`, so bisection on the derivative.
fn best_false_heterozygote_rate(sites: &[(f64, f64, f64, f64)]) -> f64 {
    let derivative_at = |rate: f64| {
        sites
            .iter()
            .map(
                |&(autozygous, non_autozygous, heterozygote, p_autozygous)| {
                    let term = |emission: f64| {
                        (heterozygote - emission)
                            / ((1.0 - rate) * emission + rate * heterozygote).max(f64::MIN_POSITIVE)
                    };
                    p_autozygous * term(autozygous) + (1.0 - p_autozygous) * term(non_autozygous)
                },
            )
            .sum::<f64>()
    };
    let (mut low, mut high) = (0.0, LARGEST_FALSE_HETEROZYGOTE_RATE);
    if derivative_at(low) <= 0.0 {
        return 0.0;
    }
    if derivative_at(high) >= 0.0 {
        return LARGEST_FALSE_HETEROZYGOTE_RATE;
    }
    for _ in 0..40 {
        let middle = 0.5 * (low + high);
        if derivative_at(middle) > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// The smallest share any of the sample's own genotype frequencies may fall to, so that no
/// genotype becomes impossible.
const SMALLEST_OWN_GENOTYPE_FREQUENCY: f64 = 1e-4;

fn starting_own_genotype_frequencies(chromosomes: &[ChromosomeSites]) -> [f64; 3] {
    let mut counts = [1.0; 3];
    for chromosome in chromosomes {
        for l in &chromosome.likelihoods {
            let sum = l[0] + l[1] + l[2];
            for genotype in 0..3 {
                counts[genotype] += l[genotype] / sum;
            }
        }
    }
    let total: f64 = counts.iter().sum();
    counts.map(|count| count / total)
}

/// **Fit one sample's model and compute every site's leave-one-out autozygous probability.**
///
/// `chromosomes` hold the sample's sites; an empty list, or one with no site, returns the
/// starting point the fit would have used and no probabilities to speak of — the caller decides
/// what an unfittable sample is offered (`local_autozygosity.md` §4.2).
#[must_use]
pub fn fit_sample(
    chromosomes: &[ChromosomeSites],
    source: GenotypeFrequencySource,
) -> SampleAutozygosity {
    let site_terms: Vec<Vec<SiteTerms>> = chromosomes
        .iter()
        .map(|chromosome| {
            chromosome
                .frequencies
                .iter()
                .zip(&chromosome.likelihoods)
                .map(|(&frequency, &likelihoods)| match source {
                    GenotypeFrequencySource::CohortFrequency => {
                        cohort_site_terms(frequency, likelihoods)
                    }
                    GenotypeFrequencySource::OwnGenotypeFrequencies => SiteTerms {
                        base: 0.0,
                        slope: 0.0,
                    },
                })
                .collect()
        })
        .collect();
    let own_start = starting_own_genotype_frequencies(chromosomes);
    let mut scratch = ForwardBackward::default();
    let mut results: Vec<(f64, ModelParameters, usize)> = Vec::new();
    let mut start_traces = Vec::new();
    for share in STARTING_AUTOZYGOUS_SHARES {
        for cycle in STARTING_CYCLE_LENGTHS_BP {
            let start = ModelParameters {
                segment_bp: [share * cycle, (1.0 - share) * cycle]
                    .map(|length| length.clamp(SHORTEST_SEGMENT_BP, LONGEST_SEGMENT_BP)),
                false_heterozygote_rate: STARTING_FALSE_HETEROZYGOTE_RATE,
                non_autozygous_coefficient: 0.0,
                own_genotype_frequencies: own_start,
                source,
            };
            let mut trace = Vec::new();
            results.push(fit_from(
                start,
                chromosomes,
                &site_terms,
                &mut scratch,
                &mut trace,
            ));
            start_traces.push(trace);
        }
    }
    results.sort_by(|a, b| b.0.total_cmp(&a.0));
    let (log_likelihood, parameters, iterations) = results[0];
    let second_best_log_likelihood = results.get(1).map_or(log_likelihood, |r| r.0);

    let mut leave_one_out = Vec::with_capacity(chromosomes.len());
    let mut weighted_autozygous = 0.0;
    let mut weight_total = 0.0;
    for (chromosome, terms) in chromosomes.iter().zip(&site_terms) {
        forward_backward(&parameters, chromosome, terms, &mut scratch);
        let n = chromosome.len();
        let mut probabilities = Vec::with_capacity(n);
        for i in 0..n {
            let predicted = scratch.predicted[i];
            let after = scratch.backward[i];
            let unnormalised = [predicted[0] * after[0], predicted[1] * after[1]];
            let total = unnormalised[0] + unnormalised[1];
            probabilities.push(if total > 0.0 {
                unnormalised[0] / total
            } else {
                parameters.long_run_share()[AUTOZYGOUS]
            });
            let posterior = [
                scratch.filtered[i][0] * after[0],
                scratch.filtered[i][1] * after[1],
            ];
            let posterior_total = posterior[0] + posterior[1];
            let gap_before = if i > 0 {
                (chromosome.positions[i] - chromosome.positions[i - 1]) as f64
            } else {
                0.0
            };
            let gap_after = if i + 1 < n {
                (chromosome.positions[i + 1] - chromosome.positions[i]) as f64
            } else {
                0.0
            };
            let weight = 0.5
                * (gap_before.min(LARGEST_WEIGHTED_GAP_BP)
                    + gap_after.min(LARGEST_WEIGHTED_GAP_BP));
            if posterior_total > 0.0 && weight > 0.0 {
                weighted_autozygous += weight * posterior[0] / posterior_total;
                weight_total += weight;
            }
        }
        leave_one_out.push(probabilities);
    }
    let realised_autozygous_share = if weight_total > 0.0 {
        weighted_autozygous / weight_total
    } else {
        parameters.long_run_share()[AUTOZYGOUS]
    };
    SampleAutozygosity {
        fit: AutozygosityFit {
            autozygous_segment_bp: parameters.segment_bp[AUTOZYGOUS],
            non_autozygous_segment_bp: parameters.segment_bp[NON_AUTOZYGOUS],
            false_heterozygote_rate: parameters.false_heterozygote_rate,
            non_autozygous_coefficient: match source {
                GenotypeFrequencySource::CohortFrequency => parameters.non_autozygous_coefficient,
                GenotypeFrequencySource::OwnGenotypeFrequencies => 0.0,
            },
            own_genotype_frequencies: parameters.own_genotype_frequencies,
            source,
            log_likelihood,
            second_best_log_likelihood,
            iterations,
        },
        leave_one_out_autozygous_probability: leave_one_out,
        start_traces,
        realised_autozygous_share,
    }
}

/// Baum–Welch from one starting point: the best log-likelihood reached, the parameters that
/// reached it, and the iterations run.
fn fit_from(
    start: ModelParameters,
    chromosomes: &[ChromosomeSites],
    site_terms: &[Vec<SiteTerms>],
    scratch: &mut ForwardBackward,
    trace: &mut Vec<IterationTrace>,
) -> (f64, ModelParameters, usize) {
    let mut parameters = start;
    let mut best = (f64::NEG_INFINITY, parameters, 0);
    let mut previous = f64::NEG_INFINITY;
    for iteration in 1..=MOST_ITERATIONS {
        let mut counts = ExpectedCounts::default();
        let mut log_likelihood = 0.0;
        for (chromosome, terms) in chromosomes.iter().zip(site_terms) {
            if chromosome.is_empty() {
                continue;
            }
            log_likelihood += forward_backward(&parameters, chromosome, terms, scratch);
            accumulate_expected_counts(&parameters, chromosome, terms, scratch, &mut counts);
        }
        trace.push(IterationTrace {
            log_likelihood,
            autozygous_segment_bp: parameters.segment_bp[AUTOZYGOUS],
            non_autozygous_segment_bp: parameters.segment_bp[NON_AUTOZYGOUS],
            non_autozygous_coefficient: parameters.non_autozygous_coefficient,
            false_heterozygote_rate: parameters.false_heterozygote_rate,
        });
        if log_likelihood > best.0 {
            best = (log_likelihood, parameters, iteration);
        }
        if log_likelihood - previous < CONVERGED_GAIN {
            break;
        }
        previous = log_likelihood;
        for state in 0..2 {
            parameters.segment_bp[state] =
                best_segment_length(counts.stay_distance[state], &counts.leaves[state]);
        }
        parameters.false_heterozygote_rate =
            best_false_heterozygote_rate(&counts.false_heterozygote_sites);
        match parameters.source {
            GenotypeFrequencySource::CohortFrequency => {
                parameters.non_autozygous_coefficient = best_non_autozygous_coefficient(
                    &counts.non_autozygous_sites,
                    parameters.false_heterozygote_rate,
                );
            }
            GenotypeFrequencySource::OwnGenotypeFrequencies => {
                let total: f64 = counts.non_autozygous_genotypes.iter().sum();
                if total > 0.0 {
                    let mut pi = counts
                        .non_autozygous_genotypes
                        .map(|count| (count / total).max(SMALLEST_OWN_GENOTYPE_FREQUENCY));
                    let sum: f64 = pi.iter().sum();
                    pi = pi.map(|share| share / sum);
                    parameters.own_genotype_frequencies = pi;
                }
            }
        }
    }
    best
}

/// **The alternative allele's frequency with one sample left out, held inside the open interval**
/// (spec §3.2): `(2N·p − E) / (2N − 2)`, where `E` is the sample's expected count of the
/// alternative allele under `p` and random mating, clamped to `[1/(4N), 1 − 1/(4N)]`.
#[must_use]
pub fn frequency_without_sample(frequency: f64, samples_scored: f64, likelihoods: [f64; 3]) -> f64 {
    let n = samples_scored.max(1.0);
    let p = frequency.clamp(0.0, 1.0);
    let q = 1.0 - p;
    let weights = [
        likelihoods[0] * q * q,
        likelihoods[1] * 2.0 * p * q,
        likelihoods[2] * p * p,
    ];
    let total = weights[0] + weights[1] + weights[2];
    let expected_alternative = if total > 0.0 {
        (weights[1] + 2.0 * weights[2]) / total
    } else {
        2.0 * p
    };
    let without = if n > 1.0 {
        (2.0 * n * p - expected_alternative) / (2.0 * n - 2.0)
    } else {
        p
    };
    let floor = 1.0 / (4.0 * n);
    without.clamp(floor, 1.0 - floor)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splitmix::splitmix64;

    /// A counter hashed by splitmix64: a reproducible stream without a dependency.
    struct Draws(u64);

    /// A uniform draw in `[0, 1)`.
    fn uniform(rng: &mut Draws) -> f64 {
        rng.0 += 1;
        (splitmix64(rng.0) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// **A simulated sample**: sites every `spacing` bases, frequencies uniform in `[0.05, 0.95]`;
    /// the true state is autozygous outside `[block_start, block_end)` and non-autozygous inside.
    /// Each genotype is read by `depth` reads with error `0.01`; the likelihoods are binomial.
    fn simulated(
        sites: usize,
        spacing: u64,
        block: (u64, u64),
        depth: u32,
        seed: u64,
    ) -> (ChromosomeSites, Vec<bool>) {
        let mut rng = Draws(seed.wrapping_mul(0x1000_0000));
        let mut chromosome = ChromosomeSites::default();
        let mut truth = Vec::new();
        for index in 0..sites {
            let position = 1 + index as u64 * spacing;
            let p = 0.05 + 0.9 * uniform(&mut rng);
            let autozygous = !(block.0 <= position && position < block.1);
            let first = uniform(&mut rng) < p;
            let second = if autozygous {
                first
            } else {
                uniform(&mut rng) < p
            };
            let copies = u32::from(first) + u32::from(second);
            let alt_share = [0.01, 0.5, 0.99][copies as usize];
            let mut alt_reads = 0;
            for _ in 0..depth {
                if uniform(&mut rng) < alt_share {
                    alt_reads += 1;
                }
            }
            let ref_reads = depth - alt_reads;
            let log_l = [0.01_f64, 0.5, 0.99].map(|share| {
                f64::from(alt_reads) * crate::float::ln(share)
                    + f64::from(ref_reads) * crate::float::ln(1.0 - share)
            });
            let best = log_l.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            chromosome.positions.push(position);
            chromosome.frequencies.push(p);
            chromosome
                .likelihoods
                .push(log_l.map(|l| crate::float::exp(l - best)));
            truth.push(autozygous);
        }
        (chromosome, truth)
    }

    fn agreement(probabilities: &[f64], truth: &[bool]) -> f64 {
        let right = probabilities
            .iter()
            .zip(truth)
            .filter(|&(&p, &autozygous)| (p > 0.5) == autozygous)
            .count();
        right as f64 / truth.len() as f64
    }

    /// **An inbred line with one heterozygous block is placed right at 10 reads and at 3**: the
    /// block's sites come out non-autozygous and the rest autozygous, and the leave-one-out
    /// probability agrees with the truth at nearly every site.
    #[test]
    fn a_heterozygous_block_in_an_inbred_line_is_found_at_ten_reads_and_at_three() {
        for depth in [10, 3] {
            let (chromosome, truth) = simulated(4_000, 1_000, (1_500_000, 2_000_000), depth, 7);
            let result = fit_sample(
                std::slice::from_ref(&chromosome),
                GenotypeFrequencySource::CohortFrequency,
            );
            let agree = agreement(&result.leave_one_out_autozygous_probability[0], &truth);
            assert!(agree > 0.97, "depth {depth}: {agree}");
            assert!(
                (result.realised_autozygous_share - 0.875).abs() < 0.03,
                "depth {depth}: {}",
                result.realised_autozygous_share
            );
        }
    }

    /// **An outbred sample comes out non-autozygous nearly everywhere**: fewer than 1 site in 100
    /// has a leave-one-out autozygous probability above one half, and the non-autozygous
    /// coefficient stays near 0. *Nearly*: at a site a kilobase, a chance run of fifteen
    /// homozygous sites (probability 0.67^15, about ten such runs in 4,000 sites) still reaches
    /// 0.79 in this draw.
    #[test]
    fn an_outbred_sample_comes_out_non_autozygous_nearly_everywhere() {
        let (chromosome, _) = simulated(4_000, 1_000, (0, u64::MAX), 10, 11);
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
        );
        let above_half = result.leave_one_out_autozygous_probability[0]
            .iter()
            .filter(|&&p| p > 0.5)
            .count();
        assert!(above_half < 40, "{above_half}");
        assert!(result.realised_autozygous_share < 0.02);
        assert!(result.fit.non_autozygous_coefficient < 0.1);
    }

    /// **One sample, no cohort frequency**: the sample's own genotype frequencies still place the
    /// block.
    #[test]
    fn one_sample_places_the_block_from_its_own_genotype_frequencies() {
        let (chromosome, truth) = simulated(4_000, 1_000, (1_500_000, 2_000_000), 10, 3);
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::OwnGenotypeFrequencies,
        );
        let agree = agreement(&result.leave_one_out_autozygous_probability[0], &truth);
        assert!(agree > 0.95, "{agree}");
        assert_eq!(result.fit.non_autozygous_coefficient, 0.0);
    }

    /// **The site's own reads do not decide its prior.** A lone heterozygote with 30 reads in the
    /// middle of a long autozygous stretch leaves its own leave-one-out probability where its
    /// neighbours put it: high.
    #[test]
    fn a_sites_own_reads_do_not_enter_its_prior() {
        let (mut chromosome, _) = simulated(2_000, 1_000, (u64::MAX, u64::MAX), 10, 5);
        let middle = 1_000;
        chromosome.frequencies[middle] = 0.5;
        chromosome.likelihoods[middle] = [1e-60, 1.0, 1e-60];
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
        );
        assert!(result.leave_one_out_autozygous_probability[0][middle] > 0.9);
    }

    /// **Sites with no information leave the probability near the chain's long-run share**: equal
    /// at every site, and within 0.05 of the share (the chain's own balance at a 1 kb gap differs
    /// from it slightly, since leaving each state is drawn per gap).
    #[test]
    fn sites_with_flat_likelihoods_fall_back_to_the_long_run_share() {
        let mut chromosome = ChromosomeSites::default();
        for index in 0..500 {
            chromosome.positions.push(1 + index * 1_000);
            chromosome.frequencies.push(0.3);
            chromosome.likelihoods.push([1.0, 1.0, 1.0]);
        }
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
        );
        let share = result.fit.long_run_autozygous_share();
        let probabilities = &result.leave_one_out_autozygous_probability[0];
        for probability in probabilities {
            assert!((probability - share).abs() < 0.05, "{probability} {share}");
            assert!((probability - probabilities[250]).abs() < 0.05);
        }
    }

    #[test]
    fn a_frequency_without_the_sample_removes_its_alleles_and_stays_inside_the_interval() {
        // Ten samples, frequency 0.05: one copy among twenty. A sample whose reads say it is the
        // heterozygote leaves zero, held at 1/40.
        let without = frequency_without_sample(0.05, 10.0, [1e-30, 1.0, 1e-30]);
        assert!((without - 0.025).abs() < 1e-12);
        // A homozygous reference sample leaves the other copies: 1/18.
        let without = frequency_without_sample(0.05, 10.0, [1.0, 1e-30, 1e-30]);
        assert!((without - 1.0 / 18.0).abs() < 1e-9);
    }
}
