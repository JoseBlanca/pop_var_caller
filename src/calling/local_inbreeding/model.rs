//! **The model of autozygosity along one sample's chromosomes**
//! (`doc/devel/ng/spec/local_autozygosity.md` §3).
//!
//! At every site the sample is in one of three states:
//!
//! - **autozygous** — its two copies are one ancestral copy, so its genotype prior uses the capped
//!   coefficient [`AUTOZYGOUS_COEFFICIENT`];
//! - **non-autozygous** — two independent copies: Hardy–Weinberg proportions at the cohort's
//!   frequency, coefficient 0 (owner, 2026-12-07);
//! - **a heterozygous cluster inside autozygous genome** — a short stretch, a few kilobases, where
//!   sites show heterozygotes far more often than autozygosity allows: misplaced reads, a collapsed
//!   paralog. Its prior is the autozygous one, because the genome around it is autozygous; it exists
//!   so that such a cluster is not read as a non-autozygous stretch (measured on tomato1, spec
//!   §3.3).
//!
//! The state is hidden; a hidden Markov model along each chromosome infers, at every site, the
//! probability of each state from every *other* site's genotype likelihoods. Everything here is
//! arithmetic on numbers handed in: no file, no thread, no global.

#![allow(
    clippy::needless_range_loop,
    reason = "the forward-backward loops index several three-state arrays by state, which an index says plainly"
)]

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

/// **The shortest expected length of an autozygous or non-autozygous segment, and of the stretch
/// between two clusters, in bases** (spec §3.3). Left free, an outbred sample's fit reached
/// autozygous segments of 4.8 kb and called a chance run of ten homozygous sites autozygous at
/// probability 0.92 (one simulated sample, a site a kb, 10 reads). Autozygosity that short is old
/// enough that the population's allele frequencies already carry it; the segments this model is
/// for — introgressed blocks and the stretches two parental lines share — are hundreds of
/// kilobases long (median 400 kb among the owner's heterozygous tomato blocks,
/// `tomato_introgression_patterns_2026-12-06.md`).
const SHORTEST_SEGMENT_BP: f64 = 5e4;
/// The longest, in bases: longer than any chromosome.
const LONGEST_SEGMENT_BP: f64 = 1e9;

/// **A heterozygous cluster lasts between 100 bases and 5 kb, and clusters start at least 500 kb
/// apart, on average** (spec §3.3). A collapsed paralog or a pile of misplaced reads spans one to a
/// few read lengths and is rare. Allowed 20 kb and 50 kb, a tomato2 hybrid (SRS1839250, 59
/// samples, about 5x) fitted clusters of 18.6 kb every 68 kb: a fifth of its autozygous genome in
/// clusters, which stood in for heterozygous stretches and were called as autozygous — its
/// heterozygous calls inside the owner's heterozygous blocks fell from 16,485 to 14,753.
const SHORTEST_CLUSTER_BP: f64 = 100.0;
const LONGEST_CLUSTER_BP: f64 = 5e3;
const SHORTEST_CLUSTER_GAP_BP: f64 = 5e5;

/// **The fit stops when an iteration raises the log-likelihood by less than this**, in natural-log
/// units, or after [`MOST_ITERATIONS`] (spec §3.4).
const CONVERGED_GAIN: f64 = 0.01;
const MOST_ITERATIONS: usize = 60;

/// **The starting points** (spec §3.4): the autozygous share of the genome, crossed with how long
/// one autozygous segment plus one non-autozygous segment is, in bases. Every start puts clusters
/// of 2 kb a megabase apart.
const STARTING_AUTOZYGOUS_SHARES: [f64; 3] = [0.1, 0.5, 0.9];
const STARTING_CYCLE_LENGTHS_BP: [f64; 2] = [3e5, 3e6];
const STARTING_CLUSTER_BP: f64 = 2e3;
const STARTING_CLUSTER_GAP_BP: f64 = 1e6;

/// **The longest gap a site's weight in the realised share stands for**, in bases. Region-restricted
/// runs leave megabases between sites at each region's edge, and an uncapped weight let those
/// edge sites decide the share (measured: 0.52 on a tomato2 sample whose sites were 91 % above
/// 0.9). Ten times the typical gap between sites at one variant a kilobase.
const LARGEST_WEIGHTED_GAP_BP: f64 = 10_000.0;

/// The three states, as indices into every three-entry array here.
const AUTOZYGOUS: usize = 0;
const NON_AUTOZYGOUS: usize = 1;
const CLUSTER: usize = 2;
const STATES: usize = 3;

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

/// **Whether the model holds the heterozygous-cluster state** (spec §3.3). Shipped with it;
/// `Absent` leaves it out, for measuring what it does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Clusters {
    /// Short heterozygous clusters inside autozygous genome, called as autozygous.
    Modelled,
    /// No cluster state: the chain moves only between autozygous and non-autozygous genome.
    Absent,
}

/// **One sample's fitted model** (spec §3.4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AutozygosityFit {
    /// How long, on average, an autozygous segment lasts, in bases.
    pub autozygous_segment_bp: f64,
    /// How long a non-autozygous segment lasts, in bases.
    pub non_autozygous_segment_bp: f64,
    /// How long a heterozygous cluster lasts, in bases.
    pub cluster_bp: f64,
    /// How far apart clusters start inside autozygous genome, in bases.
    pub cluster_gap_bp: f64,
    /// **The probability that a site shows a heterozygote whatever the state** — misplaced reads,
    /// collapsed paralogs, errors — fitted per sample, in the autozygous and non-autozygous states
    /// alike (spec §3.2).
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
    /// **The chain's long-run autozygous share**, clusters included: the fraction of an endless
    /// genome from this chain that would lie in autozygous segments.
    #[must_use]
    pub fn long_run_autozygous_share(&self) -> f64 {
        self.autozygous_segment_bp / (self.autozygous_segment_bp + self.non_autozygous_segment_bp)
    }

    /// The coefficient the genotype prior uses where the autozygous genome — the autozygous state
    /// and its clusters — has probability `autozygous_probability`.
    #[must_use]
    pub fn coefficient_at(&self, autozygous_probability: f64) -> f64 {
        autozygous_probability * AUTOZYGOUS_COEFFICIENT
    }
}

/// **The fit, and at every site the probability of autozygous genome given every other site.**
#[derive(Debug, Clone, PartialEq)]
pub struct SampleAutozygosity {
    /// The fitted model.
    pub fit: AutozygosityFit,
    /// Per chromosome, in the order the sites were handed in: each site's probability of the
    /// autozygous state or a cluster inside it, given every site but itself (spec §3.4).
    pub leave_one_out_autozygous_probability: Vec<Vec<f64>>,
    /// **Each starting point's climb**: per start, per iteration, the log-likelihood and the
    /// parameters it was computed at. For diagnosis only.
    pub start_traces: Vec<Vec<IterationTrace>>,
    /// **The share of the sample's sites in autozygous genome** (clusters included), each site
    /// weighted by the gaps either side of it, each half-gap capped at
    /// [`LARGEST_WEIGHTED_GAP_BP`]: the realised autozygous fraction of the stretch the sites
    /// span.
    pub realised_autozygous_share: f64,
    /// The share of the sample's sites in a heterozygous cluster, weighted the same way.
    pub realised_cluster_share: f64,
    /// **The fitted model's log-likelihood over every site** (not only the sites a thinned fit
    /// read), natural log: what the comparison with the single-value model reads.
    pub log_likelihood_over_all_sites: f64,
    /// **Reliability: the share of sites whose state is decided** — leave-one-out probability of
    /// autozygous genome at most 0.1 or at least 0.9.
    pub decided_share: f64,
    /// **Reliability: the expected moves between autozygous and non-autozygous genome per
    /// megabase** of the stretch the sites span, from the posteriors, across gaps of at most
    /// [`LONGEST_COUNTED_GAP_BP`].
    pub expected_switches_per_mb: f64,
    /// **Reliability: sites per megabase** of the stretch the sites span (gaps capped at
    /// [`LARGEST_WEIGHTED_GAP_BP`] each side).
    pub sites_per_mb: f64,
}

/// One iteration of one start: the log-likelihood and the parameters it was computed at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IterationTrace {
    pub log_likelihood: f64,
    pub autozygous_segment_bp: f64,
    pub non_autozygous_segment_bp: f64,
    pub cluster_bp: f64,
    pub cluster_gap_bp: f64,
    pub false_heterozygote_rate: f64,
}

/// What every site contributes to the emissions, precomputed once: under the cohort-frequency
/// source an emission before the false heterozygote is `base + coefficient · slope`, because the
/// genotype prior is linear in the coefficient.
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

/// The states' emissions at one site (spec §3.2): each state's genotype prior, the false
/// heterozygote mixed in.
fn emissions_at(
    parameters: &ModelParameters,
    site_terms: &SiteTerms,
    likelihoods: [f64; 3],
) -> [f64; STATES] {
    let rate = parameters.false_heterozygote_rate;
    genotype_prior_emissions(parameters, site_terms, likelihoods)
        .map(|emission| (1.0 - rate) * emission + rate * likelihoods[1])
}

/// The three states' genotype priors' emissions at one site, before the false heterozygote is
/// mixed in: autozygous, non-autozygous, and the cluster's, which is the non-autozygous one at
/// `F = 0` — a cluster looks non-autozygous; only its length and what calling does with it differ.
fn genotype_prior_emissions(
    parameters: &ModelParameters,
    site_terms: &SiteTerms,
    likelihoods: [f64; 3],
) -> [f64; STATES] {
    match parameters.source {
        GenotypeFrequencySource::CohortFrequency => [
            site_terms.base + AUTOZYGOUS_COEFFICIENT * site_terms.slope,
            site_terms.base,
            site_terms.base,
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
                non_autozygous,
            ]
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct ModelParameters {
    /// Autozygous and non-autozygous segment lengths.
    segment_bp: [f64; 2],
    cluster_bp: f64,
    cluster_gap_bp: f64,
    false_heterozygote_rate: f64,
    own_genotype_frequencies: [f64; 3],
    source: GenotypeFrequencySource,
}

/// `1 − exp(−distance/length)`: the chance a process with that expected length ends across the gap.
fn ends_across(distance: f64, length: f64) -> f64 {
    -crate::float::exp_m1(-distance / length)
}

impl ModelParameters {
    /// Where a chromosome's chain starts: the long-run shares.
    fn long_run_share(&self) -> [f64; STATES] {
        let autozygous =
            self.segment_bp[AUTOZYGOUS] / (self.segment_bp[AUTOZYGOUS] + self.segment_bp[1]);
        let in_cluster = self.cluster_bp / (self.cluster_bp + self.cluster_gap_bp);
        [
            autozygous * (1.0 - in_cluster),
            1.0 - autozygous,
            autozygous * in_cluster,
        ]
    }

    /// `T[from][to]` across a gap of `distance` bases (spec §3.3). From the autozygous state the
    /// chain first asks whether the segment ends, and if not whether a cluster starts; a cluster
    /// returns to the autozygous state; nothing moves between a cluster and the non-autozygous
    /// state directly.
    fn transitions(&self, distance: f64) -> [[f64; STATES]; STATES] {
        let leave_autozygous = ends_across(distance, self.segment_bp[AUTOZYGOUS]);
        let leave_non_autozygous = ends_across(distance, self.segment_bp[NON_AUTOZYGOUS]);
        let start_cluster = ends_across(distance, self.cluster_gap_bp);
        let end_cluster = ends_across(distance, self.cluster_bp);
        [
            [
                (1.0 - leave_autozygous) * (1.0 - start_cluster),
                leave_autozygous,
                (1.0 - leave_autozygous) * start_cluster,
            ],
            [leave_non_autozygous, 1.0 - leave_non_autozygous, 0.0],
            [end_cluster, 0.0, 1.0 - end_cluster],
        ]
    }
}

/// Scratch for one chromosome's forward-backward pass, reused across iterations.
#[derive(Default)]
struct ForwardBackward {
    /// The state's probability at a site given the sites before it (before the site's emission).
    predicted: Vec<[f64; STATES]>,
    /// Given the sites up to and including it.
    filtered: Vec<[f64; STATES]>,
    /// The scaled probability of the sites after it, given the state at it.
    backward: Vec<[f64; STATES]>,
    /// Each site's emissions.
    emissions: Vec<[f64; STATES]>,
    /// The forward pass's normaliser at each site.
    scale: Vec<f64>,
}

/// One way out of a state, as the M-step for its expected length reads it: Σ over gaps of
/// P(stayed) · gap, and (gap, P(left)) for gaps where leaving has any weight.
#[derive(Default)]
struct ExitCounts {
    stay_distance: f64,
    leaves: Vec<(f64, f64)>,
}

/// The expected counts one iteration's M-step needs, summed over chromosomes.
#[derive(Default)]
struct ExpectedCounts {
    /// Autozygous → non-autozygous: the autozygous segment's length.
    autozygous_ends: ExitCounts,
    /// Non-autozygous → autozygous: the non-autozygous segment's length.
    non_autozygous_ends: ExitCounts,
    /// Autozygous → cluster: the gap between clusters.
    cluster_starts: ExitCounts,
    /// Cluster → autozygous: the cluster's length.
    cluster_ends: ExitCounts,
    /// (emission before the false heterozygote, L(0/1), weight) per site and state, for the
    /// false-heterozygote rate's update.
    false_heterozygote_sites: Vec<(f64, f64, f64)>,
    /// Expected genotype counts in the non-autozygous state, for the own-frequency update.
    non_autozygous_genotypes: [f64; 3],
}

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
    scratch.backward.resize(n, [1.0; STATES]);
    let mut log_likelihood = 0.0;
    let mut previous_filtered = [0.0; STATES];
    for (i, (terms, &likelihoods)) in site_terms.iter().zip(&sites.likelihoods).enumerate() {
        let predicted = if i == 0 {
            parameters.long_run_share()
        } else {
            let t = parameters.transitions((sites.positions[i] - sites.positions[i - 1]) as f64);
            let mut predicted = [0.0; STATES];
            for (from, &weight) in previous_filtered.iter().enumerate() {
                for to in 0..STATES {
                    predicted[to] += weight * t[from][to];
                }
            }
            predicted
        };
        let emission = emissions_at(parameters, terms, likelihoods);
        let mut joint = [0.0; STATES];
        for state in 0..STATES {
            joint[state] = predicted[state] * emission[state];
        }
        let scale = joint.iter().sum::<f64>().max(f64::MIN_POSITIVE);
        let filtered = joint.map(|value| value / scale);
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
        let mut backward = [0.0; STATES];
        for (from, row) in t.iter().enumerate() {
            for to in 0..STATES {
                backward[from] += row[to] * emission[to] * next[to];
            }
            backward[from] /= scale;
        }
        scratch.backward[i] = backward;
    }
    log_likelihood
}

/// The posterior at site `i`, normalised.
fn posterior_at(scratch: &ForwardBackward, i: usize) -> [f64; STATES] {
    let mut posterior = [0.0; STATES];
    for state in 0..STATES {
        posterior[state] = scratch.filtered[i][state] * scratch.backward[i][state];
    }
    let total: f64 = posterior.iter().sum();
    if total > 0.0 {
        posterior.map(|value| value / total)
    } else {
        [1.0 / STATES as f64; STATES]
    }
}

fn accumulate_expected_counts(
    parameters: &ModelParameters,
    sites: &ChromosomeSites,
    site_terms: &[SiteTerms],
    scratch: &ForwardBackward,
    counts: &mut ExpectedCounts,
) {
    for (i, (terms, &likelihoods)) in site_terms.iter().zip(&sites.likelihoods).enumerate() {
        let posterior = posterior_at(scratch, i);
        let before_mixing = genotype_prior_emissions(parameters, terms, likelihoods);
        for state in 0..STATES {
            counts.false_heterozygote_sites.push((
                before_mixing[state],
                likelihoods[1],
                posterior[state],
            ));
        }
        if parameters.source == GenotypeFrequencySource::OwnGenotypeFrequencies {
            let pi = parameters.own_genotype_frequencies;
            let joint = [
                likelihoods[0] * pi[0],
                likelihoods[1] * pi[1],
                likelihoods[2] * pi[2],
            ];
            let sum: f64 = joint.iter().sum();
            if sum > 0.0 {
                for (count, share) in counts.non_autozygous_genotypes.iter_mut().zip(joint) {
                    *count += posterior[NON_AUTOZYGOUS] * share / sum;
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
        let moved =
            |from: usize, to: usize| before[from] * t[from][to] * emission[to] * after[to] / scale;
        let record = |exit: &mut ExitCounts, stayed: f64, left: f64| {
            exit.stay_distance += stayed * distance;
            if left > 1e-12 {
                exit.leaves.push((distance, left));
            }
        };
        let (az_az, az_naz, az_c) = (
            moved(AUTOZYGOUS, AUTOZYGOUS),
            moved(AUTOZYGOUS, NON_AUTOZYGOUS),
            moved(AUTOZYGOUS, CLUSTER),
        );
        // Not leaving the autozygous segment includes starting a cluster inside it.
        record(&mut counts.autozygous_ends, az_az + az_c, az_naz);
        record(&mut counts.cluster_starts, az_az, az_c);
        record(
            &mut counts.non_autozygous_ends,
            moved(NON_AUTOZYGOUS, NON_AUTOZYGOUS),
            moved(NON_AUTOZYGOUS, AUTOZYGOUS),
        );
        record(
            &mut counts.cluster_ends,
            moved(CLUSTER, CLUSTER),
            moved(CLUSTER, AUTOZYGOUS),
        );
    }
}

/// **The expected length that maximises the expected transition log-probability** for one way
/// out of a state: `−stay_distance/ℓ + Σ leave · ln(1 − exp(−gap/ℓ))`, over `[shortest, longest]`,
/// by bisection on its derivative in `ln ℓ`, which falls monotonically.
fn best_length(exit: &ExitCounts, shortest: f64, longest: f64) -> f64 {
    let derivative_at = |length: f64| {
        // d/d(ln ℓ) of the objective.
        let mut value = exit.stay_distance / length;
        for &(gap, leave) in &exit.leaves {
            let x = gap / length;
            // d/d(ln ℓ) ln(1 − e^{−x}) = −x e^{−x} / (1 − e^{−x}) = −x / (e^{x} − 1)
            value -= leave * x / crate::float::exp_m1(x).max(f64::MIN_POSITIVE);
        }
        value
    };
    let (mut low, mut high) = (crate::float::ln(shortest), crate::float::ln(longest));
    if derivative_at(crate::float::exp(low)) <= 0.0 {
        return shortest;
    }
    if derivative_at(crate::float::exp(high)) >= 0.0 {
        return longest;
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

/// The point in `[low, high]` where a decreasing `derivative` crosses zero, or the end it never
/// crosses towards.
fn bisect_decreasing(derivative: impl Fn(f64) -> f64, low: f64, high: f64) -> f64 {
    let (mut low, mut high) = (low, high);
    if derivative(low) <= 0.0 {
        return low;
    }
    if derivative(high) >= 0.0 {
        return high;
    }
    for _ in 0..40 {
        let middle = 0.5 * (low + high);
        if derivative(middle) > 0.0 {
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

/// **The rate `r` that maximises `Σ w · ln((1 − r) E + r · L(0/1))`** over `[low, high]` —
/// concave in `r`, so bisection on the derivative.
fn best_heterozygote_rate(sites: &[(f64, f64, f64)], (low, high): (f64, f64)) -> f64 {
    let derivative_at = |rate: f64| {
        sites
            .iter()
            .map(|&(emission, heterozygote, weight)| {
                weight * (heterozygote - emission)
                    / ((1.0 - rate) * emission + rate * heterozygote).max(f64::MIN_POSITIVE)
            })
            .sum::<f64>()
    };
    bisect_decreasing(derivative_at, low, high)
}

/// The smallest share any of the sample's own genotype frequencies may fall to, so that no
/// genotype becomes impossible.
const SMALLEST_OWN_GENOTYPE_FREQUENCY: f64 = 1e-4;

fn starting_own_genotype_frequencies(chromosomes: &[ChromosomeSites]) -> [f64; 3] {
    let mut counts = [1.0; 3];
    for chromosome in chromosomes {
        for l in &chromosome.likelihoods {
            let sum = l[0] + l[1] + l[2];
            for (count, &likelihood) in counts.iter_mut().zip(l) {
                *count += likelihood / sum;
            }
        }
    }
    let total: f64 = counts.iter().sum();
    counts.map(|count| count / total)
}

/// **The most sites a sample's parameters are fitted on** (spec §4.4). The fit runs six starts of up
/// to 60 forward-backward passes each; on a genome of millions of sites a sample that would be the
/// whole step's cost. Above this count the parameters — a handful of lengths, rates and one
/// coefficient, each an average over the genome — are fitted on every k-th site, and one more pass
/// over all sites gives each site its probability. No input measured in
/// `windowed_inbreeding_2026-12-06.md` reaches it (the largest, tomato2, has about 258,000 sites
/// a sample).
const MOST_SITES_TO_FIT: usize = 300_000;

/// One chromosome's every `stride`-th site, from the first.
fn every_kth_site(chromosome: &ChromosomeSites, stride: usize) -> ChromosomeSites {
    ChromosomeSites {
        contig: chromosome.contig,
        positions: chromosome
            .positions
            .iter()
            .copied()
            .step_by(stride)
            .collect(),
        frequencies: chromosome
            .frequencies
            .iter()
            .copied()
            .step_by(stride)
            .collect(),
        likelihoods: chromosome
            .likelihoods
            .iter()
            .copied()
            .step_by(stride)
            .collect(),
    }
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
    clusters: Clusters,
) -> SampleAutozygosity {
    let terms_of = |chromosomes: &[ChromosomeSites]| -> Vec<Vec<SiteTerms>> {
        chromosomes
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
            .collect()
    };
    let site_terms = terms_of(chromosomes);
    // **The parameters are fitted on at most `MOST_SITES_TO_FIT` sites** (every k-th), and every
    // site's probability then comes from one pass over all of them.
    let total_sites: usize = chromosomes.iter().map(ChromosomeSites::len).sum();
    let thinned: Vec<ChromosomeSites>;
    let (fit_chromosomes, fit_terms_owned);
    if total_sites > MOST_SITES_TO_FIT {
        let stride = total_sites.div_ceil(MOST_SITES_TO_FIT);
        thinned = chromosomes
            .iter()
            .map(|chromosome| every_kth_site(chromosome, stride))
            .collect();
        fit_terms_owned = Some(terms_of(&thinned));
        fit_chromosomes = thinned.as_slice();
    } else {
        fit_terms_owned = None;
        fit_chromosomes = chromosomes;
    }
    let fit_terms = fit_terms_owned.as_ref().unwrap_or(&site_terms);
    let own_start = starting_own_genotype_frequencies(chromosomes);
    let mut scratch = ForwardBackward::default();
    let mut results: Vec<(f64, ModelParameters, usize)> = Vec::new();
    let mut start_traces = Vec::new();
    for share in STARTING_AUTOZYGOUS_SHARES {
        for cycle in STARTING_CYCLE_LENGTHS_BP {
            let start = ModelParameters {
                segment_bp: [share * cycle, (1.0 - share) * cycle]
                    .map(|length| length.clamp(SHORTEST_SEGMENT_BP, LONGEST_SEGMENT_BP)),
                cluster_bp: STARTING_CLUSTER_BP,
                cluster_gap_bp: match clusters {
                    Clusters::Modelled => STARTING_CLUSTER_GAP_BP,
                    Clusters::Absent => f64::INFINITY,
                },
                false_heterozygote_rate: STARTING_FALSE_HETEROZYGOTE_RATE,
                own_genotype_frequencies: own_start,
                source,
            };
            let mut trace = Vec::new();
            results.push(fit_from(
                start,
                fit_chromosomes,
                fit_terms,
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
    let mut weighted = [0.0; STATES];
    let mut weight_total = 0.0;
    let mut log_likelihood_over_all_sites = 0.0;
    let mut decided_sites = 0usize;
    let mut expected_switches = 0.0;
    for (chromosome, terms) in chromosomes.iter().zip(&site_terms) {
        log_likelihood_over_all_sites +=
            forward_backward(&parameters, chromosome, terms, &mut scratch);
        let n = chromosome.len();
        let mut probabilities = Vec::with_capacity(n);
        for i in 0..n {
            if i > 0
                && chromosome.positions[i] - chromosome.positions[i - 1] <= LONGEST_COUNTED_GAP_BP
            {
                // The expected number of moves between autozygous genome (the autozygous state and
                // its clusters) and the non-autozygous state across this gap.
                let t = parameters
                    .transitions((chromosome.positions[i] - chromosome.positions[i - 1]) as f64);
                let before = scratch.filtered[i - 1];
                let emission = scratch.emissions[i];
                let after = scratch.backward[i];
                let scale = scratch.scale[i];
                let moved = |from: usize, to: usize| {
                    before[from] * t[from][to] * emission[to] * after[to] / scale
                };
                expected_switches += moved(AUTOZYGOUS, NON_AUTOZYGOUS)
                    + moved(NON_AUTOZYGOUS, AUTOZYGOUS)
                    + moved(CLUSTER, NON_AUTOZYGOUS)
                    + moved(NON_AUTOZYGOUS, CLUSTER);
            }
            let predicted = scratch.predicted[i];
            let after = scratch.backward[i];
            let mut unnormalised = [0.0; STATES];
            for state in 0..STATES {
                unnormalised[state] = predicted[state] * after[state];
            }
            let total: f64 = unnormalised.iter().sum();
            probabilities.push(if total > 0.0 {
                (unnormalised[AUTOZYGOUS] + unnormalised[CLUSTER]) / total
            } else {
                let share = parameters.long_run_share();
                share[AUTOZYGOUS] + share[CLUSTER]
            });
            let leave_one_out_probability = *probabilities.last().expect("pushed above");
            if leave_one_out_probability <= DECIDED_LOW || leave_one_out_probability >= DECIDED_HIGH
            {
                decided_sites += 1;
            }
            let posterior = posterior_at(&scratch, i);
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
            if weight > 0.0 {
                for state in 0..STATES {
                    weighted[state] += weight * posterior[state];
                }
                weight_total += weight;
            }
        }
        leave_one_out.push(probabilities);
    }
    let (realised_autozygous_share, realised_cluster_share) = if weight_total > 0.0 {
        (
            (weighted[AUTOZYGOUS] + weighted[CLUSTER]) / weight_total,
            weighted[CLUSTER] / weight_total,
        )
    } else {
        let share = parameters.long_run_share();
        (share[AUTOZYGOUS] + share[CLUSTER], share[CLUSTER])
    };
    SampleAutozygosity {
        fit: AutozygosityFit {
            autozygous_segment_bp: parameters.segment_bp[AUTOZYGOUS],
            non_autozygous_segment_bp: parameters.segment_bp[NON_AUTOZYGOUS],
            cluster_bp: parameters.cluster_bp,
            cluster_gap_bp: parameters.cluster_gap_bp,
            false_heterozygote_rate: parameters.false_heterozygote_rate,
            own_genotype_frequencies: parameters.own_genotype_frequencies,
            source,
            log_likelihood,
            second_best_log_likelihood,
            iterations,
        },
        leave_one_out_autozygous_probability: leave_one_out,
        start_traces,
        realised_autozygous_share,
        realised_cluster_share,
        log_likelihood_over_all_sites,
        decided_share: decided_sites as f64 / total_sites.max(1) as f64,
        expected_switches_per_mb: expected_switches / (weight_total / 1e6).max(1e-9),
        sites_per_mb: total_sites as f64 / (weight_total / 1e6).max(1e-9),
    }
}

/// **What the per-sample decision found** (spec §3.6).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SampleInbreeding {
    /// The segments do not explain the sample's sites clearly better than two independent copies
    /// everywhere: every region is called not inbred, coefficient 0.
    NotInbred,
    /// The sample is inbred somewhere and its segments can be trusted: calling uses them.
    Segments,
    /// The sample is inbred somewhere, and its segments cannot be trusted: the run stops before
    /// calling.
    Untrustworthy,
}

impl SampleInbreeding {
    /// The word the parameters file and the segments file write.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::NotInbred => "not_inbred",
            Self::Segments => "segments",
            Self::Untrustworthy => "untrustworthy",
        }
    }
}

/// **The least evidence of inbreeding, per site, that makes a sample inbred** (spec §3.6, first
/// step): [`evidence_of_inbreeding`] divided by the sites the model read must exceed this.
///
/// Per site, because what lifts a sample with no inbred region above zero grows with the genome:
/// in a structured cohort an outbred sample is pulled towards the inbred state inside every block
/// other samples carry, and the more genome, the more such blocks. Set from the simulation (12 Mb,
/// 1, 10 and 50 samples, 3x to 30x; report §12): the outbred samples reach at most 0.013 a site
/// (10 samples at 30x, where two outbred samples sit among eight that carry blocks), the hybrids
/// with the least autozygous genome (true F 0.12) at least 0.034, and the inbred lines 0.28 to
/// 0.68.
pub const LEAST_EVIDENCE_OF_INBREEDING_PER_SITE: f64 = 0.02;

/// **The most expected switches per megabase a trusted sample's segments may have** (spec §3.6,
/// second step). Five a megabase is segments of 200 kb on average, against the hundreds of
/// kilobases to megabases that autozygous segments last in the plants this is for. In the
/// simulation the inbred samples reach at most 4.2 (a hybrid, 10 samples at 30x).
pub const MOST_SWITCHES_PER_MB: f64 = 5.0;

/// **The smallest share of decided sites a trusted sample's segments may have** (spec §3.6, second
/// step): sites whose leave-one-out probability of autozygous genome is at most 0.1 or at least
/// 0.9. In the simulation the inbred samples reach at least 0.79 (a hybrid, 10 samples at 30x), and
/// under 0.85 decided their states are right at 83 sites in 100 (report §3.4).
pub const LEAST_DECIDED_SHARE: f64 = 0.75;

/// **What the per-sample decision reads**, all from the sample's own fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DecisionMeasures {
    /// [`evidence_of_inbreeding`].
    pub evidence_of_inbreeding: f64,
    /// The sites the model read.
    pub sites: usize,
    /// [`SampleAutozygosity::expected_switches_per_mb`].
    pub expected_switches_per_mb: f64,
    /// [`SampleAutozygosity::decided_share`].
    pub decided_share: f64,
    /// Where the non-inbred state's genotype frequencies came from.
    pub source: GenotypeFrequencySource,
}

/// **The per-sample decision** (spec §3.6): first whether the sample is inbred anywhere, then, if
/// it is, whether its segments can be trusted.
///
/// **Without a cohort the first step always answers not inbred.** The model then reads the
/// sample's own genotype frequencies, the same along the whole genome, and any stretch where the
/// sample's variant sites are homozygous looks inbred against them — including the stretches where
/// both copies carry the population's common haplotype, which allele frequencies would expect.
/// Measured on HG002 (chromosome 20 alone, 10x and 30x): 0.19 a site of evidence, inside the range
/// of the simulated inbred lines, with no inbreeding to find (report §12).
#[must_use]
pub fn judge_sample(measures: &DecisionMeasures) -> SampleInbreeding {
    let per_site = measures.evidence_of_inbreeding / measures.sites.max(1) as f64;
    if measures.source == GenotypeFrequencySource::OwnGenotypeFrequencies
        || per_site <= LEAST_EVIDENCE_OF_INBREEDING_PER_SITE
    {
        SampleInbreeding::NotInbred
    } else if measures.expected_switches_per_mb <= MOST_SWITCHES_PER_MB
        && measures.decided_share >= LEAST_DECIDED_SHARE
    {
        SampleInbreeding::Segments
    } else {
        SampleInbreeding::Untrustworthy
    }
}

/// **Switches are counted only across gaps of at most this many bases.** Across a longer gap — the
/// megabases between a region-restricted run's regions — the chain forgets its state and a switch
/// is nearly free, which measures the gap and not the genome: on tomato1 (80 regions of 100 kb) it
/// lifted one sample to 35 switches a megabase.
const LONGEST_COUNTED_GAP_BP: u64 = 100_000;

/// **A site's state is decided** when its leave-one-out probability of autozygous genome is at or
/// below this, or at or above [`DECIDED_HIGH`].
const DECIDED_LOW: f64 = 0.1;
const DECIDED_HIGH: f64 = 0.9;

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
            cluster_bp: parameters.cluster_bp,
            cluster_gap_bp: parameters.cluster_gap_bp,
            false_heterozygote_rate: parameters.false_heterozygote_rate,
        });
        if log_likelihood > best.0 {
            best = (log_likelihood, parameters, iteration);
        }
        if log_likelihood - previous < CONVERGED_GAIN {
            break;
        }
        previous = log_likelihood;
        parameters.segment_bp[AUTOZYGOUS] = best_length(
            &counts.autozygous_ends,
            SHORTEST_SEGMENT_BP,
            LONGEST_SEGMENT_BP,
        );
        parameters.segment_bp[NON_AUTOZYGOUS] = best_length(
            &counts.non_autozygous_ends,
            SHORTEST_SEGMENT_BP,
            LONGEST_SEGMENT_BP,
        );
        // An infinite gap is the cluster state left out (`Clusters::Absent`): no cluster ever starts.
        if parameters.cluster_gap_bp.is_finite() {
            parameters.cluster_gap_bp = best_length(
                &counts.cluster_starts,
                SHORTEST_CLUSTER_GAP_BP,
                LONGEST_SEGMENT_BP,
            );
            parameters.cluster_bp = best_length(
                &counts.cluster_ends,
                SHORTEST_CLUSTER_BP,
                LONGEST_CLUSTER_BP,
            );
        }
        parameters.false_heterozygote_rate = best_heterozygote_rate(
            &counts.false_heterozygote_sites,
            (0.0, LARGEST_FALSE_HETEROZYGOTE_RATE),
        );
        if parameters.source == GenotypeFrequencySource::OwnGenotypeFrequencies {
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
    best
}

/// **The same emissions with the transitions removed** (spec §3.6): every site autozygous with
/// probability `π` and non-autozygous otherwise, independently. Fitted only to measure how much the
/// segments explain beyond one value for the whole sample — one of the reliability measures.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SingleValueFit {
    /// `π`, the share of the sample's sites that are autozygous.
    pub autozygous_share: f64,
    /// The false-heterozygote rate.
    pub false_heterozygote_rate: f64,
    /// The log-likelihood over every site, natural log.
    pub log_likelihood: f64,
}

impl SingleValueFit {
    /// The coefficient this fit offers calling at every site.
    #[must_use]
    pub fn coefficient(&self) -> f64 {
        self.autozygous_share * AUTOZYGOUS_COEFFICIENT
    }
}

/// The single-value fit stops when an iteration gains less than [`CONVERGED_GAIN`], or after this
/// many iterations.
const MOST_SINGLE_VALUE_ITERATIONS: usize = 200;

/// **Fit the single-value model** by expectation-maximisation from three starting shares.
#[must_use]
pub fn fit_single_value(
    chromosomes: &[ChromosomeSites],
    source: GenotypeFrequencySource,
) -> SingleValueFit {
    let mut sites: Vec<(SiteTerms, [f64; 3])> = Vec::new();
    for chromosome in chromosomes {
        for (&frequency, &likelihoods) in chromosome.frequencies.iter().zip(&chromosome.likelihoods)
        {
            let terms = match source {
                GenotypeFrequencySource::CohortFrequency => {
                    cohort_site_terms(frequency, likelihoods)
                }
                GenotypeFrequencySource::OwnGenotypeFrequencies => SiteTerms {
                    base: 0.0,
                    slope: 0.0,
                },
            };
            sites.push((terms, likelihoods));
        }
    }
    let own_start = starting_own_genotype_frequencies(chromosomes);
    let mut best: Option<(f64, ModelParameters, f64)> = None;
    for start_share in [0.05, 0.5, 0.95] {
        let mut parameters = ModelParameters {
            segment_bp: [1.0, 1.0],
            cluster_bp: 1.0,
            cluster_gap_bp: 1.0,
            false_heterozygote_rate: STARTING_FALSE_HETEROZYGOTE_RATE,
            own_genotype_frequencies: own_start,
            source,
        };
        let mut share: f64 = start_share;
        let mut previous = f64::NEG_INFINITY;
        let mut kept = (f64::NEG_INFINITY, parameters, share);
        for _ in 0..MOST_SINGLE_VALUE_ITERATIONS {
            let mut log_likelihood = 0.0;
            let mut share_sum = 0.0;
            let mut rate_sites = Vec::with_capacity(2 * sites.len());
            let mut genotypes = [0.0; 3];
            for (terms, likelihoods) in &sites {
                let before = genotype_prior_emissions(&parameters, terms, *likelihoods);
                let e = emissions_at(&parameters, terms, *likelihoods);
                let joint_az = share * e[AUTOZYGOUS];
                let joint_naz = (1.0 - share) * e[NON_AUTOZYGOUS];
                let total = (joint_az + joint_naz).max(f64::MIN_POSITIVE);
                log_likelihood += crate::float::ln(total);
                let w = joint_az / total;
                share_sum += w;
                rate_sites.push((before[AUTOZYGOUS], likelihoods[1], w));
                rate_sites.push((before[NON_AUTOZYGOUS], likelihoods[1], 1.0 - w));
                if source == GenotypeFrequencySource::OwnGenotypeFrequencies {
                    let pi = parameters.own_genotype_frequencies;
                    let joint = [
                        likelihoods[0] * pi[0],
                        likelihoods[1] * pi[1],
                        likelihoods[2] * pi[2],
                    ];
                    let sum: f64 = joint.iter().sum();
                    if sum > 0.0 {
                        for (count, part) in genotypes.iter_mut().zip(joint) {
                            *count += (1.0 - w) * part / sum;
                        }
                    }
                }
            }
            if log_likelihood > kept.0 {
                kept = (log_likelihood, parameters, share);
            }
            if log_likelihood - previous < CONVERGED_GAIN {
                break;
            }
            previous = log_likelihood;
            share = (share_sum / sites.len().max(1) as f64).clamp(1e-6, 1.0 - 1e-6);
            parameters.false_heterozygote_rate =
                best_heterozygote_rate(&rate_sites, (0.0, LARGEST_FALSE_HETEROZYGOTE_RATE));
            if source == GenotypeFrequencySource::OwnGenotypeFrequencies {
                let total: f64 = genotypes.iter().sum();
                if total > 0.0 {
                    let pi = genotypes.map(|c| (c / total).max(SMALLEST_OWN_GENOTYPE_FREQUENCY));
                    let sum: f64 = pi.iter().sum();
                    parameters.own_genotype_frequencies = pi.map(|p| p / sum);
                }
            }
        }
        if best.as_ref().is_none_or(|b| kept.0 > b.0) {
            best = Some(kept);
        }
    }
    let (log_likelihood, parameters, share) = best.expect("three starts ran");
    SingleValueFit {
        autozygous_share: share,
        false_heterozygote_rate: parameters.false_heterozygote_rate,
        log_likelihood,
    }
}

/// **The model in which no region of the sample is inbred**: every site non-autozygous, the
/// false-heterozygote rate (and, under the sample's own genotype frequencies, those frequencies)
/// fitted as in the segment model. It is what the first step of the per-sample decision compares
/// the segment model against (spec §3.6).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NotInbredFit {
    /// The log-likelihood over every site, natural log.
    pub log_likelihood: f64,
    /// The false-heterozygote rate.
    pub false_heterozygote_rate: f64,
    /// How many free parameters it fitted: the rate, plus two genotype frequencies under
    /// [`GenotypeFrequencySource::OwnGenotypeFrequencies`].
    pub parameters: usize,
}

/// **Fit the model in which no region is inbred**, by expectation-maximisation.
#[must_use]
pub fn fit_not_inbred(
    chromosomes: &[ChromosomeSites],
    source: GenotypeFrequencySource,
) -> NotInbredFit {
    let sites: Vec<(SiteTerms, [f64; 3])> = chromosomes
        .iter()
        .flat_map(|chromosome| chromosome.frequencies.iter().zip(&chromosome.likelihoods))
        .map(|(&frequency, &likelihoods)| {
            let terms = match source {
                GenotypeFrequencySource::CohortFrequency => {
                    cohort_site_terms(frequency, likelihoods)
                }
                GenotypeFrequencySource::OwnGenotypeFrequencies => SiteTerms {
                    base: 0.0,
                    slope: 0.0,
                },
            };
            (terms, likelihoods)
        })
        .collect();
    let mut parameters = ModelParameters {
        segment_bp: [1.0, 1.0],
        cluster_bp: 1.0,
        cluster_gap_bp: f64::INFINITY,
        false_heterozygote_rate: STARTING_FALSE_HETEROZYGOTE_RATE,
        own_genotype_frequencies: starting_own_genotype_frequencies(chromosomes),
        source,
    };
    let mut previous = f64::NEG_INFINITY;
    let mut kept = (f64::NEG_INFINITY, parameters);
    for _ in 0..MOST_SINGLE_VALUE_ITERATIONS {
        let mut log_likelihood = 0.0;
        let mut rate_sites = Vec::with_capacity(sites.len());
        let mut genotypes = [0.0; 3];
        for (terms, likelihoods) in &sites {
            let before = genotype_prior_emissions(&parameters, terms, *likelihoods)[NON_AUTOZYGOUS];
            let rate = parameters.false_heterozygote_rate;
            let total = ((1.0 - rate) * before + rate * likelihoods[1]).max(f64::MIN_POSITIVE);
            log_likelihood += crate::float::ln(total);
            rate_sites.push((before, likelihoods[1], 1.0));
            if source == GenotypeFrequencySource::OwnGenotypeFrequencies && before > 0.0 {
                let pi = parameters.own_genotype_frequencies;
                let weight = (1.0 - rate) * before / total;
                for genotype in 0..3 {
                    genotypes[genotype] += weight * likelihoods[genotype] * pi[genotype] / before;
                }
            }
        }
        if log_likelihood > kept.0 {
            kept = (log_likelihood, parameters);
        }
        if log_likelihood - previous < CONVERGED_GAIN {
            break;
        }
        previous = log_likelihood;
        parameters.false_heterozygote_rate =
            best_heterozygote_rate(&rate_sites, (0.0, LARGEST_FALSE_HETEROZYGOTE_RATE));
        if source == GenotypeFrequencySource::OwnGenotypeFrequencies {
            let total: f64 = genotypes.iter().sum();
            if total > 0.0 {
                let pi = genotypes.map(|c| (c / total).max(SMALLEST_OWN_GENOTYPE_FREQUENCY));
                let sum: f64 = pi.iter().sum();
                parameters.own_genotype_frequencies = pi.map(|p| p / sum);
            }
        }
    }
    NotInbredFit {
        log_likelihood: kept.0,
        false_heterozygote_rate: kept.1.false_heterozygote_rate,
        parameters: match source {
            GenotypeFrequencySource::CohortFrequency => 1,
            GenotypeFrequencySource::OwnGenotypeFrequencies => 3,
        },
    }
}

/// **How many free parameters the segment model fits**: the two segment lengths, the cluster's
/// length and spacing where it is modelled, the false-heterozygote rate, and two genotype
/// frequencies under [`GenotypeFrequencySource::OwnGenotypeFrequencies`].
#[must_use]
pub fn segment_model_parameters(clusters: Clusters, source: GenotypeFrequencySource) -> usize {
    let lengths = match clusters {
        Clusters::Modelled => 4,
        Clusters::Absent => 2,
    };
    let frequencies = match source {
        GenotypeFrequencySource::CohortFrequency => 0,
        GenotypeFrequencySource::OwnGenotypeFrequencies => 2,
    };
    lengths + 1 + frequencies
}

/// **The evidence that a sample is inbred anywhere** (spec §3.6, first step): the Bayesian
/// information criterion's difference between the model with no inbred region and the segment
/// model, `2·(ℓ_segments − ℓ_not_inbred) − (k_segments − k_not_inbred)·ln(sites)`. Positive
/// where the segments explain the sample's sites better than two independent copies everywhere,
/// after paying for their extra parameters.
#[must_use]
pub fn evidence_of_inbreeding(
    segment_log_likelihood: f64,
    segment_parameters: usize,
    not_inbred: &NotInbredFit,
    sites: usize,
) -> f64 {
    let extra = segment_parameters.saturating_sub(not_inbred.parameters) as f64;
    2.0 * (segment_log_likelihood - not_inbred.log_likelihood)
        - extra * crate::float::ln(sites.max(1) as f64)
}

/// **The alternative allele's frequency with one sample left out, held inside the open interval**
/// (spec §3.2): `(2N·p − E) / (2N − 2)`, where `E` is the sample's expected count of the
/// alternative allele under `p` and random mating, clamped to `[1/(4N), 1 − 1/(4N)]`.
#[must_use]
pub fn frequency_without_sample(frequency: f64, samples_scored: f64, likelihoods: [f64; 3]) -> f64 {
    let floor = 1.0 / (4.0 * samples_scored.max(1.0));
    frequency_without_sample_unbounded(frequency, samples_scored, likelihoods)
        .clamp(floor, 1.0 - floor)
}

/// **[`frequency_without_sample`] without its `1/(4N)` margin**, only held in `[0, 1]`: what the
/// misplacement fit's settled sites read (`read_stray.md` §3.3). The margin keeps the windowed
/// inbreeding's emissions off 0 and 1; it also caps the frequency at `1 − 1/(4N)`, which below
/// 250 samples keeps every prior under the settled bar of 0.999, so the settled route found no
/// site in any smaller cohort (found 2026-12-16 on the structured simulation, 48 samples).
#[must_use]
pub fn frequency_without_sample_unbounded(
    frequency: f64,
    samples_scored: f64,
    likelihoods: [f64; 3],
) -> f64 {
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
    without.clamp(0.0, 1.0)
}

/// **The alternative allele's frequency for one sample from its genetic groups, the sample left
/// out** — the windowed inbreeding's emission frequency under `PVC_AUTOZYGOSITY_FREQUENCIES=groups`,
/// built as calling's group cohort term builds a sample's prior
/// ([`group_cohort`](crate::calling::genotype_prior::group_cohort)):
///
/// ```text
/// E          the sample's expected alternative copies, at random mating, under its groups'
///            frequency Σ_g Q_g·C_g / Σ_g Q_g·N_g
/// n          Σ_g Q_g · (N_g − 2·Q_g)                 chromosomes of the others, through its groups
/// f_groups   Σ_g Q_g · (C_g − Q_g·E) / n
/// f          w·f_groups + (1 − w)·f_pooled,  w = n / (n + POOLED_PULL_CHROMOSOMES)
/// ```
///
/// where `Q_g` is the sample's share in group `g`, and `C_g` and `N_g` the group's expected
/// alternative copies and chromosomes as the first pass's loop left them. `f_pooled` is
/// [`frequency_without_sample`]'s cohort frequency without the sample, and the result is held in
/// the same interval. **Where the sample's groups hold no other chromosome**, `n` is 0 and the
/// pooled frequency is returned.
///
/// # Panics
///
/// When `shares` and `group_copies` are not one entry a group.
#[must_use]
pub fn frequency_without_sample_from_groups(
    pooled_frequency: f64,
    samples_scored: f64,
    group_copies: &[[f64; 2]],
    shares: &[f64],
    likelihoods: [f64; 3],
) -> f64 {
    from_groups_with_or_without_margin(
        pooled_frequency,
        samples_scored,
        group_copies,
        shares,
        likelihoods,
        true,
    )
}

/// **[`frequency_without_sample_from_groups`] without its `1/(4N)` margin**, only held in
/// `[0, 1]`, for the settled sites as [`frequency_without_sample_unbounded`] is.
///
/// # Panics
///
/// When `shares` and `group_copies` are not one entry a group.
#[must_use]
pub fn frequency_without_sample_from_groups_unbounded(
    pooled_frequency: f64,
    samples_scored: f64,
    group_copies: &[[f64; 2]],
    shares: &[f64],
    likelihoods: [f64; 3],
) -> f64 {
    from_groups_with_or_without_margin(
        pooled_frequency,
        samples_scored,
        group_copies,
        shares,
        likelihoods,
        false,
    )
}

/// The two above: `margin` keeps the pooled part and the result inside `[1/(4N), 1 − 1/(4N)]`,
/// exactly as before the unbounded form existed.
fn from_groups_with_or_without_margin(
    pooled_frequency: f64,
    samples_scored: f64,
    group_copies: &[[f64; 2]],
    shares: &[f64],
    likelihoods: [f64; 3],
    margin: bool,
) -> f64 {
    assert_eq!(
        group_copies.len(),
        shares.len(),
        "one share and one group's copies a group"
    );
    let pooled = if margin {
        frequency_without_sample(pooled_frequency, samples_scored, likelihoods)
    } else {
        frequency_without_sample_unbounded(pooled_frequency, samples_scored, likelihoods)
    };
    let (mut copies, mut chromosomes) = (0.0, 0.0);
    for (&[group_copies, group_chromosomes], &share) in group_copies.iter().zip(shares) {
        copies += share * group_copies;
        chromosomes += share * group_chromosomes;
    }
    if chromosomes <= 0.0 {
        return pooled;
    }
    let p = (copies / chromosomes).clamp(0.0, 1.0);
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
    let (mut others_copies, mut others) = (0.0, 0.0);
    for (&[group_copies, group_chromosomes], &share) in group_copies.iter().zip(shares) {
        others_copies += share * (group_copies - share * expected_alternative);
        others += share * (group_chromosomes - 2.0 * share);
    }
    if others <= 0.0 {
        return pooled;
    }
    let from_groups = (others_copies / others).clamp(0.0, 1.0);
    let pull = crate::calling::genotype_prior::group_cohort::POOLED_PULL_CHROMOSOMES;
    let weight = others / (others + pull);
    let floor = if margin {
        1.0 / (4.0 * samples_scored.max(1.0))
    } else {
        0.0
    };
    (weight * from_groups + (1.0 - weight) * pooled).clamp(floor, 1.0 - floor)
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
                Clusters::Modelled,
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
            Clusters::Modelled,
        );
        let above_half = result.leave_one_out_autozygous_probability[0]
            .iter()
            .filter(|&&p| p > 0.5)
            .count();
        assert!(above_half < 40, "{above_half}");
        assert!(result.realised_autozygous_share < 0.02);
    }

    /// **One sample, no cohort frequency**: the sample's own genotype frequencies still place the
    /// block.
    #[test]
    fn one_sample_places_the_block_from_its_own_genotype_frequencies() {
        let (chromosome, truth) = simulated(4_000, 1_000, (1_500_000, 2_000_000), 10, 3);
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::OwnGenotypeFrequencies,
            Clusters::Modelled,
        );
        let agree = agreement(&result.leave_one_out_autozygous_probability[0], &truth);
        assert!(agree > 0.95, "{agree}");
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
            Clusters::Modelled,
        );
        assert!(result.leave_one_out_autozygous_probability[0][middle] > 0.9);
    }

    /// **A short cluster of confident heterozygotes inside autozygous genome stays autozygous.**
    /// Three clusters of six adjacent sites, each read as a heterozygote by 30 reads, in a
    /// 4 Mb autozygous stretch: the cluster state takes them, and the probability of autozygous
    /// genome — what calling reads — stays above 0.9 at every site, the clusters' included.
    #[test]
    fn a_short_heterozygous_cluster_inside_autozygous_genome_stays_autozygous() {
        let (mut chromosome, _) = simulated(4_000, 1_000, (u64::MAX, u64::MAX), 10, 21);
        for start in [800, 2_000, 3_200] {
            for site in start..start + 6 {
                chromosome.frequencies[site] = 0.3;
                chromosome.likelihoods[site] = [1e-20, 1.0, 1e-20];
            }
        }
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
            Clusters::Modelled,
        );
        let lowest = result.leave_one_out_autozygous_probability[0]
            .iter()
            .copied()
            .fold(1.0, f64::min);
        assert!(lowest > 0.9, "{lowest} {:?}", result.fit);
        assert!(result.realised_cluster_share > 0.0);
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
            Clusters::Modelled,
        );
        let share = result.fit.long_run_autozygous_share();
        let probabilities = &result.leave_one_out_autozygous_probability[0];
        for probability in probabilities {
            assert!((probability - share).abs() < 0.05, "{probability} {share}");
            assert!((probability - probabilities[250]).abs() < 0.05);
        }
    }

    /// **The two steps in order**: no evidence of inbreeding is not inbred whatever the segments
    /// look like; evidence with untrustworthy segments stops the run.
    #[test]
    fn a_sample_is_judged_inbred_first_and_trustworthy_second() {
        let measures = |evidence: f64, switches: f64, decided: f64| DecisionMeasures {
            evidence_of_inbreeding: evidence,
            sites: 1_000,
            expected_switches_per_mb: switches,
            decided_share: decided,
            source: GenotypeFrequencySource::CohortFrequency,
        };
        let inbred = 1_000.0 * LEAST_EVIDENCE_OF_INBREEDING_PER_SITE + 1.0;
        let not_inbred = 1_000.0 * LEAST_EVIDENCE_OF_INBREEDING_PER_SITE;
        assert_eq!(
            judge_sample(&measures(not_inbred, 50.0, 0.0)),
            SampleInbreeding::NotInbred
        );
        assert_eq!(
            judge_sample(&measures(inbred, MOST_SWITCHES_PER_MB, LEAST_DECIDED_SHARE)),
            SampleInbreeding::Segments
        );
        assert_eq!(
            judge_sample(&measures(inbred, MOST_SWITCHES_PER_MB + 1.0, 1.0)),
            SampleInbreeding::Untrustworthy
        );
        assert_eq!(
            judge_sample(&measures(inbred, 1.0, LEAST_DECIDED_SHARE - 0.01)),
            SampleInbreeding::Untrustworthy
        );
        // Without a cohort the first step answers not inbred, however strong the evidence.
        assert_eq!(
            judge_sample(&DecisionMeasures {
                source: GenotypeFrequencySource::OwnGenotypeFrequencies,
                ..measures(1e6, 0.0, 1.0)
            }),
            SampleInbreeding::NotInbred
        );
    }

    /// **An outbred sample shows no evidence of inbreeding; an inbred line with a block shows
    /// much.**
    #[test]
    fn the_evidence_of_inbreeding_separates_an_outbred_sample_from_an_inbred_line() {
        for (block, expect_inbred) in [((0, u64::MAX), false), ((1_500_000, 2_000_000), true)] {
            let (chromosome, _) = simulated(4_000, 1_000, block, 10, 11);
            let chromosomes = std::slice::from_ref(&chromosome);
            let source = GenotypeFrequencySource::CohortFrequency;
            let result = fit_sample(chromosomes, source, Clusters::Modelled);
            let evidence = evidence_of_inbreeding(
                result.log_likelihood_over_all_sites,
                segment_model_parameters(Clusters::Modelled, source),
                &fit_not_inbred(chromosomes, source),
                chromosome.len(),
            );
            let per_site = evidence / chromosome.len() as f64;
            assert_eq!(
                per_site > LEAST_EVIDENCE_OF_INBREEDING_PER_SITE,
                expect_inbred,
                "{per_site}"
            );
        }
    }

    /// **Thinning keeps every k-th site from the first, all three vectors in step.**
    #[test]
    fn thinning_keeps_every_kth_site_in_step() {
        let chromosome = ChromosomeSites {
            contig: 4,
            positions: (1..=10).collect(),
            frequencies: (1..=10).map(f64::from).collect(),
            likelihoods: (1..=10).map(|i| [f64::from(i), 1.0, 1.0]).collect(),
        };
        let thinned = every_kth_site(&chromosome, 3);
        assert_eq!(thinned.positions, vec![1, 4, 7, 10]);
        assert_eq!(thinned.frequencies, vec![1.0, 4.0, 7.0, 10.0]);
        assert_eq!(thinned.likelihoods[2], [7.0, 1.0, 1.0]);
        assert_eq!(thinned.contig, 4);
    }

    /// **With one group holding every sample, the group frequency is the pooled one**: the
    /// sample's group is the cohort, so its frequency from the groups is the cohort's without it.
    #[test]
    fn one_group_gives_the_pooled_frequency_without_the_sample() {
        for (frequency, likelihoods) in [
            (0.05, [1e-30, 1.0, 1e-30]),
            (0.3, [1.0, 0.2, 1e-3]),
            (0.7, [1e-3, 0.4, 1.0]),
        ] {
            let samples = 20.0;
            let copies = [[2.0 * samples * frequency, 2.0 * samples]];
            let pooled = frequency_without_sample(frequency, samples, likelihoods);
            let grouped = frequency_without_sample_from_groups(
                frequency,
                samples,
                &copies,
                &[1.0],
                likelihoods,
            );
            assert!(
                (grouped - pooled).abs() < 1e-12,
                "{frequency}: {grouped} against {pooled}"
            );
        }
    }

    /// **Two groups move a sample towards its own group's frequency**: an allele at 0.8 in one
    /// group of ten and absent from the other ten reads common to the first group's samples and
    /// rare to the second's (about 0.65 and 0.15, each pulled towards the cohort by ten chromosomes), the
    /// pooled 0.4 between them; a sample split evenly sits between the
    /// two.
    #[test]
    fn two_groups_move_each_sample_towards_its_own_group() {
        let copies = [[16.0, 20.0], [0.0, 20.0]];
        let flat = [1.0, 1.0, 1.0];
        let in_the_first =
            frequency_without_sample_from_groups(0.4, 20.0, &copies, &[1.0, 0.0], flat);
        let in_the_second =
            frequency_without_sample_from_groups(0.4, 20.0, &copies, &[0.0, 1.0], flat);
        let between = frequency_without_sample_from_groups(0.4, 20.0, &copies, &[0.5, 0.5], flat);
        assert!(in_the_first > 0.6, "{in_the_first}");
        assert!(in_the_second < 0.2, "{in_the_second}");
        assert!(
            in_the_second < between && between < in_the_first,
            "{between}"
        );
        let floor = 1.0 / 80.0;
        assert!(in_the_second >= floor);
    }

    /// **A sample alone in its group gets the cohort's frequency**: its group holds no other
    /// chromosome, so there is nothing of the group's own to read.
    #[test]
    fn a_sample_alone_in_its_group_gets_the_pooled_frequency() {
        let copies = [[1.0, 2.0], [6.0, 38.0]];
        let likelihoods = [0.1, 1.0, 0.1];
        let alone =
            frequency_without_sample_from_groups(0.175, 20.0, &copies, &[1.0, 0.0], likelihoods);
        assert_eq!(alone, frequency_without_sample(0.175, 20.0, likelihoods));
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

    /// **The non-autozygous state is two independent copies** (owner, 2026-12-07): wherever a site
    /// is surely not autozygous the coefficient handed to calling is 0, whatever the sample's
    /// heterozygote deficit; only the autozygous share moves it.
    #[test]
    fn the_non_autozygous_state_hands_calling_a_coefficient_of_zero() {
        let (chromosome, _) = simulated(4_000, 1_000, (1_500_000, 2_000_000), 10, 7);
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
            Clusters::Modelled,
        );
        assert_eq!(result.fit.coefficient_at(0.0), 0.0);
        assert_eq!(result.fit.coefficient_at(1.0), AUTOZYGOUS_COEFFICIENT);
    }

    /// **Left out, the cluster state holds no site**, and the block is still found.
    #[test]
    fn without_the_cluster_state_no_site_is_in_a_cluster() {
        let (chromosome, truth) = simulated(4_000, 1_000, (1_500_000, 2_000_000), 10, 7);
        let result = fit_sample(
            std::slice::from_ref(&chromosome),
            GenotypeFrequencySource::CohortFrequency,
            Clusters::Absent,
        );
        assert_eq!(result.realised_cluster_share, 0.0);
        let agree = agreement(&result.leave_one_out_autozygous_probability[0], &truth);
        assert!(agree > 0.97, "{agree}");
    }
}
