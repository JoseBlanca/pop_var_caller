//! **What the samples together say of a site and of a window**, and what is left when one sample
//! is taken out.
//!
//! Every sum over samples is of whole numbers (a value times 2^20, rounded), so that it is the same
//! whatever the order of the samples and the number of threads, and taking a sample out leaves
//! exactly what the others put in.

use super::chain::{
    CLUSTERS, DIVERGED, DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM, INBRED, RANDOM,
};
use super::read_split::{COPY_NUMBERS, ReadLikelihood};
use super::track::RoundedStates;
use crate::calling::local_inbreeding::model::AUTOZYGOUS_COEFFICIENT;
use crate::float::{exp, ln};

const UNIT: f64 = (1 << 20) as f64;

/// `value` as a whole number of 2^-20ths.
#[inline]
pub(super) fn whole(value: f64) -> i64 {
    (value * UNIT).round() as i64
}
/// Back from [`whole`].
#[inline]
pub(super) fn real(value: i64) -> f64 {
    value as f64 / UNIT
}

/// **How the copies of a duplication can be arranged at one site.** The extra copies carry the
/// alternative allele or not, the same in every carrier, since they descend from one event. The
/// reference copy either has, in all the carriers, the allele of the chromosome the duplication
/// arose on, or varies among them as in anyone else.
///
/// **A sample with one copy and a chromosome from a distant population is described by the same
/// arrangements**, that chromosome in place of the extra copies and its other one in place of the
/// reference copy, and both kinds of sample add to one sum. So what the samples teach each other
/// about where the heterozygotes are serves both explanations alike, and only the depth and the
/// split of the reads tell a duplication from an introgressed block.
pub(super) const ARRANGEMENTS: usize = 6;
const VARIES_EXTRA_REFERENCE: usize = 0;
const VARIES_EXTRA_ALTERNATIVE: usize = 1;
const REFERENCE_EXTRA_ALTERNATIVE: usize = 2;
const ALTERNATIVE_EXTRA_REFERENCE: usize = 3;
const ALL_ALTERNATIVE: usize = 4;
/// Every other arrangement's likelihood is kept relative to this one's.
const ALL_REFERENCE: usize = 5;

/// **What the samples together show at one site**, each weighted by its probability of the state
/// that makes it speak.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct SiteSums {
    /// Alternative alleles on the chromosomes of the samples with one copy, and how many
    /// chromosomes those are: one where the sample is inbred, two where it is not.
    alternative: i64,
    chromosomes: i64,
    /// Log-likelihood under each arrangement less that of all reference, of the reads of the
    /// carriers and of the samples with a distant chromosome.
    arrangements: [i64; ARRANGEMENTS - 1],
}

impl SiteSums {
    pub(super) fn add(&mut self, other: &Self) {
        self.alternative += other.alternative;
        self.chromosomes += other.chromosomes;
        for (sum, more) in self.arrangements.iter_mut().zip(other.arrangements) {
            *sum += more;
        }
    }

    fn without(&self, own: &Self) -> Self {
        let mut rest = *self;
        rest.alternative -= own.alternative;
        rest.chromosomes -= own.chromosomes;
        for (sum, less) in rest.arrangements.iter_mut().zip(own.arrangements) {
            *sum -= less;
        }
        rest
    }

    /// The alternative allele's frequency among the samples with one copy, `diversity` standing
    /// for what is known beforehand.
    pub(super) fn frequency(&self, diversity: f64) -> f64 {
        (real(self.alternative) + diversity) / (real(self.chromosomes) + diversity + 1.0)
    }

    /// Whether some sample with one copy more likely than not carries the alternative allele.
    pub(super) fn varies(&self) -> bool {
        real(self.alternative) >= 0.5
    }
}

/// **What the samples together show of a window.**
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct WindowSums {
    /// Samples that carry it duplicated.
    pub carriers: i64,
    /// Samples in which a duplication starts at the window, and in which one ended before it.
    pub starts: i64,
    pub ends: i64,
    /// The same of clusters of misplaced reads.
    pub clustered: i64,
    pub cluster_starts: i64,
    pub cluster_ends: i64,
    /// Chromosomes of the samples with one copy that have reads here.
    pub chromosomes: i64,
    /// How strongly the reads of the carriers, and of the samples with a distant chromosome, at a
    /// base with nothing but reference say that nothing differs there: the sum of their
    /// log-odds.
    pub unseen: i64,
    /// Of the samples with one copy: how much their depth is above one copy's, that squared, and
    /// how many they are.
    pub depth_excess: i64,
    pub depth_excess_squared: i64,
    pub depth_samples: i64,
}

impl WindowSums {
    pub(super) fn add(&mut self, other: &Self) {
        self.carriers += other.carriers;
        self.starts += other.starts;
        self.ends += other.ends;
        self.clustered += other.clustered;
        self.cluster_starts += other.cluster_starts;
        self.cluster_ends += other.cluster_ends;
        self.chromosomes += other.chromosomes;
        self.unseen += other.unseen;
        self.depth_excess += other.depth_excess;
        self.depth_excess_squared += other.depth_excess_squared;
        self.depth_samples += other.depth_samples;
    }
    pub(super) fn without(&self, own: &Self) -> Self {
        Self {
            carriers: self.carriers - own.carriers,
            starts: self.starts - own.starts,
            ends: self.ends - own.ends,
            clustered: self.clustered - own.clustered,
            cluster_starts: self.cluster_starts - own.cluster_starts,
            cluster_ends: self.cluster_ends - own.cluster_ends,
            chromosomes: self.chromosomes - own.chromosomes,
            unseen: self.unseen - own.unseen,
            depth_excess: self.depth_excess - own.depth_excess,
            depth_excess_squared: self.depth_excess_squared - own.depth_excess_squared,
            depth_samples: self.depth_samples - own.depth_samples,
        }
    }

    /// **The depth that the window gives every sample, over what its GC content does**: the mean
    /// excess of the samples with one copy, drawn towards none. `own_over_shared` is how many
    /// times larger a sample's own scatter is than the scatter all samples share, the weight that
    /// makes the mean the best guess. A window where no sample has one copy gives 1.
    ///
    /// **Never less than 1.** Where the others have few reads, many lack the sequence or have one
    /// too different to map, which says nothing of a sample that has it: at one copy's depth it
    /// would look like two copies beside them.
    pub(super) fn shared_depth(&self, own_over_shared: f64) -> f64 {
        let excess = real(self.depth_excess).max(0.0);
        1.0 + excess / (real(self.depth_samples).max(0.0) + own_over_shared)
    }
}

/// The probability of any duplicated state, in 255ths.
pub(super) fn duplicated(states: &RoundedStates) -> u32 {
    states[DUPLICATED_IN_INBRED..]
        .iter()
        .map(|&p| u32::from(p))
        .sum()
}

/// The probability of a cluster of misplaced reads, in 255ths.
fn clustered(states: &RoundedStates) -> u32 {
    states[CLUSTERS].iter().map(|&p| u32::from(p)).sum()
}

/// The probability of the states that teach where the heterozygotes are ([`ARRANGEMENTS`]), in
/// 255ths: duplicated, a distant chromosome, misplaced reads.
fn teaching(states: &RoundedStates) -> u32 {
    states[DIVERGED..].iter().map(|&p| u32::from(p)).sum()
}

/// One sample's part of a window's sums. `before` is its state in the window before.
pub(super) fn window_part(
    states: &RoundedStates,
    before: Option<&RoundedStates>,
    mean_reads: f64,
    relative_depth: f64,
) -> WindowSums {
    let share = |p: u32| f64::from(p) / 255.0;
    let now = duplicated(states);
    let then = before.map_or(now, duplicated);
    let clustered_now = clustered(states);
    let clustered_then = before.map_or(clustered_now, clustered);
    let has_reads = f64::from(u8::from(mean_reads > 0.0));
    let per_read = std::f64::consts::LN_2;
    // No further than one copy's worth either way, so that one sample's collapsed repeat does not
    // decide for the others.
    let excess = (relative_depth - 1.0).clamp(-1.0, 1.0);
    let one_copy = if relative_depth.is_finite() {
        1.0 - share(now)
    } else {
        0.0
    };
    let excess = if one_copy > 0.0 { excess } else { 0.0 };
    WindowSums {
        carriers: whole(share(now)),
        starts: whole(share(now.saturating_sub(then))),
        ends: whole(share(then.saturating_sub(now))),
        clustered: whole(share(clustered_now)),
        cluster_starts: whole(share(clustered_now.saturating_sub(clustered_then))),
        cluster_ends: whole(share(clustered_then.saturating_sub(clustered_now))),
        chromosomes: whole(
            has_reads
                * share(
                    u32::from(states[INBRED])
                        + 2 * (u32::from(states[RANDOM]) + u32::from(states[DIVERGED])),
                ),
        ),
        unseen: whole(share(teaching(states)) * mean_reads * per_read),
        depth_excess: whole(one_copy * excess),
        depth_excess_squared: whole(one_copy * excess * excess),
        depth_samples: whole(one_copy),
    }
}

/// Genotype proportions at a frequency known exactly: of inbred genome, and of non-inbred.
fn proportions(frequency: f64) -> [[f64; 3]; 2] {
    let (p, q) = (frequency, 1.0 - frequency);
    let random = [q * q, 2.0 * p * q, p * p];
    [with_inbreeding(random, [q, 0.0, p]), random]
}

fn with_inbreeding(random: [f64; 3], inbred: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|g| {
        AUTOZYGOUS_COEFFICIENT * inbred[g] + (1.0 - AUTOZYGOUS_COEFFICIENT) * random[g]
    })
}

#[inline]
fn sum_over(genotypes: &[f64; 3], likelihoods: &[f32; 3]) -> f64 {
    genotypes[0] * f64::from(likelihoods[0])
        + genotypes[1] * f64::from(likelihoods[1])
        + genotypes[2] * f64::from(likelihoods[2])
}

/// The likelihood of a carrier's reads under each arrangement, at one copy number.
#[inline]
fn arrangement_likelihoods(by_extra: &[[f32; 3]; 2], genotypes: &[f64; 3]) -> [f64; ARRANGEMENTS] {
    let mut likelihoods = [0.0; ARRANGEMENTS];
    likelihoods[VARIES_EXTRA_REFERENCE] = sum_over(genotypes, &by_extra[0]);
    likelihoods[VARIES_EXTRA_ALTERNATIVE] = sum_over(genotypes, &by_extra[1]);
    likelihoods[REFERENCE_EXTRA_ALTERNATIVE] = f64::from(by_extra[1][0]);
    likelihoods[ALTERNATIVE_EXTRA_REFERENCE] = f64::from(by_extra[0][2]);
    likelihoods[ALL_ALTERNATIVE] = f64::from(by_extra[1][2]);
    likelihoods[ALL_REFERENCE] = f64::from(by_extra[0][0]);
    likelihoods
}

/// The likelihood of the reads of a sample with one copy and a distant chromosome, under each
/// arrangement.
#[inline]
fn diverged_likelihoods(one_copy: &[f32; 3], frequency: f64) -> [f64; ARRANGEMENTS] {
    let [none, one, two] = one_copy.map(f64::from);
    let mut likelihoods = [0.0; ARRANGEMENTS];
    likelihoods[VARIES_EXTRA_REFERENCE] = (1.0 - frequency) * none + frequency * one;
    likelihoods[VARIES_EXTRA_ALTERNATIVE] = (1.0 - frequency) * one + frequency * two;
    likelihoods[REFERENCE_EXTRA_ALTERNATIVE] = one;
    likelihoods[ALTERNATIVE_EXTRA_REFERENCE] = one;
    likelihoods[ALL_ALTERNATIVE] = two;
    likelihoods[ALL_REFERENCE] = none;
    likelihoods
}

/// A likelihood no reads fall below, whatever the state: one site in a million is wrong in a way
/// the model does not know.
const UNEXPLAINED: f64 = 1e-6;

/// One sample's part of a site's sums, at the frequency of the round before.
pub(super) fn site_part(
    states: &RoundedStates,
    reads: [u8; 2],
    likelihood: &ReadLikelihood,
    frequency: f64,
) -> SiteSums {
    let mut part = SiteSums::default();
    if reads == [0, 0] {
        return part;
    }
    let share = |state: usize| f64::from(states[state]) / 255.0;
    let genotypes = proportions(frequency);
    let (inbred, random) = (share(INBRED), share(RANDOM) + share(DIVERGED));
    let expected_share = |genotypes: &[f64; 3]| {
        let one = genotypes[1] * f64::from(likelihood.one_copy[1]);
        let two = genotypes[2] * f64::from(likelihood.one_copy[2]);
        let none = genotypes[0] * f64::from(likelihood.one_copy[0]);
        (0.5 * one + two) / (none + one + two).max(f64::MIN_POSITIVE)
    };
    if inbred + random > 0.0 {
        part.alternative = whole(
            inbred * expected_share(&genotypes[0]) + 2.0 * random * expected_share(&genotypes[1]),
        );
        part.chromosomes = whole(inbred + 2.0 * random);
    }
    // Misplaced reads show heterozygotes at the share of any of the other states.
    let each = 1.0 / (COPY_NUMBERS + 1) as f64;
    let [in_inbred, in_random, in_diverged] =
        std::array::from_fn(|around| each * share(CLUSTERS.start + around));
    let diverged = share(DIVERGED) + in_inbred + in_random + in_diverged;
    let clusters = [in_inbred, in_random + in_diverged];
    let teaches = f64::from(teaching(states)) / 255.0;
    if teaches > 0.0 {
        let mut mixed = [UNEXPLAINED; ARRANGEMENTS];
        for (around, first) in [DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM]
            .into_iter()
            .enumerate()
        {
            for copies in 0..COPY_NUMBERS {
                let weight = (share(first + copies) + clusters[around]) / teaches;
                if weight > 0.0 {
                    let here =
                        arrangement_likelihoods(&likelihood.duplicated[copies], &genotypes[around]);
                    for (sum, value) in mixed.iter_mut().zip(here) {
                        *sum += weight * value;
                    }
                }
            }
        }
        if diverged > 0.0 {
            let here = diverged_likelihoods(&likelihood.one_copy, frequency);
            for (sum, value) in mixed.iter_mut().zip(here) {
                *sum += diverged / teaches * value;
            }
        }
        let reference = ln(mixed[ALL_REFERENCE]);
        for (sum, value) in part.arrangements.iter_mut().zip(mixed) {
            *sum = whole(teaches * (ln(value) - reference));
        }
    }
    part
}

/// **A site as the other samples describe it**, ready to judge one sample's reads.
#[derive(Debug, Clone, Copy)]
pub(super) struct SiteExpectation {
    /// Genotype proportions of a sample with one copy: inbred, and not inbred.
    genotypes: [[f64; 3]; 2],
    frequency: f64,
    /// The probability of each arrangement of a carrier's copies, or of a distant chromosome and
    /// the one beside it.
    arrangements: [f64; ARRANGEMENTS],
}

/// The rates the expectation of a site rests on.
#[derive(Debug, Clone, Copy)]
pub(super) struct SiteRates {
    /// How often a base varies between two chromosomes of the population.
    pub diversity: f64,
    /// How often a base differs between two copies, or two distant haplotypes.
    pub copy_divergence: f64,
    /// How often a base of this sample shows a heterozygote that is not one.
    pub false_heterozygote: f64,
    /// How often a carrier's copies are, at a site, not those the other carriers have.
    pub own_copy_share: f64,
}

/// The likelihood of one sample's reads at one site by state, and what the reads would then be.
#[derive(Debug, Clone, Copy)]
pub(super) struct SiteJudgement {
    /// Inbred, not inbred, one distant chromosome.
    pub one_copy: [f64; 3],
    /// By genome around and copy number.
    pub duplicated: [[f64; COPY_NUMBERS]; 2],
    /// If inbred: the chance that the site is a false heterozygote.
    pub false_heterozygote: f64,
    /// If one chromosome is distant: the chance that it differs from the other.
    pub chromosomes_differ: f64,
    /// If duplicated: the chance that the copies differ.
    pub copies_differ: f64,
}

impl SiteExpectation {
    /// From everybody's sums and the sample's own part of them.
    pub(super) fn from_the_others(all: &SiteSums, own: &SiteSums, rates: &SiteRates) -> Self {
        let others = all.without(own);
        // What the others' chromosomes leave known of the frequency, averaged over: the next
        // chromosome, and the next two.
        let a = real(others.alternative).max(0.0) + rates.diversity;
        let b = (real(others.chromosomes) - real(others.alternative)).max(0.0) + 1.0;
        let n = a + b;
        let p = a / n;
        let q = 1.0 - p;
        let pairs = n * (n + 1.0);
        let random = [
            b * (b + 1.0) / pairs,
            2.0 * a * b / pairs,
            a * (a + 1.0) / pairs,
        ];
        let inbred = with_inbreeding(random, [q, 0.0, p]);

        // An extra copy, or a distant chromosome, carries the alternative allele as often as
        // anyone's chromosome, or because it differs here. Whether the reference copy varies among
        // the carriers is as likely as not.
        let carries = p + q * rates.copy_divergence;
        let prior = {
            let mut prior = [0.0; ARRANGEMENTS];
            prior[VARIES_EXTRA_REFERENCE] = 0.5 * (1.0 - carries);
            prior[VARIES_EXTRA_ALTERNATIVE] = 0.5 * carries;
            prior[REFERENCE_EXTRA_ALTERNATIVE] = 0.5 * carries * q;
            prior[ALTERNATIVE_EXTRA_REFERENCE] = 0.5 * (1.0 - carries) * p;
            prior[ALL_ALTERNATIVE] = 0.5 * carries * p;
            prior[ALL_REFERENCE] = 0.5 * (1.0 - carries) * q;
            prior
        };
        let mut arrangements = prior;
        if others.arrangements.iter().any(|&sum| sum != 0) {
            let top = others
                .arrangements
                .iter()
                .map(|&sum| real(sum))
                .fold(0.0, f64::max);
            let mut known = prior;
            let mut total = 0.0;
            for (arrangement, value) in known.iter_mut().enumerate() {
                let evidence = others
                    .arrangements
                    .get(arrangement)
                    .map_or(0.0, |&sum| real(sum));
                *value *= exp(evidence - top);
                total += *value;
            }
            // Where others carry such a copy, it is mostly the same one.
            let own_copy = rates.own_copy_share;
            for (value, known) in arrangements.iter_mut().zip(known) {
                *value =
                    own_copy * *value + (1.0 - own_copy) * known / total.max(f64::MIN_POSITIVE);
            }
        }
        Self {
            genotypes: [inbred, random],
            frequency: p,
            arrangements,
        }
    }

    /// Judge one sample's reads.
    pub(super) fn judge(&self, likelihood: &ReadLikelihood, rates: &SiteRates) -> SiteJudgement {
        let heterozygote = f64::from(likelihood.one_copy[1]);
        let false_heterozygote = rates.false_heterozygote * heterozygote;
        let by_arrangement = diverged_likelihoods(&likelihood.one_copy, self.frequency);
        let mut diverged = [0.0; ARRANGEMENTS];
        for (joint, (share, value)) in diverged
            .iter_mut()
            .zip(self.arrangements.iter().zip(by_arrangement))
        {
            *joint = share * value;
        }
        let unexplained = false_heterozygote + UNEXPLAINED;
        let one_copy = [
            sum_over(&self.genotypes[0], &likelihood.one_copy) + unexplained,
            sum_over(&self.genotypes[1], &likelihood.one_copy) + unexplained,
            diverged.iter().sum::<f64>() + unexplained,
        ];
        let mut duplicated = [[unexplained; COPY_NUMBERS]; 2];
        let (mut differ, mut all) = (0.0, 0.0);
        for (around, by_copies) in duplicated.iter_mut().enumerate() {
            for (copies, likelihood_here) in by_copies.iter_mut().enumerate() {
                let by_arrangement = arrangement_likelihoods(
                    &likelihood.duplicated[copies],
                    &self.genotypes[around],
                );
                let mut total = 0.0;
                for (arrangement, value) in by_arrangement.iter().enumerate() {
                    let joint = self.arrangements[arrangement] * value;
                    total += joint;
                    if (VARIES_EXTRA_ALTERNATIVE..=ALTERNATIVE_EXTRA_REFERENCE)
                        .contains(&arrangement)
                    {
                        differ += joint;
                    }
                }
                all += total;
                *likelihood_here += total;
            }
        }
        SiteJudgement {
            one_copy,
            duplicated,
            false_heterozygote: false_heterozygote / one_copy[0],
            chromosomes_differ: diverged[VARIES_EXTRA_ALTERNATIVE..=ALTERNATIVE_EXTRA_REFERENCE]
                .iter()
                .sum::<f64>()
                / one_copy[2],
            copies_differ: differ / all.max(f64::MIN_POSITIVE),
        }
    }
}
