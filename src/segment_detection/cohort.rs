//! **What the samples together say of a site and of a window**, and what is left when one sample
//! is taken out.
//!
//! Every sum over samples is of whole numbers (a value times 2^20, rounded), so that it is the same
//! whatever the order of the samples and the number of threads, and taking a sample out leaves
//! exactly what the others put in.

use super::chain::{
    DENSE, DIVERGED, DUPLICATED_IN_INBRED, DUPLICATED_IN_RANDOM, DUPLICATED_LIKE_RANDOM, FIXED,
    INBRED, Leans, PATCHES, RANDOM, patch,
};
use super::evidence::SeenShare;
use super::read_split::{
    COPIES_BY_KIND, DUPLICATED_KINDS, NONE_HERE, PATCH_SHARES, ReadLikelihood,
};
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
/// The arrangements whose extra copies, or distant chromosome, carry the alternative allele.
const EXTRA_ALTERNATIVE: [usize; 3] = [
    VARIES_EXTRA_ALTERNATIVE,
    REFERENCE_EXTRA_ALTERNATIVE,
    ALL_ALTERNATIVE,
];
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

/// A window that gives less depth than this tells nothing of the number of copies.
const LEAST_SHARED_DEPTH: f64 = 0.4;

/// The shares of carriers among the samples at which [`WindowSums::joint`] is held, each as likely
/// beforehand.
const CARRIER_SHARES: [f64; 6] = [0.02, 0.05, 0.12, 0.3, 0.6, 0.9];

/// **What the samples together show of a window.**
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct WindowSums {
    /// Samples that carry it duplicated.
    pub carriers: i64,
    /// Samples in which a duplication starts at the window, and in which one ended before it.
    pub starts: i64,
    pub ends: i64,
    /// The same of clusters of heterozygotes, of either kind.
    pub clustered: i64,
    /// Samples in a cluster where another copy's reads are placed.
    pub patches: i64,
    pub cluster_starts: i64,
    pub cluster_ends: i64,
    /// Chromosomes of the samples with one copy seen at a base of the window, on average over those that
    /// can have reads: of an inbred sample one wherever it has a read, and of the others twice the chance
    /// that their reads would show a heterozygote, which at one read is one and at many two.
    pub chromosomes: i64,
    /// **The chance that no carrier, nor any sample with a distant chromosome, would have shown a
    /// difference at a base of the window that can have reads**, as minus its logarithm: a sum over the
    /// samples, each by its chance to carry and by the share of those bases that its reads reveal.
    pub unseen: i64,
    /// Of the samples with one copy: how much their depth is above one copy's, that squared, and
    /// how many they are.
    pub depth_excess: i64,
    pub depth_excess_squared: i64,
    pub depth_samples: i64,
    /// Samples with no depth here though they are not known to lack the place, each by the chance that a
    /// window with a copy gives it some: one without reads says nothing of the place.
    pub empty: i64,
    /// **Whether there is anything here at all, all the samples together**: the logarithm of the
    /// likelihood of everybody's evidence if this share of them carries [`DENSE`] heterozygotes,
    /// [`PATCHES`] of another copy, or a duplication, over that if nobody does. Ten samples that
    /// each lean a little are strong evidence, though none is by itself.
    joint: [[i64; CARRIER_SHARES.len()]; 3],
}

impl WindowSums {
    pub(super) fn add(&mut self, other: &Self) {
        self.carriers += other.carriers;
        self.starts += other.starts;
        self.ends += other.ends;
        self.clustered += other.clustered;
        self.patches += other.patches;
        self.cluster_starts += other.cluster_starts;
        self.cluster_ends += other.cluster_ends;
        self.chromosomes += other.chromosomes;
        self.unseen += other.unseen;
        self.depth_excess += other.depth_excess;
        self.depth_excess_squared += other.depth_excess_squared;
        self.depth_samples += other.depth_samples;
        self.empty += other.empty;
        for (sum, more) in self
            .joint
            .iter_mut()
            .flatten()
            .zip(other.joint.iter().flatten())
        {
            *sum += more;
        }
    }
    pub(super) fn without(&self, own: &Self) -> Self {
        Self {
            carriers: self.carriers - own.carriers,
            starts: self.starts - own.starts,
            ends: self.ends - own.ends,
            clustered: self.clustered - own.clustered,
            patches: self.patches - own.patches,
            cluster_starts: self.cluster_starts - own.cluster_starts,
            cluster_ends: self.cluster_ends - own.cluster_ends,
            chromosomes: self.chromosomes - own.chromosomes,
            unseen: self.unseen - own.unseen,
            depth_excess: self.depth_excess - own.depth_excess,
            depth_excess_squared: self.depth_excess_squared - own.depth_excess_squared,
            depth_samples: self.depth_samples - own.depth_samples,
            empty: self.empty - own.empty,
            joint: std::array::from_fn(|kind| {
                std::array::from_fn(|share| self.joint[kind][share] - own.joint[kind][share])
            }),
        }
    }

    /// **The chance that one more sample carries what these show together**: dense heterozygotes,
    /// patches and a duplication. For each, the chance that it is what lies here, `beforehand` before
    /// looking at them, times the share that carries it. The three compete: only one lies here.
    pub(super) fn carried_by_the_next(&self, beforehand: f64) -> [f64; 3] {
        let sums = self.joint.map(|by_share| by_share.map(real));
        let top = sums.iter().flatten().copied().fold(0.0, f64::max);
        let mut total = (1.0 - 3.0 * beforehand) * exp(-top);
        let carried = sums.map(|by_share| {
            let mut carried = 0.0;
            for (sum, share) in by_share.into_iter().zip(CARRIER_SHARES) {
                let likelihood = beforehand * exp(sum - top) / CARRIER_SHARES.len() as f64;
                total += likelihood;
                carried += share * likelihood;
            }
            carried
        });
        carried.map(|carried| carried / total)
    }

    /// **The chance that some of these samples would have shown a difference** at a base that can have
    /// reads, if the copies differed there ([`WindowSums::unseen`]).
    pub(super) fn chance_shown(&self) -> f64 {
        1.0 - exp(-real(self.unseen).max(0.0))
    }

    /// **The chance that a sample with a copy has no depth here**, from the others: 1 in 2 with none
    /// to tell, and near 1 where nobody has reads.
    pub(super) fn chance_empty(&self) -> f64 {
        let empty = real(self.empty).max(0.0);
        (empty + 1.0) / (empty + real(self.depth_samples).max(0.0) + 2.0)
    }

    /// **The depth that the window gives every sample, over what its GC content does**: the mean
    /// excess of the samples with one copy, drawn towards none. `own_over_shared` is how many
    /// times larger a sample's own scatter is than the scatter all samples share, the weight that
    /// makes the mean the best guess. A window where no sample has one copy gives 1.
    ///
    /// **Below 1 only as far as the others agree.** Where some have few reads because their copy is too
    /// different to map, that says nothing of a sample whose copy is not: it would look like two copies
    /// beside them. So a low window is taken to give what a sample one standard deviation above their
    /// mean has, however rare such windows are.
    pub(super) fn shared_depth(&self, own_over_shared: f64) -> f64 {
        let samples = real(self.depth_samples).max(0.0);
        let excess = real(self.depth_excess);
        if excess >= 0.0 {
            return 1.0 + excess / (samples + own_over_shared);
        }
        // With one more sample that has the usual depth, so that one alone, or two, show little.
        let counted = samples + 1.0;
        let mean = excess / counted;
        let squares = real(self.depth_excess_squared).max(0.0) / counted;
        let spread = (squares - mean * mean).max(0.0).sqrt();
        (1.0 + (mean + spread).min(0.0)).max(LEAST_SHARED_DEPTH)
    }
}

/// The probability of any duplicated state, in 255ths.
pub(super) fn duplicated(states: &RoundedStates) -> u32 {
    states[DUPLICATED_IN_INBRED..]
        .iter()
        .map(|&p| u32::from(p))
        .sum()
}

/// The probability that the sample lacks the place ([`NONE_HERE`]), in 255ths.
fn lacking(states: &RoundedStates) -> u32 {
    states[DUPLICATED_IN_INBRED + NONE_HERE..]
        .iter()
        .step_by(DUPLICATED_KINDS)
        .map(|&p| u32::from(p))
        .sum()
}

/// The probability of a cluster of heterozygotes, of either kind, in 255ths.
fn clustered(states: &RoundedStates) -> u32 {
    states[DENSE.start..PATCHES.end]
        .iter()
        .map(|&p| u32::from(p))
        .sum()
}

/// The probability of a cluster where another copy's reads are placed, in 255ths.
pub(super) fn patches(states: &RoundedStates) -> u32 {
    states[PATCHES].iter().map(|&p| u32::from(p)).sum()
}

/// The probability of the states that teach where the heterozygotes are ([`ARRANGEMENTS`]), in
/// 255ths: duplicated, a distant chromosome, dense heterozygotes, patches of another copy.
fn teaching(states: &RoundedStates) -> u32 {
    states[DIVERGED..].iter().map(|&p| u32::from(p)).sum()
}

/// **As if a patch were as likely as the one copy each sample seems to have.** Where nearly everybody
/// has another copy's reads, each sees the others' heterozygotes as a common variant, and pays by
/// itself for whatever else a patch would show and this one does not: none would ever be the first.
fn half_in_patches(states: &RoundedStates) -> RoundedStates {
    let mut states = *states;
    for (genome, around) in [
        (INBRED, INBRED),
        (RANDOM, RANDOM),
        (DIVERGED, RANDOM),
        (FIXED, INBRED),
    ] {
        let each = states[genome] / (2 * PATCH_SHARES as u8);
        states[genome] -= each * PATCH_SHARES as u8;
        for share in 0..PATCH_SHARES {
            states[patch(share, around)] += each;
        }
    }
    states
}

impl SiteSums {
    /// `self`, with what [`half_in_patches`] teaches of the copies in place of what its states do.
    pub(super) fn taught_by_all(
        mut self,
        states: &RoundedStates,
        reads: [u8; 2],
        likelihood: &ReadLikelihood,
        frequency: f64,
    ) -> Self {
        self.arrangements =
            site_part(&half_in_patches(states), reads, likelihood, frequency).arrangements;
        self
    }
}

impl WindowSums {
    /// As [`SiteSums::taught_by_all`].
    pub(super) fn taught_by_all(mut self, states: &RoundedStates, seen: SeenShare) -> Self {
        self.unseen = unseen(&half_in_patches(states), seen);
        self
    }
}

/// [`WindowSums::unseen`] of one sample.
fn unseen(states: &RoundedStates, seen: SeenShare) -> i64 {
    let shown = (f64::from(teaching(states)) / 255.0).min(1.0) * seen.revealed;
    // One in a thousand million is as good as none, and has a logarithm.
    whole(-ln((1.0 - shown).max(1e-9)))
}

/// One sample's part of a window's sums. `before` is its state in the window before, and
/// `unexpectedly_empty` the chance that a window with a copy gives it a depth, if this one gives none,
/// and otherwise 0.
pub(super) fn window_part(
    states: &RoundedStates,
    before: Option<&RoundedStates>,
    seen: SeenShare,
    relative_depth: f64,
    unexpectedly_empty: f64,
    one_copy_from_the_others: Option<f64>,
    leans: Leans,
) -> WindowSums {
    let share = |p: u32| f64::from(p) / 255.0;
    let now = duplicated(states);
    let then = before.map_or(now, duplicated);
    let clustered_now = clustered(states);
    let clustered_then = before.map_or(clustered_now, clustered);
    // No further than one copy's worth either way, so that one sample's collapsed repeat does not
    // decide for the others.
    let excess = (relative_depth - 1.0).clamp(-1.0, 1.0);
    let one_copy = if relative_depth.is_finite() {
        one_copy_from_the_others.unwrap_or(1.0 - share(now))
    } else {
        0.0
    };
    let excess = if one_copy > 0.0 { excess } else { 0.0 };
    WindowSums {
        carriers: whole(share(now)),
        starts: whole(share(now.saturating_sub(then))),
        ends: whole(share(then.saturating_sub(now))),
        clustered: whole(share(clustered_now)),
        patches: whole(share(patches(states))),
        cluster_starts: whole(share(clustered_now.saturating_sub(clustered_then))),
        cluster_ends: whole(share(clustered_then.saturating_sub(clustered_now))),
        chromosomes: whole(
            seen.covered * share(u32::from(states[INBRED]) + u32::from(states[FIXED]))
                + 2.0
                    * seen.revealed
                    * share(u32::from(states[RANDOM]) + u32::from(states[DIVERGED])),
        ),
        unseen: unseen(states, seen),
        depth_excess: whole(one_copy * excess),
        depth_excess_squared: whole(one_copy * excess * excess),
        depth_samples: whole(one_copy),
        empty: whole(unexpectedly_empty * (1.0 - share(lacking(states)))),
        joint: leans.map(|lean| {
            CARRIER_SHARES.map(|share| whole(ln(1.0 - share + share * f64::from(lean))))
        }),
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

/// The same where the distant chromosome is on both sides.
#[inline]
fn fixed_likelihoods(one_copy: &[f32; 3]) -> [f64; ARRANGEMENTS] {
    let mut likelihoods = [f64::from(one_copy[0]); ARRANGEMENTS];
    for arrangement in EXTRA_ALTERNATIVE {
        likelihoods[arrangement] = f64::from(one_copy[2]);
    }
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
    let (inbred, random) = (
        share(INBRED) + share(FIXED),
        share(RANDOM) + share(DIVERGED),
    );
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
    let diverged = share(DIVERGED) + DENSE.map(share).sum::<f64>();
    let teaches = f64::from(teaching(states)) / 255.0;
    if teaches > 0.0 {
        let mut mixed = [UNEXPLAINED; ARRANGEMENTS];
        for (around, genotypes) in genotypes.iter().enumerate() {
            for kind in 0..DUPLICATED_KINDS {
                let states = if around == 0 {
                    share(DUPLICATED_IN_INBRED + kind)
                } else {
                    share(DUPLICATED_LIKE_RANDOM + kind) + share(DUPLICATED_IN_RANDOM + kind)
                };
                let weight = states / teaches;
                if weight > 0.0 {
                    let here = arrangement_likelihoods(&likelihood.duplicated[kind], genotypes);
                    for (sum, value) in mixed.iter_mut().zip(here) {
                        *sum += weight * value;
                    }
                }
            }
            for (at, by_extra) in likelihood.patch_at.iter().enumerate() {
                let states = share(patch(at, around));
                if states > 0.0 {
                    let here = arrangement_likelihoods(by_extra, genotypes);
                    for (sum, value) in mixed.iter_mut().zip(here) {
                        *sum += states / teaches * value;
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
        let fixed = share(FIXED);
        if fixed > 0.0 {
            for (sum, value) in mixed
                .iter_mut()
                .zip(fixed_likelihoods(&likelihood.one_copy))
            {
                *sum += fixed / teaches * value;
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
    /// Of the chance that a copy differs here, the part that rests on how often copies differ, and
    /// not on what the other samples show.
    unheralded: f64,
    /// The chance that the other carriers' copies differ here because copies do, and not because the
    /// place varies among everybody: in an outbred cohort most of the differences are of that kind,
    /// and a sample's own are not counted either ([`SiteExpectation::unheralded`]).
    pub others_differ: f64,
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
    /// Not inbred, one distant chromosome over a few kilobases: where it is not known to differ from
    /// the other, the two vary as any two do.
    pub distant_in_random: f64,
    /// Inbred, with the distant chromosome on both sides.
    pub fixed: f64,
    /// With the reference copy's two alleles alike, and as in non-inbred genome; by kind
    /// ([`super::read_split::COPIES_BY_KIND`]).
    pub duplicated: [[f64; DUPLICATED_KINDS]; 2],
    /// Some of another copy's reads placed here, by genome around and by their share.
    pub patch: [[f64; PATCH_SHARES]; 2],
    /// If inbred: the chance that the site is a false heterozygote.
    pub false_heterozygote: f64,
    /// If one chromosome is distant: the chance that it differs from the other.
    pub chromosomes_differ: f64,
    /// If the distant chromosome is on both sides: the chance that it differs from the reference.
    pub fixed_differs: f64,
    /// If duplicated: the chance that the copies differ.
    pub copies_differ: f64,
    /// [`SiteExpectation::unheralded`].
    pub unheralded: f64,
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
        let mut unheralded = q * rates.copy_divergence / carries;
        let mut others_differ = 0.0;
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
            others_differ = unheralded
                * known[VARIES_EXTRA_ALTERNATIVE..=ALTERNATIVE_EXTRA_REFERENCE]
                    .iter()
                    .sum::<f64>()
                / total.max(f64::MIN_POSITIVE);
            // Where others carry such a copy, it is mostly the same one.
            let own_copy = rates.own_copy_share;
            for (value, known) in arrangements.iter_mut().zip(known) {
                *value =
                    own_copy * *value + (1.0 - own_copy) * known / total.max(f64::MIN_POSITIVE);
            }
            unheralded *= own_copy * prior[REFERENCE_EXTRA_ALTERNATIVE]
                / arrangements[REFERENCE_EXTRA_ALTERNATIVE].max(f64::MIN_POSITIVE);
        }
        Self {
            genotypes: [inbred, random],
            frequency: p,
            arrangements,
            unheralded,
            others_differ,
        }
    }

    /// The same with nothing known of where the others' copies differ, only of their alleles.
    pub(super) fn from_the_others_alleles(
        all: &SiteSums,
        own: &SiteSums,
        rates: &SiteRates,
    ) -> Self {
        let alleles = |sums: &SiteSums| SiteSums {
            arrangements: [0; ARRANGEMENTS - 1],
            ..*sums
        };
        Self::from_the_others(&alleles(all), &alleles(own), rates)
    }

    /// The sum of `values` over the arrangements in which the copies differ, each by its chance.
    fn where_copies_differ(&self, values: &[f64; ARRANGEMENTS]) -> f64 {
        (VARIES_EXTRA_ALTERNATIVE..=ALTERNATIVE_EXTRA_REFERENCE)
            .map(|arrangement| self.arrangements[arrangement] * values[arrangement])
            .sum()
    }

    /// Judge one sample's reads.
    pub(super) fn judge(&self, likelihood: &ReadLikelihood, rates: &SiteRates) -> SiteJudgement {
        let heterozygote = f64::from(likelihood.one_copy[1]);
        let false_heterozygote = rates.false_heterozygote * heterozygote;
        let (p, q) = (self.frequency, 1.0 - self.frequency);
        let share_alike = 1.0 - self.where_copies_differ(&[1.0; ARRANGEMENTS]);
        // A distant chromosome and the other are judged as two copies are, below.
        let chromosomes_differ = {
            let mut values = diverged_likelihoods(&likelihood.one_copy, self.frequency);
            values[REFERENCE_EXTRA_ALTERNATIVE] *= q;
            values[ALTERNATIVE_EXTRA_REFERENCE] *= p;
            self.where_copies_differ(&values)
        };
        let chromosomes_alike = share_alike * sum_over(&[q, 0.0, p], &likelihood.one_copy);
        let unexplained = false_heterozygote + UNEXPLAINED;
        let one_copy = [
            sum_over(&self.genotypes[0], &likelihood.one_copy) + unexplained,
            sum_over(&self.genotypes[1], &likelihood.one_copy) + unexplained,
            chromosomes_differ + chromosomes_alike + unexplained,
        ];
        // **Where the copies do not differ, a carrier is judged as a sample with one copy.** Carriers
        // share a haplotype, and so do the samples of an introgressed block that all have one copy:
        // to expect of the first the alleles the other carriers have, and of the second only the
        // cohort's frequencies, would take every shared haplotype for a duplication.
        //
        // **The extra copy is a chromosome of the population too**: it has the allele of the chromosome
        // it is on, or any other's, at the cohort's frequencies, the two as likely. With only the
        // first, the variants of a sample spoke against a duplication in every window, and over 400
        // windows outweighed twice the depth.
        let alike = |by_extra: &[[f32; 3]; 2], around: usize, on_both: bool| {
            let [reference, halves, alternative] = likelihood.one_copy;
            let either = if on_both {
                halves
            } else {
                0.5 * (by_extra[0][1] + by_extra[1][1])
            };
            let genotypes = &self.genotypes[around];
            let own = sum_over(genotypes, &[reference, either, alternative]);
            let any = q * sum_over(genotypes, &by_extra[0]) + p * sum_over(genotypes, &by_extra[1]);
            share_alike * 0.5 * (own + any)
        };
        let alike_in_patch = |by_extra: &[[f32; 3]; 2], around: usize| {
            let either = 0.5 * (by_extra[0][1] + by_extra[1][1]);
            let [reference, _, alternative] = likelihood.one_copy;
            share_alike * sum_over(&self.genotypes[around], &[reference, either, alternative])
        };
        // **And where they do, only the chance that its own copy has the other allele is counted**, even if
        // the other carriers all have it. The chance that both have the same allele is left out, and not
        // given to any other state, so the chances do not add up to 1: with reads that say nothing a
        // duplication gets 0.88 of its likelihood in inbred genome and 0.82 in the rest, and 0.55 and
        // 0.33 with 5 known carriers. That is a loss of up to 1.1 in the logarithm at each common variant,
        // whatever the reads.
        //
        // It is kept because it stands for something the model lacks, a haplotype that several samples
        // share homozygous: at three reads a homozygous alternative passes for an alternative copy beside
        // another with the reference. Counted, the chance left out finds 27 more of the 162 planted
        // carriers in an outbred cohort at 3 reads (148 for 121), and calls 1.0 of the 5.9 Mb of
        // homozygous introgressed blocks of an inbred one duplicated, for none. The way out would be to
        // make that haplotype a state of the place (`doc/devel/todo.md`, topic 20).
        let differing = |by_extra: &[[f32; 3]; 2], around: usize| {
            let genotypes = &self.genotypes[around];
            let mut values = arrangement_likelihoods(by_extra, genotypes);
            values[REFERENCE_EXTRA_ALTERNATIVE] *= genotypes[0];
            values[ALTERNATIVE_EXTRA_REFERENCE] *= genotypes[2];
            self.where_copies_differ(&values)
        };
        let (mut differ, mut all) = (0.0, 0.0);
        let duplicated = std::array::from_fn(|around| {
            std::array::from_fn(|kind| {
                let by_extra = &likelihood.duplicated[kind];
                let on_both = COPIES_BY_KIND[kind] > 3;
                let differing = differing(by_extra, around);
                let total = differing + alike(by_extra, around, on_both);
                differ += differing;
                all += total;
                total + unexplained
            })
        });
        let patch = std::array::from_fn(|around| {
            likelihood
                .patch_at
                .each_ref()
                .map(|at| differing(at, around) + alike_in_patch(at, around) + unexplained)
        });
        let fixed_alternative = EXTRA_ALTERNATIVE
            .iter()
            .map(|&arrangement| self.arrangements[arrangement])
            .sum::<f64>()
            * f64::from(likelihood.one_copy[2]);
        let fixed = fixed_alternative
            + unexplained
            + [
                VARIES_EXTRA_REFERENCE,
                ALTERNATIVE_EXTRA_REFERENCE,
                ALL_REFERENCE,
            ]
            .iter()
            .map(|&arrangement| self.arrangements[arrangement])
            .sum::<f64>()
                * f64::from(likelihood.one_copy[0]);
        SiteJudgement {
            distant_in_random: chromosomes_differ
                + share_alike * sum_over(&self.genotypes[1], &likelihood.one_copy)
                + unexplained,
            fixed,
            fixed_differs: fixed_alternative / fixed,
            unheralded: self.unheralded,
            patch,
            one_copy,
            duplicated,
            false_heterozygote: false_heterozygote / one_copy[0],
            chromosomes_differ: chromosomes_differ / one_copy[2],
            copies_differ: differ / all.max(f64::MIN_POSITIVE),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::read_split::{ReadLikelihoodTable, capped_reads};
    use super::*;

    const RATES: SiteRates = SiteRates {
        diversity: 1e-3,
        copy_divergence: 0.01,
        false_heterozygote: 0.0,
        own_copy_share: 0.1,
    };
    const EVERYTHING_SEEN: SeenShare = SeenShare {
        covered: 1.0,
        revealed: 1.0,
    };

    fn in_state(state: usize) -> RoundedStates {
        let mut states: RoundedStates = [0; super::super::chain::STATES];
        states[state] = 255;
        states
    }

    /// What samples without the site's alternative allele, and some with it, teach of its frequency.
    fn chromosomes(alternative: f64, all: f64) -> SiteSums {
        SiteSums {
            alternative: whole(alternative),
            chromosomes: whole(all),
            ..SiteSums::default()
        }
    }

    /// A site's expectation from `others`, and the judgement of these reads.
    fn judge(others: &SiteSums, reference: f64, alternative: f64) -> SiteJudgement {
        let table = ReadLikelihoodTable::new();
        SiteExpectation::from_the_others(others, &SiteSums::default(), &RATES)
            .judge(table.of(capped_reads(reference, alternative)), &RATES)
    }

    fn window_of(states: &RoundedStates, before: &RoundedStates, depth: f64) -> WindowSums {
        window_part(
            states,
            Some(before),
            EVERYTHING_SEEN,
            depth,
            0.0,
            None,
            [1.0; 3],
        )
    }

    #[test]
    fn an_alleles_frequency_is_its_share_of_the_chromosomes() {
        let frequency = chromosomes(10.0, 20.0).frequency(1e-3);
        assert!((frequency - 0.5).abs() < 0.03, "{frequency}");
    }

    /// **The three things a window can hold and its holding none add up to 1**: with samples that say
    /// nothing, the next one carries each as often as it was known to beforehand.
    #[test]
    fn samples_that_say_nothing_leave_what_was_known_beforehand() {
        let mut all = WindowSums::default();
        for _ in 0..5 {
            all.add(&window_of(&in_state(INBRED), &in_state(INBRED), 1.0));
        }
        let mean_share = CARRIER_SHARES.iter().sum::<f64>() / CARRIER_SHARES.len() as f64;
        for carried in all.carried_by_the_next(0.2) {
            assert!((carried - 0.2 * mean_share).abs() < 1e-6, "{carried}");
        }
    }

    /// **A few samples say as much of the depth a place gives everybody as their own scatter allows**:
    /// one that is twice as deep, where a sample's own scatter is 9 times the shared, a tenth more. And
    /// however little the others have there, a place is taken to give two fifths of the usual depth.
    #[test]
    fn a_places_depth_is_drawn_to_the_usual_one() {
        let one = window_of(&in_state(INBRED), &in_state(INBRED), 2.0);
        assert!((one.shared_depth(9.0) - 1.1).abs() < 1e-5);
        let mut all = WindowSums::default();
        for _ in 0..50 {
            all.add(&window_of(&in_state(INBRED), &in_state(INBRED), 0.02));
        }
        assert_eq!(all.shared_depth(1.0), LEAST_SHARED_DEPTH);
    }

    /// **A collapsed repeat of one sample says no more of the place than twice the depth would**, and a
    /// sample that has the place duplicated says nothing.
    #[test]
    fn what_one_sample_says_of_a_places_depth_has_a_limit() {
        let shared = |state: usize, depth: f64| {
            window_of(&in_state(state), &in_state(state), depth).shared_depth(1.0)
        };
        assert_eq!(shared(INBRED, 40.0), shared(INBRED, 2.0));
        assert_eq!(shared(DUPLICATED_IN_INBRED, 2.0), 1.0);
    }

    #[test]
    fn a_duplication_starts_in_its_first_window_and_ends_after_its_last() {
        let (one_copy, duplicated) = (in_state(INBRED), in_state(DUPLICATED_IN_INBRED));
        let ends_of = |now, before| {
            let part = window_of(now, before, 1.0);
            [real(part.starts), real(part.ends)]
        };
        assert_eq!(ends_of(&duplicated, &one_copy), [1.0, 0.0]);
        assert_eq!(ends_of(&duplicated, &duplicated), [0.0, 0.0]);
        assert_eq!(ends_of(&one_copy, &duplicated), [0.0, 1.0]);
    }

    /// **Inbreeding leaves a few heterozygotes**: in inbred genome, as many as the share of its genotypes
    /// that are two draws.
    #[test]
    fn a_heterozygote_is_rare_in_inbred_genome_and_not_impossible() {
        let judged = judge(&chromosomes(20.0, 40.0), 10.0, 10.0);
        let over_outbred = judged.one_copy[0] / judged.one_copy[1];
        let expected = 1.0 - AUTOZYGOUS_COEFFICIENT;
        assert!(
            (over_outbred / expected - 1.0).abs() < 0.05,
            "{over_outbred} {expected}"
        );
    }

    /// **One read of the alternative allele, where half of the chromosomes have it, is an alternative
    /// homozygote in inbred genome, and a heterozygote or one elsewhere**: one chromosome of one, or one
    /// and a half of two.
    #[test]
    fn alleles_are_counted_by_what_the_genome_around_lets_them_be() {
        let table = ReadLikelihoodTable::new();
        let counted = |state: usize| {
            let part = site_part(&in_state(state), [0, 1], table.of([0, 1]), 0.5);
            [real(part.alternative), real(part.chromosomes)]
        };
        let [alternative, chromosomes] = counted(INBRED);
        assert!(alternative > 0.97 && chromosomes == 1.0, "{alternative}");
        let [alternative, chromosomes] = counted(RANDOM);
        assert!((alternative - 1.5).abs() < 0.02 && chromosomes == 2.0);
    }

    /// **A sample is judged by the others' alleles and not by its own**: a heterozygote that nobody else
    /// has is as surprising whatever the sample put in the sums.
    #[test]
    fn a_samples_own_alleles_do_not_enter_what_is_expected_of_it() {
        let others = chromosomes(0.0, 20.0);
        let own = chromosomes(1.0, 2.0);
        let mut all = others;
        all.add(&own);
        let table = ReadLikelihoodTable::new();
        let reads = table.of([10, 10]);
        let [with_its_own, without] =
            [(all, own), (others, SiteSums::default())].map(|(all, own)| {
                SiteExpectation::from_the_others(&all, &own, &RATES)
                    .judge(reads, &RATES)
                    .one_copy
            });
        assert_eq!(with_its_own, without);
    }

    /// **Copies differ as often as the cohort's copies do**, 1 base in 100, where nothing else is known.
    #[test]
    fn copies_seldom_differ_where_nobody_shows_it() {
        let judged = judge(&chromosomes(0.0, 40.0), 0.0, 0.0);
        assert!(judged.copies_differ < 0.02, "{}", judged.copies_differ);
    }

    /// **A carrier's copies may differ where the other carriers' do not**, 1 in 10 being its own, so that
    /// one site does not take it from them: as often as copies differ, halved and times that share.
    #[test]
    fn a_carrier_can_have_a_copy_that_the_others_do_not() {
        let mut others = chromosomes(0.0, 40.0);
        others.arrangements = [whole(-40.0); ARRANGEMENTS - 1];
        let judged = judge(&others, 20.0, 20.0);
        // Four copies, the extra ones alternative.
        let duplicated = judged.duplicated[0][1];
        let expected = 0.1 * 0.01;
        assert!(
            duplicated > 0.5 * expected && duplicated < 2.0 * expected,
            "{duplicated}"
        );
    }

    /// **A sample homozygous for the alternative where the others' distant chromosome has it, has that
    /// chromosome on both sides**: as good an explanation as there is.
    #[test]
    fn a_distant_block_on_both_sides_is_homozygous_for_its_alleles() {
        let mut others = chromosomes(0.0, 40.0);
        others.arrangements[REFERENCE_EXTRA_ALTERNATIVE] = whole(60.0);
        let judged = judge(&others, 0.0, 20.0);
        assert!(judged.fixed > 0.5, "{}", judged.fixed);
        assert!(judged.fixed > 100.0 * judged.one_copy[0]);
    }

    /// **Half of the reads speak against three copies at a variant of the population**: two copies with
    /// one allele and one with the other show it in a third of the reads, or in two.
    #[test]
    fn even_reads_speak_against_three_copies() {
        let judged = judge(&chromosomes(20.0, 40.0), 60.0, 60.0);
        let three = COPIES_BY_KIND.iter().position(|&copies| copies == 3);
        let three = judged.duplicated[1][three.expect("three copies are a kind")];
        let over_two = three / judged.one_copy[1];
        assert!(over_two < 0.2, "{over_two}");
    }

    /// **With reads that say nothing, a duplication is less likely at a common variant**, and the less so
    /// where carriers are known to differ: the chance that both copies have the same allele is left out.
    #[test]
    fn the_chance_that_both_copies_have_one_allele_is_left_out() {
        let over_one_copy = |carriers: f64| {
            let mut others = chromosomes(20.0, 40.0);
            others.arrangements[REFERENCE_EXTRA_ALTERNATIVE] = whole(3.0 * carriers);
            let judged = judge(&others, 0.0, 0.0);
            judged.duplicated[1][0] / judged.one_copy[1]
        };
        let (unknown, known) = (over_one_copy(0.0), over_one_copy(5.0));
        assert!(unknown < 1.0, "{unknown}");
        // A non-inbred sample is a reference homozygote one time in four.
        assert!((known - 0.25).abs() < 0.1, "{known}");
    }
}
