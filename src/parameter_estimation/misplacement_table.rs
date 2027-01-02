//! **The misplacement table: how often a read of each class was placed here from another copy the
//! reference holds**, fitted for each read group without a truth set (`doc/devel/ng/spec/read_stray.md`
//! §3).
//!
//! # The model
//!
//! At each biallelic SNP site the sample's genotype is unknown: reference homozygote (RR),
//! heterozygote (RA) or alternative homozygote (AA). A read of class `k` was misplaced with chance
//! `m_k`; otherwise it shows its genotype's allele, wrong with its base error `e`:
//!
//! ```text
//! P(base | g)  =  (1 − m_k) · own_g(base)  +  m_k · stray_g(base)
//!
//! own_RR: reference 1 − e, alternative e/3      own_AA: reference e/3, alternative 1 − e
//! own_RA: alternative and reference alike: half of 1 − e, half of e/3
//! stray:  at AA the reference; at RR the alternative with chance v_RR; at RA with chance 1/2
//! ```
//!
//! A misplaced read shows the reference base at an alternative homozygote because the other copy
//! usually carries the reference base where this sample's copy has changed. That is what makes
//! `m_k` measurable: its reads at AA sites showing the reference beyond their base errors, and
//! **only there is it learned**: each round counts a class's misplaced reads under AA and divides
//! by the reads AA holds (spec §3.3, amended 2026-12-14).
//!
//! **A heterozygote shows the alternative in half its reads, and this is stated, not fitted**
//! ([`HETEROZYGOTE_ALTERNATIVE_SHARE`]; spec §3.3, amended 2026-12-25). Until then the share was
//! fitted per class. A plant genome's collapsed repeats give thousands of sites whose alternative
//! is a tenth to a third of the reads; the fitted share followed them down to 0.1, and the
//! genotype left nearest a true heterozygote was AA with a high rate. The rate rose to hold the
//! heterozygotes, and calling then read each of them as an alternative homozygote with half its
//! reads misplaced (`doc/devel/reports/misplaced_reads_and_heterozygotes_2026-12-25.md`).
//!
//! `v_RR` is fitted. The fit goes in rounds over the sites, the genotype weights shared over sites
//! ([`SitePrior::Shared`]) or given per site by the other samples ([`SitePrior::Settled`]). The
//! weights and `v_RR` take the expectation–maximisation step of the likelihood of all the reads;
//! the rates take theirs from the AA genotype only, so the rounds do not climb that likelihood and
//! are stopped when the numbers stop moving (`fit_within_rounds`).
//!
//! # One genotype a sample, one set of rates a read group
//!
//! A sample may be spread over several read groups, and lanes do differ, so each has rates of its
//! own. The genotype of a site is the sample's: it is decided from the reads of all its read groups,
//! each at its own rate, and each read group then counts its own misplaced reads under it.
//!
//! # Two fits for a deep sample
//!
//! [`fit_own_reads`] measures the floor first, **at the sites where every read has the top MAPQ**,
//! and then the other classes' rates at every site with the floor's class held at what the first
//! fit gave it. Reads from another individual are the same share of the reads at every site; reads
//! of a collapsed repeat are not, and most of its sites also hold reads the aligner was unsure of.
//!
//! Prototype: `tmp/rs/em_fit.py`; measurements: `read_stray_phase1_2026-12-13.md` §3.8.
//!
//! # From fitted rates to the table
//!
//! [`table_of`] turns one read group's fit, with its sample's other read groups' fits, into the
//! table calling reads (spec §3.2, §3.3):
//!
//! - **the floor** `φ` is the fitted rate of the top MAPQ class with its mate in place (unpaired,
//!   for a single-end read group), at a deep sample's sites whose reads all have the top MAPQ:
//!   misreads are already in `own`, so what is left at the top class is foreign reads and the
//!   sample's own differences from the genotype it was fitted against, the same at every MAPQ;
//! - every other class's chance is its fitted rate less `φ`, and **never below the aligner's own
//!   stated value** at the class's middle MAPQ; the top class with its mate in place keeps the
//!   stated value;
//! - a class with fewer than [`MIN_CLASS_READS`] reads borrows the rate of the same class over the
//!   sample's read groups, then of its MAPQ class over every mate placement; failing both it is
//!   absent.
//!
//! # Classes
//!
//! A class is an index: its MAPQ part times [`PLACEMENTS`] plus its mate placement, the MAPQ part
//! the band number (MAPQ / 10) below the read group's top MAPQ and [`TOP_MAPQ_PART`] at it
//! (`crate::read::read_class`).

use crate::float;

/// Mate placements per MAPQ part: in place, elsewhere, unpaired (`MatePlacement::index`).
pub const PLACEMENTS: usize = 3;

/// The MAPQ part of the top class.
pub const TOP_MAPQ_PART: usize = 26;

/// How many class indices there are, the same number as `ReadClassCode::COUNT`.
pub const CLASSES: usize = (TOP_MAPQ_PART + 1) * PLACEMENTS;

/// The placement index of a read whose mate is in place.
pub const IN_PLACE: usize = 0;

/// The placement index of a read from a single-end library.
pub const UNPAIRED: usize = 2;

/// **The fewest reads a class needs at the fit's sites to keep its own rate** (spec §3.2).
pub const MIN_CLASS_READS: f64 = 100.0;

/// **The most rounds a fit runs.** A fit that reaches it has not converged
/// ([`ReadGroupFit::converged`] is false), and `estimate-parameters` says so in its log.
pub const MAX_ROUNDS: usize = 300;

/// **The fit has converged when a round moved none of its numbers by more
/// than this** ([`FittedNumbers::largest_change_to`]): a class's rate by this share of itself,
/// any other by this much. One part in 10,000 of a rate is 0.0004 Phred.
///
/// It was chosen from the size of the rounds' moves on real sites, before any call was made with
/// the result (`doc/devel/reports/misplacement_fit_stop_rule_2026-12-25.md` §3).
pub const CONVERGED_CHANGE: f64 = 1e-4;

/// **The share of a heterozygote's reads that show the alternative**: it carries one copy of each
/// allele. Stated and not fitted (module documentation). Reference bias lowers the share a little
/// in the low MAPQ classes; a heterozygote with fewer alternative reads than half is further from
/// the alternative homozygote, not nearer, so it still teaches no rate.
pub const HETEROZYGOTE_ALTERNATIVE_SHARE: f64 = 0.5;

/// The rate every class starts a fit from, as the prototype did.
const START_RATE: f64 = 1e-3;

/// **The second start of the floor's fit** ([`fit_own_reads`]): halfway between no misplaced read
/// and the half at which an alternative homozygote would look like a heterozygote. A floor the
/// reads determine is reached from both starts.
const HIGH_START_RATE: f64 = 0.25;

/// **How far apart, in Phred, the floors from the two starts may end** for the floor to count as
/// determined by the reads: the accuracy the fit is known to (spec §3.3).
pub const FLOOR_STARTS_AGREE_WITHIN_PHRED: f64 = 1.0;

/// Fitted rates are kept within these, as the prototype kept them.
const RATE_BOUNDS: (f64, f64) = (1e-7, 0.9);

/// The class index of MAPQ part `mapq_part` and placement `placement`.
#[must_use]
pub fn class_index(mapq_part: usize, placement: usize) -> usize {
    mapq_part * PLACEMENTS + placement
}

/// The MAPQ part of class index `class`.
#[must_use]
pub fn mapq_part_of(class: usize) -> usize {
    class / PLACEMENTS
}

/// The mate placement of class index `class`.
#[must_use]
pub fn placement_of(class: usize) -> usize {
    class % PLACEMENTS
}

/// **One class's reads at one site**: how many showed the reference and how many the alternative,
/// and their mean base error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClassReads {
    /// The class index ([`class_index`]).
    pub class: usize,
    pub reference: u32,
    pub alternative: u32,
    /// The reads' base error, as a probability: the observation's geometric mean.
    pub error: f64,
}

/// **What the site's genotype is believed to be before its reads are counted.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SitePrior {
    /// The genotype weights fitted over all the read group's sites: a deep sample's own reads.
    Shared,
    /// Given by the other samples: RR, RA, AA, summing to one (spec §3.3, settled sites).
    Settled([f64; 3]),
}

/// **One site of the fit**: its prior and all the sample's reads there, by read group and class.
///
/// The genotype is the sample's, so every read group's reads are at the site together; each
/// teaches its own read group's rates.
#[derive(Debug, Clone, PartialEq)]
pub struct FitSite {
    pub prior: SitePrior,
    /// Each entry's read group, by its place among the sample's read groups, and its reads. By
    /// read group, then class.
    pub reads: Vec<(usize, ClassReads)>,
    /// How many sites this one stands for: 1, or more where the sites were sampled
    /// ([`SiteSample`]).
    pub weight: f64,
}

impl FitSite {
    /// The reads of the site showing the reference and those showing the alternative, over every
    /// read group and class.
    #[must_use]
    pub fn reads_by_allele(&self) -> (u32, u32) {
        self.reads
            .iter()
            .fold((0, 0), |(reference, alternative), (_, r)| {
                (reference + r.reference, alternative + r.alternative)
            })
    }
}

/// **One read group of a sample, as the sample's fit needs it.**
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadGroupToFit {
    /// The mapping qualities its reads span.
    pub mapqs: MapqSpan,
    /// Whether its floor's class is the one with the mate in place, or the unpaired one.
    pub paired: bool,
}

impl ReadGroupToFit {
    /// The class its floor is read at.
    fn floor_class(self) -> usize {
        class_index(TOP_MAPQ_PART, floor_placement(self.paired))
    }
}

/// Where class `class` of the sample's read group `group` stands in the fit's vectors: each read
/// group has a rate for every class of its own.
fn slot(group: usize, class: usize) -> usize {
    group * CLASSES + class
}

/// **One class's fitted rate**, with the reads it rests on.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ClassFit {
    /// Reads of the class the AA genotype holds at the fit's sites: each site's reads of this read
    /// group times the site's AA posterior, the reads `m_k` is learned from.
    pub reads: f64,
    /// Of those, how many the fit expects were misplaced.
    pub misplaced: f64,
    /// `misplaced / reads`, within the fit's bounds; 0 where the class has no reads.
    pub rate: f64,
    /// **The reads the class was actually seen in**: [`reads`](Self::reads) without the sites'
    /// sampling weights. The rate is a ratio of weighted counts, but how much evidence it rests
    /// on is this count, and [`MIN_CLASS_READS`] is compared with it. Compared with the weighted
    /// count, a class seen in two reads at sites that each stand for 64 passed the bar of 100 and
    /// kept a rate of its own, fitted at about one half (review 2026-12-20, finding 3).
    pub reads_seen: f64,
}

/// **One read group's fit.**
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupFit {
    /// Per class index.
    pub classes: Vec<ClassFit>,
    /// **The floor, where it was measured apart from the classes**: a deep sample's
    /// ([`fit_own_reads`]). `None` for a fit whose floor is its top class's rate.
    pub floor: Option<MeasuredFloor>,
    /// `v_RR`, the chance a misplaced read shows the alternative at a reference homozygote.
    pub stray_alternative: f64,
    /// The genotype weights RR, RA, AA over the [`SitePrior::Shared`] sites. These and `v_RR` are
    /// the sample's: every read group fitted with it has the same.
    pub genotype_weights: [f64; 3],
    /// The fit's sites that hold a read of this read group.
    pub sites: usize,
    /// The rounds the fit ran; 0 for rates counted in closed form ([`SettledTally::fit`]).
    pub rounds: usize,
    /// **Whether the fit stopped because its numbers had stopped moving** ([`CONVERGED_CHANGE`]),
    /// and not because it reached [`MAX_ROUNDS`].
    pub converged: bool,
    /// **The log-likelihood of all the reads under the numbers returned**: each site's reads
    /// summed over its three genotypes, times the site's weight. **The fit does not maximise it,
    /// and its rounds can lower it** (`fit_within_rounds`): the rates are set from the alternative
    /// homozygotes alone. It describes the fit; it does not measure how good it is. 0 for rates
    /// counted in closed form.
    pub ln_likelihood: f64,
}

/// **A deep read group's floor, fitted at the sites whose reads all have the top MAPQ**
/// ([`fit_own_reads`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeasuredFloor {
    /// The top class with its mate in place, or unpaired for a single-end read group.
    pub class: ClassFit,
    /// The rate the same fit ends at when it starts from [`HIGH_START_RATE`].
    pub rate_from_the_high_start: f64,
    /// The sites the fit read that hold a read of this read group.
    pub sites: usize,
}

/// **Why a fitted floor is not believed** ([`MeasuredFloor::doubt`]). Calling must not use such a
/// floor: the read group keeps the aligner's stated values and gets no foreign share.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FloorDoubt {
    /// The two starts ended apart: the reads do not decide between two floors.
    TheStartsDisagree { low: f64, high: f64 },
    /// The foreign share it stands for is a half or more: most of the reads would be another
    /// individual's, and an alternative homozygote could not be told from a heterozygote.
    MostReadsWouldBeForeign { floor: f64, share: f64 },
}

impl std::fmt::Display for FloorDoubt {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FloorDoubt::TheStartsDisagree { low, high } => write!(
                f,
                "the fit ends at a floor of {low:.2e} from a low start and of {high:.2e} from a \
                 high one, so the reads do not decide it"
            ),
            FloorDoubt::MostReadsWouldBeForeign { floor, share } => write!(
                f,
                "a floor of {floor:.2e} stands for {share:.2} of the reads coming from another \
                 individual, a half or more"
            ),
        }
    }
}

impl MeasuredFloor {
    /// **Whether the floor may be used, at the sample's `E[1 − p]`**, and if not, why. A floor
    /// resting on fewer than [`MIN_CLASS_READS`] reads is not judged: it is absent already.
    #[must_use]
    pub fn doubt(&self, expected_reference_in_foreign: f64) -> Option<FloorDoubt> {
        if self.class.reads_seen < MIN_CLASS_READS {
            return None;
        }
        let (low, high) = (self.class.rate, self.rate_from_the_high_start);
        let apart = 10.0 * float::log10(high.max(RATE_BOUNDS.0) / low.max(RATE_BOUNDS.0)).abs();
        // Rates under one in a million are all "none": no read group holds the reads to tell them
        // apart, and a Phred between them is not a disagreement.
        if apart > FLOOR_STARTS_AGREE_WITHIN_PHRED && low.max(high) > 1e-6 {
            return Some(FloorDoubt::TheStartsDisagree { low, high });
        }
        let share = low / expected_reference_in_foreign.max(1e-12);
        (share >= 0.5).then_some(FloorDoubt::MostReadsWouldBeForeign { floor: low, share })
    }
}

/// [`fit_within_rounds`] with a run's round cap and start rate and no class held: what the tests
/// call.
#[cfg(test)]
#[must_use]
pub fn fit_read_group(sites: &[FitSite]) -> ReadGroupFit {
    only(fit_within_rounds(sites, 1, MAX_ROUNDS, START_RATE, &[]))
}

/// The fit of a sample of one read group.
#[cfg(test)]
fn only(mut fits: Vec<ReadGroupFit>) -> ReadGroupFit {
    assert_eq!(fits.len(), 1, "the sample has one read group");
    fits.remove(0)
}

/// A site's reads where the sample has one read group.
#[cfg(test)]
#[must_use]
pub fn in_one_read_group(reads: Vec<ClassReads>) -> Vec<(usize, ClassReads)> {
    reads.into_iter().map(|r| (0, r)).collect()
}

/// [`fit_own_reads`] for a sample of one read group: what most tests call.
#[cfg(test)]
#[must_use]
pub fn fit_one_read_group(
    sites: &[FitSite],
    mapqs: MapqSpan,
    paired: bool,
    reference_in_foreign: f64,
) -> ReadGroupFit {
    only(fit_own_reads(
        sites,
        &[ReadGroupToFit { mapqs, paired }],
        reference_in_foreign,
    ))
}

/// **Fit one sample's misplacement rates, each read group's its own** (module documentation), one
/// [`ReadGroupFit`] a read group.
///
/// Sites with no reads are ignored. With no sites the fit has no reads in any class, so every
/// class is absent downstream.
///
/// # What a round does
///
/// A round works out, under the numbers it starts from, each site's genotype probabilities and
/// each read's chance of having been misplaced ([`RoundCounts::count`]), and then sets every
/// fitted number to the value those counts give it ([`FittedNumbers::updated_from`]):
///
/// - **the genotype weights and `v_RR`** take the expectation–maximisation step
///   of the likelihood of all the reads. Taken alone, with the rates held, such a step never
///   lowers that likelihood;
/// - **a class's rate `m_k`** is its misplaced reads counted under the alternative homozygote
///   over the reads that genotype holds (spec §3.3, amended 2026-12-14). That is the same step
///   taken on the AA share of the reads only: what the reads at RR and RA sites say about `m_k`
///   is left out on purpose.
///
/// **So the rounds do not climb one quantity, and the log-likelihood of all the reads can fall
/// from one round to the next.** A rate set from the AA sites can make the reads at the other
/// sites less probable than they were, until `v_RR` and the weights follow it over the next
/// rounds. Five sites settled on AA with 20 reference reads in 200 and five settled on RR with 8
/// alternative reads in 200: the rate goes from its start of 0.001 to 0.099 in the first round,
/// and the log-likelihood goes −888.6, −517.4, −518.7.
///
/// **Where the rounds come to rest** is the point the spec describes: each rate agrees with the
/// reference reads its class shows at the sites believed AA, and the other numbers are the best
/// fit of all the reads given those rates. It is not the maximum of the likelihood of all the
/// reads, which would move the rates to explain RR and RA sites too.
///
/// # When it stops
///
/// When a round moves none of its numbers by more than [`CONVERGED_CHANGE`]
/// ([`FittedNumbers::largest_change_to`]), or after `most_rounds` rounds, with
/// [`ReadGroupFit::converged`] false. The log-likelihood plays no part. Until 2026-12-25 the fit stopped when the log-likelihood gained less than 1 part in 10
/// million in a round, which a fall always does: the fit above stopped after its third round
/// with `v_RR` at 0.898, where its rounds come to rest at 0.394
/// (`doc/devel/reports/misplacement_fit_stop_rule_2026-12-25.md`).
///
/// # Its arguments
///
/// `read_groups` is how many read groups the sample has, `most_rounds` the round cap
/// ([`MAX_ROUNDS`] in a run), `start_rate` the rate every class starts from, and `held` the rates
/// that are **held**, each with its [`slot`]: the class is scored at that rate and never relearned.
fn fit_within_rounds(
    sites: &[FitSite],
    read_groups: usize,
    most_rounds: usize,
    start_rate: f64,
    held: &[(usize, f64)],
) -> Vec<ReadGroupFit> {
    let mut numbers = FittedNumbers::at_the_start(start_rate, read_groups);
    for &(slot, rate) in held {
        numbers.rate[slot] = rate;
    }
    let mut counts = RoundCounts::over(read_groups);
    let mut rounds = 0;
    let mut converged = false;
    // A fit with no site that has reads learns nothing, however many rounds it runs: every
    // class stays empty. Stopped after the first, it gives the same fit (review 2026-12-20,
    // finding 22).
    let any_reads = sites.iter().any(|site| !site.reads.is_empty());
    for round in 0..most_rounds {
        rounds = round + 1;
        counts.count(sites, &numbers);
        let mut next = numbers.updated_from(&counts);
        for &(slot, rate) in held {
            next.rate[slot] = rate;
        }
        let change = numbers.largest_change_to(&next);
        numbers = next;
        if !any_reads || change <= CONVERGED_CHANGE {
            converged = true;
            break;
        }
    }
    // The counts are the last round's, the ones the returned rates were set from, so a class's
    // rate is its `misplaced / reads` exactly (within the bounds), as [`pooled`] assumes; the
    // held class keeps the rate it was given.
    let classes: Vec<Vec<ClassFit>> = (0..read_groups)
        .map(|group| {
            (slot(group, 0)..slot(group + 1, 0))
                .map(|k| ClassFit {
                    reads: counts.aa_reads[k],
                    misplaced: counts.misplaced[k],
                    rate: if counts.aa_reads[k] > 0.0 {
                        numbers.rate[k]
                    } else {
                        0.0
                    },
                    reads_seen: counts.aa_reads_seen[k],
                })
                .collect()
        })
        .collect();
    // The log-likelihood of the numbers returned takes one more pass over the sites: the last
    // round's is that of the numbers it started from.
    counts.count(sites, &numbers);
    classes
        .into_iter()
        .zip(sites_with_reads_of(sites, read_groups))
        .map(|(classes, sites)| ReadGroupFit {
            classes,
            ln_likelihood: counts.ln_likelihood,
            floor: None,
            stray_alternative: numbers.stray,
            genotype_weights: numbers.weights,
            sites,
            rounds,
            converged,
        })
        .collect()
}

/// How many of `sites` hold a read of each of the sample's read groups.
fn sites_with_reads_of(sites: &[FitSite], read_groups: usize) -> Vec<usize> {
    let mut out = vec![0; read_groups];
    for site in sites {
        for entries in site.reads.chunk_by(|(a, _), (b, _)| a == b) {
            out[entries[0].0] += 1;
        }
    }
    out
}

/// **The numbers the fit moves**, as they stand between two rounds.
#[derive(Debug, Clone, PartialEq)]
struct FittedNumbers {
    /// `m_k`, per read group and class ([`slot`]).
    rate: Vec<f64>,
    /// `v_RR`.
    stray: f64,
    /// The genotype weights RR, RA, AA of the [`SitePrior::Shared`] sites.
    weights: [f64; 3],
}

impl FittedNumbers {
    /// Where a fit of `read_groups` read groups starts, every class at `rate`.
    fn at_the_start(rate: f64, read_groups: usize) -> Self {
        FittedNumbers {
            rate: vec![rate; slot(read_groups, 0)],
            stray: 0.5,
            weights: [0.2, 0.5, 0.3],
        }
    }

    /// **The numbers one round's counts give**, each within its bounds. A number whose counts
    /// are empty (a class no AA site holds a read of, a genotype no misplaced read is expected
    /// under) keeps its value.
    fn updated_from(&self, counts: &RoundCounts) -> Self {
        let mut next = self.clone();
        for k in 0..next.rate.len() {
            // **`m_k` is taught by the AA genotype alone** (spec §3.3, amended 2026-12-14).
            if counts.aa_reads[k] > 0.0 {
                next.rate[k] =
                    (counts.misplaced[k] / counts.aa_reads[k]).clamp(RATE_BOUNDS.0, RATE_BOUNDS.1);
            }
        }
        if counts.stray_reads > 0.0 {
            next.stray = (counts.stray_alternative / counts.stray_reads).clamp(1e-4, 1.0 - 1e-4);
        }
        let shared: f64 = counts.genotypes.iter().sum();
        if shared > 0.0 {
            next.weights = counts.genotypes.map(|w| (w / shared).max(1e-12));
        }
        next
    }

    /// **How far one round moved the fit from `self` to `next`: the largest move of any one of its
    /// numbers.** A rate's move is a share of the rate, because rates span 1 in 10 million to 9 in
    /// 10 and are used as Phred values, where equal ratios are equal steps. The genotype weights
    /// and `v_RR` are shares between 0 and 1, and their move is the plain difference.
    fn largest_change_to(&self, next: &Self) -> f64 {
        // Rates are never below `RATE_BOUNDS.0`, so the division is safe.
        let rates = self
            .rate
            .iter()
            .zip(&next.rate)
            .map(|(before, after)| (after - before).abs() / before)
            .fold(0.0, f64::max);
        let weights = self
            .weights
            .iter()
            .zip(&next.weights)
            .map(|(before, after)| (after - before).abs())
            .fold(0.0, f64::max);
        rates.max(weights).max((next.stray - self.stray).abs())
    }
}

/// **What one round counts over the sites, under the numbers it starts from**: the expected
/// reads behind each fitted number, and the log-likelihood of all the reads under those numbers.
/// Kept between rounds so its vectors are allocated once a fit.
struct RoundCounts {
    /// The log-likelihood of all the reads, each site times its weight.
    ln_likelihood: f64,
    /// Per read group and class ([`slot`]): the misplaced reads expected under AA.
    misplaced: Vec<f64>,
    /// The same: the reads the AA genotype holds, each site's reads times its AA posterior and
    /// its weight.
    aa_reads: Vec<f64>,
    /// The same without the sites' weights: what the class's rate rests on
    /// ([`ClassFit::reads_seen`]).
    aa_reads_seen: Vec<f64>,
    /// The posterior genotype counts RR, RA, AA over the [`SitePrior::Shared`] sites.
    genotypes: [f64; 3],
    /// Under RR: the misplaced reads that show the alternative.
    stray_alternative: f64,
    /// Under RR: the misplaced reads.
    stray_reads: f64,
}

impl RoundCounts {
    /// Nothing counted yet, for a sample of `read_groups` read groups.
    fn over(read_groups: usize) -> Self {
        let slots = slot(read_groups, 0);
        RoundCounts {
            ln_likelihood: 0.0,
            misplaced: vec![0.0; slots],
            aa_reads: vec![0.0; slots],
            aa_reads_seen: vec![0.0; slots],
            genotypes: [0.0; 3],
            stray_alternative: 0.0,
            stray_reads: 0.0,
        }
    }

    /// Count `sites` under `numbers`, replacing what was counted before.
    fn count(&mut self, sites: &[FitSite], numbers: &FittedNumbers) {
        self.ln_likelihood = 0.0;
        for counts in [
            &mut self.misplaced,
            &mut self.aa_reads,
            &mut self.aa_reads_seen,
        ] {
            counts.iter_mut().for_each(|count| *count = 0.0);
        }
        self.genotypes = [0.0; 3];
        self.stray_alternative = 0.0;
        self.stray_reads = 0.0;
        let stray = numbers.stray;
        let ln_weights = numbers.weights.map(float::ln);
        for site in sites {
            if site.reads.is_empty() {
                continue;
            }
            // ln P(reads | g) for each genotype, over the reads of every read group, each at its
            // own read group's rate.
            let mut ln_l = [0.0; 3];
            for (group, r) in &site.reads {
                let p = read_probabilities(r, numbers.rate[slot(*group, r.class)], stray);
                for g in 0..3 {
                    ln_l[g] += f64::from(r.reference) * float::ln(p[g].reference)
                        + f64::from(r.alternative) * float::ln(p[g].alternative);
                }
            }
            let ln_prior = match site.prior {
                SitePrior::Shared => ln_weights,
                SitePrior::Settled(prior) => prior.map(|p| float::ln(p.max(1e-300))),
            };
            let joint = [0, 1, 2].map(|g| ln_l[g] + ln_prior[g]);
            let top = joint.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let total = top + float::ln(joint.iter().map(|&j| float::exp(j - top)).sum::<f64>());
            self.ln_likelihood += site.weight * total;
            let posterior = joint.map(|j| float::exp(j - total));
            if matches!(site.prior, SitePrior::Shared) {
                for (sum, p) in self.genotypes.iter_mut().zip(posterior) {
                    *sum += site.weight * p;
                }
            }
            let aa_posterior_unweighted = posterior[2];
            let posterior = posterior.map(|p| site.weight * p);
            // The expected misplaced reads: at AA, which teaches the rates, and at RR, which
            // teaches what a misplaced read shows there. A heterozygote teaches nothing.
            for (group, r) in &site.reads {
                let k = slot(*group, r.class);
                let m = numbers.rate[k];
                let p = read_probabilities(r, m, stray);
                let of = |g: usize| {
                    let s = stray_of(g, stray);
                    let n_ref = posterior[g] * f64::from(r.reference);
                    let n_alt = posterior[g] * f64::from(r.alternative);
                    (
                        n_ref * (m * s.reference / p[g].reference),
                        n_alt * (m * s.alternative / p[g].alternative),
                        n_ref + n_alt,
                    )
                };
                let (reference, alternative, _) = of(0);
                self.stray_alternative += alternative;
                self.stray_reads += reference + alternative;
                let (reference, alternative, held) = of(2);
                self.misplaced[k] += reference + alternative;
                self.aa_reads[k] += held;
                self.aa_reads_seen[k] +=
                    aa_posterior_unweighted * f64::from(r.reference + r.alternative);
            }
        }
    }
}

#[derive(Clone, Copy)]
struct AlleleProbabilities {
    reference: f64,
    alternative: f64,
}

/// What a misplaced read shows at each genotype. At a heterozygote it shows either allele alike,
/// so a heterozygote looks the same whatever the rate ([`HETEROZYGOTE_ALTERNATIVE_SHARE`]).
fn stray_of(genotype: usize, stray: f64) -> AlleleProbabilities {
    let alternative = match genotype {
        0 => stray,
        1 => HETEROZYGOTE_ALTERNATIVE_SHARE,
        _ => 0.0,
    };
    AlleleProbabilities {
        reference: 1.0 - alternative,
        alternative,
    }
}

/// A read's chance of showing each allele under RR, RA and AA.
fn read_probabilities(r: &ClassReads, rate: f64, stray: f64) -> [AlleleProbabilities; 3] {
    let e = r.error;
    let share = HETEROZYGOTE_ALTERNATIVE_SHARE;
    let own = [
        AlleleProbabilities {
            reference: 1.0 - e,
            alternative: e / 3.0,
        },
        AlleleProbabilities {
            reference: (1.0 - share) * (1.0 - e) + share * e / 3.0,
            alternative: share * (1.0 - e) + (1.0 - share) * e / 3.0,
        },
        AlleleProbabilities {
            reference: e / 3.0,
            alternative: 1.0 - e,
        },
    ];
    [0, 1, 2].map(|g| {
        let s = stray_of(g, stray);
        AlleleProbabilities {
            // Floored so a read no genotype explains costs a large finite amount, not infinity.
            reference: ((1.0 - rate) * own[g].reference + rate * s.reference).max(1e-300),
            alternative: ((1.0 - rate) * own[g].alternative + rate * s.alternative).max(1e-300),
        }
    })
}

/// **Whether a settled site may teach the fit** (spec §3.3): not if two or more of the sample's reads
/// there disagree with the genotype it is settled on and they are 20 in 100 or more of them. A
/// misplacement rate does not produce such a share; a hidden duplication or a wrong settled
/// genotype does. **One read alone never sets a site aside**: at three reads a site, one misplaced
/// read is a third of it, and setting such sites aside removes exactly the reads the rate is
/// measured from (found building this, 2026-12-13: the planted 3x rates came out as zero). A site
/// settled on no genotype (no prior of 0.999 or more) is not a settled site at all.
///
/// `reads` are the sample's, of every read group: judged one read group at a time, as it was until
/// 2027-01-02, a duplication whose four reference reads fell in four read groups was never set
/// aside.
#[must_use]
pub fn settled_site_teaches<'a>(
    prior: [f64; 3],
    reads: impl IntoIterator<Item = &'a ClassReads>,
) -> bool {
    let (reference, alternative) = reads
        .into_iter()
        .fold((0, 0), |(reference, alternative), r| {
            (reference + r.reference, alternative + r.alternative)
        });
    let total = f64::from(reference + alternative);
    let disagreeing = if prior[2] >= SETTLED_PRIOR {
        f64::from(reference)
    } else if prior[0] >= SETTLED_PRIOR {
        f64::from(alternative)
    } else {
        return false;
    };
    total > 0.0 && (disagreeing < 2.0 || disagreeing < SET_ASIDE_SHARE * total)
}

/// **A deep sample's fit: each read group's floor first, then its other classes** (spec §3.3,
/// amended 2026-12-25 and 2027-01-02). One fit a read group, in the order of `read_groups`.
///
/// **A site's genotype is decided from all the sample's reads, and each read group is taught only
/// by its own.** A read group with two reads at a heterozygote shows one allele alone half the time,
/// and until 2027-01-02, when each read group was fitted apart, such sites passed for homozygotes
/// with misplaced reads
/// (`doc/devel/reports/reviews/sample_over_several_read_groups_2027-01-02.md`).
///
/// 1. **The floor** ([`MeasuredFloor`]) is fitted at the sites where every read of the sample has the
///    top MAPQ of its read group. A foreign read is as likely there as anywhere, so nothing it
///    measures is lost; a collapsed repeat's sites mostly hold reads of lower MAPQ too, and stay
///    out. It is fitted from two starting rates, and [`MeasuredFloor::doubt`] compares where they
///    end.
/// 2. **Every other class** is fitted at every site, each floor's class held at the rate of step 1
///    (at its stated chance where step 1 held fewer than [`MIN_CLASS_READS`] of its reads). So the
///    reads that decide a site's genotype are scored at a rate no collapsed repeat has raised.
///
/// Each fit sets aside the sites it finds improbable ([`fit_setting_sites_aside`]), at the
/// sample's `E[1 − p]`, `reference_in_foreign`: the chance that a foreign read shows the reference
/// where this sample carries the alternative on both copies (spec §5.2).
#[must_use]
pub fn fit_own_reads(
    sites: &[FitSite],
    read_groups: &[ReadGroupToFit],
    reference_in_foreign: f64,
) -> Vec<ReadGroupFit> {
    let at_the_top: Vec<FitSite> = sites
        .iter()
        .filter(|site| {
            site.reads
                .iter()
                .all(|(_, r)| mapq_part_of(r.class) == TOP_MAPQ_PART)
        })
        .cloned()
        .collect();
    let floors_from = |start_rate: f64| {
        fit_setting_sites_aside(&at_the_top, read_groups, reference_in_foreign, |kept| {
            fit_within_rounds(kept, read_groups.len(), MAX_ROUNDS, start_rate, &[])
        })
    };
    let low = floors_from(START_RATE);
    let high = floors_from(HIGH_START_RATE);
    let held: Vec<(usize, f64)> = read_groups
        .iter()
        .enumerate()
        .map(|(at, group)| {
            let class = group.floor_class();
            (
                slot(at, class),
                rate_to_judge_by(&low[at], class, group.mapqs),
            )
        })
        .collect();
    let mut fits = fit_setting_sites_aside(sites, read_groups, reference_in_foreign, |kept| {
        fit_within_rounds(kept, read_groups.len(), MAX_ROUNDS, START_RATE, &held)
    });
    for (((fit, low), high), group) in fits.iter_mut().zip(&low).zip(&high).zip(read_groups) {
        fit.converged &= low.converged;
        fit.floor = Some(MeasuredFloor {
            class: low.classes[group.floor_class()],
            rate_from_the_high_start: high.classes[group.floor_class()].rate,
            sites: low.sites,
        });
    }
    fits
}

/// The mate placement the floor is read at.
fn floor_placement(paired: bool) -> usize {
    if paired { IN_PLACE } else { UNPAIRED }
}

/// **A fit, with the sites its own rates find improbable set aside** (spec §3.3, amended
/// 2026-12-14). `fit_kept` fits the sites it is given. Fit on every site; set aside each site that looks homozygous for the
/// alternative (reference reads under [`SET_ASIDE_SHARE`] of it) yet holds two or more reference
/// reads, a count whose chance under the fitted rates is below [`SET_ASIDE_TAIL`]
/// ([`site_improbable_under_aa`]); refit, judging every site afresh against the new fit, until the
/// sites kept stop changing, at most [`SET_ASIDE_ROUNDS`] times.
///
/// **The test is against the fit, not a fixed share**, so it separates the two things a fixed share
/// cannot. A copy the reference lacks puts reference reads at a site far above the read group's
/// rates, and is set aside. Contamination raises the rates themselves, and the sites showing it
/// stay. Measured on HG002 30x mixed with HG003: a fixed 5 % share set aside the contaminated
/// sites, and the foreign share stopped near 1.4 % whatever the contamination.
///
/// **A site is judged as one where the other individual lacks the allele** (amended 2026-12-25).
/// The floor `φ` is an average over the alternative homozygotes: at some of them a foreign read
/// shows the reference always, at others never. Where it always does, the foreign share `s = φ /
/// E[1 − p]` of the reads show it, not `φ`. Judged at `φ`, those sites of a deep contaminated
/// sample were set aside as improbable, and the share came out low: at 200 reads a site and 10
/// foreign reads in 100, 4 in 100.
///
/// **The reads of a site are judged together, whatever read group each is of**, each expected to be
/// misplaced as often as its own read group's are.
fn fit_setting_sites_aside(
    sites: &[FitSite],
    read_groups: &[ReadGroupToFit],
    reference_in_foreign: f64,
    fit_kept: impl Fn(&[FitSite]) -> Vec<ReadGroupFit>,
) -> Vec<ReadGroupFit> {
    let mut fits = fit_kept(sites);
    let mut set_aside_before = 0;
    for _ in 0..SET_ASIDE_ROUNDS {
        let judges: Vec<ReadGroupJudge<'_>> = fits
            .iter()
            .zip(read_groups)
            .map(|(fit, group)| ReadGroupJudge::new(fit, *group, reference_in_foreign))
            .collect();
        let kept: Vec<FitSite> = sites
            .iter()
            .filter(|site| !site_improbable_under_aa(site, &judges))
            .cloned()
            .collect();
        let set_aside = sites.len() - kept.len();
        if set_aside == set_aside_before {
            break;
        }
        set_aside_before = set_aside;
        fits = fit_kept(&kept);
    }
    fits
}

/// **What one read group's reads at a site are judged with** ([`site_improbable_under_aa`]).
#[derive(Clone, Copy)]
struct ReadGroupJudge<'a> {
    fit: &'a ReadGroupFit,
    mapqs: MapqSpan,
    /// How much more often than `φ` a read shows the reference at a site where every foreign read
    /// does: `φ / E[1 − p] − φ`, the share capped at one half as [`foreign_share`] caps it.
    foreign_beyond_the_floor: f64,
}

impl<'a> ReadGroupJudge<'a> {
    fn new(fit: &'a ReadGroupFit, group: ReadGroupToFit, reference_in_foreign: f64) -> Self {
        let floor = rate_to_judge_by(fit, group.floor_class(), group.mapqs);
        Self {
            fit,
            mapqs: group.mapqs,
            foreign_beyond_the_floor: (foreign_share(floor, reference_in_foreign) - floor).max(0.0),
        }
    }
}

/// The rate class `class` is judged at: the fitted one, or the aligner's stated chance where the
/// fit holds fewer than [`MIN_CLASS_READS`] reads of it.
fn rate_to_judge_by(fit: &ReadGroupFit, class: usize, mapqs: MapqSpan) -> f64 {
    let of_class = fit.classes[class];
    if of_class.reads_seen >= MIN_CLASS_READS {
        of_class.rate
    } else {
        stated_chance(mapq_part_of(class), mapqs)
    }
}

/// **Whether a site that looks homozygous for the alternative shows more reference reads than its
/// read groups' fits allow**: two or more, under [`SET_ASIDE_SHARE`] of its reads, and the chance of
/// that many or more below [`SET_ASIDE_TAIL`]. The count expected at an AA site is each read's class
/// rate in its own read group, plus that read group's `foreign_beyond_the_floor`, plus a third of
/// its base error, summed; a class the fit holds fewer than [`MIN_CLASS_READS`] reads of counts at
/// its stated chance. The tail is Poisson in that sum. `judges` is one a read group of the sample.
fn site_improbable_under_aa(site: &FitSite, judges: &[ReadGroupJudge<'_>]) -> bool {
    let (reference, alternative) = site.reads_by_allele();
    let total = f64::from(reference + alternative);
    if reference < 2 || f64::from(reference) >= SET_ASIDE_SHARE * total {
        return false;
    }
    let expected: f64 = site
        .reads
        .iter()
        .map(|(group, r)| {
            let judge = &judges[*group];
            let rate =
                rate_to_judge_by(judge.fit, r.class, judge.mapqs) + judge.foreign_beyond_the_floor;
            f64::from(r.reference + r.alternative) * (rate + r.error / 3.0)
        })
        .sum();
    poisson_at_least(reference, expected) < SET_ASIDE_TAIL
}

/// `P(X ≥ k)` for `X` Poisson with mean `mean`: summed from `k` up where `k` is above the mean, and
/// one minus the terms below `k` where it is not.
fn poisson_at_least(k: u32, mean: f64) -> f64 {
    if mean <= 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    let ln_mean = float::ln(mean);
    let term_at = |i: u32| {
        float::exp(-mean + f64::from(i) * ln_mean - crate::genetics::lgamma(f64::from(i) + 1.0))
    };
    // **At or below the mean, one minus the terms below `k`.** Summed from `k` up, the terms rise
    // to the mode before they fall, and 200 of them stop short of it at a deep site: at a mean of
    // 600 the sum from 300 gave about 2 in 100,000 where the answer is about 1, and a site with
    // half the reference reads its class rate predicts was set aside as improbable (review
    // 2026-12-20, finding 8).
    if f64::from(k) <= mean {
        let below: f64 = (0..k).map(term_at).sum();
        return (1.0 - below).clamp(0.0, 1.0);
    }
    // Above the mean the terms only fall, slowly just above a deep mean: ten of its standard
    // deviations past `k` leave nothing a tail of 1e-3 could notice.
    let span = 200 + mean.sqrt().ceil() as u32 * 10;
    let mut total = 0.0;
    for i in k..k.saturating_add(span) {
        let term = term_at(i);
        total += term;
        if term < total * 1e-12 {
            break;
        }
    }
    total.min(1.0)
}

/// A site's reference reads are set aside when their chance under the fit is below this.
pub const SET_ASIDE_TAIL: f64 = 1e-3;

/// At most this many refits in [`fit_setting_sites_aside`].
pub const SET_ASIDE_ROUNDS: usize = 5;

/// A genotype is settled at a site when the other samples give it this prior or more (spec §3.3).
pub const SETTLED_PRIOR: f64 = 0.999;

/// The share of a settled site's reads disagreeing with its genotype at which it is set aside.
pub const SET_ASIDE_SHARE: f64 = 0.2;

/// **Why a class has the chance it has** (spec §3.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassWarrant {
    /// Its own reads.
    Fitted,
    /// Its MAPQ class over every mate placement of its read group.
    PooledOverMates,
    /// Its class over the sample's read groups.
    PooledOverReadGroups,
    /// The aligner's stated value: the top class with its mate in place, or a fitted rate that
    /// came out below the stated value.
    Stated,
}

/// **One class's entry in the table.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TableEntry {
    /// `t_k`, the chance a read of the class was placed here from another copy.
    pub chance: f64,
    pub warrant: ClassWarrant,
    /// The reads it was measured on (those of the pool, where borrowed).
    pub reads: f64,
}

/// **A read group's misplacement table**: an entry per class index, `None` where absent, and the
/// floor.
#[derive(Debug, Clone, PartialEq)]
pub struct MisplacementTable {
    pub entries: Vec<Option<TableEntry>>,
    /// `φ`, the read group's rate at its top class; `None` where that class is too thin.
    pub floor: Option<f64>,
}

/// **The mapping qualities a read group's reads span**: none above its top MAPQ, and none below
/// the lowest the walk's read filter admitted (`read-filter-min-mapq` in the psp's header, 20
/// unless a walk was told otherwise).
///
/// **The lowest matters to the band it falls in.** A band is ten mapping qualities, and its
/// stated chance is read at the middle of the ones it can hold ([`middle_mapq`]). Without the
/// lowest, a walk that admitted reads from MAPQ 5 had its band 0–9 read at 4.5, a stated chance
/// of 0.35, though the band held only reads of 5 to 9, whose own stated chances are 0.32 to 0.13;
/// and since no class is fitted below its stated value, every such read was scored as misplaced
/// more often than the aligner itself says (HG002 30x under `PVC_MIN_MAPQ=5`,
/// `day_2026-12-23_mapq.md` §5; review 2026-12-23).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MapqSpan {
    /// The lowest MAPQ a read of the read group can have; 0 where the walk dropped none.
    pub lowest: u8,
    /// The read group's highest MAPQ, which defines its top class.
    pub top: u8,
}

impl MapqSpan {
    /// A read group whose reads go from MAPQ 0 to `top`: no read was dropped for its MAPQ.
    #[cfg(test)]
    #[must_use]
    pub fn up_to(top: u8) -> Self {
        Self { lowest: 0, top }
    }

    /// Whether no read can fall in MAPQ part `mapq_part`: a band at or above the top MAPQ, whose
    /// reads are the top class's, or one wholly below the lowest MAPQ admitted.
    #[must_use]
    pub fn leaves_out(self, mapq_part: usize) -> bool {
        mapq_part != TOP_MAPQ_PART
            && (mapq_part * 10 >= usize::from(self.top)
                || mapq_part * 10 + 9 < usize::from(self.lowest))
    }
}

/// **The MAPQ a read of MAPQ part `mapq_part` is taken to have**: the read group's top MAPQ for
/// the top class, otherwise the middle of the mapping qualities its band of ten can hold, which
/// stop one below the top and start at the lowest admitted.
#[must_use]
pub fn middle_mapq(mapq_part: usize, mapqs: MapqSpan) -> f64 {
    if mapq_part == TOP_MAPQ_PART {
        return f64::from(mapqs.top);
    }
    let low = (mapq_part * 10) as f64;
    let high = (low + 9.0).min(f64::from(mapqs.top) - 1.0);
    let low = low.max(f64::from(mapqs.lowest)).min(high);
    (low + high) / 2.0
}

/// The aligner's stated chance at the middle of MAPQ part `mapq_part` in a read group whose reads
/// span `mapqs` ([`middle_mapq`]).
#[must_use]
pub fn stated_chance(mapq_part: usize, mapqs: MapqSpan) -> f64 {
    float::powf(10.0, -middle_mapq(mapq_part, mapqs) / 10.0)
}

/// **The table of one read group** from its fit (`own`), its sample's read groups' fits
/// (`sample`, `own` among them or not; used only for the last fallback), the mapping qualities its
/// reads span and whether it is paired (spec §3.2, §3.3).
#[must_use]
pub fn table_of(
    own: &ReadGroupFit,
    sample: &[&ReadGroupFit],
    mapqs: MapqSpan,
    paired: bool,
) -> MisplacementTable {
    let floor_class = class_index(TOP_MAPQ_PART, floor_placement(paired));
    let floor_fit = own
        .floor
        .map_or(own.classes[floor_class], |floor| floor.class);
    let floor = (floor_fit.reads_seen >= MIN_CLASS_READS).then_some(floor_fit.rate);
    let phi = floor.unwrap_or(0.0);
    let mut entries = vec![None; CLASSES];
    for mapq_part in 0..=TOP_MAPQ_PART {
        if mapqs.leaves_out(mapq_part) {
            continue;
        }
        let stated = stated_chance(mapq_part, mapqs);
        let over_mates = pooled((0..PLACEMENTS).map(|p| own.classes[class_index(mapq_part, p)]));
        for placement in 0..PLACEMENTS {
            let k = class_index(mapq_part, placement);
            if k == floor_class {
                entries[k] = (floor.is_some()).then_some(TableEntry {
                    chance: stated,
                    warrant: ClassWarrant::Stated,
                    reads: floor_fit.reads,
                });
                continue;
            }
            let fit = own.classes[k];
            let over_groups = pooled(sample.iter().map(|f| f.classes[k]));
            let chosen = if fit.reads_seen >= MIN_CLASS_READS {
                Some((fit, ClassWarrant::Fitted))
            } else if fit.reads > 0.0 && over_groups.reads_seen >= MIN_CLASS_READS {
                // The same class in the sample's other read groups before the other mate placement
                // in this one: where the mate lies moves the rate far more than the lane does.
                Some((over_groups, ClassWarrant::PooledOverReadGroups))
            } else if fit.reads > 0.0 && over_mates.reads_seen >= MIN_CLASS_READS {
                Some((over_mates, ClassWarrant::PooledOverMates))
            } else {
                None
            };
            // Without a floor the excess cannot be read off, so nothing is fitted.
            entries[k] = floor.and(chosen).map(|(fit, warrant)| {
                let excess = fit.rate - phi;
                if excess < stated {
                    TableEntry {
                        chance: stated,
                        warrant: ClassWarrant::Stated,
                        reads: fit.reads,
                    }
                } else {
                    TableEntry {
                        chance: excess,
                        warrant,
                        reads: fit.reads,
                    }
                }
            });
        }
    }
    MisplacementTable { entries, floor }
}

/// Classes pooled: their reads and expected misplaced reads summed.
fn pooled(classes: impl Iterator<Item = ClassFit>) -> ClassFit {
    let (reads, misplaced, reads_seen) = classes.fold((0.0, 0.0, 0.0), |(r, m, s), c| {
        (r + c.reads, m + c.misplaced, s + c.reads_seen)
    });
    ClassFit {
        reads,
        misplaced,
        reads_seen,
        rate: if reads > 0.0 {
            (misplaced / reads).clamp(RATE_BOUNDS.0, RATE_BOUNDS.1)
        } else {
            0.0
        },
    }
}

/// **The foreign share without batches, from the floor** (spec §5.2): `s = φ / E[1 − p]`, where
/// `E[1 − p]` is the chance the foreign DNA lacks an alternative allele this sample carries on
/// both copies. Misreads are already in the fit's own term, so `φ` holds only foreign reads and
/// the sample's own differences from its genotype. Capped at one half.
#[must_use]
pub fn foreign_share(floor: f64, expected_reference_in_foreign: f64) -> f64 {
    (floor / expected_reference_in_foreign.max(1e-12)).clamp(0.0, 0.5)
}

/// `E[1 − p]` where it cannot be measured: a lone sample, or no homozygous-alternative site. The
/// site prior's expectation at the stated human prior, about a third (spec §5.2).
pub const REFERENCE_IN_FOREIGN_UNMEASURED: f64 = 1.0 / 3.0;

/// **A sample's genotype is taken as the alternative homozygote, for `E[1 − p]`, when its own
/// reads give it this share of the likelihood or more** (spec §5.2). The first pass and
/// `estimate-parameters` use the same bar.
pub const HOMOZYGOUS_ALTERNATIVE_SHARE: f64 = 0.999;

/// **The mean depth from which a sample's table is learned from its own reads** (spec §3.3): the
/// threshold the base-quality recalibration uses.
pub const MIN_MEAN_DEPTH_FOR_OWN_READS: f64 = 15.0;

/// **The sites kept per sample and tier** for a deep sample's fit ([`SiteSample`]). The
/// prototype's 50,610 sites of the low-mappability stratum gave every class within 0.2 Phred of
/// the fit on all of them.
pub const SITES_KEPT_PER_TIER: usize = 50_000;

/// **Where a sample's tables come from** (spec §3.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SampleRoute {
    /// 15 reads a position or more: every biallelic SNP site, the genotype weights fitted.
    OwnReads,
    /// Shallower, in a cohort: the sites the other samples of its genetic group settle.
    SettledSites,
    /// Shallower and alone: no table.
    ShallowAlone,
}

impl SampleRoute {
    /// The route of a sample of `mean_depth` in a run of `samples`.
    #[must_use]
    pub fn of(mean_depth: f64, samples: usize) -> Self {
        if mean_depth >= MIN_MEAN_DEPTH_FOR_OWN_READS {
            SampleRoute::OwnReads
        } else if samples > 1 {
            SampleRoute::SettledSites
        } else {
            SampleRoute::ShallowAlone
        }
    }

    /// The parameters file's word for it.
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            SampleRoute::OwnReads => "own_reads",
            SampleRoute::SettledSites => "settled_sites",
            SampleRoute::ShallowAlone => "shallow_alone",
        }
    }
}

/// **A deep sample's sites, sampled to a bound**: two tiers, sites with a read below its read group's
/// top MAPQ and sites without, each holding at most [`SITES_KEPT_PER_TIER`]. A site is kept when its key's
/// hash is below its tier's cutoff; when a tier overflows its cutoff halves and the sites above
/// it go. Every kept site stands for `2⁶⁴ / cutoff` sites of its tier, so the fit sees the
/// whole genome's proportions, and the reads below the top MAPQ, which are the thin classes, are
/// kept more often than the rest.
#[derive(Debug, Clone)]
pub struct SiteSample {
    tiers: [Tier; 2],
}

#[derive(Debug, Clone)]
struct Tier {
    /// Keys below this are kept; `None` while every site is.
    cutoff: Option<u64>,
    sites: Vec<(u64, FitSite)>,
}

impl Default for SiteSample {
    fn default() -> Self {
        let tier = || Tier {
            cutoff: None,
            sites: Vec::new(),
        };
        SiteSample {
            tiers: [tier(), tier()],
        }
    }
}

impl SiteSample {
    /// Offer a site, keyed by `key` (a hash of its position, the same in every run).
    pub fn offer(&mut self, key: u64, site: FitSite) {
        let below_top = site
            .reads
            .iter()
            .any(|(_, r)| mapq_part_of(r.class) != TOP_MAPQ_PART);
        let tier = &mut self.tiers[usize::from(below_top)];
        if tier.cutoff.is_some_and(|cutoff| key >= cutoff) {
            return;
        }
        tier.sites.push((key, site));
        while tier.sites.len() > SITES_KEPT_PER_TIER {
            let cutoff = tier.cutoff.map_or(1u64 << 63, |c| c / 2);
            tier.cutoff = Some(cutoff);
            tier.sites.retain(|(key, _)| *key < cutoff);
        }
    }

    /// The kept sites, each weighted by how many it stands for.
    #[cfg(test)]
    #[must_use]
    pub fn into_sites(self) -> Vec<FitSite> {
        let mut out = Vec::new();
        for tier in self.tiers {
            let weight = weight_of_a_site_kept_below(tier.cutoff);
            out.extend(tier.sites.into_iter().map(|(_, mut site)| {
                site.weight = weight;
                site
            }));
        }
        out
    }

    /// **The kept sites as the census stores them, one [`SampledSites`] for each of the sample's
    /// `read_groups` read groups**, once no more sites will be offered. Each read group gets its own
    /// reads and the numbers of the sites they are at. The keys go, and so do the prior and the
    /// weight a site was offered with, since every site a deep sample offers has the shared prior
    /// and the weight follows from the tier's cutoff.
    ///
    /// # Panics
    ///
    /// When a site holds reads of a read group past `read_groups`.
    #[must_use]
    pub fn finish(self, read_groups: usize) -> Vec<SampledSites> {
        let mut out = vec![SampledSites::empty(); read_groups];
        for (at, tier) in self.tiers.into_iter().enumerate() {
            for group in &mut out {
                group.tiers[at].cutoff = tier.cutoff;
                group.tiers[at].sites_of_the_sample = tier.sites.len() as u32;
            }
            for (number, (_, site)) in tier.sites.into_iter().enumerate() {
                for entries in site.reads.chunk_by(|(a, _), (b, _)| a == b) {
                    let of = &mut out[entries[0].0].tiers[at];
                    of.numbers.push(number as u32);
                    of.sites.push(entries.iter().map(|(_, r)| *r).collect());
                }
            }
        }
        out
    }
}

/// **How many sites one kept below `cutoff` stands for**: `2⁶⁴ / cutoff`, or one while the tier
/// kept every site it was offered.
fn weight_of_a_site_kept_below(cutoff: Option<u64>) -> f64 {
    cutoff.map_or(1.0, |cutoff| TWO_TO_THE_64 / cutoff as f64)
}

/// **One read group's reads at its sample's sites, as the census keeps them** (`read_stray.md` §3.3):
/// each tier's sites and the cutoff that kept them. What [`SiteSample`] holds once no more sites
/// will be offered, without the keys that chose them.
///
/// **The sites are the sample's**, and a site has the same number in every read group of it, so that
/// [`sites_of_a_sample`] can put the sample's reads at a site together again.
///
/// **The cutoff and not the weight**, so that the weight [`sites_of_a_sample`] gives is computed by the
/// same expression as `SiteSample::into_sites`'s and is the same to the bit.
#[derive(Debug, Clone, PartialEq)]
pub struct SampledSites {
    /// Sites where every read of the sample has the top MAPQ, then sites with a read below it.
    pub tiers: [SampledTier; 2],
}

/// **One tier of [`SampledSites`].**
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SampledTier {
    /// Keys below this were kept; `None` while every site offered was. The same in every read
    /// group of the sample.
    pub cutoff: Option<u64>,
    /// How many sites the tier keeps for the whole sample. The same in every read group of it.
    pub sites_of_the_sample: u32,
    /// The sites where this read group has reads, each by its number among the sample's sites of
    /// the tier, increasing.
    pub numbers: Vec<u32>,
    /// This read group's reads at each of those sites, one entry a class, sorted by class.
    pub sites: Vec<Vec<ClassReads>>,
}

impl SampledSites {
    /// **A read group of a sample that offered no site**: two empty tiers.
    #[must_use]
    pub fn empty() -> Self {
        Self {
            tiers: [SampledTier::default(), SampledTier::default()],
        }
    }

    /// At how many sites of the two tiers together this read group has reads.
    #[must_use]
    pub fn len(&self) -> usize {
        self.tiers.iter().map(|tier| tier.sites.len()).sum()
    }

    /// Whether this read group has reads at no site.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// **The sites of a sample's fit, from what the census keeps for each of its read groups**: at each
/// site, every read group's reads, the shared prior, and how many sites of its tier the site stands
/// for. The same values, in the same order, as `SiteSample::into_sites` gives for the same offers.
///
/// `None` where the read groups do not keep the same sites, by their cutoffs or the number of
/// sites: they are then not one sample's, written by one walk.
#[must_use]
pub fn sites_of_a_sample(read_groups: &[&SampledSites]) -> Option<Vec<FitSite>> {
    let mut out: Vec<FitSite> = Vec::new();
    for at in 0..2 {
        let Some(first) = read_groups.first().map(|group| &group.tiers[at]) else {
            break;
        };
        let weight = weight_of_a_site_kept_below(first.cutoff);
        let start = out.len();
        out.extend((0..first.sites_of_the_sample).map(|_| FitSite {
            prior: SitePrior::Shared,
            reads: Vec::new(),
            weight,
        }));
        for (group, sampled) in read_groups.iter().enumerate() {
            let tier = &sampled.tiers[at];
            if (tier.cutoff, tier.sites_of_the_sample) != (first.cutoff, first.sites_of_the_sample)
            {
                return None;
            }
            for (number, reads) in tier.numbers.iter().zip(&tier.sites) {
                out.get_mut(start + *number as usize)?
                    .reads
                    .extend(reads.iter().map(|r| (group, *r)));
            }
        }
    }
    // A walk offers no site without reads.
    out.retain(|site| !site.reads.is_empty());
    if read_groups.len() > 1 {
        out.iter_mut().for_each(share_the_base_errors);
    }
    Some(out)
}

/// **Give every read group's reads of one class at a site the same base error: the mean over all of
/// them**, as the reads of a class within one read group already share theirs
/// ([`add_class_reads`]).
///
/// With each read group's own mean, the rates depended on how the sample's reads were divided: a
/// lone read has its own error, so a low-quality misread explained itself, where among 17 reads
/// it counts as misplaced. The tomato SRS3394685 at 17 reads a position had a floor of 6.4 in
/// 10,000 in one read group and 0.8 to 3.1 in eight, and gained 278 heterozygous SNPs.
fn share_the_base_errors(site: &mut FitSite) {
    // A site has a handful of entries, by read group and then class.
    for at in 0..site.reads.len() {
        let class = site.reads[at].1.class;
        let of_the_class = |(_, r): &&(usize, ClassReads)| r.class == class;
        if site.reads[..at].iter().any(|entry| of_the_class(&entry)) {
            continue;
        }
        if site.reads[at + 1..]
            .iter()
            .any(|entry| of_the_class(&entry))
        {
            let (sum, reads) = site.reads[at..].iter().filter(of_the_class).fold(
                (0.0, 0.0),
                |(sum, reads), (_, r)| {
                    let n = f64::from(r.reference + r.alternative);
                    (sum + r.error * n, reads + n)
                },
            );
            for (_, r) in site.reads[at..]
                .iter_mut()
                .filter(|(_, r)| r.class == class)
            {
                r.error = sum / reads;
            }
        }
    }
}

/// **Add one observation's reads to a sample's reads by read group and class** at a two-allele
/// SNP site (spec §3.3): its reads of each class go to the reference or the alternative count of
/// that read group's class, and the class's base error becomes the read-weighted mean of
/// `exp(q_sum / reads)` over the observations added to it, in the order they are added.
///
/// **The one place the class reads are formed**, for the two routes that form them: calling's
/// first pass, from a locus's evidence (`calling::misplacement_collector::class_reads_of`), and
/// `generate-psps`, from the walk's own loci (`run::misplacement_sites`). So the two cannot drift
/// apart. Classes past [`CLASSES`] and classes without reads are skipped; the entries are left in
/// the order they were first added, for the caller to sort.
pub fn add_class_reads(
    out: &mut Vec<(crate::types::ReadGroupId, ClassReads)>,
    alternative: bool,
    read_group: crate::types::ReadGroupId,
    reads: u32,
    q_sum_nats: f64,
    classes: &crate::read::read_class::ReadClassSplit,
) {
    let error = float::exp(q_sum_nats / f64::from(reads));
    for class in classes.iter() {
        let code = usize::from(class.class.0);
        if code >= CLASSES || class.reads == 0 {
            continue;
        }
        let at = match out
            .iter()
            .position(|(group, entry)| *group == read_group && entry.class == code)
        {
            Some(at) => at,
            None => {
                out.push((
                    read_group,
                    ClassReads {
                        class: code,
                        reference: 0,
                        alternative: 0,
                        error: 0.0,
                    },
                ));
                out.len() - 1
            }
        };
        let entry = &mut out[at].1;
        let before = f64::from(entry.reference + entry.alternative);
        let added = f64::from(class.reads);
        entry.error = (entry.error * before + error * added) / (before + added);
        if alternative {
            entry.alternative += class.reads;
        } else {
            entry.reference += class.reads;
        }
    }
}

/// 2⁶⁴, written out: `powi` is refused crate-wide (`clippy.toml`).
const TWO_TO_THE_64: f64 = 18_446_744_073_709_551_616.0;

/// **A shallow sample's counts at its settled alternative homozygotes** (spec §3.3): per class,
/// its reads, those showing the reference, and the reads' summed `e/3`. The genotype is settled,
/// so a class's rate has a closed form and no site needs keeping:
/// `E[reference] = Σ e/3 + m · (n − Σ e/3)`.
#[derive(Debug, Clone)]
pub struct SettledTally {
    reads: Vec<f64>,
    reference: Vec<f64>,
    error_thirds: Vec<f64>,
    /// Settled sites counted.
    pub sites: u64,
    /// Settled sites set aside by the 20 % rule.
    pub set_aside: u64,
}

impl Default for SettledTally {
    fn default() -> Self {
        SettledTally {
            reads: vec![0.0; CLASSES],
            reference: vec![0.0; CLASSES],
            error_thirds: vec![0.0; CLASSES],
            sites: 0,
            set_aside: 0,
        }
    }
}

impl SettledTally {
    /// Count one read group's `reads` at a site settled on `prior` (RR, RA, AA). Only alternative
    /// homozygotes measure the rate without knowing what a misplaced read shows elsewhere; anything
    /// else is not counted. `teaches` is [`settled_site_teaches`] over the sample's reads there.
    pub fn add(&mut self, prior: [f64; 3], reads: &[ClassReads], teaches: bool) {
        if prior[2] < SETTLED_PRIOR || reads.is_empty() {
            return;
        }
        if !teaches {
            self.set_aside += 1;
            return;
        }
        self.sites += 1;
        for r in reads {
            let n = f64::from(r.reference + r.alternative);
            self.reads[r.class] += n;
            self.reference[r.class] += f64::from(r.reference);
            self.error_thirds[r.class] += n * r.error / 3.0;
        }
    }

    /// The rates, in a [`ReadGroupFit`]'s shape.
    #[must_use]
    pub fn fit(&self) -> ReadGroupFit {
        let classes = (0..CLASSES)
            .map(|k| {
                let n = self.reads[k];
                let room = n - self.error_thirds[k];
                let rate = if n > 0.0 && room > 0.0 {
                    ((self.reference[k] - self.error_thirds[k]) / room).clamp(0.0, RATE_BOUNDS.1)
                } else {
                    0.0
                };
                ClassFit {
                    reads: n,
                    misplaced: rate * n,
                    rate,
                    reads_seen: n,
                }
            })
            .collect();
        ReadGroupFit {
            classes,
            floor: None,
            stray_alternative: 0.5,
            genotype_weights: [0.0, 0.0, 1.0],
            sites: self.sites as usize,
            rounds: 0,
            converged: true,
            ln_likelihood: 0.0,
        }
    }
}

/// **The prior a sample's genotype has at a site from the rest of its genetic group**: Hardy–
/// Weinberg proportions at the group's leave-one-out frequency `p` of the alternative allele, with
/// the sample's inbreeding coefficient `f`.
#[must_use]
pub fn group_prior(p: f64, f: f64) -> [f64; 3] {
    let p = p.clamp(0.0, 1.0);
    let f = f.clamp(0.0, 1.0);
    let q = 1.0 - p;
    [
        f * q + (1.0 - f) * q * q,
        (1.0 - f) * 2.0 * p * q,
        f * p + (1.0 - f) * p * p,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splitmix::splitmix64;

    /// A deterministic uniform draw in [0, 1).
    struct Draws(u64);

    impl Draws {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            (splitmix64(self.0) >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// The class reads of a site of a sample of one read group.
    fn of_the_one_read_group(site: &FitSite) -> Vec<ClassReads> {
        site.reads.iter().map(|(_, r)| *r).collect()
    }

    /// [`site_improbable_under_aa`] for a sample of one read group.
    fn improbable_in_one_read_group(
        reads: &[ClassReads],
        fit: &ReadGroupFit,
        mapqs: MapqSpan,
        foreign_beyond_the_floor: f64,
    ) -> bool {
        let site = FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(reads.to_vec()),
            weight: 1.0,
        };
        let judge = ReadGroupJudge {
            fit,
            mapqs,
            foreign_beyond_the_floor,
        };
        site_improbable_under_aa(&site, &[judge])
    }

    /// The planted world: classes and their shares of reads, their misplacement rates, and the
    /// heterozygote's alternative share.
    struct Planted {
        /// (class index, share of reads, misplacement rate, het alternative share)
        classes: Vec<(usize, f64, f64, f64)>,
        genotype_weights: [f64; 3],
        stray_alternative: [f64; 2],
        error: f64,
    }

    fn planted() -> Planted {
        Planted {
            classes: vec![
                (class_index(TOP_MAPQ_PART, IN_PLACE), 0.80, 2e-4, 0.5),
                (class_index(5, IN_PLACE), 0.06, 0.004, 0.48),
                (class_index(3, IN_PLACE), 0.05, 0.02, 0.45),
                (class_index(2, IN_PLACE), 0.04, 0.06, 0.40),
                (class_index(2, 1), 0.05, 0.15, 0.40),
            ],
            genotype_weights: [0.15, 0.5, 0.35],
            stray_alternative: [0.3, 0.4],
            error: 1e-3,
        }
    }

    /// Simulate `sites` sites of `depth` reads; the genotypes are returned beside the sites.
    fn simulate(
        world: &Planted,
        sites: usize,
        depth: u32,
        seed: u64,
    ) -> (Vec<FitSite>, Vec<usize>) {
        let mut draws = Draws(seed);
        let mut out = Vec::new();
        let mut genotypes = Vec::new();
        for _ in 0..sites {
            let u = draws.next();
            let g = if u < world.genotype_weights[0] {
                0
            } else if u < world.genotype_weights[0] + world.genotype_weights[1] {
                1
            } else {
                2
            };
            let mut reads: Vec<ClassReads> = world
                .classes
                .iter()
                .map(|&(class, ..)| ClassReads {
                    class,
                    reference: 0,
                    alternative: 0,
                    error: world.error,
                })
                .collect();
            for _ in 0..depth {
                let mut u = draws.next();
                let mut which = world.classes.len() - 1;
                for (i, &(_, share, ..)) in world.classes.iter().enumerate() {
                    if u < share {
                        which = i;
                        break;
                    }
                    u -= share;
                }
                let (_, _, rate, het_share) = world.classes[which];
                let shows_alternative = if draws.next() < rate {
                    match g {
                        2 => false,
                        _ => draws.next() < world.stray_alternative[g],
                    }
                } else {
                    let carried = match g {
                        0 => false,
                        2 => true,
                        _ => draws.next() < het_share,
                    };
                    if draws.next() < world.error {
                        !carried
                    } else {
                        carried
                    }
                };
                if shows_alternative {
                    reads[which].alternative += 1;
                } else {
                    reads[which].reference += 1;
                }
            }
            reads.retain(|r| r.reference + r.alternative > 0);
            out.push(FitSite {
                prior: SitePrior::Shared,
                reads: in_one_read_group(reads),
                weight: 1.0,
            });
            genotypes.push(g);
        }
        (out, genotypes)
    }

    /// **A tier that overflows halves its cutoff**, and the kept sites stand for the ones dropped.
    #[test]
    fn a_site_sample_keeps_a_bounded_share_and_weights_it() {
        let mut sample = SiteSample::default();
        let site = |class| FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(vec![ClassReads {
                class,
                reference: 1,
                alternative: 1,
                error: 1e-3,
            }]),
            weight: 1.0,
        };
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let offered = 3 * SITES_KEPT_PER_TIER as u64;
        for i in 0..offered {
            sample.offer(splitmix64(i), site(top));
        }
        sample.offer(splitmix64(u64::MAX), site(class_index(2, IN_PLACE)));
        let sites = sample.into_sites();
        let total: f64 = sites.iter().map(|s| s.weight).sum();
        // The plain tier stands for about the 150,000 offered; the other tier holds its one site.
        assert!(
            (total - 1.0 - offered as f64).abs() < 0.02 * offered as f64,
            "{total}"
        );
        assert!(sites.len() <= SITES_KEPT_PER_TIER + 1);
    }

    fn only_sampled(mut of_each: Vec<SampledSites>) -> SampledSites {
        assert_eq!(of_each.len(), 1, "the sample has one read group");
        of_each.remove(0)
    }

    /// **The census's sites give the fit the sites the first pass gives it**, to the bit: the same
    /// reads, the same order, the same weights, with a tier that kept everything and a tier whose
    /// cutoff halved twice.
    #[test]
    fn the_census_form_of_a_site_sample_gives_the_fit_the_same_sites() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let below = class_index(2, IN_PLACE);
        let site = |i: u64, below_top: bool| FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(if below_top {
                vec![
                    ClassReads {
                        class: below,
                        reference: (i % 3) as u32,
                        alternative: 2,
                        error: 1e-3 + i as f64 * 1e-9,
                    },
                    ClassReads {
                        class: class_index(TOP_MAPQ_PART, 1),
                        reference: 0,
                        alternative: (i % 5) as u32 + 1,
                        error: 2e-4,
                    },
                ]
            } else {
                vec![ClassReads {
                    class: top,
                    reference: (i % 2) as u32,
                    alternative: 7,
                    error: 1e-3 / (1.0 + i as f64),
                }]
            }),
            weight: 1.0,
        };
        // Below the bound in the lower tier, three times over it in the top one.
        let mut first_pass = SiteSample::default();
        for i in 0..(3 * SITES_KEPT_PER_TIER as u64) {
            first_pass.offer(splitmix64(i), site(i, false));
            if i % 7 == 0 {
                first_pass.offer(splitmix64(i ^ 0xABCD), site(i, true));
            }
        }
        let census = only_sampled(first_pass.clone().finish(1));
        assert!(census.tiers[0].cutoff.is_some(), "the top tier overflowed");
        assert!(census.tiers[1].cutoff.is_none(), "the lower tier did not");

        let expected = first_pass.into_sites();
        let got = sites_of_a_sample(&[&census]).expect("one read group keeps the same sites");
        assert_eq!(got.len(), expected.len());
        assert_eq!(got.len(), census.len());
        for (got, expected) in got.iter().zip(&expected) {
            assert_eq!(got.prior, expected.prior);
            assert_eq!(got.weight.to_bits(), expected.weight.to_bits());
            assert_eq!(got.reads.len(), expected.reads.len());
            for ((_, g), (_, e)) in got.reads.iter().zip(&expected.reads) {
                assert_eq!(
                    (g.class, g.reference, g.alternative, g.error.to_bits()),
                    (e.class, e.reference, e.alternative, e.error.to_bits())
                );
            }
        }
        assert_eq!(
            sites_of_a_sample(&[&SampledSites::empty()]),
            Some(Vec::new())
        );
        assert_eq!(sites_of_a_sample(&[]), Some(Vec::new()));
    }

    /// **A settled tally's rate is the reference reads beyond the base errors**, per class.
    #[test]
    fn the_settled_rate_is_the_reference_excess_over_the_errors() {
        let mut tally = SettledTally::default();
        let aa = [0.0005, 0.0005, 0.999];
        let k = class_index(3, IN_PLACE);
        // 1,000 sites of three reads: 60 reference reads in all, at an error of 3 in 1,000.
        for i in 0..1_000 {
            let reference = u32::from(i < 60);
            tally.add(
                aa,
                &[ClassReads {
                    class: k,
                    reference,
                    alternative: 3 - reference,
                    error: 3e-3,
                }],
                true,
            );
        }
        let fit = tally.fit();
        let expected = (60.0 - 3.0) / (3_000.0 - 3.0);
        assert!((fit.classes[k].rate - expected).abs() < 1e-12);
        assert_eq!(tally.sites, 1_000);
        // A site not settled on AA is not counted.
        tally.add(
            [0.999, 0.0005, 0.0005],
            &[ClassReads {
                class: k,
                reference: 3,
                alternative: 0,
                error: 3e-3,
            }],
            true,
        );
        assert_eq!(tally.sites, 1_000);
    }

    #[test]
    fn the_group_prior_is_hardy_weinberg_with_inbreeding() {
        let [rr, ra, aa] = group_prior(0.9, 0.0);
        assert!(
            (rr - 0.01).abs() < 1e-12 && (ra - 0.18).abs() < 1e-12 && (aa - 0.81).abs() < 1e-12
        );
        let [_, ra, aa] = group_prior(0.9995, 1.0);
        assert!(ra == 0.0 && (aa - 0.9995).abs() < 1e-12);
        assert_eq!(SampleRoute::of(30.0, 1), SampleRoute::OwnReads);
        assert_eq!(SampleRoute::of(3.0, 60), SampleRoute::SettledSites);
        assert_eq!(SampleRoute::of(3.0, 1), SampleRoute::ShallowAlone);
    }

    /// **A sample at exactly 15 reads a position is deep**, and one just under it is not,
    /// whatever the cohort's size (review 2026-12-23): the limit is inclusive, and only what a
    /// shallower sample gets depends on whether it has company.
    #[test]
    fn a_sample_at_exactly_fifteen_reads_a_position_is_deep() {
        assert_eq!(MIN_MEAN_DEPTH_FOR_OWN_READS, 15.0);
        for samples in [1, 2, 5_000] {
            assert_eq!(SampleRoute::of(15.0, samples), SampleRoute::OwnReads);
        }
        let just_under = 15.0 - 1e-9;
        assert_eq!(SampleRoute::of(just_under, 1), SampleRoute::ShallowAlone);
        assert_eq!(SampleRoute::of(just_under, 2), SampleRoute::SettledSites);
        assert_eq!(SampleRoute::of(0.0, 1), SampleRoute::ShallowAlone);
    }

    fn phred(rate: f64) -> f64 {
        -10.0 * float::log10(rate)
    }

    /// **The EM recovers a planted table from its own reads at 30x** (spec §9 test 4): every
    /// class below the top within 1.5 Phred.
    #[test]
    fn the_fit_recovers_a_planted_table_at_30x() {
        let world = planted();
        let (sites, _) = simulate(&world, 6_000, 30, 1);
        let fit = fit_read_group(&sites);
        for &(class, _, rate, _) in &world.classes[1..] {
            let fitted = fit.classes[class].rate;
            assert!(
                (phred(fitted) - phred(rate)).abs() < 1.5,
                "class {class}: fitted {fitted:.5} ({:.1} Phred), planted {rate} ({:.1})",
                phred(fitted),
                phred(rate)
            );
        }
    }

    /// **At 3x the sites must be settled by the other samples** (spec §3.3, §9 test 4): with each
    /// site's genotype given, three reads a site recover the rates. Only AA sites are settled
    /// here, as near-fixed alternative alleles are in a cohort.
    #[test]
    fn at_3x_settled_sites_recover_the_planted_table() {
        let world = planted();
        let (mut sites, genotypes) = simulate(&world, 60_000, 3, 2);
        let mut settled = Vec::new();
        for (site, &g) in sites.iter_mut().zip(&genotypes) {
            if g == 2 {
                site.prior = SitePrior::Settled([0.0005, 0.0005, 0.999]);
                if settled_site_teaches([0.0005, 0.0005, 0.999], &of_the_one_read_group(site)) {
                    settled.push(site.clone());
                }
            }
        }
        let fit = fit_read_group(&settled);
        // Only the classes with enough misplaced reads at 3x to measure: rates of 2 in 100 and up.
        for &(class, _, rate, _) in &world.classes[2..] {
            let fitted = fit.classes[class].rate;
            assert!(
                (phred(fitted) - phred(rate)).abs() < 1.5,
                "class {class}: fitted {fitted:.5} ({:.1} Phred), planted {rate} ({:.1})",
                phred(fitted),
                phred(rate)
            );
        }
    }

    /// The 20 % rule: a settled AA site with two or more reference reads, a fifth of its reads or more,
    /// is set aside;
    /// a site settled on no genotype is not settled.
    #[test]
    fn a_settled_site_with_a_fifth_of_its_reads_disagreeing_is_set_aside() {
        let aa = [0.0005, 0.0005, 0.999];
        let reads = |reference, alternative| {
            vec![ClassReads {
                class: 0,
                reference,
                alternative,
                error: 1e-3,
            }]
        };
        assert!(settled_site_teaches(aa, &reads(1, 9)));
        assert!(!settled_site_teaches(aa, &reads(2, 8)));
        // One read alone never sets a site aside, however few its reads.
        assert!(settled_site_teaches(aa, &reads(1, 2)));
        assert!(!settled_site_teaches(aa, &reads(2, 1)));
        assert!(!settled_site_teaches([0.3, 0.4, 0.3], &reads(0, 9)));
        assert!(!settled_site_teaches(aa, &reads(0, 0)));
    }

    fn fit_with(classes: &[(usize, f64, f64)]) -> ReadGroupFit {
        let mut fits = vec![ClassFit::default(); CLASSES];
        for &(k, reads, rate) in classes {
            fits[k] = ClassFit {
                reads,
                misplaced: reads * rate,
                rate,
                reads_seen: reads,
            };
        }
        ReadGroupFit {
            classes: fits,
            floor: None,
            stray_alternative: 0.5,
            genotype_weights: [0.2, 0.5, 0.3],
            sites: 1,
            rounds: 1,
            converged: true,
            ln_likelihood: 0.0,
        }
    }

    /// **The floor is taken off, and no class is placed better than the aligner says** (spec
    /// §3.2, §3.3).
    #[test]
    fn the_table_subtracts_the_floor_and_keeps_the_stated_value_as_a_minimum() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let low = class_index(2, IN_PLACE);
        let mid = class_index(5, IN_PLACE);
        let fit = fit_with(&[
            (top, 100_000.0, 0.004),
            (low, 5_000.0, 0.054),
            (mid, 5_000.0, 0.004),
        ]);
        let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
        assert_eq!(table.floor, Some(0.004));
        let entry = table.entries[low].expect("fitted");
        assert!((entry.chance - 0.05).abs() < 1e-12);
        assert_eq!(entry.warrant, ClassWarrant::Fitted);
        // MAPQ 50-59 at the floor: nothing above it, so the stated value at MAPQ 54.5.
        let entry = table.entries[mid].expect("stated");
        assert_eq!(entry.warrant, ClassWarrant::Stated);
        assert!((entry.chance - float::powf(10.0, -5.45)).abs() < 1e-15);
        // The top class keeps its stated value, MAPQ 60.
        let entry = table.entries[top].expect("stated");
        assert!((entry.chance - 1e-6).abs() < 1e-18);
        // A class with no reads is absent.
        assert_eq!(table.entries[class_index(3, IN_PLACE)], None);
    }

    /// **A site whose reference reads the fit finds improbable teaches it nothing** (spec §3.3): 200
    /// sites with 4 reference reads in 34 among 3,000 clean ones are left out of the fit returned,
    /// and the top class keeps no reference read of them.
    #[test]
    fn a_site_the_fit_finds_improbable_is_left_out_of_it() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let site = |reference| FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(vec![ClassReads {
                class: top,
                reference,
                alternative: 30,
                error: 1e-3,
            }]),
            weight: 1.0,
        };
        let mut sites: Vec<FitSite> = (0..3_000).map(|_| site(0)).collect();
        sites.extend((0..200).map(|_| site(4)));
        let fit = fit_one_read_group(&sites, MapqSpan::up_to(60), true, 1.0 / 3.0);
        assert_eq!(fit.sites, 3_000);
        assert!(fit.classes[top].rate < 1e-3, "{:?}", fit.classes[top]);
    }

    /// The floor is the top in-place class's own fitted rate, exactly.
    #[test]
    fn the_floor_is_the_top_class_rate() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let fit = fit_with(&[(top, 12_345.0, 0.000_7)]);
        assert_eq!(
            table_of(&fit, &[&fit], MapqSpan::up_to(60), true).floor,
            Some(0.000_7)
        );
    }

    /// **The sites of a sample split into read groups teach the same rate as its reads together**:
    /// every read group's reads of a class at a site get the class's mean base error over the sample.
    /// 20 reads at each alternative homozygote, one in 50 sites with a low-quality reference read:
    /// with its own error that read explained itself in its read group of two, and the rates of the
    /// ten read groups came out below the rate of one.
    #[test]
    fn the_base_error_of_a_class_is_the_sample_s_however_its_reads_are_split() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let sampled = |read_groups: usize| {
            let mut sample = SiteSample::default();
            for i in 0..5_000_u64 {
                let mut reads: Vec<(usize, ClassReads)> = Vec::new();
                for group in 0..read_groups {
                    let held = 20 / read_groups as u32;
                    let low_quality = i % 50 == 0 && group as u64 == (i / 50) % read_groups as u64;
                    let reference = u32::from(low_quality);
                    reads.push((
                        group,
                        ClassReads {
                            class: top,
                            reference,
                            alternative: held - reference,
                            // The mean over its reads: one at 0.01, the others at 0.0001.
                            error: (f64::from(reference) * 0.01
                                + f64::from(held - reference) * 1e-4)
                                / f64::from(held),
                        },
                    ));
                }
                sample.offer(
                    splitmix64(i),
                    FitSite {
                        prior: SitePrior::Shared,
                        reads,
                        weight: 1.0,
                    },
                );
            }
            let of_each = sample.finish(read_groups);
            let lent: Vec<&SampledSites> = of_each.iter().collect();
            sites_of_a_sample(&lent).expect("one sample's sites")
        };
        let one = sampled(1);
        let ten = sampled(10);
        for (one, ten) in one.iter().zip(&ten) {
            for (_, r) in &ten.reads {
                assert!((r.error / one.reads[0].1.error - 1.0).abs() < 1e-9);
            }
        }
        let group = ReadGroupToFit {
            mapqs: MapqSpan::up_to(60),
            paired: true,
        };
        let rate = |sites: &[FitSite], read_groups: usize| {
            let fits = fit_own_reads(sites, &vec![group; read_groups], 1.0 / 3.0);
            let (reads, misplaced) = fits.iter().fold((0.0, 0.0), |(r, m), fit| {
                (r + fit.classes[top].reads, m + fit.classes[top].misplaced)
            });
            misplaced / reads
        };
        let (of_one, of_ten) = (rate(&one, 1), rate(&ten, 10));
        assert!(of_one > 1e-4, "{of_one}");
        assert!((of_ten / of_one - 1.0).abs() < 0.05, "{of_ten} {of_one}");
    }

    /// **A thin class borrows from the same class in the sample's other read groups before it
    /// borrows from its own read group's other mate placement**: reads whose mate is elsewhere are
    /// misplaced several times as often, in every lane.
    #[test]
    fn a_thin_class_borrows_the_same_class_of_the_sample_first() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let (in_place, elsewhere) = (class_index(3, IN_PLACE), class_index(3, 1));
        let lane = fit_with(&[
            (top, 100_000.0, 0.001),
            (in_place, 2_000.0, 0.021),
            (elsewhere, 60.0, 0.171),
        ]);
        let table = table_of(&lane, &[&lane, &lane, &lane], MapqSpan::up_to(60), true);
        let entry = table.entries[elsewhere].expect("borrowed");
        assert_eq!(entry.warrant, ClassWarrant::PooledOverReadGroups);
        assert!((entry.chance - 0.170).abs() < 1e-12, "{}", entry.chance);
    }

    /// A thin class that the sample's read groups together hold too few reads of borrows its MAPQ
    /// class over the mate placements;
    /// without a floor nothing is fitted (spec §3.2).
    #[test]
    fn thin_classes_borrow_and_a_read_group_without_a_floor_has_no_table() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let thin = class_index(3, 1);
        let thick = class_index(3, IN_PLACE);
        let fit = fit_with(&[
            (top, 100_000.0, 0.001),
            (thin, 20.0, 0.5),
            (thick, 2_000.0, 0.031),
        ]);
        let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
        let entry = table.entries[thin].expect("borrowed");
        assert_eq!(entry.warrant, ClassWarrant::PooledOverMates);
        let pooled_rate = (20.0 * 0.5 + 2_000.0 * 0.031) / 2_020.0;
        assert!((entry.chance - (pooled_rate - 0.001)).abs() < 1e-12);

        let thin_alone = fit_with(&[(top, 100_000.0, 0.001), (thin, 20.0, 0.5)]);
        let other = fit_with(&[(thin, 5_000.0, 0.101)]);
        let table = table_of(
            &thin_alone,
            &[&thin_alone, &other],
            MapqSpan::up_to(60),
            true,
        );
        let entry = table.entries[thin].expect("borrowed from the sample");
        assert_eq!(entry.warrant, ClassWarrant::PooledOverReadGroups);

        let floorless = fit_with(&[(top, 50.0, 0.001), (thick, 2_000.0, 0.031)]);
        let table = table_of(&floorless, &[&floorless], MapqSpan::up_to(60), true);
        assert_eq!(table.floor, None);
        assert!(table.entries.iter().all(Option::is_none));
    }

    #[test]
    fn the_stated_chance_is_at_the_class_s_middle_mapq() {
        assert!((stated_chance(2, MapqSpan::up_to(60)) - float::powf(10.0, -2.45)).abs() < 1e-15);
        assert!((stated_chance(6, MapqSpan::up_to(70)) - float::powf(10.0, -6.45)).abs() < 1e-15);
        // Bowtie2's top of 42: the band 40-49 stops at 41.
        assert!((stated_chance(4, MapqSpan::up_to(42)) - float::powf(10.0, -4.05)).abs() < 1e-15);
        assert!((stated_chance(TOP_MAPQ_PART, MapqSpan::up_to(70)) - 1e-7).abs() < 1e-20);
    }

    /// **A band's stated chance is read at the middle of the mapping qualities it can hold**
    /// (review 2026-12-23). A walk that admits reads from MAPQ 5 fills the band 0–9 with reads of
    /// 5 to 9, middle 7, a stated chance of 0.2; read at 4.5 it was 0.35, above the 0.32 the
    /// aligner states for the worst read the band holds. Under the default filter, which admits
    /// from 20, every band that can hold a read keeps the value it had, to the bit.
    #[test]
    fn a_band_s_stated_chance_starts_at_the_lowest_mapq_admitted() {
        let from_5 = MapqSpan { lowest: 5, top: 60 };
        assert!((stated_chance(0, from_5) - float::powf(10.0, -0.7)).abs() < 1e-15);
        assert!(stated_chance(0, from_5) < float::powf(10.0, -0.5));
        assert_eq!(
            stated_chance(1, from_5).to_bits(),
            stated_chance(1, MapqSpan::up_to(60)).to_bits()
        );
        // A band the lowest falls inside: 25 to 29, middle 27.
        let from_25 = MapqSpan {
            lowest: 25,
            top: 60,
        };
        assert!((stated_chance(2, from_25) - float::powf(10.0, -2.7)).abs() < 1e-15);
        // A lowest above a band cut short by the top: the band's one MAPQ.
        let narrow = MapqSpan {
            lowest: 41,
            top: 42,
        };
        assert!((stated_chance(4, narrow) - float::powf(10.0, -4.1)).abs() < 1e-15);
        let by_default = MapqSpan {
            lowest: 20,
            top: 60,
        };
        for mapq_part in (2..6).chain([TOP_MAPQ_PART]) {
            assert_eq!(
                stated_chance(mapq_part, by_default).to_bits(),
                stated_chance(mapq_part, MapqSpan::up_to(60)).to_bits(),
                "MAPQ part {mapq_part}"
            );
        }
        assert!(by_default.leaves_out(0) && by_default.leaves_out(1) && by_default.leaves_out(6));
        assert!(!by_default.leaves_out(2) && !by_default.leaves_out(TOP_MAPQ_PART));
        assert!(!from_5.leaves_out(0));
    }

    /// **A class fitted between its band's stated chance and the old one keeps its fitted
    /// value** (review 2026-12-23): reads of MAPQ 5 to 9 measured as misplaced 25 times in 100 are
    /// scored at 0.25, not raised to the 0.35 of a MAPQ no read of the band has. And under the
    /// default filter the table is what it was.
    #[test]
    fn a_class_fitted_above_its_band_s_stated_chance_keeps_its_rate() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let lowest_band = class_index(0, IN_PLACE);
        let band_2 = class_index(2, IN_PLACE);
        let fit = fit_with(&[
            (top, 100_000.0, 0.000_5),
            (lowest_band, 5_000.0, 0.250_5),
            (band_2, 5_000.0, 0.030_5),
        ]);
        let from_5 = table_of(&fit, &[&fit], MapqSpan { lowest: 5, top: 60 }, true);
        let entry = from_5.entries[lowest_band].expect("the band holds reads");
        assert_eq!(entry.warrant, ClassWarrant::Fitted);
        assert!((entry.chance - 0.25).abs() < 1e-12, "{entry:?}");
        let before = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
        let entry = before.entries[lowest_band].expect("the band holds reads");
        assert_eq!(entry.warrant, ClassWarrant::Stated);
        assert!((entry.chance - float::powf(10.0, -0.45)).abs() < 1e-15);
        // The default filter: no read under 20, so the band has no entry, and the rest is as before.
        let by_default = table_of(
            &fit,
            &[&fit],
            MapqSpan {
                lowest: 20,
                top: 60,
            },
            true,
        );
        assert_eq!(by_default.entries[lowest_band], None);
        assert_eq!(by_default.entries[band_2], before.entries[band_2]);
        assert_eq!(by_default.entries[top], before.entries[top]);
        assert_eq!(by_default.floor, before.floor);
    }

    #[test]
    fn the_foreign_share_divides_the_floor_by_the_chance_a_foreign_read_shows_the_reference() {
        assert!((foreign_share(0.006, 1.0 / 3.0) - 0.018).abs() < 1e-12);
        assert_eq!(foreign_share(0.9, 0.5), 0.5);
    }
    /// Review: a class seen in two reads at the fit's sites does not keep its own rate, however many
    /// sites each kept site stands for.
    #[test]
    fn a_class_of_two_sampled_reads_is_not_fitted_on_its_own() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let thin = class_index(3, 1); // MAPQ 30–39, mate elsewhere
        let read = |class, reference, alternative| ClassReads {
            class,
            reference,
            alternative,
            error: 1e-3,
        };
        // A tier whose cutoff halved six times: each kept site stands for 64.
        let weight = 64.0;
        let mut sites: Vec<FitSite> = (0..2_000)
            .map(|_| FitSite {
                prior: SitePrior::Shared,
                reads: in_one_read_group(vec![read(top, 0, 30)]),
                weight,
            })
            .collect();
        sites.push(FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(vec![read(top, 0, 30), read(thin, 1, 1)]),
            weight,
        });
        let fit = fit_read_group(&sites);
        let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
        let entry = table.entries[thin];
        assert!(
            entry.is_none_or(|e| e.warrant == ClassWarrant::Stated),
            "two reads at the fit's sites ({:?}), yet {entry:?}",
            fit.classes[thin]
        );
    }

    /// **A fit with no site that has reads stops after one round**: nothing it could learn
    /// changes, and every `no_floor` read group is such a fit. Before, it ran all 300.
    #[test]
    fn a_fit_with_no_sites_stops_at_once() {
        let empty = fit_read_group(&[]);
        assert_eq!(empty.rounds, 1);
        assert!(
            empty
                .classes
                .iter()
                .all(|class| class.reads == 0.0 && class.rate == 0.0)
        );
        let no_reads = fit_read_group(&[FitSite {
            prior: SitePrior::Shared,
            reads: in_one_read_group(Vec::new()),
            weight: 1.0,
        }]);
        assert_eq!(no_reads.rounds, 1);
    }
    /// Review: a site with half the reference reads its class rate predicts is not improbable.
    #[test]
    fn a_site_below_its_expected_reference_count_is_not_improbable() {
        let tail = poisson_at_least(300, 600.0);
        assert!(tail > 0.99, "P(X ≥ 300) at mean 600 is {tail}");
        let k = class_index(2, IN_PLACE);
        let fit = fit_with(&[(k, 10_000.0, 0.3)]);
        let reads = [ClassReads {
            class: k,
            reference: 300,
            alternative: 1_700,
            error: 1e-3,
        }];
        assert!(!improbable_in_one_read_group(
            &reads,
            &fit,
            MapqSpan::up_to(60),
            0.0
        ));
    }

    /// **The tail agrees with its direct sum on both sides of the mean.**
    #[test]
    fn the_poisson_tail_is_one_minus_the_lower_sum_at_or_below_the_mean() {
        let direct = |k: u32, mean: f64| -> f64 {
            (k..k + 2_000)
                .map(|i| {
                    float::exp(
                        -mean + f64::from(i) * float::ln(mean)
                            - crate::genetics::lgamma(f64::from(i) + 1.0),
                    )
                })
                .sum()
        };
        for (k, mean) in [
            (300, 600.0),
            (595, 600.0),
            (601, 600.0),
            (640, 600.0),
            (3, 2.0),
        ] {
            let tail = poisson_at_least(k, mean);
            assert!(
                (tail - direct(k, mean)).abs() < 1e-9,
                "P(X ≥ {k}) at mean {mean}: {tail} against {}",
                direct(k, mean)
            );
        }
    }

    /// **The table's class layout is the read class's**: three places repeat it (here,
    /// `ReadClassCode`, `calling::read_stray`), and nothing else ties them.
    #[test]
    fn the_table_s_class_indices_are_the_read_class_codes() {
        use crate::read::read_class::{MatePlacement, ReadClassCode};
        assert_eq!(CLASSES, ReadClassCode::COUNT);
        assert_eq!(PLACEMENTS, MatePlacement::COUNT);
        assert_eq!(IN_PLACE, MatePlacement::InPlace.index());
        assert_eq!(UNPAIRED, MatePlacement::Unpaired.index());
        assert_eq!(
            class_index(TOP_MAPQ_PART, IN_PLACE),
            usize::from(ReadClassCode::TOP_IN_PLACE.0)
        );
        assert_eq!(
            class_index(TOP_MAPQ_PART, UNPAIRED),
            usize::from(ReadClassCode::TOP_UNPAIRED.0)
        );
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`): the fit against
    /// the values its own model gives in closed form, where sites are settled on one genotype.
    mod review_2026_12_25 {
        use super::*;

        fn settled(
            prior: [f64; 3],
            class: usize,
            reference: u32,
            alternative: u32,
            weight: f64,
        ) -> FitSite {
            FitSite {
                prior: SitePrior::Settled(prior),
                reads: in_one_read_group(vec![ClassReads {
                    class,
                    reference,
                    alternative,
                    error: 0.003,
                }]),
                weight,
            }
        }

        const AA: [f64; 3] = [0.0, 0.0, 1.0];
        const RR: [f64; 3] = [1.0, 0.0, 0.0];

        /// **At sites settled on the alternative homozygote the rate has a closed form.** A read
        /// there shows the reference when it is misplaced (rate `m`) or misread (`e/3` of the
        /// rest), so the reference share of the reads is `m + (1 − m)·e/3` and
        /// `m = (share − e/3) / (1 − e/3)`. **Each site counts by its weight**: 10 sites of
        /// weight 1 with 30 reference reads in 200, and 5 of weight 64 with 4 in 200, are 1,580
        /// reference reads in 66,000; at `e` = 0.003 that is `m` = 0.022962. Without the weights
        /// the share would be 320 in 3,000 and `m` 0.1058.
        #[test]
        fn the_rate_at_settled_homozygous_sites_is_the_closed_form_with_site_weights() {
            let k = class_index(3, IN_PLACE);
            let mut sites = vec![settled(AA, k, 30, 170, 1.0); 10];
            sites.extend(vec![settled(AA, k, 4, 196, 64.0); 5]);
            let fit = fit_read_group(&sites);
            let share = 1_580.0 / 66_000.0;
            let want = (share - 0.001) / (1.0 - 0.001);
            let class = fit.classes[k];
            assert!(
                (class.rate - want).abs() < 1e-6,
                "{} against {want}",
                class.rate
            );
            assert!(
                (class.reads - 66_000.0).abs() < 1e-6,
                "{} weighted reads",
                class.reads
            );
            assert!(
                (class.reads_seen - 3_000.0).abs() < 1e-6,
                "{} reads seen",
                class.reads_seen
            );
            assert!(
                (class.misplaced - want * 66_000.0).abs() < 0.1,
                "{} misplaced against {}",
                class.misplaced,
                want * 66_000.0
            );
            assert_eq!(fit.sites, 15);
            // The log-likelihood at the fitted rate: a read shows the reference with probability
            // `share` and the alternative with `(1 − m)(1 − e)`, which is `1 − share` less the
            // misreads to the two other bases, `(1 − share)·(1 − e)/(1 − e/3)`.
            let ln_likelihood =
                1_580.0 * float::ln(share) + 64_420.0 * float::ln((1.0 - share) * 0.997 / 0.999);
            assert!(
                (fit.ln_likelihood - ln_likelihood).abs() < 1e-3 * ln_likelihood.abs(),
                "{} against {ln_likelihood}",
                fit.ln_likelihood
            );
        }

        /// **A rate is held inside its bounds.** Sites settled on the alternative homozygote
        /// whose reads all show the reference would put the rate at one; it stops at 0.9. Sites
        /// with no reference read would put it at zero or below; it stops at 1e-7.
        #[test]
        fn a_rate_stops_at_its_bounds() {
            let k = class_index(3, IN_PLACE);
            let all_reference = vec![settled(AA, k, 200, 0, 1.0); 3];
            assert_eq!(fit_read_group(&all_reference).classes[k].rate, 0.9);
            let no_reference = vec![settled(AA, k, 0, 200, 1.0); 3];
            assert_eq!(fit_read_group(&no_reference).classes[k].rate, 1e-7);
        }

        /// **What a misplaced read shows at a reference-homozygous site has a closed form too.**
        /// With the rate fixed by sites settled on the alternative homozygote (1,000 reference
        /// reads in 10,000, so `m` = (0.1 − 0.001)/0.999), a read at a site settled on the
        /// reference homozygote shows the alternative with probability
        /// `(1 − m)·e/3 + m·v`, `v` the share of misplaced reads that show it, and the
        /// reference with `(1 − m)(1 − e) + m(1 − v)`. 40 alternative reads against 960 make
        /// the first 40/960 of the second: `v` = 0.3938.
        #[test]
        fn the_stray_share_at_settled_reference_sites_is_the_closed_form() {
            let k = class_index(3, IN_PLACE);
            let mut sites = vec![settled(AA, k, 20, 180, 1.0); 50];
            sites.extend(vec![settled(RR, k, 192, 8, 1.0); 5]);
            let fit = fit_read_group(&sites);
            let m = (0.1 - 0.001) / 0.999;
            assert!(
                (fit.classes[k].rate - m).abs() < 1e-6,
                "rate {}",
                fit.classes[k].rate
            );
            // A = (1 − m)·0.001 + m·v and R = (1 − m)·0.997 + m·(1 − v) with A/R = 40/960.
            let ratio = 40.0 / 960.0;
            let v = (ratio * ((1.0 - m) * 0.997 + m) - (1.0 - m) * 0.001) / (m * (1.0 + ratio));
            // The fit stops when a round moves `v` by less than 1 in 10,000, which leaves it
            // within 1 in 10,000 of the closed form (each move is about 0.4 of the one before).
            assert!(
                (fit.stray_alternative - v).abs() < 1e-4,
                "{} against {v}",
                fit.stray_alternative
            );
        }

        /// The value of `v` at which the fit's update leaves it unchanged, for sites settled on
        /// the reference homozygote that show 40 alternative reads against 960 at rate `m`:
        /// `A/R = 40/960` with `A = (1 − m)·e/3 + m·v` and `R = (1 − m)(1 − e) + m(1 − v)`.
        fn settled_stray_share(m: f64) -> f64 {
            let ratio = 40.0 / 960.0;
            (ratio * ((1.0 - m) * 0.997 + m) - (1.0 - m) * 0.001) / (m * (1.0 + ratio))
        }

        /// **The fit as it stopped until 2026-12-25**, over the same rounds: it ended with the
        /// first round whose log-likelihood gained less than 1 part in 10 million on the round
        /// before, a fall included. Returns the numbers it ended with, the rounds run, and
        /// whether the round that ended it was a fall.
        fn fit_stopped_on_the_likelihood_gain(sites: &[FitSite]) -> (FittedNumbers, usize, bool) {
            let mut numbers = FittedNumbers::at_the_start(START_RATE, 1);
            let mut counts = RoundCounts::over(1);
            let mut last = f64::NEG_INFINITY;
            for round in 0..MAX_ROUNDS {
                counts.count(sites, &numbers);
                numbers = numbers.updated_from(&counts);
                if counts.ln_likelihood - last < 1e-7 * counts.ln_likelihood.abs() {
                    return (numbers, round + 1, counts.ln_likelihood < last);
                }
                last = counts.ln_likelihood;
            }
            (numbers, MAX_ROUNDS, false)
        }

        /// The fixture whose log-likelihood falls: five sites settled on the alternative
        /// homozygote with 20 reference reads in 200, five on the reference homozygote with 8
        /// alternative reads in 200, one class, reads of error 0.003.
        fn sites_whose_likelihood_falls(class: usize) -> Vec<FitSite> {
            let mut sites = vec![settled(AA, class, 20, 180, 1.0); 5];
            sites.extend(vec![settled(RR, class, 192, 8, 1.0); 5]);
            sites
        }

        /// **The fit goes on while its numbers move, also through a round that lowers the
        /// log-likelihood.** In the fixture the rate comes from the five AA sites alone and
        /// jumps from its start of 0.001 to 0.099 in one round, which lowers the likelihood of
        /// the five RR sites until `v` follows: −888.6, −517.4, −518.7. Stopped on the gain, the
        /// fit ended there, at `v` = 0.898. Its rounds come to rest at 0.394, where the
        /// log-likelihood is −496.6.
        #[test]
        fn the_fit_goes_on_through_a_round_that_lowers_the_likelihood() {
            let k = class_index(3, IN_PLACE);
            let sites = sites_whose_likelihood_falls(k);
            // The three log-likelihoods, and where the old rule left the fit.
            let mut numbers = FittedNumbers::at_the_start(START_RATE, 1);
            let mut counts = RoundCounts::over(1);
            for want in [-888.6, -517.4, -518.7] {
                counts.count(&sites, &numbers);
                assert!(
                    (counts.ln_likelihood - want).abs() < 0.05,
                    "{}",
                    counts.ln_likelihood
                );
                numbers = numbers.updated_from(&counts);
            }
            let (stopped, rounds, on_a_fall) = fit_stopped_on_the_likelihood_gain(&sites);
            assert_eq!((rounds, on_a_fall), (3, true));
            assert!((stopped.stray - 0.898).abs() < 1e-3, "{}", stopped.stray);

            let fit = fit_read_group(&sites);
            assert!(fit.converged, "not converged after {} rounds", fit.rounds);
            eprintln!("falls: rounds 3 -> {}", fit.rounds);
            let m = (0.1 - 0.001) / 0.999;
            assert!(
                (fit.classes[k].rate - m).abs() < 1e-6,
                "rate {}",
                fit.classes[k].rate
            );
            let v = settled_stray_share(m);
            assert!((v - 0.3938).abs() < 1e-4, "{v}");
            assert!(
                (fit.stray_alternative - v).abs() < 1e-4,
                "{} against {v}, after {} rounds",
                fit.stray_alternative,
                fit.rounds
            );
            // The log-likelihood reported is that of the numbers returned (the review's value at
            // `v` = 0.394), not that of the round before.
            assert!(
                (fit.ln_likelihood - -496.6).abs() < 0.05,
                "{}",
                fit.ln_likelihood
            );
        }

        /// **Where the log-likelihood only rises, the fit ends where it ended before.** With 50
        /// AA sites in place of 5 no round lowers it, and the old rule stopped on a small gain,
        /// not a fall, after 13 rounds with `v` at 0.39401; the fit now runs 15 and ends at
        /// 0.39385, against a closed form of 0.39382. The rate is the same to 1 part in a million.
        #[test]
        fn where_the_likelihood_only_rises_the_fit_ends_where_it_did() {
            let k = class_index(3, IN_PLACE);
            let mut sites = vec![settled(AA, k, 20, 180, 1.0); 50];
            sites.extend(vec![settled(RR, k, 192, 8, 1.0); 5]);
            let (before, rounds_before, on_a_fall) = fit_stopped_on_the_likelihood_gain(&sites);
            assert!(!on_a_fall);
            let fit = fit_read_group(&sites);
            assert!(fit.converged);
            eprintln!(
                "rises: rounds {rounds_before} -> {}, rate {} -> {}, v {} -> {}",
                fit.rounds,
                before.rate[k],
                fit.classes[k].rate,
                before.stray,
                fit.stray_alternative
            );
            assert!((fit.classes[k].rate - before.rate[k]).abs() < 1e-6 * before.rate[k]);
            assert!((fit.stray_alternative - before.stray).abs() < 5e-4);
            // And the new answer is the closed form, closer than the old one was.
            let m = (0.1 - 0.001) / 0.999;
            assert!((fit.classes[k].rate - m).abs() < 1e-6);
            assert!((fit.stray_alternative - settled_stray_share(m)).abs() < 1e-4);
        }

        /// **A fit that reaches its round cap says it has not converged.** The falling fixture
        /// needs more than three rounds; cut at three it reports three rounds and
        /// `converged` false, and the same fit left to run reports fewer than [`MAX_ROUNDS`].
        #[test]
        fn a_fit_stopped_by_the_round_cap_says_so() {
            let sites = sites_whose_likelihood_falls(class_index(3, IN_PLACE));
            let cut = only(fit_within_rounds(&sites, 1, 3, START_RATE, &[]));
            assert_eq!((cut.rounds, cut.converged), (3, false));
            let whole = fit_read_group(&sites);
            assert!(
                whole.converged && whole.rounds < MAX_ROUNDS,
                "{} rounds",
                whole.rounds
            );
            // A fit with nothing to learn stops after one round, converged.
            let empty = fit_read_group(&[]);
            assert_eq!((empty.rounds, empty.converged), (1, true));
        }

        /// **The stop test counts a rate's move as a share of the rate, and a weight's and
        /// `v_RR`'s as the plain difference.** A rate going from 1 in 1,000 to 1.01 in 1,000 has
        /// moved by 0.01, a weight going from 0.50 to 0.47 by 0.03, `v_RR` from 0.50 to 0.52 by
        /// 0.02.
        #[test]
        fn the_largest_change_counts_a_rate_as_a_ratio_and_a_share_as_a_difference() {
            let start = FittedNumbers::at_the_start(START_RATE, 1);
            let moved = |change: &dyn Fn(&mut FittedNumbers)| {
                let mut next = start.clone();
                change(&mut next);
                start.largest_change_to(&next)
            };
            assert_eq!(moved(&|_| ()), 0.0);
            assert!((moved(&|next| next.rate[0] = 1.01e-3) - 0.01).abs() < 1e-12);
            assert!((moved(&|next| next.weights = [0.2, 0.47, 0.33]) - 0.03).abs() < 1e-12);
            assert!((moved(&|next| next.stray = 0.52) - 0.02).abs() < 1e-12);
        }

        /// **What the new stop rule costs and changes on the file's simulated read groups**
        /// (run with `--nocapture` for the table): on every one the fit converges under the
        /// cap, and no class that holds 100 reads moves by more than 0.05 Phred from where the
        /// old rule left it.
        #[test]
        fn on_the_simulated_read_groups_the_fit_converges_under_the_cap() {
            let world = planted();
            for (sites, depth, seed) in [
                (6_000, 30, 1),
                (2_000, 15, 3),
                (20_000, 60, 4),
                (6_000, 300, 5),
            ] {
                let (sites_of, _) = simulate(&world, sites, depth, seed);
                let (before, rounds_before, on_a_fall) =
                    fit_stopped_on_the_likelihood_gain(&sites_of);
                let fit = fit_read_group(&sites_of);
                assert!(
                    fit.converged,
                    "{sites} sites at {depth}: {} rounds",
                    fit.rounds
                );
                let mut worst: f64 = 0.0;
                for &(class, ..) in &world.classes {
                    if fit.classes[class].reads_seen >= MIN_CLASS_READS {
                        worst = worst.max(
                            (phred(fit.classes[class].rate) - phred(before.rate[class])).abs(),
                        );
                    }
                }
                eprintln!(
                    "simulated {sites} sites at {depth} reads: rounds {rounds_before} -> {}, old rule \
                     stopped on a fall: {on_a_fall}, largest move of a class rate {worst:.4} Phred, \
                     v_RR {:.4} -> {:.4}",
                    fit.rounds, before.stray, fit.stray_alternative
                );
                assert!(worst < 0.05, "{worst} Phred");
            }
        }

        /// **The genotype weights over the sites that share them are those sites' shares, by
        /// weight**, and a settled site adds nothing to them. Deep sites whose reads leave no
        /// doubt: 6 of weight 1 all reference, 2 of weight 1 half and half, 1 of weight 2 all
        /// alternative, and 50 settled on the alternative homozygote. The weights are 0.6, 0.2
        /// and 0.2.
        #[test]
        fn the_genotype_weights_are_the_shared_sites_shares_by_weight() {
            let k = class_index(TOP_MAPQ_PART, IN_PLACE);
            let shared = |reference: u32, alternative: u32, weight: f64| FitSite {
                prior: SitePrior::Shared,
                reads: in_one_read_group(vec![ClassReads {
                    class: k,
                    reference,
                    alternative,
                    error: 0.001,
                }]),
                weight,
            };
            let mut sites = vec![shared(60, 0, 1.0); 6];
            sites.extend(vec![shared(30, 30, 1.0); 2]);
            sites.push(shared(0, 60, 2.0));
            sites.extend(vec![settled(AA, k, 0, 60, 1.0); 50]);
            let fit = fit_read_group(&sites);
            for (got, want) in fit.genotype_weights.iter().zip([0.6, 0.2, 0.2]) {
                assert!((got - want).abs() < 1e-6, "{:?}", fit.genotype_weights);
            }
        }

        /// **A site is set aside by the Poisson chance of its reference reads, counted from the
        /// number seen**, with the base error added to the rate and the rule's two guards. A
        /// class fitted at 0.0005 on 10,000 reads, reads of error 0.003: 200 reads expect
        /// 200·(0.0005 + 0.001) = 0.3 reference reads, and three or more have chance
        /// `1 − e^(−0.3)·(1 + 0.3 + 0.045)` = 0.0036, above 1 in 1,000: kept. Four or more have
        /// 0.00027: set aside. (Without the base error the mean is 0.1 and three reads have
        /// chance 0.00015.) One reference read never sets a site aside, nor do reference reads
        /// that are a fifth of the site.
        #[test]
        fn a_site_is_set_aside_by_the_chance_of_the_reference_reads_it_shows() {
            let k = class_index(3, IN_PLACE);
            let fit = fit_with(&[(k, 10_000.0, 0.0005)]);
            let site = |reference: u32, alternative: u32| {
                [ClassReads {
                    class: k,
                    reference,
                    alternative,
                    error: 0.003,
                }]
            };
            let mapqs = MapqSpan::up_to(60);
            assert!((poisson_at_least(3, 0.3) - 0.003_599_5).abs() < 1e-6);
            assert!((poisson_at_least(0, 0.3) - 1.0).abs() < 1e-15);
            assert!(!improbable_in_one_read_group(
                &site(3, 197),
                &fit,
                mapqs,
                0.0
            ));
            assert!(improbable_in_one_read_group(
                &site(4, 196),
                &fit,
                mapqs,
                0.0
            ));
            // One reference read in 1,000 of a class fitted at 1 in 10 million, error 1e-9: its
            // chance is 1 in 10,000, and still it sets nothing aside.
            let one = [ClassReads {
                class: k,
                reference: 1,
                alternative: 999,
                error: 1e-9,
            }];
            assert!(poisson_at_least(1, 1_000.0 * (1e-7 + 1e-9 / 3.0)) < SET_ASIDE_TAIL);
            assert!(!improbable_in_one_read_group(
                &one,
                &fit_with(&[(k, 1e6, 1e-7)]),
                mapqs,
                0.0
            ));
            assert!(!improbable_in_one_read_group(
                &site(4, 16),
                &fit,
                mapqs,
                0.0
            ));
            assert!(improbable_in_one_read_group(&site(4, 17), &fit, mapqs, 0.0));
            // A class seen in fewer than 100 reads is judged by the aligner's stated chance for
            // its mapping quality (10^−2.45 = 0.0035 at mapping qualities 20 to 29), not by a
            // rate fitted on so little: 100 reads then expect 100·(0.0035 + 0.001) = 0.45
            // reference reads, three have chance 0.011 and the site is kept, where the thin
            // class's own fitted rate of 1e-7 would expect 0.1 and set it aside.
            let low = class_index(2, IN_PLACE);
            let thin = fit_with(&[(low, 50.0, 1e-7)]);
            let three = [ClassReads {
                class: low,
                reference: 3,
                alternative: 97,
                error: 0.003,
            }];
            assert!(!improbable_in_one_read_group(&three, &thin, mapqs, 0.0));
            assert!(improbable_in_one_read_group(
                &three,
                &fit_with(&[(low, 5_000.0, 1e-7)]),
                mapqs,
                0.0
            ));
        }
    }

    /// **Collapsed repeats beside heterozygotes** (spec §3.3, amended 2026-12-25;
    /// `doc/devel/reports/misplaced_reads_and_heterozygotes_2026-12-25.md`): the fit must not
    /// call a heterozygote an alternative homozygote with half its reads misplaced.
    mod collapsed_repeats {
        use super::*;

        const TOP: usize = TOP_MAPQ_PART * PLACEMENTS + IN_PLACE;
        const LOW: usize = 3 * PLACEMENTS + IN_PLACE;
        const ERROR: f64 = 5e-4;

        /// A sample's sites: how many of each kind, its reads a site, and its foreign share.
        #[derive(Clone, Copy)]
        struct Sample {
            heterozygotes: usize,
            homozygotes: usize,
            /// Sites of a repeat the reference holds one copy of and the sample three to six:
            /// that many times the depth, the alternative in one of the copies, or, at one site in
            /// five, in all but one.
            collapsed: usize,
            depth: u32,
            /// The share of reads from another individual, who lacks one in three of the
            /// alternative alleles this sample carries.
            foreign: f64,
        }

        /// Draw the sample's sites, each of half to one and a half times the mean depth. Every
        /// read has the top MAPQ at 6 in 7 true sites (HG002 at 30 reads: 6,583 of the 7,653
        /// where all of 10 reads or more show the alternative), and 9 reads in 10 at the seventh;
        /// at a collapsed repeat 3 reads in 4 have it.
        fn sites_of(sample: Sample, seed: u64) -> Vec<FitSite> {
            let mut sites = all_sites_of(sample, seed);
            // The census keeps a site where a tenth of the reads, and two, show the alternative.
            sites.retain(|site| {
                let (reference, alternative) = site.reads_by_allele();
                alternative >= 2 && 10 * alternative >= reference + alternative
            });
            sites
        }

        /// The same before the census's choice: two samples that differ in their foreign share alone
        /// have a site of the same kind at each place.
        fn all_sites_of(sample: Sample, seed: u64) -> Vec<FitSite> {
            let mut draws = Draws(seed);
            let mut out = Vec::new();
            let kinds = [
                (sample.heterozygotes, Some(0.5)),
                (sample.homozygotes, Some(1.0)),
                (sample.collapsed, None),
            ];
            for (count, true_share) in kinds {
                for _ in 0..count {
                    let depth = (f64::from(sample.depth) * (0.5 + draws.next())) as u32;
                    let (share, depth, low) = match true_share {
                        Some(share) if draws.next() < 1.0 / 7.0 => (share, depth, 0.1),
                        Some(share) => (share, depth, 0.0),
                        None => {
                            let copies = 3 + (draws.next() * 4.0) as u32;
                            let one = 1.0 / f64::from(copies);
                            let share = if draws.next() < 0.2 { 1.0 - one } else { one };
                            (share, depth * copies, 0.25)
                        }
                    };
                    // The other individual's two copies at this site.
                    let of_foreign = f64::from(
                        u8::from(draws.next() < 2.0 / 3.0) + u8::from(draws.next() < 2.0 / 3.0),
                    ) / 2.0;
                    let mut reads = [TOP, LOW].map(|class| ClassReads {
                        class,
                        reference: 0,
                        alternative: 0,
                        error: ERROR,
                    });
                    for _ in 0..depth {
                        let of = &mut reads[usize::from(draws.next() < low)];
                        let carried = if draws.next() < sample.foreign {
                            of_foreign
                        } else {
                            share
                        };
                        let mut alternative = draws.next() < carried;
                        if draws.next() < ERROR / 3.0 {
                            alternative = !alternative;
                        }
                        if alternative {
                            of.alternative += 1;
                        } else {
                            of.reference += 1;
                        }
                    }
                    out.push(FitSite {
                        prior: SitePrior::Shared,
                        reads: in_one_read_group(
                            reads
                                .into_iter()
                                .filter(|r| r.reference + r.alternative > 0)
                                .collect(),
                        ),
                        weight: 1.0,
                    });
                }
            }
            out
        }

        fn floor_of(sample: Sample, seed: u64) -> (f64, ReadGroupFit) {
            let fit = fit_one_read_group(
                &sites_of(sample, seed),
                MapqSpan::up_to(60),
                true,
                1.0 / 3.0,
            );
            let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
            (table.floor.expect("a floor"), fit)
        }

        /// The outbred plant: many heterozygotes, and more collapsed sites than true ones.
        const PLANT: Sample = Sample {
            heterozygotes: 3_000,
            homozygotes: 1_500,
            collapsed: 12_000,
            depth: 20,
            foreign: 0.0,
        };

        /// **A sample with no misplaced read at all gets a floor near zero, however many of its
        /// sites are collapsed repeats.** With the heterozygote's share fitted, as it was until
        /// 2026-12-25, this fixture's floor came out at 0.200 and its foreign share at the cap
        /// of one half: the many reads of the repeats drew the heterozygote's share down to
        /// 0.37 of the top class, and heterozygotes went over to the alternative homozygote.
        #[test]
        fn collapsed_repeats_do_not_turn_heterozygotes_into_misplaced_reads() {
            let plant = Sample {
                heterozygotes: 1_500,
                homozygotes: 600,
                collapsed: 8_000,
                depth: 8,
                foreign: 0.0,
            };
            let (floor, fit) = floor_of(plant, 11);
            assert!(floor < 3e-3, "floor {floor}");
            let measured = fit.floor.expect("measured apart");
            assert_eq!(measured.doubt(1.0 / 3.0), None);
        }

        /// **A real share of foreign reads is still measured**, in each kind of sample the caller
        /// has to work on: the outbred plant, an inbred line with one heterozygote in fifty
        /// sites, a human at 30 reads and one at 200. Planted 0, 1, 5 and 10 in 100, the share
        /// read off the floor is within a quarter of the truth, or half a read in 100.
        #[test]
        fn a_foreign_share_is_recovered_with_and_without_collapsed_repeats() {
            let line = Sample {
                heterozygotes: 60,
                homozygotes: 3_000,
                collapsed: 3_000,
                ..PLANT
            };
            let human = Sample {
                heterozygotes: 6_000,
                homozygotes: 4_000,
                collapsed: 1_000,
                depth: 30,
                foreign: 0.0,
            };
            let deep = Sample {
                heterozygotes: 1_500,
                homozygotes: 1_000,
                collapsed: 250,
                depth: 200,
                ..human
            };
            for (name, sample) in [
                ("outbred plant", PLANT),
                ("inbred line", line),
                ("human, 30 reads", human),
                ("human, 200 reads", deep),
            ] {
                for foreign in [0.0, 0.01, 0.05, 0.1] {
                    let (floor, fit) = floor_of(Sample { foreign, ..sample }, 23);
                    let share = foreign_share(floor, 1.0 / 3.0);
                    eprintln!("{name}: planted {foreign}, recovered {share:.4}");
                    assert!(
                        (share - foreign).abs() < (0.25 * foreign).max(0.005),
                        "{name}: planted {foreign}, recovered {share}"
                    );
                    assert_eq!(
                        fit.floor.expect("measured").doubt(1.0 / 3.0),
                        None,
                        "{name}"
                    );
                }
            }
        }

        /// The reads of `sites`, all of one read group, dealt one by one to `read_groups` others.
        fn dealt(sites: &[FitSite], read_groups: usize, seed: u64) -> Vec<FitSite> {
            let mut draws = Draws(seed);
            sites
                .iter()
                .map(|site| {
                    let mut of_each: Vec<Vec<ClassReads>> = vec![Vec::new(); read_groups];
                    for (_, r) in &site.reads {
                        let empty = ClassReads {
                            reference: 0,
                            alternative: 0,
                            ..*r
                        };
                        let mut dealt = vec![empty; read_groups];
                        for read in 0..r.reference + r.alternative {
                            let to = &mut dealt[(draws.next() * read_groups as f64) as usize];
                            if read < r.reference {
                                to.reference += 1;
                            } else {
                                to.alternative += 1;
                            }
                        }
                        for (group, of_class) in of_each.iter_mut().zip(dealt) {
                            if of_class.reference + of_class.alternative > 0 {
                                group.push(of_class);
                            }
                        }
                    }
                    let reads = of_each
                        .into_iter()
                        .enumerate()
                        .flat_map(|(group, reads)| reads.into_iter().map(move |r| (group, r)))
                        .collect();
                    FitSite {
                        reads,
                        ..site.clone()
                    }
                })
                .collect()
        }

        /// A human at 18 reads a position.
        const HUMAN_AT_18: Sample = Sample {
            heterozygotes: 6_000,
            homozygotes: 4_000,
            collapsed: 500,
            depth: 18,
            foreign: 0.0,
        };

        fn fit_dealt(sites: &[FitSite], read_groups: usize) -> Vec<ReadGroupFit> {
            let group = ReadGroupToFit {
                mapqs: MapqSpan::up_to(60),
                paired: true,
            };
            fit_own_reads(sites, &vec![group; read_groups], 1.0 / 3.0)
        }

        fn share_of(fit: &ReadGroupFit) -> f64 {
            let floor = fit.floor.expect("measured");
            assert_eq!(floor.doubt(1.0 / 3.0), None);
            foreign_share(floor.class.rate, 1.0 / 3.0)
        }

        /// **Dividing a sample's reads into read groups does not make them look misplaced.** A human
        /// at 18 reads with no foreign read, dealt into 8 read groups of about 2 reads each: every
        /// read group's foreign share stays under 2 reads in 1,000, as the whole sample's does. Until
        /// 2027-01-02 each read group's sites were judged from its own two reads, and HG002 dealt so
        /// came out at 22 to 29 foreign reads in 100.
        #[test]
        fn a_sample_in_many_read_groups_gets_no_foreign_share_from_its_heterozygotes() {
            let sites = sites_of(HUMAN_AT_18, 31);
            let whole = fit_dealt(&sites, 1);
            assert!(share_of(&whole[0]) < 2e-3, "{}", share_of(&whole[0]));
            let divided = dealt(&sites, 8, 32);
            let fits = fit_dealt(&divided, 8);
            assert_eq!(fits.len(), 8);
            let mut reads = 0.0;
            for fit in &fits {
                assert!(share_of(fit) < 2e-3, "{}", share_of(fit));
                reads += fit.classes[TOP].reads_seen;
            }
            // Each read is counted once, in its own read group.
            let of_the_whole = whole[0].classes[TOP].reads_seen;
            assert!(
                (reads - of_the_whole).abs() < 0.01 * of_the_whole,
                "{reads} reads over the read groups, {of_the_whole} in the sample"
            );
            // The fault itself, so that this test is known to see it: the first read group fitted
            // alone, at the sites where it shows the alternative.
            let apart: Vec<FitSite> = divided
                .iter()
                .map(|site| FitSite {
                    reads: site
                        .reads
                        .iter()
                        .filter(|(g, _)| *g == 0)
                        .copied()
                        .collect(),
                    ..site.clone()
                })
                .filter(|site| site.reads_by_allele().1 > 0)
                .collect();
            let alone = fit_dealt(&apart, 1)[0].classes[TOP].rate;
            assert!(alone > 0.03, "{alone}");
        }

        /// **Foreign reads in one read group of four are found there and not in the others**, and
        /// foreign reads in all four are found in all: 5 and 10 in 100, each share within a third of
        /// the truth, and under 5 in 1,000 in the clean read groups.
        #[test]
        fn foreign_reads_are_measured_in_the_read_groups_that_hold_them() {
            for foreign in [0.05, 0.1] {
                let all = Sample {
                    foreign,
                    ..HUMAN_AT_18
                };
                for fit in fit_dealt(&dealt(&sites_of(all, 41), 4, 42), 4) {
                    let share = share_of(&fit);
                    assert!(
                        (share - foreign).abs() < foreign / 3.0,
                        "{foreign}: {share}"
                    );
                }

                // The same genotypes drawn twice, clean and not: the clean sites keep three read
                // groups, the others give the fourth.
                let clean = all_sites_of(HUMAN_AT_18, 43);
                let dirty = all_sites_of(all, 43);
                let mixed: Vec<FitSite> = dealt(&clean, 4, 44)
                    .into_iter()
                    .zip(dealt(&dirty, 4, 45))
                    .map(|(clean, dirty)| FitSite {
                        reads: clean
                            .reads
                            .into_iter()
                            .filter(|(group, _)| *group != 2)
                            .chain(dirty.reads.into_iter().filter(|(group, _)| *group == 2))
                            .collect::<Vec<_>>(),
                        ..clean
                    })
                    .map(|mut site| {
                        site.reads.sort_by_key(|(group, r)| (*group, r.class));
                        site
                    })
                    .collect();
                for (group, fit) in fit_dealt(&mixed, 4).iter().enumerate() {
                    let share = share_of(fit);
                    if group == 2 {
                        assert!(
                            (share - foreign).abs() < foreign / 3.0,
                            "{foreign}: {share}"
                        );
                    } else {
                        assert!(share < 5e-3, "read group {group} at {foreign}: {share}");
                    }
                }
            }
        }

        /// **The floor is measured only where every read has the top MAPQ.** 500 homozygous sites
        /// of 20 top-MAPQ reads with one reference read in every fourth site (125 in 10,000), and
        /// 500 more, each with one read of a lower MAPQ and one reference read among 20 of the
        /// top: the floor is the first set's, not the 625 in 20,000 of both.
        #[test]
        fn the_floor_is_read_where_every_read_has_the_top_mapq() {
            let top = |reference: u32| ClassReads {
                class: TOP,
                reference,
                alternative: 20 - reference,
                error: 1e-6,
            };
            let low = ClassReads {
                class: LOW,
                reference: 0,
                alternative: 1,
                error: 1e-6,
            };
            let site = |reads| FitSite {
                prior: SitePrior::Shared,
                reads: in_one_read_group(reads),
                weight: 1.0,
            };
            let mut sites: Vec<FitSite> = (0..500)
                .map(|at| site(vec![top(u32::from(at % 4 == 0))]))
                .collect();
            sites.extend((0..500).map(|_| site(vec![low, top(1)])));
            let fit = fit_one_read_group(&sites, MapqSpan::up_to(60), true, 1.0 / 3.0);
            let measured = fit.floor.expect("measured apart");
            assert_eq!(measured.sites, 500);
            assert!(
                (measured.class.rate - 0.0125).abs() < 1e-5,
                "{:?}",
                measured.class
            );
            // The floor's class is held at it where the other classes are fitted.
            assert_eq!(fit.classes[TOP].rate, measured.class.rate);
            let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
            assert_eq!(table.floor, Some(measured.class.rate));
            // Without one site of top-MAPQ reads alone there is no floor, and so no table.
            let fit = fit_one_read_group(&sites[500..], MapqSpan::up_to(60), true, 1.0 / 3.0);
            let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
            assert_eq!(table.floor, None);
            assert!(table.entries.iter().all(Option::is_none));
        }

        /// **A floor is doubted where its two starts end more than a Phred apart, and where it
        /// stands for half the reads or more**; one on too few reads is not judged, being absent.
        #[test]
        fn a_floor_the_reads_do_not_decide_or_that_is_half_the_reads_is_doubted() {
            let floor = |low: f64, high: f64, reads: f64| MeasuredFloor {
                class: ClassFit {
                    reads,
                    misplaced: reads * low,
                    rate: low,
                    reads_seen: reads,
                },
                rate_from_the_high_start: high,
                sites: 1_000,
            };
            let third = 1.0 / 3.0;
            assert_eq!(floor(1e-3, 1.2e-3, 1e4).doubt(third), None);
            assert!(matches!(
                floor(1e-3, 1.3e-3, 1e4).doubt(third),
                Some(FloorDoubt::TheStartsDisagree { .. })
            ));
            assert_eq!(floor(1e-7, 8e-7, 1e4).doubt(third), None);
            // 0.16 over a third is 0.48 of the reads; 0.17 is 0.51.
            assert_eq!(floor(0.16, 0.16, 1e4).doubt(third), None);
            let doubt = floor(0.17, 0.17, 1e4).doubt(third);
            assert!(matches!(
                doubt,
                Some(FloorDoubt::MostReadsWouldBeForeign { .. })
            ));
            assert!(
                doubt
                    .expect("doubted")
                    .to_string()
                    .contains("a half or more")
            );
            assert_eq!(floor(0.4, 0.8, 99.0).doubt(third), None);
        }
    }
}
