//! **The misplacement table: how often a read of each class was placed here from another copy the
//! reference holds**, fitted per read group without a truth set (`doc/devel/ng/spec/read_stray.md`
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
//! own_RA: alternative with chance h_k (1 − e) + (1 − h_k) e/3, h_k the heterozygote's
//!         alternative share in class k, which lets reference bias grow as MAPQ falls
//! stray:  at AA the reference; at RR the alternative with chance v_RR; at RA with chance v_RA
//! ```
//!
//! A misplaced read shows the reference base at an alternative homozygote because the other copy
//! usually carries the reference base where this sample's copy has changed. That is what makes
//! `m_k` measurable: its reads at AA sites showing the reference beyond their base errors, and
//! **only there is it learned**: each round counts a class's misplaced reads under AA and divides
//! by the reads AA holds (spec §3.3, amended 2026-12-14). In a heterozygote `m_k` and `h_k` trade
//! against each other, and an RR site was found because alternative reads were seen; learned
//! from all three, the top class came out 3 in 1,000 on HG002 30x against a truth near 1 in
//! 10,000. `v_RR` and `v_RA` are fitted, one number each. The fit is EM over the sites, the genotype
//! weights shared over sites ([`SitePrior::Shared`]) or given per site by the other samples
//! ([`SitePrior::Settled`]).
//!
//! Prototype: `tmp/rs/em_fit.py`; measurements: `read_stray_phase1_2026-12-13.md` §3.8.
//!
//! # From fitted rates to the table
//!
//! [`table_of`] turns one read group's fit, with its sample's other read groups' fits, into the
//! table calling reads (spec §3.2, §3.3):
//!
//! - **the floor** `φ` is the fitted rate of the top MAPQ class with its mate in place (unpaired,
//!   for a single-end read group): misreads are already in `own`, so what is left at the top class
//!   is foreign reads and the sample's own differences from the genotype it was fitted against,
//!   the same at every MAPQ;
//! - every other class's chance is its fitted rate less `φ`, and **never below the aligner's own
//!   stated value** at the class's middle MAPQ; the top class with its mate in place keeps the
//!   stated value;
//! - a class with fewer than [`MIN_CLASS_READS`] reads borrows the rate of its MAPQ class over
//!   every mate placement, then of the sample's read groups pooled; failing both it is absent.
//!
//! # Classes
//!
//! A class is an index: its MAPQ part times [`PLACEMENTS`] plus its mate placement, the MAPQ part
//! the band number (MAPQ / 10) below the read group's top MAPQ and [`TOP_MAPQ_PART`] at it
//! (`crate::read::read_class`); a class with the other copy's fingerprint (spec §3.5) adds
//! [`FINGERPRINTED`].

use crate::float;

/// Mate placements per MAPQ part: in place, elsewhere, unpaired (`MatePlacement::index`).
pub const PLACEMENTS: usize = 3;

/// The MAPQ part of the top class.
pub const TOP_MAPQ_PART: usize = 26;

/// What a fingerprinted class adds to its unfingerprinted index (spec §3.5), the same offset as
/// `ReadClassCode::FINGERPRINT_OFFSET`.
pub const FINGERPRINTED: usize = (TOP_MAPQ_PART + 1) * PLACEMENTS;

/// How many class indices there are: unfingerprinted, then fingerprinted.
pub const CLASSES: usize = 2 * FINGERPRINTED;

/// The placement index of a read whose mate is in place.
pub const IN_PLACE: usize = 0;

/// The placement index of a read from a single-end library.
pub const UNPAIRED: usize = 2;

/// **The fewest reads a class needs at the fit's sites to keep its own rate** (spec §3.2).
pub const MIN_CLASS_READS: f64 = 100.0;

/// The EM stops after this many rounds, or when the log-likelihood gains less than
/// [`CONVERGED_RELATIVE_GAIN`] of itself in one.
pub const MAX_ROUNDS: usize = 300;

/// See [`MAX_ROUNDS`].
pub const CONVERGED_RELATIVE_GAIN: f64 = 1e-7;

/// Fitted rates are kept within these, as the prototype kept them.
const RATE_BOUNDS: (f64, f64) = (1e-7, 0.9);

/// **Research switches of the fingerprint prototype** (`impl_plan/read_stray_fingerprint.md`),
/// read once a process: `PVC_FINGERPRINT_FLOOR=plain` reads the floor from the unfingerprinted top
/// class alone (default: pooled with the fingerprinted one); `PVC_FINGERPRINT_SET_ASIDE=whole`
/// judges and sets aside sites on all their reads, as before fingerprints (default: on the
/// unfingerprinted reads, keeping the fingerprinted ones). For measurement, not an interface.
fn research_switch(name: &'static str) -> Option<&'static str> {
    use std::sync::OnceLock;
    static FLOOR: OnceLock<Option<String>> = OnceLock::new();
    static SET_ASIDE: OnceLock<Option<String>> = OnceLock::new();
    let cell = match name {
        "PVC_FINGERPRINT_FLOOR" => &FLOOR,
        "PVC_FINGERPRINT_SET_ASIDE" => &SET_ASIDE,
        _ => return None,
    };
    cell.get_or_init(|| std::env::var(name).ok()).as_deref()
}

/// The class index of MAPQ part `mapq_part` and placement `placement`.
#[must_use]
pub fn class_index(mapq_part: usize, placement: usize) -> usize {
    mapq_part * PLACEMENTS + placement
}

/// The class index of the fingerprinted class of MAPQ part `mapq_part` and placement `placement`.
#[must_use]
pub fn fingerprinted_index(mapq_part: usize, placement: usize) -> usize {
    FINGERPRINTED + class_index(mapq_part, placement)
}

/// The MAPQ part of class index `class`, fingerprinted or not.
#[must_use]
pub fn mapq_part_of(class: usize) -> usize {
    (class % FINGERPRINTED) / PLACEMENTS
}

/// The mate placement of class index `class`, fingerprinted or not.
#[must_use]
pub fn placement_of(class: usize) -> usize {
    class % PLACEMENTS
}

/// Whether class index `class` is fingerprinted.
#[must_use]
pub fn is_fingerprinted(class: usize) -> bool {
    class >= FINGERPRINTED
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

/// **One site of the fit**: its prior and its reads by class.
#[derive(Debug, Clone, PartialEq)]
pub struct FitSite {
    pub prior: SitePrior,
    pub reads: Vec<ClassReads>,
    /// How many sites this one stands for: 1, or more where the sites were sampled
    /// ([`SiteSample`]).
    pub weight: f64,
}

/// **One class's fitted rate**, with the reads it rests on.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ClassFit {
    /// Reads of the class the AA genotype holds at the fit's sites: each site's reads times its AA
    /// posterior, the reads `m_k` is learned from.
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
    /// `h_k`, the heterozygote's alternative share, per class index.
    pub heterozygote_alternative_share: Vec<f64>,
    /// `v_RR`, `v_RA`.
    pub stray_alternative: [f64; 2],
    /// The genotype weights RR, RA, AA over the [`SitePrior::Shared`] sites.
    pub genotype_weights: [f64; 3],
    pub sites: usize,
    pub rounds: usize,
    pub ln_likelihood: f64,
}

/// **Fit one read group's misplacement rates by EM** (module documentation).
///
/// Sites with no reads are ignored. With no sites the fit has no reads in any class, so every
/// class is absent downstream.
#[must_use]
pub fn fit_read_group(sites: &[FitSite]) -> ReadGroupFit {
    let mut rate = vec![1e-3; CLASSES];
    let mut share = vec![0.5; CLASSES];
    let mut stray = [0.5, 0.5];
    let mut weights = [0.2, 0.5, 0.3];
    let mut last = f64::NEG_INFINITY;
    let mut rounds = 0;
    let mut ln_likelihood = f64::NEG_INFINITY;
    let mut misplaced = vec![0.0; CLASSES];
    // **`m_k` is taught by the AA genotype alone** (spec §3.3, amended 2026-12-14): misplaced reads
    // counted under AA, over the reads AA holds. In a heterozygote `m_k` and `h_k` trade against
    // each other; at RR the site was found because alternative reads were seen.
    let mut aa_reads = vec![0.0; CLASSES];
    // The same without the sites' weights: what the class's rate rests on ([`ClassFit::reads_seen`]).
    let mut aa_reads_seen = vec![0.0; CLASSES];
    // A fit with no site that has reads learns nothing, however many rounds it runs: every
    // class stays empty. Stopped after the first, it gives the same fit (review 2026-12-20,
    // finding 22).
    let any_reads = sites.iter().any(|site| !site.reads.is_empty());
    for round in 0..MAX_ROUNDS {
        rounds = round + 1;
        let mut sums = Sums::default();
        misplaced.iter_mut().for_each(|m| *m = 0.0);
        aa_reads.iter_mut().for_each(|m| *m = 0.0);
        aa_reads_seen.iter_mut().for_each(|m| *m = 0.0);
        let mut het_alt = vec![0.0; CLASSES];
        let mut het_own = vec![0.0; CLASSES];
        ln_likelihood = 0.0;
        let ln_weights = weights.map(float::ln);
        for site in sites {
            if site.reads.is_empty() {
                continue;
            }
            // ln P(reads | g) for each genotype.
            let mut ln_l = [0.0; 3];
            for r in &site.reads {
                let p = read_probabilities(r, rate[r.class], share[r.class], stray);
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
            ln_likelihood += site.weight * total;
            let posterior = joint.map(|j| float::exp(j - total));
            if matches!(site.prior, SitePrior::Shared) {
                for (sum, p) in sums.genotypes.iter_mut().zip(posterior) {
                    *sum += site.weight * p;
                }
            }
            let aa_posterior_unweighted = posterior[2];
            let posterior = posterior.map(|p| site.weight * p);
            // The expected misplaced reads, by genotype and allele.
            for r in &site.reads {
                let p = read_probabilities(r, rate[r.class], share[r.class], stray);
                let m = rate[r.class];
                for g in 0..3 {
                    let s = stray_of(g, stray);
                    let tau_ref = m * s.reference / p[g].reference;
                    let tau_alt = m * s.alternative / p[g].alternative;
                    let n_ref = posterior[g] * f64::from(r.reference);
                    let n_alt = posterior[g] * f64::from(r.alternative);
                    if g == 2 {
                        misplaced[r.class] += n_ref * tau_ref + n_alt * tau_alt;
                        aa_reads[r.class] += n_ref + n_alt;
                        aa_reads_seen[r.class] +=
                            aa_posterior_unweighted * f64::from(r.reference + r.alternative);
                    }
                    if g < 2 {
                        sums.stray_alternative[g] += n_alt * tau_alt;
                        sums.stray_reads[g] += n_ref * tau_ref + n_alt * tau_alt;
                    }
                    if g == 1 {
                        het_alt[r.class] += n_alt * (1.0 - tau_alt);
                        het_own[r.class] += n_ref * (1.0 - tau_ref) + n_alt * (1.0 - tau_alt);
                    }
                }
            }
        }
        for k in 0..CLASSES {
            if aa_reads[k] > 0.0 {
                rate[k] = (misplaced[k] / aa_reads[k]).clamp(RATE_BOUNDS.0, RATE_BOUNDS.1);
            }
            if het_own[k] > 0.0 {
                share[k] = (het_alt[k] / het_own[k]).clamp(0.05, 0.95);
            }
        }
        for (g, value) in stray.iter_mut().enumerate() {
            if sums.stray_reads[g] > 0.0 {
                *value = (sums.stray_alternative[g] / sums.stray_reads[g]).clamp(1e-4, 1.0 - 1e-4);
            }
        }
        let shared: f64 = sums.genotypes.iter().sum();
        if shared > 0.0 {
            weights = sums.genotypes.map(|w| (w / shared).max(1e-12));
        }
        if !any_reads || ln_likelihood - last < CONVERGED_RELATIVE_GAIN * ln_likelihood.abs() {
            break;
        }
        last = ln_likelihood;
    }
    let classes = (0..CLASSES)
        .map(|k| ClassFit {
            reads: aa_reads[k],
            misplaced: misplaced[k],
            rate: if aa_reads[k] > 0.0 { rate[k] } else { 0.0 },
            reads_seen: aa_reads_seen[k],
        })
        .collect();
    ReadGroupFit {
        classes,
        heterozygote_alternative_share: share,
        stray_alternative: stray,
        genotype_weights: weights,
        sites: sites.iter().filter(|s| !s.reads.is_empty()).count(),
        rounds,
        ln_likelihood,
    }
}

#[derive(Default)]
struct Sums {
    genotypes: [f64; 3],
    stray_alternative: [f64; 2],
    stray_reads: [f64; 2],
}

#[derive(Clone, Copy)]
struct AlleleProbabilities {
    reference: f64,
    alternative: f64,
}

fn stray_of(genotype: usize, stray: [f64; 2]) -> AlleleProbabilities {
    match genotype {
        0 | 1 => AlleleProbabilities {
            reference: 1.0 - stray[genotype],
            alternative: stray[genotype],
        },
        _ => AlleleProbabilities {
            reference: 1.0,
            alternative: 0.0,
        },
    }
}

/// A read's chance of showing each allele under RR, RA and AA.
fn read_probabilities(
    r: &ClassReads,
    rate: f64,
    share: f64,
    stray: [f64; 2],
) -> [AlleleProbabilities; 3] {
    let e = r.error;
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

/// **Whether a settled site may teach the fit** (spec §3.3): not if two or more of its reads
/// disagree with the genotype it is settled on and they are 20 in 100 or more of its reads. A
/// misplacement rate does not produce such a share; a hidden duplication or a wrong settled
/// genotype does. **One read alone never sets a site aside**: at three reads a site, one misplaced
/// read is a third of it, and setting such sites aside removes exactly the reads the rate is
/// measured from (found building this, 2026-12-13: the planted 3x rates came out as zero). A site
/// settled on no genotype (no prior of 0.999 or more) is not a settled site at all.
#[must_use]
pub fn settled_site_teaches(prior: [f64; 3], reads: &[ClassReads]) -> bool {
    let reference: u32 = reads.iter().map(|r| r.reference).sum();
    let alternative: u32 = reads.iter().map(|r| r.alternative).sum();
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

/// **A deep sample's fit, with the sites its own rates find improbable set aside** (spec §3.3,
/// amended 2026-12-14). Fit on every site; set aside each site that looks homozygous for the
/// alternative (reference reads under [`SET_ASIDE_SHARE`] of it) yet holds two or more reference
/// reads, a count whose chance under the fitted rates is below [`SET_ASIDE_TAIL`]
/// ([`site_improbable_under_aa`]); refit, judging every site afresh against the new fit, until the
/// sites kept stop changing, at most [`SET_ASIDE_ROUNDS`] times.
///
/// **Reads carrying the other copy's fingerprint** (spec §3.5) are left out of the judgement, which
/// asks only whether a site's unfingerprinted reads are improbable; and a site set aside that holds
/// fingerprinted reads is kept without its unfingerprinted reference reads, so that its
/// fingerprinted reads still teach their classes (the sites set aside are where they are) and its
/// alternative reads still say the site is homozygous. A site without fingerprinted reads is set
/// aside whole, as before. Leaving those reference reads out lowers the unfingerprinted classes'
/// rates a little, in proportion to the share of the fit's sites set aside (on HG002 30x, about
/// 256 in a 63-Mb region under the rule before fingerprints).
///
/// **The test is against the fit, not a fixed share**, so it separates the two things a fixed share
/// cannot. A copy the reference lacks puts reference reads at a site far above the read group's
/// rates, and is set aside. Contamination raises the rates themselves, and the sites showing it
/// stay. Measured on HG002 30x mixed with HG003: a fixed 5 % share set aside the contaminated
/// sites, and the foreign share stopped near 1.4 % whatever the contamination.
#[must_use]
pub fn fit_own_reads(sites: &[FitSite], mapqs: MapqSpan) -> ReadGroupFit {
    let mut fit = fit_read_group(sites);
    let mut set_aside_before = 0;
    let mut unfingerprinted = Vec::new();
    for _ in 0..SET_ASIDE_ROUNDS {
        let mut set_aside = 0;
        let whole = research_switch("PVC_FINGERPRINT_SET_ASIDE") == Some("whole");
        let kept: Vec<FitSite> = sites
            .iter()
            .filter_map(|site| {
                if whole {
                    if site_improbable_under_aa(&site.reads, &fit, mapqs) {
                        set_aside += 1;
                        return None;
                    }
                    return Some(site.clone());
                }
                unfingerprinted.clear();
                unfingerprinted.extend(site.reads.iter().filter(|r| !is_fingerprinted(r.class)));
                if !site_improbable_under_aa(&unfingerprinted, &fit, mapqs) {
                    return Some(site.clone());
                }
                set_aside += 1;
                if unfingerprinted.len() == site.reads.len() {
                    return None;
                }
                let reads: Vec<ClassReads> = site
                    .reads
                    .iter()
                    .map(|r| {
                        if is_fingerprinted(r.class) {
                            *r
                        } else {
                            ClassReads { reference: 0, ..*r }
                        }
                    })
                    .filter(|r| r.reference + r.alternative > 0)
                    .collect();
                Some(FitSite {
                    prior: site.prior,
                    reads,
                    weight: site.weight,
                })
            })
            .collect();
        if set_aside == set_aside_before {
            break;
        }
        set_aside_before = set_aside;
        fit = fit_read_group(&kept);
    }
    fit
}

/// **Whether a site that looks homozygous for the alternative shows more reference reads than
/// `fit` allows**: two or more, under [`SET_ASIDE_SHARE`] of its reads, and the chance of that many
/// or more below [`SET_ASIDE_TAIL`]. The count expected at an AA site is each read's class rate
/// plus a third of its base error, summed; a class the fit holds fewer than [`MIN_CLASS_READS`]
/// reads of counts at its stated chance. The tail is Poisson in that sum.
#[must_use]
pub fn site_improbable_under_aa(reads: &[ClassReads], fit: &ReadGroupFit, mapqs: MapqSpan) -> bool {
    let reference: u32 = reads.iter().map(|r| r.reference).sum();
    let alternative: u32 = reads.iter().map(|r| r.alternative).sum();
    let total = f64::from(reference + alternative);
    if reference < 2 || f64::from(reference) >= SET_ASIDE_SHARE * total {
        return false;
    }
    let expected: f64 = reads
        .iter()
        .map(|r| {
            let class = fit.classes[r.class];
            let rate = if class.reads_seen >= MIN_CLASS_READS {
                class.rate
            } else {
                stated_chance(mapq_part_of(r.class), mapqs)
            };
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

/// At most this many refits in [`fit_own_reads`].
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
    /// Every fingerprinted class of its read group (a fingerprinted class only, spec §3.5).
    PooledOverFingerprinted,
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
    let floor_placement = if paired { IN_PLACE } else { UNPAIRED };
    let floor_class = class_index(TOP_MAPQ_PART, floor_placement);
    // **The floor is read over the top class with its mate in place, fingerprinted and not
    // together** (spec §3.5): the fingerprint moves the other copy's reads out of the floor's class,
    // and the floor is the rate of every read the aligner placed with full confidence. Without
    // fingerprinted reads the pool is the floor's class itself.
    let fingerprinted_top = own.classes[fingerprinted_index(TOP_MAPQ_PART, floor_placement)];
    let floor_fit = if fingerprinted_top.reads > 0.0
        && research_switch("PVC_FINGERPRINT_FLOOR") != Some("plain")
    {
        pooled([own.classes[floor_class], fingerprinted_top].into_iter())
    } else {
        own.classes[floor_class]
    };
    let floor = (floor_fit.reads_seen >= MIN_CLASS_READS).then_some(floor_fit.rate);
    let phi = floor.unwrap_or(0.0);
    let mut entries = vec![None; CLASSES];
    // Every fingerprinted class of the read group pooled: a fingerprinted class's second fallback.
    let all_fingerprinted = pooled(own.classes[FINGERPRINTED..].iter().copied());
    for (offset, fingerprinted) in [(0, false), (FINGERPRINTED, true)] {
        for mapq_part in 0..=TOP_MAPQ_PART {
            if mapqs.leaves_out(mapq_part) {
                continue;
            }
            let stated = stated_chance(mapq_part, mapqs);
            let over_mates =
                pooled((0..PLACEMENTS).map(|p| own.classes[offset + class_index(mapq_part, p)]));
            for placement in 0..PLACEMENTS {
                let k = offset + class_index(mapq_part, placement);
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
                } else if fit.reads > 0.0 && over_mates.reads_seen >= MIN_CLASS_READS {
                    Some((over_mates, ClassWarrant::PooledOverMates))
                } else if fingerprinted
                    && fit.reads > 0.0
                    && all_fingerprinted.reads_seen >= MIN_CLASS_READS
                {
                    Some((all_fingerprinted, ClassWarrant::PooledOverFingerprinted))
                } else if fit.reads > 0.0 && over_groups.reads_seen >= MIN_CLASS_READS {
                    Some((over_groups, ClassWarrant::PooledOverReadGroups))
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

/// **The sites kept per read group and tier** for a deep sample's fit ([`SiteSample`]). The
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

/// **A deep sample's sites, sampled to a bound**: two tiers, sites with a read below the top MAPQ
/// and sites without, each holding at most [`SITES_KEPT_PER_TIER`]. A site is kept when its key's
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
            .any(|r| mapq_part_of(r.class) != TOP_MAPQ_PART);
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

    /// **The kept sites without their keys**, once no more sites will be offered: what the census
    /// stores ([`SampledSites`]). Each site keeps its reads and its tier; the prior and the weight
    /// it was offered with are dropped, since every site a deep sample offers has the shared prior
    /// and the weight follows from the tier's cutoff.
    #[must_use]
    pub fn finish(self) -> SampledSites {
        SampledSites {
            tiers: self.tiers.map(|tier| SampledTier {
                cutoff: tier.cutoff,
                sites: tier.sites.into_iter().map(|(_, site)| site.reads).collect(),
            }),
        }
    }
}

/// **How many sites one kept below `cutoff` stands for**: `2⁶⁴ / cutoff`, or one while the tier
/// kept every site it was offered.
fn weight_of_a_site_kept_below(cutoff: Option<u64>) -> f64 {
    cutoff.map_or(1.0, |cutoff| TWO_TO_THE_64 / cutoff as f64)
}

/// **A deep read group's sites as the census keeps them** (`read_stray.md` §3.3): each tier's kept
/// sites and the cutoff that kept them. What [`SiteSample`] holds once no more sites will be
/// offered, without the keys that chose them.
///
/// **The cutoff and not the weight**, so that the weight [`fit_sites`](Self::fit_sites) gives is
/// computed by the same expression as [`SiteSample::into_sites`]'s and is the same to the bit.
#[derive(Debug, Clone, PartialEq)]
pub struct SampledSites {
    /// Sites with every read at the top MAPQ, then sites with a read below it.
    pub tiers: [SampledTier; 2],
}

/// **One tier of [`SampledSites`].**
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SampledTier {
    /// Keys below this were kept; `None` while every site offered was.
    pub cutoff: Option<u64>,
    /// Each kept site's reads, one entry a class, sorted by class; in the order offered.
    pub sites: Vec<Vec<ClassReads>>,
}

impl SampledSites {
    /// **A read group that offered no site**: two empty tiers.
    #[must_use]
    pub fn empty() -> Self {
        Self {
            tiers: [SampledTier::default(), SampledTier::default()],
        }
    }

    /// How many sites the two tiers keep together.
    #[must_use]
    pub fn len(&self) -> usize {
        self.tiers.iter().map(|tier| tier.sites.len()).sum()
    }

    /// Whether neither tier keeps a site.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// **The fit's sites**: the shared prior, each site weighted by how many sites of its tier it
    /// stands for. The same values, in the same order, as [`SiteSample::into_sites`] gives for the
    /// same offers.
    #[must_use]
    pub fn fit_sites(&self) -> Vec<FitSite> {
        let mut out = Vec::with_capacity(self.len());
        for tier in &self.tiers {
            let weight = weight_of_a_site_kept_below(tier.cutoff);
            out.extend(tier.sites.iter().map(|reads| FitSite {
                prior: SitePrior::Shared,
                reads: reads.clone(),
                weight,
            }));
        }
        out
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
    /// Count a site settled on `prior` (RR, RA, AA). Only alternative homozygotes measure the rate
    /// without knowing what a misplaced read shows elsewhere; anything else is not counted.
    pub fn add(&mut self, prior: [f64; 3], reads: &[ClassReads]) {
        if prior[2] < SETTLED_PRIOR || reads.is_empty() {
            return;
        }
        if !settled_site_teaches(prior, reads) {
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
            heterozygote_alternative_share: vec![0.5; CLASSES],
            stray_alternative: [0.5, 0.5],
            genotype_weights: [0.0, 0.0, 1.0],
            sites: self.sites as usize,
            rounds: 0,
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
                reads,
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
            reads: vec![ClassReads {
                class,
                reference: 1,
                alternative: 1,
                error: 1e-3,
            }],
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

    /// **The census's sites give the fit the sites the first pass gives it**, to the bit: the same
    /// reads, the same order, the same weights, with a tier that kept everything and a tier whose
    /// cutoff halved twice.
    #[test]
    fn the_census_form_of_a_site_sample_gives_the_fit_the_same_sites() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let below = class_index(2, IN_PLACE);
        let site = |i: u64, below_top: bool| FitSite {
            prior: SitePrior::Shared,
            reads: if below_top {
                vec![
                    ClassReads {
                        class: below,
                        reference: (i % 3) as u32,
                        alternative: 2,
                        error: 1e-3 + i as f64 * 1e-9,
                    },
                    ClassReads {
                        class: fingerprinted_index(TOP_MAPQ_PART, IN_PLACE),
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
            },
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
        let census = first_pass.clone().finish();
        assert!(census.tiers[0].cutoff.is_some(), "the top tier overflowed");
        assert!(census.tiers[1].cutoff.is_none(), "the lower tier did not");

        let expected = first_pass.into_sites();
        let got = census.fit_sites();
        assert_eq!(got.len(), expected.len());
        assert_eq!(got.len(), census.len());
        for (got, expected) in got.iter().zip(&expected) {
            assert_eq!(got.prior, expected.prior);
            assert_eq!(got.weight.to_bits(), expected.weight.to_bits());
            assert_eq!(got.reads.len(), expected.reads.len());
            for (g, e) in got.reads.iter().zip(&expected.reads) {
                assert_eq!(
                    (g.class, g.reference, g.alternative, g.error.to_bits()),
                    (e.class, e.reference, e.alternative, e.error.to_bits())
                );
            }
        }
        assert!(SampledSites::empty().fit_sites().is_empty());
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
                if settled_site_teaches([0.0005, 0.0005, 0.999], &site.reads) {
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
            heterozygote_alternative_share: vec![0.5; CLASSES],
            stray_alternative: [0.5, 0.5],
            genotype_weights: [0.2, 0.5, 0.3],
            sites: 1,
            rounds: 1,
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

    /// **Fingerprinted classes** (spec §3.5): the floor is read over the top in-place class
    /// fingerprinted and not together; a thick fingerprinted class keeps its own rate less the
    /// floor; a thin one with no thick fingerprinted class of its MAPQ band borrows every
    /// fingerprinted class of the read group; the top fingerprinted class is fitted, not stated.
    #[test]
    fn fingerprinted_classes_pool_among_themselves_and_share_the_floor() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let top_f = fingerprinted_index(TOP_MAPQ_PART, IN_PLACE);
        let low_f = fingerprinted_index(2, IN_PLACE);
        let thin_f = fingerprinted_index(4, 1);
        let fit = fit_with(&[
            (top, 99_000.0, 0.001),
            (top_f, 1_000.0, 0.301),
            (low_f, 400.0, 0.4),
            (thin_f, 10.0, 0.5),
        ]);
        let table = table_of(&fit, &[&fit], MapqSpan::up_to(60), true);
        // (99 + 301) / 100,000 = 0.004.
        let floor = table.floor.expect("a floor");
        assert!((floor - 0.004).abs() < 1e-12, "{floor}");
        let entry = table.entries[top_f].expect("fitted");
        assert_eq!(entry.warrant, ClassWarrant::Fitted);
        assert!((entry.chance - 0.297).abs() < 1e-12);
        let entry = table.entries[low_f].expect("fitted");
        assert!((entry.chance - 0.396).abs() < 1e-12);
        let entry = table.entries[thin_f].expect("borrowed");
        assert_eq!(entry.warrant, ClassWarrant::PooledOverFingerprinted);
        // (301 + 160 + 5) / 1,410 reads, less the floor.
        assert!((entry.chance - (466.0 / 1_410.0 - 0.004)).abs() < 1e-12);
        assert!((entry.reads - 1_410.0).abs() < 1e-9);
        // The unfingerprinted top class keeps its stated value.
        assert_eq!(
            table.entries[top].expect("stated").warrant,
            ClassWarrant::Stated
        );
    }

    /// **A site set aside keeps its fingerprinted reads** (spec §3.5): its unfingerprinted
    /// reference reads go, its alternative reads and its fingerprinted reads stay; a site without
    /// fingerprinted reads goes whole. Judged on the unfingerprinted reads alone.
    #[test]
    fn a_site_set_aside_keeps_its_fingerprinted_reads() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let top_f = fingerprinted_index(TOP_MAPQ_PART, IN_PLACE);
        let reads = |class, reference, alternative| ClassReads {
            class,
            reference,
            alternative,
            error: 1e-3,
        };
        let aa = |extra: Vec<ClassReads>| FitSite {
            prior: SitePrior::Shared,
            reads: [vec![reads(top, 0, 30)], extra].concat(),
            weight: 1.0,
        };
        // 3,000 clean AA sites; 200 sites with 4 unfingerprinted reference reads and 4
        // fingerprinted ones; 200 with 4 unfingerprinted reference reads alone.
        let mut sites: Vec<FitSite> = (0..3_000).map(|_| aa(vec![])).collect();
        sites.extend((0..200).map(|_| aa(vec![reads(top, 4, 0), reads(top_f, 4, 1)])));
        sites.extend((0..200).map(|_| aa(vec![reads(top, 4, 0)])));
        let fit = fit_own_reads(&sites, MapqSpan::up_to(60));
        // The fingerprinted class learns from the sites set aside: 4 reads in 5 misplaced.
        let f = fit.classes[top_f];
        assert!(f.reads > 900.0, "{f:?}");
        assert!(f.rate > 0.5, "{f:?}");
        // The unfingerprinted class keeps no reference read of a site set aside.
        assert!(fit.classes[top].rate < 1e-3, "{:?}", fit.classes[top]);
    }

    /// Without fingerprinted reads the floor is the top in-place class's own fitted rate, exactly.
    #[test]
    fn without_fingerprinted_reads_the_floor_is_the_top_class_rate() {
        let top = class_index(TOP_MAPQ_PART, IN_PLACE);
        let fit = fit_with(&[(top, 12_345.0, 0.000_7)]);
        assert_eq!(
            table_of(&fit, &[&fit], MapqSpan::up_to(60), true).floor,
            Some(0.000_7)
        );
    }

    /// A thin class borrows its MAPQ class over the mate placements, then over the read groups;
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
                reads: vec![read(top, 0, 30)],
                weight,
            })
            .collect();
        sites.push(FitSite {
            prior: SitePrior::Shared,
            reads: vec![read(top, 0, 30), read(thin, 1, 1)],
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
            reads: Vec::new(),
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
        assert!(!site_improbable_under_aa(&reads, &fit, MapqSpan::up_to(60)));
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
        assert_eq!(
            FINGERPRINTED,
            usize::from(ReadClassCode::FINGERPRINT_OFFSET)
        );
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

        fn settled(prior: [f64; 3], class: usize, reference: u32, alternative: u32, weight: f64) -> FitSite {
            FitSite {
                prior: SitePrior::Settled(prior),
                reads: vec![ClassReads { class, reference, alternative, error: 0.003 }],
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
            assert!((class.rate - want).abs() < 1e-6, "{} against {want}", class.rate);
            assert!((class.reads - 66_000.0).abs() < 1e-6, "{} weighted reads", class.reads);
            assert!((class.reads_seen - 3_000.0).abs() < 1e-6, "{} reads seen", class.reads_seen);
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
            let ln_likelihood = 1_580.0 * float::ln(share)
                + 64_420.0 * float::ln((1.0 - share) * 0.997 / 0.999);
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
            // The fit stops at a gain of 1 part in 10 million of the log-likelihood, which leaves the
            // rate within 2 in 100,000 here.
            assert!((fit.classes[k].rate - m).abs() < 5e-5, "rate {}", fit.classes[k].rate);
            // A = (1 − m)·0.001 + m·v and R = (1 − m)·0.997 + m·(1 − v) with A/R = 40/960.
            let ratio = 40.0 / 960.0;
            let v = (ratio * ((1.0 - m) * 0.997 + m) - (1.0 - m) * 0.001) / (m * (1.0 + ratio));
            assert!(
                (fit.stray_alternative[0] - v).abs() < 2e-3,
                "{} against {v}",
                fit.stray_alternative[0]
            );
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
                reads: vec![ClassReads { class: k, reference, alternative, error: 0.001 }],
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
            assert!(
                (fit.heterozygote_alternative_share[k] - 0.5).abs() < 1e-3,
                "{}",
                fit.heterozygote_alternative_share[k]
            );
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
                [ClassReads { class: k, reference, alternative, error: 0.003 }]
            };
            let mapqs = MapqSpan::up_to(60);
            assert!((poisson_at_least(3, 0.3) - 0.003_599_5).abs() < 1e-6);
            assert!((poisson_at_least(0, 0.3) - 1.0).abs() < 1e-15);
            assert!(!site_improbable_under_aa(&site(3, 197), &fit, mapqs));
            assert!(site_improbable_under_aa(&site(4, 196), &fit, mapqs));
            // One reference read in 1,000 of a class fitted at 1 in 10 million, error 1e-9: its
            // chance is 1 in 10,000, and still it sets nothing aside.
            let one = [ClassReads { class: k, reference: 1, alternative: 999, error: 1e-9 }];
            assert!(poisson_at_least(1, 1_000.0 * (1e-7 + 1e-9 / 3.0)) < SET_ASIDE_TAIL);
            assert!(!site_improbable_under_aa(&one, &fit_with(&[(k, 1e6, 1e-7)]), mapqs));
            assert!(!site_improbable_under_aa(&site(4, 16), &fit, mapqs));
            assert!(site_improbable_under_aa(&site(4, 17), &fit, mapqs));
            // A class seen in fewer than 100 reads is judged by the aligner's stated chance for
            // its mapping quality (10^−2.45 = 0.0035 at mapping qualities 20 to 29), not by a
            // rate fitted on so little: 100 reads then expect 100·(0.0035 + 0.001) = 0.45
            // reference reads, three have chance 0.011 and the site is kept, where the thin
            // class's own fitted rate of 1e-7 would expect 0.1 and set it aside.
            let low = class_index(2, IN_PLACE);
            let thin = fit_with(&[(low, 50.0, 1e-7)]);
            let three = [ClassReads { class: low, reference: 3, alternative: 97, error: 0.003 }];
            assert!(!site_improbable_under_aa(&three, &thin, mapqs));
            assert!(site_improbable_under_aa(&three, &fit_with(&[(low, 5_000.0, 1e-7)]), mapqs));
        }
    }
}
