//! How much of a sample's DNA came from a different plant.
//!
//! Design: `doc/devel/ng/spec/parameter_prepass_joint_fit.md` §3.4. Measured before it was
//! built: `doc/devel/ng/reports/joint_contamination_2026-08-12.md`, whose numbers this module
//! is a port of rather than a reinvention.
//!
//! # What carries the number: a library, not a plant
//!
//! **A second plant's DNA gets in while the library is being prepared, or on the sequencing
//! machine — so what is contaminated is a library, and the contaminating source is another
//! plant.** Two libraries made from one plant can therefore differ, one carrying stray reads and
//! the other none, and one number for the whole plant cannot say that. The fraction is a
//! property of the chemistry and takes the grain everything else about the chemistry takes:
//! **the read group** (`parameter_prepass.md` §1.1, owner 2026-08-19). It matters at about one
//! sample in ten of a real archive: of 1,707 tomato samples surveyed, 157 carry more than one
//! library, four of them 7, 16, 16 and 42.
//!
//! **Splitting the fraction does not split the panel, and that distinction is the whole cost
//! argument.** Of the eleven quantities below, only the read counts a fraction is fitted from
//! change grain. Which positions are markers, the allele frequency at each, every sample's place
//! on the panel's axes of variation, the line fitted through those places, and the homozygote
//! excess are all computed from a sample's reads pooled over its libraries, exactly as before —
//! because a genotype and an ancestry belong to the plant, and both its libraries carry them.
//! **So the measured penalty for estimating frequencies within groups of twelve — about 0.015 on
//! every sample — does not apply here**: every frequency is still fitted from the whole panel
//! (`reports/contamination_grain_decomposition_2026-08-20.md`).
//!
//! **What does shrink is the depth behind one fraction.** A plant whose reads are spread over
//! `L` libraries gives each fraction about a `1/L` share of them, which moves each estimate down
//! the depth axis rather than off it.
//!
//! *One fraction a plant, fitted from all its reads and copied onto every library, was this
//! module's grain until 2026-08-20, and both were kept in one build until 2026-11-28 so they could
//! be compared on one drawn panel. With one library a plant the two give the same number by
//! arithmetic, and on a drawn plant with one library contaminated at 6% and its other clean, one
//! number for the plant came out below the contaminated library's and was copied onto the clean
//! one.*
//!
//! # What contamination is, and what makes it hard
//!
//! A second seedling in the tube, or a neighbouring library on the same sequencing run, puts a
//! small share of another individual's reads into this sample's. It is **invisible wherever the
//! two plants carry the same allele**, and where they differ it shows as a *small* share of
//! reads carrying the other allele. That smallness is what tells it from a heterozygote, whose
//! two alleles are balanced.
//!
//! To call a share of reads "unexpected" the estimator has to know what to expect, which is
//! **the allele frequency of the population the contaminant came from**. Use one frequency for
//! the whole panel and a diverged accession's own alleles look unexpected everywhere — and the
//! measured consequence is not a false alarm but the opposite:
//!
//! > On a panel of four subpopulations at `F_st` 0.20, a pooled frequency returns **0.005 for a
//! > sample truly contaminated at 3%**, and exactly zero for one at 1%. Both pass any threshold
//! > as clean. **Structure does not invent contamination; it hides it.**
//!
//! # What is done instead, and the one thing not to do
//!
//! **Every sample gets its own allele frequency at every position, and the panel is never
//! partitioned to get it.** Splitting the panel into groups and estimating within each is worse
//! than ignoring structure altogether — it adds about 0.015 to every sample's estimate and puts
//! 41 to 47 of 50 clean samples over a 1% threshold — because twelve samples are too few to
//! estimate a frequency from, and a *noisy* frequency manufactures contamination for the mirror
//! image of the reason a *smoothly wrong* one hides it.
//!
//! So each sample gets a few coordinates in the cohort's own axes of variation, and at each
//! position the allele frequency is fitted as **a straight line in those coordinates, using
//! every sample**. A sample alone at one end of an axis gets its own frequency, and what it
//! borrows from the panel is the *slope* — how fast frequency changes along the axis — never a
//! neighbour's allele counts. There is no threshold anywhere, so an admixed accession simply
//! gets an intermediate frequency.
//!
//! **A sample is not taken out of the frequency it is judged against, and that was measured
//! rather than assumed.** The line is fitted from every sample's own reads, so a contaminated
//! sample's stray reads move the very frequency that is supposed to be surprised by them, by a
//! share of `(components + 1) / samples`. Removing it is one multiplication a position, and it
//! was built, measured and deleted (2026-11-28):
//!
//! - **At 30 reads a position it buys nothing.** On the drawn panel with one sample contaminated
//!   at 3%, the fraction is 0.0263 with and without it at 40 samples, and 0.0248 with and without
//!   it at 12. A sample's own frequency enters this likelihood only in the prior over that
//!   sample's own genotype, and thirty reads settle a genotype whatever the prior says.
//! - **At three reads a position it destroys the finding.** The contaminated sample reads 0.0174
//!   with it against 0.0102 without — nearer the truth of 0.030 — while the worst clean sample of
//!   the same panel goes from 0.0003 to **0.0192**, above the contaminated one. Where the prior
//!   does decide a genotype, dividing by `1 − leverage` and subtracting a dosage estimated from
//!   three reads costs more in noise than it removes in bias
//!   (`reports/census_depth_resolution_2026-08-16.md` §4).
//!
//! # The refusal, and why it is free
//!
//! **A sample sitting alone at the end of an axis has a fitted frequency that is mostly its own
//! echo**, and by the mechanism above that manufactures contamination: on a panel of 40, 5, 3
//! and 2 accessions with nobody contaminated, the group of two returns a spurious 0.031.
//!
//! How much of its own fitted frequency a sample supplies depends **only on the coordinates**,
//! so it is one number per sample for the whole run and can be computed before a single position
//! is fitted. It tracked the damage exactly on that panel — 0.027, 0.307, 0.429 and 0.857 across
//! the four groups. A sample supplying more than about half of its own frequency is told *not
//! identified* rather than given a number.
//!
//! # What this finds, and what it does not — measured 2026-08-13
//!
//! On forty samples in four subpopulations at `F_st` 0.20 and three reads a position, 400,000
//! positions, one sample contaminated at 3% and one position in thirty mismapped:
//!
//! | | that sample | median of the 39 clean | worst of them |
//! |---|---:|---:|---:|
//! | every position a marker, depth read as the middle of its bin | 0.0251 | 0.0081 | 0.0144 |
//! | **mismapped positions dropped, depth summed over its bin** | **0.0102** | **0.0000** | **0.0003** |
//!
//! **It finds the sample and it understates the fraction.** Thirty times the worst clean sample,
//! which is what a threshold needs — and 0.0102 for a truth of 0.030, which does not move with
//! more markers, so it is a bias rather than noise.
//!
//! The two exclusions are what took the floor from 0.0081 to zero, and they are the two things
//! this module does that a straight reading of `verifyBamID2` would not:
//!
//! - **A position the fit judges more likely mismapped than not is not a marker.** Two stretches
//!   of genome the reference holds once, both piling reads up in one place, put a small share of
//!   unexpected reads into *every* sample — the contamination signature exactly. On 63 tomato
//!   accessions **two markers in five** were such positions — 20,767 of 52,525.
//! - **A sample's reads are scored against every depth its stored code could stand for.** The
//!   count of disagreeing reads is exact, so wherever the depth beside it is a range a
//!   heterozygote's read share lands away from a half for a reason that is not the sample — and
//!   a read share away from a half is what a fraction is made of. A drawn panel with nobody
//!   contaminated and nothing mismapped returned **0.025 at ten reads a position** and **0.0013
//!   at three**, where the ladder was exact; summing over the range returns exactly zero at both.
//!
//! # Why the fraction was half of the truth, and what fixed it — 2026-08-16
//!
//! Summing over the range removed the *floor* and left the *value* at about a third of the
//! truth, and until now that shortfall was recorded as unexplained. It was the ladder: the
//! record's depth code widened from nine reads upwards, so at 30 reads a position a code stood
//! for "between 29 and 36" — a ±12% uncertainty on a read share that a 3% contamination moves by
//! 1.5%. **The signal sat inside the resolution of how the depth was written down.**
//!
//! Giving every depth to the cap a bin of its own takes a genuinely 3%-contaminated sample from
//! **0.0120 to 0.0263**, with all 39 clean samples of the same drawn panel staying at exactly
//! 0.0000 (`reports/census_depth_resolution_2026-08-16.md`). That ladder is what
//! [`for_census`](crate::parameter_estimation::depth_bins::DepthBinEdges::for_census)
//! now builds, so the numbers below — measured on the coarse one — understate what this module
//! returns at depth. The three readings of a sample's own coordinates also collapse onto one
//! value once the depth is exact, which is why that choice no longer buys or costs anything
//! above 8 reads a position.
//!
//! **Together, on the 63 tomato accessions**: the median accession read **0.0684** contaminated
//! with neither exclusion, 0.0300 with the depth summed over, 0.0091 with the mismapped positions
//! dropped, and **0.0000 with both** — the worst accession 0.0090.
//!
//! # What is measured and not adopted: maximising over the sample's own coordinates
//!
//! `verifyBamID2` maximises over the fraction and the intended sample's coordinates together,
//! because contamination drags a sample towards the panel average and the frequency fitted at its
//! observed coordinates therefore sits closer to the contaminant's than the truth.
//! Two readings beside the coordinates as read were built and measured, and deleted on
//! 2026-11-28 (`contamination_floor_and_duplicated_class_2026-08-13.md` §6): dividing the
//! coordinates by `1 − α`, which undoes exactly the drag `α` causes, and searching each axis
//! freely beside `α` within three standard deviations of where the panel put the sample. Undoing
//! the drag moves a drawn 3% sample from 0.0115 to 0.0166 **and the worst clean sample from 0.0008
//! to 0.0046**, so the separation falls from 14× to 3.6×. The attenuation and the floor move
//! together. **The coordinates are taken as read**, and `α` still says *this sample stands out
//! from the panel* rather
//! than *this sample is 1.2% contaminated* — but the panel it stands out from now sits at zero.

use rayon::prelude::*;

use std::collections::BTreeMap;

use crate::float;
use crate::parameter_estimation::depth_bins::DepthBinEdges;
use crate::types::ReadGroupId;

#[cfg(test)]
use super::census::{CensusError, CohortCensusEvidence};
use super::census::{DepthCap, DepthCode, SampleGenericSections};
use crate::linear_algebra;

/// The default number of axes of variation each sample's frequency is a line in.
///
/// **Four by inheritance from `verifyBamID2`, and the specification says so is not an
/// argument** — how many a plant panel needs is set by the panel. It is a parameter for that
/// reason.
pub const DEFAULT_COMPONENTS: usize = 4;

/// How contamination is measured.
///
/// *Five more settings were here until 2026-11-28, each a reading that was measured and not
/// adopted: one fraction a plant rather than one a library, two other readings of where the sample
/// stands on the panel's axes, taking the sample back out of its own frequency, scoring the reads
/// against the middle of a depth code's range, and counting a marker in full rather than weighted
/// by its probability of being ordinary. No command could select them. The module doc and the
/// comments on [`Marker`] and in [`fit_alpha`] keep what each measured.*
#[derive(Clone, PartialEq, Debug)]
pub struct ContaminationConfig {
    /// How many axes of variation each sample's own allele frequency is a straight line in.
    /// Zero leaves every sample scored against one panel-wide frequency, which on a diverged
    /// panel returns 0.005 for a sample truly contaminated at 3%.
    pub components: usize,
    /// **A position more likely than this to be mismapped is not a marker.**
    ///
    /// The probability comes from [`fit`](super::fit), which computes it for every position
    /// and for which it is the whole point of holding the cohort at once. Left in, those
    /// positions put a small share of unexpected reads into every sample at once — the
    /// contamination signature exactly — and on the 63 tomato accessions they took the
    /// median accession from 0.9% to 6.5%.
    pub max_noisy_posterior: f64,
    /// **A position less likely than this to be ordinary and segregating is not a marker** —
    /// see [`marker_weight`].
    pub min_segregating_posterior: f64,
}

impl Default for ContaminationConfig {
    fn default() -> Self {
        Self {
            components: DEFAULT_COMPONENTS,
            max_noisy_posterior: 0.5,
            min_segregating_posterior: 0.5,
        }
    }
}

/// How much of its own fitted frequency a sample may supply before its estimate is refused.
///
/// A sample pulling its fair share supplies `(components + 1) / samples` — 0.10 on a panel of
/// fifty with four axes. At 0.857 the fitted line at that sample's position is that sample's
/// own reading, and the estimate it produces is a reading of its own noise.
pub const MAX_LEVERAGE: f64 = 0.5;

/// A position the cohort varies at, and every sample's reads there.
///
/// **Only positions that vary carry information about who differs from whom**, and at a
/// position where the population carries one allele the two-genotype mixture has nothing to
/// separate.
struct Marker {
    /// Reads on the cohort's most common non-reference allele, **per read group** — one entry
    /// for each (sample, read group) the cohort holds, in [`Units`]'s order.
    ///
    /// **Per read group and not per sample, because this is what a fraction is fitted from**,
    /// and a fraction belongs to the library. The three fields below are keyed the same way.
    /// Everything else in this struct stays per sample or per position, which is the whole
    /// content of the 2026-08-20 change.
    alternative: Vec<u32>,
    depth: Vec<u32>,
    /// The lowest and highest depth each library's stored code stands for. [`fit_alpha`] scores
    /// a library's reads against every depth in that range.
    ///
    /// **The alternative count is exact and the depth need not be**, because the records keep
    /// one code per position and above the cap of 124 reads that code covers a range. Scoring a
    /// heterozygote's reads against the middle of its range puts its read share away from a
    /// half for a reason that has nothing to do with the sample — and a read share away from a
    /// half is exactly what a contamination fraction is. Measured while the ladder still
    /// widened from nine reads upwards, on a drawn panel with nobody contaminated and no
    /// mismapped positions, scoring against the middle: **the median sample came back at 0.0013
    /// at three reads a position, where the ladder was exact, and at 0.025 at ten and at thirty,
    /// where it was not.** Scoring against the whole range returned exactly zero at both.
    depth_low: Vec<u32>,
    depth_high: Vec<u32>,
    /// The panel-wide frequency, with the error rate inverted out of the read share.
    pooled: f64,
    /// The posterior mean number of alternative copies, **per sample**, under a prior at
    /// `pooled`.
    ///
    /// **A raw read fraction is far too noisy to decompose at three reads a position**; the
    /// prior is what makes it usable, and it is the same bootstrap `PCAngsd` starts from.
    ///
    /// **Per sample and not per read group, deliberately.** A genotype belongs to the plant, so
    /// every read the plant produced is evidence for it whichever library prepared them.
    /// Splitting this would split the ancestry decomposition fitted from it, and *that* is the
    /// partitioning whose cost was measured at about 0.015 on every sample's fraction.
    dosage: Vec<f64>,
    /// How much of this position is believed to be an ordinary position rather than a
    /// mismapped one — one minus [`fit`](super::fit)'s posterior. One when the fit was never
    /// asked. A marker's score is weighted by it.
    cleanliness: f64,
}

/// The units one fraction each is fitted for — one per (sample, read group) — and which unit
/// each of a sample's sections pours its reads into.
struct Units {
    /// Which sample each unit belongs to.
    sample: Vec<usize>,
    /// Which read group each unit's number is reported for.
    group: Vec<ReadGroupId>,
    /// Which unit each of a sample's sections pours its reads into, in the order the sections
    /// are lent: `unit_of[sample][section]`.
    unit_of: Vec<Vec<usize>>,
}

impl Units {
    fn of(samples: &[SampleGenericSections<'_>]) -> Self {
        let mut units = Self {
            sample: Vec::new(),
            group: Vec::new(),
            unit_of: Vec::with_capacity(samples.len()),
        };
        for (s, sections) in samples.iter().enumerate() {
            let mut here = Vec::with_capacity(sections.len());
            for (group, _) in sections {
                units.sample.push(s);
                units.group.push(*group);
                here.push(units.sample.len() - 1);
            }
            units.unit_of.push(here);
        }
        units
    }

    fn len(&self) -> usize {
        self.sample.len()
    }
}

/// A position enters only if this many samples put a read on it.
const MIN_SAMPLES_WITH_DATA: usize = 8;

/// …and only if the panel-wide frequency is inside this band.
const MIN_FREQUENCY: f64 = 0.02;

/// The fewest such positions a fit is attempted on; below it the sample is reported as
/// [`NotIdentifiedReason::TooFewMarkers`].
const MIN_MARKERS: usize = 100;

/// The fraction of one read group's reads that came from another individual, or the reason
/// there is no number.
///
/// **An enum and not an `Option<f64>`**: *not identified* and *zero* are different answers, and
/// a caller told "no contamination" would act on it.
#[derive(Clone, PartialEq, Debug)]
pub enum ContaminationEstimate {
    Estimated {
        /// **Restricted to a half.** The likelihood reads sequence only, so it is symmetric: it
        /// cannot tell a sample 20% contaminated from one 80% contaminated, and a swap of two
        /// samples is invisible to it by construction. A number above a half would not be a
        /// stronger claim but a mirror image.
        alpha: f64,
        /// **Whose reads this number was fitted from** — see [`ContaminationSource`]. A fraction
        /// fitted from a library's own reads and one copied onto it from the whole plant are
        /// different claims, and nothing downstream can tell them apart from the value.
        source: ContaminationSource,
        /// How many positions the whole panel varies at — the same count for every read group in
        /// a run, and what sets the resolution the run as a whole can reach.
        panel_markers: u64,
        /// **How many of those positions this read group put a read on, and how many reads it
        /// put there — the evidence this number actually rests on.**
        ///
        /// This is what tells a library *measured clean* from a library *nobody could measure*.
        /// Both come back near zero, because with too little evidence the likelihood is flat and
        /// the search settles at no contamination — which is the right default and the reason
        /// there is no separate refusal for a thin read group. What must not be lost is that one
        /// of them is a measurement and the other is an absence, so the counts travel beside the
        /// value rather than being summarised away.
        markers_with_reads: u64,
        reads_on_markers: u64,
        /// How much of its own fitted allele frequency this read group's **sample** supplied,
        /// against the `(components + 1) / samples` a sample pulling its fair share would. A
        /// property of where the plant sits on the panel's axes, so every read group of one
        /// plant carries the same value.
        leverage: f64,
    },
    NotIdentified {
        reason: NotIdentifiedReason,
    },
}

/// Whose reads a contamination fraction was fitted from.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum ContaminationSource {
    /// Fitted from this read group's own reads.
    ThisReadGroupsReads,
    /// Fitted from every read of the sample, because the sample holds one read group: there the
    /// library's reads and the plant's are the same reads, and no claim about libraries is made.
    TheWholeSamplesReads,
}

/// One sample's answer: **a fraction for each read group its reads came from**, in the order the
/// census lends that sample's sections, which is read group id ascending.
///
/// **A list and not one value**, because that is the change of 2026-08-20: the estimator used to
/// return one number a sample and a sample can hold several libraries that differ.
pub type SampleContaminationEstimates = Vec<(ReadGroupId, ContaminationEstimate)>;

/// **Which samples contamination is fitted for, and who each could have been contaminated by.**
///
/// A sequencing batch is the set of samples sequenced together — one experiment, plate or
/// submission. A contaminating read is far likelier to come from a sample handled beside this one
/// than from a random member of the species, so a sample's contaminant is drawn at the allele
/// frequencies of **the other samples of its batch** (`parameter_prepass_joint_fit.md` §3.4.3). A
/// sample in no batch is not fitted: nobody said it could have been contaminated, and its rows say
/// so rather than carry a fitted zero.
///
/// Keyed by sample **name**, and resolved against the cohort's own order in
/// [`Self::of_each_sample`], so a list built from another ordering of the same samples cannot put
/// a sample in its neighbour's batch.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum ContaminationBatches {
    /// Every sample of the cohort in one batch — what `estimate-contamination` asks for.
    Everyone,
    /// The batch of each sample named; a sample not named is not fitted.
    ByName(BTreeMap<String, u32>),
}

impl ContaminationBatches {
    /// Each sample's batch, in the order `names` gives the samples; `None` for a sample in no
    /// batch.
    #[must_use]
    pub fn of_each_sample(&self, names: &[String]) -> Vec<Option<u32>> {
        match self {
            Self::Everyone => vec![Some(0); names.len()],
            Self::ByName(batch_of) => names
                .iter()
                .map(|name| batch_of.get(name).copied())
                .collect(),
        }
    }
}

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum NotIdentifiedReason {
    /// Fewer than two samples: there is no panel, so there is no frequency to be surprised by.
    NoPanel,
    /// Too few positions where the cohort varies.
    TooFewMarkers,
    /// This sample supplies most of its own fitted frequency, so an estimate from it would be a
    /// reading of its own noise (`MAX_LEVERAGE`).
    OwnFrequencyIsItsOwnEcho,
    /// The run did not ask for contamination: it declared no sequencing batches
    /// (`estimate-parameters --sequencing-batches`). **Not a measurement of zero**: no read group
    /// has a fraction, so the parameters file writes no contamination table and a calling run
    /// treats every read group as uncontaminated (`parameters_file.md` §3.4).
    NotAsked,
    /// The run declared sequencing batches and this sample is in none of them, so its
    /// contamination was not asked for. Its rows carry no measurement and calling treats it as
    /// uncontaminated.
    NotInABatch,
    /// This sample's batch holds no other sample, so nobody it was sequenced beside can have
    /// contaminated it.
    AloneInItsBatch,
}

impl std::fmt::Display for NotIdentifiedReason {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let text = match self {
            Self::NoPanel => "there is no panel to compare against",
            Self::TooFewMarkers => "too few positions where the cohort varies",
            Self::OwnFrequencyIsItsOwnEcho => {
                "this sample supplies most of its own fitted allele frequency"
            }
            Self::NotAsked => "the run declared no sequencing batches",
            Self::NotInABatch => "the sample is in no declared sequencing batch",
            Self::AloneInItsBatch => "no other sample was declared in its sequencing batch",
        };
        f.write_str(text)
    }
}

#[cfg(test)]
/// Every sample's contamination fractions — **one for each read group it holds** — with the
/// samples in the order they are given.
///
/// `error_rate` is **per read group**: the rate at which a read from that library misreads a
/// base, which the fit has already produced at exactly this grain. `hom_excess` is per sample,
/// how much less heterozygous each is than random mating in the panel predicts.
/// `noisy_posterior` is [`fit`](super::fit)'s probability, for every kept position in position
/// order, that the position is mismapped. **An empty slice says the fit was never asked**, and
/// then every position is treated as ordinary — which on real reads returns a floor rather
/// than a measurement.
pub fn fit_contamination(
    cohort: &mut CohortCensusEvidence,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
    hom_excess: &[f64],
    noisy_posterior: &[f32],
    config: &ContaminationConfig,
) -> Result<Vec<SampleContaminationEstimates>, CensusError> {
    let everyone = vec![Some(0); hom_excess.len()];
    fit_contamination_in_batches(
        cohort,
        edges,
        error_rate,
        hom_excess,
        noisy_posterior,
        &everyone,
        config,
    )
}

#[cfg(test)]
/// The same, with each sample's sequencing batch given — `None` for a sample in none.
pub fn fit_contamination_in_batches(
    cohort: &mut CohortCensusEvidence,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
    hom_excess: &[f64],
    noisy_posterior: &[f32],
    batch_of_sample: &[Option<u32>],
    config: &ContaminationConfig,
) -> Result<Vec<SampleContaminationEstimates>, CensusError> {
    // The cap the counts were thinned to. Every sample agrees on it or the cohort was refused
    // before a section was read.
    let cap = cohort
        .terms()
        .map_or(DepthCap::MAX, |terms| terms.depth_cap);
    let groups = cohort.read_groups().to_vec();
    cohort.with_generic(&groups, |lent| {
        fit_contamination_over(
            lent,
            cap,
            edges,
            error_rate,
            hom_excess,
            noisy_posterior,
            &[],
            batch_of_sample,
            config,
        )
    })
}

/// **No fraction for any read group, for one reason** — every (sample, read group) in the order
/// the sections are lent. What a refused panel returns, and what a run told not to estimate
/// contamination returns without looking.
pub(super) fn not_identified_anywhere(
    samples: &[SampleGenericSections<'_>],
    reason: NotIdentifiedReason,
) -> Vec<SampleContaminationEstimates> {
    samples
        .iter()
        .map(|sections| {
            sections
                .iter()
                .map(|(group, _)| (*group, ContaminationEstimate::NotIdentified { reason }))
                .collect()
        })
        .collect()
}

/// The same, over sections a caller has already been lent — **what the fit itself calls**, so
/// that one run does not gather every sample's sections twice.
#[allow(
    clippy::too_many_arguments,
    reason = "the wrapper above carries the same list; bundling it would only move it"
)]
pub(super) fn fit_contamination_over(
    samples: &[SampleGenericSections<'_>],
    cap: DepthCap,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
    hom_excess: &[f64],
    noisy_posterior: &[f32],
    segregating_posterior: &[f32],
    batch_of_sample: &[Option<u32>],
    config: &ContaminationConfig,
) -> Vec<SampleContaminationEstimates> {
    let count = samples.len();
    assert_eq!(
        batch_of_sample.len(),
        count,
        "one batch entry a sample: the batching was resolved against another cohort"
    );
    let units = Units::of(samples);
    let refused = |reason| not_identified_anywhere(samples, reason);
    if count < 2 {
        return refused(NotIdentifiedReason::NoPanel);
    }
    // **The rate used to choose the markers is one number for the whole panel**, because a
    // marker is a property of the cohort and not of any one library. It is the mean over the
    // read groups the panel holds; the per-library rate enters where it belongs, in the search
    // for that library's own fraction.
    let mean_error = if error_rate.is_empty() {
        0.0
    } else {
        error_rate.values().sum::<f64>() / error_rate.len() as f64
    };
    let markers = markers(
        samples,
        &units,
        edges,
        cap,
        mean_error,
        noisy_posterior,
        segregating_posterior,
        config,
    );
    // **What the markers hold**: per library four read counts a marker, per sample a dosage —
    // the part of contamination that still grows with the cohort.
    let held: usize = markers.capacity() * std::mem::size_of::<Marker>()
        + markers
            .iter()
            .map(|marker| {
                (marker.alternative.capacity()
                    + marker.depth.capacity()
                    + marker.depth_low.capacity()
                    + marker.depth_high.capacity())
                    * std::mem::size_of::<u32>()
                    + marker.dosage.capacity() * std::mem::size_of::<f64>()
            })
            .sum::<usize>();
    crate::parameter_estimation::progress::note(format!(
        "contamination: {} markers of {} positions, over {} unit(s) a fraction is fitted for \
         (a library each); the markers hold {}",
        markers.len(),
        positions_in(samples),
        units.len(),
        crate::parameter_estimation::progress::size(held as u64),
    ));
    if markers.len() < MIN_MARKERS {
        return refused(NotIdentifiedReason::TooFewMarkers);
    }

    let components = config.components.min(count.saturating_sub(2)).max(1);
    let coordinates = ancestry_coordinates(&markers, count, components);
    let leverage = coordinate_leverage(&coordinates, components);
    let lines = fitted_lines(&markers, &coordinates, components);
    let batches = BatchDosage::of(&markers, batch_of_sample);

    // **One search per unit, and the units are independent** — a library's fraction is read off
    // its own reads against a frequency model every unit shares, so nothing here is sequential.
    let fitted: Vec<ContaminationEstimate> = (0..units.len())
        .into_par_iter()
        .map(|unit| {
            let sample = units.sample[unit];
            let Some(batch) = batch_of_sample[sample] else {
                return ContaminationEstimate::NotIdentified {
                    reason: NotIdentifiedReason::NotInABatch,
                };
            };
            if batches.size[batch as usize] < 2 {
                return ContaminationEstimate::NotIdentified {
                    reason: NotIdentifiedReason::AloneInItsBatch,
                };
            }
            // **The refusal is the sample's, and it refuses every library the sample has.** How
            // much of its own fitted frequency a sample supplies depends only on where it sits
            // on the panel's axes, and that is a property of the plant — so a plant whose fitted
            // frequency is mostly its own echo is unfittable in all of its libraries at once.
            if leverage[sample] > MAX_LEVERAGE {
                return ContaminationEstimate::NotIdentified {
                    reason: NotIdentifiedReason::OwnFrequencyIsItsOwnEcho,
                };
            }
            let (markers_with_reads, reads_on_markers) =
                markers
                    .iter()
                    .fold((0_u64, 0_u64), |(positions, reads), marker| {
                        match marker.depth[unit] {
                            0 => (positions, reads),
                            depth => (positions + 1, reads + u64::from(depth)),
                        }
                    });
            ContaminationEstimate::Estimated {
                alpha: fit_alpha(
                    &markers,
                    &lines,
                    &coordinates[sample],
                    |m| batches.frequency(m, batch, markers[m].dosage[sample]),
                    hom_excess[sample],
                    error_rate.get(&units.group[unit]).copied().unwrap_or(0.0),
                    unit,
                ),
                source: if samples[sample].len() == 1 {
                    ContaminationSource::TheWholeSamplesReads
                } else {
                    ContaminationSource::ThisReadGroupsReads
                },
                panel_markers: markers.len() as u64,
                markers_with_reads,
                reads_on_markers,
                leverage: leverage[sample],
            }
        })
        .collect();

    // Back to one list per sample.
    units
        .unit_of
        .iter()
        .zip(samples)
        .map(|(here, sections)| {
            here.iter()
                .zip(sections)
                .map(|(&unit, (group, _))| (*group, fitted[unit].clone()))
                .collect()
        })
        .collect()
}

/// The positions the cohort varies at, with each library's reads and each sample's dosage there.
///
/// **Choosing the markers, the frequency at each and every sample's dosage are questions about a
/// plant; the reads one fraction is fitted from are per library.** So a sample's libraries are
/// pooled for the first and kept apart for the second, and the per-library reads are gathered only
/// at the positions that survived — one number per library per marker rather than per library per
/// position.
///
/// **Nothing here holds a number per sample per position.** Choosing a marker needs only sums
/// across samples — how many have any depth there, their alternative reads and their depth — so
/// the first pass adds each sample into three position-length totals and moves on, reusing one
/// pair of scratch arrays for every sample. A sample's genotype is needed only at the markers, so
/// the second pass pools each sample again and reads its dosage at those alone. Holding every
/// sample's pooled counts at once instead cost 8 bytes a sample a position: 35 GB for 2,169
/// samples at 2 million positions (`doc/devel/implementation_plans/estimation_memory.md` §6).
///
/// **The answer is the one the dense layout gave, to the bit**: the counts are integers, summed in
/// sample order as `u64`; each sample's pooled counts come from the same code; and each dosage is
/// the same formula over the same two counts and the same `pooled`, with no floating-point value
/// summed across samples or markers. A test keeps the dense layout as its oracle.
#[allow(
    clippy::too_many_arguments,
    reason = "the cohort, its read ladder and the fit's two posteriors a position; bundling them \
              would only move the list"
)]
fn markers(
    samples: &[SampleGenericSections<'_>],
    units: &Units,
    edges: &DepthBinEdges,
    cap: DepthCap,
    error: f64,
    noisy_posterior: &[f32],
    segregating_posterior: &[f32],
    config: &ContaminationConfig,
) -> Vec<Marker> {
    let count = samples.len();
    let MarkerCandidates {
        major,
        positions: marker_positions,
        pooled,
        cleanliness,
    } = marker_candidates(
        samples,
        edges,
        cap,
        error,
        noisy_posterior,
        segregating_posterior,
        config,
    );
    if marker_positions.is_empty() {
        return Vec::new();
    }
    let positions = positions_in(samples);
    // One sample's reads, pooled over its libraries — refilled for every sample.
    let mut alternative = vec![0_u32; positions];
    let mut depth = vec![0_u32; positions];
    let priors: Vec<[f64; 3]> = pooled.iter().map(|&p| genotype_priors(p, 0.0)).collect();
    let mut out: Vec<Marker> = pooled
        .iter()
        .zip(&cleanliness)
        .map(|(&pooled, &cleanliness)| Marker {
            // Filled by the per-library pass, one entry per unit.
            alternative: vec![0; units.len()],
            depth: vec![0; units.len()],
            depth_low: vec![0; units.len()],
            depth_high: vec![0; units.len()],
            pooled,
            // Filled by the second pass, one entry per sample.
            dosage: vec![0.0; count],
            cleanliness,
        })
        .collect();
    let mut marker_at = vec![DROPPED; positions];
    for (marker, &index) in marker_positions.iter().enumerate() {
        marker_at[index] = u32::try_from(marker).expect("fewer markers than a u32 can index");
    }

    // **Second pass: each sample's dosage, at the markers only.**
    for (s, sections) in samples.iter().enumerate() {
        pool_one_sample(sections, &major, edges, cap, &mut alternative, &mut depth);
        for ((marker, &index), prior) in out.iter_mut().zip(&marker_positions).zip(&priors) {
            marker.dosage[s] = dosage_of(
                alternative[index],
                depth[index],
                prior,
                marker.pooled,
                error,
            );
        }
    }

    fill_the_reads_of_each_library(&mut out, &marker_at, samples, units, &major, edges, cap);
    out
}

/// **The positions [`markers`] keeps, chosen from sums across samples alone** — its first pass:
/// each one's index among the census's ordinary positions (ascending), its pooled frequency and
/// its weight, and the non-reference allele the cohort carries at every position.
///
/// The genetic-group fit chooses its markers from these too, and then reads each sample's pooled
/// reads at the few it keeps ([`each_samples_reads_at`]) rather than building every marker's
/// per-library counts.
pub(super) struct MarkerCandidates {
    pub(super) major: Vec<u8>,
    pub(super) positions: Vec<usize>,
    pub(super) pooled: Vec<f64>,
    cleanliness: Vec<f64>,
}

pub(super) fn marker_candidates(
    samples: &[SampleGenericSections<'_>],
    edges: &DepthBinEdges,
    cap: DepthCap,
    error: f64,
    noisy_posterior: &[f32],
    segregating_posterior: &[f32],
    config: &ContaminationConfig,
) -> MarkerCandidates {
    let count = samples.len();
    // **A cohort smaller than a marker's quorum has no marker**, so nothing below is built for it:
    // the position-length arrays below hold up to 29 bytes a position at once, 58 MB at the
    // two-million-position budget, whatever the cohort.
    if count < MIN_SAMPLES_WITH_DATA {
        return MarkerCandidates {
            major: Vec::new(),
            positions: Vec::new(),
            pooled: Vec::new(),
            cleanliness: Vec::new(),
        };
    }
    let positions = positions_in(samples);
    // **Each posterior list is empty or holds one value a position.** `marker_weight` reads a
    // missing entry as "never asked", so a list cut short by an indexing slip would mix the
    // two marker rules across the genome without anything failing.
    for (name, posterior) in [
        ("noisy", noisy_posterior),
        ("segregating", segregating_posterior),
    ] {
        assert!(
            posterior.is_empty() || posterior.len() == positions,
            "the {name} posterior holds {} values for {positions} positions",
            posterior.len()
        );
    }
    let major = major_alleles(samples, positions);

    // One sample's reads, pooled over its libraries — refilled for every sample.
    let mut alternative = vec![0_u32; positions];
    let mut depth = vec![0_u32; positions];

    // **First pass: what choosing a marker reads, as sums across samples.** These three totals are
    // the largest thing contamination holds, 20 bytes a position — 40 MB at the
    // two-million-position budget whatever the cohort — so they are dropped as soon as the markers
    // are chosen, before the position-to-marker index is built. `covered` counts samples, so four
    // bytes hold it: the guard below is what keeps its `+= 1` from wrapping.
    let _samples_fit_a_u32 = u32::try_from(count).expect("fewer samples than a u32 can count");
    let mut covered = vec![0_u32; positions];
    let mut total_alternative = vec![0_u64; positions];
    let mut total_depth = vec![0_u64; positions];
    for sections in samples {
        pool_one_sample(sections, &major, edges, cap, &mut alternative, &mut depth);
        for index in 0..positions {
            if depth[index] > 0 {
                covered[index] += 1;
            }
            total_alternative[index] += u64::from(alternative[index]);
            total_depth[index] += u64::from(depth[index]);
        }
    }

    let mut candidates = MarkerCandidates {
        major,
        positions: Vec::new(),
        pooled: Vec::new(),
        cleanliness: Vec::new(),
    };
    for index in 0..positions {
        let Some(cleanliness) =
            marker_weight(index, noisy_posterior, segregating_posterior, config)
        else {
            continue;
        };
        if (covered[index] as usize) < MIN_SAMPLES_WITH_DATA {
            continue;
        }
        let (alt, total) = (total_alternative[index], total_depth[index]);
        if total == 0 {
            continue;
        }
        let share = alt as f64 / total as f64;
        // The read share is the frequency blurred by the error rate; inverting it is what a
        // spectrum fitted over the same positions converges to.
        let pooled = ((share - error) / (1.0 - 2.0 * error)).clamp(1e-3, 1.0 - 1e-3);
        if !(MIN_FREQUENCY..=1.0 - MIN_FREQUENCY).contains(&pooled) {
            continue;
        }
        candidates.positions.push(index);
        candidates.pooled.push(pooled);
        candidates.cleanliness.push(cleanliness);
    }
    candidates
}

/// **Each sample's reads at `positions`** (census indices, ascending), its libraries pooled:
/// `[reads on the allele `major` names, depth]`, one pair a sample for each position in turn.
pub(super) fn each_samples_reads_at(
    samples: &[SampleGenericSections<'_>],
    positions: &[usize],
    major: &[u8],
    edges: &DepthBinEdges,
    cap: DepthCap,
) -> Vec<[u32; 2]> {
    let all = positions_in(samples);
    let mut alternative = vec![0_u32; all];
    let mut depth = vec![0_u32; all];
    let count = samples.len();
    let mut out = vec![[0_u32; 2]; positions.len() * count];
    for (s, sections) in samples.iter().enumerate() {
        pool_one_sample(sections, major, edges, cap, &mut alternative, &mut depth);
        for (k, &index) in positions.iter().enumerate() {
            out[k * count + s] = [alternative[index], depth[index]];
        }
    }
    out
}

/// Where a position that did not become a marker points.
const DROPPED: u32 = u32::MAX;

/// **How much a position counts as a marker, or `None` where it is not one**: the fit's posterior
/// that it is an ordinary position the cohort truly varies at.
///
/// Two kinds of position read part non-reference without anybody being contaminated, and each
/// puts the contamination signature — a small share of unexpected reads — into samples that do
/// not carry it:
///
/// - **a mismapped position**, where two stretches of genome pile up on one place, puts stray
///   reads into *every* sample at once;
/// - **a position whose only non-reference reads are sequencing errors**, which at a few reads
///   a position passes any frequency bar: two error reads among the 80 that 40 samples at 2×
///   put on a position are a 2.5% frequency. On such a cohort four markers in five were
///   positions like this.
///
/// So a position is a marker only where the fit judges it more likely than not to be both
/// ordinary and segregating, and it is weighted by that probability. Where the fit was never
/// asked for its segregating posterior (an empty slice) only the mismapping is judged, and a
/// position with no mismapping posterior is taken as ordinary.
fn marker_weight(
    index: usize,
    noisy_posterior: &[f32],
    segregating_posterior: &[f32],
    config: &ContaminationConfig,
) -> Option<f64> {
    let noisy = noisy_posterior.get(index).copied().unwrap_or(0.0) as f64;
    if noisy > config.max_noisy_posterior {
        return None;
    }
    match segregating_posterior.get(index) {
        None => Some(1.0 - noisy),
        Some(&segregating) => {
            let segregating = segregating as f64;
            (segregating >= config.min_segregating_posterior).then_some(segregating)
        }
    }
}

/// How many kept positions the cohort's sections cover: the length of any ordinary-position
/// section, all of which are one entry a position.
///
/// **Any sample's, not the first sample's**: a sample whose census holds repeat tracts only lends
/// no section, and reading the first sample alone then counted no positions while other samples'
/// reads indexed into them.
pub(super) fn positions_in(samples: &[SampleGenericSections<'_>]) -> usize {
    samples
        .iter()
        .flatten()
        .next()
        .map_or(0, |(_, records)| records.depth().len())
}

/// Which non-reference allele the cohort carries at each position: the one the most reads across
/// the whole panel fell on.
pub(super) fn major_alleles(samples: &[SampleGenericSections<'_>], positions: usize) -> Vec<u8> {
    let mut totals = vec![[0_u32; 5]; positions];
    for sections in samples {
        for (_, group) in sections {
            for observation in group.non_reference() {
                totals[observation.index as usize][usize::from(observation.allele.code())] +=
                    u32::from(observation.reads);
            }
        }
    }
    totals
        .iter()
        .map(|counts| {
            counts
                .iter()
                .take(4)
                .enumerate()
                .max_by_key(|(_, n)| **n)
                .map(|(allele, _)| allele as u8)
                .unwrap_or(0)
        })
        .collect()
}

/// **One sample's reads at every kept position, with its libraries pooled**: its reads on the
/// cohort's common alternative allele into `alternative`, and its depth into `depth`, each
/// overwriting what the buffers held.
///
/// Only the middle of each depth code's range is wanted — the two things it feeds, which positions
/// the cohort varies at and how many copies of the allele each plant carries, each need one
/// number. The ends of the range are per library and are gathered with the library's own reads.
pub(super) fn pool_one_sample(
    sections: &SampleGenericSections<'_>,
    major: &[u8],
    edges: &DepthBinEdges,
    cap: DepthCap,
    alternative: &mut [u32],
    depth: &mut [u32],
) {
    alternative.fill(0);
    depth.fill(0);
    for (_, group) in sections {
        for (index, code) in group.depth().iter().enumerate() {
            if let DepthCode::Binned(bin) = code {
                // The denominator the alternative counts below were taken out of: those were
                // thinned to the cap, and the depth code is now the position's own.
                let range = cap.denominator_for(edges.depth_range(bin));
                let (low, high) = (*range.start(), *range.end());
                depth[index] = depth[index].saturating_add(low + (high - low).div_ceil(2));
            }
        }
        for observation in group.non_reference() {
            let index = observation.index as usize;
            if observation.allele.code() == major[index] {
                alternative[index] =
                    alternative[index].saturating_add(u32::from(observation.reads));
            }
        }
    }
}

/// The posterior mean number of alternative copies a sample carries at one marker, from its reads
/// there and a genotype prior at the marker's panel frequency — or twice that frequency where
/// every genotype's weight comes out zero.
fn dosage_of(alternative: u32, depth: u32, priors: &[f64; 3], pooled: f64, error: f64) -> f64 {
    let mut weights = [0.0_f64; 3];
    for (copies, weight) in weights.iter_mut().enumerate() {
        *weight = priors[copies] * binomial(alternative, depth, read_share(copies, error));
    }
    let total: f64 = weights.iter().sum();
    if total > 0.0 {
        (weights[1] + 2.0 * weights[2]) / total
    } else {
        2.0 * pooled
    }
}

/// **The reads each fraction is fitted from, at the markers only**, into each marker's per-unit
/// lists.
///
/// Each section has its own unit, so every count lands in a slot that starts at zero.
fn fill_the_reads_of_each_library(
    markers: &mut [Marker],
    marker_at: &[u32],
    samples: &[SampleGenericSections<'_>],
    units: &Units,
    major: &[u8],
    edges: &DepthBinEdges,
    cap: DepthCap,
) {
    for (s, sections) in samples.iter().enumerate() {
        for (ordinal, (_, group)) in sections.iter().enumerate() {
            let unit = units.unit_of[s][ordinal];
            for (index, code) in group.depth().iter().enumerate() {
                let marker = marker_at[index];
                if marker == DROPPED {
                    continue;
                }
                if let DepthCode::Binned(bin) = code {
                    let range = cap.denominator_for(edges.depth_range(bin));
                    let (low, high) = (*range.start(), *range.end());
                    let marker = &mut markers[marker as usize];
                    marker.depth[unit] =
                        marker.depth[unit].saturating_add(low + (high - low).div_ceil(2));
                    marker.depth_low[unit] = marker.depth_low[unit].saturating_add(low);
                    marker.depth_high[unit] = marker.depth_high[unit].saturating_add(high);
                }
            }
            for observation in group.non_reference() {
                let index = observation.index as usize;
                let marker = marker_at[index];
                if marker == DROPPED || observation.allele.code() != major[index] {
                    continue;
                }
                let marker = &mut markers[marker as usize];
                marker.alternative[unit] =
                    marker.alternative[unit].saturating_add(u32::from(observation.reads));
            }
        }
    }
}

/// Each sample's coordinates in the cohort's own axes of variation.
///
/// The samples' similarity matrix on dosages centred and scaled the way a population-structure
/// analysis scales them — divided by `√(p(1−p))`, so a rare allele's contribution is not
/// swamped by a common one — and then its leading eigenvectors. **A few numbers per sample and
/// nothing else is kept: no thresholds on the axes, and no groups.**
fn ancestry_coordinates(markers: &[Marker], samples: usize, components: usize) -> Vec<Vec<f64>> {
    let gram = similarity_matrix(markers, samples);
    leading_eigenvectors(&gram, samples, components)
}

/// The samples × samples sum, over markers, of the products of two samples' centred and scaled
/// dosages: [`crate::genetic_groups::similarity::similarity_matrix`], which this fit shares with the
/// genetic-group fit, over the markers' dosages.
fn similarity_matrix(markers: &[Marker], samples: usize) -> Vec<f64> {
    crate::genetic_groups::similarity::similarity_matrix(samples, markers.len(), |m, row| {
        crate::genetic_groups::similarity::centre_and_scale(
            markers[m].pooled,
            &markers[m].dosage,
            row,
        );
    })
}

/// **How much of its own fitted allele frequency each sample supplies.**
///
/// The line at every position is fitted against the same coordinates, so this is one number per
/// sample for the whole run and it can be computed before a single position is touched. It runs
/// from `(components + 1) / samples` — a sample pulling its fair share — up towards one, where
/// the line at that sample's position is determined by that sample alone.
fn coordinate_leverage(coordinates: &[Vec<f64>], components: usize) -> Vec<f64> {
    let samples = coordinates.len();
    let width = components + 1;
    let design = |sample: usize| {
        let mut row = vec![1.0_f64; width];
        row[1..].copy_from_slice(&coordinates[sample][..components]);
        row
    };
    let mut xtx = vec![0.0_f64; width * width];
    for sample in 0..samples {
        let row = design(sample);
        for a in 0..width {
            for b in 0..width {
                xtx[a * width + b] += row[a] * row[b];
            }
        }
    }
    for a in 0..width {
        xtx[a * width + a] += 1e-9;
    }
    (0..samples)
        .map(|sample| {
            let row = design(sample);
            solve(&xtx, &row, width).map_or(1.0, |z| row.iter().zip(&z).map(|(x, z)| x * z).sum())
        })
        .collect()
}

/// The straight line each position's allele frequency is, in the panel's axes of variation:
/// an intercept and one slope per axis, per position.
///
/// **The line and not the frequencies it evaluates to**, because each sample's frequency is read
/// off it at that sample's own coordinates ([`fit_alpha`]). The coordinates are taken as read,
/// not maximised over: the module doc says what the two readings that moved them measured
/// before they were deleted.
///
/// **The slopes are shrunk.** A position whose slopes are indistinguishable from noise keeps
/// only its intercept — the panel-wide frequency — so modelling structure is never worse than
/// not modelling it. Unshrunk, the same fit returned 0.0443 where the truth was 0.030, and on an
/// unbalanced panel it walked to the search boundary.
fn fitted_lines(markers: &[Marker], coordinates: &[Vec<f64>], components: usize) -> Vec<Vec<f64>> {
    let samples = coordinates.len();
    let width = components + 1;
    let design: Vec<Vec<f64>> = (0..samples)
        .map(|sample| {
            let mut row = vec![1.0_f64; width];
            row[1..].copy_from_slice(&coordinates[sample][..components]);
            row
        })
        .collect();
    let mut xtx = vec![0.0_f64; width * width];
    for row in &design {
        for a in 0..width {
            for b in 0..width {
                xtx[a * width + b] += row[a] * row[b];
            }
        }
    }
    // A ridge term, small beside the samples on the diagonal, so a position whose dosages are
    // constant cannot make the system singular.
    for a in 0..width {
        xtx[a * width + a] += 1e-6;
    }

    markers
        .iter()
        .map(|marker| {
            let mut xty = vec![0.0_f64; width];
            for (sample, row) in design.iter().enumerate() {
                for a in 0..width {
                    xty[a] += row[a] * marker.dosage[sample];
                }
            }
            let mut beta = solve(&xtx, &xty, width).unwrap_or_else(|| {
                let mut fallback = vec![0.0; width];
                fallback[0] = 2.0 * marker.pooled;
                fallback
            });
            let mean: f64 = marker.dosage.iter().sum::<f64>() / samples as f64;
            if components > 0 && samples > width {
                // The positive-part James–Stein factor: how much of the dosage spread the line
                // explains, against how much noise alone would explain.
                let (mut explained, mut residual) = (0.0, 0.0);
                for (sample, row) in design.iter().enumerate() {
                    let fitted: f64 = row.iter().zip(&beta).map(|(x, b)| x * b).sum();
                    explained += (fitted - mean) * (fitted - mean);
                    residual += (marker.dosage[sample] - fitted) * (marker.dosage[sample] - fitted);
                }
                let noise = residual / (samples - width) as f64;
                let factor = if explained > 0.0 {
                    (1.0 - components as f64 * noise / explained).max(0.0)
                } else {
                    0.0
                };
                for slope in beta.iter_mut().skip(1) {
                    *slope *= factor;
                }
                // The intercept takes back whatever the slopes gave up.
                let centre: f64 = design
                    .iter()
                    .map(|row| {
                        row[1..]
                            .iter()
                            .zip(&beta[1..])
                            .map(|(x, b)| x * b)
                            .sum::<f64>()
                    })
                    .sum();
                beta[0] = mean - centre / samples as f64;
            }
            beta
        })
        .collect()
}

/// What a straight line says one sample's allele frequency is, at the coordinates it is
/// standing on. The line is in copies out of two, so a frequency is half of it.
fn frequency_at(line: &[f64], coordinates: &[f64]) -> f64 {
    let mut copies = line[0];
    for (slope, coordinate) in line[1..].iter().zip(coordinates) {
        copies += slope * coordinate;
    }
    (copies / 2.0).clamp(1e-4, 1.0 - 1e-4)
}

/// **Each batch's alternative copies at every marker**, from which a sample's contaminant
/// frequency is read.
///
/// The contaminant is somebody the sample was sequenced beside, so its genotype is drawn at the
/// frequency of the sample's batch: the mean dosage of the batch's other samples, over two
/// copies. With every sample in one batch this is the panel frequency less the sample's own
/// share, read from the genotypes rather than from the pooled reads.
///
/// **The sample itself is left out**: its contaminant frequency is the mean dosage of the
/// *other* samples of its batch, `(batch sum − own dosage) / 2(k − 1)`. Its own reads cannot have
/// contaminated it, and calling draws the contaminant the same way
/// (`fill_own_batch_contaminant_row` in `summarise_condition.rs`), so the fraction is fitted
/// against the frequency it is later applied against. A batch of one has nobody left and is
/// refused before this is read ([`NotIdentifiedReason::AloneInItsBatch`]).
///
/// **It was kept in until 2026-12-05, and that cost is known.** Taking it out was measured on
/// 2026-11-30 and lost most of the signal at a few reads a position: a plant spiked at 5% in a
/// panel of 40 at 2× came back at 0 with the sample taken out and at 0.077 with it kept in
/// (0.076 from the pooled reads), and a 3% sample in a panel of four diverged groups at 0.011
/// against 0.014. The reason is the rare markers, which carry most of the information: at a
/// pooled frequency of 3% the forty samples hold about 2.4 alternative copies between them, and
/// a sample whose stray reads give it a dosage near one removes almost half of them — at exactly
/// the markers where its contaminant showed.
///
/// **Kept in, a small batch invents contamination**, which is worse than missing it (review
/// 2026-12-05, `code_review_fits_2026-12-05.md`). In a batch of `k` the sample supplies `1/k` of
/// its own contaminant frequency, read from the same reads the fraction is fitted from, and
/// "some of my reads are drawn at a frequency half made of my own dosage" fits read noise better
/// than no contamination. On 40 clean samples at 2 to 3 reads a position every one in a batch of
/// two to four came back at the 0.5 ceiling, and at 3× a batch of ten still put two clean
/// samples in three above 1%. Left out, every clean sample of that panel is at 0 in batches of 2
/// to 40 at 2, 3, 8 and 15 reads a position, and the spiked sample (5% foreign) is found at 0.04
/// to 0.05 from 3× up. **What it costs**: at 2× that sample is lost in every batch but a pair, and
/// at 3× a 3% sample in four diverged groups and a 5% one in a mostly invariant panel, both found
/// while the sample was kept in, are lost too (the two tests below that pin them say where they
/// are found now; the implementation report `review_decisions_2026-12-05.md` has the tables).
///
/// One number a marker a batch: 8 bytes × markers × batches, which at 10,000 markers and 100
/// batches is 8 MB.
struct BatchDosage {
    /// `sum[marker * batches + batch]`: the summed dosage of the batch's samples at the marker.
    sum: Vec<f64>,
    /// How many samples each batch holds.
    size: Vec<usize>,
    batches: usize,
}

impl BatchDosage {
    fn of(markers: &[Marker], batch_of_sample: &[Option<u32>]) -> Self {
        let batches = batch_of_sample
            .iter()
            .flatten()
            .map(|&batch| batch as usize + 1)
            .max()
            .unwrap_or(0);
        let mut size = vec![0_usize; batches];
        for &batch in batch_of_sample.iter().flatten() {
            size[batch as usize] += 1;
        }
        let mut sum = vec![0.0_f64; markers.len() * batches];
        for (m, marker) in markers.iter().enumerate() {
            for (sample, batch) in batch_of_sample.iter().enumerate() {
                if let Some(batch) = batch {
                    sum[m * batches + *batch as usize] += marker.dosage[sample];
                }
            }
        }
        Self { sum, size, batches }
    }

    /// The contaminant's allele frequency at marker `m` for a sample of `batch` whose own dosage
    /// there is `own_dosage`: the mean dosage of the batch's *other* samples, over two copies.
    /// The batch must hold at least two samples; the caller refuses a batch of one first.
    fn frequency(&self, m: usize, batch: u32, own_dosage: f64) -> f64 {
        let batch = batch as usize;
        let others = self.size[batch] - 1;
        debug_assert!(others > 0, "a batch of one has no contaminant frequency");
        let copies = (self.sum[m * self.batches + batch] - own_dosage).max(0.0);
        (copies / (2.0 * others as f64)).clamp(1e-3, 1.0 - 1e-3)
    }
}

/// One library's contamination fraction.
///
/// **The two-genotype mixture, reading sequence only**: a read comes from the plant's own
/// genotype with probability `1 − α` and from the contaminant's with probability `α`, and
/// neither genotype is known, so both are summed over.
///
/// **The genotype, the frequency and the coordinates are the plant's; only the reads and the
/// error rate are the library's.** `coordinates` and `hom_excess` come from the sample this unit
/// belongs to, `lines` from the whole panel, and `error` from the read group — which the joint fit
/// has always produced at that grain and which this module took from the sample's first read
/// group until 2026-08-20.
///
/// The plant is taken to stand at its coordinates as read, contamination and all; the module doc
/// says what the two other readings measured.
fn fit_alpha(
    markers: &[Marker],
    lines: &[Vec<f64>],
    coordinates: &[f64],
    contaminant_frequency: impl Fn(usize) -> f64,
    hom_excess: f64,
    error: f64,
    unit: usize,
) -> f64 {
    // A library at three reads a position has no read at a good share of the markers, and a
    // marker it has no read at contributes the same zero to every candidate `α`. Dropping
    // them once is worth several hundred passes over the list.
    //
    // **This is also what makes a thin library come back clean rather than wrong.** With few
    // markers left the score barely moves with `α`, and the check against `α = 0` at the end
    // then keeps zero — which is the right default: no evidence should read as no contamination,
    // and how much evidence there was travels beside the number as `markers_with_reads`.
    let covered: Vec<usize> = (0..markers.len())
        .filter(|&m| markers[m].depth[unit] > 0)
        .collect();

    let score = |alpha: f64, own_hom_excess: f64| -> f64 {
        covered
            .iter()
            .map(|&m| {
                let marker = &markers[m];
                marker.cleanliness
                    * ln_marker(
                        marker.alternative[unit],
                        marker.depth_low[unit]..=marker.depth_high[unit],
                        frequency_at(&lines[m], coordinates),
                        contaminant_frequency(m),
                        own_hom_excess,
                        error,
                        alpha,
                    )
            })
            .sum()
    };

    // **First, the answer as it always was**: the sample's own genotypes drawn with its fitted F,
    // and a fraction kept only where it explains the reads clearly better than none — see
    // [`MIN_LIKELIHOOD_RATIO`]. The bracket never reaches zero, and zero is the answer that
    // matters most: a clean sample must be able to come back clean rather than at the smallest
    // value the search can express.
    let alpha = golden(0.0, 0.5, |a| score(a, hom_excess));
    if 2.0 * (score(alpha, hom_excess) - score(0.0, hom_excess)) < MIN_LIKELIHOOD_RATIO {
        return 0.0;
    }

    // **Then the same fraction must survive the sample's own heterozygosity being set free.**
    // The fitted F cannot go below 0, so a plant more heterozygous than the panel's frequencies
    // predict — an F2 plant, an F1 — has extra heterozygotes that the test above can only read
    // as another sample's reads. Here they are first offered to the plant itself: its homozygote
    // excess is searched between OWN_HOM_EXCESS_FLOOR and its fitted F, with and without a
    // fraction, and the fraction must still add [`MIN_RATIO_OVER_FREE_HETEROZYGOSITY`]. A
    // contaminant at a few percent puts its alleles on a few of a sample's reads, where a
    // heterozygote puts them on half, so at depth the two explanations part and a contaminated
    // sample passes easily (`contamination_fix.md`); at two or three reads a position they
    // barely part, which is why the bar here is low and the fraction reported is the first
    // test's.
    let best_own = |alpha: f64| -> (f64, f64) {
        if hom_excess <= OWN_HOM_EXCESS_FLOOR {
            return (hom_excess, score(alpha, hom_excess));
        }
        let h = golden_steps(OWN_HOM_EXCESS_FLOOR, hom_excess, 20, |h| score(alpha, h));
        let (at_h, at_fitted) = (score(alpha, h), score(alpha, hom_excess));
        if at_fitted >= at_h {
            (hom_excess, at_fitted)
        } else {
            (h, at_h)
        }
    };
    // The null maximises the sample's own heterozygosity on its own, at no fraction, so the
    // alternative is not tied to the null's heterozygosity: each side gets its best.
    let (_, null) = best_own(0.0);
    // Alternate the two from the first test's answer, so the alternative never scores below it.
    let (mut free_alpha, mut own) = (alpha, best_own(alpha).0);
    for _ in 0..2 {
        free_alpha = golden_steps(0.0, 0.5, 20, |a| score(a, own));
        own = best_own(free_alpha).0;
    }
    let alternative = score(free_alpha, own).max(score(alpha, hom_excess));
    if 2.0 * (alternative - null) < MIN_RATIO_OVER_FREE_HETEROZYGOSITY {
        0.0
    } else {
        alpha
    }
}

/// **How much better a fraction must explain a library's reads than no contamination before it
/// is reported**: twice the gain in log-likelihood, against the 10.83 that a chi-square with one
/// degree of freedom exceeds once in a thousand.
///
/// The search always finds *some* maximum, and with few markers or few reads it is a maximum of
/// noise. On drawn panels of forty plants at 2×, 3× and 30×, with one position in 20, 100 or 400
/// segregating (2026-11-30), no clean plant's ratio went above 8.4 in 360 fits, while its
/// fraction reached 0.20; a plant contaminated at 5% reached 14.0 at 2× and 13.8 at 3× with one
/// position in 20 segregating, and 89 to 1,518 at 30×. The ratio separates them where the fraction
/// alone does not. Below it the library is reported clean, as a library with too few reads to
/// move the score always was: the counts of markers and reads behind the number travel with it.
const MIN_LIKELIHOOD_RATIO: f64 = 10.83;

/// **How much a fraction must still add once the sample's own heterozygosity is free**: twice
/// the gain in log-likelihood, against the 2.71 that a parameter bounded at zero exceeds by chance
/// once in twenty (half the time it sits at the bound, and half the time it is a chi-square with
/// one degree of freedom, which passes 2.71 once in ten).
///
/// **This is the second of two tests, and the first is the strict one**: a fraction has already
/// beaten none by [`MIN_LIKELIHOOD_RATIO`] with the sample's fitted F. What this one asks is only
/// whether a heterozygote excess explains those reads as well, which for an F2 plant read as
/// contaminated it does entirely (a ratio of 0) and for a sample truly contaminated at a few
/// percent it does not. Measured in `contamination_fix.md`.
const MIN_RATIO_OVER_FREE_HETEROZYGOSITY: f64 = 2.71;

/// The lowest homozygote excess the contamination fit offers a sample's own genotype: −1, where
/// every segregating marker at frequency one half is heterozygous, as in an F1 of two lines.
const OWN_HOM_EXCESS_FLOOR: f64 = -1.0;

/// The largest value of a one-dimensional score on `[low, high]`, by golden section. Thirty
/// steps take a bracket of a half down to two parts in ten million.
fn golden(low: f64, high: f64, score: impl FnMut(f64) -> f64) -> f64 {
    golden_steps(low, high, 30, score)
}

/// [`golden`] with a chosen number of steps.
fn golden_steps(low: f64, high: f64, steps: usize, mut score: impl FnMut(f64) -> f64) -> f64 {
    const PHI: f64 = 0.618_033_988_749_895;
    let (mut low, mut high) = (low, high);
    let (mut c, mut d) = (high - PHI * (high - low), low + PHI * (high - low));
    let (mut fc, mut fd) = (score(c), score(d));
    for _ in 0..steps {
        if fc > fd {
            high = d;
            d = c;
            fd = fc;
            c = high - PHI * (high - low);
            fc = score(c);
        } else {
            low = c;
            c = d;
            fc = fd;
            d = low + PHI * (high - low);
            fd = score(d);
        }
    }
    if fc > fd { c } else { d }
}

/// `ln P(this sample's reads here | α)`, both genotypes summed over.
///
/// **The two genotypes are drawn against two different frequencies, and that is the design
/// rather than an oversight.** The sample's own genotype is drawn at *its* frequency — the line
/// fitted at its own coordinates — because that is a statement about its ancestry. The
/// contaminant's is drawn at the frequency of **whoever else was sequenced beside it**, which by
/// default is the whole panel, because a neighbouring library on a plate is not chosen for
/// ancestry (spec §3.4.3). Scoring both against the sample's own frequency inflates `α` on a
/// diverged panel: a contaminant from a different group carries alleles the sample's own
/// frequency calls rare, and rare alleles turning up is the contamination signature.
#[allow(clippy::too_many_arguments, reason = "one marker's whole likelihood")]
fn ln_marker(
    alternative: u32,
    depths: std::ops::RangeInclusive<u32>,
    own_frequency: f64,
    batch_frequency: f64,
    hom_excess: f64,
    error: f64,
    alpha: f64,
) -> f64 {
    if *depths.end() == 0 {
        return 0.0;
    }
    let priors = genotype_priors(own_frequency, hom_excess);
    // The contaminant is somebody else, so it carries no inbreeding of this sample's.
    let contaminant = genotype_priors(batch_frequency, 0.0);
    // **The depth is summed over rather than read off.** The record keeps a one-byte code, so
    // above 124 reads what is known is a range; every depth in it that could have produced the
    // alternative reads seen is given equal weight. Up to 124 the range is one value and this is
    // the plain binomial.
    let widest = (*depths.end() - *depths.start() + 1) as usize;
    let mut terms = [f64::NEG_INFINITY; 9];
    for own in 0..3 {
        for other in 0..3 {
            let weight = priors[own] * contaminant[other];
            if weight <= 0.0 {
                continue;
            }
            let p = (1.0 - alpha) * read_share(own, error) + alpha * read_share(other, error);
            let mut total = 0.0;
            for depth in depths.clone() {
                if depth < alternative {
                    continue;
                }
                total += binomial(alternative, depth, p);
            }
            terms[own * 3 + other] =
                float::ln(weight) + float::ln((total / widest as f64).max(f64::MIN_POSITIVE));
        }
    }
    float::ln_sum_exp(&terms)
}

/// The chance one read shows the alternative allele from a genotype carrying `copies` of it.
pub(super) fn read_share(copies: usize, error: f64) -> f64 {
    match copies {
        0 => error,
        1 => 0.5,
        _ => 1.0 - error,
    }
}

fn genotype_priors(frequency: f64, hom_excess: f64) -> [f64; 3] {
    let (p, q) = (frequency, 1.0 - frequency);
    // Below 0 a homozygote's share can go negative at a skewed frequency: floor it and
    // renormalise, so a heterozygote excess means "as heterozygous as the frequency allows".
    let raw = [
        (q * q + hom_excess * p * q).max(1e-9),
        (2.0 * p * q * (1.0 - hom_excess)).max(1e-9),
        (p * p + hom_excess * p * q).max(1e-9),
    ];
    let total = raw[0] + raw[1] + raw[2];
    [raw[0] / total, raw[1] / total, raw[2] / total]
}

/// `P(k of n reads showed the allele)`, without the binomial coefficient — it is the same for
/// every genotype pair and every `α`, so it cancels out of both the sum and the search.
fn binomial(k: u32, n: u32, p: f64) -> f64 {
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    float::powi(p, k as i32) * float::powi(1.0 - p, (n - k.min(n)) as i32)
}

/// The `wanted` eigenvectors of largest eigenvalue of the samples' similarity matrix: one row per
/// sample, `wanted` coordinates in it.
///
/// **A cohort of more than 64 samples takes a restarted block Krylov method
/// ([`linear_algebra::leading_eigenpairs`]), one of 64 or fewer the full Jacobi solve
/// ([`linear_algebra::jacobi_rotations`])**, which was the only method until 2026-11-30. The full
/// solve finds every eigenvector, though the fit uses four, and costs more than samples³ once the
/// matrix leaves the cache; the Krylov method costs a few dozen products of the matrix with eight
/// vectors. On drawn panels of 35,000 markers (test profile, 2026-11-30):
///
/// | samples | full solve | Krylov, four subpopulations | Krylov, one population |
/// |--------:|-----------:|----------------------------:|-----------------------:|
/// |     500 |      1.5 s |                     0.05 s |                 0.07 s |
/// |   1,000 |       18 s |                     0.13 s |                 0.16 s |
/// |   2,000 |      223 s |                     0.31 s |                 0.45 s |
///
/// The coordinates differed from the full solve's by at most 3 × 10⁻¹¹. One population is the
/// slow case: every axis then sits in the noise, a fraction of a percent above the next, and the
/// method took 22 restarts at 2,000 samples against 14.
///
/// **Where in the cohort's space the axes point is all the fit uses**: the leverage and the
/// fitted lines are least squares on the coordinates, so they are the same for any basis of the
/// space the axes span, and the sign of each axis does not matter.
///
/// **Small cohorts.** No cohort of fewer than eight samples gets here: one sample is refused
/// before markers are chosen ([`NotIdentifiedReason::NoPanel`]), and two to seven cannot reach the
/// eight samples with reads a marker needs ([`MIN_SAMPLES_WITH_DATA`]), so they are refused for too
/// few markers. Were they asked, the answer is as many axes as there are samples. Every cohort up
/// to 64 samples keeps the full solve, bit for bit as before: there the Krylov basis (16 kept
/// vectors and six blocks of eight, [`EIGEN_SHAPE`]) would hold the whole space.
fn leading_eigenvectors(matrix: &[f64], n: usize, wanted: usize) -> Vec<Vec<f64>> {
    let wanted = wanted.min(n);
    let block = EIGEN_SHAPE.block.max(wanted);
    let shape = linear_algebra::KrylovShape {
        block,
        kept: EIGEN_SHAPE.kept.max(block),
        ..EIGEN_SHAPE
    };
    if n <= shape.kept + shape.depth * shape.block {
        let (diagonal, v) = linear_algebra::jacobi_rotations(matrix, n, 1e-18, 1e-15);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| {
            diagonal[j]
                .partial_cmp(&diagonal[i])
                .expect("no NaN in a similarity matrix")
        });
        return (0..n)
            .map(|sample| {
                order[..wanted]
                    .iter()
                    .map(|&axis| v[sample * n + axis])
                    .collect()
            })
            .collect();
    }
    let pairs = linear_algebra::leading_eigenpairs(matrix, n, wanted, shape);
    if !pairs.converged {
        crate::parameter_estimation::progress::note(format!(
            "contamination: the panel's axes of variation stopped short of full precision after {} \
             restarts; the fit goes on with them",
            pairs.restarts
        ));
    }
    pairs.vectors.chunks(wanted).map(<[f64]>::to_vec).collect()
}

/// The Krylov basis [`leading_eigenvectors`] builds.
const EIGEN_SHAPE: linear_algebra::KrylovShape = linear_algebra::KrylovShape {
    block: 8,
    depth: 6,
    kept: 16,
};

/// Gaussian elimination with partial pivoting on a `width × width` system. `None` where it is
/// singular.
fn solve(a: &[f64], b: &[f64], width: usize) -> Option<Vec<f64>> {
    let mut m = a.to_vec();
    let mut y = b.to_vec();
    for column in 0..width {
        let pivot = (column..width)
            .max_by(|&i, &j| {
                m[i * width + column]
                    .abs()
                    .partial_cmp(&m[j * width + column].abs())
                    .expect("no NaN in normal equations")
            })
            .expect("at least one row");
        if m[pivot * width + column].abs() < 1e-12 {
            return None;
        }
        for k in 0..width {
            m.swap(column * width + k, pivot * width + k);
        }
        y.swap(column, pivot);
        for row in (column + 1)..width {
            let factor = m[row * width + column] / m[column * width + column];
            for k in column..width {
                m[row * width + k] -= factor * m[column * width + k];
            }
            y[row] -= factor * y[column];
        }
    }
    let mut out = vec![0.0; width];
    for row in (0..width).rev() {
        let mut value = y[row];
        for k in (row + 1)..width {
            value -= m[row * width + k] * out[k];
        }
        out[row] = value / m[row * width + row];
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::super::census::NamedReadGroup;
    use super::*;

    /// **The markers as they were chosen until 2026-09-26, kept as the oracle for the two-pass
    /// [`markers`].** It fills every sample's pooled counts at every position — two arrays of
    /// samples × positions — and reads the totals and the dosages off them. The two-pass version
    /// must return the same markers to the bit.
    #[allow(
        clippy::too_many_arguments,
        reason = "the same list as `markers`, its subject"
    )]
    fn markers_dense(
        samples: &[SampleGenericSections<'_>],
        units: &Units,
        edges: &DepthBinEdges,
        cap: DepthCap,
        error: f64,
        noisy_posterior: &[f32],
        segregating_posterior: &[f32],
        config: &ContaminationConfig,
    ) -> Vec<Marker> {
        let count = samples.len();
        let positions = samples
            .first()
            .and_then(|sections| sections.first())
            .map_or(0, |(_, records)| records.depth().len());

        // Which non-reference allele the cohort carries at each position: the one the most reads
        // across the whole panel fell on.
        let mut totals = vec![[0_u32; 5]; positions];
        for sections in samples {
            for (_, group) in sections {
                for observation in group.non_reference() {
                    totals[observation.index as usize][usize::from(observation.allele.code())] +=
                        u32::from(observation.reads);
                }
            }
        }
        let major: Vec<u8> = totals
            .iter()
            .map(|counts| {
                counts
                    .iter()
                    .take(4)
                    .enumerate()
                    .max_by_key(|(_, n)| **n)
                    .map(|(allele, _)| allele as u8)
                    .unwrap_or(0)
            })
            .collect();

        // **First pass: every kept position, with each plant's libraries pooled.** Only the middle
        // of the depth range is wanted here — the two things it feeds, which positions the cohort
        // varies at and how many copies of the allele each plant carries, each need one number. The
        // ends of the range are per library and are gathered in the second pass.
        let mut alternative = vec![vec![0_u32; positions]; count];
        let mut depth = vec![vec![0_u32; positions]; count];
        for (s, sections) in samples.iter().enumerate() {
            for (_, group) in sections {
                for (index, code) in group.depth().iter().enumerate() {
                    if let DepthCode::Binned(bin) = code {
                        // The denominator the alternative counts below were taken out of: those
                        // were thinned to the cap, and the depth code is now the position's own.
                        let range = cap.denominator_for(edges.depth_range(bin));
                        let (low, high) = (*range.start(), *range.end());
                        depth[s][index] =
                            depth[s][index].saturating_add(low + (high - low).div_ceil(2));
                    }
                }
                for observation in group.non_reference() {
                    let index = observation.index as usize;
                    if observation.allele.code() == major[index] {
                        alternative[s][index] =
                            alternative[s][index].saturating_add(u32::from(observation.reads));
                    }
                }
            }
        }

        /// Where a position that did not become a marker points.
        const DROPPED: u32 = u32::MAX;
        let mut marker_at = vec![DROPPED; positions];

        let mut out = Vec::new();
        for index in 0..positions {
            let Some(cleanliness) =
                marker_weight(index, noisy_posterior, segregating_posterior, config)
            else {
                continue;
            };
            let covered = (0..count).filter(|&s| depth[s][index] > 0).count();
            if covered < MIN_SAMPLES_WITH_DATA {
                continue;
            }
            let (alt, total): (u64, u64) = (0..count).fold((0, 0), |(a, d), s| {
                (
                    a + u64::from(alternative[s][index]),
                    d + u64::from(depth[s][index]),
                )
            });
            if total == 0 {
                continue;
            }
            let share = alt as f64 / total as f64;
            // The read share is the frequency blurred by the error rate; inverting it is what a
            // spectrum fitted over the same positions converges to.
            let pooled = ((share - error) / (1.0 - 2.0 * error)).clamp(1e-3, 1.0 - 1e-3);
            if !(MIN_FREQUENCY..=1.0 - MIN_FREQUENCY).contains(&pooled) {
                continue;
            }
            let priors = genotype_priors(pooled, 0.0);
            let dosage: Vec<f64> = (0..count)
                .map(|s| {
                    let mut weights = [0.0_f64; 3];
                    for (copies, weight) in weights.iter_mut().enumerate() {
                        *weight = priors[copies]
                            * binomial(
                                alternative[s][index],
                                depth[s][index],
                                read_share(copies, error),
                            );
                    }
                    let total: f64 = weights.iter().sum();
                    if total > 0.0 {
                        (weights[1] + 2.0 * weights[2]) / total
                    } else {
                        2.0 * pooled
                    }
                })
                .collect();
            marker_at[index] =
                u32::try_from(out.len()).expect("fewer markers than a u32 can index");
            out.push(Marker {
                // Filled by the second pass, one entry per unit.
                alternative: vec![0; units.len()],
                depth: vec![0; units.len()],
                depth_low: vec![0; units.len()],
                depth_high: vec![0; units.len()],
                pooled,
                dosage,
                cleanliness,
            });
        }

        // **Second pass: the reads each fraction is fitted from, at the surviving markers only.**
        // Each section has its own unit, so every count lands in a slot that starts at zero.
        for (s, sections) in samples.iter().enumerate() {
            for (ordinal, (_, group)) in sections.iter().enumerate() {
                let unit = units.unit_of[s][ordinal];
                for (index, code) in group.depth().iter().enumerate() {
                    let marker = marker_at[index];
                    if marker == DROPPED {
                        continue;
                    }
                    if let DepthCode::Binned(bin) = code {
                        let range = cap.denominator_for(edges.depth_range(bin));
                        let (low, high) = (*range.start(), *range.end());
                        let marker = &mut out[marker as usize];
                        marker.depth[unit] =
                            marker.depth[unit].saturating_add(low + (high - low).div_ceil(2));
                        marker.depth_low[unit] = marker.depth_low[unit].saturating_add(low);
                        marker.depth_high[unit] = marker.depth_high[unit].saturating_add(high);
                    }
                }
                for observation in group.non_reference() {
                    let index = observation.index as usize;
                    let marker = marker_at[index];
                    if marker == DROPPED || observation.allele.code() != major[index] {
                        continue;
                    }
                    let marker = &mut out[marker as usize];
                    marker.alternative[unit] =
                        marker.alternative[unit].saturating_add(u32::from(observation.reads));
                }
            }
        }
        out
    }

    /// Two marker lists that must be the same: every field of every marker, floating-point
    /// fields compared by their bits.
    fn the_same_markers(two_pass: &[Marker], dense: &[Marker], what: &str) {
        assert_eq!(two_pass.len(), dense.len(), "{what}: how many markers");
        let bits = |values: &[f64]| {
            values
                .iter()
                .map(|value| value.to_bits())
                .collect::<Vec<_>>()
        };
        for (index, (left, right)) in two_pass.iter().zip(dense).enumerate() {
            // Destructured, so a field added to `Marker` is a compile error here rather than a
            // field the comparison silently skips.
            let Marker {
                alternative,
                depth,
                depth_low,
                depth_high,
                pooled,
                dosage,
                cleanliness,
            } = left;
            assert_eq!(
                alternative, &right.alternative,
                "{what}: marker {index} alternative"
            );
            assert_eq!(depth, &right.depth, "{what}: marker {index} depth");
            assert_eq!(
                depth_low, &right.depth_low,
                "{what}: marker {index} depth_low"
            );
            assert_eq!(
                depth_high, &right.depth_high,
                "{what}: marker {index} depth_high"
            );
            assert_eq!(
                pooled.to_bits(),
                right.pooled.to_bits(),
                "{what}: marker {index} pooled"
            );
            assert_eq!(
                bits(dosage),
                bits(&right.dosage),
                "{what}: marker {index} dosage"
            );
            assert_eq!(
                cleanliness.to_bits(),
                right.cleanliness.to_bits(),
                "{what}: marker {index} cleanliness"
            );
        }
    }

    /// Both ways of choosing the markers over one drawn panel, with the given
    /// mismapping posteriors; asserts they agree and returns how many markers there were.
    fn both_ways(panel: &[SampleCensusEvidence], noisy_posterior: &[f32], what: &str) -> usize {
        let mut cohort = as_cohort(panel);
        let cap = cohort
            .terms()
            .map_or(DepthCap::MAX, |terms| terms.depth_cap);
        let groups = cohort.read_groups().to_vec();
        let edges = DepthBinEdges::for_census();
        cohort
            .with_generic(&groups, |samples| {
                let config = ContaminationConfig::default();
                let units = Units::of(samples);
                let args = (
                    samples,
                    &units,
                    &edges,
                    cap,
                    0.002,
                    noisy_posterior,
                    &[],
                    &config,
                );
                let two_pass = markers(
                    args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7,
                );
                let dense = markers_dense(
                    args.0, args.1, args.2, args.3, args.4, args.5, args.6, args.7,
                );
                the_same_markers(&two_pass, &dense, what);
                two_pass.len()
            })
            .expect("a resident census has no file to fail on")
    }

    /// **The two-pass markers are the dense layout's, to the bit** — on a panel of one library a
    /// plant at three reads a position, and on one of two libraries a plant, where each sample's
    /// counts are pooled over its read groups and the per-library reads are kept apart.
    #[test]
    fn two_passes_choose_the_markers_the_dense_layout_chose() {
        let one_library = structured_panel(30, 3_000, 3.0, 3, 0.2, Some((0, 0.05)), 0x2A55_0001);
        let markers = both_ways(&one_library, &[], "one library a plant");
        assert!(
            markers > 100,
            "the panel must yield markers to compare, found {markers}"
        );

        let two_libraries = structured_panel_of_libraries(
            30,
            3_000,
            6.0,
            3,
            0.2,
            &[
                DrawnLibrary {
                    depth_share: 0.7,
                    spiked: Some((0, 0.05)),
                },
                DrawnLibrary {
                    depth_share: 0.3,
                    spiked: None,
                },
            ],
            0x2A55_0002,
        );
        let markers = both_ways(&two_libraries, &[], "two libraries a plant");
        assert!(
            markers > 100,
            "the panel must yield markers to compare, found {markers}"
        );
    }

    /// **At the edge of the coverage floor and at mismapped positions, too.** At a third of a
    /// read a position over thirty samples, a position has reads in about eight of them, so the
    /// panel holds positions covered by exactly [`MIN_SAMPLES_WITH_DATA`] samples and by one
    /// fewer — the test asserts both occur. And every tenth position is given a mismapping
    /// posterior above the refusal, every seventh one below it, so both the refusal and the
    /// weighting by cleanliness are reached.
    #[test]
    fn two_passes_agree_at_the_coverage_floor_and_at_mismapped_positions() {
        let positions = 4_000;
        let thin = structured_panel(30, positions, 0.33, 3, 0.2, None, 0x2A55_0003);
        // How many samples put a read at each position, counted as `markers` counts it.
        let mut cohort = as_cohort(&thin);
        let cap = cohort
            .terms()
            .map_or(DepthCap::MAX, |terms| terms.depth_cap);
        let groups = cohort.read_groups().to_vec();
        let covered: Vec<usize> = cohort
            .with_generic(&groups, |samples| {
                let major = major_alleles(samples, positions);
                let edges = DepthBinEdges::for_census();
                let (mut alternative, mut depth) = (vec![0; positions], vec![0; positions]);
                let mut covered = vec![0; positions];
                for sections in samples {
                    pool_one_sample(sections, &major, &edges, cap, &mut alternative, &mut depth);
                    for (count, reads) in covered.iter_mut().zip(&depth) {
                        *count += usize::from(*reads > 0);
                    }
                }
                covered
            })
            .expect("a resident census has no file to fail on");
        assert!(
            covered.contains(&MIN_SAMPLES_WITH_DATA),
            "some position is covered by exactly the floor"
        );
        assert!(
            covered.contains(&(MIN_SAMPLES_WITH_DATA - 1)),
            "and some by one sample fewer"
        );
        both_ways(&thin, &[], "a third of a read a position");

        let noisy: Vec<f32> = (0..positions)
            .map(|index| match (index % 10, index % 7) {
                (0, _) => 0.9,
                (_, 0) => 0.3,
                _ => 0.0,
            })
            .collect();
        let panel = structured_panel(30, positions, 3.0, 3, 0.2, None, 0x2A55_0004);
        let with = both_ways(&panel, &noisy, "with mismapped positions");
        let without = both_ways(&panel, &[], "the same panel, none mismapped");
        assert!(
            with < without,
            "the refused positions must be missing from the markers: {with} against {without}"
        );
    }

    /// **Deep reads and a second alternative allele, too** — the two things a shallow panel with
    /// one alternative allele never reaches. At 150 reads a position most depth codes stand for a
    /// range above the cap of 124, so the depth is the clamped middle of a range; and in every
    /// third sample, at every fourth position, the alternative reads are `G` rather than `C`, so
    /// the common alternative allele is chosen between two and the other's reads are left out.
    /// The test asserts the panel reaches both before comparing.
    #[test]
    fn two_passes_agree_on_deep_reads_and_a_second_alternative_allele() {
        let positions = 1_000;
        let panel = structured_panel_with_a_second_allele(
            30,
            positions,
            150.0,
            3,
            0.2,
            &[DrawnLibrary {
                depth_share: 1.0,
                spiked: None,
            }],
            0x2A55_0005,
            &|s, index| s % 3 == 0 && index % 4 == 0,
            1,
            false,
        );

        let mut cohort = as_cohort(&panel);
        let cap = cohort
            .terms()
            .map_or(DepthCap::MAX, |terms| terms.depth_cap);
        let groups = cohort.read_groups().to_vec();
        let edges = DepthBinEdges::for_census();
        let (g_chosen, g_left_out, clamped) = cohort
            .with_generic(&groups, |samples| {
                let major = major_alleles(samples, positions);
                let g = ObservedAllele::G.code();
                let mut g_left_out = false;
                let mut clamped = false;
                for sections in samples {
                    for (_, group) in sections {
                        g_left_out |= group.non_reference().iter().any(|observation| {
                            observation.allele.code() == g && major[observation.index as usize] != g
                        });
                        clamped |= group.depth().iter().any(|code| match code {
                            DepthCode::Binned(bin) => {
                                let range = edges.depth_range(bin);
                                cap.denominator_for(range.clone()) != range
                            }
                            _ => false,
                        });
                    }
                }
                (major.contains(&g), g_left_out, clamped)
            })
            .expect("a resident census has no file to fail on");
        assert!(g_chosen, "some position's common alternative allele is G");
        assert!(
            g_left_out,
            "and somewhere G reads are not the common allele's"
        );
        assert!(clamped, "some depth code stands for a range the cap clamps");

        let markers = both_ways(&panel, &[], "150 reads a position, two alternative alleles");
        assert!(
            markers > 100,
            "the panel must yield markers to compare, found {markers}"
        );
    }

    /// **Below the coverage floor there are no markers either way** — a panel of five samples,
    /// and one of a single sample, cannot put reads in eight samples anywhere.
    #[test]
    fn two_passes_agree_on_a_panel_below_the_coverage_floor() {
        for samples in [1, 5] {
            let panel = structured_panel(samples, 500, 3.0, 1, 0.2, None, 0x2A55_0006);
            assert_eq!(both_ways(&panel, &[], &format!("{samples} sample(s)")), 0);
        }
    }

    /// **A fit given no sequencing batches returns no fraction for any read group**, and says
    /// why; the same panel fitted with every sample in one batch returns fractions, so the batches
    /// are what made the difference.
    #[test]
    fn a_fit_given_no_batches_returns_no_fraction_anywhere() {
        use super::super::fit::{JointFitConfig, fit_jointly};

        let panel = structured_panel(30, 3_000, 3.0, 3, 0.2, Some((0, 0.05)), 0x2A55_0007);
        let fit_with = |contamination_batches| {
            fit_jointly(
                &mut as_cohort(&panel),
                &JointFitConfig {
                    max_passes: 3,
                    starting_points: JointFitConfig::default()
                        .starting_points
                        .into_iter()
                        .take(1)
                        .collect(),
                    contamination_batches,
                    ..JointFitConfig::default()
                },
            )
            .expect("the drawn panel fits")
        };

        let estimates = |fit: &super::super::fit::JointFit| -> Vec<ContaminationEstimate> {
            fit.contamination
                .values()
                .flat_map(|of_sample| of_sample.iter().map(|(_, estimate)| estimate.clone()))
                .collect()
        };
        let skipped = estimates(&fit_with(None));
        assert_eq!(
            skipped.len(),
            30,
            "one entry a read group, even when skipped"
        );
        assert!(skipped.iter().all(|estimate| matches!(
            estimate,
            ContaminationEstimate::NotIdentified {
                reason: NotIdentifiedReason::NotAsked
            }
        )));
        assert!(
            estimates(&fit_with(Some(ContaminationBatches::Everyone)))
                .iter()
                .any(|estimate| matches!(estimate, ContaminationEstimate::Estimated { .. })),
            "the same panel, estimated, gives fractions"
        );
    }

    /// **Where every genotype's weight comes out zero, the dosage is twice the panel
    /// frequency.** A thousand alternative reads in two thousand underflow all three: the
    /// binomial terms are `0.002^1000`, `0.5^2000` and `0.998^1000 × 0.002^1000`.
    #[test]
    fn a_dosage_whose_weights_all_underflow_is_twice_the_panel_frequency() {
        let priors = genotype_priors(0.3, 0.0);
        assert_eq!(dosage_of(1_000, 2_000, &priors, 0.3, 0.002), 0.6);
        let ordinary = dosage_of(3, 6, &priors, 0.3, 0.002);
        assert!(
            ordinary > 0.9 && ordinary < 1.1,
            "three reads in six is a heterozygote: {ordinary}"
        );
    }

    /// **`(components + 1) / samples` is the panel's *mean* leverage, not every sample's.**
    /// Twenty samples spread evenly along one axis average exactly 0.10 and range from 0.05 at
    /// the middle to 0.19 at the ends — a sample at the end of an axis always supplies more of
    /// its own line, and that is a property of a straight line rather than a defect. The
    /// refusal is set well above the ends of an evenly filled axis for that reason.
    #[test]
    fn an_evenly_spread_panel_averages_its_fair_share_and_none_of_it_is_refused() {
        let coordinates: Vec<Vec<f64>> = (0..20).map(|s| vec![(s as f64 - 9.5) / 10.0]).collect();
        let leverage = coordinate_leverage(&coordinates, 1);
        let mean: f64 = leverage.iter().sum::<f64>() / leverage.len() as f64;
        let fair = 2.0 / 20.0;
        assert!((mean - fair).abs() < 1e-6, "{mean} against {fair}");
        let largest = leverage.iter().copied().fold(0.0_f64, f64::max);
        assert!(
            largest < MAX_LEVERAGE,
            "the worst placed sample is at {largest}"
        );
        assert!(
            largest > mean,
            "an end of the axis supplies more than the average"
        );
    }

    /// **The refusal's own oracle.** A sample sitting alone at the end of an axis supplies most
    /// of its own fitted frequency, and that is what the refusal is keyed on.
    #[test]
    fn a_sample_alone_at_the_end_of_an_axis_supplies_most_of_its_own_frequency() {
        let mut coordinates: Vec<Vec<f64>> = (0..19).map(|_| vec![0.0]).collect();
        coordinates.push(vec![1.0]);
        let leverage = coordinate_leverage(&coordinates, 1);
        assert!(
            leverage[19] > MAX_LEVERAGE,
            "the lone sample supplies {} of its own line",
            leverage[19]
        );
        assert!(
            leverage[0] < 0.2,
            "the nineteen together supply {} each",
            leverage[0]
        );
    }

    #[test]
    fn the_mixture_is_flat_where_the_two_genotypes_agree() {
        // Both plants homozygous reference: no share of reads from the other one shows.
        let clean = ln_marker(0, 20..=20, 0.001, 0.001, 0.0, 0.002, 0.0);
        let contaminated = ln_marker(0, 20..=20, 0.001, 0.001, 0.0, 0.002, 0.2);
        assert!(
            (clean - contaminated).abs() < 0.05,
            "contamination is invisible where the two plants carry the same allele"
        );
    }

    #[test]
    fn a_small_share_of_stray_reads_scores_better_contaminated_than_clean() {
        // Two reads in fifty on the other allele, at a position where the allele is common:
        // too few for a heterozygote, too many for the error rate.
        let clean = ln_marker(2, 50..=50, 0.3, 0.3, 0.0, 0.002, 0.0);
        let contaminated = ln_marker(2, 50..=50, 0.3, 0.3, 0.0, 0.002, 0.04);
        assert!(
            contaminated > clean,
            "clean {clean}, contaminated {contaminated}"
        );
    }

    // ---- the whole estimator, on a panel drawn with known contamination ----------

    use crate::parameter_estimation::joint::census::{
        AlleleObservation, DepthCap, DepthLadderDigest, GenericEvidence, ObservedAllele,
        PackedDepthCodes, ReadCap, RecordingTerms, SampleCensusEvidence, Section, SectionKey,
        SelectionTermsDigest,
    };
    use crate::parameter_estimation::joint::loci::{
        CatalogBuildSettings, CensusLociDigester, ReferenceDigest, RegionSetDigest, SelectionTerms,
    };
    use crate::repeat_catalog::StrRepeatCriteria;
    use crate::tandem_repeat::ScanParams;
    use crate::types::ReadGroupId;
    use std::collections::BTreeMap;

    struct Rng(u64);

    impl Rng {
        fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1_u64 << 53) as f64
        }

        fn gamma(&mut self, shape: f64) -> f64 {
            if shape < 1.0 {
                let u = self.uniform().max(1e-12);
                return self.gamma(shape + 1.0) * float::powf(u, 1.0 / shape);
            }
            let d = shape - 1.0 / 3.0;
            let c = 1.0 / (9.0 * d).sqrt();
            loop {
                let u1 = self.uniform().max(1e-12);
                let u2 = self.uniform();
                let z = (-2.0 * float::ln(u1)).sqrt() * float::cos(2.0 * std::f64::consts::PI * u2);
                let v = float::powi(1.0 + c * z, 3);
                if v <= 0.0 {
                    continue;
                }
                if float::ln(self.uniform().max(1e-12)) < 0.5 * z * z + d - d * v + d * float::ln(v)
                {
                    return d * v;
                }
            }
        }

        fn beta(&mut self, a: f64, b: f64) -> f64 {
            let x = self.gamma(a);
            let y = self.gamma(b);
            (x / (x + y)).clamp(1e-4, 1.0 - 1e-4)
        }

        fn binomial(&mut self, n: u32, p: f64) -> u32 {
            (0..n).filter(|_| self.uniform() < p).count() as u32
        }

        fn poisson(&mut self, mean: f64) -> u32 {
            let limit = float::exp(-mean);
            let mut product = self.uniform();
            let mut count = 0;
            while product > limit && count < 200 {
                count += 1;
                product *= self.uniform();
            }
            count
        }
    }

    /// A panel of `groups` subpopulations diverged by `fst`, one sample of which is
    /// contaminated at `alpha` by a plant drawn from the whole panel.
    ///
    /// **The contaminant is drawn from the panel and not from the contaminated sample's own
    /// subpopulation**, because that is the harder case and the one a sequencing batch
    /// produces: a neighbouring library on the same run is whoever else was on the plate.
    fn structured_panel(
        samples: usize,
        markers: usize,
        depth: f64,
        groups: usize,
        fst: f64,
        spiked: Option<(usize, f64)>,
        seed: u64,
    ) -> Vec<SampleCensusEvidence> {
        // One library holding every read, which is what every measurement before 2026-08-20
        // was made on.
        structured_panel_of_libraries(
            samples,
            markers,
            depth,
            groups,
            fst,
            &[DrawnLibrary {
                depth_share: 1.0,
                spiked,
            }],
            seed,
        )
    }

    /// One library of every drawn plant.
    #[derive(Copy, Clone)]
    struct DrawnLibrary {
        /// Its share of the plant's reads. **A share and not a depth**, so a plant's total is
        /// unchanged however many libraries it was prepared into and the only thing a test
        /// varies is how its reads are divided.
        depth_share: f64,
        /// Which sample a second plant's reads went into here, and what fraction of this
        /// library's reads they are. `None` for a library nobody's stray reads reached.
        spiked: Option<(usize, f64)>,
    }

    /// The same panel, with every plant's reads divided between several libraries.
    ///
    /// `libraries` gives one entry per library — see [`DrawnLibrary`].
    fn structured_panel_of_libraries(
        samples: usize,
        markers: usize,
        depth: f64,
        groups: usize,
        fst: f64,
        libraries: &[DrawnLibrary],
        seed: u64,
    ) -> Vec<SampleCensusEvidence> {
        structured_panel_with_a_second_allele(
            samples,
            markers,
            depth,
            groups,
            fst,
            libraries,
            seed,
            &|_, _| false,
            1,
            false,
        )
    }

    /// The same, with the alternative reads of sample `s` at position `index` recorded as `G`
    /// rather than `C` wherever `on_g(s, index)` says so — a position where the cohort carries
    /// two alternative alleles.
    #[allow(
        clippy::too_many_arguments,
        reason = "the panel's own list plus the one thing this variant changes"
    )]
    fn structured_panel_with_a_second_allele(
        samples: usize,
        markers: usize,
        depth: f64,
        groups: usize,
        fst: f64,
        libraries: &[DrawnLibrary],
        seed: u64,
        on_g: &dyn Fn(usize, usize) -> bool,
        variable_every: usize,
        donor_from_own_group: bool,
    ) -> Vec<SampleCensusEvidence> {
        drawn_panel(
            samples,
            markers,
            depth,
            groups,
            fst,
            libraries,
            seed,
            on_g,
            variable_every,
            donor_from_own_group,
            None,
        )
    }

    /// The panel every generator above draws. `heterozygous`, when given as `(plants, share)`,
    /// makes each of the first `plants` samples heterozygous at about `share` of the segregating
    /// markers whatever its drawn genotype — plants far more heterozygous than the panel's
    /// frequencies predict, as F2 plants or F1s can be. Those draws come from a generator of their own, so every other
    /// panel is drawn exactly as before.
    #[allow(clippy::too_many_arguments, reason = "the panel's whole description")]
    fn drawn_panel(
        samples: usize,
        markers: usize,
        depth: f64,
        groups: usize,
        fst: f64,
        libraries: &[DrawnLibrary],
        seed: u64,
        on_g: &dyn Fn(usize, usize) -> bool,
        variable_every: usize,
        donor_from_own_group: bool,
        heterozygous: Option<(usize, f64)>,
    ) -> Vec<SampleCensusEvidence> {
        const ERROR: f64 = 0.002;
        let sections = samples * libraries.len();
        let slot = |sample: usize, library: usize| sample * libraries.len() + library;
        let mut rng = Rng(seed);
        let edges = DepthBinEdges::for_census();
        let mut own_rng = Rng(seed ^ 0x0E7E_2026);
        let mut codes: Vec<PackedDepthCodes> = (0..sections)
            .map(|_| PackedDepthCodes::never_walked(markers))
            .collect();
        let mut sparse: Vec<Vec<AlleleObservation>> = vec![Vec::new(); sections];
        let group_of = |s: usize| s * groups / samples;

        for index in 0..markers {
            let ancestral = if index % variable_every == 0 {
                0.05 + 0.90 * rng.uniform()
            } else {
                // An invariant position: every copy is the reference, so its only
                // non-reference reads are sequencing errors.
                0.0
            };
            let scale = (1.0 - fst) / fst.max(1e-9);
            let per_group: Vec<f64> = (0..groups)
                .map(|_| {
                    if fst <= 0.0 || ancestral == 0.0 {
                        ancestral
                    } else {
                        rng.beta(ancestral * scale, (1.0 - ancestral) * scale)
                    }
                })
                .collect();
            let mut genotypes: Vec<u32> = (0..samples)
                .map(|s| rng.binomial(2, per_group[group_of(s)]))
                .collect();
            if let Some((plants, share)) = heterozygous
                && ancestral > 0.0
            {
                for genotype in &mut genotypes[..plants] {
                    if own_rng.uniform() < share {
                        *genotype = 1;
                    }
                }
            }
            for s in 0..samples {
                for (library, settings) in libraries.iter().enumerate() {
                    let reads = rng.poisson(depth * settings.depth_share);
                    let mut alternative = 0;
                    for _ in 0..reads {
                        let from = match &settings.spiked {
                            Some((which, alpha)) if *which == s && rng.uniform() < *alpha => {
                                let donor = (rng.uniform() * samples as f64) as usize % samples;
                                if donor_from_own_group {
                                    // The same place within the spiked sample's own group.
                                    let size = samples / groups;
                                    genotypes[group_of(s) * size + donor % size]
                                } else {
                                    genotypes[donor]
                                }
                            }
                            _ => genotypes[s],
                        };
                        if rng.uniform() < read_share(from as usize, ERROR) {
                            alternative += 1;
                        }
                    }
                    let here = slot(s, library);
                    codes[here].set(index, DepthCode::Binned(edges.bin_for(reads)));
                    if alternative > 0 {
                        sparse[here].push(AlleleObservation {
                            index: index as u32,
                            allele: if on_g(s, index) {
                                ObservedAllele::G
                            } else {
                                ObservedAllele::C
                            },
                            reads: u8::try_from(alternative)
                                .expect("a drawn count fits the census's one-byte field"),
                        });
                    }
                }
            }
        }

        let terms = RecordingTerms {
            selection: SelectionTermsDigest::of(&SelectionTerms {
                seed,
                reference: ReferenceDigest([7; 16]),
                analysed_regions: RegionSetDigest([9; 16]),
                catalog_built_under: Some(CatalogBuildSettings {
                    criteria: StrRepeatCriteria::default(),
                    scan: ScanParams::default(),
                    tool_version: "0.1.0".to_string(),
                }),
                ssr_criteria: Some(StrRepeatCriteria::default()),
                generic_target: markers as u64,
                ssr_cap: 1_000,
            }),
            kept_loci: CensusLociDigester::new().finish(),
            ssr_stratum_counts: Default::default(),
            read_cap: ReadCap(1_000),
            depth_ladder: DepthLadderDigest::of(&DepthBinEdges::for_census()),
            depth_cap: DepthCap::new(124),
        };
        (0..samples)
            .map(|s| {
                // **Plant `s`'s library `k` is a read group of its own**, because a library is
                // one plant's DNA preparation and no two plants ever share one. So the panel's
                // identifiers run `s * libraries + k`, one per library, as a run-wide
                // numbering would give them.
                let held = (0..libraries.len())
                    .map(|k| {
                        let here = slot(s, k);
                        (
                            SectionKey::Generic(read_group_of(s, k, libraries.len())),
                            Section::Generic(GenericEvidence::from_parts(
                                std::mem::replace(
                                    &mut codes[here],
                                    PackedDepthCodes::never_walked(0),
                                ),
                                std::mem::take(&mut sparse[here]),
                            )),
                        )
                    })
                    .collect();
                SampleCensusEvidence::resident(
                    format!("s{s:02}"),
                    terms.clone(),
                    NamedReadGroup::drawn_for(
                        &format!("s{s:02}"),
                        (0..libraries.len()).map(|k| read_group_of(s, k, libraries.len())),
                    ),
                    BTreeMap::new(),
                    held,
                )
            })
            .collect()
    }

    /// Plant `s`'s library slot `k`, as the read group the drawn panel gives it.
    fn read_group_of(s: usize, k: usize, libraries: usize) -> ReadGroupId {
        ReadGroupId(u32::try_from(s * libraries + k).expect("a drawn panel fits in u32"))
    }

    /// Which library slot a read group is, whichever plant it belongs to — what an assertion
    /// about "the thin library" is really about.
    fn library_slot(group: ReadGroupId, libraries: usize) -> usize {
        group.get() as usize % libraries
    }

    /// One error rate for every read group the drawn panel uses — **one per plant per library
    /// slot**, since each of those is a library of its own.
    fn error_rates(samples: usize, libraries: usize, rate: f64) -> BTreeMap<ReadGroupId, f64> {
        (0..samples)
            .flat_map(|s| (0..libraries).map(move |k| (read_group_of(s, k, libraries), rate)))
            .collect()
    }

    /// The drawn panel as the cohort this module's door takes.
    fn as_cohort(panel: &[SampleCensusEvidence]) -> CohortCensusEvidence {
        CohortCensusEvidence::new(panel.to_vec()).expect("a drawn panel records one way")
    }

    /// Every sample's first library's fraction, in sample order — what a one-library panel's
    /// assertions are about.
    fn alphas(estimates: &[SampleContaminationEstimates]) -> Vec<f64> {
        estimates
            .iter()
            .map(|sample| alpha_of(&sample[0].1))
            .collect()
    }

    fn alpha_of(estimate: &ContaminationEstimate) -> f64 {
        match estimate {
            ContaminationEstimate::Estimated { alpha, .. } => *alpha,
            ContaminationEstimate::NotIdentified { .. } => f64::NAN,
        }
    }

    /// **A plant contaminated by a member of its own sequencing batch is found when the batches
    /// are declared**, and every clean plant comes back clean. Two diverged groups of 20 plants
    /// at 3 reads a position, each group sequenced as one batch; plant 0 is spiked at 5% with
    /// reads of plants of its own group. Scored against its batch, the contaminant's frequency is
    /// its own group's; scored against everyone, it is the two groups' mean.
    ///
    /// Measured (2026-11-30): **0.060 against its batch and 0.023 against everyone**. A
    /// contaminant from the plant's own group carries alleles its own ancestry already expects,
    /// and only a frequency that knows which group the stray reads came from sees them as
    /// another plant's.
    #[test]
    fn a_plant_contaminated_within_its_declared_batch_is_found() {
        let samples = 40;
        let panel = structured_panel_with_a_second_allele(
            samples,
            12_000,
            3.0,
            2,
            0.2,
            &[DrawnLibrary {
                depth_share: 1.0,
                spiked: Some((0, 0.05)),
            }],
            0xBA7C_0001,
            &|_, _| false,
            1,
            true,
        );
        let fitted = |batch_of_sample: &[Option<u32>]| {
            alphas(
                &fit_contamination_in_batches(
                    &mut as_cohort(&panel),
                    &DepthBinEdges::for_census(),
                    &error_rates(samples, 1, 0.002),
                    &vec![0.0; samples],
                    &[],
                    batch_of_sample,
                    &ContaminationConfig::default(),
                )
                .expect("a resident census has no file to fail on"),
            )
        };
        let by_group: Vec<Option<u32>> = (0..samples).map(|s| Some((s / 20) as u32)).collect();
        let batched = fitted(&by_group);
        let together = fitted(&vec![Some(0); samples]);
        let worst_clean = batched[1..].iter().copied().fold(0.0_f64, f64::max);
        eprintln!(
            "spiked at 0.05 from its own group: {:.4} against its batch, {:.4} against everyone; \
             worst clean plant {worst_clean:.4}",
            batched[0], together[0]
        );
        assert!(
            batched[0] > 0.03,
            "the 5% plant came back at {}",
            batched[0]
        );
        assert!(
            batched[0] > together[0],
            "the batch is what finds it: {} against {}",
            batched[0],
            together[0]
        );
        assert_eq!(worst_clean, 0.0, "a clean plant came back contaminated");
    }

    /// The panel the 2026-12-05 review measured small batches on: 40 samples of one population
    /// (20 drawn groups of two at `F_st` 0, so every position segregates), 12,000 markers, and
    /// sample 0 given 10% of reads drawn from its group of two — half its own, so 5% foreign.
    fn small_batch_panel(depth: f64) -> Vec<SampleCensusEvidence> {
        structured_panel_with_a_second_allele(
            40,
            12_000,
            depth,
            20,
            0.0,
            &[DrawnLibrary {
                depth_share: 1.0,
                spiked: Some((0, 0.10)),
            }],
            0xBA7C_0101,
            &|_, _| false,
            1,
            true,
        )
    }

    /// Every sample's fraction on `panel`, with batches of `k` consecutive samples.
    fn fitted_in_batches_of(panel: &[SampleCensusEvidence], k: usize) -> Vec<f64> {
        let samples = panel.len();
        let by: Vec<Option<u32>> = (0..samples).map(|s| Some((s / k) as u32)).collect();
        alphas(
            &fit_contamination_in_batches(
                &mut as_cohort(panel),
                &DepthBinEdges::for_census(),
                &error_rates(samples, 1, 0.002),
                &vec![0.0; samples],
                &[],
                &by,
                &ContaminationConfig::default(),
            )
            .expect("a resident census has no file to fail on"),
        )
    }

    /// **A small batch does not make its clean samples contaminated.** While the sample was kept
    /// in its own batch's contaminant frequency, every clean sample of this panel in a batch of
    /// two at 3 reads a position came back at the 0.5 ceiling, and in batches of five at 0.067
    /// (median) — all 38 above 1% (review 2026-12-05). Left out, they stay near 0.
    #[test]
    fn clean_samples_in_batches_of_two_and_five_stay_near_zero_at_three_reads() {
        let panel = small_batch_panel(3.0);
        for k in [2_usize, 5] {
            let alpha = fitted_in_batches_of(&panel, k);
            // Samples 0 and 1 are the spiked one and the one whose group it was spiked from.
            let worst_clean = alpha[2..]
                .iter()
                .copied()
                .filter(|a| !a.is_nan())
                .fold(0.0_f64, f64::max);
            assert!(
                worst_clean < 0.01,
                "batches of {k}: a clean sample came back at {worst_clean}"
            );
        }
    }

    /// The review's table, rerun: the spiked sample's fraction and the clean samples' median and
    /// largest, for batches of 2, 3, 5, 10 and everyone, at 2, 3, 8 and 15 reads a position.
    /// Prints only; takes about a minute. `cargo test --lib small_batch_table -- --ignored
    /// --nocapture`.
    #[test]
    #[ignore = "a measurement, not a check"]
    fn small_batch_table() {
        for depth in [2.0, 3.0, 8.0, 15.0] {
            let panel = small_batch_panel(depth);
            for k in [2_usize, 3, 5, 10, 40] {
                let alpha = fitted_in_batches_of(&panel, k);
                let mut clean: Vec<f64> =
                    alpha[2..].iter().copied().filter(|a| !a.is_nan()).collect();
                clean.sort_by(f64::total_cmp);
                let above = clean.iter().filter(|&&a| a > 0.01).count();
                eprintln!(
                    "| {depth} | {k} | {:.4} | {:.4} / {:.4} | {above} of {} |",
                    alpha[0],
                    clean[clean.len() / 2],
                    clean[clean.len() - 1],
                    clean.len()
                );
            }
        }
    }

    /// **A batch of one has no contaminant frequency once the sample leaves itself out**, so it
    /// is refused before the frequency is read (`AloneInItsBatch`, tested below); in a batch of
    /// two the frequency is the other sample's dosage alone.
    #[test]
    fn the_batch_frequency_leaves_the_sample_out() {
        let marker = Marker {
            alternative: Vec::new(),
            depth: Vec::new(),
            depth_low: Vec::new(),
            depth_high: Vec::new(),
            pooled: 0.5,
            dosage: vec![2.0, 0.0, 1.0],
            cleanliness: 1.0,
        };
        let batches = BatchDosage::of(std::slice::from_ref(&marker), &[Some(0), Some(0), Some(1)]);
        // Sample 0 (dosage 2) in a batch of two with sample 1 (dosage 0): only sample 1 counts.
        assert_eq!(batches.frequency(0, 0, 2.0), 1e-3, "clamped from 0");
        assert_eq!(batches.frequency(0, 0, 0.0), 1.0 - 1e-3, "clamped from 1");
        assert_eq!(
            batches.size[1], 1,
            "sample 2 is alone, and refused upstream"
        );
    }

    /// **A sample in no batch is not fitted, and a batch of one sample has nobody to have
    /// contaminated it** — both come back unidentified, with their reason, even where the
    /// sample was in fact contaminated; the other samples are fitted as usual.
    #[test]
    fn a_sample_in_no_batch_or_alone_in_one_is_not_fitted() {
        let samples = 30;
        let panel = structured_panel(samples, 6_000, 3.0, 1, 0.0, Some((0, 0.05)), 0xBA7C_0002);
        let mut batch_of_sample: Vec<Option<u32>> = vec![Some(0); samples];
        batch_of_sample[0] = None;
        batch_of_sample[1] = Some(1);
        let estimates = fit_contamination_in_batches(
            &mut as_cohort(&panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 1, 0.002),
            &vec![0.0; samples],
            &[],
            &batch_of_sample,
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on");
        assert_eq!(
            estimates[0][0].1,
            ContaminationEstimate::NotIdentified {
                reason: NotIdentifiedReason::NotInABatch
            }
        );
        assert_eq!(
            estimates[1][0].1,
            ContaminationEstimate::NotIdentified {
                reason: NotIdentifiedReason::AloneInItsBatch
            }
        );
        assert!(
            estimates[2..]
                .iter()
                .all(|of_sample| matches!(of_sample[0].1, ContaminationEstimate::Estimated { .. })),
            "the batched samples are fitted"
        );
    }

    /// **The test that says the whole thing works, and the one a pooled frequency fails.**
    /// A panel of four diverged subpopulations with one sample contaminated at 3%: that sample
    /// has to be found, and it has to stand clear of the cleanest-looking of the others.
    ///
    /// A clean structured panel is *passed* by an estimator using the pooled frequency, which
    /// returns zero for everybody — so the test that catches a broken frequency is a spiked
    /// panel whose contaminated sample must be found, not a clean one whose samples must all
    /// read zero (`joint_contamination_2026-08-12.md` §3).
    ///
    /// **At 5 reads a position, not 3**, since the sample left itself out of its batch's
    /// contaminant frequency (2026-12-05). Measured then on this panel, the 3% sample came back
    /// at 0 at 3×, 0.0195 at 5×, 0.0264 at 8×, 0.0293 at 15× and 0.0278 at 30×, with every clean
    /// sample at 0. Kept in, it came back at 0.0166 at 3×.
    #[test]
    fn a_contaminated_sample_in_a_diverged_panel_is_found_and_stands_clear() {
        let samples = 40;
        let panel = structured_panel(samples, 12_000, 5.0, 4, 0.20, Some((0, 0.03)), 0x51ED2709);
        let estimates = fit_contamination(
            &mut as_cohort(&panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 1, 0.002),
            &vec![0.0; samples],
            &[],
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on");
        let alpha = alphas(&estimates);
        let spiked = alpha[0];
        let worst_clean = alpha[1..].iter().copied().fold(0.0_f64, f64::max);
        eprintln!("spiked at 0.030 came back {spiked:.4}; worst of the 39 clean {worst_clean:.4}");
        // **Detection, not magnitude** — see the module doc's note on attenuation. Measured at
        // 3× with the sample kept in: 0.0166 for a truth of 0.030, against a worst clean sample
        // of 0.0032, and the estimate did not move with more markers (0.0163 at 60,000) while the
        // floor did (0.0004). So what this asserts is that the contaminated sample is found and
        // stands clear, which is what a threshold has to do.
        assert!(
            spiked > 0.012,
            "the 3% sample came back at {spiked}, which no sensible threshold would catch"
        );
        assert!(
            spiked > 4.0 * worst_clean.max(1e-4),
            "the 3% sample at {spiked} does not stand clear of the worst clean one at \
             {worst_clean}"
        );
    }

    /// The other half of the pair: **nobody contaminated must come back as somebody
    /// contaminated.** A false positive means telling a lab to repeat a sequencing run.
    #[test]
    fn a_clean_diverged_panel_flags_nobody_badly() {
        let samples = 40;
        let panel = structured_panel(samples, 12_000, 3.0, 4, 0.20, None, 0xA5A5_1234);
        let estimates = fit_contamination(
            &mut as_cohort(&panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 1, 0.002),
            &vec![0.0; samples],
            &[],
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on");
        let alpha = alphas(&estimates);
        let worst = alpha.iter().copied().fold(0.0_f64, f64::max);
        let mean = alpha.iter().sum::<f64>() / alpha.len() as f64;
        eprintln!("clean panel: worst {worst:.4}, mean {mean:.4}");
        assert!(
            worst < 0.03,
            "a clean panel's worst sample came back at {worst}"
        );
    }

    /// **The whole fit's contamination on a panel where most positions do not vary**, as in a
    /// real genome: one position in `variable_every` segregates, and at every other one the only
    /// non-reference reads are sequencing errors. Forty plants of one population, every
    /// fraction fitted by [`fit_jointly`](super::super::fit::fit_jointly) exactly as
    /// `estimate-parameters` fits it. Returns every plant's fraction, plant 0 first.
    fn fitted_on_a_mostly_invariant_panel(
        depth: f64,
        variable_every: usize,
        spiked: Option<f64>,
        seed: u64,
    ) -> Vec<f64> {
        fitted_with_a_heterozygous_plant(depth, variable_every, spiked, None, seed)
    }

    /// [`fitted_on_a_mostly_invariant_panel`], with its first `heterozygous.0` plants made
    /// heterozygous at a share `heterozygous.1` of the segregating positions at least.
    fn fitted_with_a_heterozygous_plant(
        depth: f64,
        variable_every: usize,
        spiked: Option<f64>,
        heterozygous: Option<(usize, f64)>,
        seed: u64,
    ) -> Vec<f64> {
        use super::super::fit::{JointFitConfig, fit_jointly};
        let panel = drawn_panel(
            40,
            40_000,
            depth,
            1,
            0.0,
            &[DrawnLibrary {
                depth_share: 1.0,
                spiked: spiked.map(|alpha| (0, alpha)),
            }],
            seed,
            &|_, _| false,
            variable_every,
            false,
            heterozygous,
        );
        let fit = fit_jointly(
            &mut as_cohort(&panel),
            &JointFitConfig {
                starting_points: JointFitConfig::default()
                    .starting_points
                    .into_iter()
                    .take(1)
                    .collect(),
                contamination_batches: Some(ContaminationBatches::Everyone),
                ..JointFitConfig::default()
            },
        )
        .expect("the drawn panel fits");
        fit.contamination
            .values()
            .flat_map(|of_sample| {
                of_sample.iter().map(|(_, estimate)| match estimate {
                    ContaminationEstimate::Estimated { alpha, .. } => *alpha,
                    ContaminationEstimate::NotIdentified { .. } => f64::NAN,
                })
            })
            .collect()
    }

    /// **At two reads a position a clean panel used to come back heavily contaminated**, because
    /// two error reads on one base among the 80 that forty plants put on a position pass the
    /// marker's 2% frequency bar, and a stray read is what a fraction is measured from. With one
    /// position in 400 segregating, the median clean plant came back 21% contaminated at 2× and
    /// every plant at the 50% ceiling; on a simulated outbred cohort of forty at 2× (2026-11-30)
    /// four markers in five were such positions and the median plant came back 41%. The markers
    /// are now the positions the fit judges segregating ([`marker_weight`]), and a fraction is
    /// kept only where it beats none clearly ([`MIN_LIKELIHOOD_RATIO`]).
    ///
    /// Every plant must come back exactly clean or not identified — at 2× with one position in
    /// 400 segregating there are too few markers left, and *not identified* is the honest answer.
    #[test]
    fn a_clean_shallow_panel_with_invariant_positions_comes_back_clean() {
        for variable_every in [100, 400] {
            for (depth, seed) in [(2.0, 0xC1EA_0002), (3.0, 0xC1EA_0003), (30.0, 0xC1EA_0030)] {
                let alpha = fitted_on_a_mostly_invariant_panel(depth, variable_every, None, seed);
                let worst = alpha
                    .iter()
                    .copied()
                    .filter(|a| !a.is_nan())
                    .fold(0.0_f64, f64::max);
                let refused = alpha.iter().filter(|a| a.is_nan()).count();
                eprintln!(
                    "clean, 1 in {variable_every} segregating, {depth}x: worst {worst:.4}, \
                     {refused} not identified"
                );
                assert_eq!(
                    worst, 0.0,
                    "a clean plant came back contaminated at {worst} ({depth}x, one position \
                     in {variable_every} segregating)"
                );
            }
        }
    }

    /// **…and a plant contaminated at 5% is found at 30×, but not at 2× or 3×**, with every clean
    /// plant beside it at zero. Measured (2026-12-05, the sample left out of its own batch's
    /// contaminant frequency): 0 at 2× and 3×, 0.0467 at 30×. With the sample kept in
    /// (2026-11-30) it came back at 0.0759 at 2×, 0.0446 at 3× and 0.0476 at 30×, but kept in, a
    /// small batch invented contamination in every clean sample (see [`BatchDosage`]). At 2× and
    /// 3× this asserts the clean side only.
    #[test]
    fn a_contaminated_plant_in_a_shallow_panel_with_invariant_positions_is_found() {
        for (depth, seed) in [(2.0, 0x5B1C_0002), (3.0, 0x5B1C_0003), (30.0, 0x5B1C_0030)] {
            let alpha = fitted_on_a_mostly_invariant_panel(depth, 20, Some(0.05), seed);
            let worst_clean = alpha[1..]
                .iter()
                .copied()
                .filter(|a| !a.is_nan())
                .fold(0.0_f64, f64::max);
            eprintln!(
                "spiked at 0.05, {depth}x: came back {:.4}; worst clean {worst_clean:.4}",
                alpha[0]
            );
            if depth >= 30.0 {
                assert!(
                    alpha[0] > 0.03,
                    "the 5% plant came back at {} at {depth}x",
                    alpha[0]
                );
            }
            assert_eq!(
                worst_clean, 0.0,
                "a clean plant came back at {worst_clean} at {depth}x"
            );
        }
    }

    /// **A plant far more heterozygous than the panel's frequencies predict is not read as
    /// contaminated.** Five plants of forty are heterozygous at 80% or more of the segregating
    /// positions, where their frequencies predict about a third: F2 plants that inherited unusually
    /// little of either parent whole, or F1s. (One such plant alone stands apart on the panel's
    /// axes and is refused as its own echo, which is a different answer.) Its fitted F cannot go below 0, so unless the fit lets its own
    /// heterozygosity rise, the extra heterozygotes have nowhere to go but another sample's reads
    /// (on a simulated F2 at 15×, the shipped fit put the five most heterozygous plants at the
    /// 0.5 bound; `contamination_fix.md`).
    #[test]
    fn a_plant_much_more_heterozygous_than_its_frequencies_reads_clean() {
        for (depth, seed) in [
            (2.0, 0x4E7E_0002),
            (3.0, 0x4E7E_0003),
            (15.0, 0x4E7E_0015),
            (30.0, 0x4E7E_0030),
        ] {
            let alpha = fitted_with_a_heterozygous_plant(depth, 20, None, Some((5, 0.8)), seed);
            eprintln!("heterozygous plants, {depth}x: came back {:?}", &alpha[..5]);
            assert!(
                alpha[..5].iter().all(|&a| a == 0.0),
                "a heterozygous plant came back contaminated at {depth}x: {:?}",
                &alpha[..5]
            );
        }
    }

    // ---- the grain: one fraction a library ------------------------------------------

    /// **The finding the change exists for: one library contaminated and the other clean.**
    ///
    /// A plant whose DNA was prepared into two libraries, a second plant's reads in one of them
    /// and none in the other. One number for the whole plant can only be the average of the two,
    /// which is wrong for both — it understates the contaminated library and slanders the clean
    /// one. The library grain has to tell them apart.
    #[test]
    fn a_contaminated_library_is_told_from_the_clean_one_beside_it() {
        let samples = 30;
        // Twenty reads a position over two libraries, so ten each — the fraction is read off
        // a read share, and at three reads a position a library holds one or two reads at most
        // markers and there is nothing to read a share from.
        let panel = structured_panel_of_libraries(
            samples,
            8_000,
            20.0,
            4,
            0.20,
            &[
                DrawnLibrary {
                    depth_share: 0.5,
                    spiked: Some((0, 0.06)),
                },
                DrawnLibrary {
                    depth_share: 0.5,
                    spiked: None,
                },
            ],
            0x51ED2709,
        );
        let by_library = fit_contamination(
            &mut as_cohort(&panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 2, 0.002),
            &vec![0.0; samples],
            &[],
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on");
        let (dirty, clean) = (alpha_of(&by_library[0][0].1), alpha_of(&by_library[0][1].1));
        // The worst any library of any uncontaminated plant reached — what a threshold has to
        // clear, and it is a property of this panel rather than a number to quote elsewhere.
        let worst_innocent = by_library[1..]
            .iter()
            .flatten()
            .map(|(_, estimate)| alpha_of(estimate))
            .filter(|a| !a.is_nan())
            .fold(0.0_f64, f64::max);

        eprintln!(
            "planted 0.060 in one library of two and nothing in the other.\n  \
             by library: {dirty:.4} and {clean:.4}, worst uncontaminated library {worst_innocent:.4}"
        );

        assert!(
            dirty > 4.0 * worst_innocent.max(1e-4),
            "the contaminated library came back at {dirty}, which does not stand clear of the \
             worst uncontaminated one at {worst_innocent}"
        );
        assert!(
            dirty > 3.0 * clean.max(1e-4),
            "the two libraries of one plant came back at {dirty} and {clean}, which a threshold \
             cannot separate"
        );
    }

    /// **A library with almost no reads must come back clean, not wrong.** The default
    /// assumption is that nothing is contaminated, and too little evidence should land near it
    /// rather than somewhere confident — while the counts beside the number still say the
    /// evidence was not there, so a reader can tell a measurement from an absence.
    #[test]
    fn a_library_with_almost_no_reads_reads_clean_and_says_how_little_it_saw() {
        let samples = 30;
        // Two libraries of every plant and nobody contaminated, one library holding a fortieth
        // of the plant's reads: half a read a position, so it has a read at well under half the
        // markers and two at almost none.
        let panel = structured_panel_of_libraries(
            samples,
            8_000,
            20.0,
            4,
            0.20,
            &[
                DrawnLibrary {
                    depth_share: 0.975,
                    spiked: None,
                },
                DrawnLibrary {
                    depth_share: 0.025,
                    spiked: None,
                },
            ],
            0x0BADF00D,
        );
        let estimates = fit_contamination(
            &mut as_cohort(&panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 2, 0.002),
            &vec![0.0; samples],
            &[],
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on");

        let mut worst_thin = 0.0_f64;
        let mut fewest = u64::MAX;
        let mut most = 0_u64;
        for sample in &estimates {
            for (group, estimate) in sample {
                if let ContaminationEstimate::Estimated {
                    alpha,
                    markers_with_reads,
                    ..
                } = estimate
                {
                    if library_slot(*group, 2) == 1 {
                        worst_thin = worst_thin.max(*alpha);
                        fewest = fewest.min(*markers_with_reads);
                    } else {
                        most = most.max(*markers_with_reads);
                    }
                }
            }
        }
        eprintln!(
            "the thin libraries saw at fewest {fewest} markers against the full ones\' {most}, \
             and the worst of them read {worst_thin:.4}"
        );
        assert!(
            fewest * 2 < most,
            "the thin library is not thin: {fewest} markers against {most}"
        );
        assert!(
            worst_thin < 0.01,
            "a library with almost no reads came back at {worst_thin}, which a 1% threshold \
             would flag"
        );
    }

    /// **The similarity matrix built a row at a time across threads is the one marker after
    /// marker on one thread gives, to the bit.** More markers than one block holds, and a last
    /// block that is not full.
    #[test]
    fn the_similarity_matrix_is_the_one_a_single_thread_adds_up() {
        let samples = 37;
        let mut rng = Rng(0x2545_f491_4f6c_dd1d);
        let markers: Vec<Marker> = (0..2 * crate::genetic_groups::similarity::MARKERS_A_BLOCK + 41)
            .map(|_| Marker {
                alternative: Vec::new(),
                depth: Vec::new(),
                depth_low: Vec::new(),
                depth_high: Vec::new(),
                pooled: rng.uniform().clamp(0.01, 0.99),
                dosage: (0..samples).map(|_| 2.0 * rng.uniform()).collect(),
                cleanliness: 1.0,
            })
            .collect();
        let mut serial = vec![0.0_f64; samples * samples];
        let mut centred = vec![0.0_f64; samples];
        for marker in &markers {
            let mean = 2.0 * marker.pooled;
            let scale = (marker.pooled * (1.0 - marker.pooled)).sqrt().max(1e-6);
            for (slot, dosage) in centred.iter_mut().zip(&marker.dosage) {
                *slot = (dosage - mean) / scale;
            }
            for i in 0..samples {
                for j in i..samples {
                    serial[i * samples + j] += centred[i] * centred[j];
                }
            }
        }
        for i in 0..samples {
            for j in 0..i {
                serial[i * samples + j] = serial[j * samples + i];
            }
        }
        let parallel = similarity_matrix(&markers, samples);
        assert!(
            serial
                .iter()
                .zip(&parallel)
                .all(|(a, b)| a.to_bits() == b.to_bits()),
            "the parallel similarity matrix differs from the serial one"
        );
    }

    #[test]
    fn the_solver_returns_none_on_a_singular_system() {
        let singular = [1.0, 2.0, 2.0, 4.0];
        assert!(solve(&singular, &[1.0, 2.0], 2).is_none());
        let ordinary = [2.0, 0.0, 0.0, 4.0];
        let answer = solve(&ordinary, &[2.0, 8.0], 2).expect("not singular");
        assert!((answer[0] - 1.0).abs() < 1e-12 && (answer[1] - 2.0).abs() < 1e-12);
    }
    fn fit_panel(panel: &[SampleCensusEvidence]) -> Vec<SampleContaminationEstimates> {
        let samples = panel.len();
        fit_contamination(
            &mut as_cohort(panel),
            &DepthBinEdges::for_census(),
            &error_rates(samples, 1, 0.002),
            &vec![0.0; samples],
            &[],
            &ContaminationConfig::default(),
        )
        .expect("a resident census has no file to fail on")
    }

    /// **The smallest cohorts.** One sample has no panel and is refused; two and three samples
    /// cannot reach the eight with reads that a marker needs ([`MIN_SAMPLES_WITH_DATA`]), so they
    /// are refused for too few markers; eight samples reach the axes, by the full solve. None of
    /// them reaches the Krylov method, and none fails.
    #[test]
    fn one_to_three_samples_are_refused_and_eight_reach_the_axes() {
        let refused_for = |samples: usize, reason: NotIdentifiedReason| {
            let panel = structured_panel(samples, 4_000, 3.0, 1, 0.20, None, 0x0123);
            for sample in &fit_panel(&panel) {
                for (_, estimate) in sample {
                    assert_eq!(*estimate, ContaminationEstimate::NotIdentified { reason });
                }
            }
        };
        refused_for(1, NotIdentifiedReason::NoPanel);
        refused_for(2, NotIdentifiedReason::TooFewMarkers);
        refused_for(3, NotIdentifiedReason::TooFewMarkers);
        // Eight samples reach the axes. With four axes a sample's mean leverage is 5/8, so most
        // are refused as their own echo; that is the fit's answer and not a failure.
        let panel = structured_panel(8, 4_000, 3.0, 2, 0.20, None, 0x0808);
        for sample in &fit_panel(&panel) {
            match sample[0].1 {
                ContaminationEstimate::Estimated { alpha, .. } => {
                    assert!((0.0..=0.5).contains(&alpha), "eight samples: α = {alpha}");
                }
                ContaminationEstimate::NotIdentified { reason } => assert_eq!(
                    reason,
                    NotIdentifiedReason::OwnFrequencyIsItsOwnEcho,
                    "eight samples refused before the axes"
                ),
            }
        }
    }

    /// **The eigenvectors of one, two and three samples' matrices**, which the fit never asks for
    /// today but which must not fail: as many unit vectors as there are samples, at most.
    #[test]
    fn the_axes_of_one_two_and_three_samples_are_unit_vectors() {
        let matrices: [&[f64]; 3] = [
            &[2.0],
            &[2.0, 1.0, 1.0, 3.0],
            &[4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 1.0],
        ];
        for (n, matrix) in (1..=3).zip(matrices) {
            let axes = leading_eigenvectors(matrix, n, DEFAULT_COMPONENTS);
            assert_eq!(axes.len(), n);
            for axis in 0..n {
                let norm: f64 = axes.iter().map(|row| row[axis] * row[axis]).sum();
                assert!(
                    (norm - 1.0).abs() < 1e-12,
                    "{n} samples, axis {axis}: |v|² = {norm}"
                );
            }
        }
    }

    /// **The same fractions, to the bit, at one thread and at four**, on a panel wide enough to
    /// take the Krylov method rather than the full solve.
    #[test]
    fn the_fit_is_the_same_at_one_thread_and_at_four() {
        let samples = 90;
        assert!(samples > EIGEN_SHAPE.kept + EIGEN_SHAPE.depth * EIGEN_SHAPE.block);
        let panel = structured_panel(samples, 6_000, 3.0, 4, 0.20, Some((0, 0.03)), 0x7EAD);
        let at = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("a thread pool")
                .install(|| fit_panel(&panel))
        };
        let (one, four) = (at(1), at(4));
        let bits = |estimates: &[SampleContaminationEstimates]| -> Vec<u64> {
            estimates
                .iter()
                .flat_map(|sample| sample.iter().map(|(_, e)| alpha_of(e).to_bits()))
                .collect()
        };
        assert_eq!(bits(&one), bits(&four));
        assert_eq!(one, four);
    }

    /// **The Krylov method's axes span the space the full solve's do**, on a similarity
    /// matrix built from a structured panel: the leverage, which depends on that space alone,
    /// agrees to 10⁻⁹.
    #[test]
    fn the_subspace_axes_give_the_leverage_the_full_solve_gives() {
        let samples = 120;
        let mut rng = Rng(0x1EAF_2026);
        let markers: Vec<Marker> = (0..3_000)
            .map(|_| {
                let ancestral = rng.uniform().clamp(0.05, 0.95);
                let frequencies: Vec<f64> = (0..5)
                    .map(|_| rng.beta(ancestral * 4.0, (1.0 - ancestral) * 4.0))
                    .collect();
                let dosage: Vec<f64> = (0..samples)
                    .map(|s| f64::from(rng.binomial(2, frequencies[s % 5])))
                    .collect();
                Marker {
                    alternative: Vec::new(),
                    depth: Vec::new(),
                    depth_low: Vec::new(),
                    depth_high: Vec::new(),
                    pooled: (dosage.iter().sum::<f64>() / (2.0 * samples as f64)).clamp(0.01, 0.99),
                    dosage,
                    cleanliness: 1.0,
                }
            })
            .collect();
        let gram = similarity_matrix(&markers, samples);
        let components = DEFAULT_COMPONENTS;
        let subspace = leading_eigenvectors(&gram, samples, components);
        let (diagonal, v) = linear_algebra::jacobi_rotations(&gram, samples, 1e-18, 1e-15);
        let mut order: Vec<usize> = (0..samples).collect();
        order.sort_by(|&i, &j| diagonal[j].total_cmp(&diagonal[i]));
        let full: Vec<Vec<f64>> = (0..samples)
            .map(|s| {
                order[..components]
                    .iter()
                    .map(|&a| v[s * samples + a])
                    .collect()
            })
            .collect();
        let (by_subspace, by_full) = (
            coordinate_leverage(&subspace, components),
            coordinate_leverage(&full, components),
        );
        for (a, b) in by_subspace.iter().zip(&by_full) {
            assert!((a - b).abs() < 1e-9, "leverage {a} against {b}");
        }
    }

    /// The full solve's `wanted` leading axes, one row per sample, as [`leading_eigenvectors`]
    /// lays them out.
    fn axes_by_the_full_solve(matrix: &[f64], n: usize, wanted: usize) -> Vec<Vec<f64>> {
        let (diagonal, v) = linear_algebra::jacobi_rotations(matrix, n, 1e-18, 1e-15);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| diagonal[j].total_cmp(&diagonal[i]));
        (0..n)
            .map(|s| order[..wanted].iter().map(|&a| v[s * n + a]).collect())
            .collect()
    }

    /// A drawn similarity matrix of `samples` from five subpopulations, as
    /// `the_subspace_axes_give_the_leverage_the_full_solve_gives` draws it.
    fn drawn_gram(samples: usize, markers: usize, seed: u64) -> Vec<f64> {
        let mut rng = Rng(seed);
        let markers: Vec<Marker> = (0..markers)
            .map(|_| {
                let ancestral = rng.uniform().clamp(0.05, 0.95);
                let frequencies: Vec<f64> = (0..5)
                    .map(|_| rng.beta(ancestral * 4.0, (1.0 - ancestral) * 4.0))
                    .collect();
                let dosage: Vec<f64> = (0..samples)
                    .map(|s| f64::from(rng.binomial(2, frequencies[s % 5])))
                    .collect();
                Marker {
                    alternative: Vec::new(),
                    depth: Vec::new(),
                    depth_low: Vec::new(),
                    depth_high: Vec::new(),
                    pooled: (dosage.iter().sum::<f64>() / (2.0 * samples as f64)).clamp(0.01, 0.99),
                    dosage,
                    cleanliness: 1.0,
                }
            })
            .collect();
        similarity_matrix(&markers, samples)
    }

    /// **The switch between the two solvers, at 64 and 65 samples.** 64 is the largest cohort
    /// that keeps the full solve, so its axes are the full solve's to the bit; 65 is the smallest
    /// that takes the Krylov method, whose basis there (64 vectors) is one short of the whole
    /// space, and its axes give the full solve's leverage to 10⁻⁹.
    #[test]
    fn the_axes_at_64_and_65_samples_are_the_full_solves() {
        assert_eq!(EIGEN_SHAPE.kept + EIGEN_SHAPE.depth * EIGEN_SHAPE.block, 64);
        let components = DEFAULT_COMPONENTS;
        let gram = drawn_gram(64, 2_000, 0x64);
        let bits = |axes: &[Vec<f64>]| -> Vec<u64> {
            axes.iter().flatten().map(|x| x.to_bits()).collect()
        };
        assert_eq!(
            bits(&leading_eigenvectors(&gram, 64, components)),
            bits(&axes_by_the_full_solve(&gram, 64, components))
        );
        let gram = drawn_gram(65, 2_000, 0x65);
        let by_krylov = leading_eigenvectors(&gram, 65, components);
        let by_full = axes_by_the_full_solve(&gram, 65, components);
        for (a, b) in coordinate_leverage(&by_krylov, components)
            .iter()
            .zip(&coordinate_leverage(&by_full, components))
        {
            assert!((a - b).abs() < 1e-9, "leverage {a} against {b}");
        }
    }

    /// **A similarity matrix of low rank or zero above 64 samples**, where the Krylov method's
    /// products collapse: 80 samples that are all alike (every centred dosage zero, so the matrix
    /// is zero), and 80 samples of two kinds (rank one). Either way the four axes come back
    /// orthonormal and finite, and the rank-one matrix's first axis is its one direction.
    #[test]
    fn the_axes_of_a_cohort_of_low_rank_are_orthonormal() {
        let samples = 80;
        let components = DEFAULT_COMPONENTS;
        let zero = vec![0.0; samples * samples];
        // Two kinds of sample, +1 and −1 on every marker: `d dᵀ` times the markers.
        let kind: Vec<f64> = (0..samples)
            .map(|s| if s % 3 == 0 { 1.0 } else { -1.0 })
            .collect();
        let rank_one: Vec<f64> = (0..samples * samples)
            .map(|k| 500.0 * kind[k / samples] * kind[k % samples])
            .collect();
        for (name, matrix) in [("zero", &zero), ("rank one", &rank_one)] {
            let axes = leading_eigenvectors(matrix, samples, components);
            assert_eq!(axes.len(), samples);
            for a in 0..components {
                for b in 0..components {
                    let dot: f64 = axes.iter().map(|row| row[a] * row[b]).sum();
                    let want = f64::from(u8::from(a == b));
                    assert!((dot - want).abs() < 1e-12, "{name}: axes {a}·{b} = {dot}");
                }
            }
        }
        let axes = leading_eigenvectors(&rank_one, samples, components);
        let along: f64 = axes
            .iter()
            .zip(&kind)
            .map(|(row, k)| row[0] * k)
            .sum::<f64>();
        let norm = (samples as f64).sqrt();
        assert!(
            (along.abs() - norm).abs() < 1e-10 * norm,
            "first axis along d: {along}"
        );
    }
}
