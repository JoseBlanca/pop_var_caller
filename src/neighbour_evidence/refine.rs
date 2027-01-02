//! **Re-calling every sample in one window** (`doc/devel/ng/spec/neighbour_evidence_pass.md` §2.2,
//! §3, §4.2).
//!
//! A window is a run of consecutive records: a *core*, whose genotypes this solve gives, and
//! *margins* either side read only for context. For each sample the solve chooses its templates
//! over the whole window, fits or reads its walk parameters, walks every site of the window, and
//! keeps the posteriors at the core's records. Samples are solved independently of one another,
//! so they are shared among threads and the result does not depend on how many there are.
//!
//! **With phasing the window is solved in rounds** (`neighbour_evidence_phasing.md` §2):
//! round 1 is the solve above; in each later round every sample copies other samples' haplotypes
//! from the round before, draws a path and re-estimates its own two haplotypes along it, and the
//! written result is the mean of the rounds after the first [`BURN_IN_ROUNDS`]: rounds 6 to
//! [`PHASING_ROUNDS`], 9 (`refine_window_in_rounds`).
//!
//! **A sample whose reads said nothing at a record is called there only with evidence nearby**
//! (§4.2): an informative record of its own within one segment length `S` on each side, or on one
//! side where the contig ends within `S` on the other — and only if the call's `GQ` is at least
//! [`NO_READ_MIN_GENOTYPE_QUALITY`] and it is not probably copying the background
//! ([`NO_READ_MAX_BACKGROUND_COPY`]). Without that its posterior is the cohort's frequency reached
//! through its templates — a confident `0/0` with nothing behind it — and it stays `./.`, with the
//! posterior as its `GP`.
//!
//! **Each sample's fills are checked on its own data** ([`FillCheck`]): at core records where its
//! reads settle its genotype, the genotype its neighbours alone predict — what it would be written
//! with had it no reads there — is compared with the reads'. With phasing those are only the
//! records hidden from the rounds, the only ones where the prediction holds none of the sample's own
//! reads (phasing spec §4.1).

use std::cell::RefCell;
use std::ops::Range;

use rayon::prelude::*;

use super::fit::SampleFit;
use super::model::{
    DrawReads, GenotypePairs, PathHaplotypes, WalkParameters, WalkResult, WalkSite, walk,
    walk_and_draw, walk_and_draw_paths,
};
use super::phase::{
    EXTRA_PATHS_PER_ROUND, LastBlock, MAX_PATHS, PairLayout, PassReadCounts, PathAgreement,
    SamplePhase, SiteReads, WrittenPhase, join_and_name_core_blocks, phase_bytes,
};
use super::random::{StreamPurpose, Uniforms, pick};
use super::records::{SampleRow, SiteRecord};
use super::templates::{
    ChosenTemplate, choose_haplotypes, choose_templates_where, compared_records_where,
};
use crate::calling::quality::score_best_genotype;
use crate::read_phase::fragments::{PackedRecordFragments, SampleReadAlleles};
use crate::read_phase::link::{Heterozygote, ReadAlleleList, score_read_lists};
use crate::vcf::encode::written_genotype_quality;

/// The chance a template's allele is not the one the copy carries (`ε`, §3.4) — the prototype's.
pub const MISMATCH: f64 = 0.01;

/// **The chance that a copy changing template lands on the background** (§3.3, §3.5): a last
/// resort, the other templates sharing the rest by the stretches each won
/// (`ChosenTemplate::landing_weight`). With the background one template among 17 alike, an F2 at
/// 1× copied it in place of its parents wherever an allele stood near 50% — at one read a site it
/// explains a heterozygote as well as the two parents do — and 30 of 100 of the heterozygous
/// offspring were called right; at this share, 51 of 100, with 1× natural cohorts gaining too
/// (`doc/devel/reports/implementations/refine_sources_2026-11-05.md`). Those figures were measured
/// with the other templates landed on alike, before landing followed stretches won; the share was
/// not re-tuned after (`local_sources_2026-11-05.md`).
pub const BACKGROUND_LANDING_SHARE: f64 = 1e-5;

/// **A sample's walk reads alleles drawn from its templates only where the sample is shallow**:
/// in a window where it has reads at fewer than this share of the walked sites (phasing spec §2.3).
/// 1× leaves about 37 sites in 100 without a read, 2× about 14, 3× about 5, so the line falls
/// below about 2×.
///
/// A drawn allele makes an unsure template plainly right or wrong at a site. For a sample with few
/// reads that is what lets its walk tell its templates apart: on a simulated F2 at 1× it took
/// heterozygous offspring right from 88 to 91 in 100, and in a 40-sample outbred cohort its 1×
/// samples' homozygous-reference genotypes from 64 to 73.5. For a sample whose own reads settle
/// most sites it is noise that overrides them: drawn for every sample, 10 inbred samples at 3× had
/// 320 genotypes wrong where they had reads against calling's 117, nearly all homozygous reference
/// called non-reference; under this rule, 123. Drawing only from templates that are themselves
/// sure (90% or 99% at the site) kept neither gain, because the gain comes from the unsure ones
/// (`doc/devel/reports/implementations/refine_drawn_alleles_2026-11-27.md`).
pub const DRAW_BELOW_READ_SHARE: f64 = 0.9;

/// **The least `GQ` a sample whose reads said nothing is written with a genotype at** (§4.2, owner
/// 2026-11-02 at 10; 9 since 2026-11-08): below it the sample stays `./.` with the pass's
/// posterior as `GP`. Set for cohorts of 100 samples and more, where the refinement is meant to run.
/// There the calls with `GQ` 9 were wrong 2 to 6 times in 100 (outbred, all at 2×: 46 of 1,019; an
/// F2 of 100 plants at 1×: 33 of 509) and 9 in 100 in a selfing population (4 of 44). 8 was
/// measured too and not taken, the conservative choice (owner, 2026-11-08): its calls were wrong 3
/// to 8 times in 100 in the outbred cohorts and the F2, but 31 in 100 in the selfing population
/// (15 of 49). Lowering from 10 to 8 cut the missing SNP genotypes of the shallowest samples by a
/// fifth to a third for 1.5% to 4% more SNP errors
/// (`doc/devel/reports/implementations/no_read_fill_gq_2026-11-08.md`). On the founder simulator at
/// 1× (30 samples) the calls below 10 were wrong 28 times in 100
/// (`neighbour_pass_phase4_2026-11-02.md`, decision 1).
pub const NO_READ_MIN_GENOTYPE_QUALITY: f32 = 9.0;

/// **When a sample's own evidence settles its genotype**, for [`FillCheck`]: the genotype's
/// posterior from its reads and the prior calling uses — the cohort's allele frequencies and the
/// sample's inbreeding — is at least this, `GQ` 30. The prior has to be in it: at 3× the reads alone
/// never tell a homozygote from a heterozygote with confidence (ten reads of one allele are needed
/// for a ratio of a thousand), and a check that needs them never runs on the shallow samples, the
/// ones that are filled.
pub const SETTLED_POSTERIOR: f64 = 0.999;

/// **The most probable a sample without reads may be copying the background template** — copying no
/// sampled haplotype (§3.3) — and still be written with a genotype (§4.2, owner 2026-11-02). Where
/// no other sample carries its haplotype the call is the cohort's allele frequency, not a copy. On
/// the founder simulator's inbred cohorts, the fills with the probability between 0.1 and 0.5 were
/// wrong 13 times in 165, against 1 to 2 in 100 for the fills kept; at 10 samples and 1×, the limit
/// keeps 101 of 294 fills with 2 wrong, from 47
/// (`doc/devel/reports/implementations/neighbour_pass_phase4_2026-11-02.md`).
pub const NO_READ_MAX_BACKGROUND_COPY: f64 = 0.1;

/// **`HET_MASS_MIN`**: the smallest heterozygous mass, given the path, at which a record's
/// orientation is drawn from the sample's reads (`neighbour_evidence_reads_in_draw.md` §2.2).
/// Measured against ¼ and ¾ on the dense outbred simulated cohorts, it gave the fewest wrong links
/// and the most heterozygotes phased at both 16 and 64 founders
/// (`doc/devel/reports/implementations/reads_in_draw_2026-11-04.md`).
pub const HET_MASS_MIN: f64 = 0.5;

/// **When a sample's reads settle its genotype at a record well enough that its own alleles may
/// come back to it** (phasing spec §2.3): every other genotype's likelihood is at most this share of
/// the best's. Where its reads do not settle it, a template copy that followed one of the sample's
/// own haplotypes in the round before is read without them ([`HaplotypeStore::template_into`]).
/// Where they do, an echo of them adds little, and the copy is read whole: removing the echo there
/// too phased about 2 in 100 fewer of the 22-sample F2's offspring heterozygotes, and was within a
/// run's noise elsewhere (`doc/devel/reports/implementations/echo_free_templates_2026-11-07.md`).
pub const ECHO_SETTLED_LIKELIHOOD: f64 = 0.01;

/// In [`HaplotypeStore`]'s followed templates: the copy followed no other sample — the background,
/// or no copy at all where the sample has no column or was not walked.
const FOLLOWED_NO_SAMPLE: u8 = u8::MAX;

/// **When a sample without reads at a record is written with a genotype** (§4.2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NoReadRule {
    /// The least `GQ` the pass's call must reach.
    pub min_genotype_quality: f32,
    /// The most probable the sample may be copying the background template at the record.
    /// `None` applies no such limit.
    pub max_background_copy: Option<f64>,
}

impl Default for NoReadRule {
    fn default() -> Self {
        Self {
            min_genotype_quality: NO_READ_MIN_GENOTYPE_QUALITY,
            max_background_copy: Some(NO_READ_MAX_BACKGROUND_COPY),
        }
    }
}

/// **One sample's fills, and how often a fill would be wrong, measured on its own data** — the
/// test of hiding genotypes the reads settled and asking the pass for them: the walk's prediction
/// without the sample's own reads at a record is what a no-read call there would be written with.
/// Without phasing every informative record serves, at no cost; with phasing only the records
/// hidden from the rounds do ([`HIDDEN_RECORDS_PER_SAMPLE_PER_WINDOW`] a window at most), because
/// elsewhere the sample's reads come back to it through the haplotypes it lent other samples
/// (phasing spec §4.1, §7).
///
/// `checked` counts those core records where the sample's own evidence settles its genotype
/// ([`SETTLED_POSTERIOR`]) and the [`NoReadRule`] would write the prediction as a call —
/// evidence on both sides, `GQ` at the floor, the background below its limit; `disagreed` those
/// where the prediction's genotype is not the reads'. `disagreed / checked` estimates the sample's
/// fill error rate where it had reads to spare — a best case, since a site no read reached can be
/// harder. `filled` counts its no-read calls written.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FillCheck {
    /// No-read calls written.
    pub filled: u32,
    /// Records where the check ran.
    pub checked: u32,
    /// Of those, where the neighbours' prediction was not the settled genotype.
    pub disagreed: u32,
}

impl FillCheck {
    /// **The least the sample's fill error rate plausibly is**: the mean of the rate's
    /// Beta(`disagreed + 1`, `checked − disagreed + 1`) posterior, from a flat prior, less two of
    /// its standard deviations. Above a limit, the excess is not the chance of a few checked sites:
    /// one wrong in 30 is a share of 3.3% and a bound of 0.
    #[must_use]
    pub fn wrong_share_at_least(&self) -> f64 {
        let checked = f64::from(self.checked);
        let mean = (f64::from(self.disagreed) + 1.0) / (checked + 2.0);
        mean - 2.0 * (mean * (1.0 - mean) / (checked + 3.0)).sqrt()
    }
}

impl std::ops::AddAssign for FillCheck {
    fn add_assign(&mut self, other: Self) {
        self.filled += other.filled;
        self.checked += other.checked;
        self.disagreed += other.disagreed;
    }
}

/// **The pass's result over one window's core**: each record's, and each sample's fill check.
#[derive(Clone, Debug, PartialEq)]
pub struct WindowRefinement {
    /// One per core record, in order.
    pub records: Vec<RefinedRecord>,
    /// One per sample, over the core; zero for a sample not re-called in the window.
    pub checks: Vec<FillCheck>,
    /// One per sample: what reads did to its phase in the window (read phase spec §2.7, §2.8).
    pub read_counts: Vec<PassReadCounts>,
}

/// **What the pass did to one sample at one record.**
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Not re-called: the sample is absent at the record, the record is no site, or the sample has
    /// no informative record in the window. Its column is written as it came.
    Unchanged,
    /// Re-called: written with the argmax of the new posterior.
    Called,
    /// Re-called without reads, and without evidence of its own nearby, below
    /// [`NO_READ_MIN_GENOTYPE_QUALITY`] or above [`NO_READ_MAX_BACKGROUND_COPY`] (§4.2): written
    /// `./.`, the new posterior as its `GP`.
    Withheld,
}

/// **The pass's result at one core record**, every sample.
///
/// **Held in single precision** (pass spec §6): a window holds one for every core record until its
/// lines are rewritten, every sample's numbers in each. A posterior's entries other than the best
/// are small and keep seven significant digits as `f32`; the best is read back as one less the
/// others ([`RefinedRecord::posterior_into`]), so a `GQ` near the cap loses nothing to the rounding
/// of a number near one.
#[derive(Clone, Debug, PartialEq)]
pub struct RefinedRecord {
    /// What happened to each sample.
    pub outcomes: Vec<Outcome>,
    /// Each sample's new genotype posterior, `genotype_count` numbers a sample in the genotype
    /// table's order; meaningful only where the outcome is not [`Outcome::Unchanged`]. Read a
    /// sample's with [`RefinedRecord::posterior_into`].
    pub posteriors: Vec<f32>,
    /// Each sample's probability of copying the background template here — of having no sampled
    /// haplotype to copy (§3.3); meaningful only where the outcome is not [`Outcome::Unchanged`].
    pub background_copy: Vec<f32>,
    /// Each sample's phase set where it is written phased, [`NOT_PHASED`] elsewhere.
    phase_sets: Vec<u64>,
    /// Each sample's alleles on copy 0 and copy 1 where it is written phased.
    phased_alleles: Vec<[u16; 2]>,
}

/// In [`RefinedRecord`]'s phase sets: the sample is not written phased. A phase set is the 1-based
/// position of its block's first record, so never 0.
const NOT_PHASED: u64 = 0;

impl RefinedRecord {
    /// Every sample [`Outcome::Unchanged`], unphased, at a record of `genotypes` genotypes.
    #[must_use]
    pub fn unchanged(samples: usize, genotypes: usize) -> Self {
        Self {
            outcomes: vec![Outcome::Unchanged; samples],
            posteriors: vec![0.0; samples * genotypes],
            background_copy: vec![0.0; samples],
            phase_sets: vec![NOT_PHASED; samples],
            phased_alleles: vec![[0; 2]; samples],
        }
    }

    /// `sample`'s phase where it is written phased (phase output spec §2.2), `None` elsewhere.
    #[must_use]
    pub fn phase(&self, sample: usize) -> Option<WrittenPhase> {
        let phase_set = self.phase_sets[sample];
        (phase_set != NOT_PHASED).then(|| {
            let [copy_0, copy_1] = self.phased_alleles[sample];
            WrittenPhase {
                copy_0_allele: usize::from(copy_0),
                copy_1_allele: usize::from(copy_1),
                phase_set,
            }
        })
    }

    /// Sets `sample`'s phase.
    ///
    /// # Panics
    ///
    /// If the phase's set is 0, which no 1-based position is, or an allele does not fit a `u16`,
    /// as no record's alleles do ([`crate::read_phase::fragments::ReadAllele`] holds them so too).
    pub fn set_phase(&mut self, sample: usize, phase: Option<WrittenPhase>) {
        match phase {
            None => self.phase_sets[sample] = NOT_PHASED,
            Some(phase) => {
                assert_ne!(
                    phase.phase_set, NOT_PHASED,
                    "a phase set is a 1-based position"
                );
                let allele = |allele: usize| {
                    u16::try_from(allele).expect("a record's alleles are numbered within a u16")
                };
                self.phase_sets[sample] = phase.phase_set;
                self.phased_alleles[sample] =
                    [allele(phase.copy_0_allele), allele(phase.copy_1_allele)];
            }
        }
    }

    /// `sample`'s posterior, `genotypes` numbers, into `out` in double precision
    /// ([`posterior_from_single`]).
    pub fn posterior_into(&self, sample: usize, genotypes: usize, out: &mut Vec<f64>) {
        posterior_from_single(
            &self.posteriors[sample * genotypes..(sample + 1) * genotypes],
            out,
        );
    }
}

/// **A posterior held in single precision, read back in double** into `out`: the entries as they
/// are, except the largest, which is one less the others. The others are small and `f32` keeps
/// seven significant digits of them, so `1 − p` of the best — what its `GQ` is — keeps them too,
/// where `f32` would round a best of `1 − 10⁻⁹` to one; and the entries total one, as the callers
/// of [`score_best_genotype`] require. Ties go to the first, as `score_best_genotype`'s do.
pub fn posterior_from_single(single: &[f32], out: &mut Vec<f64>) {
    out.clear();
    out.extend(single.iter().map(|&value| f64::from(value)));
    best_as_one_less_the_others(out);
}

/// Sets a distribution's largest entry, the first among equals, to one less the others.
fn best_as_one_less_the_others(distribution: &mut [f64]) {
    let best = argmax(distribution);
    let others: f64 = distribution
        .iter()
        .enumerate()
        .filter(|&(index, _)| index != best)
        .map(|(_, &value)| value)
        .sum();
    if let Some(value) = distribution.get_mut(best) {
        *value = (1.0 - others).max(0.0);
    }
}

/// One sample's posteriors at the core's sites.
struct SampleSolution {
    /// Each solved site: its record index, the outcome, where the posterior starts in
    /// `posteriors`, and the probability of copying the background there.
    sites: Vec<SolvedSite>,
    /// The phase written at each of `sites`.
    phases: Vec<Option<WrittenPhase>>,
    posteriors: Vec<f32>,
    check: FillCheck,
    read_counts: PassReadCounts,
}

/// One row of a [`SampleSolution`].
#[derive(Clone, Copy)]
struct SolvedSite {
    record: usize,
    outcome: Outcome,
    posterior_start: usize,
    background: f32,
}

/// **How a window is solved: in one round, or in phasing's rounds** (phasing spec §2.1, §5). One
/// round is the pass without phasing. With phasing the genotypes are averaged over rounds 2 to the
/// last, the window's draws are keyed by `window_key`, and each averaged round draws
/// `extra_paths` more paths for the phase's link test, a link kept where `path_agreement` of all
/// paths agree (phase output spec §2.3).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Phasing {
    rounds: usize,
    /// The first rounds, whose results are not averaged: the haplotypes are still settling.
    burn_in: usize,
    window_key: u64,
    extra_paths: usize,
    path_agreement: PathAgreement,
    reads_in_draw: bool,
}

/// **How many paths a run's window draws**, at [`PHASING_ROUNDS`] after [`BURN_IN_ROUNDS`]: what the
/// window budget counts each allele pair's packed bits at.
pub(super) const PHASED_PATHS: usize =
    (PHASING_ROUNDS - BURN_IN_ROUNDS) * (1 + EXTRA_PATHS_PER_ROUND);

// The default rounds' paths fit the link test's masks.
const _: () = assert!(BURN_IN_ROUNDS >= 1 && BURN_IN_ROUNDS < PHASING_ROUNDS);
const _: () = assert!(PHASED_PATHS <= MAX_PATHS);

impl Phasing {
    /// No phasing: one round, the pass as it was before phasing.
    #[must_use]
    pub fn none() -> Self {
        Self {
            rounds: 1,
            burn_in: 0,
            window_key: 0,
            extra_paths: 0,
            path_agreement: PathAgreement::ALL,
            reads_in_draw: true,
        }
    }

    /// The phased pass's [`PHASING_ROUNDS`], the first [`BURN_IN_ROUNDS`] not averaged, for the
    /// window whose draws `window_key` keys ([`window_key`]).
    #[must_use]
    pub fn rounds_for(window_key: u64) -> Self {
        Self::with_burn_in(PHASING_ROUNDS, BURN_IN_ROUNDS, window_key)
    }

    /// `rounds` rounds keyed by `window_key`, **only the first not averaged** (the burn-in of
    /// [`Self::with_burn_in`] at 1, not the phased pass's [`BURN_IN_ROUNDS`]), each averaged round
    /// drawing [`EXTRA_PATHS_PER_ROUND`] extra paths, a link kept where all paths agree; one round
    /// is [`Phasing::none`].
    ///
    /// # Panics
    ///
    /// If `rounds` is 0, or its averaged rounds would draw more paths than the link test holds
    /// ([`MAX_PATHS`]: 8 rounds at most with one round of burn-in and 8 extra paths a round).
    #[cfg(test)]
    #[must_use]
    pub fn new(rounds: usize, window_key: u64) -> Self {
        Self::with_burn_in(rounds, 1, window_key)
    }

    /// `rounds` rounds keyed by `window_key`, the first `burn_in` of them not averaged: rounds
    /// `burn_in + 1` to `rounds` give the written genotypes and the phase. One round is
    /// [`Phasing::none`].
    ///
    /// # Panics
    ///
    /// If `rounds` is 0, `burn_in` leaves no round averaged, or the averaged rounds would draw
    /// more paths than the link test holds ([`MAX_PATHS`]).
    #[must_use]
    pub fn with_burn_in(rounds: usize, burn_in: usize, window_key: u64) -> Self {
        assert!(rounds > 0, "a window is solved in at least one round");
        if rounds == 1 {
            return Self {
                window_key,
                ..Self::none()
            };
        }
        assert!(
            (1..rounds).contains(&burn_in),
            "{rounds} rounds with {burn_in} not averaged leave none to average"
        );
        let paths = (rounds - burn_in) * (1 + EXTRA_PATHS_PER_ROUND);
        assert!(
            paths <= MAX_PATHS,
            "{rounds} rounds, {burn_in} not averaged, draw {paths} paths; the phase's link test holds {MAX_PATHS}"
        );
        Self {
            rounds,
            burn_in,
            window_key,
            extra_paths: EXTRA_PATHS_PER_ROUND,
            path_agreement: PathAgreement::ALL,
            reads_in_draw: true,
        }
    }

    /// The same, each sample's fragments orienting its drawn haplotypes or not
    /// (`neighbour_evidence_reads_in_draw.md`; on unless a test needs the link test's reads alone).
    #[must_use]
    pub(crate) fn with_reads_in_draw(self, reads_in_draw: bool) -> Self {
        Self {
            reads_in_draw,
            ..self
        }
    }

    /// The same, a link kept where `agreement` of the paths agree (`--phase-min-path-agreement`).
    #[must_use]
    pub fn with_path_agreement(self, agreement: PathAgreement) -> Self {
        Self {
            path_agreement: agreement,
            ..self
        }
    }

    /// How many paths the window's averaged rounds draw: each round's own and its extra ones.
    fn paths(self) -> usize {
        (self.rounds - self.burn_in) * (1 + self.extra_paths)
    }

    fn is_on(self) -> bool {
        self.rounds > 1
    }

    /// Whether the haplotype draw uses a window's reads: phasing on, the switch on, and the window
    /// has `fragments`.
    fn draws_with_reads(self, fragments: &[PackedRecordFragments]) -> bool {
        self.is_on() && self.reads_in_draw && !fragments.is_empty()
    }

    /// Whether `round`'s results enter the written mean: round 1 alone without phasing, the rounds
    /// after the burn-in with it — round 1 is the pass without phasing.
    fn averages(self, round: usize) -> bool {
        !self.is_on() || round > self.burn_in
    }

    /// How many rounds the written mean is over.
    fn averaged_rounds(self) -> f64 {
        if self.is_on() {
            (self.rounds - self.burn_in) as f64
        } else {
            1.0
        }
    }
}

/// **The key of a window's draws** (phasing spec §5): its contig and the position of its first
/// core site. It depends on the window alone — not on which other contigs or regions the run
/// called — so a region's genotypes are the same whether it is called alone or with others.
#[must_use]
pub fn window_key(contig: u32, position: u64) -> u64 {
    (u64::from(contig) << 40) ^ position
}

/// **The rounds a phased window is solved in** (phasing spec §2.2), the first [`BURN_IN_ROUNDS`] of
/// them not averaged. Five rounds averaged from the second left the haplotypes the samples copy
/// from still settling at 1× and 2×: on the 100-sample cohorts of
/// `doc/devel/ng/research/neighbour_evidence/interaction/imputation_gap.md`, nine rounds averaged
/// from the sixth cut the wrong SNP genotypes of an outbred cohort at 2× from 6,493 to 4,467 and of
/// an F2 at 1× from 1,007 to 569 (32 templates both); inbred lines at 2× stayed at 226 to 228. Seven
/// rounds averaged from the fourth gave 5,096 and 670; ten averaged from the sixth, 4,162 and 546
/// for 45 paths rather than 36. The walks take nine rounds' time, not five.
pub const PHASING_ROUNDS: usize = 9;

/// **The first rounds of a phased window whose results are not averaged** (a burn-in): each round
/// copies the haplotypes the round before drew, and the first draws, from the samples' `GP` alone,
/// are poor templates at low depth. Four rounds are averaged, the same paths as before, so the
/// phase's link test and its memory are unchanged.
pub const BURN_IN_ROUNDS: usize = 5;

/// **How many core records of each sample are hidden from the rounds in each window, at most**, for
/// the fill check (phasing spec §4.1): a run of one window must be able to reach the check's 30
/// sites.
pub const HIDDEN_RECORDS_PER_SAMPLE_PER_WINDOW: usize = 50;

/// **The largest share of a sample's informative core records hidden**, so a short window does not
/// lose much of a sample's evidence to the check. Set at the first build with the 50 above; on the
/// 2-Mb simulated cohorts it moved wrong genotypes within the seed spread (phasing spec §4.1).
pub const MAX_HIDDEN_SHARE: f64 = 0.05;

/// **The share of a sample's core records with fragments whose reads are held out of the haplotype
/// draw**, so the read check scores links the draw never shaped with the same reads (reads-in-draw
/// spec §2.6). Set at 1 in 20 like [`MAX_HIDDEN_SHARE`], before measurement.
pub const READ_CHECK_SHARE: f64 = 0.05;

/// **Solves one window**: `records` is the whole window, `core` the indices of the records it
/// writes, `contig_length` the contig's length if the header gives it (for §4.2's rule at the
/// contig's end), `fits` one per sample, updated while the samples are still fitting, `no_read`
/// when a sample without reads is written with a genotype. One round: the pass without phasing,
/// which the run no longer uses — it phases ([`refine_window_in_rounds`]); this is the reference
/// round 1 is checked against. Returns one [`RefinedRecord`] per core record, in order, and each
/// sample's [`FillCheck`] over the core.
///
/// # Panics
///
/// If `fits` does not hold one entry per sample, or the records' positions descend.
#[cfg(test)]
#[must_use]
pub fn refine_window(
    records: &[SiteRecord],
    core: Range<usize>,
    contig_length: Option<u64>,
    fits: &mut [SampleFit],
    max_templates: usize,
    no_read: NoReadRule,
) -> WindowRefinement {
    refine_window_in_rounds(
        records,
        core,
        contig_length,
        fits,
        max_templates,
        no_read,
        Phasing::none(),
    )
}

/// **The bytes a written phase is counted at** in a [`RefinedRecord`]: its phase set and its two
/// alleles.
///
/// **The accounting's sizes are written out, not read from `size_of`**, wherever the compiler
/// chooses the layout (enums, options, tuples): the budget places the windows, the windows shape
/// the output, and a compiler that packed a tuple differently must not move a genotype.
const WRITTEN_PHASE_BYTES: usize = 8 + 2 * 2;

/// **The bytes an [`Outcome`] is counted at.**
const OUTCOME_BYTES: usize = 1;

/// **The bytes the solve holds for one sample at every record of a window**, at a record of
/// `alleles` alleles, over the window's rounds (pass spec §6): the rounds' haplotype store
/// ([`round_store_bytes`]) and its phase. Counted at every record, whether a walk uses it or not.
#[must_use]
pub fn held_solve_bytes(alleles: usize) -> u64 {
    round_store_bytes(alleles) + phase_bytes(alleles) as u64
}

/// **The bytes the rounds' haplotype store holds for one sample at a record** of `alleles`
/// alleles: its two haplotypes in the round read and the round written, and the templates they
/// followed. Part of [`held_solve_bytes`]; let go once the rounds end, before the core's results
/// are made ([`written_result_bytes`]), so a window holds the one or the other, never both.
#[must_use]
pub fn round_store_bytes(alleles: usize) -> u64 {
    let stored = 2 * (alleles - 1) * std::mem::size_of::<f32>();
    let followed = std::mem::size_of::<[u8; 2]>();
    (2 * (stored + followed)) as u64
}

/// **What one record adds to a window's two running totals** (pass spec §6), `samples` samples of
/// it: what it holds while the window spans it, its own arrays and every sample's solve, then what
/// its core adds. The line's text and the read alleles are the caller's to add: the stage holds
/// them, the neighbour pass probe does not.
#[must_use]
pub fn record_window_bytes(record: &SiteRecord) -> (u64, u64) {
    let samples = record.sample_count() as u64;
    (
        record.heap_bytes() as u64 + samples * held_solve_bytes(record.allele_count),
        samples * core_solve_bytes(record.allele_count)
            + solution_chunk_bytes(record.sample_count(), record.allele_count),
    )
}

/// **The bytes the solve holds for one sample at a record of a window's core** besides
/// [`held_solve_bytes`]: the sums over its averaged rounds, and the record's result, its
/// [`RefinedRecord`] (pass spec §6). Each sample's own result, made from its sums before it is
/// copied into the records, is counted apart, once for the samples made together
/// ([`solution_chunk_bytes`]). The sums are one distribution's and the background's share, as a
/// phased window keeps them ([`KeptSums::OneDistribution`]); a window solved without phasing,
/// which only the tests and the research probes solve, keeps a second distribution beyond this.
#[must_use]
pub fn core_solve_bytes(alleles: usize) -> u64 {
    let genotypes = alleles * (alleles + 1) / 2;
    let sums = (genotypes + 1) * std::mem::size_of::<f32>();
    sums as u64 + written_result_bytes(alleles)
}

/// **The bytes one sample's written result takes at a core record** of `alleles` alleles, in its
/// [`RefinedRecord`]: its posterior, outcome, background share and phase. Part of
/// [`core_solve_bytes`]; made only once the rounds' store is let go ([`round_store_bytes`]).
#[must_use]
pub fn written_result_bytes(alleles: usize) -> u64 {
    let genotypes = alleles * (alleles + 1) / 2;
    (genotypes * std::mem::size_of::<f32>()
        + OUTCOME_BYTES
        + std::mem::size_of::<f32>()
        + WRITTEN_PHASE_BYTES) as u64
}

/// **How many samples' results are made before they are copied into the window's records** (pass
/// spec §6): each sample's state is let go as its result is made, and each result as it is copied,
/// so the window never holds every sample's state, its result and the records' all at once. A
/// fixed number rather than one per thread, so what is held does not depend on the thread count;
/// large enough that a chunk keeps 96 threads busy.
const SOLUTIONS_AT_ONCE: usize = 256;

/// **The bytes a [`SolvedSite`] is counted at**: a record index and a posterior's start (8 bytes
/// each), the background share (4) and the outcome (1), padded to 24.
const SOLVED_SITE_BYTES: usize = 24;

/// **The bytes a [`SampleSolution`]'s phase at one site is counted at**: an `Option<WrittenPhase>`,
/// two alleles and a phase set of 8 bytes each and the option's tag, padded to 32.
const SOLVED_PHASE_BYTES: usize = 32;

/// **The bytes one sample's [`SampleSolution`] holds at a core record** of `alleles` alleles: the
/// solved site, its phase and its posterior. Its vectors are made at the length they are filled
/// to (`final_solution`), so this is what they hold.
#[must_use]
pub fn solution_bytes(alleles: usize) -> u64 {
    let genotypes = alleles * (alleles + 1) / 2;
    (SOLVED_SITE_BYTES + SOLVED_PHASE_BYTES + genotypes * std::mem::size_of::<f32>()) as u64
}

/// **What the results of one core record add beyond what a window is already counted at**, with
/// `samples` samples (code review 2026-11-25, M2). The results are made [`SOLUTIONS_AT_ONCE`]
/// samples at a time, each sample's [`SampleSolution`] held until the chunk is copied into the
/// records; as each is made, that sample's state is let go, which the count charges at its sums
/// ([`core_solve_bytes`]) and its phase ([`held_solve_bytes`]) at this record. So a chunk holds
/// at most its samples' solutions less what their states were counted at, and only where a
/// solution is the larger — at two or three alleles. It is counted with the written results
/// ([`written_result_bytes`]), which the rounds' store is never held beside.
#[must_use]
pub fn solution_chunk_bytes(samples: usize, alleles: usize) -> u64 {
    let genotypes = alleles * (alleles + 1) / 2;
    let state_let_go = ((genotypes + 1) * std::mem::size_of::<f32>() + phase_bytes(alleles)) as u64;
    samples.min(SOLUTIONS_AT_ONCE) as u64 * solution_bytes(alleles).saturating_sub(state_let_go)
}

/// **Where a window's records sit in its walks.** Three index spaces meet here, and every
/// conversion goes through this type: a *record index* into the window's records, a *site* — a
/// walked record's position among the walked ones — and a *core site*, a site in the core.
struct WindowLayout {
    /// The record index of each site, ascending.
    record_of_site: Vec<usize>,
    /// Each record's site, or `None` for a record no walk uses.
    site_of_record: Vec<Option<usize>>,
    /// The core's sites, ascending.
    core_sites: Vec<usize>,
    /// Where each core site's sums start in [`SampleRounds::sums`], one past the last at the end:
    /// a site of `G` genotypes holds `D·G + 1` numbers, `D` the distributions `kept_sums` keeps.
    core_sums: Vec<usize>,
    kept_sums: KeptSums,
}

/// **Which genotype distributions a core site's sums keep for each sample** over the averaged
/// rounds, besides the background's share. The prediction — what the neighbours alone say — is
/// read only where a record is checked against the sample's own reads (§4.3), and the posterior
/// only where it is not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum KeptSums {
    /// The posterior's and the prediction's: without phasing, where every informative record is
    /// checked and written.
    Both,
    /// One: the prediction's at the records hidden from the sample, the only ones checked with
    /// phasing, whose posterior is made from the prediction; the posterior's elsewhere. With
    /// phasing, which every run uses: the prediction's sums at every core record were about a
    /// sixteenth of a 2,000-sample window at the 500-kb floor (memory review 2026-11-24).
    OneDistribution,
}

impl KeptSums {
    /// For a window solved with `phasing`.
    fn for_phasing(phasing: Phasing) -> Self {
        if phasing.is_on() {
            Self::OneDistribution
        } else {
            Self::Both
        }
    }

    /// How many distributions a core site's sums hold.
    fn distributions(self) -> usize {
        match self {
            Self::Both => 2,
            Self::OneDistribution => 1,
        }
    }
}

impl WindowLayout {
    /// The layout of a window whose walks read every site `walked` admits (every site, if `None`;
    /// pass spec §6, thinned margins), and whose core sites keep the sums `kept_sums` says.
    fn new(
        records: &[SiteRecord],
        core: &Range<usize>,
        walked: Option<&[bool]>,
        kept_sums: KeptSums,
    ) -> Self {
        let record_of_site: Vec<usize> = (0..records.len())
            .filter(|&index| records[index].is_site() && walked.is_none_or(|walked| walked[index]))
            .collect();
        let mut site_of_record = vec![None; records.len()];
        for (site, &index) in record_of_site.iter().enumerate() {
            site_of_record[index] = Some(site);
        }
        let core_sites: Vec<usize> = (0..record_of_site.len())
            .filter(|&site| core.contains(&record_of_site[site]))
            .collect();
        let mut core_sums = Vec::with_capacity(core_sites.len() + 1);
        core_sums.push(0);
        for &site in &core_sites {
            let last = core_sums.last().copied().unwrap_or(0);
            core_sums.push(
                last + kept_sums.distributions() * records[record_of_site[site]].genotype_count()
                    + 1,
            );
        }
        Self {
            record_of_site,
            site_of_record,
            core_sites,
            core_sums,
            kept_sums,
        }
    }

    fn sites(&self) -> usize {
        self.record_of_site.len()
    }

    /// The site of a record a walk uses.
    fn site(&self, record: usize) -> usize {
        // PANIC-FREE: callers pass only records `templates::compared_records` returned, which are
        // sites, or records of `record_of_site`.
        self.site_of_record[record].expect("a record read as a site is one")
    }
}

/// **The two buffers [`HaplotypeStore::template_into`] works in** where a copy echoes its reader:
/// the other sample's likelihoods laid out `A × A`, and the other copy's haplotype. Held by a
/// sample's round so the buffers are allocated once a round rather than once a copy read.
#[derive(Default)]
struct EchoScratch {
    by_alleles: Vec<f64>,
    kept: Vec<f64>,
}

/// **Every sample's two haplotypes at every site of a window** (phasing spec §5), double-buffered:
/// a round reads [`HaplotypeStore::current`] and each sample writes its own row of `next`, which
/// replaces `current` at the round's end. A row holds, site by site, copy 0's probabilities of the
/// first `A − 1` alleles then copy 1's, as `f32` — the last allele's is one less the rest, read
/// back as at least 0 — so a biallelic site costs 8 bytes a sample a buffer. At a sample's absent
/// rows it holds `1/A`.
struct HaplotypeStore {
    /// Where each site's two haplotypes start in a row; one past the last at the end.
    offsets: Vec<usize>,
    current: Vec<Vec<f32>>,
    next: Vec<Vec<f32>>,
    /// Per sample and site, the template each copy followed on the path that made the haplotypes,
    /// as an index into the sample's `sources`, or [`FOLLOWED_NO_SAMPLE`]; the round being read and
    /// the round being written, as for the haplotypes. Two bytes a sample-site a buffer.
    followed: Vec<Vec<[u8; 2]>>,
    followed_next: Vec<Vec<[u8; 2]>>,
    /// Per sample, the sample each of its templates came from in the round that made its
    /// haplotypes; empty for a sample not walked.
    sources: Vec<Vec<u32>>,
    sources_next: Vec<Vec<u32>>,
}

impl HaplotypeStore {
    /// Every sample's `GP` allele shares as both its haplotypes (phasing spec §2.1).
    fn new(records: &[SiteRecord], layout: &WindowLayout, samples: usize) -> Self {
        let mut offsets = Vec::with_capacity(layout.sites() + 1);
        offsets.push(0);
        for &index in &layout.record_of_site {
            let last = offsets.last().copied().unwrap_or(0);
            offsets.push(last + 2 * (records[index].allele_count - 1));
        }
        let rows: Vec<Vec<f32>> = (0..samples)
            .map(|sample| {
                let mut row = Vec::with_capacity(offsets[layout.sites()]);
                for &index in &layout.record_of_site {
                    let alleles = records[index].allele_count;
                    let start = row.len();
                    row.extend(
                        records[index]
                            .template_shares(sample)
                            .take(alleles - 1)
                            .map(|share| share as f32),
                    );
                    row.extend_from_within(start..);
                }
                row
            })
            .collect();
        let followed = vec![vec![[FOLLOWED_NO_SAMPLE; 2]; layout.sites()]; samples];
        Self {
            offsets,
            next: rows.clone(),
            current: rows,
            followed_next: followed.clone(),
            followed,
            sources: vec![Vec::new(); samples],
            sources_next: vec![Vec::new(); samples],
        }
    }

    /// Appends copy `copy` of `sample`'s haplotype at `site`, from the round being read, to `out`:
    /// `A` allele probabilities.
    fn haplotype_into(&self, sample: usize, copy: usize, site: usize, out: &mut Vec<f64>) {
        let stored = (self.offsets[site + 1] - self.offsets[site]) / 2;
        let start = self.offsets[site] + copy * stored;
        let mut rest = 1.0;
        for &probability in &self.current[sample][start..start + stored] {
            let probability = f64::from(probability);
            rest -= probability;
            out.push(probability);
        }
        // f32 rounding can take the stored ones a hair past one.
        out.push(rest.max(0.0));
    }

    /// **What `reader` copies of copy `copy` of `other`'s haplotype at `site`** (phasing spec §2.3),
    /// appended to `out`: the haplotype, except where that copy followed one of `reader`'s own
    /// haplotypes and `reader`'s reads do not settle its genotype there ([`ECHO_SETTLED_LIKELIHOOD`]).
    /// There the copy is read with the followed template replaced
    /// by the cohort's frequencies `p`: `p(a) · Σ_b h(b) · L({a, b})`, normalised, `h` the other
    /// copy and `L` `other`'s likelihood — or `p(a) · L({a, a})` where both copies followed
    /// `reader`. `L` is flat at `other`'s hidden records. So the reader's own reads do not come back
    /// to it as a relative's, while `other`'s reads still count. `other`'s reads enter `h` too:
    /// recomputing the copy with its template replaced, which needs a second stored haplotype, gave
    /// the same genotypes within a run's noise.
    #[allow(clippy::too_many_arguments)] // whose copy, for whom, and what decides the echo
    fn template_into(
        &self,
        reader: usize,
        other: usize,
        copy: usize,
        site: usize,
        record: &SiteRecord,
        hidden: &[Vec<usize>],
        record_index: usize,
        genotype_pairs: &GenotypePairs,
        scratch: &mut EchoScratch,
        out: &mut Vec<f64>,
    ) {
        let followed = self.followed[other][site].map(|template| {
            self.sources[other]
                .get(usize::from(template))
                .map(|&source| source as usize)
        });
        let echoes = followed[copy] == Some(reader) && !reads_settle(record, reader);
        if !echoes {
            self.haplotype_into(other, copy, site, out);
            return;
        }
        let alleles = record.allele_count;
        // PANIC-FREE: the window's allele counts are asked for before the rounds.
        let pairs = genotype_pairs
            .known(alleles)
            .expect("every allele count of the window is known");
        let other_hidden = is_hidden(hidden, other, record_index);
        let EchoScratch { by_alleles, kept } = scratch;
        by_alleles.clear();
        by_alleles.resize(alleles * alleles, 1.0);
        if !other_hidden {
            for (&(a, b), likelihood) in pairs.iter().zip(record.likelihoods(other)) {
                by_alleles[a * alleles + b] = likelihood;
                by_alleles[b * alleles + a] = likelihood;
            }
        }
        let start = out.len();
        if followed[1 - copy] == Some(reader) {
            out.extend(
                record
                    .background_shares()
                    .enumerate()
                    .map(|(a, share)| share * by_alleles[a * alleles + a]),
            );
        } else {
            self.haplotype_into(other, 1 - copy, site, out);
            kept.clear();
            kept.extend(out.drain(start..));
            out.extend(record.background_shares().enumerate().map(|(a, share)| {
                share
                    * kept
                        .iter()
                        .enumerate()
                        .map(|(b, &h)| h * by_alleles[a * alleles + b])
                        .sum::<f64>()
            }));
        }
        let total: f64 = out[start..].iter().sum();
        for value in &mut out[start..] {
            *value = if total > 0.0 {
                *value / total
            } else {
                1.0 / alleles as f64
            };
        }
    }

    /// Writes one sample's drawn haplotypes into its row of the round being written; `absent(site)`
    /// says where the sample has no column, which keeps `1/A`.
    fn write(
        offsets: &[usize],
        row: &mut [f32],
        haplotypes: &PathHaplotypes,
        absent: impl Fn(usize) -> bool,
    ) {
        assert_eq!(haplotypes.len() + 1, offsets.len(), "one drawn pair a site");
        for (site, [first, second]) in haplotypes.iter().enumerate() {
            let stored = first.len() - 1;
            let slot = &mut row[offsets[site]..offsets[site + 1]];
            if absent(site) {
                slot.fill(1.0 / first.len() as f32);
            } else {
                for (out, &probability) in slot[..stored].iter_mut().zip(first) {
                    *out = probability as f32;
                }
                for (out, &probability) in slot[stored..].iter_mut().zip(second) {
                    *out = probability as f32;
                }
            }
        }
    }

    /// The round's end: the rows written become the rows read.
    fn finish_round(&mut self) {
        std::mem::swap(&mut self.current, &mut self.next);
        std::mem::swap(&mut self.followed, &mut self.followed_next);
        std::mem::swap(&mut self.sources, &mut self.sources_next);
    }
}

/// Whether `sample`'s reads at `record` settle its genotype ([`ECHO_SETTLED_LIKELIHOOD`]): every
/// genotype but the most likely is at most that share of it. A record without reads does not
/// settle it. A record hidden from the sample is judged by its reads all the same: judged as
/// unsettled, a 30× parent's hidden records read their offspring's copies without its reads, its
/// haplotypes there went soft, and the 22-sample F2 lost 2 in 100 of its heterozygotes phased.
fn reads_settle(record: &SiteRecord, sample: usize) -> bool {
    if record.row(sample) != SampleRow::Informative {
        return false;
    }
    let (mut best, mut second) = (0.0_f64, 0.0_f64);
    for likelihood in record.likelihoods(sample) {
        if likelihood > best {
            second = best;
            best = likelihood;
        } else if likelihood > second {
            second = likelihood;
        }
    }
    second <= ECHO_SETTLED_LIKELIHOOD * best
}

/// Whether `record` is hidden from `sample` (phasing spec §4.1); `hidden` holds every sample's
/// hidden records, ascending.
fn is_hidden(hidden: &[Vec<usize>], sample: usize, record: usize) -> bool {
    hidden[sample].binary_search(&record).is_ok()
}

/// One sample's state across a window's rounds.
struct SampleRounds {
    /// Round 1's template samples; `None` when the sample has no informative record in the window,
    /// so it is not walked and carries its `GP` shares as both haplotypes (phasing spec §2.3).
    templates: Option<Vec<ChosenTemplate<usize>>>,
    /// The record indices its templates are chosen over.
    compared: Vec<usize>,
    /// Its previous round's posterior at each compared record, in `compared`'s order.
    previous_posteriors: Vec<Vec<f64>>,
    /// Record indices hidden from the rounds for the fill check, ascending; empty without phasing.
    hidden: Vec<usize>,
    /// Record indices whose reads are held out of the haplotype draw for the read check, ascending;
    /// empty unless the draw uses reads (reads-in-draw spec §2.6).
    read_check: Vec<usize>,
    /// How many of the window's sites it is informative at. Their positions, which §4.2's
    /// evidence-nearby rule reads, are listed only when its result is made
    /// ([`informative_positions`]): held for every sample over the rounds they were eight bytes a
    /// sample a record (pass spec §6).
    informative_sites: usize,
    /// The parameters round 1 fitted or read.
    parameters: Option<WalkParameters>,
    /// The sums over the averaged rounds, core site after core site in one array, each site's
    /// genotype distributions as [`WindowLayout::kept_sums`] says — the posterior, then the
    /// prediction, where both are kept — then its chance of copying the background, at
    /// [`WindowLayout::core_sums`]; empty until the first averaged round. One flat array rather
    /// than two vectors a site: held for every sample over a window's rounds, the vectors' own
    /// headers and allocations were twice the numbers they held (pass spec §6). In single
    /// precision, read back as [`posterior_from_single`] reads a posterior.
    sums: Vec<f32>,
    /// The phase across the averaged rounds; `None` without phasing or for a sample not walked.
    phase: Option<SamplePhase>,
}

/// **Solves one window in `phasing`'s rounds** (phasing spec §2.1). Round 1 is the pass without
/// phasing; from round 2 each sample's templates are other samples' haplotypes from the round before
/// (`choose_haplotypes`), every sample walks and draws a path, and its two haplotypes are
/// re-estimated along it; all samples' haplotypes are replaced together at the end of a round. The
/// result is the mean of rounds 2 to the last (round 1's alone without phasing), to which the no-read
/// rules and the fill check are applied once. With phasing, up to
/// [`HIDDEN_RECORDS_PER_SAMPLE_PER_WINDOW`] core records of each sample where its reads are
/// informative are hidden from every round, and the fill check runs at them only (§4.1).
///
/// # Panics
///
/// If `fits` does not hold one entry per sample, or the records' positions descend.
#[cfg(test)]
#[must_use]
pub fn refine_window_in_rounds(
    records: &[SiteRecord],
    core: Range<usize>,
    contig_length: Option<u64>,
    fits: &mut [SampleFit],
    max_templates: usize,
    no_read: NoReadRule,
    phasing: Phasing,
) -> WindowRefinement {
    refine_window_joined(
        records,
        core,
        contig_length,
        fits,
        max_templates,
        no_read,
        phasing,
        &[],
    )
}

/// **[`refine_window_in_rounds`], its phase joined to what earlier windows wrote** (phase output
/// spec §2.4): `last_blocks` holds, per sample, its last written block — its `PS` and its records
/// in this window's left margin — or is empty when nothing was written before.
///
/// # Panics
///
/// As [`refine_window_in_rounds`]; and if `last_blocks` is neither empty nor one entry per sample,
/// or names a record that is not a site of the window's left margin.
#[cfg(test)]
#[allow(clippy::too_many_arguments)] // the window, the run's settings, and what came before
#[must_use]
pub fn refine_window_joined(
    records: &[SiteRecord],
    core: Range<usize>,
    contig_length: Option<u64>,
    fits: &mut [SampleFit],
    max_templates: usize,
    no_read: NoReadRule,
    phasing: Phasing,
    last_blocks: &[Option<LastBlock>],
) -> WindowRefinement {
    refine_window_with_reads(
        records,
        None,
        None,
        core,
        contig_length,
        fits,
        max_templates,
        no_read,
        phasing,
        last_blocks,
    )
}

/// **`refine_window_joined`, its phase using the reads** (read phase spec §2.7): `fragments`
/// holds each record's fragments, one entry a record of `records`, or is `None` for a window
/// without reads, which phases as the population alone does. An empty list is not "no reads":
/// it is a list of the wrong length, and refused.
///
/// `walked`, one entry a record, says which records the walks read (pass spec §6, thinned margins, thinned
/// margins); `None` reads every site. It must admit every core record and every record of
/// `last_blocks`.
///
/// # Panics
///
/// As `refine_window_joined`; if `fragments` or `walked` is given and not one entry a record;
/// and if `walked` leaves out a core site.
#[allow(clippy::too_many_arguments)] // the window, its reads, the run's settings, what came before
#[must_use]
pub fn refine_window_with_reads(
    records: &[SiteRecord],
    fragments: Option<&[PackedRecordFragments]>,
    walked: Option<&[bool]>,
    core: Range<usize>,
    contig_length: Option<u64>,
    fits: &mut [SampleFit],
    max_templates: usize,
    no_read: NoReadRule,
    phasing: Phasing,
    last_blocks: &[Option<LastBlock>],
) -> WindowRefinement {
    assert!(
        fragments.is_none_or(|fragments| fragments.len() == records.len()),
        "one fragment list a record, or none"
    );
    assert!(
        walked.is_none_or(|walked| walked.len() == records.len()
            && walked[core.clone()].iter().all(|&walked| walked)),
        "one walked flag a record, every core record walked"
    );
    let fragments = fragments.unwrap_or(&[]);
    assert!(
        records
            .windows(2)
            .all(|pair| pair[0].position <= pair[1].position),
        "a window's records must not descend in position"
    );
    let samples = records.first().map_or(0, SiteRecord::sample_count);
    assert_eq!(fits.len(), samples, "one fit a sample");
    assert!(
        last_blocks.is_empty() || last_blocks.len() == samples,
        "one last block a sample, or none"
    );
    let layout = WindowLayout::new(records, &core, walked, KeptSums::for_phasing(phasing));
    let allele_counts: Vec<usize> = layout
        .record_of_site
        .iter()
        .map(|&index| records[index].allele_count)
        .collect();
    let pairs = PairLayout::new(allele_counts.iter().copied());
    let mut genotype_pairs = GenotypePairs::default();
    for &alleles in &allele_counts {
        genotype_pairs.of(alleles);
    }
    let draws_with_reads = phasing.draws_with_reads(fragments);

    let sum_offsets = SamplePhase::offsets(&allele_counts);
    let mut states: Vec<SampleRounds> = (0..samples)
        .into_par_iter()
        .map(|sample| {
            let templates = choose_templates_where(records, sample, max_templates, |record| {
                walked.is_none_or(|walked| walked[record])
            });
            let informative_sites = layout
                .record_of_site
                .iter()
                .filter(|&&index| records[index].row(sample) == SampleRow::Informative)
                .count();
            let hidden = if phasing.is_on() && templates.is_some() {
                draw_hidden_records(records, &layout, sample, phasing.window_key)
            } else {
                Vec::new()
            };
            let read_check = if draws_with_reads && templates.is_some() {
                draw_read_check_records(fragments, &layout, sample, &hidden, phasing.window_key)
            } else {
                Vec::new()
            };
            SampleRounds {
                compared: compared_records_where(records, sample, |record| {
                    layout.site_of_record[record].is_some()
                }),
                previous_posteriors: Vec::new(),
                hidden,
                read_check,
                informative_sites,
                parameters: None,
                sums: Vec::new(),
                phase: (phasing.is_on() && templates.is_some())
                    .then(|| SamplePhase::new(&sum_offsets, &pairs, phasing.paths())),
                templates,
            }
        })
        .collect();

    // Every sample's hidden records, for reading another sample's haplotype without the reader's
    // own reads (`HaplotypeStore::template_into`).
    let hidden: Vec<Vec<usize>> = states.iter().map(|state| state.hidden.clone()).collect();
    let mut store = HaplotypeStore::new(records, &layout, samples);
    for round in 1..=phasing.rounds {
        let mut next = std::mem::take(&mut store.next);
        let mut followed_next = std::mem::take(&mut store.followed_next);
        let mut sources_next = std::mem::take(&mut store.sources_next);
        let shared = RoundShared {
            records,
            fragments,
            layout: &layout,
            pairs: &pairs,
            genotype_pairs: &genotype_pairs,
            hidden: &hidden,
            store: &store,
            max_templates,
            round,
            phasing,
        };
        // Each sample solves its round and writes its own row of the round being written; it reads
        // only the round before, so the order samples are solved in changes nothing.
        states
            .par_iter_mut()
            .zip(fits.par_iter_mut())
            .zip(next.par_iter_mut())
            .zip(followed_next.par_iter_mut())
            .zip(sources_next.par_iter_mut())
            .enumerate()
            .for_each(|(sample, ((((state, fit), row), followed), sources))| {
                let written = WrittenRow {
                    haplotypes: row,
                    followed,
                    sources,
                };
                solve_round(&shared, written, sample, state, fit);
            });
        store.next = next;
        store.followed_next = followed_next;
        store.sources_next = sources_next;
        store.finish_round();
    }
    // The rounds' haplotypes are read no more; let them go before the results are made.
    drop(store);
    drop(hidden);

    let averaged = phasing.averaged_rounds();
    let mut refined: Vec<RefinedRecord> = records[core.clone()]
        .iter()
        .map(|record| RefinedRecord::unchanged(samples, record.genotype_count()))
        .collect();
    let mut checks = vec![FillCheck::default(); samples];
    let mut read_counts = vec![PassReadCounts::default(); samples];
    // A chunk of samples at a time: each state goes as its result is made, each result as it is
    // copied into the records (`SOLUTIONS_AT_ONCE`).
    let mut states = states.into_iter();
    for first in (0..samples).step_by(SOLUTIONS_AT_ONCE) {
        let chunk: Vec<SampleRounds> = states.by_ref().take(SOLUTIONS_AT_ONCE).collect();
        let solutions: Vec<Option<SampleSolution>> = chunk
            .into_par_iter()
            .enumerate()
            .map(|(offset, state)| {
                let sample = first + offset;
                final_solution(
                    records,
                    fragments,
                    &layout,
                    &pairs,
                    sample,
                    last_blocks.get(sample).and_then(Option::as_ref),
                    &state,
                    averaged,
                    phasing,
                    contig_length,
                    no_read,
                )
            })
            .collect();
        for (offset, solution) in solutions.into_iter().enumerate() {
            let Some(solution) = solution else {
                continue;
            };
            let sample = first + offset;
            checks[sample] = solution.check;
            read_counts[sample] = solution.read_counts;
            assert_eq!(
                solution.sites.len(),
                solution.phases.len(),
                "one phase a solved site"
            );
            for (site, &phase) in solution.sites.iter().zip(&solution.phases) {
                let genotypes = records[site.record].genotype_count();
                let out = &mut refined[site.record - core.start];
                out.outcomes[sample] = site.outcome;
                out.background_copy[sample] = site.background;
                out.set_phase(sample, phase);
                let start = site.posterior_start;
                out.posteriors[sample * genotypes..(sample + 1) * genotypes]
                    .copy_from_slice(&solution.posteriors[start..start + genotypes]);
            }
        }
    }
    WindowRefinement {
        records: refined,
        checks,
        read_counts,
    }
}

/// **`L` for the draw's link between two records** (reads-in-draw spec §2.2): a sample's fragments
/// at each, the heterozygote the chain reads at each, the lower allele first. Positive is *cis*,
/// which the chain reads as the two records taking the same orientation; `None` where no fragment
/// counts at both.
fn draw_link<A: ReadAlleleList>(
    at_one: A,
    one_pair: (usize, usize),
    at_other: A,
    other_pair: (usize, usize),
) -> Option<f64> {
    if at_one.count() == 0 || at_other.count() == 0 {
        return None;
    }
    let heterozygote = |(a, b): (usize, usize)| {
        // PANIC-FREE: a chain's pair has two different alleles, the lower first.
        Heterozygote::of(a as u16, b as u16).expect("a chain's pair is a heterozygote")
    };
    let found = score_read_lists(
        at_one,
        heterozygote(one_pair),
        at_other,
        heterozygote(other_pair),
    );
    (found.fragments > 0).then_some(found.log_odds)
}

fn add_to(sum: &mut [f32], values: &[f64]) {
    for (total, &value) in sum.iter_mut().zip(values) {
        *total += value as f32;
    }
}

/// **Draws the core records of `sample` hidden from the rounds** (phasing spec §4.1): up to
/// [`HIDDEN_RECORDS_PER_SAMPLE_PER_WINDOW`] of the core sites where its reads are informative, and
/// at most [`MAX_HIDDEN_SHARE`] of them, drawn without replacement — a partial Fisher–Yates shuffle
/// of them in record order, one uniform a draw from the window's [`StreamPurpose::HiddenRecords`]
/// stream — and returned as record indices, ascending.
fn draw_hidden_records(
    records: &[SiteRecord],
    layout: &WindowLayout,
    sample: usize,
    window_key: u64,
) -> Vec<usize> {
    let mut candidates: Vec<usize> = layout
        .core_sites
        .iter()
        .map(|&site| layout.record_of_site[site])
        .filter(|&index| records[index].row(sample) == SampleRow::Informative)
        .collect();
    let mut uniforms = Uniforms::new(StreamPurpose::HiddenRecords, window_key, sample, 0);
    let count = HIDDEN_RECORDS_PER_SAMPLE_PER_WINDOW
        .min((MAX_HIDDEN_SHARE * candidates.len() as f64) as usize)
        .min(candidates.len());
    for draw in 0..count {
        let remaining = candidates.len() - draw;
        // The largest uniform is 1 − 2⁻⁵³, so the product stays below `remaining`; the clamp only
        // states it.
        let picked =
            draw + ((uniforms.next_uniform() * remaining as f64) as usize).min(remaining - 1);
        candidates.swap(draw, picked);
    }
    let mut hidden = candidates[..count].to_vec();
    hidden.sort_unstable();
    hidden
}

/// **Draws the core records of `sample` whose reads are held out of the haplotype draw** for the
/// read check (reads-in-draw spec §2.6): each core record where the sample has a fragment and that
/// is not in `hidden` is held out with probability [`READ_CHECK_SHARE`], one uniform a record in
/// record order from the window's [`StreamPurpose::ReadCheck`] stream. Returned as record indices,
/// ascending.
fn draw_read_check_records(
    fragments: &[PackedRecordFragments],
    layout: &WindowLayout,
    sample: usize,
    hidden: &[usize],
    window_key: u64,
) -> Vec<usize> {
    let mut uniforms = Uniforms::new(StreamPurpose::ReadCheck, window_key, sample, 0);
    layout
        .core_sites
        .iter()
        .map(|&site| layout.record_of_site[site])
        .filter(|&index| {
            fragments
                .get(index)
                .is_some_and(|fragments| !fragments.of_sample(sample as u32).is_empty())
                && hidden.binary_search(&index).is_err()
        })
        .filter(|_| uniforms.next_uniform() < READ_CHECK_SHARE)
        .collect()
}

/// Whether the draw keeps a sample's reads at record `index` out: one of its `hidden` records, or
/// of its records held out for the `read_check` (reads-in-draw spec §2.6). Two lists, not
/// [`SampleRounds`], so the round's solve can hold it while the sample's phase is borrowed mutably.
fn keeps_reads_out(hidden: &[usize], read_check: &[usize], index: usize) -> bool {
    hidden.binary_search(&index).is_ok() || read_check.binary_search(&index).is_ok()
}

/// **What every sample's solve in a round reads**: the window, the haplotypes of the round before,
/// and the round.
struct RoundShared<'a> {
    records: &'a [SiteRecord],
    fragments: &'a [PackedRecordFragments],
    layout: &'a WindowLayout,
    pairs: &'a PairLayout,
    genotype_pairs: &'a GenotypePairs,
    /// Every sample's records hidden from the rounds, ascending.
    hidden: &'a [Vec<usize>],
    store: &'a HaplotypeStore,
    max_templates: usize,
    round: usize,
    phasing: Phasing,
}

/// **One sample's rows of the round being written**: its haplotypes, the template each copy
/// followed at each site, and the samples its templates came from.
struct WrittenRow<'a> {
    haplotypes: &'a mut [f32],
    followed: &'a mut [[u8; 2]],
    sources: &'a mut Vec<u32>,
}

/// **One sample's walk in one round**: its posteriors at its compared records and, in averaged
/// rounds, its core sites' quantities go into `state`; with phasing its drawn haplotypes, and the
/// templates its path followed, go into `written`, its rows of the round being written. Nothing
/// happens for a sample not walked in the window, whose row keeps its `GP` shares.
fn solve_round(
    shared: &RoundShared<'_>,
    written: WrittenRow<'_>,
    sample: usize,
    state: &mut SampleRounds,
    fit: &mut SampleFit,
) {
    let &RoundShared {
        records,
        fragments,
        layout,
        pairs,
        genotype_pairs,
        hidden,
        store,
        max_templates,
        round,
        phasing,
    } = shared;
    let Some(round_one) = state.templates.as_ref() else {
        return;
    };
    // A template's haplotype as this sample reads it: without its own reads echoed back.
    let echo_scratch = RefCell::new(EchoScratch::default());
    let template = |other: usize, copy: usize, record: usize, out: &mut Vec<f64>| {
        store.template_into(
            sample,
            other,
            copy,
            layout.site(record),
            &records[record],
            hidden,
            record,
            genotype_pairs,
            &mut echo_scratch.borrow_mut(),
            out,
        );
    };
    // Round 1: template samples' GP shares; later rounds: other samples' haplotypes.
    let haplotype_templates: Vec<ChosenTemplate<(usize, usize)>> = if round == 1 {
        Vec::new()
    } else {
        let haplotype = |other: usize, copy: usize, record: usize, out: &mut Vec<f64>| {
            out.clear();
            template(other, copy, record, out);
        };
        choose_haplotypes(
            records,
            sample,
            &state.compared,
            &state.previous_posteriors,
            &haplotype,
            max_templates,
        )
    };
    // Where a copy that changes template lands: by the stretches each template won (§3.3).
    let template_weights: Vec<f64> = if round == 1 {
        round_one
            .iter()
            .map(ChosenTemplate::landing_weight)
            .collect()
    } else {
        haplotype_templates
            .iter()
            .map(ChosenTemplate::landing_weight)
            .collect()
    };
    let template_count = template_weights.len();

    // The walk's arrays at their exact lengths, every thread holding one set: grown by doubling,
    // they held up to twice what they used.
    let (genotype_total, allele_total) =
        layout
            .record_of_site
            .iter()
            .fold((0, 0), |(genotypes, alleles), &index| {
                (
                    genotypes + records[index].genotype_count(),
                    alleles + records[index].allele_count,
                )
            });
    let share_total = (template_count + 1) * allele_total;
    let mut likelihoods: Vec<f64> = Vec::with_capacity(genotype_total);
    let mut shares: Vec<f64> = Vec::with_capacity(share_total);
    // From round 2 the states are weighed by definite alleles, one drawn from each template's
    // shares at each site, the background's included (phasing spec §2.3): a template that is
    // unsure is then sometimes plainly wrong, as a soft share never is. The shares themselves stay
    // what the prediction and the drawn haplotypes read.
    // Only for a sample shallow in this window ([`DRAW_BELOW_READ_SHARE`]).
    let with_reads = layout
        .record_of_site
        .iter()
        .filter(|&&index| records[index].row(sample) == SampleRow::Informative)
        .count();
    let shallow = is_shallow(with_reads, layout.record_of_site.len());
    let mut definite = (round > 1 && shallow).then(|| {
        (
            Vec::<u8>::with_capacity(share_total),
            Uniforms::new(
                StreamPurpose::DefiniteAlleles,
                phasing.window_key,
                sample,
                round,
            ),
        )
    });
    let mut spans = Vec::with_capacity(layout.sites());
    for &index in &layout.record_of_site {
        let record = &records[index];
        let likelihood_start = likelihoods.len();
        if state.hidden.binary_search(&index).is_ok() {
            likelihoods.extend(std::iter::repeat_n(1.0, record.genotype_count()));
        } else {
            likelihoods.extend(record.likelihoods(sample));
        }
        let share_start = shares.len();
        if round == 1 {
            for template in round_one {
                shares.extend(record.template_shares(template.source));
            }
        } else {
            for &ChosenTemplate {
                source: (other, copy),
                ..
            } in &haplotype_templates
            {
                template(other, copy, index, &mut shares);
            }
        }
        shares.extend(record.background_shares());
        if let Some((drawn, uniforms)) = definite.as_mut() {
            for template_shares in shares[share_start..].chunks_exact(record.allele_count) {
                let allele = pick(template_shares, uniforms.next_uniform());
                drawn.extend((0..record.allele_count).map(|a| u8::from(a == allele)));
            }
        }
        spans.push((
            likelihood_start..likelihoods.len(),
            share_start..shares.len(),
        ));
    }
    let drawn = definite.map(|(drawn, _)| drawn);
    let sites: Vec<WalkSite<'_>> = layout
        .record_of_site
        .iter()
        .zip(&spans)
        .map(|(&index, (likelihood_span, share_span))| WalkSite {
            position: records[index].position,
            allele_count: records[index].allele_count,
            likelihoods: &likelihoods[likelihood_span.clone()],
            template_shares: &shares[share_span.clone()],
            emission_shares: drawn.as_ref().map(|drawn| &drawn[share_span.clone()]),
        })
        .collect();
    let walk_templates = template_count + 1;
    let parameters = match state.parameters {
        Some(parameters) => parameters,
        None => {
            // Round 1 only: fitting again would add the window's log-likelihoods twice. The hidden
            // records are not informative in the walk, so they do not count towards freezing.
            let parameters = fit.fit_window(
                &sites,
                walk_templates,
                Some(&template_weights),
                state.informative_sites - state.hidden.len(),
                MISMATCH,
                Some(BACKGROUND_LANDING_SHARE),
            );
            state.parameters = Some(parameters);
            parameters
        }
    };
    let result = if phasing.is_on() {
        let mut uniforms = Uniforms::new(StreamPurpose::Path, phasing.window_key, sample, round);
        // The sample's reads in its draw (reads-in-draw spec §2.2): a link between two walk sites
        // is `L` over its fragments at both, `None` where no fragment counts at both.
        let fragments_at = |site: usize| {
            fragments
                .get(layout.record_of_site[site])
                .map_or(SampleReadAlleles::EMPTY, |fragments| {
                    fragments.of_sample(sample as u32)
                })
        };
        let link =
            |one: usize, one_pair: (usize, usize), other: usize, other_pair: (usize, usize)| {
                draw_link(fragments_at(one), one_pair, fragments_at(other), other_pair)
            };
        // The walk sites that keep the sample's reads out of the draw, marked once a round rather
        // than looked up in the two lists at every site of every path the round draws.
        let draws_with_reads = phasing.draws_with_reads(fragments);
        let mut kept_out_sites = vec![false; if draws_with_reads { layout.sites() } else { 0 }];
        if draws_with_reads {
            for &record in state.hidden.iter().chain(&state.read_check) {
                if let Some(site) = layout.site_of_record[record] {
                    kept_out_sites[site] = true;
                }
            }
        }
        let kept_out = |site: usize| kept_out_sites[site];
        let mut draw_reads = draws_with_reads.then(|| DrawReads {
            link: &link,
            kept_out: &kept_out,
            het_mass_min: HET_MASS_MIN,
            uniforms: Uniforms::new(
                StreamPurpose::Orientation,
                phasing.window_key,
                sample,
                round,
            ),
        });
        let (result, drawn) = match state.phase.as_mut().filter(|_| phasing.averages(round)) {
            // An averaged round also draws the link test's extra paths, from a stream of their own,
            // and adds its own path to the consensus (phase output spec §2.1, §2.3).
            Some(phase) => {
                let mut extra_uniforms =
                    Uniforms::new(StreamPurpose::ExtraPaths, phasing.window_key, sample, round);
                // Every path is recorded as it is made, the round's own first, so each takes the
                // same bit of the phase's record as when the paths were returned together.
                let (result, drawn) = walk_and_draw_paths(
                    &sites,
                    walk_templates,
                    Some(&template_weights),
                    parameters,
                    &mut uniforms,
                    &mut extra_uniforms,
                    phasing.extra_paths,
                    draw_reads.as_mut(),
                    &mut |path| phase.record_path(pairs, path),
                );
                phase.add_round(&drawn.haplotypes);
                (result, drawn)
            }
            None => walk_and_draw(
                &sites,
                walk_templates,
                Some(&template_weights),
                parameters,
                &mut uniforms,
                draw_reads.as_mut(),
            ),
        };
        let absent =
            |site: usize| records[layout.record_of_site[site]].row(sample) == SampleRow::Absent;
        HaplotypeStore::write(
            &store.offsets,
            written.haplotypes,
            &drawn.haplotypes,
            absent,
        );
        // The samples its templates came from, and the one each copy followed at each site.
        written.sources.clear();
        if round == 1 {
            written
                .sources
                .extend(round_one.iter().map(|template| template.source as u32));
        } else {
            written.sources.extend(
                haplotype_templates
                    .iter()
                    .map(|template| template.source.0 as u32),
            );
        }
        let templates_followed = written.sources.len();
        for (site, (out, path)) in written.followed.iter_mut().zip(&drawn.followed).enumerate() {
            *out = if absent(site) {
                [FOLLOWED_NO_SAMPLE; 2]
            } else {
                // The background is the last walk template, past the sampled ones.
                path.map(|template| {
                    if template < templates_followed {
                        template as u8
                    } else {
                        FOLLOWED_NO_SAMPLE
                    }
                })
            };
        }
        result
    } else {
        walk(&sites, walk_templates, Some(&template_weights), parameters)
    };
    let WalkResult {
        posteriors,
        neighbour_predictions,
        last_template_copy,
        ..
    } = result;
    state.previous_posteriors = state
        .compared
        .iter()
        .map(|&record| posteriors[layout.site(record)].to_vec())
        .collect();
    if phasing.averages(round) {
        if state.sums.is_empty() {
            // Zeros and then the first round's values added, which is those values exactly.
            state.sums = vec![0.0; layout.core_sums.last().copied().unwrap_or(0)];
        }
        for (core_site, &site) in layout.core_sites.iter().enumerate() {
            let sums =
                &mut state.sums[layout.core_sums[core_site]..layout.core_sums[core_site + 1]];
            let genotypes = posteriors[site].len();
            match layout.kept_sums {
                KeptSums::Both => {
                    add_to(&mut sums[..genotypes], &posteriors[site]);
                    add_to(
                        &mut sums[genotypes..2 * genotypes],
                        &neighbour_predictions[site],
                    );
                }
                KeptSums::OneDistribution => {
                    let hidden = state
                        .hidden
                        .binary_search(&layout.record_of_site[site])
                        .is_ok();
                    let distribution = if hidden {
                        &neighbour_predictions[site]
                    } else {
                        &posteriors[site]
                    };
                    add_to(&mut sums[..genotypes], distribution);
                }
            }
            sums[genotypes * layout.kept_sums.distributions()] += last_template_copy[site] as f32;
        }
    }
}

/// **One sample's written result from its averaged rounds**: the no-read rules and the fill check
/// (pass §4.2, §4.3; phasing spec §4, §4.1). `None` when the sample was not walked.
#[allow(clippy::too_many_arguments)] // the window's data, one sample's state, and the rules
fn final_solution(
    records: &[SiteRecord],
    fragments: &[PackedRecordFragments],
    layout: &WindowLayout,
    pairs_layout: &PairLayout,
    sample: usize,
    last_block: Option<&LastBlock>,
    state: &SampleRounds,
    averaged: f64,
    phasing: Phasing,
    contig_length: Option<u64>,
    no_read: NoReadRule,
) -> Option<SampleSolution> {
    let parameters = state.parameters?;
    let reach = parameters.segment_bases as u64;
    let mut pairs = GenotypePairs::default();
    let informative_positions = informative_positions(records, sample);
    let would_write = |position: u64, posterior: &[f64], background: f64| {
        has_evidence_nearby(&informative_positions, position, reach, contig_length)
            && score_best_genotype(posterior).1.get() >= no_read.min_genotype_quality
            && no_read
                .max_background_copy
                .is_none_or(|most| background <= most)
    };
    // At the length they are filled to at most, which `solution_bytes` counts: a vector grown by
    // pushing holds up to twice that.
    let mut solution = SampleSolution {
        sites: Vec::with_capacity(layout.core_sites.len()),
        phases: Vec::new(),
        posteriors: Vec::with_capacity(
            layout
                .core_sites
                .iter()
                .map(|&site| records[layout.record_of_site[site]].genotype_count())
                .sum(),
        ),
        check: FillCheck::default(),
        read_counts: PassReadCounts::default(),
    };
    assert_eq!(
        state.sums.len(),
        layout.core_sums.last().copied().unwrap_or(0),
        "one sum a core site"
    );
    let mut heterozygotes: Vec<Option<(usize, usize)>> = vec![None; layout.sites()];
    // The `GQ` each called core heterozygote is written with, for the link test (read phase spec
    // §2.5). From the posterior over every genotype: the writer renormalises over the genotypes
    // of the alleles some sample keeps, which can only raise it, so a link this allows has the
    // written `GQ` at least this at both ends.
    let mut genotype_qualities: Vec<Option<u32>> = vec![None; layout.sites()];
    for (core_site, &site) in layout.core_sites.iter().enumerate() {
        let index = layout.record_of_site[site];
        let record = &records[index];
        let sum = &state.sums[layout.core_sums[core_site]..layout.core_sums[core_site + 1]];
        let genotypes = record.genotype_count();
        let hidden = state.hidden.binary_search(&index).is_ok();
        let background = f64::from(sum[genotypes * layout.kept_sums.distributions()]) / averaged;
        // The posterior and the prediction where both are kept; with one, the prediction at a
        // hidden record — whose posterior is made from it below — and the posterior elsewhere.
        let first = mean_distribution(&sum[..genotypes], averaged);
        let (mut posterior, prediction) = match layout.kept_sums {
            KeptSums::Both => (
                first,
                Some(mean_distribution(&sum[genotypes..2 * genotypes], averaged)),
            ),
            KeptSums::OneDistribution if hidden => (Vec::new(), Some(first)),
            KeptSums::OneDistribution => (first, None),
        };
        let outcome = match record.row(sample) {
            SampleRow::Absent => continue,
            SampleRow::Informative => {
                // Without phasing every informative record is checked, its prediction free of its
                // own reads; with phasing only hidden records are (phasing spec §4.1).
                if !phasing.is_on() || hidden {
                    // PANIC-FREE: the prediction is kept at every core record without phasing,
                    // and at the hidden ones with it.
                    let prediction = prediction
                        .as_deref()
                        .expect("a checked record keeps its prediction");
                    let likelihoods: Vec<f64> = record.likelihoods(sample).collect();
                    let frequencies: Vec<f64> = record.background_shares().collect();
                    if let Some(settled) = settled_genotype(
                        &likelihoods,
                        &frequencies,
                        parameters.autozygous_share,
                        pairs.of(record.allele_count),
                    ) && would_write(record.position, prediction, background)
                    {
                        solution.check.checked += 1;
                        solution.check.disagreed += u32::from(argmax(prediction) != settled);
                    }
                    if hidden {
                        // The clean prediction times the sample's own reads, renormalised: its
                        // reads enter once. The total is positive: the likelihoods' largest is 1
                        // and every prediction weight is, through the mismatch blur.
                        posterior = prediction
                            .iter()
                            .zip(&likelihoods)
                            .map(|(weight, likelihood)| weight * likelihood)
                            .collect();
                        let total: f64 = posterior.iter().sum();
                        debug_assert!(total > 0.0, "a hidden record's posterior has weight");
                        for value in &mut posterior {
                            *value /= total;
                        }
                    }
                }
                Outcome::Called
            }
            SampleRow::Flat => {
                if would_write(record.position, &posterior, background) {
                    solution.check.filled += 1;
                    Outcome::Called
                } else {
                    Outcome::Withheld
                }
            }
        };
        if outcome == Outcome::Called {
            let (best, quality) = score_best_genotype(&posterior);
            let (a, b) = pairs.of(record.allele_count)[best.0 as usize];
            if a != b {
                heterozygotes[site] = Some((a, b));
                genotype_qualities[site] = Some(written_genotype_quality(quality));
            }
        }
        solution.sites.push(SolvedSite {
            record: index,
            outcome,
            posterior_start: solution.posteriors.len(),
            background: background as f32,
        });
        solution
            .posteriors
            .extend(posterior.iter().map(|&value| value as f32));
    }
    // The phase, at the heterozygotes called in the core and the last written block's records in
    // the left margin, joined to that block where they agree (phase output spec §2.2–§2.4).
    // The core's first record; with no site in the core every record is before it.
    let core_start = layout
        .core_sites
        .first()
        .map_or(usize::MAX, |&site| layout.record_of_site[site]);
    let phases = match &state.phase {
        Some(phase) => {
            let positions: Vec<u64> = layout
                .record_of_site
                .iter()
                .map(|&index| records[index].position)
                .collect();
            for record in last_block.iter().flat_map(|block| &block.records) {
                assert!(
                    record.record < core_start,
                    "a last block's record is in the window's left margin"
                );
                // A record an earlier window phased was a walk site there, and whether a record is
                // one depends on the record alone, so it is one here.
                let (a, b) = (record.copy_0_allele, record.copy_1_allele);
                heterozygotes[layout.site(record.record)] = Some((a.min(b), a.max(b)));
            }
            let reads = SiteReads {
                fragments: layout
                    .record_of_site
                    .iter()
                    .map(|&index| {
                        fragments
                            .get(index)
                            .map_or(SampleReadAlleles::EMPTY, |fragments| {
                                fragments.of_sample(sample as u32)
                            })
                    })
                    .collect(),
                genotype_qualities,
                drawn_without_reads: if phasing.draws_with_reads(fragments) {
                    layout
                        .record_of_site
                        .iter()
                        .map(|&index| keeps_reads_out(&state.hidden, &state.read_check, index))
                        .collect()
                } else {
                    Vec::new()
                },
            };
            let (phased, read_counts) = phase.phase_heterozygotes(
                pairs_layout,
                &heterozygotes,
                &positions,
                parameters.segment_bases,
                phasing.path_agreement,
                &reads,
            );
            solution.read_counts = read_counts;
            join_and_name_core_blocks(
                &phased,
                |site| layout.core_sites.binary_search(&site).is_ok(),
                &positions,
                last_block,
                |record| layout.site(record),
            )
        }
        None => vec![None; layout.sites()],
    };
    solution.phases = solution
        .sites
        .iter()
        .map(|site| phases[layout.site(site.record)])
        .collect();
    Some(solution)
}

/// The positions of the window's sites where `sample`'s reads are informative, ascending.
///
/// **Every site, walked or not** (pass spec §6, thinned margins): a record the far margins skip
/// keeps its rows, and reads there are as much the sample's own evidence as at a walked one.
/// Listed over the walked sites only, a sample whose nearest reads on one side lay among skipped
/// records was written `./.` where an unthinned run called it (code review 2026-11-24).
fn informative_positions(records: &[SiteRecord], sample: usize) -> Vec<u64> {
    records
        .iter()
        .filter(|record| record.is_site() && record.row(sample) == SampleRow::Informative)
        .map(|record| record.position)
        .collect()
}

/// **The mean over `rounds` rounds of a distribution summed in single precision**, read back as
/// [`posterior_from_single`] reads a posterior: the largest entry one less the others.
fn mean_distribution(sums: &[f32], rounds: f64) -> Vec<f64> {
    let mut mean: Vec<f64> = sums.iter().map(|&sum| f64::from(sum) / rounds).collect();
    best_as_one_less_the_others(&mut mean);
    mean
}

/// The genotype a sample's own evidence settles ([`SETTLED_POSTERIOR`]), or `None`: its reads'
/// `likelihoods` times the prior of the allele `frequencies` at inbreeding `inbreeding` — a
/// homozygote `F·p + (1 − F)·p²`, a heterozygote `2·(1 − F)·p·q` — with `pairs` each genotype's
/// two alleles.
fn settled_genotype(
    likelihoods: &[f64],
    frequencies: &[f64],
    inbreeding: f64,
    pairs: &[(usize, usize)],
) -> Option<usize> {
    let joint: Vec<f64> = pairs
        .iter()
        .zip(likelihoods)
        .map(|(&(first, second), &likelihood)| {
            let prior = if first == second {
                inbreeding * frequencies[first]
                    + (1.0 - inbreeding) * frequencies[first] * frequencies[first]
            } else {
                2.0 * (1.0 - inbreeding) * frequencies[first] * frequencies[second]
            };
            prior * likelihood
        })
        .collect();
    let total: f64 = joint.iter().sum();
    let best = argmax(&joint);
    (total > 0.0 && joint[best] >= SETTLED_POSTERIOR * total).then_some(best)
}

/// The index of the largest value, the first among equals.
fn argmax(values: &[f64]) -> usize {
    (0..values.len()).fold(0, |best, index| {
        if values[index] > values[best] {
            index
        } else {
            best
        }
    })
}

/// **§4.2's rule for a sample whose reads said nothing at `position`**: an informative record of
/// its own within `reach` bases on each side, or on one side where the contig ends within `reach`
/// on the other. `informative_positions` ascend. A record at the same position counts on neither
/// side: it shares the site's reads, so it does not bracket the site.
#[must_use]
pub fn has_evidence_nearby(
    informative_positions: &[u64],
    position: u64,
    reach: u64,
    contig_length: Option<u64>,
) -> bool {
    let before = informative_positions.partition_point(|&other| other < position);
    let left = before > 0 && position - informative_positions[before - 1] <= reach;
    let after = informative_positions.partition_point(|&other| other <= position);
    let right =
        after < informative_positions.len() && informative_positions[after] - position <= reach;
    // Positions are 1-based: the contig starts `position − 1` bases to the left.
    let start_near = position.saturating_sub(1) < reach;
    let end_near = contig_length.is_some_and(|length| length.saturating_sub(position) < reach);
    (left && right) || (left && end_near) || (right && start_near)
}

#[cfg(test)]
mod tests;

/// **Whether a sample with reads at `with_reads` of a window's `sites` walked sites is shallow
/// there**, so that its walk reads drawn alleles ([`DRAW_BELOW_READ_SHARE`]).
fn is_shallow(with_reads: usize, sites: usize) -> bool {
    (with_reads as f64) < DRAW_BELOW_READ_SHARE * sites as f64
}
