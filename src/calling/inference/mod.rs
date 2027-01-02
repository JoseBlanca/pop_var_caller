//! Step 9 — turning one locus's evidence and the run's frozen parameters into genotypes.
//!
//! **This file is the seam and its configuration; the loops themselves arrive beside it.**
//! [`LocusGenotyper`] is the one boundary everything the calling arms share crosses — the
//! evidence, the parameters, the candidate alleles and the worker's scratch — and
//! [`CallingLoopConfig`] is every switch of the design, held as a **value** rather than as a
//! code path.
//!
//! ## One loop
//!
//! Guess the allele frequencies, work out each sample's genotype probabilities under that
//! guess, add them up to get better frequencies, repeat until they stop moving. A repeat
//! tract's slippage numbers stay at what the parameter fit measured for its stratum: the
//! per-locus re-fit the spec describes (`doc/devel/ng/spec/calling_em_loop.md` §5.1) was built,
//! measured and deleted — [`SummariseConditionLoop`](summarise_condition::SummariseConditionLoop)
//! records the measurement.
//!
//! **Allele discovery is not a loop here.** It admits the tract lengths that recur too often
//! in one sample to be slippage, and it runs as a **pre-pass inside candidate selection**
//! ([`select_ssr`](crate::calling::allele_candidates::ssr::select_ssr)). Building it
//! showed the eligible set is a function of the observations and the
//! candidate table alone — no posterior enters it — so a discovery round wrapped around the
//! frequency loop would admit nothing the pre-pass had not. The two round-wrapped settings
//! the spec described were therefore examined and removed
//! (`doc/devel/ng/research/tract_genotype_accuracy_2026-09-03.md` §6.5).
//!
//! [`LocusGenotyper::call_locus`] takes a [`RunnableCallingLoopConfig`], which has one constructor and it is
//! [`CallingLoopConfig::validate`], so a value out of range cannot reach the loop at all.
//!
//! ## What is deliberately not configured here
//!
//! **The allele cap.** How many alleles a locus may be called over belongs to candidate
//! selection, which owns it together with the support bar
//! ([`CandidateSelectionConfig`](crate::calling::allele_candidates::CandidateSelectionConfig)),
//! and states it as a
//! [`MaxCandidateAlleles`](crate::calling::allele_candidates::MaxCandidateAlleles) — a
//! type that refuses anything below two, because a cap admitting no alternative is refusal
//! under another name. A second field of the same name here would be two spellings of one
//! rule, and the weaker of the two (`doc/devel/ng/arch/calling_em_loop.md` §2.1).

pub(crate) mod exact_posterior;
pub mod repeat_tract_parameters;
pub mod summarise_condition;

use std::num::NonZeroU32;

use crate::calling::{
    CallingScratch, CandidateAlleles, FrozenParameters, LocusEvidence, LocusInference,
};

/// Stop the frequency loop when the largest change in the cohort's expected allele copies,
/// **divided by the number of chromosomes in the cohort**, falls below this.
///
/// **The division is what makes the number mean the same thing across the range this caller
/// commits to.** Expected copies are a count and this threshold is a fraction: `1e-3` in raw
/// copies says something different at one sample from what it says at a thousand, so a
/// criterion written on counts tightens by the cohort size
/// (`doc/devel/ng/spec/calling_em_loop.md` §6).
///
/// **Inherited from production and soft.** Production relaxed it from `1e-4` after tomato
/// records plateaued in the `5e-4 … 1e-3` band and hit the pass cap without crossing it
/// (`d9e7b076:src/var_calling/posterior_engine.rs`). Nothing has measured it on this caller's
/// range — a thousand samples, or three reads a position — and what would set it is the
/// distribution of [`LocusInference::passes`] across a real panel (spec §12, question 4).
pub const DEFAULT_CONVERGENCE_THRESHOLD: f64 = 1e-3;

/// The largest convergence threshold that is a stopping rule rather than an immediate exit.
///
/// **A threshold of 1 stops every locus after one pass and calls it settled.** The quantity
/// compared against it is a per-allele change already divided by the cohort's chromosomes, so
/// it lies within `[0, 1]` and cannot exceed 1 — which makes any threshold at or above 1
/// satisfied unconditionally, by a loop that has done nothing.
///
/// **Inherited with the value it bounds.** Production validates the same field within
/// `(0, 0.1]` for this reason, and its own constant says so in as many words; spec §6 gives
/// the division's purpose as keeping the threshold *"and its validation range"* meaningful
/// across the scale. `0.1` is loose but not degenerate — a hundred times the default, which
/// is headroom for a run that wants to stop early without reaching the degenerate case.
pub const CONVERGENCE_THRESHOLD_RANGE_MAX: f64 = 0.1;

/// Give up on the frequency loop after this many passes, emit the locus with
/// [`LocusInference::converged`] false, and carry on.
///
/// **A locus that will not settle is emitted and flagged, never dropped and never fatal** —
/// production retired its non-convergence error for exactly this reason, so that one hard
/// site does not kill a whole cohort run (spec §6).
///
/// **Inherited and soft, and it is a ceiling rather than a tuned value:** production's own
/// comment records the observed need as 3 to 5 passes on the GATK reference data, so 50 is
/// ten times what was seen.
pub const DEFAULT_MAX_PASSES: u32 = 50;

/// Turn a default written as a plain `u32` into the [`NonZeroU32`] the field holds.
///
/// **Defaults are written as `u32` because that is where an operator reading the source looks
/// for them**, and a `NonZeroU32` literal is not readable at its declaration. The conversion
/// panics at compile time on a zero, so a default that broke its own field's invariant would
/// fail the build rather than at run time. The merge keeps a private twin of this for the
/// same reason.
const fn non_zero_default(default_value: u32) -> NonZeroU32 {
    match NonZeroU32::new(default_value) {
        Some(value) => value,
        None => panic!("a calling-loop default that fills a non-zero field must be non-zero"),
    }
}

/// Every switch the calling loop has, as **values**.
///
/// **Nothing here is a code path**: each switch is a value one implementation reads, so the
/// shipped behaviour and a measured alternative cannot drift apart.
///
/// **This type is what a run builds; it is not what the loop takes.** The loop takes a
/// [`RunnableCallingLoopConfig`], which [`Self::validate`] is the only way to make — so a
/// value out of range is refused once, where it is built, rather than depending on every
/// call site to remember a check.
///
/// The two frequency-loop constants are inherited from production and neither has been
/// measured against this caller's range; both are marked soft where they are defined.
#[derive(Copy, Clone, PartialEq, Debug)]
pub struct CallingLoopConfig {
    /// Stop when the largest change in the cohort's expected allele copies **over the
    /// cohort's chromosomes** falls below this — see [`DEFAULT_CONVERGENCE_THRESHOLD`] for
    /// why the division is load-bearing, and [`CONVERGENCE_THRESHOLD_RANGE_MAX`] for why
    /// there is a ceiling.
    ///
    /// Defaults to [`DEFAULT_CONVERGENCE_THRESHOLD`] (`1e-3`).
    pub convergence_threshold: f64,
    /// Emit with [`LocusInference::converged`] false after this many passes.
    ///
    /// Defaults to [`DEFAULT_MAX_PASSES`] (50). A [`NonZeroU32`], because a cap of zero
    /// passes would call no genotype anywhere.
    pub max_passes: NonZeroU32,
    /// Whether an ordinary site with two alleles is called by the **exact leave-one-out
    /// posterior** ([`exact_posterior`]) rather than the frequency loop.
    ///
    /// On by default: with the same seed, the loop makes more errors than the exact posterior
    /// wherever a cohort has more than one sample and fewer than ten reads a position, through
    /// its echo — a sample's reads reaching its own prior a second time through the cohort
    /// (`doc/devel/reports/freq_loop_2026-12-10.md`). **It covers two-allele ordinary sites in a
    /// cohort split into genetic groups too** (`calling_exact_posterior_groups.md`), diploid
    /// only there. **The loop still calls** repeat tracts and every site whose likelihood table
    /// moves with a fitted contamination (`doc/devel/ng/spec/calling_exact_posterior.md` §5);
    /// sites with three or more alleles are the next switch's. Off, the loop calls every
    /// two-allele site, which is what the loop's own tests and the comparison between the two
    /// need.
    pub exact_posterior_at_two_allele_sites: bool,
    /// Whether an ordinary site with **three or more alleles** is called by the exact posterior
    /// with the **minor alleles together** ([`exact_posterior::minor_alleles`]): the major
    /// allele against the rest, each genetic group's split of the minor-allele frequency read
    /// from a preliminary pass (`doc/devel/ng/spec/calling_multiallelic_posterior.md`).
    ///
    /// On by default, for the reason the first switch is: it makes no more wrong calls than the
    /// loop on the simulations of that spec's §7, and fewer where a minor allele is private to
    /// a small group. **The loop still calls** repeat tracts, whose alleles are often several
    /// common lengths with no single major one, and sites whose table moves with a fitted
    /// contamination. In a split cohort it is written for diploids only. Off, the loop calls
    /// every site with three or more alleles.
    pub minor_alleles_together_at_multi_allele_sites: bool,
}

impl CallingLoopConfig {
    /// What ships.
    pub const DEFAULT: Self = Self {
        convergence_threshold: DEFAULT_CONVERGENCE_THRESHOLD,
        max_passes: non_zero_default(DEFAULT_MAX_PASSES),
        exact_posterior_at_two_allele_sites: true,
        minor_alleles_together_at_multi_allele_sites: true,
    };

    /// Check this configuration once, and hand back the token the loop takes.
    ///
    /// **The refusals are the point of the step, so they are not skippable.**
    /// [`LocusGenotyper::call_locus`] takes a [`RunnableCallingLoopConfig`] and this is its
    /// only constructor, so a configuration this caller will not honour cannot reach a loop
    /// at all — rather than depending on a caller remembering to ask.
    ///
    /// **What it refuses is a value outside its range** — a convergence threshold that is not
    /// a fraction on the frequency scale. Fewer of these than there
    /// were: a pass cap of zero is no longer refused here because it is no longer
    /// *expressible*, held instead by [`NonZeroU32`].
    ///
    /// # Errors
    ///
    /// [`CallingLoopConfigError`], which names which setting and what it was.
    pub fn validate(self) -> Result<RunnableCallingLoopConfig, CallingLoopConfigError> {
        if !(self.convergence_threshold.is_finite()
            && self.convergence_threshold > 0.0
            && self.convergence_threshold <= CONVERGENCE_THRESHOLD_RANGE_MAX)
        {
            return Err(CallingLoopConfigError::ConvergenceThresholdOutOfRange {
                threshold: self.convergence_threshold,
            });
        }
        Ok(RunnableCallingLoopConfig(self))
    }
}

impl Default for CallingLoopConfig {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// A configuration this caller has agreed to run.
///
/// **It carries no state of its own — it is the same configuration with a promise attached**,
/// and the promise is that [`CallingLoopConfig::validate`] accepted it. That constructor is
/// the only one, so a loop handed one of these cannot be running a value out of range, and no
/// implementation has to remember to check.
///
/// The wrapped settings are read straight through, so loop code writes
/// `config.convergence_threshold` as it would on the plain configuration.
#[derive(Copy, Clone, PartialEq, Debug)]
pub struct RunnableCallingLoopConfig(CallingLoopConfig);

impl RunnableCallingLoopConfig {
    #[cfg(test)]
    /// The settings, unwrapped.
    #[inline]
    #[must_use]
    pub fn settings(&self) -> CallingLoopConfig {
        self.0
    }
}

impl std::ops::Deref for RunnableCallingLoopConfig {
    type Target = CallingLoopConfig;

    #[inline]
    fn deref(&self) -> &CallingLoopConfig {
        &self.0
    }
}

impl Default for RunnableCallingLoopConfig {
    /// What ships, which needs no fallible path: that it validates is pinned by
    /// `the_shipped_configuration_is_one_this_caller_will_run`.
    fn default() -> Self {
        Self(CallingLoopConfig::DEFAULT)
    }
}

/// A calling-loop configuration this caller will not run.
///
/// **A configuration is a run's request, not a caller bug**, which is why these are returned
/// rather than asserted — everything else in `calling/` panics, because everything else it
/// refuses is a wiring mistake (`doc/devel/ng/spec/calling_em_loop.md` §8).
///
/// `PartialEq` but not `Eq`: every variant carries the offending `f64` verbatim,
/// including the not-a-number that may be why it was refused.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum CallingLoopConfigError {
    /// `convergence_threshold` is not a fraction on the allele-frequency scale.
    #[error(
        "`convergence_threshold` is a fraction on the allele-frequency scale and must be \
         finite and within (0, {CONVERGENCE_THRESHOLD_RANGE_MAX}], not {threshold}; the \
         loop's movement is already divided by the cohort's chromosomes, so a threshold of 1 \
         stops every locus after one pass and flags it as settled"
    )]
    ConvergenceThresholdOutOfRange { threshold: f64 },
}

/// **One locus, the whole cohort, in and calls out** — the one boundary every way of handling
/// a cohort crosses.
///
/// Everything the alternatives share goes through here: what each sample's reads showed, what
/// the parameter pre-pass froze, which alleles the locus is called over, how the loop is
/// configured, and the worker's scratch. What differs is what happens inside, and the design
/// has three answers to compare (`doc/devel/ng/spec/calling_em_loop.md` §12, question 1):
///
/// - **summarise and condition** — estimate one cohort-wide set of allele frequencies and
///   score each sample against it, subtracting that sample's own contribution back out so its
///   reads cannot count twice. This is the default and what the rest of the design describes.
/// - **score whole assignments** — take one genotype for every sample as a single object and
///   score it under a prior over the whole cohort's allele counts, which needs no such
///   subtraction because it never estimates a frequency. Two of these, differing in the
///   prior.
///
/// **The type parameter is the repeat-tract emission model's own working memory**, carried
/// because the scratch carries it; an implementation is generic over it, since the loop hands
/// it straight to the row builder and never looks inside. It is a parameter rather than an
/// associated type because an associated type does not compile here: an implementation that
/// works for every model constrains it nowhere, which is `error[E0207]`.
///
/// **`candidates` is taken by value**, so that the loop can hand the locus's allele table back
/// inside the [`LocusInference`] without copying it. The loop does not change the table.
pub trait LocusGenotyper<SsrEmissionScratch> {
    /// Call one locus.
    ///
    /// The evidence, the alleles and the parameters must agree with each other — one run-wide
    /// sample order indexes them all, and the evidence's path must match the allele table's
    /// kind. [`LocusEvidence::assert_matches_locus_and_run`] and
    /// [`CallingScratch::prepare_for_locus`] are where those are checked, and an
    /// implementation calls both rather than trusting its caller. **The configuration needs
    /// no such call**: it arrives already checked, because
    /// [`CallingLoopConfig::validate`] is the only way to make the type this takes.
    fn call_locus(
        &self,
        evidence: &LocusEvidence<'_>,
        parameters: &FrozenParameters<'_>,
        candidates: CandidateAlleles,
        config: &RunnableCallingLoopConfig,
        scratch: &mut CallingScratch<SsrEmissionScratch>,
    ) -> LocusInference;

    #[cfg(test)]
    /// Which way of handling the cohort this is, for a run to record beside the genotypes it
    /// produced.
    ///
    /// **This seam exists to compare three answers, and a result that cannot say which one
    /// produced it is not auditable.** The genotype prior carries the same method for the same
    /// reason ([`GenotypePriorModel::name`](crate::calling::genotype_prior::GenotypePriorModel::name)):
    /// the measurement this seam is built for is a difference between arms, and an arm without
    /// a label is a number nobody can act on.
    fn name(&self) -> &'static str;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::{ExpectedAlleleCopies, SampleGenotypeCall};
    use crate::locus_generation::LocusKind;
    use crate::parameter_estimation::Provenance;
    use crate::types::{AlleleId, ContigId, GenomeRegion, Genotype, Phred, Position};

    /// What ships runs, and every value it ships with is the constant that names it.
    ///
    /// **This is the test that would fail if a default and its validation drifted apart**,
    /// which is the failure mode a validated configuration with a `Default` impl always has:
    /// the shipped configuration is the one nobody passes explicitly, so it is the one a
    /// range check is least likely to be tried against.
    #[test]
    fn the_shipped_configuration_is_one_this_caller_will_run() {
        let config = CallingLoopConfig::default();
        assert!(config.validate().is_ok());
        assert_eq!(config, CallingLoopConfig::DEFAULT);
        assert_eq!(*RunnableCallingLoopConfig::default(), config);

        // **Compared against the numbers, not against the constants they came from.**
        // `assert_eq!(field, DEFAULT_X)` is an identity — `Default` read `DEFAULT_X` a
        // moment earlier — so it holds for whatever value the constant is edited to.
        // These are the numbers the design's open questions will move deliberately, and a
        // deliberate move should have to edit a test that states the old value.
        assert_eq!(config.convergence_threshold, 1e-3);
        assert_eq!(config.max_passes.get(), 50);
    }

    /// The convergence threshold's range check refuses every value outside its range.
    ///
    /// **The not-a-number cases are the ones a comparison-only check misses.** `NaN` fails
    /// every ordinary comparison, so a check written as `threshold <= 0.0` lets it through
    /// and the loop's stopping test can then never be satisfied — the locus runs to its pass
    /// cap and is emitted unconverged, with nothing saying why.
    ///
    /// **And the upper bound is not decoration.** The loop's movement is a per-allele change
    /// already divided by the cohort's chromosomes, so it cannot exceed 1: at a threshold of
    /// 1 every locus in the run stops after one pass and is emitted flagged as settled, which
    /// is a whole run of confident wrong claims with nothing failing.
    #[test]
    fn a_value_outside_its_range_is_refused_by_the_check_it_belongs_to() {
        for threshold in [0.0, -1e-3, f64::NAN, f64::INFINITY, 1.0, 0.5, 1e9] {
            let config = CallingLoopConfig {
                convergence_threshold: threshold,
                ..CallingLoopConfig::default()
            };
            assert!(
                matches!(
                    config.validate(),
                    Err(CallingLoopConfigError::ConvergenceThresholdOutOfRange { .. })
                ),
                "a threshold of {threshold} was accepted"
            );
        }
        // The ceiling itself is legal — it is loose, not degenerate.
        let at_the_ceiling = CallingLoopConfig {
            convergence_threshold: CONVERGENCE_THRESHOLD_RANGE_MAX,
            ..CallingLoopConfig::default()
        };
        assert!(at_the_ceiling.validate().is_ok());
    }

    /// The number a refusal carries is the number that was refused, and it reaches the
    /// sentence a run logs.
    ///
    /// **Nothing checked this before.** Every test reaching an `f64`-carrying variant matched
    /// it with `{ .. }`, which reads no payload, so an implementation answering every refusal
    /// with `ConvergenceThresholdOutOfRange { threshold: 0.0 }` passed the whole suite — and
    /// a refusal naming the wrong number sends an operator to the wrong field. `thiserror`
    /// checks that the format string compiles, not that the field it names is the offending
    /// one.
    #[test]
    fn a_refused_value_travels_in_the_error_and_into_its_message() {
        let over_the_ceiling = CallingLoopConfig {
            convergence_threshold: 0.25,
            ..CallingLoopConfig::default()
        };
        let refusal = over_the_ceiling.validate().expect_err("above the ceiling");
        assert_eq!(
            refusal,
            CallingLoopConfigError::ConvergenceThresholdOutOfRange { threshold: 0.25 }
        );
        assert!(refusal.to_string().contains("0.25"), "{refusal}");
    }

    /// A site quality standing in for one the worker computed — this stand-in looks at no
    /// evidence, so it has none to compute one from.
    fn a_worker_written_site_quality() -> Phred {
        Phred::try_new(37.0).expect("a legal quality, and below the site-quality ceiling")
    }

    /// A stand-in implementation, existing only so the seam is exercised by something. It
    /// calls one genotype for every sample and looks at no evidence at all — deliberately not
    /// a caller, so nothing here can be mistaken for a check of one.
    struct EveryoneIsHomozygousReference;

    impl<S> LocusGenotyper<S> for EveryoneIsHomozygousReference {
        fn name(&self) -> &'static str {
            "everyone is homozygous reference (test stand-in)"
        }

        fn call_locus(
            &self,
            evidence: &LocusEvidence<'_>,
            parameters: &FrozenParameters<'_>,
            candidates: CandidateAlleles,
            _config: &RunnableCallingLoopConfig,
            scratch: &mut CallingScratch<S>,
        ) -> LocusInference {
            evidence.assert_matches_locus_and_run(&candidates, parameters);
            let table = crate::calling::GenotypeTable::build(parameters.ploidy(), candidates.len());
            scratch.prepare_for_locus(evidence.sample_count(), &candidates, &table.view());

            let copies = vec![
                f64::from(parameters.ploidy().get()) * evidence.sample_count() as f64,
                0.0,
            ];
            let per_sample = (0..evidence.sample_count())
                .map(|_| SampleGenotypeCall::Called {
                    genotype: Genotype::new(vec![AlleleId::REFERENCE; 2]),
                    genotype_quality: Phred::try_new(30.0).expect("a legal quality"),
                    // This stub calls every sample homozygous reference without reading a
                    // likelihood, so it claims the reads said something rather than
                    // pretending to have checked.
                    reads_were_uninformative: false,
                    genotype_rows: crate::calling::placeholder_genotype_rows(),
                })
                .collect();
            let expected = ExpectedAlleleCopies::new(copies, &candidates);
            LocusInference::new(
                evidence.region(),
                candidates,
                per_sample,
                expected,
                true,
                1,
                Provenance::FittedHere,
                None,
                a_worker_written_site_quality(),
                None,
            )
        }
    }

    /// The seam takes everything an arm needs and is object-safe, so a run can choose one at
    /// run time and record which it chose.
    ///
    /// **Object safety is the property worth pinning.** The design compares three ways of
    /// handling a cohort; if the trait could not be held behind a `Box`, choosing between them
    /// would be a compile-time decision and the comparison would need three binaries.
    ///
    /// **And the configuration it takes cannot be one this caller refused** — the seam takes
    /// the token, and validation is the only way to make one.
    #[test]
    fn the_seam_is_object_safe_and_every_arm_can_name_itself() {
        let arm: Box<dyn LocusGenotyper<()>> = Box::new(EveryoneIsHomozygousReference);
        assert!(!arm.name().is_empty());

        let mut alleles = CandidateAlleles::new(Box::from(b"A".as_slice()), LocusKind::Generic);
        alleles.admit(Box::from(b"T".as_slice()));
        let calibration = [crate::calling::ReadGroupCalibration::unscaled()];
        let inbreeding = [crate::types::InbreedingF::try_new(0.0).expect("legal")];
        let strata = crate::parameter_estimation::joint::stratum_fits::StratumFits::over(
            &[],
            std::collections::BTreeMap::new(),
        );
        let substitution = std::collections::BTreeMap::new();
        let parameters = FrozenParameters::uncontaminated(
            &calibration,
            &inbreeding,
            crate::calling::genotype_prior::SpectrumSeed::new(
                1.0,
                1e-3,
                crate::calling::genotype_prior::SeedRegime::NeutralShape,
            ),
            &strata,
            &substitution,
            crate::types::Ploidy::try_new(2).expect("a diploid"),
        );
        let per_sample = [crate::calling::GenericLocusSample {
            evidence: crate::calling::GenericSampleEvidence::empty(),
            genotype_must_be_missing: false,
        }];
        let region = GenomeRegion {
            contig: ContigId(0),
            start: Position(10),
            end: Position(10),
        };
        let evidence = LocusEvidence::generic(region, &per_sample);
        let mut scratch = CallingScratch::<()>::default();
        let config = CallingLoopConfig::default()
            .validate()
            .expect("the shipped configuration runs");

        let called = arm.call_locus(&evidence, &parameters, alleles, &config, &mut scratch);
        assert_eq!(called.region, region);
        assert_eq!(called.per_sample.len(), 1);
        assert_eq!(called.cohort_expected_copies().copies(), [2.0, 0.0]);

        // The token reads straight through to the settings the loop needs.
        assert_eq!(config.max_passes.get(), DEFAULT_MAX_PASSES);
        assert_eq!(config.settings(), CallingLoopConfig::DEFAULT);
    }
}
