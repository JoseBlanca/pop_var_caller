//! ng step 4 — the parameters the caller runs on, measured from the cohort's own loci before
//! anything is called.
//!
//! **One route, and it is [`joint`]**: every parameter fitted once, over every sample at the same
//! bounded set of positions — the *census* — so that a position's own allele frequency in the
//! population is a quantity the fit can weigh a genotype against. What comes out is a per-library
//! error rate and mismapped-position rate, the population's allele-frequency curve, each sample's
//! departure from Hardy–Weinberg proportions, each library's contamination, and the repeat-tract
//! slippage numbers per stratum.
//!
//! Design: `doc/devel/ng/spec/parameter_prepass.md` (the shared framing),
//! `parameter_prepass_joint_fit.md` (what the route is), `parameter_prepass_joint_loci.md` (which
//! positions) and `parameter_prepass_joint_records.md` (what is recorded at each).
//!
//! # There used to be a second route, and it was removed on 2026-09-11
//!
//! The **per-sample whole-genome histogram** route folded each sample's every covered position
//! into histograms and fitted from those, one sample at a time. It was never run by any shipped
//! command, and the join that would have handed its results to the caller had no caller outside
//! its own tests. What only it could produce was an inbreeding coefficient read off *which windows
//! of the genome lie in a run of homozygosity* — a local quantity a census cannot support, since a
//! census window holds about a quarter of one heterozygote at the shipped budget.
//!
//! **The coefficient a caller reads is now the per-sample departure from Hardy–Weinberg**, which
//! [`joint::fit`] measures from the census because it is an average over positions rather than a
//! local quantity. That estimator is **circular** — it is measured against a population
//! expectation the same fit produced. Removing the runs estimator gave that up knowingly
//! (`impl_plan/remove_histogram_route.md`, and the measurement behind the decision is
//! `doc/devel/reports/ng_census_inbreeding_budget_2026-09-11.md`).
//!
//! # What sits here rather than in [`joint`]
//!
//! Three things the census route needs that are not the fit, and that calling reads too — so they
//! are shared vocabulary rather than a route's internals:
//!
//! - [`depth_bins`] — the depth ladder a census codes its depths on. Two samples binned under
//!   different edges hold codes that mean different depths, which is why the ladder's digest is
//!   one of the settings a fit refuses on.
//! - [`calibration`] — what a library's own base qualities *claimed*, summed as the loci go past.
//!   A base-quality calibration is fitted from that and the measured error rate together.
//! - [`repeat_strata`] — how a repeat tract's stratum is named: a motif period, the reference's
//!   repeat count, and the library and ploidy that make one fitted set of slippage numbers.
//!
//! And what **every** parameter this step emits carries: where the number came from
//! ([`Provenance`]) and how much data stood behind it ([`Estimate`]).

pub mod calibration;
pub mod depth_bins;
pub mod joint;
pub mod leave_one_out;
pub mod misplacement_table;
pub mod misread_after_runs;
pub(crate) mod progress;
pub mod repeat_strata;

/// Where a parameter came from.
///
/// **Not an error condition.** A rate fitted on 80,000 reads and one borrowed from a
/// neighbouring read group are both usable, and the consumer has to be able to tell
/// them apart — a consumer that treats all four alike is the failure this exists to
/// prevent, because a defaulted error rate is a guess and a fitted one is a
/// measurement.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum Provenance {
    /// Fitted from this sample's own sites, at this grain.
    FittedHere,
    /// Too little data here, so the mean of the sample's other read groups was taken.
    /// Chemistry differs between libraries, which is the whole reason for the
    /// read-group grain, so this is a compromise and is marked as one.
    Borrowed,
    /// Nothing could be fitted and nothing was supplied, so a stated constant was used.
    Defaulted,
    /// The run was given this value rather than fitting it.
    Supplied,
    /// **Set by the base-quality recalibration**, measured on the read group's own reads: the
    /// error-rate scale is 1 because each read was already charged its read group's table when it
    /// was walked (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4). Ranked with
    /// [`Self::FittedHere`]: both are measured on the run's own data.
    Recalibrated,
}

impl Provenance {
    /// The weaker of two warrants — what a value derived from both is entitled to claim.
    ///
    /// **Consumers combine provenances; they do not branch on them** (`spec/read_likelihoods.md`
    /// §4.4). A score resting on one fitted parameter and one borrowed parameter is a borrowed
    /// score, and saying otherwise would launder the weaker of the two — the failure this enum's
    /// own documentation exists to prevent.
    ///
    /// **The order is the ladder this step has always stated**: *fitted here, borrowed from the
    /// sample's other read groups, supplied, defaulted*. So [`Self::FittedHere`] is the strongest
    /// and
    /// [`Self::Defaulted`] the weakest, and **[`Self::Supplied`] sits below [`Self::Borrowed`]**
    /// — a number the run was handed says nothing about this data, where a borrowed one is at
    /// least a measurement of a neighbouring grain.
    ///
    /// *(That last placement is the ladder's, not this method's invention. If a run's supplied
    /// values should outrank a borrowed fit, the ladder is where to change it and this follows.)*
    #[must_use]
    pub fn weaker_of(self, other: Self) -> Self {
        if other.strength() < self.strength() {
            other
        } else {
            self
        }
    }

    /// Where this warrant sits on the ladder — higher is better founded. Private, because the
    /// number is an implementation of [`Self::weaker_of`] and not a quantity to expose.
    fn strength(self) -> u8 {
        match self {
            Self::FittedHere | Self::Recalibrated => 3,
            Self::Borrowed => 2,
            Self::Supplied => 1,
            Self::Defaulted => 0,
        }
    }
}

/// A fitted number with its warrant: what it is, where it came from, and how much data
/// stood behind it.
///
/// Generic over the quantity, so an `Estimate<ErrorRate>` and an `Estimate<InbreedingF>`
/// stay unmixable — the warrant travels without erasing which quantity it is a warrant
/// for.
///
/// **With a standard error where the fit computed one.** These numbers are priors, and calling
/// mixes them into a genotype prior without reading the error. The error is there for the person
/// judging a fit: without it, a number measured from a handful of reads cannot be told apart from
/// one measured from millions (`doc/devel/ng/spec/fit_precision.md` §5.1, which reverses this
/// type's earlier rule of carrying no uncertainty at all).
#[derive(Clone, PartialEq, Debug)]
pub struct Estimate<T> {
    pub value: T,
    pub provenance: Provenance,
    /// Reads for a per-read rate, sites for a per-site one. The unit follows the
    /// quantity, which is why it is not named in the type.
    pub observations: u64,
    /// **How far the value would typically move if the same kind of data were drawn again**, on
    /// the value's own scale. It comes from the curvature of the fit's log-likelihood, or for a
    /// rate counted directly, from the binomial spread of the count; near a bound of the value's
    /// range it is not the spread of a normal distribution.
    ///
    /// `None` where nothing determined the value — no information, a defaulted value or one a
    /// person typed (a number supplied from another run's file keeps that run's error), a value the
    /// fit held at its start; where the data did not place it — not told apart from the fit's other
    /// numbers, or an error wider than the value's whole range; and where the value is one this
    /// design computes no error for: one made of several numbers (a frequency density, a library's
    /// two error rates together) or one computed from other fitted numbers (a sample's genotype
    /// rates). A value that is another under a second name — the inbreeding coefficient is the
    /// homozygote excess — keeps that value's error.
    pub standard_error: Option<f64>,
}

/// The per-base error rate used when none could be fitted and none was supplied.
///
/// **Soft, and the only defaulted parameter of this step.** Chemistry varies far less between runs
/// than biology does between samples, so a stated constant is defensible here in a way it is not
/// for the population's diversity or for inbreeding — which is why a run without those says so
/// rather than inventing them.
///
/// A library that takes this rate also takes a defaulted base-quality calibration, because the two
/// come out of one pass over one set of reads: `RunParameters::assemble` refuses a fitted rate with
/// no accumulator total behind it, and says why.
pub const DEFAULT_ERROR_RATE: f64 = 0.001;

#[cfg(test)]
mod tests {
    use super::*;

    /// **The read-misplacement term's placed-read error is this rate.** The read module keeps
    /// its own copy because it may not import from here (the module graph would gain a cycle);
    /// this is what keeps the two equal.
    #[test]
    fn the_misplacement_terms_placed_read_error_is_the_default_error_rate() {
        assert_eq!(
            crate::read::misplacement::PLACED_ERROR.to_bits(),
            DEFAULT_ERROR_RATE.to_bits()
        );
    }

    /// The four provenances are distinct values. (They are also ranked, by
    /// [`Provenance::weaker_of`]; this test checks only that no two are equal.)
    #[test]
    fn the_four_provenances_are_distinct() {
        let all = [
            Provenance::FittedHere,
            Provenance::Borrowed,
            Provenance::Defaulted,
            Provenance::Supplied,
        ];
        for (index, one) in all.iter().enumerate() {
            for other in &all[index + 1..] {
                assert_ne!(one, other);
            }
        }
    }

    /// An `Estimate` carries the quantity in its type, so the warrant cannot be moved
    /// from one parameter to another by accident.
    #[test]
    fn an_estimate_carries_its_quantity_provenance_and_observation_count() {
        let error_rate = Estimate {
            value: crate::types::ErrorRate::try_new(0.001).unwrap(),
            provenance: Provenance::FittedHere,
            observations: 80_000,
            standard_error: None,
        };

        assert_eq!(error_rate.value.get(), 0.001);
        assert_eq!(error_rate.provenance, Provenance::FittedHere);
        assert_eq!(error_rate.observations, 80_000);
    }
}
