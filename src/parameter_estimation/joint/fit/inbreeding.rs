//! **The fit's homozygote excess, offered to calling as each sample's inbreeding coefficient.**
//!
//! It lives beside [`HomozygoteExcess`], in the fit that measures it, because it reads nothing
//! else. The `estimate-parameters` driver calls it through `crate::run`, which re-exports it, and
//! the fit's own tests call it without importing the driver.

use std::collections::BTreeMap;

use super::HomozygoteExcess;
use crate::parameter_estimation::Estimate;
use crate::types::InbreedingF;

/// **The largest coefficient a fitted sample is offered to calling with**: `0.99`, which charges
/// every heterozygote 20 Phred, a gap read evidence can overcome. On 63 tomato accessions over 80
/// regions the fit's homozygote excess exceeds 0.99 in 8 at full depth (up to 0.9933) and in 29
/// thinned to about 3x (up to 0.999995); offered as it is, 0.999995 charges a heterozygote 53
/// Phred, more than a heterozygote's few reads at 3x can pay back. A *supplied*
/// coefficient is not capped here: it reaches calling as given
/// (`spec/calling_priors.md` §7; `impl_plan/calling_prerequisites.md` A2).
pub const FITTED_INBREEDING_CAP: f64 = 0.99;

/// **The inbreeding coefficients this fit measured, by sample name, capped at
/// [`FITTED_INBREEDING_CAP`]** — the middle rung of
/// [`DeclaredInbreeding::of_each_sample_over`](crate::calling::parameters_file::DeclaredInbreeding::of_each_sample_over)'s
/// ladder.
///
/// The quantity is each sample's **homozygote excess**: how much less heterozygous it is than the
/// allele frequencies this same fit produced predict. **That is circular**, and it is the only
/// fitted source there is since the runs-of-homozygosity estimator was removed
/// (`impl_plan/remove_histogram_route.md`).
///
/// **Keyed by name, never by position**, because the run's sample order is the run's and a list
/// joined by order sends one plant's coefficient to another with nothing to notice.
///
/// It takes the fit's `hom_excess` map rather than the whole fit, because that map is all it
/// reads — and a function that took the fit would need one built to be tested at all.
///
/// # The cap, and what the parameters file shows
///
/// An excess above the cap becomes a coefficient of exactly the cap, with the excess's warrant,
/// evidence count and standard error. **The parameters file shows both numbers**: the capped
/// coefficient in `[inbreeding]`, which is what calling reads, and the fit's own excess, uncapped,
/// in the fit's `homozygote_excess` rows. An excess of exactly one, which the coefficient type
/// cannot hold, is capped like any other; the shipped fit does not return it (a golden-section
/// search reports the middle of a bracket strictly inside `[0, 1]`, and a Newton step's target
/// stops half that search's stopping width short of 1, `Coordinate::newton_range` in `joint::fit`).
#[must_use]
pub fn fitted_inbreeding_of(
    hom_excess: &BTreeMap<String, Estimate<HomozygoteExcess>>,
) -> BTreeMap<Box<str>, Estimate<InbreedingF>> {
    hom_excess
        .iter()
        .map(|(sample, excess)| {
            let coefficient = InbreedingF::try_new(excess.value.get().min(FITTED_INBREEDING_CAP))
                .expect("an excess in [0, 1] capped below 1 is a coefficient");
            (
                sample.as_str().into(),
                Estimate {
                    value: coefficient,
                    // **The fit's own warrant travels with the number.** It is `FittedHere`
                    // where the cohort could identify the excess and `Defaulted` at a single
                    // sample, where it comes out zero whatever the truth — and a reader of the
                    // file has to be able to tell those apart.
                    provenance: excess.provenance,
                    observations: excess.observations,
                    // The coefficient is the excess itself below the cap, so its error is the
                    // excess's.
                    standard_error: excess.standard_error,
                },
            )
        })
        .collect()
}

/// **The coefficients offered to calling where the cohort splits into genetic groups**: each
/// sample's measured against its own groups' frequencies at the group fit's markers
/// ([`crate::genetic_groups::inbreeding`]), in place of the homozygote excess, which the pooled
/// frequencies inflate (`cohort_groups_prior.md` §5). A sample the group fit could not measure, and
/// every sample of a cohort with one group, keeps [`fitted_inbreeding_of`]'s.
///
/// `sample_names` is the cohort's sample order, the one the group fit numbers its samples in.
#[must_use]
pub fn fitted_inbreeding_with_groups<'a>(
    hom_excess: &BTreeMap<String, Estimate<HomozygoteExcess>>,
    groups: Option<&crate::genetic_groups::GroupFit>,
    sample_names: impl Iterator<Item = &'a str>,
) -> BTreeMap<Box<str>, Estimate<InbreedingF>> {
    let mut fitted = fitted_inbreeding_of(hom_excess);
    let Some(fit) = groups else {
        return fitted;
    };
    let crate::genetic_groups::GroupOutcome::Groups { inbreeding, .. } = &fit.outcome else {
        return fitted;
    };
    for (name, measured) in sample_names.zip(inbreeding) {
        if let Some(measured) = measured {
            fitted.insert(
                name.into(),
                Estimate {
                    value: InbreedingF::try_new(measured.coefficient.min(FITTED_INBREEDING_CAP))
                        .expect("a coefficient in [0, 0.99]"),
                    provenance: crate::parameter_estimation::Provenance::FittedHere,
                    // The group markers its reads covered: positions, as the excess counts.
                    observations: measured.markers_with_reads as u64,
                    standard_error: None,
                },
            );
        }
    }
    fitted
}

#[cfg(test)]
mod tests {
    //! **What the fit's homozygote excess becomes when it is offered as a coefficient.**

    use super::*;
    use crate::parameter_estimation::Provenance;

    fn excess(value: f64, provenance: Provenance) -> Estimate<HomozygoteExcess> {
        Estimate {
            value: HomozygoteExcess::try_new(value).expect("a fraction in [0, 1]"),
            provenance,
            observations: 1_806,
            standard_error: None,
        }
    }

    /// **The fit's own warrant travels with its number, and the two warrants it produces mean
    /// different things to a reader.** `FittedHere` is *this cohort identified it*; `Defaulted` is
    /// what a single-sample fit returns, where the excess comes out zero whatever the truth
    /// because one genome's totals cannot identify it. A conversion that stamped everything
    /// `FittedHere` would tell a one-sample run it had measured its plant.
    #[test]
    fn the_fits_warrant_and_evidence_count_travel_with_the_coefficient() {
        let hom_excess: BTreeMap<String, Estimate<HomozygoteExcess>> = [
            (
                "identified".to_string(),
                excess(0.78, Provenance::FittedHere),
            ),
            ("one_sample".to_string(), excess(0.0, Provenance::Defaulted)),
        ]
        .into_iter()
        .collect();
        let mut hom_excess = hom_excess;
        hom_excess
            .get_mut("identified")
            .expect("inserted above")
            .standard_error = Some(0.031);

        let coefficients = fitted_inbreeding_of(&hom_excess);

        assert_eq!(coefficients.len(), 2);
        let identified = &coefficients["identified"];
        assert!((identified.value.get() - 0.78).abs() < 1e-15);
        assert_eq!(identified.provenance, Provenance::FittedHere);
        assert_eq!(identified.observations, 1_806);
        // The coefficient is the excess, so it keeps the excess's error, and an excess with none
        // stays without one.
        assert_eq!(identified.standard_error, Some(0.031));
        assert_eq!(coefficients["one_sample"].provenance, Provenance::Defaulted);
        assert_eq!(coefficients["one_sample"].standard_error, None);
    }

    /// **The cap: an excess above 0.99 is offered to calling at 0.99, and one at or below it as
    /// measured.** 0.99999 is what the fit gives the most inbred tomato lines; at 1, the type's
    /// excluded end, the sample still gets a coefficient rather than none — before the cap it was
    /// left out and fell to the default, 0, the opposite of what was measured. **Its neighbour keeps
    /// its own number**, so one capped sample does not move the others.
    #[test]
    fn an_excess_above_the_cap_becomes_the_cap_and_one_below_it_is_kept() {
        let hom_excess: BTreeMap<String, Estimate<HomozygoteExcess>> = [
            ("at_one".to_string(), excess(1.0, Provenance::FittedHere)),
            (
                "inbred_line".to_string(),
                excess(0.999_99, Provenance::FittedHere),
            ),
            (
                "at_the_cap".to_string(),
                excess(0.99, Provenance::FittedHere),
            ),
            ("ordinary".to_string(), excess(0.42, Provenance::FittedHere)),
        ]
        .into_iter()
        .collect();

        let coefficients = fitted_inbreeding_of(&hom_excess);

        assert_eq!(coefficients.len(), 4);
        for capped in ["at_one", "inbred_line", "at_the_cap"] {
            assert_eq!(
                coefficients[capped].value.get(),
                FITTED_INBREEDING_CAP,
                "{capped}"
            );
            assert_eq!(coefficients[capped].provenance, Provenance::FittedHere);
            assert_eq!(coefficients[capped].observations, 1_806);
        }
        assert!((coefficients["ordinary"].value.get() - 0.42).abs() < 1e-15);
    }
}
