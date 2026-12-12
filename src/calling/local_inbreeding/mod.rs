//! **A sample's inbreeding coefficient along its genome** (`doc/devel/ng/spec/local_autozygosity.md`).
//!
//! Built, not adopted: nothing here runs unless the environment variable `PVC_AUTOZYGOSITY` is set.
//! [`model`] is the two-state model; [`emission_file`] holds what the first pass over the psps
//! writes; [`segments`] holds what calling reads. The coefficient a locus is called with reaches
//! calling through [`inbreeding_at`], read at the two places calling reads a sample's coefficient
//! (the frequency loop's rows and the final pass's leave-one-out prior).

use std::sync::{Arc, RwLock};

use crate::types::{GenomeRegion, InbreedingF};

pub mod emission_file;
pub mod first_pass;
pub mod model;
pub mod segments;

/// **What a calling run uses in place of each sample's genome-wide coefficient.**
#[derive(Debug, Clone)]
pub enum LocalInbreeding {
    /// One coefficient for every sample at every locus: the first pass, which sets 0 so its
    /// allele frequencies are the cohort's under random mating (spec §3.2).
    Constant(InbreedingF),
    /// Each sample's segments, in the run's sample order.
    Segments(Arc<Vec<segments::SampleSegments>>),
}

impl LocalInbreeding {
    /// The coefficient sample `run_sample` is called with at `region`, which starts the locus;
    /// `genome_wide` is the parameters file's value, which a sample whose coefficient was declared takes;
    /// a sample with no inbred region has no segment and takes its mixture, 0.
    #[must_use]
    pub fn coefficient(
        &self,
        run_sample: usize,
        region: GenomeRegion,
        genome_wide: InbreedingF,
    ) -> InbreedingF {
        match self {
            Self::Constant(coefficient) => *coefficient,
            Self::Segments(samples) => {
                let sample = &samples[run_sample];
                if sample.is_declared() {
                    return genome_wide;
                }
                let value = sample.coefficient_at(region.contig.get(), region.start.get());
                InbreedingF::try_new(value).expect("a segment's coefficient is checked in [0, 1)")
            }
        }
    }
}

/// The source in force for this process's calling, if any.
static ACTIVE: RwLock<Option<Arc<LocalInbreeding>>> = RwLock::new(None);

#[cfg(test)]
thread_local! {
    /// **A source seen by this thread alone, ahead of the process's**, so a unit test can call a
    /// locus under segments without [`install`] reaching every other test running beside it in
    /// the same process. Calling a locus in a test runs on the test's own thread.
    static THIS_THREAD: std::cell::RefCell<Option<Arc<LocalInbreeding>>> =
        const { std::cell::RefCell::new(None) };
}

/// **Run `body` with `source` in force on this thread only** (tests), cleared afterwards even
/// when `body` panics.
#[cfg(test)]
pub(crate) fn with_source_on_this_thread<T>(
    source: LocalInbreeding,
    body: impl FnOnce() -> T,
) -> T {
    struct Clear;
    impl Drop for Clear {
        fn drop(&mut self) {
            THIS_THREAD.with(|own| *own.borrow_mut() = None);
        }
    }
    THIS_THREAD.with(|own| *own.borrow_mut() = Some(Arc::new(source)));
    let _clear = Clear;
    body()
}

/// **Set, or clear with `None`, what calling uses in place of the genome-wide coefficients.**
/// A process calls one pass at a time, so a global is enough; it is read once a locus.
pub fn install(source: Option<LocalInbreeding>) {
    *ACTIVE
        .write()
        .expect("the local-inbreeding lock is never poisoned") = source.map(Arc::new);
}

/// The source in force, read once a locus by the calling functions.
#[must_use]
pub fn active() -> Option<Arc<LocalInbreeding>> {
    #[cfg(test)]
    if let Some(source) = THIS_THREAD.with(|own| own.borrow().clone()) {
        return Some(source);
    }
    ACTIVE
        .read()
        .expect("the local-inbreeding lock is never poisoned")
        .clone()
}

/// **The coefficient `run_sample` is called with at the locus starting `region`**: the active
/// source's where one is installed, otherwise `genome_wide`, the parameters file's value.
///
/// **The per-site coefficient replaces the genome-wide one; it is never applied on top of it**
/// (owner, 2026-12-06; `local_autozygosity.md` §1). The segment's value is already the mixture
/// `P(autozygous | other sites) · 0.99 + P(non-autozygous | other sites) · F_naz`, and the genotype
/// prior is linear in the coefficient, so the prior it gives is
/// `Σ_s P(s | other sites) · P(genotype | s)`. Combining it with `genome_wide` — multiplying the
/// heterozygote branch twice, or taking either the larger or the smaller — would count the
/// sample's inbreeding twice. `genome_wide` (from `fitted_inbreeding_of`) is read only where no
/// source is installed, which is the old estimator's path.
#[inline]
#[must_use]
pub fn inbreeding_at(
    active: Option<&LocalInbreeding>,
    run_sample: usize,
    region: GenomeRegion,
    genome_wide: InbreedingF,
) -> InbreedingF {
    active.map_or(genome_wide, |source| {
        source.coefficient(run_sample, region, genome_wide)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::local_inbreeding::segments::SampleSegments;
    use crate::types::{ContigId, Position};
    use std::collections::BTreeMap;

    fn region(position: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(0),
            start: Position(position),
            end: Position(position),
        }
    }

    /// **The per-site coefficient replaces the genome-wide one and is never combined with it.**
    /// With segments installed, the coefficient at a locus is the segment's whatever the
    /// genome-wide value is: two very different genome-wide values give the same answer, and
    /// that answer is neither their product with the segment's heterozygote share, nor either
    /// one's maximum or minimum with it. Without segments, the genome-wide value is used as it is.
    #[test]
    fn the_per_site_coefficient_replaces_the_genome_wide_one_and_is_never_combined_with_it() {
        let segment = 0.3;
        let source = LocalInbreeding::Segments(Arc::new(vec![SampleSegments {
            sample: "plant".to_owned(),
            genome_wide_mixture: 0.5,
            by_contig: BTreeMap::from([(0, vec![(1, segment)])]),
            outcome: "segments".to_owned(),
        }]));
        for genome_wide in [0.0, 0.95] {
            let genome_wide_f = InbreedingF::try_new(genome_wide).expect("a coefficient");
            let used = inbreeding_at(Some(&source), 0, region(1_000), genome_wide_f).get();
            assert!(
                (used - segment).abs() < 1e-12,
                "genome-wide {genome_wide}: {used}"
            );
            let both_applied = 1.0 - (1.0 - segment) * (1.0 - genome_wide);
            if genome_wide > 0.0 {
                assert!((used - both_applied).abs() > 1e-6);
                assert!((used - genome_wide.max(segment)).abs() > 1e-6);
            }
            let without = inbreeding_at(None, 0, region(1_000), genome_wide_f).get();
            assert_eq!(without, genome_wide);
        }
    }

    /// **A sample whose coefficient was declared takes the parameters file's coefficient**, whatever
    /// it is.
    #[test]
    fn a_declared_sample_takes_the_parameters_files_coefficient() {
        let source = LocalInbreeding::Segments(Arc::new(vec![SampleSegments::without_segments(
            "plant",
            segments::DECLARED,
        )]));
        for genome_wide in [0.0, 0.42, 0.99] {
            let genome_wide_f = InbreedingF::try_new(genome_wide).expect("a coefficient");
            assert_eq!(
                inbreeding_at(Some(&source), 0, region(5), genome_wide_f).get(),
                genome_wide
            );
        }
    }

    /// **A sample with no inbred region is called at 0 everywhere**, whatever the parameters file
    /// fitted for it: the not-inbred state is two independent copies (owner, 2026-12-07).
    #[test]
    fn a_not_inbred_sample_is_called_at_zero_whatever_its_fitted_coefficient() {
        let source = LocalInbreeding::Segments(Arc::new(vec![SampleSegments::without_segments(
            "plant",
            segments::NOT_INBRED,
        )]));
        for genome_wide in [0.0, 0.42, 0.99] {
            let genome_wide_f = InbreedingF::try_new(genome_wide).expect("a coefficient");
            assert_eq!(
                inbreeding_at(Some(&source), 0, region(5), genome_wide_f).get(),
                0.0
            );
        }
    }
}
