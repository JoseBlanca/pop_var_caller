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
    /// The coefficient sample `run_sample` is called with at `region`, which starts the locus.
    #[must_use]
    pub fn coefficient(&self, run_sample: usize, region: GenomeRegion) -> InbreedingF {
        match self {
            Self::Constant(coefficient) => *coefficient,
            Self::Segments(samples) => {
                let value =
                    samples[run_sample].coefficient_at(region.contig.get(), region.start.get());
                InbreedingF::try_new(value).expect("a segment's coefficient is checked in [0, 1)")
            }
        }
    }
}

/// The source in force for this process's calling, if any.
static ACTIVE: RwLock<Option<Arc<LocalInbreeding>>> = RwLock::new(None);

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
    ACTIVE
        .read()
        .expect("the local-inbreeding lock is never poisoned")
        .clone()
}

/// **The coefficient `run_sample` is called with at the locus starting `region`**: the active
/// source's where one is installed, otherwise `genome_wide`, the parameters file's value.
#[inline]
#[must_use]
pub fn inbreeding_at(
    active: Option<&LocalInbreeding>,
    run_sample: usize,
    region: GenomeRegion,
    genome_wide: InbreedingF,
) -> InbreedingF {
    active.map_or(genome_wide, |source| source.coefficient(run_sample, region))
}
