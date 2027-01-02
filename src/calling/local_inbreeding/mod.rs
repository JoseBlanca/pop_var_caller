//! **A sample's inbreeding coefficient along its genome** (`doc/devel/ng/spec/local_autozygosity.md`).
//!
//! `estimate-parameters` estimates the segments after its fits, and `call-from-psps` calls with
//! them when it is given that parameters file at ploidy 2; `--no-inbreeding-segments` calls
//! without them.
//! [`model`] is the two-state model; [`emission_file`] holds what the first pass over the psps
//! writes; [`segments`] holds what calling reads. The coefficient a locus is called with reaches
//! calling in the run's own parameters (`FrozenParameters::local_inbreeding`) and
//! [`inbreeding_at`], read at the two places calling reads a sample's coefficient
//! (the frequency loop's rows and the final pass's leave-one-out prior).

use std::sync::Arc;

use crate::types::{GenomeRegion, InbreedingF};

pub mod emission_file;
pub mod first_pass;
pub mod model;
pub mod segments;

/// **What a calling run uses in place of each sample's genome-wide coefficient**: each sample's
/// segments, in the run's sample order.
#[derive(Debug, Clone)]
pub struct LocalInbreeding(pub Arc<Vec<segments::SampleSegments>>);

impl LocalInbreeding {
    /// The coefficient sample `run_sample` is called with at `region`, which starts the locus;
    /// `genome_wide` is the parameters file's value, which a sample whose coefficient was declared
    /// takes, and so does a sample the decision found not inbred or whose segments it could not
    /// trust (spec §3.6).
    #[must_use]
    pub fn coefficient(
        &self,
        run_sample: usize,
        region: GenomeRegion,
        genome_wide: InbreedingF,
    ) -> InbreedingF {
        let sample = &self.0[run_sample];
        if sample.outcome != segments::SEGMENTS {
            return genome_wide;
        }
        let value = sample.coefficient_at(region.contig.get(), region.start.get());
        InbreedingF::try_new(value).expect("a segment's coefficient is checked in [0, 1)")
    }
}

/// **The coefficient `run_sample` is called with at the locus starting `region`**: the run's
/// segments' where it has them, otherwise `genome_wide`, the parameters file's value (also for a
/// sample the step found not inbred or untrustworthy, or whose coefficient was declared).
///
/// **The per-site coefficient replaces the genome-wide one; it is never applied on top of it**
/// (owner, 2026-12-06; `local_autozygosity.md` §1). The segment's value is already the mixture
/// `P(autozygous | other sites) · 0.99 + P(non-autozygous | other sites) · F_naz`, and the genotype
/// prior is linear in the coefficient, so the prior it gives is
/// `Σ_s P(s | other sites) · P(genotype | s)`. Combining it with `genome_wide` — multiplying the
/// heterozygote branch twice, or taking either the larger or the smaller — would count the
/// sample's inbreeding twice. `genome_wide` (from `fitted_inbreeding_of`) is read only where the
/// sample has no segments: the run has none, or the sample was found not inbred or declared.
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
        let source = LocalInbreeding(Arc::new(vec![SampleSegments {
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
        let source = LocalInbreeding(Arc::new(vec![SampleSegments::without_segments(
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

    /// **A sample with no inbred region, or whose segments cannot be trusted, is called at its
    /// fitted genome-wide coefficient**, as when the step is not run (owner, 2026-12-13 and
    /// 2026-12-14). Called at 0 instead, `inbreeding_sim`'s samples whose inbreeding acts site by
    /// site, with no runs (F 0.25 to 0.75), lost what the fitted coefficient held: at 3x,
    /// homozygotes called heterozygous 1,659 → 8,917. Its F 0.5 and 0.75 samples are the
    /// untrustworthy ones, which stopped the run before 2026-12-14.
    #[test]
    fn a_not_inbred_or_untrustworthy_sample_is_called_at_its_fitted_coefficient() {
        for outcome in [segments::NOT_INBRED, segments::UNTRUSTWORTHY] {
            let source = LocalInbreeding(Arc::new(vec![SampleSegments::without_segments(
                "plant", outcome,
            )]));
            for genome_wide in [0.0, 0.42, 0.99] {
                let genome_wide_f = InbreedingF::try_new(genome_wide).expect("a coefficient");
                assert_eq!(
                    inbreeding_at(Some(&source), 0, region(5), genome_wide_f).get(),
                    genome_wide,
                    "{outcome}"
                );
            }
        }
    }

    /// **A locus that reaches over a segment's end is called with the coefficient where it starts.**
    #[test]
    fn a_locus_takes_the_coefficient_of_its_first_base() {
        let source = LocalInbreeding(Arc::new(vec![SampleSegments {
            sample: "plant".to_owned(),
            genome_wide_mixture: 0.5,
            by_contig: BTreeMap::from([(0, vec![(1, 0.9), (1_001, 0.1)])]),
            outcome: "segments".to_owned(),
        }]));
        let over_the_end = GenomeRegion {
            end: Position(1_010),
            ..region(990)
        };
        let genome_wide = InbreedingF::try_new(0.5).expect("a coefficient");
        let used = inbreeding_at(Some(&source), 0, over_the_end, genome_wide).get();
        assert_eq!(used, 0.9);
    }
}
