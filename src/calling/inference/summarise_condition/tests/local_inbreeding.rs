use super::*;
use crate::calling::local_inbreeding::segments::SampleSegments;
use crate::calling::local_inbreeding::{LocalInbreeding, with_source_on_this_thread};
use crate::genetic_groups::GroupMembership;

// ---- the windowed inbreeding's per-site coefficient reaches every way a locus is called ----

/// Each sample's coefficient at the locus, one a sample.
const COEFFICIENTS: [f64; 5] = [0.0, 0.6, 0.3, 0.95, 0.1];

/// Segments that give each sample its entry of [`COEFFICIENTS`] over the whole of the locus's
/// contig.
fn segments_at_the_locus() -> LocalInbreeding {
    let contig = u32::try_from(locus_region().contig.get()).expect("a small contig index");
    LocalInbreeding::Segments(Arc::new(
        COEFFICIENTS
            .iter()
            .enumerate()
            .map(|(sample, &coefficient)| SampleSegments {
                sample: format!("plant_{sample}"),
                genome_wide_mixture: 0.5,
                by_contig: std::collections::BTreeMap::from([(contig, vec![(1, coefficient)])]),
                outcome: "segments".to_owned(),
            })
            .collect(),
    ))
}

/// **The per-site coefficient replaces the genome-wide one on every route calling has**: the
/// exact posterior at two alleles, the same grouped, the minor alleles together at three alleles,
/// the same grouped, and the frequency loop at each. On every route, a locus called with the
/// segments over genome-wide coefficients of 0 is the locus called with no segments and the
/// segments' values as the genome-wide coefficients, to the bit. A route that read the parameters
/// file's coefficient somewhere would call with 0 there and fail; the check that the coefficients
/// change the call at all keeps the comparison from passing because they do nothing.
#[test]
fn every_calling_route_takes_the_segments_coefficient_in_place_of_the_genome_wide_one() {
    let calibration = [ReadGroupCalibration::unscaled(); 5];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let at_the_segments: Vec<InbreedingF> = COEFFICIENTS
        .iter()
        .map(|&f| InbreedingF::try_new(f).expect("a coefficient"))
        .collect();
    let outbred_everywhere = [outbred(); 5];
    let groups = GroupMembership::try_new(
        2,
        &[
            vec![1.0, 0.0],
            vec![1.0, 0.0],
            vec![0.5, 0.5],
            vec![0.0, 1.0],
            vec![0.2, 0.8],
        ],
    )
    .expect("two groups")
    .with_fst_between_groups(&[0.1])
    .expect("one pair");
    let whole_cohort = GroupMembership::whole_cohort();

    for alternatives in [1, 2] {
        let (alleles, _) = generic_locus(alternatives);
        // The fourth sample carries the last allele: the third at three alleles.
        let last = u16::try_from(alternatives).expect("a few alleles");
        let reference = [observation(0, 0, 3, 2, 1)];
        let mixed = [observation(0, 1, 1, 1, 0), observation(1, 1, 1, 0, 1)];
        let alternative = [observation(1, 2, 2, 1, 1)];
        let third = [observation(0, 3, 1, 1, 0), observation(last, 3, 1, 0, 1)];
        let thin = [observation(1, 4, 1, 1, 0)];
        let per_sample = [
            called_sample(&reference),
            called_sample(&mixed),
            called_sample(&alternative),
            called_sample(&third),
            called_sample(&thin),
        ];
        let evidence = LocusEvidence::generic(locus_region(), &per_sample);
        for membership in [&whole_cohort, &groups] {
            for (route, config) in [
                ("exact posterior", RunnableCallingLoopConfig::default()),
                ("frequency loop", the_loop_everywhere()),
            ] {
                let call = |inbreeding: &[InbreedingF]| {
                    let parameters = uncontaminated_run(
                        &calibration,
                        inbreeding,
                        &strata,
                        &NO_SUBSTITUTION_RATES,
                        diploid(),
                    )
                    .with_group_membership(membership);
                    shipped_arm().call_locus(
                        &evidence,
                        &parameters,
                        alleles.clone(),
                        &config,
                        &mut worker_scratch(),
                    )
                };
                let label = format!(
                    "{route}, {} alleles, {} group(s)",
                    alternatives + 1,
                    membership.group_count()
                );
                let genome_wide = call(&at_the_segments);
                let outbred_call = call(&outbred_everywhere);
                assert_ne!(
                    genome_wide, outbred_call,
                    "{label}: the coefficients must change the call, or the comparison says nothing"
                );
                let from_segments = with_source_on_this_thread(segments_at_the_locus(), || {
                    call(&outbred_everywhere)
                });
                assert_eq!(from_segments, genome_wide, "{label}");
            }
        }
    }
}
