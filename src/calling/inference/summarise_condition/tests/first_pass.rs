use super::*;

// ---- the autozygosity step's first pass: calling's likelihoods and frequency at F = 0 ----

/// Each called sample's natural-log likelihood row, in the run's sample order.
fn rows_of(inference: &LocusInference) -> Vec<Option<Vec<f64>>> {
    inference
        .per_sample
        .iter()
        .map(|call| match call {
            SampleGenotypeCall::Called { genotype_rows, .. } => {
                Some(genotype_rows.log_likelihoods.to_vec())
            }
            SampleGenotypeCall::Missing => None,
        })
        .collect()
}

/// **The first pass reads exactly what calling reads at a two-allele SNP site**, with every
/// coefficient 0: each sample's likelihood row and the cohort's expected copies. It is the same
/// arithmetic up to the end of the frequency loop and stops there, so on an uncontaminated run
/// and on a contaminated one the numbers are calling's to the last bit.
///
/// **Which calling, for which number.** The likelihood rows do not depend on the prior, so they
/// are the shipped calling's, which settles an uncontaminated two-allele site by the exact
/// posterior. The frequency is the frequency loop's at `F = 0` (`local_autozygosity.md` §3.2),
/// which the shipped calling no longer runs at such a site, so it is compared with calling run
/// with the loop everywhere. The first pass runs the loop whatever the configuration's
/// exact-posterior switches say, which the shipped configuration handed to it here checks.
#[test]
fn the_first_pass_reads_calling_s_likelihoods_and_frequency_at_random_mating() {
    let (alleles, _) = generic_locus(1);
    let reference = [observation(0, 0, 8, 4, 4)];
    let mixed = [observation(0, 1, 3, 2, 1), observation(1, 1, 2, 1, 1)];
    let alternative = [observation(0, 2, 1, 1, 0), observation(1, 2, 6, 3, 3)];
    let per_sample = [
        called_sample(&reference),
        called_sample(&mixed),
        called_sample(&alternative),
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 3];
    let inbreeding = [outbred(), outbred(), outbred()];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let batching = SequencingBatches::all_together_over(3, 3);
    let fractions = [contaminated_at(0.05); 3];
    let clean = uncontaminated_run(
        &calibration,
        &inbreeding,
        &strata,
        &NO_SUBSTITUTION_RATES,
        diploid(),
    );
    let dirty = contaminated_run(&calibration, &fractions, &batching, &inbreeding, &strata);
    for parameters in [&clean, &dirty] {
        let mut scratch = worker_scratch();
        let called = shipped_arm().call_locus(
            &evidence,
            parameters,
            alleles.clone(),
            &CallingLoopConfig::default(),
            &mut scratch,
        );
        let mut scratch = worker_scratch();
        let called_by_the_loop = shipped_arm().call_locus(
            &evidence,
            parameters,
            alleles.clone(),
            &the_loop_everywhere(),
            &mut scratch,
        );
        let mut scratch = worker_scratch();
        let site = two_allele_site_likelihoods(
            &evidence,
            parameters,
            &alleles,
            &MarginalizedDirichletPrior,
            &CallingLoopConfig::default(),
            &mut scratch,
        );
        let copies = called_by_the_loop.cohort_expected_copies().copies();
        assert_eq!(site.alternative_copies, copies[1]);
        assert_eq!(site.copies_scored, copies[0] + copies[1]);
        let first_pass_rows: Vec<Option<Vec<f64>>> = site
            .log_likelihoods
            .iter()
            .map(|row| row.map(|values| values.to_vec()))
            .collect();
        assert_eq!(first_pass_rows, rows_of(&called));
        assert_eq!(first_pass_rows, rows_of(&called_by_the_loop));
    }
}

/// **A contaminated run's fraction reaches the first pass's likelihoods.** The sample with one
/// reference read among six alternative reads is, under a 30% fraction drawn from a batch that is
/// mostly reference, much less sure it is not the alternative homozygote: the neighbours' DNA
/// explains the odd read.
#[test]
fn a_fitted_contamination_fraction_moves_the_first_pass_s_likelihoods() {
    let (alleles, _) = generic_locus(1);
    let reference_1 = [observation(0, 0, 10, 5, 5)];
    let reference_2 = [observation(0, 1, 10, 5, 5)];
    let mostly_alternative = [observation(0, 2, 1, 1, 0), observation(1, 2, 6, 3, 3)];
    let per_sample = [
        called_sample(&reference_1),
        called_sample(&reference_2),
        called_sample(&mostly_alternative),
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 3];
    let inbreeding = [outbred(), outbred(), outbred()];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let batching = SequencingBatches::all_together_over(3, 3);
    let fractions = [contaminated_at(0.3); 3];
    let clean = uncontaminated_run(
        &calibration,
        &inbreeding,
        &strata,
        &NO_SUBSTITUTION_RATES,
        diploid(),
    );
    let dirty = contaminated_run(&calibration, &fractions, &batching, &inbreeding, &strata);
    let homozygote_against_heterozygote = |parameters: &FrozenParameters<'_>| {
        let mut scratch = worker_scratch();
        let site = two_allele_site_likelihoods(
            &evidence,
            parameters,
            &alleles,
            &MarginalizedDirichletPrior,
            &CallingLoopConfig::default(),
            &mut scratch,
        );
        let row = site.log_likelihoods[2].expect("every sample is callable here");
        row[2] - row[1]
    };
    let without = homozygote_against_heterozygote(&clean);
    let with = homozygote_against_heterozygote(&dirty);
    assert!(
        with > without + 1.0,
        "a 30% fraction should make one reference read among seven far cheaper for the \
         alternative homozygote: log-ratio {without} without, {with} with"
    );
}

/// **A sample candidate selection ruled out has no row**, and the first pass says so with
/// `None` rather than with a row of zeros that would read as reads saying nothing.
#[test]
fn a_ruled_out_sample_has_no_first_pass_row() {
    let (alleles, _) = generic_locus(1);
    let reference = [observation(0, 0, 8, 4, 4)];
    let alternative = [observation(1, 1, 6, 3, 3)];
    let ruled_out = [observation(0, 2, 2, 1, 1)];
    let per_sample = [
        called_sample(&reference),
        called_sample(&alternative),
        GenericLocusSample {
            evidence: GenericSampleEvidence::new(&ruled_out, 0.0, &[]),
            genotype_must_be_missing: true,
        },
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 3];
    let inbreeding = [outbred(), outbred(), outbred()];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let clean = uncontaminated_run(
        &calibration,
        &inbreeding,
        &strata,
        &NO_SUBSTITUTION_RATES,
        diploid(),
    );
    let mut scratch = worker_scratch();
    let site = two_allele_site_likelihoods(
        &evidence,
        &clean,
        &alleles,
        &MarginalizedDirichletPrior,
        &CallingLoopConfig::default(),
        &mut scratch,
    );
    assert!(site.log_likelihoods[0].is_some());
    assert!(site.log_likelihoods[1].is_some());
    assert!(site.log_likelihoods[2].is_none());
    assert!((site.copies_scored - 4.0).abs() < 1e-9);
}

/// **The first pass compares each sample with the cohort as one group, whatever genetic groups the
/// parameters hold** (owner, 2026-12-14: the switch to the groups' frequency changed nothing on
/// the structured cohort and was dropped). A split cohort reads the same as one group, to the bit.
#[test]
fn the_first_pass_reads_the_cohort_as_one_group_whatever_the_groups() {
    use crate::genetic_groups::GroupMembership;
    let (alleles, _) = generic_locus(1);
    let reference = [observation(0, 0, 8, 4, 4)];
    let mixed = [observation(0, 1, 3, 2, 1), observation(1, 1, 2, 1, 1)];
    let alternative = [observation(0, 2, 1, 1, 0), observation(1, 2, 6, 3, 3)];
    let more = [observation(1, 3, 4, 2, 2)];
    let per_sample = [
        called_sample(&reference),
        called_sample(&mixed),
        called_sample(&alternative),
        called_sample(&more),
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 4];
    let inbreeding = [outbred(); 4];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let groups = GroupMembership::try_new(
        2,
        &[
            vec![1.0, 0.0],
            vec![0.6, 0.4],
            vec![0.0, 1.0],
            vec![0.1, 0.9],
        ],
    )
    .expect("two groups")
    .with_fst_between_groups(&[0.2])
    .expect("one pair");
    let whole_cohort = GroupMembership::whole_cohort();
    let run = |membership| {
        uncontaminated_run(
            &calibration,
            &inbreeding,
            &strata,
            &NO_SUBSTITUTION_RATES,
            diploid(),
        )
        .with_group_membership(membership)
    };
    let first_pass = |parameters: &FrozenParameters<'_>| {
        two_allele_site_likelihoods(
            &evidence,
            parameters,
            &alleles,
            &MarginalizedDirichletPrior,
            &CallingLoopConfig::default(),
            &mut worker_scratch(),
        )
    };
    assert_eq!(first_pass(&run(&groups)), first_pass(&run(&whole_cohort)));
}

/// **The first pass sets every sample's coefficient to 0, whatever the parameters hold**
/// (`local_autozygosity.md` §2): the frequency it hands on is the cohort's under random mating,
/// and the segments are then fitted against it. Parameters whose samples are all at a
/// coefficient of 0.9 give the site the parameters at 0 give, to the bit. (Added by the review
/// of the tests of 2026-12-25: every test here ran the first pass on outbred parameters, so one
/// that read the parameters' coefficients passed.)
#[test]
fn the_first_pass_reads_no_samples_inbreeding_coefficient() {
    let (alleles, _) = generic_locus(1);
    let reference = [observation(0, 0, 8, 4, 4)];
    let mixed = [observation(0, 1, 3, 2, 1), observation(1, 1, 2, 1, 1)];
    let alternative = [observation(0, 2, 1, 1, 0), observation(1, 2, 6, 3, 3)];
    let per_sample = [
        called_sample(&reference),
        called_sample(&mixed),
        called_sample(&alternative),
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 3];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let first_pass_at = |coefficient: f64| {
        let inbreeding = [InbreedingF::try_new(coefficient).expect("a coefficient"); 3];
        let parameters = uncontaminated_run(
            &calibration,
            &inbreeding,
            &strata,
            &NO_SUBSTITUTION_RATES,
            diploid(),
        );
        two_allele_site_likelihoods(
            &evidence,
            &parameters,
            &alleles,
            &MarginalizedDirichletPrior,
            &CallingLoopConfig::default(),
            &mut worker_scratch(),
        )
    };
    let outbred = first_pass_at(0.0);
    assert!(outbred.alternative_copies > 0.0 && outbred.copies_scored > 0.0);
    assert_eq!(first_pass_at(0.9), outbred);
}

/// **Each sample's likelihoods are written under its own place in the run**, also where a sample
/// before it has none.
#[test]
fn the_samples_after_a_ruled_out_one_keep_their_own_first_pass_rows() {
    let (alleles, _) = generic_locus(1);
    let ruled_out = [observation(0, 0, 2, 1, 1)];
    let reference = [observation(0, 1, 8, 4, 4)];
    let alternative = [observation(1, 2, 6, 3, 3)];
    let per_sample = [
        GenericLocusSample {
            evidence: GenericSampleEvidence::new(&ruled_out, 0.0, &[]),
            genotype_must_be_missing: true,
        },
        called_sample(&reference),
        called_sample(&alternative),
    ];
    let evidence = LocusEvidence::generic(locus_region(), &per_sample);
    let calibration = [ReadGroupCalibration::unscaled(); 3];
    let inbreeding = [outbred(); 3];
    let strata = StratumFits::over(&[], std::collections::BTreeMap::new());
    let site = two_allele_site_likelihoods(
        &evidence,
        &uncontaminated_run(
            &calibration,
            &inbreeding,
            &strata,
            &NO_SUBSTITUTION_RATES,
            diploid(),
        ),
        &alleles,
        &MarginalizedDirichletPrior,
        &CallingLoopConfig::default(),
        &mut worker_scratch(),
    );
    let rows = &site.log_likelihoods;
    assert!(rows[0].is_none());
    let reference = rows[1].expect("the second sample's row");
    let alternative = rows[2].expect("the third sample's row");
    assert!(reference[0] > reference[2], "{reference:?}");
    assert!(alternative[2] > alternative[0], "{alternative:?}");
}
