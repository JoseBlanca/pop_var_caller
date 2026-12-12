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
            &RunnableCallingLoopConfig::default(),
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
            &RunnableCallingLoopConfig::default(),
            &mut scratch,
            false,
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
            &RunnableCallingLoopConfig::default(),
            &mut scratch,
            false,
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
        &RunnableCallingLoopConfig::default(),
        &mut scratch,
        false,
    );
    assert!(site.log_likelihoods[0].is_some());
    assert!(site.log_likelihoods[1].is_some());
    assert!(site.log_likelihoods[2].is_none());
    assert!((site.copies_scored - 4.0).abs() < 1e-9);
}

/// **With the run's genetic groups, the first pass's frequency is calling's own loop run with
/// those groups**, each group's copies add up to the cohort's, and the likelihood rows, which no
/// prior reaches, do not move. **A cohort of one group reads the same with the switch on or off**,
/// to the bit, and hands back no group copies.
#[test]
fn the_first_pass_with_groups_reads_calling_s_grouped_loop() {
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
    let first_pass = |parameters: &FrozenParameters<'_>, by_groups| {
        two_allele_site_likelihoods(
            &evidence,
            parameters,
            &alleles,
            &MarginalizedDirichletPrior,
            &RunnableCallingLoopConfig::default(),
            &mut worker_scratch(),
            by_groups,
        )
    };

    let split = run(&groups);
    let grouped = first_pass(&split, true);
    let pooled = first_pass(&split, false);
    let called = shipped_arm().call_locus(
        &evidence,
        &split,
        alleles.clone(),
        &the_loop_everywhere(),
        &mut worker_scratch(),
    );
    let copies = called.cohort_expected_copies().copies();
    assert_eq!(grouped.alternative_copies, copies[1]);
    assert_eq!(grouped.log_likelihoods, pooled.log_likelihoods);
    assert_ne!(
        grouped.alternative_copies, pooled.alternative_copies,
        "the groups move the loop's frequency, or this test compares nothing"
    );
    assert_eq!(grouped.group_copies.len(), 2);
    let alternative_sum: f64 = grouped.group_copies.iter().map(|[copies, _]| copies).sum();
    let chromosome_sum: f64 = grouped
        .group_copies
        .iter()
        .map(|[_, chromosomes]| chromosomes)
        .sum();
    assert!((alternative_sum - grouped.alternative_copies).abs() < 1e-9);
    assert!((chromosome_sum - grouped.copies_scored).abs() < 1e-9);
    assert!(pooled.group_copies.is_empty());

    let one_group = run(&whole_cohort);
    assert_eq!(first_pass(&one_group, true), first_pass(&one_group, false));
    assert!(first_pass(&one_group, true).group_copies.is_empty());
}
