//! The site test on the shapes the census keeps.

use super::*;
use crate::calling::run_parameters::RunParameters;
use crate::parameter_estimation::misplacement_table::{
    IN_PLACE, SitePrior, TOP_MAPQ_PART, class_index, in_one_read_group,
};

/// The defaults' parameters over one sample whose read groups have these calibrations: the seed's
/// bottom rung, nothing contaminated.
fn with_calibrations<R>(
    calibration: &[ReadGroupCalibration],
    f: impl FnOnce(&FrozenParameters<'_>) -> R,
) -> R {
    let inbreeding = [InbreedingF::try_new(0.0).expect("a coefficient")];
    let strata = StratumFits::over(&[], BTreeMap::new());
    let substitution = BTreeMap::new();
    let parameters = FrozenParameters::uncontaminated(
        calibration,
        &inbreeding,
        RunParameters::seed_from_moments(None, None),
        &strata,
        &substitution,
        Ploidy::try_new(2).expect("a diploid"),
    );
    f(&parameters)
}

/// A read group of top MAPQ 60 whose typical error is Phred `phred`.
fn typical(phred: f64) -> ReadGroupAtSites {
    ReadGroupAtSites {
        mapqs: MapqSpan::up_to(60),
        typical_error: crate::float::powf(10.0, -phred / 10.0),
    }
}

/// A site holding `reads`, each entry with its read group's place in the sample.
fn site(reads: Vec<(usize, ClassReads)>) -> FitSite {
    FitSite {
        prior: SitePrior::Shared,
        reads,
        weight: 1.0,
    }
}

/// A site of a sample of one read group.
fn alone(reads: &[ClassReads]) -> FitSite {
    site(in_one_read_group(reads.to_vec()))
}

/// One top-class site of `reference` and `alternative` reads at base error Phred `phred`.
fn top_class(reference: u32, alternative: u32, phred: f64) -> Vec<ClassReads> {
    vec![ClassReads {
        class: class_index(TOP_MAPQ_PART, IN_PLACE),
        reference,
        alternative,
        error: crate::float::powf(10.0, -phred / 10.0),
    }]
}

/// **The probe's shapes give the probe's copies, and the test keeps a site at half a copy or
/// more** (plan §5.11): one sample, one read group of top MAPQ 60, every read in the top class,
/// the defaults' calibration and seed. 20 reference reads and 3 alternative ones are kept at Q30
/// and dropped at Q20; 5 alternative reads are kept down to Q20; 26 and 3 are dropped even at
/// Q30.
#[test]
fn the_probe_shapes_give_the_probe_s_copies() {
    let cases = [
        // (reference, alternative, Phred, expected copies)
        (20, 3, 30.0, 0.76),
        (20, 3, 20.0, 0.003),
        (20, 3, 13.0, 0.0),
        (20, 5, 30.0, 1.00),
        (20, 5, 20.0, 0.99),
        (20, 5, 13.0, 0.03),
        (26, 3, 30.0, 0.05),
        (26, 3, 20.0, 0.0),
        (26, 3, 13.0, 0.0),
    ];
    with_calibrations(&[ReadGroupCalibration::recalibrated()], |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        for (reference, alternative, phred, expected) in cases {
            let reads = top_class(reference, alternative, phred);
            let copies = scorer.alternative_copies(&alone(&reads), &[typical(phred)]);
            assert!(
                (copies - expected).abs() < 0.005,
                "{reference}/{alternative} at Q{phred}: {copies} copies, the probe gave {expected}"
            );
            assert_eq!(
                scorer.carries_the_alternative(&alone(&reads), &[typical(phred)]),
                copies >= 0.5,
                "{reference}/{alternative} at Q{phred}"
            );
        }
    });
}

/// **Reads split over two classes of one MAPQ score as the same reads in one class**: the top
/// class with the mate in place and with it elsewhere are both put at the top MAPQ, and with the
/// tables absent a class is read only through its MAPQ, so the copies agree to rounding.
#[test]
fn reads_split_over_classes_of_one_mapq_score_as_one_class() {
    let error = 1e-3;
    let whole = vec![ClassReads {
        class: class_index(TOP_MAPQ_PART, IN_PLACE),
        reference: 20,
        alternative: 3,
        error,
    }];
    let split = vec![
        ClassReads {
            class: class_index(TOP_MAPQ_PART, IN_PLACE),
            reference: 12,
            alternative: 2,
            error,
        },
        ClassReads {
            class: class_index(TOP_MAPQ_PART, 1),
            reference: 8,
            alternative: 1,
            error,
        },
    ];
    with_calibrations(&[ReadGroupCalibration::recalibrated()], |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        let one = scorer.alternative_copies(&alone(&whole), &[typical(30.0)]);
        let two = scorer.alternative_copies(&alone(&split), &[typical(30.0)]);
        assert!((one - two).abs() < 1e-9, "{one} against {two}");
    });
}

/// **Each read group is scored under its own calibration**, found by its run-wide id: a sample
/// whose read groups are 2 and 0 of a run of three, where read group 2's reads are charged ten
/// times their stated error, keeps a 20/3 site at Q30 in read group 0 and drops it in read
/// group 2.
#[test]
fn a_read_group_is_scored_under_its_own_calibration() {
    let doubted = ReadGroupCalibration {
        scale: 10.0,
        ..ReadGroupCalibration::recalibrated()
    };
    let calibration = [
        ReadGroupCalibration::recalibrated(),
        ReadGroupCalibration::recalibrated(),
        doubted,
    ];
    with_calibrations(&calibration, |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(2), ReadGroupId(0)]);
        let reads = top_class(20, 3, 30.0);
        let both = [typical(30.0); 2];
        let of = |group: usize| site(reads.iter().map(|r| (group, *r)).collect());
        assert!(scorer.carries_the_alternative(&of(1), &both));
        assert!(!scorer.carries_the_alternative(&of(0), &both));
    });
}

/// **A site where the read group shows no alternative read carries none**, and one with no
/// reference read carries two copies.
#[test]
fn one_allele_alone_gives_none_or_two_copies() {
    with_calibrations(&[ReadGroupCalibration::recalibrated()], |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        let none = scorer.alternative_copies(&alone(&top_class(20, 0, 30.0)), &[typical(30.0)]);
        let both = scorer.alternative_copies(&alone(&top_class(0, 20, 30.0)), &[typical(30.0)]);
        assert!(none < 0.01, "{none}");
        assert!(both > 1.99, "{both}");
    });
}

/// **The error-like site the test is for**: 15 reference reads at Q35 and 5 alternative reads at
/// Q10 in one class, which the census keeps as 20 reads at their mean error, about Q16. Scored
/// at the mean, the site keeps the alternative (5 reads of 20 at Q16 carry more than half a
/// copy); with the mean split back over a read group whose typical error is Q35, the five
/// alternative reads are at Q10 again and the site is dropped, as calling drops it.
#[test]
fn an_error_like_site_is_dropped_once_its_mean_error_is_split_back() {
    let q35 = crate::float::powf(10.0, -3.5);
    let q10 = 0.1;
    let mean = (15.0 * q35 + 5.0 * q10) / 20.0;
    let reads = vec![ClassReads {
        class: class_index(TOP_MAPQ_PART, IN_PLACE),
        reference: 15,
        alternative: 5,
        error: mean,
    }];
    let (reference, alternative) = split_class_error(&reads[0], q35);
    assert!((reference - q35).abs() < 1e-15);
    assert!((alternative - q10).abs() < 1e-12, "{alternative}");
    with_calibrations(&[ReadGroupCalibration::recalibrated()], |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        let of_error = |typical_error| {
            [ReadGroupAtSites {
                mapqs: MapqSpan::up_to(60),
                typical_error,
            }]
        };
        let at_the_mean = scorer.alternative_copies(&alone(&reads), &of_error(mean));
        let split = scorer.alternative_copies(&alone(&reads), &of_error(q35));
        assert!(at_the_mean >= 0.5, "{at_the_mean}");
        assert!(split < 0.05, "{split}");
    });
}

/// **The split keeps the class's mean**, never puts the reference reads above it, and leaves a
/// class of one allele, or a class at or under the typical error, at its mean.
#[test]
fn the_split_keeps_the_mean_and_leaves_clean_classes_alone() {
    let class = |reference, alternative, error| ClassReads {
        class: 0,
        reference,
        alternative,
        error,
    };
    let noisy = class(16, 4, 0.01);
    let (reference, alternative) = split_class_error(&noisy, 1e-3);
    assert_eq!(reference, 1e-3);
    assert!((16.0 * reference + 4.0 * alternative - 20.0 * 0.01).abs() < 1e-12);
    let clean = class(10, 10, 5e-4);
    assert_eq!(split_class_error(&clean, 1e-3), (5e-4, 5e-4));
    let alone = class(0, 7, 0.02);
    assert_eq!(split_class_error(&alone, 1e-3), (0.02, 0.02));
    // Two reads of twenty carrying the whole error of a 0.3 mean would be past certain error.
    assert_eq!(split_class_error(&class(18, 2, 0.3), 1e-3).1, 0.75);
}

/// **The typical error is read at the sites four reads in five show the alternative at**, where
/// there are some, and over every site otherwise.
#[test]
fn the_typical_error_is_the_homozygous_sites_median() {
    let class = |reference, alternative, error| ClassReads {
        class: 0,
        reference,
        alternative,
        error,
    };
    let homozygous = [
        alone(&[class(0, 20, 1e-3)]),
        alone(&[class(1, 19, 2e-3)]),
        alone(&[class(0, 18, 3e-3)]),
    ];
    let error_like = [alone(&[class(17, 3, 0.02)]), alone(&[class(16, 4, 0.03)])];
    let all: Vec<FitSite> = homozygous.iter().chain(&error_like).cloned().collect();
    assert_eq!(typical_read_errors(&all, 1), vec![2e-3]);
    assert_eq!(typical_read_errors(&error_like, 1), vec![0.03]);
    assert_eq!(typical_read_errors(&[], 1), vec![1e-3]);
}

/// **Each read group has a typical error of its own, read where the sample is homozygous.** At the
/// second site the second read group shows the alternative alone, and the sample is heterozygous
/// there: its error at that site does not count.
#[test]
fn the_typical_error_is_each_read_group_s_where_the_sample_is_homozygous() {
    let class = |reference, alternative, error| ClassReads {
        class: 0,
        reference,
        alternative,
        error,
    };
    let sites = [
        site(vec![(0, class(0, 9, 1e-3)), (1, class(0, 2, 4e-3))]),
        site(vec![(0, class(6, 2, 2e-2)), (1, class(0, 2, 5e-2))]),
    ];
    assert_eq!(typical_read_errors(&sites, 3), vec![1e-3, 4e-3, 1e-3]);
}

/// **A heterozygote spread over several read groups is one site of one sample.** 9 reference and 8
/// alternative reads in one read group carry one copy of the alternative. Spread over four, the
/// fourth holding three reference reads and no other, the sample still carries it, and as many
/// copies to rounding. That fourth read group's reads alone do not: judged by itself, as it was until
/// 2027-01-02, it lost the site.
#[test]
fn a_site_is_judged_from_the_reads_of_every_read_group() {
    let of = |reference, alternative| top_class(reference, alternative, 30.0)[0];
    let spread = site(vec![
        (0, of(1, 4)),
        (1, of(3, 3)),
        (2, of(2, 1)),
        (3, of(3, 0)),
    ]);
    with_calibrations(&[ReadGroupCalibration::recalibrated(); 4], |parameters| {
        let mut one = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        let whole = one.alternative_copies(&alone(&[of(9, 8)]), &[typical(30.0)]);
        let mut four = CensusSiteScorer::new(parameters, &[0, 1, 2, 3].map(ReadGroupId));
        let typical = [typical(30.0); 4];
        let copies = four.alternative_copies(&spread, &typical);
        assert!((copies - whole).abs() < 1e-9, "{copies} against {whole}");
        assert!(four.carries_the_alternative(&spread, &typical));
        assert!(!four.carries_the_alternative(&site(vec![(3, of(3, 0))]), &typical));
    });
}
