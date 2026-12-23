//! The site test on the shapes the census keeps.

use super::*;
use crate::calling::run_parameters::RunParameters;
use crate::parameter_estimation::misplacement_table::{IN_PLACE, TOP_MAPQ_PART, class_index};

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

/// A site of `reads` in a read group of top MAPQ 60 whose typical error is Phred `phred`.
fn at(reads: &[ClassReads], phred: f64) -> CensusSite<'_> {
    CensusSite {
        reads,
        mapqs: MapqSpan::up_to(60),
        typical_error: crate::float::powf(10.0, -phred / 10.0),
    }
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
            let copies = scorer.alternative_copies(ReadGroupId(0), at(&reads, phred));
            assert!(
                (copies - expected).abs() < 0.005,
                "{reference}/{alternative} at Q{phred}: {copies} copies, the probe gave {expected}"
            );
            assert_eq!(
                scorer.carries_the_alternative(ReadGroupId(0), at(&reads, phred)),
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
        let one = scorer.alternative_copies(ReadGroupId(0), at(&whole, 30.0));
        let two = scorer.alternative_copies(ReadGroupId(0), at(&split, 30.0));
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
        assert!(scorer.carries_the_alternative(ReadGroupId(0), at(&reads, 30.0)));
        assert!(!scorer.carries_the_alternative(ReadGroupId(2), at(&reads, 30.0)));
    });
}

/// **A site where the read group shows no alternative read carries none**, and one with no
/// reference read carries two copies.
#[test]
fn one_allele_alone_gives_none_or_two_copies() {
    with_calibrations(&[ReadGroupCalibration::recalibrated()], |parameters| {
        let mut scorer = CensusSiteScorer::new(parameters, &[ReadGroupId(0)]);
        let none = scorer.alternative_copies(ReadGroupId(0), at(&top_class(20, 0, 30.0), 30.0));
        let both = scorer.alternative_copies(ReadGroupId(0), at(&top_class(0, 20, 30.0), 30.0));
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
        let site = |typical_error| CensusSite {
            reads: &reads,
            mapqs: MapqSpan::up_to(60),
            typical_error,
        };
        let at_the_mean = scorer.alternative_copies(ReadGroupId(0), site(mean));
        let split = scorer.alternative_copies(ReadGroupId(0), site(q35));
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
        vec![class(0, 20, 1e-3)],
        vec![class(1, 19, 2e-3)],
        vec![class(0, 18, 3e-3)],
    ];
    let error_like = [vec![class(17, 3, 0.02)], vec![class(16, 4, 0.03)]];
    let all: Vec<&[ClassReads]> = homozygous
        .iter()
        .chain(&error_like)
        .map(Vec::as_slice)
        .collect();
    assert_eq!(typical_read_error(all.iter().copied()), 2e-3);
    let without: Vec<&[ClassReads]> = error_like.iter().map(Vec::as_slice).collect();
    assert_eq!(typical_read_error(without.iter().copied()), 0.03);
    assert_eq!(typical_read_error(std::iter::empty()), 1e-3);
}
