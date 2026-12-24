//! `E[1 − p]` from hand-built census sections (`read_stray_floor_in_census.md` §4.5).

use super::*;
use crate::parameter_estimation::joint::census::{
    AlleleObservation, DepthCode, GenericEvidence, ObservedAllele, PackedDepthCodes,
};

const ERROR: f64 = 1e-3;
const DEPTH: u32 = 30;

/// One read group's section: `DEPTH` reads at every position, of which `alternative[i]` show `C`.
fn section(alternative: &[u32]) -> GenericEvidence {
    let edges = DepthBinEdges::for_census();
    let mut depth = PackedDepthCodes::never_walked(alternative.len());
    let mut observations = Vec::new();
    for (index, &reads) in alternative.iter().enumerate() {
        depth.set(index, DepthCode::Binned(edges.bin_for(DEPTH)));
        if reads > 0 {
            observations.push(AlleleObservation {
                index: index as u32,
                allele: ObservedAllele::C,
                reads: u8::try_from(reads).expect("a count below 256"),
            });
        }
    }
    GenericEvidence::from_parts(depth, observations)
}

/// `E[1 − p]` of a cohort, one read group a sample, every read group at [`ERROR`].
fn measured(sections: &[GenericEvidence], wanted: &[bool]) -> Vec<ReferenceInForeign> {
    let lent: Vec<SampleGenericSections<'_>> = sections
        .iter()
        .enumerate()
        .map(|(s, section)| vec![(ReadGroupId(s as u32), section)])
        .collect();
    let error_rate = (0..sections.len())
        .map(|s| (ReadGroupId(s as u32), ERROR))
        .collect();
    reference_in_foreign_over(
        &lent,
        DepthCap::new(124),
        &DepthBinEdges::for_census(),
        &error_rate,
        wanted,
    )
}

/// **The mean at a sample's alternative homozygotes, computed by hand**: four samples at 30
/// reads a position. Sample 0 is homozygous for the alternative at three positions:
///
/// - one the cohort holds at a frequency of 1/2 (sample 1 homozygous alternative, 2 and 3
///   reference): without sample 0, `(8 · 1/2 − 2) / 6 = 1/3`, so `1 − p` is 2/3;
/// - one at 3/8 (sample 1 heterozygous): `(3 − 2) / 6 = 1/6`, so 5/6;
/// - one every sample is homozygous for the alternative at: `p` is 1, held at `1 − 1/(4N)`, so
///   `1 − p` is 1/16 — near zero, and counted;
///
/// and heterozygous at a fourth and reference at a fifth, neither counted. Sample 1, not asked
/// for, gets the stated 1/3 over no position although it too is homozygous at two positions.
#[test]
fn a_samples_mean_is_the_one_computed_by_hand() {
    let cohort = [
        section(&[30, 30, 30, 15, 0]),
        section(&[30, 15, 30, 0, 0]),
        section(&[0, 0, 30, 0, 0]),
        section(&[0, 0, 30, 0, 0]),
    ];
    let out = measured(&cohort, &[true, false, false, false]);
    let by_hand = (2.0 / 3.0 + 5.0 / 6.0 + 1.0 / 16.0) / 3.0;
    assert_eq!(out[0].positions, 3);
    assert!(
        (out[0].expected - by_hand).abs() < 1e-6,
        "{} against {by_hand}",
        out[0].expected
    );
    for other in &out[1..] {
        assert_eq!(*other, ReferenceInForeign::UNMEASURED);
    }
}

/// **A sample alone, or one with no alternative homozygote, gets the stated 1/3 over no
/// position**: alone there is no one else's frequency to read; a heterozygote is not counted.
#[test]
fn a_lone_sample_or_one_without_a_homozygous_alternative_position_is_unmeasured() {
    let alone = measured(&[section(&[30, 30, 0])], &[true]);
    assert_eq!(alone, vec![ReferenceInForeign::UNMEASURED]);
    assert_eq!(alone[0].expected, 1.0 / 3.0);

    let without = measured(
        &[section(&[15, 0, 0]), section(&[30, 30, 0])],
        &[true, false],
    );
    assert_eq!(without[0], ReferenceInForeign::UNMEASURED);
}

/// **Nothing asked for, nothing measured**: an empty list of wanted samples gives every sample
/// the stated value, whatever its reads.
#[test]
fn no_sample_asked_for_measures_nothing() {
    let out = measured(&[section(&[30]), section(&[0])], &[]);
    assert_eq!(out, vec![ReferenceInForeign::UNMEASURED; 2]);
}

/// **A position's frequency is over the samples with reads there, not over the cohort.** Four
/// samples; at the one position sample 0 and sample 1 are homozygous for the alternative,
/// sample 2 for the reference, and sample 3 has no read. The three samples with reads hold four
/// copies of six, a frequency of 2/3; without sample 0, `(6 · 2/3 − 2) / 4 = 1/2`, so `1 − p`
/// is 1/2. Over all four samples the frequency would be 1/2 and `1 − p` 3/4. (Added by the
/// review of the tests of 2026-12-25: in every other test here every sample has reads at every
/// position.)
#[test]
fn a_sample_without_reads_at_a_position_is_not_counted_in_its_frequency() {
    let without_reads = GenericEvidence::from_parts(PackedDepthCodes::never_walked(1), Vec::new());
    let cohort = [section(&[30]), section(&[30]), section(&[0]), without_reads];
    let out = measured(&cohort, &[true, false, false, false]);
    assert_eq!(out[0].positions, 1);
    assert!(
        (out[0].expected - 0.5).abs() < 1e-6,
        "{} against 1/2",
        out[0].expected
    );
}
