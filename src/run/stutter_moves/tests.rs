//! What each sample's shares have to follow: the listed alleles, the read group's own stutter, the
//! sample's own alternatives and nothing else. The numbers expected are written out from the
//! fit's three numbers, not read back from the read model.

use std::num::NonZeroU32;

use super::*;
use crate::calling::allele_candidates::SelectionVerdict;
use crate::calling::genotype_prior::{SeedRegime, SpectrumSeed};
use crate::calling::likelihood::stutter_rates::PART_REPEAT_SHARE_OF_WHOLE;
use crate::calling::{
    CandidateAlleles, ExpectedAlleleCopies, ReadGroupCalibration, RepeatTractProvenance,
    SampleGenotypeCall,
};
use crate::cohort_observation::{AlleleSupport, SupportedAllele};
use crate::locus_generation::{FlankDeletion, LocusKind, SsrBundleDetail, SsrDetail};
use crate::parameter_estimation::joint::census::Stratum;
use crate::parameter_estimation::joint::slippage_curve::{LevelSource, ShareSource};
use crate::parameter_estimation::joint::ssr_fit::{
    LevelProvenance, ShareProvenance, SharesProvenance, Slippage,
};
use crate::parameter_estimation::joint::stratum_fits::{
    AlleleLengthVariationRung, StratumFits, StratumRowsOfAFile, StutterMultiplier,
};
use crate::read_phase::record_reads::RecordReadAlleles;
use crate::region_typing::reference_runs::ReferenceRun;
use crate::region_typing::run_parse::{RunParse, parse_into_runs};
use crate::run::records::evidence_for_output;
use crate::types::{
    AlleleId, ContigId, GenomeRegion, Genotype, InbreedingF, Phred, Ploidy, Position,
};
use crate::vcf::assemble_record;
use crate::window_coverage::WindowCoverage;

/// Three-quarters of the slips lose a repeat, and one in ten goes on to a further step.
const SHORTER: f64 = 0.75;
const FALL_OFF: f64 = 0.1;

/// Of a molecule's reads, the share that shows its own length, one repeat fewer, one more — from
/// the fit's `level`.
fn own_length(level: f64) -> f64 {
    1.0 - level * (1.0 + PART_REPEAT_SHARE_OF_WHOLE)
}
fn one_shorter(level: f64) -> f64 {
    level * SHORTER * (1.0 - FALL_OFF)
}
fn one_longer(level: f64) -> f64 {
    level * (1.0 - SHORTER) * (1.0 - FALL_OFF)
}

/// Two parts in a thousand: the ladder's last rungs, which the closed forms above leave out, and
/// the rounding of a share to 1 in 65,535.
#[track_caller]
fn assert_near(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() < 2e-3,
        "{got} where {expected} was expected"
    );
}

fn motif(bases: &[u8]) -> Motif {
    Motif::new(bases).expect("a motif")
}

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("a diploid")
}

/// Fits in which every repeat of `period` from 1 to 40 copies slips at `level` in every one of
/// `read_groups` groups.
fn fits(period: u8, level: f64, read_groups: u32) -> StratumFits {
    fits_by_copies(period, |_| level, read_groups)
}

/// The same with a level of its own for each number of copies.
fn fits_by_copies(period: u8, level: impl Fn(u64) -> f64, read_groups: u32) -> StratumFits {
    let share = |source| ShareProvenance {
        source,
        reach: None,
    };
    let rows = (1..=40).map(|copies| StratumRowsOfAFile {
        stratum: Stratum {
            period,
            reference_repeats: copies,
        },
        slippage: vec![Some(Slippage {
            level: level(copies),
            shorter_share: SHORTER,
            fall_off: FALL_OFF,
        })],
        level_provenance: vec![Some(LevelProvenance {
            source: LevelSource::Cell,
            reach: None,
            slipped_reads: Some(400.0),
        })],
        shares_provenance: vec![Some(SharesProvenance {
            slipped_reads: Some(400.0),
            shorter_share: share(ShareSource::Stratum),
            fall_off: share(ShareSource::Stratum),
        })],
    });
    let one_slippage_group = (0..read_groups)
        .map(|group| (ReadGroupId(group), 0))
        .collect();
    StratumFits::over(&[], one_slippage_group).with_rows_of_a_file(rows, BTreeMap::new())
}

/// The same fits with a read group's own multiplier at one motif length.
fn with_multiplier(fits: StratumFits, read_group: u32, period: u8, value: f64) -> StratumFits {
    fits.with_stutter_multipliers(BTreeMap::from([(
        (ReadGroupId(read_group), period),
        StutterMultiplier {
            value,
            standard_error: Some(0.1),
            slipped_reads: Some(400.0),
            provenance: Provenance::FittedHere,
        },
    )]))
}

/// One sample: its genotype, and its reads as `(allele of the merge's table, read group, reads)`.
struct Sample {
    genotype: [u16; 2],
    reads: Vec<(usize, u32, u32)>,
}

fn sample(genotype: [u16; 2], reads: &[(usize, u32, u32)]) -> Sample {
    Sample {
        genotype,
        reads: reads.to_vec(),
    }
}

/// The shares at one STR record. The merge saw the sequences of `shown`; the first `candidates` of
/// them are the alleles the locus is called over, and the rest were dropped.
struct Locus {
    kind: LocusKind,
    shown: Vec<Vec<u8>>,
    candidates: usize,
}

impl Locus {
    /// A repeat of `unit` whose alleles hold `copies` copies each, the reference first.
    fn segment(unit: &[u8], copies: &[usize]) -> Self {
        let shown: Vec<Vec<u8>> = copies.iter().map(|&copies| unit.repeat(copies)).collect();
        Self {
            kind: LocusKind::Ssr(SsrDetail {
                motif: motif(unit),
                left_flank: Box::from(&b"CATCATCATC"[..]),
                right_flank: Box::from(&b"CTACTACTAC"[..]),
            }),
            candidates: shown.len(),
            shown,
        }
    }

    /// The same, with one more sequence the reads showed that is no candidate.
    fn and_dropped(mut self, bases: &[u8]) -> Self {
        self.shown.push(bases.to_vec());
        self
    }

    fn shares(&self, fits: &StratumFits, samples: &[Sample]) -> Vec<StutterShares> {
        let mut table =
            CandidateAlleles::new(self.shown[0].clone().into_boxed_slice(), self.kind.clone());
        let mut remap = AlleleRemap::with_all_dropped(self.shown.len());
        remap.admit(0, AlleleId(0));
        for (index, bases) in self.shown[..self.candidates].iter().enumerate().skip(1) {
            remap.admit(index, table.admit(bases.clone().into_boxed_slice()));
        }
        let genotypes = GenotypeTable::build(diploid(), table.len());
        let counts: Vec<&[u32]> = genotypes
            .view()
            .genotype_allele_counts()
            .chunks(table.len())
            .collect();
        let per_sample = samples
            .iter()
            .map(|sample| {
                let mut own = vec![0; table.len()];
                for &allele in &sample.genotype {
                    own[usize::from(allele)] += 1;
                }
                SampleGenotypeCall::Called {
                    genotype: Genotype::new(sample.genotype.map(AlleleId).to_vec()),
                    genotype_quality: Phred::try_new(60.0).expect("a quality"),
                    reads_were_uninformative: false,
                    genotype_rows: GenotypeRows {
                        ploidy: diploid(),
                        log_likelihoods: counts
                            .iter()
                            .map(|counts| if **counts == own[..] { 0.0 } else { -10.0 })
                            .collect(),
                        posteriors: counts
                            .iter()
                            .map(|counts| f64::from(u8::from(**counts == own[..])))
                            .collect(),
                    },
                }
            })
            .collect();
        let region = GenomeRegion {
            contig: ContigId(0),
            start: Position(100),
            end: Position(99 + self.shown[0].len() as u64),
        };
        let copies = ExpectedAlleleCopies::new(vec![1.0; table.len()], &table);
        let locus = LocusInference::new(
            region,
            table,
            per_sample,
            copies,
            true,
            1,
            Provenance::FittedHere,
            Some(RepeatTractProvenance::new(
                AlleleLengthVariationRung::StatedFlat,
                0,
                0,
                0,
                0,
                false,
            )),
            Phred::try_new(60.0).expect("a quality"),
            None,
        );
        let observation = CohortObservation {
            allele_flank_deletions: Vec::new(),
            region,
            alleles: self
                .shown
                .iter()
                .map(|bases| bases.clone().into_boxed_slice())
                .collect(),
            window_coverage: vec![WindowCoverage::absent(); samples.len()],
            per_sample: samples
                .iter()
                .enumerate()
                .map(|(index, sample)| SampleSupport {
                    shared_differences: Vec::new(),
                    sample: index,
                    supported: sample
                        .reads
                        .iter()
                        .map(|&(allele, read_group, num_reads)| SupportedAllele {
                            allele,
                            read_group: ReadGroupId(read_group),
                            support: AlleleSupport {
                                num_reads,
                                ..AlleleSupport::default()
                            },
                            classes: crate::read::read_class::ReadClassSplit::none(),
                        })
                        .collect(),
                    partials: Vec::new(),
                    reads_without_observation: 0,
                    reads_removed_as_evidence: 0,
                    reads_composed_across_records: 0,
                })
                .collect(),
            kind: self.kind.clone(),
        };
        let evidence = evidence_for_output(
            &locus,
            &observation,
            &remap,
            &[],
            SelectionVerdict::Selected,
            None,
            None,
            0.0,
        );
        let record = assemble_record(&locus, evidence, RecordReadAlleles::default());

        let calibration = vec![ReadGroupCalibration::unscaled(); 2];
        let inbreeding = vec![InbreedingF::try_new(0.0).expect("outbred"); samples.len()];
        let no_rates = BTreeMap::new();
        let parameters = FrozenParameters::uncontaminated(
            &calibration,
            &inbreeding,
            SpectrumSeed::new(1.0, 1e-3, SeedRegime::NeutralShape),
            fits,
            &no_rates,
            diploid(),
        );
        let repeat_counts: Vec<NonZeroU32>;
        let parses: Vec<RunParse>;
        let repeats = match &self.kind {
            LocusKind::Ssr(detail) => {
                let period = usize::from(detail.motif.ssr_period().get());
                repeat_counts = self.shown[..self.candidates]
                    .iter()
                    .map(|bases| NonZeroU32::new((bases.len() / period) as u32).expect("a repeat"))
                    .collect();
                SsrLocusShape::Segment {
                    detail,
                    candidate_repeat_counts: &repeat_counts,
                }
            }
            LocusKind::SsrBundle(detail) => {
                parses = self.shown[..self.candidates]
                    .iter()
                    .map(|bases| parse_into_runs(bases, &self.shown[0], &detail.runs))
                    .collect();
                SsrLocusShape::Bundle {
                    detail,
                    candidate_parses: &parses,
                }
            }
            LocusKind::Generic => panic!("these fixtures are repeats"),
        };
        stutter_shares_of_the_record(&record, &locus, repeats, &observation, &remap, &parameters)
    }
}

/// **The defect's own record**: 18 `G`s against 17. A fifth of an 18-`G` molecule's reads slip;
/// the ones that lose a `G` are counted as the alternative, and the ones that gain one are
/// counted nowhere.
#[test]
fn a_reads_slip_counts_only_where_it_lands_on_a_listed_allele() {
    let shares = Locus::segment(b"G", &[18, 17]).shares(
        &fits(1, 0.2, 1),
        &[
            sample([0, 0], &[(0, 0, 24), (1, 0, 4)]),
            sample([0, 1], &[(0, 0, 10), (1, 0, 10)]),
        ],
    );

    let (own, shorter, longer) = (own_length(0.2), one_shorter(0.2), one_longer(0.2));
    for shares in &shares {
        assert_near(shares.reference_as_alternative(), shorter / (own + shorter));
        assert_near(shares.alternative_as_reference(), longer / (own + longer));
    }
    // The two are far apart: 146 reads in 1,000 one way and 54 the other.
    assert!(shares[0].reference_as_alternative() > 2.5 * shares[0].alternative_as_reference());
}

/// **Each allele's reads slip as often as a repeat of its own length does**, not of the
/// reference's: the fit has 18 copies slipping four times as often as 17.
#[test]
fn each_molecule_slips_at_the_rate_of_its_own_length() {
    let level = |copies| if copies == 18 { 0.2 } else { 0.05 };
    let shares = Locus::segment(b"G", &[18, 17]).shares(
        &fits_by_copies(1, level, 1),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    assert_near(
        shares[0].reference_as_alternative(),
        one_shorter(0.2) / (own_length(0.2) + one_shorter(0.2)),
    );
    assert_near(
        shares[0].alternative_as_reference(),
        one_longer(0.05) / (own_length(0.05) + one_longer(0.05)),
    );
}

/// **With both neighbours listed, both kinds of slip count**, and a gain and a loss of the same
/// repeat are pooled as the filter pools the reads.
#[test]
fn the_reference_loses_reads_to_every_listed_alternative() {
    let shares = Locus::segment(b"G", &[18, 17, 19]).shares(
        &fits(1, 0.2, 1),
        &[
            sample([0, 1], &[(0, 0, 10), (1, 0, 10)]),
            sample([0, 2], &[(0, 0, 10), (2, 0, 10)]),
        ],
    );

    let (own, shorter, longer) = (own_length(0.2), one_shorter(0.2), one_longer(0.2));
    assert_near(
        shares[0].reference_as_alternative(),
        (shorter + longer) / (own + shorter + longer),
    );
    // A sample's alternative molecules are the ones its genotype holds. One `G` short of the
    // reference, a read reaches it by a gain; one past it, by a loss. The other alternative is two
    // steps away.
    assert_near(
        shares[0].alternative_as_reference(),
        longer / (own + longer * (1.0 + FALL_OFF)),
    );
    assert_near(
        shares[1].alternative_as_reference(),
        shorter / (own + shorter * (1.0 + FALL_OFF)),
    );
}

/// **An alternative no slip reaches moves nothing**, however much the repeat stutters: at ten
/// repeats' distance a read of either allele is that allele's or is counted nowhere.
#[test]
fn a_far_allele_exchanges_no_reads_with_the_reference() {
    let shares = Locus::segment(b"AC", &[20, 10]).shares(
        &fits(2, 0.2, 1),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    assert_eq!(shares, vec![]);
}

/// **A substitution inside the repeat is no stutter**: both alleles have the reference's length,
/// so no slip turns one into the other, and the record keeps the score it had.
#[test]
fn a_substitution_inside_a_repeat_has_no_shares() {
    let mut locus = Locus::segment(b"AC", &[8, 8]);
    locus.shown[1][7] = b'T';
    let shares = locus.shares(
        &fits(2, 0.2, 1),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    assert_eq!(shares, vec![]);
}

/// **Where the fit says a repeat does not stutter, there are no shares.**
#[test]
fn a_repeat_that_does_not_stutter_has_no_shares() {
    let shares = Locus::segment(b"G", &[18, 17]).shares(
        &fits(1, 0.0, 1),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    assert_eq!(shares, vec![]);
}

/// **A class nothing was fitted for takes the constants its genotypes were called under**
/// (`StutterModel::hipstr_shipped`: 5 reads in 100 lose a repeat and 5 gain one).
#[test]
fn a_class_with_no_fit_takes_the_constants_calling_takes() {
    let shares = Locus::segment(b"AAC", &[8, 7]).shares(
        // A fit of another motif length.
        &fits(1, 0.2, 1),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    let (own, one_step) = (1.0 - 0.12, 0.05 * 0.95);
    assert_near(
        shares[0].reference_as_alternative(),
        one_step / (own + one_step),
    );
    assert_near(
        shares[0].alternative_as_reference(),
        one_step / (own + one_step),
    );
}

/// **A read group's own multiplier counts**, as it does in the genotypes: this library slips three
/// times as often as its class.
#[test]
fn a_read_groups_multiplier_reaches_its_shares() {
    let shares = Locus::segment(b"G", &[18, 17]).shares(
        &with_multiplier(fits(1, 0.05, 1), 0, 1, 3.0),
        &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])],
    );
    let level = crate::parameter_estimation::joint::ssr_fit::read_group_level(0.05, 3.0);
    let (own, shorter) = (own_length(level), one_shorter(level));
    assert!(
        level > 0.12,
        "the multiplier barely moved the level: {level}"
    );
    assert_near(
        shares[0].reference_as_alternative(),
        shorter / (own + shorter),
    );
}

/// **A sample of two libraries takes both, by the reads each put in `AD`.** The noisy library's
/// reads are a quarter of the sample's here; a dropped length's reads, all of them the quiet
/// library's, are in no count and weigh nothing.
#[test]
fn a_sample_of_two_read_groups_is_weighted_by_their_counted_reads() {
    let shares = Locus::segment(b"G", &[18, 17])
        .and_dropped(b"GGGGGGGGGG")
        .shares(
            &with_multiplier(fits(1, 0.05, 2), 1, 1, 4.0),
            &[
                sample(
                    [0, 1],
                    &[(0, 0, 12), (1, 0, 3), (0, 1, 3), (1, 1, 2), (2, 0, 90)],
                ),
                sample([0, 1], &[(0, 0, 12), (1, 0, 3)]),
                sample([0, 1], &[(0, 1, 12), (1, 1, 3)]),
            ],
        );
    let (both, quiet, noisy) = (
        shares[0].reference_as_alternative(),
        shares[1].reference_as_alternative(),
        shares[2].reference_as_alternative(),
    );
    assert!(noisy > 3.0 * quiet, "{noisy} against {quiet}");
    assert!((both - (0.75 * quiet + 0.25 * noisy)).abs() < 1e-4);
}

/// **A sample no read of which is counted has none to move.**
#[test]
fn a_sample_with_no_counted_read_has_no_shares() {
    let shares = Locus::segment(b"G", &[18, 17])
        .and_dropped(b"GGGGGGGGGG")
        .shares(
            &fits(1, 0.2, 1),
            &[
                sample([0, 1], &[(0, 0, 10), (1, 0, 10)]),
                sample([0, 0], &[(2, 0, 5)]),
                sample([0, 0], &[]),
            ],
        );
    assert_ne!(shares[0], StutterShares::NONE);
    assert_eq!(shares[1..], [StutterShares::NONE; 2]);
}

/// **An alternative the record drops takes no reads**: nobody is called with 19 `G`s, so the
/// column is gone from `AD` and a gained `G` is counted nowhere.
#[test]
fn an_alternative_nobody_is_called_with_is_not_one_the_reads_can_land_on() {
    let fits = fits(1, 0.2, 1);
    let samples = [sample([0, 1], &[(0, 0, 10), (1, 0, 10), (2, 0, 2)])];
    let with_a_dropped_alternative = Locus::segment(b"G", &[18, 17, 19]).shares(&fits, &samples);
    let without =
        Locus::segment(b"G", &[18, 17]).shares(&fits, &[sample([0, 1], &[(0, 0, 10), (1, 0, 10)])]);
    assert_eq!(with_a_dropped_alternative, without);
}

/// **A sample that holds no alternative is told what the cohort's alternatives would lose**, so
/// that the stories in which it does hold one are scored against something.
#[test]
fn a_homozygous_reference_sample_takes_the_cohorts_alternatives() {
    let shares = Locus::segment(b"G", &[18, 17]).shares(
        &fits(1, 0.2, 1),
        &[sample([0, 0], &[(0, 0, 20)]), sample([1, 1], &[(1, 0, 20)])],
    );
    assert_eq!(shares[0], shares[1]);
    assert!(shares[0].alternative_as_reference() > 0.04);
}

/// **An STR bundle's runs each stutter as their own motif does**: two runs, the alternative one
/// copy short in one or in the other. The first run's motif is fitted and the second's is not.
#[test]
fn a_bundles_shares_come_from_the_run_that_differs() {
    let bundle = |reference: &[u8], alternative: &[u8]| Locus {
        kind: LocusKind::SsrBundle(SsrBundleDetail {
            left_flank: Box::from(&b"CATCATCATC"[..]),
            right_flank: Box::from(&b"CTACTACTAC"[..]),
            runs: vec![
                ReferenceRun::new(0, 12, motif(b"G")).expect("a run"),
                ReferenceRun::new(12, 16, motif(b"AC")).expect("a run"),
            ]
            .into(),
        }),
        shown: vec![reference.to_vec(), alternative.to_vec()],
        candidates: 2,
    };
    let of_copies = |g: usize, ac: usize| [b"G".repeat(g), b"AC".repeat(ac)].concat();
    // Only the one-base motif is fitted.
    let fits = fits(1, 0.2, 1);
    let samples = [sample([0, 1], &[(0, 0, 10), (1, 0, 10)])];

    let in_the_noisy_run = bundle(&of_copies(12, 8), &of_copies(11, 8)).shares(&fits, &samples);
    let (own, shorter) = (own_length(0.2), one_shorter(0.2));
    assert_near(
        in_the_noisy_run[0].reference_as_alternative(),
        shorter / (own + shorter),
    );

    // The two-base run has no fit here, so its slips are the constants': 5 in 100 each way.
    let in_the_other_run = bundle(&of_copies(12, 8), &of_copies(12, 7)).shares(&fits, &samples);
    let (own, one_step) = (1.0 - 0.12, 0.05 * 0.95);
    assert_near(
        in_the_other_run[0].reference_as_alternative(),
        one_step / (own + one_step),
    );
}

/// **An allele that deletes flank bases is compared as calling compares it**, over the flank it
/// deletes: a read of the reference that lost a repeat is not one that also lost the flank.
#[test]
fn an_allele_deleting_flank_bases_takes_no_stutter_from_the_reference() {
    let locus = Locus::segment(b"G", &[18, 17]);
    let LocusKind::Ssr(detail) = &locus.kind else {
        unreachable!()
    };
    let bases = [b"G".repeat(18), b"G".repeat(17)];
    let candidate = |index: usize, deleted: u8| SsrCandidate {
        bases: &bases[index],
        repeat_count: NonZeroU32::new(18 - index as u32).expect("repeats"),
        flank_deletion: FlankDeletion {
            left: 0,
            right: deleted,
        },
        reference_flanks: (&detail.left_flank, &detail.right_flank),
        bundle: None,
    };
    let fits = fits(1, 0.2, 1);
    let calibration = vec![ReadGroupCalibration::unscaled(); 1];
    let inbreeding = vec![InbreedingF::try_new(0.0).expect("outbred"); 1];
    let no_rates = BTreeMap::new();
    let parameters = FrozenParameters::uncontaminated(
        &calibration,
        &inbreeding,
        SpectrumSeed::new(1.0, 1e-3, SeedRegime::NeutralShape),
        &fits,
        &no_rates,
        diploid(),
    );
    let share_when_deleting = |deleted: u8| {
        ShownByMolecule::for_read_group(
            ReadGroupId(0),
            &[candidate(0, 0), candidate(1, deleted)],
            SsrLocusShape::Segment {
                detail,
                candidate_repeat_counts: &[],
            },
            &parameters,
            &mut SsrRowScratch::default(),
        )
        .reference_as_alternative()
    };
    assert!(share_when_deleting(0) > 0.1);
    assert!(share_when_deleting(3) < 1e-3);
}
