//! The site rule on hand-built loci, and the class reads against the first pass's own.

use super::*;
use crate::calling::likelihood::{GenericObservation, GenericSampleEvidence};
use crate::cohort_observation::{AlleleSupport, SupportedAllele};
use crate::locus_generation::{FlankDeletion, SequenceObservation, SsrDetail};
use crate::parameter_estimation::misplacement_table::{IN_PLACE, TOP_MAPQ_PART, in_one_read_group};
use crate::read::read_class::{self, ReadClassCode, ReadClassSplit};
use crate::splitmix::splitmix64;
use crate::types::{AlleleId, ContigId, GenomeRegion, Motif, Position, SummedLogError};

const TOP: u8 = (TOP_MAPQ_PART * 3 + IN_PLACE) as u8;
const LOW: u8 = 6;

/// One observation of `bases` from `group`: `classes` its reads by class code, their summed log
/// error `q_sum` nats.
fn observation(bases: &[u8], group: u32, classes: &[(u8, u32)], q_sum: f64) -> SequenceObservation {
    let num_obs = classes.iter().map(|(_, reads)| reads).sum();
    SequenceObservation {
        misplacement: crate::types::MisplacementSums::NONE,
        classes: ReadClassSplit::from_entries(classes.iter().map(|&(class, reads)| {
            read_class::ClassReads {
                class: ReadClassCode(class),
                reads,
                mapq_sum: 60 * reads,
                misplacement: crate::types::MisplacementSums::NONE,
            }
        })),
        shared_differences: Box::default(),
        singled_out: Box::default(),
        flank_deletion: FlankDeletion::NONE,
        held_flank: None,
        bases: bases.into(),
        read_witness: ReadWitness::Complete,
        read_group: ReadGroupId(group),
        num_obs,
        num_fwd: 0,
        q_sum: SummedLogError::from_nats(q_sum),
        mapq_sum: 60 * num_obs,
        mapq_sum_sq: 3_600 * u64::from(num_obs),
        placed_left: 0,
        num_low_quality: 0,
        chain_ids: Vec::new(),
    }
}

/// A one-base ordinary locus over reference `A` at `position`.
fn locus_at(position: u64, observations: Vec<SequenceObservation>) -> SampleLocusObservations {
    SampleLocusObservations {
        chain_id_base: 0,
        region: GenomeRegion {
            contig: ContigId(0),
            start: Position(position),
            end: Position(position),
        },
        reference_bases: b"A"[..].into(),
        observations,
        reads_without_observation: 0,
        reads_discarded_by_cap: 0,
        kind: LocusKind::Generic,
    }
}

fn locus(observations: Vec<SequenceObservation>) -> SampleLocusObservations {
    locus_at(10, observations)
}

/// The sites each read group kept from `loci`, offered one after another to a gatherer of two
/// read groups.
fn sites_of(loci: &[SampleLocusObservations]) -> BTreeMap<ReadGroupId, SampledSites> {
    let mut gatherer = MisplacementSiteGatherer::new([ReadGroupId(0), ReadGroupId(1)]);
    for locus in loci {
        gatherer.offer(locus);
    }
    gatherer.finish()
}

fn site_count(sites: &BTreeMap<ReadGroupId, SampledSites>) -> usize {
    sites.values().map(SampledSites::len).sum()
}

/// **A one-base locus with the reference and one admitted base is a site**, one a read group with
/// reads there, each read group's classes counted apart.
#[test]
fn a_one_base_locus_with_one_admitted_base_is_a_site() {
    let sites = sites_of(&[locus(vec![
        observation(b"A", 0, &[(TOP, 6), (LOW, 2)], -24.0),
        observation(b"C", 0, &[(TOP, 3)], -9.0),
        observation(b"A", 1, &[(TOP, 4)], -16.0),
        observation(b"C", 1, &[(TOP, 1), (LOW, 1)], -6.0),
    ])]);
    assert_eq!(sites.len(), 2, "one entry a read group");
    let zero = &sites[&ReadGroupId(0)];
    let one = &sites[&ReadGroupId(1)];
    // Read group 0 has a read below the top MAPQ: the lower tier. Read group 1 likewise.
    assert_eq!(zero.tiers[1].sites.len(), 1);
    assert_eq!(one.tiers[1].sites.len(), 1);
    let reads = &zero.tiers[1].sites[0];
    assert_eq!(
        reads
            .iter()
            .map(|r| (r.class, r.reference, r.alternative))
            .collect::<Vec<_>>(),
        vec![(usize::from(LOW), 2, 0), (usize::from(TOP), 6, 3)]
    );
    // The top class's error: six reads at exp(-24/8), three at exp(-9/3).
    let expected = (6.0 * crate::float::exp(-3.0) + 3.0 * crate::float::exp(-3.0)) / 9.0;
    assert!((reads[1].error - expected).abs() < 1e-15);
}

/// **Everything else is passed over**: a second admitted base, an indel, a locus wider than a
/// base, a repeat tract, a locus whose reads carry no class.
#[test]
fn a_locus_that_is_not_a_two_allele_snp_site_gives_no_site() {
    let reference = || observation(b"A", 0, &[(TOP, 10)], -40.0);
    let second_base = locus(vec![
        reference(),
        observation(b"C", 0, &[(TOP, 4)], -16.0),
        observation(b"G", 0, &[(TOP, 4)], -16.0),
    ]);
    let insertion = locus(vec![reference(), observation(b"AC", 0, &[(TOP, 4)], -16.0)]);
    let with_an_indel_admitted = locus(vec![
        reference(),
        observation(b"C", 0, &[(TOP, 4)], -16.0),
        observation(b"AC", 0, &[(TOP, 4)], -16.0),
    ]);
    let mut wide = locus(vec![
        observation(b"AA", 0, &[(TOP, 10)], -40.0),
        observation(b"CA", 0, &[(TOP, 4)], -16.0),
    ]);
    wide.region.end = Position(11);
    wide.reference_bases = b"AA"[..].into();
    let mut tract = locus(vec![reference(), observation(b"C", 0, &[(TOP, 4)], -16.0)]);
    tract.kind = LocusKind::Ssr(SsrDetail {
        motif: Motif::new(b"AT").expect("a two-base motif"),
        left_flank: Box::from(&b"CCCGGG"[..]),
        right_flank: Box::from(&b"TTTAAA"[..]),
    });
    let mut classless = locus(vec![reference(), observation(b"C", 0, &[(TOP, 4)], -16.0)]);
    for observation in &mut classless.observations {
        observation.classes = ReadClassSplit::none();
    }
    for (name, locus) in [
        ("a second admitted base", second_base),
        ("an insertion", insertion),
        ("an insertion beside the base", with_an_indel_admitted),
        ("two bases", wide),
        ("a repeat tract", tract),
        ("reads without classes", classless),
    ] {
        assert_eq!(site_count(&sites_of(&[locus])), 0, "{name} gave a site");
    }
}

/// **An alternative below the bar is not an allele**: alone it leaves no site, and beside an
/// admitted base its reads are counted as neither allele.
#[test]
fn an_alternative_below_the_bar_is_ignored() {
    // 40 compared reads: the bar is max(2, ⌈4⌉) = 4.
    let below_alone = locus(vec![
        observation(b"A", 0, &[(TOP, 37)], -100.0),
        observation(b"C", 0, &[(TOP, 3)], -9.0),
    ]);
    assert_eq!(site_count(&sites_of(&[below_alone])), 0);

    let beside = sites_of(&[locus(vec![
        observation(b"A", 0, &[(TOP, 33)], -100.0),
        observation(b"C", 0, &[(TOP, 4)], -12.0),
        observation(b"G", 0, &[(TOP, 3)], -9.0),
    ])]);
    let reads = &beside[&ReadGroupId(0)].tiers[0].sites;
    assert_eq!(reads.len(), 1);
    assert_eq!(
        (reads[0][0].reference, reads[0][0].alternative),
        (33, 4),
        "the G reads are neither allele"
    );
}

/// **The two routes form the same reads**: on observations drawn at random, the gatherer's reads
/// by read group and class equal those `class_reads_of` forms from calling's evidence for the
/// same observations, the base error to the bit.
#[test]
fn the_gatherer_and_the_first_pass_form_the_same_class_reads() {
    let mut compared_sites = 0;
    let mut state = 0x5EED_u64;
    let mut draw = |below: u64| {
        state = splitmix64(state);
        state % below
    };
    for _ in 0..500 {
        let classes_drawn = [TOP, LOW, 0, 40, (3 * TOP_MAPQ_PART + 1) as u8];
        let mut observations = Vec::new();
        for group in 0..3u32 {
            for bases in [b"A", b"C"] {
                if draw(4) == 0 {
                    continue;
                }
                let mut classes: Vec<(u8, u32)> = Vec::new();
                for &class in &classes_drawn {
                    if draw(2) == 0 {
                        classes.push((class, 1 + draw(9) as u32));
                    }
                }
                if classes.is_empty() {
                    classes.push((TOP, 1));
                }
                let reads: u32 = classes.iter().map(|(_, r)| r).sum();
                let q_sum = -(f64::from(reads)) * (1.0 + draw(1_000) as f64 / 97.0);
                observations.push(observation(bases, group, &classes, q_sum));
            }
        }
        // The walk's order is its own; the gatherer must not depend on it.
        observations.reverse();
        let locus = locus(observations);

        // Calling's evidence: one row a (allele, read group), ascending, linked to its merge row.
        let mut rows: Vec<SupportedAllele> = locus
            .observations
            .iter()
            .map(|o| SupportedAllele {
                allele: usize::from(&*o.bases == b"C"),
                read_group: o.read_group,
                support: AlleleSupport {
                    num_reads: o.num_obs,
                    q_sum: 0.0 + o.q_sum.nats(),
                    ..AlleleSupport::default()
                },
                classes: o.classes.clone(),
            })
            .collect();
        rows.sort_by_key(|row| (row.allele, row.read_group));
        let supported: Vec<GenericObservation> = rows
            .iter()
            .enumerate()
            .map(|(at, row)| GenericObservation {
                source_row: at as u32,
                ..GenericObservation::of_supported_allele(
                    row,
                    AlleleId(u16::try_from(row.allele).expect("two alleles")),
                )
            })
            .collect();
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]).with_class_rows(&rows);
        let expected = crate::calling::misplacement_collector::class_reads_of(&evidence);

        let mut gatherer = MisplacementSiteGatherer::new([0, 1, 2].map(ReadGroupId));
        let is_site = gatherer.reads_at(&locus);
        let alternative: u32 = locus
            .observations
            .iter()
            .filter(|o| &*o.bases == b"C")
            .map(|o| o.num_obs)
            .sum();
        let compared: u32 = locus.observations.iter().map(|o| o.num_obs).sum();
        if !DEFAULT_MIN_ALLELE_SUPPORT.reached_by(alternative, compared) {
            assert!(!is_site, "an alternative below the bar made a site");
            continue;
        }
        assert!(is_site);
        compared_sites += 1;
        assert_eq!(gatherer.reads.len(), expected.len());
        for ((group, got), (expected_group, expected)) in gatherer.reads.iter().zip(&expected) {
            assert_eq!(group, expected_group);
            assert_eq!(
                (
                    got.class,
                    got.reference,
                    got.alternative,
                    got.error.to_bits()
                ),
                (
                    expected.class,
                    expected.reference,
                    expected.alternative,
                    expected.error.to_bits()
                )
            );
        }
    }
    assert!(
        compared_sites > 200,
        "only {compared_sites} draws were sites"
    );
}

/// **Each read group's sites are kept by the first pass's own key**, so a read group that offers
/// more than the bound keeps the share the first pass would.
#[test]
fn a_read_group_past_the_bound_keeps_a_bounded_sample() {
    use crate::parameter_estimation::misplacement_table::SITES_KEPT_PER_TIER;
    let offered = SITES_KEPT_PER_TIER as u64 + 1_000;
    let mut gatherer = MisplacementSiteGatherer::new([ReadGroupId(0)]);
    let mut first_pass = SiteSample::default();
    for position in 1..=offered {
        let locus = locus_at(
            position,
            vec![
                observation(b"A", 0, &[(TOP, 8)], -24.0),
                observation(b"C", 0, &[(TOP, 2)], -6.0),
            ],
        );
        gatherer.offer(&locus);
        first_pass.offer(
            splitmix64(position),
            FitSite {
                prior: SitePrior::Shared,
                reads: in_one_read_group(vec![ClassReads {
                    class: usize::from(TOP),
                    reference: 8,
                    alternative: 2,
                    error: crate::float::exp(-3.0),
                }]),
                weight: 1.0,
            },
        );
    }
    let kept = &gatherer.finish()[&ReadGroupId(0)];
    assert!(kept.tiers[0].cutoff.is_some(), "the tier overflowed");
    assert_eq!(vec![kept.clone()], first_pass.finish(1));
}

/// **A class's base error is the mean over its reads, each observation weighed by its reads.**
/// Six reference reads at an error of `exp(-3)` each and three alternative reads at `exp(-1)`:
/// the class's error is `(6 exp(-3) + 3 exp(-1)) / 9`, not the error of the observation added
/// last. (Added by the review of the tests of 2026-12-25: every other test here gives the two
/// observations the same error, so the mean was not told from either.)
#[test]
fn a_classes_error_is_the_mean_over_its_reads() {
    let sites = sites_of(&[locus(vec![
        observation(b"A", 0, &[(TOP, 6)], -18.0),
        observation(b"C", 0, &[(TOP, 3)], -3.0),
    ])]);
    let reads = &sites[&ReadGroupId(0)].tiers[0].sites[0];
    assert_eq!((reads[0].reference, reads[0].alternative), (6, 3));
    let expected = (6.0 * crate::float::exp(-3.0) + 3.0 * crate::float::exp(-1.0)) / 9.0;
    assert!(
        (reads[0].error - expected).abs() < 1e-15,
        "{} against {expected}",
        reads[0].error
    );
}

/// **A site has one number in every read group of the sample**, whichever read groups have reads
/// there. Three sites of the top tier: the first with reads of both read groups, the second of the
/// second alone, the third of the first alone. And a read below the top MAPQ in one read group puts
/// the site in the lower tier for both.
#[test]
fn the_read_groups_of_a_sample_share_the_numbers_of_its_sites() {
    use crate::parameter_estimation::misplacement_table::sites_of_a_sample;
    let held = sites_of(&[
        locus_at(
            10,
            vec![
                observation(b"A", 0, &[(TOP, 6)], -18.0),
                observation(b"C", 1, &[(TOP, 5)], -15.0),
            ],
        ),
        locus_at(
            20,
            vec![
                observation(b"A", 1, &[(TOP, 7)], -21.0),
                observation(b"C", 1, &[(TOP, 4)], -12.0),
            ],
        ),
        locus_at(30, vec![observation(b"C", 0, &[(TOP, 9)], -27.0)]),
        locus_at(
            40,
            vec![
                observation(b"A", 0, &[(LOW, 2)], -6.0),
                observation(b"C", 1, &[(TOP, 8)], -24.0),
            ],
        ),
    ]);
    let (zero, one) = (&held[&ReadGroupId(0)], &held[&ReadGroupId(1)]);
    assert_eq!(
        (&*zero.tiers[0].numbers, &*one.tiers[0].numbers),
        (&[0, 2][..], &[0, 1][..])
    );
    assert_eq!(
        (&*zero.tiers[1].numbers, &*one.tiers[1].numbers),
        (&[0][..], &[0][..])
    );
    for group in [zero, one] {
        assert_eq!(group.tiers[0].sites_of_the_sample, 3);
        assert_eq!(group.tiers[1].sites_of_the_sample, 1);
    }
    let sites: Vec<Vec<(usize, u32, u32)>> = sites_of_a_sample(&[zero, one])
        .expect("one walk wrote both")
        .iter()
        .map(|site| {
            site.reads
                .iter()
                .map(|(group, r)| (*group, r.reference, r.alternative))
                .collect()
        })
        .collect();
    assert_eq!(
        sites,
        vec![
            vec![(0, 6, 0), (1, 0, 5)],
            vec![(1, 7, 4)],
            vec![(0, 0, 9)],
            vec![(0, 2, 0), (1, 0, 8)],
        ]
    );
    // Read groups that do not keep the same sites are not one sample's.
    let mut other = one.clone();
    other.tiers[0].sites_of_the_sample = 4;
    assert_eq!(sites_of_a_sample(&[zero, &other]), None);
    let mut other = one.clone();
    other.tiers[0].numbers[1] = 3;
    assert_eq!(sites_of_a_sample(&[zero, &other]), None);
}
