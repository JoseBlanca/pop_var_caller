//! The fixed columns, asserted byte for byte.
//!
//! **Golden strings rather than field-by-field checks**, because the failure this step exists to
//! catch is a record that writes cleanly and says something different from what it holds — a
//! shifted `POS`, a padding base on the wrong side, a quality rendered to a different precision.
//! Every one of those parses.

use super::*;
use crate::calling::quality::artifact_correction::ArtifactPenalties;
use crate::types::{
    AlleleId, ContigId, GenomeRegion, Genotype, GenotypeRows, Motif, Phred, Ploidy, Position,
};
use crate::vcf::{
    FilterVerdict, MapqPool, SampleCall, SampleColumn, SampleReadCounts, TractAnnotation,
};

fn contigs() -> Vec<HeaderContig> {
    vec![
        HeaderContig {
            name: "chr1".to_string(),
            length: 248_956_422,
            md5: None,
        },
        HeaderContig {
            name: "chr2".to_string(),
            length: 242_193_529,
            md5: None,
        },
    ]
}

fn region_on(contig: u32, start: u64, end: u64) -> GenomeRegion {
    GenomeRegion {
        contig: ContigId(contig),
        start: Position(start),
        end: Position(end),
    }
}

fn quality(phred: f32) -> Phred {
    Phred::try_new(phred).expect("a non-negative finite quality")
}

fn allele(bases: &[u8]) -> Box<[u8]> {
    bases.to_vec().into_boxed_slice()
}

fn one_sample(allele_reads: Vec<u32>, unexplained: u32, genotype: &[u16]) -> Vec<SampleColumn> {
    vec![SampleColumn {
        genotype_rows: None,
        call: SampleCall::Called {
            genotype: Genotype::new(genotype.iter().copied().map(AlleleId).collect()),
            genotype_quality: quality(40.0),
        },
        read_counts: SampleReadCounts::new(allele_reads, unexplained),
    }]
}

/// Pools matching what the samples' `AD` attributes, which the record type requires.
fn pools(reads: &[u64]) -> Vec<MapqPool> {
    reads
        .iter()
        .map(|count| MapqPool {
            reads: *count,
            mapq_sum: count * 60,
        })
        .collect()
}

// ---------------------------------------------------------------------------
// The ordinary shapes
// ---------------------------------------------------------------------------

#[test]
fn a_snp_writes_its_seven_columns() {
    let record = VcfRecord::new(
        region_on(0, 1_000, 1_000),
        vec![allele(b"A"), allele(b"T")],
        vec![1.4, 0.6],
        one_sample(vec![10, 9], 0, &[0, 1]),
        pools(&[10, 9]),
        None,
        quality(300.0),
        Some(ArtifactPenalties {
            allele_balance: Phred::ZERO,
            strand_and_read_position: quality(2.5),
            low_base_quality: None,
        }),
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t1000\t.\tA\tT\t300.0\tPASS"
    );
}

#[test]
fn the_contig_is_named_from_the_header_table_the_record_indexes() {
    let record = VcfRecord::new(
        region_on(1, 55, 55),
        vec![allele(b"G"), allele(b"C")],
        vec![1.0, 1.0],
        one_sample(vec![5, 5], 0, &[0, 1]),
        pools(&[5, 5]),
        None,
        quality(12.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr2\t55\t.\tG\tC\t12.0\tPASS"
    );
}

#[test]
fn several_alternatives_are_comma_joined_in_table_order() {
    let record = VcfRecord::new(
        region_on(0, 20, 20),
        vec![allele(b"A"), allele(b"C"), allele(b"G")],
        vec![1.0, 0.6, 0.4],
        one_sample(vec![8, 6, 4], 0, &[1, 2]),
        pools(&[8, 6, 4]),
        None,
        quality(99.5),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t20\t.\tA\tC,G\t99.5\tPASS"
    );
}

#[test]
fn a_record_with_no_alternative_writes_a_missing_alt() {
    // A tract the caller looked at and could not call: the reference alone, on its filter.
    let record = VcfRecord::new(
        region_on(0, 500, 511),
        vec![allele(b"ATATATATATAT")],
        vec![0.0],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::NoCall,
            read_counts: SampleReadCounts::new(vec![0], 2),
        }],
        pools(&[0]),
        None,
        quality(0.0),
        None,
        FilterVerdict::TooManyAlleles,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t500\t.\tATATATATATAT\t.\t0.0\ttooManyAlleles"
    );
}

#[test]
fn an_unconverged_locus_writes_its_filter() {
    let record = VcfRecord::new(
        region_on(0, 7, 7),
        vec![allele(b"T"), allele(b"A")],
        vec![1.0, 1.0],
        one_sample(vec![3, 3], 0, &[0, 1]),
        pools(&[3, 3]),
        None,
        quality(31.25),
        None,
        FilterVerdict::EmDidNotConverge,
        None,
    );

    // 31.25 renders to one decimal, and the tie rounds to even: 31.2, not 31.3.
    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t7\t.\tT\tA\t31.2\tEMNoConv"
    );
}

// ---------------------------------------------------------------------------
// The padding rule — this step's silent-failure site
// ---------------------------------------------------------------------------

#[test]
fn a_deletion_takes_the_base_to_its_left_and_moves_back_one() {
    // The ordinary VCF deletion: REF gains the flanking base, ALT becomes that base alone, and
    // POS moves from 700 to 699. A POS that failed to move would parse and name a variant one
    // base to the right of the real one.
    let record = VcfRecord::new(
        region_on(0, 700, 705),
        vec![allele(b"ATATAT"), allele(b"")],
        vec![0.4, 1.6],
        one_sample(vec![0, 14], 0, &[1, 1]),
        pools(&[0, 14]),
        Some(PaddingBase::Left(b'C')),
        quality(90.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t699\t.\tCATATAT\tC\t90.0\tPASS"
    );
}

#[test]
fn a_deletion_at_the_first_base_of_a_contig_takes_the_base_to_its_right_and_stays() {
    // There is no base to the left of position 1. VCF 4.4 appends the base to the right and
    // leaves POS alone — where production's repeat-tract writer invents the letter `N` at an
    // unshifted position, a base the reference does not contain. This is the case that rule
    // exists for, and the output is what it should have been.
    let record = VcfRecord::new(
        region_on(0, 1, 4),
        vec![allele(b"ATAT"), allele(b"")],
        vec![0.5, 1.5],
        one_sample(vec![0, 8], 0, &[1, 1]),
        pools(&[0, 8]),
        Some(PaddingBase::Right(b'G')),
        quality(40.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t1\t.\tATATG\tG\t40.0\tPASS"
    );
}

#[test]
fn every_allele_is_padded_and_not_only_the_empty_one() {
    // VCF states a deletion by giving all alleles a shared flanking base. Padding only the
    // empty allele would describe a different variant and would still parse.
    let record = VcfRecord::new(
        region_on(0, 300, 303),
        vec![allele(b"GGGG"), allele(b""), allele(b"GG")],
        vec![0.6, 0.9, 0.5],
        one_sample(vec![4, 5, 3], 0, &[1, 2]),
        pools(&[4, 5, 3]),
        Some(PaddingBase::Left(b'T')),
        quality(55.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t299\t.\tTGGGG\tT,TGG\t55.0\tPASS"
    );
}

#[test]
fn a_record_with_no_empty_allele_is_written_unpadded_at_its_own_position() {
    // The negative of the two tests above: nothing is prefixed and POS does not move.
    let record = VcfRecord::new(
        region_on(0, 42, 43),
        vec![allele(b"AC"), allele(b"AG")],
        vec![1.0, 1.0],
        one_sample(vec![6, 6], 0, &[0, 1]),
        pools(&[6, 6]),
        None,
        quality(70.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        fixed_columns(&record, &contigs()),
        "chr1\t42\t.\tAC\tAG\t70.0\tPASS"
    );
}

// ---------------------------------------------------------------------------
// Formatting details that are part of the format
// ---------------------------------------------------------------------------

#[test]
fn a_quality_is_written_to_one_decimal_whatever_its_size() {
    let cases = [
        (0.0_f32, "0.0"),
        (9.0, "9.0"),
        (30.0, "30.0"),
        (0.04, "0.0"),
        (9999.0, "9999.0"),
    ];
    for (phred, expected) in cases {
        let record = VcfRecord::new(
            region_on(0, 5, 5),
            vec![allele(b"A"), allele(b"T")],
            vec![1.0, 1.0],
            one_sample(vec![2, 2], 0, &[0, 1]),
            pools(&[2, 2]),
            None,
            quality(phred),
            None,
            FilterVerdict::Pass,
            None,
        );
        let columns = fixed_columns(&record, &contigs());
        let quality_column = columns.split('\t').nth(5).expect("a QUAL column");
        assert_eq!(quality_column, expected, "for a Phred of {phred}");
    }
}

#[test]
fn the_id_column_is_always_missing() {
    // Nothing populates it: neither production writer does, and no consumer has asked.
    let record = VcfRecord::new(
        region_on(0, 5, 5),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        one_sample(vec![2, 2], 0, &[0, 1]),
        pools(&[2, 2]),
        None,
        quality(1.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    assert_eq!(
        fixed_columns(&record, &contigs())
            .split('\t')
            .nth(2)
            .expect("an ID column"),
        MISSING_FIELD
    );
}

#[test]
fn the_columns_are_tab_separated_with_no_trailing_separator() {
    let record = VcfRecord::new(
        region_on(0, 5, 5),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        one_sample(vec![2, 2], 0, &[0, 1]),
        pools(&[2, 2]),
        None,
        quality(1.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    let columns = fixed_columns(&record, &contigs());
    assert_eq!(columns.split('\t').count(), 7);
    assert!(!columns.ends_with('\t'));
    assert!(!columns.contains('\n'));
}

#[test]
#[should_panic(expected = "built from different references")]
fn a_contig_the_header_does_not_hold_is_refused() {
    let record = VcfRecord::new(
        region_on(9, 5, 5),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        one_sample(vec![2, 2], 0, &[0, 1]),
        pools(&[2, 2]),
        None,
        quality(1.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    // Bound rather than discarded: `fixed_columns` is `#[must_use]`, correctly — throwing away
    // an encoding is a defect everywhere except here, where the panic is the subject.
    let _ = fixed_columns(&record, &contigs());
}

/// **pvc never writes `*`.** The gathering pass merges a record overlapping a widened STR record
/// into it, so a `*` here would mean that pass let one through; refusing it keeps the defect
/// from reaching a VCF unnoticed.
#[test]
#[should_panic(expected = "a `*` allele reached the encoder")]
fn a_star_allele_is_refused() {
    let record = VcfRecord::new(
        region_on(0, 1_000, 1_000),
        vec![allele(b"A"), allele(b"*")],
        vec![1.0, 1.0],
        one_sample(vec![2, 2], 0, &[0, 1]),
        pools(&[2, 2]),
        None,
        quality(1.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    let _ = fixed_columns(&record, &contigs());
}

// ---------------------------------------------------------------------------
// INFO
// ---------------------------------------------------------------------------

#[test]
fn a_snp_writes_every_site_annotation_in_order() {
    let record = VcfRecord::new(
        region_on(0, 1_000, 1_000),
        vec![allele(b"A"), allele(b"T")],
        vec![1.4, 0.6],
        one_sample(vec![10, 9], 0, &[0, 1]),
        pools(&[10, 9]),
        None,
        quality(300.0),
        Some(ArtifactPenalties {
            allele_balance: Phred::ZERO,
            strand_and_read_position: quality(2.5),
            low_base_quality: None,
        }),
        FilterVerdict::Pass,
        None,
    );

    // One sample, called 0/1: AN 2, AC 1. Copies 1.4 and 0.6 of a total 2.0, so AF 0.3.
    // Both pools mean 60, so MQDIFF is 0.
    assert_eq!(
        info_column(&record),
        "AF=0.300000;AC=1;AN=2;DP=19;ABPEN=0.0;SPPEN=2.5;MQREF=60.00;MQALT=60.00;MQDIFF=0.00"
    );
}

#[test]
fn a_tract_record_carries_the_str_flag_beside_its_motif_and_period() {
    let record = VcfRecord::new(
        region_on(0, 2_000, 2_015),
        vec![allele(b"CACACACACACACACA"), allele(b"CACACACACACA")],
        vec![1.0, 1.0],
        one_sample(vec![12, 11], 7, &[0, 1]),
        pools(&[12, 11]),
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"CA").expect("a two-base motif"),
        )),
    );

    let info = info_column(&record);
    assert!(info.ends_with(";STR;RU=CA;PERIOD=2"), "got {info}");
    // The three travel together or not at all — there is no record with one and not the others.
    assert_eq!(info.matches("STR").count(), 1);
}

#[test]
fn a_snp_record_carries_no_tract_annotation() {
    let info = info_column(&a_biallelic_snp());
    assert!(!info.contains("STR"));
    assert!(!info.contains("RU="));
    assert!(!info.contains("PERIOD="));
}

/// A plain two-allele SNP with one heterozygous sample.
fn a_biallelic_snp() -> VcfRecord {
    VcfRecord::new(
        region_on(0, 30, 30),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        one_sample(vec![5, 5], 0, &[0, 1]),
        pools(&[5, 5]),
        None,
        quality(50.0),
        None,
        FilterVerdict::Pass,
        None,
    )
}

#[test]
fn the_frequencies_are_normalised_over_the_copies_and_not_over_an() {
    // **The distinction this test exists for.** Two samples take part: one is called 0/1, the
    // other is written as a no-call because its reads said nothing (spec §7.1) — but the loop
    // scored it, so its copies are in the fit. AN counts only the called sample's two alleles,
    // while the copies total 4. Normalising over AN would give frequencies summing to 2.
    let record = VcfRecord::new(
        region_on(0, 90, 90),
        vec![allele(b"A"), allele(b"T")],
        vec![3.0, 1.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(1)]),
                    genotype_quality: quality(30.0),
                },
                read_counts: SampleReadCounts::new(vec![6, 6], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![0, 0], 0),
            },
        ],
        pools(&[6, 6]),
        None,
        quality(80.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    // 1.0 of 4.0 copies is 0.25 — not 1.0/2 = 0.5, which normalising over AN would give.
    assert!(info.starts_with("AF=0.250000;AC=1;AN=2;"), "got {info}");
}

#[test]
fn a_no_called_sample_is_in_neither_ac_nor_an_but_its_reads_are_in_dp() {
    let record = VcfRecord::new(
        region_on(0, 90, 90),
        vec![allele(b"A"), allele(b"T")],
        vec![2.0, 0.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(0)]),
                    genotype_quality: quality(30.0),
                },
                read_counts: SampleReadCounts::new(vec![8, 0], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![2, 1], 4),
            },
        ],
        pools(&[10, 1]),
        None,
        quality(20.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    // AN is 2, not 4: the no-called sample contributes no called alleles. Its seven reads are
    // still in DP — the evidence exists even where the call does not.
    assert!(info.contains(";AC=0;AN=2;DP=15;"), "got {info}");
}

#[test]
fn an_allele_no_read_reached_writes_a_missing_entry_rather_than_a_zero() {
    // A mean over no reads is absent, not zero — zero would claim every read mapped as badly
    // as possible. `MQALT` keeps its slot and writes `.`; `MQDIFF` follows it.
    let record = VcfRecord::new(
        region_on(0, 12, 12),
        vec![allele(b"A"), allele(b"T"), allele(b"G")],
        vec![1.5, 0.5, 0.0],
        one_sample(vec![7, 3, 0], 0, &[0, 1]),
        vec![
            MapqPool {
                reads: 7,
                mapq_sum: 420,
            },
            MapqPool {
                reads: 3,
                mapq_sum: 150,
            },
            MapqPool::default(),
        ],
        None,
        quality(45.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    // REF mean 60, first ALT mean 50 (difference -10), second ALT unreached.
    assert!(
        info.contains("MQREF=60.00;MQALT=50.00,.;MQDIFF=-10.00,."),
        "got {info}"
    );
}

#[test]
fn a_reference_no_read_reached_omits_the_key_rather_than_writing_a_missing_value() {
    // The other half of the rule: an undefined *key* disappears, an undefined *entry* stays
    // and writes `.`. A parser distinguishes the two.
    let record = VcfRecord::new(
        region_on(0, 12, 12),
        vec![allele(b"A"), allele(b"T")],
        vec![0.0, 2.0],
        one_sample(vec![0, 9], 0, &[1, 1]),
        pools(&[0, 9]),
        None,
        quality(45.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    assert!(!info.contains("MQREF"), "got {info}");
    // MQALT still has a value; MQDIFF cannot be computed without the reference, so it is `.`.
    assert!(info.contains("MQALT=60.00;MQDIFF=."), "got {info}");
}

#[test]
fn a_record_with_no_alternative_omits_every_per_alternative_key() {
    let record = VcfRecord::new(
        region_on(0, 500, 511),
        vec![allele(b"ATATATATATAT")],
        vec![0.0],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::NoCall,
            read_counts: SampleReadCounts::new(vec![0], 2),
        }],
        pools(&[0]),
        None,
        quality(0.0),
        None,
        FilterVerdict::TooManyAlleles,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    let info = info_column(&record);
    for key in ["AF=", "AC=", "MQALT=", "MQDIFF="] {
        assert!(!info.contains(key), "{key} should be absent, got {info}");
    }
    // What remains is the site's own counts and the tract annotation.
    assert_eq!(info, "AN=0;DP=2;STR;RU=AT;PERIOD=2");
}

#[test]
fn the_penalties_are_absent_where_the_correction_did_not_run() {
    let info = info_column(&a_biallelic_snp());
    assert!(!info.contains("ABPEN"), "got {info}");
    assert!(!info.contains("SPPEN"), "got {info}");
}

/// **`BQPEN` is written where the low-base-quality test ran, and nowhere else** — a run without
/// the test writes the `INFO` column it wrote before the test existed.
#[test]
fn the_low_base_quality_penalty_is_written_only_where_the_test_ran() {
    let record_with = |low_base_quality| {
        VcfRecord::new(
            region_on(0, 60, 60),
            vec![allele(b"A"), allele(b"T")],
            vec![1.0, 1.0],
            one_sample(vec![5, 5], 0, &[0, 1]),
            pools(&[5, 5]),
            None,
            quality(112.5),
            Some(ArtifactPenalties {
                allele_balance: quality(3.5),
                strand_and_read_position: quality(4.0),
                low_base_quality,
            }),
            FilterVerdict::Pass,
            None,
        )
    };
    let info = info_column(&record_with(Some(quality(7.5))));
    assert!(info.contains("ABPEN=3.5;SPPEN=4.0;BQPEN=7.5"), "got {info}");
    let info = info_column(&record_with(None));
    assert!(!info.contains("BQPEN"), "got {info}");
}

#[test]
fn the_uncorrected_quality_is_the_written_one_plus_its_two_penalties() {
    // Spec §6's reason for publishing them: the correction stays recoverable. Both are written
    // at the quality's own precision so the addition is exact in the file's own digits.
    let record = VcfRecord::new(
        region_on(0, 60, 60),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        one_sample(vec![5, 5], 0, &[0, 1]),
        pools(&[5, 5]),
        None,
        quality(112.5),
        Some(ArtifactPenalties {
            allele_balance: quality(3.5),
            strand_and_read_position: quality(4.0),
            low_base_quality: None,
        }),
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    assert!(info.contains("ABPEN=3.5;SPPEN=4.0"), "got {info}");
    let written = fixed_columns(&record, &contigs());
    let quality: f64 = written
        .split('\t')
        .nth(5)
        .expect("a QUAL column")
        .parse()
        .expect("a numeric quality");
    assert!((quality + 3.5 + 4.0 - 120.0).abs() < 1e-9);
}

#[test]
fn several_alternatives_give_one_entry_per_alternative_in_every_per_alternative_key() {
    let record = VcfRecord::new(
        region_on(0, 77, 77),
        vec![allele(b"A"), allele(b"C"), allele(b"G")],
        vec![2.0, 1.0, 1.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(1)]),
                    genotype_quality: quality(30.0),
                },
                read_counts: SampleReadCounts::new(vec![4, 4, 0], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(2)]),
                    genotype_quality: quality(30.0),
                },
                read_counts: SampleReadCounts::new(vec![4, 0, 4], 0),
            },
        ],
        pools(&[8, 4, 4]),
        None,
        quality(60.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let info = info_column(&record);
    // Copies 1.0 and 1.0 of a total 4.0; one copy of each ALT called; AN 4.
    assert!(
        info.starts_with("AF=0.250000,0.250000;AC=1,1;AN=4;DP=16;"),
        "got {info}"
    );
    for key in ["MQALT=", "MQDIFF="] {
        let field = info
            .split(';')
            .find(|field| field.starts_with(key))
            .unwrap_or_else(|| panic!("{key} present"));
        assert_eq!(field.split(',').count(), 2, "{key} has one entry per ALT");
    }
}

// ---------------------------------------------------------------------------
// FORMAT and the sample columns
// ---------------------------------------------------------------------------

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("two copies is a genome")
}

#[test]
fn a_snp_record_carries_six_per_sample_fields() {
    let record = a_biallelic_snp();
    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP");
    assert_eq!(sample_columns(&record, diploid()), "0/1:40:10:5,5:.:.");
}

/// **`PL` and `GP` as written** (spec §7.2): the log-likelihoods in Phred, shifted so the best
/// genotype is 0 — `−10 · log10 e` times −8 and −10 natural-log units is 34.7 and 43.4 — and the
/// posteriors at three places with trailing zeros dropped.
#[test]
fn a_sample_s_rows_are_written_as_phred_likelihoods_and_posteriors() {
    let mut columns = one_sample(vec![5, 5], 0, &[0, 1]);
    columns[0].genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: Box::new([-10.0, -2.0, -12.0]),
        posteriors: Box::new([0.0104, 0.98, 0.0096]),
    });
    let record = VcfRecord::new(
        region_on(0, 30, 30),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        columns,
        pools(&[5, 5]),
        None,
        quality(50.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:10:5,5:35,0,43:0.01,0.98,0.01"
    );
}

#[test]
fn a_tract_record_carries_repeat_counts_as_a_seventh_field() {
    let record = VcfRecord::new(
        region_on(0, 2_000, 2_015),
        vec![allele(b"CACACACACACACACA"), allele(b"CACACACACACA")],
        vec![1.0, 1.0],
        one_sample(vec![12, 11], 7, &[0, 1]),
        pools(&[12, 11]),
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"CA").expect("a two-base motif"),
        )),
    );

    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP:REPCN");
    // Sixteen bases of a two-base unit is eight copies; twelve is six. DP is 23 + 7.
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:30:12,11:.:.:8,6"
    );
}

/// `GG (CA)8 GT (TTG)5 C` against one `CA` copy more — an STR bundle record of two runs.
fn a_bundle_record(annotation: TractAnnotation) -> VcfRecord {
    let reference = [&b"GG"[..], &b"CA".repeat(8), b"GT", &b"TTG".repeat(5), b"C"].concat();
    let longer = [&b"GG"[..], &b"CA".repeat(9), b"GT", &b"TTG".repeat(5), b"C"].concat();
    VcfRecord::new(
        region_on(0, 2_000, 2_035),
        vec![allele(&reference), allele(&longer)],
        vec![1.0, 1.0],
        one_sample(vec![12, 11], 7, &[0, 1]),
        pools(&[12, 11]),
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(annotation),
    )
}

/// **An STR bundle record writes one `RU` and one `PERIOD` per run, in order, and each called
/// allele's run counts as `REPCNB`** — not `REPCN`, which is one integer an allele
/// (`str_bundle_loci.md` §7.5).
#[test]
fn a_bundle_record_writes_a_unit_per_run_and_its_run_counts_as_repcnb() {
    let record = a_bundle_record(TractAnnotation::bundle(
        vec![Motif::new(b"CA").unwrap(), Motif::new(b"TTG").unwrap()].into_boxed_slice(),
        vec![Box::from(&[8_u32, 5][..]), Box::from(&[9_u32, 5][..])],
    ));
    let info = info_column(&record);
    assert!(info.ends_with(";STR;RU=CA,TTG;PERIOD=2,3"), "got {info}");
    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP:REPCNB");
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:30:12,11:.:.:8_5,9_5"
    );
    assert!(!sample_columns(&record, diploid()).contains("REPCN"));
}

/// **A bundle with no run writes no `STR`, `RU`, `PERIOD` or `REPCNB`**: the three INFO fields
/// travel together (`vcf_output.md` §3), and there is no run to count.
#[test]
fn a_bundle_record_with_no_run_writes_no_repeat_annotation() {
    let record = a_bundle_record(TractAnnotation::bundle(
        Box::new([]),
        vec![Box::from(&[][..]), Box::from(&[][..])],
    ));
    assert!(
        record.is_repeat_tract(),
        "still the repeat path's record, for the gathering"
    );
    assert!(!info_column(&record).contains("STR"));
    assert!(!info_column(&record).contains("RU="));
    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP");
    assert_eq!(sample_columns(&record, diploid()), "0/1:40:30:12,11:.:.");
}

#[test]
fn the_repeat_counts_follow_the_genotype_allele_for_allele() {
    // **Production's own mismatch, made impossible.** Its repeat-tract writer sorts `GT` while
    // building `REPCN` from the unsorted candidate order, so the two fields' entries need not
    // correspond. Here both walk the same sorted slice. The fixture is a het over two
    // *different* alternatives whose repeat counts differ, so a swap changes the output.
    let record = VcfRecord::new(
        region_on(0, 100, 115),
        vec![
            allele(b"CACACACACACACACA"),     // 8 copies, reference
            allele(b"CACACACACACA"),         // 6 copies
            allele(b"CACACACACACACACACACA"), // 10 copies
        ],
        vec![1.0, 0.5, 0.5],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::Called {
                genotype: Genotype::new(vec![AlleleId(1), AlleleId(2)]),
                genotype_quality: quality(55.0),
            },
            read_counts: SampleReadCounts::new(vec![0, 9, 7], 0),
        }],
        pools(&[0, 9, 7]),
        None,
        quality(120.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"CA").expect("a two-base motif"),
        )),
    );

    // GT names alleles 1 then 2; REPCN must be their counts in that order — 6 then 10, not
    // 10 then 6.
    assert_eq!(
        sample_columns(&record, diploid()),
        "1/2:55:16:0,9,7:.:.:6,10"
    );
}

#[test]
fn a_genotype_is_written_in_ascending_allele_order_whatever_order_it_was_built_in() {
    // `Genotype` sorts at construction and has no other way in, so `2/1` cannot be spelled.
    // This is what makes the `REPCN` alignment above free rather than maintained.
    let built_descending = Genotype::new(vec![AlleleId(2), AlleleId(1)]);
    assert_eq!(built_descending.alleles(), [AlleleId(1), AlleleId(2)]);
}

#[test]
fn a_homozygote_states_a_count_for_each_copy_of_the_genome() {
    let record = VcfRecord::new(
        region_on(0, 300, 311),
        vec![allele(b"ATATATATATAT"), allele(b"ATATATAT")],
        vec![0.0, 2.0],
        one_sample(vec![0, 18], 0, &[1, 1]),
        pools(&[0, 18]),
        None,
        quality(200.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    // Both copies carry the four-repeat allele, so REPCN states it twice.
    assert_eq!(sample_columns(&record, diploid()), "1/1:40:18:0,18:.:.:4,4");
}

#[test]
fn a_no_called_sample_writes_one_dot_per_copy_and_keeps_its_evidence() {
    // Spec §7: `GT` and `GQ` go missing, `DP` and `AD` do not — a sample no-called on seven
    // reads and one no-called on none are different facts.
    let record = VcfRecord::new(
        region_on(0, 90, 90),
        vec![allele(b"A"), allele(b"T")],
        vec![1.0, 1.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![4, 3], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![0, 0], 0),
            },
        ],
        pools(&[4, 3]),
        None,
        quality(0.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        sample_columns(&record, diploid()),
        "./.:.:7:4,3:.:.\t./.:.:0:0,0:.:."
    );
}

#[test]
fn a_no_call_at_a_tract_leaves_its_repeat_counts_missing_too() {
    let record = VcfRecord::new(
        region_on(0, 500, 511),
        vec![allele(b"ATATATATATAT")],
        vec![0.0],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::NoCall,
            read_counts: SampleReadCounts::new(vec![0], 2),
        }],
        pools(&[0]),
        None,
        quality(0.0),
        None,
        FilterVerdict::TooManyAlleles,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    assert_eq!(sample_columns(&record, diploid()), "./.:.:2:0:.:.:.");
}

#[test]
fn the_no_call_spelling_follows_the_run_s_ploidy() {
    // The reason ploidy is a parameter: a refused locus writes every sample as a no-call, so
    // there is no called sibling whose genotype length could supply it.
    let record = VcfRecord::new(
        region_on(0, 90, 90),
        vec![allele(b"A")],
        vec![0.0],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::NoCall,
            read_counts: SampleReadCounts::new(vec![0], 0),
        }],
        pools(&[0]),
        None,
        quality(0.0),
        None,
        FilterVerdict::TooManyAlleles,
        None,
    );

    let haploid = Ploidy::try_new(1).expect("one copy is a genome");
    let tetraploid = Ploidy::try_new(4).expect("four copies is a genome");
    assert!(sample_columns(&record, haploid).starts_with(".:"));
    assert!(sample_columns(&record, diploid()).starts_with("./.:"));
    // Four copies is four dots and three separators.
    assert!(sample_columns(&record, tetraploid).starts_with("./././.:"));
}

#[test]
fn a_genotype_quality_is_rounded_and_held_to_the_cap() {
    let cases = [(0.0_f32, "0"), (12.4, "12"), (12.6, "13"), (150.0, "99")];
    for (phred, expected) in cases {
        let record = VcfRecord::new(
            region_on(0, 5, 5),
            vec![allele(b"A"), allele(b"T")],
            vec![1.0, 1.0],
            vec![SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(1)]),
                    genotype_quality: quality(phred),
                },
                read_counts: SampleReadCounts::new(vec![2, 2], 0),
            }],
            pools(&[2, 2]),
            None,
            quality(1.0),
            None,
            FilterVerdict::Pass,
            None,
        );
        let column = sample_columns(&record, diploid());
        let written = column.split(':').nth(1).expect("a GQ field");
        assert_eq!(written, expected, "for a Phred of {phred}");
    }
}

#[test]
fn a_genotype_is_never_phased() {
    // ng computes no phasing, so a `|` would claim something no step established.
    let column = sample_columns(&a_biallelic_snp(), diploid());
    assert!(column.contains('/'));
    assert!(!column.contains('|'));
}

#[test]
fn every_sample_of_the_run_gets_a_column_in_the_run_s_order() {
    let record = VcfRecord::new(
        region_on(0, 90, 90),
        vec![allele(b"A"), allele(b"T")],
        vec![2.0, 2.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(0)]),
                    genotype_quality: quality(60.0),
                },
                read_counts: SampleReadCounts::new(vec![9, 0], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![0, 0], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(1), AlleleId(1)]),
                    genotype_quality: quality(70.0),
                },
                read_counts: SampleReadCounts::new(vec![0, 8], 0),
            },
        ],
        pools(&[9, 8]),
        None,
        quality(300.0),
        None,
        FilterVerdict::Pass,
        None,
    );

    let columns = sample_columns(&record, diploid());
    assert_eq!(columns.split('\t').count(), 3);
    assert_eq!(
        columns,
        "0/0:60:9:9,0:.:.\t./.:.:0:0,0:.:.\t1/1:70:8:0,8:.:."
    );
}

// ---------------------------------------------------------------------------
// Number formatting — the table
//
// **Spec §11 makes rendering part of the format**, so these are not display choices: a value
// written two ways is two different files, and the same run must produce the same bytes. The
// cases below are the ones where a formatter can be quietly wrong — ties, values under the
// precision, negative zero, and the sign that carries meaning.
// ---------------------------------------------------------------------------

#[test]
fn a_quality_renders_at_one_decimal_and_breaks_ties_to_even() {
    let cases = [
        (0.0_f32, "0.0"),
        (0.5, "0.5"),
        (2.5, "2.5"),
        // Exact in binary, so these are genuine ties and pin the rounding rule.
        (0.25, "0.2"),
        (0.75, "0.8"),
        (31.25, "31.2"),
        (99.0, "99.0"),
        (9999.0, "9999.0"),
    ];
    for (phred, expected) in cases {
        assert_eq!(quality_text(quality(phred)), expected, "Phred {phred}");
    }
}

#[test]
fn a_zero_quality_never_carries_a_minus_sign() {
    // `Phred::try_new` normalises `-0.0` at its only door, because `from_log_prob` produces
    // exactly that at a log-probability of zero. Production's repeat-tract writer adds `0.0` at
    // write time to fix the same thing; this asserts ng does not need to.
    let negative_zero = Phred::try_new(-0.0).expect("negative zero is zero");
    assert_eq!(quality_text(negative_zero), "0.0");
    assert_eq!(penalty_text(negative_zero), "0.0");
    assert!(!quality_text(negative_zero).starts_with('-'));
}

#[test]
fn a_frequency_renders_at_six_decimals() {
    let cases = [
        (0.0_f64, "0.000000"),
        (1.0, "1.000000"),
        (0.5, "0.500000"),
        // A singleton in 3,000 diploid samples — the case the precision was chosen for.
        (1.0 / 6_000.0, "0.000167"),
        // Below the precision: renders as zero, which needs a cohort of 500,000 to reach.
        (1e-7, "0.000000"),
    ];
    for (frequency, expected) in cases {
        assert_eq!(frequency_text(frequency), expected, "frequency {frequency}");
    }
}

#[test]
fn two_singleton_frequencies_a_cohort_apart_do_not_render_alike() {
    // The reason six decimals rather than four: at four, both of these are "0.0002".
    let in_3000_samples = 1.0 / 6_000.0;
    let in_2000_samples = 1.0 / 4_000.0;
    assert_ne!(
        frequency_text(in_3000_samples),
        frequency_text(in_2000_samples)
    );
}

#[test]
fn a_mapping_quality_renders_at_two_decimals_and_keeps_its_sign() {
    let cases = [
        (60.0_f64, "60.00"),
        (0.0, "0.00"),
        (33.333_333_333, "33.33"),
        // MQDIFF is negative exactly when an alternative's reads map worse than the
        // reference's, which is the whole signal the field publishes.
        (-10.0, "-10.00"),
        (-0.5, "-0.50"),
    ];
    for (mapping_quality, expected) in cases {
        assert_eq!(
            mapping_quality_text(mapping_quality),
            expected,
            "mapping quality {mapping_quality}"
        );
    }
}

#[test]
fn the_integer_fields_are_written_as_integers() {
    // DP, AD, AN, AC, GQ, PERIOD and REPCN are counts. None of them may acquire a decimal
    // point: a `.0` would parse as a float in a field a reader expects to be integral.
    let record = VcfRecord::new(
        region_on(0, 2_000, 2_015),
        vec![allele(b"CACACACACACACACA"), allele(b"CACACACACACA")],
        vec![1.0, 1.0],
        one_sample(vec![12, 11], 7, &[0, 1]),
        pools(&[12, 11]),
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"CA").expect("a two-base motif"),
        )),
    );

    let info = info_column(&record);
    for field in ["AC=1", "AN=2", "DP=30", "PERIOD=2"] {
        assert!(info.contains(field), "{field} in {info}");
    }
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:30:12,11:.:.:8,6"
    );
}

#[test]
fn the_same_record_renders_identically_every_time() {
    // The determinism rule at its smallest: formatting reads only the record, so two calls on
    // one value cannot differ. A formatter that consulted anything else would break here first.
    let record = a_biallelic_snp();
    let contigs = contigs();
    assert_eq!(
        fixed_columns(&record, &contigs),
        fixed_columns(&record, &contigs)
    );
    assert_eq!(info_column(&record), info_column(&record));
    assert_eq!(
        sample_columns(&record, diploid()),
        sample_columns(&record, diploid())
    );
}

// ---------------------------------------------------------------------------
// Whole lines
//
// Checkpoint B asks for a golden line per shape the format has to write, not a golden field.
// A line is where the column count, the tab structure and the FORMAT-to-sample agreement can
// go wrong together.
// ---------------------------------------------------------------------------

/// Every VCF line has this many columns before the samples: the seven fixed ones, INFO, FORMAT.
const COLUMNS_BEFORE_THE_SAMPLES: usize = 9;

#[test]
fn a_snp_line() {
    let record = VcfRecord::new(
        region_on(0, 1_000, 1_000),
        vec![allele(b"A"), allele(b"T")],
        vec![1.4, 0.6],
        one_sample(vec![10, 9], 0, &[0, 1]),
        pools(&[10, 9]),
        None,
        quality(300.0),
        Some(ArtifactPenalties {
            allele_balance: Phred::ZERO,
            strand_and_read_position: quality(2.5),
            low_base_quality: None,
        }),
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        record_line(&record, &contigs(), diploid()),
        "chr1\t1000\t.\tA\tT\t300.0\tPASS\t\
         AF=0.300000;AC=1;AN=2;DP=19;ABPEN=0.0;SPPEN=2.5;MQREF=60.00;MQALT=60.00;MQDIFF=0.00\t\
         GT:GQ:DP:AD:PL:GP\t0/1:40:19:10,9:.:."
    );
}

#[test]
fn a_repeat_tract_line() {
    let record = VcfRecord::new(
        region_on(0, 2_000, 2_015),
        vec![allele(b"CACACACACACACACA"), allele(b"CACACACACACA")],
        vec![1.0, 1.0],
        one_sample(vec![12, 11], 7, &[0, 1]),
        // Deliberately different means per allele, so `MQDIFF` is non-zero and a swap of the
        // two pools would change the line.
        vec![
            MapqPool {
                reads: 12,
                mapq_sum: 12 * 58,
            },
            MapqPool {
                reads: 11,
                mapq_sum: 11 * 55,
            },
        ],
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"CA").expect("a two-base motif"),
        )),
    );

    assert_eq!(
        record_line(&record, &contigs(), diploid()),
        "chr1\t2000\t.\tCACACACACACACACA\tCACACACACACA\t150.0\tPASS\t\
         AF=0.500000;AC=1;AN=2;DP=30;MQREF=58.00;MQALT=55.00;MQDIFF=-3.00;STR;RU=CA;PERIOD=2\t\
         GT:GQ:DP:AD:PL:GP:REPCN\t0/1:40:30:12,11:.:.:8,6"
    );
}

#[test]
fn a_multi_allelic_line() {
    let record = VcfRecord::new(
        region_on(0, 20, 20),
        vec![allele(b"A"), allele(b"C"), allele(b"G")],
        vec![2.0, 1.0, 1.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(1)]),
                    genotype_quality: quality(35.0),
                },
                read_counts: SampleReadCounts::new(vec![4, 4, 0], 0),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::Called {
                    genotype: Genotype::new(vec![AlleleId(0), AlleleId(2)]),
                    genotype_quality: quality(45.0),
                },
                read_counts: SampleReadCounts::new(vec![4, 0, 4], 0),
            },
        ],
        pools(&[8, 4, 4]),
        None,
        quality(99.5),
        None,
        FilterVerdict::Pass,
        None,
    );

    assert_eq!(
        record_line(&record, &contigs(), diploid()),
        "chr1\t20\t.\tA\tC,G\t99.5\tPASS\t\
         AF=0.250000,0.250000;AC=1,1;AN=4;DP=16;MQREF=60.00;MQALT=60.00,60.00;MQDIFF=0.00,0.00\t\
         GT:GQ:DP:AD:PL:GP\t0/1:35:8:4,4,0:.:.\t0/2:45:8:4,0,4:.:."
    );
}

#[test]
fn a_deletion_line_carries_its_padding_base_into_every_allele() {
    let record = a_full_tract_deletion();
    assert_eq!(
        record_line(&record, &contigs(), diploid()),
        "chr1\t699\t.\tCATATAT\tC\t90.0\tPASS\t\
         AF=0.800000;AC=2;AN=2;DP=14;MQALT=57.00;MQDIFF=.;STR;RU=AT;PERIOD=2\t\
         GT:GQ:DP:AD:PL:GP:REPCN\t1/1:30:14:0,14:.:.:0,0"
    );
}

#[test]
fn a_refused_tract_locus_line() {
    // Spec §8's shape, whole: the reference alone, `ALT .`, quality zero, every sample a
    // no-call, and the filter saying why.
    let record = VcfRecord::new(
        region_on(0, 500, 511),
        vec![allele(b"ATATATATATAT")],
        vec![0.0],
        vec![
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![0], 2),
            },
            SampleColumn {
                genotype_rows: None,
                call: SampleCall::NoCall,
                read_counts: SampleReadCounts::new(vec![0], 0),
            },
        ],
        pools(&[0]),
        None,
        quality(0.0),
        None,
        FilterVerdict::TooManyAlleles,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    );

    assert_eq!(
        record_line(&record, &contigs(), diploid()),
        "chr1\t500\t.\tATATATATATAT\t.\t0.0\ttooManyAlleles\t\
         AN=0;DP=2;STR;RU=AT;PERIOD=2\t\
         GT:GQ:DP:AD:PL:GP:REPCN\t./.:.:2:0:.:.:.\t./.:.:0:0:.:.:."
    );
}

#[test]
fn every_line_has_nine_columns_before_its_samples() {
    let contigs = contigs();
    let lines = [
        record_line(&a_biallelic_snp(), &contigs, diploid()),
        record_line(&a_full_tract_deletion(), &contigs, diploid()),
    ];
    for line in lines {
        let columns: Vec<&str> = line.split('\t').collect();
        assert!(columns.len() > COLUMNS_BEFORE_THE_SAMPLES, "line: {line}");
        // The FORMAT column and each sample column must agree on how many fields there are.
        let keys = columns[COLUMNS_BEFORE_THE_SAMPLES - 1].split(':').count();
        for sample in &columns[COLUMNS_BEFORE_THE_SAMPLES..] {
            assert_eq!(sample.split(':').count(), keys, "line: {line}");
        }
        assert!(!line.contains('\n'), "a line carries no newline of its own");
    }
}

/// A full-tract deletion away from the contig's start: padded from the left, and the reference
/// allele reached by no read at all.
fn a_full_tract_deletion() -> VcfRecord {
    VcfRecord::new(
        region_on(0, 700, 705),
        vec![allele(b"ATATAT"), allele(b"")],
        vec![0.4, 1.6],
        vec![SampleColumn {
            genotype_rows: None,
            call: SampleCall::Called {
                genotype: Genotype::new(vec![AlleleId(1), AlleleId(1)]),
                genotype_quality: quality(30.0),
            },
            read_counts: SampleReadCounts::new(vec![0, 14], 0),
        }],
        vec![
            MapqPool::default(),
            MapqPool {
                reads: 14,
                mapq_sum: 14 * 57,
            },
        ],
        Some(PaddingBase::Left(b'C')),
        quality(90.0),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(
            Motif::new(b"AT").expect("a two-base motif"),
        )),
    )
}

/// `GG (CA)8 GT (TTG)5 C` read through a window of two flank bases on the left and one on the
/// right, against these alternatives, with these sample columns.
fn a_window_record(alternatives: &[Vec<u8>], columns: Vec<SampleColumn>) -> VcfRecord {
    let reference = [&b"GG"[..], &b"CA".repeat(8), b"GT", &b"TTG".repeat(5), b"C"].concat();
    let count = alternatives.len() + 1;
    let annotation = TractAnnotation::bundle(
        vec![Motif::new(b"CA").unwrap(), Motif::new(b"TTG").unwrap()].into_boxed_slice(),
        (0..count)
            .map(|allele| Box::from(&[8 + allele as u32, 5][..]))
            .collect(),
    )
    .with_window_flanks(crate::vcf::WindowFlanks {
        left: 2,
        right: 1,
        cuts_cleanly: vec![true; count].into_boxed_slice(),
    });
    let mut alleles = vec![allele(&reference)];
    alleles.extend(alternatives.iter().map(|bases| allele(bases)));
    let mut reads = vec![0_u64; count];
    for column in &columns {
        for (allele, count) in column.read_counts.allele_reads().iter().enumerate() {
            reads[allele] += u64::from(*count);
        }
    }
    VcfRecord::new(
        region_on(0, 2_000, 2_035),
        alleles,
        vec![1.0; count],
        columns,
        pools(&reads),
        None,
        quality(150.0),
        None,
        FilterVerdict::Pass,
        Some(annotation),
    )
}

/// The window's reference with `copies` of `CA` and these two bases before them.
fn a_window_allele(left_flank: &[u8], copies: usize) -> Vec<u8> {
    [
        left_flank,
        &b"CA".repeat(copies),
        b"GT",
        &b"TTG".repeat(5),
        b"C",
    ]
    .concat()
}

fn two_samples_over_three_alleles(posteriors: [f64; 6]) -> Vec<SampleColumn> {
    let mut columns = one_sample(vec![12, 11, 0], 7, &[0, 1]);
    columns[0].genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: Box::new([-10.0, -2.0, -12.0, -20.0, -20.0, -20.0]),
        posteriors: Box::new(posteriors),
    });
    columns.push(SampleColumn {
        genotype_rows: None,
        call: SampleCall::NoCall,
        read_counts: SampleReadCounts::new(vec![0, 0, 0], 0),
    });
    columns
}

/// **The line of a window record from which the writer's last step writes sums of posteriors
/// carries each sample's posteriors unrounded**, beside the three-decimal `GP`, and `.` for a
/// sample without rows; the functions that write the file's own columns do not. Here the two
/// alternatives share the flank change `GG>GA` and differ in the repeat, so the flank record
/// holds them as one allele.
#[test]
fn a_window_record_whose_alleles_share_a_flank_change_carries_posteriors_unrounded() {
    use crate::vcf::unrounded_posteriors::{read_unrounded_posteriors, unrounded_posteriors_text};

    let posteriors = [0.000_49, 0.999_504, 0.000_006, 0.0, 0.0, 0.0];
    let record = a_window_record(
        &[a_window_allele(b"GA", 9), a_window_allele(b"GA", 10)],
        two_samples_over_three_alleles(posteriors),
    );
    let line = record_line(&record, &contigs(), diploid());
    let fields: Vec<&str> = line.split('\t').collect();
    assert!(fields[7].ends_with(";REPSTART=2002;REPEND=2034"), "{line}");
    assert_eq!(fields[8], "GT:GQ:DP:AD:PL:GP:REPCNB:_PVC_GP");
    assert_eq!(
        fields[9],
        format!(
            "0/1:40:30:12,11,0:35,0,43,78,78,78:0,1,0,0,0,0:8_5,9_5:{}",
            unrounded_posteriors_text(&posteriors)
        )
    );
    assert_eq!(fields[10], "./.:.:0:0,0,0:.:.:.:.");
    let carried = fields[9].rsplit(':').next().expect("the last value");
    assert_eq!(
        read_unrounded_posteriors(carried),
        Some(posteriors.to_vec())
    );
    // The file's own columns are as they were.
    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP:REPCNB");
    assert!(!sample_columns(&record, diploid()).contains("_PVC_"));
}

/// **No other record's line carries them**: a SNP; an STR record with no window; a window record
/// of two alleles, whatever they differ in; one of three alleles that differ in the repeat alone.
/// Each record the last step writes from these has their alleles one for one, and keeps their
/// `GQ`, `GP` and `QUAL`.
#[test]
fn a_record_whose_alleles_stay_apart_carries_no_unrounded_posteriors() {
    let without_window = a_bundle_record(TractAnnotation::bundle(
        vec![Motif::new(b"CA").unwrap(), Motif::new(b"TTG").unwrap()].into_boxed_slice(),
        vec![Box::from(&[8_u32, 5][..]), Box::from(&[9_u32, 5][..])],
    ));
    let two_alleles = a_window_record(
        &[a_window_allele(b"GA", 9)],
        one_sample(vec![12, 11], 7, &[0, 1]),
    );
    let repeat_alone = a_window_record(
        &[a_window_allele(b"GG", 9), a_window_allele(b"GG", 10)],
        two_samples_over_three_alleles([0.000_49, 0.999_504, 0.000_006, 0.0, 0.0, 0.0]),
    );
    for record in [a_biallelic_snp(), without_window, two_alleles, repeat_alone] {
        let line = record_line(&record, &contigs(), diploid());
        assert!(!line.contains("_PVC_"), "{line}");
    }
}

/// **A flank record of the hidden-duplication filter carries them from three alleles up**: the
/// last step writes it one record per base, and at a base two of three alleles can agree.
#[test]
fn a_flank_record_carries_unrounded_posteriors_from_three_alleles_up() {
    let two = a_biallelic_snp();
    assert_eq!(
        flank_record_line(&two, &contigs(), diploid()),
        record_line(&two, &contigs(), diploid())
    );
    let three = VcfRecord::new(
        region_on(0, 30, 31),
        vec![allele(b"AC"), allele(b"TC"), allele(b"TG")],
        vec![1.0, 1.0, 1.0],
        one_sample(vec![5, 5, 0], 0, &[0, 1]),
        pools(&[5, 5, 0]),
        None,
        quality(50.0),
        None,
        FilterVerdict::Pass,
        None,
    );
    assert!(!record_line(&three, &contigs(), diploid()).contains("_PVC_"));
    let line = flank_record_line(&three, &contigs(), diploid());
    assert!(
        line.ends_with("\tGT:GQ:DP:AD:PL:GP:_PVC_GP\t0/1:40:10:5,5,0:.:.:."),
        "{line}"
    );
}
