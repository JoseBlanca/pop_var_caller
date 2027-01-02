//! What a window record's flank records must get right: which flank changes they carry, how the
//! reads, calls and genotype rows follow them, what is left out, and where they go on the spill.

use super::flank_change_records;
use crate::run::paralog_filter::entries_for;
use crate::types::{
    AlleleId, ContigId, GenomeRegion, Genotype, GenotypeRows, Motif, Phred, Ploidy, Position,
};
use crate::vcf::{
    FilterVerdict, HeaderContig, MapqPool, SampleCall, SampleColumn, SampleReadCounts,
    TractAnnotation, VcfRecord, WindowFlanks,
};
use crate::window_coverage::WindowCoverage;

/// The window: three flank bases, an `A8` run, three flank bases, over 101..=114.
const REFERENCE: &[u8] = b"CAGAAAAAAAATCG";
const WINDOW_START: u64 = 101;

fn allele(bases: &[u8]) -> Box<[u8]> {
    bases.to_vec().into_boxed_slice()
}

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("two copies")
}

fn called(alleles: &[u16], reads: Vec<u32>) -> SampleColumn {
    SampleColumn {
        call: SampleCall::Called {
            genotype: Genotype::new(alleles.iter().map(|id| AlleleId(*id)).collect()),
            genotype_quality: Phred::try_new(30.0).expect("a quality"),
        },
        read_counts: SampleReadCounts::new(reads, 1),
        genotype_rows: None,
    }
}

/// A window record over [`REFERENCE`] with these alternatives and sample columns; `cuts_cleanly`
/// is every allele's unless given.
fn window_record(
    alternatives: &[&[u8]],
    columns: Vec<SampleColumn>,
    cuts_cleanly: Option<Vec<bool>>,
) -> VcfRecord {
    let mut alleles = vec![allele(REFERENCE)];
    alleles.extend(alternatives.iter().map(|bases| allele(bases)));
    let count = alleles.len();
    let mapq = (0..count)
        .map(|index| {
            let reads: u64 = columns
                .iter()
                .map(|column| u64::from(column.read_counts.allele_reads()[index]))
                .sum();
            MapqPool {
                reads,
                mapq_sum: reads * 60,
            }
        })
        .collect();
    let tract = TractAnnotation::bundle(
        vec![Motif::new(b"A").expect("a motif")].into_boxed_slice(),
        vec![vec![8].into_boxed_slice(); count],
    )
    .with_window_flanks(WindowFlanks {
        left: 3,
        right: 3,
        cuts_cleanly: cuts_cleanly
            .unwrap_or_else(|| vec![true; count])
            .into_boxed_slice(),
    });
    VcfRecord::new(
        GenomeRegion {
            contig: ContigId(0),
            start: Position(WINDOW_START),
            end: Position(WINDOW_START + REFERENCE.len() as u64 - 1),
        },
        alleles,
        vec![1.0; count],
        columns,
        mapq,
        None,
        Phred::try_new(500.0).expect("a quality"),
        None,
        FilterVerdict::Pass,
        Some(tract),
    )
}

fn genotype_of(column: &SampleColumn) -> Vec<u16> {
    column
        .call
        .genotype()
        .map(|genotype| genotype.alleles().iter().map(|id| id.get()).collect())
        .unwrap_or_default()
}

/// **A left-flank SNP carried with a longer repeat comes out as a SNP record of its own**: the
/// window alleles with that flank pool their reads into it, and the call keeps the flank only.
#[test]
fn a_flank_snp_carried_with_a_repeat_change_becomes_a_snp_record() {
    let record = window_record(
        &[b"CAGAAAAAAAAATCG", b"CTGAAAAAAAAATCG"],
        vec![
            called(&[1, 2], vec![2, 5, 4]),
            called(&[2, 2], vec![0, 0, 6]),
        ],
        None,
    );

    let flank_records = flank_change_records(&record);

    assert_eq!(flank_records.len(), 1, "one side changed");
    let snp = &flank_records[0];
    assert_eq!(snp.region().start, Position(102), "the changed base only");
    assert_eq!(snp.region().end, Position(102));
    assert_eq!(snp.alleles(), &[allele(b"A"), allele(b"T")]);
    assert!(
        !snp.is_repeat_tract(),
        "a flank record is a SNP/indel record"
    );
    assert_eq!(genotype_of(&snp.sample_columns()[0]), vec![0, 1]);
    assert_eq!(genotype_of(&snp.sample_columns()[1]), vec![1, 1]);
    assert_eq!(
        snp.sample_columns()[0].read_counts.allele_reads(),
        &[7, 4],
        "the reference and the longer repeat both have the reference flank"
    );
    assert_eq!(snp.sample_columns()[0].read_counts.unexplained_reads(), 1);
    assert_eq!(snp.allele_mapq()[0].reads, 7);
    assert_eq!(snp.allele_mapq()[1].reads, 10);
}

/// A window record whose alleles change only the repeat has no flank record.
#[test]
fn a_repeat_length_change_alone_has_no_flank_record() {
    let record = window_record(
        &[b"CAGAAAAAAAAATCG", b"CAGAAAAAAATCG"],
        vec![called(&[1, 2], vec![0, 5, 4])],
        None,
    );
    assert!(flank_change_records(&record).is_empty());
}

/// **A flank change no sample is called carrying writes no record**: its allele's reads are there,
/// but the file would hold an alternative nobody has.
#[test]
fn a_flank_change_no_call_carries_writes_nothing() {
    let record = window_record(
        &[b"CTGAAAAAAAATCG"],
        vec![called(&[0, 0], vec![9, 1])],
        None,
    );
    assert!(flank_change_records(&record).is_empty());
}

/// **A right-flank change on the window's last base is left out**: its record would sit at the
/// position a deletion starting just past the window is written at.
#[test]
fn a_change_on_the_window_s_last_base_is_left_out() {
    let record = window_record(
        &[b"CAGAAAAAAAATCC", b"CAGAAAAAAAATTG"],
        vec![
            called(&[0, 1], vec![4, 4, 0]),
            called(&[0, 2], vec![4, 0, 4]),
        ],
        None,
    );

    let flank_records = flank_change_records(&record);

    // The second alternative's change is on the window's second-last base, so the trimmed record
    // starts there and ends on the last base: it is written, at 113.
    assert_eq!(flank_records.len(), 1);
    assert_eq!(flank_records[0].region().start, Position(113));
    assert_eq!(
        flank_records[0].alleles(),
        &[allele(b"CG"), allele(b"CC"), allele(b"TG")]
    );

    let only_last_base = window_record(
        &[b"CAGAAAAAAAATCC"],
        vec![called(&[0, 1], vec![4, 4])],
        None,
    );
    assert!(
        flank_change_records(&only_last_base).is_empty(),
        "a change on the last base alone would be written at 114, the window's last base"
    );
}

/// **An allele whose runs the parse did not place between the cuts has no flank**: a sample
/// carrying it is not called in the flank record, and its reads count in `DP` only.
#[test]
fn an_allele_that_does_not_cut_cleanly_is_not_spelled_as_a_flank() {
    let record = window_record(
        &[b"CTGAAAAAAAATCG", b"CAAAAAAAAATCG"],
        vec![
            called(&[0, 1], vec![4, 3, 0]),
            called(&[1, 2], vec![0, 3, 5]),
        ],
        Some(vec![true, true, false]),
    );

    let flank_records = flank_change_records(&record);

    let left = &flank_records[0];
    assert_eq!(left.alleles(), &[allele(b"A"), allele(b"T")]);
    assert_eq!(genotype_of(&left.sample_columns()[0]), vec![0, 1]);
    assert!(
        left.sample_columns()[1].call.genotype().is_none(),
        "the sample carries an allele with no flank, so it is not called"
    );
    assert_eq!(left.sample_columns()[1].read_counts.allele_reads(), &[0, 3]);
    assert_eq!(
        left.sample_columns()[1].read_counts.unexplained_reads(),
        6,
        "the uncut allele's five reads join the one no allele explained"
    );
}

/// A segment record, or a bundle record without window flanks, has no flank record.
#[test]
fn a_record_without_window_flanks_has_none() {
    let mut alleles = vec![allele(REFERENCE), allele(b"CTGAAAAAAAATCG")];
    let columns = vec![called(&[1, 1], vec![0, 8])];
    let record = VcfRecord::new(
        GenomeRegion {
            contig: ContigId(0),
            start: Position(WINDOW_START),
            end: Position(WINDOW_START + REFERENCE.len() as u64 - 1),
        },
        std::mem::take(&mut alleles),
        vec![1.0, 1.0],
        columns,
        vec![
            MapqPool::default(),
            MapqPool {
                reads: 8,
                mapq_sum: 480,
            },
        ],
        None,
        Phred::try_new(100.0).expect("a quality"),
        None,
        FilterVerdict::Pass,
        Some(TractAnnotation::new(Motif::new(b"A").expect("a motif"))),
    );
    assert!(flank_change_records(&record).is_empty());
}

/// **The genotype rows fold onto the flank alleles**: a flank genotype's posterior is the sum of the
/// window genotypes that become it, its likelihood the best of them, and `GQ` and `QUAL` follow.
#[test]
fn genotype_rows_fold_onto_the_flank_genotypes() {
    // Window alleles: 0 reference, 1 the longer repeat (reference flank), 2 the flank SNP.
    // Diploid genotypes in table order: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2.
    let mut column = called(&[1, 2], vec![2, 5, 4]);
    column.genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: vec![-30.0, -12.0, -11.0, -4.0, -1.0, -9.0].into_boxed_slice(),
        posteriors: vec![0.0, 0.01, 0.02, 0.07, 0.85, 0.05].into_boxed_slice(),
    });
    let record = window_record(
        &[b"CAGAAAAAAAAATCG", b"CTGAAAAAAAAATCG"],
        vec![column],
        None,
    );

    let snp = &flank_change_records(&record)[0];
    let rows = snp.sample_columns()[0]
        .genotype_rows
        .as_ref()
        .expect("the rows fold");

    // Flank genotypes 0/0, 0/1, 1/1: {0/0, 0/1, 1/1}, {0/2, 1/2}, {2/2}.
    let expected_posteriors = [0.03, 0.92, 0.05];
    for (got, want) in rows.posteriors.iter().zip(expected_posteriors) {
        assert!((got - want).abs() < 1e-12, "{:?}", rows.posteriors);
    }
    assert_eq!(&*rows.log_likelihoods, &[-11.0, -1.0, -9.0]);
    let quality = snp.sample_columns()[0]
        .call
        .genotype_quality()
        .expect("called")
        .get();
    assert!(
        (quality - 10.969).abs() < 0.01,
        "GQ is the folded posterior's, −10·log₁₀(0.08): {quality}"
    );
    assert!(
        (snp.site_quality.get() - 15.229).abs() < 0.01,
        "QUAL is −10·log₁₀ of the chance of no flank change, 0.03: {}",
        snp.site_quality.get()
    );
}

/// **A sample whose flank record would write a `PL` of 0 for every genotype is not called there**
/// (`vcf_output.md` §7.1), although the window record calls it: its read tells the repeat's lengths
/// apart and stops before the flank.
#[test]
fn a_flank_genotype_with_a_pl_of_zero_throughout_is_a_no_call() {
    // Window genotypes 0/0, 0/1, 1/1, 0/2, 1/2, 2/2; alleles 0 reference, 1 the flank SNP, 2 the
    // longer repeat with the flank SNP, which the sample's read rules out.
    let mut silent = called(&[1, 1], vec![0, 0, 0]);
    silent.genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: vec![0.0, -1e-13, 0.0, -9.0, -9.0, -9.0].into_boxed_slice(),
        posteriors: vec![0.3, 0.2, 0.5, 0.0, 0.0, 0.0].into_boxed_slice(),
    });
    let mut carrier = called(&[1, 2], vec![0, 5, 4]);
    carrier.genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: vec![-30.0, -12.0, -11.0, -12.0, 0.0, -9.0].into_boxed_slice(),
        posteriors: vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0].into_boxed_slice(),
    });
    let record = window_record(
        &[b"CTGAAAAAAAATCG", b"CTGAAAAAAAAATCG"],
        vec![silent.clone(), carrier],
        None,
    );
    let snp = &flank_change_records(&record)[0];
    assert!(snp.sample_columns()[0].call.is_no_call());
    assert_eq!(genotype_of(&snp.sample_columns()[1]), vec![1, 1]);

    // And a flank change nobody else carries gets no record.
    let alone = window_record(&[b"CTGAAAAAAAATCG", b"CTGAAAAAAAAATCG"], vec![silent], None);
    assert!(flank_change_records(&alone).is_empty());
}

/// **A flank record at the window record's own position goes before it on the spill**, one after
/// it goes after; each points at the window record.
#[test]
fn flank_entries_sit_where_the_writer_will_take_them() {
    let contigs = vec![HeaderContig {
        name: "chr1".to_string(),
        length: 1_000_000,
        md5: None,
    }];
    let windows = [WindowCoverage {
        gc_fraction: 0.4,
        mean_depth: 5.0,
    }];
    // A change on the window's first base, and one on the right flank's first base.
    let record = window_record(
        &[b"GAGAAAAAAAAGCG"],
        vec![called(&[1, 1], vec![0, 8])],
        None,
    );

    let entries = entries_for(&record, &windows, &contigs, diploid());

    let summary: Vec<(u64, bool, Option<i8>)> = entries
        .iter()
        .map(|entry| {
            (
                entry.position.get(),
                entry.is_repeat_tract,
                entry.window_record_offset,
            )
        })
        .collect();
    assert_eq!(
        summary,
        vec![
            (101, false, Some(1)),
            (101, true, None),
            (112, false, Some(-1))
        ]
    );
    // The flank records' reads are their own split: the window record's alternative carries both
    // changes, so each flank record's read split equals it.
    assert_eq!(entries[0].samples[0].alt_reads, 8);
    assert_eq!(entries[2].samples[0].alt_reads, 8);
}

/// **Where the record carries the reads over each flank, the flank record counts those**: crossing
/// and partial reads that hold the flank, by the bases they show — the reads a SNP/indel record
/// there would count — and a flank no allele has counts in `DP` only.
#[test]
fn the_flank_record_counts_the_reads_that_hold_the_flank() {
    use crate::calling::allele_candidates::{FlankReads, SampleFlankReads};
    let record = window_record(
        &[b"CAGAAAAAAAAATCG", b"CTGAAAAAAAAATCG"],
        vec![
            called(&[1, 2], vec![2, 5, 4]),
            called(&[0, 0], vec![3, 0, 0]),
        ],
        None,
    );
    let reads = |pairs: &[(&[u8], u32)], covering: u32| FlankReads {
        reads_by_bases: pairs
            .iter()
            .map(|&(bases, reads)| (bases.to_vec().into_boxed_slice(), reads))
            .collect(),
        covering,
    };
    // Only the first sample covered the locus; it shows the change on 9 reads, 4 of them partial.
    let tract = record
        .repeat_tract()
        .cloned()
        .expect("a window record")
        .with_flank_reads(Some(vec![SampleFlankReads {
            sample: 0,
            left: reads(&[(b"CAG", 8), (b"CCG", 1), (b"CTG", 9)], 18),
            right: reads(&[(b"TCG", 15)], 15),
        }]));
    let record = VcfRecord::new(
        record.region(),
        record.alleles().to_vec(),
        record.expected_copies().to_vec(),
        record.sample_columns().to_vec(),
        record.allele_mapq().to_vec(),
        None,
        record.site_quality,
        None,
        record.filter(),
        Some(tract),
    );

    let snp = &flank_change_records(&record)[0];

    assert_eq!(snp.sample_columns()[0].read_counts.allele_reads(), &[8, 9]);
    assert_eq!(
        snp.sample_columns()[0].read_counts.depth(),
        18,
        "the misread flank `CCG` counts in DP only"
    );
    assert_eq!(snp.sample_columns()[1].read_counts.allele_reads(), &[0, 0]);
    assert_eq!(snp.allele_mapq()[1].reads, 9);
    assert_eq!(
        snp.allele_mapq()[1].mapq_sum,
        540,
        "the window alleles' mean, 60"
    );
}

/// **One allele that does not cut cleanly does not zero the flank record's `QUAL`** (review
/// 2026-12-05): a sample homozygous for a clean flank SNP at posterior 0.999 was written with
/// `QUAL` 0 because the window also held an allele with a flank deletion. The window genotypes
/// carry no unclean allele here, so the rows fold whole and `GP` is written.
#[test]
fn an_unclean_allele_does_not_zero_the_flank_record_quality() {
    // Window alleles: 0 reference, 1 the left-flank SNP, 2 a flank deletion (no flank).
    // Diploid genotypes in table order: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2.
    let mut column = called(&[1, 1], vec![0, 8, 0]);
    column.genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: vec![-30.0, -12.0, -1.0, -30.0, -20.0, -30.0].into_boxed_slice(),
        posteriors: vec![0.0, 0.001, 0.999, 0.0, 0.0, 0.0].into_boxed_slice(),
    });
    let record = window_record(
        &[b"CTGAAAAAAAATCG", b"CAAAAAAAAATCG"],
        vec![column],
        Some(vec![true, true, false]),
    );
    let flank_records = flank_change_records(&record);
    let left = &flank_records[0];
    assert_eq!(genotype_of(&left.sample_columns()[0]), vec![1, 1]);
    assert!(
        left.site_quality.get() > 20.0,
        "a sample homozygous for the flank SNP at posterior 0.999, yet QUAL {}",
        left.site_quality.get()
    );
    let rows = left.sample_columns()[0]
        .genotype_rows
        .as_ref()
        .expect("no posterior on the unclean allele, so the rows are written");
    assert_eq!(&*rows.posteriors, &[0.0, 0.001, 0.999]);
}

/// **Posterior on a genotype holding an allele with no flank counts as carrying no flank change**
/// for `QUAL`, is left out of the called genotype's quality, and above 0.0005 leaves `GP` and `PL`
/// unwritten: where that allele's flank bases are unknown, so is that posterior's flank genotype.
#[test]
fn posterior_on_an_unclean_allele_lowers_qual_and_hides_gp() {
    // Genotypes 0/0, 0/1, 1/1, 0/2, 1/2, 2/2; allele 2 has no flank. No carrier: 0/0, 0/2, 2/2.
    let mut column = called(&[1, 1], vec![0, 8, 2]);
    column.genotype_rows = Some(GenotypeRows {
        ploidy: diploid(),
        log_likelihoods: vec![-30.0, -12.0, -1.0, -30.0, -2.0, -30.0].into_boxed_slice(),
        posteriors: vec![0.0, 0.0, 0.7, 0.01, 0.29, 0.0].into_boxed_slice(),
    });
    let record = window_record(
        &[b"CTGAAAAAAAATCG", b"CAAAAAAAAATCG"],
        vec![column],
        Some(vec![true, true, false]),
    );
    let left = &flank_change_records(&record)[0];
    assert!(
        (left.site_quality.get() - 20.0).abs() < 0.01,
        "QUAL is −10·log₁₀(0.01), the posterior on 0/2: {}",
        left.site_quality.get()
    );
    let quality = left.sample_columns()[0]
        .call
        .genotype_quality()
        .expect("called")
        .get();
    assert!(
        (quality - 5.229).abs() < 0.01,
        "GQ is −10·log₁₀(1 − 0.7): the 0.29 on 1/2 is not counted for 1/1: {quality}"
    );
    assert!(
        left.sample_columns()[0].genotype_rows.is_none(),
        "0.30 of the posterior has no flank genotype, so GP and PL are not written"
    );
}
