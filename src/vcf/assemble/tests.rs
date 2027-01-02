//! What the mapper does with a called locus.
//!
//! **These test settled rules against a provisional interface.** If the stream hands over a
//! different shape than [`LocusEvidenceForOutput`], these fixtures change and their assertions
//! do not: what a no-call means, which samples reach `AN`, and where the counts land are
//! decisions with documents behind them.

use super::*;
use crate::calling::{CandidateAlleles, ExpectedAlleleCopies};
use crate::locus_generation::LocusKind;
use crate::parameter_estimation::Provenance;
use crate::types::{AlleleId, ContigId, GenomeRegion, Genotype, Motif, Phred, Ploidy, Position};
use crate::vcf::{format_keys, info_column, sample_columns};

fn quality(phred: f32) -> Phred {
    Phred::try_new(phred).expect("a non-negative finite quality")
}

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("two copies is a genome")
}

fn region() -> GenomeRegion {
    GenomeRegion {
        contig: ContigId(0),
        start: Position(1_000),
        end: Position(1_000),
    }
}

/// A two-allele SNP table.
fn alleles() -> CandidateAlleles {
    let mut table = CandidateAlleles::new(b"A".to_vec().into_boxed_slice(), LocusKind::Generic);
    table.admit(b"T".to_vec().into_boxed_slice());
    table
}

/// Each called sample's rows over `allele_count` alleles, so the assembly can index them.
fn rows_over(calls: Vec<SampleGenotypeCall>, allele_count: usize) -> Vec<SampleGenotypeCall> {
    calls
        .into_iter()
        .map(|call| call.with_rows_over(allele_count))
        .collect()
}

fn called(alleles: &[u16], genotype_quality: f32) -> SampleGenotypeCall {
    called_saying(alleles, genotype_quality, false)
}

/// The same, with **whether the sample's reads said anything** named — the bit that turns a
/// called sample into a `./.`, which since 2026-09-01 the calling loop mints onto the call
/// rather than the emission step being handed it separately.
fn called_saying(
    alleles: &[u16],
    genotype_quality: f32,
    reads_were_uninformative: bool,
) -> SampleGenotypeCall {
    SampleGenotypeCall::Called {
        genotype: Genotype::new(alleles.iter().copied().map(AlleleId).collect()),
        genotype_quality: quality(genotype_quality),
        reads_were_uninformative,
        genotype_rows: crate::calling::placeholder_genotype_rows(),
    }
}

/// A called locus over the two-allele table, with the given per-sample calls.
fn locus(calls: Vec<SampleGenotypeCall>, copies: Vec<f64>, converged: bool) -> LocusInference {
    let table = alleles();
    let calls = rows_over(calls, table.len());
    let expected = ExpectedAlleleCopies::new(copies, &table);
    LocusInference::new(
        region(),
        table,
        calls,
        expected,
        converged,
        3,
        Provenance::FittedHere,
        None,
        quality(0.0),
        None,
    )
}

fn evidence(
    samples: Vec<SampleEvidenceForOutput>,
    filter: FilterVerdict,
) -> LocusEvidenceForOutput {
    let mapq = (0..2)
        .map(|allele| {
            let reads: u64 = samples
                .iter()
                .map(|sample| u64::from(sample.allele_reads[allele]))
                .sum();
            MapqPool {
                reads,
                mapq_sum: reads * 60,
            }
        })
        .collect();
    LocusEvidenceForOutput {
        samples,
        allele_mapq: mapq,
        padding_base: None,
        base_before_left_flank: None,
        corrected_site_quality: quality(120.0),
        artifact_penalties: None,
        repeat_tract: None,
        filter,
    }
}

fn sample(allele_reads: Vec<u32>, unexplained: u32) -> SampleEvidenceForOutput {
    SampleEvidenceForOutput {
        shared_differences: Vec::new(),
        allele_reads,
        reads_no_written_allele_explains: unexplained,
        // No window: this module's fixtures are about what a record states, and no field of a
        // record states one.
        window_coverage: crate::window_coverage::WindowCoverage::absent(),
    }
}

// ---------------------------------------------------------------------------
// The no-call rule — the settled part
// ---------------------------------------------------------------------------

#[test]
fn a_sample_whose_reads_said_nothing_is_written_as_a_no_call() {
    // **The rule the owner settled.** The loop calls such a sample — with a flat likelihood the
    // prior decides alone — and the file must not repeat that as a genotype.
    // **The bit is on the call now**, minted by the loop that scored the sample — which is
    // why the second sample here is built with `called_saying(..., true)` rather than by a
    // flag handed to the emission step beside it.
    let locus = locus(
        vec![called(&[0, 1], 40.0), called_saying(&[0, 0], 3.0, true)],
        vec![3.0, 1.0],
        true,
    );
    let record = assemble_record(
        &locus,
        evidence(
            vec![sample(vec![10, 9], 0), sample(vec![0, 0], 0)],
            FilterVerdict::Pass,
        ),
        RecordReadAlleles::default(),
    );

    let columns = sample_columns(&record, diploid());
    assert_eq!(
        columns,
        "0/1:40:19:10,9:40,0,40:0.333,0.333,0.333\t./.:.:0:0,0:0,0,0:0.333,0.333,0.333"
    );
    // The loop had given the second sample a genotype; the file does not repeat it.
    assert!(matches!(
        locus.per_sample[1],
        SampleGenotypeCall::Called { .. }
    ));
}

#[test]
fn a_sample_the_caller_declined_to_call_is_written_as_a_no_call_too() {
    // The other route, and a different fact: candidate selection cut an allele this sample's
    // reads had earned. One spelling, two reasons.
    let locus = locus(
        vec![called(&[0, 1], 40.0), SampleGenotypeCall::Missing],
        vec![3.0, 1.0],
        true,
    );
    let record = assemble_record(
        &locus,
        evidence(
            vec![sample(vec![10, 9], 0), sample(vec![2, 2], 5)],
            FilterVerdict::Pass,
        ),
        RecordReadAlleles::default(),
    );

    // Its evidence is still written beside the missing call.
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:19:10,9:40,0,40:0.333,0.333,0.333\t./.:.:9:2,2:.:."
    );
}

#[test]
fn a_sample_with_reads_that_spoke_keeps_the_genotype_the_loop_gave_it() {
    let locus = locus(vec![called(&[1, 1], 55.0)], vec![0.2, 1.8], true);
    let record = assemble_record(
        &locus,
        evidence(vec![sample(vec![1, 14], 2)], FilterVerdict::Pass),
        RecordReadAlleles::default(),
    );
    assert_eq!(
        sample_columns(&record, diploid()),
        "1/1:55:17:1,14:40,40,0:0.333,0.333,0.333"
    );
}

#[test]
fn a_sample_written_as_a_no_call_leaves_an_and_ac_alone() {
    // The consequence that reaches the site's own numbers: `AN` counts written genotypes, so a
    // sample the loop scored but the file no-calls is out of it — while its copies stay in the
    // fit `AF` is taken from. The two denominators differ, and that is correct.
    let locus = locus(
        vec![called(&[0, 1], 40.0), called_saying(&[0, 0], 2.0, true)],
        vec![3.0, 1.0],
        true,
    );
    let record = assemble_record(
        &locus,
        evidence(
            vec![sample(vec![6, 6], 0), sample(vec![0, 0], 0)],
            FilterVerdict::Pass,
        ),
        RecordReadAlleles::default(),
    );

    let info = info_column(&record);
    // AN is 2, not 4. AF is 1.0 of 4.0 copies — a quarter, not a half.
    assert!(
        info.starts_with("AF=0.250000;AC=1;AN=2;DP=12;"),
        "got {info}"
    );
}

/// A call of `genotype` whose reads gave these log-likelihoods, in the genotype table's order; the
/// loop found them not exactly equal.
fn called_with_likelihoods(genotype: &[u16], log_likelihoods: &[f64]) -> SampleGenotypeCall {
    SampleGenotypeCall::Called {
        genotype: Genotype::new(genotype.iter().copied().map(AlleleId).collect()),
        genotype_quality: quality(12.0),
        reads_were_uninformative: false,
        genotype_rows: GenotypeRows {
            ploidy: Ploidy::try_new(u8::try_from(genotype.len()).expect("a small ploidy"))
                .expect("at least one copy"),
            log_likelihoods: log_likelihoods.into(),
            posteriors: vec![1.0 / log_likelihoods.len() as f64; log_likelihoods.len()].into(),
        },
    }
}

/// A locus over `table` whose calls keep the rows they were built with.
fn locus_keeping_rows(table: CandidateAlleles, calls: Vec<SampleGenotypeCall>) -> LocusInference {
    let expected = ExpectedAlleleCopies::new(vec![1.0; table.len()], &table);
    LocusInference::new(
        region(),
        table,
        calls,
        expected,
        true,
        3,
        Provenance::FittedHere,
        None,
        quality(0.0),
        None,
    )
}

/// Each sample's `GT` in the record of `locus`, every sample with no read of any allele.
fn written_genotypes(locus: &LocusInference, ploidy: Ploidy) -> Vec<String> {
    let alleles = locus.alleles().len();
    let samples = vec![sample(vec![0; alleles], 1); locus.per_sample.len()];
    let evidence = LocusEvidenceForOutput {
        allele_mapq: vec![MapqPool::default(); alleles],
        ..evidence(vec![sample(vec![0; 2], 0)], FilterVerdict::Pass)
    };
    let record = assemble_record(
        locus,
        LocusEvidenceForOutput {
            samples,
            ..evidence
        },
        RecordReadAlleles::default(),
    );
    sample_columns(&record, ploidy)
        .split('\t')
        .map(|column| column.split(':').next().expect("a GT").to_string())
        .collect()
}

/// **`./.` exactly when the written `PL` is 0 for every genotype** (owner, 2027-01-02).
///
/// The first row is inbA02's at SL4.0ch01_8M:2532375 of the simulated cohort: its likelihoods differ
/// by 1.8e-13, and until 2027-01-02 it was written `1/1`. In the second the largest difference is
/// 0.49 Phred, which `PL` rounds to 0; in the third it is 0.51, which it rounds to 1.
#[test]
fn a_sample_is_written_as_a_no_call_exactly_when_its_pl_is_zero_throughout() {
    let of_phred = |phred: f64| -phred * std::f64::consts::LN_10 / 10.0;
    let locus = locus_keeping_rows(
        alleles(),
        vec![
            called_with_likelihoods(
                &[1, 1],
                &[
                    -0.163_750_578_917_491_95,
                    -0.163_750_578_917_581_27,
                    -0.163_750_578_917_670_64,
                ],
            ),
            called_with_likelihoods(&[0, 0], &[0.0, of_phred(0.2), of_phred(0.49)]),
            called_with_likelihoods(&[0, 0], &[0.0, of_phred(0.2), of_phred(0.51)]),
            called(&[0, 1], 40.0).with_rows_over(2),
        ],
    );
    assert_eq!(
        written_genotypes(&locus, diploid()),
        ["./.", "./.", "0/0", "0/1"]
    );
}

/// The rule at four copies, where a no-call is `./././.`.
#[test]
fn at_ploidy_four_a_pl_of_zero_throughout_is_a_no_call_too() {
    let ploidy = Ploidy::try_new(4).expect("four copies");
    let locus = locus_keeping_rows(
        alleles(),
        vec![
            called_with_likelihoods(&[0, 0, 0, 1], &[-0.5, -0.51, -0.52, -0.53, -0.54]),
            called(&[0, 0, 1, 1], 40.0).with_rows_over(2),
        ],
    );
    assert_eq!(written_genotypes(&locus, ploidy), ["./././.", "0/0/1/1"]);
}

/// **The `PL` judged is the one written, over the alleles the record keeps.** The second sample's
/// one read shows `G`, so its likelihoods tell the genotypes with `G` from the rest; but no sample is
/// called with `G`, and over `A` and `T` its `PL` is `0,0,0`.
///
/// Genotypes in table order: `0/0, 0/1, 1/1, 0/2, 1/2, 2/2`.
#[test]
fn a_pl_left_flat_by_the_alternatives_dropped_is_a_no_call() {
    let locus = locus_keeping_rows(
        three_alleles(),
        vec![
            called(&[0, 1], 40.0).with_rows_over(3),
            called_with_likelihoods(&[0, 0], &[-7.0, -7.0, -7.0, -0.7, -0.7, 0.0]),
        ],
    );
    assert_eq!(written_genotypes(&locus, diploid()), ["0/1", "./."]);
}

/// **A no-call can take the last carrier of an alternative, and the alternative with it, which can
/// leave another sample's `PL` flat.** The second sample alone is called with `G`, and its own reads
/// say nothing; without `G` the third sample's `PL` is `0,0,0`.
#[test]
fn a_no_call_that_drops_an_alternative_can_make_another() {
    let locus = locus_keeping_rows(
        three_alleles(),
        vec![
            called(&[0, 1], 40.0).with_rows_over(3),
            called_with_likelihoods(&[2, 2], &[-1e-13, 0.0, 0.0, 0.0, 0.0, 0.0]),
            called_with_likelihoods(&[0, 0], &[-7.0, -7.0, -7.0, -0.7, -0.7, 0.0]),
        ],
    );
    assert_eq!(written_genotypes(&locus, diploid()), ["0/1", "./.", "./."]);
    assert_eq!(candidates_the_record_writes(&locus), [0, 1]);
}

// ---------------------------------------------------------------------------
// What the mapper reads off the real called locus
// ---------------------------------------------------------------------------

#[test]
fn the_alleles_and_the_fitted_copies_come_from_the_locus_itself() {
    let locus = locus(vec![called(&[0, 1], 40.0)], vec![1.25, 0.75], true);
    let record = assemble_record(
        &locus,
        evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::Pass),
        RecordReadAlleles::default(),
    );

    assert_eq!(record.reference(), b"A");
    assert_eq!(&*record.alternatives()[0], b"T");
    assert_eq!(record.expected_copies(), [1.25, 0.75]);
    assert_eq!(record.region(), region());
}

#[test]
fn an_unconverged_locus_reaches_the_file_on_its_filter() {
    let locus = locus(vec![called(&[0, 1], 40.0)], vec![1.0, 1.0], false);
    let record = assemble_record(
        &locus,
        evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::EmDidNotConverge),
        RecordReadAlleles::default(),
    );
    assert_eq!(record.filter(), FilterVerdict::EmDidNotConverge);
}

#[test]
fn a_tract_annotation_makes_it_a_tract_record() {
    let locus = locus(vec![called(&[0, 1], 40.0)], vec![1.0, 1.0], true);
    let mut inputs = evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::Pass);
    inputs.repeat_tract = Some(TractAnnotation::new(
        Motif::new(b"AT").expect("a two-base motif"),
    ));
    let record = assemble_record(&locus, inputs, RecordReadAlleles::default());

    assert!(record.is_repeat_tract());
    assert_eq!(format_keys(&record), "GT:GQ:DP:AD:PL:GP:REPCN");
}

// ---------------------------------------------------------------------------
// The joins that could silently lie
// ---------------------------------------------------------------------------

#[test]
#[should_panic(expected = "gathered over different cohorts")]
fn evidence_for_a_different_number_of_samples_is_refused() {
    let locus = locus(
        vec![called(&[0, 1], 40.0), called(&[0, 0], 40.0)],
        vec![3.0, 1.0],
        true,
    );
    let _ = assemble_record(
        &locus,
        evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::Pass),
        RecordReadAlleles::default(),
    );
}

#[test]
#[should_panic(expected = "one of them was set by hand")]
fn a_filter_that_disagrees_with_the_loop_about_convergence_is_refused() {
    // The one verdict derivable from the locus itself. If the two could disagree, the file
    // would state a convergence the loop never reported.
    let locus = locus(vec![called(&[0, 1], 40.0)], vec![1.0, 1.0], false);
    let _ = assemble_record(
        &locus,
        evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::Pass),
        RecordReadAlleles::default(),
    );
}

#[test]
#[should_panic(expected = "AD is written one entry per allele")]
fn per_sample_counts_of_the_wrong_width_are_refused() {
    let locus = locus(vec![called(&[0, 1], 40.0)], vec![1.0, 1.0], true);
    let mut inputs = evidence(vec![sample(vec![5, 5], 0)], FilterVerdict::Pass);
    inputs.samples[0].allele_reads = vec![5, 5, 5];
    let _ = assemble_record(&locus, inputs, RecordReadAlleles::default());
}

// ---------------------------------------------------------------------------
// Dropping an alternative no sample's genotype names
// ---------------------------------------------------------------------------

/// A three-allele table — reference `A` against `T` and `G` — so an alternative can survive
/// selection, carry reads, and still take no called copy.
fn three_alleles() -> CandidateAlleles {
    let mut table = CandidateAlleles::new(b"A".to_vec().into_boxed_slice(), LocusKind::Generic);
    table.admit(b"T".to_vec().into_boxed_slice());
    table.admit(b"G".to_vec().into_boxed_slice());
    table
}

fn locus_over_three(calls: Vec<SampleGenotypeCall>, copies: Vec<f64>) -> LocusInference {
    let table = three_alleles();
    let calls = rows_over(calls, table.len());
    let expected = ExpectedAlleleCopies::new(copies, &table);
    LocusInference::new(
        region(),
        table,
        calls,
        expected,
        true,
        3,
        Provenance::FittedHere,
        None,
        quality(0.0),
        None,
    )
}

fn evidence_over_three(samples: Vec<SampleEvidenceForOutput>) -> LocusEvidenceForOutput {
    let mapq = (0..3)
        .map(|allele| {
            let reads: u64 = samples
                .iter()
                .map(|sample| u64::from(sample.allele_reads[allele]))
                .sum();
            MapqPool {
                reads,
                mapq_sum: reads * 60,
            }
        })
        .collect();
    LocusEvidenceForOutput {
        samples,
        allele_mapq: mapq,
        padding_base: None,
        base_before_left_flank: None,
        corrected_site_quality: quality(120.0),
        artifact_penalties: None,
        repeat_tract: None,
        filter: FilterVerdict::Pass,
    }
}

/// **An alternative no genotype names does not reach the file, and its reads are not lost.**
///
/// The sample is called `0/2` — reference and `G` — so `T` takes no copy although three reads
/// matched it. `T` goes, `G` is renumbered from 2 to 1, and the three reads move into
/// `DP − ΣAD`, the column that already means *reads no written allele explains*. `DP` is
/// therefore unchanged at 20, which is the property worth pinning: a trim that lost the reads
/// would report a shallower site than the sample had.
#[test]
fn an_alternative_no_sample_calls_is_dropped_and_its_reads_become_unexplained() {
    let locus = locus_over_three(vec![called(&[0, 2], 40.0)], vec![1.0, 0.0, 1.0]);
    let record = assemble_record(
        &locus,
        evidence_over_three(vec![sample(vec![9, 3, 8], 0)]),
        RecordReadAlleles::default(),
    );

    assert_eq!(
        record
            .alleles()
            .iter()
            .map(|allele| String::from_utf8_lossy(allele).into_owned())
            .collect::<Vec<_>>(),
        vec!["A", "G"],
        "the alternative no genotype named is gone and the reference stays first",
    );
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:20:9,8:40,0,40:0.333,0.333,0.333",
        "the call is renumbered onto the surviving table, and DP still counts all 20 reads \
         with the dropped allele's three in DP − ΣAD",
    );
}

/// **A read allele on the dropped alternative goes with it, and one on a renumbered allele follows
/// it** (read phase spec §2.3, step 2): `T` (2 reads) is dropped and `G` moves from 2 to 1.
#[test]
fn the_read_alleles_are_renumbered_with_the_alternatives_the_record_keeps() {
    use crate::read_phase::capture::ReadAllele;
    use crate::read_phase::record_reads::SampleReadAllele;
    let locus = locus_over_three(vec![called(&[0, 2], 40.0)], vec![1.0, 0.0, 1.0]);
    let evidence = evidence_over_three(vec![sample(vec![9, 3, 8], 0)]);
    let read_allele = |read, allele| SampleReadAllele {
        sample: 0,
        read_allele: ReadAllele {
            read,
            allele,
            error_phred: 30,
        },
    };
    let read_alleles = RecordReadAlleles::from_merge(
        vec![
            read_allele(1, 0),
            read_allele(2, 1),
            read_allele(3, 2),
            read_allele(4, 1),
        ],
        Some,
    );
    let record = assemble_record(&locus, evidence, read_alleles);
    let kept: Vec<(u64, u32)> = record
        .read_alleles()
        .entries()
        .iter()
        .map(|entry| (entry.read_allele.read, entry.read_allele.allele))
        .collect();
    assert_eq!(kept, vec![(1, 0), (3, 1)]);
}

/// **An alternative some sample does call stays, whatever the others say.**
///
/// Two samples, one calling `T` and the other `G`: both alternatives are named somewhere, so
/// the table is untouched and no genotype moves. The guard against a trim that keys on one
/// sample's call rather than on the cohort's.
#[test]
fn an_alternative_one_sample_calls_survives_for_the_whole_cohort() {
    let locus = locus_over_three(
        vec![called(&[0, 1], 40.0), called(&[0, 2], 35.0)],
        vec![2.0, 1.0, 1.0],
    );
    let record = assemble_record(
        &locus,
        evidence_over_three(vec![sample(vec![9, 8, 0], 0), sample(vec![7, 0, 6], 0)]),
        RecordReadAlleles::default(),
    );

    assert_eq!(
        record.alleles().len(),
        3,
        "both alternatives are called somewhere"
    );
    assert_eq!(
        sample_columns(&record, diploid()),
        "0/1:40:17:9,8,0:40,0,40,40,40,40:0.167,0.167,0.167,0.167,0.167,0.167\t0/2:35:13:7,0,6:40,40,40,0,40,40:0.167,0.167,0.167,0.167,0.167,0.167",
        "and neither sample's call is renumbered",
    );
}

/// **A record no sample calls anything at is left exactly as it is.**
///
/// A refused locus writes every sample as a no-call (spec §8), so no genotype names any allele.
/// Applied literally the rule would empty the `ALT` column of the one record whose whole purpose
/// is to say the caller could not decide — so it does not fire at all.
#[test]
fn a_record_every_sample_no_calls_keeps_its_alternatives() {
    let locus = locus_over_three(vec![called_saying(&[0, 0], 3.0, true)], vec![2.0, 0.0, 0.0]);
    let record = assemble_record(
        &locus,
        evidence_over_three(vec![sample(vec![0, 0, 0], 4)]),
        RecordReadAlleles::default(),
    );

    assert_eq!(
        record.alleles().len(),
        3,
        "no genotype names an allele, so there is nothing to trim against and the record \
         states the alternatives it was called over",
    );
    assert_eq!(
        sample_columns(&record, diploid()),
        "./.:.:4:0,0,0:0,0,0,0,0,0:0.167,0.167,0.167,0.167,0.167,0.167"
    );
}

/// Reference `A` against the SNP `T` and the deletion of the `A` itself, which the table holds
/// as an empty allele and the file writes behind a padding base.
fn snp_and_deletion() -> CandidateAlleles {
    let mut table = CandidateAlleles::new(b"A".to_vec().into_boxed_slice(), LocusKind::Generic);
    table.admit(b"T".to_vec().into_boxed_slice());
    table.admit(Vec::new().into_boxed_slice());
    table
}

fn padded_record(calls: Vec<SampleGenotypeCall>, reads: Vec<u32>) -> VcfRecord {
    let table = snp_and_deletion();
    let calls = rows_over(calls, table.len());
    let copies = vec![1.0; 3];
    let expected = ExpectedAlleleCopies::new(copies, &table);
    let locus = LocusInference::new(
        region(),
        table,
        calls,
        expected,
        true,
        3,
        Provenance::FittedHere,
        None,
        quality(0.0),
        None,
    );
    let evidence = LocusEvidenceForOutput {
        padding_base: Some(PaddingBase::Left(b'C')),
        ..evidence_over_three(vec![sample(reads, 0)])
    };
    assemble_record(&locus, evidence, RecordReadAlleles::default())
}

/// **A deletion no sample calls takes its padding base with it.**
///
/// The padding base is resolved over the whole candidate table, before any sample is called,
/// and the table here needs one because the deletion is empty. The sample is called `0/1` on
/// the SNP, so the deletion is dropped and every allele left spells bases: a record carrying
/// the base anyway is one `VcfRecord::new` refuses. This is what stopped the 2,169-sample
/// tomato run on 2026-09-30 at about SL4.0ch01:78 Mb.
#[test]
fn a_dropped_deletion_leaves_a_record_with_no_padding_base() {
    let record = padded_record(vec![called(&[0, 1], 40.0)], vec![9, 8, 2]);

    assert_eq!(
        record.alleles().len(),
        2,
        "the uncalled deletion is dropped"
    );
    assert_eq!(
        record.padding_base(),
        None,
        "a SNP record needs no padding base once the deletion that needed one is gone",
    );
}

/// **A deletion some sample calls keeps its padding base.** The guard against a fix that drops
/// the base whenever anything is dropped.
#[test]
fn a_called_deletion_keeps_its_padding_base() {
    let record = padded_record(vec![called(&[0, 2], 40.0)], vec![9, 2, 8]);

    assert_eq!(record.alleles().len(), 2, "the uncalled SNP is dropped");
    assert_eq!(record.padding_base(), Some(PaddingBase::Left(b'C')));
}

/// **A record is widened over each allele's reach into the flanks as the generic path places
/// it** (`str_edge_deletion_alleles.md` §5.8). `AG` ×3 between flanks `TTCG` and `CCAA`:
/// allele 1, `AGAG`, is a plain contraction, but the generic path left-aligns the deletion one
/// base into the flank — the flank's `G` and the repeat's `A` — so it reaches one base left;
/// allele 2, `AGAG` missing the right flank's `C`, reaches one base right. The record takes one
/// base each side, each allele spelled over it, and `REPCN` still counts the repeat.
#[test]
fn a_tract_record_is_widened_over_its_alleles_reach_into_the_flanks() {
    use crate::locus_generation::{FlankDeletion, SsrDetail};
    let detail = SsrDetail {
        motif: Motif::new(b"AG").expect("a motif"),
        left_flank: Box::from(&b"TTCG"[..]),
        right_flank: Box::from(&b"CCAA"[..]),
    };
    let alleles: Vec<Box<[u8]>> = vec![
        Box::from(&b"AGAGAG"[..]),
        Box::from(&b"AGAG"[..]),
        Box::from(&b"AGAG"[..]),
    ];
    let deletions = [
        FlankDeletion::NONE,
        FlankDeletion::NONE,
        FlankDeletion { left: 0, right: 1 },
    ];
    let widened = WidenedTract::over(
        &alleles,
        &deletions,
        (&detail.left_flank, &detail.right_flank),
        None,
    )
    .expect("a reach");
    assert_eq!((widened.left, widened.right), (1, 1));
    assert_eq!(
        widened.alleles,
        vec![
            Box::from(&b"GAGAGAGC"[..]),
            Box::from(&b"GAGAGC"[..]),
            Box::from(&b"GAGAG"[..]),
        ]
    );
    assert_eq!(widened.flank_bases_per_allele, vec![2, 2, 1]);
    assert_eq!(widened.reach_per_allele, vec![(0, 0), (1, 0), (0, 1)]);
    assert_eq!(widened.padding_base, Some(PaddingBase::Left(b'C')));
    let annotation = TractAnnotation::new(detail.motif).widened(TractWidening {
        left: 1,
        right: 1,
        flank_bases_per_allele: widened.flank_bases_per_allele.clone(),
        reach_per_allele: widened.reach_per_allele.clone(),
        base_before: widened.base_before,
    });
    assert_eq!(
        annotation.repeat_copies_of_allele(0, &widened.alleles[0]),
        3
    );
    assert_eq!(
        annotation.repeat_copies_of_allele(2, &widened.alleles[2]),
        2
    );

    // Nothing reaches a flank: the record stays over the tract.
    let plain = [FlankDeletion::NONE; 3];
    let expansion: Vec<Box<[u8]>> = vec![
        Box::from(&b"AGAGAG"[..]),
        Box::from(&b"AGAGAGAG"[..]),
        Box::from(&b"AGAGAGAGAG"[..]),
    ];
    assert!(
        WidenedTract::over(
            &expansion,
            &plain,
            (&detail.left_flank, &detail.right_flank),
            None,
        )
        .is_none()
    );
}

/// **A deletion that spends the whole left flank is padded with the reference base before it**
/// (`str_edge_deletion_alleles.md` §5.8, `vcf_output.md` §5).
///
/// `AG` ×3 after the two-base flank `CG`: allele 1 deletes the whole tract and both flank bases,
/// so it comes out empty over a record widened two bases left — the whole flank. No base the locus
/// holds lies before that record; the reference's `T` does. Taking the base after the record
/// instead, as the widening did, stopped the 2,174-sample tomato run on 2026-10-24: a right-hand
/// padding base is only legal at a contig's first base, and `VcfRecord::new` refuses it elsewhere.
#[test]
fn a_deletion_spending_the_whole_left_flank_is_padded_with_the_base_before_it() {
    use crate::locus_generation::FlankDeletion;
    let (left_flank, right_flank): (&[u8], &[u8]) = (b"CG", b"CCAA");
    let alleles: Vec<Box<[u8]>> = vec![Box::from(&b"AGAGAG"[..]), Box::from(&b""[..])];
    let deletions = [FlankDeletion::NONE, FlankDeletion { left: 2, right: 0 }];

    let widened = WidenedTract::over(&alleles, &deletions, (left_flank, right_flank), Some(b'T'))
        .expect("a reach");

    assert_eq!(
        (widened.left, widened.right),
        (2, 0),
        "the reach spends the flank"
    );
    assert_eq!(
        widened.alleles,
        vec![Box::from(&b"CGAGAGAG"[..]), Box::from(&b""[..])],
    );
    assert_eq!(widened.padding_base, Some(PaddingBase::Left(b'T')));

    // Where the flank starts at the contig's first base nothing lies before it, and the base
    // after the record is the one VCF asks for.
    let at_contig_start =
        WidenedTract::over(&alleles, &deletions, (left_flank, right_flank), None).expect("a reach");
    assert_eq!(at_contig_start.padding_base, Some(PaddingBase::Right(b'C')));
}

/// **Dropping an allele keeps the rows of the genotypes over the rest, in order** (spec §7.2): of
/// `0/0, 0/1, 1/1, 0/2, 1/2, 2/2`, dropping allele 1 leaves entries 0, 3 and 5 — `0/0, 0/2, 2/2`,
/// which over the renumbered alleles are `0/0, 0/1, 1/1` — and the posteriors left are divided by
/// what they sum to.
#[test]
fn dropping_an_allele_keeps_the_rows_of_the_genotypes_over_the_rest() {
    let rows = GenotypeRows {
        ploidy: Ploidy::try_new(2).expect("a ploidy"),
        log_likelihoods: Box::new([0.0, -1.0, -2.0, -3.0, -4.0, -5.0]),
        posteriors: Box::new([0.1, 0.1, 0.1, 0.2, 0.2, 0.3]),
    };
    let kept = rows_over_kept_alleles(&rows, &[true, false, true]);
    assert_eq!(&*kept.log_likelihoods, &[0.0, -3.0, -5.0]);
    for (written, expected) in kept
        .posteriors
        .iter()
        .zip([1.0 / 6.0, 2.0 / 6.0, 3.0 / 6.0])
    {
        assert!((written - expected).abs() < 1e-12, "{:?}", kept.posteriors);
    }
}

/// **The order claim, checked against the table at three copies**: every entry kept after dropping
/// allele 2 of four is, renumbered, the genotype the table over the three kept alleles has at that
/// position.
#[test]
fn the_rows_kept_follow_the_table_over_the_kept_alleles() {
    let ploidy = Ploidy::try_new(3).expect("a ploidy");
    let old = GenotypeTable::build(ploidy, 4);
    let new = GenotypeTable::build(ploidy, 3);
    let index: Vec<f64> = (0..old.genotype_count()).map(|g| g as f64).collect();
    let rows = GenotypeRows {
        ploidy,
        log_likelihoods: index.clone().into(),
        posteriors: vec![1.0; index.len()].into(),
    };
    let kept = rows_over_kept_alleles(&rows, &[true, true, false, true]);
    assert_eq!(kept.log_likelihoods.len(), new.genotype_count());
    for (position, &old_index) in kept.log_likelihoods.iter().enumerate() {
        let copies = old
            .allele_counts_of(GenotypeIdx(old_index as u32))
            .expect("an old genotype");
        let renumbered = [copies[0], copies[1], copies[3]];
        assert_eq!(
            new.allele_counts_of(GenotypeIdx(position as u32)),
            Some(&renumbered[..]),
            "kept entry {position} was old genotype {old_index}"
        );
        assert_eq!(copies[2], 0, "a kept genotype names no dropped allele");
    }
}
