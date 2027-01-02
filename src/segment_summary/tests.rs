//! The storing rule and the depth on hand-built loci, the bytes against what they were made from,
//! and the summary of a walked sample.

use std::path::{Path, PathBuf};

use super::encoding::{TAIL_BYTES, TAIL_MAGIC};
use super::gatherer::{LN_2_STEPS, LN_3_HALVES_STEPS, a_heterozygote_is_likelier_than_misreads};
use super::*;
use crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk;
use crate::locus_generation::{
    LocusKind, LocusLen, ReadWitness, SampleLocusObservations, SequenceObservation, SsrDetail,
};
use crate::psp::PspReader;
use crate::psp::writer::PspWriter;
use crate::psp::writer::tests_support::{a_file, a_finished_psp, a_header, a_record};
use crate::run::test_fixtures::{a_census_plan_over, gatherer_over};
use crate::types::{GenomeRegion, Motif, SummedLogError};
use crate::window_coverage::SampleHistogram;

/// One observation: `reads` reads showing `bases`, each with an error probability of
/// `10^(-quality/10)`.
fn seen(bases: &[u8], reads: u32, quality: f64) -> SequenceObservation {
    let nats = -quality / 10.0 * crate::float::ln(10.0) * f64::from(reads);
    SequenceObservation {
        bases: bases.into(),
        num_obs: reads,
        num_fwd: 0,
        q_sum: SummedLogError::from_nats(nats),
        ..a_record(0, 1, 1).observations.remove(0)
    }
}

/// An ordinary locus at `position` of contig `contig` over the reference bases `reference`.
fn locus(
    contig: u32,
    position: u64,
    reference: &[u8],
    observations: Vec<SequenceObservation>,
) -> SampleLocusObservations {
    SampleLocusObservations {
        region: GenomeRegion {
            contig: ContigId(contig),
            start: Position(position),
            end: Position(position + reference.len() as u64 - 1),
        },
        reference_bases: reference.into(),
        observations,
        ..a_record(contig, position, 1)
    }
}

/// `reads` reads showing the reference base `A` at `position`.
fn reference_only(contig: u32, position: u64, reads: u32) -> SampleLocusObservations {
    locus(contig, position, b"A", vec![seen(b"A", reads, 30.0)])
}

/// The summary of `loci`, sealed in a psp behind `census` and opened again.
fn summary_of(
    loci: &[SampleLocusObservations],
    census: &[u8],
) -> (tempfile::TempDir, PathBuf, SegmentSummaryReader) {
    let mut gatherer = SegmentSummaryGatherer::new();
    for locus in loci {
        gatherer.offer(locus);
    }
    let (directory, path) = a_psp_closed_with(&[census, &gatherer.finish()]);
    let reader = SegmentSummaryReader::open(&path).expect("the summary opens");
    (directory, path, reader)
}

fn a_psp_closed_with(trailer: &[&[u8]]) -> (tempfile::TempDir, PathBuf) {
    let (directory, path) = a_file();
    let mut writer = PspWriter::create(&path, a_header(1_000)).expect("a header");
    writer.push(&a_record(0, 1, 1)).expect("a record");
    let _ = writer
        .finish_with_trailer_in_parts(trailer)
        .expect("it seals");
    (directory, path)
}

fn block(reader: &mut SegmentSummaryReader, contig: u32, number: u32) -> SummaryBlock {
    let mut block = SummaryBlock::default();
    let place = BlockPlace {
        contig: ContigId(contig),
        number,
    };
    reader
        .read_block(place, &mut block, &mut BlockBuffers::default())
        .expect("the block reads");
    block
}

/// Every block of the summary in the psp at `path`, in order.
fn every_block(path: &Path) -> Vec<SummaryBlock> {
    let mut reader = SegmentSummaryReader::open(path).expect("the summary opens");
    let places: Vec<_> = reader.block_places().collect();
    places
        .iter()
        .map(|place| block(&mut reader, place.contig.get(), place.number))
        .collect()
}

// ---------------------------------------------------------------------
// Which positions are stored
// ---------------------------------------------------------------------

#[test]
fn the_rules_two_constants_are_the_logarithms_they_are_named_for() {
    let steps = |x: f64| SummedLogError::from_nats(crate::float::ln(x)).steps();
    assert_eq!(LN_2_STEPS, steps(2.0));
    assert_eq!(LN_3_HALVES_STEPS, steps(1.5));
}

/// The rule against the two likelihoods it stands for, over depths of 1 to 400 reads and
/// qualities of 5 to 40: a disagreement is allowed only where they are within the rounding of the
/// steps.
#[test]
fn the_rule_compares_the_two_likelihoods() {
    let ln = crate::float::ln;
    for reference_reads in [0u32, 1, 2, 3, 7, 15, 30, 100, 400] {
        for allele_reads in [1u32, 2, 3, 5, 10, 20, 60, 200] {
            for quality in [5.0, 10.0, 20.0, 30.0, 40.0] {
                let error = seen(b"C", allele_reads, quality).q_sum;
                let heterozygote = f64::from(reference_reads + allele_reads) * ln(0.5);
                let misreads = error.nats() - f64::from(allele_reads) * ln(3.0);
                let margin = heterozygote - misreads;
                if margin.abs() < 0.1 {
                    continue;
                }
                assert_eq!(
                    a_heterozygote_is_likelier_than_misreads(reference_reads, allele_reads, error),
                    margin > 0.0,
                    "{reference_reads} reference, {allele_reads} other reads at Q{quality}",
                );
            }
        }
    }
    assert!(
        !a_heterozygote_is_likelier_than_misreads(0, 0, SummedLogError::from_nats(0.0)),
        "an allele no read shows is never stored for",
    );
}

/// One good read of another base is stored at 3 reads and not at 30, where three are.
#[test]
fn a_position_is_stored_where_a_heterozygote_is_the_better_explanation() {
    let (_directory, _path, mut reader) = summary_of(
        &[
            locus(0, 10, b"A", vec![seen(b"A", 2, 30.0), seen(b"C", 1, 30.0)]),
            locus(0, 11, b"A", vec![seen(b"A", 29, 30.0), seen(b"C", 1, 30.0)]),
            locus(0, 12, b"A", vec![seen(b"A", 27, 30.0), seen(b"C", 3, 30.0)]),
            // The same three reads at Q8 are likelier misreads.
            locus(0, 13, b"A", vec![seen(b"A", 27, 30.0), seen(b"C", 3, 8.0)]),
            reference_only(0, 14, 30),
        ],
        b"",
    );
    let block = block(&mut reader, 0, 0);
    let stored: Vec<_> = block
        .allele_reads()
        .iter()
        .map(|it| {
            (
                it.position.get(),
                it.of(ShownAllele::Reference),
                it.of(ShownAllele::C),
                it.total(),
            )
        })
        .collect();
    assert_eq!(stored, [(10, 2, 1, 3), (12, 27, 3, 30)]);
}

/// A deletion is counted at the base before it, as another allele; a base read as something else
/// there keeps its own letter; and a read that ends before the deletion shows the reference.
#[test]
fn a_locus_widened_by_a_deletion_is_counted_at_its_first_base() {
    let three = LocusLen::from_positions(3);
    let begins = SequenceObservation {
        read_witness: ReadWitness::from_left(1, three).expect("one position"),
        ..seen(b"A", 2, 30.0)
    };
    let ends = SequenceObservation {
        read_witness: ReadWitness::from_right(1, three).expect("one position"),
        ..seen(b"G", 5, 30.0)
    };
    let (_directory, _path, mut reader) = summary_of(
        &[locus(
            0,
            20,
            b"ACG",
            vec![
                seen(b"ACG", 6, 30.0),
                seen(b"A", 4, 30.0),
                seen(b"ACGT", 1, 30.0),
                seen(b"TCG", 3, 30.0),
                begins,
                ends,
            ],
        )],
        b"",
    );
    let block = block(&mut reader, 0, 0);
    let [stored] = block.allele_reads() else {
        panic!("one position is stored: {:?}", block.allele_reads());
    };
    assert_eq!(stored.position, Position(20));
    assert_eq!(stored.of(ShownAllele::Reference), 8);
    assert_eq!(stored.of(ShownAllele::Other), 5);
    assert_eq!(stored.of(ShownAllele::T), 3);
    assert_eq!(
        stored.total(),
        block.depth_sum(0),
        "the reads by allele add up to the depth, without the reads that do not reach the base",
    );
    assert!(
        !block.is_covered(Position(21)),
        "the deleted bases are other loci's"
    );
}

// ---------------------------------------------------------------------
// Depth
// ---------------------------------------------------------------------

/// Windows and blocks start at reference coordinates, a contig has its own blocks, and positions
/// no read covers are told apart from covered ones.
#[test]
fn depth_is_summed_over_windows_and_uncovered_positions_are_listed() {
    let edge = u64::from(BLOCK_BP);
    let mut loci = vec![
        reference_only(0, 100, 4),
        reference_only(0, 101, 6),
        // A locus no read covers, and one with no reference base.
        locus(0, 102, b"A", vec![]),
        locus(0, 103, b"N", vec![seen(b"A", 3, 30.0)]),
        reference_only(0, 104, 8),
        reference_only(0, edge, 5),
        reference_only(0, edge + 1, 7),
    ];
    loci[4].reads_discarded_by_cap = 2;
    loci.push(reference_only(2, 3 * edge + 250, 9));
    let (_directory, _path, mut reader) = summary_of(&loci, b"");

    let places: Vec<_> = reader
        .block_places()
        .map(|place| (place.contig.get(), place.number))
        .collect();
    assert_eq!(places, [(0, 0), (0, 1), (2, 3)]);

    let first = block(&mut reader, 0, 0);
    assert_eq!((first.depth_sum(0), first.covered_positions(0)), (4, 1));
    assert_eq!((first.depth_sum(1), first.covered_positions(1)), (16, 2));
    assert_eq!(first.mean_depth(1), Some(8.0));
    assert_eq!(first.mean_depth(2), None);
    assert_eq!(first.window_count(), 10_000);
    assert_eq!(first.depth_sum(9_999), 5);
    assert_eq!(
        first.evidence_at(Position(101)),
        EvidenceAtPosition::ReferenceWithExpectedReads(8.0),
    );
    for uncovered in [99, 102, 103, 105, edge + 1] {
        assert_eq!(
            first.evidence_at(Position(uncovered)),
            EvidenceAtPosition::NoReads,
            "position {uncovered}",
        );
    }

    let second = block(&mut reader, 0, 1);
    assert_eq!((second.depth_sum(0), second.window_count()), (7, 1));
    let other_contig = block(&mut reader, 2, 3);
    assert_eq!(other_contig.depth_sum(2), 9);
    assert_eq!(other_contig.depth_sum(400_000), 0);

    let empty = block(&mut reader, 1, 0);
    assert_eq!(empty.window_count(), 0);
    assert_eq!(
        empty.evidence_at(Position(100)),
        EvidenceAtPosition::NoReads
    );
}

/// A repeat gives its depth at every one of its positions, on both sides of a block's edge, and no
/// position of it is stored by allele.
#[test]
fn a_repeat_across_a_blocks_edge_gives_depth_to_both_blocks() {
    let edge = u64::from(BLOCK_BP);
    let mut repeat = locus(
        0,
        edge - 1,
        b"ATAT",
        vec![seen(b"ATAT", 5, 30.0), seen(b"ATATAT", 5, 30.0)],
    );
    repeat.kind = LocusKind::Ssr(SsrDetail {
        motif: Motif::new(b"AT").expect("a motif"),
        left_flank: Box::default(),
        right_flank: Box::default(),
    });
    let (_directory, _path, mut reader) = summary_of(&[repeat], b"");
    let before = block(&mut reader, 0, 0);
    let after = block(&mut reader, 0, 1);
    assert_eq!(
        (before.depth_sum(9_999), before.covered_positions(9_999)),
        (20, 2)
    );
    assert_eq!((after.depth_sum(0), after.covered_positions(0)), (20, 2));
    assert!(before.allele_reads().is_empty() && after.allele_reads().is_empty());
}

// ---------------------------------------------------------------------
// The bytes
// ---------------------------------------------------------------------

/// A sample with no covered position has a summary that says so.
#[test]
fn a_sample_with_no_reads_has_an_empty_summary() {
    let (_directory, _path, reader) = summary_of(&[], b"a census");
    assert_eq!(reader.block_places().count(), 0);
    assert_eq!(
        *reader.coverage_histogram(),
        SampleHistogram::NoWindowFinalised
    );
}

/// What is read back is what was gathered, for depths and stored positions that vary: compared with
/// the block a gatherer holds before it is encoded.
#[test]
fn a_block_is_read_back_as_it_was_gathered() {
    let mut random = 7u64;
    let mut draw = |below: u64| {
        random = crate::splitmix::splitmix64(random);
        random % below
    };
    let mut loci = Vec::new();
    let mut expected_depth = std::collections::BTreeMap::new();
    let mut position = 1;
    while position < 60_000 {
        let depth = draw(70_000) as u32 >> draw(16);
        let other = draw(u64::from(depth) + 1) as u32 >> draw(8);
        loci.push(locus(
            0,
            position,
            b"A",
            vec![seen(b"A", depth - other, 30.0), seen(b"G", other, 30.0)],
        ));
        expected_depth.insert(position, (depth, other));
        position += 1 + draw(3) * draw(120);
    }
    let (_directory, _path, mut reader) = summary_of(&loci, b"");
    let block = block(&mut reader, 0, 0);
    for window in 0..600usize {
        let first = window as u64 * 100 + 1;
        let here = expected_depth.range(first..first + 100);
        let sum: u32 = here.clone().map(|(_, (depth, _))| depth).sum();
        let covered = here.filter(|(_, (depth, _))| *depth > 0).count() as u32;
        assert_eq!(block.depth_sum(window), sum, "window {window}");
        assert_eq!(block.covered_positions(window), covered, "window {window}");
    }
    assert!(block.allele_reads().len() > 100);
    for (&position, &(depth, other)) in &expected_depth {
        match block.evidence_at(Position(position)) {
            EvidenceAtPosition::NoReads => assert_eq!(depth, 0, "position {position}"),
            EvidenceAtPosition::Counted(stored) => {
                assert_eq!(stored.of(ShownAllele::G), other);
                assert_eq!(stored.of(ShownAllele::Reference), depth - other);
            }
            EvidenceAtPosition::ReferenceWithExpectedReads(_) => assert!(
                !a_heterozygote_is_likelier_than_misreads(
                    depth - other,
                    other,
                    seen(b"G", other, 30.0).q_sum
                ),
                "position {position} has {other} of {depth} reads and is not stored",
            ),
        }
    }
}

/// A psp whose trailer holds no summary gives the error that names the command, and its whole
/// trailer is its census.
#[test]
fn a_psp_written_before_summaries_says_which_command_makes_one() {
    for (_directory, path) in [
        a_finished_psp(),
        a_psp_closed_with(&[]),
        a_psp_closed_with(&[&[7; TAIL_BYTES + 20]]),
    ] {
        let error = SegmentSummaryReader::open(&path).expect_err("there is no summary");
        assert!(
            matches!(error, SegmentSummaryError::NoSummary { .. }),
            "{error:?}"
        );
        assert!(error.to_string().contains("generate-psps"), "{error}");
        let psp = PspReader::open(&path).expect("the psp is good");
        assert_eq!(
            census_extent_in(&psp).expect("the trailer reads"),
            (psp.footer().trailer_offset, psp.footer().trailer_bytes),
        );
    }
}

/// The census is what is left of the trailer when the summary is taken off its end, whatever the
/// summary's version; and a summary of another version is refused as that, not as damage.
#[test]
fn a_summary_of_another_version_is_refused_and_leaves_the_census_readable() {
    let census = b"a census of some length";
    let mut summary = SegmentSummaryGatherer::new().finish();
    let version_at = summary.len() - TAIL_MAGIC.len() - 2;
    summary[version_at] = 9;
    let (_directory, path) = a_psp_closed_with(&[census, &summary]);
    let error = SegmentSummaryReader::open(&path).expect_err("version 9");
    assert!(
        matches!(error, SegmentSummaryError::AnotherVersion { found: 9, .. }),
        "{error:?}"
    );
    let psp = PspReader::open(&path).expect("the psp is good");
    let (_, bytes) = census_extent_in(&psp).expect("the trailer reads");
    assert_eq!(bytes, census.len() as u64);
}

/// **A summary with a changed byte is refused or reads the same**: the head and the tail are refused
/// at the opening, and a block when it is read. What reads the same is a bit of a zstd frame's
/// header that does not bear on its contents, which zstd's checksum covers.
#[test]
fn a_changed_byte_never_changes_what_is_read() {
    let mut gatherer = SegmentSummaryGatherer::new();
    for position in 1..400 {
        gatherer.offer(&locus(
            0,
            position * 3,
            b"A",
            vec![
                seen(b"A", 2, 30.0),
                seen(b"T", 1 + position as u32 % 3, 30.0),
            ],
        ));
    }
    let good = gatherer.finish();
    let (_directory, path) = a_psp_closed_with(&[b"census", &good]);
    let blocks = every_block(&path);
    let mut refused = 0;
    for at in 0..good.len() {
        let mut changed = good.clone();
        changed[at] ^= 0x10;
        let (_directory, path) = a_psp_closed_with(&[b"census", &changed]);
        let read = SegmentSummaryReader::open(&path).and_then(|mut reader| {
            let places: Vec<_> = reader.block_places().collect();
            places
                .into_iter()
                .map(|place| {
                    let mut block = SummaryBlock::default();
                    reader
                        .read_block(place, &mut block, &mut BlockBuffers::default())
                        .map(|()| block)
                })
                .collect::<Result<Vec<_>, _>>()
        });
        match read {
            Ok(read) => assert_eq!(read, blocks, "byte {at} of {}", good.len()),
            Err(_) => refused += 1,
        }
    }
    assert!(refused > good.len() * 9 / 10, "{refused} of {}", good.len());
}

// ---------------------------------------------------------------------
// A walked sample
// ---------------------------------------------------------------------

/// **The walk's summary is the one its psp's records give**, and the bytes before it are the
/// census. So a summary can always be checked against, or made again from, the records.
#[test]
fn a_walked_psps_summary_is_the_one_its_records_give() {
    use crate::parameter_estimation::joint::census_file::decode_census;

    let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let (segmentation, plan) = a_census_plan_over(&cohort.reference, &cohort.catalog);
    let path = cohort.directory.path().join("walked.psp");
    let written = gatherer_over(
        &cohort.alignments[0],
        &cohort.reference,
        &segmentation,
        Some(&plan),
    )
    .write_psp_and_report(&path)
    .expect("the walk writes its psp");

    let mut psp = PspReader::open(&path).expect("the psp opens");
    let trailer = psp.trailer().expect("the trailer reads");
    let mut again = SegmentSummaryGatherer::new();
    for record in psp.records().expect("the records read") {
        let record = record.expect("a record").record.expect("built");
        again.offer(&record);
    }
    let (census, summary) = trailer.split_at(written.census_bytes as usize);
    assert_eq!(summary.len() as u64, written.segment_summary_bytes);
    assert_eq!(again.finish(), summary);
    assert_eq!(
        census_extent_in(&psp).expect("the trailer reads"),
        (psp.footer().trailer_offset, written.census_bytes),
    );
    let _ = decode_census(census).expect("what is before the summary is a whole census");

    let blocks = every_block(&path);
    assert!(
        blocks.iter().any(|block| !block.allele_reads().is_empty()),
        "the sample varies, so the comparison above covered stored positions",
    );
}

/// **The same bytes on one thread and on several.** The walk runs in a pool of each size.
#[test]
fn the_summary_does_not_depend_on_the_number_of_threads() {
    let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let (segmentation, plan) = a_census_plan_over(&cohort.reference, &cohort.catalog);
    let trailers = [1usize, 2, 5].map(|threads| {
        let path = cohort.directory.path().join(format!("{threads}.psp"));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("a pool");
        let written = pool.install(|| {
            gatherer_over(
                &cohort.alignments[0],
                &cohort.reference,
                &segmentation,
                Some(&plan),
            )
            .write_psp_and_report(&path)
            .expect("the walk writes its psp")
        });
        assert!(written.segment_summary_bytes > 0);
        PspReader::open(&path)
            .expect("the psp opens")
            .trailer()
            .expect("the trailer reads")
    });
    assert_eq!(trailers[0], trailers[1]);
    assert_eq!(trailers[0], trailers[2]);
}
