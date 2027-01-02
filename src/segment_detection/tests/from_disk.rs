//! The detection from psps on disk, through everything that reads them: contigs, pieces, GC
//! content, depth, sites, and the positions followed in no other sample.

use std::path::PathBuf;

use rayon::prelude::*;

use super::super::evidence::read_piece_by;
use super::*;
use crate::cli::{DetectSegmentsArgs, run_detect_segments};
use crate::fasta::ContigEntry;
use crate::locus_generation::{
    LocusKind, ReadWitness, SampleLocusObservations, SequenceObservation, SsrDetail,
};
use crate::psp::writer::PspWriter;
use crate::psp::writer::tests_support::{a_header, a_record};
use crate::psp::{ContigIdentity, Header, ReferenceIdentity};
use crate::reference_info::{
    ReferenceInfo, ReferenceSource, read_reference_info, sibling_fai_path, write_fai,
};
use crate::segment_summary::SegmentSummaryGatherer;
use crate::types::{GenomeRegion, Motif, Position, SummedLogError};

const SAMPLES: usize = 8;
const READS: f64 = 20.0;
/// The first contig, whole, and what of the second has reads: it ends in the second pass's second
/// piece, which answers for what lies beyond 5 Mb.
const LENGTHS: [u32; 2] = [800_700, 5_500_300];
const WITH_READS: [Range<u32>; 2] = [0..800_700, 4_600_000..5_500_300];
/// Where the first three samples have four copies, on the second contig.
const DUPLICATED: Range<u32> = 5_100_000..5_140_000;
const CARRIERS: usize = 3;
/// From where the fourth sample is not inbred, on the second contig.
const OUTBRED_FROM: u32 = 5_300_000;
const OUTBRED: usize = 3;
/// Where the genome is rich in G and C, and has this many times the depth in every sample.
const RICH_DEPTH: f64 = 1.4;
fn is_rich(contig: usize, base: u32) -> bool {
    match contig {
        0 => base >= 400_000,
        _ => (5_050_000..5_250_000).contains(&base),
    }
}
/// A base of the second contig where the fifth sample alone has two reads of another allele among
/// twenty: too few for a site.
const WEAK: u32 = 5_260_100;
const WEAK_SAMPLE: usize = 4;

struct OnDisk {
    directory: tempfile::TempDir,
    psps: Vec<PathBuf>,
    reference: PathBuf,
}

fn bases_of(contig: usize) -> Vec<u8> {
    let mut draws = Draws((contig as u64 + 40) << 32);
    (0..LENGTHS[contig])
        .map(|base| {
            let strong = if is_rich(contig, base) { 0.6 } else { 0.35 };
            match (draws.uniform() < strong, draws.uniform() < 0.5) {
                (true, true) => b'G',
                (true, false) => b'C',
                (false, true) => b'A',
                (false, false) => b'T',
            }
        })
        .collect()
}

fn write_reference(path: &std::path::Path, contigs: &[Vec<u8>]) -> ReferenceInfo {
    let mut text = Vec::new();
    for (name, bases) in ["a", "b"].iter().zip(contigs) {
        text.extend(format!(">{name}\n").bytes());
        for line in bases.chunks(100) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(path, text).expect("the reference is written");
    let info = read_reference_info(ReferenceSource::Fasta {
        fasta: path.to_path_buf(),
        fai: None,
    })
    .expect("the reference reads");
    write_fai(&info.contigs, &sibling_fai_path(path)).expect("its index is written");
    info
}

fn header_of(sample: usize, reference: &ReferenceInfo) -> Header {
    let contigs: Vec<ContigIdentity> = reference
        .contig_list()
        .entries
        .into_iter()
        .map(|ContigEntry { name, length, md5 }| ContigIdentity { name, length, md5 })
        .collect();
    Header {
        sample: format!("S{sample}"),
        reference: ReferenceIdentity {
            name: "reference.fa".to_owned(),
            md5: reference.md5,
        },
        segmentation_inputs: crate::psp::segmentation_section::segmentation_inputs_for_tests(
            &contigs,
        ),
        contigs,
        ..a_header(1_000)
    }
}

/// `reads` reads that show `bases` from end to end, at quality 30.
fn seen(bases: &[u8], reads: f64) -> SequenceObservation {
    let nats = -3.0 * crate::float::ln(10.0) * reads;
    SequenceObservation {
        bases: bases.into(),
        num_obs: reads as u32,
        num_fwd: 0,
        q_sum: SummedLogError::from_nats(nats),
        read_witness: ReadWitness::Complete,
        ..a_record(0, 1, 1).observations.remove(0)
    }
}

fn locus(contig: usize, first: u32, reference: &[u8]) -> SampleLocusObservations {
    SampleLocusObservations {
        region: GenomeRegion {
            contig: ContigId(contig as u32),
            start: Position(u64::from(first) + 1),
            end: Position(u64::from(first) + reference.len() as u64),
        },
        reference_bases: reference.into(),
        ..a_record(contig as u32, u64::from(first) + 1, 1)
    }
}

/// One sample's summary. Stretches without a variant are given as repeats of up to 100 bases, whose
/// depth counts at every base, so that few loci cover much genome.
fn summary_of(sample: usize, contigs: &[Vec<u8>]) -> Vec<u8> {
    let mut gatherer = SegmentSummaryGatherer::new();
    let mut draws = Draws((sample as u64 + 1) << 32);
    let mut variants = Draws(99 << 32);
    for (contig, bases) in contigs.iter().enumerate() {
        for first in WITH_READS[contig].clone().step_by(100) {
            let end = (first + 100).min(WITH_READS[contig].end);
            let duplicated = contig == 1 && sample < CARRIERS && DUPLICATED.contains(&first);
            let depth = READS
                * if duplicated { 2.0 } else { 1.0 }
                * if is_rich(contig, first) {
                    RICH_DEPTH
                } else {
                    1.0
                };
            // A variant in the middle of each window, at frequencies of 0.2 to 0.8.
            let variant = first % WINDOW_BP == 200;
            let copies_differ = contig == 1 && DUPLICATED.contains(&first);
            let weak = contig == 1 && first == WEAK;
            let mut from = first;
            if copies_differ || variant || weak {
                let reference = bases[first as usize];
                let other = if reference == b'A' { b'C' } else { b'A' };
                let alternative = if copies_differ {
                    if duplicated { 0.5 } else { 0.0 }
                } else if variant {
                    let frequency = 0.2 + 0.6 * variants.uniform();
                    // The same draws for every sample, so that all agree on the frequencies.
                    let chromosomes =
                        [0, 1].map(|_| f64::from(u8::from(draws.uniform() < frequency)));
                    let outbred = contig == 1 && sample == OUTBRED && first >= OUTBRED_FROM;
                    if outbred {
                        0.5 * (chromosomes[0] + chromosomes[1])
                    } else {
                        chromosomes[0]
                    }
                } else {
                    0.0
                };
                let mut reads = [
                    draws.count(depth * (1.0 - alternative)),
                    draws.count(depth * alternative),
                ];
                if weak {
                    reads = [18.0, if sample == WEAK_SAMPLE { 4.0 } else { 0.0 }];
                }
                let mut one = locus(contig, first, &bases[first as usize..=first as usize]);
                one.kind = LocusKind::Generic;
                one.observations = [reference, other]
                    .iter()
                    .zip(reads)
                    .filter(|&(_, reads)| reads > 0.0)
                    .map(|(&base, reads)| seen(&[base], reads))
                    .collect();
                gatherer.offer(&one);
                from += 1;
            }
            let stretch = &bases[from as usize..end as usize];
            let reads = draws.count(depth);
            if reads > 0.0 && !stretch.is_empty() {
                let mut one = locus(contig, from, stretch);
                one.kind = LocusKind::Ssr(SsrDetail {
                    motif: Motif::new(b"AT").expect("a motif"),
                    left_flank: Box::default(),
                    right_flank: Box::default(),
                });
                one.observations = vec![seen(stretch, reads)];
                gatherer.offer(&one);
            }
        }
    }
    gatherer.finish()
}

fn the_cohort() -> OnDisk {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let contigs = [bases_of(0), bases_of(1)];
    let reference = directory.path().join("reference.fa");
    let info = write_reference(&reference, &contigs);
    let psps = (0..SAMPLES)
        .into_par_iter()
        .map(|sample| {
            let path = directory.path().join(format!("S{sample}.psp"));
            let mut writer = PspWriter::create(&path, header_of(sample, &info)).expect("a header");
            writer.push(&a_record(0, 1, 1)).expect("a record");
            let _ = writer
                .finish_with_trailer_in_parts(&[b"", &summary_of(sample, &contigs)])
                .expect("it seals");
            path
        })
        .collect();
    OnDisk {
        directory,
        psps,
        reference,
    }
}

impl OnDisk {
    fn readers(&self) -> Vec<SegmentSummaryReader> {
        self.psps
            .iter()
            .map(|path| SegmentSummaryReader::open(path).expect("the summary opens"))
            .collect()
    }
}

/// **From the files to the segments**, on two contigs, the second cut in two pieces: positions,
/// copies, depth, and the coefficient each place is called with.
#[test]
fn segments_are_found_where_they_are_from_psps_on_disk() {
    let cohort = the_cohort();
    let found = detect_segments(
        &mut cohort.readers(),
        &cohort.reference,
        &DetectionSettings {
            piece_mb: 5,
            ..DetectionSettings::default()
        },
        |_| {},
    )
    .expect("it runs");
    let ends = |segments: &[Segment]| -> Vec<(u32, u64, u64)> {
        segments
            .iter()
            .map(|it| (it.contig.get(), it.first, it.last))
            .collect()
    };
    for (at, sample) in found.samples.iter().enumerate() {
        assert_eq!(sample.sample, format!("S{at}"));
        if at < CARRIERS {
            assert_eq!(ends(&sample.duplicated), [(1, 5_100_001, 5_140_000)]);
            let segment = sample.duplicated[0];
            assert!((segment.copies - 4.0).abs() < 0.1, "{segment:?}");
            // The model is fitted from both kinds of ground, so the depth of this one, rich in GC,
            // counts for what it is there.
            assert!((segment.relative_depth - 1.95).abs() < 0.08, "{segment:?}");
        } else {
            assert_eq!(sample.duplicated, [], "{at}");
        }
        let inbred = ends(&sample.inbred);
        let coefficient_at = |base: u64| {
            sample
                .coefficients
                .iter()
                .rfind(|it| it.contig == ContigId(1) && it.first <= base)
                .expect("a contig's first holds from its start")
                .coefficient
        };
        assert!(coefficient_at(5_280_000) > 0.95, "{at}");
        assert_eq!(inbred.len(), 2, "{at}: {inbred:?}");
        assert_eq!((inbred[0].0, inbred[0].1, inbred[1].0), (0, 1, 1), "{at}");
        if at == OUTBRED {
            assert!(inbred[1].2.abs_diff(5_300_000) <= 5_000, "{inbred:?}");
            assert!(coefficient_at(5_320_000) < 0.05);
            // One switch in the megabase and a half with reads, though two pieces see it.
            let megabases = 1.7;
            assert!(
                (sample.switches_per_mb * megabases - 1.0).abs() < 0.2,
                "{}",
                sample.switches_per_mb
            );
        } else {
            assert!(coefficient_at(5_320_000) > 0.95, "{at}");
            assert!(inbred[1].2 >= 5_500_000, "{at}: {inbred:?}");
        }
    }
}

/// **A cohort read a few samples at a time has the same evidence as one read at once**, in groups of which
/// the last is not full.
#[test]
fn the_evidence_does_not_depend_on_how_many_samples_are_read_at_once() {
    let cohort = the_cohort();
    let mut readers = cohort.readers();
    let depths: Vec<Option<OneCopyDepth>> = readers
        .iter()
        .map(|reader| OneCopyDepth::fit(reader.coverage_histogram()).ok())
        .collect();
    let piece = Piece {
        contig: ContigId(1),
        blocks: 4..6,
        core: 4..6,
    };
    let bases = &bases_of(1)[4_000_000..];
    let table = ReadLikelihoodTable::new();
    let mut read = |at_a_time: usize| {
        let evidence = read_piece_by(at_a_time, &mut readers, &piece, bases, &depths, &table);
        // As text, in which a window without depth is equal to itself.
        format!("{:?}", evidence.expect("it reads"))
    };
    let at_once = read(SAMPLES);
    for at_a_time in [1, 3] {
        assert!(read(at_a_time) == at_once, "{at_a_time} at a time");
    }
}

/// **What a piece's evidence says is what the files hold**, in a block that is not its contig's
/// first: depth by window against one copy's at the window's GC content, reads at the sites, and
/// alleles of too few reads for a site.
#[test]
fn a_pieces_evidence_is_what_the_files_hold() {
    let cohort = the_cohort();
    let mut readers = cohort.readers();
    let depths: Vec<Option<OneCopyDepth>> = readers
        .iter()
        .map(|reader| OneCopyDepth::fit(reader.coverage_histogram()).ok())
        .collect();
    let piece = Piece {
        contig: ContigId(1),
        blocks: 4..6,
        core: 5..6,
    };
    let bases = &bases_of(1)[4_000_000..];
    let table = ReadLikelihoodTable::new();
    let evidence = read_piece(&mut readers, &piece, bases, &depths, &table).expect("it reads");
    assert_eq!((evidence.starts_at, evidence.windows), (8_000, 3_001));
    assert_eq!(evidence.core, 2_000..3_001);
    let window_of = |base: u32| (base / WINDOW_BP) as usize - evidence.starts_at;
    let mean = |values: &[f32]| f64::from(values.iter().sum::<f32>()) / values.len() as f64;
    let duplicated = window_of(DUPLICATED.start)..window_of(DUPLICATED.end);
    let weak = window_of(WEAK);
    for (at, sample) in evidence.samples.iter().enumerate() {
        // Nothing before the first read.
        assert_eq!(sample.covered[..1_200], [0; 1_200]);
        assert!(sample.relative_depth[1_199].is_nan());
        assert_eq!(sample.covered[1_200], 500);
        // Ground poor in GC, rich in it, and rich with four copies.
        let poor = mean(&sample.relative_depth[1_200..2_100]);
        let rich = mean(&sample.relative_depth[2_100..duplicated.start]);
        let copied = mean(&sample.relative_depth[duplicated.clone()]);
        assert!((poor - 1.0).abs() < 0.1, "{at}: {poor}");
        assert!((rich - 1.0).abs() < 0.1, "{at}: {rich}");
        let expected = if at < CARRIERS { 2.0 } else { 1.0 };
        assert!((copied - expected).abs() < 0.1, "{at}: {copied}");
        // At the borders the depth is each window's own.
        for (window, here) in [
            (duplicated.start - 1, 1.0),
            (duplicated.start, expected),
            (duplicated.end - 1, expected),
            (duplicated.end, 1.0),
        ] {
            let depth = f64::from(sample.relative_depth[window]);
            assert!((depth - here).abs() < 0.4, "{at}, {window}: {depth}");
        }
        assert!(
            (f64::from(sample.mean_reads[weak]) - READS).abs() < 6.0,
            "{at}"
        );
        let unlisted = sample.unlisted.iter().any(|one| one.position == WEAK + 1);
        assert_eq!(unlisted, at == WEAK_SAMPLE, "{at}: {:?}", sample.unlisted);
    }
    // The first site of the duplication, and its reads.
    let site = evidence.first_site[duplicated.start];
    assert_eq!(evidence.sites[site].position, DUPLICATED.start + 1);
    for (at, sample) in evidence.samples.iter().enumerate() {
        assert_eq!(sample.reads[site][1] > 5, at < CARRIERS, "{at}");
    }
    assert!(!evidence.sites.iter().any(|it| it.position == WEAK + 1));
}

/// **What a window of few reads says**, in a contig of 3 windows. In the first both samples have 20 reads
/// a base, and the second sample a heterozygote: the first sample, which stores nothing at that base,
/// has its reads there as the reference's. In the next window 30 bases have reads, too few for a
/// depth. In the last there is one read a base, which would show a heterozygote half of the times.
#[test]
fn windows_of_few_reads_have_no_depth_and_reveal_little() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let contigs = [b"ACGT".repeat(375)];
    let bases = &contigs[0];
    let info = write_reference(&directory.path().join("reference.fa"), &contigs);
    let mut readers: Vec<SegmentSummaryReader> = [false, true]
        .into_iter()
        .enumerate()
        .map(|(sample, heterozygote)| {
            let mut gatherer = SegmentSummaryGatherer::new();
            let offer =
                |gatherer: &mut SegmentSummaryGatherer, first: usize, end: usize, reads: f64| {
                    let mut one = locus(0, first as u32, &bases[first..end]);
                    one.kind = LocusKind::Ssr(SsrDetail {
                        motif: Motif::new(b"AT").expect("a motif"),
                        left_flank: Box::default(),
                        right_flank: Box::default(),
                    });
                    one.observations = vec![seen(&bases[first..end], reads)];
                    gatherer.offer(&one);
                };
            offer(&mut gatherer, 0, 100, 20.0);
            if heterozygote {
                let mut one = locus(0, 100, &bases[100..101]);
                one.kind = LocusKind::Generic;
                one.observations = vec![seen(b"A", 10.0), seen(b"C", 10.0)];
                gatherer.offer(&one);
            } else {
                offer(&mut gatherer, 100, 101, 20.0);
            }
            for first in (101..500).step_by(57) {
                offer(&mut gatherer, first, first + 57, 20.0);
            }
            offer(&mut gatherer, 500, 530, 20.0);
            for first in (1_000..1_500).step_by(100) {
                offer(&mut gatherer, first, first + 100, 1.0);
            }
            let path = directory.path().join(format!("S{sample}.psp"));
            let mut writer = PspWriter::create(&path, header_of(sample, &info)).expect("a header");
            writer.push(&a_record(0, 1, 1)).expect("a record");
            let _ = writer
                .finish_with_trailer_in_parts(&[b"", &gatherer.finish()])
                .expect("it seals");
            SegmentSummaryReader::open(&path).expect("the summary opens")
        })
        .collect();
    let piece = Piece {
        contig: ContigId(0),
        blocks: 0..1,
        core: 0..1,
    };
    let depths = vec![Some(OneCopyDepth::for_tests(20.0, 0.05)); 2];
    let table = ReadLikelihoodTable::new();
    let evidence = read_piece(&mut readers, &piece, bases, &depths, &table).expect("it reads");
    let [without, with] = &evidence.samples[..] else {
        panic!("two samples");
    };
    assert_eq!(evidence.sites.len(), 1);
    assert_eq!((without.reads[0], with.reads[0]), ([20, 0], [10, 10]));
    assert!((without.relative_depth[0] - 1.0).abs() < 0.05);
    assert_eq!(without.covered, [500, 30, 500]);
    assert!(without.relative_depth[1].is_nan());
    assert!((without.revealing_bases[0] - 500.0).abs() < 1.0);
    assert!((without.revealing_bases[2] - 250.0).abs() < 10.0);
}

/// The command's arguments over the cohort's psps, with `reference`.
fn command(cohort: &OnDisk, reference: PathBuf, output: &str) -> DetectSegmentsArgs {
    DetectSegmentsArgs {
        reference,
        psps: cohort.psps.clone(),
        output: cohort.directory.path().join(output),
        force: false,
        log: Some(cohort.directory.path().join(format!("{output}.log"))),
        threads: 0,
    }
}

/// **A reference with the same contigs and other bases is refused**, and its error says of which
/// sample; the right one gives the segments file, and is indexed if it was not.
#[test]
fn the_command_refuses_another_reference_and_indexes_its_own() {
    let cohort = the_cohort();
    let other = cohort.directory.path().join("other.fa");
    let mut contigs = [bases_of(0), bases_of(1)];
    contigs[1].swap(4_700_000, 4_700_001);
    contigs[1][4_700_002] = if contigs[1][4_700_002] == b'A' {
        b'C'
    } else {
        b'A'
    };
    let _ = write_reference(&other, &contigs);
    let refused = run_detect_segments(&command(&cohort, other, "other.txt"))
        .expect_err("it is another reference");
    let message = refused.to_string();
    assert!(
        message.contains("S0") && message.contains("different reference"),
        "{message}"
    );
    assert!(!cohort.directory.path().join("other.txt").exists());

    let index = sibling_fai_path(&cohort.reference);
    std::fs::remove_file(&index).expect("the index was there");
    let without_index = detect_segments(
        &mut cohort.readers(),
        &cohort.reference,
        &DetectionSettings::default(),
        |_| {},
    )
    .expect_err("the library makes no index");
    assert!(
        without_index.to_string().contains("reference.fa.fai"),
        "{without_index}"
    );
    run_detect_segments(&command(&cohort, cohort.reference.clone(), "segments.txt"))
        .expect("it runs");
    assert!(index.exists());
    let text = std::fs::read_to_string(cohort.directory.path().join("segments.txt"))
        .expect("the segments file");
    let duplicated: Vec<&str> = text
        .lines()
        .filter(|line| line.starts_with("duplicated"))
        .collect();
    assert_eq!(duplicated.len(), CARRIERS);
    assert!(
        duplicated[0].starts_with("duplicated\tS0\tb\t5100001\t5140000\t4.00"),
        "{duplicated:?}"
    );
}

/// **Psps without a segment summary, an older pvc's, are refused before anything else is read**, by
/// `estimate-parameters` and by `dev detect-segments`, each of them counted and the first three
/// named. The reference given here does not exist.
#[test]
fn psps_without_a_summary_are_refused_first() {
    use crate::cli::{EstimateParametersCliError, run_estimate_parameters};
    let directory = tempfile::tempdir().expect("a temporary directory");
    let contigs = [b"ACGT".repeat(50), b"ACGT".repeat(50)];
    let info = write_reference(&directory.path().join("reference.fa"), &contigs);
    let psps: Vec<PathBuf> = (0..6)
        .map(|sample| {
            let path = directory.path().join(format!("S{sample}.psp"));
            let mut writer = PspWriter::create(&path, header_of(sample, &info)).expect("a header");
            writer.push(&a_record(0, 1, 1)).expect("a record");
            let _ = match sample {
                0 | 1 => writer.finish_with_trailer_in_parts(&[
                    b"",
                    &crate::segment_summary::SegmentSummaryGatherer::new().finish(),
                ]),
                _ => writer.finish_with_trailer_in_parts(&[b""]),
            }
            .expect("it seals");
            path
        })
        .collect();
    let cohort = OnDisk {
        reference: directory.path().join("not_there.fa"),
        psps,
        directory,
    };
    let named = |message: String| {
        for part in [
            "4 of the 6 psps hold no segment summary",
            "S2.psp",
            "S4.psp, …",
            "pvc generate-psps",
            "--no-duplicated-segments",
        ] {
            assert!(message.contains(part), "{part:?} is not in: {message}");
        }
        assert!(!message.contains("S5.psp"), "{message}");
    };
    let refused = run_detect_segments(&command(&cohort, cohort.reference.clone(), "apart.txt"))
        .expect_err("no summary");
    named(refused.to_string());
    let output = cohort.directory.path().join("fitted.toml");
    let refused = run_estimate_parameters(&crate::cli::EstimateParametersArgs {
        reference: cohort.reference.clone(),
        catalog: None,
        psps: cohort.psps.clone(),
        output: output.clone(),
        force: false,
        log: None,
        ploidy: 2,
        inbreeding: None,
        sequencing_batches: None,
        start_from: None,
        segments: None,
        no_duplicated_segments: false,
        threads: 0,
    })
    .expect_err("no summary");
    assert!(
        matches!(refused, EstimateParametersCliError::Detection(_)),
        "{refused}"
    );
    named(refused.to_string());
    assert!(!output.exists());
}

/// **The summaries are read in the order of the samples' names, whatever the order the psps are named
/// in**, so that the segments file does not depend on it; and two psps of one sample are refused
/// even with others named between them.
#[test]
fn summaries_are_read_in_name_order_and_one_sample_twice_is_refused() {
    use crate::cli::detect_segments::open_the_summaries;
    let directory = tempfile::tempdir().expect("a temporary directory");
    let contigs = [b"ACGT".repeat(50), b"ACGT".repeat(50)];
    let info = write_reference(&directory.path().join("reference.fa"), &contigs);
    let psp_of = |sample: usize, file: &str| {
        let path = directory.path().join(file);
        let mut writer = PspWriter::create(&path, header_of(sample, &info)).expect("a header");
        writer.push(&a_record(0, 1, 1)).expect("a record");
        let _ = writer
            .finish_with_trailer_in_parts(&[b"", &SegmentSummaryGatherer::new().finish()])
            .expect("it seals");
        path
    };
    let mut psps = vec![psp_of(2, "a.psp"), psp_of(0, "b.psp"), psp_of(1, "c.psp")];
    let names: Vec<String> = open_the_summaries(&psps)
        .expect("they open")
        .iter()
        .map(|reader| reader.sample().to_owned())
        .collect();
    assert_eq!(names, ["S0", "S1", "S2"]);

    psps.push(psp_of(2, "d.psp"));
    let refused = open_the_summaries(&psps).expect_err("S2 is there twice");
    assert!(refused.to_string().contains("S2"), "{refused}");
}

/// **Psps of references whose contigs differ are not taken together**, and the error names two samples.
#[test]
fn psps_whose_contigs_differ_are_refused() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let mut readers: Vec<SegmentSummaryReader> = [50, 60]
        .into_iter()
        .enumerate()
        .map(|(sample, units)| {
            let reference = directory.path().join(format!("{sample}.fa"));
            let info = write_reference(&reference, &[b"ACGT".repeat(units)]);
            let path = directory.path().join(format!("S{sample}.psp"));
            let mut writer = PspWriter::create(&path, header_of(sample, &info)).expect("a header");
            writer.push(&a_record(0, 1, 1)).expect("a record");
            let _ = writer
                .finish_with_trailer_in_parts(&[b"", &SegmentSummaryGatherer::new().finish()])
                .expect("it seals");
            SegmentSummaryReader::open(&path).expect("the summary opens")
        })
        .collect();
    let refused = detect_segments(
        &mut readers,
        &directory.path().join("0.fa"),
        &DetectionSettings::default(),
        |_| {},
    )
    .expect_err("their contigs differ");
    assert!(
        matches!(&refused, SegmentDetectionError::DifferentContigs { sample, other }
            if sample == "S0" && other == "S1"),
        "{refused}"
    );
}
