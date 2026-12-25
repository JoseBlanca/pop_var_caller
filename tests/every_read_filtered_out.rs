//! **A sample whose every read the read filters drop, as a person runs pvc**: the `pvc` binary
//! itself, on one sample whose reads all have mapping quality 0.
//!
//! Both routes end with exit status 0 and files that hold nothing: `call-from-alignments` a VCF
//! with no record, `generate-psps` a psp with no locus. What only the process can show is that
//! the terminal says why, in a warning that names the sample and the reads each filter dropped,
//! and that the log holds the same warning (review of 2026-12-25,
//! `doc/devel/reports/reviews/behaviour_across_input_range_2026-12-25.md` §4).

use std::fs::File;
use std::path::Path;
use std::process::{Command, Output};

use noodles_bam as bam;
use noodles_csi::binning_index::Indexer;
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex;
use noodles_sam as sam;
use noodles_sam::alignment::Record as _;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::io::Write as _;
use noodles_sam::alignment::record::cigar::op::{Kind, Op};
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record::{Flags, MappingQuality};
use noodles_sam::alignment::record_buf::data::field::Value;
use noodles_sam::alignment::record_buf::{Cigar, QualityScores, Sequence};

const CONTIG: &str = "chr01";
const CONTIG_LENGTH: usize = 600;
const SAMPLE: &str = "lowmapq";
/// How many reads the alignment file holds.
const READS: usize = CONTIG_LENGTH / 5;

/// Run `pvc` with `arguments` from `directory`; it must end with exit status 0.
fn pvc(directory: &Path, arguments: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_pvc"));
    command.args(arguments).current_dir(directory);
    // Whatever the test suite was started under, no measurement switch reaches this run.
    for (variable, _) in std::env::vars() {
        if variable.starts_with("PVC_") {
            command.env_remove(variable);
        }
    }
    let output = command.output().expect("pvc starts");
    assert!(
        output.status.success(),
        "pvc {} failed:\n{}",
        arguments.join(" "),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// The chromosome's bases: no base equal to the one before it, so nothing in it is a repeat.
fn the_bases() -> Vec<u8> {
    let mut bases = Vec::with_capacity(CONTIG_LENGTH);
    let mut state: u32 = 0x5EED_1234;
    while bases.len() < CONTIG_LENGTH {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        let base = b"ACGT"[((state >> 16) & 3) as usize];
        if bases.last() != Some(&base) {
            bases.push(base);
        }
    }
    bases
}

/// **The sample's alignment file, with its index**: [`READS`] reads of up to 100 bases that
/// match the reference, starting every 5 bases, **every one at mapping quality 0**.
fn an_alignment_file_at_mapping_quality_zero(directory: &Path, bases: &[u8]) {
    let header: sam::Header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:{CONTIG}\tLN:{CONTIG_LENGTH}\n\
         @RG\tID:rg-{SAMPLE}\tSM:{SAMPLE}\n"
    )
    .parse()
    .expect("the SAM header parses");
    let path = directory.join(format!("{SAMPLE}.bam"));
    let mut writer = bam::io::Writer::new(File::create(&path).expect("the BAM is created"));
    writer.write_header(&header).expect("the header is written");
    for index in 0..READS {
        let start = index * 5;
        let sequence = bases[start..(start + 100).min(CONTIG_LENGTH)].to_vec();
        let mut record = RecordBuf::builder()
            .set_name(format!("{SAMPLE}-r{index}").as_bytes())
            .set_reference_sequence_id(0)
            .set_flags(Flags::empty())
            .set_mapping_quality(MappingQuality::new(0).expect("a mapping quality"))
            .set_alignment_start(
                noodles_core::Position::try_from(start + 1).expect("a 1-based position"),
            )
            .set_cigar(Cigar::from(vec![Op::new(Kind::Match, sequence.len())]))
            .set_quality_scores(QualityScores::from(vec![35_u8; sequence.len()]))
            .set_sequence(Sequence::from(sequence))
            .build();
        record.data_mut().insert(
            Tag::READ_GROUP,
            Value::String(format!("rg-{SAMPLE}").into_bytes().into()),
        );
        writer
            .write_alignment_record(&header, &record)
            .expect("the read is written");
    }
    writer.try_finish().expect("the BAM is finished");

    // pvc refuses an unindexed file and never builds an index itself.
    let mut reader = bam::io::reader::Builder
        .build_from_path(&path)
        .expect("the BAM opens");
    reader.read_header().expect("the header reads");
    let mut indexer: Indexer<BinnedIndex> = Indexer::new(14, 6);
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = bam::Record::default();
    while reader.read_record(&mut record).expect("a read") != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let placed = (
            record
                .reference_sequence_id()
                .expect("a chromosome")
                .expect("it reads"),
            record
                .alignment_start()
                .expect("a start")
                .expect("it reads"),
            record.alignment_end().expect("an end").expect("it reads"),
            true,
        );
        indexer
            .add_record(Some(placed), Chunk::new(chunk_start, chunk_end))
            .expect("the read is indexed");
        chunk_start = chunk_end;
    }
    noodles_csi::fs::write(
        directory.join(format!("{SAMPLE}.bam.csi")),
        &indexer.build(1),
    )
    .expect("the index is written");
}

/// The reference, its repeat catalogue and the alignment file, in `here`.
fn the_inputs(here: &Path) {
    let bases = the_bases();
    let text = std::str::from_utf8(&bases).expect("ACGT is text");
    std::fs::write(here.join("genome.fa"), format!(">{CONTIG}\n{text}\n"))
        .expect("the reference is written");
    pvc(here, &["repeat-catalog", "--reference", "genome.fa"]);
    an_alignment_file_at_mapping_quality_zero(here, &bases);
}

/// **The one warning line about the sample**, from a terminal's or a log's text: the line that
/// says every read was dropped. Panics, showing the text, where there is not exactly one.
fn the_warning_in(text: &str) -> &str {
    let lines: Vec<&str> = text
        .lines()
        .filter(|line| line.contains("every read of the sample"))
        .collect();
    assert_eq!(lines.len(), 1, "one line says it, in:\n{text}");
    lines[0]
}

/// **The words of the warning that both commands share**: the sample, how many reads were
/// dropped, and by which filter. A read is counted once by each kind of ground's reader that
/// meets it, so the number is read from the line and must be at least the file's [`READS`].
fn the_reads_the_warning_counts(warning: &str) -> usize {
    let opening = format!("every read of the sample {SAMPLE} (");
    let after = warning
        .split_once(&opening)
        .unwrap_or_else(|| panic!("the warning names the sample: {warning}"))
        .1;
    let (count, rest) = after
        .split_once(" reads: ")
        .unwrap_or_else(|| panic!("and how many reads: {warning}"));
    let count: usize = count.parse().expect("a number of reads");
    assert!(
        rest.starts_with(&format!(
            "{count} mapping quality too low) was dropped by the read filters, so "
        )),
        "every one of them for its mapping quality, and no other filter is named: {warning}"
    );
    count
}

/// **`generate-psps` warns on the terminal and in the psp's log**, and still writes the psp.
#[test]
fn generate_psps_warns_that_the_filters_dropped_every_read_of_the_sample() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    the_inputs(here);

    let output = pvc(
        here,
        &[
            "generate-psps",
            "--reference",
            "genome.fa",
            "--alignment",
            &format!("{SAMPLE}.bam"),
            "--output-dir",
            "psps/",
        ],
    );

    let terminal = String::from_utf8_lossy(&output.stderr);
    let warning = the_warning_in(&terminal);
    assert!(warning.starts_with("warning: every read"), "{warning}");
    assert!(
        warning.ends_with("so the psp holds no evidence for it"),
        "{warning}"
    );
    let dropped = the_reads_the_warning_counts(warning);
    assert!(dropped >= READS, "{dropped} of the file's {READS} reads");
    assert!(
        here.join(format!("psps/{SAMPLE}.psp")).is_file(),
        "the psp is written all the same"
    );
    let log = std::fs::read_to_string(here.join(format!("psps/{SAMPLE}.psp.log")))
        .expect("the psp's log");
    let logged = the_warning_in(&log);
    assert!(
        logged.contains(" WARN "),
        "a warning in the log too: {logged}"
    );
    assert_eq!(the_reads_the_warning_counts(logged), dropped);
    assert!(
        log.contains(&format!(
            "reads: 0 reads kept, {dropped} dropped by the read filters ({dropped} mapping \
             quality too low)"
        )),
        "and the sample's own counts: {log}"
    );
}

/// **`call-from-alignments` warns on the terminal and in its log**, and still writes a VCF, with
/// no record in it.
#[test]
fn call_from_alignments_warns_that_the_filters_dropped_every_read_of_the_sample() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    the_inputs(here);

    let output = pvc(
        here,
        &[
            "call-from-alignments",
            "--reference",
            "genome.fa",
            "--defaults",
            "--output",
            "direct.vcf",
            "--log",
            "direct.log",
            "--alignment",
            &format!("{SAMPLE}.bam"),
        ],
    );

    let terminal = String::from_utf8_lossy(&output.stderr);
    let warning = the_warning_in(&terminal);
    assert!(warning.starts_with("warning: every read"), "{warning}");
    assert!(
        warning.ends_with("so no genotype is written for it"),
        "{warning}"
    );
    let dropped = the_reads_the_warning_counts(warning);
    assert!(dropped >= READS, "{dropped} of the file's {READS} reads");
    let vcf = std::fs::read_to_string(here.join("direct.vcf")).expect("the VCF");
    assert!(
        vcf.lines().all(|line| line.starts_with('#')),
        "the VCF holds its header and no record"
    );
    let log = std::fs::read_to_string(here.join("direct.log")).expect("the log");
    let logged = the_warning_in(&log);
    assert!(
        logged.contains(" WARN "),
        "a warning in the log too: {logged}"
    );
    assert_eq!(the_reads_the_warning_counts(logged), dropped);
}
