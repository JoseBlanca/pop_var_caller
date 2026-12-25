//! **`pvc` on psp files whose reads were prepared under different settings**, as a person meets
//! it: the binary writes the psps, and is then asked to fit and to call them.
//!
//! The library's tests (`src/run/read_preparation_provenance.rs`) pin what is said and what is
//! refused, from headers built by hand. These add what only the process can show:
//!
//! - a setting reaches the file from the environment of the run that wrote it, and a cohort
//!   whose files hold two values of it is refused by `call-from-psps` and by
//!   `estimate-parameters`, with a failing exit status and no output file;
//! - calling re-reads an indel cut short by the read-end rule **its files record**, whatever
//!   its own environment says, and takes a file with no record as written before the
//!   read-level rule.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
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

/// Run `pvc` with `arguments`, from `directory`, with the `PVC_*` switches given and no other:
/// those of the test's own environment are taken away, so two runs differ only in what the test
/// sets.
fn pvc(directory: &Path, switches: &[(&str, &str)], arguments: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_pvc"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("PVC_") {
            command.env_remove(name);
        }
    }
    command
        .envs(switches.iter().copied())
        .args(arguments)
        .current_dir(directory)
        .output()
        .expect("pvc starts")
}

/// `outcome`'s terminal text, after checking that the run succeeded.
fn printed_by(outcome: &Output) -> String {
    let printed = String::from_utf8_lossy(&outcome.stderr).into_owned();
    assert!(outcome.status.success(), "{printed}");
    printed
}

/// Where the reference's deletion begins: the 0-based position of the base before it.
const BEFORE_THE_DELETION: usize = 300;

/// The six bases one chromosome copy of the sample lacks.
const DELETED: &[u8; 6] = b"ACGTCG";

/// The bases after them: the same six but for the last, then five of them again. The deletion
/// can be written anywhere along `ACGTCGACGTC`, so that is the locus, and the deletion's allele
/// there is `TACGTC`. A read that carries the deletion and stops within six bases of the locus
/// spells `TACGTC` and then the reference past the locus, `AACGTC`, which is the locus with its
/// `G` read as `A`; a read with that substitution and no deletion spells the same bases. **The
/// substitution is the deletion cut short** (`indel_read_end.md` §5).
const AFTER_THE_DELETION: &[u8; 12] = b"ACGTCAACGTCT";

/// One contig, `chr1`, of 600 mixed bases, holding `T`, [`DELETED`] and [`AFTER_THE_DELETION`]
/// from [`BEFORE_THE_DELETION`] on.
fn the_reference_bases() -> Vec<u8> {
    let mut state: u32 = 12_345;
    let mut bases: Vec<u8> = (0..600)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            b"ACGT"[(state >> 16) as usize % 4]
        })
        .collect();
    bases[BEFORE_THE_DELETION] = b'T';
    bases[BEFORE_THE_DELETION + 1..BEFORE_THE_DELETION + 7].copy_from_slice(DELETED);
    bases[BEFORE_THE_DELETION + 7..BEFORE_THE_DELETION + 19].copy_from_slice(AFTER_THE_DELETION);
    bases
}

fn a_reference(directory: &Path) -> PathBuf {
    let path = directory.join("ref.fa");
    let mut fasta = File::create(&path).expect("the FASTA is created");
    writeln!(
        fasta,
        ">chr1\n{}",
        String::from_utf8(the_reference_bases()).expect("ACGT is text")
    )
    .expect("the FASTA is written");
    path
}

/// **The reads of a sample that carries the deletion on one chromosome copy and the
/// substitution on the other**: 16 reads of each, of 120 bases, every one crossing the locus
/// with 30 bases or more to spare, half lying mostly left of it and half mostly right. The
/// shape of GIAB HG06807 chr14:73,937,068, a true `1|2`.
///
/// No read stops near the locus, so the read-level rule changes none of them: the psp holds the
/// same reads whichever read-end rule it was written under, and only calling differs.
fn the_reads_of_a_deletion_and_a_snp(read_group: &str) -> Vec<RecordBuf> {
    const READ: usize = 120;
    let reference = the_reference_bases();
    let mut reads = Vec::new();
    for index in 0..16 {
        let start = BEFORE_THE_DELETION - 90 + 4 * index;
        let before = BEFORE_THE_DELETION + 1 - start;
        let after_from = BEFORE_THE_DELETION + 7;

        let mut with_the_deletion = reference[start..=BEFORE_THE_DELETION].to_vec();
        with_the_deletion.extend_from_slice(&reference[after_from..after_from + READ - before]);
        let deletion_cigar = vec![
            Op::new(Kind::Match, before),
            Op::new(Kind::Deletion, DELETED.len()),
            Op::new(Kind::Match, READ - before),
        ];

        let mut with_the_snp = reference[start..start + READ].to_vec();
        with_the_snp[BEFORE_THE_DELETION + 6 - start] = b'A';

        for (kind, sequence, cigar) in [
            ("del", with_the_deletion, deletion_cigar),
            ("snp", with_the_snp, vec![Op::new(Kind::Match, READ)]),
        ] {
            let flags = if index % 2 == 0 {
                Flags::empty()
            } else {
                Flags::REVERSE_COMPLEMENTED
            };
            let mut record = RecordBuf::builder()
                .set_name(format!("{kind}-{index}").as_bytes())
                .set_reference_sequence_id(0)
                .set_flags(flags)
                .set_mapping_quality(MappingQuality::new(60).expect("mapq in range"))
                .set_alignment_start(
                    noodles_core::Position::try_from(start + 1).expect("a 1-based position"),
                )
                .set_cigar(Cigar::from(cigar))
                .set_quality_scores(QualityScores::from(vec![35_u8; sequence.len()]))
                .set_sequence(Sequence::from(sequence))
                .build();
            record.data_mut().insert(
                Tag::READ_GROUP,
                Value::String(read_group.as_bytes().to_vec().into()),
            );
            reads.push(record);
        }
    }
    reads
}

/// A BAM of the sample `sample` over the reference, holding `reads`, with its `.csi` beside it.
/// pvc refuses an unindexed file and never builds an index itself.
fn an_alignment_file(directory: &Path, sample: &str, reads: &[RecordBuf]) -> PathBuf {
    let header: sam::Header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:600\n@RG\tID:rg-{sample}\tSM:{sample}\n"
    )
    .parse()
    .expect("the SAM header parses");
    let path = directory.join(format!("{sample}.bam"));
    let mut writer = bam::io::Writer::new(File::create(&path).expect("the BAM is created"));
    writer.write_header(&header).expect("the header is written");
    for read in reads {
        writer
            .write_alignment_record(&header, read)
            .expect("the read is written");
    }
    writer.try_finish().expect("the BAM is finished");

    // One chunk a read, as `samtools index -c` would give: 16 kb leaf bins, depth 6.
    let mut reader = bam::io::reader::Builder
        .build_from_path(&path)
        .expect("the BAM opens");
    reader.read_header().expect("the header reads");
    let mut indexer: Indexer<BinnedIndex> = Indexer::new(14, 6);
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = bam::Record::default();
    while reader.read_record(&mut record).expect("a record reads") != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let context = (
            record
                .reference_sequence_id()
                .expect("a mapped read")
                .expect("a contig"),
            record
                .alignment_start()
                .expect("a mapped read")
                .expect("a start"),
            record
                .alignment_end()
                .expect("a mapped read")
                .expect("an end"),
            true,
        );
        indexer
            .add_record(Some(context), Chunk::new(chunk_start, chunk_end))
            .expect("the index takes the read");
        chunk_start = chunk_end;
    }
    noodles_csi::fs::write(
        directory.join(format!("{sample}.bam.csi")),
        &indexer.build(1),
    )
    .expect("the index is written");
    path
}

/// Write `sample`'s psp into `output_dir`, from `reads`, under the switches given.
fn walk(
    here: &Path,
    reference: &str,
    sample: &str,
    reads: &[RecordBuf],
    switches: &[(&str, &str)],
    output_dir: &str,
) {
    let alignments = an_alignment_file(here, sample, reads);
    let outcome = pvc(
        here,
        switches,
        &[
            "generate-psps",
            "--reference",
            reference,
            "--alignment",
            alignments.to_str().expect("a UTF-8 path"),
            "--generic-path-only",
            "--output-dir",
            output_dir,
        ],
    );
    printed_by(&outcome);
}

/// **A copy of `psp` as a pvc before 2026-12-24 wrote it: with no record of how its reads were
/// prepared.** Every `read-preparation-` key of the header is respelled, at the same length, as
/// a key no reader looks for, and so is `commit`: the header is the same number of bytes, so
/// nothing after it moves, and it reads as a header that records neither.
fn without_the_record(psp: &Path, copy: &Path) {
    let mut bytes = std::fs::read(psp).expect("the psp reads");
    let mut respelled = 0;
    for (written, unread) in [
        (&b"read-preparation-"[..], &b"read-preparatiom-"[..]),
        (&b"\ncommit = "[..], &b"\ncommis = "[..]),
    ] {
        let mut from = 0;
        while let Some(at) = bytes[from..]
            .windows(written.len())
            .position(|window| window == written)
        {
            bytes[from + at..from + at + written.len()].copy_from_slice(unread);
            from += at + written.len();
            respelled += 1;
        }
    }
    assert_eq!(respelled, 14, "thirteen settings and the commit");
    std::fs::write(copy, bytes).expect("the copy is written");
}

/// The records of a VCF: its lines that are not header lines.
fn records_of(vcf: &Path) -> Vec<String> {
    std::fs::read_to_string(vcf)
        .expect("the VCF reads")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

/// **Two psps written with shift-check reaches of 500 and 60 are refused together**, by
/// `call-from-psps` and by `estimate-parameters`: a failing exit status, the setting, both values
/// and both files on the terminal, and no output file. Two written alike are called, with the
/// settings in the log and not on the terminal.
#[test]
fn pvc_refuses_psps_prepared_under_different_settings() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "today", &[], &[], "psps");
    walk(here, reference, "alike", &[], &[], "psps");
    walk(
        here,
        reference,
        "lastweek",
        &[],
        &[("PVC_SHIFT_REACH", "60")],
        "psps",
    );
    let refusal = "the psps were written under different read-preparation settings: \
                   read-preparation-shift-check-reach-bp is 500 (psps/today.psp) and 60 \
                   (psps/lastweek.psp); write them again under one, with `pvc generate-psps`";

    let call = pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "psps/today.psp",
            "--psp",
            "psps/lastweek.psp",
            "--defaults",
            "--output",
            "mixed.vcf",
        ],
    );
    let printed = String::from_utf8_lossy(&call.stderr);
    assert_eq!(call.status.code(), Some(1), "{printed}");
    assert!(
        printed.contains(refusal),
        "call-from-psps prints:\n{printed}"
    );
    assert!(!here.join("mixed.vcf").exists(), "no VCF is written");

    let fit = pvc(
        here,
        &[],
        &[
            "estimate-parameters",
            "--reference",
            reference,
            "--psp",
            "psps/today.psp",
            "--psp",
            "psps/lastweek.psp",
            "--output",
            "mixed.toml",
        ],
    );
    let printed = String::from_utf8_lossy(&fit.stderr);
    assert_eq!(fit.status.code(), Some(1), "{printed}");
    assert!(
        printed.contains(refusal),
        "estimate-parameters prints:\n{printed}"
    );
    assert!(
        !here.join("mixed.toml").exists(),
        "no parameters file is written"
    );

    std::fs::create_dir(here.join("alike")).expect("a directory for the second run");
    let printed = printed_by(&pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "psps/today.psp",
            "--psp",
            "psps/alike.psp",
            "--defaults",
            "--output",
            "alike/calls.vcf",
        ],
    ));
    assert!(here.join("alike/calls.vcf").exists(), "{printed}");
    assert!(
        !printed.contains("read-preparation-"),
        "the terminal is not given the list, which is the log's:\n{printed}"
    );
    let log = std::fs::read_to_string(here.join("alike/pvc_calls.log")).expect("the run's log");
    for line in [
        "build that wrote the psp files: commit ",
        "read-preparation-shift-check-reach-bp = 500",
        "read-end rule calling re-reads indels cut short by: reads (recorded in the psp files)",
    ] {
        assert!(log.contains(line), "the log holds {line:?}:\n{log}");
    }
}

/// **Whether rewritten read ends regain their base qualities reaches the psp from the
/// environment of the run that wrote it**: `true` by default, `false` under
/// `PVC_SHIFT_RESTORE=off`, and a cohort of one file of each is refused by that setting's name.
/// The library's tests cannot show this: the switch is read once a process, so in one test
/// process it has one value.
#[test]
fn pvc_records_whether_rewritten_ends_regained_their_qualities() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "regained", &[], &[], "psps");
    walk(
        here,
        reference,
        "lowered",
        &[],
        &[("PVC_SHIFT_RESTORE", "off")],
        "psps",
    );
    let call = pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "psps/regained.psp",
            "--psp",
            "psps/lowered.psp",
            "--defaults",
            "--output",
            "mixed.vcf",
        ],
    );
    let printed = String::from_utf8_lossy(&call.stderr);
    assert_eq!(call.status.code(), Some(1), "{printed}");
    assert!(
        printed.contains(
            "read-preparation-rewritten-ends-regain-quality is true (psps/regained.psp) and \
             false (psps/lowered.psp)"
        ),
        "call-from-psps prints:\n{printed}"
    );
    assert!(!here.join("mixed.vcf").exists(), "no VCF is written");
}

/// **Calling re-reads an indel cut short by the rule its psp files record, not by its own
/// environment**, on a sample with a deletion on one chromosome copy and, on the other, the
/// substitution that spells the deletion cut short.
///
/// - Psps written under the read-level rule (the default) keep the substitution: both alleles
///   are called. So they are when the calling run itself is told `one-base`.
/// - Psps written under `one-base`, the default before 2026-12-22, have the substitution's reads
///   re-read as the deletion cut short, as calling did then: the substitution is not called.
///   So they are by a calling run under today's default.
/// - A psp with no record is called as the second kind, with a warning that says so.
/// - A psp with no record beside one written under the read-level rule is refused.
#[test]
fn pvc_calls_by_the_read_end_rule_its_psps_record() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    let one_base: &[(&str, &str)] = &[("PVC_INDEL_READ_END", "one-base")];
    walk(
        here,
        reference,
        "carrier",
        &the_reads_of_a_deletion_and_a_snp("rg-carrier"),
        &[],
        "under_the_rule",
    );
    walk(
        here,
        reference,
        "carrier",
        &the_reads_of_a_deletion_and_a_snp("rg-carrier"),
        one_base,
        "before_the_rule",
    );
    std::fs::create_dir(here.join("no_record")).expect("a directory for the old psp");
    without_the_record(
        &here.join("under_the_rule/carrier.psp"),
        &here.join("no_record/carrier.psp"),
    );

    let call = |psp_dir: &str, switches: &[(&str, &str)], output_dir: &str| {
        std::fs::create_dir(here.join(output_dir)).expect("a directory for the run");
        let output = format!("{output_dir}/calls.vcf");
        let printed = printed_by(&pvc(
            here,
            switches,
            &[
                "call-from-psps",
                "--reference",
                reference,
                "--psp",
                psp_dir,
                "--defaults",
                "--output",
                &output,
            ],
        ));
        (records_of(&here.join(output)), printed)
    };
    let names_the_snp = |records: &[String]| {
        records.iter().any(|record| {
            record
                .split('\t')
                .nth(4)
                .is_some_and(|alt| alt.split(',').any(|allele| allele == "TACGTCAACGTC"))
        })
    };

    let (under_the_rule, _) = call("under_the_rule", &[], "a");
    assert!(
        names_the_snp(&under_the_rule),
        "psps written under the read-level rule keep the substitution:\n{under_the_rule:#?}"
    );
    let (told_one_base, _) = call("under_the_rule", one_base, "b");
    assert_eq!(
        told_one_base, under_the_rule,
        "and the calling run's own PVC_INDEL_READ_END changes nothing"
    );

    let (before_the_rule, _) = call("before_the_rule", &[], "c");
    assert!(
        !before_the_rule.is_empty() && !names_the_snp(&before_the_rule),
        "psps written under one-base have the substitution re-read as the deletion cut \
         short:\n{before_the_rule:#?}"
    );

    let (no_record, printed) = call("no_record", &[], "d");
    assert_eq!(
        no_record, before_the_rule,
        "a psp with no record is called as one written before the read-level rule"
    );
    assert!(
        printed.contains(
            "the psp file does not record the settings its reads were prepared with (settings \
             not recorded): no_record/carrier.psp."
        ) && printed.contains("read-end rule `one-base`"),
        "and the terminal says so:\n{printed}"
    );

    // **Old beside new**: another sample's psp, written today, with the old one.
    walk(here, reference, "other", &[], &[], "under_the_rule");
    let mixed = pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "no_record/carrier.psp",
            "--psp",
            "under_the_rule/other.psp",
            "--defaults",
            "--output",
            "mixed.vcf",
        ],
    );
    let printed = String::from_utf8_lossy(&mixed.stderr);
    assert_eq!(mixed.status.code(), Some(1), "{printed}");
    assert!(
        printed.contains(
            "the psps were written under different read-end rules: \
             read-preparation-indel-read-end is reads in under_the_rule/other.psp, while \
             no_record/carrier.psp records no read-preparation settings and is taken as written \
             before the read-level rule, as `one-base`"
        ),
        "{printed}"
    );
    assert!(!here.join("mixed.vcf").exists(), "no VCF is written");
}

/// The 0-based position of the base before the nine bases [`a_duplication`]'s sample lacks.
const BEFORE_THE_COPY: usize = 300;

/// The nine bases the reference holds twice in a row.
const COPY: &[u8; 9] = b"GCCCAGGTC";

/// The reference of [`the_reference_bases`] with `TGCTCAGGTT`, two copies of [`COPY`] and
/// `TTTTTTCTC` written so that the first copy begins after [`BEFORE_THE_COPY`]: the bases of
/// GIAB HG002 chr20:844,430 to 844,466.
fn a_duplication() -> Vec<u8> {
    let mut bases = the_reference_bases();
    let from = BEFORE_THE_COPY - 9;
    let written = [&b"TGCTCAGGTT"[..], COPY, COPY, b"TTTTTTCTC"].concat();
    bases[from..from + written.len()].copy_from_slice(&written);
    bases
}

/// A forward read of the read group `rg-carrier`, every base at quality 35.
fn a_read(name: &str, start: usize, cigar: Vec<Op>, sequence: Vec<u8>) -> RecordBuf {
    let mut record = RecordBuf::builder()
        .set_name(name.as_bytes())
        .set_reference_sequence_id(0)
        .set_flags(Flags::empty())
        .set_mapping_quality(MappingQuality::new(60).expect("mapq in range"))
        .set_alignment_start(
            noodles_core::Position::try_from(start + 1).expect("a 1-based position"),
        )
        .set_cigar(Cigar::from(cigar))
        .set_quality_scores(QualityScores::from(vec![35_u8; sequence.len()]))
        .set_sequence(Sequence::from(sequence))
        .build();
    record.data_mut().insert(
        Tag::READ_GROUP,
        Value::String(b"rg-carrier".to_vec().into()),
    );
    record
}

/// The reads of a sample that lacks one copy of [`COPY`] on both chromosome copies, as bwa-mem2
/// laid those of HG002 at chr20:844,439 (the read `HISEQ1:24:H9TKDADXX:2:1215:15033:38621` and
/// the one beside it): six reads of 120 bases written with the gap, and four that begin seven
/// bases before the gap and are laid without it, three bases past the place of the gap, so that
/// their first seven bases lie on the second copy with two mismatches.
fn the_reads_of_a_missing_copy() -> Vec<RecordBuf> {
    let reference = a_duplication();
    let after = BEFORE_THE_COPY + 1 + COPY.len();
    let mut reads = Vec::new();
    for index in 0..6 {
        let start = BEFORE_THE_COPY - 80 + 8 * index;
        let before = BEFORE_THE_COPY + 1 - start;
        let mut sequence = reference[start..=BEFORE_THE_COPY].to_vec();
        sequence.extend_from_slice(&reference[after..after + 120 - before]);
        reads.push(a_read(
            &format!("gap-{index}"),
            start,
            vec![
                Op::new(Kind::Match, before),
                Op::new(Kind::Deletion, COPY.len()),
                Op::new(Kind::Match, 120 - before),
            ],
            sequence,
        ));
    }
    for index in 0..4 {
        let length = 100 + 5 * index;
        let mut sequence = reference[BEFORE_THE_COPY - 6..=BEFORE_THE_COPY].to_vec();
        sequence.extend_from_slice(&reference[after..after + length - 7]);
        reads.push(a_read(
            &format!("cut-{index}"),
            BEFORE_THE_COPY + 3,
            vec![Op::new(Kind::Match, length)],
            sequence,
        ));
    }
    reads
}

/// What `psp` stored for the deletion of the copy: how many reads show it, and the sum over
/// those reads of the natural logarithm of the error the walk charges each (`num_obs` and
/// `q_sum` of `pvc dev inspect-psp`, on the record that starts on the base before the copy).
fn the_deletion_stored_in(here: &Path, psp: &str) -> (u32, f64) {
    std::fs::write(here.join("site.bed"), "chr1\t280\t330\n").expect("the BED is written");
    let outcome = pvc(
        here,
        &[],
        &["dev", "inspect-psp", "--psp", psp, "--regions", "site.bed"],
    );
    printed_by(&outcome);
    let table = String::from_utf8(outcome.stdout).expect("the table is text");
    let mut lines = table.lines().filter(|line| !line.starts_with('#'));
    let columns: Vec<&str> = lines
        .next()
        .expect("the column names")
        .split('\t')
        .collect();
    let column = |name: &str| {
        columns
            .iter()
            .position(|&column| column == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let deletion = [&b"T"[..], COPY].concat();
    let rows: Vec<Vec<&str>> = lines
        .map(|line| line.split('\t').collect::<Vec<&str>>())
        .filter(|row| {
            row[column("start")] == (BEFORE_THE_COPY + 1).to_string()
                && row[column("observed_bases")].as_bytes() == deletion
        })
        .collect();
    assert_eq!(rows.len(), 1, "one row holds the deletion:\n{table}");
    (
        rows[0][column("num_obs")].parse().expect("a count"),
        rows[0][column("q_sum")].parse().expect("a sum"),
    )
}

/// **A read end the shift check lowered and the read-end rule then rewrites regains its base
/// qualities in a run of `pvc`, and keeps them lowered under `PVC_SHIFT_RESTORE=off`.**
///
/// The sample of [`the_reads_of_a_missing_copy`]. The shift check sees that each of the four
/// reads laid without the gap matches the reference when its first 16 bases are moved nine
/// bases back, and lowers its two mismatching bases from quality 35 to 0. The read-end rule
/// then rewrites those reads to carry the deletion the six other reads write, which lays the
/// two bases on matching reference bases, one of them the base before the gap, where the
/// deletion's record starts. A read's observation of a record is charged the lowest quality
/// among its bases inside the record.
///
/// - By default the two bases take back quality 35: the psp holds the deletion with ten reads,
///   each charged an error of 10^-3.5.
/// - Under `PVC_SHIFT_RESTORE=off` they stay at 0: ten reads, of which the four rewritten ones
///   are charged an error of 1 and say nothing.
///
/// The rule's own tests give it the setting by hand. This is the test of the setting reaching
/// the rule from the run that collects the reads; the switch is read once a process, so it takes
/// two runs of the binary.
#[test]
fn pvc_gives_rewritten_read_ends_their_qualities_back_unless_told_not_to() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = here.join("ref.fa");
    std::fs::write(
        &reference,
        format!(
            ">chr1\n{}\n",
            String::from_utf8(a_duplication()).expect("ACGT is text")
        ),
    )
    .expect("the FASTA is written");
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    let reads = the_reads_of_a_missing_copy();
    walk(here, reference, "carrier", &reads, &[], "regained");
    walk(
        here,
        reference,
        "carrier",
        &reads,
        &[("PVC_SHIFT_RESTORE", "off")],
        "lowered",
    );
    let one_read_at_35 = -3.5 * std::f64::consts::LN_10;

    let (reads_shown, summed) = the_deletion_stored_in(here, "regained/carrier.psp");
    assert_eq!(reads_shown, 10);
    assert!(
        (summed - 10.0 * one_read_at_35).abs() < 0.01,
        "by default all ten reads are charged quality 35: {summed}"
    );
    let (reads_shown, summed) = the_deletion_stored_in(here, "lowered/carrier.psp");
    assert_eq!(reads_shown, 10);
    assert!(
        (summed - 6.0 * one_read_at_35).abs() < 0.01,
        "switched off, the four rewritten reads are charged quality 0: {summed}"
    );
}

/// **Both commands that open psp files say, on the terminal and in their log, that the files
/// were written under a setting this pvc would write otherwise** (`run_streaming.md` §6.2).
/// Two psps written with a shift-check reach of 60 agree with each other, so nothing is
/// refused; `call-from-psps` and `estimate-parameters` each print the note, and each log holds
/// the build, the setting with what this pvc would write, and the read-end rule.
#[test]
fn both_commands_say_that_the_psps_were_written_under_another_setting() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    let at_sixty: &[(&str, &str)] = &[("PVC_SHIFT_REACH", "60")];
    walk(here, reference, "one", &[], at_sixty, "psps");
    walk(here, reference, "other", &[], at_sixty, "psps");
    for (command, output, log) in [
        ("call-from-psps", "calls.vcf", "calls.log"),
        ("estimate-parameters", "fitted.toml", "fit.log"),
    ] {
        let mut arguments = vec![
            command,
            "--reference",
            reference,
            "--psp",
            "psps/",
            "--output",
            output,
            "--log",
            log,
        ];
        if command == "call-from-psps" {
            arguments.push("--defaults");
        }
        let printed = printed_by(&pvc(here, &[], &arguments));
        assert!(
            printed.contains(
                "the psp files were written with read-preparation-shift-check-reach-bp = 60, \
                 and this pvc would write 500; they are called as they are"
            ),
            "{command} prints:\n{printed}"
        );
        assert!(here.join(output).exists(), "{command} writes its output");
        let log = std::fs::read_to_string(here.join(log)).expect("the run's log");
        for line in [
            "build that wrote the psp files: commit ",
            "read-preparation settings recorded in all 2 psp files:",
            "read-preparation-shift-check-reach-bp = 60 (this pvc would write 500)",
            "read-end rule calling re-reads indels cut short by: reads (recorded in the psp files)",
        ] {
            assert!(
                log.contains(line),
                "the log of {command} holds {line:?}:\n{log}"
            );
        }
    }
}

/// **Psps written under the two read-stray modes are refused together** (`run_streaming.md`
/// §6.2, "A mixed `read-stray` is refused in the same way"), by `call-from-psps` and by
/// `estimate-parameters`, the second also when it is told to leave the inbreeding segments out
/// (`PVC_AUTOZYGOSITY=off`), which is the one step of it that asks the files for their mode.
///
/// What refuses psps that record their settings is the comparison of those settings: the mode
/// decides `read-preparation-reference-at-homozygous-variants`, and the refusal names that
/// key. No output is written.
#[test]
fn psps_written_under_the_two_read_stray_modes_are_refused_together() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(
        here,
        reference,
        "on",
        &[],
        &[("PVC_READ_STRAY", "on")],
        "psps",
    );
    walk(
        here,
        reference,
        "off",
        &[],
        &[("PVC_READ_STRAY", "off")],
        "psps",
    );
    let no_segments: &[(&str, &str)] = &[("PVC_AUTOZYGOSITY", "off")];
    for (command, output, switches) in [
        ("call-from-psps", "calls.vcf", &[][..]),
        ("estimate-parameters", "fitted.toml", &[][..]),
        ("estimate-parameters", "no_segments.toml", no_segments),
    ] {
        let log = format!("{output}.log");
        let mut arguments = vec![
            command,
            "--reference",
            reference,
            "--psp",
            "psps/",
            "--output",
            output,
            "--log",
            &log,
        ];
        if command == "call-from-psps" {
            arguments.push("--defaults");
        }
        let run = pvc(here, switches, &arguments);
        let printed = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(1), "{command}:\n{printed}");
        assert!(
            printed.contains(
                "the psps were written under different read-preparation settings: \
                 read-preparation-reference-at-homozygous-variants is false (psps/off.psp) and \
                 true (psps/on.psp)"
            ),
            "{command} prints:\n{printed}"
        );
        assert!(!here.join(output).exists(), "{command} writes no output");
    }
}

/// **The thirteen settings a psp records, at the values a `pvc` with no switch set writes**, as
/// literal values: the "default on 2026-12-24" column of `run_streaming.md` §6.1, with the reach
/// and the shortest span as changed on 2026-12-23.
///
/// A default that moves changes what every later psp holds, and the record exists to say so. The
/// library's tests compare the record with the switches' own accessors, so they follow a moved
/// default; this one does not. **When a default is moved on purpose, change the value here and
/// in the spec's table together.**
#[test]
fn a_psp_written_with_no_switch_set_records_the_thirteen_defaults() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "today", &[], &[], "psps");
    printed_by(&pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "psps/today.psp",
            "--defaults",
            "--output",
            "calls.vcf",
            "--log",
            "calls.log",
        ],
    ));

    let log = std::fs::read_to_string(here.join("calls.log")).expect("the run's log");
    let recorded: Vec<&str> = log
        .lines()
        .filter_map(|line| line.split_once("read-preparation-"))
        .map(|(_, setting)| setting)
        .filter(|setting| setting.contains(" = "))
        .collect();
    // The log lists the settings by name, in the order of the letters.
    assert_eq!(
        recorded,
        [
            "clip-mismatches = off",
            "clipped-snp-ends = both",
            "clipped-snp-evidence = on",
            "clipped-snp-min-matching-bases = 1",
            "indel-read-end = reads",
            "mate-overlap = fragment-posterior",
            "own-variant-positions = off",
            "partial-read-rescore-min-indel-bp = 10",
            "reference-at-homozygous-variants = true",
            "rewritten-ends-regain-quality = true",
            "shift-check-min-moved-bp = 10",
            "shift-check-prior-phred = 60",
            "shift-check-reach-bp = 500",
        ],
        "the log lists:\n{log}"
    );
}

/// **The settings are compared before the reference is read** (`run_streaming.md` §6.2): two
/// psps written under different settings, called with a reference that is not there, are
/// refused over the setting. A cohort that cannot be called is told so before the run spends
/// the read of a genome.
#[test]
fn psps_under_different_settings_are_refused_before_the_reference_is_read() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "today", &[], &[], "psps");
    walk(
        here,
        reference,
        "lastweek",
        &[],
        &[("PVC_SHIFT_REACH", "60")],
        "psps",
    );
    for (command, output) in [
        ("call-from-psps", "calls.vcf"),
        ("estimate-parameters", "fitted.toml"),
    ] {
        let mut arguments = vec![
            command,
            "--reference",
            "not_there.fa",
            "--psp",
            "psps/",
            "--output",
            output,
        ];
        if command == "call-from-psps" {
            arguments.push("--defaults");
        }
        let outcome = pvc(here, &[], &arguments);
        let printed = String::from_utf8_lossy(&outcome.stderr);
        assert_eq!(outcome.status.code(), Some(1), "{printed}");
        assert!(
            printed.contains(
                "read-preparation-shift-check-reach-bp is 60 (psps/lastweek.psp) and 500 \
                 (psps/today.psp)"
            ),
            "{command} refuses over the setting:\n{printed}"
        );
        assert!(
            !printed.contains("not_there.fa"),
            "{command} has not looked for the reference yet:\n{printed}"
        );
    }
}

/// **A cohort whose psps were written by two builds is called, and the log names both builds
/// with their files** (`run_streaming.md` §6.1: the build is "compared by nothing and refused
/// over by nothing"). The second psp is a copy with the first character of its recorded commit
/// changed, which leaves the header the same length.
#[test]
fn psps_written_by_two_builds_are_called_and_the_log_names_both() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        &[],
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "one", &[], &[], "psps");
    walk(here, reference, "other", &[], &[], "psps");
    let mut bytes = std::fs::read(here.join("psps/other.psp")).expect("the psp reads");
    let key = b"\ncommit = \"";
    let at = bytes
        .windows(key.len())
        .position(|window| window == key)
        .expect("the psp records its build")
        + key.len();
    let written = bytes[at];
    bytes[at] = if written == b'0' { b'1' } else { b'0' };
    let commit_of = |bytes: &[u8]| {
        let end = at
            + bytes[at..]
                .iter()
                .position(|&byte| byte == b'"')
                .expect("a closing quote");
        String::from_utf8(bytes[at..end].to_vec()).expect("a commit is text")
    };
    let another_build = commit_of(&bytes);
    bytes[at] = written;
    let this_build = commit_of(&bytes);
    bytes[at] = another_build.as_bytes()[0];
    std::fs::write(here.join("psps/other.psp"), bytes).expect("the copy is written");

    let outcome = pvc(
        here,
        &[],
        &[
            "call-from-psps",
            "--reference",
            reference,
            "--psp",
            "psps/",
            "--defaults",
            "--output",
            "calls.vcf",
            "--log",
            "calls.log",
        ],
    );
    printed_by(&outcome);
    assert!(here.join("calls.vcf").exists(), "the cohort is called");
    let log = std::fs::read_to_string(here.join("calls.log")).expect("the run's log");
    for line in [
        "the psp files were written by 2 builds:".to_owned(),
        format!("  commit {this_build}: psps/one.psp"),
        format!("  commit {another_build}: psps/other.psp"),
    ] {
        assert!(log.contains(&line), "the log holds {line:?}:\n{log}");
    }
}
