//! **`pvc call-from-psps` on psp files whose reads were prepared under different settings**, as a
//! person meets it: the `pvc` binary writes two samples' psps, one with the shift check's reach
//! of today and one with `PVC_SHIFT_REACH=60`, the reach before 2026-12-23, and is then asked to
//! call them together.
//!
//! The library's tests (`src/run/read_preparation_provenance.rs`) pin what is said for each
//! case from headers built by hand. This one adds what only the process can show: the setting
//! reaches the file from the environment of the run that wrote it, and the calling run prints
//! the warning on the terminal and writes the settings into its log, and still calls.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use noodles_bam as bam;
use noodles_sam as sam;

/// Run `pvc` with `arguments`, from `directory`, with the shift check's reach set to `reach` or
/// left to its default. Every other `PVC_*` switch of the test's own environment is taken away,
/// so the two walks differ in the reach alone.
fn pvc(directory: &Path, reach: Option<&str>, arguments: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_pvc"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("PVC_") {
            command.env_remove(name);
        }
    }
    if let Some(reach) = reach {
        command.env("PVC_SHIFT_REACH", reach);
    }
    command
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

/// A reference of one contig of 300 mixed bases, with no repeat to speak of.
fn a_reference(directory: &Path) -> PathBuf {
    let mut state: u32 = 12_345;
    let bases: String = (0..300)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            b"ACGT"[(state >> 16) as usize % 4] as char
        })
        .collect();
    let path = directory.join("ref.fa");
    let mut fasta = File::create(&path).expect("the FASTA is created");
    writeln!(fasta, ">chr1\n{bases}").expect("the FASTA is written");
    path
}

/// A BAM of the sample `sample` over that reference, holding no reads, with its `.csi` beside
/// it: enough for a walk to write a psp, whose header is what this test reads.
fn an_empty_alignment_file(directory: &Path, sample: &str) -> PathBuf {
    let header: sam::Header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:300\n@RG\tID:rg-{sample}\tSM:{sample}\n"
    )
    .parse()
    .expect("the SAM header parses");
    let path = directory.join(format!("{sample}.bam"));
    let mut writer = bam::io::Writer::new(File::create(&path).expect("the BAM is created"));
    writer.write_header(&header).expect("the header is written");
    writer.try_finish().expect("the BAM is finished");
    let index = noodles_csi::binning_index::Indexer::<
        noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex,
    >::default()
    .build(1);
    noodles_csi::fs::write(directory.join(format!("{sample}.bam.csi")), &index)
        .expect("the index is written");
    path
}

/// Write `sample`'s psp into `psps/`, with the reach given.
fn walk(here: &Path, reference: &str, sample: &str, reach: Option<&str>) {
    let alignments = an_empty_alignment_file(here, sample);
    let outcome = pvc(
        here,
        reach,
        &[
            "generate-psps",
            "--reference",
            reference,
            "--alignment",
            alignments.to_str().expect("a UTF-8 path"),
            "--output-dir",
            "psps",
        ],
    );
    printed_by(&outcome);
}

/// **Two psps written with reaches of 500 and 60 are called together, with a warning that names
/// the setting, both values and both files**, on the terminal and in the log. Two written alike
/// are called with no such warning, and the log lists the reach they share.
#[test]
fn pvc_warns_of_psps_prepared_under_different_settings_and_still_calls() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let reference = reference.to_str().expect("a UTF-8 path");
    printed_by(&pvc(
        here,
        None,
        &["repeat-catalog", "--reference", reference],
    ));
    walk(here, reference, "today", None);
    walk(here, reference, "alike", None);
    walk(here, reference, "lastweek", Some("60"));

    let call = |psps: [&str; 2], output: &str| {
        let outcome = pvc(
            here,
            None,
            &[
                "call-from-psps",
                "--reference",
                reference,
                "--psp",
                psps[0],
                "--psp",
                psps[1],
                "--defaults",
                "--output",
                output,
            ],
        );
        let printed = printed_by(&outcome);
        assert!(here.join(output).exists(), "the VCF is written: {printed}");
        printed
    };
    let disagreement = "read-preparation-shift-check-reach-bp is 500 in psps/today.psp; 60 in \
                        psps/lastweek.psp";

    std::fs::create_dir(here.join("mixed")).expect("a directory for the mixed run");
    let printed = call(["psps/today.psp", "psps/lastweek.psp"], "mixed/calls.vcf");
    assert!(
        printed.contains("the psp files were not prepared alike") && printed.contains(disagreement),
        "the terminal names the setting, the values and the files:\n{printed}"
    );
    let log = std::fs::read_to_string(here.join("mixed/pvc_calls.log")).expect("the run's log");
    assert!(log.contains(disagreement), "and so does the log:\n{log}");
    assert!(
        log.contains("build that wrote the psp files: commit "),
        "the log names the build:\n{log}"
    );
    assert!(
        log.contains("read-preparation-indel-read-end = reads"),
        "and a setting the two files share:\n{log}"
    );

    std::fs::create_dir(here.join("alike")).expect("a directory for the second run");
    let printed = call(["psps/today.psp", "psps/alike.psp"], "alike/calls.vcf");
    assert!(
        !printed.contains("not prepared alike"),
        "files written alike raise no warning:\n{printed}"
    );
    assert!(
        !printed.contains("read-preparation-"),
        "and the terminal is not given the list, which is the log's:\n{printed}"
    );
    let log = std::fs::read_to_string(here.join("alike/pvc_calls.log")).expect("the run's log");
    assert!(
        log.contains("read-preparation-shift-check-reach-bp = 500"),
        "the log lists the reach they share:\n{log}"
    );
}
