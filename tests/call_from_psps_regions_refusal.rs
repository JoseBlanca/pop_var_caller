//! **`pvc call-from-psps --regions` refused, as a person meets it** — a BED reaching outside the
//! psps, and a line that is part of a region the psps were written over: the `pvc` binary itself,
//! run on files it wrote, so that the exit status and the text on the terminal are what is checked
//! — not a library function's `Err`.
//!
//! The library's own tests (`src/cli/call_from_psps/tests.rs`) pin the message word for word and
//! that the refusal comes before the reference is read. This one adds what only the process can
//! show: the run ends with a failing exit status, prints the refusal, and leaves no VCF behind.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use noodles_bam as bam;
use noodles_sam as sam;

/// Run `pvc` with `arguments`, from `directory`.
fn pvc(directory: &Path, arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_pvc"))
        .args(arguments)
        .current_dir(directory)
        .output()
        .expect("pvc starts")
}

/// A reference of two contigs, `chr1` of 300 bases and `chr2` of 200, of mixed bases with no
/// repeat to speak of.
fn a_reference(directory: &Path) -> PathBuf {
    let mut state: u32 = 12_345;
    let mut bases = |count: usize| -> String {
        (0..count)
            .map(|_| {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                b"ACGT"[(state >> 16) as usize % 4] as char
            })
            .collect()
    };
    let path = directory.join("ref.fa");
    let mut fasta = File::create(&path).expect("the FASTA is created");
    for (name, length) in [("chr1", 300), ("chr2", 200)] {
        writeln!(fasta, ">{name}\n{}", bases(length)).expect("the FASTA is written");
    }
    path
}

/// A BAM of one sample over that reference, holding no reads, with its `.csi` beside it: enough
/// for a walk to write a psp. pvc refuses an unindexed file and never builds an index itself.
fn an_empty_alignment_file(directory: &Path) -> PathBuf {
    let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n\
                               @SQ\tSN:chr1\tLN:300\n\
                               @SQ\tSN:chr2\tLN:200\n\
                               @RG\tID:rg-one\tSM:one\n"
        .parse()
        .expect("the SAM header parses");
    let path = directory.join("one.bam");
    let mut writer = bam::io::Writer::new(File::create(&path).expect("the BAM is created"));
    writer.write_header(&header).expect("the header is written");
    writer.try_finish().expect("the BAM is finished");
    // No reads, so the index is the empty one over the header's two contigs.
    let index = noodles_csi::binning_index::Indexer::<
        noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex,
    >::default()
    .build(2);
    noodles_csi::fs::write(directory.join("one.bam.csi"), &index).expect("the index is written");
    path
}

/// **The run stops with a failing exit status, prints why, and writes no VCF**, when `--regions`
/// reaches outside what the psps were written over, and when a line is part of a region they were
/// written over. The psps are walked over `chr1:1-100`; one run asks for all of `chr1`, the other
/// for `chr1:51-100`, which the psps cover but which is part of their region `chr1 0 100`.
#[test]
fn pvc_refuses_regions_outside_the_psps_or_part_of_a_psp_region_with_a_failing_exit_status() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let reference = a_reference(here);
    let alignments = an_empty_alignment_file(here);
    std::fs::write(here.join("walked.bed"), "chr1\t0\t100\n").expect("the walked BED");
    std::fs::write(here.join("outside.bed"), "chr1\t0\t300\n").expect("the outside BED");
    std::fs::write(here.join("part.bed"), "chr1\t50\t100\n").expect("the part BED");
    let reference = reference.to_str().expect("a UTF-8 path");
    let alignments = alignments.to_str().expect("a UTF-8 path");

    let catalog = pvc(here, &["repeat-catalog", "--reference", reference]);
    assert!(
        catalog.status.success(),
        "{}",
        String::from_utf8_lossy(&catalog.stderr)
    );
    let walk = pvc(
        here,
        &[
            "generate-psps",
            "--reference",
            reference,
            "--alignment",
            alignments,
            "--regions",
            "walked.bed",
            "--output-dir",
            "psps",
        ],
    );
    assert!(
        walk.status.success(),
        "{}",
        String::from_utf8_lossy(&walk.stderr)
    );

    for (asked, printed_lines) in [
        (
            "outside.bed",
            vec![
                "--regions outside.bed asks for regions the psps do not cover, so nothing was \
                 called:",
                "  chr1:101-300   on chr1 the psps cover chr1:1-100",
                "The psps cover chr1:1-100 (100 bases). Positions are 1-based, both ends \
                 included.",
                "Remove these regions from the BED, or write the psps again over regions that \
                 include them.",
            ],
        ),
        (
            "part.bed",
            vec![
                "--regions part.bed, line 1: `chr1 50 100` is part of `chr1 0 100`, a region the \
                 psps were written over, but call-from-psps --regions takes whole regions only, so \
                 nothing was called.",
                "To call that region, write the line as `chr1 0 100`.",
            ],
        ),
    ] {
        let call = pvc(
            here,
            &[
                "call-from-psps",
                "--reference",
                reference,
                "--psp",
                "psps",
                "--defaults",
                "--regions",
                asked,
                "--output",
                "calls.vcf",
            ],
        );

        let printed = String::from_utf8_lossy(&call.stderr);
        assert_eq!(call.status.code(), Some(1), "{asked}: {printed}");
        for line in printed_lines {
            assert!(
                printed.contains(line),
                "{asked}: the refusal prints {line:?}, and printed:\n{printed}"
            );
        }
        assert!(
            !here.join("calls.vcf").exists(),
            "{asked}: no VCF is written"
        );
        assert!(!here.join("calls.vcf.tmp").exists(), "{asked}: nor begun");
    }
}
