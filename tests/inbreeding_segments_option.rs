//! **`pvc call-from-psps --inbreeding-segments`, as a person runs it**: the `pvc` binary itself, on
//! a small cohort it stores and fits, following the large-cohort recipe of the user guide
//! (`doc/user/recipes.md`, "A large cohort on a cluster"): one psp per sample, one parameters file,
//! the inbreeding segments estimated once, then one calling run per chromosome.
//!
//! Two things only the process can show. The option and the environment variable it replaces,
//! `PVC_AUTOZYGOSITY`, give the same files. And the recipe's commands run as the guide writes
//! them, and call what one run over both chromosomes calls.

use std::fs::File;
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

/// The two chromosomes of the reference, each of [`CONTIG_LENGTH`] bases.
const CONTIGS: [&str; 2] = ["chr01", "chr02"];
const CONTIG_LENGTH: usize = 600;
/// A repeat of ten `GT`, so that the parameter fit has a repeat to read.
const REPEAT: (usize, usize) = (200, 220);
/// The samples, and the position at which each is heterozygous, on both chromosomes.
const SAMPLES: [(&str, usize); 6] = [
    ("s1", 60),
    ("s2", 120),
    ("s3", 300),
    ("s4", 360),
    ("s5", 420),
    ("s6", 480),
];

/// Run `pvc` with `arguments`, from `directory`, with `environment` added to its environment and
/// `PVC_AUTOZYGOSITY` otherwise unset, whatever the test suite was started under.
fn pvc(directory: &Path, environment: &[(&str, &str)], arguments: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_pvc"))
        .args(arguments)
        .current_dir(directory)
        .env_remove("PVC_AUTOZYGOSITY")
        .envs(environment.iter().copied())
        .output()
        .expect("pvc starts");
    assert!(
        output.status.success(),
        "pvc {} failed:\n{}",
        arguments.join(" "),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// The same, for a run that must be refused: what it printed.
fn pvc_refused(directory: &Path, environment: &[(&str, &str)], arguments: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_pvc"))
        .args(arguments)
        .current_dir(directory)
        .env_remove("PVC_AUTOZYGOSITY")
        .envs(environment.iter().copied())
        .output()
        .expect("pvc starts");
    assert!(
        !output.status.success(),
        "pvc {} must be refused",
        arguments.join(" ")
    );
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// One chromosome's bases: no base equal to the one before it, so nothing but [`REPEAT`] is a
/// repeat.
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
    for (offset, base) in bases[REPEAT.0..REPEAT.1].iter_mut().enumerate() {
        *base = b"GT"[offset % 2];
    }
    bases
}

/// **One sample's alignment file, with its index**: reads of 100 bases starting every 5, on both
/// chromosomes. Every second read carries another base at `site`, which makes the sample
/// heterozygous there, and about one read in four carries one wrong base somewhere else, so that
/// the fit has sequencing errors to measure.
fn an_alignment_file(directory: &Path, sample: &str, site: usize, bases: &[u8]) -> PathBuf {
    let header: sam::Header = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:{}\tLN:{CONTIG_LENGTH}\n\
         @SQ\tSN:{}\tLN:{CONTIG_LENGTH}\n\
         @RG\tID:rg-{sample}\tSM:{sample}\n",
        CONTIGS[0], CONTIGS[1]
    )
    .parse()
    .expect("the SAM header parses");
    let another_base = |base: u8| match base {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let path = directory.join(format!("{sample}.bam"));
    let mut writer = bam::io::Writer::new(File::create(&path).expect("the BAM is created"));
    writer.write_header(&header).expect("the header is written");
    for contig in 0..CONTIGS.len() {
        for index in 0..CONTIG_LENGTH / 5 {
            let start = index * 5;
            let mut sequence = bases[start..(start + 100).min(CONTIG_LENGTH)].to_vec();
            let carries_the_other_allele = index % 2 == 0;
            if carries_the_other_allele && (start..start + sequence.len()).contains(&site) {
                sequence[site - start] = another_base(bases[site]);
            }
            let mut hash = (index as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ sample.bytes().fold(0_u64, |hash, byte| {
                    (hash ^ u64::from(byte)).wrapping_mul(0xD1B5_4A32_D192_ED03)
                });
            hash ^= hash >> 29;
            let offset = (hash % sequence.len() as u64) as usize;
            if (hash >> 40).is_multiple_of(4) && start + offset != site {
                sequence[offset] = another_base(sequence[offset]);
            }
            // Both strands, for each allele.
            let forward = if carries_the_other_allele {
                index % 8 != 6
            } else {
                index % 8 == 1
            };
            let mut record = RecordBuf::builder()
                .set_name(format!("{sample}-c{contig}-r{index}").as_bytes())
                .set_reference_sequence_id(contig)
                .set_flags(if forward {
                    Flags::empty()
                } else {
                    Flags::REVERSE_COMPLEMENTED
                })
                .set_mapping_quality(MappingQuality::new(60).expect("a mapping quality"))
                .set_alignment_start(
                    noodles_core::Position::try_from(start + 1).expect("a 1-based position"),
                )
                .set_cigar(Cigar::from(vec![Op::new(Kind::Match, sequence.len())]))
                .set_quality_scores(QualityScores::from(vec![35_u8; sequence.len()]))
                .set_sequence(Sequence::from(sequence))
                .build();
            record.data_mut().insert(
                Tag::READ_GROUP,
                Value::String(format!("rg-{sample}").into_bytes().into()),
            );
            writer
                .write_alignment_record(&header, &record)
                .expect("the read is written");
        }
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
        directory.join(format!("{sample}.bam.csi")),
        &indexer.build(CONTIGS.len()),
    )
    .expect("the index is written");
    path
}

/// **Steps 1 to 3 of the recipe, in `here`**: the reference `genome.fa` with its repeat
/// catalogue, one psp per sample in `psps/`, the parameters file `cohort.parameters.toml`, and one
/// BED per chromosome in `beds/`.
fn a_cohort_stored_and_fitted(here: &Path) {
    let bases = the_bases();
    let text = std::str::from_utf8(&bases).expect("ACGT is text");
    std::fs::write(
        here.join("genome.fa"),
        format!(">{}\n{text}\n>{}\n{text}\n", CONTIGS[0], CONTIGS[1]),
    )
    .expect("the reference is written");
    pvc(here, &[], &["repeat-catalog", "--reference", "genome.fa"]);
    for (sample, site) in SAMPLES {
        an_alignment_file(here, sample, site, &bases);
        pvc(
            here,
            &[],
            &[
                "generate-psps",
                "--reference",
                "genome.fa",
                "--alignment",
                &format!("{sample}.bam"),
                "--output-dir",
                "psps/",
            ],
        );
    }
    pvc(
        here,
        &[],
        &[
            "estimate-parameters",
            "--reference",
            "genome.fa",
            "--psp",
            "psps/",
            "--output",
            "cohort.parameters.toml",
            "--threads",
            "2",
        ],
    );
    std::fs::create_dir(here.join("beds")).expect("the BED directory");
    for contig in CONTIGS {
        std::fs::write(
            here.join(format!("beds/{contig}.bed")),
            format!("{contig}\t0\t{CONTIG_LENGTH}\n"),
        )
        .expect("the BED is written");
    }
}

/// A copy of the stored and fitted cohort's parameters file in a new directory beside it, for
/// one way of running step 4: estimating rewrites the parameters file, so each way has its own.
fn a_directory_with_the_parameters(here: &Path, name: &str) -> PathBuf {
    let directory = here.join(name);
    std::fs::create_dir(&directory).expect("the directory");
    std::fs::copy(
        here.join("cohort.parameters.toml"),
        directory.join("cohort.parameters.toml"),
    )
    .expect("the parameters file is copied");
    directory
}

/// A VCF's lines without the one that records the command line, which is the only line two runs
/// typed differently may differ in.
fn without_the_command_line(vcf: &Path) -> Vec<String> {
    let lines: Vec<String> = std::fs::read_to_string(vcf)
        .expect("the VCF reads")
        .lines()
        .map(str::to_owned)
        .collect();
    let kept: Vec<String> = lines
        .iter()
        .filter(|line| !line.starts_with("##commandline="))
        .cloned()
        .collect();
    assert_eq!(kept.len() + 1, lines.len(), "one line records the command");
    kept
}

fn records_of(lines: &[String]) -> Vec<String> {
    lines
        .iter()
        .filter(|line| !line.starts_with('#'))
        .cloned()
        .collect()
}

/// The calling command of the recipe's step 4 for one chromosome, run in `directory`, a
/// directory beside the psps: `--inbreeding-segments use` where `with_the_option`, and nothing
/// where not (the caller then sets the variable).
fn call_one_chromosome(
    directory: &Path,
    environment: &[(&str, &str)],
    with_the_option: bool,
    contig: &str,
) {
    let mut arguments = vec![
        "call-from-psps".to_owned(),
        "--reference".to_owned(),
        "../genome.fa".to_owned(),
        "--psp".to_owned(),
        "../psps/".to_owned(),
        "--parameters".to_owned(),
        "cohort.parameters.toml".to_owned(),
        "--regions".to_owned(),
        format!("../beds/{contig}.bed"),
        "--output".to_owned(),
        format!("{contig}.vcf"),
        "--log".to_owned(),
        format!("{contig}.log"),
        "--threads".to_owned(),
        "2".to_owned(),
    ];
    if with_the_option {
        arguments.extend(["--inbreeding-segments".to_owned(), "use".to_owned()]);
    }
    let arguments: Vec<&str> = arguments.iter().map(String::as_str).collect();
    pvc(directory, environment, &arguments);
}

/// **The recipe's step 4 gives the same files typed with the option and with the variable the
/// option replaces**, and the option is what the recipe needs: an estimate that writes no VCF.
///
/// Both ways estimate the segments once over both chromosomes and then call each chromosome with
/// them. Compared: the segments file, the parameters file the estimate rewrote, and each
/// chromosome's VCF but for the header line that records the command.
#[test]
fn the_option_and_the_variable_it_replaces_give_the_same_files() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here);

    let with_the_option = a_directory_with_the_parameters(here, "option");
    pvc(
        &with_the_option,
        &[],
        &[
            "call-from-psps",
            "--reference",
            "../genome.fa",
            "--psp",
            "../psps/",
            "--parameters",
            "cohort.parameters.toml",
            "--inbreeding-segments",
            "estimate",
            "--threads",
            "2",
        ],
    );
    assert!(
        with_the_option
            .join("pvc_inbreeding_segments.log")
            .is_file(),
        "an estimate with no --output writes its log beside the parameters file"
    );

    let with_the_variable = a_directory_with_the_parameters(here, "variable");
    pvc(
        &with_the_variable,
        &[("PVC_AUTOZYGOSITY", "estimate")],
        &[
            "call-from-psps",
            "--reference",
            "../genome.fa",
            "--psp",
            "../psps/",
            "--parameters",
            "cohort.parameters.toml",
            "--output",
            "never_written.vcf",
            "--threads",
            "2",
        ],
    );
    assert!(
        !with_the_variable.join("never_written.vcf").exists(),
        "an estimate writes no calls"
    );

    for contig in CONTIGS {
        call_one_chromosome(&with_the_option, &[], true, contig);
        call_one_chromosome(
            &with_the_variable,
            &[("PVC_AUTOZYGOSITY", "use")],
            false,
            contig,
        );
    }

    for file in [
        "cohort.parameters.toml",
        "cohort.parameters.toml.autozygosity_segments.tsv",
    ] {
        assert_eq!(
            std::fs::read(with_the_option.join(file)).expect("the option's file"),
            std::fs::read(with_the_variable.join(file)).expect("the variable's file"),
            "{file} differs between the option and the variable"
        );
    }
    for contig in CONTIGS {
        let by_the_option =
            without_the_command_line(&with_the_option.join(format!("{contig}.vcf")));
        assert!(
            !records_of(&by_the_option).is_empty(),
            "the fixture has variants on {contig}"
        );
        assert_eq!(
            by_the_option,
            without_the_command_line(&with_the_variable.join(format!("{contig}.vcf"))),
            "{contig}.vcf differs between the option and the variable"
        );
    }

    // Both given and asking for different things: refused, before anything is read.
    let refused = pvc_refused(
        &with_the_option,
        &[("PVC_AUTOZYGOSITY", "off")],
        &[
            "call-from-psps",
            "--reference",
            "../genome.fa",
            "--psp",
            "../psps/",
            "--parameters",
            "cohort.parameters.toml",
            "--inbreeding-segments",
            "use",
            "--output",
            "refused.vcf",
        ],
    );
    assert!(
        refused.contains("--inbreeding-segments use")
            && refused.contains("PVC_AUTOZYGOSITY=off")
            && !with_the_option.join("refused.vcf").exists(),
        "{refused}"
    );
}

/// **The recipe's per-chromosome runs call what one run over both chromosomes calls**, and two of
/// them run at the same time, which the recipe as it was written before 2026-12-24 (every job
/// estimating its own segments into the shared parameters file) was refused.
///
/// The hidden-duplication filter is off in both, because it is fitted on what a run calls and so
/// may differ between one chromosome and two (`doc/user/calling.md`, "Splitting a run by region").
#[test]
fn the_per_chromosome_runs_of_the_recipe_call_what_one_run_calls() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here);

    let in_one_run = a_directory_with_the_parameters(here, "one_run");
    pvc(
        &in_one_run,
        &[],
        &[
            "call-from-psps",
            "--reference",
            "../genome.fa",
            "--psp",
            "../psps/",
            "--parameters",
            "cohort.parameters.toml",
            "--hidden-dup-fdr",
            "0",
            "--output",
            "calls.vcf",
            "--threads",
            "2",
        ],
    );

    let by_chromosome = a_directory_with_the_parameters(here, "by_chromosome");
    pvc(
        &by_chromosome,
        &[],
        &[
            "call-from-psps",
            "--reference",
            "../genome.fa",
            "--psp",
            "../psps/",
            "--parameters",
            "cohort.parameters.toml",
            "--inbreeding-segments",
            "estimate",
            "--threads",
            "2",
        ],
    );
    // Both chromosomes at once, as a cluster runs them.
    let jobs: Vec<std::process::Child> = CONTIGS
        .iter()
        .map(|contig| {
            Command::new(env!("CARGO_BIN_EXE_pvc"))
                .args([
                    "call-from-psps",
                    "--reference",
                    "../genome.fa",
                    "--psp",
                    "../psps/",
                    "--parameters",
                    "cohort.parameters.toml",
                    "--inbreeding-segments",
                    "use",
                    "--hidden-dup-fdr",
                    "0",
                    "--regions",
                    &format!("../beds/{contig}.bed"),
                    "--output",
                    &format!("{contig}.vcf"),
                    "--log",
                    &format!("{contig}.log"),
                    "--threads",
                    "2",
                ])
                .current_dir(&by_chromosome)
                .env_remove("PVC_AUTOZYGOSITY")
                .stderr(std::process::Stdio::piped())
                .spawn()
                .expect("pvc starts")
        })
        .collect();
    for job in jobs {
        let finished = job.wait_with_output().expect("the job ends");
        assert!(
            finished.status.success(),
            "{}",
            String::from_utf8_lossy(&finished.stderr)
        );
    }

    let one_run = records_of(&without_the_command_line(&in_one_run.join("calls.vcf")));
    let joined: Vec<String> = CONTIGS
        .iter()
        .flat_map(|contig| {
            records_of(&without_the_command_line(
                &by_chromosome.join(format!("{contig}.vcf")),
            ))
        })
        .collect();
    assert!(
        one_run.len() >= 2 * SAMPLES.len(),
        "each sample's site is called on both chromosomes: {} records",
        one_run.len()
    );
    assert_eq!(joined, one_run);
}

/// **A run that writes calls is refused without `--output`, and says which run goes without
/// it**; and the option's help names the four things it takes.
#[test]
fn a_calling_run_without_an_output_is_refused() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let refused = pvc_refused(
        kept.path(),
        &[],
        &[
            "call-from-psps",
            "--reference",
            "genome.fa",
            "--psp",
            "psps/",
            "--defaults",
        ],
    );
    assert!(
        refused.contains("needs --output") && refused.contains("--inbreeding-segments estimate"),
        "{refused}"
    );
    let help = pvc(kept.path(), &[], &["call-from-psps", "--help"]);
    let help = String::from_utf8_lossy(&help.stdout);
    for word in [
        "--inbreeding-segments <WHAT>",
        "estimate:",
        "use:",
        "estimate-and-call:",
        "off:",
    ] {
        assert!(help.contains(word), "{word:?} is missing from the help");
    }
}
