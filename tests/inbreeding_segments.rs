//! **Each sample's segments, as a person runs pvc**: the `pvc` binary itself, on a small cohort it
//! stores and fits, following the large-cohort recipe of the user guide (`doc/user/recipes.md`, "A
//! large cohort on a cluster"): one psp per sample, one `estimate-parameters` run, then one calling
//! run per chromosome.
//!
//! What only the process can show: `estimate-parameters` leaves the parameters file and the segments
//! file beside it, and a run that fails in its fits leaves the segments it had found; `call-from-psps`
//! reads both and changes neither; calling jobs that share them and run at the same time call what
//! one run over everything calls; and parameters whose segments are missing, or that name none, are
//! refused.
//!
//! The six samples are looked in for duplicated segments before the fits. The tests of the inbreeding
//! estimated after the fits, which cohorts of fewer than five samples get, fit the same six with
//! `--no-duplicated-segments`.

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

/// The variables of the step that a test may set; each is unset unless the test sets it, whatever
/// the test suite was started under.
const STEP_VARIABLES: [&str; 3] = [
    "PVC_AUTOZYGOSITY_PRIOR",
    "PVC_AUTOZYGOSITY_CLUSTERS",
    "PVC_AUTOZYGOSITY_KEEP_EMISSIONS",
];

/// `pvc`, about to run from `directory` with `environment` added to its environment.
fn pvc_command(directory: &Path, environment: &[(&str, &str)], arguments: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_pvc"));
    command.args(arguments).current_dir(directory);
    for variable in STEP_VARIABLES {
        command.env_remove(variable);
    }
    command.envs(environment.iter().copied());
    command
}

/// Run `pvc` with `arguments`, from `directory`, with `environment` added to its environment.
fn pvc(directory: &Path, environment: &[(&str, &str)], arguments: &[&str]) -> Output {
    let output = pvc_command(directory, environment, arguments)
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
    let output = pvc_command(directory, environment, arguments)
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
    an_alignment_file_carrying(
        directory,
        sample,
        &|_, position| usize::from(position == site),
        bases,
    )
}

/// **One sample's alignment file, with its index, for any genotypes**: the same reads as
/// [`an_alignment_file`]. `copies(chromosome, position)` says how many of the sample's two
/// chromosome copies carry another base there: at 1, every second read carries it; at 2, every
/// read does.
fn an_alignment_file_carrying(
    directory: &Path,
    sample: &str,
    copies: &dyn Fn(usize, usize) -> usize,
    bases: &[u8],
) -> PathBuf {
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
            for (offset, base) in sequence.iter_mut().enumerate() {
                let carried = copies(contig, start + offset);
                if carried == 2 || (carried == 1 && carries_the_other_allele) {
                    *base = another_base(bases[start + offset]);
                }
            }
            let mut hash = (index as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ sample.bytes().fold(0_u64, |hash, byte| {
                    (hash ^ u64::from(byte)).wrapping_mul(0xD1B5_4A32_D192_ED03)
                });
            hash ^= hash >> 29;
            let offset = (hash % sequence.len() as u64) as usize;
            if (hash >> 40).is_multiple_of(4) && copies(contig, start + offset) == 0 {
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

/// **Steps 1 to 3 of the recipe, in `here`**: [`a_cohort_stored`], and the parameters file
/// `cohort.parameters.toml` with the segments beside it, no duplicated segment looked for.
/// `estimate-parameters` runs with `environment` added to its environment.
fn a_cohort_stored_and_fitted(here: &Path, environment: &[(&str, &str)]) {
    a_cohort_stored(here);
    estimating(here, environment, &[]);
}

/// In `here`, the reference `genome.fa` with its repeat catalogue, one psp per sample in `psps/`, and
/// one BED per chromosome in `beds/`.
fn a_cohort_stored(here: &Path) {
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
    std::fs::create_dir(here.join("beds")).expect("the BED directory");
    for contig in CONTIGS {
        std::fs::write(
            here.join(format!("beds/{contig}.bed")),
            format!("{contig}\t0\t{CONTIG_LENGTH}\n"),
        )
        .expect("the BED is written");
    }
}

const PARAMETERS: &str = "cohort.parameters.toml";
const SEGMENTS: &str = "cohort.parameters.toml.segments.tsv";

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

/// The arguments of a calling run over the stored cohort, from a directory beside the psps,
/// writing `<name>.vcf` and `<name>.log` there, followed by `more`.
fn calling(name: &str, more: &[&str]) -> Vec<String> {
    let mut arguments: Vec<String> = [
        "call-from-psps",
        "--reference",
        "../genome.fa",
        "--psp",
        "../psps/",
        "--parameters",
        "../cohort.parameters.toml",
        "--threads",
        "2",
    ]
    .iter()
    .map(|&word| word.to_owned())
    .collect();
    arguments.extend([
        "--output".to_owned(),
        format!("{name}.vcf"),
        "--log".to_owned(),
        format!("{name}.log"),
    ]);
    arguments.extend(more.iter().map(|&word| word.to_owned()));
    arguments
}

fn as_strs(arguments: &[String]) -> Vec<&str> {
    arguments.iter().map(String::as_str).collect()
}

/// A new directory beside the psps for one test's calling runs, so that nothing a run writes
/// lands beside the parameters file.
fn a_directory_for_calls(here: &Path, name: &str) -> PathBuf {
    let directory = here.join(name);
    std::fs::create_dir(&directory).expect("the directory");
    directory
}

/// The names of the files in `directory`, sorted.
fn files_in(directory: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(directory)
        .expect("the directory lists")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();
    names
}

/// **`estimate-parameters` leaves the parameters file complete, and `call-from-psps` changes
/// nothing beside it.**
///
/// After `estimate-parameters`: the segments file is beside the parameters file with a block a
/// sample, the parameters file holds an `[autozygosity]` row a sample, and the scratch file of
/// the pass over the psps is gone. After a calling run: both files hold the bytes they held, and
/// the directory holds the files it held, so the run took no lock and left nothing there. Until
/// 2026-12-24 the calling run estimated the segments and rewrote the parameters file.
#[test]
fn estimate_parameters_writes_the_segments_and_calling_leaves_them_untouched() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[]);

    let parameters = std::fs::read(here.join(PARAMETERS)).expect("the parameters file");
    let segments = std::fs::read(here.join(SEGMENTS)).expect("the segments file is beside it");
    let parameters_text = String::from_utf8_lossy(&parameters);
    assert!(
        parameters_text.contains("[autozygosity]"),
        "the parameters file says its segments were estimated"
    );
    let segments_text = String::from_utf8_lossy(&segments);
    for (sample, _) in SAMPLES {
        assert!(
            parameters_text.contains(&format!("{{ sample = \"{sample}\", autozygous_segment_bp")),
            "{sample} has no [autozygosity] row"
        );
        assert!(
            segments_text.contains(&format!("sample\t{sample}\t")),
            "{sample} has no block in the segments file"
        );
    }
    let left_by_the_estimate = files_in(here);
    assert!(
        !left_by_the_estimate
            .iter()
            .any(|name| name.contains("emissions") || name.ends_with(".partial")),
        "estimate-parameters left scratch behind: {left_by_the_estimate:?}"
    );

    // The calls go to a directory of their own, made before the listing the run is held to.
    let calls = a_directory_for_calls(here, "calls");
    let beside_before = files_in(here);
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    assert!(
        !records_of(&without_the_command_line(&calls.join("calls.vcf"))).is_empty(),
        "the fixture has variants"
    );
    let log = std::fs::read_to_string(calls.join("calls.log")).expect("the log");
    assert!(
        log.contains(&format!(
            "inbreeding segments: 0 of {} samples are called with their segments",
            SAMPLES.len()
        )),
        "the log says which samples are called with segments:\n{log}"
    );

    assert_eq!(
        std::fs::read(here.join(PARAMETERS)).expect("the parameters file"),
        parameters,
        "call-from-psps changed the parameters file"
    );
    assert_eq!(
        std::fs::read(here.join(SEGMENTS)).expect("the segments file"),
        segments,
        "call-from-psps changed the segments file"
    );
    assert_eq!(
        files_in(here),
        beside_before,
        "call-from-psps wrote beside the parameters file"
    );
}

/// **Per-chromosome calling runs, started together and given no option, call what one run over
/// both chromosomes calls**: the recipe of the user guide.
///
/// Every sample is given segments (`PVC_AUTOZYGOSITY_PRIOR=segments` at `estimate-parameters`, a
/// measurement switch: left to its own decision the step finds none of these six samples
/// inbred), so the runs call with segments, and a run without them writes other records. The
/// hidden-duplication filter is off in all of them, because it is fitted on what a run calls and
/// so may differ between one chromosome and two (`doc/user/calling.md`, "Splitting a run by
/// region").
#[test]
fn per_chromosome_runs_started_together_call_what_one_run_calls() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[("PVC_AUTOZYGOSITY_PRIOR", "segments")]);
    let calls = a_directory_for_calls(here, "calls");

    pvc(
        &calls,
        &[],
        &as_strs(&calling("one_run", &["--hidden-dup-fdr", "0"])),
    );
    let log = std::fs::read_to_string(calls.join("one_run.log")).expect("the log");
    assert!(
        log.contains(&format!(
            "inbreeding segments: {0} of {0} samples are called with their segments",
            SAMPLES.len()
        )),
        "{log}"
    );

    // **Every sample has a segment on each chromosome, and the log counts the file's
    // segments.** A chromosome's first site begins a segment, so a sample given segments has
    // one or more on every chromosome its reads speak on.
    let segments = std::fs::read_to_string(here.join(SEGMENTS)).expect("the segments file");
    let mut segment_lines = 0;
    let mut chromosomes_of: std::collections::BTreeMap<&str, std::collections::BTreeSet<&str>> =
        std::collections::BTreeMap::new();
    for line in segments.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[0] == "inbreeding" {
            segment_lines += 1;
            chromosomes_of
                .entry(fields[1])
                .or_default()
                .insert(fields[2]);
        }
    }
    for (sample, _) in SAMPLES {
        let chromosomes: Vec<&str> = chromosomes_of
            .get(sample)
            .map(|names| names.iter().copied().collect())
            .unwrap_or_default();
        assert_eq!(chromosomes, CONTIGS, "{sample}'s segments:\n{segments}");
    }
    assert!(
        log.contains(&format!("({segment_lines} segments)")),
        "the log counts {segment_lines} segments:\n{log}"
    );

    // Both chromosomes at once, as a cluster runs them.
    let jobs: Vec<std::process::Child> = CONTIGS
        .iter()
        .map(|contig| {
            let regions = format!("../beds/{contig}.bed");
            let arguments = calling(contig, &["--hidden-dup-fdr", "0", "--regions", &regions]);
            pvc_command(&calls, &[], &as_strs(&arguments))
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

    let one_run = records_of(&without_the_command_line(&calls.join("one_run.vcf")));
    let joined: Vec<String> = CONTIGS
        .iter()
        .flat_map(|contig| {
            records_of(&without_the_command_line(
                &calls.join(format!("{contig}.vcf")),
            ))
        })
        .collect();
    assert!(
        one_run.len() >= 2 * SAMPLES.len(),
        "each sample's site is called on both chromosomes: {} records",
        one_run.len()
    );
    assert_eq!(joined, one_run);

    // The segments are what these runs called with: without them the records differ.
    pvc(
        &calls,
        &[],
        &as_strs(&calling(
            "without",
            &["--hidden-dup-fdr", "0", "--no-inbreeding-segments"],
        )),
    );
    assert_ne!(
        records_of(&without_the_command_line(&calls.join("without.vcf"))),
        one_run,
        "calling with every sample's segments changed no record"
    );
}

/// **A calling run never falls back to the genome-wide coefficients on its own**: it is refused
/// where the segments file is missing and where the parameters file names none, each time naming
/// `estimate-parameters` and the flag that calls without segments; and it calls without them where the
/// flag is given.
#[test]
fn a_run_whose_segments_are_missing_is_refused_and_told_what_to_do() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[]);
    let calls = a_directory_for_calls(here, "calls");

    // The segments file is not beside the parameters file.
    std::fs::rename(here.join(SEGMENTS), here.join("moved_away.tsv")).expect("moved");
    let refused = pvc_refused(&calls, &[], &as_strs(&calling("refused", &[])));
    for part in [
        SEGMENTS,
        "pvc estimate-parameters",
        "--no-inbreeding-segments",
    ] {
        assert!(
            refused.contains(part),
            "{part:?} is missing from: {refused}"
        );
    }
    assert!(!calls.join("refused.vcf").exists(), "no VCF is written");
    pvc(
        &calls,
        &[],
        &as_strs(&calling("without", &["--no-inbreeding-segments"])),
    );
    let log = std::fs::read_to_string(calls.join("without.log")).expect("the log");
    assert!(log.contains("inbreeding segments: not used"), "{log}");
    std::fs::rename(here.join("moved_away.tsv"), here.join(SEGMENTS)).expect("moved back");

    // The parameters file as an older pvc wrote it, without the section.
    let complete = std::fs::read_to_string(here.join(PARAMETERS)).expect("the parameters file");
    let section = complete.find("[autozygosity]").expect("the section");
    let next = complete[section + 1..]
        .find("\n[")
        .map_or(complete.len(), |at| section + 1 + at + 1);
    let silent = format!("{}{}", &complete[..section], &complete[next..]);
    std::fs::write(here.join(PARAMETERS), &silent).expect("rewritten");
    let refused = pvc_refused(&calls, &[], &as_strs(&calling("silent", &[])));
    for part in [
        "names no segments file",
        "pvc estimate-parameters` again",
        "--no-inbreeding-segments",
    ] {
        assert!(
            refused.contains(part),
            "{part:?} is missing from: {refused}"
        );
    }
}

/// **`call-from-psps` has one flag about the segments, and `--output` is required again**: the
/// option that chose among estimating, using and both went with the move of the estimate into
/// `estimate-parameters`.
#[test]
fn the_help_names_the_flag_and_the_output_is_required() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let help = pvc(kept.path(), &[], &["call-from-psps", "--help"]);
    let help = String::from_utf8_lossy(&help.stdout);
    assert!(help.contains("--no-inbreeding-segments"), "{help}");
    assert!(!help.contains("--segments <"), "{help}");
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
    assert!(refused.contains("--output"), "{refused}");
    let help = pvc(kept.path(), &[], &["estimate-parameters", "--help"]);
    let help = String::from_utf8_lossy(&help.stdout);
    assert!(help.contains("<output>.segments.tsv"), "{help}");
    // `--force` replaces the segments file too, and says so.
    let force = help
        .find("--force")
        .map(|at| &help[at..(at + 200).min(help.len())])
        .expect("--force is listed");
    assert!(force.contains("segments file"), "{force}");
}

/// **A parameters file edited by hand is called with its segments**: the user guide tells the user to
/// change a value by editing the file (`doc/user/parameters.md`, "Changing a value"), and it still
/// names the segments file it was written with.
#[test]
fn an_edited_parameters_file_is_called_with_its_segments() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[("PVC_AUTOZYGOSITY_PRIOR", "segments")]);
    let calls = a_directory_for_calls(here, "calls");

    // One sample's inbreeding coefficient, stated by hand.
    let fitted = std::fs::read_to_string(here.join(PARAMETERS)).expect("the parameters file");
    let row = fitted
        .find("{ sample = \"s1\", inbreeding_coefficient = { value = ")
        .expect("s1's [inbreeding] row");
    let value = row + fitted[row..].find("value = ").expect("its value") + "value = ".len();
    let end = value + fitted[value..].find(',').expect("the value ends");
    let edited = format!("{}0.5{}", &fitted[..value], &fitted[end..]);
    assert_ne!(edited, fitted);
    std::fs::write(here.join(PARAMETERS), edited).expect("rewritten");

    pvc(&calls, &[], &as_strs(&calling("edited", &[])));
    let log = std::fs::read_to_string(calls.join("edited.log")).expect("the log");
    assert!(
        log.contains("inbreeding segments: 6 of 6 samples are called with their segments"),
        "{log}"
    );
}

/// **`call-from-alignments`, given a parameters file whose segments were estimated, says in its
/// log that it does not use them.**
///
/// It has no segments by design (`local_autozygosity.md` §2), so the same parameters file gives
/// other genotypes through `call-from-psps`. Until the review of 2026-12-25 its log did not
/// mention them.
#[test]
fn call_from_alignments_says_that_it_does_not_use_the_segments() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[("PVC_AUTOZYGOSITY_PRIOR", "segments")]);
    let mut arguments = vec![
        "call-from-alignments",
        "--reference",
        "genome.fa",
        "--parameters",
        PARAMETERS,
        "--output",
        "direct.vcf",
        "--log",
        "direct.log",
        "--threads",
        "2",
        "--alignment",
    ];
    let alignments: Vec<String> = SAMPLES
        .iter()
        .map(|(sample, _)| format!("{sample}.bam"))
        .collect();
    arguments.extend(alignments.iter().map(String::as_str));
    pvc(here, &[], &arguments);
    let log = std::fs::read_to_string(here.join("direct.log")).expect("the log");
    assert!(
        log.contains("inbreeding segments: not used") && log.contains("pvc call-from-psps"),
        "{log}"
    );
}

/// **Two `estimate-parameters` runs given one `--output` and started together both end well, and
/// leave the files one run leaves**: a job submitted twice.
///
/// Each run's scratch (the emissions of its pass over the psps, and the temporary files its two
/// results are written through) carries the process's id. Until the review of 2026-12-25 the two
/// runs shared those names, and in 28 of 30 such pairs one run stopped with `No such file or
/// directory` on a file the other had renamed or removed.
#[test]
fn two_estimates_of_one_output_started_together_both_end_well() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[]);
    let parameters = std::fs::read(here.join(PARAMETERS)).expect("the parameters file");
    let segments = std::fs::read(here.join(SEGMENTS)).expect("the segments file");
    for round in 0..6 {
        let jobs: Vec<std::process::Child> = ["one.log", "other.log"]
            .iter()
            .map(|log| {
                let more = [
                    "--force",
                    "--quiet",
                    "--log",
                    log,
                    "--no-duplicated-segments",
                ];
                pvc_command(here, &[], &a_fit(&more))
                    .stderr(std::process::Stdio::piped())
                    .spawn()
                    .expect("pvc starts")
            })
            .collect();
        for job in jobs {
            let finished = job.wait_with_output().expect("the job ends");
            assert!(
                finished.status.success(),
                "round {round}: {}",
                String::from_utf8_lossy(&finished.stderr)
            );
        }
        assert_eq!(
            std::fs::read(here.join(PARAMETERS)).expect("the parameters file"),
            parameters,
            "round {round}: the parameters file"
        );
        assert_eq!(
            std::fs::read(here.join(SEGMENTS)).expect("the segments file"),
            segments,
            "round {round}: the segments file"
        );
    }
    let left = files_in(here);
    assert!(
        !left
            .iter()
            .any(|name| name.contains("emissions") || name.ends_with(".partial")),
        "scratch was left behind: {left:?}"
    );
}

/// `estimate-parameters` over the stored cohort once more, its psps named as `psps` in that
/// order, writing into the new directory `directory`: the text of the parameters file and of the
/// segments file it leaves.
fn estimated_again(
    here: &Path,
    directory: &str,
    environment: &[(&str, &str)],
    psps: &[&str],
) -> (String, String) {
    std::fs::create_dir(here.join(directory)).expect("the directory");
    let output = format!("{directory}/{PARAMETERS}");
    let mut arguments = vec!["estimate-parameters", "--reference", "genome.fa"];
    for psp in psps {
        arguments.extend(["--psp", psp]);
    }
    arguments.extend(["--output", &output, "--threads", "2"]);
    arguments.push("--no-duplicated-segments");
    pvc(here, environment, &arguments);
    let read = |name: &str| {
        std::fs::read_to_string(here.join(directory).join(name))
            .unwrap_or_else(|error| panic!("{directory}/{name}: {error}"))
    };
    (read(PARAMETERS), read(SEGMENTS))
}

/// A VCF's lines with the sample columns put in name order, the `#CHROM` line's too. A VCF
/// lists its samples in the order the psps were named in.
fn with_the_samples_in_name_order(lines: &[String]) -> Vec<String> {
    let header = lines
        .iter()
        .find(|line| line.starts_with("#CHROM"))
        .expect("the VCF names its columns");
    let samples: Vec<&str> = header.split('\t').skip(9).collect();
    let mut order: Vec<usize> = (0..samples.len()).collect();
    order.sort_by_key(|&index| samples[index]);
    lines
        .iter()
        .map(|line| {
            if line.starts_with("##") {
                return line.clone();
            }
            let columns: Vec<&str> = line.split('\t').collect();
            let mut sorted: Vec<&str> = columns[..9].to_vec();
            sorted.extend(order.iter().map(|&index| columns[9 + index]));
            sorted.join("\t")
        })
        .collect()
}

/// The six psps of the stored cohort, out of sample-name order.
const OUT_OF_NAME_ORDER: [&str; 6] = [
    "psps/s4.psp",
    "psps/s6.psp",
    "psps/s1.psp",
    "psps/s3.psp",
    "psps/s5.psp",
    "psps/s2.psp",
];

/// **The same psps named in another order are the same cohort** (`local_autozygosity.md` §3.1,
/// "the segments file and the parameters file do not depend on the order the psps were named
/// in", and §5, the `psp-set-digest`).
///
/// Every sample is given segments (`PVC_AUTOZYGOSITY_PRIOR=segments`), and the six samples'
/// blocks of the segments file differ from each other, so a block or an `[autozygosity]` row
/// given to another sample would show.
///
/// - `estimate-parameters` with the psps named one by one out of name order writes the same
///   bytes, in both files, as with the directory named.
/// - `call-from-psps` with the psps named out of name order takes the segments file estimated
///   in name order (the fingerprint of the psps is the same) and writes the same VCF but for
///   the order of its sample columns, which is the order the psps were named in.
#[test]
fn psps_named_in_another_order_give_the_same_files_and_the_same_calls() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    let every_sample_segments = [("PVC_AUTOZYGOSITY_PRIOR", "segments")];
    a_cohort_stored_and_fitted(here, &every_sample_segments);
    let parameters = std::fs::read_to_string(here.join(PARAMETERS)).expect("the parameters");
    let segments = std::fs::read_to_string(here.join(SEGMENTS)).expect("the segments");
    let blocks: Vec<&str> = segments.split("sample\t").skip(1).collect();
    assert_eq!(blocks.len(), SAMPLES.len());
    for (index, block) in blocks.iter().enumerate() {
        let (_, its_segments) = block.split_once('\n').expect("a block has segments");
        for other in &blocks[index + 1..] {
            let (_, the_others) = other.split_once('\n').expect("a block has segments");
            assert_ne!(
                its_segments, the_others,
                "two samples with the same segments"
            );
        }
    }

    let (reordered_parameters, reordered_segments) = estimated_again(
        here,
        "reordered",
        &every_sample_segments,
        &OUT_OF_NAME_ORDER,
    );
    assert_eq!(
        reordered_segments, segments,
        "the segments file depends on the order the psps were named in"
    );
    assert_eq!(
        reordered_parameters, parameters,
        "the parameters file depends on the order the psps were named in"
    );

    let in_name_order = a_directory_for_calls(here, "in_name_order");
    pvc(&in_name_order, &[], &as_strs(&calling("calls", &[])));
    let mut reordered: Vec<String> = ["call-from-psps", "--reference", "../genome.fa"]
        .iter()
        .map(|&word| word.to_owned())
        .collect();
    for psp in OUT_OF_NAME_ORDER {
        reordered.extend(["--psp".to_owned(), format!("../{psp}")]);
    }
    reordered.extend(
        [
            "--parameters",
            "../cohort.parameters.toml",
            "--threads",
            "2",
            "--output",
            "calls.vcf",
            "--log",
            "calls.log",
        ]
        .iter()
        .map(|&word| word.to_owned()),
    );
    let out_of_order = a_directory_for_calls(here, "out_of_order");
    pvc(&out_of_order, &[], &as_strs(&reordered));
    let log = std::fs::read_to_string(out_of_order.join("calls.log")).expect("the log");
    assert!(
        log.contains(&format!(
            "inbreeding segments: {0} of {0} samples are called with their segments",
            SAMPLES.len()
        )),
        "the run named out of order calls with the segments:\n{log}"
    );
    let in_name_order = without_the_command_line(&in_name_order.join("calls.vcf"));
    let reordered = without_the_command_line(&out_of_order.join("calls.vcf"));
    assert!(
        !records_of(&in_name_order).is_empty(),
        "the fixture has variants"
    );
    assert_ne!(
        reordered, in_name_order,
        "the sample columns follow the order the psps were named in"
    );
    assert_eq!(
        with_the_samples_in_name_order(&reordered),
        in_name_order,
        "the calls depend on the order the psps were named in"
    );
}

/// The value of `key` in each row of the parameters file's `[autozygosity]` section.
fn autozygosity_values(parameters: &str, key: &str) -> Vec<f64> {
    let marker = format!(", {key} = ");
    parameters
        .lines()
        .filter(|line| line.contains("{ sample = \"") && line.contains(&marker))
        .map(|row| {
            let (_, rest) = row.split_once(&marker).expect("the row holds the key");
            let value = rest.split([',', ' ']).next().expect("a value");
            value.parse().expect("a number")
        })
        .collect()
}

/// **`PVC_AUTOZYGOSITY_CLUSTERS=off` leaves the heterozygous-cluster state out of the segment
/// model** (`local_autozygosity.md` §3.3; a measurement switch, read by `estimate-parameters`).
/// The switch is read from the environment, so this takes two runs of the binary.
///
/// On the six samples of the stored cohort, fitted by default, each sample's row of
/// `[autozygosity]` gives the cluster state a share above zero (between 1 and 161 millionths
/// of the genome). With the switch off every row gives it none, and each sample's evidence of
/// inbreeding is another number: the model has two parameters fewer to pay for.
#[test]
fn the_cluster_state_is_left_out_when_the_variable_says_off() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored_and_fitted(here, &[]);
    let modelled = std::fs::read_to_string(here.join(PARAMETERS)).expect("the parameters");
    let (left_out, _) = estimated_again(
        here,
        "without_clusters",
        &[("PVC_AUTOZYGOSITY_CLUSTERS", "off")],
        &["psps/"],
    );
    let shares = autozygosity_values(&modelled, "cluster_share");
    assert_eq!(shares.len(), SAMPLES.len());
    assert!(
        shares.iter().all(|&share| share > 0.0),
        "modelled, every sample is given a share of clusters: {shares:?}"
    );
    let shares = autozygosity_values(&left_out, "cluster_share");
    assert_eq!(shares.len(), SAMPLES.len());
    assert!(
        shares.iter().all(|&share| share == 0.0),
        "left out, no sample is given one: {shares:?}"
    );
    let evidence = autozygosity_values(&modelled, "evidence_of_inbreeding");
    let evidence_left_out = autozygosity_values(&left_out, "evidence_of_inbreeding");
    for (modelled, left_out) in evidence.iter().zip(&evidence_left_out) {
        assert!(
            (modelled - left_out).abs() > 1.0,
            "the evidence is that of another model: {modelled} and {left_out}"
        );
    }
}

/// The positions, on each chromosome, at which the samples of
/// [`a_cohort_with_a_sample_inbred_on_one_chromosome`] vary: every 20 bases, clear of [`REPEAT`].
fn the_varying_positions() -> Vec<usize> {
    (0..CONTIG_LENGTH / 20)
        .map(|index| 10 + index * 20)
        .filter(|position| !(REPEAT.0 - 20..REPEAT.1 + 20).contains(position))
        .collect()
}

/// The sample of that cohort whose inbreeding along the genome cannot be trusted.
const INBRED_ON_ONE_CHROMOSOME: &str = "mixed";

/// **A cohort with one sample that is heterozygous along the first chromosome and homozygous
/// along the second**, at positions where the five other samples are heterozygous on both: in
/// `here`, the reference with its catalogue and one psp a sample in `psps/`.
///
/// That sample's reads show inbreeding on one chromosome and none on the other, so the model
/// finds it inbred; and on two chromosomes of [`CONTIG_LENGTH`] bases any expected switch
/// between the two states is thousands a megabase, so its segments cannot be trusted.
fn a_cohort_with_a_sample_inbred_on_one_chromosome(here: &Path) {
    let bases = the_bases();
    let text = std::str::from_utf8(&bases).expect("ACGT is text");
    std::fs::write(
        here.join("genome.fa"),
        format!(">{}\n{text}\n>{}\n{text}\n", CONTIGS[0], CONTIGS[1]),
    )
    .expect("the reference is written");
    pvc(here, &[], &["repeat-catalog", "--reference", "genome.fa"]);
    let varying = the_varying_positions();
    let heterozygous = |_: usize, position: usize| usize::from(varying.contains(&position));
    let mixed = |contig: usize, position: usize| match varying
        .iter()
        .position(|&varies| varies == position)
    {
        None => 0,
        Some(index) if contig == 0 || index == 0 => 1,
        Some(index) => 2 * (index % 2),
    };
    type Allele<'a> = &'a dyn Fn(usize, usize) -> usize;
    let samples: [(&str, Allele); 6] = [
        ("h1", &heterozygous),
        ("h2", &heterozygous),
        ("h3", &heterozygous),
        ("h4", &heterozygous),
        ("h5", &heterozygous),
        (INBRED_ON_ONE_CHROMOSOME, &mixed),
    ];
    for (sample, copies) in samples {
        an_alignment_file_carrying(here, sample, copies, &bases);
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
}

/// The arguments of `estimate-parameters` over the stored psps, writing [`PARAMETERS`], with `more`
/// after them.
fn a_fit<'a>(more: &[&'a str]) -> Vec<&'a str> {
    let mut arguments = vec![
        "estimate-parameters",
        "--reference",
        "genome.fa",
        "--psp",
        "psps/",
        "--output",
        PARAMETERS,
        "--threads",
        "2",
    ];
    arguments.extend(more);
    arguments
}

/// [`a_fit`] without looking for duplicated segments, with `environment` added to its environment and
/// `more` after its arguments: what it printed.
fn estimating(here: &Path, environment: &[(&str, &str)], more: &[&str]) -> Output {
    let mut arguments = a_fit(more);
    arguments.push("--no-duplicated-segments");
    pvc(here, environment, &arguments)
}

/// Each sample's outcome in the segments file, in the file's order: `(sample, outcome)`.
fn outcomes_in(segments_file: &Path) -> Vec<(String, String)> {
    std::fs::read_to_string(segments_file)
        .expect("the segments file reads")
        .lines()
        .filter(|line| line.starts_with("sample\t"))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[1].to_owned(), fields[2].to_owned())
        })
        .collect()
}

/// What both commands print about [`INBRED_ON_ONE_CHROMOSOME`]: the warning's first line.
const THE_WARNING: &str = "autozygosity: the inbreeding along the genome of 1 sample(s) could \
                           not be trusted; they are called at their genome-wide coefficient:";

/// The warning's line about the sample, in `text`: its name and the two numbers that ruled it
/// out. Panics, showing the text, where the warning or the line is not there.
fn the_untrustworthy_samples_line(text: &str) -> String {
    assert!(text.contains(THE_WARNING), "the warning is in:\n{text}");
    text.lines()
        .find(|line| line.starts_with(&format!("  {INBRED_ON_ONE_CHROMOSOME}: ")))
        .unwrap_or_else(|| panic!("the warning names the sample, in:\n{text}"))
        .to_owned()
}

/// **Both commands warn, on the terminal and in the log, about a sample that is inbred and
/// whose segments cannot be trusted** (`local_autozygosity.md` §3.6): `estimate-parameters`,
/// which finds it, and `call-from-psps`, which calls it at its genome-wide coefficient. The
/// warning names the sample and the two numbers that ruled it out, the same in both.
///
/// Also here, because the same two runs show them: `estimate-parameters` writes its log as
/// `pvc_call_parameters.log` beside its output when no `--log` is given, and each command's log
/// counts the samples by outcome.
#[test]
fn both_commands_warn_about_a_sample_whose_segments_cannot_be_trusted() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_with_a_sample_inbred_on_one_chromosome(here);

    let estimate = estimating(here, &[], &[]);
    let printed = String::from_utf8_lossy(&estimate.stderr).into_owned();
    assert!(
        printed.contains(&format!("warning: {THE_WARNING}")),
        "estimate-parameters prints:\n{printed}"
    );
    let line = the_untrustworthy_samples_line(&printed);
    assert!(
        line.contains(" switches a megabase (at most 5), ")
            && line.ends_with(" of sites decided (at least 0.75)"),
        "{line}"
    );
    assert_eq!(
        outcomes_in(&here.join(SEGMENTS))
            .iter()
            .filter(|(_, outcome)| outcome == "untrustworthy")
            .map(|(sample, _)| sample.as_str())
            .collect::<Vec<_>>(),
        [INBRED_ON_ONE_CHROMOSOME],
        "the segments file says the same"
    );
    let log = std::fs::read_to_string(here.join("pvc_call_parameters.log"))
        .expect("estimate-parameters' log, at its default name beside the output");
    assert!(log.contains(&format!(" WARN  {THE_WARNING}")), "{log}");
    assert_eq!(the_untrustworthy_samples_line(&log), line);
    assert!(
        log.contains("inbreeding segments: samples by outcome: not_inbred 5, untrustworthy 1"),
        "{log}"
    );

    let calls = a_directory_for_calls(here, "calls");
    let call = pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let printed = String::from_utf8_lossy(&call.stderr).into_owned();
    assert!(
        printed.contains(&format!("warning: {THE_WARNING}")),
        "call-from-psps prints:\n{printed}"
    );
    assert_eq!(
        the_untrustworthy_samples_line(&printed),
        line,
        "the same sample and the same two numbers as estimate-parameters printed"
    );
    let log = std::fs::read_to_string(calls.join("calls.log")).expect("the calling log");
    assert!(log.contains(&format!(" WARN  {THE_WARNING}")), "{log}");
    assert!(
        log.contains(
            "inbreeding segments: 0 of 6 samples are called with their segments (0 segments), \
             the others at their genome-wide coefficient; samples by outcome: not_inbred 5, \
             untrustworthy 1"
        ),
        "{log}"
    );
}

/// **The parameters file is never on disk without its segments file**
/// (`local_autozygosity.md` §4.3): `estimate-parameters` writes the segments file first. Here
/// the segments file cannot be written, because a directory has its name, and the run ends
/// with a failing exit status, names that path, and leaves no parameters file.
///
/// Written the other way round, this run would leave a parameters file that says its segments
/// were estimated, with no segments beside it.
#[test]
fn a_parameters_file_is_not_written_when_its_segments_file_cannot_be() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_with_a_sample_inbred_on_one_chromosome(here);
    std::fs::create_dir(here.join(SEGMENTS)).expect("a directory in the segments file's place");

    let printed = pvc_refused(here, &[], &a_fit(&["--no-duplicated-segments", "--force"]));

    assert!(
        printed.contains(SEGMENTS),
        "the refusal names the file:\n{printed}"
    );
    assert!(
        !here.join(PARAMETERS).exists(),
        "no parameters file without its segments:\n{printed}"
    );
}

/// **`PVC_AUTOZYGOSITY_PRIOR` forces one outcome on every sample** (`local_autozygosity.md`
/// §3.6, for measurement only): under `not_inbred` the sample the fit would not trust is
/// written `not_inbred` and nothing is warned of; under `segments` every sample is written
/// `segments`.
#[test]
fn the_prior_variable_forces_one_outcome_on_every_sample() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_with_a_sample_inbred_on_one_chromosome(here);

    for forced in ["not_inbred", "segments"] {
        let estimate = estimating(here, &[("PVC_AUTOZYGOSITY_PRIOR", forced)], &["--force"]);
        let printed = String::from_utf8_lossy(&estimate.stderr).into_owned();
        let outcomes = outcomes_in(&here.join(SEGMENTS));
        assert_eq!(outcomes.len(), 6, "a block a sample");
        assert!(
            outcomes.iter().all(|(_, outcome)| outcome == forced),
            "under {forced}: {outcomes:?}"
        );
        assert!(
            !printed.contains("could not be trusted"),
            "no sample is left untrustworthy under {forced}:\n{printed}"
        );
    }
}

/// **`PVC_AUTOZYGOSITY_KEEP_EMISSIONS=1` keeps the first pass's likelihoods beside the
/// parameters file, and without it nothing of them is left** (`local_autozygosity.md` §6).
#[test]
fn the_first_passes_likelihoods_are_kept_only_when_asked_for() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_with_a_sample_inbred_on_one_chromosome(here);
    let emissions = "cohort.parameters.toml.autozygosity_emissions.bin";
    let left_of_the_emissions = || -> Vec<String> {
        files_in(here)
            .into_iter()
            .filter(|name| name.contains("autozygosity_emissions"))
            .collect()
    };

    estimating(here, &[], &[]);
    assert_eq!(left_of_the_emissions(), Vec::<String>::new());

    estimating(
        here,
        &[("PVC_AUTOZYGOSITY_KEEP_EMISSIONS", "1")],
        &["--force"],
    );
    assert_eq!(left_of_the_emissions(), [emissions]);
    let bytes = std::fs::read(here.join(emissions)).expect("the kept file reads");
    assert!(
        bytes.starts_with(b"PVCAZEM"),
        "it is the emission file, by its first bytes"
    );
}

/// **`estimate-parameters --inbreeding` takes the decision away from every sample**
/// (`local_autozygosity.md` §3.6, "The user chooses first"): each is written `declared`, with
/// no segment, and the sample the fit would not trust is not warned about. `call-from-psps`
/// then calls every sample at the declared coefficient.
#[test]
fn a_declared_coefficient_leaves_every_sample_declared_and_without_segments() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_with_a_sample_inbred_on_one_chromosome(here);

    let estimate = estimating(here, &[], &["--inbreeding", "0"]);
    let printed = String::from_utf8_lossy(&estimate.stderr).into_owned();

    let outcomes = outcomes_in(&here.join(SEGMENTS));
    assert_eq!(outcomes.len(), 6, "a block a sample");
    assert!(
        outcomes.iter().all(|(_, outcome)| outcome == "declared"),
        "{outcomes:?}"
    );
    assert!(!printed.contains("could not be trusted"), "{printed}");
    assert!(
        printed.contains("inbreeding segments: samples by outcome: declared 6"),
        "{printed}"
    );
    let parameters = std::fs::read_to_string(here.join(PARAMETERS)).expect("the parameters");
    assert_eq!(autozygosity_values(&parameters, "segments"), [0.0; 6]);

    let calls = a_directory_for_calls(here, "calls");
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let log = std::fs::read_to_string(calls.join("calls.log")).expect("the calling log");
    assert!(
        log.contains("0 of 6 samples are called with their segments")
            && log.contains("samples by outcome: declared 6"),
        "{log}"
    );
}

/// The value of `name` in the header of a segments file.
fn in_the_header(segments: &str, name: &str) -> String {
    let marker = format!("##{name}=");
    segments
        .lines()
        .find_map(|line| line.strip_prefix(&marker))
        .unwrap_or_else(|| panic!("no {marker} in:\n{segments}"))
        .to_owned()
}

fn text_of(path: PathBuf) -> String {
    std::fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// **One `estimate-parameters` run finds the segments, then fits, and one `call-from-psps` run uses
/// both files**, neither told where the segments are.
///
/// - The segments are on disk before the fits begin, by the log's order.
/// - They are those `pvc dev detect-segments` finds, and a fit given that tool's file writes the same
///   two files.
/// - The parameters file names the segments file and holds no row of an estimate made after the fits.
/// - The psps named in another order give the same two files.
/// - The same two files come from two runs given one `--output` at the same time.
#[test]
fn one_run_finds_the_segments_and_fits_without_them() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    pvc(here, &[], &a_fit(&[]));
    let parameters = text_of(here.join(PARAMETERS));
    let segments = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&segments, "duplicated-segments"),
        "looked_for"
    );
    assert_eq!(outcomes_in(&here.join(SEGMENTS)).len(), SAMPLES.len());
    assert!(
        parameters.contains("[autozygosity]") && parameters.contains("segments_file = \""),
        "{parameters}"
    );
    assert_eq!(
        autozygosity_values(&parameters, "segments"),
        Vec::<f64>::new()
    );
    let log = text_of(here.join("pvc_call_parameters.log"));
    let at = |line: &str| {
        log.find(line)
            .unwrap_or_else(|| panic!("{line:?} is not in:\n{log}"))
    };
    assert!(
        at("segments: written to cohort.parameters.toml.segments.tsv") < at("SNP/indel fit"),
        "{log}"
    );
    assert!(log.contains("give --segments cohort.parameters.toml.segments.tsv"));

    let detect = [
        "dev",
        "detect-segments",
        "--reference",
        "genome.fa",
        "--psp",
        "psps/",
        "--output",
        "apart.tsv",
    ];
    pvc(here, &[], &detect);
    assert_eq!(text_of(here.join("apart.tsv")), segments);
    std::fs::create_dir(here.join("given")).expect("the directory");
    let given = "given/cohort.parameters.toml";
    let mut arguments = a_fit(&["--segments", "apart.tsv"]);
    arguments[6] = given;
    pvc(here, &[], &arguments);
    assert_eq!(text_of(here.join(given)), parameters);
    assert_eq!(text_of(here.join("given").join(SEGMENTS)), segments);

    let mut reordered = vec!["estimate-parameters", "--reference", "genome.fa"];
    for psp in OUT_OF_NAME_ORDER {
        reordered.extend(["--psp", psp]);
    }
    std::fs::create_dir(here.join("reordered")).expect("the directory");
    let output = format!("reordered/{PARAMETERS}");
    reordered.extend(["--output", &output, "--threads", "2"]);
    pvc(here, &[], &reordered);
    assert_eq!(text_of(here.join(&output)), parameters);
    assert_eq!(text_of(here.join("reordered").join(SEGMENTS)), segments);

    let jobs: Vec<std::process::Child> = ["one.log", "other.log"]
        .iter()
        .map(|log| {
            pvc_command(here, &[], &a_fit(&["--force", "--quiet", "--log", log]))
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
    assert_eq!(text_of(here.join(PARAMETERS)), parameters);
    assert_eq!(text_of(here.join(SEGMENTS)), segments);

    let calls = a_directory_for_calls(here, "calls");
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let log = text_of(calls.join("calls.log"));
    for part in [
        "segments: 0 of 6 samples have duplicated segments",
        "inbreeding segments: ",
    ] {
        assert!(log.contains(part), "{part:?} is not in:\n{log}");
    }
    assert!(!records_of(&without_the_command_line(&calls.join("calls.vcf"))).is_empty());
}

/// **A run whose fit fails leaves the segments it had found, and the next can use them**, with the
/// result of a run that never failed. The fit fails on a byte changed in one psp's census, which it
/// reads only once the segments have been found.
///
/// A run without options is refused over that file, and told of `--segments`.
#[test]
fn the_segments_are_kept_when_the_fit_fails() {
    use pop_var_caller::psp::PspReader;
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    let psp = here.join("psps/s3.psp");
    let whole = std::fs::read(&psp).expect("the psp reads");
    let footer = *PspReader::open(&psp).expect("the psp opens").footer();
    let mut damaged = whole.clone();
    damaged[(footer.trailer_offset + footer.trailer_bytes / 2) as usize] ^= 0xFF;
    std::fs::write(&psp, damaged).expect("the psp is written");

    let printed = pvc_refused(here, &[], &a_fit(&[]));
    assert!(
        printed.contains("error: fitting the cohort"),
        "the run stops in the fit:\n{printed}"
    );
    assert!(!here.join(PARAMETERS).exists());
    let segments = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&segments, "duplicated-segments"),
        "looked_for"
    );

    std::fs::write(&psp, whole).expect("the psp is written");
    let printed = pvc_refused(here, &[], &a_fit(&[]));
    assert!(
        printed.contains(&format!("give --segments {SEGMENTS} --force")),
        "{printed}"
    );
    pvc(here, &[], &a_fit(&["--segments", SEGMENTS, "--force"]));
    let log = text_of(here.join("pvc_call_parameters.log"));
    assert!(
        !log.contains("looking for the duplicated"),
        "the segments were looked for again:\n{log}"
    );
    assert_eq!(text_of(here.join(SEGMENTS)), segments);
    let parameters = text_of(here.join(PARAMETERS));

    // The same without `--force`, with a log of another name; and over finished parameters.
    std::fs::remove_file(here.join(PARAMETERS)).expect("removed");
    let more = ["--segments", SEGMENTS, "--log", "again.log"];
    pvc(here, &[], &a_fit(&more));
    assert_eq!(text_of(here.join(PARAMETERS)), parameters);
    let printed = pvc_refused(here, &[], &a_fit(&more));
    assert!(
        printed.contains("cohort.parameters.toml is already there; pass --force"),
        "{printed}"
    );

    // What a run that never failed writes.
    pvc(here, &[], &a_fit(&["--force"]));
    assert_eq!(text_of(here.join(PARAMETERS)), parameters);
    assert_eq!(text_of(here.join(SEGMENTS)), segments);
}

/// **What `--segments` refuses**: a file in which duplicated segments were not looked for, one of
/// other psps, one of the older format, and the flag that asks for none.
#[test]
fn a_segments_file_that_cannot_be_used_is_refused() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    estimating(here, &[], &[]);
    let not_looked_for = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&not_looked_for, "duplicated-segments"),
        "not_looked_for"
    );
    for (name, text, says) in [
        (
            "not_looked_for.tsv",
            not_looked_for.clone(),
            "were not looked for when this file was made",
        ),
        (
            "older.tsv",
            not_looked_for.replace("##pvc-segments=2", "##pvc-segments=1"),
            "pvc estimate-parameters",
        ),
        (
            "others.tsv",
            not_looked_for
                .replace(
                    &in_the_header(&not_looked_for, "psp-set-digest"),
                    "0000000000000000",
                )
                .replace("=not_looked_for", "=looked_for"),
            "psps",
        ),
    ] {
        std::fs::write(here.join(name), text).expect("written");
        let mut arguments = a_fit(&["--segments", name, "--force"]);
        arguments[6] = "refused.toml";
        let printed = pvc_refused(here, &[], &arguments);
        assert!(printed.contains(says), "{says:?} is not in:\n{printed}");
        assert!(!here.join("refused.toml").exists());
        assert!(!here.join("refused.toml.segments.tsv").exists());
    }
    let more = ["--segments", "x.tsv", "--no-duplicated-segments"];
    let printed = pvc_refused(here, &[], &a_fit(&more));
    assert!(printed.contains("cannot be used with"), "{printed}");
}

/// **Fewer than five samples are fitted without looking for duplicated segments, as
/// `--no-duplicated-segments` asks of any cohort**, and the log says why. `pvc dev detect-segments`
/// refuses them.
#[test]
fn fewer_than_five_samples_are_fitted_without_looking_for_duplicated_segments() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    for sample in ["s5", "s6"] {
        std::fs::remove_file(here.join(format!("psps/{sample}.psp"))).expect("removed");
    }
    pvc(here, &[], &a_fit(&[]));
    let log = text_of(here.join("pvc_call_parameters.log"));
    assert!(
        log.contains("duplicated segments: not looked for: with fewer than 5 samples"),
        "{log}"
    );
    let parameters = text_of(here.join(PARAMETERS));
    let segments = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&segments, "duplicated-segments"),
        "not_looked_for"
    );
    assert_eq!(autozygosity_values(&parameters, "segments").len(), 4);
    estimating(here, &[], &["--force"]);
    assert_eq!(text_of(here.join(PARAMETERS)), parameters);
    assert_eq!(text_of(here.join(SEGMENTS)), segments);

    let calls = a_directory_for_calls(here, "calls");
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let log = text_of(calls.join("calls.log"));
    assert!(log.contains("inbreeding segments: "), "{log}");
    assert!(!log.contains("have duplicated segments"), "{log}");

    let detect = [
        "dev",
        "detect-segments",
        "--reference",
        "genome.fa",
        "--psp",
        "psps/",
        "--output",
        "apart.tsv",
    ];
    let printed = pvc_refused(here, &[], &detect);
    assert!(
        printed.contains("4 samples are too few to look for duplicated segments in"),
        "{printed}"
    );
    assert!(!here.join("apart.tsv").exists());
}

/// **`--inbreeding` states every sample's coefficient, and duplicated segments are still looked
/// for.** Calling uses the stated one along the whole genome.
#[test]
fn a_declared_coefficient_does_not_stop_the_search_for_duplicated_segments() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    pvc(here, &[], &a_fit(&["--inbreeding", "0.9"]));
    let segments = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&segments, "duplicated-segments"),
        "looked_for"
    );
    let parameters = text_of(here.join(PARAMETERS));
    assert!(parameters.contains("value = 0.9, warrant = \"supplied\""));
    let calls = a_directory_for_calls(here, "calls");
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let log = text_of(calls.join("calls.log"));
    assert!(log.contains("samples by outcome: declared 6"), "{log}");
}

/// **A cohort's own ground, `--regions` at `generate-psps`, is looked in alone**: psps of one
/// chromosome are fitted and called as those of the whole genome are.
#[test]
fn psps_written_over_regions_are_looked_in_and_called() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let here = kept.path();
    a_cohort_stored(here);
    for (sample, _) in SAMPLES {
        let alignment = format!("{sample}.bam");
        let walk = [
            "generate-psps",
            "--reference",
            "genome.fa",
            "--alignment",
            &alignment,
            "--output-dir",
            "psps/",
            "--regions",
            "beds/chr02.bed",
            "--force",
        ];
        pvc(here, &[], &walk);
    }
    pvc(here, &[], &a_fit(&[]));
    let segments = text_of(here.join(SEGMENTS));
    assert_eq!(
        in_the_header(&segments, "duplicated-segments"),
        "looked_for"
    );
    let calls = a_directory_for_calls(here, "calls");
    pvc(&calls, &[], &as_strs(&calling("calls", &[])));
    let records = records_of(&without_the_command_line(&calls.join("calls.vcf")));
    assert!(!records.is_empty() && records.iter().all(|it| it.starts_with("chr02\t")));
}
