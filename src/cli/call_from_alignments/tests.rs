//! The command surface: what a person may type, what is refused before a byte is read, and
//! what the refusals tell them to do next.

use super::*;
use clap::Parser;

use crate::calling::parameters_file::{
    CensusIdentity, DeclaredInbreeding, ParametersFile, ReadsBehindEachCalibration,
};
use crate::calling::run_parameters::RunParameters;
use crate::cli::calling_run;
use crate::cli::run_ground::{GroundError, routing_criteria, segments_over};
use crate::read::input::read_groups::ReadGroups;
use crate::reference_info::ReferenceInfo;
use crate::region_typing::{GenomeRegions, RegionKind, TypedRegion, TypedRegionConfig};
use crate::regions::ContigBounds;
use crate::repeat_catalog::{ReadScope, RepeatCatalog, StrRepeatCriteria};
use crate::types::InbreedingF;
use crate::types::Ploidy;

use crate::cli::command_line::{Cli, PopVarCallerCommand};

/// Parse an argument vector into this subcommand's arguments, refusing any other subcommand.
fn args_of(argv: &[&str]) -> CallFromAlignmentsArgs {
    match Cli::parse_from(argv).cmd {
        PopVarCallerCommand::CallFromAlignments(args) => args,
        other => panic!("expected call-from-alignments, got {other:?}"),
    }
}

/// Try to parse, and hand back clap's own refusal.
fn refusal_of(argv: &[&str]) -> clap::Error {
    Cli::try_parse_from(argv).expect_err("these arguments are refused")
}

/// The shortest run a person can type: a reference, one alignment file, somewhere to write, and
/// the defaults.
fn a_defaults_run() -> Vec<&'static str> {
    vec![
        "pvc",
        "call-from-alignments",
        "--reference",
        "ref.fa",
        "--alignment",
        "one.cram",
        "--output",
        "calls.vcf.gz",
        "--defaults",
    ]
}

/// **The subcommand is spelled `call-from-alignments`** — kebab-cased from its enum variant,
/// like the three beside it. The name is the command surface's, agreed for all four modes
/// (`doc/devel/ng/spec/typed_regions_cli.md`), so it is pinned rather than left to clap's
/// derive.
#[test]
fn the_subcommand_is_spelled_call_from_alignments() {
    let args = args_of(&a_defaults_run());

    assert_eq!(args.reference, PathBuf::from("ref.fa"));
    assert_eq!(args.output, PathBuf::from("calls.vcf.gz"));
    assert_eq!(args.alignments, vec![PathBuf::from("one.cram")]);
    assert!(args.defaults);
    assert!(args.parameters.is_none());
}

/// **A run naming neither a parameters file nor the defaults calls with the defaults**
/// (`doc/devel/ng/spec/command_line.md` §5.1, 2026-12-04), and its arguments are the very ones a
/// `--defaults` run parses into. Everything the run writes is made from these arguments — the
/// numbers, the VCF's `##pvcParameters=defaults`, the log's settings and parameters block — except
/// the command line itself, echoed as typed; so equal arguments are an identical run.
#[test]
fn a_run_that_names_neither_a_parameters_file_nor_the_defaults_calls_with_the_defaults() {
    let mut without_the_flag = a_defaults_run();
    without_the_flag.retain(|argument| *argument != "--defaults");

    let implied = args_of(&without_the_flag);

    assert!(implied.defaults);
    assert!(implied.parameters.is_none());
    assert_eq!(
        format!("{implied:?}"),
        format!("{:?}", args_of(&a_defaults_run())),
        "the run without the flag parses into the run with it",
    );

    // The log records the setting from the parsed command line: `true` either way.
    let matches = <Cli as clap::CommandFactory>::command()
        .try_get_matches_from(&without_the_flag)
        .expect("the command line parses");
    let (_, ran) = matches.subcommand().expect("a subcommand ran");
    assert_eq!(ran.get_one::<bool>("defaults"), Some(&true));
}

/// **A run with a parameters file is not a defaults run**: the implied `--defaults` gives way.
#[test]
fn a_run_with_a_parameters_file_is_not_a_defaults_run() {
    let args = args_of(&[
        "pvc",
        "call-from-alignments",
        "--reference",
        "ref.fa",
        "--alignment",
        "one.cram",
        "--output",
        "calls.vcf.gz",
        "--parameters",
        "fitted.parameters.toml",
    ]);

    assert!(!args.defaults);
    assert_eq!(
        args.parameters,
        Some(PathBuf::from("fitted.parameters.toml"))
    );
}

/// **A run cannot both supply its numbers and ask for the defaults**, since the two are
/// different claims about what the genotypes rest on.
#[test]
fn a_run_that_names_both_a_parameters_file_and_the_defaults_is_refused() {
    let mut argv = a_defaults_run();
    argv.extend(["--parameters", "fitted.parameters.toml"]);

    let refusal = refusal_of(&argv);

    assert!(
        refusal.to_string().contains("--parameters"),
        "the refusal names the two that conflict, and got: {refusal}",
    );
}

/// **Every sample is one `--alignment`**, repeated, and a run with none is refused before a
/// reference is read.
#[test]
fn the_alignment_flag_repeats_and_keeps_the_order_it_was_given() {
    let args = args_of(&[
        "pvc",
        "call-from-alignments",
        "--reference",
        "ref.fa",
        "--alignment",
        "zeta.cram",
        "--alignment",
        "alpha.cram",
        "--output",
        "calls.vcf",
        "--defaults",
    ]);

    assert_eq!(
        args.alignments,
        vec![PathBuf::from("zeta.cram"), PathBuf::from("alpha.cram")],
        "the run's sample order is the order the files were named in",
    );
    assert!(
        refusal_of(&[
            "pvc",
            "call-from-alignments",
            "--reference",
            "ref.fa",
            "--output",
            "calls.vcf",
            "--defaults",
        ])
        .to_string()
        .contains("--alignment"),
    );
}

/// The ground defaults to every base of every contig, and the catalog to the file
/// `repeat-catalog` writes beside the reference.
#[test]
fn the_ground_and_the_catalog_have_defaults_a_person_need_not_type() {
    let args = args_of(&a_defaults_run());

    assert!(args.regions.is_none(), "no BED means the whole genome");
    assert!(args.catalog.is_none());
    assert_eq!(
        args.calling.ploidy, None,
        "a ploidy nobody typed is absent, not two — which is what lets a supplied file's own \
         ploidy be taken without the flag's default contradicting it",
    );
    assert_eq!(
        calling_run::ploidy_asked_for(args.calling.ploidy)
            .expect("two is a ploidy")
            .get(),
        calling_run::DEFAULT_PLOIDY,
    );
}

/// **A ploidy past what the read likelihood scores is refused before anything is read.**
///
/// It was a panic until 2026-09-01, and one reached after the whole cohort had been opened:
/// `Ploidy::try_new` turns down zero and nothing else, and the read likelihood's copy-share
/// table asserts at seventeen. A polyploid crop is an ordinary thing to call — sugarcane runs to
/// about twelve copies — so a person who types twenty gets a sentence naming the ceiling.
#[test]
fn a_ploidy_past_what_the_caller_scores_is_refused_and_names_the_ceiling() {
    let mut argv = a_defaults_run();
    argv.extend(["--ploidy", "20"]);
    let args = args_of(&argv);

    let refused = calling_run::ploidy_asked_for(args.calling.ploidy)
        .expect_err("twenty copies cannot be scored");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("16"),
        "the message names the ceiling, and got: {rendered}",
    );
    assert!(
        calling_run::ploidy_asked_for(
            args_of(&{
                let mut argv = a_defaults_run();
                argv.extend(["--ploidy", "16"]);
                argv
            })
            .calling
            .ploidy
        )
        .is_ok(),
        "sixteen is the ceiling and is scored, so the refusal is not off by one",
    );
}

/// A ploidy of zero is not a genome, and is refused with the type's own words.
#[test]
fn a_ploidy_of_zero_is_refused() {
    let mut argv = a_defaults_run();
    argv.extend(["--ploidy", "0"]);

    assert!(calling_run::ploidy_asked_for(args_of(&argv).calling.ploidy).is_err());
}

/// **`--output` naming a directory is refused before the reference is read.**
///
/// Left to the writer it is discovered after the last locus has been called — a whole cohort's
/// work — and leaves the in-flight `<output>.tmp` beside the directory the person named.
#[test]
fn an_output_that_names_a_directory_is_refused_before_anything_is_read() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let args = a_run_writing_to(directory.path().to_path_buf());

    let refused = calling_run::refuse_an_output_that_cannot_be_written(&args.output)
        .expect_err("a directory is not somewhere to write a VCF");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(rendered.contains("is a directory"), "and got: {rendered}",);
}

/// **An `--output` in a directory that does not exist is refused before the reference is read**,
/// which is minutes of reading and opening a person does not have to wait through for a typo.
#[test]
fn an_output_in_a_missing_directory_is_refused_before_anything_is_read() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let args = a_run_writing_to(directory.path().join("no-such-directory").join("calls.vcf"));

    let refused = calling_run::refuse_an_output_that_cannot_be_written(&args.output)
        .expect_err("there is no directory to write into");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("no-such-directory"),
        "the message names the directory that is missing, and got: {rendered}",
    );
}

/// **An output that can be written is admitted**, including a bare file name in the working
/// directory — whose parent is the empty path and must not be read as a missing directory.
#[test]
fn an_output_that_can_be_written_is_admitted() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    assert!(
        calling_run::refuse_an_output_that_cannot_be_written(
            &a_run_writing_to(directory.path().join("calls.vcf.gz")).output
        )
        .is_ok()
    );
    assert!(
        calling_run::refuse_an_output_that_cannot_be_written(
            &a_run_writing_to(PathBuf::from("calls.vcf")).output
        )
        .is_ok(),
        "a bare file name is the working directory, not a missing one",
    );
}

/// **A VCF already there is refused without `--force`, before anything is read** — the reference
/// here does not exist, so a run that got as far as reading it would fail differently — and the
/// file is left as it was.
#[test]
fn an_existing_vcf_is_refused_unless_the_run_is_forced() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let output = directory.path().join("calls.vcf");
    std::fs::write(&output, "an earlier run's calls\n").expect("the earlier output is written");

    let refused = run_call_from_alignments(&a_run_writing_to(output.clone()))
        .expect_err("an existing VCF is refused");
    assert!(
        matches!(
            refused,
            CallFromAlignmentsCliError::OutputAlreadyThere { .. }
        ),
        "refused for the VCF, and got: {refused:?}",
    );
    assert_eq!(
        std::fs::read_to_string(&output).expect("the earlier output is still there"),
        "an earlier run's calls\n",
    );

    let unforced = a_run_writing_to(output);
    let forced = CallFromAlignmentsArgs {
        calling: crate::cli::calling_run::CallingFlags {
            force: true,
            log: Some(directory.path().join("forced.log")),
            tmp_dir: None,
            keep_tmp_on_error: false,
            ..unforced.calling
        },
        ..unforced
    };
    let past_the_check = run_call_from_alignments(&forced).expect_err("there is no reference");
    assert!(
        !matches!(
            past_the_check,
            CallFromAlignmentsCliError::OutputAlreadyThere { .. }
        ),
        "with --force the run goes on to read the reference",
    );
}

/// A run's arguments with everything but the output fixed, so the output checks read as one
/// question.
fn a_run_writing_to(output: PathBuf) -> CallFromAlignmentsArgs {
    CallFromAlignmentsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: PathBuf::from("ref.fa"),
        catalog: None,
        alignments: vec![PathBuf::from("one.cram")],
        output,
        regions: None,
        parameters: None,
        defaults: true,
        locus_builder_regions_len: None,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags::for_tests(),
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    }
}

/// **A run that got two things wrong is told about the catalog first.**
///
/// A missing catalog and a period range typed backwards are both refusals of the same call, and
/// which one a person is shown is a choice the code makes silently: the catalog is checked before
/// the flags are converted. It is the right way round because the two are not comparable — a
/// period range is a typo in the command in front of them, and a missing catalog means the file
/// this run needs has not been built yet, or was built somewhere else. Being told the typo first
/// costs a second run to learn the real problem.
///
/// **Nothing else in the tree sets both**, so without this test the order is free to swap: the
/// period-range test below calls the conversion directly, and the missing-catalog test above
/// types a range that is fine.
#[test]
fn a_run_with_no_catalog_and_a_backwards_period_range_is_told_about_the_catalog() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let reference = directory.path().join("ref.fa");
    let mut argv = a_defaults_run();
    argv.extend(["--min-period", "5", "--max-period", "3"]);
    let mut args = args_of(&argv);
    args.reference = reference.clone();
    args.catalog = None;

    let refused = segments_over(
        &super::ground_request(&args),
        &GenomeRegions::whole_contigs(&[]),
        &ReferenceInfo {
            md5: None,
            contigs: Vec::new(),
            fasta_path: Some(reference),
        },
    )
    .expect_err("neither the catalog nor the period range is usable");

    assert!(
        matches!(refused, GroundError::MissingCatalog { .. }),
        "the catalog is checked before the flags are converted, and got {refused:?}",
    );
}

/// **A run with no catalog is told which file is missing and the command that builds it**, and
/// is refused before a single alignment file is opened.
///
/// The catalog is what says where the repeat tracts are; without it a run has no way to route
/// its ground, and a message naming only *not found* would leave an operator to work out that
/// `repeat-catalog` is what makes one.
#[test]
fn a_run_with_no_catalog_is_told_which_file_is_missing_and_how_to_build_it() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let reference = directory.path().join("ref.fa");
    let args = CallFromAlignmentsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: reference.clone(),
        catalog: None,
        alignments: vec![directory.path().join("one.cram")],
        output: directory.path().join("calls.vcf"),
        regions: None,
        parameters: None,
        defaults: true,
        locus_builder_regions_len: None,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags::for_tests(),
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    };

    let refused = segments_over(
        &super::ground_request(&args),
        &GenomeRegions::whole_contigs(&[]),
        &ReferenceInfo {
            md5: None,
            contigs: Vec::new(),
            fasta_path: Some(reference),
        },
    )
    .expect_err("there is no catalog beside this reference");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("ref.fa.repeats.parquet"),
        "the message names the file that is missing, and got: {rendered}",
    );
    assert!(
        rendered.contains("repeat-catalog"),
        "and the command that builds it, and got: {rendered}",
    );
}

// ---------------------------------------------------------------------
// The parameters the run wrote beside its VCF (spec §7)
// ---------------------------------------------------------------------

/// **A symlink pointing at the file the run would write is that file**, and following it would
/// have destroyed the target through the link — the same loss, one indirection away.
#[cfg(unix)]
/// Two fixture alignment files, and the run's read-group table over them.
///
/// **A real table rather than a fabricated one**, because every axis of a parameters file is
/// keyed on it — one row a read group, one a sample, in the order this table fixes — and a
/// hand-built one would not exercise the joins `ParametersFile::of_run` holds in release.
fn a_cohorts_read_groups() -> (tempfile::TempDir, tempfile::TempDir, ReadGroups) {
    use crate::read::input::test_fixtures::{
        header, indexed_named_bam, matching_contigs, read_group_for,
    };

    let with_sample = |sample: &str, file: &str| {
        indexed_named_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[(&read_group_for(sample), Some(sample))],
            ),
            &[],
            file,
        )
    };
    let (zeta_dir, zeta) = with_sample("zeta", "zeta.bam");
    let (alpha_dir, alpha) = with_sample("alpha", "alpha.bam");
    let read_groups = build_read_groups(&[zeta, alpha]).expect("the fixtures declare read groups");
    (zeta_dir, alpha_dir, read_groups)
}

/// **A run is reproducible from its own output** — spec §7's first purpose, as an assertion.
///
/// The parameters a defaults run records in its log read back into the same numbers that run
/// scored with: the same ploidy, the same count of libraries and plants, and the same
/// coefficient for each of them. It is bound to this run at its own door on the way back in —
/// a file naming another reference or another cohort's read groups is refused there — so what
/// this shows is that a run's own file passes its own bindings and projects to its own numbers.
#[test]
fn what_a_defaults_run_writes_reads_back_into_the_numbers_it_scored_with() {
    let (_zeta_dir, _alpha_dir, read_groups) = a_cohorts_read_groups();
    let ploidy = Ploidy::try_new(2).expect("a diploid");
    let reference = ReferenceDigest([7; 16]);
    // **The two plants are given different coefficients, and that is what makes the round trip
    // mean something.** With both at the default the per-sample axis compares equal under any
    // permutation, so a writer or reader that reversed it would pass — measured, as a surviving
    // mutation. `sampleA` selfs and `sampleB` outcrosses, so the two rows are distinguishable
    // and their order is checked rather than assumed.
    let inbreeding = DeclaredInbreeding::nothing_said().and_this_sample(
        "zeta",
        InbreedingF::try_new(0.9).expect("a coefficient in [0, 1)"),
    );
    let scored_with = RunParameters::of_defaults(&read_groups, ploidy, &inbreeding);
    assert_ne!(
        scored_with.inbreeding_coefficient_by_sample()[0],
        scored_with.inbreeding_coefficient_by_sample()[1],
        "a fixture whose two samples score alike could not tell the axis's order",
    );

    let file = ParametersFile::of_run(
        &scored_with,
        &read_groups,
        &ReadsBehindEachCalibration::nothing_was_fitted(read_groups.len()),
        &inbreeding.of_each_sample(&read_groups),
        &reference,
        CensusIdentity::of_a_run_with_no_census(),
        &StrRepeatCriteria::default(),
    );
    // The text a run records in its log, and that a person copies out of it.
    let text = file.to_toml();
    let read_back = ParametersFile::from_toml(&text)
        .expect("what a run wrote is what its reader reads")
        .to_run_parameters_for(&reference, &read_groups, None)
        .expect("and it binds to the run that wrote it")
        .from_file
        .parameters;

    assert_eq!(read_back.ploidy(), scored_with.ploidy());
    assert_eq!(read_back.read_group_count(), scored_with.read_group_count(),);
    assert_eq!(
        read_back.inbreeding_coefficient_by_sample(),
        scored_with.inbreeding_coefficient_by_sample(),
        "one coefficient a plant, in the run's own sample order — and the two differ, so this \
         compares the order and not only the multiset",
    );
    assert_eq!(
        read_back
            .calibration_by_read_group()
            .iter()
            .map(|calibration| (calibration.scale, calibration.provenance))
            .collect::<Vec<_>>(),
        scored_with
            .calibration_by_read_group()
            .iter()
            .map(|calibration| (calibration.scale, calibration.provenance))
            .collect::<Vec<_>>(),
        "one multiplier a library",
    );
}

/// **A defaults run's file says it fitted nothing**, which is the whole of why spec §7 makes
/// writing unconditional: a run that guessed its numbers is auditable in the same form as one
/// that measured them, and the file's own count is what tells a reader which they are holding.
#[test]
fn a_defaults_runs_file_says_it_fitted_nothing() {
    let (_zeta_dir, _alpha_dir, read_groups) = a_cohorts_read_groups();
    let inbreeding = DeclaredInbreeding::nothing_said();
    let scored_with = RunParameters::of_defaults(
        &read_groups,
        Ploidy::try_new(2).expect("a diploid"),
        &inbreeding,
    );

    let file = ParametersFile::of_run(
        &scored_with,
        &read_groups,
        &ReadsBehindEachCalibration::nothing_was_fitted(read_groups.len()),
        &inbreeding.of_each_sample(&read_groups),
        &ReferenceDigest([7; 16]),
        CensusIdentity::of_a_run_with_no_census(),
        &StrRepeatCriteria::default(),
    );

    let fitted = file.what_the_run_fitted();
    assert!(fitted.nothing_was_fitted());
    assert_eq!(
        fitted.fitted().len(),
        0,
        "none of the {} groups rests on this cohort's reads",
        fitted.groups(),
    );
    assert!(
        fitted.groups() > 0,
        "a denominator of zero would make the count above say nothing",
    );
}

// ---------------------------------------------------------------------
// The whole command, driven
// ---------------------------------------------------------------------

/// **A reference, its catalog, and two samples' alignment files** — everything
/// [`run_call_from_alignments`] needs, built on disk.
///
/// **The shared one** ([`crate::cli::test_fixtures`]), which is also what
/// `generate-psps` and `call-from-psps` are driven over — so the three commands are exercised
/// on one cohort and a fixture change reaches all of them. It was two cohorts until F1: this
/// one gave both samples no reads at all, so the only test that drove the whole command drove
/// it over a cohort with nothing in it.
///
/// **The reference is a hundred `A`s on `chr1` and two hundred on `chr2`**, which is what the
/// alignment fixtures declare in their `@SQ`. Every base of it is one mononucleotide run, so
/// the catalog routes the whole genome to the repeat-tract generator and the run writes no VCF
/// record — what these tests exercise is the command's wiring, the files it writes and what
/// they say about each other, and a run that wrote no record still writes a header, a
/// parameters file and a summary.
fn a_cohort_on_disk() -> (
    tempfile::TempDir,
    tempfile::TempDir,
    tempfile::TempDir,
    CallFromAlignmentsArgs,
) {
    let cohort = crate::cli::test_fixtures::a_cohort_on_disk();
    let args = CallFromAlignmentsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference,
        catalog: Some(cohort.catalog),
        alignments: cohort.alignments,
        output: cohort.directory.path().join("calls.vcf"),
        regions: None,
        parameters: None,
        defaults: true,
        locus_builder_regions_len: None,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags::for_tests(),
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    };
    (cohort.directory, cohort.zeta, cohort.alpha, args)
}

/// **What the command writes: a VCF, and a log holding the parameters it scored with** — and no
/// parameters file beside the VCF (`doc/devel/ng/spec/command_line.md` §7).
///
/// **This drives `run_call_from_alignments` itself**, and the review that asked for it measured
/// what its absence cost: nine of fourteen mutations aimed at this step survived while every
/// other test called the helpers directly. Among them were two that hand `ParametersFile::of_run`
/// an axis of the wrong length, which panics at startup on any real run and on nothing else here.
#[test]
fn the_command_writes_a_vcf_and_logs_the_parameters_it_scored_with() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_call_from_alignments(&args).expect("the cohort runs");

    assert!(args.output.is_file(), "the VCF is at {:?}", args.output);
    let directory = args.output.parent().expect("the VCF's directory");
    assert!(
        !directory.join("calls.parameters.toml").exists(),
        "no parameters file is written beside the VCF any more",
    );

    let vcf = std::fs::read_to_string(&args.output).expect("the VCF reads");
    let header: Vec<&str> = vcf
        .lines()
        .take_while(|line| line.starts_with("##"))
        .collect();
    assert!(
        header.contains(&"##pvcLog=pvc_calls.log") && header.contains(&"##pvcParameters=defaults"),
        "the header names the run's log and where its numbers came from, and got:\n{}",
        header.join("\n"),
    );

    let parameters = crate::cli::calling_run::parameters_the_run_logged(&args.output, None);
    let text = std::fs::read_to_string(&parameters).expect("the logged parameters read");
    let file = ParametersFile::from_toml(&text).expect("what the run logged, its reader reads");
    assert_eq!(
        file.fitted_from.samples,
        vec!["zeta".to_string(), "alpha".to_string()],
        "the run's own samples, in the order its alignment files were named",
    );
    assert_eq!(
        file.fitted_from.read_groups.len(),
        2,
        "one row a library, which is what `of_run` joins every other axis against",
    );
    assert_eq!(file.inbreeding.by_sample.len(), 2);
    assert!(
        file.what_the_run_fitted().nothing_was_fitted(),
        "a `--defaults` run fitted nothing, and the block says so",
    );
}

/// **The parameters block of a run's log, passed back with `--parameters`, calls the same VCF** —
/// the one use the dropped `calls.parameters.toml` had, kept (`command_line.md` §7.3). The second
/// run's header names its file and that file's MD5 where the first said `defaults`, and nothing
/// else moves.
#[test]
fn a_runs_logged_parameters_passed_back_call_the_same_vcf() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_call_from_alignments(&args).expect("the defaults run");
    let first = std::fs::read_to_string(&args.output).expect("the first VCF reads");
    let parameters = crate::cli::calling_run::parameters_the_run_logged(&args.output, None);

    let again = CallFromAlignmentsArgs {
        parameters: Some(parameters.clone()),
        defaults: false,
        calling: crate::cli::calling_run::CallingFlags {
            force: true,
            ..args.calling.clone()
        },
        ..args.clone()
    };
    run_call_from_alignments(&again).expect("the run under its own logged parameters");
    let second = std::fs::read_to_string(&again.output).expect("the second VCF reads");

    let comparable = |vcf: &str| -> Vec<String> {
        vcf.lines()
            .filter(|line| {
                !line.starts_with("##commandline") && !line.starts_with("##pvcParameters")
            })
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(comparable(&first), comparable(&second));
    let source = second
        .lines()
        .find(|line| line.starts_with("##pvcParameters="))
        .expect("the second header says where its numbers came from");
    let name = parameters.file_name().expect("a name").to_string_lossy();
    assert!(
        source.starts_with(&format!("##pvcParameters={name} (md5 ")),
        "the file, by name and digest, and got: {source}",
    );
}

/// **What a person sees when the command finishes**, printed once so a reviewer of this step
/// reads the artefact rather than the code that builds it.
///
/// Ignored, because its value is the eye and not the assertion — the report's own tests
/// (`run::report`) are what pin the lines. Run it deliberately:
///
/// ```text
/// cargo test --lib call_from_alignments -- --ignored --nocapture the_report_a_person_sees
/// ```
#[test]
#[ignore = "prints the run report for a person to read; the assertions are in run::report"]
fn the_report_a_person_sees() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_call_from_alignments(&args).expect("the cohort runs");
}

// ---------------------------------------------------------------------
// What this run counts as a repeat
// ---------------------------------------------------------------------

/// **The defaults are ng's calling floors, not the catalog's storage floors.**
///
/// This is the whole of the routing change. The run asked the catalog with
/// `StrRepeatCriteria::default()`, which *is* what the file was built at, so every row the
/// file held became an STR locus of the run — on the human benchmark about seven times more
/// reference than ng's own floors would route. Parsed through clap rather than read off the
/// struct, so a `default_value` that drifted from the library constant fails here.
#[test]
fn the_default_routing_is_the_calling_floors_and_not_the_catalogs() {
    let asked = routing_criteria(&super::ground_request(&args_of(&a_defaults_run())).routing)
        .expect("the defaults make a range");

    assert_eq!(
        asked,
        StrRepeatCriteria::from(&TypedRegionConfig::default()),
        "the run's default policy is step 3's own, converted for a reader",
    );
    assert_ne!(
        asked,
        StrRepeatCriteria::default(),
        "and it is not the catalog's, which is what the run used to ask with",
    );

    // Stated as the gap itself: at every period the run now needs strictly more copies than
    // the file was written down at, which is the room the file exists to leave.
    let catalog = StrRepeatCriteria::default();
    for period in 1..=6 {
        assert!(
            asked.classification.min_copies.for_period(period)
                > catalog.classification.min_copies.for_period(period),
            "period {period}: the run asks for {} copies, the catalog holds from {}",
            asked.classification.min_copies.for_period(period),
            catalog.classification.min_copies.for_period(period),
        );
    }
    assert!(
        asked.max_str_len_bp.get() < catalog.max_str_len_bp.get(),
        "and the satellite cap is the calling one, {} bp against the file's {}",
        asked.max_str_len_bp.get(),
        catalog.max_str_len_bp.get(),
    );
}

/// **Every one of the five flags reaches the criteria the catalog is asked with.**
///
/// A flag that parsed and then went nowhere would route the whole genome on the defaults with
/// nothing crashing and every number in the report plausible, which is why each is moved to a
/// value nothing else in the run could produce and each is read back by itself.
#[test]
fn every_routing_flag_reaches_the_criteria_the_catalog_is_asked_with() {
    let mut argv = a_defaults_run();
    argv.extend([
        "--min-copies",
        "9,7,7,7,6,5",
        "--min-period",
        "2",
        "--max-period",
        "4",
        "--max-str-len",
        "60",
        "--min-purity",
        "0.95",
    ]);
    let asked = routing_criteria(&super::ground_request(&args_of(&argv)).routing)
        .expect("2..=4 is a range");

    let floors: Vec<u32> = (1..=6)
        .map(|period| asked.classification.min_copies.for_period(period))
        .collect();
    assert_eq!(floors, vec![9, 7, 7, 7, 6, 5]);
    assert_eq!(asked.classification.periods.min(), 2);
    assert_eq!(asked.classification.periods.max(), 4);
    assert_eq!(asked.max_str_len_bp.get(), 60);
    assert!((asked.classification.min_purity - 0.95).abs() < 1e-6);

    assert_eq!(
        asked.min_flank_bp.get(),
        StrRepeatCriteria::default().min_flank_bp.get(),
        "the flank floor is not a flag: the rows below the file's were never written",
    );
}

/// **A period range the wrong way round is a message, not a panic.** Clap bounds each end to
/// 1..=6 on its own, so this is the one way left to type a range that is not one.
#[test]
fn a_period_range_the_wrong_way_round_is_refused_before_the_catalog_is_opened() {
    let mut argv = a_defaults_run();
    argv.extend(["--min-period", "5", "--max-period", "3"]);

    let refused = routing_criteria(&super::ground_request(&args_of(&argv)).routing)
        .expect_err("5..=3 is not a range");
    assert!(
        matches!(refused, GroundError::PeriodRange { .. }),
        "got {refused:?}",
    );
}

/// A one-contig reference holding two homopolymers and nothing else a repeat scanner can
/// find, with the catalog a `repeat-catalog` run would have written beside it.
///
/// **The two tracts straddle the gap the catalog exists to leave.** The file is built at 5
/// copies for period 1 and ng calls from 8, so a run of **6** `A`s is in the file and below
/// the calling floor, and a run of **10** is above both. Everything between them and around
/// them is `CGTGCTG` repeated — period 7, outside the 1..=6 the scanner looks for, and
/// carrying no `A` at all, so neither tract can grow into its surroundings.
///
/// Positions, 1-based: filler 1–40, the six-base run 41–46, filler 47–86, the ten-base run
/// 87–96, filler 97–136. Forty bases of filler each side is more than the 15 bp of flank the
/// file requires and more than the 15 bp within which two tracts would be bundled together
/// instead of being loci.
fn the_fixture_references_bases() -> Vec<u8> {
    let filler: Vec<u8> = b"CGTGCTG".iter().copied().cycle().take(40).collect();
    let mut bases = Vec::new();
    bases.extend_from_slice(&filler);
    bases.extend(std::iter::repeat_n(b'A', 6));
    bases.extend_from_slice(&filler);
    bases.extend(std::iter::repeat_n(b'A', 10));
    bases.extend_from_slice(&filler);
    assert_eq!(bases.len(), 136, "the fixture's own geometry");
    bases
}

fn a_reference_with_a_tract_on_each_side_of_the_calling_floor()
-> (tempfile::TempDir, CallFromAlignmentsArgs, ReferenceInfo) {
    use crate::reference_info::{ReferenceSource, read_reference_info_observing};
    use crate::repeat_catalog::RepeatCatalogBuilder;
    use crate::tandem_repeat::ScanParams;
    use std::io::Write;

    let bases = the_fixture_references_bases();
    let directory = tempfile::tempdir().expect("a temporary directory");
    let fasta = directory.path().join("ref.fa");
    let header = ">chr1\n";
    std::fs::write(
        &fasta,
        format!("{header}{}\n", String::from_utf8_lossy(&bases)),
    )
    .expect("the reference writes");
    let mut fai = std::fs::File::create(directory.path().join("ref.fa.fai")).expect("an index");
    writeln!(
        fai,
        "chr1\t{}\t{}\t{}\t{}",
        bases.len(),
        header.len(),
        bases.len(),
        bases.len() + 1
    )
    .expect("the index writes");

    // What `repeat-catalog` would have written: the file's own storage floors, which sit
    // below every floor a caller routes on.
    let catalog_path = directory.path().join("ref.fa.repeats.parquet");
    let mut builder = RepeatCatalogBuilder::create(
        &catalog_path,
        StrRepeatCriteria::default(),
        ScanParams::default(),
    )
    .expect("a catalog to build into");
    let reference = read_reference_info_observing(
        ReferenceSource::Fasta {
            fasta: fasta.clone(),
            fai: None,
        },
        &mut builder,
    )
    .expect("the reference reads");
    builder.finish(&reference).expect("the catalog is written");

    let mut args = args_of(&a_defaults_run());
    args.reference = fasta;
    args.catalog = Some(catalog_path);
    (directory, args, reference)
}

/// **A repeat the catalog holds and this run's floors turn down becomes ordinary sequence, not
/// a hole** (`run_ssr_observations.md` §2.2) — and that is the whole of what the routing change
/// buys.
///
/// One switch, two settings, the same reference and the same catalog file. At the **catalog's**
/// floors — what every run asked with until now — both homopolymers are repeat tracts, and on
/// the human benchmark every truth variant on such ground was missed, because nothing calls a
/// tract yet. At **ng's calling floors**, the six-base run is generic ground and goes to the
/// SNP/indel caller, which finds variants there at 0.98 recall; the ten-base run is a tract
/// under either setting, so this is a test of the floor and not of the plumbing.
#[test]
fn a_tract_below_the_calling_floor_becomes_generic_ground_and_one_above_it_stays_a_tract() {
    let (_directory, calling_floors, reference) =
        a_reference_with_a_tract_on_each_side_of_the_calling_floor();

    // The same run asking with the file's own floors — which is what `StrRepeatCriteria::
    // default()` is, and what this command passed before it had flags.
    let mut catalog_floors = calling_floors.clone();
    catalog_floors.min_copies =
        crate::cli::parsers::parse_min_copies("5,5,4,4,4,3").expect("the catalog's own table");
    catalog_floors.max_str_len = StrRepeatCriteria::default().max_str_len_bp.get();

    let bounds = vec![ContigBounds {
        name: "chr1",
        length: 136,
    }];
    let analysed = GenomeRegions::whole_contigs(&bounds);
    let kind_covering = |args: &CallFromAlignmentsArgs, position: u64| {
        let segmentation = segments_over(&super::ground_request(args), &analysed, &reference)
            .expect("the catalog answers");
        segmentation
            .segments()
            .iter()
            .find(|segment| {
                segment.region.start.get() <= position && position <= segment.region.end.get()
            })
            .map(|segment| segment.kind.clone())
            .expect("the segments partition the contig, so every base is in one")
    };

    // The fixture is the claim's other half: if the six-base run were not a tract at the
    // file's floors there would be nothing for the calling floors to turn down, and the
    // assertion below would pass over a reference with no repeat in it at all.
    assert!(
        matches!(
            kind_covering(&catalog_floors, 43),
            RegionKind::SsrSegment(_)
        ),
        "the six-base run is in the catalog, which is what makes it a candidate",
    );
    assert!(
        matches!(
            kind_covering(&catalog_floors, 90),
            RegionKind::SsrSegment(_)
        ),
        "and so is the ten-base run",
    );

    assert_eq!(
        kind_covering(&calling_floors, 43),
        RegionKind::Generic,
        "six copies is below ng's period-1 floor of eight, so its bases go to the SNP/indel \
         caller rather than becoming ground nobody speaks for",
    );
    assert!(
        matches!(
            kind_covering(&calling_floors, 90),
            RegionKind::SsrSegment(_)
        ),
        "ten copies clears the floor under either setting — the fixture moves one tract, not \
         both",
    );
}

/// **The parameters a run logs say what that run counted as a repeat**
/// (`parameters_file.md` §3.9), and it says what this run typed rather than what the binary
/// defaults to.
///
/// Two runs over the same reference and the same catalog with different floors here analyse
/// different ground, and nothing else in the file would show it. The flags are moved away from
/// every default before the run, so a writer that recorded `StrRepeatCriteria::default()`, or
/// the calling defaults, or the catalog's own header, fails.
#[test]
fn the_written_parameters_file_records_what_this_run_counted_as_a_repeat() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    args.min_copies = crate::cli::parsers::parse_min_copies("9,7,7,7,6,5").expect("six floors");
    args.min_period = 2;
    args.max_period = 5;
    args.max_str_len = 64;
    args.min_purity = 0.95;

    run_call_from_alignments(&args).expect("the cohort runs");

    let written = std::fs::read_to_string(crate::cli::calling_run::parameters_the_run_logged(
        &args.output,
        args.calling.log.as_deref(),
    ))
    .expect("it was written");
    let file = ParametersFile::from_toml(&written).expect("what this run wrote, it can read");
    let routing = file
        .repeat_routing
        .expect("every run this build makes records what it routed with");

    assert_eq!(routing.min_copies, [9, 7, 7, 7, 6, 5]);
    assert_eq!(routing.min_period, 2);
    assert_eq!(routing.max_period, 5);
    assert_eq!(routing.max_str_len, 64);
    assert!((routing.min_purity - 0.95).abs() < 1e-6);
    assert_eq!(
        routing.min_flank_bp,
        StrRepeatCriteria::default().min_flank_bp.get(),
        "not a flag, and pinned at the floor the catalog was built at",
    );

    assert!(
        written.contains("[repeat_routing]"),
        "and it is a section a person can find and edit, not only a field serde knows",
    );
}

// ---------------------------------------------------------------------
// Routing parity, and the no-regression pin
// ---------------------------------------------------------------------

/// **The run's ground partition is what the dump prints for the same reference at the same
/// floors** — spec §10's standing oracle, kept here as a fixture test.
///
/// `examples/ng_typed_region_dump.rs` is what a person runs to ask *which known variants fall
/// on ground the caller sends down the repeat path*, and every number quoted from it is a claim
/// about a run. That only holds while the two ask the catalog the same question. They resolve
/// their ground separately — the tool from a BED or from whole contigs, the run through
/// `analysed_regions` — and they build their criteria separately, so either could drift with
/// nothing failing.
#[test]
fn the_runs_ground_partition_is_the_dumps_at_the_same_floors() {
    let (_directory, args, reference) =
        a_reference_with_a_tract_on_each_side_of_the_calling_floor();
    let bounds = vec![ContigBounds {
        name: "chr1",
        length: 136,
    }];
    let analysed = GenomeRegions::whole_contigs(&bounds);

    for floors in [
        StrRepeatCriteria::from(&TypedRegionConfig::default()),
        StrRepeatCriteria::default(),
    ] {
        let mut asking_with = args.clone();
        asking_with.min_copies = the_min_copies_of(&floors);
        asking_with.min_period = floors.classification.periods.min();
        asking_with.max_period = floors.classification.periods.max();
        asking_with.max_str_len = floors.max_str_len_bp.get();
        asking_with.min_purity = floors.classification.min_purity;

        // The dump's own two lines, verbatim: open the catalog beside the reference, and walk
        // it at these criteria over the analysed ground.
        let catalog = RepeatCatalog::open_beside_reference(&args.reference, &reference)
            .expect("the catalog opens");
        let ground: Vec<_> = analysed.iter().collect();
        let dumped: Vec<TypedRegion> = catalog
            .genome_segments(&floors, ReadScope::Regions(&ground))
            .expect("the dump walks")
            .collect::<Result<_, _>>()
            .expect("every region reads");

        let run = segments_over(&super::ground_request(&asking_with), &analysed, &reference)
            .expect("the run walks");
        assert_eq!(
            run.segments().iter().collect::<Vec<_>>(),
            dumped,
            "the run and the dump disagree about the ground at {:?}",
            floors.classification.min_copies,
        );

        // **And the partition is exact**, which the dump cannot say because it prints whatever
        // it is handed. Every base of the contig is in exactly one region, in order.
        let mut next = 1;
        for region in run.segments().iter() {
            assert_eq!(
                region.region.start.get(),
                next,
                "a gap or an overlap before {region:?}",
            );
            next = region.region.end.get() + 1;
        }
        assert_eq!(next, 137, "the partition stops short of the contig's end");
    }
}

/// The six floors of `criteria`, in the shape the flag parses to.
fn the_min_copies_of(criteria: &StrRepeatCriteria) -> MinCopies {
    let floors: Vec<String> = (1..=6)
        .map(|period| {
            criteria
                .classification
                .min_copies
                .for_period(period)
                .to_string()
        })
        .collect();
    crate::cli::parsers::parse_min_copies(&floors.join(",")).expect("six floors")
}

/// **Where the routing did not move, nothing about the run moved either** — spec §10's
/// no-regression claim, and the other half of the change B1 made.
///
/// The reference holds a six-base run of `A` that is a repeat tract under the catalog's floors
/// and ordinary sequence under ng's. **Every read here sits on the filler between the
/// homopolymers**, which is ordinary sequence under both — so the two runs analyse the same
/// ground *where there is any evidence*, and the VCF must be identical byte for byte. A run
/// whose reads covered the six-base run would legitimately differ, which is why they do not.
///
/// This is what makes B1 a change of *which* ground is generic rather than a change of what
/// happens on it — and a defect that made the criteria leak into the calling arithmetic, rather
/// than into the routing alone, is what it would catch.
#[test]
fn where_the_routing_did_not_move_the_vcf_is_byte_identical() {
    let (directory, mut args, _reference) =
        a_reference_with_a_tract_on_each_side_of_the_calling_floor();

    // One sample, reads over the filler at 5–34 and 101–130 only — never over either
    // homopolymer, whose routing is the thing that moves between the two runs. Thirty bases
    // because that is the shortest read the filters keep, and each is the reference with its
    // fifteenth base flipped, so there is one variant to call rather than thirty.
    let bases = the_fixture_references_bases();
    let header = crate::read::input::test_fixtures::header(
        Some("coordinate"),
        &[("chr1", 136, None)],
        &[(
            &crate::read::input::test_fixtures::read_group_for("one"),
            Some("one"),
        )],
    );
    let mut reads = Vec::new();
    for start in [5usize, 101] {
        for copy in 0..4 {
            let mut observed = bases[start - 1..start + 29].to_vec();
            observed[14] = if observed[14] == b'G' { b'T' } else { b'G' };
            reads.push(a_read_showing(
                &format!("r{start}-{copy}"),
                start,
                &observed,
            ));
        }
    }
    let (_bam_dir, bam) =
        crate::read::input::test_fixtures::indexed_named_bam(&header, &reads, "one.bam");
    args.alignments = vec![bam];

    // **The same file name in two directories**, because the VCF header names the parameters
    // file beside it — two runs writing `calling.vcf` and `catalog.vcf` would differ on that
    // line and on nothing else, which is a difference in what the test asked for rather than in
    // what it is testing.
    let vcf_of = |args: &CallFromAlignmentsArgs, into: &str| {
        let mut args = args.clone();
        let directory = directory.path().join(into);
        std::fs::create_dir(&directory).expect("a directory to write into");
        args.output = directory.join("calls.vcf");
        run_call_from_alignments(&args).expect("the cohort runs");
        (
            std::fs::read(&args.output).expect("the VCF was written"),
            args,
        )
    };

    let (calling, at_the_calling_floors) = vcf_of(&args, "calling");

    let mut asking_the_catalogs_floors = args.clone();
    asking_the_catalogs_floors.min_copies = the_min_copies_of(&StrRepeatCriteria::default());
    asking_the_catalogs_floors.max_str_len = StrRepeatCriteria::default().max_str_len_bp.get();
    let (catalog, at_the_catalogs_floors) = vcf_of(&asking_the_catalogs_floors, "catalog");

    // The fixture's own half: the two runs really did route differently, or this compares two
    // identical runs and could not fail.
    let partition_at = |args: &CallFromAlignmentsArgs| {
        let bounds = vec![ContigBounds {
            name: "chr1",
            length: 136,
        }];
        segments_over(
            &super::ground_request(args),
            &GenomeRegions::whole_contigs(&bounds),
            &_reference,
        )
        .expect("the run walks")
        .segments()
        .iter()
        .filter(|region| matches!(region.kind, RegionKind::SsrSegment(_)))
        .count()
    };
    assert_eq!(
        partition_at(&at_the_calling_floors),
        1,
        "only the ten-base run clears ng's period-1 floor of eight",
    );
    assert_eq!(
        partition_at(&at_the_catalogs_floors),
        2,
        "both clear the catalog's floor of five, which is the difference under test",
    );

    // And there is something to compare: a header-only pair of files would be equal whatever
    // the caller did with the reads.
    let records = |vcf: &[u8]| {
        String::from_utf8_lossy(vcf)
            .lines()
            .filter(|line| !line.starts_with('#'))
            .count()
    };
    assert!(
        records(&calling) > 0,
        "the fixture's reads produced no record, so this compares two headers",
    );

    assert_eq!(
        String::from_utf8_lossy(&calling),
        String::from_utf8_lossy(&catalog),
        "the routing moved and the calls did not",
    );
}

/// One 12-base read starting at 1-based `start`, showing `observed`.
///
/// `read_named_with_length` writes a run of `A`, which on this fixture's reference is twelve
/// mismatches rather than one variant.
fn a_read_showing(name: &str, start: usize, observed: &[u8]) -> noodles_sam::alignment::RecordBuf {
    use noodles_sam::alignment::RecordBuf;
    use noodles_sam::alignment::record::cigar::Op;
    use noodles_sam::alignment::record::cigar::op::Kind;
    use noodles_sam::alignment::record::{Flags, MappingQuality};
    use noodles_sam::alignment::record_buf::{QualityScores, Sequence};

    RecordBuf::builder()
        .set_name(name.as_bytes())
        .set_reference_sequence_id(0usize)
        .set_flags(Flags::empty())
        .set_mapping_quality(MappingQuality::new(60).expect("mapq in range"))
        .set_alignment_start(noodles_core::Position::try_from(start).expect("a position"))
        .set_cigar([Op::new(Kind::Match, observed.len())].into_iter().collect())
        .set_sequence(Sequence::from(observed.to_vec()))
        .set_quality_scores(QualityScores::from(vec![30u8; observed.len()]))
        .build()
}

/// **A run that says nothing about the filter runs it, at spec §3.6's target.**
///
/// The default was `0` while the filter's scoring and writing passes did not exist. Every fixture
/// in this file sets the target explicitly, so nothing here would have noticed the constant going
/// back to `0.01` — or failing to. This reads it off the parsed command line, which is where an
/// operator's run gets it.
#[test]
fn a_run_that_says_nothing_about_the_filter_takes_the_specs_target() {
    let args = args_of(&a_defaults_run());

    assert!(
        (args.advanced.hidden_dup_fdr - 0.01).abs() < 1e-12,
        "the filter is on by default, at about one wrongly removed record in a hundred; got {}",
        args.advanced.hidden_dup_fdr
    );
    assert!(
        !args.advanced.hidden_dup_tag,
        "and it removes them rather than tagging them"
    );
}

/// **`--hidden-dup-window` defaults to windows of 50,000 bases, and `0` asks for the one
/// genome-wide rate.**
///
/// This pins the default, so a change is a deliberate edit and
/// not an accident.
#[test]
fn the_hidden_dup_window_defaults_to_fifty_thousand_bases() {
    let args = args_of(&a_defaults_run());
    assert_eq!(args.advanced.hidden_dup_window, 50_000);

    let mut genome_wide = a_defaults_run();
    genome_wide.extend(["--hidden-dup-window", "0"]);
    assert_eq!(args_of(&genome_wide).advanced.hidden_dup_window, 0);
}

/// **Direct mode refuses a target that is not a false-discovery rate, and this is what says so.**
///
/// psp mode had this test and direct mode did not, which meant the guard here could be deleted
/// entirely with every test in this crate still green — and a run asking for a nonsense target
/// would have gone ahead. Two modes, one rule, two tests.
///
/// **The refusal comes before anything is opened**, which the missing output file is what checks:
/// an error raised after the writer was created would leave a `.tmp` beside a failed run.
#[test]
fn a_paralog_target_that_is_not_a_fraction_is_refused_in_direct_mode_too() {
    let (_reference, _alignments, _directory, mut args) = a_cohort_on_disk();

    for asked in [7.0, 1.0, -0.5, -0.0, f64::INFINITY, f64::NAN] {
        args.advanced.hidden_dup_fdr = asked;
        let refused = run_call_from_alignments(&args).expect_err("not a false-discovery rate");
        assert!(
            matches!(
                refused,
                CallFromAlignmentsCliError::ParalogTargetIsNotAFraction { .. }
            ),
            "expected {asked} to be refused as not a fraction, got {refused:?}"
        );
        assert!(
            !args.output.exists(),
            "the run was refused after opening the output"
        );
    }
}

/// **`--call-satellites` is off unless given, and listed under *Advanced*** (`command_line.md`
/// §4.4.1): a default run leaves satellites uncalled, and the option is one a person reaches for
/// knowing what it gives up.
#[test]
fn call_satellites_is_off_unless_given_and_is_an_advanced_option() {
    use clap::CommandFactory;

    assert!(!args_of(&a_defaults_run()).call_satellites);
    let mut asked = a_defaults_run();
    asked.push("--call-satellites");
    assert!(args_of(&asked).call_satellites);

    let command = Cli::command();
    let heading = command
        .find_subcommand("call-from-alignments")
        .expect("the subcommand exists")
        .get_arguments()
        .find(|argument| argument.get_id() == "call_satellites")
        .expect("the option exists")
        .get_help_heading();
    assert_eq!(heading, Some("Advanced"));
}

/// **`--call-satellites` with `--generic-path-only` is refused before anything is read**, and the
/// refusal names the one to keep for each intent (`command_line.md` §4.4.1). The files named do not
/// exist, so a run that read anything first would fail on them instead.
#[test]
fn both_settings_for_repeat_ground_are_refused_before_anything_is_read() {
    let mut asked = a_defaults_run();
    asked.extend(["--call-satellites", "--generic-path-only"]);

    let refused =
        run_call_from_alignments(&args_of(&asked)).expect_err("the pair means nothing of its own");

    assert!(
        matches!(
            refused,
            CallFromAlignmentsCliError::Ground(GroundError::BothSettingsForRepeatGround)
        ),
        "{refused:?}"
    );
    assert!(
        refused.to_string().contains("keep --generic-path-only"),
        "{refused}"
    );
}

/// **`--generic-path-only` is refused with a catalog or any of the settings of what counts as a
/// repeat**, which it would ignore: it sorts no repeats. A setting left at its default is not
/// refused, so the option alone is accepted, and listed under *Advanced*.
#[test]
fn generic_path_only_refuses_a_catalog_and_the_repeat_settings() {
    use clap::CommandFactory;

    let mut alone = a_defaults_run();
    alone.push("--generic-path-only");
    assert!(args_of(&alone).generic_path_only);

    for (flag, value) in [
        ("--catalog", "ref.fa.repeats.parquet"),
        ("--min-copies", "8,6,6,6,5,4"),
        ("--min-period", "2"),
        ("--max-period", "4"),
        ("--max-str-len", "150"),
        ("--max-str-bundle-len", "150"),
        ("--min-purity", "0.9"),
    ] {
        let mut asked = alone.clone();
        asked.extend([flag, value]);
        let refused = refusal_of(&asked);
        assert_eq!(
            refused.kind(),
            clap::error::ErrorKind::ArgumentConflict,
            "{flag}: {refused}"
        );
    }

    let command = Cli::command();
    let heading = command
        .find_subcommand("call-from-alignments")
        .expect("the subcommand exists")
        .get_arguments()
        .find(|argument| argument.get_id() == "generic_path_only")
        .expect("the option exists")
        .get_help_heading();
    assert_eq!(heading, Some("Advanced"));
}

/// **Parameters fitted without duplicated segments are refused**: they describe each sample without the
/// segments it carries duplicated, and this command would call it there from all its reads.
#[test]
fn parameters_fitted_without_duplicated_segments_are_refused() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_call_from_alignments(&args).expect("the defaults run");
    let parameters = crate::cli::calling_run::parameters_the_run_logged(&args.output, None);
    let again = CallFromAlignmentsArgs {
        parameters: Some(parameters.clone()),
        defaults: false,
        calling: crate::cli::calling_run::CallingFlags {
            force: true,
            ..args.calling.clone()
        },
        ..args.clone()
    };
    run_call_from_alignments(&again).expect("parameters fitted without one");

    let text = std::fs::read_to_string(&parameters).expect("the parameters file");
    let mut file = ParametersFile::from_toml(&text).expect("a parameters file");
    file.autozygosity = Some(crate::calling::parameters_file::Autozygosity {
        segments_file: Some("0123456789abcdef".to_owned()),
        by_sample: Vec::new(),
    });
    std::fs::write(&parameters, file.to_toml()).expect("rewritten");
    let refused = run_call_from_alignments(&again).expect_err("fitted without the segments");
    assert!(
        matches!(
            refused,
            CallFromAlignmentsCliError::FittedWithoutDuplicatedSegments { .. }
        ),
        "{refused:?}"
    );
    let refused = refused.to_string();
    for part in ["pvc call-from-psps", "--no-duplicated-segments"] {
        assert!(refused.contains(part), "{refused}");
    }
}
