//! The calling stage's command surface over stored files: what a person may type, what is
//! refused before a block is decoded, and what the run says about a cohort it read rather than
//! walked.

use super::*;
use clap::Parser;

use crate::cli::command_line::{Cli, PopVarCallerCommand};
use crate::cli::generate_psps::{GeneratePspsArgs, psp_path_for, run_generate_psps};
use crate::cli::test_fixtures::{ACohortOnDisk, a_cohort_on_disk};
use crate::region_typing::segment_criteria::{
    DEFAULT_MAX_PERIOD, DEFAULT_MIN_PERIOD, DEFAULT_MIN_PURITY, MinCopies,
};
use crate::region_typing::{DEFAULT_MAX_STR_BUNDLE_LEN, DEFAULT_MAX_STR_LEN};

/// Parse an argument vector into this subcommand's arguments, refusing any other subcommand.
fn args_of(argv: &[&str]) -> CallFromPspsArgs {
    match Cli::parse_from(argv).cmd {
        PopVarCallerCommand::CallFromPsps(args) => args,
        other => panic!("expected call-from-psps, got {other:?}"),
    }
}

/// The shortest run a person can type.
fn a_defaults_run() -> Vec<&'static str> {
    vec![
        "pvc",
        "call-from-psps",
        "--reference",
        "ref.fa",
        "--psp",
        "zeta.psp",
        "--defaults",
        "--output",
        "calls.vcf",
    ]
}

#[test]
fn the_subcommand_is_spelled_call_from_psps() {
    let args = args_of(&a_defaults_run());
    assert_eq!(args.reference, PathBuf::from("ref.fa"));
    assert_eq!(args.psps, vec![PathBuf::from("zeta.psp")]);
    assert_eq!(args.output, PathBuf::from("calls.vcf"));
    assert!(
        Cli::try_parse_from(["pvc", SUBCOMMAND, "--help"])
            .expect_err("--help exits")
            .to_string()
            .contains(SUBCOMMAND),
        "the name this module records is the one clap answers to",
    );
}

/// **A run naming neither a parameters file nor the defaults is refused before it reads
/// anything, and told both answers**: `pvc estimate-parameters` for fitted numbers, or
/// `--defaults` for the built-in ones. The psp named does not exist, so a refusal for any later
/// reason would be a different error.
#[test]
fn a_run_that_names_neither_a_parameters_file_nor_the_defaults_is_refused() {
    let args = args_of(&[
        "pvc",
        "call-from-psps",
        "--reference",
        "ref.fa",
        "--psp",
        "zeta.psp",
        "--output",
        "calls.vcf",
    ]);
    let refused = run_call_from_psps(&args).expect_err("a run with no numbers is refused");
    assert!(
        matches!(refused, CallFromPspsCliError::NoParameterSource),
        "and got: {refused:?}"
    );
    let rendered = refused.to_string();
    for named in ["--parameters", "--defaults", "pvc estimate-parameters"] {
        assert!(rendered.contains(named), "{named} missing from: {rendered}");
    }
}

/// **`--regions` parses, and is optional**: a run without it calls the psps' whole ground.
#[test]
fn the_regions_flag_parses_and_is_optional() {
    assert_eq!(args_of(&a_defaults_run()).regions, None);

    let mut argv = a_defaults_run();
    argv.extend(["--regions", "chr5.bed"]);
    assert_eq!(args_of(&argv).regions, Some(PathBuf::from("chr5.bed")));
}

/// **The psp flag repeats and keeps the order it was given**, which is the order of the VCF's
/// sample columns.
#[test]
fn the_psp_flag_repeats_and_keeps_the_order_it_was_given() {
    let mut argv = vec![
        "pvc",
        "call-from-psps",
        "--reference",
        "ref.fa",
        "--defaults",
        "--output",
        "calls.vcf",
    ];
    for file in ["zeta.psp", "alpha.psp", "beta.psp"] {
        argv.extend(["--psp", file]);
    }

    assert_eq!(
        args_of(&argv).psps,
        vec![
            PathBuf::from("zeta.psp"),
            PathBuf::from("alpha.psp"),
            PathBuf::from("beta.psp"),
        ],
    );
}

/// **A directory contributes its psps in name order, and only its psps.**
///
/// Name order rather than the filesystem's, so two runs naming one directory open the same
/// cohort in the same order — the property §12.6's oracle is about, made true at the door
/// rather than relied on.
#[test]
fn a_directory_contributes_its_psps_in_name_order_and_nothing_else() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    for name in ["zeta.psp", "alpha.psp", "notes.txt", "alpha.psp.7.partial"] {
        std::fs::write(directory.path().join(name), b"x").expect("a file");
    }
    std::fs::create_dir(directory.path().join("inner.psp")).expect("a directory named like one");

    let mut args = args_of(&a_defaults_run());
    args.psps = vec![directory.path().to_path_buf()];

    let found = psps_named_by(&args).expect("the directory lists");

    assert_eq!(
        found,
        vec![
            directory.path().join("alpha.psp"),
            directory.path().join("zeta.psp"),
        ],
        "psps in name order; the text file, the half-written file and the directory are not \
         psps",
    );
}

/// **A file named directly is taken as typed**, whatever it is called — a psp that has been
/// renamed is still a psp, and the reader is what judges it.
#[test]
fn a_file_named_directly_is_taken_as_typed() {
    let mut args = args_of(&a_defaults_run());
    args.psps = vec![PathBuf::from("some/where/else.store")];

    assert_eq!(
        psps_named_by(&args).expect("a named file needs no listing"),
        vec![PathBuf::from("some/where/else.store")],
    );
}

/// **A directory with no psp in it is refused and told where to look.**
///
/// Refused rather than skipped: a directory typed by mistake and one whose walk has not
/// finished look the same from here, and calling a cohort short of a sample is not something to
/// do quietly.
#[test]
fn a_directory_with_no_psp_is_refused_and_says_what_to_do() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let mut args = args_of(&a_defaults_run());
    args.psps = vec![directory.path().to_path_buf()];

    let refused = psps_named_by(&args).expect_err("an empty directory is not a cohort");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("generate-psps"),
        "the message says which command makes them, and got: {rendered}",
    );
}

// ---------------------------------------------------------------------
// The command, driven over psps another command wrote
// ---------------------------------------------------------------------

/// The fixture cohort walked into psps, and the arguments that call them.
///
/// **The psps are named one by one rather than by their directory**, so the run's sample order
/// is the fixture's own — `zeta` then `alpha` — and a test can say which sample a line is about.
fn a_cohort_of_psps() -> (ACohortOnDisk, CallFromPspsArgs) {
    a_cohort_of_psps_walked_over(None)
}

/// The same, with the psps walked over the BED `walked` holds — or, given `None`, over every base
/// of the fixture's two contigs, `chr1` of 100 bases and `chr2` of 200.
fn a_cohort_of_psps_walked_over(walked: Option<&str>) -> (ACohortOnDisk, CallFromPspsArgs) {
    let cohort = a_cohort_on_disk();
    let psps = cohort.directory.path().join("psps");
    let regions = walked.map(|bed_text| {
        let bed = cohort.directory.path().join("walked.bed");
        std::fs::write(&bed, bed_text).expect("the walked BED is written");
        bed
    });
    run_generate_psps(&GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        output_dir: psps.clone(),
        regions,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    })
    .expect("the cohort walks into psps");

    let args = CallFromPspsArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: vec![psp_path_for(&psps, "zeta"), psp_path_for(&psps, "alpha")],
        output: cohort.directory.path().join("calls.vcf"),
        no_inbreeding_segments: false,
        regions: None,
        parameters: None,
        defaults: true,
        locus_builder_regions_len: None,
        psp_prefetch_bytes: crate::run::psp_prefetch::DEFAULT_PSP_PREFETCH_BUDGET_BYTES,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags {
            // Several tests call this cohort again into the same directory.
            force: true,
            ..crate::cli::calling_run::CallingFlags::for_tests()
        },
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    };
    (cohort, args)
}

/// **A cohort that varies, walked into psps, and the arguments of a run over them with the
/// built-in parameters**: `cohort` is one of `test_fixtures`' varying cohorts, whose samples
/// carry substitutions a defaults run calls. [`a_cohort_of_psps`]'s samples show the reference
/// everywhere, so a run over them writes a VCF with no record; a test that compares what two
/// runs call needs this one.
fn psps_of_a_cohort_that_varies(
    cohort: &crate::cli::test_fixtures::AVaryingCohort,
) -> CallFromPspsArgs {
    let psps = cohort.directory.path().join("psps");
    run_generate_psps(&GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        output_dir: psps.clone(),
        regions: None,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    })
    .expect("the cohort walks into psps");
    CallFromPspsArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: vec![psps],
        output: cohort.directory.path().join("calls.vcf"),
        no_inbreeding_segments: false,
        regions: None,
        parameters: None,
        defaults: true,
        locus_builder_regions_len: None,
        psp_prefetch_bytes: crate::run::psp_prefetch::DEFAULT_PSP_PREFETCH_BUDGET_BYTES,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags {
            force: true,
            ..crate::cli::calling_run::CallingFlags::for_tests()
        },
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    }
}

/// The lines of a VCF two runs over the same input must share: all but the two header lines
/// that name the run's own command and log. The second value is how many of them are records.
fn comparable_lines_of(vcf: &Path) -> (Vec<String>, usize) {
    let lines: Vec<String> = std::fs::read_to_string(vcf)
        .expect("the VCF reads")
        .lines()
        .filter(|line| !line.starts_with("##commandline") && !line.starts_with("##pvcLog"))
        .map(str::to_owned)
        .collect();
    let records = lines.iter().filter(|line| !line.starts_with('#')).count();
    (lines, records)
}

/// **The command writes a VCF and the parameters file beside it**, over psps another command
/// wrote — which is the whole of psp mode reaching a person's terminal.
///
/// This is the only test that drives `run_call_from_psps` itself, and it is what stops the
/// wiring from being proved only in pieces: direct mode's own review measured that gap and
/// found nine of fourteen mutations survived while every test called the helpers directly.
#[test]
fn the_command_writes_a_vcf_and_logs_its_parameters() {
    let (_cohort, args) = a_cohort_of_psps();

    run_call_from_psps(&args).expect("a cohort of stored samples calls");

    assert!(args.output.is_file(), "the VCF is at {:?}", args.output);
    let parameters = crate::cli::calling_run::parameters_the_run_logged(
        &args.output,
        args.calling.log.as_deref(),
    );
    assert!(
        parameters.is_file(),
        "the run's log holds its parameters, copied out to {parameters:?}",
    );
    let vcf = std::fs::read_to_string(&args.output).expect("the VCF reads");
    let columns = vcf
        .lines()
        .find(|line| line.starts_with("#CHROM"))
        .expect("the VCF has a column header");
    let samples: Vec<&str> = columns.split('\t').skip(9).collect();
    assert_eq!(
        samples,
        vec!["zeta", "alpha"],
        "the sample columns follow the order the psps were given",
    );
}

/// **What a person sees when the command finishes**, printed once so a reviewer of this step
/// reads the artefact rather than the code that builds it.
///
/// Ignored, because its value is the eye and not the assertion — the report's own tests
/// (`run::report`) are what pin the lines. Run it deliberately:
///
/// ```text
/// cargo test --lib call_from_psps -- --ignored --nocapture the_report_a_person_sees
/// ```
#[test]
#[ignore = "prints the run report for a person to read; the assertions are in run::report"]
fn the_report_a_person_sees() {
    let (_cohort, args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a cohort of stored samples calls");
}

/// **A cohort whose psps disagree with each other about the repeat criteria is refused by the
/// command**, and not only by the library (`psp_census_pair.md` §6).
///
/// **The owner's ruling of 2026-09-09 is that this is a hard failure for every command that
/// opens a cohort**, calling included: two psps typed under different criteria hold records that
/// are not about the same loci, so scoring them together compares evidence gathered two ways.
/// The check lives in the cohort opener, which is why calling gets it without a line of its own —
/// and this test is what says calling actually goes through that opener.
///
/// The two psps come from two walks of the same reads under two purity floors. **On this
/// fixture's reference no tract is typed differently by the change** — it is one base repeated,
/// so every tract on it is perfectly pure and clears either floor. What differs is the criteria
/// record in the psp's header, which is what the opener compares, and that is the whole of what
/// this test is about.
#[test]
fn a_cohort_of_psps_that_disagree_about_the_criteria_is_refused_by_the_command() {
    let (cohort, mut args) = a_cohort_of_psps();
    let strictly_typed = cohort.directory.path().join("psps-strict");
    run_generate_psps(&GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        // **`alpha` alone**, since that is the only psp of this walk the cohort below uses.
        alignments: vec![cohort.alignments[1].clone()],
        output_dir: strictly_typed.clone(),
        regions: None,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: 0.99,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    })
    .expect("the cohort walks into psps a second time");
    // zeta from the first walk, alpha from the second: the disagreement is between the files.
    args.psps = vec![args.psps[0].clone(), psp_path_for(&strictly_typed, "alpha")];

    let refused = run_call_from_psps(&args).expect_err("two typings, one cohort");

    // **The whole sentence, not two words of it.** Without the opener's check this run reaches
    // the caller's own, which refuses the same cohort against *the run's* segmentation and names
    // one sample and the same field — so an assertion on the field alone cannot tell the two
    // refusals apart, and it is the pair of samples that says the check happened at the door.
    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains(
            "samples zeta and alpha do not agree on the set of repeat-tract \
                           criteria"
        ),
        "the refusal names the pair and the field, and got: {rendered}",
    );
}

/// **A cohort walked under its own repeat settings is called under them, with nothing to type**
/// (`doc/devel/ng/spec/command_line.md` §4.4). Before the settings were read from the psp
/// headers, this run — psps written at a purity of 0.99, called at the default 0.8 — was refused
/// for routing differently from its walk.
#[test]
fn a_cohort_is_called_under_the_repeat_settings_its_psps_were_written_with() {
    let cohort = a_cohort_on_disk();
    let psps = cohort.directory.path().join("psps-pure");
    run_generate_psps(&GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        output_dir: psps.clone(),
        regions: None,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: 0.99,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    })
    .expect("the cohort walks into psps at a purity of 0.99");

    let (_defaults_cohort, args) = a_cohort_of_psps();
    let args = CallFromPspsArgs {
        catalog: Some(cohort.catalog.clone()),
        reference: cohort.reference.clone(),
        psps: vec![psp_path_for(&psps, "zeta"), psp_path_for(&psps, "alpha")],
        output: cohort.directory.path().join("pure.vcf"),
        no_inbreeding_segments: false,
        calling: crate::cli::calling_run::CallingFlags {
            log: Some(cohort.directory.path().join("pure.log")),
            tmp_dir: None,
            keep_tmp_on_error: false,
            ..args.calling
        },
        ..args
    };
    run_call_from_psps(&args).expect("the psps' own settings are the run's");
}

// ---------------------------------------------------------------------
// The refusals the command must make, provoked THROUGH the command
// ---------------------------------------------------------------------

/// **Every refusal below is provoked through `run_call_from_psps` and not through the helper
/// that makes it**, which is the gap direct mode's own review measured: nine of its fourteen
/// mutations survived because every test called the helpers directly, and deleting the calls
/// from the command changed nothing. Measured here the same way — with these three helper calls
/// deleted from `run_call_from_psps`, every other test in this module stayed green.
///
/// **An `--output` naming a directory** is discovered by the writer only after the last locus
/// has been called — a whole cohort's work — and leaves the in-flight `<output>.tmp` beside the
/// directory the person named.
#[test]
fn an_output_that_names_a_directory_is_refused_by_the_command() {
    let (cohort, mut args) = a_cohort_of_psps();
    args.output = cohort.directory.path().to_path_buf();

    let refused = run_call_from_psps(&args).expect_err("a directory is not somewhere for a VCF");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(rendered.contains("is a directory"), "and got: {rendered}");
}

/// **An `--output` in a directory that does not exist** is a typing mistake, and a person
/// should not wait through a cohort's decoding to hear about it.
#[test]
fn an_output_in_a_missing_directory_is_refused_by_the_command() {
    let (cohort, mut args) = a_cohort_of_psps();
    args.output = cohort
        .directory
        .path()
        .join("no-such-directory")
        .join("calls.vcf");

    let refused = run_call_from_psps(&args).expect_err("there is no directory to write into");

    // **The command's own sentence, not the writer's.** The writer names the missing directory
    // too — after the whole cohort has been called — so a test that only asked for the name
    // would pass with this refusal deleted. Measured: it did.
    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("cannot be written: there is no directory"),
        "and got: {rendered}",
    );
    assert!(
        rendered.contains("no-such-directory"),
        "the message names the directory that is missing, and got: {rendered}",
    );
}

/// **A `--regions` reaching outside what the psps cover stops the run before anything is
/// called — and before the reference is read** (the owner's requirement,
/// `doc/devel/ng/impl_plan/call_from_psps_regions.md` §2).
///
/// The psps are walked over `chr1:1-60`; the run asks for all of `chr1` and all of `chr2`. The
/// refusal names both pieces outside in 1-based inclusive coordinates, says what the psps hold on
/// each contig, and writes no VCF. **The reference named does not exist**, so a refusal that came
/// after the reference was read would be a different one: this is what pins the order.
#[test]
fn regions_outside_the_psps_are_refused_before_the_reference_is_read() {
    let (cohort, mut args) = a_cohort_of_psps_walked_over(Some("chr1\t0\t60\n"));
    let asked = cohort.directory.path().join("asked.bed");
    std::fs::write(&asked, "chr1\t0\t100\nchr2\t0\t200\n").expect("the BED is written");
    args.regions = Some(asked.clone());
    args.reference = cohort.directory.path().join("no-such-reference.fa");
    args.output = cohort.directory.path().join("refused.vcf");

    let refused = run_call_from_psps(&args).expect_err("two pieces lie outside the psps");

    assert!(
        matches!(
            refused,
            CallFromPspsCliError::Ground(GroundError::RegionsOutsideThePsps { .. })
        ),
        "got {refused:?}"
    );
    // **What `pvc` prints**: `main` renders the error with this chain and exits with status 1.
    let rendered = crate::error_render::format_error_chain(&refused);
    assert_eq!(
        rendered,
        format!(
            "--regions {} asks for regions the psps do not cover, so nothing was called:
  chr1:61-100   on chr1 the psps cover chr1:1-60
  chr2:1-200    the psps cover nothing on chr2
The psps cover chr1:1-60 (60 bases). Positions are 1-based, both ends included.
Remove these regions from the BED, or write the psps again over regions that include them.",
            asked.display()
        ),
    );
    assert!(!args.output.exists(), "no VCF is written");
    assert!(
        !PathBuf::from(format!("{}.tmp", args.output.display())).exists(),
        "nor begun"
    );
}

/// **A `--regions` line that is part of a region the psps were written over stops the run before
/// anything is called, and before the reference is read** — though every base it asks for is in
/// the psps: `call-from-psps --regions` takes whole psp regions only (owner's decision,
/// 2026-11-30). These psps were written over whole contigs, so the region is all of `chr2`. The
/// message names the line and the line to write instead, and no VCF is written. The reference
/// named does not exist, which pins the order as above.
#[test]
fn a_line_that_is_part_of_a_psp_region_is_refused_before_the_reference_is_read() {
    let (cohort, mut args) = a_cohort_of_psps();
    let asked = cohort.directory.path().join("asked.bed");
    std::fs::write(&asked, "chr1\t0\t100\nchr2\t0\t150\n").expect("the BED is written");
    args.regions = Some(asked.clone());
    args.reference = cohort.directory.path().join("no-such-reference.fa");
    args.output = cohort.directory.path().join("refused.vcf");

    let refused = run_call_from_psps(&args).expect_err("line 2 is part of chr2");

    assert!(
        matches!(
            refused,
            CallFromPspsCliError::Ground(GroundError::PartOfAPspRegion { line_number: 2, .. })
        ),
        "got {refused:?}"
    );
    assert_eq!(
        crate::error_render::format_error_chain(&refused),
        format!(
            "--regions {}, line 2: `chr2 0 150` is part of `chr2 0 200`, a region the psps were \
             written over, but call-from-psps --regions takes whole regions only, so nothing was \
             called.
To call that region, write the line as `chr2 0 200`.",
            asked.display()
        ),
    );
    assert!(!args.output.exists(), "no VCF is written");
}

/// **Psps written over a panel: a whole panel region is called, and a line cutting one is
/// refused, naming the panel region to write instead.** The psps hold `chr1:11-60` and
/// `chr2:51-150`; `chr2 50 150` is a region they were written over and calls, `chr2 50 100` is part
/// of it and is refused before anything is called.
#[test]
fn a_panel_region_is_called_whole_and_a_cut_inside_it_is_refused() {
    let (cohort, mut args) = a_cohort_of_psps_walked_over(Some("chr1\t10\t60\nchr2\t50\t150\n"));
    let whole = cohort.directory.path().join("whole.bed");
    std::fs::write(&whole, "chr2\t50\t150\n").expect("the BED is written");
    args.regions = Some(whole);
    args.output = cohort.directory.path().join("chr2.vcf");
    run_call_from_psps(&args).expect("a whole panel region calls");
    assert!(args.output.is_file(), "the VCF is written");

    let cut = cohort.directory.path().join("cut.bed");
    std::fs::write(&cut, "chr2\t50\t100\n").expect("the BED is written");
    args.regions = Some(cut.clone());
    args.output = cohort.directory.path().join("refused.vcf");
    let refused = run_call_from_psps(&args).expect_err("chr2 50 100 is part of chr2 50 150");
    assert_eq!(
        crate::error_render::format_error_chain(&refused),
        format!(
            "--regions {}, line 1: `chr2 50 100` is part of `chr2 50 150`, a region the psps were \
             written over, but call-from-psps --regions takes whole regions only, so nothing was \
             called.
To call that region, write the line as `chr2 50 150`.",
            cut.display()
        ),
    );
    assert!(!args.output.exists(), "no VCF is written");
}

/// **A `--regions` naming a contig the reference lacks is the BED reader's refusal**, the one
/// every `--regions` gives, and no VCF is written.
#[test]
fn regions_naming_a_contig_the_reference_lacks_are_refused() {
    let (cohort, mut args) = a_cohort_of_psps();
    let asked = cohort.directory.path().join("asked.bed");
    std::fs::write(&asked, "chr1\t0\t100\nchr7\t0\t10\n").expect("the BED is written");
    args.regions = Some(asked);
    args.output = cohort.directory.path().join("refused.vcf");

    let refused = run_call_from_psps(&args).expect_err("there is no chr7");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("BED line 2: contig `chr7` is not in the reference contig list"),
        "and got: {rendered}"
    );
    assert!(!args.output.exists(), "no VCF is written");
}

/// **A `--regions` naming every region the psps cover calls exactly what a run without it
/// calls** — here written out of order, with a contig named twice and an end past its contig's,
/// which the BED reader merges and cuts at the contig's end.
#[test]
fn regions_equal_to_the_psps_ground_call_what_no_regions_calls() {
    use crate::cli::test_fixtures::{
        SECOND_VARYING_CONTIG, VARYING_CONTIG, a_two_contig_varying_cohort_on_disk,
    };
    let cohort = a_two_contig_varying_cohort_on_disk();
    let plain = psps_of_a_cohort_that_varies(&cohort);
    run_call_from_psps(&plain).expect("a cohort of stored samples calls");
    let asked = cohort.directory.path().join("whole.bed");
    let (first, length) = VARYING_CONTIG;
    std::fs::write(
        &asked,
        format!("{SECOND_VARYING_CONTIG}\t0\t999999\n{first}\t0\t{length}\n{first}\t0\t{length}\n"),
    )
    .expect("the BED is written");
    let with_regions = CallFromPspsArgs {
        regions: Some(asked),
        output: cohort.directory.path().join("with_regions.vcf"),
        no_inbreeding_segments: false,
        ..plain.clone()
    };

    run_call_from_psps(&with_regions).expect("the whole ground calls");

    let (plain_lines, records) = comparable_lines_of(&plain.output);
    assert!(
        records >= 2,
        "the cohort varies on both contigs, so the comparison is of records: {records}"
    );
    assert_eq!(comparable_lines_of(&with_regions.output).0, plain_lines);
}

/// **A `--regions` naming one contig of what the psps cover calls that contig.** Whether the
/// calls are the right ones is `mode_equivalence`'s question, on a cohort that varies; the
/// report's line is `run::report`'s.
#[test]
fn one_contig_of_what_the_psps_cover_is_called() {
    let (cohort, mut args) = a_cohort_of_psps();
    let asked = cohort.directory.path().join("chr2.bed");
    std::fs::write(&asked, "chr2\t0\t200\n").expect("the BED is written");
    args.regions = Some(asked);
    args.output = cohort.directory.path().join("chr2.vcf");

    run_call_from_psps(&args).expect("one contig of what the psps cover calls");

    assert!(args.output.is_file(), "the VCF is written");
}

/// **A `--ploidy` that disagrees with the parameters file is refused** — a file's numbers were
/// fitted at one ploidy and mean nothing at another, so a run that wants the other number wants
/// a different fit. Provoked through the command, because the flag has to reach the check.
#[test]
fn a_ploidy_that_is_not_the_parameters_files_is_refused_by_the_command() {
    let (cohort, mut args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a defaults run writes the parameters it scored with");

    // The file the first run wrote, moved out of the way so the second run may read it.
    let supplied = cohort.directory.path().join("supplied.parameters.toml");
    std::fs::rename(
        crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ),
        &supplied,
    )
    .expect("the file moves");
    args.parameters = Some(supplied);
    args.defaults = false;
    args.calling.ploidy = Some(4);

    let refused = run_call_from_psps(&args).expect_err("the flag disagrees with the file");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("--ploidy 4") && rendered.contains("ploidy 2"),
        "the message names both numbers, and got: {rendered}",
    );
}

/// **A run reads back the parameters a run over this cohort wrote** — psp mode's whole
/// supplied-file path, which the defaults runs above never touch: the by-name match of samples
/// and read groups (spec §6.2, §12.5), the reference binding, and the numbers reaching the
/// calling loop.
#[test]
fn the_parameters_a_previous_run_wrote_bind_to_this_cohort() {
    let (cohort, mut args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a defaults run writes the parameters it scored with");
    let supplied = cohort.directory.path().join("supplied.parameters.toml");
    std::fs::rename(
        crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ),
        &supplied,
    )
    .expect("the file moves");

    args.parameters = Some(supplied);
    args.defaults = false;
    // A file a calling run logged does not say whether inbreeding segments were estimated for
    // it, and such a file is refused unless the run is told to call without them.
    args.no_inbreeding_segments = true;

    run_call_from_psps(&args).expect("its own parameters bind to the cohort that produced them");
}

/// **A parameters file naming another cohort's samples is refused, naming what is missing**
/// (spec §12.5). The join is by name, so a file whose sample list is not this run's cannot be
/// bound however its rows are ordered.
#[test]
fn parameters_that_name_another_cohorts_samples_are_refused() {
    let (cohort, mut args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a defaults run writes the parameters it scored with");
    let supplied = cohort.directory.path().join("supplied.parameters.toml");
    std::fs::rename(
        crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ),
        &supplied,
    )
    .expect("the file moves");
    let text = std::fs::read_to_string(&supplied).expect("the file reads");
    std::fs::write(&supplied, text.replace("zeta", "someone-else")).expect("the file rewrites");

    args.parameters = Some(supplied);
    args.defaults = false;

    let refused = run_call_from_psps(&args).expect_err("these numbers are not this cohort's");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("zeta") && rendered.contains("someone-else"),
        "the refusal names a sample the two sides disagree about, and got: {rendered}",
    );
}

/// **A run asking for the filter now runs it**, where it used to be refused.
///
/// The step that built the scoring and writing passes is the step that deletes the refusal, and
/// this is what says the deletion was not merely a deletion: the run finishes, writes its VCF, and
/// the header states what the filter was calibrated to — which is the one trace a dropped record
/// leaves.
#[test]
fn a_run_asking_for_the_filter_writes_a_calibrated_file() {
    let (cohort, mut args) = a_cohort_of_psps();
    args.advanced.hidden_dup_fdr = 0.01;

    run_call_from_psps(&args).expect("the filter finishes a run now");

    let written = std::fs::read_to_string(&args.output).expect("the calls are on disk");
    assert!(
        written.contains("##paralogFilter=target_fdr=0.0100;"),
        "the header must say what the filter was calibrated to: {}",
        written.lines().take(12).collect::<Vec<_>>().join("\n")
    );
    assert!(
        written.contains("##FILTER=<ID=hiddenDup,"),
        "and it must declare the filter it may have applied"
    );
    assert!(
        !std::path::Path::new(&format!("{}.paralog-spill.tmp", args.output.display())).exists(),
        "the spill must not outlive the run"
    );
    drop(cohort);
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

/// **A target that is not a false-discovery rate is refused, whatever shape it takes.**
///
/// `clap` parses any `f64` into this flag, so a run can ask for `7`, for infinity, or for a
/// negative zero that compares equal to the off value while not being it. A false-discovery rate
/// is a probability; anything else is a mistake worth naming rather than clamping.
#[test]
fn a_paralog_target_that_is_not_a_fraction_is_refused() {
    let (cohort, mut args) = a_cohort_of_psps();

    for asked in [7.0, 1.0, -0.5, -0.0, f64::INFINITY, f64::NAN] {
        args.advanced.hidden_dup_fdr = asked;

        let refused = run_call_from_psps(&args).expect_err("not a false-discovery rate");

        assert!(
            matches!(
                refused,
                CallFromPspsCliError::ParalogTargetIsNotAFraction { .. }
            ),
            "expected {asked} to be refused as not a fraction, got {refused:?}"
        );
        assert!(
            !args.output.exists(),
            "the run was refused after opening the output"
        );
    }
    drop(cohort);
}

/// **A calling run writes back the SNP/indel fit's starts that the file it read carried** — the
/// whole command, from a supplied file on disk to the file it writes beside its VCF. A file read and
/// written again without them would drop the record of how the fit behind its numbers ended.
#[test]
fn a_run_writes_back_the_starts_its_file_carried() {
    use crate::calling::parameters_file::{ParametersFile, SnpIndelFitStart, StartOutcome};
    let (cohort, mut args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a defaults run writes the parameters it scored with");
    let supplied = cohort.directory.path().join("supplied.parameters.toml");
    let mut file = ParametersFile::from_toml(
        &std::fs::read_to_string(crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ))
        .expect("the run wrote its file"),
    )
    .expect("and it parses");
    assert_eq!(
        file.fitted_from.snp_indel_fit_starts, None,
        "no fit stands behind a defaults run"
    );
    let starts = vec![
        SnpIndelFitStart {
            start: 1,
            ended: StartOutcome::Converged,
            passes: 9,
            agreed_with_start: None,
        },
        SnpIndelFitStart {
            start: 2,
            ended: StartOutcome::AgreedWithAnEarlierStart,
            passes: 3,
            agreed_with_start: Some(1),
        },
    ];
    file.fitted_from.snp_indel_fit_starts = Some(starts.clone());
    std::fs::write(&supplied, file.to_toml()).expect("the supplied file is written");
    std::fs::remove_file(crate::cli::calling_run::parameters_the_run_logged(
        &args.output,
        args.calling.log.as_deref(),
    ))
    .expect("the first run's file is removed");
    args.parameters = Some(supplied);
    args.defaults = false;
    // A file a calling run logged does not say whether inbreeding segments were estimated for
    // it, and such a file is refused unless the run is told to call without them.
    args.no_inbreeding_segments = true;
    run_call_from_psps(&args).expect("a run handed its own kind of file binds it");
    let written = ParametersFile::from_toml(
        &std::fs::read_to_string(crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ))
        .expect("the run wrote its file"),
    )
    .expect("and it parses");
    assert_eq!(written.fitted_from.snp_indel_fit_starts, Some(starts));
}

/// **The parameters block a calling run writes into its log carries both informational tables the
/// file it read held** — `[ordinary_site_prior.fitted_density]` and `[duplicated_positions]`
/// (`parameter_prepass_joint_fit.md` §2.1.3, traps). Since a calling run records its parameters
/// in its log rather than beside its VCF, that block is the file a person copies out to re-run;
/// a block without the tables would silently strip them from every file passed on. The whole
/// command, from a supplied file on disk to the block read back out of the log.
#[test]
fn a_runs_logged_parameters_carry_the_informational_tables_its_file_held() {
    use crate::calling::parameters_file::{
        FittedDensity, FittedDuplicatedPositions, InformationalNumber, PairedNumber, ParametersFile,
    };
    let (cohort, mut args) = a_cohort_of_psps();
    run_call_from_psps(&args).expect("a defaults run writes the parameters it scored with");
    let mut file = ParametersFile::from_toml(
        &std::fs::read_to_string(crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            args.calling.log.as_deref(),
        ))
        .expect("the run logged its parameters"),
    )
    .expect("and they parse");
    assert_eq!(file.ordinary_site_prior.fitted_density, None);
    assert_eq!(file.duplicated_positions, None);
    let number = |value: f64| InformationalNumber {
        value,
        standard_error: Some(value / 10.0),
    };
    let marked = |value: f64| PairedNumber {
        value,
        standard_error: None,
        separately_determined: false,
    };
    let density = FittedDensity {
        stated_frequency: 0.01,
        invariant_share: marked(0.84),
        fixed_non_reference_share: number(3e-5),
        segregating_shape_a: marked(0.02),
        segregating_shape_b: number(4.28),
        share_segregating_above_stated_frequency: number(8.4e-3),
        expected_heterozygosity: number(1.2e-3),
        expected_alternative_frequency: number(7.7e-4),
    };
    let duplicated = FittedDuplicatedPositions {
        stated_frequency: 0.01,
        duplicated_share: marked(0.015),
        carrier_shape_a: marked(0.02),
        carrier_shape_b: number(1.41),
        share_with_carriers_above_stated_frequency: number(1.2e-3),
    };
    file.ordinary_site_prior.fitted_density = Some(density.clone());
    file.duplicated_positions = Some(duplicated.clone());
    let supplied = cohort.directory.path().join("supplied.parameters.toml");
    std::fs::write(&supplied, file.to_toml()).expect("the supplied file is written");
    args.parameters = Some(supplied);
    args.defaults = false;
    // A file a calling run logged does not say whether inbreeding segments were estimated for
    // it, and such a file is refused unless the run is told to call without them.
    args.no_inbreeding_segments = true;
    args.output = cohort.directory.path().join("with_tables.vcf");
    args.calling.log = None;
    run_call_from_psps(&args).expect("a run handed a file with both tables binds it");
    let logged = std::fs::read_to_string(crate::cli::calling_run::parameters_the_run_logged(
        &args.output,
        args.calling.log.as_deref(),
    ))
    .expect("the run logged its parameters");
    let written = ParametersFile::from_toml(&logged).expect("and they parse");
    assert_eq!(written.ordinary_site_prior.fitted_density, Some(density));
    assert_eq!(written.duplicated_positions, Some(duplicated));
}

/// **`--explain-loci` explains and changes nothing that is called** (`spec/explain_loci.md`
/// §2): the VCF is the same file with the option as without it, and the explanation is a TSV
/// with the stated columns whose every row is a locus of the BED's.
#[test]
fn explaining_loci_writes_the_explanation_and_the_same_vcf() {
    use crate::cli::test_fixtures::{VARYING_CONTIG, a_varying_cohort_on_disk};
    let cohort = a_varying_cohort_on_disk();
    let plain = psps_of_a_cohort_that_varies(&cohort);
    run_call_from_psps(&plain).expect("a cohort of stored samples calls");

    let directory = cohort.directory.path();
    let bed = directory.join("explain.bed");
    let tsv = directory.join("explain.tsv");
    let (contig, length) = VARYING_CONTIG;
    std::fs::write(&bed, format!("{contig}\t0\t{length}\n")).expect("the BED is written");
    let explained = CallFromPspsArgs {
        output: directory.join("explained.vcf"),
        no_inbreeding_segments: false,
        explain_loci: Some(vec![bed, tsv.clone()]),
        ..plain.clone()
    };
    run_call_from_psps(&explained).expect("the same cohort calls while explaining");

    let (plain_lines, records) = comparable_lines_of(&plain.output);
    assert!(
        records >= 1,
        "the cohort varies, so the comparison is of records"
    );
    assert_eq!(comparable_lines_of(&explained.output).0, plain_lines);

    let text = std::fs::read_to_string(&tsv).expect("the explanation reads");
    assert!(text.starts_with(&format!(
        "#explain_loci_columns_version={}\n",
        crate::run::explain::COLUMNS_VERSION
    )));
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    assert_eq!(
        lines.next(),
        Some(crate::run::explain::COLUMNS.join("\t").as_str())
    );
    let rows: Vec<&str> = lines.collect();
    assert!(
        rows.iter()
            .any(|row| row.split('\t').nth(3) == Some("outcome")),
        "every explained locus ends in an outcome row: {rows:?}"
    );
    for row in &rows {
        let fields: Vec<&str> = row.split('\t').collect();
        assert_eq!(fields.len(), crate::run::explain::COLUMNS.len(), "{row}");
        assert_eq!(fields[0], contig, "{row}");
    }
}

/// **A deep sample with no row `estimate-parameters` wrote is refused** by the command, naming the
/// sample and `estimate-parameters` (`read_stray_floor_in_census.md` §5.1): the cohort's file with
/// its deep rows turned into rows the first pass wrote, as the section an earlier build's first
/// pass left looks.
#[test]
fn a_file_without_the_deep_samples_rows_is_refused_by_the_command() {
    use crate::calling::parameters_file::ParametersFile;
    use crate::cli::estimate_parameters::{EstimateParametersArgs, run_estimate_parameters};
    use crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk;
    let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let directory = cohort.directory.path();
    let psps = directory.join("psps");
    run_generate_psps(&GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        output_dir: psps.clone(),
        regions: None,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    })
    .expect("the cohort walks into psps");
    let fitted = directory.join("fitted.parameters.toml");
    run_estimate_parameters(&EstimateParametersArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: vec![psps.clone()],
        output: fitted.clone(),
        force: false,
        log: None,
        ploidy: 2,
        inbreeding: None,
        str_param_estimates_at_once: None,
        skip_contamination: false,
        sequencing_batches: None,
        start_from: None,
        segments: None,
        no_duplicated_segments: false,
        threads: 0,
    })
    .expect("the cohort fits");
    let mut file = ParametersFile::from_toml(&std::fs::read_to_string(&fitted).expect("it reads"))
        .expect("it parses");
    for row in &mut file
        .misplacement
        .as_mut()
        .expect("both samples are deep")
        .read_groups
    {
        row.fitted_by = crate::calling::parameters_file::FITTED_BY_FIRST_PASS.to_owned();
        row.expected_reference_in_foreign = None;
        row.reference_in_foreign_positions = None;
    }
    file.validate()
        .expect("rows without a floor are ones a first pass may write");
    std::fs::write(&fitted, file.to_toml()).expect("the file writes");

    let refused = run_call_from_psps(&CallFromPspsArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: cohort
            .samples
            .iter()
            .map(|sample| psp_path_for(&psps, sample))
            .collect(),
        output: directory.join("calls.vcf"),
        no_inbreeding_segments: false,
        regions: None,
        parameters: Some(fitted),
        defaults: false,
        locus_builder_regions_len: None,
        psp_prefetch_bytes: crate::run::psp_prefetch::DEFAULT_PSP_PREFETCH_BUDGET_BYTES,
        max_reads_per_position: None,
        max_depth: crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH,
        explain_loci: None,
        calling: crate::cli::calling_run::CallingFlags::for_tests(),
        advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
    })
    .expect_err("the deep samples' rows are missing");
    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("sample one") && rendered.contains("run estimate-parameters"),
        "{rendered}"
    );
}

/// [`comparable_lines_of`] without the one that says which parameters the run read.
fn lines_under_any_parameters(vcf: &Path) -> Vec<String> {
    let mut lines = comparable_lines_of(vcf).0;
    lines.retain(|line| !line.starts_with("##pvcParameters="));
    lines
}

/// `args` reading parameters fitted without `duplicated`, which the first sample alone carries; no
/// sample has inbred segments.
fn with_the_first_sample_duplicated(
    args: &CallFromPspsArgs,
    duplicated: crate::segment_detection::file::DuplicatedSegments,
    output: &str,
) -> CallFromPspsArgs {
    with_segments_written(args, output, |samples| samples[0].duplicated = duplicated)
}

/// `args` given an output named `output` and a parameters file with its segments file beside it: the
/// numbers built into pvc, and segments looked for and found in no sample, but for what `change`
/// does to the samples.
fn with_segments_written(
    args: &CallFromPspsArgs,
    output: &str,
    change: impl FnOnce(&mut [crate::segment_detection::file::SampleInFile]),
) -> CallFromPspsArgs {
    use crate::calling::local_inbreeding::segments::{NOT_INBRED, SampleSegments};
    use crate::calling::parameters_file::{Autozygosity, ParametersFile};
    use crate::cli::segments_of_the_run::{digest_of, path_beside, psp_set_digest_of};
    use crate::segment_detection::file::{CohortInFile, SampleInFile, text_of};
    let numbers = args.output.with_file_name("built_in.vcf");
    if !numbers.exists() {
        run_call_from_psps(&CallFromPspsArgs {
            output: numbers.clone(),
            advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
            ..args.clone()
        })
        .expect("the cohort calls with the built-in numbers");
    }
    let numbers = crate::cli::calling_run::parameters_the_run_logged(&numbers, None);
    let mut file = ParametersFile::from_toml(&std::fs::read_to_string(numbers).expect("it reads"))
        .expect("it parses");

    let paths = psps_named(&args.psps).expect("the psps are named");
    let mut samples: Vec<SampleInFile> = paths
        .iter()
        .map(|path| {
            let psp = crate::psp::PspReader::open(path).expect("a finished psp opens");
            SampleInFile {
                duplicated: Default::default(),
                inbreeding: SampleSegments::without_segments(&psp.header().sample, NOT_INBRED),
                switches_per_mb: 0.0,
                decided_share: 1.0,
            }
        })
        .collect();
    change(&mut samples);
    let digest = psp_set_digest_of(&paths).expect("the psps open");
    let (name, length) = crate::cli::test_fixtures::VARYING_CONTIG;
    let contigs = crate::fasta::ContigList {
        entries: vec![crate::fasta::ContigEntry {
            name: name.to_owned(),
            length: length as u64,
            md5: None,
        }],
    };
    let cohort = CohortInFile {
        duplications_looked_for: true,
        samples,
    };
    let text = text_of(digest, &cohort, &contigs);
    file.autozygosity = Some(Autozygosity {
        segments_file: Some(digest_of(&text)),
        by_sample: Vec::new(),
    });
    let parameters = args
        .output
        .with_file_name(format!("{output}.parameters.toml"));
    std::fs::write(path_beside(&parameters), text).expect("the file is written");
    std::fs::write(&parameters, file.to_toml()).expect("the file is written");
    CallFromPspsArgs {
        output: args.output.with_file_name(output),
        parameters: Some(parameters),
        defaults: false,
        ..args.clone()
    }
}

/// The arguments of a fit of the psps of `args`, into `name` beside its output.
fn a_fit_of(
    args: &CallFromPspsArgs,
    name: &str,
) -> crate::cli::estimate_parameters::EstimateParametersArgs {
    crate::cli::estimate_parameters::EstimateParametersArgs {
        reference: args.reference.clone(),
        catalog: args.catalog.clone(),
        psps: args.psps.clone(),
        output: args.output.with_file_name(name),
        force: true,
        log: None,
        ploidy: 2,
        inbreeding: None,
        str_param_estimates_at_once: None,
        skip_contamination: false,
        sequencing_batches: None,
        start_from: None,
        segments: None,
        no_duplicated_segments: false,
        threads: 0,
    }
}

/// **A sample is `./.` inside the segments it carries duplicated, and nothing else changes**: the
/// other samples keep their calls there, and the records elsewhere are the ones of a run without
/// segments. A file that holds no segment changes nothing at all.
#[test]
fn a_duplicated_segment_leaves_only_its_carrier_uncalled() {
    let cohort = crate::cli::test_fixtures::a_varying_cohort_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    run_call_from_psps(&args).expect("the cohort calls");
    let plain = lines_under_any_parameters(&args.output);
    let genotypes = |line: &str| -> Vec<String> {
        line.split('\t')
            .skip(9)
            .map(|column| column.split(':').next().unwrap_or("").to_owned())
            .collect()
    };
    let is_record = |line: &&String| !line.starts_with('#');
    // A site only the second sample varies at.
    let theirs = plain
        .iter()
        .filter(is_record)
        .find(|line| genotypes(line) == ["0/0", "0/1"])
        .expect("the second sample has a site of its own");
    let position: u64 = theirs.split('\t').nth(1).unwrap().parse().unwrap();

    let none = with_the_first_sample_duplicated(&args, Default::default(), "none.vcf");
    run_call_from_psps(&none).expect("the cohort calls with a file of no segments");
    assert_eq!(lines_under_any_parameters(&none.output), plain);

    let here = crate::segment_detection::file::DuplicatedSegments::of_one(0, position, position);
    let one = with_the_first_sample_duplicated(&args, here, "one.vcf");
    run_call_from_psps(&one).expect("the cohort calls with a duplicated segment");
    let with_segments = lines_under_any_parameters(&one.output);
    assert_eq!(with_segments.len(), plain.len());
    for (before, after) in plain.iter().zip(&with_segments) {
        if before == theirs {
            assert_eq!(genotypes(after), ["./.", "0/1"], "{after}");
        } else {
            assert_eq!(after, before);
        }
    }
}

/// **A record that crosses the end of a sample's duplicated segment leaves the sample out, whole.**
///
/// The sample's deletion is inside the segment, and its records of the bases beside it, outside the
/// segment, say that its reads matched the reference there. Read alone they made the sample
/// homozygous for the reference.
#[test]
fn a_record_across_the_end_of_a_duplicated_segment_leaves_its_carrier_uncalled() {
    use crate::cli::test_fixtures::{FIRST_SAMPLES_DELETION, SECOND_SAMPLES_DELETION};
    use crate::segment_detection::file::DuplicatedSegments;
    let cohort = crate::cli::test_fixtures::a_varying_cohort_with_overlapping_deletions_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    run_call_from_psps(&args).expect("the cohort calls");
    let plain = lines_under_any_parameters(&args.output);
    let columns = |line: &str| -> Vec<String> { line.split('\t').map(str::to_owned).collect() };
    let position = |line: &str| -> Option<u64> { columns(line).get(1)?.parse().ok() };
    // The deletions' first bases, 1-based; the record starts at the base before the wider one.
    let own = FIRST_SAMPLES_DELETION.0 as u64 + 1;
    let start = SECOND_SAMPLES_DELETION.0 as u64;
    let end = SECOND_SAMPLES_DELETION.1 as u64;
    let elsewhere = |lines: &[String]| -> Vec<String> {
        lines
            .iter()
            .filter(|it| position(it).is_none_or(|at| at < start - 5 || at > end + 5))
            .cloned()
            .collect()
    };
    let here = |lines: &[String]| -> Vec<Vec<String>> {
        lines
            .iter()
            .filter(|it| position(it).is_some_and(|at| (start - 5..=end + 5).contains(&at)))
            .map(|it| columns(it))
            .collect()
    };
    let before = here(&plain);
    assert_eq!(
        before.len(),
        1,
        "one record of the two deletions: {before:?}"
    );
    assert_eq!(before[0][4].split(',').count(), 2, "{before:?}");
    for sample in [9, 10] {
        assert!(!before[0][sample].starts_with("0/0"), "{before:?}");
        assert!(!before[0][sample].starts_with("./."), "{before:?}");
    }

    for (name, from, to) in [
        ("starts_on_its_deletion.vcf", own, own + 60),
        ("starts_past_its_deletion.vcf", end, end + 60),
        ("ends_on_its_deletion.vcf", start - 60, own),
        ("ends_on_the_first_base.vcf", start - 60, start),
    ] {
        let run =
            with_the_first_sample_duplicated(&args, DuplicatedSegments::of_one(0, from, to), name);
        run_call_from_psps(&run).expect("the cohort calls with a duplicated segment");
        let with_segments = lines_under_any_parameters(&run.output);
        assert_eq!(elsewhere(&with_segments), elsewhere(&plain), "{name}");
        let after = here(&with_segments);
        assert_eq!(after.len(), 1, "{name}: {after:?}");
        let genotype = |of: &str| of.split(':').next().map(str::to_owned);
        assert_eq!(
            genotype(&after[0][9]).as_deref(),
            Some("./."),
            "{name}: {after:?}"
        );
        // The other sample is called as a cohort without the first one's reads there calls it: its
        // own deletion, and not the allele only the first showed.
        assert_eq!(
            genotype(&after[0][10]).as_deref(),
            Some("0/1"),
            "{name}: {after:?}"
        );
        assert_eq!(after[0][4].split(',').count(), 1, "{name}: {after:?}");
        assert!(after[0][7].contains("AN=2"), "{name}: {after:?}");
    }
}

/// **A run with refinement and segments that is resumed writes what an unbroken one writes, the
/// carrier still `./.` in its duplicated segment.** The run stops in the writing pass, on a
/// refinement window of one byte, and `resume-calling` finishes it at the default size.
#[test]
fn a_resumed_run_leaves_the_carriers_duplicated_segment_uncalled() {
    use crate::cli::resume_calling::{ResumeCallingArgs, run_resume_calling};
    use crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES;

    let cohort = crate::cli::test_fixtures::a_varying_cohort_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    let whole_contig = crate::segment_detection::file::DuplicatedSegments::of_one(
        0,
        1,
        crate::cli::test_fixtures::VARYING_CONTIG.1 as u64,
    );
    let mut unbroken = with_the_first_sample_duplicated(&args, whole_contig, "unbroken.vcf");
    unbroken.advanced.refine_genotypes = true;
    // The filter must run for the run to have a spill to be resumed from; no record reaches this.
    unbroken.advanced.hidden_dup_fdr = 1e-12;
    run_call_from_psps(&unbroken).expect("the cohort calls with segments and refinement");

    let scratch = args.output.with_file_name("scratch");
    std::fs::create_dir_all(&scratch).expect("the scratch directory");
    let mut stopped = unbroken.clone();
    stopped.output = args.output.with_file_name("stopped.vcf");
    stopped.advanced.refine_window_bytes = 1;
    stopped.calling.tmp_dir = Some(scratch.clone());
    run_call_from_psps(&stopped).expect_err("refinement cannot fit a one-byte window");
    let kept: Vec<_> = std::fs::read_dir(&scratch)
        .expect("the directory lists")
        .map(|entry| entry.expect("an entry").path())
        .collect();
    assert_eq!(kept.len(), 1, "{kept:?}");
    let resumed = args.output.with_file_name("resumed.vcf");
    run_resume_calling(&ResumeCallingArgs {
        scratch_dir: kept[0].clone(),
        output: resumed.clone(),
        threads: 0,
        force: false,
        log: Some(args.output.with_file_name("resumed.log")),
        keep_tmp_on_error: false,
        refine_window_bytes: Some(DEFAULT_WINDOW_BYTES),
        refine_window_floor: None,
        refine_margin_density: None,
        refine_core_floor: None,
        phase_min_path_agreement: None,
    })
    .expect("the run resumes and finishes");

    let records = |path: &Path| -> Vec<String> {
        comparable_lines_of(path)
            .0
            .into_iter()
            .filter(|line| !line.starts_with('#'))
            .collect()
    };
    let expected = records(&unbroken.output);
    assert!(!expected.is_empty());
    for line in &expected {
        let carrier = line.split('\t').nth(9).expect("the first sample's column");
        assert!(carrier.starts_with("./."), "{line}");
    }
    assert_eq!(records(&resumed), expected);
}

/// **The final filter's model for a run with segments is the one of a run whose cohort was looked
/// at**, even where nobody carries a duplicated segment. Two samples are too few to look in, so
/// their filter is the one of a run with the built-in numbers. A resumed run takes the same one, from
/// the manifest read here.
#[test]
fn the_filter_takes_its_model_for_segments_only_where_they_were_looked_for() {
    use crate::cli::estimate_parameters::run_estimate_parameters;

    let cohort = crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk();
    let mut args = psps_of_a_cohort_that_varies(&cohort);
    args.advanced.refine_genotypes = true;
    args.advanced.hidden_dup_fdr = 1e-12;
    // Refinement cannot fit a one-byte window, so the run stops with its scratch kept.
    args.advanced.refine_window_bytes = 1;
    let the_model_for_segments = |run: &CallFromPspsArgs, name: &str| {
        let scratch = args.output.with_file_name(name);
        std::fs::create_dir_all(&scratch).expect("the scratch directory");
        let mut run = run.clone();
        run.output = args.output.with_file_name(format!("{name}.vcf"));
        run.calling.tmp_dir = Some(scratch.clone());
        run_call_from_psps(&run).expect_err("stopped in refinement");
        let kept = std::fs::read_dir(&scratch)
            .expect("the directory lists")
            .next()
            .expect("the scratch is kept")
            .expect("an entry")
            .path();
        crate::run::paralog_filter::resume::load(&kept)
            .expect("a resume point")
            .asked_for
            .carriers_are_left_out
    };
    let looked_at = with_segments_written(&args, "looked_at", |_| ());
    let fit = a_fit_of(&args, "two_samples.parameters.toml");
    run_estimate_parameters(&fit).expect("two samples fit");
    let not_looked_at = CallFromPspsArgs {
        parameters: Some(fit.output),
        defaults: false,
        ..args.clone()
    };
    assert!(the_model_for_segments(&looked_at, "looked"));
    assert!(!the_model_for_segments(&not_looked_at, "not_looked"));
    assert!(!the_model_for_segments(&args, "none"));
}

/// **A sample is called with the inbreeding the segments file gives it**, and the user's own
/// coefficient, `supplied` in the parameters file, is used before the file's.
#[test]
fn the_segments_files_inbreeding_is_used_unless_the_user_supplied_one() {
    use crate::calling::local_inbreeding::segments::SEGMENTS;
    use crate::calling::parameters_file::{ParametersFile, Warrant};

    let cohort = crate::cli::test_fixtures::a_varying_cohort_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    // The segments file's inbreeding, against the parameters file's of `warrant`.
    let calls = |inbred: bool, warrant: Warrant| {
        let name = format!("{warrant:?}.{inbred}");
        let run = with_segments_written(&args, &format!("{name}.vcf"), |samples| {
            if inbred {
                for one in samples {
                    one.inbreeding.outcome = SEGMENTS.to_owned();
                    one.inbreeding.by_contig = [(0, vec![(1, 0.98)])].into();
                }
            }
        });
        let parameters = run.parameters.clone().expect("a parameters file");
        let text = std::fs::read_to_string(&parameters).expect("it reads");
        let mut file = ParametersFile::from_toml(&text).expect("it parses");
        for row in &mut file.inbreeding.by_sample {
            row.inbreeding_coefficient.warrant = warrant;
        }
        std::fs::write(&parameters, file.to_toml()).expect("written");
        run_call_from_psps(&run).expect("the cohort calls");
        let records: Vec<String> = comparable_lines_of(&run.output)
            .0
            .into_iter()
            .filter(|line| !line.starts_with('#'))
            .collect();
        assert!(!records.is_empty());
        records
    };
    assert_ne!(
        calls(true, Warrant::Defaulted),
        calls(false, Warrant::Defaulted)
    );
    assert_eq!(
        calls(true, Warrant::Supplied),
        calls(false, Warrant::Supplied)
    );
}

/// **A segments file that is missing, altered or of other psps is refused**, before anything is
/// called, and the refusal says what to do. `--no-inbreeding-segments` does not help: the numbers
/// were fitted without the duplicated segments.
#[test]
fn a_segments_file_missing_altered_or_of_other_psps_is_refused() {
    use crate::calling::parameters_file::ParametersFile;
    use crate::cli::segments_of_the_run::{SegmentsOfTheRunError, digest_of, path_beside};
    let cohort = crate::cli::test_fixtures::a_varying_cohort_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    let run = with_the_first_sample_duplicated(&args, Default::default(), "it.vcf");
    let parameters = run.parameters.clone().expect("a parameters file");
    let beside = path_beside(&parameters);
    let text = std::fs::read_to_string(&beside).expect("the file reads");
    let refusal = || {
        let mut refusals = Vec::new();
        for no_inbreeding_segments in [false, true] {
            let refused = run_call_from_psps(&CallFromPspsArgs {
                no_inbreeding_segments,
                ..run.clone()
            })
            .expect_err("refused");
            assert!(!run.output.exists());
            let CallFromPspsCliError::Segments(refused) = refused else {
                panic!("{refused}")
            };
            refusals.push(refused);
        }
        assert_eq!(refusals[0].to_string(), refusals[1].to_string());
        refusals.remove(0)
    };

    std::fs::remove_file(&beside).expect("removed");
    let missing = refusal();
    assert!(
        matches!(missing, SegmentsOfTheRunError::Missing { .. }),
        "{missing}"
    );
    assert!(
        missing
            .to_string()
            .contains("run `pvc estimate-parameters` again"),
        "{missing}"
    );

    std::fs::write(&beside, format!("{text}\n")).expect("the file is written");
    let altered = refusal();
    assert!(
        matches!(altered, SegmentsOfTheRunError::OfOtherParameters { .. }),
        "{altered}"
    );

    // The file the parameters name, made for other psps.
    let line = text.lines().nth(1).expect("the line of the psps");
    let (name, digest) = line.split_once('=').expect("a name and a digest");
    assert_eq!(name, "##psp-set-digest");
    let of_others = text.replace(digest, "0000000000000000");
    let mut file =
        ParametersFile::from_toml(&std::fs::read_to_string(&parameters).expect("it reads"))
            .expect("it parses");
    file.autozygosity
        .as_mut()
        .expect("the section")
        .segments_file = Some(digest_of(&of_others));
    std::fs::write(&beside, of_others).expect("the file is written");
    std::fs::write(&parameters, file.to_toml()).expect("the file is written");
    let of_others = refusal();
    assert!(
        matches!(of_others, SegmentsOfTheRunError::File(_)),
        "{of_others}"
    );
}

/// **Parameters that name no segments file are refused**, an older pvc's or those a run with the
/// built-in numbers logs, unless the run is asked to do without the inbreeding along the genome.
#[test]
fn parameters_that_name_no_segments_file_are_refused() {
    use crate::cli::segments_of_the_run::SegmentsOfTheRunError;
    let cohort = crate::cli::test_fixtures::a_varying_cohort_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    run_call_from_psps(&args).expect("the cohort calls");
    let plain = lines_under_any_parameters(&args.output);
    let run = CallFromPspsArgs {
        parameters: Some(crate::cli::calling_run::parameters_the_run_logged(
            &args.output,
            None,
        )),
        defaults: false,
        output: args.output.with_file_name("again.vcf"),
        ..args.clone()
    };
    let refused = run_call_from_psps(&run).expect_err("no segments file is named");
    assert!(
        matches!(
            refused,
            CallFromPspsCliError::Segments(SegmentsOfTheRunError::NoneNamed { .. })
        ),
        "{refused}"
    );
    let refused = refused.to_string();
    assert!(
        refused.contains("Run `pvc estimate-parameters` again"),
        "{refused}"
    );
    run_call_from_psps(&CallFromPspsArgs {
        no_inbreeding_segments: true,
        ..run.clone()
    })
    .expect("a run without segments");
    assert_eq!(lines_under_any_parameters(&run.output), plain);
}

/// **A fit with a segments file leaves the sample out in its duplicated segment, copies the file
/// beside the parameters and names it in them**, and calling takes it from there.
#[test]
fn parameters_fitted_with_segments_are_called_with_the_same_segments() {
    use crate::calling::parameters_file::ParametersFile;
    use crate::cli::estimate_parameters::run_estimate_parameters;
    use crate::cli::segments_of_the_run::path_beside;
    use crate::segment_detection::file::DuplicatedSegments;

    let cohort = crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk();
    let args = psps_of_a_cohort_that_varies(&cohort);
    let whole_contig =
        DuplicatedSegments::of_one(0, 1, crate::cli::test_fixtures::VARYING_CONTIG.1 as u64);
    let made = with_the_first_sample_duplicated(&args, whole_contig, "made.vcf");
    let made = path_beside(&made.parameters.expect("a parameters file"));
    let mut fit = a_fit_of(&args, "with.parameters.toml");
    fit.segments = Some(made.clone());
    run_estimate_parameters(&fit).expect("the cohort fits");
    let without = a_fit_of(&args, "without.parameters.toml");
    run_estimate_parameters(&without).expect("the cohort fits");

    assert_eq!(
        std::fs::read_to_string(path_beside(&fit.output)).expect("the copy"),
        std::fs::read_to_string(&made).expect("the file")
    );
    let read = |path: &Path| {
        ParametersFile::from_toml(&std::fs::read_to_string(path).expect("it reads"))
            .expect("it parses")
    };
    let section = read(&fit.output).autozygosity.expect("the section");
    assert!(section.fitted_without_duplicated_segments());
    let segments_file = section.segments_file;
    // The sample left out everywhere changes what the others are fitted with.
    assert_ne!(
        read(&fit.output).ordinary_site_prior,
        read(&without.output).ordinary_site_prior
    );

    let called = |parameters: &Path, name: &str| {
        let run = CallFromPspsArgs {
            parameters: Some(parameters.to_path_buf()),
            defaults: false,
            output: args.output.with_file_name(name),
            ..args.clone()
        };
        run_call_from_psps(&run).expect("the cohort calls");
        run.output
    };
    let first_samples_calls = |vcf: &Path| -> Vec<String> {
        comparable_lines_of(vcf)
            .0
            .iter()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').nth(9).expect("a column")[..3].to_owned())
            .collect()
    };
    let with = called(&fit.output, "with.vcf");
    let calls = first_samples_calls(&with);
    assert!(
        !calls.is_empty() && calls.iter().all(|it| it == "./."),
        "{calls:?}"
    );
    // The numbers in the run's log still say which file they were fitted with.
    let logged = crate::cli::calling_run::parameters_the_run_logged(&with, None);
    let section = read(&logged).autozygosity.expect("the section");
    assert_eq!(section.segments_file, segments_file);
    let calls = first_samples_calls(&called(&without.output, "without.vcf"));
    assert!(calls.iter().any(|it| it != "./."), "{calls:?}");
}
