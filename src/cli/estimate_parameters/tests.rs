//! `estimate-parameters` at the command line: what a person may type, what is refused before a
//! census is opened, and what the file it writes says about where its numbers came from.

use super::*;
use clap::Parser;
use std::path::Path;

use crate::cli::command_line::{Cli, PopVarCallerCommand};
use crate::cli::generate_psps::{GeneratePspsArgs, run_generate_psps};
use crate::cli::test_fixtures::{
    AVaryingCohort, a_varying_cohort_on_disk, a_varying_cohort_with_a_satellite_on_disk,
};
use crate::region_typing::segment_criteria::{
    DEFAULT_MAX_PERIOD, DEFAULT_MIN_PERIOD, DEFAULT_MIN_PURITY, MinCopies,
};
use crate::region_typing::{DEFAULT_MAX_STR_BUNDLE_LEN, DEFAULT_MAX_STR_LEN};

/// Parse an argument vector into this subcommand's arguments, refusing any other subcommand.
fn args_of(argv: &[&str]) -> EstimateParametersArgs {
    match Cli::parse_from(argv).cmd {
        PopVarCallerCommand::EstimateParameters(args) => args,
        other => panic!("expected estimate-parameters, got {other:?}"),
    }
}

/// The shortest run a person can type.
fn a_shortest_run() -> Vec<&'static str> {
    vec![
        "pvc",
        "estimate-parameters",
        "--reference",
        "ref.fa",
        "--psp",
        "zeta.psp",
        "--output",
        "cohort.parameters.toml",
    ]
}

/// **The varying fixture cohort**, walked, with its censuses beside its psps — which is the pair
/// this command is meant to be handed. The plain on-disk cohort has no repeat tract at all, so a
/// fit over it exercises only half of what this file records.
fn a_walked_cohort() -> (AVaryingCohort, PathBuf) {
    a_cohort_walked_asking_for(MinCopies::default())
}

/// The same, walked under a copy floor of the caller's choosing.
///
/// **What it is for: a cohort whose psps were not walked under this command's default flags.**
/// The fixture's repeat tract is ten copies of `GT`, so a walk asking for eleven leaves it
/// ordinary sequence, and a fit that rebuilt its selection under the default floors would keep
/// positions inside it that the censuses hold nothing at.
fn a_cohort_walked_asking_for(min_copies: MinCopies) -> (AVaryingCohort, PathBuf) {
    a_cohort_walked(min_copies, None)
}

/// The same again, with the ground the walk covered given as well.
///
/// **`regions` is what makes the cohort's ground different from the whole reference.** Every
/// other fixture here walks whole contigs, where *the ground the psps were walked over* and
/// *every base of the reference* are the same set of positions and no test can tell a command
/// that takes one from a command that takes the other.
fn a_cohort_walked(min_copies: MinCopies, regions: Option<&str>) -> (AVaryingCohort, PathBuf) {
    walked_into_psps(a_varying_cohort_on_disk(), min_copies, regions)
}

/// Any fixture cohort walked into psps, one a sample, in a `psps` directory beside it.
fn walked_into_psps(
    cohort: AVaryingCohort,
    min_copies: MinCopies,
    regions: Option<&str>,
) -> (AVaryingCohort, PathBuf) {
    let psps = walked_into(&cohort, "psps", false, false, min_copies, regions);
    (cohort, psps)
}

/// `cohort` walked into psps in the directory `directory` beside it, with `--call-satellites` and
/// `--generic-path-only` given or not; answers the directory.
fn walked_into(
    cohort: &AVaryingCohort,
    directory: &str,
    call_satellites: bool,
    generic_path_only: bool,
    min_copies: MinCopies,
    regions: Option<&str>,
) -> PathBuf {
    let psps = cohort.directory.path().join(directory);
    let regions = regions.map(|bed| {
        let path = cohort.directory.path().join("walked.bed");
        std::fs::write(&path, bed).expect("the scratch dir is ours");
        path
    });
    let walk = GeneratePspsArgs {
        call_satellites,
        generic_path_only,
        reference: cohort.reference.clone(),
        catalog: (!generic_path_only).then(|| cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        output_dir: psps.clone(),
        regions,
        force: false,
        min_copies,
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    };
    run_generate_psps(&walk).expect("the cohort walks into psps");
    psps
}

fn args_over(cohort: &AVaryingCohort, psps: &Path, output: PathBuf) -> EstimateParametersArgs {
    EstimateParametersArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: vec![psps.to_path_buf()],
        output,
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
    }
}

#[test]
fn the_subcommand_is_spelled_estimate_parameters() {
    let args = args_of(&a_shortest_run());
    assert_eq!(args.reference, PathBuf::from("ref.fa"));
    assert_eq!(args.psps, vec![PathBuf::from("zeta.psp")]);
    assert_eq!(args.output, PathBuf::from("cohort.parameters.toml"));
    assert!(
        Cli::try_parse_from(["pvc", SUBCOMMAND, "--help"])
            .expect_err("--help exits")
            .to_string()
            .contains(SUBCOMMAND),
        "the name this module records is the one clap answers to",
    );
}

/// **`--str-param-estimates-at-once` is refused, saying it was removed and why**, whatever value
/// it is given, and before anything is read.
///
/// It chose how many per-stratum likelihood tables the earlier repeat-tract fit held at once; the
/// penalised fit holds one class's table at a time, whatever the thread count. A script that still passes it must learn that, rather than be told
/// the option does not exist or have it silently ignored. It is hidden from `--help`.
#[test]
fn the_removed_strata_at_once_option_is_refused_saying_why() {
    for value in ["1", "4", "0"] {
        let mut asked = a_shortest_run();
        asked.extend(["--str-param-estimates-at-once", value]);
        let args = args_of(&asked);
        assert_eq!(args.str_param_estimates_at_once.as_deref(), Some(value));

        // **Before anything is read**: none of `ref.fa`, `zeta.psp` exists, so any other step
        // would fail with another error.
        let error = fit_and_assemble(&args).expect_err("the removed option is refused");
        assert!(
            matches!(error, EstimateParametersCliError::RemovedOption { .. }),
            "{error:?}"
        );
        let said = error.to_string();
        assert!(
            said.starts_with("--str-param-estimates-at-once was removed: "),
            "it names the option and says it was removed: {said}"
        );
        assert!(
            said.contains("holds one class's table of read counts at a time"),
            "and says why: {said}"
        );
        assert!(
            said.ends_with("run again without it"),
            "and what to do: {said}"
        );
    }

    assert_eq!(args_of(&a_shortest_run()).str_param_estimates_at_once, None);
    let help = Cli::try_parse_from(["pvc", SUBCOMMAND, "--help"])
        .expect_err("--help exits")
        .to_string();
    assert!(
        !help.contains("str-param-estimates-at-once"),
        "the removed option is not offered: {help}"
    );
}

/// **Contamination is off unless `--sequencing-batches` is given**, and the removed
/// `--skip-contamination` is refused saying why, before anything is read.
#[test]
fn contamination_is_estimated_only_for_declared_sequencing_batches() {
    let diploid = Ploidy::try_new(2).expect("two is a ploidy");
    assert_eq!(args_of(&a_shortest_run()).sequencing_batches, None);
    assert_eq!(
        ordinary_position_config(diploid, None).contamination_batches,
        None
    );

    let mut declaring = a_shortest_run();
    declaring.extend(["--sequencing-batches", "batches.tsv"]);
    assert_eq!(
        args_of(&declaring).sequencing_batches,
        Some(PathBuf::from("batches.tsv"))
    );
    let declared =
        DeclaredSampleBatches::parse("a\tx\nb\tx\n", &["a", "b", "c"]).expect("a good file");
    assert_eq!(
        ordinary_position_config(diploid, Some(&declared)).contamination_batches,
        Some(declared.for_the_fit()),
        "the declared batches reach the fit"
    );

    let mut skipping = a_shortest_run();
    skipping.push("--skip-contamination");
    let said = fit_and_assemble(&args_of(&skipping))
        .expect_err("the removed option is refused")
        .to_string();
    assert!(
        said.starts_with("--skip-contamination was removed: ")
            && said.contains("--sequencing-batches"),
        "{said}"
    );
    let help = Cli::try_parse_from(["pvc", SUBCOMMAND, "--help"])
        .expect_err("--help exits")
        .to_string();
    assert!(!help.contains("skip-contamination"), "{help}");
    assert!(help.contains("--sequencing-batches"), "{help}");
}

/// **A `--sequencing-batches` file that is not there is refused before any psp is opened** —
/// `zeta.psp` does not exist either, so any later step would fail with another error.
#[test]
fn a_missing_sequencing_batches_file_is_refused_before_the_psps_are_read() {
    let mut declaring = a_shortest_run();
    declaring.extend(["--sequencing-batches", "no/such/batches.tsv"]);
    let error = fit_and_assemble(&args_of(&declaring)).expect_err("refused");
    assert!(
        matches!(error, EstimateParametersCliError::SequencingBatches { .. }),
        "{error:?}"
    );
}

/// **The repeat-tract fit this command runs is the penalised fit, at production's settings**, and
/// the file it writes says so: every stratum fitted here carries its numbers as points on its
/// motif length's penalised curves, each inside the range of strata with reads and read off every
/// sample, and the file passes the validator a calling run applies.
#[test]
fn the_files_repeat_tract_rows_are_points_on_penalised_curves() {
    use crate::calling::parameters_file::{CurveReach, LevelSmoothing, ShareSmoothing};

    assert_eq!(
        repeat_tract_config(),
        crate::parameter_estimation::joint::ssr_fit::penalised_fit::PenalisedFitConfig::production(
        )
    );

    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let (file, _) = fit_and_assemble(&args_over(&cohort, &psps, output)).expect("the cohort fits");
    file.validate().expect("a calling run reads the file");

    let rows = &file.repeat_tracts.slippage_by_stratum_and_group;
    assert!(
        !rows.is_empty(),
        "the fixture's tract is fitted, so this test reads a row"
    );
    for row in rows {
        let at = (row.period, row.reference_repeats);
        assert!(
            matches!(
                row.share_of_reads_that_slip_origin.smoothing,
                LevelSmoothing::PenalisedCurve {
                    reach: CurveReach::InsideTheFittedRange,
                    ..
                }
            ),
            "{at:?}: {:?}",
            row.share_of_reads_that_slip_origin.smoothing
        );
        let shares = row
            .shorter_share_and_fall_off_origin
            .as_ref()
            .unwrap_or_else(|| panic!("{at:?}: a fitted stratum carries its shares' origin"));
        for smoothing in [&shares.shorter_share_smoothing, &shares.fall_off_smoothing] {
            assert!(
                matches!(
                    smoothing,
                    ShareSmoothing::PenalisedCurve {
                        reach: CurveReach::InsideTheFittedRange,
                        ..
                    }
                ),
                "{at:?}: {smoothing:?}"
            );
        }
        assert_eq!(row.samples_fitted_on, None, "{at:?}: every sample is read");
    }
}

/// **The command writes a parameters file from a cohort's own censuses.**
///
/// This is the first parameters file this tree produces from data. What it must say is where its
/// numbers came from — the reference, the samples, the read groups, and the census.
#[test]
fn it_writes_a_parameters_file_from_the_cohorts_censuses() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");

    let (file, samples) =
        fit_and_assemble(&args_over(&cohort, &psps, output)).expect("the cohort fits");

    assert_eq!(samples, 2, "one entry a sample");
    assert_eq!(file.fitted_from.samples.len(), 2);
    assert!(
        !file.fitted_from.read_groups.is_empty(),
        "the file names the run's read groups",
    );
    assert!(
        !file.fitted_from.census.terms.is_empty(),
        "and names the census these numbers were fitted from, term by term",
    );
    assert_eq!(file.ploidy, 2);
}

/// **The same cohort, fitted twice, writes the same bytes.**
///
/// A parameters file is what a calling run scores with, so two runs over one cohort that
/// disagreed would make the calls depend on which one was kept.
#[test]
fn one_cohort_fitted_twice_writes_the_same_file() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");

    let (first, _) =
        fit_and_assemble(&args_over(&cohort, &psps, output.clone())).expect("the cohort fits");
    let (again, _) = fit_and_assemble(&args_over(&cohort, &psps, output)).expect("and again");

    assert_eq!(
        first.to_toml(),
        again.to_toml(),
        "one cohort's parameters are one file",
    );
}

/// **`--start-from` fits from the file it names**: a run given its own cohort's file starts from
/// those numbers, runs one start, and writes the same SNP/indel numbers to within the fit's stopping
/// rule; a file without the `[snp_indel_fit]` table is refused, naming the table.
#[test]
fn a_run_started_from_an_earlier_file_fits_from_its_numbers() {
    let (cohort, psps) = a_walked_cohort();
    let earlier_path = cohort.directory.path().join("earlier.parameters.toml");
    let (earlier, _) = fit_and_assemble(&args_over(&cohort, &psps, earlier_path.clone()))
        .expect("the cohort fits");
    std::fs::write(&earlier_path, earlier.to_toml()).expect("the file is writable");

    let output = cohort.directory.path().join("cohort.parameters.toml");
    let (again, _) = fit_and_assemble(&EstimateParametersArgs {
        start_from: Some(earlier_path.clone()),
        ..args_over(&cohort, &psps, output.clone())
    })
    .expect("the cohort fits from the earlier file");
    // **What this pins is that the file's numbers reach the fit**: one run, fewer passes than the
    // fit from the starting points took. That it reaches the same maximum is the fit's own test
    // (`a_fit_from_an_earlier_fits_numbers_reaches_the_same_maximum`), which can compare
    // log-likelihoods; at two samples the mismapped share is too loosely determined for its value
    // to say anything, and moved by 1% between the two runs here.
    let passes = |file: &ParametersFile| -> Vec<(u32, String)> {
        file.fitted_from
            .snp_indel_fit_starts
            .as_ref()
            .expect("a fit records its starts")
            .iter()
            .map(|start| (start.passes, format!("{:?}", start.ended)))
            .collect()
    };
    let (before, after) = (passes(&earlier), passes(&again));
    assert_eq!(
        after.len(),
        1,
        "one run, from the earlier numbers: {after:?}"
    );
    assert!(after[0].1.contains("Converged"), "{after:?}");
    let before_total: u32 = before.iter().map(|(passes, _)| passes).sum();
    assert!(after[0].0 < before_total, "{after:?} against {before:?}");

    let mut without = earlier;
    without.snp_indel_fit = None;
    std::fs::write(&earlier_path, without.to_toml()).expect("the file is writable");
    let error = fit_and_assemble(&EstimateParametersArgs {
        start_from: Some(earlier_path),
        force: true,
        ..args_over(&cohort, &psps, output)
    })
    .expect_err("a file without the table is refused");
    assert!(
        matches!(&error, EstimateParametersCliError::StartFrom { why, .. } if why.contains("[snp_indel_fit]")),
        "{error}"
    );
}

/// **One cohort fitted from two orderings of its psps writes the same bytes, listing its samples
/// in name order** (spec `str_penalised_fit.md` §3 and §4.3; arch §2.4a).
///
/// The fit numbers samples and read groups in the order the cohort is held, and sums over them in
/// that numbering; floating-point addition is not associative, so a cohort held in the order its
/// psps were typed fits to a file that depends on how they were typed. On tomato2 the same four
/// psps in two orders gave two files whose inbreeding coefficients differed in the fourth figure.
///
/// **Three samples, so the two orders are a real permutation**: `two, s03, one` and `one, two,
/// s03` share no position, and neither is the name order `one, s03, two`. Before the fix the
/// files differ at least in their sample lists, so this fails without it.
#[test]
fn one_cohort_fitted_from_two_orderings_of_its_psps_writes_the_same_file() {
    use crate::cli::generate_psps::psp_path_for;
    use crate::cli::test_fixtures::a_larger_varying_cohort_with_sequencing_errors_on_disk;

    let (cohort, psps) = walked_into_psps(
        a_larger_varying_cohort_with_sequencing_errors_on_disk(1),
        MinCopies::default(),
        None,
    );
    let named = |order: &[&str]| -> EstimateParametersArgs {
        let mut args = args_over(&cohort, &psps, cohort.directory.path().join("out.toml"));
        args.psps = order
            .iter()
            .map(|sample| psp_path_for(&psps, sample))
            .collect();
        args
    };

    let (typed_one_way, _) =
        fit_and_assemble(&named(&["two", "s03", "one"])).expect("the cohort fits");
    let (typed_another, _) =
        fit_and_assemble(&named(&["one", "two", "s03"])).expect("and fits typed another way");

    assert_eq!(
        typed_one_way.to_toml(),
        typed_another.to_toml(),
        "one cohort's parameters are one file, however its psps were typed",
    );
    assert_eq!(
        typed_one_way.fitted_from.samples,
        vec!["one", "s03", "two"],
        "the samples are listed in name order",
    );
    // **The read-group table follows the samples**: its rows are numbered in the same order the
    // sample list is in, so a sort that moved the names and not the rows would show here.
    let rows: Vec<(u32, &str, &str)> = typed_one_way
        .fitted_from
        .read_groups
        .iter()
        .map(|row| {
            (
                row.read_group,
                row.sample.as_str(),
                row.declared_id.as_str(),
            )
        })
        .collect();
    assert_eq!(
        rows,
        vec![
            (0, "one", "rg-one-a"),
            (1, "one", "rg-one-b"),
            (2, "s03", "rg-s03"),
            (3, "two", "rg-two"),
        ],
    );
}

/// **A sample whose header lists its read groups out of ID order is fitted as if it listed them in
/// order**: the read-group rows run `rg-one-a` then `rg-one-b`, and the file's bytes are those of
/// the same cohort declared in order (spec `str_penalised_fit.md` §3; arch §2.4a).
///
/// The walk numbers a sample's read groups in its header's order, so the fixture here gives
/// `rg-one-b` the first number. Only the sort by declared ID, applied to each census before the
/// cohort is assembled, puts `rg-one-a` back at row 0; without it this test fails at the rows.
#[test]
fn read_groups_declared_out_of_id_order_fit_to_the_same_file() {
    use crate::cli::test_fixtures::{
        a_varying_cohort_declaring_read_groups_out_of_order_on_disk,
        a_varying_cohort_with_sequencing_errors_on_disk,
    };

    let fitted_from = |cohort: AVaryingCohort| {
        let (cohort, psps) = walked_into_psps(cohort, MinCopies::default(), None);
        let output = cohort.directory.path().join("out.toml");
        fit_and_assemble(&args_over(&cohort, &psps, output))
            .expect("the cohort fits")
            .0
    };
    let mut out_of_order =
        fitted_from(a_varying_cohort_declaring_read_groups_out_of_order_on_disk());
    let in_order = fitted_from(a_varying_cohort_with_sequencing_errors_on_disk());

    let rows: Vec<(u32, &str, &str)> = out_of_order
        .fitted_from
        .read_groups
        .iter()
        .map(|row| {
            (
                row.read_group,
                row.sample.as_str(),
                row.declared_id.as_str(),
            )
        })
        .collect();
    assert_eq!(
        rows,
        vec![
            (0, "one", "rg-one-a"),
            (1, "one", "rg-one-b"),
            (2, "two", "rg-two"),
        ],
        "a sample's read groups are numbered in the order of their declared IDs",
    );
    // **`[misplacement]` names a read group by its index in its psp's header** (plan §4.1), which
    // is the one thing the two headers change: renamed back to the in-order header's indices, the
    // rows are the same. They differ between `one`'s two read groups since the census sites went
    // through the first pass's site test (plan §5.11): the fixture puts every alternative read of
    // `one`'s site in `rg-one-a`, so `rg-one-b`, scored alone, loses it.
    let in_the_order_of_ids = |header_index: u32| 1 - header_index;
    if let Some(section) = out_of_order.misplacement.as_mut() {
        for row in &mut section.read_groups {
            if row.sample == "one" {
                row.read_group = in_the_order_of_ids(row.read_group);
            }
        }
        for row in &mut section.classes {
            if row.sample == "one" {
                row.read_group = in_the_order_of_ids(row.read_group);
            }
        }
        section
            .read_groups
            .sort_by(|a, b| (&a.sample, a.read_group).cmp(&(&b.sample, b.read_group)));
    }
    assert_eq!(
        out_of_order.to_toml(),
        in_order.to_toml(),
        "one sample's header listing its read groups in two orders gives one file, the \
         [misplacement] rows renamed to the same header indices",
    );
}

/// **A cohort walked under criteria this command cannot be told is fitted all the same** (spec
/// §6).
///
/// The psps here were walked asking for eleven motif copies where the default is six at period 2,
/// and this command has no flag that says so — there is nothing to type and nothing to get wrong.
/// Before the criteria were read from the psps' headers, the same run needed
/// `--min-copies 11,11,11,11,11,11` and refused the cohort without it.
///
/// **It asserts the file differs from the default walk's**, because *it fitted something* is
/// satisfied by a fit that quietly used the defaults: the two walks type the fixture's tract two
/// different ways — a tract for one, ordinary sequence for the other — so two files that matched
/// would mean the walk's criteria never reached the arithmetic.
#[test]
fn a_cohort_walked_under_other_criteria_is_fitted_without_being_told_them() {
    let (cohort, psps) = a_cohort_walked_asking_for(MinCopies::uniform(11));
    let output = cohort.directory.path().join("cohort.parameters.toml");

    let (from_those_psps, samples) = fit_and_assemble(&args_over(&cohort, &psps, output))
        .expect("the criteria are read from the psps, so the default flags are no disagreement");

    assert_eq!(samples, 2, "one entry a sample");
    let (default_cohort, default_psps) = a_walked_cohort();
    let (from_a_default_walk, _) = fit_and_assemble(&args_over(
        &default_cohort,
        &default_psps,
        default_cohort
            .directory
            .path()
            .join("cohort.parameters.toml"),
    ))
    .expect("the default walk fits too");
    assert_ne!(
        from_those_psps.to_toml(),
        from_a_default_walk.to_toml(),
        "the two walks type the fixture's tract differently, so their fits cannot agree",
    );
}

/// **`--catalog` names the file that is read**, and not the one beside the reference.
///
/// The two are the same file in every other test here — the fixture's catalog is written to
/// `ref.fa.repeats.parquet`, which is exactly where a run looks when it is told nothing — so
/// nothing else in this file can tell a command that honours the flag from one that ignores it.
/// A person keeping catalogs in one directory and references in another (this project's own
/// tomato benchmark does, because the reference is on a read-only mount) is the ordinary case.
#[test]
fn the_catalog_flag_names_the_file_that_is_read() {
    let (cohort, psps) = a_walked_cohort();
    let elsewhere = cohort.directory.path().join("catalogs");
    std::fs::create_dir(&elsewhere).expect("the scratch dir is ours");
    let moved = elsewhere.join("the-only-catalog.parquet");
    std::fs::rename(&cohort.catalog, &moved).expect("the catalog moves");

    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output);
    args.catalog = Some(moved);

    let (from_where_it_was_moved_to, samples) =
        fit_and_assemble(&args).expect("the catalog it was pointed at is the one it reads");

    assert_eq!(samples, 2, "one entry a sample");
    let (beside_the_reference, psps_beside_it) = a_walked_cohort();
    let (from_the_sibling_path, _) = fit_and_assemble(&args_over(
        &beside_the_reference,
        &psps_beside_it,
        beside_the_reference
            .directory
            .path()
            .join("cohort.parameters.toml"),
    ))
    .expect("and the same cohort fits with its catalog left where a run looks by default");
    assert_eq!(
        from_where_it_was_moved_to.to_toml(),
        from_the_sibling_path.to_toml(),
        "one catalog read from two paths is one answer",
    );
}

/// **The selection is rebuilt over the ground the psps were walked on, not over the reference.**
///
/// This cohort is walked over the first 400 bases of a 600-base contig and fitted with no
/// `--regions` at all — which is every real run of this command, since it has no such flag: the
/// ground comes from the psp headers (spec §5.3, §6).
///
/// **Why it is worth its own fixture.** A fit that took every base of the reference does not fail
/// loudly: it rebuilds a plausible selection that keeps positions in the 200 bases nobody walked,
/// where the censuses hold nothing, and what the user sees is the cohort refused as *built under
/// another selection* — if the digest notices at all. Every other cohort in this file is walked
/// whole, so this is the only test here that can tell the two apart.
#[test]
fn the_selection_is_rebuilt_over_the_ground_the_psps_were_walked_on() {
    // `VARYING_CONTIG` is `("chrV", 600)`, and the fixture's repeat tract sits at 200..220, so
    // the walked part holds the tract and the unwalked part does not.
    let (cohort, psps) = a_cohort_walked(MinCopies::default(), Some("chrV\t0\t400\n"));
    let output = cohort.directory.path().join("cohort.parameters.toml");

    let (file, samples) = fit_and_assemble(&args_over(&cohort, &psps, output))
        .expect("the ground comes from the psps, so a partial walk fits");

    assert_eq!(samples, 2, "one entry a sample");
    assert!(
        !file.fitted_from.census.terms.is_empty(),
        "and the fit had evidence to fit from",
    );
}

/// **A catalog the psps were not walked with is refused as that, before a segment is cut** (spec
/// §6's check: a census built under other settings is refused, naming the setting).
///
/// The catalog built here is on the cohort's own reference and holds tracts of twenty copies and
/// up, where the psps' was built at the default floors — the same assembly, another file.
///
/// **How the order is shown.** Cut with the psps' criteria, which ask for six copies at period 2,
/// this catalog cannot serve them — the rows are not in it — so a run that cut segments before
/// comparing headers is refused as a catalog too coarse for its criteria: true, and no help to a
/// person whose fault is which file they named.
///
/// **And no flag to move is named, nor a census to regenerate.** The criteria came out of the
/// psps, so what this command line can change is which catalog it points at; and a census
/// regenerated against this catalog would be refused again by the next fit with the right one.
#[test]
fn a_catalog_the_psps_were_not_walked_with_is_refused_before_segments_are_cut() {
    use crate::reference_info::{ReferenceSource, read_reference_info_observing};
    use crate::region_typing::segment_criteria::SsrSegmentCriteria;
    use crate::repeat_catalog::RepeatCatalogBuilder;
    use crate::repeat_catalog::StrRepeatCriteria;
    use crate::tandem_repeat::ScanParams;

    let (cohort, psps) = a_walked_cohort();
    let coarse = cohort
        .directory
        .path()
        .join("twenty-copies.repeats.parquet");
    let mut builder = RepeatCatalogBuilder::create(
        &coarse,
        StrRepeatCriteria {
            classification: SsrSegmentCriteria {
                min_copies: MinCopies::uniform(20),
                ..StrRepeatCriteria::default().classification
            },
            ..StrRepeatCriteria::default()
        },
        ScanParams {
            match_reward: 2,
            mismatch_penalty: 7,
            min_copies: 20,
        },
    )
    .expect("a catalog to build into");
    let reference_info = read_reference_info_observing(
        ReferenceSource::Fasta {
            fasta: cohort.reference.clone(),
            fai: None,
        },
        &mut builder,
    )
    .expect("the reference reads");
    builder.finish(&reference_info).expect("the catalog writes");

    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output);
    args.catalog = Some(coarse.clone());

    let error = fit_and_assemble(&args).expect_err("the psps were walked with another catalog");

    assert!(
        matches!(
            &error,
            EstimateParametersCliError::WalkedWithAnotherCatalog { path, .. } if path == &coarse
        ),
        "the catalog is compared with the psps' before it is cut, and got: {error:?}",
    );
    let rendered = crate::error_render::format_error_chain(&error);
    assert!(
        rendered.contains("it was built under other repeat criteria"),
        "and what about it is not theirs: {rendered}",
    );
    assert!(
        rendered.contains("run this fit again with --catalog naming the one they were"),
        "and what to do: {rendered}",
    );
    assert!(
        !rendered.contains("--min-copies") && !rendered.contains(THE_COMMAND_THAT_REWRITES_A_PSP),
        "no flag on this command line can move the criteria, and regenerating fixes nothing: \
         {rendered}",
    );
}

/// **A reference the psps were not walked against is refused as that, before the selection is
/// rebuilt** (spec §6's check, as for the catalog above).
///
/// The reference here is the cohort's own with its first base changed, so its one contig has the
/// psps' name and length and only its bases differ — what a person meets when two builds of an
/// assembly share their contig names.
///
/// **How the order is shown: the catalog is the psps' own**, built on the right reference. A run
/// that opened the catalog before comparing the reference with the psps would be refused as a
/// catalog built on another reference, blaming the one file that is right; one that reached the
/// comparison of recorded settings would name every census as stale and tell the person to
/// regenerate them against the wrong reference.
#[test]
fn a_reference_the_psps_were_not_walked_against_is_refused_before_the_selection_is_rebuilt() {
    use crate::cli::test_fixtures::{VARYING_CONTIG, the_varying_cohorts_reference};

    let (cohort, psps) = a_walked_cohort();
    let mut bases = the_varying_cohorts_reference();
    bases[0] = match bases[0] {
        b'A' => b'C',
        _ => b'A',
    };
    let another = cohort.directory.path().join("another-build.fa");
    std::fs::write(
        &another,
        format!(
            ">{}\n{}\n",
            VARYING_CONTIG.0,
            std::str::from_utf8(&bases).expect("ACGT is text")
        ),
    )
    .expect("the scratch dir is ours");
    let mut args = args_over(&cohort, &psps, cohort.directory.path().join("out.toml"));
    args.reference = another.clone();

    let error =
        fit_and_assemble(&args).expect_err("the psps were walked against another reference");

    assert!(
        matches!(
            &error,
            EstimateParametersCliError::WalkedAgainstAnotherReference { path, .. } if path == &another
        ),
        "the reference is compared with the psps before the catalog is opened, and got: {error:?}",
    );
    let rendered = crate::error_render::format_error_chain(&error);
    assert!(
        rendered.contains(
            "they name ref.fa, so run this fit again with that one, which regenerates nothing"
        ),
        "what to do, and which file to do it with — the psps' headers name it: {rendered}",
    );
    assert!(
        rendered.contains("the psp for sample one was written against a different reference"),
        "and which psp says so, and how: {rendered}",
    );
    assert!(
        !rendered.contains(THE_COMMAND_THAT_REWRITES_A_PSP),
        "regenerating against the wrong reference fixes nothing: {rendered}",
    );
}

/// **A stated coefficient overrides the fitted one and is recorded as supplied.**
///
/// The override is the owner's ruling of 2026-08-27 — a user who knows how their material was
/// bred knows it whatever the cohort size — and the warrant is what keeps it honest: a file that
/// reported a declared value as fitted would make a run's own assumption look like a measurement.
/// **The cohort here has two samples and its fit does produce coefficients**, so this pins the
/// precedence and not merely the absence of a fit.
#[test]
fn a_stated_inbreeding_coefficient_overrides_the_fit_and_is_recorded_as_supplied() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output);
    args.inbreeding = Some(0.25);

    let (file, _) = fit_and_assemble(&args).expect("the cohort fits");

    assert!(!file.inbreeding.by_sample.is_empty(), "one row a sample");
    for row in &file.inbreeding.by_sample {
        assert_eq!(row.inbreeding_coefficient.value, 0.25);
        assert_eq!(
            row.inbreeding_coefficient.warrant,
            crate::calling::parameters_file::Warrant::Supplied,
            "a declared coefficient is supplied, never fitted",
        );
    }
}

/// **With nothing stated, the file carries what the fit measured, marked `fitted_here`.**
///
/// This is the whole point of writing the coefficient into the parameters file: the calling
/// commands take no flag for it, so a coefficient the fit measured reaches a run only if it is
/// written here. Before 2026-09-11 the command declared zero on every row and threw the fit's own
/// number away.
///
/// **What pins that is the warrant and the observation count, not the value** — and it is worth
/// saying which, because this fixture's two samples are not inbred and their fitted homozygote
/// excess comes back at about 3 × 10⁻¹⁰. So an assertion on the number would pass against a
/// hard-coded zero and prove nothing.
///
/// The observation count is the second, independent discriminator: the writer leaves it out of the
/// file for a `supplied` or `defaulted` value on purpose — *"a zero count would claim a
/// measurement over no genome"* (`from_run_parameters`'s `warranted_value`) — so
/// `observations = { covered_positions = … }` can only have come from a fitted estimate.
#[test]
fn with_nothing_stated_the_fits_own_coefficient_is_written_and_marked_fitted() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let args = args_over(&cohort, &psps, output);
    assert!(
        args.inbreeding.is_none(),
        "the fixture must state nothing for this test to be about the fitted rung",
    );

    let (file, _) = fit_and_assemble(&args).expect("the cohort fits");

    assert!(!file.inbreeding.by_sample.is_empty(), "one row a sample");
    for row in &file.inbreeding.by_sample {
        assert_eq!(
            row.inbreeding_coefficient.warrant,
            crate::calling::parameters_file::Warrant::FittedHere,
            "two samples identify a homozygote excess, so it is fitted here: {:?}",
            row,
        );
        assert!(
            (0.0..1.0).contains(&row.inbreeding_coefficient.value),
            "a coefficient is a fraction below one: {:?}",
            row,
        );
        assert!(
            row.inbreeding_coefficient.observations.is_some(),
            "a fitted coefficient says how much data stood behind it, in its own unit: {:?}",
            row,
        );
    }
}

/// **An output already there is refused before a census is opened**, so a run that cannot write
/// its answer does not spend the fit finding out.
#[test]
fn an_output_already_there_is_refused_before_anything_is_fitted() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    std::fs::write(&output, b"somebody's file").expect("the scratch dir is ours");

    let error = fit_and_assemble(&args_over(&cohort, &psps, output.clone()))
        .expect_err("the output is already there");

    assert!(
        matches!(&error, EstimateParametersCliError::OutputAlreadyThere { path } if path == &output),
        "{error:?}",
    );
    assert_eq!(
        std::fs::read(&output).expect("still there"),
        b"somebody's file",
        "and nothing was written over it",
    );
}

/// **A ploidy of zero is refused by name**, rather than reaching the fit as a genome with no
/// copies.
#[test]
fn a_ploidy_of_zero_is_refused() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output);
    args.ploidy = 0;

    let error = fit_and_assemble(&args).expect_err("zero copies is not a genome");

    assert!(
        matches!(&error, EstimateParametersCliError::NotAValue { what, .. } if *what == "--ploidy"),
        "{error:?}",
    );
}

/// **A ploidy other than 2 is refused before the fit**, by its own error naming `--defaults`,
/// rather than after every psp has been read.
#[test]
fn a_ploidy_other_than_two_is_refused() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output);
    args.ploidy = 4;

    let error = fit_and_assemble(&args).expect_err("the fit is diploid only");

    assert!(
        matches!(&error, EstimateParametersCliError::NotDiploid { ploidy: 4 }),
        "{error:?}",
    );
    assert!(error.to_string().contains("--defaults"), "{error}");
}

/// **A directory of psps is expanded in name order**, so two runs naming one directory read the
/// same cohort in the same order however the filesystem answers.
#[test]
fn a_directory_contributes_every_psp_inside_it() {
    let (cohort, psps) = a_walked_cohort();
    let args = args_over(&cohort, &psps, cohort.directory.path().join("out.toml"));

    let expanded = psps_named_by(&args).expect("the directory lists");

    assert_eq!(expanded.len(), 2, "one psp a sample, and nothing else");
    assert!(
        expanded
            .iter()
            .all(|path| path.extension().is_some_and(|it| it == "psp")),
        "and nothing that is not a psp: {expanded:?}",
    );
    assert!(
        expanded.windows(2).all(|pair| pair[0] <= pair[1]),
        "sorted by name: {expanded:?}",
    );
}

/// **The command the report names is one a person can run, and it is the repair**: writing the
/// psp again from the sample's alignments. This parses the line the report prints, with its
/// placeholders filled, so a report that sent somebody after a word the binary does not know
/// fails here.
#[test]
fn the_report_names_the_command_that_writes_a_psp_again() {
    let parsed = Cli::try_parse_from([
        "pvc",
        THE_COMMAND_THAT_REWRITES_A_PSP,
        "--reference",
        "ref.fa",
        "--alignment",
        "zeta.bam",
        "--output-dir",
        "psps",
        "--force",
    ])
    .expect("the command this report prints is one clap answers to");

    assert!(
        matches!(parsed.cmd, PopVarCallerCommand::GeneratePsps(_)),
        "and it is the repair rather than another subcommand: {:?}",
        parsed.cmd,
    );
}

/// **`--call-satellites` changes nothing in the fit** (`command_line.md` §4.4.1): satellites never
/// fed it. One cohort with a satellite, walked once without the option and once with it, fits to
/// one file. What the two walks differ in is satellite ground, which the census does not sample —
/// it draws its positions from the catalog's own ordinary sequence — so a census that started
/// counting it, or a stutter fit that started seeing it, would move this.
///
/// **Except `[misplacement]`** (`read_stray_floor_in_census.md` §4): a deep sample's site sample
/// is gathered from every locus its psp stores, the first pass's own ground, so a walk that
/// stores the satellite keeps the satellite's sites too — here sample `two`'s substitution, which
/// falls inside it. That section is compared on its own: the same rows, with no fewer sites.
#[test]
fn psps_written_with_call_satellites_fit_to_the_same_file_as_without() {
    let cohort = a_varying_cohort_with_a_satellite_on_disk();
    let by_default = walked_into(&cohort, "default", false, false, MinCopies::default(), None);
    let calling_satellites = walked_into(
        &cohort,
        "satellites",
        true,
        false,
        MinCopies::default(),
        None,
    );
    let output = cohort.directory.path().join("cohort.parameters.toml");

    let (from_default, _) = fit_and_assemble(&args_over(&cohort, &by_default, output.clone()))
        .expect("the default psps fit");
    let (from_satellites, _) = fit_and_assemble(&args_over(&cohort, &calling_satellites, output))
        .expect("the --call-satellites psps fit");

    let rows = |file: &ParametersFile| {
        file.misplacement
            .as_ref()
            .expect("both samples are deep")
            .read_groups
            .iter()
            .map(|row| (row.sample.clone(), row.read_group, row.sites))
            .collect::<Vec<_>>()
    };
    let (by_default_rows, with_satellites_rows) = (rows(&from_default), rows(&from_satellites));
    assert_eq!(by_default_rows.len(), with_satellites_rows.len());
    for (without, with) in by_default_rows.iter().zip(&with_satellites_rows) {
        assert_eq!((&without.0, without.1), (&with.0, with.1));
        assert!(with.2 >= without.2, "{without:?} against {with:?}");
    }
    let without_the_section = |mut file: ParametersFile| {
        file.misplacement = None;
        file.to_toml()
    };
    assert_eq!(
        without_the_section(from_default),
        without_the_section(from_satellites)
    );
}

/// **Psps written with `--generic-path-only` fit to a file with an empty stutter section, and no
/// catalog is read for them** (`command_line.md` §4.4.1, plan `call_satellites.md` decision A).
///
/// The catalog file is deleted before the walk, so a step that still reached for it fails here.
/// There is no repeat tract to fit stutter from, so every repeat-tract table is empty; the run
/// asked no catalog anything, so the file records no routing; and a calling run reads the file.
/// A `--catalog` named for such psps is refused rather than read.
#[test]
fn generic_path_only_psps_fit_to_an_empty_stutter_section_without_a_catalog() {
    let cohort = a_varying_cohort_on_disk();
    std::fs::remove_file(&cohort.catalog).expect("the fixture wrote a catalog");
    let psps = walked_into(&cohort, "psps", false, true, MinCopies::default(), None);
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let mut args = args_over(&cohort, &psps, output.clone());
    args.catalog = None;

    let (file, _) = fit_and_assemble(&args).expect("the cohort fits with no catalog on disk");

    let tracts = &file.repeat_tracts;
    assert!(tracts.slippage_by_stratum_and_group.is_empty());
    assert!(tracts.allele_length_variation_by_stratum.is_empty());
    assert!(tracts.allele_length_variation_by_period.is_empty());
    assert!(tracts.substitution_rate_by_stratum.is_empty());
    assert!(
        file.repeat_routing.is_none(),
        "no catalog was asked anything"
    );
    let read_back = ParametersFile::from_toml(&file.to_toml()).expect("a calling run reads it");
    assert_eq!(
        read_back.repeat_tracts.slippage_by_stratum_and_group.len(),
        0
    );

    let mut named = args_over(&cohort, &psps, output);
    named.catalog = Some(cohort.catalog.clone());
    let refused = fit_and_assemble(&named).expect_err("a catalog these psps never read");
    let mut chain = refused.to_string();
    let mut source = std::error::Error::source(&refused);
    while let Some(cause) = source {
        chain.push_str(": ");
        chain.push_str(&cause.to_string());
        source = cause.source();
    }
    assert!(
        chain.contains("--generic-path-only"),
        "the refusal says why: {chain}"
    );
}

/// **A file its own reader refuses comes back as `RefusedByItsOwnReader`**, carrying the
/// validator's refusal as its source, and a file the reader accepts comes back unchanged.
///
/// The wrapping is what tells a person the refusal is a bug in this build and not something they
/// typed. A format version of zero is refused by every build, so it stands in for any mismatch
/// between the writer and the validator.
#[test]
fn a_file_its_own_reader_refuses_is_refused_as_such() {
    use crate::calling::parameters_file::ParametersFileError;
    use crate::calling::parameters_file::tests::a_file_using_every_shape;

    let accepted = a_file_using_every_shape();
    assert_eq!(
        a_file_the_next_run_can_read(accepted.clone()).expect("the fixture is a usable file"),
        accepted
    );

    let mut refused = a_file_using_every_shape();
    refused.format_version = 0;
    let error = a_file_the_next_run_can_read(refused).expect_err("version 0 is refused");
    let EstimateParametersCliError::RefusedByItsOwnReader { source } = &error else {
        panic!("refused as a file its own reader refuses, not as {error:?}");
    };
    assert!(
        matches!(**source, ParametersFileError::Meaningless { ref field, .. } if field == "format_version"),
        "the validator's refusal names the field: {source}"
    );
}

/// **A `--sequencing-batches` file reaches the parameters file as a declared batching**, one
/// batch a sample, and a calling run's reader accepts it. The fixture's two samples are too few
/// for any marker, so no fraction is fitted here; the module's own tests fit them.
#[test]
fn declared_sequencing_batches_are_written_to_the_parameters_file() {
    let (cohort, psps) = a_walked_cohort();
    let output = cohort.directory.path().join("cohort.parameters.toml");
    let (plain, _) =
        fit_and_assemble(&args_over(&cohort, &psps, output.clone())).expect("the cohort fits");
    assert!(
        !plain.sequencing_batches.batching_was_declared,
        "without the file, one batch holding everything, marked as assumed"
    );
    assert!(plain.contamination.is_none(), "and no contamination table");

    let samples = plain.fitted_from.samples.clone();
    assert_eq!(samples.len(), 2);
    let batches = cohort.directory.path().join("batches.tsv");
    std::fs::write(
        &batches,
        format!(
            "# one run\n{}\tplate1\n{}\tplate1\n",
            samples[0], samples[1]
        ),
    )
    .expect("the scratch directory is writable");
    let mut args = args_over(&cohort, &psps, output);
    args.sequencing_batches = Some(batches.clone());
    let (file, _) = fit_and_assemble(&args).expect("the cohort fits");
    assert!(file.sequencing_batches.batching_was_declared);
    assert!(
        file.sequencing_batches
            .by_sample
            .iter()
            .all(|row| row.batch == 0),
        "both samples in the one declared batch"
    );
    file.validate().expect("a calling run's reader accepts it");

    std::fs::write(
        &batches,
        format!("{}\tplate1\nnobody\tplate1\n", samples[0]),
    )
    .expect("the scratch directory is writable");
    let said = fit_and_assemble(&args)
        .expect_err("a sample the run does not have is refused")
        .to_string();
    assert!(
        said.contains("`nobody`") && said.contains("line 2"),
        "{said}"
    );
}

/// **The deep sample's read groups get `estimate_parameters` rows and the shallow sample none**
/// (`read_stray_floor_in_census.md` §4.5): sample `one` read every 5 bases (about 18 reads a
/// position, two read groups) beside sample `two` read every 20 (five reads a position). The rows
/// are in sample-name and header order, each carrying the sample's `E[1 − p]` and its position
/// count, and a calling run's reader accepts the file.
///
/// **What it does not show**: the floor. The fixture's only site in `one` is a heterozygote, so
/// each read group's top class holds too few reads for one and the rows say `no_floor`; the fit's
/// arithmetic is shown by the census-codec and `E[1 − p]` tests. **Nor a cohort walked without the
/// read-stray model**: `PVC_READ_STRAY` is read once a process, so a test cannot walk one beside
/// this; its censuses keep no sites, and `section_from_the_census` then gives no section, as a
/// cohort with no deep sample does.
#[test]
fn a_deep_samples_read_groups_get_rows_and_a_shallow_samples_none() {
    use crate::calling::parameters_file::FITTED_BY_ESTIMATE_PARAMETERS;
    use crate::cli::test_fixtures::{
        a_shallow_varying_cohort_with_sequencing_errors_on_disk,
        a_varying_cohort_with_sequencing_errors_on_disk,
    };
    let deep = a_varying_cohort_with_sequencing_errors_on_disk();
    let shallow = a_shallow_varying_cohort_with_sequencing_errors_on_disk();
    let mixed = AVaryingCohort {
        reference: deep.reference.clone(),
        catalog: deep.catalog.clone(),
        alignments: vec![deep.alignments[0].clone(), shallow.alignments[1].clone()],
        samples: deep.samples.clone(),
        directory: tempfile::tempdir().expect("a temporary directory"),
        _files: Vec::new(),
    };
    let psps = walked_into(&mixed, "psps", false, false, MinCopies::default(), None);
    let output = mixed.directory.path().join("cohort.parameters.toml");
    let (file, _) = fit_and_assemble(&args_over(&mixed, &psps, output)).expect("the cohort fits");

    let section = file
        .misplacement
        .as_ref()
        .expect("a deep sample gets a [misplacement] section");
    let rows: Vec<(&str, u32)> = section
        .read_groups
        .iter()
        .map(|row| (row.sample.as_str(), row.read_group))
        .collect();
    assert_eq!(rows, vec![("one", 0), ("one", 1)], "{section:#?}");
    for row in &section.read_groups {
        assert_eq!(row.fitted_by, FITTED_BY_ESTIMATE_PARAMETERS);
        assert!(matches!(row.fitted_from.as_str(), "own_reads" | "no_floor"));
        assert!(row.expected_reference_in_foreign.is_some());
        assert!(row.reference_in_foreign_positions.is_some());
    }
    // **The census sites go through the first pass's site test one read group at a time** (plan
    // §5.11). The fixture gives every alternative read of `one`'s heterozygous site to
    // `rg-one-a` and every reference read to `rg-one-b`, so `rg-one-a` keeps the site and
    // `rg-one-b`, which shows no alternative read there, loses it.
    assert!(section.read_groups[0].sites > 0, "rg-one-a keeps the site");
    assert_eq!(
        section.read_groups[1].sites, 0,
        "rg-one-b, scored alone, loses it"
    );
    file.validate().expect("a calling run's reader accepts it");
}

/// **A psp says the lowest MAPQ its walk admitted, and the misplacement fit reads it from there**
/// (review 2026-12-23): a walk under the default read filter gives 20 for every sample, which is
/// where the bands of ten a table is fitted by start
/// ([`MapqSpan`](crate::parameter_estimation::misplacement_table::MapqSpan)). Read from the
/// environment instead, `estimate-parameters` would need the switch the walk was run with.
#[test]
fn the_lowest_mapq_a_walk_admitted_is_read_from_its_psp() {
    use crate::bam::alignment_input::DEFAULT_MIN_MAPQ;
    use crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk;
    let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let psps = walked_into(&cohort, "psps", false, false, MinCopies::default(), None);
    let mut paths: Vec<PathBuf> = std::fs::read_dir(&psps)
        .expect("the walk wrote the directory")
        .map(|entry| entry.expect("a directory entry").path())
        .filter(|path| path.extension().is_some_and(|extension| extension == "psp"))
        .collect();
    paths.sort();
    let opened = OpenPspCohort::open(&paths).expect("the psps open as one cohort");
    let shapes = opened.misplacement_shapes();
    assert_eq!(shapes.len(), 2);
    for shape in &shapes {
        assert_eq!(shape.lowest_mapq, DEFAULT_MIN_MAPQ);
        assert_eq!(shape.mapqs_of(0).lowest, DEFAULT_MIN_MAPQ);
        assert_eq!(shape.mapqs_of(0).top, shape.read_groups[0].1.top_mapq);
    }
}
