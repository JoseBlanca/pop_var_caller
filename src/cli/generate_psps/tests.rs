//! The walk stage's command surface: what a person may type, what is refused before a read
//! is decoded, and what the files it writes say about themselves.

use super::*;
use clap::Parser;

use crate::cli::command_line::{Cli, PopVarCallerCommand};
use crate::parameter_estimation::joint::census_file::{CensusFile, decode_census};
use crate::psp::PspReader;
use crate::repeat_catalog::StrRepeatCriteria;

/// Parse an argument vector into this subcommand's arguments, refusing any other subcommand.
fn args_of(argv: &[&str]) -> GeneratePspsArgs {
    match Cli::parse_from(argv).cmd {
        PopVarCallerCommand::GeneratePsps(args) => args,
        other => panic!("expected generate-psps, got {other:?}"),
    }
}

fn refusal_of(argv: &[&str]) -> clap::Error {
    Cli::try_parse_from(argv).expect_err("this argument vector must be refused")
}

/// The shortest walk a person can type.
fn a_walk() -> Vec<&'static str> {
    vec![
        "pvc",
        "generate-psps",
        "--reference",
        "ref.fa",
        "--alignment",
        "a.bam",
        "--output-dir",
        "psps",
    ]
}

#[test]
fn the_subcommand_is_spelled_generate_psps() {
    let args = args_of(&a_walk());
    assert_eq!(args.reference, PathBuf::from("ref.fa"));
    assert_eq!(args.output_dir, PathBuf::from("psps"));
}

/// **The alignment flag repeats and keeps the order it was given**, because the order the
/// samples are first seen in is the order their psps are written.
#[test]
fn the_alignment_flag_repeats_and_keeps_the_order_it_was_given() {
    let mut argv = vec![
        "pvc",
        "generate-psps",
        "--reference",
        "ref.fa",
        "--output-dir",
        "psps",
    ];
    for file in ["zeta.bam", "alpha.bam", "beta.bam"] {
        argv.extend(["--alignment", file]);
    }
    let args = args_of(&argv);

    assert_eq!(
        args.alignments,
        vec![
            PathBuf::from("zeta.bam"),
            PathBuf::from("alpha.bam"),
            PathBuf::from("beta.bam"),
        ],
    );
}

/// A walk with no alignment file has nothing to do and is refused by clap.
#[test]
fn a_walk_with_no_alignment_is_refused() {
    let refused = refusal_of(&[
        "pvc",
        "generate-psps",
        "--reference",
        "ref.fa",
        "--output-dir",
        "psps",
    ]);
    assert_eq!(
        refused.kind(),
        clap::error::ErrorKind::MissingRequiredArgument
    );
}

/// **The catalog defaults to the file `repeat-catalog` writes beside the reference**, the
/// same default direct mode takes, so the two modes read one file without being told twice.
#[test]
fn the_catalog_and_the_ground_have_defaults_a_person_need_not_type() {
    let args = args_of(&a_walk());

    assert!(args.catalog.is_none());
    assert!(args.regions.is_none());
    assert_eq!(
        ground_request(&args).catalog_path(),
        PathBuf::from("ref.fa.repeats.parquet"),
    );
}

/// **The routing defaults are ng's calling floors, not the catalog's storage floors** — the
/// same values direct mode routes with. A drift between the two commands' `default_value`s
/// would give one mode more repeat ground than the other over one catalog, and every psp
/// would then be refused by a calling run for disagreeing about the criteria (spec §6.2).
#[test]
fn the_routing_defaults_are_the_same_as_direct_modes() {
    let args = args_of(&a_walk());
    let asked = run_ground::routing_criteria(&ground_request(&args).routing)
        .expect("the defaults make a range");

    assert_ne!(
        asked,
        StrRepeatCriteria::default(),
        "the run's floors are its own, not the file's storage floors",
    );

    let direct = match Cli::parse_from([
        "pvc",
        "call-from-alignments",
        "--reference",
        "ref.fa",
        "--alignment",
        "a.bam",
        "--output",
        "calls.vcf",
        "--defaults",
    ])
    .cmd
    {
        PopVarCallerCommand::CallFromAlignments(args) => args,
        other => panic!("expected call-from-alignments, got {other:?}"),
    };
    // **The whole criteria struct, not a tuple of the axes someone remembered.** An earlier
    // draft compared four of the five and left `min_purity` out, and a mutation moving that
    // one default alone passed the suite — so the comparison is against the value direct
    // mode's own defaults produce, which cannot go stale as axes are added.
    let direct_routing = run_ground::RepeatRouting {
        min_copies: direct.min_copies,
        min_period: direct.min_period,
        max_period: direct.max_period,
        max_str_len: direct.max_str_len,
        max_str_bundle_len: direct.max_str_bundle_len,
        min_purity: direct.min_purity,
    };
    assert_eq!(
        asked,
        run_ground::routing_criteria(&direct_routing).expect("direct mode's defaults too"),
        "the two modes must route one catalog the same way",
    );
}

/// **A psp records the subcommand a person can actually type.** The name is written into
/// every header from one constant; clap derives the command's own spelling from the enum
/// variant. Nothing but this ties them, and a rename of the variant would otherwise leave
/// every psp naming a subcommand that no longer exists.
#[test]
fn the_recorded_subcommand_is_the_one_a_person_types() {
    let parsed = Cli::try_parse_from([
        "pvc",
        SUBCOMMAND,
        "--reference",
        "ref.fa",
        "--alignment",
        "a.bam",
        "--output-dir",
        "psps",
    ])
    .expect("the recorded subcommand name is the one clap answers to");
    assert!(matches!(parsed.cmd, PopVarCallerCommand::GeneratePsps(_)));
}

/// **An alignment file that is not there names itself**, and it is refused at the door —
/// before the reference is read, because reading a reference is minutes and a path that was
/// never going to open should cost none of them.
#[test]
fn an_alignment_file_that_is_not_there_names_itself_in_the_refusal() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    args.alignments.push(args.output_dir.join("absent.bam"));

    let refused = run_generate_psps(&args).expect_err("that file is not on disk");
    assert!(
        matches!(refused, GeneratePspsCliError::ReadGroups { .. }),
        "{refused:?}",
    );
    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("absent.bam"),
        "the chain names the file that could not be read, and got: {rendered}",
    );
}

/// **A walk with no catalog is told which file is missing and the command that builds it** —
/// the shared refusal, so this reads exactly as it does from `call-from-alignments`.
#[test]
fn a_walk_with_no_catalog_is_told_which_file_is_missing_and_how_to_build_it() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    std::fs::remove_file(args.catalog.as_ref().expect("the fixture built one"))
        .expect("the catalog goes away");
    args.catalog = None;

    let refused = run_generate_psps(&args).expect_err("there is no catalog beside this reference");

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

/// **A catalog built on another reference of the same shape is refused.** Contig names and
/// lengths match, only the bases differ — the one case the digest comparison exists for, and
/// the reason the run checks the catalog against the reference it *read* rather than against
/// the `.fai`'s digest-free view of it.
///
/// A psp written against the wrong catalog puts every repeat tract at the wrong coordinates
/// for the whole genome, in a file that opens cleanly and says nothing is amiss.
#[test]
fn a_catalog_built_on_another_reference_of_the_same_shape_is_refused() {
    use crate::bam::cram_files::{ContigSpec, build_fasta};
    use crate::read::input::test_fixtures::FIXTURE_CONTIGS;
    use crate::reference_info::{ReferenceSource, read_reference_info_observing};
    use crate::repeat_catalog::RepeatCatalogBuilder;
    use crate::tandem_repeat::ScanParams;

    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();

    // A second reference with the same contig names and lengths and different bases: every
    // `A` becomes a `C`, which leaves each line's width — and so the `.fai` — untouched.
    let specs: Vec<ContigSpec> = FIXTURE_CONTIGS
        .iter()
        .map(|(name, length)| ContigSpec {
            name: (*name).to_string(),
            length: *length as u64,
        })
        .collect();
    let (other_dir, other_fasta) = build_fasta(&specs).expect("a second reference on disk");
    let bases = std::fs::read(&other_fasta).expect("the second reference reads");
    let recoded: Vec<u8> = bases
        .into_iter()
        .map(|base| if base == b'A' { b'C' } else { base })
        .collect();
    std::fs::write(&other_fasta, recoded).expect("the second reference rewrites");

    let other_catalog = other_dir.path().join("other.repeats.parquet");
    let mut builder = RepeatCatalogBuilder::create(
        &other_catalog,
        StrRepeatCriteria::default(),
        ScanParams {
            match_reward: 2,
            mismatch_penalty: 7,
            min_copies: 2,
        },
    )
    .expect("a catalog to build into");
    let other = read_reference_info_observing(
        ReferenceSource::Fasta {
            fasta: other_fasta,
            fai: None,
        },
        &mut builder,
    )
    .expect("the second reference reads");
    builder.finish(&other).expect("the catalog is written");

    args.catalog = Some(other_catalog);
    let refused =
        run_generate_psps(&args).expect_err("this catalog was built on another reference");
    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(
        rendered.contains("catalog does not describe this reference"),
        "the refusal is about the reference's digests, and got: {rendered}",
    );
}

/// **A walk that stops names its sample, and the samples before it keep their psps.** That
/// is the whole point of walking one sample at a time: the repair is to re-run one sample.
///
/// It also pins the order — beta is named last, so under any other order the run would stop
/// before zeta and alpha were written.
#[test]
fn a_walk_that_stops_names_its_sample_and_leaves_the_earlier_samples_psps_written() {
    use crate::read::input::test_fixtures::{header, matching_contigs, named_bam};

    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    // beta's file carries no index, so its walk stops at the open. zeta and alpha are named before it.
    let (_beta_dir, beta) = named_bam(
        &header(
            Some("coordinate"),
            &matching_contigs(),
            &[("rg9", Some("beta"))],
        ),
        &[],
        "beta.bam",
    );
    args.alignments.push(beta);

    let stopped = run_generate_psps(&args).expect_err("beta's file has no index");
    match &stopped {
        GeneratePspsCliError::Walk { sample, path, .. } => {
            assert_eq!(sample, "beta");
            assert_eq!(path, &psp_path_for(&args.output_dir, "beta"));
        }
        other => panic!("expected a stopped walk, got {other:?}"),
    }
    assert!(
        psp_path_for(&args.output_dir, "zeta").is_file(),
        "zeta is named first, so its psp was finished before beta stopped the run",
    );
    assert!(
        psp_path_for(&args.output_dir, "alpha").is_file(),
        "and alpha's too",
    );
    assert!(
        !psp_path_for(&args.output_dir, "beta").exists(),
        "and the sample that stopped left nothing at its own path",
    );
}

/// **A stopped re-walk leaves the psp it was replacing intact.** The command's advertised
/// repair is *re-run the one sample that failed*; if the walk wrote straight to the final
/// path, `PspWriter::create` would truncate a good psp at the first byte and a second failure
/// would leave a stump every reader refuses.
#[test]
fn a_stopped_rewalk_does_not_destroy_the_psp_it_was_replacing() {
    use crate::read::input::test_fixtures::{header, matching_contigs, named_bam, read_group_for};

    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_generate_psps(&args).expect("the cohort walks");
    let zeta_psp = psp_path_for(&args.output_dir, "zeta");
    let written = std::fs::read(&zeta_psp).expect("zeta's psp is on disk");

    // Re-walk zeta alone, from a file that cannot be opened: same sample, same output path.
    let (_broken_dir, broken) = named_bam(
        &header(
            Some("coordinate"),
            &matching_contigs(),
            &[(&read_group_for("zeta"), Some("zeta"))],
        ),
        &[],
        "zeta.bam",
    );
    let mut rewalk = a_cohort_on_disk().3;
    rewalk.output_dir = args.output_dir.clone();
    rewalk.alignments = vec![broken];
    rewalk.reference = args.reference.clone();
    rewalk.catalog = args.catalog.clone();
    // **`--force`, or this never reaches the walk at all**: zeta's psp is already there, so
    // without it the run stops at the overwrite check and this test would prove nothing about
    // what a stopped *walk* leaves. (It did exactly that until the check landed.)
    rewalk.force = true;

    let stopped = run_generate_psps(&rewalk).expect_err("the re-walk's file has no index");
    assert!(
        matches!(stopped, GeneratePspsCliError::Walk { .. }),
        "the re-walk must fail in the walk, not at the door: {stopped:?}",
    );

    assert_eq!(
        std::fs::read(&zeta_psp).expect("zeta's psp is still on disk"),
        written,
        "the psp the re-walk was replacing is untouched, byte for byte",
    );
}

/// **`--regions` narrows the ground the walk analyses**, and the psp records the narrowed
/// ground — which is what a later calling run compares across the cohort.
#[test]
fn the_regions_flag_narrows_the_ground_the_walk_analyses() {
    let (reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let bed = reference_dir.path().join("ground.bed");
    std::fs::write(&bed, "chr1\t0\t10\n").expect("a bed on disk");
    args.regions = Some(bed);

    run_generate_psps(&args).expect("the cohort walks");

    let reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    let spans: Vec<_> = reader
        .header()
        .segmentation_inputs
        .analysed_regions
        .iter()
        .collect();
    assert_eq!(
        spans.len(),
        1,
        "one BED interval was asked for, not both contigs: {spans:?}",
    );
}

/// **`--catalog` is read, rather than the file beside the reference.** The fixture writes its
/// catalog exactly where the default looks, so only moving it can tell the two apart.
#[test]
fn the_catalog_flag_is_read_rather_than_the_file_beside_the_reference() {
    let (reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let moved = reference_dir.path().join("elsewhere.parquet");
    std::fs::rename(args.catalog.as_ref().expect("a catalog"), &moved).expect("the catalog moves");
    args.catalog = Some(moved);

    run_generate_psps(&args).expect("the cohort walks from the catalog it was handed");
}

/// **`--min-purity` reaches the criteria the catalog is asked with**, and the psp records
/// what was asked. The four other routing flags are pinned at their defaults against direct
/// mode's; this is the one whose value is read back from a written file.
#[test]
fn the_min_purity_flag_reaches_the_criteria_the_catalog_is_asked_with() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    args.min_purity = 0.95;

    run_generate_psps(&args).expect("the cohort walks");

    let reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    assert_eq!(
        reader
            .header()
            .segmentation_inputs
            .repeat_tract_criteria()
            .expect("the walk sorted its ground with a catalog")
            .classification
            .min_purity,
        0.95_f32,
    );
}

/// **The names on disk, read from the directory rather than recomputed by the code under
/// test.** Every other test locates a psp by calling `psp_path_for` again, so none of them
/// can see the name change.
#[test]
fn each_psp_is_named_for_its_sample_with_the_psp_extension() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    let mut names: Vec<String> = std::fs::read_dir(&args.output_dir)
        .expect("the output directory")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    names.sort();
    // **One psp a sample, its log beside it, and nothing else** (`psp_census_pair.md` §3,
    // `command_line.md` §7.3). The census is inside each psp, so any other file here would be a
    // leftover `.partial` or a census this command no longer writes — and either is a file a
    // later run might open.
    assert_eq!(
        names,
        vec![
            "alpha.psp".to_string(),
            "alpha.psp.log".to_string(),
            "zeta.psp".to_string(),
            "zeta.psp.log".to_string(),
        ]
    );
}

/// **A sample whose `@RG SM` cannot be a file name is refused before anything is read.**
/// The tag is free header text, so a sample called `../elsewhere` would otherwise write
/// outside `--output-dir`, and one called `lane/1` would fail at the write with a whole
/// walk's decoding already spent.
#[test]
fn a_sample_name_that_cannot_be_a_file_name_is_refused_at_the_door() {
    for name in ["../elsewhere", "lane/1", "", ".", "..", "/absolute"] {
        let refused = refuse_a_sample_name_that_is_not_a_file_name(name)
            .expect_err("this name cannot be a psp's file name");
        assert!(
            matches!(refused, GeneratePspsCliError::SampleNameNotAFileName { .. }),
            "{name:?} got {refused:?}",
        );
    }
    for name in ["zeta", "NA12878", "sample.1", "a-b_c"] {
        refuse_a_sample_name_that_is_not_a_file_name(name)
            .unwrap_or_else(|error| panic!("{name:?} is a usable file name, got {error:?}"));
    }
}

fn a_cohort_on_disk() -> (
    tempfile::TempDir,
    tempfile::TempDir,
    tempfile::TempDir,
    GeneratePspsArgs,
) {
    let cohort = crate::cli::test_fixtures::a_cohort_on_disk();
    let args = GeneratePspsArgs {
        call_satellites: false,
        generic_path_only: false,
        reference: cohort.reference,
        catalog: Some(cohort.catalog),
        alignments: cohort.alignments,
        output_dir: cohort.directory.path().join("psps"),
        regions: None,
        force: false,
        min_copies: MinCopies::default(),
        min_period: DEFAULT_MIN_PERIOD,
        max_period: DEFAULT_MAX_PERIOD,
        max_str_len: DEFAULT_MAX_STR_LEN,
        max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
        min_purity: DEFAULT_MIN_PURITY,
        max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
    };
    (cohort.directory, cohort.zeta, cohort.alpha, args)
}

/// **The command writes one psp per sample, named for the sample, and each one opens.**
///
/// This is the only test that drives `run_generate_psps` itself, and it is what stops the
/// wiring from being proved only in pieces: the direct-mode command's own review measured
/// that gap and found nine of fourteen mutations survived while every test called the
/// helpers directly.
#[test]
fn the_command_writes_one_psp_per_sample_named_for_the_sample() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    for sample in ["zeta", "alpha"] {
        let psp = psp_path_for(&args.output_dir, sample);
        assert!(psp.is_file(), "{sample}'s psp is at {psp:?}");
        let reader = PspReader::open(&psp).expect("a finished psp opens");
        assert_eq!(
            reader.header().sample,
            sample,
            "and it names the sample it holds",
        );
    }
}

/// **A sample's reads reach its psp.** Without this the suite could not tell a psp holding a
/// sample's evidence from a well-formed empty one — every other command-level test here is
/// satisfied by a file with no records at all.
#[test]
fn a_samples_reads_reach_its_psp() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    let mut reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    let records = reader.records().expect("the walk starts").count();
    assert!(
        records > 0,
        "zeta's three reads must put records in its psp, and got {records}",
    );
    // Each record carries its walked region's first chain id, and no read it names was issued
    // before it (read phase spec §2.4).
    let mut reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    for record in reader.records().expect("the walk starts") {
        let record = record
            .expect("a record reads")
            .record
            .expect("a whole walk builds every record");
        for observation in &record.observations {
            assert!(
                observation
                    .chain_ids
                    .iter()
                    .all(|&id| id >= record.chain_id_base),
                "a read below its region's first id at {:?}",
                record.region
            );
        }
    }

    // And the sample with no reads still gets a whole, openable, empty psp — §12.9's
    // analysed-but-empty case reaching the command.
    let mut empty =
        PspReader::open(&psp_path_for(&args.output_dir, "alpha")).expect("alpha's psp opens");
    assert_eq!(empty.records().expect("the walk starts").count(), 0);
}

/// **The header records what a calling run will check** (spec §6.1, §6.2): the ground this
/// walk analysed and the criteria it routed with. Two psps written by one invocation must
/// agree on both, or no cohort could ever be assembled from them.
#[test]
fn every_psp_records_the_ground_and_the_criteria_the_walk_used() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    let inputs_of = |sample: &str| {
        PspReader::open(&psp_path_for(&args.output_dir, sample))
            .expect("a finished psp opens")
            .header()
            .segmentation_inputs
            .clone()
    };
    let zeta = inputs_of("zeta");
    assert_eq!(
        zeta,
        inputs_of("alpha"),
        "one invocation's psps must be joinable into one cohort",
    );
    assert_eq!(
        zeta.repeat_tract_criteria().cloned(),
        Some(run_ground::routing_criteria(&ground_request(&args).routing).expect("a range")),
        "and the criteria recorded are the ones the walk actually routed with",
    );
    assert!(
        !zeta.analysed_regions.iter().collect::<Vec<_>>().is_empty(),
        "the whole reference is the analysed ground when no BED is given",
    );
}

/// **The provenance says which command wrote the file**, so a psp found on disk months later
/// can be traced to the invocation that made it (spec §6.1).
#[test]
fn every_psp_records_the_command_that_wrote_it() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    let reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    let writer = &reader.header().writer;
    assert_eq!(writer.tool, "ng");
    assert_eq!(writer.subcommand, "generate-psps");
    assert_eq!(
        writer.input_alignments,
        vec!["zeta.bam"],
        "the gatherer overwrote the placeholder with the file it opened",
    );
    assert!(
        writer.parameters.contains_key("read-filter-min-mapq"),
        "and the read filters the walk applied are recorded: {:?}",
        writer.parameters,
    );
}

/// **And which build wrote it**: the commit the running pvc was built from, so that a psp can
/// be told from one a build with other defaults wrote (review `psp_route_2026-12-23.md`, §1).
#[test]
fn every_psp_records_the_build_that_wrote_it() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    for sample in ["zeta", "alpha"] {
        let reader =
            PspReader::open(&psp_path_for(&args.output_dir, sample)).expect("a finished psp opens");
        assert_eq!(
            reader.header().writer.commit.as_deref(),
            Some(crate::cli::provenance::BUILD_COMMIT),
        );
    }
}

/// **And how its reads were prepared**: every read-preparation setting, by the value the walk
/// ran with, whether or not a switch set it (review `psp_route_2026-12-23.md`, §1). The values
/// are what this process's own switches answer, so the test holds under any environment.
#[test]
fn every_psp_records_how_its_reads_were_prepared() {
    use crate::run::read_preparation_provenance::{
        READ_PREPARATION_PROVENANCE_KEYS, READ_PREPARATION_PROVENANCE_PREFIX, ReadPreparation,
    };
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    let in_force = ReadPreparation::in_force(
        &crate::locus_generation::pileup::PileupGeneratorConfig::default(),
    )
    .parameters();
    for sample in ["zeta", "alpha"] {
        let reader =
            PspReader::open(&psp_path_for(&args.output_dir, sample)).expect("a finished psp opens");
        let recorded: Vec<(String, crate::psp::ParameterValue)> = reader
            .header()
            .writer
            .parameters
            .iter()
            .filter(|(key, _)| key.starts_with(READ_PREPARATION_PROVENANCE_PREFIX))
            .map(|(key, value)| (key.clone(), value.clone()))
            .collect();
        assert_eq!(recorded.len(), READ_PREPARATION_PROVENANCE_KEYS.len());
        for entry in &in_force {
            assert!(
                recorded.contains(entry),
                "{entry:?} missing from {recorded:?}"
            );
        }
    }
}

/// **The output directory is created rather than demanded.** A walk is often the first thing
/// run on a fresh machine, and refusing because a directory does not exist yet would be a
/// refusal with nothing behind it.
#[test]
fn the_output_directory_is_created_when_it_does_not_exist() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    args.output_dir = args.output_dir.join("not").join("there").join("yet");
    assert!(!args.output_dir.exists());

    run_generate_psps(&args).expect("the cohort walks");

    assert!(psp_path_for(&args.output_dir, "zeta").is_file());
}

/// **Two files naming one sample are one walk into one psp**, which is what `@RG SM` means
/// (`read_groups.md` §4) — and the file the walk was given twice is opened once.
#[test]
fn two_files_naming_one_sample_become_one_psp() {
    use crate::read::input::test_fixtures::{header, indexed_named_bam, matching_contigs};

    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let with_second_read_group = |file: &str| {
        indexed_named_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg2", Some("zeta"))],
            ),
            &[],
            file,
        )
    };
    let (_second_dir, second) = with_second_read_group("zeta-lane2.bam");
    // zeta now has two files; alpha still has one.
    args.alignments.push(second);

    run_generate_psps(&args).expect("the cohort walks");

    let reader =
        PspReader::open(&psp_path_for(&args.output_dir, "zeta")).expect("a finished psp opens");
    assert_eq!(
        reader.header().writer.input_alignments,
        vec!["zeta.bam", "zeta-lane2.bam"],
        "both of the sample's files went into its one psp",
    );
    assert_eq!(
        reader.header().read_groups.len(),
        2,
        "and its walk-local table holds both read groups: {:?}",
        reader.header().read_groups,
    );
    assert_eq!(
        std::fs::read_dir(&args.output_dir)
            .expect("the output directory")
            .filter(|entry| {
                entry
                    .as_ref()
                    .is_ok_and(|entry| entry.path().extension().is_some_and(|ext| ext == "psp"))
            })
            .count(),
        2,
        "two samples, one psp each",
    );
}

/// **A file declaring several of one sample's read groups is opened once**, which is the
/// property [`files_of`] exists for: the read-group table holds one row per group, so a
/// three-lane file appears three times in it and handing all three to one walk would open
/// the same file three times.
///
/// The fixture table mints every read group against one synthetic path, which is exactly
/// this shape — without the deduplication the list would come back three long.
#[test]
fn a_file_holding_several_of_a_samples_read_groups_is_listed_once() {
    use crate::read::input::read_groups::ReadGroups;

    let read_groups = ReadGroups::of_libraries(&[
        ("rg1", "zeta"),
        ("rg2", "zeta"),
        ("rg3", "alpha"),
        ("rg4", "zeta"),
    ]);
    assert_eq!(
        read_groups
            .iter()
            .filter(|(_, group)| group.sample.as_ref() == "zeta")
            .count(),
        3,
        "the fixture must give zeta three read groups, or this proves no deduplication",
    );

    let zeta = read_groups
        .read_groups_per_sample()
        .iter()
        .find(|sample| sample.sample.as_ref() == "zeta")
        .expect("zeta is in the table");
    let files = alignment_files_of(zeta, &read_groups);
    assert_eq!(
        files.len(),
        1,
        "zeta's three read groups live in one file, so the walk opens one: {files:?}",
    );
}

// ---------------------------------------------------------------------
// What the run says about itself
// ---------------------------------------------------------------------

/// **The report names every sample, what it stored, and how much of the ground it could
/// speak for.** The lines are a value rather than something only a terminal sees, so this
/// can hold them.
#[test]
fn the_report_says_what_each_sample_stored_and_how_much_ground_it_covered() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    let report = walk_every_sample(&args).expect("the cohort walks");
    let lines = report.lines();

    assert_eq!(
        report.samples.len(),
        2,
        "one outcome per sample: {:?}",
        report.samples.iter().map(|o| &o.sample).collect::<Vec<_>>(),
    );
    let whole = lines.join("\n");
    for sample in ["zeta", "alpha"] {
        assert!(
            whole.contains(sample),
            "the report names {sample}, and got:\n{whole}",
        );
    }
    assert!(
        whole.contains("bases asked for"),
        "and says over how much ground, and got:\n{whole}",
    );

    // The sample with reads stored observations; the empty one stored none — and the report
    // says so rather than reporting one number for the cohort.
    let zeta = report
        .samples
        .iter()
        .find(|outcome| outcome.sample == "zeta")
        .expect("zeta walked");
    let alpha = report
        .samples
        .iter()
        .find(|outcome| outcome.sample == "alpha")
        .expect("alpha walked");
    assert!(zeta.stats.records > 0, "zeta has reads");
    assert_eq!(alpha.stats.records, 0, "alpha has none");
    assert!(
        zeta.counts.regions_handled > 0,
        "and the ground it spoke for is counted: {:?}",
        zeta.counts,
    );
}

/// **The report's per-sample line carries the numbers, not just the name.** A line that named
/// a sample and said nothing measurable about it would pass a `contains` check while telling
/// a person nothing.
#[test]
fn the_reports_sample_line_carries_what_that_sample_stored() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    let report = walk_every_sample(&args).expect("the cohort walks");
    let zeta = report
        .samples
        .iter()
        .find(|outcome| outcome.sample == "zeta")
        .expect("zeta walked");
    let line = report
        .lines()
        .into_iter()
        .find(|line| line.contains("zeta"))
        .expect("zeta has a line");

    assert!(
        line.contains(&zeta.stats.records.to_string()),
        "its observation count is in its line: {line}",
    );
    assert!(
        line.contains(&zeta.stats.bytes.to_string()),
        "and how big its psp is: {line}",
    );
    assert!(
        line.contains(&zeta.counts.regions_handled.to_string()),
        "and how many segments it spoke for: {line}",
    );
}

// ---------------------------------------------------------------------
// A psp already there, and what a stopped run leaves
// ---------------------------------------------------------------------

/// **A second run refuses rather than replacing a psp**, naming the sample, the file and the
/// flag that means it.
#[test]
fn a_rerun_refuses_to_replace_a_psp_that_is_already_there() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_generate_psps(&args).expect("the cohort walks");
    let zeta_psp = psp_path_for(&args.output_dir, "zeta");
    let first = std::fs::read(&zeta_psp).expect("zeta's psp is on disk");

    let refused = run_generate_psps(&args).expect_err("zeta's psp is already there");
    match &refused {
        GeneratePspsCliError::PspAlreadyThere { sample, path } => {
            assert_eq!(sample, "zeta");
            assert_eq!(path, &zeta_psp);
        }
        other => panic!("expected a refusal to replace, got {other:?}"),
    }
    assert!(
        crate::error_render::format_error_chain(&refused).contains("--force"),
        "and the message says how to mean it",
    );
    assert_eq!(
        std::fs::read(&zeta_psp).expect("still there"),
        first,
        "and the psp it refused to replace is untouched",
    );
}

/// **The refusal comes before any sample is walked.** A cohort whose *second* psp is already
/// there must not spend the first sample's walk before saying so.
#[test]
fn the_refusal_comes_before_the_first_sample_is_walked() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    std::fs::create_dir_all(&args.output_dir).expect("the output directory");
    // Only alpha's psp is there, and alpha is walked second.
    std::fs::write(psp_path_for(&args.output_dir, "alpha"), b"not really a psp")
        .expect("a file in the way");

    let refused = run_generate_psps(&args).expect_err("alpha's psp is already there");
    assert!(
        matches!(refused, GeneratePspsCliError::PspAlreadyThere { .. }),
        "{refused:?}",
    );
    assert!(
        !psp_path_for(&args.output_dir, "zeta").exists(),
        "zeta is named first and must not have been walked",
    );
}

/// **`--force` is how a person says they mean it**, and then the psp is replaced.
#[test]
fn force_replaces_a_psp_that_is_already_there() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    std::fs::create_dir_all(&args.output_dir).expect("the output directory");
    let zeta_psp = psp_path_for(&args.output_dir, "zeta");
    std::fs::write(&zeta_psp, b"not really a psp").expect("a file in the way");

    let mut forced = a_cohort_on_disk().3;
    forced.reference = args.reference.clone();
    forced.catalog = args.catalog.clone();
    forced.alignments = args.alignments.clone();
    forced.output_dir = args.output_dir.clone();
    forced.force = true;

    run_generate_psps(&forced).expect("--force replaces it");
    PspReader::open(&zeta_psp).expect("what is there now is a whole psp");
}

/// **A file that is not a whole psp is refused by a reader, whatever it is called.** The
/// format guarantees it; what this pins is that the command's own output directory is not a
/// place where a half-written file can masquerade as a finished one.
#[test]
fn a_truncated_psp_is_refused_as_interrupted() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    run_generate_psps(&args).expect("the cohort walks");

    let zeta_psp = psp_path_for(&args.output_dir, "zeta");
    let whole = std::fs::read(&zeta_psp).expect("zeta's psp is on disk");
    assert!(whole.len() > 64, "the fixture psp has a body to cut");
    std::fs::write(&zeta_psp, &whole[..whole.len() / 2]).expect("cut it in half");

    PspReader::open(&zeta_psp).expect_err("half a psp is not a psp");
}

/// **A stopped walk leaves nothing in the output directory that a later run could open** —
/// no psp at the sample's own path, and no scratch file beside it either.
#[test]
fn a_stopped_walk_leaves_no_file_at_the_samples_path_or_beside_it() {
    use crate::read::input::test_fixtures::{header, matching_contigs, named_bam};

    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let (_beta_dir, beta) = named_bam(
        &header(
            Some("coordinate"),
            &matching_contigs(),
            &[("rg9", Some("beta"))],
        ),
        &[],
        "beta.bam",
    );
    args.alignments.push(beta);

    // A scratch file from an earlier stopped run of this same process, so the cleanup has
    // something to remove: beta stops inside `open`, before a walk of its own creates one.
    std::fs::create_dir_all(&args.output_dir).expect("the output directory");
    let stale = psp_path_for(&args.output_dir, "beta")
        .with_extension(format!("psp.{}.partial", std::process::id()));
    std::fs::write(&stale, b"a stopped walk's leavings").expect("a stale partial");

    run_generate_psps(&args).expect_err("beta's file has no index");

    assert!(
        !stale.exists(),
        "the stopped sample's scratch file was cleared, and got {stale:?}",
    );
    let left: Vec<String> = std::fs::read_dir(&args.output_dir)
        .expect("the output directory")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .filter(|name| name.starts_with("beta"))
        .collect();
    // **Its log stays**, and that is the point of it: the binary writes the error that stopped
    // the walk into the sample's log before closing it.
    assert_eq!(
        left,
        vec!["beta.psp.log".to_string()],
        "the stopped sample left nothing behind but its log",
    );
}

/// **Every number the per-sample line prints is the number it claims to be**, checked on a
/// walk outcome built by hand so that no two of them are equal — the command's own fixture
/// covers all of its ground, which makes a swap of the two region counts invisible.
///
/// Three of these eight were asserted before; mutations that swapped the region counts,
/// blanked the denominator or deleted the uncovered-ground clause all passed.
#[test]
fn the_per_sample_line_prints_the_numbers_it_names() {
    let outcome = SampleWalkOutcome {
        sample: "zeta".to_string(),
        psp: PathBuf::from("psps/zeta.psp"),
        census_bytes: 812,
        segment_summary_bytes: 95,
        stats: crate::psp::WriteStats {
            records: 41,
            blocks: 3,
            bytes: 6007,
            trailer_bytes: 907,
        },
        counts: crate::locus_generation::LocusCounts {
            regions_in: 17,
            regions_handled: 11,
            regions_handled_bp: 500,
            loci_emitted: 41,
            unhandled_not_implemented: 4,
            unhandled_not_implemented_bp: 300,
            unhandled_out_of_scope: 2,
            unhandled_out_of_scope_bp: 200,
        },
        read_filters: ReadFilterCounts::default(),
        reads_left_out_as_too_wide: 0,
    };
    let line = outcome.line();

    assert_eq!(
        outcome.bases_walked(),
        1_000,
        "the whole is the three parts' sum, not the ground asked for",
    );
    assert!(line.contains("41 loci stored"), "{line}");
    assert!(line.contains("6007 bytes"), "{line}");
    assert!(line.contains("psps/zeta.psp"), "{line}");
    assert!(
        line.contains("of which 812 bytes are its census and 95 its segment summary"),
        "the census's share of the psp is the one census fact this line carries, now that there \
         is no second file to name: {line}",
    );
    assert!(
        line.contains("spoke for 11 of 17 typed regions"),
        "handled before dispatched, in that order: {line}",
    );
    assert!(
        line.contains("500 of 1000 bases walked, 50.0%"),
        "the share's denominator is the ground the walk was handed: {line}",
    );
    assert!(
        line.contains("clean flanks: 300 bases (30.0%)"),
        "the ground no generator is built for yet is named and sized: {line}",
    );
    assert!(
        line.contains("callable: 200 bases (20.0%)"),
        "and so is the ground no caller will ever speak for: {line}",
    );
}

/// **A walk that covered everything says so by saying nothing about what it did not.** The
/// two clauses are conditional, so a clean run's line is not two zeros a reader must skip.
#[test]
fn a_walk_that_covered_its_whole_ground_carries_no_uncovered_clause() {
    let outcome = SampleWalkOutcome {
        sample: "zeta".to_string(),
        psp: PathBuf::from("psps/zeta.psp"),
        census_bytes: 812,
        segment_summary_bytes: 95,
        stats: crate::psp::WriteStats {
            records: 41,
            blocks: 3,
            bytes: 6007,
            trailer_bytes: 907,
        },
        counts: crate::locus_generation::LocusCounts {
            regions_in: 11,
            regions_handled: 11,
            regions_handled_bp: 1_000,
            loci_emitted: 41,
            ..Default::default()
        },
        read_filters: ReadFilterCounts::default(),
        reads_left_out_as_too_wide: 0,
    };
    let line = outcome.line();

    assert!(line.contains("1000 of 1000 bases walked, 100.0%"), "{line}");
    assert!(!line.contains("not stored"), "nothing to report: {line}");
}

/// **The shares are of the ground the walk was handed, not of the ground asked for.** A
/// typed region is walked whole even where a BED cuts one, so the two totals differ — and
/// dividing by the ask is how the sibling report once printed 200.0%.
#[test]
fn the_shares_are_of_the_ground_the_walk_was_handed() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    let report = walk_every_sample(&args).expect("the cohort walks");

    for outcome in &report.samples {
        let counts = &outcome.counts;
        assert_eq!(
            outcome.bases_walked(),
            counts.regions_handled_bp
                + counts.unhandled_not_implemented_bp
                + counts.unhandled_out_of_scope_bp,
            "the whole is the three parts' own sum",
        );
        assert!(
            counts.regions_handled_bp <= outcome.bases_walked(),
            "so no share can exceed one hundred per cent",
        );
    }
}

/// **The report names the ground it walked**, so a psp found later can be matched to the run
/// that made it. The sibling report records this same omission being found once already.
#[test]
fn the_report_names_the_ground_it_walked() {
    let (reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let bed = reference_dir.path().join("ground.bed");
    std::fs::write(&bed, "chr1\t0\t10\n").expect("a bed on disk");
    args.regions = Some(bed);

    let report = walk_every_sample(&args).expect("the cohort walks");
    let opening = report.lines().first().cloned().expect("a first line");

    assert!(
        opening.contains("chr1"),
        "the ground is named by its chromosome, and got: {opening}",
    );
}

/// **The refusal names the sample that is actually blocked**, not the first one in the run.
/// With only the second sample's psp in the way, naming the first would send a person to the
/// wrong file.
#[test]
fn the_refusal_names_the_sample_whose_psp_is_in_the_way() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();
    std::fs::create_dir_all(&args.output_dir).expect("the output directory");
    std::fs::write(psp_path_for(&args.output_dir, "alpha"), b"not really a psp")
        .expect("a file in the way");

    let refused = run_generate_psps(&args).expect_err("alpha's psp is already there");
    match &refused {
        GeneratePspsCliError::PspAlreadyThere { sample, path } => {
            assert_eq!(
                sample, "alpha",
                "zeta is walked first but is not the blocked one"
            );
            assert_eq!(path, &psp_path_for(&args.output_dir, "alpha"));
        }
        other => panic!("expected a refusal to replace, got {other:?}"),
    }
}

/// **The flag the refusal tells a person to type is the flag that exists.** Nothing else ties
/// the message's `--force` to the argument's own spelling.
#[test]
fn the_flag_the_refusal_names_is_the_flag_clap_answers_to() {
    let mut argv = a_walk();
    argv.push("--force");
    let args = args_of(&argv);

    assert!(args.force, "clap answers to the flag the refusal names");
}

// ---------------------------------------------------------------------
// The census inside the psp (`psp_census_pair.md` §3)
// ---------------------------------------------------------------------

/// The census this run wrote into `sample`'s psp, decoded whole.
fn census_in(output_dir: &Path, sample: &str) -> CensusFile {
    let trailer = PspReader::open(&psp_path_for(output_dir, sample))
        .expect("the psp opens")
        .trailer()
        .expect("its trailer reads");
    decode_census(&trailer).expect("the trailer is a census this build reads")
}

/// **Every psp this command writes carries its own sample's census** — the psp's trailer is that
/// sample's evidence and not another's (`psp_census_pair.md` §3.1).
#[test]
fn every_psp_carries_its_own_samples_census() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    for sample in ["zeta", "alpha"] {
        let census = census_in(&args.output_dir, sample);
        assert_eq!(
            census.census.sample, sample,
            "each psp's trailer holds the census of the sample that psp is",
        );
    }
}

/// **Two samples of one run keep the same census positions**, which is what makes them poolable
/// at the fit — and the property that would be lost if the selection were made per sample or
/// seeded from a clock.
#[test]
fn the_samples_of_one_run_keep_the_same_census_positions() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    run_generate_psps(&args).expect("the cohort walks");

    assert_eq!(
        census_in(&args.output_dir, "zeta").census.terms,
        census_in(&args.output_dir, "alpha").census.terms,
        "one run, one selection — a cohort whose samples selected differently cannot be fitted",
    );
}

/// **Two separate invocations of this command keep the same census positions too.**
///
/// This is the one that matters for how psp mode is used: the command's own advice is to spread
/// a cohort by running it once per sample, so the selection has to agree across *processes*. It
/// does because the seed is a compiled-in constant rather than something a run draws — a seed
/// from a clock would give every invocation a disjoint set of positions and no cohort could ever
/// be assembled.
#[test]
fn two_invocations_keep_the_same_census_positions() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    let both = args.alignments.clone();

    args.alignments = vec![both[0].clone()];
    args.output_dir = args.output_dir.join("first");
    run_generate_psps(&args).expect("the first sample walks on its own");
    let first = census_in(&args.output_dir, "zeta").census.terms;

    args.alignments = vec![both[1].clone()];
    args.output_dir = args.output_dir.parent().expect("its parent").join("second");
    run_generate_psps(&args).expect("the second sample walks on its own");
    let second = census_in(&args.output_dir, "alpha").census.terms;

    assert_eq!(
        first, second,
        "two invocations of one cohort must select the same positions, or their samples cannot \
         be pooled",
    );
}

/// **A stopped walk leaves no scratch file, and does not destroy the psp it was replacing.**
///
/// A walk writes to a scratch name and renames only once the file is whole, which is the whole
/// reason it does so: `PspWriter::create` truncates what it finds, so writing straight to the
/// final path would destroy a good psp at the first byte. **The second half is asserted here by
/// walking the cohort once first**, so there is a psp at the sample's path for the stopped run
/// to leave alone.
#[test]
fn a_stopped_walk_leaves_no_partial_file_and_the_psp_it_would_have_replaced() {
    let (_reference_dir, _zeta_dir, _alpha_dir, mut args) = a_cohort_on_disk();
    run_generate_psps(&args).expect("the cohort walks once");

    // A file that is not an alignment file: the first sample walks, the second stops.
    let not_an_alignment = _reference_dir.path().join("not-a-bam.bam");
    std::fs::write(&not_an_alignment, b"not a BAM").expect("the file writes");
    args.alignments = vec![args.alignments[0].clone(), not_an_alignment];

    let refused = run_generate_psps(&args).expect_err("the second sample cannot be walked");

    let rendered = crate::error_render::format_error_chain(&refused);
    assert!(!rendered.is_empty(), "the run says what stopped it");
    let names: Vec<String> = std::fs::read_dir(&args.output_dir)
        .expect("the output directory")
        .map(|entry| {
            entry
                .expect("an entry")
                .file_name()
                .to_string_lossy()
                .into_owned()
        })
        .collect();
    assert!(
        names.iter().all(|name| !name.ends_with(".partial")),
        "no scratch file is left behind: {names:?}",
    );
    for sample in ["zeta", "alpha"] {
        PspReader::open(&psp_path_for(&args.output_dir, sample)).unwrap_or_else(|failure| {
            panic!(
                "the stopped run destroyed the psp already at {sample}'s path, which is the one \
                 thing writing to a scratch name exists to prevent: {failure}"
            )
        });
    }
}

/// **The report names each psp and says how much of it is census.**
///
/// The size is worth saying even though there is one file: it is the part of the psp step 2
/// reads and the rest is what it does not. **And the number is read back off the file**, so a
/// zero here would mean a psp was sealed with an empty trailer — which reads as a whole psp and
/// would otherwise be found at the fit.
#[test]
fn the_report_says_how_much_of_each_psp_is_its_census() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    let report = walk_every_sample(&args).expect("the cohort walks");

    let lines = report.lines().join("\n");
    for sample in ["zeta", "alpha"] {
        assert!(
            lines.contains(&format!("{sample}.psp")),
            "{sample}'s psp is named in the report:\n{lines}",
        );
        assert!(
            !lines.contains(&format!("{sample}.census")),
            "there is no census file to name any more:\n{lines}",
        );
    }
    for sample in &report.samples {
        // **Read through `trailer()` and decoded, not compared against the footer field the
        // report itself came from.** Re-deriving the number the same way the command did would
        // pin the plumbing and see nothing else; what has to be true is that those bytes are a
        // census.
        let bytes = PspReader::open(&sample.psp)
            .expect("the psp opens")
            .trailer()
            .expect("its trailer reads");
        assert!(
            sample.census_bytes > 0,
            "{}'s psp was sealed with an empty trailer",
            sample.sample,
        );
        assert_eq!(
            (sample.census_bytes + sample.segment_summary_bytes) as usize,
            bytes.len(),
            "{}'s reported sizes are the trailer its psp actually carries",
            sample.sample,
        );
        let bytes = &bytes[..sample.census_bytes as usize];
        decode_census(bytes).expect("and the bytes it counted are a census");
        assert!(
            lines.contains(&format!("{} bytes are its census", sample.census_bytes)),
            "the report prints the size it recorded:\n{lines}",
        );
    }
    let psp_total: u64 = report.samples.iter().map(|it| it.stats.bytes).sum();
    let census_total: u64 = report.samples.iter().map(|it| it.census_bytes).sum();
    let summary_total: u64 = report
        .samples
        .iter()
        .map(|it| it.segment_summary_bytes)
        .sum();
    assert_ne!(
        psp_total, census_total,
        "the fixture has to separate the two totals, or the assertion below cannot tell them \
         apart",
    );
    assert!(
        lines.contains(&format!(
            "{psp_total} bytes of psp, of which {census_total} bytes are census and \
             {summary_total} segment summaries"
        )),
        "and the summary totals the censuses rather than the psps twice:\n{lines}",
    );
}

/// **`--call-satellites` is off unless given, and listed under *Advanced*** (`command_line.md`
/// §4.4.1): a default run leaves satellites uncalled, and the option is one a person reaches for
/// knowing what it gives up.
#[test]
fn call_satellites_is_off_unless_given_and_is_an_advanced_option() {
    use clap::CommandFactory;

    assert!(!args_of(&a_walk()).call_satellites);
    let mut asked = a_walk();
    asked.push("--call-satellites");
    assert!(args_of(&asked).call_satellites);

    let command = Cli::command();
    let heading = command
        .find_subcommand("generate-psps")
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
    let mut asked = a_walk();
    asked.extend(["--call-satellites", "--generic-path-only"]);

    let refused =
        run_generate_psps(&args_of(&asked)).expect_err("the pair means nothing of its own");

    assert!(
        matches!(
            refused,
            GeneratePspsCliError::Ground(GroundError::BothSettingsForRepeatGround)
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

    let mut alone = a_walk();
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
        .find_subcommand("generate-psps")
        .expect("the subcommand exists")
        .get_arguments()
        .find(|argument| argument.get_id() == "generic_path_only")
        .expect("the option exists")
        .get_help_heading();
    assert_eq!(heading, Some("Advanced"));
}

// ---------------------------------------------------------------------
// A sample whose every read the read filters dropped
// ---------------------------------------------------------------------

/// [`a_cohort_on_disk`], with **every read of `zeta` marked a duplicate**: the same three reads,
/// which the read filters then drop, so `zeta`'s psp is well formed and holds no locus.
fn a_cohort_whose_first_samples_reads_are_all_duplicates() -> (
    tempfile::TempDir,
    tempfile::TempDir,
    tempfile::TempDir,
    GeneratePspsArgs,
) {
    use crate::read::input::test_fixtures::{
        header, indexed_named_bam, matching_contigs, read_group_for,
        read_named_with_length_in_read_group,
    };
    use noodles_sam::alignment::record::Flags;

    let (reference_dir, _zeta_with_usable_reads, alpha_dir, mut args) = a_cohort_on_disk();
    let duplicates: Vec<_> = [("z-r0", 0, 5), ("z-r1", 0, 20), ("z-r2", 1, 40)]
        .into_iter()
        .map(|(name, contig, start)| {
            let mut read = read_named_with_length_in_read_group(
                name,
                contig,
                start,
                30,
                &read_group_for("zeta"),
            );
            *read.flags_mut() |= Flags::DUPLICATE;
            read
        })
        .collect();
    let (zeta_dir, zeta_bam) = indexed_named_bam(
        &header(
            Some("coordinate"),
            &matching_contigs(),
            &[(&read_group_for("zeta"), Some("zeta"))],
        ),
        &duplicates,
        "zeta.bam",
    );
    args.alignments[0] = zeta_bam;
    (reference_dir, zeta_dir, alpha_dir, args)
}

/// **A sample whose every read the read filters dropped is warned about, by name and with the
/// reads each filter dropped**; a sample that had no read at all is not.
///
/// Before this the walk ended with exit status 0 and a psp holding nothing, and no later command
/// could say why: a psp records no count of reads (review of 2026-12-25,
/// `behaviour_across_input_range_2026-12-25.md`).
#[test]
fn a_sample_whose_every_read_was_filtered_out_is_warned_about_with_the_counts() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) =
        a_cohort_whose_first_samples_reads_are_all_duplicates();

    let report = walk_every_sample(&args).expect("the cohort walks");

    let zeta = &report.samples[0];
    assert_eq!(zeta.sample, "zeta");
    assert_eq!(zeta.stats.records, 0, "no read of zeta's is left to store");
    assert_eq!(zeta.read_filters.kept, 0);
    assert!(
        zeta.read_filters.duplicate >= 3,
        "each of the three reads is counted as a duplicate at least once: {:?}",
        zeta.read_filters,
    );
    let dropped = zeta.read_filters.duplicate;
    assert_eq!(
        report.warning_that_the_filters_took_every_read(),
        Some(format!(
            "every read of 1 of the 2 samples was dropped by the read filters, so the psp holds \
             no evidence for it: zeta ({dropped} reads: {dropped} duplicate)"
        )),
        "alpha has no read at all and is not in the warning",
    );
    let lines = report.lines().join("\n");
    assert!(
        lines.contains(&format!(
            "zeta: 0 reads kept, {dropped} dropped by the read filters ({dropped} duplicate)"
        )),
        "the log's report gives the sample's counts: {lines}",
    );
}

/// **A cohort whose reads the filters kept is not warned about.**
#[test]
fn a_cohort_with_reads_kept_carries_no_such_warning() {
    let (_reference_dir, _zeta_dir, _alpha_dir, args) = a_cohort_on_disk();

    let report = walk_every_sample(&args).expect("the cohort walks");

    assert!(
        report.samples[0].read_filters.kept > 0,
        "zeta's reads are kept"
    );
    assert_eq!(report.warning_that_the_filters_took_every_read(), None);
}

/// **A sample's segment summary does not depend on how the ground was split**: the whole reference,
/// and the same ground given as touching intervals of a BED file in another order, give the same
/// bytes. The intervals cut the reference inside windows, at 137 and at 301.
#[test]
fn the_segment_summary_does_not_depend_on_how_the_ground_is_split() {
    let cohort = crate::cli::test_fixtures::a_varying_cohort_with_sequencing_errors_on_disk();
    let (_dirs, _zeta, _alpha, args) = a_cohort_on_disk();
    let mut args = GeneratePspsArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        alignments: cohort.alignments.clone(),
        ..args
    };
    let split = cohort.directory.path().join("split.bed");
    std::fs::write(&split, "chrV\t301\t600\nchrV\t0\t137\nchrV\t137\t301\n")
        .expect("a bed on disk");

    let summaries = [None, Some(split)].map(|regions| {
        args.output_dir =
            cohort
                .directory
                .path()
                .join(if regions.is_some() { "split" } else { "whole" });
        args.regions = regions;
        let report = walk_every_sample(&args).expect("the cohort walks");
        report
            .samples
            .iter()
            .map(|outcome| {
                let trailer = PspReader::open(&outcome.psp)
                    .expect("a finished psp opens")
                    .trailer()
                    .expect("its trailer reads");
                let summary = trailer[outcome.census_bytes as usize..].to_vec();
                assert_eq!(summary.len() as u64, outcome.segment_summary_bytes);
                summary
            })
            .collect::<Vec<_>>()
    });
    assert!(!summaries[0].is_empty());
    assert_eq!(summaries[0], summaries[1]);
}
