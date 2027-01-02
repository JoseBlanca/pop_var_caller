//! **The oracle that justifies psp mode**: one cohort, one set of parameters, called both ways,
//! compared byte for byte (spec [`run_streaming.md`](../../../doc/devel/ng/spec/run_streaming.md)
//! §12.3).
//!
//! # Why this is a module of its own
//!
//! It belongs to neither command. `call-from-alignments` and `generate-psps` + `call-from-psps`
//! are two routes to one answer, and the claim under test is about the *pair* — spec §1.1's goal
//! 1, that the calling function cannot tell where its observations came from, and the
//! sufficiency test for the format: anything a psp fails to carry surfaces here, where a
//! write-read round trip would pass.
//!
//! # What is compared: the whole file
//!
//! Every byte — the `##contig` lines with their checksums, the `##INFO` and `##FORMAT`
//! declarations, the sample columns in their order, and every genotype, likelihood and quality
//! of every record. **Including `##commandline`**, which records the command a person typed and
//! which is here the *test binary's* command line, the same on both routes because both routes
//! run inside one process.
//!
//! **At a shell it is not the same, and that is the one exemption the real-data oracle takes.**
//! `call-from-alignments` and `call-from-psps` are typed differently, so the line differs by
//! construction rather than by anything the calls did, and
//! `scripts/ng_mode_equivalence_oracle.sh` drops it. That is the same kind of exemption
//! spec §12.1 already grants the psp header's timestamp: a field a comparison deliberately
//! skips, named, rather than a comparison quietly weakened. Everything the calls themselves
//! decide is compared here without any exemption at all.
//!
//! **Both routes write the same `--output` path, and the file is removed between them.** The
//! header names the parameters file beside the VCF, so two different output names would make two
//! different headers for identical calls and the comparison would fail on a filename. Reusing
//! one path costs something else, and it was measured: with the second route writing its VCF
//! anywhere but that path, the comparison re-read the first route's file and compared it with
//! itself — a green test making no claim at all. So the path is deleted before the second route
//! runs, and a run that did not recreate it fails on the read.
//!
//! # The run-level invariances live here too
//!
//! Spec §12's other properties of a psp-mode run — that the order the files are named in does
//! not change the calls (§12.6), that a cohort each of whose samples was walked in its own
//! invocation calls (§12.7), and that ground a sample analysed and found nothing in reads back
//! as analysed and empty rather than as never looked at (§12.9) — are all comparisons between
//! whole runs, so they are here rather than in either command's own tests. Each is a run
//! against a run, which is what this module is for.
//!
//! # The real-data half is a script, and it is where the claim has weight
//!
//! What runs here is a fixture: one contig, two samples, three variants, twenty reads a
//! position. The claim that psp mode calls what direct mode calls is made on real reads by
//! `scripts/ng_mode_equivalence_oracle.sh` — measured 2026-09-04 on six tomato accessions over
//! the first two 100 kb intervals of `benchmarks/tomato1/regions.bed`: **599 records,
//! byte-identical apart from that one line**, with the parameters file beside each identical
//! too. The fixture is what keeps it from silently stopping being true between such runs.
//!
//! # Where this oracle stops, and it is worth knowing before trusting it
//!
//! **It compares VCFs, so a stored locus that produces no record is not compared.** 578 of the
//! fixture's 581 stored loci per sample carry no variant, and a psp route that dropped one of
//! them would pass — the file has no record there either way. What holds the psp equal to the
//! walk *field for field* was the psp gather oracle, `examples/ng_psp_gather_oracle.rs`, deleted
//! with the code no subcommand reaches (commit `0f9281c5`). Look for a replacement before relying
//! on this test for a change to what a psp stores.
//!
//! **A defaults run cannot see which read group a read belongs to**, because every group is
//! then scored with the same numbers — so under `--defaults` alone a psp route that dropped the
//! walk-local-to-run-wide renumbering entirely passes, which was measured. The second test here
//! calls both routes under a parameters file whose three read groups carry *different*
//! base-quality multipliers, which makes the identity observable in every genotype quality; it
//! is also the only place psp mode's supplied-parameters path meets direct mode's.
//!
//! **What no run here exercises** is what only a parameters *fit* reads: the stored sum of
//! squared mapping qualities and the count of reads that covered a locus without producing an
//! observation. Destroying either on write leaves both comparisons green. That is a property of
//! a run that does not fit rather than of the fixture, and the real-data script shares it.

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use crate::cli::call_from_alignments::{CallFromAlignmentsArgs, run_call_from_alignments};
    use crate::cli::call_from_psps::{CallFromPspsArgs, run_call_from_psps};
    use crate::cli::generate_psps::{GeneratePspsArgs, psp_path_for, run_generate_psps};
    use crate::cli::test_fixtures::{
        AVaryingCohort, FIRST_SAMPLES_SECOND_SUBSTITUTION, FIRST_SAMPLES_SUBSTITUTION, SATELLITE,
        SECOND_SAMPLES_SUBSTITUTION, TRACT, VARYING_CONTIG,
        a_deep_varying_cohort_with_phased_pairs_on_disk,
        a_shallow_varying_cohort_with_sequencing_errors_on_disk, a_varying_cohort_on_disk,
        a_varying_cohort_with_a_phased_pair_on_disk, a_varying_cohort_with_a_satellite_on_disk,
    };
    use crate::region_typing::segment_criteria::{
        DEFAULT_MAX_PERIOD, DEFAULT_MIN_PERIOD, DEFAULT_MIN_PURITY, MinCopies,
    };
    use crate::region_typing::{DEFAULT_MAX_STR_BUNDLE_LEN, DEFAULT_MAX_STR_LEN};

    /// A VCF's whole contents, as the lines a comparison holds and a failure prints.
    ///
    /// **Lines rather than bytes**, only so that a failure names which line differs instead of
    /// saying two files are unequal. Nothing is filtered out.
    fn comparable(vcf: &Path) -> Vec<String> {
        std::fs::read_to_string(vcf)
            .expect("the VCF reads")
            .lines()
            .map(str::to_owned)
            .collect()
    }

    /// How many records a VCF holds — the lines that are not header.
    fn records(lines: &[String]) -> usize {
        lines.iter().filter(|line| !line.starts_with('#')).count()
    }

    /// Call the cohort by walking its alignment files, and hand back the VCF's comparable lines.
    ///
    /// **`output` is the same path both routes write**, and each route's caller renames it
    /// afterwards — see the module note.
    fn called_from_alignments(cohort: &AVaryingCohort, output: &Path) -> Vec<String> {
        run_call_from_alignments(&alignments_args(cohort, output))
            .expect("the cohort calls from its alignment files");
        comparable(output)
    }

    /// What `call-from-alignments` is handed for this cohort — the defaults run's arguments,
    /// which the supplied-parameters run below then edits.
    fn alignments_args(cohort: &AVaryingCohort, output: &Path) -> CallFromAlignmentsArgs {
        CallFromAlignmentsArgs {
            call_satellites: false,
            generic_path_only: false,
            reference: cohort.reference.clone(),
            catalog: Some(cohort.catalog.clone()),
            alignments: cohort.alignments.clone(),
            output: output.to_path_buf(),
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
            calling: crate::cli::calling_run::CallingFlags {
                // **Several runs share one directory here**, as they would for a person comparing
                // them, so each is given its own log and replaces what an earlier run of the same
                // name left.
                force: true,
                log: Some(output.with_extension("log")),
                ..crate::cli::calling_run::CallingFlags::for_tests()
            },
            advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
        }
    }

    /// Walk the cohort into psps and call those, and hand back the VCF's comparable lines.
    ///
    /// **The psps are named one by one in the order the alignment files were**, so both routes
    /// put the sample columns in one order. Whether *any* order gives the same calls is spec
    /// §12.6's question, answered in `run_driver_psp_mode.md` step F3, not this one's.
    fn called_from_psps(cohort: &AVaryingCohort, output: &Path, samples: &[&str]) -> Vec<String> {
        // **The first route's file goes before the second route runs.** Without this the
        // comparison below can read one file twice and pass with the psp route writing nothing
        // — measured: pointing `call-from-psps` at another path left the test green.
        std::fs::remove_file(output).expect("the first route wrote the file this one replaces");
        let psps = walked_into_psps(cohort);
        run_call_from_psps(&psps_args(cohort, output, &psps, samples))
            .expect("the stored cohort calls");
        assert!(
            output.is_file(),
            "the stored cohort's run must have written {}, and the comparison would otherwise \
             read the other route's file twice",
            output.display(),
        );
        comparable(output)
    }

    /// Walk the cohort into psps and hand back the directory they are in.
    fn walked_into_psps(cohort: &AVaryingCohort) -> PathBuf {
        walked_into_psps_under(cohort, crate::run::RepeatGroundSetting::StrPaths)
    }

    /// The same, under `setting`: with `--call-satellites`, `--generic-path-only` (and so no
    /// `--catalog`), or neither.
    fn walked_into_psps_under(
        cohort: &AVaryingCohort,
        setting: crate::run::RepeatGroundSetting,
    ) -> PathBuf {
        walked_into_psps_over(cohort, setting, None, "psps")
    }

    /// The same, over `regions` when given, into the directory `directory` names.
    fn walked_into_psps_over(
        cohort: &AVaryingCohort,
        setting: crate::run::RepeatGroundSetting,
        regions: Option<PathBuf>,
        directory: &str,
    ) -> PathBuf {
        use crate::run::RepeatGroundSetting;

        let psps = cohort.directory.path().join(directory);
        let generic_path_only = setting == RepeatGroundSetting::GenericPathOnly;
        run_generate_psps(&GeneratePspsArgs {
            call_satellites: setting == RepeatGroundSetting::CallSatellites,
            generic_path_only,
            reference: cohort.reference.clone(),
            catalog: (!generic_path_only).then(|| cohort.catalog.clone()),
            alignments: cohort.alignments.clone(),
            output_dir: psps.clone(),
            regions,
            force: true,
            min_copies: MinCopies::default(),
            min_period: DEFAULT_MIN_PERIOD,
            max_period: DEFAULT_MAX_PERIOD,
            max_str_len: DEFAULT_MAX_STR_LEN,
            max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
            min_purity: DEFAULT_MIN_PURITY,
            max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
        })
        .expect("the cohort walks into psps");
        psps
    }

    /// What `call-from-psps` is handed for this cohort.
    ///
    /// **The psps are named one by one in the order the alignment files were**, so both routes
    /// put the sample columns in one order. Whether *any* order gives the same calls is spec
    /// §12.6's question, answered in `run_driver_psp_mode.md` step F3, not this one's.
    fn psps_args(
        cohort: &AVaryingCohort,
        output: &Path,
        psps: &Path,
        samples: &[&str],
    ) -> CallFromPspsArgs {
        CallFromPspsArgs {
            reference: cohort.reference.clone(),
            catalog: Some(cohort.catalog.clone()),
            psps: samples
                .iter()
                .map(|sample| psp_path_for(psps, sample))
                .collect::<Vec<PathBuf>>(),
            output: output.to_path_buf(),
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
                log: Some(output.with_extension("log")),
                ..crate::cli::calling_run::CallingFlags::for_tests()
            },
            advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
        }
    }

    /// **The oracle: one cohort called both ways gives one VCF** (spec §12.3).
    ///
    /// **The record count is asserted before the comparison**, and that assertion is what stops
    /// this test passing for the wrong reason. Two empty files are equal; a fixture that stopped
    /// producing calls — a reference the catalog began routing to the repeat path, a read the
    /// filters began dropping — would leave a green test making no claim at all. The fixture is
    /// built to vary at three positions and the cohort is diploid, so the run writes at least
    /// those three records.
    #[test]
    fn one_cohort_called_both_ways_gives_one_vcf() {
        let cohort = a_varying_cohort_on_disk();
        // **One path, written twice and read between**, because the header names the parameters
        // file beside the VCF: two output names would give two different headers for identical
        // calls and the comparison would fail on a filename.
        let output = cohort.directory.path().join("calls.vcf");

        let from_alignments = called_from_alignments(&cohort, &output);
        let from_psps = called_from_psps(&cohort, &output, &["one", "two"]);

        assert!(
            records(&from_alignments) >= WHAT_THE_FIXTURE_VARIES_AT,
            "the fixture must produce calls or this comparison claims nothing; got {} records",
            records(&from_alignments),
        );
        // **What the records are, not merely how many.** A run writing three records somewhere
        // else entirely would satisfy the count and would be testing something other than what
        // the fixture says it varies at.
        the_records_are_where_the_fixture_varies(&from_alignments);
        // **The two samples' columns must differ somewhere**, or a defect that gave one
        // sample's observations to the other could not be seen: every record would carry the
        // same string twice whichever sample it came from.
        assert!(
            from_alignments
                .iter()
                .filter(|line| !line.starts_with('#'))
                .any(|line| {
                    let columns: Vec<&str> = line.split('\t').collect();
                    columns.len() > 10 && columns[9] != columns[10]
                }),
            "the two samples must be called differently somewhere:\n{}",
            from_alignments.join("\n"),
        );
        assert_eq!(
            from_alignments, from_psps,
            "the same cohort and the same parameters must give the same VCF, whole",
        );
    }

    /// **`GT` is `./.` exactly where `PL` is 0 for every genotype** (`vcf_output.md` §7.1), asked of
    /// every sample of every record that carries a `PL`. Hands back how many samples are `./.` and how
    /// many are called.
    fn the_no_call_rule_holds(lines: &[String]) -> (usize, usize) {
        let (mut no_calls, mut called) = (0, 0);
        for line in lines.iter().filter(|line| !line.starts_with('#')) {
            let columns: Vec<&str> = line.split('\t').collect();
            let at = |key: &str| {
                columns[8]
                    .split(':')
                    .position(|field| field == key)
                    .expect("every record has GT and PL")
            };
            let (genotype_at, likelihoods_at) = (at("GT"), at("PL"));
            for column in &columns[9..] {
                let fields: Vec<&str> = column.split(':').collect();
                let (genotype, likelihoods) = (fields[genotype_at], fields[likelihoods_at]);
                if likelihoods == "." {
                    continue;
                }
                let is_no_call = genotype.split(['/', '|']).all(|allele| allele == ".");
                assert_eq!(
                    is_no_call,
                    likelihoods.split(',').all(|value| value == "0"),
                    "GT {genotype} beside PL {likelihoods} in {line}"
                );
                if is_no_call {
                    no_calls += 1;
                } else {
                    called += 1;
                }
            }
        }
        (no_calls, called)
    }

    /// The rule over whole runs: both routes, at two copies and at four, on a cohort at five reads a
    /// position with an STR and sequencing errors, where samples lack reads at some records.
    #[test]
    fn a_sample_is_a_no_call_exactly_where_its_pl_is_zero_throughout() {
        let cohort = a_shallow_varying_cohort_with_sequencing_errors_on_disk();
        let output = cohort.directory.path().join("calls.vcf");
        let psps = walked_into_psps(&cohort);
        for ploidy in [2, 4] {
            let mut from_alignments = alignments_args(&cohort, &output);
            from_alignments.calling.ploidy = Some(ploidy);
            run_call_from_alignments(&from_alignments).expect("the cohort calls");
            let (no_calls, called) = the_no_call_rule_holds(&comparable(&output));
            assert!(
                called > 0,
                "ploidy {ploidy}: {no_calls} no-calls and {called} calls"
            );

            let mut from_psps = psps_args(&cohort, &output, &psps, &["one", "two"]);
            from_psps.calling.ploidy = Some(ploidy);
            run_call_from_psps(&from_psps).expect("the stored cohort calls");
            assert_eq!(
                the_no_call_rule_holds(&comparable(&output)),
                (no_calls, called)
            );
        }
    }

    // ------------------------------------------------------------------ the filter's oracles

    /// **The four header lines the filter adds, and only when it ran** — spec §10's second
    /// oracle strips these along with the two `INFO` keys.
    ///
    /// They cannot be unconditional: an off run's header would then differ from the header the
    /// caller wrote before the filter existed, which is spec §10's *first* oracle and the one the
    /// whole plan rests on. The owner amended the second oracle for this reason on 2026-09-07.
    fn without_the_filters_header_lines(lines: &[String]) -> Vec<String> {
        lines
            .iter()
            .filter(|line| {
                !(line.starts_with("##paralogFilter=")
                    || line.starts_with("##INFO=<ID=PARALOG_LR,")
                    || line.starts_with("##INFO=<ID=PARALOG_POST,")
                    || line.starts_with("##FILTER=<ID=hiddenDup,")
                    || line.starts_with("##FILTER=<ID=foreignDiff,"))
            })
            .cloned()
            .collect()
    }

    /// The same lines with the filter's two `INFO` fields removed from every record's eighth
    /// column, leaving the rest of that column exactly as it was.
    fn without_the_filters_info_fields(lines: &[String]) -> Vec<String> {
        lines
            .iter()
            .map(|line| {
                if line.starts_with('#') {
                    return line.clone();
                }
                let mut columns: Vec<String> = line.split('\t').map(str::to_owned).collect();
                if let Some(info) = columns.get_mut(7) {
                    let kept: Vec<&str> = info
                        .split(';')
                        .filter(|field| {
                            !(field.starts_with("PARALOG_LR=")
                                || field.starts_with("PARALOG_POST="))
                        })
                        .collect();
                    *info = kept.join(";");
                }
                columns.join("\t")
            })
            .collect()
    }

    /// A target no record can reach, so the filter scores everything and removes nothing.
    const A_TARGET_NO_RECORD_REACHES: f64 = 1e-12;

    /// **Spec §10's second oracle: what the filter does not flag, it does not change.**
    ///
    /// Run the filter at a target nothing reaches, strip the two `INFO` fields it adds and the
    /// four header lines it declares, and what is left must be the filter-off file — byte for
    /// byte, every record and every other header line.
    ///
    /// **The stripping is the amended form** (the owner, 2026-09-07). As §10 first wrote it the
    /// header lines were not stripped, and the oracle could not pass: the filter's declarations
    /// are emitted only on a run that filtered, because emitting them always would break §10's
    /// *first* oracle instead. What this asserts is that the filter changes no record it does not
    /// flag; a header line is not a record.
    #[test]
    fn a_filter_that_flags_nothing_changes_nothing_but_its_own_lines() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        let mut off = alignments_args(&cohort, &output);
        off.advanced.hidden_dup_fdr = 0.0;
        run_call_from_alignments(&off).expect("the cohort calls with the filter off");
        let unfiltered = comparable(&output);
        std::fs::remove_file(&output).expect("the off run's file makes way for the on run's");

        let mut on = alignments_args(&cohort, &output);
        on.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_alignments(&on).expect("the cohort calls with the filter on");
        let filtered = comparable(&output);

        assert!(
            records(&unfiltered) >= WHAT_THE_FIXTURE_VARIES_AT,
            "the fixture must produce calls or this oracle claims nothing; got {}",
            records(&unfiltered),
        );
        assert_eq!(
            records(&filtered),
            records(&unfiltered),
            "a target nothing reaches must remove no record",
        );
        // **The filter's own lines are there to be stripped.** Without this the oracle would
        // also pass on a run where the filter never ran at all.
        assert!(
            filtered
                .iter()
                .any(|line| line.starts_with("##paralogFilter=")),
            "the on run must say it filtered, or this is not testing the filter",
        );

        assert_eq!(
            without_the_filters_info_fields(&without_the_filters_header_lines(&filtered)),
            unfiltered,
            "what the filter does not flag, it must not change",
        );
    }

    /// The varying cohort walked into psps and set up to fail where the tomato25 run of
    /// 2026-11-17 failed: after calling and scoring, in the writing pass, because genotype
    /// refinement's smallest window does not fit a budget of one byte. The run's scratch goes in a
    /// `--tmp-dir` of its own, returned too.
    fn a_psp_run_that_fails_in_the_writing_pass(
        keep_tmp_on_error: bool,
    ) -> (AVaryingCohort, CallFromPspsArgs, PathBuf) {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");
        let psps = walked_into_psps(&cohort);
        let tmp_dir = cohort.directory.path().join("scratch");
        std::fs::create_dir_all(&tmp_dir).expect("the --tmp-dir");
        let mut args = psps_args(&cohort, &output, &psps, &["one", "two"]);
        args.calling.tmp_dir = Some(tmp_dir.clone());
        args.calling.keep_tmp_on_error = keep_tmp_on_error;
        args.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        args.advanced.refine_genotypes = true;
        args.advanced.refine_window_bytes = 1;
        (cohort, args, tmp_dir)
    }

    /// What a `--tmp-dir` holds after a run: each entry's name, and the names inside it.
    fn what_the_tmp_dir_holds(tmp_dir: &Path) -> Vec<(String, Vec<String>)> {
        let names_in = |directory: &Path| -> Vec<String> {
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
        };
        names_in(tmp_dir)
            .into_iter()
            .map(|name| {
                let inside = names_in(&tmp_dir.join(&name));
                (name, inside)
            })
            .collect()
    }

    /// **`--keep-tmp-on-error`: a run that fails in the writing pass leaves its scratch directory
    /// with the spill in it**, so a person can see what the run had made before it stopped.
    #[test]
    fn a_run_that_fails_keeps_its_scratch_and_spill_when_asked() {
        let (cohort, args, tmp_dir) = a_psp_run_that_fails_in_the_writing_pass(true);

        let failed =
            run_call_from_psps(&args).expect_err("refinement cannot fit a one-byte window");
        let rendered = crate::error_render::format_error_chain(&failed);
        assert!(
            rendered.contains("genotype refinement cannot go on"),
            "the run must fail where the tomato run did, and failed with: {rendered}"
        );

        let held = what_the_tmp_dir_holds(&tmp_dir);
        assert_eq!(held.len(), 1, "one scratch directory is kept: {held:?}");
        let (name, inside) = &held[0];
        assert!(
            name.starts_with("pvc_tmp_"),
            "kept under the run's own name: {name}"
        );
        assert_eq!(
            inside,
            &vec![
                crate::run::paralog_filter::resume::HISTOGRAMS_FILE_NAME.to_owned(),
                "hidden-dup-spill.tmp".to_owned(),
                crate::run::paralog_filter::resume::RESUME_FILE_NAME.to_owned(),
            ],
            "the spill, and what resuming the run needs beside it"
        );
        let spill = tmp_dir.join(name).join("hidden-dup-spill.tmp");
        assert!(
            std::fs::metadata(&spill).expect("the spill is there").len() > 0,
            "the kept spill holds the parked records"
        );
        drop(cohort);
    }

    /// **The parked repeat record tells the filter what stutter moves in each sample, and the
    /// others tell it nothing.** The run is on the stated constants, under which 5 reads in 100
    /// lose a repeat and 5 gain one: about 5 in 100 of the reads showing either listed length come
    /// from the other.
    fn the_parked_repeat_carries_what_stutter_moves(spill: &Path) {
        use crate::run::paralog_filter::SpillReader;
        use crate::stutter_shares::StutterShares;

        let spill = std::fs::File::open(spill).expect("the kept spill opens");
        // The count is the manifest's, so the read stops at the end of the bytes instead.
        let entries: Vec<_> = SpillReader::new(std::io::BufReader::new(spill), u64::MAX)
            .map_while(Result::ok)
            .collect();
        let mut repeats = 0;
        for entry in &entries {
            for sample in &entry.samples {
                if !entry.is_repeat_tract || sample.ref_reads + sample.alt_reads == 0 {
                    assert_eq!(sample.stutter, StutterShares::NONE, "{entry:?}");
                    continue;
                }
                repeats += 1;
                for share in [
                    sample.stutter.reference_as_alternative(),
                    sample.stutter.alternative_as_reference(),
                ] {
                    assert!((0.04..0.07).contains(&share), "{share}: {entry:?}");
                }
            }
        }
        assert!(repeats > 0, "no repeat was parked with reads: {entries:?}");
    }

    /// **`pvc resume-calling` finishes a run that failed in the writing pass from the scratch
    /// directory it kept, and writes the records a run that never failed writes** — the tomato25
    /// failure of 2026-11-22, resumed with a budget refinement fits, against the same run made at
    /// that budget from the start. The header differs only in the command line and the log it
    /// names, which are the failed run's, the run that called; the refinement line states the
    /// budget the resumed run used. The directory is gone once the resumed run has finished.
    #[test]
    fn a_run_resumed_from_its_kept_scratch_writes_what_an_unbroken_run_writes() {
        let (cohort, args, tmp_dir) = a_psp_run_that_fails_in_the_writing_pass(true);
        run_call_from_psps(&args).expect_err("refinement cannot fit a one-byte window");
        let held = what_the_tmp_dir_holds(&tmp_dir);
        assert_eq!(held.len(), 1, "one scratch directory is kept: {held:?}");
        let scratch = tmp_dir.join(&held[0].0);
        the_parked_repeat_carries_what_stutter_moves(&scratch.join("hidden-dup-spill.tmp"));

        let resumed_output = cohort.directory.path().join("resumed.vcf");
        crate::cli::resume_calling::run_resume_calling(
            &crate::cli::resume_calling::ResumeCallingArgs {
                scratch_dir: scratch.clone(),
                output: resumed_output.clone(),
                threads: 0,
                force: false,
                log: Some(cohort.directory.path().join("resumed.log")),
                keep_tmp_on_error: false,
                refine_window_bytes: Some(crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES),
                refine_window_floor: None,
                refine_margin_density: None,
                refine_core_floor: None,
                phase_min_path_agreement: None,
            },
        )
        .expect("the run resumes and finishes");
        assert!(
            !scratch.exists(),
            "a resumed run that finishes removes the directory"
        );

        let mut unbroken = args.clone();
        unbroken.advanced.refine_window_bytes =
            crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES;
        unbroken.calling.keep_tmp_on_error = false;
        unbroken.output = cohort.directory.path().join("unbroken.vcf");
        unbroken.calling.log = Some(cohort.directory.path().join("unbroken.log"));
        run_call_from_psps(&unbroken).expect("the same run at a budget refinement fits");

        let without_the_command_line = |lines: Vec<String>| -> Vec<String> {
            lines
                .into_iter()
                .filter(|line| {
                    !line.starts_with("##commandline=") && !line.starts_with("##pvcLog=")
                })
                .collect()
        };
        let resumed = without_the_command_line(comparable(&resumed_output));
        let unbroken = without_the_command_line(comparable(&unbroken.output));
        assert!(
            records(&unbroken) >= WHAT_THE_FIXTURE_VARIES_AT,
            "the run must call something for the comparison to claim anything"
        );
        assert!(
            unbroken
                .iter()
                .any(|line| line.starts_with("##neighbourEvidence=<ran=yes")),
            "refinement must run, or this does not test resuming it"
        );
        assert_eq!(resumed, unbroken);
        drop(cohort);
    }

    /// The options of `pvc resume-calling` from `scratch` to `output`, with a log of its own.
    fn resuming(scratch: &Path, output: &Path) -> crate::cli::resume_calling::ResumeCallingArgs {
        crate::cli::resume_calling::ResumeCallingArgs {
            scratch_dir: scratch.to_path_buf(),
            output: output.to_path_buf(),
            threads: 0,
            force: false,
            log: Some(output.with_extension("log")),
            keep_tmp_on_error: false,
            refine_window_bytes: None,
            refine_window_floor: None,
            refine_margin_density: None,
            refine_core_floor: None,
            phase_min_path_agreement: None,
        }
    }

    /// The one scratch directory a failed run kept in `tmp_dir`.
    fn the_kept_scratch(tmp_dir: &Path) -> PathBuf {
        let held = what_the_tmp_dir_holds(tmp_dir);
        assert_eq!(held.len(), 1, "one scratch directory is kept: {held:?}");
        tmp_dir.join(&held[0].0)
    }

    /// The lines of a VCF but the two that name the command and the log.
    fn but_for_the_command(output: &Path) -> Vec<String> {
        comparable(output)
            .into_iter()
            .filter(|line| !line.starts_with("##commandline=") && !line.starts_with("##pvcLog="))
            .collect()
    }

    /// **A run that cannot write its VCF after calling keeps the calls, without
    /// `--keep-tmp-on-error`, and its error gives the command that finishes it** — from both
    /// calling commands. A directory where `<output>.tmp` should go stands for any failure of the
    /// writing, a full disk included. The run resumed from the directory fails the same way while
    /// the cause is there, and keeps the directory too; once it is gone, it writes what a run
    /// that never failed writes.
    #[test]
    fn a_run_that_cannot_write_its_vcf_is_finished_by_the_command_its_error_gives() {
        for from_psps in [true, false] {
            let cohort = a_varying_cohort_on_disk();
            let here = cohort.directory.path().to_path_buf();
            let tmp_dir = here.join("scratch");
            std::fs::create_dir_all(&tmp_dir).expect("the --tmp-dir");
            let psps = from_psps.then(|| walked_into_psps(&cohort));
            let run = |output: &Path| -> Result<(), String> {
                let rendered = |error: &(dyn std::error::Error + 'static)| {
                    crate::error_render::format_error_chain(error)
                };
                if let Some(psps) = &psps {
                    let mut args = psps_args(&cohort, output, psps, &["one", "two"]);
                    args.calling.tmp_dir = Some(tmp_dir.clone());
                    args.calling.log = Some(output.with_extension("log"));
                    args.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
                    run_call_from_psps(&args).map_err(|error| rendered(&error))
                } else {
                    let mut args = alignments_args(&cohort, output);
                    args.calling.tmp_dir = Some(tmp_dir.clone());
                    args.calling.log = Some(output.with_extension("log"));
                    args.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
                    run_call_from_alignments(&args).map_err(|error| rendered(&error))
                }
            };
            let output = here.join("calls.vcf");
            let in_the_way = here.join("calls.vcf.tmp");
            std::fs::create_dir(&in_the_way).expect("what stops the writing");

            let error = run(&output).expect_err("the VCF cannot be created");

            let scratch = the_kept_scratch(&tmp_dir);
            let command = format!(
                "`pvc resume-calling --scratch-dir {} --output {} --log {}",
                scratch.display(),
                output.display(),
                here.join("calls.resumed.log").display()
            );
            assert!(error.contains(&command), "{command}\nis not in\n{error}");
            assert!(!output.exists());

            let resumed = crate::cli::resume_calling::ResumeCallingArgs {
                log: Some(here.join("second.log")),
                ..resuming(&scratch, &output)
            };
            let again = crate::cli::resume_calling::run_resume_calling(&resumed)
                .expect_err("the VCF still cannot be created");
            let again = crate::error_render::format_error_chain(&again);
            assert!(
                again.contains("`pvc resume-calling --scratch-dir"),
                "{again}"
            );
            assert_eq!(the_kept_scratch(&tmp_dir), scratch);

            std::fs::remove_dir(&in_the_way).expect("the cause is solved");
            crate::cli::resume_calling::run_resume_calling(
                &crate::cli::resume_calling::ResumeCallingArgs {
                    log: Some(here.join("third.log")),
                    ..resumed
                },
            )
            .expect("the run is finished");
            assert_eq!(what_the_tmp_dir_holds(&tmp_dir), vec![]);

            let unbroken = here.join("unbroken.vcf");
            run(&unbroken).expect("a run that never failed");
            assert!(records(&comparable(&unbroken)) >= WHAT_THE_FIXTURE_VARIES_AT);
            assert_eq!(but_for_the_command(&output), but_for_the_command(&unbroken));
        }
    }

    /// **Stored calls that are damaged or incomplete never become a VCF**: each file of a kept
    /// directory is cut, lengthened, changed or taken away in turn, and resuming refuses it,
    /// writes nothing at the output and leaves the directory. Put back as they were, they finish
    /// the run.
    #[test]
    fn a_damaged_or_partial_scratch_directory_is_refused_and_left() {
        use crate::run::paralog_filter::resume::{HISTOGRAMS_FILE_NAME, RESUME_FILE_NAME};
        let (cohort, mut args, tmp_dir) = a_psp_run_that_fails_in_the_writing_pass(false);
        args.advanced.refine_genotypes = false;
        let in_the_way = cohort.directory.path().join("calls.vcf.tmp");
        std::fs::create_dir(&in_the_way).expect("what stops the writing");
        run_call_from_psps(&args).expect_err("the VCF cannot be created");
        let scratch = the_kept_scratch(&tmp_dir);

        let mut tried = 0;
        let mut refused = |file: &str, what: &str, change: &dyn Fn(&mut Vec<u8>)| {
            let path = scratch.join(file);
            let whole = std::fs::read(&path).expect("the file");
            let mut changed = whole.clone();
            change(&mut changed);
            std::fs::write(&path, &changed).expect("changed");
            tried += 1;
            let output = cohort.directory.path().join(format!("damaged{tried}.vcf"));
            let error =
                crate::cli::resume_calling::run_resume_calling(&resuming(&scratch, &output))
                    .expect_err(&format!("{file}, {what}, must be refused"));
            let error = crate::error_render::format_error_chain(&error);
            assert!(!output.exists(), "{file}, {what}: a VCF was written");
            assert_eq!(the_kept_scratch(&tmp_dir), scratch, "{file}, {what}");
            std::fs::write(&path, &whole).expect("put back");
            error
        };
        for file in ["hidden-dup-spill.tmp", HISTOGRAMS_FILE_NAME] {
            for (what, change) in [
                (
                    "cut",
                    (&|bytes: &mut Vec<u8>| bytes.truncate(bytes.len() / 2)) as &dyn Fn(&mut _),
                ),
                ("emptied", &|bytes: &mut Vec<u8>| bytes.clear()),
                ("longer", &|bytes: &mut Vec<u8>| bytes.push(0)),
            ] {
                let error = refused(file, what, change);
                assert!(
                    error.contains("it is damaged, or was copied only in part"),
                    "{file}, {what}: {error}"
                );
            }
        }
        let error = refused("hidden-dup-spill.tmp", "changed inside", &|bytes| {
            let middle = bytes.len() / 2;
            for byte in &mut bytes[middle..middle + 8] {
                *byte ^= 0xFF;
            }
        });
        assert!(error.contains("could not be read back"), "{error}");
        refused(RESUME_FILE_NAME, "cut", &|bytes| {
            bytes.truncate(bytes.len() / 2);
        });

        for file in [
            "hidden-dup-spill.tmp",
            HISTOGRAMS_FILE_NAME,
            RESUME_FILE_NAME,
        ] {
            let aside = cohort.directory.path().join("aside");
            std::fs::rename(scratch.join(file), &aside).expect("taken away");
            let output = cohort.directory.path().join(format!("without-{file}.vcf"));
            crate::cli::resume_calling::run_resume_calling(&resuming(&scratch, &output))
                .expect_err("a file is missing");
            assert!(!output.exists());
            std::fs::rename(&aside, scratch.join(file)).expect("put back");
        }

        let output = cohort.directory.path().join("finished.vcf");
        crate::cli::resume_calling::run_resume_calling(&resuming(&scratch, &output))
            .expect("the files as they were finish the run");
        assert!(records(&comparable(&output)) >= WHAT_THE_FIXTURE_VARIES_AT);
    }

    /// **A run that finishes removes its scratch directory even with `--keep-tmp-on-error`**:
    /// the same cohort and filter with refinement at its default budget writes its VCF and leaves
    /// nothing behind.
    #[test]
    fn a_run_that_finishes_removes_its_scratch_even_when_asked_to_keep_it_on_error() {
        let (cohort, mut args, tmp_dir) = a_psp_run_that_fails_in_the_writing_pass(true);
        args.advanced.refine_window_bytes =
            crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES;

        run_call_from_psps(&args).expect("the run finishes");

        assert!(
            records(&comparable(&args.output)) >= WHAT_THE_FIXTURE_VARIES_AT,
            "the run must have called something for its scratch to have held anything"
        );
        assert_eq!(what_the_tmp_dir_holds(&tmp_dir), vec![]);
        drop(cohort);
    }

    /// **Spec §10's fourth oracle, with the filter on: one cohort, two modes, one VCF.**
    ///
    /// Its sibling `one_cohort_called_both_ways_gives_one_vcf` runs both modes with the filter
    /// off. This is the same comparison on the filter's path — which is where the two modes each
    /// carry their own copy of the wiring that chooses the sink, takes it apart, runs the last two
    /// passes and prints the report. A divergence between those two copies is invisible to every
    /// other test in the crate.
    #[test]
    fn one_cohort_filtered_both_ways_gives_one_vcf() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        let mut from_alignments_args = alignments_args(&cohort, &output);
        from_alignments_args.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_alignments(&from_alignments_args)
            .expect("the cohort calls from its alignment files, filtered");
        let from_alignments = comparable(&output);

        std::fs::remove_file(&output).expect("the first route's file makes way for the second's");
        let psps = walked_into_psps(&cohort);
        let mut from_psps_args = psps_args(&cohort, &output, &psps, &["one", "two"]);
        from_psps_args.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_psps(&from_psps_args).expect("the stored cohort calls, filtered");
        let from_psps = comparable(&output);

        assert!(
            records(&from_alignments) >= WHAT_THE_FIXTURE_VARIES_AT,
            "the fixture must produce calls or this comparison claims nothing; got {}",
            records(&from_alignments),
        );
        assert!(
            from_alignments
                .iter()
                .any(|line| line.starts_with("##paralogFilter=")),
            "both runs must have filtered, or this is the unfiltered comparison again",
        );
        assert_eq!(
            from_alignments, from_psps,
            "one cohort filtered two ways must give one VCF, whole",
        );
    }

    /// Sample `one`'s `GT` and `PS` at each record, by `POS`.
    fn first_samples_phase(lines: &[String]) -> Vec<(u64, String, String)> {
        samples_phase(lines, 0)
    }

    /// One sample's `GT` and `PS` at each record, by `POS`.
    fn samples_phase(lines: &[String], sample: usize) -> Vec<(u64, String, String)> {
        lines
            .iter()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let columns: Vec<&str> = line.split('\t').collect();
                let keys: Vec<&str> = columns[8].split(':').collect();
                let values: Vec<&str> = columns[9 + sample].split(':').collect();
                let value_of = |key: &str| {
                    keys.iter()
                        .position(|name| *name == key)
                        .and_then(|at| values.get(at))
                        .map_or(String::new(), |value| (*value).to_owned())
                };
                (
                    columns[1].parse().expect("a POS"),
                    value_of("GT"),
                    value_of("PS"),
                )
            })
            .collect()
    }

    /// **Reads phase the first sample's two sites together, and the same phase comes out of
    /// either route, at one thread or four, and with the hidden-duplication filter on or off**
    /// (read phase spec §2.6, §7.5).
    ///
    /// The first sample is heterozygous at 121 and 161 (1-based), in cis on the same reads, about a
    /// dozen of which cover both: the two are written `0|1` in the phase set 121. Two samples are
    /// too few for refinement, so this is phase from reads alone. It is one corner of the range —
    /// twenty reads a position, single-end reads 100 bases long — and it pins the route the read
    /// alleles take, not how often reads phase.
    #[test]
    fn reads_phase_a_pair_alike_whatever_the_route_the_threads_or_the_filter() {
        let cohort = a_varying_cohort_with_a_phased_pair_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        let mut one_thread = alignments_args(&cohort, &output);
        one_thread.calling.threads = 1;
        run_call_from_alignments(&one_thread).expect("the cohort calls on one thread");
        let from_alignments = comparable(&output);
        let phase = first_samples_phase(&from_alignments);
        let at = |position: u64| {
            phase
                .iter()
                .find(|(pos, _, _)| *pos == position)
                .map(|(_, genotype, phase_set)| (genotype.as_str(), phase_set.as_str()))
        };
        let first = FIRST_SAMPLES_SUBSTITUTION as u64 + 1;
        let second = FIRST_SAMPLES_SECOND_SUBSTITUTION as u64 + 1;
        assert_eq!(at(first), Some(("0|1", "121")), "{phase:?}");
        assert_eq!(at(second), Some(("0|1", "121")), "{phase:?}");

        let mut four_threads = alignments_args(&cohort, &output);
        four_threads.calling.threads = 4;
        run_call_from_alignments(&four_threads).expect("the cohort calls on four threads");
        assert_eq!(
            comparable(&output),
            from_alignments,
            "one thread and four write one VCF"
        );

        let from_psps = called_from_psps(&cohort, &output, &["one", "two"]);
        assert_eq!(
            from_psps, from_alignments,
            "both routes write one VCF, phase included"
        );

        let mut filtered = alignments_args(&cohort, &output);
        filtered.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_alignments(&filtered).expect("the cohort calls, filtered");
        assert_eq!(
            without_the_filters_info_fields(&without_the_filters_header_lines(&comparable(
                &output
            ))),
            from_alignments,
            "the filter, flagging nothing, leaves the phase as it was: the fragments reach pass \
             three through the spill",
        );
    }

    /// **At ploidy four no stage reads fragments, so none is gathered, and both routes write one
    /// VCF with the hidden-duplication filter off or on** (read phase spec §2.4, §2.6).
    ///
    /// The cohort is the phased pair's: at ploidy two its reads phase the first sample's two
    /// sites, as the test above pins. At four neither refinement nor phase from reads alone runs,
    /// so the run gathers no fragments — no read alleles at calling, no records held for the reads
    /// after them, an empty fragments section in every spill entry. This runs that path end to end
    /// through both routes and the spill, and checks the file holds no `PS`. That the records are
    /// the same with fragments gathered or not is pinned by the drivers' own tests.
    #[test]
    fn at_ploidy_four_no_fragments_are_gathered_and_both_routes_and_the_filter_agree() {
        let cohort = a_varying_cohort_with_a_phased_pair_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        let mut tetraploid = alignments_args(&cohort, &output);
        tetraploid.calling.ploidy = Some(4);
        run_call_from_alignments(&tetraploid).expect("the cohort calls at ploidy four");
        let from_alignments = comparable(&output);
        assert!(records(&from_alignments) > 0, "{from_alignments:?}");
        assert!(
            first_samples_phase(&from_alignments)
                .iter()
                .all(|(_, genotype, phase_set)| !genotype.contains('|') && phase_set.is_empty()),
            "nothing phases at ploidy four: {from_alignments:?}"
        );

        std::fs::remove_file(&output).expect("the first route wrote the file this one replaces");
        let psps = walked_into_psps(&cohort);
        let mut from_psps = psps_args(&cohort, &output, &psps, &["one", "two"]);
        from_psps.calling.ploidy = Some(4);
        run_call_from_psps(&from_psps).expect("the stored cohort calls at ploidy four");
        assert_eq!(
            comparable(&output),
            from_alignments,
            "both routes write one VCF at ploidy four"
        );

        let mut filtered = tetraploid;
        filtered.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_alignments(&filtered).expect("the cohort calls at ploidy four, filtered");
        assert_eq!(
            without_the_filters_info_fields(&without_the_filters_header_lines(&comparable(
                &output
            ))),
            from_alignments,
            "the filter, flagging nothing, writes the records the unfiltered run does, through a \
             spill that parks no fragments",
        );
    }

    /// **With more than 32 reads a sample at the linked records, so the read cap decides which
    /// reads phase, both routes write one VCF, and a `--regions` run over one walked region writes
    /// that region's records as the whole-contig run does** (read phase spec §2.4, §7.5).
    ///
    /// The second sample's pair, at 456 and 496, lies in the walked region after the repeat tract:
    /// a whole-contig run numbers its reads after every read of the first region, a `--regions` run
    /// over that region alone from zero. The cap keys on a read's rank in its region, the same in
    /// both. Every read here carries the pair in cis, so this pins the route and the numbering
    /// the cap sees end to end; which reads the cap keeps is pinned by
    /// `read_phase::capture`'s tests and the walker's rank oracle.
    #[test]
    fn with_the_read_cap_binding_both_routes_and_a_regions_run_write_one_phase() {
        let cohort = a_deep_varying_cohort_with_phased_pairs_on_disk();
        let output = cohort.directory.path().join("calls.vcf");
        let whole = called_from_alignments(&cohort, &output);

        let at = |lines: &[String], sample: usize, position: u64| {
            samples_phase(lines, sample)
                .into_iter()
                .find(|(pos, _, _)| *pos == position)
                .map(|(_, genotype, phase_set)| (genotype, phase_set))
        };
        let pair =
            |genotype: &str, phase_set: &str| Some((genotype.to_owned(), phase_set.to_owned()));
        assert_eq!(at(&whole, 0, 121), pair("0|1", "121"));
        assert_eq!(at(&whole, 0, 161), pair("0|1", "121"));
        assert_eq!(at(&whole, 1, 456), pair("0|1", "456"));
        assert_eq!(at(&whole, 1, 496), pair("0|1", "456"));
        let depth_at_121: u32 = whole
            .iter()
            .find(|line| line.starts_with("chrV\t121\t"))
            .and_then(|line| line.split('\t').nth(9))
            .and_then(|column| column.split(':').nth(2))
            .and_then(|depth| depth.parse().ok())
            .expect("a DP at 121");
        assert!(depth_at_121 > 32, "the cap must bind: DP {depth_at_121}");

        let from_psps = called_from_psps(&cohort, &output, &["one", "two"]);
        assert_eq!(
            from_psps, whole,
            "both routes write one VCF with the cap binding"
        );

        // The walked region after the tract alone: 221 to 600, 1-based.
        let bed = cohort.directory.path().join("after_the_tract.bed");
        std::fs::write(&bed, format!("chrV\t{}\t600\n", TRACT.1)).expect("the BED writes");
        let mut regions = alignments_args(&cohort, &output);
        regions.regions = Some(bed);
        run_call_from_alignments(&regions).expect("the region calls");
        let in_region = |lines: &[String]| -> Vec<String> {
            lines
                .iter()
                .filter(|line| !line.starts_with('#'))
                .filter(|line| {
                    line.split('\t')
                        .nth(1)
                        .and_then(|position| position.parse::<usize>().ok())
                        .is_some_and(|position| position > TRACT.1)
                })
                .cloned()
                .collect()
        };
        let alone = comparable(&output);
        assert_eq!(at(&alone, 1, 456), pair("0|1", "456"));
        assert_eq!(
            in_region(&alone),
            in_region(&whole),
            "the region's records, phase included, as the whole-contig run writes them"
        );
    }

    /// **The walked region's first id reaches the read cap, end to end** (read phase spec §2.4,
    /// §7.5; review M5): the deep cohort is walked into psps whole, and over the walked region
    /// after the tract alone, as `--regions` walks it. A whole walk numbers that region's reads
    /// after every read of the first region, a `--regions` walk from zero. At every one of the
    /// second sample's records there with more than 32 reads, the merge's own capture, read as
    /// `(read − the record's chain_id_base, allele)`, is the same 32 entries both ways.
    ///
    /// A cap keyed on raw ids keeps different reads in the two walks, so this fails if the
    /// generator stamps the wrong base, the psp loses it, or the merge does not pass it to the
    /// cap. (The VCF-level test above cannot: every read there is cis, so any 32 phase alike.)
    #[test]
    fn the_cap_keeps_the_same_ranks_whole_contig_and_regions() {
        use crate::psp::PspReader;
        use crate::run::cohort_merge::build::captured_at_one_record;

        let cohort = a_deep_varying_cohort_with_phased_pairs_on_disk();
        let bed = cohort.directory.path().join("after_the_tract.bed");
        std::fs::write(&bed, format!("chrV\t{}\t600\n", TRACT.1)).expect("the BED writes");
        let setting = crate::run::RepeatGroundSetting::StrPaths;
        let whole = walked_into_psps_over(&cohort, setting, None, "psps_whole");
        let alone = walked_into_psps_over(&cohort, setting, Some(bed), "psps_after_the_tract");

        let deep_records = |directory: &Path| {
            let mut psp =
                PspReader::open(&psp_path_for(directory, "two")).expect("the sample's psp opens");
            psp.records()
                .expect("its records walk")
                .map(|found| found.expect("a record reads").record.expect("a built body"))
                .filter(|record| record.region.start.get() > TRACT.1 as u64)
                .filter(|record| {
                    record
                        .observations
                        .iter()
                        .map(|sequence| sequence.chain_ids.len())
                        .sum::<usize>()
                        > crate::read_phase::capture::READ_ALLELES_KEPT
                })
                .collect::<Vec<_>>()
        };
        let ranks = |record: &crate::locus_generation::SampleLocusObservations| {
            captured_at_one_record(record)
                .into_iter()
                .map(|(read, allele)| (read.wrapping_sub(record.chain_id_base), allele))
                .collect::<Vec<_>>()
        };
        let (from_whole, from_alone) = (deep_records(&whole), deep_records(&alone));
        assert!(
            !from_alone.is_empty(),
            "the region has records the cap binds at"
        );
        assert_eq!(from_whole.len(), from_alone.len());
        for (in_whole, in_alone) in from_whole.iter().zip(&from_alone) {
            assert_eq!(in_whole.region, in_alone.region);
            assert_ne!(
                in_whole.chain_id_base, in_alone.chain_id_base,
                "the whole walk numbers this region after the first, or the test cannot fail"
            );
            let kept = ranks(in_alone);
            assert_eq!(kept.len(), crate::read_phase::capture::READ_ALLELES_KEPT);
            assert_eq!(ranks(in_whole), kept, "at {:?}", in_whole.region);
        }
    }

    /// **Spec §10's third oracle: the drop-mode file is the tag-mode file without its tagged
    /// lines.**
    ///
    /// The two runs differ in one flag, so every difference between their files must be a record
    /// the filter flagged — and in tag mode those records are still there, carrying the filter's
    /// id. **On this fixture nothing is flagged**, so what the oracle proves here is the weaker
    /// half: that asking to tag rather than drop changes nothing else about the file. The
    /// stronger half needs a cohort with a real duplication in it, which is the plan's D milestone.
    #[test]
    fn the_dropping_file_is_the_tagging_file_without_its_tagged_lines() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        let mut dropping = alignments_args(&cohort, &output);
        dropping.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        run_call_from_alignments(&dropping).expect("the cohort calls, dropping");
        let dropped = comparable(&output);
        std::fs::remove_file(&output).expect("the dropping run's file makes way");

        let mut tagging = alignments_args(&cohort, &output);
        tagging.advanced.hidden_dup_fdr = A_TARGET_NO_RECORD_REACHES;
        tagging.advanced.hidden_dup_tag = true;
        run_call_from_alignments(&tagging).expect("the cohort calls, tagging");
        let tagged = comparable(&output);

        let untagged: Vec<String> = tagged
            .iter()
            .filter(|line| line.starts_with('#') || !line.contains("hiddenDup\t"))
            .cloned()
            .collect();
        assert_eq!(
            untagged, dropped,
            "the tag-mode file without its tagged records must be the drop-mode file",
        );
    }

    /// **How many records the fixture must at least produce**: one at each sample's own
    /// substitution, and one at the repeat tract the first sample shortens.
    const WHAT_THE_FIXTURE_VARIES_AT: usize = 3;

    /// **Every record sits where the fixture varies, and every place it varies has a record.**
    ///
    /// The positions are 1-based in a VCF and 0-based in the fixture, and the tract's record
    /// starts one base before the tract so that a deletion has an anchoring base — so this
    /// compares against the three the fixture declares, allowing that one base of slack.
    fn the_records_are_where_the_fixture_varies(lines: &[String]) {
        let mut at: Vec<u64> = lines
            .iter()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                line.split('\t')
                    .nth(1)
                    .expect("a record names its position")
                    .parse()
                    .expect("a VCF position is a number")
            })
            .collect();
        at.sort_unstable();
        // The tract is called over its flank window (`region_typing::widen_str_ground`), and the
        // writer's last step trims its record to the bases that change (`vcf::str_split`): the
        // fixture's repeat-length change is written at the tract's first base.
        let varies_at = [
            FIRST_SAMPLES_SUBSTITUTION as u64 + 1,
            TRACT.0 as u64 + 1,
            SECOND_SAMPLES_SUBSTITUTION as u64 + 1,
        ];
        assert_eq!(
            at.len(),
            varies_at.len(),
            "one record a place the fixture varies, and got {at:?} against {varies_at:?}",
        );
        for (found, expected) in at.iter().zip(varies_at) {
            assert!(
                found.abs_diff(expected) <= 1,
                "a record at {found} where the fixture varies at {expected}; all of them: \
                 {at:?} against {varies_at:?}",
            );
        }
    }

    /// **The fixture's ground is typed the way its doc says it is**, and this assertion is what
    /// keeps that true rather than a reader's word.
    ///
    /// Three regions: ordinary sequence, the deliberate repeat tract, ordinary sequence. Two
    /// things could break it silently, and both would leave the oracle green while it stopped
    /// testing what it claims — the tract falling below its floor and the whole contig becoming
    /// generic again, or the generator's own sequence drifting a base and some other stretch
    /// crossing a floor. Measured on the shipped sequence: the longest accidental tandem stretch
    /// is 5.5 copies of a period-2 motif, one copy short of its six-copy floor.
    #[test]
    fn the_fixtures_ground_is_typed_as_its_doc_says() {
        use crate::cli::run_ground::{self, GroundRequest, RepeatRouting};
        use crate::region_typing::RegionKind;

        let cohort = a_varying_cohort_on_disk();
        let request = GroundRequest {
            reference: &cohort.reference,
            catalog: Some(&cohort.catalog),
            regions: None,
            routing: RepeatRouting {
                min_copies: MinCopies::default(),
                min_period: DEFAULT_MIN_PERIOD,
                max_period: DEFAULT_MAX_PERIOD,
                max_str_len: DEFAULT_MAX_STR_LEN,
                max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
                min_purity: DEFAULT_MIN_PURITY,
            },
            setting: crate::run::RepeatGroundSetting::StrPaths,
        };
        let (_info, with_checksums) = the_references_two_views(&cohort.reference);
        let analysed = run_ground::analysed_regions(&request, &with_checksums.contig_list())
            .expect("the whole reference");
        let segmentation =
            run_ground::segments_over(&request, &analysed, &with_checksums).expect("it types");

        let kinds: Vec<(u64, u64, bool)> = segmentation
            .segments()
            .iter()
            .map(|region| {
                (
                    region.region.start.get(),
                    region.region.end.get(),
                    matches!(region.kind, RegionKind::SsrSegment(_)),
                )
            })
            .collect();
        assert_eq!(
            kinds.len(),
            3,
            "ordinary sequence, the tract, ordinary sequence — and got {kinds:?}",
        );
        assert!(
            !kinds[0].2 && kinds[1].2 && !kinds[2].2,
            "only the middle region is a repeat tract, and got {kinds:?}",
        );
        // Its region is the tract widened over the flank window on each side
        // (`region_typing::widen_str_ground`); the fixture's flanks have room for all of it.
        let window = crate::region_typing::STR_WINDOW_FLANK_BP;
        assert_eq!(
            (kinds[1].0, kinds[1].1),
            (TRACT.0 as u64 + 1 - window, TRACT.1 as u64 + window),
            "the tract is where the fixture put it, widened, 1-based and inclusive: {kinds:?}",
        );
    }

    // ------------------------------------------------------------------ satellites

    /// The satellite cohort's ground under one setting: each region's span and whether it is
    /// generic, and how many satellite bases were handed to the generic path.
    fn the_satellite_cohorts_ground(
        cohort: &AVaryingCohort,
        setting: crate::run::RepeatGroundSetting,
    ) -> (Vec<(u64, u64, bool)>, u64) {
        use crate::cli::run_ground::{self, GroundRequest, RepeatRouting};
        use crate::region_typing::RegionKind;

        let request = GroundRequest {
            reference: &cohort.reference,
            catalog: Some(&cohort.catalog),
            regions: None,
            routing: RepeatRouting {
                min_copies: MinCopies::default(),
                min_period: DEFAULT_MIN_PERIOD,
                max_period: DEFAULT_MAX_PERIOD,
                max_str_len: DEFAULT_MAX_STR_LEN,
                max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
                min_purity: DEFAULT_MIN_PURITY,
            },
            setting,
        };
        let (_info, with_checksums) = the_references_two_views(&cohort.reference);
        let analysed = run_ground::analysed_regions(&request, &with_checksums.contig_list())
            .expect("the whole reference");
        let segmentation =
            run_ground::segments_over(&request, &analysed, &with_checksums).expect("it types");
        let regions = segmentation
            .segments()
            .iter()
            .map(|region| {
                (
                    region.region.start.get(),
                    region.region.end.get(),
                    region.kind == RegionKind::Generic,
                )
            })
            .collect();
        (regions, segmentation.satellite_bases_on_the_generic_path())
    }

    /// **The satellite cohort's ground has a satellite by default, and none under
    /// `--call-satellites`**, where the satellite and the ordinary sequence either side of it are
    /// one generic region — the merge the plan rests on, through the real catalog.
    #[test]
    fn under_call_satellites_the_satellite_is_one_generic_region_with_its_neighbours() {
        use crate::run::RepeatGroundSetting;

        let cohort = a_varying_cohort_with_a_satellite_on_disk();
        let (satellite_start, satellite_end) = (SATELLITE.0 as u64 + 1, SATELLITE.1 as u64);

        let (by_default, none_handed) =
            the_satellite_cohorts_ground(&cohort, RepeatGroundSetting::StrPaths);
        assert_eq!(
            by_default.len(),
            5,
            "ordinary sequence, the tract, ordinary sequence, the satellite, ordinary sequence — \
             and got {by_default:?}",
        );
        assert_eq!(
            (by_default[3].0, by_default[3].1, by_default[3].2),
            (satellite_start, satellite_end, false),
            "the satellite is typed where the fixture put it: {by_default:?}",
        );
        assert_eq!(none_handed, 0);

        let (calling_satellites, handed) =
            the_satellite_cohorts_ground(&cohort, RepeatGroundSetting::CallSatellites);
        assert_eq!(
            calling_satellites,
            vec![
                by_default[0],
                by_default[1],
                (by_default[2].0, by_default[4].1, true),
            ],
            "the tract is left alone, and everything after it is one generic region",
        );
        assert_eq!(handed, satellite_end - satellite_start + 1);
    }

    /// **A variant on a satellite is called only under `--call-satellites`, and both routes call
    /// it alike.** The second sample's substitution lies inside the fixture's satellite: a
    /// default run leaves that ground uncalled, and the option hands it to the SNP/indel model.
    /// The psp route must record the setting and follow it, so the two VCFs are one.
    #[test]
    fn a_variant_on_a_satellite_is_called_under_call_satellites_by_both_routes_alike() {
        let cohort = a_varying_cohort_with_a_satellite_on_disk();
        let output = cohort.directory.path().join("calls.vcf");
        let on_the_satellite = |lines: &[String]| -> Vec<u64> {
            lines
                .iter()
                .filter(|line| !line.starts_with('#'))
                .map(|line| {
                    line.split('\t')
                        .nth(1)
                        .expect("a record names its position")
                        .parse::<u64>()
                        .expect("a VCF position is a number")
                })
                .filter(|position| (SATELLITE.0 as u64..=SATELLITE.1 as u64).contains(position))
                .collect()
        };

        let by_default = called_from_alignments(&cohort, &output);
        assert_eq!(
            on_the_satellite(&by_default),
            Vec::<u64>::new(),
            "a default run calls nothing on satellite ground",
        );

        let mut args = alignments_args(&cohort, &output);
        args.call_satellites = true;
        run_call_from_alignments(&args).expect("the cohort calls with --call-satellites");
        let from_alignments = comparable(&output);
        assert_eq!(
            on_the_satellite(&from_alignments),
            vec![SECOND_SAMPLES_SUBSTITUTION as u64 + 1],
            "the substitution on the satellite is called, and nothing else there",
        );

        std::fs::remove_file(&output).expect("the first route wrote the file this one replaces");
        let psps = walked_into_psps_under(&cohort, crate::run::RepeatGroundSetting::CallSatellites);
        run_call_from_psps(&psps_args(&cohort, &output, &psps, &["one", "two"]))
            .expect("the stored cohort calls");
        assert_eq!(
            from_alignments,
            comparable(&output),
            "direct mode and psp mode give one VCF under --call-satellites",
        );
    }

    /// **`--generic-path-only` needs no catalog, and both routes call alike under it.** The
    /// catalog file is deleted before either route runs, so a route that still reached for one
    /// fails here. The whole contig is one generic region; every variant the fixture carries —
    /// the tract's length variant, the substitution on the satellite and the other — is called by
    /// the SNP/indel model, so no record carries the repeat path's `RU` annotation.
    #[test]
    fn under_generic_path_only_no_catalog_is_read_and_both_routes_call_alike() {
        use crate::run::RepeatGroundSetting;

        let cohort = a_varying_cohort_with_a_satellite_on_disk();
        std::fs::remove_file(&cohort.catalog).expect("the fixture wrote a catalog");
        let (ground, handed) =
            the_satellite_cohorts_ground(&cohort, RepeatGroundSetting::GenericPathOnly);
        assert_eq!(ground, vec![(1, VARYING_CONTIG.1 as u64, true)]);
        assert_eq!(handed, 0, "no satellite was typed, so none was handed over");

        let output = cohort.directory.path().join("calls.vcf");
        let mut args = alignments_args(&cohort, &output);
        args.catalog = None;
        args.generic_path_only = true;
        run_call_from_alignments(&args).expect("the cohort calls with no catalog on disk");
        let from_alignments = comparable(&output);

        let positions: Vec<u64> = from_alignments
            .iter()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                line.split('\t')
                    .nth(1)
                    .expect("a record names its position")
                    .parse()
                    .expect("a VCF position is a number")
            })
            .collect();
        for (varies_at, what) in [
            (
                FIRST_SAMPLES_SUBSTITUTION as u64 + 1,
                "the first sample's substitution",
            ),
            (TRACT.0 as u64, "the tract's length variant"),
            (
                SECOND_SAMPLES_SUBSTITUTION as u64 + 1,
                "the substitution on the satellite",
            ),
        ] {
            assert!(
                positions
                    .iter()
                    .any(|position| position.abs_diff(varies_at) <= 2),
                "{what}, near {varies_at}, is called: {positions:?}",
            );
        }
        assert!(
            from_alignments
                .iter()
                .filter(|line| !line.starts_with('#'))
                .all(|line| !line.contains("RU=")),
            "no record comes from the repeat path:\n{}",
            from_alignments.join("\n"),
        );

        std::fs::remove_file(&output).expect("the first route wrote the file this one replaces");
        let psps = walked_into_psps_under(&cohort, RepeatGroundSetting::GenericPathOnly);
        let mut stored = psps_args(&cohort, &output, &psps, &["one", "two"]);
        stored.catalog = None;
        run_call_from_psps(&stored).expect("the stored cohort calls with no catalog on disk");
        assert_eq!(
            from_alignments,
            comparable(&output),
            "direct mode and psp mode give one VCF under --generic-path-only",
        );

        // **A catalog named for these psps is refused**: they read none, so it could only
        // disagree with them.
        let mut named = psps_args(&cohort, &output, &psps, &["one", "two"]);
        named.catalog = Some(cohort.catalog.clone());
        let refused = run_call_from_psps(&named).expect_err("a catalog the psps never read");
        assert!(
            refused.to_string().contains("--generic-path-only"),
            "the refusal says why: {refused}"
        );
    }

    /// The reference as a run holds it: opened for bases, and read to the end for its per-contig
    /// checksums. The catalog check needs the second.
    fn the_references_two_views(
        fasta: &Path,
    ) -> (
        std::sync::Arc<crate::reference_info::ReferenceInfo>,
        std::sync::Arc<crate::reference_info::ReferenceInfo>,
    ) {
        use crate::reference_info::{
            ReferenceCheck, ReferenceInfoCache, read_reference_verifying_or_creating_fai,
        };
        let cache = std::sync::Arc::new(ReferenceInfoCache::new());
        let (info, verify) = read_reference_verifying_or_creating_fai(
            &cache,
            fasta.to_path_buf(),
            ReferenceCheck::VerifyAgainstIndex,
        )
        .expect("the fixture's reference reads");
        let with_checksums = match verify {
            Some(handle) => handle.join().expect("it verifies"),
            None => std::sync::Arc::clone(&info),
        };
        (info, with_checksums)
    }

    /// **The same cohort under a parameters file whose read groups differ**, called both ways,
    /// gives one VCF — and unlike the defaults run above, this one can see which read group a
    /// read belongs to.
    ///
    /// **Why it exists**: each sample's psp numbers its own read groups from zero, and the
    /// calling run merges those tables into one run-wide numbering (spec §6.2). Under
    /// `--defaults` every group is scored with the same numbers, so dropping that renumbering
    /// changes no genotype and the comparison above stays green — measured. Give the three
    /// groups different base-quality multipliers and the identity reaches every likelihood, so a
    /// read scored against another group's calibration moves the record it is in.
    ///
    /// **Since 2026-12-09 every run's multipliers are 1, `recalibrated`**, so no run of its own
    /// gives read groups different ones; the edit below supplies them, which a file may legally
    /// carry and a run applies on top of each read group's recalibration table.
    ///
    /// It is also the only place psp mode's supplied-parameters path is compared against direct
    /// mode's: the by-name match of samples and read groups (spec §6.2, §12.5), the reference
    /// binding, and the numbers reaching the calling loop.
    #[test]
    fn one_cohort_called_both_ways_under_read_groups_that_score_differently_gives_one_vcf() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        // A defaults run writes the file this test then edits — the shape spec §7 invites, and
        // the only way to get a parameters file naming exactly this cohort's read groups.
        called_from_alignments(&cohort, &output);
        let parameters = cohort.directory.path().join("differing.parameters.toml");
        std::fs::rename(
            crate::cli::calling_run::parameters_the_run_logged(
                &output,
                Some(&output.with_extension("log")),
            ),
            &parameters,
        )
        .expect("the file moves");
        make_the_read_groups_score_differently(&parameters);

        // **psp mode first**: its windowed inbreeding (on by default) adds `[autozygosity]` to the
        // parameters file, and the VCF header records the file's md5; called second, direct mode
        // reads the same file and the two headers can be compared whole.
        let from_psps = called_from_psps_under(&cohort, &output, &["one", "two"], &parameters);
        let from_alignments = called_from_alignments_under(&cohort, &output, &parameters);

        the_records_are_where_the_fixture_varies(&from_alignments);
        assert_eq!(
            from_alignments, from_psps,
            "the same cohort under the same parameters must give the same VCF, whole",
        );
    }

    /// **The same cohort under a parameters file holding misplacement tables**, called both ways,
    /// gives one VCF.
    ///
    /// `estimate-parameters` writes a `[misplacement]` row for every read group of a sample of 15
    /// reads a position or more. Until 2026-12-20 `call-from-psps` scored with those rows and
    /// `call-from-alignments` set every table absent, so on 16 tomato samples the two routes
    /// differed in 3,346 VCF lines (`doc/devel/reports/reviews/principled_2026-12-20_evaluation.md`,
    /// finding 1). The fixture is too shallow for `estimate-parameters` to write such a row, so the
    /// row is written here: a fitted table and a foreign share for sample `one`'s first read group.
    #[test]
    fn one_cohort_called_both_ways_under_misplacement_tables_gives_one_vcf() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");
        let without_tables = called_from_alignments(&cohort, &output);
        let parameters = cohort.directory.path().join("misplacement.parameters.toml");
        std::fs::rename(
            crate::cli::calling_run::parameters_the_run_logged(
                &output,
                Some(&output.with_extension("log")),
            ),
            &parameters,
        )
        .expect("the file moves");
        let mut text = std::fs::read_to_string(&parameters).expect("the parameters file reads");
        assert!(
            !text.contains("[misplacement]"),
            "the defaults run of this fixture writes no misplacement rows; the test adds its own"
        );
        // Every read group of the fixture gets a row: `call-from-psps` refuses a file that lacks
        // one for a deep read group. Sample `one`'s first read group is the one given a table
        // and a share that move its reads' scores.
        let row = |sample: &str, read_group: u32, floor: f64, share: f64| {
            format!(
                "    {{ sample = \"{sample}\", read_group = {read_group}, top_mapq = 60, \
                 fragment_bound = 500, paired = true, fitted_from = \"own_reads\", sites = 40, \
                 floor = {floor:?}, foreign_share = {share:?}, foreign_share_from = \"floor\", \
                 fitted_by = \"estimate_parameters\", expected_reference_in_foreign = 0.5, \
                 reference_in_foreign_positions = 20 }},\n"
            )
        };
        text.push_str("\n[misplacement]\nread_groups = [\n");
        text.push_str(&row("one", 0, 0.002, 0.004));
        text.push_str(&row("one", 1, 1e-7, 2e-7));
        text.push_str(&row("two", 0, 1e-7, 2e-7));
        text.push_str(
            "]\nclasses = [\n    \
             { sample = \"one\", read_group = 0, mapq_part = 26, mate = \"in_place\", \
             chance = 0.002, warrant = \"fitted\", reads = 500.0 },\n]\n",
        );
        std::fs::write(&parameters, text).expect("the parameters file rewrites");

        // psp mode first, as in the test above: its first pass adds to the file, and direct mode
        // then reads the same file.
        let from_psps = called_from_psps_under(&cohort, &output, &["one", "two"], &parameters);
        let from_alignments = called_from_alignments_under(&cohort, &output, &parameters);

        the_records_are_where_the_fixture_varies(&from_alignments);
        let calls = |lines: &[String]| -> Vec<String> {
            lines
                .iter()
                .filter(|line| !line.starts_with('#'))
                .cloned()
                .collect()
        };
        assert_ne!(
            calls(&from_psps),
            calls(&without_tables),
            "the tables must change the calls, or this comparison claims nothing",
        );
        assert_eq!(
            from_alignments, from_psps,
            "the same cohort under the same misplacement tables must give the same VCF, whole",
        );
    }

    /// Give each read group its own base-quality multiplier, so that which group a read belongs
    /// to reaches the genotype it is scored into.
    ///
    /// **Three different numbers and none of them 1**, the recalibrated multiplier the defaults
    /// run wrote: a file that left any group at 1 would score that group's reads exactly as the
    /// defaults run did, and a mis-attribution into it would be invisible again. **Each is
    /// warranted `supplied`**, as a person editing the file would mark it — a number the run was
    /// handed, which a file may legally carry and a run applies.
    fn make_the_read_groups_score_differently(parameters: &Path) {
        let text = std::fs::read_to_string(parameters).expect("the parameters file reads");
        let the_recalibrated = format!(
            "value = {:?}, warrant = \"recalibrated\"",
            crate::calling::likelihood::ReadGroupCalibration::recalibrated().scale
        );
        let mut rewritten = String::with_capacity(text.len());
        for line in text.lines() {
            let multiplier =
                ["0.25", "2.5", "4.0"]
                    .iter()
                    .enumerate()
                    .find_map(|(group, value)| {
                        line.contains(&format!(
                            "{{ read_group = {group}, error_probability_multiplier"
                        ))
                        .then_some(*value)
                    });
            match multiplier {
                Some(value) => rewritten.push_str(&line.replace(
                    &the_recalibrated,
                    &format!("value = {value}, warrant = \"supplied\""),
                )),
                None => rewritten.push_str(line),
            }
            rewritten.push('\n');
        }
        assert!(
            rewritten.contains("value = 0.25, warrant = \"supplied\"")
                && rewritten.contains("value = 2.5, warrant = \"supplied\"")
                && rewritten.contains("value = 4.0, warrant = \"supplied\""),
            "all three read groups must have been given their own multiplier:\n{rewritten}",
        );
        std::fs::write(parameters, rewritten).expect("the parameters file rewrites");
    }

    /// [`called_from_alignments`], under a supplied parameters file rather than the defaults.
    fn called_from_alignments_under(
        cohort: &AVaryingCohort,
        output: &Path,
        parameters: &Path,
    ) -> Vec<String> {
        let mut args = alignments_args(cohort, output);
        args.parameters = Some(parameters.to_path_buf());
        args.defaults = false;
        run_call_from_alignments(&args).expect("the cohort calls under the supplied numbers");
        comparable(output)
    }

    /// [`called_from_psps`], under a supplied parameters file rather than the defaults.
    fn called_from_psps_under(
        cohort: &AVaryingCohort,
        output: &Path,
        samples: &[&str],
        parameters: &Path,
    ) -> Vec<String> {
        std::fs::remove_file(output).expect("the first route wrote the file this one replaces");
        let psps = walked_into_psps(cohort);
        let mut args = psps_args(cohort, output, &psps, samples);
        args.parameters = Some(parameters.to_path_buf());
        args.defaults = false;
        // The supplied file is built by the test and says nothing about inbreeding segments;
        // the other route, `call-from-alignments`, calls without them too.
        args.no_inbreeding_segments = true;
        run_call_from_psps(&args).expect("the stored cohort calls under the supplied numbers");
        assert!(
            output.is_file(),
            "the stored cohort's run must have written it"
        );
        comparable(output)
    }

    // -----------------------------------------------------------------
    // The run-level invariances (spec §12.6, §12.7, §12.9)
    // -----------------------------------------------------------------

    /// **The order the psps are named in does not change the calls** (spec §12.6).
    ///
    /// **What it proves is that nothing joins by position.** Every per-sample number a run
    /// carries — the inbreeding coefficient, the read-group calibration, the column a genotype
    /// is written into — is keyed by the sample's name, and a run that joined any of them by the
    /// order its arguments arrived in would give a reordered cohort another sample's numbers
    /// with nothing failing. That is the failure this test exists for, and it is invisible in a
    /// VCF: every field would be in range and every column would have a genotype.
    ///
    /// **Sample for sample, not line for line.** The columns follow the order given, so the two
    /// files' text differs by construction; what must match is each sample's own fields at each
    /// locus.
    #[test]
    fn the_order_the_psps_are_named_in_does_not_change_the_calls() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        called_from_alignments(&cohort, &output);
        let one_way = called_from_psps(&cohort, &output, &["one", "two"]);
        std::fs::remove_file(&output).expect("the file is there to remove");
        let psps = cohort.directory.path().join("psps");
        run_call_from_psps(&psps_args(&cohort, &output, &psps, &["two", "one"]))
            .expect("the same cohort in the other order calls");
        let the_other_way = comparable(&output);

        assert_ne!(
            one_way, the_other_way,
            "the two orders put the sample columns differently, so the files must differ — if \
             they did not, this test would be comparing one order with itself",
        );
        assert_eq!(
            genotypes_by_sample(&one_way),
            genotypes_by_sample(&the_other_way),
            "every sample must be called the same at every locus whichever order its file was \
             named in",
        );
    }

    /// Each locus's per-sample fields, keyed by the sample's name — what `--psp`'s order must
    /// not change.
    fn genotypes_by_sample(lines: &[String]) -> Vec<(String, Vec<(String, String)>)> {
        let samples: Vec<&str> = lines
            .iter()
            .find(|line| line.starts_with("#CHROM"))
            .expect("the VCF names its columns")
            .split('\t')
            .skip(9)
            .collect();
        lines
            .iter()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let columns: Vec<&str> = line.split('\t').collect();
                let at = format!("{}:{}", columns[0], columns[1]);
                let mut called: Vec<(String, String)> = samples
                    .iter()
                    .zip(columns.iter().skip(9))
                    .map(|(sample, call)| ((*sample).to_owned(), (*call).to_owned()))
                    .collect();
                called.sort();
                (at, called)
            })
            .collect()
    }

    /// **A cohort each of whose samples was walked in its own invocation calls, and calls the
    /// same** (spec §12.7).
    ///
    /// **Without this the ordinary psp-mode run does not work at all.** A gatherer sees one
    /// sample's files, so it numbers that sample's read groups from zero and every sample's
    /// first group comes back as identifier `0`; the calling run has to merge those tables into
    /// one run-wide numbering (spec §6.1, §6.2). The failure without it is a refusal at the
    /// parameters fit rather than anything visible in the walk — and this cohort makes it
    /// reachable, because its first sample declares two read groups and its second one, so the
    /// separately-walked tables collide on `0` and disagree about what `1` means.
    ///
    /// **Compared against the one-invocation cohort**, not merely asserted to run: what must
    /// hold is that walking a cohort in pieces is the same run as walking it whole, which is the
    /// property psp mode exists for (spec §2).
    #[test]
    fn a_cohort_walked_one_sample_at_a_time_calls_what_one_invocation_calls() {
        let cohort = a_varying_cohort_on_disk();
        let output = cohort.directory.path().join("calls.vcf");

        called_from_alignments(&cohort, &output);
        let together = called_from_psps(&cohort, &output, &["one", "two"]);

        // One invocation a sample, each into a directory of its own — the way this command's own
        // documentation tells a person to spread a cohort over cores or machines.
        let mut apart = Vec::new();
        for (sample, alignment) in ["one", "two"].iter().zip(&cohort.alignments) {
            let directory = cohort.directory.path().join(format!("walked-{sample}"));
            run_generate_psps(&GeneratePspsArgs {
                call_satellites: false,
                generic_path_only: false,
                reference: cohort.reference.clone(),
                catalog: Some(cohort.catalog.clone()),
                alignments: vec![alignment.clone()],
                output_dir: directory.clone(),
                regions: None,
                force: true,
                min_copies: MinCopies::default(),
                min_period: DEFAULT_MIN_PERIOD,
                max_period: DEFAULT_MAX_PERIOD,
                max_str_len: DEFAULT_MAX_STR_LEN,
                max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
                min_purity: DEFAULT_MIN_PURITY,
                max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
            })
            .expect("one sample walks on its own");
            apart.push(psp_path_for(&directory, sample));
        }

        std::fs::remove_file(&output).expect("the file is there to remove");
        let mut args = psps_args(&cohort, &output, &cohort.directory.path().join("psps"), &[]);
        args.psps = apart;
        run_call_from_psps(&args).expect("separately-walked samples make a cohort");

        assert_eq!(
            comparable(&output),
            together,
            "a cohort walked one sample at a time must call what one invocation calls",
        );
    }

    /// **Ground a sample analysed and found nothing in reads back as analysed and empty**, not
    /// as ground it never looked at (spec §12.9).
    ///
    /// **A VCF cannot say which**, which is the whole reason a psp records its analysed regions:
    /// a sample with no reads over a stretch and a sample that never looked at it produce the
    /// same absence of records. So what this asserts is on the file rather than in it — the psp
    /// of a sample with no reads holds no record and its header still claims the whole ground,
    /// and the run calls that cohort rather than refusing it or dropping the sample.
    #[test]
    fn a_sample_that_analysed_ground_and_found_nothing_is_not_a_sample_that_never_looked() {
        use crate::cli::test_fixtures::a_cohort_on_disk;
        use crate::psp::PspReader;

        // `zeta` carries three reads and `alpha` none, over ground both were walked across.
        let cohort = a_cohort_on_disk();
        let psps = cohort.directory.path().join("psps");
        run_generate_psps(&GeneratePspsArgs {
            call_satellites: false,
            generic_path_only: false,
            reference: cohort.reference.clone(),
            catalog: Some(cohort.catalog.clone()),
            alignments: cohort.alignments.clone(),
            output_dir: psps.clone(),
            regions: None,
            force: true,
            min_copies: MinCopies::default(),
            min_period: DEFAULT_MIN_PERIOD,
            max_period: DEFAULT_MAX_PERIOD,
            max_str_len: DEFAULT_MAX_STR_LEN,
            max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
            min_purity: DEFAULT_MIN_PURITY,
            max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
        })
        .expect("the cohort walks into psps");

        let mut empty = PspReader::open(&psp_path_for(&psps, "alpha")).expect("alpha's psp opens");
        let ground: Vec<_> = empty
            .header()
            .segmentation_inputs
            .analysed_regions
            .iter()
            .collect();
        assert!(
            !ground.is_empty(),
            "the file claims the ground it was walked over, which is what tells this apart from \
             a sample that never looked",
        );
        assert_eq!(
            empty.records().expect("the walk starts").count(),
            0,
            "and it holds no record, because the sample had no read there",
        );

        let output = cohort.directory.path().join("calls.vcf");
        let mut args = psps_args_for(&cohort.reference, &cohort.catalog, &output);
        args.psps = vec![psp_path_for(&psps, "zeta"), psp_path_for(&psps, "alpha")];
        run_call_from_psps(&args).expect("a cohort holding an analysed-but-empty sample calls");

        let called = comparable(&output);
        assert!(
            called
                .iter()
                .find(|line| line.starts_with("#CHROM"))
                .is_some_and(|line| line.contains("zeta") && line.contains("alpha")),
            "both samples keep their column, the empty one included:\n{}",
            called.join("\n"),
        );
    }

    /// [`psps_args`]'s shape for a cohort that is not [`AVaryingCohort`] — the psps are filled in
    /// by the caller.
    fn psps_args_for(reference: &Path, catalog: &Path, output: &Path) -> CallFromPspsArgs {
        CallFromPspsArgs {
            reference: reference.to_path_buf(),
            catalog: Some(catalog.to_path_buf()),
            psps: Vec::new(),
            output: output.to_path_buf(),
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
                log: Some(output.with_extension("log")),
                ..crate::cli::calling_run::CallingFlags::for_tests()
            },
            advanced: crate::cli::calling_run::AdvancedCallingFlags::for_tests(),
        }
    }

    // ------------------------------------------------- `call-from-psps --regions` (step 5)

    /// A BED in the cohort's directory, named `name` and holding `text`.
    fn a_bed(cohort: &AVaryingCohort, name: &str, text: &str) -> PathBuf {
        let bed = cohort.directory.path().join(name);
        std::fs::write(&bed, text).expect("the BED is written");
        bed
    }

    /// Call the psps in `psps` over `regions` (all they cover for `None`), with the
    /// hidden-duplication filter at `hidden_dup_fdr`, into `output`, and hand back its lines.
    ///
    /// **The output is removed first**, for the reason the module gives: a run that did not write
    /// it must fail on the read, not compare another run's file with itself.
    fn called_over(
        cohort: &AVaryingCohort,
        psps: &Path,
        output: &Path,
        regions: Option<PathBuf>,
        hidden_dup_fdr: f64,
    ) -> Vec<String> {
        let _ = std::fs::remove_file(output);
        let mut args = psps_args(cohort, output, psps, &["one", "two"]);
        args.regions = regions;
        args.advanced.hidden_dup_fdr = hidden_dup_fdr;
        run_call_from_psps(&args).expect("the stored cohort calls");
        comparable(output)
    }

    /// The records of a VCF, without its header.
    fn records_of(lines: &[String]) -> Vec<String> {
        lines
            .iter()
            .filter(|line| !line.starts_with('#'))
            .cloned()
            .collect()
    }

    /// Where each record is: its contig and position.
    fn positions_of(lines: &[String]) -> Vec<(String, u64)> {
        records_of(lines)
            .iter()
            .map(|line| {
                let mut columns = line.split('\t');
                let contig = columns.next().expect("a contig").to_owned();
                let position = columns
                    .next()
                    .expect("a position")
                    .parse()
                    .expect("a number");
                (contig, position)
            })
            .collect()
    }

    /// **Whole contigs, exact: `--regions` naming one contig of whole-genome psps writes the same
    /// VCF, every line, as psps walked over that contig alone** — with the hidden-duplication
    /// filter on and refinement on its default, so the fits each run makes for itself are compared
    /// too (`call_from_psps_regions.md` §5.2).
    ///
    /// **Both contigs, and the first is the one that tests the coverage measurement.** The second
    /// makes the run skip the whole of the first contig's records in every file, which is the seek
    /// and the floor at work. The first makes the run draw past its ground: every cover draws one
    /// record past its reach, here the second contig's first. Until 2026-11-30 that record was
    /// measured, so it entered the coverage model's fit and closed the first contig's last windows,
    /// and the run scored its records differently from psps over the first contig alone — scoring
    /// the record at 456 that those left without `PARALOG` fields. Only the second contig was
    /// tested, where there is nothing past the ground to draw.
    #[test]
    fn regions_naming_one_contig_call_what_psps_walked_over_that_contig_call() {
        use crate::cli::test_fixtures::{
            SECOND_VARYING_CONTIG, a_two_contig_varying_cohort_on_disk,
        };

        let cohort = a_two_contig_varying_cohort_on_disk();
        let (first_contig, length) = VARYING_CONTIG;
        let whole_psps = walked_into_psps(&cohort);
        let output = cohort.directory.path().join("calls.vcf");
        for contig in [first_contig, SECOND_VARYING_CONTIG] {
            let bed = a_bed(
                &cohort,
                &format!("{contig}.bed"),
                &format!("{contig}\t0\t{length}\n"),
            );
            let contig_psps = walked_into_psps_over(
                &cohort,
                crate::run::RepeatGroundSetting::StrPaths,
                Some(bed.clone()),
                &format!("psps-{contig}"),
            );

            let from_whole_psps = called_over(&cohort, &whole_psps, &output, Some(bed), 0.01);
            let from_contig_psps = called_over(&cohort, &contig_psps, &output, None, 0.01);

            assert!(
                records(&from_whole_psps) >= WHAT_THE_FIXTURE_VARIES_AT,
                "{contig} must produce calls or this comparison claims nothing:\n{}",
                from_whole_psps.join("\n"),
            );
            assert!(
                positions_of(&from_whole_psps)
                    .iter()
                    .all(|(on, _)| on == contig),
                "a run over {contig} writes records on that contig only:\n{}",
                from_whole_psps.join("\n"),
            );
            assert!(
                records_of(&from_whole_psps)
                    .iter()
                    .all(|record| record.contains("PARALOG_LR=")),
                "every record on {contig} is scored, or the filter's agreement claims nothing:\n{}",
                from_whole_psps.join("\n"),
            );
            assert_eq!(
                from_whole_psps, from_contig_psps,
                "{contig} selected from whole-genome psps calls what psps over it alone call",
            );
        }
    }

    /// **The partition by contig: each contig's job writes the records one run over both writes on
    /// that contig, and the jobs joined in order write all of them** — with the hidden-duplication
    /// filter off, since a job fits that filter on its own contig only (`call_from_psps_regions.md`
    /// §5.3).
    ///
    /// Whole psp regions are all `--regions` takes (owner's decision, 2026-11-30) — here, psps
    /// written without `--regions`, whole contigs — so there is no cut inside one to test; a BED
    /// line naming part of one is refused (`call_from_psps::tests`,
    /// `a_line_that_is_part_of_a_psp_region_is_refused_before_the_reference_is_read`).
    #[test]
    fn one_job_a_contig_writes_the_whole_runs_records_on_that_contig() {
        use crate::cli::test_fixtures::{
            SECOND_VARYING_CONTIG, a_two_contig_varying_cohort_on_disk,
        };

        let cohort = a_two_contig_varying_cohort_on_disk();
        let (first_contig, length) = VARYING_CONTIG;
        let psps = walked_into_psps(&cohort);
        let output = cohort.directory.path().join("calls.vcf");
        let whole = records_of(&called_over(&cohort, &psps, &output, None, 0.0));
        assert!(
            whole.len() >= 2 * WHAT_THE_FIXTURE_VARIES_AT,
            "both contigs must produce calls:\n{}",
            whole.join("\n"),
        );

        let mut joined = Vec::new();
        for contig in [first_contig, SECOND_VARYING_CONTIG] {
            let bed = a_bed(
                &cohort,
                &format!("{contig}.bed"),
                &format!("{contig}\t0\t{length}\n"),
            );
            let job = records_of(&called_over(&cohort, &psps, &output, Some(bed), 0.0));
            let whole_on_this_contig: Vec<String> = whole
                .iter()
                .filter(|record| record.split('\t').next() == Some(contig))
                .cloned()
                .collect();
            assert!(
                !whole_on_this_contig.is_empty(),
                "{contig} must produce calls or this comparison claims nothing",
            );
            assert_eq!(
                job, whole_on_this_contig,
                "the {contig} job writes the whole run's records on {contig}",
            );
            joined.extend(job);
        }
        assert_eq!(joined, whole);
    }

    /// **The panel the psps of [`panel_psp_regions_are_called_whole`] are written over**, as a BED:
    /// two regions on `chrV` with a 10-base gap between them — the first holding the first sample's
    /// substitution, the second the repeat tract and the second sample's substitution — and one on
    /// `chrW` holding that sample's substitution there.
    const PANEL: [(&str, u64, u64); 3] = [("chrV", 0, 180), ("chrV", 190, 600), ("chrW", 300, 600)];

    /// The records of `whole` whose first base lies in one of `regions` (BED coordinates).
    fn records_in(whole: &[String], regions: &[(&str, u64, u64)]) -> Vec<String> {
        whole
            .iter()
            .filter(|record| {
                let mut columns = record.split('\t');
                let contig = columns.next().expect("a contig");
                let position: u64 = columns
                    .next()
                    .expect("a position")
                    .parse()
                    .expect("a number");
                regions
                    .iter()
                    .any(|&(on, start, end)| on == contig && start < position && position <= end)
            })
            .cloned()
            .collect()
    }

    /// **Psps written over a panel: each panel region, selected whole, calls exactly what psps
    /// walked over that region alone call** — every line of the VCF, with the hidden-duplication
    /// filter on and refinement on its default. Then **several regions selected together, and
    /// every region one job at a time, write the records one run over the whole panel writes** in
    /// those regions, with the filter off: each job fits the filter on its own regions
    /// (`call_from_psps_regions.md` §5.3), so its `PARALOG` fields are not the panel run's.
    ///
    /// **The filter was off for the first comparison too until 2026-11-30.** The `chrV 190 600`
    /// job wrote the same genotypes and QUAL as psps over that region alone, but `PARALOG_LR`
    /// −6.99 against −5.07 at the repeat tract, and it scored the record at 456 that those left
    /// without `PARALOG` fields. Both came from one record the run drew past its region — the
    /// first of `chrW 300 600` — being measured into its window coverage; a run over part of
    /// its psps now measures only the records that overlap its regions
    /// (`ObservationCache::measuring_coverage_only_over`), and every stream closes its own last
    /// windows.
    ///
    /// This is the case the owner's rule (2026-11-30) is for: `call-from-psps --regions` names
    /// regions as the psps were written over, which for psps written over a panel are the panel's
    /// regions, not whole contigs.
    #[test]
    fn panel_psp_regions_are_called_whole() {
        use crate::cli::test_fixtures::a_two_contig_varying_cohort_on_disk;
        use crate::run::RepeatGroundSetting;

        let cohort = a_two_contig_varying_cohort_on_disk();
        let bed_of = |regions: &[(&str, u64, u64)]| -> String {
            regions
                .iter()
                .map(|(contig, start, end)| format!("{contig}\t{start}\t{end}\n"))
                .collect()
        };
        let panel = a_bed(&cohort, "panel.bed", &bed_of(&PANEL));
        let panel_psps = walked_into_psps_over(
            &cohort,
            RepeatGroundSetting::StrPaths,
            Some(panel),
            "psps-panel",
        );
        let output = cohort.directory.path().join("calls.vcf");

        let whole = records_of(&called_over(&cohort, &panel_psps, &output, None, 0.0));
        let mut joined = Vec::new();
        for (index, region) in PANEL.iter().enumerate() {
            let bed = a_bed(&cohort, &format!("region{index}.bed"), &bed_of(&[*region]));
            let alone_psps = walked_into_psps_over(
                &cohort,
                RepeatGroundSetting::StrPaths,
                Some(bed.clone()),
                &format!("psps-region{index}"),
            );

            let selected = called_over(&cohort, &panel_psps, &output, Some(bed.clone()), 0.01);
            let from_alone = called_over(&cohort, &alone_psps, &output, None, 0.01);
            assert!(
                records(&selected) >= 1,
                "{region:?} must produce calls or this comparison claims nothing:\n{}",
                selected.join("\n"),
            );
            assert!(
                records_of(&selected)
                    .iter()
                    .all(|record| record.contains("PARALOG_LR=")),
                "every record in {region:?} is scored, or the filter's agreement claims nothing:\n{}",
                selected.join("\n"),
            );
            assert_eq!(
                selected, from_alone,
                "{region:?} selected from the panel's psps calls what psps over it alone call",
            );

            let job = records_of(&called_over(&cohort, &panel_psps, &output, Some(bed), 0.0));
            assert_eq!(
                job,
                records_in(&whole, &[*region]),
                "the {region:?} job writes the panel run's records there",
            );
            joined.extend(job);
        }
        assert_eq!(joined, whole, "the jobs joined in order are the panel run");

        let two = [PANEL[2], PANEL[0]];
        let together = a_bed(&cohort, "two.bed", &bed_of(&two));
        assert_eq!(
            records_of(&called_over(
                &cohort,
                &panel_psps,
                &output,
                Some(together),
                0.0
            )),
            records_in(&whole, &two),
            "two regions selected together write the panel run's records in both",
        );
    }

    /// **A record in the last half window of a run is scored by the hidden-duplication filter**,
    /// in both modes. A window is closed once the sample's stream passes its centre by half a
    /// window, 250 bases, and the end of a run's ground is never passed: until 2026-11-30 the
    /// windows there stayed open until every locus had been built, so the substitution at 456 of
    /// a 600-base contig read every sample as absent and was written without `PARALOG` fields.
    #[test]
    fn a_record_in_the_last_half_window_of_a_run_is_scored() {
        let cohort = a_varying_cohort_on_disk();
        let (contig, length) = VARYING_CONTIG;
        let half_a_window = (crate::window_coverage::WINDOW_BP / 2) as usize;
        let psps = walked_into_psps(&cohort);
        let output = cohort.directory.path().join("calls.vcf");

        let mut alignments_args = alignments_args(&cohort, &output);
        alignments_args.advanced.hidden_dup_fdr = 0.01;
        let _ = std::fs::remove_file(&output);
        run_call_from_alignments(&alignments_args).expect("the cohort calls");
        let from_alignments = comparable(&output);
        let from_psps = called_over(&cohort, &psps, &output, None, 0.01);

        for (mode, vcf) in [
            ("call-from-alignments", &from_alignments),
            ("call-from-psps", &from_psps),
        ] {
            let last = positions_of(vcf)
                .into_iter()
                .filter(|(on, _)| on == contig)
                .map(|(_, position)| position)
                .max()
                .expect("the contig has records");
            assert!(
                last as usize > length - half_a_window,
                "{mode}: the last record, at {last}, is not within {half_a_window} bases of the \
                 contig's end, so this claims nothing",
            );
            assert!(
                records_of(vcf)
                    .iter()
                    .all(|record| record.contains("PARALOG_LR=")),
                "{mode}: a record went unscored:\n{}",
                vcf.join("\n"),
            );
        }
    }

    /// **`--regions` naming everything the psps cover writes the VCF a run without it writes** —
    /// on a cohort that produces records, with the filter on.
    #[test]
    fn regions_naming_everything_the_psps_cover_change_nothing() {
        let cohort = a_varying_cohort_on_disk();
        let (contig, length) = VARYING_CONTIG;
        let psps = walked_into_psps(&cohort);
        let output = cohort.directory.path().join("calls.vcf");
        let everything = a_bed(
            &cohort,
            "everything.bed",
            &format!("{contig}\t0\t{length}\n"),
        );

        let without = called_over(&cohort, &psps, &output, None, 0.01);
        let with = called_over(&cohort, &psps, &output, Some(everything), 0.01);

        assert!(records(&without) >= WHAT_THE_FIXTURE_VARIES_AT);
        assert_eq!(with, without);
    }

    /// **A parameters file from a whole-genome run calls a one-contig job** (§6): the file binds to
    /// the reference, the samples and the read groups, and nothing in it is compared with the
    /// regions a calling run calls.
    #[test]
    fn a_whole_genome_parameters_file_calls_a_one_contig_job() {
        use crate::cli::test_fixtures::{
            SECOND_VARYING_CONTIG, a_two_contig_varying_cohort_on_disk,
        };

        let cohort = a_two_contig_varying_cohort_on_disk();
        let (_, length) = VARYING_CONTIG;
        let psps = walked_into_psps(&cohort);
        let output = cohort.directory.path().join("calls.vcf");
        called_over(&cohort, &psps, &output, None, 0.0);
        let supplied = cohort.directory.path().join("whole.parameters.toml");
        std::fs::rename(
            crate::cli::calling_run::parameters_the_run_logged(
                &output,
                Some(&output.with_extension("log")),
            ),
            &supplied,
        )
        .expect("the whole run's parameters move");

        let mut args = psps_args(&cohort, &output, &psps, &["one", "two"]);
        args.regions = Some(a_bed(
            &cohort,
            "second.bed",
            &format!("{SECOND_VARYING_CONTIG}\t0\t{length}\n"),
        ));
        args.parameters = Some(supplied);
        args.defaults = false;
        // A file a calling run logged does not say whether inbreeding segments were estimated.
        args.no_inbreeding_segments = true;

        run_call_from_psps(&args).expect("the whole genome's parameters bind to a one-contig job");
        assert!(records(&comparable(&output)) >= WHAT_THE_FIXTURE_VARIES_AT);
    }

    /// Sample order, one sample over two files, read order, and a contig called in halves.
    mod invariance;
}
