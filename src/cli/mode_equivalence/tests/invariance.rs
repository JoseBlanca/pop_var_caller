//! **Runs that differ only in something the calls must not depend on, compared.**
//!
//! Each test makes two runs over the same evidence, presented differently, and holds them to the
//! answer the design promises for that difference:
//!
//! - **the order the samples are named in** — the same calls, sample for sample, in direct mode,
//!   in psp mode, and through a parameters fit (`run_streaming.md` §12.6);
//! - **one sample's read groups in one file or split over two** sharing its `SM` — the same calls,
//!   and the same fitted numbers under the libraries' new names (`read_groups.md` §4, §6);
//! - **reads that start at one position, in another order** — the same calls and the same phase
//!   (`read_phase` spec §2.4: the cap's key is the read's rank in its walked region);
//! - **a contig walked whole or as two halves**, each half's psps called under the same numbers
//!   and the records joined — the same records, the fixture having nothing within a locus of the
//!   cut (`call_from_psps_regions.md` §5.2).
//!
//! The report `doc/devel/reports/reviews/invariance_checks_2026-11-30.md` says what each pair
//! guarantees and why, and what the same comparisons gave on real tomato reads.

use std::path::{Path, PathBuf};

use noodles_bam as bam;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::data::field::Tag;
use noodles_sam::alignment::record_buf::data::field::Value;

use super::*;
use crate::cli::estimate_parameters::{EstimateParametersArgs, run_estimate_parameters};
use crate::cli::test_fixtures::{
    a_larger_varying_cohort_with_sequencing_errors_on_disk,
    a_varying_cohort_with_sequencing_errors_on_disk,
};
use crate::read::input::test_fixtures::{
    FixtureReadGroup, header_with_read_groups, indexed_named_bam,
};

/// A VCF's lines with the sample columns put in name order, the `#CHROM` line's too — what must
/// not change when the samples are named in another order. Nothing else is touched.
fn in_sample_name_order(lines: &[String]) -> Vec<String> {
    let header = lines
        .iter()
        .find(|line| line.starts_with("#CHROM"))
        .expect("the VCF names its columns");
    let samples: Vec<&str> = header.split('\t').skip(9).collect();
    let mut order: Vec<usize> = (0..samples.len()).collect();
    order.sort_by_key(|&i| samples[i]);
    lines
        .iter()
        .map(|line| {
            if line.starts_with("##") {
                return line.clone();
            }
            let columns: Vec<&str> = line.split('\t').collect();
            let mut sorted: Vec<&str> = columns[..9].to_vec();
            sorted.extend(order.iter().map(|&i| columns[9 + i]));
            sorted.join("\t")
        })
        .collect()
}

/// The lines of two VCFs that differ, for a failure message.
fn the_difference(one: &[String], other: &[String]) -> String {
    let mut text = String::new();
    for (a, b) in one.iter().zip(other) {
        if a != b {
            text.push_str(&format!("- {a}\n+ {b}\n"));
        }
    }
    if one.len() != other.len() {
        text.push_str(&format!("({} lines against {})\n", one.len(), other.len()));
    }
    text
}

/// The header and the records of a BAM.
fn read_bam(path: &Path) -> (noodles_sam::Header, Vec<RecordBuf>) {
    let mut reader = bam::io::reader::Builder
        .build_from_path(path)
        .expect("the fixture BAM opens");
    let header = reader.read_header().expect("its header reads");
    let records = reader
        .record_bufs(&header)
        .map(|record| record.expect("a fixture record"))
        .collect();
    (header, records)
}

/// The `RG:Z` a record carries.
fn read_group_of(record: &RecordBuf) -> String {
    match record.data().get(&Tag::READ_GROUP) {
        Some(Value::String(id)) => String::from_utf8(id.to_vec()).expect("an ASCII id"),
        other => panic!("every fixture record names its read group, not {other:?}"),
    }
}

// --------------------------------------------------------------------------- sample order

/// **The order the alignment files are named in does not change the calls** — direct mode, with
/// the hidden-duplication filter on, so its per-sample depth models are compared too. Spec
/// `run_streaming.md` §12.6 states it for psps
/// ([`the_order_the_psps_are_named_in_does_not_change_the_calls`] holds that); a direct-mode run
/// keys every per-sample number by name in the same way, and nothing tested it.
///
/// **Whole lines, not genotypes alone**: QUAL, INFO and every sample's fields, with only the
/// columns put back in one order.
#[test]
fn the_order_the_alignments_are_named_in_does_not_change_the_calls() {
    let cohort = a_varying_cohort_on_disk();
    let output = cohort.directory.path().join("calls.vcf");
    let mut args = alignments_args(&cohort, &output);
    args.advanced.hidden_dup_fdr = 0.01;

    run_call_from_alignments(&args).expect("the cohort calls");
    let one_way = comparable(&output);
    std::fs::remove_file(&output).expect("the file is there to remove");
    args.alignments.reverse();
    run_call_from_alignments(&args).expect("the cohort calls in the other order");
    let the_other_way = comparable(&output);

    assert!(records(&one_way) >= WHAT_THE_FIXTURE_VARIES_AT);
    assert!(
        records_of(&one_way)
            .iter()
            .all(|record| record.contains("PARALOG_LR=")),
        "the filter must have scored every record, or its agreement claims nothing",
    );
    assert_ne!(
        one_way, the_other_way,
        "the columns must be in the order given, or this compares one order with itself",
    );
    let (one_way, the_other_way) = (
        in_sample_name_order(&one_way),
        in_sample_name_order(&the_other_way),
    );
    assert!(
        one_way == the_other_way,
        "the same samples named in another order must be called the same:\n{}",
        the_difference(&one_way, &the_other_way),
    );
}

/// Fit the psps in `psps`, named in the order `samples` gives, into `output`; hand back the file.
fn fitted(cohort: &AVaryingCohort, psps: &Path, samples: &[&str], output: &Path) -> String {
    run_estimate_parameters(&EstimateParametersArgs {
        reference: cohort.reference.clone(),
        catalog: Some(cohort.catalog.clone()),
        psps: samples
            .iter()
            .map(|sample| psp_path_for(psps, sample))
            .collect(),
        output: output.to_path_buf(),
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
    })
    .expect("the cohort fits");
    std::fs::read_to_string(output).expect("the fit wrote its file")
}

/// Call the psps in `psps`, named in the order `samples` gives, under `parameters`, with the
/// hidden-duplication filter on.
fn called_under(
    cohort: &AVaryingCohort,
    psps: &Path,
    samples: &[&str],
    parameters: &Path,
    output: &Path,
) -> Vec<String> {
    let _ = std::fs::remove_file(output);
    let mut args = psps_args(cohort, output, psps, samples);
    args.parameters = Some(parameters.to_path_buf());
    args.defaults = false;
    args.advanced.hidden_dup_fdr = 0.01;
    run_call_from_psps(&args).expect("the cohort calls under its fit");
    comparable(output)
}

/// **The order the psps are named in does not change the fit, nor the calls made with it.**
///
/// Four samples with sequencing errors, so every library's error rate, the contamination table
/// and the inbreeding coefficients are fitted rather than left on a bound. The fit sums over
/// samples and libraries; a sum taken in argument order would round differently and move the
/// file's last digits.
#[test]
fn the_order_the_psps_are_named_in_does_not_change_the_fit() {
    let cohort = a_larger_varying_cohort_with_sequencing_errors_on_disk(2);
    let psps = walked_into_psps(&cohort);
    let names: Vec<&str> = cohort.samples.iter().map(String::as_str).collect();
    let mut reversed = names.clone();
    reversed.reverse();
    let directory = cohort.directory.path();

    // **One path for both fits**: the VCF header names the parameters file, so two names would
    // make two headers for the same numbers. Each fit is called before the next replaces it.
    let parameters = directory.join("fitted.toml");
    let output = directory.join("calls.vcf");
    let one_fit = fitted(&cohort, &psps, &names, &parameters);
    let one_way = called_under(&cohort, &psps, &names, &parameters, &output);
    let the_other_fit = fitted(&cohort, &psps, &reversed, &parameters);
    let the_other_way = called_under(&cohort, &psps, &reversed, &parameters, &output);

    assert!(
        one_fit == the_other_fit,
        "the fit must not depend on the order its psps are named in:\n{}",
        the_difference(
            &one_fit.lines().map(str::to_owned).collect::<Vec<_>>(),
            &the_other_fit.lines().map(str::to_owned).collect::<Vec<_>>()
        ),
    );
    assert!(records(&one_way) >= WHAT_THE_FIXTURE_VARIES_AT);
    let (one_way, the_other_way) = (
        in_sample_name_order(&one_way),
        in_sample_name_order(&the_other_way),
    );
    assert!(
        one_way == the_other_way,
        "the calls must not depend on the order:\n{}",
        the_difference(&one_way, &the_other_way),
    );
}

// --------------------------------------------------------------------------- one sample, two files

/// **The varying cohort's first sample with its two read groups in two files**, `one_a.bam` and
/// `one_b.bam`, both declaring `SM:one`, each holding one group's reads; the second sample's file
/// as it was. Returns the three files, and the directories that keep the two new ones alive.
fn the_first_sample_split_by_read_group(
    cohort: &AVaryingCohort,
) -> (Vec<PathBuf>, Vec<tempfile::TempDir>) {
    let (contig, length) = VARYING_CONTIG;
    let (_, records) = read_bam(&cohort.alignments[0]);
    let mut kept = Vec::new();
    let mut alignments = Vec::new();
    for (group, file) in [("rg-one-a", "one_a.bam"), ("rg-one-b", "one_b.bam")] {
        let mine: Vec<RecordBuf> = records
            .iter()
            .filter(|record| read_group_of(record) == group)
            .cloned()
            .collect();
        assert!(!mine.is_empty(), "{group} holds reads");
        let header = header_with_read_groups(
            Some("coordinate"),
            &[(contig, length, None)],
            &[FixtureReadGroup::new(group, Some("one"))],
        );
        let (directory, path) = indexed_named_bam(&header, &mine, file);
        kept.push(directory);
        alignments.push(path);
    }
    alignments.push(cohort.alignments[1].clone());
    (alignments, kept)
}

/// A run's text with the libraries' file-derived names rewritten as the one-file run names them,
/// so two runs that differ only in those names compare equal.
fn under_one_files_library_names(text: &str) -> String {
    text.replace("one_a", "one").replace("one_b", "one")
}

/// The parameters file without the digest of its segments file, which names the psps by their
/// contents, and so by the library names they hold.
fn without_the_segments_digest(text: &str) -> String {
    text.lines()
        .filter(|line| !line.starts_with("segments_file = "))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// **One sample's read groups in one file or in two gives the same calls, and the same fit.**
///
/// Each read group keeps its `@RG ID`, so each is the same library either way; only the library's
/// synthesized name changes, because it carries the file's name (`read_groups.md` §6). Nothing the
/// model computes reads the file a read came from. So the parameters file must be identical but
/// for those names and the digest of its segments file, and the calls identical but for the header
/// line that names the parameters file and its checksum — which those names change.
#[test]
fn a_sample_split_over_two_files_by_read_group_is_called_as_one_file() {
    let mut cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let (two_files, _kept) = the_first_sample_split_by_read_group(&cohort);
    let one_file = cohort.alignments.clone();
    let output = cohort.directory.path().join("calls.vcf");
    let parameters = cohort.directory.path().join("fitted.toml");
    let without_the_parameters_line = |lines: Vec<String>| -> Vec<String> {
        lines
            .into_iter()
            .filter(|line| !line.starts_with("##pvcParameters="))
            .collect()
    };

    let mut called = Vec::new();
    for (name, alignments) in [("one-file", one_file), ("two-files", two_files)] {
        cohort.alignments = alignments;
        let psps = walked_into_psps_over(
            &cohort,
            crate::run::RepeatGroundSetting::StrPaths,
            None,
            &format!("psps-{name}"),
        );
        let fit = fitted(&cohort, &psps, &["one", "two"], &parameters);
        let calls = called_under(&cohort, &psps, &["one", "two"], &parameters, &output);
        let defaults = called_over(&cohort, &psps, &output, None, 0.01);
        called.push((
            fit,
            without_the_parameters_line(calls),
            without_the_parameters_line(defaults),
        ));
    }
    let (whole, split) = (&called[0], &called[1]);
    assert!(records(&whole.1) >= WHAT_THE_FIXTURE_VARIES_AT);
    assert_ne!(
        whole.0, split.0,
        "the libraries' names must differ, or this compares one run with itself"
    );
    assert!(
        without_the_segments_digest(&whole.0)
            == without_the_segments_digest(&under_one_files_library_names(&split.0)),
        "the fit must be the same but for the libraries' names:\n--- one file\n{}\n--- two files\n{}",
        whole.0,
        split.0,
    );
    for (what, one, two) in [
        ("fitted", &whole.1, &split.1),
        ("defaults", &whole.2, &split.2),
    ] {
        assert!(
            one == two,
            "{what}: one file and two must call alike:\n{}",
            the_difference(one, two),
        );
    }
}

// --------------------------------------------------------------------------- read order

/// **Both samples' reads as one sample, `mix`, in one file**, sorted by start, with the reads that
/// start at one position in the order `first` gives: the first sample's before the second's when
/// `first` is `one`, after them when it is `two`. Every position the fixture reads from then
/// holds two reads that start there and carry different alleles.
fn mixed_into_one_sample(cohort: &AVaryingCohort, first: &str) -> (tempfile::TempDir, PathBuf) {
    let (contig, length) = VARYING_CONTIG;
    let (_, one) = read_bam(&cohort.alignments[0]);
    let (_, two) = read_bam(&cohort.alignments[1]);
    let mut records: Vec<RecordBuf> = if first == "one" {
        one.into_iter().chain(two).collect()
    } else {
        two.into_iter().chain(one).collect()
    };
    // Stable, so the reads at one start keep the order the chain gave them.
    records.sort_by_key(|record| record.alignment_start());
    let header = header_with_read_groups(
        Some("coordinate"),
        &[(contig, length, None)],
        &[
            FixtureReadGroup::new("rg-one-a", Some("mix")),
            FixtureReadGroup::new("rg-one-b", Some("mix")),
            FixtureReadGroup::new("rg-two", Some("mix")),
        ],
    );
    indexed_named_bam(&header, &records, "mix.bam")
}

/// Call `alignment` alone, with the hidden-duplication filter on, and hand back the VCF's lines.
fn called_alone(cohort: &AVaryingCohort, alignment: PathBuf, output: &Path) -> Vec<String> {
    let _ = std::fs::remove_file(output);
    let mut args = alignments_args(cohort, output);
    args.alignments = vec![alignment];
    args.advanced.hidden_dup_fdr = 0.01;
    run_call_from_alignments(&args).expect("the mixed sample calls");
    comparable(output)
}

/// **Reads that start at one position give the same calls in either order**, at twenty reads a
/// position and at fifty, where the phase cap of 32 read alleles a sample a record binds and keeps
/// reads by their rank within the walked region (read phase spec §2.4).
///
/// **This guards the calls, not the phase the cap picks.** Every read in these fixtures agrees
/// with its haplotype, so whichever 32 reads the cap keeps give the same phase: the test passed
/// before the walker sorted reads that start together (70a20d5e) as well as after
/// (`doc/devel/reports/reviews/invariance_checks_2026-11-30.md`, pair 4). The defect in the phase
/// is caught by the walker's own test,
/// `locus_generation::pileup::tests::reads_that_start_together_get_the_same_chain_ids_in_either_order`.
/// The deep fixture is checked to write a phased genotype, so the phase is at least compared.
#[test]
fn reads_that_start_together_give_the_same_calls_in_either_order() {
    for (cohort, phased) in [
        (a_varying_cohort_on_disk(), false),
        (a_deep_varying_cohort_with_phased_pairs_on_disk(), true),
    ] {
        let output = cohort.directory.path().join("calls.vcf");
        let (_keep_one, one_first) = mixed_into_one_sample(&cohort, "one");
        let (_keep_two, two_first) = mixed_into_one_sample(&cohort, "two");
        let one_way = called_alone(&cohort, one_first, &output);
        let the_other_way = called_alone(&cohort, two_first, &output);
        // The two substitutions; the tract, shortened in one read in four of the mix, is not called.
        assert!(records(&one_way) >= 2, "{}", one_way.join("\n"));
        if phased {
            let writes_a_phased_genotype = one_way
                .iter()
                .filter(|line| !line.starts_with('#'))
                .any(|line| line.split('\t').skip(9).any(|sample| sample.contains('|')));
            assert!(writes_a_phased_genotype, "{}", one_way.join("\n"));
        }
        assert!(
            one_way == the_other_way,
            "the order of reads that start together must not change the calls:\n{}",
            the_difference(&one_way, &the_other_way),
        );
    }
}

// --------------------------------------------------------------------------- halves

/// **A contig walked as two halves, each half's psps called under the same numbers, writes the
/// records the contig walked whole writes** — in both modes, under the defaults and under a fit
/// made once over the whole contig, with the hidden-duplication filter off (it is fitted per run,
/// `call_from_psps_regions.md` §5.3).
///
/// The cut is at base 300, 80 bases past the tract and 155 before the second sample's
/// substitution: no locus, read-backed phase or widened STR record reaches across it, so §5.2's
/// differences within about one locus of a cut have nothing to act on and the join must be exact.
#[test]
fn a_contig_called_in_two_halves_joins_into_the_whole_contigs_records() {
    let cohort = a_varying_cohort_with_sequencing_errors_on_disk();
    let (contig, length) = VARYING_CONTIG;
    let cut = 300;
    let whole_psps = walked_into_psps(&cohort);
    let parameters = cohort.directory.path().join("whole.toml");
    fitted(&cohort, &whole_psps, &["one", "two"], &parameters);
    let output = cohort.directory.path().join("calls.vcf");

    let halves: Vec<(PathBuf, PathBuf)> = [(0, cut), (cut, length)]
        .iter()
        .map(|(from, to)| {
            let name = format!("half-{from}");
            let bed = a_bed(
                &cohort,
                &format!("{name}.bed"),
                &format!("{contig}\t{from}\t{to}\n"),
            );
            let psps = walked_into_psps_over(
                &cohort,
                crate::run::RepeatGroundSetting::StrPaths,
                Some(bed.clone()),
                &format!("psps-{name}"),
            );
            (bed, psps)
        })
        .collect();

    for supplied in [None, Some(&parameters)] {
        let call = |psps: &Path| -> Vec<String> {
            let _ = std::fs::remove_file(&output);
            let mut args = psps_args(&cohort, &output, psps, &["one", "two"]);
            if let Some(parameters) = supplied {
                args.parameters = Some(parameters.clone());
                args.defaults = false;
                // The inbreeding segments beside the file were estimated from the whole
                // contig's psps, and a half's psps are other files: calling refuses them.
                args.no_inbreeding_segments = true;
            }
            run_call_from_psps(&args).expect("the psps call");
            records_of(&comparable(&output))
        };
        let whole = call(&whole_psps);
        let joined: Vec<String> = halves.iter().flat_map(|(_, psps)| call(psps)).collect();
        assert!(whole.len() >= WHAT_THE_FIXTURE_VARIES_AT);
        assert!(
            whole == joined,
            "psps over two halves, joined, must call the whole contig ({}):\n{}",
            if supplied.is_some() {
                "fitted"
            } else {
                "defaults"
            },
            the_difference(&whole, &joined),
        );

        let direct = |regions: Option<PathBuf>| -> Vec<String> {
            let _ = std::fs::remove_file(&output);
            let mut args = alignments_args(&cohort, &output);
            args.regions = regions;
            if let Some(parameters) = supplied {
                args.parameters = Some(parameters.clone());
                args.defaults = false;
            }
            run_call_from_alignments(&args).expect("the alignments call");
            records_of(&comparable(&output))
        };
        let joined: Vec<String> = halves
            .iter()
            .flat_map(|(bed, _)| direct(Some(bed.clone())))
            .collect();
        assert!(
            whole == joined,
            "call-from-alignments over two halves, joined, must call the whole contig:\n{}",
            the_difference(&whole, &joined),
        );
        assert_eq!(direct(None), whole, "and the whole contig either way");
    }
}
