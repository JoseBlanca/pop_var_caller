//! **What pass three has to get right about a line it did not write.**
//!
//! Two things carry this step. **A record the verdict does not touch comes back byte for byte** —
//! spec §10's oracle rests on it, and `a_record_the_verdict_does_not_touch_is_written_unchanged`
//! is where it is checked against the input's own bytes rather than against a re-encoding. And
//! **a verdict reaches a record only by position**: the ratios carry no contig and no position, so
//! `the_verdict_follows_the_file_s_order_and_not_the_ratios_sorted_order` parks records whose
//! evidence does not rise with the file, and checks that the *right* one goes.
//!
//! **Which dimensions these fixtures vary.** Whether a record is removed, kept or tagged; whether
//! it was scored at all; whether the operator asked to drop or to tag; the contig, so a place
//! built from the wrong entry shows up as an ordering refusal; the `FILTER` column's prior
//! contents, since a record already carrying one is joined and not replaced; and the number of
//! records, at zero, one and several.

use std::fs;
use std::path::PathBuf;

use super::{PassThreeError, WhatTheFilterDid, write_the_records_the_filter_kept};
use crate::paralog::{
    CalibrationConfig, ParalogCalibration, ParalogFdrCurve, ParalogPrior,
    calibrate_from_the_ratio_histogram,
};
use crate::read_phase::fragments::RecordFragments;
use crate::run::paralog_filter::shared_differences::RecordPlaces;
use crate::run::paralog_filter::{
    LrHistogramShape, ParalogVerdicts, SpillEntry, SpillFile, SpilledSample, WindowCoverage,
};
use crate::stutter_shares::StutterShares;
use crate::types::{ContigId, Ploidy, Position};
use crate::vcf::{HeaderContig, PARALOG_RATIO_DECIMALS, VcfHeaderMetadata, VcfWriter};

// ---------------------------------------------------------------- the records

/// One sample's row; the numbers never reach the scorer here, because pass three does not score.
fn a_row() -> SpilledSample {
    SpilledSample {
        window: WindowCoverage {
            gc_fraction: 0.41,
            mean_depth: 6.25,
        },
        ref_reads: 5,
        alt_reads: 5,
        stutter: StutterShares::NONE,
    }
}

/// A parked record whose line is a real nine-column VCF line with one sample column.
fn a_record(contig: u32, position: u64, filter: &str) -> SpillEntry {
    SpillEntry {
        het_shared_differences: crate::vcf::HetSharedDifferences::default(),
        contig: ContigId(contig),
        position: Position(position),
        is_repeat_tract: false,
        window_record_offset: None,
        line: format!(
            "chr{contig}\t{position}\t.\tA\tG\t42.5\t{filter}\tAN=2;DP=10\tGT:AD\t0/1:5,5"
        )
        .into_bytes(),
        samples: vec![a_row()],
    }
}

// ---------------------------------------------------------------- the verdicts

/// **A calibration built from the ratios the fixture will carry**, so the cut is a real cut over
/// this run's own numbers rather than a hand-written threshold.
fn verdicts_over(ratios: Vec<f64>, target_fdr: f64) -> ParalogVerdicts {
    let lr_histogram = LrHistogramShape::shipped();
    let mut histogram = lr_histogram.histogram();
    for &ratio in &ratios {
        histogram.push(ratio);
    }
    let records_in_the_fit = histogram.total();
    ParalogVerdicts {
        record_places: RecordPlaces::default(),
        calibration: calibrate_from_the_ratio_histogram(
            &histogram,
            target_fdr,
            &CalibrationConfig::default(),
        ),
        ratios,
        records_in_the_fit,
        ratios_outside_the_histogram: 0,
        config: CalibrationConfig::default(),
        lr_histogram,
        windowed: None,
    }
}

/// **A calibration that removes every finite ratio**, whatever it is: the prior is a certainty, so
/// the tail false-discovery value is zero everywhere and the target reaches it.
fn verdicts_that_remove_everything(ratios: Vec<f64>) -> ParalogVerdicts {
    let lr_histogram = LrHistogramShape::shipped();
    let mut histogram = lr_histogram.histogram();
    for &ratio in &ratios {
        histogram.push(ratio);
    }
    let records_in_the_fit = histogram.total();
    let prior = ParalogPrior {
        prior_probability: 1.0 - f64::EPSILON,
        converged: true,
    };
    let curve = ParalogFdrCurve::from_histogram(&histogram, &prior);
    ParalogVerdicts {
        record_places: RecordPlaces::default(),
        calibration: ParalogCalibration {
            prior,
            curve,
            lr_threshold: Some(-100.0),
            target_fdr: 0.99,
        },
        ratios,
        records_in_the_fit,
        ratios_outside_the_histogram: 0,
        config: CalibrationConfig::default(),
        lr_histogram,
        windowed: None,
    }
}

/// A calibration that removes nothing: an unreachable target.
fn verdicts_that_remove_nothing(ratios: Vec<f64>) -> ParalogVerdicts {
    verdicts_over(ratios, 0.0)
}

// ---------------------------------------------------------------- the files

fn scratch(name: &str) -> PathBuf {
    let directory = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tmp")
        .join("paralog_pass_three_tests")
        .join(name);
    fs::create_dir_all(&directory).expect("a scratch directory");
    directory
}

/// A spill holding `entries`, and the output path the VCF will be written to.
fn a_spill_and_an_output(test_name: &str, entries: Vec<SpillEntry>) -> (SpillFile, PathBuf) {
    let output = scratch(test_name).join("cohort.vcf");
    let _ = fs::remove_file(&output);
    let _ = fs::remove_file(SpillFile::beside(&output).path());
    let mut spill = SpillFile::beside(&output);
    for entry in &entries {
        spill
            .append(entry, &RecordFragments::default())
            .expect("the entry is appended");
    }
    spill.finish_writing().expect("the spill is flushed");
    (spill, output)
}

fn a_writer(output: &std::path::Path) -> VcfWriter {
    let metadata = VcfHeaderMetadata::try_new(
        vec![
            HeaderContig {
                name: "chr0".to_string(),
                length: 1_000_000,
                md5: None,
            },
            HeaderContig {
                name: "chr1".to_string(),
                length: 900_000,
                md5: None,
            },
        ],
        vec!["one".to_string()],
        String::new(),
        String::new(),
        "pvc_calls.log".to_owned(),
        "defaults".to_owned(),
    )
    .expect("a header");
    VcfWriter::create(output, metadata, Ploidy::try_new(2).expect("two copies")).expect("a writer")
}

/// The record lines of a written VCF, without the header.
fn record_lines(output: &std::path::Path) -> Vec<String> {
    fs::read_to_string(output)
        .expect("the calls are on disk")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(ToString::to_string)
        .collect()
}

/// Run pass three over a spill and hand back what it did and what it wrote.
fn write_and_read_back(
    spill: &SpillFile,
    output: &std::path::Path,
    verdicts: &ParalogVerdicts,
    tag: bool,
) -> (WhatTheFilterDid, Vec<String>) {
    let mut writer = a_writer(output);
    let did = write_the_records_the_filter_kept(spill, verdicts, tag, &mut writer)
        .expect("the spill is readable and the lines patch");
    writer.finish().expect("the calls are finished");
    (did, record_lines(output))
}

// ---------------------------------------------------------------- the oracle

/// **A record the verdict does not touch is written byte for byte as it was parked.**
///
/// This is spec §10's oracle at the level of one line: with the two `INFO` keys stripped, a
/// filtered run's records must be the unfiltered run's exactly. The comparison is against the
/// entry's own bytes, not against a re-encoding, because a re-encoding would agree with a writer
/// that rebuilt the line wrongly in the same way.
#[test]
fn a_record_the_verdict_does_not_touch_is_written_unchanged() {
    let parked = a_record(0, 100, "PASS");
    // The writer is diploid without refinement, so phase from reads alone appends `PS` to
    // `FORMAT` and `.` to the unphased column — as it does with the filter off, so the oracle
    // between the two runs is unchanged (read phase spec §3).
    let untouched = String::from_utf8(parked.line.clone())
        .expect("the line is text")
        .replace("\tGT:AD\t0/1:5,5", "\tGT:AD:PS\t0/1:5,5:.");
    let (spill, output) = a_spill_and_an_output(
        "a_record_the_verdict_does_not_touch_is_written_unchanged",
        vec![parked],
    );

    // An unscored record: no verdict, no INFO fields, nothing to add.
    let verdicts = verdicts_that_remove_nothing(vec![f64::NAN]);
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    assert_eq!(lines, vec![untouched], "the line must come back unchanged");
    assert_eq!(
        did,
        WhatTheFilterDid {
            written: 1,
            dropped: 0,
            tagged: 0,
            unscored: 1,
            ..WhatTheFilterDid::default()
        }
    );
}

/// **A scored record the cut keeps gains both `INFO` fields and nothing else.**
#[test]
fn a_scored_record_the_cut_keeps_carries_its_ratio_and_its_probability() {
    let parked = a_record(0, 100, "PASS");
    let (spill, output) = a_spill_and_an_output(
        "a_scored_record_the_cut_keeps_carries_its_ratio_and_its_probability",
        vec![parked],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-4.25]);
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    assert_eq!(did.written, 1);
    assert_eq!(did.dropped, 0);
    assert_eq!(did.unscored, 0, "the record was scored");
    let line = &lines[0];
    assert!(
        line.contains("PARALOG_LR=-4.2500"),
        "the ratio goes in as written, to the decimals the header's cut uses: {line}"
    );
    assert!(
        line.contains("PARALOG_POST="),
        "and the probability it implies: {line}"
    );
    assert!(
        line.contains("AN=2;DP=10;PARALOG_LR="),
        "appended to the INFO already there, not replacing it: {line}"
    );
    assert!(
        line.split('\t').nth(6) == Some("PASS"),
        "and the FILTER column is untouched where nothing was flagged: {line}"
    );
}

// ---------------------------------------------------------------- drop and tag

/// **Removed means the line is not in the file**, and the count says so.
#[test]
fn a_removed_record_is_not_written() {
    let (spill, output) = a_spill_and_an_output(
        "a_removed_record_is_not_written",
        vec![a_record(0, 100, "PASS"), a_record(0, 200, "PASS")],
    );

    let verdicts = verdicts_that_remove_everything(vec![12.0, f64::NAN]);
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    assert_eq!(
        did,
        WhatTheFilterDid {
            written: 1,
            dropped: 1,
            tagged: 0,
            unscored: 1,
            ..WhatTheFilterDid::default()
        },
        "the scored record goes, the unscored one stays"
    );
    assert_eq!(lines.len(), 1);
    assert!(
        lines[0].contains("\t200\t"),
        "the record that stayed is the one that was not scored: {}",
        lines[0]
    );
}

/// **The tag-mode file is the drop-mode file plus the removed lines, on the filter's id** —
/// spec §10's third relation, at the level of these two records.
#[test]
fn tagging_writes_what_dropping_leaves_out_on_the_filter_s_id() {
    let entries = vec![a_record(0, 100, "PASS"), a_record(0, 200, "PASS")];
    let ratios = vec![12.0, f64::NAN];

    let (dropping_spill, dropping_output) = a_spill_and_an_output(
        "tagging_writes_what_dropping_leaves_out__drop",
        entries.clone(),
    );
    let (_, dropped_lines) = write_and_read_back(
        &dropping_spill,
        &dropping_output,
        &verdicts_that_remove_everything(ratios.clone()),
        false,
    );

    let (tagging_spill, tagging_output) =
        a_spill_and_an_output("tagging_writes_what_dropping_leaves_out__tag", entries);
    let (did, tagged_lines) = write_and_read_back(
        &tagging_spill,
        &tagging_output,
        &verdicts_that_remove_everything(ratios),
        true,
    );

    assert_eq!(
        did,
        WhatTheFilterDid {
            written: 2,
            dropped: 0,
            tagged: 1,
            unscored: 1,
            ..WhatTheFilterDid::default()
        },
        "nothing is dropped when the operator asked to tag"
    );
    let kept: Vec<&String> = tagged_lines
        .iter()
        .filter(|line| !line.contains("hiddenDup"))
        .collect();
    assert_eq!(
        kept,
        dropped_lines.iter().collect::<Vec<_>>(),
        "the tag-mode file with its tagged lines removed is the drop-mode file"
    );
    assert_eq!(
        tagged_lines[0].split('\t').nth(6),
        Some("hiddenDup"),
        "and the tagged line carries the filter's id: {}",
        tagged_lines[0]
    );
}

/// **A record already carrying a filter is joined, not replaced.**
///
/// The calling loop marks a record `EMNoConv` when its pass cap ran out; a record that is also a
/// hidden duplication is both, and replacing the first would lose a fact the run established.
#[test]
fn a_record_that_already_carries_a_filter_is_joined_not_replaced() {
    let (spill, output) = a_spill_and_an_output(
        "a_record_that_already_carries_a_filter_is_joined_not_replaced",
        vec![a_record(0, 100, "EMNoConv")],
    );

    let verdicts = verdicts_that_remove_everything(vec![12.0]);
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, true);

    assert_eq!(did.tagged, 1);
    assert_eq!(
        lines[0].split('\t').nth(6),
        Some("EMNoConv;hiddenDup"),
        "both filters, in the order they were applied: {}",
        lines[0]
    );
}

// ---------------------------------------------------------------- the pairing

/// **A verdict reaches a record by position in the file, and by nothing else.**
///
/// The ratios carry no contig and no position, so the only thing pairing them with records is the
/// order of the walk. Here the removed record is neither first nor last and its ratio is not the
/// largest, so a pass that sorted, reversed or shifted the ratios removes a different record —
/// and the file says which.
#[test]
fn the_verdict_follows_the_file_s_order_and_not_the_ratios_sorted_order() {
    let (spill, output) = a_spill_and_an_output(
        "the_verdict_follows_the_file_s_order_and_not_the_ratios_sorted_order",
        vec![
            a_record(0, 100, "PASS"),
            a_record(0, 200, "PASS"),
            a_record(0, 300, "PASS"),
        ],
    );

    // **Measured on this fixture**, the three records' tail false-discovery values are
    // `0.667`, `1.17e-5` and `0.500`; at a target of three in ten only the middle one is
    // reached. The third is deliberately close — at a target of one in two it goes too — so the
    // fixture is not passing because the other two are far away.
    let verdicts = verdicts_over(vec![-30.0, 12.0, -8.0], 0.3);

    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, true);

    assert_eq!(did.written, 3, "tagging writes them all");
    let tagged: Vec<&String> = lines
        .iter()
        .filter(|line| line.contains("hiddenDup"))
        .collect();
    assert_eq!(tagged.len(), 1, "one record is removed by this cut");
    assert!(
        tagged[0].contains("\t200\t"),
        "and it is the middle one, whose ratio it is: {}",
        tagged[0]
    );
}

/// **A spill and a ratio vector that do not describe the same run are refused.**
///
/// Nothing in the types says the two came from one run, and pairing them by position would give
/// every record after the difference its neighbour's verdict — a file that looks entirely normal.
#[test]
fn a_ratio_vector_that_is_not_the_spill_s_length_is_refused() {
    let (spill, output) = a_spill_and_an_output(
        "a_ratio_vector_that_is_not_the_spill_s_length_is_refused",
        vec![a_record(0, 100, "PASS"), a_record(0, 200, "PASS")],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-1.0]);
    let mut writer = a_writer(&output);
    let refused = write_the_records_the_filter_kept(&spill, &verdicts, false, &mut writer)
        .expect_err("one ratio cannot answer for two records");

    let PassThreeError::RatiosDoNotMatchTheSpill { records, ratios } = refused else {
        panic!("expected a pairing failure, got {refused:?}")
    };
    assert_eq!(records, 2);
    assert_eq!(ratios, 1);
}

// ---------------------------------------------------------------- what a failure says

/// **A line that cannot be given its verdict names the record and where in the spill it is.**
///
/// Pass three walks millions of records; a failure that said only what was wrong with the line
/// would not say which line. The ordinal counts from one, because it is a place in a file a person
/// will go and look at.
#[test]
fn a_line_that_cannot_be_patched_names_its_record_and_its_ordinal() {
    // A line with fewer than the nine columns the patch splits on. The second record, on the
    // second contig, so neither the ordinal nor the contig can be a hardcoded first.
    let mut malformed = a_record(1, 200, "PASS");
    malformed.line = b"chr1\t200\t.\tA\tG".to_vec();
    let (spill, output) = a_spill_and_an_output(
        "a_line_that_cannot_be_patched_names_its_record_and_its_ordinal",
        vec![a_record(0, 100, "PASS"), malformed],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-1.0, -2.0]);
    let mut writer = a_writer(&output);
    let failure = write_the_records_the_filter_kept(&spill, &verdicts, false, &mut writer)
        .expect_err("a five-column line is not a record");

    let PassThreeError::Patch {
        contig,
        position,
        ordinal,
        ..
    } = failure
    else {
        panic!("expected a patch failure, got {failure:?}")
    };
    assert_eq!(contig, 1, "the record's own contig, not the first");
    assert_eq!(position, 200, "and its own position");
    assert_eq!(ordinal, 2, "and its place in the spill, counting from one");
}

/// **A record the writer refuses names itself too.**
///
/// The spill's writer does not check the order of what it is given, so a spill can hold records
/// that run backwards; the VCF's writer refuses them, and the failure has to say which record it
/// choked on. Same reason as the patch failure above, on the other path.
#[test]
fn a_write_failure_names_the_record() {
    let (spill, output) = a_spill_and_an_output(
        "a_write_failure_names_the_record",
        vec![a_record(0, 300, "PASS"), a_record(0, 100, "PASS")],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-1.0, -2.0]);
    let mut writer = a_writer(&output);
    let failure = write_the_records_the_filter_kept(&spill, &verdicts, false, &mut writer)
        .expect_err("a VCF cannot run backwards");

    let PassThreeError::Write {
        contig, position, ..
    } = failure
    else {
        panic!("expected a write failure, got {failure:?}")
    };
    assert_eq!(
        position, 100,
        "the record that could not go, not the one before"
    );
    assert_eq!(contig, 0);
}

/// **More ratios than records is refused, as well as fewer.**
///
/// Its sibling covers the short vector. This is the other direction, and it is a different
/// mistake: a longer vector pairs correctly for every record the spill holds and silently
/// discards the tail, so nothing about the file would look wrong.
#[test]
fn a_ratio_vector_longer_than_the_spill_is_refused() {
    let (spill, output) = a_spill_and_an_output(
        "a_ratio_vector_longer_than_the_spill_is_refused",
        vec![a_record(0, 100, "PASS")],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-1.0, -2.0, -3.0]);
    let mut writer = a_writer(&output);
    let refused = write_the_records_the_filter_kept(&spill, &verdicts, false, &mut writer)
        .expect_err("three ratios cannot answer for one record");

    let PassThreeError::RatiosDoNotMatchTheSpill { records, ratios } = refused else {
        panic!("expected a pairing failure, got {refused:?}")
    };
    assert_eq!(records, 1);
    assert_eq!(ratios, 3);
}

/// **The probability is written to six decimals, and the ratio to four.**
///
/// The two precisions are the header's — a record's `PARALOG_LR` is compared against the header's
/// `lr_cut`, and its `PARALOG_POST` read beside the header's fitted rate — so a record written to
/// a different precision than the header cannot be compared with it as written.
#[test]
fn the_two_info_fields_are_written_to_the_headers_precisions() {
    let (spill, output) = a_spill_and_an_output(
        "the_two_info_fields_are_written_to_the_headers_precisions",
        vec![a_record(0, 100, "PASS")],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-4.25]);
    let (_, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    let info = lines[0].split('\t').nth(7).expect("an INFO column");
    let ratio = info
        .split(';')
        .find_map(|field| field.strip_prefix("PARALOG_LR="))
        .expect("the ratio is written");
    let posterior = info
        .split(';')
        .find_map(|field| field.strip_prefix("PARALOG_POST="))
        .expect("the probability is written");

    assert_eq!(
        ratio.split_once('.').expect("a decimal point").1.len(),
        4,
        "the ratio carries the header's cut precision: {ratio}"
    );
    assert_eq!(
        posterior.split_once('.').expect("a decimal point").1.len(),
        6,
        "the probability carries the header's rate precision: {posterior}"
    );
}

// ---------------------------------------------------------------- the ends

/// **A run that called nothing writes a header and no records**, rather than failing.
#[test]
fn a_spill_with_no_records_writes_an_empty_file() {
    let (spill, output) =
        a_spill_and_an_output("a_spill_with_no_records_writes_an_empty_file", vec![]);

    let verdicts = verdicts_that_remove_nothing(Vec::new());
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    assert_eq!(did, WhatTheFilterDid::default());
    assert!(lines.is_empty());
}

/// **Records on a second contig are written in the order the spill holds them**, and the place
/// each is written at comes from its own entry.
///
/// Every other fixture here sits on one contig, where a place built from the wrong entry would
/// still be non-decreasing and pass the writer's ordering check.
#[test]
fn records_on_a_second_contig_are_written_in_the_spill_s_order() {
    let (spill, output) = a_spill_and_an_output(
        "records_on_a_second_contig_are_written_in_the_spill_s_order",
        vec![
            a_record(0, 900, "PASS"),
            a_record(1, 100, "PASS"),
            a_record(1, 200, "PASS"),
        ],
    );

    let verdicts = verdicts_that_remove_nothing(vec![-1.0, -2.0, -3.0]);
    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    assert_eq!(did.written, 3);
    let positions: Vec<&str> = lines
        .iter()
        .map(|line| line.split('\t').next().expect("a contig"))
        .collect();
    assert_eq!(positions, vec!["chr0", "chr1", "chr1"]);
}

// ---------------------------------------------------------------- the windowed rate

/// **With a windowed rate, the verdict and `PARALOG_POST` are the window's.**
///
/// Three records with the same ratio and a run-wide calibration that removes nothing. The
/// windowed probabilities are set by hand: the first is above the windowed cut and is tagged, the
/// second below it and kept, and the third is unscored and carries nothing. Each kept record's
/// `PARALOG_POST` is its own windowed probability, not the run-wide one.
#[test]
fn a_windowed_rate_decides_the_verdict_and_the_probability_written() {
    use crate::paralog::windowed_prior::{WindowedPriorConfig, WindowedVerdicts};
    let (spill, output) = a_spill_and_an_output(
        "a_windowed_rate_decides_the_verdict_and_the_probability_written",
        vec![
            a_record(0, 100, "PASS"),
            a_record(0, 200, "PASS"),
            a_record(0, 300, "PASS"),
        ],
    );
    let mut verdicts = verdicts_that_remove_nothing(vec![2.0, 2.0, f64::NAN]);
    verdicts.windowed = Some(WindowedVerdicts {
        config: WindowedPriorConfig {
            window_bases: 50_000,
            shrink_records: 10.0,
        },
        posteriors: vec![0.995, 0.25, f64::NAN],
        posterior_cut: Some(0.99),
        occupied_bins: 1,
        local_rates: None,
        pulled_towards: 0.02,
    });

    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, true);

    assert_eq!(
        did,
        WhatTheFilterDid {
            written: 3,
            dropped: 0,
            tagged: 1,
            unscored: 1,
            ..WhatTheFilterDid::default()
        }
    );
    assert_eq!(lines[0].split('\t').nth(6), Some("hiddenDup"));
    assert!(lines[0].contains("PARALOG_POST=0.995000"), "{}", lines[0]);
    assert_eq!(lines[1].split('\t').nth(6), Some("PASS"));
    assert!(lines[1].contains("PARALOG_POST=0.250000"), "{}", lines[1]);
    assert!(!lines[2].contains("PARALOG_"), "{}", lines[2]);
}

// ---------------------------------------------------------------- the reading and preparing threads

/// **Across several batches, each written line carries its own record's ratio, in spill order.**
/// The reading thread numbers entries as it copies them and the verdict is looked up at that
/// number, so a batch numbered from the wrong start, prepared twice, skipped or handed back out
/// of order would put a neighbour's ratio on a line. Every ratio here is distinct, and the
/// positions say which record each line is.
#[test]
fn ratios_across_several_batches_land_on_their_own_records() {
    let records = 2 * super::PREPARING_BATCH + 7;
    let entries: Vec<SpillEntry> = (0..records)
        .map(|index| a_record(0, 100 + index as u64, "PASS"))
        .collect();
    let ratios: Vec<f64> = (0..records)
        .map(|index| -1.0 - index as f64 / 64.0)
        .collect();
    let (spill, output) = a_spill_and_an_output(
        "ratios_across_several_batches_land_on_their_own_records",
        entries,
    );

    let (did, lines) = write_and_read_back(
        &spill,
        &output,
        &verdicts_that_remove_nothing(ratios.clone()),
        false,
    );

    assert_eq!(did.written, records as u64);
    assert_eq!(lines.len(), records);
    for (index, line) in lines.iter().enumerate() {
        let position: u64 = line
            .split('\t')
            .nth(1)
            .expect("a POS")
            .parse()
            .expect("a number");
        assert_eq!(position, 100 + index as u64, "line {index} is out of order");
        let expected = format!("PARALOG_LR={:.*}", PARALOG_RATIO_DECIMALS, ratios[index]);
        assert!(
            line.contains(&expected),
            "line {index} should carry {expected}: {line}"
        );
    }
}

/// **A record refused early is reported ahead of a read failure later in the same batch.** The
/// preparing thread prepares the entries the reader did copy before handing on the reader's
/// failure, and the writing thread meets them in order — so the unpatchable line at the head of
/// the file is the failure, not the cut near its end.
#[test]
fn the_first_refusal_in_file_order_is_the_one_reported() {
    let mut malformed = a_record(0, 100, "PASS");
    malformed.line = b"chr0\t100\t.\tA\tG".to_vec();
    let mut entries = vec![malformed];
    entries.extend((1..10).map(|index| a_record(0, 100 + index, "PASS")));
    let (spill, output) = a_spill_and_an_output(
        "the_first_refusal_in_file_order_is_the_one_reported",
        entries,
    );
    let whole = fs::metadata(spill.path()).expect("the spill exists").len();
    fs::OpenOptions::new()
        .write(true)
        .open(spill.path())
        .expect("the spill opens")
        .set_len(whole - 3)
        .expect("the spill is truncated");

    let verdicts = verdicts_that_remove_nothing(vec![-1.0; 10]);
    let mut writer = a_writer(&output);
    let failure = write_the_records_the_filter_kept(&spill, &verdicts, false, &mut writer)
        .expect_err("an unpatchable line and a cut file are both refusals");

    let PassThreeError::Patch { ordinal, .. } = failure else {
        panic!("expected the first record's patch failure, got {failure:?}")
    };
    assert_eq!(ordinal, 1);
}

// ---------------------------------------------------------------- window records' flank changes

/// A window record's flank changes parked beside it, pointing at it `offset` entries away.
fn a_flank_record(position: u64, offset: i8) -> SpillEntry {
    SpillEntry {
        window_record_offset: Some(offset),
        ..a_record(0, position, "PASS")
    }
}

/// A window record: a repeat tract.
fn a_window_record(position: u64) -> SpillEntry {
    SpillEntry {
        is_repeat_tract: true,
        ..a_record(0, position, "PASS")
    }
}

/// **A flank record is written only where its window record is flagged**, and then judged on its
/// own ratio: the first window record is dropped and its flank record written, the second kept and
/// its flank record not written.
#[test]
fn a_flank_record_is_written_only_where_its_window_record_is_dropped() {
    let (spill, output) = a_spill_and_an_output(
        "a_flank_record_is_written_only_where_its_window_record_is_dropped",
        vec![
            a_flank_record(100, 1),
            a_window_record(100),
            a_flank_record(108, -2),
            a_window_record(200),
            a_flank_record(203, -1),
        ],
    );
    let mut verdicts = verdicts_that_remove_nothing(vec![9.0, 9.0, -5.0, -9.0, -9.0]);
    verdicts.windowed = Some(crate::paralog::windowed_prior::WindowedVerdicts {
        config: crate::paralog::windowed_prior::WindowedPriorConfig {
            window_bases: 50_000,
            shrink_records: 10.0,
        },
        // The first flank record is itself above the cut, the second below it.
        posteriors: vec![0.995, 0.995, 0.01, 0.001, 0.001],
        posterior_cut: Some(0.99),
        occupied_bins: 1,
        local_rates: None,
        pulled_towards: 0.02,
    });

    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, false);

    let positions: Vec<&str> = lines
        .iter()
        .map(|line| line.split('\t').nth(1).expect("a POS column"))
        .collect();
    assert_eq!(
        positions,
        vec!["108", "200"],
        "the flagged window record goes with its flagged flank record, its other flank record is \
         written, and the kept window record's flank record is not"
    );
    assert_eq!(did.dropped, 2);
    assert_eq!(did.written, 2);
    assert_eq!(did.flank_records_written, 1);
    assert_eq!(did.flank_records_not_needed, 1);
}

/// **Tagging writes what dropping writes, plus the flagged records on the filter's id** — so the
/// flagged window record's flank record is written in both, and the file filtered on `PASS` is the
/// dropping run's.
#[test]
fn tagging_also_writes_a_flagged_window_record_s_flank_record() {
    let (spill, output) = a_spill_and_an_output(
        "tagging_also_writes_a_flagged_window_record_s_flank_record",
        vec![a_flank_record(100, 1), a_window_record(100)],
    );
    let mut verdicts = verdicts_that_remove_nothing(vec![-5.0, 9.0]);
    verdicts.windowed = Some(crate::paralog::windowed_prior::WindowedVerdicts {
        config: crate::paralog::windowed_prior::WindowedPriorConfig {
            window_bases: 50_000,
            shrink_records: 10.0,
        },
        posteriors: vec![0.01, 0.995],
        posterior_cut: Some(0.99),
        occupied_bins: 1,
        local_rates: None,
        pulled_towards: 0.02,
    });

    let (did, lines) = write_and_read_back(&spill, &output, &verdicts, true);

    assert_eq!(
        lines.len(),
        2,
        "the flank record, then the tagged window record"
    );
    assert_eq!(lines[0].split('\t').nth(6), Some("PASS"));
    assert_eq!(lines[1].split('\t').nth(6), Some("hiddenDup"));
    assert_eq!(did.tagged, 1);
    assert_eq!(did.flank_records_written, 1);
}
