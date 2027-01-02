use super::*;
use crate::neighbour_evidence::stage::{NeighbourEvidenceSwitch, decide};
use crate::window_coverage::CoverageByGcHistogram;

/// A finished, empty spill in its own directory.
fn a_finished_spill(directory: &Path) -> SpillFile {
    let mut spill = SpillFile::in_directory(directory);
    spill.finish_writing().expect("an empty spill finishes");
    spill
}

fn the_metadata(inbreeding: &[InbreedingF]) -> VcfHeaderMetadata {
    let ploidy = Ploidy::try_new(2).expect("two copies");
    let coefficients: Vec<f64> = inbreeding.iter().map(|f| f.get()).collect();
    VcfHeaderMetadata::try_new(
        vec![
            HeaderContig {
                name: "chr1".to_string(),
                length: 1_000,
                md5: Some([7; 16]),
            },
            HeaderContig {
                name: "chr2".to_string(),
                length: 2_000,
                md5: None,
            },
        ],
        vec!["a".to_string(), "b".to_string()],
        "pvc call-from-psps --psp a.psp --psp b.psp".to_string(),
        "/genome.fa".to_string(),
        "pvc_calls.log".to_string(),
        "parameters.toml (md5 0123)".to_string(),
    )
    .expect("a valid header")
    .the_low_base_quality_test_ran()
    .the_neighbour_evidence_decision(
        decide(NeighbourEvidenceSwitch::On, &coefficients, ploidy)
            .with_window_bytes(123_456_789)
            .with_window_floor(250_000)
            .with_path_agreement(PathAgreement::try_new(0.7).expect("a share"))
            .with_duplicated_segments(vec![
                DuplicatedSegments::default(),
                DuplicatedSegments::from_segments([
                    (0, a_duplicated_segment(10, 90)),
                    (0, a_duplicated_segment(200, 250)),
                    (1, a_duplicated_segment(1_500, 1_999)),
                ]),
            ]),
    )
}

fn a_duplicated_segment(first: u64, last: u64) -> DuplicatedSegment {
    DuplicatedSegment {
        first,
        last,
        copies: 4.0 / 3.0,
        probability: 0.1 + 0.2,
    }
}

/// **A resume point comes back as the values calling handed the filter**, bit for bit: the
/// histograms, the inbreeding, what was asked of the filter, the header with its refinement
/// decision, the ploidy, the regions walked, and the spill's entry count.
#[test]
fn a_resume_point_is_read_back_as_it_was_written() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let spill = a_finished_spill(directory.path());
    let inbreeding = vec![
        InbreedingF::try_new(0.1 + 0.2).expect("a fraction"),
        InbreedingF::try_new(0.985_360_790_626_451_1).expect("a fraction"),
    ];
    let histograms = vec![
        SampleHistogram::Fitted(CoverageByGcHistogram {
            window_bp: 1_000,
            gc_bins: 2,
            depth_bin_width: 1.0 / 3.0,
            depth_bins: 1,
            windows_folded: 5,
            windows_under_the_floor: 1,
            depth_summed: 40,
            depth_rises: 2,
            counts: vec![1, 0, 3, 1],
        }),
        SampleHistogram::NoWindowFinalised,
    ];
    let asked_for = WhatTheOperatorAskedFor {
        target_fdr: TargetFdr::try_new(0.01).expect("a target"),
        tag_instead_of_dropping: true,
        window_bases: 50_000,
        carriers_are_left_out: true,
    };
    let metadata = the_metadata(&inbreeding);
    let ploidy = Ploidy::try_new(2).expect("two copies");
    let walked = GenomeRegions::from_normalized_spans(
        vec![
            Region {
                chrom_id: 0,
                start: 10,
                end: 130,
            },
            Region {
                chrom_id: 1,
                start: 1_500,
                end: 2_000,
            },
        ],
        &[
            ContigBounds {
                name: "chr1",
                length: 1_000,
            },
            ContigBounds {
                name: "chr2",
                length: 2_000,
            },
        ],
    )
    .expect("normalized regions");

    assert!(!is_resumable(directory.path()));
    save(
        &spill,
        &histograms,
        &inbreeding,
        asked_for,
        &metadata,
        ploidy,
        Some(&walked),
    )
    .expect("saved");
    assert!(is_resumable(directory.path()));

    let back = load(directory.path()).expect("read back");
    assert_eq!(back.histograms, histograms);
    assert_eq!(
        back.inbreeding
            .iter()
            .map(|f| f.get().to_bits())
            .collect::<Vec<_>>(),
        inbreeding
            .iter()
            .map(|f| f.get().to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(back.asked_for, asked_for);
    assert_eq!(back.metadata, metadata);
    assert_eq!(back.ploidy, ploidy);
    assert_eq!(back.walked, Some(walked));
    assert_eq!(back.spill.entries_written(), spill.entries_written());
}

/// **A manifest whose duplicated segments are not one entry a sample is refused**: a sample's
/// segments given to another would leave the wrong one out of refinement.
#[test]
fn duplicated_segments_of_another_number_of_samples_are_refused() {
    let inbreeding = vec![InbreedingF::try_new(0.5).expect("a fraction"); 2];
    let metadata = the_metadata(&inbreeding);
    let decision = metadata.neighbour_evidence().expect("a decision");
    let read_back = RefinementParts::of(decision).into_decision(&inbreeding);
    assert_eq!(read_back.expect("one entry a sample"), *decision);
    let one_sample_more = vec![inbreeding[0]; 3];
    assert!(matches!(
        RefinementParts::of(decision).into_decision(&one_sample_more),
        Err(ResumeError::Invalid { .. })
    ));
}

/// **A manifest from a build whose spill is laid out otherwise is refused**, rather than its
/// spill misread.
#[test]
fn a_resume_point_from_another_spill_layout_is_refused() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let spill = a_finished_spill(directory.path());
    let inbreeding = vec![
        InbreedingF::try_new(0.5).expect("a fraction"),
        InbreedingF::try_new(0.5).expect("a fraction"),
    ];
    save(
        &spill,
        &[
            SampleHistogram::NoWindowFinalised,
            SampleHistogram::NoWindowFinalised,
        ],
        &inbreeding,
        WhatTheOperatorAskedFor {
            target_fdr: TargetFdr::try_new(0.01).expect("a target"),
            tag_instead_of_dropping: false,
            window_bases: 0,
            carriers_are_left_out: false,
        },
        &the_metadata(&inbreeding),
        Ploidy::try_new(2).expect("two copies"),
        None,
    )
    .expect("saved");
    let path = directory.path().join(RESUME_FILE_NAME);
    let text = std::fs::read_to_string(&path).expect("the manifest");
    for other in [SPILL_FORMAT - 1, SPILL_FORMAT + 1] {
        let changed = text.replace(
            &format!("\"spill_format\": {SPILL_FORMAT}"),
            &format!("\"spill_format\": {other}"),
        );
        assert_ne!(changed, text, "the manifest names the spill's layout");
        std::fs::write(&path, changed).expect("rewritten");

        assert!(
            matches!(
                load(directory.path()),
                Err(ResumeError::OtherFormat { what: "spill", found, .. }) if found == other
            ),
            "layout {other}"
        );
    }
}

/// **A manifest that does not say how the run treated its samples' duplicated segments is
/// refused**, and so is one of the layout that could leave it unsaid: read as a run without
/// segments, the resumed run would re-call each sample inside its own.
#[test]
fn a_manifest_silent_about_the_duplicated_segments_is_refused() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let spill = a_finished_spill(directory.path());
    let inbreeding = vec![InbreedingF::try_new(0.5).expect("a fraction"); 2];
    save(
        &spill,
        &[
            SampleHistogram::NoWindowFinalised,
            SampleHistogram::NoWindowFinalised,
        ],
        &inbreeding,
        WhatTheOperatorAskedFor {
            target_fdr: TargetFdr::try_new(0.01).expect("a target"),
            tag_instead_of_dropping: false,
            window_bases: 0,
            carriers_are_left_out: true,
        },
        &the_metadata(&inbreeding),
        Ploidy::try_new(2).expect("two copies"),
        None,
    )
    .expect("saved");
    let path = directory.path().join(RESUME_FILE_NAME);
    let whole: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&path).expect("the manifest")).expect("JSON");
    let loaded = |change: &dyn Fn(&mut serde_json::Value)| {
        let mut manifest = whole.clone();
        change(&mut manifest);
        // As a build that wrote it so would have: with the right checksum, where it is readable.
        if let Ok(mut readable) = serde_json::from_value::<Manifest>(manifest.clone()) {
            readable.manifest_checksum = None;
            manifest["manifest_checksum"] = readable.checksum().into();
        }
        std::fs::write(&path, manifest.to_string()).expect("rewritten");
        load(directory.path())
    };
    assert!(loaded(&|_| ()).is_ok());
    for (section, field) in [
        ("hidden_dup", "carriers_are_left_out"),
        ("refinement", "duplicated"),
    ] {
        let without = loaded(&|manifest| {
            let removed = manifest[section]
                .as_object_mut()
                .expect("a section")
                .remove(field);
            assert!(removed.is_some(), "{section}.{field}");
        });
        assert!(
            matches!(without, Err(ResumeError::Manifest { .. })),
            "{section}.{field}"
        );
    }
    let older = loaded(&|manifest| {
        manifest["resume_format"] = 1.into();
        manifest["hidden_dup"]
            .as_object_mut()
            .expect("a section")
            .remove("carriers_are_left_out");
    });
    assert!(matches!(
        older,
        Err(ResumeError::OtherFormat {
            what: "resume manifest",
            found: 1,
            ..
        })
    ));
}

/// **A directory where calling never ended holds no resume point**, and reading one says so.
#[test]
fn a_directory_without_a_manifest_is_not_resumable() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    assert!(!is_resumable(directory.path()));
    assert!(matches!(
        load(directory.path()),
        Err(ResumeError::Read { .. })
    ));
}

/// **A manifest says whether the core floor was set on its own, and an older one is read as the
/// run it was** (code review 2026-11-24, Mi2): a resumed run given a new `--refine-window-floor`
/// moves the core floor with it only where the stopped run left it unset. A manifest written
/// before the core floor existed had none set; one written before this was recorded had it set
/// exactly where it differs from the margin floor.
#[test]
fn a_manifest_says_whether_the_core_floor_was_set_on_its_own() {
    let inbreeding = vec![InbreedingF::try_new(0.9).expect("a fraction"); 2];
    let coefficients: Vec<f64> = inbreeding.iter().map(|f| f.get()).collect();
    let ploidy = Ploidy::try_new(2).expect("two copies");
    let default = decide(NeighbourEvidenceSwitch::On, &coefficients, ploidy);
    let given = default.clone().with_core_floor(300_000);
    // Written, then read back with `drop` keys taken out of the manifest's JSON.
    let read_back = |decision: &NeighbourEvidenceDecision, drop: &[&str]| {
        let mut json = serde_json::to_value(RefinementParts::of(decision)).expect("to JSON");
        for key in drop {
            json.as_object_mut().expect("an object").remove(*key);
        }
        serde_json::from_value::<RefinementParts>(json)
            .expect("from JSON")
            .into_decision(&inbreeding)
            .expect("a decision")
    };
    for keys in [
        &[][..],
        &["core_floor_given"],
        &["core_floor_given", "core_floor_bases"],
    ] {
        let back = read_back(&default, keys);
        assert!(!back.core_floor_given, "{keys:?}");
        assert_eq!(
            back.with_window_floor(800_000).sizes.core_floor_bases,
            800_000
        );
    }
    for keys in [&[][..], &["core_floor_given"]] {
        let back = read_back(&given, keys);
        assert!(back.core_floor_given, "{keys:?}");
        assert_eq!(
            back.with_window_floor(800_000).sizes.core_floor_bases,
            300_000
        );
    }
    assert_eq!(read_back(&given, &[]), given);
}

/// A resume point of two samples, one with a histogram, and the texts of its manifest and of its
/// histograms.
fn a_saved_resume_point(directory: &Path) -> (SpillFile, String, String) {
    let spill = a_finished_spill(directory);
    let inbreeding = vec![InbreedingF::try_new(0.5).expect("a fraction"); 2];
    save(
        &spill,
        &[
            SampleHistogram::Fitted(CoverageByGcHistogram {
                window_bp: 1_000,
                gc_bins: 2,
                depth_bin_width: 1.0 / 3.0,
                depth_bins: 1,
                windows_folded: 5,
                windows_under_the_floor: 1,
                depth_summed: 40,
                depth_rises: 2,
                counts: vec![1, 0, 3, 1],
            }),
            SampleHistogram::NoWindowFinalised,
        ],
        &inbreeding,
        WhatTheOperatorAskedFor {
            target_fdr: TargetFdr::try_new(0.01).expect("a target"),
            tag_instead_of_dropping: false,
            window_bases: 50_000,
            carriers_are_left_out: true,
        },
        &the_metadata(&inbreeding),
        Ploidy::try_new(2).expect("two copies"),
        None,
    )
    .expect("saved");
    let read = |name: &str| std::fs::read_to_string(directory.join(name)).expect("written");
    (spill, read(RESUME_FILE_NAME), read(HISTOGRAMS_FILE_NAME))
}

/// **A manifest or a histograms' file damaged in any way is refused, or still says what it said**:
/// one digit of an inbreeding coefficient or of a histogram's cell gave other calls without a word
/// (2027-01-02), and a wrong number of entries an abort.
#[test]
fn a_damaged_resume_point_is_refused_or_says_the_same() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let (_spill, manifest, histograms) = a_saved_resume_point(directory.path());
    let all_of_it = |point: ResumePoint| {
        (
            point.spill.entries_written(),
            point.histograms,
            point
                .inbreeding
                .iter()
                .map(|f| f.get().to_bits())
                .collect::<Vec<_>>(),
            (point.asked_for, point.metadata),
            (point.ploidy, point.walked),
        )
    };
    let whole = all_of_it(load(directory.path()).expect("whole"));
    let mut damage = crate::damaged_text::Damage::seeded(20_270_102);
    for (name, text) in [
        (RESUME_FILE_NAME, &manifest),
        (HISTOGRAMS_FILE_NAME, &histograms),
    ] {
        let path = directory.path().join(name);
        let mut refused = 0;
        for _ in 0..2_000 {
            let damaged = damage.of(text);
            std::fs::write(&path, &damaged).expect("rewritten");
            match load(directory.path()) {
                Ok(point) => assert!(all_of_it(point) == whole, "{name}:\n{damaged}"),
                Err(_) => refused += 1,
            }
        }
        assert!(refused > 1_500, "{name}: {refused}");
        std::fs::write(&path, text).expect("put back");
    }
}

/// **A resume point of layout 2, which had no checksums, is still read**, and one of today's
/// layout that has lost one is not.
#[test]
fn a_resume_point_without_checksums_is_read_only_in_the_layout_that_had_none() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let (_spill, manifest, _) = a_saved_resume_point(directory.path());
    let path = directory.path().join(RESUME_FILE_NAME);
    for checksum in ["manifest_checksum", "histograms_checksum"] {
        let mut without: serde_json::Value = serde_json::from_str(&manifest).expect("JSON");
        let fields = without.as_object_mut().expect("an object");
        assert!(fields.remove(checksum).is_some());
        std::fs::write(&path, without.to_string()).expect("rewritten");
        assert!(matches!(
            load(directory.path()),
            Err(ResumeError::Altered { .. })
        ));
    }
    let mut layout_2: serde_json::Value = serde_json::from_str(&manifest).expect("JSON");
    layout_2["resume_format"] = 2.into();
    let fields = layout_2.as_object_mut().expect("an object");
    fields.remove("manifest_checksum");
    fields.remove("histograms_checksum");
    std::fs::write(&path, layout_2.to_string()).expect("rewritten");
    assert!(load(directory.path()).is_ok());
}
