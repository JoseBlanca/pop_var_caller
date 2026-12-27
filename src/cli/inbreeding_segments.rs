//! **The inbreeding segments between the two commands that touch them**
//! (`doc/devel/ng/spec/local_autozygosity.md` §2, §4.3, §6).
//!
//! An inbreeding segment is a stretch of a sample's genome where its two chromosome copies are
//! identical because both come from one recent ancestor. The segments depend on the cohort and
//! on the fitted error model, as the parameters file does, so the command that writes that file
//! estimates them:
//!
//! | command | what it does about the segments |
//! |---|---|
//! | `estimate-parameters` | after its fits, walks the psps once more, fits each sample, and writes the segments file beside its output and the `[autozygosity]` section into its output ([`crate::cli::estimate_parameters`]) |
//! | `call-from-psps` | reads the segments file beside `--parameters` and calls with it; it estimates nothing and writes nothing beside the parameters file |
//!
//! This module holds what both need: the two fingerprints that tie a segments file to its
//! parameters file and its psps, how the parameters file says whether the segments were
//! estimated, and the reading of the segments for calling.
//!
//! **The parameters file says whether the segments were estimated**, so that a missing segments
//! file is never taken for "there are none" ([`WhatTheFileSays`]):
//!
//! | `[autozygosity]` in the parameters file | what `call-from-psps` does at ploidy 2 |
//! |---|---|
//! | one row a sample | calls with the segments file beside it, refusing a missing or mismatched one |
//! | present, with no rows | calls with each sample's genome-wide coefficient: `estimate-parameters` was told not to estimate them |
//! | absent | refuses: the file was not written by an `estimate-parameters` that estimates them |
//!
//! `call-from-psps --no-inbreeding-segments` calls with each sample's genome-wide coefficient
//! whatever the file says.
//!
//! **`PVC_AUTOZYGOSITY=off` on a calling run is refused where the run would call with
//! segments.** Until 2026-12-24 that line called without them; it is now read by
//! `estimate-parameters` only, and a script that still sets it around `call-from-psps` is told
//! to use the flag.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::calling::local_inbreeding::LocalInbreeding;
use crate::calling::local_inbreeding::emission_file::EmissionFileError;
use crate::calling::local_inbreeding::model::{LEAST_DECIDED_SHARE, MOST_SWITCHES_PER_MB};
use crate::calling::local_inbreeding::segments::{
    SampleSegments, SegmentsFileError, SegmentsFingerprint, read_segments_file,
    segments_path_beside,
};
use crate::calling::parameters_file::{
    Autozygosity, AutozygosityRow, FORMAT_THAT_ADDED_THE_AUTOZYGOSITY, ParametersFile,
};
use crate::psp::{PspReadError, PspReader};

/// The flag of `call-from-psps` that calls without the segments.
pub(crate) const WITHOUT_SEGMENTS_FLAG: &str = "--no-inbreeding-segments";

/// **The variable that leaves the step out of `estimate-parameters`, for measurement only**:
/// `off`. The parameters file then says that no segments were estimated, and calling uses each
/// sample's genome-wide coefficient.
pub(crate) const STEP_VARIABLE: &str = "PVC_AUTOZYGOSITY";

/// Errors of the step, and of reading its results for calling.
#[derive(Debug, thiserror::Error)]
pub enum AutozygosityStepError {
    #[error("{variable}={value} is not a value it takes: use {takes}, or unset it")]
    UnknownValue {
        variable: &'static str,
        value: String,
        takes: &'static str,
    },
    #[error(
        "the parameters file {parameters} does not say whether the inbreeding segments were \
         estimated: it has no [autozygosity] section, so it was written by a pvc older than \
         2026-12-24 or by a calling run, not by this pvc's estimate-parameters. Run \
         `pvc estimate-parameters` again for these psps, which estimates the segments and writes \
         them beside the parameters file; or give {WITHOUT_SEGMENTS_FLAG} to call with each \
         sample's genome-wide inbreeding coefficient"
    )]
    TheFileDoesNotSay { parameters: PathBuf },
    /// The variable that made `call-from-psps` call without segments until 2026-12-24 is set to
    /// `off` on a calling run that is about to call with them.
    #[error(
        "{STEP_VARIABLE}=off is set, and it no longer makes call-from-psps call without the \
         inbreeding segments: since 2026-12-24 only estimate-parameters reads it. This run would \
         call with the segments stored beside {parameters}. Give {WITHOUT_SEGMENTS_FLAG} to call \
         without them, or unset {STEP_VARIABLE} to call with them"
    )]
    SwitchedOffForAnotherCommand { parameters: PathBuf },
    #[error(transparent)]
    Emission(#[from] EmissionFileError),
    #[error(transparent)]
    Segments(#[from] SegmentsFileError),
    #[error("reading the parameters file {path}: {message}")]
    ParametersFile { path: PathBuf, message: String },
    #[error("{action} {path}: {source}")]
    Io {
        action: &'static str,
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    /// The scratch file of the pass over the psps does not hold the sites the pass wrote.
    #[error(
        "{path} holds {read} sites, and the pass over the psps wrote {written} to it: the file \
         changed while this run was using it, so no segments were estimated from it. Check that \
         no other process writes there, and run `pvc estimate-parameters` again"
    )]
    EmissionsChanged {
        path: PathBuf,
        written: u64,
        read: u64,
    },
    #[error("opening the psp {path} to fingerprint it: {source}")]
    Psp {
        path: PathBuf,
        #[source]
        source: PspReadError,
    },
    /// The walk over the psps that gathers the segments' evidence could not be set up.
    #[error("setting up the walk over the psps that the inbreeding segments are estimated from")]
    Calling(#[source] Box<crate::cli::calling_run::CallingRunError>),
    /// That walk was refused, or stopped.
    #[error("the walk over the psps that the inbreeding segments are estimated from stopped")]
    Run(#[source] Box<crate::run::RunError>),
    /// The `[misplacement]` rows `estimate-parameters` just fitted do not fit the psps.
    #[error("the [misplacement] rows fitted from the census do not fit these psps")]
    ReadStray(#[source] crate::calling::read_stray::ReadStrayParametersError),
}

/// **Whether `estimate-parameters` leaves the step out**: [`STEP_VARIABLE`] set to `off`.
///
/// # Errors
///
/// Any other value of the variable.
pub(crate) fn the_step_is_left_out() -> Result<bool, AutozygosityStepError> {
    left_out_by(std::env::var(STEP_VARIABLE).ok().as_deref())
}

/// [`the_step_is_left_out`], with the variable's value handed in. An empty value is an unset
/// variable.
fn left_out_by(variable: Option<&str>) -> Result<bool, AutozygosityStepError> {
    match variable {
        None | Some("") => Ok(false),
        Some("off") => Ok(true),
        Some(other) => Err(AutozygosityStepError::UnknownValue {
            variable: STEP_VARIABLE,
            value: other.to_owned(),
            takes: "off, which makes estimate-parameters leave the inbreeding segments out",
        }),
    }
}

/// A parameters file's text, parsed; `path` is named in the refusal.
pub(crate) fn parsed(text: &str, path: &Path) -> Result<ParametersFile, AutozygosityStepError> {
    ParametersFile::from_toml(text).map_err(|error| AutozygosityStepError::ParametersFile {
        path: path.to_path_buf(),
        message: error.to_string(),
    })
}

pub(crate) fn read_parameters_file(path: &Path) -> Result<ParametersFile, AutozygosityStepError> {
    let text = std::fs::read_to_string(path).map_err(|source| AutozygosityStepError::Io {
        action: "reading",
        path: path.to_path_buf(),
        source,
    })?;
    parsed(&text, path)
}

/// **The parameters file's fingerprint: its text as this build writes it, without
/// `[autozygosity]`, without the `[misplacement]` rows the first pass wrote, and at this build's
/// format version.** The version is left out because writing the section raises a format-12 file
/// to 13 ([`with_autozygosity`]), which must not make the segments fitted from that file look
/// stale.
///
/// **The rows the census fit wrote stay in** (`read_stray_floor_in_census.md` §5.4): the
/// first pass scores the deep samples with them, so they shape the segments, and a new fit of
/// them makes segments fitted under the old ones stale. The first pass's own rows are fitted in
/// the same pass and written before the fingerprint is taken, so they are left out; a file
/// holding none of the first kind digests as one without the section.
///
/// **So the file `estimate-parameters` writes matches its own segments**: everything the step
/// adds to the file after the fits is left out of the fingerprint.
fn parameters_digest_of(mut file: ParametersFile) -> u64 {
    file.autozygosity = None;
    file.misplacement = file
        .misplacement
        .as_ref()
        .map(crate::calling::parameters_file::Misplacement::fitted_by_estimate_parameters)
        .filter(|kept| !kept.read_groups.is_empty());
    file.format_version = crate::calling::parameters_file::FORMAT_VERSION;
    xxhash_rust::xxh3::xxh3_64(file.to_toml().as_bytes())
}

/// **The parameters file with the step's `[autozygosity]` section.** A format-12 file (fitted
/// by an older build) cannot carry the section, so its version is raised to the format that added
/// it; without that the next read refuses the file.
///
/// **The rows go in sample-name order**, so the file does not depend on the order the psps were
/// named in: the VCF header records the file's md5. Rows are looked up by name.
pub(crate) fn with_autozygosity(
    mut file: ParametersFile,
    mut rows: Vec<AutozygosityRow>,
) -> ParametersFile {
    rows.sort_by(|one, other| one.sample.cmp(&other.sample));
    file.autozygosity = Some(Autozygosity {
        by_sample: rows,
        segments_file: None,
    });
    file.format_version = file.format_version.max(FORMAT_THAT_ADDED_THE_AUTOZYGOSITY);
    file
}

/// **The parameters file saying that no segments were estimated**: the section with no rows
/// ([`WhatTheFileSays::NotEstimated`]).
pub(crate) fn without_segments_estimated(file: ParametersFile) -> ParametersFile {
    with_autozygosity(file, Vec::new())
}

/// **The parameters file saying that it was fitted with the segments file of this digest**, whose
/// inbred segments calling uses: no segments were estimated beside it.
pub(crate) fn fitted_with_the_segments_file(
    file: ParametersFile,
    segments_file: &str,
) -> ParametersFile {
    let mut file = without_segments_estimated(file);
    if let Some(section) = &mut file.autozygosity {
        section.segments_file = Some(segments_file.to_owned());
    }
    file
}

/// **What a parameters file says about the inbreeding segments.**
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WhatTheFileSays {
    /// `[autozygosity]` holds a row a sample: the segments were estimated, and the segments file
    /// was written beside this one.
    Estimated,
    /// `[autozygosity]` is there and holds no row: `estimate-parameters` was told to leave the
    /// step out. A cohort has one sample or more, so a step that ran wrote one row or more.
    NotEstimated,
    /// No `[autozygosity]` section: the file was not written by an `estimate-parameters` that
    /// runs the step.
    Nothing,
}

impl WhatTheFileSays {
    pub(crate) fn of(file: &ParametersFile) -> Self {
        match &file.autozygosity {
            None => Self::Nothing,
            Some(section) if section.by_sample.is_empty() => Self::NotEstimated,
            Some(_) => Self::Estimated,
        }
    }
}

/// **The fingerprints of a parameters file and a set of psps** (spec §4.3): the parameters
/// file's text as this build writes it, without what the step itself adds; and each psp's sample
/// name and footer, whatever order the psps are named in.
///
/// # Errors
///
/// When a psp cannot be read.
pub(crate) fn fingerprint_of(
    parameters: ParametersFile,
    psps: &[PathBuf],
) -> Result<SegmentsFingerprint, AutozygosityStepError> {
    Ok(SegmentsFingerprint {
        parameters: parameters_digest_of(parameters),
        psp_set: psp_set_digest_of(psps)?,
    })
}

/// **The digest of a run's psps**: each psp's sample name and footer, the psps taken in the
/// order of those bytes and not in the order the run names them. Segments are looked up by sample
/// name, so the same files named in another order are the same set.
///
/// # Errors
///
/// When a psp cannot be opened.
pub(crate) fn psp_set_digest_of(psps: &[PathBuf]) -> Result<u64, AutozygosityStepError> {
    let mut identities = Vec::with_capacity(psps.len());
    for path in psps {
        let mut identity = Vec::new();
        let reader = PspReader::open(path).map_err(|source| AutozygosityStepError::Psp {
            path: path.clone(),
            source,
        })?;
        let footer = reader.footer();
        identity.extend_from_slice(reader.header().sample.as_bytes());
        identity.push(0);
        for word in [
            footer.index_offset,
            footer.index_bytes,
            footer.trailer_offset,
            footer.trailer_bytes,
            footer.n_blocks,
            u64::from(footer.index_checksum),
        ] {
            identity.extend_from_slice(&word.to_le_bytes());
        }
        identities.push(identity);
    }
    identities.sort_unstable();
    Ok(xxhash_rust::xxh3::xxh3_64(&identities.concat()))
}

/// **`path` with `.<process id>.<ending>` added**: the name of a scratch file of this process
/// beside `path`. Two `estimate-parameters` runs given one `--output` (a job submitted twice)
/// then never write each other's scratch. With one shared name, 28 of 30 such pairs of runs on
/// six samples ended with one run stopped by `No such file or directory` on a scratch file the
/// other had renamed or removed (review of 2026-12-25).
pub(crate) fn scratch_beside(path: &Path, ending: &str) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(format!(".{}.{ending}", std::process::id()));
    PathBuf::from(name)
}

/// Write `bytes` to `path` through a temporary file beside it, so a reader never sees half a file.
/// The temporary file is this process's own ([`scratch_beside`]).
pub(crate) fn write_replacing(path: &Path, bytes: &[u8]) -> Result<(), AutozygosityStepError> {
    let temporary = scratch_beside(path, "partial");
    std::fs::write(&temporary, bytes).map_err(|source| AutozygosityStepError::Io {
        action: "writing",
        path: temporary.clone(),
        source,
    })?;
    std::fs::rename(&temporary, path).map_err(|source| AutozygosityStepError::Io {
        action: "renaming into place",
        path: path.to_path_buf(),
        source,
    })
}

/// **The log lines naming every inbred sample whose segments cannot be trusted** (spec §3.6),
/// with the numbers that ruled each out, read from the parameters file's `rows`; `None` where
/// there is none. Such a sample is called at its genome-wide coefficient, as a sample found not
/// inbred is.
pub(crate) fn untrustworthy_samples_listing(
    rows: &[AutozygosityRow],
    segments: &[SampleSegments],
) -> Option<String> {
    let untrustworthy: Vec<&str> = segments
        .iter()
        .filter(|sample| sample.is_untrustworthy())
        .map(|sample| sample.sample.as_str())
        .collect();
    if untrustworthy.is_empty() {
        return None;
    }
    let listing = untrustworthy
        .iter()
        .map(|name| match rows.iter().find(|row| row.sample == *name) {
            Some(row) => format!(
                "  {name}: {:.1} switches a megabase (at most {MOST_SWITCHES_PER_MB}), {:.2} of \
                 sites decided (at least {LEAST_DECIDED_SHARE})",
                row.expected_switches_per_mb, row.decided_share
            ),
            None => format!("  {name}"),
        })
        .collect::<Vec<_>>()
        .join("\n");
    Some(format!(
        "autozygosity: the inbreeding along the genome of {} sample(s) could not be trusted; \
         they are called at their genome-wide coefficient:\n{listing}",
        untrustworthy.len()
    ))
}

/// How many samples ended at each outcome, as `word count` pairs in the words' order.
pub(crate) fn samples_by_outcome(segments: &[SampleSegments]) -> String {
    let mut counts: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for sample in segments {
        *counts.entry(sample.outcome.as_str()).or_default() += 1;
    }
    counts
        .iter()
        .map(|(word, count)| format!("{word} {count}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// **What a calling command that has no segments says when its parameters file has them**
/// (`call-from-alignments`; spec §2): the file's segments are not used, and which command uses
/// them. `None` where the file holds none, or cannot be read here (the run has already bound it,
/// or refused it, by then).
///
/// The same parameters file gives other genotypes through `call-from-psps`, so a run that leaves
/// the segments out says so in its log (design principle 3).
pub(crate) fn line_of_a_command_without_segments(
    parameters: &Path,
    command: &str,
) -> Option<String> {
    let file = read_parameters_file(parameters).ok()?;
    (WhatTheFileSays::of(&file) == WhatTheFileSays::Estimated).then(|| {
        format!(
            "inbreeding segments: not used. {} has them, and {command} calls every sample at its \
             genome-wide coefficient; `pvc call-from-psps` calls with the segments",
            parameters.display()
        )
    })
}

/// What `call-from-psps` calls with, read from the files `estimate-parameters` wrote.
#[derive(Debug)]
pub(crate) struct SegmentsForCalling {
    /// Each sample's segments, in the run's sample order.
    pub segments: LocalInbreeding,
    /// How many segments they hold in all.
    pub segment_count: usize,
    /// The samples called with segments, in the run's order; every other sample is called at
    /// its genome-wide coefficient.
    pub samples_with_segments: Vec<String>,
    /// How many samples ended at each outcome.
    pub outcomes: String,
}

/// **Read the segments beside the parameters file for calling** (spec §4.3), where the file says
/// they were estimated; `None` where it says they were not, and the run then calls with each
/// sample's genome-wide coefficient.
///
/// # Errors
///
/// [`AutozygosityStepError::TheFileDoesNotSay`] for a parameters file with no `[autozygosity]`
/// section; [`AutozygosityStepError::SwitchedOffForAnotherCommand`] where the segments were
/// estimated and the run's environment sets [`STEP_VARIABLE`] to `off`; every refusal of [`read_segments_file`] — a segments file that is missing, or was
/// computed from another parameters file or other psps; and a parameters file or psp that cannot
/// be read.
pub(crate) fn segments_for_calling(
    parameters: &Path,
    psps: &[PathBuf],
    sample_names: &[String],
    contig_names: &[String],
) -> Result<Option<SegmentsForCalling>, AutozygosityStepError> {
    segments_for_calling_under(
        the_step_is_left_out()?,
        parameters,
        psps,
        sample_names,
        contig_names,
    )
}

/// [`segments_for_calling`], told whether the run's environment sets [`STEP_VARIABLE`] to `off`.
fn segments_for_calling_under(
    the_variable_says_off: bool,
    parameters: &Path,
    psps: &[PathBuf],
    sample_names: &[String],
    contig_names: &[String],
) -> Result<Option<SegmentsForCalling>, AutozygosityStepError> {
    let file = read_parameters_file(parameters)?;
    match WhatTheFileSays::of(&file) {
        // **A run that set the variable to `off` meant to call without segments**, which is
        // what it did on a calling command until 2026-12-24. Calling with them now, without a
        // word, would hand back other genotypes under the old label.
        WhatTheFileSays::Estimated if the_variable_says_off => {
            return Err(AutozygosityStepError::SwitchedOffForAnotherCommand {
                parameters: parameters.to_path_buf(),
            });
        }
        WhatTheFileSays::Estimated => {}
        WhatTheFileSays::NotEstimated => return Ok(None),
        WhatTheFileSays::Nothing => {
            return Err(AutozygosityStepError::TheFileDoesNotSay {
                parameters: parameters.to_path_buf(),
            });
        }
    }
    let rows = file
        .autozygosity
        .as_ref()
        .map(|section| section.by_sample.clone())
        .unwrap_or_default();
    let fingerprint = fingerprint_of(file, psps)?;
    let index: HashMap<String, u32> = contig_names
        .iter()
        .enumerate()
        .map(|(index, name)| (name.clone(), index as u32))
        .collect();
    let segments = read_segments_file(
        &segments_path_beside(parameters),
        fingerprint,
        sample_names,
        &index,
    )?;
    if let Some(listing) = untrustworthy_samples_listing(&rows, &segments) {
        tracing::warn!("{listing}");
    }
    Ok(Some(SegmentsForCalling {
        segment_count: segments.iter().map(SampleSegments::segment_count).sum(),
        samples_with_segments: segments
            .iter()
            .filter(|sample| sample.segment_count() > 0)
            .map(|sample| sample.sample.clone())
            .collect(),
        outcomes: samples_by_outcome(&segments),
        segments: LocalInbreeding::Segments(std::sync::Arc::new(segments)),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::tests::a_file_using_every_shape;

    fn a_row(sample: &str) -> AutozygosityRow {
        AutozygosityRow {
            sample: sample.to_owned(),
            autozygous_segment_bp: 812_345.0,
            non_autozygous_segment_bp: 54_321.0,
            autozygous_share: 0.875,
            false_heterozygote_rate: 0.000_125,
            cluster_share: 0.004_5,
            genotype_frequencies: "cohort_frequency".to_owned(),
            sites: 4_321,
            segments: 17,
            outcome: "segments".to_owned(),
            evidence_of_inbreeding: 1_234.5,
            decided_share: 0.937_5,
            expected_switches_per_mb: 0.5,
            likelihood_gain_per_site: 0.031_25,
            sites_per_mb: 812.5,
        }
    }

    /// **`PVC_AUTOZYGOSITY=off` leaves the step out, unset or empty runs it, and any other word
    /// is refused**, the words that chose a mode of `call-from-psps` until 2026-12-24 included: a
    /// script still setting one is told, where ignoring it would estimate when the script meant
    /// `use`.
    #[test]
    fn the_variable_takes_off_and_nothing_else() {
        assert_eq!(left_out_by(None).ok(), Some(false));
        assert_eq!(left_out_by(Some("")).ok(), Some(false));
        assert_eq!(left_out_by(Some("off")).ok(), Some(true));
        for removed in ["estimate", "use", "estimate-and-call", "on"] {
            let refused = left_out_by(Some(removed))
                .expect_err("not a value the variable takes")
                .to_string();
            assert!(
                refused.contains(&format!("PVC_AUTOZYGOSITY={removed}")) && refused.contains("off"),
                "{refused}"
            );
        }
    }

    /// **The file says one of three things about the segments**: estimated (a row a sample), not
    /// estimated (the section with no rows), or nothing (no section). The second survives the
    /// text, so `call-from-psps` reads what `estimate-parameters` wrote.
    #[test]
    fn a_parameters_file_says_whether_its_segments_were_estimated() {
        let silent = a_file_using_every_shape();
        assert_eq!(WhatTheFileSays::of(&silent), WhatTheFileSays::Nothing);

        let estimated = with_autozygosity(silent.clone(), vec![a_row("plant_a")]);
        assert_eq!(WhatTheFileSays::of(&estimated), WhatTheFileSays::Estimated);

        let left_out = without_segments_estimated(silent.clone());
        assert_eq!(
            WhatTheFileSays::of(&left_out),
            WhatTheFileSays::NotEstimated
        );
        let text = left_out.to_toml();
        assert!(text.contains("[autozygosity]"), "{text}");
        let read_back = ParametersFile::from_toml(&text).expect("the file reads");
        assert_eq!(
            WhatTheFileSays::of(&read_back),
            WhatTheFileSays::NotEstimated
        );
        // Saying so does not change the fingerprint: the section is the step's own.
        assert_eq!(
            parameters_digest_of(silent),
            parameters_digest_of(read_back)
        );
    }

    /// **A parameters file that does not say whether its segments were estimated is refused,
    /// naming both ways out** (design principle 3): a file written before the step moved into
    /// `estimate-parameters`, called without segments because none were found beside it, would
    /// be a silent fallback.
    #[test]
    fn a_parameters_file_that_does_not_say_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let parameters = dir.path().join("cohort.parameters.toml");
        std::fs::write(&parameters, a_file_using_every_shape().to_toml()).expect("written");
        let refused = segments_for_calling_under(false, &parameters, &[], &[], &[])
            .expect_err("the file does not say")
            .to_string();
        for part in [
            "cohort.parameters.toml",
            "[autozygosity]",
            "pvc estimate-parameters",
            "--no-inbreeding-segments",
        ] {
            assert!(
                refused.contains(part),
                "{part:?} is missing from: {refused}"
            );
        }

        // A file that says they were not estimated is called without them, and reads no psp.
        std::fs::write(
            &parameters,
            without_segments_estimated(a_file_using_every_shape()).to_toml(),
        )
        .expect("written");
        assert!(
            segments_for_calling_under(false, &parameters, &[], &[], &[])
                .expect("the file says there are none")
                .is_none()
        );

        // A file that says they were estimated, with no segments file beside it, is refused.
        std::fs::write(
            &parameters,
            with_autozygosity(a_file_using_every_shape(), vec![a_row("plant_a")]).to_toml(),
        )
        .expect("written");
        let missing = segments_for_calling_under(false, &parameters, &[], &[], &[])
            .expect_err("the segments file is not there")
            .to_string();
        for part in [
            "cohort.parameters.toml.autozygosity_segments.tsv",
            "pvc estimate-parameters",
            "--no-inbreeding-segments",
        ] {
            assert!(
                missing.contains(part),
                "{part:?} is missing from: {missing}"
            );
        }

        // The same file, in a run whose environment says `off`, the word that called without
        // segments until 2026-12-24: refused before the segments file is looked for, naming the
        // flag that replaces it.
        let switched_off = segments_for_calling_under(true, &parameters, &[], &[], &[])
            .expect_err("the variable no longer switches calling's segments off")
            .to_string();
        for part in [
            "PVC_AUTOZYGOSITY=off",
            "cohort.parameters.toml",
            "--no-inbreeding-segments",
        ] {
            assert!(
                switched_off.contains(part),
                "{part:?} is missing from: {switched_off}"
            );
        }
    }

    /// **A command that has no segments says so only for a file that has them**: a line naming
    /// the file and `call-from-psps` where `[autozygosity]` holds rows, and nothing where the
    /// segments were not estimated or the file does not say.
    #[test]
    fn a_command_without_segments_says_so_for_a_file_that_has_them() {
        let dir = tempfile::tempdir().expect("a directory");
        let parameters = dir.path().join("cohort.parameters.toml");
        let line = |file: ParametersFile| {
            std::fs::write(&parameters, file.to_toml()).expect("written");
            line_of_a_command_without_segments(&parameters, "call-from-alignments")
        };
        let said = line(with_autozygosity(
            a_file_using_every_shape(),
            vec![a_row("plant_a")],
        ))
        .expect("the file has segments");
        for part in [
            "inbreeding segments: not used",
            "cohort.parameters.toml",
            "call-from-alignments",
            "pvc call-from-psps",
        ] {
            assert!(said.contains(part), "{part:?} is missing from: {said}");
        }
        assert_eq!(
            line(without_segments_estimated(a_file_using_every_shape())),
            None
        );
        assert_eq!(line(a_file_using_every_shape()), None);
    }

    /// **A format-12 file, as an older build fits it, takes the section, reads back, and keeps
    /// its fingerprint.** Found on rick (2026-12-13): the step wrote `[autozygosity]` into a
    /// format-12 file without raising its version, and the next read refused the file.
    #[test]
    fn writing_the_section_into_a_format_twelve_file_raises_it_to_thirteen() {
        let mut older = a_file_using_every_shape();
        older.format_version = 12;
        let older_text = older.to_toml();
        let before = ParametersFile::from_toml(&older_text).expect("a format-12 file reads");
        let row = a_row("plant_a");
        let after = with_autozygosity(before.clone(), vec![row.clone()]);
        assert_eq!(after.format_version, FORMAT_THAT_ADDED_THE_AUTOZYGOSITY);
        let read_back = ParametersFile::from_toml(&after.to_toml()).expect("the new file reads");
        assert_eq!(read_back, after);
        assert_eq!(
            parameters_digest_of(before),
            parameters_digest_of(read_back)
        );

        let current = with_autozygosity(
            a_file_using_every_shape(),
            vec![row, a_row("another_plant")],
        );
        let names: Vec<&str> = current
            .autozygosity
            .as_ref()
            .expect("the section is there")
            .by_sample
            .iter()
            .map(|row| row.sample.as_str())
            .collect();
        assert_eq!(
            names,
            ["another_plant", "plant_a"],
            "rows go in sample-name order"
        );
        assert_eq!(
            current.format_version,
            crate::calling::parameters_file::FORMAT_VERSION
        );
    }

    /// **The segments' fingerprint keeps the rows the census fit wrote and drops the first
    /// pass's** (`read_stray_floor_in_census.md` §5.4): changing a deep row's floor changes it;
    /// changing a settled-sites row, or adding one, does not; and a file whose section holds only
    /// first-pass rows digests as one without the section.
    #[test]
    fn the_fingerprint_keeps_the_deep_rows_and_drops_the_first_passs() {
        use crate::calling::parameters_file::tests_support::{
            a_misplacement_section, an_estimate_parameters_row,
        };
        let without = a_file_using_every_shape();
        let mut only_first_pass = without.clone();
        only_first_pass.misplacement = Some(a_misplacement_section());
        assert_eq!(
            parameters_digest_of(without.clone()),
            parameters_digest_of(only_first_pass.clone())
        );

        let mut with_deep = only_first_pass.clone();
        with_deep
            .misplacement
            .as_mut()
            .expect("the section")
            .read_groups
            .push(an_estimate_parameters_row());
        let base = parameters_digest_of(with_deep.clone());
        assert_ne!(base, parameters_digest_of(without));

        let mut deep_floor_moved = with_deep.clone();
        deep_floor_moved
            .misplacement
            .as_mut()
            .expect("the section")
            .read_groups[2]
            .floor = Some(0.000_3);
        assert_ne!(base, parameters_digest_of(deep_floor_moved));

        let mut shallow_floor_moved = with_deep;
        let shallow = &mut shallow_floor_moved
            .misplacement
            .as_mut()
            .expect("the section")
            .read_groups[0];
        assert_eq!(shallow.fitted_by, "first_pass");
        shallow.floor = Some(0.01);
        assert_eq!(base, parameters_digest_of(shallow_floor_moved));
    }

    /// **The psps' digest is the same whatever order they are named in.** Segments are looked
    /// up by sample name, so the same psps listed in another order are the same psp set; hashed
    /// in the order typed, a calling run that listed them differently from `estimate-parameters`
    /// was refused as "computed from a psp set other than this run's".
    #[test]
    fn the_psp_set_digest_does_not_depend_on_the_order_of_the_psps() {
        use crate::psp::writer::PspWriter;
        use crate::psp::writer::tests_support::{a_header, a_record};
        let dir = tempfile::tempdir().expect("a directory");
        let psp_of = |sample: &str, start: u64| {
            let path = dir.path().join(format!("{sample}.psp"));
            let mut header = a_header(1_000_000);
            header.sample = sample.to_owned();
            let mut writer = PspWriter::create(&path, header).expect("a header");
            writer.push(&a_record(0, start, 1)).expect("a record");
            let _ = writer.finish(b"a summary").expect("it finishes");
            path
        };
        let (one, other) = (psp_of("plant_b", 500), psp_of("plant_a", 900));
        let in_order = psp_set_digest_of(&[one.clone(), other.clone()]).expect("both open");
        let reversed = psp_set_digest_of(&[other.clone(), one]).expect("both open");
        assert_eq!(in_order, reversed);
        assert_ne!(
            in_order,
            psp_set_digest_of(&[other]).expect("it opens"),
            "a psp fewer is another set"
        );
    }

    /// **A psp written again under the same sample name is another set** (spec §5: the
    /// `psp-set-digest` takes each psp's sample name **and footer**). Two files for the sample
    /// `plant_a`, one holding one record and one holding two: their footers differ (the index and
    /// the trailer lie elsewhere), and so do the fingerprints. A fingerprint of the names alone
    /// would call with segments estimated from reads the file no longer holds.
    #[test]
    fn the_psp_set_digest_tells_a_psp_from_one_written_again_under_the_same_name() {
        use crate::psp::writer::PspWriter;
        use crate::psp::writer::tests_support::{a_header, a_record};
        let dir = tempfile::tempdir().expect("a directory");
        let psp_of = |file: &str, records: u64| {
            let path = dir.path().join(file);
            let mut header = a_header(1_000_000);
            header.sample = "plant_a".to_owned();
            let mut writer = PspWriter::create(&path, header).expect("a header");
            for record in 0..records {
                writer
                    .push(&a_record(0, 500 + 100 * record, 1))
                    .expect("a record");
            }
            let _ = writer.finish(b"a summary").expect("it finishes");
            path
        };
        let (first, again) = (psp_of("first.psp", 1), psp_of("again.psp", 2));
        assert_ne!(
            psp_set_digest_of(&[first]).expect("it opens"),
            psp_set_digest_of(&[again]).expect("it opens"),
        );
    }

    /// **The listing names the samples whose segments could not be trusted and no other**, each
    /// with the two numbers of its own row that ruled it out; with no such sample there is no
    /// listing. (Added by the review of the tests of 2026-12-25: the listing had no test, and
    /// one that named every other sample instead passed.)
    #[test]
    fn the_listing_names_the_untrustworthy_samples_and_no_other() {
        use crate::calling::local_inbreeding::segments::{DECLARED, NOT_INBRED, UNTRUSTWORTHY};
        let mut restless = a_row("restless");
        restless.expected_switches_per_mb = 7.25;
        restless.decided_share = 0.5;
        let rows = vec![a_row("steady"), restless, a_row("outbred")];
        let mut steady = SampleSegments::without_segments("steady", "segments");
        steady.by_contig.insert(0, vec![(1, 0.9)]);
        let segments = vec![
            steady,
            SampleSegments::without_segments("restless", UNTRUSTWORTHY),
            SampleSegments::without_segments("outbred", NOT_INBRED),
            SampleSegments::without_segments("told", DECLARED),
        ];
        let listing = untrustworthy_samples_listing(&rows, &segments).expect("one such sample");
        assert_eq!(
            listing,
            "autozygosity: the inbreeding along the genome of 1 sample(s) could not be \
             trusted; they are called at their genome-wide coefficient:\n  restless: 7.2 \
             switches a megabase (at most 5), 0.50 of sites decided (at least 0.75)"
        );
        let trusted: Vec<SampleSegments> = segments
            .into_iter()
            .filter(|sample| !sample.is_untrustworthy())
            .collect();
        assert_eq!(untrustworthy_samples_listing(&rows, &trusted), None);
    }
}
