//! **The autozygosity step around `call-from-psps`** (`doc/devel/ng/spec/local_autozygosity.md`
//! §2): on by default wherever the run has `--parameters` at ploidy 2 (owner, 2026-12-13).
//!
//! | `--inbreeding-segments` | what the command does |
//! |---|---|
//! | not given | `estimate-and-call` where the run has `--parameters` at ploidy 2; elsewhere as `off` |
//! | `off` | calls with each sample's genome-wide coefficient |
//! | `estimate` | the first pass over the psps, the fit, the segments file beside `--parameters`, and the `[autozygosity]` section written into `--parameters`; no calls |
//! | `use` | calls with the segments file beside `--parameters`, refusing a missing or mismatched one |
//! | `estimate-and-call` | both, in one command |
//!
//! The environment variable `PVC_AUTOZYGOSITY` takes the same four words and is read where the
//! option is not given: the option's older spelling, kept for the measurement scripts. A run
//! given both, saying different things, is refused ([`mode_asked_for`]).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;

use crate::calling::local_inbreeding::LocalInbreeding;
use crate::calling::local_inbreeding::emission_file::{
    EmissionFileError, EmissionFileStats, LARGEST_PHRED, SiteHeader, SiteRow, likelihoods_of,
    read_samples,
};
use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;
use crate::calling::local_inbreeding::model::{
    ChromosomeSites, Clusters, DecisionMeasures, FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES,
    GenotypeFrequencySource, LEAST_DECIDED_SHARE, MOST_SWITCHES_PER_MB, SampleInbreeding,
    evidence_of_inbreeding, fit_not_inbred, fit_sample, frequency_without_sample, judge_sample,
    segment_model_parameters,
};
use crate::calling::local_inbreeding::segments::{
    DECLARED, SampleSegments, SegmentsFileError, SegmentsFingerprint, read_segments_file,
    segments_file_text, segments_path_beside,
};
use crate::calling::parameters_file::{
    Autozygosity, AutozygosityRow, FORMAT_THAT_ADDED_THE_AUTOZYGOSITY, ParametersFile, Warrant,
};
use crate::psp::{PspReadError, PspReader};
use crate::types::GenomeRegion;

/// The option that chooses the step's mode, or turns it off.
pub(super) const MODE_OPTION: &str = "--inbreeding-segments";

/// The environment variable that says what [`MODE_OPTION`] says, read where the option is not
/// given.
pub(super) const MODE_VARIABLE: &str = "PVC_AUTOZYGOSITY";

/// **What `--inbreeding-segments` takes**: what this run does about the inbreeding segments, the
/// stretches of a sample's genome where its two chromosome copies are identical because both
/// come from one recent ancestor.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum InbreedingSegments {
    /// Find the segments and store them beside the parameters file; write no calls
    Estimate,
    /// Call with the segments an earlier `estimate` run stored beside the parameters file
    Use,
    /// Find the segments, then call with them, in one run
    EstimateAndCall,
    /// Call without segments: each sample's genome-wide inbreeding coefficient everywhere
    Off,
}

impl InbreedingSegments {
    /// The word typed for this value, which is also the word `PVC_AUTOZYGOSITY` takes.
    fn word(self) -> &'static str {
        match self {
            Self::Estimate => "estimate",
            Self::Use => "use",
            Self::EstimateAndCall => "estimate-and-call",
            Self::Off => "off",
        }
    }

    fn choice(self) -> ModeChoice {
        match self {
            Self::Estimate => ModeChoice::Asked(AutozygosityMode::Estimate),
            Self::Use => ModeChoice::Asked(AutozygosityMode::Use),
            Self::EstimateAndCall => ModeChoice::Asked(AutozygosityMode::EstimateAndCall),
            Self::Off => ModeChoice::Off,
        }
    }
}

/// **How much memory the fit's batch of samples' likelihoods may take**, in bytes, which sets how
/// many samples one read of the emission file serves (spec §4.1): at 3 bytes a site a sample,
/// 2 GB holds 600 samples' likelihoods at a million sites.
const FIT_BATCH_BYTES: usize = 2_000_000_000;

/// What a run that names a mode does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum AutozygosityMode {
    Estimate,
    Use,
    EstimateAndCall,
}

impl AutozygosityMode {
    pub(super) fn estimates(self) -> bool {
        matches!(self, Self::Estimate | Self::EstimateAndCall)
    }

    pub(super) fn calls(self) -> bool {
        matches!(self, Self::Use | Self::EstimateAndCall)
    }
}

/// Errors of the step.
#[derive(Debug, thiserror::Error)]
pub enum AutozygosityStepError {
    #[error(
        "{MODE_VARIABLE}={value} is not a mode: use estimate, use, estimate-and-call or off, or unset it"
    )]
    UnknownMode { value: String },
    #[error(
        "{MODE_OPTION} {asked} and the environment's {MODE_VARIABLE}={value} ask for different \
         things: unset {MODE_VARIABLE}, which the option replaces"
    )]
    OptionAndVariableDisagree { asked: &'static str, value: String },
    #[error(
        "{MODE_OPTION} estimate, use and estimate-and-call need --parameters: the segments file \
         is written beside the parameters file and fingerprints it"
    )]
    NeedsParametersFile,
    #[error("the autozygosity step runs at ploidy 2 only; this run's ploidy is {ploidy}")]
    NotDiploid { ploidy: u8 },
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
    #[error("opening the psp {path} to fingerprint it: {source}")]
    Psp {
        path: PathBuf,
        #[source]
        source: PspReadError,
    },
    #[error(
        "another call-from-psps is estimating inbreeding segments with the parameters file \
         {parameters}: runs that share a parameters file would write over each other's emission, \
         segments and parameters files, and one could call with another's segments. Estimate once \
         over every region ({MODE_OPTION} estimate), then call each part with \
         {MODE_OPTION} use; or give {MODE_OPTION} off"
    )]
    AnotherRunEstimates { parameters: PathBuf },
    #[error(
        "{action} {path}: {source}. A run that estimates inbreeding segments, which is the \
         default with --parameters at ploidy 2, writes its lock, its segments and the parameters \
         file itself beside the parameters file. Copy the parameters file to a directory this \
         run can write to and lock; or give {MODE_OPTION} off to call with each sample's \
         genome-wide coefficient and write nothing there"
    )]
    Lock {
        action: &'static str,
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
}

/// **Held by a run that estimates segments, so that only one does at a time for one parameters
/// file.** Such a run writes the emission file, the segments file and the parameters file beside
/// `--parameters` under fixed names and reads them back; two at once — jobs split by chromosome
/// and started together — write over each other's, and the fingerprint cannot tell one job's
/// segments from another's (review `windowed_inbreeding_2026-12-20.md`). The second run is
/// refused rather than left to call with the first's segments.
///
/// An advisory lock on a file beside the parameters file, released when the run ends, however it
/// ends; the empty file itself stays.
pub(super) struct EstimatingLock {
    _file: std::fs::File,
}

/// Where the lock is taken: beside the parameters file, named after it.
fn lock_path_beside(parameters: &Path) -> PathBuf {
    let mut name = parameters
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_default();
    name.push(".autozygosity.lock");
    parameters.with_file_name(name)
}

/// **Take the estimating lock for `parameters`**, refusing when another run holds it.
///
/// # Errors
///
/// [`AutozygosityStepError::AnotherRunEstimates`] when another run holds it;
/// [`AutozygosityStepError::Lock`] when the lock file cannot be created or locked.
pub(super) fn lock_for_estimating(
    parameters: &Path,
) -> Result<EstimatingLock, AutozygosityStepError> {
    let path = lock_path_beside(parameters);
    let file = std::fs::OpenOptions::new()
        .create(true)
        .write(true)
        .truncate(false)
        .open(&path)
        .map_err(|source| AutozygosityStepError::Lock {
            action: "creating the lock",
            path: path.clone(),
            source,
        })?;
    match file.try_lock() {
        Ok(()) => Ok(EstimatingLock { _file: file }),
        Err(std::fs::TryLockError::WouldBlock) => Err(AutozygosityStepError::AnotherRunEstimates {
            parameters: parameters.to_path_buf(),
        }),
        Err(std::fs::TryLockError::Error(source)) => Err(AutozygosityStepError::Lock {
            action: "locking",
            path,
            source,
        }),
    }
}

/// **What the run was asked to do about the segments**: a mode asked for by name, `off`, or
/// nothing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ModeChoice {
    /// A mode named by the option or the variable. It refuses a run it cannot serve: no
    /// parameters file, or a ploidy other than 2.
    Asked(AutozygosityMode),
    /// `off`: the command as it was before the step existed.
    Off,
    /// **Neither given: estimate and call, wherever the run can** — a parameters file given
    /// and ploidy 2. Anywhere else the run calls with the genome-wide coefficients, as it did
    /// before the step existed (owner, 2026-12-13: on by default).
    Default,
}

/// **What the run was asked for**: by `--inbreeding-segments` where it was given, and by
/// `PVC_AUTOZYGOSITY` where it was not.
///
/// # Errors
///
/// A value of the variable that is not one of the option's four words; and both given, asking
/// for different things.
pub(super) fn mode_asked_for(
    option: Option<InbreedingSegments>,
) -> Result<ModeChoice, AutozygosityStepError> {
    mode_of(option, std::env::var(MODE_VARIABLE).ok().as_deref())
}

/// [`mode_asked_for`], with the variable's value handed in. An empty value is an unset variable.
fn mode_of(
    option: Option<InbreedingSegments>,
    variable: Option<&str>,
) -> Result<ModeChoice, AutozygosityStepError> {
    let from_the_variable = match variable {
        None | Some("") => None,
        Some(value) => Some(
            <InbreedingSegments as clap::ValueEnum>::value_variants()
                .iter()
                .copied()
                .find(|known| known.word() == value)
                .ok_or_else(|| AutozygosityStepError::UnknownMode {
                    value: value.to_owned(),
                })?,
        ),
    };
    match (option, from_the_variable) {
        (Some(asked), Some(other)) if asked != other => {
            Err(AutozygosityStepError::OptionAndVariableDisagree {
                asked: asked.word(),
                value: other.word().to_owned(),
            })
        }
        (Some(asked), _) | (None, Some(asked)) => Ok(asked.choice()),
        (None, None) => Ok(ModeChoice::Default),
    }
}

/// **The ploidy a parameters file was fitted at**, which is the run's.
///
/// # Errors
///
/// When the file cannot be read.
pub(super) fn ploidy_of(parameters: &Path) -> Result<u8, AutozygosityStepError> {
    Ok(read_parameters_file(parameters)?.ploidy)
}

/// **The variable that forces one outcome on every sample, for measurement only**: `segments` or
/// `not_inbred`; unset, each sample's own fit decides (spec §3.6).
const FORCED_PRIOR_VARIABLE: &str = "PVC_AUTOZYGOSITY_PRIOR";

fn forced_outcome_from_environment() -> Result<Option<SampleInbreeding>, AutozygosityStepError> {
    match std::env::var(FORCED_PRIOR_VARIABLE).ok().as_deref() {
        None | Some("") => Ok(None),
        Some("segments") => Ok(Some(SampleInbreeding::Segments)),
        Some("not_inbred") => Ok(Some(SampleInbreeding::NotInbred)),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: format!("{other} (in {FORCED_PRIOR_VARIABLE})"),
        }),
    }
}

/// **The variable that leaves the heterozygous-cluster state out, for measurement only**: `off`;
/// unset, the model holds it (spec §3.3).
const CLUSTERS_VARIABLE: &str = "PVC_AUTOZYGOSITY_CLUSTERS";

fn clusters_from_environment() -> Result<Clusters, AutozygosityStepError> {
    match std::env::var(CLUSTERS_VARIABLE).ok().as_deref() {
        None | Some("") | Some("on") => Ok(Clusters::Modelled),
        Some("off") => Ok(Clusters::Absent),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: format!("{other} (in {CLUSTERS_VARIABLE})"),
        }),
    }
}

/// Where the first pass writes its emissions: beside the parameters file, removed after the fit.
pub(super) fn emission_path_beside(parameters: &Path) -> PathBuf {
    let mut name = parameters
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_default();
    name.push(".autozygosity_emissions.bin");
    parameters.with_file_name(name)
}

pub(super) fn read_parameters_file(path: &Path) -> Result<ParametersFile, AutozygosityStepError> {
    let text = std::fs::read_to_string(path).map_err(|source| AutozygosityStepError::Io {
        action: "reading",
        path: path.to_path_buf(),
        source,
    })?;
    ParametersFile::from_toml(&text).map_err(|error| AutozygosityStepError::ParametersFile {
        path: path.to_path_buf(),
        message: error.to_string(),
    })
}

/// **The parameters file's fingerprint: its text as this build writes it, without
/// `[autozygosity]`, without the `[misplacement]` rows the first pass wrote, and at this build's
/// format version.** The version is left out because writing the section raises a format-12 file
/// to 13 ([`with_autozygosity`]), which must not make the segments fitted from that file look
/// stale.
///
/// **The rows `estimate-parameters` wrote stay in** (`read_stray_floor_in_census.md` §5.4): the
/// first pass scores the deep samples with them, so they shape the segments, and a new fit of
/// them makes segments fitted under the old ones stale. The first pass's own rows are fitted in
/// the same pass and written before the fingerprint is taken, so they are left out; a file
/// holding none of the first kind digests as one without the section.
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
/// **The rows go in sample-name order, not the run's**, so the file a run leaves does not depend on
/// the order its psps were named in: the VCF header records the file's md5. Rows are looked up by
/// name.
fn with_autozygosity(mut file: ParametersFile, mut rows: Vec<AutozygosityRow>) -> ParametersFile {
    rows.sort_by(|one, other| one.sample.cmp(&other.sample));
    file.autozygosity = Some(Autozygosity { by_sample: rows });
    file.format_version = file.format_version.max(FORMAT_THAT_ADDED_THE_AUTOZYGOSITY);
    file
}

/// **The fingerprints of this run's parameters file and psps** (spec §4.3): the parameters
/// file's text as this build writes it, without `[autozygosity]`; and each psp's sample name and
/// footer, whatever order the run names the psps in.
///
/// # Errors
///
/// When the parameters file or a psp cannot be read.
pub(super) fn fingerprint_of(
    parameters: &Path,
    psps: &[PathBuf],
) -> Result<SegmentsFingerprint, AutozygosityStepError> {
    Ok(SegmentsFingerprint {
        parameters: parameters_digest_of(read_parameters_file(parameters)?),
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
fn psp_set_digest_of(psps: &[PathBuf]) -> Result<u64, AutozygosityStepError> {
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

/// What the fit did, for the log and the report.
#[derive(Debug)]
pub(super) struct FitSummary {
    /// How many samples ended at each outcome, as `word count` pairs.
    pub outcomes: String,
    /// The log lines naming the samples whose segments cannot be trusted, where there are any.
    pub untrustworthy: Option<String>,
    pub emission: EmissionFileStats,
    pub segments_path: PathBuf,
    pub segments_bytes: u64,
    pub segments: u64,
    pub batches: usize,
    pub fit_seconds: f64,
}

/// **Fit every sample from the emission file, write the segments file beside the parameters
/// file, and write the fitted values into the parameters file's `[autozygosity]` section.**
///
/// # Errors
///
/// When the emission file, the parameters file or the segments file cannot be read or written.
pub(super) fn fit_and_write(
    emission_path: &Path,
    emission: EmissionFileStats,
    sample_names: &[String],
    contig_names: &[String],
    parameters: &Path,
    fingerprint: SegmentsFingerprint,
) -> Result<FitSummary, AutozygosityStepError> {
    let started = Instant::now();
    let samples = sample_names.len();
    let source = if samples >= FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES {
        GenotypeFrequencySource::CohortFrequency
    } else {
        GenotypeFrequencySource::OwnGenotypeFrequencies
    };
    let sites = emission.sites.max(1) as usize;
    let batch = (FIT_BATCH_BYTES / (sites * 3)).clamp(1, samples.max(1));
    let mut segments: Vec<SampleSegments> = Vec::with_capacity(samples);
    let mut rows: Vec<AutozygosityRow> = Vec::with_capacity(samples);
    let mut batches = 0;
    let forced_outcome = forced_outcome_from_environment()?;
    // **A sample whose coefficient the user declared is not evaluated**: it keeps the declared
    // value (`estimate-parameters --inbreeding`; `supplied` in the parameters file).
    let declared: Vec<bool> = {
        let file = read_parameters_file(parameters)?;
        sample_names
            .iter()
            .map(|name| {
                file.inbreeding.by_sample.iter().any(|row| {
                    &row.sample == name && row.inbreeding_coefficient.warrant == Warrant::Supplied
                })
            })
            .collect()
    };
    let clusters = clusters_from_environment()?;
    for first in (0..samples).step_by(batch) {
        batches += 1;
        let indices: Vec<usize> = (first..(first + batch).min(samples)).collect();
        let read = read_samples(emission_path, samples, &indices)?;
        let (headers, likelihoods) = (&read.headers, &read.likelihoods);
        let fitted: Vec<(SampleSegments, AutozygosityRow)> = indices
            .par_iter()
            .zip(likelihoods.par_iter())
            .map(|(&sample, phred)| {
                let mut chromosomes: Vec<ChromosomeSites> = Vec::new();
                for (header, &bytes) in headers.iter().zip(phred) {
                    // A site where this sample's reads say nothing adds nothing.
                    if bytes == [0, 0, 0] {
                        continue;
                    }
                    if chromosomes
                        .last()
                        .is_none_or(|last| last.contig != header.contig)
                    {
                        chromosomes.push(ChromosomeSites {
                            contig: header.contig,
                            ..ChromosomeSites::default()
                        });
                    }
                    let chromosome = chromosomes.last_mut().expect("pushed above");
                    if chromosome
                        .positions
                        .last()
                        .is_some_and(|&last| last >= header.position)
                    {
                        continue;
                    }
                    let likelihoods = likelihoods_of(bytes);
                    chromosome.positions.push(header.position);
                    chromosome.frequencies.push(frequency_without_sample(
                        f64::from(header.alternative_frequency),
                        f64::from(header.samples_scored),
                        likelihoods,
                    ));
                    chromosome.likelihoods.push(likelihoods);
                }
                let result = fit_sample(&chromosomes, source, clusters);
                let not_inbred = fit_not_inbred(&chromosomes, source);
                let site_count: usize = chromosomes.iter().map(ChromosomeSites::len).sum();
                let gain_per_site = (result.log_likelihood_over_all_sites
                    - not_inbred.log_likelihood)
                    / site_count.max(1) as f64;
                let evidence = evidence_of_inbreeding(
                    result.log_likelihood_over_all_sites,
                    segment_model_parameters(clusters, source),
                    &not_inbred,
                    site_count,
                );
                let name = &sample_names[sample];
                let outcome = forced_outcome.unwrap_or_else(|| {
                    judge_sample(&DecisionMeasures {
                        evidence_of_inbreeding: evidence,
                        sites: site_count,
                        expected_switches_per_mb: result.expected_switches_per_mb,
                        decided_share: result.decided_share,
                        source,
                    })
                });
                let sample_segments = if declared[sample] {
                    SampleSegments::without_segments(name, DECLARED)
                } else if outcome == SampleInbreeding::Segments {
                    SampleSegments::from_fit(name, &chromosomes, &result)
                } else {
                    SampleSegments::without_segments(name, outcome.word())
                };
                let row = AutozygosityRow {
                    sample: name.clone(),
                    autozygous_segment_bp: result.fit.autozygous_segment_bp,
                    non_autozygous_segment_bp: result.fit.non_autozygous_segment_bp,
                    autozygous_share: result.realised_autozygous_share,
                    false_heterozygote_rate: result.fit.false_heterozygote_rate,
                    cluster_share: result.realised_cluster_share,
                    genotype_frequencies: match source {
                        GenotypeFrequencySource::CohortFrequency => "cohort_frequency",
                        GenotypeFrequencySource::OwnGenotypeFrequencies => {
                            "own_genotype_frequencies"
                        }
                    }
                    .to_owned(),
                    sites: chromosomes.iter().map(|c| c.len() as u64).sum(),
                    segments: sample_segments.segment_count() as u64,
                    outcome: sample_segments.outcome.clone(),
                    evidence_of_inbreeding: evidence,
                    decided_share: result.decided_share,
                    expected_switches_per_mb: result.expected_switches_per_mb,
                    likelihood_gain_per_site: gain_per_site,
                    sites_per_mb: result.sites_per_mb,
                };
                (sample_segments, row)
            })
            .collect();
        for (sample_segments, row) in fitted {
            segments.push(sample_segments);
            rows.push(row);
        }
    }

    let segments_path = segments_path_beside(parameters);
    let text = segments_file_text(fingerprint, &segments, contig_names);
    write_replacing(&segments_path, text.as_bytes())?;

    let total_segments = rows.iter().map(|row| row.segments).sum();
    let file = with_autozygosity(read_parameters_file(parameters)?, rows);
    write_replacing(parameters, file.to_toml().as_bytes())?;
    let mut counts: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for sample in &segments {
        *counts.entry(sample.outcome.as_str()).or_default() += 1;
    }
    let outcomes = counts
        .iter()
        .map(|(word, count)| format!("{word} {count}"))
        .collect::<Vec<_>>()
        .join(", ");
    let untrustworthy = untrustworthy_samples_listing(parameters, &segments)?;

    Ok(FitSummary {
        emission,
        segments_path,
        segments_bytes: text.len() as u64,
        segments: total_segments,
        outcomes,
        untrustworthy,
        batches,
        fit_seconds: started.elapsed().as_secs_f64(),
    })
}

/// Write `bytes` to `path` through a temporary file beside it, so a reader never sees half a file.
pub(super) fn write_replacing(path: &Path, bytes: &[u8]) -> Result<(), AutozygosityStepError> {
    let mut temporary = path.as_os_str().to_os_string();
    temporary.push(".partial");
    let temporary = PathBuf::from(temporary);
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
/// with the numbers that ruled each out; `None` where there is none. Such a sample is called at
/// its genome-wide coefficient, as a sample found not inbred is.
///
/// # Errors
///
/// A parameters file that cannot be read.
pub(super) fn untrustworthy_samples_listing(
    parameters: &Path,
    segments: &[SampleSegments],
) -> Result<Option<String>, AutozygosityStepError> {
    let untrustworthy: Vec<&str> = segments
        .iter()
        .filter(|sample| sample.is_untrustworthy())
        .map(|sample| sample.sample.as_str())
        .collect();
    if untrustworthy.is_empty() {
        return Ok(None);
    }
    let file = read_parameters_file(parameters)?;
    let rows = file
        .autozygosity
        .map(|section| section.by_sample)
        .unwrap_or_default();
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
    Ok(Some(format!(
        "autozygosity: the inbreeding along the genome of {} sample(s) could not be trusted; \
         they are called at their genome-wide coefficient:\n{listing}",
        untrustworthy.len()
    )))
}

/// **Read the segments beside the parameters file for calling**, refusing a missing or
/// mismatched file (spec §4.3). Returns them with their total count of segments.
///
/// # Errors
///
/// Every refusal of [`read_segments_file`], and a parameters file or psp that cannot be read.
pub(super) fn read_segments_for_calling(
    parameters: &Path,
    psps: &[PathBuf],
    sample_names: &[String],
    contig_names: &[String],
) -> Result<(LocalInbreeding, usize), AutozygosityStepError> {
    let fingerprint = fingerprint_of(parameters, psps)?;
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
    if let Some(listing) = untrustworthy_samples_listing(parameters, &segments)? {
        tracing::warn!("{listing}");
    }
    let total = segments.iter().map(SampleSegments::segment_count).sum();
    Ok((
        LocalInbreeding::Segments(std::sync::Arc::new(segments)),
        total,
    ))
}

/// **The emission file's row for one site of the first pass**: each sample's likelihoods on the
/// Phred scale relative to its most likely genotype, and the cohort's frequency at `F = 0`. A
/// sample candidate selection ruled out at the locus says nothing (`[0, 0, 0]`).
#[must_use]
pub(super) fn site_row_of(region: GenomeRegion, site: &TwoAlleleSiteLikelihoods) -> SiteRow {
    let likelihood_phred = site
        .log_likelihoods
        .iter()
        .map(|row| match row {
            Some(log_likelihoods) => {
                let best = log_likelihoods
                    .iter()
                    .copied()
                    .fold(f64::NEG_INFINITY, f64::max);
                let mut out = [0u8; 3];
                for (slot, &log_likelihood) in out.iter_mut().zip(log_likelihoods.iter()) {
                    let phred = -10.0 * (log_likelihood - best) / std::f64::consts::LN_10;
                    *slot = phred.round().clamp(0.0, LARGEST_PHRED) as u8;
                }
                out
            }
            None => [0, 0, 0],
        })
        .collect();
    SiteRow {
        header: SiteHeader {
            contig: region.contig.get(),
            position: region.start.get(),
            alternative_frequency: (site.alternative_copies / site.copies_scored) as f32,
            samples_scored: (site.copies_scored / 2.0) as f32,
        },
        likelihood_phred,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::tests::a_file_using_every_shape;
    use crate::types::{ContigId, Position};

    /// **The option says what the run does about the segments, and the variable says it where
    /// the option is not given.** Neither given is the default; an empty variable is an unset
    /// one.
    #[test]
    fn the_option_chooses_the_mode_and_the_variable_does_where_it_is_not_given() {
        use AutozygosityMode::{Estimate, EstimateAndCall, Use};
        for (option, word, choice) in [
            (
                InbreedingSegments::Estimate,
                "estimate",
                ModeChoice::Asked(Estimate),
            ),
            (InbreedingSegments::Use, "use", ModeChoice::Asked(Use)),
            (
                InbreedingSegments::EstimateAndCall,
                "estimate-and-call",
                ModeChoice::Asked(EstimateAndCall),
            ),
            (InbreedingSegments::Off, "off", ModeChoice::Off),
        ] {
            assert_eq!(mode_of(Some(option), None).ok(), Some(choice), "{word}");
            assert_eq!(mode_of(None, Some(word)).ok(), Some(choice), "{word}");
            assert_eq!(
                mode_of(Some(option), Some(word)).ok(),
                Some(choice),
                "{word}"
            );
            assert_eq!(mode_of(Some(option), Some("")).ok(), Some(choice), "{word}");
            // The word typed is the one clap shows and parses.
            assert_eq!(
                <InbreedingSegments as clap::ValueEnum>::from_str(word, false),
                Ok(option)
            );
        }
        assert_eq!(mode_of(None, None).ok(), Some(ModeChoice::Default));
        assert_eq!(mode_of(None, Some("")).ok(), Some(ModeChoice::Default));
    }

    /// **The option and the variable asking for different things is refused, naming both**: a
    /// job script that exports `PVC_AUTOZYGOSITY=off` would otherwise decide what a command
    /// typed with `--inbreeding-segments use` does, or the reverse, and the calls would not be
    /// the ones asked for.
    #[test]
    fn the_option_and_the_variable_asking_for_different_things_is_refused() {
        let refused = mode_of(Some(InbreedingSegments::Use), Some("off"))
            .expect_err("two different answers")
            .to_string();
        for part in [
            "--inbreeding-segments use",
            "PVC_AUTOZYGOSITY=off",
            "unset PVC_AUTOZYGOSITY",
        ] {
            assert!(
                refused.contains(part),
                "{part:?} is missing from: {refused}"
            );
        }
        // A word the variable does not take is refused whatever the option says.
        for option in [None, Some(InbreedingSegments::Off)] {
            assert!(matches!(
                mode_of(option, Some("on")),
                Err(AutozygosityStepError::UnknownMode { .. })
            ));
        }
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
        let row = AutozygosityRow {
            sample: "plant_a".to_owned(),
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
        };
        let after = with_autozygosity(before.clone(), vec![row.clone()]);
        assert_eq!(after.format_version, FORMAT_THAT_ADDED_THE_AUTOZYGOSITY);
        let read_back = ParametersFile::from_toml(&after.to_toml()).expect("the new file reads");
        assert_eq!(read_back, after);
        assert_eq!(
            parameters_digest_of(before),
            parameters_digest_of(read_back)
        );

        let mut second = row.clone();
        second.sample = "another_plant".to_owned();
        let current = with_autozygosity(a_file_using_every_shape(), vec![row, second]);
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

    /// **The segments' fingerprint keeps the rows `estimate-parameters` wrote and drops the first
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

    /// **A site's row: Phred against each sample's best genotype, the frequency the loop
    /// settled on, and nothing for a sample selection ruled out.**
    #[test]
    fn a_first_pass_site_becomes_its_emission_row() {
        let ln_10 = std::f64::consts::LN_10;
        let site = TwoAlleleSiteLikelihoods {
            alternative_copies: 1.5,
            copies_scored: 6.0,
            log_likelihoods: vec![
                Some([-1.0, -1.0 - 2.0 * ln_10, -1.0 - 40.0 * ln_10]),
                None,
                Some([-5.0 - 0.3 * ln_10, -5.0, -5.0 - 0.04 * ln_10]),
            ],
            class_reads: Vec::new(),
        };
        let region = GenomeRegion {
            contig: ContigId(2),
            start: Position(1_234),
            end: Position(1_234),
        };
        let row = site_row_of(region, &site);
        assert_eq!(row.header.contig, 2);
        assert_eq!(row.header.position, 1_234);
        assert!((row.header.alternative_frequency - 0.25).abs() < 1e-6);
        assert!((row.header.samples_scored - 3.0).abs() < 1e-6);
        assert_eq!(
            row.likelihood_phred,
            vec![[0, 20, 255], [0, 0, 0], [3, 0, 0]]
        );
    }

    /// **A second run estimating with one parameters file is refused while the first holds
    /// it**, and runs again once the first has ended: jobs split by chromosome and started
    /// together would otherwise write over each other's segments and call with them.
    #[test]
    fn a_second_run_estimating_with_one_parameters_file_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let parameters = dir.path().join("cohort.parameters.toml");
        let first = lock_for_estimating(&parameters).expect("the first run takes the lock");
        assert!(matches!(
            lock_for_estimating(&parameters),
            Err(AutozygosityStepError::AnotherRunEstimates { .. })
        ));
        let other = dir.path().join("other.parameters.toml");
        let _unrelated = lock_for_estimating(&other).expect("another parameters file is free");
        drop(first);
        lock_for_estimating(&parameters).expect("free again once the first run ended");
    }

    /// **A lock that cannot be taken says why the run wanted one and what to do.** The default
    /// run writes beside `--parameters`; with the file in a directory the run cannot write to,
    /// the bare "creating the lock: permission denied" named neither.
    #[test]
    fn a_lock_that_cannot_be_created_says_what_to_do() {
        let dir = tempfile::tempdir().expect("a directory");
        let parameters = dir.path().join("no_such_directory/cohort.parameters.toml");
        let message = match lock_for_estimating(&parameters) {
            Ok(_) => panic!("there is no directory to create the lock in"),
            Err(error) => error.to_string(),
        };
        for part in [
            "beside the parameters file",
            "--inbreeding-segments off",
            "cohort.parameters.toml.autozygosity.lock",
        ] {
            assert!(
                message.contains(part),
                "{part:?} is missing from: {message}"
            );
        }
    }

    /// **The psps' digest is the same whatever order the run names them in.** Segments are looked
    /// up by sample name, so the same psps listed in another order are the same psp set; hashed
    /// in the run's order, a `use` run that listed them differently from the `estimate` run was
    /// refused as "computed from a psp set other than this run's".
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
}
