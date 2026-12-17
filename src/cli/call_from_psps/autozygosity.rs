//! **The autozygosity step around `call-from-psps`** (`doc/devel/ng/spec/local_autozygosity.md`
//! §2): built, not adopted, and run only when `PVC_AUTOZYGOSITY` is set.
//!
//! | `PVC_AUTOZYGOSITY` | what the command does |
//! |---|---|
//! | unset | calls as before, with each sample's genome-wide coefficient |
//! | `estimate` | the first pass over the psps, the fit, the segments file beside `--parameters`, and the `[autozygosity]` section written into `--parameters`; no calls |
//! | `use` | calls with the segments file beside `--parameters`, refusing a missing or mismatched one |
//! | `estimate-and-call` | both, in one command |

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
    evidence_of_inbreeding, fit_not_inbred, fit_sample, frequency_without_sample,
    frequency_without_sample_from_groups, judge_sample, segment_model_parameters,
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

/// The environment variable that chooses the step's mode, or turns it off.
pub(super) const MODE_VARIABLE: &str = "PVC_AUTOZYGOSITY";

/// **How much memory the fit's batch of samples' likelihoods may take**, in bytes, which sets how
/// many samples one read of the emission file serves (spec §4.1): at 3 bytes a site a sample,
/// 2 GB holds 600 samples' likelihoods at a million sites.
const FIT_BATCH_BYTES: usize = 2_000_000_000;

/// What `PVC_AUTOZYGOSITY` asks for.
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
        "{MODE_VARIABLE} needs --parameters: the segments file is written beside the parameters \
         file and fingerprints it"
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
    #[error(
        "the inbreeding along the genome of {count} sample(s) could not be trusted, so nothing was \
         called:\n{listing}\nTheir segments switch between inbred and not inbred too often, or leave \
         too many sites undecided, to be called with. Consider disabling the inbreeding module: \
         estimate the parameters again with `--inbreeding 0`."
    )]
    UntrustworthySegments { count: usize, listing: String },
    #[error("opening the psp {path} to fingerprint it: {source}")]
    Psp {
        path: PathBuf,
        #[source]
        source: PspReadError,
    },
}

/// **What `PVC_AUTOZYGOSITY` says**: a mode asked for by name, `off`, or nothing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ModeChoice {
    /// A mode named in the variable. It refuses a run it cannot serve: no parameters file, or a
    /// ploidy other than 2.
    Asked(AutozygosityMode),
    /// `off`: the command as it was before the step existed.
    Off,
    /// **Unset or empty: estimate and call, wherever the run can** — a parameters file given
    /// and ploidy 2. Anywhere else the run calls with the genome-wide coefficients, as it did
    /// before the step existed (owner, 2026-12-13: on by default).
    Default,
}

/// What the environment asks for.
///
/// # Errors
///
/// A value that is not `off` or one of the three modes.
pub(super) fn mode_from_environment() -> Result<ModeChoice, AutozygosityStepError> {
    match std::env::var(MODE_VARIABLE).ok().as_deref() {
        None | Some("") => Ok(ModeChoice::Default),
        Some("off") => Ok(ModeChoice::Off),
        Some("estimate") => Ok(ModeChoice::Asked(AutozygosityMode::Estimate)),
        Some("use") => Ok(ModeChoice::Asked(AutozygosityMode::Use)),
        Some("estimate-and-call") => Ok(ModeChoice::Asked(AutozygosityMode::EstimateAndCall)),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: other.to_owned(),
        }),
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

/// **The variable that calls the samples the rule would stop as not inbred, for measurement
/// only**: `not_inbred`. Their rows then say `not_inbred`; `expected_switches_per_mb` and
/// `decided_share` show which they were.
const UNTRUSTWORTHY_VARIABLE: &str = "PVC_AUTOZYGOSITY_UNTRUSTWORTHY";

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

/// **The variable that chooses the frequency the model compares each sample with, for measurement
/// only**: `cohort` (unset), the cohort's frequency without the sample; `groups`, the frequency of
/// the sample's own genetic groups without it, pulled towards the cohort's as calling's prior is
/// (`model::frequency_without_sample_from_groups`). A cohort of one group reads the same either way.
const FREQUENCIES_VARIABLE: &str = "PVC_AUTOZYGOSITY_FREQUENCIES";

/// What [`FREQUENCIES_VARIABLE`] asks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum EmissionFrequencies {
    Cohort,
    Groups,
}

/// The frequency the environment asks for.
///
/// # Errors
///
/// A value that is neither `cohort` nor `groups`.
pub(super) fn frequencies_from_environment() -> Result<EmissionFrequencies, AutozygosityStepError> {
    match std::env::var(FREQUENCIES_VARIABLE).ok().as_deref() {
        None | Some("") | Some("cohort") => Ok(EmissionFrequencies::Cohort),
        Some("groups") => Ok(EmissionFrequencies::Groups),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: format!("{other} (in {FREQUENCIES_VARIABLE})"),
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
/// footer, in the run's order.
///
/// # Errors
///
/// When the parameters file or a psp cannot be read.
pub(super) fn fingerprint_of(
    parameters: &Path,
    psps: &[PathBuf],
) -> Result<SegmentsFingerprint, AutozygosityStepError> {
    let parameters_digest = parameters_digest_of(read_parameters_file(parameters)?);
    let mut identity = Vec::new();
    for path in psps {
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
    }
    Ok(SegmentsFingerprint {
        parameters: parameters_digest,
        psp_set: xxhash_rust::xxh3::xxh3_64(&identity),
    })
}

/// What the fit did, for the log and the report.
#[derive(Debug)]
pub(super) struct FitSummary {
    /// How many samples ended at each outcome, as `word count` pairs.
    pub outcomes: String,
    /// The refusal calling will make, where some sample is untrustworthy.
    pub untrustworthy: Option<AutozygosityStepError>,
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
    groups: Option<&crate::genetic_groups::GroupMembership>,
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
    let untrustworthy_as_not_inbred =
        std::env::var(UNTRUSTWORTHY_VARIABLE).is_ok_and(|value| value == "not_inbred");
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
        // Each sample's groups, where the file holds each group's copies at every site.
        let by_groups = groups.filter(|_| read.groups > 1);
        if let Some(membership) = by_groups {
            assert_eq!(
                membership.group_count(),
                read.groups,
                "the emission file holds copies for {} groups and the run has {}",
                read.groups,
                membership.group_count()
            );
        }
        let fitted: Vec<(SampleSegments, AutozygosityRow)> = indices
            .par_iter()
            .zip(likelihoods.par_iter())
            .map(|(&sample, phred)| {
                let mut chromosomes: Vec<ChromosomeSites> = Vec::new();
                for (site, (header, &bytes)) in headers.iter().zip(phred).enumerate() {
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
                    chromosome.frequencies.push(match by_groups {
                        Some(membership) => {
                            let copies: Vec<[f64; 2]> = read.group_copies
                                [site * read.groups..(site + 1) * read.groups]
                                .iter()
                                .map(|&[alternative, chromosomes]| {
                                    [f64::from(alternative), f64::from(chromosomes)]
                                })
                                .collect();
                            frequency_without_sample_from_groups(
                                f64::from(header.alternative_frequency),
                                f64::from(header.samples_scored),
                                &copies,
                                membership.shares_of(sample),
                                likelihoods,
                            )
                        }
                        None => frequency_without_sample(
                            f64::from(header.alternative_frequency),
                            f64::from(header.samples_scored),
                            likelihoods,
                        ),
                    });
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
                    let judged = judge_sample(&DecisionMeasures {
                        evidence_of_inbreeding: evidence,
                        sites: site_count,
                        expected_switches_per_mb: result.expected_switches_per_mb,
                        decided_share: result.decided_share,
                        source,
                    });
                    // For measurement only: the samples the rule would stop, called not inbred so
                    // the rest of the cohort can be called.
                    if judged == SampleInbreeding::Untrustworthy && untrustworthy_as_not_inbred {
                        SampleInbreeding::NotInbred
                    } else {
                        judged
                    }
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
                        GenotypeFrequencySource::CohortFrequency if by_groups.is_some() => {
                            "group_frequency"
                        }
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
    let untrustworthy = refuse_untrustworthy_samples(parameters, &segments).err();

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

/// **Refuse to call a cohort holding an inbred sample whose segments cannot be trusted** (spec
/// §3.6), naming every such sample with the numbers that ruled it out.
///
/// # Errors
///
/// [`AutozygosityStepError::UntrustworthySegments`], or a parameters file that cannot be read.
pub(super) fn refuse_untrustworthy_samples(
    parameters: &Path,
    segments: &[SampleSegments],
) -> Result<(), AutozygosityStepError> {
    let untrustworthy: Vec<&str> = segments
        .iter()
        .filter(|sample| sample.is_untrustworthy())
        .map(|sample| sample.sample.as_str())
        .collect();
    if untrustworthy.is_empty() {
        return Ok(());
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
    Err(AutozygosityStepError::UntrustworthySegments {
        count: untrustworthy.len(),
        listing,
    })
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
    refuse_untrustworthy_samples(parameters, &segments)?;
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
        group_copies: site
            .group_copies
            .iter()
            .map(|&[alternative, chromosomes]| [alternative as f32, chromosomes as f32])
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::parameters_file::tests::a_file_using_every_shape;
    use crate::types::{ContigId, Position};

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
            group_copies: Vec::new(),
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
}
