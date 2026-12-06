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

use crate::calling::local_inbreeding::emission_file::{
    EmissionFileError, EmissionFileStats, LARGEST_PHRED, STRAY_READS, SiteHeader, SiteRow,
    StrayReads, likelihoods_of, read_samples, with_stray_reads,
};
use crate::calling::local_inbreeding::model::{
    ChromosomeSites, FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES, GenotypeFrequencySource, fit_sample,
    fit_single_value, frequency_without_sample, segments_are_reliable,
};
use crate::calling::local_inbreeding::segments::{
    SampleSegments, SegmentsFileError, SegmentsFingerprint, read_segments_file, segments_file_text,
    segments_path_beside,
};
use crate::calling::local_inbreeding::{LocalInbreeding, install};
use crate::calling::parameters_file::{Autozygosity, AutozygosityRow, ParametersFile};
use crate::psp::{PspReadError, PspReader};
use crate::vcf::{FilterVerdict, VcfRecord};

/// The environment variable that turns the step on.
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
        "{MODE_VARIABLE}={value} is not a mode: use estimate, use or estimate-and-call, or unset it"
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
    #[error("opening the psp {path} to fingerprint it: {source}")]
    Psp {
        path: PathBuf,
        #[source]
        source: PspReadError,
    },
}

/// The mode the environment asks for, or `None` where the variable is unset or empty.
///
/// # Errors
///
/// A value that is not one of the three modes.
pub(super) fn mode_from_environment() -> Result<Option<AutozygosityMode>, AutozygosityStepError> {
    match std::env::var(MODE_VARIABLE).ok().as_deref() {
        None | Some("") => Ok(None),
        Some("estimate") => Ok(Some(AutozygosityMode::Estimate)),
        Some("use") => Ok(Some(AutozygosityMode::Use)),
        Some("estimate-and-call") => Ok(Some(AutozygosityMode::EstimateAndCall)),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: other.to_owned(),
        }),
    }
}

/// **The variable that forces one choice for every sample, for measurement only**: `segments` or
/// `fallback`; unset, each sample's reliability decides (spec §3.6).
const FORCED_PRIOR_VARIABLE: &str = "PVC_AUTOZYGOSITY_PRIOR";

fn forced_prior_from_environment() -> Result<Option<bool>, AutozygosityStepError> {
    match std::env::var(FORCED_PRIOR_VARIABLE).ok().as_deref() {
        None | Some("") => Ok(None),
        Some("segments") => Ok(Some(true)),
        Some("fallback") => Ok(Some(false)),
        Some(other) => Err(AutozygosityStepError::UnknownMode {
            value: format!("{other} (in {FORCED_PRIOR_VARIABLE})"),
        }),
    }
}

/// **The variable that sets the first pass's stray reads, for measurement only**: `off` (the
/// calling model's likelihoods unchanged), or three numbers `per_read_rate,site_share,site_fraction`;
/// unset or unreadable, [`STRAY_READS`].
const STRAY_READS_VARIABLE: &str = "PVC_AUTOZYGOSITY_STRAY_READS";

/// Read once a process: the first pass asks at every record.
fn stray_reads_from_environment() -> StrayReads {
    static STRAYS: std::sync::LazyLock<StrayReads> = std::sync::LazyLock::new(|| {
        let value = std::env::var(STRAY_READS_VARIABLE).unwrap_or_default();
        if value == "off" {
            return StrayReads {
                per_read_rate: 0.0,
                site_share: 0.0,
                site_fraction: 0.0,
            };
        }
        let numbers: Vec<f64> = value
            .split(',')
            .filter_map(|part| part.trim().parse::<f64>().ok())
            .collect();
        match numbers[..] {
            [per_read_rate, site_share, site_fraction]
                if numbers.iter().all(|number| (0.0..=0.5).contains(number)) =>
            {
                StrayReads {
                    per_read_rate,
                    site_share,
                    site_fraction,
                }
            }
            _ => STRAY_READS,
        }
    });
    *STRAYS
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

fn read_parameters_file(path: &Path) -> Result<ParametersFile, AutozygosityStepError> {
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
    let mut file = read_parameters_file(parameters)?;
    file.autozygosity = None;
    let parameters_digest = xxhash_rust::xxh3::xxh3_64(file.to_toml().as_bytes());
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
#[derive(Debug, Clone)]
pub(super) struct FitSummary {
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
    let forced_prior = forced_prior_from_environment()?;
    for first in (0..samples).step_by(batch) {
        batches += 1;
        let indices: Vec<usize> = (first..(first + batch).min(samples)).collect();
        let (headers, likelihoods) = read_samples(emission_path, samples, &indices)?;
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
                let result = fit_sample(&chromosomes, source);
                let single = fit_single_value(&chromosomes, source);
                let site_count: usize = chromosomes.iter().map(ChromosomeSites::len).sum();
                let gain_per_site = (result.log_likelihood_over_all_sites - single.log_likelihood)
                    / site_count.max(1) as f64;
                let reliable = forced_prior
                    .unwrap_or_else(|| segments_are_reliable(result.expected_switches_per_mb));
                let name = &sample_names[sample];
                let sample_segments = if reliable {
                    SampleSegments::from_fit(name, &chromosomes, &result)
                } else {
                    SampleSegments::fallback(name)
                };
                let row = AutozygosityRow {
                    sample: name.clone(),
                    autozygous_segment_bp: result.fit.autozygous_segment_bp,
                    non_autozygous_segment_bp: result.fit.non_autozygous_segment_bp,
                    autozygous_share: result.realised_autozygous_share,
                    non_autozygous_coefficient: result.fit.non_autozygous_coefficient,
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
                    prior: sample_segments.prior.clone(),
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

    let mut file = read_parameters_file(parameters)?;
    let total_segments = rows.iter().map(|row| row.segments).sum();
    file.autozygosity = Some(Autozygosity { by_sample: rows });
    write_replacing(parameters, file.to_toml().as_bytes())?;

    Ok(FitSummary {
        emission,
        segments_path,
        segments_bytes: text.len() as u64,
        segments: total_segments,
        batches,
        fit_seconds: started.elapsed().as_secs_f64(),
    })
}

/// Write `bytes` to `path` through a temporary file beside it, so a reader never sees half a file.
fn write_replacing(path: &Path, bytes: &[u8]) -> Result<(), AutozygosityStepError> {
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

/// **Read the segments beside the parameters file and install them for calling**, refusing a
/// missing or mismatched file (spec §4.3).
///
/// # Errors
///
/// Every refusal of [`read_segments_file`], and a parameters file or psp that cannot be read.
pub(super) fn install_segments(
    parameters: &Path,
    psps: &[PathBuf],
    sample_names: &[String],
    contig_names: &[String],
) -> Result<usize, AutozygosityStepError> {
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
    let total = segments.iter().map(SampleSegments::segment_count).sum();
    install(Some(LocalInbreeding::Segments(std::sync::Arc::new(
        segments,
    ))));
    Ok(total)
}

/// **The row a called record contributes, or `None`**: only a `PASS` record with two alleles of
/// one base each, at diploidy, enters the model (spec §3.1). Each sample's likelihoods allow a
/// stray read at the homozygotes ([`with_stray_reads`]), so one read showing the other allele
/// among many is weak evidence of a heterozygote.
#[must_use]
pub(super) fn site_row_of(record: &VcfRecord) -> Option<SiteRow> {
    site_row_with_stray_reads(record, stray_reads_from_environment())
}

fn site_row_with_stray_reads(record: &VcfRecord, stray: StrayReads) -> Option<SiteRow> {
    if record.filter() != FilterVerdict::Pass {
        return None;
    }
    let alleles = record.alleles();
    if alleles.len() != 2 || alleles.iter().any(|allele| allele.len() != 1) {
        return None;
    }
    let copies = record.expected_copies();
    let total: f64 = copies.iter().sum();
    if copies.len() != 2 || total <= 0.0 {
        return None;
    }
    let region = record.region();
    let mut likelihood_phred = Vec::with_capacity(record.sample_columns().len());
    for column in record.sample_columns() {
        let phred = match &column.genotype_rows {
            Some(rows) if rows.log_likelihoods.len() == 3 => {
                let reads = column.read_counts.allele_reads();
                let log_likelihoods = with_stray_reads(
                    [
                        rows.log_likelihoods[0],
                        rows.log_likelihoods[1],
                        rows.log_likelihoods[2],
                    ],
                    reads.first().copied().unwrap_or(0),
                    reads.get(1).copied().unwrap_or(0),
                    stray,
                );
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
            // Not diploid, or no rows: the reads say nothing the model can read.
            _ => [0, 0, 0],
        };
        likelihood_phred.push(phred);
    }
    Some(SiteRow {
        header: SiteHeader {
            contig: region.contig.get(),
            position: region.start.get(),
            alternative_frequency: (copies[1] / total) as f32,
            samples_scored: (total / 2.0) as f32,
        },
        likelihood_phred,
    })
}
