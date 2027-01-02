//! **Each sample's inbreeding along its genome, estimated after the fits of a run that looked for no
//! duplicated segment** (`doc/devel/ng/spec/local_autozygosity.md` §2, §6): one of fewer than five
//! samples, or with `--no-duplicated-segments`. Every other run finds the inbred segments with the
//! duplicated ones, before its fits ([`crate::cli::detect_segments`]).
//!
//! It needs the fitted error model and each sample's genome-wide coefficient, so it comes after the
//! fits. Three things happen here, on the parameters file the fits have just built and before it is
//! written:
//!
//! 1. **The first pass**: one walk over the psps' records, through calling's merge and candidate
//!    selection, that stops at every two-allele SNP and writes each sample's genotype
//!    likelihoods there to a scratch file beside the output. It is calling's own walk, run with
//!    the built-in value of every calling option, so the likelihoods are the ones a calling run
//!    with those values computes.
//! 2. **The shallow samples' misplacement tables**, fitted from the same walk
//!    (`read_stray.md` §3.3; [`first_pass_misplacement`](super::first_pass_misplacement)).
//! 3. **The fit**: each sample's hidden Markov model, its segments, and its `[autozygosity]` row.
//!
//! A run that did look for duplicated segments comes here for the second step alone
//! ([`fit_the_shallow_samples_tables`]), and only where it has a shallow sample.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;

use super::first_pass_misplacement::{self, MisplacementPlan};
use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
use crate::calling::inference::RunnableCallingLoopConfig;
use crate::calling::local_inbreeding::emission_file::{
    EmissionFileError, EmissionFileStats, EmissionFileWriter, LARGEST_PHRED, SiteHeader, SiteRow,
    likelihoods_of, read_samples,
};
use crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods;
use crate::calling::local_inbreeding::model::{
    ChromosomeSites, Clusters, DecisionMeasures, FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES,
    GenotypeFrequencySource, SampleInbreeding, evidence_of_inbreeding, fit_not_inbred, fit_sample,
    frequency_without_sample, judge_sample, segment_model_parameters,
};
use crate::calling::local_inbreeding::segments::{DECLARED, SampleSegments};
use crate::calling::parameters_file::{
    AutozygosityRow, FORMAT_THAT_ADDED_THE_MISPLACEMENT, ParametersFile, Warrant,
};
use crate::cli::calling_run;
use crate::cli::run_output::scratch_beside;
use crate::cli::segments_of_the_run::{samples_by_outcome, untrustworthy_samples_listing};
use crate::read::input::reference::OpenReference;
use crate::reference_info::ReferenceInfo;
use crate::run::{OpenPspCohort, PspVariantCaller, Segmentation, StoredCohortInputs};
use crate::segment_detection::file::{DuplicatedSegments, SampleInFile};
use crate::types::{GenomeRegion, InbreedingF};

/// Why the walk over the psps after the fits, or the inbreeding estimated from it, stopped.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum AutozygosityStepError {
    /// A measurement variable holds a word it does not take.
    #[error("{variable}={value} is not a value it takes: use {takes}, or unset it")]
    UnknownValue {
        /// The variable.
        variable: &'static str,
        /// What it holds.
        value: String,
        /// What it takes.
        takes: &'static str,
    },
    /// The scratch file of the pass over the psps could not be written or read.
    #[error(transparent)]
    Emission(#[from] EmissionFileError),
    /// The parameters just fitted do not read back.
    #[error("reading the parameters file {path}: {message}")]
    ParametersFile {
        /// The file.
        path: PathBuf,
        /// What is wrong in it.
        message: String,
    },
    /// The scratch file of the pass over the psps does not hold the sites the pass wrote.
    #[error(
        "{path} holds {read} sites, and the pass over the psps wrote {written} to it: the file \
         changed while this run was using it, so no segments were estimated from it. Check that \
         no other process writes there, and run `pvc estimate-parameters` again"
    )]
    EmissionsChanged {
        /// The scratch file.
        path: PathBuf,
        /// Sites written to it.
        written: u64,
        /// Sites read back.
        read: u64,
    },
    /// The walk over the psps could not be set up.
    #[error("setting up the walk over the psps that comes after the fits")]
    Calling(#[source] Box<calling_run::CallingRunError>),
    /// That walk was refused, or stopped.
    #[error("the walk over the psps that comes after the fits stopped")]
    Run(#[source] Box<crate::run::RunError>),
    /// The `[misplacement]` rows `estimate-parameters` just fitted do not fit the psps.
    #[error("the [misplacement] rows fitted from the census do not fit these psps")]
    ReadStray(#[source] crate::calling::read_stray::ReadStrayParametersError),
}

/// A parameters file's text as calling reads it.
fn parsed(text: &str, path: &Path) -> Result<ParametersFile, AutozygosityStepError> {
    ParametersFile::from_toml(text).map_err(|error| AutozygosityStepError::ParametersFile {
        path: path.to_path_buf(),
        message: error.to_string(),
    })
}

/// **How much memory the fit's batch of samples' likelihoods may take**, in bytes, which sets how
/// many samples one read of the emission file serves (spec §4.1): at 3 bytes a site a sample,
/// 2 GB holds 600 samples' likelihoods at a million sites.
const FIT_BATCH_BYTES: usize = 2_000_000_000;

/// **The variable that forces one outcome on every sample, for measurement only**: `segments` or
/// `not_inbred`; unset, each sample's own fit decides (spec §3.6).
const FORCED_PRIOR_VARIABLE: &str = "PVC_AUTOZYGOSITY_PRIOR";

fn forced_outcome_from_environment() -> Result<Option<SampleInbreeding>, AutozygosityStepError> {
    match std::env::var(FORCED_PRIOR_VARIABLE).ok().as_deref() {
        None | Some("") => Ok(None),
        Some("segments") => Ok(Some(SampleInbreeding::Segments)),
        Some("not_inbred") => Ok(Some(SampleInbreeding::NotInbred)),
        Some(other) => Err(AutozygosityStepError::UnknownValue {
            variable: FORCED_PRIOR_VARIABLE,
            value: other.to_owned(),
            takes: "segments or not_inbred",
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
        Some(other) => Err(AutozygosityStepError::UnknownValue {
            variable: CLUSTERS_VARIABLE,
            value: other.to_owned(),
            takes: "on or off",
        }),
    }
}

/// **The variable that keeps the first pass's emission file, for diagnosis**: set to anything
/// (`examples/autozygosity_probe.rs` reads the file). Unset, the file is removed after the fit.
const KEEP_EMISSIONS_VARIABLE: &str = "PVC_AUTOZYGOSITY_KEEP_EMISSIONS";

/// **The variables of this step that are set and do nothing in a run that looks for duplicated
/// segments**, which estimates the inbreeding without this step.
pub(super) fn warn_of_variables_without_effect() {
    for variable in [
        FORCED_PRIOR_VARIABLE,
        CLUSTERS_VARIABLE,
        KEEP_EMISSIONS_VARIABLE,
    ] {
        if std::env::var_os(variable).is_some_and(|value| !value.is_empty()) {
            tracing::warn!(
                "{variable} is set and does nothing in this run: it acts on the inbreeding \
                 estimated after the fits, which a run with --no-duplicated-segments does"
            );
        }
    }
}

/// Where the first pass's emissions are left when [`KEEP_EMISSIONS_VARIABLE`] asks to keep them:
/// beside the parameters file. While the run uses them they are in a scratch file of its own
/// ([`scratch_beside`]).
fn emission_path_beside(parameters: &Path) -> PathBuf {
    let mut name = parameters
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_default();
    name.push(".autozygosity_emissions.bin");
    parameters.with_file_name(name)
}

/// What the step needs besides the fitted file: the psps, and the reference and the cut of the
/// ground that `estimate-parameters` has already read for its fits.
pub(super) struct WhatTheStepWalks<'a> {
    /// The psps as the run named them, every directory expanded. The walk takes them in
    /// sample-name order, as the fits do, so the segments do not depend on the order typed.
    pub psps: &'a [PathBuf],
    /// The reference, read with its checksums.
    pub reference: Arc<ReferenceInfo>,
    /// The ground the psps were walked over, cut by their repeat criteria.
    pub segmentation: Segmentation,
    /// Each sample's duplicated segments, in sample-name order, where it is taken as without reads;
    /// empty for a run that looked for none.
    pub duplicated: Vec<DuplicatedSegments>,
}

/// What the step hands back for `estimate-parameters` to write.
pub(super) struct EstimatedSegments {
    /// The parameters file, with the first pass's `[misplacement]` rows.
    pub file: ParametersFile,
    /// Its `[autozygosity]` rows, in sample-name order.
    pub rows: Vec<AutozygosityRow>,
    /// Each sample's lines of the segments file, in the same order.
    pub samples: Vec<SampleInFile>,
}

/// **Estimate every sample's inbreeding segments under the parameters file `fitted_text`**, the
/// text `estimate-parameters` is about to write to `output`.
///
/// The walk binds the file from its text, as a calling run binds it from the disk, so its
/// likelihoods are scored with the numbers calling will read. Nothing but the scratch emission
/// file is written here.
///
/// # Errors
///
/// When the psps cannot be walked, the emission file cannot be written or read, or one of the
/// measurement variables holds a word it does not take.
pub(super) fn estimate_the_segments(
    fitted_text: &str,
    output: &Path,
    walked: WhatTheStepWalks<'_>,
) -> Result<EstimatedSegments, AutozygosityStepError> {
    // **The emissions are this process's own scratch, and are not left behind by a run that
    // fails**: removed whatever the outcome, or moved to their name for diagnosis where asked.
    let emission_path = scratch_beside(output, "autozygosity_emissions.partial");
    let estimated = estimate_with_emissions_at(fitted_text, output, &emission_path, walked);
    if std::env::var_os(KEEP_EMISSIONS_VARIABLE).is_some() {
        let _ = std::fs::rename(&emission_path, emission_path_beside(output));
    } else {
        let _ = std::fs::remove_file(&emission_path);
    }
    estimated
}

/// **The first pass for its misplacement tables alone**, on a run that looked for duplicated segments:
/// `fitted` with the rows of the samples too shallow to be fitted from their census.
pub(super) fn fit_the_shallow_samples_tables(
    fitted: ParametersFile,
    output: &Path,
    walked: WhatTheStepWalks<'_>,
) -> Result<ParametersFile, AutozygosityStepError> {
    let emission_path = scratch_beside(output, "autozygosity_emissions.partial");
    let first = first_pass_over_the_psps(&fitted.to_toml(), output, &emission_path, walked);
    let _ = std::fs::remove_file(&emission_path);
    with_the_first_passs_tables(fitted, first?.misplacement, output)
}

/// `file` with the misplacement rows the first pass fitted, as a run reads it back.
fn with_the_first_passs_tables(
    mut file: ParametersFile,
    section: Option<crate::calling::parameters_file::Misplacement>,
    output: &Path,
) -> Result<ParametersFile, AutozygosityStepError> {
    let Some(section) = section else {
        return Ok(file);
    };
    for line in first_pass_misplacement::report_lines(&section) {
        tracing::info!("{line}");
    }
    file.misplacement = Some(section);
    file.format_version = file.format_version.max(FORMAT_THAT_ADDED_THE_MISPLACEMENT);
    parsed(&file.to_toml(), output)
}

/// [`estimate_the_segments`], with the scratch file the first pass writes its emissions to.
fn estimate_with_emissions_at(
    fitted_text: &str,
    output: &Path,
    emission_path: &Path,
    walked: WhatTheStepWalks<'_>,
) -> Result<EstimatedSegments, AutozygosityStepError> {
    let first = first_pass_over_the_psps(fitted_text, output, emission_path, walked)?;

    // The file is carried as text between the steps, as calling reads it, so that the fit sees the
    // numbers calling will read.
    let file = parsed(fitted_text, output)?;
    let file = with_the_first_passs_tables(file, first.misplacement, output)?;
    let fit = fit_every_sample(emission_path, first.emission, &first.sample_names, &file)?;
    let samples: Vec<SampleInFile> = fit
        .segments
        .into_iter()
        .zip(&fit.rows)
        .map(|(inbreeding, row)| SampleInFile {
            duplicated: DuplicatedSegments::default(),
            inbreeding,
            switches_per_mb: row.expected_switches_per_mb,
            decided_share: row.decided_share,
        })
        .collect();

    let total_segments: u64 = fit.rows.iter().map(|row| row.segments).sum();
    tracing::info!(
        "inbreeding segments: first pass {:.1} s over {} loci, {} two-allele SNP loci scored, {} \
         sites kept, emission file {} bytes; fit {:.1} s in {} batch(es); {} segments",
        first.seconds,
        first.loci,
        first.scored,
        first.emission.sites,
        first.emission.bytes,
        fit.seconds,
        fit.batches,
        total_segments,
    );
    tracing::info!(
        "inbreeding segments: samples by outcome: {}",
        samples_by_outcome(&samples)
    );
    if let Some(listing) = untrustworthy_samples_listing(&samples) {
        tracing::warn!("{listing}");
    }
    Ok(EstimatedSegments {
        file,
        rows: fit.rows,
        samples,
    })
}

/// What the first pass hands the fit.
struct FirstPassOutcome {
    emission: EmissionFileStats,
    /// The samples, in the walk's order: by name.
    sample_names: Vec<String>,
    seconds: f64,
    /// Loci the merge built, and of them the two-allele SNP loci scored.
    loci: u64,
    scored: u64,
    /// The misplacement fit's section, where the cohort was walked under the read-stray model.
    misplacement: Option<crate::calling::parameters_file::Misplacement>,
}

/// **The first pass** (spec §2): calling's own walk over the psps with every sample's coefficient
/// set to 0, writing each two-allele SNP site's likelihoods to `emission` and calling nothing.
///
/// **Every calling option is at its built-in value**: the depth ceiling, the reads kept a
/// position, the alleles a locus is called over, the widest locus and the low-base-quality
/// weight. `estimate-parameters` takes none of them, and a calling run that changes one calls
/// with segments estimated at the built-in value (spec §7). The read-end rule is the psps' own.
///
/// Under the read-stray model the deep samples' reads are scored with the tables and foreign
/// shares the census fit has just written into `fitted_text`, and the shallow samples' with
/// every table absent, which is where their tables are fitted.
fn first_pass_over_the_psps(
    fitted_text: &str,
    output: &Path,
    emission: &Path,
    walked: WhatTheStepWalks<'_>,
) -> Result<FirstPassOutcome, AutozygosityStepError> {
    let calling = |source| AutozygosityStepError::Calling(Box::new(source));
    let run = |source| AutozygosityStepError::Run(Box::new(source));
    let started = Instant::now();
    let candidate_selection = calling_run::candidate_selection_for(
        crate::calling::allele_candidates::DEFAULT_MAX_CANDIDATE_ALLELES.get(),
    )
    .map_err(calling)?;
    let merge_parameters = calling_run::merge_parameters_for(
        crate::run::cohort_merge::DEFAULT_MAX_COHORT_LOCUS_SPAN,
        None,
        walked.psps.len(),
        calling_run::ObservationsReadFrom::StoredFiles,
    )
    .map_err(calling)?;
    // **Opened again, and not the cohort the fits read their censuses from**: the walk consumes
    // it, and opening a psp reads its footer, index and header and decodes no block.
    let cohort = OpenPspCohort::open(walked.psps)
        .map_err(run)?
        .in_sample_name_order();
    let reference = OpenReference::new(Arc::clone(&walked.reference));

    let mut numbers = calling_run::run_parameters_from_text(
        output,
        fitted_text,
        None,
        cohort.read_groups(),
        &walked.reference,
        walked.segmentation.inputs().repeat_tract_criteria(),
    )
    .map_err(calling)?;
    // **Scored under the read-stray model where the psps were walked under it** (`read_stray.md`
    // §3.1, §3.3): with the rows the census fit wrote, the deep samples' tables and foreign
    // shares, so the segments are fitted under them.
    let read_stray_on =
        cohort.read_stray().map_err(run)? == crate::read::misplacement::ReadStray::On;
    if read_stray_on {
        let read_groups = cohort.read_groups();
        let tables = match &numbers.misplacement {
            Some(section) => {
                let samples: Vec<(&str, &[crate::types::ReadGroupId])> = read_groups
                    .read_groups_per_sample()
                    .iter()
                    .map(|sample| (&*sample.sample, sample.read_groups.as_slice()))
                    .collect();
                crate::calling::read_stray::ReadStrayParameters::from_section(
                    &section.fitted_by_estimate_parameters(),
                    &samples,
                )
                .map_err(AutozygosityStepError::ReadStray)?
            }
            None => crate::calling::read_stray::ReadStrayParameters::absent(read_groups.len()),
        };
        numbers.parameters.set_read_stray(tables);
    }
    let inbreeding_by_sample: Vec<InbreedingF> = numbers
        .parameters
        .inbreeding_coefficient_by_sample()
        .to_vec();
    // **The misplacement fit's plan** (`read_stray.md` §3.3), built before the cohort moves into
    // the caller.
    let misplacement_plan = read_stray_on.then(|| {
        MisplacementPlan::of(
            &cohort,
            &inbreeding_by_sample,
            numbers
                .parameters
                .view()
                .contamination_by_read_group()
                .iter()
                .map(crate::calling::likelihood::ContaminationView::was_measured)
                .collect(),
            numbers
                .misplacement
                .as_ref()
                .map(crate::calling::parameters_file::Misplacement::fitted_by_estimate_parameters)
                .unwrap_or_default(),
        )
    });

    let max_depth = crate::run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH;
    let caller = PspVariantCaller::open(
        cohort,
        StoredCohortInputs {
            reference: &reference,
            reference_with_checksums: &walked.reference,
        },
        walked.segmentation,
        numbers.parameters,
        RunnableCallingLoopConfig::default(),
        candidate_selection,
        merge_parameters,
    )
    .map_err(run)?
    .with_psp_prefetch_budget(crate::run::psp_prefetch::DEFAULT_PSP_PREFETCH_BUDGET_BYTES)
    .with_max_reads_per_position(max_depth)
    // The read-end rule is the files', which the caller took from them when it was opened
    // (`indel_read_end.md` §5, §6).
    .with_settings(calling_run::calling_settings(
        max_depth,
        None,
        crate::run::records::DEFAULT_MIN_SITE_QUALITY,
        crate::calling::quality::artifact_correction::DEFAULT_LOW_BASE_QUALITY_WEIGHT,
    ));
    let caller = if walked.duplicated.is_empty() {
        caller
    } else {
        caller.with_duplicated_segments(walked.duplicated)
    };
    let sample_names: Vec<String> = caller.sample_names().map(str::to_owned).collect();
    let mut writer = EmissionFileWriter::create(emission, sample_names.len())?;
    // **The writer's refusal is kept here and the walk told only that it stopped**: the walk's
    // error type is the run's, and the emission file's is the step's.
    let mut refused: Option<AutozygosityStepError> = None;
    let mut collector = misplacement_plan.as_ref().map(MisplacementPlan::collector);
    let walked_sites =
        caller.walk_two_allele_snp_sites(&MarginalizedDirichletPrior, &mut |region, site| {
            if let Some(collector) = collector.as_mut() {
                collector.offer(&site);
            }
            match writer.push(site_row_of(region, &site)) {
                Ok(()) => Ok(()),
                Err(error) => {
                    refused = Some(error.into());
                    Err(crate::run::RunError::FirstPassStopped)
                }
            }
        });
    if let Some(error) = refused {
        return Err(error);
    }
    let counts = walked_sites.map_err(run)?;
    let stats = writer.finish()?;
    let misplacement = misplacement_plan.zip(collector).map(|(plan, collector)| {
        let outcomes = collector.finish(&plan.shapes, &plan.lowest_mapq);
        first_pass_misplacement::section_of(&plan, &outcomes)
    });
    Ok(FirstPassOutcome {
        misplacement,
        emission: stats,
        sample_names,
        seconds: started.elapsed().as_secs_f64(),
        loci: counts.loci,
        scored: counts.scored,
    })
}

/// What the fit found: each sample's segments and its `[autozygosity]` row, in the walk's sample
/// order.
struct EverySamplesFit {
    segments: Vec<SampleSegments>,
    rows: Vec<AutozygosityRow>,
    batches: usize,
    seconds: f64,
}

/// **Fit every sample from the emission file.** `file` is the parameters file the segments are
/// fitted under, read for which samples' coefficients the user declared.
///
/// # Errors
///
/// When the emission file cannot be read, or a measurement variable holds a word it does not
/// take.
fn fit_every_sample(
    emission_path: &Path,
    emission: EmissionFileStats,
    sample_names: &[String],
    file: &ParametersFile,
) -> Result<EverySamplesFit, AutozygosityStepError> {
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
    let declared: Vec<bool> = sample_names
        .iter()
        .map(|name| {
            file.inbreeding.by_sample.iter().any(|row| {
                &row.sample == name && row.inbreeding_coefficient.warrant == Warrant::Supplied
            })
        })
        .collect();
    let clusters = clusters_from_environment()?;
    for first in (0..samples).step_by(batch) {
        batches += 1;
        let indices: Vec<usize> = (first..(first + batch).min(samples)).collect();
        let read = read_samples(emission_path, samples, &indices)?;
        // **The file read is the file written.** A file cut between two chunks reads as a
        // shorter genome without an error, and the segments would be estimated from part of it.
        if read.headers.len() as u64 != emission.sites {
            return Err(AutozygosityStepError::EmissionsChanged {
                path: emission_path.to_path_buf(),
                written: emission.sites,
                read: read.headers.len() as u64,
            });
        }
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
    Ok(EverySamplesFit {
        segments,
        rows,
        batches,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// **The emission file's row for one site of the first pass**: each sample's likelihoods on the
/// Phred scale relative to its most likely genotype, and the cohort's frequency at `F = 0`. A
/// sample candidate selection ruled out at the locus says nothing (`[0, 0, 0]`).
#[must_use]
fn site_row_of(region: GenomeRegion, site: &TwoAlleleSiteLikelihoods) -> SiteRow {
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
    use crate::types::{ContigId, Position};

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

    /// **The fit refuses an emission file that does not hold the sites the pass wrote.**
    ///
    /// The file is this run's scratch, written by the pass and read back by the fit. Its reader
    /// takes a file that ends between two chunks as complete, so a file another process
    /// replaced or cut read as a shorter genome, and the segments of every sample were estimated
    /// from part of the sites, without a word. Here the pass wrote 4,106 sites and the file
    /// holds the first chunk's 4,096.
    #[test]
    fn the_fit_refuses_an_emission_file_shorter_than_the_pass_wrote() {
        use crate::calling::local_inbreeding::emission_file::SITES_PER_CHUNK;
        use crate::calling::parameters_file::tests::a_file_using_every_shape;
        let directory = tempfile::tempdir().expect("a temporary directory");
        let written = |name: &str, sites: usize| {
            let path = directory.path().join(name);
            let mut writer = EmissionFileWriter::create(&path, 1).expect("the file is created");
            for site in 0..sites {
                writer
                    .push(SiteRow {
                        header: SiteHeader {
                            contig: 0,
                            position: 100 * (site as u64 + 1),
                            alternative_frequency: 0.25,
                            samples_scored: 1.0,
                        },
                        likelihood_phred: vec![[0, 20, 40]],
                    })
                    .expect("a row is written");
            }
            (path, writer.finish().expect("the file is finished"))
        };
        let (whole, whole_stats) = written("whole.bin", SITES_PER_CHUNK + 10);
        let (first_chunk_only, _) = written("first_chunk.bin", SITES_PER_CHUNK);
        let samples = ["plant".to_owned()];
        let file = a_file_using_every_shape();
        fit_every_sample(&whole, whole_stats, &samples, &file).expect("the whole file is fitted");
        let refused = fit_every_sample(&first_chunk_only, whole_stats, &samples, &file)
            .err()
            .expect("a file 10 sites short is refused")
            .to_string();
        for part in [
            "first_chunk.bin",
            "4096 sites",
            "wrote 4106",
            "pvc estimate-parameters",
        ] {
            assert!(
                refused.contains(part),
                "{part:?} is missing from: {refused}"
            );
        }
    }

    /// An emission file of `rows`, each `(contig, position, likelihoods)`, every one of
    /// `samples` samples holding the same likelihoods at a site.
    fn emissions_of(
        directory: &Path,
        name: &str,
        samples: usize,
        rows: &[(u32, u64, [u8; 3])],
    ) -> (PathBuf, EmissionFileStats) {
        let path = directory.join(name);
        let mut writer = EmissionFileWriter::create(&path, samples).expect("the file is created");
        for &(contig, position, likelihoods) in rows {
            writer
                .push(SiteRow {
                    header: SiteHeader {
                        contig,
                        position,
                        alternative_frequency: 0.25,
                        samples_scored: samples as f32,
                    },
                    likelihood_phred: vec![likelihoods; samples],
                })
                .expect("a row is written");
        }
        (path, writer.finish().expect("the file is finished"))
    }

    /// Ten sites of chromosome `contig`, at 100, 200, … 1,000, where the reads say the sample
    /// is homozygous for the reference allele.
    fn ten_sites_of(contig: u32) -> Vec<(u32, u64, [u8; 3])> {
        (1..=10)
            .map(|site| (contig, 100 * site, [0, 20, 40]))
            .collect()
    }

    /// **A sample is fitted from the sites its reads speak at, each once, chromosome by
    /// chromosome** (spec §3.1). Counted in the sample's `[autozygosity]` row:
    ///
    /// - a site where the sample's three likelihoods are equal is left out;
    /// - a second row at a position (a locus the walk emitted twice) is left out;
    /// - a second chromosome's sites are kept, though their positions begin again below the
    ///   first chromosome's last.
    #[test]
    fn a_sample_is_fitted_from_each_site_its_reads_speak_at_once() {
        use crate::calling::parameters_file::tests::a_file_using_every_shape;
        let directory = tempfile::tempdir().expect("a temporary directory");
        let file = a_file_using_every_shape();
        let samples = ["plant".to_owned()];
        let sites_fitted = |name: &str, rows: &[(u32, u64, [u8; 3])]| {
            let (path, stats) = emissions_of(directory.path(), name, 1, rows);
            let fit = fit_every_sample(&path, stats, &samples, &file).expect("the file is fitted");
            fit.rows[0].sites
        };
        assert_eq!(sites_fitted("ten.bin", &ten_sites_of(0)), 10);

        let mut with_a_silent_site = ten_sites_of(0);
        with_a_silent_site.push((0, 1_100, [0, 0, 0]));
        assert_eq!(sites_fitted("silent.bin", &with_a_silent_site), 10);

        let mut with_a_position_twice = ten_sites_of(0);
        with_a_position_twice.insert(5, (0, 500, [0, 20, 40]));
        assert_eq!(sites_fitted("twice.bin", &with_a_position_twice), 10);

        let mut two_chromosomes = ten_sites_of(0);
        two_chromosomes.extend(ten_sites_of(1));
        assert_eq!(sites_fitted("two.bin", &two_chromosomes), 20);
    }

    /// **A sample whose coefficient the user declared is written as `declared`, with no
    /// segments** (spec §3.6): calling takes the parameters file's value for it. The same
    /// sample without the declaration ends at an outcome of its own fit.
    #[test]
    fn a_sample_with_a_declared_coefficient_is_written_as_declared() {
        use crate::calling::local_inbreeding::segments::DECLARED;
        use crate::calling::parameters_file::tests::a_file_using_every_shape;
        let directory = tempfile::tempdir().expect("a temporary directory");
        let (path, stats) = emissions_of(directory.path(), "ten.bin", 1, &ten_sites_of(0));
        let mut file = a_file_using_every_shape();
        let row = &mut file.inbreeding.by_sample[0];
        row.inbreeding_coefficient.warrant = Warrant::Supplied;
        let declared = [row.sample.clone()];
        let fit = fit_every_sample(&path, stats, &declared, &file).expect("the file is fitted");
        assert_eq!(fit.segments[0].outcome, DECLARED);
        assert_eq!(fit.segments[0].segment_count(), 0);
        assert_eq!(fit.rows[0].outcome, DECLARED);

        let another = ["a sample the file does not name".to_owned()];
        let fit = fit_every_sample(&path, stats, &another, &file).expect("the file is fitted");
        assert_ne!(fit.segments[0].outcome, DECLARED);
    }

    /// **A cohort of [`FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES`] samples is fitted with the
    /// cohort's allele frequencies, and one sample fewer with each sample's own genotype
    /// frequencies** (spec §3.2); the row of each sample says which.
    #[test]
    fn five_samples_are_fitted_with_the_cohorts_frequencies_and_four_are_not() {
        use crate::calling::parameters_file::tests::a_file_using_every_shape;
        let directory = tempfile::tempdir().expect("a temporary directory");
        let file = a_file_using_every_shape();
        let frequencies_of = |samples: usize| {
            let name = format!("{samples}.bin");
            let (path, stats) = emissions_of(directory.path(), &name, samples, &ten_sites_of(0));
            let names: Vec<String> = (0..samples)
                .map(|sample| format!("plant{sample}"))
                .collect();
            let fit = fit_every_sample(&path, stats, &names, &file).expect("the file is fitted");
            assert_eq!(fit.rows.len(), samples);
            let mut words: Vec<String> = fit
                .rows
                .iter()
                .map(|row| row.genotype_frequencies.clone())
                .collect();
            words.dedup();
            words
        };
        assert_eq!(
            frequencies_of(FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES),
            ["cohort_frequency"]
        );
        assert_eq!(
            frequencies_of(FEWEST_SAMPLES_FOR_COHORT_FREQUENCIES - 1),
            ["own_genotype_frequencies"]
        );
    }

    /// A cohort of a deep sample (`one`, about 18 reads a position, two read groups) and a
    /// shallow one (`two`, about five), walked into psps and fitted: the cohort, the arguments
    /// of the fit, where its parameters file would be written, the file, and the two cohorts
    /// the samples come from, whose directories hold the reference and the alignments.
    fn a_deep_and_a_shallow_sample_fitted() -> (
        crate::cli::test_fixtures::AVaryingCohort,
        crate::cli::estimate_parameters::EstimateParametersArgs,
        PathBuf,
        ParametersFile,
        [crate::cli::test_fixtures::AVaryingCohort; 2],
    ) {
        use crate::cli::estimate_parameters::{EstimateParametersArgs, fit_and_assemble};
        use crate::cli::generate_psps::{GeneratePspsArgs, run_generate_psps};
        use crate::cli::test_fixtures::{
            AVaryingCohort, a_shallow_varying_cohort_with_sequencing_errors_on_disk,
            a_varying_cohort_with_sequencing_errors_on_disk,
        };
        use crate::region_typing::segment_criteria::{
            DEFAULT_MAX_PERIOD, DEFAULT_MIN_PERIOD, DEFAULT_MIN_PURITY, MinCopies,
        };
        use crate::region_typing::{DEFAULT_MAX_STR_BUNDLE_LEN, DEFAULT_MAX_STR_LEN};
        let deep = a_varying_cohort_with_sequencing_errors_on_disk();
        let shallow = a_shallow_varying_cohort_with_sequencing_errors_on_disk();
        let cohort = AVaryingCohort {
            reference: deep.reference.clone(),
            catalog: deep.catalog.clone(),
            alignments: vec![deep.alignments[0].clone(), shallow.alignments[1].clone()],
            samples: deep.samples.clone(),
            directory: tempfile::tempdir().expect("a temporary directory"),
            _files: Vec::new(),
        };
        let directory = cohort.directory.path();
        let psps = directory.join("psps");
        run_generate_psps(&GeneratePspsArgs {
            call_satellites: false,
            generic_path_only: false,
            reference: cohort.reference.clone(),
            catalog: Some(cohort.catalog.clone()),
            alignments: cohort.alignments.clone(),
            output_dir: psps.clone(),
            regions: None,
            force: false,
            min_copies: MinCopies::default(),
            min_period: DEFAULT_MIN_PERIOD,
            max_period: DEFAULT_MAX_PERIOD,
            max_str_len: DEFAULT_MAX_STR_LEN,
            max_str_bundle_len: DEFAULT_MAX_STR_BUNDLE_LEN,
            min_purity: DEFAULT_MIN_PURITY,
            max_depth: crate::locus_generation::pileup::DEFAULT_MAX_READS_PER_POSITION,
        })
        .expect("the cohort walks into psps");
        let fitted = directory.join("fitted.parameters.toml");
        let args = EstimateParametersArgs {
            reference: cohort.reference.clone(),
            catalog: Some(cohort.catalog.clone()),
            psps: vec![psps.clone()],
            output: fitted.clone(),
            force: false,
            log: None,
            ploidy: 2,
            inbreeding: None,
            str_param_estimates_at_once: None,
            skip_contamination: false,
            sequencing_batches: None,
            start_from: None,
            segments: None,
            no_duplicated_segments: true,
            threads: 0,
        };
        let (file, _) = fit_and_assemble(&args).expect("the cohort fits");
        (cohort, args, fitted, file, [deep, shallow])
    }

    /// **The first pass scores a deep sample with the foreign share the census fit wrote for
    /// it** (`read_stray_floor_in_census.md` §5.1, §5.7), so the inbreeding segments are fitted
    /// under the contamination calling uses.
    ///
    /// A cohort of a deep sample (`one`, about 18 reads a position, two read groups) and a
    /// shallow one (`two`, about five) is walked and fitted. The fits give `one`'s read groups
    /// rows without a floor (the fixture's only site in `one` is a heterozygote), so no `s`.
    /// The first pass is run under that file, and again under the same file with `s = 0.3`
    /// planted on `one`'s two rows: the deep sample's emission likelihoods move, and the shallow
    /// sample's, scored from its own reads with every table absent, do not.
    #[test]
    fn the_first_pass_scores_a_deep_sample_with_its_foreign_share() {
        use crate::calling::local_inbreeding::emission_file::read_samples;
        use crate::calling::parameters_file::FITTED_BY_ESTIMATE_PARAMETERS;
        use crate::cli::estimate_parameters::{OpenedCensuses, open_the_censuses};
        let (cohort, args, fitted, file, _sources) = a_deep_and_a_shallow_sample_fitted();
        let directory = cohort.directory.path();
        let section = file.misplacement.clone().expect("the deep sample has rows");
        assert_eq!(section.read_groups.len(), 2, "{section:#?}");
        assert!(section.read_groups.iter().all(|row| row.sample == "one"
            && row.fitted_by == FITTED_BY_ESTIMATE_PARAMETERS
            && row.foreign_share.is_none()));
        let mut planted = file.clone();
        for row in &mut planted
            .misplacement
            .as_mut()
            .expect("the section")
            .read_groups
        {
            row.foreign_share = Some(0.3);
            row.foreign_share_from = "floor".to_owned();
        }
        planted.validate().expect("the planted file is valid");

        let first_pass_under = |file: &ParametersFile, name: &str| {
            let emission = directory.join(name);
            let OpenedCensuses {
                cohort,
                segmentation,
                with_checksums,
                ..
            } = open_the_censuses(&args).expect("the censuses open");
            first_pass_over_the_psps(
                &file.to_toml(),
                &fitted,
                &emission,
                WhatTheStepWalks {
                    psps: cohort.paths(),
                    reference: with_checksums,
                    segmentation,
                    duplicated: Vec::new(),
                },
            )
            .expect("the first pass runs");
            read_samples(&emission, 2, &[0, 1]).expect("the emission file reads")
        };
        let without = first_pass_under(&file, "without.bin");
        let with = first_pass_under(&planted, "with.bin");
        assert!(!without.headers.is_empty(), "the first pass scored a site");
        assert_eq!(without.headers.len(), with.headers.len());
        assert_ne!(
            without.likelihoods[0], with.likelihoods[0],
            "the deep sample is scored with its s"
        );
        assert_eq!(
            without.likelihoods[1], with.likelihoods[1],
            "the shallow sample is scored from its own reads, every table absent"
        );
    }

    /// **The step hands back the parameters file with the rows the first pass fitted for the
    /// shallow sample** (`read_stray.md` §3.3), which calling reads its tables from, and each
    /// sample's row and lines of the segments file, in name order.
    #[test]
    fn the_step_hands_back_the_first_passs_rows_and_every_samples_lines() {
        use crate::calling::parameters_file::FITTED_BY_FIRST_PASS;
        use crate::cli::estimate_parameters::{OpenedCensuses, open_the_censuses};
        let (_cohort, args, fitted, file, _sources) = a_deep_and_a_shallow_sample_fitted();
        let OpenedCensuses {
            cohort: opened,
            segmentation,
            with_checksums,
            ..
        } = open_the_censuses(&args).expect("the censuses open");
        let psps = opened.paths().to_vec();
        let estimated = estimate_the_segments(
            &file.to_toml(),
            &fitted,
            WhatTheStepWalks {
                psps: &psps,
                reference: with_checksums,
                segmentation,
                duplicated: Vec::new(),
            },
        )
        .expect("the step runs");

        let section = estimated
            .file
            .misplacement
            .as_ref()
            .expect("the file handed back has the section");
        assert!(
            section
                .read_groups
                .iter()
                .any(|row| row.sample == "two" && row.fitted_by == FITTED_BY_FIRST_PASS),
            "{:#?}",
            section.read_groups
        );
        let rows: Vec<&str> = estimated.rows.iter().map(|it| &*it.sample).collect();
        let samples: Vec<&str> = (estimated.samples.iter())
            .map(|it| &*it.inbreeding.sample)
            .collect();
        assert_eq!(rows, ["one", "two"]);
        assert_eq!(samples, rows);
    }

    /// **A sample without a site is written and read back**: a tiny genome, or one without a
    /// two-allele SNP, gives its model nothing, and its line of the file must still hold numbers.
    #[test]
    fn a_sample_without_a_site_has_lines_that_read_back() {
        use crate::calling::parameters_file::tests::a_file_using_every_shape;
        use crate::fasta::{ContigEntry, ContigList};
        use crate::segment_detection::file::{self, CohortInFile, text_of};
        let directory = tempfile::tempdir().expect("a temporary directory");
        let (path, stats) = emissions_of(directory.path(), "none.bin", 1, &[]);
        let names = ["plant".to_owned()];
        let fit = fit_every_sample(&path, stats, &names, &a_file_using_every_shape())
            .expect("the file is fitted");
        let cohort = CohortInFile {
            duplications_looked_for: false,
            samples: vec![SampleInFile {
                duplicated: DuplicatedSegments::default(),
                inbreeding: fit.segments[0].clone(),
                switches_per_mb: fit.rows[0].expected_switches_per_mb,
                decided_share: fit.rows[0].decided_share,
            }],
        };
        let contigs = ContigList {
            entries: vec![ContigEntry {
                name: "chr1".to_owned(),
                length: 1_000,
                md5: None,
            }],
        };
        let text = text_of(7, &cohort, &contigs);
        let read = file::read(Path::new("it.tsv"), &text, 7, &names, &contigs)
            .unwrap_or_else(|error| panic!("{error}\n{text}"));
        assert_eq!(read, cohort);
    }

    /// **The first pass leaves a sample out where it carries a duplicated segment**: the site rows
    /// it writes, and the shallow samples' tables fitted in the same walk, take none of its reads
    /// there. (The fixture is too small for the tables themselves to show it.)
    #[test]
    fn the_first_pass_leaves_a_sample_out_in_its_duplicated_segments() {
        use crate::calling::local_inbreeding::emission_file::read_samples;
        use crate::cli::estimate_parameters::{OpenedCensuses, open_the_censuses};
        use crate::segment_detection::file::DuplicatedSegments;
        let (cohort, args, fitted, file, _sources) = a_deep_and_a_shallow_sample_fitted();
        // The sites at which each sample's reads tell its genotypes apart.
        let informative_sites = |duplicated: Vec<DuplicatedSegments>, name: &str| {
            let emission = cohort.directory.path().join(name);
            let OpenedCensuses {
                cohort: opened,
                segmentation,
                with_checksums,
                ..
            } = open_the_censuses(&args).expect("the censuses open");
            first_pass_over_the_psps(
                &file.to_toml(),
                &fitted,
                &emission,
                WhatTheStepWalks {
                    psps: opened.paths(),
                    reference: with_checksums,
                    segmentation,
                    duplicated,
                },
            )
            .expect("the first pass runs");
            let sites = read_samples(&emission, 2, &[0, 1]).expect("the emission file reads");
            [0, 1].map(|sample| {
                sites.likelihoods[sample]
                    .iter()
                    .filter(|[one, two, three]| one != two || two != three)
                    .count()
            })
        };
        let [deep, shallow] = informative_sites(Vec::new(), "all.bin");
        assert!(deep > 0 && shallow > 0, "{deep} {shallow}");
        let whole_contig =
            DuplicatedSegments::of_one(0, 1, crate::cli::test_fixtures::VARYING_CONTIG.1 as u64);
        let left_out = vec![DuplicatedSegments::default(), whole_contig];
        let [deep, shallow] = informative_sites(left_out, "left_out.bin");
        assert!(deep > 0);
        assert_eq!(shallow, 0);
    }
}
