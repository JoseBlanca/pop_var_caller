//! **Each sample's coefficient along its genome, as piecewise-constant segments**, and the
//! cohort-level file that hands them to calling (`doc/devel/ng/spec/local_autozygosity.md` §4.2,
//! §4.3).
//!
//! The file is text, one block a sample, so per-sample fits can write their blocks independently
//! and be concatenated:
//!
//! ```text
//! ##pvc-autozygosity-segments=3
//! ##parameters-digest=<16 hex digits>
//! ##psp-set-digest=<16 hex digits>
//! sample<TAB><name><TAB><genome-wide mixture><TAB><segment count><TAB><outcome>
//! <contig name><TAB><first position><TAB><coefficient>       (one line a segment)
//! ```
//!
//! A segment runs from its first position to the position before the next segment's first on
//! the same contig, and the last one to the contig's end. A locus before a contig's first segment
//! takes the first segment's value; a contig with no segment takes the sample's genome-wide
//! mixture. `<outcome>` is `segments`, `not_inbred`, `untrustworthy` or `declared` (spec §3.6):
//! only `segments` has segment lines; every other sample is called at the parameters file's
//! genome-wide value, and calling names the `untrustworthy` ones in its log (owner, 2026-12-14).

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use super::model::{AutozygosityFit, ChromosomeSites, SampleAutozygosity};

/// The outcome word of a sample whose coefficient the user declared: it takes the parameters
/// file's `[inbreeding]` value and was not evaluated.
pub const DECLARED: &str = "declared";
/// The outcome word of a sample with no inbred region: the parameters file's genome-wide
/// coefficient everywhere, as when the step is not run (owner, 2026-12-13).
pub const NOT_INBRED: &str = "not_inbred";
/// The outcome word of an inbred sample whose segments cannot be trusted: the parameters file's
/// genome-wide coefficient everywhere, the sample named in the log (owner, 2026-12-14).
pub const UNTRUSTWORTHY: &str = "untrustworthy";
/// The outcome word of a sample called with its segments.
pub const SEGMENTS: &str = "segments";

/// The format line every segments file starts with.
const FORMAT_LINE: &str = "##pvc-autozygosity-segments=3";
const PARAMETERS_DIGEST_KEY: &str = "##parameters-digest=";
const PSP_SET_DIGEST_KEY: &str = "##psp-set-digest=";

/// **How far a site's coefficient may move from its segment's before it starts a new segment**
/// (spec §4.2): by 0.05 in the coefficient itself, or by 0.25 in the heterozygote's penalty
/// `−ln(1 − F)`. The first bounds the homozygote terms of the prior, which move with `F`; the
/// second bounds the heterozygote term, which moves with `1 − F` and is what changes near
/// `F = 0.99` (0.25 is a factor of 1.28, about 1 Phred).
///
/// Cut on the autozygous probability's log-odds instead (steps of 0.5, a new segment at two
/// steps), the simulation's 10-sample cohort at 3x held 24,507 segments over 12 Mb, most of them
/// where the probability wandered between 0.001 and 0.05 in outbred samples — a change of under
/// 0.05 in the coefficient, which no genotype notices.
pub const LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT: f64 = 0.05;
/// See [`LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT`].
pub const LARGEST_PENALTY_CHANGE_IN_A_SEGMENT: f64 = 0.25;

/// Whether a site whose coefficient is `site` belongs in a new segment rather than the one whose
/// coefficient is `segment`.
#[must_use]
pub fn changes_the_prior(segment: f64, site: f64) -> bool {
    let penalty = |coefficient: f64| -crate::float::ln(1.0 - coefficient);
    (site - segment).abs() >= LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT
        || (penalty(site) - penalty(segment)).abs() >= LARGEST_PENALTY_CHANGE_IN_A_SEGMENT
}

/// **One sample's segments.**
#[derive(Debug, Clone, PartialEq)]
pub struct SampleSegments {
    /// The sample's name.
    pub sample: String,
    /// What a contig with no segment takes: the coefficient at the sample's realised autozygous
    /// share.
    pub genome_wide_mixture: f64,
    /// Per contig index: (first position, coefficient), in increasing position.
    pub by_contig: BTreeMap<u32, Vec<(u64, f64)>>,
    /// What the per-sample decision found (spec §3.6): `segments`, `not_inbred`, `untrustworthy`
    /// or `declared`.
    pub outcome: String,
}

impl SampleSegments {
    /// **Cut a fitted sample's per-site probabilities into segments** (spec §4.2): sites whose
    /// quantised level is the same as the previous site's extend the segment; a new level starts a
    /// segment halfway between the two sites.
    #[must_use]
    pub fn from_fit(
        sample: &str,
        chromosomes: &[ChromosomeSites],
        result: &SampleAutozygosity,
    ) -> Self {
        let fit: &AutozygosityFit = &result.fit;
        let mut by_contig = BTreeMap::new();
        for (chromosome, probabilities) in chromosomes
            .iter()
            .zip(&result.leave_one_out_autozygous_probability)
        {
            let mut segments: Vec<(u64, f64)> = Vec::new();
            // The current segment's coefficient, and the last site's position.
            let mut current: Option<(f64, u64)> = None;
            for (&position, &probability) in chromosome.positions.iter().zip(probabilities) {
                let coefficient = fit.coefficient_at(probability);
                match current {
                    Some((segment_coefficient, _))
                        if !changes_the_prior(segment_coefficient, coefficient) =>
                    {
                        current = Some((segment_coefficient, position));
                    }
                    Some((_, previous_position)) => {
                        let start = previous_position + (position - previous_position).div_ceil(2);
                        segments.push((start, coefficient));
                        current = Some((coefficient, position));
                    }
                    None => {
                        segments.push((1, coefficient));
                        current = Some((coefficient, position));
                    }
                }
            }
            if !segments.is_empty() {
                by_contig.insert(chromosome.contig, segments);
            }
        }
        Self {
            sample: sample.to_owned(),
            genome_wide_mixture: fit.coefficient_at(result.realised_autozygous_share),
            by_contig,
            outcome: SEGMENTS.to_owned(),
        }
    }

    /// **A sample with no segments** (spec §3.6): `outcome` is [`NOT_INBRED`], [`UNTRUSTWORTHY`] or
    /// [`DECLARED`].
    #[must_use]
    pub fn without_segments(sample: &str, outcome: &str) -> Self {
        Self {
            sample: sample.to_owned(),
            genome_wide_mixture: 0.0,
            by_contig: BTreeMap::new(),
            outcome: outcome.to_owned(),
        }
    }

    /// Whether calling uses the parameters file's declared coefficient for this sample.
    #[must_use]
    pub fn is_declared(&self) -> bool {
        self.outcome == DECLARED
    }

    /// Whether the decision found no inbred region in the sample.
    #[must_use]
    pub fn is_not_inbred(&self) -> bool {
        self.outcome == NOT_INBRED
    }

    /// Whether the sample is inbred and its segments could not be trusted.
    #[must_use]
    pub fn is_untrustworthy(&self) -> bool {
        self.outcome == UNTRUSTWORTHY
    }

    /// The coefficient at `position` of contig `contig`.
    #[must_use]
    pub fn coefficient_at(&self, contig: u32, position: u64) -> f64 {
        match self.by_contig.get(&contig) {
            None => self.genome_wide_mixture,
            Some(segments) => {
                let after = segments.partition_point(|&(start, _)| start <= position);
                segments[after.saturating_sub(1)].1
            }
        }
    }

    /// How many segments the sample holds.
    #[must_use]
    pub fn segment_count(&self) -> usize {
        self.by_contig.values().map(Vec::len).sum()
    }
}

/// **The fingerprints a segments file is computed from**, compared by calling before it reads a
/// segment (spec §4.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SegmentsFingerprint {
    /// Of the parameters file, without its `[autozygosity]` section.
    pub parameters: u64,
    /// Of the psps: each sample's name, in the run's order, and its file's footer.
    pub psp_set: u64,
}

/// **The two ways on from a segments file calling cannot use**, which every refusal below ends
/// with: the reader has a calling run that stopped, and needs to know what to type next.
const WAYS_ON: &str = "run `pvc estimate-parameters` again for this run's psps, which writes the \
     parameters file and its segments together; or give --no-inbreeding-segments to call with \
     each sample's genome-wide inbreeding coefficient";

/// Errors reading a segments file, or matching it to a run.
#[derive(Debug, thiserror::Error)]
pub enum SegmentsFileError {
    #[error(
        "no inbreeding-segments file at {path}: the parameters file says its segments were \
         estimated, and `pvc estimate-parameters` wrote them to this file, beside it. Put the two \
         files in one directory, or run `pvc estimate-parameters` again; or give \
         --no-inbreeding-segments to call with each sample's genome-wide inbreeding coefficient"
    )]
    Missing { path: PathBuf },
    #[error("reading {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error(
        "{path}, line {line}: {problem}. The file is not as `pvc estimate-parameters` wrote it: \
         {WAYS_ON}"
    )]
    Malformed {
        path: PathBuf,
        line: usize,
        problem: String,
    },
    /// The parameters file the run was given is not the one the segments were estimated under.
    #[error(
        "the inbreeding segments in {path} were estimated under other numbers than this run's \
         parameters file holds (digest {found:016x} in the segments file, {expected:016x} for the \
         parameters file): the parameters file was edited or replaced after `pvc \
         estimate-parameters` wrote the two files, or they were written by another build of pvc. \
         Segments hold only for the numbers they were estimated under. To call with the \
         parameters file as it is now, give --no-inbreeding-segments: every sample is then called \
         with its genome-wide inbreeding coefficient. Or run `pvc estimate-parameters` again, \
         which writes both files anew and keeps no edit"
    )]
    OtherParameters {
        path: PathBuf,
        found: u64,
        expected: u64,
    },
    /// The psps the run was given are not the ones the segments were estimated from.
    #[error(
        "the inbreeding segments in {path} were estimated from other psps than this run's \
         (digest {found:016x} in the segments file, {expected:016x} for this run's psps): a psp \
         was written again, added or left out since `pvc estimate-parameters` ran. Either \
         {WAYS_ON}"
    )]
    OtherPsps {
        path: PathBuf,
        found: u64,
        expected: u64,
    },
    #[error(
        "{path} holds no segments for sample {sample}, which this run calls. The file is not as \
         `pvc estimate-parameters` wrote it: {WAYS_ON}"
    )]
    SampleMissing { path: PathBuf, sample: String },
    #[error(
        "{path}: contig {contig} is not in this run's reference. The file is not as `pvc \
         estimate-parameters` wrote it for this reference: {WAYS_ON}"
    )]
    UnknownContig { path: PathBuf, contig: String },
}

/// The file's text: the header, then each sample's block.
#[must_use]
pub fn segments_file_text(
    fingerprint: SegmentsFingerprint,
    samples: &[SampleSegments],
    contig_names: &[String],
) -> String {
    let mut text = format!(
        "{FORMAT_LINE}\n{PARAMETERS_DIGEST_KEY}{:016x}\n{PSP_SET_DIGEST_KEY}{:016x}\n",
        fingerprint.parameters, fingerprint.psp_set
    );
    for sample in samples {
        text.push_str(&format!(
            "sample\t{}\t{:.6}\t{}\t{}\n",
            sample.sample,
            sample.genome_wide_mixture,
            sample.segment_count(),
            sample.outcome
        ));
        for (contig, segments) in &sample.by_contig {
            for (start, coefficient) in segments {
                text.push_str(&format!(
                    "{}\t{start}\t{coefficient:.6}\n",
                    contig_names[*contig as usize]
                ));
            }
        }
    }
    text
}

/// **Read a segments file, refusing one that does not match the run** (spec §4.3): a missing
/// file, another parameters file or psp set, a sample of the run with no block, or a contig the
/// reference does not have. Returns one entry per `run_samples`, in that order.
///
/// # Errors
///
/// Every refusal above, and any read error.
pub fn read_segments_file(
    path: &Path,
    expected: SegmentsFingerprint,
    run_samples: &[String],
    contig_index_of: &HashMap<String, u32>,
) -> Result<Vec<SampleSegments>, SegmentsFileError> {
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            return Err(SegmentsFileError::Missing {
                path: path.to_path_buf(),
            });
        }
        Err(source) => {
            return Err(SegmentsFileError::Io {
                path: path.to_path_buf(),
                source,
            });
        }
    };
    let malformed = |line: usize, problem: &str| SegmentsFileError::Malformed {
        path: path.to_path_buf(),
        line,
        problem: problem.to_owned(),
    };
    let mut lines = text.lines().enumerate();
    let mut header = |key: &str| -> Result<String, SegmentsFileError> {
        let (number, line) = lines
            .next()
            .ok_or_else(|| malformed(0, "the file ends inside its header"))?;
        line.strip_prefix(key)
            .map(str::to_owned)
            .ok_or_else(|| malformed(number + 1, &format!("expected a line starting {key}")))
    };
    let format = header("##pvc-autozygosity-segments=")?;
    if format != "3" {
        return Err(malformed(
            1,
            &format!("format {format}, and this build reads 3"),
        ));
    }
    for (key, expected_digest, is_the_parameters) in [
        (PARAMETERS_DIGEST_KEY, expected.parameters, true),
        (PSP_SET_DIGEST_KEY, expected.psp_set, false),
    ] {
        let value = header(key)?;
        let found = u64::from_str_radix(&value, 16)
            .map_err(|_| malformed(0, &format!("{key} is not hexadecimal")))?;
        if found != expected_digest {
            let path = path.to_path_buf();
            return Err(if is_the_parameters {
                SegmentsFileError::OtherParameters {
                    path,
                    found,
                    expected: expected_digest,
                }
            } else {
                SegmentsFileError::OtherPsps {
                    path,
                    found,
                    expected: expected_digest,
                }
            });
        }
    }
    let mut by_name: HashMap<String, SampleSegments> = HashMap::new();
    let mut current: Option<(SampleSegments, usize)> = None;
    for (number, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        // A segment line has three fields and a sample line five, so a contig that is itself named
        // `sample` is still read as a segment.
        if fields.first() == Some(&"sample") && fields.len() != 3 {
            if let Some((done, remaining)) = current.take() {
                if remaining != 0 {
                    return Err(malformed(
                        number + 1,
                        "a block ends before its segment count",
                    ));
                }
                if by_name.contains_key(&done.sample) {
                    return Err(malformed(
                        number + 1,
                        &format!("a second block for the sample {:?}", done.sample),
                    ));
                }
                by_name.insert(done.sample.clone(), done);
            }
            let [_, name, mixture, count, outcome] = fields[..] else {
                return Err(malformed(number + 1, "a sample line has five fields"));
            };
            let mixture: f64 = mixture
                .parse()
                .map_err(|_| malformed(number + 1, "the mixture is not a number"))?;
            // Calling takes the mixture as a coefficient wherever the sample has no segment, so it
            // is held to a coefficient's range, as a segment's is (`NaN` parses).
            if !(0.0..1.0).contains(&mixture) {
                return Err(malformed(number + 1, "a mixture outside [0, 1)"));
            }
            if ![SEGMENTS, DECLARED, NOT_INBRED, UNTRUSTWORTHY].contains(&outcome) {
                return Err(malformed(
                    number + 1,
                    &format!("the outcome {outcome:?} is not one this build writes"),
                ));
            }
            current = Some((
                SampleSegments {
                    sample: name.to_owned(),
                    genome_wide_mixture: mixture,
                    by_contig: BTreeMap::new(),
                    outcome: outcome.to_owned(),
                },
                count
                    .parse()
                    .map_err(|_| malformed(number + 1, "the segment count is not a number"))?,
            ));
            continue;
        }
        let Some((segments, remaining)) = current.as_mut() else {
            return Err(malformed(number + 1, "a segment before any sample line"));
        };
        let [contig, start, coefficient] = fields[..] else {
            return Err(malformed(number + 1, "a segment line has three fields"));
        };
        let contig_index =
            *contig_index_of
                .get(contig)
                .ok_or_else(|| SegmentsFileError::UnknownContig {
                    path: path.to_path_buf(),
                    contig: contig.to_owned(),
                })?;
        let start: u64 = start
            .parse()
            .map_err(|_| malformed(number + 1, "the start is not a position"))?;
        let coefficient: f64 = coefficient
            .parse()
            .map_err(|_| malformed(number + 1, "the coefficient is not a number"))?;
        if !(0.0..1.0).contains(&coefficient) {
            return Err(malformed(number + 1, "a coefficient outside [0, 1)"));
        }
        let list = segments.by_contig.entry(contig_index).or_default();
        if list.last().is_some_and(|&(previous, _)| previous >= start) {
            return Err(malformed(number + 1, "segments out of order"));
        }
        list.push((start, coefficient));
        *remaining = remaining
            .checked_sub(1)
            .ok_or_else(|| malformed(number + 1, "a block holds more segments than its count"))?;
    }
    if let Some((done, remaining)) = current.take() {
        let last_line = text.lines().count();
        if remaining != 0 {
            return Err(malformed(
                last_line,
                "the last block ends before its segment count",
            ));
        }
        if by_name.contains_key(&done.sample) {
            return Err(malformed(
                last_line,
                &format!("a second block for the sample {:?}", done.sample),
            ));
        }
        by_name.insert(done.sample.clone(), done);
    }
    run_samples
        .iter()
        .map(|sample| {
            by_name
                .remove(sample)
                .ok_or_else(|| SegmentsFileError::SampleMissing {
                    path: path.to_path_buf(),
                    sample: sample.clone(),
                })
        })
        .collect()
}

/// **Where a run's segments file sits**: beside its parameters file, named after it.
#[must_use]
pub fn segments_path_beside(parameters: &Path) -> PathBuf {
    let mut name = parameters
        .file_name()
        .map(|name| name.to_os_string())
        .unwrap_or_default();
    name.push(".autozygosity_segments.tsv");
    parameters.with_file_name(name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::local_inbreeding::model::GenotypeFrequencySource;

    fn fit() -> AutozygosityFit {
        AutozygosityFit {
            autozygous_segment_bp: 1e6,
            non_autozygous_segment_bp: 1e5,
            cluster_bp: 2e3,
            cluster_gap_bp: 1e6,
            false_heterozygote_rate: 0.001,
            own_genotype_frequencies: [0.3, 0.4, 0.3],
            source: GenotypeFrequencySource::CohortFrequency,
            log_likelihood: 0.0,
            second_best_log_likelihood: 0.0,
            iterations: 1,
        }
    }

    #[test]
    fn a_new_segment_starts_where_the_prior_changes_materially() {
        // Low coefficients: the coefficient's own change decides.
        assert!(!changes_the_prior(0.13, 0.17));
        assert!(changes_the_prior(0.13, 0.19));
        // Near the cap: the heterozygote's penalty decides, 0.98 to 0.99 is a factor of two.
        assert!(changes_the_prior(0.98, 0.99));
        assert!(!changes_the_prior(0.989, 0.99));
    }

    /// **Segments start halfway between sites that change level, and a lookup reads the segment
    /// holding the position**; the file's text reads back to the same segments.
    #[test]
    fn segments_are_cut_between_sites_and_survive_the_file() {
        let chromosome = ChromosomeSites {
            contig: 1,
            positions: vec![100, 200, 300, 400],
            frequencies: vec![0.5; 4],
            likelihoods: vec![[1.0; 3]; 4],
        };
        let result = SampleAutozygosity {
            fit: fit(),
            leave_one_out_autozygous_probability: vec![vec![0.999_999, 0.999_999, 0.001, 0.001]],
            start_traces: Vec::new(),
            realised_autozygous_share: 0.5,
            realised_cluster_share: 0.0,
            log_likelihood_over_all_sites: 0.0,
            decided_share: 1.0,
            expected_switches_per_mb: 0.0,
            sites_per_mb: 1_000.0,
        };
        let segments =
            SampleSegments::from_fit("plant", std::slice::from_ref(&chromosome), &result);
        assert_eq!(segments.segment_count(), 2);
        assert_eq!(segments.by_contig[&1][1].0, 250);
        assert!(segments.coefficient_at(1, 249) > 0.98);
        assert!(segments.coefficient_at(1, 250) < 0.11);
        assert!(segments.coefficient_at(1, 10) > 0.98);
        assert!((segments.coefficient_at(0, 10) - 0.495).abs() < 1e-9);

        let fingerprint = SegmentsFingerprint {
            parameters: 7,
            psp_set: 9,
        };
        let names = vec!["chr0".to_owned(), "chr1".to_owned()];
        let text = segments_file_text(fingerprint, std::slice::from_ref(&segments), &names);
        let dir = tempfile::tempdir().expect("a directory");
        let path = dir.path().join("p.toml.autozygosity_segments.tsv");
        std::fs::write(&path, text).expect("written");
        let index: HashMap<String, u32> = [("chr0".to_owned(), 0), ("chr1".to_owned(), 1)].into();
        let read = read_segments_file(&path, fingerprint, &["plant".to_owned()], &index)
            .expect("read back");
        assert_eq!(read[0].segment_count(), 2);
        assert_eq!(read[0].by_contig[&1][1].0, 250);
        // The coefficient of a contig with no segment comes back too, to the six decimals
        // the file is written with.
        assert!((read[0].genome_wide_mixture - 0.495).abs() < 1e-6);
        assert!((read[0].coefficient_at(0, 10) - 0.495).abs() < 1e-6);

        let other = SegmentsFingerprint {
            parameters: 8,
            psp_set: 9,
        };
        assert!(matches!(
            read_segments_file(&path, other, &["plant".to_owned()], &index),
            Err(SegmentsFileError::OtherParameters { .. })
        ));
        assert!(matches!(
            read_segments_file(&path, fingerprint, &["other".to_owned()], &index),
            Err(SegmentsFileError::SampleMissing { .. })
        ));
        assert!(matches!(
            read_segments_file(&dir.path().join("absent"), fingerprint, &[], &index),
            Err(SegmentsFileError::Missing { .. })
        ));
    }

    fn written_segments_file(dir: &Path, body: &str) -> PathBuf {
        let path = dir.join("p.toml.autozygosity_segments.tsv");
        let text = format!(
            "{FORMAT_LINE}\n{PARAMETERS_DIGEST_KEY}{:016x}\n{PSP_SET_DIGEST_KEY}{:016x}\n{body}",
            7, 9
        );
        std::fs::write(&path, text).expect("written");
        path
    }

    fn fingerprint_7_9() -> SegmentsFingerprint {
        SegmentsFingerprint {
            parameters: 7,
            psp_set: 9,
        }
    }

    /// **Every refusal of a segments file names both ways on**: running `estimate-parameters`
    /// again, and the flag that calls without segments. The reader has a calling run that
    /// stopped. Until the review of 2026-12-25 only the missing file's refusal named the flag:
    /// a parameters file edited by hand, which the user guide tells the user to do
    /// (`doc/user/parameters.md`, "Changing a value"), was answered with "run `pvc
    /// estimate-parameters` again", which writes the file anew and loses the edit.
    #[test]
    fn every_refusal_names_both_ways_on() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        let plant = ["plant".to_owned()];
        let good = "sample\tplant\t0.5\t1\tsegments\nchr1\t1\t0.9\n";
        let refusal = |body: &str, expected: SegmentsFingerprint, samples: &[String]| {
            let path = written_segments_file(dir.path(), body);
            read_segments_file(&path, expected, samples, &index)
                .expect_err("refused")
                .to_string()
        };
        let other_parameters = refusal(
            good,
            SegmentsFingerprint {
                parameters: 8,
                psp_set: 9,
            },
            &plant,
        );
        assert!(
            other_parameters.contains("edited") && other_parameters.contains("keeps no edit"),
            "{other_parameters}"
        );
        let other_psps = refusal(
            good,
            SegmentsFingerprint {
                parameters: 7,
                psp_set: 10,
            },
            &plant,
        );
        assert!(other_psps.contains("other psps"), "{other_psps}");
        let refusals = [
            other_parameters,
            other_psps,
            // A block cut short, a sample with no block, a contig the reference lacks.
            refusal(
                "sample\tplant\t0.5\t3\tsegments\nchr1\t1\t0.9\n",
                fingerprint_7_9(),
                &plant,
            ),
            refusal(good, fingerprint_7_9(), &["another".to_owned()]),
            refusal(
                "sample\tplant\t0.5\t1\tsegments\nchr9\t1\t0.9\n",
                fingerprint_7_9(),
                &plant,
            ),
            read_segments_file(
                &dir.path().join("absent"),
                fingerprint_7_9(),
                &plant,
                &index,
            )
            .expect_err("refused")
            .to_string(),
        ];
        for refused in refusals {
            for way_on in ["pvc estimate-parameters", "--no-inbreeding-segments"] {
                assert!(
                    refused.contains(way_on),
                    "{way_on:?} is missing from: {refused}"
                );
            }
        }
    }

    /// **A genome-wide mixture that is not a coefficient is refused**, as a segment's is. Today `NaN`
    /// (which `str::parse::<f64>` accepts) and `1.5` are read, and the first locus on a contig where
    /// the sample has no segment panics in `LocalInbreeding::coefficient`'s
    /// `InbreedingF::try_new(..).expect(..)`, mid-calling.
    #[test]
    fn a_mixture_outside_zero_to_one_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr0".to_owned(), 0), ("chr1".to_owned(), 1)].into();
        for mixture in ["NaN", "1.5", "-0.1"] {
            let path = written_segments_file(
                dir.path(),
                &format!("sample\tplant\t{mixture}\t1\tsegments\nchr1\t1\t0.5\n"),
            );
            assert!(
                matches!(
                    read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
                    Err(SegmentsFileError::Malformed { .. })
                ),
                "mixture {mixture} was accepted"
            );
        }
    }

    /// **The last block is held to its segment count, as every other block is.** Today a block that
    /// ends early is refused only when another sample line follows it.
    #[test]
    fn the_last_block_is_held_to_its_segment_count() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        let path = written_segments_file(
            dir.path(),
            "sample\tplant\t0.5\t3\tsegments\nchr1\t1\t0.9\n",
        );
        assert!(matches!(
            read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
            Err(SegmentsFileError::Malformed { .. })
        ));
    }

    /// **An outcome word this build does not write is refused.** Today `not-inbred` (a hyphen) is read
    /// as a `segments` sample with no segments: the sample is called at its mixture, 0 here,
    /// everywhere, instead of at its genome-wide coefficient.
    #[test]
    fn an_unknown_outcome_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = HashMap::new();
        let path = written_segments_file(dir.path(), "sample\tplant\t0.000000\t0\tnot-inbred\n");
        assert!(matches!(
            read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
            Err(SegmentsFileError::Malformed { .. })
        ));
    }

    /// **A sample written as `untrustworthy` is read, not refused** (spec §5: "An
    /// `untrustworthy` sample in the file is not a refusal"), and comes back with that outcome,
    /// no segment and its mixture, which is what lets calling name it in its log and call it at
    /// its genome-wide coefficient.
    #[test]
    fn an_untrustworthy_sample_is_read_and_is_not_a_refusal() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = HashMap::new();
        let path = written_segments_file(
            dir.path(),
            &format!("sample\tplant\t0.250000\t0\t{UNTRUSTWORTHY}\n"),
        );
        let read = read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index)
            .expect("an untrustworthy sample is no refusal");
        assert_eq!(read.len(), 1);
        assert!(read[0].is_untrustworthy());
        assert_eq!(read[0].segment_count(), 0);
    }

    /// **A contig named `sample` is read as a segment.** Its line has three fields; a sample line
    /// has five.
    #[test]
    fn a_contig_named_sample_is_a_segment_line() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("sample".to_owned(), 0)].into();
        let path = written_segments_file(
            dir.path(),
            "sample\tplant\t0.5\t2\tsegments\nsample\t1\t0.9\nsample\t500\t0.1\n",
        );
        let read = read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index)
            .expect("a contig may have any name");
        assert_eq!(read[0].segment_count(), 2);
    }

    /// **A block with more segment lines than its count is refused**, as one with fewer is: the
    /// count is the file's own check that no line was lost or added.
    #[test]
    fn a_block_longer_than_its_segment_count_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        let path = written_segments_file(
            dir.path(),
            "sample\tplant\t0.5\t1\tsegments\nchr1\t1\t0.9\nchr1\t500\t0.1\n",
        );
        assert!(matches!(
            read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
            Err(SegmentsFileError::Malformed { .. })
        ));
    }

    /// **Two blocks for one sample are refused.** The second used to replace the first without a
    /// word, so which coefficients the sample was called at depended on the order of the blocks.
    #[test]
    fn a_second_block_for_a_sample_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        for text in [
            "sample\tplant\t0.5\t1\tsegments\nchr1\t1\t0.9\nsample\tplant\t0.2\t0\tnot_inbred\n",
            "sample\tplant\t0.5\t0\tnot_inbred\nsample\tplant\t0.2\t0\tnot_inbred\n\
             sample\tother\t0.2\t0\tnot_inbred\n",
        ] {
            let path = written_segments_file(dir.path(), text);
            assert!(matches!(
                read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
                Err(SegmentsFileError::Malformed { .. })
            ));
        }
    }

    // Tests added by the review of the tests of 2026-12-25: each fails under one deliberate
    // wrong change that no test noticed
    // (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`).

    /// **Each position belongs to the nearer of the two sites a segment changes between, and a
    /// chromosome's first segment begins at its first base.** Sites at 200 and 301 change
    /// level: position 250 is 50 bases from the first and 51 from the second, so the new
    /// segment begins at 251.
    #[test]
    fn a_segment_begins_at_the_first_position_nearer_its_own_site() {
        let chromosome = ChromosomeSites {
            contig: 0,
            positions: vec![100, 200, 301],
            frequencies: vec![0.5; 3],
            likelihoods: vec![[1.0; 3]; 3],
        };
        let result = SampleAutozygosity {
            fit: fit(),
            leave_one_out_autozygous_probability: vec![vec![0.999_999, 0.999_999, 0.001]],
            start_traces: Vec::new(),
            realised_autozygous_share: 0.5,
            realised_cluster_share: 0.0,
            log_likelihood_over_all_sites: 0.0,
            decided_share: 1.0,
            expected_switches_per_mb: 0.0,
            sites_per_mb: 1_000.0,
        };
        let segments = SampleSegments::from_fit("plant", &[chromosome], &result);
        let starts: Vec<u64> = segments.by_contig[&0]
            .iter()
            .map(|&(start, _)| start)
            .collect();
        assert_eq!(starts, [1, 251]);
    }

    /// **A file of another format is refused**: this build reads format 3, and a file of
    /// format 2 or 4 holds other columns under the same names.
    #[test]
    fn a_file_of_another_format_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        for format in ["2", "4", "30"] {
            let path = dir.path().join("p.toml.autozygosity_segments.tsv");
            let text = format!(
                "##pvc-autozygosity-segments={format}\n{PARAMETERS_DIGEST_KEY}{:016x}\n\
                 {PSP_SET_DIGEST_KEY}{:016x}\nsample\tplant\t0.5\t1\tsegments\nchr1\t1\t0.9\n",
                7, 9
            );
            std::fs::write(&path, text).expect("written");
            assert!(
                matches!(
                    read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
                    Err(SegmentsFileError::Malformed { line: 1, .. })
                ),
                "format {format} was read"
            );
        }
    }

    /// **A block that ends before its segment count is refused where another sample's block
    /// follows it**, as the last block is
    /// ([`the_last_block_is_held_to_its_segment_count`]): `plant` says two segments and has one.
    #[test]
    fn a_block_cut_short_by_the_next_sample_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        let path = written_segments_file(
            dir.path(),
            "sample\tplant\t0.5\t2\tsegments\nchr1\t1\t0.9\n\
             sample\tother\t0.2\t0\tnot_inbred\n",
        );
        assert!(matches!(
            read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
            Err(SegmentsFileError::Malformed { line: 6, .. })
        ));
    }

    /// **A segment's coefficient outside `[0, 1)` is refused**, 1 itself included: the genotype
    /// prior has no value at a coefficient of 1, and calling would stop at the first locus
    /// inside such a segment.
    #[test]
    fn a_segment_coefficient_outside_zero_to_one_is_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        for coefficient in ["1.000000", "1.5", "-0.1", "NaN"] {
            let path = written_segments_file(
                dir.path(),
                &format!("sample\tplant\t0.5\t1\tsegments\nchr1\t1\t{coefficient}\n"),
            );
            assert!(
                matches!(
                    read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
                    Err(SegmentsFileError::Malformed { line: 5, .. })
                ),
                "coefficient {coefficient} was read"
            );
        }
        let path = written_segments_file(
            dir.path(),
            "sample\tplant\t0.5\t1\tsegments\nchr1\t1\t0.000000\n",
        );
        read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index)
            .expect("a coefficient of 0 is one");
    }

    /// **Two segments of a chromosome that begin at the same position are refused**, as two out
    /// of order are: a lookup would read one of them and nothing says which.
    #[test]
    fn two_segments_that_begin_at_one_position_are_refused() {
        let dir = tempfile::tempdir().expect("a directory");
        let index: HashMap<String, u32> = [("chr1".to_owned(), 1)].into();
        for second in [500, 499] {
            let path = written_segments_file(
                dir.path(),
                &format!("sample\tplant\t0.5\t2\tsegments\nchr1\t500\t0.9\nchr1\t{second}\t0.1\n"),
            );
            assert!(
                matches!(
                    read_segments_file(&path, fingerprint_7_9(), &["plant".to_owned()], &index),
                    Err(SegmentsFileError::Malformed { line: 6, .. })
                ),
                "a second segment at {second} was read"
            );
        }
    }
}
