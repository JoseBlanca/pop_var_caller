//! **Each sample's coefficient along its genome, as piecewise-constant segments**, and the
//! cohort-level file that hands them to calling (`doc/devel/ng/spec/local_autozygosity.md` §4.2,
//! §4.3).
//!
//! The file is text, one block a sample, so per-sample fits can write their blocks independently
//! and be concatenated:
//!
//! ```text
//! ##pvc-autozygosity-segments=1
//! ##parameters-digest=<16 hex digits>
//! ##psp-set-digest=<16 hex digits>
//! sample<TAB><name><TAB><genome-wide mixture><TAB><segment count>
//! <contig name><TAB><first position><TAB><coefficient>       (one line a segment)
//! ```
//!
//! A segment runs from its first position to the position before the next segment's first on
//! the same contig, and the last one to the contig's end. A locus before a contig's first segment
//! takes the first segment's value; a contig with no segment takes the sample's genome-wide
//! mixture.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

use super::model::{AutozygosityFit, ChromosomeSites, SampleAutozygosity};

/// The format line every segments file starts with.
const FORMAT_LINE: &str = "##pvc-autozygosity-segments=1";
const PARAMETERS_DIGEST_KEY: &str = "##parameters-digest=";
const PSP_SET_DIGEST_KEY: &str = "##psp-set-digest=";

/// **The step of the quantised autozygous probability, on the log-odds scale**, and the largest
/// log-odds kept (spec §4.2): 49 levels between −12 and +12. A step of 0.5 changes the odds by a
/// factor of 1.65, which keeps the heterozygote prior within about 1 Phred of the unquantised one
/// near `F = 0.99`.
const LOG_ODDS_STEP: f64 = 0.5;
const LARGEST_LOG_ODDS: f64 = 12.0;

/// **How many levels a site must differ from its segment's before it starts a new one** (spec
/// §4.2). At one level, every wiggle of a probability that hovers near a level's edge starts a
/// segment: 15,000 to 85,000 segments a sample on tomato2 (59 samples, 8 sites a kilobase). At
/// two, a segment's value is within one level (0.5 on the log-odds scale, a factor of 1.65 in the
/// odds) of every site it covers, plus the rounding.
pub const LEVELS_BEFORE_A_NEW_SEGMENT: i32 = 2;

/// The quantised level of an autozygous probability: an integer in `[−24, 24]`.
#[must_use]
pub fn level_of(probability: f64) -> i32 {
    let p = probability.clamp(1e-300, 1.0 - 1e-16);
    let log_odds = crate::float::ln(p / (1.0 - p)).clamp(-LARGEST_LOG_ODDS, LARGEST_LOG_ODDS);
    (log_odds / LOG_ODDS_STEP).round() as i32
}

/// The probability a level stands for.
#[must_use]
pub fn probability_of(level: i32) -> f64 {
    1.0 / (1.0 + crate::float::exp(-f64::from(level) * LOG_ODDS_STEP))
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
            // The level the current segment was started at, and the last site's position.
            let mut current: Option<(i32, u64)> = None;
            for (&position, &probability) in chromosome.positions.iter().zip(probabilities) {
                let level = level_of(probability);
                match current {
                    Some((segment_level, _))
                        if (level - segment_level).abs() < LEVELS_BEFORE_A_NEW_SEGMENT =>
                    {
                        current = Some((segment_level, position));
                    }
                    Some((_, previous_position)) => {
                        let start = previous_position + (position - previous_position).div_ceil(2);
                        segments.push((start, fit.coefficient_at(probability_of(level))));
                        current = Some((level, position));
                    }
                    None => {
                        segments.push((1, fit.coefficient_at(probability_of(level))));
                        current = Some((level, position));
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
        }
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

/// Errors reading a segments file, or matching it to a run.
#[derive(Debug, thiserror::Error)]
pub enum SegmentsFileError {
    #[error(
        "no autozygosity segments file at {path}: run the estimate step first \
         (PVC_AUTOZYGOSITY=estimate pvc call-from-psps ... --parameters <the same file>)"
    )]
    Missing { path: PathBuf },
    #[error("reading {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}, line {line}: {problem}")]
    Malformed {
        path: PathBuf,
        line: usize,
        problem: String,
    },
    #[error(
        "{path} was computed from {what} other than this run's (file {found:016x}, run {expected:016x}): \
         estimate the segments again for this run"
    )]
    Mismatch {
        path: PathBuf,
        what: &'static str,
        found: u64,
        expected: u64,
    },
    #[error("{path} holds no segments for sample {sample}, which this run calls")]
    SampleMissing { path: PathBuf, sample: String },
    #[error("{path}: contig {contig} is not in this run's reference")]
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
            "sample\t{}\t{:.6}\t{}\n",
            sample.sample,
            sample.genome_wide_mixture,
            sample.segment_count()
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
    if format != "1" {
        return Err(malformed(
            1,
            &format!("format {format}, and this build reads 1"),
        ));
    }
    for (key, what, expected_digest) in [
        (
            PARAMETERS_DIGEST_KEY,
            "a parameters file",
            expected.parameters,
        ),
        (PSP_SET_DIGEST_KEY, "a psp set", expected.psp_set),
    ] {
        let value = header(key)?;
        let found = u64::from_str_radix(&value, 16)
            .map_err(|_| malformed(0, &format!("{key} is not hexadecimal")))?;
        if found != expected_digest {
            return Err(SegmentsFileError::Mismatch {
                path: path.to_path_buf(),
                what,
                found,
                expected: expected_digest,
            });
        }
    }
    let mut by_name: HashMap<String, SampleSegments> = HashMap::new();
    let mut current: Option<(SampleSegments, usize)> = None;
    for (number, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.first() == Some(&"sample") {
            if let Some((done, remaining)) = current.take() {
                if remaining != 0 {
                    return Err(malformed(
                        number + 1,
                        "a block ends before its segment count",
                    ));
                }
                by_name.insert(done.sample.clone(), done);
            }
            let [_, name, mixture, count] = fields[..] else {
                return Err(malformed(number + 1, "a sample line has four fields"));
            };
            current = Some((
                SampleSegments {
                    sample: name.to_owned(),
                    genome_wide_mixture: mixture
                        .parse()
                        .map_err(|_| malformed(number + 1, "the mixture is not a number"))?,
                    by_contig: BTreeMap::new(),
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
        *remaining = remaining.saturating_sub(1);
    }
    if let Some((done, _)) = current.take() {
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
            non_autozygous_coefficient: 0.1,
            false_heterozygote_rate: 0.001,
            own_genotype_frequencies: [0.3, 0.4, 0.3],
            source: GenotypeFrequencySource::CohortFrequency,
            log_likelihood: 0.0,
            second_best_log_likelihood: 0.0,
            iterations: 1,
        }
    }

    #[test]
    fn levels_cover_the_probability_range_symmetrically() {
        assert_eq!(level_of(0.5), 0);
        assert_eq!(level_of(1.0), 24);
        assert_eq!(level_of(0.0), -24);
        assert!((probability_of(level_of(0.9)) - 0.9).abs() < 0.03);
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
        };
        let segments =
            SampleSegments::from_fit("plant", std::slice::from_ref(&chromosome), &result);
        assert_eq!(segments.segment_count(), 2);
        assert_eq!(segments.by_contig[&1][1].0, 250);
        assert!(segments.coefficient_at(1, 249) > 0.98);
        assert!(segments.coefficient_at(1, 250) < 0.11);
        assert!(segments.coefficient_at(1, 10) > 0.98);
        assert!((segments.coefficient_at(0, 10) - 0.545).abs() < 1e-9);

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

        let other = SegmentsFingerprint {
            parameters: 8,
            psp_set: 9,
        };
        assert!(matches!(
            read_segments_file(&path, other, &["plant".to_owned()], &index),
            Err(SegmentsFileError::Mismatch {
                what: "a parameters file",
                ..
            })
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
}
