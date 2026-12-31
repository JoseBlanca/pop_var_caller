//! **The segments file**: what `detect-segments` writes for a cohort, and what the fits and the
//! calling read (`doc/devel/ng/spec/segments_file.md`).
//!
//! Text, tab-separated:
//!
//! ```text
//! ##pvc-segments=1
//! ##psp-set-digest=<16 hex digits>
//! sample      <name> <outcome> <inbreeding> <switches a Mb> <share decided> <duplicated bases> <n duplicated> <n inbreeding>
//! duplicated  <name> <contig> <first> <last> <copies> <probability>
//! inbreeding  <name> <contig> <first> <coefficient>
//! ```
//!
//! Positions are 1-based and both ends are inside. An `inbreeding` line holds from its position to
//! the next one's on the contig, or to the contig's end. The two counts are there so that a file cut
//! short is refused and not read as a sample with fewer segments.
//!
//! **`<outcome>` says how the sample is called**: `segments`, with the coefficients that follow; any
//! other, at the parameters file's genome-wide coefficient. Its duplicated segments count whatever
//! the outcome.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use super::SampleSegments;
use crate::calling::local_inbreeding::segments::{
    NOT_INBRED, SEGMENTS, SampleSegments as InbreedingAlongGenome, UNTRUSTWORTHY,
};

const FORMAT_KEY: &str = "##pvc-segments=";
const FORMAT: &str = "1";
const DIGEST_KEY: &str = "##psp-set-digest=";
/// The outcome of every sample of a cohort too small to look for segments in.
pub const TOO_FEW_SAMPLES: &str = "too_few_samples";

/// A duplicated segment as the file holds it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DuplicatedSegment {
    /// 1-based, both ends inside.
    pub first: u64,
    pub last: u64,
    pub copies: f64,
    pub probability: f64,
}

/// One sample's duplicated segments, by contig index, each contig's in increasing position and
/// apart from one another.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DuplicatedSegments {
    by_contig: BTreeMap<u32, Vec<DuplicatedSegment>>,
}

impl DuplicatedSegments {
    /// The segments given with their contig's index, each contig's in increasing position and
    /// apart from one another.
    #[must_use]
    pub fn from_segments(segments: impl IntoIterator<Item = (u32, DuplicatedSegment)>) -> Self {
        let mut by_contig: BTreeMap<u32, Vec<DuplicatedSegment>> = BTreeMap::new();
        for (contig, segment) in segments {
            by_contig.entry(contig).or_default().push(segment);
        }
        Self { by_contig }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.by_contig.is_empty()
    }

    /// **Whether any base from `first` to `last` is in a duplicated segment.**
    #[must_use]
    pub fn touch(&self, contig: u32, first: u64, last: u64) -> bool {
        self.by_contig.get(&contig).is_some_and(|segments| {
            let next = segments.partition_point(|segment| segment.last < first);
            segments
                .get(next)
                .is_some_and(|segment| segment.first <= last)
        })
    }

    /// **Whether one duplicated segment holds every base from `first` to `last`.**
    #[must_use]
    pub fn hold(&self, contig: u32, first: u64, last: u64) -> bool {
        self.by_contig.get(&contig).is_some_and(|segments| {
            let next = segments.partition_point(|segment| segment.last < first);
            segments
                .get(next)
                .is_some_and(|segment| segment.first <= first && last <= segment.last)
        })
    }

    /// The bases from `first` to `last` of one contig, for the tests of what reads them.
    #[cfg(test)]
    pub(crate) fn of_one(contig: u32, first: u64, last: u64) -> Self {
        let segment = DuplicatedSegment {
            first,
            last,
            copies: 4.0,
            probability: 1.0,
        };
        Self {
            by_contig: BTreeMap::from([(contig, vec![segment])]),
        }
    }

    /// The segments, with their contig's index.
    pub fn iter(&self) -> impl Iterator<Item = (u32, &DuplicatedSegment)> {
        self.by_contig
            .iter()
            .flat_map(|(&contig, segments)| segments.iter().map(move |it| (contig, it)))
    }
}

/// One sample's lines.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleInFile {
    pub duplicated: DuplicatedSegments,
    /// In the form calling takes; its `sample` is the sample's name.
    pub inbreeding: InbreedingAlongGenome,
    pub switches_per_mb: f64,
    pub decided_share: f64,
}

impl SampleInFile {
    /// What the detection found in a sample.
    #[must_use]
    pub fn found(found: &SampleSegments) -> Self {
        let mut duplicated = DuplicatedSegments::default();
        for one in &found.duplicated {
            duplicated
                .by_contig
                .entry(one.contig.get())
                .or_default()
                .push(DuplicatedSegment {
                    first: one.first,
                    last: one.last,
                    copies: one.copies,
                    probability: one.probability,
                });
        }
        let outcome = if found.inbred.is_empty() {
            NOT_INBRED
        } else if found.inbred_segments_are_trusted() {
            SEGMENTS
        } else {
            UNTRUSTWORTHY
        };
        let mut by_contig: BTreeMap<u32, Vec<(u64, f64)>> = BTreeMap::new();
        if outcome == SEGMENTS {
            for one in &found.coefficients {
                by_contig
                    .entry(one.contig.get())
                    .or_default()
                    .push((one.first, one.coefficient));
            }
        }
        Self {
            duplicated,
            inbreeding: InbreedingAlongGenome {
                sample: found.sample.clone(),
                genome_wide_mixture: found.inbreeding_coefficient,
                by_contig,
                outcome: outcome.to_owned(),
            },
            switches_per_mb: found.switches_per_mb,
            decided_share: found.decided_share,
        }
    }

    /// A sample of a cohort too small to look for segments in.
    #[must_use]
    pub fn not_looked_at(sample: &str) -> Self {
        Self {
            duplicated: DuplicatedSegments::default(),
            inbreeding: InbreedingAlongGenome::without_segments(sample, TOO_FEW_SAMPLES),
            switches_per_mb: 0.0,
            decided_share: 0.0,
        }
    }
}

/// The file's text. `psp_set` is the digest of the psps the segments were found in.
#[must_use]
pub fn text_of(psp_set: u64, samples: &[SampleInFile], contig_names: &[String]) -> String {
    let mut text = format!("{FORMAT_KEY}{FORMAT}\n{DIGEST_KEY}{psp_set:016x}\n");
    for one in samples {
        let name = &one.inbreeding.sample;
        let duplicated_bases: u64 = one
            .duplicated
            .iter()
            .map(|(_, segment)| segment.last + 1 - segment.first)
            .sum();
        let _ = writeln!(
            text,
            "sample\t{name}\t{}\t{:.6}\t{:.4}\t{:.4}\t{duplicated_bases}\t{}\t{}",
            one.inbreeding.outcome,
            one.inbreeding.genome_wide_mixture,
            one.switches_per_mb,
            one.decided_share,
            one.duplicated.iter().count(),
            one.inbreeding.segment_count(),
        );
        for (contig, segment) in one.duplicated.iter() {
            let _ = writeln!(
                text,
                "duplicated\t{name}\t{}\t{}\t{}\t{:.2}\t{:.3}",
                contig_names[contig as usize],
                segment.first,
                segment.last,
                segment.copies,
                segment.probability,
            );
        }
        for (&contig, coefficients) in &one.inbreeding.by_contig {
            for (first, coefficient) in coefficients {
                let _ = writeln!(
                    text,
                    "inbreeding\t{name}\t{}\t{first}\t{coefficient:.6}",
                    contig_names[contig as usize],
                );
            }
        }
    }
    text
}

/// Why a segments file cannot be used. Each message says what to do next.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentsFileError {
    #[error("the segments file {} could not be read", path.display())]
    Unreadable {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error(
        "{}, line {line}: {problem}; run `pvc detect-segments` again to write the file",
        path.display()
    )]
    Malformed {
        path: PathBuf,
        line: usize,
        problem: String,
    },
    #[error(
        "the segments in {} were found in other psps than this run's: a psp was written again, \
         added or left out since. A sample's segments depend on the whole cohort, so run \
         `pvc detect-segments` again on these psps, or leave --segments out",
        path.display()
    )]
    OtherPsps { path: PathBuf },
    #[error(
        "{} has no line for the sample {sample}; run `pvc detect-segments` again on this run's \
         psps",
        path.display()
    )]
    NoSuchSample { path: PathBuf, sample: String },
}

/// **Read the file for a run**: one entry for each of `run_samples`, in that order.
///
/// # Errors
///
/// The file cannot be read or is not whole, was made from other psps than `psp_set` stands for, or
/// lacks one of the run's samples.
pub fn read(
    path: &Path,
    psp_set: u64,
    run_samples: &[String],
    contig_names: &[String],
) -> Result<Vec<SampleInFile>, SegmentsFileError> {
    let text = std::fs::read_to_string(path).map_err(|source| SegmentsFileError::Unreadable {
        path: path.to_path_buf(),
        source,
    })?;
    let (found, mut by_name) =
        parse(&text, contig_names).map_err(|(line, problem)| SegmentsFileError::Malformed {
            path: path.to_path_buf(),
            line,
            problem,
        })?;
    if found != psp_set {
        return Err(SegmentsFileError::OtherPsps {
            path: path.to_path_buf(),
        });
    }
    run_samples
        .iter()
        .map(|sample| {
            by_name
                .remove(sample)
                .ok_or_else(|| SegmentsFileError::NoSuchSample {
                    path: path.to_path_buf(),
                    sample: sample.clone(),
                })
        })
        .collect()
}

type Parsed = (u64, HashMap<String, SampleInFile>);

/// The digest and the samples, or the line that is wrong and how.
fn parse(text: &str, contig_names: &[String]) -> Result<Parsed, (usize, String)> {
    let contigs: HashMap<&str, u32> = contig_names
        .iter()
        .enumerate()
        .map(|(index, name)| (name.as_str(), index as u32))
        .collect();
    let mut lines = text.lines().enumerate().map(|(at, line)| (at + 1, line));
    let mut header = |key: &str| {
        lines
            .next()
            .and_then(|(_, line)| line.strip_prefix(key))
            .ok_or((1, format!("the file does not start as one, with {key}")))
    };
    let format = header(FORMAT_KEY)?;
    if format != FORMAT {
        return Err((1, format!("format {format}, and this pvc reads {FORMAT}")));
    }
    let digest = u64::from_str_radix(header(DIGEST_KEY)?, 16)
        .map_err(|_| (2, "the digest is not hexadecimal".to_owned()))?;
    let mut samples: HashMap<String, SampleInFile> = HashMap::new();
    // The sample being read, and how many lines of each kind it still lacks.
    let mut current: Option<(SampleInFile, usize, usize)> = None;
    let mut last_line = 2;
    let mut finish = |done: Option<(SampleInFile, usize, usize)>, line: usize| {
        let Some((sample, duplicated, inbreeding)) = done else {
            return Ok(());
        };
        let name = sample.inbreeding.sample.clone();
        if duplicated + inbreeding != 0 {
            return Err((line, format!("the lines of sample {name} are not all here")));
        }
        match samples.insert(name.clone(), sample) {
            None => Ok(()),
            Some(_) => Err((line, format!("sample {name} is here twice"))),
        }
    };
    for (number, line) in lines {
        last_line = number;
        let wrong = |what: &str| (number, what.to_owned());
        let fields: Vec<&str> = line.split('\t').collect();
        if let [
            "sample",
            name,
            outcome,
            inbreeding,
            switches,
            decided,
            _,
            duplicated,
            coefficients,
        ] = fields[..]
        {
            finish(current.take(), number)?;
            if ![SEGMENTS, NOT_INBRED, UNTRUSTWORTHY, TOO_FEW_SAMPLES].contains(&outcome) {
                return Err(wrong("an outcome this pvc does not write"));
            }
            let mut along = InbreedingAlongGenome::without_segments(name, outcome);
            along.genome_wide_mixture = coefficient_in(inbreeding).ok_or_else(|| {
                wrong("the inbreeding coefficient is not a number from 0 to below 1")
            })?;
            let count = |field: &str| field.parse().map_err(|_| wrong("a count is not a number"));
            let measure = |field: &str| {
                field
                    .parse()
                    .map_err(|_| wrong("a measure is not a number"))
            };
            current = Some((
                SampleInFile {
                    duplicated: DuplicatedSegments::default(),
                    inbreeding: along,
                    switches_per_mb: measure(switches)?,
                    decided_share: measure(decided)?,
                },
                count(duplicated)?,
                count(coefficients)?,
            ));
            continue;
        }
        let Some((sample, duplicated_left, coefficients_left)) = current.as_mut() else {
            return Err(wrong("a segment before any sample"));
        };
        let left = match fields[0] {
            "duplicated" => duplicated_left,
            "inbreeding" => coefficients_left,
            _ => return Err(wrong("not a line of this file")),
        };
        *left = left
            .checked_sub(1)
            .ok_or_else(|| wrong("more segments than the sample's line says"))?;
        if fields.get(1) != Some(&sample.inbreeding.sample.as_str()) {
            return Err(wrong("a segment of another sample than the one above it"));
        }
        let contig = |name: &str| {
            contigs
                .get(name)
                .copied()
                .ok_or_else(|| wrong("a contig that is not in this run's reference"))
        };
        let position = |field: &str| {
            field
                .parse::<u64>()
                .map_err(|_| wrong("a position is not a number"))
        };
        match fields[..] {
            ["duplicated", _, name, first, last, copies, probability] => {
                let segment = DuplicatedSegment {
                    first: position(first)?,
                    last: position(last)?,
                    copies: copies
                        .parse()
                        .map_err(|_| wrong("the copies are not a number"))?,
                    probability: probability
                        .parse()
                        .map_err(|_| wrong("the probability is not a number"))?,
                };
                let before = sample
                    .duplicated
                    .by_contig
                    .entry(contig(name)?)
                    .or_default();
                if segment.last < segment.first
                    || before.last().is_some_and(|it| it.last >= segment.first)
                {
                    return Err(wrong("duplicated segments out of order"));
                }
                before.push(segment);
            }
            ["inbreeding", _, name, first, coefficient] => {
                let first = position(first)?;
                let coefficient = coefficient_in(coefficient)
                    .ok_or_else(|| wrong("a coefficient is not a number from 0 to below 1"))?;
                let before = sample
                    .inbreeding
                    .by_contig
                    .entry(contig(name)?)
                    .or_default();
                if before.last().is_some_and(|&(it, _)| it >= first) {
                    return Err(wrong("inbreeding segments out of order"));
                }
                before.push((first, coefficient));
            }
            _ => return Err(wrong("a line with the wrong number of fields")),
        }
    }
    finish(current.take(), last_line)?;
    Ok((digest, samples))
}

fn coefficient_in(field: &str) -> Option<f64> {
    field
        .parse()
        .ok()
        .filter(|value| (0.0..1.0).contains(value))
}

#[cfg(test)]
mod tests {
    use super::super::{CoefficientFrom, Segment};
    use super::*;
    use crate::types::ContigId;

    fn names() -> Vec<String> {
        ["one", "two"].map(str::to_owned).to_vec()
    }

    fn a_sample(name: &str) -> SampleSegments {
        let segment = |contig: u32, first: u64, last: u64| Segment {
            contig: ContigId(contig),
            first,
            last,
            probability: 0.987,
            copies: 4.0,
            relative_depth: 2.0,
        };
        let from = |contig: u32, first: u64, coefficient: f64| CoefficientFrom {
            contig: ContigId(contig),
            first,
            coefficient,
        };
        SampleSegments {
            sample: name.to_owned(),
            duplicated: vec![
                segment(0, 501, 2_000),
                segment(0, 9_001, 9_500),
                segment(1, 1, 500),
            ],
            inbred: vec![segment(0, 1, 50_000)],
            coefficients: vec![from(0, 1, 0.99), from(0, 50_001, 0.25), from(1, 1, 0.5)],
            inbreeding_coefficient: 0.75,
            switches_per_mb: 0.5,
            decided_share: 0.9,
            false_heterozygote_rate: 1e-5,
            windows_per_depth: 2.0,
            no_depth: None,
        }
    }

    fn a_file() -> (Vec<SampleInFile>, String) {
        let samples = vec![
            SampleInFile::found(&a_sample("a")),
            SampleInFile::found(&a_sample("b")),
        ];
        let text = text_of(0xab, &samples, &names());
        (samples, text)
    }

    #[test]
    fn a_file_is_read_back_as_it_was_written() {
        let (samples, text) = a_file();
        let (digest, read) = parse(&text, &names()).expect("a whole file");
        assert_eq!(digest, 0xab);
        assert_eq!(read["a"], samples[0]);
        assert_eq!(read["b"], samples[1]);
    }

    /// **A file cut at any line is refused**, unless whole samples are missing, which reading it for
    /// a run then finds.
    #[test]
    fn a_file_cut_short_is_refused() {
        let (_, text) = a_file();
        let lines: Vec<&str> = text.lines().collect();
        let sample_lines = lines.len() - 2;
        for kept in 1..lines.len() {
            let whole = kept >= 2 && (kept - 2) % (sample_lines / 2) == 0;
            let cut = lines[..kept].join("\n");
            assert_eq!(parse(&cut, &names()).is_ok(), whole, "{kept} lines");
        }
    }

    #[test]
    fn other_psps_and_missing_samples_are_refused() {
        let directory = tempfile::tempdir().expect("a directory");
        let path = directory.path().join("segments.tsv");
        std::fs::write(&path, a_file().1).expect("the file is written");
        let read = |digest: u64, sample: &str| read(&path, digest, &[sample.to_owned()], &names());
        assert_eq!(
            read(0xab, "b").expect("b is there")[0].inbreeding.sample,
            "b"
        );
        assert!(matches!(
            read(0xac, "b"),
            Err(SegmentsFileError::OtherPsps { .. })
        ));
        assert!(matches!(
            read(0xab, "c"),
            Err(SegmentsFileError::NoSuchSample { .. })
        ));
    }

    #[test]
    fn a_place_touches_a_segment_by_one_base_or_not_at_all() {
        let duplicated = SampleInFile::found(&a_sample("a")).duplicated;
        assert!(!duplicated.touch(0, 400, 500));
        assert!(duplicated.touch(0, 400, 501));
        assert!(duplicated.touch(0, 2_000, 2_000));
        assert!(!duplicated.touch(0, 2_001, 9_000));
        assert!(duplicated.touch(0, 2_001, 9_001));
        assert!(!duplicated.touch(1, 501, 600));
        assert!(!duplicated.touch(7, 1, 1_000_000));
    }

    #[test]
    fn a_segment_holds_a_place_only_with_both_its_ends() {
        let duplicated = SampleInFile::found(&a_sample("a")).duplicated;
        assert!(duplicated.hold(0, 501, 2_000));
        assert!(duplicated.hold(0, 700, 700));
        assert!(!duplicated.hold(0, 500, 700));
        assert!(!duplicated.hold(0, 1_999, 2_001));
        assert!(
            !duplicated.hold(0, 600, 9_100),
            "two segments, and a gap between"
        );
        assert!(!duplicated.hold(0, 3_000, 3_000));
        assert!(!duplicated.hold(7, 700, 700));
    }

    /// **The inbreeding of a sample that is not trusted is not written**, and its duplications are.
    #[test]
    fn an_untrusted_sample_keeps_its_duplications_only() {
        let mut found = a_sample("a");
        found.switches_per_mb = 30.0;
        let written = SampleInFile::found(&found);
        assert!(written.inbreeding.is_untrustworthy());
        assert_eq!(written.inbreeding.segment_count(), 0);
        assert_eq!(written.duplicated.iter().count(), 3);
        found.inbred.clear();
        assert!(SampleInFile::found(&found).inbreeding.is_not_inbred());
    }
}
