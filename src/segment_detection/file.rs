//! **The segments file**: each sample's duplicated segments and its inbreeding along the genome, as
//! `estimate-parameters` writes them for a cohort and as the fits and the calling read them
//! (`doc/devel/ng/spec/segments_file.md`).
//!
//! Text, tab-separated:
//!
//! ```text
//! ##pvc-segments=2
//! ##psp-set-digest=<16 hex digits>
//! ##duplicated-segments=<looked_for or not_looked_for>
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
    DECLARED, NOT_INBRED, SEGMENTS, SampleSegments as InbreedingAlongGenome, UNTRUSTWORTHY,
};
use crate::fasta::ContigList;

const FORMAT_KEY: &str = "##pvc-segments=";
const FORMAT: &str = "2";
const DIGEST_KEY: &str = "##psp-set-digest=";
const LOOKED_FOR_KEY: &str = "##duplicated-segments=";
/// The two values of [`LOOKED_FOR_KEY`].
const LOOKED_FOR: &str = "looked_for";
const NOT_LOOKED_FOR: &str = "not_looked_for";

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

/// What a segments file says of a cohort.
#[derive(Debug, Clone, PartialEq)]
pub struct CohortInFile {
    /// **Whether duplicated segments were looked for**, found or not. Where they were not, each
    /// sample's inbreeding was estimated under the fitted parameters, and no sample has a duplicated
    /// segment.
    pub duplications_looked_for: bool,
    pub samples: Vec<SampleInFile>,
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
}

/// The file's text. `psp_set` is the digest of the psps the segments were found in, and `contigs`
/// the reference's.
///
/// **A segment ends at its contig's end at the latest.** The detection works in windows of
/// [`WINDOW_BP`](super::WINDOW_BP) bases, and a contig's last window reaches past its last base.
#[must_use]
pub fn text_of(psp_set: u64, cohort: &CohortInFile, contigs: &ContigList) -> String {
    let last_of = |contig: u32, segment: &DuplicatedSegment| {
        segment.last.min(contigs.entries[contig as usize].length)
    };
    let looked_for = if cohort.duplications_looked_for {
        LOOKED_FOR
    } else {
        NOT_LOOKED_FOR
    };
    let mut text =
        format!("{FORMAT_KEY}{FORMAT}\n{DIGEST_KEY}{psp_set:016x}\n{LOOKED_FOR_KEY}{looked_for}\n");
    for one in &cohort.samples {
        let name = &one.inbreeding.sample;
        let duplicated_bases: u64 = one
            .duplicated
            .iter()
            .map(|(contig, segment)| last_of(contig, segment) + 1 - segment.first)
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
                contigs.entries[contig as usize].name,
                segment.first,
                last_of(contig, segment),
                segment.copies,
                segment.probability,
            );
        }
        for (&contig, coefficients) in &one.inbreeding.by_contig {
            for (first, coefficient) in coefficients {
                let _ = writeln!(
                    text,
                    "inbreeding\t{name}\t{}\t{first}\t{coefficient:.6}",
                    contigs.entries[contig as usize].name,
                );
            }
        }
    }
    text
}

/// Why a segments file cannot be used. Each message says what to do next: both of the commands that
/// read one can be helped by the same.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentsFileError {
    #[error(
        "{}, line {line}: {problem}; run `pvc estimate-parameters` again without --segments, which \
         finds the segments anew and writes the file and the parameters together",
        path.display()
    )]
    Malformed {
        path: PathBuf,
        line: usize,
        problem: String,
    },
    #[error(
        "the segments in {} were found in other psps than this run's: a psp was written again, \
         added or left out since. A sample's segments depend on the whole cohort, so run `pvc \
         estimate-parameters` again on these psps, without --segments",
        path.display()
    )]
    OtherPsps { path: PathBuf },
    #[error(
        "{} has no line for the sample {sample}; run `pvc estimate-parameters` again on this run's \
         psps, without --segments",
        path.display()
    )]
    NoSuchSample { path: PathBuf, sample: String },
    #[error(
        "{} has {count} samples that this run's psps do not hold, {samples} among them, and yet \
         names these psps as the ones it was made from: it was altered. Run `pvc \
         estimate-parameters` again on these psps, without --segments",
        path.display()
    )]
    SamplesOfNoPsp {
        path: PathBuf,
        count: usize,
        /// The first few, by name.
        samples: String,
    },
}

/// **The file's `text` for a run**: one entry for each of `run_samples`, in that order. `path` is
/// where the text was read, named in refusals.
///
/// # Errors
///
/// The text is not whole or holds an impossible value, was made from other psps than `psp_set`
/// stands for, lacks one of the run's samples, or has one the run has not.
pub fn read(
    path: &Path,
    text: &str,
    psp_set: u64,
    run_samples: &[String],
    contigs: &ContigList,
) -> Result<CohortInFile, SegmentsFileError> {
    let Parsed {
        psp_set: found,
        duplications_looked_for,
        mut by_name,
    } = parse(text, contigs).map_err(|(line, problem)| SegmentsFileError::Malformed {
        path: path.to_path_buf(),
        line,
        problem,
    })?;
    if found != psp_set {
        return Err(SegmentsFileError::OtherPsps {
            path: path.to_path_buf(),
        });
    }
    let of_the_run = run_samples
        .iter()
        .map(|sample| {
            by_name
                .remove(sample)
                .ok_or_else(|| SegmentsFileError::NoSuchSample {
                    path: path.to_path_buf(),
                    sample: sample.clone(),
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    if !by_name.is_empty() {
        let mut others: Vec<String> = by_name.into_keys().collect();
        others.sort_unstable();
        return Err(SegmentsFileError::SamplesOfNoPsp {
            path: path.to_path_buf(),
            count: others.len(),
            samples: others[..others.len().min(3)].join(", "),
        });
    }
    Ok(CohortInFile {
        duplications_looked_for,
        samples: of_the_run,
    })
}

/// A whole file.
#[derive(Debug)]
struct Parsed {
    psp_set: u64,
    duplications_looked_for: bool,
    by_name: HashMap<String, SampleInFile>,
}

/// What the file holds, or the line that is wrong and how.
fn parse(text: &str, contigs: &ContigList) -> Result<Parsed, (usize, String)> {
    let contigs: HashMap<&str, (u32, u64)> = contigs
        .entries
        .iter()
        .enumerate()
        .map(|(index, contig)| (contig.name.as_str(), (index as u32, contig.length)))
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
    let duplications_looked_for = match header(LOOKED_FOR_KEY)? {
        LOOKED_FOR => true,
        NOT_LOOKED_FOR => false,
        _ => return Err((3, format!("neither {LOOKED_FOR} nor {NOT_LOOKED_FOR}"))),
    };
    let mut samples: HashMap<String, SampleInFile> = HashMap::new();
    // The sample being read, and how many lines of each kind it still lacks.
    let mut current: Option<InProgress> = None;
    let mut last_line = 3;
    let mut finish = |done: Option<InProgress>, line: usize| {
        let Some(InProgress {
            sample,
            duplicated_left,
            coefficients_left,
            bases_left,
        }) = done
        else {
            return Ok(());
        };
        let name = sample.inbreeding.sample.clone();
        if duplicated_left != 0 || coefficients_left != 0 {
            return Err((line, format!("the lines of sample {name} are not all here")));
        }
        if bases_left != 0 {
            return Err((
                line,
                format!("the duplicated segments of sample {name} do not add up to its bases"),
            ));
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
            duplicated_bases,
            duplicated,
            coefficients,
        ] = fields[..]
        {
            finish(current.take(), number)?;
            if ![SEGMENTS, NOT_INBRED, UNTRUSTWORTHY, DECLARED].contains(&outcome) {
                return Err(wrong("an outcome this pvc does not write"));
            }
            let mut along = InbreedingAlongGenome::without_segments(name, outcome);
            along.genome_wide_mixture = coefficient_in(inbreeding).ok_or_else(|| {
                wrong("the inbreeding coefficient is not a number from 0 to below 1")
            })?;
            let count = |field: &str| {
                field
                    .parse::<u64>()
                    .map_err(|_| wrong("a count is not a whole number"))
            };
            let coefficients_left = count(coefficients)?;
            // Calling would leave them unread, whatever they say.
            if coefficients_left != 0 && outcome != SEGMENTS {
                return Err(wrong(
                    "inbreeding segments for a sample whose outcome says it is called without them",
                ));
            }
            current = Some(InProgress {
                sample: SampleInFile {
                    duplicated: DuplicatedSegments::default(),
                    inbreeding: along,
                    switches_per_mb: number_in(switches, 0.0..=f64::MAX)
                        .ok_or_else(|| wrong("the alternations per megabase are not a number"))?,
                    decided_share: number_in(decided, 0.0..=1.0)
                        .ok_or_else(|| wrong("the share told apart is not a number from 0 to 1"))?,
                },
                duplicated_left: count(duplicated)?,
                coefficients_left,
                bases_left: count(duplicated_bases)?,
            });
            continue;
        }
        let Some(InProgress {
            sample,
            duplicated_left,
            coefficients_left,
            bases_left,
        }) = current.as_mut()
        else {
            return Err(wrong("a segment before any sample"));
        };
        let left = match fields[0] {
            "duplicated" if !duplications_looked_for => {
                return Err(wrong("a duplicated segment in a file that looked for none"));
            }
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
        let position = |field: &str, length: u64| {
            field
                .parse::<u64>()
                .ok()
                .filter(|position| (1..=length).contains(position))
                .ok_or_else(|| wrong("a position is not a number from 1 to the contig's length"))
        };
        match fields[..] {
            ["duplicated", _, name, first, last, copies, probability] => {
                let (contig, length) = contig(name)?;
                let segment = DuplicatedSegment {
                    first: position(first, length)?,
                    last: position(last, length)?,
                    copies: number_in(copies, 0.0..=f64::MAX)
                        .ok_or_else(|| wrong("the copies are not a number of 0 or more"))?,
                    probability: number_in(probability, 0.0..=1.0)
                        .ok_or_else(|| wrong("the probability is not a number from 0 to 1"))?,
                };
                let before = sample.duplicated.by_contig.entry(contig).or_default();
                if segment.last < segment.first
                    || before.last().is_some_and(|it| it.last >= segment.first)
                {
                    return Err(wrong("duplicated segments out of order"));
                }
                *bases_left = bases_left
                    .checked_sub(segment.last + 1 - segment.first)
                    .ok_or_else(|| wrong("more duplicated bases than the sample's line says"))?;
                before.push(segment);
            }
            ["inbreeding", _, name, first, coefficient] => {
                let (contig, length) = contig(name)?;
                let first = position(first, length)?;
                let coefficient = coefficient_in(coefficient)
                    .ok_or_else(|| wrong("a coefficient is not a number from 0 to below 1"))?;
                let before = sample.inbreeding.by_contig.entry(contig).or_default();
                if before.last().is_some_and(|&(it, _)| it >= first) {
                    return Err(wrong("inbreeding segments out of order"));
                }
                if before.is_empty() && first != 1 {
                    return Err(wrong(
                        "a contig's first inbreeding segment does not begin at its first base",
                    ));
                }
                before.push((first, coefficient));
            }
            _ => return Err(wrong("a line with the wrong number of fields")),
        }
    }
    finish(current.take(), last_line)?;
    Ok(Parsed {
        psp_set: digest,
        duplications_looked_for,
        by_name: samples,
    })
}

/// A sample whose lines are being read, and what is still due of what its first line announces.
struct InProgress {
    sample: SampleInFile,
    duplicated_left: u64,
    coefficients_left: u64,
    /// Of its duplicated segments.
    bases_left: u64,
}

fn coefficient_in(field: &str) -> Option<f64> {
    field
        .parse()
        .ok()
        .filter(|value| (0.0..1.0).contains(value))
}

/// The number in `field` if it is within `allowed`, which `NaN` and an infinite one never are.
fn number_in(field: &str, allowed: std::ops::RangeInclusive<f64>) -> Option<f64> {
    field.parse().ok().filter(|value| allowed.contains(value))
}

#[cfg(test)]
mod tests {
    use super::super::{CoefficientFrom, Segment};
    use super::*;
    use crate::fasta::ContigEntry;
    use crate::types::ContigId;

    fn contigs() -> ContigList {
        let entries = [("one", 60_000), ("two", 700)].map(|(name, length)| ContigEntry {
            name: name.to_owned(),
            length,
            md5: None,
        });
        ContigList {
            entries: entries.to_vec(),
        }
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

    fn looked_for(samples: Vec<SampleInFile>) -> CohortInFile {
        CohortInFile {
            duplications_looked_for: true,
            samples,
        }
    }

    fn a_file() -> (Vec<SampleInFile>, String) {
        let cohort = looked_for(vec![
            SampleInFile::found(&a_sample("a")),
            SampleInFile::found(&a_sample("b")),
        ]);
        let text = text_of(0xab, &cohort, &contigs());
        (cohort.samples, text)
    }

    #[test]
    fn a_file_is_read_back_as_it_was_written() {
        let (samples, text) = a_file();
        let read = parse(&text, &contigs()).expect("a whole file");
        assert_eq!(read.psp_set, 0xab);
        assert!(read.duplications_looked_for);
        assert_eq!(read.by_name["a"], samples[0]);
        assert_eq!(read.by_name["b"], samples[1]);
    }

    /// **The inbreeding estimated without looking for duplicated segments has the same file**: every
    /// outcome, and a contig without coefficients, come back; the file says that nobody looked, and
    /// one that holds a duplicated segment all the same is refused.
    #[test]
    fn a_file_without_a_search_for_duplications_is_read_back() {
        let sample = |name: &str, outcome: &str| {
            let mut inbreeding = InbreedingAlongGenome::without_segments(name, outcome);
            if outcome == SEGMENTS {
                inbreeding.genome_wide_mixture = 0.495;
                inbreeding.by_contig = [(1, vec![(1, 0.99), (250, 0.1)])].into();
            }
            SampleInFile {
                duplicated: DuplicatedSegments::default(),
                inbreeding,
                switches_per_mb: 7.25,
                decided_share: 0.5,
            }
        };
        let cohort = CohortInFile {
            duplications_looked_for: false,
            samples: [SEGMENTS, NOT_INBRED, UNTRUSTWORTHY, DECLARED]
                .map(|outcome| sample(outcome, outcome))
                .to_vec(),
        };
        let text = text_of(0xab, &cohort, &contigs());
        let names: Vec<String> = cohort
            .samples
            .iter()
            .map(|it| it.inbreeding.sample.clone())
            .collect();
        let path = Path::new("it.tsv");
        let back = read(path, &text, 0xab, &names, &contigs()).expect("its own reader takes it");
        assert_eq!(back, cohort);
        assert!((back.samples[0].inbreeding.coefficient_at(0, 10) - 0.495).abs() < 1e-9);

        let (_, with_duplicated) = a_file();
        assert!(with_duplicated.contains("=looked_for\n"));
        let altered = with_duplicated.replace("=looked_for\n", "=not_looked_for\n");
        assert!(parse(&altered, &contigs()).is_err());
        let altered = with_duplicated.replace("=looked_for\n", "=perhaps\n");
        assert!(parse(&altered, &contigs()).is_err());
    }

    /// **A file of another format is refused**, format 1, which pvc wrote until 2026-12-31, and the
    /// old file of inbred segments alone.
    #[test]
    fn a_file_of_another_format_is_refused() {
        let (_, text) = a_file();
        for first_line in [
            "##pvc-segments=1",
            "##pvc-segments=3",
            "##pvc-autozygosity-segments=3",
        ] {
            let other = text.replacen("##pvc-segments=2", first_line, 1);
            let refused = read(Path::new("it.tsv"), &other, 0xab, &[], &contigs())
                .expect_err(first_line)
                .to_string();
            assert!(refused.contains("pvc estimate-parameters"), "{refused}");
        }
    }

    /// **A file cut at any line is refused**, unless whole samples are missing, which reading it for
    /// a run then finds.
    #[test]
    fn a_file_cut_short_is_refused() {
        let (_, text) = a_file();
        let lines: Vec<&str> = text.lines().collect();
        let sample_lines = lines.len() - 3;
        for kept in 1..lines.len() {
            let whole = kept >= 3 && (kept - 3) % (sample_lines / 2) == 0;
            let cut = lines[..kept].join("\n");
            assert_eq!(parse(&cut, &contigs()).is_ok(), whole, "{kept} lines");
        }
    }

    #[test]
    fn other_psps_and_missing_samples_are_refused() {
        let (_, text) = a_file();
        let read = |digest: u64, samples: &[&str]| {
            let samples: Vec<String> = samples.iter().map(|&it| it.to_owned()).collect();
            read(Path::new("it.tsv"), &text, digest, &samples, &contigs())
        };
        let both = read(0xab, &["b", "a"]).expect("both are there").samples;
        assert_eq!(both[0].inbreeding.sample, "b");
        assert_eq!(both[1].inbreeding.sample, "a");
        assert!(matches!(
            read(0xac, &["a", "b"]),
            Err(SegmentsFileError::OtherPsps { .. })
        ));
        assert!(matches!(
            read(0xab, &["a", "b", "c"]),
            Err(SegmentsFileError::NoSuchSample { .. })
        ));
        // The digest is these psps', which hold no sample b.
        assert!(matches!(
            read(0xab, &["a"]),
            Err(SegmentsFileError::SamplesOfNoPsp { count: 1, .. })
        ));
    }

    /// **A segment of the detection's last window ends with its contig**, whose last base that
    /// window reaches past.
    #[test]
    fn a_segment_past_its_contigs_end_is_written_to_end_there() {
        let mut found = a_sample("a");
        found.duplicated = vec![Segment {
            contig: ContigId(1),
            first: 501,
            last: 1_000,
            probability: 1.0,
            copies: 4.0,
            relative_depth: 2.0,
        }];
        let cohort = looked_for(vec![SampleInFile::found(&found)]);
        let text = text_of(0xab, &cohort, &contigs());
        let read = parse(&text, &contigs()).expect("a file its own reader takes");
        let (_, segment) = read.by_name["a"]
            .duplicated
            .iter()
            .next()
            .expect("the segment");
        assert_eq!((segment.first, segment.last), (501, 700));
        assert!(text.contains("\t200\t1\t3\n"), "its bases, too: {text}");
    }

    /// **A value no detection writes is refused**, with the line it is on.
    #[test]
    fn impossible_values_are_refused() {
        let (_, text) = a_file();
        // Of the first sample: its line, its first duplicated segment, its first coefficient.
        let whole = [
            "sample\ta\tsegments\t0.750000\t0.5000\t0.9000\t2500\t3\t3",
            "duplicated\ta\tone\t501\t2000\t4.00\t0.987",
            "inbreeding\ta\tone\t1\t0.990000",
        ];
        for (line, field, values) in [
            (
                0,
                2,
                &["not_inbred", "untrustworthy", "declared", "other"][..],
            ),
            (0, 3, &["NaN", "-0.1", "1"]),
            (0, 4, &["NaN", "inf", "-1"]),
            (0, 5, &["NaN", "1.1", "-0.1"]),
            (0, 6, &["2499", "2501", "-1", "many"]),
            (1, 3, &["0", "2001", "-5"]),
            (1, 4, &["500", "60001", "9001"]),
            (1, 5, &["NaN", "inf", "-1"]),
            (1, 6, &["NaN", "1.001", "-0.1"]),
            (2, 3, &["0", "2", "60001"]),
            (2, 4, &["NaN", "-0.1", "1"]),
        ] {
            assert!(text.contains(whole[line]), "{} in\n{text}", whole[line]);
            for value in values {
                let mut fields: Vec<&str> = whole[line].split('\t').collect();
                fields[field] = value;
                let altered = text.replacen(whole[line], &fields.join("\t"), 1);
                assert!(
                    parse(&altered, &contigs()).is_err(),
                    "line {line}, field {field}: {value}"
                );
            }
        }
    }

    /// **However the file is damaged, it is refused or read as a cohort that it could have been
    /// written for**: every sample's segments in order, apart and within their contigs, and every
    /// coefficient possible.
    #[test]
    fn a_damaged_file_is_refused_or_says_something_possible() {
        let (_, text) = a_file();
        let contigs = contigs();
        let mut damage = crate::damaged_text::Damage::seeded(20_270_102);
        let (mut refused, mut read_all_the_same) = (0, 0);
        for _ in 0..20_000 {
            let damaged = damage.of(&text);
            let Ok(read) = parse(&damaged, &contigs) else {
                refused += 1;
                continue;
            };
            read_all_the_same += 1;
            for sample in read.by_name.values() {
                let along = &sample.inbreeding;
                assert!(
                    along.outcome == SEGMENTS || along.by_contig.is_empty(),
                    "{damaged}"
                );
                for (&contig, coefficients) in &along.by_contig {
                    let length = contigs.entries[contig as usize].length;
                    assert_eq!(coefficients[0].0, 1, "{damaged}");
                    assert!(
                        coefficients.is_sorted_by(|one, next| one.0 < next.0),
                        "{damaged}"
                    );
                    assert!(
                        coefficients
                            .iter()
                            .all(|(first, f)| *first <= length && (0.0..1.0).contains(f)),
                        "{damaged}"
                    );
                }
                let mut before = (0, 0);
                for (contig, segment) in sample.duplicated.iter() {
                    assert!(before < (contig, segment.first), "{damaged}");
                    assert!(segment.first <= segment.last, "{damaged}");
                    assert!(
                        segment.last <= contigs.entries[contig as usize].length,
                        "{damaged}"
                    );
                    before = (contig, segment.last);
                }
            }
        }
        assert!(refused > 10_000 && read_all_the_same > 500);
    }

    #[test]
    fn a_place_touches_a_segment_by_one_base_or_not_at_all() {
        let duplicated = SampleInFile::found(&a_sample("a")).duplicated;
        assert!(!duplicated.touch(0, 400, 500));
        assert!(duplicated.touch(0, 400, 501));
        assert!(duplicated.touch(0, 2_000, 2_000));
        assert!(!duplicated.touch(0, 2_001, 9_000));
        assert!(duplicated.touch(0, 2_001, 9_001));
        assert!(
            duplicated.touch(0, 1_900, 2_100),
            "it starts inside and ends past the segment"
        );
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
