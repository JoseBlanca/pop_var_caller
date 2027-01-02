//! **The segments file of a run**: the one `estimate-parameters` writes beside the parameters file,
//! matched to the run's psps, samples and parameters (`doc/devel/ng/spec/segments_file.md` §5).
//!
//! | the parameters file's `[autozygosity]` | what `call-from-psps` does at ploidy 2 |
//! |---|---|
//! | names a segments file and holds no row | the parameters describe each sample without its duplicated segments, so the file is needed whatever the options |
//! | names a segments file and holds a row a sample | the file holds each sample's inbreeding along the genome alone; `--no-inbreeding-segments` leaves it unread |
//! | names none, or is absent | written before 2027, or by a calling run without segments: refused, but for `--no-inbreeding-segments` |

use std::path::{Path, PathBuf};

use crate::calling::local_inbreeding::LocalInbreeding;
use crate::calling::local_inbreeding::model::{LEAST_DECIDED_SHARE, MOST_SWITCHES_PER_MB};
use crate::calling::local_inbreeding::segments::{DECLARED, SampleSegments};
use crate::calling::parameters_file::Autozygosity;
use crate::fasta::ContigList;
use crate::psp::{PspReadError, PspReader};
use crate::segment_detection::file::{
    self, CohortInFile, DuplicatedSegments, SampleInFile, SegmentsFileError,
};
use crate::types::{ContigId, GenomeRegion, Ploidy, Position};

/// The flag of `call-from-psps` that calls without the inbred segments.
pub(crate) const WITHOUT_INBREEDING_FLAG: &str = "--no-inbreeding-segments";

/// Why the segments of a run could not be used.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentsOfTheRunError {
    #[error(transparent)]
    File(#[from] SegmentsFileError),
    #[error("opening the psp {} to match the segments file with it", path.display())]
    Psp {
        path: PathBuf,
        #[source]
        source: PspReadError,
    },
    #[error("reading the segments file {}", path.display())]
    Unreadable {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error(
        "the parameters file {} names no segments file: it was written by a pvc older than 2027 or \
         by a calling run, not by this pvc's estimate-parameters. Run `pvc estimate-parameters` \
         again for these psps, which finds each sample's duplicated and inbred segments and writes \
         them beside the parameters file; or give {WITHOUT_INBREEDING_FLAG} to call with each \
         sample's genome-wide inbreeding coefficient and no segment",
        parameters.display()
    )]
    NoneNamed { parameters: PathBuf },
    #[error(
        "{} is not there. `pvc estimate-parameters` writes that file, each sample's segments, \
         together with the parameters file {}: put the two in one directory under those names, or \
         run `pvc estimate-parameters` again{}",
        path.display(),
        parameters.display(),
        or_without(*inbreeding_only)
    )]
    Missing {
        path: PathBuf,
        parameters: PathBuf,
        inbreeding_only: bool,
    },
    #[error(
        "{} is not the segments file written with the parameters file {} (its digest is {found}, \
         and the parameters file names {named}): one of the two was replaced or altered since. \
         Put back the two that were written together, or run `pvc estimate-parameters` again{}",
        path.display(),
        parameters.display(),
        or_without(*inbreeding_only)
    )]
    OfOtherParameters {
        path: PathBuf,
        parameters: PathBuf,
        found: String,
        named: String,
        inbreeding_only: bool,
    },
    #[error(
        "the parameters file {} was fitted without each sample's duplicated segments, which are \
         known for diploid samples only, and this run is at ploidy {ploidy}. Call at ploidy 2, or \
         with --defaults",
        parameters.display()
    )]
    AtAnotherPloidy { parameters: PathBuf, ploidy: u8 },
    #[error(
        "--segments {}: duplicated segments were not looked for when this file was made, and the \
         inbreeding in it was estimated under the parameters of that run. Run again without \
         --segments: with five samples or more it looks for them, and with fewer it estimates the \
         inbreeding anew",
        path.display()
    )]
    NotLookedFor { path: PathBuf },
}

/// The last way on, where the run can go on without the file.
fn or_without(inbreeding_only: bool) -> String {
    if inbreeding_only {
        format!(
            "; or give {WITHOUT_INBREEDING_FLAG} to call with each sample's genome-wide inbreeding \
             coefficient"
        )
    } else {
        String::new()
    }
}

/// **Where the segments of a parameters file are**: beside it, named after it.
pub(crate) fn path_beside(parameters: &Path) -> PathBuf {
    let mut name = parameters.as_os_str().to_os_string();
    name.push(".segments.tsv");
    PathBuf::from(name)
}

/// The digest of a segments file, as the parameters fitted with it name it.
pub(crate) fn digest_of(text: &str) -> String {
    format!("{:016x}", xxhash_rust::xxh3::xxh3_64(text.as_bytes()))
}

/// **The digest of a run's psps**: each psp's sample name and footer, the psps taken in the
/// order of those bytes and not in the order the run names them. Segments are looked up by sample
/// name, so the same files named in another order are the same set.
///
/// # Errors
///
/// When a psp cannot be opened.
pub(crate) fn psp_set_digest_of(psps: &[PathBuf]) -> Result<u64, SegmentsOfTheRunError> {
    let mut identities = Vec::with_capacity(psps.len());
    for path in psps {
        let mut identity = Vec::new();
        let reader = PspReader::open(path).map_err(|source| SegmentsOfTheRunError::Psp {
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

/// The segments of a run's samples, in the run's order.
#[derive(Debug)]
pub(crate) struct SegmentsOfTheRun {
    /// The file's own, which the parameters fitted with it name.
    digest: String,
    cohort: CohortInFile,
}

impl SegmentsOfTheRun {
    /// The file at `path`, whose text is `text`, for a run over `psps`.
    pub(crate) fn of_text(
        path: &Path,
        text: &str,
        psps: &[PathBuf],
        sample_names: &[String],
        contigs: &ContigList,
    ) -> Result<Self, SegmentsOfTheRunError> {
        Ok(Self {
            digest: digest_of(text),
            cohort: file::read(path, text, psp_set_digest_of(psps)?, sample_names, contigs)?,
        })
    }

    /// **The segments `call-from-psps` calls with**: those of the file beside `parameters`, whose
    /// `[autozygosity]` section is `section`. `None` where the run calls without any: with
    /// `--no-inbreeding-segments` (`without_inbreeding`) or at another ploidy than 2, and
    /// parameters that did not leave duplicated segments out.
    pub(crate) fn beside(
        parameters: &Path,
        section: Option<&Autozygosity>,
        without_inbreeding: bool,
        ploidy: Ploidy,
        psps: &[PathBuf],
        sample_names: &[String],
        contigs: &ContigList,
    ) -> Result<Option<Self>, SegmentsOfTheRunError> {
        let parameters = parameters.to_path_buf();
        let inbreeding_only =
            !section.is_some_and(Autozygosity::fitted_without_duplicated_segments);
        if inbreeding_only && (without_inbreeding || ploidy.get() != 2) {
            return Ok(None);
        }
        let Some(named) = section.and_then(|section| section.segments_file.as_ref()) else {
            return Err(SegmentsOfTheRunError::NoneNamed { parameters });
        };
        if ploidy.get() != 2 {
            return Err(SegmentsOfTheRunError::AtAnotherPloidy {
                parameters,
                ploidy: ploidy.get(),
            });
        }
        let path = path_beside(&parameters);
        let text = match std::fs::read_to_string(&path) {
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                return Err(SegmentsOfTheRunError::Missing {
                    path,
                    parameters,
                    inbreeding_only,
                });
            }
            read => read.map_err(|source| SegmentsOfTheRunError::Unreadable {
                path: path.clone(),
                source,
            })?,
        };
        let found = digest_of(&text);
        if found != *named {
            return Err(SegmentsOfTheRunError::OfOtherParameters {
                path,
                parameters,
                found,
                named: named.clone(),
                inbreeding_only,
            });
        }
        Self::of_text(&path, &text, psps, sample_names, contigs).map(Some)
    }

    /// The digest of the file, as the parameters fitted with it name it.
    pub(crate) fn digest(&self) -> &str {
        &self.digest
    }

    /// **Whether duplicated segments were looked for in the cohort**, found or not.
    pub(crate) fn duplications_looked_for(&self) -> bool {
        self.cohort.duplications_looked_for
    }

    /// Say how much of each sample's genome is left out.
    pub(crate) fn say_what_is_duplicated(&self) {
        let samples = &self.cohort.samples;
        let with_duplicated = samples
            .iter()
            .filter(|it| !it.duplicated.is_empty())
            .count();
        let bases: u64 = samples
            .iter()
            .flat_map(|it| it.duplicated.iter())
            .map(|(_, segment)| segment.last + 1 - segment.first)
            .sum();
        tracing::info!(
            "segments: {with_duplicated} of {} samples have duplicated segments, {bases} bases in \
             all; their reads there are left out",
            samples.len()
        );
    }

    /// Where each sample is left out, for the census.
    pub(crate) fn duplicated_regions(&self) -> impl Iterator<Item = Vec<GenomeRegion>> + '_ {
        self.cohort.samples.iter().map(|one| {
            one.duplicated
                .iter()
                .map(|(contig, segment)| GenomeRegion {
                    contig: ContigId(contig),
                    start: Position(segment.first),
                    end: Position(segment.last),
                })
                .collect()
        })
    }

    pub(crate) fn duplicated(&self) -> Vec<DuplicatedSegments> {
        self.cohort
            .samples
            .iter()
            .map(|it| it.duplicated.clone())
            .collect()
    }

    /// Each sample's inbreeding along the genome, said to the log. A sample whose coefficient the
    /// user supplied, `supplied` by the run's order, keeps it everywhere.
    pub(crate) fn inbreeding(&self, supplied: &[bool]) -> LocalInbreeding {
        let samples: Vec<SampleInFile> = self
            .cohort
            .samples
            .iter()
            .zip(supplied)
            .map(|(one, &supplied)| {
                let mut one = one.clone();
                if supplied {
                    one.inbreeding =
                        SampleSegments::without_segments(&one.inbreeding.sample, DECLARED);
                }
                one
            })
            .collect();
        let with_segments: Vec<&str> = samples
            .iter()
            .filter(|it| it.inbreeding.segment_count() > 0)
            .map(|it| it.inbreeding.sample.as_str())
            .collect();
        tracing::info!(
            "inbreeding segments: {} of {} samples are called with their segments ({} segments), \
             the others at their genome-wide coefficient; samples by outcome: {}",
            with_segments.len(),
            samples.len(),
            samples
                .iter()
                .map(|it| it.inbreeding.segment_count())
                .sum::<usize>(),
            samples_by_outcome(&samples),
        );
        if !with_segments.is_empty() {
            tracing::debug!(
                "inbreeding segments: called with segments: {}",
                with_segments.join(", ")
            );
        }
        if let Some(listing) = untrustworthy_samples_listing(&samples) {
            tracing::warn!("{listing}");
        }
        LocalInbreeding::Segments(std::sync::Arc::new(
            samples.into_iter().map(|it| it.inbreeding).collect(),
        ))
    }
}

/// **The log lines naming every inbred sample whose segments cannot be trusted**
/// (`local_autozygosity.md` §3.6), with the numbers that ruled each out; `None` where there is none.
/// Such a sample is called at its genome-wide coefficient, as a sample found not inbred is.
pub(crate) fn untrustworthy_samples_listing(samples: &[SampleInFile]) -> Option<String> {
    let listing: Vec<String> = samples
        .iter()
        .filter(|it| it.inbreeding.is_untrustworthy())
        .map(|it| {
            format!(
                "  {}: {:.1} switches a megabase (at most {MOST_SWITCHES_PER_MB}), {:.2} of \
                 sites decided (at least {LEAST_DECIDED_SHARE})",
                it.inbreeding.sample, it.switches_per_mb, it.decided_share
            )
        })
        .collect();
    (!listing.is_empty()).then(|| {
        format!(
            "autozygosity: the inbreeding along the genome of {} sample(s) could not be trusted; \
             they are called at their genome-wide coefficient:\n{}",
            listing.len(),
            listing.join("\n")
        )
    })
}

/// How many samples ended at each outcome, as `word count` pairs in the words' order.
pub(crate) fn samples_by_outcome(samples: &[SampleInFile]) -> String {
    let mut counts: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for sample in samples {
        *counts
            .entry(sample.inbreeding.outcome.as_str())
            .or_default() += 1;
    }
    counts
        .iter()
        .map(|(word, count)| format!("{word} {count}"))
        .collect::<Vec<_>>()
        .join(", ")
}

#[cfg(test)]
mod tests {
    use super::*;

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
    /// with the two numbers of its own line that ruled it out; with no such sample there is no
    /// listing. (Added by the review of the tests of 2026-12-25: the listing had no test, and
    /// one that named every other sample instead passed.)
    #[test]
    fn the_listing_names_the_untrustworthy_samples_and_no_other() {
        use crate::calling::local_inbreeding::segments::{NOT_INBRED, SEGMENTS, UNTRUSTWORTHY};
        let sample =
            |name: &str, outcome: &str, switches_per_mb: f64, decided_share: f64| SampleInFile {
                duplicated: DuplicatedSegments::default(),
                inbreeding: SampleSegments::without_segments(name, outcome),
                switches_per_mb,
                decided_share,
            };
        let samples = [
            sample("steady", SEGMENTS, 0.5, 0.9),
            sample("restless", UNTRUSTWORTHY, 7.25, 0.5),
            sample("outbred", NOT_INBRED, 0.5, 0.9),
            sample("told", DECLARED, 0.5, 0.9),
        ];
        let listing = untrustworthy_samples_listing(&samples).expect("one such sample");
        assert_eq!(
            listing,
            "autozygosity: the inbreeding along the genome of 1 sample(s) could not be \
             trusted; they are called at their genome-wide coefficient:\n  restless: 7.2 \
             switches a megabase (at most 5), 0.50 of sites decided (at least 0.75)"
        );
        assert_eq!(untrustworthy_samples_listing(&samples[2..]), None);
    }
}
