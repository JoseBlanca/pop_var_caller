//! **What a run with the hidden-duplication filter keeps beside its spill, so that a later run
//! can score and write from the spill without calling again** (`pvc resume-calling`).
//!
//! The filter's passes two and three read the spill, and besides it only what calling handed
//! them: each sample's coverage histogram, each sample's inbreeding coefficient, what the operator
//! asked of the filter, the VCF header's metadata and the ploidy
//! ([`fit_score_and_write_the_calls_explaining`](super::fit_score_and_write_the_calls_explaining)).
//! Everything but the spill lives only in memory, and the histograms cannot be rebuilt without
//! reading every sample's reads again — so a run that stopped in pass two or three, after days of
//! calling, could only be started over. **This keeps them in the run's scratch directory as soon
//! as calling has ended**, where the spill is, and reads them back.
//!
//! **Two files.** The histograms go to [`HISTOGRAMS_FILE_NAME`], one line a sample in the form
//! [`write_the_histogram`] writes, every cell and the bin width by its bit pattern; the rest goes
//! to [`RESUME_FILE_NAME`], a JSON manifest, with every float as its bit pattern. **The manifest is
//! written last**, each file under a temporary name and renamed into place, so a directory holding
//! the manifest holds a complete resume point.
//!
//! **What it is checked against.** The spill has no version of its own — it is written and read
//! inside one run ([`super::spill`]) — so the manifest records [`SPILL_FORMAT`] and a build whose
//! spill differs refuses to read it rather than misread it. It also records both files' sizes, so
//! that a file cut short, by a power cut or by a copy that did not finish, is refused before
//! anything is scored. **The manifest and the histograms carry a checksum each**: one digit
//! changed in an inbreeding coefficient or in a histogram's cell is still a valid number, and the
//! resumed run would write other calls without a word. Inside the spill, each frame's checksum and
//! the entry count are checked by the readers as they go, as in a run that never stopped.
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use thiserror::Error;
use xxhash_rust::xxh3::Xxh3;

use super::finish::WhatTheOperatorAskedFor;
use super::pass_two::TargetFdr;
use super::spill::SPILL_FORMAT;
use super::spill_file::{SPILL_FILE_NAME, SpillFile, SpillFileError};
use crate::neighbour_evidence::phase::PathAgreement;
use crate::neighbour_evidence::stage::NeighbourEvidenceDecision;
use crate::neighbour_evidence::windows::{MarginThinning, WindowSizes};
use crate::region_typing::GenomeRegions;
use crate::regions::{ContigBounds, Region};
use crate::segment_detection::file::{DuplicatedSegment, DuplicatedSegments};
use crate::types::{InbreedingF, Ploidy};
use crate::vcf::header::{HeaderContig, VcfHeaderMetadata};
use crate::window_coverage::SampleHistogram;
use crate::window_coverage::histogram_line::{read_the_histogram, write_the_histogram};

/// The manifest's name in the scratch directory.
pub const RESUME_FILE_NAME: &str = "resume.json";

/// The histograms' name in the scratch directory.
pub const HISTOGRAMS_FILE_NAME: &str = "coverage-histograms.tsv";

/// **The manifest's own layout**, raised whenever a field is added, removed or read differently.
///
/// 2: the samples' duplicated segments and the filter's model for them are always written, so that a
/// manifest without them is refused and not read as a run without segments.
///
/// 3: the checksums of the manifest and of the histograms' file are always written.
const RESUME_FORMAT: u32 = 3;

/// The oldest layout still read: 2, which differs from 3 only in having no checksums.
const OLDEST_RESUME_FORMAT: u32 = 2;

/// **Everything a resumed run needs besides the spill**, read back from a scratch directory.
pub struct ResumePoint {
    /// The finished spill, with the count of entries calling appended.
    pub spill: SpillFile,
    /// Each sample's coverage histogram, in the run's sample order.
    pub histograms: Vec<SampleHistogram>,
    /// Each sample's inbreeding coefficient, in the run's sample order.
    pub inbreeding: Vec<InbreedingF>,
    /// What the operator asked of the filter.
    pub asked_for: WhatTheOperatorAskedFor,
    /// The VCF header's metadata, with the neighbour-evidence decision the run made.
    pub metadata: VcfHeaderMetadata,
    /// The run's ploidy.
    pub ploidy: Ploidy,
    /// The regions the run walked, for the shared-difference rule; `None` from a manifest written
    /// before they were kept, where every position then counts as walked.
    pub walked: Option<GenomeRegions>,
}

/// **Whether `directory` holds a complete resume point** — its manifest, written last.
#[must_use]
pub fn is_resumable(directory: &Path) -> bool {
    directory.join(RESUME_FILE_NAME).is_file()
}

/// **Writes the resume point beside `spill`**, in the run's scratch directory: the histograms, then
/// the manifest. A spill with no directory of its own — one named beside an output, in tests —
/// keeps none.
///
/// **The spill is forced to the disk first**, so that after a power cut a directory holding the
/// manifest also holds the calls.
///
/// # Errors
///
/// If the spill cannot be forced to the disk, or either file cannot be written. No manifest is
/// left then, except one an earlier `save` completed, which still describes the same spill.
pub fn save(
    spill: &SpillFile,
    histograms: &[SampleHistogram],
    inbreeding: &[InbreedingF],
    asked_for: WhatTheOperatorAskedFor,
    metadata: &VcfHeaderMetadata,
    ploidy: Ploidy,
    walked: Option<&GenomeRegions>,
) -> Result<(), ResumeError> {
    let Some(directory) = spill.directory() else {
        return Ok(());
    };
    let spill_bytes = force_to_the_disk(&directory.join(SPILL_FILE_NAME))?;
    let histograms_path = directory.join(HISTOGRAMS_FILE_NAME);
    let mut histograms_checksum = Xxh3::new();
    write_then_rename(&histograms_path, |out| {
        let mut line = String::new();
        for (sample, histogram) in histograms.iter().enumerate() {
            line.clear();
            write_the_histogram(sample, histogram, &mut line);
            histograms_checksum.update(line.as_bytes());
            out.write_all(line.as_bytes())?;
        }
        Ok(())
    })?;
    let mut manifest = Manifest {
        resume_format: RESUME_FORMAT,
        spill_format: SPILL_FORMAT,
        spill_entries: spill.entries_written(),
        spill_bytes: Some(spill_bytes),
        histograms_bytes: Some(size_of(&histograms_path)?),
        histograms_checksum: Some(in_hexadecimal(&histograms_checksum)),
        manifest_checksum: None,
        ploidy: ploidy.get(),
        inbreeding_bits: inbreeding.iter().map(|f| f.get().to_bits()).collect(),
        hidden_dup: HiddenDupAsked {
            target_fdr_bits: asked_for.target_fdr.get().to_bits(),
            tag_instead_of_dropping: asked_for.tag_instead_of_dropping,
            window_bases: asked_for.window_bases,
            carriers_are_left_out: asked_for.carriers_are_left_out,
        },
        header: HeaderParts::of(metadata),
        refinement: metadata.neighbour_evidence().map(RefinementParts::of),
        walked: walked.map(|walked| {
            walked
                .spans()
                .iter()
                .map(|span| [span.chrom_id, span.start, span.end])
                .collect()
        }),
    };
    manifest.manifest_checksum = Some(manifest.checksum());
    write_then_rename(&directory.join(RESUME_FILE_NAME), |out| {
        serde_json::to_writer_pretty(&mut *out, &manifest).map_err(std::io::Error::other)?;
        out.write_all(b"\n")
    })?;
    // The renames themselves, which some file systems keep in memory for a while. A directory
    // that cannot be synced does not make the files in it any less complete.
    let _ = File::open(directory).and_then(|directory| directory.sync_all());
    Ok(())
}

/// Forces a written file's bytes to the disk, and says how many they are.
fn force_to_the_disk(path: &Path) -> Result<u64, ResumeError> {
    std::fs::OpenOptions::new()
        .append(true)
        .open(path)
        .and_then(|file| {
            file.sync_all()?;
            Ok(file.metadata()?.len())
        })
        .map_err(|source| ResumeError::Write {
            path: path.to_path_buf(),
            source,
        })
}

fn size_of(path: &Path) -> Result<u64, ResumeError> {
    std::fs::metadata(path)
        .map(|file| file.len())
        .map_err(|source| ResumeError::Read {
            path: path.to_path_buf(),
            source,
        })
}

/// Refuses a file of another size than the stopped run wrote; `None` for a manifest that did not
/// record it.
fn check_the_size(path: &Path, written: Option<u64>) -> Result<(), ResumeError> {
    let Some(written) = written else {
        return Ok(());
    };
    let found = size_of(path)?;
    if found == written {
        return Ok(());
    }
    Err(ResumeError::OtherSize {
        path: path.to_path_buf(),
        found,
        written,
    })
}

fn in_hexadecimal(checksum: &Xxh3) -> String {
    format!("{:016x}", checksum.digest())
}

/// The checksum of a file's bytes.
fn checksum_of(path: &Path) -> Result<String, ResumeError> {
    let unreadable = |source| ResumeError::Read {
        path: path.to_path_buf(),
        source,
    };
    let mut file = BufReader::with_capacity(1 << 20, File::open(path).map_err(unreadable)?);
    let mut checksum = Xxh3::new();
    loop {
        let bytes = file.fill_buf().map_err(unreadable)?;
        if bytes.is_empty() {
            return Ok(in_hexadecimal(&checksum));
        }
        checksum.update(bytes);
        let read = bytes.len();
        file.consume(read);
    }
}

/// Refuses contents other than the stopped run wrote. `written` is `None` for a manifest of layout
/// 2, which had no checksums.
fn check_the_contents(
    path: &Path,
    resume_format: u32,
    written: Option<&str>,
    found: impl FnOnce() -> Result<String, ResumeError>,
) -> Result<(), ResumeError> {
    let as_written = match written {
        Some(written) => found()? == written,
        None => resume_format == OLDEST_RESUME_FORMAT,
    };
    if as_written {
        return Ok(());
    }
    Err(ResumeError::Altered {
        path: path.to_path_buf(),
    })
}

/// **Reads the resume point in `directory`** back into what passes two and three take.
///
/// # Errors
///
/// If the manifest or the histograms are missing, unreadable or malformed, if either was written
/// by a build with another layout of the manifest or of the spill, if a value fails its type's
/// check, if there is no spill, if the spill or the histograms are not the size the stopped run
/// wrote, or if the manifest or the histograms do not hold what it wrote.
pub fn load(directory: &Path) -> Result<ResumePoint, ResumeError> {
    let manifest_path = directory.join(RESUME_FILE_NAME);
    let malformed = |source| ResumeError::Manifest {
        path: manifest_path.clone(),
        source,
    };
    let file = File::open(&manifest_path).map_err(|source| ResumeError::Read {
        path: manifest_path.clone(),
        source,
    })?;
    // **The layout is read before the rest**, which another layout may lack or spell otherwise.
    let fields: serde_json::Value =
        serde_json::from_reader(BufReader::new(file)).map_err(malformed)?;
    if let Some(found) = fields["resume_format"].as_u64()
        && !(u64::from(OLDEST_RESUME_FORMAT)..=u64::from(RESUME_FORMAT)).contains(&found)
    {
        return Err(ResumeError::OtherFormat {
            what: "resume manifest",
            found: u32::try_from(found).unwrap_or(u32::MAX),
            expected: RESUME_FORMAT,
        });
    }
    let manifest: Manifest = serde_json::from_value(fields).map_err(malformed)?;
    if manifest.spill_format != SPILL_FORMAT {
        return Err(ResumeError::OtherFormat {
            what: "spill",
            found: manifest.spill_format,
            expected: SPILL_FORMAT,
        });
    }
    check_the_contents(
        &manifest_path,
        manifest.resume_format,
        manifest.manifest_checksum.as_deref(),
        || Ok(manifest.checksum()),
    )?;
    let invalid = |what: &str, why: String| ResumeError::Invalid {
        what: what.to_string(),
        why,
    };
    let ploidy = Ploidy::try_new(manifest.ploidy)
        .map_err(|why| invalid("the ploidy", format!("{why:?}")))?;
    let inbreeding = manifest
        .inbreeding_bits
        .iter()
        .map(|&bits| {
            InbreedingF::try_new(f64::from_bits(bits))
                .map_err(|why| invalid("an inbreeding coefficient", format!("{why:?}")))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let asked_for = WhatTheOperatorAskedFor {
        target_fdr: TargetFdr::try_new(f64::from_bits(manifest.hidden_dup.target_fdr_bits))
            .map_err(|why| invalid("the target FDR", why.to_string()))?,
        tag_instead_of_dropping: manifest.hidden_dup.tag_instead_of_dropping,
        window_bases: manifest.hidden_dup.window_bases,
        carriers_are_left_out: manifest.hidden_dup.carriers_are_left_out,
    };
    let samples = manifest.header.sample_names.len();
    if inbreeding.len() != samples {
        return Err(invalid(
            "the inbreeding coefficients",
            format!("{} for {samples} samples", inbreeding.len()),
        ));
    }
    let walked = manifest
        .walked
        .map(|spans| {
            let bounds = manifest
                .header
                .contigs
                .iter()
                .map(|contig| {
                    Ok(ContigBounds {
                        name: &contig.name,
                        length: u32::try_from(contig.length).map_err(|_| {
                            invalid(
                                "a contig's length",
                                format!("{} is {} bases", contig.name, contig.length),
                            )
                        })?,
                    })
                })
                .collect::<Result<Vec<_>, ResumeError>>()?;
            let spans = spans
                .into_iter()
                .map(|[chrom_id, start, end]| Region {
                    chrom_id,
                    start,
                    end,
                })
                .collect();
            GenomeRegions::from_normalized_spans(spans, &bounds)
                .map_err(|why| invalid("the regions walked", format!("{why:?}")))
        })
        .transpose()?;
    let metadata = manifest
        .header
        .into_metadata(manifest.refinement, &inbreeding)?;
    let spill = SpillFile::finished_in(directory, manifest.spill_entries)
        .map_err(|source| ResumeError::Spill { source })?;
    check_the_size(&directory.join(SPILL_FILE_NAME), manifest.spill_bytes)?;
    let histograms_path = directory.join(HISTOGRAMS_FILE_NAME);
    check_the_size(&histograms_path, manifest.histograms_bytes)?;
    check_the_contents(
        &histograms_path,
        manifest.resume_format,
        manifest.histograms_checksum.as_deref(),
        || checksum_of(&histograms_path),
    )?;
    let histograms = read_histograms(&histograms_path, samples)?;
    Ok(ResumePoint {
        spill,
        histograms,
        inbreeding,
        asked_for,
        metadata,
        ploidy,
        walked,
    })
}

/// The histograms' file, one line a sample, every sample once and in order.
fn read_histograms(path: &Path, samples: usize) -> Result<Vec<SampleHistogram>, ResumeError> {
    let file = File::open(path).map_err(|source| ResumeError::Read {
        path: path.to_path_buf(),
        source,
    })?;
    let mut histograms = Vec::with_capacity(samples);
    for (index, line) in BufReader::with_capacity(1 << 20, file).lines().enumerate() {
        let line = line.map_err(|source| ResumeError::Read {
            path: path.to_path_buf(),
            source,
        })?;
        let malformed = |why: String| ResumeError::Histograms {
            path: path.to_path_buf(),
            line: index + 1,
            why,
        };
        let (sample, histogram) = read_the_histogram(&line).map_err(malformed)?;
        if sample != index {
            return Err(malformed(format!(
                "sample {sample} where sample {index} was due"
            )));
        }
        histograms.push(histogram);
    }
    if histograms.len() != samples {
        return Err(ResumeError::Histograms {
            path: path.to_path_buf(),
            line: histograms.len(),
            why: format!("{} histograms for {samples} samples", histograms.len()),
        });
    }
    Ok(histograms)
}

/// Writes `path` under a temporary name beside it, then renames it into place.
fn write_then_rename(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<File>) -> std::io::Result<()>,
) -> Result<(), ResumeError> {
    let mut temporary = path.as_os_str().to_owned();
    temporary.push(".partial");
    let temporary = PathBuf::from(temporary);
    let written = (|| {
        let mut out = BufWriter::new(File::create(&temporary)?);
        write(&mut out)?;
        out.into_inner()
            .map_err(|error| error.into_error())?
            .sync_all()?;
        std::fs::rename(&temporary, path)
    })();
    written.map_err(|source| {
        // On a full disk, its bytes are ones the VCF may need.
        let _ = std::fs::remove_file(&temporary);
        ResumeError::Write {
            path: path.to_path_buf(),
            source,
        }
    })
}

/// **The manifest, as written.** Plain data, every float as its bit pattern; read back through
/// the types' own checks.
#[derive(Serialize, Deserialize)]
struct Manifest {
    resume_format: u32,
    spill_format: u32,
    spill_entries: u64,
    /// The spill's size; absent in a manifest written before it was kept, as is the next one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    spill_bytes: Option<u64>,
    /// The histograms' file's size.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    histograms_bytes: Option<u64>,
    /// The checksum of the histograms' file; absent in layout 2, as is the next one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    histograms_checksum: Option<String>,
    /// The checksum of everything else in this manifest ([`Manifest::checksum`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    manifest_checksum: Option<String>,
    ploidy: u8,
    inbreeding_bits: Vec<u64>,
    hidden_dup: HiddenDupAsked,
    header: HeaderParts,
    refinement: Option<RefinementParts>,
    /// The regions the run walked, each as contig index, first and last base (1-based); absent in a
    /// manifest written before they were kept.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    walked: Option<Vec<[u32; 3]>>,
}

impl Manifest {
    /// **The checksum of every value but itself**, taken over the manifest written compactly
    /// without it. Spaces and line breaks do not count, and a value of any kind does.
    fn checksum(&self) -> String {
        let mut checksum = Xxh3::new();
        let mut value = serde_json::to_value(self).expect("plain data is always JSON");
        if let Some(fields) = value.as_object_mut() {
            fields.remove("manifest_checksum");
        }
        checksum.update(value.to_string().as_bytes());
        in_hexadecimal(&checksum)
    }
}

#[derive(Serialize, Deserialize)]
struct HiddenDupAsked {
    target_fdr_bits: u64,
    tag_instead_of_dropping: bool,
    window_bases: u64,
    carriers_are_left_out: bool,
}

#[derive(Serialize, Deserialize)]
struct ContigParts {
    name: String,
    length: u64,
    md5: Option<[u8; 16]>,
}

#[derive(Serialize, Deserialize)]
struct HeaderParts {
    contigs: Vec<ContigParts>,
    sample_names: Vec<String>,
    command_line: String,
    reference_path: String,
    log_file_name: String,
    parameters_source: String,
    low_base_quality_test: bool,
}

impl HeaderParts {
    fn of(metadata: &VcfHeaderMetadata) -> Self {
        Self {
            contigs: metadata
                .contigs()
                .iter()
                .map(|contig| ContigParts {
                    name: contig.name.clone(),
                    length: contig.length,
                    md5: contig.md5,
                })
                .collect(),
            sample_names: metadata.sample_names().to_vec(),
            command_line: metadata.command_line().to_string(),
            reference_path: metadata.reference_path().to_string(),
            log_file_name: metadata.log_file_name().to_string(),
            parameters_source: metadata.parameters_source().to_string(),
            low_base_quality_test: metadata.low_base_quality_test(),
        }
    }

    fn into_metadata(
        self,
        refinement: Option<RefinementParts>,
        inbreeding: &[InbreedingF],
    ) -> Result<VcfHeaderMetadata, ResumeError> {
        let metadata = VcfHeaderMetadata::try_new(
            self.contigs
                .into_iter()
                .map(|contig| HeaderContig {
                    name: contig.name,
                    length: contig.length,
                    md5: contig.md5,
                })
                .collect(),
            self.sample_names,
            self.command_line,
            self.reference_path,
            self.log_file_name,
            self.parameters_source,
        )
        .map_err(|why| ResumeError::Invalid {
            what: "the header".to_string(),
            why: why.to_string(),
        })?;
        let metadata = if self.low_base_quality_test {
            metadata.the_low_base_quality_test_ran()
        } else {
            metadata
        };
        Ok(match refinement {
            Some(parts) => {
                metadata.the_neighbour_evidence_decision(parts.into_decision(inbreeding)?)
            }
            None => metadata,
        })
    }
}

#[derive(Serialize, Deserialize)]
struct RefinementParts {
    ran: bool,
    why: String,
    core_bases: u64,
    margin_bases: u64,
    margin_floor_bases: u64,
    /// The shortest core (`--refine-core-floor`); absent in a manifest written before cores could
    /// be shorter than the margin floor, which is then the core floor too.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    core_floor_bases: Option<u64>,
    /// Whether the core floor was set on its own (`--refine-core-floor`), so a resumed run given a
    /// new `--refine-window-floor` keeps it rather than moving it with the margin floor. Absent in a
    /// manifest written before this was recorded: there a core floor other than the margin floor
    /// was set on its own, and one equal to it is taken as not set, as it is by default.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    core_floor_given: Option<bool>,
    budget_bytes: u64,
    /// The far margins' walked records a kb, in thousandths (`--refine-margin-density`); absent
    /// where every record is walked, as in a manifest written before margins could be thinned.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    margin_density_thousandths: Option<u32>,
    path_agreement_bits: u64,
    reads_in_draw: bool,
    /// Each sample's duplicated segments, in the run's sample order, so that the
    /// resumed run too leaves each sample as calling wrote it inside its own. Empty for a run given
    /// none.
    duplicated: Vec<Vec<DuplicatedParts>>,
}

/// One duplicated segment of one sample; positions 1-based, both ends inside.
#[derive(Serialize, Deserialize)]
struct DuplicatedParts {
    contig: u32,
    first: u64,
    last: u64,
    copies_bits: u64,
    probability_bits: u64,
}

impl DuplicatedParts {
    fn of(contig: u32, segment: &DuplicatedSegment) -> Self {
        Self {
            contig,
            first: segment.first,
            last: segment.last,
            copies_bits: segment.copies.to_bits(),
            probability_bits: segment.probability.to_bits(),
        }
    }

    fn into_segment(self) -> (u32, DuplicatedSegment) {
        (
            self.contig,
            DuplicatedSegment {
                first: self.first,
                last: self.last,
                copies: f64::from_bits(self.copies_bits),
                probability: f64::from_bits(self.probability_bits),
            },
        )
    }
}

impl RefinementParts {
    fn of(decision: &NeighbourEvidenceDecision) -> Self {
        Self {
            ran: decision.ran,
            why: decision.why.clone(),
            core_bases: decision.sizes.core_bases,
            margin_bases: decision.sizes.margin_bases,
            margin_floor_bases: decision.sizes.margin_floor_bases,
            core_floor_bases: Some(decision.sizes.core_floor_bases),
            core_floor_given: Some(decision.core_floor_given),
            budget_bytes: decision.sizes.budget_bytes,
            margin_density_thousandths: decision
                .sizes
                .thinning
                .map(|thinning| thinning.thousandths_per_kb.get()),
            path_agreement_bits: decision.path_agreement.get().to_bits(),
            reads_in_draw: decision.reads_in_draw,
            duplicated: decision
                .duplicated
                .iter()
                .map(|sample| {
                    sample
                        .iter()
                        .map(|(contig, segment)| DuplicatedParts::of(contig, segment))
                        .collect()
                })
                .collect(),
        }
    }

    /// The decision back; its inbreeding is the run's, which the manifest keeps once.
    fn into_decision(
        self,
        inbreeding: &[InbreedingF],
    ) -> Result<NeighbourEvidenceDecision, ResumeError> {
        let path_agreement = PathAgreement::try_new(f64::from_bits(self.path_agreement_bits))
            .ok_or_else(|| ResumeError::Invalid {
                what: "the phase path agreement".to_string(),
                why: "not a share in (0, 1]".to_string(),
            })?;
        let duplicated: Vec<DuplicatedSegments> = self
            .duplicated
            .into_iter()
            .map(|sample| {
                DuplicatedSegments::from_segments(
                    sample.into_iter().map(DuplicatedParts::into_segment),
                )
            })
            .collect();
        if !duplicated.is_empty() && duplicated.len() != inbreeding.len() {
            return Err(ResumeError::Invalid {
                what: "the duplicated segments".to_string(),
                why: format!("{} for {} samples", duplicated.len(), inbreeding.len()),
            });
        }
        Ok(NeighbourEvidenceDecision {
            ran: self.ran,
            why: self.why,
            inbreeding_by_sample: inbreeding.iter().map(|f| f.get()).collect(),
            sizes: WindowSizes {
                core_bases: self.core_bases,
                margin_bases: self.margin_bases,
                margin_floor_bases: self.margin_floor_bases,
                core_floor_bases: self.core_floor_bases.unwrap_or(self.margin_floor_bases),
                budget_bytes: self.budget_bytes,
                thinning: self
                    .margin_density_thousandths
                    .and_then(std::num::NonZeroU32::new)
                    .map(|thousandths_per_kb| MarginThinning { thousandths_per_kb }),
            },
            path_agreement,
            reads_in_draw: self.reads_in_draw,
            core_floor_given: self.core_floor_given.unwrap_or_else(|| {
                self.core_floor_bases
                    .is_some_and(|core_floor| core_floor != self.margin_floor_bases)
            }),
            // The memory check is not kept: a resumed run reads its own limit, and names its own
            // scratch directory.
            memory_watch: crate::neighbour_evidence::peak::MemoryWatch::default(),
            duplicated: duplicated.into(),
        })
    }
}

/// **Why a resume point could not be written or read.**
#[derive(Debug, Error)]
pub enum ResumeError {
    /// A file of the resume point could not be written.
    #[error("the resume point's `{}` could not be written", path.display())]
    Write {
        /// The file.
        path: PathBuf,
        /// What the file system said.
        #[source]
        source: std::io::Error,
    },
    /// A file of the resume point could not be read.
    #[error(
        "the resume point's `{}` could not be read: was the run stopped before calling ended?",
        path.display()
    )]
    Read {
        /// The file.
        path: PathBuf,
        /// What the file system said.
        #[source]
        source: std::io::Error,
    },
    /// The manifest is not one this build wrote.
    #[error("the resume manifest `{}` could not be read", path.display())]
    Manifest {
        /// The manifest.
        path: PathBuf,
        /// What the JSON reader said.
        #[source]
        source: serde_json::Error,
    },
    /// The manifest or the spill was written by a build with another layout.
    #[error(
        "the {what} was written in layout {found} and this pvc reads layout {expected}: resume \
         with the pvc that made the run"
    )]
    OtherFormat {
        /// The manifest or the spill.
        what: &'static str,
        /// The layout found.
        found: u32,
        /// The layout this build reads.
        expected: u32,
    },
    /// A histogram line is malformed.
    #[error("line {line} of `{}`: {why}", path.display())]
    Histograms {
        /// The histograms' file.
        path: PathBuf,
        /// The line, from 1.
        line: usize,
        /// What was wrong.
        why: String,
    },
    /// A value failed its type's check.
    #[error("{what} in the resume manifest is not valid: {why}")]
    Invalid {
        /// Which value.
        what: String,
        /// Why.
        why: String,
    },
    /// A file is not the size the stopped run wrote.
    #[error(
        "`{}` is {found} bytes and the stopped run wrote {written}: it is damaged, or was copied \
         only in part",
        path.display()
    )]
    OtherSize {
        /// The file.
        path: PathBuf,
        /// Its size now.
        found: u64,
        /// The size written.
        written: u64,
    },
    /// A file does not hold what the stopped run wrote in it.
    #[error(
        "`{}` does not hold what the stopped run wrote in it: it was damaged, or edited. \
         Put back the original, or call the samples again. To finish the run with other refinement \
         settings, give them to `pvc resume-calling` as options",
        path.display()
    )]
    Altered {
        /// The file.
        path: PathBuf,
    },
    /// The spill is not in the directory.
    #[error("the run's spill is not in the scratch directory")]
    Spill {
        /// What opening it said.
        #[source]
        source: SpillFileError,
    },
}

#[cfg(test)]
mod tests;
