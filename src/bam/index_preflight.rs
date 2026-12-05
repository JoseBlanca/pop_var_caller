//! Alignment-index lookup: find the index next to each input BAM or CRAM and load it.
//!
//! The reader (`crate::read::input`) needs an index next to every
//! alignment file, because it jumps to each region it reads rather
//! than streaming the file from the start. A file without one is
//! refused, and the message names the command that builds it
//! (`samtools index`). **pvc never builds an index itself**: it writes
//! nothing beside its inputs. (`--build-index-if-missing` did, until it
//! was removed on 2026-12-04: it saved one command, and building a
//! CRAM index through `noodles_cram::fs::index` panics on a CRAM whose
//! slices span contigs.)
//!
//! Both CRAM (`.cram` + `.crai`) and BAM (`.bam` + `.csi`/`.bai`)
//! inputs are accepted.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::bam::errors::AlignmentIndexError;

// ---------------------------------------------------------------------
// BAM index policy constants
// ---------------------------------------------------------------------

/// Read-side preference order when both `.csi` and `.bai` exist
/// next to a BAM input and neither is newer than the other (the
/// newer one wins otherwise — see [`existing_index_for`]). `.csi` wins
/// the tie because it has no 512 Mbp
/// per-contig length cap (some plant references exceed this);
/// `.bai` is accepted on read as a fallback for compatibility
/// with existing data sets. See
/// [`existing_index_for`] for the consuming policy.
pub const BAM_INDEX_READ_PREFERENCE: &[&str] = &["csi", "bai"];

// ---------------------------------------------------------------------
// Pre-loaded alignment index (shared across rayon workers)
// ---------------------------------------------------------------------

/// Pre-loaded alignment index for a single input file, shareable
/// across rayon workers via the `Arc` payload.
///
/// Drivers that need per-region random access call
/// [`load_alignment_index`] once per input when it is opened
/// (`crate::read::input`), wrap the result in this enum, and hold it for
/// the life of the run. Each worker pays one `Arc::clone` to get its
/// own handle on the already-parsed index; no per-worker disk reads or
/// re-parsing.
///
/// For BAM inputs we keep the on-disk format we loaded — either
/// `.csi` or `.bai` — because the cohort driver wraps the payload
/// in a per-format BAM-side enum before handing it to the
/// indexed-record-stream opener. Both index formats satisfy
/// noodles' [`noodles_csi::binning_index::BinningIndex`] trait, so
/// the merge cares only about the on-disk file that's available
/// locally.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum AlignmentIndex {
    Crai(Arc<noodles_cram::crai::Index>),
    BamCsi(Arc<noodles_csi::Index>),
    BamBai(Arc<noodles_bam::bai::Index>),
}

/// Load an alignment index from disk. The expected location is the
/// canonical sibling path (`<input>.crai` for CRAM, `<input>.csi`
/// preferred or `<input>.bai` fallback for BAM), or the same with the
/// input's extension replaced (`sample.bai`); missing or
/// malformed indexes surface as the typed
/// [`AlignmentIndexError`] variants `MissingAlignmentIndex`,
/// `LoadFailed`, or `UnsupportedExtension`.
pub fn load_alignment_index(input: &Path) -> Result<AlignmentIndex, AlignmentIndexError> {
    let kind = AlignmentFileKind::from_path(input).ok_or_else(|| {
        AlignmentIndexError::UnsupportedExtension {
            path: input.to_path_buf(),
        }
    })?;
    // Reuse `existing_index_for` so the `.csi`-preferred / `.bai`-fallback policy lives in exactly
    // one place. For BAM, this returns the actual on-disk path that exists; we then parse it with
    // the matching index reader.
    let index_path = existing_index_for(input, kind).ok_or_else(|| {
        AlignmentIndexError::MissingAlignmentIndex {
            path: input.to_path_buf(),
        }
    })?;
    match kind {
        AlignmentFileKind::Cram => {
            let index = noodles_cram::crai::fs::read(&index_path).map_err(|source| {
                AlignmentIndexError::LoadFailed {
                    path: input.to_path_buf(),
                    index_path: index_path.clone(),
                    source,
                }
            })?;
            Ok(AlignmentIndex::Crai(Arc::new(index)))
        }
        AlignmentFileKind::Bam => {
            // `existing_index_for` picks the newer of `.csi` and `.bai`
            // when both are present (`.csi` on a tie); dispatch on the
            // resolved path's extension.
            let ext = index_path.extension().and_then(|e| e.to_str());
            if ext == Some("csi") {
                let index = noodles_csi::fs::read(&index_path).map_err(|source| {
                    AlignmentIndexError::LoadFailed {
                        path: input.to_path_buf(),
                        index_path: index_path.clone(),
                        source,
                    }
                })?;
                Ok(AlignmentIndex::BamCsi(Arc::new(index)))
            } else {
                let index = noodles_bam::bai::fs::read(&index_path).map_err(|source| {
                    AlignmentIndexError::LoadFailed {
                        path: input.to_path_buf(),
                        index_path: index_path.clone(),
                        source,
                    }
                })?;
                Ok(AlignmentIndex::BamBai(Arc::new(index)))
            }
        }
    }
}

// ---------------------------------------------------------------------
// Internals
// ---------------------------------------------------------------------

/// Classification of a mapped-read input file, derived from its
/// extension only. We do not sniff the file's magic bytes — an
/// explicit extension is required.
///
/// `pub(crate)` so the reader (`crate::read::input`) dispatches on the
/// same rule rather than a second "which format is this path" test
/// that could drift from this one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AlignmentFileKind {
    Cram,
    Bam,
}

impl AlignmentFileKind {
    pub(crate) fn from_path(path: &Path) -> Option<Self> {
        match path.extension().and_then(|ext| ext.to_str()) {
            Some("cram") => Some(Self::Cram),
            Some("bam") => Some(Self::Bam),
            _ => None,
        }
    }
}

/// Resolve the alignment index that already exists for `input`,
/// if any: the most recently modified of the candidates on disk, and
/// among candidates written in the same moment the first in order —
/// for BAM, [`BAM_INDEX_READ_PREFERENCE`] (`.csi` before `.bai`).
///
/// Each format is looked for under two names, as htslib looks: the extension appended
/// (`sample.bam.bai`, which samtools writes) and then the extension replaced (`sample.bai`,
/// which Picard and GATK write).
fn existing_index_for(input: &Path, kind: AlignmentFileKind) -> Option<PathBuf> {
    let extensions: &[&str] = match kind {
        AlignmentFileKind::Cram => &["crai"],
        AlignmentFileKind::Bam => BAM_INDEX_READ_PREFERENCE,
    };
    // **The newest wins; the order above breaks a tie.** An index older than another beside
    // the same file was most likely built before the data was rewritten — a `.csi` was built,
    // the BAM was regenerated, `samtools index` wrote a `.bai` — and reading through stale
    // offsets can drop the reads at a contig's tail without a message.
    let mut newest: Option<(PathBuf, Option<std::time::SystemTime>)> = None;
    for candidate in extensions
        .iter()
        .flat_map(|ext| [append_extension(input, ext), input.with_extension(ext)])
    {
        let Ok(metadata) = std::fs::metadata(&candidate) else {
            continue;
        };
        let modified = metadata.modified().ok();
        let newer = match &newest {
            None => true,
            Some((_, best)) => modified > *best,
        };
        if newer {
            newest = Some((candidate, modified));
        }
    }
    newest.map(|(path, _)| path)
}

/// Append `.<ext>` to a path. Unlike [`Path::with_extension`], this
/// keeps the existing extension intact — `sample.cram` becomes
/// `sample.cram.crai`, not `sample.crai`.
fn append_extension(base: &Path, ext: &str) -> PathBuf {
    let mut s = base.as_os_str().to_owned();
    s.push(".");
    s.push(ext);
    PathBuf::from(s)
}

// ---------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use std::fs::File;
    use std::io::Write;

    use tempfile::TempDir;

    use super::*;

    /// Write a one-byte placeholder file. Finding an index only checks
    /// path existence; the file's content does not need to be a valid
    /// CRAM or BAM for these tests.
    fn touch(path: &Path) {
        let mut f = File::create(path).expect("create placeholder");
        f.write_all(b"x").expect("write placeholder");
    }

    // --- BAM-side tests ----------------------------------------------

    /// Set `path`'s modification time to `seconds` after an arbitrary fixed moment.
    fn modified_at(path: &Path, seconds: u64) {
        let moment =
            std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_700_000_000 + seconds);
        File::options()
            .write(true)
            .open(path)
            .expect("open to set the time")
            .set_modified(moment)
            .expect("set the modification time");
    }

    #[test]
    fn existing_index_for_prefers_csi_over_bai_when_both_present() {
        let dir = TempDir::new().expect("tempdir");
        let bam = dir.path().join("sample.bam");
        let csi = dir.path().join("sample.bam.csi");
        let bai = dir.path().join("sample.bam.bai");
        touch(&bam);
        touch(&csi);
        touch(&bai);
        // Written in the same moment: the preference order decides.
        modified_at(&csi, 60);
        modified_at(&bai, 60);

        // Both exist; existing_index_for must return the .csi one.
        let picked = existing_index_for(&bam, AlignmentFileKind::Bam).expect("some index");
        assert_eq!(picked, csi, ".csi must win over .bai when both exist");
    }

    /// **The newer of two indexes is read**, whichever its format. The case this guards: a
    /// `sample.bam.csi` was built, the BAM was then regenerated and `samtools index` wrote
    /// `sample.bam.bai` — and the stale `.csi`, preferred by format alone, was read, its offsets
    /// pointing into a file that had changed under them.
    #[test]
    fn the_newer_of_two_indexes_is_read() {
        let dir = TempDir::new().expect("tempdir");
        let bam = dir.path().join("sample.bam");
        let csi = dir.path().join("sample.bam.csi");
        let bai = dir.path().join("sample.bam.bai");
        touch(&bam);
        touch(&csi);
        touch(&bai);

        modified_at(&csi, 0);
        modified_at(&bai, 60);
        assert_eq!(
            existing_index_for(&bam, AlignmentFileKind::Bam),
            Some(bai.clone()),
            "an older .csi was read over a newer .bai",
        );

        modified_at(&csi, 120);
        assert_eq!(existing_index_for(&bam, AlignmentFileKind::Bam), Some(csi),);
    }

    /// **An index named by replacing the data file's extension is found**, as htslib finds it:
    /// Picard and GATK write `sample.bai` beside `sample.bam`. Not finding it, a run refused the
    /// file as unindexed.
    #[test]
    fn an_index_named_by_replacing_the_extension_is_found() {
        for (data, index) in [
            ("sample.bam", "sample.bai"),
            ("sample.bam", "sample.csi"),
            ("sample.cram", "sample.crai"),
        ] {
            let dir = TempDir::new().expect("tempdir");
            let data = dir.path().join(data);
            let index = dir.path().join(index);
            touch(&data);
            touch(&index);
            let kind = AlignmentFileKind::from_path(&data).expect("a known extension");
            assert_eq!(
                existing_index_for(&data, kind),
                Some(index.clone()),
                "{} beside {} was not found",
                index.display(),
                data.display(),
            );
        }
    }

    // --- load_alignment_index direct unit tests ----------------
    //
    // The function is `pub`; integration tests only exercise one
    // configuration each. A regression that reversed the csi/bai
    // preference, dropped the bai fallback, or changed the
    // missing-index path would slip past the integration tests
    // and fail diffusely. These tests pin each branch in turn.

    #[test]
    fn load_alignment_index_returns_bam_csi_when_csi_present() {
        let dir = TempDir::new().expect("tempdir");
        let bam = dir.path().join("sample.bam");
        let csi = dir.path().join("sample.bam.csi");
        touch(&bam);
        // The on-disk .csi here is a placeholder one-byte file
        // (the loader will fail on parse). We assert that the
        // loader picked the .csi *path* via the LoadFailed error
        // — the typed surface tells us which file was tried.
        touch(&csi);

        let err = load_alignment_index(&bam).expect_err("parse fails on placeholder bytes");
        match err {
            AlignmentIndexError::LoadFailed {
                path,
                index_path,
                source: _,
            } => {
                assert_eq!(path, bam);
                assert_eq!(
                    index_path, csi,
                    "loader must have picked the .csi path, not the .bai"
                );
            }
            other => panic!("unexpected error variant: {other:?}"),
        }
    }

    #[test]
    fn load_alignment_index_falls_back_to_bai_when_no_csi() {
        let dir = TempDir::new().expect("tempdir");
        let bam = dir.path().join("sample.bam");
        let bai = dir.path().join("sample.bam.bai");
        touch(&bam);
        // Only .bai present; the .csi-preferred policy must
        // still locate .bai as the fallback.
        touch(&bai);

        let err = load_alignment_index(&bam).expect_err("parse fails on placeholder bytes");
        match err {
            AlignmentIndexError::LoadFailed {
                path,
                index_path,
                source: _,
            } => {
                assert_eq!(path, bam);
                assert_eq!(index_path, bai, ".bai must be picked when .csi is absent");
            }
            other => panic!("unexpected error variant: {other:?}"),
        }
    }

    #[test]
    fn load_alignment_index_errors_with_missing_alignment_index_when_no_bam_index() {
        let dir = TempDir::new().expect("tempdir");
        let bam = dir.path().join("sample.bam");
        touch(&bam);
        // No .csi, no .bai. Loader must surface a typed
        // MissingAlignmentIndex whose message names the fix.
        let err = load_alignment_index(&bam).expect_err("must fail on missing index");
        assert_eq!(
            err.to_string(),
            format!(
                "input alignment file '{0}' has no index; build one with `samtools index -c {0}`",
                bam.display()
            ),
        );
        match err {
            AlignmentIndexError::MissingAlignmentIndex { path } => assert_eq!(path, bam),
            other => panic!("unexpected error variant: {other:?}"),
        }
    }

    /// A CRAM's refusal names plain `samtools index`, which writes a `.crai`; the `-c` a BAM's
    /// names is for the `.bai` length limit, which a `.crai` does not have.
    #[test]
    fn load_alignment_index_errors_with_missing_alignment_index_when_no_cram_index() {
        let dir = TempDir::new().expect("tempdir");
        let cram = dir.path().join("sample.cram");
        touch(&cram);
        let err = load_alignment_index(&cram).expect_err("must fail on missing index");
        assert_eq!(
            err.to_string(),
            format!(
                "input alignment file '{0}' has no index; build one with `samtools index {0}`",
                cram.display()
            ),
        );
    }

    #[test]
    fn load_alignment_index_rejects_unsupported_extension() {
        let dir = TempDir::new().expect("tempdir");
        let input = dir.path().join("sample.sam");
        touch(&input);

        let err = load_alignment_index(&input).expect_err("must reject .sam");
        match err {
            AlignmentIndexError::UnsupportedExtension { path } => {
                assert_eq!(path, input);
            }
            other => panic!("unexpected error variant: {other:?}"),
        }
    }
}
