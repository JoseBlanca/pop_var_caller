//! Errors raised while finding or loading an alignment file's index.

use std::path::PathBuf;

use thiserror::Error;

/// Errors raised by [`crate::bam::index_preflight::load_alignment_index`].
///
/// The variants here are deliberately CLI-vocabulary-free (no `--flag`
/// names). The CLI layer wraps them into user-facing error variants
/// that name the responsible flag — keeps `crate::bam` independent of
/// any single caller's argument surface.
#[derive(Error, Debug)]
#[non_exhaustive]
pub enum AlignmentIndexError {
    /// An input alignment file has no index next to it. pvc never builds one (it writes nothing
    /// beside its inputs), so the message names the command that does.
    #[error("input alignment file '{path}' has no index; build one with `samtools index {path}`")]
    MissingAlignmentIndex { path: PathBuf },

    /// Loading a previously-built alignment index from disk
    /// failed (corrupted index, permission denied, …). Surfaced
    /// for both CRAM (`.crai`) and BAM (`.csi`/`.bai`) inputs.
    #[error("failed to load alignment index '{index_path}' for '{path}': {source}")]
    LoadFailed {
        path: PathBuf,
        index_path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    /// Input's extension is neither `.cram` nor `.bam`. Pre-flight
    /// does not sniff file magic — an explicit extension is required.
    #[error(
        "input alignment file '{path}' has an unsupported extension \
         (expected .cram or .bam)"
    )]
    UnsupportedExtension { path: PathBuf },
}
