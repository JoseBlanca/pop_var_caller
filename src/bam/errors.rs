//! Errors raised while finding or loading an alignment file's index.

use std::path::{Path, PathBuf};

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
    /// beside its inputs), so the message names the command that does: see [`index_command`].
    #[error(
        "input alignment file '{path}' has no index; build one with `{}`",
        index_command(path)
    )]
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

/// The command that builds `path`'s index. **A BAM gets `samtools index -c`, a CSI index**: plain
/// `samtools index` writes a `.bai`, which cannot hold a contig longer than 512 Mbp (2^29 bases),
/// and plant references have such contigs; a CSI index holds any length, and pvc reads either. A
/// CRAM gets plain `samtools index`, which writes a `.crai` whatever the contig lengths.
fn index_command(path: &Path) -> String {
    // The same test as `AlignmentFileKind::from_path`, which admitted the file.
    if path.extension().and_then(|extension| extension.to_str()) == Some("cram") {
        format!("samtools index {}", path.display())
    } else {
        format!("samtools index -c {}", path.display())
    }
}
