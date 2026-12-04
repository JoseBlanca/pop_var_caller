//! Test fixture: build the index beside a BAM or CRAM a test has just written.
//!
//! pvc itself never builds an index (`index_preflight.rs` says why); the tests still need one
//! beside every fixture file they open, and running `samtools` from a test is not an option.
//! A BAM gets a `.csi`, a CRAM a `.crai`, each at `<file>.<ext>`.

use std::path::Path;

use noodles_csi::binning_index::Indexer;
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex;
use noodles_sam::alignment::Record as _;

use crate::bam::index_preflight::AlignmentFileKind;

/// `.csi` min-shift: 16 kbp leaf bins, as `.bai` has.
const CSI_MIN_SHIFT: u8 = 14;

/// `.csi` depth: contigs up to about 2^(14 + 3 × 6) = 4.3 Gbp.
const CSI_DEPTH: u8 = 6;

/// Build the index beside `input`: a `.crai` for a CRAM, a `.csi` for a BAM.
///
/// # Panics
///
/// If `input`'s extension is neither `.bam` nor `.cram`.
pub(crate) fn build_index(input: &Path) -> std::io::Result<()> {
    match AlignmentFileKind::from_path(input) {
        Some(AlignmentFileKind::Cram) => {
            let index = noodles_cram::fs::index(input)?;
            noodles_cram::crai::fs::write(append_extension(input, "crai"), &index)
        }
        Some(AlignmentFileKind::Bam) => build_csi(input),
        None => panic!("{} is neither a BAM nor a CRAM", input.display()),
    }
}

/// Scan the BAM once and feed one chunk per record into a `.csi` indexer.
fn build_csi(bam_path: &Path) -> std::io::Result<()> {
    let mut reader = noodles_bam::io::reader::Builder.build_from_path(bam_path)?;
    let header = reader.read_header()?;
    let reference_sequence_count = header.reference_sequences().len();
    let mut indexer: Indexer<BinnedIndex> = Indexer::new(CSI_MIN_SHIFT, CSI_DEPTH);

    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = noodles_bam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let alignment_context = match (
            record.reference_sequence_id().transpose()?,
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(id), Some(start), Some(end)) => {
                Some((id, start, end, !record.flags().is_unmapped()))
            }
            _ => None,
        };
        indexer.add_record(alignment_context, Chunk::new(chunk_start, chunk_end))?;
        chunk_start = chunk_end;
    }

    let index = indexer.build(reference_sequence_count);
    noodles_csi::fs::write(append_extension(bam_path, "csi"), &index)
}

/// `sample.bam` → `sample.bam.<ext>`.
fn append_extension(base: &Path, ext: &str) -> std::path::PathBuf {
    let mut s = base.as_os_str().to_owned();
    s.push(".");
    s.push(ext);
    s.into()
}
