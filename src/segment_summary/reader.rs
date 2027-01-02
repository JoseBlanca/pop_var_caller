//! Reading a segment summary out of a psp, without reading its records.

use std::path::{Path, PathBuf};

use super::encoding::{
    BlockExtent, Columns, Damage, Head, TAIL_BYTES, Tail, VERSION, decode_block, decode_head,
    decode_tail,
};
use super::{BlockPlace, SummaryBlock};
use crate::psp::{ContigIdentity, Header, PspReadError, PspReader};
use crate::window_coverage::SampleHistogram;

/// Why a psp gave no segment summary.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SegmentSummaryError {
    /// The psp itself cannot be read.
    #[error(transparent)]
    Psp(#[from] PspReadError),

    /// The psp was written before `generate-psps` gathered summaries. Everything else in it is
    /// good.
    #[error(
        "{} holds no segment summary; write the psp again with generate-psps, which gathers it \
         from the alignment files",
        path.display()
    )]
    NoSummary { path: PathBuf },

    /// The summary is of a layout this build does not read.
    #[error(
        "the segment summary in {} is of version {found} and this pvc reads version {VERSION}; \
         write the psp again with this pvc's generate-psps",
        path.display()
    )]
    AnotherVersion { path: PathBuf, found: u16 },

    /// The bytes are not what the writer wrote.
    #[error(
        "the segment summary in {} is damaged: {reason}; write the psp again with generate-psps",
        path.display()
    )]
    Damaged { path: PathBuf, reason: &'static str },
}

/// **One sample's segment summary, open in its psp.**
///
/// Opening reads the psp's header, block index and footer, as any reader of a psp does, and the
/// summary's own head. [`read_block`](Self::read_block) then takes one seek and one read. No record
/// is ever read, and a reader keeps nothing of a block: what a cohort holds is the blocks its caller does.
#[derive(Debug)]
pub struct SegmentSummaryReader {
    psp: PspReader,
    path: PathBuf,
    /// Where the summary starts, counted from the trailer's first byte.
    starts_at: u64,
    histogram: SampleHistogram,
    blocks: Vec<BlockExtent>,
}

/// **Working space of [`SegmentSummaryReader::read_block`]**, for any reader: kept by the caller, so that a
/// cohort needs as many as the blocks it decodes at once and not one a sample.
#[derive(Debug, Default)]
pub struct BlockBuffers {
    compressed: Vec<u8>,
    columns: Columns,
}

impl SegmentSummaryReader {
    /// Open the summary in the psp at `path`.
    ///
    /// # Errors
    ///
    /// [`SegmentSummaryError::NoSummary`] for a psp written before summaries were gathered, and the
    /// other variants for a psp or a summary that cannot be read.
    pub fn open(path: &Path) -> Result<Self, SegmentSummaryError> {
        let psp = PspReader::open(path)?;
        let path = path.to_path_buf();
        let Some(tail) = tail_of(&psp)? else {
            return Err(SegmentSummaryError::NoSummary { path });
        };
        if tail.version != VERSION {
            return Err(SegmentSummaryError::AnotherVersion {
                path,
                found: tail.version,
            });
        }
        let damaged = |Damage(reason)| SegmentSummaryError::Damaged {
            path: path.clone(),
            reason,
        };
        let trailer_bytes = psp.footer().trailer_bytes;
        let blocks_bytes = tail
            .summary_bytes
            .checked_sub(TAIL_BYTES as u64)
            .and_then(|bytes| bytes.checked_sub(tail.head_bytes));
        let (Some(starts_at), Some(blocks_bytes)) =
            (trailer_bytes.checked_sub(tail.summary_bytes), blocks_bytes)
        else {
            return Err(damaged(Damage("its parts are longer than the trailer")));
        };
        let mut head = vec![0u8; usize::try_from(tail.head_bytes).unwrap_or(usize::MAX)];
        psp.read_trailer_part(starts_at + blocks_bytes, &mut head)?;
        let Head { histogram, blocks } =
            decode_head(&head, tail.head_checksum, blocks_bytes).map_err(damaged)?;
        Ok(Self {
            psp,
            path,
            starts_at,
            histogram,
            blocks,
        })
    }

    /// The sample's name, from the psp's header.
    #[must_use]
    pub fn sample(&self) -> &str {
        &self.psp.header().sample
    }

    /// The psp's header, which says what reference the sample was walked against.
    #[must_use]
    pub fn header(&self) -> &Header {
        self.psp.header()
    }

    /// The contigs the blocks' identifiers index.
    #[must_use]
    pub fn contigs(&self) -> &[ContigIdentity] {
        &self.psp.header().contigs
    }

    /// The sample's window depths by GC content, or why it has none:
    /// [`SingleCopyCoverageModel`](crate::paralog::SingleCopyCoverageModel) is fitted from it.
    #[must_use]
    pub fn coverage_histogram(&self) -> &SampleHistogram {
        &self.histogram
    }

    /// The blocks with a read, in genome order. A stretch not listed has none.
    pub fn block_places(&self) -> impl Iterator<Item = BlockPlace> + '_ {
        self.blocks.iter().map(|block| block.place)
    }

    /// **Read the block at `place` into `block`**, replacing what it held. A stretch with no read
    /// gives an empty block.
    ///
    /// # Errors
    ///
    /// The file cannot be read, or the block's bytes are damaged.
    pub fn read_block(
        &mut self,
        place: BlockPlace,
        block: &mut SummaryBlock,
        buffers: &mut BlockBuffers,
    ) -> Result<(), SegmentSummaryError> {
        let Ok(at) = self.blocks.binary_search_by_key(&place, |held| held.place) else {
            block.clear_for(place);
            return Ok(());
        };
        let extent = self.blocks[at];
        // The head's checksum and the sum of the lengths were checked at the opening, so this is
        // no longer than the trailer.
        let BlockBuffers {
            compressed,
            columns,
        } = buffers;
        compressed.resize(usize::try_from(extent.bytes).unwrap_or(usize::MAX), 0);
        self.psp
            .read_trailer_part(self.starts_at + extent.offset, compressed)?;
        decode_block(compressed, place, columns, block).map_err(|Damage(reason)| {
            SegmentSummaryError::Damaged {
                path: self.path.clone(),
                reason,
            }
        })
    }
}

/// The tail of the summary in `psp`'s trailer; `None` where the trailer holds none.
fn tail_of(psp: &PspReader) -> Result<Option<Tail>, PspReadError> {
    let Some(at) = psp.footer().trailer_bytes.checked_sub(TAIL_BYTES as u64) else {
        return Ok(None);
    };
    let mut bytes = [0u8; TAIL_BYTES];
    psp.read_trailer_part(at, &mut bytes)?;
    Ok(decode_tail(&bytes))
}

/// **Where the census is in `psp`**: its offset in the file and its length, the trailer less the
/// summary behind it. A psp without a summary has the whole trailer for its census.
///
/// Whatever the summary's version, since the tail's layout is the same in all of them.
///
/// # Errors
///
/// The trailer's last bytes cannot be read.
pub fn census_extent_in(psp: &PspReader) -> Result<(u64, u64), PspReadError> {
    let footer = psp.footer();
    let summary_bytes = tail_of(psp)?.map_or(0, |tail| tail.summary_bytes);
    Ok((
        footer.trailer_offset,
        footer.trailer_bytes.saturating_sub(summary_bytes),
    ))
}
