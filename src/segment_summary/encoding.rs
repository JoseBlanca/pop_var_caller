//! The summary's bytes: how a block and the head are written and read back
//! (`doc/devel/ng/spec/segment_summary.md` §3).
//!
//! ```text
//! block, block, … | head | tail
//! ```
//!
//! **The tail is last and of fixed length**, because the summary is the end of the psp's trailer
//! and what comes before it, the census, does not say where it ends.

use super::{
    AlleleReads, BLOCK_BP, BlockPlace, DEPTH_WINDOW_BP, ShownAllele, SummaryBlock,
    WINDOWS_PER_BLOCK,
};
use crate::psp::varint::{
    decode_i64_svarint, decode_u64_leb128, encode_i64_svarint, encode_u64_leb128,
};
use crate::types::{ContigId, Position};
use crate::window_coverage::{CoverageByGcHistogram, SampleHistogram};

/// The last bytes of a trailer that holds a summary.
pub(super) const TAIL_MAGIC: [u8; 8] = *b"NGSEGSUM";

/// The layout this build writes, and the only one it reads.
pub(super) const VERSION: u16 = 1;

/// The length of the tail: the head's length, the whole summary's length and the head's checksum,
/// eight bytes each; the version, two; and the magic.
pub(super) const TAIL_BYTES: usize = 3 * 8 + 2 + TAIL_MAGIC.len();

/// The zstd level every column is compressed at: zstd's own default.
const ZSTD_LEVEL: i32 = 3;

/// The most bytes one column of a block may decode to: every position of the block stored with its
/// six counts at five bytes each. A length above it is damage, and is refused before it sizes a
/// buffer.
const LONGEST_COLUMN_BYTES: u64 = BLOCK_BP as u64 * ShownAllele::COUNT as u64 * 5;

/// Why bytes are not what this module wrote. The reader adds the file's name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Damage(pub(super) &'static str);

/// Where one block's bytes are, counted from the summary's first byte.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct BlockExtent {
    pub(super) place: BlockPlace,
    pub(super) offset: u64,
    pub(super) bytes: u64,
}

/// The fixed-length end of a summary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Tail {
    pub(super) head_bytes: u64,
    /// The whole summary: its blocks, its head and this.
    pub(super) summary_bytes: u64,
    pub(super) head_checksum: u64,
    pub(super) version: u16,
}

/// What the head holds: the histogram, and where each block is.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Head {
    pub(super) histogram: SampleHistogram,
    pub(super) blocks: Vec<BlockExtent>,
}

/// The blocks encoded so far, end to end, and where each one is.
#[derive(Debug, Default)]
pub(super) struct EncodedBlocks {
    bytes: Vec<u8>,
    extents: Vec<BlockExtent>,
    scratch: Columns,
}

/// A block's columns before they are compressed. Like values are kept together, which is what makes
/// them compress.
#[derive(Debug, Default)]
pub(super) struct Columns {
    /// The change in depth sum from the window before, zigzag: its low byte.
    depth_change_low: Vec<u8>,
    /// The rest of that change. The low byte is nearly random and this is nearly always 0 or 1, so
    /// apart they take a tenth less than one number after another.
    depth_change_high: Vec<u8>,
    /// How many uncovered positions, then how many covered, in turn.
    stretches: Vec<u8>,
    /// How far each stored position is from the one before.
    position_steps: Vec<u8>,
    /// Which alleles each stored position has reads of, a bit each in [`ShownAllele::ALL`]'s order.
    alleles_shown: Vec<u8>,
    /// The reads of each allele shown.
    reads: Vec<u8>,
}

impl Columns {
    fn each_mut(&mut self) -> [&mut Vec<u8>; 6] {
        let Self {
            depth_change_low,
            depth_change_high,
            stretches,
            position_steps,
            alleles_shown,
            reads,
        } = self;
        [
            depth_change_low,
            depth_change_high,
            stretches,
            position_steps,
            alleles_shown,
            reads,
        ]
    }

    fn fill_from(&mut self, block: &SummaryBlock) {
        for column in self.each_mut() {
            column.clear();
        }
        let mut before = 0i64;
        for &sum in &block.depth_sums {
            let change = i64::from(sum) - before;
            before = i64::from(sum);
            let zigzag = ((change << 1) ^ (change >> 63)) as u64;
            self.depth_change_low.push(zigzag as u8);
            encode_u64_leb128(zigzag >> 8, &mut self.depth_change_high);
        }
        let mut end_before = 0;
        for &(start, end) in &block.covered {
            encode_u64_leb128(u64::from(start - end_before), &mut self.stretches);
            encode_u64_leb128(u64::from(end - start), &mut self.stretches);
            end_before = end;
        }
        let mut position_before = block.place.first_position().get();
        for stored in &block.allele_reads {
            encode_u64_leb128(
                stored.position.get() - position_before,
                &mut self.position_steps,
            );
            position_before = stored.position.get();
            let mut shown = 0u8;
            for (bit, &reads) in stored.reads.iter().enumerate() {
                if reads > 0 {
                    shown |= 1 << bit;
                    encode_u64_leb128(u64::from(reads), &mut self.reads);
                }
            }
            self.alleles_shown.push(shown);
        }
    }

    fn read_into(&self, place: BlockPlace, block: &mut SummaryBlock) -> Result<(), Damage> {
        block.clear_for(place);
        if self.depth_change_low.len() > WINDOWS_PER_BLOCK {
            return Err(Damage("a block has more depth windows than fit in it"));
        }
        let mut high = Numbers(&self.depth_change_high);
        let mut before = 0i64;
        for &low in &self.depth_change_low {
            let zigzag = high
                .next()?
                .checked_mul(1 << 8)
                .ok_or(Damage("a change in depth is too large"))?
                | u64::from(low);
            let change = (zigzag >> 1) as i64 ^ -((zigzag & 1) as i64);
            before = before
                .checked_add(change)
                .ok_or(Damage("a window's depth is too large"))?;
            block
                .depth_sums
                .push(u32::try_from(before).map_err(|_| Damage("a window's depth is no depth"))?);
        }
        high.end()?;

        let mut stretches = Numbers(&self.stretches);
        let mut end_before = 0u64;
        while !stretches.0.is_empty() {
            let uncovered = stretches.next()?;
            let covered = stretches.next()?;
            let start = end_before.saturating_add(uncovered);
            let end = start.saturating_add(covered);
            if covered == 0 || (uncovered == 0 && end_before > 0) || end > u64::from(BLOCK_BP) {
                return Err(Damage("the covered stretches of a block do not fit in it"));
            }
            block.covered.push((start as u32, end as u32));
            end_before = end;
        }
        if end_before.div_ceil(u64::from(DEPTH_WINDOW_BP)) != block.depth_sums.len() as u64 {
            return Err(Damage(
                "the depth windows of a block do not end where its covered positions do",
            ));
        }

        let mut steps = Numbers(&self.position_steps);
        let mut reads = Numbers(&self.reads);
        let mut position = place.first_position().get();
        for (at, &shown) in self.alleles_shown.iter().enumerate() {
            let step = steps.next()?;
            position = position.saturating_add(step);
            if (step == 0 && at > 0) || !block.is_covered(Position(position)) {
                return Err(Damage("a stored position is out of order or has no reads"));
            }
            let mut stored = AlleleReads {
                position: Position(position),
                reads: [0; ShownAllele::COUNT],
            };
            for (bit, slot) in stored.reads.iter_mut().enumerate() {
                if shown & (1 << bit) != 0 {
                    *slot = u32::try_from(reads.next()?)
                        .map_err(|_| Damage("an allele has more reads than can be counted"))?;
                }
            }
            block.allele_reads.push(stored);
        }
        steps.end()?;
        reads.end()
    }
}

/// Unsigned varints read one after another.
struct Numbers<'a>(&'a [u8]);

impl Numbers<'_> {
    fn next(&mut self) -> Result<u64, Damage> {
        let (value, used) =
            decode_u64_leb128(self.0).map_err(|_| Damage("a number is cut short"))?;
        self.0 = &self.0[used..];
        Ok(value)
    }

    fn next_u32(&mut self) -> Result<u32, Damage> {
        u32::try_from(self.next()?).map_err(|_| Damage("a number is too large"))
    }

    fn take(&mut self, bytes: usize) -> Result<&[u8], Damage> {
        let (taken, rest) = self
            .0
            .split_at_checked(bytes)
            .ok_or(Damage("it is cut short"))?;
        self.0 = rest;
        Ok(taken)
    }

    fn end(&self) -> Result<(), Damage> {
        if self.0.is_empty() {
            Ok(())
        } else {
            Err(Damage("a column holds more than the block uses"))
        }
    }
}

impl EncodedBlocks {
    /// Encode `block` behind those already here.
    pub(super) fn push(&mut self, block: &SummaryBlock) {
        let offset = self.bytes.len();
        self.scratch.fill_from(block);
        for column in self.scratch.each_mut() {
            put_compressed(column, &mut self.bytes);
        }
        self.extents.push(BlockExtent {
            place: block.place,
            offset: offset as u64,
            bytes: (self.bytes.len() - offset) as u64,
        });
    }
}

/// `column`'s length, its compressed length, and its compressed bytes with zstd's checksum.
fn put_compressed(column: &[u8], into: &mut Vec<u8>) {
    // PANIC-FREE: a compressor at a valid level is made, and writes to a buffer it sizes itself,
    // so the only failure left is the allocator's.
    let compressed = zstd::bulk::Compressor::new(ZSTD_LEVEL)
        .and_then(|mut compressor| {
            compressor.include_checksum(true)?;
            compressor.compress(column)
        })
        .expect("zstd compresses a buffer in memory");
    encode_u64_leb128(column.len() as u64, into);
    encode_u64_leb128(compressed.len() as u64, into);
    into.extend_from_slice(&compressed);
}

/// The inverse of [`put_compressed`].
fn take_compressed(from: &mut Numbers<'_>, column: &mut Vec<u8>) -> Result<(), Damage> {
    let length = from.next()?;
    let compressed_length = from.next()?;
    if length > LONGEST_COLUMN_BYTES {
        return Err(Damage("a column is longer than a block can fill"));
    }
    let compressed = from.take(usize::try_from(compressed_length).unwrap_or(usize::MAX))?;
    column.clear();
    column.reserve(length as usize);
    zstd::bulk::Decompressor::new()
        .and_then(|mut decompressor| decompressor.decompress_to_buffer(compressed, column))
        .map_err(|_| Damage("a column does not decompress"))?;
    if column.len() as u64 != length {
        return Err(Damage("a column is not the length it says"));
    }
    Ok(())
}

/// Decode one block's bytes into `block`, through `scratch`.
pub(super) fn decode_block(
    bytes: &[u8],
    place: BlockPlace,
    scratch: &mut Columns,
    block: &mut SummaryBlock,
) -> Result<(), Damage> {
    let mut from = Numbers(bytes);
    for column in scratch.each_mut() {
        take_compressed(&mut from, column)?;
    }
    from.end()?;
    scratch.read_into(place, block)
}

/// The whole summary: `blocks`' bytes, with the head and the tail behind them.
pub(super) fn encode_head_and_tail(blocks: EncodedBlocks, histogram: &SampleHistogram) -> Vec<u8> {
    let EncodedBlocks {
        mut bytes,
        extents,
        scratch: _,
    } = blocks;
    let head_starts = bytes.len();
    encode_u64_leb128(u64::from(DEPTH_WINDOW_BP), &mut bytes);
    encode_u64_leb128(u64::from(BLOCK_BP), &mut bytes);
    put_histogram(histogram, &mut bytes);
    encode_u64_leb128(extents.len() as u64, &mut bytes);
    let mut before = BlockPlace {
        contig: ContigId(0),
        number: 0,
    };
    for extent in &extents {
        encode_u64_leb128(
            u64::from(extent.place.contig.get() - before.contig.get()),
            &mut bytes,
        );
        encode_i64_svarint(
            i64::from(extent.place.number) - i64::from(before.number),
            &mut bytes,
        );
        encode_u64_leb128(extent.bytes, &mut bytes);
        before = extent.place;
    }
    let head_bytes = bytes.len() - head_starts;
    let checksum = xxhash_rust::xxh3::xxh3_64(&bytes[head_starts..]);
    let summary_bytes = bytes.len() + TAIL_BYTES;
    bytes.extend_from_slice(&(head_bytes as u64).to_le_bytes());
    bytes.extend_from_slice(&(summary_bytes as u64).to_le_bytes());
    bytes.extend_from_slice(&checksum.to_le_bytes());
    bytes.extend_from_slice(&VERSION.to_le_bytes());
    bytes.extend_from_slice(&TAIL_MAGIC);
    bytes
}

/// The tail, or `None` where the bytes are not one: the trailer ends without a summary.
pub(super) fn decode_tail(bytes: &[u8; TAIL_BYTES]) -> Option<Tail> {
    let (numbers, rest) = bytes.split_at(3 * 8);
    let (version, magic) = rest.split_at(2);
    if magic != TAIL_MAGIC {
        return None;
    }
    let number = |at: usize| {
        let mut word = [0u8; 8];
        word.copy_from_slice(&numbers[8 * at..8 * (at + 1)]);
        u64::from_le_bytes(word)
    };
    Some(Tail {
        head_bytes: number(0),
        summary_bytes: number(1),
        head_checksum: number(2),
        version: u16::from_le_bytes([version[0], version[1]]),
    })
}

/// The head of a summary whose blocks take `blocks_bytes`.
pub(super) fn decode_head(bytes: &[u8], checksum: u64, blocks_bytes: u64) -> Result<Head, Damage> {
    if xxhash_rust::xxh3::xxh3_64(bytes) != checksum {
        return Err(Damage("its head does not match its checksum"));
    }
    let mut from = Numbers(bytes);
    if from.next()? != u64::from(DEPTH_WINDOW_BP) || from.next()? != u64::from(BLOCK_BP) {
        return Err(Damage(
            "its windows or blocks are not of the length its version writes",
        ));
    }
    let histogram = take_histogram(&mut from)?;
    let count = from.next()?;
    let mut blocks: Vec<BlockExtent> = Vec::new();
    let (mut contig, mut number, mut offset) = (0u32, 0i64, 0u64);
    for _ in 0..count {
        let contig_step = from.next_u32()?;
        let (number_step, used) =
            decode_i64_svarint(from.0).map_err(|_| Damage("a number is cut short"))?;
        from.0 = &from.0[used..];
        let length = from.next()?;
        contig = contig.saturating_add(contig_step);
        number = number.saturating_add(number_step);
        let place = BlockPlace {
            contig: ContigId(contig),
            number: u32::try_from(number).map_err(|_| Damage("a block is at no position"))?,
        };
        if blocks.last().is_some_and(|before| before.place >= place) {
            return Err(Damage("its blocks are out of order"));
        }
        blocks.push(BlockExtent {
            place,
            offset,
            bytes: length,
        });
        offset = offset.saturating_add(length);
    }
    from.end()?;
    if offset != blocks_bytes {
        return Err(Damage("its blocks do not fill the space before its head"));
    }
    Ok(Head { histogram, blocks })
}

/// The histogram, or which of the reasons there is none.
fn put_histogram(histogram: &SampleHistogram, into: &mut Vec<u8>) {
    let fitted = match histogram {
        SampleHistogram::NoWindowFinalised => return into.push(0),
        SampleHistogram::EveryWindowUnderTheFloor => return into.push(1),
        SampleHistogram::MedianDepthNotPositive => return into.push(2),
        SampleHistogram::Fitted(fitted) => fitted,
    };
    into.push(3);
    let CoverageByGcHistogram {
        window_bp,
        gc_bins,
        depth_bin_width,
        depth_bins,
        windows_folded,
        windows_under_the_floor,
        depth_summed,
        depth_rises,
        counts,
    } = fitted;
    encode_u64_leb128(u64::from(*window_bp), into);
    encode_u64_leb128(u64::from(*gc_bins), into);
    into.extend_from_slice(&depth_bin_width.to_bits().to_le_bytes());
    encode_u64_leb128(u64::from(*depth_bins), into);
    encode_u64_leb128(*windows_folded, into);
    encode_u64_leb128(*windows_under_the_floor, into);
    encode_u64_leb128(*depth_summed, into);
    encode_u64_leb128(*depth_rises, into);
    let mut cells = Vec::with_capacity(counts.len() * 2);
    for &count in counts {
        encode_u64_leb128(u64::from(count), &mut cells);
    }
    put_compressed(&cells, into);
}

/// The inverse of [`put_histogram`].
fn take_histogram(from: &mut Numbers<'_>) -> Result<SampleHistogram, Damage> {
    match from.take(1)?[0] {
        0 => return Ok(SampleHistogram::NoWindowFinalised),
        1 => return Ok(SampleHistogram::EveryWindowUnderTheFloor),
        2 => return Ok(SampleHistogram::MedianDepthNotPositive),
        3 => {}
        _ => return Err(Damage("its histogram is of no kind this build knows")),
    }
    let window_bp = from.next_u32()?;
    let gc_bins = from.next_u32()?;
    let mut width = [0u8; 8];
    width.copy_from_slice(from.take(8)?);
    let depth_bin_width = f64::from_bits(u64::from_le_bytes(width));
    let depth_bins = from.next_u32()?;
    let windows_folded = from.next()?;
    let windows_under_the_floor = from.next()?;
    let depth_summed = from.next()?;
    let depth_rises = from.next()?;
    let mut cells = Vec::new();
    take_compressed(from, &mut cells)?;
    let mut numbers = Numbers(&cells);
    let mut counts = Vec::with_capacity(cells.len());
    while !numbers.0.is_empty() {
        counts.push(numbers.next_u32()?);
    }
    if counts.len() as u64 != u64::from(gc_bins) * (u64::from(depth_bins) + 1) {
        return Err(Damage("its histogram has not the cells it says"));
    }
    if !(depth_bin_width.is_finite() && depth_bin_width > 0.0) {
        return Err(Damage("its histogram's depth bins have no width"));
    }
    Ok(SampleHistogram::Fitted(CoverageByGcHistogram {
        window_bp,
        gc_bins,
        depth_bin_width,
        depth_bins,
        windows_folded,
        windows_under_the_floor,
        depth_summed,
        depth_rises,
        counts,
    }))
}
