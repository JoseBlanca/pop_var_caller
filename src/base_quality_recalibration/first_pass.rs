//! **The first pass**: one sample's reads over 100 blocks of 100 kb, counted into its tally before
//! the walk writes its psp (spec §3.1, §3.2).
//!
//! The pass is a much lighter version of the walk. It reads the sample's reads with the same reader
//! and the same read filter ([`SampleReads`], opened by the run), lines up their bases at each
//! position of a block, and hands each position to [`tally_position`]. It builds no loci, alleles
//! or psp records.
//!
//! Two parts:
//!
//! - [`choose_blocks`] places the blocks: at random over the analysed regions, with a fixed seed, so
//!   the same regions always give the same blocks and the same table.
//! - [`measure_sample`] walks them and returns the sample's tally, which
//!   [`recalibrate`](super::recalibrate) turns into tables.
//!
//! Reads are taken as the aligner wrote them: not left-aligned, no base past the mate's adapter
//! boundary removed. That is what the prototype measured (spec §2), and the read-end rule
//! (spec §3.2, step 4) is what keeps aligned adapter bases out of the count.

use std::collections::VecDeque;

use super::position::{PositionRead, SampleTally, mate_pair_key, tally_position};
use super::read_differences::{count_read_differences, read_end_offsets};
use crate::bam::alignment_input::CigarOp;
use crate::read::input::sample_cursor::SampleCursor;
use crate::read::input::{IngestError, SampleReads, cursor::CursorError};
use crate::read::prepared_read::prepare_passthrough;
use crate::ref_seq::{ContigTable, EvictableRefSeq, RawRefSeq, RefSeqError};
use crate::splitmix::splitmix64;
use crate::types::{ContigId, GenomeRegion, Position, ReadGroupId};

/// How many blocks the first pass reads (spec §3.2).
pub const BLOCKS: usize = 100;

/// The length of one block, in bases (spec §3.2). A block is cut short at the end of its region.
pub const BLOCK_LENGTH: u64 = 100_000;

/// The seed of the block draws. Fixed, so the same analysed regions always give the same blocks.
pub const BLOCK_SEED: u64 = 0x6261_7365_7175_616c;

/// How many draws [`choose_blocks`] makes at most. A draw that overlaps an earlier block is drawn
/// again; regions only a little longer than the 100 blocks could make that go on for a long time,
/// so after this many draws the pass keeps the blocks it has. At 10 Mb of blocks in 20 Mb of
/// regions, about half the draws are kept, so the limit is never near.
const MAX_DRAWS: usize = 100_000;

/// The blocks the first pass reads, in reference order (spec §3.2).
///
/// If `regions` total [`BLOCKS`] × [`BLOCK_LENGTH`] bases (10 Mb) or less, the blocks are the
/// regions themselves. Otherwise each block's start is drawn uniformly over the regions' total
/// length, so a region's chance of holding a block is proportional to its length; a block is cut
/// at the end of its region, and a draw that overlaps an earlier block is drawn again.
///
/// `regions` are 1-based and inclusive, and must not overlap one another.
#[must_use]
pub fn choose_blocks(regions: &[GenomeRegion]) -> Vec<GenomeRegion> {
    let total: u64 = regions.iter().map(|region| region.len()).sum();
    let mut blocks: Vec<GenomeRegion> = if total <= BLOCKS as u64 * BLOCK_LENGTH {
        regions.iter().copied().filter(|r| !r.is_empty()).collect()
    } else {
        draw_blocks(regions, total)
    };
    blocks.sort_by_key(|block| (block.contig, block.start));
    blocks
}

fn draw_blocks(regions: &[GenomeRegion], total: u64) -> Vec<GenomeRegion> {
    // Where each region starts along the regions laid end to end.
    let mut offsets = Vec::with_capacity(regions.len());
    let mut running = 0u64;
    for region in regions {
        offsets.push(running);
        running += region.len();
    }
    let mut state = BLOCK_SEED;
    let mut blocks: Vec<GenomeRegion> = Vec::with_capacity(BLOCKS);
    for _ in 0..MAX_DRAWS {
        if blocks.len() == BLOCKS {
            break;
        }
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        // A 64-bit draw reduced modulo a genome's length: the bias is below 1 in 10⁹.
        let along = splitmix64(state) % total;
        let index = offsets.partition_point(|&offset| offset <= along) - 1;
        let region = regions[index];
        let start = region.start.0 + (along - offsets[index]);
        let end = (start + BLOCK_LENGTH - 1).min(region.end.0);
        let block = GenomeRegion {
            contig: region.contig,
            start: Position(start),
            end: Position(end),
        };
        let overlaps = blocks.iter().any(|earlier| {
            earlier.contig == block.contig
                && earlier.start.0 <= block.end.0
                && block.start.0 <= earlier.end.0
        });
        if !overlaps {
            blocks.push(block);
        }
    }
    blocks
}

/// What can stop the first pass. Each is an input that also stops the walk.
#[derive(Debug, thiserror::Error)]
pub enum FirstPassError {
    #[error("could not open the sample's reads on contig {contig}")]
    Open {
        contig: u32,
        #[source]
        source: IngestError,
    },
    #[error("could not read the sample's reads")]
    Read(#[from] CursorError),
    #[error("could not read the reference")]
    Reference(#[from] RefSeqError),
}

/// Buffers reused from block to block and read to read.
#[derive(Default)]
struct Scratch {
    /// The block's reference bases; index 0 is the block's first position.
    block_bases: Vec<u8>,
    /// One read's reference bases, from its alignment start to its end.
    read_bases: Vec<u8>,
    /// The reads lined up at each position not yet tallied, the first at `first_position`.
    pending: VecDeque<Vec<PositionRead>>,
    /// Emptied position buffers, kept for reuse.
    spare: Vec<Vec<PositionRead>>,
}

/// Walk `blocks` of one sample and return its tally (spec §3.2).
///
/// `reads` is the sample as the run opened it, with the run's read filter. `read_groups` are the
/// sample's read groups: each gets a tally, so a read group none of whose bases is counted still
/// gets an outcome (the stated qualities). `blocks` come from [`choose_blocks`], in reference order.
/// `make_reference` mints a reference reader, as for the walk: one per file per contig for the
/// sample's cursors, and one per contig for comparing reads.
pub fn measure_sample<R, F>(
    reads: &SampleReads,
    read_groups: &[ReadGroupId],
    blocks: &[GenomeRegion],
    mut make_reference: F,
) -> Result<SampleTally, FirstPassError>
where
    R: RawRefSeq + EvictableRefSeq + ContigTable + Send + 'static,
    F: FnMut() -> R,
{
    debug_assert!(
        blocks
            .windows(2)
            .all(|pair| (pair[0].contig, pair[0].start) <= (pair[1].contig, pair[1].start)),
        "blocks must be in reference order"
    );
    let mut tally = SampleTally::default();
    for &read_group in read_groups {
        tally.add_read_group(read_group);
    }
    let mut scratch = Scratch::default();
    let mut index = 0;
    while index < blocks.len() {
        let contig = blocks[index].contig;
        let mut cursor = reads
            .cursor(contig, &mut make_reference)
            .map_err(|source| FirstPassError::Open {
                contig: contig.0,
                source,
            })?;
        let reference = make_reference();
        while index < blocks.len() && blocks[index].contig == contig {
            let block = blocks[index];
            cursor.evict_reference_before(block.start.0);
            reference.evict_before(block.start.0);
            walk_block(&mut cursor, &reference, block, &mut tally, &mut scratch)?;
            index += 1;
        }
    }
    Ok(tally)
}

/// Count one block into `tally`.
fn walk_block<R, C>(
    cursor: &mut SampleCursor<C>,
    reference: &R,
    block: GenomeRegion,
    tally: &mut SampleTally,
    scratch: &mut Scratch,
) -> Result<(), FirstPassError>
where
    R: RawRefSeq + ContigTable,
    C: RawRefSeq,
{
    cursor.move_to_region(block)?;
    let contig_length = reference.contigs().entries[block.contig.0 as usize].length;
    reference.fetch_raw_into(
        block.contig,
        block.start.0,
        block.len(),
        &mut scratch.block_bases,
    )?;
    debug_assert!(scratch.pending.is_empty());
    // The first position not yet tallied.
    let mut first_position = block.start.0;
    while let Some(read) = cursor.next_read() {
        let read = prepare_passthrough(read?);
        let start = u64::from(read.alignment_start);
        let end = u64::from(read.alignment_end);
        // Reads arrive in start order, so no read still to come covers a position before this
        // one's start: those positions are complete.
        tally_through(
            start.min(block.end.0 + 1),
            &mut first_position,
            block,
            tally,
            scratch,
        );
        if end < block.start.0 || start > block.end.0 {
            continue;
        }
        fetch_padded(
            reference,
            block.contig,
            start,
            end,
            contig_length,
            &mut scratch.read_bases,
        )?;
        let differences = count_read_differences(&read, &scratch.read_bases);
        let read_end = read_end_offsets(&read);
        let pair_key = mate_pair_key(&read.qname);
        let mut reference_position = start;
        let mut read_offset = 0usize;
        for op in &read.cigar {
            match *op {
                CigarOp::Match(len) | CigarOp::SeqMatch(len) | CigarOp::SeqMismatch(len) => {
                    for at in 0..len as usize {
                        let position = reference_position + at as u64;
                        let offset = read_offset + at;
                        if position < first_position || position > block.end.0 {
                            continue;
                        }
                        let (Some(&base), Some(&quality)) =
                            (read.seq.get(offset), read.bq_baq.get(offset))
                        else {
                            continue;
                        };
                        pending_at(position, first_position, scratch).push(PositionRead {
                            read_group: read.read_group,
                            pair_key,
                            mate_role: read.mate_role,
                            base,
                            quality,
                            base_at_read_end: read_end.contains(&offset),
                            read_differences: differences,
                        });
                    }
                    reference_position += u64::from(len);
                    read_offset += len as usize;
                }
                CigarOp::Insertion(len) | CigarOp::SoftClip(len) => read_offset += len as usize,
                CigarOp::Deletion(len) | CigarOp::Skip(len) => {
                    reference_position += u64::from(len);
                }
                CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            }
        }
    }
    tally_through(block.end.0 + 1, &mut first_position, block, tally, scratch);
    Ok(())
}

/// The buffer of reads at `position`, which is `first_position` or later, extended as needed.
fn pending_at(position: u64, first_position: u64, scratch: &mut Scratch) -> &mut Vec<PositionRead> {
    let slot = (position - first_position) as usize;
    while scratch.pending.len() <= slot {
        let buffer = scratch.spare.pop().unwrap_or_default();
        scratch.pending.push_back(buffer);
    }
    &mut scratch.pending[slot]
}

/// Tally every position from `*first_position` up to, not including, `until`, and move
/// `*first_position` there. Positions with no reads are tallied too: they count toward the depth.
fn tally_through(
    until: u64,
    first_position: &mut u64,
    block: GenomeRegion,
    tally: &mut SampleTally,
    scratch: &mut Scratch,
) {
    while *first_position < until {
        let position = *first_position;
        let reference_base = scratch.block_bases[(position - block.start.0) as usize];
        let mut reads = scratch.pending.pop_front().unwrap_or_default();
        let position_u32 = u32::try_from(position).expect("positions fit the walk's 32 bits");
        tally_position(position_u32, reference_base, &mut reads, tally);
        reads.clear();
        scratch.spare.push(reads);
        *first_position += 1;
    }
}

/// The reference bases from `start` to `end` into `bases`; positions past the contig's end, where
/// an alignment hangs over it, are filled with `N`, which is never compared.
fn fetch_padded<R: RawRefSeq>(
    reference: &R,
    contig: ContigId,
    start: u64,
    end: u64,
    contig_length: u64,
    bases: &mut Vec<u8>,
) -> Result<(), RefSeqError> {
    let span = end - start + 1;
    let available = contig_length.saturating_sub(start - 1).min(span);
    if available > 0 {
        reference.fetch_raw_into(contig, start, available, bases)?;
    } else {
        bases.clear();
    }
    bases.resize(span as usize, b'N');
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(contig: u32, start: u64, end: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(contig),
            start: Position(start),
            end: Position(end),
        }
    }

    #[test]
    fn regions_of_10_mb_or_less_are_used_whole() {
        let regions = [region(1, 1, 4_000_000), region(0, 101, 6_000_100)];
        assert_eq!(
            choose_blocks(&regions),
            vec![region(0, 101, 6_000_100), region(1, 1, 4_000_000)]
        );
    }

    #[test]
    fn longer_regions_give_100_blocks_of_100_kb_inside_them_without_overlap() {
        let regions = [
            region(0, 1, 30_000_000),
            region(1, 5_000_001, 25_000_000),
            region(2, 1, 50_000),
        ];
        let blocks = choose_blocks(&regions);
        assert_eq!(blocks.len(), BLOCKS);
        for block in &blocks {
            let inside = regions.iter().any(|r| {
                r.contig == block.contig && r.start.0 <= block.start.0 && block.end.0 <= r.end.0
            });
            assert!(inside, "{block:?}");
            assert!(block.len() <= BLOCK_LENGTH);
        }
        for pair in blocks.windows(2) {
            assert!(
                pair[0].contig != pair[1].contig || pair[0].end.0 < pair[1].start.0,
                "{pair:?}"
            );
        }
        // Only blocks near a region's end are cut short.
        let short = blocks.iter().filter(|b| b.len() < BLOCK_LENGTH).count();
        assert!(short < 10, "{short} short blocks");
    }

    #[test]
    fn the_same_regions_always_give_the_same_blocks() {
        let regions = [region(0, 1, 200_000_000), region(3, 1, 80_000_000)];
        assert_eq!(choose_blocks(&regions), choose_blocks(&regions));
    }

    #[test]
    fn a_region_holds_blocks_in_proportion_to_its_length() {
        let regions = [region(0, 1, 300_000_000), region(1, 1, 100_000_000)];
        let blocks = choose_blocks(&regions);
        let on_first = blocks.iter().filter(|b| b.contig == ContigId(0)).count();
        // Expected 75 of 100; a binomial spread of about ±4.
        assert!((63..=87).contains(&on_first), "{on_first}");
    }

    #[test]
    fn a_fetch_past_the_contig_end_is_padded_with_n() {
        use crate::ref_seq::InMemoryRefSeq;
        let reference = InMemoryRefSeq::from_contigs(vec![b"ACGTACGTAC".to_vec()]);
        let mut bases = Vec::new();
        fetch_padded(&reference, ContigId(0), 8, 14, 10, &mut bases).expect("in range");
        assert_eq!(bases, b"TACNNNN");
    }

    /// A 50-base read on `chr2` (an all-`A` contig of 200 bases) at `start`, quality 30, with
    /// each `(position, base, quality)` of `changes` written in.
    fn fixture_read(
        name: &str,
        start: usize,
        changes: &[(usize, u8, u8)],
    ) -> noodles_sam::alignment::RecordBuf {
        use crate::read::input::test_fixtures::read_named_with_length;
        use noodles_sam::alignment::record_buf::{QualityScores, Sequence};
        let mut record = read_named_with_length(name, 1, start, 50);
        let mut bases = vec![b'A'; 50];
        let mut qualities = vec![30u8; 50];
        for &(position, base, quality) in changes {
            bases[position - start] = base;
            qualities[position - start] = quality;
        }
        *record.sequence_mut() = Sequence::from(bases);
        *record.quality_scores_mut() = QualityScores::from(qualities);
        record
    }

    #[test]
    fn a_sample_s_reads_are_counted_position_by_position() {
        use crate::read::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference_bases, fixture_reference_from_its_index, header, indexed_bam,
            matching_contigs,
        };
        // 16 reads of 50 bases starting every 10 bases from 1, over chr2's 200: 800 bases.
        // Read 3 shows a lone C at position 40 (quality 36); reads 4 and 5 both show G at 60.
        let records: Vec<_> = (0..16)
            .map(|i| {
                let start = 1 + 10 * i;
                let changes: &[(usize, u8, u8)] = match i {
                    2 => &[(40, b'C', 36)],
                    3 | 4 => &[(60, b'G', 30)],
                    _ => &[],
                };
                fixture_read(&format!("read{i}"), start, changes)
            })
            .collect();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let (_bam_dir, bam) = indexed_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg1", Some("S1"))],
            ),
            &records,
        );
        let reads = SampleReads::open_only_sample(&[bam], &reference, ReadFilterConfig::default())
            .expect("the fixture sample opens");
        let blocks = choose_blocks(&[region(1, 1, 200)]);
        let tally = measure_sample(&reads, &[ReadGroupId(0)], &blocks, fixture_reference_bases)
            .expect("the pass runs");

        assert_eq!(tally.positions, 200);
        assert_eq!(tally.depth_sum, 800);
        // Position 60 is dropped: two reads show G there.
        assert_eq!(tally.dropped_positions, 1);
        let (group, counts) = &tally.read_groups[0];
        assert_eq!(*group, ReadGroupId(0));
        // Position 60 had 5 reads (starting at 11 to 51); the other 795 bases are counted.
        assert_eq!(counts.counted_bases[36], 1);
        assert_eq!(counts.mismatches[36], 1);
        assert_eq!(counts.counted_bases[30], 794);
        assert_eq!(counts.mismatches[30], 0);
    }

    #[test]
    fn a_block_shorter_than_the_reads_counts_only_its_own_positions() {
        use crate::read::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference_bases, fixture_reference_from_its_index, header, indexed_bam,
            matching_contigs,
        };
        let records: Vec<_> = (0..16)
            .map(|i| fixture_read(&format!("read{i}"), 1 + 10 * i, &[]))
            .collect();
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let (_bam_dir, bam) = indexed_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg1", Some("S1"))],
            ),
            &records,
        );
        let reads = SampleReads::open_only_sample(&[bam], &reference, ReadFilterConfig::default())
            .expect("the fixture sample opens");
        // Positions 95 to 104 are covered by 5 reads each (those starting at 51 to 91 reach 95;
        // at 101 to 104, those starting at 61 to 101).
        let blocks = [region(1, 95, 104)];
        let tally = measure_sample(&reads, &[ReadGroupId(0)], &blocks, fixture_reference_bases)
            .expect("the pass runs");
        assert_eq!(tally.positions, 10);
        assert_eq!(tally.depth_sum, 50);
        assert_eq!(tally.read_groups[0].1.counted_bases[30], 50);
    }
}
