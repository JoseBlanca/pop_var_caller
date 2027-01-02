//! **The first pass**: one sample's reads over 100 blocks of 100 kb, counted into its tally before
//! the walk writes its psp (spec §3.1, §3.2). The *walk* is the pass over a sample's reads that
//! builds its loci; the *psp* is the per-sample file it writes them to, which the calling step
//! reads.
//!
//! The first pass is a much lighter version of the walk. It reads the sample's reads with the same reader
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
use crate::read::MateRole;
use crate::read::input::sample_cursor::SampleCursor;
use crate::read::input::{IngestError, SampleReads, cursor::CursorError};
use crate::read::prepared_read::prepare_passthrough;
use crate::read::quality_errors::run_extension_class;
use crate::ref_seq::{ContigTable, EvictableRefSeq, RawRefSeq, RefSeqError};
use crate::splitmix::splitmix64;
use crate::types::{ContigId, GenomeRegion, Position, ReadGroupId};

/// How many blocks the first pass reads (spec §3.2).
pub const BLOCKS: usize = 100;

/// The length of one block, in bases of the analysed regions (spec §3.2).
pub const BLOCK_LENGTH: u64 = 100_000;

/// The seed of the block draws. Fixed, so the same analysed regions always give the same blocks.
pub const BLOCK_SEED: u64 = 0x6261_7365_7175_616c;

/// The stretches of genome the first pass reads, in reference order (spec §3.2).
///
/// **The blocks are placed along the analysed regions laid end to end**, in reference order, as one
/// sequence of length *L*. If *L* is [`BLOCKS`] × [`BLOCK_LENGTH`] (10 Mb) or less, every region is
/// read whole. Otherwise 100 blocks of 100 kb are placed at random along that sequence without
/// overlapping, every arrangement equally likely: 100 points are drawn uniformly in
/// [0, *L* − 10 Mb] and sorted, and block *i* starts at the *i*-th point plus *i* − 1 block
/// lengths. Every position of the regions then has the same chance of being read, whatever the
/// regions' sizes, and 100 blocks always fit, however little *L* exceeds 10 Mb.
///
/// A block that reaches the end of a region continues at the start of the next one, so it always
/// holds 100 kb of analysed bases: with a target list such as an exome's, of regions a few hundred
/// bases long, a block spans hundreds of them rather than stopping at the first. The stretches are
/// returned one per piece of region, so a block crossing regions gives several.
///
/// `regions` are 1-based and inclusive, and must not overlap one another.
#[must_use]
pub fn choose_blocks(regions: &[GenomeRegion]) -> Vec<GenomeRegion> {
    let mut regions: Vec<GenomeRegion> =
        regions.iter().copied().filter(|r| !r.is_empty()).collect();
    regions.sort_by_key(|region| (region.contig, region.start));
    let total: u64 = regions.iter().map(|region| region.len()).sum();
    let block_bases = BLOCKS as u64 * BLOCK_LENGTH;
    if total <= block_bases {
        return regions;
    }
    // The blocks' starts along the regions laid end to end.
    let spare = total - block_bases;
    let mut state = BLOCK_SEED;
    let mut points: Vec<u64> = (0..BLOCKS)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            // A 64-bit draw reduced modulo a genome's length: the bias is below 1 in 10⁹.
            splitmix64(state) % (spare + 1)
        })
        .collect();
    points.sort_unstable();
    let mut pieces = Vec::new();
    let mut region_index = 0;
    // Where `regions[region_index]` starts along the laid-out sequence.
    let mut region_offset = 0u64;
    for (i, point) in points.iter().enumerate() {
        let mut from = point + i as u64 * BLOCK_LENGTH;
        let to = from + BLOCK_LENGTH; // exclusive
        while from < to {
            while region_offset + regions[region_index].len() <= from {
                region_offset += regions[region_index].len();
                region_index += 1;
            }
            let region = regions[region_index];
            let piece_end = to.min(region_offset + region.len());
            pieces.push(GenomeRegion {
                contig: region.contig,
                start: Position(region.start.0 + (from - region_offset)),
                end: Position(region.start.0 + (piece_end - region_offset) - 1),
            });
            from = piece_end;
        }
    }
    pieces
}

/// How far before a block the reference readers keep their bases: longer than a short read, so a read
/// overlapping the block's start is not fetched from the file a second time. Eviction is a memory
/// hint; a longer read is fetched again, with the same answer.
const EVICTION_MARGIN: u64 = 10_000;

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
/// sample's read groups, each with its name (`@RG ID`): each gets a tally, so a read group none of
/// whose bases is counted still gets an outcome (the stated qualities), and the name keys the
/// 30-read cap ([`mate_pair_key`] says why not the id). `blocks` come from [`choose_blocks`], in reference order.
/// `make_reference` mints a reference reader, as for the walk: one per file per contig for the
/// sample's cursors, and one per contig for comparing reads.
pub fn measure_sample<R, F>(
    reads: &SampleReads,
    read_groups: &[(ReadGroupId, &str)],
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
    // Each read group's name, by id; ids are numbered over the run, so most slots are the empty
    // name of another sample's read group.
    let mut group_names: Vec<&str> = Vec::new();
    for &(read_group, name) in read_groups {
        tally.add_read_group(read_group);
        let id = read_group.get() as usize;
        if id >= group_names.len() {
            group_names.resize(id + 1, "");
        }
        group_names[id] = name;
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
        // The blocks do not overlap, and one can be megabases long.
        cursor.keep_only_reads_past_the_region();
        let reference = make_reference();
        while index < blocks.len() && blocks[index].contig == contig {
            let block = blocks[index];
            // Reads overlapping the block start up to a read length before it, and their bases are
            // fetched again; the margin keeps them in the readers' windows.
            let keep_from = block.start.0.saturating_sub(EVICTION_MARGIN);
            cursor.evict_reference_before(keep_from);
            reference.evict_before(keep_from);
            walk_block(
                &mut cursor,
                &reference,
                block,
                &group_names,
                &mut tally,
                &mut scratch,
            )?;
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
    group_names: &[&str],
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
        // A read whose alignment covers no reference base (all soft clips, say) has an end before
        // its start, and nothing to count.
        if end < start || end < block.start.0 || start > block.end.0 {
            continue;
        }
        // Every read on the block counts toward its read group's shape, whatever its bases do
        // (`read_stray.md` §3.4).
        tally.add_mapped_read(
            read.read_group,
            read.mapq,
            read.mate,
            read.mate_role == MateRole::FirstOfPair,
        );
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
        let group_name = group_names
            .get(read.read_group.get() as usize)
            .copied()
            .unwrap_or_default();
        debug_assert!(
            !group_name.is_empty(),
            "a read of read group {} is not among the sample's read groups",
            read.read_group.get()
        );
        let pair_key = mate_pair_key(group_name, &read.qname);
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
                            run_extension: run_extension_class(
                                &read.seq,
                                offset,
                                read.is_reverse_strand,
                            )
                            .map(|class| class as u8),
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
        // A position no read covers borrows an emptied buffer, so that it does not add one.
        let mut reads = scratch
            .pending
            .pop_front()
            .or_else(|| scratch.spare.pop())
            .unwrap_or_default();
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

    /// Checks every `choose_blocks` result must pass: 10 Mb in all, every piece inside a region,
    /// in reference order, none overlapping.
    fn assert_well_formed(regions: &[GenomeRegion], pieces: &[GenomeRegion]) {
        let total: u64 = pieces.iter().map(|piece| piece.len()).sum();
        assert_eq!(total, BLOCKS as u64 * BLOCK_LENGTH);
        for piece in pieces {
            let inside = regions.iter().any(|r| {
                r.contig == piece.contig && r.start.0 <= piece.start.0 && piece.end.0 <= r.end.0
            });
            assert!(inside, "{piece:?}");
        }
        for pair in pieces.windows(2) {
            assert!(
                pair[0].contig < pair[1].contig
                    || (pair[0].contig == pair[1].contig && pair[0].end.0 < pair[1].start.0),
                "{pair:?}"
            );
        }
    }

    #[test]
    fn longer_regions_give_10_mb_inside_them_without_overlap() {
        let regions = [
            region(1, 5_000_001, 25_000_000),
            region(0, 1, 30_000_000),
            region(2, 1, 50_000),
        ];
        let pieces = choose_blocks(&regions);
        assert_well_formed(&regions, &pieces);
        // A block is cut only where it crosses from one region into the next.
        assert!(pieces.len() <= BLOCKS + 2, "{} pieces", pieces.len());
    }

    #[test]
    fn regions_just_over_10_mb_still_hold_all_100_blocks() {
        let regions = [region(0, 1, 10_000_500)];
        let pieces = choose_blocks(&regions);
        assert_well_formed(&regions, &pieces);
    }

    #[test]
    fn short_targets_are_read_10_mb_at_a_time_across_them() {
        // 10,000 targets of 3,000 bases, 2,000 bases apart: 30 Mb, like a small exome. A block
        // that stopped at its target's end would hold 3,000 bases at most.
        let regions: Vec<GenomeRegion> = (0..10_000u64)
            .map(|i| region(0, 1 + 5_000 * i, 3_000 + 5_000 * i))
            .collect();
        let pieces = choose_blocks(&regions);
        assert_well_formed(&regions, &pieces);
        assert!(pieces.len() >= 3_000, "{} pieces", pieces.len());
    }

    #[test]
    fn the_same_regions_always_give_the_same_blocks() {
        let regions = [region(0, 1, 200_000_000), region(3, 1, 80_000_000)];
        assert_eq!(choose_blocks(&regions), choose_blocks(&regions));
    }

    #[test]
    fn a_region_holds_blocks_in_proportion_to_its_length() {
        let regions = [region(0, 1, 300_000_000), region(1, 1, 100_000_000)];
        let pieces = choose_blocks(&regions);
        let on_first: u64 = pieces
            .iter()
            .filter(|b| b.contig == ContigId(0))
            .map(|b| b.len())
            .sum();
        // Expected 75 of the 100 blocks; a binomial spread of about ±4.
        assert!(
            (6_300_000..=8_700_000).contains(&on_first),
            "{on_first} bases"
        );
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
        let tally = measure_sample(
            &reads,
            &[(ReadGroupId(0), "rg")],
            &blocks,
            fixture_reference_bases,
        )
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

    /// Every read on a block counts toward its read group's shape: the highest MAPQ, whether it is
    /// paired, and its proper pairs' fragments, each once, from the first read of the pair
    /// (`read_stray.md` §3.4).
    #[test]
    fn the_pass_measures_each_read_group_s_top_mapq_pairing_and_fragments() {
        use crate::bam::alignment_input::{FLAG_FIRST_OF_PAIR, FLAG_PAIRED, FLAG_PROPER_PAIR};
        use crate::read::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference_bases, fixture_reference_from_its_index, header, indexed_bam,
            matching_contigs,
        };
        use crate::read::read_class::DEFAULT_FRAGMENT_BOUND;
        use noodles_core::Position as RecordPosition;
        use noodles_sam::alignment::record::{Flags, MappingQuality};
        // 16 reads on chr2. Even ones: first of a proper pair whose mate is on chr2, fragment 150
        // bases. Odd ones: second of a pair whose mate is on chr1. MAPQ 30, but 45 for read 7.
        let records: Vec<_> = (0..16usize)
            .map(|i| {
                let start = 1 + 10 * i;
                let mut record = fixture_read(&format!("read{i}"), start, &[]);
                let (flags, mate_contig, tlen) = if i % 2 == 0 {
                    (FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_FIRST_OF_PAIR, 1, 150)
                } else {
                    (FLAG_PAIRED, 0, 0)
                };
                *record.flags_mut() = Flags::from(flags);
                *record.mate_reference_sequence_id_mut() = Some(mate_contig);
                *record.mate_alignment_start_mut() =
                    Some(RecordPosition::try_from(start + 100).unwrap());
                *record.template_length_mut() = tlen;
                *record.mapping_quality_mut() = MappingQuality::new(if i == 7 { 45 } else { 30 });
                record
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
        let tally = measure_sample(
            &reads,
            &[(ReadGroupId(0), "rg")],
            &blocks,
            fixture_reference_bases,
        )
        .expect("the pass runs");

        let mapping = &tally.mapping[0];
        assert_eq!(mapping.paired_reads, 16);
        assert_eq!(mapping.unpaired_reads, 0);
        assert_eq!(mapping.fragment_lengths.get(&150), Some(&8));
        assert_eq!(mapping.fragments(), 8);
        let (group, shape) = tally.shapes()[0];
        assert_eq!(group, ReadGroupId(0));
        assert_eq!(shape.top_mapq, 45);
        assert!(shape.paired);
        // 8 proper pairs are too few to measure the bound.
        assert_eq!(shape.fragment_bound, DEFAULT_FRAGMENT_BOUND);
        assert!(!shape.fragment_bound_measured);
    }

    #[test]
    fn a_read_covering_no_reference_base_is_skipped() {
        use crate::read::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference_bases, fixture_reference_from_its_index, header, indexed_bam,
            matching_contigs,
        };
        use noodles_sam::alignment::record::cigar::Op;
        use noodles_sam::alignment::record::cigar::op::Kind;
        // A mapped read inside the block whose 50 bases are all soft-clipped, beside an ordinary
        // read: its alignment ends before it starts.
        let mut clipped = fixture_read("clipped", 30, &[]);
        *clipped.cigar_mut() = [Op::new(Kind::SoftClip, 50)].into_iter().collect();
        let records = vec![fixture_read("plain", 21, &[]), clipped];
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
        let tally = measure_sample(
            &reads,
            &[(ReadGroupId(0), "rg")],
            &[region(1, 1, 200)],
            fixture_reference_bases,
        )
        .expect("the pass runs");
        assert_eq!(tally.depth_sum, 50);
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
        let tally = measure_sample(
            &reads,
            &[(ReadGroupId(0), "rg")],
            &blocks,
            fixture_reference_bases,
        )
        .expect("the pass runs");
        assert_eq!(tally.positions, 10);
        assert_eq!(tally.depth_sum, 50);
        assert_eq!(tally.read_groups[0].1.counted_bases[30], 50);
    }

    /// The first pass over `records` on `block`, a block of `chr2`.
    fn counted_on(
        records: &[noodles_sam::alignment::RecordBuf],
        block: GenomeRegion,
    ) -> SampleTally {
        use crate::read::ReadFilterConfig;
        use crate::read::input::test_fixtures::{
            fixture_reference_bases, fixture_reference_from_its_index, header, indexed_bam,
            matching_contigs,
        };
        let (_reference_dir, reference) = fixture_reference_from_its_index();
        let (_bam_dir, bam) = indexed_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg1", Some("S1"))],
            ),
            records,
        );
        let reads = SampleReads::open_only_sample(&[bam], &reference, ReadFilterConfig::default())
            .expect("the fixture sample opens");
        measure_sample(
            &reads,
            &[(ReadGroupId(0), "rg")],
            &[block],
            fixture_reference_bases,
        )
        .expect("the pass runs")
    }

    /// **A pair's fragment is counted once, though both its mates state its length.**
    #[test]
    fn a_pair_whose_two_mates_are_on_the_block_adds_one_fragment() {
        use crate::bam::alignment_input::{FLAG_FIRST_OF_PAIR, FLAG_PAIRED, FLAG_PROPER_PAIR};
        const FLAG_SECOND_OF_PAIR: u16 = 0x80;
        use noodles_core::Position as RecordPosition;
        use noodles_sam::alignment::record::Flags;
        let mate = |start: usize, mate_start: usize, role: u16, tlen: i32| {
            let mut record = fixture_read("pair", start, &[]);
            *record.flags_mut() = Flags::from(FLAG_PAIRED | FLAG_PROPER_PAIR | role);
            *record.mate_reference_sequence_id_mut() = Some(1);
            *record.mate_alignment_start_mut() =
                Some(RecordPosition::try_from(mate_start).unwrap());
            *record.template_length_mut() = tlen;
            record
        };
        let tally = counted_on(
            &[
                mate(1, 101, FLAG_FIRST_OF_PAIR, 150),
                mate(101, 1, FLAG_SECOND_OF_PAIR, -150),
            ],
            region(1, 1, 200),
        );
        assert_eq!(tally.mapping[0].paired_reads, 2);
        assert_eq!(tally.mapping[0].fragments(), 1);
    }

    /// **The run a base extends is the one the sequencer read just before it**: to its left in a
    /// forward read, to its right in a reverse one. The 50 bases are `A` but for a `C` at offset
    /// 10, and the block holds offsets 11 to 14: read forward they follow the `C` and extend runs
    /// of 0, 1, 2 and 3 bases; read backward each has more than 34 `A` before it.
    #[test]
    fn a_base_s_run_is_measured_in_the_direction_the_read_was_sequenced() {
        use noodles_sam::alignment::record::Flags;
        let forward = fixture_read("read", 21, &[(31, b'C', 20)]);
        let mut reverse = forward.clone();
        *reverse.flags_mut() = Flags::from(0x10);
        let bases_by_class = |record| {
            let tally = counted_on(&[record], region(1, 32, 35));
            assert_eq!(tally.read_groups[0].1.total_counted_bases(), 4);
            tally.run_extension[0]
                .iter()
                .map(|class| class.total_counted_bases())
                .collect::<Vec<_>>()
        };
        assert_eq!(bases_by_class(forward), [1, 1, 1, 0, 0]);
        assert_eq!(bases_by_class(reverse), [0, 0, 0, 0, 4]);
    }

    /// **A mismatch among the read's last bases does not rule itself out.** It keeps out the
    /// read's other 49 bases, as a difference at the read's end does, and is counted itself.
    #[test]
    fn a_mismatch_at_the_read_s_end_is_counted_and_its_read_s_other_bases_are_not() {
        let tally = counted_on(
            &[fixture_read("read", 21, &[(66, b'C', 30)])],
            region(1, 1, 200),
        );
        let counts = &tally.read_groups[0].1;
        assert_eq!(counts.total_counted_bases(), 1);
        assert_eq!(counts.total_mismatches(), 1);
    }

    /// **Clipped and inserted bases are passed over**: 5 clipped `G`, 20 aligned `A`, 3 inserted
    /// `T` and 22 aligned `A`, on a reference that is all `A`, are 42 counted bases and no
    /// mismatch.
    #[test]
    fn clipped_and_inserted_bases_are_not_compared_with_the_reference() {
        use noodles_sam::alignment::record::cigar::Op;
        use noodles_sam::alignment::record::cigar::op::Kind;
        use noodles_sam::alignment::record_buf::Sequence;
        let mut record = fixture_read("read", 21, &[]);
        *record.cigar_mut() = [
            Op::new(Kind::SoftClip, 5),
            Op::new(Kind::Match, 20),
            Op::new(Kind::Insertion, 3),
            Op::new(Kind::Match, 22),
        ]
        .into_iter()
        .collect();
        let bases = [[b'G'; 5].as_slice(), &[b'A'; 20], &[b'T'; 3], &[b'A'; 22]].concat();
        *record.sequence_mut() = Sequence::from(bases);
        let tally = counted_on(&[record], region(1, 1, 200));
        let counts = &tally.read_groups[0].1;
        assert_eq!(counts.total_counted_bases(), 42);
        assert_eq!(counts.total_mismatches(), 0);
    }
}
