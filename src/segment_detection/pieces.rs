//! **The pieces the genome is worked on in**, so that the memory a cohort takes does not grow with
//! its genome.

use std::ops::Range;

use super::WINDOW_BP;
use crate::segment_summary::BLOCK_BP;
use crate::types::ContigId;

const _: () = assert!(BLOCK_BP.is_multiple_of(WINDOW_BP));
/// Windows in one block of a summary, the unit a piece is made of.
pub(super) const WINDOWS_IN_BLOCK: usize = (BLOCK_BP / WINDOW_BP) as usize;

/// A run of a contig's blocks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Piece {
    pub contig: ContigId,
    /// The blocks read.
    pub blocks: Range<u32>,
    /// The blocks the piece answers for, inside `blocks`.
    pub core: Range<u32>,
}

impl Piece {
    pub(super) fn first_window(&self) -> usize {
        self.blocks.start as usize * WINDOWS_IN_BLOCK
    }

    /// The windows the piece answers for, numbered from its first; it has `windows` in all.
    pub(super) fn core_windows(&self, windows: usize) -> Range<usize> {
        let from_the_first = |block: u32| (block - self.blocks.start) as usize * WINDOWS_IN_BLOCK;
        from_the_first(self.core.start).min(windows)..from_the_first(self.core.end).min(windows)
    }

    /// Its first position and how many bases it has, on a contig of `length`.
    pub(super) fn bases(&self, length: u32) -> (u32, u32) {
        let first = self.blocks.start * BLOCK_BP;
        (first + 1, (self.blocks.end * BLOCK_BP).min(length) - first)
    }
}

/// **Every contig cut in pieces that answer for `core` blocks each** and read `overlap` more on
/// either side, in genome order. `contigs` gives each contig's length.
pub(super) fn cut(contigs: &[(ContigId, u32)], core: u32, overlap: u32) -> Vec<Piece> {
    let mut pieces = Vec::new();
    for &(contig, length) in contigs {
        let blocks = length.div_ceil(BLOCK_BP);
        for first in (0..blocks).step_by(core.max(1) as usize) {
            let end = (first + core.max(1)).min(blocks);
            pieces.push(Piece {
                contig,
                blocks: first.saturating_sub(overlap)..(end + overlap).min(blocks),
                core: first..end,
            });
        }
    }
    pieces
}

/// **Of `all` the pieces, as many as have `wanted` bases, spread evenly**, or all where they have fewer.
/// `bases_of` gives a piece's. A piece counts by its bases: in a genome of short contigs most pieces are
/// far shorter than the longest that they are cut in.
pub(super) fn spread(all: Vec<Piece>, wanted: u64, bases_of: impl Fn(&Piece) -> u64) -> Vec<Piece> {
    let bases: Vec<u64> = all.iter().map(&bases_of).collect();
    let genome: u64 = bases.iter().sum();
    if genome <= wanted {
        return all;
    }
    // Along the genome the share taken so far keeps to the share wanted: a piece is taken where, with it,
    // that is nearer than without.
    let (mut passed, mut taken) = (0u64, 0u64);
    all.into_iter()
        .zip(bases)
        .filter(|&(_, bases)| {
            passed += bases;
            let take = 2 * u128::from(passed) * u128::from(wanted)
                > u128::from(2 * taken + bases) * u128::from(genome);
            taken += if take { bases } else { 0 };
            take
        })
        .map(|(piece, _)| piece)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const CONTIGS: [(ContigId, u32); 2] = [(ContigId(0), 12_300_000), (ContigId(3), 900)];

    /// Every block is some piece's own, once, whatever the overlap.
    #[test]
    fn the_pieces_answer_for_every_block_once() {
        for overlap in [0, 1, 4] {
            let pieces = cut(&CONTIGS, 5, overlap);
            let own: Vec<(u32, u32)> = pieces
                .iter()
                .flat_map(|piece| piece.core.clone().map(|block| (piece.contig.get(), block)))
                .collect();
            let every: Vec<(u32, u32)> = (0..13).map(|block| (0, block)).chain([(3, 0)]).collect();
            assert_eq!(own, every);
        }
    }

    #[test]
    fn a_piece_at_a_contigs_end_stops_there() {
        let pieces = cut(&CONTIGS, 5, 1);
        assert_eq!(pieces[1].blocks, 4..11);
        assert_eq!(pieces[1].core_windows(14_000), 2_000..12_000);
        assert_eq!(pieces[2].bases(12_300_000), (9_000_001, 3_300_000));
        assert_eq!(pieces[2].core_windows(6_600), 2_000..6_600);
        assert_eq!(pieces[3].bases(900), (1, 900));
    }

    /// The bases of the pieces of contigs of `length`.
    fn of_contigs_of(length: u32) -> impl Fn(&Piece) -> u64 {
        move |piece| u64::from(piece.bases(length).1)
    }

    #[test]
    fn a_small_genome_is_used_whole_and_a_large_one_evenly() {
        let small = [(ContigId(0), 12_300_000)];
        assert_eq!(
            spread(cut(&small, 2, 0), 40_000_000, of_contigs_of(12_300_000)),
            cut(&small, 2, 0)
        );
        let large = [(ContigId(0), 400_000_000)];
        let firsts: Vec<u32> = spread(cut(&large, 2, 0), 8_000_000, of_contigs_of(400_000_000))
            .iter()
            .map(|piece| piece.core.start)
            .collect();
        assert_eq!(firsts, [50, 150, 250, 350]);
    }

    /// **A genome in short contigs gives the bases asked for**, from all along it. By the number of
    /// pieces, 200 kb of these 200 Mb were used for the 40 Mb asked for.
    #[test]
    fn short_contigs_add_up_to_the_bases_wanted() {
        let contigs: Vec<(ContigId, u32)> = (0..20_000).map(|at| (ContigId(at), 10_000)).collect();
        let taken = spread(cut(&contigs, 2, 0), 40_000_000, of_contigs_of(10_000));
        assert_eq!(taken.len(), 4_000);
        for (at, piece) in taken.iter().enumerate() {
            assert_eq!(piece.contig.get() as usize / 5, at);
        }
    }
}
