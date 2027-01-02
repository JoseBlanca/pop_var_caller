//! **One sample's segment summary**: what a cohort step needs of a sample to find the segments it
//! carries duplicated and the segments where it is inbred, small enough to be read for thousands
//! of samples without opening any sample's records
//! (`doc/devel/ng/spec/segment_summary.md`).
//!
//! It holds three things:
//!
//! - the sample's **histogram of window depth by GC content**, from which
//!   [`SingleCopyCoverageModel`](crate::paralog::SingleCopyCoverageModel) fits the depth one copy
//!   gives;
//! - its **depth along the genome**, summed over windows of [`DEPTH_WINDOW_BP`] bases that start at
//!   the same reference coordinates in every sample, with every stretch no read covers listed
//!   exactly;
//! - the **reads of each allele** at the positions where a heterozygote explains the sample's reads
//!   better than misreads do.
//!
//! `generate-psps` gathers it while it walks the sample ([`SegmentSummaryGatherer`]) and seals it in
//! the psp's trailer, after the census. [`SegmentSummaryReader`] reads it back, one stretch of
//! [`BLOCK_BP`] bases at a time, without touching a record. Nothing here decides what is duplicated
//! or inbred.
//!
//! **What it depends on**: `locus_generation` and `window_coverage` for what a locus shows and what
//! depth is, and `psp` for the file. `run` and `cli` use it, never the reverse.

mod encoding;
mod gatherer;
mod reader;

pub use gatherer::SegmentSummaryGatherer;
pub use reader::{BlockBuffers, SegmentSummaryError, SegmentSummaryReader, census_extent_in};

use crate::types::{ContigId, Position};

/// The length of the windows depth is summed over, in bases.
///
/// **Shorter than a read, because the depth stands for the reads at the positions that are not
/// stored.** Positions closer than a read's length share most of their reads, so a window's mean
/// says how many reads a position in it has. At 100 bases the count read off the window misses the
/// real one by half of what read sampling alone would scatter it by, at 3, 15 and 30 reads a
/// position alike; at 500 bases it misses by nine tenths of it. Windows of 50 bases halve the error
/// in variance and cost 10 kB more a megabase (spec §4.2). It divides the coverage model's
/// 500-base window ([`WINDOW_BP`](crate::window_coverage::WINDOW_BP)), so that five of these add up
/// to one of those.
pub const DEPTH_WINDOW_BP: u32 = 100;

/// How many bases of reference one block of the summary covers: the unit it is compressed and read
/// in, starting at multiples of this in every sample.
pub const BLOCK_BP: u32 = 1_000_000;

/// How many windows a block holds at most.
const WINDOWS_PER_BLOCK: usize = (BLOCK_BP / DEPTH_WINDOW_BP) as usize;

const _: () = assert!(
    BLOCK_BP.is_multiple_of(DEPTH_WINDOW_BP)
        && crate::window_coverage::WINDOW_BP.is_multiple_of(DEPTH_WINDOW_BP),
    "windows must not cross a block's edge, and must add up to the coverage model's window",
);

/// **What a read shows at one position**, as the summary counts it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum ShownAllele {
    /// The reference base, whatever its letter.
    Reference = 0,
    /// An `A` where the reference has another base.
    A = 1,
    /// A `C` where the reference has another base.
    C = 2,
    /// A `G` where the reference has another base.
    G = 3,
    /// A `T` where the reference has another base.
    T = 4,
    /// Anything else: an insertion or a deletion that starts after this base, or a base that is
    /// none of the four letters.
    Other = 5,
}

impl ShownAllele {
    /// How many there are.
    pub const COUNT: usize = 6;

    /// All of them, in the order their reads are stored.
    pub const ALL: [Self; Self::COUNT] = [
        Self::Reference,
        Self::A,
        Self::C,
        Self::G,
        Self::T,
        Self::Other,
    ];
}

/// **The reads of each allele at one stored position.** They add up to the position's depth, less
/// the reads the walk's cap discarded there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlleleReads {
    /// Where, on the block's contig.
    pub position: Position,
    /// Reads by [`ShownAllele`], in [`ShownAllele::ALL`]'s order.
    reads: [u32; ShownAllele::COUNT],
}

impl AlleleReads {
    #[cfg(test)]
    pub(crate) fn for_tests(position: Position, reads: [u32; ShownAllele::COUNT]) -> Self {
        Self { position, reads }
    }

    /// The reads that show `allele`.
    #[must_use]
    pub fn of(&self, allele: ShownAllele) -> u32 {
        self.reads[allele as usize]
    }

    /// The reads at the position, whatever they show.
    #[cfg(test)]
    #[must_use]
    pub fn total(&self) -> u32 {
        self.reads.iter().fold(0, |sum, n| sum.saturating_add(*n))
    }
}

/// **What the summary says of the sample at one position.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EvidenceAtPosition {
    /// No read covers it, or the ground was not walked: nothing is known.
    NoReads,
    /// The position is stored, with its reads counted.
    Counted(AlleleReads),
    /// The position is not stored: its reads explain a sample homozygous for the reference at least
    /// as well as a heterozygote. The number is **how many reads it is expected to have**, the mean
    /// over the covered positions of its window. It is not a count.
    ReferenceWithExpectedReads(f64),
}

/// Which stretch of [`BLOCK_BP`] bases a block covers: number `n` on a contig holds positions
/// `n × BLOCK_BP + 1` to `(n + 1) × BLOCK_BP`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct BlockPlace {
    pub contig: ContigId,
    pub number: u32,
}

impl BlockPlace {
    /// The block that holds `position`.
    #[must_use]
    pub fn holding(contig: ContigId, position: Position) -> Self {
        let zero_based = position.get().saturating_sub(1);
        Self {
            contig,
            // A contig of 4 million blocks would be 4 Tb long.
            number: u32::try_from(zero_based / u64::from(BLOCK_BP)).unwrap_or(u32::MAX),
        }
    }

    /// The block's first position.
    #[must_use]
    pub fn first_position(self) -> Position {
        Position(u64::from(self.number) * u64::from(BLOCK_BP) + 1)
    }
}

/// **One block of a sample's summary, decoded.** Reused from block to block: reading one replaces
/// what it held.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SummaryBlock {
    place: BlockPlace,
    /// The depth summed over each window, up to the last window with a covered position.
    depth_sums: Vec<u32>,
    /// The stretches with reads, as offsets from the block's first position: first, and one past the
    /// last. Ascending, with at least one uncovered position between two.
    covered: Vec<(u32, u32)>,
    /// The stored positions, ascending.
    allele_reads: Vec<AlleleReads>,
}

impl Default for SummaryBlock {
    fn default() -> Self {
        Self::empty_at(BlockPlace {
            contig: ContigId(0),
            number: 0,
        })
    }
}

impl SummaryBlock {
    fn empty_at(place: BlockPlace) -> Self {
        Self {
            place,
            depth_sums: Vec::new(),
            covered: Vec::new(),
            allele_reads: Vec::new(),
        }
    }

    fn clear_for(&mut self, place: BlockPlace) {
        self.place = place;
        self.depth_sums.clear();
        self.covered.clear();
        self.allele_reads.clear();
    }

    /// Which stretch of the genome this is.
    #[must_use]
    pub fn place(&self) -> BlockPlace {
        self.place
    }

    /// The positions stored with their reads, ascending.
    #[must_use]
    pub fn allele_reads(&self) -> &[AlleleReads] {
        &self.allele_reads
    }

    /// How many windows the block has, up to the last one with a read. Those after it have none.
    #[must_use]
    pub fn window_count(&self) -> usize {
        self.depth_sums.len()
    }

    /// The depth summed over window `window`, counted from the block's first position; 0 past the
    /// last window with a read.
    #[must_use]
    pub fn depth_sum(&self, window: usize) -> u32 {
        self.depth_sums.get(window).copied().unwrap_or(0)
    }

    /// **How many positions of window `window` a read covers.** A window with none says nothing of
    /// the sample's depth, which is not the same as a depth of 0.
    #[must_use]
    pub fn covered_positions(&self, window: usize) -> u32 {
        let first = window as u64 * u64::from(DEPTH_WINDOW_BP);
        let end = first + u64::from(DEPTH_WINDOW_BP);
        let from = self
            .covered
            .partition_point(|&(_, stretch_end)| u64::from(stretch_end) <= first);
        self.covered[from..]
            .iter()
            .take_while(|&&(start, _)| u64::from(start) < end)
            .map(|&(start, stretch_end)| {
                (u64::from(stretch_end).min(end) - u64::from(start).max(first)) as u32
            })
            .sum()
    }

    /// The mean depth over the covered positions of window `window`; `None` where no read covers it.
    #[must_use]
    pub fn mean_depth(&self, window: usize) -> Option<f64> {
        let covered = self.covered_positions(window);
        (covered > 0).then(|| f64::from(self.depth_sum(window)) / f64::from(covered))
    }

    /// Whether a read covers `position`.
    #[must_use]
    pub fn is_covered(&self, position: Position) -> bool {
        let Some(offset) = self.offset_of(position) else {
            return false;
        };
        let at = self.covered.partition_point(|&(_, end)| end <= offset);
        self.covered
            .get(at)
            .is_some_and(|&(start, _)| start <= offset)
    }

    /// What the summary says of `position`, which is on the block's contig. A position outside the
    /// block has [`NoReads`](EvidenceAtPosition::NoReads).
    #[must_use]
    pub fn evidence_at(&self, position: Position) -> EvidenceAtPosition {
        if let Ok(at) = self
            .allele_reads
            .binary_search_by_key(&position, |stored| stored.position)
        {
            return EvidenceAtPosition::Counted(self.allele_reads[at]);
        }
        let expected = self
            .is_covered(position)
            .then(|| self.offset_of(position))
            .flatten()
            .and_then(|offset| self.mean_depth((offset / DEPTH_WINDOW_BP) as usize));
        expected.map_or(
            EvidenceAtPosition::NoReads,
            EvidenceAtPosition::ReferenceWithExpectedReads,
        )
    }

    /// How far `position` is from the block's first; `None` outside the block.
    fn offset_of(&self, position: Position) -> Option<u32> {
        position
            .get()
            .checked_sub(self.place.first_position().get())
            .and_then(|offset| u32::try_from(offset).ok())
            .filter(|offset| *offset < BLOCK_BP)
    }

    /// Count `depth` reads at `position`, which is in the block and not before any position given
    /// earlier.
    fn cover(&mut self, position: Position, depth: u32) {
        let offset = self
            .offset_of(position)
            .expect("a position is given to the block that holds it");
        let window = (offset / DEPTH_WINDOW_BP) as usize;
        if self.depth_sums.len() <= window {
            self.depth_sums.resize(window + 1, 0);
        }
        self.depth_sums[window] = self.depth_sums[window].saturating_add(depth);
        match self.covered.last_mut() {
            Some((_, end)) if offset < *end => {}
            Some((_, end)) if offset == *end => *end += 1,
            _ => self.covered.push((offset, offset + 1)),
        }
    }
}

#[cfg(test)]
mod tests;
