//! **A read's class: its MAPQ band and where its mate is** (`doc/devel/ng/spec/read_stray.md` §2).
//!
//! The misplacement table gives one chance of having been placed here from another copy per read
//! class and read group. A class joins two things the aligner says about a read:
//!
//! - its **MAPQ class**: the stated MAPQ in a band of ten (20–29, 30–39, …), and the read group's
//!   highest MAPQ as a class of its own. Aligners give their highest value to reads they consider
//!   unique (novoalign 70, BWA and minimap2 60), and those behave unlike their neighbours in both
//!   aligners measured;
//! - its **mate placement**: *in place* when the mate is mapped on the same contig and the
//!   fragment is 1 to `B` bases long, `B` the read group's fragment-length bound; *elsewhere* for
//!   any other paired read; *unpaired* for a read from a single-end library.
//!
//! A read carries the raw facts, [`MateGeometry`], from the moment it is prepared. The class needs
//! the read group's highest MAPQ and `B`, [`ReadGroupShape`], which the base-quality
//! recalibration's first pass measures before the walk ([`MappingTally`]), so it is formed only
//! where the shape is known.

use std::collections::BTreeMap;

use smallvec::SmallVec;

use crate::bam::alignment_input::{FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_PROPER_PAIR};
use crate::types::{MisplacementSums, MisplacementTally};

/// **The fragment-length bound a read group gets when it has too few proper pairs to measure
/// one** (`read_stray.md` §6), in bases. Soft: a fixed number standing for a short-insert library.
pub const DEFAULT_FRAGMENT_BOUND: u32 = 1_500;

/// **The share of a read group's proper pairs whose fragment the bound must cover**: its 99.9th
/// percentile (`read_stray.md` §6).
pub const FRAGMENT_BOUND_QUANTILE: f64 = 0.999;

/// **The fewest proper pairs a read group needs for its bound to be measured.** At 1,000 the
/// 99.9th percentile is the longest fragment but one; fewer and it would be the longest fragment
/// seen, one chimeric pair away from any value.
pub const MIN_FRAGMENTS_FOR_BOUND: u64 = 1_000;

/// **The MAPQ SAM reserves for "not available"**, which says nothing about placement. It is left
/// out of a read group's highest MAPQ, and a read carrying it is classed with the highest.
pub const MAPQ_UNAVAILABLE: u8 = 255;

/// **Where a read's mate is, as the alignment record says**: the facts the mate placement is
/// formed from once the read group's fragment-length bound is known.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MateGeometry {
    /// Not paired: SAM flag `0x1` unset.
    Unpaired,
    /// Paired, and the mate is unmapped (flag `0x8`) or has no position.
    MateUnmapped,
    /// Paired, the mate mapped on another contig.
    MateOnOtherContig,
    /// Paired, the mate mapped on this read's contig.
    MateOnSameContig {
        /// `|TLEN|`, the fragment's length as the aligner wrote it; 0 where it wrote none.
        fragment_length: u32,
        /// Whether the aligner marked the pair proper (flag `0x2`). Only the bound's measurement
        /// reads it: the placement is judged by the fragment length alone.
        proper_pair: bool,
    },
}

impl MateGeometry {
    /// The geometry of a read with SAM `flag` on contig `ref_id`, its mate's contig
    /// `mate_ref_id`, and the template length `tlen` (SAM `TLEN`).
    #[must_use]
    pub fn of(flag: u16, ref_id: usize, mate_ref_id: Option<usize>, tlen: i32) -> Self {
        if flag & FLAG_PAIRED == 0 {
            return MateGeometry::Unpaired;
        }
        match mate_ref_id {
            _ if flag & FLAG_MATE_UNMAPPED != 0 => MateGeometry::MateUnmapped,
            None => MateGeometry::MateUnmapped,
            Some(mate) if mate != ref_id => MateGeometry::MateOnOtherContig,
            Some(_) => MateGeometry::MateOnSameContig {
                fragment_length: tlen.unsigned_abs(),
                proper_pair: flag & FLAG_PROPER_PAIR != 0,
            },
        }
    }

    /// The read's mate placement, given its read group's fragment-length bound.
    #[must_use]
    pub fn placement(self, fragment_bound: u32) -> MatePlacement {
        match self {
            MateGeometry::Unpaired => MatePlacement::Unpaired,
            MateGeometry::MateOnSameContig {
                fragment_length, ..
            } if (1..=fragment_bound).contains(&fragment_length) => MatePlacement::InPlace,
            MateGeometry::MateUnmapped
            | MateGeometry::MateOnOtherContig
            | MateGeometry::MateOnSameContig { .. } => MatePlacement::Elsewhere,
        }
    }
}

/// **Where a read's mate is, judged against its read group's fragment-length bound**
/// (`read_stray.md` §2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MatePlacement {
    /// The mate is mapped on the same contig, and the fragment is 1 to `B` bases long.
    InPlace,
    /// Any other paired read: mate unmapped, on another contig, or too far.
    Elsewhere,
    /// A read from a single-end library.
    Unpaired,
}

impl MatePlacement {
    /// How many placements there are.
    pub const COUNT: usize = 3;

    /// The placement's index, 0 to [`Self::COUNT`] − 1.
    #[must_use]
    pub fn index(self) -> usize {
        match self {
            MatePlacement::InPlace => 0,
            MatePlacement::Elsewhere => 1,
            MatePlacement::Unpaired => 2,
        }
    }
}

/// **A stated MAPQ in its band** (`read_stray.md` §2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MapqClass {
    /// MAPQ from `10·n` to `10·n + 9`, and below the read group's highest; `n` is the value
    /// held. MAPQ 20–29 is `Band(2)`. The band holding the highest MAPQ stops one below it.
    Band(u8),
    /// The read group's highest MAPQ (and [`MAPQ_UNAVAILABLE`]), or above it.
    Top,
}

impl MapqClass {
    /// The class of a read at `mapq` in a read group whose highest MAPQ is `top_mapq`.
    ///
    /// A read above `top_mapq` is classed with it: the highest is measured on the first pass's
    /// blocks, and a read elsewhere can exceed it.
    #[must_use]
    pub fn of(mapq: u8, top_mapq: u8) -> Self {
        if mapq >= top_mapq || mapq == MAPQ_UNAVAILABLE {
            MapqClass::Top
        } else {
            MapqClass::Band(mapq / 10)
        }
    }

    /// The MAPQ values this class spans in a read group whose highest is `top_mapq`, inclusive.
    #[must_use]
    pub fn span(self, top_mapq: u8) -> (u8, u8) {
        match self {
            MapqClass::Top => (top_mapq, top_mapq),
            MapqClass::Band(band) => {
                let low = band.saturating_mul(10);
                let high = low.saturating_add(9).min(top_mapq.saturating_sub(1));
                (low, high)
            }
        }
    }
}

/// **A read's class**: its MAPQ class, its mate placement, and whether it carries the other
/// copy's fingerprint (`read_stray.md` §2, §3.5).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ReadClass {
    pub mapq: MapqClass,
    pub mate: MatePlacement,
    /// Whether the read's pair shares, with another pair showing the same sequence at the locus,
    /// a nearby difference from the reference at a position where the sample has no variant: the
    /// trace of another copy of the sequence (§3.5). Set only by the walk's fingerprint step.
    pub fingerprint: bool,
}

impl ReadClass {
    /// The class of a read at `mapq` with `mate` in a read group of `shape`.
    #[must_use]
    pub fn of(mapq: u8, mate: MateGeometry, shape: ReadGroupShape) -> Self {
        ReadClass {
            mapq: MapqClass::of(mapq, shape.top_mapq),
            mate: mate.placement(shape.fragment_bound),
            fingerprint: false,
        }
    }
}

/// **What a read group's classes are formed against**: its highest MAPQ and its fragment-length
/// bound, and whether it is paired, as the first pass measured them (`read_stray.md` §3.4).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadGroupShape {
    /// The highest MAPQ among the read group's reads on the first pass, [`MAPQ_UNAVAILABLE`] left
    /// out. 0 where it had no reads.
    pub top_mapq: u8,
    /// `B`, in bases: the 99.9th percentile of its proper pairs' fragment lengths, or
    /// [`DEFAULT_FRAGMENT_BOUND`] where it has fewer than [`MIN_FRAGMENTS_FOR_BOUND`].
    pub fragment_bound: u32,
    /// Whether the bound was measured (`true`) or is the default.
    pub fragment_bound_measured: bool,
    /// Whether most of its reads are paired.
    pub paired: bool,
}

impl ReadGroupShape {
    /// **The shape a read group gets where none was measured**: reads prepared outside a walk
    /// (tests, the first pass itself) and read groups the first pass met no read of. A top MAPQ of
    /// 60, BWA's and minimap2's; the default fragment-length bound; paired.
    pub const FALLBACK: ReadGroupShape = ReadGroupShape {
        top_mapq: 60,
        fragment_bound: DEFAULT_FRAGMENT_BOUND,
        fragment_bound_measured: false,
        paired: true,
    };
}

/// **A read class as one byte**, the way an observation stores it (`read_stray.md` §3.4).
///
/// The MAPQ part is the band `b` for [`MapqClass::Band`] (0 to 25: MAPQ 254 is in band 25) and 26
/// for [`MapqClass::Top`]; the code is `3 · part + placement` ([`MatePlacement::index`]), so 0 to
/// 80, and codes sort by MAPQ class first. A fingerprinted class (§3.5) adds
/// [`Self::FINGERPRINT_OFFSET`], so 81 to 161: every code a psp written without fingerprints holds
/// keeps its meaning.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ReadClassCode(pub u8);

impl ReadClassCode {
    /// The MAPQ part [`MapqClass::Top`] takes.
    const TOP_PART: u8 = 26;

    /// How many codes an unfingerprinted class takes: 0 to `UNFINGERPRINTED − 1`.
    pub const UNFINGERPRINTED: usize = (Self::TOP_PART as usize + 1) * MatePlacement::COUNT;

    /// What a fingerprinted class adds to its unfingerprinted code.
    pub const FINGERPRINT_OFFSET: u8 = Self::UNFINGERPRINTED as u8;

    /// How many codes there are: 0 to `COUNT − 1`.
    pub const COUNT: usize = 2 * Self::UNFINGERPRINTED;

    /// The code of a read group's top class with the mate in place, the class whose stated value
    /// is kept (`read_stray.md` §3.2): what a read prepared without a shape gets at MAPQ 60.
    pub const TOP_IN_PLACE: ReadClassCode = ReadClassCode(Self::TOP_PART * 3);

    /// The code of a read group's top class, unpaired: what a test read with no mate and the top
    /// MAPQ gets.
    pub const TOP_UNPAIRED: ReadClassCode = ReadClassCode(Self::TOP_PART * 3 + 2);

    /// `class` as a code.
    #[must_use]
    pub fn of(class: ReadClass) -> Self {
        let part = match class.mapq {
            MapqClass::Band(band) => band.min(Self::TOP_PART - 1),
            MapqClass::Top => Self::TOP_PART,
        };
        let offset = if class.fingerprint {
            Self::FINGERPRINT_OFFSET
        } else {
            0
        };
        ReadClassCode(offset + part * 3 + class.mate.index() as u8)
    }

    /// The class this code stands for; `None` for a byte no class encodes (162 and above).
    #[must_use]
    pub fn class(self) -> Option<ReadClass> {
        if usize::from(self.0) >= Self::COUNT {
            return None;
        }
        let fingerprint = self.0 >= Self::FINGERPRINT_OFFSET;
        let plain = self.0 % Self::FINGERPRINT_OFFSET;
        let part = plain / 3;
        let mapq = if part == Self::TOP_PART {
            MapqClass::Top
        } else {
            MapqClass::Band(part)
        };
        let mate = match plain % 3 {
            0 => MatePlacement::InPlace,
            1 => MatePlacement::Elsewhere,
            _ => MatePlacement::Unpaired,
        };
        Some(ReadClass {
            mapq,
            mate,
            fingerprint,
        })
    }

    /// Whether the code is of a fingerprinted class (§3.5).
    #[must_use]
    pub fn is_fingerprinted(self) -> bool {
        self.0 >= Self::FINGERPRINT_OFFSET
    }

    /// The same class with the fingerprint set. A code already fingerprinted is returned as it is.
    #[must_use]
    pub fn with_fingerprint(self) -> Self {
        if self.is_fingerprinted() {
            self
        } else {
            ReadClassCode(self.0 + Self::FINGERPRINT_OFFSET)
        }
    }

    /// The code of a read at `mapq` with `mate` in a read group of `shape`.
    #[must_use]
    pub fn of_read(mapq: u8, mate: MateGeometry, shape: ReadGroupShape) -> Self {
        Self::of(ReadClass::of(mapq, mate, shape))
    }
}

/// **One read group's counts on the first pass**, from which its [`ReadGroupShape`] is read.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MappingTally {
    /// The highest MAPQ seen, [`MAPQ_UNAVAILABLE`] left out; `None` before any read.
    pub top_mapq: Option<u8>,
    /// Reads seen with SAM flag `0x1` set.
    pub paired_reads: u64,
    /// Reads seen with it unset.
    pub unpaired_reads: u64,
    /// The fragment lengths of its proper pairs, each counted once, from the pair's first read:
    /// length → pairs. Distinct lengths number in the thousands at most, so a map is small and
    /// keeps the percentile exact.
    pub fragment_lengths: BTreeMap<u32, u64>,
}

impl MappingTally {
    /// Count one read at `mapq` with `mate`, which is the first of its pair when `first_of_pair`.
    pub fn add_read(&mut self, mapq: u8, mate: MateGeometry, first_of_pair: bool) {
        if mapq != MAPQ_UNAVAILABLE {
            self.top_mapq = Some(self.top_mapq.map_or(mapq, |top| top.max(mapq)));
        }
        match mate {
            MateGeometry::Unpaired => self.unpaired_reads += 1,
            MateGeometry::MateOnSameContig {
                fragment_length,
                proper_pair: true,
            } if first_of_pair && fragment_length > 0 => {
                self.paired_reads += 1;
                *self.fragment_lengths.entry(fragment_length).or_insert(0) += 1;
            }
            _ => self.paired_reads += 1,
        }
    }

    /// The proper pairs counted.
    #[must_use]
    pub fn fragments(&self) -> u64 {
        self.fragment_lengths.values().sum()
    }

    /// The read group's shape (`read_stray.md` §6).
    #[must_use]
    pub fn shape(&self) -> ReadGroupShape {
        // **A read group the first pass met no read of takes the fallback shape**, as its doc
        // says. Read off empty counts, it had a top MAPQ of 0, which classes every read as the
        // top class, and "unpaired", whose floor class a paired library never fills (review
        // 2026-12-20, finding 9).
        if self.paired_reads == 0 && self.unpaired_reads == 0 {
            return ReadGroupShape::FALLBACK;
        }
        let fragments = self.fragments();
        let measured = fragments >= MIN_FRAGMENTS_FOR_BOUND;
        let fragment_bound = if measured {
            quantile_of(&self.fragment_lengths, fragments, FRAGMENT_BOUND_QUANTILE)
        } else {
            DEFAULT_FRAGMENT_BOUND
        };
        ReadGroupShape {
            // Reads but no MAPQ among them (every one 255, "unavailable"): the fallback's top.
            top_mapq: self.top_mapq.unwrap_or(ReadGroupShape::FALLBACK.top_mapq),
            fragment_bound,
            fragment_bound_measured: measured,
            paired: self.paired_reads > self.unpaired_reads,
        }
    }
}

/// The smallest length at or below which at least `quantile` of `total` counts lie.
fn quantile_of(counts: &BTreeMap<u32, u64>, total: u64, quantile: f64) -> u32 {
    // The rank, 1-based, of the length that covers the quantile: ⌈q·n⌉.
    let rank = ((quantile * total as f64).ceil() as u64).clamp(1, total);
    let mut seen = 0u64;
    for (&length, &count) in counts {
        seen += count;
        if seen >= rank {
            return length;
        }
    }
    counts
        .keys()
        .next_back()
        .copied()
        .unwrap_or(DEFAULT_FRAGMENT_BOUND)
}

// ---------------------------------------------------------------------
// An observation's reads by class
// ---------------------------------------------------------------------

/// **One read class's share of an observation**: how many of its reads are of that class, their
/// summed MAPQ, and their misplacement weights pooled as the observation's are
/// (`read_stray.md` §3.4).
#[derive(Copy, Clone, PartialEq, Eq, Hash, Debug)]
pub struct ClassReads {
    pub class: ReadClassCode,
    /// Reads of this class.
    pub reads: u32,
    /// Their summed stated MAPQ: the class's mean MAPQ, where the table is absent, is
    /// `mapq_sum / reads`.
    pub mapq_sum: u32,
    /// Their `ln(1 − m)` pooled in the three groups of [`MisplacementSums`].
    pub misplacement: MisplacementSums,
}

/// **An observation's reads split by read class** (`read_stray.md` §3.4; psp 1.6), sorted by
/// class code with one entry per class present. Most observations hold one class, which is kept
/// inline.
///
/// It sits beside the observation's own totals rather than replacing them: summed over its
/// classes, the reads and the MAPQ sum equal the observation's exactly. The misplacement sums
/// equal it to within one step of [`SummedLnPlaced`](crate::types::SummedLnPlaced) per class and
/// group, because each class is rounded from its own float sum, as the observation is from its
/// whole one.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Default)]
pub struct ReadClassSplit {
    entries: SmallVec<[ClassReads; 1]>,
}

impl ReadClassSplit {
    /// No reads: an observation built where no class was recorded (the STR path, tests).
    #[must_use]
    pub fn none() -> Self {
        Self::default()
    }

    /// `entries` as a split: sorted by class, entries of one class added together, classes with
    /// no reads dropped.
    #[must_use]
    pub fn from_entries(entries: impl IntoIterator<Item = ClassReads>) -> Self {
        let mut split = Self::default();
        for entry in entries {
            split.add_entry(entry);
        }
        split
    }

    /// One read's split: `reads` reads of `class` at summed MAPQ `mapq_sum` and pooled weights
    /// `misplacement`.
    #[must_use]
    pub fn of_class(
        class: ReadClassCode,
        reads: u32,
        mapq_sum: u32,
        misplacement: MisplacementSums,
    ) -> Self {
        Self::from_entries([ClassReads {
            class,
            reads,
            mapq_sum,
            misplacement,
        }])
    }

    /// The classes present, in increasing code.
    pub fn iter(&self) -> impl Iterator<Item = &ClassReads> {
        self.entries.iter()
    }

    /// How many classes are present.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The reads summed over every class.
    #[must_use]
    pub fn reads(&self) -> u32 {
        self.entries
            .iter()
            .fold(0u32, |sum, entry| sum.saturating_add(entry.reads))
    }

    /// The MAPQ summed over every class.
    #[must_use]
    pub fn mapq_sum(&self) -> u32 {
        self.entries
            .iter()
            .fold(0u32, |sum, entry| sum.saturating_add(entry.mapq_sum))
    }

    /// The misplacement sums added over every class.
    #[must_use]
    pub fn misplacement(&self) -> MisplacementSums {
        self.entries.iter().map(|entry| entry.misplacement).sum()
    }

    /// This split with one more read, of `class` at `mapq` with `ln_placed`, re-rounded — for a
    /// path that adds reads to an observation already emitted, as
    /// [`MisplacementSums::plus_read`] does.
    #[must_use]
    pub fn plus_read(mut self, class: ReadClassCode, mapq: u8, ln_placed: f64) -> Self {
        match self
            .entries
            .binary_search_by_key(&class, |entry| entry.class)
        {
            Ok(at) => {
                let entry = &mut self.entries[at];
                entry.reads = entry.reads.saturating_add(1);
                entry.mapq_sum = entry.mapq_sum.saturating_add(u32::from(mapq));
                entry.misplacement = entry.misplacement.plus_read(ln_placed);
            }
            Err(at) => self.entries.insert(
                at,
                ClassReads {
                    class,
                    reads: 1,
                    mapq_sum: u32::from(mapq),
                    misplacement: MisplacementSums::NONE.plus_read(ln_placed),
                },
            ),
        }
        self
    }

    /// **The split thinned to `kept` reads in all**, for a pooled observation thinned to a read
    /// cap: each class keeps its share of `kept`, rounded so the classes still sum to `kept`
    /// exactly (largest remainder, ties to the lower class code), and each class's MAPQ sum and
    /// weights are scaled by the share of its own reads it kept. A class left with no reads is
    /// dropped.
    #[must_use]
    pub fn scaled_to(&self, kept: u32) -> Self {
        let total = self.reads();
        if total == 0 || kept >= total {
            return self.clone();
        }
        let fraction = f64::from(kept) / f64::from(total);
        let mut shares: SmallVec<[(u32, f64); 4]> = self
            .entries
            .iter()
            .map(|entry| {
                let exact = f64::from(entry.reads) * fraction;
                (exact.floor() as u32, exact - exact.floor())
            })
            .collect();
        let floors: u32 = shares.iter().map(|&(floor, _)| floor).sum();
        let mut order: SmallVec<[usize; 4]> = (0..shares.len()).collect();
        order.sort_by(|&a, &b| shares[b].1.total_cmp(&shares[a].1).then(a.cmp(&b)));
        for &at in order.iter().take(kept.saturating_sub(floors) as usize) {
            shares[at].0 += 1;
        }
        Self::from_entries(
            self.entries
                .iter()
                .zip(&shares)
                .map(|(entry, &(reads, _))| {
                    let own = f64::from(reads) / f64::from(entry.reads);
                    ClassReads {
                        class: entry.class,
                        reads,
                        mapq_sum: (f64::from(entry.mapq_sum) * own).round() as u32,
                        misplacement: entry.misplacement.scaled(own, reads),
                    }
                }),
        )
    }

    fn add_entry(&mut self, entry: ClassReads) {
        if entry.reads == 0 {
            return;
        }
        match self
            .entries
            .binary_search_by_key(&entry.class, |held| held.class)
        {
            Ok(at) => {
                let held = &mut self.entries[at];
                held.reads = held.reads.saturating_add(entry.reads);
                held.mapq_sum = held.mapq_sum.saturating_add(entry.mapq_sum);
                held.misplacement += entry.misplacement;
            }
            Err(at) => self.entries.insert(at, entry),
        }
    }
}

impl std::ops::AddAssign<&ReadClassSplit> for ReadClassSplit {
    fn add_assign(&mut self, other: &ReadClassSplit) {
        for entry in &other.entries {
            self.add_entry(*entry);
        }
    }
}

impl std::ops::Add<&ReadClassSplit> for ReadClassSplit {
    type Output = ReadClassSplit;

    fn add(mut self, other: &ReadClassSplit) -> ReadClassSplit {
        self += other;
        self
    }
}

impl<'a> std::iter::Sum<&'a ReadClassSplit> for ReadClassSplit {
    fn sum<I: Iterator<Item = &'a ReadClassSplit>>(terms: I) -> Self {
        terms.fold(ReadClassSplit::default(), |running, term| running + term)
    }
}

/// One class's share while the walk is still folding reads: floats for the weights, as
/// [`MisplacementTally`] keeps them.
#[derive(Copy, Clone, PartialEq, Debug)]
pub struct ClassTally {
    pub class: ReadClassCode,
    pub reads: u32,
    pub mapq_sum: u32,
    pub misplacement: MisplacementTally,
}

/// **[`ReadClassSplit`] while the walk is still folding reads**, rounded once when the
/// observation is emitted ([`rounded`](Self::rounded)), as the observation's own
/// [`MisplacementTally`] is.
#[derive(Clone, PartialEq, Debug, Default)]
pub struct ReadClassTally {
    entries: SmallVec<[ClassTally; 1]>,
}

impl ReadClassTally {
    /// Add `reads` reads of `class` with summed MAPQ `mapq_sum` and weights `misplacement`.
    pub fn add(
        &mut self,
        class: ReadClassCode,
        reads: u32,
        mapq_sum: u32,
        misplacement: &MisplacementTally,
    ) {
        match self
            .entries
            .binary_search_by_key(&class, |entry| entry.class)
        {
            Ok(at) => {
                let entry = &mut self.entries[at];
                entry.reads += reads;
                entry.mapq_sum += mapq_sum;
                entry.misplacement.add(misplacement);
            }
            Err(at) => self.entries.insert(
                at,
                ClassTally {
                    class,
                    reads,
                    mapq_sum,
                    misplacement: *misplacement,
                },
            ),
        }
    }

    /// The split as an observation carries it; a class with no reads is dropped.
    #[must_use]
    pub fn rounded(&self) -> ReadClassSplit {
        ReadClassSplit::from_entries(self.entries.iter().map(|entry| ClassReads {
            class: entry.class,
            reads: entry.reads,
            mapq_sum: entry.mapq_sum,
            misplacement: entry.misplacement.rounded(),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PAIRED_PROPER: u16 = FLAG_PAIRED | FLAG_PROPER_PAIR;

    fn same_contig(fragment_length: u32) -> MateGeometry {
        MateGeometry::MateOnSameContig {
            fragment_length,
            proper_pair: true,
        }
    }

    #[test]
    fn the_geometry_is_read_off_the_flag_the_mate_contig_and_the_template_length() {
        assert_eq!(MateGeometry::of(0, 3, Some(3), 400), MateGeometry::Unpaired);
        assert_eq!(
            MateGeometry::of(FLAG_PAIRED | FLAG_MATE_UNMAPPED, 3, Some(3), 0),
            MateGeometry::MateUnmapped
        );
        assert_eq!(
            MateGeometry::of(FLAG_PAIRED, 3, None, 0),
            MateGeometry::MateUnmapped
        );
        assert_eq!(
            MateGeometry::of(PAIRED_PROPER, 3, Some(4), 0),
            MateGeometry::MateOnOtherContig
        );
        assert_eq!(
            MateGeometry::of(PAIRED_PROPER, 3, Some(3), -412),
            same_contig(412)
        );
        assert_eq!(
            MateGeometry::of(FLAG_PAIRED, 3, Some(3), 412),
            MateGeometry::MateOnSameContig {
                fragment_length: 412,
                proper_pair: false
            }
        );
    }

    #[test]
    fn a_mate_is_in_place_only_on_the_same_contig_within_the_bound() {
        let bound = 700;
        assert_eq!(same_contig(400).placement(bound), MatePlacement::InPlace);
        assert_eq!(same_contig(700).placement(bound), MatePlacement::InPlace);
        assert_eq!(same_contig(701).placement(bound), MatePlacement::Elsewhere);
        // An aligner that wrote no template length says nothing about the fragment.
        assert_eq!(same_contig(0).placement(bound), MatePlacement::Elsewhere);
        assert_eq!(
            MateGeometry::MateOnOtherContig.placement(bound),
            MatePlacement::Elsewhere
        );
        assert_eq!(
            MateGeometry::MateUnmapped.placement(bound),
            MatePlacement::Elsewhere
        );
        assert_eq!(
            MateGeometry::Unpaired.placement(bound),
            MatePlacement::Unpaired
        );
    }

    #[test]
    fn the_top_mapq_is_a_class_of_its_own_whatever_the_aligner_s_top() {
        // minimap2 and BWA: top 60.
        assert_eq!(MapqClass::of(59, 60), MapqClass::Band(5));
        assert_eq!(MapqClass::of(60, 60), MapqClass::Top);
        assert_eq!(MapqClass::of(20, 60), MapqClass::Band(2));
        // novoalign: top 70, so 60 to 69 is a band.
        assert_eq!(MapqClass::of(60, 70), MapqClass::Band(6));
        assert_eq!(MapqClass::of(69, 70), MapqClass::Band(6));
        assert_eq!(MapqClass::of(70, 70), MapqClass::Top);
        // Bowtie2: top 42, so the band 40 to 49 stops at 41.
        assert_eq!(MapqClass::of(41, 42), MapqClass::Band(4));
        assert_eq!(MapqClass::Band(4).span(42), (40, 41));
        assert_eq!(MapqClass::Band(6).span(70), (60, 69));
        assert_eq!(MapqClass::Top.span(70), (70, 70));
        // Above the top measured on the first pass, and "not available".
        assert_eq!(MapqClass::of(65, 60), MapqClass::Top);
        assert_eq!(MapqClass::of(MAPQ_UNAVAILABLE, 60), MapqClass::Top);
    }

    #[test]
    fn a_read_s_class_joins_its_band_and_its_placement() {
        let shape = ReadGroupShape {
            top_mapq: 60,
            fragment_bound: 800,
            fragment_bound_measured: true,
            paired: true,
        };
        assert_eq!(
            ReadClass::of(33, same_contig(350), shape),
            ReadClass {
                mapq: MapqClass::Band(3),
                mate: MatePlacement::InPlace,
                fingerprint: false,
            }
        );
        assert_eq!(
            ReadClass::of(60, same_contig(5_000), shape),
            ReadClass {
                mapq: MapqClass::Top,
                mate: MatePlacement::Elsewhere,
                fingerprint: false,
            }
        );
    }

    #[test]
    fn the_shape_takes_the_highest_mapq_and_the_99_9th_percentile_of_proper_fragments() {
        let mut tally = MappingTally::default();
        // 1,000 proper pairs: 999 of 300 bases and one of 9,000. Each counted from its first read;
        // the second read of each pair adds nothing to the fragments.
        for i in 0..1_000u32 {
            let length = if i == 999 { 9_000 } else { 300 };
            tally.add_read(if i == 5 { 70 } else { 60 }, same_contig(length), true);
            tally.add_read(60, same_contig(length), false);
        }
        // "Not available" is not a placement statement.
        tally.add_read(MAPQ_UNAVAILABLE, same_contig(300), false);
        let shape = tally.shape();
        assert_eq!(shape.top_mapq, 70);
        // ⌈0.999 · 1,000⌉ = 999th length, which is 300: one chimeric pair does not set the bound.
        assert_eq!(shape.fragment_bound, 300);
        assert!(shape.fragment_bound_measured);
        assert!(shape.paired);
    }

    #[test]
    fn too_few_proper_pairs_give_the_default_bound() {
        let mut tally = MappingTally::default();
        for _ in 0..999 {
            tally.add_read(60, same_contig(300), true);
        }
        let shape = tally.shape();
        assert_eq!(shape.fragment_bound, DEFAULT_FRAGMENT_BOUND);
        assert!(!shape.fragment_bound_measured);
    }

    #[test]
    fn a_single_end_read_group_is_unpaired_with_the_default_bound() {
        let mut tally = MappingTally::default();
        for _ in 0..50 {
            tally.add_read(37, MateGeometry::Unpaired, false);
        }
        let shape = tally.shape();
        assert!(!shape.paired);
        assert_eq!(shape.top_mapq, 37);
        assert_eq!(shape.fragment_bound, DEFAULT_FRAGMENT_BOUND);
    }

    #[test]
    fn every_class_has_one_code_and_the_code_gives_the_class_back() {
        let mut seen = std::collections::HashSet::new();
        for fingerprint in [false, true] {
            for part in 0..=26u8 {
                for mate in [
                    MatePlacement::InPlace,
                    MatePlacement::Elsewhere,
                    MatePlacement::Unpaired,
                ] {
                    let mapq = if part == 26 {
                        MapqClass::Top
                    } else {
                        MapqClass::Band(part)
                    };
                    let class = ReadClass {
                        mapq,
                        mate,
                        fingerprint,
                    };
                    let code = ReadClassCode::of(class);
                    assert!(usize::from(code.0) < ReadClassCode::COUNT);
                    // The unfingerprinted codes are those every psp written before held.
                    assert_eq!(
                        usize::from(code.0) < ReadClassCode::UNFINGERPRINTED,
                        !fingerprint
                    );
                    assert_eq!(code.is_fingerprinted(), fingerprint);
                    assert!(seen.insert(code));
                    assert_eq!(code.class(), Some(class));
                    if !fingerprint {
                        assert_eq!(
                            code.with_fingerprint().class(),
                            Some(ReadClass {
                                fingerprint: true,
                                ..class
                            })
                        );
                    }
                }
            }
        }
        assert_eq!(seen.len(), ReadClassCode::COUNT);
        assert_eq!(ReadClassCode(162).class(), None);
        assert_eq!(
            ReadClassCode::of_read(60, MateGeometry::Unpaired, ReadGroupShape::FALLBACK),
            ReadClassCode::of(ReadClass {
                mapq: MapqClass::Top,
                mate: MatePlacement::Unpaired,
                fingerprint: false,
            })
        );
        assert_eq!(
            ReadClassCode::TOP_IN_PLACE.class(),
            Some(ReadClass {
                mapq: MapqClass::Top,
                mate: MatePlacement::InPlace,
                fingerprint: false,
            })
        );
        // MAPQ 254 below a top of 255 would be band 25, the last before the top's part.
        assert_eq!(MapqClass::of(254, 255), MapqClass::Band(25));
    }

    /// A well-placed read's `ln(1 − m)`, `−2^−20`: a whole number of steps, so a sum of them
    /// rounds the same whether it is rounded once or read by read.
    const WELL_PLACED: f64 = -1.0 / 1_048_576.0;

    /// Three reads of two classes, one of them likely misplaced, added one at a time.
    fn a_split_of_three_reads() -> ReadClassSplit {
        let low = ReadClassCode(3);
        ReadClassSplit::none()
            .plus_read(ReadClassCode::TOP_IN_PLACE, 60, WELL_PLACED)
            .plus_read(low, 12, -2.0)
            .plus_read(ReadClassCode::TOP_IN_PLACE, 60, WELL_PLACED)
    }

    #[test]
    fn a_split_keeps_its_classes_in_code_order_and_its_totals_are_the_reads() {
        let split = a_split_of_three_reads();
        let classes: Vec<(u8, u32, u32)> = split
            .iter()
            .map(|entry| (entry.class.0, entry.reads, entry.mapq_sum))
            .collect();
        assert_eq!(classes, vec![(3, 1, 12), (78, 2, 120)]);
        assert_eq!((split.reads(), split.mapq_sum()), (3, 132));
        assert_eq!(split.misplacement().likely_misplaced_reads, 1);

        // Adding merges a class both sides hold and inserts one only the other side holds.
        let mut sum = split.clone();
        sum += &ReadClassSplit::of_class(ReadClassCode(0), 4, 0, MisplacementSums::NONE);
        sum += &split;
        let classes: Vec<(u8, u32)> = sum
            .iter()
            .map(|entry| (entry.class.0, entry.reads))
            .collect();
        assert_eq!(classes, vec![(0, 4), (3, 2), (78, 4)]);
        assert_eq!(
            sum,
            [&split, &split].into_iter().sum::<ReadClassSplit>()
                + &ReadClassSplit::of_class(ReadClassCode(0), 4, 0, MisplacementSums::NONE)
        );
        // An empty split adds nothing, and a class of no reads is not kept.
        assert_eq!(split.clone() + &ReadClassSplit::none(), split);
        assert!(
            ReadClassSplit::of_class(ReadClassCode(0), 0, 0, MisplacementSums::NONE).is_empty()
        );
    }

    #[test]
    fn a_split_thinned_to_a_cap_still_sums_to_the_reads_kept() {
        let split = ReadClassSplit::from_entries([
            ClassReads {
                class: ReadClassCode(0),
                reads: 5,
                mapq_sum: 10,
                misplacement: MisplacementSums::NONE,
            },
            ClassReads {
                class: ReadClassCode(9),
                reads: 5,
                mapq_sum: 150,
                misplacement: MisplacementSums::NONE,
            },
            ClassReads {
                class: ReadClassCode(78),
                reads: 5,
                mapq_sum: 300,
                misplacement: MisplacementSums::NONE,
            },
        ]);
        for kept in 0..=15 {
            let thinned = split.scaled_to(kept);
            assert_eq!(thinned.reads(), kept, "kept {kept}");
            for entry in thinned.iter() {
                assert!(entry.reads > 0, "a class with no reads is dropped");
            }
        }
        // Seven of fifteen: two and a third each, so each keeps two and the remaining one goes to
        // the lowest code; each class's MAPQ sum keeps its own mean.
        let seven: Vec<(u8, u32, u32)> = split
            .scaled_to(7)
            .iter()
            .map(|entry| (entry.class.0, entry.reads, entry.mapq_sum))
            .collect();
        assert_eq!(seven, vec![(0, 3, 6), (9, 2, 60), (78, 2, 120)]);
        assert_eq!(
            split.scaled_to(20),
            split,
            "a cap above the reads keeps them all"
        );
    }

    #[test]
    fn a_tally_rounds_to_the_split_of_the_same_reads() {
        let mut tally = ReadClassTally::default();
        tally.add(ReadClassCode::TOP_IN_PLACE, 2, 120, &{
            let mut two = MisplacementTally::of_read(WELL_PLACED);
            two.add(&MisplacementTally::of_read(WELL_PLACED));
            two
        });
        tally.add(ReadClassCode(3), 1, 12, &MisplacementTally::of_read(-2.0));
        assert_eq!(tally.rounded(), a_split_of_three_reads());
    }

    #[test]
    fn the_flag_constant_for_a_proper_pair_is_sam_s() {
        assert_eq!(FLAG_PROPER_PAIR, 0x2);
    }
}
