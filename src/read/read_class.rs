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

use crate::bam::alignment_input::{FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_PROPER_PAIR};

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

/// **A read's class**: its MAPQ class and its mate placement (`read_stray.md` §2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ReadClass {
    pub mapq: MapqClass,
    pub mate: MatePlacement,
}

impl ReadClass {
    /// The class of a read at `mapq` with `mate` in a read group of `shape`.
    #[must_use]
    pub fn of(mapq: u8, mate: MateGeometry, shape: ReadGroupShape) -> Self {
        ReadClass {
            mapq: MapqClass::of(mapq, shape.top_mapq),
            mate: mate.placement(shape.fragment_bound),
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
        let fragments = self.fragments();
        let measured = fragments >= MIN_FRAGMENTS_FOR_BOUND;
        let fragment_bound = if measured {
            quantile_of(&self.fragment_lengths, fragments, FRAGMENT_BOUND_QUANTILE)
        } else {
            DEFAULT_FRAGMENT_BOUND
        };
        ReadGroupShape {
            top_mapq: self.top_mapq.unwrap_or(0),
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
                mate: MatePlacement::InPlace
            }
        );
        assert_eq!(
            ReadClass::of(60, same_contig(5_000), shape),
            ReadClass {
                mapq: MapqClass::Top,
                mate: MatePlacement::Elsewhere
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
    fn the_flag_constant_for_a_proper_pair_is_sam_s() {
        assert_eq!(FLAG_PROPER_PAIR, 0x2);
    }
}
