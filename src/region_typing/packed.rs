//! **The run's two genome-long lists, held compactly**: its [segments](SegmentList), and the
//! [spans](SpanList) beside each repeat that are walked for the census alone.
//!
//! Every command holds them for as long as it runs. A human genome has 4.4 million segments, and
//! as [`TypedRegion`]s, each of 80 bytes and every repeat with its contig's name in an allocation
//! of its own, they took 390 MB; here they take 32 bytes each. The lists hand back the types the
//! rest of the program works with, built as they are asked for.

use std::sync::Arc;

use super::segment_criteria::SsrSegment;
use super::{BundleMember, RegionKind, TypedRegion};
use crate::types::{ContigId, GenomeRegion, Motif, Position};

/// A region with its positions in 32 bits, which is what the walk holds its own in: no contig
/// longer than 4 Gb can be walked.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PackedRegion {
    contig: u32,
    start: u32,
    end: u32,
}

/// # Panics
///
/// Past position 2³², where the walk stops too.
fn packed_position(position: u64) -> u32 {
    u32::try_from(position).expect("positions fit the walk's 32 bits")
}

impl PackedRegion {
    fn of(region: GenomeRegion) -> Self {
        Self {
            contig: region.contig.get(),
            start: packed_position(region.start.get()),
            end: packed_position(region.end.get()),
        }
    }

    fn region(self) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(self.contig),
            start: Position(u64::from(self.start)),
            end: Position(u64::from(self.end)),
        }
    }
}

/// A [`RegionKind`], with what is long about it held elsewhere in the list.
#[derive(Debug, Clone, Copy, PartialEq)]
enum PackedKind {
    SsrSegment {
        start: u32,
        end: u32,
        motif: Motif,
        purity_fraction: f32,
    },
    /// Its members' index in [`SegmentList::bundles`].
    SsrBundle(u32),
    Generic,
    Satellite,
}

/// Segments in the order they were pushed.
#[derive(Default)]
pub struct SegmentList {
    entries: Vec<(PackedRegion, PackedKind)>,
    bundles: Vec<Box<[BundleMember]>>,
    /// The name of each contig that holds an STR segment, by contig id; the others' are empty.
    contig_names: Vec<Arc<str>>,
}

impl SegmentList {
    /// Add `segment` after the others.
    pub fn push(&mut self, segment: TypedRegion) {
        let TypedRegion { region, kind } = segment;
        let kind = match kind {
            RegionKind::SsrSegment(segment) => {
                let contig = region.contig.get() as usize;
                if self.contig_names.len() <= contig {
                    self.contig_names.resize_with(contig + 1, || Arc::from(""));
                }
                if *self.contig_names[contig] != *segment.chrom() {
                    self.contig_names[contig] = segment.shared_chrom();
                }
                PackedKind::SsrSegment {
                    start: packed_position(segment.start()),
                    end: packed_position(segment.end()),
                    motif: segment.motif(),
                    purity_fraction: segment.purity_fraction(),
                }
            }
            RegionKind::SsrBundle { members } => {
                self.bundles.push(members);
                PackedKind::SsrBundle(
                    u32::try_from(self.bundles.len() - 1).expect("fewer than 2³² bundles"),
                )
            }
            RegionKind::Generic => PackedKind::Generic,
            RegionKind::Satellite => PackedKind::Satellite,
        };
        self.entries.push((PackedRegion::of(region), kind));
    }

    /// How many segments there are.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The segment at `index`, or `None` past the last.
    #[must_use]
    pub fn get(&self, index: usize) -> Option<TypedRegion> {
        let &(region, kind) = self.entries.get(index)?;
        let kind = match kind {
            PackedKind::SsrSegment {
                start,
                end,
                motif,
                purity_fraction,
            } => RegionKind::SsrSegment(
                SsrSegment::new(
                    Arc::clone(&self.contig_names[region.contig as usize]),
                    u64::from(start),
                    u64::from(end),
                    motif,
                    purity_fraction,
                )
                .expect("the values of a valid segment"),
            ),
            PackedKind::SsrBundle(index) => RegionKind::SsrBundle {
                members: self.bundles[index as usize].clone(),
            },
            PackedKind::Generic => RegionKind::Generic,
            PackedKind::Satellite => RegionKind::Satellite,
        };
        Some(TypedRegion {
            region: region.region(),
            kind,
        })
    }

    /// Every segment, in order.
    pub fn iter(&self) -> impl Iterator<Item = TypedRegion> + '_ {
        (0..self.len()).filter_map(|index| self.get(index))
    }

    /// The regions of ordinary sequence, in order.
    pub fn generic_regions(&self) -> impl Iterator<Item = GenomeRegion> + '_ {
        self.entries
            .iter()
            .filter(|(_, kind)| *kind == PackedKind::Generic)
            .map(|(region, _)| region.region())
    }

    /// Whether any segment is an STR segment or bundle.
    #[must_use]
    pub fn has_str_ground(&self) -> bool {
        self.entries.iter().any(|(_, kind)| kind.is_str_ground())
    }

    /// The regions of the STR segments and bundles that overlap `region`, in order. The list's
    /// segments must be in genome order and not overlap one another.
    pub fn str_ground_overlapping(
        &self,
        region: GenomeRegion,
    ) -> impl Iterator<Item = GenomeRegion> + '_ {
        let from = self.entries.partition_point(|(segment, _)| {
            (segment.contig, u64::from(segment.end)) < (region.contig.get(), region.start.get())
        });
        self.entries[from..]
            .iter()
            .take_while(move |(segment, _)| {
                segment.contig == region.contig.get()
                    && u64::from(segment.start) <= region.end.get()
            })
            .filter(|(_, kind)| kind.is_str_ground())
            .map(|(segment, _)| segment.region())
    }

    fn give_back_spare_memory(&mut self) {
        self.entries.shrink_to_fit();
        self.bundles.shrink_to_fit();
    }
}

impl PackedKind {
    fn is_str_ground(&self) -> bool {
        matches!(self, Self::SsrSegment { .. } | Self::SsrBundle(_))
    }
}

impl FromIterator<TypedRegion> for SegmentList {
    fn from_iter<I: IntoIterator<Item = TypedRegion>>(segments: I) -> Self {
        let mut list = Self::default();
        for segment in segments {
            list.push(segment);
        }
        list.give_back_spare_memory();
        list
    }
}

/// Spans of the genome, 12 bytes each, in the order they were pushed.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SpanList(Vec<PackedRegion>);

impl SpanList {
    /// Add `span` after the others.
    pub fn push(&mut self, span: GenomeRegion) {
        self.0.push(PackedRegion::of(span));
    }

    /// Free what the list holds beyond its spans.
    pub fn give_back_spare_memory(&mut self) {
        self.0.shrink_to_fit();
    }

    /// Sort the spans by contig and start.
    pub fn sort(&mut self) {
        self.0.sort_by_key(|span| (span.contig, span.start));
    }

    /// The span at `index`, or `None` past the last.
    #[must_use]
    pub fn get(&self, index: usize) -> Option<GenomeRegion> {
        self.0.get(index).map(|span| span.region())
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Every span, in order.
    pub fn iter(&self) -> impl Iterator<Item = GenomeRegion> + '_ {
        self.iter_from(0)
    }

    /// Every span from the one at `index` on.
    pub fn iter_from(&self, index: usize) -> impl Iterator<Item = GenomeRegion> + '_ {
        self.0[index..].iter().map(|span| span.region())
    }
}

impl FromIterator<GenomeRegion> for SpanList {
    fn from_iter<I: IntoIterator<Item = GenomeRegion>>(spans: I) -> Self {
        let mut list: Vec<PackedRegion> = spans.into_iter().map(PackedRegion::of).collect();
        list.shrink_to_fit();
        Self(list)
    }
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

    /// Every kind of segment comes back as it was pushed, on contigs with names and without.
    #[test]
    fn segments_come_back_as_they_were_pushed() {
        let str_segment = |chrom: &str, start, end, motif: &[u8], purity| {
            RegionKind::SsrSegment(
                SsrSegment::new(chrom.into(), start, end, Motif::new(motif).unwrap(), purity)
                    .unwrap(),
            )
        };
        let segments = vec![
            TypedRegion {
                region: region(0, 1, 90),
                kind: RegionKind::Generic,
            },
            TypedRegion {
                region: region(2, 91, 140),
                kind: str_segment("chr3", 101, 120, b"AC", 0.95),
            },
            TypedRegion {
                region: region(2, 141, 200),
                kind: RegionKind::SsrBundle {
                    members: vec![
                        BundleMember::new(141, 160, Motif::new(b"A").unwrap()),
                        BundleMember::new(165, 200, Motif::new(b"ACGTAC").unwrap()),
                    ]
                    .into(),
                },
            },
            TypedRegion {
                region: region(2, 201, 900),
                kind: RegionKind::Satellite,
            },
            TypedRegion {
                region: region(5, 7, u64::from(u32::MAX)),
                kind: str_segment("chr6", 8, 9, b"ACGTAG", 1.0),
            },
        ];
        let list: SegmentList = segments.iter().cloned().collect();
        assert_eq!(list.iter().collect::<Vec<_>>(), segments);
        assert_eq!(list.len(), 5);
        assert_eq!(list.get(5), None);
        assert_eq!(
            list.generic_regions().collect::<Vec<_>>(),
            [region(0, 1, 90)]
        );
        assert_eq!(
            list.str_ground_overlapping(region(2, 140, 950))
                .collect::<Vec<_>>(),
            [region(2, 91, 140), region(2, 141, 200)]
        );
        assert_eq!(list.str_ground_overlapping(region(2, 201, 950)).count(), 0);
        // One that starts at the region's last base overlaps it.
        assert_eq!(list.str_ground_overlapping(region(2, 1, 90)).count(), 0);
        assert_eq!(list.str_ground_overlapping(region(2, 1, 91)).count(), 1);
    }

    #[test]
    fn an_entry_of_either_list_is_small() {
        assert_eq!(size_of::<(PackedRegion, PackedKind)>(), 32);
        assert_eq!(size_of::<PackedRegion>(), 12);
    }
}
