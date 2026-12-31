//! **Leaving stretches of a sample's genome out of its census**: the kept positions and repeat
//! tracts a sample's duplicated segments cover, read as if no walk had been there
//! (`doc/devel/ng/impl_plan/duplicated_and_inbred_segments.md` §7.3).

use std::collections::BTreeMap;
use std::ops::Range;

use super::{DepthCode, GenericEvidence, OffsetCounts, Section, SsrEvidence, Stratum};
use crate::parameter_estimation::joint::loci::CensusLoci;
use crate::types::{ContigId, GenomePosition, GenomeRegion, Position};

/// **Where each of a census's entries is on the genome.** The entries carry only their index.
#[derive(Debug)]
pub struct KeptLociPlaces<'a> {
    generic: &'a [GenomePosition],
    /// Each stratum's tracts, in the genome order they are numbered in.
    tracts: BTreeMap<Stratum, Vec<GenomeRegion>>,
}

impl<'a> KeptLociPlaces<'a> {
    #[must_use]
    pub fn of(loci: &'a CensusLoci, contig_of: &dyn Fn(&str) -> Option<ContigId>) -> Self {
        let mut tracts: BTreeMap<Stratum, Vec<GenomeRegion>> = BTreeMap::new();
        for ((period, reference_repeats), segments) in loci.ssr().iter_sorted() {
            let stratum = Stratum {
                period,
                reference_repeats,
            };
            let places = segments.iter().filter_map(|segment| {
                contig_of(segment.chrom()).map(|contig| GenomeRegion {
                    contig,
                    start: Position(segment.start()),
                    end: Position(segment.end()),
                })
            });
            tracts.entry(stratum).or_default().extend(places);
        }
        for places in tracts.values_mut() {
            places.sort_unstable_by_key(|it| (it.contig.get(), it.start.get(), it.end.get()));
        }
        Self {
            generic: loci.generic(),
            tracts,
        }
    }

    /// The kept positions inside `regions`, and the kept tracts that touch one. The regions are in
    /// genome order and apart from one another.
    #[must_use]
    pub fn within(&self, regions: impl IntoIterator<Item = GenomeRegion>) -> LeftOutLoci {
        let mut left_out = LeftOutLoci::default();
        for region in regions {
            let at = |position| GenomePosition {
                contig: region.contig,
                position,
            };
            let from = self
                .generic
                .partition_point(|kept| *kept < at(region.start));
            let to = self.generic.partition_point(|kept| *kept <= at(region.end));
            if from < to {
                left_out.generic.push(from as u32..to as u32);
            }
            for (stratum, places) in &self.tracts {
                let from = places
                    .partition_point(|it| (it.contig, it.end) < (region.contig, region.start));
                let touching = places[from..]
                    .iter()
                    .take_while(|it| (it.contig, it.start) <= (region.contig, region.end));
                for (tract, place) in (from as u32..).zip(touching) {
                    let tracts = left_out.tracts.entry(*stratum).or_default();
                    // A tract across two regions is listed once.
                    if tracts.last().is_none_or(|last| last.index < tract) {
                        tracts.push(LeftOutTract {
                            index: tract,
                            length: place.end.get() + 1 - place.start.get(),
                        });
                    }
                }
            }
        }
        left_out
    }
}

/// One sample's kept loci to leave out, by their index in the census.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LeftOutLoci {
    /// Runs of ordinary positions, ascending.
    generic: Vec<Range<u32>>,
    /// Each stratum's tracts, ascending.
    tracts: BTreeMap<Stratum, Vec<LeftOutTract>>,
}

/// A tract left out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct LeftOutTract {
    /// Within its stratum.
    index: u32,
    /// The reference's length of it, in bases.
    length: u64,
}

impl LeftOutLoci {
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.generic.is_empty() && self.tracts.is_empty()
    }

    /// How many ordinary positions and how many repeat tracts.
    #[must_use]
    pub fn counts(&self) -> (u64, u64) {
        (
            self.generic.iter().map(|run| run.len() as u64).sum(),
            self.tracts.values().map(|it| it.len() as u64).sum(),
        )
    }

    /// Take these loci out of one of the sample's sections, `stratum` for a repeat-tract one.
    ///
    /// **A sample of sites kept for the misplacement fit is left as it is**: its entries do not
    /// say where they are.
    pub(super) fn take_out_of(&self, stratum: Option<Stratum>, section: &mut Section) {
        match section {
            Section::Generic(records) => self.take_positions_out_of(records),
            Section::Ssr(records) => {
                if let Some(tracts) = stratum.and_then(|it| self.tracts.get(&it)) {
                    take_tracts_out_of(tracts, records);
                }
            }
            Section::MisplacementSites(_) => {}
        }
    }

    fn take_positions_out_of(&self, records: &mut GenericEvidence) {
        for position in self.generic.iter().flat_map(Range::clone) {
            records.depth.set(position as usize, DepthCode::NeverWalked);
        }
        records.non_reference.retain(|entry| {
            let next = self.generic.partition_point(|run| run.end <= entry.index);
            self.generic
                .get(next)
                .is_none_or(|run| entry.index < run.start)
        });
    }
}

/// **The reads that crossed none of a tract stay counted**: a stratum holds only their total.
fn take_tracts_out_of(tracts: &[LeftOutTract], records: &mut SsrEvidence) {
    for tract in tracts {
        let index = tract.index as usize;
        // The bases compared are those of the reads whose tract has the reference's length.
        records.bases_compared -= u64::from(records.offsets[index].at(0)) * tract.length;
        records.offsets[index] = OffsetCounts::default();
        records.walked.clear(index);
    }
    let kept = |locus: u32| tracts.binary_search_by_key(&locus, |it| it.index).is_err();
    records.guard.retain(|entry| kept(entry.locus));
    records.differences.retain(|entry| kept(entry.locus));
}

#[cfg(test)]
mod tests {
    use super::super::*;
    use super::*;
    use crate::types::ReadGroupId;

    const STRATUM: Stratum = Stratum {
        period: 2,
        reference_repeats: 6,
    };

    fn at(contig: u32, position: u64) -> GenomePosition {
        GenomePosition {
            contig: ContigId(contig),
            position: Position(position),
        }
    }

    fn region(contig: u32, start: u64, end: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(contig),
            start: Position(start),
            end: Position(end),
        }
    }

    /// Positions 10, 20, 30, 40 of one contig and 10 of the next; tracts of 12 bases at 100, 200
    /// and 300.
    fn places(generic: &[GenomePosition]) -> KeptLociPlaces<'_> {
        KeptLociPlaces {
            generic,
            tracts: BTreeMap::from([(
                STRATUM,
                vec![
                    region(0, 100, 111),
                    region(0, 200, 211),
                    region(0, 300, 311),
                ],
            )]),
        }
    }

    const POSITIONS: [(u32, u64); 5] = [(0, 10), (0, 20), (0, 30), (0, 40), (1, 10)];

    fn positions() -> Vec<GenomePosition> {
        POSITIONS.map(|(contig, it)| at(contig, it)).to_vec()
    }

    #[test]
    fn the_loci_within_a_region_include_its_ends_and_the_tracts_it_touches() {
        let generic = positions();
        let places = places(&generic);
        let found = |regions: Vec<GenomeRegion>| places.within(regions);

        assert!(found(vec![region(0, 41, 99), region(0, 112, 199)]).is_empty());
        assert!(
            found(vec![region(1, 100, 400)]).is_empty(),
            "another contig"
        );

        let both = found(vec![region(0, 20, 30), region(0, 111, 200)]);
        assert_eq!(both.counts(), (2, 2));
        assert_eq!(both.generic, vec![1..3]);
        let tracts: Vec<u32> = both.tracts[&STRATUM].iter().map(|it| it.index).collect();
        assert_eq!(tracts, vec![0, 1]);

        // One tract under two regions is taken out once.
        assert_eq!(
            found(vec![region(0, 98, 101), region(0, 105, 107)]).counts(),
            (0, 1)
        );
    }

    fn sections() -> BTreeMap<SectionKey, Section> {
        let mut depth = PackedDepthCodes::never_walked(5);
        for index in 0..5 {
            depth.set(index, DepthCode::from_bits(3));
        }
        let non_reference = (0..5)
            .map(|index| AlleleObservation {
                index,
                allele: ObservedAllele::C,
                reads: 1,
            })
            .collect();
        let mut offsets = vec![OffsetCounts::default(); 3];
        let mut walked = WalkedBits::none_of(3);
        for (index, counts) in offsets.iter_mut().enumerate() {
            counts.add(0, 4 + index as u16);
            counts.add(1, 2);
            walked.set(index);
        }
        let guard = (0..3)
            .map(|locus| GuardObservation {
                locus,
                length_difference: 1,
                reads: 1,
            })
            .collect();
        let differences = (0..3)
            .map(|locus| TractDifference {
                locus,
                read: 0,
                offset: 3,
                base: ObservedAllele::G,
            })
            .collect();
        // Every read of the reference's length was compared over its 12 bases.
        let compared = 12 * (4 + 5 + 6);
        BTreeMap::from([
            (
                SectionKey::Generic(ReadGroupId(0)),
                Section::Generic(GenericEvidence::from_parts(depth, non_reference)),
            ),
            (
                SectionKey::Ssr(ReadGroupId(0), STRATUM),
                Section::Ssr(SsrEvidence::from_parts(
                    offsets,
                    7,
                    walked,
                    compared,
                    guard,
                    differences,
                )),
            ),
        ])
    }

    /// **What is left out reads as never walked, everything the sample said there goes with it,
    /// and the loci around it keep theirs.**
    #[test]
    fn a_locus_left_out_reads_as_never_walked() {
        let generic = positions();
        let left_out = places(&generic).within([region(0, 15, 35), region(0, 205, 205)]);
        let mut sections = sections();
        for (key, section) in &mut sections {
            left_out.take_out_of(key.stratum(), section);
        }

        let Section::Generic(positions) = &sections[&SectionKey::Generic(ReadGroupId(0))] else {
            panic!("an ordinary-position section");
        };
        let walked: Vec<bool> = positions
            .depth()
            .iter()
            .map(|code| code != DepthCode::NeverWalked)
            .collect();
        assert_eq!(walked, [true, false, false, true, true]);
        let seen: Vec<u32> = positions
            .non_reference()
            .iter()
            .map(|it| it.index)
            .collect();
        assert_eq!(seen, [0, 3, 4]);

        let Section::Ssr(tracts) = &sections[&SectionKey::Ssr(ReadGroupId(0), STRATUM)] else {
            panic!("a repeat-tract section");
        };
        assert_eq!(tracts.state(1), SsrLocusState::NeverWalked);
        assert_eq!(tracts.offsets(1).total(), 0);
        assert_eq!(
            (tracts.offsets(0).total(), tracts.offsets(2).total()),
            (6, 8)
        );
        assert_eq!(tracts.state(2), SsrLocusState::Crossed);
        assert_eq!(tracts.bases_compared(), 12 * (4 + 6));
        let loci = |it: &[TractDifference]| it.iter().map(|it| it.locus).collect::<Vec<_>>();
        assert_eq!(loci(tracts.differences()), [0, 2]);
        assert_eq!(tracts.guard().len(), 2);
        assert_eq!(tracts.covering_not_crossing(), 7);
    }

    /// **Each sample of a cohort is answered for without its own loci, and only those**, whether its
    /// census is in memory or in a file.
    #[test]
    fn each_sample_of_a_cohort_is_left_out_at_its_own_loci() {
        use crate::parameter_estimation::joint::census_file::{
            open_census, tests_support::terms, write_census,
        };
        let directory = tempfile::tempdir().expect("a directory");
        let sample = |name: &str| {
            SampleCensusEvidence::resident(
                name.to_owned(),
                terms(),
                NamedReadGroup::drawn_for(name, [ReadGroupId(0)]),
                BTreeMap::new(),
                sections(),
            )
        };
        let in_a_file = |name: &str| {
            let path = directory.path().join(name);
            let mut bytes = Vec::new();
            write_census(&sample(name), &mut bytes).expect("written");
            std::fs::write(&path, bytes).expect("written");
            open_census(&path).expect("a census")
        };
        let generic = positions();
        let places = places(&generic);
        for samples in [[sample("a"), sample("b")], [in_a_file("a"), in_a_file("b")]] {
            let mut cohort = CohortCensusEvidence::new(samples.into()).expect("one cohort");
            cohort.leave_out(vec![
                places.within([region(0, 15, 35)]),
                places.within([region(0, 205, 205)]),
            ]);
            let positions_walked = cohort
                .with_generic(&[ReadGroupId(0), ReadGroupId(1)], |lent| {
                    lent.iter()
                        .map(|sample| {
                            let depth = sample[0].1.depth();
                            depth
                                .iter()
                                .filter(|&code| code != DepthCode::NeverWalked)
                                .count()
                        })
                        .collect::<Vec<_>>()
                })
                .expect("the sections read");
            assert_eq!(positions_walked, [3, 5]);
            let tracts_walked = cohort
                .with_strata(&[STRATUM], |lent| {
                    lent.iter()
                        .map(|sample| {
                            (0..3)
                                .filter(|&tract| sample[0].2.state(tract) == SsrLocusState::Crossed)
                                .count()
                        })
                        .collect::<Vec<_>>()
                })
                .expect("the sections read");
            assert_eq!(tracts_walked, [3, 2]);
        }
    }
}
