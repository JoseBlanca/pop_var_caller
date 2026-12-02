//! The ground a run analyses: its segments, and the record of what they were computed from.
//!
//! A **segment** is one stretch of the reference the typed-region generator has classified —
//! a repeat tract, or a stretch of ordinary sequence between tracts. Every sample of a run
//! walks the same segments in the same order, because they are a function of the reference,
//! the repeat catalog, the criteria the run asked with and the regions it was asked to
//! analyse, and of no sample's reads (`doc/devel/ng/spec/run_streaming.md` §4.2).
//!
//! That is why they are computed once and shared: k samples over one segmentation, never k
//! segmentations that happen to agree.

use crate::region_typing::{
    GenomeRegions, RegionKind, TypedRegion, hand_satellites_to_the_generic_path,
};
#[cfg(test)]
use crate::repeat_catalog::RepeatCatalogError;
#[cfg(test)]
use crate::repeat_catalog::RepeatCatalogHeader;
#[cfg(test)]
use crate::repeat_catalog::StrRepeatCriteria;
#[cfg(test)]
use crate::run::RunError;
use crate::types::{GenomeRegion, Position};
#[cfg(test)]
use std::path::PathBuf;

/// Re-exported from its own module so `run`'s call sites keep their import path.
/// [`SegmentationInputs`] moved to a top-level home when the psp header started carrying it
/// ([`crate::psp`]) — an interchange type both stages hold belongs to neither
/// (`doc/devel/ng/impl_plan/run_driver_psp_mode.md`, Checkpoint A).
pub use crate::segmentation_inputs::{
    RepeatGround, RepeatGroundSetting, RepeatSorting, SegmentationInputs,
};

/// The run's segments, in genome order, beside the values they were computed from.
///
/// **Held whole rather than streamed**, because every sample needs the same list and the
/// samples do not advance through it together — the merge draws each one forward at its own
/// pace, so a stream would mean re-reading the catalog once per sample
/// (`doc/devel/ng/arch/run_streaming.md` §1, §2).
///
/// **What that costs is unmeasured, and it is the one term of a run that grows with the
/// genome rather than with the cohort.** A `TypedRegion` is a span, a kind, and — at a repeat
/// tract — an owned motif and contig name. How many segments a genome has at the criteria a
/// run asks with has never been counted; spec §11's question 1 is that measurement. Beside 63
/// open alignment files it is small; at one sample it may not be.
///
/// **Neither `Clone` nor a deriving `Debug`.** A clone would deep-copy the whole list for a
/// second holder that the design says should not exist, and a derived `Debug` would print
/// every segment.
pub struct Segmentation {
    inputs: SegmentationInputs,
    segments: Vec<TypedRegion>,
    /// The analysed regions as the merge takes them — a slice, where
    /// [`SegmentationInputs::analysed_regions`] is the set the compatibility checks compare.
    ///
    /// **Both spellings of one fact, built together here** so they cannot come apart: the walk
    /// advances over the segments and the merge over these, and a run whose two halves
    /// disagreed about the ground would call positions no sample walked.
    analysed_regions: Vec<GenomeRegion>,
    /// The satellite spans handed to the generic path, clipped to the analysed regions: empty
    /// but under [`RepeatGround::CallSatellites`].
    satellites_on_the_generic_path: Vec<GenomeRegion>,
}

impl Segmentation {
    #[cfg(test)]
    /// Consume the typed-region generator's stream once, and record what produced it, under the
    /// default setting for repeat ground ([`RepeatGround::StrPaths`]).
    ///
    /// **What the recording does and does not promise.** `analysed` is both recorded and used
    /// here, so the regions this reports and the regions the merge walks are the same value.
    /// `catalog` and `repeat_tract_criteria` are recorded as given: the caller read the
    /// segment stream, and only the caller can guarantee it asked the catalog with the
    /// criteria it passes here. Handing in one set and reading the stream with another would
    /// make every later compatibility check compare the wrong thing (spec §6.2), so the two
    /// belong in one call site.
    ///
    /// `catalog_path` is carried only so a failure can name the file. Four of the catalog's
    /// own failures name no path — a digest mismatch, over-permissive criteria, differing scan
    /// weights, a differing tool version — and a person with several catalogs on disk needs to
    /// know which one spoke.
    pub fn build(
        segments: impl Iterator<Item = Result<TypedRegion, RepeatCatalogError>>,
        analysed: GenomeRegions,
        catalog: RepeatCatalogHeader,
        repeat_tract_criteria: StrRepeatCriteria,
        catalog_path: PathBuf,
    ) -> Result<Self, RunError> {
        let segments =
            segments
                .collect::<Result<Vec<_>, _>>()
                .map_err(|source| RunError::Catalog {
                    path: catalog_path,
                    source,
                })?;
        Ok(Self::of_segments(
            segments,
            analysed,
            RepeatGround::StrPaths(RepeatSorting {
                catalog,
                repeat_tract_criteria,
            }),
        ))
    }

    /// The segmentation of `segments` over `analysed`, recorded as sorted under
    /// `repeat_ground`, **with the setting applied**: under
    /// [`RepeatGround::CallSatellites`] every satellite is handed to the generic path here
    /// ([`hand_satellites_to_the_generic_path`]), so a segmentation recorded under that setting
    /// cannot hold one.
    ///
    /// The same promise as `build` otherwise: the caller cut `segments` with the
    /// catalog and criteria `repeat_ground` records, and only the caller can guarantee it.
    #[must_use]
    pub fn of_segments(
        segments: Vec<TypedRegion>,
        analysed: GenomeRegions,
        repeat_ground: RepeatGround,
    ) -> Self {
        let analysed_regions: Vec<GenomeRegion> = analysed.iter().collect();
        let (segments, satellites_on_the_generic_path) = match repeat_ground {
            RepeatGround::CallSatellites(_) => {
                hand_satellites_to_the_generic_path(segments, &analysed_regions)
            }
            RepeatGround::StrPaths(_) | RepeatGround::GenericPathOnly => (segments, Vec::new()),
        };
        let analysed_regions = grown_over_str_ground(analysed_regions, &segments);
        Self {
            inputs: SegmentationInputs {
                repeat_ground,
                analysed_regions: analysed,
            },
            segments,
            analysed_regions,
            satellites_on_the_generic_path,
        }
    }

    /// The satellite spans this segmentation handed to the generic path, clipped to the analysed
    /// regions and in genome order: empty but under `--call-satellites`.
    #[must_use]
    pub fn satellites_on_the_generic_path(&self) -> &[GenomeRegion] {
        &self.satellites_on_the_generic_path
    }

    /// How many bases of satellite this segmentation handed to the generic path: zero but under
    /// `--call-satellites`, which the run report states (`command_line.md` §4.4.1).
    #[must_use]
    pub fn satellite_bases_on_the_generic_path(&self) -> u64 {
        self.satellites_on_the_generic_path
            .iter()
            .map(|span| span.len())
            .sum()
    }

    /// What this segmentation was computed from — the operand of every compatibility check
    /// (spec §6.2).
    #[must_use]
    pub fn inputs(&self) -> &SegmentationInputs {
        &self.inputs
    }

    /// The segments, in genome order. A segment never crosses a contig and is never cut
    /// (spec §4.3), which is the generator's guarantee and not re-checked here.
    #[must_use]
    pub fn segments(&self) -> &[TypedRegion] {
        &self.segments
    }

    /// The regions the run was asked to analyse, as the merge takes them.
    ///
    /// The merge advances over the *analysed regions*, not over the segments: it cuts them
    /// into its own building regions and asks each sample for what falls inside
    /// (`merge_cohort_through_cache`).
    /// A sample's walk advances over the segments. Both come out of this one object, so the
    /// two cannot be built from different ground.
    #[must_use]
    pub fn analysed_regions(&self) -> &[GenomeRegion] {
        &self.analysed_regions
    }
}

/// **The analysed regions adjusted so that each STR region is called whole**: a region that
/// overlaps the repeat itself grows over the whole STR region, and one that overlaps only its
/// flank window gives up the part it covered. Regions that then touch are
/// merged; one left empty is dropped.
///
/// A cohort locus is built by the analysed region that holds its first base, and typing emits an
/// STR region whole across a requested edge. Since STR regions cover their flank window
/// (`region_typing::widen_str_ground`), a repeat a few bases inside a requested region starts its
/// locus outside it, and without this no run would call it: on GIAB HG002's tandem-repeat
/// regions, whose edges sit a few bases from the repeat, that was most of the repeats. The
/// decision reads only the STR region and the analysed region, so runs over pieces of one panel
/// split away from repeats agree on who calls each repeat without knowing of each other.
///
/// **Overlapping the repeat, not holding one of its bases.** GIAB HG002's benchmark regions both
/// start a few bases into a repeat (chr10:125,517,735, three bases into its `CCCCTC` tract) and
/// end a few bases into one (chr10:45,557,127, ten bases into a `T27`), so a rule on the
/// repeat's first base loses the first kind and one on its middle base the second: at 30×, 31
/// and 60 tracts. Two regions of one run that both overlap a repeat both grow over it and are
/// merged. **Two runs whose regions split one repeat would both call it**, where the rule on the
/// first base had each repeat called once; a panel split across a repeat is the case to avoid.
/// Growing adds no generic ground — the STR region is the whole of what is added.
fn grown_over_str_ground(
    analysed: Vec<GenomeRegion>,
    segments: &[TypedRegion],
) -> Vec<GenomeRegion> {
    // Each STR region with its repeat's own span: a segment's tract, or its bundle members'.
    let str_ground: Vec<(GenomeRegion, (u64, u64))> = segments
        .iter()
        .filter_map(|segment| {
            let (first, last) = match &segment.kind {
                RegionKind::SsrSegment(tract) => (tract.start(), tract.end()),
                RegionKind::SsrBundle { members } => (
                    members
                        .iter()
                        .map(|member| member.start())
                        .min()
                        .unwrap_or(segment.region.start.get()),
                    members
                        .iter()
                        .map(|member| member.end())
                        .max()
                        .unwrap_or(segment.region.end.get()),
                ),
                RegionKind::Generic | RegionKind::Satellite => return None,
            };
            Some((segment.region, (first, last)))
        })
        .collect();
    if str_ground.is_empty() {
        return analysed;
    }
    // Both lists are in genome order and STR regions never overlap one another, so the ones
    // overlapping a region start at the first whose end reaches it.
    let key = |region: &GenomeRegion| (region.contig.get(), region.end.get());
    let mut adjusted: Vec<GenomeRegion> = Vec::with_capacity(analysed.len());
    for mut region in analysed {
        let (contig, first, last) = (region.contig, region.start.get(), region.end.get());
        let from = str_ground.partition_point(|(ground, _)| key(ground) < (contig.get(), first));
        let mut empty = false;
        for (ground, (repeat_first, repeat_last)) in str_ground[from..]
            .iter()
            .take_while(|(ground, _)| ground.contig == contig && ground.start.get() <= last)
        {
            if *repeat_first <= last && first <= *repeat_last {
                region.start = region.start.min(ground.start);
                region.end = region.end.max(ground.end);
            } else if ground.start.get() <= region.start.get() {
                // The STR region runs over this region's start from before it.
                match ground.end.get().checked_add(1) {
                    Some(after) if after <= region.end.get() => region.start = Position(after),
                    _ => empty = true,
                }
            } else {
                // It starts inside this region and its repeat lies past the region's end.
                region.end = Position(ground.start.get() - 1);
            }
        }
        if !empty && region.start <= region.end {
            adjusted.push(region);
        }
    }
    let mut merged: Vec<GenomeRegion> = Vec::with_capacity(adjusted.len());
    for region in adjusted {
        match merged.last_mut() {
            Some(last)
                if last.contig == region.contig
                    && region.start.get() <= last.end.get().saturating_add(1) =>
            {
                last.end = last.end.max(region.end);
            }
            _ => merged.push(region),
        }
    }
    merged
}

/// **The sizes, not the contents.** A derived `Debug` would print every segment — millions of
/// them on a genome — in a line someone is reading to find out what ground a run covers.
impl std::fmt::Debug for Segmentation {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Segmentation")
            .field("segments", &self.segments.len())
            .field("analysed_regions", &self.analysed_regions.len())
            .finish_non_exhaustive()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error_render::format_error_chain;
    use crate::regions::ContigBounds;
    use crate::tandem_repeat::ScanParams;
    use crate::types::{ContigId, Position};

    fn span(contig: u32, start: u64, end: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(contig),
            start: Position(start),
            end: Position(end),
        }
    }

    /// **A region overlapping a repeat grows over its whole STR region**, so the locus that
    /// starts in the flank window before a requested edge is still called; a region that
    /// overlaps only the flank window gives that part up; regions that then touch become one;
    /// and generic ground beside a region is never added.
    #[test]
    fn the_analysed_ground_grows_over_str_regions_that_cross_its_edges() {
        let segments = vec![
            TypedRegion {
                region: span(0, 1, 85),
                kind: RegionKind::Generic,
            },
            TypedRegion {
                region: span(0, 86, 135),
                kind: RegionKind::SsrSegment(
                    crate::region_typing::segment_criteria::SsrSegment::new(
                        "chr1".into(),
                        101,
                        120,
                        crate::types::Motif::new(b"AC").unwrap(),
                        1.0,
                    )
                    .unwrap(),
                ),
            },
            TypedRegion {
                region: span(0, 136, 1_000),
                kind: RegionKind::Generic,
            },
        ];
        let grown = grown_over_str_ground(
            vec![span(0, 100, 120), span(0, 130, 140), span(0, 500, 600)],
            &segments,
        );
        assert_eq!(grown, vec![span(0, 86, 140), span(0, 500, 600)]);
        // A region over the window alone, without the repeat, gives up what it overlapped.
        assert_eq!(
            grown_over_str_ground(vec![span(0, 60, 95), span(0, 125, 200)], &segments),
            vec![span(0, 60, 85), span(0, 136, 200)]
        );
        // A region that starts inside the repeat, or ends inside it, still holds it.
        assert_eq!(
            grown_over_str_ground(vec![span(0, 115, 300)], &segments),
            vec![span(0, 86, 300)]
        );
        assert_eq!(
            grown_over_str_ground(vec![span(0, 20, 105)], &segments),
            vec![span(0, 20, 135)]
        );
        // And one lying wholly inside the window is dropped.
        assert_eq!(
            grown_over_str_ground(vec![span(0, 88, 95)], &segments),
            vec![]
        );
    }

    fn contigs() -> Vec<ContigBounds<'static>> {
        vec![
            ContigBounds {
                name: "chr1",
                length: 1_000,
            },
            ContigBounds {
                name: "chr2",
                length: 500,
            },
        ]
    }

    fn header() -> RepeatCatalogHeader {
        RepeatCatalogHeader {
            contigs: Vec::new(),
            reference_md5: [7; 16],
            built_under: StrRepeatCriteria::default(),
            scan: ScanParams::default(),
            tool_version: "test".to_string(),
            longest_tract_bp: Vec::new(),
        }
    }

    /// **Criteria that are not the default**, so a test asserting they were recorded cannot
    /// pass by the recorder substituting a default.
    fn unusual_criteria() -> StrRepeatCriteria {
        let mut criteria = StrRepeatCriteria::default();
        criteria.classification.min_purity = 0.93;
        criteria
    }

    fn catalog_path() -> PathBuf {
        PathBuf::from("/genomes/chosen.catalog.parquet")
    }

    fn region(start: u64, end: u64) -> GenomeRegion {
        GenomeRegion {
            contig: ContigId(0),
            start: Position(start),
            end: Position(end),
        }
    }

    fn generic(start: u64, end: u64) -> TypedRegion {
        TypedRegion {
            region: region(start, end),
            kind: RegionKind::Generic,
        }
    }

    /// The stream is consumed once and kept in the order it arrived.
    #[test]
    fn build_keeps_the_generators_segments_in_order() {
        let given = vec![generic(1, 10), generic(11, 20), generic(21, 30)];
        let segmentation = Segmentation::build(
            given.clone().into_iter().map(Ok),
            GenomeRegions::whole_contigs(&contigs()),
            header(),
            unusual_criteria(),
            catalog_path(),
        )
        .expect("a clean stream builds");

        assert_eq!(segmentation.segments(), given.as_slice());
    }

    /// What a segmentation reports about itself is what it was built from — the property
    /// every compatibility check rests on.
    ///
    /// **Every input here differs from its type's default**, so recording a default instead of
    /// the argument fails rather than passing by coincidence.
    #[test]
    fn build_records_the_inputs_it_was_given() {
        let analysed = GenomeRegions::whole_contigs(&contigs());
        let segmentation = Segmentation::build(
            std::iter::empty(),
            analysed.clone(),
            header(),
            unusual_criteria(),
            catalog_path(),
        )
        .expect("an empty stream is a segmentation over no segments");

        assert_eq!(segmentation.inputs().analysed_regions, analysed);
        assert_eq!(segmentation.inputs().catalog(), Some(&header()));
        assert_eq!(
            segmentation.inputs().repeat_tract_criteria(),
            Some(&unusual_criteria())
        );
        assert_ne!(
            unusual_criteria(),
            StrRepeatCriteria::default(),
            "the fixture must differ from the default, or this test proves nothing",
        );
        assert!(segmentation.segments().is_empty());
    }

    /// A failure part-way through the catalog's stream is the run's failure, and **the whole
    /// chain reaches the person**: which catalog file, and what the catalog said about it.
    #[test]
    fn a_failing_catalog_stream_fails_the_build_naming_the_file() {
        let stream = vec![
            Ok(generic(1, 10)),
            Err(RepeatCatalogError::ToolVersionDiffers {
                built: "0.4.1".to_string(),
                running: "0.5.0".to_string(),
            }),
        ];

        let error = Segmentation::build(
            stream.into_iter(),
            GenomeRegions::whole_contigs(&contigs()),
            header(),
            unusual_criteria(),
            catalog_path(),
        )
        .expect_err("the stream failed, so the segmentation cannot be built");

        let rendered = format_error_chain(&error);
        assert!(
            rendered.contains("/genomes/chosen.catalog.parquet"),
            "the failure names the catalog the run read: {rendered}",
        );
        assert!(
            rendered.contains("0.4.1"),
            "the catalog's own reason survives the wrapper: {rendered}",
        );
    }

    /// The merge and the walk read their ground out of the same object.
    #[test]
    fn the_analysed_regions_come_back_as_the_merge_takes_them() {
        let segmentation = Segmentation::build(
            std::iter::empty(),
            GenomeRegions::whole_contigs(&contigs()),
            header(),
            unusual_criteria(),
            catalog_path(),
        )
        .expect("builds");

        let analysed = segmentation.analysed_regions();
        assert_eq!(analysed.len(), 2, "one span per contig: {analysed:?}");
    }

    /// The debug rendering is sizes, not the segments themselves.
    #[test]
    fn the_debug_rendering_of_a_segmentation_is_sizes() {
        let segmentation = Segmentation::build(
            vec![generic(1, 10), generic(11, 20)].into_iter().map(Ok),
            GenomeRegions::whole_contigs(&contigs()),
            header(),
            unusual_criteria(),
            catalog_path(),
        )
        .expect("builds");

        let rendered = format!("{segmentation:?}");
        assert!(rendered.contains("segments: 2"), "{rendered}");
        assert!(
            !rendered.contains("Generic"),
            "the segments themselves are not printed: {rendered}",
        );
    }

    // `SegmentationInputs::first_difference` is tested where the type now lives
    // (`crate::segmentation_inputs`).
}
