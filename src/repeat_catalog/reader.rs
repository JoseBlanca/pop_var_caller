//! Opening a catalog, checking it describes the reference this run is working on, and
//! reading its rows back.
//!
//! **The FASTA is the source of truth for every digest** (spec §4.3). The header does not
//! state what the reference is; it states what the builder claims it was, and the claim is
//! checked here against MD5s this run computed from the FASTA. Nothing is trusted because
//! it was written down.

use std::path::{Path, PathBuf};

use crate::reference_info::{ContigInfo, ReferenceInfo, format_md5_hex};
use crate::region_typing::segment_criteria::SsrSegment;
use crate::region_typing::{RegionKind, TypedRegion};
use crate::repeat_catalog::StrRepeatCriteria;
use crate::repeat_catalog::parquet_file::{
    CatalogIndex, HEADER_KEY, decode_header, rows_overlapping,
};
use crate::repeat_catalog::segments::{
    loci_of_contig, loci_of_contig_in, segments_of_contig, segments_of_contig_in,
};
use crate::repeat_catalog::strata::{StratumCounts, StratumSample, StratumSampler};
use crate::repeat_catalog::tally::CatalogRegionCounts;
use crate::repeat_catalog::{
    FoundRepeat, OwnedScope, ReadScope, RepeatCatalogError, RepeatCatalogHeader,
    sibling_catalog_path,
};
use crate::types::Bp;
use crate::types::ContigId;

/// An opened catalog: its header, already checked against this run's reference.
///
/// Holding one is the evidence that the file describes the reference in hand — which is why
/// [`open_checking_against_reference`](Self::open_checking_against_reference) is the only
/// way to get one, and why no row-reading method re-checks.
///
/// **The file must not be replaced while a run holds it open** (owner, 2026-10-09). The file's
/// index is read once, at open, and every later read of rows trusts it; a file swapped
/// underneath would be read through the old file's index. Nothing in the pipeline replaces a
/// catalog mid-run, so this is a rule for the user, not a check.
#[derive(Debug)]
pub struct RepeatCatalog {
    path: PathBuf,
    header: RepeatCatalogHeader,
    /// The footer and page index, parsed once here and reused by every contig read.
    index: CatalogIndex,
}

impl RepeatCatalog {
    /// Open the catalog at `path` and check it against `reference`.
    ///
    /// Two failures, and they are kept apart because a caller can act on one and not the
    /// other (spec §5.3): **there is no catalog** — which names the command that writes
    /// one — or **the catalog is not this reference's**, which names the contig whose
    /// digest differs. Neither is a warning and neither triggers a rebuild: a short answer
    /// here is a genome-wide count taken over the wrong genome.
    ///
    /// Reads the footer only; no row is touched.
    pub fn open_checking_against_reference(
        path: &Path,
        reference: &ReferenceInfo,
    ) -> Result<Self, RepeatCatalogError> {
        if !path.exists() {
            return Err(RepeatCatalogError::NotFound {
                path: path.to_path_buf(),
            });
        }
        let index = match CatalogIndex::load(path) {
            Ok(index) => index,
            Err(source) => {
                // **The build is named before the layout is blamed.** `load` refuses a file
                // whose columns, page index or statistics are not this build's — and a
                // catalog written by another build is exactly such a file. Its header may
                // still be readable, and *written by another version* is the refusal a
                // person can act on (rebuild it), where *unreadable* sends them looking for
                // corruption. This is the order the checks ran in before the footer was
                // parsed once at open.
                if let Some(text) = header_text_without_layout_checks(path) {
                    check_written_by_this_build(&decode_header(&text, path)?)?;
                }
                return Err(RepeatCatalogError::Unreadable {
                    path: path.to_path_buf(),
                    source,
                });
            }
        };
        let header = read_header(path, &index)?;
        check_written_by_this_build(&header)?;
        check_against_reference(&header, reference)?;
        Ok(Self {
            path: path.to_path_buf(),
            header,
            index,
        })
    }

    /// Open the catalog that sits beside `reference_fasta`, and check it against `reference`.
    ///
    /// **What a consumer calls.** The file's name is derived from the reference's the way a
    /// `.fai`'s is ([`sibling_catalog_path`]), so a run finds it without being told where it
    /// is — and when there is none, the error names the command that writes one, which is the
    /// one failure here a person can act on.
    pub fn open_beside_reference(
        reference_fasta: &Path,
        reference: &ReferenceInfo,
    ) -> Result<Self, RepeatCatalogError> {
        Self::open_checking_against_reference(&sibling_catalog_path(reference_fasta), reference)
    }

    /// What the file says about itself: the contig table, the criteria it was built under,
    /// the scoring weights and the tool version (spec §3.4).
    pub fn header(&self) -> &RepeatCatalogHeader {
        &self.header
    }

    /// The contig table — name, length and `@SQ M5` per contig, in reference order.
    pub fn contigs(&self) -> &[ContigInfo] {
        &self.header.contigs
    }

    #[cfg(test)]
    /// Every tandem repeat the file holds in `scope` — **exactly as stored, with no criteria
    /// applied**.
    ///
    /// Rows arrive in the file's order: contigs in reference order, then by start, then by
    /// period, then by end. Regions read only the pages they touch; the whole reference
    /// streams a row group at a time, so peak memory is one contig's rows and not the
    /// genome.
    ///
    /// **No widening here**, unlike the classified reads: these are the file's rows, and a
    /// row outside your regions is not one of them. The reach that a windowed *classification*
    /// needs is about what a neighbour does to a locus, which is not a question about rows.
    pub fn repeats(&self, scope: ReadScope<'_>) -> Result<Vec<FoundRepeat>, RepeatCatalogError> {
        self.check_scope(scope)?;
        let mut out = Vec::new();
        let owned = scope.owned();
        for (contig, _, _) in self.contig_walk(scope) {
            match owned.spans_on(contig) {
                None => out.extend(rows_of_contig(self, contig)?),
                Some([]) => {}
                Some(spans) => {
                    let windows: Vec<(u64, u64)> =
                        spans.iter().map(|s| (s.start.get(), s.end.get())).collect();
                    out.extend(
                        rows_overlapping(&self.path, &self.index, contig, &windows).map_err(
                            |source| RepeatCatalogError::Unreadable {
                                path: self.path.clone(),
                                source,
                            },
                        )?,
                    );
                }
            }
        }
        Ok(out)
    }

    /// The genome's segments in coordinate order — the STR segments and the generic
    /// stretches between them — derived from the file with no FASTA open (spec §5.1).
    ///
    /// **The criteria are checked once, here, before any row is read.** A refusal is a fact
    /// about the file and the policy, not about a row, so it arrives at the call rather
    /// than part-way through a loop the caller has already started.
    ///
    /// The iterator then streams **one contig at a time**: a contig's rows and its segments
    /// are in memory, the genome's are not.
    /// Asked for regions, only what those regions touch is read and the answers are clipped
    /// to them — with one rule that is not clipping: **a locus is emitted whole**, because a
    /// locus cut in half is not a locus. Asked for the whole reference, every contig is
    /// typed end to end.
    pub fn genome_segments(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
    ) -> Result<GenomeSegments<'_>, RepeatCatalogError> {
        self.genome_segments_widened_by(criteria, scope, crate::region_typing::STR_WINDOW_FLANK_BP)
    }

    /// **The genome's segments as they were before STR loci were widened over their flanks**: each
    /// STR segment and bundle over its repeat alone, the flank bases left in the generic stretches
    /// beside it.
    ///
    /// **For the census's choice of ordinary positions only.** Calling reads an STR through its flank
    /// window ([`genome_segments`](Self::genome_segments)), but the SNP/indel fit wants the bases
    /// beside a repeat among its ordinary positions: they are where reads misaligned at a repeat's
    /// edge disagree with the reference in every library, and without them the fit's mismapped
    /// class is left almost unidentified (`fit_pass_count_regression_2026-12-03.md`).
    ///
    /// # Errors
    ///
    /// As [`genome_segments`](Self::genome_segments).
    pub fn genome_segments_unwidened(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
    ) -> Result<GenomeSegments<'_>, RepeatCatalogError> {
        self.genome_segments_widened_by(criteria, scope, 0)
    }

    fn genome_segments_widened_by(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
        flank_window: u64,
    ) -> Result<GenomeSegments<'_>, RepeatCatalogError> {
        self.check_serves(criteria)?;
        self.check_scope(scope)?;
        Ok(GenomeSegments {
            catalog: self,
            criteria: criteria.clone(),
            scope: scope.owned(),
            contigs: self.contig_walk(scope).into_iter(),
            buffered: Vec::new().into_iter(),
            counts: CatalogRegionCounts::default(),
            flank_window,
        })
    }

    /// The rows of `contig` a scope needs.
    ///
    /// For the whole contig that is every row. For regions it is the rows overlapping them,
    /// **widened by how far a row outside a region can reach into it**: a tract within the
    /// bundle radius bundles with what is inside, and a long array overlapping it swallows a
    /// locus inside. The longest tract in the contig plus the reader's bundle radius bounds
    /// both, and the header stores that length per contig; a chain of short tracts — an STR
    /// bundle, or a run of abutting tracts — is bounded by the reader's bundle cap and
    /// satellite cap instead
    /// ([`RepeatCatalogHeader::reach_into_window`](crate::repeat_catalog::RepeatCatalogHeader::reach_into_window)).
    ///
    /// The widened windows become a filter over `detected_start` / `detected_end`, so with
    /// the page index loaded the reader skips whole pages outside them — the file's own
    /// index doing the work instead of a scan of the contig.
    fn rows_for(
        &self,
        contig: ContigId,
        scope: &OwnedScope,
        criteria: &StrRepeatCriteria,
    ) -> Result<Vec<FoundRepeat>, RepeatCatalogError> {
        let Some(spans) = scope.spans_on(contig) else {
            return rows_of_contig(self, contig);
        };
        if spans.is_empty() {
            return Ok(Vec::new());
        }

        let reach = self.header.reach_into_window(
            contig,
            criteria.classification.bundle_threshold,
            criteria.max_str_len_bp.get(),
            criteria.max_str_bundle_len_bp.get(),
        );
        let windows: Vec<(u64, u64)> = spans
            .iter()
            .map(|s| {
                (
                    s.start.get().saturating_sub(reach),
                    s.end.get().saturating_add(reach),
                )
            })
            .collect();

        rows_overlapping(&self.path, &self.index, contig, &windows).map_err(|source| {
            RepeatCatalogError::Unreadable {
                path: self.path.clone(),
                source,
            }
        })
    }

    /// The contigs a scope reaches, with the names and lengths the header carries. A contig
    /// no region names is never opened.
    fn contig_walk(&self, scope: ReadScope<'_>) -> Vec<(ContigId, String, Bp)> {
        // Which contigs the regions name, found in one pass over them rather than one pass
        // per contig — 2,580 contigs times 481,622 GIAB spans was 1.2 billion comparisons.
        let named: Option<std::collections::BTreeSet<ContigId>> = match scope {
            ReadScope::WholeReference => None,
            ReadScope::Regions(spans) => Some(spans.iter().map(|s| s.contig).collect()),
        };
        self.header
            .contigs
            .iter()
            .enumerate()
            .map(|(i, info)| (ContigId(i as u32), info.name.clone(), Bp(info.length)))
            .filter(|(id, _, _)| named.as_ref().is_none_or(|named| named.contains(id)))
            .collect()
    }

    /// The surviving STR loci alone, without the generic stretches between them.
    ///
    /// The same admission `genome_segments` runs — a locus here is a locus there — but the
    /// spans a caller would immediately discard are never built (spec §5.3). Streams one
    /// contig at a time, and refuses eagerly.
    pub fn str_loci(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
    ) -> Result<StrLoci<'_>, RepeatCatalogError> {
        self.check_serves(criteria)?;
        self.check_scope(scope)?;
        Ok(StrLoci {
            catalog: self,
            criteria: criteria.clone(),
            scope: scope.owned(),
            contigs: self.contig_walk(scope).into_iter(),
            buffered: Vec::new().into_iter(),
        })
    }

    /// How many loci the catalog holds in each `(period, repeat count)` stratum.
    ///
    /// The count is on the **trimmed** span — the count `classify` applies its copy floor to
    /// and the one a stratum is keyed by (spec §3.1). This is what the sampling consumer
    /// reweights by, so a short count here propagates into a diversity estimate rather than
    /// into a crash (spec §10.3).
    pub fn count_loci_per_stratum(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
    ) -> Result<StratumCounts, RepeatCatalogError> {
        let (counts, _) = self.sample_loci_per_stratum(criteria, scope, 0, 0)?;
        Ok(counts)
    }

    /// Up to `cap` loci from each stratum — the ones whose `hash(contig, start, seed)` is
    /// lowest — **and the counts from the same pass**.
    ///
    /// The pre-pass wants both, and the tally is a counter beside the heaps rather than a
    /// second traversal (spec §5.3). One forward pass, bounded state, and a result that does
    /// not depend on the order loci arrive in.
    ///
    /// The seed is the caller's: two runs at the same seed must keep the identical loci, and
    /// that is a property of the run rather than of the file.
    pub fn sample_loci_per_stratum(
        &self,
        criteria: &StrRepeatCriteria,
        scope: ReadScope<'_>,
        cap: usize,
        seed: u64,
    ) -> Result<(StratumCounts, StratumSample), RepeatCatalogError> {
        let mut sampler = StratumSampler::new(cap, seed);
        for locus in self.str_loci(criteria, scope)? {
            let locus = locus?;
            let period = locus.motif().period() as u8;
            let repeat_count = (locus.end() - locus.start() + 1) / u64::from(period);
            sampler.offer(period, repeat_count, locus);
        }
        Ok(sampler.finish())
    }

    /// Whether this catalog can answer a reader asking with `criteria` (spec §4.1).
    ///
    /// **The floors only.** The scoring weights are a separate question with a separate
    /// answer, because a reader that only reads has no weights to offer — it is not scanning
    /// anything. No command both scans and reads, so nothing here checks the weights.
    ///
    /// **And a bundle radius of at least one base**, the same floor the scan path's `classify`
    /// asserts (owner, 2026-10-09): at 0 every locus fails its own flank test. Refused here, at
    /// the call, as an error the user can act on — `type-regions --flank-bp 0` reaches it.
    fn check_serves(&self, criteria: &StrRepeatCriteria) -> Result<(), RepeatCatalogError> {
        if criteria.classification.bundle_threshold == 0 {
            return Err(RepeatCatalogError::NoBundleRadius);
        }
        self.header.built_under.serves(criteria)?;
        Ok(())
    }

    /// Refuse a scope that names a contig this catalog does not hold.
    ///
    /// **Silently skipping it is the failure mode this whole module exists to avoid**: a
    /// genome-wide count over a contig name that does not resolve comes back `Ok` with zero,
    /// which reads as "this region holds no STR loci" rather than "you asked about a contig
    /// that is not in this reference".
    fn check_scope(&self, scope: ReadScope<'_>) -> Result<(), RepeatCatalogError> {
        let ReadScope::Regions(spans) = scope else {
            return Ok(());
        };
        let held = self.header.contigs.len() as u32;
        if let Some(missing) = spans.iter().find(|s| s.contig.get() >= held) {
            return Err(RepeatCatalogError::ContigTableMismatch {
                detail: format!(
                    "a region names contig {}, and the catalog holds {held}",
                    missing.contig.get()
                ),
            });
        }
        Ok(())
    }
}

/// The genome's segments, one contig at a time.
///
/// Holding a contig's rows and its segments at once is the memory this costs; the genome's
/// are never all in hand, which is what "streams" means here (spec §5.3).
pub struct GenomeSegments<'a> {
    catalog: &'a RepeatCatalog,
    criteria: StrRepeatCriteria,
    scope: OwnedScope,
    contigs: std::vec::IntoIter<(ContigId, String, Bp)>,
    buffered: std::vec::IntoIter<TypedRegion>,
    counts: CatalogRegionCounts,
    /// How far each STR segment and bundle is widened over its flanks (`segments_of_contig`).
    flank_window: u64,
}

impl GenomeSegments<'_> {
    /// The running tally — readable mid-read, complete once the iterator is exhausted.
    ///
    /// **This is what a consumer that stops scanning the reference keeps.** It is a scan's
    /// own tally ([`TypedRegionCounts`](crate::region_typing::TypedRegionCounts)) counter
    /// for counter, with one omission the type documents: the file cannot count repeats
    /// touching a contig's first or last base, because it does not hold them
    /// ([`CatalogRegionCounts`]).
    pub fn counts(&self) -> &CatalogRegionCounts {
        &self.counts
    }

    /// Count one region as it is handed out — the walk's own `tally`, over the same four
    /// kinds.
    fn tally(&mut self, region: &TypedRegion) {
        let bp = region.region.len();
        match &region.kind {
            RegionKind::SsrSegment(segment) => {
                self.counts.ssr_loci += 1;
                // The segment's own span, not its region widened over flank bases.
                let bp = segment.tract_len();
                let (seg_start, seg_end) = (segment.start(), segment.end());
                // This repeat coverage DID yield a locus, so it is not part of the gap.
                //
                // **Only the part inside the request is cancelled**, because only that part
                // was ever charged: a locus is emitted whole where it crosses a requested
                // edge, and taking back its whole length would remove bases that were never
                // counted. What is inside the request is a subset of the coverage charged
                // for it, so this cannot underflow. Same rule as the walk's.
                let inside = match self.scope.index_on(region.region.contig) {
                    None => bp,
                    Some(index) => index
                        .candidates(seg_start, seg_end)
                        .iter()
                        .map(|s| {
                            let from = seg_start.max(s.start.get());
                            let to = seg_end.min(s.end.get());
                            if from > to { 0 } else { to - from + 1 }
                        })
                        .sum(),
                };
                debug_assert!(inside <= bp, "a clipped locus cannot grow");
                self.counts.repeat_bp_with_no_locus -= inside;
            }
            RegionKind::SsrBundle { members } => {
                self.counts.ssr_bundles += 1;
                // The members' hull, not the widened region: the walk's rule.
                self.counts.ssr_bundle_bp += crate::region_typing::bundle_hull_len(members);
            }
            RegionKind::Generic => self.counts.generic += 1,
            RegionKind::Satellite => {
                self.counts.satellites += 1;
                self.counts.satellite_bp += bp;
            }
        }
    }
}

impl Iterator for GenomeSegments<'_> {
    type Item = Result<TypedRegion, RepeatCatalogError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(region) = self.buffered.next() {
                self.tally(&region);
                return Some(Ok(region));
            }
            let (contig, name, length) = self.contigs.next()?;
            // One contig's rows, whole, because that is what classification needs: bundling
            // reads a tract's neighbours, the satellite cap reads their merged coverage, and
            // the generic stretches are the gaps between the results. A row at a time would
            // answer none of them — and a contig is the unit the file is grouped by anyway.
            let rows = match self.catalog.rows_for(contig, &self.scope, &self.criteria) {
                Ok(rows) => rows,
                Err(e) => return Some(Err(e)),
            };
            let (regions, tally) = match self.scope.spans_on(contig) {
                None => {
                    // The whole reference is one span per non-empty contig — what
                    // `GenomeRegions::whole_contigs` produces, so the two `spans` counts
                    // are the same number.
                    if length.get() > 0 {
                        self.counts.spans += 1;
                    }
                    segments_of_contig(
                        &name,
                        contig,
                        length,
                        &rows,
                        &self.criteria,
                        self.flank_window,
                    )
                }
                Some(spans) => {
                    self.counts.spans += spans.len() as u64;
                    segments_of_contig_in(
                        &name,
                        contig,
                        length,
                        &rows,
                        &self.criteria,
                        spans,
                        self.flank_window,
                    )
                }
            };
            self.counts.add_contig(&tally);
            self.buffered = regions.into_iter();
        }
    }
}

/// The STR loci alone, one contig at a time.
///
/// The same contig walk as [`GenomeSegments`], stopping one step earlier: `loci_of_contig`
/// resolves the repeat features and takes the loci, so the generic stretches between them —
/// a whole contig's worth of spans a caller would discard — are never built (spec §5.3).
pub struct StrLoci<'a> {
    catalog: &'a RepeatCatalog,
    criteria: StrRepeatCriteria,
    scope: OwnedScope,
    contigs: std::vec::IntoIter<(ContigId, String, Bp)>,
    buffered: std::vec::IntoIter<SsrSegment>,
}

impl Iterator for StrLoci<'_> {
    type Item = Result<SsrSegment, RepeatCatalogError>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(locus) = self.buffered.next() {
                return Some(Ok(locus));
            }
            let (contig, name, length) = self.contigs.next()?;
            let rows = match self.catalog.rows_for(contig, &self.scope, &self.criteria) {
                Ok(rows) => rows,
                Err(e) => return Some(Err(e)),
            };
            self.buffered = match self.scope.spans_on(contig) {
                None => loci_of_contig(&name, contig, length, &rows, &self.criteria),
                Some(spans) => {
                    loci_of_contig_in(&name, contig, length, &rows, &self.criteria, spans)
                }
            }
            .into_iter();
        }
    }
}

/// One contig's rows, in file order.
fn rows_of_contig(
    catalog: &RepeatCatalog,
    contig: ContigId,
) -> Result<Vec<FoundRepeat>, RepeatCatalogError> {
    // One window covering the contig: the same windowed read, with nothing to skip.
    rows_overlapping(&catalog.path, &catalog.index, contig, &[(0, u64::MAX)]).map_err(|source| {
        RepeatCatalogError::Unreadable {
            path: catalog.path.clone(),
            source,
        }
    })
}

/// The footer's header block, read with no page index and no check of the columns — only
/// for naming the build of a file [`CatalogIndex::load`] refused. `None` when even that
/// much cannot be read.
fn header_text_without_layout_checks(path: &Path) -> Option<String> {
    let file = std::fs::File::open(path).ok()?;
    let builder =
        parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file).ok()?;
    builder
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .and_then(|kv| kv.iter().find(|entry| entry.key == HEADER_KEY))
        .and_then(|entry| entry.value.clone())
}

/// Decode the footer's header block from the already-parsed footer.
fn read_header(
    path: &Path,
    index: &CatalogIndex,
) -> Result<RepeatCatalogHeader, RepeatCatalogError> {
    let text = index
        .footer_value(HEADER_KEY)
        .ok_or_else(|| RepeatCatalogError::Unreadable {
            path: path.to_path_buf(),
            source: "not a repeat catalog: no header in the footer".into(),
        })?;
    decode_header(&text, path)
}

/// The version of this crate, which is what a catalog's header is stamped with.
///
/// A separate function so the builder and the reader cannot disagree about what "this build"
/// means.
pub fn running_tool_version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// Refuse a catalog written by a different build of the detector.
///
/// **A change in the detector invalidates the file even when every setting matches** (spec
/// §3.4): the header records the settings that were asked for, not the code that acted on
/// them, so two builds at identical criteria can hold different tracts. There is no way to
/// tell from the rows, which is why the version is compared rather than the contents.
fn check_written_by_this_build(header: &RepeatCatalogHeader) -> Result<(), RepeatCatalogError> {
    let running = running_tool_version();
    if header.tool_version != running {
        return Err(RepeatCatalogError::ToolVersionDiffers {
            built: header.tool_version.clone(),
            running: running.to_string(),
        });
    }
    Ok(())
}

/// Compare the header's contig table against the digests this run computed from the FASTA.
///
/// The order matters as much as the contents: rows address contigs by index, so the same
/// sequences in a different order describe different coordinates. A length table alone
/// would not notice that, which is why the per-contig MD5s are stored (spec §3.4).
fn check_against_reference(
    header: &RepeatCatalogHeader,
    reference: &ReferenceInfo,
) -> Result<(), RepeatCatalogError> {
    if header.contigs.len() != reference.contigs.len() {
        return Err(RepeatCatalogError::ContigTableMismatch {
            detail: format!(
                "the catalog has {} contigs, the reference {}",
                header.contigs.len(),
                reference.contigs.len()
            ),
        });
    }

    for (stored, actual) in header.contigs.iter().zip(&reference.contigs) {
        if stored.name != actual.name {
            return Err(RepeatCatalogError::ContigTableMismatch {
                detail: format!(
                    "contig {} of the catalog is `{}`, of the reference `{}` \
                     (same contigs in a different order describe different coordinates)",
                    stored.name, stored.name, actual.name
                ),
            });
        }
        if stored.length != actual.length {
            return Err(RepeatCatalogError::ContigTableMismatch {
                detail: format!(
                    "contig {} is {} bases in the catalog and {} in the reference",
                    stored.name, stored.length, actual.length
                ),
            });
        }
        // A `.fai`-only read of the reference carries no digests, and a digest that was
        // never computed cannot disagree — the length and order checks above are what such
        // a run gets. A FASTA read always carries them.
        if let (Some(stored_md5), Some(actual_md5)) = (stored.md5, actual.md5)
            && stored_md5 != actual_md5
        {
            return Err(RepeatCatalogError::ContigDigestMismatch {
                contig: stored.name.clone(),
                found: format_md5_hex(actual_md5),
                expected: format_md5_hex(stored_md5),
            });
        }
    }

    if let Some(actual) = reference.md5
        && actual != header.reference_md5
    {
        return Err(RepeatCatalogError::ContigTableMismatch {
            detail: format!(
                "every contig matches but the whole-reference digest does not: \
                 {} here, {} in the catalog",
                format_md5_hex(actual),
                format_md5_hex(header.reference_md5)
            ),
        });
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs::File;

    use crate::repeat_catalog::parquet_file::{RepeatCatalogWriter, temp_path_for};
    use crate::repeat_catalog::{StrRepeatCriteria, TractSpan};
    use crate::tandem_repeat::ScanParams;
    use crate::types::GenomeRegion;
    use crate::types::{Motif, Position};

    fn contig(name: &str, length: u64, md5: u8) -> ContigInfo {
        ContigInfo {
            name: name.to_string(),
            length,
            offset: 6,
            line_bases: 60,
            line_width: 61,
            md5: Some([md5; 16]),
        }
    }

    fn reference() -> ReferenceInfo {
        ReferenceInfo {
            md5: Some([42u8; 16]),
            contigs: vec![contig("chr1", 1_000, 7), contig("chr2", 500, 9)],
            fasta_path: None,
        }
    }

    fn header_for(reference: &ReferenceInfo) -> RepeatCatalogHeader {
        RepeatCatalogHeader {
            contigs: reference.contigs.clone(),
            reference_md5: reference.md5.expect("a digest"),
            built_under: StrRepeatCriteria::default(),
            scan: ScanParams::default(),
            // Stamped with the running build, because the reader refuses anything else.
            tool_version: running_tool_version().to_string(),
            longest_tract_bp: vec![0; 2],
        }
    }

    fn row(contig: u32, start: u64, period: u8) -> FoundRepeat {
        let end = start + 17;
        FoundRepeat {
            contig: ContigId(contig),
            detected: TractSpan {
                start: Position(start),
                end: Position(end),
            },
            trimmed: Some(TractSpan {
                start: Position(start),
                end: Position(end),
            }),
            period,
            score: 30,
            motif: Motif::new(b"CAG").expect("valid"),
            purity: Some(1.0),
        }
    }

    /// Write a catalog whose header describes `reference`, with two rows on chr1 and one on
    /// chr2.
    fn write_catalog(path: &Path, reference: &ReferenceInfo) {
        let mut writer = RepeatCatalogWriter::create(path).expect("writer");
        writer
            .write_contig(&[row(0, 100, 3), row(0, 400, 3)])
            .expect("chr1");
        writer.write_contig(&[row(1, 50, 3)]).expect("chr2");
        writer.finish(&header_for(reference)).expect("footer");
    }

    #[test]
    fn a_catalog_of_this_reference_opens_and_its_rows_come_back() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();
        write_catalog(&path, &reference);

        let catalog =
            RepeatCatalog::open_checking_against_reference(&path, &reference).expect("opens");
        assert_eq!(catalog.contigs().len(), 2);
        assert_eq!(catalog.header().tool_version, running_tool_version());

        let rows: Vec<FoundRepeat> = catalog.repeats(ReadScope::WholeReference).expect("rows");
        assert_eq!(rows, vec![row(0, 100, 3), row(0, 400, 3), row(1, 50, 3)]);
    }

    /// **A bundle radius of 0 is refused before any row is read**, as the scan path refuses it:
    /// at 0 every locus fails its own flank test and the typing would quietly hold no STR
    /// segment. Every read that classifies goes through the same check.
    #[test]
    fn a_bundle_radius_of_zero_is_refused() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();
        write_catalog(&path, &reference);
        let catalog =
            RepeatCatalog::open_checking_against_reference(&path, &reference).expect("opens");
        let mut criteria = StrRepeatCriteria::default();
        criteria.classification.bundle_threshold = 0;

        assert!(matches!(
            catalog.genome_segments(&criteria, ReadScope::WholeReference),
            Err(RepeatCatalogError::NoBundleRadius)
        ));
        assert!(matches!(
            catalog.str_loci(&criteria, ReadScope::WholeReference),
            Err(RepeatCatalogError::NoBundleRadius)
        ));
        assert!(matches!(
            catalog.count_loci_per_stratum(&criteria, ReadScope::WholeReference),
            Err(RepeatCatalogError::NoBundleRadius)
        ));
    }

    /// **A catalog written by another build of the detector is refused.** The header records
    /// the settings that were asked for, not the code that acted on them, so two builds at
    /// identical criteria can hold different tracts and no comparison of the rows would say
    /// so (spec §3.4).
    #[test]
    fn a_catalog_from_another_tool_version_is_refused() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();

        let mut writer = RepeatCatalogWriter::create(&path).expect("writer");
        writer.write_contig(&[row(0, 100, 3)]).expect("chr1");
        writer.write_contig(&[row(1, 50, 3)]).expect("chr2");
        let stale = RepeatCatalogHeader {
            tool_version: "ancient-0.0.1".to_string(),
            ..header_for(&reference)
        };
        writer.finish(&stale).expect("footer");

        let err = RepeatCatalog::open_checking_against_reference(&path, &reference)
            .expect_err("another version");
        match &err {
            RepeatCatalogError::ToolVersionDiffers { built, running } => {
                assert_eq!(built, "ancient-0.0.1");
                assert_eq!(running, running_tool_version());
            }
            other => panic!("expected a tool-version refusal, got {other}"),
        }
    }

    /// **A region naming a contig the catalog does not hold is refused, not skipped.** Zero
    /// loci in a region that does not exist reads as "no STR loci here", which is the class
    /// of silent wrong answer this module refuses everywhere else.
    #[test]
    fn a_region_on_a_contig_the_catalog_does_not_hold_is_refused() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();
        write_catalog(&path, &reference);
        let catalog =
            RepeatCatalog::open_checking_against_reference(&path, &reference).expect("opens");

        let absent = [GenomeRegion {
            contig: ContigId(7),
            start: Position(1),
            end: Position(100),
        }];
        let criteria = StrRepeatCriteria::default();
        assert!(matches!(
            catalog.repeats(ReadScope::Regions(&absent)),
            Err(RepeatCatalogError::ContigTableMismatch { .. })
        ));
        assert!(matches!(
            catalog.genome_segments(&criteria, ReadScope::Regions(&absent)),
            Err(RepeatCatalogError::ContigTableMismatch { .. })
        ));
        assert!(matches!(
            catalog.count_loci_per_stratum(&criteria, ReadScope::Regions(&absent)),
            Err(RepeatCatalogError::ContigTableMismatch { .. })
        ));
    }

    /// A digest field that is present and will not decode is a broken file, not a file
    /// without a digest — otherwise the corruption skips the very check it damaged.
    #[test]
    fn a_malformed_contig_digest_is_unreadable_not_absent() {
        use crate::repeat_catalog::parquet_file::{decode_header, encode_header};

        let reference = reference();
        let text = encode_header(&header_for(&reference));
        let damaged = text.replace(&format_md5_hex([7u8; 16]), "not-a-digest-at-all");
        assert_ne!(damaged, text, "the fixture must actually damage a digest");

        assert!(matches!(
            decode_header(&damaged, Path::new("catalog.parquet")),
            Err(RepeatCatalogError::Unreadable { .. })
        ));
    }

    /// One row group per contig means a contig's rows are read without touching the others.
    #[test]
    fn one_contig_can_be_read_on_its_own() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();
        write_catalog(&path, &reference);

        let catalog =
            RepeatCatalog::open_checking_against_reference(&path, &reference).expect("opens");
        let rows: Vec<FoundRepeat> = catalog
            .repeats(ReadScope::Regions(&[GenomeRegion {
                contig: ContigId(1),
                start: crate::types::Position(1),
                end: crate::types::Position(u64::MAX),
            }]))
            .expect("rows");
        assert_eq!(rows, vec![row(1, 50, 3)]);
    }

    /// **Part of a contig reads back exactly the rows that overlap it, edges inclusive** —
    /// the answer a scan of every row against every span gives. chr1 holds `100..=117` and
    /// `400..=417`. The cases cover both ways the read can go: a window holding the contig's
    /// whole extent `100..=417` reads with no row filter, and every other window reads through
    /// the filter's binary search. `118..=1000` is the one that tells them apart — it holds
    /// the extent's end but not its start, so taking the no-filter shortcut there would
    /// return the row at 100. Spans out of order and overlapping each other are walked whole.
    #[test]
    fn part_of_a_contig_reads_back_the_rows_overlapping_it() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        let reference = reference();
        write_catalog(&path, &reference);
        let catalog =
            RepeatCatalog::open_checking_against_reference(&path, &reference).expect("opens");
        let all = catalog.repeats(ReadScope::WholeReference).expect("rows");

        let on_chr1 = |start: u64, end: u64| GenomeRegion {
            contig: ContigId(0),
            start: Position(start),
            end: Position(end),
        };
        let cases: Vec<Vec<GenomeRegion>> = vec![
            vec![on_chr1(100, 417)],
            vec![on_chr1(1, 1000)],
            vec![on_chr1(118, 1000)],
            vec![on_chr1(101, 417)],
            vec![on_chr1(100, 416)],
            vec![on_chr1(117, 117)],
            vec![on_chr1(118, 399)],
            vec![on_chr1(400, 400)],
            vec![on_chr1(110, 120), on_chr1(500, 600)],
            vec![on_chr1(400, 450), on_chr1(1, 100)],
            vec![on_chr1(1, 300), on_chr1(200, 450)],
        ];
        for spans in cases {
            let expected: Vec<FoundRepeat> = all
                .iter()
                .filter(|r| {
                    spans.iter().any(|s| {
                        r.contig == s.contig
                            && r.detected.start.get() <= s.end.get()
                            && r.detected.end.get() >= s.start.get()
                    })
                })
                .cloned()
                .collect();
            let rows = catalog.repeats(ReadScope::Regions(&spans)).expect("rows");
            assert_eq!(rows, expected, "spans {spans:?}");
        }
    }

    /// **The whole reference is one span per non-empty contig**, which is what
    /// `GenomeRegions::whole_contigs` produces — so a consumer that swaps a scan for the
    /// file reads the same number back. A zero-length contig has no 1-based position to
    /// cover and contributes none, by the same rule.
    #[test]
    fn the_whole_reference_is_one_span_per_non_empty_contig() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");

        let with_an_empty_contig = ReferenceInfo {
            md5: Some([42u8; 16]),
            contigs: vec![
                contig("chr1", 1_000, 7),
                contig("chr2", 500, 9),
                contig("chr_empty", 0, 11),
            ],
            fasta_path: None,
        };
        let mut writer = RepeatCatalogWriter::create(&path).expect("writer");
        writer.write_contig(&[row(0, 100, 3)]).expect("chr1");
        writer.write_contig(&[row(1, 50, 3)]).expect("chr2");
        writer.write_contig(&[]).expect("chr_empty");
        let mut header = header_for(&with_an_empty_contig);
        header.longest_tract_bp = vec![0; 3];
        writer.finish(&header).expect("footer");

        let catalog = RepeatCatalog::open_checking_against_reference(&path, &with_an_empty_contig)
            .expect("opens");
        let criteria = StrRepeatCriteria::default();
        let mut segments = catalog
            .genome_segments(&criteria, ReadScope::WholeReference)
            .expect("servable");
        for region in segments.by_ref() {
            region.expect("a region");
        }
        assert_eq!(
            segments.counts().spans,
            2,
            "two contigs have bases; the empty one contributes no span"
        );
    }

    /// The two failures a caller reacts to differently must not be the same error.
    #[test]
    fn a_missing_catalog_names_the_command_that_builds_one() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("absent.parquet");

        let err = RepeatCatalog::open_checking_against_reference(&path, &reference())
            .expect_err("no file");
        assert!(matches!(err, RepeatCatalogError::NotFound { .. }));
        assert!(
            format!("{err}").contains("repeat-catalog"),
            "the message must say how to make one: {err}"
        );
    }

    #[test]
    fn a_catalog_of_another_reference_names_the_contig_that_differs() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        write_catalog(&path, &reference());

        // The same contigs, but chr2's bases changed.
        let mut edited = reference();
        edited.contigs[1].md5 = Some([99u8; 16]);

        let err = RepeatCatalog::open_checking_against_reference(&path, &edited)
            .expect_err("a different reference");
        match &err {
            RepeatCatalogError::ContigDigestMismatch { contig, .. } => {
                assert_eq!(contig, "chr2", "the message names which contig moved");
            }
            other => panic!("expected a digest mismatch, got {other}"),
        }
        assert!(format!("{err}").contains("chr2"));
    }

    /// Two contigs of equal length swapped: the lengths still match, so only the digests
    /// and the order catch it — and rows address contigs by index, so it matters.
    #[test]
    fn reordered_contigs_of_equal_length_are_caught() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");

        let same_length = ReferenceInfo {
            md5: Some([42u8; 16]),
            contigs: vec![contig("chrA", 1_000, 7), contig("chrB", 1_000, 9)],
            fasta_path: None,
        };
        write_catalog(&path, &same_length);

        let swapped = ReferenceInfo {
            contigs: vec![contig("chrB", 1_000, 9), contig("chrA", 1_000, 7)],
            ..same_length
        };
        let err = RepeatCatalog::open_checking_against_reference(&path, &swapped)
            .expect_err("the order changed");
        assert!(matches!(
            err,
            RepeatCatalogError::ContigTableMismatch { .. }
        ));
    }

    /// Every contig agreeing while the whole-reference digest does not means the reference
    /// is not the concatenation the catalog was built from.
    #[test]
    fn a_matching_contig_table_with_a_different_reference_digest_is_refused() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");
        write_catalog(&path, &reference());

        let elsewhere = ReferenceInfo {
            md5: Some([1u8; 16]),
            ..reference()
        };
        assert!(matches!(
            RepeatCatalog::open_checking_against_reference(&path, &elsewhere),
            Err(RepeatCatalogError::ContigTableMismatch { .. })
        ));
    }

    /// A build that died mid-write leaves a footerless `.tmp`; pointed at it, the reader
    /// refuses rather than reading a short catalog (spec §6).
    #[test]
    fn a_truncated_catalog_will_not_open() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("catalog.parquet");

        let mut writer = RepeatCatalogWriter::create(&path).expect("writer");
        writer.write_contig(&[row(0, 100, 3)]).expect("chr1");
        drop(writer);

        let leftover = temp_path_for(&path);
        assert!(matches!(
            RepeatCatalog::open_checking_against_reference(&leftover, &reference()),
            Err(RepeatCatalogError::Unreadable { .. })
        ));
    }

    /// A parquet file that is not a catalog has no header, and that is a refusal rather
    /// than an empty read.
    #[test]
    fn a_parquet_file_that_is_not_a_catalog_is_refused() {
        use arrow_array::{RecordBatch, UInt64Array};
        use arrow_schema::{DataType, Field, Schema};
        use parquet::arrow::ArrowWriter;
        use std::sync::Arc;

        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("something_else.parquet");
        let schema = Arc::new(Schema::new(vec![Field::new("x", DataType::UInt64, false)]));
        let batch = RecordBatch::try_new(
            Arc::clone(&schema),
            vec![Arc::new(UInt64Array::from(vec![1u64, 2, 3]))],
        )
        .expect("batch");
        let mut writer =
            ArrowWriter::try_new(File::create(&path).expect("create"), schema, None).expect("w");
        writer.write(&batch).expect("write");
        writer.close().expect("close");

        let err = RepeatCatalog::open_checking_against_reference(&path, &reference())
            .expect_err("not a catalog");
        assert!(matches!(err, RepeatCatalogError::Unreadable { .. }));
    }

    /// A parquet file carrying a catalog header stamped `tool_version`, with columns that
    /// are not a catalog's — the shape a catalog written by a build with another layout has.
    fn catalog_header_over_foreign_columns(path: &Path, tool_version: &str) {
        use arrow_array::{RecordBatch, UInt64Array};
        use arrow_schema::{DataType, Field, Schema};
        use parquet::arrow::ArrowWriter;
        use parquet::file::metadata::KeyValue;
        use parquet::file::properties::WriterProperties;
        use std::sync::Arc;

        let header = RepeatCatalogHeader {
            tool_version: tool_version.to_string(),
            ..header_for(&reference())
        };
        let properties = WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new(
                HEADER_KEY.to_string(),
                crate::repeat_catalog::parquet_file::encode_header(&header),
            )]))
            .build();
        let schema = Arc::new(Schema::new(vec![Field::new("x", DataType::UInt64, false)]));
        let batch = RecordBatch::try_new(
            Arc::clone(&schema),
            vec![Arc::new(UInt64Array::from(vec![1u64, 2, 3]))],
        )
        .expect("batch");
        let mut writer = ArrowWriter::try_new(
            File::create(path).expect("create"),
            schema,
            Some(properties),
        )
        .expect("w");
        writer.write(&batch).expect("write");
        writer.close().expect("close");
    }

    /// **A catalog from another build is named as one even when its layout is not this
    /// build's.** The layout checks run at open, and they would refuse such a file as
    /// unreadable; the version refusal is the one that says what to do (rebuild the catalog),
    /// so it comes first, as it did when the layout was only checked at the first read.
    #[test]
    fn a_catalog_from_another_build_with_another_layout_is_refused_by_version() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("old_layout.parquet");
        catalog_header_over_foreign_columns(&path, "ancient-0.0.1");

        let err = RepeatCatalog::open_checking_against_reference(&path, &reference())
            .expect_err("another build");
        match &err {
            RepeatCatalogError::ToolVersionDiffers { built, .. } => {
                assert_eq!(built, "ancient-0.0.1");
            }
            other => panic!("expected a tool-version refusal, got {other}"),
        }
    }

    /// The same file stamped by this build is refused for its layout: the header is no
    /// excuse for columns the reader cannot address.
    #[test]
    fn a_catalog_of_this_build_with_another_layout_is_unreadable() {
        let dir = tempfile::tempdir().expect("tmp");
        let path = dir.path().join("wrong_layout.parquet");
        catalog_header_over_foreign_columns(&path, running_tool_version());

        let err = RepeatCatalog::open_checking_against_reference(&path, &reference())
            .expect_err("wrong layout");
        assert!(
            matches!(err, RepeatCatalogError::Unreadable { .. }),
            "got {err}"
        );
    }
}
