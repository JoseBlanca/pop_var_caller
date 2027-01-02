//! **A called locus becomes a record** — the mapper the output stream runs, and the seam where
//! this module meets the rest of the run.
//!
//! # This module is written against an interface that does not exist yet
//!
//! The run will be a stream: variants come off the caller, pass through filters and through
//! mappers that attach genotypes and annotations, and are written. This is one of those
//! mappers — the last one, turning what the caller produced into what the file states.
//!
//! **The part being assumed is small and named.** [`LocusInference`] already carries the calls,
//! the fitted copies, the allele table and whether the loop converged, and this reads all four
//! from the real type. What no type carries today is per-sample evidence that has outlived the
//! locus: how many reads matched each allele, how many the written alleles do not explain, the
//! cohort-pooled mapping qualities, the reference base beside the span, the tract's motif, and —
//! the one that is a genuine open question — **whether a sample's reads said anything at all**.
//! Those arrive in [`LocusEvidenceForOutput`], which is this module's guess at the shape the
//! stream will hand over.
//!
//! **What is settled and what is provisional**, so the next person can tell them apart:
//!
//! - *Settled* — everything the record does with these inputs. The no-call rule (spec §7.1), the
//!   `AF` denominator, the padding rule, the field set. Those are design decisions with
//!   documents behind them and they will not move when the interface does.
//! - *Provisional* — the shape of [`LocusEvidenceForOutput`] and [`SampleEvidenceForOutput`].
//!
//! **Whether a sample's reads tell the genotypes apart is read off the likelihoods on its call**
//! ([`written_genotypes`]), the ones its `PL` is written from.
//!
//! When the stream lands, expect to rewrite the *construction* of these two structs and nothing
//! below them.

use super::TractWidening;
use super::encode::pl_is_zero_throughout;
use super::{
    FilterVerdict, HetSharedDifferences, MapqPool, PaddingBase, SampleCall, SampleColumn,
    SampleReadCounts, TractAnnotation, VcfRecord,
};
use crate::calling::genotype_table::{GenotypeIdx, GenotypeTable};
use crate::calling::quality::artifact_correction::ArtifactPenalties;
use crate::calling::{LocusInference, SampleGenotypeCall};
use crate::locus_generation::{FlankDeletion, LocusKind};
use crate::read_phase::record_reads::RecordReadAlleles;
use crate::region_typing::run_parse::parse_into_runs;
use crate::types::{AlleleId, Genotype, GenotypeRows, Phred};
use crate::types::{GenomeRegion, Position};
use crate::window_coverage::WindowCoverage;

/// **What one sample showed at a locus, once the locus itself is gone.**
///
/// Summed in the worker while the merge's `SampleSupport` is still in hand — the counts cannot
/// be recovered afterwards, which is why they travel rather than being re-derived.
///
/// **Comparing two of these compares the window by bit pattern**, which is
/// [`WindowCoverage`]'s own `PartialEq` and not the float `==` a reader might expect: it is what
/// makes two absent windows — two pairs of `NaN`s — equal, and what would report a correct run as
/// disagreeing at every window the position floor silenced if it were `==` instead.
///
/// **`Eq` is gone from the derive** only because a derive cannot reach past a field whose type
/// withholds it, and `WindowCoverage` withholds it deliberately: bitwise equality separates `+0.0`
/// from `-0.0`, which is what comparing two runs wants and what a lookup key must not have. It was
/// dead weight here in any case — nothing in the tree compares two of these, and
/// [`LocusEvidenceForOutput`], the only type that holds them, never derived `Eq` either.
#[derive(Clone, PartialEq, Debug)]
pub struct SampleEvidenceForOutput {
    /// Reads whose complete observation matched each allele of the locus's table, in allele
    /// order, reference first. Becomes `AD`.
    pub allele_reads: Vec<u32>,
    /// Reads this sample observed that no *written* allele explains: a dropped candidate's
    /// reads, and partial observations. Becomes `DP − ΣAD`.
    pub reads_no_written_allele_explains: u32,
    /// This sample's read depth and GC over the 500-base window centred on the locus's first
    /// base (`doc/devel/ng/spec/window_coverage.md` §3.5), **or an absent pair where it has no
    /// usable window there**.
    ///
    /// **Dense over the run's samples, where the merge's is over the covering ones**: a sample
    /// that covered nothing at this locus has a row here and no entry there, and both say the
    /// same thing about its window — that there is none. It reaches no VCF field today; the
    /// hidden-duplication filter is what reads it.
    pub window_coverage: WindowCoverage,
    /// **Each written allele's shared differences in this sample** — `(written allele,
    /// positions)`, from the merge's
    /// [`SampleSupport::shared_differences`](crate::cohort_observation::SampleSupport::shared_differences)
    /// renumbered as the locus's table numbers its alleles (`allele` is the written allele),
    /// with each pair's mask. Empty at most loci.
    pub shared_differences: Vec<crate::cohort_observation::AlleleSharedDifferences>,
}

/// **Everything a record needs that the called locus does not already carry.**
///
/// Parallel to the locus's allele table where it says so, and checked against it by
/// [`assemble_record`] before anything is built.
#[derive(Clone, PartialEq, Debug)]
pub struct LocusEvidenceForOutput {
    /// One entry per sample of the run, in the run's sample order — the same order
    /// [`LocusInference::per_sample`] is in.
    pub samples: Vec<SampleEvidenceForOutput>,
    /// Cohort-pooled mapping qualities, one per allele, reference first.
    pub allele_mapq: Vec<MapqPool>,
    /// The reference base beside the span, resolved where the reference was still open —
    /// `Some` exactly when some allele of the locus is empty (spec §5). [`assemble_record`] drops
    /// it again when the only empty allele is an alternative no sample calls.
    pub padding_base: Option<PaddingBase>,
    /// The reference base just before a repeat tract's left flank — `None` at a SNP or indel,
    /// and where the flank starts at the contig's first base. A record widened over the whole
    /// left flank is padded with it when an allele comes out empty (§5.8 of
    /// `str_edge_deletion_alleles.md`), as no base the locus holds lies before the widened span.
    pub base_before_left_flank: Option<u8>,
    /// The site quality **after** the artifact correction, and the two penalties it subtracted.
    ///
    /// **Not read off the locus**, whose own quality field is the uncorrected baseline and which
    /// nothing between the worker and the correction stage may read
    /// (`doc/devel/ng/spec/calling_quality.md` §3.5).
    pub corrected_site_quality: Phred,
    /// What the two artifact tests took off, or `None` where they did not run.
    pub artifact_penalties: Option<ArtifactPenalties>,
    /// The tract's motif, at a repeat tract — `None` at a SNP or indel.
    ///
    /// Read off the called locus's candidate table, where selection stamped the locus kind and
    /// its motif (or, at an STR bundle, each run's motif): see
    /// `run::records`, which fills this field.
    pub repeat_tract: Option<TractAnnotation>,
    /// The filter this locus is written on.
    ///
    /// **The emission steps' decision, not this module's** — it is a parameter for that reason.
    /// A locus whose loop did not converge is the one verdict derivable from the locus itself,
    /// and [`assemble_record`] checks the two agree rather than choosing between them.
    pub filter: FilterVerdict,
}

/// **Turn a called locus into the record the file will state.**
///
/// The mapper of the output stream. Every rule it applies is settled design; only the shape of
/// what it is handed is provisional (see the module note).
///
/// `read_alleles` is **which allele each of every sample's reads showed**, in the candidate
/// table's numbering (read phase spec §2.3, step 1). It is an argument, not a field of the
/// evidence, so a driver that builds a record must say what reads it carries: it is renumbered
/// with the alternatives this drops and put on the record.
///
/// # Panics
///
/// When the evidence does not describe this locus: a sample list of a different length than the
/// locus's calls, a per-allele vector of the wrong width, or a filter that says the loop
/// converged when it did not. All three are wiring defects between two things the same worker
/// built, which is [`VcfRecord::new`]'s reasoning and the same choice.
#[must_use]
pub fn assemble_record(
    locus: &LocusInference,
    evidence: LocusEvidenceForOutput,
    read_alleles: RecordReadAlleles,
) -> VcfRecord {
    assert_eq!(
        evidence.samples.len(),
        locus.per_sample.len(),
        "the evidence carries {} samples and the locus was called on {}: both are the run's \
         sample order, so two lengths mean they were gathered over different cohorts",
        evidence.samples.len(),
        locus.per_sample.len()
    );
    let converged_filter = evidence.filter != FilterVerdict::EmDidNotConverge;
    assert_eq!(
        converged_filter,
        locus.converged,
        "the locus {} and its filter says {}: the loop's own answer is what that verdict \
         states, so the two disagreeing means one of them was set by hand",
        if locus.converged {
            "converged"
        } else {
            "did not converge"
        },
        evidence.filter.as_str()
    );

    let alleles: Vec<Box<[u8]>> = locus
        .alleles()
        .iter()
        .map(|bases| bases.to_vec().into_boxed_slice())
        .collect();

    // **Read before any alternative is dropped**, while the genotypes and the evidence still
    // number alleles the same way.
    let written = written_genotypes(locus);
    let het_shared_differences = het_shared_differences_of(&written, &evidence.samples);

    let sample_columns: Vec<SampleColumn> = locus
        .per_sample
        .iter()
        .zip(&written)
        .zip(evidence.samples)
        .map(|((call, genotype), sample)| SampleColumn {
            call: written_call(call, *genotype),
            read_counts: SampleReadCounts::new(
                sample.allele_reads,
                sample.reads_no_written_allele_explains,
            ),
            genotype_rows: written_rows(call),
        })
        .collect();

    let mut expected_copies = locus.cohort_expected_copies().copies().to_vec();
    let mut read_alleles = read_alleles;
    let mut allele_mapq = evidence.allele_mapq;
    let mut alleles = alleles;
    let mut sample_columns = sample_columns;
    let mut flank_deletions: Vec<FlankDeletion> = (0..alleles.len())
        .map(|index| locus.alleles().flank_deletion(index))
        .collect();
    drop_alternatives_no_sample_calls(
        &mut alleles,
        &mut expected_copies,
        &mut allele_mapq,
        &mut sample_columns,
        &mut flank_deletions,
        &mut read_alleles,
    );
    let mut region = locus.region;
    let mut repeat_tract = evidence.repeat_tract;
    let mut padding_base = evidence.padding_base;
    // **An STR bundle's run counts are read off the alleles the record keeps**, before any
    // widening adds flank bases to them: each is parsed against the bundle's reference runs, the
    // reference allele being the reference hull (`str_bundle_loci.md` §7.1, §7.5).
    if let LocusKind::SsrBundle(detail) = locus.alleles().kind() {
        let parses: Vec<_> = alleles
            .iter()
            .map(|allele| parse_into_runs(allele, &alleles[0], &detail.runs))
            .collect();
        let counts = parses
            .iter()
            .map(|parse| parse.copies().collect())
            .collect();
        repeat_tract = repeat_tract.map(|tract| tract.with_run_counts_of_alleles(counts));
        // **Where the window's flank bases end**: before the first run and after the last, over
        // the reference hull — the cut candidate selection makes (`str_bundle_loci.md` §7.2) — and
        // which alleles' runs the parse placed exactly between the two cuts.
        if let (Some(first), Some(last)) = (detail.runs.first(), detail.runs.last())
            && let (Ok(left), Some(right)) = (
                u16::try_from(first.offset()),
                (alleles[0].len() as u64)
                    .checked_sub(last.end())
                    .and_then(|right| u16::try_from(right).ok()),
            )
        {
            let cuts_cleanly = alleles
                .iter()
                .zip(&parses)
                .map(
                    |(allele, parse)| match (parse.runs().first(), parse.runs().last()) {
                        (Some(first_run), Some(last_run)) => {
                            first_run.start as usize == usize::from(left)
                                && allele.len().checked_sub(last_run.end as usize)
                                    == Some(usize::from(right))
                        }
                        _ => false,
                    },
                )
                .collect();
            repeat_tract = repeat_tract.map(|tract| {
                tract.with_window_flanks(crate::vcf::WindowFlanks {
                    left,
                    right,
                    cuts_cleanly,
                })
            });
        }
    }
    let flanks = match locus.alleles().kind() {
        LocusKind::Ssr(detail) => Some((&*detail.left_flank, &*detail.right_flank)),
        LocusKind::SsrBundle(detail) => Some((&*detail.left_flank, &*detail.right_flank)),
        LocusKind::Generic => None,
    };
    if let Some(flanks) = flanks
        && let Some(widened) = WidenedTract::over(
            &alleles,
            &flank_deletions,
            flanks,
            evidence.base_before_left_flank,
        )
    {
        region = GenomeRegion {
            contig: region.contig,
            start: Position(region.start.get() - widened.left as u64),
            end: Position(region.end.get() + widened.right as u64),
        };
        repeat_tract = repeat_tract.map(|tract| {
            tract.widened(TractWidening {
                left: u16::try_from(widened.left).expect("a flank holds fewer than 65,536 bases"),
                right: u16::try_from(widened.right).expect("a flank holds fewer than 65,536 bases"),
                flank_bases_per_allele: widened.flank_bases_per_allele,
                reach_per_allele: widened.reach_per_allele,
                base_before: widened.base_before,
            })
        });
        padding_base = widened.padding_base;
        alleles = widened.alleles;
    }
    // **The padding base was resolved over the whole candidate table, and the drop above can
    // take away the only empty allele** — a deletion that survived selection but that no sample
    // is called carrying. A record with no empty allele is written without padding (spec §5),
    // so the base goes with the allele that needed it. The drop removes alleles and never
    // shortens one, so it cannot make a padding base necessary where there was none.
    let padding_base = padding_base.filter(|_| alleles.iter().any(|allele| allele.is_empty()));

    let mut record = VcfRecord::new(
        region,
        alleles,
        expected_copies,
        sample_columns,
        allele_mapq,
        padding_base,
        evidence.corrected_site_quality,
        evidence.artifact_penalties,
        evidence.filter,
        repeat_tract,
    );
    record.replace_read_alleles(read_alleles);
    record.replace_het_shared_differences(het_shared_differences);
    record
}

/// **An STR record's alleles respelled over a reference widened into its flanks**
/// (`str_edge_deletion_alleles.md` §5.8) — `None` when no allele reaches into a flank, and the
/// record is written over the tract as before.
struct WidenedTract {
    /// Flank bases added before the tract, and after it.
    left: usize,
    right: usize,
    /// Every allele over the widened reference, the reference first.
    alleles: Vec<Box<[u8]>>,
    /// How many flank bases each allele was given around its spelling, for `REPCN`.
    flank_bases_per_allele: Vec<u16>,
    /// Each allele's reach into the left and the right flank, as the generic path places it.
    reach_per_allele: Vec<(u8, u8)>,
    /// The base before the widened record, for when an allele comes out empty — or the one
    /// after it, where the widened record starts at the contig's first base.
    padding_base: Option<PaddingBase>,
    /// The base before the widened record, whether or not an allele needs it: merging a generic
    /// record into this one in the gathering of the calls can make an allele empty.
    base_before: Option<u8>,
}

impl WidenedTract {
    /// Widen over each allele's reach into the flanks as the generic path would place it.
    ///
    /// **Right**: an allele's flank deletion's right count — its smallest form already places
    /// a deletion as far left as it goes on that side. **Left**: how many left-flank bases,
    /// counted back from the tract, lie at or after the first base the generic path shows as
    /// changed. The allele's sequence there is the left flank less its deleted bases, then its
    /// spelling, against the reference's left flank and tract. The generic path left-aligns
    /// every read, so a deletion starts as far left as its sequence allows: where the two
    /// sequences' shared ending runs out, less the deletion's length — or, for an allele that
    /// is not shorter, where they first differ. For a plain allele the reach is zero unless
    /// its deletion slides into the flank, as `AG` from `…CG|AGAG…` does.
    fn over(
        alleles: &[Box<[u8]>],
        flank_deletions: &[FlankDeletion],
        (left_flank, right_flank): (&[u8], &[u8]),
        base_before_left_flank: Option<u8>,
    ) -> Option<Self> {
        let flank = left_flank.len();
        let reference = &alleles[0];
        let reach_left = |bases: &[u8], deleted: FlankDeletion| -> usize {
            let kept = flank.saturating_sub(usize::from(deleted.left));
            let ours: Vec<u8> = left_flank[..kept].iter().chain(bases).copied().collect();
            // The reference over the same stretch: the allele also covers the right-flank bases
            // its extent takes there.
            let right_extent = usize::from(deleted.right).min(right_flank.len());
            let theirs: Vec<u8> = left_flank
                .iter()
                .chain(reference.iter())
                .chain(&right_flank[..right_extent])
                .copied()
                .collect();
            let first_difference = ours.iter().zip(&theirs).take_while(|(a, b)| a == b).count();
            let start = if ours.len() < theirs.len() {
                let shared_ending = ours
                    .iter()
                    .rev()
                    .zip(theirs.iter().rev())
                    .take_while(|(a, b)| a == b)
                    .count();
                first_difference.min(theirs.len() - shared_ending - (theirs.len() - ours.len()))
            } else {
                first_difference
            };
            flank.saturating_sub(start)
        };
        let reach_per_allele: Vec<(usize, usize)> = alleles
            .iter()
            .zip(flank_deletions)
            .enumerate()
            .map(|(index, (bases, deleted))| {
                if index == 0 {
                    (0, 0)
                } else {
                    (reach_left(bases, *deleted), usize::from(deleted.right))
                }
            })
            .collect();
        let left = reach_per_allele
            .iter()
            .map(|reach| reach.0)
            .max()
            .unwrap_or(0);
        let right = reach_per_allele
            .iter()
            .map(|reach| reach.1)
            .max()
            .unwrap_or(0);
        if left == 0 && right == 0 {
            return None;
        }
        // A reach past the flank the locus holds cannot be written over it; read measurement
        // records no such deletion, so this is a plain allele sliding the whole flank's length.
        if left > flank || right > right_flank.len() {
            return None;
        }
        let mut widened = Vec::with_capacity(alleles.len());
        let mut flank_bases_per_allele = Vec::with_capacity(alleles.len());
        for (bases, deleted) in alleles.iter().zip(flank_deletions) {
            let (cut_left, cut_right) = (usize::from(deleted.left), usize::from(deleted.right));
            let before = &left_flank[flank - left..flank - cut_left.min(left)];
            let after = &right_flank[cut_right.min(right)..right];
            let mut allele = Vec::with_capacity(before.len() + bases.len() + after.len());
            allele.extend_from_slice(before);
            allele.extend_from_slice(bases);
            allele.extend_from_slice(after);
            flank_bases_per_allele.push(
                u16::try_from(before.len() + after.len())
                    .expect("two flanks of a tract hold fewer than 65,536 bases"),
            );
            widened.push(allele.into_boxed_slice());
        }
        // An allele that comes out empty is padded with the base before the widened record:
        // the flank's own while it lasts, and the reference's beyond it where the reach spends
        // the whole flank. Only where nothing lies before — the flank starts at the contig's
        // first base — is it the base after the record (`vcf_output.md` §5). Taking the base
        // after it whenever the flank was spent wrote a right-padded record in the middle of a
        // contig, which `VcfRecord::new` refuses.
        let padding_base = if left < flank {
            Some(PaddingBase::Left(left_flank[flank - left - 1]))
        } else if let Some(base) = base_before_left_flank {
            Some(PaddingBase::Left(base))
        } else if right < right_flank.len() {
            Some(PaddingBase::Right(right_flank[right]))
        } else {
            None
        };
        if padding_base.is_none() && widened.iter().any(|allele| allele.is_empty()) {
            return None;
        }
        Some(Self {
            left,
            right,
            alleles: widened,
            flank_bases_per_allele,
            reach_per_allele: reach_per_allele
                .into_iter()
                .map(|(l, r)| {
                    (
                        u8::try_from(l).expect("a flank holds fewer than 256 bases"),
                        u8::try_from(r).expect("a flank holds fewer than 256 bases"),
                    )
                })
                .collect(),
            padding_base,
            base_before: match padding_base {
                Some(PaddingBase::Left(base)) => Some(base),
                _ => None,
            },
        })
    }
}

/// **Drop every alternative allele no sample's genotype names**, and renumber what is left.
///
/// # What it removes, and why it is not "alleles with no evidence"
///
/// A record's alternatives are the candidates the locus was *called over*, not the ones the
/// cohort turned out to carry. A candidate can survive selection on a couple of reads, take no
/// called copy in any sample, and still reach the file — measured on
/// `benchmarks/giab/per_sample` at 30×, 9 records of 2,290 carried one, and each such allele had
/// two reads behind it. **So the test cannot be "has no reads", and it cannot be applied where
/// the observations are made**: at that point nothing knows yet what will be called. It is
/// `AC == 0` — no genotype in the file names this allele — and it can only be asked once every
/// sample has been genotyped, which is here.
///
/// It is what freebayes does (its `MEANALT` says how many alternatives it saw at a site where it
/// reports one) and what `bcftools view --trim-alt-alleles` does to a file after the fact.
///
/// # The reads do not vanish; they move one column
///
/// A dropped allele's `AD` entry is added to that sample's `DP − ΣAD`, which ng already writes
/// and already documents as *reads no written allele explains*
/// ([`SampleReadCounts`]) — the column that already holds a
/// dropped candidate's reads and the partial observations. So the depth is conserved and lands
/// in the field whose meaning already covers it.
///
/// # When no sample names anything, nothing is dropped
///
/// **A refused locus writes every sample as a no-call** (spec §8), so no genotype names any
/// allele and this rule, applied literally, would empty the ALT column of a record whose whole
/// purpose is to say the caller could not decide. So when no genotype names any allele, the
/// record is left exactly as it was: the alternatives it carries are the only statement it has to
/// make.
///
/// A cohort genotyped homozygous-reference throughout is **not** covered by that guard: allele 0
/// is named, so this function would drop every alternative and leave a record with no ALT. That
/// record never reaches here, because
/// [`a_written_genotype_carries_an_alternative`](crate::run::records::a_written_genotype_carries_an_alternative)
/// keeps such a locus out of the file before its record is built. The same is true of a refused
/// locus, so the guard above is defensive.
///
/// # What is left alone
///
/// `QUAL`, the site's artifact penalties and the filter verdict were computed over the whole
/// candidate set and are **not** recomputed. That is the same choice `bcftools` makes, and the
/// honest reading of the field: the quality is the evidence the site was judged on, not a
/// property of the alleles that survived the judging.
///
/// **A sample's `GQ` is left alone too, although its `GP` is not** (owner decision B11,
/// 2026-11-30). `GP` is cut to the genotypes over the kept alleles and divided by what is left
/// ([`rows_over_kept_alleles`]); `GQ` keeps the value the loop computed over every genotype of
/// the alleles the locus was called over. So on a record that drops an alternative (9 records in
/// 2,290 on GIAB at 30×), a sample's `GQ` can be lower than its written `GP` implies: the
/// posterior the dropped genotypes held counts against the call in `GQ` and not in `GP`. That
/// is kept for the reason `QUAL` is: `GQ` is how sure the caller was of the genotype when it
/// chose it, among every candidate it weighed, and recomputing it from the trimmed `GP` would
/// state a confidence the caller never had. Of the two numbers it is the more cautious.
fn drop_alternatives_no_sample_calls(
    alleles: &mut Vec<Box<[u8]>>,
    expected_copies: &mut Vec<f64>,
    allele_mapq: &mut Vec<MapqPool>,
    sample_columns: &mut [SampleColumn],
    flank_deletions: &mut Vec<FlankDeletion>,
    read_alleles: &mut RecordReadAlleles,
) {
    let kept = alleles_the_genotypes_name(
        sample_columns
            .iter()
            .filter_map(|column| column.call.genotype()),
        alleles.len(),
    );
    if kept.iter().all(|k| *k) {
        return;
    }

    // Old index -> new index, built once and read by all four parallel arrays.
    let mut renumbered = vec![None; alleles.len()];
    let mut next = 0_usize;
    for (old, keep) in kept.iter().enumerate() {
        if *keep {
            renumbered[old] = Some(next);
            next += 1;
        }
    }

    for column in sample_columns.iter_mut() {
        let mut reads = Vec::with_capacity(next);
        let mut dropped_reads = 0_u32;
        for (old, count) in column.read_counts.allele_reads().iter().enumerate() {
            if kept[old] {
                reads.push(*count);
            } else {
                dropped_reads = dropped_reads.saturating_add(*count);
            }
        }
        let unexplained = column
            .read_counts
            .unexplained_reads()
            .saturating_add(dropped_reads);
        column.read_counts = SampleReadCounts::new(reads, unexplained);
        column.genotype_rows = column
            .genotype_rows
            .take()
            .map(|rows| rows_over_kept_alleles(&rows, &kept));
        if let SampleCall::Called { genotype, .. } = &mut column.call {
            let renamed: Vec<AlleleId> = genotype
                .alleles()
                .iter()
                .map(|allele| {
                    // PANIC-FREE: every allele a genotype names was marked kept above, so
                    // its slot in `renumbered` is `Some`.
                    let new = renumbered[usize::from(allele.get())]
                        .expect("a genotype's allele is kept by construction");
                    AlleleId(new as u16)
                })
                .collect();
            *genotype = Genotype::new(renamed);
        }
    }

    let mut old = 0_usize;
    alleles.retain(|_| {
        let keep = kept[old];
        old += 1;
        keep
    });
    let mut old = 0_usize;
    expected_copies.retain(|_| {
        let keep = kept[old];
        old += 1;
        keep
    });
    let mut old = 0_usize;
    allele_mapq.retain(|_| {
        let keep = kept[old];
        old += 1;
        keep
    });
    let mut old = 0_usize;
    flank_deletions.retain(|_| {
        let keep = kept[old];
        old += 1;
        keep
    });
    // A read allele on a dropped alternative goes with it (read phase spec §2.3, step 2).
    read_alleles.renumber(&renumbered);
}

/// Which of a locus's alleles its record keeps: the reference, and every alternative some written
/// genotype names — or all of them where no sample is written with a genotype (see
/// [`drop_alternatives_no_sample_calls`]).
fn alleles_the_genotypes_name<'a>(
    written_genotypes: impl Iterator<Item = &'a Genotype>,
    allele_count: usize,
) -> Vec<bool> {
    // The reference allele is never dropped: it is the bases the record's span spells, and
    // `VcfRecord::new` refuses a record without one.
    let mut kept = vec![false; allele_count];
    kept[0] = true;
    let mut any_named = false;
    for genotype in written_genotypes {
        for allele in genotype.alleles() {
            any_named = true;
            // PANIC-FREE: `VcfRecord::new` asserts the same bound on the record these genotypes
            // go into, and every one was built over this very allele table.
            kept[usize::from(allele.get())] = true;
        }
    }
    if !any_named {
        kept.fill(true);
    }
    kept
}

/// **The candidates a called locus's record writes**, as indices into its candidate table: the
/// record's allele `i` is the `i`-th of them.
#[must_use]
pub fn candidates_the_record_writes(locus: &LocusInference) -> Vec<usize> {
    let written = written_genotypes(locus);
    alleles_the_genotypes_name(written.into_iter().flatten(), locus.alleles().len())
        .into_iter()
        .enumerate()
        .filter_map(|(candidate, kept)| kept.then_some(candidate))
        .collect()
}

/// **A sample's rows over the alleles the record keeps**: only the genotypes whose alleles are all
/// written, in the order they had — which is the genotype table's order over the kept alleles,
/// because that enumeration orders genotypes by their alleles' indices and renumbering the kept
/// alleles keeps their order. The posteriors are divided by what is left so they sum to one; the
/// likelihoods need nothing, since `PL` is shifted to its best entry when it is written
/// (`vcf_output.md` §7.2).
fn rows_over_kept_alleles(rows: &GenotypeRows, kept: &[bool]) -> GenotypeRows {
    let genotypes = genotypes_over_kept_alleles(rows, kept);
    let log_likelihoods: Vec<f64> = genotypes
        .iter()
        .map(|&genotype| rows.log_likelihoods[genotype])
        .collect();
    let mut posteriors: Vec<f64> = genotypes
        .iter()
        .map(|&genotype| rows.posteriors[genotype])
        .collect();
    let left: f64 = posteriors.iter().sum();
    if left > 0.0 {
        for posterior in &mut posteriors {
            *posterior /= left;
        }
    }
    GenotypeRows {
        ploidy: rows.ploidy,
        log_likelihoods: log_likelihoods.into(),
        posteriors: posteriors.into(),
    }
}

/// Which entries of `rows` are genotypes whose alleles are all in `kept`, ascending.
fn genotypes_over_kept_alleles(rows: &GenotypeRows, kept: &[bool]) -> Vec<usize> {
    let table = GenotypeTable::build(rows.ploidy, kept.len());
    let view = table.view();
    assert_eq!(
        view.genotype_count(),
        rows.log_likelihoods.len(),
        "a sample's rows hold one entry a genotype of the alleles the locus was called over: \
         {} alleles at ploidy {} make {} genotypes and the rows hold {}",
        kept.len(),
        rows.ploidy.get(),
        view.genotype_count(),
        rows.log_likelihoods.len()
    );
    (0..view.genotype_count())
        .filter(|&genotype| {
            // PANIC-FREE: `genotype` ranges over the table's own count.
            view.allele_counts_of(GenotypeIdx(genotype as u32))
                .expect("an index below the genotype count names a genotype")
                .iter()
                .zip(kept)
                .all(|(&count, &keep)| count == 0 || keep)
        })
        .collect()
}

/// The rows a sample's `PL` and `GP` are written from: every called sample's, the ones whose
/// reads said nothing included (`vcf_output.md` §7.2) — a sample the candidate step set aside has
/// none.
fn written_rows(call: &SampleGenotypeCall) -> Option<GenotypeRows> {
    match call {
        SampleGenotypeCall::Called { genotype_rows, .. } => Some(genotype_rows.clone()),
        SampleGenotypeCall::Missing => None,
    }
}

/// **The heterozygous calls the shared-difference rule can judge, and what each one's variant
/// read pairs share** (`doc/devel/ng/spec/hidden_paralog_filter.md` §12).
///
/// `written` is each sample's written genotype, if any ([`written_genotypes`]). A sample counts
/// when its written genotype holds the reference and exactly one alternative, and
/// two or more of its reads show that alternative: below two read pairs nothing can be shared,
/// and the rule has no evidence either way.
fn het_shared_differences_of(
    written: &[Option<&Genotype>],
    samples: &[SampleEvidenceForOutput],
) -> HetSharedDifferences {
    let mut het = HetSharedDifferences::default();
    for (index, (genotype, sample)) in written.iter().zip(samples).enumerate() {
        let Some(genotype) = genotype else {
            continue;
        };
        let alleles = genotype.alleles();
        let mut alternatives = alleles.iter().filter(|allele| allele.0 != 0);
        let Some(alternative) = alternatives.next().map(|allele| usize::from(allele.0)) else {
            continue;
        };
        if alleles.iter().all(|allele| allele.0 != 0)
            || alternatives.any(|other| usize::from(other.0) != alternative)
            || sample.allele_reads.get(alternative).copied().unwrap_or(0) < 2
        {
            continue;
        }
        het.testable_samples += 1;
        if let Some(held) = sample
            .shared_differences
            .iter()
            .find(|held| held.allele == alternative)
        {
            // PANIC-FREE: a run's samples are counted in a `u32` everywhere downstream.
            let index = u32::try_from(index).expect("a run's samples are counted in a u32");
            het.samples.push((index, held.positions.clone()));
            het.pair_masks
                .push(held.pair_masks.clone().into_boxed_slice());
        }
    }
    het
}

/// **Each sample's written genotype, `None` where the file says `./.`** — the no-call rule of spec
/// §7.1, in one place.
///
/// Two routes to `./.`, and they are different facts about the sample:
///
/// - **the caller declined to invent a genotype** — candidate selection cut an allele this
///   sample's own reads had earned, so the locus is called over a set that cannot hold what it
///   carries ([`SampleGenotypeCall::Missing`]);
/// - **the sample's written `PL` is 0 for every genotype** — its reads do not tell the genotypes
///   apart by as much as the file can show, so the genotype the loop produced is the prior's (owner,
///   2027-01-02). A sample without reads is one such; a sample whose reads support no allele of the
///   record is another.
///
/// **The `PL` judged is the one written**: over the alleles the record keeps, which are those the
/// written genotypes name. So a no-call can take an alternative's last carrier, the alternative goes,
/// and another sample's `PL` over what is left may be all zeros in turn; the loop below repeats until
/// none is. It ends because each turn takes a genotype away, and a `PL` of zeros stays one over fewer
/// genotypes.
///
/// **Only what is written changes.** The sample's likelihoods entered the cohort's allele frequencies
/// and `QUAL` unless they were exactly equal
/// ([`reads_said_nothing`](crate::calling::quality::reads_said_nothing)).
#[must_use]
pub fn written_genotypes(locus: &LocusInference) -> Vec<Option<&Genotype>> {
    let rows_of = |sample: usize| match &locus.per_sample[sample] {
        SampleGenotypeCall::Called { genotype_rows, .. } => Some(genotype_rows),
        SampleGenotypeCall::Missing => None,
    };
    let mut written: Vec<Option<&Genotype>> = locus
        .per_sample
        .iter()
        .map(|call| match call {
            SampleGenotypeCall::Called {
                genotype,
                genotype_rows,
                ..
            } => (!pl_is_zero_throughout(genotype_rows.log_likelihoods.iter().copied()))
                .then_some(genotype),
            SampleGenotypeCall::Missing => None,
        })
        .collect();
    loop {
        let kept =
            alleles_the_genotypes_name(written.iter().copied().flatten(), locus.alleles().len());
        // Nothing dropped, or every alternative, which leaves a locus that is not written.
        if kept.iter().all(|keep| *keep) || !kept[1..].contains(&true) {
            return written;
        }
        // Every sample of a run has one ploidy, so one list of genotypes serves them all.
        let mut genotypes_kept: Option<Vec<usize>> = None;
        let mut took_one_away = false;
        for (sample, genotype) in written.iter_mut().enumerate() {
            let (Some(_), Some(rows)) = (&genotype, rows_of(sample)) else {
                continue;
            };
            let genotypes =
                genotypes_kept.get_or_insert_with(|| genotypes_over_kept_alleles(rows, &kept));
            if pl_is_zero_throughout(genotypes.iter().map(|&at| rows.log_likelihoods[at])) {
                *genotype = None;
                took_one_away = true;
            }
        }
        if !took_one_away {
            return written;
        }
    }
}

/// What the file says a sample is: `genotype`, its entry of [`written_genotypes`], with the quality
/// the loop gave it, or `./.`.
fn written_call(call: &SampleGenotypeCall, genotype: Option<&Genotype>) -> SampleCall {
    match (call, genotype) {
        (
            SampleGenotypeCall::Called {
                genotype_quality, ..
            },
            Some(genotype),
        ) => SampleCall::Called {
            genotype: genotype.clone(),
            genotype_quality: *genotype_quality,
        },
        _ => SampleCall::NoCall,
    }
}

#[cfg(test)]
mod tests;
