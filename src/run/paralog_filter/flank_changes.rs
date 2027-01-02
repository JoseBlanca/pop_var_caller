//! **A window record's flank changes, written as records of their own when the filter drops the
//! window record.**
//!
//! Since fix A an STR record covers its repeat and up to six flank bases on each side — its
//! *window* — so a SNP in those flank bases is written inside the STR record's alleles rather than
//! as a record of its own. The hidden-duplication filter judges a record as a whole. Where the
//! repeat's read split looks like a collapsed duplication, the filter drops the window record and
//! a well-supported flank SNP goes with it, although the SNP's own reads, judged alone, would not
//! be flagged: on 63 tomato accessions it dropped 11 window records carrying such SNPs, at six of
//! which `main` drops its own repeat record too but keeps the SNP, a record of its own there
//! (`two_alignments_fix_a_flank_candidates_2026-12-01.md` §4.2).
//!
//! **What this does.** For a window record, pass one also parks, beside it, its flank changes as
//! one record a side — what the SNP/indel path would have written there — and pass two scores
//! them on their own reads. Pass three writes them **only where the window record is flagged**,
//! and then judges each on its own score. A window record the filter keeps is written as before,
//! and its flank records are not written.
//!
//! **How a flank record is made from the window record.** Each allele's left flank is its first
//! `left` bases, its right flank its last `right` bases ([`WindowFlanks`]), the cut candidate
//! selection makes. The distinct flanks of one side are the flank record's alleles, the
//! reference's first, trimmed to the columns where some allele differs from the reference:
//!
//! - **reads** (`AD`, `DP`): the reads that hold that flank whole, crossing the window or
//!   stopping inside its repeat, by the bases they show there
//!   ([`TractAnnotation::flank_reads`](crate::vcf::TractAnnotation::flank_reads)) — the reads a
//!   SNP/indel record there would count, which is what lets the filter judge the change apart from
//!   the repeat. A read showing a flank no allele has counts in `DP` only. (A record carrying no
//!   such reads falls back on the window record's own counts: the reads of every window allele
//!   with that flank.) The pooled mapping quality of a flank allele is its window alleles' mean,
//!   over its new read count;
//! - **genotype**: each window allele the sample carries, replaced by its flank — `./.` where the
//!   sample's `PL` over the flank alleles is 0 for every genotype (`vcf_output.md` §7.1);
//! - **genotype likelihoods and posteriors** (`PL`, `GP`): each flank genotype takes the best
//!   likelihood and the summed posterior of the window genotypes that become it; the genotype
//!   quality is the called flank genotype's posterior on the Phred scale, capped at 99. A window
//!   genotype holding an allele with no flank (below) becomes no flank genotype: its posterior is
//!   left out, not shared out, so it never raises a quality, and a sample with more than 0.0005
//!   of its posterior there is written without `GP` and `PL`;
//! - **site quality**: the chance, from the window posteriors, that no sample carries a
//!   non-reference flank, as a Phred score — no higher than the window record's own. An allele
//!   with no flank counts as carrying none, so one such allele lowers the quality rather than
//!   zeroing it (before 2026-12-05 it set it to 0);
//! - **`FILTER`**: the window record's.
//!
//! **Left out**, so the flank record never says more than the window record does:
//!
//! - an allele whose runs the run parse did not place exactly between the two cuts (a base
//!   inserted or deleted in a flank): its first or last bases are not its flank. Its reads count
//!   in `DP` only, and a sample carrying it is not called in the flank record;
//! - a window record widened over generic records (`TractWidening`), whose alleles carry flank
//!   bases beyond the window's;
//! - **a right-flank change on the window's last base.** Its record would be written at the
//!   position where a deletion starting just past the window is written (on its padding base), and
//!   the writer refuses two SNP/indel records at one position.
//!
//! Only substitutions can come out: every allele's flank has the reference flank's length.

use std::collections::HashMap;

use crate::calling::allele_candidates::FlankReads;
use crate::calling::genotype_table::GenotypeTable;
use crate::calling::quality::{MAX_GENOTYPE_QUALITY, MAX_SITE_QUALITY};
use crate::types::{AlleleId, GenomeRegion, Genotype, GenotypeRows, Phred, Position};
use crate::vcf::encode::pl_is_zero_throughout;
use crate::vcf::{MapqPool, SampleCall, SampleColumn, SampleReadCounts, VcfRecord, WindowFlanks};

/// Which flank of the window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    Left,
    Right,
}

/// **The window record's flank changes as records of their own**, in position order: none, one
/// or two (left, right). Empty for a record that is not a window record, has no flank change any
/// sample is called carrying, or is left out (see the module's notes).
#[must_use]
pub fn flank_change_records(record: &VcfRecord) -> Vec<VcfRecord> {
    let Some(flanks) = record
        .repeat_tract()
        .and_then(|tract| tract.window_flanks())
    else {
        return Vec::new();
    };
    if record
        .repeat_tract()
        .is_some_and(|tract| tract.widening().is_some())
    {
        return Vec::new();
    }
    let (left, right) = (usize::from(flanks.left), usize::from(flanks.right));
    if left + right > record.reference().len()
        || flanks.cuts_cleanly.len() != record.alleles().len()
    {
        return Vec::new();
    }
    [Side::Left, Side::Right]
        .into_iter()
        .filter_map(|side| flank_record(record, flanks, side))
        .collect()
}

/// One side's flank of `allele`, or `None` where it cannot be cut there.
fn flank_of<'a>(
    allele: &'a [u8],
    cuts_cleanly: bool,
    flanks: &WindowFlanks,
    side: Side,
) -> Option<&'a [u8]> {
    let (left, right) = (usize::from(flanks.left), usize::from(flanks.right));
    if !cuts_cleanly || allele.len() < left + right {
        return None;
    }
    Some(match side {
        Side::Left => &allele[..left],
        Side::Right => &allele[allele.len() - right..],
    })
}

/// The flank record of one side, or `None` (see [`flank_change_records`]).
fn flank_record(record: &VcfRecord, flanks: &WindowFlanks, side: Side) -> Option<VcfRecord> {
    let width = match side {
        Side::Left => usize::from(flanks.left),
        Side::Right => usize::from(flanks.right),
    };
    if width == 0 {
        return None;
    }

    // The flank alleles, the reference's first, then each other flank in the order of the first
    // window allele showing it; and each window allele's flank allele, `None` where it has none.
    let mut flank_alleles: Vec<&[u8]> = Vec::new();
    let mut flank_of_allele: Vec<Option<usize>> = Vec::with_capacity(record.alleles().len());
    for (allele, &cuts_cleanly) in record.alleles().iter().zip(flanks.cuts_cleanly.iter()) {
        let index = flank_of(allele, cuts_cleanly, flanks, side).map(|flank| {
            flank_alleles
                .iter()
                .position(|known| *known == flank)
                .unwrap_or_else(|| {
                    flank_alleles.push(flank);
                    flank_alleles.len() - 1
                })
        });
        flank_of_allele.push(index);
    }
    // The reference always cuts cleanly, so it is flank allele 0 — unless the record is malformed.
    if flank_of_allele.first() != Some(&Some(0)) || flank_alleles.len() < 2 {
        return None;
    }

    // Trim to the columns where some flank allele differs from the reference's.
    let reference_flank = flank_alleles[0];
    let changed = |column: usize| {
        flank_alleles[1..]
            .iter()
            .any(|flank| flank[column] != reference_flank[column])
    };
    let first = (0..width).find(|&column| changed(column))?;
    let last = (0..width).rev().find(|&column| changed(column))?;
    let window = record.region();
    let side_start = match side {
        Side::Left => window.start.get(),
        Side::Right => window.end.get() + 1 - width as u64,
    };
    let start = side_start + first as u64;
    if side == Side::Right && start == window.end.get() {
        return None;
    }
    let region = GenomeRegion {
        contig: window.contig,
        start: Position(start),
        end: Position(side_start + last as u64),
    };
    let alleles: Vec<Box<[u8]>> = flank_alleles
        .iter()
        .map(|flank| flank[first..=last].to_vec().into_boxed_slice())
        .collect();
    let allele_count = alleles.len();

    let mut expected_copies = vec![0.0; allele_count];
    let mut window_mapq = vec![MapqPool::default(); allele_count];
    for (window_allele, flank) in flank_of_allele.iter().enumerate() {
        if let Some(flank) = *flank {
            expected_copies[flank] += record.expected_copies()[window_allele];
            window_mapq[flank].reads += record.allele_mapq()[window_allele].reads;
            window_mapq[flank].mapq_sum += record.allele_mapq()[window_allele].mapq_sum;
        }
    }

    // Each sample's reads over this flank, where the record carries them.
    let flank_reads = record
        .repeat_tract()
        .and_then(|tract| tract.flank_reads())
        .map(|by_sample| {
            let mut dense: Vec<Option<&FlankReads>> = vec![None; record.sample_columns().len()];
            for sample in by_sample {
                if let Some(slot) = dense.get_mut(sample.sample) {
                    *slot = Some(match side {
                        Side::Left => &sample.left,
                        Side::Right => &sample.right,
                    });
                }
            }
            dense
        });

    let mut log_no_carrier = 0.0_f64;
    let mut some_sample_carries_a_change = false;
    let sample_columns: Vec<SampleColumn> = record
        .sample_columns()
        .iter()
        .enumerate()
        .map(|(sample, column)| {
            let reads_over_the_flank = flank_reads.as_ref().map(|dense| dense[sample]);
            let (flank_column, log_probability_reference) = flank_column(
                column,
                &flank_of_allele,
                &flank_alleles,
                reads_over_the_flank,
            );
            log_no_carrier += log_probability_reference;
            if flank_column
                .call
                .genotype()
                .is_some_and(|genotype| genotype.alleles().iter().any(|id| id.get() != 0))
            {
                some_sample_carries_a_change = true;
            }
            flank_column
        })
        .collect();
    if !some_sample_carries_a_change {
        return None;
    }

    // The pooled mapping quality over the reads the flank record counts: its window alleles' mean
    // (the whole window's where they had no reads), so that `MQ` keeps its meaning and its pool
    // counts the reads `AD` does.
    let overall: MapqPool = window_mapq
        .iter()
        .fold(MapqPool::default(), |sum, pool| MapqPool {
            reads: sum.reads + pool.reads,
            mapq_sum: sum.mapq_sum + pool.mapq_sum,
        });
    let allele_mapq: Vec<MapqPool> = (0..allele_count)
        .map(|flank| {
            let reads: u64 = sample_columns
                .iter()
                .map(|column| u64::from(column.read_counts.allele_reads()[flank]))
                .sum();
            let source = if window_mapq[flank].reads > 0 {
                window_mapq[flank]
            } else {
                overall
            };
            let mean = if source.reads > 0 {
                source.mapq_sum as f64 / source.reads as f64
            } else {
                0.0
            };
            MapqPool {
                reads,
                mapq_sum: (mean * reads as f64).round() as u64,
            }
        })
        .collect();

    let site_quality = (-10.0 * log_no_carrier / std::f64::consts::LN_10)
        .clamp(0.0, f64::from(MAX_SITE_QUALITY)) as f32;
    let site_quality =
        Phred::try_new(site_quality.min(record.site_quality.get())).unwrap_or(Phred::ZERO);

    Some(VcfRecord::new(
        region,
        alleles,
        expected_copies,
        sample_columns,
        allele_mapq,
        None,
        site_quality,
        None,
        record.filter(),
        None,
    ))
}

/// One sample's column in the flank record, and the natural log of the chance its genotype holds
/// no non-reference flank (0 where the sample has no genotype rows).
fn flank_column(
    column: &SampleColumn,
    flank_of_allele: &[Option<usize>],
    flank_alleles: &[&[u8]],
    reads_over_the_flank: Option<Option<&FlankReads>>,
) -> (SampleColumn, f64) {
    let allele_count = flank_alleles.len();
    let mut allele_reads = vec![0_u32; allele_count];
    let unexplained = match reads_over_the_flank {
        // The reads that hold the flank, by the bases they show; a sample that covered nothing
        // here has none.
        Some(reads) => {
            let mut matched = 0_u32;
            for (flank, bases) in flank_alleles.iter().enumerate() {
                let count = reads.map_or(0, |reads| {
                    reads
                        .reads_by_bases
                        .binary_search_by(|(shown, _)| (**shown).cmp(*bases))
                        .map_or(0, |at| reads.reads_by_bases[at].1)
                });
                allele_reads[flank] = count;
                matched = matched.saturating_add(count);
            }
            reads.map_or(0, |reads| reads.covering.saturating_sub(matched))
        }
        // No such reads on the record: the window record's own counts.
        None => {
            let mut unexplained = column.read_counts.unexplained_reads();
            for (window_allele, &reads) in column.read_counts.allele_reads().iter().enumerate() {
                match flank_of_allele[window_allele] {
                    Some(flank) => allele_reads[flank] = allele_reads[flank].saturating_add(reads),
                    None => unexplained = unexplained.saturating_add(reads),
                }
            }
            unexplained
        }
    };

    let fold = column
        .genotype_rows
        .as_ref()
        .and_then(|rows| fold_onto_flanks(rows, flank_of_allele, allele_count));
    let log_probability_reference = fold.as_ref().map_or(0.0, |fold| {
        crate::float::ln(fold.no_carrier.max(f64::MIN_POSITIVE))
    });

    // A sample whose `PL` over the flank alleles is written 0 for every genotype is not called
    // (`vcf_output.md` §7.1), whatever it is over the window's.
    let genotype_rows_are_written =
        |fold: &FlankFold| fold.unclean_posterior <= UNCLEAN_POSTERIOR_GP_HIDES;
    let pl_is_zero = fold
        .as_ref()
        .filter(|fold| genotype_rows_are_written(fold))
        .is_some_and(|fold| pl_is_zero_throughout(fold.rows.log_likelihoods.iter().copied()));

    let call = match &column.call {
        SampleCall::Called { .. } if pl_is_zero => SampleCall::NoCall,
        SampleCall::Called {
            genotype,
            genotype_quality,
        } => {
            let flank_genotype: Option<Vec<AlleleId>> = genotype
                .alleles()
                .iter()
                .map(|id| {
                    flank_of_allele[usize::from(id.get())]
                        .and_then(|flank| u16::try_from(flank).ok())
                        .map(AlleleId)
                })
                .collect();
            match flank_genotype {
                Some(alleles) => {
                    let genotype = Genotype::new(alleles);
                    let genotype_quality = fold
                        .as_ref()
                        .and_then(|fold| quality_of(&fold.rows, &genotype, allele_count))
                        .unwrap_or(*genotype_quality);
                    SampleCall::Called {
                        genotype,
                        genotype_quality,
                    }
                }
                None => SampleCall::NoCall,
            }
        }
        SampleCall::NoCall => SampleCall::NoCall,
    };

    (
        SampleColumn {
            call,
            read_counts: SampleReadCounts::new(allele_reads, unexplained),
            genotype_rows: fold.filter(genotype_rows_are_written).map(|fold| fold.rows),
        },
        log_probability_reference,
    )
}

/// **Below this much posterior on genotypes holding an allele with no flank, a sample's `GP` and
/// `PL` are written**; above it they are left out. Such genotypes have no flank genotype to go
/// to — the allele's flank bases are unknown — so their share of each flank genotype's posterior
/// is unknown too. Below half of `GP`'s last written decimal (three places) no placement of that
/// share could change a written value by more than its rounding.
const UNCLEAN_POSTERIOR_GP_HIDES: f64 = 0.0005;

/// One sample's window genotype rows, folded onto the flank alleles.
struct FlankFold {
    /// Each flank genotype's best log-likelihood and summed posterior over the window genotypes
    /// that become it, counting only genotypes whose every allele has a flank. The posteriors sum
    /// to `1 − unclean_posterior`: they are not renormalised, so a called flank genotype's quality
    /// never counts the unknown share in its favour.
    rows: GenotypeRows,
    /// The posterior on window genotypes holding at least one allele with no flank.
    unclean_posterior: f64,
    /// **The chance this sample carries no non-reference flank**: the posterior on window
    /// genotypes whose every allele has the reference flank or no flank. An allele with no flank
    /// (an indel in a flank) is counted as not carrying this side's change, which is the cautious
    /// reading for `QUAL`: it can only lower the site quality.
    no_carrier: f64,
}

/// **The window genotype rows folded onto the flank alleles** (see [`FlankFold`]). `None` where
/// the rows do not match the window's genotype table.
fn fold_onto_flanks(
    rows: &GenotypeRows,
    flank_of_allele: &[Option<usize>],
    allele_count: usize,
) -> Option<FlankFold> {
    let window_table = GenotypeTable::build(rows.ploidy, flank_of_allele.len());
    let window = window_table.view();
    if rows.log_likelihoods.len() != window.genotype_count()
        || rows.posteriors.len() != window.genotype_count()
    {
        return None;
    }
    let flank_table = GenotypeTable::build(rows.ploidy, allele_count);
    let flank = flank_table.view();
    let flank_index: HashMap<&[u32], usize> = flank
        .genotype_allele_counts()
        .chunks_exact(allele_count)
        .enumerate()
        .map(|(index, counts)| (counts, index))
        .collect();

    let mut log_likelihoods = vec![f64::NEG_INFINITY; flank.genotype_count()];
    let mut posteriors = vec![0.0; flank.genotype_count()];
    let mut unclean_posterior = 0.0;
    let mut no_carrier = 0.0;
    let mut counts = vec![0_u32; allele_count];
    for (genotype, window_counts) in window
        .genotype_allele_counts()
        .chunks_exact(flank_of_allele.len())
        .enumerate()
    {
        let posterior = rows.posteriors[genotype];
        let carried = || {
            window_counts
                .iter()
                .zip(flank_of_allele)
                .filter(|&(&copies, _)| copies > 0)
                .map(|(_, flank)| *flank)
        };
        if carried().all(|flank| matches!(flank, None | Some(0))) {
            no_carrier += posterior;
        }
        if carried().any(|flank| flank.is_none()) {
            unclean_posterior += posterior;
            continue;
        }
        counts.iter_mut().for_each(|count| *count = 0);
        for (window_allele, &copies) in window_counts.iter().enumerate() {
            if let Some(flank) = flank_of_allele[window_allele] {
                counts[flank] += copies;
            }
        }
        let target = *flank_index.get(counts.as_slice())?;
        log_likelihoods[target] = log_likelihoods[target].max(rows.log_likelihoods[genotype]);
        posteriors[target] += posterior;
    }
    Some(FlankFold {
        rows: GenotypeRows {
            ploidy: rows.ploidy,
            log_likelihoods: log_likelihoods.into_boxed_slice(),
            posteriors: posteriors.into_boxed_slice(),
        },
        unclean_posterior,
        no_carrier,
    })
}

/// The genotype quality of `genotype` from the folded posteriors: `−10·log₁₀(1 − p)`, capped at
/// 99, as calling scores a call.
fn quality_of(rows: &GenotypeRows, genotype: &Genotype, allele_count: usize) -> Option<Phred> {
    let table = GenotypeTable::build(rows.ploidy, allele_count);
    let view = table.view();
    let mut counts = vec![0_u32; allele_count];
    for id in genotype.alleles() {
        *counts.get_mut(usize::from(id.get()))? += 1;
    }
    let index = view
        .genotype_allele_counts()
        .chunks_exact(allele_count)
        .position(|row| row == counts.as_slice())?;
    let probability = rows.posteriors.get(index)?.min(1.0 - f64::EPSILON);
    let quality = (-10.0 * crate::float::log10(1.0 - probability)) as f32;
    Phred::try_new(quality.clamp(0.0, MAX_GENOTYPE_QUALITY)).ok()
}

#[cfg(test)]
mod tests;
