//! **Base-quality recalibration**: for each read group, the misread rate actually measured at each
//! stated base quality, used in place of the rate the quality states.
//!
//! A sequencer writes a quality for every base, its statement of how likely the base is to be
//! wrong. The statements are not exact. Before a sample's psp is written, a first pass over part of
//! its alignments counts, for each read group and each stated quality, how many bases disagree with
//! the reference at positions where the sample shows no variant of its own. The count divided by
//! the bases read is the measured misread rate; the **recalibration table** maps each stated
//! quality to it. The *walk* — the pass over a sample's reads that builds its loci and writes its
//! psp — then charges each base the table's error.
//!
//! Four rules keep the count from mistaking something else for a misread:
//!
//! - a position is dropped where one non-reference base appears in two of the sample's reads and in
//!   at least a quarter of them — the sample's own variant, not a misread ([`position`]);
//! - a base is counted only if its read has at most 2 *other differences* from the reference:
//!   mismatches at quality 30 or more, and each insertion or deletion once. A read with more is most
//!   likely a paralogous copy mapped here, or contamination ([`read_differences`]);
//! - a read with any of those other differences in the last 10 bases it was read is not counted:
//!   that end holds adapter read-through the aligner left aligned, and the latest, worst cycles
//!   ([`read_differences`]). The base being counted is not one of its own other differences, so a
//!   read whose only difference is a misread in its last 10 bases still has that misread counted;
//! - a sample averaging fewer than 15 reads a position keeps its stated qualities: below that, its
//!   own heterozygous variants are too often seen in one read only, where the two-read rule cannot
//!   catch them ([`table`]).
//!
//! This module holds those rules as plain functions over plain data. The first pass that feeds them
//! from a sample's alignments, and the places the walk applies the table, are built on top.
//!
//! Design: `doc/devel/ng/spec/base_quality_recalibration.md` (§3.2 the count, §3.3 the table);
//! plan: `doc/devel/ng/impl_plan/base_quality_recalibration.md`.

pub mod first_pass;
pub mod position;
pub mod read_differences;
pub mod table;

pub use crate::read::quality_errors::{
    QUALITY_SLOTS, RUN_EXTENSION_CLASSES, RecalibrationTable, SampleQualityErrors,
    run_extension_class,
};
pub use first_pass::{FirstPassError, choose_blocks, measure_sample};
pub use position::{PositionRead, SampleTally, mate_pair_key, tally_position};
pub use read_differences::{ReadDifferences, count_read_differences, is_counted_difference};
pub use table::{
    QualityTally, ReadGroupRecalibration, RunClassMeasuredFrom, StatedQualitiesKept,
    quality_errors_of, recalibrate,
};

/// The most other differences a read may have for its bases to be counted (spec §1.1). Measured on
/// tomato: quality-36 mismatches per 100,000 bases are 17 to 26 on reads with 0 to 2 other
/// differences and 95 to 161 on reads with 5 or more (spec §2.3).
pub const MAX_OTHER_DIFFERENCES: u32 = 2;

/// The stated quality from which a mismatch counts as one of a read's other differences (spec
/// §1.1). Lower-quality mismatches are mostly genuine misreads; counting them would drop reads
/// together with their misreads and bias the rate low (spec §2.3).
pub const MIN_DIFFERENCE_QUALITY: u8 = 30;

/// How many bases at the end the sequencer read last make a read's *end*: a read with any of its
/// differences there is not counted at all (spec §1.1, owner 2026-12-09). When a DNA fragment is
/// shorter than the read, the read runs into the sequencing adapter at that end; the walk drops
/// those bases by the mate's position, but a read without a usable mate has only its alignment to
/// go by, and adapter bases the aligner kept show up there as differences. The last cycles are also
/// where misreads pile up, which this keeps from inflating the rate.
pub const READ_END_BASES: usize = 10;

/// The most reads a position contributes (spec §3.2, step 2). Above it, ordinary misreads at low
/// qualities would put the same wrong base in two reads at most positions and the two-read rule
/// would drop nearly every one; capping keeps the rule as it was measured, at 14 to 29 reads.
pub const MAX_READS_PER_POSITION: usize = 30;

/// The least share of a position's reads that must show one non-reference base for the position to
/// be dropped as the sample's own variant, besides showing it in two reads (spec §3.2, step 3;
/// owner, 2026-12-10). A heterozygous position shows its other base in about half its reads and
/// clears it at any depth; a misread that recurs at one spot, in 2 of 30 reads, is 7% of them and
/// stays in the count. Without it, the deeper the sample, the more such misreads the rule dropped:
/// on GIAB HG002 against its truth set, the measured rate at qualities 20 and up came out 0.2 to 0.4
/// Phred units too good from 15 to 300 reads a position; with it, within 0.07 (spec §2.7).
pub const MIN_VARIANT_SHARE_OF_READS: f64 = 0.25;

/// The mean reads a position, over the first pass's blocks, below which a sample keeps its stated
/// qualities (spec §3.3, step 1).
pub const MIN_MEAN_DEPTH: f64 = 15.0;

/// The counted mismatches a read group needs for a measured table; with fewer it keeps its stated
/// qualities (spec §3.3, step 2).
pub const MIN_GROUP_MISMATCHES: u64 = 100;

/// The largest error the table may raise a quality to: a base that is pure noise is wrong 3 times
/// in 4 (spec §3.3, step 6).
pub const MAX_RECALIBRATED_ERROR: f64 = 0.75;

#[cfg(test)]
mod tests {
    //! The rules together, from a read as the walk holds it to its read group's tally.

    use super::*;
    use crate::bam::alignment_input::CigarOp;
    use crate::read::{MateRole, PreparedRead};
    use crate::types::ReadGroupId;
    use std::sync::Arc;

    const REFERENCE: &[u8] = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";

    /// A read at position 1 with `cigar`, its aligned bases the reference's, quality 36, with a
    /// substitution at each read offset in `substitutions` at that substitution's quality.
    fn read(name: &str, cigar: Vec<CigarOp>, substitutions: &[(usize, u8)]) -> PreparedRead {
        let mut seq = Vec::new();
        let mut reference_offset = 0usize;
        for op in &cigar {
            match *op {
                CigarOp::Match(len) => {
                    let len = len as usize;
                    seq.extend_from_slice(&REFERENCE[reference_offset..reference_offset + len]);
                    reference_offset += len;
                }
                CigarOp::Insertion(len) => seq.extend(std::iter::repeat_n(b'A', len as usize)),
                CigarOp::Deletion(len) => reference_offset += len as usize,
                _ => unreachable!("not used here"),
            }
        }
        let mut qualities = vec![36; seq.len()];
        for &(at, quality) in substitutions {
            seq[at] = if seq[at] == b'A' { b'C' } else { b'A' };
            qualities[at] = quality;
        }
        PreparedRead {
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            shift_lowered: Vec::new(),
            chrom_id: 0,
            alignment_start: 1,
            alignment_end: reference_offset as u32,
            cigar,
            seq,
            bq_baq: qualities,
            mq_log_err: 0.0,
            mapq: 60,
            is_reverse_strand: false,
            qname: Arc::from(name),
            mate_role: MateRole::Solo,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            read_group: ReadGroupId(0),
        }
    }

    /// Tally each read's base at read offset 0 (reference position 1, an `A`), and return how
    /// many bases were counted at quality 36.
    fn counted_at_position_1(reads: &[PreparedRead]) -> u64 {
        let mut position_reads: Vec<PositionRead> = reads
            .iter()
            .map(|read| PositionRead {
                read_group: read.read_group,
                pair_key: mate_pair_key("rg", &read.qname),
                mate_role: read.mate_role,
                base: read.seq[0],
                quality: read.bq_baq[0],
                base_at_read_end: read_differences::read_end_offsets(read).contains(&0),
                read_differences: count_read_differences(read, REFERENCE),
                run_extension: None,
            })
            .collect();
        let mut tally = SampleTally::default();
        tally_position(1, REFERENCE[0], &mut position_reads, &mut tally);
        tally
            .read_groups
            .first()
            .map_or(0, |(_, group)| group.counted_bases[36])
    }

    #[test]
    fn three_high_quality_mismatches_exclude_a_read_and_five_low_quality_ones_do_not() {
        let three_high = read(
            "high",
            vec![CigarOp::Match(40)],
            &[(5, 36), (15, 30), (25, 40)],
        );
        let five_low = read(
            "low",
            vec![CigarOp::Match(40)],
            &[(5, 20), (10, 25), (15, 14), (20, 29), (25, 2)],
        );
        assert_eq!(counted_at_position_1(&[three_high]), 0);
        assert_eq!(counted_at_position_1(&[five_low]), 1);
    }

    #[test]
    fn one_high_quality_mismatch_in_the_last_10_bases_excludes_the_read() {
        // A 40-base forward read: offset 29 is outside its last 10 bases, offset 30 inside.
        let before_end = read("before", vec![CigarOp::Match(40)], &[(29, 36)]);
        let at_end = read("at_end", vec![CigarOp::Match(40)], &[(30, 36)]);
        assert_eq!(counted_at_position_1(&[before_end]), 1);
        assert_eq!(counted_at_position_1(&[at_end]), 0);
    }

    #[test]
    fn a_misread_among_the_last_10_bases_is_itself_counted() {
        // A reverse-strand read is read last at its left end, so position 1 is among its last
        // bases; its one difference is the base counted there, which is not another difference.
        let mut misread = read("misread", vec![CigarOp::Match(40)], &[(0, 36)]);
        misread.is_reverse_strand = true;
        assert_eq!(counted_at_position_1(&[misread]), 1);
    }

    #[test]
    fn a_three_base_deletion_is_one_difference() {
        // A 3-base deletion and one high-quality mismatch: 2 other differences, counted. A second
        // deletion makes 3, not counted. Every difference is outside the reads' last 10 bases.
        let one_deletion = read(
            "one",
            vec![CigarOp::Match(10), CigarOp::Deletion(3), CigarOp::Match(30)],
            &[(20, 36)],
        );
        let two_deletions = read(
            "two",
            vec![
                CigarOp::Match(10),
                CigarOp::Deletion(3),
                CigarOp::Match(10),
                CigarOp::Deletion(3),
                CigarOp::Match(20),
            ],
            &[(25, 36)],
        );
        assert_eq!(counted_at_position_1(&[one_deletion]), 1);
        assert_eq!(counted_at_position_1(&[two_deletions]), 0);
    }
}
