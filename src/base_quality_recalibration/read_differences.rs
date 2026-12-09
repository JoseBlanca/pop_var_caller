//! **How many differences from the reference a read has**, by the rule the recalibration was
//! measured with (spec §1.1).
//!
//! A read with many high-quality differences is most likely a paralogous copy mapped here, or
//! contamination: its mismatches are not misreads. So a base is counted only if its read has at most
//! [`MAX_OTHER_DIFFERENCES`](super::MAX_OTHER_DIFFERENCES) *other* differences — the read's
//! differences not counting that base itself.
//!
//! What counts as one difference:
//!
//! - a mismatch whose stated quality is [`MIN_DIFFERENCE_QUALITY`] (30) or more;
//! - an insertion or a deletion, once each whatever its length.
//!
//! What does not: mismatches below quality 30, soft-clipped bases, an `N` in the read, positions
//! where the reference is not `A`, `C`, `G` or `T`, and skipped reference (`N` in the CIGAR, an
//! intron in a spliced alignment, which is not a difference of the read from the reference).
//!
//! **Not the misplacement test's comparison.** The walk already compares each read with the
//! reference (`MisplacementLookahead::compare`, `src/read/misplacement.rs`), but keeps mismatches
//! at quality 20 or more and leaves insertions and deletions out on purpose: an indel in a tandem
//! repeat is a common misread of a correctly placed read. The recalibration uses this rule instead
//! because it is the one that was measured (spec §2.3).

use super::MIN_DIFFERENCE_QUALITY;
use crate::bam::alignment_input::CigarOp;
use crate::read::PreparedRead;

/// A base's index, 0 to 3 for `A`, `C`, `G`, `T` in either case, or `None` for anything else.
pub(super) fn base_index(base: u8) -> Option<u8> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Whether one aligned base is one of its read's differences: a mismatch against an `A`, `C`, `G`
/// or `T` of the reference, at stated quality 30 or more.
///
/// Used twice: summed over a read by [`count_read_differences`], and at a position to take the
/// base itself out of its read's count, which leaves the base's *other* differences.
#[must_use]
pub fn is_counted_difference(read_base: u8, reference_base: u8, quality: u8) -> bool {
    match (base_index(read_base), base_index(reference_base)) {
        (Some(read), Some(reference)) => read != reference && quality >= MIN_DIFFERENCE_QUALITY,
        _ => false,
    }
}

/// The number of differences `read` has from the reference: its mismatches at quality 30 or more,
/// plus one for each insertion and each deletion (see the module documentation).
///
/// `reference` holds the reference bases from the read's `alignment_start` on: `reference[0]` is
/// the base at `alignment_start`. Bases past the end of `reference` or of the read are not
/// compared, so a short slice undercounts rather than panics.
#[must_use]
pub fn count_read_differences(read: &PreparedRead, reference: &[u8]) -> u32 {
    let mut differences = 0u32;
    let mut reference_offset = 0usize;
    let mut read_offset = 0usize;
    for op in &read.cigar {
        match *op {
            CigarOp::Match(len) | CigarOp::SeqMatch(len) | CigarOp::SeqMismatch(len) => {
                let len = len as usize;
                for at in 0..len {
                    let (Some(&base), Some(&quality), Some(&reference_base)) = (
                        read.seq.get(read_offset + at),
                        read.bq_baq.get(read_offset + at),
                        reference.get(reference_offset + at),
                    ) else {
                        continue;
                    };
                    if is_counted_difference(base, reference_base, quality) {
                        differences += 1;
                    }
                }
                read_offset += len;
                reference_offset += len;
            }
            CigarOp::Insertion(len) => {
                differences += 1;
                read_offset += len as usize;
            }
            CigarOp::Deletion(len) => {
                differences += 1;
                reference_offset += len as usize;
            }
            CigarOp::SoftClip(len) => read_offset += len as usize,
            CigarOp::Skip(len) => reference_offset += len as usize,
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
    }
    differences
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read::{MateRole, PLACEHOLDER_READ_GROUP};
    use std::sync::Arc;

    /// A 40-base reference, no two neighbours equal, so any substitution is visible.
    const REFERENCE: &[u8] = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";

    /// A read at position 1 with `cigar`, its bases taken from [`REFERENCE`] along the alignment
    /// (inserted and soft-clipped bases are `A`), at quality `quality` everywhere.
    fn read(cigar: Vec<CigarOp>, quality: u8) -> PreparedRead {
        let mut seq = Vec::new();
        let mut reference_offset = 0usize;
        for op in &cigar {
            match *op {
                CigarOp::Match(len) => {
                    let len = len as usize;
                    seq.extend_from_slice(&REFERENCE[reference_offset..reference_offset + len]);
                    reference_offset += len;
                }
                CigarOp::Insertion(len) | CigarOp::SoftClip(len) => {
                    seq.extend(std::iter::repeat_n(b'A', len as usize));
                }
                CigarOp::Deletion(len) | CigarOp::Skip(len) => reference_offset += len as usize,
                _ => {}
            }
        }
        let length = seq.len();
        PreparedRead {
            differences: Vec::new(),
            chrom_id: 0,
            alignment_start: 1,
            alignment_end: reference_offset as u32,
            cigar,
            seq,
            bq_baq: vec![quality; length],
            mq_log_err: 0.0,
            mapq: 60,
            is_reverse_strand: false,
            qname: Arc::from("read"),
            mate_role: MateRole::Solo,
            adaptor_boundary: None,
            read_group: PLACEHOLDER_READ_GROUP,
        }
    }

    /// Replace the bases at the given read offsets with a base the reference does not have there.
    fn substitute(read: &mut PreparedRead, offsets: &[usize]) {
        for &at in offsets {
            read.seq[at] = if read.seq[at] == b'A' { b'C' } else { b'A' };
        }
    }

    #[test]
    fn a_read_matching_the_reference_has_no_differences() {
        let read = read(vec![CigarOp::Match(30)], 36);
        assert_eq!(count_read_differences(&read, REFERENCE), 0);
    }

    #[test]
    fn three_high_quality_mismatches_count_three() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[3, 10, 20]);
        assert_eq!(count_read_differences(&read, REFERENCE), 3);
    }

    #[test]
    fn mismatches_below_quality_30_do_not_count() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[2, 5, 8, 11, 14]);
        for at in [2, 5, 8, 11, 14] {
            read.bq_baq[at] = 29;
        }
        assert_eq!(count_read_differences(&read, REFERENCE), 0);
        // One of them at quality 30 is the threshold itself.
        read.bq_baq[5] = 30;
        assert_eq!(count_read_differences(&read, REFERENCE), 1);
    }

    #[test]
    fn a_deletion_or_an_insertion_counts_once_whatever_its_length() {
        let deletion = read(
            vec![CigarOp::Match(10), CigarOp::Deletion(3), CigarOp::Match(10)],
            36,
        );
        assert_eq!(count_read_differences(&deletion, REFERENCE), 1);
        let insertion = read(
            vec![
                CigarOp::Match(10),
                CigarOp::Insertion(4),
                CigarOp::Match(10),
            ],
            36,
        );
        assert_eq!(count_read_differences(&insertion, REFERENCE), 1);
    }

    #[test]
    fn bases_after_a_deletion_are_compared_against_the_reference_past_it() {
        // If the deletion did not advance the reference, every base after it would be shifted
        // by 3 and mismatch.
        let mut read = read(
            vec![CigarOp::Match(10), CigarOp::Deletion(3), CigarOp::Match(10)],
            36,
        );
        assert_eq!(count_read_differences(&read, REFERENCE), 1);
        substitute(&mut read, &[15]);
        assert_eq!(count_read_differences(&read, REFERENCE), 2);
    }

    #[test]
    fn soft_clips_n_in_the_read_and_skipped_reference_do_not_count() {
        let mut read = read(
            vec![
                CigarOp::SoftClip(5),
                CigarOp::Match(10),
                CigarOp::Skip(4),
                CigarOp::Match(10),
            ],
            36,
        );
        // Soft-clipped bases are all `A`, mostly unlike the reference, and are not compared.
        assert_eq!(count_read_differences(&read, REFERENCE), 0);
        read.seq[7] = b'N';
        assert_eq!(count_read_differences(&read, REFERENCE), 0);
    }

    #[test]
    fn a_reference_base_that_is_not_acgt_is_not_compared() {
        let mut reference = REFERENCE.to_vec();
        reference[4] = b'N';
        let mut read = read(vec![CigarOp::Match(10)], 36);
        read.seq[4] = b'G';
        assert_eq!(count_read_differences(&read, &reference), 0);
    }

    #[test]
    fn lower_case_bases_compare_as_their_upper_case() {
        let mut read = read(vec![CigarOp::Match(10)], 36);
        read.seq[2] = b'g';
        assert_eq!(count_read_differences(&read, REFERENCE), 0);
    }
}
