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
//! **The read's end.** A base is not counted if any of its read's *other* differences lies in the
//! last [`READ_END_BASES`] (10) bases the sequencer read ([`ReadDifferences::at_read_end`]). As
//! with the limit of 2, the base itself is left out, so whether it is a misread does not decide
//! whether it is counted: a misread in the last bases of an otherwise clean read is counted at its
//! own position, and the rule removes no misreads selectively. Those are the 10 bases
//! next to the end of the alignment, soft clips excluded, at the end read last: the right end of a
//! forward-strand read, the left end of a reverse-strand one. An insertion is there if any of its
//! bases is; a deletion, if the read base on either side of it is.
//!
//! **Not the misplacement test's comparison.** The walk already compares each read with the
//! reference (`MisplacementLookahead::compare`, `src/read/misplacement.rs`), but keeps mismatches
//! at quality 20 or more and leaves insertions and deletions out on purpose: an indel in a tandem
//! repeat is a common misread of a correctly placed read. The recalibration uses this rule instead
//! because it is the one that was measured (spec §2.3).

use super::{MIN_DIFFERENCE_QUALITY, READ_END_BASES};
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

/// A read's differences from the reference, as the count needs them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadDifferences {
    /// Mismatches at quality 30 or more, plus one for each insertion and each deletion.
    pub count: u32,
    /// How many of them lie in the last [`READ_END_BASES`] aligned bases the sequencer read
    /// ([`read_end_offsets`]).
    pub at_read_end: u32,
}

/// The differences `read` has from the reference (see the module documentation).
///
/// `reference` holds the reference bases from the read's `alignment_start` on: `reference[0]` is
/// the base at `alignment_start`, and it must reach the read's `alignment_end` (checked in debug
/// builds): a shorter slice would leave the read's last differences uncounted. A malformed read
/// whose bases run past its alignment loses only the bases with no reference to compare.
#[must_use]
pub fn count_read_differences(read: &PreparedRead, reference: &[u8]) -> ReadDifferences {
    debug_assert!(
        reference.len() as u64 > u64::from(read.alignment_end.saturating_sub(read.alignment_start)),
        "the reference slice must cover the read's alignment"
    );
    let read_end = read_end_offsets(read);
    let at_read_end = |offset: usize| read_end.contains(&offset);
    let mut differences = ReadDifferences {
        count: 0,
        at_read_end: 0,
    };
    let mut add = |at_read_end: bool| {
        differences.count += 1;
        differences.at_read_end += u32::from(at_read_end);
    };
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
                        add(at_read_end(read_offset + at));
                    }
                }
                read_offset += len;
                reference_offset += len;
            }
            CigarOp::Insertion(len) => {
                let len = len as usize;
                add((read_offset..read_offset + len).any(at_read_end));
                read_offset += len;
            }
            CigarOp::Deletion(len) => {
                // Between the read's bases at `read_offset - 1` and `read_offset`: at the end if
                // either of them is.
                add(at_read_end(read_offset) || read_offset.checked_sub(1).is_some_and(at_read_end));
                reference_offset += len as usize;
            }
            CigarOp::SoftClip(len) => read_offset += len as usize,
            CigarOp::Skip(len) => reference_offset += len as usize,
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
    }
    differences
}

/// The read offsets (positions in `read.seq`) of the last [`READ_END_BASES`] bases the sequencer
/// read, soft clips excluded: the highest offsets of a forward-strand read, the lowest of a
/// reverse-strand one, whose sequence is stored reverse-complemented. Empty for a read with no
/// bases outside its soft clips.
#[must_use]
pub fn read_end_offsets(read: &PreparedRead) -> std::ops::Range<usize> {
    let clipped = |op: &CigarOp| match *op {
        CigarOp::SoftClip(len) => Some(len as usize),
        _ => None,
    };
    let not_hard_clip = |op: &&CigarOp| !matches!(op, CigarOp::HardClip(_));
    let leading = read
        .cigar
        .iter()
        .find(not_hard_clip)
        .and_then(clipped)
        .unwrap_or(0);
    let trailing = read
        .cigar
        .iter()
        .rev()
        .find(not_hard_clip)
        .and_then(clipped)
        .unwrap_or(0);
    let first = leading;
    let end = read.seq.len().saturating_sub(trailing);
    if end <= first {
        return 0..0;
    }
    if read.is_reverse_strand {
        first..end.min(first + READ_END_BASES)
    } else {
        end.saturating_sub(READ_END_BASES).max(first)..end
    }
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
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            shift_lowered: Vec::new(),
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
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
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
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
    }

    #[test]
    fn three_high_quality_mismatches_count_three() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[3, 10, 20]);
        assert_eq!(count_read_differences(&read, REFERENCE).count, 3);
    }

    #[test]
    fn mismatches_below_quality_30_do_not_count() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[2, 5, 8, 11, 14]);
        for at in [2, 5, 8, 11, 14] {
            read.bq_baq[at] = 29;
        }
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
        // One of them at quality 30 is the threshold itself.
        read.bq_baq[5] = 30;
        assert_eq!(count_read_differences(&read, REFERENCE).count, 1);
    }

    #[test]
    fn a_deletion_or_an_insertion_counts_once_whatever_its_length() {
        let deletion = read(
            vec![CigarOp::Match(10), CigarOp::Deletion(3), CigarOp::Match(10)],
            36,
        );
        assert_eq!(count_read_differences(&deletion, REFERENCE).count, 1);
        let insertion = read(
            vec![
                CigarOp::Match(10),
                CigarOp::Insertion(4),
                CigarOp::Match(10),
            ],
            36,
        );
        assert_eq!(count_read_differences(&insertion, REFERENCE).count, 1);
    }

    #[test]
    fn bases_after_a_deletion_are_compared_against_the_reference_past_it() {
        // If the deletion did not advance the reference, every base after it would be shifted
        // by 3 and mismatch.
        let mut read = read(
            vec![CigarOp::Match(10), CigarOp::Deletion(3), CigarOp::Match(10)],
            36,
        );
        assert_eq!(count_read_differences(&read, REFERENCE).count, 1);
        substitute(&mut read, &[15]);
        assert_eq!(count_read_differences(&read, REFERENCE).count, 2);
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
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
        read.seq[7] = b'N';
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
    }

    #[test]
    fn a_reference_base_that_is_not_acgt_is_not_compared() {
        let mut reference = REFERENCE.to_vec();
        reference[4] = b'N';
        let mut read = read(vec![CigarOp::Match(10)], 36);
        read.seq[4] = b'G';
        assert_eq!(count_read_differences(&read, &reference).count, 0);
    }

    #[test]
    fn lower_case_bases_compare_as_their_upper_case() {
        let mut read = read(vec![CigarOp::Match(10)], 36);
        read.seq[2] = b'g';
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
    }

    fn near_end(read: &PreparedRead) -> bool {
        count_read_differences(read, REFERENCE).at_read_end > 0
    }

    #[test]
    fn a_forward_read_s_end_is_its_last_10_bases() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[19]);
        assert!(!near_end(&read));
        let mut read_at_end = self::read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read_at_end, &[20]);
        assert!(near_end(&read_at_end));
    }

    #[test]
    fn a_reverse_read_s_end_is_its_first_10_bases() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        read.is_reverse_strand = true;
        let mut at_start = read.clone();
        substitute(&mut at_start, &[9]);
        assert!(near_end(&at_start));
        let mut past_it = read.clone();
        substitute(&mut past_it, &[10]);
        assert!(!near_end(&past_it));
        // The forward end of a reverse read is its start, where it is not looked at.
        substitute(&mut read, &[29]);
        assert!(!near_end(&read));
    }

    #[test]
    fn a_low_quality_mismatch_at_the_end_is_not_a_difference_there() {
        let mut read = read(vec![CigarOp::Match(30)], 36);
        substitute(&mut read, &[25]);
        read.bq_baq[25] = 29;
        assert!(!near_end(&read));
    }

    #[test]
    fn soft_clipped_bases_are_not_part_of_the_end() {
        // 30 aligned bases then 5 clipped: the end is offsets 20 to 29.
        let mut read = read(vec![CigarOp::Match(30), CigarOp::SoftClip(5)], 36);
        substitute(&mut read, &[22]);
        assert!(near_end(&read));
        let mut before = self::read(vec![CigarOp::Match(30), CigarOp::SoftClip(5)], 36);
        substitute(&mut before, &[19]);
        assert!(!near_end(&before));
    }

    #[test]
    fn an_indel_touching_the_end_is_at_the_end() {
        // Bases 0..20, a deletion, then bases 20..30: the base after the deletion is offset 20,
        // the first of the end.
        let deletion = read(
            vec![CigarOp::Match(20), CigarOp::Deletion(2), CigarOp::Match(10)],
            36,
        );
        assert!(near_end(&deletion));
        let earlier = read(
            vec![CigarOp::Match(19), CigarOp::Deletion(2), CigarOp::Match(11)],
            36,
        );
        assert!(!near_end(&earlier));
        // An insertion of offsets 18 to 21 reaches into the end (offsets 20 to 29 of 30).
        let insertion = read(
            vec![CigarOp::Match(18), CigarOp::Insertion(4), CigarOp::Match(8)],
            36,
        );
        assert!(near_end(&insertion));
    }

    #[test]
    fn a_read_of_10_bases_or_fewer_is_all_end() {
        let mut read = read(vec![CigarOp::Match(8)], 36);
        substitute(&mut read, &[0]);
        assert!(near_end(&read));
    }

    /// **An intron moves the reference on, not the read.** Thirty bases that match the reference
    /// either side of a skip of 3 have no difference.
    #[test]
    fn bases_after_a_skip_are_compared_with_the_reference_after_it() {
        let read = read(
            vec![CigarOp::Match(15), CigarOp::Skip(3), CigarOp::Match(15)],
            36,
        );
        assert_eq!(count_read_differences(&read, REFERENCE).count, 0);
    }

    /// **The read's end leaves out soft clips on either side, also beside a hard clip**: of 5
    /// clipped bases, 30 aligned ones and 4 clipped, the sequencer's last ten aligned bases are
    /// offsets 25 to 34 of a forward read and 5 to 14 of a reverse one.
    #[test]
    fn clips_of_both_kinds_are_left_out_of_both_ends() {
        let mut read = read(
            vec![
                CigarOp::HardClip(7),
                CigarOp::SoftClip(5),
                CigarOp::Match(30),
                CigarOp::SoftClip(4),
                CigarOp::HardClip(2),
            ],
            36,
        );
        assert_eq!(read_end_offsets(&read), 25..35);
        read.is_reverse_strand = true;
        assert_eq!(read_end_offsets(&read), 5..15);
    }
}
