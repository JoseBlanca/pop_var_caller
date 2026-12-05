//! **The soft-clipped bases of reads that stop inside a medium-indel locus, counted as evidence**
//! (`tmp/dv_gap/genome/REPORT.md` §4.2, §6 fix 2; measured in
//! `doc/devel/reports/reviews/dv_gap_partial_2026-12-04.md`, variant 5 there).
//!
//! # The problem
//!
//! A generic locus holding an insertion or deletion of ten bases or more is wide: it reaches over
//! every placement the indel could take, 30 to 40 bases at the sampled HG002 misses. A read
//! counts as a complete observation only if its alignment crosses every one of those positions.
//! A read that carries the indel near one of its ends rarely does: the mapper stops its alignment
//! inside the locus and soft-clips the bases that would have shown the indel. Such a read is a
//! partial observation, and over the bases its alignment kept it fits the reference and the indel
//! alike. So at a heterozygous 22-base duplication on HG002 (chr3:72,271,438) the call rests on 3
//! indel reads and 9 reference reads that crossed the locus, while 4 more reads carry the
//! duplication in their clipped bases.
//!
//! # The rule
//!
//! A locus qualifies when one of its alleles differs in length from the reference by at least
//! [`WalkerConfig::clipped_partials_min_indel_len`](super::WalkerConfig::clipped_partials_min_indel_len)
//! bases ([`DEFAULT_MIN_INDEL_LEN`]) and a read of this sample crossed the whole locus showing
//! that allele. The walk holds it until it is [`CLIP_REACH_LIMIT`] bases past it, and then looks
//! at two kinds of read again:
//!
//! - a read that is partial there, holding one border of the locus, with a soft clip on the side
//!   where it stopped: it keeps its witness and gains the bases its clip shows past the point it
//!   stopped at;
//! - a read whose alignment ends before the locus, or starts after it, whose soft clip reaches
//!   into it: it becomes a partial read holding the border its alignment is on.
//!
//! The bases are kept only when they fit, exactly, the reference or one of the locus's long
//! alleles laid against the reference beside the locus; otherwise the read stays as the walk
//! minted it. What the bases are worth is then the partial-read rule's to judge at calling
//! (`read_likelihoods.md` §5.3), so no allele is proposed, no read becomes complete, and
//! candidate selection, the allele depths and the artifact tests see what they saw before. The
//! psp format does not change.
//!
//! Four guards keep one molecule from counting twice and junk from counting at all:
//!
//! - **one read of a fragment.** Of the two mates of a fragment only one is extended, the one
//!   whose kept bases have the higher lowest quality; a read whose mate is already in the locus
//!   is not added from its clip;
//! - **the clip's own qualities.** A read's error is the worse of what the walk minted over its
//!   aligned bases and what its kept bases, clip included, carry, so a low-quality clip cannot
//!   speak at the quality of the bases beside it;
//! - **the clipped bases before the locus match the reference.** A read whose clip starts a few
//!   bases before the locus must show the reference there, or its bases are shifted;
//! - **the read cap.** A locus where the per-position read cap set reads aside gets no read from
//!   its clip alone, because the cap would have had to choose among those too.
//!
//! # Where it does nothing: one shallow sample, and shallow carriers in a cohort
//!
//! **The rule needs a read of this sample that crossed the whole locus showing the long allele.**
//! Each sample is walked alone, so the walk does not know the alleles other samples showed. At
//! about 3 reads a position that read is usually missing, and so is the gain: one more medium
//! indel in 8 Mb at one tomato accession at 3×. A shallow carrier in a deep cohort gets nothing
//! either, even when the allele is a candidate cohort-wide. Lifting this needs the walk to know
//! the cohort's candidate alleles, which a per-sample walk does not; it is future work.
//!
//! # Region edges
//!
//! The reads a locus is judged with do not depend on where the genome was cut into regions, as
//! long as no clip reaches further than [`CLIP_REACH_LIMIT`]: a locus near a region's end holds
//! the walk past the end until it is released (the region's halo supplies the reads beyond), and
//! the source is asked for [`CLIP_REACH_LIMIT`] bases before a region's start, whose reads ending
//! before it are kept only for their clips ([`WalkerState::admit_read`](super::genome_walk)).

use crate::bam::alignment_input::CigarOp;

use super::PreparedRead;

/// The smallest difference in length from the reference that makes a locus qualify: the size
/// class the HG002 report found under-supported (§4.2), not a fitted value. Below it a read that
/// crosses the indel usually crosses the locus too.
pub(crate) const DEFAULT_MIN_INDEL_LEN: u32 = 10;

/// Bases of reference beside the locus, beyond its longest allele, that a read's kept bases may
/// reach: what anchors a read's bases outside the locus.
pub(super) const WINDOW_MARGIN: u32 = 20;

/// **How far a soft clip is followed, in reference bases** — longer than any short read (Illumina
/// reads are at most 300 bases), so for them it is no limit at all.
///
/// Three things use it, and they must agree for the output not to depend on the region cut:
/// a qualifying locus is held until the walk is this far past its last base; a read whose
/// alignment ends this far or further before the locus, or starts this far or further after it,
/// is not added from its clip; and the source is asked for this many bases before each region's
/// start.
pub(crate) const CLIP_REACH_LIMIT: u32 = 300;

/// Which border of the locus a read holds.
///
/// `RightAnchored`: the read's alignment reaches the first base past the locus (`end`), and what
/// is wanted is every read base before that base: the bases the alignment placed inside the
/// locus and, before them, its left clip, each clip base laid on the position it would have had.
/// `LeftAnchored`: the mirror — every read base from the locus's first base (`pos`) on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Anchor {
    /// The read holds the reference after the locus and runs into it from the right.
    RightAnchored,
    /// The read holds the reference before the locus and runs into it from the left.
    LeftAnchored,
}

/// The bases a read shows inside the locus `[pos, end)` and beyond, from the border it holds; see
/// [`Anchor`]. Each read base is given a reference position — aligned bases their own, an
/// inserted base the position before it, a clipped base the position it would have had — and
/// bases past the read's adaptor boundary are dropped. At most `cap` bases, the ones nearest the
/// border.
pub(super) fn bases_from_border(
    read: &PreparedRead,
    anchor: Anchor,
    pos: u32,
    end: u32,
    cap: usize,
    bases: &mut Vec<u8>,
    quals: &mut Vec<u8>,
) {
    // Everything from (pos - far) to end - 1, or from pos to (end + far), with no window on the
    // far side beyond the read itself; the cap trims it afterwards.
    let far = 10_000u32;
    match anchor {
        Anchor::RightAnchored => {
            read_segment(read, pos.saturating_sub(far).max(1), end - 1, bases, quals);
            if bases.len() > cap {
                let cut = bases.len() - cap;
                bases.drain(..cut);
                quals.drain(..cut);
            }
        }
        Anchor::LeftAnchored => {
            read_segment(read, pos, end.saturating_add(far), bases, quals);
            bases.truncate(cap);
            quals.truncate(cap);
        }
    }
}

/// The soft clips at a read's two ends, in bases. A hard clip outside a soft clip (`3H4S8M`) is
/// looked through: it removed bases the record no longer has, and the soft clip inside it is
/// still the read's end.
pub(super) fn soft_clips(read: &PreparedRead) -> (u32, u32) {
    let soft = |op: &CigarOp| match op {
        CigarOp::SoftClip(n) => Some(*n),
        _ => None,
    };
    let not_hard = |op: &&CigarOp| !matches!(op, CigarOp::HardClip(_));
    let left = read.cigar.iter().find(not_hard).and_then(soft);
    let right = read.cigar.iter().rev().find(not_hard).and_then(soft);
    // A CIGAR that is one soft clip and nothing else is not two clips.
    let only_clip = read
        .cigar
        .iter()
        .filter(|op| !matches!(op, CigarOp::HardClip(_)))
        .count()
        == 1;
    (
        left.unwrap_or(0),
        if only_clip { 0 } else { right.unwrap_or(0) },
    )
}

/// Whether a read has a soft clip at either end — the only reads the rule can use, so the only
/// ones the walk keeps after they leave its active set.
pub(super) fn has_soft_clip(read: &PreparedRead) -> bool {
    soft_clips(read) != (0, 0)
}

/// The reference span a read's bases reach, its soft clips laid on as if aligned: 1-based,
/// inclusive.
pub(super) fn clipped_reach(read: &PreparedRead) -> (u32, u32) {
    let (left, right) = soft_clips(read);
    (
        read.alignment_start.saturating_sub(left).max(1),
        read.alignment_end.saturating_add(right),
    )
}

/// The read's bases whose reference position — aligned, or for a clipped base the position it
/// would have had — lies in `[lo, hi]`, with their qualities. Bases past the read's adaptor
/// boundary are left out. Positions are monotone along the read, so the kept bases are one
/// stretch of it.
pub(super) fn read_segment(
    read: &PreparedRead,
    lo: u32,
    hi: u32,
    bases: &mut Vec<u8>,
    quals: &mut Vec<u8>,
) {
    bases.clear();
    quals.clear();
    let (left_clip, _) = soft_clips(read);
    let keep = |ref_pos: i64| -> bool {
        if ref_pos < i64::from(lo) || ref_pos > i64::from(hi) {
            return false;
        }
        match read.adaptor_boundary {
            Some(boundary) if !read.is_reverse_strand => ref_pos < i64::from(boundary),
            Some(boundary) => ref_pos > i64::from(boundary),
            None => true,
        }
    };
    let mut read_index = 0usize;
    let mut ref_pos = i64::from(read.alignment_start) - i64::from(left_clip);
    // A soft clip is leading until the first operation that consumes the reference or the
    // read's aligned bases; clips (hard or soft) before that do not end the lead.
    let mut leading = true;
    for op in &read.cigar {
        match *op {
            CigarOp::SoftClip(n) => {
                // A leading clip lies before the alignment; a trailing one after it.
                if !leading {
                    ref_pos = i64::from(read.alignment_end) + 1;
                }
                for _ in 0..n {
                    if keep(ref_pos) {
                        bases.push(read.seq[read_index]);
                        quals.push(read.bq_baq[read_index]);
                    }
                    read_index += 1;
                    ref_pos += 1;
                }
            }
            CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n) => {
                leading = false;
                for _ in 0..n {
                    if keep(ref_pos) {
                        bases.push(read.seq[read_index]);
                        quals.push(read.bq_baq[read_index]);
                    }
                    read_index += 1;
                    ref_pos += 1;
                }
            }
            CigarOp::Insertion(n) => {
                leading = false;
                // An inserted base sits after the reference base before it.
                for _ in 0..n {
                    if keep(ref_pos - 1) {
                        bases.push(read.seq[read_index]);
                        quals.push(read.bq_baq[read_index]);
                    }
                    read_index += 1;
                }
            }
            CigarOp::Deletion(n) | CigarOp::Skip(n) => {
                leading = false;
                ref_pos += i64::from(n);
            }
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::locus_generation::pileup::tests::snp_read;

    /// A read whose alignment starts two bases into a 6-base locus with 4 bases clipped before
    /// it: flush right, its bases are the clip and the aligned bases up to the locus's last
    /// base. Mirror: a read ending two bases into the locus with 3 clipped after.
    #[test]
    fn the_bases_from_a_border_carry_the_clip() {
        // Locus at 101..=106 (end exclusive 107).
        let mut right = snp_read("r", 103, b"WXYZabcdefgh", &[30; 12]);
        right.cigar = vec![CigarOp::SoftClip(4), CigarOp::Match(8)];
        right.alignment_end = 110;
        let (mut bases, mut quals) = (Vec::new(), Vec::new());
        bases_from_border(
            &right,
            Anchor::RightAnchored,
            101,
            107,
            100,
            &mut bases,
            &mut quals,
        );
        assert_eq!(bases.as_slice(), b"WXYZabcd");
        // Capped to the bases nearest the border.
        bases_from_border(
            &right,
            Anchor::RightAnchored,
            101,
            107,
            5,
            &mut bases,
            &mut quals,
        );
        assert_eq!(bases.as_slice(), b"Zabcd");

        let mut left = snp_read("l", 95, b"abcdefghXYZ", &[30; 11]);
        left.cigar = vec![CigarOp::Match(8), CigarOp::SoftClip(3)];
        left.alignment_end = 102;
        bases_from_border(
            &left,
            Anchor::LeftAnchored,
            101,
            107,
            100,
            &mut bases,
            &mut quals,
        );
        assert_eq!(bases.as_slice(), b"ghXYZ");
        assert_eq!(clipped_reach(&left), (95, 105));
        assert_eq!(clipped_reach(&right), (99, 110));
    }

    /// Review finding 6: a leading soft clip behind a hard clip (`3H4S8M`) must be laid before
    /// the alignment, exactly as `4S8M` is — and a trailing one behind a hard clip after it.
    /// Before the fix `soft_clips` saw no clip on the left and `read_segment` laid the 4 bases
    /// after the alignment.
    #[test]
    fn a_leading_soft_clip_behind_a_hard_clip_is_laid_before_the_alignment() {
        let mut soft = snp_read("s", 103, b"WXYZabcdefgh", &[30; 12]);
        soft.cigar = vec![CigarOp::SoftClip(4), CigarOp::Match(8)];
        soft.alignment_end = 110;
        let mut hard = soft.clone();
        hard.cigar = vec![
            CigarOp::HardClip(3),
            CigarOp::SoftClip(4),
            CigarOp::Match(8),
        ];
        let (mut a, mut qa, mut b, mut qb) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        bases_from_border(&soft, Anchor::RightAnchored, 101, 107, 100, &mut a, &mut qa);
        bases_from_border(&hard, Anchor::RightAnchored, 101, 107, 100, &mut b, &mut qb);
        assert_eq!(b, a, "bases from the border");
        assert_eq!(clipped_reach(&hard), clipped_reach(&soft), "clipped reach");

        let mut trailing = snp_read("t", 95, b"abcdefghXYZ", &[30; 11]);
        trailing.cigar = vec![
            CigarOp::Match(8),
            CigarOp::SoftClip(3),
            CigarOp::HardClip(5),
        ];
        trailing.alignment_end = 102;
        assert_eq!(soft_clips(&trailing), (0, 3));
        assert_eq!(clipped_reach(&trailing), (95, 105));
    }

    /// A read that is one soft clip and nothing else has a left clip, not two.
    #[test]
    fn a_cigar_of_one_soft_clip_is_one_clip() {
        let mut read = snp_read("c", 100, b"ACGT", &[30; 4]);
        read.cigar = vec![CigarOp::HardClip(2), CigarOp::SoftClip(4)];
        assert_eq!(soft_clips(&read), (4, 0));
        assert!(has_soft_clip(&read));
        let plain = snp_read("p", 100, b"ACGT", &[30; 4]);
        assert!(!has_soft_clip(&plain));
    }
}
