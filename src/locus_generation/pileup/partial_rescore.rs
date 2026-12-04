//! **Reads the mapper left short of a medium indel, placed again against the record's own
//! alleles** — experiment `PVC_EXP_PARTIAL` (`tmp/dv_gap/genome/REPORT.md` §4.2, §6 fix 2).
//!
//! # The problem
//!
//! A generic record holding an insertion or deletion of ten bases or more is wide: it reaches
//! over every placement the indel could take, 30 to 40 bases at the sampled HG002 misses. A read
//! counts as a complete observation only if its alignment crosses every one of those positions.
//! A read that carries the indel near one of its ends rarely does: the mapper either stops its
//! alignment inside the record and soft-clips the bases that would have shown the indel, or it
//! ends inside the record anyway. Such a read is a partial observation, and over the bases its
//! alignment kept it fits the reference and the indel alike. So at a heterozygous 22-base
//! duplication on HG002 (chr3:72,271,438) the call rests on 3 indel reads and 9 reference reads
//! that crossed the record, while 4 more reads carry the duplication in their clipped bases.
//!
//! # What is done: six variants, one recommended
//!
//! At a record with such an allele, two kinds of read are looked at again: each read that is
//! partial there, and each read whose soft-clipped bases reach into the record without its
//! alignment touching it. `PVC_EXP_PARTIAL` picks what is done with them (unset or `0`: nothing,
//! the walk as on main). The measurements behind the choice are in
//! `doc/devel/reports/reviews/dv_gap_partial_2026-12-04.md`.
//!
//! - **5 — recommended.** The read keeps its witness and gains the bases its soft clip shows
//!   past the border it ran out at; a read whose clip alone reaches into the record becomes a
//!   partial flush to the border its alignment holds. The bases are kept only when they fit,
//!   exactly, the reference or one of the record's long alleles, laid against the reference
//!   flank; otherwise the read stays as the walk minted it. What the bases are worth is the
//!   partial-read rule's to judge at calling (`read_likelihoods.md` §5.3), so no allele is
//!   proposed, no read becomes complete, and candidate selection, the allele depths and the
//!   artifact tests see what they saw before.
//! - **2** — as 5 without the fit test: every clip is added.
//! - **6** — as 5, and a read whose bases fit exactly one of the reference and the long alleles
//!   becomes a complete read of it, so it counts towards the two-read candidate bar.
//! - **4** — as 6, but checked against every allele two complete reads showed as well.
//! - **1** — a pair-HMM (the probability of the read's bases summed over every way of aligning
//!   them to a haplotype: the reference flanks with an allele between) scores each read whole,
//!   clipped bases included, against the record's alleles; a read one length explains 20 times
//!   better than every other, whose best alignment crosses the whole allele and spells one of
//!   them exactly, becomes a complete read of it. Three times the walk's CPU on chromosome 20.
//! - **3** — 1, then 2 on what 1 left.
//!
//! **The psp format does not change** in any variant: what comes out is ordinary partial or
//! complete observations.

use std::sync::OnceLock;

use crate::bam::alignment_input::CigarOp;

use super::PreparedRead;

/// Whether the experiment is on: `PVC_EXP_PARTIAL` set to a variant above. Read once.
pub(super) fn enabled() -> bool {
    mode() > 0
}

/// `PVC_EXP_PARTIAL`: which variant of the module notes runs; 0 (or unset) none.
pub(super) fn mode() -> u8 {
    static MODE: OnceLock<u8> = OnceLock::new();
    *MODE.get_or_init(|| {
        std::env::var("PVC_EXP_PARTIAL")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

/// **The read's bases on the far side of a border it reached**, its soft clip included —
/// mode 2.
///
/// `RightAnchored`: the read's alignment reaches the first base past the record (`end`), and
/// what is wanted is every read base before that base: the bases the alignment placed inside the
/// record and, before them, its left clip, each clip base laid on the position it would have had.
/// `LeftAnchored`: the mirror — every read base after the last base before the record (`pos`).
/// At most `cap` bases, the ones nearest the border.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Anchor {
    /// The read holds the reference after the record and runs into it from the right.
    RightAnchored,
    /// The read holds the reference before the record and runs into it from the left.
    LeftAnchored,
}

/// The bases a read shows inside the record and beyond, from the border it holds; see
/// [`Anchor`]. Each read base is given a reference position — aligned bases their own, an
/// inserted base the position before it, a clipped base the position it would have had — and
/// bases past the read's adaptor boundary are dropped.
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

/// The smallest length difference from the reference that makes a record worth re-scoring: the
/// size class the HG002 report found under-supported (§4.2). Below it a read that crosses the
/// indel usually crosses the record too.
pub(super) fn min_indel_len() -> usize {
    static LEN: OnceLock<usize> = OnceLock::new();
    *LEN.get_or_init(|| {
        std::env::var("PVC_EXP_PARTIAL_MIN_LEN")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(10)
    })
}

/// How much better, as a likelihood ratio, the best haplotype must explain a read than every
/// haplotype of another length before the read is re-placed: 20 to 1, natural log. A read that
/// carries the indel in its clipped bases is ahead by many orders of magnitude, and one that
/// stops before the alleles differ is level, so the cut falls in the gap between the two.
pub(super) fn decisive_ln_ratio() -> f64 {
    static R: OnceLock<f64> = OnceLock::new();
    *R.get_or_init(|| {
        std::env::var("PVC_EXP_PARTIAL_LNR")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(crate::float::ln(20.0))
    })
}

/// Bases of reference read either side of the record beyond the largest length difference, so
/// that a read's bases outside the record anchor it.
pub(super) const WINDOW_MARGIN: u32 = 20;
/// Extra reference either side of the read's window on the haplotypes, so the read can be
/// placed anywhere it fits.
pub(super) const HAPLOTYPE_SLACK: u32 = 10;

/// The chance a sequencing read opens a gap at one base: GATK's pair-HMM default (Phred 45).
const GAP_OPEN: f64 = 3.162_277_660_168_379e-5;
/// The chance an open gap carries on one more base: GATK's default (Phred 10).
const GAP_EXTEND: f64 = 0.1;
/// Below this a row of the forward pass is rescaled.
const RESCALE_BELOW: f64 = 1e-150;

/// The soft clips at a read's two ends, in bases.
pub(super) fn soft_clips(read: &PreparedRead) -> (u32, u32) {
    let left = match read.cigar.first() {
        Some(CigarOp::SoftClip(n)) => *n,
        _ => 0,
    };
    let right = if read.cigar.len() > 1 {
        match read.cigar.last() {
            Some(CigarOp::SoftClip(n)) => *n,
            _ => 0,
        }
    } else {
        0
    };
    (left, right)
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
    let mut first = true;
    for op in &read.cigar {
        match *op {
            CigarOp::SoftClip(n) => {
                // A leading clip lies before the alignment; a trailing one after it.
                if !first {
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
                // An inserted base sits after the reference base before it.
                for _ in 0..n {
                    if keep(ref_pos - 1) {
                        bases.push(read.seq[read_index]);
                        quals.push(read.bq_baq[read_index]);
                    }
                    read_index += 1;
                }
            }
            CigarOp::Deletion(n) | CigarOp::Skip(n) => ref_pos += i64::from(n),
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
        first = false;
    }
}

/// Working memory for the pair-HMM, kept across reads.
#[derive(Debug, Default)]
pub(super) struct HmmScratch {
    rows: [Vec<f64>; 6],
    /// Viterbi: log scores, row-major `(n + 1) × (m + 1)`, for the three states.
    vm: Vec<f64>,
    vi: Vec<f64>,
    vd: Vec<f64>,
    /// Viterbi traceback: the state each cell came from, 0 = M, 1 = I, 2 = D, 3 = start.
    tm: Vec<u8>,
    ti: Vec<u8>,
    td: Vec<u8>,
    match_emit: Vec<f64>,
    mismatch_emit: Vec<f64>,
}

impl HmmScratch {
    fn emissions(&mut self, quals: &[u8]) {
        self.match_emit.clear();
        self.mismatch_emit.clear();
        for &q in quals {
            let error = crate::float::powf(10.0, -f64::from(q.max(2)) / 10.0).min(0.75);
            self.match_emit.push(1.0 - error);
            self.mismatch_emit.push(error / 3.0);
        }
    }
}

#[inline]
fn emit(scratch: &HmmScratch, i: usize, read_base: u8, hap_base: u8) -> f64 {
    if read_base == b'N' || hap_base == b'N' {
        0.25
    } else if read_base == hap_base {
        scratch.match_emit[i]
    } else {
        scratch.mismatch_emit[i]
    }
}

/// `ln P(read | haplotype)`: the read aligned whole, the haplotype entered and left anywhere
/// (GATK's pair-HMM: a uniform start over the haplotype, gaps at [`GAP_OPEN`] and
/// [`GAP_EXTEND`], an inserted base emitted with probability one).
pub(super) fn forward_ln(read: &[u8], quals: &[u8], hap: &[u8], scratch: &mut HmmScratch) -> f64 {
    let n = read.len();
    let m = hap.len();
    if n == 0 || m == 0 {
        return 0.0;
    }
    scratch.emissions(quals);
    let match_to_match = 1.0 - 2.0 * GAP_OPEN;
    let gap_to_match = 1.0 - GAP_EXTEND;
    let mut rows = std::mem::take(&mut scratch.rows);
    for row in rows.iter_mut() {
        row.clear();
        row.resize(m + 1, 0.0);
    }
    let [m_prev, i_prev, d_prev, m_cur, i_cur, d_cur] = &mut rows;
    let start = 1.0 / m as f64;
    d_prev.iter_mut().for_each(|cell| *cell = start);
    let mut ln_scale = 0.0;
    for i in 1..=n {
        let base = read[i - 1];
        m_cur[0] = 0.0;
        d_cur[0] = 0.0;
        i_cur[0] = m_prev[0] * GAP_OPEN + i_prev[0] * GAP_EXTEND;
        let mut row_max = i_cur[0];
        for j in 1..=m {
            let e = emit(scratch, i - 1, base, hap[j - 1]);
            m_cur[j] = e
                * (m_prev[j - 1] * match_to_match + (i_prev[j - 1] + d_prev[j - 1]) * gap_to_match);
            i_cur[j] = m_prev[j] * GAP_OPEN + i_prev[j] * GAP_EXTEND;
            d_cur[j] = m_cur[j - 1] * GAP_OPEN + d_cur[j - 1] * GAP_EXTEND;
            row_max = row_max.max(m_cur[j]).max(i_cur[j]).max(d_cur[j]);
        }
        if row_max > 0.0 && row_max < RESCALE_BELOW {
            let factor = 1.0 / row_max;
            for j in 0..=m {
                m_cur[j] *= factor;
                i_cur[j] *= factor;
                d_cur[j] *= factor;
            }
            ln_scale -= crate::float::ln(factor);
        }
        std::mem::swap(m_prev, m_cur);
        std::mem::swap(i_prev, i_cur);
        std::mem::swap(d_prev, d_cur);
    }
    let total: f64 = (0..=m).map(|j| m_prev[j] + i_prev[j]).sum();
    scratch.rows = rows;
    if total <= 0.0 {
        return f64::NEG_INFINITY;
    }
    crate::float::ln(total) + ln_scale
}

/// The read's best single alignment to `hap` (Viterbi, same model as [`forward_ln`]), and from
/// it the read's bases over the haplotype stretch `[a0, a1)`: `Some(min base quality)` with the
/// bases in `out` when the alignment places a read base on the haplotype base before `a0` and on
/// the one at `a1` — so the read crosses the stretch and shows a base of flank either side —
/// and `None` otherwise. Inserted read bases count inside the stretch when they fall strictly
/// between two of its bases.
pub(super) fn viterbi_bases_over(
    read: &[u8],
    quals: &[u8],
    hap: &[u8],
    a0: usize,
    a1: usize,
    scratch: &mut HmmScratch,
    out: &mut Vec<u8>,
) -> Option<u8> {
    out.clear();
    let n = read.len();
    let m = hap.len();
    if n == 0 || m == 0 || a0 == 0 || a1 >= m {
        return None;
    }
    scratch.emissions(quals);
    let cells = (n + 1) * (m + 1);
    for v in [&mut scratch.vm, &mut scratch.vi, &mut scratch.vd] {
        v.clear();
        v.resize(cells, f64::NEG_INFINITY);
    }
    for t in [&mut scratch.tm, &mut scratch.ti, &mut scratch.td] {
        t.clear();
        t.resize(cells, 3);
    }
    let lmm = crate::float::ln(1.0 - 2.0 * GAP_OPEN);
    let lgm = crate::float::ln(1.0 - GAP_EXTEND);
    let lgo = crate::float::ln(GAP_OPEN);
    let lge = crate::float::ln(GAP_EXTEND);
    let at = |i: usize, j: usize| i * (m + 1) + j;
    for j in 0..=m {
        scratch.vd[at(0, j)] = 0.0;
    }
    for i in 1..=n {
        let base = read[i - 1];
        for j in 0..=m {
            // Insertion: from M or I in the row above, same column.
            let (from_m, from_i) = (
                scratch.vm[at(i - 1, j)] + lgo,
                scratch.vi[at(i - 1, j)] + lge,
            );
            let (best_i, src_i) = if from_m >= from_i {
                (from_m, 0)
            } else {
                (from_i, 1)
            };
            scratch.vi[at(i, j)] = best_i;
            scratch.ti[at(i, j)] = src_i;
            if j == 0 {
                continue;
            }
            let e = crate::float::ln(emit(scratch, i - 1, base, hap[j - 1]));
            let candidates = [
                (scratch.vm[at(i - 1, j - 1)] + lmm, 0u8),
                (scratch.vi[at(i - 1, j - 1)] + lgm, 1u8),
                (
                    scratch.vd[at(i - 1, j - 1)] + if i == 1 { 0.0 } else { lgm },
                    2u8,
                ),
            ];
            let (best_m, src_m) =
                candidates
                    .iter()
                    .copied()
                    .fold(
                        (f64::NEG_INFINITY, 3u8),
                        |acc, c| if c.0 > acc.0 { c } else { acc },
                    );
            scratch.vm[at(i, j)] = best_m + e;
            scratch.tm[at(i, j)] = src_m;
            let (from_m, from_d) = (
                scratch.vm[at(i, j - 1)] + lgo,
                scratch.vd[at(i, j - 1)] + lge,
            );
            let (best_d, src_d) = if from_m >= from_d {
                (from_m, 0)
            } else {
                (from_d, 2)
            };
            scratch.vd[at(i, j)] = best_d;
            scratch.td[at(i, j)] = src_d;
        }
    }
    // The best end: M or I in the last row.
    let mut end = (f64::NEG_INFINITY, 0usize, 0u8);
    for j in 0..=m {
        if scratch.vm[at(n, j)] > end.0 {
            end = (scratch.vm[at(n, j)], j, 0);
        }
        if scratch.vi[at(n, j)] > end.0 {
            end = (scratch.vi[at(n, j)], j, 1);
        }
    }
    if !end.0.is_finite() {
        return None;
    }
    // Trace back: collect (read index, haplotype column or insertion-after column).
    let (mut i, mut j, mut state) = (n, end.1, end.2);
    let mut first_hap: Option<usize> = None;
    let mut last_hap: Option<usize> = None;
    // Walked backwards, so collected in reverse.
    let mut rev_bases: Vec<u8> = Vec::new();
    let mut min_q = u8::MAX;
    while i > 0 {
        match state {
            0 => {
                // Read base i-1 on haplotype base j-1.
                let h = j - 1;
                if last_hap.is_none() {
                    last_hap = Some(h);
                }
                first_hap = Some(h);
                if h >= a0 && h < a1 {
                    rev_bases.push(read[i - 1]);
                    min_q = min_q.min(quals[i - 1]);
                }
                let src = scratch.tm[at(i, j)];
                i -= 1;
                j -= 1;
                state = src;
            }
            1 => {
                // Read base i-1 inserted after haplotype base j-1.
                if j > a0 && j < a1 {
                    rev_bases.push(read[i - 1]);
                    min_q = min_q.min(quals[i - 1]);
                }
                let src = scratch.ti[at(i, j)];
                i -= 1;
                state = src;
            }
            2 => {
                let src = scratch.td[at(i, j)];
                j -= 1;
                state = src;
            }
            _ => break,
        }
    }
    let (first, last) = (first_hap?, last_hap?);
    if first >= a0 || last < a1 {
        return None;
    }
    rev_bases.reverse();
    *out = rev_bases;
    Some(min_q)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: usize) -> Vec<u8> {
        vec![30; n]
    }

    /// A read whose alignment starts two bases into a 6-base record with 4 bases clipped before
    /// it: flush right, its bases are the clip and the aligned bases up to the record's last
    /// base. Mirror: a read ending two bases into the record with 3 clipped after.
    #[test]
    fn the_bases_from_a_border_carry_the_clip() {
        use crate::bam::alignment_input::CigarOp;
        use crate::locus_generation::pileup::tests::snp_read;
        // Record at 101..=106 (end exclusive 107).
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

    #[test]
    fn a_read_prefers_the_haplotype_it_was_copied_from() {
        let reference = b"ACGTTGCATGCAAGTCCGATTACGGATCCATGCAGGT";
        let with_insert = b"ACGTTGCATGCAAGTCAAAAAAAAAACCGATTACGGATCCATGCAGGT";
        let read = &with_insert[5..40];
        let mut s = HmmScratch::default();
        let own = forward_ln(read, &q(read.len()), with_insert, &mut s);
        let other = forward_ln(read, &q(read.len()), reference, &mut s);
        assert!(own > other + 10.0, "{own} against {other}");
    }

    #[test]
    fn a_read_that_stops_before_the_alleles_differ_is_level() {
        let reference = b"ACGTTGCATGCAAGTCCGATTACGGATCCATGCAGGT";
        let with_insert = b"ACGTTGCATGCAAGTCAAAAAAAAAACCGATTACGGATCCATGCAGGT";
        let read = &reference[0..15];
        let mut s = HmmScratch::default();
        let a = forward_ln(read, &q(read.len()), with_insert, &mut s);
        let b = forward_ln(read, &q(read.len()), reference, &mut s);
        // Only the uniform start (1/m) differs.
        let expected = (reference.len() as f64 / with_insert.len() as f64).ln();
        assert!((a - b - expected).abs() < 1e-6, "{a} {b}");
    }

    #[test]
    fn the_viterbi_projection_returns_the_bases_over_the_allele() {
        let hap = b"ACGTTGCATGCAAGTCAAAAAAAAAACCGATTACGGATCCATGCAGGT";
        // The allele stretch: the insertion with its anchor, haplotype [15, 26).
        let read = &hap[3..40];
        let mut s = HmmScratch::default();
        let mut out = Vec::new();
        let min_q = viterbi_bases_over(read, &q(read.len()), hap, 15, 26, &mut s, &mut out);
        assert_eq!(min_q, Some(30));
        assert_eq!(out.as_slice(), &hap[15..26]);
        // A read that stops inside the stretch does not cross it.
        let short = &hap[3..20];
        assert_eq!(
            viterbi_bases_over(short, &q(short.len()), hap, 15, 26, &mut s, &mut out),
            None
        );
    }
}
