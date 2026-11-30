//! **Where a read's length change beside a repeat tract is written** — one rewrite of the
//! read's alignment that both calling paths apply before either reads it (GitHub issue 1).
//!
//! # Why the alignment needs rewriting
//!
//! A tract is the STR path's and each flank is the SNP/indel path's, and which path counts an
//! indel is decided from where the read's alignment puts it. That breaks when the read also
//! differs from the reference a base or two from the tract's edge. The mapper can then write the
//! same read in two ways with the same score — the extra units inside the tract with a mismatch
//! in the flank, or the units as an insertion in the flank with the mismatch moved — and
//! minimap2 takes the left-most, which is the flank. Left-alignment does not undo it, because it
//! never moves an indel past a mismatch. So the tract missed the units, or, where some reads of a
//! haplotype were aligned the other way, both paths counted them
//! (`doc/devel/reports/reviews/issue1_str_neighbour_split_2026-11-28.md`).
//!
//! # The two rules
//!
//! 1. **An indel in the left flank is moved onto the tract's first base** when nothing but
//!    aligned bases lies between it and the tract, it sits at most [`EDGE_REACH_BP`] bases from
//!    the edge (an insertion's anchor one of those bases), at least one of the bases it crosses is a mismatch, and the move gives the read
//!    no more mismatches over them. The mismatch stays in the flank, where the SNP/indel path
//!    calls it as a SNP, and the length change lands where the tract path owns it. **An indel
//!    that crosses only matching bases is not moved**: it is one left-alignment placed in the
//!    flank because it slides there, and the junction convention already makes it the flank's.
//!    Moving those too was measured on HG002's tandem-repeat benchmark at 30×: a deletion in
//!    the `A6` run before an `AT` tract at chr18:69,276,869, called right in the flank, was moved
//!    into the tract and called by neither path.
//! 2. **An insertion on the tract's last base is split where the repeat's units stop**: the
//!    leading whole units go inside the tract and the rest stays on the edge, where the junction
//!    rule ([`right_junction_insertion_extends_the_repeat`](super::right_junction_insertion_extends_the_repeat))
//!    gives it to the flank as before. A mapper writes one gap rather than two when that is
//!    cheaper, so an extra unit and a flank insertion two bases later come as one insertion; the
//!    whole-insertion rule gave the unit to the flank.
//!
//! Both rules settle an ambiguous placement in the tract's favour, which is the owner's ruling of
//! 2026-09-02 ("the A belongs to the str").
//!
//! # One function, both paths
//!
//! The STR path calls [`place_length_changes_on_the_tract`] on each read it measures a tract
//! with, after left-aligning it; the SNP/indel path calls it, after its own left-alignment, on
//! each read it walks in a region beside a tract, for that tract. **Each path must see the same
//! alignment**, or one would count an event the other also counts, or neither would: so the
//! decision reads only the read, the reference over [`EDGE_REACH_BP`] bases before the tract and
//! the tract itself, and the tract's period — facts both paths hold.
//!
//! Only the right flank is left alone. Moving an indel there leftward onto the tract's last base
//! would be the mirror of rule 1, but a mapper that prefers the left-most of two equal placements
//! already writes such a length change inside the tract, and an indel between two tracts could
//! then qualify for both, which neither path's view of one tract can settle.

use crate::bam::alignment_input::CigarOp;

/// The furthest from the tract's edge, in bases, that an indel is moved onto it — the flank the
/// STR path holds on each side of a tract by default (`SsrGeneratorConfig::flank_bp`), which
/// region typing keeps free of other repeat ground.
pub(crate) const EDGE_REACH_BP: u32 = 15;

/// A repeat tract and the reference bases a read's length change beside it is judged against.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TractGround<'a> {
    /// Reference bases starting at `bases_start`, covering at least the [`EDGE_REACH_BP`] bases
    /// before the tract (fewer at a contig start) and the whole tract. A decision needing a base
    /// outside them is not taken.
    pub(crate) bases: &'a [u8],
    /// 0-based reference position of `bases[0]`.
    pub(crate) bases_start: u32,
    /// The tract's first base, 0-based.
    pub(crate) first: u32,
    /// The tract's last base, 0-based inclusive.
    pub(crate) last: u32,
    /// The repeat's period, in bases: the size of the unit rule 2 splits on.
    pub(crate) period: usize,
}

impl TractGround<'_> {
    /// The reference base at 0-based `position`, if the ground holds it.
    fn base(&self, position: u32) -> Option<u8> {
        let offset = position.checked_sub(self.bases_start)?;
        self.bases.get(offset as usize).copied()
    }

    /// The reference bases over 0-based `start..start + len`, if the ground holds them all.
    fn span(&self, start: u32, len: u32) -> Option<&[u8]> {
        let offset = start.checked_sub(self.bases_start)? as usize;
        self.bases.get(offset..offset + len as usize)
    }

    fn tract_len(&self) -> u32 {
        self.last - self.first + 1
    }
}

/// **Rewrite a read's alignment so a length change beside `tract` is written on the tract**, by
/// the two rules in the module documentation. `read_ref_start` is the 0-based reference position
/// of the read's first aligned base. Returns what it did ([`EdgeRewrite`]).
///
/// Only the CIGAR changes, and never the read's reference span: an insertion or deletion is
/// moved, or an insertion cut in two, and the aligned blocks around it lengthened or shortened
/// to match. A read whose alignment has no indel beside the tract is left exactly as it was.
///
/// A CIGAR that spells matches and mismatches as `=` and `X` (`pbmm2`, `minimap2 --eqx`) is
/// judged as its `M` spelling, and written back as that spelling when a rule changed it, as
/// it was otherwise: both paths read `M`, `=` and `X` alike.
pub(crate) fn place_length_changes_on_the_tract(
    cigar: &mut Vec<CigarOp>,
    seq: &[u8],
    read_ref_start: u32,
    tract: &TractGround<'_>,
) -> EdgeRewrite {
    if cigar
        .iter()
        .any(|op| matches!(op, CigarOp::SeqMatch(_) | CigarOp::SeqMismatch(_)))
    {
        let mut as_m = Vec::with_capacity(cigar.len());
        for op in cigar.iter() {
            match (*op, as_m.last_mut()) {
                (
                    CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n),
                    Some(CigarOp::Match(open)),
                ) => *open += n,
                (CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n), _) => {
                    as_m.push(CigarOp::Match(n));
                }
                (other, _) => as_m.push(other),
            }
        }
        let rewrite = rewrite_m_blocks(&mut as_m, seq, read_ref_start, tract);
        if rewrite.changed {
            *cigar = as_m;
        }
        return rewrite;
    }
    rewrite_m_blocks(cigar, seq, read_ref_start, tract)
}

/// [`place_length_changes_on_the_tract`] on a CIGAR whose aligned blocks are all `M`.
fn rewrite_m_blocks(
    cigar: &mut Vec<CigarOp>,
    seq: &[u8],
    read_ref_start: u32,
    tract: &TractGround<'_>,
) -> EdgeRewrite {
    let moved = move_a_left_flank_indel_onto_the_tract(cigar, seq, read_ref_start, tract);
    let split = split_a_right_edge_insertion_at_the_units(cigar, seq, read_ref_start, tract);
    EdgeRewrite {
        changed: moved || split.is_some(),
        leftover_looks_misread: split == Some(Leftover::LooksMisread),
    }
}

/// What [`place_length_changes_on_the_tract`] did to one read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct EdgeRewrite {
    /// Whether the read's alignment changed.
    pub(crate) changed: bool,
    /// **Whether rule 2 split an insertion and the bases it left on the edge look like the next
    /// unit misread** rather than a flank insertion: no longer than one unit, and differing from
    /// the start of the repeat's next unit at exactly one base. An `A12` tract read as `A13`
    /// followed by `C` — an `A` misread as `C` — leaves `C`; so does a real `A13` with a `C`
    /// after it. One read cannot tell the two apart; the STR path decides from how many of a
    /// sample's reads show it (`ssr.rs`, `measure_reads`). The SNP/indel path does not use it.
    pub(crate) leftover_looks_misread: bool,
}

/// The bases rule 2 left on the tract's edge after moving the leading units inside.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Leftover {
    /// The next unit's start with one base changed ([`EdgeRewrite::leftover_looks_misread`]).
    LooksMisread,
    /// Anything else: an insertion in the flank.
    Other,
}

/// Where each CIGAR operation starts, on the reference (0-based) and in the read.
fn op_starts(cigar: &[CigarOp], read_ref_start: u32) -> impl Iterator<Item = (u32, usize)> + '_ {
    let mut ref_cur = read_ref_start;
    let mut read_cur = 0usize;
    cigar.iter().map(move |op| {
        let start = (ref_cur, read_cur);
        match *op {
            CigarOp::Match(n) | CigarOp::SeqMatch(n) | CigarOp::SeqMismatch(n) => {
                ref_cur += n;
                read_cur += n as usize;
            }
            CigarOp::Insertion(n) | CigarOp::SoftClip(n) => read_cur += n as usize,
            CigarOp::Deletion(n) | CigarOp::Skip(n) => ref_cur += n,
            CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
        start
    })
}

/// How many of `read` differ from `reference`, base for base.
fn mismatches(read: &[u8], reference: &[u8]) -> usize {
    read.iter()
        .zip(reference)
        .filter(|(read_base, reference_base)| read_base != reference_base)
        .count()
}

/// Rule 1. The one indel this can apply to is the last before the tract: it must be followed by
/// a single aligned block running from the flank into the tract.
fn move_a_left_flank_indel_onto_the_tract(
    cigar: &mut [CigarOp],
    seq: &[u8],
    read_ref_start: u32,
    tract: &TractGround<'_>,
) -> bool {
    // The flank's last base. A tract starting the contig has no left flank to move from.
    let Some(flank_last) = tract.first.checked_sub(1) else {
        return false;
    };
    let moved = op_starts(cigar, read_ref_start)
        .enumerate()
        .find_map(|(i, (ref_at, read_at))| {
            let (Some(CigarOp::Match(before)), Some(CigarOp::Match(after))) =
                (cigar.get(i.wrapping_sub(1)), cigar.get(i + 1))
            else {
                return None;
            };
            // The anchor — the base before the indel — must lie in the flank, short of its
            // last base; `crossed` is how many bases the indel moves past.
            if i == 0 || ref_at == 0 || ref_at > flank_last {
                return None;
            }
            let crossed = flank_last + 1 - ref_at;
            // Within reach, and the aligned block after the indel must cover the crossed bases
            // and reach past them, so the moved indel still has aligned bases on both sides.
            if crossed > EDGE_REACH_BP || *after < crossed + 1 {
                return None;
            }
            // Moving past mismatches, never past matches alone, and adding none.
            let worth_moving = |old: usize, new: usize| old > 0 && new <= old;
            let moves = match cigar[i] {
                CigarOp::Insertion(len) => {
                    // The anchor must be one of the EDGE_REACH_BP flank bases. Region typing
                    // keeps those free of other repeat ground, but the base before them can be
                    // a neighbouring tract's last base, whose own rule 2 may split this very
                    // insertion: the paths would then judge different insertions.
                    if crossed >= EDGE_REACH_BP {
                        return None;
                    }
                    let read_after = read_at + len as usize;
                    let reference = tract.span(ref_at, crossed)?;
                    let old = seq.get(read_after..read_after + crossed as usize)?;
                    let new = seq.get(read_at..read_at + crossed as usize)?;
                    // On the edge, the junction convention gives an insertion whose last base
                    // equals the flank base before it back to the flank — and the SNP/indel path
                    // drops an insertion anchored on its region's last base, so nobody would
                    // count it.
                    let last_inserted = seq.get(read_at + crossed as usize + len as usize - 1);
                    worth_moving(mismatches(old, reference), mismatches(new, reference))
                        && last_inserted.copied() != tract.base(flank_last)
                }
                CigarOp::Deletion(len) => {
                    // The deletion must lie wholly in the flank, and fit inside the tract once
                    // moved.
                    if ref_at + len - 1 > flank_last || len > tract.tract_len() {
                        return None;
                    }
                    let old_reference = tract.span(ref_at + len, crossed)?;
                    let new_reference = tract.span(ref_at, crossed)?;
                    let read_bases = seq.get(read_at..read_at + crossed as usize)?;
                    worth_moving(
                        mismatches(read_bases, old_reference),
                        mismatches(read_bases, new_reference),
                    )
                }
                _ => false,
            };
            moves.then_some((i, *before + crossed, *after - crossed))
        });
    let Some((i, before, after)) = moved else {
        return false;
    };
    cigar[i - 1] = CigarOp::Match(before);
    cigar[i + 1] = CigarOp::Match(after);
    true
}

/// Rule 2. An insertion anchored on the tract's last base whose leading bases repeat the tract's
/// own last units: those units are written inside the tract, that many bases before the edge,
/// and the rest stays on the edge. Returns what was left there, or `None` when nothing was split.
fn split_a_right_edge_insertion_at_the_units(
    cigar: &mut Vec<CigarOp>,
    seq: &[u8],
    read_ref_start: u32,
    tract: &TractGround<'_>,
) -> Option<Leftover> {
    let period = tract.period;
    if period == 0 {
        return None;
    }
    let split = op_starts(cigar, read_ref_start)
        .enumerate()
        .find(|&(_, (ref_at, _))| ref_at == tract.last + 1)
        .and_then(|(i, (_, read_at))| {
            let (Some(CigarOp::Match(before)), Some(CigarOp::Insertion(len))) =
                (cigar.get(i.wrapping_sub(1)), cigar.get(i))
            else {
                return None;
            };
            // Whole units only, leaving at least one inserted base on the edge, the moved units
            // strictly inside the tract, and an aligned base before them.
            let most = (len - 1)
                .min(tract.tract_len() - 1)
                .min(before.saturating_sub(1)) as usize;
            let mut units = 0usize;
            while (units + 1) * period <= most {
                let k = (units + 1) * period;
                let inserted = seq.get(read_at..read_at + k)?;
                if tract.span(tract.last + 1 - k as u32, k as u32)? != inserted {
                    break;
                }
                units += 1;
            }
            if units == 0 {
                return None;
            }
            // What stays on the edge, against the repeat's next unit — the tract's last unit
            // again — over as many bases as it has.
            let leftover = seq.get(read_at + units * period..read_at + *len as usize)?;
            let next_unit = tract.span(tract.last + 1 - period as u32, period as u32)?;
            let kind = if leftover.len() <= period
                && mismatches(leftover, &next_unit[..leftover.len()]) == 1
            {
                Leftover::LooksMisread
            } else {
                Leftover::Other
            };
            Some((i, *before, *len, (units * period) as u32, kind))
        });
    let (i, before, len, units, kind) = split?;
    cigar[i - 1] = CigarOp::Match(before - units);
    cigar[i] = CigarOp::Insertion(len - units);
    cigar.splice(i..i, [CigarOp::Insertion(units), CigarOp::Match(units)]);
    Some(kind)
}

#[cfg(test)]
mod tests {
    use super::*;
    use CigarOp::{Deletion as D, Insertion as I, Match as M};

    /// Whether [`place_length_changes_on_the_tract`] changed the alignment.
    fn changed(cigar: &mut Vec<CigarOp>, seq: &[u8], start: u32, tract: &TractGround<'_>) -> bool {
        place_length_changes_on_the_tract(cigar, seq, start, tract).changed
    }

    /// Case 1's ground (`tract_edge_length_changes.rs`): chr1:1–100 of the fixture, the `(AC)9`
    /// tract at 41–58 (0-based 40–57).
    const CASE1: &[u8] = b"GATTACCCCTCTGGGAACTTACGATGCCCGATCACTGAAGACACACACACACACACACGCGTAGTTTTTATCTGTATCACTGGACCCTATCTTAAGAGTC";

    fn ground(bases: &[u8], first: u32, last: u32, period: usize) -> TractGround<'_> {
        TractGround {
            bases,
            bases_start: 0,
            first,
            last,
            period,
        }
    }

    /// Reference over 0-based `start..end`.
    fn bases(reference: &[u8], start: usize, end: usize) -> Vec<u8> {
        reference[start..end].to_vec()
    }

    /// Case 1's read: `AC` inserted after 0-based 37, `C` read at 39 against `G`. It becomes the
    /// `G>C` at 39 plus `AC` on the 39/40 edge.
    #[test]
    fn a_flank_insertion_pinned_by_a_mismatch_moves_onto_the_tracts_first_base() {
        let seq = [
            bases(CASE1, 19, 38),
            b"AC".to_vec(),
            bases(CASE1, 38, 39),
            b"C".to_vec(),
            bases(CASE1, 40, 80),
        ]
        .concat();
        let mut cigar = vec![M(19), I(2), M(42)];
        let tract = ground(CASE1, 40, 57, 2);
        assert!(changed(&mut cigar, &seq, 19, &tract));
        assert_eq!(cigar, vec![M(21), I(2), M(40)]);
    }

    /// The same insertion with no mismatch to trade is a real flank insertion: moving it would
    /// add a mismatch, so it stays.
    #[test]
    fn a_flank_insertion_the_move_would_add_a_mismatch_to_stays() {
        let seq = [bases(CASE1, 19, 38), b"TT".to_vec(), bases(CASE1, 38, 80)].concat();
        let mut cigar = vec![M(19), I(2), M(42)];
        let tract = ground(CASE1, 40, 57, 2);
        assert!(!changed(&mut cigar, &seq, 19, &tract));
        assert_eq!(cigar, vec![M(19), I(2), M(42)]);
    }

    /// An insertion written anywhere in the flank moves onto the edge when the read is the
    /// reference plus that insertion on the edge — but only from within the reach: anchored on
    /// the flank's first base, fifteen before the edge, it moves; on the base before that it
    /// stays.
    #[test]
    fn an_insertion_moves_from_within_the_reach_and_not_beyond() {
        let seq = [bases(CASE1, 0, 40), b"TT".to_vec(), bases(CASE1, 40, 80)].concat();
        let tract = ground(CASE1, 40, 57, 2);
        // Anchored on 0-based 25: fourteen bases cross to the flank's last base, 39.
        let mut cigar = vec![M(26), I(2), M(54)];
        assert!(changed(&mut cigar, &seq, 0, &tract));
        assert_eq!(cigar, vec![M(40), I(2), M(40)]);
        // Anchored on 0-based 24, outside the flank: fifteen.
        let mut cigar = vec![M(25), I(2), M(55)];
        assert!(!changed(&mut cigar, &seq, 0, &tract));
        assert_eq!(cigar, vec![M(25), I(2), M(55)]);
    }

    /// A deletion that slides over matching bases alone stays where left-alignment put it: the
    /// `A6` run before an `AT` tract (HG002 chr18:69,276,869), one `A` deleted at the run's
    /// first base. Moving it into the tract crosses four matching `A`s.
    #[test]
    fn a_deletion_crossing_only_matching_bases_stays_in_the_flank() {
        // 0-based: `T T` 0–1, `A`×6 2–7, the tract `TATATATATAT` from 6 (`AA` overlaps it).
        let reference = b"TTAAAAAATATATATATATTTTAAGC";
        let tract = ground(reference, 6, 18, 2);
        let seq = [bases(reference, 0, 2), bases(reference, 3, 26)].concat();
        let mut cigar = vec![M(2), D(1), M(23)];
        assert!(!changed(&mut cigar, &seq, 0, &tract));
        assert_eq!(cigar, vec![M(2), D(1), M(23)]);
    }

    /// A flank deletion pinned by a mismatch moves into the tract when that costs no mismatch.
    /// The read is the reference with the `G` at 0-based 39 read as `C` and the tract's first
    /// base, 40, deleted; the mapper wrote it as the `G` deleted and the `C` read against 40's
    /// `A`. One mismatch either way.
    #[test]
    fn a_flank_deletion_pinned_by_a_mismatch_moves_into_the_tract() {
        let seq = [bases(CASE1, 19, 39), b"C".to_vec(), bases(CASE1, 41, 80)].concat();
        let mut cigar = vec![M(20), D(1), M(40)];
        let tract = ground(CASE1, 40, 57, 2);
        assert!(changed(&mut cigar, &seq, 19, &tract));
        assert_eq!(cigar, vec![M(21), D(1), M(39)]);
    }

    /// Case 2: `ATCT` on the last base of an `A14` tract. The leading `A` goes inside the tract,
    /// `TCT` stays on the edge.
    #[test]
    fn an_edge_insertion_is_split_after_its_leading_units() {
        let case2: &[u8] = b"GAGAAAAGGTACCTAAAGCAATAGGTATTGTAGCCTCGATAAAAAAAAAAAAAATCAACGTGGATGAAAGGACCGAACTTTTTGGTGTGGTTCATCTGCA";
        let seq = [
            bases(case2, 19, 54),
            b"ATCT".to_vec(),
            b"C".to_vec(),
            bases(case2, 55, 80),
        ]
        .concat();
        let mut cigar = vec![M(35), I(4), M(26)];
        let tract = ground(case2, 40, 53, 1);
        assert!(changed(&mut cigar, &seq, 19, &tract));
        assert_eq!(cigar, vec![M(34), I(1), M(1), I(3), M(26)]);
    }

    /// An edge insertion with no leading unit (`GG` after an `AT` tract) and one made only of
    /// units are both left whole: the junction rule already decides them.
    #[test]
    fn an_edge_insertion_of_foreign_bases_or_of_units_alone_is_left_whole() {
        // An AT tract at 0-based 10–21 in `C…` ground.
        let reference = b"CCGGACGTCTATATATATATATCGGCTAGGCT";
        let tract = ground(reference, 10, 21, 2);
        for inserted in [&b"GG"[..], &b"AT"[..]] {
            let seq = [
                bases(reference, 0, 22),
                inserted.to_vec(),
                bases(reference, 22, 32),
            ]
            .concat();
            let mut cigar = vec![M(22), I(2), M(10)];
            assert!(
                !changed(&mut cigar, &seq, 0, &tract),
                "{:?} is left whole",
                std::str::from_utf8(inserted)
            );
            assert_eq!(cigar, vec![M(22), I(2), M(10)]);
        }
    }

    /// Rule 2's leftover, judged against the next unit. On case 2's `A14` tract, `AC` on the edge
    /// is an extra `A` and then a `C`: one base, one away from the next unit's `A` — it could be
    /// the next `A` misread. Case 2's own `ATCT` leaves `TCT`, longer than a unit: a flank
    /// insertion. Neither changes how the alignment is rewritten.
    #[test]
    fn a_one_base_leftover_one_away_from_the_next_unit_looks_misread() {
        let case2: &[u8] = b"GAGAAAAGGTACCTAAAGCAATAGGTATTGTAGCCTCGATAAAAAAAAAAAAAATCAACGTGGATGAAAGGACCGAACTTTTTGGTGTGGTTCATCTGCA";
        let tract = ground(case2, 40, 53, 1);
        for (inserted, misread) in [
            (&b"AC"[..], true),
            (&b"ATCT"[..], false),
            (&b"AA"[..], false),
        ] {
            let seq = [
                bases(case2, 19, 54),
                inserted.to_vec(),
                bases(case2, 54, 80),
            ]
            .concat();
            let len = inserted.len() as u32;
            let mut cigar = vec![M(35), I(len), M(26)];
            let rewrite = place_length_changes_on_the_tract(&mut cigar, &seq, 19, &tract);
            let what = std::str::from_utf8(inserted).unwrap();
            assert!(rewrite.changed, "{what} is split");
            assert_eq!(rewrite.leftover_looks_misread, misread, "{what}");
        }
    }

    /// **Two tracts fifteen bases apart: the walk between them and the second tract's STR path
    /// must leave one alignment beside the second tract.** The walk rewrites a read for both
    /// tracts, the first then the second; the STR path of the second rewrites it for that tract
    /// alone. Fifteen bases is the closest two tracts come without being bundled
    /// (`DEFAULT_BUNDLE_THRESHOLD`), and an insertion anchored on the first tract's last base
    /// crosses exactly [`EDGE_REACH_BP`] bases to reach the second.
    ///
    /// The read carries `AC` plus 16 bases inserted on the first tract's last base and a SNP on
    /// the gap's last base. Rule 2 for the first tract moves the `AC` inside it; rule 1 for the
    /// second then moves the 16 left on the edge onto the second tract. Rule 1 for the second
    /// tract alone judges the whole 18-base insertion, which it does not move. So the walk puts
    /// the 16 bases on the second tract's first base, where it drops an insertion anchored on
    /// its region's last base, and the second tract's STR path sees them outside its tract:
    /// nobody counts them.
    #[test]
    fn two_tracts_fifteen_bases_apart_leave_one_alignment_beside_the_second() {
        // 0-based: pad 0–9, `(AC)6` 10–21, gap 22–36, `(TG)6` 37–48, pad 49–60.
        let reference: &[u8] = b"GATTCGTAGCACACACACACACGTCAGGTACCATTGATGTGTGTGTGTGCATGCAGTCAGT";
        let gap = &reference[22..37];
        let mut gap_read = gap.to_vec();
        gap_read[14] = b'C'; // the SNP on the gap's last base, `A` read as `C`
        let rest = [gap_read.clone(), b"T".to_vec()].concat();
        let seq = [
            bases(reference, 0, 22),
            b"AC".to_vec(),
            rest,
            gap_read,
            bases(reference, 37, 61),
        ]
        .concat();
        let read = vec![M(22), I(18), M(39)];
        let first = ground(reference, 10, 21, 2);
        let second = ground(reference, 37, 48, 2);

        // The SNP/indel walk over the gap: the tract before, then the tract after.
        let mut walked = read.clone();
        place_length_changes_on_the_tract(&mut walked, &seq, 0, &first);
        place_length_changes_on_the_tract(&mut walked, &seq, 0, &second);
        // The second tract's STR path.
        let mut measured = read.clone();
        place_length_changes_on_the_tract(&mut measured, &seq, 0, &second);

        /// The length of the insertion anchored on the base before `tract.first`, if any.
        fn on_the_edge(cigar: &[CigarOp], tract: &TractGround<'_>) -> Option<u32> {
            op_starts(cigar, 0)
                .zip(cigar)
                .find_map(|((ref_at, _), op)| match *op {
                    CigarOp::Insertion(len) if ref_at == tract.first => Some(len),
                    _ => None,
                })
        }
        assert_eq!(
            on_the_edge(&walked, &second),
            on_the_edge(&measured, &second),
            "walked {walked:?}, measured {measured:?}"
        );
    }

    /// **A read whose CIGAR spells matches and mismatches as `=` and `X` gets the same rewrite as
    /// one spelling them `M`.** Case 1's read as `pbmm2`, or `minimap2 --eqx`, writes it: the
    /// mismatch at 0-based 39 is an `X` that splits the block after the insertion in three. Both
    /// rules look only at `M` blocks, so neither path rewrites such a read, and issue 1 stays
    /// unfixed for that input.
    #[test]
    fn a_read_with_eq_and_x_operations_is_rewritten_as_its_m_spelling_is() {
        use CigarOp::{SeqMatch as Eq, SeqMismatch as X};
        let seq = [
            bases(CASE1, 19, 38),
            b"AC".to_vec(),
            bases(CASE1, 38, 39),
            b"C".to_vec(),
            bases(CASE1, 40, 80),
        ]
        .concat();
        let tract = ground(CASE1, 40, 57, 2);
        let mut cigar = vec![Eq(19), I(2), Eq(1), X(1), Eq(40)];
        assert!(changed(&mut cigar, &seq, 19, &tract), "{cigar:?}");
        assert_eq!(cigar, vec![M(21), I(2), M(40)]);
        // With no indel beside the tract, the `=`/`X` spelling is kept.
        let mut cigar = vec![Eq(20), X(1), Eq(40)];
        let seq = [bases(CASE1, 19, 39), b"C".to_vec(), bases(CASE1, 40, 80)].concat();
        assert!(!changed(&mut cigar, &seq, 19, &tract));
        assert_eq!(cigar, vec![Eq(20), X(1), Eq(40)]);
    }

    /// A rewrite rule 2 did not make reports no leftover: rule 1's move, and no rewrite at all.
    #[test]
    fn only_rule_2_reports_a_leftover() {
        let seq = [
            bases(CASE1, 19, 38),
            b"AC".to_vec(),
            bases(CASE1, 38, 39),
            b"C".to_vec(),
            bases(CASE1, 40, 80),
        ]
        .concat();
        let tract = ground(CASE1, 40, 57, 2);
        let mut cigar = vec![M(19), I(2), M(42)];
        let moved = place_length_changes_on_the_tract(&mut cigar, &seq, 19, &tract);
        assert!(moved.changed && !moved.leftover_looks_misread);
        let mut cigar = vec![M(61)];
        let seq = bases(CASE1, 19, 80);
        let none = place_length_changes_on_the_tract(&mut cigar, &seq, 19, &tract);
        assert!(!none.changed && !none.leftover_looks_misread);
    }
}
