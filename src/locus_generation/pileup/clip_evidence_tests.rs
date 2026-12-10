//! **The clip rule end to end through the walker** ([`partial_rescore`](super::super::partial_rescore)):
//! a 12-base deletion in unique sequence, read by reads that cross it, reads that stop at it with
//! the deletion in their soft clips, and reads whose clips alone reach it.
//!
//! The deletion removes positions 501..=512, anchored on 500, so the locus the walk builds is
//! 500..=512 and its deletion allele is the anchor base alone. A carrier's sequence is the
//! reference up to 500 and then from 513 on.

use std::sync::Arc;

use super::super::tests::{MockFasta, snp_read};
use super::super::{CigarOp, MateRole, PreparedRead, WalkerConfig};
use super::*;
use crate::locus_generation::{ReadWitness, SequenceObservation};
use crate::types::{ContigId, GenomeRegion, Position};

type Locus = SampleLocusObservations;

const CONTIG_LEN: usize = 1_400;
const ANCHOR: u32 = 500;
const DELETED: u32 = 12;
/// The first reference base after the deletion.
const AFTER: u32 = ANCHOR + DELETED + 1;

/// A reference with no repeat at the deletion: random bases, with the two pairs that would let
/// the deletion slide made to differ.
fn reference_bases() -> Vec<u8> {
    let mut state: u64 = 0x2545_F491_4F6C_DD1D;
    let mut bases: Vec<u8> = (0..CONTIG_LEN)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect();
    for (a, b) in [(ANCHOR, AFTER - 1), (ANCHOR + 1, AFTER)] {
        let (a, b) = (a as usize - 1, b as usize - 1);
        if bases[a] == bases[b] {
            bases[b] = if bases[b] == b'A' { b'C' } else { b'A' };
        }
    }
    bases
}

fn reference() -> MockFasta {
    MockFasta::new(std::str::from_utf8(&reference_bases()).expect("ASCII"))
}

/// The reference at 1-based positions `from..=to`.
fn seg(from: u32, to: u32) -> Vec<u8> {
    reference_bases()[from as usize - 1..to as usize].to_vec()
}

/// `n` bases of a carrier's sequence following reference position `end` (at most `ANCHOR`).
fn carrier_after(end: u32, n: usize) -> Vec<u8> {
    let bases = reference_bases();
    let mut out = Vec::with_capacity(n);
    let mut p = end + 1;
    while out.len() < n {
        if p > ANCHOR && p < AFTER {
            p = AFTER;
        }
        out.push(bases[p as usize - 1]);
        p += 1;
    }
    out
}

/// `n` bases of a carrier's sequence preceding reference position `start` (at least `AFTER`).
fn carrier_before(start: u32, n: usize) -> Vec<u8> {
    let bases = reference_bases();
    let mut out = Vec::with_capacity(n);
    let mut p = start - 1;
    while out.len() < n {
        if p > ANCHOR && p < AFTER {
            p = ANCHOR;
        }
        out.push(bases[p as usize - 1]);
        p -= 1;
    }
    out.reverse();
    out
}

fn ref_span(cigar: &[CigarOp]) -> u32 {
    cigar
        .iter()
        .map(|op| match *op {
            CigarOp::Match(n)
            | CigarOp::SeqMatch(n)
            | CigarOp::SeqMismatch(n)
            | CigarOp::Deletion(n)
            | CigarOp::Skip(n) => n,
            _ => 0,
        })
        .sum()
}

fn read(name: &str, start: u32, cigar: Vec<CigarOp>, seq: Vec<u8>, qual: Vec<u8>) -> PreparedRead {
    let mut read = snp_read(name, start, &seq, &qual);
    read.alignment_end = start + ref_span(&cigar) - 1;
    read.cigar = cigar;
    read
}

/// A read of the reference, `len` bases from `start`.
fn ref_read(name: &str, start: u32, len: u32) -> PreparedRead {
    read(
        name,
        start,
        vec![CigarOp::Match(len)],
        seg(start, start + len - 1),
        vec![30; len as usize],
    )
}

/// A 100-base carrier aligned across the deletion.
fn carrier(name: &str, start: u32) -> PreparedRead {
    let left = ANCHOR - start + 1;
    let right = 100 - left;
    let mut seq = seg(start, ANCHOR);
    seq.extend(seg(AFTER, AFTER + right - 1));
    read(
        name,
        start,
        vec![
            CigarOp::Match(left),
            CigarOp::Deletion(DELETED),
            CigarOp::Match(right),
        ],
        seq,
        vec![30; 100],
    )
}

/// A read aligned 100 bases up to `end`, with `clip` bases soft-clipped after it.
fn right_clipped(name: &str, end: u32, clip: Vec<u8>, clip_q: u8) -> PreparedRead {
    let start = end - 99;
    let n = clip.len();
    let mut seq = seg(start, end);
    seq.extend(clip);
    let mut qual = vec![30; 100];
    qual.extend(std::iter::repeat_n(clip_q, n));
    read(
        name,
        start,
        vec![CigarOp::Match(100), CigarOp::SoftClip(n as u32)],
        seq,
        qual,
    )
}

/// A read aligned 100 bases from `start`, with `clip` bases soft-clipped before it.
fn left_clipped(name: &str, start: u32, clip: Vec<u8>, clip_q: u8) -> PreparedRead {
    let n = clip.len();
    let mut seq = clip;
    seq.extend(seg(start, start + 99));
    let mut qual = vec![clip_q; n];
    qual.extend([30; 100]);
    read(
        name,
        start,
        vec![CigarOp::SoftClip(n as u32), CigarOp::Match(100)],
        seq,
        qual,
    )
}

/// Three carriers and three reference reads crossing the locus whole.
fn crossing_reads() -> Vec<PreparedRead> {
    vec![
        carrier("c1", 431),
        ref_read("r1", 436, 100),
        carrier("c2", 441),
        ref_read("r2", 446, 100),
        carrier("c3", 451),
        ref_read("r3", 456, 100),
    ]
}

fn sorted(mut reads: Vec<PreparedRead>) -> Vec<PreparedRead> {
    reads.sort_by_key(|read| read.alignment_start);
    reads
}

fn on() -> WalkerConfig {
    WalkerConfig::default()
}

fn off() -> WalkerConfig {
    WalkerConfig {
        clipped_partials_min_indel_len: None,
        ..WalkerConfig::default()
    }
}

fn walk(reads: Vec<PreparedRead>, config: &WalkerConfig) -> Vec<Locus> {
    let reference = reference();
    let mut walker = run(sorted(reads), &reference, config);
    walker
        .by_ref()
        .map(|item| item.expect("the walk succeeds"))
        .collect()
}

fn the_locus(loci: &[Locus]) -> &Locus {
    let found: Vec<&Locus> = loci
        .iter()
        .filter(|locus| locus.region.start.get() == u64::from(ANCHOR))
        .collect();
    assert_eq!(found.len(), 1, "one locus at the anchor: {loci:#?}");
    assert_eq!(
        found[0].region.end.get(),
        u64::from(AFTER - 1),
        "the locus spans the deletion"
    );
    found[0]
}

fn observation<'a>(locus: &'a Locus, bases: &[u8]) -> Option<&'a SequenceObservation> {
    locus
        .observations
        .iter()
        .find(|observation| &*observation.bases == bases)
}

fn is_partial(observation: &SequenceObservation) -> bool {
    matches!(observation.read_witness, ReadWitness::Partial { .. })
}

/// The deletion allele followed by `n - 1` bases of the reference after the locus: what a
/// left-anchored carrier's kept bases are.
fn deletion_then_after(n: usize) -> Vec<u8> {
    carrier_after(ANCHOR - 1, n)
}

/// A read with the deletion in its clip, aligned up to the anchor: what it shows from the
/// anchor on, aligned base and clip.
fn partial_carrier(name: &str, clip_q: u8) -> PreparedRead {
    right_clipped(name, ANCHOR, carrier_after(ANCHOR, 10), clip_q)
}

/// A read aligned from the first base after the locus, the deletion's last 8 bases of flank in
/// its clip.
fn clip_only_carrier(name: &str) -> PreparedRead {
    left_clipped(name, AFTER, carrier_before(AFTER, 8), 30)
}

/// **The rule itself, on and off.** On, the partial read that stopped at the anchor gains the
/// 10 bases of its clip, and the read whose clip alone reaches the locus becomes a partial read
/// flush to its right border. Off, the first shows only its aligned base and the second is not
/// in the locus at all.
#[test]
fn a_clip_showing_the_deletion_counts_for_a_partial_read_and_a_clip_only_read() {
    let mut reads = crossing_reads();
    reads.push(partial_carrier("partial", 30));
    reads.push(clip_only_carrier("clip_only"));

    let loci = walk(reads.clone(), &on());
    let locus = the_locus(&loci);
    let extended =
        observation(locus, &deletion_then_after(11)).expect("the partial read carries its clip");
    assert!(is_partial(extended) && extended.num_obs == 1);
    let added =
        observation(locus, &carrier_before(AFTER, 8)).expect("the clip-only read is in the locus");
    let ReadWitness::Partial { positions } = &added.read_witness else {
        panic!("a clip-only read stays partial: {added:?}");
    };
    assert!(
        positions.is_flush_right(crate::locus_generation::LocusLen::from_positions(13))
            && !positions.is_flush_left(),
        "flush to the border its alignment holds"
    );

    let loci = walk(reads, &off());
    let locus = the_locus(&loci);
    assert!(observation(locus, &deletion_then_after(11)).is_none());
    assert!(observation(locus, &carrier_before(AFTER, 8)).is_none());
    assert!(
        locus
            .observations
            .iter()
            .any(|o| is_partial(o) && *o.bases == *seg(ANCHOR, ANCHOR)),
        "the partial read shows its aligned base alone: {locus:#?}"
    );
}

/// A clip that fits neither the reference nor the deletion leaves the read as the walk minted
/// it: the same observation as with the rule off.
#[test]
fn a_clip_that_fits_neither_allele_is_left_as_minted() {
    let reference = reference_bases();
    // At every position a base that is neither the reference's nor the carrier's.
    let junk: Vec<u8> = (0..10)
        .map(|i| {
            let not = [
                reference[ANCHOR as usize + i],
                reference[AFTER as usize - 1 + i],
            ];
            *b"ACGT"
                .iter()
                .find(|b| !not.contains(b))
                .expect("four bases")
        })
        .collect();
    let mut reads = crossing_reads();
    reads.push(right_clipped("junk", ANCHOR, junk, 30));
    let with_rule = walk(reads.clone(), &on());
    let without = walk(reads, &off());
    assert_eq!(the_locus(&with_rule), the_locus(&without));
}

/// A read whose mate already crossed the locus is not added from its clip: one fragment, one
/// observation. The same two reads as two fragments are both counted.
#[test]
fn a_clip_only_read_whose_mate_is_in_the_locus_is_not_added() {
    let mut mate_in_locus = ref_read("pair", 470, 100);
    mate_in_locus.mate_role = MateRole::FirstOfPair;
    let mut clip_mate = clip_only_carrier("pair");
    clip_mate.mate_role = MateRole::SecondOfPair;
    let mut reads = crossing_reads();
    reads.extend([mate_in_locus.clone(), clip_mate.clone()]);
    let loci = walk(reads, &on());
    assert!(observation(the_locus(&loci), &carrier_before(AFTER, 8)).is_none());

    let mut solo = clip_mate;
    solo.qname = Arc::from("solo");
    solo.mate_role = MateRole::Solo;
    let mut reads = crossing_reads();
    reads.extend([mate_in_locus, solo]);
    let loci = walk(reads, &on());
    assert!(observation(the_locus(&loci), &carrier_before(AFTER, 8)).is_some());
}

/// **Review finding 1: the two mates of one fragment are not both extended.** Mate one stops at
/// the anchor with the deletion in its clip; mate two starts six bases before the locus's end
/// with the reference in its clip. Neither shares a position with the other, so both are
/// partial reads of the locus and both used to gain their clips — one molecule counted twice.
/// The mate whose kept bases have the higher lowest quality is extended, the other stays as
/// minted.
#[test]
fn of_two_mates_stopping_in_the_locus_only_one_is_extended() {
    let pair = |q_one: u8, q_two: u8| {
        let mut one = right_clipped("frag", ANCHOR, carrier_after(ANCHOR, 10), q_one);
        one.mate_role = MateRole::FirstOfPair;
        let mut two = left_clipped("frag", ANCHOR + 7, seg(ANCHOR + 1, ANCHOR + 6), q_two);
        two.mate_role = MateRole::SecondOfPair;
        let mut reads = crossing_reads();
        reads.extend([one, two]);
        walk(reads, &on())
    };
    let one_extended = deletion_then_after(11);
    let two_extended = seg(ANCHOR + 1, ANCHOR + DELETED);
    let two_minted = seg(ANCHOR + 7, ANCHOR + DELETED);

    let loci = pair(30, 20);
    let locus = the_locus(&loci);
    assert!(observation(locus, &one_extended).is_some(), "{locus:#?}");
    assert!(observation(locus, &two_extended).is_none(), "{locus:#?}");
    assert!(observation(locus, &two_minted).is_some(), "{locus:#?}");

    let loci = pair(20, 35);
    let locus = the_locus(&loci);
    assert!(observation(locus, &one_extended).is_none(), "{locus:#?}");
    assert!(observation(locus, &two_extended).is_some(), "{locus:#?}");
}

/// **Review finding 2: a folded read extended by its clip takes the clip's error.** Its aligned
/// bases are Q30 and its clip Q5; the walk minted it at Q30 (capped by its mapping quality),
/// and it now counts at Q5, as a read added from its clip alone would.
#[test]
fn a_partial_read_extended_by_a_low_quality_clip_takes_the_clips_error() {
    let mut reads = crossing_reads();
    let partial = partial_carrier("low", 5);
    let mq_log_err = partial.mq_log_err;
    reads.push(partial);
    let loci = walk(reads, &on());
    let extended = observation(the_locus(&loci), &deletion_then_after(11)).expect("extended");
    let expected = crate::types::SummedLogError::from_nats(super::super::minted_ln_read_error(
        &crate::read::quality_errors::RecalibrationTable::identity(),
        5,
        mq_log_err,
    ));
    assert_eq!(extended.q_sum, expected);
    assert_ne!(
        expected,
        crate::types::SummedLogError::from_nats(super::super::minted_ln_read_error(
            &crate::read::quality_errors::RecalibrationTable::identity(),
            30,
            mq_log_err
        )),
        "the two qualities must mint different errors for this to test anything"
    );
}

/// **The clip's charge is looked up in the read's recalibration table.** The partial read above,
/// its clip Q5, extended once with the identity table and once with a table that doubles every
/// error: the doubled read is charged ln 2 more.
#[test]
fn a_partial_read_extended_by_its_clip_takes_its_tables_error() {
    let charge = |table: Arc<crate::read::quality_errors::RecalibrationTable>| {
        let mut reads = crossing_reads();
        let mut partial = partial_carrier("low", 5);
        partial.quality_errors = table;
        reads.push(partial);
        let loci = walk(reads, &on());
        observation(the_locus(&loci), &deletion_then_after(11))
            .expect("extended")
            .q_sum
            .nats()
    };
    let identity = charge(crate::read::quality_errors::RecalibrationTable::shared_identity());
    let doubled = charge(Arc::new(
        crate::read::quality_errors::RecalibrationTable::scaled_identity(2.0),
    ));
    let step = 1.0 / crate::types::SummedLogError::STEPS_PER_NAT as f64;
    assert!(
        (doubled - identity - std::f64::consts::LN_2).abs() <= step,
        "{identity} with the identity, {doubled} doubled"
    );
}

/// Loci closed while the deletion's locus is held come out behind it, in coordinate order, and
/// the same loci come out with the rule off.
#[test]
fn loci_behind_a_held_locus_keep_coordinate_order() {
    let mut reads = crossing_reads();
    reads.push(clip_only_carrier("clip_only"));
    reads.extend((0..12).map(|i| ref_read(&format!("tile{i}"), 300 + 60 * i, 100)));
    let with_rule = walk(reads.clone(), &on());
    let starts: Vec<u64> = with_rule.iter().map(|l| l.region.start.get()).collect();
    assert!(starts.is_sorted(), "{starts:?}");
    let without: Vec<u64> = walk(reads, &off())
        .iter()
        .map(|l| l.region.start.get())
        .collect();
    assert_eq!(starts, without);
}

/// A locus still held when the next chromosome begins is judged with the reads there are, and
/// goes out before the next chromosome's loci.
#[test]
fn a_held_locus_is_released_at_a_chromosome_change() {
    let text = String::from_utf8(reference_bases()).expect("ASCII");
    let reference = MockFasta::with_chromosomes(&[&text, &text]);
    let mut reads = sorted({
        let mut reads = crossing_reads();
        reads.push(clip_only_carrier("clip_only"));
        reads
    });
    let mut next_chromosome = ref_read("chr1", 20, 100);
    next_chromosome.chrom_id = 1;
    reads.push(next_chromosome);
    let mut walker = run(reads, &reference, &on());
    let loci: Vec<Locus> = walker.by_ref().map(|item| item.expect("walks")).collect();
    let order: Vec<(u32, u64)> = loci
        .iter()
        .map(|l| (l.region.contig.get(), l.region.start.get()))
        .collect();
    assert!(order.is_sorted(), "{order:?}");
    let on_chr0: Vec<Locus> = loci
        .into_iter()
        .filter(|l| l.region.contig.get() == 0)
        .collect();
    assert!(observation(the_locus(&on_chr0), &carrier_before(AFTER, 8)).is_some());
}

/// A read source like the generator's: pointed at a segment, it serves every read overlapping
/// the segment widened by `CLIP_REACH_LIMIT` before it and a halo after it.
struct WidenedSource {
    reads: Vec<PreparedRead>,
    span: Option<(u32, u32)>,
    served: usize,
}

impl Iterator for WidenedSource {
    type Item = PreparedRead;

    fn next(&mut self) -> Option<PreparedRead> {
        let (from, to) = self.span?;
        while let Some(read) = self.reads.get(self.served) {
            self.served += 1;
            if read.alignment_start <= to && read.alignment_end >= from {
                return Some(read.clone());
            }
        }
        None
    }
}

impl RegionReadSource for WidenedSource {
    type Error = std::convert::Infallible;

    fn move_to_region(&mut self, region: GenomeRegion) -> Result<(), Self::Error> {
        let start = region.start.get() as u32;
        let from = start
            .saturating_sub(super::super::partial_rescore::CLIP_REACH_LIMIT)
            .max(1);
        self.span = Some((from, region.end.get() as u32 + 5_000));
        self.served = 0;
        Ok(())
    }
}

/// Walk `segments` one after another with one walker, keeping each segment's own loci.
fn walk_segments(reads: Vec<PreparedRead>, segments: &[(u32, u32)]) -> Vec<Locus> {
    let reference = reference();
    let source = WidenedSource {
        reads: sorted(reads),
        span: None,
        served: 0,
    };
    let mut walker = PileupWalker::new(source, &reference, &on());
    let mut loci = Vec::new();
    for &(start, end) in segments {
        let region = GenomeRegion {
            contig: ContigId(0),
            start: Position(u64::from(start)),
            end: Position(u64::from(end)),
        };
        walker
            .move_to_region(region, end, None)
            .expect("the source cannot fail");
        loci.extend(
            walker
                .by_ref()
                .map(|item| item.expect("walks"))
                .filter(|l| (u64::from(start)..=u64::from(end)).contains(&l.region.start.get())),
        );
    }
    loci
}

/// The locus with its chain ids taken out: they are labels, numbered differently by walks that
/// admitted different reads before.
fn without_chain_ids(locus: &Locus) -> Locus {
    let mut locus = locus.clone();
    locus.chain_id_base = 0;
    for observation in &mut locus.observations {
        observation.chain_ids.clear();
    }
    locus
}

/// **Review finding 4: what a locus is judged with does not depend on where the genome was cut
/// into regions.** Two reads reach the deletion only through their clips: one whose alignment
/// ends ten bases before the locus, one whose alignment starts 17 bases after it. Cut just
/// before the locus, the first ends before the region; cut just after it, the second starts
/// after the region. Either way the locus comes out exactly as from a walk with no cut.
#[test]
fn a_locus_at_a_region_edge_is_judged_as_without_the_cut() {
    let mut reads = crossing_reads();
    reads.push(right_clipped(
        "before",
        ANCHOR - 10,
        carrier_after(ANCHOR - 10, 30),
        30,
    ));
    reads.push(left_clipped(
        "after",
        AFTER + 17,
        carrier_before(AFTER + 17, 30),
        30,
    ));
    let whole = walk(reads.clone(), &on());
    let expected = without_chain_ids(the_locus(&whole));
    assert!(
        observation(&expected, &deletion_then_after(21)).is_some(),
        "the read ending before the locus counts: {expected:#?}"
    );
    assert!(
        observation(&expected, &carrier_before(AFTER, 13)).is_some(),
        "the read starting after the locus counts: {expected:#?}"
    );

    let last = CONTIG_LEN as u32;
    for cut in [ANCHOR - 5, AFTER + 8] {
        let loci = walk_segments(reads.clone(), &[(1, cut - 1), (cut, last)]);
        assert_eq!(
            without_chain_ids(the_locus(&loci)),
            expected,
            "cut at {cut}"
        );
    }
}

/// **Review finding 7: the clipped bases between a read's alignment and the locus must be the
/// reference's.** The read's alignment ends ten bases before the locus; with the nine clipped
/// bases before it right, its clip counts; with one of them wrong, the read is shifted and does
/// not.
#[test]
fn a_clip_wrong_before_the_locus_is_not_added() {
    let good = carrier_after(ANCHOR - 10, 30);
    let mut bad = good.clone();
    bad[3] = if bad[3] == b'A' { b'C' } else { b'A' };
    for (clip, counts) in [(good, true), (bad, false)] {
        let mut reads = crossing_reads();
        reads.push(right_clipped("gap", ANCHOR - 10, clip, 30));
        let loci = walk(reads, &on());
        assert_eq!(
            observation(the_locus(&loci), &deletion_then_after(21)).is_some(),
            counts
        );
    }
}

/// **Review finding 9: no read from its clip alone where the read cap set reads aside.** Six
/// reads cover the anchor and the cap keeps five a position there; the clip-only read, which
/// the cap never ranked, is not added. At a cap of seven, the deepest position's depth, it is.
#[test]
fn a_capped_locus_gets_no_clip_only_read() {
    let mut reads = crossing_reads();
    reads.push(clip_only_carrier("clip_only"));
    for (cap, added) in [(5, false), (7, true)] {
        let config = WalkerConfig {
            max_reads_per_position: cap,
            ..on()
        };
        let reference = reference();
        let mut walker = run(sorted(reads.clone()), &reference, &config);
        let loci: Vec<Locus> = walker.by_ref().map(|item| item.expect("walks")).collect();
        assert_eq!(
            walker.summary().column_depth_truncations > 0,
            !added,
            "the cap fires at five and not at seven, the deepest position"
        );
        assert_eq!(
            observation(the_locus(&loci), &carrier_before(AFTER, 8)).is_some(),
            added,
            "cap {cap}"
        );
    }
}

/// **Review finding 8: a read is kept after it leaves only while it can still be used.** At
/// every step of the walk, each kept read has a soft clip and still reaches the first position
/// a locus still to be judged can start at. A read reaching far (to 530) leaves first and one
/// reaching less far (to 470) after it, so pruning only from the front of the queue would keep
/// the second behind the first while the deletion's locus is held.
#[test]
fn a_kept_read_is_forgotten_once_no_locus_can_use_it() {
    let mut reads = crossing_reads();
    reads.push(right_clipped("far", 450, carrier_after(450, 80), 30));
    reads.push(right_clipped("near", 460, seg(461, 470), 30));
    reads.extend((0..14).map(|i| ref_read(&format!("tile{i}"), 300 + 60 * i, 100)));
    let reference = reference();
    let mut walker = run(sorted(reads), &reference, &on());
    let mut steps = 0;
    let mut saw_one_kept = false;
    while let Some(item) = walker.next() {
        item.expect("walks");
        steps += 1;
        let state = &walker.state;
        // The tiles cover the walk to 1,179 without a gap, so the walker has stepped one
        // position since it last pruned, which it did one position behind itself.
        if state.walker_pos > 1_100 {
            break;
        }
        let hold = state.clip_hold.as_deref().expect("the rule is on");
        let mut needed_from = state.walker_pos.saturating_sub(2);
        if let Some(anchor) = state.open_records.first_open_anchor() {
            needed_from = needed_from.min(anchor);
        }
        for held in &hold.held {
            if let HeldLocus::Waiting { record, .. } = held {
                needed_from = needed_from.min(record.pos);
            }
        }
        for kept in &hold.retained {
            saw_one_kept = true;
            assert!(
                super::super::partial_rescore::has_soft_clip(&kept.read),
                "{} has no clip and was kept",
                kept.read.qname
            );
            assert!(
                super::super::partial_rescore::clipped_reach(&kept.read).1 >= needed_from,
                "{} reaches {} and was kept with nothing to judge before {needed_from}",
                kept.read.qname,
                super::super::partial_rescore::clipped_reach(&kept.read).1,
            );
        }
    }
    assert!(steps > 100 && saw_one_kept);
}

/// **A read ending before the region is kept for its clip and not admitted** (review finding
/// 4). Asked for from `CLIP_REACH_LIMIT` bases before the region, the source also serves reads
/// the region would not have had; admitted, they would take part in the walk — its chain ids,
/// its read cap, its counters — as they never did with the rule off. So the walk admits only
/// the reads reaching the region, and keeps the one whose clip reaches the locus for its clip.
#[test]
fn a_read_ending_before_the_region_is_kept_for_its_clip_and_not_admitted() {
    let mut reads = crossing_reads();
    reads.push(right_clipped(
        "before",
        ANCHOR - 10,
        carrier_after(ANCHOR - 10, 30),
        30,
    ));
    reads.push(ref_read("unclipped_before", 380, 100));
    let start = ANCHOR - 5;
    let reaching_the_region = reads.iter().filter(|r| r.alignment_end >= start).count();

    let reference = reference();
    let source = WidenedSource {
        reads: sorted(reads),
        span: None,
        served: 0,
    };
    let mut walker = PileupWalker::new(source, &reference, &on());
    let region = GenomeRegion {
        contig: ContigId(0),
        start: Position(u64::from(start)),
        end: Position(CONTIG_LEN as u64),
    };
    walker
        .move_to_region(region, CONTIG_LEN as u32, None)
        .expect("the source cannot fail");
    let loci: Vec<Locus> = walker.by_ref().map(|item| item.expect("walks")).collect();
    assert_eq!(walker.summary().reads_admitted, reaching_the_region as u64);
    assert!(observation(the_locus(&loci), &deletion_then_after(21)).is_some());
}
