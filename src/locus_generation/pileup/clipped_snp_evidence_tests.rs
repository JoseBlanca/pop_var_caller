//! **The clipped-substitution rule end to end through the walker**
//! ([`clipped_snp_evidence`](super::super::clipped_snp_evidence)): a substitution at
//! [`SNP`] in unique sequence, shown by aligned reads and by reads whose soft clip covers it.

use std::sync::Arc;

use super::super::clipped_snp_evidence::ClippedSnpRule;
use super::super::tests::{MockFasta, snp_read};
use super::super::{CigarOp, MateRole, PreparedRead, WalkerConfig};
use super::*;
use crate::locus_generation::ReadWitness;

type Locus = SampleLocusObservations;

const CONTIG_LEN: usize = 1_000;
/// The substitution's position, 1-based.
const SNP: u32 = 500;

/// Random bases, the same every run.
fn reference_bases() -> Vec<u8> {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    (0..CONTIG_LEN)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

/// The reference at 1-based positions `from..=to`.
fn seg(from: u32, to: u32) -> Vec<u8> {
    reference_bases()[from as usize - 1..to as usize].to_vec()
}

/// A base that is not the reference's at `SNP`.
fn alt() -> u8 {
    let reference = reference_bases()[SNP as usize - 1];
    if reference == b'A' { b'C' } else { b'A' }
}

/// The carrier's sequence at 1-based positions `from..=to`: the reference with `alt()` at `SNP`.
fn carrier(from: u32, to: u32) -> Vec<u8> {
    let mut bases = seg(from, to);
    if (from..=to).contains(&SNP) {
        bases[(SNP - from) as usize] = alt();
    }
    bases
}

fn read(name: &str, start: u32, cigar: Vec<CigarOp>, seq: Vec<u8>, qual: Vec<u8>) -> PreparedRead {
    let mut read = snp_read(name, start, &seq, &qual);
    let span: u32 = cigar
        .iter()
        .map(|op| match *op {
            CigarOp::Match(n) | CigarOp::Deletion(n) => n,
            _ => 0,
        })
        .sum();
    read.alignment_end = start + span - 1;
    read.cigar = cigar;
    read
}

/// A 100-base read aligned from `start`, showing the carrier's or the reference's bases.
fn aligned(name: &str, start: u32, carries: bool) -> PreparedRead {
    let bases = if carries {
        carrier(start, start + 99)
    } else {
        seg(start, start + 99)
    };
    read(name, start, vec![CigarOp::Match(100)], bases, vec![30; 100])
}

/// A forward read whose alignment starts `after` bases past `SNP`, with its left soft clip —
/// its 5′ end — reaching `before` bases before `SNP`: the carrier's bases, `clip_q` at `SNP`.
fn left_clipped(name: &str, after: u32, before: u32, clip_q: u8) -> PreparedRead {
    let start = SNP + after;
    let clip_from = SNP - before;
    let clip = start - clip_from;
    let mut seq = carrier(clip_from, start - 1);
    seq.extend(seg(start, start + 99));
    let mut qual = vec![30; clip as usize];
    qual[before as usize] = clip_q;
    qual.extend([30; 100]);
    read(
        name,
        start,
        vec![CigarOp::SoftClip(clip), CigarOp::Match(100)],
        seq,
        qual,
    )
}

/// A read aligned up to `before` bases before `SNP`, its right soft clip reaching `after` bases
/// past it: the 5′ end when the read is reverse.
fn right_clipped(name: &str, before: u32, after: u32, reverse: bool) -> PreparedRead {
    let end = SNP - before;
    let start = end - 99;
    let clip = before + after;
    let mut seq = seg(start, end);
    seq.extend(carrier(end + 1, SNP + after));
    let mut read = read(
        name,
        start,
        vec![CigarOp::Match(100), CigarOp::SoftClip(clip)],
        seq,
        vec![30; 100 + clip as usize],
    );
    read.is_reverse_strand = reverse;
    read
}

/// Reference reads around the substitution, so the locus has reference evidence.
fn reference_reads() -> Vec<PreparedRead> {
    vec![
        aligned("r1", 430, false),
        aligned("r2", 440, false),
        aligned("r3", 450, false),
    ]
}

fn rule() -> ClippedSnpRule {
    ClippedSnpRule {
        needs_reference_read: false,
        min_matching_bases: 3,
        five_prime_only: true,
    }
}

fn config(rule: Option<ClippedSnpRule>) -> WalkerConfig {
    WalkerConfig {
        clipped_snp_rule: rule,
        ..WalkerConfig::default()
    }
}

fn walk(mut reads: Vec<PreparedRead>, config: &WalkerConfig) -> Vec<Locus> {
    reads.sort_by_key(|read| read.alignment_start);
    let reference = MockFasta::new(std::str::from_utf8(&reference_bases()).expect("ASCII"));
    let mut walker = run(reads, &reference, config);
    walker
        .by_ref()
        .map(|item| item.expect("the walk succeeds"))
        .collect()
}

/// Reads showing `alt()` at the substitution's locus, and how many fragments name it.
fn variant_reads(loci: &[Locus]) -> (u32, usize) {
    let found: Vec<&Locus> = loci
        .iter()
        .filter(|locus| locus.region.start.get() == u64::from(SNP))
        .collect();
    assert_eq!(found.len(), 1, "one locus at the substitution: {loci:#?}");
    assert_eq!(found[0].region.end.get(), u64::from(SNP), "one base wide");
    found[0]
        .observations
        .iter()
        .filter(|o| *o.bases == [alt()] && matches!(o.read_witness, ReadWitness::Complete))
        .fold((0, 0), |(reads, chains), o| {
            (reads + o.num_obs, chains + o.chain_ids.len())
        })
}

/// **The rule on and off.** One aligned read shows the substitution and one read shows it in
/// its 5′ clip, the other clipped bases matching the reference: on, the locus has two variant
/// reads, each its own fragment; off, one.
#[test]
fn a_five_prime_clip_completes_a_second_variant_read() {
    let mut reads = reference_reads();
    reads.push(aligned("a1", 460, true));
    reads.push(left_clipped("clip", 2, 3, 30));
    assert_eq!(
        variant_reads(&walk(reads.clone(), &config(Some(rule())))),
        (2, 2)
    );
    assert_eq!(variant_reads(&walk(reads, &config(None))), (1, 1));
}

/// **A clipped read never creates evidence alone**: with no aligned read showing the
/// substitution, the clipped read is not counted and the locus shows no variant read.
#[test]
fn a_clip_without_an_aligned_variant_read_adds_nothing() {
    let mut reads = reference_reads();
    reads.push(left_clipped("clip", 2, 3, 30));
    assert_eq!(variant_reads(&walk(reads, &config(Some(rule())))), (0, 0));
}

/// **Clipped reads cannot outweigh aligned evidence**: one aligned variant read and three
/// clipped ones give two variant reads; two aligned give four.
#[test]
fn clipped_reads_are_capped_at_the_aligned_count() {
    let mut reads = reference_reads();
    reads.push(aligned("a1", 460, true));
    for name in ["c1", "c2", "c3"] {
        reads.push(left_clipped(name, 2, 3, 30));
    }
    assert_eq!(
        variant_reads(&walk(reads.clone(), &config(Some(rule())))),
        (2, 2)
    );
    reads.push(aligned("a2", 470, true));
    assert_eq!(variant_reads(&walk(reads, &config(Some(rule())))), (4, 4));
}

/// **The clip must otherwise match the reference, over enough bases.** A second mismatch in the
/// clip, too few matching bases, or a clipped base below Phred 20 each leave the read out.
#[test]
fn a_clip_that_does_not_pass_the_tests_is_left_out() {
    let base = || {
        let mut reads = reference_reads();
        reads.push(aligned("a1", 460, true));
        reads
    };
    // Another mismatch, one base after the substitution.
    let mut mismatched = left_clipped("clip", 3, 2, 30);
    let at = 3;
    mismatched.seq[at] = if mismatched.seq[at] == b'A' {
        b'C'
    } else {
        b'A'
    };
    // Two matching bases where three are asked for.
    let short = left_clipped("clip", 1, 2, 30);
    let low_quality = left_clipped("clip", 2, 3, 19);
    for (case, clipped) in [
        ("mismatch", mismatched),
        ("short", short),
        ("low", low_quality),
    ] {
        let mut reads = base();
        reads.push(clipped);
        assert_eq!(
            variant_reads(&walk(reads, &config(Some(rule())))),
            (1, 1),
            "{case}"
        );
    }
    // The same short clip passes a floor of two.
    let mut reads = base();
    reads.push(left_clipped("clip", 1, 2, 30));
    let floor_two = ClippedSnpRule {
        min_matching_bases: 2,
        ..rule()
    };
    assert_eq!(
        variant_reads(&walk(reads, &config(Some(floor_two)))),
        (2, 2)
    );
}

/// **Only the 5′ end, unless both are asked for.** A right clip is the 5′ end of a reverse read
/// and the 3′ end of a forward one.
#[test]
fn a_three_prime_clip_counts_only_when_both_ends_are_used() {
    let both = ClippedSnpRule {
        five_prime_only: false,
        ..rule()
    };
    for (reverse, rule, counted) in [
        (true, rule(), true),
        (false, rule(), false),
        (false, both, true),
    ] {
        let mut reads = reference_reads();
        reads.push(aligned("a1", 460, true));
        reads.push(right_clipped("clip", 2, 3, reverse));
        let expected = if counted { (2, 2) } else { (1, 1) };
        assert_eq!(
            variant_reads(&walk(reads, &config(Some(rule)))),
            expected,
            "reverse {reverse}, five-prime only {}",
            rule.five_prime_only
        );
    }
}

/// **The heterozygote-only form needs an aligned reference read.** Without one the clipped read
/// is not counted; with one it is.
#[test]
fn the_heterozygote_only_form_needs_a_reference_read() {
    let het = ClippedSnpRule {
        needs_reference_read: true,
        ..rule()
    };
    let reads = vec![aligned("a1", 460, true), left_clipped("clip", 2, 3, 30)];
    assert_eq!(
        variant_reads(&walk(reads.clone(), &config(Some(het)))),
        (1, 1)
    );
    assert_eq!(
        variant_reads(&walk(reads.clone(), &config(Some(rule())))),
        (2, 2)
    );
    let mut with_reference = reads;
    with_reference.extend(reference_reads());
    assert_eq!(
        variant_reads(&walk(with_reference, &config(Some(het)))),
        (2, 2)
    );
}

/// **One read of a fragment**: a clipped read whose mate is already in the locus is not
/// counted.
#[test]
fn a_clipped_read_whose_mate_is_in_the_locus_is_not_counted() {
    let mut mate = aligned("pair", 460, true);
    mate.mate_role = MateRole::FirstOfPair;
    let mut clipped = left_clipped("pair", 2, 3, 30);
    clipped.mate_role = MateRole::SecondOfPair;
    let mut reads = reference_reads();
    reads.extend([aligned("a1", 450, true), mate, clipped.clone()]);
    assert_eq!(variant_reads(&walk(reads, &config(Some(rule())))), (2, 2));

    clipped.qname = Arc::from("solo");
    clipped.mate_role = MateRole::Solo;
    let mut mate = aligned("pair", 460, true);
    mate.mate_role = MateRole::Solo;
    let mut reads = reference_reads();
    reads.extend([aligned("a1", 450, true), mate, clipped]);
    assert_eq!(variant_reads(&walk(reads, &config(Some(rule())))), (3, 3));
}

/// **The output stays in coordinate order and every locus is handed over once**, with the rule
/// on and loci held behind the substitution's.
#[test]
fn the_held_locus_keeps_coordinate_order() {
    let mut reads = reference_reads();
    reads.push(aligned("a1", 460, true));
    reads.push(left_clipped("clip", 2, 3, 30));
    let on = walk(reads.clone(), &config(Some(rule())));
    let off = walk(reads, &config(None));
    let starts = |loci: &[Locus]| {
        loci.iter()
            .map(|l| l.region.start.get())
            .collect::<Vec<_>>()
    };
    assert!(starts(&on).windows(2).all(|w| w[0] < w[1]), "ascending");
    assert_eq!(starts(&on), starts(&off), "the same loci");
}

/// **A clipped read's charge is looked up in its recalibration table.** The variant reads of the
/// first test, the clipped one given a table that doubles every error and a mapping term too small
/// to decide: the variant observation's summed charge rises by ln 2, the clipped read's share.
#[test]
fn a_clipped_read_takes_its_tables_error() {
    let variant_charge = |table: Arc<crate::read::quality_errors::RecalibrationTable>| {
        let mut reads = reference_reads();
        reads.push(aligned("a1", 460, true));
        let mut clipped = left_clipped("clip", 2, 3, 30);
        clipped.mq_log_err = -20.0;
        clipped.quality_errors = table;
        reads.push(clipped);
        let loci = walk(reads, &config(Some(rule())));
        loci.iter()
            .filter(|locus| locus.region.start.get() == u64::from(SNP))
            .flat_map(|locus| locus.observations.iter())
            .filter(|o| *o.bases == [alt()])
            .map(|o| o.q_sum.nats())
            .sum::<f64>()
    };
    let identity =
        variant_charge(crate::read::quality_errors::RecalibrationTable::shared_identity());
    let doubled = variant_charge(Arc::new(
        crate::read::quality_errors::RecalibrationTable::scaled_identity(2.0),
    ));
    let step = 1.0 / crate::types::SummedLogError::STEPS_PER_NAT as f64;
    assert!(
        (doubled - identity - std::f64::consts::LN_2).abs() <= 2.0 * step,
        "{identity} with the identity, {doubled} doubled"
    );
}
