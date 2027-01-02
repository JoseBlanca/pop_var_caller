//! **The shared-difference rule**: remove a heterozygous call two of whose variant read pairs
//! share a difference from the reference where the run calls no variant, at a record the
//! hidden-duplication filter already finds somewhat likely to be a duplication.
//!
//! Reads from another copy of the sequence carry that copy's own differences; reads of a real
//! variant do not. The walk lists, for each variant, the positions where two or more of its read
//! pairs share a difference ([`SequenceObservation::shared_differences`](crate::locus_generation::SequenceObservation::shared_differences)).
//! Most are the variant's neighbouring heterozygotes on the same chromosome copy, which carry
//! calls of their own. One where **no record is written** is the trace of another copy.
//!
//! # "Where the run calls no variant", decided once
//!
//! **A position is called when a record the run parked covers it**, `POS` to the end of `REF`:
//! every record that passed the site-quality floor, **whether or not the hidden-duplication filter
//! flags it** (a window record's flank changes count where they are written, which is where their
//! window record is flagged). The rule never reads its own verdicts: every record is judged against
//! the same set, so the order records are decided in cannot matter.
//!
//! **Why a flagged record still counts as a call** (version 2 of the rule, chosen by the owner on
//! 2026-12-06). Where the filter flags most records of a stretch, the few it keeps sit among
//! positions that would read as uncalled, and counting flagged records as no call (version 1) would
//! remove them for the filter's verdicts on their neighbours rather than for their own reads. That
//! cost shows in inbred cohorts, where a real variant is mostly homozygous: on 63 tomato accessions
//! thinned to about 3x, 85 of the 312 records version 1 removes and version 2 keeps have five or more
//! homozygous carriers. Version 1's gain is small: on HG002 chromosomes 19–22 it removes 12 more false
//! heterozygous SNP calls at 30x (and 9 more true ones) and 16 more false at ~10x
//! (`doc/devel/reports/merge_candidate_2026-12-06.md`; `doc/devel/reports/foreign_diff_2026-12-06.md`).
//!
//! # Where the run did not look
//!
//! **A listed position outside the regions the run walked is unknown**: it neither makes the call
//! fail nor counts as called. A read pair over a call near a region's edge reaches past it, and
//! pvc writes no record where it does not walk, so a real neighbouring variant there would read as
//! uncalled. On GIAB's tandem-repeat benchmark (50,000 regions averaging 122 bases, HG002 at 5x)
//! that removed 78 true calls for 7 false ones; calling the same regions widened by 800 bases and
//! scoring only the originals, the rule removed 0 true and 4 false
//! (`doc/devel/reports/combined_tr_shift_2026-12-06.md`). A run over whole contigs walks every
//! position a read can show, so there nothing changes.
//!
//! # The gate
//!
//! The rule alone removes more true calls than false ones: on HG002 at 30x, over every
//! heterozygous SNP call on chromosomes 19–22, 964 true against 457 false
//! (`doc/devel/reports/low_share_hets_linkage_2026-12-06.md` §9.2). Most of those true calls sit
//! beside an unwritten difference in ordinary sequence. So it acts only where the record's
//! `PARALOG_POST` is at least [`DEFAULT_GATE`].
//!
//! # A cohort
//!
//! Each sample's read pairs are counted apart, because a read pair belongs to one sample. A
//! record is removed when the samples whose variant read pairs share an uncalled difference are
//! at least [`SHARE_OF_JUDGED_SAMPLES`] of the samples the rule can judge there (heterozygous
//! for one alternative, shown by two or more reads), and at least one. At one sample that is the
//! per-sample rule. In a cohort, a real variant in duplicated sequence whose one carrier happens
//! to sit beside an uncalled difference is kept, while a duplication whose carriers fail the
//! test together is removed: at 30x two in three false heterozygotes behind the gate fail it,
//! and one true one in seventy.
//!
//! **A sample is not judged when its outcome hangs on positions the run did not walk**: none of
//! its listed positions is uncalled inside the walked regions, and at least one lies outside them
//! (2026-12-06). It is taken out of the samples the rule can judge, rather than counted as
//! passing, because its reads say nothing either way about the positions that decide it. Counted
//! as passing, the samples near a region's edge would outvote, on no evidence, the samples whose
//! reads do show an uncalled difference inside the region.
//!
//! Spec: `doc/devel/ng/spec/hidden_paralog_filter.md` §12.

use crate::region_typing::GenomeRegions;
use crate::vcf::HetSharedDifferences;

/// **The smallest `PARALOG_POST` at which the rule acts**: 1 in 1,000. The analysis chose 1 in
/// 10,000 on chromosomes 19 and 22; at about 10x that threshold removes 130 true calls for 220
/// false ones on the four chromosomes, against 30 for 143 at 1 in 1,000, which was then carried
/// with all four chromosomes in view (report §9.2).
pub const DEFAULT_GATE: f64 = 1e-3;

/// **The share of the judged samples that must fail for a record to go** — see the module notes.
/// Unmeasured in a cohort: chosen between the share of false heterozygotes behind the gate that
/// fail at 10x (45 in 100) and the share of true ones that fail at 30x (1.4 in 100).
pub const SHARE_OF_JUDGED_SAMPLES: f64 = 0.25;

/// How far before a position a record may start and still be asked whether it covers it.
/// A record longer than this — a long repeat tract — covering a listed position from further
/// back is not seen, and the position counts as uncalled.
const LONGEST_COVERING_RECORD: u64 = 10_000;

/// **The gate in force, or `None` when the rule is off.** `PVC_FOREIGN_GATE` sets it: `off`
/// turns the rule off, a number replaces [`DEFAULT_GATE`]. An experiment switch, not an
/// interface — the way fix A's are.
///
/// # Panics
///
/// On a value that is neither `off` nor a number from 0 to 1.
#[must_use]
pub fn gate_in_force() -> Option<f64> {
    match std::env::var("PVC_FOREIGN_GATE") {
        Err(_) => Some(DEFAULT_GATE),
        Ok(value) if value == "off" => None,
        Ok(value) => {
            let gate: f64 = value
                .parse()
                .ok()
                .filter(|gate: &f64| (0.0..=1.0).contains(gate))
                .unwrap_or_else(|| {
                    panic!("PVC_FOREIGN_GATE={value} is not `off` or a number from 0 to 1")
                });
            Some(gate)
        }
    }
}

/// **What the share-of-pairs rule does to a sample it holds at** (research,
/// `impl_plan/read_stray_fingerprint.md`, "the share rule").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShareAction {
    /// The sample's genotype is written as no call, `./.`.
    NoCall,
    /// The allele is taken from the sample: its genotype is written homozygous for the reference,
    /// the one genotype left at a sample holding the reference and that allele alone.
    Reference,
}

/// **The share-of-pairs rule's action, or `None` when the rule is off** (the default).
/// `PVC_FOREIGN_SHARE` sets it: `nocall` or `ref`. An experiment switch, not an interface.
///
/// # Panics
///
/// On any other value.
#[must_use]
pub fn share_action_in_force() -> Option<ShareAction> {
    static ACTION: std::sync::OnceLock<Option<ShareAction>> = std::sync::OnceLock::new();
    *ACTION.get_or_init(|| match std::env::var("PVC_FOREIGN_SHARE") {
        Err(_) => None,
        Ok(value) => match value.as_str() {
            "off" => None,
            "nocall" => Some(ShareAction::NoCall),
            "ref" => Some(ShareAction::Reference),
            _ => panic!("PVC_FOREIGN_SHARE={value} is not `off`, `nocall` or `ref`"),
        },
    })
}

/// **The fewest marked variant pairs the share-of-pairs rule acts on**: two, the least that can
/// share a difference.
pub const SHARE_RULE_LEAST_MARKED_PAIRS: usize = 2;

/// **The samples the share-of-pairs rule holds at**, by their index in the run's sample order:
/// those at least half of whose variant read pairs, and at least
/// [`SHARE_RULE_LEAST_MARKED_PAIRS`], carry a listed difference at a position inside the walked
/// regions that no record covers. Measured as a site condition on HG002 at 30x (the plan's night
/// of 2026-12-15): it holds at 1,148 of 5,336 false SNPs and about 500 of 2.04 million true
/// heterozygous SNP calls. Judged per sample, with no gate.
pub fn samples_held_by_share(
    het: &HetSharedDifferences,
    contig: u32,
    places: &RecordPlaces,
    flagged: impl Fn(usize) -> bool,
) -> Vec<u32> {
    let mut held = Vec::new();
    for ((sample, positions), masks) in het.samples.iter().zip(&het.pair_masks) {
        let mut uncalled = 0u32;
        for (bit, &position) in positions.iter().enumerate().take(32) {
            let position = u64::from(position);
            if !places.is_called(contig, position, &flagged) && places.was_walked(contig, position)
            {
                uncalled |= 1 << bit;
            }
        }
        if uncalled == 0 {
            continue;
        }
        let marked = masks.iter().filter(|&&mask| mask & uncalled != 0).count();
        if marked >= SHARE_RULE_LEAST_MARKED_PAIRS && 2 * marked >= masks.len() {
            held.push(*sample);
        }
    }
    held
}

/// **A VCF line with the genotypes of `samples` (indices in the run's sample order) rewritten**
/// as `action` says: each allele of the `GT` field made `.` or `0`, separators kept. `GT` is the
/// first `FORMAT` key wherever it is written; a line without it, or without the sample's column,
/// is returned unchanged.
#[must_use]
pub fn rewrite_genotypes(line: &[u8], samples: &[u32], action: ShareAction) -> Vec<u8> {
    let columns: Vec<&[u8]> = line.split(|&byte| byte == b'\t').collect();
    if columns.len() < 10 || !columns[8].starts_with(b"GT") {
        return line.to_vec();
    }
    let allele = match action {
        ShareAction::NoCall => b'.',
        ShareAction::Reference => b'0',
    };
    let mut out = Vec::with_capacity(line.len());
    for (at, column) in columns.iter().enumerate() {
        if at > 0 {
            out.push(b'\t');
        }
        let rewritten = at >= 9 && samples.contains(&((at - 9) as u32));
        if !rewritten {
            out.extend_from_slice(column);
            continue;
        }
        let gt_end = column
            .iter()
            .position(|&byte| byte == b':' || byte == b'\n')
            .unwrap_or(column.len());
        let mut in_allele = false;
        for &byte in &column[..gt_end] {
            if byte == b'/' || byte == b'|' {
                out.push(byte);
                in_allele = false;
            } else if !in_allele {
                out.push(allele);
                in_allele = true;
            }
        }
        out.extend_from_slice(&column[gt_end..]);
    }
    out
}

/// **Where every parked record sits**, in spill order: what the rule asks to know whether a
/// position carries a call. Filled by pass two; 16 bytes a record beside the 12 the windowed
/// duplication rate already keeps (4 here are new).
#[derive(Debug, Default)]
pub struct RecordPlaces {
    /// Each record's contig.
    pub contigs: Vec<u32>,
    /// Each record's written position.
    pub positions: Vec<u64>,
    /// The length of each record's `REF`.
    pub ref_lens: Vec<u32>,
    /// Each flank record's index with its window record's, ascending by the first.
    pub flank_records: Vec<(usize, usize)>,
    /// **The regions the run walked**, or `None` where it is not known and every position counts
    /// as walked. A listed position outside them is unknown to the rule (see the module notes).
    pub walked: Option<GenomeRegions>,
}

impl RecordPlaces {
    /// The window record of the flank record at `index`, or `None` where it is not one.
    fn window_record_of(&self, index: usize) -> Option<usize> {
        self.flank_records
            .binary_search_by_key(&index, |&(flank, _)| flank)
            .ok()
            .map(|at| self.flank_records[at].1)
    }

    /// **Whether the record at `index` counts as a call for this rule**, given whether the
    /// hidden-duplication filter flags each record: a flank record where its window record is
    /// flagged (that is where it is written), any other record whether flagged or not.
    fn counts_as_call(&self, index: usize, flagged: &impl Fn(usize) -> bool) -> bool {
        match self.window_record_of(index) {
            Some(window) => flagged(window),
            None => true,
        }
    }

    /// **Whether the run walked `position` on `contig`**: true where no regions are recorded.
    /// One binary search over the regions, which are sorted and do not overlap.
    fn was_walked(&self, contig: u32, position: u64) -> bool {
        let Some(walked) = &self.walked else {
            return true;
        };
        let spans = walked.spans();
        // The first region that does not end before `(contig, position)`.
        let at =
            spans.partition_point(|span| (span.chrom_id, u64::from(span.end)) < (contig, position));
        spans
            .get(at)
            .is_some_and(|span| span.chrom_id == contig && u64::from(span.start) <= position)
    }

    /// **Whether a record that counts as a call covers `position` on `contig`.**
    fn is_called(&self, contig: u32, position: u64, flagged: &impl Fn(usize) -> bool) -> bool {
        let first_after = {
            // The first record past `(contig, position)`, by binary search on the pair.
            let (mut lo, mut hi) = (0usize, self.contigs.len());
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                if (self.contigs[mid], self.positions[mid]) <= (contig, position) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            lo
        };
        (0..first_after)
            .rev()
            .take_while(|&index| {
                self.contigs[index] == contig
                    && self.positions[index] + LONGEST_COVERING_RECORD >= position
            })
            .any(|index| {
                self.positions[index] + u64::from(self.ref_lens[index].max(1)) > position
                    && self.counts_as_call(index, flagged)
            })
    }
}

/// **Whether the rule removes a record** on `contig` with these shared differences, given where
/// every record sits and which the hidden-duplication filter flags. The gate is the caller's.
///
/// Each listed sample either **fails** (a position inside the walked regions that no record
/// covers), **passes** (every position covered by a record), or **is not judged** (none fails,
/// and at least one lies outside the walked regions). Samples not judged leave the count of
/// samples the rule can judge.
pub fn removes(
    het: &HetSharedDifferences,
    contig: u32,
    places: &RecordPlaces,
    flagged: impl Fn(usize) -> bool,
) -> bool {
    if het.samples.is_empty() {
        return false;
    }
    let (mut failing, mut not_judged) = (0u32, 0u32);
    for (_, positions) in &het.samples {
        let mut outside = false;
        let fails = positions.iter().any(|&position| {
            let position = u64::from(position);
            if places.is_called(contig, position, &flagged) {
                false
            } else if places.was_walked(contig, position) {
                true
            } else {
                outside = true;
                false
            }
        });
        if fails {
            failing += 1;
        } else if outside {
            not_judged += 1;
        }
    }
    let judged = het.testable_samples.saturating_sub(not_judged);
    failing >= 1 && f64::from(failing) >= SHARE_OF_JUDGED_SAMPLES * f64::from(judged)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Records at `(position, ref length)` on contig 0.
    fn places(records: &[(u64, u32)]) -> RecordPlaces {
        RecordPlaces {
            contigs: vec![0; records.len()],
            positions: records.iter().map(|&(p, _)| p).collect(),
            ref_lens: records.iter().map(|&(_, l)| l).collect(),
            flank_records: Vec::new(),
            walked: None,
        }
    }

    /// `places`, walked only over these 1-based inclusive stretches of contig 0, on a contig of
    /// 10,000 bases.
    fn walked_over(mut places: RecordPlaces, stretches: &[(u32, u32)]) -> RecordPlaces {
        let bounds = [crate::regions::ContigBounds {
            name: "chr1",
            length: 10_000,
        }];
        let spans = stretches
            .iter()
            .map(|&(start, end)| crate::regions::Region {
                chrom_id: 0,
                start,
                end,
            })
            .collect();
        places.walked = Some(GenomeRegions::from_normalized_spans(spans, &bounds).unwrap());
        places
    }

    fn het(testable: u32, samples: &[(u32, &[u32])]) -> HetSharedDifferences {
        HetSharedDifferences {
            testable_samples: testable,
            samples: samples.iter().map(|&(s, p)| (s, p.into())).collect(),
            pair_masks: Vec::new(),
        }
    }

    #[test]
    fn a_shared_difference_with_no_record_removes_the_call() {
        let places = places(&[(1_000, 1), (1_050, 1)]);
        // 1,050 carries a record, 1,100 does not.
        assert!(!removes(&het(1, &[(0, &[1_050])]), 0, &places, |_| false));
        assert!(removes(
            &het(1, &[(0, &[1_050, 1_100])]),
            0,
            &places,
            |_| false
        ));
    }

    #[test]
    fn a_record_covering_the_position_from_before_counts_as_a_call() {
        // A deletion at 1,040 whose REF runs to 1,059.
        let places = places(&[(1_000, 1), (1_040, 20)]);
        assert!(!removes(&het(1, &[(0, &[1_055])]), 0, &places, |_| false));
        assert!(removes(&het(1, &[(0, &[1_060])]), 0, &places, |_| false));
    }

    #[test]
    fn a_neighbour_the_hidden_duplication_filter_flags_still_counts_as_a_call() {
        let places = places(&[(1_000, 1), (1_050, 1)]);
        assert!(!removes(
            &het(1, &[(0, &[1_050])]),
            0,
            &places,
            |index| index == 1
        ));
    }

    #[test]
    fn a_flank_record_counts_only_where_its_window_record_is_flagged() {
        let mut places = places(&[(1_000, 1), (1_040, 30), (1_050, 1)]);
        places.flank_records = vec![(2, 1)];
        assert!(!removes(&het(1, &[(0, &[1_050])]), 0, &places, |_| false));
        // The window record unflagged covers 1,050 itself; flagged, the flank record does.
        assert!(!removes(
            &het(1, &[(0, &[1_050])]),
            0,
            &places,
            |index| index == 1
        ));
    }

    #[test]
    fn a_cohort_needs_a_quarter_of_the_judged_samples_to_fail() {
        let places = places(&[(1_000, 1)]);
        assert!(removes(&het(4, &[(0, &[1_100])]), 0, &places, |_| false));
        assert!(!removes(&het(5, &[(0, &[1_100])]), 0, &places, |_| false));
        assert!(removes(
            &het(8, &[(0, &[1_100]), (3, &[1_200])]),
            0,
            &places,
            |_| false
        ));
    }

    /// `het`, with each listed sample's pair masks.
    fn het_with_masks(testable: u32, samples: &[(u32, &[u32], &[u32])]) -> HetSharedDifferences {
        HetSharedDifferences {
            testable_samples: testable,
            samples: samples.iter().map(|&(s, p, _)| (s, p.into())).collect(),
            pair_masks: samples.iter().map(|&(_, _, m)| m.into()).collect(),
        }
    }

    #[test]
    fn the_share_rule_holds_where_half_the_pairs_carry_an_uncalled_difference() {
        // 1,050 carries a record, 1,100 does not.
        let places = places(&[(1_000, 1), (1_050, 1)]);
        let positions: &[u32] = &[1_050, 1_100];
        // Two of four pairs carry 1,100 (bit 1): held.
        let het = het_with_masks(1, &[(0, positions, &[0b10, 0b11, 0b01, 0])]);
        assert_eq!(samples_held_by_share(&het, 0, &places, |_| false), vec![0]);
        // Two of five: not.
        let het = het_with_masks(1, &[(0, positions, &[0b10, 0b11, 0b01, 0, 0])]);
        assert!(samples_held_by_share(&het, 0, &places, |_| false).is_empty());
        // One of one: below two pairs.
        let het = het_with_masks(1, &[(0, positions, &[0b10])]);
        assert!(samples_held_by_share(&het, 0, &places, |_| false).is_empty());
        // Every pair carries only the called position: not.
        let het = het_with_masks(1, &[(0, positions, &[0b01, 0b01, 0b01])]);
        assert!(samples_held_by_share(&het, 0, &places, |_| false).is_empty());
        // Per sample, in a cohort.
        let het = het_with_masks(
            3,
            &[
                (0, positions, &[0b01, 0b01]),
                (2, positions, &[0b10, 0b10, 0]),
            ],
        );
        assert_eq!(samples_held_by_share(&het, 0, &places, |_| false), vec![2]);
    }

    #[test]
    fn a_held_sample_s_genotype_is_rewritten_and_no_other() {
        let line = b"chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t0/1:30\t1|0:20\t0/12:5";
        assert_eq!(
            rewrite_genotypes(line, &[0, 2], ShareAction::NoCall),
            b"chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t./.:30\t1|0:20\t./.:5".to_vec()
        );
        assert_eq!(
            rewrite_genotypes(line, &[1], ShareAction::Reference),
            b"chr1\t100\t.\tA\tC\t30\tPASS\t.\tGT:GQ\t0/1:30\t0|0:20\t0/12:5".to_vec()
        );
        assert_eq!(
            rewrite_genotypes(
                b"c\t1\t.\tA\tC\t3\t.\t.\tGT\t0/1\n",
                &[0],
                ShareAction::NoCall
            ),
            b"c\t1\t.\tA\tC\t3\t.\t.\tGT\t./.\n".to_vec()
        );
        let no_gt = b"chr1\t100\t.\tA\tC\t30\tPASS\t.\tGQ\t30";
        assert_eq!(
            rewrite_genotypes(no_gt, &[0], ShareAction::NoCall),
            no_gt.to_vec()
        );
    }

    #[test]
    fn the_share_rule_ignores_positions_outside_the_walked_regions() {
        let places = walked_over(places(&[(1_000, 1)]), &[(900, 1_099)]);
        let het = het_with_masks(1, &[(0, &[1_200], &[1, 1, 1])]);
        assert!(samples_held_by_share(&het, 0, &places, |_| false).is_empty());
    }

    #[test]
    fn nothing_listed_removes_nothing() {
        let places = places(&[(1_000, 1)]);
        assert!(!removes(&het(3, &[]), 0, &places, |_| false));
    }

    #[test]
    fn another_contig_does_not_cover() {
        let mut places = places(&[(1_000, 1), (1_050, 1)]);
        places.contigs[1] = 1;
        assert!(removes(&het(1, &[(0, &[1_050])]), 0, &places, |_| false));
    }

    #[test]
    fn a_position_outside_the_walked_regions_does_not_remove_the_call() {
        // The run walked 900 to 1,099; 1,100 lies past the region's end, where nothing is written.
        let one_record = walked_over(places(&[(1_000, 1)]), &[(900, 1_099)]);
        assert!(!removes(&het(1, &[(0, &[1_100])]), 0, &one_record, |_| {
            false
        }));
        // Beside a called position it still does not.
        let two_records = walked_over(places(&[(1_000, 1), (1_050, 1)]), &[(900, 1_099)]);
        assert!(!removes(
            &het(1, &[(0, &[1_050, 1_100])]),
            0,
            &two_records,
            |_| false
        ));
    }

    #[test]
    fn an_uncalled_position_inside_the_walked_regions_still_removes_the_call() {
        let places = walked_over(places(&[(1_000, 1)]), &[(900, 1_099), (2_000, 2_099)]);
        // Inside the region, uncalled: removed, whatever lies outside beside it.
        assert!(removes(&het(1, &[(0, &[1_050])]), 0, &places, |_| false));
        assert!(removes(
            &het(1, &[(0, &[1_050, 1_500])]),
            0,
            &places,
            |_| false
        ));
        // Inside another walked region of the same contig.
        assert!(removes(&het(1, &[(0, &[2_000])]), 0, &places, |_| false));
        // Both ends of a region are inside it.
        assert!(removes(&het(1, &[(0, &[900])]), 0, &places, |_| false));
        assert!(removes(&het(1, &[(0, &[1_099])]), 0, &places, |_| false));
        assert!(!removes(&het(1, &[(0, &[899])]), 0, &places, |_| false));
    }

    #[test]
    fn a_record_outside_the_walked_regions_still_counts_as_a_call() {
        // A deletion written from inside the region whose REF runs past its end.
        let places = walked_over(places(&[(1_090, 20)]), &[(900, 1_099)]);
        assert!(!removes(&het(1, &[(0, &[1_105])]), 0, &places, |_| false));
    }

    #[test]
    fn a_cohort_sample_with_only_outside_positions_is_not_judged() {
        let places = walked_over(places(&[(1_000, 1)]), &[(900, 1_099)]);
        // Four samples can be judged; one fails inside the region, one has only a position
        // outside it. Not counting the second, one of three fails, which reaches a quarter.
        let cohort = het(4, &[(0, &[1_050]), (2, &[1_200])]);
        assert!(removes(&cohort, 0, &places, |_| false));
        // With five, one fails of four judged: still a quarter.
        let cohort = het(5, &[(0, &[1_050]), (2, &[1_200])]);
        assert!(removes(&cohort, 0, &places, |_| false));
        // Six, one of five: below a quarter. Had the outside sample failed, two of six would go.
        let cohort = het(6, &[(0, &[1_050]), (2, &[1_200])]);
        assert!(!removes(&cohort, 0, &places, |_| false));
        // A sample with only outside positions never counts as failing.
        assert!(!removes(
            &het(2, &[(0, &[1_200]), (1, &[1_300])]),
            0,
            &places,
            |_| false
        ));
    }

    #[test]
    fn without_walked_regions_every_position_counts_as_walked() {
        let places = places(&[(1_000, 1)]);
        assert!(removes(&het(1, &[(0, &[1_100])]), 0, &places, |_| false));
    }

    #[test]
    fn a_position_on_a_contig_with_no_walked_region_is_unknown() {
        let places = walked_over(places(&[(1_000, 1)]), &[(900, 1_099)]);
        assert!(!removes(&het(1, &[(0, &[1_050])]), 1, &places, |_| false));
    }
}
