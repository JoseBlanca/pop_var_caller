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
//! window record is flagged). Removing a call here changes nobody's input, because the rule never
//! reads its own verdicts: every record is judged against the same set, so the order records are
//! decided in cannot matter.
//!
//! **Why the filter's flags do not count.** Where the filter flags most records of a stretch, the
//! few it keeps sit among positions that would read as uncalled, and the rule would remove them
//! for the filter's verdicts rather than for anything their own reads show. On 63 tomato accessions
//! over 80 regions that removed 1,407 records, 22 of them with five or more homozygous carriers —
//! inbred lines, where a real variant is mostly homozygous; counting flagged records as calls
//! removes 924, 2 with five or more. On HG002 it costs some false calls removed: at 10x, 112 false
//! against 21 true instead of 127 against 21 (`doc/devel/reports/foreign_diff_2026-12-06.md` §4).
//! `PVC_FOREIGN_FLAGGED_CALLED=0` makes a flagged record no call, the analysis's definition.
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
//! Spec: `doc/devel/ng/spec/hidden_paralog_filter.md` §12.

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
    /// **Whether a record this filter flags still counts as a call** for the rule — yes unless
    /// the experiment switch `PVC_FOREIGN_FLAGGED_CALLED=0` says otherwise
    /// ([`flagged_records_count_as_calls`]).
    pub flagged_records_count_as_calls: bool,
}

/// **Whether a record the hidden-duplication filter flags counts as a call** when the rule asks
/// whether a position carries one: yes, so the rule never acts on the filter's own verdicts (the
/// module notes say why). `PVC_FOREIGN_FLAGGED_CALLED=0` makes the rule's "called" the run's
/// output instead — an experiment switch, not an interface.
#[must_use]
pub fn flagged_records_count_as_calls() -> bool {
    std::env::var_os("PVC_FOREIGN_FLAGGED_CALLED").is_none_or(|value| value != "0")
}

impl RecordPlaces {
    /// The window record of the flank record at `index`, or `None` where it is not one.
    fn window_record_of(&self, index: usize) -> Option<usize> {
        self.flank_records
            .binary_search_by_key(&index, |&(flank, _)| flank)
            .ok()
            .map(|at| self.flank_records[at].1)
    }

    /// **Whether the run writes the record at `index` before this rule**, given whether the
    /// hidden-duplication filter flags each record.
    fn written(&self, index: usize, flagged: &impl Fn(usize) -> bool) -> bool {
        match self.window_record_of(index) {
            Some(window) => flagged(window),
            None => self.flagged_records_count_as_calls || !flagged(index),
        }
    }

    /// **Whether a record the run writes covers `position` on `contig`.**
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
                    && self.written(index, flagged)
            })
    }
}

/// **Whether the rule removes a record** on `contig` with these shared differences, given where
/// every record sits and which the hidden-duplication filter flags. The gate is the caller's.
pub fn removes(
    het: &HetSharedDifferences,
    contig: u32,
    places: &RecordPlaces,
    flagged: impl Fn(usize) -> bool,
) -> bool {
    if het.samples.is_empty() {
        return false;
    }
    let failing = het
        .samples
        .iter()
        .filter(|(_, positions)| {
            positions
                .iter()
                .any(|&position| !places.is_called(contig, u64::from(position), &flagged))
        })
        .count();
    failing >= 1 && failing as f64 >= SHARE_OF_JUDGED_SAMPLES * f64::from(het.testable_samples)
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
            flagged_records_count_as_calls: false,
        }
    }

    fn het(testable: u32, samples: &[(u32, &[u32])]) -> HetSharedDifferences {
        HetSharedDifferences {
            testable_samples: testable,
            samples: samples.iter().map(|&(s, p)| (s, p.into())).collect(),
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
    fn a_neighbour_the_hidden_duplication_filter_flags_is_no_call() {
        let places = places(&[(1_000, 1), (1_050, 1)]);
        assert!(removes(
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
}
