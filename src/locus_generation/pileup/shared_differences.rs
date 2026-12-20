//! **Which differences from the reference two variant read pairs share** — counted in the walk,
//! for the hidden-duplication filter's shared-difference rule
//! (`doc/devel/ng/spec/hidden_paralog_filter.md` §12).
//!
//! # What is counted
//!
//! At each locus, for each non-reference sequence at least two read pairs show, the positions
//! where two or more of those pairs also show one same substitution (the same base at the same
//! position, at base quality 20 or more) within [`SHARED_DIFFERENCE_REACH`] bases of the locus
//! and outside it. The list goes on every observation of that sequence
//! ([`SequenceObservation::shared_differences`]).
//!
//! **Most such positions are the variant's own neighbours**: the read pairs of a heterozygote all
//! come from one copy of the chromosome, so they share that copy's other heterozygous variants.
//! Those carry calls of their own. What marks a false heterozygote is a shared difference *where
//! no call is written* — the trace of another copy's own differences — and that is decided once
//! every record exists, by the hidden-duplication filter's pass three. The walk only lists.
//!
//! # Which reads of a pair count
//!
//! **The reads of the pair that start at or before the locus's last base**: the read overlapping
//! the locus, and its mate where the mate came first. A mate starting after the locus has not
//! reached the walk when the locus is handed over, and holding loci back for it would hold every
//! locus behind them. The rule depends only on the reads, never on when the walk happened to
//! hand a locus over, so the list is the same at any thread count and wherever a region starts.
//! Measured against counting both mates on HG002 chromosomes 19–22 at 30x, the rule removes 233
//! false heterozygous calls and 30 true ones rather than 252 and 38
//! (`doc/devel/reports/foreign_diff_2026-12-06.md` §2).
//!
//! # What is held
//!
//! Only the reads that differ from the reference somewhere, each with its differences, for as
//! long as a locus still to be handed over can reach them: about a read pair's span plus
//! [`SHARED_DIFFERENCE_REACH`] behind the earliest such locus. At 30 reads a position that is a
//! few hundred small entries a sample.

use std::collections::VecDeque;
use std::sync::OnceLock;

use crate::locus_generation::{
    MAX_SHARED_DIFFERENCES, SHARED_DIFFERENCE_REACH, SampleLocusObservations,
};
use crate::types::ChainId;

/// **The sample's own variant positions, for the fingerprint prototype** (`read_stray.md` §3.5,
/// `impl_plan/read_stray_fingerprint.md` step 3): read once from the file `PVC_FINGERPRINT_OWN`
/// names, lines `contig index<TAB>position`, the contig as its 0-based index in the reference's
/// `.fai` order and the position 1-based. `None` without the variable: no read is fingerprinted.
///
/// Research only, and for one sample a walk: step 6 of the plan replaces it with the first pass's
/// genotypes.
pub(crate) fn fingerprint_own_positions() -> Option<&'static [(u32, u32)]> {
    static OWN: OnceLock<Option<Vec<(u32, u32)>>> = OnceLock::new();
    OWN.get_or_init(|| {
        let path = std::env::var_os("PVC_FINGERPRINT_OWN")?;
        let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
            panic!(
                "PVC_FINGERPRINT_OWN: cannot read {}: {error}",
                path.to_string_lossy()
            )
        });
        let mut own: Vec<(u32, u32)> = text
            .lines()
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let mut fields = line.split('\t');
                let parsed = (|| {
                    let contig = fields.next()?.trim().parse().ok()?;
                    let position = fields.next()?.trim().parse().ok()?;
                    Some((contig, position))
                })();
                parsed.unwrap_or_else(|| {
                    panic!("PVC_FINGERPRINT_OWN: a line is not `contig index<TAB>position`: {line}")
                })
            })
            .collect();
        own.sort_unstable();
        own.dedup();
        Some(own)
    })
    .as_deref()
}

/// How far before a locus a read may start and still be looked at: the reach, plus room for
/// a read of up to a thousand bases whose differences fall inside it.
const STORE_REACH: u32 = SHARED_DIFFERENCE_REACH + 1_000;

/// One admitted read that differs from the reference somewhere.
struct StoredRead {
    chrom_id: u32,
    start: u32,
    chain_id: ChainId,
    /// `(1-based position, base index)`, as the misplacement look-ahead found them.
    differences: Vec<(u32, u32)>,
}

/// **The admitted reads' differences, by read pair**, and the count each locus takes from them.
#[derive(Default)]
pub(super) struct SharedDifferenceStore {
    /// In admission order, so by alignment start within a chromosome.
    reads: VecDeque<StoredRead>,
    /// Scratch: one `(position, base, chain id)` per difference a variant pair shows.
    shown: Vec<(u32, u32, ChainId)>,
    /// Scratch: the chain ids showing one sequence, as a set.
    chains: Vec<ChainId>,
    /// Scratch: the shared positions of one sequence.
    shared: Vec<u32>,
    /// Scratch: `(chain id, mask over `shared`)` for each pair carrying a listed position.
    carried: Vec<(ChainId, u32)>,
    /// Scratch: whether each chain of `chains` has been given its mask at this locus.
    masked: Vec<bool>,
}

impl SharedDifferenceStore {
    /// Keep an admitted read's differences under its pair's chain id. A read with none is not
    /// held.
    pub(super) fn admit(
        &mut self,
        chrom_id: u32,
        start: u32,
        chain_id: ChainId,
        differences: Vec<(u32, u32)>,
    ) {
        if differences.is_empty() {
            return;
        }
        self.reads.push_back(StoredRead {
            chrom_id,
            start,
            chain_id,
            differences,
        });
    }

    /// Forget every read: a new region's walk starts afresh.
    pub(super) fn reset(&mut self) {
        self.reads.clear();
    }

    /// Forget the reads no locus still to come can reach: those on another chromosome than
    /// `chrom_id`, and those starting more than the store's reach before `needed_from`, the
    /// first base a locus still to be handed over can start at.
    pub(super) fn forget_before(&mut self, chrom_id: u32, needed_from: u32) {
        while self.reads.front().is_some_and(|read| {
            read.chrom_id != chrom_id || read.start.saturating_add(STORE_REACH) < needed_from
        }) {
            self.reads.pop_front();
        }
    }

    /// Fill `locus`'s [`shared_differences`](crate::locus_generation::SequenceObservation::shared_differences),
    /// sequence by sequence, from the reads held.
    pub(super) fn annotate(&mut self, locus: &mut SampleLocusObservations) {
        if self.reads.is_empty() {
            return;
        }
        let chrom_id = locus.region.contig.get();
        let (Ok(first), Ok(last)) = (
            u32::try_from(locus.region.start.get()),
            u32::try_from(locus.region.end.get()),
        ) else {
            return;
        };
        let reach_from = first.saturating_sub(SHARED_DIFFERENCE_REACH);
        let reach_to = last.saturating_add(SHARED_DIFFERENCE_REACH);
        let read_from = first.saturating_sub(STORE_REACH);
        for at in 0..locus.observations.len() {
            let observation = &locus.observations[at];
            if *observation.bases == *locus.reference_bases
                || !observation.shared_differences.is_empty()
                || locus.observations[..at]
                    .iter()
                    .any(|earlier| earlier.bases == observation.bases)
            {
                // The reference's bases, or a sequence already counted at an earlier entry.
                continue;
            }
            self.chains.clear();
            for same in locus.observations[at..]
                .iter()
                .filter(|other| other.bases == observation.bases)
            {
                self.chains.extend_from_slice(&same.chain_ids);
            }
            self.chains.sort_unstable();
            self.chains.dedup();
            if self.chains.len() < 2 {
                continue;
            }
            self.shown.clear();
            for read in self.reads.iter().rev() {
                if read.chrom_id != chrom_id {
                    continue;
                }
                if read.start < read_from {
                    break;
                }
                if read.start > last || self.chains.binary_search(&read.chain_id).is_err() {
                    continue;
                }
                for &(position, base) in &read.differences {
                    if (reach_from..=reach_to).contains(&position)
                        && !(first..=last).contains(&position)
                    {
                        self.shown.push((position, base, read.chain_id));
                    }
                }
            }
            // One entry a pair: the two mates of an overlapping pair show one difference twice.
            self.shown.sort_unstable();
            self.shown.dedup();
            self.shared.clear();
            let mut run_start = 0;
            while run_start < self.shown.len() {
                let (position, base, _) = self.shown[run_start];
                let run_end = run_start
                    + self.shown[run_start..]
                        .iter()
                        .take_while(|&&(p, b, _)| p == position && b == base)
                        .count();
                if run_end - run_start >= 2 && self.shared.last() != Some(&position) {
                    self.shared.push(position);
                }
                run_start = run_end;
            }
            if self.shared.len() > MAX_SHARED_DIFFERENCES {
                // The nearest to the locus, then back in position order.
                self.shared.sort_by_key(|&position| {
                    (
                        position.abs_diff(first).min(position.abs_diff(last)),
                        position,
                    )
                });
                self.shared.truncate(MAX_SHARED_DIFFERENCES);
                self.shared.sort_unstable();
            }
            if self.shared.is_empty() {
                continue;
            }
            // Which listed positions each pair carries: the pairs of each `(position, base)` run of
            // two or more whose position made the list.
            self.carried.clear();
            let mut run_start = 0;
            while run_start < self.shown.len() {
                let (position, base, _) = self.shown[run_start];
                let run_end = run_start
                    + self.shown[run_start..]
                        .iter()
                        .take_while(|&&(p, b, _)| p == position && b == base)
                        .count();
                if run_end - run_start >= 2
                    && let Ok(bit) = self.shared.binary_search(&position)
                {
                    self.carried.extend(
                        self.shown[run_start..run_end]
                            .iter()
                            .map(|&(_, _, chain)| (chain, 1u32 << bit)),
                    );
                }
                run_start = run_end;
            }
            self.carried.sort_unstable_by_key(|&(chain, _)| chain);
            self.carried.dedup_by(|later, kept| {
                later.0 == kept.0 && {
                    kept.1 |= later.1;
                    true
                }
            });
            self.masked.clear();
            self.masked.resize(self.chains.len(), false);
            let list: Box<[u32]> = self.shared.as_slice().into();
            let bases = locus.observations[at].bases.clone();
            for same in locus.observations[at..]
                .iter_mut()
                .filter(|other| other.bases == bases)
            {
                same.shared_differences = list.clone();
                // One entry per pair, the first observation of these bases that names it.
                let mut masks = Vec::with_capacity(same.chain_ids.len());
                for chain in &same.chain_ids {
                    let Ok(index) = self.chains.binary_search(chain) else {
                        continue;
                    };
                    if std::mem::replace(&mut self.masked[index], true) {
                        continue;
                    }
                    masks.push(
                        self.carried
                            .binary_search_by_key(chain, |&(held, _)| held)
                            .map_or(0, |found| self.carried[found].1),
                    );
                }
                same.shared_difference_masks = masks.into_boxed_slice();
            }
        }
    }

    /// **The read pairs at `locus` carrying the other copy's fingerprint** (`read_stray.md` §3.5),
    /// sorted: for every sequence at the locus, **the reference's included**, the pairs showing it
    /// that share with another pair showing it one same substitution within
    /// [`SHARED_DIFFERENCE_REACH`] bases of the locus and outside it, at a position not in `own`
    /// (the sample's own variants, sorted `(contig, position)`). The reads of a pair that count
    /// are those [`annotate`](Self::annotate) counts.
    pub(super) fn fingerprinted_chains(
        &mut self,
        locus: &SampleLocusObservations,
        own: &[(u32, u32)],
    ) -> Vec<ChainId> {
        let mut fingerprinted = Vec::new();
        if self.reads.is_empty() {
            return fingerprinted;
        }
        let chrom_id = locus.region.contig.get();
        let (Ok(first), Ok(last)) = (
            u32::try_from(locus.region.start.get()),
            u32::try_from(locus.region.end.get()),
        ) else {
            return fingerprinted;
        };
        let reach_from = first.saturating_sub(SHARED_DIFFERENCE_REACH);
        let reach_to = last.saturating_add(SHARED_DIFFERENCE_REACH);
        let read_from = first.saturating_sub(STORE_REACH);
        for at in 0..locus.observations.len() {
            let observation = &locus.observations[at];
            if locus.observations[..at]
                .iter()
                .any(|earlier| earlier.bases == observation.bases)
            {
                continue;
            }
            self.chains.clear();
            for same in locus.observations[at..]
                .iter()
                .filter(|other| other.bases == observation.bases)
            {
                self.chains.extend_from_slice(&same.chain_ids);
            }
            self.chains.sort_unstable();
            self.chains.dedup();
            if self.chains.len() < 2 {
                continue;
            }
            self.shown.clear();
            for read in self.reads.iter().rev() {
                if read.chrom_id != chrom_id {
                    continue;
                }
                if read.start < read_from {
                    break;
                }
                if read.start > last || self.chains.binary_search(&read.chain_id).is_err() {
                    continue;
                }
                for &(position, base) in &read.differences {
                    if (reach_from..=reach_to).contains(&position)
                        && !(first..=last).contains(&position)
                        && own.binary_search(&(chrom_id, position)).is_err()
                    {
                        self.shown.push((position, base, read.chain_id));
                    }
                }
            }
            // One entry a pair, as in `annotate`.
            self.shown.sort_unstable();
            self.shown.dedup();
            let mut run_start = 0;
            while run_start < self.shown.len() {
                let (position, base, _) = self.shown[run_start];
                let run_end = run_start
                    + self.shown[run_start..]
                        .iter()
                        .take_while(|&&(p, b, _)| p == position && b == base)
                        .count();
                if run_end - run_start >= 2 {
                    fingerprinted.extend(self.shown[run_start..run_end].iter().map(|s| s.2));
                }
                run_start = run_end;
            }
        }
        fingerprinted.sort_unstable();
        fingerprinted.dedup();
        fingerprinted
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::locus_generation::{LocusKind, ReadWitness, SequenceObservation};
    use crate::types::{ContigId, GenomeRegion, Position, ReadGroupId, SummedLogError};

    fn observation(bases: &[u8], chains: &[u64]) -> SequenceObservation {
        SequenceObservation {
            misplacement: crate::types::MisplacementSums::NONE,
            classes: crate::read::read_class::ReadClassSplit::none(),
            bases: bases.into(),
            read_witness: ReadWitness::Complete,
            read_group: ReadGroupId(0),
            num_obs: chains.len() as u32,
            num_fwd: 0,
            q_sum: SummedLogError::from_steps(0),
            mapq_sum: 0,
            mapq_sum_sq: 0,
            placed_left: 0,
            num_low_quality: 0,
            chain_ids: chains.to_vec(),
            flank_deletion: crate::locus_generation::FlankDeletion::NONE,
            held_flank: None,
            shared_differences: Box::default(),
            shared_difference_masks: Box::default(),
        }
    }

    fn locus_at(position: u64, observations: Vec<SequenceObservation>) -> SampleLocusObservations {
        SampleLocusObservations {
            region: GenomeRegion {
                contig: ContigId(0),
                start: Position(position),
                end: Position(position),
            },
            reference_bases: b"A".to_vec().into_boxed_slice(),
            observations,
            reads_without_observation: 0,
            reads_discarded_by_cap: 0,
            kind: LocusKind::Generic,
            chain_id_base: 0,
        }
    }

    /// A store holding, for each `(start, chain, differences)`, one read.
    /// One test read: its start, its pair's chain id, and its differences.
    type TestRead<'a> = (u32, u64, &'a [(u32, u32)]);

    fn store_of(reads: &[TestRead<'_>]) -> SharedDifferenceStore {
        let mut store = SharedDifferenceStore::default();
        for &(start, chain, differences) in reads {
            store.admit(0, start, chain, differences.to_vec());
        }
        store
    }

    #[test]
    fn two_variant_pairs_sharing_a_difference_list_its_position() {
        // Pairs 1 and 2 show C at 1,000 and both show T (base 3) at 1,050; pair 3 shows the
        // reference and a difference of its own.
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (1_050, 3)]),
            (960, 2, &[(1_000, 1), (1_050, 3)]),
            (970, 3, &[(1_020, 2)]),
        ]);
        let mut locus = locus_at(
            1_000,
            vec![observation(b"A", &[3]), observation(b"C", &[1, 2])],
        );
        store.annotate(&mut locus);
        assert!(locus.observations[0].shared_differences.is_empty());
        assert_eq!(&*locus.observations[1].shared_differences, &[1_050]);
    }

    #[test]
    fn a_difference_one_pair_shows_twice_is_not_shared() {
        // Pair 1's two mates both show 1,050; pair 2 shows something else there.
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (1_050, 3)]),
            (990, 1, &[(1_000, 1), (1_050, 3)]),
            (960, 2, &[(1_000, 1), (1_050, 2)]),
        ]);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1, 2])]);
        store.annotate(&mut locus);
        assert!(locus.observations[0].shared_differences.is_empty());
    }

    #[test]
    fn the_locus_itself_and_differences_out_of_reach_are_not_listed() {
        let far = 1_000 + SHARED_DIFFERENCE_REACH + 1;
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (far, 3)]),
            (960, 2, &[(1_000, 1), (far, 3)]),
        ]);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1, 2])]);
        store.annotate(&mut locus);
        assert!(locus.observations[0].shared_differences.is_empty());
    }

    #[test]
    fn a_mate_starting_after_the_locus_is_not_counted() {
        // Pair 2's second read starts after the locus: its difference at 1,300 is left out,
        // whether or not the walk has admitted it yet.
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (1_300, 3)]),
            (960, 2, &[(1_000, 1)]),
            (1_200, 2, &[(1_300, 3)]),
        ]);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1, 2])]);
        store.annotate(&mut locus);
        assert!(locus.observations[0].shared_differences.is_empty());
    }

    #[test]
    fn one_sequence_from_two_read_groups_is_counted_once_and_listed_on_both() {
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (1_050, 3)]),
            (960, 2, &[(1_000, 1), (1_050, 3)]),
        ]);
        let mut second_group = observation(b"C", &[2]);
        second_group.read_group = ReadGroupId(1);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1]), second_group]);
        store.annotate(&mut locus);
        assert_eq!(&*locus.observations[0].shared_differences, &[1_050]);
        assert_eq!(&*locus.observations[1].shared_differences, &[1_050]);
    }

    /// **Each pair's mask over the list**: one entry per pair showing the sequence, zero where it
    /// carries none of the listed positions, and a pair named by two observations of the sequence
    /// listed once, at the first.
    #[test]
    fn each_pair_carries_its_mask_over_the_list() {
        // C at 1,000 from pairs 1–4 in one read group and 5 (and 1 again) in another. Pairs 1, 2
        // and 5 show T at 1,050; pairs 2 and 3 show G at 1,080; pair 4 shows only the locus. Pair 3
        // also shows A at 1,050, which no other pair shares.
        let mut store = store_of(&[
            (950, 1, &[(1_000, 1), (1_050, 3)]),
            (955, 2, &[(1_000, 1), (1_050, 3), (1_080, 2)]),
            (960, 3, &[(1_000, 1), (1_050, 0), (1_080, 2)]),
            (965, 4, &[(1_000, 1)]),
            (970, 5, &[(1_000, 1), (1_050, 3)]),
        ]);
        let mut second_group = observation(b"C", &[1, 5]);
        second_group.read_group = ReadGroupId(1);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1, 2, 3, 4]), second_group]);
        store.annotate(&mut locus);
        assert_eq!(&*locus.observations[0].shared_differences, &[1_050, 1_080]);
        assert_eq!(
            &*locus.observations[0].shared_difference_masks,
            &[0b01, 0b11, 0b10, 0]
        );
        assert_eq!(&*locus.observations[1].shared_difference_masks, &[0b01]);
    }

    #[test]
    fn without_a_list_there_are_no_masks() {
        let mut store = store_of(&[(950, 1, &[(1_050, 3)]), (960, 2, &[(1_060, 3)])]);
        let mut locus = locus_at(1_000, vec![observation(b"C", &[1, 2])]);
        store.annotate(&mut locus);
        assert!(locus.observations[0].shared_difference_masks.is_empty());
    }

    /// **The fingerprint** (§3.5): two reference pairs sharing a difference at a position the
    /// sample has no variant at are both fingerprinted; the same difference at an own position, or
    /// shown by one pair, fingerprints nothing.
    #[test]
    fn pairs_sharing_a_difference_outside_the_own_variants_are_fingerprinted() {
        let locus = locus_at(
            1_000,
            vec![observation(b"A", &[1, 2, 3]), observation(b"C", &[4])],
        );
        let mut store = store_of(&[
            (900, 1, &[(1_050, 3)]),
            (950, 2, &[(1_050, 3), (1_060, 1)]),
            (960, 3, &[(1_070, 2)]),
            (970, 4, &[(1_050, 3)]),
        ]);
        assert_eq!(store.fingerprinted_chains(&locus, &[]), vec![1, 2]);
        assert_eq!(
            store.fingerprinted_chains(&locus, &[(0, 1_050)]),
            Vec::<u64>::new()
        );
        assert_eq!(
            store.fingerprinted_chains(&locus, &[(1, 1_050)]),
            vec![1, 2]
        );
    }

    #[test]
    fn forgetting_keeps_what_a_later_locus_can_reach() {
        let mut store = store_of(&[(100, 1, &[(150, 1)]), (5_000, 2, &[(5_050, 1)])]);
        store.forget_before(0, 5_000);
        assert_eq!(store.reads.len(), 1);
        store.forget_before(1, 5_000);
        assert!(store.reads.is_empty());
    }
}
