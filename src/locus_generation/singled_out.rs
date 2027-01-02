//! **The reads of an observation that its pooled numbers do not describe**, each with its own
//! chance of having been placed here from another copy and its own read class.
//!
//! An observation pools the reads that showed one sequence: their misplacement chances are summed
//! in three groups ([`MisplacementSums`](crate::types::MisplacementSums)) and their read classes
//! counted ([`ReadClassSplit`]). Calling weighs those groups as they are, and needs no more at a
//! site that is one record in every sample. **Where a sample has several records inside one site,
//! the cohort merge follows each read across them** (`run/cohort_merge/build.rs`), and there it
//! has to know which read is the doubtful one. Without that it could only give every read the
//! average of the reads sharing its bases: one read in seven that came from elsewhere made all
//! seven count for almost nothing
//! (`doc/devel/reports/reviews/flat_likelihoods_with_good_reads_2027-01-02.md`).
//!
//! So an observation lists the reads that stand out ([`SingledOutRead`]): those with a chance above
//! one in a thousand, and those of a class other than the observation's commonest. Every other
//! read is a well-placed read of the commonest class, and takes the mean of that group. Most
//! observations list none.

use crate::locus_generation::{ReadWitness, SequenceObservation};
use crate::read::read_class::ReadClassCode;
use crate::types::{ChainId, MisplacementSums, MisplacementTally, ReadLnPlaced};

/// **One read that stands out from its observation**, by its chance of having been placed here
/// from another copy, by its read class, or by both.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SingledOutRead {
    /// Which read, as [`SequenceObservation::chain_ids`] names it.
    pub read: ChainId,
    /// Its own `ln(1 − m)`, where `m` is above one in a thousand; `None` for a read in the
    /// observation's well-placed group.
    pub ln_placed: Option<ReadLnPlaced>,
    /// Its read class, where that is not the observation's commonest
    /// ([`ReadClassSplit::commonest`](crate::read::read_class::ReadClassSplit::commonest)).
    pub class: Option<ReadClassCode>,
}

/// **The reads standing out from one observation, while the walk is still folding it.** The
/// commonest class is known only when the last read is in, so classes are told apart from the
/// first read's until [`finish`](Self::finish).
#[derive(Debug, Clone, Default)]
pub(crate) struct SinglingOut {
    /// The first read's class: an entry's `class` is `None` where the read shares it.
    assumed: Option<ReadClassCode>,
    reads: Vec<SingledOutRead>,
}

impl SinglingOut {
    /// Add one read: `ln_placed` its `ln(1 − m)`, `class` its read class.
    #[inline]
    pub(crate) fn add(&mut self, read: ChainId, ln_placed: f64, class: ReadClassCode) {
        let assumed = *self.assumed.get_or_insert(class);
        let doubtful = ln_placed < MisplacementTally::DOUBTFUL_BELOW;
        if doubtful || class != assumed {
            self.reads.push(SingledOutRead {
                read,
                ln_placed: doubtful.then(|| ReadLnPlaced::from_nats(ln_placed)),
                class: (class != assumed).then_some(class),
            });
        }
    }

    /// The list as the observation carries it ([`SequenceObservation::singled_out`]), given how
    /// many reads the observation counts, their names in order, its commonest class and its rounded
    /// sums. Leaves this empty, its buffer kept.
    pub(crate) fn finish(
        &mut self,
        num_obs: u32,
        chain_ids: &[ChainId],
        commonest: Option<ReadClassCode>,
        misplacement: MisplacementSums,
    ) -> Box<[SingledOutRead]> {
        let assumed = self.assumed.take();
        // **A lone read is its observation**: the sums and the class are its own, so nothing is
        // listed. A list whose names do not match the reads counted could not be followed.
        if (self.reads.is_empty() && assumed == commonest)
            || num_obs < 2
            || chain_ids.len() != num_obs as usize
        {
            self.reads.clear();
            return Box::default();
        }
        self.reads.sort_unstable_by_key(|entry| entry.read);
        if assumed != commonest {
            let listed = self.reads.len();
            for &read in chain_ids {
                if self.reads[..listed]
                    .binary_search_by_key(&read, |entry| entry.read)
                    .is_err()
                {
                    self.reads.push(SingledOutRead {
                        read,
                        ln_placed: None,
                        class: None,
                    });
                }
            }
            self.reads.sort_unstable_by_key(|entry| entry.read);
            for entry in &mut self.reads {
                let class = entry.class.or(assumed);
                entry.class = class.filter(|_| class != commonest);
            }
            self.reads
                .retain(|entry| entry.ln_placed.is_some() || entry.class.is_some());
        }
        // **A chance that is alone in the observation's sums is read back from them**, rounded
        // once more, so that a psp need not store it and both routes hold the same number.
        if let Some(only) = only_doubtful_chance(misplacement)
            && let Some(entry) = self.reads.iter_mut().find(|e| e.ln_placed.is_some())
        {
            entry.ln_placed = Some(only);
        }
        let finished = self.reads.as_slice().into();
        self.reads.clear();
        finished
    }

    /// A list already finished for an observation of `chain_ids.len()` reads, opened again so that
    /// another read can be added to it.
    pub(crate) fn reopened(observation: &SequenceObservation) -> Self {
        let assumed = observation.classes.commonest();
        let reads = match observation.chain_ids.as_slice() {
            // The lone read was not listed, and its sums are its own.
            &[read] => only_doubtful_chance(observation.misplacement)
                .map(|ln_placed| SingledOutRead {
                    read,
                    ln_placed: Some(ln_placed),
                    class: None,
                })
                .into_iter()
                .collect(),
            _ => observation.singled_out.to_vec(),
        };
        Self { assumed, reads }
    }
}

/// The `ln(1 − m)` of the one read of `sums` with a chance above one in a thousand, where there is
/// exactly one.
pub(crate) fn only_doubtful_chance(sums: MisplacementSums) -> Option<ReadLnPlaced> {
    (sums.reads_above_one_in_a_thousand() == 1)
        .then(|| ReadLnPlaced::from_sum(sums.likely_misplaced_ln_placed + sums.doubtful_ln_placed))
}

impl SequenceObservation {
    /// **Whether this observation lists the reads that stand out** ([`Self::singled_out`]): one
    /// whose reads crossed the whole record, that holds more than one of them, and that names
    /// them all. A list left empty on any other observation says nothing about its reads.
    #[must_use]
    pub fn lists_singled_out_reads(&self) -> bool {
        self.num_obs > 1
            && self.chain_ids.len() == self.num_obs as usize
            && self.read_witness == ReadWitness::Complete
    }

    fn entry_of(&self, read: ChainId) -> Option<&SingledOutRead> {
        self.singled_out
            .binary_search_by_key(&read, |entry| entry.read)
            .ok()
            .map(|at| &self.singled_out[at])
    }

    /// **The `ln(1 − m)` of one of this observation's reads**: its own where the read is listed or
    /// is the only one, and otherwise the mean of the well-placed reads, which are all within one
    /// in a thousand of each other.
    #[must_use]
    pub fn ln_placed_of(&self, read: ChainId) -> f64 {
        if let Some(own) = self.entry_of(read).and_then(|entry| entry.ln_placed) {
            return own.nats();
        }
        if !self.lists_singled_out_reads() {
            return self.misplacement.total_ln_placed() / f64::from(self.num_obs.max(1));
        }
        let [_, _, (_, mean_of_the_well_placed)] = self.misplacement.groups(self.num_obs);
        mean_of_the_well_placed
    }

    /// **The read class of one of this observation's reads**, and `None` where the observation
    /// records no classes (the STR path, tests).
    #[must_use]
    pub fn class_of(&self, read: ChainId) -> Option<ReadClassCode> {
        self.entry_of(read)
            .and_then(|entry| entry.class)
            .or_else(|| self.classes.commonest())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOP: ReadClassCode = ReadClassCode::TOP_IN_PLACE;
    const LOW: ReadClassCode = ReadClassCode(7);
    const GOOD: f64 = -1e-6;

    fn entry(
        read: ChainId,
        ln_placed: Option<f64>,
        class: Option<ReadClassCode>,
    ) -> SingledOutRead {
        SingledOutRead {
            read,
            ln_placed: ln_placed.map(ReadLnPlaced::from_nats),
            class,
        }
    }

    /// The list of an observation of `reads`, added in the order given.
    fn list_of(reads: &[(ChainId, f64, ReadClassCode)]) -> Vec<SingledOutRead> {
        let mut singling_out = SinglingOut::default();
        let mut sums = MisplacementSums::NONE;
        let mut classes = crate::read::read_class::ReadClassSplit::none();
        let mut names = Vec::new();
        for &(read, ln_placed, class) in reads {
            singling_out.add(read, ln_placed, class);
            sums = sums.plus_read(ln_placed);
            classes = classes.plus_read(class, 60, ln_placed);
            names.push(read);
        }
        names.sort_unstable();
        let listed = singling_out.finish(names.len() as u32, &names, classes.commonest(), sums);
        assert!(singling_out.reads.is_empty() && singling_out.assumed.is_none());
        listed.into_vec()
    }

    /// Well-placed reads of one class list nothing, and neither does a lone read, whose sums are
    /// its own.
    #[test]
    fn nothing_is_listed_where_the_sums_say_it_all() {
        assert_eq!(list_of(&[(3, GOOD, TOP), (1, GOOD, TOP)]), []);
        assert_eq!(list_of(&[(3, -2.0, LOW)]), []);
    }

    /// **The same reads give the same list in whatever order they are added**, so a class that
    /// turns out not to be the commonest is listed even where it was the first read's: the walk
    /// learns which is the commonest only at the end.
    #[test]
    fn the_list_does_not_depend_on_the_order_of_the_reads() {
        let reads = [
            (1, GOOD, LOW),
            (2, GOOD, TOP),
            (3, -0.5, TOP),
            (4, -3.0, LOW),
            (5, GOOD, TOP),
        ];
        let expected = [
            entry(1, None, Some(LOW)),
            entry(3, Some(-0.5), None),
            entry(4, Some(-3.0), Some(LOW)),
        ];
        assert_eq!(list_of(&reads), expected);
        let mut turned = reads;
        for _ in 0..reads.len() {
            turned.rotate_left(1);
            assert_eq!(list_of(&turned), expected);
        }
        turned.reverse();
        assert_eq!(list_of(&turned), expected);
    }

    /// **Adding a read to a finished list gives the list of all the reads**, also where the
    /// observation held one read, which was not listed, and where the new read changes which class
    /// is the commonest.
    #[test]
    fn a_finished_list_takes_one_more_read() {
        let reads = [
            (1, -2.0, LOW),
            (2, GOOD, TOP),
            (3, GOOD, TOP),
            (4, -0.01, TOP),
        ];
        let mut observation = SequenceObservation {
            bases: b"A"[..].into(),
            read_witness: ReadWitness::Complete,
            read_group: crate::types::ReadGroupId(0),
            num_obs: 0,
            num_fwd: 0,
            q_sum: crate::types::SummedLogError::NONE,
            mapq_sum: 0,
            mapq_sum_sq: 0,
            misplacement: MisplacementSums::NONE,
            classes: crate::read::read_class::ReadClassSplit::none(),
            placed_left: 0,
            num_low_quality: 0,
            chain_ids: Vec::new(),
            singled_out: Box::default(),
            flank_deletion: crate::locus_generation::FlankDeletion::NONE,
            held_flank: None,
            shared_differences: Box::default(),
        };
        for (at, &(read, ln_placed, class)) in reads.iter().enumerate() {
            let mut singling_out = SinglingOut::reopened(&observation);
            singling_out.add(read, ln_placed, class);
            observation.num_obs += 1;
            observation.chain_ids.push(read);
            observation.misplacement = observation.misplacement.plus_read(ln_placed);
            observation.classes =
                std::mem::take(&mut observation.classes).plus_read(class, 60, ln_placed);
            observation.singled_out = singling_out.finish(
                observation.num_obs,
                &observation.chain_ids,
                observation.classes.commonest(),
                observation.misplacement,
            );
            assert_eq!(observation.singled_out.to_vec(), list_of(&reads[..=at]));
        }
        assert!((observation.ln_placed_of(1) + 2.0).abs() < 1e-6);
        assert!((observation.ln_placed_of(2) - GOOD).abs() < 1e-9);
        assert_eq!(observation.class_of(1), Some(LOW));
        assert_eq!(observation.class_of(4), Some(TOP));
    }
}
