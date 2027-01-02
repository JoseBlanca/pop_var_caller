//! **What one position of the first pass adds to the sample's tally** (spec §3.2).
//!
//! At each position whose reference base is `A`, `C`, `G` or `T`, the sample's reads with an
//! aligned base there go through four steps:
//!
//! 1. **One mate of an overlapping pair.** Where both mates of a pair cover the position, the second
//!    mate leaves it entirely. The main walk keeps the higher-quality mate instead; choosing by
//!    quality here would discard low-quality misreads and bias the rate low, so the choice is by
//!    mate order. Before that, a read whose base is not `A`, `C`, `G` or `T` (an `N`) is treated
//!    as not covering the position: it counts toward nothing and leaves its mate in, as in the
//!    prototype the rules were measured with (owner, 2026-12-09).
//! 2. **At most [`MAX_READS_PER_POSITION`] reads**, the ones with the lowest hash of read name and
//!    position, so the same input gives the same tally in whatever order the reads arrive.
//! 3. **The two-read rule.** If one non-reference base appears in two or more of those reads, and
//!    in at least a quarter of them ([`MIN_VARIANT_SHARE_OF_READS`]), the sample probably carries a
//!    variant there, and the position is dropped. All the sample's read groups count together: the
//!    rule is about the sample's DNA, not about a library.
//! 4. **The tally.** Otherwise each read with at most [`MAX_OTHER_DIFFERENCES`] other differences
//!    adds its base to its read group's tally at its stated quality: one counted base, and one
//!    mismatch if it differs from the reference. A read with any other difference in its last
//!    [`READ_END_BASES`](super::READ_END_BASES) bases adds nothing. "Other" leaves out the base
//!    being counted, in both rules, so a base's own mismatch never decides whether it is counted:
//!    deciding on it would drop misreads selectively and bias the rate low.
//!
//! The depth for the 15-read rule is counted after step 1 and before the cap, at every position
//! with an `A`, `C`, `G` or `T` reference, dropped or not, read-free or not.

use super::read_differences::{ReadDifferences, base_index, is_counted_difference};
use super::table::QualityTally;
use super::{MAX_OTHER_DIFFERENCES, MAX_READS_PER_POSITION, MIN_VARIANT_SHARE_OF_READS};
use crate::read::MateRole;
use crate::read::quality_errors::RUN_EXTENSION_CLASSES;
use crate::read::read_class::{MappingTally, MateGeometry, ReadGroupShape};
use crate::splitmix::splitmix64;
use crate::types::ReadGroupId;

/// One read's base at one position, with what the position's rules need to know about its read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PositionRead {
    pub read_group: ReadGroupId,
    /// The same for both mates of a pair and, with overwhelming probability, different for every
    /// other read: [`mate_pair_key`] of the read's read-group name and its own name.
    pub pair_key: u64,
    pub mate_role: MateRole,
    /// The read's base at the position, as written in the read.
    pub base: u8,
    /// The base's stated quality.
    pub quality: u8,
    /// Whether this base is one of its read's last bases
    /// ([`read_end_offsets`](super::read_differences::read_end_offsets)).
    pub base_at_read_end: bool,
    /// [`count_read_differences`](super::count_read_differences) of the whole read, this base
    /// included.
    pub read_differences: ReadDifferences,
    /// The [class of the run](crate::read::quality_errors::run_extension_class) the base extends
    /// in its read, if it extends one.
    pub run_extension: Option<u8>,
}

/// FNV-1a's 64-bit offset basis and prime, as in `locus_generation::pileup::read_sampling`.
const FNV_OFFSET_BASIS: u64 = 0xcbf2_9ce4_8422_2325;
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// A 64-bit key of a read: its read group's name (`@RG ID`) and its own name, so the same for the
/// two mates of a pair, which share both.
///
/// FNV-1a over the read group's name, a zero byte (which neither name can hold) and the read's
/// name, then the splitmix64 finaliser so every bit reaches the high bits the lowest-hash cap
/// reads first. Two different reads collide with probability about 1 in 10¹⁹; at 300 reads a
/// position, the chance that any two of them collide is about 1 in 10¹⁴, and a collision would
/// only drop one read's base at one position.
///
/// The read group enters by its name, not by its [`ReadGroupId`]: ids number the read groups of a
/// whole run, so one sample's read group has one id when `generate-psps` reads the sample alone
/// and another when `call-from-alignments` reads it among others. Keyed by id, the cap would keep
/// different reads in the two runs and write different tables for the same sample. Equal read
/// names in two read groups (two runs that both number their reads from 1) give different keys.
#[must_use]
pub fn mate_pair_key(read_group_name: &str, read_name: &str) -> u64 {
    let mut hash = FNV_OFFSET_BASIS;
    for &byte in read_group_name
        .as_bytes()
        .iter()
        .chain(&[0u8])
        .chain(read_name.as_bytes())
    {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(FNV_PRIME);
    }
    splitmix64(hash)
}

/// The cap's key for one read at one position: lower survives. The read's pair key (its name and
/// its read group's name), its mate role (so a pair's two mates are two draws) and the position, so
/// a read kept at one position is not for that reason kept at the next.
fn sampling_key(read: &PositionRead, position: u32) -> u64 {
    let mate = match read.mate_role {
        MateRole::Solo => 0u64,
        MateRole::FirstOfPair => 1,
        MateRole::SecondOfPair => 2,
    };
    splitmix64(read.pair_key ^ splitmix64((u64::from(position) << 2) | mate))
}

/// One sample's counts from the first pass: each read group's tally, and the depth the 15-read rule
/// reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SampleTally {
    /// Each read group's tally, in the order the groups were first met.
    pub read_groups: Vec<(ReadGroupId, QualityTally)>,
    /// For each entry of `read_groups`, in the same order, the tallies of the bases that extend a
    /// run, one per [run class](crate::read::quality_errors::run_extension_class). The same bases
    /// are also in the read group's own tally.
    pub run_extension: Vec<[QualityTally; RUN_EXTENSION_CLASSES]>,
    /// For each entry of `read_groups`, in the same order, the counts its
    /// [`ReadGroupShape`] is read from: highest MAPQ, paired reads, proper pairs' fragment
    /// lengths (`doc/devel/ng/spec/read_stray.md` §3.4). Every read the pass meets on a block is
    /// counted, before any base rule.
    pub mapping: Vec<MappingTally>,
    /// Positions with an `A`, `C`, `G` or `T` reference, dropped or not.
    pub positions: u64,
    /// Reads summed over those positions, after the mate rule and before the cap.
    pub depth_sum: u64,
    /// Positions dropped by the two-read rule.
    pub dropped_positions: u64,
    /// For each read-group id, 1 + its index in `read_groups`, or 0 if it has none: a lookup per
    /// counted base that costs the same with 1 read group or 1,000. Ids index the run's read-group
    /// table, so this holds one entry per id up to the largest of the sample's, 4 bytes each.
    slot_by_read_group: Vec<u32>,
}

impl SampleTally {
    /// The sample's mean reads a position over the first pass's positions; 0 with no positions.
    #[must_use]
    pub fn mean_depth(&self) -> f64 {
        if self.positions == 0 {
            0.0
        } else {
            self.depth_sum as f64 / self.positions as f64
        }
    }

    /// Give `read_group` a tally, empty, if it has none. The first pass calls it for each of the
    /// sample's read groups before counting, so a group none of whose bases is counted still gets
    /// an outcome from [`recalibrate`](super::recalibrate): the identity table, for too few
    /// mismatches.
    pub fn add_read_group(&mut self, read_group: ReadGroupId) {
        self.tally_of(read_group);
    }

    /// The tally of `read_group`, made empty on first use.
    fn tally_of(&mut self, read_group: ReadGroupId) -> &mut QualityTally {
        let index = self.index_of(read_group);
        &mut self.read_groups[index].1
    }

    /// The tally of `read_group`'s bases that extend a run of class `class`, made empty on first
    /// use.
    fn run_extension_tally_of(
        &mut self,
        read_group: ReadGroupId,
        class: usize,
    ) -> &mut QualityTally {
        let index = self.index_of(read_group);
        &mut self.run_extension[index][class]
    }

    /// Count one read of `read_group` into its mapping counts: its stated `mapq`, its `mate`, and
    /// whether it is the first of its pair, which counts the fragment once.
    pub fn add_mapped_read(
        &mut self,
        read_group: ReadGroupId,
        mapq: u8,
        mate: MateGeometry,
        first_of_pair: bool,
    ) {
        let index = self.index_of(read_group);
        self.mapping[index].add_read(mapq, mate, first_of_pair);
    }

    /// Each read group's shape, in the order of `read_groups`.
    #[must_use]
    pub fn shapes(&self) -> Vec<(ReadGroupId, ReadGroupShape)> {
        self.read_groups
            .iter()
            .zip(&self.mapping)
            .map(|((read_group, _), mapping)| (*read_group, mapping.shape()))
            .collect()
    }

    /// The index of `read_group` in `read_groups`, `run_extension` and `mapping`, its tallies made
    /// empty on first use.
    fn index_of(&mut self, read_group: ReadGroupId) -> usize {
        let id = read_group.get() as usize;
        if id >= self.slot_by_read_group.len() {
            self.slot_by_read_group.resize(id + 1, 0);
        }
        if self.slot_by_read_group[id] == 0 {
            self.read_groups.push((read_group, QualityTally::default()));
            self.run_extension
                .push(std::array::from_fn(|_| QualityTally::default()));
            self.mapping.push(MappingTally::default());
            self.slot_by_read_group[id] =
                u32::try_from(self.read_groups.len()).expect("fewer than 2³² read groups");
        }
        self.slot_by_read_group[id] as usize - 1
    }
}

/// Add one position to `tally` (see the module documentation for the four steps).
///
/// `reads` are the sample's reads with an aligned base at `position` (not a deletion), in any
/// order; the function reorders and shortens it, so the caller can hand in a reused buffer.
/// `reference_base` is the reference's base there; a position where it is not `A`, `C`, `G` or `T`
/// adds nothing, not even to the depth.
pub fn tally_position(
    position: u32,
    reference_base: u8,
    reads: &mut Vec<PositionRead>,
    tally: &mut SampleTally,
) {
    let Some(reference_index) = base_index(reference_base) else {
        return;
    };
    // A read whose base here is not A, C, G or T says nothing about misreads: it is treated as
    // not covering the position, so it neither takes a place under the cap nor removes its mate.
    reads.retain(|read| base_index(read.base).is_some());
    drop_second_mates_of_overlapping_pairs(reads);
    tally.positions += 1;
    tally.depth_sum += reads.len() as u64;
    if reads.len() > MAX_READS_PER_POSITION {
        reads.select_nth_unstable_by_key(MAX_READS_PER_POSITION, |read| {
            sampling_key(read, position)
        });
        reads.truncate(MAX_READS_PER_POSITION);
    }
    if carries_a_variant(reads, reference_index) {
        tally.dropped_positions += 1;
        return;
    }
    for read in reads.iter() {
        let Some(read_index) = base_index(read.base) else {
            unreachable!("reads whose base is not A, C, G or T were removed above");
        };
        let this_base = u32::from(is_counted_difference(
            read.base,
            reference_base,
            read.quality,
        ));
        let this_base_at_end = this_base * u32::from(read.base_at_read_end);
        let differences = read.read_differences;
        if differences.count.saturating_sub(this_base) > MAX_OTHER_DIFFERENCES
            || differences.at_read_end.saturating_sub(this_base_at_end) > 0
        {
            continue;
        }
        let is_mismatch = read_index != reference_index;
        tally
            .tally_of(read.read_group)
            .add(read.quality, is_mismatch);
        if let Some(class) = read.run_extension {
            tally
                .run_extension_tally_of(read.read_group, usize::from(class))
                .add(read.quality, is_mismatch);
        }
    }
}

/// Remove every second mate whose first mate is also in `reads`: same name, same read group.
///
/// Sorting by pair key and read group, first mates first, puts a pair's second mate just after its
/// first; at the 30 or so reads of an ordinary position the sort costs less than a lookup table
/// would.
fn drop_second_mates_of_overlapping_pairs(reads: &mut Vec<PositionRead>) {
    if !two_reads_may_share_a_pair_key(reads) {
        return;
    }
    let mate_order = |role: MateRole| match role {
        MateRole::FirstOfPair => 0u8,
        MateRole::Solo => 1,
        MateRole::SecondOfPair => 2,
    };
    reads.sort_unstable_by_key(|read| (read.pair_key, read.read_group, mate_order(read.mate_role)));
    let mut previous: Option<(u64, ReadGroupId, MateRole)> = None;
    reads.retain(|read| {
        let follows_its_first_mate = read.mate_role == MateRole::SecondOfPair
            && previous == Some((read.pair_key, read.read_group, MateRole::FirstOfPair));
        previous = Some((read.pair_key, read.read_group, read.mate_role));
        !follows_its_first_mate
    });
}

/// Whether two of `reads` may have the same pair key: `false` is certain, and spares the sort at
/// most positions of an ordinary depth.
///
/// Each key marks one of 4,096 bits; at 30 reads two different keys share one at about one
/// position in ten.
fn two_reads_may_share_a_pair_key(reads: &[PositionRead]) -> bool {
    let mut marked = [0u64; 64];
    for read in reads {
        let word = &mut marked[(read.pair_key >> 6) as usize % 64];
        let bit = 1u64 << (read.pair_key % 64);
        if *word & bit != 0 {
            return true;
        }
        *word |= bit;
    }
    false
}

/// Whether one non-reference base appears in two or more of `reads` and in at least
/// [`MIN_VARIANT_SHARE_OF_READS`] of them (the two-read rule).
fn carries_a_variant(reads: &[PositionRead], reference_index: u8) -> bool {
    let mut seen = [0u32; 4];
    for read in reads {
        if let Some(index) = base_index(read.base)
            && index != reference_index
        {
            seen[usize::from(index)] += 1;
        }
    }
    let share_needed = MIN_VARIANT_SHARE_OF_READS * reads.len() as f64;
    seen.iter()
        .any(|&count| count >= 2 && f64::from(count) >= share_needed)
}

#[cfg(test)]
mod tests {
    use super::*;

    const GROUP_A: ReadGroupId = ReadGroupId(0);
    const GROUP_B: ReadGroupId = ReadGroupId(1);

    /// A solo read named `name` showing `base` at quality 36, with no other differences.
    fn solo(name: &str, base: u8) -> PositionRead {
        PositionRead {
            read_group: GROUP_A,
            pair_key: mate_pair_key("group", name),
            mate_role: MateRole::Solo,
            base,
            quality: 36,
            base_at_read_end: false,
            read_differences: ReadDifferences {
                count: 0,
                at_read_end: 0,
            },
            run_extension: None,
        }
    }

    fn tally_of(tally: &SampleTally, group: ReadGroupId) -> &QualityTally {
        &tally
            .read_groups
            .iter()
            .find(|(g, _)| *g == group)
            .expect("tallied")
            .1
    }

    #[test]
    fn a_clean_position_adds_every_base_and_one_mismatch() {
        let mut tally = SampleTally::default();
        let mut reads = vec![solo("r1", b'A'), solo("r2", b'A'), solo("r3", b'C')];
        tally_position(100, b'A', &mut reads, &mut tally);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!(group.counted_bases[36], 3);
        assert_eq!(group.mismatches[36], 1);
        assert_eq!((tally.positions, tally.depth_sum), (1, 3));
        assert_eq!(tally.dropped_positions, 0);
    }

    #[test]
    fn one_non_reference_base_in_two_reads_drops_the_position() {
        let mut tally = SampleTally::default();
        let mut reads = vec![solo("r1", b'A'), solo("r2", b'G'), solo("r3", b'G')];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert!(tally.read_groups.is_empty());
        // The dropped position still counts toward the depth.
        assert_eq!((tally.positions, tally.depth_sum), (1, 3));
        assert_eq!(tally.dropped_positions, 1);
    }

    #[test]
    fn two_different_non_reference_bases_do_not_drop_the_position() {
        let mut tally = SampleTally::default();
        let mut reads = vec![solo("r1", b'C'), solo("r2", b'G'), solo("r3", b'T')];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally_of(&tally, GROUP_A).mismatches[36], 3);
    }

    #[test]
    fn the_two_read_rule_counts_every_read_group_together() {
        let mut tally = SampleTally::default();
        let mut other_group = solo("r2", b'G');
        other_group.read_group = GROUP_B;
        let mut reads = vec![solo("r1", b'G'), other_group];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally.dropped_positions, 1);
    }

    #[test]
    fn a_read_with_three_other_differences_is_not_counted_and_one_with_two_is() {
        let mut tally = SampleTally::default();
        let mut three = solo("r1", b'C');
        // Its own mismatch at quality 36 plus three others.
        three.read_differences.count = 4;
        let mut two = solo("r2", b'T');
        two.read_differences.count = 3;
        let mut reads = vec![three, two];
        tally_position(100, b'A', &mut reads, &mut tally);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[36], group.mismatches[36]), (1, 1));
    }

    #[test]
    fn a_read_with_another_difference_at_its_end_is_not_counted() {
        let mut tally = SampleTally::default();
        // This base matches; the read's one difference is elsewhere, at its end.
        let mut other_at_end = solo("r1", b'A');
        other_at_end.read_differences = ReadDifferences {
            count: 1,
            at_read_end: 1,
        };
        let mut reads = vec![other_at_end, solo("r2", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally_of(&tally, GROUP_A).counted_bases[36], 1);
        // It still counts toward the depth: the rule is about which bases are tallied.
        assert_eq!(tally.depth_sum, 2);
    }

    #[test]
    fn a_misread_at_the_end_is_counted_at_its_own_position() {
        let mut tally = SampleTally::default();
        // The read's only difference is this base itself, at its end: not another difference.
        let mut misread = solo("r1", b'C');
        misread.base_at_read_end = true;
        misread.read_differences = ReadDifferences {
            count: 1,
            at_read_end: 1,
        };
        let mut reads = vec![misread, solo("r2", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[36], group.mismatches[36]), (2, 1));
    }

    #[test]
    fn reads_of_the_same_name_in_two_read_groups_are_not_mates() {
        let mut tally = SampleTally::default();
        let mut first = solo("7", b'A');
        first.mate_role = MateRole::FirstOfPair;
        let mut second_elsewhere = solo("7", b'A');
        second_elsewhere.mate_role = MateRole::SecondOfPair;
        second_elsewhere.read_group = GROUP_B;
        let mut reads = vec![second_elsewhere, first];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally.depth_sum, 2);
    }

    #[test]
    fn a_low_quality_mismatch_is_not_taken_out_of_its_own_read_count() {
        // A quality-20 mismatch is not one of its read's differences, so all 3 of the read's
        // differences are other differences and the base is not counted.
        let mut tally = SampleTally::default();
        let mut read = solo("r1", b'C');
        read.quality = 20;
        read.read_differences.count = 3;
        let mut reads = vec![read, solo("r2", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[20], group.mismatches[20]), (0, 0));
        assert_eq!(group.counted_bases[36], 1);
    }

    #[test]
    fn of_two_overlapping_mates_only_the_first_is_kept() {
        let mut tally = SampleTally::default();
        let mut first = solo("pair", b'A');
        first.mate_role = MateRole::FirstOfPair;
        let mut second = solo("pair", b'G');
        second.mate_role = MateRole::SecondOfPair;
        // The second mate's G and a lone read's G would drop the position if both counted.
        let mut reads = vec![second, solo("other", b'G'), first];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally.dropped_positions, 0);
        assert_eq!(tally.depth_sum, 2);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[36], group.mismatches[36]), (2, 1));
    }

    #[test]
    fn a_second_mate_without_its_first_is_kept() {
        let mut tally = SampleTally::default();
        let mut second = solo("pair", b'A');
        second.mate_role = MateRole::SecondOfPair;
        let mut first_of_another = solo("other", b'A');
        first_of_another.mate_role = MateRole::FirstOfPair;
        let mut reads = vec![second, first_of_another];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally.depth_sum, 2);
    }

    #[test]
    fn a_read_showing_n_is_as_if_it_did_not_cover_the_position() {
        let mut tally = SampleTally::default();
        let mut reads = vec![solo("r1", b'N'), solo("r2", b'N'), solo("r3", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally.depth_sum, 1);
        assert_eq!(tally.dropped_positions, 0);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[36], group.mismatches[36]), (1, 0));
    }

    #[test]
    fn a_first_mate_showing_n_leaves_its_second_mate_in() {
        let mut tally = SampleTally::default();
        let mut first = solo("pair", b'N');
        first.mate_role = MateRole::FirstOfPair;
        let mut second = solo("pair", b'A');
        second.mate_role = MateRole::SecondOfPair;
        let mut reads = vec![second, first];
        tally_position(100, b'A', &mut reads, &mut tally);
        // The first mate's N leaves the position, and the second mate's A is counted.
        assert_eq!(tally.depth_sum, 1);
        assert_eq!(tally_of(&tally, GROUP_A).counted_bases[36], 1);
    }

    #[test]
    fn the_cap_keeps_the_same_reads_whatever_id_the_read_group_has() {
        // 60 reads at qualities 0 to 39, so which 30 the cap keeps shows in the tally. The run
        // numbers read groups over all its files, so one sample's read group has id 0 when the
        // sample is read alone and another id among other samples; both must count the same.
        let reads_in = |group: ReadGroupId| -> Vec<PositionRead> {
            (0..60u8)
                .map(|i| {
                    let mut read = solo(&format!("r{i}"), b'A');
                    read.read_group = group;
                    read.quality = i % 40;
                    read
                })
                .collect()
        };
        let mut alone = SampleTally::default();
        tally_position(100, b'A', &mut reads_in(GROUP_A), &mut alone);
        let mut among_others = SampleTally::default();
        tally_position(100, b'A', &mut reads_in(ReadGroupId(7)), &mut among_others);
        assert_eq!(
            tally_of(&alone, GROUP_A).counted_bases,
            tally_of(&among_others, ReadGroupId(7)).counted_bases
        );
        assert_eq!(
            tally_of(&alone, GROUP_A).counted_bases.iter().sum::<u64>(),
            MAX_READS_PER_POSITION as u64
        );
    }

    #[test]
    fn equal_read_names_in_two_read_groups_get_different_keys() {
        assert_eq!(
            mate_pair_key("SRR1", "read7"),
            mate_pair_key("SRR1", "read7")
        );
        assert_ne!(
            mate_pair_key("SRR1", "read7"),
            mate_pair_key("SRR2", "read7")
        );
        // The zero byte between the names keeps a split moved between them from colliding.
        assert_ne!(mate_pair_key("SRR1", "7"), mate_pair_key("SRR17", ""));
    }

    #[test]
    fn a_registered_read_group_with_nothing_counted_gets_the_identity_table() {
        let mut tally = SampleTally::default();
        tally.add_read_group(GROUP_B);
        let mut reads = vec![solo("r1", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        let outcome = super::super::recalibrate(&tally);
        let silent = outcome
            .iter()
            .find(|o| o.read_group == GROUP_B)
            .expect("registered");
        assert_eq!(
            silent.stated_qualities_kept,
            Some(super::super::StatedQualitiesKept::ShallowSample { mean_depth: 1.0 })
        );
        assert_eq!(silent.table, super::super::RecalibrationTable::identity());
    }

    #[test]
    fn a_non_acgt_reference_adds_nothing() {
        let mut tally = SampleTally::default();
        let mut reads = vec![solo("r1", b'A')];
        tally_position(101, b'N', &mut reads, &mut tally);
        assert_eq!(tally, SampleTally::default());
    }

    #[test]
    fn a_read_free_position_counts_toward_the_depth() {
        let mut tally = SampleTally::default();
        tally_position(100, b'A', &mut Vec::new(), &mut tally);
        let mut reads = vec![solo("r1", b'A'), solo("r2", b'A')];
        tally_position(101, b'C', &mut reads, &mut tally);
        assert_eq!(tally.mean_depth(), 1.0);
    }

    /// `n` reads, all with the reference base except those at the indices in `variant`, which
    /// show `G`.
    fn deep(n: usize, variant: &[usize]) -> Vec<PositionRead> {
        (0..n)
            .map(|i| {
                solo(
                    &format!("read{i}"),
                    if variant.contains(&i) { b'G' } else { b'A' },
                )
            })
            .collect()
    }

    #[test]
    fn above_thirty_reads_only_thirty_are_tallied_and_the_depth_counts_all() {
        let mut tally = SampleTally::default();
        let mut reads = deep(300, &[]);
        tally_position(100, b'A', &mut reads, &mut tally);
        assert_eq!(tally_of(&tally, GROUP_A).counted_bases[36], 30);
        assert_eq!(tally.depth_sum, 300);
    }

    #[test]
    fn the_cap_keeps_the_same_reads_whatever_their_order() {
        // 75 reads in 300 show G: whether a position is dropped depends on which 30 are kept,
        // and that must not depend on the order the reads arrive in.
        let variant: Vec<usize> = (0..300).step_by(4).collect();
        let forward = deep(300, &variant);
        let mut reversed = forward.clone();
        reversed.reverse();
        let mut kept_forward = SampleTally::default();
        let mut kept_reversed = SampleTally::default();
        for position in 0..50 {
            tally_position(position, b'A', &mut forward.clone(), &mut kept_forward);
            tally_position(position, b'A', &mut reversed.clone(), &mut kept_reversed);
        }
        assert_eq!(kept_forward, kept_reversed);
        // 30 reads drawn from 300 of which 75 show G hold 8 or more of them, the quarter that
        // drops a position, at about 55 positions in 100; the kept reads differ from position to
        // position, so neither none nor all of the 50 positions are dropped.
        assert!(kept_forward.dropped_positions > 5 && kept_forward.dropped_positions < 45);
    }

    #[test]
    fn a_base_in_two_reads_drops_the_position_only_if_a_quarter_of_the_reads_show_it() {
        // 2 of 8 reads is a quarter: dropped. 2 of 9 is not: a misread shared by two reads,
        // counted. At 30 reads it takes 8.
        let dropped = |n: usize, showing: usize| {
            let mut tally = SampleTally::default();
            let variant: Vec<usize> = (0..showing).collect();
            tally_position(100, b'A', &mut deep(n, &variant), &mut tally);
            tally.dropped_positions == 1
        };
        assert!(dropped(8, 2));
        assert!(!dropped(9, 2));
        assert!(!dropped(30, 2));
        assert!(!dropped(30, 7));
        assert!(dropped(30, 8));
        // One read alone never drops a position, whatever its share.
        assert!(!dropped(2, 1));
    }

    /// A base that extends a run is counted in its read group's tally and, again, in its run
    /// class's; a base that extends none only in the read group's.
    #[test]
    fn a_base_extending_a_run_is_also_counted_in_its_class() {
        let mut tally = SampleTally::default();
        let mut reads: Vec<PositionRead> = (0..8).map(|i| solo(&format!("r{i}"), b'A')).collect();
        reads[0].base = b'G';
        reads[0].run_extension = Some(2);
        reads[1].run_extension = Some(2);
        tally_position(10, b'A', &mut reads, &mut tally);
        assert_eq!(tally_of(&tally, GROUP_A).counted_bases[36], 8);
        assert_eq!(tally_of(&tally, GROUP_A).mismatches[36], 1);
        let class = &tally.run_extension[0][2];
        assert_eq!(class.counted_bases[36], 2);
        assert_eq!(class.mismatches[36], 1);
        assert_eq!(tally.run_extension[0][0].total_counted_bases(), 0);
    }
    /// Review: a read group the first pass met no read of is classed against the fallback shape.
    #[test]
    fn a_read_group_with_no_read_on_the_blocks_gets_the_fallback_shape() {
        let mut tally = SampleTally::default();
        tally.add_read_group(GROUP_A);
        let (group, shape) = tally.shapes()[0];
        assert_eq!(group, GROUP_A);
        assert_eq!(shape, ReadGroupShape::FALLBACK);
    }

    /// **A misread of low quality is counted as one**, at its quality, though it is not one of its read's
    /// differences.
    #[test]
    fn a_mismatch_of_low_quality_is_a_mismatch() {
        let mut tally = SampleTally::default();
        let mut misread = solo("r2", b'C');
        misread.quality = 20;
        let mut reads = vec![solo("r1", b'A'), misread, solo("r3", b'A')];
        tally_position(100, b'A', &mut reads, &mut tally);
        let group = tally_of(&tally, GROUP_A);
        assert_eq!((group.counted_bases[20], group.mismatches[20]), (1, 1));
        assert_eq!((group.counted_bases[36], group.mismatches[36]), (2, 0));
    }

    /// **A mismatch in a read's middle does not excuse a difference at its end**: the read is not counted
    /// there either, and is where the base at hand is the difference at the end.
    #[test]
    fn a_mismatch_in_the_middle_of_a_read_with_one_at_its_end_is_not_counted() {
        let counted = |base_at_read_end: bool| {
            let mut tally = SampleTally::default();
            let mut read = solo("r1", b'C');
            read.base_at_read_end = base_at_read_end;
            read.read_differences = ReadDifferences {
                count: 2,
                at_read_end: 1,
            };
            let mut reads = vec![read, solo("r2", b'A')];
            tally_position(100, b'A', &mut reads, &mut tally);
            tally_of(&tally, GROUP_A).counted_bases[36]
        };
        assert_eq!((counted(false), counted(true)), (1, 2));
    }
}
