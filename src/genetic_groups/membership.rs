//! **Each sample's membership in the cohort's genetic groups** — the shares the genotype prior's
//! cohort term weights the other samples by (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §4).
//!
//! A cohort made of genetic groups — landraces from several regions, wild and cultivated
//! material — has pooled allele frequencies that describe none of its groups, and every sample
//! then looks more homozygous than it is (the Wahlund effect). The parameter pre-pass fits, for
//! each sample, a share in each of `G` groups, summing to one; calling builds each sample's
//! frequency at a locus from the groups it belongs to.
//!
//! **A cohort that is not split is one group, and every sample belongs wholly to it**
//! ([`GroupMembership::whole_cohort`]). A cohort with no structure above noise, a single sample,
//! or a parameters file written before the groups existed is called with that membership, by the
//! same code that calls a cohort of several groups: with one group the grouped prior's cohort
//! term is every other sample's expected copies, which is the pooled term exactly
//! (`calling::genotype_prior::group_cohort`). So there is no second way to build the prior, and
//! no `Option` saying which one a run takes.
//!
//! **One group holds no table.** Every sample's row is `[1]` whatever the cohort's size, so the
//! membership fits a run of any size and [`WHOLE_COHORT`] can be one shared value.

/// **How far a sample's shares may sum from one** before they are refused. The fit's own shares
/// sum to one up to floating-point rounding; a hand-edited file written to four decimals sums to
/// within 5 in 10,000 of it.
pub const SHARES_SUM_TOLERANCE: f64 = 1e-3;

/// **How far a row's sum may lie from one and still be one**: the rounding of adding a handful
/// of shares and of one division, with room to spare. A row inside it is held as written; a row
/// outside it (and inside [`SHARES_SUM_TOLERANCE`]) is divided by its sum, after which it is
/// inside. So a membership written to a parameters file and read again is the same to the bit,
/// however often.
///
/// Rows of twenty shares divided by their sum add up to within 5 in 10^15 of one; this is 200
/// times that.
pub const SHARES_SUM_ROUNDING: f64 = 1e-12;

/// **Each group's F_ST from the ancestral population is held inside this range**
/// (`calling_exact_posterior_groups.md` §3). The lower bound keeps the drift Beta's concentration
/// `(1 − f)/f` finite; a pair's F_ST is at least its break-even, so a group solved below it means
/// the pairs disagree with the model.
pub const GROUP_FST_RANGE: (f64, f64) = (0.001, 0.99);

/// **Each sample's share in each of the cohort's genetic groups**, in the run's sample order.
///
/// Held flat, `sample × group`, because calling reads one sample's row at a time and the
/// table is at most a few thousand samples by a handful of groups. **With one group the table is
/// empty**: every sample's only share is 1, which needs no row a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupMembership {
    group_count: usize,
    /// `sample × group`; empty where `group_count` is one.
    shares: Vec<f64>,
    /// Each group's F_ST from the ancestral population, inside [`GROUP_FST_RANGE`]; empty where
    /// `group_count` is one or no pairs' F_ST was given
    /// ([`GroupMembership::with_fst_between_groups`]).
    group_fst: Vec<f64>,
    /// The pairs' F_ST it was solved from, as given, so a run writes back the file it read.
    fst_between_groups: Vec<f64>,
}

/// **The membership of a cohort that is not split**: one group, every sample wholly in it. What
/// a run is called with when nothing fitted or supplied a split.
pub static WHOLE_COHORT: GroupMembership = GroupMembership::whole_cohort();

/// The one share every sample holds where the cohort is one group.
const WHOLE_SAMPLE: &[f64] = &[1.0];

/// Why a table of shares is not a membership.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum GroupMembershipError {
    /// No group at all: a cohort is at least one.
    #[error("0 groups, and a cohort is at least one group")]
    NoGroups,
    /// A run has at least one sample.
    #[error("no samples")]
    NoSamples,
    /// A sample's row does not hold one share a group.
    #[error("sample {sample} holds {found} shares for {group_count} groups")]
    WrongLength {
        sample: usize,
        found: usize,
        group_count: usize,
    },
    /// A share outside `[0, 1]`, or not a number.
    #[error(
        "sample {sample}'s share in group {group} is {share}, and a share is a fraction in [0, 1]"
    )]
    NotAFraction {
        sample: usize,
        group: usize,
        share: f64,
    },
    /// A sample's shares do not add up to the whole sample.
    #[error("sample {sample}'s shares sum to {sum}, not to 1")]
    DoesNotSumToOne { sample: usize, sum: f64 },
    /// The pairs' F_ST is not one value a pair of groups.
    #[error("{found} pairs' F_ST for {group_count} groups, which have {expected} pairs")]
    WrongPairCount {
        found: usize,
        group_count: usize,
        expected: usize,
    },
    /// A pair's F_ST outside `[0, 1]`, or not a number.
    #[error("pair {pair}'s F_ST is {fst}, and an F_ST is a fraction in [0, 1]")]
    FstNotAFraction { pair: usize, fst: f64 },
}

impl GroupMembership {
    /// **One group, every sample wholly in it**: the cohort pooled. Fits a run of any size.
    #[must_use]
    pub const fn whole_cohort() -> Self {
        Self {
            group_count: 1,
            shares: Vec::new(),
            group_fst: Vec::new(),
            fst_between_groups: Vec::new(),
        }
    }

    /// The membership of every sample, one row a sample in the run's order, one share a group.
    /// **A table of one group is checked like any other and then held as
    /// [`Self::whole_cohort`]**, since every row of it can only be `[1]`.
    ///
    /// # Errors
    ///
    /// [`GroupMembershipError`] for no groups, no samples, a row of the wrong length, a share
    /// outside `[0, 1]`, or a row that does not sum to one within [`SHARES_SUM_TOLERANCE`].
    ///
    /// **A row inside the tolerance is held divided by its sum**, so [`Self::shares_of`] returns
    /// shares that sum to one whatever the file's rounding. **A row that already sums to one,
    /// to within [`SHARES_SUM_ROUNDING`], is held as written**: dividing it again would move
    /// its shares by a unit in the last place, and for about one row in twenty of three groups
    /// or more would go on moving them at every reading.
    pub fn try_new(
        group_count: usize,
        shares_by_sample: &[Vec<f64>],
    ) -> Result<Self, GroupMembershipError> {
        if group_count == 0 {
            return Err(GroupMembershipError::NoGroups);
        }
        if shares_by_sample.is_empty() {
            return Err(GroupMembershipError::NoSamples);
        }
        let mut shares = Vec::with_capacity(shares_by_sample.len() * group_count);
        for (sample, row) in shares_by_sample.iter().enumerate() {
            if row.len() != group_count {
                return Err(GroupMembershipError::WrongLength {
                    sample,
                    found: row.len(),
                    group_count,
                });
            }
            for (group, &share) in row.iter().enumerate() {
                if !(0.0..=1.0).contains(&share) {
                    return Err(GroupMembershipError::NotAFraction {
                        sample,
                        group,
                        share,
                    });
                }
            }
            let sum: f64 = row.iter().sum();
            if (sum - 1.0).abs() > SHARES_SUM_TOLERANCE {
                return Err(GroupMembershipError::DoesNotSumToOne { sample, sum });
            }
            // Held divided by their sum, so every later use sees shares that sum to one. A row
            // that sums to 1.0005 otherwise gives the sample 1.0005 of a genome, which once
            // turned a genotype's probability negative (review of 2026-12-23, findings 1 and 9).
            //
            // Not a row whose sum is one already but for rounding: a divided row sums to one
            // only to the last place or two, so dividing whatever does not sum to exactly one
            // divides the same row again each time it is read back.
            if (sum - 1.0).abs() <= SHARES_SUM_ROUNDING {
                shares.extend_from_slice(row);
            } else {
                shares.extend(row.iter().map(|share| share / sum));
            }
        }
        if group_count == 1 {
            return Ok(Self::whole_cohort());
        }
        Ok(Self {
            group_count,
            shares,
            group_fst: Vec::new(),
            fst_between_groups: Vec::new(),
        })
    }

    /// **Each group's F_ST from the ancestral population, from each pair's**, which is what the
    /// exact posterior's drift between groups needs (`calling_exact_posterior_groups.md` §3).
    /// `pairs` is in the parameters file's order: `(1, 2), (1, 3), …, (2, 3), …`. **A membership
    /// of one group ignores them**: a fit that merged its groups into one still writes the last
    /// pair's F_ST.
    ///
    /// A group solved outside [`GROUP_FST_RANGE`] is clamped into it, and logged with the value
    /// before clamping.
    ///
    /// # Errors
    ///
    /// [`GroupMembershipError`] where the cohort is split and `pairs` is not one fraction a pair.
    pub fn with_fst_between_groups(mut self, pairs: &[f64]) -> Result<Self, GroupMembershipError> {
        if self.is_whole_cohort() {
            return Ok(self);
        }
        let expected = self.group_count * (self.group_count - 1) / 2;
        if pairs.len() != expected {
            return Err(GroupMembershipError::WrongPairCount {
                found: pairs.len(),
                group_count: self.group_count,
                expected,
            });
        }
        if let Some((pair, &fst)) = pairs
            .iter()
            .enumerate()
            .find(|(_, fst)| !(0.0..=1.0).contains(*fst))
        {
            return Err(GroupMembershipError::FstNotAFraction { pair, fst });
        }
        let solved = group_fst_from_pairs(self.group_count, pairs);
        let (low, high) = GROUP_FST_RANGE;
        if solved.iter().any(|f| !(low..=high).contains(f)) {
            tracing::info!(
                "each genetic group's F_ST from the ancestral population, solved from the pairs' \
                 {pairs:?}, is {solved:?}; held inside [{low}, {high}]"
            );
        }
        self.group_fst = solved.into_iter().map(|f| f.clamp(low, high)).collect();
        self.fst_between_groups = pairs.to_vec();
        Ok(self)
    }

    /// **The pairs' F_ST, as given** to [`Self::with_fst_between_groups`], in the parameters
    /// file's order: empty where the cohort is one group or none was given.
    #[must_use]
    pub fn fst_between_groups(&self) -> &[f64] {
        &self.fst_between_groups
    }

    /// **Each group's F_ST from the ancestral population**, inside [`GROUP_FST_RANGE`]: empty
    /// where the cohort is one group, or where no pairs' F_ST was given.
    #[must_use]
    pub fn group_fst(&self) -> &[f64] {
        &self.group_fst
    }

    /// How many groups the cohort was split into: one where it was not split.
    #[must_use]
    pub fn group_count(&self) -> usize {
        self.group_count
    }

    /// Whether the cohort is one group, every sample wholly in it.
    #[must_use]
    pub fn is_whole_cohort(&self) -> bool {
        self.group_count == 1
    }

    /// **Whether the membership fits a run of `samples` samples**: always for one group, which
    /// holds no table; otherwise when the table has exactly one row a sample.
    #[must_use]
    pub fn covers(&self, samples: usize) -> bool {
        self.is_whole_cohort() || self.shares.len() == samples * self.group_count
    }

    /// How many samples the table names, where there is one: `None` for one group, which fits
    /// any number.
    #[must_use]
    pub fn table_sample_count(&self) -> Option<usize> {
        (!self.is_whole_cohort()).then(|| self.shares.len() / self.group_count)
    }

    /// One sample's shares, one a group, summing to one: `[1]` for every sample where the cohort
    /// is one group.
    ///
    /// # Panics
    ///
    /// When the cohort is split and `sample` is past the table's last row.
    #[must_use]
    pub fn shares_of(&self, sample: usize) -> &[f64] {
        if self.is_whole_cohort() {
            return WHOLE_SAMPLE;
        }
        &self.shares[sample * self.group_count..(sample + 1) * self.group_count]
    }
}

/// **Each group's F_ST from the pairs'**, unclamped. Under the two-level model a pair's Hudson
/// F_ST is the mean of its two groups' own, `(f_g + f_h)/2` (`calling_exact_posterior_groups.md`
/// §3): two groups take the pair's value, three or more the least-squares solution over every
/// pair.
fn group_fst_from_pairs(groups: usize, pairs: &[f64]) -> Vec<f64> {
    if groups == 2 {
        return vec![pairs[0]; 2];
    }
    // Normal equations of (f_g + f_h)/2 = F_gh: each row has 1/2 at g and h. AᵀA has
    // (G − 1)/4 on the diagonal and 1/4 off it; Aᵀy holds each group's pair sum over two.
    let mut sums = vec![0.0; groups];
    let mut pair = 0;
    for g in 0..groups {
        for h in g + 1..groups {
            sums[g] += pairs[pair] / 2.0;
            sums[h] += pairs[pair] / 2.0;
            pair += 1;
        }
    }
    // (AᵀA) = ((G − 2)·I + J)/4, whose inverse is 4/(G − 2)·(I − J/(2G − 2)).
    let gf = groups as f64;
    let total: f64 = sums.iter().sum();
    sums.iter()
        .map(|&s| 4.0 / (gf - 2.0) * (s - total / (2.0 * gf - 2.0)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn split(groups: usize) -> GroupMembership {
        let mut row = vec![0.0; groups];
        row[0] = 1.0;
        GroupMembership::try_new(groups, &[row]).expect("one sample wholly in group 1")
    }

    /// **Each group's F_ST comes back from the pairs'** where the pairs fit the model exactly:
    /// two groups share the pair's value, three and four are solved exactly, a value below
    /// [`GROUP_FST_RANGE`] is held at its edge, and a table that is not one fraction a pair is
    /// refused. One group ignores the pairs.
    #[test]
    fn each_groups_fst_comes_back_from_the_pairs() {
        let fst = |groups: usize, pairs: &[f64]| {
            split(groups)
                .with_fst_between_groups(pairs)
                .expect("valid")
                .group_fst()
                .to_vec()
        };
        assert_eq!(fst(2, &[0.3]), vec![0.3, 0.3]);
        for own in [vec![0.1, 0.2, 0.4], vec![0.05, 0.1, 0.2, 0.3]] {
            let mut pairs = Vec::new();
            for g in 0..own.len() {
                for h in g + 1..own.len() {
                    pairs.push((own[g] + own[h]) / 2.0);
                }
            }
            for (got, want) in fst(own.len(), &pairs).iter().zip(&own) {
                assert!((got - want).abs() < 1e-12, "{got} for {want}");
            }
        }
        assert_eq!(fst(3, &[0.0004, 0.0004, 0.0004]), vec![0.001; 3]);
        assert_eq!(
            split(3).with_fst_between_groups(&[0.1, 0.2]),
            Err(GroupMembershipError::WrongPairCount {
                found: 2,
                group_count: 3,
                expected: 3
            })
        );
        assert!(matches!(
            split(2).with_fst_between_groups(&[f64::NAN]),
            Err(GroupMembershipError::FstNotAFraction { pair: 0, .. })
        ));
        assert!(split(2).group_fst().is_empty(), "none until given");
        assert!(
            GroupMembership::whole_cohort()
                .with_fst_between_groups(&[0.02])
                .expect("ignored")
                .group_fst()
                .is_empty()
        );
    }

    #[test]
    fn a_membership_holds_each_samples_row_in_order() {
        let membership =
            GroupMembership::try_new(2, &[vec![1.0, 0.0], vec![0.25, 0.75]]).expect("valid");
        assert_eq!(membership.group_count(), 2);
        assert_eq!(membership.table_sample_count(), Some(2));
        assert!(membership.covers(2));
        assert!(!membership.covers(3));
        assert_eq!(membership.shares_of(1), &[0.25, 0.75]);
    }

    /// **A row a file rounded, summing to within [`SHARES_SUM_TOLERANCE`] of one, is held
    /// divided by its sum.**
    #[test]
    fn a_row_that_sums_near_one_is_held_summing_to_one() {
        let membership =
            GroupMembership::try_new(2, &[vec![0.6005, 0.4], vec![0.25, 0.75]]).unwrap();
        let row = membership.shares_of(0);
        assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-15, "{row:?}");
        // The shares keep their proportion: 0.6005 to 0.4.
        assert!((row[0] / row[1] - 0.6005 / 0.4).abs() < 1e-12, "{row:?}");
        // A row that sums to exactly one is held as written.
        assert_eq!(membership.shares_of(1), &[0.25, 0.75]);
    }

    /// The rows of [`GroupMembership`], one `Vec` a sample: what a parameters file is written
    /// from.
    fn rows_of(membership: &GroupMembership, samples: usize) -> Vec<Vec<f64>> {
        (0..samples)
            .map(|sample| membership.shares_of(sample).to_vec())
            .collect()
    }

    /// **A membership built from its own rows is the same to the bit**: what a run writes to
    /// the parameters file and the next run reads. Before 2026-12-25 every row that did not sum
    /// to exactly one was divided again at each reading: of rows of three shares rounded to
    /// four decimals, as the group fit writes them, about 1 in 20 changed at the second reading
    /// and went on changing.
    #[test]
    fn a_membership_read_back_from_its_own_rows_does_not_change() {
        // Shares as the fit rounds them, from a fixed sequence: 3,000 rows of three, four and
        // five groups.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut draw = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for groups in [3usize, 4, 5] {
            let rows: Vec<Vec<f64>> = (0..1_000)
                .map(|_| {
                    let raw: Vec<f64> = (0..groups).map(|_| draw() + 1e-3).collect();
                    let total: f64 = raw.iter().sum();
                    raw.iter()
                        .map(|share| (share / total * 1e4).round() / 1e4)
                        .collect()
                })
                .collect();
            let first = GroupMembership::try_new(groups, &rows).expect("shares of each sample");
            let second = GroupMembership::try_new(groups, &rows_of(&first, rows.len()))
                .expect("its own rows");
            let changed = (0..rows.len())
                .filter(|&sample| first.shares_of(sample) != second.shares_of(sample))
                .count();
            assert_eq!(
                changed, 0,
                "rows of {groups} shares changed at the second reading"
            );
        }
    }

    /// **A row that sums to one but for the rounding of the sum is held as written.** These
    /// three four-decimal shares add up to 0.9999999999999999 in floating point; divided by
    /// that, each would move by a unit in its last place, and the parameters file would show
    /// 0.42010000000000003 for a share the fit wrote as 0.4201.
    #[test]
    fn a_row_that_sums_to_one_but_for_rounding_is_held_as_written() {
        let row = vec![0.4201, 0.2783, 0.3016];
        assert_ne!(row.iter().sum::<f64>(), 1.0, "the case this is about");
        let membership = GroupMembership::try_new(3, std::slice::from_ref(&row)).unwrap();
        assert_eq!(membership.shares_of(0), row.as_slice());
    }

    /// **One group is the whole cohort, whatever its size**: every sample's share is 1, a table
    /// of one group checks like any other and is then held without rows, and no group at all is
    /// refused.
    #[test]
    fn one_group_is_the_whole_cohort() {
        assert!(WHOLE_COHORT.is_whole_cohort());
        assert_eq!(WHOLE_COHORT.group_count(), 1);
        assert_eq!(WHOLE_COHORT.table_sample_count(), None);
        assert!(WHOLE_COHORT.covers(1) && WHOLE_COHORT.covers(5000));
        assert_eq!(WHOLE_COHORT.shares_of(0), &[1.0]);
        assert_eq!(WHOLE_COHORT.shares_of(4999), &[1.0]);
        assert_eq!(
            GroupMembership::try_new(1, &[vec![1.0], vec![1.0]]),
            Ok(GroupMembership::whole_cohort())
        );
        assert!(matches!(
            GroupMembership::try_new(1, &[vec![0.5]]),
            Err(GroupMembershipError::DoesNotSumToOne { .. })
        ));
        assert_eq!(
            GroupMembership::try_new(0, &[vec![]]),
            Err(GroupMembershipError::NoGroups)
        );
    }

    #[test]
    fn a_row_that_is_not_a_whole_sample_is_refused() {
        assert_eq!(
            GroupMembership::try_new(2, &[vec![0.5, 0.4]]),
            Err(GroupMembershipError::DoesNotSumToOne {
                sample: 0,
                sum: 0.9
            })
        );
        assert!(matches!(
            GroupMembership::try_new(2, &[vec![1.2, -0.2]]),
            Err(GroupMembershipError::NotAFraction {
                sample: 0,
                group: 0,
                ..
            })
        ));
        assert!(matches!(
            GroupMembership::try_new(2, &[vec![1.0]]),
            Err(GroupMembershipError::WrongLength { found: 1, .. })
        ));
        assert!(matches!(
            GroupMembership::try_new(2, &[vec![f64::NAN, 1.0]]),
            Err(GroupMembershipError::NotAFraction { .. })
        ));
    }

    // Tests added by the review of the tests of 2026-12-25: each fails under one deliberate
    // wrong change to `try_new` or `covers` that no test noticed
    // (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`).

    /// **A table with no sample is refused**: it would cover a run of no samples and nothing
    /// else, and the mistake behind it is better said where the table is built.
    #[test]
    fn a_table_of_no_samples_is_refused() {
        assert_eq!(
            GroupMembership::try_new(2, &[]),
            Err(GroupMembershipError::NoSamples)
        );
    }

    /// **A negative share is refused as a share, also in a row that sums to one within the
    /// tolerance.** `[-0.0004, 1]` sums to 0.9996, which the check of the sum lets through, so
    /// only the check of each share stands between this row and a negative weight on a group.
    #[test]
    fn a_negative_share_in_a_row_that_sums_to_one_is_refused() {
        assert_eq!(
            GroupMembership::try_new(2, &[vec![1.0, 0.0], vec![-0.0004, 1.0]]),
            Err(GroupMembershipError::NotAFraction {
                sample: 1,
                group: 0,
                share: -0.0004
            })
        );
    }

    /// **The sum of a row may lie [`SHARES_SUM_TOLERANCE`] from one, and no further**: a row
    /// that sums to 1.0009 or 0.9991 is taken, one that sums to 1.002 or 0.998 is refused.
    #[test]
    fn a_row_two_thousandths_from_one_is_refused() {
        for last in [0.4009, 0.3991] {
            assert!(
                GroupMembership::try_new(2, &[vec![0.6, last]]).is_ok(),
                "0.6 + {last}"
            );
        }
        for last in [0.402, 0.398] {
            assert!(
                matches!(
                    GroupMembership::try_new(2, &[vec![0.6, last]]),
                    Err(GroupMembershipError::DoesNotSumToOne { sample: 0, .. })
                ),
                "0.6 + {last}"
            );
        }
    }

    /// **"One but for rounding" is [`SHARES_SUM_ROUNDING`] wide and no wider.** A row whose sum
    /// is one part in 10^9 above one is not a rounded sum: it is divided, and is then held
    /// summing to one within that rounding. Left as written it would sum to something else
    /// than one in every later use.
    #[test]
    fn a_row_a_billionth_above_one_is_divided_by_its_sum() {
        let row = vec![0.5, 0.500_000_001];
        let membership = GroupMembership::try_new(2, std::slice::from_ref(&row)).unwrap();
        let held = membership.shares_of(0);
        assert_ne!(held, row.as_slice());
        assert!(
            (held.iter().sum::<f64>() - 1.0).abs() <= SHARES_SUM_ROUNDING,
            "{held:?}"
        );
    }

    /// **A table covers a run of exactly as many samples as it has rows**: not one sample more
    /// and not one fewer. A table longer than the run would give the run's samples the first
    /// rows of a table made for another cohort.
    #[test]
    fn a_table_longer_than_the_run_does_not_cover_it() {
        let rows = vec![vec![1.0, 0.0], vec![0.25, 0.75], vec![0.0, 1.0]];
        let membership = GroupMembership::try_new(2, &rows).unwrap();
        assert!(membership.covers(3));
        assert!(!membership.covers(2));
        assert!(!membership.covers(4));
    }
}
