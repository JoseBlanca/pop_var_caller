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
}

impl GroupMembership {
    /// **One group, every sample wholly in it**: the cohort pooled. Fits a run of any size.
    #[must_use]
    pub const fn whole_cohort() -> Self {
        Self {
            group_count: 1,
            shares: Vec::new(),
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
            shares.extend_from_slice(row);
        }
        if group_count == 1 {
            return Ok(Self::whole_cohort());
        }
        Ok(Self {
            group_count,
            shares,
        })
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

#[cfg(test)]
mod tests {
    use super::*;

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
}
