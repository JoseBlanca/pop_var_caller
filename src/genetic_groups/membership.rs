//! **Each sample's membership in the cohort's genetic groups** — the shares the genotype prior's
//! cohort term weights the other samples by (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §4).
//!
//! A cohort made of genetic groups — landraces from several regions, wild and cultivated
//! material — has pooled allele frequencies that describe none of its groups, and every sample
//! then looks more homozygous than it is (the Wahlund effect). The parameter pre-pass fits, for
//! each sample, a share in each of `G` groups, summing to one; calling builds each sample's
//! frequency at a locus from the groups it belongs to.
//!
//! **One group is not a value of this type.** A cohort with no structure above noise, a single
//! sample, or a parameters file written before the groups existed has no membership at all, and
//! calling then builds today's pooled prior exactly. That absence is spelled `None` wherever a
//! membership is optional, one named way to say it, so a reader cannot confuse *one group* with
//! *a table of shares that happens to have one column*.

/// **How far a sample's shares may sum from one** before they are refused. The fit's own shares
/// sum to one up to floating-point rounding; a hand-edited file written to four decimals sums to
/// within 5 in 10,000 of it.
pub const SHARES_SUM_TOLERANCE: f64 = 1e-3;

/// **Each sample's share in each of the cohort's genetic groups**, in the run's sample order.
///
/// Held flat, `sample × group`, because calling reads one sample's row at a time and the
/// table is at most a few thousand samples by a handful of groups.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupMembership {
    group_count: usize,
    shares: Vec<f64>,
}

/// Why a table of shares is not a membership.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum GroupMembershipError {
    /// Fewer than two groups: one group is the absence of a membership, not a table of it.
    #[error("{0} groups; one group is no membership at all, and is written as none")]
    TooFewGroups(usize),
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
    /// The membership of every sample, one row a sample in the run's order, one share a group.
    ///
    /// # Errors
    ///
    /// [`GroupMembershipError`] for fewer than two groups, no samples, a row of the wrong
    /// length, a share outside `[0, 1]`, or a row that does not sum to one within
    /// [`SHARES_SUM_TOLERANCE`].
    pub fn try_new(
        group_count: usize,
        shares_by_sample: &[Vec<f64>],
    ) -> Result<Self, GroupMembershipError> {
        if group_count < 2 {
            return Err(GroupMembershipError::TooFewGroups(group_count));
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
        Ok(Self {
            group_count,
            shares,
        })
    }

    /// How many groups the cohort was split into: at least two.
    #[must_use]
    pub fn group_count(&self) -> usize {
        self.group_count
    }

    /// How many samples the table covers.
    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.shares.len() / self.group_count
    }

    /// One sample's shares, one a group, summing to one.
    ///
    /// # Panics
    ///
    /// When `sample` is not below [`Self::sample_count`].
    #[must_use]
    pub fn shares_of(&self, sample: usize) -> &[f64] {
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
        assert_eq!(membership.sample_count(), 2);
        assert_eq!(membership.shares_of(1), &[0.25, 0.75]);
    }

    #[test]
    fn one_group_is_not_a_membership() {
        assert_eq!(
            GroupMembership::try_new(1, &[vec![1.0]]),
            Err(GroupMembershipError::TooFewGroups(1))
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
