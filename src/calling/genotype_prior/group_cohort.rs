//! **The cohort term when the cohort splits into genetic groups**: what the other samples showed
//! at a locus, weighted by the groups each shares with the sample being scored
//! (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §4, §10).
//!
//! With one group the prior's cohort term is `cohort(a) − own(a)`: every other sample's
//! expected copies of allele `a`. A cohort of wild and cultivated material has pooled
//! frequencies that describe neither, so with groups the term is built per group:
//!
//! ```text
//! group copies        C_g(a) = Σ_j Q_jg · e_j(a)          N_g = Σ_j Q_jg · m
//! sample i, others    n_i = Σ_g Q_ig · (N_g − Q_ig · m)    (chromosomes' worth)
//!                     n_i · f_i(a) = Σ_g Q_ig · (C_g(a) − Q_ig · e_i(a))
//! pulled              w_i = n_i / (n_i + c)
//!                     term(a) = w_i · n_i · f_i(a) + (n_i · c / (n_i + c)) · f_pooled(a | not i)
//! ```
//!
//! where `Q` are the samples' shares, `e` their expected copies, `m` the ploidy and
//! `f_pooled(a | not i) = (cohort(a) − e_i(a)) / (N − m)`. The term is `n_i · f′_i(a)` with
//! `f′_i = w_i · f_i + (1 − w_i) · f_pooled`: the sample's frequency from its groups, pulled
//! towards the cohort's by `c` chromosomes, held with `n_i` chromosomes' conviction. **No division
//! by a group's size**, so a group with no other member gives a zero term rather than a `NaN`.
//!
//! **With one group the formula is today's**: `Q = 1`, so `n_i = N − m`, `f_i = f_pooled` and the
//! term is `cohort(a) − e_i(a)`. The caller keeps today's code for a run with no membership, so
//! such a run is byte-identical by construction, not by rounding.
//!
//! **The sample's own reads are left out of its groups**, as they are left out of the pooled term:
//! its own copies are taken off each group's in proportion to its share there.

/// **How many chromosomes' worth the cohort's pooled frequency pulls a group frequency by**: five
/// diploid samples. Measured in the research (`doc/devel/reports/cohort_groups_2026-12-08.md`
/// §4.2): with groups of 4 it halved the extra false heterozygotes small groups call and kept three
/// quarters of the gain; with groups of 14 to 20 it was nearly neutral. A constant, not fitted;
/// step 5 of the plan sets it.
pub const POOLED_PULL_CHROMOSOMES: f64 = 10.0;

/// **Each group's expected copies of each allele, and its chromosomes**, summed over the scratch
/// rows in row order: `group_copies` is `groups × alleles`, group-major.
///
/// `shares_by_row` is `rows × groups`, `copies_by_row` `rows × alleles`. Rows are added in order,
/// starting from zero, so the result does not depend on how the caller reached it.
///
/// # Panics
///
/// When the tables' lengths disagree.
pub fn sum_group_copies(
    shares_by_row: &[f64],
    copies_by_row: &[f64],
    ploidy: f64,
    group_copies: &mut [f64],
    group_chromosomes: &mut [f64],
) {
    let groups = group_chromosomes.len();
    assert!(groups > 0, "at least one group");
    let alleles = group_copies.len() / groups;
    assert_eq!(group_copies.len(), groups * alleles, "groups × alleles");
    assert!(alleles > 0, "at least one allele");
    let rows = shares_by_row.len() / groups;
    assert_eq!(shares_by_row.len(), rows * groups, "rows × groups shares");
    assert_eq!(copies_by_row.len(), rows * alleles, "rows × alleles copies");
    group_copies.fill(0.0);
    group_chromosomes.fill(0.0);
    for (shares, copies) in shares_by_row
        .chunks_exact(groups)
        .zip(copies_by_row.chunks_exact(alleles))
    {
        for (g, &share) in shares.iter().enumerate() {
            group_chromosomes[g] += share * ploidy;
            for (total, &c) in group_copies[g * alleles..(g + 1) * alleles]
                .iter_mut()
                .zip(copies)
            {
                *total += share * c;
            }
        }
    }
}

/// **One sample's cohort term with groups**: `term(a)` of the module's formula, written over `out`,
/// each entry at least zero.
///
/// `shares` is the sample's share in each group; `group_copies` and `group_chromosomes` are
/// [`sum_group_copies`]'; `cohort_copies` is the pooled sum the loop keeps, `own_copies` the
/// sample's own expected copies, `ploidy` its chromosomes, and `pull` the pooled frequency's weight
/// in chromosomes ([`POOLED_PULL_CHROMOSOMES`]).
///
/// # Panics
///
/// When the lengths disagree.
#[allow(
    clippy::too_many_arguments,
    reason = "the sample's shares and copies, the groups' sums, the pooled sum, and the pull"
)]
pub fn fill_group_cohort_term(
    shares: &[f64],
    group_copies: &[f64],
    group_chromosomes: &[f64],
    cohort_copies: &[f64],
    own_copies: &[f64],
    ploidy: f64,
    pull: f64,
    out: &mut [f64],
) {
    let groups = shares.len();
    let alleles = out.len();
    assert_eq!(
        group_chromosomes.len(),
        groups,
        "one chromosome count a group"
    );
    assert_eq!(group_copies.len(), groups * alleles, "groups × alleles");
    assert_eq!(cohort_copies.len(), alleles, "one pooled count an allele");
    assert_eq!(own_copies.len(), alleles, "one own count an allele");
    let others: f64 = shares
        .iter()
        .zip(group_chromosomes)
        .map(|(&q, &n)| q * (n - q * ploidy))
        .sum::<f64>()
        .max(0.0);
    let cohort_chromosomes: f64 = group_chromosomes.iter().sum();
    let pooled_others = cohort_chromosomes - ploidy;
    let weight = others / (others + pull);
    let pooled_weight = if pooled_others > 1e-9 {
        others * pull / (others + pull) / pooled_others
    } else {
        0.0
    };
    for (a, slot) in out.iter_mut().enumerate() {
        let from_groups: f64 = shares
            .iter()
            .enumerate()
            .map(|(g, &q)| q * (group_copies[g * alleles + a] - q * own_copies[a]))
            .sum();
        let from_cohort = cohort_copies[a] - own_copies[a];
        *slot = (weight * from_groups + pooled_weight * from_cohort).max(0.0);
    }
}

/// **The sample's concentration: the seed plus its cohort term**, entry by entry.
///
/// # Panics
///
/// When the lengths disagree, or a term entry is negative or not finite — a term this module
/// built is neither, so either is a caller that handed in a buffer nobody filled.
pub fn fill_sample_concentration_from_term(
    seed: super::Concentration<'_>,
    term: &[f64],
    out: &mut [f64],
) {
    let seed = seed.get();
    assert_eq!(term.len(), seed.len(), "one term entry an allele");
    assert_eq!(out.len(), seed.len(), "one output entry an allele");
    for ((slot, &s), &t) in out.iter_mut().zip(seed).zip(term) {
        assert!(t.is_finite() && t >= 0.0, "a cohort term of {t} copies");
        *slot = s + t;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two groups of three diploid samples, each sample wholly in one; allele 1 common in group 0,
    /// absent in group 1.
    fn two_groups() -> (Vec<f64>, Vec<f64>) {
        let shares = vec![1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0];
        let copies = vec![0.0, 2.0, 1.0, 1.0, 0.0, 2.0, 2.0, 0.0, 2.0, 0.0, 2.0, 0.0];
        (shares, copies)
    }

    #[test]
    fn groups_sum_their_members_copies() {
        let (shares, copies) = two_groups();
        let mut group_copies = vec![f64::NAN; 4];
        let mut chromosomes = vec![f64::NAN; 2];
        sum_group_copies(&shares, &copies, 2.0, &mut group_copies, &mut chromosomes);
        assert_eq!(group_copies, [1.0, 5.0, 6.0, 0.0]);
        assert_eq!(chromosomes, [6.0, 6.0]);
    }

    #[test]
    fn one_group_gives_the_pooled_leave_one_out_term() {
        let shares = vec![1.0; 4];
        let copies = vec![0.0, 2.0, 1.0, 1.0, 2.0, 0.0, 2.0, 0.0];
        let mut group_copies = vec![0.0; 2];
        let mut chromosomes = vec![0.0; 1];
        sum_group_copies(&shares, &copies, 2.0, &mut group_copies, &mut chromosomes);
        let cohort = group_copies.clone();
        let mut out = [0.0; 2];
        fill_group_cohort_term(
            &[1.0],
            &group_copies,
            &chromosomes,
            &cohort,
            &copies[2..4],
            2.0,
            POOLED_PULL_CHROMOSOMES,
            &mut out,
        );
        let want = [cohort[0] - 1.0, cohort[1] - 1.0];
        for (got, want) in out.iter().zip(want) {
            assert!((got - want).abs() < 1e-12, "{out:?} against {want:?}");
        }
    }

    #[test]
    fn a_sample_is_judged_mostly_by_its_own_group() {
        let (shares, copies) = two_groups();
        let mut group_copies = vec![0.0; 4];
        let mut chromosomes = vec![0.0; 2];
        sum_group_copies(&shares, &copies, 2.0, &mut group_copies, &mut chromosomes);
        let cohort = [7.0, 5.0];
        // Sample 0 (group 0, own copies [0, 2]): its group-mates carry one copy of allele 0 in
        // four chromosomes; the whole cohort, seven in ten.
        let mut out = [0.0; 2];
        fill_group_cohort_term(
            &shares[0..2],
            &group_copies,
            &chromosomes,
            &cohort,
            &copies[0..2],
            2.0,
            POOLED_PULL_CHROMOSOMES,
            &mut out,
        );
        // n = 4; w = 4/14; group part [1, 3]; pooled part 4·10/14 · [7, 3]/10.
        let want = [
            4.0 / 14.0 + 4.0 / 14.0 * 7.0,
            4.0 / 14.0 * 3.0 + 4.0 / 14.0 * 3.0,
        ];
        for (got, want) in out.iter().zip(want) {
            assert!((got - want).abs() < 1e-12, "{out:?} against {want:?}");
        }
        // Four chromosomes' worth in all, as many as its group-mates carry.
        assert!((out.iter().sum::<f64>() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn a_group_of_one_gives_no_term_and_no_nan() {
        let shares = [1.0, 0.0, 0.0, 1.0];
        let copies = [0.0, 2.0, 2.0, 0.0];
        let mut group_copies = vec![0.0; 4];
        let mut chromosomes = vec![0.0; 2];
        sum_group_copies(&shares, &copies, 2.0, &mut group_copies, &mut chromosomes);
        let mut out = [f64::NAN; 2];
        fill_group_cohort_term(
            &shares[0..2],
            &group_copies,
            &chromosomes,
            &[2.0, 2.0],
            &copies[0..2],
            2.0,
            POOLED_PULL_CHROMOSOMES,
            &mut out,
        );
        assert_eq!(out, [0.0, 0.0]);
    }
}
