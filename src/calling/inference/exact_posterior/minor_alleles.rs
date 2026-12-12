//! **Every sample's genotype probabilities at an ordinary site with three or more alleles: the
//! major allele against the rest** (`doc/devel/ng/spec/calling_multiallelic_posterior.md`).
//!
//! The allele with the most expected copies is the *major* allele; every other candidate is a
//! *minor* one. Two numbers describe the site's frequencies: `u`, the minor alleles' total
//! frequency, and each minor allele's share of it, `s_b`. Under the seed's Dirichlet they are
//! independent, and the method keeps them apart:
//!
//! 1. **A preliminary pass** over every sample (a plug-in posterior, five times) gives each
//!    sample's expected copies of each allele: which allele is the major one, and the shares.
//! 2. **Each sample's evidence is collapsed** to "how many minor copies", read at fixed shares
//!    (per genetic group for a sample wholly in one, the cohort's otherwise), with its own
//!    likelihood of carrying only minor copies identical by descent.
//! 3. **The two-allele integral** over `u` runs on those rows, grouped or not, and returns each
//!    sample's leave-one-out random-mating prior over minor copies, `R_i(k) = E_{−i}[C(m, k)
//!    u^k (1 − u)^(m − k)]`.
//! 4. **Each sample's own shares** are a Dirichlet over the minor alleles from the *other*
//!    samples' copies, and its prior over every genotype is `R_i(k)` times the shares' moments
//!    (a Dirichlet-multinomial), plus the inbred term:
//!
//! ```text
//! prior_i(g) = (1 − F_i) · [C(m; counts of g) / C(m, k)] · R_i(k) · D_i(c)
//!            + F_i · [g homozygous] · (1 − E_i  for the major allele,  E_i · β_i(b) / B_i  for b)
//! D_i(c)     = Γ(B_i) / Γ(B_i + k) · Π_b Γ(β_i(b) + c_b) / Γ(β_i(b)),   E_i = Σ_k (k / m) R_i(k)
//! ```
//!
//! with `k` the genotype's minor copies, `c_b` its copies of minor allele `b`, `β_i(b)` the seed's
//! concentration for `b` plus the other samples' preliminary copies of it, and `B_i = Σ_b β_i(b)`.
//!
//! **At one sample this is the loop's Dirichlet-multinomial prior**, and at two alleles with the
//! reference the major allele it is the two-allele exact posterior.

use super::groups::{GroupedCopiesRow, GroupedExactPosteriorScratch};
use super::{CopiesRow, ExactPosteriorScratch};
use crate::calling::genotype_table::GenotypeTableView;
use crate::calling::quality::reads_said_nothing;
use crate::float;
use crate::genetics::lgamma;
use crate::types::{InbreedingF, LogProb};

/// Passes of the preliminary plug-in posterior. Its copies only pick the major allele and set
/// the shares, and need not converge (spec §3.1).
const PRELIMINARY_PASSES: usize = 5;
/// A sample's share in a group at or above which it is wholly in that group, as for the grouped
/// two-allele computation.
const WHOLLY_IN_ONE_GROUP: f64 = 0.999;

/// What one sample's row holds, as the caller hands it over.
pub(crate) struct MultiAlleleRow<'a> {
    /// The sample's genotype log-likelihoods, in the genotype table's order.
    pub(crate) log_likelihoods: &'a [LogProb],
    /// Its inbreeding coefficient.
    pub(crate) inbreeding: InbreedingF,
    /// Its share in each genetic group, summing to one: `[1.0]` where the cohort is not split.
    pub(crate) shares: &'a [f64],
}

/// The per-worker working space, grown to the largest locus and never shrunk.
#[derive(Default, Debug)]
pub(crate) struct MinorAllelesScratch {
    /// `rows × genotypes`: each sample's likelihoods, divided by their largest.
    likelihood: Vec<f64>,
    inbreeding: Vec<f64>,
    uninformative: Vec<bool>,
    /// `rows × groups`.
    shares: Vec<f64>,
    /// One entry a row: the group it is wholly in, if any.
    home: Vec<Option<usize>>,
    /// One entry a genotype: its multinomial coefficient `C(m; counts)`.
    multinomial: Vec<f64>,
    /// One entry an allele: the genotype homozygous for it.
    homozygote_of: Vec<usize>,
    /// `K` entries: the preliminary pass's frequencies.
    preliminary_frequency: Vec<f64>,
    /// One entry a genotype: its random-mating probability at the preliminary frequencies.
    preliminary_genotype: Vec<f64>,
    /// `rows × K`: each sample's preliminary expected copies of each allele.
    copies: Vec<f64>,
    /// `groups × K` then `K`: each group's copies (each sample weighted by its share in the
    /// group), then the cohort's.
    group_copies: Vec<f64>,
    cohort_copies: Vec<f64>,
    /// `rows × K`: each sample's fixed shares of the minor alleles, zero at the major one.
    fixed_shares: Vec<f64>,
    /// `rows × K`: each sample's own Dirichlet over the minor alleles, `β_i(b)`, zero at the major.
    own_concentration: Vec<f64>,
    /// `rows × (ploidy + 1)` and one a row: the collapsed rows.
    collapsed: Vec<f64>,
    collapsed_by_descent: Vec<f64>,
    /// Working row of one genotype's posterior terms.
    work: Vec<f64>,
    /// `rows × genotypes`, in the genotype table's order: the answer.
    posterior: Vec<f64>,
    /// `rows × K`: each sample's expected copies of every allele.
    expected_copies: Vec<f64>,
    /// The two-allele computations the integral over `u` runs in.
    one_group: ExactPosteriorScratch,
    grouped: GroupedExactPosteriorScratch,
    allele_count: usize,
    genotype_count: usize,
    major: usize,
    rows: usize,
}

impl MinorAllelesScratch {
    /// Every sample's posterior over the genotypes of a locus with three or more alleles.
    ///
    /// `seed` is the locus's concentration, one entry an allele in the table's order;
    /// `drift_fst[g]` is group `g`'s F_ST from the ancestral population, and is read only where
    /// the rows' shares name two groups or more.
    ///
    /// # Panics
    ///
    /// On fewer than two alleles, a seed entry that is not positive, no rows, a row whose widths
    /// disagree with the table or the groups, a split cohort that is not diploid, or a split
    /// cohort without one F_ST a group.
    pub(crate) fn compute<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = MultiAlleleRow<'a>>,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        drift_fst: &[f64],
    ) {
        let allele_count = genotypes.allele_count();
        assert!(
            allele_count >= 2,
            "a locus has at least two alleles, got {allele_count}"
        );
        assert_eq!(seed.len(), allele_count, "one seed concentration an allele");
        assert!(
            seed.iter().all(|a| a.is_finite() && *a > 0.0),
            "every seed concentration is positive, got {seed:?}"
        );
        assert!(rows.len() > 0, "a locus is called on at least one sample");
        let group_count = self.load(rows, genotypes);
        self.preliminary_copies(genotypes, seed);
        self.choose_shares(seed, group_count);
        self.collapse(genotypes);
        let ploidy = usize::from(genotypes.ploidy().get());
        let minor_total: f64 = (0..allele_count)
            .filter(|&a| a != self.major)
            .map(|a| seed[a])
            .sum();
        let two_allele_seed = [seed[self.major], minor_total];
        let width = ploidy + 1;
        if group_count > 1 {
            assert_eq!(
                ploidy, 2,
                "the grouped computation is written for diploid loci"
            );
            assert_eq!(drift_fst.len(), group_count, "one F_ST a group");
            let collapsed = &self.collapsed;
            let by_descent = &self.collapsed_by_descent;
            let inbreeding = &self.inbreeding;
            let uninformative = &self.uninformative;
            let shares = &self.shares;
            self.grouped.compute_from_copies(
                (0..self.rows).map(|row| GroupedCopiesRow {
                    likelihood_by_copies: [
                        collapsed[row * width],
                        collapsed[row * width + 1],
                        collapsed[row * width + 2],
                    ],
                    all_alternative_by_descent: by_descent[row],
                    inbreeding: inbreeding[row],
                    uninformative: uninformative[row],
                    shares: &shares[row * group_count..(row + 1) * group_count],
                }),
                two_allele_seed,
                drift_fst,
            );
        } else {
            let collapsed = &self.collapsed;
            let by_descent = &self.collapsed_by_descent;
            let inbreeding = &self.inbreeding;
            let uninformative = &self.uninformative;
            self.one_group.compute_from_copies(
                (0..self.rows).map(|row| CopiesRow {
                    likelihood_by_copies: &collapsed[row * width..(row + 1) * width],
                    all_alternative_by_descent: by_descent[row],
                    inbreeding: inbreeding[row],
                    uninformative: uninformative[row],
                }),
                ploidy,
                two_allele_seed,
            );
        }
        self.fill_posteriors(genotypes, group_count > 1);
    }

    /// Sample `row`'s posterior, in the genotype table's order.
    pub(crate) fn posterior(&self, row: usize) -> &[f64] {
        &self.posterior[row * self.genotype_count..(row + 1) * self.genotype_count]
    }

    /// Sample `row`'s expected copies of every allele: zero where its reads said nothing.
    pub(crate) fn expected_copies(&self, row: usize) -> &[f64] {
        &self.expected_copies[row * self.allele_count..(row + 1) * self.allele_count]
    }

    /// The allele taken as the major one at the last locus.
    #[cfg(test)]
    pub(crate) fn major_allele(&self) -> usize {
        self.major
    }

    /// Load the rows; returns the number of groups their shares name.
    fn load<'a>(
        &mut self,
        rows: impl Iterator<Item = MultiAlleleRow<'a>>,
        genotypes: &GenotypeTableView<'_>,
    ) -> usize {
        let genotype_count = genotypes.genotype_count();
        let allele_count = genotypes.allele_count();
        self.genotype_count = genotype_count;
        self.allele_count = allele_count;
        self.likelihood.clear();
        self.inbreeding.clear();
        self.uninformative.clear();
        self.shares.clear();
        self.home.clear();
        let mut group_count = None;
        for row in rows {
            assert_eq!(
                row.log_likelihoods.len(),
                genotype_count,
                "one log-likelihood a genotype"
            );
            let groups = *group_count.get_or_insert(row.shares.len());
            assert!(groups >= 1, "a row has a share in at least one group");
            assert_eq!(row.shares.len(), groups, "every row has one share a group");
            let largest = row
                .log_likelihoods
                .iter()
                .map(|l| l.get())
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                largest.is_finite(),
                "a genotype log-likelihood row with no finite entry"
            );
            self.likelihood.extend(
                row.log_likelihoods
                    .iter()
                    .map(|l| float::exp(l.get() - largest)),
            );
            self.inbreeding.push(row.inbreeding.get());
            self.uninformative
                .push(reads_said_nothing(row.log_likelihoods));
            self.shares.extend_from_slice(row.shares);
            let (top, top_share) =
                row.shares
                    .iter()
                    .enumerate()
                    .fold((0, f64::NEG_INFINITY), |best, (g, &s)| {
                        if s > best.1 { (g, s) } else { best }
                    });
            self.home
                .push((top_share >= WHOLLY_IN_ONE_GROUP).then_some(top));
        }
        self.rows = self.inbreeding.len();
        self.multinomial.clear();
        self.multinomial.extend(
            genotypes
                .log_multinomial_coeffs()
                .iter()
                .map(|&c| float::exp(c)),
        );
        let ploidy = genotypes.ploidy().get() as u32;
        let counts = genotypes.genotype_allele_counts();
        self.homozygote_of.clear();
        for allele in 0..allele_count {
            let genotype = (0..genotype_count)
                .find(|&g| counts[g * allele_count + allele] == ploidy)
                .expect("every allele has its homozygote in the table");
            self.homozygote_of.push(genotype);
        }
        group_count.expect("at least one row")
    }

    /// Spec §3.1: each sample's expected copies of each allele from a plug-in posterior over
    /// every sample, and the major allele.
    fn preliminary_copies(&mut self, genotypes: &GenotypeTableView<'_>, seed: &[f64]) {
        let allele_count = self.allele_count;
        let genotype_count = self.genotype_count;
        let counts = genotypes.genotype_allele_counts();
        let seed_total: f64 = seed.iter().sum();
        self.preliminary_frequency.clear();
        self.preliminary_frequency
            .extend(seed.iter().map(|a| a / seed_total));
        self.copies.clear();
        self.copies.resize(self.rows * allele_count, 0.0);
        self.work.resize(genotype_count, 0.0);
        self.preliminary_genotype.resize(genotype_count, 0.0);
        for _ in 0..PRELIMINARY_PASSES {
            for g in 0..genotype_count {
                let mut product = self.multinomial[g];
                for (allele, &frequency) in self.preliminary_frequency.iter().enumerate() {
                    for _ in 0..counts[g * allele_count + allele] {
                        product *= frequency;
                    }
                }
                self.preliminary_genotype[g] = product;
            }
            for row in 0..self.rows {
                let own = &mut self.copies[row * allele_count..(row + 1) * allele_count];
                own.fill(0.0);
                if self.uninformative[row] {
                    continue;
                }
                let f = self.inbreeding[row];
                let likelihood = &self.likelihood[row * genotype_count..(row + 1) * genotype_count];
                let mut total = 0.0;
                for ((work, &l), &genotype) in self.work[..genotype_count]
                    .iter_mut()
                    .zip(likelihood)
                    .zip(&self.preliminary_genotype[..genotype_count])
                {
                    *work = l * (1.0 - f) * genotype;
                }
                for (allele, &homozygote) in self.homozygote_of.iter().enumerate() {
                    self.work[homozygote] +=
                        likelihood[homozygote] * f * self.preliminary_frequency[allele];
                }
                for value in &self.work[..genotype_count] {
                    total += value;
                }
                for g in 0..genotype_count {
                    let posterior = self.work[g] / total;
                    for (allele, slot) in own.iter_mut().enumerate() {
                        *slot += posterior * f64::from(counts[g * allele_count + allele]);
                    }
                }
            }
            let mut sums = vec_zeroed(&mut self.cohort_copies, allele_count);
            for row in 0..self.rows {
                for (allele, sum) in sums.iter_mut().enumerate() {
                    *sum += self.copies[row * allele_count + allele];
                }
            }
            let all: f64 = sums.iter().sum();
            for (allele, frequency) in self.preliminary_frequency.iter_mut().enumerate() {
                *frequency = (seed[allele] + sums[allele]) / (seed_total + all);
            }
            self.cohort_copies = sums;
        }
        self.major = (0..allele_count).fold(0, |best, allele| {
            if self.cohort_copies[allele] > self.cohort_copies[best] {
                allele
            } else {
                best
            }
        });
    }

    /// Spec §3.4: each sample's fixed shares (for its evidence) and its own Dirichlet over the
    /// minor alleles (for its prior), per group for a sample wholly in one, the cohort's otherwise.
    fn choose_shares(&mut self, seed: &[f64], group_count: usize) {
        let allele_count = self.allele_count;
        self.group_copies.clear();
        self.group_copies.resize(group_count * allele_count, 0.0);
        for row in 0..self.rows {
            for g in 0..group_count {
                let share = self.shares[row * group_count + g];
                if share == 0.0 {
                    continue;
                }
                for allele in 0..allele_count {
                    self.group_copies[g * allele_count + allele] +=
                        share * self.copies[row * allele_count + allele];
                }
            }
        }
        self.fixed_shares.clear();
        self.fixed_shares.resize(self.rows * allele_count, 0.0);
        self.own_concentration.clear();
        self.own_concentration.resize(self.rows * allele_count, 0.0);
        for row in 0..self.rows {
            let (base, own_weight) = match (group_count > 1, self.home[row]) {
                (true, Some(g)) => (
                    &self.group_copies[g * allele_count..(g + 1) * allele_count],
                    self.shares[row * group_count + g],
                ),
                _ => (&self.cohort_copies[..allele_count], 1.0),
            };
            let mut fixed_total = 0.0;
            for allele in (0..allele_count).filter(|&a| a != self.major) {
                fixed_total += seed[allele] + base[allele];
            }
            for allele in (0..allele_count).filter(|&a| a != self.major) {
                self.fixed_shares[row * allele_count + allele] =
                    (seed[allele] + base[allele]) / fixed_total;
                let others =
                    (base[allele] - own_weight * self.copies[row * allele_count + allele]).max(0.0);
                self.own_concentration[row * allele_count + allele] = seed[allele] + others;
            }
        }
    }

    /// Spec §3.2: each sample's likelihood of `k` minor copies at its fixed shares, and of only
    /// minor copies identical by descent.
    fn collapse(&mut self, genotypes: &GenotypeTableView<'_>) {
        let allele_count = self.allele_count;
        let genotype_count = self.genotype_count;
        let ploidy = usize::from(genotypes.ploidy().get());
        let width = ploidy + 1;
        let counts = genotypes.genotype_allele_counts();
        self.collapsed.clear();
        self.collapsed.resize(self.rows * width, 0.0);
        self.collapsed_by_descent.clear();
        for row in 0..self.rows {
            let likelihood = &self.likelihood[row * genotype_count..(row + 1) * genotype_count];
            let shares = &self.fixed_shares[row * allele_count..(row + 1) * allele_count];
            let out = &mut self.collapsed[row * width..(row + 1) * width];
            for g in 0..genotype_count {
                let genotype_counts = &counts[g * allele_count..(g + 1) * allele_count];
                let minor_copies = ploidy - genotype_counts[self.major] as usize;
                let mut weight = self.multinomial[g] / binomial(ploidy, minor_copies);
                for (allele, &count) in genotype_counts.iter().enumerate() {
                    if allele != self.major {
                        for _ in 0..count {
                            weight *= shares[allele];
                        }
                    }
                }
                out[minor_copies] += weight * likelihood[g];
            }
            let by_descent: f64 = (0..allele_count)
                .filter(|&a| a != self.major)
                .map(|a| shares[a] * likelihood[self.homozygote_of[a]])
                .sum();
            self.collapsed_by_descent.push(by_descent);
        }
    }

    /// Spec §3.5: each sample's prior over every genotype from its random-mating prior over
    /// minor copies and its own shares, then its posterior and expected copies.
    fn fill_posteriors(&mut self, genotypes: &GenotypeTableView<'_>, grouped: bool) {
        let allele_count = self.allele_count;
        let genotype_count = self.genotype_count;
        let ploidy = usize::from(genotypes.ploidy().get());
        let counts = genotypes.genotype_allele_counts();
        self.posterior.clear();
        self.posterior.resize(self.rows * genotype_count, 0.0);
        self.expected_copies.clear();
        self.expected_copies.resize(self.rows * allele_count, 0.0);
        let mut random_mating = [0.0_f64; 64];
        assert!(
            ploidy < random_mating.len(),
            "ploidy {ploidy} is above what this module handles"
        );
        for row in 0..self.rows {
            if grouped {
                random_mating[..3].copy_from_slice(&self.grouped.random_mating_prior(row));
            } else {
                random_mating[..=ploidy].copy_from_slice(self.one_group.random_mating_prior(row));
            }
            let minor_mean: f64 = (0..=ploidy)
                .map(|k| k as f64 / ploidy as f64 * random_mating[k])
                .sum();
            let concentration =
                &self.own_concentration[row * allele_count..(row + 1) * allele_count];
            let concentration_total: f64 = concentration.iter().sum();
            let f = self.inbreeding[row];
            let likelihood = &self.likelihood[row * genotype_count..(row + 1) * genotype_count];
            let mut total = 0.0;
            for g in 0..genotype_count {
                let genotype_counts = &counts[g * allele_count..(g + 1) * allele_count];
                let minor_copies = ploidy - genotype_counts[self.major] as usize;
                let mut outbred = self.multinomial[g] / binomial(ploidy, minor_copies)
                    * random_mating[minor_copies];
                if minor_copies > 0 {
                    let mut log_moment = lgamma(concentration_total)
                        - lgamma(concentration_total + minor_copies as f64);
                    for (allele, &count) in genotype_counts.iter().enumerate() {
                        if allele != self.major && count > 0 {
                            log_moment += lgamma(concentration[allele] + f64::from(count))
                                - lgamma(concentration[allele]);
                        }
                    }
                    outbred *= float::exp(log_moment);
                }
                let mut prior = (1.0 - f) * outbred;
                if f != 0.0 {
                    if g == self.homozygote_of[self.major] {
                        prior += f * (1.0 - minor_mean);
                    } else if let Some(allele) =
                        (0..allele_count).find(|&a| a != self.major && self.homozygote_of[a] == g)
                    {
                        prior += f * minor_mean * concentration[allele] / concentration_total;
                    }
                }
                let value = likelihood[g] * prior.max(0.0);
                self.posterior[row * genotype_count + g] = value;
                total += value;
            }
            assert!(
                total > 0.0 && total.is_finite(),
                "sample row {row}'s posterior has no mass: {total}"
            );
            let posterior = &mut self.posterior[row * genotype_count..(row + 1) * genotype_count];
            for value in posterior.iter_mut() {
                *value /= total;
            }
            if !self.uninformative[row] {
                let copies =
                    &mut self.expected_copies[row * allele_count..(row + 1) * allele_count];
                for (g, &p) in posterior.iter().enumerate() {
                    for (allele, slot) in copies.iter_mut().enumerate() {
                        *slot += p * f64::from(counts[g * allele_count + allele]);
                    }
                }
            }
        }
    }
}

/// `C(n, k)`, exactly for the small `n` of a ploidy.
fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut value = 1.0;
    for step in 0..k {
        value = value * (n - step) as f64 / (step + 1) as f64;
    }
    value
}

/// `buffer` emptied and resized to `len` zeros, handed out by value so it can be filled while
/// `self` is borrowed elsewhere, and put back by the caller.
fn vec_zeroed(buffer: &mut Vec<f64>, len: usize) -> Vec<f64> {
    let mut out = std::mem::take(buffer);
    out.clear();
    out.resize(len, 0.0);
    out
}

#[cfg(test)]
mod tests;
