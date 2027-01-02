//! **Every sample's genotype probabilities at an ordinary site with three or more alleles: the
//! major allele against the rest** (`doc/devel/ng/spec/calling_multiallelic_posterior.md`).
//!
//! The allele with the most expected copies is the *major* allele; every other candidate is a
//! *minor* one. Two kinds of number describe the site's frequencies: `u`, the minor alleles' total
//! frequency, and each minor allele's share of it, `s_b`. Under the seed's Dirichlet they are
//! independent, and the method integrates over them in turn, each integral a two-allele one:
//!
//! 1. **A preliminary pass** over every sample (a plug-in posterior, five times) gives each
//!    sample's expected copies of each allele: which allele is the major one, and starting shares
//!    (per genetic group for a sample wholly in one, the cohort's otherwise).
//! 2. **The integral over `u`**: each sample's evidence collapsed to "how many minor copies" at
//!    its shares, with its own likelihood of carrying only minor copies identical by descent. It
//!    returns each sample's leave-one-out random-mating prior over minor copies,
//!    `R_i(k) = E_{−i}[C(m, k) u^k (1 − u)^(m − k)]`, and its mean `ū_i`.
//! 3. **The share integral**: each sample's evidence about a minor allele's share `v`, with `u`
//!    held at its `ū`, is a polynomial in `v`, handed over as a two-allele row with identity by
//!    descent folded in. In a split cohort a share drifts between groups at
//!    `F_ST' = F_ST / (F_ST + (1 − F_ST) u0)`. It returns each sample's leave-one-out moments of
//!    its shares.
//! 4. Steps 2 and 3 again, the integral over `u` reading every sample at its shares from step 3.
//!
//! Sample `i`'s prior over every genotype is then
//!
//! ```text
//! prior_i(g) = (1 − F_i) · [C(m; counts of g) / C(m, k)] · R_i(k) · E_{−i}[Π_b s_b^{c_b}]
//!            + F_i · [g homozygous] · (1 − ū_i  for the major allele,  ū_i · E_{−i}[s_b]  for b)
//! ```
//!
//! with `k` the genotype's minor copies and `c_b` its copies of minor allele `b`.
//!
//! **At one sample this is the loop's Dirichlet-multinomial prior**, and at two alleles with the
//! reference the major allele it is the two-allele exact posterior.

// A sample's share in a group at or above which it is wholly in that group: the grouped
// two-allele computation's threshold, so both split the cohort the same way.
use super::groups::{GroupedCopiesRow, GroupedExactPosteriorScratch, WHOLLY_IN_ONE_GROUP};
use super::{CopiesRow, ExactPosteriorScratch};
use crate::calling::genotype_table::GenotypeTableView;
use crate::calling::quality::reads_said_nothing;
use crate::float;
use crate::genetic_groups::membership::GROUP_FST_RANGE;
use crate::types::{InbreedingF, LogProb};

/// Passes of the preliminary plug-in posterior. Its copies only pick the major allele and set
/// the starting shares, and need not converge (spec §3.1).
const PRELIMINARY_PASSES: usize = 5;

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
    /// `rows × K`: the shares each sample's evidence is read at, zero at the major allele: the
    /// starting shares, then the first share integral's means.
    fixed_shares: Vec<f64>,
    /// `rows × (ploidy + 1)` and one a row: the collapsed rows of the integral over `u`.
    collapsed: Vec<f64>,
    collapsed_by_descent: Vec<f64>,
    /// `rows × (ploidy + 1)`: each sample's leave-one-out random-mating prior over minor copies,
    /// `R_i(k)`, from the last integral over `u`.
    minor_prior: Vec<f64>,
    /// One entry a row: `ū_i`, its leave-one-out mean of `u`.
    minor_mean: Vec<f64>,
    /// `rows × (degree + 1)` and one a row: the share integral's rows (spec §3.4).
    share_rows: Vec<f64>,
    share_by_descent: Vec<f64>,
    /// `K` entries: the other minor alleles' proportions of `1 − v`, for one row.
    rest_proportion: Vec<f64>,
    /// One entry a group: the share's own F_ST.
    share_fst: Vec<f64>,
    /// `rows × K`: each sample's leave-one-out `E[s_b]` and `E[s_b²]`, zero at the major allele.
    share_mean: Vec<f64>,
    share_second: Vec<f64>,
    /// `rows × (degree + 1)`, three alleles only: the share integral's leave-one-out prior over
    /// the first minor allele's copies, `E_{−i}[C(M, j) v^j (1 − v)^(M − j)]`, every moment of
    /// the share the prior needs.
    share_prior: Vec<f64>,
    /// Working row of one genotype's posterior terms.
    work: Vec<f64>,
    /// `rows × genotypes`, in the genotype table's order: the answer.
    posterior: Vec<f64>,
    /// `rows × K`: each sample's expected copies of every allele.
    expected_copies: Vec<f64>,
    /// The two-allele computations the integrals over `u` run in.
    one_group: ExactPosteriorScratch,
    grouped: GroupedExactPosteriorScratch,
    /// And those the share integrals run in, kept apart so each keeps its seed's end rules.
    share_one_group: ExactPosteriorScratch,
    share_grouped: GroupedExactPosteriorScratch,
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
    /// disagree with the table or the groups, a split cohort that is not diploid, a split cohort
    /// without one F_ST a group, or four alleles or more at a ploidy above two (spec §3.4 fills
    /// the shares' moments up to the second).
    pub(crate) fn compute<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = MultiAlleleRow<'a>>,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        drift_fst: &[f64],
    ) {
        self.compute_with_passes(rows, genotypes, seed, drift_fst, PRELIMINARY_PASSES);
    }

    /// [`Self::compute`] with `passes` rounds of the preliminary pass.
    fn compute_with_passes<'a>(
        &mut self,
        rows: impl ExactSizeIterator<Item = MultiAlleleRow<'a>>,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        drift_fst: &[f64],
        passes: usize,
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
        let ploidy = usize::from(genotypes.ploidy().get());
        assert!(
            allele_count <= 3 || ploidy <= 2,
            "four alleles or more are written for ploidy two at most, got ploidy {ploidy}"
        );
        let group_count = self.load(rows, genotypes);
        if group_count > 1 {
            assert_eq!(
                ploidy, 2,
                "the grouped computation is written for diploid loci"
            );
            assert_eq!(drift_fst.len(), group_count, "one F_ST a group");
        }
        self.preliminary_copies(genotypes, seed, passes);
        self.starting_shares(seed, group_count);
        self.integrate_minor_total(genotypes, seed, drift_fst, group_count);
        if allele_count > 2 {
            self.integrate_shares(genotypes, seed, drift_fst, group_count);
            self.fixed_shares.copy_from_slice(&self.share_mean);
            self.integrate_minor_total(genotypes, seed, drift_fst, group_count);
            self.integrate_shares(genotypes, seed, drift_fst, group_count);
        } else {
            let minor = 1 - self.major;
            self.share_mean.clear();
            self.share_mean.resize(self.rows * 2, 0.0);
            self.share_second.clear();
            self.share_second.resize(self.rows * 2, 0.0);
            for row in 0..self.rows {
                self.share_mean[row * 2 + minor] = 1.0;
                self.share_second[row * 2 + minor] = 1.0;
            }
        }
        self.fill_posteriors(genotypes);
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
    fn preliminary_copies(
        &mut self,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        passes: usize,
    ) {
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
        for _ in 0..passes {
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

    /// Spec §3.1: each sample's starting shares, per group for a sample wholly in one, the
    /// cohort's otherwise.
    fn starting_shares(&mut self, seed: &[f64], group_count: usize) {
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
        for row in 0..self.rows {
            let base = match (group_count > 1, self.home[row]) {
                (true, Some(g)) => &self.group_copies[g * allele_count..(g + 1) * allele_count],
                _ => &self.cohort_copies[..allele_count],
            };
            let mut total = 0.0;
            for allele in (0..allele_count).filter(|&a| a != self.major) {
                total += seed[allele] + base[allele];
            }
            for allele in (0..allele_count).filter(|&a| a != self.major) {
                self.fixed_shares[row * allele_count + allele] =
                    (seed[allele] + base[allele]) / total;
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

    /// Spec §3.3: the integral over `u` on the rows collapsed at the fixed shares; keeps each
    /// sample's `R_i(k)` and `ū_i`.
    fn integrate_minor_total(
        &mut self,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        drift_fst: &[f64],
        group_count: usize,
    ) {
        self.collapse(genotypes);
        let ploidy = usize::from(genotypes.ploidy().get());
        let width = ploidy + 1;
        let minor_total: f64 = (0..self.allele_count)
            .filter(|&a| a != self.major)
            .map(|a| seed[a])
            .sum();
        let two_allele_seed = [seed[self.major], minor_total];
        let collapsed = &self.collapsed;
        let by_descent = &self.collapsed_by_descent;
        let inbreeding = &self.inbreeding;
        let uninformative = &self.uninformative;
        if group_count > 1 {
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
        self.minor_prior.clear();
        self.minor_mean.clear();
        for row in 0..self.rows {
            if group_count > 1 {
                self.minor_prior
                    .extend_from_slice(&self.grouped.random_mating_prior(row));
            } else {
                self.minor_prior
                    .extend_from_slice(self.one_group.random_mating_prior(row));
            }
            let prior = &self.minor_prior[row * width..(row + 1) * width];
            let mean: f64 = prior
                .iter()
                .enumerate()
                .map(|(k, r)| k as f64 / ploidy as f64 * r)
                .sum();
            self.minor_mean.push(mean);
        }
    }

    /// Spec §3.4: the share integrals at each sample's `ū`; keeps each sample's leave-one-out
    /// `E[s_b]` and `E[s_b²]` of every minor allele, and at three alleles its prior over the
    /// first minor allele's share.
    fn integrate_shares(
        &mut self,
        genotypes: &GenotypeTableView<'_>,
        seed: &[f64],
        drift_fst: &[f64],
        group_count: usize,
    ) {
        let allele_count = self.allele_count;
        let ploidy = usize::from(genotypes.ploidy().get());
        // The degree the share rows are written in: the ploidy, but at least two, so that the
        // integral's moments reach `E[v²]`.
        let degree = ploidy.max(2);
        let width = degree + 1;
        let minors: Vec<usize> = (0..allele_count).filter(|&a| a != self.major).collect();
        if group_count > 1 {
            let u0 = self.minor_mean.iter().sum::<f64>() / self.rows as f64;
            self.share_fst.clear();
            // Held inside the range every group's F_ST is held in: with few minor copies the
            // share's own runs to one, and at 0.99 the groups already say almost nothing about
            // each other's shares (spec §3.4).
            self.share_fst.extend(
                drift_fst.iter().map(|&f| {
                    (f / (f + (1.0 - f) * u0)).clamp(GROUP_FST_RANGE.0, GROUP_FST_RANGE.1)
                }),
            );
        }
        self.share_mean.clear();
        self.share_mean.resize(self.rows * allele_count, 0.0);
        self.share_second.clear();
        self.share_second.resize(self.rows * allele_count, 0.0);
        // At three alleles the second minor allele's share is one less the first's: one
        // integral gives both.
        let integrated = if allele_count == 3 {
            &minors[..1]
        } else {
            &minors[..]
        };
        for &allele in integrated {
            self.fill_share_rows(genotypes, allele, degree);
            let rest: f64 = minors
                .iter()
                .filter(|&&c| c != allele)
                .map(|&c| seed[c])
                .sum();
            let two_allele_seed = [rest, seed[allele]];
            let rows = &self.share_rows;
            let by_descent = &self.share_by_descent;
            let uninformative = &self.uninformative;
            if group_count > 1 {
                let shares = &self.shares;
                self.share_grouped.compute_from_copies(
                    (0..self.rows).map(|row| GroupedCopiesRow {
                        likelihood_by_copies: [
                            rows[row * width],
                            rows[row * width + 1],
                            rows[row * width + 2],
                        ],
                        all_alternative_by_descent: by_descent[row],
                        inbreeding: 0.0,
                        uninformative: uninformative[row],
                        shares: &shares[row * group_count..(row + 1) * group_count],
                    }),
                    two_allele_seed,
                    &self.share_fst,
                );
            } else {
                self.share_one_group.compute_from_copies(
                    (0..self.rows).map(|row| CopiesRow {
                        likelihood_by_copies: &rows[row * width..(row + 1) * width],
                        all_alternative_by_descent: by_descent[row],
                        inbreeding: 0.0,
                        uninformative: uninformative[row],
                    }),
                    degree,
                    two_allele_seed,
                );
            }
            if allele_count == 3 {
                self.share_prior.clear();
            }
            let pairs = (degree * (degree - 1)) as f64;
            for row in 0..self.rows {
                let grouped_prior;
                let prior: &[f64] = if group_count > 1 {
                    grouped_prior = self.share_grouped.random_mating_prior(row);
                    &grouped_prior
                } else {
                    self.share_one_group.random_mating_prior(row)
                };
                let mut mean = 0.0;
                let mut second = 0.0;
                // The same two moments of `1 − v`, summed from the prior's other end: at three
                // alleles they are the other minor allele's, and `1 − mean` would be the
                // rounding of `mean` wherever that allele's share is below 1e-16.
                let mut rest_mean = 0.0;
                let mut rest_second = 0.0;
                for (j, r) in prior.iter().enumerate() {
                    let rest = degree - j;
                    mean += j as f64 / degree as f64 * r;
                    second += (j * j.saturating_sub(1)) as f64 / pairs * r;
                    rest_mean += rest as f64 / degree as f64 * r;
                    rest_second += (rest * rest.saturating_sub(1)) as f64 / pairs * r;
                }
                self.share_mean[row * allele_count + allele] = mean;
                self.share_second[row * allele_count + allele] = second;
                if allele_count == 3 {
                    self.share_prior.extend_from_slice(prior);
                    let other = minors[1];
                    self.share_mean[row * allele_count + other] = rest_mean;
                    self.share_second[row * allele_count + other] = rest_second;
                }
            }
        }
        if allele_count > 3 {
            for row in 0..self.rows {
                let mean = &mut self.share_mean[row * allele_count..(row + 1) * allele_count];
                let second = &mut self.share_second[row * allele_count..(row + 1) * allele_count];
                normalise_share_moments(mean, second);
            }
        }
    }

    /// Spec §3.4: each sample's evidence about minor allele `allele`'s share `v`, `u` held at its
    /// `ū` and the other minor alleles splitting `1 − v` in proportion to its fixed shares, as
    /// the Bernstein coefficients of degree `degree` of a polynomial in `v`, identity by descent
    /// folded in.
    fn fill_share_rows(&mut self, genotypes: &GenotypeTableView<'_>, allele: usize, degree: usize) {
        let allele_count = self.allele_count;
        let genotype_count = self.genotype_count;
        let ploidy = usize::from(genotypes.ploidy().get());
        let counts = genotypes.genotype_allele_counts();
        let width = degree + 1;
        let mut rows = std::mem::take(&mut self.share_rows);
        rows.clear();
        rows.resize(self.rows * width, 0.0);
        self.share_by_descent.clear();
        let rest_count = allele_count - 2;
        for row in 0..self.rows {
            let u = self.minor_mean[row];
            let f = self.inbreeding[row];
            let likelihood = &self.likelihood[row * genotype_count..(row + 1) * genotype_count];
            let shares = &self.fixed_shares[row * allele_count..(row + 1) * allele_count];
            let rest_total: f64 = (0..allele_count)
                .filter(|&c| c != self.major && c != allele)
                .map(|c| shares[c])
                .sum();
            self.rest_proportion.clear();
            self.rest_proportion.extend((0..allele_count).map(|c| {
                if c == self.major || c == allele {
                    0.0
                } else if rest_total > 0.0 {
                    shares[c] / rest_total
                } else {
                    1.0 / rest_count as f64
                }
            }));
            let out = &mut rows[row * width..(row + 1) * width];
            for g in 0..genotype_count {
                let genotype_counts = &counts[g * allele_count..(g + 1) * allele_count];
                let major_copies = genotype_counts[self.major] as usize;
                let minor_copies = ploidy - major_copies;
                let own = genotype_counts[allele] as usize;
                let mut weight = (1.0 - f)
                    * self.multinomial[g]
                    * likelihood[g]
                    * float::powi(1.0 - u, major_copies as i32)
                    * float::powi(u, minor_copies as i32);
                for (c, &count) in genotype_counts.iter().enumerate() {
                    if c != self.major && c != allele && count > 0 {
                        weight *= float::powi(self.rest_proportion[c], count as i32);
                    }
                }
                if weight == 0.0 {
                    continue;
                }
                // `v^own (1 − v)^(k − own)`, raised to degree `degree`.
                let spare = degree - minor_copies;
                for t in 0..=spare {
                    out[own + t] += weight * binomial(spare, t) / binomial(degree, own + t);
                }
            }
            if f != 0.0 {
                let major_term = f * (1.0 - u) * likelihood[self.homozygote_of[self.major]];
                let own_term = f * u * likelihood[self.homozygote_of[allele]];
                let rest_term: f64 = (0..allele_count)
                    .filter(|&c| c != self.major && c != allele)
                    .map(|c| f * u * self.rest_proportion[c] * likelihood[self.homozygote_of[c]])
                    .sum();
                for (j, slot) in out.iter_mut().enumerate() {
                    let at = j as f64 / degree as f64;
                    *slot += major_term + own_term * at + rest_term * (1.0 - at);
                }
            }
            self.share_by_descent.push(out[degree]);
        }
        self.share_rows = rows;
    }

    /// `E_{−i}[Π_b s_b^{c_b}]` for a genotype with `minor_copies` minor copies (spec §3.5).
    fn share_moment(&self, row: usize, genotype_counts: &[u32], minor_copies: usize) -> f64 {
        let allele_count = self.allele_count;
        if minor_copies == 0 || allele_count == 2 {
            return 1.0;
        }
        let mean = &self.share_mean[row * allele_count..(row + 1) * allele_count];
        let second = &self.share_second[row * allele_count..(row + 1) * allele_count];
        if allele_count == 3 {
            // `E[v^a (1 − v)^b]` from the prior over the first minor allele's copies at degree
            // `M`: `Σ_t C(M − k, t) R(a + t) / C(M, a + t)`.
            let first = (0..3).find(|&a| a != self.major).expect("a minor allele");
            let width = self.share_prior.len() / self.rows;
            let degree = width - 1;
            let prior = &self.share_prior[row * width..(row + 1) * width];
            let own = genotype_counts[first] as usize;
            let spare = degree - minor_copies;
            return (0..=spare)
                .map(|t| binomial(spare, t) * prior[own + t] / binomial(degree, own + t))
                .sum();
        }
        // Four or more alleles, at most two minor copies.
        let mut carried = (0..allele_count)
            .filter(|&a| a != self.major && genotype_counts[a] > 0)
            .map(|a| (a, genotype_counts[a]));
        let (b, count_b) = carried.next().expect("a minor copy");
        match (count_b, carried.next()) {
            (1, None) => mean[b],
            (2, None) => second[b],
            (1, Some((c, 1))) => {
                let part = |x: usize, y: usize| {
                    let rest = 1.0 - mean[x];
                    if rest > 0.0 {
                        (mean[x] - second[x]) * mean[y] / rest
                    } else {
                        0.0
                    }
                };
                0.5 * (part(b, c) + part(c, b))
            }
            _ => unreachable!("four alleles or more are called at ploidy two at most"),
        }
    }

    /// Spec §3.5: each sample's prior over every genotype from its random-mating prior over
    /// minor copies and its shares' moments, then its posterior and expected copies.
    fn fill_posteriors(&mut self, genotypes: &GenotypeTableView<'_>) {
        let allele_count = self.allele_count;
        let genotype_count = self.genotype_count;
        let ploidy = usize::from(genotypes.ploidy().get());
        let width = ploidy + 1;
        let counts = genotypes.genotype_allele_counts();
        self.posterior.clear();
        self.posterior.resize(self.rows * genotype_count, 0.0);
        self.expected_copies.clear();
        self.expected_copies.resize(self.rows * allele_count, 0.0);
        for row in 0..self.rows {
            let minor_mean = self.minor_mean[row];
            let f = self.inbreeding[row];
            let mut total = 0.0;
            for g in 0..genotype_count {
                let genotype_counts = &counts[g * allele_count..(g + 1) * allele_count];
                let minor_copies = ploidy - genotype_counts[self.major] as usize;
                let outbred = self.multinomial[g] / binomial(ploidy, minor_copies)
                    * self.minor_prior[row * width + minor_copies]
                    * self.share_moment(row, genotype_counts, minor_copies);
                let mut prior = (1.0 - f) * outbred;
                if f != 0.0 {
                    if g == self.homozygote_of[self.major] {
                        prior += f * (1.0 - minor_mean);
                    } else if let Some(allele) =
                        (0..allele_count).find(|&a| a != self.major && self.homozygote_of[a] == g)
                    {
                        prior += f * minor_mean * self.share_mean[row * allele_count + allele];
                    }
                }
                // `max` would turn a NaN prior into 0 without a word.
                debug_assert!(
                    !prior.is_nan(),
                    "sample row {row}'s prior for genotype {g} is NaN"
                );
                let value = self.likelihood[row * genotype_count + g] * prior.max(0.0);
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

/// **The minor alleles' share moments made those of shares that sum to one**, at four or more
/// alleles, where each share was integrated on its own: the means divided by their total `T`, the
/// second moments by `T²`. A share lies in [0, 1], so its second moment lies in [E[s]², E[s]];
/// divided by `T²` against the mean's `T`, it can leave that range when the means sum below 1, and
/// a pair of minor alleles then got a negative cross moment and its genotype a prior of 0
/// (review 2026-12-20). It is held in the range; within it nothing moves.
fn normalise_share_moments(mean: &mut [f64], second: &mut [f64]) {
    let total: f64 = mean.iter().sum();
    for (m, s) in mean.iter_mut().zip(second.iter_mut()) {
        *m /= total;
        *s /= total * total;
        *s = s.clamp(*m * *m, *m);
    }
}

#[cfg(test)]
mod tests;
