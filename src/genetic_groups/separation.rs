//! **Whether two groups differ enough to be worth separate priors.**
//!
//! The Wigner rule ([`super::axes`]) asks whether structure can be *detected*. With thousands of
//! markers it detects groups too alike to give a better genotype prior than the pooled one: a
//! group's frequency is estimated from its own samples, so splitting trades the pooled frequency's
//! bias for the group frequency's noise (owner, 2026-12-09; `cohort_groups_prior.md` §9.6).
//!
//! **The trade, for a pair of groups `g`, `h`**, with `W` each group's samples (summed shares),
//! `δ` the true difference of their frequencies at a marker and `σ²` the variance of a frequency's
//! estimate:
//!
//! ```text
//! merged:  a sample of g is off by (W_h / W)·δ, plus the merged estimate's noise σ_c²
//! split:   a sample of g is off by its group's noise σ_g² alone
//! gain   = (W_g·W_h / W)·Σδ² − Σ(W_g·σ_g² + W_h·σ_h² − W·σ_c²)
//! ```
//!
//! summed over markers, in squared frequency, weighted by how many samples carry each error.
//! **Σδ² is not the observed Σ(F_g − F_h)²**: noise inflates that by Σ(σ_g² + σ_h²), which is
//! taken off. Both sides are divided by Hudson's denominator `Σ F_g(1−F_h) + F_h(1−F_g)`, so the
//! difference reads as an F_ST and the cost as the F_ST the pair must reach: the **break-even**.
//!
//! **σ² comes from the likelihoods, not from counting samples.** At marker `s`, a sample carries
//! the information `Q_ig² · (2 − v/(π(1−π))) / (π(1−π))` about group `g`'s frequency, where `π` is
//! its own frequency and `v` the variance of its genotype given its reads: two chromosomes' worth
//! with many reads (`v = 0`), nothing with none (`v = 2π(1−π)`, the prior's). The group's `σ²` is
//! one over the sum. So a group of shallow samples has a high break-even, and a large deep one a
//! low break-even.

use rayon::prelude::*;

use super::MarkerLikelihoods;

/// How many markers one task takes. Each marker's information is its own, so the answer does not
/// depend on the number of threads.
const MARKERS_A_TASK: usize = 64;

/// How far apart two fitted groups are, against how far apart they must be to be worth splitting.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroupPair {
    /// The two groups, the lower first.
    pub groups: [usize; 2],
    /// Hudson's F_ST between them, with the part the frequencies' estimation noise adds taken off;
    /// below zero where the groups differ by less than that noise.
    pub fst: f64,
    /// The F_ST above which their separate frequencies give their samples a closer prior than one
    /// merged frequency does.
    pub break_even: f64,
}

impl GroupPair {
    /// How many times its break-even the pair's F_ST is. Where the break-even is zero — no
    /// marker tells the two groups' frequencies apart better than the merged one's — a pair whose
    /// F_ST is at or below zero, groups differing by no more than their noise, counts as 0 and so
    /// is merged; one with a positive F_ST as infinitely far apart, as before.
    #[must_use]
    pub fn over_break_even(&self) -> f64 {
        if self.break_even > 0.0 {
            self.fst / self.break_even
        } else if self.fst > 0.0 {
            f64::INFINITY
        } else {
            0.0
        }
    }
}

/// Every pair of the `groups` groups, from the fitted `shares` (`sample × group`) and
/// `frequencies` (`marker × group`), in order `(0, 1), (0, 2), …, (1, 2), …`.
#[must_use]
pub fn group_pairs(
    table: &MarkerLikelihoods,
    shares: &[f64],
    frequencies: &[f64],
    groups: usize,
) -> Vec<GroupPair> {
    let information = information(table, shares, frequencies, groups);
    let width = groups + groups * (groups - 1) / 2;
    let mut weight = vec![0.0; groups];
    for row in shares.chunks(groups) {
        for (w, q) in weight.iter_mut().zip(row) {
            *w += q;
        }
    }
    let mut pairs = Vec::new();
    for g in 0..groups {
        for h in g + 1..groups {
            let column = groups + pairs.len();
            let (wg, wh) = (weight[g], weight[h]);
            let w = wg + wh;
            let (mut observed, mut noise, mut hudson, mut cost) = (0.0, 0.0, 0.0, 0.0);
            for (f, info) in frequencies.chunks(groups).zip(information.chunks(width)) {
                let (fg, fh) = (f[g], f[h]);
                let variance_g = variance(info[g]);
                let variance_h = variance(info[h]);
                let variance_c = variance(info[column]);
                observed += (fg - fh) * (fg - fh);
                noise += variance_g + variance_h;
                hudson += fg * (1.0 - fh) + fh * (1.0 - fg);
                cost += wg * variance_g + wh * variance_h - w * variance_c;
            }
            let hudson = hudson.max(f64::MIN_POSITIVE);
            pairs.push(GroupPair {
                groups: [g, h],
                fst: (observed - noise) / hudson,
                break_even: cost.max(0.0) / (wg * wh / w) / hudson,
            });
        }
    }
    pairs
}

/// The variance of a frequency estimated with `information`; at most `1/4`, the variance of a
/// frequency nothing is known of. Not capped at `f(1−f)`: a group with no reads whose fitted
/// frequency sits near zero would then look precise.
fn variance(information: f64) -> f64 {
    if information > 4.0 {
        1.0 / information
    } else {
        0.25
    }
}

/// The Fisher information at each marker about each group's frequency, then about each pair's
/// merged frequency in pair order: `marker × (groups + pairs)`.
///
/// **A pair's column is not the sum of its groups'.** A sample with shares in both carries
/// `(Q_g + Q_h)²` of its information to the merged frequency, more than `Q_g² + Q_h²`. Each
/// group's own column also leaves out what admixed samples' other groups share with it, so it is
/// the information as if those were known; close for samples mostly in one group.
fn information(
    table: &MarkerLikelihoods,
    shares: &[f64],
    frequencies: &[f64],
    groups: usize,
) -> Vec<f64> {
    let width = groups + groups * (groups - 1) / 2;
    let mut out = vec![0.0; table.markers() * width];
    out.par_chunks_mut(MARKERS_A_TASK * width)
        .enumerate()
        .for_each(|(task, out)| {
            for (offset, info) in out.chunks_mut(width).enumerate() {
                let marker = task * MARKERS_A_TASK + offset;
                let here = &frequencies[marker * groups..(marker + 1) * groups];
                for (i, likelihood) in table.of_marker(marker).iter().enumerate() {
                    let q = &shares[i * groups..(i + 1) * groups];
                    let pi = q
                        .iter()
                        .zip(here)
                        .map(|(share, f)| share * f)
                        .sum::<f64>()
                        .clamp(1e-6, 1.0 - 1e-6);
                    let weights = [
                        f64::from(likelihood[0]) * (1.0 - pi) * (1.0 - pi),
                        f64::from(likelihood[1]) * 2.0 * pi * (1.0 - pi),
                        f64::from(likelihood[2]) * pi * pi,
                    ];
                    let total = weights[0] + weights[1] + weights[2];
                    if total <= 0.0 {
                        continue;
                    }
                    let mean = (weights[1] + 2.0 * weights[2]) / total;
                    let square = (weights[1] + 4.0 * weights[2]) / total;
                    let spread = pi * (1.0 - pi);
                    let carried = (2.0 - (square - mean * mean) / spread).max(0.0) / spread;
                    for (slot, share) in info.iter_mut().zip(q) {
                        *slot += share * share * carried;
                    }
                    let mut column = groups;
                    for g in 0..groups {
                        for h in g + 1..groups {
                            let both = q[g] + q[h];
                            info[column] += both * both * carried;
                            column += 1;
                        }
                    }
                }
            }
        });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` samples a group, every one read deeply: each genotype known.
    fn known_genotypes(genotypes: &[Vec<u8>]) -> MarkerLikelihoods {
        let samples = genotypes[0].len();
        let mut table = MarkerLikelihoods::new(samples);
        for row in genotypes {
            let triples: Vec<[f32; 3]> = row
                .iter()
                .map(|&g| {
                    let mut t = [0.0_f32; 3];
                    t[usize::from(g)] = 1.0;
                    t
                })
                .collect();
            table.push(0.5, &triples);
        }
        table
    }

    #[test]
    fn a_sample_with_no_reads_carries_no_information_and_a_known_one_two_chromosomes() {
        let mut table = MarkerLikelihoods::new(2);
        table.push(0.3, &[[1.0; 3], [0.0, 1.0, 0.0]]);
        let f = 0.3;
        // Sample 0 alone in group 0, sample 1 alone in group 1.
        let info = information(&table, &[1.0, 0.0, 0.0, 1.0], &[f, f], 2);
        assert!(info[0].abs() < 1e-12, "{info:?}");
        assert!((info[1] - 2.0 / (f * (1.0 - f))).abs() < 1e-9, "{info:?}");
        // Merged, the pair holds the known sample's information.
        assert!((info[2] - info[1]).abs() < 1e-9, "{info:?}");
    }

    #[test]
    fn identical_groups_sit_below_break_even_and_distinct_ones_above() {
        // Two groups of 20 known genotypes at 400 markers. Alike: both drawn at 0.5. Distinct: one
        // all reference, the other all alternative.
        let alike: Vec<Vec<u8>> = (0..400)
            .map(|m| {
                (0..40)
                    .map(|i| (crate::splitmix::splitmix64((m * 40 + i) as u64) % 3) as u8)
                    .collect()
            })
            .collect();
        let shares: Vec<f64> = (0..40)
            .flat_map(|i| if i < 20 { [1.0, 0.0] } else { [0.0, 1.0] })
            .collect();
        let table = known_genotypes(&alike);
        let frequencies: Vec<f64> = (0..400)
            .flat_map(|m| {
                let of = |range: std::ops::Range<usize>| {
                    range.clone().map(|i| f64::from(alike[m][i])).sum::<f64>()
                        / (2.0 * range.len() as f64)
                };
                [of(0..20), of(20..40)]
            })
            .collect();
        let pair = group_pairs(&table, &shares, &frequencies, 2)[0];
        assert!(pair.over_break_even() < 1.0, "{pair:?}");

        let distinct: Vec<Vec<u8>> = (0..400)
            .map(|_| (0..40).map(|i| if i < 20 { 0 } else { 2 }).collect())
            .collect();
        let table = known_genotypes(&distinct);
        let frequencies: Vec<f64> = (0..400).flat_map(|_| [1e-6, 1.0 - 1e-6]).collect();
        let pair = group_pairs(&table, &shares, &frequencies, 2)[0];
        assert!(
            pair.fst > 0.99 && pair.over_break_even() > 100.0,
            "{pair:?}"
        );
    }

    /// **A pair whose groups differ by less than their noise is merged even where its break-even
    /// is zero.** Two samples, one a group, each with one read at alternate markers: every
    /// variance is the 1/4 cap, so the break-even is 0, and their frequencies are equal, so the
    /// F_ST is below zero. Before, the pair counted as infinitely far apart and was never merged.
    #[test]
    fn a_pair_whose_fst_is_below_zero_is_not_kept_apart() {
        // Two samples, one a group, each with one read at alternate markers and none at the other:
        // at every marker one sample carries 3.84 units of information and the other none.
        let markers = 400;
        let mut table = MarkerLikelihoods::new(2);
        let one_alt_read = [0.01_f32 / 0.5, 1.0, 0.99 / 0.5];
        let top = one_alt_read.iter().copied().fold(0.0_f32, f32::max);
        let read = one_alt_read.map(|x| x / top);
        for m in 0..markers {
            let row = if m % 2 == 0 {
                [read, [1.0; 3]]
            } else {
                [[1.0; 3], read]
            };
            table.push(0.5, &row);
        }
        let shares = [1.0, 0.0, 0.0, 1.0];
        // Both groups' frequencies equal at every marker: no difference at all.
        let frequencies: Vec<f64> = (0..markers).flat_map(|_| [0.5, 0.5]).collect();
        let pair = group_pairs(&table, &shares, &frequencies, 2)[0];
        println!("{pair:?}, over break-even {}", pair.over_break_even());
        assert!(pair.fst < 0.0, "the noise is taken off: {pair:?}");
        assert!(
            pair.over_break_even() < 1.0,
            "a pair that differs by less than its noise is merged: {pair:?}, over break-even {}",
            pair.over_break_even()
        );
    }

    /// **What one sample's reads say about a group's frequency, by hand**, at 0.3 in every group.
    /// Reads that leave the reference homozygote and the heterozygote equally likely give them
    /// weights 0.7² and 2·0.3·0.7, so 0.42/0.91 expected copies; the information is
    /// `(2 − variance / 0.21) / 0.21`. Split 0.5, 0.3 and 0.2 among three groups, the sample
    /// carries the square of each share to that group, and the square of the two shares together
    /// to each pair merged.
    #[test]
    fn an_uncertain_sample_among_three_groups_carries_squared_shares() {
        let mut table = MarkerLikelihoods::new(1);
        table.push(0.3, &[[1.0, 1.0, 0.0]]);
        let info = information(&table, &[0.5, 0.3, 0.2], &[0.3; 3], 3);
        let heterozygote: f64 = 0.42 / 0.91;
        let carried = (2.0 - heterozygote * (1.0 - heterozygote) / 0.21) / 0.21;
        for (got, share) in info.iter().zip([0.5, 0.3, 0.2, 0.8, 0.7, 0.5_f64]) {
            let want = share * share * carried;
            assert!((got - want).abs() < 1e-9, "{info:?}: {got} against {want}");
        }
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`): the pair's F_ST
    /// and break-even against the same quantities worked from their definitions.
    mod review_2026_12_25 {
        use super::*;

        /// **F_ST and break-even by hand, for three groups of known genotypes over 70
        /// markers.** A sample whose genotype is known carries two chromosomes, so group `g`
        /// with `n` samples at frequency `f` has information `2n / (f(1 − f))` and its
        /// frequency a variance `f(1 − f) / 2n`; two groups merged have the sum of their
        /// informations. From the definitions, for a pair `(g, h)` summed over markers:
        ///
        /// - observed `Σ (f_g − f_h)²`, noise `Σ (var_g + var_h)`, Hudson's denominator
        ///   `Σ f_g(1 − f_h) + f_h(1 − f_g)`, and `F_ST = (observed − noise) / denominator`;
        /// - the cost of keeping them apart `Σ n_g·var_g + n_h·var_h − (n_g + n_h)·var_merged`,
        ///   and the break-even `cost / (n_g·n_h / (n_g + n_h)) / denominator`.
        ///
        /// The frequencies differ by marker and by group, more than 64 markers so that the
        /// second batch of markers is read at its own frequencies, and three groups so that
        /// each pair reads its own merged information.
        #[test]
        fn fst_and_break_even_are_the_ones_worked_from_the_definitions() {
            let sizes = [10usize, 30, 6];
            let samples: usize = sizes.iter().sum();
            let markers = 70;
            let frequency = |marker: usize, g: usize| {
                [0.2, 0.5, 0.7][g] + 0.003 * marker as f64 * [1.0, -1.0, 0.5][g]
            };
            // Any genotypes: a known genotype carries the same information whichever it is.
            let genotypes: Vec<Vec<u8>> = (0..markers)
                .map(|m| (0..samples).map(|i| ((m + i) % 3) as u8).collect())
                .collect();
            let table = known_genotypes(&genotypes);
            let mut shares = Vec::new();
            for (g, &n) in sizes.iter().enumerate() {
                for _ in 0..n {
                    let mut q = [0.0; 3];
                    q[g] = 1.0;
                    shares.extend(q);
                }
            }
            let frequencies: Vec<f64> = (0..markers)
                .flat_map(|m| (0..3).map(move |g| frequency(m, g)))
                .collect();
            let pairs = group_pairs(&table, &shares, &frequencies, 3);
            assert_eq!(pairs.len(), 3);
            for pair in &pairs {
                let [g, h] = pair.groups;
                let (ng, nh) = (sizes[g] as f64, sizes[h] as f64);
                let (mut observed, mut noise, mut hudson, mut cost) = (0.0, 0.0, 0.0, 0.0);
                for m in 0..markers {
                    let (fg, fh) = (frequency(m, g), frequency(m, h));
                    let information_g = 2.0 * ng / (fg * (1.0 - fg));
                    let information_h = 2.0 * nh / (fh * (1.0 - fh));
                    observed += (fg - fh) * (fg - fh);
                    noise += 1.0 / information_g + 1.0 / information_h;
                    hudson += fg * (1.0 - fh) + fh * (1.0 - fg);
                    cost += ng / information_g + nh / information_h
                        - (ng + nh) / (information_g + information_h);
                }
                let fst = (observed - noise) / hudson;
                let break_even = cost / (ng * nh / (ng + nh)) / hudson;
                assert!((pair.fst - fst).abs() < 1e-9, "{pair:?} against F_ST {fst}");
                assert!(
                    (pair.break_even - break_even).abs() < 1e-9 * break_even,
                    "{pair:?} against break-even {break_even}"
                );
                assert!(break_even > 0.0);
            }
        }

        /// **A sample split between two groups carries the square of its share to each, and
        /// the square of both shares together to the pair merged**; and **a frequency nothing
        /// is known of has variance 1/4**. One marker, group 0 at 0.2 with 10 known samples,
        /// group 1 at 0.5 with 30, and 4 known samples half in each, whose own frequency is
        /// 0.35: each carries `2 / (0.35·0.65)`, a quarter of it to either group and all of it
        /// to the merged pair. Then the same marker with group 0's samples unread.
        #[test]
        fn split_samples_carry_squared_shares_and_an_unread_group_a_variance_of_a_quarter() {
            let mut shares = Vec::new();
            for i in 0..44 {
                shares.extend(match i {
                    0..10 => [1.0, 0.0],
                    10..40 => [0.0, 1.0],
                    _ => [0.5, 0.5],
                });
            }
            let known = known_genotypes(&[(0..44).map(|i| (i % 3) as u8).collect()]);
            let pair = group_pairs(&known, &shares, &[0.2, 0.5], 2)[0];
            let split = 2.0 / (0.35 * 0.65);
            let information_g = 20.0 / 0.16 + 4.0 * 0.25 * split;
            let information_h = 60.0 / 0.25 + 4.0 * 0.25 * split;
            let merged = 20.0 / 0.16 + 60.0 / 0.25 + 4.0 * split;
            let hudson = 0.2 * 0.5 + 0.5 * 0.8;
            let fst = (0.09 - 1.0 / information_g - 1.0 / information_h) / hudson;
            let cost = 12.0 / information_g + 32.0 / information_h - 44.0 / merged;
            let break_even = cost / (12.0 * 32.0 / 44.0) / hudson;
            assert!((pair.fst - fst).abs() < 1e-9, "{pair:?} against {fst}");
            assert!(
                (pair.break_even - break_even).abs() < 1e-12,
                "{pair:?} against {break_even}"
            );

            // Group 0 unread: its ten samples' likelihoods are flat.
            let mut table = MarkerLikelihoods::new(40);
            let row: Vec<[f32; 3]> = (0..40)
                .map(|i| if i < 10 { [1.0; 3] } else { [0.0, 1.0, 0.0] })
                .collect();
            table.push(0.5, &row);
            let pair = group_pairs(&table, &shares[..80], &[0.3, 0.5], 2)[0];
            let hudson = 0.3 * 0.5 + 0.5 * 0.7;
            let fst = (0.04 - 0.25 - 0.25 / 60.0) / hudson;
            let cost = 10.0 * 0.25 + 30.0 * 0.25 / 60.0 - 40.0 * 0.25 / 60.0;
            let break_even = cost / (10.0 * 30.0 / 40.0) / hudson;
            assert!((pair.fst - fst).abs() < 1e-9, "{pair:?} against {fst}");
            assert!(
                (pair.break_even - break_even).abs() < 1e-9,
                "{pair:?} against {break_even}"
            );
        }

        /// **How far over its break-even a pair is, at a break-even of zero**: infinitely far
        /// where its F_ST is positive, not at all where it is zero or below.
        #[test]
        fn a_break_even_of_zero_never_divides() {
            let pair = |fst: f64, break_even: f64| GroupPair {
                groups: [0, 1],
                fst,
                break_even,
            };
            assert_eq!(pair(0.1, 0.0).over_break_even(), f64::INFINITY);
            assert_eq!(pair(0.0, 0.0).over_break_even(), 0.0);
            assert_eq!(pair(-0.1, 0.0).over_break_even(), 0.0);
            assert_eq!(pair(0.1, 0.05).over_break_even(), 2.0);
        }
    }
}
