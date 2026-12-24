//! **`E[1 − p]` of each deep sample, from the census** (`doc/devel/ng/spec/read_stray.md` §5.2;
//! `doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §4.3).
//!
//! A deep sample's foreign share is its floor divided by `E[1 − p]`: the chance that the other
//! individual whose reads it carries lacks a variant this sample has on both copies. The floor
//! counts reference reads at the sample's alternative homozygotes, and a foreign read shows the
//! reference there only where its owner has a reference copy.
//!
//! `estimate-parameters`' first pass averaged it over every two-allele site of the cohort. Here it is
//! averaged over the census's kept positions, which every sample's census holds:
//!
//! 1. at each position, the cohort's common alternative base, and each sample's reads on it and
//!    its depth, its read groups pooled (the contamination fit's own helpers);
//! 2. the cohort's frequency `p` of that base, from every sample's genotype likelihoods at its
//!    read groups' fitted error rate, by a few rounds of the fixed point
//!    `p = Σ E[copies] / 2N` over the `N` samples with reads there;
//! 3. for each deep sample whose own reads give the alternative homozygote a likelihood share of
//!    0.999 or more, `1 − p` with the sample left out
//!    ([`frequency_without_sample`]), averaged over those positions.
//!
//! **Nothing is held per sample per position**: each pass pools one sample at a time into a
//! pair of scratch arrays, as the contamination fit's marker passes do. What it holds is about 30
//! bytes a position, 60 MB at the two-million-position budget, and only while it runs; it runs
//! only where a cohort of two or more holds a deep sample.

use std::collections::BTreeMap;

use crate::float;
use crate::parameter_estimation::depth_bins::DepthBinEdges;
use crate::parameter_estimation::leave_one_out::frequency_without_sample;
use crate::parameter_estimation::misplacement_table::{
    HOMOZYGOUS_ALTERNATIVE_SHARE, REFERENCE_IN_FOREIGN_UNMEASURED,
};
use crate::types::ReadGroupId;

use super::census::{DepthCap, SampleGenericSections};
use super::contamination::{major_alleles, pool_one_sample, positions_in, read_share};

/// **`E[1 − p]` of one sample** (`read_stray.md` §5.2): the cohort's mean frequency of the
/// reference allele, the sample left out, at the kept positions where the sample's own reads make
/// it homozygous for the alternative.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReferenceInForeign {
    /// The mean; [`REFERENCE_IN_FOREIGN_UNMEASURED`] (1/3) where `positions` is 0 or the cohort
    /// holds one sample.
    pub expected: f64,
    /// The positions it was averaged over.
    pub positions: u64,
}

impl ReferenceInForeign {
    /// Not measured: the stated 1/3, over no position.
    pub const UNMEASURED: Self = Self {
        expected: REFERENCE_IN_FOREIGN_UNMEASURED,
        positions: 0,
    };
}

/// **How many rounds the cohort's frequency is refined for**, from its start at the read share
/// with the error taken out. At a position where every sample has a dozen reads or more each
/// sample's genotype is clear from its reads alone, and the first round already lands on it;
/// the later rounds matter only where shallow samples sit beside deep ones.
const FREQUENCY_ROUNDS: usize = 5;

/// The rounds stop early once no position's frequency moved by more than this.
const FREQUENCY_SETTLED: f64 = 1e-4;

/// **`E[1 − p]` for each sample `wanted` names** (one flag a sample, in the cohort's order; a
/// missing flag is `false`), and [`ReferenceInForeign::UNMEASURED`] for the rest, for a cohort of
/// one, and for a sample with no homozygous-alternative position.
///
/// `error_rate` is each read group's fitted error rate at an ordinary position; a sample's reads
/// are scored at the mean of its read groups' rates, since its read groups are pooled.
pub(super) fn reference_in_foreign_over(
    samples: &[SampleGenericSections<'_>],
    cap: DepthCap,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
    wanted: &[bool],
) -> Vec<ReferenceInForeign> {
    let count = samples.len();
    let mut out = vec![ReferenceInForeign::UNMEASURED; count];
    let wanted = |s: usize| wanted.get(s).copied().unwrap_or(false);
    if count < 2 || !(0..count).any(wanted) {
        return out;
    }
    let positions = positions_in(samples);
    if positions == 0 {
        return out;
    }
    let cohort_error = if error_rate.is_empty() {
        0.0
    } else {
        error_rate.values().sum::<f64>() / error_rate.len() as f64
    };
    let errors: Vec<f64> = samples
        .iter()
        .map(|sections| {
            let own: Vec<f64> = sections
                .iter()
                .filter_map(|(group, _)| error_rate.get(group).copied())
                .collect();
            if own.is_empty() {
                cohort_error
            } else {
                own.iter().sum::<f64>() / own.len() as f64
            }
        })
        .collect();
    let major = major_alleles(samples, positions);
    let mut alternative = vec![0_u32; positions];
    let mut depth = vec![0_u32; positions];

    // **The start: the read share with the error taken out**, and how many samples have reads.
    let mut covered = vec![0_u32; positions];
    let mut frequency = vec![0.0_f64; positions];
    {
        let mut alternative_total = vec![0_u64; positions];
        let mut depth_total = vec![0_u64; positions];
        for sections in samples {
            pool_one_sample(sections, &major, edges, cap, &mut alternative, &mut depth);
            for index in 0..positions {
                if depth[index] > 0 {
                    covered[index] += 1;
                    alternative_total[index] += u64::from(alternative[index]);
                    depth_total[index] += u64::from(depth[index]);
                }
            }
        }
        for index in 0..positions {
            if depth_total[index] > 0 {
                let share = alternative_total[index] as f64 / depth_total[index] as f64;
                frequency[index] =
                    ((share - cohort_error) / (1.0 - 2.0 * cohort_error)).clamp(0.0, 1.0);
            }
        }
    }

    // **The fixed point**: each sample's expected copies under the frequency, summed.
    let mut copies = vec![0.0_f64; positions];
    for _ in 0..FREQUENCY_ROUNDS {
        copies.fill(0.0);
        for (s, sections) in samples.iter().enumerate() {
            pool_one_sample(sections, &major, edges, cap, &mut alternative, &mut depth);
            for index in 0..positions {
                if depth[index] > 0 {
                    let shares = genotype_shares(alternative[index], depth[index], errors[s]);
                    copies[index] += expected_copies(shares, frequency[index]);
                }
            }
        }
        let mut moved = 0.0_f64;
        for index in 0..positions {
            if covered[index] > 0 {
                let next = (copies[index] / (2.0 * f64::from(covered[index]))).clamp(0.0, 1.0);
                moved = moved.max((next - frequency[index]).abs());
                frequency[index] = next;
            }
        }
        if moved < FREQUENCY_SETTLED {
            break;
        }
    }

    // **Each wanted sample's mean at its homozygous-alternative positions.**
    for (s, sections) in samples.iter().enumerate() {
        if !wanted(s) {
            continue;
        }
        pool_one_sample(sections, &major, edges, cap, &mut alternative, &mut depth);
        let (mut sum, mut at) = (0.0_f64, 0_u64);
        for index in 0..positions {
            if alternative[index] == 0 {
                continue;
            }
            let shares = genotype_shares(alternative[index], depth[index], errors[s]);
            if shares[2] >= HOMOZYGOUS_ALTERNATIVE_SHARE {
                sum += 1.0
                    - frequency_without_sample(frequency[index], f64::from(covered[index]), shares);
                at += 1;
            }
        }
        if at > 0 {
            out[s] = ReferenceInForeign {
                expected: sum / at as f64,
                positions: at,
            };
        }
    }
    out
}

/// **One sample's genotype likelihoods at a position, as shares summing to one**: reference
/// homozygote, heterozygote, alternative homozygote, from `alternative` of `depth` reads at base
/// error `error`. Computed in logs, so a deep position does not underflow.
fn genotype_shares(alternative: u32, depth: u32, error: f64) -> [f64; 3] {
    let other = depth.saturating_sub(alternative);
    let ln = |copies: usize| {
        let share = read_share(copies, error).clamp(1e-12, 1.0 - 1e-12);
        f64::from(alternative) * float::ln(share) + f64::from(other) * float::ln(1.0 - share)
    };
    let logs = [ln(0), ln(1), ln(2)];
    let best = logs[0].max(logs[1]).max(logs[2]);
    let raw = logs.map(|value| float::exp(value - best));
    let total: f64 = raw.iter().sum();
    raw.map(|value| value / total)
}

/// The expected copies of the alternative a sample carries, from its genotype `shares` and a
/// Hardy–Weinberg prior at `frequency`; twice the frequency where every weight is zero.
fn expected_copies(shares: [f64; 3], frequency: f64) -> f64 {
    let (p, q) = (frequency, 1.0 - frequency);
    let weights = [
        shares[0] * q * q,
        shares[1] * 2.0 * p * q,
        shares[2] * p * p,
    ];
    let total: f64 = weights.iter().sum();
    if total > 0.0 {
        (weights[1] + 2.0 * weights[2]) / total
    } else {
        2.0 * frequency
    }
}

#[cfg(test)]
mod tests;
