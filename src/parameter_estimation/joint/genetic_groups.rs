//! **The cohort's genetic groups, from the census** — the adapter between the joint fit and
//! [`crate::genetic_groups`] (`doc/devel/ng/impl_plan/cohort_groups_prior.md` §3, §9).
//!
//! 1. **Candidates**: the contamination fit's markers — positions at least eight samples have reads
//!    at, which the fit judges ordinary and segregating, with a pooled frequency inside
//!    `[0.02, 0.98]` ([`marker_candidates`]).
//! 2. **Common ones only**: pooled frequency inside `[0.05, 0.95]`, the cut the research used.
//! 3. **One per stretch of genome** ([`thinning`](crate::genetic_groups::thinning)), 5,000
//!    stretches by default (owner decision, 2026-12-08).
//! 4. **Each sample's reads there**, its libraries pooled, read into genotype likelihoods with the
//!    mean read-group error — the binomial the contamination fit's dosages use.
//! 5. [`fit_genetic_groups`].
//!
//! **A sample's membership is fitted from data that include its own reads**, the same leak the
//! pooled prior has (`calling_priors.md` §10); with thousands of markers one sample's reads move its
//! own group's frequencies little.

use std::collections::BTreeMap;

use crate::genetic_groups::{
    GroupFit, GroupFitConfig, MarkerLikelihoods, OneGroupReason, fit_genetic_groups,
    thinning::one_marker_per_segment,
};
use crate::types::ReadGroupId;

use super::census::{DepthCap, SampleGenericSections};
use super::contamination::{
    ContaminationConfig, MarkerCandidates, each_samples_reads_at, marker_candidates, positions_in,
    read_share,
};
use crate::parameter_estimation::depth_bins::DepthBinEdges;

/// A marker is common, and kept for the group fit, where its pooled frequency is at least this far
/// from zero and from one.
pub const COMMON_FREQUENCY: f64 = 0.05;

/// The genetic groups of the cohort whose sections are `samples`.
///
/// `error_rate` is per read group, as the joint fit fitted it; the markers are chosen and read with
/// its mean, as the contamination fit's are. `noisy_posterior` and `segregating_posterior` are the
/// fit's, one value a census position. `marker_rule` is the contamination fit's configuration, of
/// which only the two posterior cut-offs are read: the markers are the same positions.
#[allow(
    clippy::too_many_arguments,
    reason = "the cohort, its read ladder, the fit's rates and its two posteriors a position"
)]
pub(super) fn fit_genetic_groups_over(
    samples: &[SampleGenericSections<'_>],
    cap: DepthCap,
    edges: &DepthBinEdges,
    error_rate: &BTreeMap<ReadGroupId, f64>,
    noisy_posterior: &[f32],
    segregating_posterior: &[f32],
    marker_rule: &ContaminationConfig,
    ploidy: u8,
    config: &GroupFitConfig,
) -> GroupFit {
    if ploidy != 2 {
        return GroupFit::one_group(None, OneGroupReason::NotDiploid { ploidy });
    }
    if samples.len() < config.min_samples {
        return GroupFit::one_group(
            None,
            OneGroupReason::TooFewSamples {
                samples: samples.len(),
                needed: config.min_samples,
            },
        );
    }
    let error = if error_rate.is_empty() {
        0.0
    } else {
        error_rate.values().sum::<f64>() / error_rate.len() as f64
    };
    let MarkerCandidates {
        major,
        positions,
        pooled,
        ..
    } = marker_candidates(
        samples,
        edges,
        cap,
        error,
        noisy_posterior,
        segregating_posterior,
        marker_rule,
    );
    let common: Vec<usize> = (0..positions.len())
        .filter(|&m| (COMMON_FREQUENCY..=1.0 - COMMON_FREQUENCY).contains(&pooled[m]))
        .collect();
    // **No candidate, no reads to gather**: below eight samples with reads there are no
    // candidates and no cohort allele at each position to count reads on.
    if common.is_empty() {
        return fit_genetic_groups(&MarkerLikelihoods::new(samples.len()), config);
    }
    let census_index: Vec<u64> = common.iter().map(|&m| positions[m] as u64).collect();
    let census_positions = positions_in(samples) as u64;
    let kept: Vec<usize> = one_marker_per_segment(&census_index, census_positions, config.segments)
        .into_iter()
        .map(|k| common[k])
        .collect();
    let table = likelihoods_at(
        samples, &kept, &positions, &pooled, &major, edges, cap, error,
    );
    crate::parameter_estimation::progress::note(format!(
        "genetic groups: {} of {} candidate markers are common, {} kept at one per stretch of \
         genome",
        common.len(),
        positions.len(),
        table.markers()
    ));
    // **Measurement switch, step 4's cohort-size sweep** (`cohort_groups_prior.md` §7): the Wigner
    // rule's margin from the environment. Removed when step 5 sets the margin.
    let swept;
    let config = match std::env::var("PVC_GROUP_NOISE_MARGIN")
        .ok()
        .and_then(|v| v.parse::<f64>().ok())
    {
        Some(margin) => {
            swept = GroupFitConfig {
                noise_margin: margin,
                ..config.clone()
            };
            &swept
        }
        None => config,
    };
    let fit = fit_genetic_groups(&table, config);
    if fit.axes.as_ref().is_some_and(|axes| !axes.solver_converged) {
        crate::parameter_estimation::progress::note(
            "genetic groups: the cohort's axes of variation stopped short of full precision; the \
             fit goes on with them",
        );
    }
    fit
}

/// **The likelihood table at the kept candidates**: each sample's reads there, its libraries
/// pooled, read into genotype likelihoods. The reads are dropped once the table is built.
#[allow(
    clippy::too_many_arguments,
    reason = "the cohort, which candidates, and how its reads are read"
)]
fn likelihoods_at(
    samples: &[SampleGenericSections<'_>],
    kept: &[usize],
    positions: &[usize],
    pooled: &[f64],
    major: &[u8],
    edges: &DepthBinEdges,
    cap: DepthCap,
    error: f64,
) -> MarkerLikelihoods {
    let at: Vec<usize> = kept.iter().map(|&m| positions[m]).collect();
    let reads = each_samples_reads_at(samples, &at, major, edges, cap);
    let count = samples.len();
    let mut table = MarkerLikelihoods::new(count);
    let mut row = vec![[0.0_f32; 3]; count];
    for (k, &m) in kept.iter().enumerate() {
        for (slot, &[alternative, depth]) in row.iter_mut().zip(&reads[k * count..(k + 1) * count])
        {
            *slot = genotype_likelihoods(alternative, depth, error);
        }
        table.push(pooled[m], &row);
    }
    table
}

/// The likelihood of `alternative` reads on the allele among `depth` under zero, one and two copies
/// of it, scaled so the largest is one; three equal ones where there are no reads.
///
/// Worked in logarithms, so a deep position does not underflow.
fn genotype_likelihoods(alternative: u32, depth: u32, error: f64) -> [f32; 3] {
    if depth == 0 {
        return [1.0; 3];
    }
    let k = f64::from(alternative.min(depth));
    let rest = f64::from(depth) - k;
    let ln = |copies: usize| {
        let p = read_share(copies, error).clamp(1e-12, 1.0 - 1e-12);
        k * crate::float::ln(p) + rest * crate::float::ln(1.0 - p)
    };
    let logs = [ln(0), ln(1), ln(2)];
    let top = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    logs.map(|x| crate::float::exp(x - top) as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn likelihoods_favour_the_genotype_the_reads_show() {
        let [hom_ref, het, hom_alt] = genotype_likelihoods(0, 6, 0.01);
        assert_eq!(hom_ref, 1.0);
        assert!(het < 0.02 && hom_alt < 1e-9);
        let [hom_ref, het, hom_alt] = genotype_likelihoods(3, 6, 0.01);
        assert_eq!(het, 1.0);
        assert!(hom_ref < 1e-4 && hom_alt < 1e-4);
        assert_eq!(genotype_likelihoods(0, 0, 0.01), [1.0; 3]);
        // 2,000 reads do not underflow.
        let deep = genotype_likelihoods(1000, 2000, 0.01);
        assert_eq!(deep[1], 1.0);
    }
}
