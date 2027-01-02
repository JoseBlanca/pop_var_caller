//! **Each sample's coefficient along its genome, as piecewise-constant segments**
//! (`doc/devel/ng/spec/local_autozygosity.md` §4.2), which the cohort's segments file hands to
//! calling ([`crate::segment_detection::file`]; `doc/devel/ng/spec/segments_file.md`).
//!
//! A segment runs from its first position to the position before the next segment's first on
//! the same contig, and the last one to the contig's end. A locus before a contig's first segment
//! takes the first segment's value; a contig with no segment takes the sample's genome-wide
//! mixture. The outcome is `segments`, `not_inbred`, `untrustworthy` or `declared` (spec §3.6):
//! only `segments` has segments; every other sample is called at the parameters file's
//! genome-wide value, and calling names the `untrustworthy` ones in its log (owner, 2026-12-14).

use std::collections::BTreeMap;

use super::model::{AutozygosityFit, ChromosomeSites, SampleAutozygosity};

/// The outcome word of a sample whose coefficient the user declared: it takes the parameters
/// file's `[inbreeding]` value and was not evaluated.
pub const DECLARED: &str = "declared";
/// The outcome word of a sample with no inbred region: the parameters file's genome-wide
/// coefficient everywhere, as when the step is not run (owner, 2026-12-13).
pub const NOT_INBRED: &str = "not_inbred";
/// The outcome word of an inbred sample whose segments cannot be trusted: the parameters file's
/// genome-wide coefficient everywhere, the sample named in the log (owner, 2026-12-14).
pub const UNTRUSTWORTHY: &str = "untrustworthy";
/// The outcome word of a sample called with its segments.
pub const SEGMENTS: &str = "segments";

/// **How far a site's coefficient may move from its segment's before it starts a new segment**
/// (spec §4.2): by 0.05 in the coefficient itself, or by 0.25 in the heterozygote's penalty
/// `−ln(1 − F)`. The first bounds the homozygote terms of the prior, which move with `F`; the
/// second bounds the heterozygote term, which moves with `1 − F` and is what changes near
/// `F = 0.99` (0.25 is a factor of 1.28, about 1 Phred).
///
/// Cut on the autozygous probability's log-odds instead (steps of 0.5, a new segment at two
/// steps), the simulation's 10-sample cohort at 3x held 24,507 segments over 12 Mb, most of them
/// where the probability wandered between 0.001 and 0.05 in outbred samples — a change of under
/// 0.05 in the coefficient, which no genotype notices.
pub const LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT: f64 = 0.05;
/// See [`LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT`].
pub const LARGEST_PENALTY_CHANGE_IN_A_SEGMENT: f64 = 0.25;

/// Whether a site whose coefficient is `site` belongs in a new segment rather than the one whose
/// coefficient is `segment`.
#[must_use]
pub fn changes_the_prior(segment: f64, site: f64) -> bool {
    let penalty = |coefficient: f64| -crate::float::ln(1.0 - coefficient);
    (site - segment).abs() >= LARGEST_COEFFICIENT_CHANGE_IN_A_SEGMENT
        || (penalty(site) - penalty(segment)).abs() >= LARGEST_PENALTY_CHANGE_IN_A_SEGMENT
}

/// **One sample's segments.**
#[derive(Debug, Clone, PartialEq)]
pub struct SampleSegments {
    /// The sample's name.
    pub sample: String,
    /// What a contig with no segment takes: the coefficient at the sample's realised autozygous
    /// share.
    pub genome_wide_mixture: f64,
    /// Per contig index: (first position, coefficient), in increasing position.
    pub by_contig: BTreeMap<u32, Vec<(u64, f64)>>,
    /// What the per-sample decision found (spec §3.6): `segments`, `not_inbred`, `untrustworthy`
    /// or `declared`.
    pub outcome: String,
}

impl SampleSegments {
    /// **Cut a fitted sample's per-site probabilities into segments** (spec §4.2): sites whose
    /// quantised level is the same as the previous site's extend the segment; a new level starts a
    /// segment halfway between the two sites.
    #[must_use]
    pub fn from_fit(
        sample: &str,
        chromosomes: &[ChromosomeSites],
        result: &SampleAutozygosity,
    ) -> Self {
        let fit: &AutozygosityFit = &result.fit;
        let mut by_contig = BTreeMap::new();
        for (chromosome, probabilities) in chromosomes
            .iter()
            .zip(&result.leave_one_out_autozygous_probability)
        {
            let mut segments: Vec<(u64, f64)> = Vec::new();
            // The current segment's coefficient, and the last site's position.
            let mut current: Option<(f64, u64)> = None;
            for (&position, &probability) in chromosome.positions.iter().zip(probabilities) {
                let coefficient = fit.coefficient_at(probability);
                match current {
                    Some((segment_coefficient, _))
                        if !changes_the_prior(segment_coefficient, coefficient) =>
                    {
                        current = Some((segment_coefficient, position));
                    }
                    Some((_, previous_position)) => {
                        let start = previous_position + (position - previous_position).div_ceil(2);
                        segments.push((start, coefficient));
                        current = Some((coefficient, position));
                    }
                    None => {
                        segments.push((1, coefficient));
                        current = Some((coefficient, position));
                    }
                }
            }
            if !segments.is_empty() {
                by_contig.insert(chromosome.contig, segments);
            }
        }
        Self {
            sample: sample.to_owned(),
            genome_wide_mixture: fit.coefficient_at(result.realised_autozygous_share),
            by_contig,
            outcome: SEGMENTS.to_owned(),
        }
    }

    /// **A sample with no segments** (spec §3.6): `outcome` is [`NOT_INBRED`], [`UNTRUSTWORTHY`] or
    /// [`DECLARED`].
    #[must_use]
    pub fn without_segments(sample: &str, outcome: &str) -> Self {
        Self {
            sample: sample.to_owned(),
            genome_wide_mixture: 0.0,
            by_contig: BTreeMap::new(),
            outcome: outcome.to_owned(),
        }
    }

    /// Whether the decision found no inbred region in the sample.
    #[must_use]
    pub fn is_not_inbred(&self) -> bool {
        self.outcome == NOT_INBRED
    }

    /// Whether the sample is inbred and its segments could not be trusted.
    #[must_use]
    pub fn is_untrustworthy(&self) -> bool {
        self.outcome == UNTRUSTWORTHY
    }

    /// The coefficient at `position` of contig `contig`.
    #[must_use]
    pub fn coefficient_at(&self, contig: u32, position: u64) -> f64 {
        match self.by_contig.get(&contig) {
            None => self.genome_wide_mixture,
            Some(segments) => {
                let after = segments.partition_point(|&(start, _)| start <= position);
                segments[after.saturating_sub(1)].1
            }
        }
    }

    /// How many segments the sample holds.
    #[must_use]
    pub fn segment_count(&self) -> usize {
        self.by_contig.values().map(Vec::len).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::local_inbreeding::model::GenotypeFrequencySource;

    fn fit() -> AutozygosityFit {
        AutozygosityFit {
            autozygous_segment_bp: 1e6,
            non_autozygous_segment_bp: 1e5,
            cluster_bp: 2e3,
            cluster_gap_bp: 1e6,
            false_heterozygote_rate: 0.001,
            own_genotype_frequencies: [0.3, 0.4, 0.3],
            source: GenotypeFrequencySource::CohortFrequency,
            log_likelihood: 0.0,
            second_best_log_likelihood: 0.0,
            iterations: 1,
        }
    }

    #[test]
    fn a_new_segment_starts_where_the_prior_changes_materially() {
        // Low coefficients: the coefficient's own change decides.
        assert!(!changes_the_prior(0.13, 0.17));
        assert!(changes_the_prior(0.13, 0.19));
        // Near the cap: the heterozygote's penalty decides, 0.98 to 0.99 is a factor of two.
        assert!(changes_the_prior(0.98, 0.99));
        assert!(!changes_the_prior(0.989, 0.99));
    }

    /// **Segments start halfway between sites that change level, and a lookup reads the segment
    /// holding the position**; a contig with no segment takes the genome-wide mixture.
    #[test]
    fn segments_are_cut_between_sites_and_looked_up_by_position() {
        let chromosome = ChromosomeSites {
            contig: 1,
            positions: vec![100, 200, 300, 400],
            frequencies: vec![0.5; 4],
            likelihoods: vec![[1.0; 3]; 4],
        };
        let result = SampleAutozygosity {
            fit: fit(),
            leave_one_out_autozygous_probability: vec![vec![0.999_999, 0.999_999, 0.001, 0.001]],
            start_traces: Vec::new(),
            realised_autozygous_share: 0.5,
            realised_cluster_share: 0.0,
            log_likelihood_over_all_sites: 0.0,
            decided_share: 1.0,
            expected_switches_per_mb: 0.0,
            sites_per_mb: 1_000.0,
        };
        let segments =
            SampleSegments::from_fit("plant", std::slice::from_ref(&chromosome), &result);
        assert_eq!(segments.segment_count(), 2);
        assert_eq!(segments.by_contig[&1][1].0, 250);
        assert!(segments.coefficient_at(1, 249) > 0.98);
        assert!(segments.coefficient_at(1, 250) < 0.11);
        assert!(segments.coefficient_at(1, 10) > 0.98);
        assert!((segments.coefficient_at(0, 10) - 0.495).abs() < 1e-9);
    }

    /// **Each position belongs to the nearer of the two sites a segment changes between, and a
    /// chromosome's first segment begins at its first base.** Sites at 200 and 301 change
    /// level: position 250 is 50 bases from the first and 51 from the second, so the new
    /// segment begins at 251.
    #[test]
    fn a_segment_begins_at_the_first_position_nearer_its_own_site() {
        let chromosome = ChromosomeSites {
            contig: 0,
            positions: vec![100, 200, 301],
            frequencies: vec![0.5; 3],
            likelihoods: vec![[1.0; 3]; 3],
        };
        let result = SampleAutozygosity {
            fit: fit(),
            leave_one_out_autozygous_probability: vec![vec![0.999_999, 0.999_999, 0.001]],
            start_traces: Vec::new(),
            realised_autozygous_share: 0.5,
            realised_cluster_share: 0.0,
            log_likelihood_over_all_sites: 0.0,
            decided_share: 1.0,
            expected_switches_per_mb: 0.0,
            sites_per_mb: 1_000.0,
        };
        let segments = SampleSegments::from_fit("plant", &[chromosome], &result);
        let starts: Vec<u64> = segments.by_contig[&0]
            .iter()
            .map(|&(start, _)| start)
            .collect();
        assert_eq!(starts, [1, 251]);
    }

    /// **A coefficient that drifts starts a segment once it is far enough from its segment's own**, though
    /// no site is far from the one before.
    #[test]
    fn a_slow_drift_starts_a_segment() {
        let probabilities: Vec<f64> = (0..8).map(|at| 0.5 - 0.03 * f64::from(at)).collect();
        let chromosome = ChromosomeSites {
            contig: 0,
            positions: (1..=8).map(|at| at * 100).collect(),
            frequencies: vec![0.5; 8],
            likelihoods: vec![[1.0; 3]; 8],
        };
        let result = SampleAutozygosity {
            fit: fit(),
            leave_one_out_autozygous_probability: vec![probabilities.clone()],
            start_traces: Vec::new(),
            realised_autozygous_share: 0.5,
            realised_cluster_share: 0.0,
            log_likelihood_over_all_sites: 0.0,
            decided_share: 1.0,
            expected_switches_per_mb: 0.0,
            sites_per_mb: 1_000.0,
        };
        let segments =
            SampleSegments::from_fit("plant", std::slice::from_ref(&chromosome), &result);
        for (&position, probability) in chromosome.positions.iter().zip(probabilities) {
            let (here, own) = (
                segments.coefficient_at(0, position),
                fit().coefficient_at(probability),
            );
            assert!((here - own).abs() < 0.05, "{here} for {own} at {position}");
        }
    }
}
