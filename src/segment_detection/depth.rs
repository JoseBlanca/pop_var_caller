//! **How well a window's depth agrees with one copy, and with each duplicated copy number.**

use crate::float::{exp, ln};
use crate::paralog::coverage_model::read_sampling_variance;
use crate::paralog::{
    CoverageFitConfig, CoverageModelError, DEFAULT_MAX_RELATIVE_COPY_NUMBER,
    SingleCopyCoverageModel,
};
use crate::window_coverage::SampleHistogram;

use super::WINDOW_BP;
use super::read_split::{COPIES_WHEN_DUPLICATED, COPY_NUMBERS, PATCH_READ_SHARES, PATCH_SHARES};

/// **The share of windows whose depth says nothing of the copy number**: collapsed repeats,
/// deletions, unmappable sequence. 1 in 100. It bounds what one window's depth can say.
const UNINFORMATIVE_SHARE: f64 = 0.01;
/// The spread of those windows' depths, in copies: flat from none to twice the largest number
/// modelled.
const UNINFORMATIVE_RANGE: f64 = 2.0 * DEFAULT_MAX_RELATIVE_COPY_NUMBER;

/// **What one copy's depth looks like in one sample**: its level by GC content, and how it scatters
/// from window to window, split in two. The reads that happen to fall in a window scatter it like
/// a count, whose variance grows with the copies; the sample's local bias multiplies the depth, so
/// its variance grows with their square.
#[derive(Debug, Clone)]
pub(super) struct OneCopyDepth {
    model: SingleCopyCoverageModel,
    sampling_variance: f64,
    bias_variance: f64,
    /// Bases of reference one read covers.
    pub read_span: f64,
}

/// **How a sample's depth scatters along its one-copy genome**, measured on it in every round.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DepthScatter {
    /// **How many windows of depth count as one**: neighbouring windows share reads and local
    /// bias, so that the mean depth of a stretch is less certain than its windows would say if
    /// each were independent.
    pub windows_per_depth: f64,
    /// The variance of a window's depth over the one [`OneCopyDepth`] was fitted with: less than
    /// one where part of that was bias all samples share and has been taken out.
    pub variance_factor: f64,
}

/// The logarithm of the density of a window's depth at one copy, and at each number of
/// [`COPIES_WHEN_DUPLICATED`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DepthFit {
    pub one_copy: f64,
    pub duplicated: [f64; COPY_NUMBERS],
    /// At each of [`PATCH_READ_SHARES`]: the window has the other copy's reads over some part of it,
    /// any part as likely as another, so its depth lies between one copy's and what that share adds.
    pub patch: [f64; PATCH_SHARES],
}

impl OneCopyDepth {
    /// Fit it to a summary's histogram; an error where the sample has none that can be fitted.
    pub(super) fn fit(histogram: &SampleHistogram) -> Result<Self, CoverageModelError> {
        let SampleHistogram::Fitted(histogram) = histogram else {
            return Err(CoverageModelError::NoTiles);
        };
        let model = SingleCopyCoverageModel::fit(histogram, &CoverageFitConfig::default())?;
        let read_span = histogram.mean_read_span().unwrap_or(150.0);
        let sampling_variance =
            read_sampling_variance(read_span, f64::from(WINDOW_BP), model.single_copy_scale());
        let spread = model.single_copy_depth_sd();
        // The fitted spread is the band's own plus the sampling noise once more, so what is left
        // after taking it out is never negative.
        let bias_variance = (spread * spread - sampling_variance).max(1e-4);
        Ok(Self {
            model,
            sampling_variance,
            bias_variance,
            read_span,
        })
    }

    /// `depth` in copies' worth of reads, at the window's GC content.
    pub(super) fn relative(&self, gc: f64, depth: f64) -> f64 {
        self.model.relative_copy_number(gc, depth)
    }

    /// The variance of a window's relative depth at `level` times one copy's depth.
    fn variance(&self, level: f64, covered: f64) -> f64 {
        level * self.sampling_variance * f64::from(WINDOW_BP) / covered
            + level * level * self.bias_variance
    }

    /// How far a one-copy window's depth is from one copy, in standard deviations.
    pub(super) fn deviation(&self, relative_depth: f64, covered: f64) -> f64 {
        (relative_depth - 1.0) / self.variance(1.0, covered).sqrt()
    }

    /// How well each copy number explains the window's depth. Where several windows together know
    /// as much as one alone, the logarithm of each density is divided by their number.
    /// What the depth can say is bounded afterwards, by the chance that it says nothing.
    pub(super) fn fit_of(
        &self,
        relative_depth: f64,
        covered: f64,
        scatter: &DepthScatter,
    ) -> DepthFit {
        let depth = relative_depth.min(DEFAULT_MAX_RELATIVE_COPY_NUMBER);
        let one_copy_variance = self.variance(1.0, covered) * scatter.variance_factor;
        // Both relative to the density at exactly one copy's depth.
        let says_nothing = UNINFORMATIVE_SHARE / UNINFORMATIVE_RANGE
            * (std::f64::consts::TAU * one_copy_variance).sqrt();
        let at = |level: f64| {
            let variance = self.variance(level, covered) * scatter.variance_factor;
            let density = -0.5 * (depth - level) * (depth - level) / variance
                - 0.5 * ln(variance / one_copy_variance);
            ln(
                (1.0 - UNINFORMATIVE_SHARE) * exp(density / scatter.windows_per_depth)
                    + says_nothing,
            )
        };
        const PARTS: usize = 4;
        let patch = PATCH_READ_SHARES.map(|share| {
            let added = share as f64 / (24 - share) as f64;
            let mean = (0..PARTS)
                .map(|part| exp(at(1.0 + added * (part as f64 + 0.5) / PARTS as f64)))
                .sum::<f64>()
                / PARTS as f64;
            ln(mean)
        });
        DepthFit {
            patch,
            one_copy: at(1.0),
            duplicated: COPIES_WHEN_DUPLICATED.map(|copies| at(f64::from(copies) / 2.0)),
        }
    }

    #[cfg(test)]
    pub(super) fn for_tests(depth: f64, bias_spread: f64) -> Self {
        let mut histogram = crate::window_coverage::CoverageByGcHistogram {
            window_bp: WINDOW_BP,
            gc_bins: 1,
            depth_bin_width: depth / 40.0,
            depth_bins: 400,
            windows_folded: 1_000,
            windows_under_the_floor: 0,
            depth_summed: 150_000,
            depth_rises: 1_000,
            counts: vec![0; 401],
        };
        for (bin, count) in [(39, 300), (40, 400), (41, 300)] {
            histogram.counts[bin] = count;
        }
        let mut fitted =
            Self::fit(&SampleHistogram::Fitted(histogram)).expect("the histogram has one peak");
        fitted.bias_variance = bias_spread * bias_spread;
        fitted
    }
}
