//! **How well a window's depth agrees with one copy, and with each duplicated copy number.**

use crate::float::{exp, ln};
use crate::paralog::coverage_model::read_sampling_variance;
use crate::paralog::{
    CoverageFitConfig, CoverageModelError, DEFAULT_MAX_RELATIVE_COPY_NUMBER,
    SingleCopyCoverageModel,
};
use crate::window_coverage::SampleHistogram;

use super::WINDOW_BP;
use super::chain::{
    COPY_NUMBERS, DEPTHS, DepthByMove, NONE_HERE_DEPTH, ONE_COPY_DEPTH, PATCH_DEPTH,
};
use super::read_split::{COPIES_BY_KIND, PATCH_READ_SHARES, PATCH_SHARES};

/// **The share of windows whose depth says nothing of the copy number**: collapsed repeats,
/// deletions, unmappable sequence. 1 in 100. It bounds what one window's depth can say.
const UNINFORMATIVE_SHARE: f64 = 0.01;
/// The most a patch's depth can be, against one copy's: with half the reads another's.
const DEEPEST_PATCH: f64 = 2.0;
/// How much of a place that the sample has no copy of is without reads: as likely as not.
const EMPTY_WITHOUT_A_COPY: f64 = 0.5;
/// The most depth a place gets from copies elsewhere when the sample has none here, against one
/// copy's: anything up to it is as likely.
const DEEPEST_OTHERS: f64 = 3.0;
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
    /// The correlation of the depths of two neighbouring windows.
    pub neighbours_alike: f64,
    /// The variance of a window's depth over the one [`OneCopyDepth`] was fitted with: less than
    /// one where part of that was bias all samples share and has been taken out.
    pub variance_factor: f64,
}

/// How far a window's depth is from what each number of copies gives, in standard deviations.
pub(super) type FromEachDepth = [f64; DEPTHS];

/// **What a window's depth says.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DepthFit {
    /// By the depth the window before has and the one this one has: how many times likelier this
    /// one's is than where both have one copy.
    pub by_move: DepthByMove,
    /// How likely it is with nothing known of the window before.
    pub alone: [f64; DEPTHS],
    /// For the window after.
    pub from_each: FromEachDepth,
    /// At each of [`PATCH_READ_SHARES`], against their mean, as logarithms: the window has the other
    /// copy's reads, and has lost as many of its own or none.
    pub patch: [f64; PATCH_SHARES],
}

fn mean(values: &[f64]) -> f64 {
    values.iter().sum::<f64>() / values.len() as f64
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

    /// **What a window without depth says**: `chance_empty` is how often the others have none there. The
    /// sample's own reads may also be so few that a window has none by chance.
    pub(super) fn of_an_empty_window(&self, chance_empty: f64) -> (DepthByMove, [f64; DEPTHS]) {
        let by_chance = exp(-1.0 / self.sampling_variance.max(f64::MIN_POSITIVE));
        let with_a_copy = chance_empty.max(by_chance).min(1.0);
        let mut to = [1.0; DEPTHS];
        to[NONE_HERE_DEPTH] = (EMPTY_WITHOUT_A_COPY / with_a_copy).max(1.0);
        ([to; DEPTHS], to)
    }

    /// How far a one-copy window's depth is from one copy, in standard deviations.
    pub(super) fn deviation(&self, relative_depth: f64, covered: f64) -> f64 {
        (relative_depth - 1.0) / self.variance(1.0, covered).sqrt()
    }

    /// How well each copy number explains the window's depth, given `before`, how far the depth of
    /// the window before was from each ([`DepthFit::from_each`]; none where it had no depth).
    ///
    /// **A window's depth is off by about as much as its neighbour's**, and knows little of those
    /// further away: in the tomato, with what all samples share taken out, the correlation is 0.35
    /// at one window's distance and 0.07 at two. So each is judged by how far it is from where the
    /// one before leads to expect it. Along a stretch at one depth each window then adds little, one
    /// over [`DepthScatter::windows_per_depth`] of what it would alone; **a jump from one depth to
    /// another keeps all its weight**, which is what a duplication of a few windows has to show.
    pub(super) fn fit_of(
        &self,
        relative_depth: f64,
        covered: f64,
        scatter: &DepthScatter,
        before: Option<&FromEachDepth>,
    ) -> DepthFit {
        let depth = relative_depth.min(DEFAULT_MAX_RELATIVE_COPY_NUMBER);
        let one_copy_variance = self.variance(1.0, covered) * scatter.variance_factor;
        // Both relative to the density at exactly one copy's depth.
        let says_nothing = UNINFORMATIVE_SHARE / UNINFORMATIVE_RANGE
            * (std::f64::consts::TAU * one_copy_variance).sqrt();
        let alike = scatter.neighbours_alike;
        let left = 1.0 - alike * alike;
        let of = |level: f64| {
            let spread = (self.variance(level, covered) * scatter.variance_factor).sqrt();
            let away = (depth - level) / spread;
            (away, one_copy_variance.sqrt() / spread)
        };
        let likelihood = |(away, scale): (f64, f64), expected: Option<f64>| {
            let density = match expected {
                None => exp(-0.5 * away * away),
                Some(expected) => {
                    exp(-0.5 * (away - expected) * (away - expected) / left) / left.sqrt()
                }
            };
            (1.0 - UNINFORMATIVE_SHARE) * scale * density + says_nothing
        };
        let mut levels = [None; DEPTHS];
        levels[ONE_COPY_DEPTH] = Some(of(1.0));
        for (level, copies) in levels[PATCH_DEPTH + 1..]
            .iter_mut()
            .zip(&COPIES_BY_KIND[..COPY_NUMBERS])
        {
            *level = Some(of(f64::from(*copies) / 2.0));
        }
        // Copies alike enough for one's reads to be placed on the other swap them. A patch may lose as
        // many of its own as it gets, and has then one copy's depth; or lose none, and then its depth is
        // anywhere up to what its share of another copy's reads adds, for they may cover only a part of
        // the window. One is as likely as the other.
        const PARTS: usize = 4;
        let patch_levels = PATCH_READ_SHARES.map(|share| {
            let added = share as f64 / (24 - share) as f64;
            std::array::from_fn::<_, PARTS, _>(|part| {
                of(1.0 + added * (part as f64 + 0.5) / PARTS as f64)
            })
        });
        let patch_at = |expected: Option<f64>| {
            let swapped = likelihood(of(1.0), expected);
            patch_levels.map(|parts| {
                0.5 * (swapped + mean(&parts.map(|level| likelihood(level, expected))))
            })
        };
        let patch = patch_at(None);
        let patches = mean(&patch);
        // Without a copy here, as much as copies elsewhere happen to give: any depth is as likely, so a
        // stretch that keeps to one copy's depth speaks against it. Low depth is no sign of it: a copy
        // too different for most of its reads to be placed looks the same.
        // But it has reads, and such a place is as often empty as not.
        let any_depth = (std::f64::consts::TAU * one_copy_variance).sqrt() / DEEPEST_OTHERS;
        let none_here = |with_a_copy: f64| {
            (1.0 - EMPTY_WITHOUT_A_COPY)
                * if depth < 1.0 {
                    with_a_copy.min(any_depth)
                } else {
                    any_depth
                }
        };
        let mut alone = levels.map(|level| level.map_or(patches, |level| likelihood(level, None)));
        alone[NONE_HERE_DEPTH] = none_here(alone[ONE_COPY_DEPTH]);
        // Slow drift makes a stretch agree with itself further than neighbours tell. What is left of it
        // weighs on the windows of a stretch, and not on a jump.
        let neighbours_count_as = (1.0 + alike) / (1.0 - alike);
        let along = (neighbours_count_as / scatter.windows_per_depth).min(1.0);
        let likelihoods: DepthByMove = std::array::from_fn(|from| {
            let expected = before
                .filter(|_| from != NONE_HERE_DEPTH)
                .map(|before| alike * before[from]);
            let mut to = levels.map(|level| match level {
                Some(level) => likelihood(level, expected),
                None => mean(&patch_at(expected)),
            });
            to[NONE_HERE_DEPTH] = none_here(to[ONE_COPY_DEPTH]);
            to
        });
        let stays = likelihoods[ONE_COPY_DEPTH][ONE_COPY_DEPTH];
        let by_move = std::array::from_fn(|from| {
            std::array::from_fn(|to| {
                let over = likelihoods[from][to] / stays;
                if from == to && from != NONE_HERE_DEPTH {
                    exp(along * ln(over))
                } else {
                    over
                }
            })
        });
        // Three standard deviations at most: a window whose depth says nothing leads nowhere.
        let mut from_each =
            levels.map(|level| level.map_or(0.0, |(away, _)| away.clamp(-3.0, 3.0)));
        // Which of a patch's depths it was is not known: the nearest to what was seen.
        from_each[PATCH_DEPTH] = if depth < 1.0 {
            from_each[ONE_COPY_DEPTH]
        } else {
            of(DEEPEST_PATCH).0.clamp(0.0, 3.0)
        };
        DepthFit {
            by_move,
            alone,
            from_each,
            patch: patch.map(|by_share| ln(by_share / patches)),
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

#[cfg(test)]
mod tests {
    use super::*;

    const SCATTER: DepthScatter = DepthScatter {
        windows_per_depth: 3.0,
        neighbours_alike: 0.35,
        variance_factor: 1.0,
    };
    /// Three copies, in [`DEPTHS`].
    const THREE: usize = PATCH_DEPTH + 1;

    /// **A jump to three copies' depth says more than one more window at it**, and as much as a window
    /// that has nothing before it or more.
    #[test]
    fn a_jump_in_depth_says_more_than_a_window_that_agrees_with_the_one_before() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let at = |relative: f64, before: Option<&FromEachDepth>| {
            depth.fit_of(relative, f64::from(WINDOW_BP), &SCATTER, before)
        };
        let normal = at(1.0, None);
        let first = at(1.5, Some(&normal.from_each));
        let second = at(1.5, Some(&first.from_each));
        let (jump, stay) = (
            first.by_move[ONE_COPY_DEPTH][THREE],
            second.by_move[THREE][THREE],
        );
        assert!(jump > 2.0 * stay && stay > 1.0, "{jump} {stay}");
        assert!(jump >= first.alone[THREE] / first.alone[ONE_COPY_DEPTH]);
    }

    /// **Low depth is no sign of a patch**, whose depth is one copy's or more.
    #[test]
    fn a_window_of_low_depth_is_not_likelier_a_patch() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        for relative in [0.4, 0.6, 0.8, 1.0] {
            let fit = depth.fit_of(relative, f64::from(WINDOW_BP), &SCATTER, None);
            assert!(
                fit.by_move[ONE_COPY_DEPTH][PATCH_DEPTH] <= 1.0,
                "{relative}"
            );
        }
        let deep = depth.fit_of(1.4, f64::from(WINDOW_BP), &SCATTER, None);
        assert!(deep.by_move[ONE_COPY_DEPTH][PATCH_DEPTH] > 1.0);
    }
}
