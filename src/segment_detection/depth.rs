//! **How well a window's depth agrees with one copy, and with each duplicated copy number.**

use super::covered_depth::{
    FEWEST_READS, gamma_score, growth, reads_a_base, scatter_of_covered_depth, true_reads_a_base,
};
use std::ops::Range;

use crate::float::{exp, exp_m1, ln, powf};
use crate::paralog::coverage_model::read_sampling_variance;
use crate::paralog::{
    CoverageFitConfig, CoverageModelError, DEFAULT_MAX_RELATIVE_COPY_NUMBER,
    SingleCopyCoverageModel,
};
use crate::window_coverage::{CoverageByGcHistogram, SampleHistogram};

use super::WINDOW_BP;
use super::chain::{
    COPY_NUMBERS, DEPTHS, DepthByMove, NONE_HERE_DEPTH, ONE_COPY_DEPTH, PATCH_DEPTH,
};
use super::read_split::{COPIES_BY_KIND, PATCH_READ_SHARES, PATCH_SHARES};

/// **The share of windows whose depth says nothing of the copy number**: collapsed repeats,
/// deletions, unmappable sequence. 1 in 100. It bounds what one window's depth can say.
const UNINFORMATIVE_SHARE: f64 = 0.01;
/// The spread of those windows' depths, in copies: flat from none to twice the largest number
/// modelled.
const UNINFORMATIVE_RANGE: f64 = 2.0 * DEFAULT_MAX_RELATIVE_COPY_NUMBER;
/// The most a patch's depth can be, against one copy's: with half the reads another's.
const DEEPEST_PATCH: f64 = 2.0;
/// How much of a place that the sample has no copy of is without reads: as likely as not.
const EMPTY_WITHOUT_A_COPY: f64 = 0.5;
/// The most depth a place gets from copies elsewhere when the sample has none here, against one
/// copy's: anything up to it is as likely.
const DEEPEST_OTHERS: f64 = 3.0;
const WINDOW: f64 = WINDOW_BP as f64;
/// **How far one copy's depth is taken to vary with GC content**, as a share of it: a fifth. The level of
/// a GC content that few windows have is drawn to the sample's as far as their scatter leaves
/// it unknown.
const GC_EFFECT: f64 = 0.2;
/// Steps of GC content between none and all.
const GC_STEPS: usize = 100;

/// **What one copy's depth looks like in one sample**: its level by GC content, and how it scatters
/// from window to window, split in two. The reads that happen to fall in a window scatter it like
/// a count, whose variance grows with the copies; the sample's local bias multiplies the depth, so
/// its variance grows with their square.
///
/// **Depth here is reads a base, counting the bases without any**, though a window's is measured over the
/// ones that have some ([`super::covered_depth`]).
#[derive(Debug, Clone)]
pub(super) struct OneCopyDepth {
    /// Reads a base that one copy gives.
    one_copy_reads: f64,
    /// The same by GC content, in steps of one over [`GC_STEPS`].
    reads_by_gc: Vec<f64>,
    /// What a window without two overlapping reads shows, over what one copy does: the least there is.
    least_shown: f64,
    /// By the levels of [`LEVELS`].
    at: [AtLevel; LEVELS.len()],
    /// Bases of reference one read covers.
    pub read_span: f64,
    /// How many of a window's bases have reads, where chance alone leaves the rest without.
    covered_by_chance: f64,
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

/// **What a window at one level shows**: the depth of its bases with reads. A window is judged on that
/// scale, on which it was measured: of two reads or fewer a window, many show the least there can be,
/// and turned into reads a base all of those would be none.
#[derive(Debug, Clone, Copy)]
struct AtLevel {
    /// Its mean, over what one copy shows.
    shown: f64,
    /// Its variance from which reads happen to fall there, over the mean squared, where the whole window
    /// can have reads.
    sampling: f64,
    /// Its variance from the sample's local bias, over the mean squared.
    bias: f64,
    /// `shown` to the power of -1/3, which the density of every window at this level is scaled by.
    narrowed: f64,
}

/// The parts of the depth a patch adds at which it is tried.
const PARTS: usize = 4;
/// Where the levels of patches start in [`LEVELS`], by share of reads and then by part.
const PATCH_LEVELS: usize = 2 + COPY_NUMBERS;
/// **Every depth a window is judged against**, over one copy's: one copy's, each number of copies',
/// the deepest patch's, and those a patch can have.
const LEVELS: [f64; PATCH_LEVELS + PATCH_SHARES * PARTS] = {
    let mut levels = [1.0; PATCH_LEVELS + PATCH_SHARES * PARTS];
    let mut at = 0;
    while at < COPY_NUMBERS {
        levels[1 + at] = COPIES_BY_KIND[at] as f64 / 2.0;
        at += 1;
    }
    levels[DEEPEST_LEVEL] = DEEPEST_PATCH;
    at = 0;
    while at < PATCH_SHARES * PARTS {
        let share = PATCH_READ_SHARES[at / PARTS];
        let added = share as f64 / (24 - share) as f64;
        levels[PATCH_LEVELS + at] = 1.0 + added * ((at % PARTS) as f64 + 0.5) / PARTS as f64;
        at += 1;
    }
    levels
};
/// Where [`DEEPEST_PATCH`] is in [`LEVELS`].
const DEEPEST_LEVEL: usize = 1 + COPY_NUMBERS;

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

/// [`AtLevel`] by [`LEVELS`]. `bias_variance` is that of the depth, over the depth squared.
fn at_levels(one_copy_reads: f64, read_span: f64, bias_variance: f64) -> [AtLevel; LEVELS.len()] {
    LEVELS.map(|level| {
        let reads = level * one_copy_reads;
        let shown = reads_a_base(reads) / reads_a_base(one_copy_reads);
        AtLevel {
            shown,
            narrowed: powf(shown, -1.0 / 3.0),
            sampling: scatter_of_covered_depth(reads, read_span, WINDOW),
            bias: growth(reads) * growth(reads) * bias_variance,
        }
    })
}

/// The depths of bases with reads that count as near one copy's `level`: those the coverage model takes.
fn one_copy_band(level: f64) -> (f64, f64) {
    let band = CoverageFitConfig::default();
    (
        (band.single_copy_lo * level).max(1.0),
        band.single_copy_hi * level,
    )
}

/// The median depth of the histogram's windows between two depths.
fn median_between(histogram: &CoverageByGcHistogram, between: Range<f64>) -> Option<f64> {
    let columns = histogram.depth_bins as usize + 1;
    let middle = |column: usize| (column as f64 + 0.5) * histogram.depth_bin_width;
    median_of(
        (0..columns - 1)
            .filter(|&column| between.contains(&middle(column)))
            .map(|column| {
                let windows = histogram.counts.iter().skip(column).step_by(columns);
                (middle(column), windows.map(|&count| count as f64).sum())
            }),
    )
}

/// How many windows the coverage model's level at a GC content rests on, those between two depths. Its
/// histogram has one entry a base, and its level is smoothed over the bins on either side.
fn windows_near(histogram: &CoverageByGcHistogram, gc: f64, between: Range<f64>) -> f64 {
    let columns = histogram.depth_bins as usize + 1;
    let bins = histogram.gc_bins as usize;
    let bin = ((gc * bins as f64) as usize).min(bins - 1);
    let beside = CoverageFitConfig::default().smooth_window / 2;
    let column = |depth: f64| ((depth / histogram.depth_bin_width) as usize).min(columns - 1);
    let (first, end) = (column(between.start), column(between.end));
    let entries: f64 = (bin.saturating_sub(beside)..=(bin + beside).min(bins - 1))
        .flat_map(|bin| &histogram.counts[bin * columns..][first..end])
        .map(|&count| count as f64)
        .sum();
    entries / WINDOW
}

/// **The reads a base whose windows have this `median` depth, among those `between` two depths.** The
/// coverage model's levels are such medians, below the mean where reads are few: at one read a base the
/// median is 1.48 reads a covered base and the mean 1.55.
fn reads_with_median(median: f64, between: Range<f64>, read_span: f64, bias_variance: f64) -> f64 {
    const STEPS: usize = 100;
    // The curve goes below one read, the least that a base with reads can have: windows there show one.
    let from = if between.start > 1.0 {
        between.start
    } else {
        0.0
    };
    let step = (between.end - from) / STEPS as f64;
    let median_at = |reads: f64| {
        let expected = reads_a_base(reads);
        let scatter = scatter_of_covered_depth(reads, read_span, WINDOW)
            + growth(reads) * growth(reads) * bias_variance;
        median_of((0..STEPS).map(|at| {
            let depth = from + (at as f64 + 0.5) * step;
            let away = gamma_score(depth / expected, scatter);
            (depth, exp(-0.5 * away * away) * powf(depth, -2.0 / 3.0))
        }))
    };
    let (mut low, mut high) = (FEWEST_READS, 2.0 * median);
    for _ in 0..30 {
        let reads = 0.5 * (low + high);
        if median_at(reads).is_some_and(|here| here.max(1.0) < median) {
            low = reads;
        } else {
            high = reads;
        }
    }
    0.5 * (low + high)
}

/// The square root of the mean square of a normal deviation when those below `least` are at it.
fn scatter_above(least: f64) -> f64 {
    const STEP: f64 = 0.1;
    if least < -4.0 {
        return 1.0;
    }
    let (mut squares, mut total) = (0.0, 0.0);
    for at in -45..45 {
        let away = (f64::from(at) + 0.5) * STEP;
        let density = exp(-0.5 * away * away);
        let shown = away.max(least);
        squares += density * shown * shown;
        total += density;
    }
    (squares / total).sqrt()
}

/// The median of values in order, each with its weight, taken as spread evenly up to the next.
fn median_of(values: impl Iterator<Item = (f64, f64)> + Clone) -> Option<f64> {
    let half = 0.5 * values.clone().map(|(_, weight)| weight).sum::<f64>();
    let mut below = 0.0;
    let mut before: Option<f64> = None;
    for (value, weight) in values {
        if weight > 0.0 && below + weight >= half {
            let width = before.map_or(0.0, |before| value - before);
            return Some(value + width * ((half - below) / weight - 0.5));
        }
        below += weight;
        before = Some(value);
    }
    None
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
        let model = SingleCopyCoverageModel::fit(
            histogram,
            &CoverageFitConfig {
                scale_not_below_median: true,
                ..CoverageFitConfig::default()
            },
        )?;
        let read_span = histogram.mean_read_span().unwrap_or(150.0);
        // The fitted spread is the band's own plus the sampling noise once more, so what is left
        // after taking it out is never negative.
        let level = model.single_copy_scale();
        let sampling_variance = read_sampling_variance(read_span, f64::from(WINDOW_BP), level);
        let spread = model.single_copy_depth_sd();
        let bias_variance = (spread * spread - sampling_variance).max(1e-4);
        let (from, to) = one_copy_band(level);
        let reads_that_give =
            |median: f64| reads_with_median(median, from..to, read_span, bias_variance);
        let one_copy_reads = reads_that_give(median_between(histogram, from..to).unwrap_or(level));
        let at = at_levels(one_copy_reads, read_span, bias_variance);
        // The variance of the reads a base that one window gives, over their square, and of a median's.
        let grows = growth(one_copy_reads);
        let of_one_window = (at[0].sampling + at[0].bias) / (grows * grows);
        let of_a_median = std::f64::consts::FRAC_PI_2 * of_one_window;
        let reads_by_gc = (0..=GC_STEPS)
            .map(|step| {
                let gc = step as f64 / GC_STEPS as f64;
                let windows = windows_near(histogram, gc, from..to);
                let known = GC_EFFECT * GC_EFFECT * windows
                    / (GC_EFFECT * GC_EFFECT * windows + of_a_median);
                let here = reads_that_give(model.expected_single_copy_depth(gc));
                known * here + (1.0 - known) * one_copy_reads
            })
            .collect();
        Ok(Self {
            reads_by_gc,
            one_copy_reads,
            least_shown: 1.0 / reads_a_base(one_copy_reads),
            at,
            read_span,
            covered_by_chance: WINDOW * -exp_m1(-one_copy_reads),
        })
    }

    /// `depth`, a window's reads at a base that has any, in copies' worth of reads at its GC content.
    pub(super) fn relative(&self, gc: f64, depth: f64) -> f64 {
        let at = gc.clamp(0.0, 1.0) * GC_STEPS as f64;
        let step = (at as usize).min(GC_STEPS - 1);
        let beyond = at - step as f64;
        let one_copy =
            (1.0 - beyond) * self.reads_by_gc[step] + beyond * self.reads_by_gc[step + 1];
        true_reads_a_base(depth) / one_copy
    }

    /// The variance of the depth a window shows at one of [`LEVELS`], over its mean squared.
    fn variance(&self, level: usize, covered: f64) -> f64 {
        // Where fewer bases have reads than chance leaves with them, the rest cannot have any.
        self.at[level].sampling * (self.covered_by_chance / covered).max(1.0) + self.at[level].bias
    }

    /// What a window whose depth is `relative` copies' worth shows, over what one copy does.
    fn shown(&self, relative: f64) -> f64 {
        let reads = (relative * self.one_copy_reads).max(FEWEST_READS);
        reads_a_base(reads) / reads_a_base(self.one_copy_reads)
    }

    /// **The chance that a window with one copy has no depth**, so few are the reads: that none falls in it.
    pub(super) fn chance_of_no_reads(&self) -> f64 {
        exp(-1.0 / read_sampling_variance(self.read_span, WINDOW, self.one_copy_reads))
    }

    /// **What a window without depth says**: `place_is_empty` is how often the place gives no depth to the
    /// others, whose reads are enough to tell. Either it gives none to this sample too, or the sample's own
    /// reads left it out by chance.
    pub(super) fn of_an_empty_window(&self, place_is_empty: f64) -> (DepthByMove, [f64; DEPTHS]) {
        let by_chance = self.chance_of_no_reads();
        let with_a_copy = by_chance + (1.0 - by_chance) * place_is_empty;
        let mut to = [1.0; DEPTHS];
        to[NONE_HERE_DEPTH] = (EMPTY_WITHOUT_A_COPY / with_a_copy).max(1.0);
        ([to; DEPTHS], to)
    }

    /// **How far a one-copy window's depth is from one copy, in standard deviations.**
    ///
    /// No window shows less than one read at a base that has any, so with few reads the deviations below
    /// one copy stop short, and they scatter less than on a normal curve without that end. They are taken
    /// over how much such a curve would.
    pub(super) fn deviation(&self, relative_depth: f64, covered: f64) -> f64 {
        let variance = self.variance(0, covered);
        let least = gamma_score(self.least_shown, variance);
        gamma_score(self.shown(relative_depth), variance) / scatter_above(least)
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
        let one_copy_variance = self.variance(0, covered) * scatter.variance_factor;
        // A density over what a window shows, of one over its depth in copies.
        let crowded = {
            let reads = (depth * self.one_copy_reads).max(FEWEST_READS);
            reads / (growth(reads) * self.one_copy_reads * self.shown(depth))
        };
        // Both relative to the density at exactly one copy's depth.
        let says_nothing = crowded * UNINFORMATIVE_SHARE / UNINFORMATIVE_RANGE
            * (std::f64::consts::TAU * one_copy_variance).sqrt();
        let alike = scatter.neighbours_alike;
        let left = 1.0 - alike * alike;
        // The density of a gamma, which has no depth below none and a longer tail above: with few reads a
        // window, a bell curve takes the tail for more copies.
        let shown = self.shown(depth);
        let stretch = powf(shown, -2.0 / 3.0);
        let of = |level: usize| {
            let variance = self.variance(level, covered) * scatter.variance_factor;
            let AtLevel {
                shown: over,
                narrowed,
                ..
            } = self.at[level];
            let away = gamma_score(shown / over, variance);
            let scale = (one_copy_variance / variance).sqrt() * narrowed;
            (away, scale * stretch)
        };
        let spread_left = left.sqrt();
        let likelihood = |(away, scale): (f64, f64), expected: Option<f64>| {
            let density = match expected {
                None => exp(-0.5 * away * away),
                Some(expected) => {
                    exp(-0.5 * (away - expected) * (away - expected) / left) / spread_left
                }
            };
            (1.0 - UNINFORMATIVE_SHARE) * scale * density + says_nothing
        };
        let one_copy = of(0);
        let mut levels = [None; DEPTHS];
        levels[ONE_COPY_DEPTH] = Some(one_copy);
        for (at, level) in levels[PATCH_DEPTH + 1..][..COPY_NUMBERS]
            .iter_mut()
            .enumerate()
        {
            *level = Some(of(1 + at));
        }
        // Copies alike enough for one's reads to be placed on the other swap them. A patch may lose as
        // many of its own as it gets, and has then one copy's depth; or lose none, and then its depth is
        // anywhere up to what its share of another copy's reads adds, for they may cover only a part of
        // the window. One is as likely as the other.
        let patch_levels: [[_; PARTS]; PATCH_SHARES] = std::array::from_fn(|share| {
            std::array::from_fn(|part| of(PATCH_LEVELS + share * PARTS + part))
        });
        // `swapped` is how likely one copy's depth is.
        let patch_at = |swapped: f64, expected: Option<f64>| {
            patch_levels.map(|parts| {
                0.5 * (swapped + mean(&parts.map(|level| likelihood(level, expected))))
            })
        };
        let patch = patch_at(likelihood(one_copy, None), None);
        let patches = mean(&patch);
        // Without a copy here, as much as copies elsewhere happen to give: any depth is as likely, so a
        // stretch that keeps to one copy's depth speaks against it. Low depth is no sign of it: a copy
        // too different for most of its reads to be placed looks the same.
        // But it has reads, and such a place is as often empty as not.
        let any_depth =
            crowded * (std::f64::consts::TAU * one_copy_variance).sqrt() / DEEPEST_OTHERS;
        let none_here = |with_a_copy: f64| {
            (1.0 - EMPTY_WITHOUT_A_COPY)
                * if depth < 1.0 {
                    with_a_copy.min(any_depth)
                } else {
                    any_depth
                }
        };
        // By the depth this window has, where the patches' is `patches`.
        let to_each = |expected: Option<f64>, patches: f64| {
            let mut to =
                levels.map(|level| level.map_or(patches, |level| likelihood(level, expected)));
            to[NONE_HERE_DEPTH] = none_here(to[ONE_COPY_DEPTH]);
            to
        };
        let alone = to_each(None, patches);
        // Slow drift makes a stretch agree with itself further than neighbours tell. What is left of it
        // weighs on the windows of a stretch, and not on a jump.
        let neighbours_count_as = (1.0 + alike) / (1.0 - alike);
        let along = (neighbours_count_as / scatter.windows_per_depth).min(1.0);
        // A window without depth, or with no copy here, leads nowhere: the one after is judged alone.
        let mut likelihoods: DepthByMove = [alone; DEPTHS];
        if let Some(before) = before {
            for from in 0..NONE_HERE_DEPTH {
                // Two depths as far from the window before expect the same of this one: often a patch's and
                // one copy's, and those cut at three deviations.
                likelihoods[from] = match (0..from).find(|&other| before[other] == before[from]) {
                    Some(other) => likelihoods[other],
                    None => {
                        let expected = Some(alike * before[from]);
                        let patches = mean(&patch_at(likelihood(one_copy, expected), expected));
                        to_each(expected, patches)
                    }
                };
            }
        }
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
            of(DEEPEST_LEVEL).0.clamp(0.0, 3.0)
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
        fitted.at = at_levels(
            fitted.one_copy_reads,
            fitted.read_span,
            bias_spread * bias_spread,
        );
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

    /// **A stretch at one depth counts for as many windows as its scatter says**: where eight windows
    /// count as one, each adds an eighth of the logarithm that it would alone.
    #[test]
    fn windows_that_drift_together_count_as_fewer() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let stay = |windows_per_depth: f64| {
            let scatter = DepthScatter {
                windows_per_depth,
                neighbours_alike: 0.0,
                variance_factor: 1.0,
            };
            let fit = |before| depth.fit_of(1.5, f64::from(WINDOW_BP), &scatter, before);
            let first = fit(None);
            let second = fit(Some(&first.from_each));
            crate::float::ln(second.by_move[THREE][THREE])
        };
        let (alone, together) = (stay(1.0), stay(8.0));
        assert!(alone > 0.5, "{alone}");
        assert!((together - alone / 8.0).abs() < 0.05, "{together} {alone}");
    }

    /// **What one copy gives is right where reads are few too**, though a window's depth is measured over
    /// the bases that have any: reads placed at random over 3 Mb, at 1, 3 and 30 a base.
    #[test]
    fn one_copy_is_one_copy_at_any_depth() {
        for reads in [1.0, 3.0, 30.0] {
            let (windows, histogram) = windows_of_random_reads(reads);
            let fitted = OneCopyDepth::fit(&histogram).expect("one peak");
            let mean = windows
                .iter()
                .map(|&depth| fitted.relative(0.4, depth))
                .sum::<f64>()
                / windows.len() as f64;
            assert!((0.8..1.1).contains(&mean), "{mean} at {reads}");
        }
    }

    /// The depth of each window, over its bases with reads, and their histogram.
    fn windows_of_random_reads(reads_a_base: f64) -> (Vec<f64>, SampleHistogram) {
        use crate::types::{ContigId, Position};
        use crate::window_coverage::{WindowCoverageAccumulator, WindowCoverageConfig};
        const BASES: usize = 3_000_000;
        const SPAN: usize = 150;
        let mut seed = 0u64;
        let mut starts = vec![0i32; BASES + SPAN];
        for _ in 0..(BASES as f64 * reads_a_base / SPAN as f64) as usize {
            seed += 1;
            let at = (crate::splitmix::splitmix64(seed) % BASES as u64) as usize;
            starts[at] += 1;
            starts[at + SPAN - 1] -= 1;
        }
        let mut accumulator = WindowCoverageAccumulator::new(WindowCoverageConfig::SHIPPED);
        let mut depth = 0i32;
        let mut windows = vec![(0u32, 0u32); BASES / WINDOW_BP as usize];
        for (base, change) in starts[..BASES].iter().enumerate() {
            depth += change;
            let letter = if base % 5 < 2 { b'G' } else { b'A' };
            accumulator.observe(ContigId(0), Position(base as u64 + 1), letter, depth as u32);
            while accumulator.pop_ready().is_some() {}
            if depth > 0 {
                let window = &mut windows[base / WINDOW_BP as usize];
                window.0 += 1;
                window.1 += depth as u32;
            }
        }
        let windows = windows
            .into_iter()
            .filter(|&(covered, _)| covered >= crate::window_coverage::MIN_WINDOW_POSITIONS)
            .map(|(covered, summed)| f64::from(summed) / f64::from(covered))
            .collect();
        (windows, accumulator.finish().1)
    }

    /// **What a window says after each depth does not depend on how far the others are from the one
    /// before**, though those as far share their results.
    #[test]
    fn depths_as_far_from_the_window_before_share_only_their_own_result() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let at = |before: &FromEachDepth| {
            depth
                .fit_of(1.4, f64::from(WINDOW_BP), &SCATTER, Some(before))
                .by_move
        };
        let mut before: FromEachDepth = [-3.0; DEPTHS];
        before[ONE_COPY_DEPTH] = 1.5;
        before[PATCH_DEPTH] = 1.5;
        before[THREE] = -0.7;
        let mixed = at(&before);
        for from in 0..NONE_HERE_DEPTH {
            let same = at(&[before[from]; DEPTHS]);
            // Over another depth of the same row, as each call has its own one-copy likelihood.
            let [one, other]: [usize; 2] = std::array::from_fn(|skipped| {
                (0..NONE_HERE_DEPTH)
                    .filter(|&to| to != from)
                    .nth(skipped)
                    .expect("there are more than two")
            });
            let (here, alone) = (
                mixed[from][one] / mixed[from][other],
                same[from][one] / same[from][other],
            );
            assert!((here / alone - 1.0).abs() < 1e-12, "{from}: {here} {alone}");
        }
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

    /// A sample of 20 reads a base where the genome is 30 to 50% G and C and of 28 where it is 50 to
    /// 70%; that has one window of 14 reads at 90%, and one at each of 10 to 14%.
    fn a_sample_whose_depth_follows_gc() -> OneCopyDepth {
        let (gc_bins, depth_bins) = (100, 400);
        let mut counts = vec![0; gc_bins * (depth_bins + 1)];
        let mut add = |gc: usize, depth: usize, windows: u32| {
            for (beside, share) in [(0, 3), (1, 4), (2, 3)] {
                let bin = gc * (depth_bins + 1) + 2 * depth - 1 + beside;
                counts[bin] += windows * WINDOW_BP * share / 10;
            }
        };
        for gc in 30..70 {
            add(gc, if gc < 50 { 20 } else { 28 }, 200);
        }
        add(90, 14, 1);
        for gc in 10..15 {
            add(gc, 14, 1);
        }
        let windows: u32 = counts.iter().sum();
        let histogram = CoverageByGcHistogram {
            window_bp: WINDOW_BP,
            gc_bins: gc_bins as u32,
            depth_bin_width: 0.5,
            depth_bins: depth_bins as u32,
            windows_folded: u64::from(windows),
            windows_under_the_floor: 0,
            depth_summed: 150_000,
            depth_rises: 1_000,
            counts,
        };
        OneCopyDepth::fit(&SampleHistogram::Fitted(histogram)).expect("one peak")
    }

    /// **One copy's depth is the one the windows of the same GC content have**, and a GC content that
    /// only one window has does not set its own: 14 reads there are fewer than one copy's.
    #[test]
    fn one_copys_depth_follows_gc_where_enough_windows_tell() {
        let depth = a_sample_whose_depth_follows_gc();
        for (gc, reads) in [(0.4, 20.0), (0.6, 28.0)] {
            let copies = depth.relative(gc, reads);
            assert!((copies - 1.0).abs() < 0.03, "{copies} at {gc}");
        }
        let rare = depth.relative(0.905, 14.0);
        assert!(rare < 0.9, "{rare}");
        // A GC content is as well known as the windows beside it make it.
        let beside_others = depth.relative(0.125, 14.0);
        assert!(beside_others > 0.9, "{beside_others}");
    }

    /// **How far one-copy windows are from one copy is measured in their own standard deviations**, so
    /// its square is near 1 on average, though with few reads no window shows less than one.
    #[test]
    fn deviations_of_one_copy_windows_are_standard() {
        for reads in [0.3, 1.0] {
            let (windows, histogram) = windows_of_random_reads(reads);
            let fitted = OneCopyDepth::fit(&histogram).expect("one peak");
            let covered = fitted.covered_by_chance;
            let square = windows
                .iter()
                .map(|&depth| {
                    let off = fitted.deviation(fitted.relative(0.4, depth), covered);
                    off * off
                })
                .sum::<f64>()
                / windows.len() as f64;
            assert!((0.7..1.4).contains(&square), "{square} at {reads}");
        }
    }

    /// **A window half of whose bases cannot have reads says less of the number of copies** than a whole
    /// one at the same depth.
    #[test]
    fn a_window_partly_without_reads_says_less() {
        let depth = OneCopyDepth::for_tests(5.0, 0.05);
        let for_three = |covered: f64| {
            let fit = depth.fit_of(1.5, covered, &SCATTER, None);
            fit.alone[THREE] / fit.alone[ONE_COPY_DEPTH]
        };
        let (half, whole) = (
            for_three(0.5 * f64::from(WINDOW_BP)),
            for_three(f64::from(WINDOW_BP)),
        );
        assert!(half > 1.0 && half < 0.5 * whole, "{half} {whole}");
    }

    /// **A window without depth says that the sample has no copy there only if others have depth there.**
    #[test]
    fn an_empty_window_speaks_for_a_missing_copy_only_where_others_have_depth() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let missing =
            |place_is_empty: f64| depth.of_an_empty_window(place_is_empty).1[NONE_HERE_DEPTH];
        assert!(missing(0.0) > 100.0, "{}", missing(0.0));
        assert_eq!(missing(1.0), 1.0);
    }

    /// **Low depth is no sign that the sample has no copy here**: a copy too different for most of its
    /// reads to be placed looks the same.
    #[test]
    fn a_window_of_low_depth_is_not_likelier_a_missing_copy() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        for relative in [0.1, 0.3, 0.5, 0.8] {
            let fit = depth.fit_of(relative, f64::from(WINDOW_BP), &SCATTER, None);
            let missing = fit.alone[NONE_HERE_DEPTH] / fit.alone[ONE_COPY_DEPTH];
            assert!(missing <= 1.0, "{missing} at {relative}");
        }
    }

    /// **A collapsed repeat of hundreds of copies is judged as the deepest window the model has**, so
    /// that it speaks for no number of copies against another by more than that one does.
    #[test]
    fn a_collapsed_repeat_is_judged_as_the_deepest_window() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let at = |relative: f64| depth.fit_of(relative, f64::from(WINDOW_BP), &SCATTER, None);
        assert_eq!(at(500.0), at(DEFAULT_MAX_RELATIVE_COPY_NUMBER));
    }

    /// **A window is expected off by a part of what the one before is**, a third here: after one that is
    /// 2 deviations deeper than one copy, one 0.7 deeper is what one copy gives, more than after a window
    /// at exactly one copy's depth.
    #[test]
    fn a_window_follows_a_part_of_the_one_before() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let window = f64::from(WINDOW_BP);
        let relative = (100..150)
            .map(|hundredths| f64::from(hundredths) / 100.0)
            .find(|&relative| depth.deviation(relative, window) > 0.7)
            .expect("the deviation grows with the depth");
        // The row of a patch stands for the other window before.
        let mut before: FromEachDepth = [0.0; DEPTHS];
        before[ONE_COPY_DEPTH] = 2.0;
        let fit = depth.fit_of(relative, window, &SCATTER, Some(&before));
        let even_over_deep = fit.by_move[PATCH_DEPTH][ONE_COPY_DEPTH];
        assert!(even_over_deep < 0.9, "{even_over_deep}");
    }

    /// **A window whose depth is nobody's leads to none as far off**: 3 standard deviations at most.
    #[test]
    fn a_window_far_from_every_depth_leads_no_further_than_three_deviations() {
        let depth = OneCopyDepth::for_tests(20.0, 0.05);
        let fit = depth.fit_of(4.0, f64::from(WINDOW_BP), &SCATTER, None);
        assert_eq!(fit.from_each[ONE_COPY_DEPTH], 3.0);
    }

    /// **A patch can have one copy's depth**, having lost as many of its own reads as it gets: a window at
    /// that depth says little against it.
    #[test]
    fn a_window_at_one_copys_depth_says_little_against_a_patch() {
        let depth = OneCopyDepth::for_tests(30.0, 0.05);
        let fit = depth.fit_of(1.0, f64::from(WINDOW_BP), &SCATTER, None);
        let patch = fit.alone[PATCH_DEPTH] / fit.alone[ONE_COPY_DEPTH];
        assert!(patch >= 0.5, "{patch}");
    }

    /// **After a window of low depth a patch expects low depth**, as one copy does.
    #[test]
    fn a_patch_follows_a_window_of_low_depth() {
        let depth = OneCopyDepth::for_tests(20.0, 0.15);
        let fit = depth.fit_of(0.7, f64::from(WINDOW_BP), &SCATTER, None);
        assert!(fit.from_each[PATCH_DEPTH] < -1.0, "{:?}", fit.from_each);
    }
}
