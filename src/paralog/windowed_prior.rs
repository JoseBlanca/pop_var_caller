//! **A duplication rate for each stretch of the genome, instead of one for the whole run.**
//! The hidden-duplication filter's default since 2026-10-23, at a window of 50,000 bases
//! (`--hidden-dup-window`; spec `doc/devel/ng/spec/hidden_paralog_filter.md` §3.3). At a window of
//! `0`, nothing here runs and the filter uses the one run-wide rate.
//!
//! **What it is for.** The filter turns each record's likelihood ratio into a probability by
//! adding the log-odds of one run-wide rate, π, the share of records that are hidden
//! duplications ([`super::prior`]). Duplications cluster, so one rate is wrong almost everywhere:
//! on GIAB HG002 chr22 the same estimate gives about 0.15 over all records, 0.0003 to 0.005 inside
//! GIAB's trusted regions and 0.33 to 0.43 outside them. In easy ground the run-wide rate inflates
//! every probability, and the filter removes real variants there.
//!
//! **What this does instead.** The contig is cut into bins of 10,000 bases. For each bin that holds
//! a scored record, the rate is re-estimated from the records within half a window of the bin's
//! centre, by the same iteration as the run-wide rate, but pulled towards a typical window's rate
//! as if `K` extra records sat in the window at that rate ([`LOCAL_PRIOR_SHRINK_RECORDS`]). A
//! window with few records therefore keeps about the typical rate; a window with many keeps its
//! own. The typical rate is the median of the bins' rates when each is first pulled towards the
//! run-wide rate ([`WindowedVerdicts::pulled_towards`]). In symbols, the bin's rate `π_b` is the
//! fixed point of
//!
//! ```text
//! π_b = ( Σ_i σ(LR_i + logit π_b) + K·π ) / (n + K)
//! ```
//!
//! where the sum runs over the `n` scored records within `W/2` of the bin's centre, `σ` is the
//! logistic function, `π` the typical window's rate and `K` the pull towards it, counted in
//! records. Each
//! record's probability of being a duplication is then `σ(LR + logit π_b)` with its own bin's rate.
//!
//! **The cut** is the run's tail false-discovery rule applied to these local probabilities
//! ([`tail_fdr_posterior_cut`]): rank the records by probability, highest first, and flag the
//! longest run from the top whose mean chance of being a real variant is at or below the target.
//!
//! **Records with no finite ratio** — unscored ones — are not counted in any window, carry no
//! probability, and are never flagged, as under the run-wide rate.
//!
//! **Cost.** Pass two keeps a contig and a position (12 bytes) beside each record's ratio, and the
//! calibration briefly holds an index (8 bytes) a record to sort them, then one probability (8
//! bytes) a record until pass three. All of it is flat in the sample count. The time is one
//! iteration per occupied bin over the records in its window, twice (once to find the typical
//! rate, once towards it), so it grows with the window: about `2 × records × W / 10,000 × 26`
//! logistic evaluations, 26 being the bisection's rounds a bin ([`local_rate`]).

use rayon::prelude::*;

use crate::paralog::prior::{logit, sigmoid};

/// The width of a bin: every record in one bin shares one local rate.
pub const LOCAL_PRIOR_BIN_BASES: u64 = 10_000;
/// **How narrow the bracket on a bin rate's log-odds is when the bisection stops.** A record's
/// probability is `σ(LR + logit rate)`, and σ changes by at most a quarter of its argument's
/// change, so the rate's error moves no probability by more than about 1.3 in 10 million, below
/// the sixth decimal `PARALOG_POST` is written to. On the rate itself it is a relative error of
/// about 5 in 10 million.
pub const LOCAL_PRIOR_LOGIT_TOLERANCE: f64 = 1e-6;
/// The local rate is held inside `[floor, 1 − floor]`, so its log-odds stay finite.
pub const LOCAL_PRIOR_FLOOR: f64 = 1e-9;

/// **How hard each window's rate is pulled towards the typical window's rate**, counted in
/// records: the iteration behaves as if this many extra records sat in every window at that rate
/// ([`WindowedVerdicts::pulled_towards`]).
///
/// A window holding far fewer scored records than this keeps about the typical rate, and one
/// holding far more keeps its own. **Not tuned**: 10 is the value the measurements in spec §3.3
/// were taken at, and nothing beyond them was tried. It is written on the `##paralogFilter` line
/// as `shrink=`.
pub const LOCAL_PRIOR_SHRINK_RECORDS: f64 = 10.0;

/// **What the windowed rate runs with.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowedPriorConfig {
    /// The window's width in bases: the records within half of it of a bin's centre set that
    /// bin's rate.
    pub window_bases: u64,
    /// How hard the local rate is pulled towards the typical window's, in records
    /// ([`LOCAL_PRIOR_SHRINK_RECORDS`] in a run).
    pub shrink_records: f64,
}

impl WindowedPriorConfig {
    /// **The settings a run uses for a window of `window_bases`**, or `None` where the window is
    /// `0` — the one run-wide rate.
    #[must_use]
    pub fn for_window(window_bases: u64) -> Option<Self> {
        (window_bases > 0).then_some(Self {
            window_bases,
            shrink_records: LOCAL_PRIOR_SHRINK_RECORDS,
        })
    }
}

/// The lowest, median and highest local rate over the occupied bins.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalRateSpread {
    /// The lowest.
    pub lowest: f64,
    /// The median (the lower middle value on an even count).
    pub median: f64,
    /// The highest.
    pub highest: f64,
}

/// **What the windowed calibration settles for pass three.**
#[derive(Debug, Clone)]
pub struct WindowedVerdicts {
    /// The knobs it ran with.
    pub config: WindowedPriorConfig,
    /// One probability a record, **in spill order**, `NaN` where the record was not scored. It
    /// replaces `σ(LR + logit π)` as the record's `PARALOG_POST`.
    pub posteriors: Vec<f64>,
    /// The probability the cut resolved to, or `None` where nothing is flagged.
    pub posterior_cut: Option<f64>,
    /// How many bins held a scored record and so got a rate of their own.
    pub occupied_bins: usize,
    /// The spread of those rates, or `None` where no bin was occupied.
    pub local_rates: Option<LocalRateSpread>,
    /// **The rate every window was pulled towards**: the typical window's rate, the median of the
    /// bins' rates when each is first pulled towards the run-wide rate.
    ///
    /// Not the run-wide rate itself, because that is a mixture: a run whose genome holds a few
    /// dense stretches of duplications fits a run-wide rate far above an ordinary window's, and
    /// pulling clean windows towards it lifts their real variants over the cut. On HG002
    /// chromosome 20 at 30x the run-wide rate is 0.145 and the median window's 0.018
    /// (`doc/devel/reports/ng_dup_filter_misses_2026-11-01.md`). Where windows hold too few
    /// records to move far from the run-wide rate, their median stays near it, and the filter
    /// behaves as it did with the run-wide rate as the anchor. The run-wide rate where no bin is
    /// occupied.
    pub pulled_towards: f64,
}

impl WindowedVerdicts {
    /// Whether a record with this local probability is flagged. A `NaN` — an unscored record —
    /// never is.
    ///
    /// The tail false-discovery rule takes whole groups of tied probabilities and its cut is the
    /// lowest probability it took, so a record at the cut itself is flagged.
    #[must_use]
    pub fn flags(&self, posterior: f64) -> bool {
        self.posterior_cut.is_some_and(|cut| posterior >= cut)
    }
}

/// **One bin's rate**: the fixed point of `π_b = (Σ σ(LR_i + logit π_b) + K·π) / (n + K)`.
///
/// `ratios` are the finite ratios in the bin's window, `global_rate` is `π` and `shrink_records` is
/// `K`. The rate is held inside `[LOCAL_PRIOR_FLOOR, 1 − LOCAL_PRIOR_FLOOR]`. A window with no
/// records and no pull (`n + K = 0`) has nothing to estimate from and keeps `π`.
///
/// **Found by bisection on the rate's log-odds**, not by repeating the update. Write `g(p)` for
/// the right-hand side. Then `(n + K)·(g(p) − p) = p(1 − p)·ℓ'(p)`, where
/// `ℓ(p) = Σ ln(1 − p + p·e^LR_i) + K·π·ln p + K·(1 − π)·ln(1 − p)` is the window's
/// log-likelihood with the pull counted as `K` extra records. `ℓ` is concave, so `g(p) − p` is
/// positive below the fixed point and negative above it, and halving a bracket on that sign cannot
/// miss it. Repeating the update instead multiplies a rate near the floor by only about
/// `Σ e^LR_i / (n + K)` a round, so it can need thousands of rounds to leave the floor, and a rule
/// that stops it on a small step can stop it there: the rule used until 2026-12-02, a step below
/// 1e-7, left a bin at HG002 chr7:97.92 Mb at 9.8 in a billion where the fixed point is 0.14
/// (`doc/devel/reports/reviews/dup_filter_prior_one_sample_2026-12-01.md` §3). The bracket starts
/// at the floor and its complement and is halved until it is narrower than
/// [`LOCAL_PRIOR_LOGIT_TOLERANCE`]: 26 rounds, every bin.
#[must_use]
pub fn local_rate(ratios: &[f64], global_rate: f64, shrink_records: f64) -> f64 {
    let global_rate = clamp_rate(global_rate);
    let denominator = ratios.len() as f64 + shrink_records;
    if denominator <= 0.0 {
        return global_rate;
    }
    let pull = shrink_records * global_rate;
    // `(n + K)·(g(p) − p)` at the log-odds `offset`: positive while the fixed point lies above.
    let excess = |offset: f64| -> f64 {
        let expected: f64 = ratios.iter().map(|&ratio| sigmoid(ratio + offset)).sum();
        expected + pull - denominator * sigmoid(offset)
    };
    let mut low = logit(LOCAL_PRIOR_FLOOR);
    let mut high = logit(1.0 - LOCAL_PRIOR_FLOOR);
    while high - low > LOCAL_PRIOR_LOGIT_TOLERANCE {
        let middle = 0.5 * (low + high);
        if excess(middle) > 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    clamp_rate(sigmoid(0.5 * (low + high)))
}

/// The probability `σ(LR + logit rate)` that a record with this ratio is a duplication.
#[must_use]
pub fn posterior_at(ratio: f64, rate: f64) -> f64 {
    sigmoid(ratio + logit(clamp_rate(rate)))
}

/// **The tail-FDR rule on a set of probabilities**: the lowest probability of the longest run,
/// from the highest probability down, whose mean `1 − probability` is at or below `target_fdr`.
/// `None` where not even the highest group meets it.
///
/// With one rate everywhere this flags what the run-wide histogram cut flags, without the
/// histogram's binning. It was chosen over the other rule measured, which flagged a probability
/// above the one the run-wide cut stands for; nothing beyond those two was tried.
///
/// Tied probabilities are taken or left as one group, because a cut cannot separate them. Sorted
/// highest first, each added `1 − probability` is at least the mean before it, so the mean never
/// falls; the first group that lifts it past the target ends the run. Non-finite values are
/// ignored.
#[must_use]
pub fn tail_fdr_posterior_cut(posteriors: &[f64], target_fdr: f64) -> Option<f64> {
    let mut sorted: Vec<f64> = posteriors
        .iter()
        .copied()
        .filter(|p| p.is_finite())
        .collect();
    sorted.sort_unstable_by(|a, b| b.total_cmp(a));
    let mut cut = None;
    let mut taken = 0usize;
    let mut false_share_sum = 0.0;
    let mut start = 0;
    while start < sorted.len() {
        let value = sorted[start];
        let end = start + sorted[start..].iter().take_while(|&&p| p == value).count();
        let group_sum = (end - start) as f64 * (1.0 - value);
        let mean = (false_share_sum + group_sum) / (taken + end - start) as f64;
        if mean > target_fdr {
            break;
        }
        false_share_sum += group_sum;
        taken = end;
        cut = Some(value);
        start = end;
    }
    cut
}

/// **Every record's local probability, and the cut.**
///
/// `ratios`, `contigs` and `positions` are parallel, in spill order. `global_rate` is the run's
/// fitted rate (or its fallback), and `target_fdr` the operator's target.
///
/// `flank_records` lists, sorted by the first, each window record's flank changes parked as a
/// record of their own and the window record it belongs to, as spill indices
/// (`run::paralog_filter::flank_changes`). **They take no part in the bins' rates or the cut**:
/// they are another spelling of a record already counted. Each gets the probability its own ratio
/// has at its window record's bin rate, `NaN` where the window record was not scored.
///
/// **Two rounds of bin rates.** The first pulls every bin towards `global_rate`; the median of
/// those rates is the typical window's rate; the second pulls every bin towards that median, and
/// its rates are the ones the records get. See [`WindowedVerdicts::pulled_towards`].
///
/// # Panics
///
/// If the three slices differ in length — pass two fills them together, one entry a record.
#[must_use]
pub fn windowed_verdicts(
    ratios: &[f64],
    contigs: &[u32],
    positions: &[u64],
    flank_records: &[(usize, usize)],
    global_rate: f64,
    target_fdr: f64,
    config: &WindowedPriorConfig,
) -> WindowedVerdicts {
    assert!(
        ratios.len() == contigs.len() && ratios.len() == positions.len(),
        "one contig and one position a ratio"
    );

    // The scored records, by contig and then position. The spill is already in that order; the
    // sort is what lets this not depend on it.
    let is_flank_record = |i: usize| {
        flank_records
            .binary_search_by_key(&i, |&(flank, _)| flank)
            .is_ok()
    };
    let mut order: Vec<usize> = (0..ratios.len())
        .filter(|&i| ratios[i].is_finite() && !is_flank_record(i))
        .collect();
    order.sort_by_key(|&i| (contigs[i], positions[i]));

    // One contig's scored records and its occupied bins, in position order.
    struct ContigRecords<'a> {
        members: &'a [usize],
        positions: Vec<u64>,
        ratios: Vec<f64>,
        bins: Vec<u64>,
    }
    let mut contig_records = Vec::new();
    let mut contig_start = 0;
    while contig_start < order.len() {
        let contig = contigs[order[contig_start]];
        let contig_end = contig_start
            + order[contig_start..]
                .iter()
                .take_while(|&&i| contigs[i] == contig)
                .count();
        let members = &order[contig_start..contig_end];
        let contig_positions: Vec<u64> = members.iter().map(|&i| positions[i]).collect();
        let mut bins: Vec<u64> = contig_positions
            .iter()
            .map(|&p| p / LOCAL_PRIOR_BIN_BASES)
            .collect();
        bins.dedup();
        contig_records.push(ContigRecords {
            members,
            ratios: members.iter().map(|&i| ratios[i]).collect(),
            positions: contig_positions,
            bins,
        });
        contig_start = contig_end;
    }

    let half_window = config.window_bases / 2;
    // Every occupied bin's rate, pulled towards `anchor`, contig by contig.
    let rates_pulled_towards = |anchor: f64| -> Vec<Vec<f64>> {
        contig_records
            .iter()
            .map(|contig| {
                contig
                    .bins
                    .par_iter()
                    .map(|&bin| {
                        let centre = bin * LOCAL_PRIOR_BIN_BASES + LOCAL_PRIOR_BIN_BASES / 2;
                        let low = centre.saturating_sub(half_window);
                        let high = centre.saturating_add(half_window);
                        let first = contig.positions.partition_point(|&p| p < low);
                        let past = contig.positions.partition_point(|&p| p <= high);
                        local_rate(&contig.ratios[first..past], anchor, config.shrink_records)
                    })
                    .collect()
            })
            .collect()
    };

    // The typical window's rate: the median bin rate when every bin is pulled towards the
    // run-wide rate. With no occupied bin there is nothing to pull, and the run-wide rate stands.
    let mut first_round: Vec<f64> = rates_pulled_towards(global_rate).concat();
    first_round.sort_unstable_by(f64::total_cmp);
    let pulled_towards = if first_round.is_empty() {
        global_rate
    } else {
        first_round[(first_round.len() - 1) / 2]
    };
    let rates = rates_pulled_towards(pulled_towards);

    let mut posteriors = vec![f64::NAN; ratios.len()];
    // The bin rate of every window record a flank record belongs to.
    let mut window_record_rates: std::collections::HashMap<usize, f64> = flank_records
        .iter()
        .map(|&(_, window_record)| (window_record, f64::NAN))
        .collect();
    for (contig, rates) in contig_records.iter().zip(&rates) {
        // Bins and records are both in position order, so one walk pairs each record with its
        // bin's rate.
        let mut bin_at = 0;
        for (k, &record) in contig.members.iter().enumerate() {
            let bin = contig.positions[k] / LOCAL_PRIOR_BIN_BASES;
            while contig.bins[bin_at] != bin {
                bin_at += 1;
            }
            posteriors[record] = posterior_at(contig.ratios[k], rates[bin_at]);
            if let Some(rate) = window_record_rates.get_mut(&record) {
                *rate = rates[bin_at];
            }
        }
    }

    let posterior_cut = tail_fdr_posterior_cut(&posteriors, target_fdr);
    for &(flank, window_record) in flank_records {
        let rate = window_record_rates
            .get(&window_record)
            .copied()
            .unwrap_or(f64::NAN);
        if let Some(posterior) = posteriors.get_mut(flank)
            && rate.is_finite()
            && ratios[flank].is_finite()
        {
            *posterior = posterior_at(ratios[flank], rate);
        }
    }

    let mut all_rates = rates.concat();
    let occupied_bins = all_rates.len();
    all_rates.sort_unstable_by(f64::total_cmp);
    let local_rates = (!all_rates.is_empty()).then(|| LocalRateSpread {
        lowest: all_rates[0],
        median: all_rates[(all_rates.len() - 1) / 2],
        highest: all_rates[all_rates.len() - 1],
    });

    WindowedVerdicts {
        config: *config,
        posteriors,
        posterior_cut,
        occupied_bins,
        local_rates,
        pulled_towards,
    }
}

fn clamp_rate(rate: f64) -> f64 {
    rate.clamp(LOCAL_PRIOR_FLOOR, 1.0 - LOCAL_PRIOR_FLOOR)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::paralog::{
        CalibrationConfig, ParalogLrHistogram, calibrate_from_the_ratio_histogram,
    };

    /// The fixed point solved independently, by bisection on `f(p) = rhs(p) − p`, which is
    /// positive below the fixed point and negative above it.
    fn fixed_point_by_bisection(ratios: &[f64], global: f64, shrink: f64) -> f64 {
        let rhs = |p: f64| {
            let s: f64 = ratios.iter().map(|&r| sigmoid(r + logit(p))).sum();
            (s + shrink * global) / (ratios.len() as f64 + shrink)
        };
        let (mut low, mut high) = (1e-9, 1.0 - 1e-9);
        for _ in 0..200 {
            let mid = 0.5 * (low + high);
            if rhs(mid) > mid {
                low = mid;
            } else {
                high = mid;
            }
        }
        0.5 * (low + high)
    }

    /// **The local rate on four hand-made records.** Two sit at a ratio of +10 and two at −10.
    /// With no pull the fixed point is exactly one half, since `σ(x) + σ(−x) = 1`. With a pull of
    /// four records at a run-wide 0.1 it lies between the two, where an independent bisection puts
    /// it. With no records the pull is all there is, and the rate is the run-wide one.
    #[test]
    fn the_local_rate_is_the_fixed_point_of_the_shrunk_iteration() {
        let ratios = [10.0, 10.0, -10.0, -10.0];
        let unpulled = local_rate(&ratios, 0.1, 0.0);
        assert!((unpulled - 0.5).abs() < 1e-6, "no pull: {unpulled}");

        let pulled = local_rate(&ratios, 0.1, 4.0);
        let expected = fixed_point_by_bisection(&ratios, 0.1, 4.0);
        assert!(pulled > 0.1 && pulled < 0.5, "pulled: {pulled}");
        assert!(
            (pulled - expected).abs() < 1e-5,
            "pulled {pulled}, bisection {expected}"
        );

        // To the bisection's precision: a relative error below 5 in 10 million.
        assert!((local_rate(&[], 0.1, 10.0) - 0.1).abs() < 1e-7);
        assert!((local_rate(&[], 0.1, 0.0) - 0.1).abs() < 1e-12);
    }

    /// **A window anchored at the floor reaches its fixed point, not the floor.** The nine ratios
    /// are the window around HG002 chr7:97.92 Mb at 30x, where the run-wide rate was zero, so the
    /// anchor is the floor, 1e-9. Their `Σ e^LR` is 175.5 against `n + K` = 19, so the window's
    /// own rate is far above the floor: 0.1406
    /// (`doc/devel/reports/reviews/dup_filter_prior_one_sample_2026-12-01.md` §3). The update
    /// repeated from the floor multiplies the rate by about 9 a round; the rule used until
    /// 2026-12-02 stopped after one round, at 9.8 in a billion, because that round moved the rate
    /// by less than 1e-7.
    #[test]
    fn a_window_anchored_at_the_floor_reaches_its_fixed_point() {
        let ratios = [
            4.9461, 2.5455, 2.9877, 0.8276, -27.7378, -29.3847, -25.363, -25.5819, -25.2126,
        ];
        let shrink = LOCAL_PRIOR_SHRINK_RECORDS;
        let anchor = LOCAL_PRIOR_FLOOR;

        // What the old rule kept: one update from the floor, which moved less than 1e-7.
        let update = |p: f64| {
            let s: f64 = ratios.iter().map(|&r| sigmoid(r + logit(p))).sum();
            (s + shrink * anchor) / (ratios.len() as f64 + shrink)
        };
        let old = update(anchor);
        assert!(
            (old - anchor).abs() < 1e-7 && old < 1e-8,
            "one update: {old}"
        );

        let rate = local_rate(&ratios, anchor, shrink);
        let expected = fixed_point_by_bisection(&ratios, anchor, shrink);
        assert!((rate - 0.1406).abs() < 1e-3, "rate {rate}");
        assert!(
            ((rate - expected) / expected).abs() < 1e-6,
            "rate {rate}, independent bisection {expected}"
        );
        // A fixed point: one more update leaves it where it is.
        assert!(((update(rate) - rate) / rate).abs() < 1e-6);
        // The cluster's strongest record, +4.95, goes from a probability of about one in a
        // million to 0.958.
        assert!((posterior_at(4.9461, rate) - 0.958).abs() < 1e-3);
    }

    /// **Where nothing in the window argues for a duplication, the rate stays at the floor**, and
    /// where everything does it reaches the ceiling, so the bracket's two ends are reachable.
    #[test]
    fn the_local_rate_reaches_both_ends_of_its_range() {
        let clean = local_rate(&[-20.0; 30], LOCAL_PRIOR_FLOOR, LOCAL_PRIOR_SHRINK_RECORDS);
        assert!(clean < 1.000_001 * LOCAL_PRIOR_FLOOR, "clean: {clean}");
        let duplicated = local_rate(&[40.0; 30], 1.0, 0.0);
        assert!(
            duplicated > 1.0 - 1.000_001 * LOCAL_PRIOR_FLOOR,
            "duplicated: {duplicated}"
        );
    }

    /// **With one rate everywhere, the tail-FDR rule on probabilities flags what the run-wide
    /// histogram cut flags**, apart from records whose ratio lies within a bin or so of the cut
    /// — the histogram decides by bin, this by record.
    #[test]
    fn the_tail_fdr_cut_on_one_rate_is_the_run_wide_cut() {
        // 9,000 records spread over a real-variant range and 1,000 over a duplication range, with
        // a stretch between so the cut falls among records.
        let mut ratios: Vec<f64> = Vec::new();
        for i in 0..9_000 {
            ratios.push(-15.0 + 0.002 * i as f64); // [-15, 3)
        }
        for i in 0..1_000 {
            ratios.push(0.0 + 0.012 * i as f64); // [0, 12)
        }
        let mut histogram = ParalogLrHistogram::with_defaults();
        for &r in &ratios {
            histogram.push(r);
        }
        for target in [0.01, 0.05, 0.2] {
            let run_wide = calibrate_from_the_ratio_histogram(
                &histogram,
                target,
                &CalibrationConfig::default(),
            );
            let rate = run_wide.prior.prior_probability;
            let lr_cut = run_wide.lr_threshold.expect("the target is reachable");
            let posteriors: Vec<f64> = ratios.iter().map(|&r| posterior_at(r, rate)).collect();
            let cut = tail_fdr_posterior_cut(&posteriors, target).expect("reachable here too");

            let mut disagree = 0;
            for (&r, &p) in ratios.iter().zip(&posteriors) {
                if run_wide.flags(r) != (p >= cut) {
                    disagree += 1;
                    assert!(
                        (r - lr_cut).abs() < 0.2,
                        "target {target}: ratio {r} is far from the run-wide cut {lr_cut} and the two \
                         rules disagree on it"
                    );
                }
            }
            assert!(
                disagree < ratios.len() / 100,
                "target {target}: {disagree} records disagree"
            );
        }
    }

    /// Tied probabilities are taken whole or not at all, and a target nothing meets flags nothing.
    #[test]
    fn the_tail_fdr_cut_takes_ties_whole() {
        // Highest first: 0.99 alone has a mean false share of 0.01; with both 0.97s it is
        // (0.01 + 0.03 + 0.03) / 3 ≈ 0.0233; with 0.5 too, 0.1425. Taking one 0.97 of the two
        // would give 0.02, which a target of 0.021 admits, and the rule must not do that.
        let posteriors = [0.99, 0.97, 0.97, 0.5, f64::NAN];
        assert_eq!(tail_fdr_posterior_cut(&posteriors, 0.011), Some(0.99));
        assert_eq!(tail_fdr_posterior_cut(&posteriors, 0.021), Some(0.99));
        assert_eq!(tail_fdr_posterior_cut(&posteriors, 0.025), Some(0.97));
        assert_eq!(tail_fdr_posterior_cut(&posteriors, 0.2), Some(0.5));
        assert_eq!(tail_fdr_posterior_cut(&posteriors, 0.005), None);
    }

    /// **A record among many duplication-shaped neighbours is more likely a duplication than an
    /// identical record alone.** Twenty records with a ratio of 5 sit within 10 kb of each other;
    /// one more with the same ratio sits 5 Mb away; ten thousand real-variant-shaped records fill
    /// the contig around both.
    #[test]
    fn a_dense_window_raises_its_records_probability() {
        let mut ratios = Vec::new();
        let mut positions = Vec::new();
        for i in 0..10_000u64 {
            ratios.push(-10.0);
            positions.push(i * 1_000 + 500);
        }
        for i in 0..20u64 {
            ratios.push(5.0);
            positions.push(100_000 + i * 400);
        }
        ratios.push(5.0);
        positions.push(5_000_123);
        let contigs = vec![0u32; ratios.len()];

        let mut histogram = ParalogLrHistogram::with_defaults();
        for &r in &ratios {
            histogram.push(r);
        }
        let run_wide =
            calibrate_from_the_ratio_histogram(&histogram, 0.01, &CalibrationConfig::default());
        let rate = run_wide.prior.prior_probability;
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let windowed = windowed_verdicts(&ratios, &contigs, &positions, &[], rate, 0.01, &config);
        let dense = windowed.posteriors[10_000];
        let isolated = windowed.posteriors[10_020];
        assert!(
            dense > isolated,
            "dense {dense} should exceed isolated {isolated}"
        );
        assert!(dense > posterior_at(5.0, rate), "dense {dense} vs run-wide");
        assert_eq!(windowed.occupied_bins, 1_000);
    }

    /// **A clean window is pulled towards a clean window's rate, not the run-wide one.** A genome
    /// whose last fifth is a dense duplicated stretch fits a run-wide rate near a fifth; the
    /// typical window is clean, so the rate every window is pulled towards sits far below it, and a
    /// real variant with a moderate ratio in a clean window gets a lower probability than the
    /// run-wide anchor would give it. Inside the duplicated stretch, the records outweigh the pull.
    #[test]
    fn windows_are_pulled_towards_the_typical_window_not_the_run_wide_rate() {
        let mut ratios = Vec::new();
        let mut positions = Vec::new();
        for i in 0..4_000u64 {
            ratios.push(-8.0);
            positions.push(i * 1_000 + 500);
        }
        for i in 0..1_000u64 {
            ratios.push(12.0);
            positions.push(4_000_000 + i * 1_000 + 500);
        }
        let moderate = ratios.len();
        ratios.push(4.5);
        positions.push(2_000_123);
        let contigs = vec![0u32; ratios.len()];

        let run_wide = 0.2;
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let windowed =
            windowed_verdicts(&ratios, &contigs, &positions, &[], run_wide, 0.01, &config);

        // A clean window's first-round rate is about the pull alone, 10 records at 0.2 over its 50
        // records and the 10: about 0.033.
        assert!(
            windowed.pulled_towards < 0.04,
            "the typical window's rate {} should be far below the run-wide {run_wide}",
            windowed.pulled_towards
        );
        // The moderate record's bin is centred on 2,005,000; its window holds records 1,980 to
        // 2,029 and the moderate one.
        let mut in_its_window = ratios[1_980..2_030].to_vec();
        in_its_window.push(4.5);
        let clean_window = local_rate(&in_its_window, run_wide, config.shrink_records);
        assert!(
            windowed.posteriors[moderate] < posterior_at(4.5, clean_window),
            "pulled towards the typical rate {} vs towards the run-wide rate {}",
            windowed.posteriors[moderate],
            posterior_at(4.5, clean_window)
        );
        assert!(windowed.posteriors[4_500] > 0.999_99);
    }

    /// **Where windows are too sparse to move, the anchor stays at the run-wide rate**, so a run
    /// over a few scattered records behaves as it did with the run-wide rate as the anchor.
    #[test]
    fn sparse_windows_keep_the_run_wide_rate_as_their_anchor() {
        let ratios: Vec<f64> = (0..50)
            .map(|i| if i % 2 == 0 { -3.0 } else { 1.0 })
            .collect();
        let positions: Vec<u64> = (0..50u64).map(|i| i * 1_000_000).collect();
        let contigs = vec![0u32; ratios.len()];
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let windowed = windowed_verdicts(&ratios, &contigs, &positions, &[], 0.1, 0.01, &config);
        assert!(
            (windowed.pulled_towards - 0.1).abs() < 0.02,
            "one record a window barely moves its rate: anchor {}",
            windowed.pulled_towards
        );
    }

    /// With nothing scored there is no window to take a median over, and the run-wide rate is the
    /// anchor.
    #[test]
    fn with_no_scored_record_the_anchor_is_the_run_wide_rate() {
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let windowed = windowed_verdicts(&[f64::NAN], &[0], &[10], &[], 0.07, 0.01, &config);
        assert_eq!(windowed.pulled_towards, 0.07);
        assert_eq!(windowed.occupied_bins, 0);
    }

    /// An unscored record carries no probability and is never flagged, and it does not count in
    /// its window.
    #[test]
    fn an_unscored_record_has_no_probability_and_is_not_counted() {
        let config = WindowedPriorConfig {
            window_bases: 50_000,
            shrink_records: 0.0,
        };
        let with = windowed_verdicts(
            &[f64::NAN, 10.0, -10.0],
            &[0, 0, 0],
            &[10, 20, 30],
            &[],
            0.1,
            0.5,
            &config,
        );
        let without = windowed_verdicts(&[10.0, -10.0], &[0, 0], &[20, 30], &[], 0.1, 0.5, &config);
        assert!(with.posteriors[0].is_nan());
        assert!(!with.flags(with.posteriors[0]));
        assert_eq!(with.posteriors[1], without.posteriors[0]);
        assert_eq!(with.posteriors[2], without.posteriors[1]);
    }

    /// A window of zero is the one run-wide rate and asks for no windowed settings; any other
    /// width gets the shipped pull.
    #[test]
    fn a_window_of_zero_is_the_run_wide_rate() {
        assert_eq!(WindowedPriorConfig::for_window(0), None);
        assert_eq!(
            WindowedPriorConfig::for_window(50_000),
            Some(WindowedPriorConfig {
                window_bases: 50_000,
                shrink_records: LOCAL_PRIOR_SHRINK_RECORDS,
            })
        );
    }

    /// **A window stops at its contig's ends, and a contig shorter than a window is one window.**
    /// Twenty records that look duplicated sit at the start of one contig, and one more at the
    /// same coordinates of a second contig that holds nothing else. On its own contig that record
    /// is alone in its window; were the two contigs one, it would share the twenty's window and
    /// get their higher probability. The first record of each contig is at position 0, whose
    /// window has no left half.
    #[test]
    fn a_window_does_not_reach_into_another_contig() {
        let mut ratios = Vec::new();
        let mut positions = Vec::new();
        let mut contigs = Vec::new();
        for i in 0..20u64 {
            ratios.push(5.0);
            positions.push(i * 400);
            contigs.push(0u32);
        }
        ratios.push(5.0);
        positions.push(0);
        contigs.push(1);
        for i in 0..2_000u64 {
            ratios.push(-10.0);
            positions.push(i * 1_000 + 500);
            contigs.push(2);
        }
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let apart = windowed_verdicts(&ratios, &contigs, &positions, &[], 0.03, 0.01, &config);
        let mut joined_contigs = contigs.clone();
        joined_contigs[20] = 0;
        let mut joined_positions = positions.clone();
        joined_positions[20] = 8_100;
        let joined = windowed_verdicts(
            &ratios,
            &joined_contigs,
            &joined_positions,
            &[],
            0.03,
            0.01,
            &config,
        );
        assert!(apart.posteriors.iter().all(|p| p.is_finite()));
        assert!(
            apart.posteriors[20] < apart.posteriors[0],
            "alone on its contig {} against among twenty {}",
            apart.posteriors[20],
            apart.posteriors[0]
        );
        assert!(
            apart.posteriors[20] < joined.posteriors[20],
            "alone {} against sharing the twenty's window {}",
            apart.posteriors[20],
            joined.posteriors[20]
        );
    }

    /// **The order the records arrive in changes nothing**: the same records handed over last to
    /// first get, each, the same probability to the last bit, and the same cut.
    #[test]
    fn the_records_order_does_not_change_a_probability() {
        let mut ratios = Vec::new();
        let mut positions = Vec::new();
        let mut contigs = Vec::new();
        for i in 0..3_000u64 {
            ratios.push(if i % 97 < 6 {
                4.0 + (i % 5) as f64
            } else {
                -8.0 + (i % 7) as f64
            });
            positions.push(i * 613 + 17);
            contigs.push((i / 1_000) as u32);
        }
        let config = WindowedPriorConfig::for_window(50_000).expect("a window above zero");
        let forward = windowed_verdicts(&ratios, &contigs, &positions, &[], 0.03, 0.01, &config);
        let reversed = |values: &[f64]| values.iter().rev().copied().collect::<Vec<_>>();
        let backward = windowed_verdicts(
            &reversed(&ratios),
            &contigs.iter().rev().copied().collect::<Vec<_>>(),
            &positions.iter().rev().copied().collect::<Vec<_>>(),
            &[],
            0.03,
            0.01,
            &config,
        );
        let forward_bits: Vec<u64> = forward.posteriors.iter().map(|p| p.to_bits()).collect();
        let backward_bits: Vec<u64> = backward
            .posteriors
            .iter()
            .rev()
            .map(|p| p.to_bits())
            .collect();
        assert_eq!(forward_bits, backward_bits);
        assert_eq!(
            forward.posterior_cut.map(f64::to_bits),
            backward.posterior_cut.map(f64::to_bits)
        );
    }
}
