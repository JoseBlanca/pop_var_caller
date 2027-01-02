//! Each sample's read depth and GC fraction over the 500-base window centred on a position.
//!
//! One computation with two consumers, both fed by the same accumulator so that they cannot
//! drift apart (spec [`window_coverage.md`](../../../doc/devel/ng/spec/window_coverage.md) §1):
//!
//! - **a per-locus pair** — at every locus the caller writes, each sample's
//!   [`WindowCoverage`] at the locus's first base, handed to the hidden-duplication filter
//!   beside the record;
//! - **a per-sample histogram** — every emitted pair binned by GC and by depth
//!   ([`CoverageByGcHistogram`]), complete when the calling pass ends, from which that filter
//!   fits what one copy's depth looks like in this sample.
//!
//! The pair is the measurement and the histogram is the yardstick; the filter divides one by
//! the other, so both have to be the same quantity measured the same way. Nothing here scores
//! or fits anything.
//!
//! **The sliding window and its histogram fold began as a copy of the deleted caller's**
//! `SlidingWindowCoverageAccumulator`, transcribed with its tests while that caller still existed
//! and could not be edited. That caller is gone, and this module is free to change. Its recorded
//! output still checks the window means: the test module `old_caller_windows.rs` compares 200
//! generated streams against the digests it emitted. Two departures from it are deliberate. A
//! window built from fewer than [`WindowCoverageConfig::min_window_positions`] covered positions
//! reports nothing, where the old accumulator reported a number; and the depth bin width is fitted
//! to each sample rather than configured, so only the windows, not the histograms, are still
//! comparable.
//!
//! **Which way this module depends.** On `locus_generation` and `types`, and on nothing in
//! `run`: the cohort merge calls into this module, never the reverse. [`depth`], the rule that
//! turns a record into covered positions, takes the record's
//! [`LocusSummary`](crate::locus_generation::LocusSummary), which lives beside the record it
//! summarises for that reason. Only `depth`'s tests name a merge type, the merge's `Drawn`, to
//! state each case in the two shapes the merge draws.

mod accumulator;
/// The rule that turns a drawn record into covered positions. Public because the cohort merge's
/// observation cache (`run::cohort_merge::observation_cache`) walks every record through it.
pub mod depth;
mod depth_grid;
pub(crate) use depth_grid::depth_grid_bin_around;
pub mod histogram_line;

#[cfg(test)]
mod old_caller_windows;

pub use accumulator::WindowCoverageAccumulator;

/// Window width in bases — the analysis window and the GC covariate window are the same 500
/// bases, production's `--gc-window-bp` default, inherited rather than re-measured (spec §3.3).
///
/// **The look-ahead a cover has to keep is half of this.** A centre at `p` is complete only
/// once the stream has passed `p + WINDOW_BP / 2`, and the cover that draws each sample forward
/// has to reach that far past a building region or every region's last centres finalise after
/// their builder has run — silently, as an absent sample at exactly the loci nearest each
/// region boundary (spec §3.3, §6 trap 3). Both sites derive their number from here.
pub const WINDOW_BP: u32 = 500;

/// GC bins, uniform over the closed unit interval `[0, 1]` (spec §3.4).
pub const GC_BINS: u32 = 50;

/// Depth bins, before the overflow bin that follows them — **kept at 400, and no longer soft; but
/// what the measurement of 2026-09-07 settled is the scaling, not the count** (spec §3.4).
///
/// Production bins depth at a fixed 0.5× in 2,000 bins to 1,000×, which is 400 kB a sample
/// against a 500 kB per-open-sample budget, and which serves one end of the depth axis at a
/// time. ng bins fewer and scales the width to the sample instead — 50 × 401 × 4 bytes,
/// **80.2 kB a sample**.
///
/// **What the scaling is for, measured**: across ten sample-stores of two species the fitted
/// median window depth spans **3.97 to 246.21 reads a position, 62-fold**. Production's fixed
/// 0.5× bin would put the shallowest of those at its bin 7 and the deepest at bin 492 of 2,000 —
/// seven bins to resolve everything below one sample's single-copy peak, and three quarters of the
/// axis wasted above the other's. Fitting the width puts every median at bin
/// `DEPTH_BINS / DEPTH_RANGE_IN_MEDIANS` — bin 40 of 400 — by construction.
///
/// Nothing measured forces this count either way; what it decides is the 80.2 kB.
pub const DEPTH_BINS: u32 = 400;

/// How many bins the fixed depth grid has, before its overflow bin — the grid every window is
/// folded on as the pass runs, before the depth axis the histogram is handed over on is known
/// (spec §3.4).
///
/// **Why a fixed grid, and not the sample's own axis from the start.** The histogram's depth axis
/// is scaled to the sample's median window depth ([`DEPTH_RANGE_IN_MEDIANS`]), and that median is
/// only known once the pass has seen every window. Until 2026-10-17 the axis was fitted from the
/// first 10,000 windows instead, and a prefix of the run's ground is not the ground: the prefix
/// median came out below the whole run's in eight of ten stores, by 34% at worst, and **a prefix
/// twenty times too shallow loses the coverage model outright**: on a synthetic HG003 input whose
/// first 19 kb were thinned to 5%, 0.949 of the windows fell past the top of the axis and the fit
/// refused the sample. A GIAB run of chromosome 22 alone at 201–223 reads a position was refused
/// the same way, with 0.346 over the top, at all three samples. A prefix ten times too deep
/// is the silent half: on a synthetic HG003 input whose first 19 kb were at ten times the depth
/// of the rest, every one-copy window landed in the axis's first five bins and the fitted scatter
/// sat on the fit's own resolution floor (report `ng_coverage_depth_scale_2026-10-17.md`).
///
/// So every window is folded at once on this grid, whose bins are **equal steps of relative
/// depth** from [`DEPTH_GRID_LOWEST_READS`] to [`DEPTH_GRID_HIGHEST_READS`], and at the end of the
/// pass the grid is re-cut on the sample's own linear axis, fitted from the median over every
/// window. A relative step serves three reads a position and three hundred alike, so no depth
/// needs to be known before the first window arrives.
///
/// **400 bins over four decades is a step of 2.33% of the depth**, against the 2.5% of the median
/// that one bin of the linear axis spans at the median. Re-cutting spreads each grid bin's count
/// over the linear bins it overlaps, which blurs every window by at most one grid step: against a
/// one-copy scatter of 8% at 300 reads a position, the narrowest measured, that widens the scatter
/// by 0.03%.
pub const DEPTH_GRID_BINS: u32 = 400;

/// The lowest mean depth the fixed grid resolves, in reads a position. **One**, because a window's
/// mean is over covered positions only and a covered position has at least one read; nothing a
/// window reports is below it.
pub const DEPTH_GRID_LOWEST_READS: f64 = 1.0;

/// The mean depth at which the fixed grid's overflow bin begins, in reads a position. **Ten times
/// the default depth ceiling** (`run::depth_ceiling::DEFAULT_MAX_READ_GROUP_DEPTH`, 1,000 reads),
/// above which a record is not measured at all, so a default run never reaches it; a window past
/// it lands past the top of every linear axis a median under 1,000 reads can produce, which is
/// where re-cutting puts it.
pub const DEPTH_GRID_HIGHEST_READS: f64 = 10_000.0;

/// How many times the sample's median window depth the regular bins are to span — **kept at ten
/// by measurement 2026-09-07** (spec §3.4).
///
/// Ten leaves room above the single-copy peak for a four-copy carrier and below it for a sample
/// whose median sits above its own mode. **A multiple, not a count**: the width the bins are cut
/// at is this times the sample's median, over [`DEPTH_BINS`].
///
/// **What it is measured against** is the coverage model fit's own rejection guard: the fit
/// refuses a sample outright once more than a fifth of its windows are past the top of the range
/// (`DEFAULT_MAX_OVERFLOW_FRACTION`),
/// because at that point the sample's single-copy peak has itself overflowed and the regular bins
/// hold noise. Worst overflow across ten sample-stores of two species, at each setting tried:
///
/// | range, in medians | worst overflow anywhere | against the fit's guard |
/// |---|---|---|
/// | 2.5 | 1,103 in 10,000 | within a factor of 1.8 |
/// | 5 | 35 in 10,000 | 57 times under |
/// | **10** | **2.6 in 10,000** | **780 times under** |
/// | 20 | none | — |
/// | 40 | none | — |
///
/// At ten, nine of the ten sample-stores overflow nothing at all and the tenth overflows 1,972
/// windows of 7,666,421. **No setting tried made the fit reject a sample**, 2.5 included; ten was
/// kept for the size of its margin, not because a neighbour failed, and 40 is where the settings
/// tried stop rather than where a cost appears. Halving to 5 would double the resolution and cut
/// the margin under the guard thirteenfold, from 780 times under to 57; nothing measured asks for
/// that resolution. That margin was measured while the width was fitted from a prefix of 10,000
/// windows, and the whole of the worst store's overflow came from the prefix and vanished when
/// the width was fitted from every window — which is what the run does since 2026-10-17
/// ([`DEPTH_GRID_BINS`]).
pub const DEPTH_RANGE_IN_MEDIANS: f64 = 10.0;

/// How many covered positions a window must hold before it is allowed to speak. Below this many,
/// the window comes back absent instead.
///
/// A window built from a handful of positions looks exactly as confident as one built from five
/// hundred, and in ng the holes are not scattered: a repeat-tract region that emits no loci, an
/// analysed-region edge, a stretch no read reached.
///
/// **The value is measured, not inherited** — 2026-09-07, over five stores, by
/// `ng_window_coverage_probe --covered-positions-per-window`, which reads the spread off this very
/// accumulator at one instance per candidate floor (spec `window_coverage.md` §3.3). Windows
/// silenced, per 10,000:
///
/// | store | intervals asked for | reads compared with the reference, a position | under 50 | under 100 | under 200 |
/// |---|---|---|---|---|---|
/// | tomato, 6 accessions | 2 × 100 kb | 14.4 | 0.00 | 0.08 | 8.10 |
/// | tomato, 1 accession | 80 × 100 kb | 10.3 | 1.13 | 1.69 | 15.39 |
/// | HG002, GIAB high-confidence | 1,000 × 5.1 kb | 301.4 | 0.06 | 6.68 | 16.18 |
/// | HG002, tandem-repeat tiers | 50,000 × 122 bp | 30.3 | 360.13 | 4,393.07 | 5,848.64 |
/// | HG002, tandem-repeat tiers | 50,000 × 122 bp | 5.1 | 381.69 | 4,432.50 | 5,913.10 |
///
/// **The floor is a rule about how long the run's analysed intervals are, not about how deep the
/// sample is.** The last two rows are the same ground at a sixth of the depth, and the share
/// silenced at 50 barely moves: 360 windows in every 10,000 at 30 reads a position against 382 at
/// 5. Between the third row and the fourth the intervals shorten 42-fold and that share goes from
/// 28 windows of 5,046,746 to 212,850 of 5,910,300 — 6,500 times as many. The reason is
/// arithmetic: an interval shorter than half a window is inside every one of its own windows, so
/// on such a run *every* window holds about as many positions as the interval is long, and the
/// floor is asking how short an interval is too short. Checked against the request rather than the
/// answer: 2.9 in 100 of the tandem-repeat tiers' bases lie in intervals under 50 bases and 42.8
/// in 100 in intervals under 100, against the 3.6 and 43.9 in 100 of windows the floor silences
/// there.
///
/// **50 of 500 stands.** On intervals of 5 kb and longer it silences at most 1 window in 8,850,
/// so it costs nothing in the ordinary case while still refusing the near-empty windows those
/// runs do have — 261 of the one-accession tomato store's windows hold fewer than 10 positions.
/// The next candidate, 100, would silence 44 in 100 windows on short-interval ground, and nothing
/// measured here says such a window is wrong: at 122 positions and 5.1 reads a position it holds
/// about 630 read bases — about five 150-base reads, since the positions share their reads — where
/// spec §4's reason for windowing at all is that a *single* position at 3 reads cannot tell one
/// copy from two. Whether a thin window's copy number
/// is wrong is the hidden-duplication filter's own question and is measured on its branch.
pub const MIN_WINDOW_POSITIONS: u32 = 50;

/// How wide the window is, how many cells the histogram has, and how its depth axis is scaled.
///
/// Production's `CoverageBinScheme`, under the name spec §3.6 gives it, with three of ng's own
/// additions in place of production's fixed depth bin width: a floor under how thin a window may
/// be, and how far past the sample's median the regular bins are to reach. Every field must be positive; [`assert_valid`] asserts
/// that in both debug and release rather than silently using a scheme the caller never chose.
///
/// **The width of a depth bin is not here, because it is not configuration.** It is fitted from
/// each sample's own depth as the pass runs (spec §3.4), so it arrives on the finished histogram
/// and nowhere else.
///
/// **There is no `Default`**: every field here changes what is measured, so whoever builds an
/// accumulator names the configuration it wants. What `pvc` measures with is
/// [`SHIPPED`](Self::SHIPPED), built from the constants above.
///
/// **The constants are not all of the same kind.** [`WINDOW_BP`] and [`GC_BINS`] are
/// production's, inherited and not re-argued here. [`MIN_WINDOW_POSITIONS`], [`DEPTH_BINS`] and
/// [`DEPTH_RANGE_IN_MEDIANS`] are ng's own, and each was measured on real stores in September
/// 2026 and kept: a reader who finds a run's behaviour turning on one of
/// them will find, beside that constant, what the alternatives were measured to cost.
///
/// [`assert_valid`]: WindowCoverageConfig::assert_valid
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowCoverageConfig {
    /// Window width in bases. The window centred on `p` spans the covered positions in
    /// `[p − window_bp / 2, p + window_bp / 2]`. Settled at [`WINDOW_BP`].
    pub window_bp: u32,
    /// Number of GC bins, uniform over the closed unit interval `[0, 1]`. Settled at
    /// [`GC_BINS`].
    pub gc_bins: u32,
    /// Number of regular depth bins; one overflow bin follows them. [`DEPTH_BINS`] in a run —
    /// measured, and its doc comment carries what the count decides.
    pub depth_bins: u32,
    /// How many times the sample's fitted median the regular bins span.
    /// [`DEPTH_RANGE_IN_MEDIANS`] in a run — measured, and its doc comment carries what each
    /// setting overflows.
    pub depth_range_in_medians: f64,
    /// Fewest covered positions a window may be built from and still report a number; below
    /// this it comes back absent. [`MIN_WINDOW_POSITIONS`] in a run — measured, and its doc
    /// comment carries what each setting costs (spec §3.3).
    ///
    /// **This is ng's one departure from production's window**, which lets a single covered
    /// position emit a window over itself alone.
    pub min_window_positions: u32,
}

impl WindowCoverageConfig {
    /// **What `pvc` measures with**: a calling run, in the merge's observation cache, and
    /// `generate-psps`, for the sample's segment summary. One value, so that the two histograms of
    /// a sample are the same.
    pub const SHIPPED: Self = Self {
        window_bp: WINDOW_BP,
        gc_bins: GC_BINS,
        depth_bins: DEPTH_BINS,
        depth_range_in_medians: DEPTH_RANGE_IN_MEDIANS,
        min_window_positions: MIN_WINDOW_POSITIONS,
    };

    /// Panic (in both debug and release) if any field is non-positive, or
    /// `depth_range_in_medians` is not finite. The configuration is chosen by the run, not by
    /// the data, so a bad one is a programmer error and fails loudly rather than quietly
    /// substituting another.
    ///
    /// **The `NaN` case is the one worth naming.** `depth_range_in_medians` is the only float
    /// here, and a `NaN` one makes the fitted depth bin width `NaN` — which is exactly the value
    /// the fit reads as "this sample cannot be scaled", so a misconfigured run would cost every
    /// sample its histogram and say nothing.
    ///
    /// The boundary that supplies the configuration is the merge's observation cache, which
    /// builds one accumulator per sample.
    pub(crate) fn assert_valid(&self) {
        assert!(self.window_bp >= 1, "window_bp must be >= 1");
        assert!(self.gc_bins >= 1, "gc_bins must be >= 1");
        assert!(self.depth_bins >= 1, "depth_bins must be >= 1");
        assert!(
            self.depth_range_in_medians.is_finite() && self.depth_range_in_medians > 0.0,
            "depth_range_in_medians must be finite and > 0, got {}",
            self.depth_range_in_medians,
        );
        assert!(
            self.min_window_positions >= 1,
            "min_window_positions must be >= 1",
        );
        // The widest a window ever gets is its own centre plus half a window either side, so a
        // floor above that many bases can never be met and every window of every sample would
        // come back absent — silently, which is the one thing this configuration's docs say it
        // will not do.
        let widest_window_in_bases = 2 * u64::from(self.window_bp / 2) + 1;
        assert!(
            u64::from(self.min_window_positions) <= widest_window_in_bases,
            "min_window_positions {} is more positions than a {}-base window can hold ({}), so \
             every window would be absent",
            self.min_window_positions,
            self.window_bp,
            widest_window_in_bases,
        );
    }

    /// The GC bin a window of GC fraction `gc_fraction` (in `[0, 1]`) lands in. GC saturates
    /// into the last bin at 1.0.
    fn gc_bin(&self, gc_fraction: f64) -> usize {
        let gc_bins = self.gc_bins as usize;
        ((gc_fraction * gc_bins as f64) as usize).min(gc_bins - 1)
    }
}

/// One sample's window at one position: the mean read depth and the GC fraction over the
/// covered positions of the window centred there.
///
/// **Which position it belongs to is not in here.** The accumulator hands the pair back
/// beside its centre ([`WindowCoverageAccumulator::pop_ready`]), and the cache keys it by
/// that centre — spec §3.5's shape, so that a locus can carry one pair per sample without
/// repeating a coordinate every consumer already knows.
///
/// **Both fields are `NaN` where the sample has no usable window there** — a value, not an
/// error, built and tested through [`absent`](Self::absent) and `is_absent`
/// so that the two numbers can only go missing together: a half-absent pair would divide a real
/// depth by a missing yardstick. [`PartialEq`] compares bit patterns for that reason — a derived
/// one would make an absent window unequal to itself and break every comparison of two runs.
/// Production's `LocusWindowCoverage`
/// ([`types.rs:233`](../../../src/var_calling/types.rs)) compares the same way and for the
/// same reason, and withholds `Eq`/`Hash` as this does: bitwise equality separates `+0.0` from
/// `-0.0`, which is right for comparing two runs and wrong for a lookup key.
#[derive(Debug, Clone, Copy)]
pub struct WindowCoverage {
    /// Fraction of the window's covered positions whose reference base is `G` or `C`.
    pub gc_fraction: f32,
    /// Mean read depth over the window's covered positions.
    pub mean_depth: f32,
}

impl WindowCoverage {
    /// The value for a position where the sample has no usable window: no covered record
    /// there, or a window under the configured floor.
    ///
    /// **Both numbers go absent together**, which is why this is built here rather than written
    /// as a pair of `f32::NAN`s at each site that needs one.
    #[must_use]
    pub fn absent() -> Self {
        Self {
            gc_fraction: f32::NAN,
            mean_depth: f32::NAN,
        }
    }

    #[cfg(test)]
    /// Whether either number is missing.
    ///
    /// **Ask this rather than comparing against [`absent`](Self::absent).** Equality here is
    /// bitwise, which is what comparing two runs needs and what asking "is this missing" does
    /// not: a `NaN` that arrived through a codec or an `f64` round trip carries a different
    /// payload and compares unequal, while this accepts it.
    ///
    /// **Fail-closed on either field.** The two numbers are meant to go missing together, and
    /// the accumulator only ever produces them that way; but both fields are `pub`, so a depth
    /// without the GC fraction that says what depth to expect there is representable, and it is
    /// not a usable measurement. Answering "absent" for it is the safe half of the answer — and
    /// this is a question, so it reports rather than panicking.
    #[must_use]
    pub fn is_absent(self) -> bool {
        self.mean_depth.is_nan() || self.gc_fraction.is_nan()
    }
}

impl PartialEq for WindowCoverage {
    fn eq(&self, other: &Self) -> bool {
        let Self {
            gc_fraction,
            mean_depth,
        } = self;
        gc_fraction.to_bits() == other.gc_fraction.to_bits()
            && mean_depth.to_bits() == other.mean_depth.to_bits()
    }
}

/// What a sample's pass produced: its histogram, or the reason there is none.
///
/// **Three silences, and they are three different reports.** A sample that reached no covered
/// position at all says the pass covered nothing of it. A sample whose every window was refused
/// says [`WindowCoverageConfig::min_window_positions`] is set above what this sample's coverage
/// can reach — a reading on the floor rather than a fault, and the likely case at one
/// low-coverage sample, which is the hardest input this caller commits to. A sample whose
/// windows reported no positive median depth says the depths arriving from upstream are zero,
/// which is a fault. Collapsing the three would throw away the only place the difference is
/// visible.
#[derive(Debug, Clone, PartialEq)]
pub enum SampleHistogram {
    /// The sample's histogram, cut on a depth axis fitted from its own depth.
    Fitted(CoverageByGcHistogram),
    /// No window was finalised: the pass reached no covered position for this sample.
    NoWindowFinalised,
    /// Every window this sample finalised held fewer than
    /// [`WindowCoverageConfig::min_window_positions`] covered positions, so all of them were
    /// refused and none could train a yardstick.
    EveryWindowUnderTheFloor,
    /// The windows the depth axis would have been fitted from had no positive median depth, so
    /// there is no width to cut bins at. **No sample's reads produce it since 2026-10-08**: a
    /// position at depth 0 is no covered position, so every window's mean is positive. Kept so
    /// the fit still refuses a zero width rather than cutting bins at one.
    MedianDepthNotPositive,
}

impl SampleHistogram {
    #[cfg(test)]
    /// The histogram, or `None` for a sample that has none — for a caller that does not act on
    /// which silence it was.
    #[must_use]
    pub fn fitted(self) -> Option<CoverageByGcHistogram> {
        match self {
            Self::Fitted(histogram) => Some(histogram),
            Self::NoWindowFinalised
            | Self::EveryWindowUnderTheFloor
            | Self::MedianDepthNotPositive => None,
        }
    }
}

/// One sample's finished coverage-by-GC histogram: a row-major `[gc_bin][depth_bin]` count
/// matrix over every window the sample finalised, plus the bin scheme needed to read a cell.
///
/// These are sufficient statistics, not a fitted model — the curve and the single-copy scale
/// are the filter's own work. **The four scheme fields are how a consumer turns a cell index
/// back into a depth**, so they are not decoration: a `depth_bin_width` that does not match the
/// one the cells were cut with makes every fitted single-copy depth wrong by a constant factor,
/// with nothing to signal it.
///
/// **Production's shape with two fields dropped** (spec §7): `n_skipped_tiles`, which the
/// sliding model can only ever report as zero, and `callable_positions`, which is the same
/// counter as `windows_folded` here — production reads it in one place,
/// `var_calling::diversity`, as the denominator of a cohort diversity estimate, a number ng
/// obtains elsewhere. Neither is read by the coverage model fit.
#[derive(Debug, Clone, PartialEq)]
pub struct CoverageByGcHistogram {
    /// Window width in bases — the GC covariate window, equal to the analysis window.
    pub window_bp: u32,
    /// Number of GC bins, uniform over `[0, 1]`: a window of GC fraction `g` lands in bin
    /// `min(floor(g * gc_bins), gc_bins - 1)`.
    pub gc_bins: u32,
    /// Width of one depth bin, in mean-depth units — **fitted to this sample, not configured**.
    /// It is the sample's median window depth times `depth_range_in_medians`, over `depth_bins`,
    /// so the regular bins span ten times the median. Always finite and greater than zero: a
    /// sample whose median came out zero or worse has no histogram at all.
    pub depth_bin_width: f64,
    /// Number of regular depth bins. One overflow bin — for a mean depth at or above
    /// `depth_bins * depth_bin_width` — follows them, so each GC row holds `depth_bins + 1`
    /// cells.
    pub depth_bins: u32,
    /// How many windows were folded in. Every covered position finalises exactly one window,
    /// but a window under the configured floor comes back absent and trains no yardstick, so
    /// this counts the sample's covered positions **minus** the ones whose window was too
    /// sparse to speak.
    pub windows_folded: u64,
    /// How many windows the floor silenced — the difference between this sample's covered
    /// positions and [`windows_folded`](Self::windows_folded).
    ///
    /// **What it is for.** A histogram alone cannot tell a thinly covered sample from one whose
    /// windows were mostly refused, and a yardstick fitted from a tenth of a sample's positions
    /// is one to trust less. Nothing downstream can recover the number: an absent window leaves
    /// no trace in any cell, by design.
    pub windows_under_the_floor: u64,
    /// The depth summed over every position the sample reported, each once.
    pub depth_summed: u64,
    /// The rises in depth from each position to the next, summed: about one per read start.
    /// With [`depth_summed`](Self::depth_summed) it gives the mean read span
    /// ([`mean_read_span`](Self::mean_read_span)), which sets how noisy a window's mean depth is.
    pub depth_rises: u64,
    /// Row-major `[gc_bin][depth_bin]` counts. Length is exactly `gc_bins * (depth_bins + 1)`.
    ///
    /// **A cell saturates at `u32::MAX` rather than wrapping.** One window is folded per
    /// covered position, so a cell can only reach that on a reference above about 4.3 Gbp —
    /// larger than tomato or human, not larger than the plant genomes this caller is meant to
    /// take. A saturated cell under-reports; a wrapped one would report a near-empty cell
    /// where the single-copy peak is, and the filter's fit anchors on exactly that mode.
    pub counts: Vec<u32>,
}

impl CoverageByGcHistogram {
    /// **The mean number of positions one read covers**, as the depth summed over the rises in
    /// depth — `None` when no depth rose at all.
    ///
    /// Each read adds one to the depth over its span, so the depth summed is the read bases, and
    /// it rises by one where the read starts. Where a read ends at the step another starts the
    /// rise is lost, so at high depth the span comes out long: at 300 reads a position and
    /// 150-base reads about two reads start and two end at every step. That error never matters
    /// where it occurs, because the window noise the span sets is then a thousandth of the
    /// copy-number scatter (`paralog::coverage_model`'s `fit_sigma0`).
    #[must_use]
    pub fn mean_read_span(&self) -> Option<f64> {
        (self.depth_rises > 0).then(|| self.depth_summed as f64 / self.depth_rises as f64)
    }
}
