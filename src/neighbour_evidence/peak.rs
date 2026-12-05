//! **How much memory refinement is expected to hold at its peak, and whether this run may hold
//! it** (`doc/devel/ng/spec/neighbour_evidence_pass.md` §6, memory).
//!
//! The window budget (`--refine-window-bytes`) counts what a window holds for every sample at every
//! record. The process holds more than that count, in two parts the budget leaves out on purpose
//! (`doc/devel/reports/implementations/refine_memory_overhead_2026-11-25.md`):
//!
//! - **the walks' working arrays, one set a thread**: about [`WALK_BYTES_A_RECORD_A_THREAD`] for
//!   every record the window walks. Counting them in the budget would make the windows, and so the
//!   output, depend on the thread count (§2.3);
//! - **the allocator's slack**: memory freed and not yet given back to the system, about
//!   [`ALLOCATOR_SLACK`] of what the program holds.
//!
//! So the expected peak is
//!
//! ```text
//! peak = (counted + 1.35 kB × walking threads × walked records) × (1 + 0.16)
//! ```
//!
//! where *walking threads* is the run's threads or its samples, whichever is fewer, since a thread
//! walks one sample at a time. It is estimated twice:
//!
//! - **before calling starts** ([`PeakEstimate::before_any_window`]), from the budget, the samples,
//!   the threads and the longest contig, so that a run likely not to fit is warned of before
//!   hours of calling. *counted* is the budget, or what a window of the longest contig could hold at
//!   [`RECORDS_A_KB_CEILING`] if that is less; *walked records* is what a window counted at the
//!   budget walks at [`COUNTED_BYTES_A_SAMPLE_WALKED_RECORD`], or what such a window could walk,
//!   if less. Both are upper bounds where the cohort is small and the window is set by its length;
//! - **at every window** ([`PeakEstimate::for_window`]), from what the budget counted for it and the
//!   records it walks, both known exactly once it is planned.
//!
//! **A run warns when the estimate is above [`WARN_SHARE`] of the memory it may use** (the smaller
//! of the machine's memory and its control group's limit, [`crate::memory_limit`]), and never
//! stops for it (owner, 2026-11-26): the estimate is approximate, and a stop at a window would come
//! after what may be days of calling. A run the system kills for memory after calling has ended
//! leaves its scratch directory, with the resume point, behind, and `pvc resume-calling` with a
//! smaller `--refine-window-bytes` finishes it; the warning says so, with the budget to give. The
//! constants were measured on Linux on a drawn cohort of 300 samples at up to 6 threads and on
//! 2,176 tomato samples at 48 threads; see each one.

use std::path::{Path, PathBuf};

use crate::memory_limit::MemoryLimit;
use crate::neighbour_evidence::windows::{NEAR_MARGIN_BASES, WindowSizes};
use crate::progress_text::with_thousands;

/// **The walks' working arrays, bytes a walked record a thread**: the templates' allele shares, the
/// sample's likelihoods, posteriors and drawn paths. *Measured* 2026-12-02 at 1.32 to 1.39 kB on
/// tomato25's spill (2,176 samples, chromosome 1 at 44.0–45.5 Mb, 500-kb cores, mimalloc), as what
/// the program held beyond the budget's count at 48 threads less the same at 24, over 24 threads
/// and the window's walked records (`refine_walk_memory_32_templates_2026-12-02.md`). It grew from
/// 0.86 kB there with 16 templates, the count before 2026-12-02; the drawn cohort of the memory
/// probe, at 2.8 alleles a record, gave 1.05 kB with 16 and about 1.63 kB with 32
/// (`refine_memory_overhead_2026-11-25.md` §3), so a cohort with more alleles a record holds more.
/// It grows with the alleles a record carries, about 264 bytes an allele (the shares of 32 templates
/// and the background, `f64`).
///
/// **One number, not scaled by the alleles of the window's records**, because the estimate has
/// only one calibration point it can trust: tomato25's records, whose mean allele count was not
/// measured, so neither a fixed part nor a part an allele can be fitted from them. On the drawn
/// cohort the walk term is therefore about 17% low (1.63 kB against 1,350), and on a cohort
/// with more alleles a record lower still; the warning text says what the figure was measured on.
/// The estimate only decides whether a run is warned, never a budget or anything written.
pub const WALK_BYTES_A_RECORD_A_THREAD: u64 = 1_350;

/// **What the budget counts, bytes a sample a walked record**, at a window filled to the budget
/// with thinned margins: 2,314 MB for 45,600 walked records of 300 samples on the drawn cohort
/// (169 bytes); at most 216 on tomato25's highest window (80 GB or less for about 170,000 walked
/// records of 2,176 samples). The lower figure gives more walked records for the same budget, so
/// the estimate before calling errs high.
pub const COUNTED_BYTES_A_SAMPLE_WALKED_RECORD: u64 = 170;

/// **What the budget counts, bytes a sample a record held**, for the estimate before calling of a
/// window whose length, not the budget, sets it: about 240 *measured* on 400 tomato samples (pass
/// spec §6), rounded up.
pub const HELD_BYTES_A_SAMPLE_RECORD: u64 = 250;

/// **What a record costs whatever the cohort**: its position, its line's own columns, its place.
/// *Not measured*: an allowance, so that the estimate before calling of a two-sample window is
/// not near zero. At 600,000 records it is 0.6 GB.
pub const HELD_BYTES_A_RECORD: u64 = 1_000;

/// **The densest records a kb the estimate before calling assumes**, where the window's length
/// sets its size: the drawn cohort's 150. tomato25's densest stretch holds about 90.
pub const RECORDS_A_KB_CEILING: u64 = 150;

/// **The allocator's slack, a share of what the program holds**: 16%, what tomato25's highest
/// window showed (103.0 GB measured against about 89 GB held, glibc, 48 threads), in the middle of
/// what mimalloc, pvc's allocator, held on the drawn cohort at its default settings (12 to 25%,
/// Linux, 1 to 6 threads). With mimalloc returning freed memory at once (`purge_delay` 0), as pvc
/// runs it, it was 6 to 7% there, and 8 to 13% on tomato25's windows at 48 threads (2026-12-02,
/// `refine_walk_memory_32_templates_2026-12-02.md`), so 16% errs high.
pub const ALLOCATOR_SLACK: f64 = 0.16;

/// **The share of the memory limit above which the run warns**: 85% (owner, 2026-11-26). The
/// estimate is the middle of what was measured; the peaks measured lay up to 8% above it (the
/// slack's spread, 12 to 25% around 16%) and the rest of what the program holds within 5% of the
/// count either way. An estimate at 85% leaves about 18% (1 / 0.85) for that spread, so a run
/// that is not warned of is very unlikely to be killed; one that is may still fit.
pub const WARN_SHARE: f64 = 0.85;

/// **The expected peak of refinement**, and the parts it is made of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PeakEstimate {
    /// What the window budget counts for the window: its plan's count, or, before any window is
    /// planned, the most a window can count.
    pub counted_bytes: u64,
    /// The records the window walks, or before any window is planned, the most it may walk.
    pub walked_records: u64,
    /// The threads walking at once: the run's threads, or its samples if fewer.
    pub walking_threads: u64,
    /// `--refine-window-bytes`.
    pub budget_bytes: u64,
}

impl PeakEstimate {
    /// **Before any window is planned**: the most the run's windows may count and walk, from the
    /// window sizes, the samples, the threads and the longest contig.
    #[must_use]
    pub fn before_any_window(
        sizes: &WindowSizes,
        samples: usize,
        threads: usize,
        longest_contig: u64,
    ) -> Self {
        let samples = samples as u64;
        let span = (sizes.core_bases + 2 * sizes.margin_bases).min(longest_contig);
        // Every record within the core and the near margins is walked; beyond, at most the
        // thinning's records a kb, if it is denser than the records.
        let walked_by_length = match sizes.thinning {
            Some(thinning) => {
                let near = (sizes.core_bases + 2 * NEAR_MARGIN_BASES).min(span);
                let far_density = (u64::from(thinning.thousandths_per_kb.get()))
                    .min(RECORDS_A_KB_CEILING * 1_000);
                near * RECORDS_A_KB_CEILING / 1_000 + (span - near) * far_density / 1_000_000
            }
            None => span * RECORDS_A_KB_CEILING / 1_000,
        };
        let walked_by_budget =
            sizes.budget_bytes / (COUNTED_BYTES_A_SAMPLE_WALKED_RECORD * samples.max(1));
        let held_by_length = span * RECORDS_A_KB_CEILING / 1_000
            * (HELD_BYTES_A_RECORD + HELD_BYTES_A_SAMPLE_RECORD * samples);
        Self {
            counted_bytes: sizes.budget_bytes.min(held_by_length),
            walked_records: walked_by_budget.min(walked_by_length),
            walking_threads: (threads as u64).min(samples).max(1),
            budget_bytes: sizes.budget_bytes,
        }
    }

    /// **For a planned window**: what the budget counted for it, and the records its walks read.
    #[must_use]
    pub fn for_window(
        counted_bytes: u64,
        walked_records: u64,
        samples: usize,
        threads: usize,
        budget_bytes: u64,
    ) -> Self {
        Self {
            counted_bytes,
            walked_records,
            walking_threads: (threads as u64).min(samples as u64).max(1),
            budget_bytes,
        }
    }

    /// The walks' working arrays, every walking thread's.
    #[must_use]
    pub fn walk_bytes(&self) -> u64 {
        WALK_BYTES_A_RECORD_A_THREAD * self.walking_threads * self.walked_records
    }

    /// **The expected peak**: what the budget counts and the walks' arrays, with the allocator's
    /// slack on top.
    #[must_use]
    pub fn peak_bytes(&self) -> u64 {
        // A size to compare, to the byte: the rounding of a float is far below its precision.
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let peak =
            ((self.counted_bytes + self.walk_bytes()) as f64 * (1.0 + ALLOCATOR_SLACK)) as u64;
        peak
    }

    /// **The parts, for a person**: `65.2 GiB for a window, 8.9 GiB for 48 threads' working arrays
    /// (189,230 walked records), 16% for the allocator`.
    #[must_use]
    pub fn parts_in_words(&self) -> String {
        format!(
            "{} for a window as --refine-window-bytes counts it ({} allowed), {} for {} \
             thread{}' working arrays ({} walked records at {} bytes each a thread, as measured \
             on 2,176 tomato samples; records with more alleles hold more), and {:.0}% on top for \
             the memory allocator",
            gb(self.counted_bytes),
            gb(self.budget_bytes),
            gb(self.walk_bytes()),
            self.walking_threads,
            if self.walking_threads == 1 { "" } else { "s" },
            with_thousands(self.walked_records),
            with_thousands(WALK_BYTES_A_RECORD_A_THREAD),
            ALLOCATOR_SLACK * 100.0
        )
    }
}

/// **What the memory check is given**: the limit, if it could be read, and the scratch directory a
/// run killed for memory could be resumed from. The default checks nothing: a decision made outside
/// a command, such as a test's, carries no limit.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MemoryWatch {
    /// The memory this process may use; `None` where it could not be read.
    pub limit: Option<MemoryLimit>,
    /// **The run's scratch directory**, where it keeps one: with the hidden-duplication filter on,
    /// calling parks its records there and writes the resume point there once it ends, so a run
    /// killed during refinement can be finished from it. `None` with the filter off, where
    /// refinement runs while calling still runs and nothing is kept.
    pub scratch_dir: Option<PathBuf>,
}

/// **When the estimate was made**: before calling, or at a window about to be solved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PeakMoment {
    /// Before any window is planned, from the budget, samples, threads and longest contig.
    BeforeCalling,
    /// At a planned window: its contig, counted from 0 in the header's order, and its core's first
    /// position.
    Window { contig: u32, position: u64 },
}

/// **Refinement is expected to need more of the memory limit than [`WARN_SHARE`]**: the estimate,
/// the limit, when it was made, and what would bring it within the share. The run goes on;
/// [`Self::warning`] is what it logs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PeakNearLimit {
    pub estimate: PeakEstimate,
    pub limit: MemoryLimit,
    pub moment: PeakMoment,
    /// The largest `--refine-window-bytes` the estimate fits within [`WARN_SHARE`] of the limit at
    /// this run's threads; `None` where the threads' arrays alone do not fit.
    pub budget_that_fits: Option<u64>,
    /// The most threads that fit at this budget, where fewer than the run's but at least one.
    pub threads_that_fit: Option<u64>,
}

impl PeakNearLimit {
    /// **The warning a run logs**, naming the estimate, its parts, the limit, what would fit, and,
    /// where the run keeps a scratch directory (`scratch_dir`), the command that finishes a run
    /// the system killed for memory.
    #[must_use]
    pub fn warning(&self, scratch_dir: Option<&Path>) -> String {
        let peak = self.estimate.peak_bytes();
        let (when, bound) = match self.moment {
            PeakMoment::BeforeCalling => (
                "before calling".to_owned(),
                " This is an upper bound: no window is planned yet, so each is taken to be as \
                 large as --refine-window-bytes and the longest contig allow; each window is \
                 estimated again once it is planned."
                    .to_owned(),
            ),
            PeakMoment::Window { contig, position } => (
                format!("window from contig {contig} position {position}"),
                String::new(),
            ),
        };
        let mut text = format!(
            "refinement memory, {when}: about {} expected at its peak, {:.0}% of the {} this run \
             may use ({}), above the {:.0}% at which pvc warns; the run goes on.{bound} The \
             estimate is {}.",
            gb(peak),
            share(peak, self.limit.bytes) * 100.0,
            gb(self.limit.bytes),
            self.limit.source,
            WARN_SHARE * 100.0,
            self.estimate.parts_in_words()
        );
        let mut remedies = Vec::new();
        if let Some(budget) = self.budget_that_fits {
            remedies.push(format!(
                "--refine-window-bytes {budget} ({}) or less",
                gb(budget)
            ));
        }
        if let Some(threads) = self.threads_that_fit {
            remedies.push(format!("{threads} threads or fewer (--threads)"));
        }
        if !remedies.is_empty() {
            text.push_str(&format!(
                " Within {:.0}% would be {}.",
                WARN_SHARE * 100.0,
                remedies.join(", or ")
            ));
        }
        let smaller = match (self.budget_that_fits, self.threads_that_fit) {
            (Some(budget), _) => format!("--refine-window-bytes {budget}"),
            (None, Some(threads)) => format!("--threads {threads}"),
            (None, None) => "--refine-window-bytes <a smaller budget>".to_owned(),
        };
        match scratch_dir {
            Some(directory) => text.push_str(&format!(
                " If the system kills the run for memory after calling has ended, its scratch \
                 directory keeps the calls, and `pvc resume-calling --scratch-dir {} {smaller}` \
                 finishes it.",
                directory.display()
            )),
            None => text.push_str(
                " This run keeps no scratch directory to resume from (the hidden-duplication \
                 filter is off), so a run the system kills for memory has to be started again.",
            ),
        }
        if matches!(self.moment, PeakMoment::Window { .. }) {
            text.push_str(" Later windows warn again only where their estimate is higher still.");
        }
        text
    }
}

/// **What the check found.** The run goes on whatever it found.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PeakCheck {
    /// The limit could not be read: nothing to check against.
    NoLimit,
    /// The estimate is within [`WARN_SHARE`] of the limit; `share` is its share of the limit.
    Fits { share: f64 },
    /// Above it: the run warns.
    NearLimit(PeakNearLimit),
}

/// **Checks an estimate against the limit**: whether it fits within [`WARN_SHARE`] of it, and if
/// not, what would.
///
/// `budget_at` gives the estimate the run would make with another budget, at the same threads;
/// it finds the budget to suggest.
#[must_use]
pub fn check(
    estimate: PeakEstimate,
    limit: Option<MemoryLimit>,
    moment: PeakMoment,
    budget_at: impl Fn(u64) -> PeakEstimate,
) -> PeakCheck {
    let Some(limit) = limit else {
        return PeakCheck::NoLimit;
    };
    let peak = estimate.peak_bytes();
    if !above_the_warning(peak, limit.bytes) {
        return PeakCheck::Fits {
            share: share(peak, limit.bytes),
        };
    }
    PeakCheck::NearLimit(PeakNearLimit {
        estimate,
        limit,
        moment,
        budget_that_fits: largest_budget_that_fits(estimate.budget_bytes, limit.bytes, budget_at),
        threads_that_fit: threads_that_fit(estimate, limit.bytes),
    })
}

/// Whether `peak` is above [`WARN_SHARE`] of `limit`.
fn above_the_warning(peak: u64, limit: u64) -> bool {
    share(peak, limit) > WARN_SHARE
}

/// `part` as a share of `whole`.
#[allow(clippy::cast_precision_loss)]
fn share(part: u64, whole: u64) -> f64 {
    part as f64 / whole.max(1) as f64
}

/// **The largest budget whose estimate is within the warning share**, rounded down to a whole
/// gibibyte (to 100 MiB below one gibibyte), found by halving: the estimate does not fall as the budget
/// grows. `None` where even a budget of nothing is over it.
fn largest_budget_that_fits(
    budget: u64,
    limit: u64,
    budget_at: impl Fn(u64) -> PeakEstimate,
) -> Option<u64> {
    let fits = |bytes: u64| !above_the_warning(budget_at(bytes).peak_bytes(), limit);
    if !fits(0) {
        return None;
    }
    let (mut low, mut high) = (0, budget);
    while high - low > 1 {
        let middle = low + (high - low) / 2;
        if fits(middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    let step = if low >= 1 << 30 { 1 << 30 } else { 100 << 20 };
    let rounded = low / step * step;
    (rounded > 0).then_some(rounded)
}

/// **The most threads that fit at this budget**, where that is fewer than the run walks with and
/// at least one.
fn threads_that_fit(estimate: PeakEstimate, limit: u64) -> Option<u64> {
    let fits = |threads: u64| {
        !above_the_warning(
            PeakEstimate {
                walking_threads: threads,
                ..estimate
            }
            .peak_bytes(),
            limit,
        )
    };
    (1..estimate.walking_threads)
        .rev()
        .find(|&threads| fits(threads))
}

/// Bytes as a person reads them here, in the binary units every log line uses: `85.9 GiB`.
fn gb(bytes: u64) -> String {
    crate::progress_text::size_in_bytes(bytes)
}

/// **The line a run logs for an estimate within [`WARN_SHARE`]**, or whose limit could not be
/// read. An estimate above it is logged with [`PeakNearLimit::warning`] instead.
#[must_use]
pub fn fits_in_words(
    estimate: &PeakEstimate,
    found: &PeakCheck,
    limit: Option<MemoryLimit>,
) -> String {
    let peak = gb(estimate.peak_bytes());
    match (found, limit) {
        (PeakCheck::Fits { share }, Some(limit)) => format!(
            "about {peak} at its peak, {:.0}% of the {} this run may use ({}); {}",
            share * 100.0,
            gb(limit.bytes),
            limit.source,
            estimate.parts_in_words()
        ),
        (PeakCheck::NearLimit(near), _) => format!(
            "about {peak} at its peak, above {:.0}% of the {} this run may use ({}); {}",
            WARN_SHARE * 100.0,
            gb(near.limit.bytes),
            near.limit.source,
            estimate.parts_in_words()
        ),
        _ => format!(
            "about {peak} at its peak, not checked: the memory this run may use could not be \
             read; {}",
            estimate.parts_in_words()
        ),
    }
}

#[cfg(test)]
mod tests;
