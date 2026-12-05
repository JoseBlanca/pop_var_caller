use super::*;
use crate::memory_limit::LimitSource;
use crate::neighbour_evidence::windows::{DEFAULT_MARGIN_DENSITY, MarginThinning};

/// The default window sizes at `budget` bytes, margins thinned to the default density.
fn default_sizes(budget: u64) -> WindowSizes {
    WindowSizes {
        budget_bytes: budget,
        thinning: MarginThinning::parse(DEFAULT_MARGIN_DENSITY).expect("the default parses"),
        ..WindowSizes::default()
    }
}

/// tomato25's chromosome 1, about 90 Mb: longer than any window.
const LONG_CONTIG: u64 = 90_000_000;

fn limit(bytes: u64) -> Option<MemoryLimit> {
    Some(MemoryLimit {
        bytes,
        source: LimitSource::ControlGroupV2,
    })
}

/// **tomato25 at 70 GB, 48 threads**: the budget sets the window. 189,230 walked records (70 GB
/// over 170 bytes a sample for 2,176 samples), 12.26 GB of arrays, 95.4 GB with the slack.
#[test]
fn tomato25_at_70_gb_and_48_threads_expects_about_95_gb() {
    let estimate =
        PeakEstimate::before_any_window(&default_sizes(70_000_000_000), 2_176, 48, LONG_CONTIG);
    assert_eq!(estimate.counted_bytes, 70_000_000_000);
    assert_eq!(estimate.walked_records, 189_230);
    assert_eq!(estimate.walking_threads, 48);
    assert_eq!(estimate.walk_bytes(), 12_262_104_000);
    assert_eq!(estimate.peak_bytes() / 10_000_000, 9_542);
}

/// **The measured replay**, main 126eaf48 (32 templates), mimalloc returning freed memory at once,
/// 48 threads, 65-GB budget, tomato25 chromosome 1 at 40–47 Mb
/// (`refine_walk_memory_32_templates_2026-12-02.md`). Its highest window peaked at 81.6 GB
/// (64.77 GB counted, 132,198 walked records); the window walking most at 81.1 GB (64.09 GB,
/// 162,005). The estimates at those windows, 85.1 and 86.5 GB, are 4% and 7% above; the estimate
/// before calling, 88.6 GB, an upper bound, 9% above. None is below.
#[test]
fn the_estimates_lie_up_to_ten_percent_above_the_measured_peaks() {
    let budget = 65_000_000_000;
    let at_windows = [
        (64_770_000_000, 132_198, 81.59e9),
        (64_090_000_000, 162_005, 81.05e9),
    ];
    for (counted, walked, measured) in at_windows {
        let estimate = PeakEstimate::for_window(counted, walked, 2_176, 48, budget);
        #[allow(clippy::cast_precision_loss)]
        let ratio = estimate.peak_bytes() as f64 / measured;
        assert!((1.0..1.08).contains(&ratio), "{counted}: {ratio}");
    }
    let before = PeakEstimate::before_any_window(&default_sizes(budget), 2_176, 48, LONG_CONTIG);
    #[allow(clippy::cast_precision_loss)]
    let ratio = before.peak_bytes() as f64 / 81.59e9;
    assert!((1.0..1.10).contains(&ratio), "{ratio}");
}

/// **A small cohort's window is set by its length, not the budget**: two samples at the default
/// 32 GB count at most 4 Mb of records at 150 a kb, 0.9 GB, and walk at most 324,500 of them, on two
/// threads however many the run has: 0.9 GB of arrays, 2.06 GB expected in all.
#[test]
fn a_small_cohorts_estimate_is_bounded_by_the_windows_length() {
    let estimate = PeakEstimate::before_any_window(
        &default_sizes(crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES),
        2,
        256,
        LONG_CONTIG,
    );
    assert_eq!(estimate.counted_bytes, 600_000 * 1_500);
    // The core and 50 kb either side at 150 a kb, the 1.9 Mb beyond at 5.
    assert_eq!(estimate.walked_records, 315_000 + 9_500);
    assert_eq!(estimate.walking_threads, 2);
    assert!(estimate.peak_bytes() < 2_100_000_000, "{estimate:?}");
}

/// **A short genome bounds the window too**: a 300-kb contig is the whole window.
#[test]
fn a_short_contig_bounds_the_estimate() {
    let estimate = PeakEstimate::before_any_window(&default_sizes(32_000_000_000), 20, 8, 300_000);
    assert_eq!(estimate.walked_records, 45_000);
    assert_eq!(estimate.counted_bytes, 45_000 * (1_000 + 250 * 20));
}

/// **Unthinned margins are walked in full.**
#[test]
fn unthinned_margins_are_walked_in_full() {
    let sizes = WindowSizes {
        thinning: None,
        ..default_sizes(32_000_000_000)
    };
    let estimate = PeakEstimate::before_any_window(&sizes, 2, 4, LONG_CONTIG);
    assert_eq!(estimate.walked_records, 600_000);
}

/// **Within 85% of the limit the estimate fits; above it the run is warned**, and told the largest
/// budget that would fit.
#[test]
fn above_eighty_five_percent_the_run_is_warned() {
    let budget_at =
        |bytes: u64| PeakEstimate::before_any_window(&default_sizes(bytes), 2_176, 48, LONG_CONTIG);
    let found = check(
        budget_at(70_000_000_000),
        limit(118_000_000_000),
        PeakMoment::BeforeCalling,
        budget_at,
    );
    let PeakCheck::Fits { share } = found else {
        panic!("{found:?}");
    };
    assert!((0.80..0.81).contains(&share), "{share}");

    // 80 GB under the same limit: 109.1 GB expected, 92%, above the warning at 100.3 GB.
    let PeakCheck::NearLimit(near) = check(
        budget_at(80_000_000_000),
        limit(118_000_000_000),
        PeakMoment::BeforeCalling,
        budget_at,
    ) else {
        panic!("109.1 GB is over 85% of 118 GB");
    };
    // 73.6 GB (68.5 GiB) is the largest budget within 100.3 GB, rounded down to a whole gibibyte;
    // at 80 GB, (100.3 / 1.16 − 80) GB over 1.35 kB × 216,262 walked records is 22.1 threads.
    assert_eq!(near.budget_that_fits, Some(68 << 30));
    assert_eq!(near.threads_that_fit, Some(22));
}

/// **No limit read, nothing checked**, whatever the estimate.
#[test]
fn without_a_limit_nothing_is_checked() {
    let budget_at = |bytes: u64| PeakEstimate::for_window(bytes, 1_000_000, 100, 64, bytes);
    let found = check(
        budget_at(u64::MAX / 4),
        None,
        PeakMoment::BeforeCalling,
        budget_at,
    );
    assert_eq!(found, PeakCheck::NoLimit);
}

/// **Where the threads' arrays are most of it, fewer threads are suggested**, and the budget that
/// would fit at this many; the window's warning names the command that resumes the run.
#[test]
fn fewer_threads_are_suggested_where_they_would_fit() {
    // A window of 10 GB counted and 300,000 walked records, 100 samples, 96 threads: 38.9 GB of
    // arrays, 56.7 GB in all, against a 40-GB limit.
    let window =
        |budget: u64| PeakEstimate::for_window(budget / 2, budget * 3 / 200_000, 100, 96, budget);
    let PeakCheck::NearLimit(near) = check(
        window(20_000_000_000),
        limit(40_000_000_000),
        PeakMoment::Window {
            contig: 0,
            position: 1,
        },
        window,
    ) else {
        panic!("56.7 GB is over 34 GB");
    };
    // (34 / 1.16 − 10) GB over 1.35 kB × 300,000 is 47.7 threads.
    assert_eq!(near.threads_that_fit, Some(47));
    let message = near.warning(Some(Path::new("/scratch/pvc_tmp_ab12")));
    for expected in [
        "refinement memory, window from contig 0 position 1: about 52.8 GiB expected",
        "142% of the 37.3 GiB",
        "Within 85% would be --refine-window-bytes",
        "or 47 threads or fewer (--threads)",
        "`pvc resume-calling --scratch-dir /scratch/pvc_tmp_ab12 --refine-window-bytes ",
        "Later windows warn again only where their estimate is higher still.",
    ] {
        assert!(message.contains(expected), "{expected}: {message}");
    }
    assert!(!message.contains("upper bound"), "{message}");
    // The whole line, as the implementation report quotes it.
    assert_eq!(
        message,
        "refinement memory, window from contig 0 position 1: about 52.8 GiB expected at its \
         peak, 142% of the 37.3 GiB this run may use (the memory.max of the control group pvc \
         runs in), above the 85% at which pvc warns; the run goes on. The estimate is 9.3 GiB for \
         a window as --refine-window-bytes counts it (18.6 GiB allowed), 36.2 GiB for 96 threads' \
         working arrays (300,000 walked records at 1,350 bytes each a thread, as measured on 2,176 tomato samples; \
         records with more alleles hold more), and 16% on top for the memory allocator. Within 85% would be --refine-window-bytes 11811160064 (11.0 GiB) \
         or less, or 47 threads or fewer (--threads). If the system kills the run for memory \
         after calling has ended, its scratch directory keeps the calls, and `pvc resume-calling \
         --scratch-dir /scratch/pvc_tmp_ab12 --refine-window-bytes 11811160064` finishes it. \
         Later windows warn again only where their estimate is higher still."
    );
}

/// **The warning before calling**, as a person reads it, at tomato25's 100 GB on a 118-GB unit:
/// it says the estimate is an upper bound, what would fit, and how a killed run is finished.
#[test]
fn the_warning_before_calling_names_the_numbers_and_what_to_change() {
    let budget_at =
        |bytes: u64| PeakEstimate::before_any_window(&default_sizes(bytes), 2_176, 48, LONG_CONTIG);
    let PeakCheck::NearLimit(near) = check(
        budget_at(100_000_000_000),
        limit(118_000_000_000),
        PeakMoment::BeforeCalling,
        budget_at,
    ) else {
        panic!("over");
    };
    assert_eq!(
        near.warning(Some(Path::new("/scratch/pvc_tmp_ab12"))),
        "refinement memory, before calling: about 127.0 GiB expected at its peak, 116% of the \
         109.9 GiB this run may use (the memory.max of the control group pvc runs in), above the \
         85% at which pvc warns; the run goes on. This is an upper bound: no window is planned \
         yet, so each is taken to be as large as --refine-window-bytes and the longest contig \
         allow; each window is estimated again once it is planned. The estimate is 93.1 GiB for a \
         window as --refine-window-bytes counts it (93.1 GiB allowed), 16.3 GiB for 48 threads' \
         working arrays (270,328 walked records at 1,350 bytes each a thread, as measured on 2,176 tomato samples; \
         records with more alleles hold more), and 16% on top for the memory allocator. Within 85% would be --refine-window-bytes 73014444032 (68.0 GiB) \
         or less. If the system kills the run for memory after calling has ended, its scratch \
         directory keeps the calls, and `pvc resume-calling --scratch-dir /scratch/pvc_tmp_ab12 \
         --refine-window-bytes 73014444032` finishes it."
    );
    // With the hidden-duplication filter off there is nothing to resume from.
    assert!(
        near.warning(None)
            .ends_with("so a run the system kills for memory has to be started again."),
        "{}",
        near.warning(None)
    );
}
