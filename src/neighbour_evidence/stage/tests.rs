use super::*;
use crate::neighbour_evidence::test_cohort::{CohortShape, test_cohort};
use crate::types::{GenomePosition, Position};

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("a ploidy")
}

/// **On, the pass runs wherever it can — a diploid cohort of two or more samples, however
/// inbred; off, never** — and every decision says why (§5).
#[test]
fn the_switch_and_the_cohort_decide() {
    let inbred = [0.9; 12];
    let decision = decide(NeighbourEvidenceSwitch::On, &inbred, diploid());
    assert!(decision.ran);
    assert_eq!(
        decision.why,
        "switched on; 12 samples, median inbreeding 0.90"
    );
    assert!(decide(NeighbourEvidenceSwitch::On, &[0.1; 3], diploid()).ran);
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.9], diploid());
    assert!(!decision.ran);
    assert_eq!(decision.why, "one sample: no other sample to copy from");
    let decision = decide(NeighbourEvidenceSwitch::Off, &inbred, diploid());
    assert!(!decision.ran);
    assert_eq!(decision.why, "switched off");
    let tetraploid = Ploidy::try_new(4).expect("a ploidy");
    let decision = decide(NeighbourEvidenceSwitch::On, &inbred, tetraploid);
    assert!(!decision.ran);
    assert_eq!(decision.why, "ploidy 4; the pass models two copies");
    // The median of an even count is the mean of the middle two: 0.45 here.
    assert_eq!(
        decide(
            NeighbourEvidenceSwitch::On,
            &[[0.0; 5], [0.9; 5]].concat(),
            diploid()
        )
        .why,
        "switched on; 10 samples, median inbreeding 0.45"
    );
}

/// **The header line names the decision, and its parameters only when the pass ran** (§4.1).
#[test]
fn the_header_line_states_the_decision() {
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.98; 57], diploid());
    assert_eq!(
        decision.as_header_value(),
        "<ran=yes,why=\"switched on; 57 samples, median inbreeding 0.98\",templates=32,mismatch=0.01,\
         core=2000000,margin=1000000,margin_floor=500000,window_bytes=32000000000,rounds=9,burn_in_rounds=5,haplotype_templates=32,hidden_per_window=50,\
         hidden_share=0.05,extra_paths=8,lean_min=0.5,path_agreement=0.8,join_records=3,\
         alignment_costs=1/2,read_link_min=5.29,read_break_min=2.20,read_error_floor=0.01,\
         read_gq_min=30,read_reach=1000,read_cap=32>"
    );
    let decision = decide(NeighbourEvidenceSwitch::Off, &[0.0; 2], diploid());
    assert_eq!(decision.as_header_value(), "<ran=no,why=\"switched off\">");
}

fn place(contig: u32, position: u64) -> RecordPlace {
    RecordPlace {
        at: GenomePosition {
            contig: ContigId(contig),
            position: Position(position),
        },
        is_repeat_tract: false,
    }
}

/// The drawn cohort's lines on two contigs with a non-PASS line among them, run through a stage
/// with windows small enough that each contig holds several, on `threads` threads.
/// The lines put in, the lines handed back with their places, and the pass's counts.
type StageRun = (Vec<String>, Vec<(RecordPlace, Vec<u8>)>, RewriteTally);

fn run_stage(threads: usize) -> StageRun {
    let (inputs, output, tally, _) = run_stage_reading(threads, LINES_READ_TOGETHER);
    (inputs, output, tally)
}

/// A [`StageRun`] and every window the stage planned.
type StageRunAndPlans = (
    Vec<String>,
    Vec<(RecordPlace, Vec<u8>)>,
    RewriteTally,
    Vec<crate::neighbour_evidence::windows::WindowPlan>,
);

/// [`run_stage`], with `lines_read_together` lines waiting to be read at a time, and every window
/// the stage planned.
fn run_stage_reading(threads: usize, lines_read_together: usize) -> StageRunAndPlans {
    let cohort = test_cohort(CohortShape {
        samples: 20,
        founders: 4,
        records: 2_000,
        spacing: 500,
        segment_bases: 300_000.0,
        inbred: true,
        depth: 1.0,
        read_error: 0.01,
        seed: 9,
        silent_from: None,
    });
    let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 20], diploid());
    decision.sizes = WindowSizes {
        core_bases: 300_000,
        margin_bases: 300_000,
        margin_floor_bases: 300_000,
        core_floor_bases: 300_000,
        budget_bytes: crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES,
        thinning: None,
    };
    let mut inputs: Vec<(RecordPlace, String)> = Vec::new();
    for contig in 0..2 {
        for (index, line) in cohort.lines.iter().enumerate() {
            let line = line.replace("chr1", &format!("chr{}", contig + 1));
            let position = 1 + index as u64 * 500;
            let line = if index == 700 {
                line.replace("PASS", "tooManyAlleles")
            } else {
                line
            };
            inputs.push((place(contig, position), line));
        }
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a pool");
    let (output, tally, plans) = pool.install(|| {
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![1_000_000, 1_000_000]);
        stage.lines_read_together = lines_read_together;
        let mut output = Vec::new();
        for (place, line) in &inputs {
            stage
                .push(
                    *place,
                    line.clone().into_bytes(),
                    RecordFragments::default(),
                    &mut output,
                )
                .expect("within the window budget");
        }
        stage.finish(&mut output).expect("within the window budget");
        (output, stage.tally(), stage.plans.clone())
    });
    (
        inputs.into_iter().map(|(_, line)| line).collect(),
        output,
        tally,
        plans,
    )
}

/// **Every line comes out once, in the order it went in, unless the pass dropped it**; a
/// non-PASS line comes out byte for byte; most samples without reads are called; and one thread
/// and four write the same bytes (§8.7).
#[test]
fn every_line_comes_out_once_in_order() {
    let (inputs, output, tally) = run_stage(4);
    assert_eq!(
        output.len() as u64 + tally.records_dropped,
        inputs.len() as u64
    );
    let positions: Vec<(u32, u64)> = output
        .iter()
        .map(|(place, _)| (place.at.contig.0, place.at.position.0))
        .collect();
    assert!(
        positions.windows(2).all(|pair| pair[0] < pair[1]),
        "in order, each once"
    );
    for contig in [0, 1] {
        let unchanged = &output
            .iter()
            .find(|(place, _)| place.at.contig.0 == contig && place.at.position.0 == 1 + 700 * 500)
            .expect("the non-PASS line is written")
            .1;
        assert_eq!(
            String::from_utf8_lossy(unchanged),
            inputs[contig as usize * 2_000 + 700]
        );
    }
    let no_calls_before: usize = inputs.iter().map(|line| line.matches("./.").count()).sum();
    let no_calls_after: usize = output
        .iter()
        .map(|(_, line)| String::from_utf8_lossy(line).matches("./.").count())
        .sum();
    assert!(
        no_calls_after * 2 < no_calls_before,
        "{no_calls_before} no-calls before the pass, {no_calls_after} after"
    );
    assert_eq!(tally.sites, 2 * 1_999);
    let (_, one_thread, _) = run_stage(1);
    assert_eq!(output, one_thread);
}

/// **Lines read into sites one at a time, or in batches of any size, plan the same windows and
/// write the same bytes**: the batch is read on the pool, then each line is taken in arrival order
/// as it would have been on arrival. Batches of 7 and 333 end mid-window and mid-contig; the
/// default, 1,024, holds a contig's 2,000 lines in two batches, the second ending at the next
/// contig's first lines.
#[test]
fn lines_read_one_at_a_time_or_in_batches_write_the_same_bytes() {
    let (_, output, tally, plans) = run_stage_reading(2, 1);
    assert!(plans.len() > 4, "{} windows", plans.len());
    for lines_read_together in [7, 333, LINES_READ_TOGETHER] {
        let (_, batched, batched_tally, batched_plans) = run_stage_reading(2, lines_read_together);
        assert_eq!(batched_plans, plans, "{lines_read_together} at a time");
        assert_eq!(batched_tally, tally, "{lines_read_together} at a time");
        assert!(batched == output, "{lines_read_together} at a time");
    }
}

/// The join cohort through a stage whose windows hold 200 kb each side, with `budget_bytes`, each
/// line read `lines_read_together` at a time and handed to `write`; what `write` was handed, and
/// where the stage stopped if it did.
fn run_join_stage_writing(
    budget_bytes: u64,
    lines_read_together: usize,
    mut write: impl FnMut(&[u8]) -> Result<(), &'static str>,
) -> (Vec<Vec<u8>>, Option<StageStop<&'static str>>) {
    let cohort = join_cohort();
    let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
    decision.sizes = WindowSizes {
        core_bases: 200_000,
        margin_bases: 200_000,
        margin_floor_bases: 200_000,
        core_floor_bases: 200_000,
        budget_bytes,
        thinning: None,
    };
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    stage.lines_read_together = lines_read_together;
    let mut written = Vec::new();
    let mut handed = |_: RecordPlace, line: Vec<u8>| {
        write(&line)?;
        written.push(line);
        Ok(())
    };
    let mut stop = None;
    for (index, line) in cohort.lines.iter().enumerate() {
        if let Err(stopped) = stage.push_writing(
            place(0, 1 + index as u64 * 500),
            line.clone().into_bytes(),
            RecordFragments::default(),
            &mut handed,
        ) {
            stop = Some(stopped);
            break;
        }
    }
    if stop.is_none() {
        stop = stage.finish_writing(&mut handed).err();
    }
    (written, stop)
}

/// **A window over budget stops the stage with the same error however many lines wait**: lines
/// waiting to be read delay the stop by up to the batch, never change what it reports, and no line
/// of the window is written.
#[test]
fn a_window_over_budget_stops_the_stage_the_same_however_many_lines_wait() {
    let (written, stop) = run_join_stage_writing(100_000, 1, |_| Ok(()));
    let Some(StageStop::OverBudget(over)) = stop else {
        panic!("the first window is over budget");
    };
    assert!(written.is_empty());
    for lines_read_together in [7, LINES_READ_TOGETHER] {
        let (batched_written, batched_stop) =
            run_join_stage_writing(100_000, lines_read_together, |_| Ok(()));
        assert!(
            batched_written.is_empty(),
            "{lines_read_together} at a time"
        );
        assert!(
            matches!(batched_stop, Some(StageStop::OverBudget(batched)) if batched == over),
            "{lines_read_together} at a time: {batched_stop:?}"
        );
    }
}

/// **A write that fails stops the stage with the writer's error however many lines wait**, after
/// the same lines were written: here the 300th line handed on is refused.
#[test]
fn a_refused_write_stops_the_stage_after_the_same_lines_however_many_lines_wait() {
    let refuse_the_300th = || {
        let mut handed = 0;
        move |_: &[u8]| {
            handed += 1;
            if handed == 300 {
                Err("refused")
            } else {
                Ok(())
            }
        }
    };
    let budget = crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES;
    let (written, stop) = run_join_stage_writing(budget, 1, refuse_the_300th());
    assert_eq!(written.len(), 299);
    assert!(
        matches!(stop, Some(StageStop::Write("refused"))),
        "{stop:?}"
    );
    for lines_read_together in [7, LINES_READ_TOGETHER] {
        let (batched_written, batched_stop) =
            run_join_stage_writing(budget, lines_read_together, refuse_the_300th());
        assert!(
            batched_written == written,
            "{lines_read_together} at a time"
        );
        assert!(
            matches!(batched_stop, Some(StageStop::Write("refused"))),
            "{lines_read_together} at a time: {batched_stop:?}"
        );
    }
}

/// The outbred cohort the join tests run: 20 samples of 4 founders at 4×, 2,000 records.
fn join_cohort() -> crate::neighbour_evidence::test_cohort::TestCohort {
    test_cohort(CohortShape {
        samples: 20,
        founders: 4,
        records: 2_000,
        spacing: 500,
        segment_bases: 300_000.0,
        inbred: false,
        depth: 4.0,
        read_error: 0.01,
        seed: 13,
        silent_from: None,
    })
}

/// **The join cohort through a stage**, record `index` at `position(index)` on one contig long
/// enough for all, windows of `sizes`, on `threads` threads; the lines handed back.
fn join_stage(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
    position: impl Fn(usize) -> u64 + Sync,
    sizes: WindowSizes,
    threads: usize,
) -> Vec<(RecordPlace, Vec<u8>)> {
    join_stage_and_cores(cohort, position, sizes, threads).0
}

/// [`join_stage`], and the first position of every core the stage solved.
fn join_stage_and_cores(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
    position: impl Fn(usize) -> u64 + Sync,
    sizes: WindowSizes,
    threads: usize,
) -> (Vec<(RecordPlace, Vec<u8>)>, Vec<u64>) {
    let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
    decision.sizes = sizes;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a pool");
    pool.install(|| {
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        let mut output = Vec::new();
        for (index, line) in cohort.lines.iter().enumerate() {
            let at = position(index);
            // The drawn line's POS is `1 + 500·index`; it is moved to `at`.
            let line = line.replacen(&format!("\t{}\t", 1 + index * 500), &format!("\t{at}\t"), 1);
            stage
                .push(
                    place(0, at),
                    line.into_bytes(),
                    RecordFragments::default(),
                    &mut output,
                )
                .expect("within the window budget");
        }
        stage.finish(&mut output).expect("within the window budget");
        (output, stage.core_starts.clone())
    })
}

/// What the join tests count over every sample's phased columns.
#[derive(Debug, Default)]
struct JoinScore {
    links: usize,
    flips: usize,
    /// Links between two records in different window cores, and of them the wrong ones.
    crossing: usize,
    crossing_flips: usize,
    /// The most window cores one phase set reaches into.
    most_cores_spanned: usize,
}

/// **Scores a join stage's phase against the truth**: every column ends in `PS`, every `PS` is its
/// set's first position, and the links are counted; `index_of(position)` is the drawn record at a
/// position, `core_of(position)` the window core it is written in.
fn score_joins(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
    output: &[(RecordPlace, Vec<u8>)],
    index_of: impl Fn(u64) -> usize,
    core_of: impl Fn(u64) -> usize,
) -> JoinScore {
    let mut score = JoinScore::default();
    for sample in 0..20 {
        // (position, right, PS) of every phased column of the sample.
        let mut phased: Vec<(u64, bool, u64)> = Vec::new();
        for (place, line) in output {
            let line = String::from_utf8_lossy(line);
            let fields: Vec<&str> = line.split('\t').collect();
            assert!(fields[8].ends_with(":PS"), "{}", fields[8]);
            let column: Vec<&str> = fields[9 + sample].split(':').collect();
            let Some(genotype) = column[0].split_once('|') else {
                assert_eq!(*column.last().expect("PS"), ".");
                continue;
            };
            let position = place.at.position.0;
            let [copy_0, _] = cohort.truth_copies[index_of(position)][sample];
            let phase_set: u64 = column.last().expect("PS").parse().expect("a PS");
            phased.push((position, genotype.0 == copy_0.to_string(), phase_set));
        }
        let mut spans: std::collections::BTreeMap<u64, (u64, usize, usize)> = Default::default();
        for &(position, _, phase_set) in &phased {
            let span =
                spans
                    .entry(phase_set)
                    .or_insert((position, core_of(position), core_of(position)));
            span.2 = core_of(position);
        }
        for (phase_set, (first, first_core, last_core)) in &spans {
            assert_eq!(phase_set, first, "a PS is its set's first position");
            score.most_cores_spanned = score.most_cores_spanned.max(last_core - first_core + 1);
        }
        for pair in phased.windows(2) {
            let ((before, was_right, before_set), (after, right, phase_set)) = (pair[0], pair[1]);
            if before_set == phase_set {
                score.links += 1;
                score.flips += usize::from(was_right != right);
                if core_of(before) != core_of(after) {
                    score.crossing += 1;
                    score.crossing_flips += usize::from(was_right != right);
                }
            }
        }
    }
    eprintln!("{score:?}");
    score
}

const JOIN_WINDOWS: WindowSizes = WindowSizes {
    core_bases: 200_000,
    margin_bases: 200_000,
    margin_floor_bases: 200_000,
    core_floor_bases: 200_000,
    budget_bytes: crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES,
    thinning: None,
};

/// **Blocks join across windows, and the phase stays right across them** (phase output spec
/// §2.4, §7.3): the join cohort on 1 Mb, windows of 200 kb with 200-kb margins. Some phase sets
/// run across a window's boundary, and the links that cross one are right — a join written with
/// its block reversed turns every one of them (code review 2026-11-02: 29 of 29). When written,
/// 9 links wrong in 5,494, and 29 crossed a boundary, none wrong.
#[test]
fn blocks_join_across_windows() {
    let cohort = join_cohort();
    let output = join_stage(&cohort, |index| 1 + index as u64 * 500, JOIN_WINDOWS, 4);
    let score = score_joins(
        &cohort,
        &output,
        |position| ((position - 1) / 500) as usize,
        |position| ((position - 1) / 200_000) as usize,
    );
    assert!(score.crossing >= 10, "{score:?}");
    assert!(score.crossing_flips * 10 <= score.crossing, "{score:?}");
    assert!(score.flips * 100 <= score.links, "{score:?}");
}

/// **The phase is the same at one, four and eight threads** across windows that join (spec
/// §7.5; code review 2026-11-02: the older one-against-four test writes no phase).
#[test]
fn the_phase_is_the_same_at_any_thread_count() {
    let cohort = join_cohort();
    let at = |threads| {
        join_stage(
            &cohort,
            |index| 1 + index as u64 * 500,
            JOIN_WINDOWS,
            threads,
        )
    };
    let one = at(1);
    assert!(
        one.iter().any(|(_, line)| line.contains(&b'|')),
        "the run writes phase"
    );
    assert_eq!(one, at(4));
    assert_eq!(one, at(8));
}

/// **A phase set carries through short windows** (spec §2.4, §7.3): records every 500 bases with
/// a dense stretch of 400 every 100 bases, and a budget that shrinks the windows over it — cores
/// shorter than the margin after them, which then reaches back into the core before. The last
/// written block must carry its records from window to window, and the links that cross a core
/// boundary stay right: when written, 17 cores, 95 crossing links none wrong, and a phase set
/// reaching into 3 cores.
#[test]
fn a_phase_set_carries_through_short_windows() {
    let cohort = join_cohort();
    // Records 800 to 1,199 every 100 bases, the rest every 500.
    let position = |index: usize| -> u64 {
        let index = index as u64;
        match index {
            0..800 => 1 + index * 500,
            800..1_200 => 400_001 + (index - 800) * 100,
            _ => 440_001 + (index - 1_200) * 500,
        }
    };
    let positions: Vec<u64> = (0..2_000).map(position).collect();
    let sizes = WindowSizes {
        core_bases: 60_000,
        margin_bases: 60_000,
        margin_floor_bases: 20_000,
        core_floor_bases: 20_000,
        // Small enough that the dense records shrink the windows, large enough that the floor
        // fits them.
        budget_bytes: 2_500_000,
        thinning: None,
    };
    let (output, core_starts) = join_stage_and_cores(&cohort, position, sizes, 4);
    let score = score_joins(
        &cohort,
        &output,
        |at| positions.binary_search(&at).expect("a drawn position"),
        |at| core_starts.partition_point(|&start| start <= at) - 1,
    );
    eprintln!("cores start at {core_starts:?}");
    assert!(core_starts.len() >= 6, "{core_starts:?}");
    assert!(score.most_cores_spanned >= 3, "{score:?}");
    assert!(score.crossing_flips * 10 <= score.crossing, "{score:?}");
    // Margins of 20 to 60 kb hold far less than a copying length; the phase inside them is
    // poorer than in full-sized windows (59 wrong in 5,693 when written).
    assert!(score.flips * 50 <= score.links, "{score:?}");
}

/// **The records the pass drops are those no sample carries the alternative at**: the drawn cohort
/// writes a record at every drawn site, and at most of the rare ones no founder carries the
/// alternative, so the pass drops them as calling would have. Moved here from the removed
/// `refine-genotypes` command's tests (read phase spec §5).
#[test]
fn the_records_kept_are_those_some_sample_carries() {
    let cohort = test_cohort(CohortShape {
        samples: 20,
        founders: 4,
        records: 1_500,
        spacing: 600,
        segment_bases: 300_000.0,
        inbred: true,
        depth: 1.0,
        read_error: 0.01,
        seed: 13,
        silent_from: None,
    });
    let carried = cohort
        .truth
        .iter()
        .filter(|genotypes| genotypes.iter().any(|&genotype| genotype > 0))
        .count();
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 20], diploid());
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![1_000_000]);
    let mut output = Vec::new();
    for (index, line) in cohort.lines.iter().enumerate() {
        let position = 1 + index as u64 * 600;
        stage
            .push(
                place(0, position),
                line.clone().into_bytes(),
                RecordFragments::default(),
                &mut output,
            )
            .expect("within the window budget");
    }
    stage.finish(&mut output).expect("within the window budget");
    let kept = output.len();
    assert!(
        kept * 100 >= carried * 95 && kept * 100 <= carried * 105,
        "{} records in, {kept} out; {carried} carry the alternative",
        cohort.lines.len()
    );
}

/// The join cohort through a stage in one window, `fragments(index)` beside record `index`.
fn join_stage_with_reads(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
    fragments: impl Fn(usize) -> RecordFragments,
) -> Vec<(RecordPlace, Vec<u8>)> {
    join_stage_drawing(cohort, fragments, true)
}

/// [`join_stage_with_reads`], the fragments orienting the rounds' draws only if `reads_in_draw`.
fn join_stage_drawing(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
    fragments: impl Fn(usize) -> RecordFragments,
    reads_in_draw: bool,
) -> Vec<(RecordPlace, Vec<u8>)> {
    let decision = NeighbourEvidenceDecision {
        reads_in_draw,
        ..decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid())
    };
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    let mut output = Vec::new();
    for (index, line) in cohort.lines.iter().enumerate() {
        stage
            .push(
                place(0, 1 + index as u64 * 500),
                line.clone().into_bytes(),
                fragments(index),
                &mut output,
            )
            .expect("within the window budget");
    }
    stage.finish(&mut output).expect("within the window budget");
    output
}

/// One sample's written `GT` and `PS` at each output line, by the drawn record's index.
fn phase_of(output: &[(RecordPlace, Vec<u8>)], sample: usize) -> Vec<(usize, String, String)> {
    output
        .iter()
        .filter_map(|(place, line)| {
            let text = String::from_utf8_lossy(line).into_owned();
            let columns: Vec<&str> = text.split('\t').collect();
            let keys: Vec<&str> = columns[8].split(':').collect();
            let values: Vec<&str> = columns[9 + sample].split(':').collect();
            let value = |key: &str| {
                keys.iter()
                    .position(|name| *name == key)
                    .and_then(|at| values.get(at))
                    .map(|value| (*value).to_owned())
            };
            Some((
                ((place.at.position.get() - 1) / 500) as usize,
                value("GT")?,
                value("PS")?,
            ))
        })
        .collect()
}

/// **The reads a line carries reach the pass's link test** (read phase spec §2.7): two records a
/// sample's population phase links are given two fragments that say the opposite relation, and the
/// block breaks between them — the fragments having gone from the stage's held lines, by site, to
/// the window's solve and the sample's link test. Without them the two are written in one block.
#[test]
fn fragments_a_line_carries_reach_the_pass_and_break_a_link_they_contradict() {
    let cohort = join_cohort();
    let without = join_stage_with_reads(&cohort, |_| RecordFragments::default());
    // A sample's first two consecutive records written in one phase set.
    let (sample, first, second) = (0..20)
        .find_map(|sample| {
            let phased: Vec<(usize, String, String)> = phase_of(&without, sample)
                .into_iter()
                .filter(|(_, genotype, _)| genotype.contains('|'))
                .collect();
            phased
                .windows(2)
                .find(|pair| pair[0].2 == pair[1].2)
                .map(|pair| (sample, pair[0].clone(), pair[1].clone()))
        })
        .expect("the population phases some sample's records together");
    let alleles = |genotype: &str| -> (u16, u16) {
        let (copy_0, copy_1) = genotype.split_once('|').expect("phased");
        (
            copy_0.parse().expect("an allele"),
            copy_1.parse().expect("an allele"),
        )
    };
    let ((first_0, first_1), (second_0, second_1)) = (alleles(&first.1), alleles(&second.1));
    // Two fragments, each pairing copy 0's allele at one record with copy 1's at the other.
    let fragments = |index: usize| {
        let entries: &[(u32, u16)] = if index == first.0 {
            &[(1, first_0), (2, first_1)]
        } else if index == second.0 {
            &[(1, second_1), (2, second_0)]
        } else {
            &[]
        };
        RecordFragments::from_entries(
            entries
                .iter()
                .map(
                    |&(fragment, allele)| crate::read_phase::fragments::FragmentAllele {
                        sample: sample as u32,
                        fragment,
                        allele,
                        error_phred: 30,
                    },
                )
                .collect(),
        )
    };
    let with = join_stage_with_reads(&cohort, fragments);
    let after = phase_of(&with, sample);
    let at = |index: usize| {
        after
            .iter()
            .find(|(record, _, _)| *record == index)
            .map(|(_, _, phase_set)| phase_set.clone())
    };
    let (first_after, second_after) = (at(first.0), at(second.0));
    assert!(
        first_after != second_after || first_after.as_deref() == Some("."),
        "sample {sample}: records {} and {} must no longer be phased together, and are in {:?}",
        first.0,
        second.0,
        first_after
    );
}

/// Fragments over every heterozygous column of the join cohort: fragments `2k` and `2k + 1` cover
/// records `k` and `k + 1`; about one in five shows the upper allele, with error Phreds from 10 to
/// 49, so links of both signs and of every strength reach the link test.
fn mixed_fragments(
    cohort: &crate::neighbour_evidence::test_cohort::TestCohort,
) -> impl Fn(usize) -> RecordFragments + Sync {
    let heterozygotes: Vec<Vec<Option<(u16, u16)>>> = cohort
        .lines
        .iter()
        .map(|line| {
            line.split('\t')
                .skip(9)
                .map(|column| {
                    let (x, y) =
                        crate::vcf::line_fields::parse_genotype(column.split(':').next()?)?;
                    (x != y).then_some((x as u16, y as u16))
                })
                .collect()
        })
        .collect();
    move |index: usize| {
        let mut entries = Vec::new();
        for (sample, heterozygote) in heterozygotes[index].iter().enumerate() {
            let Some((lower, upper)) = *heterozygote else {
                continue;
            };
            for k in [Some(index), index.checked_sub(1)].into_iter().flatten() {
                for fragment in [2 * k, 2 * k + 1] {
                    let allele = if (sample + index + fragment).is_multiple_of(5) {
                        upper
                    } else {
                        lower
                    };
                    entries.push(crate::read_phase::fragments::FragmentAllele {
                        sample: sample as u32,
                        fragment: fragment as u32,
                        allele,
                        error_phred: (10 + (fragment * 7 + sample) % 40) as u8,
                    });
                }
            }
        }
        RecordFragments::from_entries(entries)
    }
}

/// **With reads, the pass writes the same bytes at any thread count** (review Mi5): every
/// heterozygous column carries fragments of both signs, the stage runs in pools of one and eight
/// threads, and the output is identical — and differs from the output without reads, and from the
/// output with reads kept out of the rounds' draws, so both read paths are what ran.
#[test]
fn the_pass_with_reads_writes_the_same_bytes_at_any_thread_count() {
    let cohort = join_cohort();
    let fragments = mixed_fragments(&cohort);
    let at = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("a pool")
            .install(|| join_stage_with_reads(&cohort, &fragments))
    };
    let one = at(1);
    assert_ne!(
        one,
        join_stage_with_reads(&cohort, |_| RecordFragments::default()),
        "the fragments reach the link test"
    );
    assert_ne!(
        one,
        join_stage_drawing(&cohort, &fragments, false),
        "the fragments reach the rounds' draws (reads-in-draw spec §6)"
    );
    assert_eq!(one, at(8));
}

/// **A column reads newly phase has `GQ` 30 or more** (read phase spec §2.5; review r1): the link
/// test's `GQ` comes from the refined posterior, which the writer's `GQ` can only raise. With
/// fragments over every heterozygous column, every column written phased with the reads and
/// unphased without them is at `GQ` 30 or more. The cohort has phased-by-population heterozygotes
/// below 30 next to ones the reads link, so a link test that ignored `GQ` would phase some. The
/// fragments stay out of the rounds' draws: there they change the population's phase, which may
/// phase a heterozygote below 30 (reads-in-draw spec §2.1), and this test is of the link test.
#[test]
fn a_column_reads_newly_phase_has_gq_30_or_more() {
    let cohort = join_cohort();
    let without = join_stage_with_reads(&cohort, |_| RecordFragments::default());
    let with = join_stage_drawing(&cohort, mixed_fragments(&cohort), false);
    // The cohort's lines carry `GP` and no `GQ` key, so the written `GQ` is read from `GP` as the
    // pass computes it. The written `GP` is renormalised, which can only raise it, so this is at
    // least the `GQ` the link test saw.
    let genotype_quality = |output: &[(RecordPlace, Vec<u8>)], sample: usize, index: usize| {
        output.iter().find_map(|(place, line)| {
            (((place.at.position.get() - 1) / 500) as usize == index).then(|| {
                let text = String::from_utf8_lossy(line).into_owned();
                let columns: Vec<&str> = text.split('\t').collect();
                let at = columns[8].split(':').position(|key| key == "GP")?;
                let posterior: Vec<f64> = columns[9 + sample]
                    .split(':')
                    .nth(at)?
                    .split(',')
                    .map(str::parse)
                    .collect::<Result<_, _>>()
                    .ok()?;
                // Renormalised, as the written values are rounded.
                let total: f64 = posterior.iter().sum();
                let posterior: Vec<f64> = posterior.iter().map(|value| value / total).collect();
                let (_, quality) = crate::calling::quality::score_best_genotype(&posterior);
                Some(crate::vcf::encode::written_genotype_quality(quality))
            })?
        })
    };
    let (mut newly_phased, mut low_quality_heterozygotes) = (0, 0);
    for sample in 0..20 {
        let before = phase_of(&without, sample);
        for (index, genotype, _) in phase_of(&with, sample) {
            let quality = genotype_quality(&with, sample, index);
            let heterozygote = genotype
                .split(['/', '|'])
                .collect::<Vec<_>>()
                .windows(2)
                .any(|pair| pair[0] != pair[1]);
            if heterozygote && quality.is_some_and(|quality| quality < 30) {
                low_quality_heterozygotes += 1;
            }
            let was_phased = before
                .iter()
                .any(|(at, earlier, _)| *at == index && earlier.contains('|'));
            if genotype.contains('|') && !was_phased {
                newly_phased += 1;
                assert!(
                    quality.is_some_and(|quality| quality >= 30),
                    "sample {sample}, record {index}: phased by reads at GQ {quality:?}"
                );
            }
        }
    }
    assert!(
        newly_phased > 0,
        "the reads phase something the population did not"
    );
    assert!(
        low_quality_heterozygotes > 0,
        "the cohort has heterozygotes below GQ 30"
    );
}

/// **A cohort whose smallest window does not fit the budget stops the stage with an error**
/// saying what the window needs (owner, 2026-11-13): no line of that window is handed back, and the
/// error names its records, its samples and its bytes, over the budget.
#[test]
fn a_window_over_budget_at_the_floor_stops_the_stage() {
    let cohort = join_cohort();
    let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
    decision.sizes = WindowSizes {
        core_bases: 200_000,
        margin_bases: 200_000,
        margin_floor_bases: 200_000,
        core_floor_bases: 200_000,
        budget_bytes: 100_000,
        thinning: None,
    };
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    let mut output = Vec::new();
    let mut refused = None;
    for (index, line) in cohort.lines.iter().enumerate() {
        if let Err(stop) = stage.push(
            place(0, 1 + index as u64 * 500),
            line.clone().into_bytes(),
            RecordFragments::default(),
            &mut output,
        ) {
            let StageStop::OverBudget(over) = stop else {
                panic!("{stop:?}");
            };
            refused = Some(over);
            break;
        }
    }
    let over = refused.expect("the first window is over budget");
    assert!(output.is_empty());
    assert_eq!((over.contig, over.position, over.samples), (0, 1, 20));
    assert!(
        over.records > 0 && over.bytes > over.budget && over.budget == 100_000,
        "{over:?}"
    );
}

/// **A compressed line holds its compressed bytes and no more**, and inflates to the line: zstd
/// compresses into a buffer of its worst case, at least the line's length, and a line held in that
/// buffer saved no memory.
#[test]
fn a_compressed_line_holds_only_its_compressed_bytes() {
    let line: Vec<u8> = b"0/1:12,3:30:0,15,200\t".repeat(2_000);
    let mut text = HeldText::Plain(line.clone());
    text.compress(&mut LineCompressor::new());
    let HeldText::Compressed { bytes, .. } = &text else {
        panic!("a plain line compresses");
    };
    assert!(bytes.len() < line.len() / 10, "{} bytes", bytes.len());
    assert_eq!(bytes.capacity(), bytes.len());
    assert_eq!(text.take(&mut line_decompressor()), line);
}

/// [`JOIN_WINDOWS`] with the far margins walked at `records_per_kb`.
fn thinned_join_windows(records_per_kb: &str) -> WindowSizes {
    WindowSizes {
        thinning: Some(
            MarginThinning::parse(records_per_kb)
                .expect("a density")
                .expect("not zero"),
        ),
        ..JOIN_WINDOWS
    }
}

/// **Margins no denser than the thinning are walked in full** (pass spec §6, thinned margins): the join cohort
/// holds 2 records a kb, so at 3 a kb every record is walked and the output is the unthinned
/// run's, byte for byte.
#[test]
fn margins_sparser_than_the_thinning_write_what_unthinned_margins_write() {
    let cohort = join_cohort();
    let position = |index| 1 + index as u64 * 500;
    let unthinned = join_stage(&cohort, position, JOIN_WINDOWS, 4);
    assert_eq!(
        join_stage(&cohort, position, thinned_join_windows("3"), 4),
        unthinned
    );
    // At 1 a kb the far margins walk half the records, and the output moves.
    assert_ne!(
        join_stage(&cohort, position, thinned_join_windows("1"), 4),
        unthinned
    );
}

/// **Thinned margins still join blocks across windows, the same at any thread count** (pass spec
/// §6, thinned margins): the far margins walk every other record, the records a block joins at among them or not.
#[test]
fn thinned_margins_join_blocks_the_same_at_any_thread_count() {
    let cohort = join_cohort();
    let at = |threads| {
        join_stage(
            &cohort,
            |index| 1 + index as u64 * 500,
            thinned_join_windows("1"),
            threads,
        )
    };
    let one = at(1);
    assert_eq!(one, at(4));
    assert_eq!(one, at(8));
    let score = score_joins(
        &cohort,
        &one,
        |position| ((position - 1) / 500) as usize,
        |position| ((position - 1) / 200_000) as usize,
    );
    assert!(score.crossing >= 10, "{score:?}");
    assert!(score.crossing_flips * 10 <= score.crossing, "{score:?}");
    assert!(score.flips * 100 <= score.links, "{score:?}");
}

/// **The thinning walks a stretch no denser than its rate in full, and a denser one at its rate**:
/// a token bucket of a kb's worth (pass spec §6, thinned margins).
#[test]
fn the_thinner_walks_sparse_stretches_in_full_and_dense_ones_at_its_rate() {
    let thinning = MarginThinning {
        thousandths_per_kb: std::num::NonZeroU32::new(40_000).expect("not zero"),
    };
    // 20 a kb: every record.
    let mut thinner = MarginThinner::new(thinning);
    assert!((0..2_000_u64).all(|index| thinner.walks(1 + index * 50)));
    // 160 a kb over 100 kb, after a full bucket: the first kb's worth, then 40 a kb.
    let mut thinner = MarginThinner::new(thinning);
    let walked: Vec<u64> = (0..16_000_u64)
        .map(|index| 1_000_000 + index * 25 / 4)
        .filter(|&position| thinner.walks(position))
        .collect();
    assert!((4_000..=4_050).contains(&walked.len()), "{}", walked.len());
    // Past the burst, evenly spaced: 25 bases apart, give or take a record's spacing.
    let gaps: Vec<u64> = walked[100..]
        .windows(2)
        .map(|pair| pair[1] - pair[0])
        .collect();
    assert!(gaps.iter().all(|gap| (18..=32).contains(gap)), "{gaps:?}");
    // Records at one position spend the bucket without refilling it.
    let mut thinner = MarginThinner::new(thinning);
    assert_eq!((0..100).filter(|_| thinner.walks(7)).count(), 40);
}

/// **A later contig whose lines are none of them sites passes through with thinning on** (code
/// review 2026-11-24, B1): compressing a batch with no site in it asked for the sites
/// `0..0` less the first held site's number, which is above zero on every contig after the first,
/// and the run stopped. Twenty sites on one contig, then a single `LowQual` line on the next, at
/// the default density: every line the pass keeps comes out, once, in order, the filtered one
/// byte for byte.
#[test]
fn a_later_contig_of_filtered_lines_only_passes_through_with_thinning_on() {
    let cohort = join_cohort();
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 20], diploid())
        .with_margin_thinning(
            MarginThinning::parse(crate::neighbour_evidence::windows::DEFAULT_MARGIN_DENSITY)
                .expect("the default density"),
        );
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000, 2_000_000]);
    let mut output = Vec::new();
    for (index, line) in cohort.lines.iter().take(20).enumerate() {
        stage
            .push(
                place(0, 1 + index as u64 * 500),
                line.clone().into_bytes(),
                RecordFragments::default(),
                &mut output,
            )
            .expect("within the window budget");
    }
    let filtered = cohort.lines[20]
        .replace("chr1", "chr2")
        .replace("PASS", "LowQual");
    stage
        .push(
            place(1, 1 + 20 * 500),
            filtered.clone().into_bytes(),
            RecordFragments::default(),
            &mut output,
        )
        .expect("within the window budget");
    stage.finish(&mut output).expect("within the window budget");
    let places: Vec<(u32, u64)> = output
        .iter()
        .map(|(place, _)| (place.at.contig.0, place.at.position.0))
        .collect();
    // The pass drops a record no sample carries once refined; every other line comes out, once,
    // in the order it went in.
    assert_eq!(output.len() as u64 + stage.tally().records_dropped, 21);
    assert!(
        places.windows(2).all(|pair| pair[0] < pair[1]),
        "{places:?}"
    );
    assert_eq!(places.last(), Some(&(1, 1 + 20 * 500)));
    assert_eq!(
        String::from_utf8_lossy(&output.last().expect("the filtered line").1),
        filtered
    );
}

/// **A thinned run says so in its header**, and an unthinned one's line is as it was.
#[test]
fn the_header_states_the_thinning_only_where_there_is_one() {
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 20], diploid());
    assert!(!decision.as_header_value().contains("margin_density"));
    let thinned = decision.with_margin_thinning(Some(MarginThinning {
        thousandths_per_kb: std::num::NonZeroU32::new(40_000).expect("not zero"),
    }));
    assert!(
        thinned
            .as_header_value()
            .contains(",margin_density=40,margin_near=50000>"),
        "{}",
        thinned.as_header_value()
    );
}

/// **A density under one a kb walks one record every so many kb** in a dense stretch, the bucket
/// holding a single token.
#[test]
fn a_density_under_one_a_kb_walks_a_record_every_few_kb() {
    let thinning = MarginThinning::parse("0.25")
        .expect("a density")
        .expect("not zero");
    let mut thinner = MarginThinner::new(thinning);
    let walked: Vec<u64> = (0..100_000_u64)
        .map(|index| 1 + index * 10)
        .filter(|&position| thinner.walks(position))
        .collect();
    // The first record on a full bucket, then one every 4 kb over the rest of the Mb.
    assert_eq!(walked.len(), 250);
    assert!(walked.windows(2).all(|pair| pair[1] - pair[0] == 4_000));
}

/// **A window's count includes the lines held outside it** (code review 2026-11-24, M1): after a
/// window the stage keeps every line within the configured margin of the next core, and the lines
/// read past a window while larger sizes were ruled out, but a plan counted only the lines its own
/// margins span — so when the budget shrank the margins, the lines between went uncounted. The
/// join cohort with a dense stretch that shrinks the windows, as in
/// [`a_phase_set_carries_through_short_windows`]: every window whose margins shrank counts lines
/// outside it, every window is within the budget with them, and what they add is printed — for
/// these sizes, and at the smallest budget (in 20-kB steps) whose windows fit with margins allowed
/// down to half the configured length, as the 500-kb floor is of the 1-Mb margin.
#[test]
fn a_shrunken_window_counts_the_lines_held_outside_it() {
    use crate::neighbour_evidence::windows::WindowPlan;
    let cohort = join_cohort();
    let position = |index: usize| -> u64 {
        let index = index as u64;
        match index {
            0..800 => 1 + index * 500,
            800..1_200 => 400_001 + (index - 800) * 100,
            _ => 440_001 + (index - 1_200) * 500,
        }
    };
    let plans = |sizes: WindowSizes| -> Result<Vec<WindowPlan>, VectorStageStop> {
        let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
        decision.sizes = sizes;
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        let mut output = Vec::new();
        for (index, line) in cohort.lines.iter().enumerate() {
            let at = position(index);
            let line = line.replacen(&format!("\t{}\t", 1 + index * 500), &format!("\t{at}\t"), 1);
            stage.push(
                place(0, at),
                line.into_bytes(),
                RecordFragments::default(),
                &mut output,
            )?;
        }
        stage.finish(&mut output)?;
        Ok(stage.plans)
    };
    // What the lines outside a window add to what it spans, at most, over `plans`.
    let most_added = |plans: &[&WindowPlan]| {
        plans
            .iter()
            .map(|plan| plan.outside_bytes as f64 / (plan.bytes - plan.outside_bytes) as f64)
            .fold(0.0, f64::max)
    };
    let sizes = WindowSizes {
        core_bases: 60_000,
        margin_bases: 60_000,
        margin_floor_bases: 20_000,
        core_floor_bases: 20_000,
        // Full windows over the dense stretch count about 0.97 MB, the others about 0.5 MB.
        budget_bytes: 800_000,
        thinning: None,
    };
    let planned = plans(sizes).expect("within the window budget");
    let shrunken: Vec<&WindowPlan> = planned
        .iter()
        .filter(|plan| plan.margin_bases < sizes.margin_bases)
        .collect();
    assert!(
        !shrunken.is_empty(),
        "the dense stretch shrinks some windows"
    );
    assert!(
        shrunken.iter().all(|plan| plan.outside_bytes > 0),
        "{shrunken:?}"
    );
    assert!(planned.iter().all(|plan| plan.bytes <= sizes.budget_bytes));
    let full: Vec<&WindowPlan> = planned
        .iter()
        .filter(|plan| plan.margin_bases == sizes.margin_bases)
        .collect();
    eprintln!(
        "{} windows, {} shrunken; lines outside add at most {:.1}% to a shrunken window's count, \
         at most {:.1}% where the margins are full",
        planned.len(),
        shrunken.len(),
        100.0 * most_added(&shrunken),
        100.0 * most_added(&full)
    );
    // Margins allowed down to half the configured length.
    let at_half = WindowSizes {
        margin_floor_bases: 30_000,
        core_floor_bases: 30_000,
        ..sizes
    };
    let mut budget = 1_200_000;
    let mut smallest = None;
    while let Ok(planned) = plans(WindowSizes {
        budget_bytes: budget,
        ..at_half
    }) {
        smallest = Some((budget, planned));
        budget -= 20_000;
    }
    let (budget, planned) = smallest.expect("the windows fit 1.2 MB");
    // The smallest windows, their margins at or near the floor.
    let smallest_margin = planned
        .iter()
        .map(|plan| plan.margin_bases)
        .min()
        .expect("some windows");
    let at_floor: Vec<&WindowPlan> = planned
        .iter()
        .filter(|plan| plan.margin_bases == smallest_margin)
        .collect();
    assert!(smallest_margin < sizes.margin_bases);
    eprintln!(
        "at a budget of {budget} bytes, {} of {} windows have {smallest_margin}-base margins; lines \
         outside add at most {:.1}% to their count",
        at_floor.len(),
        planned.len(),
        100.0 * most_added(&at_floor)
    );
}

/// **A line zstd makes longer keeps the running totals exact** (code review 2026-11-25, M1).
/// zstd adds a frame header to a line it cannot shrink, so a line under about 60 bytes comes back
/// longer than it went in, and the running saving goes below zero. 3,000 one-sample filtered lines
/// of 44 bytes each: with the saving held unsigned this panicked on overflow under the `test` and
/// `soak` profiles. The kept totals are checked against each line's held bytes at every window
/// ([`NeighbourEvidenceStage::check_the_kept_totals`]).
#[test]
fn compress_held_lines_keeps_totals_when_a_line_grows() {
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 1], diploid());
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    let mut output = Vec::new();
    for index in 0..3_000u64 {
        let line = format!(
            "chr1\t{}\t.\tA\tG\t5\tLowQual\tAF=1\tGT\t1/1",
            1 + index * 500
        );
        stage
            .push(
                place(0, 1 + index * 500),
                line.into_bytes(),
                RecordFragments::default(),
                &mut output,
            )
            .expect("within budget");
    }
    stage.finish(&mut output).expect("within budget");
    assert_eq!(output.len(), 3_000);
}

/// **A stopped stage takes no more lines** (code review 2026-11-25, Mi3): a stop part-way through
/// a batch drops the batch's other lines, so a stage handed more would write a stream with lines
/// missing from its middle. After a budget stop it gives the same stop again; after a refused
/// write, [`StageStop::Stopped`]; and in neither case does it hand on another line.
#[test]
fn a_stopped_stage_refuses_further_lines() {
    let cohort = join_cohort();
    let stage_with = |budget_bytes: u64| {
        let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
        decision.sizes = WindowSizes {
            core_bases: 200_000,
            margin_bases: 200_000,
            margin_floor_bases: 200_000,
            core_floor_bases: 200_000,
            budget_bytes,
            thinning: None,
        };
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        stage.lines_read_together = 7;
        stage
    };
    let line = |index: usize| {
        (
            place(0, 1 + index as u64 * 500),
            cohort.lines[index].clone().into_bytes(),
        )
    };
    for budget in [
        100_000,
        crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES,
    ] {
        let mut stage = stage_with(budget);
        let mut handed = 0;
        let mut write = |_: RecordPlace, _: Vec<u8>| -> Result<(), &'static str> {
            handed += 1;
            if handed == 300 {
                Err("refused")
            } else {
                Ok(())
            }
        };
        let mut next = 0;
        let first_stop = loop {
            let (at, text) = line(next);
            next += 1;
            if let Err(stop) = stage.push_writing(at, text, RecordFragments::default(), &mut write)
            {
                break stop;
            }
        };
        let (at, text) = line(next);
        let again = stage.push_writing(at, text, RecordFragments::default(), &mut write);
        let at_finish = stage.finish_writing(&mut write);
        match first_stop {
            StageStop::OverBudget(over) => {
                assert!(
                    matches!(again, Err(StageStop::OverBudget(repeated)) if repeated == over),
                    "{again:?}"
                );
                assert!(
                    matches!(at_finish, Err(StageStop::OverBudget(repeated)) if repeated == over),
                    "{at_finish:?}"
                );
                assert_eq!(handed, 0);
            }
            StageStop::Write("refused") => {
                assert!(matches!(again, Err(StageStop::Stopped)), "{again:?}");
                assert!(
                    matches!(at_finish, Err(StageStop::Stopped)),
                    "{at_finish:?}"
                );
                assert_eq!(handed, 300, "no line handed on after the refusal");
            }
            other => panic!("budget {budget}: {other:?}"),
        }
    }
}

/// **The read alleles a line arrives with count toward the queue's limit** (code review
/// 2026-11-25, Mi2): at 30 reads a position they take 8 to 10 times a line's text, so a queue
/// limited by text alone held about ten times [`BYTES_READ_TOGETHER`]. A short line whose read
/// alleles alone reach the limit is read at once; the same line without them waits.
#[test]
fn read_alleles_count_toward_the_queue_limit() {
    use crate::read_phase::fragments::FragmentAllele;
    let decision = decide(NeighbourEvidenceSwitch::On, &[0.95; 1], diploid());
    let line = || b"chr1\t1\t.\tA\tG\t5\tLowQual\tAF=1\tGT\t1/1".to_vec();
    let entries = BYTES_READ_TOGETHER / std::mem::size_of::<FragmentAllele>() + 1;
    let fragments = RecordFragments::from_entries(
        (0..entries as u32)
            .map(|fragment| FragmentAllele {
                sample: 0,
                fragment,
                allele: 1,
                error_phred: 30,
            })
            .collect(),
    );
    let mut output = Vec::new();
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    stage
        .push(place(0, 1), line(), fragments, &mut output)
        .expect("within budget");
    assert!(
        stage.arrived.is_empty(),
        "{} lines wait",
        stage.arrived.len()
    );
    assert_eq!(stage.arrived_bytes, 0);
    let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
    stage
        .push(place(0, 1), line(), RecordFragments::default(), &mut output)
        .expect("within budget");
    assert_eq!(stage.arrived.len(), 1);
}

/// **A window expected to need more memory than the run may use warns and goes on**: the stage
/// writes exactly what it writes with no limit, and the warning names the window, the scratch
/// directory to resume from and a budget. Only a window higher than every one before it warns, so
/// a run does not print a line for every window.
#[test]
fn a_window_over_the_memory_limit_warns_and_changes_nothing() {
    use crate::memory_limit::{LimitSource, MemoryLimit};
    let cohort = join_cohort();
    /// The lines written, the warnings given and the windows planned.
    type Written = (Vec<(RecordPlace, Vec<u8>)>, Vec<String>, usize);
    let run = |watch: MemoryWatch| -> Written {
        let mut decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
        decision.sizes = WindowSizes {
            core_bases: 200_000,
            margin_bases: 200_000,
            margin_floor_bases: 200_000,
            core_floor_bases: 200_000,
            budget_bytes: crate::neighbour_evidence::windows::DEFAULT_WINDOW_BYTES,
            thinning: None,
        };
        decision.memory_watch = watch;
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        let mut output = Vec::new();
        for (index, line) in cohort.lines.iter().enumerate() {
            stage
                .push(
                    place(0, 1 + index as u64 * 500),
                    line.clone().into_bytes(),
                    RecordFragments::default(),
                    &mut output,
                )
                .expect("within budget");
        }
        stage.finish(&mut output).expect("within budget");
        (output, stage.memory_warnings, stage.plans.len())
    };
    let (unchecked, none, windows) = run(MemoryWatch::default());
    assert!(none.is_empty(), "{none:?}");
    assert!(windows > 1, "one window");
    // 1 MB: below what the budget counts for any window of 20 samples here.
    let (warned, warnings, _) = run(MemoryWatch {
        limit: Some(MemoryLimit {
            bytes: 1_000_000,
            source: LimitSource::MachineMemory,
        }),
        scratch_dir: Some(std::path::PathBuf::from("/scratch/pvc_tmp_x")),
    });
    assert!(warned == unchecked, "the memory check changed the output");
    // Every window is over the limit, but only a new highest warns.
    assert!(
        !warnings.is_empty() && warnings.len() < windows,
        "{} warnings for {windows} windows",
        warnings.len()
    );
    for expected in [
        "refinement memory, window from contig 0 position 1: about",
        "above the 85% at which pvc warns; the run goes on.",
        "`pvc resume-calling --scratch-dir /scratch/pvc_tmp_x ",
        "Later windows warn again only where their estimate is higher still.",
    ] {
        assert!(
            warnings[0].contains(expected),
            "{expected}: {}",
            warnings[0]
        );
    }
}

/// **A sample stays as calling wrote it inside a segment it carries duplicated**, with reads there
/// or without, and the pass goes on re-calling it outside and the other samples inside.
#[test]
fn a_duplicated_segment_is_not_filled_in() {
    let cohort = test_cohort(CohortShape {
        samples: 20,
        founders: 4,
        records: 400,
        spacing: 500,
        segment_bases: 300_000.0,
        inbred: false,
        depth: 1.0,
        read_error: 0.01,
        seed: 21,
        silent_from: None,
    });
    let (carrier, first, last) = (3_usize, 50_usize, 90_usize);
    let position = |index: usize| 1 + index as u64 * 500;
    let run = |duplicated: Option<Vec<DuplicatedSegments>>| {
        let decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid());
        let decision = match duplicated {
            Some(duplicated) => decision.with_duplicated_segments(duplicated),
            None => decision,
        };
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        let mut output = Vec::new();
        for (index, line) in cohort.lines.iter().enumerate() {
            stage
                .push(
                    place(0, position(index)),
                    line.clone().into_bytes(),
                    RecordFragments::default(),
                    &mut output,
                )
                .expect("within the window budget");
        }
        stage.finish(&mut output).expect("within the window budget");
        output
    };
    let mut duplicated = vec![DuplicatedSegments::default(); 20];
    duplicated[carrier] = DuplicatedSegments::of_one(0, position(first), position(last));
    let column = |line: &[u8], sample: usize| {
        String::from_utf8_lossy(line)
            .split('\t')
            .nth(9 + sample)
            .expect("a column")
            .to_string()
    };
    let left_out = run(Some(duplicated));
    let all = run(None);
    let (mut inside, mut changed_without) = (0, 0);
    for (place, line) in &left_out {
        let index = ((place.at.position.0 - 1) / 500) as usize;
        if (first..=last).contains(&index) {
            inside += 1;
            let genotype =
                |text: String| text.split(':').next().unwrap_or_default().replace('|', "/");
            assert_eq!(
                genotype(column(line, carrier)),
                genotype(column(cohort.lines[index].as_bytes(), carrier)),
                "record {index}"
            );
            if let Some((_, line)) = all.iter().find(|(other, _)| other.at == place.at) {
                changed_without += usize::from(
                    column(line, carrier) != column(cohort.lines[index].as_bytes(), carrier),
                );
            }
        }
    }
    assert!(
        inside > 0 && changed_without > 0,
        "{inside} {changed_without}"
    );
}

/// **A record that a duplicated segment touches only past its first base** is not re-called
/// either: here a deletion of 4 bases, and a segment that begins at its third.
#[test]
fn a_record_is_left_alone_where_a_segment_touches_any_of_its_reference() {
    let cohort = test_cohort(CohortShape {
        samples: 20,
        founders: 4,
        records: 400,
        spacing: 500,
        segment_bases: 300_000.0,
        inbred: false,
        depth: 1.0,
        read_error: 0.01,
        seed: 21,
        silent_from: None,
    });
    let carrier = 3;
    let lines: Vec<String> = cohort
        .lines
        .iter()
        .map(|line| {
            let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
            let alternative = fields[3].clone();
            fields[3] = format!("{alternative}CGTA");
            fields[4] = alternative;
            fields.join("\t")
        })
        .collect();
    let run = |segments_from: Option<u64>| {
        let mut duplicated = vec![DuplicatedSegments::default(); 20];
        if let Some(from) = segments_from {
            duplicated[carrier] = DuplicatedSegments::from_segments((0..400).map(|index| {
                let first = 1 + index * 500 + from;
                let segment = crate::segment_detection::file::DuplicatedSegment {
                    first,
                    last: first + 100,
                    copies: 4.0,
                    probability: 1.0,
                };
                (0, segment)
            }));
        }
        let decision = decide(NeighbourEvidenceSwitch::On, &[0.05; 20], diploid())
            .with_duplicated_segments(duplicated);
        let mut stage = NeighbourEvidenceStage::new(&decision, vec![2_000_000]);
        let mut output = Vec::new();
        for (index, line) in lines.iter().enumerate() {
            stage
                .push(
                    place(0, 1 + index as u64 * 500),
                    line.clone().into_bytes(),
                    RecordFragments::default(),
                    &mut output,
                )
                .expect("within the window budget");
        }
        stage.finish(&mut output).expect("within the window budget");
        // Records at which the carrier's genotype is another than calling wrote.
        let genotype = |line: &str| {
            let column = line.split('\t').nth(9 + carrier).expect("a column");
            column.split(':').next().unwrap_or("").replace('|', "/")
        };
        output
            .iter()
            .filter(|(place, line)| {
                let index = ((place.at.position.0 - 1) / 500) as usize;
                genotype(&String::from_utf8_lossy(line)) != genotype(&lines[index])
            })
            .count()
    };
    assert!(
        run(None) > 0,
        "the pass re-calls the sample without segments"
    );
    assert!(run(Some(5)) > 0, "and where they begin past the deletion");
    assert_eq!(run(Some(2)), 0, "from the deletion's third base on");
}
