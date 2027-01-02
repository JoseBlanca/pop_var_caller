//! The detection on made-up cohorts, where what each sample carries is known. The reads and the
//! depth of every sample are drawn at random from a fixed seed.

use std::ops::Range;

use super::chain::STATES;
use super::cohort::WindowSums;
use super::covered_depth::reads_a_base;
use super::evidence::{CandidateSite, SampleEvidence, SeenShare};
use super::read_split::{capped_reads, chance_unseen};
use super::*;
use crate::float::{cos, exp_m1, ln, powi};
use crate::splitmix::splitmix64;
use crate::window_coverage::MIN_WINDOW_POSITIONS;

mod from_disk;

const WINDOWS: usize = 1_600;
/// Windows of the segment the tests plant.
const PLANTED: Range<usize> = 700..760;
const READ_SPAN: f64 = 150.0;

/// Random draws from a seed.
struct Draws(u64);

impl Draws {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(1);
        (splitmix64(self.0) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        (-2.0 * ln(1.0 - self.uniform())).sqrt() * cos(std::f64::consts::TAU * self.uniform())
    }
    fn count(&mut self, mean: f64) -> f64 {
        let (mut left, mut count) = (mean, 0.0);
        loop {
            left += ln(1.0 - self.uniform());
            if left < 0.0 {
                return count;
            }
            count += 1.0;
        }
    }
}

/// What a sample has over [`PLANTED`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum Planted {
    Nothing,
    /// Four copies: the duplication on both chromosomes.
    Duplication,
    /// One copy; one chromosome from a distant population.
    DistantChromosome,
    /// One copy; both chromosomes with the alternative allele at every site, a block from a distant
    /// population that inbreeding has fixed.
    HomozygousBlock,
    /// Some of another copy's reads: 3 in 10 of those here, over one copy's.
    Patch,
    /// Reads of many distant copies of a repeat, 1.6 times one copy's over one copy's, no copy with
    /// all of its reads: by site, the alternative allele has from none to half of the reads, and half
    /// of the carriers lack it.
    RepeatFamily,
    /// As [`Planted::Patch`], where each sample's own copy has either allele, as often: a common variant
    /// under another copy's reads.
    PatchOverVariant,
    /// An extra copy on each chromosome that varies from carrier to carrier: at each site it has the
    /// alternative allele in half of them, whatever the sample's own copy has.
    VaryingDuplication,
}

/// A cohort with one contig: the first `outbred` samples outbred, the others inbred.
struct MadeUpCohort {
    outbred: usize,
    planted: Vec<Planted>,
    /// The windows it is planted in, and the sites in each of them.
    at: Range<usize>,
    sites_a_window: u32,
    /// Variants in every window, at frequencies of 0.05 to 0.95; 0 for one a kilobase outside the
    /// planted segment, most of them rare.
    variants_a_window: u32,
    /// Reads a base, those without any counted.
    depth: f64,
    /// The share of the samples with one copy that are homozygous for the alternative allele where
    /// the copies differ.
    alternative_with_one_copy: f64,
    /// The spread of each sample's local depth bias, and over how many windows it holds.
    bias: f64,
    bias_windows: usize,
    seed: u64,
}

impl MadeUpCohort {
    fn new(planted: Vec<Planted>) -> Self {
        Self {
            outbred: 0,
            planted,
            at: PLANTED,
            sites_a_window: 5,
            variants_a_window: 0,
            depth: 10.0,
            alternative_with_one_copy: 0.0,
            bias: 0.05,
            bias_windows: 4,
            seed: 1,
        }
    }

    fn evidence(&self) -> PieceEvidence {
        self.evidence_with(&OneCopyDepth::for_tests(self.depth, self.bias))
    }

    /// The depth of one copy taken as `self.depth` reads a base, those without any counted: what
    /// the fit gives of shallow samples.
    fn detect_as_reads(&self) -> CohortSegments {
        let model = OneCopyDepth::for_tests(reads_a_base(self.depth), self.bias);
        let depths = vec![Some(model.clone()); self.planted.len()];
        detect_in(
            vec![self.evidence_with(&model)],
            &depths,
            &DetectionSettings::default(),
        )
    }

    fn evidence_with(&self, depth_model: &OneCopyDepth) -> PieceEvidence {
        let mut draws = Draws(self.seed << 32);
        // One variant a kilobase, and in the planted segment one base in 100 that differs between
        // the copies, or from the distant chromosome.
        let mut sites: Vec<(u32, Option<f64>)> = Vec::new();
        let spacing = (WINDOW_BP / self.sites_a_window).min(100);
        for window in 0..WINDOWS {
            let first = window as u32 * WINDOW_BP + 1;
            if self.at.contains(&window) {
                sites.extend((0..self.sites_a_window).map(|n| (first + n * spacing, None)));
            } else if self.variants_a_window == 0 && window % 2 == 0 {
                sites.push((first + 250, Some(powi(draws.uniform(), 2))));
            }
        }
        for variant in 0..WINDOWS as u32 * self.variants_a_window {
            // 40 bases from any site of the planted segment.
            let position = variant * (WINDOW_BP / self.variants_a_window) + 41;
            sites.push((position, Some(0.05 + 0.9 * draws.uniform())));
        }
        sites.sort_by_key(|&(position, _)| position);
        let mut evidence = PieceEvidence {
            windows: WINDOWS,
            core: 0..WINDOWS,
            sites: sites
                .iter()
                .map(|&(position, _)| CandidateSite {
                    position,
                    allele: 2,
                })
                .collect(),
            ..PieceEvidence::default()
        };
        evidence.index_sites();
        for (at, &planted) in self.planted.iter().enumerate() {
            let mut sample = SampleEvidence::default();
            let mut level = 1.0;
            let mut levels = Vec::new();
            for window in 0..WINDOWS {
                if window % self.bias_windows == 0 {
                    level = (1.0 + self.bias * draws.normal()).max(0.1);
                }
                let copies = match planted {
                    Planted::Duplication | Planted::VaryingDuplication
                        if self.at.contains(&window) =>
                    {
                        2.0
                    }
                    Planted::Patch | Planted::PatchOverVariant if self.at.contains(&window) => {
                        1.0 / 0.7
                    }
                    Planted::RepeatFamily if self.at.contains(&window) => 2.6,
                    _ => 1.0,
                };
                levels.push(level * copies);
                let bases = f64::from(WINDOW_BP);
                let reads = draws.count(self.depth * level * copies * bases / READ_SPAN);
                // The depth of a window is that of its bases with reads.
                let everywhere = reads * READ_SPAN / bases;
                let covered = (bases * -exp_m1(-everywhere)).round();
                let mean = if covered > 0.0 {
                    everywhere * bases / covered
                } else {
                    0.0
                };
                sample
                    .relative_depth
                    .push(if covered >= f64::from(MIN_WINDOW_POSITIONS) {
                        depth_model.relative(0.4, mean) as f32
                    } else {
                        f32::NAN
                    });
                sample.covered.push(covered as u16);
                sample.mean_reads.push(mean as f32);
                sample
                    .revealing_bases
                    .push((covered * (1.0 - chance_unseen(mean))) as f32);
                sample.faint_odds.push(0.0);
            }
            for &(position, frequency) in &sites {
                let window = ((position - 1) / WINDOW_BP) as usize;
                let alternative = match (frequency, planted) {
                    (Some(frequency), _) => {
                        let first = f64::from(u8::from(draws.uniform() < frequency));
                        let second = f64::from(u8::from(draws.uniform() < frequency));
                        if at < self.outbred {
                            0.5 * (first + second)
                        } else {
                            first
                        }
                    }
                    (None, Planted::Nothing) => {
                        f64::from(u8::from(draws.uniform() < self.alternative_with_one_copy))
                    }
                    (None, Planted::HomozygousBlock) => 1.0,
                    (None, Planted::Patch) => 0.3,
                    (None, Planted::RepeatFamily) => {
                        let share = 0.5 * Draws(u64::from(position)).uniform();
                        if draws.uniform() < 0.5 { share } else { 0.0 }
                    }
                    (None, Planted::PatchOverVariant) => {
                        0.3 + 0.7 * f64::from(u8::from(draws.uniform() < 0.5))
                    }
                    (None, Planted::VaryingDuplication) => {
                        let own = draws.uniform() < self.alternative_with_one_copy;
                        let extra = draws.uniform() < 0.5;
                        0.5 * (f64::from(u8::from(own)) + f64::from(u8::from(extra)))
                    }
                    (None, _) => 0.5,
                };
                let shown = 0.005 + 0.99 * alternative;
                let depth = self.depth * levels[window];
                sample.reads.push(capped_reads(
                    draws.count(depth * (1.0 - shown)),
                    draws.count(depth * shown),
                ));
            }
            evidence.samples.push(sample);
        }
        evidence
    }

    fn detect(&self) -> CohortSegments {
        self.detect_with(&DetectionSettings::default())
    }

    fn detect_with(&self, settings: &DetectionSettings) -> CohortSegments {
        let depths = vec![Some(OneCopyDepth::for_tests(self.depth, self.bias)); self.planted.len()];
        detect_in(vec![self.evidence()], &depths, settings)
    }
}

fn detect_in(
    mut contigs: Vec<PieceEvidence>,
    depths: &[Option<OneCopyDepth>],
    settings: &DetectionSettings,
) -> CohortSegments {
    for contig in &mut contigs {
        contig.measure_reachable();
    }
    let samples: Vec<(String, Option<String>)> = (0..depths.len())
        .map(|at| (format!("S{at}"), None))
        .collect();
    let whole = |at: usize| Piece {
        contig: ContigId(at as u32),
        blocks: 0..1,
        core: 0..1,
    };
    Fit {
        samples: &samples,
        depths,
        table: &ReadLikelihoodTable::new(),
        settings,
        rate_pieces: (0..contigs.len()).map(whole).collect(),
        pieces: (0..contigs.len()).map(whole).collect(),
        scratch: ScratchPool::default(),
    }
    .run(
        &mut |piece| Ok(contigs[piece.contig.get() as usize].clone()),
        &mut |_| {},
    )
    .expect("evidence in memory is always read")
}

/// The bases of a sample's segments inside [`PLANTED`], and outside it, over the planted ones.
fn cover(segments: &[Segment]) -> (f64, f64) {
    let window_bp = u64::from(WINDOW_BP);
    let (from, to) = (
        PLANTED.start as u64 * window_bp,
        PLANTED.end as u64 * window_bp,
    );
    let planted = (to - from) as f64;
    let (mut inside, mut all) = (0u64, 0u64);
    for segment in segments {
        all += segment.last + 1 - segment.first;
        inside += segment
            .last
            .min(to)
            .saturating_sub((segment.first - 1).max(from));
    }
    (inside as f64 / planted, (all - inside) as f64 / planted)
}

fn planted_in(carriers: usize, others: usize, kind: Planted) -> Vec<Planted> {
    let mut planted = vec![kind; carriers];
    planted.resize(carriers + others, Planted::Nothing);
    planted
}

/// **A duplication is found in its carriers and in no one else**, also where its copies differ at
/// bases that vary among the samples with one copy, 4 in 10 of them homozygous for the
/// alternative: a carrier's heterozygotes there look like common variants.
#[test]
fn a_duplication_is_found_though_its_differences_vary_in_the_others() {
    for alternative_with_one_copy in [0.0, 0.4] {
        let cohort = MadeUpCohort {
            alternative_with_one_copy,
            ..MadeUpCohort::new(planted_in(5, 15, Planted::Duplication))
        };
        let found = cohort.detect();
        for (at, sample) in found.samples.iter().enumerate() {
            let (inside, outside) = cover(&sample.duplicated);
            assert!(outside < 0.05, "{at}: {outside} outside");
            if at < 5 {
                assert!(inside > 0.95, "{at}: {inside} inside");
                assert!((sample.duplicated[0].copies - 4.0).abs() < 0.3);
                // The inbred genome goes on across the duplication.
                assert!(cover(&sample.inbred).0 > 0.95);
            } else {
                assert_eq!(inside, 0.0, "{at}");
            }
        }
    }
}

/// **Depth that drifts for tens of windows at a time is not a duplication.** Taken one by one, 40
/// windows at 1.3 times the depth would each count.
#[test]
fn depth_that_drifts_makes_no_duplication() {
    let cohort = MadeUpCohort {
        bias: 0.15,
        bias_windows: 40,
        depth: 30.0,
        ..MadeUpCohort::new(planted_in(0, 12, Planted::Nothing))
    };
    for sample in cohort.detect().samples {
        assert_eq!(sample.duplicated, [], "{}", sample.sample);
        assert!(
            sample.windows_per_depth > 5.0,
            "{}",
            sample.windows_per_depth
        );
    }
}

/// **Dense heterozygotes at one copy's depth are not a duplication, nor inbred**: a chromosome
/// from a distant population, in one sample and shared by several.
#[test]
fn a_distant_chromosome_at_normal_depth_is_neither_duplicated_nor_inbred() {
    for carriers in [1, 4] {
        for depth in [3.0, 10.0, 30.0] {
            let cohort = MadeUpCohort {
                depth,
                ..MadeUpCohort::new(planted_in(carriers, 12, Planted::DistantChromosome))
            };
            for (at, sample) in cohort.detect().samples.iter().enumerate() {
                assert_eq!(sample.duplicated, [], "{at} at {depth}");
                let (inbred, _) = cover(&sample.inbred);
                if at < carriers {
                    assert!(inbred < 0.05, "{at} at {depth}: {inbred}");
                } else {
                    assert!(inbred > 0.95, "{at} at {depth}: {inbred}");
                }
            }
        }
    }
}

/// **A duplication of one window that no carrier shows by itself is found when several carry it**,
/// in them and in no one else: alone, two differences in 500 bases are not enough.
#[test]
fn a_patch_too_short_for_one_sample_is_found_in_several() {
    let found_in = |carriers: usize| {
        let cohort = MadeUpCohort {
            at: 730..731,
            sites_a_window: 2,
            ..MadeUpCohort::new(planted_in(carriers, 20 - carriers, Planted::Patch))
        };
        let found = cohort.detect();
        for one in &found.samples[carriers..] {
            assert_eq!(one.duplicated, [], "{}", one.sample);
        }
        found.samples[..carriers]
            .iter()
            .filter(|one| {
                one.duplicated
                    .iter()
                    .any(|s| s.first <= 730 * 500 + 1 && s.last >= 731 * 500)
            })
            .count()
    };
    assert_eq!(found_in(1), 0);
    let found = found_in(8);
    assert!(found >= 6, "{found} of 8");
}

/// **A repeat family that most of the cohort has is duplicated**, though no copy places all of its
/// reads, so that the alternative is in few of them. With only whole extra copies in the model, the
/// sites spoke for common variants in outbred genome, and the more samples took that answer the
/// likelier it looked to the rest: at 3 reads one carrier had 65% of the stretch found, though its
/// depth is 2.6 times one copy's. The samples without the family have a few windows of it called at
/// this depth, under 1 in 20 on average.
#[test]
fn a_repeat_family_most_samples_have_is_duplicated() {
    let cohort = MadeUpCohort {
        depth: 3.0,
        sites_a_window: 70,
        ..MadeUpCohort::new(planted_in(42, 21, Planted::RepeatFamily))
    };
    let mut in_the_others = 0.0;
    for (at, sample) in cohort.detect().samples.iter().enumerate() {
        let (inside, outside) = cover(&sample.duplicated);
        if at < 42 {
            assert!(inside > 0.95, "{at}: {inside}");
        } else {
            in_the_others += inside / 21.0;
        }
        // One window more than the segment, of its 60, now and then.
        assert!(outside < 0.02, "{at}: {outside}");
    }
    assert!(in_the_others < 0.05, "{in_the_others}");
}

/// **A block that several samples share homozygous is not duplicated**, at 3 reads either, where a
/// homozygous site and two copies that differ look alike: that the carriers share it says only that
/// they share an ancestor.
#[test]
fn a_block_shared_homozygous_is_not_duplicated() {
    for depth in [3.0, 10.0, 30.0] {
        let cohort = MadeUpCohort {
            depth,
            ..MadeUpCohort::new(planted_in(7, 13, Planted::HomozygousBlock))
        };
        for sample in cohort.detect().samples {
            assert_eq!(sample.duplicated, [], "{} at {depth}", sample.sample);
        }
    }
}

/// **A sample homozygous for a block that others carry on one chromosome is inbred there**, at 3
/// reads too, where three alternative reads at a site do not rule out a heterozygote.
#[test]
fn a_block_is_inbred_where_it_is_homozygous_though_others_have_it_on_one_chromosome() {
    for depth in [3.0, 10.0] {
        let mut planted = planted_in(3, 17, Planted::DistantChromosome);
        planted[3] = Planted::HomozygousBlock;
        let cohort = MadeUpCohort {
            depth,
            ..MadeUpCohort::new(planted)
        };
        for (at, sample) in cohort.detect().samples.iter().enumerate() {
            assert_eq!(sample.duplicated, [], "{at} at {depth}");
            let (inbred, _) = cover(&sample.inbred);
            if at < 3 {
                assert!(inbred < 0.05, "{at} at {depth}: {inbred}");
            } else {
                assert!(inbred > 0.95, "{at} at {depth}: {inbred}");
            }
        }
    }
}

/// **In an outbred cohort, real heterozygotes close together are not a duplication**, though many
/// samples have them: half the reads show the variant, and the depth is one copy's. The windows where
/// they are planted are never called. Of the rest, at most 1 in 50,000 is, where a sample's depth is
/// high by chance.
#[test]
fn real_heterozygotes_of_an_outbred_cohort_are_not_a_duplication() {
    let (mut called, mut windows) = (0.0, 0.0);
    for depth in [10.0, 30.0] {
        for at in [730..731, 730..734, PLANTED] {
            let cohort = MadeUpCohort {
                outbred: 20,
                at: at.clone(),
                depth,
                ..MadeUpCohort::new(planted_in(6, 14, Planted::DistantChromosome))
            };
            windows += (20 * WINDOWS) as f64;
            for sample in cohort.detect().samples {
                let (inside, outside) = cover(&sample.duplicated);
                assert_eq!(inside, 0.0, "{} at {depth}", sample.sample);
                called += outside * PLANTED.len() as f64;
            }
        }
    }
    assert!(called * 50_000.0 <= windows, "{called} of {windows}");
}

/// **Nor are those of a diverse one, with 12 variants a kilobase, where 3 chromosomes in 10 have a block
/// from a distant population**: 3 samples on both, 12 on one. The other 15 lack the alternative allele at
/// every site of the block. Reads of copies elsewhere, in a place the samples lack, explained that better
/// than two chromosomes did, though all the samples had one copy's depth all along it; and
/// half of the reads from another copy, better than one distant chromosome.
#[test]
fn a_block_in_a_diverse_outbred_cohort_is_not_duplicated() {
    let mut planted = planted_in(12, 15, Planted::DistantChromosome);
    planted.extend([Planted::HomozygousBlock; 3]);
    for seed in 1..=4 {
        let cohort = MadeUpCohort {
            outbred: 30,
            variants_a_window: 6,
            at: 600..900,
            bias: 0.12,
            bias_windows: 60,
            seed,
            ..MadeUpCohort::new(planted.clone())
        };
        let windows: u64 = cohort
            .detect()
            .samples
            .iter()
            .flat_map(|sample| &sample.duplicated)
            .map(|segment| (segment.last + 1 - segment.first) / u64::from(WINDOW_BP))
            .sum();
        // 1 in 500.
        assert!(
            windows * 500 <= (30 * WINDOWS) as u64,
            "{windows} in cohort {seed}"
        );
    }
}

/// **One sample alone** has its duplication found, and nothing else.
#[test]
fn one_sample_alone_has_its_duplication_found() {
    let found = MadeUpCohort::new(vec![Planted::Duplication]).detect();
    let (inside, outside) = cover(&found.samples[0].duplicated);
    assert!(inside > 0.95 && outside < 0.05, "{inside} {outside}");
    let found = MadeUpCohort::new(vec![Planted::DistantChromosome]).detect();
    assert_eq!(found.samples[0].duplicated, []);
}

/// **An outbred sample has no inbred genome** among inbred ones, and its duplication is found. Alone,
/// with nobody to tell which bases vary, one variant a kilobase is too little to be sure: over
/// several draws a fifth of its genome is called inbred on average, and never as much as half.
#[test]
fn an_outbred_sample_has_no_inbred_genome() {
    for (others, on_average, at_most) in [(9, 0.01, 0.05), (0, 0.3, 0.5)] {
        let mut coefficients = Vec::new();
        for seed in 1..=8 {
            let cohort = MadeUpCohort {
                outbred: 1,
                seed,
                ..MadeUpCohort::new(planted_in(1, others, Planted::Duplication))
            };
            let found = cohort.detect();
            let outbred = &found.samples[0];
            assert!(cover(&outbred.duplicated).0 > 0.95);
            coefficients.push(outbred.inbreeding_coefficient);
            for inbred in &found.samples[1..] {
                assert!(inbred.inbreeding_coefficient > 0.95, "{inbred:?}");
            }
        }
        let mean = coefficients.iter().sum::<f64>() / 8.0;
        assert!(mean < on_average, "{coefficients:?}");
        assert!(
            coefficients.iter().all(|&one| one < at_most),
            "{coefficients:?}"
        );
    }
}

/// **A sample with no depth to judge by has no duplicated segment.**
#[test]
fn a_sample_without_depth_has_no_duplicated_segment() {
    let cohort = MadeUpCohort::new(planted_in(3, 5, Planted::Duplication));
    let mut depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 8];
    depths[0] = None;
    let mut evidence = cohort.evidence();
    evidence.samples[0].relative_depth.fill(f32::NAN);
    let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
    assert_eq!(found.samples[0].duplicated, []);
    assert!(cover(&found.samples[1].duplicated).0 > 0.95);
}

/// **The same result to the last bit whatever the order of the samples and the number of
/// threads.**
#[test]
fn neither_the_order_of_the_samples_nor_the_threads_change_the_result() {
    let cohort = MadeUpCohort {
        depth: 4.0,
        ..MadeUpCohort::new(planted_in(4, 9, Planted::Duplication))
    };
    let evidence = cohort.evidence();
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 13];
    let run = |evidence: &PieceEvidence, threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("a small pool")
            .install(|| {
                detect_in(
                    vec![evidence.clone()],
                    &depths,
                    &DetectionSettings::default(),
                )
            })
    };
    let one = run(&evidence, 1);
    assert_eq!(one, run(&evidence, 4));
    let mut reversed = evidence.clone();
    reversed.samples.reverse();
    let mut backwards = run(&reversed, 3);
    assert_eq!(backwards.rates, one.rates);
    backwards.samples.reverse();
    for (a, b) in one.samples.iter().zip(&mut backwards.samples) {
        b.sample.clone_from(&a.sample);
        assert_eq!(a, b);
    }
}

/// **Reading each piece again every round gives what holding them all does.**
#[test]
fn reading_the_pieces_again_every_round_gives_the_same_result() {
    let mut cohort = MadeUpCohort::new(planted_in(2, 4, Planted::Duplication));
    let first = cohort.evidence();
    cohort.seed = 2;
    let contigs = vec![first, cohort.evidence()];
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 6];
    let held = detect_in(contigs.clone(), &depths, &DetectionSettings::default());
    let again = detect_in(
        contigs,
        &depths,
        &DetectionSettings {
            most_bytes_held: 0,
            ..DetectionSettings::default()
        },
    );
    assert!(again.bytes_held < held.bytes_held);
    assert_eq!(held.samples, again.samples);
    assert_eq!(held.rates, again.rates);
}

/// The windows `from..to` of a contig's evidence, answering for `core`.
fn part_of(whole: &PieceEvidence, from: usize, to: usize, core: Range<usize>) -> PieceEvidence {
    let sites = whole.first_site[from]..whole.first_site[to];
    let mut part = PieceEvidence {
        starts_at: from,
        windows: to - from,
        core: core.start - from..core.end - from,
        sites: whole.sites[sites.clone()].to_vec(),
        ..PieceEvidence::default()
    };
    part.index_sites();
    for sample in &whole.samples {
        part.samples.push(SampleEvidence {
            reads: sample.reads[sites.clone()].to_vec(),
            relative_depth: sample.relative_depth[from..to].to_vec(),
            covered: sample.covered[from..to].to_vec(),
            mean_reads: sample.mean_reads[from..to].to_vec(),
            revealing_bases: sample.revealing_bases[from..to].to_vec(),
            unlisted: Vec::new(),
            faint_odds: sample.faint_odds[from..to].to_vec(),
        });
    }
    part.measure_reachable();
    part
}

/// **A duplication cut by the border between two pieces is one segment**, the one found with the
/// contig whole.
#[test]
fn a_duplication_across_two_pieces_is_one_segment() {
    let cohort = MadeUpCohort::new(planted_in(3, 7, Planted::Duplication));
    let mut evidence = cohort.evidence();
    evidence.measure_reachable();
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 10];
    let whole = detect_in(
        vec![evidence.clone()],
        &depths,
        &DetectionSettings::default(),
    );
    // The border is inside the planted segment.
    let border = PLANTED.start + 20;
    let halves = [
        part_of(&evidence, 0, border + 300, 0..border),
        part_of(&evidence, border - 300, WINDOWS, border..WINDOWS),
    ];
    let samples: Vec<(String, Option<String>)> =
        (0..10).map(|at| (format!("S{at}"), None)).collect();
    let piece = |at: u32| Piece {
        contig: ContigId(0),
        blocks: at..at + 1,
        core: at..at + 1,
    };
    let cut = Fit {
        samples: &samples,
        depths: &depths,
        table: &ReadLikelihoodTable::new(),
        settings: &DetectionSettings::default(),
        rate_pieces: vec![piece(9)],
        pieces: vec![piece(0), piece(1)],
        scratch: ScratchPool::default(),
    }
    .run(
        &mut |piece| {
            Ok(match piece.core.start {
                9 => evidence.clone(),
                at => halves[at as usize].clone(),
            })
        },
        &mut |_| {},
    )
    .expect("evidence in memory is always read");
    assert_eq!(cut.sites, whole.sites);
    for (one, other) in cut.samples.iter().zip(&whole.samples) {
        let ends = |segments: &[Segment]| -> Vec<(u64, u64)> {
            segments.iter().map(|s| (s.first, s.last)).collect()
        };
        assert_eq!(ends(&one.duplicated), ends(&other.duplicated));
        assert_eq!(ends(&one.inbred), ends(&other.inbred));
        assert!((one.inbreeding_coefficient - other.inbreeding_coefficient).abs() < 1e-3);
        assert!((one.switches_per_mb - other.switches_per_mb).abs() < 1e-2);
    }
}

/// **Where samples lack a place and only copies elsewhere give it reads, those are not
/// heterozygotes**: in the middle of an empty stretch that the others have, 5 windows with reads, half
/// of them with the alternative. The whole stretch is written as duplicated. The depths are those of
/// tomato accession SRS3394556 at 4.7535 Mb of chromosome 1, against one copy's.
#[test]
fn reads_in_a_place_the_sample_lacks_are_another_copys() {
    let cohort = MadeUpCohort {
        at: 728..733,
        depth: 20.0,
        ..MadeUpCohort::new(planted_in(3, 12, Planted::DistantChromosome))
    };
    let mut evidence = cohort.evidence();
    for sample in &mut evidence.samples[..3] {
        for window in PLANTED.filter(|window| !cohort.at.contains(window)) {
            sample.relative_depth[window] = f32::NAN;
            sample.covered[window] = 0;
            sample.mean_reads[window] = 0.0;
            sample.revealing_bases[window] = 0.0;
            for site in evidence.first_site[window]..evidence.first_site[window + 1] {
                sample.reads[site] = [0, 0];
            }
        }
        for (window, depth) in cohort.at.clone().zip([0.47, 0.72, 1.96, 1.74, 0.98]) {
            sample.relative_depth[window] *= depth;
            sample.mean_reads[window] *= depth;
            for site in evidence.first_site[window]..evidence.first_site[window + 1] {
                sample.reads[site] =
                    sample.reads[site].map(|reads| (f32::from(reads) * depth).round() as u8);
            }
        }
    }
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 15];
    let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
    for (at, sample) in found.samples.iter().enumerate() {
        let (inside, outside) = cover(&sample.duplicated);
        if at < 3 {
            assert!(inside > 0.95 && outside < 0.05, "{at}: {inside} {outside}");
        } else {
            assert_eq!(inside + outside, 0.0, "{at}");
        }
    }
}

/// **Two kilobases that give everybody half the depth do not cut a duplication**, though its carriers
/// have there what one copy has elsewhere.
#[test]
fn a_place_of_low_depth_does_not_cut_a_duplication() {
    let cohort = MadeUpCohort {
        depth: 20.0,
        ..MadeUpCohort::new(planted_in(5, 10, Planted::Duplication))
    };
    let mut evidence = cohort.evidence();
    for sample in &mut evidence.samples {
        for window in 728..732 {
            sample.relative_depth[window] *= 0.5;
            sample.mean_reads[window] *= 0.5;
        }
    }
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 15];
    let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
    for (at, sample) in found.samples.iter().enumerate() {
        let segments = sample.duplicated.len();
        assert_eq!(
            segments,
            usize::from(at < 5),
            "{at}: {:?}",
            sample.duplicated
        );
    }
}

/// **A window is low for everybody only as far as the samples agree**: half of them with a tenth of
/// the depth, whose copy is too different to map, tell nothing of the rest.
#[test]
fn some_samples_without_reads_do_not_make_a_window_low() {
    let sums = |depths: &[f64]| {
        let mut all = WindowSums::default();
        for &depth in depths {
            let mut inbred = [0; STATES];
            inbred[INBRED] = 255;
            all.add(&cohort::window_part(
                &inbred,
                None,
                SeenShare {
                    covered: 1.0,
                    revealed: 1.0,
                },
                depth,
                0.0,
                None,
                [1.0; 3],
            ));
        }
        all.shared_depth(1.0)
    };
    assert!(sums(&[0.5, 0.52, 0.48, 0.5, 0.55, 0.45, 0.5, 0.5]) < 0.75);
    assert!(sums(&[0.5]) > 0.95);
    assert!(sums(&[0.1, 0.1, 0.1, 0.1, 1.0, 1.0, 1.0, 1.0]) > 0.95);
}

/// **A distant chromosome over 30 kb is not reads of copies elsewhere**: every window of it has reads.
#[test]
fn a_long_block_with_reads_everywhere_is_not_a_place_the_sample_lacks() {
    let cohort = MadeUpCohort {
        depth: 20.0,
        ..MadeUpCohort::new(planted_in(3, 27, Planted::DistantChromosome))
    };
    for (at, sample) in cohort.detect().samples.iter().enumerate() {
        assert_eq!(sample.duplicated, [], "{at}");
    }
}

/// **A duplication says nothing of whether the genome around it is inbred.** The copies of a repeat
/// family differ from carrier to carrier, as the reference copy of a sample that is not inbred would,
/// and 260 windows of that added up: in one of these cohorts 3 carriers left it as not inbred.
#[test]
fn a_duplication_does_not_make_the_genome_around_it_look_outbred() {
    for seed in 1..=4 {
        let cohort = MadeUpCohort {
            at: 500..PLANTED.end,
            depth: 3.0,
            sites_a_window: 10,
            seed,
            ..MadeUpCohort::new(planted_in(30, 15, Planted::RepeatFamily))
        };
        for (at, sample) in cohort.detect().samples.iter().enumerate() {
            let (inbred, _) = cover(&sample.inbred);
            assert!(inbred > 0.95, "{at} of cohort {seed}: {inbred}");
        }
    }
}

/// **Another copy's reads over a common variant are found at 3 reads**, though each sample sees the
/// others' heterozygotes as that variant's. Before all the samples taught each other from the first
/// round, two of these cohorts had none of their 30 carriers found.
#[test]
fn a_patch_over_a_common_variant_is_found_at_three_reads() {
    let mut in_all = 0;
    for seed in 1..=8 {
        let cohort = MadeUpCohort {
            at: 730..731,
            sites_a_window: 2,
            depth: 3.0,
            seed,
            ..MadeUpCohort::new(planted_in(30, 30, Planted::PatchOverVariant))
        };
        let found = cohort.detect().samples[..30]
            .iter()
            .filter(|one| cover(&one.duplicated).0 > 0.0)
            .count();
        assert!(found >= 8, "{found} of 30 in cohort {seed}");
        in_all += found;
    }
    // Which carriers are found in one cohort depends on few reads: from 10 to 28 of the 30.
    assert!(in_all >= 160, "{in_all} of 240");
}

/// **A long duplication whose extra copies vary is not taken for genome that is not inbred**, which
/// explains one window's sites about as well. Where the choice between the two was made anew in each
/// window, less than two thirds of these blocks were found at 3 reads.
#[test]
fn a_long_duplication_that_varies_is_found_at_three_reads() {
    for seed in 1..=2 {
        let cohort = MadeUpCohort {
            at: 560..PLANTED.end,
            sites_a_window: 5,
            depth: 3.0,
            bias: 0.22,
            alternative_with_one_copy: 0.4,
            seed,
            ..MadeUpCohort::new(planted_in(25, 25, Planted::VaryingDuplication))
        };
        let found = cohort.detect().samples[..25]
            .iter()
            .map(|one| cover(&one.duplicated).0)
            .sum::<f64>()
            / 25.0;
        assert!(found > 0.85, "{found} in cohort {seed}");
    }
}

/// **In a shallow outbred cohort with nothing planted, almost nothing is called**: a hundred samples
/// at 1 read, whose depth drifts. The samples already called at a place and the evidence of them all
/// come from the same reads; where the two were added, the share called doubled in every round, and
/// four times as many windows were called here.
#[test]
fn shallow_outbred_samples_do_not_talk_one_another_into_a_duplication() {
    let cohort = MadeUpCohort {
        outbred: 100,
        depth: 1.0,
        variants_a_window: 1,
        bias: 0.2,
        bias_windows: 20,
        ..MadeUpCohort::new(planted_in(0, 100, Planted::Nothing))
    };
    let windows: u64 = cohort
        .detect_as_reads()
        .samples
        .iter()
        .flat_map(|sample| &sample.duplicated)
        .map(|segment| (segment.last + 1 - segment.first) / u64::from(WINDOW_BP))
        .sum();
    // 1 in 500; it is 1 in 1,000.
    assert!(windows * 500 <= (100 * WINDOWS) as u64, "{windows}");
}

/// **The extra copy can have an allele that its own chromosome does not**: at a common variant, half
/// of a carrier's reads of each allele say nothing against a duplication in inbred genome, where one
/// copy cannot give them.
#[test]
fn a_carriers_extra_copy_can_have_the_other_allele_of_a_common_variant() {
    let table = ReadLikelihoodTable::new();
    let rates = cohort::SiteRates {
        diversity: 1e-3,
        copy_divergence: 0.01,
        false_heterozygote: 1e-5,
        own_copy_share: 0.05,
    };
    let mut sums = cohort::SiteSums::default();
    let mut inbred = [0; STATES];
    inbred[INBRED] = 255;
    for reads in [[20, 0], [0, 20]] {
        for _ in 0..10 {
            sums.add(&cohort::site_part(&inbred, reads, table.of(reads), 0.5));
        }
    }
    // Five others that carry the duplication show the reference on all their copies.
    let mut carrier = [0; STATES];
    carrier[DUPLICATED_IN_INBRED + 1] = 255;
    for _ in 0..5 {
        sums.add(&cohort::site_part(
            &carrier,
            [40, 0],
            table.of([40, 0]),
            0.5,
        ));
    }
    let expectation =
        cohort::SiteExpectation::from_the_others(&sums, &cohort::SiteSums::default(), &rates);
    let judged = expectation.judge(table.of([20, 20]), &rates);
    let four_copies = judged.duplicated[0][1];
    // Half of the times the extra copy is not its own chromosome's, and half of those the two differ.
    assert!(four_copies > 0.1, "{four_copies}");
    assert!(judged.one_copy[0] < 0.02, "{:?}", judged.one_copy);
}

/// **How much of a window the samples have seen**: a window whose bases all can have reads, of which
/// 1 read a base covers 63 in 100; and one where only 60 can.
#[test]
fn what_can_have_reads_is_told_from_what_has_none_by_chance() {
    let sample = |covered: u16, reads: f64| SampleEvidence {
        covered: vec![covered],
        mean_reads: vec![reads_a_base(reads) as f32],
        revealing_bases: vec![
            (f64::from(covered) * (1.0 - chance_unseen(reads_a_base(reads)))) as f32,
        ],
        ..SampleEvidence::default()
    };
    let of = |samples: Vec<SampleEvidence>| {
        let mut evidence = PieceEvidence {
            windows: 1,
            samples,
            ..PieceEvidence::default()
        };
        evidence.measure_reachable();
        evidence
    };
    let shallow = of(vec![sample(316, 1.0), sample(290, 1.0), sample(340, 1.0)]);
    assert!(
        (shallow.reachable[0] - 500.0).abs() < 5.0,
        "{:?}",
        shallow.reachable
    );
    let narrow = of(vec![sample(60, 30.0), sample(38, 1.0)]);
    assert!(
        (narrow.reachable[0] - 60.0).abs() < 1.0,
        "{:?}",
        narrow.reachable
    );

    // A base of a carrier at 1 read hides a difference 6 times in 10 or more: it has no read 37 times
    // in 100, and one read shows the difference half of the times.
    let mut carrier = [0; STATES];
    carrier[DUPLICATED_IN_INBRED + 1] = 255;
    let mut sums = WindowSums::default();
    let part = cohort::window_part(
        &carrier,
        None,
        shallow.seen_share(&shallow.samples[0], 0),
        1.5,
        0.0,
        None,
        [1.0; 3],
    );
    sums.add(&part);
    assert!(
        (0.3..0.45).contains(&sums.chance_shown()),
        "{}",
        sums.chance_shown()
    );
    // Ten of them, nearly all.
    for _ in 0..9 {
        sums.add(&part);
    }
    assert!(sums.chance_shown() > 0.97, "{}", sums.chance_shown());
}

/// **Samples without reads do not hide the places that others lack**: three of 15 lack one but for a
/// piece where reads of copies elsewhere are placed. As many samples again without a read, each empty
/// everywhere, made every empty window look usual, and none of the three was found.
#[test]
fn samples_without_reads_do_not_hide_what_others_lack() {
    let cohort = MadeUpCohort {
        at: PLANTED.start + 28..PLANTED.start + 33,
        depth: 20.0,
        ..MadeUpCohort::new(planted_in(3, 12, Planted::DistantChromosome))
    };
    let mut evidence = cohort.evidence();
    let first_site = evidence.first_site.clone();
    let leave_without_reads = |sample: &mut SampleEvidence, window: usize| {
        sample.relative_depth[window] = f32::NAN;
        sample.covered[window] = 0;
        sample.mean_reads[window] = 0.0;
        sample.revealing_bases[window] = 0.0;
        sample.reads[first_site[window]..first_site[window + 1]].fill([0, 0]);
    };
    for sample in &mut evidence.samples[..3] {
        for window in PLANTED.filter(|window| !cohort.at.contains(window)) {
            leave_without_reads(sample, window);
        }
    }
    let mut without_reads = evidence.samples[3].clone();
    for window in 0..WINDOWS {
        leave_without_reads(&mut without_reads, window);
    }
    evidence.samples.resize(30, without_reads);
    let mut depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 15];
    depths.resize(30, None);
    let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
    for (at, sample) in found.samples.iter().enumerate() {
        let (inside, _) = cover(&sample.duplicated);
        if at < 3 {
            assert!(inside > 0.9, "{at}: {inside}");
        } else {
            assert_eq!(inside, 0.0, "{at}");
        }
    }
}

/// The chromosomes that a window's reads see of one sample: one where it is inbred, wherever it has a read;
/// otherwise twice the chance that both are among them, one at one read.
#[test]
fn chromosomes_are_counted_where_they_are_seen() {
    let mut inbred = [0; STATES];
    inbred[INBRED] = 255;
    let mut random = [0; STATES];
    random[INBRED + 1] = 255;
    let of = |states, covered, revealed| {
        let seen = SeenShare { covered, revealed };
        let part = cohort::window_part(states, None, seen, 1.0, 0.0, None, [1.0; 3]);
        cohort::real(part.chromosomes)
    };
    assert!((of(&inbred, 0.63, 0.3) - 0.63).abs() < 1e-5);
    assert!((of(&random, 1.0, 0.5) - 1.0).abs() < 1e-5);
    assert!((of(&random, 1.0, 0.999) - 1.998).abs() < 1e-5);
}

/// A piece of these windows, each of a sample that has the states `states_of` gives it and depth in
/// those that `has_depth`, read into segments and shares.
fn read_off(
    windows: usize,
    states_of: impl Fn(usize) -> [u8; STATES],
    has_depth: impl Fn(usize) -> bool,
) -> (Vec<Segment>, GenomeShares) {
    let mut sample = SampleEvidence::default();
    for window in 0..windows {
        sample.covered.push(500);
        sample
            .relative_depth
            .push(if has_depth(window) { 2.0 } else { f32::NAN });
    }
    let evidence = PieceEvidence {
        windows,
        core: 0..windows,
        samples: vec![sample],
        ..PieceEvidence::default()
    };
    let posterior: Vec<[f64; STATES]> = (0..windows)
        .map(|window| states_of(window).map(|p| f64::from(p) / 255.0))
        .collect();
    let mut found = [nothing_found()];
    let mut open = [OpenSegments::default()];
    let mut shares = GenomeShares::default();
    add_segments(
        &mut found[0],
        &mut open[0],
        &mut shares,
        ContigId(0),
        &track::StateTrack::of(&posterior),
        &evidence,
        0,
    );
    close_all(&mut open, &mut found);
    let [found] = found;
    (found.duplicated, shares)
}

fn nothing_found() -> SampleSegments {
    SampleSegments {
        sample: "S".to_owned(),
        duplicated: Vec::new(),
        inbred: Vec::new(),
        coefficients: Vec::new(),
        inbreeding_coefficient: 0.0,
        switches_per_mb: 0.0,
        decided_share: 1.0,
        false_heterozygote_rate: 0.0,
        windows_per_depth: 1.0,
        no_depth: None,
    }
}

/// States with `inbred` 255ths of inbred genome with one copy, `duplicated` of an inbred
/// duplication, and the rest not inbred.
fn states_with(inbred: u8, duplicated: u8) -> [u8; STATES] {
    let mut states = [0; STATES];
    states[INBRED] = inbred;
    states[DUPLICATED_IN_INBRED] = duplicated;
    states[chain::RANDOM] = 255 - inbred - duplicated;
    states
}

/// **A segment's probability and depth are means over its windows**, its depth over those that have one:
/// 10 windows duplicated with a probability of 0.8, 4 of them without depth.
#[test]
fn a_segment_is_described_by_the_means_of_its_windows() {
    let (duplicated, _) = read_off(
        30,
        |window| {
            if (10..20).contains(&window) {
                states_with(51, 204)
            } else {
                states_with(255, 0)
            }
        },
        |window| !(12..16).contains(&window),
    );
    let [segment] = duplicated[..] else {
        panic!("one segment: {duplicated:?}");
    };
    assert_eq!((segment.first, segment.last), (5_001, 10_000));
    assert!((segment.probability - 0.8).abs() < 1e-9, "{segment:?}");
    assert!((segment.relative_depth - 2.0).abs() < 1e-9, "{segment:?}");
}

/// **A window counts as decided where its inbreeding is known to 9 in 10**, either way: here in 20 of
/// 30. Segments of which too little is decided are not trusted.
#[test]
fn undecided_windows_are_counted_and_make_segments_untrusted() {
    let (_, shares) = read_off(
        30,
        |window| states_with([250, 5, 150][window / 10], 0),
        |_| true,
    );
    assert_eq!((shares.windows, shares.decided), (30.0, 20.0));
    let trusted = |decided_share: f64| {
        SampleSegments {
            decided_share,
            ..nothing_found()
        }
        .inbred_segments_are_trusted()
    };
    assert!(trusted(1.0));
    assert!(!trusted(shares.decided / shares.windows));
}

/// **The duplicated part of the genome does not lower the inbreeding coefficient**: a sample inbred
/// everywhere that has 3 windows in 4 duplicated.
#[test]
fn the_inbreeding_coefficient_is_of_the_genome_with_one_copy() {
    let cohort = MadeUpCohort {
        at: 200..1_400,
        ..MadeUpCohort::new(planted_in(2, 6, Planted::Duplication))
    };
    for (at, sample) in cohort.detect().samples.iter().enumerate() {
        let duplicated: u64 = sample
            .duplicated
            .iter()
            .map(|it| it.last + 1 - it.first)
            .sum();
        assert_eq!(duplicated > 500_000, at < 2, "{at}: {duplicated}");
        let coefficient = sample.inbreeding_coefficient;
        assert!(coefficient > 0.95, "{at}: {coefficient}");
    }
}

/// **A segment ends where the pieces read stop**, though the next piece of the same contig, a megabase
/// further on, goes on as it was.
#[test]
fn a_segment_does_not_go_over_ground_that_was_not_read() {
    let cohort = MadeUpCohort::new(planted_in(0, 4, Planted::Nothing));
    let mut evidence = cohort.evidence();
    evidence.measure_reachable();
    let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 4];
    let samples: Vec<(String, Option<String>)> =
        (0..4).map(|at| (format!("S{at}"), None)).collect();
    let piece = |block: u32| Piece {
        contig: ContigId(0),
        blocks: block..block + 1,
        core: block..block + 1,
    };
    let found = Fit {
        samples: &samples,
        depths: &depths,
        table: &ReadLikelihoodTable::new(),
        settings: &DetectionSettings::default(),
        rate_pieces: vec![piece(0)],
        pieces: vec![piece(0), piece(2)],
        scratch: ScratchPool::default(),
    }
    .run(
        &mut |piece| {
            let mut evidence = evidence.clone();
            evidence.starts_at = piece.first_window();
            for site in &mut evidence.sites {
                site.position += piece.first_window() as u32 * WINDOW_BP;
            }
            Ok(evidence)
        },
        &mut |_| {},
    )
    .expect("evidence in memory is always read");
    for sample in &found.samples {
        let ends: Vec<(u64, u64)> = sample.inbred.iter().map(|it| (it.first, it.last)).collect();
        assert_eq!(ends, [(1, 800_000), (2_000_001, 2_800_000)]);
    }
}
