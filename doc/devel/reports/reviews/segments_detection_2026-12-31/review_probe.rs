use super::super::chain::{ChainScratch, PATCHES, RANDOM, STATES};
use super::super::cohort::{SiteExpectation, SiteRates, SiteSums, site_part};
use super::super::covered_depth::reads_a_base;
use super::super::read_split::{DUPLICATED_KINDS, PATCH_SHARES, ReadLikelihood};
use super::super::track::StateTrack;
use super::*;
use crate::types::Position;
use crate::window_coverage::{WindowCoverageAccumulator, WindowCoverageConfig};

fn ones() -> ReadLikelihood {
    ReadLikelihood {
        one_copy: [1.0; 3],
        duplicated: [[[1.0; 3]; 2]; DUPLICATED_KINDS],
        patch_at: [[[1.0; 3]; 2]; PATCH_SHARES],
    }
}

/// Reads that say nothing must leave every state as likely.
#[test]
fn p1_reads_that_say_nothing_favour_no_state() {
    let table = ReadLikelihoodTable::new();
    let rates = SiteRates { diversity: 1e-3, copy_divergence: 0.01, false_heterozygote: 0.0, own_copy_share: 0.05 };
    for (alt, refs, carriers) in [(0, 20, 0), (4, 16, 0), (10, 10, 0), (10, 10, 5), (0, 20, 5)] {
        let mut sums = SiteSums::default();
        let mut inbred = [0; STATES];
        inbred[INBRED] = 255;
        let mut dup = [0; STATES];
        dup[DUPLICATED_IN_INBRED + 1] = 255;
        for _ in 0..alt { sums.add(&site_part(&inbred, [0, 20], table.of([0, 20]), 0.5)); }
        for _ in 0..refs { sums.add(&site_part(&inbred, [20, 0], table.of([20, 0]), 0.5)); }
        let f = sums.frequency(1e-3);
        for _ in 0..carriers { sums.add(&site_part(&dup, [20, 20], table.of([20, 20]), f)); }
        let e = SiteExpectation::from_the_others(&sums, &SiteSums::default(), &rates);
        let j = e.judge(&ones(), &rates);
        println!("alt {alt} ref {refs} carriers {carriers}: one copy {:?} distant_in_random {:.3} fixed {:.3} dup {:.3}/{:.3} patch {:.3}/{:.3}",
            j.one_copy, j.distant_in_random, j.fixed, j.duplicated[0][1], j.duplicated[1][1], j.patch[0][0], j.patch[1][0]);
    }
}

#[test]
fn p2_halfway_steps_reach_nothing() {
    let mut start = vec![[0.0; STATES]; 1];
    start[0][INBRED] = 0.5;
    for s in DUPLICATED_IN_INBRED..DUPLICATED_IN_INBRED + 25 { start[0][s] = 0.02; }
    let mut track = StateTrack::of(&start);
    for _ in 0..30 {
        let mut now = vec![[0.0; STATES]; 1];
        now[0][INBRED] = 1.0;
        track.halve_the_way(&mut now);
        track = StateTrack::of(&now);
    }
    let (_, s) = track.range(0, 1).next().unwrap();
    println!("after 30 halfway steps to certainty of inbred: inbred {} duplicated {}/255 sum {}", s[INBRED], cohort::duplicated(s), s.iter().map(|&p| u32::from(p)).sum::<u32>());
}

/// Real reads placed at random: what a one-copy window looks like after the whole path.
#[test]
fn p3_real_reads() {
    for lambda in [0.3, 0.6, 1.0, 2.0, 3.0, 10.0, 30.0, 300.0] {
        let mut d = Draws(77 << 32);
        let span = 150usize;
        let bases = 3_000_000usize;
        let mut cov = vec![0i32; bases + span + 1];
        let mut at = 0.0f64;
        loop {
            at += -(1.0 - d.uniform()).ln() * span as f64 / lambda;
            if at >= bases as f64 { break; }
            cov[at as usize] += 1;
            cov[at as usize + span] -= 1;
        }
        let mut acc = WindowCoverageAccumulator::new(WindowCoverageConfig::SHIPPED);
        let mut run = 0i32;
        let mut windows = vec![(0u32, 0u64); bases / 500];
        for p in 0..bases {
            run += cov[p];
            let base = if p % 5 < 2 { b'G' } else { b'A' };
            acc.observe(ContigId(0), Position(p as u64 + 1), base, run as u32);
            while acc.pop_ready().is_some() {}
            if run > 0 { windows[p / 500].0 += 1; windows[p / 500].1 += run as u64; }
        }
        let (_, histogram) = acc.finish();
        let fit = OneCopyDepth::fit(&histogram);
        let Ok(fit) = fit else { println!("{lambda}: no fit {:?}", fit.err()); continue };
        let (mut n, mut s, mut s2, mut z, mut z2, mut lr) = (0.0f64, 0.0, 0.0, 0.0, 0.0, 0.0);
        let mut over = 0.0;
        let scatter = super::super::depth::DepthScatter { windows_per_depth: 1.0, neighbours_alike: 0.0, variance_factor: 1.0 };
        for &(c, sum) in &windows {
            if c < 50 { continue; }
            let r = fit.relative(0.4, sum as f64 / f64::from(c));
            let dev = fit.deviation(r, f64::from(c));
            let f = fit.fit_of(r, f64::from(c), &scatter, None);
            n += 1.0; s += r; s2 += r * r; z += dev; z2 += dev * dev; lr += f.alone[2] / f.alone[0];
            over += f64::from(u8::from(f.alone[2] / f.alone[0] > 20.0));
        }
        let m = s / n;
        println!("depth {lambda}: windows {n}, copies' worth mean {m:.3} sd {:.3}; deviation mean {:.3} sq {:.3}; mean likelihood ratio 3 copies/one {:.3}; ratio>20 in {:.4}; {}",
            (s2 / n - m * m).sqrt(), z / n, z2 / n, lr / n, over / n, reads_a_base(lambda));
    }
}

/// The first pass's pieces on a genome in many short contigs.
#[test]
fn p4_pieces_of_short_contigs() {
    for (count, length) in [(1u32, 200_000_000u32), (20_000, 10_000), (200_000, 1_000)] {
        let contigs: Vec<(ContigId, u32)> = (0..count).map(|c| (ContigId(c), length)).collect();
        let pieces = pieces::spread(pieces::cut(&contigs, RATE_PIECE_MB, 0), 20);
        let bases: u64 = pieces.iter().map(|p| u64::from(p.bases(length).1)).sum();
        println!("{count} contigs of {length}: first pass uses {} pieces, {bases} bases", pieces.len());
    }
}

/// A cohort cut into contigs of `n` windows: what the first pass measures.
#[test]
fn p5_short_contigs_cohort() {
    for bias_windows in [4usize] {
        let cohort = MadeUpCohort { bias: 0.15, bias_windows, depth: 30.0, ..MadeUpCohort::new(planted_in(5, 7, Planted::Duplication)) };
        let evidence = cohort.evidence();
        let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 12];
        let samples: Vec<(String, Option<String>)> = (0..12).map(|at| (format!("S{at}"), None)).collect();
        for size in [1600usize, 20, 8, 2] {
            let parts: Vec<PieceEvidence> = (0..WINDOWS / size).map(|c| { let mut e = part_of(&evidence, c * size, (c + 1) * size, c * size..(c + 1) * size); e.starts_at = 0;
                for s in &mut e.sites { s.position -= (c * size) as u32 * WINDOW_BP; } e.index_sites(); e }).collect();
            let all: Vec<Piece> = (0..parts.len()).map(|c| Piece { contig: ContigId(c as u32), blocks: 0..1, core: 0..1 }).collect();
            for wanted in [20usize, 100_000] {
                let found = Fit { samples: &samples, depths: &depths, table: &ReadLikelihoodTable::new(), settings: &DetectionSettings::default(),
                    rate_pieces: pieces::spread(all.clone(), wanted), pieces: all.clone() }
                    .run(&mut |p| Ok(parts[p.contig.get() as usize].clone()), &mut |_| {}).unwrap();
                let planted: f64 = (0..5).map(|s| found.samples[s].duplicated.iter().filter(|x| { let w = x.contig.get() as usize * size; size == WINDOWS || (700..760).contains(&w) }).map(|x| (x.last + 1 - x.first) as f64 / 500.0).sum::<f64>()).sum();
                let all_dup: f64 = found.samples.iter().flat_map(|s| &s.duplicated).map(|x| (x.last + 1 - x.first) as f64 / 500.0).sum();
                println!("contigs of {size} windows, first pass on {wanted}: windows per depth {:.2}, dup start {:.2e}, F {:.3}, duplicated windows {all_dup} of which planted {planted} (300)",
                    found.samples[7].windows_per_depth, found.rates.duplication_start, found.samples[7].inbreeding_coefficient);
            }
        }
    }
}

fn detect_at(cohort: &MadeUpCohort) -> CohortSegments {
    // The fixture's own depth is taken as reads a covered base; here it is reads a base.
    let model = OneCopyDepth::for_tests(reads_a_base(cohort.depth), cohort.bias);
    let mut evidence = MadeUpCohort { planted: cohort.planted.clone(), at: cohort.at.clone(), ..*cohort }.evidence_with(&model);
    evidence.index_sites();
    detect_in(vec![evidence], &vec![Some(model); cohort.planted.len()], &DetectionSettings::default())
}
/// Sizes and depths.
#[test]
fn p6_range() {
    for depth in [1.0, 3.0, 30.0, 300.0] {
        for (carriers, others) in [(1usize, 0usize), (1, 1), (1, 2), (2, 1), (0, 5), (1, 4), (5, 0), (0, 40), (5, 35)] {
            let cohort = MadeUpCohort { depth, ..MadeUpCohort::new(planted_in(carriers, others, Planted::Duplication)) };
            let found = detect_at(&cohort);
            let c: Vec<(f64, f64)> = found.samples.iter().map(|s| cover(&s.duplicated)).collect();
            let inside = c[..carriers].iter().map(|x| x.0).sum::<f64>() / carriers.max(1) as f64;
            let wrong: f64 = c[carriers..].iter().map(|x| x.0 * 60.0).sum::<f64>() + c.iter().map(|x| x.1 * 60.0).sum::<f64>();
            println!("depth {depth} carriers {carriers} others {others}: found {inside:.3}, wrong windows {wrong:.0}, F min {:.3}, trusted {}", found.samples.iter().map(|s| s.inbreeding_coefficient).fold(1.0, f64::min), found.samples.iter().filter(|s| s.inbred_segments_are_trusted()).count());
        }
    }
}

/// The same sample several times over: a technical replicate.
#[test]
fn p7_clones() {
    for (carriers, copies) in [(0usize, 2usize), (1, 2), (0, 5), (5, 5)] {
        let cohort = MadeUpCohort { bias: 0.15, bias_windows: 20, depth: 30.0, ..MadeUpCohort::new(vec![if carriers > 0 { Planted::Duplication } else { Planted::Nothing }]) };
        let mut evidence = cohort.evidence();
        let one = evidence.samples[0].clone();
        evidence.samples = vec![one; copies];
        let depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); copies];
        let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
        println!("clones {copies} dup {}: own/shared {}, found {:?}", carriers > 0, found.rates.own_over_shared_depth, found.samples.iter().map(|s| cover(&s.duplicated)).collect::<Vec<_>>());
    }
}
#[allow(dead_code)]
fn unused(_: ChainScratch) { let _ = (PATCHES, RANDOM); }

/// Samples without any read beside a place that some samples lack.
#[test]
fn q1_samples_without_reads() {
    for empty in [0usize, 1, 5, 15] {
        let cohort = MadeUpCohort { at: 728..733, depth: 20.0, ..MadeUpCohort::new(planted_in(3, 12, Planted::DistantChromosome)) };
        let mut evidence = cohort.evidence();
        for sample in &mut evidence.samples[..3] {
            for window in PLANTED.filter(|window| !cohort.at.contains(window)) {
                sample.relative_depth[window] = f32::NAN;
                sample.covered[window] = 0; sample.mean_reads[window] = 0.0; sample.revealing_bases[window] = 0.0;
                for site in evidence.first_site[window]..evidence.first_site[window + 1] { sample.reads[site] = [0, 0]; }
            }
        }
        let mut none = evidence.samples[3].clone();
        none.reads.fill([0, 0]); none.relative_depth.fill(f32::NAN); none.covered.fill(0); none.mean_reads.fill(0.0); none.revealing_bases.fill(0.0);
        let mut depths = vec![Some(OneCopyDepth::for_tests(cohort.depth, cohort.bias)); 15];
        for _ in 0..empty { evidence.samples.push(none.clone()); depths.push(None); }
        let found = detect_in(vec![evidence], &depths, &DetectionSettings::default());
        println!("samples without reads {empty}: lacking samples found {:?}; the empty ones F {:?}", found.samples[..3].iter().map(|s| cover(&s.duplicated)).collect::<Vec<_>>(),
            found.samples[15..].first().map(|s| (s.inbreeding_coefficient, s.decided_share, s.inbred.len(), s.duplicated.len(), s.inbred_segments_are_trusted())));
    }
}

/// Nothing planted: windows called, by depth.
#[test]
fn q2_nothing_planted() {
    for (outbred, variants) in [(0usize, 0u32), (40, 0)] {
        for depth in [1.0, 3.0, 10.0, 30.0, 100.0, 300.0] {
            let mut wrong = Vec::new();
            for seed in 1..=3 {
                let found = detect_at(&MadeUpCohort { depth, seed, outbred, variants_a_window: variants, ..MadeUpCohort::new(planted_in(0, 40, Planted::Nothing)) });
                wrong.push(found.samples.iter().flat_map(|s| s.duplicated.iter().map(|x| ((x.last + 1 - x.first) / 500, (x.relative_depth * 100.0).round(), x.copies.round()))).collect::<Vec<_>>());
            }
            println!("outbred {outbred} depth {depth}: {} windows of 192000: {:?}", wrong.iter().flatten().map(|x| x.0).sum::<u64>(), wrong.iter().flatten().take(8).collect::<Vec<_>>());
        }
    }
}

/// A shallow sample among deep ones and the other way about.
#[test]
fn q3_mixed_depths() {
    for (few, many) in [(1.0, 30.0), (30.0, 1.0), (3.0, 30.0), (30.0, 3.0)] {
        // Samples 0..4 at `few`, two of them carriers; the rest at `many`, four of them carriers.
        let mut planted = planted_in(2, 2, Planted::Duplication);
        planted.extend(planted_in(4, 16, Planted::Duplication));
        let make = |depth: f64| { let c = MadeUpCohort { depth, ..MadeUpCohort::new(planted.clone()) }; let m = OneCopyDepth::for_tests(reads_a_base(depth), c.bias); (c.evidence_with(&m), m) };
        let (mut a, ma) = make(few);
        let (b, mb) = make(many);
        a.samples.truncate(4);
        a.samples.extend_from_slice(&b.samples[4..]);
        let mut depths = vec![Some(ma); 4];
        depths.resize(24, Some(mb));
        let found = detect_in(vec![a], &depths, &DetectionSettings::default());
        let c: Vec<(f64, f64)> = found.samples.iter().map(|s| cover(&s.duplicated)).collect();
        println!("4 at {few}, 20 at {many}: carriers {:?} {:?}; others' windows {:.0}", &c[..2], &c[4..8], c.iter().map(|x| x.1 * 60.0).sum::<f64>() + c[2..4].iter().chain(&c[8..]).map(|x| x.0 * 60.0).sum::<f64>());
    }
}
