//! Which sites break a sample's inbred stretches up? Refits the shipped model on a cohort's stored
//! genotype likelihoods, with the sites changed four ways. Measurement only.
//! usage: inbred_stretch_probe <pl.bin> <names> <out prefix>
#![allow(
    clippy::disallowed_methods,
    reason = "a measurement, outside the caller's promise of the same bits on every platform"
)]
use pop_var_caller::calling::local_inbreeding::model::{
    ChromosomeSites, Clusters, GenotypeFrequencySource, SampleAutozygosity, fit_sample,
    frequency_without_sample,
};
use std::io::Write;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

const N: usize = 63;
const REC: usize = 13 + 3 * N;

fn hw(p: f64, f: f64) -> [f64; 3] {
    let q = 1.0 - p;
    [
        q * q * (1.0 - f) + q * f,
        2.0 * p * q * (1.0 - f),
        p * p * (1.0 - f) + p * f,
    ]
}
struct Site {
    pos: u64,
    l: Vec<[u8; 3]>,
    freq: f64,
}

fn parallel<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let out = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..6 {
            s.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let r = f(i);
                    out.lock().unwrap().push((i, r));
                }
            });
        }
    });
    let mut v = out.into_inner().unwrap();
    v.sort_by_key(|x| x.0);
    v.into_iter().map(|x| x.1).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let raw = std::fs::read(&a[1]).unwrap();
    let names: Vec<String> = std::fs::read_to_string(&a[2])
        .unwrap()
        .lines()
        .map(String::from)
        .collect();
    let t: [f64; 256] = std::array::from_fn(|x| 10f64.powf(-(x as f64) / 10.0));
    let lk = |b: [u8; 3]| b.map(|x| t[x as usize]);
    // the first pass's frequency: random mating, F = 0; sites under half an expected copy left out
    let recs: Vec<&[u8]> = raw.chunks_exact(REC).collect();
    let mut sites: Vec<Site> = parallel(recs.len().div_ceil(4096), |c| {
        recs[c * 4096..((c + 1) * 4096).min(recs.len())]
            .iter()
            .filter_map(|r| {
                let l: Vec<[u8; 3]> = r[13..]
                    .chunks_exact(3)
                    .map(|b| [b[0], b[1], b[2]])
                    .collect();
                let seen: Vec<[f64; 3]> =
                    l.iter().filter(|b| **b != [0; 3]).map(|b| lk(*b)).collect();
                if seen.is_empty() {
                    return None;
                }
                let n = seen.len() as f64;
                let mut p = 0.2;
                for _ in 0..200 {
                    let g = hw(p, 0.0);
                    let e: f64 = seen
                        .iter()
                        .map(|x| {
                            let w = [x[0] * g[0], x[1] * g[1], x[2] * g[2]];
                            (w[1] + 2.0 * w[2]) / (w[0] + w[1] + w[2])
                        })
                        .sum();
                    let new = (e / (2.0 * n)).clamp(1e-6, 1.0 - 1e-6);
                    let d = (new - p).abs();
                    p = new;
                    if d < 1e-7 {
                        break;
                    }
                }
                (2.0 * n * p >= 0.5).then(|| Site {
                    pos: u64::from_le_bytes(r[..8].try_into().unwrap()),
                    l,
                    freq: p,
                })
            })
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();
    sites.dedup_by_key(|s| s.pos);
    println!("sites {}", sites.len());
    let scored: Vec<f64> = sites
        .iter()
        .map(|s| s.l.iter().filter(|b| **b != [0; 3]).count() as f64)
        .collect();
    let run = |label: &str,
               change: &(dyn Fn(usize, usize, [f64; 3]) -> Option<[f64; 3]> + Sync)|
     -> Vec<SampleAutozygosity> {
        let fits = parallel(N, |j| {
            let mut c = ChromosomeSites::default();
            for (i, s) in sites.iter().enumerate() {
                if s.l[j] == [0; 3] {
                    continue;
                }
                let l = lk(s.l[j]);
                let Some(m) = change(i, j, l) else { continue };
                c.positions.push(s.pos);
                c.frequencies
                    .push(frequency_without_sample(s.freq, scored[i], l));
                c.likelihoods.push(m);
            }
            let chromosomes = [c];
            let r = fit_sample(
                &chromosomes,
                GenotypeFrequencySource::CohortFrequency,
                Clusters::Modelled,
            );
            // non-inbred stretches: runs of sites at a probability under one half
            let mut runs = Vec::new();
            let mut from = None;
            for (k, &p) in r.leave_one_out_autozygous_probability[0].iter().enumerate() {
                let x = chromosomes[0].positions[k];
                if p < 0.5 {
                    let e = from.get_or_insert((x, x, 0usize));
                    e.1 = x;
                    e.2 += 1;
                } else if let Some(e) = from.take() {
                    runs.push(e);
                }
            }
            runs.extend(from);
            (r, runs)
        });
        let mut o = std::fs::File::create(format!("{}.{label}.tsv", a[3])).unwrap();
        let mut b = std::fs::File::create(format!("{}.{label}.runs.tsv", a[3])).unwrap();
        let (mut ok, mut floor, mut sw) = (0, 0, Vec::new());
        for (j, (r, runs)) in fits.iter().enumerate() {
            let trusted = r.expected_switches_per_mb <= 5.0 && r.decided_share >= 0.75;
            ok += usize::from(trusted);
            floor += usize::from(r.fit.non_autozygous_segment_bp <= 50_000.5);
            sw.push(r.expected_switches_per_mb);
            writeln!(
                o,
                "{}\t{}\t{:.0}\t{:.0}\t{:.0}\t{:.0}\t{:.5}\t{:.4}\t{:.4}\t{:.3}\t{:.2e}",
                names[j],
                if trusted { "segments" } else { "untrustworthy" },
                r.fit.autozygous_segment_bp,
                r.fit.non_autozygous_segment_bp,
                r.fit.cluster_bp,
                r.fit.cluster_gap_bp,
                r.realised_autozygous_share,
                r.realised_cluster_share,
                r.decided_share,
                r.expected_switches_per_mb,
                r.fit.false_heterozygote_rate
            )
            .unwrap();
            for e in runs {
                writeln!(b, "{}\t{}\t{}\t{}", names[j], e.0, e.1, e.2).unwrap();
            }
        }
        sw.sort_by(f64::total_cmp);
        println!(
            "{label}: trusted {ok} of {N}; non-inbred length at 50 kb {floor}; switches/Mb median {:.2} max {:.2}",
            sw[N / 2],
            sw[N - 1]
        );
        fits.into_iter().map(|x| x.0).collect()
    };
    let base = run("base", &|_, _, l| Some(l));
    let f: Vec<f64> = base
        .iter()
        .map(|r| 0.99 * r.realised_autozygous_share)
        .collect();
    // each site: expected and found heterozygotes a sample; and the false-heterozygote rate the cohort shows
    let per: Vec<(Vec<f32>, Vec<f32>, f64, Vec<f32>)> = parallel(sites.len().div_ceil(2048), |c| {
        (c * 2048..((c + 1) * 2048).min(sites.len()))
            .map(|i| {
                let s = &sites[i];
                let (mut ex, mut fo) = (vec![0f32; N], vec![0f32; N]);
                let mut em: Vec<(usize, f64, f64)> = Vec::new();
                for j in 0..N {
                    if s.l[j] == [0; 3] {
                        continue;
                    }
                    let l = lk(s.l[j]);
                    let g = hw(s.freq, f[j]);
                    let e: f64 = (0..3).map(|k| l[k] * g[k]).sum();
                    ex[j] = g[1] as f32;
                    fo[j] = (l[1] * g[1] / e) as f32;
                    em.push((j, e, l[1]));
                }
                let mut r: f64 = 0.05;
                for _ in 0..60 {
                    r = em
                        .iter()
                        .map(|x| r * x.2 / (r * x.2 + (1.0 - r) * x.1))
                        .sum::<f64>()
                        / em.len() as f64;
                }
                let mut resp = vec![0f32; N];
                for x in &em {
                    resp[x.0] = (r * x.2 / (r * x.2 + (1.0 - r) * x.1)) as f32;
                }
                (ex, fo, em.len() as f64, resp)
            })
            .collect::<Vec<_>>()
    })
    .into_iter()
    .flatten()
    .collect();
    let tot: Vec<(f64, f64, f64)> = per
        .iter()
        .map(|p| {
            (
                p.0.iter().map(|x| *x as f64).sum(),
                p.1.iter().map(|x| *x as f64).sum(),
                p.3.iter().map(|x| *x as f64).sum(),
            )
        })
        .collect();
    // more heterozygotes among the others than a Poisson count of the expected number gives in 1,000
    let excess = |i: usize, j: usize| {
        let (e, o) = (tot[i].0 - per[i].0[j] as f64, tot[i].1 - per[i].1[j] as f64);
        let k = o.round() as usize;
        if k < 2 {
            return false;
        }
        let (mut term, mut cdf) = ((-e).exp(), 0.0);
        for m in 0..k {
            cdf += term;
            term *= e / (m + 1) as f64;
        }
        1.0 - cdf < 1e-3
    };
    let ex_all = (0..sites.len()).filter(|&i| excess(i, 0)).count();
    println!(
        "sites with an excess of heterozygotes among the others (seen from the first sample): {ex_all}"
    );
    run("excess_out", &|i, j, l| (!excess(i, j)).then_some(l));
    let share = ex_all as f64 / sites.len() as f64;
    run("random_out", &|i, _, l| {
        let h = (i as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let h = (h ^ (h >> 31)).wrapping_mul(0xBF58_476D_1CE4_E5B9) >> 11;
        (h as f64 / (1u64 << 53) as f64 >= share).then_some(l)
    });
    run("site_rate", &|i, j, l| {
        let r = ((tot[i].2 - per[i].3[j] as f64) / (per[i].2 - 1.0).max(1.0)).clamp(0.0, 1.0);
        Some(l.map(|x| (1.0 - r) * x + r * l[1]))
    });
}
