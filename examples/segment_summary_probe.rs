//! What would a per-sample segment summary hold and cost? Reads one psp over a stretch of one
//! contig and reports (a) how well the reference reads at a position are inferred from the mean
//! depth of a short fixed window, at several window lengths, and (b) how many positions each
//! admission bar stores, in how many bytes, and how many of a list of known sites it loses.
//! Measurement only.
//! usage: segment_summary_probe <psp> <contig> <first> <last> <sites.tsv: position, class>
#![allow(clippy::disallowed_methods)]
use pop_var_caller::locus_generation::{LocusKind, ReadWitness};
use pop_var_caller::psp::PspReader;
use pop_var_caller::types::{ContigId, GenomePosition, Position};
use pop_var_caller::window_coverage::depth::{EvidenceForOneRecord, for_each_reported_depth};
use std::collections::BTreeMap;

/// Reference, A, C, G, T, insertion or deletion.
const ALLELES: usize = 6;

#[derive(Clone, Copy, Default)]
struct Seen {
    depth: u32,
    generic: bool,
    reads: [u32; ALLELES],
    ln_error: [f64; ALLELES],
}

impl Seen {
    fn total(&self) -> u32 {
        self.reads.iter().sum()
    }
    fn top(&self) -> (usize, u32) {
        (1..ALLELES)
            .map(|a| (a, self.reads[a]))
            .max_by_key(|x| x.1)
            .unwrap()
    }
}

fn varint(mut v: u64, out: &mut Vec<u8>) {
    while v >= 128 {
        out.push(v as u8 | 128);
        v >>= 7;
    }
    out.push(v as u8);
}
fn zigzag(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}
fn packed(columns: &[Vec<u8>]) -> usize {
    columns
        .iter()
        .map(|c| zstd::bulk::compress(c, 3).unwrap().len())
        .sum()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut psp = PspReader::open(std::path::Path::new(&a[1])).unwrap();
    let contig = psp
        .header()
        .contigs
        .iter()
        .position(|c| c.name == a[2])
        .unwrap() as u32;
    let (first, last): (u64, u64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let megabases = (last - first + 1) as f64 / 1e6;
    let mut seen = vec![Seen::default(); (last - first + 1) as usize];
    let at = GenomePosition {
        contig: ContigId(contig),
        position: Position(first),
    };
    for record in psp.records_from(at).unwrap() {
        let record = record.unwrap().record.unwrap();
        if record.region.contig.get() != contig || record.region.start.get() > last {
            break;
        }
        for_each_reported_depth(
            pop_var_caller::locus_generation::LocusSummary::of(&record),
            EvidenceForOneRecord::InHand(&record),
            |_| -> Result<_, ()> { unreachable!() },
            |p, depth| {
                if (first..=last).contains(&p.position.get()) {
                    seen[(p.position.get() - first) as usize].depth = depth;
                }
            },
        )
        .unwrap();
        if !matches!(record.kind, LocusKind::Generic) || record.region.start.get() < first {
            continue;
        }
        let s = &mut seen[(record.region.start.get() - first) as usize];
        s.generic = true;
        for o in &record.observations {
            let whole = match &o.read_witness {
                ReadWitness::Complete => true,
                ReadWitness::Partial { positions } => {
                    if positions.runs().next().is_none_or(|r| r.0 > 0) {
                        continue;
                    }
                    false
                }
            };
            let allele = if o.bases.first() != record.reference_bases.first() {
                match o.bases.first() {
                    Some(b'A') => 1,
                    Some(b'C') => 2,
                    Some(b'G') => 3,
                    Some(b'T') => 4,
                    _ => 5,
                }
            } else if whole && o.bases.len() != record.reference_bases.len() {
                5
            } else {
                0
            };
            s.reads[allele] += o.num_obs;
            s.ln_error[allele] += o.q_sum.nats();
        }
    }
    let covered: Vec<&Seen> = seen.iter().filter(|s| s.generic && s.depth > 0).collect();
    let bases = covered.iter().map(|s| u64::from(s.total())).sum::<u64>() as f64;
    let wrong = covered
        .iter()
        .map(|s| u64::from(s.total() - s.reads[0]))
        .sum::<u64>() as f64;
    println!(
        "covered {} of {}; mean depth {:.2}; non-reference reads {:.5}; count differs from depth at {}",
        covered.len(),
        seen.len(),
        bases / covered.len() as f64,
        wrong / bases,
        covered.iter().filter(|s| s.total() != s.depth).count()
    );
    let mut classes: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for line in std::fs::read_to_string(&a[5]).unwrap().lines() {
        let mut f = line.split('\t');
        let p: u64 = f.next().unwrap().parse().unwrap();
        if (first..=last).contains(&p) {
            classes
                .entry(f.next().unwrap().to_string())
                .or_default()
                .push((p - first) as usize);
        }
    }

    // (a) the reference reads at a position with no non-reference read, from its window.
    let every: Vec<usize> = (0..seen.len()).collect();
    println!(
        "window\tbytes_per_Mb\tset\tpositions\tmean\trms_error\tpoisson_sd\texact\twithin1\twithin2\tover_50pct"
    );
    for window in [25usize, 50, 100, 200, 500, 1000] {
        let (mut sums, mut counts) = (Vec::new(), Vec::new());
        let mut means = Vec::new();
        let mut before = 0i64;
        for (k, _) in (0..seen.len()).step_by(window).enumerate() {
            let w = &seen[k * window..((k + 1) * window).min(seen.len())];
            let sum: u64 = w.iter().map(|s| u64::from(s.depth)).sum();
            let n = w.iter().filter(|s| s.depth > 0).count();
            varint(zigzag(sum as i64 - before), &mut sums);
            varint((window - n) as u64, &mut counts);
            before = sum as i64;
            means.push(if n > 0 { sum as f64 / n as f64 } else { 0.0 });
        }
        let bytes = packed(&[sums, counts]) as f64 / megabases;
        let report = |name: &str, set: &[usize]| {
            let (mut n, mut total, mut square, mut exact, mut one, mut two, mut far) =
                (0u64, 0.0, 0.0, 0u64, 0u64, 0u64, 0u64);
            for &i in set {
                let s = &seen[i];
                if !s.generic || s.depth == 0 || s.reads[0] != s.total() {
                    continue;
                }
                let real = f64::from(s.reads[0]);
                let error = (means[i / window].round() - real).abs();
                n += 1;
                total += real;
                square += error * error;
                exact += u64::from(error < 0.5);
                one += u64::from(error < 1.5);
                two += u64::from(error < 2.5);
                far += u64::from(error > 0.5 * real);
            }
            let share = |x: u64| x as f64 / n as f64;
            println!(
                "{window}\t{bytes:.0}\t{name}\t{n}\t{:.2}\t{:.2}\t{:.2}\t{:.3}\t{:.3}\t{:.3}\t{:.4}",
                total / n as f64,
                (square / n as f64).sqrt(),
                (total / n as f64).sqrt(),
                share(exact),
                share(one),
                share(two),
                share(far)
            );
        };
        report("every", &every);
        for (name, set) in &classes {
            report(name, set);
        }
    }

    // (a2) the same windows with the stretches no read covers listed exactly, instead of a count of
    // covered positions a window; the sums as varints or as two byte columns; and the reads read
    // off a line between window centres instead of the window's own mean.
    println!(
        "window\tsums_varint\tsums_two_columns\tcounts\tgaps\tset\tpositions\tbias\trms_own\trms_line\tuncovered\tuncovered_given_reads"
    );
    let mut gaps = [Vec::new(), Vec::new()];
    let (mut i, mut last_end) = (0, 0);
    while i < seen.len() {
        if seen[i].depth > 0 {
            i += 1;
            continue;
        }
        let from = i;
        while i < seen.len() && seen[i].depth == 0 {
            i += 1;
        }
        varint((from - last_end) as u64, &mut gaps[0]);
        varint((i - from) as u64, &mut gaps[1]);
        last_end = i;
    }
    let gap_bytes = packed(&gaps) as f64 / megabases;
    for window in [50usize, 100, 150, 200] {
        let (mut sums, mut low, mut high, mut counts) = (vec![], vec![], vec![], vec![]);
        let (mut means, mut before) = (Vec::new(), 0i64);
        for w in seen.chunks(window) {
            let sum: u64 = w.iter().map(|s| u64::from(s.depth)).sum();
            let n = w.iter().filter(|s| s.depth > 0).count();
            let step = zigzag(sum as i64 - before);
            varint(step, &mut sums);
            low.push(step as u8);
            varint(step >> 8, &mut high);
            varint((window - n) as u64, &mut counts);
            before = sum as i64;
            means.push(if n > 0 { sum as f64 / n as f64 } else { 0.0 });
        }
        let line = |i: usize| {
            let x = (i as f64 + 0.5) / window as f64 - 0.5;
            let k = x.floor().max(0.0) as usize;
            let next = (k + 1).min(means.len() - 1);
            if means[k] == 0.0 || means[next] == 0.0 {
                return means[i / window];
            }
            let t = (x - k as f64).clamp(0.0, 1.0);
            means[k] * (1.0 - t) + means[next] * t
        };
        let per_mb = |c: &[Vec<u8>]| packed(c) as f64 / megabases;
        let (a, b, c) = (per_mb(&[sums]), per_mb(&[low, high]), per_mb(&[counts]));
        for (name, set) in [("every", &every)]
            .into_iter()
            .chain(classes.iter().map(|(n, s)| (n.as_str(), s)))
        {
            let (mut n, mut bias, mut own, mut on_line, mut bare, mut given) =
                (0u64, 0.0, 0.0, 0.0, 0u64, 0u64);
            for &i in set {
                let s = &seen[i];
                if s.depth == 0 {
                    bare += 1;
                    given += u64::from(means[i / window] >= 0.5);
                } else if s.generic && s.reads[0] == s.total() {
                    let real = f64::from(s.reads[0]);
                    let error = means[i / window].round() - real;
                    n += 1;
                    bias += error;
                    own += error * error;
                    on_line += (line(i).round() - real).powi(2);
                }
            }
            println!(
                "{window}\t{a:.0}\t{b:.0}\t{c:.0}\t{gap_bytes:.0}\t{name}\t{n}\t{:.3}\t{:.2}\t{:.2}\t{bare}\t{given}",
                bias / n as f64,
                (own / n as f64).sqrt(),
                (on_line / n as f64).sqrt()
            );
        }
    }

    // (b) admission bars. `odds` is the log-likelihood of a share `f` of non-reference reads
    // against all of them being misreads, each at its own stored error over three wrong bases.
    let odds = |s: &Seen, f: f64| {
        let (allele, reads) = s.top();
        let (k, n) = (f64::from(reads), f64::from(s.reads[0] + reads));
        k * (f.ln() + 3f64.ln()) - s.ln_error[allele] + (n - k) * (1.0 - f).ln()
    };
    let count_odds = |s: &Seen, f: f64, e: f64| {
        let reads = s.top().1;
        let (k, n) = (f64::from(reads), f64::from(s.reads[0] + reads));
        k * (3.0 * f / e).ln() + (n - k) * ((1.0 - f) / (1.0 - e)).ln()
    };
    type Bar<'a> = (&'a str, Box<dyn Fn(&Seen) -> bool + 'a>);
    let bars: Vec<Bar> = vec![
        ("1 read", Box::new(|s| s.top().1 >= 1)),
        ("2 reads", Box::new(|s| s.top().1 >= 2)),
        (
            "max(2,10%)",
            Box::new(|s| s.top().1 >= 2.max(s.total().div_ceil(10))),
        ),
        (
            "quality,1/2",
            Box::new(|s| s.top().1 > 0 && odds(s, 0.5) > 0.0),
        ),
        (
            "quality,1/4",
            Box::new(|s| s.top().1 > 0 && odds(s, 0.25) > 0.0),
        ),
        (
            "quality,1/8",
            Box::new(|s| s.top().1 > 0 && odds(s, 0.125) > 0.0),
        ),
        (
            "e=.01,1/2",
            Box::new(|s| s.top().1 > 0 && count_odds(s, 0.5, 0.01) > 0.0),
        ),
        (
            "e=.001,1/2",
            Box::new(|s| s.top().1 > 0 && count_odds(s, 0.5, 0.001) > 0.0),
        ),
        (
            "e=.01,1/4",
            Box::new(|s| s.top().1 > 0 && count_odds(s, 0.25, 0.01) > 0.0),
        ),
    ];
    print!("bar\tpositions_per_Mb\tbytes_per_Mb");
    for (name, set) in &classes {
        let shown = set
            .iter()
            .filter(|&&i| seen[i].generic && seen[i].depth > 0)
            .count();
        print!("\tlost_{name}_of_{shown}");
    }
    println!();
    for (name, keep) in &bars {
        let mut columns = vec![Vec::new(); 3];
        let (mut stored, mut before) = (0u64, 0usize);
        for (i, s) in seen.iter().enumerate() {
            if !s.generic || !keep(s) {
                continue;
            }
            stored += 1;
            varint((i - before) as u64, &mut columns[0]);
            before = i;
            let mask = (1..ALLELES).fold(0u8, |m, a| m | (u8::from(s.reads[a] > 0) << a));
            columns[1].push(mask);
            for a in 0..ALLELES {
                if a == 0 || s.reads[a] > 0 {
                    varint(u64::from(s.reads[a]), &mut columns[2]);
                }
            }
        }
        print!(
            "{name}\t{:.0}\t{:.0}",
            stored as f64 / megabases,
            packed(&columns) as f64 / megabases
        );
        for set in classes.values() {
            let lost = set
                .iter()
                .filter(|&&i| seen[i].generic && seen[i].depth > 0 && !keep(&seen[i]))
                .count();
            print!("\t{lost}");
        }
        println!();
    }
}
