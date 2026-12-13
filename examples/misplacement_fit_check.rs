//! **The misplacement fit against its Python prototype** (`doc/devel/ng/impl_plan/read_stray.md`,
//! milestone F): reads the prototype's HG002 sites and reads (`tmp/rs/em.sites`,
//! `tmp/rs/em.reads.tsv`), keeps the sites of sampling weight 1, fits each class's rate with
//! `misplacement_table::fit_read_group` and prints it in Phred.
//!
//! ```text
//! cargo run --release --example misplacement_fit_check -- tmp/rs/em.sites tmp/rs/em.reads.tsv
//! ```
//!
//! Each site's reads are pooled per class at their geometric-mean base error, as the walk pools
//! them; the prototype scores each read at its own.

use std::collections::BTreeMap;
use std::process::ExitCode;

use pop_var_caller::float;
use pop_var_caller::parameter_estimation::misplacement_table::{
    ClassReads, FitSite, IN_PLACE, SitePrior, TOP_MAPQ_PART, class_index, fit_read_group,
};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let [_, sites_path, reads_path] = args.as_slice() else {
        eprintln!("usage: misplacement_fit_check SITES READS");
        return ExitCode::FAILURE;
    };
    let sites_text = std::fs::read_to_string(sites_path).expect("sites readable");
    let kept: Vec<bool> = sites_text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').nth(5) == Some("1.0000"))
        .collect();
    // (site, class) → (reference, alternative, Σ ln error, reads)
    let mut tally: BTreeMap<(usize, usize), (u32, u32, f64, u32)> = BTreeMap::new();
    let reads_text = std::fs::read_to_string(reads_path).expect("reads readable");
    for line in reads_text.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let site: usize = f[0].parse().expect("site");
        let mapq: u32 = f[1].parse().expect("mapq");
        if !kept[site] || mapq < 20 {
            continue;
        }
        let in_place = f[2] == "1";
        let alternative = f[3] == "a";
        let quality: f64 = f[4].parse().expect("bq");
        // The prototype's bands: 20-29 … 60-69, and 70 (novoalign's top) on its own.
        let mapq_part = if mapq >= 70 {
            TOP_MAPQ_PART
        } else {
            (mapq / 10) as usize
        };
        let class = class_index(mapq_part, if in_place { IN_PLACE } else { 1 });
        let entry = tally.entry((site, class)).or_default();
        if alternative {
            entry.1 += 1;
        } else {
            entry.0 += 1;
        }
        entry.2 += -quality / 10.0 * float::ln(10.0);
        entry.3 += 1;
    }
    let mut sites: BTreeMap<usize, FitSite> = BTreeMap::new();
    for ((site, class), (reference, alternative, ln_error_sum, reads)) in tally {
        sites
            .entry(site)
            .or_insert_with(|| FitSite {
                prior: SitePrior::Shared,
                reads: Vec::new(),
                weight: 1.0,
            })
            .reads
            .push(ClassReads {
                class,
                reference,
                alternative,
                error: float::exp(ln_error_sum / f64::from(reads)),
            });
    }
    let sites: Vec<FitSite> = sites.into_values().collect();
    let fit = fit_read_group(&sites);
    println!(
        "sites {}, rounds {}, ln L {:.1}, v_RR {:.3}, v_RA {:.3}, weights {:?}",
        fit.sites,
        fit.rounds,
        fit.ln_likelihood,
        fit.stray_alternative[0],
        fit.stray_alternative[1],
        fit.genotype_weights
    );
    println!(
        "{:>6} {:>9} {:>10} {:>10} {:>6}",
        "MAPQ", "mate", "reads", "rate", "Phred"
    );
    for (name, part) in [
        ("20-29", 2),
        ("30-39", 3),
        ("40-49", 4),
        ("50-59", 5),
        ("60-69", 6),
        ("70", TOP_MAPQ_PART),
    ] {
        for (mate, placement) in [("in place", IN_PLACE), ("elsewhere", 1)] {
            let c = fit.classes[class_index(part, placement)];
            println!(
                "{name:>6} {mate:>9} {:>10.0} {:>10.6} {:>6.1}",
                c.reads,
                c.rate,
                -10.0 * float::log10(c.rate)
            );
        }
    }
    ExitCode::SUCCESS
}
