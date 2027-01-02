//! Finds each sample's duplicated and inbred segments from a cohort's segment summaries, and
//! writes them as tables. A test program, for trying other settings: the command is
//! `pvc dev detect-segments`.
//!
//! usage: segment_detection --reference <fasta> --output <prefix> [--threads n]
//!        [--divergence x] [--starts x] [--length windows] [--prior-samples x] [--depth-factor x]
//!        [--stretch windows] [--rounds n] [--rates-mb n] [--piece-mb n]
//!        [--overlap-mb n] [--held-mb n] <psp or directory>...
//!
//! Writes `<prefix>.duplicated.tsv`, `<prefix>.inbred.tsv` and `<prefix>.samples.tsv`.
use pop_var_caller::segment_detection::{
    DetectionProgress, DetectionSettings, Segment, detect_segments,
};
use pop_var_caller::segment_summary::SegmentSummaryReader;
use std::io::Write;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut settings = DetectionSettings::default();
    let (mut reference, mut output, mut threads) = (PathBuf::new(), String::new(), 6usize);
    let mut psps: Vec<PathBuf> = Vec::new();
    let mut arguments = std::env::args().skip(1);
    while let Some(argument) = arguments.next() {
        let mut value = || arguments.next().ok_or(format!("{argument} needs a value"));
        match argument.as_str() {
            "--reference" => reference = value()?.into(),
            "--output" => output = value()?,
            "--threads" => threads = value()?.parse()?,
            "--divergence" => settings.copy_divergence_beforehand = value()?.parse()?,
            "--starts" => settings.duplication_start_beforehand = value()?.parse()?,
            "--length" => settings.duplication_windows_beforehand = value()?.parse()?,
            "--prior-samples" => settings.prior_samples = value()?.parse()?,
            "--own-copy" => settings.own_copy_share = value()?.parse()?,
            "--depth-factor" => settings.depth_correlation_factor = value()?.parse()?,
            "--stretch" => settings.depth_stretch_windows = value()?.parse()?,
            "--rounds" => settings.most_rounds = value()?.parse()?,
            "--rates-mb" => settings.rates_mb = value()?.parse()?,
            "--piece-mb" => settings.piece_mb = value()?.parse()?,
            "--overlap-mb" => settings.overlap_mb = value()?.parse()?,
            "--held-mb" => settings.most_bytes_held = value()?.parse::<usize>()? * 1_000_000,
            path if std::path::Path::new(path).is_dir() => {
                let mut inside: Vec<PathBuf> = std::fs::read_dir(path)?
                    .map(|entry| entry.map(|entry| entry.path()))
                    .collect::<Result<_, _>>()?;
                inside.retain(|path| path.extension().is_some_and(|it| it == "psp"));
                inside.sort();
                psps.extend(inside);
            }
            path => psps.push(path.into()),
        }
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()?;
    let mut readers = psps
        .iter()
        .map(|path| SegmentSummaryReader::open(path))
        .collect::<Result<Vec<_>, _>>()?;
    let contigs: Vec<String> = readers[0]
        .contigs()
        .iter()
        .map(|it| it.name.clone())
        .collect();
    let started = std::time::Instant::now();
    let found = detect_segments(&mut readers, &reference, &settings, |progress| {
        let seconds = started.elapsed().as_secs_f64();
        match progress {
            DetectionProgress::Rates(round, rates, change) => eprintln!(
                "round {round}: changed {change:.5}, diversity {:.2e}, divergence {:.2e}, \
                     duplication starts {:.2e} a window and lasts {:.1} windows, own over shared \
                     depth {:.2}, {seconds:.1} s",
                rates.diversity,
                rates.copy_divergence,
                rates.duplication_start,
                rates.duplication_windows,
                rates.own_over_shared_depth,
            ),
            DetectionProgress::Piece(done, of, rounds) => {
                eprintln!("piece {done} of {of}: {rounds} rounds, {seconds:.1} s");
            }
        }
    })?;
    eprintln!(
        "{} samples, {} sites, {} rounds for the rates, at most {} for a piece, {} pieces not \
         settled, {:.0} MB held, {:.1} s",
        found.samples.len(),
        found.sites,
        found.rounds,
        found.most_piece_rounds,
        found.pieces_not_settled,
        found.bytes_held as f64 / 1e6,
        started.elapsed().as_secs_f64()
    );
    let table = |kind: &str| {
        std::fs::File::create(format!("{output}.{kind}.tsv")).map(std::io::BufWriter::new)
    };
    let mut samples = table("samples")?;
    writeln!(
        samples,
        "sample\tinbreeding\tswitches_per_mb\tdecided\tduplicated_bp\tduplicated_segments\t\
         false_heterozygotes\twindows_per_depth\ttrusted\tno_depth"
    )?;
    let mut duplicated = table("duplicated")?;
    let mut inbred = table("inbred")?;
    writeln!(
        duplicated,
        "sample\tcontig\tfirst\tlast\tprobability\tcopies\trelative_depth"
    )?;
    writeln!(
        inbred,
        "sample\tcontig\tfirst\tlast\tprobability\trelative_depth"
    )?;
    for one in &found.samples {
        let length =
            |segments: &[Segment]| segments.iter().map(|s| s.last + 1 - s.first).sum::<u64>();
        writeln!(
            samples,
            "{}\t{:.4}\t{:.3}\t{:.3}\t{}\t{}\t{:.2e}\t{:.2}\t{}\t{}",
            one.sample,
            one.inbreeding_coefficient,
            one.switches_per_mb,
            one.decided_share,
            length(&one.duplicated),
            one.duplicated.len(),
            one.false_heterozygote_rate,
            one.windows_per_depth,
            one.inbred_segments_are_trusted(),
            one.no_depth.as_deref().unwrap_or("-"),
        )?;
        for s in &one.duplicated {
            let contig = &contigs[s.contig.get() as usize];
            writeln!(
                duplicated,
                "{}\t{contig}\t{}\t{}\t{:.3}\t{:.2}\t{:.2}",
                one.sample, s.first, s.last, s.probability, s.copies, s.relative_depth
            )?;
        }
        for s in &one.inbred {
            let contig = &contigs[s.contig.get() as usize];
            writeln!(
                inbred,
                "{}\t{contig}\t{}\t{}\t{:.3}\t{:.2}",
                one.sample, s.first, s.last, s.probability, s.relative_depth
            )?;
        }
    }
    Ok(())
}
