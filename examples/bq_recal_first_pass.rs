//! **Run the base-quality recalibration's first pass on alignment files and print each read
//! group's counts and table**, one row per read group and stated quality.
//!
//! The milestone-C check of `doc/devel/ng/impl_plan/base_quality_recalibration.md`: its output is
//! compared with the prototype's per-quality rates (`tmp/en2_judge/rates/rf2hq.tsv`). Each file
//! is opened as its own sample, with the caller's default read filter, over the blocks the first
//! pass chooses inside the BED regions.
//!
//! ```text
//! cargo run --release --example bq_recal_first_pass -- REFERENCE.fa REGIONS.bed OUT.tsv A.cram B.cram ...
//! ```
//!
//! Columns: sample, read group, mean depth, positions, dropped positions, why the stated qualities
//! were kept (empty when the table was measured), run class (`all` for the read group's own counts,
//! `run1` … `run6plus` for the bases that extend a run of that length), stated quality, counted
//! bases, mismatches, the read group's table's error for that quality.

use std::io::Write as _;
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;

use pop_var_caller::base_quality_recalibration::{
    StatedQualitiesKept, choose_blocks, measure_sample, recalibrate,
};
use pop_var_caller::read::ReadFilterConfig;
use pop_var_caller::read::input::SampleReads;
use pop_var_caller::read::input::read_groups::build_read_groups;
use pop_var_caller::read::input::reference::OpenReference;
use pop_var_caller::ref_seq::WindowedRefSeq;
use pop_var_caller::reference_info::{ReferenceSource, read_reference_info};
use pop_var_caller::regions::{ContigBounds, RegionSet};
use pop_var_caller::types::{ContigId, GenomeRegion, Position};

/// The `run_class` column's value for each run class, in class order; `all` is the read group's
/// own counts, of which each class's are a subset.
const RUN_LABELS: [&str; 5] = ["run1", "run2", "run3", "run4_5", "run6plus"];

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            let mut source = error.source();
            while let Some(cause) = source {
                eprintln!("  caused by: {cause}");
                source = cause.source();
            }
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [fasta, bed, out, alignments @ ..] = args.as_slice() else {
        return Err(
            "usage: bq_recal_first_pass REFERENCE.fa REGIONS.bed OUT.tsv ALIGNMENTS...".into(),
        );
    };
    let info = Arc::new(read_reference_info(ReferenceSource::Fasta {
        fasta: fasta.clone(),
        fai: None,
    })?);
    let contigs = Arc::new(info.contig_list());
    let index = WindowedRefSeq::read_index(fasta)?;
    let bounds: Vec<ContigBounds<'_>> = contigs
        .entries
        .iter()
        .map(|entry| ContigBounds {
            name: &entry.name,
            length: u32::try_from(entry.length).expect("contig fits 32 bits"),
        })
        .collect();
    let regions: Vec<GenomeRegion> = RegionSet::from_bed_path(bed, &bounds)?
        .regions()
        .iter()
        .map(|region| GenomeRegion {
            contig: ContigId(region.chrom_id),
            start: Position(u64::from(region.start)),
            end: Position(u64::from(region.end)),
        })
        .collect();
    let blocks = choose_blocks(&regions);
    let block_bases: u64 = blocks.iter().map(|block| block.len()).sum();
    eprintln!("{} blocks, {block_bases} bases", blocks.len());

    let reference = OpenReference::new(Arc::clone(&info));
    let mut output = std::io::BufWriter::new(std::fs::File::create(out)?);
    writeln!(
        output,
        "sample\tread_group\tmean_depth\tpositions\tdropped\tkept_stated\trun_class\tquality\tcounted_bases\tmismatches\ttable_error"
    )?;
    for alignment in alignments {
        let read_groups = build_read_groups(std::slice::from_ref(alignment))?;
        for sample in read_groups.read_groups_per_sample() {
            let reads = SampleReads::open(
                sample,
                &read_groups,
                &reference,
                ReadFilterConfig::default(),
            )?;
            let make_reference = {
                let fasta = fasta.clone();
                let contigs = Arc::clone(&contigs);
                let index = Arc::clone(&index);
                move || {
                    WindowedRefSeq::with_shared_index(
                        fasta.clone(),
                        Arc::clone(&contigs),
                        Arc::clone(&index),
                    )
                }
            };
            let started = std::time::Instant::now();
            let tally = measure_sample(
                &reads,
                &read_groups.named(&sample.read_groups),
                &blocks,
                make_reference,
            )?;
            eprintln!(
                "{}: mean depth {:.1}, {:.1} s",
                sample.sample,
                tally.mean_depth(),
                started.elapsed().as_secs_f64()
            );
            let outcomes = recalibrate(&tally);
            for (index, ((read_group, counts), outcome)) in
                tally.read_groups.iter().zip(&outcomes).enumerate()
            {
                let kept = match outcome.stated_qualities_kept {
                    None => String::new(),
                    Some(StatedQualitiesKept::ShallowSample { .. }) => "shallow".to_string(),
                    Some(StatedQualitiesKept::TooFewMismatches { mismatches }) => {
                        format!("few_mismatches_{mismatches}")
                    }
                };
                let name = &read_groups.get(*read_group).id;
                // The read group's own counts, then each run class's (a subset of them).
                let mut tallies = vec![("all", counts)];
                if let Some(classes) = tally.run_extension.get(index) {
                    for (label, class) in RUN_LABELS.iter().zip(classes) {
                        tallies.push((*label, class));
                    }
                }
                for (label, counts) in tallies {
                    for quality in 0..=255u8 {
                        let bases = counts.counted_bases[usize::from(quality)];
                        if bases == 0 {
                            continue;
                        }
                        writeln!(
                            output,
                            "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6e}",
                            sample.sample,
                            name,
                            tally.mean_depth(),
                            tally.positions,
                            tally.dropped_positions,
                            kept,
                            label,
                            quality,
                            bases,
                            counts.mismatches[usize::from(quality)],
                            pop_var_caller::float::exp(outcome.table.ln_error(quality)),
                        )?;
                    }
                }
            }
        }
    }
    output.flush()?;
    Ok(())
}
