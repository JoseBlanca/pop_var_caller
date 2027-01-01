//! What a psp's segment summary says, on real data. Measurement only
//! (`doc/devel/ng/spec/segment_summary.md` §4).
//!
//! `segment_summary_read check <psp>`: gathers the summary again from the psp's records and says
//! whether its bytes are the ones in the trailer, how many bytes each part of the file takes, and how
//! long the gathering took.
//!
//! `segment_summary_read sites <psp> <contig> <sites.tsv>`: for each line `position <tab> base` of
//! the file, one line `position reference-reads base-reads how`, with `how` one of `counted`,
//! `inferred` (the window's mean depth, all of it reference) and `none`.
//!
//! `segment_summary_read records <psp> <contig> <sites.tsv>`: the same lines from the psp's
//! records, each position with its counts, to compare.
//!
//! `segment_summary_read histogram <psp> <index>`: the coverage histogram, as a calling run writes
//! the one it measures for its sample number `index` when `NG_WINDOW_COVERAGE_FILE` is set.
use pop_var_caller::locus_generation::{LocusKind, ReadWitness};
use pop_var_caller::psp::PspReader;
use pop_var_caller::segment_summary::{
    BlockBuffers, BlockPlace, EvidenceAtPosition, SegmentSummaryGatherer, SegmentSummaryReader,
    ShownAllele, SummaryBlock, census_extent_in,
};
use pop_var_caller::types::{ContigId, Position};
use pop_var_caller::window_coverage::histogram_line::write_the_histogram;
use std::io::Write;
use std::path::Path;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<String> = std::env::args().collect();
    match arguments[1].as_str() {
        "check" => check(Path::new(&arguments[2])),
        "sites" => sites(Path::new(&arguments[2]), &arguments[3], &arguments[4]),
        "histogram" => {
            let reader = SegmentSummaryReader::open(Path::new(&arguments[2]))?;
            let mut line = String::new();
            write_the_histogram(
                arguments[3].parse()?,
                reader.coverage_histogram(),
                &mut line,
            );
            print!("{line}");
            Ok(())
        }
        "records" => records(Path::new(&arguments[2]), &arguments[3], &arguments[4]),
        other => Err(format!("no such command: {other}").into()),
    }
}

fn check(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let mut psp = PspReader::open(path)?;
    let (_, census_bytes) = census_extent_in(&psp)?;
    let mut summary = vec![0; usize::try_from(psp.footer().trailer_bytes - census_bytes)?];
    psp.read_trailer_part(census_bytes, &mut summary)?;
    let mut again = SegmentSummaryGatherer::new();
    let mut records = 0u64;
    // The records are read a batch at a time, so that the time taken is the gathering's alone.
    let mut gathering = std::time::Duration::ZERO;
    let mut batch = Vec::new();
    let mut streamed = psp.records()?;
    loop {
        batch.clear();
        for record in streamed.by_ref().take(10_000) {
            batch.extend(record?.record);
        }
        if batch.is_empty() {
            break;
        }
        records += batch.len() as u64;
        let started = std::time::Instant::now();
        batch.iter().for_each(|record| again.offer(record));
        gathering += started.elapsed();
    }
    let started = std::time::Instant::now();
    let same = again.finish() == summary;
    gathering += started.elapsed();
    let mut reader = SegmentSummaryReader::open(path)?;
    let places: Vec<BlockPlace> = reader.block_places().collect();
    let mut block = SummaryBlock::default();
    let mut buffers = BlockBuffers::default();
    let (mut covered, mut depth, mut stored) = (0u64, 0u64, 0u64);
    for place in &places {
        reader.read_block(*place, &mut block, &mut buffers)?;
        for window in 0..block.window_count() {
            covered += u64::from(block.covered_positions(window));
            depth += u64::from(block.depth_sum(window));
        }
        stored += block.allele_reads().len() as u64;
    }
    println!(
        "{}\tsame={same}\tpsp={}\tcensus={census_bytes}\tsummary={}\tblocks={}\trecords={records}\t\
         covered={covered}\tmean_depth={:.2}\tstored={stored}\t\
         gathering_seconds={:.2}",
        reader.sample(),
        std::fs::metadata(path)?.len(),
        summary.len(),
        places.len(),
        depth as f64 / covered as f64,
        gathering.as_secs_f64(),
    );
    Ok(())
}

/// Whole reads showing the reference and the site's base at each site, from the records.
fn records(path: &Path, contig: &str, sites: &str) -> Result<(), Box<dyn std::error::Error>> {
    let mut psp = PspReader::open(path)?;
    let contig = psp
        .header()
        .contigs
        .iter()
        .position(|it| it.name == contig)
        .ok_or("no such contig")?;
    let contig = ContigId(u32::try_from(contig)?);
    let listed = std::fs::read_to_string(sites)?;
    let mut wanted = std::collections::BTreeMap::new();
    for line in listed.lines() {
        let (position, base) = line.split_once('\t').ok_or("not two columns")?;
        wanted.insert(position.parse::<u64>()?, (base.as_bytes()[0], None));
    }
    for streamed in psp.records()? {
        let Some(record) = streamed?.record else {
            continue;
        };
        if record.region.contig != contig || !matches!(record.kind, LocusKind::Generic) {
            continue;
        }
        if let Some((base, counts)) = wanted.get_mut(&record.region.start.get()) {
            let (mut reference, mut other) = (0, 0);
            for seen in &record.observations {
                if let ReadWitness::Partial { positions } = &seen.read_witness
                    && positions.runs().next().is_none_or(|(start, _)| start > 0)
                {
                    continue;
                }
                match seen.bases.first() {
                    Some(first) if first == base => other += seen.num_obs,
                    Some(first) if *first == record.reference_bases[0] => reference += seen.num_obs,
                    _ => {}
                }
            }
            *counts = Some((reference, other));
        }
    }
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for (position, (_, counts)) in wanted {
        let (reference, other) = counts.unwrap_or((0, 0));
        writeln!(out, "{position}\t{reference}\t{other}\texact")?;
    }
    Ok(())
}

fn sites(path: &Path, contig: &str, sites: &str) -> Result<(), Box<dyn std::error::Error>> {
    let mut reader = SegmentSummaryReader::open(path)?;
    let contig = reader
        .contigs()
        .iter()
        .position(|it| it.name == contig)
        .ok_or("no such contig")?;
    let contig = ContigId(u32::try_from(contig)?);
    let mut block = SummaryBlock::default();
    let mut buffers = BlockBuffers::default();
    let mut held: Option<BlockPlace> = None;
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for line in std::fs::read_to_string(sites)?.lines() {
        let (position, base) = line.split_once('\t').ok_or("not two columns")?;
        let position = Position(position.parse()?);
        let place = BlockPlace::holding(contig, position);
        if held != Some(place) {
            reader.read_block(place, &mut block, &mut buffers)?;
            held = Some(place);
        }
        let shown = match base {
            "A" => ShownAllele::A,
            "C" => ShownAllele::C,
            "G" => ShownAllele::G,
            "T" => ShownAllele::T,
            _ => ShownAllele::Other,
        };
        let (reference, other, how) = match block.evidence_at(position) {
            EvidenceAtPosition::NoReads => (0.0, 0, "none"),
            EvidenceAtPosition::Counted(reads) => (
                f64::from(reads.of(ShownAllele::Reference)),
                reads.of(shown),
                "counted",
            ),
            EvidenceAtPosition::ReferenceWithExpectedReads(reads) => (reads, 0, "inferred"),
        };
        writeln!(out, "{}\t{reference:.2}\t{other}\t{how}", position.get())?;
    }
    Ok(())
}
