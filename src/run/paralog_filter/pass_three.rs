//! **Pass three: the verdict on each parked record, and the file that comes out.**
//!
//! Pass one parked every record the run would have written; pass two scored them all and
//! resolved the operator's target false-discovery rate to a cut. This reads the spill a second
//! time, in the same order, and writes the VCF — dropping the records the cut removes, or, when
//! the operator asked to see them, writing them on the `hiddenDup` filter instead.
//!
//! **The *i*th record read here is the *i*th ratio pass two kept**, and that pairing is the whole
//! of how a verdict reaches a record: the ratios carry no contig and no position. So the one
//! index a ratio is looked up at is the count of entries the reading thread copied before the
//! record — never a number derived from the record — and the batches come back in the order they
//! were read. A read that filtered, chunked or sharded would give every record its neighbour's
//! verdict, with nothing about the file looking wrong.
//!
//! **A record that is written comes out byte for byte as pass one encoded it, except for the two
//! columns the verdict touches.** That is what makes spec §10's oracle checkable rather than
//! hoped for: a run at a target no record reaches, with the two `INFO` keys stripped, is the
//! filter-off run exactly. The splice is [`rewrite_filter_and_info`]'s, and it is the same call
//! whether anything is added or not.
//!
//! Spec: `doc/devel/ng/spec/hidden_paralog_filter.md` §3.5.

use crate::vcf::{
    FOREIGN_DIFFERENCE_FILTER_ID, HIDDEN_PARALOG_FILTER_ID, PARALOG_POSTERIOR_DECIMALS,
    PARALOG_RATIO_DECIMALS, RecordPlace, VcfWriteError, VcfWriter,
};

use std::sync::mpsc::{self, Receiver, Sender, SyncSender};

use rayon::prelude::*;

use super::pass_two::{ReadBatch, read_ahead};
use super::{
    CompressedSpillEntry, LinePatchError, ParalogVerdicts, SpillEntryDecoder, SpillError,
    SpillFile, SpillFileError, rewrite_filter_and_info,
};
use crate::read_phase::fragments::RecordFragments;
use crate::run::explain::{ParalogExplanations, ParalogVerdictAt};
use crate::types::ContigId;

/// **What the filter did to the run's records**, for the run report and spec §3.5's lines.
///
/// Every record pass one parked is written, dropped, or — a window record's flank changes parked
/// beside it ([`super::flank_changes`]) whose window record was not flagged — not needed; every
/// written one is tagged or untouched.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WhatTheFilterDid {
    /// Records written to the VCF — the survivors, plus the tagged ones.
    pub written: u64,
    /// Records the cut removed and the file does not contain. Zero when the operator asked for
    /// tagging.
    pub dropped: u64,
    /// Records the cut removed but the operator asked to keep, written on the filter's id. Zero
    /// when the operator did not.
    pub tagged: u64,
    /// Records no sample could speak for. They are written untouched and carry neither `INFO`
    /// field — **and they are counted**, because a run where this is every record produced a
    /// file the filter never looked at, and nothing else about the output would say so.
    pub unscored: u64,
    /// **Window records' flank changes written as records of their own**, because their window
    /// record was flagged; counted in `written` too. One flagged itself is counted in `dropped`
    /// (or `tagged`) like any record.
    pub flank_records_written: u64,
    /// Window records' flank changes not written, because their window record was not flagged
    /// and holds them. Counted nowhere else.
    pub flank_records_not_needed: u64,
    /// **Records the shared-difference rule removed** (spec §12) and the file does not contain;
    /// not counted in `dropped`. Zero when the operator asked for tagging.
    pub foreign_dropped: u64,
    /// Records the shared-difference rule removed but the operator asked to keep, written on its
    /// own filter id; counted in `written`, not in `tagged`.
    pub foreign_tagged: u64,
}

/// What can go wrong writing the calls back.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum PassThreeError {
    /// The parked records could not be read back.
    #[error("the records parked for the hidden-duplication filter could not be read back")]
    Spill(#[source] SpillFileError),
    /// A parked line could not be given its verdict. **Names the record**, because the spill
    /// holds millions and a failure that named only the reason would not say which.
    #[error(
        "the verdict could not be put on the record at contig {contig} position {position}, \
         which is record {ordinal} of the spill"
    )]
    Patch {
        /// The record's contig.
        contig: u32,
        /// The record's written position.
        position: u64,
        /// Which record of the spill it is, counting from one.
        ordinal: u64,
        /// What was wrong with the line.
        #[source]
        source: LinePatchError,
    },
    /// A record could not be written.
    #[error("the record at contig {contig} position {position} could not be written")]
    Write {
        /// The record's contig.
        contig: u32,
        /// The record's written position.
        position: u64,
        /// What the writer said.
        #[source]
        source: VcfWriteError,
    },
    /// The spill holds a different number of records than pass two scored.
    ///
    /// **Not reachable from a single run**, since both passes read one file whose record count
    /// the reader checks — but the two are paired by position and nothing in the types says
    /// they came from the same run, so the pairing is checked rather than assumed.
    #[error(
        "the spill holds {records} record(s) and the scoring pass produced {ratios} ratio(s); \
         pairing them by position would give records their neighbours' verdicts"
    )]
    RatiosDoNotMatchTheSpill {
        /// How many records the spill holds.
        records: u64,
        /// How many ratios pass two produced.
        ratios: usize,
    },
}

#[cfg(test)]
/// **Write the VCF, applying each record's verdict.**
///
/// `tag_instead_of_dropping` is the operator's `--hidden-dup-tag`: with it, a record the cut
/// removes is written on the `hiddenDup` filter rather than left out, so a run that drops can
/// be audited against one that does not.
///
/// The writer is not finished here — the caller owns that, because a run has more to do after the
/// last record.
///
/// # Errors
///
/// If the spill cannot be read, if a line cannot be patched, if a record cannot be written, or if
/// the spill and the ratios do not describe the same run.
pub fn write_the_records_the_filter_kept(
    spill: &SpillFile,
    verdicts: &ParalogVerdicts,
    tag_instead_of_dropping: bool,
    writer: &mut VcfWriter,
) -> Result<WhatTheFilterDid, PassThreeError> {
    write_the_records_the_filter_kept_explaining(
        spill,
        verdicts,
        tag_instead_of_dropping,
        writer,
        None,
    )
}

/// `write_the_records_the_filter_kept`, also keeping the verdict of every record `explained`
/// asks about (`--explain-loci`, `doc/devel/ng/spec/explain_loci.md`). **What is written does
/// not depend on it**: the verdict is read where it is decided and nothing else is touched.
///
/// # Errors
///
/// As `write_the_records_the_filter_kept`.
pub fn write_the_records_the_filter_kept_explaining(
    spill: &SpillFile,
    verdicts: &ParalogVerdicts,
    tag_instead_of_dropping: bool,
    writer: &mut VcfWriter,
    mut explained: Option<&mut ParalogExplanations>,
) -> Result<WhatTheFilterDid, PassThreeError> {
    if spill.entries_written() != verdicts.ratios.len() as u64 {
        return Err(PassThreeError::RatiosDoNotMatchTheSpill {
            records: spill.entries_written(),
            ratios: verdicts.ratios.len(),
        });
    }

    if let Some(windowed) = &verdicts.windowed
        && windowed.posteriors.len() != verdicts.ratios.len()
    {
        return Err(PassThreeError::RatiosDoNotMatchTheSpill {
            records: spill.entries_written(),
            ratios: windowed.posteriors.len(),
        });
    }

    // The one reader of the fragments: they go to the writer beside each line.
    let mut entries = spill.read_with_fragments().map_err(PassThreeError::Spill)?;
    let mut did = WhatTheFilterDid::default();

    // **Three threads, each doing what only it can.** The spill has no index, so one thread walks
    // it — and only copies each entry's two compressed frames off the stream. A second hands each
    // batch to the pool, which unpacks the record and its fragments, reaches its verdict and puts
    // it on the line. This thread keeps what depends on the order: the counts, the explained loci
    // and the writer, whose own stage runs on the same pool. Before, this thread did all of it,
    // and the pool waited on the unpacking while the reading waited on the writer.
    //
    // **The *i*th record still meets the *i*th ratio.** The reading thread numbers every entry as
    // it copies it, and that number — the count of entries read before it — is the one index
    // the verdict is looked up at. Nothing filters, reorders or skips between the read and the
    // lookup, and the batches come back here in the order they were read, so the pairing is the
    // serial walk's.
    std::thread::scope(|scope| -> Result<(), PassThreeError> {
        let (read_batches, batches_to_prepare) =
            mpsc::sync_channel::<ReadBatch<CompressedSpillEntry>>(1);
        let (emptied_batches, batches_to_refill) = mpsc::channel::<Vec<CompressedSpillEntry>>();
        let (prepared_batches, batches_to_write) = mpsc::sync_channel::<PreparedBatch>(1);
        scope.spawn(move || {
            read_ahead(
                PREPARING_BATCH,
                |entry| entries.next_compressed_entry(entry),
                read_batches,
                batches_to_refill,
            );
        });
        scope.spawn(move || {
            prepare_ahead(
                spill,
                verdicts,
                tag_instead_of_dropping,
                batches_to_prepare,
                emptied_batches,
                prepared_batches,
            );
        });

        for batch in batches_to_write {
            for record in batch.records {
                let record = record?;
                write_one(
                    record,
                    tag_instead_of_dropping,
                    writer,
                    explained.as_deref_mut(),
                    &mut did,
                )?;
            }
            if let Some(source) = batch.ended_with {
                return Err(PassThreeError::Spill(spill.naming_this_file(source)));
            }
        }
        Ok(())
    })?;

    Ok(did)
}

/// How many entries the pool prepares at once. **Smaller than pass two's batch** because a prepared
/// record holds its whole line and its fragments — about 450 kB at 4,352 samples — and up to three
/// prepared batches are in flight, so about 350 MB there.
const PREPARING_BATCH: usize = 256;

/// **A batch the pool has prepared**, one item a record in spill order, then the reader's
/// failure, if the batch stopped short because of one.
struct PreparedBatch {
    records: Vec<Result<PreparedRecord, PassThreeError>>,
    ended_with: Option<SpillError>,
}

/// **One record with its verdict reached and, unless it is dropped, its line patched** — all a
/// pure function of the record and its ratio, so it is done on the pool.
struct PreparedRecord {
    /// Whether this is a window record's flank changes, and if so whether its window record was
    /// flagged — `None` for every other record.
    flank_record_needed: Option<bool>,
    place: RecordPlace,
    contig: ContigId,
    written_at: u64,
    ratio: f64,
    posterior: Option<f64>,
    flagged: bool,
    /// Whether the shared-difference rule removes the record (spec §12); never with `flagged`.
    foreign: bool,
    /// The patched line; `None` for a record the cut drops, which is never written.
    line: Option<Vec<u8>>,
    fragments: RecordFragments,
}

/// **The preparing thread**: unpack each read batch on the pool, reach every record's verdict and
/// patch its line, hand the prepared batch on in the order it came, and return the emptied buffers
/// to the reading thread.
fn prepare_ahead(
    spill: &SpillFile,
    verdicts: &ParalogVerdicts,
    tag_instead_of_dropping: bool,
    batches_to_prepare: Receiver<ReadBatch<CompressedSpillEntry>>,
    emptied_batches: Sender<Vec<CompressedSpillEntry>>,
    prepared_batches: SyncSender<PreparedBatch>,
) {
    for batch in batches_to_prepare {
        let ReadBatch {
            items: entries,
            filled,
            first,
            ended_with,
        } = batch;
        let mut records = Vec::with_capacity(filled);
        entries[..filled]
            .par_iter()
            .enumerate()
            .map_init(SpillEntryDecoder::new, |decoder, (offset, entry)| {
                prepare_one(
                    spill,
                    decoder,
                    entry,
                    first + offset,
                    verdicts,
                    tag_instead_of_dropping,
                )
            })
            .collect_into_vec(&mut records);
        // The reading thread may already have finished; a batch it no longer wants is dropped.
        let _ = emptied_batches.send(entries);
        if prepared_batches
            .send(PreparedBatch {
                records,
                ended_with,
            })
            .is_err()
        {
            return;
        }
    }
}

/// **The verdict on the spill's entry number `index`, and its line patched.**
///
/// `index` counts from 0 and is the position of the record's ratio in `verdicts`: the count of
/// entries read before it, which is the whole of the pairing (see the module's notes).
fn prepare_one(
    spill: &SpillFile,
    decoder: &mut SpillEntryDecoder,
    entry: &CompressedSpillEntry,
    index: usize,
    verdicts: &ParalogVerdicts,
    tag_instead_of_dropping: bool,
) -> Result<PreparedRecord, PassThreeError> {
    let (entry, fragments) = decoder
        .decode_with_fragments(entry)
        .map_err(|source| PassThreeError::Spill(spill.naming_this_file(source)))?;
    // PANIC-FREE: the lengths were compared with the spill's count before the walk, and the
    // reader refuses a spill holding any other number of entries, so `index` is below both.
    let ratio = verdicts.ratios[index];
    let (flagged, posterior) = verdict_at(verdicts, index);

    // **A window record's flank changes are written only where the window record is flagged**
    // ([`super::flank_changes`]); otherwise the window record holds them.
    let flank_record_needed = entry.window_record_offset.map(|offset| {
        let window_record = super::pass_two::window_record_of(index, offset);
        window_record < verdicts.ratios.len() && verdict_at(verdicts, window_record).0
    });

    // **The shared-difference rule**, on a record the hidden-duplication filter keeps whose
    // probability of being a duplication reaches the gate (spec §12). Judged against the records
    // written before the rule, so no verdict of its own feeds another.
    let foreign = match &verdicts.shared_differences {
        Some((gate, places))
            if !flagged
                && entry.window_record_offset.is_none()
                && !entry.is_repeat_tract
                && posterior.is_some_and(|posterior| posterior >= *gate) =>
        {
            super::shared_differences::removes(
                &entry.het_shared_differences,
                entry.contig.get(),
                places,
                |other| verdict_at(verdicts, other).0,
            )
        }
        _ => false,
    };

    // **The share-of-pairs rule** (research, off by default): the samples at least half of whose
    // variant read pairs carry an uncalled shared difference, on a record no other verdict
    // removes. Judged against the same records as the rule above.
    let share_action = super::shared_differences::share_action_in_force();
    let held_by_share = match (&verdicts.shared_differences, share_action) {
        (Some((_, places)), Some(_))
            if !flagged
                && !foreign
                && entry.window_record_offset.is_none()
                && !entry.is_repeat_tract =>
        {
            super::shared_differences::samples_held_by_share(
                &entry.het_shared_differences,
                entry.contig.get(),
                places,
                |other| verdict_at(verdicts, other).0,
            )
        }
        _ => Vec::new(),
    };

    let line =
        if flank_record_needed == Some(false) || ((flagged || foreign) && !tag_instead_of_dropping)
        {
            None
        } else {
            // **What decides the fields is whether the record was scored — a finite ratio** (spec
            // §3.5). An unscored record gets neither, because it has nothing to report.
            let mut info_to_add: Vec<String> = Vec::new();
            if ratio.is_finite() {
                info_to_add.push(format!("PARALOG_LR={:.*}", PARALOG_RATIO_DECIMALS, ratio));
                // **The probability can be missing where the ratio is not.** It needs the run's
                // fitted duplication rate to be a rate — strictly between none and all — and a run
                // that fitted 0 or 1 has no log-odds to add. The copied calibration answers `None`
                // there rather than a saturated 0 or 1, and the field is then simply absent.
                if let Some(posterior) = posterior {
                    info_to_add.push(format!(
                        "PARALOG_POST={:.*}",
                        PARALOG_POSTERIOR_DECIMALS, posterior
                    ));
                }
            }
            if !held_by_share.is_empty() {
                info_to_add.push(format!("FOREIGN_SHARE={}", held_by_share.len()));
            }
            let filter_to_add = if flagged {
                Some(HIDDEN_PARALOG_FILTER_ID)
            } else {
                foreign.then_some(FOREIGN_DIFFERENCE_FILTER_ID)
            };
            let patched = rewrite_filter_and_info(&entry.line, filter_to_add, &info_to_add)
                .map_err(|source| PassThreeError::Patch {
                    contig: entry.contig.get(),
                    position: entry.position.get(),
                    // Counting from one, because it is a place in a file a person will look for.
                    ordinal: index as u64 + 1,
                    source,
                })?;
            Some(match share_action {
                Some(action) if !held_by_share.is_empty() => {
                    super::shared_differences::rewrite_genotypes(&patched, &held_by_share, action)
                }
                _ => patched,
            })
        };

    Ok(PreparedRecord {
        flank_record_needed,
        place: RecordPlace::from(&entry),
        contig: entry.contig,
        written_at: entry.position.get(),
        ratio,
        posterior,
        flagged,
        foreign,
        line,
        fragments,
    })
}

/// **Whether the record at spill index `index` is flagged, and its probability**: the window's
/// where the run used one, or the run-wide rate's at a window of 0. Either way a record with no
/// finite ratio has no probability and is not flagged.
fn verdict_at(verdicts: &ParalogVerdicts, index: usize) -> (bool, Option<f64>) {
    let ratio = verdicts.ratios[index];
    match &verdicts.windowed {
        Some(windowed) => {
            let posterior = windowed.posteriors[index];
            (
                ratio.is_finite() && windowed.flags(posterior),
                (ratio.is_finite() && posterior.is_finite()).then_some(posterior),
            )
        }
        None => (
            verdicts.calibration.flags(ratio),
            if ratio.is_finite() {
                verdicts.calibration.posterior(ratio)
            } else {
                None
            },
        ),
    }
}

/// **What only the writing thread can do with a prepared record**, in spill order: keep its
/// verdict where `--explain-loci` asked, count it, and write it unless the cut dropped it.
fn write_one(
    record: PreparedRecord,
    tag_instead_of_dropping: bool,
    writer: &mut VcfWriter,
    explained: Option<&mut ParalogExplanations>,
    did: &mut WhatTheFilterDid,
) -> Result<(), PassThreeError> {
    let PreparedRecord {
        flank_record_needed,
        place,
        contig,
        written_at,
        ratio,
        posterior,
        flagged,
        foreign,
        line,
        fragments,
    } = record;
    if flank_record_needed == Some(false) {
        did.flank_records_not_needed += 1;
        return Ok(());
    }
    if let Some(explained) = explained
        && explained.wants(contig, written_at)
    {
        explained.record(ParalogVerdictAt {
            contig,
            written_at,
            ratio,
            posterior,
            flagged,
            dropped: flagged && !tag_instead_of_dropping,
        });
    }
    let Some(line) = line else {
        if foreign {
            did.foreign_dropped += 1;
        } else {
            did.dropped += 1;
        }
        return Ok(());
    };
    if foreign {
        did.foreign_tagged += 1;
    }
    if !ratio.is_finite() {
        did.unscored += 1;
    }
    if flagged {
        did.tagged += 1;
    }
    writer
        .write_line(place, line, fragments)
        .map_err(|source| PassThreeError::Write {
            contig: contig.get(),
            position: written_at,
            source,
        })?;
    did.written += 1;
    if flank_record_needed == Some(true) {
        did.flank_records_written += 1;
    }
    Ok(())
}

#[cfg(test)]
mod tests;
