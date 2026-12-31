//! **Pass one: where a finished record goes, and the flag that decides.**
//!
//! Every record the run would write reaches one sink. With the filter **off** that sink is the
//! VCF writer, exactly as it was before this work existed — and *exactly* is the point, because
//! the standing oracle for the whole filter is that `--hidden-dup-fdr 0` reproduces the previous
//! run byte for byte (spec §1.1 goal 7, §10). Nothing is inserted in that path: no encode and
//! no copy — only the match that chooses the sink, taken once per record.
//!
//! With the filter **on**, the record's line is parked on the spill together with what the
//! scorer will need per sample, and **the VCF is not opened at all** — it cannot be, since no
//! record's verdict is known until every record has been scored, and a half-written VCF beside a
//! finished run is a file someone can mistake for the output (spec §2, §3.4).
//!
//! **The position the entry carries is the *written* one.** A left-padded deletion is written one
//! base before its span, and pass three re-runs the writer's ordering check from the entry's head
//! fields — so an entry carrying the span start would order the file against a position the file
//! does not contain. It comes from the same function the `POS` column does
//! ([`written_position`](crate::vcf::encode)), which is the only way the two cannot drift.
//!
//! Spec: `doc/devel/ng/spec/hidden_paralog_filter.md` §3.4, §3.6.

use crate::read_phase::fragments::RecordFragments;
use crate::run::paralog_filter::flank_changes::flank_change_records;
use crate::types::Ploidy;
use crate::vcf::encode::{flank_record_line, record_line, written_position};
use crate::vcf::{HeaderContig, VcfRecord, VcfWriteError, VcfWriter};
use crate::window_coverage::WindowCoverage;

use super::{EncodedSpillEntry, SpillEntry, SpillError, SpillFile, SpillFileError, SpilledSample};

/// **The spill entry for one finished record**, ready to append.
///
/// `windows` is dense over the run's samples, in the run's sample order, and so are the record's
/// sample columns.
///
/// # Panics
///
/// If the two disagree in length. They come from one place — `assemble_record` builds both from
/// the same evidence under its own assertion — so a disagreement is a wiring error rather than an
/// input, and the alternative is an entry that silently carries a prefix of the cohort.
///
/// **Every record's rows carry the reference count and every alternative's reads summed**,
/// repeat tracts included (spec §3.2): the STR path writes SNPs inside a segment as part of an STR
/// record's alleles, whose allele evidence coverage alone would throw away.
#[must_use]
pub fn entry_for(
    record: &VcfRecord,
    windows: &[WindowCoverage],
    contigs: &[HeaderContig],
    ploidy: Ploidy,
) -> SpillEntry {
    // **Both slices are the run's samples, and a disagreement is a wiring error.** The zip below
    // would take the shorter of the two — which never *mis-pairs*, since both are prefixes of the
    // same sample order, but silently loses a suffix. Pass two does catch it, for either row
    // shape: its check is on the entry's row count and answers for a tract as well as a generic
    // locus. Asserting here names the sink instead of pointing at pass two after the whole
    // calling pass has finished.
    assert_eq!(
        windows.len(),
        record.sample_columns().len(),
        "the run's window coverage and the record's sample columns disagree in length, so the \
         entry would silently carry a prefix of the cohort"
    );

    let stutter = record.stutter_shares();
    let samples = windows
        .iter()
        .zip(record.sample_columns())
        .enumerate()
        .map(|(sample, (window, column))| {
            let reads = column.read_counts.allele_reads();
            SpilledSample {
                window: *window,
                ref_reads: reads.first().copied().unwrap_or(0),
                // **Summed, not `reads[1]`.** A multiallelic site takes this path too, and the
                // collapsed-duplication story asks what share of the reads is non-reference — not
                // which alternative each one carried (spec §3.2).
                alt_reads: reads.iter().skip(1).copied().sum(),
                // None at all where stutter moves no read of the record's.
                stutter: stutter.get(sample).copied().unwrap_or_default(),
            }
        })
        .collect();

    SpillEntry {
        contig: record.region().contig,
        position: crate::types::Position(written_position(record)),
        is_repeat_tract: record.is_repeat_tract(),
        window_record_offset: None,
        line: record_line(record, contigs, ploidy).into_bytes(),
        samples,
        het_shared_differences: record.het_shared_differences().clone(),
    }
}

/// **Every spill entry one finished record parks, in spill order**: the record's own
/// ([`entry_for`]), and, at a window record, its flank changes as records of their own
/// ([`flank_change_records`]), each pointing back at the window record.
///
/// **The order is the file's.** A flank record written at the window record's own position goes
/// before it — the writer lets a SNP/indel record and a repeat tract share a position only in
/// that order — and every other one after it.
#[must_use]
pub fn entries_for(
    record: &VcfRecord,
    windows: &[WindowCoverage],
    contigs: &[HeaderContig],
    ploidy: Ploidy,
) -> Vec<SpillEntry> {
    let own = entry_for(record, windows, contigs, ploidy);
    let flank_records = flank_change_records(record);
    if flank_records.is_empty() {
        return vec![own];
    }
    // **Marked as a flank record**, so the writer's last step, which splits the window record into
    // its repeat and its flank bases, writes these instead of the window's own flank bases where
    // the filter flags the window (`crate::vcf::str_split`).
    let mut flank_entries: Vec<SpillEntry> = flank_records
        .iter()
        .map(|flank_record| {
            let mut entry = entry_for(flank_record, windows, contigs, ploidy);
            // That step writes a flank record one record per base, and may sum its posteriors to
            // do so: they go with the line unrounded (`crate::vcf::unrounded_posteriors`).
            entry.line = crate::vcf::str_split::with_internal_flag(
                flank_record_line(flank_record, contigs, ploidy).into_bytes(),
                crate::vcf::str_split::FLANK_RECORD_KEY,
            );
            entry
        })
        .collect();
    let before = flank_entries
        .iter()
        .take_while(|entry| entry.position == own.position)
        .count();
    let after = flank_entries.len() - before;
    for (index, entry) in flank_entries.iter_mut().enumerate() {
        // At most two flank records, so the offsets are -2..=2 and never 0.
        let offset = if index < before {
            before - index
        } else {
            index - before + 1
        };
        let offset = i8::try_from(offset).expect("at most two flank records");
        entry.window_record_offset = Some(if index < before { offset } else { -offset });
    }
    let mut entries = Vec::with_capacity(1 + before + after);
    let mut flank_entries = flank_entries.into_iter();
    entries.extend(flank_entries.by_ref().take(before));
    entries.push(own);
    entries.extend(flank_entries);
    entries
}

/// **Where pass one puts each finished record**, chosen once when the run starts.
///
/// The two variants are the two runs: the one that exists today, and the one that parks its
/// records for a verdict it cannot reach yet.
pub enum CalledRecordSink {
    /// **The filter is off.** Records go straight to the VCF, through the same call the run made
    /// before this work — which is what makes the byte-identity oracle a property of the code
    /// rather than a hope.
    StraightToTheVcf(Box<VcfWriter>),
    /// **The filter is on.** Records are parked; the VCF is not opened until pass three.
    ParkedOnTheSpill(SpillingSink),
}

/// The state pass one needs to park a record: the file, and what turns a record into a line.
pub struct SpillingSink {
    spill: SpillFile,
    contigs: Vec<HeaderContig>,
    ploidy: Ploidy,
}

impl SpillingSink {
    #[cfg(test)]
    /// Park records beside `output`, encoding their lines against `contigs` at `ploidy`.
    #[must_use]
    pub fn beside(output: &std::path::Path, contigs: Vec<HeaderContig>, ploidy: Ploidy) -> Self {
        Self {
            spill: SpillFile::beside(output),
            contigs,
            ploidy,
        }
    }

    /// Park records in `directory`, the run's own temporary directory, encoding their lines
    /// against `contigs` at `ploidy`.
    #[must_use]
    pub fn in_directory(
        directory: &std::path::Path,
        contigs: Vec<HeaderContig>,
        ploidy: Ploidy,
    ) -> Self {
        Self {
            spill: SpillFile::in_directory(directory),
            contigs,
            ploidy,
        }
    }

    /// The file the records are parked in, for passes two and three.
    #[must_use]
    pub fn spill(&self) -> &SpillFile {
        &self.spill
    }

    /// What turns a record into this sink's entry, for the threads that call the loci.
    #[must_use]
    pub fn encoder(&self) -> RecordPreparer {
        RecordPreparer::ForTheSpill {
            contigs: self.contigs.clone(),
            ploidy: self.ploidy,
        }
    }

    /// Stop appending and make the bytes durable, so passes two and three can read them.
    ///
    /// # Errors
    ///
    /// If the file cannot be flushed.
    pub fn finish_parking(&mut self) -> Result<(), SpillFileError> {
        self.spill.finish_writing()
    }
}

impl CalledRecordSink {
    /// **What the threads that call the loci use to get each record ready for this sink** —
    /// owned, so they can hold it while this sink stays with the thread that writes.
    #[must_use]
    pub fn preparer(&self) -> RecordPreparer {
        match self {
            Self::StraightToTheVcf(_) => RecordPreparer::ForTheVcf,
            Self::ParkedOnTheSpill(sink) => sink.encoder(),
        }
    }

    /// Take one record that [`preparer`](Self::preparer) got ready — what [`accept`](Self::accept)
    /// does, with the work that needs no file already done.
    ///
    /// # Errors
    ///
    /// As [`accept`](Self::accept).
    ///
    /// # Panics
    ///
    /// If the record was prepared for the other sink: the preparer and the sink are taken from
    /// one another once, when the run starts, so a mismatch is a wiring error.
    pub fn accept_prepared(&mut self, prepared: PreparedRecord) -> Result<(), PassOneError> {
        match (self, prepared) {
            (Self::StraightToTheVcf(writer), PreparedRecord::ForTheVcf(record, fragments)) => {
                writer
                    .write_record(&record, fragments)
                    .map_err(PassOneError::Vcf)
            }
            (Self::ParkedOnTheSpill(sink), PreparedRecord::ForTheSpill(entries)) => {
                for entry in &entries {
                    sink.spill
                        .append_encoded(entry)
                        .map_err(PassOneError::Spill)?;
                }
                Ok(())
            }
            (Self::StraightToTheVcf(_), PreparedRecord::ForTheSpill(_))
            | (Self::ParkedOnTheSpill(_), PreparedRecord::ForTheVcf(..)) => panic!(
                "a record prepared for one sink reached the other; the preparer is taken from the \
                 sink when the run starts, so this is a defect in ng"
            ),
        }
    }

    /// Take one finished record.
    ///
    /// # Errors
    ///
    /// If the VCF write fails or the record runs backwards (off), or the spill cannot be
    /// appended to (on).
    pub fn accept(
        &mut self,
        record: &VcfRecord,
        windows: &[WindowCoverage],
        fragments: RecordFragments,
    ) -> Result<(), PassOneError> {
        match self {
            // **Nothing between the record and the writer.** Not a helper, not a re-encode —
            // this is the line the run ran before the filter existed.
            Self::StraightToTheVcf(writer) => writer
                .write_record(record, fragments)
                .map_err(PassOneError::Vcf),
            Self::ParkedOnTheSpill(sink) => {
                let entries = entries_for(record, windows, &sink.contigs, sink.ploidy);
                for entry in &entries {
                    // The read fragments belong to the record's own alleles; a flank record has
                    // none of its own.
                    let none = RecordFragments::default();
                    let fragments = if entry.window_record_offset.is_none() {
                        &fragments
                    } else {
                        &none
                    };
                    sink.spill
                        .append(entry, fragments)
                        .map_err(PassOneError::Spill)?;
                }
                Ok(())
            }
        }
    }
}

/// What can go wrong taking a record in pass one.
/// **How a finished record is got ready for its sink on the thread that called its locus**, so
/// that the one thread writing in genome order only writes.
///
/// With the filter on that is the whole spill entry — the record's VCF line and every sample's
/// row, encoded to bytes; at 2,169 samples, the largest share of what the writing thread did.
/// With it off the record goes to the VCF writer as it is.
#[derive(Debug, Clone)]
pub enum RecordPreparer {
    /// The filter is off: nothing to do before the writer.
    ForTheVcf,
    /// The filter is on: encode the spill entry.
    ForTheSpill {
        /// The contigs the record's line is written against.
        contigs: Vec<HeaderContig>,
        /// The ploidy its genotypes are written at.
        ploidy: Ploidy,
    },
}

/// A record got ready by [`RecordPreparer::prepare`], for [`CalledRecordSink::accept_prepared`].
#[derive(Debug)]
pub enum PreparedRecord {
    /// The record itself, for the VCF writer, with its fragments beside it.
    ForTheVcf(Box<VcfRecord>, RecordFragments),
    /// Its spill entries, encoded, in spill order ([`entries_for`]).
    ForTheSpill(Vec<EncodedSpillEntry>),
}

impl RecordPreparer {
    /// Get `record` ready for the sink this came from; `windows` as [`entry_for`] takes them.
    ///
    /// # Errors
    ///
    /// If the spill entry cannot be encoded ([`EncodedSpillEntry::of`]).
    pub fn prepare(
        &self,
        record: VcfRecord,
        windows: &[WindowCoverage],
        fragments: RecordFragments,
    ) -> Result<PreparedRecord, PassOneError> {
        match self {
            Self::ForTheVcf => Ok(PreparedRecord::ForTheVcf(Box::new(record), fragments)),
            Self::ForTheSpill { contigs, ploidy } => {
                let none = RecordFragments::default();
                entries_for(&record, windows, contigs, *ploidy)
                    .iter()
                    .map(|entry| {
                        // The read fragments belong to the record's own alleles; a flank record
                        // has none of its own.
                        let fragments = if entry.window_record_offset.is_none() {
                            &fragments
                        } else {
                            &none
                        };
                        EncodedSpillEntry::of(entry, fragments)
                    })
                    .collect::<Result<Vec<_>, _>>()
                    .map(PreparedRecord::ForTheSpill)
                    .map_err(PassOneError::SpillEntry)
            }
        }
    }
}

#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum PassOneError {
    /// The record could not be written to the VCF — the filter-off path.
    #[error("the record could not be written")]
    Vcf(#[source] VcfWriteError),
    /// The record could not be parked on the spill — the filter-on path.
    #[error("the record could not be parked for the hidden-duplication filter")]
    Spill(#[source] SpillFileError),
    /// The record's spill entry could not be encoded — the filter-on path, before any file.
    #[error("the record's entry for the hidden-duplication filter could not be encoded")]
    SpillEntry(#[source] SpillError),
}

#[cfg(test)]
mod tests;
