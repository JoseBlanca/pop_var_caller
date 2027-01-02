//! A windowed, caller-evictable, **raw** single-contig reference reader.
//!
//! Started as ng's copy of `fasta::ManualEvictChromRefFetcher`. It has since
//! diverged **twice, on purpose**, and is no longer meant to be read as a copy:
//!
//! 1. **It does not canonicalise.** The bases land in the buffer verbatim —
//!    soft-mask, IUPAC ambiguity codes and all. That is the difference the copy
//!    was made for, and the next two sections explain it.
//! 2. **It buffers its file reads** (2026-08-04). Production refills a 64 KiB
//!    scratch array per call, copies out the handful of bases the caller asked
//!    for, discards the rest, and rewinds — so a walk asking for one base per
//!    locus re-reads the same chunk at every locus. Measured on chr21: **289,308
//!    read calls moving 18.96 GB to deliver 53 MB of bases, a 357× amplification,
//!    about one read and one `lseek` per emitted locus.** This reader keeps what
//!    it has already read (a `BufReader`) and tracks the logical file offset so a
//!    seek to the current position is a no-op: 289,308 reads become **1,452**.
//!
//! **Production has the same waste and is deliberately not being fixed** (owner,
//! 2026-08-04): ng is the caller being bet on, so the fix lands here and the two
//! files are allowed to part company. Do not read a diff against
//! `ManualEvictChromRefFetcher` as a list of bugs in this file.
//!
//! ## Why a copy, when the difference is one line
//!
//! Production's fetcher folds every byte to `{A,C,G,T,N}` **as it fills its
//! buffer** (`state.buf.push(canonicalise(b))`), so by the time ng can see the
//! bytes the raw ones are gone. There is no flag, and adding one would edit frozen
//! production (owner, 2026-07-16). Nor is there anything else to reach for:
//! production has no *windowed* raw reader at all (`RawContigRefCache` holds a
//! whole contig — that is `ResidentRefSeq`'s shape), and its `.fai` machinery
//! (`ContigFai`, `open_contig`) is **private**, so even the offset arithmetic
//! cannot be reused across the fence.
//!
//! **Why raw matters** (`typed_regions.md` §6): the STR catalog reads the FASTA
//! verbatim and embeds whatever it is handed, and `Locus` compares **by value** —
//! so canonical bytes would make every locus containing an IUPAC code compare
//! unequal to the catalog's. That silently breaks the parity oracle on any
//! assembly carrying them. `ref_seq.md` parked this as a YAGNI ("add a `RawRefSeq`
//! impl only if a windowed consumer ever actually needs raw bytes"); the
//! typed-region walk is that consumer, so the YAGNI is **spent, not violated**.
//!
//! ## Why the buffer is raw and canonical is the view
//!
//! Two readers were rejected on the spec's own grounds (`typed_regions.md` §6:
//! *"one reader for the whole run, sliding forward, never rebuilt per region —
//! that is what cost 14.6 GB of peak RSS"*). With one buffer the direction is
//! forced: `canonicalise` is a pure per-byte function, so **canonical is derivable
//! from raw and raw is not derivable from canonical**. Hence raw in the buffer,
//! canonical produced on the way out ([`super::ref_seq::WindowedRefSeq`]).
//!
//! ## What is *not* different
//!
//! Everything else is still production's design, deliberately: the `.fai`
//! validation (which exists because `--reference` is attacker-influenced and a
//! `line_bases` of 0 divides by zero), the base→file-offset arithmetic, the
//! bidirectional extend, and `evict_before`'s drain-keeping-capacity. That
//! arithmetic is fiddly and well-tested, and it is worth staying recognisable
//! even though the two files no longer match line for line.

use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use noodles_fasta::fai;

use crate::fasta::ChromRefFetchError;
use crate::reference_info::leading_bytes;

/// Raw FASTA read chunk. Production's `STREAMING_REF_FILE_READ_CHUNK` is
/// `pub(crate)`-invisible here; the value is the same 64 KiB and is not tuned.
const FILE_READ_CHUNK: usize = 64 * 1024;

/// How far a requested window may lie clear of the buffered one before [`RawChromReader::fetch`]
/// repositions instead of extending through the gap.
///
/// One read chunk, so the rule is "extending would have cost a whole read anyway". It is a
/// performance knob only: repositioning and extending return identical bases, and the correctness
/// argument for eviction (a later fetch of a dropped position re-reads it) covers this too.
const REPOSITION_GAP: u64 = FILE_READ_CHUNK as u64;

/// The largest buffer, in bases, that [`RawChromReader::evict_before`] keeps once it is empty:
/// several times what a walk or a CRAM slice of reads that lie together asks for. One that had to
/// be larger is given back, since each open alignment file holds a reader.
const LARGEST_EMPTY_BUFFER: usize = 1 << 20;

/// Pared-down `.fai` record — just the fields the reader needs.
#[derive(Debug, Clone, Copy)]
struct ContigFai {
    /// Byte offset of the first base in the FASTA file.
    seq_offset: u64,
    /// Total bases in the contig.
    length: u32,
    /// Bases per text line (excluding the trailing newline).
    line_bases: u32,
    /// Line width including the trailing newline.
    line_width: u32,
}

impl ContigFai {
    /// Validate a parsed `.fai` record. noodles' parser accepts values that would
    /// crash the byte-offset math: `line_bases = 0` divides by zero in
    /// [`Self::base_to_file_offset`], and `line_width < line_bases` yields wrong
    /// offsets (the trailing newline cannot have negative width).
    ///
    /// The `--reference` path is attacker-influenced, so this guards every
    /// constructor from a panic-on-construction surface.
    fn validate(&self, chrom_name: &str) -> Result<(), io::Error> {
        if self.line_bases == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "malformed .fai for contig {chrom_name}: line_bases = 0 \
                     (would divide-by-zero in offset arithmetic)"
                ),
            ));
        }
        if self.line_width < self.line_bases {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "malformed .fai for contig {chrom_name}: line_width ({}) \
                     < line_bases ({}) — line_width must include the trailing newline",
                    self.line_width, self.line_bases,
                ),
            ));
        }
        Ok(())
    }

    /// File-byte offset of the (1-based) base coordinate `b`.
    fn base_to_file_offset(&self, b: u32) -> u64 {
        let zero_based = (b - 1) as u64;
        let line_idx = zero_based / self.line_bases as u64;
        let in_line = zero_based % self.line_bases as u64;
        self.seq_offset + line_idx * self.line_width as u64 + in_line
    }
}

/// Open `chrom_name` in the FASTA at `fasta_path`, reading its sibling `.fai`
/// (or `fai_path`) — **unless `index` already holds it**, in which case no `.fai`
/// is read at all.
///
/// The pre-parsed arm exists because parsing is the whole cost: on a GRCh38-shaped
/// index (2,580 records) a fresh reader costs **~188 µs**, against ~0.2 µs when the
/// parse is already done — measured, and the reason
/// [`RawChromReader::for_contig_with_index`] exists.
fn open_contig(
    fasta_path: &Path,
    fai_path: Option<&Path>,
    index: Option<&fai::Index>,
    chrom_name: &str,
) -> Result<(ContigFai, File), ChromRefFetchError> {
    let mut fai_pathbuf: OsString;
    let fai_path_owned: PathBuf;
    let wrap_io = |source: io::Error| ChromRefFetchError::Io {
        chrom_name: chrom_name.to_string(),
        source,
    };
    let parsed: Option<fai::Index> = match index {
        Some(_) => None,
        None => {
            let fai_path_resolved: &Path = match fai_path {
                Some(p) => p,
                None => {
                    fai_pathbuf = fasta_path.as_os_str().to_os_string();
                    fai_pathbuf.push(".fai");
                    fai_path_owned = PathBuf::from(fai_pathbuf);
                    &fai_path_owned
                }
            };
            Some(fai::fs::read(fai_path_resolved).map_err(wrap_io)?)
        }
    };
    // PANIC-FREE: exactly one of the two is `Some` — `parsed` is filled precisely
    // when `index` is `None`.
    let index = index.or(parsed.as_ref()).expect("one arm or the other");
    let record = index
        .as_ref()
        .iter()
        .find(|r| AsRef::<[u8]>::as_ref(r.name()) == chrom_name.as_bytes())
        .ok_or_else(|| {
            wrap_io(io::Error::new(
                io::ErrorKind::NotFound,
                format!("contig {chrom_name} not in FASTA index"),
            ))
        })?;
    let length = u32::try_from(record.length()).map_err(|_| {
        wrap_io(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "contig {} length {} exceeds u32::MAX",
                chrom_name,
                record.length()
            ),
        ))
    })?;
    let line_bases = u32::try_from(record.line_bases()).map_err(|_| {
        wrap_io(io::Error::new(
            io::ErrorKind::InvalidData,
            ".fai line_bases exceeds u32::MAX",
        ))
    })?;
    let line_width = u32::try_from(record.line_width()).map_err(|_| {
        wrap_io(io::Error::new(
            io::ErrorKind::InvalidData,
            ".fai line_width exceeds u32::MAX",
        ))
    })?;
    let fai = ContigFai {
        seq_offset: record.offset(),
        length,
        line_bases,
        line_width,
    };
    fai.validate(chrom_name).map_err(wrap_io)?;
    let file = File::open(fasta_path).map_err(wrap_io)?;
    Ok((fai, file))
}

/// Read `n_bases` newline-stripped bases into `dst`.
///
/// **The one line that differs from production**, and the reason this file
/// exists: production's `read_uppercased_bases` ends `dst.push(canonicalise(b))`;
/// this pushes `b`. Bases arrive **verbatim** — lower-case soft-mask preserved,
/// IUPAC codes preserved — because the walk's oracle compares locus bytes against
/// a catalog built from the verbatim FASTA (`typed_regions.md` §6).
/// The bytes come from the [`BufReader`]'s own buffer rather than a scratch array the
/// caller then throws away, and `file_pos` tracks the logical file offset of the next
/// unconsumed byte. That pairing is what removes the read amplification: the old shape
/// issued a fresh 64 KiB `read(2)` per call and discarded everything past the base it
/// wanted, so a walk asking for one base per locus re-read the same chunk at every locus.
fn read_raw_bases(
    reader: &mut BufReader<File>,
    file_pos: &mut u64,
    dst: &mut Vec<u8>,
    n_bases: usize,
) -> io::Result<()> {
    let want_total = dst.len() + n_bases;
    while dst.len() < want_total {
        let available = reader.fill_buf()?;
        if available.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "FASTA ended with {} base(s) still expected (want_total {want_total})",
                    want_total - dst.len(),
                ),
            ));
        }
        let mut consumed = 0usize;
        while consumed < available.len() && dst.len() < want_total {
            let rest = &available[consumed..];
            // The rest of the line, or as much of it as is wanted.
            let bases = leading_bytes(rest, |b| (b != b'\n') & (b != b'\r'));
            let bases = bases.min(want_total - dst.len());
            // Verbatim — NOT canonicalised. See the fn docs.
            dst.extend_from_slice(&rest[..bases]);
            consumed += bases;
            // A line's end is passed over, unless the last base wanted came just before it.
            if bases < rest.len() && dst.len() < want_total {
                consumed += 1;
            }
        }
        reader.consume(consumed);
        *file_pos += consumed as u64;
    }
    Ok(())
}

/// A single contig's raw bases, buffered and caller-evictable.
///
/// Not `Sync`: one instance per thread; concurrent fetches on one instance are
/// forbidden. `Send`, because every field is.
pub struct RawChromReader {
    chrom_name: String,
    fai: ContigFai,
    /// **Buffered**, and the buffer is *retained across fetches* — that is the whole of
    /// the fix. The unbuffered `File` re-issued a 64 KiB `read(2)` for every base the
    /// walk asked for and discarded the remainder.
    file: BufReader<File>,
    /// Newline-stripped bases currently resident, **verbatim** (not uppercased,
    /// not canonicalised) — the difference from production's fetcher.
    buf: Vec<u8>,
    /// 1-based contig coordinate of `buf[0]`. Meaningful only when `!buf.is_empty()`.
    buf_start_base: u32,
    /// File offset of the next byte `file` would yield. Kept so [`Self::seek_to`] can tell
    /// "already there" (the overwhelmingly common case in a forward walk) from a real
    /// reposition, and so a small backward step becomes a buffer rewind rather than a
    /// syscall.
    file_pos: u64,
}

impl RawChromReader {
    /// Open the FASTA at `fasta_path` (its sibling `.fai` is used), bind
    /// `chrom_name`, and return a reader with an empty buffer.
    ///
    /// # Errors
    ///
    /// - [`ChromRefFetchError::Io`] (`NotFound`) if `chrom_name` is not in the index.
    /// - [`ChromRefFetchError::Io`] (`InvalidData`) if the `.fai` entry is malformed.
    /// - [`ChromRefFetchError::Io`] propagating a `.fai`-read or `File::open` failure.
    pub fn for_contig(fasta_path: &Path, chrom_name: &str) -> Result<Self, ChromRefFetchError> {
        Self::open(fasta_path, None, chrom_name)
    }

    /// The same reader, built from an **already-parsed** index — for a caller that
    /// opens many readers over one FASTA.
    ///
    /// Reading the `.fai` is the entire cost of opening a reader, and it does not
    /// shrink with the contig you want: `fai::fs::read` parses every record. On a
    /// GRCh38-shaped index (2,580 records) that is **~188 µs per reader**, against
    /// ~0.2 µs when the parse has already happened — so a caller building one reader
    /// per region, or one per file per region, pays the whole index over and over.
    /// That is the shape of the ~564k-opens regression `4bc3ef9` fixed on the STR
    /// side; this is the constructor that makes it avoidable without giving two
    /// readers one file cursor.
    ///
    /// The index is borrowed, not held: each reader keeps only the one record it
    /// resolved, so the caller decides the index's lifetime (an `Arc` shared across
    /// accessors is the intended shape).
    pub fn for_contig_with_index(
        fasta_path: &Path,
        index: &fai::Index,
        chrom_name: &str,
    ) -> Result<Self, ChromRefFetchError> {
        Self::open(fasta_path, Some(index), chrom_name)
    }

    fn open(
        fasta_path: &Path,
        index: Option<&fai::Index>,
        chrom_name: &str,
    ) -> Result<Self, ChromRefFetchError> {
        let (fai, file) = open_contig(fasta_path, None, index, chrom_name)?;
        Ok(Self {
            chrom_name: chrom_name.to_string(),
            fai,
            file: BufReader::with_capacity(FILE_READ_CHUNK, file),
            buf: Vec::new(),
            buf_start_base: 1,
            file_pos: 0,
        })
    }

    /// Raw bases `[start_1based, start_1based + length)` as a borrowed slice,
    /// extending the buffer forward or backward as needed.
    ///
    /// # Errors
    ///
    /// - [`ChromRefFetchError::InvalidStart`] if `start_1based == 0`.
    /// - [`ChromRefFetchError::OutOfBounds`] if the window runs past the contig.
    /// - [`ChromRefFetchError::Io`] on a refill failure or a `u32` range overflow.
    pub fn fetch(&mut self, start_1based: u32, length: u32) -> Result<&[u8], ChromRefFetchError> {
        if start_1based == 0 {
            return Err(ChromRefFetchError::InvalidStart);
        }
        let end_exclusive =
            start_1based
                .checked_add(length)
                .ok_or_else(|| ChromRefFetchError::Io {
                    chrom_name: self.chrom_name.clone(),
                    source: io::Error::new(io::ErrorKind::InvalidInput, "fetch range overflow"),
                })?;
        if end_exclusive.saturating_sub(1) > self.fai.length {
            return Err(ChromRefFetchError::OutOfBounds {
                chrom_name: self.chrom_name.clone(),
                chrom_length: self.fai.length,
                start: start_1based,
                end: end_exclusive,
            });
        }

        if self.buf.is_empty() {
            self.read_into_buffer_at(start_1based, length as usize)?;
            return Ok(&self.buf[..length as usize]);
        }

        let buf_end_exclusive = self.buf_start_base as u64 + self.buf.len() as u64;
        let want_start = start_1based as u64;
        let want_end_exclusive = end_exclusive as u64;
        let buf_start = self.buf_start_base as u64;

        // A jump clear of the buffered window by more than one read chunk: **reposition** rather
        // than extend. Extending is the right answer for a sliding walk, where the gap is small and
        // the intervening bases are wanted anyway; it is the wrong answer for a scattered access
        // pattern — one shared reader serving loci tens of kb apart would read (and buffer) every
        // base in between, growing the window to the whole contig for windows it never returns. One
        // `lseek` costs less than a megabase of `read`.
        if want_start >= buf_end_exclusive + REPOSITION_GAP
            || want_end_exclusive + REPOSITION_GAP <= buf_start
        {
            self.buf.clear();
            self.read_into_buffer_at(start_1based, length as usize)?;
            return Ok(&self.buf[..length as usize]);
        }

        if want_end_exclusive > buf_end_exclusive {
            let extra_bases = (want_end_exclusive - buf_end_exclusive) as usize;
            self.append_forward(extra_bases)?;
        }
        if want_start < buf_start {
            let extra_bases = (buf_start - want_start) as usize;
            self.prepend_backward(start_1based, extra_bases)?;
        }

        let local_start = (start_1based - self.buf_start_base) as usize;
        let local_end = local_start + length as usize;
        Ok(&self.buf[local_start..local_end])
    }

    /// Drop buffered bases whose 1-based coordinate is `< pos`, keeping the
    /// allocation unless nothing is left in one larger than [`LARGEST_EMPTY_BUFFER`]. The
    /// caller-driven memory bound. No-op when the buffer is empty
    /// or `pos <= buf_start_base`. Correctness is preserved: a later fetch of an
    /// evicted position re-reads it.
    pub fn evict_before(&mut self, pos: u32) {
        if self.buf.is_empty() || pos <= self.buf_start_base {
            return;
        }
        let buf_end_exclusive = self.buf_start_base as u64 + self.buf.len() as u64;
        if (pos as u64) >= buf_end_exclusive {
            self.buf.clear();
            if self.buf.capacity() > LARGEST_EMPTY_BUFFER {
                self.buf = Vec::new();
            }
            self.buf_start_base = pos;
            return;
        }
        let drop_count = (pos - self.buf_start_base) as usize;
        self.buf.drain(..drop_count);
        self.buf_start_base = pos;
    }

    #[cfg(test)]
    /// How many bases this reader is holding — the memory bound made observable, and what
    /// [`evict_before`](Self::evict_before) is judged on. Cheap: a `Vec`'s length.
    pub fn resident_bases(&self) -> usize {
        self.buf.len()
    }

    /// Current resident buffer length. Test/diagnostic.
    #[cfg(test)]
    pub fn buf_len(&self) -> usize {
        self.buf.len()
    }

    /// Read `n_bases` into an empty buffer starting at 1-based `start`.
    fn read_into_buffer_at(
        &mut self,
        start_1based: u32,
        n_bases: usize,
    ) -> Result<(), ChromRefFetchError> {
        debug_assert!(self.buf.is_empty());
        let offset = self.fai.base_to_file_offset(start_1based);
        self.seek_to(offset)?;
        let remaining = (self.fai.length - start_1based + 1) as usize;
        let target_len = n_bases.min(remaining);
        self.buf.reserve(target_len);
        self.buf_start_base = start_1based;
        // **The name is cloned on the error path only.** Binding the result ends the
        // mutable borrow of `self` that the read needs, so the closure may reach the
        // field rather than a copy taken before the call — and the copy was taken on
        // every read, at essentially every locus of the walk, for an error that is
        // almost never built.
        let read = read_raw_bases(
            &mut self.file,
            &mut self.file_pos,
            &mut self.buf,
            target_len,
        );
        read.map_err(|source| ChromRefFetchError::Io {
            chrom_name: self.chrom_name.clone(),
            source,
        })
    }

    /// Append `extra_bases` past the buffer's current end.
    fn append_forward(&mut self, extra_bases: usize) -> Result<(), ChromRefFetchError> {
        let next_base = self.buf_start_base + self.buf.len() as u32;
        let offset = self.fai.base_to_file_offset(next_base);
        self.seek_to(offset)?;
        let remaining = (self.fai.length - next_base + 1) as usize;
        let take = extra_bases.min(remaining);
        self.buf.reserve(take);
        // Cloned on the error path only — see `read_into_buffer_at`.
        let read = read_raw_bases(&mut self.file, &mut self.file_pos, &mut self.buf, take);
        read.map_err(|source| ChromRefFetchError::Io {
            chrom_name: self.chrom_name.clone(),
            source,
        })
    }

    /// Prepend `extra_bases` before the buffer's current start, splicing them in.
    fn prepend_backward(
        &mut self,
        new_start: u32,
        extra_bases: usize,
    ) -> Result<(), ChromRefFetchError> {
        debug_assert!(new_start < self.buf_start_base);
        debug_assert_eq!((self.buf_start_base - new_start) as usize, extra_bases);

        let offset = self.fai.base_to_file_offset(new_start);
        self.seek_to(offset)?;
        let mut prefix = Vec::with_capacity(extra_bases);
        // Cloned on the error path only — see `read_into_buffer_at`.
        let read = read_raw_bases(&mut self.file, &mut self.file_pos, &mut prefix, extra_bases);
        read.map_err(|source| ChromRefFetchError::Io {
            chrom_name: self.chrom_name.clone(),
            source,
        })?;
        // `splice` does the memmove and reuses capacity where it can.
        self.buf.splice(..0, prefix);
        self.buf_start_base = new_start;
        Ok(())
    }

    /// Position the file at `offset`, **without a syscall when it is already there or
    /// when the target is still inside the buffer**.
    ///
    /// A forward walk asks for the base immediately after the last one it read, so the
    /// common case is `offset == self.file_pos` and there is nothing to do at all. A short
    /// backward step (`prepend_backward`) usually lands inside the retained buffer, which
    /// [`BufReader::seek_relative`] serves by rewinding its own cursor. Only a genuine
    /// reposition past the buffer reaches `lseek(2)` — and then it discards the buffer, as
    /// it must.
    fn seek_to(&mut self, offset: u64) -> Result<(), ChromRefFetchError> {
        if offset == self.file_pos {
            return Ok(());
        }
        let wrap = |source: io::Error| ChromRefFetchError::Io {
            chrom_name: self.chrom_name.clone(),
            source,
        };
        // `i128` so the difference cannot wrap; a delta too wide for `i64` (impossible on
        // any real FASTA, since offsets are file sizes) falls back to an absolute seek
        // rather than being mis-signed.
        let delta = i128::from(offset) - i128::from(self.file_pos);
        let result = match i64::try_from(delta) {
            Ok(d) => self.file.seek_relative(d),
            Err(_) => self.file.seek(SeekFrom::Start(offset)).map(|_| ()),
        };
        match result {
            Ok(()) => {
                self.file_pos = offset;
                Ok(())
            }
            Err(source) => Err(wrap(source)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A contig whose base at every position is a function of that position, so a window read
    /// from the wrong file offset returns *wrong bases* rather than plausible ones. A short
    /// repeating motif would hide exactly the errors this file can make (an offset off by a
    /// whole number of lines, or by a `REPOSITION_GAP`).
    fn positional_bases(length: usize) -> Vec<u8> {
        (0..length)
            .map(|i| b"ACGT"[((i.wrapping_mul(2_654_435_761)) >> 11) & 3])
            .collect()
    }

    /// One single-line contig plus its `.fai`, matching the shape `open_contig` parses.
    fn build_fasta(bases: &[u8]) -> (tempfile::TempDir, PathBuf) {
        let dir = tempfile::tempdir().expect("tempdir");
        let fasta_path = dir.path().join("ref.fa");
        let header = ">chr1\n";
        let mut fa = std::fs::File::create(&fasta_path).expect("create fasta");
        fa.write_all(header.as_bytes()).expect("header");
        fa.write_all(bases).expect("sequence");
        fa.write_all(b"\n").expect("newline");
        std::fs::write(
            dir.path().join("ref.fa.fai"),
            format!(
                "chr1\t{len}\t{offset}\t{len}\t{width}\n",
                len = bases.len(),
                offset = header.len(),
                width = bases.len() + 1,
            ),
        )
        .expect("write fai");
        (dir, fasta_path)
    }

    /// An emptied buffer is kept for the next fetch, unless it had to be a large one; either way
    /// the next fetch serves its own bases.
    #[test]
    fn a_large_buffer_is_given_back_once_nothing_in_it_is_wanted() {
        let bases = positional_bases(LARGEST_EMPTY_BUFFER + 10_000);
        let (_dir, path) = build_fasta(&bases);
        let mut reader = RawChromReader::for_contig(&path, "chr1").expect("open");
        for (length, kept) in [(5_000, true), (LARGEST_EMPTY_BUFFER + 1, false)] {
            assert_eq!(reader.fetch(1, length as u32).unwrap(), &bases[..length]);
            reader.evict_before(length as u32 + 1);
            assert_eq!(reader.buf.capacity() > 0, kept, "{length} bases");
            assert_eq!(reader.fetch(3, 100).unwrap(), &bases[2..102]);
        }
    }

    /// A fetch that lands clear of the buffered window **repositions** — it re-seeks and buffers
    /// the window it was asked for, instead of reading through the gap and holding everything in
    /// between.
    ///
    /// The bases are the correctness half and the buffer length is the performance half, and both
    /// belong in one test because the failure modes are opposite: drop the reposition branch and
    /// `buf_len` blows past the gap (the whole contig, for a scattered walk); get the re-seek
    /// arithmetic wrong and the bases are silently from the wrong coordinate. Both directions are
    /// exercised, because a forward-only guard would leave the backward jump reading through the
    /// gap from the *other* side.
    #[test]
    fn a_fetch_clear_of_the_window_repositions_instead_of_reading_through_the_gap() {
        const LENGTH: usize = 400_000;
        let bases = positional_bases(LENGTH);
        let (_dir, path) = build_fasta(&bases);
        let mut reader = RawChromReader::for_contig(&path, "chr1").expect("open");

        // A first window, then one far past it (well over `REPOSITION_GAP`).
        assert_eq!(reader.fetch(1, 100).unwrap(), &bases[..100]);
        let far = 300_000usize;
        assert_eq!(
            reader.fetch(far as u32, 100).unwrap(),
            &bases[far - 1..far - 1 + 100],
            "a repositioned window must serve the bases at its own coordinate"
        );
        assert!(
            reader.buf_len() < REPOSITION_GAP as usize,
            "the reader repositioned, so it holds a window and not the {far} bases it skipped \
             (buf_len = {})",
            reader.buf_len()
        );

        // Backward, equally far: the same rule from the other side.
        assert_eq!(
            reader.fetch(1, 100).unwrap(),
            &bases[..100],
            "a backward reposition must also land on its own coordinate"
        );
        assert!(reader.buf_len() < REPOSITION_GAP as usize);

        // A jump *inside* the threshold still extends the window rather than repositioning, which
        // is what keeps a sliding walk sequential.
        let near = 1 + 100 + 1_000;
        assert_eq!(
            reader.fetch(near as u32, 50).unwrap(),
            &bases[near - 1..near - 1 + 50]
        );
        assert!(
            reader.buf_len() >= near + 50 - 1,
            "a near jump extends: the intervening bases are still resident"
        );
    }

    /// **A reference with Windows line ends gives the same bases**, at any start.
    #[test]
    fn carriage_returns_are_not_bases() {
        let bases = positional_bases(350);
        let dir = tempfile::tempdir().expect("tempdir");
        let path = dir.path().join("ref.fa");
        let mut text = b">chr1\r\n".to_vec();
        for line in bases.chunks(60) {
            text.extend_from_slice(line);
            text.extend_from_slice(b"\r\n");
        }
        std::fs::write(&path, text).expect("write fasta");
        std::fs::write(dir.path().join("ref.fa.fai"), "chr1\t350\t7\t60\t62\n").expect("write fai");
        for first in [1, 59, 60, 61, 200] {
            let mut reader = RawChromReader::for_contig(&path, "chr1").expect("open");
            let wanted = 351 - first;
            assert_eq!(
                reader.fetch(first as u32, wanted as u32).unwrap(),
                &bases[first - 1..],
                "from {first}"
            );
        }
    }
}
