//! What is left of the reference-FASTA fetchers: the error a reference read raises
//! ([`ChromRefFetchError`]) and the rule that canonicalises a FASTA byte ([`canonicalise`]).
//!
//! The fetchers themselves (`StreamingChromRefFetcher`, `ManualEvictChromRefFetcher`,
//! `RepositoryRefFetcher`) and the `ChromRefFetcher` trait served the deleted production caller
//! and are gone. The readers this caller uses are [`crate::raw_chrom_reader`] and the
//! [`crate::ref_seq`] implementations; both raise this error, and `ref_seq` canonicalises with
//! this function so its bytes match what the old fetchers returned.

use std::io;

/// Why a reference read failed.
// `#[non_exhaustive]` only binds outside this crate. The two matches over it inside the crate
// (`ref_seq.rs`, `mock_reference.rs`) name every variant, so a new one stops them compiling and
// has to be mapped on purpose.
#[non_exhaustive]
#[derive(Debug, thiserror::Error)]
pub enum ChromRefFetchError {
    /// The requested `[start, start+length)` window exceeds the
    /// bound contig's total length.
    #[error("fetch [{start}, {end}) past contig {chrom_name} length {chrom_length}")]
    OutOfBounds {
        chrom_name: String,
        chrom_length: u32,
        start: u32,
        end: u32,
    },
    /// `start_1based` was 0 — 1-based coordinate contract violated.
    #[error("start_1based must be >= 1")]
    InvalidStart,
    /// Underlying I/O failure: file open, seek, read, or `.fai`
    /// parse.
    #[error("I/O failure on contig {chrom_name}: {source}")]
    Io {
        chrom_name: String,
        #[source]
        source: io::Error,
    },
}

/// Canonicalise a single FASTA byte to SAM-spec uppercase `ACGT`/`N`.
///
/// Uppercasing alone would leave IUPAC ambiguity codes (`R`, `Y`, `S`, `W`, `K`, `M`, `B`,
/// `D`, `H`, `V`), the RNA `U`, gap characters (`-`, `.`) and any other ASCII byte unchanged,
/// and a consumer comparing bases against `ACGT` is not built for them. So this function folds
/// any non-`ACGT` byte to `N` *after* uppercasing: `a`/`c`/`g`/`t` (soft-masked) map to
/// `A`/`C`/`G`/`T`, and everything else (`R`, `n`, `N`, `U`, `-`, `.`, stray whitespace bytes)
/// maps to `N`.
///
/// Read from a 256-entry table: every read the walk prepares has a reference window
/// canonicalised for the repeat-shift check, so this runs for every base of every read.
#[inline]
pub(crate) fn canonicalise(b: u8) -> u8 {
    CANONICAL[usize::from(b)]
}

/// [`canonicalise`] of every byte, built from the rule it states.
const CANONICAL: [u8; 256] = {
    let mut table = [b'N'; 256];
    let mut i = 0;
    while i < 4 {
        table[b"ACGT"[i] as usize] = b"ACGT"[i];
        table[b"acgt"[i] as usize] = b"ACGT"[i];
        i += 1;
    }
    table
};

#[cfg(test)]
mod tests {
    use super::*;

    /// The table gives the rule's answer for every byte: uppercase `ACGT` for either case of
    /// `ACGT`, `N` for anything else.
    #[test]
    fn every_byte_canonicalises_by_the_rule() {
        for b in 0..=255u8 {
            let by_rule = match b.to_ascii_uppercase() {
                upper @ (b'A' | b'C' | b'G' | b'T') => upper,
                _ => b'N',
            };
            assert_eq!(canonicalise(b), by_rule, "byte {b}");
        }
    }
}
