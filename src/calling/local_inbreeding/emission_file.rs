//! **The first pass's output: each sample's genotype likelihoods at the cohort's biallelic SNP
//! sites, on disk** (`doc/devel/ng/spec/local_autozygosity.md` §4.1).
//!
//! The file is written in genome order, in chunks of [`SITES_PER_CHUNK`] sites, each chunk
//! compressed with zstd:
//!
//! ```text
//!   magic       8 bytes  "PVCAZEM4"
//!   samples     u32
//!   chunks      repeated:
//!     sites                 u32
//!     site table length     u64, then the site table, compressed: per site contig u32,
//!                           position u64, alternative frequency f32, samples scored f32
//!     slice lengths         u32 per sample
//!     slices                per sample, its sites' likelihoods, three bytes a site, compressed
//!                           on its own
//! ```
//!
//! **Each sample's slice is compressed on its own** so the fit, which reads a batch of samples at a
//! time, reads and decompresses only that batch's bytes and seeks past the rest: at thousands of
//! samples a file read whole for every batch would be read a hundred times.
//!
//! A likelihood byte is the genotype's likelihood on the Phred scale relative to the site's most
//! likely genotype for that sample, capped at 255; three zeros mean the reads say nothing.
//! Integers and floats are little-endian.

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const MAGIC: &[u8; 8] = b"PVCAZEM4";

/// **Sites a chunk holds.** At 63 samples a chunk is about 0.8 MB before compression, small enough
/// to hold one at a time and large enough that the per-chunk header is noise.
pub const SITES_PER_CHUNK: usize = 4_096;

/// The zstd level: fast, since the file is written once and read once a batch of samples.
const COMPRESSION_LEVEL: i32 = 3;

/// The largest likelihood byte: a ratio of 10^25.5 to the best genotype, past which nothing in the
/// model changes.
pub const LARGEST_PHRED: f64 = 255.0;

/// **What one site says, shared by every sample.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteHeader {
    /// The contig's index in the reference.
    pub contig: u32,
    /// The site's 1-based position.
    pub position: u64,
    /// The alternative allele's cohort frequency under random mating (the first pass sets every
    /// coefficient to 0).
    pub alternative_frequency: f32,
    /// How many samples the calling loop scored at the site: half its expected allele copies.
    pub samples_scored: f32,
}

/// One site's row as the first pass writes it.
#[derive(Debug, Clone, PartialEq)]
pub struct SiteRow {
    pub header: SiteHeader,
    /// One entry a sample of the run, in the run's order.
    pub likelihood_phred: Vec<[u8; 3]>,
}

/// The linear likelihoods of three Phred bytes, the best 1.
#[must_use]
pub fn likelihoods_of(phred: [u8; 3]) -> [f64; 3] {
    phred.map(|value| crate::float::powf(10.0, -f64::from(value) / 10.0))
}

/// What a finished write produced.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct EmissionFileStats {
    pub sites: u64,
    pub bytes: u64,
}

/// Errors reading or writing the file.
#[derive(Debug, thiserror::Error)]
pub enum EmissionFileError {
    #[error("{action} {path}: {source}")]
    Io {
        action: &'static str,
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path} is not an autozygosity emission file (its first bytes are not {MAGIC:?})")]
    NotAnEmissionFile { path: PathBuf },
    #[error("{path}: a chunk is truncated or malformed")]
    Malformed { path: PathBuf },
    #[error("{path} holds {found} samples' likelihoods; this run has {expected}")]
    SampleCount {
        path: PathBuf,
        found: usize,
        expected: usize,
    },
}

/// Writes rows in genome order, a chunk at a time.
pub struct EmissionFileWriter {
    path: PathBuf,
    out: BufWriter<File>,
    samples: usize,
    pending: Vec<SiteRow>,
    stats: EmissionFileStats,
}

impl EmissionFileWriter {
    /// Create the file for a run of `samples` samples.
    ///
    /// # Errors
    ///
    /// When the file cannot be created or written.
    pub fn create(path: &Path, samples: usize) -> Result<Self, EmissionFileError> {
        let io = |action| {
            move |source| EmissionFileError::Io {
                action,
                path: path.to_path_buf(),
                source,
            }
        };
        let mut out = BufWriter::new(File::create(path).map_err(io("creating"))?);
        out.write_all(MAGIC).map_err(io("writing"))?;
        out.write_all(&(samples as u32).to_le_bytes())
            .map_err(io("writing"))?;
        Ok(Self {
            path: path.to_path_buf(),
            out,
            samples,
            pending: Vec::with_capacity(SITES_PER_CHUNK),
            stats: EmissionFileStats {
                sites: 0,
                bytes: (MAGIC.len() + 4) as u64,
            },
        })
    }

    /// Add one row; it must hold one entry per sample of the run.
    ///
    /// # Errors
    ///
    /// When a full chunk cannot be written.
    ///
    /// # Panics
    ///
    /// When the row's sample count is not the run's.
    pub fn push(&mut self, row: SiteRow) -> Result<(), EmissionFileError> {
        assert_eq!(
            row.likelihood_phred.len(),
            self.samples,
            "a site row holds one entry a sample of the run"
        );
        self.pending.push(row);
        if self.pending.len() == SITES_PER_CHUNK {
            self.flush_chunk()?;
        }
        Ok(())
    }

    fn flush_chunk(&mut self) -> Result<(), EmissionFileError> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let n = self.pending.len();
        let compress = |raw: &[u8]| {
            zstd::bulk::compress(raw, COMPRESSION_LEVEL).map_err(|source| EmissionFileError::Io {
                action: "compressing a chunk of",
                path: self.path.clone(),
                source,
            })
        };
        let mut sites = Vec::with_capacity(n * 20);
        for row in &self.pending {
            sites.extend_from_slice(&row.header.contig.to_le_bytes());
            sites.extend_from_slice(&row.header.position.to_le_bytes());
            sites.extend_from_slice(&row.header.alternative_frequency.to_le_bytes());
            sites.extend_from_slice(&row.header.samples_scored.to_le_bytes());
        }
        let sites = compress(&sites)?;
        let mut slices = Vec::with_capacity(self.samples);
        let mut raw = Vec::with_capacity(n * 3);
        for sample in 0..self.samples {
            raw.clear();
            for row in &self.pending {
                raw.extend_from_slice(&row.likelihood_phred[sample]);
            }
            slices.push(compress(&raw)?);
        }
        let mut chunk = Vec::with_capacity(
            4 + 8 + sites.len() + 4 * self.samples + slices.iter().map(Vec::len).sum::<usize>(),
        );
        chunk.extend_from_slice(&(n as u32).to_le_bytes());
        chunk.extend_from_slice(&(sites.len() as u64).to_le_bytes());
        chunk.extend_from_slice(&sites);
        for slice in &slices {
            chunk.extend_from_slice(&(slice.len() as u32).to_le_bytes());
        }
        for slice in &slices {
            chunk.extend_from_slice(slice);
        }
        self.out
            .write_all(&chunk)
            .map_err(|source| EmissionFileError::Io {
                action: "writing",
                path: self.path.clone(),
                source,
            })?;
        self.stats.sites += n as u64;
        self.stats.bytes += chunk.len() as u64;
        self.pending.clear();
        Ok(())
    }

    /// Write the last chunk and close the file.
    ///
    /// # Errors
    ///
    /// When the last chunk cannot be written or flushed.
    pub fn finish(mut self) -> Result<EmissionFileStats, EmissionFileError> {
        self.flush_chunk()?;
        self.out.flush().map_err(|source| EmissionFileError::Io {
            action: "flushing",
            path: self.path.clone(),
            source,
        })?;
        Ok(self.stats)
    }
}

/// **What a read of an emission file returns**: the sites, and one vector of likelihood bytes for
/// each sample asked for.
#[derive(Debug, Clone, PartialEq)]
pub struct SitesAndLikelihoods {
    pub headers: Vec<SiteHeader>,
    /// One vector a sample asked for, in the order asked, each one entry a site.
    pub likelihoods: Vec<Vec<[u8; 3]>>,
}

/// Reads into `buffer` until it is full or the input ends; returns how many bytes were read.
fn read_up_to(input: &mut impl Read, buffer: &mut [u8]) -> std::io::Result<usize> {
    let mut filled = 0;
    while filled < buffer.len() {
        match input.read(&mut buffer[filled..]) {
            Ok(0) => break,
            Ok(read) => filled += read,
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(filled)
}

/// **The sites, and the likelihoods of the samples asked for**, read from the whole file.
///
/// `samples` are indices into the run's sample order; the result holds one vector per index, in
/// the same order, each one entry a site.
///
/// # Errors
///
/// When the file cannot be read, is not an emission file, or holds another sample count.
pub fn read_samples(
    path: &Path,
    run_samples: usize,
    samples: &[usize],
) -> Result<SitesAndLikelihoods, EmissionFileError> {
    let io = |source| EmissionFileError::Io {
        action: "reading",
        path: path.to_path_buf(),
        source,
    };
    let malformed = || EmissionFileError::Malformed {
        path: path.to_path_buf(),
    };
    let mut input = BufReader::new(File::open(path).map_err(io)?);
    let mut magic = [0u8; 8];
    input.read_exact(&mut magic).map_err(io)?;
    if &magic != MAGIC {
        return Err(EmissionFileError::NotAnEmissionFile {
            path: path.to_path_buf(),
        });
    }
    let mut word = [0u8; 4];
    input.read_exact(&mut word).map_err(io)?;
    let found = u32::from_le_bytes(word) as usize;
    if found != run_samples {
        return Err(EmissionFileError::SampleCount {
            path: path.to_path_buf(),
            found,
            expected: run_samples,
        });
    }
    let mut headers = Vec::new();
    let mut likelihoods: Vec<Vec<[u8; 3]>> = vec![Vec::new(); samples.len()];
    let mut wanted: Vec<(usize, usize)> = samples
        .iter()
        .copied()
        .enumerate()
        .map(|(slot, sample)| (sample, slot))
        .collect();
    wanted.sort_unstable();
    let mut compressed = Vec::new();
    let mut lengths = vec![0u32; run_samples];
    loop {
        let mut word = [0u8; 4];
        // A clean end falls between chunks; a file that ends inside a chunk's first word was cut
        // short, and is refused like one cut anywhere else.
        match read_up_to(&mut input, &mut word).map_err(io)? {
            0 => break,
            4 => {}
            _ => return Err(malformed()),
        }
        let n = u32::from_le_bytes(word) as usize;
        let mut length = [0u8; 8];
        input.read_exact(&mut length).map_err(io)?;
        compressed.resize(u64::from_le_bytes(length) as usize, 0);
        input.read_exact(&mut compressed).map_err(io)?;
        let raw = zstd::stream::decode_all(compressed.as_slice()).map_err(io)?;
        if raw.len() != n * 20 {
            return Err(malformed());
        }
        for site in 0..n {
            let at = site * 20;
            let field = |from: usize, to: usize| &raw[at + from..at + to];
            headers.push(SiteHeader {
                contig: u32::from_le_bytes(field(0, 4).try_into().unwrap_or_default()),
                position: u64::from_le_bytes(field(4, 12).try_into().unwrap_or_default()),
                alternative_frequency: f32::from_le_bytes(
                    field(12, 16).try_into().unwrap_or_default(),
                ),
                samples_scored: f32::from_le_bytes(field(16, 20).try_into().unwrap_or_default()),
            });
        }
        for slot in &mut lengths {
            input.read_exact(&mut word).map_err(io)?;
            *slot = u32::from_le_bytes(word);
        }
        // **Only the slices asked for are read and decompressed**; the others are skipped by a
        // seek, so a batch of samples costs its own bytes, not the whole file's.
        let mut at_sample = 0;
        for (index, &(sample, slot)) in wanted.iter().enumerate() {
            // A sample asked for twice sits twice in a row once sorted: its slice was just read.
            if index > 0 && wanted[index - 1].0 == sample {
                let previous_slot = wanted[index - 1].1;
                let read =
                    likelihoods[previous_slot][likelihoods[previous_slot].len() - n..].to_vec();
                likelihoods[slot].extend(read);
                continue;
            }
            let skip: i64 = lengths[at_sample..sample]
                .iter()
                .map(|&l| i64::from(l))
                .sum();
            input.seek_relative(skip).map_err(io)?;
            compressed.resize(lengths[sample] as usize, 0);
            input.read_exact(&mut compressed).map_err(io)?;
            let raw = zstd::stream::decode_all(compressed.as_slice()).map_err(io)?;
            if raw.len() != n * 3 {
                return Err(malformed());
            }
            likelihoods[slot].extend(raw.as_chunks::<3>().0.iter().copied());
            at_sample = sample + 1;
        }
        let rest: i64 = lengths[at_sample..].iter().map(|&l| i64::from(l)).sum();
        input.seek_relative(rest).map_err(io)?;
    }
    Ok(SitesAndLikelihoods {
        headers,
        likelihoods,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Write `sites` rows for `samples` samples.
    fn written(path: &Path, samples: usize, sites: usize) {
        let mut writer = EmissionFileWriter::create(path, samples).expect("created");
        for site in 0..sites {
            writer
                .push(SiteRow {
                    header: SiteHeader {
                        contig: (site / 3_000) as u32,
                        position: 1 + site as u64 * 10,
                        alternative_frequency: 0.25,
                        samples_scored: 3.0,
                    },
                    likelihood_phred: (0..samples)
                        .map(|sample| [sample as u8, (site % 200) as u8, 255])
                        .collect(),
                })
                .expect("pushed");
        }
        let stats = writer.finish().expect("finished");
        assert_eq!(stats.sites, sites as u64);
    }

    /// **Rows survive the file, across a chunk boundary, for any subset of samples.**
    #[test]
    fn rows_survive_a_round_trip_across_chunks() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        let samples = 3;
        let sites = SITES_PER_CHUNK + 17;
        written(&path, samples, sites);
        let read = read_samples(&path, samples, &[2, 0]).expect("read");
        assert_eq!(read.headers.len(), sites);
        assert_eq!(
            read.headers[sites - 1].position,
            1 + (sites as u64 - 1) * 10
        );
        assert_eq!(read.likelihoods[0][5], [2, 5, 255]);
        assert_eq!(
            read.likelihoods[1][SITES_PER_CHUNK + 3],
            [0, ((SITES_PER_CHUNK + 3) % 200) as u8, 255]
        );
        assert!(matches!(
            read_samples(&path, 4, &[0]),
            Err(EmissionFileError::SampleCount { .. })
        ));
    }

    /// **A sample asked for twice is read twice, not a panic**: once sorted, its second copy
    /// would have sliced the chunk's lengths backwards.
    #[test]
    fn a_sample_asked_for_twice_is_read_twice() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        written(&path, 3, SITES_PER_CHUNK + 5);
        let read = read_samples(&path, 3, &[1, 2, 1]).expect("read");
        assert_eq!(read.likelihoods[0], read.likelihoods[2]);
        assert_eq!(read.likelihoods[0].len(), SITES_PER_CHUNK + 5);
        assert_eq!(read.likelihoods[1][0], [2, 0, 255]);
    }

    /// **A file cut one to three bytes into a chunk's first word is refused**, not read as one
    /// that ended between chunks.
    #[test]
    fn a_file_cut_inside_a_chunks_first_word_is_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        written(&path, 2, 10);
        assert!(read_samples(&path, 2, &[0]).is_ok());
        let mut bytes = std::fs::read(&path).expect("read");
        bytes.extend_from_slice(&[1, 0]);
        std::fs::write(&path, bytes).expect("written");
        assert!(matches!(
            read_samples(&path, 2, &[0]),
            Err(EmissionFileError::Malformed { .. })
        ));
    }

    /// **Another kind of file is refused by its first bytes.**
    #[test]
    fn a_file_that_does_not_start_as_an_emission_file_is_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        written(&path, 2, 10);
        let mut bytes = std::fs::read(&path).expect("read");
        bytes[0] ^= 1;
        std::fs::write(&path, bytes).expect("written");
        assert!(matches!(
            read_samples(&path, 2, &[0]),
            Err(EmissionFileError::NotAnEmissionFile { .. })
        ));
    }

    /// **A chunk whose blocks hold more sites than it says is refused**, whether it is the block
    /// of sites or a sample's likelihoods: read on, a site would get another's numbers.
    #[test]
    fn a_chunk_whose_blocks_do_not_hold_its_sites_is_refused() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        // One sample and one chunk that says it holds 2 sites.
        let read = |site_bytes: usize, likelihood_bytes: usize| {
            let sites = zstd::stream::encode_all(vec![0u8; site_bytes].as_slice(), 1).unwrap();
            let slice =
                zstd::stream::encode_all(vec![0u8; likelihood_bytes].as_slice(), 1).unwrap();
            let bytes = [
                MAGIC.as_slice(),
                &1u32.to_le_bytes(),
                &2u32.to_le_bytes(),
                &(sites.len() as u64).to_le_bytes(),
                &sites,
                &(slice.len() as u32).to_le_bytes(),
                &slice,
            ]
            .concat();
            std::fs::write(&path, bytes).expect("written");
            read_samples(&path, 1, &[0])
        };
        assert_eq!(read(2 * 20, 2 * 3).expect("well formed").headers.len(), 2);
        for (site_bytes, likelihood_bytes) in [(3 * 20, 2 * 3), (2 * 20, 3 * 3)] {
            assert!(
                matches!(
                    read(site_bytes, likelihood_bytes),
                    Err(EmissionFileError::Malformed { .. })
                ),
                "{site_bytes} bytes of sites, {likelihood_bytes} of likelihoods"
            );
        }
    }
}
