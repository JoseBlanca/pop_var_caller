//! **The first pass's output: each sample's genotype likelihoods at the cohort's biallelic SNP
//! sites, on disk** (`doc/devel/ng/spec/local_autozygosity.md` §4.1).
//!
//! The file is written in genome order, in chunks of [`SITES_PER_CHUNK`] sites, each chunk
//! compressed with zstd:
//!
//! ```text
//!   magic       8 bytes  "PVCAZEM1"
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

const MAGIC: &[u8; 8] = b"PVCAZEM2";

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

/// **The chance that one read at a site comes from another copy of the sequence** — a collapsed
/// paralog, a misplaced read — and so shows an allele the sample does not carry (spec §3.1).
///
/// The calling model charges a read showing the other allele of a homozygote only as a sequencing
/// error: one Phred-36 read is a misread about 1 time in 4,000. Read that way, a sample with one
/// reference read among six variant reads is a heterozygote by a factor of about 30, and a stretch
/// of such sites reads as non-autozygous genome. The model of autozygosity should not lean on such a
/// site: a heterozygote's reads split about half and half, and one read in seven is what a stray
/// read gives. With a stray read 2 times in 100, one reference read among five variant reads
/// weighs about evenly between the two genotypes (1.2 to 1 for the homozygote), and among six 2.3
/// to 1; two among six still favour the heterozygote 11 times over, and three among six 2,000
/// times. At three reads a site the split says little, and little changes: one reference read
/// beside two variant reads keeps the heterozygote 6.5 times ahead.
pub const STRAY_READ_RATE: f64 = 0.02;

/// **A sample's three genotype log-likelihoods with stray reads allowed at the homozygotes**
/// (spec §3.1).
///
/// Each homozygote's likelihood is raised to what the reads would have if every read showing the
/// other allele were a stray read, at `stray_read_rate` a read, whenever that is the larger. The
/// stray-read likelihood is written relative to the heterozygote's, whose reads are each allele's
/// with probability one half: at the homozygote for the alternative allele, `r` reference reads and
/// `a` alternative reads have `(2s)^r · (2(1 − s))^a` times the heterozygote's likelihood. A
/// homozygote with no read showing the other allele has nothing to explain and is left as it is,
/// and so are flat likelihoods (the reads say nothing).
#[must_use]
pub fn with_stray_reads(
    log_likelihoods: [f64; 3],
    reference_reads: u32,
    alternative_reads: u32,
    stray_read_rate: f64,
) -> [f64; 3] {
    let flat = log_likelihoods
        .iter()
        .all(|&value| value == log_likelihoods[0]);
    if stray_read_rate <= 0.0 || flat {
        return log_likelihoods;
    }
    let stray = crate::float::ln(2.0 * stray_read_rate);
    let own = crate::float::ln(2.0 * (1.0 - stray_read_rate));
    let heterozygote = log_likelihoods[1];
    let with_strays = |other_reads: u32, own_reads: u32, calling_model: f64| {
        if other_reads == 0 {
            return calling_model;
        }
        calling_model
            .max(heterozygote + f64::from(other_reads) * stray + f64::from(own_reads) * own)
    };
    [
        with_strays(alternative_reads, reference_reads, log_likelihoods[0]),
        heterozygote,
        with_strays(reference_reads, alternative_reads, log_likelihoods[2]),
    ]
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

/// The sites of an emission file, and one vector of likelihood bytes for each sample asked for.
pub type SitesAndLikelihoods = (Vec<SiteHeader>, Vec<Vec<[u8; 3]>>);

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
        match input.read_exact(&mut word) {
            Ok(()) => {}
            Err(error) if error.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(error) => return Err(io(error)),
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
        for &(sample, slot) in &wanted {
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
    Ok((headers, likelihoods))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **One stray read among many does not make a heterozygote; a balanced split still does.**
    #[test]
    fn one_stray_read_among_many_weighs_little_and_a_balanced_split_keeps_its_weight() {
        // One reference read among six variant reads: the calling model's homozygote is 30 times
        // less likely than the heterozygote.
        let skewed = with_stray_reads([-30.0, 0.0, -crate::float::ln(30.0)], 1, 6, 0.02);
        let ratio = crate::float::exp(skewed[2] - skewed[1]);
        assert!((2.0..=2.5).contains(&ratio), "hom-alt / het = {ratio}");
        // Three of six: the heterozygote stays 2,000 times ahead.
        let balanced = with_stray_reads([-20.0, 0.0, -20.0], 3, 3, 0.02);
        assert!(balanced[2] < -7.5 && balanced[0] < -7.5, "{balanced:?}");
        // The heterozygote never moves, a homozygote only rises, and no reads change nothing.
        assert_eq!(skewed[1], 0.0);
        assert!(skewed[0] >= -30.0);
        assert_eq!(
            with_stray_reads([-5.0, 0.0, -7.0], 0, 0, 0.02),
            [-5.0, 0.0, -7.0]
        );
        // A homozygote with no read showing the other allele is left alone, and so are flat
        // likelihoods.
        assert_eq!(with_stray_reads([-9.0, 0.0, -1.0], 0, 3, 0.02)[2], -1.0);
        assert_eq!(
            with_stray_reads([0.0, 0.0, 0.0], 4, 1, 0.02),
            [0.0, 0.0, 0.0]
        );
        assert_eq!(
            with_stray_reads([-5.0, 0.0, -7.0], 1, 6, 0.0),
            [-5.0, 0.0, -7.0]
        );
    }

    /// **Rows survive the file, across a chunk boundary, for any subset of samples.**
    #[test]
    fn rows_survive_a_round_trip_across_chunks() {
        let dir = tempfile::tempdir().expect("a temporary directory");
        let path = dir.path().join("emissions.bin");
        let samples = 3;
        let mut writer = EmissionFileWriter::create(&path, samples).expect("created");
        let sites = SITES_PER_CHUNK + 17;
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
        let (headers, likelihoods) = read_samples(&path, samples, &[2, 0]).expect("read");
        assert_eq!(headers.len(), sites);
        assert_eq!(headers[sites - 1].position, 1 + (sites as u64 - 1) * 10);
        assert_eq!(likelihoods[0][5], [2, 5, 255]);
        assert_eq!(
            likelihoods[1][SITES_PER_CHUNK + 3],
            [0, ((SITES_PER_CHUNK + 3) % 200) as u8, 255]
        );
        assert!(matches!(
            read_samples(&path, 4, &[0]),
            Err(EmissionFileError::SampleCount { .. })
        ));
    }
}
