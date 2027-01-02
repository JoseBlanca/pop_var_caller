//! **One record as the pass holds it** (`doc/devel/ng/spec/neighbour_evidence_pass.md` §3.2): what
//! every sample's walk reads at it — each sample's genotype likelihoods from its `PL` and allele
//! shares from its `GP` — and the background template's shares from the record's `AF` (§3.3).
//!
//! The numbers are kept as `f32`, sample after sample in one array a field, because a window holds
//! one of these for every sample at every record and that is what bounds the pass's memory (§6). The
//! inputs carry far less precision than `f32` does: `PL` is in whole Phred units, `GP` at three
//! decimals.

use crate::calling::genotype_table::GenotypeTable;
use crate::float;
use crate::types::Ploidy;

/// **What one sample's column says at a record.**
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SampleRow {
    /// Written `.` in both `PL` and `GP` — set aside by the candidate step. The sample is not
    /// re-called here, and as a template it carries equal shares, no information (§3.2).
    Absent,
    /// A `PL` with every genotype equal: the sample's reads said nothing here, and calling wrote
    /// `./.` with its prior as `GP` (§4.2).
    Flat,
    /// A `PL` that is not flat: the sample's own reads said something — an *informative* record of
    /// the sample (§1.3).
    Informative,
}

/// One sample's `PL` and `GP` at a record, as parsed from its column; `None` for a column written
/// `.`.
#[derive(Clone, Copy, Debug)]
pub struct SampleColumns<'a> {
    /// `PL`, in the genotype table's order.
    pub phred_likelihoods: &'a [u32],
    /// `GP`, in the genotype table's order.
    pub genotype_posteriors: &'a [f64],
}

/// **One PASS record with rows, as every walk reads it.**
#[derive(Clone, Debug)]
pub struct SiteRecord {
    /// The record's written `POS`.
    pub position: u64,
    /// How many alleles the record writes, the reference included.
    pub allele_count: usize,
    /// The background template's share of each allele: the cohort's frequencies (§3.3).
    background_shares: Vec<f32>,
    /// What each sample's column says.
    rows: Vec<SampleRow>,
    /// Each sample's genotype likelihoods as their `PL` above the sample's lowest, `genotype_count`
    /// numbers a sample, read as `10^(−PL/10)` through [`likelihood_of`]; zeros where the sample
    /// is [`SampleRow::Absent`]. **Two bytes a genotype rather than the four of the `f32` it
    /// stands for**, and the same `f32` read back (pass spec §6).
    likelihoods: Vec<u16>,
    /// Each sample's expected share of its copies carrying each allele, from its `GP`,
    /// `allele_count` numbers a sample; zeros where the sample is [`SampleRow::Absent`].
    shares: Vec<f32>,
}

impl SiteRecord {
    /// Builds a record from its `POS`, its `AF` (one frequency per alternative allele) and each
    /// sample's `PL` and `GP` — `None` for a column written `.`.
    ///
    /// # Panics
    ///
    /// If a sample's `PL` or `GP` does not hold one number per diploid genotype over
    /// `alt_frequencies.len() + 1` alleles.
    #[must_use]
    pub fn new(
        position: u64,
        alt_frequencies: &[f64],
        samples: &[Option<SampleColumns<'_>>],
    ) -> Self {
        let allele_count = alt_frequencies.len() + 1;
        let diploid = Ploidy::try_new(2).expect("two copies is a ploidy");
        let table = GenotypeTable::build(diploid, allele_count);
        let table = table.view();
        let genotype_count = table.genotype_count();
        let copies_of = table.genotype_allele_counts();

        let mut background = Vec::with_capacity(allele_count);
        background_shares(alt_frequencies, &mut background);
        let mut rows = Vec::with_capacity(samples.len());
        let mut likelihoods = vec![0_u16; samples.len() * genotype_count];
        let mut shares = vec![0.0_f32; samples.len() * allele_count];
        // One sample's shares before rescaling, reused rather than allocated for each sample.
        let mut sample_shares = Vec::with_capacity(allele_count);
        for (sample, columns) in samples.iter().enumerate() {
            let Some(columns) = columns else {
                rows.push(SampleRow::Absent);
                continue;
            };
            assert!(
                columns.phred_likelihoods.len() == genotype_count
                    && columns.genotype_posteriors.len() == genotype_count,
                "a record at {position} with {allele_count} alleles has {genotype_count} genotypes; \
                 sample {sample} has {} PL and {} GP values",
                columns.phred_likelihoods.len(),
                columns.genotype_posteriors.len()
            );
            let lowest = columns.phred_likelihoods.iter().copied().min().unwrap_or(0);
            let flat = columns
                .phred_likelihoods
                .iter()
                .all(|&phred| phred == lowest);
            rows.push(if flat {
                SampleRow::Flat
            } else {
                SampleRow::Informative
            });
            for (out, &phred) in likelihoods[sample * genotype_count..(sample + 1) * genotype_count]
                .iter_mut()
                .zip(columns.phred_likelihoods)
            {
                *out = u16::try_from(phred - lowest).unwrap_or(u16::MAX);
            }
            // q(a) = Σ_g GP_g · copies_a(g) / 2, rescaled because GP is written rounded.
            sample_shares.clear();
            sample_shares.resize(allele_count, 0.0_f64);
            for (genotype, &posterior) in columns.genotype_posteriors.iter().enumerate() {
                let copies = &copies_of[genotype * allele_count..(genotype + 1) * allele_count];
                for (share, &count) in sample_shares.iter_mut().zip(copies) {
                    *share += posterior * f64::from(count) / 2.0;
                }
            }
            let total: f64 = sample_shares.iter().sum();
            for (out, share) in shares[sample * allele_count..(sample + 1) * allele_count]
                .iter_mut()
                .zip(&sample_shares)
            {
                *out = if total > 0.0 {
                    (share / total) as f32
                } else {
                    1.0 / allele_count as f32
                };
            }
        }
        Self {
            position,
            allele_count,
            background_shares: background.iter().map(|&share| share as f32).collect(),
            rows,
            likelihoods,
            shares,
        }
    }

    /// **Leaves `sample` out of the record**: its column is written as it came, its walk reads
    /// nothing there and no other sample copies it there. For the segments the sample carries
    /// duplicated, whose genotypes calling gave up on.
    pub fn leave_out(&mut self, sample: usize) {
        let genotypes = self.genotype_count();
        self.rows[sample] = SampleRow::Absent;
        self.likelihoods[sample * genotypes..(sample + 1) * genotypes].fill(0);
        self.shares[sample * self.allele_count..(sample + 1) * self.allele_count].fill(0.0);
    }

    /// How many diploid genotypes the record has.
    #[must_use]
    pub fn genotype_count(&self) -> usize {
        self.allele_count * (self.allele_count + 1) / 2
    }

    /// **The bytes the record holds on the heap** — what a window pays for it besides its line and
    /// its reads (pass spec §6). Counted from the arrays' lengths, not their capacities, and a row
    /// at one byte: the count places the windows, so it must not depend on how the allocator or
    /// the compiler sized anything.
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        (self.background_shares.len() + self.shares.len()) * std::mem::size_of::<f32>()
            + self.likelihoods.len() * std::mem::size_of::<u16>()
            + self.rows.len()
    }

    /// **Takes the record's numbers out** — its likelihoods and allele shares, the background's
    /// and each sample's — and leaves its position, allele count and rows, all a window whose walks
    /// skip the record reads of it (pass spec §6, thinned margins). [`Self::put_numbers`] puts
    /// them back.
    pub fn take_numbers(&mut self) -> RecordNumbers {
        RecordNumbers {
            background_shares: std::mem::take(&mut self.background_shares),
            likelihoods: std::mem::take(&mut self.likelihoods),
            shares: std::mem::take(&mut self.shares),
        }
    }

    /// Puts back the numbers [`Self::take_numbers`] took.
    pub fn put_numbers(&mut self, numbers: RecordNumbers) {
        self.background_shares = numbers.background_shares;
        self.likelihoods = numbers.likelihoods;
        self.shares = numbers.shares;
    }

    /// How many samples the record has a column for.
    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.rows.len()
    }

    /// What sample `sample`'s column says.
    #[must_use]
    pub fn row(&self, sample: usize) -> SampleRow {
        self.rows[sample]
    }

    /// **Whether any walk uses this record** (§5): it needs at least two samples with rows, one to
    /// re-call and one to copy from.
    #[must_use]
    pub fn is_site(&self) -> bool {
        self.rows
            .iter()
            .filter(|&&row| row != SampleRow::Absent)
            .take(2)
            .count()
            == 2
    }

    /// Sample `sample`'s genotype likelihoods; flat where the sample is absent, which in a walk is
    /// an emission of one in every state.
    pub fn likelihoods(&self, sample: usize) -> impl Iterator<Item = f64> + '_ {
        let genotypes = self.genotype_count();
        let absent = self.rows[sample] == SampleRow::Absent;
        self.likelihoods[sample * genotypes..(sample + 1) * genotypes]
            .iter()
            .map(move |&above_lowest| {
                if absent {
                    1.0
                } else {
                    f64::from(likelihood_of(above_lowest))
                }
            })
    }

    /// Sample `sample`'s allele shares as a template; `1/A` each where the sample is absent
    /// (§3.2).
    pub fn template_shares(&self, sample: usize) -> impl Iterator<Item = f64> + '_ {
        let alleles = self.allele_count;
        let absent = self.rows[sample] == SampleRow::Absent;
        self.shares[sample * alleles..(sample + 1) * alleles]
            .iter()
            .map(move |&share| {
                if absent {
                    1.0 / alleles as f64
                } else {
                    f64::from(share)
                }
            })
    }

    /// The background template's allele shares (§3.3).
    pub fn background_shares(&self) -> impl Iterator<Item = f64> + '_ {
        self.background_shares.iter().map(|&share| f64::from(share))
    }
}

/// **A record's numbers, taken out of it** ([`SiteRecord::take_numbers`]) to be held as bytes
/// while no walk reads them.
#[derive(Debug, Default)]
pub struct RecordNumbers {
    background_shares: Vec<f32>,
    likelihoods: Vec<u16>,
    shares: Vec<f32>,
}

impl RecordNumbers {
    /// Appends the numbers to `out`, each array its length and then its values, little-endian.
    pub fn write_to(&self, out: &mut Vec<u8>) {
        let length = |out: &mut Vec<u8>, length: usize| {
            out.extend_from_slice(
                &u32::try_from(length)
                    .expect("a record's array fits u32")
                    .to_le_bytes(),
            );
        };
        length(out, self.background_shares.len());
        for value in &self.background_shares {
            out.extend_from_slice(&value.to_le_bytes());
        }
        length(out, self.likelihoods.len());
        for value in &self.likelihoods {
            out.extend_from_slice(&value.to_le_bytes());
        }
        length(out, self.shares.len());
        for value in &self.shares {
            out.extend_from_slice(&value.to_le_bytes());
        }
    }

    /// Reads back what [`Self::write_to`] wrote at the start of `bytes`, and moves `bytes` past it.
    ///
    /// # Panics
    ///
    /// If `bytes` does not start with what [`Self::write_to`] writes: the stage reads only what it
    /// wrote.
    #[must_use]
    pub fn read_from(bytes: &mut &[u8]) -> Self {
        fn take<const N: usize>(bytes: &mut &[u8]) -> [u8; N] {
            let (head, rest) = bytes.split_at(N);
            *bytes = rest;
            head.try_into().expect("N bytes")
        }
        let length = |bytes: &mut &[u8]| u32::from_le_bytes(take(bytes)) as usize;
        let count = length(bytes);
        let background_shares = (0..count)
            .map(|_| f32::from_le_bytes(take(bytes)))
            .collect();
        let count = length(bytes);
        let likelihoods = (0..count)
            .map(|_| u16::from_le_bytes(take(bytes)))
            .collect();
        let count = length(bytes);
        let shares = (0..count)
            .map(|_| f32::from_le_bytes(take(bytes)))
            .collect();
        Self {
            background_shares,
            likelihoods,
            shares,
        }
    }
}

/// **The likelihood a `PL` this far above the sample's lowest stands for**, `10^(−PL/10)` as an
/// `f32`, read from a table of every `u16` made once by that same expression — so a record holds
/// two bytes a genotype and its walks read the value it held as an `f32` before.
///
/// **Clamping at `u16::MAX` changes nothing**: from about 455 up the `f32` is zero, as it is at
/// every larger `PL`.
#[must_use]
pub fn likelihood_of(above_lowest: u16) -> f32 {
    static TABLE: std::sync::OnceLock<Box<[f32]>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        (0..=u16::MAX)
            .map(|phred| float::powf(10.0, -f64::from(phred) / 10.0) as f32)
            .collect()
    })[usize::from(above_lowest)]
}

/// **The background template's allele shares** at a record (spec §3.3): the cohort's allele
/// frequencies, the reference taking what the alternatives leave. `AF` is written rounded, so the
/// alternatives can sum past one; the reference is then 0 and the shares are rescaled to sum to one.
/// Written into `shares`, which is cleared first.
pub fn background_shares(alt_frequencies: &[f64], shares: &mut Vec<f64>) {
    shares.clear();
    let alternatives: f64 = alt_frequencies.iter().sum();
    shares.push((1.0 - alternatives).max(0.0));
    shares.extend(alt_frequencies.iter().map(|frequency| frequency.max(0.0)));
    let total: f64 = shares.iter().sum();
    let count = shares.len() as f64;
    for share in shares.iter_mut() {
        *share = if total > 0.0 {
            *share / total
        } else {
            1.0 / count
        };
    }
}

#[cfg(test)]
mod tests;
