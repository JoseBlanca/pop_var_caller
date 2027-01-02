//! **The chance a read was placed here from another copy of its sequence** — a read-level
//! misplacement probability that the SNP/indel likelihood weighs each read by.
//!
//! # The error this models
//!
//! In a segmental duplication, or wherever the sample carries a copy of a stretch the reference
//! holds once, a read from the other copy can be placed here. It carries that copy's bases, so
//! wherever the two copies differ it shows a mismatch, and several such reads make a false
//! heterozygote; at a homozygous variant, a few reads from a copy that lacks it make the call
//! heterozygous. The aligner's mapping quality says so only where it saw the other copy in the
//! reference, and even then it is too confident: on HG002 at 30x the reads showing the variant at
//! pvc's false heterozygous SNPs in segmental duplications map at a median of 32 and carry 3.5
//! other mismatches each, the reference reads beside them at 70 and 0.6
//! (`tmp/dv_gap/genome/REPORT.md` §4.1).
//!
//! # What is computed
//!
//! For each read, the odds that it came from elsewhere:
//!
//! `odds = (10^(−MAPQ/10) + π) · LR(k)`,
//!
//! - `10^(−MAPQ/10)` is what the aligner says about the copies it saw;
//! - `π` is the prior that the read came from a copy it could not see;
//! - `k` is the number of the read's substitutions (base quality 20 or more) that **no variant
//!   of this sample explains**, each weighted by the chance its column could have confirmed a
//!   heterozygote (below);
//! - `LR(k)` is how much likelier those `k` differences are if the read came from a copy `X`
//!   divergent than if it was placed right with a per-base error `e`:
//!   `((X + e)/e)^k · ((1 − X − e)/(1 − e))^(L − k)` over the read's `L` compared bases, each
//!   weighted the same way.
//!
//! The read's misplacement probability is `m = odds / (1 + odds)`. The read carries `ln(1 − m)`
//! ([`PreparedRead::ln_placed`]); the walk pools it into each observation's
//! [`MisplacementSums`](crate::types::MisplacementSums), which the psp stores beside `q_sum`, and
//! the likelihood scores a read as `(1 − m) · own(read | g) + m` — **a read that surely came from
//! elsewhere costs every genotype the same** (`read_likelihoods.md` §2.1, amended 2026-12-11).
//!
//! **Under [`ReadStray::On`] the aligner's term leaves the read** (`read_stray.md` §3.1, §3.4).
//! The read carries `d`, the same odds with `π` alone as the prior, and its error is its base
//! error floored at `min(d, 1/1000)`. Calling forms `m = 1 − (1 − a)(1 − d)`, `a` from its read
//! group's misplacement table, which is measured after the walk. On by default since
//! 2026-12-20 (`PVC_READ_STRAY=off` restores principled's treatment for a comparison run).
//!
//! *Until 2026-12-11 `m` replaced the read's mapping error where it was the larger, so it reached
//! the likelihood as a larger chance of a misread. A misread still favours a heterozygote: a
//! reference read at a homozygous-alternative site at `m` near one half cost `ln(1/6)` under
//! `1/1` and `ln(1/3)` under `0/1`, so a read the model was sure came from elsewhere still argued
//! for the heterozygote by 0.69 natural-log units
//! (`doc/devel/reports/implementations/het_balance_2026-12-11.md` §2.3).* Everything is computed
//! in log space, so a read with thousands of unexplained differences (a long read from a
//! divergent copy) gets `ln(1 − m)` at [`MIN_LN_PLACED`], not an overflow.
//!
//! # Assumptions the model makes
//!
//! - **The mapping quality is treated as a prior, and the mismatches update it.** An aligner's
//!   MAPQ is already a posterior given the read's bases — the mismatches are part of why the
//!   alternative placement scored lower — so multiplying `10^(−MAPQ/10)` by `LR(k)` counts them a
//!   second time. It is done on purpose: in segmental duplications MAPQ is far too confident (the
//!   median of 32 above, for reads that make false heterozygotes), and the genome-wide
//!   measurement (`doc/devel/reports/reviews/dv_gap_dvgap-misplace_2026-12-04.md`) is of this
//!   form. The alternative, `10^(−MAPQ/10) + π · LR(k)`, has not been measured.
//! - **The column test is diploid with a heterozygosity of 1 in 1,000**
//!   ([`COLUMN_HETEROZYGOSITY`]), whatever ploidy and diversity the run declares. In a
//!   tetraploid a simplex variant shows in fewer of a column's reads than a diploid
//!   heterozygote does, so at low depth it is explained less often than it should be and its
//!   reads are charged a little more; in a species ten times as diverse a column calls slightly
//!   fewer variants than it should. Both move the charge of correctly placed reads, at low
//!   depth, by amounts of the size worked out in the review
//!   (`doc/devel/reports/reviews/code_review_fix1_misplace_2026-12-05.md`, question 4).
//! - **Only this sample's reads are seen** — psps are built per sample, so a variant another
//!   sample carries does not explain a difference here.
//!
//! # Which differences are explained, and why that needs to look ahead
//!
//! A difference is explained when the sample's own reads say it carries a variant there: a
//! one-column genotyper ([`column_calls_variant`]) calls the column non-reference. That is a
//! question about the *column*, and the walk sees a column whole only once every read covering
//! it has arrived. So the read stream is held back by one read length: a read is released when
//! the stream has moved past its last base ([`MisplacementLookahead`]), and the columns it covers
//! are complete by then.
//!
//! A difference the column does not call counts by **the chance its column could have
//! confirmed a heterozygous variant at all** ([`confirmation_chance`]), and so does each
//! compared base: a read is not charged for what its sample's depth could not have explained.
//! That chance is not monotone in depth — 1 in 2 at one read (the read's own difference is a
//! call), 1 in 4 at two, 1 in 2 at three, 11 in 16 at four, one from about 30 on — so a column
//! covered once explains every difference in it and, at about 1x, the term is inert. That is the
//! intended degradation for the thinnest samples.
//!
//! # Reads to the left of a segment
//!
//! A read that starts before the segment being walked needs the columns to its left, which the
//! reads ending before the segment fill. The stream feeding the look-ahead
//! (`locus_generation::pileup::generator`) asks for those reads too and hands them in through
//! [`MisplacementLookahead::add_context`]: they count in the columns and are never released.
//! So a read is charged the same whichever segment streams it, and wherever a `--regions` run
//! starts.
use std::collections::{BTreeMap, VecDeque};

use crate::bam::alignment_input::CigarOp;
use crate::float;
use crate::read::PreparedRead;
use crate::read::indel_read_end::{self, IndelReadEnds};
use crate::ref_seq::{RawRefSeq, RefSeqError};
use crate::types::ContigId;

/// Base qualities below this neither count as a mismatch nor as a base compared: a base this
/// poor is charged as near-noise downstream already. The same 20 the report counted with.
pub const MIN_COUNTED_QUALITY: u8 = 20;

/// The per-base error of a correctly placed read at base quality 20 or more: 1 in 1,000, pvc's
/// own default error rate (`parameter_estimation::DEFAULT_ERROR_RATE`). Written out rather than
/// imported, because the read module may not depend on parameter estimation (the module graph
/// would gain a cycle); a test in `parameter_estimation` keeps the two equal.
pub const PLACED_ERROR: f64 = 0.001;

/// The heterozygosity the column test's prior uses: pvc's own species fallback, 1 in 1,000
/// ([`ExpectedHeterozygosity::SPECIES_FALLBACK`](crate::types::ExpectedHeterozygosity::SPECIES_FALLBACK));
/// a homozygous variant is given half of it, as the report's toy did.
pub const COLUMN_HETEROZYGOSITY: f64 = 1e-3;

/// The floor on a read's `ln(1 − m)`: `m` within about 1 in 10¹³ of one. Below it the read's
/// own term is a vanishing part of its mixture and nothing a genotype changes is visible.
pub const MIN_LN_PLACED: f64 = -30.0;

/// More reads held back than this and the oldest is released whatever the stream holds: a
/// pileup of tens of thousands of reads (a centromeric satellite) must not hold the walk, nor
/// the memory that goes with it.
///
/// **Sized by memory, and it costs no answer.** The look-ahead holds about 1.1 KB a 148-base read
/// beside the read itself (the review's measurement, `review_bytes_held_per_read_at_the_cap`:
/// 544 bytes a 100-base read), so 20,000 reads is about 22 MB a sample. Every held read starts
/// within one read length of the oldest, so 20,000 held reads is a pileup about 20,000 deep:
/// when the cap forces a release, each column the released read covers already holds thousands
/// of reads, far past the 64 at which [`confirmation_chance`] is one, and a call there does not
/// turn on the reads still to come. It sits below the walker's own ceiling,
/// `DEFAULT_MAX_ACTIVE_READS` (32,768), so the look-ahead never holds more than the walk itself
/// is prepared to.
pub const MAX_HELD_READS: usize = 20_000;

/// How many emptied buffer pairs are kept beyond the reads held, and how many queue slots a
/// [`reset`](MisplacementLookahead::reset) keeps: enough for ordinary depth without a fresh
/// allocation per read, few enough that a deep pileup's high-water mark is given back.
const SPARE_KEPT: usize = 256;

impl HeldRead {
    /// **The read's differences go with it**, for the walk's shared-difference count
    /// (`crate::locus_generation::pileup::shared_differences`): they were found here already,
    /// and finding them again in the walk would compare every base twice. A read with none keeps
    /// its own empty list, and the emptied buffer is reused.
    fn hand_differences_to_the_read(&mut self) {
        if self.differences.is_empty() {
            self.read.differences.clear();
        } else {
            self.read.differences = std::mem::take(&mut self.differences);
        }
    }
}

/// The model's constants.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct MisplacementModel {
    /// `X`, the divergence of the copy a misplaced read came from.
    pub divergence: f64,
    /// `π`, the prior that a read came from a copy the aligner could not see.
    pub unseen_copy_prior: f64,
}

impl MisplacementModel {
    /// `ln P(misplaced)` for a read of mapping quality `mapq` with `k` unexplained differences
    /// over `counted` compared bases. Never NaN for finite, non-negative `k` and `counted`, and
    /// never above zero.
    #[must_use]
    pub fn ln_misplaced(&self, mapq: u8, k: f64, counted: f64) -> f64 {
        misplaced_of_odds(self.ln_odds(mapq, k, counted))
    }

    /// `ln d`: the chance the read came from **a copy the aligner could not see**, `d_r` of
    /// `read_stray.md` §3.1 — [`ln_misplaced`](Self::ln_misplaced) without the aligner's MAPQ
    /// term in the prior, which the misplacement table carries instead.
    #[must_use]
    pub fn ln_misplaced_unseen(&self, k: f64, counted: f64) -> f64 {
        misplaced_of_odds(self.ln_odds_unseen(k, counted))
    }

    /// `ln(1 − d)` for the same arguments as
    /// [`ln_misplaced_unseen`](Self::ln_misplaced_unseen), floored as
    /// [`ln_placed`](Self::ln_placed) is.
    #[must_use]
    pub fn ln_placed_unseen(&self, k: f64, counted: f64) -> f64 {
        placed_of_odds(self.ln_odds_unseen(k, counted))
    }

    /// `ln(1 − P(misplaced))` — the log of the chance the read belongs here — for the same
    /// arguments as [`ln_misplaced`](Self::ln_misplaced). Never NaN and never above zero; at
    /// least [`MIN_LN_PLACED`], a read the arithmetic calls certainly misplaced, so that the
    /// sums an observation carries stay finite.
    #[must_use]
    pub fn ln_placed(&self, mapq: u8, k: f64, counted: f64) -> f64 {
        placed_of_odds(self.ln_odds(mapq, k, counted))
    }

    fn ln_odds(&self, mapq: u8, k: f64, counted: f64) -> f64 {
        let ln_prior =
            float::ln(float::powf(10.0, -f64::from(mapq) / 10.0) + self.unseen_copy_prior);
        ln_prior + self.ln_likelihood_ratio(k, counted)
    }

    /// The odds of a copy the aligner could not see: the prior `π` alone.
    fn ln_odds_unseen(&self, k: f64, counted: f64) -> f64 {
        float::ln(self.unseen_copy_prior) + self.ln_likelihood_ratio(k, counted)
    }

    /// `ln LR(k)`: how much likelier `k` differences over `counted` bases are from a copy `X`
    /// divergent than from a correctly placed read.
    fn ln_likelihood_ratio(&self, k: f64, counted: f64) -> f64 {
        let e = PLACED_ERROR;
        let x = self.divergence;
        k * float::ln((x + e) / e) + (counted - k).max(0.0) * float::ln((1.0 - x - e) / (1.0 - e))
    }
}

/// `ln(o / (1 + o))` from `ln o`, arranged so neither exponential can overflow.
fn misplaced_of_odds(ln_odds: f64) -> f64 {
    if ln_odds > 0.0 {
        -float::ln_1p(float::exp(-ln_odds))
    } else {
        ln_odds - float::ln_1p(float::exp(ln_odds))
    }
}

/// `ln(1 / (1 + o))` from `ln o`, arranged so neither exponential can overflow, and kept within
/// [`MIN_LN_PLACED`] and 0.
fn placed_of_odds(ln_odds: f64) -> f64 {
    let ln_placed = if ln_odds > 0.0 {
        -ln_odds - float::ln_1p(float::exp(-ln_odds))
    } else {
        -float::ln_1p(float::exp(ln_odds))
    };
    if ln_placed.is_nan() {
        MIN_LN_PLACED
    } else {
        ln_placed.clamp(MIN_LN_PLACED, 0.0)
    }
}

/// **Whether MAPQ enters a read as a measured chance of misplacement, or as today**
/// (`doc/devel/ng/spec/read_stray.md`; `PVC_READ_STRAY`).
///
/// | | the read's error | its misplacement weight `ln(1 − m)` |
/// |---|---|---|
/// | [`Off`](Self::Off) | `max(base error, MAPQ error)`, floored at `min(m, 1/1000)` | `m` from MAPQ and `π`, both discounted by the read's matches |
/// | [`On`](Self::On) | the base error, floored at `min(d, 1/1000)` | `d` alone, from `π`; calling adds MAPQ through the misplacement table |
///
/// **On by default** ([`Self::DEFAULT`]) since calling reads the table (`doc/devel/ng/impl_plan/read_stray.md`,
/// milestone E, part 2). `PVC_READ_STRAY=off` restores principled's treatment for a comparison run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadStray {
    /// Principled's treatment, bit for bit.
    Off,
    /// The misplacement table's.
    On,
}

impl ReadStray {
    /// What a run gets with `PVC_READ_STRAY` unset.
    pub const DEFAULT: ReadStray = ReadStray::On;

    /// The mode `PVC_READ_STRAY` names (`on` or `off`), or [`Self::DEFAULT`]. Read once a
    /// process.
    ///
    /// # Panics
    ///
    /// On any other value, so a typo cannot run the wrong arm silently.
    #[must_use]
    pub fn from_environment() -> Self {
        static MODE: std::sync::OnceLock<ReadStray> = std::sync::OnceLock::new();
        *MODE.get_or_init(|| match std::env::var("PVC_READ_STRAY").as_deref() {
            Err(_) | Ok("") => ReadStray::DEFAULT,
            Ok("on") => ReadStray::On,
            Ok("off") => ReadStray::Off,
            Ok(other) => panic!("PVC_READ_STRAY={other}: expected on or off"),
        })
    }

    /// Whether a read's reference bases at its column's homozygous variants count as
    /// unexplained differences in `d` (`read_stray.md` §4): on under [`On`](Self::On), off under
    /// [`Off`](Self::Off), unless `PVC_MISPLACE_REF_AT_HOM` says `on` or `off`.
    #[must_use]
    pub fn reference_at_homozygous_variants(self) -> bool {
        reference_at_homozygous_variants_setting().unwrap_or(self == ReadStray::On)
    }
}

/// **The model a run uses**: a copy 3 in 100 divergent (`X`), and a prior of 1 in 10,000 that a
/// read came from a copy the aligner could not see (`π`).
///
/// - `X = 0.03`: segmental duplications are copies at least 90 in 100 identical, and the ones
///   that lend reads at a mapping quality of 20 or more are the close ones, 95 to 99 in 100; 3 in
///   100 is the middle. Measured at 1 and 5 in 100 as well
///   (`doc/devel/reports/reviews/dv_gap_dvgap-misplace_2026-12-04.md`).
/// - `π = 1e-4`: the report's toy value, at the low end of what GIAB's own strata allow — the
///   collapsed-duplication and population-CNV regions GRCh38 holds once and genomes hold more
///   than once are 19 Mb, 6 in 1,000 of the genome, so at most about 3 reads in 1,000 come
///   from a copy the reference lacks. Measured at 1e-5, 1e-3 and 3e-3 as well.
pub const DEFAULT_MODEL: MisplacementModel = MisplacementModel {
    divergence: 0.03,
    unseen_copy_prior: 1e-4,
};

/// Each byte's base index — 0 to 3 for `A`, `C`, `G`, `T` in either case — and 4 for anything
/// else, which is never compared. A table because [`compare`](MisplacementLookahead::compare)
/// looks up two bytes for every base of every read.
const BASE_INDEX: [u8; 256] = {
    let mut table = [4u8; 256];
    let mut i = 0;
    while i < 4 {
        table[b"ACGT"[i] as usize] = i as u8;
        table[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    table
};

/// Up to `len` bytes of `bytes` from `from` on: fewer where `bytes` ends first, none past its end.
fn stretch(bytes: &[u8], from: usize, len: usize) -> &[u8] {
    bytes
        .get(from..)
        .map_or(&[], |rest| &rest[..rest.len().min(len)])
}

/// Research switch `PVC_CLIP_MISMATCH=on`: count the mismatches inside a read's soft clips in its
/// misplacement weight (`MisplacementLookahead::compare_clips`). Off by default; read once.
///
/// `PVC_CLIP_MISMATCH=confirmed` is the same with one exception: **a clip that begins where
/// another read carries an insertion or deletion is not charged**
/// ([`MisplacementLookahead::gap_confirms`]). Returns `(compare clips, spare confirmed clips)`.
///
/// # Panics
/// On a value that names no setting: a mistyped switch must not run as the default.
fn clip_mismatch_setting() -> (bool, bool) {
    static ON: std::sync::OnceLock<(bool, bool)> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        let value = std::env::var("PVC_CLIP_MISMATCH").ok();
        clip_mismatch_setting_of(value.as_deref()).unwrap_or_else(|message| panic!("{message}"))
    })
}

/// **The setting of `PVC_CLIP_MISMATCH` in force, as the switch spells it**: `off`, `on` or
/// `confirmed`. How a psp header records it.
pub(crate) fn clip_mismatch_in_force() -> &'static str {
    match clip_mismatch_setting() {
        (false, _) => "off",
        (true, false) => "on",
        (true, true) => "confirmed",
    }
}

/// What a value of `PVC_CLIP_MISMATCH` asks for, `None` for unset: `(compare clips, spare
/// confirmed clips)`.
///
/// # Errors
/// A value that names no setting (review 2026-12-20, finding 11).
fn clip_mismatch_setting_of(value: Option<&str>) -> Result<(bool, bool), String> {
    match value {
        None | Some("" | "off") => Ok((false, false)),
        Some("on" | "1") => Ok((true, false)),
        Some("confirmed") => Ok((true, true)),
        Some(other) => Err(format!(
            "PVC_CLIP_MISMATCH={other} names no setting: off, on or confirmed"
        )),
    }
}

/// How far past its own length a gap in another read still explains a soft clip
/// ([`MisplacementLookahead::gap_confirms`]): the aligner may put the clip a few bases from where
/// it puts the gap.
const CLIP_GAP_SLACK: u32 = 5;

/// No insertion or deletion longer than this is looked for when a clip is explained; it bounds
/// how long a gap is remembered.
const CLIP_GAP_MAX_LEN: u32 = 300;

/// One soft clip's charge: where the clip meets the alignment (the first aligned position for a
/// left clip, the position after the last for a right clip), and its differences and compared
/// bases. All zero for a read's missing clip.
#[derive(Clone, Copy, Default)]
struct ClipCharge {
    boundary: u32,
    differences: f64,
    compared: f64,
}

/// A released read's two buffers, emptied: its differences and its compared positions.
type SpareBuffers = (Vec<(u32, u32)>, Vec<u32>);

/// Every position: the stretch a read is weighed over when the read-end rule left it whole.
const WHOLE_READ: (u32, u32) = (0, u32::MAX);

struct HeldRead {
    read: PreparedRead,
    /// `(1-based position, base index)` of each counted substitution.
    differences: Vec<(u32, u32)>,
    /// The positions of the bases at quality 20 or more the read lines up against the reference.
    covered: Vec<u32>,
    /// Research (`PVC_CLIP_MISMATCH=on`): the read's soft-clipped bases at quality 20 or more that
    /// differ from the reference where the clip, continued without gaps, puts them, and how many
    /// such bases were compared. Both zero when the switch is off.
    clips: [ClipCharge; 2],
    /// Research (`PVC_CLIP_MISMATCH=confirmed`): `(position, length)` of each insertion and
    /// deletion in the read's CIGAR — the reference position the gap sits at. Empty otherwise.
    gaps: Vec<(u32, u32)>,
}

/// **The read stream held back by one read length**, so that every column a read covers is
/// complete when its misplacement is decided — see the module documentation.
///
/// Reads go in in stream order ([`hold`](Self::hold)) and come out in the same order
/// ([`release`](Self::release)), each with its [`ln_placed`](PreparedRead::ln_placed) set.
/// Nothing else about a read changes, **unless the read-end rule is on, which it is by default**
/// ([`with_read_ends`](Self::with_read_ends)): then a read comes out through
/// [`release_to_read_ends`](Self::release_to_read_ends) and
/// [`pop_read_end`](Self::pop_read_end), its alignment may have been rewritten at either end,
/// and the reads come out in the order of their starts as rewritten. Reads that only fill
/// columns go in through [`add_context`](Self::add_context) and never come out.
pub struct MisplacementLookahead {
    model: MisplacementModel,
    /// Whether MAPQ stays in the read ([`ReadStray::Off`]) or leaves it for the table.
    read_stray: ReadStray,
    /// [`ReadStray::reference_at_homozygous_variants`], read once at construction.
    reference_at_homozygous_variants: bool,
    held: VecDeque<HeldRead>,
    /// Reads at quality 20 or more covering each position from `depth_origin` (1-based) on.
    depth: VecDeque<u32>,
    depth_origin: u32,
    /// `(position, base index)` → reads showing that substitution.
    differences: BTreeMap<(u32, u32), u32>,
    reference: Vec<u8>,
    /// Whether soft-clipped bases are compared too (research, `PVC_CLIP_MISMATCH=on`).
    clip_mismatch: bool,
    /// Whether a clip another read's gap explains goes uncharged (`PVC_CLIP_MISMATCH=confirmed`).
    clip_gap_confirmed: bool,
    /// `(position, length)` → reads in the columns carrying that insertion or deletion
    /// (`PVC_CLIP_MISMATCH=confirmed`); empty otherwise.
    gaps: BTreeMap<(u32, u32), u32>,
    /// The reference under a soft clip (`PVC_CLIP_MISMATCH=on`), reused.
    clip_reference: Vec<u8>,
    /// Emptied buffers of released reads, reused so a read costs no allocation; never more than
    /// [`SPARE_KEPT`] beyond the reads held.
    spare: Vec<SpareBuffers>,
    /// **A read handed in that starts past the oldest held read's end**, compared against the
    /// reference but not yet in the columns. It goes in once every held read ending before it
    /// has been released, so the columns never span the stretch between them. Before
    /// 2026-12-05 such a read was tallied at once, and the column vector was resized across
    /// the whole stretch since the last read — for a read after an assembly gap or a long
    /// read-free stretch, tens of millions of entries, kept until the chromosome ended.
    /// Holding it back changes no charge: it covers none of the columns of the reads released
    /// before it goes in.
    incoming: Option<HeldRead>,
    /// **The read-end rule** ([`crate::read::indel_read_end`]), present unless
    /// `PVC_INDEL_READ_END` is `one-base` or `off`: it is shown every read's indels and substitutions as the
    /// read goes in, and judges each read as it comes out.
    read_ends: Option<Box<IndelReadEnds>>,
}

impl MisplacementLookahead {
    /// A look-ahead with `model`, in [`ReadStray::DEFAULT`]'s mode; the walk sets the run's
    /// with [`with_read_stray`](Self::with_read_stray).
    #[must_use]
    pub fn new(model: MisplacementModel) -> Self {
        let read_stray = ReadStray::DEFAULT;
        Self {
            model,
            read_stray,
            reference_at_homozygous_variants: read_stray.reference_at_homozygous_variants(),
            held: VecDeque::new(),
            depth: VecDeque::new(),
            depth_origin: 0,
            differences: BTreeMap::new(),
            reference: Vec::new(),
            clip_reference: Vec::new(),
            clip_mismatch: clip_mismatch_setting().0,
            clip_gap_confirmed: clip_mismatch_setting().1,
            gaps: BTreeMap::new(),
            spare: Vec::new(),
            incoming: None,
            read_ends: None,
        }
    }

    /// The same look-ahead with soft-clipped bases compared, or not (research).
    #[must_use]
    pub fn with_clip_mismatch(mut self, on: bool) -> Self {
        self.clip_mismatch = on;
        self
    }

    /// The same look-ahead with clips that another read's gap explains left uncharged, or not
    /// (research; needs [`with_clip_mismatch`](Self::with_clip_mismatch)).
    #[must_use]
    pub fn with_clip_gap_confirmed(mut self, on: bool) -> Self {
        self.clip_gap_confirmed = on;
        self
    }

    /// The same look-ahead with the read-end rule on or off
    /// ([`crate::read::indel_read_end`]).
    #[must_use]
    pub fn with_read_ends(mut self, on: bool) -> Self {
        self.read_ends = on.then(|| Box::new(IndelReadEnds::new()));
        self
    }

    /// The same look-ahead, its read-end rule giving a rewritten end back the base qualities
    /// the shift check lowered, or not
    /// ([`IndelReadEnds::restoring_lowered_qualities`]). Nothing without the rule.
    #[must_use]
    pub fn with_restored_qualities(mut self, on: bool) -> Self {
        self.read_ends = self
            .read_ends
            .map(|ends| Box::new(ends.restoring_lowered_qualities(on)));
        self
    }

    /// Whether released reads go through the read-end rule: then
    /// [`release_to_read_ends`](Self::release_to_read_ends) and
    /// [`pop_read_end`](Self::pop_read_end) replace [`release`](Self::release).
    #[must_use]
    pub fn rereads_ends(&self) -> bool {
        self.read_ends.is_some()
    }

    /// Release the oldest held read into the read-end rule, which judges it and queues it.
    /// Nothing when the rule is off.
    ///
    /// **The rule judges the read before the read is weighed**, and only the part of the read
    /// the rule left as the aligner wrote it is counted. A read moved to a deletion no longer
    /// has the substitutions the deletion explains; weighed first, it kept them as unexplained
    /// differences: with six of them, a weight of 0.9973 and an error floored at 1 in 1,000,
    /// where the same molecule aligned with the gap by the mapper gets 0.99996 and 1 in 28,000
    /// (review 2026-12-23, finding 2). The bases of an end the rule soft-clipped are not counted
    /// either, as those of a clip the aligner made are not.
    pub fn release_to_read_ends<R: RawRefSeq + ?Sized>(&mut self, reference: &R) {
        let Some(mut ends) = self.read_ends.take() else {
            return;
        };
        let Some(mut held) = self.held.pop_front() else {
            self.read_ends = Some(ends);
            return;
        };
        let (original_start, original_end) = (held.read.alignment_start, held.read.alignment_end);
        held.hand_differences_to_the_read();
        // The rule needs the columns' depths before they go.
        ends.note_depth(
            original_start,
            (original_start..=original_end.saturating_add(indel_read_end::INTERIOR_MARGIN))
                .map(|at| self.reads_at(at)),
        );
        let as_aligned = ends.judge(&mut held.read, reference);
        self.weigh(&mut held, as_aligned);
        let read = self.pass_on(held, original_end);
        ends.queue(read, original_start);
        self.read_ends = Some(ends);
    }

    /// Tell the read-end rule which stretch the walk fed by this stream writes records for
    /// ([`IndelReadEnds::walk_within`]), 1-based and inclusive. Nothing when the rule is off.
    pub fn walk_read_ends_within(&mut self, first: u64, last: u64) {
        if let Some(ends) = self.read_ends.as_mut() {
            let bound = |position: u64| u32::try_from(position).unwrap_or(u32::MAX);
            ends.walk_within(bound(first), bound(last));
        }
    }

    /// The next read the read-end rule has judged, in start order; `None` when none is ready
    /// (with `ended`, when none is left) or the rule is off.
    pub fn pop_read_end(&mut self, ended: bool) -> Option<PreparedRead> {
        self.read_ends.as_mut()?.pop(ended)
    }

    /// The same look-ahead in `read_stray`'s mode.
    #[must_use]
    pub fn with_read_stray(mut self, read_stray: ReadStray) -> Self {
        self.read_stray = read_stray;
        self.reference_at_homozygous_variants = read_stray.reference_at_homozygous_variants();
        self
    }

    /// Forget every column and held read: a new region's stream starts afresh. Gives back what a
    /// deep pileup grew beyond [`SPARE_KEPT`] reads.
    pub fn reset(&mut self) {
        self.held.clear();
        self.held.shrink_to(SPARE_KEPT);
        self.incoming = None;
        self.depth.clear();
        self.depth.shrink_to(SPARE_KEPT * 4);
        self.differences.clear();
        self.gaps.clear();
        self.depth_origin = 0;
        self.spare.truncate(SPARE_KEPT);
        self.spare.shrink_to(SPARE_KEPT);
        if let Some(ends) = self.read_ends.as_mut() {
            ends.reset();
        }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.held.is_empty() && self.incoming.is_none()
    }

    /// Whether the oldest held read can go: the newest read starts past its last base (so no
    /// read still to come covers any of its columns), or the stream has ended.
    #[must_use]
    pub fn oldest_is_ready(&self, stream_ended: bool) -> bool {
        let Some(oldest) = self.held.front() else {
            return false;
        };
        // An incoming read waits only behind a held read that ends before it.
        self.incoming.is_some()
            || stream_ended
            || self.held.len() > MAX_HELD_READS
            || self
                .held
                .back()
                .is_some_and(|newest| newest.read.alignment_start > oldest.read.alignment_end)
    }

    /// Take a read into the window: find its differences against the reference and add it to
    /// the columns. It comes out again through [`release`](Self::release).
    ///
    /// # Errors
    ///
    /// When the reference cannot serve the read's span.
    pub fn hold<R: RawRefSeq + ?Sized>(
        &mut self,
        read: PreparedRead,
        reference: &R,
    ) -> Result<(), RefSeqError> {
        debug_assert!(
            self.incoming.is_none(),
            "a read is held only while the oldest is not ready, and an incoming read makes it so"
        );
        let (differences, covered) = self.compare(&read, reference)?;
        let clips = if self.clip_mismatch {
            self.compare_clips(&read, reference)
        } else {
            [ClipCharge::default(); 2]
        };
        let gaps = if self.clip_gap_confirmed {
            gaps_of(&read)
        } else {
            Vec::new()
        };
        if let Some(ends) = self.read_ends.as_mut() {
            ends.observe(&read, &differences);
        }
        let held = HeldRead {
            read,
            differences,
            covered,
            clips,
            gaps,
        };
        let waits = self
            .held
            .front()
            .is_some_and(|oldest| held.read.alignment_start > oldest.read.alignment_end);
        if waits {
            self.incoming = Some(held);
        } else {
            self.admit(held);
        }
        Ok(())
    }

    /// Add a read to the columns **without holding it**: a read the stream will not emit — one
    /// ending before the segment begins — whose bases the reads it overlaps must still be judged
    /// against. Given in stream order with the held reads.
    ///
    /// # Errors
    ///
    /// When the reference cannot serve the read's span.
    pub fn add_context<R: RawRefSeq + ?Sized>(
        &mut self,
        read: &PreparedRead,
        reference: &R,
    ) -> Result<(), RefSeqError> {
        let (mut differences, mut covered) = self.compare(read, reference)?;
        if let Some(ends) = self.read_ends.as_mut() {
            ends.observe(read, &differences);
        }
        self.add_columns(read.alignment_start, &differences, &covered);
        if self.clip_gap_confirmed {
            for gap in gaps_of(read) {
                *self.gaps.entry(gap).or_default() += 1;
            }
        }
        differences.clear();
        covered.clear();
        self.spare.push((differences, covered));
        Ok(())
    }

    /// Put a read into the columns and the queue.
    fn admit(&mut self, held: HeldRead) {
        self.add_columns(held.read.alignment_start, &held.differences, &held.covered);
        for &gap in &held.gaps {
            *self.gaps.entry(gap).or_default() += 1;
        }
        self.held.push_back(held);
    }

    /// Research (`PVC_CLIP_MISMATCH=confirmed`). **Whether another read explains a soft clip that
    /// meets the alignment at `boundary`**: some read other than this one (whose own gaps are
    /// `own`) carries an insertion or deletion within its own length plus [`CLIP_GAP_SLACK`]
    /// bases of the boundary. An aligner clips a read that reaches a real insertion or deletion
    /// near its end, where a read that reaches it in its middle gets the gap written; the first
    /// read belongs here as much as the second. A clip no read's gap accounts for — the far side
    /// of an insertion longer than a read, or another copy of the sequence — stays charged.
    fn gap_confirms(&self, boundary: u32, own: &[(u32, u32)]) -> bool {
        let reach = CLIP_GAP_MAX_LEN + CLIP_GAP_SLACK;
        self.gaps
            .range((boundary.saturating_sub(reach), 0)..=(boundary.saturating_add(reach), u32::MAX))
            .any(|(&(position, len), &reads)| {
                let mine = u32::from(own.contains(&(position, len)));
                position.abs_diff(boundary) <= len.min(CLIP_GAP_MAX_LEN) + CLIP_GAP_SLACK
                    && reads > mine
            })
    }

    /// Find a read's differences and compared bases against the reference.
    fn compare<R: RawRefSeq + ?Sized>(
        &mut self,
        read: &PreparedRead,
        reference: &R,
    ) -> Result<SpareBuffers, RefSeqError> {
        let start = read.alignment_start;
        let end = read.alignment_end.max(start);
        reference.fetch_raw_into(
            ContigId(read.chrom_id),
            u64::from(start),
            u64::from(end - start + 1),
            &mut self.reference,
        )?;
        let (mut differences, mut covered) = self.spare.pop().unwrap_or_default();
        covered.reserve(read.seq.len());
        let mut ref_pos = start;
        let mut read_pos = 0usize;
        for op in &read.cigar {
            match *op {
                CigarOp::Match(len) | CigarOp::SeqMatch(len) | CigarOp::SeqMismatch(len) => {
                    // The aligned stretch as three slices, read in step; a base missing from
                    // any of them (past the read's or the window's end) is not compared.
                    let offset = (ref_pos - start) as usize;
                    let len_bases = len as usize;
                    let bases = stretch(&read.seq, read_pos, len_bases);
                    let qualities = stretch(&read.bq_baq, read_pos, len_bases);
                    let ref_bases = stretch(&self.reference, offset, len_bases);
                    for (at, ((&base, &quality), &ref_base)) in
                        bases.iter().zip(qualities).zip(ref_bases).enumerate()
                    {
                        let read_index = BASE_INDEX[usize::from(base)];
                        let ref_index = BASE_INDEX[usize::from(ref_base)];
                        if quality >= MIN_COUNTED_QUALITY && read_index < 4 && ref_index < 4 {
                            let position = ref_pos + at as u32;
                            covered.push(position);
                            if read_index != ref_index {
                                differences.push((position, u32::from(read_index)));
                            }
                        }
                    }
                    ref_pos += len;
                    read_pos += len_bases;
                }
                // An indel inside a tandem repeat is a common sequencing error (stutter) of a
                // correctly placed read, so it says little about where the read came from;
                // substitutions carry the other copy's signal. Measured both ways on the genome.
                CigarOp::Insertion(len) | CigarOp::SoftClip(len) => read_pos += len as usize,
                CigarOp::Deletion(len) | CigarOp::Skip(len) => ref_pos += len,
                CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            }
        }
        Ok((differences, covered))
    }

    /// Research (`PVC_CLIP_MISMATCH=on`). **The read's soft-clipped bases compared with the
    /// reference where the clip, continued without gaps from the alignment's end, puts them**:
    /// `(differences, bases compared)`, both over bases at quality 20 or more. Bases past the
    /// read's adaptor boundary are left out, and a clip that runs off the contig is not compared.
    /// Nothing is searched or realigned. A clip the aligner made because the read's end did not
    /// match here shows as many differences; a clip made at one real substitution near the
    /// read's end shows one or two.
    fn compare_clips<R: RawRefSeq + ?Sized>(
        &mut self,
        read: &PreparedRead,
        reference: &R,
    ) -> [ClipCharge; 2] {
        let soft = |op: Option<&CigarOp>| match op {
            Some(CigarOp::SoftClip(n)) => *n,
            _ => 0,
        };
        let not_hard = |op: &&CigarOp| !matches!(op, CigarOp::HardClip(_));
        let ops = read.cigar.iter().filter(not_hard).count();
        let mut charges = [ClipCharge::default(); 2];
        if ops < 2 {
            return charges;
        }
        let left = soft(read.cigar.iter().find(not_hard));
        let right = soft(read.cigar.iter().rev().find(not_hard));
        let past_adaptor = |ref_pos: u32| match read.adaptor_boundary {
            Some(boundary) if !read.is_reverse_strand => ref_pos >= boundary,
            Some(boundary) => ref_pos <= boundary,
            None => false,
        };
        let mut clip = std::mem::take(&mut self.clip_reference);
        // (first read index, first reference position, length) of each clip.
        let left_clip = (left > 0 && read.alignment_start > left)
            .then(|| (0usize, read.alignment_start - left, left));
        let right_clip = (right > 0 && read.seq.len() >= right as usize).then(|| {
            (
                read.seq.len() - right as usize,
                read.alignment_end + 1,
                right,
            )
        });
        let boundaries = [read.alignment_start, read.alignment_end + 1];
        for (side, found) in [left_clip, right_clip].into_iter().enumerate() {
            let Some((first_index, first_pos, len)) = found else {
                continue;
            };
            let mut differences = 0.0;
            let mut compared = 0.0;
            if reference
                .fetch_raw_into(
                    ContigId(read.chrom_id),
                    u64::from(first_pos),
                    u64::from(len),
                    &mut clip,
                )
                .is_err()
            {
                continue;
            }
            let bases = stretch(&read.seq, first_index, len as usize);
            let qualities = stretch(&read.bq_baq, first_index, len as usize);
            for (at, ((&base, &quality), &ref_base)) in
                bases.iter().zip(qualities).zip(&clip).enumerate()
            {
                let read_index = BASE_INDEX[usize::from(base)];
                let ref_index = BASE_INDEX[usize::from(ref_base)];
                if quality >= MIN_COUNTED_QUALITY
                    && read_index < 4
                    && ref_index < 4
                    && !past_adaptor(first_pos + at as u32)
                {
                    compared += 1.0;
                    if read_index != ref_index {
                        differences += 1.0;
                    }
                }
            }
            charges[side] = ClipCharge {
                boundary: boundaries[side],
                differences,
                compared,
            };
        }
        self.clip_reference = clip;
        charges
    }

    /// Add a read's compared bases and differences to the columns.
    ///
    /// With nothing held, the columns before `start` are no read's concern any more — reads
    /// arrive in start order — so they are dropped first, and the column vector never spans a
    /// stretch between reads.
    fn add_columns(&mut self, start: u32, differences: &[(u32, u32)], covered: &[u32]) {
        if self.held.is_empty() {
            self.forget_before(start);
        }
        if self.depth.is_empty() {
            self.depth_origin = start;
        }
        // The positions ascend, so the last one says how far the columns must reach.
        if let Some(&last) = covered.last()
            && last >= self.depth_origin
        {
            let reach = (last - self.depth_origin) as usize + 1;
            if reach > self.depth.len() {
                self.depth.resize(reach, 0);
            }
        }
        for &position in covered {
            if position < self.depth_origin {
                // A read starting before what the window keeps — only after a release forced by
                // the hold limit. Its columns are already gone; it adds nothing to them.
                continue;
            }
            self.depth[(position - self.depth_origin) as usize] += 1;
        }
        for &difference in differences {
            *self.differences.entry(difference).or_default() += 1;
        }
    }

    /// Release the oldest held read, its chance of belonging here set. With the read-end rule
    /// on, [`release_to_read_ends`](Self::release_to_read_ends) is the way out instead.
    pub fn release(&mut self) -> Option<PreparedRead> {
        let mut held = self.held.pop_front()?;
        let end = held.read.alignment_end;
        held.hand_differences_to_the_read();
        self.weigh(&mut held, WHOLE_READ);
        Some(self.pass_on(held, end))
    }

    /// Set a popped read's chance of belonging here and floor its error, from its differences
    /// and compared bases at the positions `as_aligned` (1-based, inclusive): the whole read
    /// ([`WHOLE_READ`]), or what the read-end rule left as the aligner wrote it.
    fn weigh(&self, held: &mut HeldRead, as_aligned: (u32, u32)) {
        let (from, to) = as_aligned;
        let whole = as_aligned == WHOLE_READ;
        // Both lists ascend by position, so the stretch is a slice of each.
        let within = |positions: &[u32]| {
            let first = positions.partition_point(|&at| at < from);
            let end = positions.partition_point(|&at| at <= to);
            first..end.max(first)
        };
        let covered = &held.covered[within(&held.covered)];
        let differences = {
            let all = &held.read.differences;
            let first = all.partition_point(|&(at, _)| at < from);
            let end = all.partition_point(|&(at, _)| at <= to);
            &all[first..end.max(first)]
        };
        let table = confirmation_table();
        let unexplained: f64 = differences
            .iter()
            .filter(|&&difference| !self.explained(difference))
            .map(|&(position, _)| confirmation_at(table, self.reads_at(position)))
            .sum();
        let counted: f64 = covered
            .iter()
            .map(|&position| confirmation_at(table, self.reads_at(position)))
            .sum();
        let unexplained = if self.reference_at_homozygous_variants {
            unexplained + self.reference_at_homozygous_variants(differences, covered, table)
        } else {
            unexplained
        };
        // Research (`PVC_CLIP_MISMATCH=on`): the mismatches the aligner hid in a soft clip count
        // as the aligned ones do. Both terms are zero with the switch off.
        // Under `confirmed`, a clip another read's insertion or deletion explains adds nothing.
        // A clip at an end the read-end rule changed is that rule's to read, and adds nothing.
        let (clip_differences, clip_compared) = held
            .clips
            .iter()
            .zip([whole || from == WHOLE_READ.0, whole || to == WHOLE_READ.1])
            .filter(|&(clip, as_the_aligner_wrote)| as_the_aligner_wrote && clip.compared > 0.0)
            .map(|(clip, _)| clip)
            .filter(|clip| {
                !(self.clip_gap_confirmed && self.gap_confirms(clip.boundary, &held.gaps))
            })
            .fold((0.0, 0.0), |(d, n), clip| {
                (d + clip.differences, n + clip.compared)
            });
        let unexplained = unexplained + clip_differences;
        let counted = counted + clip_compared;
        // **The read's chance of having come from elsewhere travels beside it**, and the
        // likelihood weighs the read by it (`read_likelihoods.md` §2.1). **Its error keeps that
        // chance as a floor, up to one in a thousand** ([`error_floor_from_misplacement`]).
        let read = &mut held.read;
        match self.read_stray {
            ReadStray::Off => {
                read.ln_placed = self.model.ln_placed(read.mapq, unexplained, counted);
                read.mq_log_err = error_floor_from_misplacement(
                    read.mq_log_err,
                    self.model.ln_misplaced(read.mapq, unexplained, counted),
                );
            }
            // **MAPQ leaves the read** (`read_stray.md` §3.1, §3.4): its weight carries only a
            // copy the aligner could not see, `d`, and its error is the base error floored at
            // `min(d, 1/1000)`. Calling adds the aligner's copies through the misplacement table.
            ReadStray::On => {
                read.ln_placed = self.model.ln_placed_unseen(unexplained, counted);
                read.mq_log_err = error_floor_from_misplacement(
                    f64::NEG_INFINITY,
                    self.model.ln_misplaced_unseen(unexplained, counted),
                );
            }
        }
    }

    /// Hand a weighed read on: give its buffers back for reuse, forget the columns no read
    /// still held covers, and let the incoming read in. `end` is the read's last base as the
    /// aligner wrote it.
    fn pass_on(&mut self, held: HeldRead, end: u32) -> PreparedRead {
        let HeldRead {
            read,
            mut differences,
            mut covered,
            ..
        } = held;
        self.spare.truncate(self.held.len() + SPARE_KEPT);
        if self.spare.len() < self.held.len() + SPARE_KEPT {
            differences.clear();
            covered.clear();
            self.spare.push((differences, covered));
        }
        // Columns before the next read's first base are never asked about again: reads come out
        // in the order they went in, which is the stream's start order.
        if let Some(next) = self.held.front() {
            let keep_from = next.read.alignment_start;
            self.forget_before(keep_from);
        } else {
            self.forget_before(end.saturating_add(1));
        }
        // The incoming read goes in once no held read ends before it.
        let admits = self.incoming.as_ref().is_some_and(|incoming| {
            self.held
                .front()
                .is_none_or(|oldest| incoming.read.alignment_start <= oldest.read.alignment_end)
        });
        if admits && let Some(incoming) = self.incoming.take() {
            self.admit(incoming);
        }
        read
    }

    /// **The read's reference bases where the other reads of its column show a homozygous
    /// variant**, each weighted by the chance its column could have confirmed one — the same
    /// column test read the other way (`het_balance_2026-12-11.md` §7). The column is judged
    /// without the read itself, so a read is not explained by its own base: two reads from
    /// another copy among twenty at a homozygous variant each see one of nineteen showing the
    /// reference, which [`column_calls_homozygous_variant`] calls homozygous.
    ///
    /// Only the positions where some read differs from the reference are visited: the
    /// differences are a sparse map, so this is a range over it, not a pass over every base.
    fn reference_at_homozygous_variants(
        &self,
        differences: &[(u32, u32)],
        covered: &[u32],
        table: &[f64],
    ) -> f64 {
        let (Some(&first), Some(&last)) = (covered.first(), covered.last()) else {
            return 0.0;
        };
        let mut sum = 0.0;
        for (&(position, base), &shown) in self.differences.range((first, 0)..=(last, u32::MAX)) {
            // The read shows a base other than the reference here, or does not cover it.
            if differences.iter().any(|&(at, _)| at == position)
                || covered.binary_search(&position).is_err()
            {
                continue;
            }
            let depth = self.reads_at(position);
            let others = f64::from(depth.saturating_sub(1));
            if column_calls_homozygous_variant(f64::from(shown), others) {
                sum += confirmation_at(table, depth);
            }
            let _ = base;
        }
        sum
    }

    fn forget_before(&mut self, position: u32) {
        let passed = (position.saturating_sub(self.depth_origin) as usize).min(self.depth.len());
        self.depth.drain(..passed);
        self.depth_origin += passed as u32;
        if self.depth.is_empty() {
            self.depth_origin = position;
        }
        // Popped one by one rather than split off: a split allocates a new tree at every read.
        while self
            .differences
            .first_key_value()
            .is_some_and(|(&(at, _), _)| at < position)
        {
            self.differences.pop_first();
        }
        // A gap can explain a clip up to its length plus the slack past it.
        while self.gaps.first_key_value().is_some_and(|(&(at, _), _)| {
            at.saturating_add(CLIP_GAP_MAX_LEN + CLIP_GAP_SLACK) < position
        }) {
            self.gaps.pop_first();
        }
    }

    /// Reads at quality 20 or more covering `position`.
    fn reads_at(&self, position: u32) -> u32 {
        position
            .checked_sub(self.depth_origin)
            .and_then(|at| self.depth.get(at as usize).copied())
            .unwrap_or(0)
    }

    /// [`reads_at`](Self::reads_at) as a count for the column test.
    fn depth_at(&self, position: u32) -> f64 {
        f64::from(self.reads_at(position))
    }

    /// Whether the column calls this substitution: the read's own copy counts among the reads
    /// showing it.
    fn explained(&self, difference: (u32, u32)) -> bool {
        let shown = self.differences.get(&difference).copied().unwrap_or(0);
        column_calls_variant(f64::from(shown), self.depth_at(difference.0))
    }
}

/// `(position, length)` of each insertion and deletion in a read's CIGAR: the reference position
/// the next aligned base would take (an insertion) or the first deleted position (a deletion).
fn gaps_of(read: &PreparedRead) -> Vec<(u32, u32)> {
    let mut gaps = Vec::new();
    let mut ref_pos = read.alignment_start;
    for op in &read.cigar {
        match *op {
            CigarOp::Match(len)
            | CigarOp::SeqMatch(len)
            | CigarOp::SeqMismatch(len)
            | CigarOp::Skip(len) => {
                ref_pos += len;
            }
            CigarOp::Insertion(len) => gaps.push((ref_pos, len)),
            CigarOp::Deletion(len) => {
                gaps.push((ref_pos, len));
                ref_pos += len;
            }
            CigarOp::SoftClip(_) | CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
        }
    }
    gaps
}

/// The largest chance of having come from elsewhere that a read's error is floored at: one in a
/// thousand, as a natural log.
pub const LN_ERROR_FLOOR_CAP: f64 = -6.907_755_278_982_137;

/// **A read's mapping error, floored at its chance of having come from elsewhere, up to one in a
/// thousand.** Every argument is a natural log; `NaN` in the chance is charged as the cap.
///
/// The read's weight carries that chance into the likelihood, but an observation pools its reads'
/// errors as a geometric mean before the weight is applied (`read_likelihoods.md` §2.3), and one
/// read whose base and mapping quality claim an error of one in ten million (a recalibrated base
/// above Q60 at MAPQ 70) then pulls its observation's mean down for every read beside it. Below
/// the cap the floor is the error the misplacement term charged before the weight existed, and at
/// 10x on HG002 removing it added about 300 false heterozygous SNPs from two alternative reads in
/// ten (implementation report `read_weight_2026-12-11.md`, §4). Above the cap the weight alone
/// carries the chance: charging a likely-misplaced read as a misread as well would bring back the
/// pull toward the heterozygote that the weight removes.
#[must_use]
pub fn error_floor_from_misplacement(mq_log_err: f64, ln_misplaced: f64) -> f64 {
    let floor = if ln_misplaced.is_nan() {
        LN_ERROR_FLOOR_CAP
    } else {
        ln_misplaced.min(LN_ERROR_FLOOR_CAP)
    };
    mq_log_err.max(floor)
}

/// Does a one-column genotyper call this difference — `shown` of `depth` reads — non-reference?
/// Hom-ref, het and hom-alt with priors `1 − 1.5θ`, `θ` and `θ/2`, a wrong read at
/// [`PLACED_ERROR`] spread over three bases: the report's toy column test. Diploid, with θ =
/// [`COLUMN_HETEROZYGOSITY`] — see the module documentation's assumptions.
#[must_use]
pub fn column_calls_variant(shown: f64, depth: f64) -> bool {
    let depth = depth.max(shown);
    let other = depth - shown;
    let e = PLACED_ERROR;
    let theta = COLUMN_HETEROZYGOSITY;
    let hom_ref =
        float::ln(1.0 - 1.5 * theta) + shown * float::ln(e / 3.0) + other * float::ln(1.0 - e);
    let het = float::ln(theta) + depth * float::ln(0.5);
    let hom_alt = float::ln(theta / 2.0) + shown * float::ln(1.0 - e) + other * float::ln(e / 3.0);
    het.max(hom_alt) > hom_ref
}

/// Does a one-column genotyper, on the same terms as [`column_calls_variant`], call `shown` of
/// `depth` reads homozygous for the variant they show — the homozygote beating both the
/// heterozygote and the reference?
#[must_use]
pub fn column_calls_homozygous_variant(shown: f64, depth: f64) -> bool {
    let depth = depth.max(shown);
    if depth <= 0.0 {
        return false;
    }
    let other = depth - shown;
    let e = PLACED_ERROR;
    let theta = COLUMN_HETEROZYGOSITY;
    let hom_ref =
        float::ln(1.0 - 1.5 * theta) + shown * float::ln(e / 3.0) + other * float::ln(1.0 - e);
    let het = float::ln(theta) + depth * float::ln(0.5);
    let hom_alt = float::ln(theta / 2.0) + shown * float::ln(1.0 - e) + other * float::ln(e / 3.0);
    hom_alt > het && hom_alt > hom_ref
}

/// **What `PVC_MISPLACE_REF_AT_HOM` says**: `Some(true)` for `on` or `1`, `Some(false)` for
/// `off` or `0`, `None` when unset or anything else, which leaves the mode's default
/// ([`ReadStray::reference_at_homozygous_variants`]). Measured on HG002 at 30x
/// (`read_stray_phase1_2026-12-13.md` §4): 210 of 1,483 homozygous-alternative sites called
/// heterozygous turn `1/1`, at a cost of 11 true heterozygotes.
fn reference_at_homozygous_variants_setting() -> Option<bool> {
    static SETTING: std::sync::OnceLock<Option<bool>> = std::sync::OnceLock::new();
    *SETTING.get_or_init(
        || match std::env::var("PVC_MISPLACE_REF_AT_HOM").as_deref() {
            Ok("on" | "1") => Some(true),
            Ok("off" | "0") => Some(false),
            _ => None,
        },
    )
}

/// The chance [`column_calls_variant`] calls a heterozygous variant in a column of `depth`
/// reads: the binomial tail at the smallest count it calls. One from 64 reads on, where the tail
/// is one to within a part in a million.
#[must_use]
pub fn confirmation_chance(depth: f64) -> f64 {
    let table = confirmation_table();
    let at = depth.round();
    if at >= table.len() as f64 {
        1.0
    } else {
        table[at.max(0.0) as usize]
    }
}

/// [`confirmation_chance`] of a whole number of reads, from a table fetched once by the caller:
/// a release asks it for every base a read compared, so the table lookup is the whole cost.
fn confirmation_at(table: &[f64], reads: u32) -> f64 {
    table.get(reads as usize).copied().unwrap_or(1.0)
}

/// [`confirmation_chance`] at 0 to 63 reads; one from 64 on.
fn confirmation_table() -> &'static [f64] {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        (0..64u32)
            .map(|d| {
                let depth = f64::from(d);
                let Some(least) = (0..=d).find(|&n| column_calls_variant(f64::from(n), depth))
                else {
                    return 0.0;
                };
                // P(Binomial(d, 1/2) >= least), summed in log space.
                let mut ln_choose = 0.0f64; // ln C(d, 0)
                let mut tail = 0.0;
                for n in 0..=d {
                    if n > 0 {
                        ln_choose += float::ln(f64::from(d - n + 1)) - float::ln(f64::from(n));
                    }
                    if n >= least {
                        tail += float::exp(ln_choose - depth * std::f64::consts::LN_2);
                    }
                }
                tail
            })
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read::prepared_read::phred_to_ln_perr;
    use crate::read::{MateRole, PLACEHOLDER_READ_GROUP};
    use crate::ref_seq::InMemoryRefSeq;
    use std::sync::Arc;

    fn reference() -> InMemoryRefSeq {
        let bases: Vec<u8> = (0..2_000usize)
            .map(|i| b"ACGT"[(i * 7 + i / 3) % 4])
            .collect();
        InMemoryRefSeq::from_contigs(vec![bases])
    }

    /// A read of `len` bases at `start`, matching the reference except a substitution at each
    /// of `changes` (1-based), base quality 30, mapping quality `mapq`.
    fn read_of(
        reference: &InMemoryRefSeq,
        name: &str,
        start: u32,
        len: u32,
        changes: &[u32],
        mapq: u8,
    ) -> PreparedRead {
        let mut seq = Vec::new();
        reference
            .fetch_raw_into(ContigId(0), u64::from(start), u64::from(len), &mut seq)
            .expect("in range");
        for &at in changes {
            let i = (at - start) as usize;
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
        }
        PreparedRead {
            ln_placed: 0.0,
            quality_errors: crate::read::quality_errors::RecalibrationTable::shared_identity(),
            differences: Vec::new(),
            shift_lowered: Vec::new(),
            chrom_id: 0,
            alignment_start: start,
            alignment_end: start + len - 1,
            cigar: vec![CigarOp::Match(len)],
            seq,
            bq_baq: vec![30; len as usize],
            mq_log_err: phred_to_ln_perr(mapq),
            mapq,
            is_reverse_strand: false,
            qname: Arc::from(name),
            mate_role: MateRole::Solo,
            mate: crate::read::read_class::MateGeometry::Unpaired,
            class: crate::read::read_class::ReadClassCode::TOP_UNPAIRED,
            adaptor_boundary: None,
            read_group: PLACEHOLDER_READ_GROUP,
        }
    }

    /// A 100-base read.
    fn read(
        reference: &InMemoryRefSeq,
        name: &str,
        start: u32,
        changes: &[u32],
        mapq: u8,
    ) -> PreparedRead {
        read_of(reference, name, start, 100, changes, mapq)
    }

    /// Drive a look-ahead the way the stream does: `context` reads first in, then `reads`,
    /// releasing whatever is ready after each hold. The released reads' names and charges, in
    /// release order.
    fn charges_with_context(
        context: Vec<PreparedRead>,
        reads: Vec<PreparedRead>,
        reference: &InMemoryRefSeq,
    ) -> Vec<(String, f64)> {
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        for r in &context {
            lookahead.add_context(r, reference).expect("in range");
        }
        let mut out = Vec::new();
        for r in reads {
            lookahead.hold(r, reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                let r = lookahead.release().expect("ready");
                out.push((r.qname.to_string(), r.ln_placed));
            }
        }
        while lookahead.oldest_is_ready(true) {
            let r = lookahead.release().expect("held");
            out.push((r.qname.to_string(), r.ln_placed));
        }
        out
    }

    /// Drive a look-ahead in `mode` over `reads`, as the stream does, and return the released
    /// reads.
    fn released_in(
        mode: ReadStray,
        reads: Vec<PreparedRead>,
        reference: &InMemoryRefSeq,
    ) -> Vec<PreparedRead> {
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL).with_read_stray(mode);
        let mut out = Vec::new();
        for r in reads {
            lookahead.hold(r, reference).expect("in range");
            while lookahead.oldest_is_ready(false) {
                out.push(lookahead.release().expect("ready"));
            }
        }
        while lookahead.oldest_is_ready(true) {
            out.push(lookahead.release().expect("held"));
        }
        out
    }

    /// A 100-base read at `start` whose last `clip` bases are soft-clipped; `scramble` replaces
    /// the clipped bases by ones that all differ from the reference.
    fn clipped_read(
        reference: &InMemoryRefSeq,
        start: u32,
        clip: u32,
        scramble: bool,
    ) -> PreparedRead {
        let mut r = read(reference, "clipped", start, &[], 60);
        let aligned = 100 - clip;
        r.alignment_end = start + aligned - 1;
        r.cigar = vec![CigarOp::Match(aligned), CigarOp::SoftClip(clip)];
        if scramble {
            for base in &mut r.seq[aligned as usize..] {
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
        }
        r
    }

    fn placed_with_clips(read: PreparedRead, on: bool, reference: &InMemoryRefSeq) -> f64 {
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL)
            .with_read_stray(ReadStray::Off)
            .with_clip_mismatch(on);
        lookahead.hold(read, reference).expect("in range");
        lookahead.release().expect("held").ln_placed
    }

    #[test]
    fn mismatches_hidden_in_a_soft_clip_count_only_under_the_switch() {
        let reference = reference();
        let off = placed_with_clips(clipped_read(&reference, 100, 20, true), false, &reference);
        let on = placed_with_clips(clipped_read(&reference, 100, 20, true), true, &reference);
        // Off: the 80 aligned bases match, so the read is as good as placed.
        assert!(off > -1e-3, "off {off}");
        // On: 20 differences in 100 compared bases, so it is almost surely misplaced.
        assert!(on < -5.0, "on {on}");
        // A clip that matches the reference costs nothing: it adds compared bases only.
        let clean = placed_with_clips(clipped_read(&reference, 100, 20, false), true, &reference);
        assert!(clean > -1e-3, "clean {clean}");
        // Bases past the adaptor boundary are not compared.
        let mut adaptor = clipped_read(&reference, 100, 20, true);
        adaptor.adaptor_boundary = Some(180);
        let past = placed_with_clips(adaptor, true, &reference);
        assert!(past > -1e-3, "past {past}");
    }

    /// **A clip that begins where another read carries an insertion is not charged under
    /// `confirmed`**, and is charged when no read carries one.
    #[test]
    fn a_clip_another_read_s_gap_explains_is_not_charged() {
        let reference = reference();
        let run = |with_gap: bool| {
            let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL)
                .with_read_stray(ReadStray::Off)
                .with_clip_mismatch(true)
                .with_clip_gap_confirmed(true);
            // A read starting 40 bases earlier; with the gap, an insertion of 10 bases written
            // where the clipped read's clip begins (position 180).
            let mut other = read(&reference, "other", 60, &[], 60);
            if with_gap {
                other.cigar = vec![CigarOp::Match(120), CigarOp::Insertion(10)];
                other.alignment_end = 179;
                other.seq.extend_from_slice(b"ACGTACGTAC");
                other.bq_baq.extend_from_slice(&[30; 10]);
            }
            lookahead.hold(other, &reference).expect("in range");
            lookahead
                .hold(clipped_read(&reference, 100, 20, true), &reference)
                .expect("in range");
            let _ = lookahead.release().expect("held");
            lookahead.release().expect("held").ln_placed
        };
        assert!(run(false) < -5.0, "no gap {}", run(false));
        assert!(run(true) > -1e-3, "gap {}", run(true));
    }

    fn named<'a>(reads: &'a [PreparedRead], name: &str) -> &'a PreparedRead {
        reads.iter().find(|r| &*r.qname == name).expect("released")
    }

    /// `d`'s odds are the prior `π` times the same likelihood ratio as `m`'s: the aligner's term
    /// is the only difference (`read_stray.md` §3.1).
    #[test]
    fn the_unseen_copy_odds_are_the_ratio_times_pi_alone() {
        let d = float::exp(DEFAULT_MODEL.ln_misplaced_unseen(3.0, 148.0));
        let lr = float::powi(0.031 / 0.001, 3) * float::powi(0.969 / 0.999, 145);
        let odds = 1e-4 * lr;
        assert!((d - odds / (1.0 + odds)).abs() < 1e-12, "{d}");
        let placed = DEFAULT_MODEL.ln_placed_unseen(3.0, 148.0);
        assert!((float::exp(placed) - 1.0 / (1.0 + odds)).abs() < 1e-12);
    }

    /// **Under `On` a read's MAPQ enters neither its weight nor its error**; under `Off` it
    /// enters both, as in principled (`read_stray.md` §3.1, §9 test 2). Two clean reads, MAPQ 20
    /// and 60, base quality 30.
    #[test]
    fn under_on_mapq_leaves_the_read_s_weight_and_error() {
        use crate::locus_generation::pileup::minted_ln_read_error;
        let reference = reference();
        let reads = || {
            vec![
                read(&reference, "low", 101, &[], 20),
                read(&reference, "high", 101, &[], 60),
            ]
        };
        let on = released_in(ReadStray::On, reads(), &reference);
        let (low, high) = (named(&on, "low"), named(&on, "high"));
        assert_eq!(low.ln_placed.to_bits(), high.ln_placed.to_bits());
        assert_eq!(low.mq_log_err.to_bits(), high.mq_log_err.to_bits());
        let base_error = float::ln(1e-3);
        let minted = minted_ln_read_error(&low.quality_errors, 30, low.mq_log_err);
        assert!(
            (minted - base_error).abs() < 1e-12,
            "{minted} against {base_error}"
        );

        let off = released_in(ReadStray::Off, reads(), &reference);
        let low = named(&off, "low");
        let minted = minted_ln_read_error(&low.quality_errors, 30, low.mq_log_err);
        assert!(
            (minted - float::ln(1e-2)).abs() < 1e-12,
            "MAPQ 20's error: {minted}"
        );
        assert!(named(&off, "low").ln_placed < named(&off, "high").ln_placed);
    }

    /// **Under `Off` a released read carries exactly principled's numbers**: the weight and the
    /// floored error from MAPQ and `π` together (`read_stray.md` §9 test 1).
    #[test]
    fn under_off_a_read_carries_principled_s_weight_and_error_to_the_bit() {
        let reference = reference();
        let changes = [130u32, 160];
        let off = released_in(
            ReadStray::Off,
            vec![read(&reference, "r", 101, &changes, 35)],
            &reference,
        );
        let r = named(&off, "r");
        // Alone in its columns: one read each, so every base counts by the chance one read
        // confirms a variant, and its own differences are explained by its column.
        let table = confirmation_table();
        let counted = 100.0 * confirmation_at(table, 1);
        let expected_placed = DEFAULT_MODEL.ln_placed(35, 0.0, counted);
        let expected_error = error_floor_from_misplacement(
            phred_to_ln_perr(35),
            DEFAULT_MODEL.ln_misplaced(35, 0.0, counted),
        );
        assert_eq!(r.ln_placed.to_bits(), expected_placed.to_bits());
        assert_eq!(r.mq_log_err.to_bits(), expected_error.to_bits());
    }

    /// **Under `On` a reference base at its column's homozygous variant counts against the read**
    /// (`read_stray.md` §4); under `Off` it does not, unless `PVC_MISPLACE_REF_AT_HOM` says so.
    /// Twelve reads show a variant at 150; a thirteenth shows the reference there.
    #[test]
    fn under_on_a_reference_base_at_a_homozygous_variant_counts() {
        let reference = reference();
        let reads = || {
            let mut reads: Vec<PreparedRead> = (0..12)
                .map(|i| read(&reference, &format!("v{i}"), 101, &[150], 60))
                .collect();
            reads.push(read(&reference, "ref", 101, &[], 60));
            reads
        };
        let on = released_in(ReadStray::On, reads(), &reference);
        let off = released_in(ReadStray::Off, reads(), &reference);
        // A variant read covers the same columns and its difference is explained, so it is the
        // reference read's charge without the reference base at 150.
        let (reference_read, variant_read) = (named(&on, "ref"), named(&on, "v0"));
        assert!(
            reference_read.ln_placed < variant_read.ln_placed,
            "the reference read's d is raised: {} against {}",
            reference_read.ln_placed,
            variant_read.ln_placed
        );
        if reference_at_homozygous_variants_setting().is_none() {
            assert_eq!(
                named(&off, "ref").ln_placed.to_bits(),
                named(&off, "v0").ln_placed.to_bits()
            );
        }
    }

    fn charges(reads: Vec<PreparedRead>, reference: &InMemoryRefSeq) -> Vec<(String, f64)> {
        charges_with_context(Vec::new(), reads, reference)
    }

    /// `ln(1 − m)` of a read of `len` clean bases at MAPQ 60 with every column deep: `m` is the
    /// unseen-copy prior `π` and the aligner's 1 in a million, lowered by the agreeing bases
    /// (4.8 in a million at 100 bases).
    fn clean_charge(len: u32) -> f64 {
        DEFAULT_MODEL.ln_placed(60, 0.0, f64::from(len))
    }

    fn of(charges: &[(String, f64)], name: &str) -> f64 {
        charges.iter().find(|(n, _)| n == name).expect("released").1
    }

    #[test]
    fn the_odds_are_the_binomial_ratio_times_the_prior() {
        // MAPQ 60, three unexplained differences over 148 compared bases.
        let m = float::exp(DEFAULT_MODEL.ln_misplaced(60, 3.0, 148.0));
        let lr = float::powi(0.031 / 0.001, 3) * float::powi(0.969 / 0.999, 145);
        let odds = (1e-6 + 1e-4) * lr;
        assert!((m - odds / (1.0 + odds)).abs() < 1e-12, "{m}");
    }

    #[test]
    fn the_bases_that_agree_lower_the_odds_and_differences_raise_them() {
        assert!(DEFAULT_MODEL.ln_misplaced(60, 0.0, 148.0) < float::ln(1e-4));
        assert!(
            DEFAULT_MODEL.ln_misplaced(60, 4.0, 148.0) > DEFAULT_MODEL.ln_misplaced(60, 3.0, 148.0)
        );
    }

    /// **A read with many unexplained differences is charged at least as much as one with
    /// fewer** (review 2026-12-05, Major). 450 unexplained substitutions over 15,000 compared
    /// bases — a 3%-divergent copy seen by a long read — overflowed `exp` and gave NaN, which
    /// `f64::max` then dropped, so the read most certainly misplaced was charged nothing.
    #[test]
    fn a_long_misplaced_read_is_charged_not_forgiven() {
        let few = DEFAULT_MODEL.ln_misplaced(60, 20.0, 15_000.0);
        let many = DEFAULT_MODEL.ln_misplaced(60, 450.0, 15_000.0);
        assert!(
            many >= few,
            "20 differences: {few}; 450 differences: {many}"
        );
        assert!(!many.is_nan() && many <= 0.0 && many > -1e-12, "{many}");
        // And the far side: a read whose odds underflow is charged a finite, tiny error.
        let clean = DEFAULT_MODEL.ln_misplaced(60, 0.0, 1_000_000.0);
        assert!(clean.is_finite() || clean == f64::NEG_INFINITY, "{clean}");
        assert!(!clean.is_nan());
    }

    /// **`ln(1 − m)` and `ln m` are the two halves of one probability**, and `ln(1 − m)` stays
    /// finite and at most zero at both extremes.
    #[test]
    fn the_placed_and_misplaced_chances_add_to_one() {
        for (k, counted) in [(0.0, 148.0), (3.0, 148.0), (6.0, 148.0), (20.0, 15_000.0)] {
            let placed = float::exp(DEFAULT_MODEL.ln_placed(60, k, counted));
            let misplaced = float::exp(DEFAULT_MODEL.ln_misplaced(60, k, counted));
            assert!(
                (placed + misplaced - 1.0).abs() < 1e-12,
                "{k}: {placed} + {misplaced}"
            );
        }
        let certain = DEFAULT_MODEL.ln_placed(60, 450.0, 15_000.0);
        assert_eq!(certain, MIN_LN_PLACED);
        let clean = DEFAULT_MODEL.ln_placed(60, 0.0, 1_000_000.0);
        assert!(clean <= 0.0 && clean > -1e-6, "{clean}");
    }

    #[test]
    fn a_column_of_one_alt_read_in_thirty_is_not_a_call_and_ten_is() {
        assert!(!column_calls_variant(1.0, 30.0));
        assert!(column_calls_variant(10.0, 30.0));
        assert!(column_calls_variant(2.0, 2.0));
    }

    /// **A column calls a homozygous variant with one or two reads of twenty showing the
    /// reference, and a heterozygote with ten**; the read itself is left out by the caller.
    /// **A read's error is floored at its chance of having come from elsewhere, up to one in a
    /// thousand**: one in a million raises an error of one in ten million to one in a million, one
    /// in ten raises it only to one in a thousand, and an error already above the floor stays.
    #[test]
    fn the_error_floor_is_the_misplacement_chance_up_to_one_in_a_thousand() {
        let ln = crate::float::ln;
        assert_eq!(error_floor_from_misplacement(ln(1e-7), ln(1e-6)), ln(1e-6));
        assert_eq!(
            error_floor_from_misplacement(ln(1e-7), ln(0.1)),
            LN_ERROR_FLOOR_CAP
        );
        assert_eq!(error_floor_from_misplacement(ln(0.01), ln(0.1)), ln(0.01));
        assert_eq!(
            error_floor_from_misplacement(ln(1e-7), f64::NAN),
            LN_ERROR_FLOOR_CAP
        );
        assert!((LN_ERROR_FLOOR_CAP - ln(1e-3)).abs() < 1e-12);
    }

    #[test]
    fn a_column_of_nineteen_variant_reads_in_twenty_is_homozygous() {
        assert!(column_calls_homozygous_variant(19.0, 19.0));
        assert!(column_calls_homozygous_variant(18.0, 19.0));
        assert!(!column_calls_homozygous_variant(10.0, 20.0));
        assert!(!column_calls_homozygous_variant(0.0, 20.0));
        assert!(!column_calls_homozygous_variant(0.0, 0.0));
    }

    /// **A read showing the reference where nineteen others show a variant is counted**, once,
    /// weighted by its column's confirmation chance; a read showing the variant is not.
    #[test]
    fn the_reference_at_a_homozygous_variant_counts_against_the_read_showing_it() {
        let reference = reference();
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        for i in 0..19 {
            lookahead
                .hold(read(&reference, &format!("v{i}"), 1, &[50], 60), &reference)
                .expect("in range");
        }
        let stray = read(&reference, "stray", 1, &[], 60);
        let variant = read(&reference, "variant", 1, &[50], 60);
        let (stray_differences, stray_covered) =
            lookahead.compare(&stray, &reference).expect("in range");
        let (variant_differences, variant_covered) =
            lookahead.compare(&variant, &reference).expect("in range");
        lookahead.hold(stray, &reference).expect("in range");
        let table = confirmation_table();
        let counted =
            lookahead.reference_at_homozygous_variants(&stray_differences, &stray_covered, table);
        assert!(
            (counted - confirmation_at(table, 20)).abs() < 1e-12,
            "{counted}"
        );
        let not_counted = lookahead.reference_at_homozygous_variants(
            &variant_differences,
            &variant_covered,
            table,
        );
        assert_eq!(not_counted, 0.0);
    }

    #[test]
    fn a_column_of_three_confirms_a_heterozygote_one_time_in_two() {
        assert!((confirmation_chance(3.0) - 0.5).abs() < 1e-12);
        assert!((confirmation_chance(1.0) - 0.5).abs() < 1e-12);
        assert!((confirmation_chance(2.0) - 0.25).abs() < 1e-12);
        assert!(confirmation_chance(30.0) > 0.999);
        assert_eq!(confirmation_chance(0.0), 0.0);
        assert_eq!(confirmation_chance(500.0), 1.0);
    }

    /// The release's whole-number lookup gives [`confirmation_chance`]'s values, bit for bit,
    /// below the table's end, at it, and past it.
    #[test]
    fn the_whole_number_lookup_is_the_confirmation_chance() {
        let table = confirmation_table();
        for reads in 0..200u32 {
            assert_eq!(
                confirmation_at(table, reads).to_bits(),
                confirmation_chance(f64::from(reads)).to_bits(),
                "{reads} reads"
            );
        }
    }

    /// **Reads come out in the order they went in**, each once.
    #[test]
    fn reads_come_out_in_the_order_they_went_in() {
        let reference = reference();
        let names: Vec<String> = (0..40).map(|i| format!("r{i}")).collect();
        let reads = names
            .iter()
            .enumerate()
            .map(|(i, name)| read(&reference, name, 1 + 17 * i as u32, &[], 60))
            .collect();
        let out: Vec<String> = charges(reads, &reference)
            .into_iter()
            .map(|(name, _)| name)
            .collect();
        assert_eq!(out, names);
    }

    /// **A read is held until a read starts past its last base**, and not a read longer.
    #[test]
    fn a_read_is_held_until_a_read_starts_past_its_end() {
        let reference = reference();
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        lookahead
            .hold(read(&reference, "a", 1, &[], 60), &reference)
            .expect("in range");
        assert!(!lookahead.oldest_is_ready(false), "nothing after it yet");
        lookahead
            .hold(read(&reference, "b", 100, &[], 60), &reference)
            .expect("in range");
        assert!(
            !lookahead.oldest_is_ready(false),
            "b starts on a's last base, so it covers a column of a's"
        );
        lookahead
            .hold(read(&reference, "c", 101, &[], 60), &reference)
            .expect("in range");
        assert!(lookahead.oldest_is_ready(false), "c starts past a's end");
        assert_eq!(&*lookahead.release().expect("a").qname, "a");
        assert!(!lookahead.oldest_is_ready(false), "c covers b's last base");
        assert!(
            lookahead.oldest_is_ready(true),
            "the stream's end releases b"
        );
    }

    /// **A release forgets only the columns no held read needs**: after `a` goes, `b`'s
    /// column at 120 still holds the two reads that showed the variant there, `a` among them.
    #[test]
    fn a_release_keeps_the_columns_the_next_read_needs() {
        let reference = reference();
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        for (name, start) in [("a", 30), ("b", 50), ("c", 60)] {
            lookahead
                .hold(read(&reference, name, start, &[120], 60), &reference)
                .expect("in range");
        }
        lookahead
            .hold(read(&reference, "d", 130, &[], 60), &reference)
            .expect("in range");
        assert_eq!(&*lookahead.release().expect("a").qname, "a");
        assert_eq!(
            lookahead.depth_origin, 50,
            "columns from b's first base on stay"
        );
        assert_eq!(lookahead.depth_at(120), 3.0, "a, b and c cover 120");
        assert_eq!(lookahead.depth_at(49), 0.0, "a's columns before b are gone");
        let shown = lookahead
            .differences
            .iter()
            .find(|((at, _), _)| *at == 120)
            .map(|(_, n)| *n);
        assert_eq!(shown, Some(3), "the variant a showed still counts for b");
    }

    /// **At the hold cap the oldest goes**, charged from what the columns hold then.
    #[test]
    fn past_the_hold_cap_the_oldest_is_released() {
        let reference = reference();
        // Principled's charge, MAPQ included, is what `clean_charge` computes.
        let mut lookahead =
            MisplacementLookahead::new(DEFAULT_MODEL).with_read_stray(ReadStray::Off);
        for i in 0..MAX_HELD_READS {
            lookahead
                .hold(read(&reference, &format!("r{i}"), 1, &[], 60), &reference)
                .expect("in range");
        }
        assert!(!lookahead.oldest_is_ready(false), "at the cap, not past it");
        lookahead
            .hold(read(&reference, "past", 1, &[], 60), &reference)
            .expect("in range");
        assert!(lookahead.oldest_is_ready(false), "one past the cap");
        let released = lookahead.release().expect("the oldest");
        assert_eq!(&*released.qname, "r0");
        assert_eq!(
            released.ln_placed,
            clean_charge(100),
            "a clean read is charged as a clean read, its columns 20,001 deep"
        );
        assert!(!lookahead.oldest_is_ready(false), "back at the cap");
    }

    /// **A difference 4 of 30 reads show is explained; one only its own read shows is not.**
    /// The read's own copy counts among those showing it. Three of 30 is not a call: the
    /// heterozygote's `0.5^30` loses to three errors at 1 in 3,000 each by about 3.7 in natural log.
    /// (The review suggested 3 of 30; the column test says 4.)
    #[test]
    fn a_difference_four_reads_in_thirty_show_is_explained_and_one_is_not() {
        let reference = reference();
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        for i in 0..30 {
            let changes: &[u32] = match i {
                0..4 => &[50],
                4 => &[70],
                _ => &[],
            };
            lookahead
                .hold(
                    read(&reference, &format!("r{i}"), 1, changes, 60),
                    &reference,
                )
                .expect("in range");
        }
        let at = |position| {
            *lookahead
                .differences
                .keys()
                .find(|(p, _)| *p == position)
                .expect("tallied")
        };
        assert!(lookahead.explained(at(50)), "4 of 30 is a call");
        assert!(!lookahead.explained(at(70)), "1 of 30 is not");
        // And the charges say so: r4 carries the unexplained one, r0 the explained one.
        lookahead
            .hold(read(&reference, "next", 200, &[], 60), &reference)
            .expect("in range");
        let mut charged = Vec::new();
        while lookahead.oldest_is_ready(false) {
            let r = lookahead.release().expect("ready");
            charged.push((r.qname.to_string(), r.ln_placed));
        }
        // Within a part in ten thousand: at 30 reads a column confirms a heterozygote with a
        // chance just short of one, so r0's compared bases count a hair under 100.
        assert!(
            (of(&charged, "r0") - clean_charge(100)).abs() < 1e-4,
            "{charged:?}"
        );
        assert!(of(&charged, "r4") < clean_charge(100), "{charged:?}");
    }

    /// **A straddling read is charged the same whichever segment streams it**, once the reads
    /// to its left are given as context (review 2026-12-05, Major). Four reads at 1..=100, two
    /// carrying a variant at 60; `s` at 51..=150 carries it too, `s2` beside it does not. In
    /// one stream the column at 60 is 3 of 6 and calls the variant; without the reads ending at
    /// 100 it is 1 of 2 and does not, and `s` was charged 1.22 in 1,000 instead of 1 in 1,000.
    #[test]
    fn a_straddling_read_is_charged_the_same_whichever_segment_streams_it() {
        let reference = reference();
        let before = |name: &str, change: &[u32]| read(&reference, name, 1, change, 30);
        let s = || read(&reference, "s", 51, &[60], 30);
        let s2 = || read(&reference, "s2", 51, &[], 30);
        let after = || read(&reference, "after", 151, &[], 30);
        let whole = charges(
            vec![
                before("a", &[60]),
                before("b", &[60]),
                before("c", &[]),
                before("d", &[]),
                s(),
                s2(),
                after(),
            ],
            &reference,
        );
        let cut = charges_with_context(
            vec![
                before("a", &[60]),
                before("b", &[60]),
                before("c", &[]),
                before("d", &[]),
            ],
            vec![s(), s2(), after()],
            &reference,
        );
        for name in ["s", "s2", "after"] {
            assert_eq!(
                of(&whole, name).to_bits(),
                of(&cut, name).to_bits(),
                "{name}'s ln error: {} in one stream, {} when its segment starts at 101",
                of(&whole, name),
                of(&cut, name),
            );
        }
        // Without the context the column is short, which is what the stream must not do.
        let bare = charges(vec![s(), s2(), after()], &reference);
        assert!(of(&bare, "s") < of(&whole, "s"));
    }

    /// **The columns never span the stretch between two reads** (the extra memory measured on
    /// human chromosome 1, 2026-12-05). A read two million bases after the last one used to be
    /// tallied before the last one was released, and the column vector was resized across the
    /// whole stretch: two million entries, never given back. Now it waits, and the vector holds
    /// one read's columns at a time.
    #[test]
    fn a_read_after_a_long_stretch_without_reads_does_not_stretch_the_columns() {
        let bases: Vec<u8> = (0..2_200_000usize)
            .map(|i| b"ACGT"[(i * 7 + i / 3) % 4])
            .collect();
        let reference = InMemoryRefSeq::from_contigs(vec![bases]);
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        let mut released = Vec::new();
        for (name, start) in [
            ("a", 1),
            ("b", 50),
            ("far", 2_000_001),
            ("farther", 2_000_060),
        ] {
            lookahead
                .hold(read(&reference, name, start, &[], 60), &reference)
                .expect("in range");
            assert!(
                lookahead.depth.len() < 1_000,
                "after holding {name} the columns span {} positions",
                lookahead.depth.len()
            );
            while lookahead.oldest_is_ready(false) {
                released.push(lookahead.release().expect("ready").qname.to_string());
                assert!(lookahead.depth.len() < 1_000, "{}", lookahead.depth.len());
            }
        }
        while lookahead.oldest_is_ready(true) {
            released.push(lookahead.release().expect("held").qname.to_string());
        }
        assert_eq!(released, ["a", "b", "far", "farther"]);
        assert!(
            lookahead.depth.capacity() < 1_000,
            "{}",
            lookahead.depth.capacity()
        );
    }

    /// **A deep pileup's buffers are given back** (review 2026-12-05, Minor): after 20,001
    /// reads are released and the look-ahead reset, the spare buffers and the queue's slots are
    /// back to [`SPARE_KEPT`].
    #[test]
    fn a_reset_gives_back_what_a_deep_pileup_grew() {
        let reference = reference();
        let mut lookahead = MisplacementLookahead::new(DEFAULT_MODEL);
        for i in 0..=MAX_HELD_READS {
            lookahead
                .hold(
                    read(&reference, &format!("r{i}"), 1, &[10, 50, 95], 60),
                    &reference,
                )
                .expect("in range");
        }
        while lookahead.oldest_is_ready(true) {
            lookahead.release();
            assert!(lookahead.spare.len() <= lookahead.held.len() + SPARE_KEPT);
        }
        lookahead.reset();
        assert!(
            lookahead.spare.len() <= SPARE_KEPT,
            "{}",
            lookahead.spare.len()
        );
        assert!(
            lookahead.held.capacity() < 2 * SPARE_KEPT,
            "{}",
            lookahead.held.capacity()
        );
    }

    /// **`PVC_CLIP_MISMATCH`'s values**: off by default, the two research settings, and a mistyped
    /// value refused (review 2026-12-20, finding 11).
    #[test]
    fn the_clip_switch_refuses_a_value_it_does_not_name() {
        assert_eq!(clip_mismatch_setting_of(None), Ok((false, false)));
        assert_eq!(clip_mismatch_setting_of(Some("off")), Ok((false, false)));
        assert_eq!(clip_mismatch_setting_of(Some("on")), Ok((true, false)));
        assert_eq!(clip_mismatch_setting_of(Some("1")), Ok((true, false)));
        assert_eq!(
            clip_mismatch_setting_of(Some("confirmed")),
            Ok((true, true))
        );
        for typo in ["On", "confirm", "yes"] {
            assert!(clip_mismatch_setting_of(Some(typo)).is_err(), "{typo}");
        }
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
    mod review_2026_12_25 {
        use super::*;

        /// **The one-column test's homozygote, by hand.** One read showing the variant: the
        /// heterozygote has prior θ and likelihood ½, the homozygote prior θ/2 and likelihood
        /// 0.999, so the heterozygote is the more probable by 1 part in 1,000 and the column
        /// is not called homozygous. Eleven of twelve: θ·½¹² = 2.44e-7 against
        /// θ/2·0.999¹¹·(0.001/3) = 1.65e-7, still the heterozygote. Twelve of twelve: the
        /// homozygote.
        #[test]
        fn the_column_s_homozygote_has_half_the_heterozygote_s_prior() {
            assert!(!column_calls_homozygous_variant(1.0, 1.0));
            assert!(!column_calls_homozygous_variant(11.0, 12.0));
            assert!(column_calls_homozygous_variant(12.0, 12.0));
            assert!(column_calls_homozygous_variant(2.0, 2.0));
        }

        /// **The confirmation chance of a depth that is not whole is the nearest whole
        /// depth's.**
        #[test]
        fn the_confirmation_chance_is_read_at_the_nearest_whole_depth() {
            assert_eq!(confirmation_chance(8.6), confirmation_chance(9.0));
            assert_eq!(confirmation_chance(8.4), confirmation_chance(8.0));
            assert!(confirmation_chance(9.0) != confirmation_chance(8.0));
            assert_eq!(confirmation_chance(64.0), 1.0);
        }
    }
}
