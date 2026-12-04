//! **The chance a read was placed here from another copy of its sequence** — a read-level
//! misplacement probability folded into the error the generic path's mint charges each read.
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
//! - `k` is the number of the read's mismatches (base quality 20 or more) and indels that **no
//!   variant of this sample explains** — the rule [`ExplainedRule`] decides that;
//! - `LR(k)` is how much likelier those `k` differences are if the read came from a copy `X`
//!   divergent than if it was placed right with a per-base error `e`:
//!   `((X + e)/e)^k · ((1 − X − e)/(1 − e))^(L − k)` over the read's `L` counted bases
//!   ([`Form::Binomial`]), or `(X/e)^k` without the length term ([`Form::PerMismatch`], the
//!   report's toy).
//!
//! The read's misplacement probability `m = odds / (1 + odds)` then replaces the mapping-quality
//! error in the mint's `max(base error, mapping error)`, so it reaches every observation the read
//! makes on the generic path through the one number the psp already carries per read (`q_sum`):
//! **no format change**. At `m` near one half the read's error is capped at one half by the
//! likelihood ([`MAX_CHARGED_ERROR`](crate::calling::likelihood)), where it no longer favours the
//! allele it shows over one other copy by more than the three-way spread.
//!
//! # Which mismatches are explained, and why that needs to look ahead
//!
//! A mismatch is explained when the sample's own reads say it carries a variant there. That is a
//! question about the *column*, and the walk sees a column whole only once every read covering
//! it has arrived. So the read stream is held back by one read length: a read is released when
//! the stream has moved past its last base ([`MisplacementLookahead`]), and the columns it covers
//! are complete by then. **Only this sample's reads are seen** — psps are built per sample, so a
//! variant another sample carries does not explain a mismatch here.
//!
//! On by default ([`DEFAULT_MODEL`]); `PVC_MISPLACE=off` switches it off (see
//! [`model_from_env`]).
use std::collections::{BTreeMap, VecDeque};

use crate::bam::alignment_input::CigarOp;
use crate::float;
use crate::read::PreparedRead;
use crate::ref_seq::{RawRefSeq, RefSeqError};
use crate::types::ContigId;

/// Base qualities below this neither count as a mismatch nor as a base compared: a base this
/// poor is charged as near-noise downstream already. The same 20 the report counted with.
pub const MIN_COUNTED_QUALITY: u8 = 20;

/// The per-base error of a correctly placed read at base quality 20 or more: 1 in 1,000, pvc's
/// own default error rate (`parameter_estimation::DEFAULT_ERROR_RATE`). Written out rather than
/// imported, because the read module may not depend on parameter estimation (the module graph
/// would gain a cycle); keep the two equal.
pub const PLACED_ERROR: f64 = 0.001;

/// The heterozygosity the column test's prior uses: pvc's own species fallback, 1 in 1,000
/// ([`Diversity::SPECIES_FALLBACK`](crate::types::Diversity::SPECIES_FALLBACK)); a homozygous
/// variant is given half of it, as the report's toy did.
pub const COLUMN_HETEROZYGOSITY: f64 = 1e-3;

/// More reads held back than this and the oldest is released whatever the stream holds: a
/// pileup of tens of thousands of reads (a centromeric satellite) must not hold the walk.
const MAX_HELD_READS: usize = 20_000;

/// How `LR(k)` is formed — see the module documentation.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum Form {
    /// `(X/e)^k`: the report's toy, which charges nothing for the bases that agree.
    PerMismatch,
    /// `((X+e)/e)^k · ((1−X−e)/(1−e))^(L−k)`: the binomial likelihood ratio over the read.
    Binomial,
}

/// Which of a read's differences count in `k`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub enum ExplainedRule {
    /// A difference shown by at least `max(2, 0.02 × depth)` of the column's reads (pvc's own
    /// locus-building rule): "a second read supports it".
    SecondRead,
    /// A difference a one-column genotyper calls non-reference over the column's reads.
    ColumnCall,
    /// The same genotyper, each read weighted by `1 − m₀`, `m₀` being its misplacement with every
    /// difference counted: one round of a first pass, so that reads from another copy do not
    /// explain each other's differences.
    WeightedColumnCall,
    /// [`ColumnCall`](Self::ColumnCall), with each difference — and each compared base — counted
    /// by **the chance its column could have confirmed a heterozygous variant at all**: at a
    /// column of 3 reads a real heterozygote is called one time in two, so a difference there
    /// that the column does not call counts one half, and at 30 reads it counts whole. A read
    /// is not charged for what its sample's depth could not have explained.
    ConfirmableColumnCall,
    /// [`ConfirmableColumnCall`](Self::ConfirmableColumnCall), and the column's share of reads
    /// showing the difference must also favour a heterozygote (one half) over **one extra copy
    /// placed here** (one third) — above `ln(4/3)/ln 2`, 0.415. Paralogous differences carried by
    /// misplaced reads sit at a third or less; with the two given equal priors (a heterozygous
    /// site is 1 in 1,000 bases, a column carrying a 3% divergent extra copy about
    /// 5 in 100 × 3 in 100 = 1.5 in 1,000) this is where the two cross.
    BalancedColumnCall,
    /// Every difference counts.
    Nothing,
}

/// The model's constants.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct MisplacementModel {
    pub form: Form,
    /// `X`, the divergence of the copy a misplaced read came from.
    pub divergence: f64,
    /// `π`, the prior that a read came from a copy the aligner could not see.
    pub unseen_copy_prior: f64,
    pub rule: ExplainedRule,
    /// Whether a read's insertions and deletions count as differences. An indel inside a
    /// tandem repeat is a common sequencing error (stutter) of a correctly placed read, so it says
    /// little about where the read came from; substitutions carry the other copy's signal.
    pub count_indels: bool,
}

impl MisplacementModel {
    /// `ln P(misplaced)` for a read of mapping quality `mapq` with `k` unexplained differences
    /// over `counted` compared bases.
    #[must_use]
    pub fn ln_misplaced(&self, mapq: u8, k: f64, counted: f64) -> f64 {
        let odds = self.odds(mapq, k, counted);
        float::ln(odds / (1.0 + odds))
    }

    fn odds(&self, mapq: u8, k: f64, counted: f64) -> f64 {
        let e = PLACED_ERROR;
        let x = self.divergence;
        let prior = float::powf(10.0, -f64::from(mapq) / 10.0) + self.unseen_copy_prior;
        let ln_lr = match self.form {
            Form::PerMismatch => k * float::ln(x / e),
            Form::Binomial => {
                k * float::ln((x + e) / e)
                    + (counted - k).max(0.0) * float::ln((1.0 - x - e) / (1.0 - e))
            }
        };
        prior * float::exp(ln_lr)
    }
}

/// The model in force: [`DEFAULT_MODEL`] unless `PVC_MISPLACE` says otherwise — `off` for none,
/// or `<form>:<X>:<π>:<rule>[:subs]` with form `toy` or `bin` and rule `second`, `column`,
/// `weighted`, `confirmable`, `balanced` or `none` — e.g. `bin:0.03:1e-4:confirmable:subs`, which
/// is the default. **An experiment's switch, not an interface**: it exists to measure the model
/// against the same build without it, and goes when the model is adopted or dropped.
///
/// # Panics
///
/// On a value it cannot parse: a typo must not silently run something else.
#[must_use]
pub fn model_from_env() -> Option<MisplacementModel> {
    static MODEL: std::sync::OnceLock<Option<MisplacementModel>> = std::sync::OnceLock::new();
    *MODEL.get_or_init(|| {
        let Ok(value) = std::env::var("PVC_MISPLACE") else {
            return Some(DEFAULT_MODEL);
        };
        if value == "off" {
            return None;
        }
        if value.is_empty() {
            return Some(DEFAULT_MODEL);
        }
        Some(parse_model(&value).unwrap_or_else(|| {
            panic!(
                "PVC_MISPLACE={value}: expected off or \
                 <toy|bin>:<X>:<pi>:<second|column|weighted|confirmable|balanced|none>[:subs]"
            )
        }))
    })
}

/// **The model a run uses by default**: the binomial likelihood ratio, a copy 3 in 100 divergent
/// (`X`), a prior of 1 in 10,000 that a read came from a copy the aligner could not see (`π`),
/// substitutions only, each counted by the chance its column could have confirmed it.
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
    form: Form::Binomial,
    divergence: 0.03,
    unseen_copy_prior: 1e-4,
    rule: ExplainedRule::ConfirmableColumnCall,
    count_indels: false,
};

fn parse_model(value: &str) -> Option<MisplacementModel> {
    let parts: Vec<&str> = value.split(':').collect();
    let (form, x, pi, rule, count_indels) = match parts.as_slice() {
        [form, x, pi, rule] => (form, x, pi, rule, true),
        [form, x, pi, rule, "subs"] => (form, x, pi, rule, false),
        _ => return None,
    };
    let form = match *form {
        "toy" => Form::PerMismatch,
        "bin" => Form::Binomial,
        _ => return None,
    };
    let rule = match *rule {
        "second" => ExplainedRule::SecondRead,
        "column" => ExplainedRule::ColumnCall,
        "weighted" => ExplainedRule::WeightedColumnCall,
        "confirmable" => ExplainedRule::ConfirmableColumnCall,
        "balanced" => ExplainedRule::BalancedColumnCall,
        "none" => ExplainedRule::Nothing,
        _ => return None,
    };
    let divergence: f64 = x.parse().ok().filter(|v: &f64| *v > 0.0 && *v < 0.5)?;
    let unseen_copy_prior: f64 = pi.parse().ok().filter(|v: &f64| *v >= 0.0 && *v < 1.0)?;
    Some(MisplacementModel {
        form,
        divergence,
        unseen_copy_prior,
        rule,
        count_indels,
    })
}

/// A difference's identity inside a column: a base (0–3), or an insertion or deletion and its
/// length.
fn difference_code(kind: u32, len_or_base: u32) -> u32 {
    (len_or_base << 2) | kind
}
const SUBSTITUTION: u32 = 0;
const INSERTION: u32 = 1;
const DELETION: u32 = 2;

fn base_index(base: u8) -> Option<u32> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// A released read's two buffers, emptied: its differences and its compared positions.
type SpareBuffers = (Vec<(u32, u32)>, Vec<u32>);

struct HeldRead {
    read: PreparedRead,
    /// `(1-based position, difference code)` of each counted difference.
    differences: Vec<(u32, u32)>,
    /// The positions of the bases at quality 20 or more the read lines up against the reference.
    covered: Vec<u32>,
}

/// One column's tallies: reads (and weighted reads) covering it at quality 20 or more.
#[derive(Copy, Clone, Default)]
struct Depth {
    reads: f64,
    weighted: f64,
}

/// **The read stream held back by one read length**, so that every column a read covers is
/// complete when its misplacement is decided — see the module documentation.
///
/// Reads go in in stream order ([`hold`](Self::hold)) and come out in the same order
/// ([`release`](Self::release)), each with its `mq_log_err` replaced by `ln P(misplaced)` when that
/// is the larger. Nothing else about a read changes.
pub struct MisplacementLookahead {
    model: MisplacementModel,
    held: VecDeque<HeldRead>,
    /// Depth per position from `depth_origin` (1-based) on.
    depth: VecDeque<Depth>,
    depth_origin: u32,
    /// `(position, difference code)` → (reads, weighted reads) showing it.
    differences: BTreeMap<(u32, u32), Depth>,
    reference: Vec<u8>,
    /// Emptied buffers of released reads, reused so a read costs no allocation.
    spare: Vec<SpareBuffers>,
}

impl MisplacementLookahead {
    #[must_use]
    pub fn new(model: MisplacementModel) -> Self {
        Self {
            model,
            held: VecDeque::new(),
            depth: VecDeque::new(),
            depth_origin: 0,
            differences: BTreeMap::new(),
            reference: Vec::new(),
            spare: Vec::new(),
        }
    }

    /// Forget every column and held read: a new region's stream starts afresh.
    pub fn reset(&mut self) {
        self.held.clear();
        self.depth.clear();
        self.differences.clear();
        self.depth_origin = 0;
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.held.is_empty()
    }

    /// Whether the oldest held read can go: the newest read starts past its last base (so no
    /// read still to come covers any of its columns), or the stream has ended.
    #[must_use]
    pub fn oldest_is_ready(&self, stream_ended: bool) -> bool {
        let Some(oldest) = self.held.front() else {
            return false;
        };
        stream_ended
            || self.held.len() > MAX_HELD_READS
            || self
                .held
                .back()
                .is_some_and(|newest| newest.read.alignment_start > oldest.read.alignment_end)
    }

    /// Take a read into the window: find its differences against the reference and add it to
    /// the columns.
    ///
    /// # Errors
    ///
    /// When the reference cannot serve the read's span.
    pub fn hold<R: RawRefSeq + ?Sized>(
        &mut self,
        read: PreparedRead,
        reference: &R,
    ) -> Result<(), RefSeqError> {
        let start = read.alignment_start;
        let end = read.alignment_end.max(start);
        reference.fetch_raw_into(
            ContigId(read.chrom_id),
            u64::from(start),
            u64::from(end - start + 1),
            &mut self.reference,
        )?;
        let (mut differences, mut covered) = self.spare.pop().unwrap_or_default();
        let mut ref_pos = start;
        let mut read_pos = 0usize;
        for op in &read.cigar {
            match *op {
                CigarOp::Match(len) | CigarOp::SeqMatch(len) | CigarOp::SeqMismatch(len) => {
                    for _ in 0..len {
                        let offset = (ref_pos - start) as usize;
                        if let (Some(&base), Some(&quality), Some(&ref_base)) = (
                            read.seq.get(read_pos),
                            read.bq_baq.get(read_pos),
                            self.reference.get(offset),
                        ) && quality >= MIN_COUNTED_QUALITY
                            && let (Some(read_index), Some(ref_index)) =
                                (base_index(base), base_index(ref_base))
                        {
                            covered.push(ref_pos);
                            if read_index != ref_index {
                                differences
                                    .push((ref_pos, difference_code(SUBSTITUTION, read_index)));
                            }
                        }
                        ref_pos += 1;
                        read_pos += 1;
                    }
                }
                CigarOp::Insertion(len) => {
                    if self.model.count_indels {
                        differences.push((ref_pos, difference_code(INSERTION, len)));
                    }
                    read_pos += len as usize;
                }
                CigarOp::Deletion(len) => {
                    if self.model.count_indels {
                        differences.push((ref_pos, difference_code(DELETION, len)));
                    }
                    ref_pos += len;
                }
                CigarOp::Skip(len) => ref_pos += len,
                CigarOp::SoftClip(len) => read_pos += len as usize,
                CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            }
        }
        let weight = 1.0
            - float::exp(self.model.ln_misplaced(
                read.mapq,
                differences.len() as f64,
                covered.len() as f64,
            ));
        if self.depth.is_empty() {
            self.depth_origin = start;
        }
        for &position in &covered {
            if position < self.depth_origin {
                // A read starting before what the window keeps — only after a release forced by
                // the hold limit. Its columns are already gone; it adds nothing to them.
                continue;
            }
            let at = (position - self.depth_origin) as usize;
            if at >= self.depth.len() {
                self.depth.resize(at + 1, Depth::default());
            }
            self.depth[at].reads += 1.0;
            self.depth[at].weighted += weight;
        }
        for &difference in &differences {
            let tally = self.differences.entry(difference).or_default();
            tally.reads += 1.0;
            tally.weighted += weight;
        }
        self.held.push_back(HeldRead {
            read,
            differences,
            covered,
        });
        Ok(())
    }

    /// Release the oldest held read, its mapping error replaced by its misplacement where that
    /// is the larger.
    pub fn release(&mut self) -> Option<PreparedRead> {
        let held = self.held.pop_front()?;
        let balanced = self.model.rule == ExplainedRule::BalancedColumnCall;
        let confirmable = balanced || self.model.rule == ExplainedRule::ConfirmableColumnCall;
        let chance = |depth: f64| {
            if balanced {
                balanced_confirmation_chance(depth)
            } else {
                confirmation_chance(depth)
            }
        };
        let unexplained: f64 = held
            .differences
            .iter()
            .filter(|&&difference| !self.explained(difference))
            .map(|&(position, _)| {
                if confirmable {
                    chance(self.depth_at(position).reads)
                } else {
                    1.0
                }
            })
            .sum();
        let counted: f64 = if confirmable {
            held.covered
                .iter()
                .map(|&position| chance(self.depth_at(position).reads))
                .sum()
        } else {
            held.covered.len() as f64
        };
        let HeldRead {
            mut read,
            mut differences,
            mut covered,
            ..
        } = held;
        let ln_misplaced = self.model.ln_misplaced(read.mapq, unexplained, counted);
        read.mq_log_err = read.mq_log_err.max(ln_misplaced);
        differences.clear();
        covered.clear();
        self.spare.push((differences, covered));
        // Columns before the next read's first base are never asked about again: reads come out
        // in the order they went in, which is the stream's start order.
        if let Some(next) = self.held.front() {
            let keep_from = next.read.alignment_start;
            self.forget_before(keep_from);
        } else {
            self.forget_before(read.alignment_end.saturating_add(1));
        }
        Some(read)
    }

    fn forget_before(&mut self, position: u32) {
        while self.depth_origin < position && !self.depth.is_empty() {
            self.depth.pop_front();
            self.depth_origin += 1;
        }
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
    }

    fn depth_at(&self, position: u32) -> Depth {
        position
            .checked_sub(self.depth_origin)
            .and_then(|at| self.depth.get(at as usize).copied())
            .unwrap_or_default()
    }

    fn explained(&self, difference: (u32, u32)) -> bool {
        let shown = self
            .differences
            .get(&difference)
            .copied()
            .unwrap_or_default();
        let depth = self.depth_at(difference.0);
        match self.model.rule {
            ExplainedRule::Nothing => false,
            ExplainedRule::SecondRead => {
                let depth = depth.reads.max(shown.reads);
                shown.reads >= 2.0_f64.max(0.02 * depth)
            }
            ExplainedRule::ColumnCall | ExplainedRule::ConfirmableColumnCall => {
                column_calls_variant(shown.reads, depth.reads)
            }
            ExplainedRule::BalancedColumnCall => {
                column_calls_balanced_variant(shown.reads, depth.reads)
            }
            ExplainedRule::WeightedColumnCall => {
                column_calls_variant(shown.weighted, depth.weighted)
            }
        }
    }
}

/// Does a one-column genotyper call this difference — `shown` of `depth` reads — non-reference?
/// Hom-ref, het and hom-alt with priors `1 − 1.5θ`, `θ` and `θ/2`, a wrong read at
/// [`PLACED_ERROR`] spread over three bases: the report's toy column test.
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

/// The share above which a heterozygote (1/2) beats one extra copy (1/3): `ln(4/3) / ln 2`.
const BALANCED_SHARE: f64 = 0.415_037_499_278_843_8;

/// [`column_calls_variant`], and the share favours a heterozygote over an extra copy.
#[must_use]
pub fn column_calls_balanced_variant(shown: f64, depth: f64) -> bool {
    column_calls_variant(shown, depth) && shown > BALANCED_SHARE * depth.max(shown)
}

/// [`confirmation_chance`] for [`column_calls_balanced_variant`].
#[must_use]
pub fn balanced_confirmation_chance(depth: f64) -> f64 {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    chance_from(&TABLE, depth, column_calls_balanced_variant)
}

fn chance_from(
    table: &std::sync::OnceLock<Vec<f64>>,
    depth: f64,
    calls: fn(f64, f64) -> bool,
) -> f64 {
    let table = table.get_or_init(|| {
        (0..512u32)
            .map(|d| {
                let depth = f64::from(d);
                let Some(least) = (0..=d).find(|&n| calls(f64::from(n), depth)) else {
                    return 0.0;
                };
                let mut ln_choose = 0.0f64;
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
    });
    let at = depth.round();
    if at >= table.len() as f64 {
        1.0
    } else {
        table[at.max(0.0) as usize]
    }
}

/// The chance [`column_calls_variant`] calls a heterozygous variant in a column of `depth`
/// reads: the binomial tail at the smallest count it calls. One from 64 reads on, where the tail
/// is one to within a part in a million.
#[must_use]
pub fn confirmation_chance(depth: f64) -> f64 {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    let table = TABLE.get_or_init(|| {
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
    });
    let at = depth.round();
    if at >= table.len() as f64 {
        1.0
    } else {
        table[at.max(0.0) as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model(rule: ExplainedRule) -> MisplacementModel {
        MisplacementModel {
            form: Form::PerMismatch,
            divergence: 0.03,
            unseen_copy_prior: 1e-4,
            rule,
            count_indels: true,
        }
    }

    #[test]
    fn the_toys_odds_are_reproduced() {
        // MAPQ 60, three unexplained mismatches: (1e-6 + 1e-4) · 30³.
        let m = float::exp(model(ExplainedRule::Nothing).ln_misplaced(60, 3.0, 148.0));
        let odds = (1e-6 + 1e-4) * 27_000.0;
        assert!((m - odds / (1.0 + odds)).abs() < 1e-9, "{m}");
    }

    #[test]
    fn the_binomial_form_charges_the_bases_that_agree() {
        let bin = MisplacementModel {
            form: Form::Binomial,
            ..model(ExplainedRule::Nothing)
        };
        assert!(bin.ln_misplaced(60, 0.0, 148.0) < float::ln(1e-4));
        assert!(bin.ln_misplaced(60, 4.0, 148.0) > bin.ln_misplaced(60, 3.0, 148.0));
    }

    #[test]
    fn a_column_of_one_alt_read_in_thirty_is_not_a_call_and_ten_is() {
        assert!(!column_calls_variant(1.0, 30.0));
        assert!(column_calls_variant(10.0, 30.0));
        assert!(column_calls_variant(2.0, 2.0));
    }

    #[test]
    fn a_column_of_three_confirms_a_heterozygote_one_time_in_two() {
        assert!((confirmation_chance(3.0) - 0.5).abs() < 1e-12);
        assert!(confirmation_chance(30.0) > 0.999);
        assert_eq!(confirmation_chance(0.0), 0.0);
        assert_eq!(confirmation_chance(500.0), 1.0);
    }

    #[test]
    fn the_switch_parses_and_refuses() {
        assert_eq!(
            parse_model("bin:0.03:1e-4:weighted"),
            Some(MisplacementModel {
                form: Form::Binomial,
                divergence: 0.03,
                unseen_copy_prior: 1e-4,
                rule: ExplainedRule::WeightedColumnCall,
                count_indels: true,
            })
        );
        assert_eq!(parse_model("bin:0.03:1e-4"), None);
        assert_eq!(parse_model("nope:0.03:1e-4:none"), None);
    }
}
