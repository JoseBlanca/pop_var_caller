//! **Bases whose mismatch is an artefact of where the aligner put the read** — a base-alignment
//! quality for one kind of misalignment: a read, or the end of a read, placed one or more repeat
//! units away from where it came from.
//!
//! # The error this models
//!
//! Inside a tandem array the aligner has two ways to write a read that comes from a haplotype
//! with a copy of the unit more or less than the reference: with the gap, or without it and with
//! the read's end lined up against the neighbouring copy. Aligners charge a long gap far more than
//! a few mismatches (a 20-base gap costs bwa-mem about six mismatches), so a read whose end
//! reaches only a few bases past the gap is written without it — and **wherever two copies of the
//! unit differ, the read then shows the other copy's base as a mismatch**. Several such reads give
//! a false SNP at a fraction of a third or so; at a true homozygote they are the few reference
//! reads that turn the call into a heterozygote. A read that is placed whole one unit off within
//! the array does the same, and its mapping quality says nothing, because the alternative
//! placement is in the same locus.
//!
//! On HG002's tandem-repeat benchmark at 30x, at pvc's false heterozygous SNPs where the truth
//! has no variant, 31 in 100 of the reads showing the variant base fit the reference better with
//! part of the read moved by up to 60 bases; at true heterozygous SNPs, 4 in 100 of the variant
//! reads do. (60 bases was the reach then. It is 500 now, [`DEFAULT_REACH`], which also reaches
//! the copies of the long units.)
//!
//! # What is computed
//!
//! For a read with at least one mismatch it asks: is there a shift `d` (1 to [`max_shift`] bases
//! either way) and a split point such that the part of the read on one side of the split, moved
//! `d` bases along the reference, matches better? The moved part must span at least
//! [`min_shifted_span`] aligned bases, so that a chance match of a base or two near a read's end
//! does not pass for a shift. "Better" is a log-likelihood ratio in Phred: each
//! mismatch the shift removes adds its base quality plus `10 log10 3` (it no longer needs one
//! particular misread), each mismatch it creates subtracts the same. The shifted alignment then
//! needs one insertion or deletion of `d` bases at the split, or none when the whole read moves,
//! and that has a prior, [`SHIFT_PRIOR_PHRED`]. The probability that the read is misaligned is
//!
//! `p = LR · π / (1 + LR · π)`, with `LR = 10^(gain/10)` and `π = 10^(−prior/10)`,
//!
//! and **every base the shift turns from a mismatch into a match gets its quality capped at
//! `−10 log10 p`** — the base-alignment quality idea (Li 2011, BAQ): a base quality can be no
//! better than the chance the base is where the alignment says. The read's other bases, its
//! CIGAR and its placement are not touched, so it still supports whatever it supported elsewhere,
//! and no indel is invented.
use crate::bam::alignment_input::CigarOp;

/// **Not the reach in force**, which is [`max_shift`] and 500 by default ([`DEFAULT_REACH`]).
/// This is the reach the check was built and first measured with: one copy of a unit up to 60
/// bases, which covers the short and medium minisatellites. It is kept for the measurements made
/// at it ([`MIN_SHIFTED_SPAN`]'s text) and the tests that repeat them; `PVC_SHIFT_REACH=60` with
/// `PVC_SHIFT_MIN_SPAN=8` runs the caller at it.
pub const MAX_SHIFT: i64 = 60;

/// **500 bases**: how far along the reference a part of a read may be moved by default.
///
/// A read of a haplotype with a long insertion or deletion in an array of a long unit is often
/// written by the aligner without the gap, and its bases past the gap then look like SNPs; 60
/// bases does not reach the copy that explains them. Measured on HG002 and HG06807 at 30x over
/// the genome against a reach of 60 (dv-gap's `doc/devel/reports/day_2026-12-23_repsnp.md`): false
/// SNP records −250 and −1,066, missed −111 and +70, indels unchanged. On five chromosomes at 10x
/// and 3x the false SNPs removed are three to six times the true ones lost. The true SNPs lost
/// are haplotypes that carry the bases of a neighbouring copy, which fit a gap as well as a real
/// one does; pair length, the sample's other reads, depth and clipped reads were each measured
/// and do not tell the two apart (`day_2026-12-23_pairlen.md`, `day_2026-12-23_shiftevent.md`).
/// Collecting reads takes about 15% longer. Not measured on a cohort.
pub const DEFAULT_REACH: i64 = 500;

/// **Ten bases**: the fewest aligned bases of a moved part at [`DEFAULT_REACH`]. A part of `n`
/// bases matches some shift within reach by chance with probability about `2 · reach · 4^-n`, so
/// the floor rises with the reach: 1 in 1,000 at ten bases and 500, against 2 in 1,000 at eight
/// and 60 ([`MIN_SHIFTED_SPAN`]). The genome measurement above was made with ten.
///
/// **Aligned bases, whatever their quality, and that is a known gap in the arithmetic.** A base
/// below [`MIN_COUNTED_QUALITY`] is not scored, so it fits every shift, and ten of them are a
/// part that matches anywhere: a true SNP of quality 35 on a read's end base beside eleven bases
/// of quality 5 is capped in 4,000 simulated reads of 4,000. Counting only scored bases was
/// built and measured (2026-12-23, branch `review-shift-scored-bases`, five chromosomes, 30x,
/// 10x and 3x): on HG002 it added 6, 9 and 9 false SNPs and removed 0, 2 and 0, with no true SNP
/// gained or lost; on HG06807 not one call changed. The bases this gap caps on real reads are
/// mostly `G` read inside a read end whose qualities have collapsed, a sequencing artefact that
/// nothing else in the caller charges, so the rule was left as it is until that artefact has a
/// term of its own (`doc/devel/reports/reviews/shift_check_and_group_posterior_abort_2026-12-23.md`,
/// finding 4).
pub const DEFAULT_MIN_SHIFTED_SPAN: usize = 10;

/// Base qualities below this count neither as a mismatch removed nor as one created: such a
/// base is already charged as near-noise downstream.
const MIN_COUNTED_QUALITY: u8 = 10;

/// The cheap pre-test's neighbourhood: aligned bases either side of a mismatch. It has nothing
/// to do with how far a part is moved ([`max_shift`]) and did not change when that went from 60
/// to 500: it asks whether the 17 bases around a mismatch fit the shifted reference.
const LOCAL_REACH: usize = 8;

/// The cheap pre-test's tolerance: misfits against the shifted reference within
/// [`LOCAL_REACH`] bases of the mismatch. Away from a read's ends, a neighbourhood of random
/// sequence passes with probability about 1 in 15 million a shift (`1,129 / 4^17`), so a longer reach lets few more shifts through to
/// the full pass.
const LOCAL_MISFITS: usize = 2;

/// The highest quality a base is capped at, the highest a SAM file can write.
const HIGHEST_CAP: u8 = 93;

/// `10 log10 3`: a mismatch that becomes a match no longer needs one particular misread of three.
const SPREAD_PHRED: f64 = 4.771_212_547_196_624;

/// **Phred 60, one in a million**: the prior that a read's alternative alignment carries an
/// insertion or deletion of the shift's length at the split, or that the whole read belongs one
/// shift along.
///
/// At 60 a shift that explains one mismatch at base quality 35 (a gain of about 40) gives the
/// base a cap of 20, so a single read of that kind still counts, weakened; one that explains two
/// caps them near zero. Measured on HG002's tandem-repeat benchmark at 10x and 30x with the prior
/// at 20, 40, 50, 60 and 80 (`doc/devel/reports/reviews/dv_gap_dvgap-snp_2026-12-03.md`): 20 and
/// 40 remove the most false SNPs but lose 100 to 200 true ones; 80 loses few but removes about
/// half as many false ones; 60 has the fewest SNP errors at both depths.
pub const SHIFT_PRIOR_PHRED: f64 = 60.0;

/// The prior in force: [`SHIFT_PRIOR_PHRED`], unless `PVC_SHIFT_PRIOR_PHRED` names another Phred
/// value, or `off` to skip the check. **A research switch, not an interface**: it exists so the
/// check can be measured against the same build without it, or with another prior. Read once.
///
/// # Panics
/// On a value that names no setting: a mistyped switch must not run as the default, and before
/// 2026-12-23 a mistyped prior ran with the check off.
#[must_use]
pub fn shift_prior_phred() -> Option<f64> {
    static PRIOR: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new();
    *PRIOR.get_or_init(|| {
        let value = std::env::var("PVC_SHIFT_PRIOR_PHRED").ok();
        shift_prior_of(value.as_deref()).unwrap_or_else(|message| panic!("{message}"))
    })
}

/// What a value of `PVC_SHIFT_PRIOR_PHRED` asks for, `None` for unset: the prior in Phred, or
/// `None` to skip the check.
///
/// # Errors
/// A value that is neither `off` nor a finite number of 0 or more.
fn shift_prior_of(value: Option<&str>) -> Result<Option<f64>, String> {
    match value {
        None | Some("") => Ok(Some(SHIFT_PRIOR_PHRED)),
        Some("off") => Ok(None),
        Some(text) => match text.parse::<f64>() {
            Ok(prior) if prior.is_finite() && prior >= 0.0 => Ok(Some(prior)),
            _ => Err(format!(
                "PVC_SHIFT_PRIOR_PHRED={text} names no setting: off, or a Phred value of 0 or more"
            )),
        },
    }
}

/// The largest reach `PVC_SHIFT_REACH` may name: the check's time grows in proportion to it.
const LARGEST_REACH: i64 = 2000;

/// The largest shortest moved part `PVC_SHIFT_MIN_SPAN` may name.
const LARGEST_MIN_SHIFTED_SPAN: i64 = 50;

/// The reach in force: [`DEFAULT_REACH`], unless `PVC_SHIFT_REACH` names another number of bases
/// (1 to 2,000). **A research switch, not an interface**: it exists to measure one reach against
/// another on the same build. Read once.
///
/// # Panics
/// On a value that is not a whole number in that range: a mistyped switch must not run as the
/// default.
#[must_use]
pub fn max_shift() -> i64 {
    static REACH: std::sync::OnceLock<i64> = std::sync::OnceLock::new();
    *REACH.get_or_init(|| {
        let value = std::env::var("PVC_SHIFT_REACH").ok();
        whole_number_switch(
            "PVC_SHIFT_REACH",
            value.as_deref(),
            LARGEST_REACH,
            DEFAULT_REACH,
        )
        .unwrap_or_else(|message| panic!("{message}"))
    })
}

/// The fewest aligned bases of a moved part in force: [`DEFAULT_MIN_SHIFTED_SPAN`], unless
/// `PVC_SHIFT_MIN_SPAN` names another (1 to 50). A research switch like [`max_shift`]: a
/// longer reach tries more shifts, so a short part matches one of them by chance more often
/// (about `2 · reach · 4^-span`), and the floor has to rise with the reach.
///
/// # Panics
/// On a value that is not a whole number in that range.
#[must_use]
pub fn min_shifted_span() -> usize {
    static SPAN: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *SPAN.get_or_init(|| {
        let value = std::env::var("PVC_SHIFT_MIN_SPAN").ok();
        whole_number_switch(
            "PVC_SHIFT_MIN_SPAN",
            value.as_deref(),
            LARGEST_MIN_SHIFTED_SPAN,
            DEFAULT_MIN_SHIFTED_SPAN as i64,
        )
        .unwrap_or_else(|message| panic!("{message}")) as usize
    })
}

/// What a value of the switch `name` asks for, `None` for unset: a whole number from 1 to
/// `largest`, `default` where unset.
///
/// # Errors
/// A value that is not a whole number in that range.
fn whole_number_switch(
    name: &str,
    value: Option<&str>,
    largest: i64,
    default: i64,
) -> Result<i64, String> {
    match value {
        None | Some("") => Ok(default),
        Some(text) => match text.parse::<i64>() {
            Ok(number) if (1..=largest).contains(&number) => Ok(number),
            _ => Err(format!(
                "{name}={text} names no setting: a whole number from 1 to {largest}"
            )),
        },
    }
}

/// **Not the floor in force**, which is [`min_shifted_span`] and ten by default
/// ([`DEFAULT_MIN_SHIFTED_SPAN`]). **Eight bases** is the fewest aligned bases the moved part of
/// a read may have at a reach of [`MAX_SHIFT`], 60 bases; what follows is how eight was chosen
/// there, and it is the reasoning the ten of the 500-base reach repeats.
///
/// Without a floor the check could move a read's last (or first) base alone. Any base matches the
/// reference at a given shift one time in four, so among the 120 shifts within [`MAX_SHIFT`] one
/// nearly always explains a mismatch there, and in sequence with no repeat at all a true SNP on a
/// read's end base was capped to quality 20 in 457 reads of 4,000. A part of `n` bases matches
/// one shifted copy by chance with probability `4^-n`, so some shift within reach explains it
/// with probability about `2 · MAX_SHIFT · 4^-n`: 3 in 100 at six bases, 2 in 1,000 at eight, 1
/// in 10,000 at ten. Inside a tandem array the floor costs little, because the moved part can run
/// back through the array, which fits the shifted reference, however few bases the read reaches
/// past the copy that differs; it costs only where the differing copy is within a few bases of
/// the array's start. Eight is where the two sides meet: in simulation, true SNPs on a read's end
/// base are capped 6 times in 4,000 (none at ten), and reads ending a copy off in an array are
/// still caught 94 times in 100 as often as with no floor (88 at ten). On HG002, at 10x and 30x,
/// six, eight and ten gave the same SNP and indel errors within two calls.
/// `doc/devel/reports/implementations/shiftcheck_ends_2026-12-05.md` has the tables.
pub const MIN_SHIFTED_SPAN: usize = 8;

/// One base of the read that is aligned to the reference.
#[derive(Debug, Clone, Copy)]
struct AlignedBase {
    /// Index into the read's bases.
    read_index: usize,
    /// Index into the reference window.
    window_index: usize,
    base: u8,
    /// Whether it differs from the reference where the aligner put it.
    mismatch: bool,
    /// What a mismatch here costs, in Phred; 0 for a base that is not counted: an `N`, or one
    /// whose quality is below [`MIN_COUNTED_QUALITY`].
    weight: f64,
}

/// Reused buffers, one set per worker.
#[derive(Debug, Default)]
pub struct ShiftScratch {
    aligned: Vec<AlignedBase>,
    /// Indices into `aligned` of the counted mismatches.
    mismatches: Vec<usize>,
    fitting_places: FittingPlaces,
    /// The shifts tried, lowest first, one bit each: whether it passes the cheap test.
    passes_cheap_test: Vec<u64>,
    /// As `passes_cheap_test`, for one mismatch: whether the bases around it have more than 0, 1 …
    /// misfits.
    more_misfits_than: Vec<[u64; LOCAL_MISFITS + 1]>,
    /// What the last check lowered: `(query index, the quality before)`, in read order.
    lowered: Vec<(usize, u8)>,
}

impl ShiftScratch {
    /// **The bases the last check lowered**, as `(index into the read's bases, the quality the
    /// base had before)`, in read order; empty when it lowered none. The check overwrites the
    /// quality in place, so this is the only record of what it was.
    #[must_use]
    pub fn lowered(&self) -> &[(usize, u8)] {
        &self.lowered
    }

    /// Forget what the last check lowered: for a read the check is not run on.
    pub fn forget_lowered(&mut self) {
        self.lowered.clear();
    }
}

/// The best shift found for one read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BestShift {
    /// Log-likelihood ratio of the shifted alignment over the written one, in Phred.
    pub gain_phred: f64,
    /// How far the part moves along the reference.
    pub shift: i64,
    /// The shifted part is aligned bases `from..to` (indices into the aligned-base list).
    pub from: usize,
    pub to: usize,
}

/// Cap the quality of the bases a shifted alignment would explain, in place. `window` is the
/// reference from 1-based `window_start`; it must cover the read's aligned span widened by
/// the reach in force ([`max_shift`]) on each side where the contig allows. Returns the best
/// shift when one was applied; the bases lowered and what their qualities were are then in
/// `scratch` ([`ShiftScratch::lowered`]).
#[allow(clippy::too_many_arguments)] // the read, the reference window it is checked against, the prior, scratch
pub fn cap_shift_explained_bases(
    cigar: &[CigarOp],
    read_pos: u64,
    seq: &[u8],
    qual: &mut [u8],
    window: &[u8],
    window_start: u64,
    prior_phred: f64,
    min_span: usize,
    scratch: &mut ShiftScratch,
) -> Option<BestShift> {
    cap_bases_explained_within(
        cigar,
        read_pos,
        seq,
        qual,
        window,
        window_start,
        prior_phred,
        min_span,
        max_shift(),
        scratch,
    )
}

/// [`cap_shift_explained_bases`] with the reach given: shifts of 1 to `reach` bases either way
/// are tried. `window` must cover the read's aligned span widened by `reach` on each side where
/// the contig allows.
#[allow(clippy::too_many_arguments)] // as above, plus the reach
pub fn cap_bases_explained_within(
    cigar: &[CigarOp],
    read_pos: u64,
    seq: &[u8],
    qual: &mut [u8],
    window: &[u8],
    window_start: u64,
    prior_phred: f64,
    min_span: usize,
    reach: i64,
    scratch: &mut ShiftScratch,
) -> Option<BestShift> {
    scratch.lowered.clear();
    if !has_a_counted_mismatch(cigar, read_pos, seq, qual, window, window_start) {
        return None;
    }
    let aligned = &mut scratch.aligned;
    let mismatches = &mut scratch.mismatches;
    aligned.clear();
    mismatches.clear();
    // What the shifts can gain at most, and the highest quality one of them can lower.
    let mut all_mismatches = 0.0;
    let mut highest_quality = 0;
    for (read_index, position) in aligned_bases(cigar, read_pos) {
        let Some(window_index) = position.checked_sub(window_start) else {
            continue;
        };
        let window_index = window_index as usize;
        // Every shift tried keeps the whole read inside the window.
        let &reference_base = window.get(window_index)?;
        let base = seq[read_index];
        let quality = qual.get(read_index).copied().unwrap_or(0);
        let counted = quality >= MIN_COUNTED_QUALITY && base != b'N';
        let weight = if counted {
            f64::from(quality) + SPREAD_PHRED
        } else {
            0.0
        };
        let mismatch = differs(base, reference_base);
        if counted && mismatch {
            mismatches.push(aligned.len());
            all_mismatches += weight;
            highest_quality = highest_quality.max(quality);
        }
        aligned.push(AlignedBase {
            read_index,
            window_index,
            base,
            mismatch,
            weight,
        });
    }
    let (first, last) = (aligned.first()?, aligned.last()?);
    let lowest = (-reach).max(-(first.window_index as i64));
    let highest = reach.min((window.len() - 1 - last.window_index) as i64);
    if lowest > highest {
        return None;
    }
    let gain_that_lowers_nothing = gain_that_lowers_nothing(prior_phred, highest_quality);
    if all_mismatches + ROUNDING < gain_that_lowers_nothing {
        return None;
    }
    find_shifts_that_fit_around_a_mismatch(
        aligned,
        mismatches,
        window,
        lowest,
        (highest - lowest + 1) as usize,
        &mut scratch.fitting_places,
        &mut scratch.more_misfits_than,
        &mut scratch.passes_cheap_test,
    );
    let n = aligned.len();
    let mut best: Option<BestShift> = None;
    let mut to_beat = gain_that_lowers_nothing;
    for slot in set_bits(&scratch.passes_cheap_test) {
        let shift = lowest + slot as i64;
        if shift == 0 {
            continue;
        }
        let saved: f64 = mismatches
            .iter()
            .map(|&at| &aligned[at])
            .filter(|base| !differs(base.base, base.shifted(window, shift)))
            .map(|base| base.weight)
            .sum();
        // The read's first bases moved, then its last ones.
        if let Some((gain_phred, bases)) =
            best_part(aligned.iter(), window, shift, saved, min_span, to_beat)
        {
            to_beat = gain_phred;
            best = Some(BestShift {
                gain_phred,
                shift,
                from: 0,
                to: bases,
            });
        }
        if let Some((gain_phred, bases)) = best_part(
            aligned.iter().rev(),
            window,
            shift,
            saved,
            min_span,
            to_beat,
        ) {
            to_beat = gain_phred;
            best = Some(BestShift {
                gain_phred,
                shift,
                from: n - bases,
                to: n,
            });
        }
    }
    let best = best?;
    // p = LR·π / (1 + LR·π); the cap is −10 log10 p.
    let x = (best.gain_phred - prior_phred) / 10.0; // log10(LR·π)
    let cap_phred = 10.0 * crate::float::log10(1.0 + crate::float::powf(10.0, -x));
    let cap = cap_phred.round().clamp(0.0, f64::from(HIGHEST_CAP)) as u8;
    let mut changed = false;
    for base in &aligned[best.from..best.to] {
        let quality = &mut qual[base.read_index];
        if base.mismatch
            && base.weight > 0.0
            && !differs(base.base, base.shifted(window, best.shift))
            && *quality > cap
        {
            scratch.lowered.push((base.read_index, *quality));
            *quality = cap;
            changed = true;
        }
    }
    changed.then_some(best)
}

impl AlignedBase {
    /// The reference base `shift` bases along from where the aligner put this one.
    fn shifted(&self, window: &[u8], shift: i64) -> u8 {
        window[(self.window_index as i64 + shift) as usize]
    }
}

/// Whether a read's base and a reference base are two different ones; an `N` differs from nothing.
fn differs(base: u8, reference_base: u8) -> bool {
    (base != reference_base) & (base != b'N') & (reference_base != b'N')
}

/// Each base of the read that is aligned to the reference: its index and its position.
fn aligned_bases(cigar: &[CigarOp], read_pos: u64) -> impl Iterator<Item = (usize, u64)> {
    aligned_stretches(cigar, read_pos)
        .flat_map(|(read_index, position, length)| (read_index..).zip(position..).take(length))
}

/// Each stretch of the read that is aligned without a gap: the index of its first base, that base's
/// position, and its length.
fn aligned_stretches(
    cigar: &[CigarOp],
    read_pos: u64,
) -> impl Iterator<Item = (usize, u64, usize)> {
    let mut read_index = 0usize;
    let mut position = read_pos;
    cigar.iter().filter_map(move |op| match *op {
        CigarOp::Match(length) | CigarOp::SeqMatch(length) | CigarOp::SeqMismatch(length) => {
            let stretch = (read_index, position, length as usize);
            read_index += length as usize;
            position += u64::from(length);
            Some(stretch)
        }
        CigarOp::Insertion(length) | CigarOp::SoftClip(length) => {
            read_index += length as usize;
            None
        }
        CigarOp::Deletion(length) | CigarOp::Skip(length) => {
            position += u64::from(length);
            None
        }
        CigarOp::HardClip(_) | CigarOp::Padding(_) => None,
    })
}

/// Whether the read has any mismatch to explain. Most reads have none and go no further, so this
/// looks at a stretch of the read whole, several bases to an instruction.
fn has_a_counted_mismatch(
    cigar: &[CigarOp],
    read_pos: u64,
    seq: &[u8],
    qual: &[u8],
    window: &[u8],
    window_start: u64,
) -> bool {
    aligned_stretches(cigar, read_pos).any(|(read_index, position, length)| {
        let before_window = window_start.saturating_sub(position) as usize;
        let read = read_index + before_window.min(length)..read_index + length;
        let in_window = (position + before_window as u64 - window_start) as usize;
        let reference = window.get(in_window..).unwrap_or_default();
        let quality = qual.get(read.start..).unwrap_or_default();
        seq[read].iter().zip(quality).zip(reference).fold(
            false,
            |any, ((&base, &quality), &reference_base)| {
                any | (differs(base, reference_base) & (quality >= MIN_COUNTED_QUALITY))
            },
        )
    })
}

/// More than the rounding of a sum of Phred values over one read.
const ROUNDING: f64 = 1e-6;

/// **A gain so small that the check changes no base**: a shift has to gain more than this. The cap
/// is at least `prior − gain`, rounded, so up to this gain it is no lower than the read's highest
/// quality at a mismatch. It is what lets most shifts be dropped after a few bases.
fn gain_that_lowers_nothing(prior_phred: f64, highest_quality: u8) -> f64 {
    if highest_quality > HIGHEST_CAP {
        return 0.0;
    }
    (prior_phred + 0.5 - f64::from(highest_quality) - ROUNDING).max(0.0)
}

/// **The best part of a read to move by `shift`, among those that start where `bases` does**: its
/// gain and how many bases it has, if it has `min_span` at least and gains more than `to_beat`.
/// `saved` is the weight of all the mismatches the shift turns into matches.
///
/// No part gains more than `saved` less the mismatches the shift has made so far, so the search
/// ends where that no longer beats the best part.
fn best_part<'a>(
    bases: impl Iterator<Item = &'a AlignedBase>,
    window: &[u8],
    shift: i64,
    saved: f64,
    min_span: usize,
    mut to_beat: f64,
) -> Option<(f64, usize)> {
    if saved + ROUNDING < to_beat {
        return None;
    }
    let mut best = None;
    let (mut gain, mut made) = (0.0, 0.0);
    for (before, base) in bases.enumerate() {
        let differs = differs(base.base, base.shifted(window, shift));
        if differs != base.mismatch {
            if differs {
                gain -= base.weight;
                made += base.weight;
                if saved - made + ROUNDING < to_beat {
                    break;
                }
            } else {
                gain += base.weight;
            }
        }
        if gain > to_beat && before + 1 >= min_span {
            to_beat = gain;
            best = Some((gain, before + 1));
        }
    }
    best
}

/// **The cheap test, for every shift at once**: a shift can only pay where it turns some mismatch
/// into a match and the read around that mismatch still fits the shifted reference, with at most
/// [`LOCAL_MISFITS`] other misfits within [`LOCAL_REACH`] aligned bases. Most shifts fail it, and the
/// full search runs only for the rest.
///
/// The shifts are bits, 64 to a word, from `lowest` up, and a base's answer to all of them is a
/// stretch of the places of the window it fits. At a reach of 500 that is 16 words a base, against
/// a walk along 1,001 places.
#[allow(clippy::too_many_arguments)] // the read, the window, the shifts, three buffers
fn find_shifts_that_fit_around_a_mismatch(
    aligned: &[AlignedBase],
    mismatches: &[usize],
    window: &[u8],
    lowest: i64,
    shifts: usize,
    places: &mut FittingPlaces,
    more_than: &mut Vec<[u64; LOCAL_MISFITS + 1]>,
    passes: &mut Vec<u64>,
) {
    let words = shifts.div_ceil(64);
    passes.clear();
    passes.resize(words, 0);
    places.bases_met = 0;
    for &at in mismatches {
        // The shifts with more than 0, 1 … `LOCAL_MISFITS` misfits so far.
        more_than.clear();
        more_than.resize(words, [0; LOCAL_MISFITS + 1]);
        let first_place = |base: &AlignedBase| (base.window_index as i64 + lowest) as usize;
        let around = at.saturating_sub(LOCAL_REACH)..(at + LOCAL_REACH + 1).min(aligned.len());
        for other in around.filter(|&other| other != at) {
            let other = &aligned[other];
            if other.weight == 0.0 {
                continue;
            }
            let fits = bits_from(places.a_base_fits(other.base, window), first_place(other));
            for (fits, more_than) in fits.zip(more_than.iter_mut()) {
                let mut misfits = !fits;
                for more_than in more_than {
                    let had = *more_than;
                    *more_than |= misfits;
                    misfits &= had;
                }
            }
        }
        let mismatch = &aligned[at];
        let fits = bits_from(
            places.a_base_fits(mismatch.base, window),
            first_place(mismatch),
        );
        for ((pass, fits), more_than) in passes.iter_mut().zip(fits).zip(more_than.iter()) {
            *pass |= fits & !more_than[LOCAL_MISFITS];
        }
    }
    // The last word goes past the last shift.
    if !shifts.is_multiple_of(64)
        && let Some(last) = passes.last_mut()
    {
        *last &= (1 << (shifts % 64)) - 1;
    }
}

/// The places of one window that each base met in the read fits, a bit each.
#[derive(Debug, Default)]
struct FittingPlaces {
    /// How many entries of `by_base` are of this window; the rest are kept for their buffers.
    bases_met: usize,
    by_base: Vec<(u8, Vec<u64>)>,
}

impl FittingPlaces {
    /// The places of `window` that `base` does not [differ](differs) from.
    fn a_base_fits(&mut self, base: u8, window: &[u8]) -> &[u64] {
        let met = &self.by_base[..self.bases_met];
        let at = met
            .iter()
            .position(|(met, _)| *met == base)
            .unwrap_or_else(|| {
                if self.bases_met == self.by_base.len() {
                    self.by_base.push((base, Vec::new()));
                }
                let (met, places) = &mut self.by_base[self.bases_met];
                *met = base;
                places.clear();
                places.extend(window.chunks(64).map(|chunk| {
                    chunk
                        .iter()
                        .enumerate()
                        .fold(0, |bits, (place, &reference_base)| {
                            bits | u64::from(!differs(base, reference_base)) << place
                        })
                }));
                self.bases_met += 1;
                self.bases_met - 1
            });
        &self.by_base[at].1
    }
}

/// The bits from `from` on, 64 to a word, with zeros past the end.
fn bits_from(bits: &[u64], from: usize) -> impl Iterator<Item = u64> + '_ {
    let (word, bit) = (from / 64, from % 64);
    (word..).map(move |word| {
        let at = |word: usize| bits.get(word).copied().unwrap_or(0);
        // Two shifts, because one of 64 bits is not allowed where `bit` is 0.
        at(word) >> bit | at(word + 1) << 1 << (63 - bit)
    })
}

/// The indices of the set bits, lowest first.
fn set_bits(bits: &[u64]) -> impl Iterator<Item = usize> + '_ {
    bits.iter().enumerate().flat_map(|(word, &bits)| {
        std::iter::successors((bits != 0).then_some(bits), |&bits| {
            let rest = bits & (bits - 1);
            (rest != 0).then_some(rest)
        })
        .map(move |bits| word * 64 + bits.trailing_zeros() as usize)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reference of unique flank, a tandem array of five 10-base copies whose third copy
    /// differs from the others at one base, and unique flank again.
    fn array_reference() -> Vec<u8> {
        let left = b"GATTACAGGCTTAGCCATGAGTCCTA".to_vec();
        let unit = b"ACGTTGCAAC";
        let odd = b"ACGTAGCAAC"; // differs at offset 4: T -> A
        let right = b"TGGCATCCGATTGCATGGACTTCAGC".to_vec();
        let mut r = left;
        for copy in [unit, unit, odd, unit, unit] {
            r.extend_from_slice(copy);
        }
        r.extend(right);
        r
    }

    fn run(
        read_seq: &[u8],
        read_pos_1: u64,
        reference: &[u8],
        prior: f64,
    ) -> (Vec<u8>, Option<BestShift>) {
        let mut qual = vec![35u8; read_seq.len()];
        let cigar = [CigarOp::Match(read_seq.len() as u32)];
        let mut scratch = ShiftScratch::default();
        let best = cap_bases_explained_within(
            &cigar,
            read_pos_1,
            read_seq,
            &mut qual,
            reference,
            1,
            prior,
            MIN_SHIFTED_SPAN,
            MAX_SHIFT,
            &mut scratch,
        );
        (qual, best)
    }

    /// GRCh38 chr15:91270651-91271050: unique sequence, then an array of a 27-base unit
    /// (`GGTGAATCCTGTGGATGATGGGGGGAT`) whose copies differ from one another at a few bases.
    const CHR15_ARRAY: &[u8] = b"GGCAGAAAGTGGAGACTTTTGATCCACTCTGTCATTTTAACTTTGCTCAGCTTCTCCGGGCTTTCAGCAAACTGCTGGGTGGGAGTGAGGAGGAAACAGGGGCTGAAGAAAGCAGTGTTGAATCCTGTGGATGATGGGGGGATGGTGAATCCTGTGGATGATGGGGGGATGGTGAATCCTGTGGATGATGGGGGGACGGTGAATCCTGTGGATGATGGGCGGACGGTGAATCTTGTGGATGATGGGAGGACGGTGAGTCCTGTGGACGATGGGAGGACGGTGAGTCCTGTGGACGATGGGAGGACGGTGAGTCCTGTGGATGATGGGCGGACGGTGAGTCCTGTGGATGATGGGAGGACGGTGAGTCCTGTGGATGATCGGAGGACGGTGAGTCCTGTGG";
    const CHR15_ARRAY_START: u64 = 91_270_651;

    /// A read of HG06807 (30x, bwa-mem2) placed at chr15:91270728 as `151M`. The sample lacks
    /// three copies of the unit there (81 bases), the aligner wrote the read without the gap, and
    /// the read shows `G>A` at 91270816, `T>C` at 91270820 and `A>G` at 91270826: the bases of
    /// the copy 81 bases to the right. pvc 77d516b1 called all three as heterozygous SNPs.
    const CHR15_READ: &[u8] = b"GGTGGGAGTGAGGAGGAAACAGGGGCTGAAGAAAGCAGTGTTGAATCCTGTGGATGATGGGGGGATGGTGAATCCTGTGGATGATGGGAGGACGGTGAGTCCTGTGGATGATGGGAGGACGGTGAGTCCTGTGGATGATGGGAGGACGGTG";
    const CHR15_READ_START: u64 = 91_270_728;

    fn chr15_qualities_after(reach: i64, min_span: usize) -> (Vec<u8>, Option<BestShift>) {
        let mut qual = vec![35u8; CHR15_READ.len()];
        let cigar = [CigarOp::Match(CHR15_READ.len() as u32)];
        let best = cap_bases_explained_within(
            &cigar,
            CHR15_READ_START,
            CHR15_READ,
            &mut qual,
            CHR15_ARRAY,
            CHR15_ARRAY_START,
            SHIFT_PRIOR_PHRED,
            min_span,
            reach,
            &mut ShiftScratch::default(),
        );
        (qual, best)
    }

    fn chr15_quality_at(qual: &[u8], position: u64) -> u8 {
        qual[(position - CHR15_READ_START) as usize]
    }

    #[test]
    fn a_read_three_copies_off_is_explained_only_when_the_reach_covers_81_bases() {
        let false_snps = [91_270_816u64, 91_270_820, 91_270_826];
        // A copy a whole number of units along, past 60 bases, explains the three bases, so they
        // are capped near zero. (The copy three units along explains these three; the one five
        // units along explains the read's later bases too, and is the best.)
        let (qual, best) = chr15_qualities_after(500, 10);
        let best = best.expect("a shift within 500 bases explains the read's end");
        assert!(
            best.shift > MAX_SHIFT && best.shift % 27 == 0,
            "shift {}",
            best.shift
        );
        for p in false_snps {
            assert!(chr15_quality_at(&qual, p) <= 2, "base at {p} still counts");
        }
        // The part of the read before the array is not touched.
        assert!(qual[..80].iter().all(|&q| q == 35));
        // Within 60 bases no copy explains all three.
        let (qual, _) = chr15_qualities_after(MAX_SHIFT, MIN_SHIFTED_SPAN);
        assert!(
            false_snps.iter().any(|&p| chr15_quality_at(&qual, p) >= 20),
            "the 60-base reach already explained the read"
        );
    }

    #[test]
    fn a_read_that_matches_the_reference_is_left_alone() {
        let r = array_reference();
        let read = r[10..70].to_vec();
        let (qual, best) = run(&read, 11, &r, 40.0);
        assert!(best.is_none());
        assert!(qual.iter().all(|&q| q == 35));
    }

    #[test]
    fn a_read_end_placed_one_copy_off_has_the_other_copys_base_capped() {
        // The read comes from a haplotype with one copy fewer: its first 40 bases are reference
        // bases 10.. shifted by one copy (they read the array from copy 2 on), its last 20 the
        // right flank. Written without the gap, against reference bases from 10, its bases at
        // the odd copy's offset show the odd copy's neighbour.
        let r = array_reference();
        let array_start = 26;
        // Read: left flank 6 bases, then copies 1,2,odd,4 skipped... build as the reference with
        // copy 2 (the second unit) deleted, and align it from base 20 with no gap.
        let mut hap = r[..array_start + 10].to_vec();
        hap.extend_from_slice(&r[array_start + 20..]);
        let read = hap[20..20 + 60].to_vec();
        let (qual, best) = run(&read, 21, &r, 40.0);
        let best = best.expect("the deletion's footprint is found");
        assert_eq!(best.shift.abs(), 10);
        // Exactly the mismatching bases the shift explains are capped, no other base.
        let capped: Vec<usize> = (0..qual.len()).filter(|&i| qual[i] < 35).collect();
        assert!(!capped.is_empty());
        for &i in &capped {
            assert_ne!(
                read[i],
                r[20 + i],
                "a capped base was a mismatch as written"
            );
        }
    }

    /// **The check keeps what it overwrote**: each base it lowers is listed with the quality it
    /// had, in read order, and a read it leaves alone clears the list.
    #[test]
    fn the_bases_lowered_are_listed_with_the_quality_they_had() {
        // The read of `a_read_end_placed_one_copy_off_has_the_other_copys_base_capped`.
        let r = array_reference();
        let array_start = 26;
        let mut hap = r[..array_start + 10].to_vec();
        hap.extend_from_slice(&r[array_start + 20..]);
        let read = hap[20..20 + 60].to_vec();
        let mut qual: Vec<u8> = (0..read.len()).map(|at| 30 + (at % 7) as u8).collect();
        let stated = qual.clone();
        let cigar = [CigarOp::Match(read.len() as u32)];
        let mut scratch = ShiftScratch::default();
        let check = |read: &[u8], qual: &mut [u8], scratch: &mut ShiftScratch| {
            cap_bases_explained_within(
                &cigar,
                21,
                read,
                qual,
                &r,
                1,
                40.0,
                MIN_SHIFTED_SPAN,
                MAX_SHIFT,
                scratch,
            )
        };
        check(&read, &mut qual, &mut scratch).expect("the deletion's footprint is found");
        let changed: Vec<(usize, u8)> = (0..qual.len())
            .filter(|&at| qual[at] != stated[at])
            .map(|at| (at, stated[at]))
            .collect();
        assert!(!changed.is_empty());
        assert_eq!(scratch.lowered(), changed);
        // A read that matches the reference: nothing lowered, and nothing left from before.
        let clean = r[20..80].to_vec();
        let mut qual = vec![35u8; clean.len()];
        assert!(check(&clean, &mut qual, &mut scratch).is_none());
        assert!(scratch.lowered().is_empty());
    }

    #[test]
    fn a_real_snp_in_unique_sequence_is_left_alone() {
        let r = array_reference();
        let mut read = r[0..40].to_vec();
        read[5] = if read[5] == b'A' { b'C' } else { b'A' };
        let (qual, _) = run(&read, 1, &r, 40.0);
        assert_eq!(qual[5], 35);
    }

    #[test]
    fn a_higher_prior_caps_less() {
        let r = array_reference();
        let array_start = 26;
        let mut hap = r[..array_start + 10].to_vec();
        hap.extend_from_slice(&r[array_start + 20..]);
        // The read ends inside the array, so the shift explains only its two odd-copy bases.
        let read = hap[..58].to_vec();
        let (low, _) = run(&read, 1, &r, 20.0);
        let (high, _) = run(&read, 1, &r, 120.0);
        let min_low = *low.iter().min().unwrap();
        let min_high = *high.iter().min().unwrap();
        assert!(min_low < min_high, "{min_low} vs {min_high}");
    }

    /// A xorshift generator, so the random sequences are the same on every run.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0 >> 33
        }

        fn base(&mut self) -> u8 {
            b"ACGT"[(self.next() & 3) as usize]
        }
    }

    fn other(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    /// Run the check on a read aligned without gaps from 0-based `start` of `reference`, at the
    /// 60-base reach ([`MAX_SHIFT`]) with `min_span`; how many of the bases `at` were capped.
    fn capped_among(
        reference: &[u8],
        start: usize,
        read: &[u8],
        min_span: usize,
        at: &[usize],
    ) -> usize {
        capped_among_within(reference, start, read, MAX_SHIFT, min_span, at)
    }

    /// [`capped_among`] at a reach of `reach`, the window that reach either side of the read as
    /// the caller hands it over. The reach is named, not read from `PVC_SHIFT_REACH`, so a
    /// switch left set in the environment does not change what a test checks.
    fn capped_among_within(
        reference: &[u8],
        start: usize,
        read: &[u8],
        reach: i64,
        min_span: usize,
        at: &[usize],
    ) -> usize {
        let mut qual = vec![35u8; read.len()];
        let mut scratch = ShiftScratch::default();
        let wstart = start.saturating_sub(reach as usize);
        let wend = (start + read.len() + reach as usize).min(reference.len());
        cap_bases_explained_within(
            &[CigarOp::Match(read.len() as u32)],
            (start + 1) as u64,
            read,
            &mut qual,
            &reference[wstart..wend],
            (wstart + 1) as u64,
            SHIFT_PRIOR_PHRED,
            min_span,
            reach,
            &mut scratch,
        );
        at.iter().filter(|&&i| qual[i] < 35).count()
    }

    /// 4,000 reads of 150 bases from random sequence, each with a true SNP `offset` bases from
    /// one of its ends (alternately the first and the last): how many SNP bases are capped at
    /// the 60-base reach.
    fn true_snps_capped_in_random_sequence(offset: usize, min_span: usize) -> usize {
        true_snps_capped_within(MAX_SHIFT, offset, min_span)
    }

    /// [`true_snps_capped_in_random_sequence`] at a reach of `reach`.
    fn true_snps_capped_within(reach: i64, offset: usize, min_span: usize) -> usize {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        let reference: Vec<u8> = (0..400_000).map(|_| rng.base()).collect();
        let len = 150;
        (0..4000usize)
            .map(|t| {
                let start = 100 + t * 97;
                let mut read = reference[start..start + len].to_vec();
                let at = if t % 2 == 0 { offset } else { len - 1 - offset };
                read[at] = other(read[at]);
                capped_among_within(&reference, start, &read, reach, min_span, &[at])
            })
            .sum()
    }

    #[test]
    fn at_the_default_reach_a_true_snp_on_a_read_end_is_capped_about_once_in_a_thousand() {
        // 2 · 500 · 4^-10 is 1 in 1,000: 4 of 4,000 reads. Measured 3, 2 and 5.
        for offset in [0, 1, 3] {
            let capped = true_snps_capped_within(DEFAULT_REACH, offset, DEFAULT_MIN_SHIFTED_SPAN);
            assert!(capped <= 12, "offset {offset}: {capped} of 4000 capped");
        }
        assert_eq!(
            true_snps_capped_within(DEFAULT_REACH, 75, DEFAULT_MIN_SHIFTED_SPAN),
            0
        );
        // The eight bases of the 60-base reach are too few at 500: 2 · 500 · 4^-8 is 15 in
        // 1,000. Measured 55 of 4,000, which is why the floor rose with the reach.
        let with_eight = true_snps_capped_within(DEFAULT_REACH, 0, MIN_SHIFTED_SPAN);
        assert!(with_eight > 25, "{with_eight} of 4000 capped");
    }

    #[test]
    fn at_the_default_reach_a_read_end_a_copy_off_is_still_capped() {
        // The reads of `read_ends_a_copy_off_in_arrays_…`, at the pair the caller ships with:
        // the longer reach and the higher floor together lose few of them.
        for over in [2, 8] {
            let (any_span, n) = shifted_read_ends_capped_within(MAX_SHIFT, over, 1, 500);
            let (at_defaults, _) =
                shifted_read_ends_capped_within(DEFAULT_REACH, over, DEFAULT_MIN_SHIFTED_SPAN, 500);
            assert!(any_span * 10 >= n * 8, "over {over}: {any_span} of {n}");
            assert!(
                at_defaults * 10 >= any_span * 8,
                "over {over}: {at_defaults} at the defaults against {any_span} with no floor"
            );
        }
    }

    #[test]
    fn a_true_snp_on_a_read_end_in_sequence_without_repeats_is_almost_never_capped() {
        // With a shifted part of one base allowed, the SNP base alone is a part that some shift
        // explains (one shift in four puts the same base there) and, its neighbours fitting the
        // pre-test, it was capped in 457 of 4,000 reads; on the second base 134.
        assert!(true_snps_capped_in_random_sequence(0, 1) > 300);
        // A part of MIN_SHIFTED_SPAN bases matches a copy within reach by chance with
        // probability about 2·MAX_SHIFT·4^-span.
        for offset in [0, 1, 2, 3] {
            let capped = true_snps_capped_in_random_sequence(offset, MIN_SHIFTED_SPAN);
            assert!(capped <= 12, "offset {offset}: {capped} of 4000 capped");
        }
        assert_eq!(true_snps_capped_in_random_sequence(75, MIN_SHIFTED_SPAN), 0);
    }

    /// An array of `copies` copies of a random `period`-base unit, one copy (not the first)
    /// differing at one base, between random flanks of 200; the haplotype lacks the first copy.
    /// Returns the reference, the haplotype and the odd base's index in the haplotype.
    fn array_missing_a_copy(
        rng: &mut Rng,
        period: usize,
        copies: usize,
    ) -> (Vec<u8>, Vec<u8>, usize) {
        let unit: Vec<u8> = (0..period).map(|_| rng.base()).collect();
        let odd_copy = 1 + (rng.next() as usize % (copies - 1));
        let odd_at = rng.next() as usize % period;
        let left: Vec<u8> = (0..200).map(|_| rng.base()).collect();
        let mut reference = left.clone();
        for k in 0..copies {
            let mut u = unit.clone();
            if k == odd_copy {
                u[odd_at] = other(u[odd_at]);
            }
            reference.extend(u);
        }
        reference.extend((0..200).map(|_| rng.base()));
        let mut hap = left;
        hap.extend_from_slice(&reference[200 + period..]);
        (reference, hap, 200 + (odd_copy - 1) * period + odd_at)
    }

    #[test]
    fn a_read_ending_on_the_other_copys_base_is_still_capped() {
        // The read ends exactly on the base where the copy it reads differs from the copy it is
        // written against; the shifted part runs back through the array, which fits the shifted
        // reference everywhere, so it spans many bases though the read reaches only one base past
        // the difference.
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let (reference, hap, odd) = array_missing_a_copy(&mut rng, 10, 6);
        assert!(
            odd - 200 >= MIN_SHIFTED_SPAN,
            "the odd base lies past the array's first bases"
        );
        let start = odd + 1 - 120;
        let read = &hap[start..=odd];
        let all: Vec<usize> = (0..read.len()).collect();
        assert!(capped_among(&reference, start, read, MIN_SHIFTED_SPAN, &all) > 0);
        assert_eq!(
            capped_among(&reference, start, read, MIN_SHIFTED_SPAN, &[read.len() - 1]),
            1
        );
    }

    /// Reads of 150 bases from `array_missing_a_copy` (period 2 to 30, 3 to 8 copies), written
    /// without the gap, each ending `over` bases past the odd base: how many of `trials` have
    /// a base capped at the 60-base reach.
    fn shifted_read_ends_capped(over: usize, min_span: usize, trials: usize) -> (usize, usize) {
        shifted_read_ends_capped_within(MAX_SHIFT, over, min_span, trials)
    }

    /// [`shifted_read_ends_capped`] at a reach of `reach`.
    fn shifted_read_ends_capped_within(
        reach: i64,
        over: usize,
        min_span: usize,
        trials: usize,
    ) -> (usize, usize) {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let (mut capped, mut n) = (0, 0);
        for _ in 0..trials {
            let period = 2 + (rng.next() % 29) as usize;
            let copies = 3 + (rng.next() % 6) as usize;
            let (reference, hap, odd) = array_missing_a_copy(&mut rng, period, copies);
            let end = odd + 1 + over;
            if end > hap.len() || end < 150 {
                continue;
            }
            let start = end - 150;
            let all: Vec<usize> = (0..150).collect();
            n += 1;
            if capped_among_within(&reference, start, &hap[start..end], reach, min_span, &all) > 0 {
                capped += 1;
            }
        }
        (capped, n)
    }

    #[test]
    fn read_ends_a_copy_off_in_arrays_are_capped_nearly_as_often_as_with_any_span() {
        for over in [0, 1, 2, 4] {
            let (any_span, n) = shifted_read_ends_capped(over, 1, 500);
            let (spanned, _) = shifted_read_ends_capped(over, MIN_SHIFTED_SPAN, 500);
            assert!(any_span > n * 8 / 10, "over {over}: {any_span} of {n}");
            assert!(
                spanned * 100 >= any_span * 90,
                "over {over}: {spanned} against {any_span} of {n}"
            );
        }
    }

    /// The tables in `doc/devel/reports/implementations/shiftcheck_ends_2026-12-05.md`, §2:
    /// `cargo test --lib read::shift_check::tests::span_tables -- --ignored --nocapture`.
    #[test]
    #[ignore = "prints a measurement table"]
    fn span_tables() {
        let spans = [1usize, 2, 3, 4, 5, 6, 7, 8, 10, 12];
        println!("true SNP capped, of 4000 reads in random sequence, by offset from the read end");
        for offset in [0usize, 1, 2, 3, 5, 8, 75] {
            let row: Vec<String> = spans
                .iter()
                .map(|&s| format!("s{s}={}", true_snps_capped_in_random_sequence(offset, s)))
                .collect();
            println!("offset {offset:2}: {}", row.join(" "));
        }
        println!("read end a copy off in an array, reads with a base capped");
        for over in [0usize, 1, 2, 4, 8, 16] {
            let row: Vec<String> = spans
                .iter()
                .map(|&s| {
                    let (c, n) = shifted_read_ends_capped(over, s, 2000);
                    format!("s{s}={c}/{n}")
                })
                .collect();
            println!("over {over:2}: {}", row.join(" "));
        }
    }

    /// [`cap_bases_explained_within`] as it stood until 2026-12-23, its cheap test run shift by
    /// shift with the mismatches inside: what the faster order has to reproduce, bit for bit.
    #[allow(clippy::too_many_arguments)]
    fn cap_bases_shift_by_shift(
        cigar: &[CigarOp],
        read_pos: u64,
        seq: &[u8],
        qual: &mut [u8],
        window: &[u8],
        window_start: u64,
        prior_phred: f64,
        min_span: usize,
        reach: i64,
    ) -> Option<BestShift> {
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut q = 0usize;
        let mut r = read_pos;
        for op in cigar {
            match *op {
                CigarOp::Match(l) | CigarOp::SeqMatch(l) | CigarOp::SeqMismatch(l) => {
                    for i in 0..l as usize {
                        let rp = r + i as u64;
                        if rp >= window_start {
                            pairs.push((q + i, (rp - window_start) as usize));
                        }
                    }
                    q += l as usize;
                    r += u64::from(l);
                }
                CigarOp::Insertion(l) | CigarOp::SoftClip(l) => q += l as usize,
                CigarOp::Deletion(l) | CigarOp::Skip(l) => r += u64::from(l),
                CigarOp::HardClip(_) | CigarOp::Padding(_) => {}
            }
        }
        if pairs.is_empty() {
            return None;
        }
        let counted = |qi: usize| qual.get(qi).is_some_and(|&b| b >= MIN_COUNTED_QUALITY);
        let mismatch = |qi: usize, ri: usize| -> bool {
            let b = seq[qi];
            let rb = window[ri];
            b != rb && b != b'N' && rb != b'N'
        };
        if !pairs
            .iter()
            .any(|&(qi, ri)| counted(qi) && ri < window.len() && mismatch(qi, ri))
        {
            return None;
        }
        let n = pairs.len();
        let mismatches: Vec<usize> = (0..n)
            .filter(|&j| {
                counted(pairs[j].0) && pairs[j].1 < window.len() && mismatch(pairs[j].0, pairs[j].1)
            })
            .collect();
        let mut best: Option<BestShift> = None;
        let mut dw: Vec<f64> = Vec::new();
        for d in (-reach..=reach).filter(|d| *d != 0) {
            let first = pairs[0].1 as i64 + d;
            let last = pairs[n - 1].1 as i64 + d;
            if first < 0 || last >= window.len() as i64 || pairs[n - 1].1 >= window.len() {
                continue;
            }
            // **A cheap test first**: a shift can only pay where it turns some mismatch into a match
            // and the read around that mismatch still fits the shifted reference — at most
            // [`LOCAL_MISFITS`] other misfits within [`LOCAL_REACH`] aligned bases. Most shifts fail
            // it at once, and the full pass below runs only for the rest.
            let fits_somewhere = mismatches.iter().any(|&j| {
                let (qi, ri) = pairs[j];
                if mismatch(qi, (ri as i64 + d) as usize) {
                    return false;
                }
                let lo = j.saturating_sub(LOCAL_REACH);
                let hi = (j + LOCAL_REACH + 1).min(n);
                // At most `LOCAL_MISFITS` misfits: no misfit past that many. Counting stops at the
                // first one past it, which in sequence that does not fit comes within a few bases.
                (lo..hi)
                    .filter(|&k| {
                        let (qk, rk) = pairs[k];
                        counted(qk) && mismatch(qk, (rk as i64 + d) as usize)
                    })
                    .nth(LOCAL_MISFITS)
                    .is_none()
            });
            if !fits_somewhere {
                continue;
            }
            dw.clear();
            let mut any_saved = false;
            for &(qi, ri) in pairs.iter() {
                if !counted(qi) {
                    dw.push(0.0);
                    continue;
                }
                let now = mismatch(qi, ri);
                let then = mismatch(qi, (ri as i64 + d) as usize);
                let w = f64::from(qual[qi]) + SPREAD_PHRED;
                dw.push(match (now, then) {
                    (true, false) => {
                        any_saved = true;
                        w
                    }
                    (false, true) => -w,
                    _ => 0.0,
                });
            }
            if !any_saved {
                continue;
            }
            // Prefix shifted: bases 0..=k, at least `min_span` of them.
            let mut cum = 0.0;
            for (k, w) in dw.iter().enumerate() {
                cum += w;
                if k + 1 >= min_span && best.is_none_or(|b| cum > b.gain_phred) {
                    best = Some(BestShift {
                        gain_phred: cum,
                        shift: d,
                        from: 0,
                        to: k + 1,
                    });
                }
            }
            // Suffix shifted: bases k..n, at least `min_span` of them.
            let mut cum = 0.0;
            for k in (0..n).rev() {
                cum += dw[k];
                if n - k >= min_span && best.is_none_or(|b| cum > b.gain_phred) {
                    best = Some(BestShift {
                        gain_phred: cum,
                        shift: d,
                        from: k,
                        to: n,
                    });
                }
            }
        }
        let best = best.filter(|b| b.gain_phred > 0.0)?;
        // p = LR·π / (1 + LR·π); the cap is −10 log10 p.
        let x = (best.gain_phred - prior_phred) / 10.0; // log10(LR·π)
        let cap_phred = 10.0 * crate::float::log10(1.0 + crate::float::powf(10.0, -x));
        let cap = cap_phred.round().clamp(0.0, 93.0) as u8;
        let mut changed = false;
        for &(qi, ri) in &pairs[best.from..best.to] {
            let shifted = (ri as i64 + best.shift) as usize;
            let is_counted = qual.get(qi).is_some_and(|&b| b >= MIN_COUNTED_QUALITY);
            if is_counted && mismatch(qi, ri) && !mismatch(qi, shifted) && qual[qi] > cap {
                qual[qi] = cap;
                changed = true;
            }
        }
        changed.then_some(best)
    }

    #[test]
    fn the_cheap_test_mismatch_by_mismatch_gives_what_shift_by_shift_gave() {
        use CigarOp::{Deletion, Insertion, Match, SoftClip};
        // A reference of random stretches and tandem arrays (units of 1 to 40 bases, some
        // copies differing at a base), with a few `N`.
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let mut reference = Vec::new();
        while reference.len() < 20_000 {
            for _ in 0..50 + rng.next() % 200 {
                reference.push(rng.base());
            }
            let period = 1 + (rng.next() % 40) as usize;
            let unit: Vec<u8> = (0..period).map(|_| rng.base()).collect();
            for _ in 0..2 + rng.next() % 12 {
                let mut copy = unit.clone();
                if rng.next().is_multiple_of(3) {
                    let i = rng.next() as usize % period;
                    copy[i] = other(copy[i]);
                }
                reference.extend(copy);
            }
        }
        for _ in 0..40 {
            let i = rng.next() as usize % reference.len();
            reference[i] = b'N';
        }
        let mut reads_capped = 0;
        for _ in 0..3000 {
            // A read that lacks up to 44 reference bases somewhere along it, written without
            // the gap, with errors, `N`s and bases of low quality.
            let len = 40 + (rng.next() % 120) as usize;
            let start = rng.next() as usize % (reference.len() - len - 60);
            let gap = (rng.next() % 45) as usize;
            let cut = rng.next() as usize % len;
            let mut read = reference[start..start + cut].to_vec();
            read.extend_from_slice(&reference[start + cut + gap..start + len + gap]);
            for b in &mut read {
                if rng.next().is_multiple_of(50) {
                    *b = other(*b);
                }
                if rng.next().is_multiple_of(200) {
                    *b = b'N';
                }
            }
            let qual: Vec<u8> = (0..len)
                .map(|_| match rng.next() % 10 {
                    0 => 5,
                    1 => 12,
                    2 => 2 + (rng.next() % 98) as u8,
                    _ => 35,
                })
                .collect();
            let prior =
                [SHIFT_PRIOR_PHRED, SHIFT_PRIOR_PHRED, 0.0, 30.0, 110.0][rng.next() as usize % 5];
            let aligned = len as u32;
            let cigar = match rng.next() % 4 {
                0 => vec![Match(aligned)],
                1 => vec![SoftClip(5), Match(aligned - 5)],
                2 => vec![Match(20), Insertion(3), Match(aligned - 23)],
                _ => vec![Match(20), Deletion(4), Match(aligned - 20)],
            };
            for (reach, min_span) in [(60_i64, 8_usize), (500, 10), (7, 1)] {
                // The window the caller hands over: the reach either side, cut at the
                // reference's two ends.
                let window_start = start.saturating_sub(reach as usize);
                let window_end = (start + len + 4 + reach as usize).min(reference.len());
                let window = &reference[window_start..window_end];
                let mut scratch = ShiftScratch::default();
                let mut now = qual.clone();
                let best_now = cap_bases_explained_within(
                    &cigar,
                    (start + 1) as u64,
                    &read,
                    &mut now,
                    window,
                    (window_start + 1) as u64,
                    prior,
                    min_span,
                    reach,
                    &mut scratch,
                );
                let mut before = qual.clone();
                let best_before = cap_bases_shift_by_shift(
                    &cigar,
                    (start + 1) as u64,
                    &read,
                    &mut before,
                    window,
                    (window_start + 1) as u64,
                    prior,
                    min_span,
                    reach,
                );
                assert_eq!(
                    best_now, best_before,
                    "read at {start}, reach {reach}, {cigar:?}"
                );
                assert_eq!(now, before, "read at {start}, reach {reach}, {cigar:?}");
                reads_capped += usize::from(now != qual);
            }
        }
        // The comparison is of reads the check acts on, not of reads it leaves alone.
        assert!(reads_capped > 1000, "{reads_capped} reads capped");
    }

    #[test]
    fn a_mistyped_switch_is_an_error_not_the_default() {
        // Unset, or set to nothing: the defaults.
        assert_eq!(shift_prior_of(None), Ok(Some(SHIFT_PRIOR_PHRED)));
        assert_eq!(shift_prior_of(Some("")), Ok(Some(SHIFT_PRIOR_PHRED)));
        assert_eq!(shift_prior_of(Some("off")), Ok(None));
        assert_eq!(shift_prior_of(Some("69")), Ok(Some(69.0)));
        // `6O`, with the letter O, ran with the check off; so did `OFF`, by the same route.
        for mistyped in ["6O", "OFF", "-1", "inf", "NaN"] {
            let message = shift_prior_of(Some(mistyped)).expect_err(mistyped);
            assert!(message.contains(mistyped), "{message}");
        }
        let reach = |value| whole_number_switch("PVC_SHIFT_REACH", value, LARGEST_REACH, 500);
        assert_eq!(reach(None), Ok(500));
        assert_eq!(reach(Some("60")), Ok(60));
        assert_eq!(reach(Some("2000")), Ok(2000));
        // Each of these ran at the default reach.
        for mistyped in ["5000", "0", "-60", "60.0", "sixty"] {
            let message = reach(Some(mistyped)).expect_err(mistyped);
            assert!(message.contains("PVC_SHIFT_REACH"), "{message}");
        }
    }

    // Tests added by the review of the tests of 2026-12-25: each fails under one deliberate
    // wrong change to the check that no test noticed
    // (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`).

    /// **The largest number a switch may name is taken, and the next one is refused**, as is
    /// the smallest, 1.
    #[test]
    fn a_switch_takes_the_largest_number_it_may_name_and_not_the_next() {
        let reach = |value| whole_number_switch("PVC_SHIFT_REACH", Some(value), LARGEST_REACH, 500);
        assert_eq!(reach("1"), Ok(1));
        assert_eq!(reach("2000"), Ok(LARGEST_REACH));
        assert!(reach("2001").is_err());
        let span = |value| {
            whole_number_switch(
                "PVC_SHIFT_MIN_SPAN",
                Some(value),
                LARGEST_MIN_SHIFTED_SPAN,
                10,
            )
        };
        assert_eq!(span("50"), Ok(LARGEST_MIN_SHIFTED_SPAN));
        assert!(span("51").is_err());
    }

    /// **With neither switch set the check runs at [`DEFAULT_REACH`] and
    /// [`DEFAULT_MIN_SHIFTED_SPAN`]**, and the entry the caller uses tries shifts that far: the
    /// chr15 read, whose end fits only 81 bases or more along, is explained through it.
    ///
    /// Each half is skipped in a process that sets the switch it is about: the switches are read
    /// once a process, so a test cannot set them.
    #[test]
    fn with_no_switch_set_the_check_runs_at_its_default_reach_and_span() {
        let reach_is_set = std::env::var("PVC_SHIFT_REACH").is_ok_and(|value| !value.is_empty());
        let span_is_set = std::env::var("PVC_SHIFT_MIN_SPAN").is_ok_and(|value| !value.is_empty());
        if !reach_is_set {
            assert_eq!(max_shift(), DEFAULT_REACH);
        }
        if !span_is_set {
            assert_eq!(min_shifted_span(), DEFAULT_MIN_SHIFTED_SPAN);
        }
        if max_shift() >= 135 {
            let mut qual = vec![35u8; CHR15_READ.len()];
            let best = cap_shift_explained_bases(
                &[CigarOp::Match(CHR15_READ.len() as u32)],
                CHR15_READ_START,
                CHR15_READ,
                &mut qual,
                CHR15_ARRAY,
                CHR15_ARRAY_START,
                SHIFT_PRIOR_PHRED,
                10,
                &mut ShiftScratch::default(),
            )
            .expect("a shift within the reach in force explains the read's end");
            assert!(best.shift > MAX_SHIFT, "shift {}", best.shift);
            for position in [91_270_816u64, 91_270_820, 91_270_826] {
                assert!(chr15_quality_at(&qual, position) <= 2, "base at {position}");
            }
        }
    }

    /// A reference that begins with a tandem array of four 10-base copies, the first of which
    /// differs from the others at its first base, and the 20-base read of a chromosome without
    /// that first copy, written from the reference's first base on with no gap: its first base
    /// shows the second copy's `A` where the reference has `C`, and nothing else differs.
    fn a_read_a_copy_off_at_the_first_base_of_the_reference() -> (Vec<u8>, Vec<u8>) {
        let mut reference = b"CCGTTGCAAC".to_vec();
        for _ in 0..3 {
            reference.extend_from_slice(b"ACGTTGCAAC");
        }
        reference.extend_from_slice(b"TGGCATCCGATTGCATGGACTTCAGC");
        (reference, b"ACGTTGCAACACGTTGCAAC".to_vec())
    }

    /// **A read that begins on the first base of the reference window has that base checked
    /// like any other**: the window begins with the contig where the read lies within the reach
    /// of the contig's start.
    #[test]
    fn the_first_base_of_the_window_is_checked() {
        let (reference, read) = a_read_a_copy_off_at_the_first_base_of_the_reference();
        let (qual, best) = run(&read, 1, &reference, 20.0);
        let best = best.expect("the copy one unit along explains the first base");
        assert_eq!(best.shift % 10, 0, "shift {}", best.shift);
        assert!(qual[0] <= 1, "quality {}", qual[0]);
        assert!(qual[1..].iter().all(|&quality| quality == 35));
    }

    /// **A base of quality [`MIN_COUNTED_QUALITY`] counts**, and one of a quality below it
    /// does not: the same read, a copy off at its first base, is lowered there at quality 10
    /// and left alone at quality 9.
    #[test]
    fn a_base_of_quality_ten_counts_and_one_of_nine_does_not() {
        let (reference, read) = a_read_a_copy_off_at_the_first_base_of_the_reference();
        let checked_at = |quality: u8| {
            let mut qual = vec![quality; read.len()];
            let best = cap_bases_explained_within(
                &[CigarOp::Match(read.len() as u32)],
                1,
                &read,
                &mut qual,
                &reference,
                1,
                0.0,
                MIN_SHIFTED_SPAN,
                MAX_SHIFT,
                &mut ShiftScratch::default(),
            );
            (qual[0], best.is_some())
        };
        // One mismatch explained, against a prior of 0: 10 + 4.77 Phred of evidence, so the
        // shift is 30 times as likely as not, and the cap is 10 log10(1 + 1/30) = 0.14.
        assert_eq!(checked_at(MIN_COUNTED_QUALITY), (0, true));
        assert_eq!(checked_at(MIN_COUNTED_QUALITY - 1), (9, false));
    }

    /// **A shift that explains one mismatch and makes another, of the same quality, gains
    /// nothing and lowers nothing.** The read lies in an array of 10-base copies; its first
    /// base differs from the reference and matches one copy to the left, and its third base
    /// matches the reference and differs one copy to the left. Every part of the read of eight
    /// bases or more that holds the first base holds the third, so no part gains.
    #[test]
    fn a_shift_that_makes_as_many_mismatches_as_it_explains_lowers_nothing() {
        let mut reference = b"GATTACAGGCTTAGCCATGAGTCCTA".to_vec();
        for _ in 0..6 {
            reference.extend_from_slice(b"ACGTTGCAAC");
        }
        reference.extend_from_slice(b"TGGCATCCGATTGCATGGACTTCAGC");
        // The read is the third to fifth copies, 0-based bases 46..76, with `T` for its first
        // base. One copy to the left (0-based 36..) the reference is made to have that `T`,
        // and a `C` where the read's third base is `G`.
        let mut read = reference[46..76].to_vec();
        assert_eq!((read[0], read[2]), (b'A', b'G'));
        read[0] = b'T';
        reference[36] = b'T';
        reference[38] = b'C';
        let (qual, best) = run(&read, 47, &reference, 20.0);
        assert_eq!(best, None);
        assert!(qual.iter().all(|&quality| quality == 35), "{qual:?}");
        // Without the mismatch it makes, the same shift explains the first base and lowers it.
        reference[38] = b'G';
        let (qual, best) = run(&read, 47, &reference, 20.0);
        assert_eq!(best.map(|best| best.shift), Some(-10));
        assert!(qual[0] < 35);
    }

    /// **[`ShiftScratch::forget_lowered`] empties the list of lowered bases**: the next read,
    /// one the check is not run on, must not be given back qualities another read lost.
    #[test]
    fn forgetting_empties_the_list_of_lowered_bases() {
        let (reference, read) = a_read_a_copy_off_at_the_first_base_of_the_reference();
        let mut qual = vec![35u8; read.len()];
        let mut scratch = ShiftScratch::default();
        cap_bases_explained_within(
            &[CigarOp::Match(read.len() as u32)],
            1,
            &read,
            &mut qual,
            &reference,
            1,
            20.0,
            MIN_SHIFTED_SPAN,
            MAX_SHIFT,
            &mut scratch,
        )
        .expect("the first base is lowered");
        assert_eq!(scratch.lowered(), [(0, 35)]);
        scratch.forget_lowered();
        assert!(scratch.lowered().is_empty());
    }
}
