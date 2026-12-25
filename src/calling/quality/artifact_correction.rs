//! **How much of a site's confidence the *shape* of its variant reads does not support.**
//!
//! The site quality beside this ([`score_uncorrected_site_quality`](super::score_uncorrected_site_quality))
//! asks how unlikely it is that nobody in the cohort carries a non-reference allele, and it
//! answers from the *amount* of variant evidence. That is right at a real site and wrong at an
//! artifact — reads mapped in from a paralogous copy, or a recurrent context error, recur at a
//! steady fraction of the depth, so their number grows with coverage and **the caller gets more
//! confident about a false site the deeper it is sequenced**. Measured on GIAB HG002 by the
//! shipping caller in June 2026: the median quality of its false-positive SNPs went 1 → 3 → 150
//! from 5× to 301×, while freebayes held its own near zero at every depth
//! (`doc/devel/ng/spec/calling_quality.md` §6.1).
//!
//! **The fix is to judge the shape rather than the amount**, because shape is the thing that gets
//! *clearer* with depth at an artifact. Three tests, each a Phred subtracted from the site quality,
//! summed as independent evidence that the site is an artifact (§6.2):
//!
//! - **allele balance** — does the variant-read fraction match what the *called genotypes* imply?
//! - **strand and read position** — are the variant reads a fair sample of the site's reads, or do
//!   they pile on one strand or at one end?
//! - **low base quality** — do the variant reads carry more low base qualities than the reference
//!   reads beside them (`doc/devel/ng/spec/low_base_quality.md`)?
//!
//! # What is here, and what is not
//!
//! Everything in this module is a function of the pooled counts
//! ([`ArtifactTestCounts`]) the worker gathered while the evidence and
//! the genotypes were both in hand. **The stage that calls them is not here.** Which stage runs
//! the correction, the in-place overwrite of the called locus's one quality field, and the
//! emission threshold that reads it all belong to the output stream's own document (§3.4), which
//! is unwritten. This module supplies the arithmetic and nothing else.

use crate::calling::quality::ArtifactTestCounts;
use crate::float;
use crate::genetics::{lgamma, regularised_incomplete_beta};
use crate::types::Phred;

/// **How much the site quality each artifact test took away.**
///
/// Recorded beside the corrected quality so the uncorrected one stays recoverable as their sum,
/// **without a second quality field for anything to read by mistake** (§3.5). That distinction
/// is not fussiness: between the correction shipping and its repair, production compared the
/// *uncorrected* number against its emission threshold while writing the *corrected* one into the
/// file, so sites were emitted `PASS` carrying a `QUAL` of 0 — 40 false positives at 30× on GIAB
/// HG002 and 64 at 50×, taken to 14 and 14 by routing both through one function.
///
/// **The sum is not always the baseline**, and the exception is the uninteresting one: where the
/// two penalties exceed the quality they are taken from, the corrected value floors at zero and
/// the arithmetic above the floor is lost. A site whose penalties exceed its baseline is one no
/// threshold would keep, so what is unrecoverable is exactly what nobody needs.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct ArtifactPenalties {
    /// What the observed split between reference and alternative reads costs, against the
    /// split the called genotypes lead you to expect.
    pub allele_balance: Phred,
    /// What the alternative reads' strand and within-read placement cost, against the
    /// reference reads' own at the same site. The larger of the two, scaled by
    /// [`BIAS_RAMP_NO_POWER_BELOW`] / [`BIAS_RAMP_FULL_POWER_AT`].
    pub strand_and_read_position: Phred,
    /// What the alternative reads' share of low base qualities costs, against the reference
    /// reads' own at the same site ([`low_base_quality_penalty`]). `None` when the run did not
    /// ask for the test (`--low-base-quality-weight` zero), so a run without it writes what it
    /// wrote before the test existed.
    pub low_base_quality: Option<Phred>,
}

/// **The alternative-read count at or below which the strand and read-position test is charged
/// nothing**, with [`BIAS_RAMP_FULL_POWER_AT`] the count at which it is charged in full and a
/// linear ramp between.
///
/// **The test has no power at two or three variant reads.** Three reads land on one strand by
/// chance often enough that the test called genuine low-coverage heterozygotes biased and charged
/// them a flat 10–17 Phred — harmless where the baseline is in the hundreds, lethal at 5×. Adding
/// this ramp restored GIAB recall (5×: 0.640 → 0.706; 10×: 0.885 → 0.913) while holding the
/// medium-depth false-positive floor at 14 rather than the 28 and 43 that simply removing the test
/// gives (§6.2).
///
/// **Soft, and read off one sample's distributions.** The endpoints come from the GIAB HG002
/// alternative-read distributions in June 2026 — killed real heterozygotes carried 2–3 variant
/// reads, medium-depth artifacts 5 or more — at **one human sample**. Whether they hold on a
/// cohort at three reads a position is spec §13's Q1, open: a cohort's *pooled* variant-read count
/// crosses seven for reasons that have nothing to do with one sample's power. The ruling is to
/// port them unchanged and measure before moving anything.
///
/// **A typed constant and not production's `PVC_BIAS_RAMP` environment variable.** This repository
/// configures with types, and an environment variable that silently changes a published quality is
/// the shape §3.5 exists to prevent.
pub const BIAS_RAMP_NO_POWER_BELOW: f64 = 3.0;

/// The alternative-read count at which the strand and read-position test is charged in full —
/// see [`BIAS_RAMP_NO_POWER_BELOW`], which carries the provenance of both.
pub const BIAS_RAMP_FULL_POWER_AT: f64 = 7.0;

/// **The allele-balance test is skipped where the called genotypes expect this share of the
/// reads or more to carry the alternative.**
///
/// A homozygous-variant sample's handful of reference reads is sequencing error; a binomial
/// against a probability near one reads that as a deficit and charges for it. Inherited from
/// production, which applies the same guard at the same value (§6.2).
pub const ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE: f64 = 0.9;

/// **The allele-balance test charges nothing where the cohort shows the alternative in this many
/// fragments or fewer** (and at least [`ALLELE_BALANCE_STEP_FEWEST_FRAGMENTS`]), counted over every
/// sample the locus was called on ([`ArtifactTestCounts::alternative_fragments`]), and no carrier
/// is called homozygous. A step, not the strand test's ramp. [`allele_balance_step_applies`] holds
/// the rule; this is the threshold.
///
/// **Why.** The test is a p-value: it charges how improbable the split is for the called
/// genotypes, and never asks whether an artifact would explain it better. Beside two variant
/// reads it grows with the reference reads — 3.4 Phred at 5, 7.5 at 7, 11.8 at 9, 16.5 at 11 —
/// and a true heterozygote at 9 reads shows two or fewer variant reads 9 times in 100 by chance.
/// With the fitted base-quality multiplier those heterozygotes reach QUAL 3–18 before the
/// penalties, so the penalty removes them: about 24,500 on HG002 at 10×
/// (`doc/devel/reports/dv_gap_snp_breakdown_10x_2026-12-06.md` §4.3), and on chromosome 20 at 10×
/// counting fragments the step adds 492 correct calls for 48 false ones
/// (`doc/devel/reports/ab_step_2026-12-06.md`).
///
/// **A step and not a ramp to 7**, because the ramp is harmful at 30×: there it adds at most 61
/// true calls against 354 false ones on chromosome 20, nearly all at 4–6 variant reads.
///
/// **Over the cohort, not per sample**, so that an artifact recurring at one or two reads in each
/// of many samples still faces the full test: its pooled count is far above three. In a cohort
/// the step therefore reaches only sites where the whole cohort shows three variant reads or
/// fewer — a singleton heterozygote at low depth.
pub const ALLELE_BALANCE_NO_POWER_AT_OR_BELOW: f64 = 3.0;

/// **The fewest variant fragments the allele-balance step exempts**: below two, the variant rests on
/// one molecule and the test charges as it always did ([`allele_balance_step_applies`]).
pub const ALLELE_BALANCE_STEP_FEWEST_FRAGMENTS: f64 = 2.0;

/// **The ramp runs upward, and it is the compiler that says so rather than a test.** A
/// transposition would charge the full penalty at three alternative reads and nothing at seven —
/// the failure the ramp was added to prevent, in reverse — and it is a property of two literals,
/// so it can be settled where they are written instead of at run time.
const _: () = assert!(
    BIAS_RAMP_NO_POWER_BELOW >= 0.0 && BIAS_RAMP_NO_POWER_BELOW < BIAS_RAMP_FULL_POWER_AT,
    "the strand-bias ramp charges nothing below BIAS_RAMP_NO_POWER_BELOW alternative reads and \
     in full at BIAS_RAMP_FULL_POWER_AT, so the first must be the smaller and neither can be a \
     negative count of reads"
);

/// **The allele-balance guard is a share of reads**, so it lives strictly inside `(0, 1)`: at
/// zero the test would never run and at one it would never be skipped, and both are values a
/// typo reaches.
const _: () = assert!(
    ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE > 0.0 && ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE < 1.0,
    "ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE is an expected alternative-read share, so it lies \
     strictly between zero and one"
);

// ---------------------------------------------------------------------------------------
// The two-sided binomial tail — what both artifact tests charge with
// ---------------------------------------------------------------------------------------

/// **How surprising is it that only `observed` of `total` reads did the thing, when `expected`
/// of them should have?** — as a Phred, and never below zero.
///
/// This is what both artifact tests are: the allele-balance one asks it of the alternative
/// reads against the split the called genotypes imply, and the strand one asks it of the
/// alternative reads' forward-strand and placed-left counts against the reference reads' own
/// (§6.2). Everything else those two tests do is choosing which numbers to pass in.
///
/// **"Surprising" here is the two-sided Sterne tail**: the total probability of every outcome no
/// more likely than the one seen — both flanks, not just the near one. A one-sided tail would
/// call a *balanced* split at a lopsided expectation unsurprising, which is the opposite of what
/// the test is for.
///
/// **The floor at zero cannot fire, and that is recorded rather than removed.** The tail below
/// is clamped into `[1e-300, 1]`, so its base-ten logarithm is in `[−300, 0]` and this is in
/// `[0, 3000]` before the `max`; at a tail of exactly one it is `−0.0`, which [`Phred`] already
/// normalises. A mutation battery over this module found deleting it changes no test, and this
/// is why: it is production's line, kept as the net under the clamp rather than as live
/// arithmetic.
///
/// Production's `tail_phred` (`d9e7b076:src/vcf/qual_refine.rs`).
pub fn two_sided_binomial_tail_phred(observed: f64, total: f64, expected_share: f64) -> f64 {
    (-10.0 * float::log10(two_sided_binomial_tail(observed, total, expected_share))).max(0.0)
}

/// **The probability of every outcome no more likely than `observed`**, for `observed` out of
/// `total` at a per-read probability of `expected_share`.
///
/// # One implementation, and it is the closed form
///
/// Production carries two — an exact discrete sum over all `total + 1` outcomes, and this
/// closed-form incomplete-beta tail, switching to the second only above 2,000 reads. **That
/// split is a byte-identity boundary and not an accuracy one**: the beta method is exact at
/// every `total`, and the sum is kept below the boundary purely to hold production's own output
/// bit-for-bit unchanged at the single-sample depths it had already validated
/// (`d9e7b076:src/vcf/qual_refine.rs`, `EXACT_TAIL_MAX_N`).
///
/// **ng has no such obligation** — its oracle is a differential against production, not
/// byte-identity with it — and at cohort scale `total` is the pooled read count across every
/// sample, which is above 2,000 on any run that matters. So the sum would be dead code exactly
/// where the caller is used. Spec §13's Q2 left the choice to whoever wrote this; it is the
/// closed form alone, and the discrete sum lives on in this module's tests as its oracle
/// (`the_closed_form_agrees_with_the_exact_sum_across_the_grid`).
///
/// The cost is `O(log total)` probability evaluations plus two incomplete-beta evaluations,
/// independent of depth. The sum is `O(total)`.
///
/// # How the two flanks are found
///
/// The binomial is unimodal, so *no more likely than `observed`* is the near tail through
/// `observed` plus a far tail beyond the opposite-flank outcome of equal probability. Each flank
/// is monotone, so that opposite cutoff is one binary search. Production's
/// `binom_two_sided_p_beta` (`d9e7b076:src/vcf/qual_refine.rs`), ported unchanged.
fn two_sided_binomial_tail(observed: f64, total: f64, expected_share: f64) -> f64 {
    if total < 1.0 {
        return 1.0;
    }
    let total_reads = total.round() as u64;
    let total_f = total_reads as f64;
    let observed_reads = observed.round().clamp(0.0, total_f) as u64;
    let log_observed = log_binomial_probability(observed_reads as f64, total_f, expected_share);
    // The slack the "no more likely than" comparison is made with. Two outcomes of genuinely
    // equal probability can differ in their last bits, and dropping the far one from the tail
    // would make the answer depend on rounding. Production's value.
    let tolerance = 1e-7;
    // `floor((total + 1) · share)` is always an argmax, so this is the peak.
    let mode = (((total_f + 1.0) * expected_share).floor()).clamp(0.0, total_f) as u64;

    // Observed at the peak: every outcome is "no more likely", so nothing is surprising.
    //
    // **This is a short cut, not a guard, and a mutation battery over this module proved it.**
    // Disabling it changes no test: an observation at the mode falls into the second branch
    // below, where the near flank is `P(X >= mode)`, every outcome left of the peak qualifies
    // for the far flank so that is `P(X <= mode)`, and the two sum to `1 + P(X = mode)` — which
    // the clamp at the end takes back to 1. So the answer survives, and it survives *because of
    // the clamp*: anyone who tightens that clamp has to keep this branch.
    if observed_reads == mode {
        return 1.0;
    }

    let two_sided = if observed_reads < mode {
        let near = binomial_at_most(observed_reads, total_reads, expected_share);
        // The far flank is `{i >= cutoff}`, the smallest `cutoff` right of the mode whose
        // probability is no greater than the observed one — empty if even the last outcome is
        // more likely than what was seen.
        let far = if log_binomial_probability(total_f, total_f, expected_share)
            > log_observed + tolerance
        {
            0.0
        } else {
            let (mut low, mut high) = (mode, total_reads);
            while low < high {
                let middle = low + (high - low) / 2;
                if log_binomial_probability(middle as f64, total_f, expected_share)
                    <= log_observed + tolerance
                {
                    high = middle;
                } else {
                    low = middle + 1;
                }
            }
            binomial_at_least(low, total_reads, expected_share)
        };
        near + far
    } else {
        let near = binomial_at_least(observed_reads, total_reads, expected_share);
        // The far flank is `{i <= cutoff}`, the largest `cutoff` left of the mode whose
        // probability is no greater than the observed one.
        let far =
            if log_binomial_probability(0.0, total_f, expected_share) > log_observed + tolerance {
                0.0
            } else {
                let (mut low, mut high) = (0_u64, mode);
                while low < high {
                    let middle = low + (high - low).div_ceil(2);
                    if log_binomial_probability(middle as f64, total_f, expected_share)
                        <= log_observed + tolerance
                    {
                        low = middle;
                    } else {
                        high = middle - 1;
                    }
                }
                binomial_at_most(low, total_reads, expected_share)
            };
        near + far
    };
    // **Floored well above zero rather than at it**, because the caller takes a base-ten
    // logarithm of this: a tail of exactly zero is a Phred of infinity, which `Phred` refuses.
    // `1e-300` is 3,000 Phred, far past any threshold, so the floor changes no decision.
    two_sided.clamp(1e-300, 1.0)
}

/// `P(X ≤ at_most)` for `X` binomial on `total` reads at `share` — exact, through the
/// regularised incomplete beta: `P(X ≤ k) = I_{1−p}(n − k, k + 1)`.
fn binomial_at_most(at_most: u64, total: u64, share: f64) -> f64 {
    if at_most >= total {
        return 1.0;
    }
    regularised_incomplete_beta(1.0 - share, (total - at_most) as f64, (at_most + 1) as f64)
}

/// `P(X ≥ at_least)` for `X` binomial on `total` reads at `share` — exact, through the same
/// incomplete beta from the other side: `P(X ≥ k) = I_p(k, n − k + 1)`.
///
/// **Not `1 − P(X ≤ k − 1)`, which is what production writes and what this did until the
/// differential caught it.** Both are the same quantity in exact arithmetic. In `f64` they are
/// not: where the answer is a deep tail — say `1e-14`, which is an ordinary artifact site at 60
/// reads — the cumulative it is subtracted from is `1 − 1e-14`, and the subtraction throws away
/// fourteen of the sixteen digits it had. The identity above computes the small number directly
/// and keeps them.
///
/// **Measured, on the locus that found it:** three alternative reads of 63 against an expected
/// half. Through the subtraction ng corrected a 900-Phred baseline to 759.5790 where production's
/// exact enumeration gives 759.5657 — a **0.013 Phred** disagreement, from a tail whose two
/// flanks are each about `1e-14`. Through the identity the two agree to `4.6e-6` Phred on that
/// locus, and to `7.7e-12` across the whole grid the tests below sweep.
///
/// This is the one place ng's arithmetic departs from the code it was ported from, and it
/// departs toward the answer production's own exact path gives.
fn binomial_at_least(at_least: u64, total: u64, share: f64) -> f64 {
    if at_least == 0 {
        return 1.0;
    }
    if at_least > total {
        return 0.0;
    }
    regularised_incomplete_beta(share, at_least as f64, (total - at_least + 1) as f64)
}

/// The log of the binomial probability of exactly `count` of `total` at `share`.
///
/// **`count` outside `[0, total]` is caller error and is refused**, because the middle term
/// would ask [`lgamma`] for the logarithm of a gamma at a non-positive argument — where
/// `libm`'s answer is a finite number from the reflection formula rather than a failure, so the
/// mistake would travel as a plausible probability. Every caller in this module clamps first.
fn log_binomial_probability(count: f64, total: f64, share: f64) -> f64 {
    debug_assert!(
        (0.0..=total).contains(&count),
        "a binomial count lies between zero and the read total, got {count} of {total}"
    );
    if share <= 0.0 {
        return if count == 0.0 { 0.0 } else { f64::NEG_INFINITY };
    }
    if share >= 1.0 {
        return if count == total {
            0.0
        } else {
            f64::NEG_INFINITY
        };
    }
    let log_ways = lgamma(total + 1.0) - lgamma(count + 1.0) - lgamma(total - count + 1.0);
    log_ways + count * float::ln(share) + (total - count) * float::ln(1.0 - share)
}

// ---------------------------------------------------------------------------------------
// The first test: does the split match what the called genotypes imply?
// ---------------------------------------------------------------------------------------

/// **How much of the site quality the alternative reads' *share* does not support.**
///
/// A single heterozygote should show about half its reads carrying the alternative; a cohort
/// where two samples in sixty carry one copy each should show about that fraction overall. The
/// penalty is the two-sided binomial improbability of the observed split against that
/// expectation.
///
/// **The expectation comes from the called genotypes and never from the fitted allele
/// frequency.** The frequency adapts to the artifact and would excuse it; the genotypes do not
/// (§6.2). It arrives already summed, as
/// [`genotype_expected_alternative_reads`](super::ArtifactTestCounts::genotype_expected_alternative_reads).
///
/// # Two guards, both inherited and both load-bearing
///
/// **Only a deficit is charged.** These artifacts present *fewer* alternative reads than a real
/// call at that frequency would. An excess is a different phenomenon and this test says nothing
/// about it.
///
/// **The test is skipped where the genotypes expect nearly all the reads to be alternative**
/// ([`ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE`]). A homozygous-variant sample's handful of reference
/// reads is sequencing error; a binomial against a probability near one reads that as a deficit
/// and charges for it.
///
/// **Nothing is charged where the cohort shows the alternative in two or three fragments and
/// every carrier is heterozygous** ([`allele_balance_step_applies`], 2026-12-06). Production's per-record decomposition
/// found this test at zero for true heterozygotes at every depth, so it was ported without the
/// strand test's ramp; with ng's fitted base-quality multiplier at 10× that no longer holds, and
/// the constant's comment has the measurements (§6.2).
///
/// Production's, inline in `refine_qual` (`d9e7b076:src/vcf/qual_refine.rs`).
pub fn allele_balance_penalty(counts: &ArtifactTestCounts) -> Phred {
    // A locus with no alternative reads has nothing to weigh. It cannot arise from a run — the
    // worker hands back no summary at all in that case — but this is where a division by zero
    // would be, and two comparisons are cheaper than the argument that it cannot happen.
    if counts.total_reads < 1.0 || counts.alternative_reads < 1.0 {
        return NO_PENALTY;
    }
    if allele_balance_step_applies(counts) {
        return NO_PENALTY;
    }
    let expected_share = (counts.genotype_expected_alternative_reads / counts.total_reads)
        .clamp(EXPECTED_SHARE_FLOOR, EXPECTED_SHARE_CEILING);
    if expected_share >= ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE {
        return NO_PENALTY;
    }
    if counts.alternative_reads >= expected_share * counts.total_reads {
        return NO_PENALTY;
    }
    as_penalty(two_sided_binomial_tail_phred(
        counts.alternative_reads,
        counts.total_reads,
        expected_share,
    ))
}

/// **Whether the allele-balance step exempts this locus**: the cohort's variant reads come from
/// [`ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`] fragments or fewer, and no called sample is homozygous
/// for the alternative.
///
/// **Fragments, not reads** (version 2, 2026-12-06). The two mates of an overlapping pair that
/// both show the variant are one piece of evidence to the likelihood but two reads; counted as
/// reads, a sequencing error inside one fragment looked like a 2-read heterozygote and the step
/// exempted it. On HG002 chromosome 20 those were 150 of the 220 false SNPs the read-counted step
/// added at 10× with the built-in parameters (`doc/devel/reports/ab_step_2026-12-06.md`).
///
/// **Heterozygous carriers only.** With inbreeding fitted near one, a sample with a few variant
/// reads beside reference reads is called homozygous, its call expects all its reads to carry the
/// variant, and the test charges the deficit. That charge is the evidence against such a call, so
/// the step does not forgive it: on 63 tomato accessions at about 3× the read-counted step added 9
/// records, 7 of them homozygous calls on 1 to 3 variant reads.
///
/// **And at least two fragments.** A single fragment is one molecule: its two overlapping mates
/// showing the variant are the error case above, and one read alone was charged before the step
/// existed. The step is for a split the test cannot judge, which needs independent reads.
fn allele_balance_step_applies(counts: &ArtifactTestCounts) -> bool {
    (ALLELE_BALANCE_STEP_FEWEST_FRAGMENTS..=ALLELE_BALANCE_NO_POWER_AT_OR_BELOW)
        .contains(&counts.alternative_fragments)
        && counts.homozygous_carriers == 0.0
}

/// **The expected alternative share is held strictly inside `(0, 1)`**, because the binomial
/// tail takes a logarithm at both ends.
///
/// **Neither end binds below a million pooled reads while the two guards above stand**, and
/// saying so is worth more than the clamp: the deficit rule reaches the tail only where
/// `alternative_reads` is below `expected_share × total_reads` with at least one alternative
/// read, which puts the share above `1 / total_reads` — above the floor until the cohort's reads
/// at the site pass a million, and there the floor moves a share that expected about one variant
/// read, which charges nothing either way; and [`ALLELE_BALANCE_SKIPPED_AT_OR_ABOVE`] returns
/// before any share reaches [`EXPECTED_SHARE_CEILING`]. Both are production's and both are kept,
/// as the net under two constants somebody may move.
const EXPECTED_SHARE_FLOOR: f64 = 1e-6;

/// The other end of [`EXPECTED_SHARE_FLOOR`]'s clamp, which carries the reasoning for both.
const EXPECTED_SHARE_CEILING: f64 = 0.999;

/// Zero Phred — what both tests return where they have nothing to weigh.
const NO_PENALTY: Phred = Phred::ZERO;

/// A finite non-negative Phred from the tail, which is what
/// [`two_sided_binomial_tail_phred`] always returns: it floors its probability at `1e-300`, so
/// the largest penalty expressible is about 3,000, and it takes `max(0.0)` at the end.
fn as_penalty(phred: f64) -> Phred {
    Phred::try_new(phred as f32).expect(
        "a two-sided binomial tail is a finite non-negative Phred: its probability is floored \
         at 1e-300 before the logarithm and the result takes max(0.0)",
    )
}

// ---------------------------------------------------------------------------------------
// The second test: are the alternative reads a fair sample of the site's reads?
// ---------------------------------------------------------------------------------------

/// **How much of the site quality the alternative reads' *provenance* does not support.**
///
/// A real variant's reads come off both strands and sit at varied places within the read; an
/// artifact's often pile on one strand or at one end. This charges the improbability of the
/// alternative reads' forward-strand count, and of their placed-left count — **the larger of the
/// two**, since either alone is evidence the site is an artifact — **times
/// [`STRAND_PENALTY_WEIGHT`]**.
///
/// # The expectation is what the reference reads say, and how sure they can be
///
/// **The comparison is with the reference reads at the same site, not with one half.** A locus
/// whose coverage is one-sided for innocent reasons — a repeat that only one orientation maps
/// into, the edge of a deletion — has one-sided reference reads too, and comparing against them is
/// what keeps the test from charging the locus for its neighbourhood (§6.2).
///
/// **But their share is an estimate, not a known probability**, and at a homozygous-variant site
/// it rests on no reference read or one. Production's test, which this replaced on 2026-10-07,
/// took the share as known: with no reference read it assumed an even split, which was wrong for
/// the placed-left count as it was then counted (nearly every read started left of the site), and
/// with one it clamped to 99 in 100. At 300× on GIAB that charged 848 of 2,320 true calls 100 Phred
/// or more, up to 3,000.
///
/// So the alternative reads' count is **beta-binomial**: each read's probability of being forward
/// is drawn from a beta distribution whose parameters are the reference reads' counts plus a prior
/// worth [`EXPECTED_SHARE_PRIOR_READS`] reads. With dozens of reference reads that is their share;
/// with none or one it falls back to the prior —
///
/// - **for strand, an even split**, which is what sequencing both strands of a fragment gives, and
///   what lets a site whose few reference reads are all on one strand be weighed at all;
/// - **for read position, the site's own pooled share**, reference and alternative reads together,
///   because how many reads lie mostly left of a site depends on the width of what they are
///   counted against — one base at a SNP, a generic record's anchor however wide the record, a
///   whole repeat tract — and on read length, and no constant knows it. A consequence: where
///   there is no reference read, the alternative reads are their own expectation and the
///   read-position half cannot fire.
///
/// **And it is ramped in, because at two or three alternative reads it has no power.** See
/// [`BIAS_RAMP_NO_POWER_BELOW`].
pub fn strand_and_read_position_penalty(counts: &ArtifactTestCounts) -> Phred {
    as_penalty(
        STRAND_PENALTY_WEIGHT
            * strand_and_read_position_tail_phred(counts)
            * bias_test_power(counts.alternative_reads),
    )
}

/// The larger of the two tails [`strand_and_read_position_penalty`] weighs, as a Phred, before the
/// weight and the ramp.
fn strand_and_read_position_tail_phred(counts: &ArtifactTestCounts) -> f64 {
    if counts.alternative_reads < 1.0 {
        return 0.0;
    }
    let reference_reverse = (counts.reference_reads - counts.reference_forward_reads).max(0.0);
    let forward = beta_binomial_two_sided_tail_phred(
        counts.alternative_forward_reads,
        counts.alternative_reads,
        counts.reference_forward_reads + EXPECTED_SHARE_PRIOR_READS * 0.5,
        reference_reverse + EXPECTED_SHARE_PRIOR_READS * 0.5,
    );
    let all_reads = counts.reference_reads + counts.alternative_reads;
    let pooled_placed_left =
        ((counts.reference_placed_left_reads + counts.alternative_placed_left_reads) / all_reads)
            .clamp(POOLED_SHARE_FLOOR, 1.0 - POOLED_SHARE_FLOOR);
    let reference_not_placed_left =
        (counts.reference_reads - counts.reference_placed_left_reads).max(0.0);
    let placed_left = beta_binomial_two_sided_tail_phred(
        counts.alternative_placed_left_reads,
        counts.alternative_reads,
        counts.reference_placed_left_reads + EXPECTED_SHARE_PRIOR_READS * pooled_placed_left,
        reference_not_placed_left + EXPECTED_SHARE_PRIOR_READS * (1.0 - pooled_placed_left),
    );
    forward.max(placed_left)
}

/// **How many times its tail the strand and read-position test charges** (spec §6.2).
///
/// # Why a weight at all
///
/// The site quality grows by about 30 Phred for every alternative read; the tail of a one-sided
/// pile-up grows by a few Phred per read (about 3 against an even split, 6 against reference reads
/// one in four forward). **Both grow in step with the reads, so at a weight of one the quality
/// outruns the penalty at every depth**: at 300× on GIAB HG004 chr3:107848623 all 61 alternative
/// reads are forward against 33 of 132 reference reads, and the site was written. A weight `k`
/// makes the sign of `quality − k × tail` depend on how lopsided the reads are per read, not on how
/// many there are — so it does not grow stricter as a cohort pools more reads, which a cutoff on
/// the tail's size does.
///
/// # Why 4
///
/// Measured 2026-10-07 on the three GIAB samples (HG002, HG003, HG004), each over its own 100
/// benchmark regions, against GIAB v4.2.1 with vcfeval, and on 63 tomato accessions at about 3×
/// against GATK's joint calls on 50 of them. False calls on GIAB at 5×, 10×, 30× and 300×:
/// weight 3 gives 174, 92, 20, 8; **4 gives 174, 91, 19, 8**; 5 gives 174, 91, 18, 8 but loses a
/// true insertion at 30×; 10 loses 8 true calls at 30×. Up to 4 no true call is lost at any depth.
/// On tomato, 4 removes 13,732 sample genotypes GATK does not call and 2,985 it does; 5 removes
/// 20,942 and 4,142.
pub const STRAND_PENALTY_WEIGHT: f64 = 4.0;

/// **How many reads the prior on the expected share is worth** in
/// [`strand_and_read_position_penalty`].
///
/// Large enough that a homozygous-variant site's zero or one reference read does not set the
/// expectation by itself (at 10, one forward reference read moves the expected forward share from
/// 0.5 to 0.55), and small enough that a site with dozens of reference reads is judged by them. At
/// 300× on GIAB it took the largest tail on a true call from 3,000 Phred, the most the tail can
/// express, to 75.
pub const EXPECTED_SHARE_PRIOR_READS: f64 = 10.0;

/// The pooled placed-left share is held off zero and one, so neither beta parameter of the prior
/// is zero, where the beta function is infinite.
const POOLED_SHARE_FLOOR: f64 = 0.001;

/// **The two-sided (Sterne) tail of a beta-binomial**, as a Phred: the probability of every count
/// no more likely than `observed` of `total`, when each read's probability is drawn from
/// `Beta(alpha, beta)`.
///
/// # Why it is cheap at cohort depth
///
/// `total` is the pooled alternative-read count, which at a common variant in a cohort of thousands
/// is in the hundreds of thousands, so summing every outcome is out. The distribution here is
/// unimodal — log-concave when both parameters are at least one, and monotone when one is below
/// one, which is the only other case [`strand_and_read_position_penalty`] produces, since their sum is
/// at least [`EXPECTED_SHARE_PRIOR_READS`] — so "no more likely than observed" is two flanks. The mode and
/// the far flank's edge are each a binary search on the log-probability, and each flank is summed
/// outward from its edge only until a term no longer moves the sum.
///
/// # A count that is not whole
///
/// **`observed` can be a fraction**: at a locus built from several of a sample's records, a read
/// composed across them counts as its share of forward or placed-left sightings
/// (`AlleleSupport::num_fwd`). The tail is defined at whole counts, so a fraction is weighed
/// **between the two whole counts either side of it, in proportion**. Rounding instead made the
/// answer jump at every half: at SL4.0ch07:48298526, 56.5 of 57 placed-left reads rounded to 57,
/// the most likely count, and was charged nothing, while the same total a last bit lower rounded
/// to 56 and was charged 17.8 Phred after the weight. Interpolating is also what keeps the test
/// symmetric when every read's strand is swapped: `observed` becomes `total − observed` against a
/// mirrored distribution, and the two whole counts and their weights mirror with it, where a half
/// rounded up on both strands (read-transform oracle, 2026-11-01).
fn beta_binomial_two_sided_tail_phred(observed: f64, total: f64, alpha: f64, beta: f64) -> f64 {
    if total < 1.0 {
        return 0.0;
    }
    let n = total.round() as u64;
    let observed = observed.clamp(0.0, n as f64);
    let below = observed.floor();
    let fraction = observed - below;
    let distribution = BetaBinomial::new(n, alpha, beta);
    let at_below = tail_phred_at(&distribution, n, below as u64);
    if fraction == 0.0 {
        return at_below;
    }
    let at_above = tail_phred_at(&distribution, n, below as u64 + 1);
    (1.0 - fraction) * at_below + fraction * at_above
}

/// [`beta_binomial_two_sided_tail_phred`] at a whole count `k_observed` of `n`.
fn tail_phred_at(distribution: &BetaBinomial, n: u64, k_observed: u64) -> f64 {
    let mode = distribution.mode();
    if k_observed == mode {
        return 0.0;
    }
    // The same slack the binomial tail compares with, for the same reason: two outcomes of equal
    // probability can differ in their last bits.
    let threshold = distribution.ln_probability(k_observed) + 1e-7;
    let (near, far) = if k_observed < mode {
        // Far flank: the first count right of the mode no more likely than the observed one.
        let (mut low, mut high) = (mode, n + 1);
        while low < high {
            let middle = low + (high - low) / 2;
            if distribution.ln_probability(middle) <= threshold {
                high = middle;
            } else {
                low = middle + 1;
            }
        }
        (
            distribution.flank_sum(k_observed, Direction::Down),
            if low > n {
                0.0
            } else {
                distribution.flank_sum(low, Direction::Up)
            },
        )
    } else {
        // Far flank: the last count left of the mode no more likely than the observed one.
        let (mut low, mut high) = (0_u64, mode + 1);
        while low < high {
            let middle = low + (high - low) / 2;
            if distribution.ln_probability(middle) > threshold {
                high = middle;
            } else {
                low = middle + 1;
            }
        }
        (
            distribution.flank_sum(k_observed, Direction::Up),
            if low == 0 {
                0.0
            } else {
                distribution.flank_sum(low - 1, Direction::Down)
            },
        )
    };
    (-10.0 * float::log10((near + far).clamp(1e-300, 1.0))).max(0.0)
}

/// Which way a flank runs from its edge.
#[derive(Clone, Copy)]
enum Direction {
    Up,
    Down,
}

/// A beta-binomial on `n` reads, held as the constants its log-probability needs.
struct BetaBinomial {
    n: u64,
    alpha: f64,
    beta: f64,
    /// `ln Γ(n + 1) − ln B(alpha, beta)`, the part of every log-probability that does not depend
    /// on the count.
    ln_constant: f64,
}

impl BetaBinomial {
    fn new(n: u64, alpha: f64, beta: f64) -> Self {
        let ln_beta_function = lgamma(alpha) + lgamma(beta) - lgamma(alpha + beta);
        Self {
            n,
            alpha,
            beta,
            ln_constant: lgamma(n as f64 + 1.0) - ln_beta_function,
        }
    }

    /// `ln P(X = k)`.
    fn ln_probability(&self, k: u64) -> f64 {
        let (k, n) = (k as f64, self.n as f64);
        self.ln_constant - lgamma(k + 1.0) - lgamma(n - k + 1.0)
            + lgamma(k + self.alpha)
            + lgamma(n - k + self.beta)
            - lgamma(n + self.alpha + self.beta)
    }

    /// The most likely count: the first `k` whose successor is less likely, found by a binary
    /// search that is exact because the distribution is unimodal.
    fn mode(&self) -> u64 {
        let (mut low, mut high) = (0_u64, self.n);
        while low < high {
            let middle = low + (high - low) / 2;
            if self.ln_probability(middle + 1) > self.ln_probability(middle) {
                low = middle + 1;
            } else {
                high = middle;
            }
        }
        low
    }

    /// `P(X = edge) + P(X = edge ± 1) + …` out to the end, stopping once a term is too small to
    /// change the sum. Each step multiplies by the ratio of successive probabilities, so one
    /// logarithm is taken per term, not six.
    fn flank_sum(&self, edge: u64, direction: Direction) -> f64 {
        let n = self.n as f64;
        let first = self.ln_probability(edge);
        // Terms are summed relative to the first, which is the flank's largest, and scaled back
        // at the end.
        let mut relative_sum = 1.0;
        let mut ln_term = 0.0;
        let mut k = edge;
        loop {
            let kf = k as f64;
            let ln_ratio = match direction {
                Direction::Up => {
                    if k == self.n {
                        break;
                    }
                    k += 1;
                    float::ln(
                        ((n - kf) * (kf + self.alpha)) / ((kf + 1.0) * (n - kf - 1.0 + self.beta)),
                    )
                }
                Direction::Down => {
                    if k == 0 {
                        break;
                    }
                    k -= 1;
                    float::ln(
                        (kf * (n - kf + self.beta)) / ((n - kf + 1.0) * (kf - 1.0 + self.alpha)),
                    )
                }
            };
            ln_term += ln_ratio;
            let term = float::exp(ln_term);
            relative_sum += term;
            if term < relative_sum * 1e-17 {
                break;
            }
        }
        float::exp(first) * relative_sum
    }
}

/// **How much of the raw strand and read-position penalty is charged**, from nothing at
/// [`BIAS_RAMP_NO_POWER_BELOW`] alternative reads or fewer to all of it at
/// [`BIAS_RAMP_FULL_POWER_AT`] or more, linear between.
///
/// This is not a correction for multiple testing or a confidence adjustment; it is a statement
/// that **the test cannot tell a real heterozygote's chance pile-up from an artifact's** until
/// there are enough alternative reads for the pile-up to mean something. Production's
/// `bias_power_factor`.
/// **The `<=` on the first branch could be `<` and nothing would change**, which a mutation
/// battery over this module confirmed: at exactly [`BIAS_RAMP_NO_POWER_BELOW`] alternative reads
/// the linear branch evaluates to zero anyway. Kept as production writes it — the equality is
/// where the constant's name says the charge stops, and a reader should not have to derive that
/// from the arithmetic.
fn bias_test_power(alternative_reads: f64) -> f64 {
    if alternative_reads <= BIAS_RAMP_NO_POWER_BELOW {
        0.0
    } else if alternative_reads >= BIAS_RAMP_FULL_POWER_AT {
        1.0
    } else {
        (alternative_reads - BIAS_RAMP_NO_POWER_BELOW)
            / (BIAS_RAMP_FULL_POWER_AT - BIAS_RAMP_NO_POWER_BELOW)
    }
}

// ---------------------------------------------------------------------------------------
// The third test: are the alternative reads' base qualities a fair sample of the site's?
// ---------------------------------------------------------------------------------------

/// **How much of the site quality an excess of low-quality alternative reads does not support**
/// (`doc/devel/ng/spec/low_base_quality.md`).
///
/// A real variant's reads are as good as the reference reads beside them. Where the sequencer
/// misreads the same base in many reads — late in the read, beside a run of G or C — the reads
/// showing the misread carry the low qualities the sequencer gave them, while the reference reads
/// at the site do not. The likelihood counts each such read as independent evidence, and they are
/// not: on HG002 at 30×, 13 of 21 reads at chr20:595,931 show the same wrong G at an average
/// Phred of 15.
///
/// So this asks the strand test's question of a different count: the alternative reads below
/// Phred 20 ([`LOW_BASE_QUALITY_BELOW`](crate::locus_generation::LOW_BASE_QUALITY_BELOW)),
/// against a beta-binomial whose parameters are the reference reads' low and good counts plus a
/// prior worth [`LOW_QUALITY_PRIOR_READS`] reads at [`LOW_QUALITY_PRIOR_SHARE`]. **Only an excess
/// is charged**: alternative reads better than the reference reads are no evidence of an
/// artifact. The tail is a Phred, times `weight`, times the strand test's ramp
/// ([`BIAS_RAMP_NO_POWER_BELOW`]), since the test has no more power at three reads than that one.
///
/// `weight` zero is the test switched off, and returns zero without computing anything.
pub fn low_base_quality_penalty(counts: &ArtifactTestCounts, weight: f64) -> Phred {
    if weight <= 0.0 || counts.alternative_reads < 1.0 {
        return NO_PENALTY;
    }
    let reference_good = (counts.reference_reads - counts.reference_low_quality_reads).max(0.0);
    let tail = beta_binomial_upper_tail_phred(
        counts.alternative_low_quality_reads,
        counts.alternative_reads,
        counts.reference_low_quality_reads + LOW_QUALITY_PRIOR_READS * LOW_QUALITY_PRIOR_SHARE,
        reference_good + LOW_QUALITY_PRIOR_READS * (1.0 - LOW_QUALITY_PRIOR_SHARE),
    );
    as_penalty(weight * tail * bias_test_power(counts.alternative_reads))
}

/// **The weight a run charges the low-base-quality test at unless told otherwise**
/// (`--low-base-quality-weight`).
///
/// One, chosen by the owner on 2026-11-01 from the measurements in `low_base_quality.md` §8: on
/// HG002 chromosome 20 under `--defaults`, against GIAB, it removes 53 false calls for 6 true ones
/// at 30× and 21 for 2 at 5×; on the tandem-repeat benchmark 130 for 19 at 30×. Two removes 16 more
/// false calls on chromosome 20 at 30× for 23 more true ones.
pub const DEFAULT_LOW_BASE_QUALITY_WEIGHT: f64 = 1.0;

/// **How many reads the prior on the expected low-quality share is worth** in
/// [`low_base_quality_penalty`].
///
/// Thirty, so that a site with few reference reads — a homozygous variant, or a site at 3× —
/// is judged mostly against the prior rather than against one or two reads, while a site with
/// dozens of reference reads is judged by them. Measured offline on HG002 chromosome 20 at 30×
/// against 10: at weight 1, 43 of the 72 low-quality false SNPs removed for 4 true ones, against
/// 29 for 1 (`low_base_quality.md` §4).
pub const LOW_QUALITY_PRIOR_READS: f64 = 30.0;

/// **The low-quality share the prior is centred on.** About 2 reads in 100 on HG002's 30×
/// alignment had a base below Phred 20 at a given position on reference ground (2.2 in 100 over
/// 112 million bases, `low_base_quality.md` §2). A constant rather than each sample's own share,
/// which calling does not have; at a site with dozens of reference reads it hardly matters.
pub const LOW_QUALITY_PRIOR_SHARE: f64 = 0.02;

/// **The upper tail of a beta-binomial**, `P(X ≥ observed)`, as a Phred — zero when that
/// probability is a half or more, where the observed count is not in excess of what is expected.
///
/// The half, rather than "above the most likely count", because a site whose alternative reads are
/// exactly as poor as its reference reads sits at the mean, and the tail from one count above the
/// mode is still about a half: charging it would put 3 Phred on every such site.
fn beta_binomial_upper_tail_phred(observed: f64, total: f64, alpha: f64, beta: f64) -> f64 {
    if total < 1.0 {
        return 0.0;
    }
    let n = total.round() as u64;
    let k_observed = observed.round().clamp(0.0, n as f64) as u64;
    if k_observed == 0 {
        return 0.0;
    }
    let distribution = BetaBinomial::new(n, alpha, beta);
    // Below the mode the flank sum's terms rise before they fall, so it is summed from the far
    // side instead: P(X ≥ k) = 1 − P(X ≤ k − 1).
    let tail = if k_observed > distribution.mode() {
        distribution.flank_sum(k_observed, Direction::Up)
    } else {
        1.0 - distribution.flank_sum(k_observed - 1, Direction::Down)
    };
    if tail >= 0.5 {
        return 0.0;
    }
    (-10.0 * float::log10(tail.max(1e-300))).max(0.0)
}

// ---------------------------------------------------------------------------------------
// The subtraction
// ---------------------------------------------------------------------------------------

/// **The site quality a file carries** — the worker's baseline, less what the shape of the
/// variant reads does not support.
///
/// The two penalties are summed as **independent** evidence that the site is an artifact: one
/// asks whether there are as many alternative reads as the calls imply, the other whether the
/// ones there are came from everywhere they should have, and a site can fail either without
/// telling you anything about the other.
///
/// **Floored at zero**, because a Phred is not negative — and a site whose penalties exceed its
/// baseline is one no threshold would keep, so the arithmetic lost below the floor is exactly the
/// arithmetic nobody needs.
///
/// # The one rule about the caller, and it is why the penalties come back
///
/// **A called locus carries exactly one quality at every moment** (§3.5). The worker writes the
/// baseline into it and the output stage overwrites that with what this returns; the penalties
/// travel *beside* the corrected quality rather than the baseline travelling beside it, so there
/// is never a second quality field for a threshold to read by mistake. Production kept no
/// corrected value at all and recomputed it at write time, and for sixteen days its emission gate
/// compared the baseline while the corrected number went into the file — 40 sites emitted `PASS`
/// with a written `QUAL` of 0 at 30× on GIAB HG002, and 64 at 50×.
///
/// **A locus with no summary never reaches here.** The worker hands back `None` where the
/// candidate table is the reference alone, or where no read reached an alternative — a quarter of
/// built loci on both benchmarks — and such a locus keeps its baseline unchanged. That branch is
/// the output stage's, which is why this takes the summary by value rather than an `Option`.
pub fn correct_site_quality(
    baseline: Phred,
    counts: &ArtifactTestCounts,
    low_base_quality_weight: f64,
) -> (Phred, ArtifactPenalties) {
    if artifact_odds_switched_on() {
        return correct_site_quality_by_odds(
            baseline,
            counts,
            low_base_quality_weight > 0.0,
            &artifact_prior_rates(),
        );
    }
    let penalties = ArtifactPenalties {
        allele_balance: if allele_balance_penalty_switched_off() || every_penalty_switched_off() {
            NO_PENALTY
        } else {
            allele_balance_penalty(counts)
        },
        strand_and_read_position: if every_penalty_switched_off() {
            NO_PENALTY
        } else {
            strand_and_read_position_penalty(counts)
        },
        low_base_quality: (low_base_quality_weight > 0.0 && !every_penalty_switched_off())
            .then(|| low_base_quality_penalty(counts, low_base_quality_weight)),
    };
    let charged = (f64::from(penalties.allele_balance.get())
        + f64::from(penalties.strand_and_read_position.get())
        + penalties
            .low_base_quality
            .map_or(0.0, |penalty| f64::from(penalty.get())))
        * penalty_weight_for_contamination();
    let corrected = (f64::from(baseline.get()) - charged).max(0.0);
    (
        Phred::try_new(corrected as f32)
            .expect("a difference of two finite non-negative Phreds, floored at zero"),
        penalties,
    )
}

// ---------------------------------------------------------------------------------------
// The tests as odds (`doc/devel/ng/spec/site_quality_artifact_odds.md`), behind a research
// switch until the owner rules on adoption.
// ---------------------------------------------------------------------------------------

/// **The kinds of artifact the odds weigh**, one per question the penalties above ask. Strand and
/// read position are two kinds here where they share one penalty above (spec §2.2).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ArtifactKind {
    /// Fewer variant reads than the called genotypes expect.
    AlleleBalance,
    /// The variant reads pile on one strand, more than the reference reads do.
    Strand,
    /// The variant reads pile at one end of the reads, more than the reference reads do.
    ReadPosition,
    /// The variant reads carry more low base qualities than the reference reads.
    LowBaseQuality,
}

impl ArtifactKind {
    /// Every kind, in the order [`ArtifactBayesFactors`] and the prior rates hold them.
    pub const ALL: [ArtifactKind; 4] = [
        ArtifactKind::AlleleBalance,
        ArtifactKind::Strand,
        ArtifactKind::ReadPosition,
        ArtifactKind::LowBaseQuality,
    ];
}

/// **How many times more probable each kind of artifact makes the variant reads' shape than a
/// real variant does**, as natural logarithms, in [`ArtifactKind::ALL`]'s order. `None` where the
/// kind has nothing to judge: no variant read, no carrier for the allele balance, the
/// low-base-quality test not asked for.
pub type ArtifactBayesFactors = [Option<f64>; 4];

/// **The most reads' worth of evidence the reference reads, or the called genotypes, give about
/// the share a real variant's reads should show** (spec §2.1, §5.1). Without a cap, a pooled
/// count of tens of thousands of reads would judge a variant whose reads differ innocently from
/// the reference reads by a few percent an artifact.
pub const REFERENCE_READS_WEIGHT_CAP: f64 = 1000.0;

/// **The prior rate of each artifact kind** where the run does not fit one: the chance, before
/// the shape is looked at, that a site with variant evidence is an artifact of that kind
/// (spec §3.4). Provisional until the offline fit (plan step 2).
pub const DEFAULT_ARTIFACT_PRIOR_RATE: f64 = 0.01;

/// `ln B(a, b)`, the logarithm of the beta function.
fn ln_beta_function(a: f64, b: f64) -> f64 {
    lgamma(a) + lgamma(b) - lgamma(a + b)
}

/// The log probability of `k` of `n` under a beta-binomial, **without the binomial
/// coefficient**, which every Bayes factor here cancels.
fn ln_beta_binomial_kernel(k: f64, n: f64, a: f64, b: f64) -> f64 {
    ln_beta_function(k + a, n - k + b) - ln_beta_function(a, b)
}

/// The log probability of `k` of `n` when the share is uniform on `(low, high)`, without the
/// binomial coefficient: `ln[B(k+1, n−k+1) × (I_high − I_low) / (high − low)]`. Minus infinity
/// where the observed share is so far outside the range that the integral underflows.
fn ln_uniform_share_kernel(k: f64, n: f64, low: f64, high: f64) -> f64 {
    let (a, b) = (k + 1.0, n - k + 1.0);
    let upper = if high >= 1.0 {
        1.0
    } else {
        regularised_incomplete_beta(high, a, b)
    };
    let lower = if low <= 0.0 {
        0.0
    } else {
        regularised_incomplete_beta(low, a, b)
    };
    let mass = upper - lower;
    if mass <= 0.0 {
        return f64::NEG_INFINITY;
    }
    ln_beta_function(a, b) + float::ln(mass) - float::ln(high - low)
}

/// A beta's two parameters scaled down so they sum to at most [`REFERENCE_READS_WEIGHT_CAP`],
/// keeping their ratio.
fn capped_beta(a: f64, b: f64) -> (f64, f64) {
    let total = a + b;
    if total > REFERENCE_READS_WEIGHT_CAP {
        let scale = REFERENCE_READS_WEIGHT_CAP / total;
        (a * scale, b * scale)
    } else {
        (a, b)
    }
}

/// **Each kind's Bayes factor at one site** (spec §2.1–2.2). The real explanation is the
/// penalties' own expectation, capped at [`REFERENCE_READS_WEIGHT_CAP`]; the artifact
/// explanation leaves the share free: Jeffreys' beta for strand and read position, uniform above
/// the real share for low base quality, uniform below the expected share for allele balance.
pub fn score_artifact_bayes_factors(
    counts: &ArtifactTestCounts,
    low_base_quality_on: bool,
) -> ArtifactBayesFactors {
    let n = counts.alternative_reads;
    if n < 1.0 {
        return [None; 4];
    }
    let allele_balance = (counts.total_reads >= 1.0
        && counts.genotype_expected_alternative_reads > 0.0)
        .then(|| {
            let expected_share = (counts.genotype_expected_alternative_reads / counts.total_reads)
                .clamp(EXPECTED_SHARE_FLOOR, EXPECTED_SHARE_CEILING);
            let k = counts.alternative_reads.min(counts.total_reads);
            let total = counts.total_reads;
            let real = ln_beta_binomial_kernel(
                k,
                total,
                expected_share * REFERENCE_READS_WEIGHT_CAP,
                (1.0 - expected_share) * REFERENCE_READS_WEIGHT_CAP,
            );
            ln_uniform_share_kernel(k, total, 0.0, expected_share) - real
        });

    let reference_reverse = (counts.reference_reads - counts.reference_forward_reads).max(0.0);
    let (a, b) = capped_beta(
        counts.reference_forward_reads + EXPECTED_SHARE_PRIOR_READS * 0.5,
        reference_reverse + EXPECTED_SHARE_PRIOR_READS * 0.5,
    );
    let k = counts.alternative_forward_reads.clamp(0.0, n);
    let strand = ln_beta_binomial_kernel(k, n, 0.5, 0.5) - ln_beta_binomial_kernel(k, n, a, b);

    let all_reads = counts.reference_reads + counts.alternative_reads;
    let pooled_placed_left =
        ((counts.reference_placed_left_reads + counts.alternative_placed_left_reads) / all_reads)
            .clamp(POOLED_SHARE_FLOOR, 1.0 - POOLED_SHARE_FLOOR);
    let reference_not_placed_left =
        (counts.reference_reads - counts.reference_placed_left_reads).max(0.0);
    let (a, b) = capped_beta(
        counts.reference_placed_left_reads + EXPECTED_SHARE_PRIOR_READS * pooled_placed_left,
        reference_not_placed_left + EXPECTED_SHARE_PRIOR_READS * (1.0 - pooled_placed_left),
    );
    let k = counts.alternative_placed_left_reads.clamp(0.0, n);
    let read_position =
        ln_beta_binomial_kernel(k, n, 0.5, 0.5) - ln_beta_binomial_kernel(k, n, a, b);

    let low_base_quality = low_base_quality_on.then(|| {
        let reference_good = (counts.reference_reads - counts.reference_low_quality_reads).max(0.0);
        let (a, b) = capped_beta(
            counts.reference_low_quality_reads + LOW_QUALITY_PRIOR_READS * LOW_QUALITY_PRIOR_SHARE,
            reference_good + LOW_QUALITY_PRIOR_READS * (1.0 - LOW_QUALITY_PRIOR_SHARE),
        );
        let k = counts.alternative_low_quality_reads.clamp(0.0, n);
        let real_share = a / (a + b);
        ln_uniform_share_kernel(k, n, real_share, 1.0) - ln_beta_binomial_kernel(k, n, a, b)
    });

    [
        allele_balance,
        Some(strand),
        Some(read_position),
        low_base_quality,
    ]
}

/// `ln(Σ exp(x))` over the finite terms; minus infinity when there are none.
fn ln_sum_exp(terms: impl Iterator<Item = f64> + Clone) -> f64 {
    let largest = terms.clone().fold(f64::NEG_INFINITY, f64::max);
    if largest == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    largest + float::ln(terms.map(|term| float::exp(term - largest)).sum::<f64>())
}

/// **The site quality with the artifact kinds weighed as odds** (spec §2): the chance that the
/// site is wrong is the chance that no sample carries the variant plus the chance that it is
/// carried and its reads are an artifact, and the corrected quality is that chance in Phred. It
/// never exceeds the baseline.
///
/// The [`ArtifactPenalties`] it returns hold, per test, the Phred of `1 − P(kind | shape)`: the
/// quality the kind alone would leave a site whose baseline is unbounded (the larger of strand and
/// read position in their shared field). They are not subtracted from anything.
pub fn correct_site_quality_by_odds(
    baseline: Phred,
    counts: &ArtifactTestCounts,
    low_base_quality_on: bool,
    prior_rates: &[f64; 4],
) -> (Phred, ArtifactPenalties) {
    let factors = score_artifact_bayes_factors(counts, low_base_quality_on);
    let weighted: Vec<f64> = factors
        .iter()
        .zip(prior_rates)
        .map(|(factor, rate)| factor.map_or(f64::NEG_INFINITY, |ln_b| float::ln(*rate) + ln_b))
        .collect();
    let applying_rates: f64 = factors
        .iter()
        .zip(prior_rates)
        .filter(|(factor, _)| factor.is_some())
        .map(|(_, rate)| rate)
        .sum();
    let ln_artifact = ln_sum_exp(weighted.iter().copied());
    let ln_denominator = ln_sum_exp(
        [
            float::ln((1.0 - applying_rates).max(f64::MIN_POSITIVE)),
            ln_artifact,
        ]
        .into_iter(),
    );
    let artifact_given_shape = float::exp(ln_artifact - ln_denominator);
    let no_carrier = float::powf(10.0, -f64::from(baseline.get()) / 10.0);
    let wrong = no_carrier + (1.0 - no_carrier) * artifact_given_shape;
    let corrected = (-10.0 * float::log10(wrong.max(1e-300)))
        .min(f64::from(baseline.get()))
        .max(0.0);
    let kind_quality = |at: usize| -> Phred {
        let posterior = float::exp(weighted[at] - ln_denominator).min(1.0);
        as_penalty((-10.0 * float::log10((1.0 - posterior).max(1e-300))).max(0.0))
    };
    let strand = kind_quality(1);
    let read_position = kind_quality(2);
    let penalties = ArtifactPenalties {
        allele_balance: kind_quality(0),
        strand_and_read_position: if strand.get() >= read_position.get() {
            strand
        } else {
            read_position
        },
        low_base_quality: low_base_quality_on.then(|| kind_quality(3)),
    };
    (
        Phred::try_new(corrected as f32).expect("a finite Phred between zero and the baseline"),
        penalties,
    )
}

/// **Research switch, not an interface**: `PVC_ARTIFACT_ODDS=on` weighs the artifact tests as odds
/// (spec `site_quality_artifact_odds.md`) instead of subtracting the penalties.
fn artifact_odds_switched_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("PVC_ARTIFACT_ODDS").is_ok_and(|v| v == "on"))
}

/// The four prior rates under [`artifact_odds_switched_on`]: [`DEFAULT_ARTIFACT_PRIOR_RATE`] each,
/// or, for measurement, `PVC_ARTIFACT_PRIOR` as one rate for all four or four rates separated by
/// commas in [`ArtifactKind::ALL`]'s order.
fn artifact_prior_rates() -> [f64; 4] {
    static RATES: std::sync::OnceLock<[f64; 4]> = std::sync::OnceLock::new();
    *RATES.get_or_init(|| {
        let Ok(text) = std::env::var("PVC_ARTIFACT_PRIOR") else {
            return [DEFAULT_ARTIFACT_PRIOR_RATE; 4];
        };
        let values: Vec<f64> = text
            .split(',')
            .map(|v| v.trim().parse().expect("PVC_ARTIFACT_PRIOR: a number"))
            .collect();
        match values.as_slice() {
            [one] => [*one; 4],
            [a, b, c, d] => [*a, *b, *c, *d],
            _ => panic!("PVC_ARTIFACT_PRIOR: one rate or four"),
        }
    })
}

/// **Research aid**: with `PVC_ARTIFACT_DUMP=<path>`, one line per site the correction reached:
/// contig index, start, baseline, corrected quality, the four log Bayes factors (`NA` where a
/// kind does not apply), the variant and total reads, today's three penalties as the run would
/// charge them, and the variant reads the called genotypes expect, for fitting the prior rates offline (plan step 2). Written whichever
/// way the correction ran, so one run gives the factors and both qualities can be compared.
pub fn dump_artifact_odds(
    contig: usize,
    start: u64,
    baseline: Phred,
    counts: &ArtifactTestCounts,
    low_base_quality_weight: f64,
    corrected: Phred,
) {
    use std::io::Write as _;
    let low_base_quality_on = low_base_quality_weight > 0.0;
    static DUMP: std::sync::OnceLock<Option<std::sync::Mutex<std::fs::File>>> =
        std::sync::OnceLock::new();
    let Some(file) = DUMP
        .get_or_init(|| {
            let path = std::env::var_os("PVC_ARTIFACT_DUMP")?;
            let file = std::fs::File::create(path).expect("PVC_ARTIFACT_DUMP: a writable path");
            Some(std::sync::Mutex::new(file))
        })
        .as_ref()
    else {
        return;
    };
    let factors = score_artifact_bayes_factors(counts, low_base_quality_on);
    let field = |f: Option<f64>| f.map_or("NA".to_owned(), |v| format!("{v:.4}"));
    let line = format!(
        "{contig}\t{start}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        baseline.get(),
        corrected.get(),
        field(factors[0]),
        field(factors[1]),
        field(factors[2]),
        field(factors[3]),
        counts.alternative_reads,
        counts.total_reads,
        allele_balance_penalty(counts).get(),
        strand_and_read_position_penalty(counts).get(),
        low_base_quality_penalty(counts, low_base_quality_weight).get(),
        counts.genotype_expected_alternative_reads,
    );
    let _ = file
        .lock()
        .expect("the dump's lock")
        .write_all(line.as_bytes());
}

/// **The foreign share up to which the penalties are charged in full** under
/// `PVC_PENALTY_CONTAMINATION_SCALE=on`; above it they are scaled by this over the share. Chosen on
/// HG002 30x with HG003 mixed in (spec `site_quality_artifact_odds.md` §10): it leaves the clean
/// runs alone, the duplication-rich 63 Mb included, whose share duplications raise to 0.0019.
pub const PENALTY_FULL_UP_TO_FOREIGN_SHARE: f64 = 0.003;

/// The run's foreign share, read-stray's fit, as `f64` bits; `NaN` until one is recorded.
static RUN_FOREIGN_SHARE: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0x7ff8_0000_0000_0000);

/// **Records the run's foreign share** for the research switch below: the mean over the read
/// groups that have one. One number for the run, so a cohort's samples are not told apart; the
/// switch is measured on one sample only.
pub fn record_run_foreign_share(share: f64) {
    RUN_FOREIGN_SHARE.store(share.to_bits(), std::sync::atomic::Ordering::Relaxed);
}

/// **Research switch, not an interface**: with `PVC_PENALTY_CONTAMINATION_SCALE=on`, the three
/// penalties are multiplied by `min(1, PENALTY_FULL_UP_TO_FOREIGN_SHARE / s)`, `s` the run's
/// fitted foreign share. The read-stray likelihood already lowers the quality of sites that
/// contamination could explain; full penalties on top remove true heterozygotes. One otherwise.
fn penalty_weight_for_contamination() -> f64 {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if !*ON
        .get_or_init(|| std::env::var("PVC_PENALTY_CONTAMINATION_SCALE").is_ok_and(|v| v == "on"))
    {
        return 1.0;
    }
    let share = f64::from_bits(RUN_FOREIGN_SHARE.load(std::sync::atomic::Ordering::Relaxed));
    if share.is_nan() || share <= PENALTY_FULL_UP_TO_FOREIGN_SHARE {
        1.0
    } else {
        PENALTY_FULL_UP_TO_FOREIGN_SHARE / share
    }
}

/// **Research switch, not an interface**: `PVC_ARTIFACT_PENALTIES=off` charges none of the three
/// penalties, to measure what all three cost beside the read-stray likelihood.
fn every_penalty_switched_off() -> bool {
    static OFF: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *OFF.get_or_init(|| std::env::var("PVC_ARTIFACT_PENALTIES").is_ok_and(|v| v == "off"))
}

/// **Research switch, not an interface**: `PVC_ALLELE_BALANCE_PENALTY=off` charges no
/// allele-balance penalty, to measure what it costs beside the read-stray likelihood, which
/// explains a short alternative share by reads from elsewhere (`read_stray.md` §3.1).
fn allele_balance_penalty_switched_off() -> bool {
    static OFF: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *OFF.get_or_init(|| std::env::var("PVC_ALLELE_BALANCE_PENALTY").is_ok_and(|v| v == "off"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::AlleleId;

    /// A locus's pooled counts, with the two the allele-balance test reads spelled out and the
    /// strand ones set to a fair split so they charge nothing.
    fn balanced_counts(
        reference_reads: f64,
        alternative_reads: f64,
        genotype_expected_alternative_reads: f64,
    ) -> ArtifactTestCounts {
        ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads,
            reference_forward_reads: reference_reads / 2.0,
            reference_placed_left_reads: reference_reads / 2.0,
            alternative_reads,
            alternative_forward_reads: alternative_reads / 2.0,
            alternative_placed_left_reads: alternative_reads / 2.0,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: alternative_reads,
            homozygous_carriers: 0.0,
            total_reads: reference_reads + alternative_reads,
            genotype_expected_alternative_reads,
        }
    }

    /// **The exact discrete sum, which is what the closed form above is checked against.**
    ///
    /// Every outcome from none to all, keeping the ones no more likely than the observed. This
    /// is production's shipped path below 2,000 reads
    /// (`binom_two_sided_p`, `d9e7b076:src/vcf/qual_refine.rs`); in ng it exists only here,
    /// because it costs `O(total)` and answers nothing the closed form does not (spec §13's Q2).
    /// **It is the oracle precisely because it is the naive definition** — no continued
    /// fraction, no binary search, no unimodality argument, nothing that could be wrong in the
    /// same way as the thing it judges.
    fn exact_two_sided_binomial_tail(observed: f64, total: f64, share: f64) -> f64 {
        if total < 1.0 {
            return 1.0;
        }
        let total_reads = total.round() as u64;
        let total_f = total_reads as f64;
        let observed_reads = observed.round().clamp(0.0, total_f);
        let log_observed = log_binomial_probability(observed_reads, total_f, share);
        let tolerance = 1e-7;
        let mut accumulated = 0.0_f64;
        for outcome in 0..=total_reads {
            let log_probability = log_binomial_probability(outcome as f64, total_f, share);
            if log_probability <= log_observed + tolerance {
                accumulated += float::exp(log_probability);
            }
        }
        accumulated.clamp(1e-300, 1.0)
    }

    /// **The closed form against the exact sum, over every outcome of every fixture.**
    ///
    /// Read totals spanning one read to 999, expected shares from one in a hundred to
    /// ninety-nine in a hundred — both wider than what the two artifact tests will ask for,
    /// which is the point — and **every** outcome from none to all: 8,155 comparisons.
    ///
    /// # It is compared on the Phred scale, and the first version of this test was not
    ///
    /// Comparing the two *probabilities* to an absolute tolerance says nothing about a deep
    /// tail. An artifact site's tail is `1e-14`; two answers that differ by half of it are
    /// `5e-15` apart, which passes any absolute bound a well-behaved locus would need — and
    /// they differ by 1.5 Phred, which is a number in a file. **The Phred scale is the relative
    /// comparison written in the units the answer is used in**, and it is what a tolerance here
    /// has to be in.
    ///
    /// That is not hypothetical: the absolute version of this test passed while the far flank
    /// was computed as `1 − cumulative`, and what caught that was the differential against
    /// production two milestones later. See [`binomial_at_least`].
    ///
    /// **Measured: the two agree to `7.7e-12` Phred**, at 243 reads of 999 against an expected
    /// three in four.
    #[test]
    fn the_closed_form_agrees_with_the_exact_sum_across_the_grid() {
        let mut worst = 0.0_f64;
        let mut worst_case = (0_u64, 0_u64, 0.0_f64);
        for &total in &[1_u64, 2, 3, 5, 10, 37, 100, 999] {
            for &share in &[0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99] {
                for observed in 0..=total {
                    let closed = -10.0
                        * float::log10(two_sided_binomial_tail(
                            observed as f64,
                            total as f64,
                            share,
                        ));
                    let exact = -10.0
                        * float::log10(exact_two_sided_binomial_tail(
                            observed as f64,
                            total as f64,
                            share,
                        ));
                    let difference = (closed - exact).abs();
                    if difference > worst {
                        worst = difference;
                        worst_case = (observed, total, share);
                    }
                }
            }
        }
        assert!(
            worst < 1e-9,
            "the closed form and the exact sum disagree by {worst} Phred at {worst_case:?}"
        );
    }

    /// **A tail a reader can check by hand.** None of ten reads carrying an allele that half of
    /// them should is two outcomes — none and all ten — each `1/1024`, so the two-sided tail is
    /// `2/1024`, and its Phred is `−10·log₁₀(0.001953125)` = 27.09.
    #[test]
    fn a_tail_a_reader_can_check_by_hand() {
        let tail = two_sided_binomial_tail(0.0, 10.0, 0.5);
        assert!(
            (tail - 2.0 / 1024.0).abs() < 1e-12,
            "the tail is {tail} against 2/1024"
        );
        let phred = two_sided_binomial_tail_phred(0.0, 10.0, 0.5);
        assert!(
            (phred - 27.092_699_609_758_306).abs() < 1e-9,
            "the Phred is {phred} against -10 log10(2/1024)"
        );
    }

    /// **The likeliest outcome is charged nothing**, because every other outcome is "no more
    /// likely" and the tail is the whole distribution. This is the branch the two artifact tests
    /// spend most of their life in — a well-behaved locus — so it must cost exactly zero rather
    /// than a small positive number that accumulates over a genome.
    #[test]
    fn the_likeliest_outcome_costs_nothing() {
        assert_eq!(two_sided_binomial_tail(50.0, 100.0, 0.5), 1.0);
        assert_eq!(two_sided_binomial_tail_phred(50.0, 100.0, 0.5), 0.0);
        // Ten reads at nine in ten: the mode is `floor(11 · 0.9)` = 9.
        assert_eq!(two_sided_binomial_tail_phred(9.0, 10.0, 0.9), 0.0);
    }

    /// **Nothing to weigh is not surprising.** A locus with no reads at all, and one with a
    /// single read, both come back charging nothing — the guard that keeps a division by zero
    /// out of the callers rather than a special case they each have to remember.
    #[test]
    fn no_reads_and_one_read_are_charged_nothing() {
        assert_eq!(two_sided_binomial_tail_phred(0.0, 0.0, 0.5), 0.0);
        assert_eq!(two_sided_binomial_tail_phred(0.0, 1.0, 0.5), 0.0);
        assert_eq!(two_sided_binomial_tail_phred(1.0, 1.0, 0.5), 0.0);
    }

    /// **A share of exactly zero or exactly one is answerable rather than a division by zero.**
    /// The two artifact tests clamp before they call, so neither can arrive here in a run — but
    /// the clamp is in the caller and this function is what would produce a `NaN` if it were
    /// ever removed.
    #[test]
    fn a_degenerate_share_still_gives_a_number() {
        assert!(two_sided_binomial_tail_phred(0.0, 20.0, 0.0).is_finite());
        // Every read where every read was expected is the one certain outcome, and costs
        // nothing.
        assert_eq!(two_sided_binomial_tail_phred(20.0, 20.0, 1.0), 0.0);
        assert_eq!(two_sided_binomial_tail_phred(0.0, 20.0, 0.0), 0.0);
        // Every read where none was expected: the most surprising thing this can be told, and
        // it comes back at the floor rather than as an infinity.
        let impossible = two_sided_binomial_tail_phred(20.0, 20.0, 0.0);
        assert!(
            impossible.is_finite() && impossible > 1000.0,
            "an impossible observation is charged the floor's 3,000 Phred, not an infinity: \
             {impossible}"
        );
        // And its mirror: a reference read where every read was expected to be alternative.
        let impossible = two_sided_binomial_tail_phred(10.0, 20.0, 1.0);
        assert!(
            impossible.is_finite() && impossible > 1000.0,
            "ten reference reads against a share of one are charged the floor: {impossible}"
        );
    }

    /// **A bigger deviation costs more, and more reads make the same deviation cost more.**
    /// Both are the properties the correction exists for: the second is what makes the test
    /// sharpen with depth where the site quality it is subtracted from also grows with depth
    /// (§6.1).
    #[test]
    fn a_wider_deviation_and_a_deeper_site_both_cost_more() {
        let mild = two_sided_binomial_tail_phred(40.0, 100.0, 0.5);
        let severe = two_sided_binomial_tail_phred(20.0, 100.0, 0.5);
        assert!(
            severe > mild,
            "twenty of a hundred is further from half than forty is, so it must cost more: \
             {severe} against {mild}"
        );

        let shallow = two_sided_binomial_tail_phred(4.0, 10.0, 0.5);
        let deep = two_sided_binomial_tail_phred(400.0, 1000.0, 0.5);
        assert!(
            deep > shallow,
            "the same four-in-ten split costs more when it is seen four hundred times in a \
             thousand: {deep} against {shallow}"
        );
    }

    // -----------------------------------------------------------------------------------
    // The allele-balance test
    // -----------------------------------------------------------------------------------

    /// **A heterozygote showing half its reads costs nothing.** Twenty reference reads and
    /// twenty alternative, at genotypes expecting twenty — the ordinary case, and the one the
    /// whole genome spends its life in.
    #[test]
    fn a_split_the_genotypes_predict_costs_nothing() {
        let counts = balanced_counts(20.0, 20.0, 20.0);
        assert_eq!(allele_balance_penalty(&counts).get(), 0.0);
    }

    /// **A deficit costs, and costs about ten times more when the depth is ten times greater.**
    /// One read in five carries the alternative where the called genotypes say half should —
    /// the shape of an artifact that recurs at a steady fraction of the depth. At 50 reads that
    /// is charged **46.2** Phred and at 500 it is **427.8**.
    ///
    /// **That ratio is the whole point of the correction** (§6.1). The site quality this is
    /// subtracted from also grows about linearly with the variant-read count, so a penalty that
    /// did *not* grow with depth would be swamped at 500 reads and the caller would go on
    /// getting more confident about a false site the deeper it was sequenced.
    #[test]
    fn a_deficit_costs_and_costs_more_at_depth() {
        let shallow = f64::from(allele_balance_penalty(&balanced_counts(40.0, 10.0, 25.0)).get());
        let deep = f64::from(allele_balance_penalty(&balanced_counts(400.0, 100.0, 250.0)).get());
        assert!(
            (shallow - 46.22).abs() < 0.01,
            "fifty reads at one in five against a half: {shallow}"
        );
        assert!(
            (deep - 427.80).abs() < 0.01,
            "five hundred reads at one in five against a half: {deep}"
        );
        assert!(
            deep / shallow > 8.0,
            "ten times the depth at the same split has to cost close to ten times as much, or \
             the penalty is swamped by a site quality that does grow with depth: {deep} against \
             {shallow}"
        );
    }

    /// **An excess is charged nothing, and that is a rule rather than an oversight.** These
    /// artifacts present *fewer* alternative reads than a real call at that frequency would; an
    /// excess is a different phenomenon this test says nothing about (§6.2). Thirty-five of
    /// fifty reads where the genotypes expect twenty-five is as far from the expectation as the
    /// charged fixture above, in the other direction, and it costs zero.
    #[test]
    fn an_excess_of_alternative_reads_is_charged_nothing() {
        let counts = balanced_counts(15.0, 35.0, 25.0);
        assert_eq!(allele_balance_penalty(&counts).get(), 0.0);
        // The mirror image is charged, so the fixture is not simply too mild to register.
        assert!(allele_balance_penalty(&balanced_counts(35.0, 15.0, 25.0)).get() > 0.0);
    }

    /// **A cohort of homozygous-variant samples is skipped rather than charged.** Its handful of
    /// reference reads is sequencing error, and a binomial against a probability near one reads
    /// that as a deficit. Ninety-six of a hundred reads carry the alternative where the
    /// genotypes expect all hundred: without the guard that is charged 12.7 Phred, with it
    /// nothing.
    #[test]
    fn a_cohort_the_genotypes_call_homozygous_variant_is_skipped() {
        let counts = balanced_counts(4.0, 96.0, 100.0);
        assert_eq!(allele_balance_penalty(&counts).get(), 0.0);
        // What the guard is worth: the same split weighed at the highest share the guard still
        // lets through.
        let just_under_the_guard = two_sided_binomial_tail_phred(96.0, 100.0, 0.89);
        assert!(
            just_under_the_guard > 10.0,
            "the skipped fixture would be charged {just_under_the_guard} Phred just below the \
             guard, so the guard is doing work"
        );
    }

    /// **Reads nobody's genotype expects are charged nothing, and that is the deficit rule
    /// rather than a gap.**
    ///
    /// Ten alternative reads where every called genotype is homozygous reference looks like the
    /// worst artifact there is, and this test says nothing about it — because *more* alternative
    /// reads than expected is an excess, and only a deficit is charged (§6.2). What catches that
    /// site is the strand test beside this one, or nothing.
    ///
    /// **It also means neither end of the expected-share clamp can bind.** The deficit branch
    /// needs `alternative_reads < expected_share × total_reads` with at least one alternative
    /// read, so the share is above `1 / total_reads` wherever the tail is reached — never at the
    /// floor — and the guard above returns before any share reaches the ceiling. Both are kept
    /// as production has them, as the net under two constants somebody may move.
    #[test]
    fn reads_nobodys_genotype_expects_are_an_excess_and_charged_nothing() {
        let counts = balanced_counts(90.0, 10.0, 0.0);
        assert_eq!(allele_balance_penalty(&counts).get(), 0.0);
    }

    /// **A locus with nothing to weigh is charged nothing.** No summary like this reaches the
    /// test from a run — the worker hands back `None` where no read reached an alternative —
    /// but the guard is where a division by zero would be.
    #[test]
    fn a_locus_with_no_reads_is_charged_nothing() {
        assert_eq!(
            allele_balance_penalty(&balanced_counts(0.0, 0.0, 0.0)).get(),
            0.0
        );
        assert_eq!(
            allele_balance_penalty(&balanced_counts(10.0, 0.0, 5.0)).get(),
            0.0
        );
    }

    /// **Two or three variant fragments are charged nothing, however many reference reads stand
    /// beside them** ([`ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`]). Two variant reads beside eleven
    /// reference reads, at a heterozygous expectation, is the 10× site the step exists for: charged
    /// 16.5 Phred before it. Three in sixty, and two in three hundred, are charged nothing too: the
    /// step is a count, not a share.
    #[test]
    fn two_or_three_variant_fragments_are_charged_nothing() {
        for (reference, alternative) in [(11.0, 2.0), (57.0, 3.0), (300.0, 2.0)] {
            let total = reference + alternative;
            let counts = balanced_counts(reference, alternative, total / 2.0);
            assert_eq!(
                allele_balance_penalty(&counts).get(),
                0.0,
                "{alternative} variant fragments of {total} reads at a heterozygous expectation"
            );
        }
        // What the step takes away: the same split weighed by the tail directly.
        let unstepped = two_sided_binomial_tail_phred(2.0, 13.0, 0.5);
        assert!(
            (unstepped - 16.5).abs() < 0.1,
            "two reads of thirteen against a half would be charged {unstepped}"
        );
    }

    /// **One fragment is charged in full, whether it is one read or an overlapping pair's two.**
    /// Two variant reads that are the mates of one fragment are one molecule: a sequencing error
    /// inside it shows in both. Counted as reads, the first version of the step exempted them, and
    /// they were 150 of the 220 false SNPs it added on HG002 chromosome 20 at 10×.
    #[test]
    fn one_variant_fragment_is_charged_however_many_reads_show_it() {
        for alternative_reads in [1.0, 2.0] {
            let mut counts =
                balanced_counts(11.0, alternative_reads, (11.0 + alternative_reads) / 2.0);
            counts.alternative_fragments = 1.0;
            let tail =
                two_sided_binomial_tail_phred(alternative_reads, 11.0 + alternative_reads, 0.5);
            assert!(
                (f64::from(allele_balance_penalty(&counts).get()) - tail).abs() < 1e-3,
                "{alternative_reads} reads from one fragment are charged the full tail, {tail}"
            );
        }
    }

    /// **The step counts fragments, so an overlapping pair does not push a site past it.** Four
    /// variant reads from three fragments (one pair overlapping the site) are exempt; four from
    /// four fragments are charged in full, as before the step.
    #[test]
    fn the_step_counts_fragments_not_reads() {
        let mut paired = balanced_counts(56.0, 4.0, 30.0);
        paired.alternative_fragments = 3.0;
        assert_eq!(allele_balance_penalty(&paired).get(), 0.0);
        let unpaired = balanced_counts(56.0, 4.0, 30.0);
        let tail = two_sided_binomial_tail_phred(4.0, 60.0, 0.5);
        assert!(tail > 30.0, "four reads of sixty against a half: {tail}");
        assert!(
            (f64::from(allele_balance_penalty(&unpaired).get()) - tail).abs() < 1e-3,
            "four variant fragments are charged the full tail"
        );
    }

    /// **A homozygous carrier keeps the penalty.** With inbreeding fitted near one, a sample with
    /// three variant reads beside four reference reads is called homozygous; its call expects all
    /// seven to carry the variant, and that deficit is the evidence against it. One such carrier
    /// among sixty samples of twenty reference reads each: charged, step or not.
    #[test]
    fn a_homozygous_carrier_keeps_the_penalty() {
        let reference = 4.0 + 59.0 * 20.0;
        let mut counts = balanced_counts(reference, 3.0, 7.0);
        counts.homozygous_carriers = 1.0;
        let tail = two_sided_binomial_tail_phred(3.0, reference + 3.0, 7.0 / (reference + 3.0));
        assert!(
            tail > 3.0,
            "three of seven expected, among {reference} reads: {tail}"
        );
        assert!(
            (f64::from(allele_balance_penalty(&counts).get()) - tail).abs() < 1e-3,
            "a homozygous carrier is charged the full tail"
        );
        counts.homozygous_carriers = 0.0;
        assert_eq!(allele_balance_penalty(&counts).get(), 0.0);
    }

    /// **The step reads the cohort's pooled count, so an artifact spread thinly over many
    /// samples still pays.** Two variant reads in each of fifty samples, of twenty reads each,
    /// with every sample called heterozygous: 100 alternative reads of 1,000 where the calls
    /// expect 500. Each sample alone would fall under the step; the cohort does not.
    #[test]
    fn an_artifact_at_two_reads_a_sample_across_a_cohort_still_pays() {
        let counts = balanced_counts(900.0, 100.0, 500.0);
        assert!(
            allele_balance_penalty(&counts).get() > 100.0,
            "a hundred pooled alternative reads of a thousand against an expected five hundred"
        );
    }

    // -----------------------------------------------------------------------------------
    // The strand and read-position test
    // -----------------------------------------------------------------------------------

    /// A locus whose reference reads split evenly on both axes, with the alternative reads'
    /// two counts given, so a fixture says only what it is about.
    fn strand_counts(
        reference_reads: f64,
        alternative_reads: f64,
        alternative_forward_reads: f64,
        alternative_placed_left_reads: f64,
    ) -> ArtifactTestCounts {
        ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads,
            reference_forward_reads: reference_reads / 2.0,
            reference_placed_left_reads: reference_reads / 2.0,
            alternative_reads,
            alternative_forward_reads,
            alternative_placed_left_reads,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: alternative_reads,
            homozygous_carriers: 0.0,
            total_reads: reference_reads + alternative_reads,
            // Whatever the called genotypes expect is the other test's business; a value that
            // matches the split keeps this fixture from being about two things at once.
            genotype_expected_alternative_reads: alternative_reads,
        }
    }

    /// **Alternative reads drawn as evenly as the reference reads cost nothing.** Twenty of
    /// forty on each axis, against reference reads split down the middle — the ordinary case.
    #[test]
    fn alternative_reads_as_evenly_drawn_as_the_reference_cost_nothing() {
        let counts = strand_counts(60.0, 40.0, 20.0, 20.0);
        assert_eq!(strand_and_read_position_penalty(&counts).get(), 0.0);
    }

    /// **Forty alternative reads all on one strand are charged the weight times their tail**,
    /// where the reference reads at the same site split evenly — the artifact shape the test is
    /// named for. The expectation is a beta of the 30 forward and 30 reverse reference reads plus
    /// the prior's 5 and 5.
    #[test]
    fn a_one_strand_pile_up_at_depth_is_charged_the_weight_times_its_tail() {
        let counts = strand_counts(60.0, 40.0, 40.0, 20.0);
        let penalty = f64::from(strand_and_read_position_penalty(&counts).get());
        let tail = beta_binomial_two_sided_tail_phred(40.0, 40.0, 35.0, 35.0);
        assert!(tail > 50.0, "forty of forty against an even split: {tail}");
        assert!(
            (penalty - STRAND_PENALTY_WEIGHT * tail).abs() < 0.01,
            "{penalty} against {} × {tail}",
            STRAND_PENALTY_WEIGHT
        );
    }

    /// **Either axis alone is enough to charge a site.** The same forty reads, once all on one
    /// strand and once split by strand but all placed left, are both charged heavily.
    #[test]
    fn either_axis_alone_is_enough_to_charge_a_site() {
        let by_strand = strand_and_read_position_penalty(&strand_counts(60.0, 40.0, 40.0, 20.0));
        let by_position = strand_and_read_position_penalty(&strand_counts(60.0, 40.0, 20.0, 40.0));
        assert!(by_strand.get() > 100.0, "{by_strand:?}");
        assert!(by_position.get() > 100.0, "{by_position:?}");
    }

    /// **Three alternative reads on one strand are charged exactly nothing, five are charged half,
    /// and seven in full.**
    ///
    /// This is the ramp, and it is the reason the test can be kept at all. Without it, three reads
    /// landing on one strand by chance — one time in four at an even split — took genuine
    /// low-coverage heterozygotes for artifacts, which is harmless where the baseline is in the
    /// hundreds and fatal at 5×.
    #[test]
    fn the_ramp_charges_nothing_at_three_reads_and_half_at_five() {
        let three = strand_and_read_position_penalty(&strand_counts(60.0, 3.0, 3.0, 1.5));
        assert_eq!(three.get(), 0.0);

        let five_counts = strand_counts(60.0, 5.0, 5.0, 2.5);
        let five = f64::from(strand_and_read_position_penalty(&five_counts).get());
        let five_unramped =
            STRAND_PENALTY_WEIGHT * strand_and_read_position_tail_phred(&five_counts);
        assert!(five_unramped > 0.0);
        assert!(
            (five - five_unramped / 2.0).abs() < 0.01,
            "five reads sit halfway along the ramp from three to seven: {five} against \
             {five_unramped}"
        );

        let seven_counts = strand_counts(60.0, 7.0, 7.0, 3.5);
        let seven = f64::from(strand_and_read_position_penalty(&seven_counts).get());
        assert!(
            (seven - STRAND_PENALTY_WEIGHT * strand_and_read_position_tail_phred(&seven_counts))
                .abs()
                < 0.01,
            "seven reads are the top of the ramp and pay in full: {seven}"
        );
    }

    /// **A site whose reference reads are one-sided charges its alternative reads little for
    /// it.** Every one of 60 reference reads on the forward strand and every one of 40 alternative
    /// reads too: the expectation comes from the reference reads, so the alternative reads look
    /// nearly as expected. Not exactly — the prior's ten reads at an even split pull the expected
    /// share a little below one — but a few dozen Phred, where comparing against a fixed one half
    /// would charge hundreds.
    #[test]
    fn a_one_sided_site_charges_little_when_both_alleles_lean_the_same_way() {
        let counts = counts_with((60.0, 60.0, 30.0), (40.0, 40.0, 20.0));
        let penalty = f64::from(strand_and_read_position_penalty(&counts).get());
        let against_a_fixed_half =
            STRAND_PENALTY_WEIGHT * two_sided_binomial_tail_phred(40.0, 40.0, 0.5);
        assert!(penalty < 40.0, "{penalty}");
        assert!(against_a_fixed_half > 400.0, "{against_a_fixed_half}");
    }

    /// **A locus with no reference reads falls back to the prior**: an even split for strand, the
    /// site's own share for read position. Alternative reads drawn evenly cost nothing.
    #[test]
    fn no_reference_reads_falls_back_to_the_prior() {
        let counts = strand_counts(0.0, 40.0, 20.0, 20.0);
        assert_eq!(strand_and_read_position_penalty(&counts).get(), 0.0);
    }

    /// **One alternative read on the other strand, at a site whose every reference read leans
    /// one way, is a small charge** — the case production's clamp existed for; the prior covers it
    /// now, and nothing reaches the tail's floor.
    #[test]
    fn one_read_against_a_wholly_one_sided_site_is_a_small_charge() {
        let counts = counts_with((60.0, 60.0, 30.0), (40.0, 39.0, 20.0));
        let penalty = f64::from(strand_and_read_position_penalty(&counts).get());
        assert!(penalty.is_finite() && penalty < 40.0, "{penalty}");
    }

    /// **A locus with no alternative reads is charged nothing.** As with the other test, no such
    /// summary reaches here from a run; this is where the division by zero would be.
    #[test]
    fn a_locus_with_no_alternative_reads_is_charged_nothing_by_the_strand_test() {
        assert_eq!(
            strand_and_read_position_penalty(&strand_counts(60.0, 0.0, 0.0, 0.0)).get(),
            0.0
        );
    }

    // -----------------------------------------------------------------------------------
    // The subtraction
    // -----------------------------------------------------------------------------------

    /// **A clean locus keeps its quality exactly.** Forty alternative reads where the genotypes
    /// expect forty, drawn as evenly as the reference reads: both tests charge nothing and the
    /// baseline comes back unchanged. This is the ordinary case, and *unchanged* has to mean the
    /// same bits rather than nearly — a correction that shaved a fraction of a Phred off every
    /// clean site would move a genome's worth of calls across a threshold.
    #[test]
    fn a_clean_locus_keeps_its_quality_exactly() {
        let baseline = Phred::try_new(742.5).expect("a quality");
        let (corrected, penalties) =
            correct_site_quality(baseline, &strand_counts(60.0, 40.0, 20.0, 20.0), 0.0);
        assert_eq!(corrected, baseline);
        assert_eq!(penalties.allele_balance.get(), 0.0);
        assert_eq!(penalties.strand_and_read_position.get(), 0.0);
    }

    /// **The two penalties are summed, and the baseline is recoverable from what comes back.**
    /// A locus failing both tests — one read in five carrying the alternative where the
    /// genotypes say half should, *and* every one of them on the same strand — is charged both,
    /// and `corrected + balance + strand` returns the baseline.
    ///
    /// That recoverability is the reason nothing needs a second quality field to hold the
    /// baseline in (§3.5).
    #[test]
    fn a_locus_failing_both_tests_is_charged_both_and_the_baseline_is_recoverable() {
        let counts = ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads: 400.0,
            reference_forward_reads: 200.0,
            reference_placed_left_reads: 200.0,
            alternative_reads: 100.0,
            alternative_forward_reads: 100.0,
            alternative_placed_left_reads: 50.0,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: 100.0,
            homozygous_carriers: 0.0,
            total_reads: 500.0,
            genotype_expected_alternative_reads: 250.0,
        };
        let baseline = Phred::try_new(5000.0).expect("a quality");
        let (corrected, penalties) = correct_site_quality(baseline, &counts, 0.0);
        assert!(penalties.allele_balance.get() > 0.0);
        assert!(penalties.strand_and_read_position.get() > 0.0);

        let recovered = f64::from(corrected.get())
            + f64::from(penalties.allele_balance.get())
            + f64::from(penalties.strand_and_read_position.get());
        assert!(
            (recovered - 5000.0).abs() < 0.01,
            "the baseline is the corrected quality plus the two penalties: {recovered}"
        );
    }

    /// **Penalties larger than the baseline floor at zero rather than going negative.** A
    /// low-quality site that also fails both tests is the case, and a [`Phred`] has no negative
    /// value to give it — so the subtraction is floored where it is done rather than where it is
    /// read.
    ///
    /// The baseline is *not* recoverable here, and that is the deliberate exception: a site whose
    /// penalties exceed its baseline is one no threshold would keep.
    #[test]
    fn penalties_larger_than_the_baseline_floor_at_zero() {
        let counts = ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads: 400.0,
            reference_forward_reads: 200.0,
            reference_placed_left_reads: 200.0,
            alternative_reads: 100.0,
            alternative_forward_reads: 100.0,
            alternative_placed_left_reads: 50.0,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: 100.0,
            homozygous_carriers: 0.0,
            total_reads: 500.0,
            genotype_expected_alternative_reads: 250.0,
        };
        let (corrected, penalties) =
            correct_site_quality(Phred::try_new(30.0).expect("a weak quality"), &counts, 0.0);
        assert_eq!(corrected.get(), 0.0);
        assert!(
            f64::from(penalties.allele_balance.get())
                + f64::from(penalties.strand_and_read_position.get())
                > 30.0,
            "the fixture has to charge more than the baseline for this to be about the floor"
        );
    }

    /// **What comes back is what the two tests give, not a second computation of them.** A
    /// correction that re-derived either penalty could drift from the function that names it;
    /// this pins that the pair is assembled from the two published functions.
    #[test]
    fn the_pair_that_comes_back_is_what_the_two_tests_charge() {
        let counts = strand_counts(60.0, 40.0, 38.0, 20.0);
        let (_, penalties) =
            correct_site_quality(Phred::try_new(500.0).expect("a quality"), &counts, 0.0);
        assert_eq!(penalties.allele_balance, allele_balance_penalty(&counts));
        assert_eq!(
            penalties.strand_and_read_position,
            strand_and_read_position_penalty(&counts)
        );
    }

    /// **Two penalties, and neither can be negative or infinite**, because both are [`Phred`].
    /// The type is the check; this pins that the fields keep it rather than becoming bare
    /// `f64`s the day someone finds the conversions tiresome.
    #[test]
    fn a_penalty_pair_is_two_phreds() {
        let penalties = ArtifactPenalties {
            allele_balance: Phred::try_new(12.5).expect("a quality"),
            strand_and_read_position: Phred::try_new(0.0).expect("no penalty"),
            low_base_quality: None,
        };
        assert_eq!(penalties.allele_balance.get(), 12.5);
        assert_eq!(penalties.strand_and_read_position.get(), 0.0);
    }

    /// Counts with every field named, for the strand-bias tests: reference reads, of them
    /// forward and placed left; alternative reads, of them forward and placed left.
    fn counts_with(reference: (f64, f64, f64), alternative: (f64, f64, f64)) -> ArtifactTestCounts {
        ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads: reference.0,
            reference_forward_reads: reference.1,
            reference_placed_left_reads: reference.2,
            alternative_reads: alternative.0,
            alternative_forward_reads: alternative.1,
            alternative_placed_left_reads: alternative.2,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: alternative.0,
            homozygous_carriers: 0.0,
            total_reads: reference.0 + alternative.0,
            genotype_expected_alternative_reads: alternative.0,
        }
    }

    // -------------------------------------------------------------------------------------
    // The tests as odds (spec site_quality_artifact_odds.md §2.3's worked sites)
    // -------------------------------------------------------------------------------------

    /// A heterozygote's counts: the expected variant reads are half the depth.
    fn heterozygote(
        reference: (f64, f64, f64),
        alternative: (f64, f64, f64),
    ) -> ArtifactTestCounts {
        ArtifactTestCounts {
            genotype_expected_alternative_reads: (reference.0 + alternative.0) / 2.0,
            ..counts_with(reference, alternative)
        }
    }

    const RATES: [f64; 4] = [0.01; 4];

    /// **The lost heterozygote** of spec §1.1 (HG002 + 10 % HG003, chr1:61,775,301): ten A reads,
    /// 5 forward and 3 placed left, beside 27 G reads, 12 forward and 20 placed left. The spec's
    /// factors are 0.29, 4.6 and 21 for strand, read position and allele balance, and the
    /// corrected quality 6.8 from 46.1, where the penalties took it to 0.
    #[test]
    fn the_lost_heterozygote_keeps_a_low_but_written_quality() {
        let counts = heterozygote((27.0, 12.0, 20.0), (10.0, 5.0, 3.0));
        let factors = score_artifact_bayes_factors(&counts, false);
        let [Some(balance), Some(strand), Some(position), None] = factors else {
            panic!("three kinds apply: {factors:?}");
        };
        assert!(
            (float::exp(strand) - 0.29).abs() < 0.02,
            "strand {}",
            float::exp(strand)
        );
        assert!(
            (float::exp(position) - 4.57).abs() < 0.1,
            "position {}",
            float::exp(position)
        );
        assert!(
            (float::exp(balance) - 18.3).abs() < 0.5, // 1,000 reads' weight, not a pure binomial's 20.7
            "balance {}",
            float::exp(balance)
        );
        let baseline = Phred::try_new(46.1).unwrap();
        let (corrected, _) = correct_site_quality_by_odds(baseline, &counts, false, &RATES);
        assert!(
            (corrected.get() - 6.8).abs() < 0.4,
            "corrected {}",
            corrected.get()
        );
    }

    /// **The deep one-sided artifact** the strand weight of 4 was set for (HG004 300x,
    /// chr3:107,848,623): all 61 variant reads forward against 33 of 132 reference reads. Its
    /// strand factor is about 1.8 × 10²⁴ and the site goes to zero from a baseline of 440.
    #[test]
    fn a_deep_one_sided_site_goes_to_zero() {
        let counts = heterozygote((132.0, 33.0, 66.0), (61.0, 61.0, 30.5));
        let strand = score_artifact_bayes_factors(&counts, false)[1].unwrap();
        assert!(
            (strand - float::ln(1.78e24)).abs() < 0.5,
            "ln strand {strand}"
        );
        let (corrected, _) =
            correct_site_quality_by_odds(Phred::try_new(440.0).unwrap(), &counts, false, &RATES);
        assert!(corrected.get() < 0.01, "corrected {}", corrected.get());
    }

    /// **A heterozygote with 2 variant reads beside 9 reference reads** is what the
    /// allele-balance step exempts by hand. Its factor is about 6, so the odds take a few Phred
    /// at most: from a baseline of 18 to about 11.
    #[test]
    fn two_variant_reads_beside_nine_cost_a_few_phred() {
        let counts = heterozygote((9.0, 4.5, 4.5), (2.0, 1.0, 1.0));
        let balance = score_artifact_bayes_factors(&counts, false)[0].unwrap();
        assert!(
            (float::exp(balance) - 6.09).abs() < 0.5,
            "balance {}",
            float::exp(balance)
        );
        let (corrected, _) =
            correct_site_quality_by_odds(Phred::try_new(18.0).unwrap(), &counts, false, &RATES);
        assert!(
            (corrected.get() - 11.0).abs() < 1.0,
            "corrected {}",
            corrected.get()
        );
    }

    /// **At two or three variant reads no kind can favour an artifact much**: no factor above 3,
    /// whatever the split.
    #[test]
    fn at_two_or_three_variant_reads_no_factor_is_large() {
        for (alternative, forward, left) in [(2.0, 2.0, 2.0), (2.0, 0.0, 1.0), (3.0, 3.0, 0.0)] {
            let counts = heterozygote((4.0, 2.0, 2.0), (alternative, forward, left));
            for factor in score_artifact_bayes_factors(&counts, true)
                .into_iter()
                .flatten()
            {
                assert!(
                    factor < float::ln(3.0),
                    "{factor} at {alternative}, {forward}, {left}"
                );
            }
        }
    }

    /// **The cap keeps a pooled mild imbalance real**: 2,000 variant reads 53 % forward beside
    /// 20,000 reference reads at 50 % favour the real explanation; at 70 % the artifact, by e^53.
    #[test]
    fn the_cap_keeps_a_pooled_mild_imbalance_real() {
        let mild = heterozygote((20_000.0, 10_000.0, 10_000.0), (2_000.0, 1_060.0, 1_000.0));
        assert!(score_artifact_bayes_factors(&mild, false)[1].unwrap() < 0.0);
        let strong = heterozygote((20_000.0, 10_000.0, 10_000.0), (2_000.0, 1_400.0, 1_000.0));
        let strand = score_artifact_bayes_factors(&strong, false)[1].unwrap();
        assert!((strand - 53.1).abs() < 1.0, "ln strand {strand}");
    }

    /// **The corrected quality never exceeds the baseline**; a site with a normal shape keeps
    /// nearly all of a low one, and **a high one is held near what the shape can rule out**: at 30
    /// reads, about 20 Phred with four kinds at a rate of 1 in 100 (spec §2).
    #[test]
    fn the_odds_never_raise_the_quality_and_spare_a_normal_shape() {
        let counts = heterozygote((15.0, 7.0, 8.0), (15.0, 8.0, 7.0));
        for baseline in [0.0, 3.0, 30.0, 300.0, 3000.0] {
            let (corrected, _) = correct_site_quality_by_odds(
                Phred::try_new(baseline).unwrap(),
                &counts,
                true,
                &RATES,
            );
            assert!(corrected.get() <= baseline);
            if baseline <= 3.0 {
                assert!(
                    baseline - corrected.get() < 0.5,
                    "{baseline} → {}",
                    corrected.get()
                );
            } else {
                assert!(corrected.get() > 15.0, "{baseline} → {}", corrected.get());
            }
        }
    }

    /// **Low base quality charges only an excess**: variant reads as clean as the reference
    /// reads favour the real explanation, and 8 of 10 low-quality ones the artifact.
    #[test]
    fn low_base_quality_favours_the_artifact_only_for_an_excess() {
        let mut counts = heterozygote((20.0, 10.0, 10.0), (10.0, 5.0, 5.0));
        counts.reference_low_quality_reads = 1.0;
        counts.alternative_low_quality_reads = 0.0;
        assert!(score_artifact_bayes_factors(&counts, true)[3].unwrap() < 0.0);
        counts.alternative_low_quality_reads = 8.0;
        assert!(score_artifact_bayes_factors(&counts, true)[3].unwrap() > 5.0);
    }

    // -------------------------------------------------------------------------------------
    // The expectation as an estimate: the beta-binomial tail, and the cases it was built for
    // -------------------------------------------------------------------------------------

    /// **The naive beta-binomial tail**, every outcome summed — the oracle for the two binary
    /// searches and the truncated flank sums.
    fn exact_beta_binomial_tail_phred(observed: u64, total: u64, alpha: f64, beta: f64) -> f64 {
        let distribution = BetaBinomial::new(total, alpha, beta);
        let threshold = distribution.ln_probability(observed) + 1e-7;
        let tail: f64 = (0..=total)
            .map(|k| distribution.ln_probability(k))
            .filter(|&l| l <= threshold)
            .map(float::exp)
            .sum();
        (-10.0 * float::log10(tail.clamp(1e-300, 1.0))).max(0.0)
    }

    /// **The searched and truncated tail agrees with the full sum**, across read totals, every
    /// outcome, and beta parameters from the J-shaped (one below one) to the concentrated — the
    /// shapes [`strand_and_read_position_penalty`] produces.
    #[test]
    fn the_beta_binomial_tail_agrees_with_the_full_sum() {
        for total in [1_u64, 2, 5, 17, 60, 233] {
            for (alpha, beta) in [
                (5.0, 5.0),
                (38.0, 104.0),
                (0.05, 9.95),
                (9.95, 0.05),
                (140.0, 2.0),
            ] {
                for observed in 0..=total {
                    let fast = beta_binomial_two_sided_tail_phred(
                        observed as f64,
                        total as f64,
                        alpha,
                        beta,
                    );
                    let exact = exact_beta_binomial_tail_phred(observed, total, alpha, beta);
                    assert!(
                        (fast - exact).abs() < 1e-6 * exact.max(1.0),
                        "{observed} of {total} at Beta({alpha}, {beta}): {fast} against {exact}",
                    );
                }
            }
        }
    }

    /// **A fractional count has no jump at a half**, the case SL4.0ch07:48298526 hit: 56.5 of 57
    /// placed-left reads, against a share near one. Rounded, a last bit either side of the half
    /// was the difference between no penalty and 17.8 Phred after the weight.
    #[test]
    fn a_count_either_side_of_a_half_gets_nearly_the_same_tail() {
        let (alpha, beta) = (588.2 + 9.9, 4.8 + 0.1);
        let just_below = beta_binomial_two_sided_tail_phred(56.5 - 1e-7, 57.0, alpha, beta);
        let just_above = beta_binomial_two_sided_tail_phred(56.5 + 1e-7, 57.0, alpha, beta);
        assert!(
            (just_below - just_above).abs() < 1e-5,
            "{just_below} against {just_above}"
        );
        let whole_below = beta_binomial_two_sided_tail_phred(56.0, 57.0, alpha, beta);
        let whole_above = beta_binomial_two_sided_tail_phred(57.0, 57.0, alpha, beta);
        let half = beta_binomial_two_sided_tail_phred(56.5, 57.0, alpha, beta);
        assert!(
            (half - (whole_below + whole_above) / 2.0).abs() < 1e-9,
            "halfway between {whole_below} and {whole_above}: {half}"
        );
    }

    /// **Swapping every read's strand mirrors the count and the distribution, and the tail does
    /// not move** — fractions included, which rounding broke: a half rounded up on both strands.
    #[test]
    fn a_mirrored_fractional_count_gets_the_same_tail() {
        for (observed, total, alpha, beta) in [
            (12.5, 30.0, 40.0, 25.0),
            (2.25, 7.0, 5.0, 5.0),
            (56.5, 57.0, 598.1, 4.9),
            (0.4, 3.0, 9.95, 0.05),
        ] {
            let as_read = beta_binomial_two_sided_tail_phred(observed, total, alpha, beta);
            let swapped = beta_binomial_two_sided_tail_phred(total - observed, total, beta, alpha);
            assert!(
                (as_read - swapped).abs() < 1e-6 * as_read.max(1.0),
                "{observed} of {total} at Beta({alpha}, {beta}): {as_read} against {swapped}"
            );
        }
    }

    /// **A homozygous-variant site with no reference reads is charged little.** 247 variant
    /// reads, 125 forward and 245 placed left, the shape of GIAB HG002 chr1:4909882 at 300× when
    /// placed left meant started left of the site (until 2026-11-01). Production's penalty charged
    /// that shape hundreds of Phred, because with no reference read it assumed half the reads are
    /// placed left; its baseline was in the thousands, so the call survived, but only by its
    /// size.
    #[test]
    fn a_homozygous_site_with_no_reference_reads_is_charged_little() {
        let counts = counts_with((0.0, 0.0, 0.0), (247.0, 125.0, 245.0));
        let penalty = strand_and_read_position_penalty(&counts).get();
        assert!(penalty < 40.0, "{penalty}");
    }

    /// **With no reference read at all, variant reads on one strand are still weighed, against
    /// the prior alone**: an even split worth [`EXPECTED_SHARE_PRIOR_READS`] reads. Seven of seven
    /// forward has a chance of 29 in 1,000 under it, 58 in 1,000 for either strand, which is a
    /// Phred of 12.4 and a penalty of four times that. What a site where every carrier is
    /// homozygous and only seven reads deep is charged.
    #[test]
    fn seven_variant_reads_on_one_strand_and_no_reference_read_cost_about_fifty() {
        let counts = counts_with((0.0, 0.0, 0.0), (7.0, 7.0, 3.5));
        let penalty = strand_and_read_position_penalty(&counts).get();
        assert!((penalty - 49.55).abs() < 0.1, "{penalty}");
    }

    /// **One reference read does not set the expectation.** It is forward, and half of 200
    /// variant reads are: production clamped the expected share to 99 in 100 and charged
    /// hundreds; here the one read moves an even prior a little.
    #[test]
    fn one_reference_read_does_not_set_the_expectation() {
        let counts = counts_with((1.0, 1.0, 1.0), (200.0, 100.0, 199.0));
        let penalty = strand_and_read_position_penalty(&counts).get();
        assert!(penalty < 40.0, "{penalty}");
    }

    /// **Variant reads all on one strand, against reference reads on both, are charged more than
    /// their site quality** — GIAB HG004 chr3:107848623 at 300×: 61 of 61 variant reads forward,
    /// 33 of 132 reference reads, a baseline of about 440 Phred. The penalty at weight one was 367
    /// and the site was written; at [`STRAND_PENALTY_WEIGHT`] it is not.
    #[test]
    fn variant_reads_on_one_strand_against_reference_reads_on_both_outweigh_their_quality() {
        let counts = counts_with((132.0, 33.0, 131.0), (61.0, 61.0, 61.0));
        let penalty = strand_and_read_position_penalty(&counts).get();
        assert!(penalty > 440.0, "{penalty}");
    }

    /// **A site whose few reference reads share the variant reads' strand is still weighed**,
    /// against the even prior — GIAB HG003 chr7:63498962 at 300×: every one of 7 reference and 26
    /// variant reads is forward. Production's penalty charged nothing there; this charges
    /// something, and far less than the one-strand pile-up above, because the reference reads
    /// agree with the variant reads.
    #[test]
    fn a_site_whose_few_reference_reads_share_the_strand_is_still_weighed() {
        let counts = counts_with((7.0, 7.0, 7.0), (26.0, 26.0, 26.0));
        let tail = strand_and_read_position_tail_phred(&counts);
        assert!(tail > 10.0 && tail < 40.0, "{tail}");
    }

    // -------------------------------------------------------------------------------------
    // The low-base-quality test
    // -------------------------------------------------------------------------------------

    /// Counts for the low-base-quality tests: reference reads and how many were low quality,
    /// alternative reads and how many were, strand and position fair.
    fn low_quality_counts(reference: (f64, f64), alternative: (f64, f64)) -> ArtifactTestCounts {
        ArtifactTestCounts {
            reference_low_quality_reads: reference.1,
            alternative_low_quality_reads: alternative.1,
            ..balanced_counts(reference.0, alternative.0, alternative.0)
        }
    }

    /// **chr20:62,817,001 on HG002 at 30×, in the shape it was written**: 22 alternative reads,
    /// 18 of them below Phred 20, against 7 reference reads with none. GIAB has no variant there.
    /// Off, the site keeps its quality of 88.8; at weight 1 the penalty takes it below the write
    /// threshold of 1.
    #[test]
    fn an_excess_of_low_quality_alternative_reads_is_charged_and_only_when_asked() {
        let counts = low_quality_counts((7.0, 0.0), (22.0, 18.0));
        let baseline = Phred::try_new(88.8).expect("a quality");
        let (off, penalties_off) = correct_site_quality(baseline, &counts, 0.0);
        assert_eq!(penalties_off.low_base_quality, None);
        assert_eq!(off, baseline);
        let (on, penalties_on) = correct_site_quality(baseline, &counts, 1.0);
        let charged = penalties_on.low_base_quality.expect("the test ran");
        assert!(charged.get() > 87.8, "{charged:?}");
        assert!(on.get() < 1.0, "{on:?}");
    }

    /// **A real heterozygote's reads are as good as the reference reads beside it, and the test
    /// charges nothing** — at 15 reads a side or 150, and where the site's reads are poor but the
    /// alternative reads are better than the reference reads.
    #[test]
    fn alternative_reads_no_worse_than_the_reference_reads_are_not_charged() {
        for (reference, alternative) in [
            ((15.0, 0.0), (15.0, 0.0)),
            ((150.0, 3.0), (150.0, 3.0)),
            ((20.0, 10.0), (20.0, 2.0)),
        ] {
            let counts = low_quality_counts(reference, alternative);
            assert_eq!(
                low_base_quality_penalty(&counts, 1.0).get(),
                0.0,
                "reference {reference:?}, alternative {alternative:?}"
            );
        }
    }

    /// **The cost of the prior, pinned so it is not mistaken for a defect**: where the reference
    /// reads are few and poor, the prior's 30 reads at 2 in 100 outweigh them, and a real variant
    /// whose reads are as poor as the reference reads is charged. Twenty reference reads, half
    /// below Phred 20, set an expected share of about 21 in 100, so nine poor reads in twenty
    /// alternative reads read as an excess (`low_base_quality.md` §4). At 300 a side the pull is
    /// from one half to 46 in 100.
    #[test]
    fn a_poor_site_with_few_reference_reads_is_charged_through_the_prior() {
        let counts = low_quality_counts((20.0, 10.0), (20.0, 9.0));
        let charged = low_base_quality_penalty(&counts, 1.0).get();
        assert!(charged > 10.0 && charged < 20.0, "{charged}");
        // At 300 reads a side, equal shares still draw a few Phred — where a real site's quality
        // is in the thousands.
        let counts = low_quality_counts((300.0, 150.0), (300.0, 150.0));
        let charged = low_base_quality_penalty(&counts, 1.0).get();
        assert!(charged > 0.0 && charged < 10.0, "{charged}");
    }

    /// **At three alternative reads or fewer the test has no power and charges nothing**, as the
    /// strand test does — even when every one of them is poor.
    #[test]
    fn three_poor_alternative_reads_are_not_charged() {
        let counts = low_quality_counts((3.0, 0.0), (3.0, 3.0));
        assert_eq!(low_base_quality_penalty(&counts, 4.0).get(), 0.0);
        let counts = low_quality_counts((3.0, 0.0), (5.0, 5.0));
        assert!(low_base_quality_penalty(&counts, 1.0).get() > 0.0);
    }

    /// **The upper tail against the naive sum over every outcome at or above the observed one.**
    #[test]
    fn the_upper_tail_matches_the_exact_sum() {
        for (observed, total, alpha, beta) in [
            (5, 10, 0.6, 29.4),
            (11, 13, 1.6, 36.4),
            (40, 300, 6.0, 294.0),
            (2, 2, 0.6, 29.4),
        ] {
            let distribution = BetaBinomial::new(total, alpha, beta);
            let exact: f64 = (observed..=total)
                .map(|k| float::exp(distribution.ln_probability(k)))
                .sum();
            let phred = beta_binomial_upper_tail_phred(observed as f64, total as f64, alpha, beta);
            let expected = -10.0 * float::log10(exact);
            assert!(
                (phred - expected).abs() < 1e-9 * expected.max(1.0),
                "{observed}/{total}: {phred} against {expected}"
            );
        }
    }

    /// **From one read to a cohort's worth, every penalty is a finite number that is not
    /// negative, and the corrected quality stays between zero and the uncorrected one.**
    ///
    /// The counts are pooled over the called samples, so a site in a cohort of thousands hands
    /// these functions hundreds of thousands of reads, and a site in one shallow sample hands
    /// them one. Every combination here is one a walk can produce: no reference reads (every
    /// carrier homozygous), no variant reads, exactly the three and the seven variant reads the
    /// strand and base-quality ramp turns on, all reads on one strand, every variant read of
    /// low quality, and genotypes that expect none, half, all or twice the variant reads seen.
    #[test]
    fn every_penalty_is_finite_from_one_read_to_a_cohorts_worth() {
        let read_counts = [0.0, 1.0, 3.0, 7.0, 30.0, 300_000.0];
        for reference_reads in read_counts {
            for alternative_reads in read_counts {
                for one_sided_share in [0.0, 0.5, 1.0] {
                    for expected_per_variant_read in [0.0, 0.5, 1.0, 2.0] {
                        for low_quality_share in [0.0, 1.0] {
                            let total_reads = reference_reads + alternative_reads;
                            let counts = ArtifactTestCounts {
                                primary_alternative: AlleleId(1),
                                reference_reads,
                                reference_forward_reads: reference_reads / 2.0,
                                reference_placed_left_reads: reference_reads / 2.0,
                                alternative_reads,
                                alternative_forward_reads: alternative_reads * one_sided_share,
                                alternative_placed_left_reads: alternative_reads
                                    * (1.0 - one_sided_share),
                                reference_low_quality_reads: 0.0,
                                alternative_low_quality_reads: alternative_reads
                                    * low_quality_share,
                                alternative_fragments: alternative_reads,
                                homozygous_carriers: 0.0,
                                total_reads,
                                genotype_expected_alternative_reads: (alternative_reads
                                    * expected_per_variant_read)
                                    .min(total_reads),
                            };
                            for baseline in [0.0_f32, 40.0, 30_000.0] {
                                let baseline = Phred::try_new(baseline).unwrap();
                                let (corrected, penalties) =
                                    correct_site_quality(baseline, &counts, 1.0);
                                let each = [
                                    penalties.allele_balance.get(),
                                    penalties.strand_and_read_position.get(),
                                    penalties.low_base_quality.unwrap().get(),
                                ];
                                assert!(
                                    each.iter().all(|p| p.is_finite() && *p >= 0.0),
                                    "{counts:?}: penalties {each:?}"
                                );
                                assert!(
                                    corrected.get() >= 0.0 && corrected.get() <= baseline.get(),
                                    "{counts:?}: {baseline:?} corrected to {corrected:?}"
                                );
                                if alternative_reads <= BIAS_RAMP_NO_POWER_BELOW {
                                    assert_eq!(
                                        (each[1], each[2]),
                                        (0.0, 0.0),
                                        "{counts:?}: three variant reads or fewer are charged \
                                         for neither their strand nor their base quality"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
    mod review_2026_12_25 {
        use super::*;

        /// **A count that is not whole is weighed between the whole counts either side, in
        /// proportion to how near each is**, and a count above the total is the total. A
        /// quarter of the way from 3 to 4 placed-left reads of 20 takes three quarters of the
        /// tail at 3 and one quarter of the tail at 4.
        #[test]
        fn a_fractional_count_is_weighed_towards_the_nearer_whole_count() {
            let tail = |observed: f64| beta_binomial_two_sided_tail_phred(observed, 20.0, 30.0, 20.0);
            let (at_3, at_4) = (tail(3.0), tail(4.0));
            assert!(at_3 > at_4 + 1.0 && at_4 > 0.0, "{at_3} and {at_4}");
            let want = 0.75 * at_3 + 0.25 * at_4;
            assert!((tail(3.25) - want).abs() < 1e-9, "{} against {want}", tail(3.25));
            assert_eq!(tail(23.0).to_bits(), tail(20.0).to_bits());
        }

        /// **The two-sided binomial tail by hand, and a count that is not whole rounded to the
        /// nearest.** Three of ten at one half: every count no more likely than three is 0 to 3
        /// and 7 to 10, `2·(1 + 10 + 45 + 120) / 1024` = 0.34375. 2.6 of ten is three of ten.
        #[test]
        fn the_two_sided_binomial_tail_is_the_one_worked_by_hand() {
            assert!((two_sided_binomial_tail(3.0, 10.0, 0.5) - 0.34375).abs() < 1e-12);
            assert!((two_sided_binomial_tail(2.6, 10.0, 0.5) - 0.34375).abs() < 1e-12);
            assert!((two_sided_binomial_tail(7.0, 10.0, 0.5) - 0.34375).abs() < 1e-12);
            // Half a read is no reads to test.
            assert_eq!(two_sided_binomial_tail(0.6, 0.6, 0.5), 1.0);
        }

        /// **The upper tail of a beta-binomial by hand.** Under a flat beta every count of 0 to
        /// 9 is as likely as another, so eight or more of nine have chance 2 in 10, 6.99 Phred,
        /// and 7.6 reads are eight. Under Beta(5, 1) and ten reads, all ten have chance
        /// `5/15` and nine `10·5·B(14, 2)` = 5/21: nine or more is 0.571, more than a half and
        /// charged nothing; all ten is a third, 4.77 Phred.
        #[test]
        fn the_upper_beta_binomial_tail_is_the_one_worked_by_hand() {
            let two_in_ten = -10.0 * float::log10(0.2);
            assert!((beta_binomial_upper_tail_phred(8.0, 9.0, 1.0, 1.0) - two_in_ten).abs() < 1e-9);
            assert!((beta_binomial_upper_tail_phred(7.6, 9.0, 1.0, 1.0) - two_in_ten).abs() < 1e-9);
            assert_eq!(beta_binomial_upper_tail_phred(9.0, 10.0, 5.0, 1.0), 0.0);
            let a_third = -10.0 * float::log10(1.0 / 3.0);
            let got = beta_binomial_upper_tail_phred(10.0, 10.0, 5.0, 1.0);
            assert!((got - a_third).abs() < 1e-9, "{got} against {a_third}");
        }

        /// **The corrected quality from the factors, by the spec's formula.** With factors
        /// `B_i` for the kinds that apply and prior rates `r_i`, the chance the reads are an
        /// artifact given their shape is `Σ r_i·B_i / (1 − Σ r_i + Σ r_i·B_i)`, the sums over
        /// the kinds that apply only; the site is wrong when no sample carries the variant or
        /// when one does and the reads are an artifact, `w = n + (1 − n)·A`. A low baseline
        /// (Phred 3, `n` = 0.5) is where the `(1 − n)` shows, and unequal rates with the
        /// low-base-quality kind off are where a rate that does not apply would show.
        #[test]
        fn the_corrected_quality_is_the_spec_s_formula_on_the_factors() {
            let rates = [0.02, 0.05, 0.01, 0.3];
            let counts = heterozygote((27.0, 12.0, 20.0), (10.0, 5.0, 3.0));
            for low_base_quality_on in [false, true] {
                let factors = score_artifact_bayes_factors(&counts, low_base_quality_on);
                let (mut weighted, mut applying) = (0.0, 0.0);
                let mut posterior_odds = [0.0; 4];
                for i in 0..4 {
                    if let Some(ln_factor) = factors[i] {
                        posterior_odds[i] = rates[i] * float::exp(ln_factor);
                        weighted += posterior_odds[i];
                        applying += rates[i];
                    }
                }
                assert_eq!(factors[3].is_some(), low_base_quality_on);
                let artifact = weighted / (1.0 - applying + weighted);
                for baseline in [3.0_f32, 46.1] {
                    let no_carrier = float::powf(10.0, -f64::from(baseline) / 10.0);
                    let wrong = no_carrier + (1.0 - no_carrier) * artifact;
                    let want = -10.0 * float::log10(wrong);
                    let (corrected, penalties) = correct_site_quality_by_odds(
                        Phred::try_new(baseline).unwrap(),
                        &counts,
                        low_base_quality_on,
                        &rates,
                    );
                    assert!(
                        (f64::from(corrected.get()) - want).abs() < 1e-3,
                        "baseline {baseline}: {} against {want}",
                        corrected.get()
                    );
                    // Each kind's own quality: the Phred of one minus its share of the whole.
                    let kind = |i: usize| {
                        -10.0 * float::log10(1.0 - posterior_odds[i] / (1.0 - applying + weighted))
                    };
                    assert!((f64::from(penalties.allele_balance.get()) - kind(0)).abs() < 1e-3);
                    let larger = kind(1).max(kind(2));
                    assert!(kind(2) > kind(1) + 0.01, "read position is the larger here");
                    assert!(
                        (f64::from(penalties.strand_and_read_position.get()) - larger).abs() < 1e-3,
                        "{} against {larger}",
                        penalties.strand_and_read_position.get()
                    );
                }
            }
        }
    }
}
