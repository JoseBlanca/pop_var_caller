//! **The site quality against answers recorded from the caller it was ported from — and what
//! moves when the prior becomes the run's own.**
//!
//! [`score_uncorrected_site_quality`](super::quality::score_uncorrected_site_quality) is a port
//! of the deleted caller's `compute_qual_via_exact_af`
//! (`d9e7b076:src/var_calling/posterior_engine.rs`): the same collapse to non-reference copies,
//! the same linear-domain fold over the cohort's allele count, the same Beta-Binomial prior on
//! that count, the same normalisation (`doc/devel/ng/spec/calling_quality.md` §11 and §14's
//! test 2). The artifact correction is likewise a port of `refine_qual`
//! (`d9e7b076:src/vcf/qual_refine.rs`).
//!
//! **What is pinned.** The value the old caller returned on each input below, recorded at
//! commit `d9e7b076`: [`PRODUCTION_SITE_QUALITIES`] for the site quality and
//! [`PRODUCTION_CORRECTED_QUALITIES`] for the artifact correction, each keyed by an FNV-1a
//! digest of every input that could change it. A fixture whose inputs change finds no answer
//! and fails rather than comparing against the wrong one. The old caller's two Beta-Binomial
//! pseudocounts, `(10, 0.01)`, are recorded beside them. The module's own tests check
//! properties of ng alone; these are the ones that would notice the whole calculation sitting
//! a few Phred away from what it was ported from.
//!
//! **When a deliberate change breaks a fixture**, work out the new expectation independently —
//! by hand, or from the spec — and change the test's expectation with the reason. Never
//! re-record the answers from this code: then the test would only check the code against
//! itself.
//!
//! # ⚠ The prior this quality reads is **not** the one the frequency loop reads
//!
//! The old caller carried **two** concentration pairs per record, and they are different
//! numbers from different sources:
//!
//! - `scratch.alpha`, `[1, θ̂/k, …]`, derived from the run's nucleotide diversity — the
//!   Dirichlet the **EM** uses, and the one [`loop_parity`](super::loop_parity) holds identical;
//! - `scratch.pseudocounts`, `[10, 0.01, …]`, four compiled-in constants inherited from GATK —
//!   the Beta-Binomial the **site quality** uses, and the pair spec §5.4 says ng replaces.
//!
//! `PosteriorEngineConfig::with_nucleotide_diversity` moves the first and **not** the second, so
//! a fixture that varied θ̂ and expected production's quality to follow would be testing
//! nothing. Arm one below therefore seeds ng from
//! [`DEFAULT_REF_PSEUDOCOUNT`] and [`DEFAULT_SNP_ALT_PSEUDOCOUNT`] rather than from a diversity,
//! and [`tests::both_sides_read_the_same_concentrations_and_not_two_that_happen_to_agree`]
//! moves those constants to prove that is what both sides are reading.
//!
//! # The two arms, and only one of them is parity
//!
//! **Arm one — production's prior.** Both sides are handed the same genotype log-likelihood
//! table, in the genotype order [`genotype_table_parity`](super::genotype_table_parity) already
//! pins value for value, and the same two concentrations. The numbers must agree. This is the
//! arm that says the four steps were ported correctly.
//!
//! **Since 2026-11-06 they agree only where no arrangement is counted twice**: at one sample,
//! and where nobody carries the variant. Production applied the Beta-Binomial `P(K = k)` to a
//! fold that had already summed the arrangements reaching `k`; ng takes one arrangement's
//! prior (`doc/devel/ng/spec/calling_quality.md` §5.2). The cohort fixtures with a carrier now
//! hold ng to that model, computed independently in the tests, and below production.
//!
//! **Arm two — ng's fitted prior.** The same table, with ng seeded from a run's own fitted
//! spectrum instead of the two GATK constants (spec §5.4). **A silent agreement here is a
//! failure rather than a pass**: it would mean the seed never reached the prior. So
//! [`tests::the_fitted_seed_moves_the_quality_and_moves_it_both_ways`] asserts a signed
//! difference in each of the two directions §5.4's table gives, and not a bound.
//!
//! Two arms that differ by a recorded decision must not be compared as though one were a bug in
//! the other — the *differential rather than parity* shape
//! [`loop_parity`](super::loop_parity) uses, and for the same reason.
//!
//! # The one place the two legitimately part
//!
//! **The ceiling is ng's alone, and it is asserted rather than avoided.** Production returns an
//! unbounded `f64` and leaves the capping to its VCF writer; ng caps inside the function, at
//! [`MAX_SITE_QUALITY`](super::quality::MAX_SITE_QUALITY), because
//! [`Phred`](crate::types::Phred) refuses an infinity (spec §5.3). So the parity fixtures
//! are built below that ceiling, and
//! [`tests::a_cohort_past_the_ceiling_is_where_the_two_part_and_the_difference_is_the_cap`]
//! pins the one place they diverge.
//!

use crate::calling::genotype_prior::{SeedRegime, SpectrumSeed};
use crate::calling::quality::ArtifactTestCounts;
use crate::calling::quality::artifact_correction::correct_site_quality;
use crate::calling::quality::score_uncorrected_site_quality;
use crate::calling::{CallingScratch, CandidateAlleles, GenotypeTable};
use crate::locus_generation::LocusKind;
use crate::types::{AlleleId, LogProb, Phred, Ploidy};

/// Production's `posterior_engine::DEFAULT_REF_PSEUDOCOUNT` at commit `d9e7b076`: the site
/// quality's Beta-Binomial reference-side concentration, inherited from GATK.
const DEFAULT_REF_PSEUDOCOUNT: f64 = 10.0;

/// Production's `posterior_engine::DEFAULT_SNP_ALT_PSEUDOCOUNT` at the same commit: what each
/// SNP alternative adds to the other side.
const DEFAULT_SNP_ALT_PSEUDOCOUNT: f64 = 0.01;

/// FNV-1a over `bytes`. Written out rather than taken from `std`'s hasher, whose output is not
/// promised to be stable across releases, because the digests key frozen answers.
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |digest, &byte| {
        (digest ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// **Production's site quality for each locus a fixture hands it**, as `(digest, bit pattern)`:
/// the digest of the sample count, allele count, both concentrations and every likelihood, in
/// that order; the `qual_phred` production's `run_em_columnar` returned. Recorded at commit
/// `d9e7b076`.
const PRODUCTION_SITE_QUALITIES: [(u64, u64); 8] = [
    (0x4a9c_064e_a4d3_9710, 0x4038_b9f2_b8bc_ad7a),
    (0x5b76_fe14_befb_9369, 0x3f08_7b9d_aa6b_0970),
    (0x4fe4_90af_f5f8_3cdd, 0x402d_4046_d6e0_2855),
    (0xa13b_531b_1d62_551e, 0x4034_c189_5f2a_92c0),
    (0xb82d_eb1d_3095_8c4d, 0x3ffd_1844_990e_acb3),
    (0x33a0_8e05_4843_59a3, 0x4041_79c2_aa3f_407c),
    (0x5f76_231b_1c28_21c1, 0x402c_3cc3_a31b_719e),
    (0xa928_6c12_acef_e259, 0x40c4_3bf3_f745_73a6),
];

/// **Production's corrected quality for each set of reads a fixture hands it**, as
/// `(digest, bit pattern)`: the digest of every sample's six read counts and called genotype, in
/// sample order, then the baseline; the value production's `refine_qual` returned. Recorded at
/// commit `d9e7b076`.
const PRODUCTION_CORRECTED_QUALITIES: [(u64, u64); 8] = [
    (0xdb9e_5c01_e719_e33d, 0x0000_0000_0000_0000),
    (0x468e_27c3_4777_c2d9, 0x408c_2000_0000_0000),
    (0x7497_0761_484f_0819, 0x0000_0000_0000_0000),
    (0xc0bd_0425_a281_0840, 0x4088_1130_227d_072a),
    (0x876b_480a_c3b7_1e66, 0x4087_bc86_8263_adda),
    (0xa03d_ce85_9e85_04c7, 0x4088_16d5_9a26_8c5f),
    (0x39f8_c2af_3630_b4c8, 0x408b_b816_9ac5_a474),
    (0x5399_abe5_6ab0_e2c8, 0x4088_9e4f_52e6_d522),
];

/// The frozen answer under `digest`, or a failure naming it.
fn frozen(answers: &[(u64, u64)], digest: u64, what: &str) -> f64 {
    let &(_, bits) = answers
        .iter()
        .find(|(key, _)| *key == digest)
        .unwrap_or_else(|| {
            panic!(
                "no frozen production {what} for inputs with digest {digest:016x} — they are \
                 not the inputs production was run on"
            )
        });
    f64::from_bits(bits)
}

/// The four bases, so that each allele of a fixture is a different one byte long.
const BASES: &[u8] = b"ACGT";

fn diploid() -> Ploidy {
    Ploidy::try_new(2).expect("a diploid")
}

/// **One locus, as both site qualities are handed it.** The table is `samples × genotypes`,
/// row-major — production's own layout, and ng's.
struct Locus<'a> {
    log_likelihoods: &'a [f64],
    samples: usize,
    alleles: usize,
    /// The Beta-Binomial's reference-side concentration, which production reads out of its
    /// `ref_pseudocount` and ng out of its seed.
    reference_concentration: f64,
    /// What **each** alternative allele contributes to the other side. Production sums these
    /// across the alternatives; ng's seed carries the total, so the two are tied together in
    /// [`Self::ng_at_productions_prior`] rather than typed twice.
    per_alternative_concentration: f64,
}

impl<'a> Locus<'a> {
    /// A locus at the two concentrations production ships, which is what arm one compares at.
    fn at_productions_prior(log_likelihoods: &'a [f64], samples: usize, alleles: usize) -> Self {
        Self {
            log_likelihoods,
            samples,
            alleles,
            reference_concentration: DEFAULT_REF_PSEUDOCOUNT,
            per_alternative_concentration: DEFAULT_SNP_ALT_PSEUDOCOUNT,
        }
    }

    fn genotypes(&self) -> usize {
        self.log_likelihoods.len() / self.samples
    }

    /// **The site quality production computed from this table**, in Phred — read from
    /// [`PRODUCTION_SITE_QUALITIES`].
    ///
    /// **What production was handed, for the record**: this table through `run_em_columnar`,
    /// with one one-base `MergedAllele` per allele (so every alternative classified as a SNP and
    /// drew `snp_alt_pseudocount`), the same read summary for every sample and allele, no chain
    /// anchors, ploidy 2, and a `PosteriorEngineConfig` carrying this locus's two concentrations.
    /// The quality is a function of the input table and those concentrations, neither of which
    /// the EM moves.
    fn production_site_quality(&self) -> f64 {
        let mut bytes = Vec::new();
        bytes.extend((self.samples as u64).to_le_bytes());
        bytes.extend((self.alleles as u64).to_le_bytes());
        bytes.extend(self.reference_concentration.to_bits().to_le_bytes());
        bytes.extend(self.per_alternative_concentration.to_bits().to_le_bytes());
        for value in self.log_likelihoods {
            bytes.extend(value.to_bits().to_le_bytes());
        }
        frozen(&PRODUCTION_SITE_QUALITIES, fnv1a(&bytes), "site quality")
    }

    /// The candidate table the fixture's allele count spells.
    fn candidates(&self) -> CandidateAlleles {
        let mut candidates = CandidateAlleles::new(Box::from(&BASES[0..1]), LocusKind::Generic);
        for allele in 1..self.alleles {
            candidates.admit(Box::from(
                &BASES[allele % BASES.len()..allele % BASES.len() + 1],
            ));
        }
        assert_eq!(
            candidates.len(),
            self.alleles,
            "a fixture of more than four alleles would repeat a base and the table would \
             collapse it, so the two sides would be scored over different allele counts"
        );
        candidates
    }

    /// **The site quality ng computes from the same table**, under whichever prior it is given.
    fn ng_site_quality(&self, seed: SpectrumSeed) -> f64 {
        let candidates = self.candidates();
        let table = GenotypeTable::build(diploid(), self.alleles);
        let genotypes = table.view();
        assert_eq!(
            genotypes.genotype_count(),
            self.genotypes(),
            "the fixture's table is one row per genotype of this shape"
        );

        let mut scratch: CallingScratch<()> = CallingScratch::default();
        scratch.prepare_for_locus(self.samples, &candidates, &genotypes);
        for sample in 0..self.samples {
            let row =
                &self.log_likelihoods[sample * self.genotypes()..(sample + 1) * self.genotypes()];
            for (slot, &value) in scratch
                .sample_genotype_likelihoods_mut(sample)
                .iter_mut()
                .zip(row)
            {
                *slot = LogProb(value);
            }
        }
        f64::from(
            score_uncorrected_site_quality(scratch.site_quality_buffers_mut(), &genotypes, seed)
                .get(),
        )
    }

    /// ng under **production's** prior.
    ///
    /// **The same construction rather than a transcription.** Production sums its per-allele
    /// pseudocounts over the alternatives to reach the Beta's `α_alt`; this multiplies the same
    /// per-allele number by the same count. A hand-typed total would agree at two alleles and
    /// part at three, and would go on passing after a change to production's constant.
    fn ng_at_productions_prior(&self) -> f64 {
        self.ng_site_quality(SpectrumSeed::new(
            self.reference_concentration,
            self.per_alternative_concentration * (self.alleles - 1) as f64,
            SeedRegime::NeutralShape,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::quality::MAX_SITE_QUALITY;

    /// **The tolerance the two sides are compared to, and why it is not zero.**
    ///
    /// ng carries its quality as an `f32` — [`Phred`](crate::types::Phred) is what reaches
    /// the `QUAL` column — and production returns an `f64`. At the 1-to-25 Phred these fixtures
    /// score, one unit in the last place of an `f32` is between `1e-7` and `2e-6`, so a
    /// tolerance below that would be a test of the narrowing conversion rather than of the
    /// arithmetic.
    ///
    /// **Measured across the six fixtures of arm one:** the largest disagreement is
    /// `1.3e-5`, at the triallelic locus; the smallest is `9.1e-8`. `1e-4` clears all six by
    /// about an order of magnitude and is still three orders below the 0.1 Phred margin arm
    /// two asserts, so it cannot swallow one of those.
    const TOLERANCE: f64 = 1e-4;

    /// One diploid sample's log-likelihoods over the three genotypes of a biallelic locus, in
    /// the table's order: homozygous reference, heterozygous, homozygous alternative.
    fn row(hom_ref: f64, het: f64, hom_alt: f64) -> [f64; 3] {
        [hom_ref, het, hom_alt]
    }

    /// One carrier of the alternative among `others` samples whose reads favour the reference —
    /// the ordinary shape of a rare variant in a cohort, and the one the prior on the count
    /// does most of its work at.
    fn one_carrier_among(others: usize) -> Vec<f64> {
        let mut table = row(-8.0, 0.0, -8.0).to_vec();
        for _ in 0..others {
            table.extend_from_slice(&row(0.0, -6.0, -12.0));
        }
        table
    }

    /// **The site quality the model gives this locus, written independently of ng's fold**: in
    /// logs throughout, over the diploid genotype order of the VCF specification, with each
    /// sample's entry at `c` non-reference copies weighted by its `C(2, c)` orderings and each
    /// total by the prior of one arrangement, `B(α_alt + k, α_ref + n − k) / B(α_alt, α_ref)`.
    fn by_arrangement(locus: &Locus<'_>) -> f64 {
        use crate::genetics::lgamma;
        fn log_sum_exp(a: f64, b: f64) -> f64 {
            let top = a.max(b);
            if top == f64::NEG_INFINITY {
                return top;
            }
            top + crate::float::ln(crate::float::exp(a - top) + crate::float::exp(b - top))
        }
        let mut non_reference_copies = Vec::new();
        for second in 0..locus.alleles {
            for first in 0..=second {
                non_reference_copies.push(usize::from(first != 0) + usize::from(second != 0));
            }
        }
        let orderings = [0.0, crate::float::ln(2.0), 0.0];
        let mut totals = vec![0.0];
        for row in locus.log_likelihoods.chunks_exact(locus.genotypes()) {
            let mut by_copies = [f64::NEG_INFINITY; 3];
            for (&likelihood, &copies) in row.iter().zip(&non_reference_copies) {
                by_copies[copies] = log_sum_exp(by_copies[copies], likelihood);
            }
            let mut next = vec![f64::NEG_INFINITY; totals.len() + 2];
            for (total, &log) in totals.iter().enumerate() {
                for copies in 0..3 {
                    next[total + copies] = log_sum_exp(
                        next[total + copies],
                        log + by_copies[copies] + orderings[copies],
                    );
                }
            }
            totals = next;
        }
        let alpha_reference = locus.reference_concentration;
        let alpha_alternative = locus.per_alternative_concentration * (locus.alleles - 1) as f64;
        let chromosomes = 2.0 * locus.samples as f64;
        let log_beta = |a: f64, b: f64| lgamma(a) + lgamma(b) - lgamma(a + b);
        let mut log_all = f64::NEG_INFINITY;
        for (total, log) in totals.iter_mut().enumerate() {
            let total = total as f64;
            *log += log_beta(
                alpha_alternative + total,
                alpha_reference + chromosomes - total,
            ) - log_beta(alpha_alternative, alpha_reference);
            log_all = log_sum_exp(log_all, *log);
        }
        -10.0 * (totals[0] - log_all) / std::f64::consts::LN_10
    }

    /// **Where ng departs from production on purpose** (2026-11-06): production's prior on the
    /// cohort's count was the Beta-Binomial `P(K = k)`, applied to a fold that had already summed
    /// over the arrangements reaching `k`, so it counted every arrangement twice. ng takes one
    /// arrangement's prior. At one sample the two agree; with a carrier in a cohort ng must
    /// score what the model gives, [`by_arrangement`], and below production.
    fn assert_departs_downward(locus: &Locus<'_>, what: &str) {
        let production = locus.production_site_quality();
        let ng = locus.ng_at_productions_prior();
        let model = by_arrangement(locus);
        assert!(
            (ng - model).abs() < TOLERANCE,
            "{what}: ng's site quality is {ng} where the model gives {model}"
        );
        assert!(
            ng < production - 1.0,
            "{what}: production counted the arrangements twice and so scored higher; ng gave \
             {ng} against production's {production}"
        );
    }

    fn assert_agrees(locus: &Locus<'_>, what: &str) {
        let production = locus.production_site_quality();
        let ng = locus.ng_at_productions_prior();
        assert!(
            (production - ng).abs() < TOLERANCE,
            "{what}: ng's site quality is {ng} where production's is {production}, a \
             difference of {} against a tolerance of {TOLERANCE}",
            (production - ng).abs()
        );
    }

    // -----------------------------------------------------------------------------------
    // Arm one — the port, at production's prior
    // -----------------------------------------------------------------------------------

    /// **One sample, which is the case the whole calculation is checkable by hand at.** The
    /// cohort allele count runs 0, 1, 2 and the fold is three terms.
    #[test]
    fn one_sample_scores_the_same_on_both_sides() {
        let table = row(-12.0, 0.0, -12.0);
        assert_agrees(
            &Locus::at_productions_prior(&table, 1, 2),
            "one heterozygous sample",
        );
    }

    /// **A locus nobody carries.** Every sample's reads favour the reference, and both sides
    /// must come back near zero — the property §5.1's marginal exists for, checked here
    /// against production rather than against ng's own arithmetic.
    #[test]
    fn a_locus_nobody_carries_scores_the_same_on_both_sides() {
        let mut table = Vec::new();
        for _ in 0..12 {
            table.extend_from_slice(&row(0.0, -9.0, -18.0));
        }
        assert_agrees(
            &Locus::at_productions_prior(&table, 12, 2),
            "twelve reference-looking samples",
        );
    }

    /// **A cohort with one carrier**, where the fold has to spread one copy over eighty
    /// chromosomes — and where ng now scores the model, below production's double count.
    /// Measured: 2.23 Phred against production's 14.63.
    #[test]
    fn one_carrier_in_a_cohort_scores_the_model_and_below_production() {
        let table = one_carrier_among(39);
        assert_departs_downward(
            &Locus::at_productions_prior(&table, 40, 2),
            "one carrier among forty",
        );
    }

    /// **A triallelic locus**, where the collapse to (reference, any-non-reference) is doing
    /// something rather than being the identity: six genotypes fold into three copy counts,
    /// and production's `α_alt` is the sum over *two* alternatives rather than one. Measured:
    /// 11.05 Phred against production's 20.76.
    #[test]
    fn a_triallelic_locus_scores_the_model_and_below_production() {
        // The six genotypes of a diploid three-allele locus, in the table's order.
        let carrier = [-9.0, 0.0, -9.0, -3.0, -9.0, -9.0];
        let reference = [0.0, -7.0, -14.0, -7.0, -14.0, -14.0];
        let mut table = carrier.to_vec();
        for _ in 0..9 {
            table.extend_from_slice(&reference);
        }
        assert_departs_downward(
            &Locus::at_productions_prior(&table, 10, 3),
            "one carrier among ten at a triallelic locus",
        );
    }

    /// **A cohort whose reads say nothing at all is where ng now parts from production, on
    /// purpose.** Every genotype is equally likely in every sample. Production folded them in
    /// and scored the prior alone; ng leaves a sample whose reads said nothing out of the fold
    /// (`calling_em_loop.md` §5.0.2, owner's ruling 2026-10-31), so with nobody left nothing is
    /// evidence of a variant and the quality is zero. The frozen production answer stays as the
    /// record of what it was.
    #[test]
    fn a_cohort_with_no_evidence_scores_zero_where_production_scored_the_prior() {
        let table = row(0.0, 0.0, 0.0).repeat(8);
        let locus = Locus::at_productions_prior(&table, 8, 2);
        assert!(locus.production_site_quality() > 0.0);
        assert_eq!(locus.ng_at_productions_prior(), 0.0);
    }

    /// **Both sides read the same two concentrations, and this is what says so.**
    ///
    /// Every other test in arm one runs at production's shipped constants, where a port that
    /// had hard-coded `(10, 0.01)` instead of reading the pair it is given would pass all of
    /// them. Moving both constants — the reference side down by a factor of ten, the
    /// alternative side up by a hundred — makes that port disagree, and makes a port that
    /// reads only one of the two disagree as well. Since ng stopped counting the arrangements
    /// twice, it is held to the model at the moved pair rather than to production.
    #[test]
    fn both_sides_read_the_same_concentrations_and_not_two_that_happen_to_agree() {
        let table = one_carrier_among(19);
        let moved = Locus {
            log_likelihoods: &table,
            samples: 20,
            alleles: 2,
            reference_concentration: 1.0,
            per_alternative_concentration: 1.0,
        };
        let shipped = Locus::at_productions_prior(&table, 20, 2);
        // A check on the fixture, not on ng: the two concentration pairs gave production
        // qualities far apart, so agreeing at both is not agreeing by accident.
        assert!(
            (moved.production_site_quality() - shipped.production_site_quality()).abs() > 1.0,
            "the two concentration pairs have to give production materially different \
             qualities, or this fixture is not testing that either side reads them"
        );
        assert_departs_downward(
            &moved,
            "one carrier among twenty at a moved concentration pair",
        );
        assert!(
            (moved.ng_at_productions_prior() - shipped.ng_at_productions_prior()).abs() > 1.0,
            "ng must read the pair it is handed: {} at the moved pair, {} at the shipped one",
            moved.ng_at_productions_prior(),
            shipped.ng_at_productions_prior()
        );
    }

    // -----------------------------------------------------------------------------------
    // Arm two — the fitted seed, where the two are meant to differ
    // -----------------------------------------------------------------------------------

    /// **The fitted seed must move the quality, and §5.4's table says which way at each end.**
    ///
    /// The prior sets how much read evidence a site must produce before its quality climbs off
    /// zero. At 63 diploid samples that toll is 16 Phred under production's constants, **23**
    /// under a neutral seed at one variant per kilobase, and **13** under one at ten per
    /// kilobase (spec §5.4). A higher toll is a lower quality for the same reads, so one
    /// carrier among forty must score *below* production's pair at human diversity and *above*
    /// it at ten times that.
    ///
    /// **Measured on this fixture:** 2.23 Phred under production's `(10, 0.01)`, **0.31**
    /// under `(1, 1e-3)` and **2.42** under `(1, 1e-2)` — so 1.9 Phred down at the neutral end
    /// and 0.2 up at the diverse one. The two are not the table's 7 and 3, and are not checked
    /// against them: §5.4 tabulates the prior toll alone, at a different cohort size, where
    /// these are qualities with a carrier's reads in them.
    ///
    /// **The margin is 0.1 Phred and it is not a claim about size.** A seed that never reached
    /// the prior would move the quality by exactly nothing; 0.1 is four orders of magnitude
    /// above the `f32` noise of [`TOLERANCE`] and far below either measured shift, so it
    /// separates *moved* from *did not move* without encoding a number this fixture cannot
    /// justify.
    #[test]
    fn the_fitted_seed_moves_the_quality_and_moves_it_both_ways() {
        let table = one_carrier_among(39);
        let locus = Locus::at_productions_prior(&table, 40, 2);
        let at_productions_pair = locus.ng_at_productions_prior();

        let human_like =
            locus.ng_site_quality(SpectrumSeed::new(1.0, 1e-3, SeedRegime::NeutralShape));
        assert!(
            human_like < at_productions_pair - 0.1,
            "a neutral seed at one variant per kilobase asks more evidence than production's \
             constants at this cohort size, so the same reads must score lower: {human_like} \
             against {at_productions_pair}"
        );

        let diverse = locus.ng_site_quality(SpectrumSeed::new(1.0, 1e-2, SeedRegime::NeutralShape));
        assert!(
            diverse > at_productions_pair + 0.1,
            "a neutral seed at ten variants per kilobase asks less, so the same reads must \
             score higher: {diverse} against {at_productions_pair}"
        );
    }

    /// **Permuting the cohort moves the last bits and must not move the quality.**
    ///
    /// The fold walks the samples in the run's order, so reordering them genuinely changes the
    /// summation order and the answer is allowed to move in its last bits — spec §14's test 5,
    /// whose whole point is that this is the half asserted **to a tolerance**, where worker
    /// count is the half asserted bitwise. Writing the second where the first belongs is how a
    /// run-order dependency ships unnoticed; writing the first where the second belongs is a
    /// test that fails on a machine with a different sample count.
    ///
    /// **Forty samples, no two alike, and the order reversed.** A cohort of repeated rows would
    /// not test this: the fold would meet the same numbers in the same sequence whichever way
    /// the rows were listed, and an order-dependent fold would pass. Each sample here leans a
    /// different amount, so reversing them really does change what is multiplied into what.
    ///
    /// **Measured: the two orders come out identical, to the last bit of the `f32` the quality
    /// is carried in.** That is not asserted, and the difference between the two statements is
    /// the point of the test. ng's answer leaves this function as a `Phred`, whose unit in the
    /// last place at the 0.39 this fixture scores is about `3e-8`; an `f64` fold that differed
    /// by less than that rounds to the same `f32` and would pass an equality assertion having
    /// proved nothing about the fold. So the assertion stays a tolerance, which is also what
    /// spec §14's test 5 asks for — bitwise is the *worker-count* half, and that half is a
    /// run-level test this plan does not own.
    #[test]
    fn the_same_cohort_in_a_different_order_scores_the_same_within_a_tolerance() {
        let ascending: Vec<f64> = (0..40)
            .flat_map(|sample| {
                // A lean that walks from "the reads say nothing" to "firmly reference", so no
                // two rows carry the same numbers.
                let lean = f64::from(sample) * 0.37;
                row(0.0, -lean, -2.0 * lean)
            })
            .collect();
        let mut descending = Vec::with_capacity(ascending.len());
        for sample in (0..40).rev() {
            descending.extend_from_slice(&ascending[sample * 3..sample * 3 + 3]);
        }

        let up = Locus::at_productions_prior(&ascending, 40, 2).ng_at_productions_prior();
        let down = Locus::at_productions_prior(&descending, 40, 2).ng_at_productions_prior();
        assert!(
            (up - down).abs() < 1e-5,
            "the same forty samples in two orders scored {up} and {down}, a difference of {}",
            (up - down).abs()
        );
    }

    // -----------------------------------------------------------------------------------
    // Where the two part, and it is one place
    // -----------------------------------------------------------------------------------

    /// **Past ng's ceiling the two part, and the difference is the cap rather than the
    /// arithmetic.** Production returns an unbounded `f64` and leaves capping to its writer;
    /// ng caps inside the function because [`Phred`](crate::types::Phred) refuses an
    /// infinity (spec §5.3). Asserted so the cap is a recorded difference rather than a
    /// surprise the day someone runs a deep cohort.
    #[test]
    fn a_cohort_past_the_ceiling_is_where_the_two_part_and_the_difference_is_the_cap() {
        let mut table = Vec::new();
        for _ in 0..60 {
            table.extend_from_slice(&row(-40.0, 0.0, -40.0));
        }
        let locus = Locus::at_productions_prior(&table, 60, 2);
        let production = locus.production_site_quality();
        let ng = locus.ng_at_productions_prior();
        // A check on the fixture, not on ng: production's frozen answer is past the ceiling.
        assert!(
            production > f64::from(MAX_SITE_QUALITY),
            "the fixture has to drive production past ng's ceiling for this test to be about \
             the cap: production returned {production}"
        );
        assert!(
            (ng - f64::from(MAX_SITE_QUALITY)).abs() < TOLERANCE,
            "ng caps at its ceiling rather than following production upward: {ng}"
        );
    }

    // -----------------------------------------------------------------------------------
    // The artifact correction, against the code it was ported from
    // -----------------------------------------------------------------------------------

    /// **One sample's reads at a biallelic locus**, as both corrections are handed them: how
    /// many reads showed each allele, how many of those were on the forward strand, how many
    /// were placed left, and which genotype the sample was called.
    struct SampleReads {
        /// `(reads, forward, placed left)` for the reference allele.
        reference: (u32, u32, u32),
        /// The same three for the alternative.
        alternative: (u32, u32, u32),
        /// Index into [`GENOTYPES`].
        genotype: usize,
    }

    /// The three diploid genotypes of a biallelic locus, as allele indices — the table
    /// production's correction reads a sample's called genotype out of. **Supplied by the
    /// fixture rather than borrowed from either side's enumeration**, so a difference between
    /// the two corrections cannot be a difference between two genotype orders; that agreement is
    /// [`genotype_table_parity`](super::genotype_table_parity)'s to pin, and it does.
    const GENOTYPES: [[u8; 2]; 3] = [[0, 0], [0, 1], [1, 1]];

    /// **The corrected quality production computed** from these reads and this baseline — read
    /// from [`PRODUCTION_CORRECTED_QUALITIES`].
    ///
    /// **What production was handed, for the record**: a biallelic `PosteriorRecord` (alleles
    /// `A`, `T`) with these samples' called genotypes, a per-allele read summary whose read count,
    /// forward count and placed-left count are the fixture's (with `q_sum` −3 a read, MAPQ 60 a
    /// read), the baseline as `qual_phred`, and [`GENOTYPES`] as the genotype table, through
    /// `vcf::qual_refine::refine_qual`. The other record fields — posteriors, frequencies, GQ,
    /// diagnostics — are not read by that function.
    fn production_corrected_quality(samples: &[SampleReads], baseline: f64) -> f64 {
        let mut bytes = Vec::new();
        for sample in samples {
            let (reference_reads, reference_forward, reference_left) = sample.reference;
            let (alternative_reads, alternative_forward, alternative_left) = sample.alternative;
            for count in [
                reference_reads,
                reference_forward,
                reference_left,
                alternative_reads,
                alternative_forward,
                alternative_left,
            ] {
                bytes.extend(count.to_le_bytes());
            }
            bytes.extend((sample.genotype as u64).to_le_bytes());
        }
        bytes.extend(baseline.to_bits().to_le_bytes());
        frozen(
            &PRODUCTION_CORRECTED_QUALITIES,
            fnv1a(&bytes),
            "corrected quality",
        )
    }

    /// **The nine numbers ng's correction reads**, pooled from the same samples.
    ///
    /// This repeats the definition rather than calling the worker that fills it in a run
    /// ([`summarise_condition`](super::inference::summarise_condition)), because that function
    /// needs a whole locus of evidence and a finished frequency loop to reach. What it pools is
    /// pinned by its own tests; **what this fixture has to get right is only that both sides are
    /// given the same locus**, and a disagreement caused by pooling it differently shows up here
    /// as a difference between the two corrections, which is exactly what the test is watching
    /// for.
    fn ng_summary(samples: &[SampleReads]) -> ArtifactTestCounts {
        let mut counts = ArtifactTestCounts {
            primary_alternative: AlleleId(1),
            reference_reads: 0.0,
            reference_forward_reads: 0.0,
            reference_placed_left_reads: 0.0,
            alternative_reads: 0.0,
            alternative_forward_reads: 0.0,
            alternative_placed_left_reads: 0.0,
            reference_low_quality_reads: 0.0,
            alternative_low_quality_reads: 0.0,
            alternative_fragments: 0.0,
            homozygous_carriers: 0.0,
            total_reads: 0.0,
            genotype_expected_alternative_reads: 0.0,
        };
        for sample in samples {
            let (reference_reads, reference_forward, reference_placed_left) = sample.reference;
            let (alternative_reads, alternative_forward, alternative_placed_left) =
                sample.alternative;
            counts.reference_reads += f64::from(reference_reads);
            counts.reference_forward_reads += f64::from(reference_forward);
            counts.reference_placed_left_reads += f64::from(reference_placed_left);
            counts.alternative_reads += f64::from(alternative_reads);
            // Every fixture read is its own fragment: none names an overlapping pair.
            counts.alternative_fragments += f64::from(alternative_reads);
            counts.alternative_forward_reads += f64::from(alternative_forward);
            counts.alternative_placed_left_reads += f64::from(alternative_placed_left);
            let depth = f64::from(reference_reads) + f64::from(alternative_reads);
            counts.total_reads += depth;
            let alternative_copies = GENOTYPES[sample.genotype]
                .iter()
                .filter(|&&allele| allele == 1)
                .count();
            counts.genotype_expected_alternative_reads += (alternative_copies as f64 / 2.0) * depth;
            if alternative_copies == 2 {
                counts.homozygous_carriers += 1.0;
            }
        }
        counts
    }

    /// **The tolerance the two corrections are compared to.** ng's answer crosses into a
    /// `Phred`, whose unit in the last place at the 900 Phred these fixtures start from is about
    /// `6e-5`. **Measured: the largest disagreement across the six loci below is `2.5e-5` Phred**,
    /// at one thin heterozygote among ten at the deeper of that fixture's two scales.
    const CORRECTION_TOLERANCE: f64 = 1e-3;

    fn assert_corrections_agree(samples: &[SampleReads], baseline: f64, what: &str) {
        let production = production_corrected_quality(samples, baseline);
        let (ng, _) = correct_site_quality(
            Phred::try_new(baseline as f32).expect("a baseline quality"),
            &ng_summary(samples),
            0.0,
        );
        let ng = f64::from(ng.get());
        assert!(
            (production - ng).abs() < CORRECTION_TOLERANCE,
            "{what}: ng corrects to {ng} where production corrects to {production}, a \
             difference of {}",
            (production - ng).abs()
        );
    }

    /// **A clean heterozygote: both sides take nothing off.** Ten samples, each half reference
    /// and half alternative reads, evenly drawn on both axes, every one called heterozygous.
    #[test]
    fn a_clean_cohort_is_corrected_the_same_by_both() {
        let samples: Vec<SampleReads> = (0..10)
            .map(|_| SampleReads {
                reference: (20, 10, 10),
                alternative: (20, 10, 10),
                genotype: 1,
            })
            .collect();
        assert_corrections_agree(&samples, 900.0, "ten clean heterozygotes");
    }

    /// **An allele-balance deficit, at two depths.** One sample in ten is called heterozygous
    /// and the alternative reads are a fifth of what that implies — the artifact shape — and the
    /// same locus again at ten times the depth, where the penalty is an order of magnitude
    /// larger and any disagreement in the tail would be too.
    #[test]
    fn an_allele_balance_deficit_is_corrected_the_same_at_two_depths() {
        for scale in [1_u32, 10] {
            let mut samples: Vec<SampleReads> = (0..9)
                .map(|_| SampleReads {
                    reference: (20 * scale, 10 * scale, 10 * scale),
                    alternative: (0, 0, 0),
                    genotype: 0,
                })
                .collect();
            samples.push(SampleReads {
                reference: (16 * scale, 8 * scale, 8 * scale),
                alternative: (4 * scale, 2 * scale, 2 * scale),
                genotype: 1,
            });
            assert_corrections_agree(&samples, 900.0, "one thin heterozygote among ten");
        }
    }

    /// ng's corrected quality for `samples` at `baseline`, and production's recorded one.
    fn both_corrections(samples: &[SampleReads], baseline: f64) -> (f64, f64) {
        let production = production_corrected_quality(samples, baseline);
        let (ng, _) = correct_site_quality(
            Phred::try_new(baseline as f32).expect("a baseline quality"),
            &ng_summary(samples),
            0.0,
        );
        (f64::from(ng.get()), production)
    }

    /// **Below the ramp the strand test charges nothing on either side**: a ramp transcribed
    /// with its endpoints the other way round would charge this locus in full.
    ///
    /// **Not parity since 2026-12-06**, because ng's allele-balance test charges nothing at three
    /// alternative reads or fewer across the cohort
    /// ([`ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`]) and production's charges three reads of 63 in
    /// full. So ng leaves the baseline whole, and production takes off exactly its
    /// allele-balance tail and nothing for strand.
    ///
    /// [`ALLELE_BALANCE_NO_POWER_AT_OR_BELOW`]: crate::calling::quality::artifact_correction::ALLELE_BALANCE_NO_POWER_AT_OR_BELOW
    #[test]
    fn three_alternative_reads_on_one_strand_are_charged_no_strand_penalty_by_either() {
        use crate::calling::quality::artifact_correction::two_sided_binomial_tail_phred;
        let thin = vec![SampleReads {
            reference: (60, 30, 30),
            alternative: (3, 3, 2),
            genotype: 1,
        }];
        let (ng, production) = both_corrections(&thin, 900.0);
        assert!(
            (ng - 900.0).abs() < CORRECTION_TOLERANCE,
            "three alternative reads: ng charges nothing, and corrects to {ng}"
        );
        let production_allele_balance = two_sided_binomial_tail_phred(3.0, 63.0, 0.5);
        assert!(
            (900.0 - production - production_allele_balance).abs() < CORRECTION_TOLERANCE,
            "production takes off its allele-balance tail ({production_allele_balance}) and no \
             strand penalty: it corrects to {production}"
        );
    }

    /// **Above the ramp the strand test is ng's own since 2026-10-07, and this is a differential,
    /// not parity** (`calling_quality.md` §6.2). ng weighs the alternative reads against a beta
    /// of the reference reads and a prior, and charges [`STRAND_PENALTY_WEIGHT`] times the tail,
    /// because at weight one an artifact's quality outruns its penalty at every depth. So a
    /// one-strand pile-up is charged **more** by ng than by production, at full power and halfway
    /// up the ramp alike.
    ///
    /// [`STRAND_PENALTY_WEIGHT`]: crate::calling::quality::artifact_correction::STRAND_PENALTY_WEIGHT
    #[test]
    fn a_strand_piled_artifact_is_charged_more_by_ng_than_by_production() {
        for (alternative, what) in [
            ((40, 40, 20), "forty alternative reads on one strand"),
            ((5, 5, 3), "five alternative reads, halfway up the ramp"),
        ] {
            let samples = vec![SampleReads {
                reference: (60, 30, 30),
                alternative,
                genotype: 1,
            }];
            let (ng, production) = both_corrections(&samples, 900.0);
            assert!(
                ng < production - 1.0,
                "{what}: ng corrects to {ng}, production to {production}"
            );
        }
    }

    /// **A homozygous-variant cohort: the allele-balance guard skips it on both sides, and ng no
    /// longer overcharges its strand.** The few reference reads are sequencing error. Production
    /// took their strand split as a known probability — ten reads, all forward, clamped to 99 in
    /// 100 — and charged the alternative reads' even split for it; ng weighs those ten reads as
    /// the estimate they are. So ng corrects this locus to a **higher** quality than production,
    /// and charges it no allele-balance penalty, as production did not.
    #[test]
    fn a_homozygous_variant_cohort_is_skipped_by_both_and_charged_less_by_ng() {
        let samples: Vec<SampleReads> = (0..10)
            .map(|_| SampleReads {
                reference: (1, 1, 0),
                alternative: (39, 20, 19),
                genotype: 2,
            })
            .collect();
        let (_, penalties) = correct_site_quality(
            Phred::try_new(900.0).expect("a baseline quality"),
            &ng_summary(&samples),
            0.0,
        );
        assert_eq!(penalties.allele_balance.get(), 0.0);
        let (ng, production) = both_corrections(&samples, 900.0);
        assert!(
            ng > production + 1.0,
            "ng corrects to {ng}, production to {production}"
        );
    }

    /// **A weak baseline that both corrections floor at zero.** The penalties exceed what there
    /// is to take them from, and neither side goes negative.
    #[test]
    fn a_baseline_smaller_than_its_penalties_floors_at_zero_on_both_sides() {
        let samples = vec![SampleReads {
            reference: (400, 200, 200),
            alternative: (100, 100, 50),
            genotype: 1,
        }];
        assert_corrections_agree(
            &samples,
            20.0,
            "a weak baseline against two large penalties",
        );
        let (ng, _) = correct_site_quality(
            Phred::try_new(20.0).expect("a baseline quality"),
            &ng_summary(&samples),
            0.0,
        );
        assert_eq!(ng.get(), 0.0, "ng floors the corrected quality at zero");
    }
}
