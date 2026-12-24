//! **Research probe: pvc's own frequency loop on supplied likelihoods.** Written on branch
//! `freq-loop` and merged with it; compiled for tests only, and ignored in the suite.
//!
//! Reads a table of two-allele diploid genotype log-likelihoods, runs each site through the same two
//! functions the shipped driver runs (`run_frequency_loop`, then `summarise_final_pass`) with the
//! shipped prior model and loop defaults, and writes every sample's genotype posteriors. The
//! Python copy of the loop (`benchmarks/sfs_shape/seed_vs_grid.py`, `dm_loop`) is compared against
//! this output (handoff `doc/devel/handoff_2026-12-10_frequency_loop.md` §3).
//!
//! Ignored in the suite. Run with
//! `FREQ_LOOP_INPUT=<in.txt> FREQ_LOOP_OUTPUT=<out.txt> cargo test --lib freq_loop_probe -- --ignored`.
//!
//! Input: line 1 `samples sites alpha_ref alpha_alt`; line 2 each sample's inbreeding coefficient;
//! then one line a site of `samples × 3` natural-log likelihoods (0/0, 0/1, 1/1 per sample).
//! Output: one line a site: `passes converged` then `samples × 3` posteriors.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use crate::calling::genotype_prior::seed_generic::{VariantClass, fill_locus_concentration};
use crate::calling::genotype_prior::{MarginalizedDirichletPrior, SeedRegime, SpectrumSeed};
use crate::calling::inference::RunnableCallingLoopConfig;
use crate::calling::inference::summarise_condition::{run_frequency_loop, summarise_final_pass};
use crate::calling::{
    CallingScratch, CandidateAlleles, FrozenParameters, GenericLocusSample, GenericSampleEvidence,
    GenotypeTable, LocusEvidence, ReadGroupCalibration, SampleGenotypeCall,
};
use crate::locus_generation::LocusKind;
use crate::parameter_estimation::Provenance;
use crate::parameter_estimation::joint::stratum_fits::StratumFits;
use crate::types::{ContigId, GenomeRegion, InbreedingF, LogProb, Ploidy, Position};

#[test]
#[ignore = "research probe: needs FREQ_LOOP_INPUT and FREQ_LOOP_OUTPUT"]
fn freq_loop_probe() {
    let input = std::env::var("FREQ_LOOP_INPUT").expect("FREQ_LOOP_INPUT");
    let output = std::env::var("FREQ_LOOP_OUTPUT").expect("FREQ_LOOP_OUTPUT");
    let text = std::fs::read_to_string(&input).expect("readable input");
    let mut lines = text.lines();
    let head: Vec<f64> = lines
        .next()
        .expect("header")
        .split_whitespace()
        .map(|x| x.parse().expect("number"))
        .collect();
    let (samples, sites, alpha_ref, alpha_alt) =
        (head[0] as usize, head[1] as usize, head[2], head[3]);
    let inbreeding: Vec<InbreedingF> = lines
        .next()
        .expect("coefficients")
        .split_whitespace()
        .map(|x| InbreedingF::try_new(x.parse().expect("number")).expect("F in range"))
        .collect();
    assert_eq!(inbreeding.len(), samples);

    let ploidy = Ploidy::try_new(2).expect("diploid");
    let table = GenotypeTable::build(ploidy, 2);
    let genotypes = table.view();
    let region = GenomeRegion {
        contig: ContigId(1),
        start: Position(1_000),
        end: Position(1_000),
    };
    let covering: Vec<GenericLocusSample<'_>> = (0..samples)
        .map(|_| GenericLocusSample {
            evidence: GenericSampleEvidence {
                class_rows: &[],
                supported: &[],
                unmatched_q_sum: 0.0,
                partials: &[],
            },
            genotype_must_be_missing: false,
        })
        .collect();
    let evidence = LocusEvidence::generic(region, &covering);
    let calibration = [ReadGroupCalibration::unscaled()];
    let strata = StratumFits::over(&[], BTreeMap::new());
    let substitution = BTreeMap::new();
    let parameters = FrozenParameters::uncontaminated(
        &calibration,
        &inbreeding,
        SpectrumSeed::new(alpha_ref, alpha_alt, SeedRegime::FittedCurve),
        &strata,
        &substitution,
        ploidy,
    );
    let prior = MarginalizedDirichletPrior;
    let config = RunnableCallingLoopConfig::default();

    let mut out = String::new();
    let mut scratch: CallingScratch<()> = CallingScratch::default();
    for site in 0..sites {
        let values: Vec<f64> = lines
            .next()
            .expect("a site line")
            .split_whitespace()
            .map(|x| x.parse().expect("number"))
            .collect();
        assert_eq!(values.len(), samples * 3);
        let mut candidates = CandidateAlleles::new(Box::from(&b"A"[..]), LocusKind::Generic);
        candidates.admit(Box::from(&b"C"[..]));
        scratch.prepare_for_locus(samples, &candidates, &genotypes);
        for (sample, &coefficient) in inbreeding.iter().enumerate() {
            scratch.claim_row_for(sample, coefficient);
        }
        let _ = fill_locus_concentration(
            parameters.prior_seed(),
            VariantClass::Substitution,
            candidates.len(),
            scratch.seed_concentration_mut(),
        );
        for sample in 0..samples {
            for (slot, &value) in scratch
                .sample_genotype_likelihoods_mut(sample)
                .iter_mut()
                .zip(&values[sample * 3..sample * 3 + 3])
            {
                *slot = LogProb(value);
            }
        }
        let outcome = run_frequency_loop(&mut scratch, &genotypes, &prior, &config, None);
        let inference = summarise_final_pass(
            &mut scratch,
            &genotypes,
            &evidence,
            &parameters,
            &prior,
            candidates,
            outcome,
            Provenance::FittedHere,
            None,
        );
        write!(out, "{} {}", inference.passes, u8::from(inference.converged)).unwrap();
        for call in &inference.per_sample {
            match call {
                SampleGenotypeCall::Called { genotype_rows, .. } => {
                    for p in genotype_rows.posteriors.iter() {
                        write!(out, " {p:.17e}").unwrap();
                    }
                }
                SampleGenotypeCall::Missing => panic!("site {site}: a sample was called missing"),
            }
        }
        out.push('\n');
    }
    std::fs::write(&output, out).expect("writable output");
}
