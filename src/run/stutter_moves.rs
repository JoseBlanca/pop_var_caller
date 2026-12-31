//! **What stutter moves between each sample's reference and alternative reads at one STR record** —
//! worked out where the record is built, for the hidden-duplication filter
//! (`doc/devel/ng/spec/hidden_paralog_filter.md` §3.2, *What stutter moves*).
//!
//! `AD` counts a read to the allele whose bases it shows. A read that stuttered shows another
//! length than its molecule: it is counted to that length's allele where the record lists it, and
//! nowhere where it does not. So what the filter has to allow for is not how much a repeat
//! stutters but how much of it lands on a listed allele on the other side of the
//! reference/alternative divide.
//!
//! **Nothing is estimated here.** How probable each listed allele's bases are in a read of each
//! other one is the STR read model calling has just scored the locus's genotypes with
//! ([`complete_emission`]), under the stutter it used for the read group and the molecule's repeat
//! count ([`stutter_a_read_is_scored_under`]). Its wrong bases are left out, because the filter has
//! its own allowance for those.

use std::collections::BTreeMap;

use crate::alignment::StutterModel;
use crate::calling::allele_candidates::AlleleRemap;
use crate::calling::genotype_table::GenotypeTable;
use crate::calling::inference::repeat_tract_parameters::{
    bundle_candidates, stutter_a_read_is_scored_under, tract_candidates,
};
use crate::calling::likelihood::SsrRowScratch;
use crate::calling::likelihood::ssr::complete_emission;
use crate::calling::likelihood::ssr_emission::{
    SsrCandidate, SsrScoringContext, StutterSubstitutionEmission, StutterSubstitutionScratch,
};
use crate::calling::{FrozenParameters, LocusInference, SsrLocusShape};
use crate::cohort_observation::{CohortObservation, SampleSupport};
use crate::parameter_estimation::Provenance;
use crate::stutter_shares::StutterShares;
use crate::types::{ErrorRate, GenotypeRows, Motif, ReadGroupId};
use crate::vcf::VcfRecord;
use crate::vcf::assemble::candidates_the_record_writes;

use super::records::the_one_written_allele_it_agrees_with;

/// **Every sample's shares at `record`**, in the run's sample order — or nothing at all where
/// stutter moves no read of any sample between the reference and an alternative.
///
/// `record` is what [`assemble_record`](crate::vcf::assemble_record) built from `locus`,
/// `repeats` the locus's repeats with one entry a candidate, and `observation` and `remap` what its
/// `AD` was counted from.
///
/// # Panics
///
/// If `record` does not write the alleles `locus`'s genotypes name: the two are then not one
/// locus.
#[must_use]
pub fn stutter_shares_of_the_record(
    record: &VcfRecord,
    locus: &LocusInference,
    repeats: SsrLocusShape<'_>,
    observation: &CohortObservation,
    remap: &AlleleRemap,
    parameters: &FrozenParameters<'_>,
) -> Vec<StutterShares> {
    let written = candidates_the_record_writes(locus);
    assert_eq!(
        written.len(),
        record.alleles().len(),
        "the record writes {} alleles and its locus's genotypes name {}",
        record.alleles().len(),
        written.len()
    );
    if written.len() < 2 {
        return Vec::new();
    }
    let candidates = match repeats {
        SsrLocusShape::Segment {
            candidate_repeat_counts,
            ..
        } => tract_candidates(locus.alleles(), candidate_repeat_counts),
        SsrLocusShape::Bundle {
            detail,
            candidate_parses,
        } => bundle_candidates(locus.alleles(), detail, candidate_parses),
    };
    let candidates: Vec<SsrCandidate<'_>> = written
        .iter()
        .map(|&candidate| candidates[candidate])
        .collect();

    let mut by_read_group: BTreeMap<ReadGroupId, ShownByMolecule> = BTreeMap::new();
    let mut scratch = SsrRowScratch::default();
    let mut copies = CopiesOfEachAlternative::over(record);
    let mut shares = vec![StutterShares::NONE; record.sample_columns().len()];
    for support in &observation.per_sample {
        let counted = reads_the_record_counts(support, locus, observation, remap, &written);
        let reads: u32 = counted.values().sum();
        if reads == 0 {
            continue;
        }
        let rows = record.sample_columns()[support.sample]
            .genotype_rows
            .as_ref();
        let weights = copies.of(rows);
        let (mut from_reference, mut from_alternative) = (0.0, 0.0);
        for (&read_group, &group_reads) in &counted {
            let shown = by_read_group.entry(read_group).or_insert_with(|| {
                ShownByMolecule::for_read_group(
                    read_group,
                    &candidates,
                    repeats,
                    parameters,
                    &mut scratch,
                )
            });
            let of_the_sample = f64::from(group_reads) / f64::from(reads);
            from_reference += of_the_sample * shown.reference_as_alternative();
            from_alternative += of_the_sample * shown.alternative_as_reference(weights);
        }
        shares[support.sample] = StutterShares::new(from_reference, from_alternative);
    }
    if shares.iter().all(|&shares| shares == StutterShares::NONE) {
        shares.clear();
    }
    shares
}

/// **One sample's reads in the record's `AD`, by read group** — counted by the rule
/// [`evidence_for_output`](super::records::evidence_for_output) counts `AD` by, less the
/// alleles the record then drops.
fn reads_the_record_counts(
    support: &SampleSupport,
    locus: &LocusInference,
    observation: &CohortObservation,
    remap: &AlleleRemap,
    written: &[usize],
) -> BTreeMap<ReadGroupId, u32> {
    let mut reads = BTreeMap::new();
    for row in &support.supported {
        let candidate = remap
            .candidate_for(row.allele)
            .map(|candidate| usize::from(candidate.get()))
            .or_else(|| the_one_written_allele_it_agrees_with(locus, observation, row.allele));
        if candidate.is_some_and(|candidate| written.contains(&candidate)) {
            *reads.entry(row.read_group).or_insert(0) += row.support.num_reads;
        }
    }
    reads
}

/// **How probable each written allele's bases are in a read of a molecule of each written
/// allele**, for one read group and with no wrong base: `probability[molecule × alleles + shown]`,
/// the reference first on both axes.
struct ShownByMolecule {
    alleles: usize,
    probability: Vec<f64>,
}

impl ShownByMolecule {
    fn for_read_group(
        read_group: ReadGroupId,
        candidates: &[SsrCandidate<'_>],
        repeats: SsrLocusShape<'_>,
        parameters: &FrozenParameters<'_>,
        scratch: &mut SsrRowScratch<StutterSubstitutionScratch>,
    ) -> Self {
        let no_wrong_base = ErrorRate::try_new(0.0).expect("zero is a probability");
        let stutter_of = |motif: &Motif, copies: u32| {
            stutter_a_read_is_scored_under(parameters, read_group, motif, copies).0
        };
        let mut probability = Vec::with_capacity(candidates.len() * candidates.len());
        for molecule in candidates {
            let mut show_each = |context: &SsrScoringContext<'_>| {
                probability.extend(candidates.iter().map(|shown| {
                    complete_emission(
                        &StutterSubstitutionEmission,
                        shown.bases,
                        shown.flank_deletion,
                        molecule,
                        context,
                        scratch,
                    )
                }));
            };
            match repeats {
                SsrLocusShape::Segment { detail, .. } => {
                    let stutter = stutter_of(&detail.motif, molecule.repeat_count.get());
                    show_each(&SsrScoringContext::new(
                        &detail.motif,
                        &stutter,
                        molecule,
                        no_wrong_base,
                        [Provenance::FittedHere],
                    ));
                }
                SsrLocusShape::Bundle { detail, .. } => {
                    let parse = molecule
                        .bundle
                        .expect("an STR bundle's candidates carry their run parse")
                        .parse;
                    let of_each_run: Vec<StutterModel> = detail
                        .runs
                        .iter()
                        .zip(parse.runs())
                        .map(|(run, placed)| stutter_of(&run.motif(), placed.copies))
                        .collect();
                    let first = of_each_run
                        .first()
                        .cloned()
                        .unwrap_or_else(StutterModel::hipstr_shipped);
                    // Not read for a bundle, whose runs carry their own.
                    let motif = detail.runs.first().map_or_else(
                        || Motif::new(b"A").expect("one base is a motif"),
                        |run| run.motif(),
                    );
                    show_each(&SsrScoringContext::for_bundle(
                        &motif,
                        &first,
                        &of_each_run,
                        molecule,
                        no_wrong_base,
                        [Provenance::FittedHere],
                    ));
                }
            }
        }
        Self {
            alleles: candidates.len(),
            probability,
        }
    }

    /// The written alleles' probabilities in a read of `molecule`.
    fn of(&self, molecule: usize) -> &[f64] {
        &self.probability[molecule * self.alleles..][..self.alleles]
    }

    /// Of a reference molecule's reads that show some written allele, the share showing an
    /// alternative.
    fn reference_as_alternative(&self) -> f64 {
        let shown = self.of(0);
        share_of(shown[1..].iter().sum(), shown.iter().sum())
    }

    /// Of an alternative molecule's reads that show some written allele, the share showing the
    /// reference — the molecule being alternative `a` in proportion to `weight_of_each[a − 1]`.
    fn alternative_as_reference(&self, weight_of_each: &[f64]) -> f64 {
        let (mut reference, mut any) = (0.0, 0.0);
        for (alternative, weight) in weight_of_each.iter().enumerate() {
            let shown = self.of(alternative + 1);
            reference += weight * shown[0];
            any += weight * shown.iter().sum::<f64>();
        }
        share_of(reference, any)
    }
}

/// `part / whole`, and zero of nothing.
fn share_of(part: f64, whole: f64) -> f64 {
    if whole > 0.0 { part / whole } else { 0.0 }
}

/// **Which alternative a sample's alternative molecules are**, as weights over the record's
/// alternatives.
///
/// The filter pools the alternatives, and they differ in how many reads they lose to the
/// reference: one base shorter than the reference loses many, eight bases shorter none. The
/// sample's own genotype posterior says which it has — its expected copies of each. A sample whose
/// posterior holds no alternative at all, or that has none, takes the cohort's expected copies.
struct CopiesOfEachAlternative<'a> {
    record: &'a VcfRecord,
    weights: Vec<f64>,
}

impl<'a> CopiesOfEachAlternative<'a> {
    fn over(record: &'a VcfRecord) -> Self {
        Self {
            record,
            weights: Vec::new(),
        }
    }

    fn of(&mut self, rows: Option<&GenotypeRows>) -> &[f64] {
        let alleles = self.record.alleles().len();
        self.weights.clear();
        self.weights.resize(alleles - 1, 0.0);
        if let Some(rows) = rows {
            let table = GenotypeTable::build(rows.ploidy, alleles);
            for (posterior, copies) in rows
                .posteriors
                .iter()
                .zip(table.view().genotype_allele_counts().chunks(alleles))
            {
                for (weight, &copies) in self.weights.iter_mut().zip(&copies[1..]) {
                    *weight += posterior * f64::from(copies);
                }
            }
        }
        if !self.weights.iter().any(|&weight| weight > 0.0) {
            self.weights
                .copy_from_slice(&self.record.expected_copies()[1..]);
        }
        &self.weights
    }
}

#[cfg(test)]
mod tests;
