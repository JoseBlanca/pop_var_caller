//! **What a change to the bases beside a repeat costs in the genotype prior** — the flank-change
//! prior of an STR bundle (`doc/devel/ng/spec/str_bundle_loci.md` §7.4.1).
//!
//! An STR record holds up to six bases of fixed sequence on each side of the repeat, the *window
//! flanks* (two-alignments fix A). A candidate allele may differ from the reference there: a SNP or
//! a small indel beside the repeat. The repeat's own prior is keyed by length, so without this
//! module such an allele takes its length's full weight — a flank change costs nothing, where the
//! SNP/indel path would charge it a SNP's prior. On HG002 at 30× that let a base misread by the
//! reads that had just sequenced through a homopolymer become a second allele at 77 tracts where
//! pre-fix-A calling had none (`doc/devel/reports/reviews/fix_a_flank_handling_2026-12-02.md`).
//!
//! **The charge.** A genotype pays, for each distinct flank change any of its alleles carries,
//! `ln((θ + c) / (1 + c))` per changed base, where
//!
//! - `θ` is the square root of the SNP/indel path's alternative-to-reference concentration ratio
//!   (about 1 in 32 at that path's default of 1 in 1,000). The full ratio was measured and loses
//!   66 heterozygous tracts at 5× on HG002; the square root loses none;
//! - `c` is the expected copies of that change the *other* samples carry, as the calling loop's
//!   leave-one-out term reads them. At one sample `c` is zero and the charge is `ln θ`; a change
//!   common in the cohort costs almost nothing. That is what a Dirichlet prior of reference weight
//!   one and alternative weight `θ` gives a biallelic SNP after seeing the other samples.
//!
//! **Once per change, not once per copy**: a homozygous carrier pays what a heterozygous one does,
//! as on the SNP/indel path, where both genotypes cost about one alternative concentration.
//!
//! **A change is one substituted base** — its side, its column and its letter — where the flank
//! keeps the reference's length, and the whole flank where it has another length (an indel). So
//! two alleles that share a flank SNP share its charge and its carriers even where one of them
//! carries a second SNP beside it: a genotype holding both pays two charges, one a base, and the
//! shared SNP's `c` counts the copies of both alleles. Until 2026-12-05 a change was a whole flank
//! spelling, and that genotype paid three, the shared base twice (review 2026-12-05,
//! `code_review_str_flanks_2026-12-05.md`).

use crate::float;
use crate::region_typing::run_parse::RunParse;
use crate::types::LogProb;

/// **One STR bundle's flank changes, ready to charge** — empty at every other locus, where
/// [`Self::add_to_prior_row`] does nothing.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FlankChangePrior {
    /// Each distinct change and the alleles carrying it.
    changes: Vec<FlankChange>,
    /// `θ` (module documentation).
    theta: f64,
}

#[derive(Debug, Clone, PartialEq)]
struct FlankChange {
    carriers: Vec<usize>,
}

/// What one flank change is, for telling a change two alleles share from two changes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChangeKey<'a> {
    /// One base substituted, in a flank of the reference's length: its column, counted from the
    /// flank's first base, and the base shown there.
    Substitution { side: Side, column: usize, base: u8 },
    /// A flank of another length than the reference's, by its bases.
    OtherLength { side: Side, bases: &'a [u8] },
}

/// Which side of the repeat a flank change is on, so the same bases on the two sides are two
/// changes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Left,
    Right,
}

impl FlankChangePrior {
    /// No change to charge.
    pub fn clear(&mut self) {
        self.changes.clear();
    }

    /// Whether there is nothing to charge.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.changes.is_empty()
    }

    /// **Read the flank changes of an STR bundle's candidates** — `alleles` the candidates'
    /// bases, the reference first; `parses` each one's run parse, parallel to them;
    /// `alternative_over_reference` the SNP/indel path's alternative-to-reference concentration
    /// ratio. A candidate's flanks are its bases before its first run and after its last, as its
    /// parse places them; the reference's are compared with them.
    pub fn fill<'a>(
        &mut self,
        alleles: impl IntoIterator<Item = &'a [u8]>,
        parses: &[RunParse],
        alternative_over_reference: f64,
    ) {
        self.changes.clear();
        self.theta = alternative_over_reference.clamp(1e-12, 1.0).sqrt();
        let mut alleles = alleles.into_iter();
        let (Some(reference), Some(reference_parse)) = (alleles.next(), parses.first()) else {
            return;
        };
        let Some((reference_left, reference_right)) = flanks(reference, reference_parse) else {
            return;
        };
        let mut seen: Vec<ChangeKey<'_>> = Vec::new();
        for (allele, (bases, parse)) in alleles.zip(&parses[1..]).enumerate() {
            let allele = allele + 1;
            let Some((left, right)) = flanks(bases, parse) else {
                continue;
            };
            for (side, shown, expected) in [
                (Side::Left, left, reference_left),
                (Side::Right, right, reference_right),
            ] {
                for key in changes_of(side, shown, expected) {
                    match seen.iter().position(|&known| known == key) {
                        Some(index) => self.changes[index].carriers.push(allele),
                        None => {
                            seen.push(key);
                            self.changes.push(FlankChange {
                                carriers: vec![allele],
                            });
                        }
                    }
                }
            }
        }
    }

    /// **Add the charge to one sample's prior row**: one log-prior per genotype, in the table's
    /// order, with `genotype_allele_counts` the table's copies of each allele per genotype.
    /// `cohort_expected_copies` and `sample_expected_copies` are the calling loop's, so the other
    /// samples' copies of an allele are the first less the second.
    pub fn add_to_prior_row(
        &self,
        prior_row: &mut [LogProb],
        genotype_allele_counts: &[u32],
        cohort_expected_copies: &[f64],
        sample_expected_copies: &[f64],
    ) {
        self.add_given_others(prior_row, genotype_allele_counts, |allele| {
            (cohort_expected_copies[allele] - sample_expected_copies[allele]).max(0.0)
        });
    }

    /// **The same charge, with the other samples' copies of each allele given** rather than
    /// taken as the cohort's less the sample's own: the cohort term a run with genetic groups
    /// builds from the groups the sample shares (`group_cohort`).
    pub fn add_to_prior_row_from_others(
        &self,
        prior_row: &mut [LogProb],
        genotype_allele_counts: &[u32],
        others_copies: &[f64],
    ) {
        self.add_given_others(prior_row, genotype_allele_counts, |allele| {
            others_copies[allele]
        });
    }

    fn add_given_others(
        &self,
        prior_row: &mut [LogProb],
        genotype_allele_counts: &[u32],
        others_of: impl Fn(usize) -> f64,
    ) {
        if self.changes.is_empty() || prior_row.is_empty() {
            return;
        }
        let allele_count = genotype_allele_counts.len() / prior_row.len();
        assert_eq!(
            allele_count * prior_row.len(),
            genotype_allele_counts.len(),
            "the copy table is one row of alleles per genotype"
        );
        let cost: Vec<f64> = self
            .changes
            .iter()
            .map(|change| {
                let others: f64 = change
                    .carriers
                    .iter()
                    .map(|&allele| others_of(allele))
                    .sum();
                float::ln((self.theta + others) / (1.0 + others))
            })
            .collect();
        for (slot, copies) in prior_row
            .iter_mut()
            .zip(genotype_allele_counts.chunks_exact(allele_count))
        {
            let charge: f64 = self
                .changes
                .iter()
                .zip(&cost)
                .filter(|(change, _)| change.carriers.iter().any(|&allele| copies[allele] > 0))
                .map(|(_, cost)| cost)
                .sum();
            if charge != 0.0 {
                *slot = LogProb(slot.get() + charge);
            }
        }
    }
}

/// An allele's bases before its first run and after its last, as its parse places them; `None`
/// for a bundle with no run, or a parse that does not fit the bases.
fn flanks<'a>(bases: &'a [u8], parse: &RunParse) -> Option<(&'a [u8], &'a [u8])> {
    let start = parse.runs().first()?.start as usize;
    let end = parse.runs().last()?.end as usize;
    (start <= end && end <= bases.len()).then(|| (&bases[..start], &bases[end..]))
}

/// The changes a flank shows against the reference's: one per substituted base at the same
/// length, one (an indel) at another length; none where it is the reference's.
fn changes_of<'a>(
    side: Side,
    shown: &'a [u8],
    expected: &[u8],
) -> impl Iterator<Item = ChangeKey<'a>> {
    let same_length = shown.len() == expected.len();
    let substitutions = shown
        .iter()
        .zip(expected)
        .enumerate()
        .filter(move |&(_, (a, b))| same_length && a != b)
        .map(move |(column, (&base, _))| ChangeKey::Substitution { side, column, base });
    let other_length = (!same_length).then_some(ChangeKey::OtherLength { side, bases: shown });
    substitutions.chain(other_length)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::region_typing::reference_runs::ReferenceRun;
    use crate::region_typing::run_parse::parse_into_runs;
    use crate::types::Motif;

    /// Window `TCTAAC`, an `A` run of 10, window `GACAGA`.
    const HULL: &[u8] = b"TCTAACAAAAAAAAAAGACAGA";
    /// One more `A`: a length change, no flank change.
    const LONGER: &[u8] = b"TCTAACAAAAAAAAAAAGACAGA";
    /// The `C` beside the run read as one more `A`: a left flank substitution.
    const JUNCTION: &[u8] = b"TCTAAAAAAAAAAAAAGACAGA";
    /// A right flank SNP `C>T`.
    const RIGHT_SNP: &[u8] = b"TCTAACAAAAAAAAAAGATAGA";

    fn runs() -> Vec<ReferenceRun> {
        vec![ReferenceRun::new(6, 10, Motif::new(b"A").unwrap()).unwrap()]
    }

    fn prior(alleles: &[&[u8]]) -> FlankChangePrior {
        let parses: Vec<RunParse> = alleles
            .iter()
            .map(|allele| parse_into_runs(allele, HULL, &runs()))
            .collect();
        let mut prior = FlankChangePrior::default();
        prior.fill(alleles.iter().copied(), &parses, 1e-3);
        prior
    }

    /// The diploid genotypes of `alleles` alleles in the table's order (`0/0, 0/1, 1/1, …`), as
    /// copy rows.
    fn genotype_rows(alleles: usize) -> Vec<u32> {
        let mut rows = Vec::new();
        for second in 0..alleles {
            for first in 0..=second {
                let mut row = vec![0u32; alleles];
                row[first] += 1;
                row[second] += 1;
                rows.extend(row);
            }
        }
        rows
    }

    fn charged(
        prior: &FlankChangePrior,
        alleles: usize,
        cohort: &[f64],
        sample: &[f64],
    ) -> Vec<f64> {
        let rows = genotype_rows(alleles);
        let mut row = vec![LogProb(0.0); rows.len() / alleles];
        prior.add_to_prior_row(&mut row, &rows, cohort, sample);
        row.iter().map(|p| p.get()).collect()
    }

    fn theta() -> f64 {
        1e-3_f64.sqrt()
    }

    /// **A length change is not a flank change**, so a locus whose candidates differ only in
    /// repeat length charges nothing.
    #[test]
    fn a_length_change_costs_nothing() {
        let prior = prior(&[HULL, LONGER]);
        assert!(prior.is_empty());
        assert_eq!(charged(&prior, 2, &[2.0, 0.0], &[2.0, 0.0]), vec![0.0; 3]);
    }

    /// **At one sample a flank change costs `ln θ` once, whether one copy or two carry it**: the
    /// heterozygous and the homozygous genotype pay the same, as on the SNP/indel path.
    #[test]
    fn one_sample_pays_ln_theta_once_heterozygous_or_homozygous() {
        let prior = prior(&[HULL, JUNCTION]);
        let row = charged(&prior, 2, &[1.0, 1.0], &[1.0, 1.0]);
        let expected = float::ln(theta());
        assert_eq!(row[0], 0.0, "0/0 carries no change");
        assert!((row[1] - expected).abs() < 1e-12, "0/1: {}", row[1]);
        assert!(
            (row[2] - expected).abs() < 1e-12,
            "1/1 is charged once: {}",
            row[2]
        );
    }

    /// **A change the other samples carry costs little**: `ln((θ + c) / (1 + c))` with `c` their
    /// expected copies, the sample's own left out.
    #[test]
    fn a_change_the_cohort_shares_is_charged_less() {
        let prior = prior(&[HULL, JUNCTION]);
        // The cohort holds 21 copies of the change, 1 of them this sample's: 20 elsewhere.
        let row = charged(&prior, 2, &[79.0, 21.0], &[1.0, 1.0]);
        let expected = float::ln((theta() + 20.0) / 21.0);
        assert!((row[1] - expected).abs() < 1e-12);
        assert!(
            row[1] > -0.05,
            "a common change costs almost nothing: {}",
            row[1]
        );
        // The sample's own copies are not counted as the cohort's.
        let alone = charged(&prior, 2, &[1.0, 1.0], &[1.0, 1.0]);
        assert!(alone[1] < row[1]);
    }

    /// **Two alleles sharing one change pay it once; two changes pay twice**, and a change on
    /// each side of the repeat is two changes.
    #[test]
    fn a_shared_change_is_charged_once_and_two_changes_twice() {
        let junction_longer = b"TCTAAAAAAAAAAAAAAGACAGA";
        let both = b"TCTAAAAAAAAAAAAAGATAGA";
        let prior = prior(&[HULL, JUNCTION, junction_longer, both]);
        let ln = float::ln(theta());
        let row = charged(&prior, 4, &[1.0; 4], &[1.0; 4]);
        // Genotype order: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2, 0/3, 1/3, 2/3, 3/3.
        assert!(
            (row[4] - ln).abs() < 1e-12,
            "1/2 share the junction change: {}",
            row[4]
        );
        assert!(
            (row[9] - 2.0 * ln).abs() < 1e-12,
            "3/3 carries two: {}",
            row[9]
        );
        assert!(
            (row[7] - 2.0 * ln).abs() < 1e-12,
            "1/3: the junction once, the SNP once"
        );
    }

    /// **A flank SNP two alleles share is one change, though one of them carries a second SNP
    /// beside it**: allele 1 carries `T>G` at the left flank's first base, allele 2 that and
    /// `A>G` at its fourth. Genotype 1/2 pays two charges, one a distinct base, and the shared
    /// SNP's cohort copies count allele 2's carriers too. Keyed by whole flank spelling, 1/2 paid
    /// three and the shared SNP ignored allele 2's copies.
    #[test]
    fn a_base_two_flank_spellings_share_is_charged_once() {
        let one = b"GCTAACAAAAAAAAAAGACAGA";
        let two = b"GCTGACAAAAAAAAAAGACAGA";
        let prior = prior(&[HULL, one, two]);
        let ln = float::ln(theta());
        let row = charged(&prior, 3, &[1.0; 3], &[1.0; 3]);
        // Genotype order: 0/0, 0/1, 1/1, 0/2, 1/2, 2/2.
        assert!((row[1] - ln).abs() < 1e-12, "0/1 carries one: {}", row[1]);
        assert!(
            (row[4] - 2.0 * ln).abs() < 1e-12,
            "1/2 carries two distinct bases: {} against {}",
            row[4],
            2.0 * ln
        );
        // Ten copies of allele 2 in the other samples: the shared SNP is common, so 0/1 pays
        // almost nothing.
        let common = charged(&prior, 3, &[1.0, 1.0, 11.0], &[1.0, 1.0, 1.0]);
        let expected = float::ln((theta() + 10.0) / 11.0);
        assert!((common[1] - expected).abs() < 1e-12, "0/1: {}", common[1]);
    }

    /// A right flank SNP is charged like a left one.
    #[test]
    fn a_right_flank_snp_is_charged() {
        let prior = prior(&[HULL, RIGHT_SNP]);
        let row = charged(&prior, 2, &[1.0, 1.0], &[1.0, 1.0]);
        assert!((row[1] - float::ln(theta())).abs() < 1e-12);
    }
}
