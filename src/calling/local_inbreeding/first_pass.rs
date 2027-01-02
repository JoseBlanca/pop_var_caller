//! **What the autozygosity step's first pass reads at one site** (`local_autozygosity.md` §2).
//!
//! The pass walks the psps through calling's own merge, keeps only loci whose candidate alleles
//! are two single bases, and at each scores every sample's reads under the three genotypes with
//! calling's read likelihoods and the run's fitted error model, then estimates the cohort's
//! allele frequency there by calling's frequency loop with every coefficient at 0. It calls no
//! genotype, scores no quality, builds no record and reads no repeat tract, indel or
//! multi-allelic locus.

/// **One two-allele SNP site as the first pass reads it.**
#[derive(Debug, Clone, PartialEq)]
pub struct TwoAlleleSiteLikelihoods {
    /// The cohort's expected copies of the alternative allele, from the frequency loop at `F = 0`.
    pub alternative_copies: f64,
    /// The expected copies of both alleles together: twice the samples the loop scored.
    pub copies_scored: f64,
    /// Each sample's natural-log likelihood of its reads under 0, 1 and 2 copies of the
    /// alternative allele, in the run's sample order; `None` where candidate selection ruled the
    /// sample out at this locus.
    pub log_likelihoods: Vec<Option<[f64; 3]>>,
    /// **Each sample's reads by read group and class**, in the run's sample order, where the run
    /// scores under the read-stray model (`read_stray.md` §3.3); empty otherwise.
    pub class_reads: Vec<
        Vec<(
            crate::types::ReadGroupId,
            crate::parameter_estimation::misplacement_table::ClassReads,
        )>,
    >,
}

/// **The fewest expected copies of the alternative allele a site needs to enter the model.** A
/// site the frequency loop puts at under half a copy in the whole cohort is one where no sample
/// is likely to carry the allele: both states predict the reference homozygote there, so it says
/// nothing about the state, and calling would not write it (no genotype carries the allele).
pub const FEWEST_ALTERNATIVE_COPIES: f64 = 0.5;

impl TwoAlleleSiteLikelihoods {
    /// Whether the site enters the model ([`FEWEST_ALTERNATIVE_COPIES`]).
    #[must_use]
    pub fn carries_the_alternative(&self) -> bool {
        self.alternative_copies >= FEWEST_ALTERNATIVE_COPIES && self.copies_scored > 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **A site where the cohort holds less than half a copy of the alternative does not enter
    /// the model**, nor one where no sample was scored.
    #[test]
    fn a_site_enters_the_model_from_half_a_copy_of_the_alternative() {
        let enters = |alternative_copies: f64, copies_scored: f64| {
            TwoAlleleSiteLikelihoods {
                alternative_copies,
                copies_scored,
                log_likelihoods: Vec::new(),
                class_reads: Vec::new(),
            }
            .carries_the_alternative()
        };
        assert!(!enters(0.49, 20.0));
        assert!(enters(0.5, 20.0));
        assert!(!enters(0.5, 0.0));
    }
}
