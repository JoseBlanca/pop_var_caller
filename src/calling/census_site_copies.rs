//! **Whether a census site would have reached the misplacement fit through the first pass**
//! (`doc/devel/ng/impl_plan/read_stray_floor_in_census.md` §5.11).
//!
//! `generate-psps` keeps each sample's two-allele SNP sites in its census
//! (`run::misplacement_sites`) without the first pass's last test: that the frequency loop puts
//! half a copy of the alternative or more at the site
//! ([`carries_the_alternative`](crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods::carries_the_alternative)).
//! The walk cannot apply it, since it depends on the fitted error model, the prior seed and
//! contamination. Without it the census keeps sites whose alternative reads are sequencing
//! errors: on HG002 30x chr20, 233,456 sites against the first pass's 105,452, such as 20
//! reference reads and 3 alternative ones. `estimate-parameters` applies the test here, once those
//! numbers are fitted, before each deep sample's tables are fitted.
//!
//! # How a site is scored
//!
//! As the first pass of a run of the sample alone scored it, with the read-stray tables absent:
//! the evidence goes through calling's own [`two_allele_site_likelihoods`] (calling's read
//! likelihoods under the run's calibration, contamination and prior seed, then the frequency loop
//! at `F = 0`) and the answer through `carries_the_alternative`. Nothing of the test is
//! re-implemented.
//!
//! # Where the evidence differs from calling's
//!
//! The census keeps, per class, the reference reads, the alternative reads and one mean base
//! error for both (`ClassReads`), not calling's per-row evidence. The evidence built from it
//! differs in four ways:
//!
//! - **One base error a class for both alleles, split back by an assumption.** Calling charges
//!   the reference rows and the alternative rows each at their own reads' geometric-mean error;
//!   the census keeps the read-weighted mean of the two. Scored at that mean, a site whose
//!   alternative reads are of low quality, the error-like site this test is for, has them scored
//!   as better than they are: 15 reads at Q35 and 5 at Q10 become 20 reads at Q16, and the site
//!   is kept where calling drops it. So the mean is split back
//!   ([`split_class_error`]): **the reference reads are put at the read group's typical error**
//!   ([`typical_read_errors`]), or at the class's mean where that is lower, and **the alternative
//!   reads take the rest of the mean**. Where the reference reads are the ones of low quality,
//!   the split charges their error to the alternative reads instead and lowers the copies. With
//!   several alternative reads that does not take a real site under half a copy: a heterozygote
//!   of 10 and 10 whose reference reads hold 2 at Q10 among 8 at Q35 has its alternative reads
//!   put at Q17. It can drop a real site only where the alternative reads are few.
//! - **One MAPQ a class.** A class is a band of ten MAPQs; each read is put at the band's middle
//!   (the top class at the read group's top MAPQ), the value the table's floor is read against.
//!   So the reference and alternative reads of one class have the same MAPQ, and the contrast
//!   between them (`mapping_contrast`) only sees differences between classes.
//! - **No per-read misplacement weight.** The psp's `ln(1 − d)` sums are not in the census, so
//!   every read counts as placed here by its unseen copy (`d = 0`).
//!
//! **The sample's read groups are scored together**, each at its own calibration and contamination,
//! as the first pass scores them. Until 2027-01-02 each was scored on its own reads, since the
//! census kept them apart without a position, and a site where one read group happened to show only
//! the reference was dropped from that read group's sites: what was left of its heterozygotes looked
//! like homozygotes with misplaced reads
//! (`doc/devel/reports/reviews/sample_over_several_read_groups_2027-01-02.md` §4).
//!
//! # What it cannot see: the cohort
//!
//! **The first pass kept a site wherever the cohort carried half a copy, in any sample.** A sample
//! homozygous for the reference at a site another sample varies at was offered that site. This
//! scores the sample alone, so such sites are not here: the census never kept them (a sample's
//! walk admits only sites its own reads vary at), and this test cannot put them back. Likewise,
//! a contaminated read group's contaminant frequency is taken from the sample's own reads, where
//! the first pass took it from its sequencing batch.

use std::collections::BTreeMap;

use crate::calling::genotype_prior::SpectrumSeed;
use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
use crate::calling::inference::CallingLoopConfig;
use crate::calling::inference::summarise_condition::two_allele_site_likelihoods;
use crate::calling::likelihood::{GenericObservation, GenericSampleEvidence};
use crate::calling::read_stray::ReadStrayParameters;
use crate::calling::{
    CallingScratch, CandidateAlleles, ContaminationView, FrozenParameters, GenericLocusSample,
    LocusEvidence, ReadGroupCalibration,
};
use crate::cohort_observation::{AlleleSupport, SupportedAllele};
use crate::locus_generation::LocusKind;
use crate::parameter_estimation::joint::sequencing_batches::SequencingBatches;
use crate::parameter_estimation::joint::stratum_fits::StratumFits;
use crate::parameter_estimation::misplacement_table::{
    ClassReads, FitSite, MapqSpan, mapq_part_of, middle_mapq,
};
use crate::read::read_class::{self, ReadClassCode, ReadClassSplit};
use crate::types::{AlleleId, ContigId, GenomeRegion, InbreedingF, Ploidy, Position, ReadGroupId};

/// **Each read group's typical base error, for its reference reads at a site** ([`split_class_error`]),
/// one a read group of the sample: the median of its class errors at the sites where four of the
/// sample's reads in five or more show the alternative, which are homozygous for it and whose reads
/// are not mostly sequencing errors; over every site where it has reads at no such site; one in a
/// thousand where it has reads at no site at all.
#[must_use]
pub fn typical_read_errors(sites: &[FitSite], read_groups: usize) -> Vec<f64> {
    let mut homozygous: Vec<Vec<f64>> = vec![Vec::new(); read_groups];
    let mut every: Vec<Vec<f64>> = vec![Vec::new(); read_groups];
    for site in sites {
        let (reference, alternative) = site.reads_by_allele();
        let is_homozygous = 5 * alternative >= 4 * (reference + alternative);
        for (group, reads) in &site.reads {
            if is_homozygous {
                homozygous[*group].push(reads.error);
            }
            every[*group].push(reads.error);
        }
    }
    homozygous
        .iter_mut()
        .zip(&mut every)
        .map(|(homozygous, every)| {
            let of = if homozygous.is_empty() {
                every
            } else {
                homozygous
            };
            if of.is_empty() {
                return 1e-3;
            }
            let middle = of.len() / 2;
            *of.select_nth_unstable_by(middle, f64::total_cmp).1
        })
        .collect()
}

/// **A class's mean error split between its reference and alternative reads**, `(reference,
/// alternative)`: the reference reads at `typical` or at the mean where that is lower, the
/// alternative reads at what keeps the read-weighted mean, at most 3/4 (a base drawn at random).
/// Where the class has reads of one allele only, they keep the mean.
#[must_use]
pub fn split_class_error(class: &ClassReads, typical: f64) -> (f64, f64) {
    if class.reference == 0 || class.alternative == 0 {
        return (class.error, class.error);
    }
    let reference = class.error.min(typical);
    let total = f64::from(class.reference + class.alternative);
    let alternative = ((total * class.error - f64::from(class.reference) * reference)
        / f64::from(class.alternative))
    .min(0.75);
    (reference, alternative)
}

/// **The first pass's site test for one deep sample's census sites.** Built once a sample from the
/// run's fitted parameters; then each site is scored on the reads of all its read groups.
pub struct CensusSiteScorer {
    /// The sample's read groups' calibrations, renumbered from zero in the order given to
    /// [`Self::new`].
    calibration: Vec<ReadGroupCalibration>,
    /// Their contamination, where the run fitted any; empty otherwise.
    contamination: Vec<ContaminationView>,
    batching: SequencingBatches,
    /// The one sample's coefficient, `F = 0` as in the first pass.
    random_mating: [InbreedingF; 1],
    prior_seed: SpectrumSeed,
    read_stray: ReadStrayParameters,
    strata: StratumFits,
    substitution: BTreeMap<
        crate::parameter_estimation::repeat_strata::StratumKey,
        crate::parameter_estimation::Estimate<crate::types::ErrorRate>,
    >,
    alleles: CandidateAlleles,
    config: CallingLoopConfig,
    scratch: CallingScratch<()>,
    rows: Vec<SupportedAllele>,
    supported: Vec<GenericObservation>,
}

impl CensusSiteScorer {
    /// **The scorer of one sample whose read groups are `read_groups`** (run-wide ids, in the order
    /// its sites number them), under the
    /// run's fitted calibration, contamination and prior seed in `parameters`. The read-stray
    /// tables are absent whatever `parameters` holds, as the first pass scored a deep sample
    /// before its table was fitted.
    ///
    /// # Panics
    ///
    /// When `read_groups` is empty, or names a read group `parameters` has no calibration for.
    #[must_use]
    pub fn new(parameters: &FrozenParameters<'_>, read_groups: &[ReadGroupId]) -> Self {
        assert!(
            !read_groups.is_empty(),
            "a sample has at least one read group"
        );
        let of = |group: &ReadGroupId| group.get() as usize;
        let calibration = read_groups
            .iter()
            .map(|group| parameters.calibration_by_read_group()[of(group)])
            .collect();
        let contamination = if parameters.contamination_is_absent() {
            Vec::new()
        } else {
            read_groups
                .iter()
                .map(|group| parameters.contamination_by_read_group()[of(group)])
                .collect()
        };
        let mut alleles = CandidateAlleles::new(Box::from(&b"A"[..]), LocusKind::Generic);
        alleles.admit(Box::from(&b"C"[..]));
        Self {
            calibration,
            contamination,
            batching: SequencingBatches::all_together_over(read_groups.len(), 1),
            random_mating: [InbreedingF::try_new(0.0).expect("zero is a coefficient")],
            prior_seed: parameters.prior_seed(),
            read_stray: ReadStrayParameters::absent(read_groups.len()),
            strata: StratumFits::over(&[], BTreeMap::new()),
            substitution: BTreeMap::new(),
            alleles,
            config: CallingLoopConfig::default(),
            scratch: CallingScratch::default(),
            rows: Vec::new(),
            supported: Vec::new(),
        }
    }

    /// **The sample's expected copies of the alternative at one site**: the frequency loop's
    /// `alternative_copies` at `F = 0` over this sample alone.
    #[cfg(test)]
    pub fn alternative_copies(&mut self, site: &FitSite, read_groups: &[ReadGroupAtSites]) -> f64 {
        self.site_likelihoods(site, read_groups).alternative_copies
    }

    /// **Whether the first pass would have offered this site**:
    /// [`carries_the_alternative`](crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods::carries_the_alternative)
    /// on the site's likelihoods (`Self::alternative_copies`). `read_groups` is one a read group of
    /// the sample, in the order given to [`Self::new`].
    pub fn carries_the_alternative(
        &mut self,
        site: &FitSite,
        read_groups: &[ReadGroupAtSites],
    ) -> bool {
        self.site_likelihoods(site, read_groups)
            .carries_the_alternative()
    }

    fn site_likelihoods(
        &mut self,
        site: &FitSite,
        read_groups: &[ReadGroupAtSites],
    ) -> crate::calling::local_inbreeding::first_pass::TwoAlleleSiteLikelihoods {
        self.rows.clear();
        // By allele and then read group, the order calling's evidence has.
        for alternative in [false, true] {
            for reads in site.reads.chunk_by(|(a, _), (b, _)| a == b) {
                let group = reads[0].0;
                let id = ReadGroupId(u32::try_from(group).expect("a sample has few read groups"));
                if let Some(row) = row_of(reads, read_groups[group], alternative, id) {
                    self.rows.push(row);
                }
            }
        }
        self.supported.clear();
        self.supported.extend(
            self.rows
                .iter()
                .enumerate()
                .map(|(at, row)| GenericObservation {
                    source_row: at as u32,
                    ..GenericObservation::of_supported_allele(
                        row,
                        AlleleId(u16::try_from(row.allele).expect("two alleles")),
                    )
                }),
        );
        let per_sample = [GenericLocusSample {
            evidence: GenericSampleEvidence::new(&self.supported, 0.0, &[])
                .with_class_rows(&self.rows),
            genotype_must_be_missing: false,
        }];
        let evidence = LocusEvidence::generic(
            GenomeRegion {
                contig: ContigId(0),
                start: Position(0),
                end: Position(0),
            },
            &per_sample,
        );
        let ploidy = Ploidy::try_new(2).expect("a diploid");
        let parameters = if self.contamination.is_empty() {
            FrozenParameters::uncontaminated(
                &self.calibration,
                &self.random_mating,
                self.prior_seed,
                &self.strata,
                &self.substitution,
                ploidy,
            )
        } else {
            FrozenParameters::new(
                &self.calibration,
                &self.contamination,
                &self.batching,
                &self.random_mating,
                self.prior_seed,
                &self.strata,
                &self.substitution,
                ploidy,
            )
        }
        .with_read_stray(Some(&self.read_stray));
        two_allele_site_likelihoods(
            &evidence,
            &parameters,
            &self.alleles,
            &MarginalizedDirichletPrior,
            &self.config,
            &mut self.scratch,
        )
    }
}

/// **What the scorer reads one read group's class reads with.**
#[derive(Debug, Clone, Copy)]
pub struct ReadGroupAtSites {
    /// The mapping qualities the read group's reads span.
    pub mapqs: MapqSpan,
    /// The read group's typical base error ([`typical_read_errors`]).
    pub typical_error: f64,
}

/// **One allele's merge row built from one read group's class reads at a census site**: the reads of
/// each class showing the reference (or the alternative), each at its allele's share of the class's
/// error ([`split_class_error`]) and at its class's middle MAPQ ([`middle_mapq`]); `None` where no
/// class has such a read.
fn row_of(
    reads: &[(usize, ClassReads)],
    of: ReadGroupAtSites,
    alternative: bool,
    read_group: ReadGroupId,
) -> Option<SupportedAllele> {
    let mut support = AlleleSupport::default();
    let mut classes = Vec::with_capacity(reads.len());
    for (_, class) in reads {
        let count = if alternative {
            class.alternative
        } else {
            class.reference
        };
        if count == 0 {
            continue;
        }
        let (reference_error, alternative_error) = split_class_error(class, of.typical_error);
        let error = if alternative {
            alternative_error
        } else {
            reference_error
        };
        let mapq = middle_mapq(mapq_part_of(class.class), of.mapqs);
        let mapq_sum = (f64::from(count) * mapq).round() as u32;
        support.num_reads += count;
        support.num_fragments += count;
        support.q_sum += f64::from(count) * crate::float::ln(error);
        support.mapq_sum += mapq_sum;
        support.mapq_sum_sq += (f64::from(count) * mapq * mapq).round() as u64;
        classes.push(read_class::ClassReads {
            class: ReadClassCode(u8::try_from(class.class).expect("a class index is a code")),
            reads: count,
            mapq_sum,
            misplacement: crate::types::MisplacementSums::NONE,
        });
    }
    if support.num_reads == 0 {
        return None;
    }
    support.misplacement = crate::types::MisplacementSums::NONE;
    Some(SupportedAllele {
        allele: usize::from(alternative),
        read_group,
        support,
        classes: ReadClassSplit::from_entries(classes),
    })
}

#[cfg(test)]
mod tests;
