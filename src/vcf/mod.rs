//! **The one file a run writes** — SNPs, indels and repeat tracts in a single VCF, where the
//! deleted production caller wrote two (`doc/devel/ng/spec/vcf_output.md`).
//!
//! This module holds what a record *is* once its locus is gone, and — as later steps land —
//! how it becomes bytes. It computes no quality, fits no frequency and decides nothing about
//! which loci deserve to exist: the numbers arrive finished from the calling loop and the
//! quality stage, and *what is dropped* belongs to the emission steps
//! (`doc/devel/ng/spec/ng_proposal.md` steps 11a and 11b). What this module owns is the
//! spelling.
//!
//! **Why a carrier type at all, rather than encoding straight from a called locus.** Several
//! of the file's columns are read counts — `DP`, `AD`, and the pooled mapping qualities behind
//! `MQREF`/`MQALT`/`MQDIFF` — and no type downstream of the merge holds them:
//! [`LocusInference`](crate::calling::LocusInference) carries the calls and the qualities,
//! while the reads themselves live in the merge's `SampleSupport` and are released with the
//! locus. So the counts are summed **in the worker, while the evidence is still in hand**, and
//! travel here. It is the same shape, for the same reason, as the quality module's nine-number
//! artifact summary (`doc/devel/ng/spec/calling_quality.md` §3.3): everything cohort-shaped is
//! summed away where it lives, and only scalars and short per-allele vectors cross the
//! boundary. The reference base an empty allele has to be padded with travels the same way
//! (§5), because it lies *outside* the record's own span and nothing downstream holds the
//! reference.
//!
//! **What the encoder still derives, and it is a closed list.** The alternative alleles are the
//! allele table past the reference; `AC` and `AN` are counted from the called genotypes; the
//! record's `INFO/DP` is the sum of the samples'; `AF` is [`VcfRecord::expected_copies`]
//! normalised; `MQDIFF` is a subtraction of two means this record already holds; and `REPCN` is
//! [`TractAnnotation::repeat_copies_of`] over the alleles a sample was called on. **No quality,
//! frequency or count is re-derived from anything but what this record carries.**
//!
//! **One record shape covers both kinds of locus** (spec §3). A repeat-tract record differs
//! from a SNP/indel one by carrying a [`TractAnnotation`] — which is what writes the `STR`
//! flag, `RU` and `PERIOD` — and nothing else. That is possible because the two paths already
//! agree on what a locus is: a reference span, a table of sequence alleles, and per-sample
//! support against that table. The reference partition keeps them off each other's bases
//! (`doc/devel/ng/spec/typed_regions.md` §2.3), so no two records ever describe the same
//! position.

pub mod assemble;
pub mod encode;
pub mod header;
pub(crate) mod line_fields;
pub mod read_phase_stage;
pub mod str_split;
pub mod unrounded_posteriors;
pub mod writer;

pub use assemble::{LocusEvidenceForOutput, SampleEvidenceForOutput, assemble_record};
pub(crate) use encode::written_position;
pub use encode::{
    FREQUENCY_DECIMALS, MAPPING_QUALITY_DECIMALS, MISSING_FIELD, PENALTY_DECIMALS,
    QUALITY_DECIMALS, fixed_columns, format_keys, frequency_text, info_column,
    mapping_quality_text, penalty_text, quality_text, record_line, sample_columns,
};
pub use header::{
    FILE_FORMAT, FOREIGN_DIFFERENCE_FILTER_ID, HIDDEN_PARALOG_FILTER_ID, HeaderContig,
    HeaderMetadataError, HiddenParalogProvenance, MAX_CONTIG_LENGTH, PARALOG_POSTERIOR_DECIMALS,
    PARALOG_RATIO_DECIMALS, VcfHeaderMetadata, WindowedPriorProvenance, header_text,
};
pub use writer::{FinishedVcf, RecordPlace, VcfWriteError, VcfWriter, writer_reads_fragments};

use crate::calling::allele_candidates::SampleFlankReads;
use crate::calling::quality::artifact_correction::ArtifactPenalties;
use crate::read_phase::record_reads::RecordReadAlleles;
use crate::stutter_shares::StutterShares;
use crate::types::{GenomeRegion, Genotype, GenotypeRows, Motif, Phred, Position};

/// The first base of a contig, in the 1-based inclusive coordinates
/// [`GenomeRegion`] uses — the one position at which an empty allele must be padded from the
/// right, because there is no base to its left (spec §5).
pub(crate) const FIRST_POSITION_OF_A_CONTIG: Position = Position(1);

/// **One record of the file, complete, with its locus released.**
///
/// Everything here is finished: the site quality is the corrected one, the genotypes are the
/// loop's, the counts were summed where the reads were.
///
/// **The site quality is the corrected value and is never recomputed here.** Production
/// recomputes its correction at VCF-encode time, and for sixteen days its emission gate
/// compared the engine's baseline while the corrected number went into the `QUAL` column — 40
/// false positives at 30× on GIAB HG002 and 64 at 50×, against 14 and 14 once both read one
/// function (`doc/devel/ng/spec/calling_quality.md` §3.5). ng carries one quality, written
/// upstream; this type is a place it rests, not a place it is derived.
///
/// **Most fields are private, and for one reason:** they are parallel to, or indexed by, the
/// allele table, or they carry an invariant [`Self::new`] checks once. Public fields would let
/// a consumer push an allele afterwards — leaving every sample's `AD`, the expected copies, the
/// pooled mapping qualities and any called genotype describing a table that no longer exists —
/// or write a backwards span past the check that refused it. The two that stay public,
/// [`Self::site_quality`] and [`Self::artifact_penalties`], are valid at every value their own
/// types admit and bind nothing else.
#[derive(Clone, PartialEq, Debug)]
pub struct VcfRecord {
    /// **How unlikely it is that no sample here carries a non-reference allele**, on the Phred
    /// scale, already corrected for artifact shape. Written, never recomputed — see the type's
    /// own comment for the defect that makes this a rule.
    pub site_quality: Phred,
    /// **What the two artifact tests took off the site quality** — `None` where they did not
    /// run, which is every repeat-tract record until the tract quality document exists
    /// (spec §6), and every locus the correction had nothing to test.
    ///
    /// Carried so the uncorrected quality stays recoverable as the sum of the three, wherever
    /// the correction's floor at zero did not bite. That is the annotate-and-defer convention
    /// the rest of the field follows, and it costs two floats a record.
    pub artifact_penalties: Option<ArtifactPenalties>,
    /// The reference span this record covers, before any anchor base is added — the anchor
    /// rule is a presentation step at encode time, not a property of the locus. Read through
    /// [`Self::region`].
    region: GenomeRegion,
    /// **The distinct alleles, the reference first**, each the full sequence over
    /// [`Self::region`]. Read through [`Self::alleles`].
    ///
    /// A record with the reference alone is legal and is what a locus the caller looked at and
    /// could not call comes to: `ALT` is written `.`, every sample is a no-call, and the
    /// [`FilterVerdict`] says why (spec §8).
    ///
    /// **An *alternative* may be empty** — a full-tract deletion — and that is what
    /// [`Self::padding_base`] and the encoder's anchor rule exist for. **The reference may
    /// not**: it is the bases the span spells, and an empty one would reach the `REF` column
    /// as an unparseable record. `CandidateAlleles::new` refuses it upstream for exactly this
    /// reason, naming this column; refusing it here too keeps the writer from being the weaker
    /// gate.
    alleles: Vec<Box<[u8]>>,
    /// **The cohort's expected copies of each allele**, parallel to [`Self::alleles`] — what
    /// `AF` is written from, after normalising over **their own total**.
    ///
    /// **Not over `AN`**, and the difference is real: these sum to `ploidy ×` the samples the
    /// calling *loop* scored, while `AN` counts the samples the *file* writes a genotype for,
    /// which is fewer whenever a sample the loop scored is written `./.` — the ordinary case for
    /// a sample whose reads said nothing (spec §7.1). Dividing by `AN` would make the
    /// frequencies sum to more than one. `AF` is an estimate and `AC`/`AN` are counts of called
    /// genotypes; they are different quantities and are allowed different denominators.
    ///
    /// **Carried rather than recomputed downstream, and that is a rule with a reason.** This
    /// is the calling loop's converged fit; `AF` derived instead from the *called genotypes*
    /// is a different number, because a call has already discarded the uncertainty these
    /// counts hold (`LocusInference::cohort_expected_copies`, whose own doc says so). Read
    /// through [`Self::expected_copies`].
    expected_copies: Vec<f64>,
    /// **One entry per sample of the run, in the run's sample order** — dense, including the
    /// samples that had no coverage, because a sample column exists in every record whether or
    /// not the sample had anything to say.
    ///
    /// **Dense, where the merge's same-named field is sparse.** `CohortObservation::per_sample`
    /// holds only the covering samples, each naming its own index; by the time a record is
    /// built, every sample of the run needs a column. Read through [`Self::sample_columns`].
    sample_columns: Vec<SampleColumn>,
    /// **The cohort-pooled mapping qualities, one entry per allele**, parallel to
    /// [`Self::alleles`]. Read through [`Self::allele_mapq`].
    allele_mapq: Vec<MapqPool>,
    /// **The reference base an empty allele is padded with** — `Some` exactly where some
    /// alternative is empty, `None` otherwise (spec §5).
    ///
    /// It lies outside [`Self::region`] on either side, so it cannot be recovered from this
    /// record's own alleles, and nothing downstream of the worker holds the reference to fetch
    /// it from: `ReferenceInfo` carries contig geometry and digests, not bases, and a run
    /// driven from a `.fai` alone has no sequence at all. Resolving it here is what lets the
    /// encoder stay a pure function of the record — and what keeps it from falling back on
    /// production's invented `N`, which spec §5 does not port.
    padding_base: Option<PaddingBase>,
    /// The record's one `FILTER` value. Read through [`Self::filter`].
    filter: FilterVerdict,
    /// **`Some` exactly at a repeat tract**, and what makes this a tract record: it writes the
    /// `STR` flag, `RU` and `PERIOD` together, so no consumer can meet a record that claims one
    /// and not the others. Read through [`Self::repeat_tract`].
    repeat_tract: Option<TractAnnotation>,
    /// **Which allele each of every sample's reads showed here**, numbered as this record numbers
    /// its alleles (read phase spec §2.3). **Never written to the file**: it travels beside the
    /// record to the step that writes phase, and moves wherever the record moves. Empty on a
    /// repeat-tract record, whose observations name no reads.
    read_alleles: RecordReadAlleles,
    /// **The heterozygous calls the shared-difference rule can judge, and what their variant
    /// read pairs share** (`doc/devel/ng/spec/hidden_paralog_filter.md` §12). **Never written to
    /// the file**: it travels to the hidden-duplication filter's spill, which decides the rule
    /// once every record exists. Empty on a repeat-tract record and wherever no sample is such a
    /// call.
    het_shared_differences: HetSharedDifferences,
    /// **What stutter moves between each sample's reference and alternative reads**
    /// ([`StutterShares`]), in the run's sample order, or empty where it moves none in any sample:
    /// every record outside the STR segments, and many inside. **Never written to the file**: the
    /// hidden-duplication filter's spill reads it.
    stutter_shares: Vec<StutterShares>,
}

/// **What the shared-difference rule needs from one record**: how many samples it can judge
/// there, and, for those whose variant read pairs share a difference from the reference, where.
///
/// A sample is judged where its genotype holds the reference and exactly one alternative, and
/// two or more of its reads show that alternative.
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct HetSharedDifferences {
    /// The samples the rule can judge here.
    pub testable_samples: u32,
    /// For each of them whose variant read pairs share differences: its index in the run's
    /// sample order and the 1-based positions, ascending. In sample order.
    pub samples: Vec<(u32, Box<[u32]>)>,
    /// **Beside each entry of `samples`, its variant read pairs' masks over its positions**
    /// ([`AlleleSharedDifferences::pair_masks`](crate::cohort_observation::AlleleSharedDifferences::pair_masks)),
    /// for the share-of-pairs rule. Empty, or as long as `samples`.
    pub pair_masks: Vec<Box<[u32]>>,
}

impl VcfRecord {
    /// Assemble a record, checking every parity the allele table binds and every invariant the
    /// format's own columns rest on.
    ///
    /// # Panics
    ///
    /// On a record that cannot describe a locus, or that the encoder could not write: a
    /// backwards span; an empty allele table or an empty reference allele; a reference whose
    /// length disagrees with the span it is meant to spell; a per-allele vector of the wrong
    /// length; a called genotype naming an allele the table does not hold; an empty cohort; a
    /// missing or wrong-sided padding base; or pooled mapping qualities counting a different
    /// set of reads than the samples' `AD` does. Every one of them is a wiring defect in the
    /// stage that built the record — the merge and the loop agree on the table by construction
    /// — so they are assertions rather than a `Result` nobody could act on, which is
    /// [`LocusInference::new`](crate::calling::LocusInference)'s choice for the same
    /// reason.
    #[allow(
        clippy::too_many_arguments,
        reason = "the ten are the record's own fields and the list is the point: each is \
                  owned by a different part of the format — the calling loop's genotypes and \
                  fitted copies, the quality stage's two numbers, the merge's counts, the \
                  reference's padding base, the emission step's filter — and the constructor \
                  exists so that a record cannot be assembled with one of them forgotten. \
                  Grouping them into sub-structs would invent a shape the file does not have, \
                  and every parameter has a distinct type, so no two can be transposed \
                  silently. The same ruling, for the same reason, as LocusInference::new"
    )]
    pub fn new(
        region: GenomeRegion,
        alleles: Vec<Box<[u8]>>,
        expected_copies: Vec<f64>,
        sample_columns: Vec<SampleColumn>,
        allele_mapq: Vec<MapqPool>,
        padding_base: Option<PaddingBase>,
        site_quality: Phred,
        artifact_penalties: Option<ArtifactPenalties>,
        filter: FilterVerdict,
        repeat_tract: Option<TractAnnotation>,
    ) -> Self {
        assert!(
            region.start <= region.end,
            "a record covers a stretch of reference, so its region cannot run backwards: \
             {region}"
        );
        assert!(
            !alleles.is_empty(),
            "every locus holds at least the reference allele, so a record with an empty \
             allele table has lost the table rather than having none — even a locus the \
             caller refused carries its reference and writes `ALT .`"
        );
        assert!(
            !alleles[0].is_empty(),
            "a record's reference allele is the bases its span spells — one for a SNP, \
             several for an indel, the whole tract for a repeat — and an empty one reaches \
             the REF column as an unparseable record. An empty *alternative* is a deletion \
             and is legal"
        );
        assert_eq!(
            alleles[0].len() as u64,
            region.len(),
            "the reference allele is the bases of the whole span, so a REF of {} bases over \
             a {}-base region describes a different stretch of reference than the record's \
             own POS claims",
            alleles[0].len(),
            region.len()
        );
        assert_eq!(
            expected_copies.len(),
            alleles.len(),
            "the cohort's expected allele copies run parallel to the allele table: one entry \
             per allele, reference first, so that AF names the alleles this record holds"
        );
        assert!(
            !sample_columns.is_empty(),
            "a record carries one column per sample of the run and a run has at least one \
             sample, so a record naming no sample has lost them"
        );
        assert_eq!(
            allele_mapq.len(),
            alleles.len(),
            "the pooled mapping qualities run parallel to the allele table: one entry per \
             allele, reference first, so that MQREF and MQALT name the alleles this record \
             actually holds"
        );
        for (index, column) in sample_columns.iter().enumerate() {
            assert_eq!(
                column.read_counts.allele_reads().len(),
                alleles.len(),
                "sample {index}'s allele read counts are {} entries against an allele table \
                 of {}: AD is written one entry per allele, reference first, so a tally of a \
                 different width was pooled against a different table",
                column.read_counts.allele_reads().len(),
                alleles.len()
            );
            if let Some(genotype) = column.call.genotype() {
                assert!(
                    genotype
                        .alleles()
                        .iter()
                        .all(|id| usize::from(id.get()) < alleles.len()),
                    "sample {index}'s call names an allele this record does not hold: the \
                     table has {} alleles, and a call carried across a renumbering without \
                     being remapped is how a genotype comes to point past it",
                    alleles.len()
                );
            }
        }
        for (allele, pool) in allele_mapq.iter().enumerate() {
            let attributed: u64 = sample_columns
                .iter()
                .map(|column| u64::from(column.read_counts.allele_reads()[allele]))
                .sum();
            assert_eq!(
                pool.reads, attributed,
                "allele {allele}'s mapping qualities were pooled over {} reads while the \
                 samples' AD attributes {attributed} to it: MQREF and MQALT are means over \
                 the same reads AD counts, so two totals mean two different pools",
                pool.reads
            );
        }
        let some_allele_is_empty = alleles.iter().any(|allele| allele.is_empty());
        assert_eq!(
            padding_base.is_some(),
            some_allele_is_empty,
            "a record with an empty allele is written by padding every allele with a \
             reference base beside the span, and one without needs no such base — so a \
             padding base is carried exactly when some allele is empty, and this record {} \
             one while {} (spec §5)",
            if padding_base.is_some() {
                "carries"
            } else {
                "carries no"
            },
            if some_allele_is_empty {
                "an allele is empty"
            } else {
                "every allele spells bases"
            }
        );
        if let Some(base) = padding_base {
            let at_contig_start = region.start == FIRST_POSITION_OF_A_CONTIG;
            assert_eq!(
                matches!(base, PaddingBase::Right(_)),
                at_contig_start,
                "the padding base is the one to the left of the span, except where the span \
                 starts at the contig's first base and there is none — this record starts at \
                 {} and carries a {} base",
                region.start.get(),
                if matches!(base, PaddingBase::Right(_)) {
                    "right-hand"
                } else {
                    "left-hand"
                }
            );
        }
        Self {
            site_quality,
            artifact_penalties,
            region,
            alleles,
            expected_copies,
            sample_columns,
            allele_mapq,
            padding_base,
            filter,
            repeat_tract,
            read_alleles: RecordReadAlleles::default(),
            het_shared_differences: HetSharedDifferences::default(),
            stutter_shares: Vec::new(),
        }
    }

    /// The reference span, before any padding base is applied.
    #[inline]
    #[must_use]
    pub fn region(&self) -> GenomeRegion {
        self.region
    }

    /// **The allele table, the reference at index 0**, each entry the full sequence over
    /// [`Self::region`].
    #[inline]
    #[must_use]
    pub fn alleles(&self) -> &[Box<[u8]>] {
        &self.alleles
    }

    /// The reference allele's bases — the `REF` column, before any padding base.
    #[inline]
    #[must_use]
    pub fn reference(&self) -> &[u8] {
        // PANIC-FREE: `Self::new` refuses an empty allele table, so index 0 always exists.
        &self.alleles[0]
    }

    /// The alternative alleles, in table order — the `ALT` column. Empty at a record that
    /// established none, which is written `.`.
    #[inline]
    #[must_use]
    pub fn alternatives(&self) -> &[Box<[u8]>] {
        // PANIC-FREE: `Self::new` refuses an empty allele table, so this slice is in range.
        &self.alleles[1..]
    }

    /// The cohort's expected copies of each allele, parallel to [`Self::alleles`] — what `AF`
    /// is written from.
    #[inline]
    #[must_use]
    pub fn expected_copies(&self) -> &[f64] {
        &self.expected_copies
    }

    /// One column per sample of the run, in the run's sample order.
    #[inline]
    #[must_use]
    pub fn sample_columns(&self) -> &[SampleColumn] {
        &self.sample_columns
    }

    /// The cohort-pooled mapping qualities, parallel to [`Self::alleles`].
    #[inline]
    #[must_use]
    pub fn allele_mapq(&self) -> &[MapqPool] {
        &self.allele_mapq
    }

    /// The reference base an empty allele is padded with, and which side it came from.
    #[inline]
    #[must_use]
    pub fn padding_base(&self) -> Option<PaddingBase> {
        self.padding_base
    }

    /// The record's one `FILTER` value.
    #[inline]
    #[must_use]
    pub fn filter(&self) -> FilterVerdict {
        self.filter
    }

    /// Every sample's read alleles at this record (read phase spec §2.3).
    #[must_use]
    pub fn read_alleles(&self) -> &RecordReadAlleles {
        &self.read_alleles
    }

    /// Replace the record's read alleles, handing back what it held.
    pub fn replace_read_alleles(&mut self, read_alleles: RecordReadAlleles) -> RecordReadAlleles {
        std::mem::replace(&mut self.read_alleles, read_alleles)
    }

    /// What the shared-difference rule needs from this record ([`HetSharedDifferences`]).
    #[must_use]
    pub fn het_shared_differences(&self) -> &HetSharedDifferences {
        &self.het_shared_differences
    }

    /// Replace what the shared-difference rule reads, handing back what the record held.
    pub fn replace_het_shared_differences(
        &mut self,
        het: HetSharedDifferences,
    ) -> HetSharedDifferences {
        std::mem::replace(&mut self.het_shared_differences, het)
    }

    /// What stutter moves between each sample's reference and alternative reads: one entry a
    /// sample, or none at all where it moves nothing.
    #[must_use]
    pub fn stutter_shares(&self) -> &[StutterShares] {
        &self.stutter_shares
    }

    /// Put on the record what stutter moves between each sample's counts.
    ///
    /// # Panics
    ///
    /// If `stutter_shares` is neither empty nor one entry a sample.
    pub fn set_stutter_shares(&mut self, stutter_shares: Vec<StutterShares>) {
        assert!(
            stutter_shares.is_empty() || stutter_shares.len() == self.sample_columns.len(),
            "a record of {} samples was given the stutter shares of {}",
            self.sample_columns.len(),
            stutter_shares.len()
        );
        self.stutter_shares = stutter_shares;
    }

    /// **What marks this a repeat-tract record** — `None` at a SNP or indel.
    #[inline]
    #[must_use]
    pub fn repeat_tract(&self) -> Option<&TractAnnotation> {
        self.repeat_tract.as_ref()
    }

    /// Whether the `STR` flag is written. **Not a field**: the flag is the presence of the
    /// annotation, so it cannot disagree with the `RU` and `PERIOD` beside it (spec §3).
    #[inline]
    #[must_use]
    pub fn is_repeat_tract(&self) -> bool {
        self.repeat_tract.is_some()
    }
}

/// **The reference base an empty allele is padded with**, and the side it was taken from.
///
/// VCF cannot spell an empty allele, so a deletion that removes a whole span is written by
/// giving every allele of the record one flanking reference base. Ordinarily that is the base
/// to the **left**, and the record's `POS` moves one left with it. At the very first base of a
/// contig there is nothing to the left, and the base to the **right** is appended instead with
/// `POS` unmoved (spec §5).
///
/// **Production's repeat-tract writer invents the letter `N` in that second case** — a base the
/// reference does not contain, at an unshifted position. That is the one behaviour of the two
/// production writers this format deliberately does not port.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PaddingBase {
    /// The reference base immediately before the record's span. Every allele is prefixed with
    /// it and `POS` moves one base left.
    Left(u8),
    /// The reference base immediately after the record's span, for a span that starts at the
    /// contig's first base. Every allele is suffixed with it and `POS` does not move.
    Right(u8),
}

impl PaddingBase {
    #[cfg(test)]
    /// The base itself, whichever side it came from.
    #[inline]
    #[must_use]
    pub fn base(self) -> u8 {
        match self {
            Self::Left(base) | Self::Right(base) => base,
        }
    }
}

/// **What one sample contributes to a record** — its call, and what its reads showed.
///
/// The two are independent, and that is the point. A sample can have reads and no call, and the
/// file says so: `./.` with the evidence still written beside it, because a sample no-called on
/// three reads and one no-called on none are different facts a filter can use (spec §7).
#[derive(Clone, PartialEq, Debug)]
pub struct SampleColumn {
    /// The genotype and its quality, or a no-call.
    pub call: SampleCall,
    /// What this sample's reads showed — `DP` and the per-allele `AD`.
    pub read_counts: SampleReadCounts,
    /// The sample's likelihood and posterior over every genotype of the written alleles — `PL`
    /// and `GP` (spec §7.2). `None` writes `.` in both: a sample the candidate step set aside, and
    /// a record whose alleles were merged from several calls, have no such rows.
    pub genotype_rows: Option<GenotypeRows>,
}

/// **What the file says this sample is** — a genotype, or no call at all.
///
/// **This is the VCF's notion of a no-call, and it is deliberately wider than the calling
/// loop's.** [`SampleGenotypeCall::Missing`](crate::calling::SampleGenotypeCall) means one
/// specific thing — candidate selection cut an allele this sample's own reads had earned, so
/// the locus is called over a set that cannot hold what the sample carries — and it arises on
/// the SNP/indel path only. The file has to spell `./.` in three situations (spec §7): that
/// one, a sample with no coverage at the locus, and (when emission adopts one) a sample below a
/// per-sample quality floor. A repeat-tract locus the caller refused writes every sample as a
/// no-call (spec §8), which the loop's enum refuses to represent at a tract at all.
///
/// So the two are not the same idea and one type cannot carry both without one of the two
/// documents being wrong. **The conversion is the worker-side assembly's** — notably what to do
/// with a sample the loop *called* from the prior alone, having seen no reads, which spec §7
/// says must not be force-called.
///
/// **A no-call carries no quality**, and an enum is what enforces it: there is no `GQ` to read,
/// so nothing can write a genotype quality beside a genotype that was never scored.
#[derive(Clone, PartialEq, Debug)]
pub enum SampleCall {
    /// The file names this sample's alleles.
    Called {
        /// Which alleles it carries, one per copy of its genome — indices into the record's
        /// allele table, ascending.
        genotype: Genotype,
        /// How sure the caller is of that genotype: the `GQ` column.
        genotype_quality: Phred,
    },
    /// The file writes `./.` — and `GQ` as missing, never as zero. The two mean different
    /// things, and conflating them turns an absent call into a merely uncertain one.
    NoCall,
}

impl SampleCall {
    /// The alleles called, or `None` at a no-call.
    #[inline]
    #[must_use]
    pub fn genotype(&self) -> Option<&Genotype> {
        match self {
            Self::Called { genotype, .. } => Some(genotype),
            Self::NoCall => None,
        }
    }

    /// The `GQ` value, or `None` at a no-call — which has none, rather than having zero.
    #[inline]
    #[must_use]
    pub fn genotype_quality(&self) -> Option<Phred> {
        match self {
            Self::Called {
                genotype_quality, ..
            } => Some(*genotype_quality),
            Self::NoCall => None,
        }
    }

    #[cfg(test)]
    /// Whether this sample's `GT` is written `./.`.
    #[inline]
    #[must_use]
    pub fn is_no_call(&self) -> bool {
        matches!(self, Self::NoCall)
    }
}

/// **One sample's read counts at one record: the `DP` and `AD` columns.**
///
/// **This type is the one place the two columns' composition is decided**, and it is decided by
/// what the type stores rather than by a rule written beside it. `DP` is not held: it is the
/// sum of the two fields below, so the depth cannot disagree with the counts it is supposed to
/// cover. What that removes is a whole class of defect — two totals summed over different sets
/// of reads, producing a `DP` under its own `AD` — which no VCF parser would reject.
///
/// **What each column counts** (spec §7), in the merge's own terms
/// ([`SampleSupport`](crate::cohort_observation::SampleSupport)):
///
/// | | counts | from |
/// |---|---|---|
/// | `AD[i]` | reads whose complete observation matched written allele `i`, summed over the sample's read groups | `supported` |
/// | `DP − ΣAD` | reads the sample observed that no *written* allele explains | see below |
/// | `DP` | the sum of those two |
///
/// **Two things are in `DP` and in no `AD` slot**, and they are why the difference is worth
/// publishing: a read whose complete observation matched an allele **candidate selection
/// dropped** — real evidence, against a sequence this record does not carry — and a
/// **partial** observation, a read that ran out inside the locus and so matched nothing
/// exactly (`partials`).
///
/// **Two more are in neither**, and both would be wrong to count as depth. Reads that produced
/// **no observation at all** (`reads_without_observation` — every base masked, or an `N`) were
/// never observed in the sense `DP` claims; that counter is also summed per record and
/// **double-counts** a read silent at two records of one locus, so it could not be a component
/// of a per-sample total even if the meaning fitted. And reads **removed as evidence**
/// (`reads_removed_as_evidence` — named at some of a sample's records inside the locus and not
/// at others, so nothing they showed reaches `supported`) yielded no usable observation either.
/// Both are real losses of depth and both are counted by the merge; neither belongs in a column
/// that says what the sample showed here.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct SampleReadCounts {
    /// Reads whose observed sequence matched each written allele, parallel to the record's
    /// allele table, reference first — the `AD` column.
    allele_reads: Vec<u32>,
    /// Reads this sample observed here that no written allele explains: a dropped candidate's
    /// reads, and partial observations. Published as `DP − ΣAD`.
    reads_no_written_allele_explains: u32,
}

impl SampleReadCounts {
    /// Build a sample's counts from the two things they are made of.
    ///
    /// **There is no `depth` parameter**, and that is the point: `DP` is derived, so it cannot
    /// be passed in disagreeing with the `AD` it has to cover.
    ///
    /// # Panics
    ///
    /// When the two together exceed a `u32`. A per-sample depth at one locus is bounded by real
    /// coverage — hundreds of reads, not billions — so this is a corrupt count rather than a
    /// deep locus, and it is caught here rather than wrapping into a small one.
    //
    // No `#[must_use]`, matching this module's other two constructors and
    // `LocusInference::new`: a test that exercises the refusal calls it for the panic alone,
    // and the attribute would make that call a lint error rather than a passing test.
    pub fn new(allele_reads: Vec<u32>, reads_no_written_allele_explains: u32) -> Self {
        let attributed: u64 = allele_reads.iter().map(|reads| u64::from(*reads)).sum();
        let depth = attributed + u64::from(reads_no_written_allele_explains);
        assert!(
            u32::try_from(depth).is_ok(),
            "a sample's depth at one locus is bounded by its coverage, so a total of {depth} \
             reads — {attributed} on written alleles and {reads_no_written_allele_explains} on \
             none — is a corrupt count rather than a deep locus"
        );
        Self {
            allele_reads,
            reads_no_written_allele_explains,
        }
    }

    /// The `AD` column: reads matching each written allele, reference first.
    #[inline]
    #[must_use]
    pub fn allele_reads(&self) -> &[u32] {
        &self.allele_reads
    }

    /// The `DP` column: every read the sample observed here, explained or not.
    ///
    /// Derived from the two stored counts, never stored, so it cannot contradict them.
    #[inline]
    #[must_use]
    pub fn depth(&self) -> u32 {
        // PANIC-FREE: `Self::new` refused a total above `u32::MAX`, so neither the sum nor the
        // addition below can overflow.
        let attributed: u32 = self.allele_reads.iter().sum();
        attributed.saturating_add(self.reads_no_written_allele_explains)
    }

    /// **`DP` minus the sum of `AD`: the reads no written allele explains.** A dropped
    /// candidate's reads and partial observations — stutter at a tract, a truncated candidate
    /// at either kind of locus — which is the per-sample artifact signal a downstream filter
    /// can read without re-running anything.
    ///
    /// Stored rather than subtracted, which is why it cannot come out negative and why
    /// [`Self::depth`] is the derived one of the pair.
    #[inline]
    #[must_use]
    pub fn unexplained_reads(&self) -> u32 {
        self.reads_no_written_allele_explains
    }
}

/// **The cohort-pooled mapping qualities of one allele's reads** — what `MQREF` and `MQALT`
/// are means of.
///
/// **Pooled over every sample of the cohort that had a read on this allele, called or not.**
/// That is production's rule — its writer sums each sample's per-allele observation count and
/// mapping-quality total with no test on whether the sample was called
/// (`src/vcf/record_encode.rs:391-401`) — and it is the same principle spec §7 applies in
/// writing a no-called sample's `DP` and `AD` beside its `./.`: the evidence exists even where
/// the call does not.
///
/// A real variant's reads map about as well as the reference's; reads carried in from a
/// paralogous copy elsewhere in the genome map worse, and `MQDIFF` — this allele's mean less
/// the reference's — is where that shows.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct MapqPool {
    /// How many reads across the cohort supported this allele.
    ///
    /// **The same reads `AD` counts**, which is why [`VcfRecord::new`] asserts this equals the
    /// samples' `AD` for the allele: in production the two are literally one field, and a pool
    /// summed over a different set would give an `MQDIFF` computed over reads the `AD` beside
    /// it does not describe.
    pub reads: u64,
    /// Their mapping qualities, summed.
    pub mapq_sum: u64,
}

impl MapqPool {
    /// The mean mapping quality, or `None` where no read in the cohort reached this allele.
    ///
    /// **`None` is not zero and the file spells them differently:** an allele nobody's reads
    /// reached has no mean, and writing `0` would claim every read mapped as badly as possible.
    #[inline]
    #[must_use]
    pub fn mean(self) -> Option<f64> {
        (self.reads > 0).then(|| self.mapq_sum as f64 / self.reads as f64)
    }
}

/// **The one `FILTER` value a record carries.**
///
/// Four values in one namespace: three of production's four — one from its SNP/indel writer, two
/// from its repeat-tract writer — plus `PASS`. There is no missing filter; a record always says
/// which of these it is. Production's third repeat-tract value, `notPeriodic`, went with the
/// periodicity check that minted it (owner, 2026-10-22; `candidate_alleles_ssr.md` §7).
///
/// **A loop that ran out of passes reaches the file as [`Self::EmDidNotConverge`] rather than as a
/// separate flag.** The VCF output plan (`impl_plan/vcf_output.md`) lists `converged` among the
/// record's contents; it is carried here instead, because spec §8 gives a record exactly one filter
/// value and a boolean beside it would be a second spelling of the same fact — the shape that lets
/// two fields disagree. Nothing is lost: the fact still reaches the output, which is what
/// `calling_em_loop.md` §6 requires of it.
///
/// **Which refusals are written and which are dropped is not this module's decision.** The
/// emission steps own it, and production answers it both ways today: its SNP/indel writer drops
/// every rejection silently, while its tract writer emits the locus on its filter with every
/// sample no-called. What the format fixes is the vocabulary and the shape of a written
/// refusal (spec §8).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum FilterVerdict {
    /// Every filter passed.
    Pass,
    /// **The calling loop ran out of passes before its frequencies stopped moving.** The record
    /// is written, not dropped: one hard locus must not kill a cohort run, and a genotype from
    /// a loop that did not settle is a weaker claim than one from a loop that did — which
    /// nothing downstream could otherwise tell (`calling_em_loop.md` §6).
    EmDidNotConverge,
    /// More candidate alleles segregate at the tract than the caller admits.
    TooManyAlleles,
}

impl FilterVerdict {
    /// The value as it is written in the `FILTER` column.
    #[inline]
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::EmDidNotConverge => "EMNoConv",
            Self::TooManyAlleles => "tooManyAlleles",
        }
    }
}

/// **What makes a record a repeat-tract record**: the tract's motif, from which the `STR` flag,
/// `RU` and `PERIOD` are all written — or, at an STR bundle, its runs' motifs and each allele's
/// run counts (`str_bundle_loci.md` §7.5).
///
/// **`PERIOD` is not stored, it is the motif's length.** The two cannot disagree, which is the
/// whole reason to hold one field rather than two — production writes the period and never the
/// motif at all, so a consumer wanting the repeat unit has to go back to the reference for it.
///
/// **Holds the crate's [`Motif`]** rather than bytes of its own: a motif is `1..=MAX_MOTIF_LEN`
/// bases by construction, never heap-allocated, and hands out its period as a checked type. So
/// there is no empty motif to refuse here and no `PERIOD=0` to write — the state is
/// unrepresentable rather than merely rejected.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct TractAnnotation {
    repeat: RepeatGround,
    /// How the record was widened over the tract's flanks, if it was
    /// (`str_edge_deletion_alleles.md` §5.8). Boxed: nearly every tract record is not.
    widening: Option<Box<TractWidening>>,
    /// **Where an STR bundle's flank bases end**, at a bundle whose window holds flank bases beside
    /// its runs; `None` at a segment and at a bundle with no run. Read by the hidden-duplication
    /// filter, which writes a dropped window record's flank changes as a record of their own
    /// ([`crate::run::paralog_filter::flank_changes`]).
    window_flanks: Option<WindowFlanks>,
    /// **Each covering sample's reads by the bases they show over each window flank**, crossing
    /// and partial reads alike, at an STR bundle with window flanks; `None` elsewhere. Never
    /// written: the hidden-duplication filter counts a window record's flank changes on these
    /// reads ([`crate::run::paralog_filter::flank_changes`]).
    flank_reads: Option<Box<[SampleFlankReads]>>,
}

/// **How many of an STR bundle record's reference bases lie before its first run and after its
/// last one** — the window's flank bases, which the SNP/indel path no longer calls
/// (`str_bundle_loci.md` §7.2) — **and which alleles can be cut there.**
///
/// An allele's own flanks are its first `left` and its last `right` bases, as candidate selection
/// cuts a window sequence, so a repeat-length change stays between them. That cut is only the
/// allele's flanks where the allele's runs lie exactly between the two: an allele with a base
/// inserted or deleted in a flank has its runs shifted, and its first `left` bases then hold a
/// repeat base, not a flank. `cuts_cleanly` says which, at the allele's index, from the allele's
/// run parse (`run_parse.rs`).
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct WindowFlanks {
    /// Reference bases before the first run.
    pub left: u16,
    /// Reference bases after the last run.
    pub right: u16,
    /// Whether allele `i`'s runs start `left` bases in and end `right` bases from its end, at
    /// the allele's index. Always true for the reference.
    pub cuts_cleanly: Box<[bool]>,
}

/// The repeat ground a tract record annotates: one motif, or an STR bundle's runs.
#[derive(Clone, PartialEq, Eq, Debug)]
enum RepeatGround {
    /// An STR segment's motif.
    Segment(Motif),
    /// An STR bundle: its reference runs' motifs in hull order, and each allele's run counts at
    /// the allele's index in the record — `REPCNB`.
    Bundle {
        run_motifs: Box<[Motif]>,
        run_counts_per_allele: Vec<Box<[u32]>>,
    },
}

/// **How an STR record was widened over its flanks** (`str_edge_deletion_alleles.md` §5.8):
/// what the gathering of the calls needs to find the generic records the widening overlaps,
/// and what `REPCN` needs to count the repeat rather than the flank.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct TractWidening {
    /// Flank bases the record's reference took before the tract, and after it — over the
    /// generic records it absorbed as well, once the gathering of the calls has merged them
    /// (`str_edge_deletion_alleles.md` §6), which is why a byte is not enough.
    pub left: u16,
    pub right: u16,
    /// How many flank bases each allele was given around its spelling, at the allele's index.
    pub flank_bases_per_allele: Vec<u16>,
    /// How far each allele reaches into the left flank and into the right one, as the generic
    /// path places its deletion — the flank bases a carrier of it has not got where the
    /// generic path looks. At the allele's index; the reference's is `(0, 0)`.
    pub reach_per_allele: Vec<(u8, u8)>,
    /// **The reference base just before the widened span**, or `None` where the span starts at
    /// the contig's first base. Kept whether or not an allele is empty, because merging a
    /// generic record into the record can make one empty where none was, and nothing past
    /// assembly holds the reference to fetch it from.
    pub base_before: Option<u8>,
}

impl TractAnnotation {
    /// Build the annotation from the tract's motif, on the reference strand.
    #[inline]
    pub fn new(motif: Motif) -> Self {
        Self {
            repeat: RepeatGround::Segment(motif),
            widening: None,
            window_flanks: None,
            flank_reads: None,
        }
    }

    /// Build an STR bundle record's annotation (`str_bundle_loci.md` §7.5): its runs' motifs, in
    /// hull order, and each of the record's alleles' run counts, at the allele's index — one count
    /// per run each.
    ///
    /// # Panics
    ///
    /// If an allele's counts are not one per run.
    #[must_use]
    pub fn bundle(run_motifs: Box<[Motif]>, run_counts_per_allele: Vec<Box<[u32]>>) -> Self {
        assert!(
            run_counts_per_allele
                .iter()
                .all(|counts| counts.len() == run_motifs.len()),
            "an STR bundle allele carries one count per run of the bundle"
        );
        Self {
            repeat: RepeatGround::Bundle {
                run_motifs,
                run_counts_per_allele,
            },
            widening: None,
            window_flanks: None,
            flank_reads: None,
        }
    }

    /// **The same bundle annotation with each of the record's alleles' run counts** — at the
    /// allele's index, one count per run each. A segment's annotation comes back unchanged.
    ///
    /// # Panics
    ///
    /// If an allele's counts are not one per run.
    #[must_use]
    pub fn with_run_counts_of_alleles(self, counts: Vec<Box<[u32]>>) -> Self {
        match self.repeat {
            RepeatGround::Bundle { run_motifs, .. } => Self {
                widening: self.widening,
                window_flanks: self.window_flanks,
                flank_reads: self.flank_reads,
                ..Self::bundle(run_motifs, counts)
            },
            RepeatGround::Segment(_) => self,
        }
    }

    /// Whether this annotates an STR bundle rather than a segment.
    #[inline]
    #[must_use]
    pub fn is_bundle(&self) -> bool {
        matches!(self.repeat, RepeatGround::Bundle { .. })
    }

    /// **The repeat units the record writes as `RU`, in order** — a segment's one motif, or a
    /// bundle's runs' motifs in hull order; none for a bundle with no run, which writes no `STR`,
    /// `RU` or `PERIOD` (`vcf_output.md` §3: the three travel together).
    pub fn units(&self) -> &[Motif] {
        match &self.repeat {
            RepeatGround::Segment(motif) => std::slice::from_ref(motif),
            RepeatGround::Bundle { run_motifs, .. } => run_motifs,
        }
    }

    /// **`REPCNB` for allele `index`**: its run counts joined by `_` — `20_8_8` — or `None` at a
    /// segment, whose count is `REPCN`, and at a bundle with no run.
    #[must_use]
    pub fn run_counts_of_allele(&self, index: usize) -> Option<String> {
        match &self.repeat {
            RepeatGround::Bundle {
                run_motifs,
                run_counts_per_allele,
            } if !run_motifs.is_empty() => run_counts_per_allele.get(index).map(|counts| {
                counts
                    .iter()
                    .map(u32::to_string)
                    .collect::<Vec<_>>()
                    .join("_")
            }),
            _ => None,
        }
    }

    /// The same annotation for a record widened over its flanks.
    #[must_use]
    pub fn widened(self, widening: TractWidening) -> Self {
        // A widened record's alleles carry flank bases past the window's, so the window's cut no
        // longer marks their flanks.
        Self {
            widening: Some(Box::new(widening)),
            window_flanks: None,
            ..self
        }
    }

    /// How the record was widened over its flanks, if it was.
    #[inline]
    #[must_use]
    pub fn widening(&self) -> Option<&TractWidening> {
        self.widening.as_deref()
    }

    /// The same annotation, saying where the bundle's window flanks end.
    #[must_use]
    pub fn with_window_flanks(self, window_flanks: WindowFlanks) -> Self {
        Self {
            window_flanks: Some(window_flanks),
            ..self
        }
    }

    /// The same annotation, carrying each covering sample's reads over the window flanks.
    #[must_use]
    pub fn with_flank_reads(self, flank_reads: Option<Vec<SampleFlankReads>>) -> Self {
        Self {
            flank_reads: flank_reads.map(Vec::into_boxed_slice),
            ..self
        }
    }

    /// Each covering sample's reads over the window flanks, where the record carries them.
    #[inline]
    #[must_use]
    pub fn flank_reads(&self) -> Option<&[SampleFlankReads]> {
        self.flank_reads.as_deref()
    }

    /// Where the bundle's window flanks end, where it has them ([`WindowFlanks`]).
    #[inline]
    #[must_use]
    pub fn window_flanks(&self) -> Option<&WindowFlanks> {
        self.window_flanks.as_ref()
    }

    /// **The annotation of a record whose alleles were rebuilt from this one's**: allele `i` of
    /// the new record is built on allele `origins[i]` of this one, so an STR bundle's run
    /// counts follow it there, and the record is widened as `widening` says.
    ///
    /// # Panics
    ///
    /// If an origin names an allele a bundle's counts do not hold, where it holds any.
    #[must_use]
    pub(crate) fn rebuilt_over(self, origins: &[usize], widening: TractWidening) -> Self {
        let repeat = match self.repeat {
            RepeatGround::Bundle {
                run_motifs,
                run_counts_per_allele,
            } => RepeatGround::Bundle {
                run_counts_per_allele: if run_counts_per_allele.is_empty() {
                    Vec::new()
                } else {
                    origins
                        .iter()
                        .map(|&origin| run_counts_per_allele[origin].clone())
                        .collect()
                },
                run_motifs,
            },
            segment @ RepeatGround::Segment(_) => segment,
        };
        // Renumbered and widened: the window's cut no longer marks these alleles' flanks.
        Self {
            repeat,
            widening: Some(Box::new(widening)),
            window_flanks: None,
            flank_reads: None,
        }
    }

    /// **`REPCN` for allele `index` of the record**: [`repeat_copies_of`](Self::repeat_copies_of)
    /// over its bases less the flank bases a widened record gave it.
    #[inline]
    #[must_use]
    pub fn repeat_copies_of_allele(&self, index: usize, allele: &[u8]) -> usize {
        let flank_bases = self
            .widening
            .as_ref()
            .and_then(|widening| widening.flank_bases_per_allele.get(index))
            .map_or(0, |&bases| usize::from(bases));
        self.repeat_copies_of(&allele[..allele.len().saturating_sub(flank_bases)])
    }

    #[cfg(test)]
    /// The `RU` field of a segment record: the motif's bases. At a bundle, its first run's
    /// ([`Self::units`] has them all).
    #[inline]
    #[must_use]
    pub fn motif(&self) -> &[u8] {
        self.units().first().map_or(&[], |motif| motif.as_bytes())
    }

    /// The `PERIOD` field of a segment record: the motif's length in bases. At a bundle, its
    /// first run's.
    #[inline]
    #[must_use]
    pub fn period(&self) -> usize {
        self.units().first().map_or(0, Motif::period)
    }

    /// **How many whole repeat units an allele's sequence holds** — one entry of `REPCN`.
    ///
    /// Derived from the allele rather than stored, so it cannot drift from the sequence the
    /// same record writes. Taken over the tract sequence as the record holds it, which is
    /// before the encoder's padding base is applied: that base is presentation and would
    /// otherwise inflate a count by a fraction of a unit.
    ///
    /// Truncating, as production's is: a tract carrying a partial final unit reports the whole
    /// ones it has.
    #[inline]
    #[must_use]
    pub fn repeat_copies_of(&self, allele: &[u8]) -> usize {
        // A bundle has no one period; its counts are `REPCNB`, and this is never asked of one.
        match self.period() {
            0 => 0,
            period => allele.len() / period,
        }
    }
}

#[cfg(test)]
mod tests;
