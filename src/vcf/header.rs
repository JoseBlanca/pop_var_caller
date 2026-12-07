//! **What the file says about the run that produced it** — the metadata behind every `##` line
//! and the `#CHROM` line (`doc/devel/ng/spec/vcf_output.md` §4).
//!
//! This is the header's *content*, not its text: rendering belongs to a later step. What lives
//! here is the set of facts a header states, and the refusals that stop a header from stating
//! something a reader could not act on.
//!
//! **Refused rather than asserted, and the distinction is deliberate.** The record type in this
//! module's parent panics on a bad record, because every one of its invariants binds two things
//! the same worker built moments apart — a violation is a wiring defect, not an input. Header
//! metadata is the opposite: sample names come from the alignment files, contigs from the
//! reference, the command line from whoever typed it. Two files naming the same sample is a
//! *run* someone can fix, so it is a `Result`, which is what production's header builder does
//! for the same reason ([`src/vcf/header.rs`](../../../vcf/header.rs)).

use std::borrow::Cow;
use std::collections::HashSet;

use thiserror::Error;

use crate::neighbour_evidence::stage::NeighbourEvidenceDecision;
use crate::types::Ploidy;

/// The largest contig length a VCF `##contig` line can carry.
///
/// **The VCF integer type is 32-bit signed**, so a longer contig cannot be written honestly;
/// production refuses it rather than truncating, and so does this. No real assembly is near it
/// — the largest human chromosome is about 249 million bases, one part in nine of the ceiling —
/// so this catches a corrupt reference index rather than a large genome.
pub const MAX_CONTIG_LENGTH: u64 = i32::MAX as u64;

/// **What the header states about the run**, before any of it is rendered as text.
///
/// Built once per run and refused if it says anything a reader could not act on. The
/// constructor is the only way in, so a metadata value in hand has already passed every check
/// in [`HeaderMetadataError`].
// **`Eq` is gone, and cannot come back**: the metadata now carries the filter's fitted rate and
// its resolved cut, which are floating-point, and `Eq` promises a reflexivity floats do not have.
#[derive(Clone, PartialEq, Debug)]
pub struct VcfHeaderMetadata {
    contigs: Vec<HeaderContig>,
    sample_names: Vec<String>,
    command_line: String,
    reference_path: String,
    log_file_name: String,
    parameters_source: String,
    /// What the hidden-duplication filter was calibrated to, when it ran. `None` — the default,
    /// and what every run wrote before the filter existed — emits neither the `##paralogFilter=`
    /// line nor the filter's three declarations, which is what keeps a filter-off run's header
    /// byte for byte the header it wrote before.
    hidden_paralog: Option<HiddenParalogProvenance>,
    /// Whether the low-base-quality test ran (`--low-base-quality-weight` above zero). `false`,
    /// the default, leaves its `INFO` declaration out, for the reason the filter's are left out.
    low_base_quality_test: bool,
    /// Whether the neighbour-evidence pass runs, and why (`neighbour_evidence_pass.md` §4.1).
    /// `None` — a command that never decides, such as one writing a fixture — writes no
    /// `##neighbourEvidence=` line; a calling run always decides, and states the decision either
    /// way.
    neighbour_evidence: Option<NeighbourEvidenceDecision>,
}

impl VcfHeaderMetadata {
    /// **Say that the low-base-quality test ran**, so its `BQPEN` field is declared. Consuming,
    /// for the reason [`Self::the_hidden_duplication_filter_ran`] is.
    #[must_use]
    pub fn the_low_base_quality_test_ran(mut self) -> Self {
        self.low_base_quality_test = true;
        self
    }

    /// Whether the low-base-quality test ran, so its `BQPEN` field is declared.
    #[must_use]
    pub fn low_base_quality_test(&self) -> bool {
        self.low_base_quality_test
    }

    /// **Say whether the neighbour-evidence pass runs, and why** — decided once, before the
    /// file is opened (`neighbour_evidence_pass.md` §5). Consuming, for the reason
    /// [`Self::the_hidden_duplication_filter_ran`] is.
    #[must_use]
    pub fn the_neighbour_evidence_decision(mut self, decision: NeighbourEvidenceDecision) -> Self {
        self.neighbour_evidence = Some(decision);
        self
    }

    /// Whether the neighbour-evidence pass runs, when the run decided.
    #[must_use]
    pub fn neighbour_evidence(&self) -> Option<&NeighbourEvidenceDecision> {
        self.neighbour_evidence.as_ref()
    }

    /// **Say that the hidden-duplication filter ran, and what it was calibrated to.**
    ///
    /// Consuming, so the header cannot be built and then quietly amended: what a header states is
    /// settled before the file is opened. Called only on the filter's on-path — a run with it off
    /// never calls this, and its header is the one it wrote before the filter existed.
    #[must_use]
    pub fn the_hidden_duplication_filter_ran(mut self, as_: HiddenParalogProvenance) -> Self {
        self.hidden_paralog = Some(as_);
        self
    }

    /// Gather what the header will state, checking what a header cannot honestly say.
    ///
    /// `sample_names` must be **in the run's sample order** — the same order every record's
    /// sample columns are in. Nothing here can check that (a permutation is still a list of
    /// distinct names); it is the run's to get right, and it is why the order is named in the
    /// parameter's own documentation rather than left implied.
    ///
    /// # Errors
    ///
    /// See [`HeaderMetadataError`]. An **empty contig list is accepted**, matching production:
    /// a run given a reference with no contigs has nothing to say about them, which is a
    /// strange run rather than an unwritable header.
    pub fn try_new(
        contigs: Vec<HeaderContig>,
        sample_names: Vec<String>,
        command_line: String,
        reference_path: String,
        log_file_name: String,
        parameters_source: String,
    ) -> Result<Self, HeaderMetadataError> {
        if sample_names.is_empty() {
            return Err(HeaderMetadataError::NoSamples);
        }
        let mut seen_samples = HashSet::with_capacity(sample_names.len());
        for name in &sample_names {
            if name.is_empty() {
                return Err(HeaderMetadataError::EmptySampleName);
            }
            if !seen_samples.insert(name.as_str()) {
                return Err(HeaderMetadataError::DuplicateSampleName(name.clone()));
            }
        }

        let mut seen_contigs = HashSet::with_capacity(contigs.len());
        for contig in &contigs {
            if contig.name.is_empty() {
                return Err(HeaderMetadataError::EmptyContigName);
            }
            if !seen_contigs.insert(contig.name.as_str()) {
                return Err(HeaderMetadataError::DuplicateContigName(
                    contig.name.clone(),
                ));
            }
            if contig.length > MAX_CONTIG_LENGTH {
                return Err(HeaderMetadataError::ContigTooLong {
                    name: contig.name.clone(),
                    length: contig.length,
                });
            }
        }

        Ok(Self {
            contigs,
            sample_names,
            command_line,
            reference_path,
            log_file_name,
            parameters_source,
            hidden_paralog: None,
            low_base_quality_test: false,
            neighbour_evidence: None,
        })
    }

    /// The contigs, in the reference's own order — one `##contig` line each.
    #[inline]
    #[must_use]
    pub fn contigs(&self) -> &[HeaderContig] {
        &self.contigs
    }

    /// The sample names, in the run's sample order — the tail of the `#CHROM` line, and the
    /// order every record's sample columns are in.
    #[inline]
    #[must_use]
    pub fn sample_names(&self) -> &[String] {
        &self.sample_names
    }

    /// The `##source` value: what wrote the file, and which build of it.
    ///
    /// **Derived rather than stored**, so a run cannot claim to have been written by something
    /// other than the binary that wrote it.
    #[inline]
    #[must_use]
    pub fn source(&self) -> String {
        format!("pvc {}", env!("CARGO_PKG_VERSION"))
    }

    /// The `##commandline` value: the invocation, as it was typed.
    #[inline]
    #[must_use]
    pub fn command_line(&self) -> &str {
        &self.command_line
    }

    /// The `##reference` value: the reference this run was called against.
    #[inline]
    #[must_use]
    pub fn reference_path(&self) -> &str {
        &self.reference_path
    }

    /// The `##pvcLog` value: the run's log, which holds the inputs by name, every setting and the
    /// parameters the run scored with (`doc/devel/ng/spec/command_line.md` §7.6).
    ///
    /// **A file name, not a path**: the two usually travel as a directory, and an absolute path
    /// would be stale the first time the pair moved.
    #[inline]
    #[must_use]
    pub fn log_file_name(&self) -> &str {
        &self.log_file_name
    }

    /// The `##pvcParameters` value: where the run's numbers came from — `defaults`, or the
    /// parameters file's name and its MD5 — so a VCF parted from its log still says it.
    #[inline]
    #[must_use]
    pub fn parameters_source(&self) -> &str {
        &self.parameters_source
    }
}

/// **One contig, as the header states it**: its name, its length, and its digest where the run
/// has one.
///
/// A projection of the reference's own [`ContigInfo`](crate::reference_info::ContigInfo),
/// keeping the three things a `##contig` line carries and dropping the file geometry, which
/// says where bases live in a FASTA and means nothing in a VCF.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct HeaderContig {
    /// The contig's name — the same string every record's `CHROM` column names.
    pub name: String,
    /// Its length in bases.
    pub length: u64,
    /// Its MD5, where the run read the reference's bases.
    ///
    /// **`None` is honest, not missing.** A run driven from a `.fai` alone never saw the
    /// sequence, so it has no digest to state; the attribute is then left off the line rather
    /// than invented. Production's SNP/indel writer states it and its repeat-tract writer never
    /// does — this carries it when the run has it, which is neither of those two behaviours.
    pub md5: Option<[u8; 16]>,
}

/// What a header cannot honestly state.
///
/// Every one of these is reachable from a run's inputs rather than from a defect in this crate,
/// which is why they are errors and not assertions.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum HeaderMetadataError {
    /// A VCF names its samples in the `#CHROM` line, and a cohort has at least one.
    #[error("a cohort has at least one sample, and this header names none")]
    NoSamples,

    /// **Two samples of one run carrying one name.** Every record's columns are positional, so
    /// nothing downstream could tell the two apart — the file would be ambiguous rather than
    /// wrong, which is worse.
    #[error(
        "two samples of this run are both named `{0}`: the file's sample columns are \
         positional, so nothing reading it could tell them apart"
    )]
    DuplicateSampleName(String),

    /// A sample with no name at all — a column heading that names nothing.
    #[error("a sample of this run has an empty name, so its column would head nothing")]
    EmptySampleName,

    /// Two contigs of one reference carrying one name, which makes every `CHROM` ambiguous.
    #[error(
        "two contigs of this reference are both named `{0}`, so the CHROM column could not \
         say which one a record is on"
    )]
    DuplicateContigName(String),

    /// A contig with no name at all.
    #[error("a contig of this reference has an empty name, so no record could name it")]
    EmptyContigName,

    /// **A contig longer than a VCF can state.** The format's integers are 32-bit signed, so
    /// the length is refused rather than truncated into a plausible smaller one.
    #[error(
        "contig `{name}` is {length} bases and a VCF states a contig length as a 32-bit \
         signed integer, so anything above {MAX_CONTIG_LENGTH} cannot be written honestly"
    )]
    ContigTooLong {
        /// Which contig.
        name: String,
        /// Its stated length.
        length: u64,
    },
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contig(name: &str, length: u64) -> HeaderContig {
        HeaderContig {
            name: name.to_string(),
            length,
            md5: None,
        }
    }

    fn metadata(
        contigs: Vec<HeaderContig>,
        samples: &[&str],
    ) -> Result<VcfHeaderMetadata, HeaderMetadataError> {
        VcfHeaderMetadata::try_new(
            contigs,
            samples.iter().map(|name| (*name).to_string()).collect(),
            "ng call --reference ref.fa".to_string(),
            "/genomes/ref.fa".to_string(),
            "pvc_calls.log".to_string(),
            "defaults".to_string(),
        )
    }

    #[test]
    fn a_header_states_the_run_it_came_from() {
        let header = metadata(vec![contig("chr1", 248_956_422)], &["HG002", "HG003"])
            .expect("a well-formed header");

        assert_eq!(header.sample_names(), ["HG002", "HG003"]);
        assert_eq!(header.contigs()[0].name, "chr1");
        assert_eq!(header.command_line(), "ng call --reference ref.fa");
        assert_eq!(header.reference_path(), "/genomes/ref.fa");
        assert_eq!(header.log_file_name(), "pvc_calls.log");
        assert_eq!(header.parameters_source(), "defaults");
        // The source names this binary and its version, so a file cannot claim another writer.
        assert!(header.source().starts_with("pvc "));
        assert!(header.source().len() > "pvc ".len());
    }

    #[test]
    fn a_contig_digest_is_absent_rather_than_invented_when_the_run_never_read_the_bases() {
        let from_index_alone =
            metadata(vec![contig("chr1", 1_000)], &["one"]).expect("a well-formed header");
        assert_eq!(from_index_alone.contigs()[0].md5, None);

        let from_the_fasta = metadata(
            vec![HeaderContig {
                name: "chr1".to_string(),
                length: 1_000,
                md5: Some([7u8; 16]),
            }],
            &["one"],
        )
        .expect("a well-formed header");
        assert_eq!(from_the_fasta.contigs()[0].md5, Some([7u8; 16]));
    }

    #[test]
    fn a_reference_with_no_contigs_is_accepted() {
        // Production accepts it, and a run with nothing to say about contigs is a strange run
        // rather than an unwritable header.
        let header = metadata(Vec::new(), &["one"]).expect("a header with no contig lines");
        assert!(header.contigs().is_empty());
    }

    #[test]
    fn the_sample_order_is_kept_exactly_as_given() {
        // It is the order every record's columns are in, so the header may not tidy it.
        let header = metadata(Vec::new(), &["c", "a", "b"]).expect("a well-formed header");
        assert_eq!(header.sample_names(), ["c", "a", "b"]);
    }

    #[test]
    fn a_cohort_with_no_samples_is_refused() {
        assert_eq!(
            metadata(vec![contig("chr1", 1_000)], &[]),
            Err(HeaderMetadataError::NoSamples)
        );
    }

    #[test]
    fn two_samples_of_one_name_are_refused() {
        assert_eq!(
            metadata(Vec::new(), &["HG002", "HG003", "HG002"]),
            Err(HeaderMetadataError::DuplicateSampleName(
                "HG002".to_string()
            ))
        );
    }

    #[test]
    fn a_sample_with_no_name_is_refused() {
        assert_eq!(
            metadata(Vec::new(), &["HG002", ""]),
            Err(HeaderMetadataError::EmptySampleName)
        );
    }

    #[test]
    fn two_contigs_of_one_name_are_refused() {
        assert_eq!(
            metadata(vec![contig("chr1", 1_000), contig("chr1", 2_000)], &["one"]),
            Err(HeaderMetadataError::DuplicateContigName("chr1".to_string()))
        );
    }

    #[test]
    fn a_contig_with_no_name_is_refused() {
        assert_eq!(
            metadata(vec![contig("", 1_000)], &["one"]),
            Err(HeaderMetadataError::EmptyContigName)
        );
    }

    #[test]
    fn a_contig_longer_than_the_format_can_state_is_refused() {
        assert_eq!(
            metadata(vec![contig("huge", MAX_CONTIG_LENGTH + 1)], &["one"]),
            Err(HeaderMetadataError::ContigTooLong {
                name: "huge".to_string(),
                length: MAX_CONTIG_LENGTH + 1,
            })
        );
    }

    #[test]
    fn a_contig_at_the_format_ceiling_is_accepted() {
        // The boundary is inclusive: exactly `i32::MAX` is writable.
        let header = metadata(vec![contig("big", MAX_CONTIG_LENGTH)], &["one"])
            .expect("a contig at the ceiling");
        assert_eq!(header.contigs()[0].length, MAX_CONTIG_LENGTH);
    }

    #[test]
    fn the_largest_real_chromosome_is_far_inside_the_ceiling() {
        // Human chr1 is about 249 million bases against a ceiling of about 2.15 billion, so
        // this refusal catches a corrupt index rather than a large genome.
        let human_chr1 = 248_956_422u64;
        assert!(human_chr1 < MAX_CONTIG_LENGTH);
        assert!(MAX_CONTIG_LENGTH / human_chr1 >= 8);
    }
}

/// The VCF version every ng file declares.
///
/// **4.4**, matching both production writers. The version is what tells a reader which spelling
/// rules apply — among them the padding rule for an allele at a contig's first base, which spec
/// §5 relies on.
pub const FILE_FORMAT: &str = "VCFv4.4";

/// The nine fixed column headings, before the sample names.
const FIXED_COLUMN_HEADINGS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

/// **Every `INFO` field the file can carry, declared** — spec §6, in the order records write
/// them.
const INFO_DECLARATIONS: &[&str] = &[
    r#"##INFO=<ID=AF,Number=A,Type=Float,Description="Fitted frequency of each ALT allele, from the calling loop's converged pass">"#,
    r#"##INFO=<ID=AC,Number=A,Type=Integer,Description="Copies of each ALT allele in the called genotypes">"#,
    r#"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total called allele copies (no-call samples excluded)">"#,
    r#"##INFO=<ID=DP,Number=1,Type=Integer,Description="Sum of the samples' DP">"#,
    r#"##INFO=<ID=ABPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the allele-balance artifact test">"#,
    r#"##INFO=<ID=SPPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the strand and read-position artifact test">"#,
    r#"##INFO=<ID=MQREF,Number=1,Type=Float,Description="Cohort-pooled mean mapping quality of reads supporting REF">"#,
    r#"##INFO=<ID=MQALT,Number=A,Type=Float,Description="Cohort-pooled mean mapping quality of reads supporting each ALT">"#,
    r#"##INFO=<ID=MQDIFF,Number=A,Type=Float,Description="MQALT minus MQREF per ALT; negative means ALT reads map worse (multi-mapper fingerprint)">"#,
    r#"##INFO=<ID=STR,Number=0,Type=Flag,Description="This record is a repeat-tract locus: an STR segment, or an STR bundle with at least one run">"#,
    r#"##INFO=<ID=RU,Number=.,Type=String,Description="Repeat unit of the tract, reference strand; at an STR bundle, one per run in order">"#,
    r#"##INFO=<ID=PERIOD,Number=.,Type=Integer,Description="Repeat unit length in bases; at an STR bundle, one per run in order">"#,
    r#"##INFO=<ID=REPSTART,Number=1,Type=Integer,Description="STR record whose call reads the bases beside the repeat: first reference base of the repeat">"#,
    r#"##INFO=<ID=REPEND,Number=1,Type=Integer,Description="STR record whose call reads the bases beside the repeat: last reference base of the repeat">"#,
];

/// **What the low-base-quality test adds to the header, and only when it ran** — for the reason
/// the hidden-duplication filter's declarations below are conditional.
const LOW_BASE_QUALITY_DECLARATION: &str = r#"##INFO=<ID=BQPEN,Number=1,Type=Float,Description="Phred subtracted from QUAL by the low-base-quality artifact test">"#;

/// **What the hidden-duplication filter adds to the header, and only when it ran.**
///
/// Three declarations and, beside them, the `##paralogFilter=` line
/// ([`HiddenParalogProvenance`]) saying what the run was calibrated to. They are **not** in the
/// unconditional lists above, and that is deliberate: the standing oracle for the whole filter is
/// that a run with it off writes byte for byte what the run wrote before the filter existed
/// (`hidden_paralog_filter.md` §1.1 goal 7, §10), and a declaration emitted always would break
/// that on the header alone. A file that declares a filter it never applied is also a small lie —
/// a reader cannot tell "nothing was flagged" from "the filter did not run".
const HIDDEN_PARALOG_DECLARATIONS: &[&str] = &[
    r#"##INFO=<ID=PARALOG_LR,Number=1,Type=Float,Description="Log likelihood ratio of a hidden paralog over a real variant, from coverage and allele balance across samples">"#,
    r#"##INFO=<ID=PARALOG_POST,Number=1,Type=Float,Description="Posterior probability that this locus is a hidden paralog, under the paralog rate fitted around it (over the whole run where --hidden-dup-window is 0)">"#,
    r#"##FILTER=<ID=hiddenDup,Description="Better explained by a reference-collapsed duplication than by a variant; tail FDR at or below the run's target">"#,
    r#"##FILTER=<ID=foreignDiff,Description="A heterozygous call two of whose variant read pairs share a difference from the reference where no variant is called, at PARALOG_POST at or above the rule's gate: likely made by reads of another copy of the sequence">"#,
];

/// **The shared-difference rule's id**, as it appears in a tagged record's `FILTER` column —
/// declared beside the hidden-duplication filter's, whose pass applies it
/// (`hidden_paralog_filter.md` §12).
pub const FOREIGN_DIFFERENCE_FILTER_ID: &str = "foreignDiff";

/// **The filter's id, as it appears in a removed record's `FILTER` column.**
///
/// Here rather than beside the pass that writes it, because a `FILTER` value a record carries and
/// the `##FILTER` line that declares it are one fact spelled twice — and a file whose records
/// carry an id its header does not declare is invalid VCF. `the_declared_filter_id_is_the_one_a_record_carries`
/// is what holds the two together.
pub const HIDDEN_PARALOG_FILTER_ID: &str = "hiddenDup";

/// **How a record's likelihood ratio is written**, and how the header writes the cut it is
/// compared against — one number of decimals, because an operator auditing why a record went
/// compares the two as written and a difference must be a real one.
pub const PARALOG_RATIO_DECIMALS: usize = 4;

/// How a record's posterior probability is written, and how the header writes the fitted rate it
/// is read against.
pub const PARALOG_POSTERIOR_DECIMALS: usize = 6;

/// **What the run calibrated the hidden-duplication filter to** — the `##paralogFilter=` line.
///
/// A dropped record leaves no trace in the file, so without this a reader cannot tell a run that
/// removed nothing from one that was never asked to remove anything. Production writes the first
/// four fields; the fifth is ng's addition, and it says how much of the cohort the coverage
/// evidence rested on — a filter fitted on two samples of sixty-three is a different statement
/// from one fitted on all of them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HiddenParalogProvenance {
    /// The operator's target false-discovery rate among the records removed.
    pub target_fdr: f64,
    /// The fitted rate at which this run's loci are hidden duplications.
    pub paralog_rate: f64,
    /// The likelihood ratio the target resolved to, or `None` where no bin reached it.
    pub lr_cut: Option<f64>,
    /// Whether the rate was fitted, or the documented fallback was used instead.
    pub rate_was_fitted: bool,
    /// How many samples had a fitted coverage model.
    pub samples_with_a_coverage_model: usize,
    /// How many samples the run has.
    pub samples_in_the_run: usize,
    /// The windowed duplication rate the run used instead of the one run-wide rate, where
    /// `--hidden-dup-window` is above 0 — the default. `None`, at a window of 0, writes the line
    /// without the windowed fields.
    pub windowed: Option<WindowedPriorProvenance>,
}

/// **What the windowed duplication rate ran with** — appended to the `##paralogFilter=` line as
/// `window=W;shrink=K;pull_to=R;post_cut=P`.
///
/// `post_cut` is the probability the tail false-discovery rule resolved to, which is what decides
/// a record in a windowed run; the line's `pi` and `lr_cut` are still the run-wide rate and cut,
/// and no longer decide anything on their own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowedPriorProvenance {
    /// The window's width in bases.
    pub window_bases: u64,
    /// The pull towards the typical window's rate, in records.
    pub shrink_records: f64,
    /// The typical window's rate, which every window was pulled towards.
    pub pulled_towards: f64,
    /// The probability the cut resolved to, or `None` where nothing is flagged.
    pub posterior_cut: Option<f64>,
}

impl HiddenParalogProvenance {
    /// The line's value, in production's spelling with ng's field appended.
    ///
    /// **The cut is written to the same number of decimals a record's `PARALOG_LR` is**, so an
    /// operator can compare the two as written.
    #[must_use]
    pub fn as_header_value(&self) -> String {
        let Self {
            target_fdr,
            paralog_rate,
            lr_cut,
            rate_was_fitted,
            samples_with_a_coverage_model,
            samples_in_the_run,
            windowed,
        } = self;
        let cut = match lr_cut {
            Some(lr) => format!("{:.*}", PARALOG_RATIO_DECIMALS, lr),
            None => "none".to_string(),
        };
        let windowed = match windowed {
            None => String::new(),
            Some(WindowedPriorProvenance {
                window_bases,
                shrink_records,
                pulled_towards,
                posterior_cut,
            }) => {
                let posterior_cut = match posterior_cut {
                    Some(p) => format!("{:.*}", PARALOG_POSTERIOR_DECIMALS, p),
                    None => "none".to_string(),
                };
                format!(
                    ";window={window_bases};shrink={shrink_records};pull_to={:.*};\
post_cut={posterior_cut}",
                    PARALOG_POSTERIOR_DECIMALS, pulled_towards
                )
            }
        };
        format!(
            "target_fdr={:.*};pi={:.*};lr_cut={cut};\
em_converged={rate_was_fitted};\
samples_with_coverage_model={samples_with_a_coverage_model}/{samples_in_the_run}{windowed}",
            PARALOG_RATIO_DECIMALS, target_fdr, PARALOG_POSTERIOR_DECIMALS, paralog_rate,
        )
    }
}

/// **Every `FILTER` value the file can carry, declared** — spec §8, `PASS` included.
///
/// Production's repeat-tract writer leaves `PASS` undeclared, which is legal VCF and gratuitous:
/// declaring it costs one line and spares a reader wondering whether the file means something
/// else by it.
const FILTER_DECLARATIONS: &[&str] = &[
    r#"##FILTER=<ID=PASS,Description="All filters passed">"#,
    r#"##FILTER=<ID=EMNoConv,Description="The calling loop did not converge within its pass cap">"#,
    r#"##FILTER=<ID=tooManyAlleles,Description="More candidate alleles segregate than the caller admits">"#,
];

/// `GT`'s declaration as calling writes it: never phased.
pub(crate) const UNPHASED_GENOTYPE_DECLARATION: &str =
    r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype, unphased">"#;

/// `GT`'s declaration where the neighbour-evidence pass ran: it writes the phase it is confident
/// of (`neighbour_evidence_phase_output.md` §3).
pub(crate) const PHASED_GENOTYPE_DECLARATION: &str = r#"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype; phased (|) where PS is set, unphased (/) elsewhere">"#;

/// `PS`'s declaration, where the neighbour-evidence pass ran (phase output spec §3).
pub(crate) const PHASE_SET_DECLARATION: &str = r#"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set: the POS of the first phased record of this block; records of a sample with the same PS are phased together">"#;

/// **What stands in for calling's `GT` declaration where the pass ran**: the phased `GT`, then
/// `PS` beside it.
pub(crate) fn phased_genotype_declarations() -> [String; 2] {
    [
        PHASED_GENOTYPE_DECLARATION.to_string(),
        PHASE_SET_DECLARATION.to_string(),
    ]
}

/// `GP`'s declaration as calling writes it.
const GENOTYPE_POSTERIOR_DECLARATION: &str = r#"##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype posterior probabilities, VCF genotype order">"#;

/// `GP`'s declaration where the neighbour-evidence pass rewrote it (`neighbour_evidence_pass.md`
/// §4.1).
const REFINED_GENOTYPE_POSTERIOR_DECLARATION: &str = r#"##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype posterior probabilities after refinement (imputation), VCF genotype order">"#;

/// **Every `FORMAT` field the file can carry, declared** — spec §7.
const FORMAT_DECLARATIONS: &[&str] = &[
    UNPHASED_GENOTYPE_DECLARATION,
    r#"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Phred probability the called genotype is wrong, capped at 99">"#,
    r#"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Reads this sample observed at the locus, whether or not a written allele explains them">"#,
    r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads whose sequence matched each allele exactly, REF first">"#,
    r#"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods, the most likely genotype 0, VCF genotype order">"#,
    GENOTYPE_POSTERIOR_DECLARATION,
    r#"##FORMAT=<ID=REPCN,Number=.,Type=Integer,Description="Repeat copy number of each called allele, GT order">"#,
    r#"##FORMAT=<ID=REPCNB,Number=.,Type=String,Description="STR bundle records only: each called allele's copies in every run, joined by _, GT order">"#,
];

/// **A provenance value as it can sit on one header line**: each newline, carriage return and
/// tab written as the two characters `\n`, `\r` and `\t`.
///
/// The command line and the paths are the user's text, and a path may hold any of the three. A
/// newline left as it is would end the header line early, and the rest of the value would start
/// a line without `##`, which makes the file invalid VCF. Any other value comes back unchanged.
fn on_one_line(value: &str) -> Cow<'_, str> {
    if !value.contains(['\n', '\r', '\t']) {
        return Cow::Borrowed(value);
    }
    let mut escaped = String::with_capacity(value.len() + 8);
    for character in value.chars() {
        match character {
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            other => escaped.push(other),
        }
    }
    Cow::Owned(escaped)
}

/// **The whole header, as the file's text**, ending with a newline so the first record follows
/// directly.
///
/// The order is spec §4's: the format version, what wrote the file and how, what it was called
/// against, the contigs, then the declarations, then the column headings.
///
/// **Hand-written rather than assembled through noodles**, which the plan proposed. noodles
/// groups header records by kind in an order of its own, and §4 fixes a different one; since the
/// records are hand-written text already, one mechanism and one order is worth more here than
/// the library's validation, and `bcftools` is what judges the result.
///
/// **A provenance line whose value is empty is omitted rather than written empty**, which is
/// production's rule: `##reference=` states nothing and invites a reader to think the run had a
/// reference it could not name.
#[must_use]
pub fn header_text(metadata: &VcfHeaderMetadata, ploidy: Ploidy) -> String {
    // **Destructured exhaustively, so a field added to the metadata cannot be silently left out
    // of the header it exists to state.** That is not hypothetical: the filter's provenance field
    // was added one commit ago, and reading the metadata field by field is what would have let it
    // be added and never written. The bindings below are used through `metadata`'s accessors
    // where those do work (the contigs, the sample names); what matters is that the compiler
    // names every field here.
    let VcfHeaderMetadata {
        contigs: _,
        sample_names: _,
        command_line: _,
        reference_path: _,
        log_file_name: _,
        parameters_source: _,
        hidden_paralog,
        low_base_quality_test,
        neighbour_evidence,
    } = metadata;

    let mut lines: Vec<String> = vec![format!("##fileformat={FILE_FORMAT}")];

    for (key, value) in [
        ("source", metadata.source()),
        ("commandline", metadata.command_line().to_string()),
        ("reference", metadata.reference_path().to_string()),
        ("pvcLog", metadata.log_file_name().to_string()),
        ("pvcParameters", metadata.parameters_source().to_string()),
    ] {
        if !value.is_empty() {
            lines.push(format!("##{key}={}", on_one_line(&value)));
        }
    }

    for contig in metadata.contigs() {
        lines.push(contig_line(contig));
    }

    if let Some(paralog) = hidden_paralog {
        lines.push(format!("##paralogFilter={}", paralog.as_header_value()));
    }
    if let Some(decision) = neighbour_evidence {
        lines.push(format!(
            "##neighbourEvidence={}",
            decision.as_header_value()
        ));
    }
    // Stated whenever the run phases from reads alone, phased or not, so the header does not
    // depend on the data (read phase spec §3).
    let phased_from_reads_alone = writes_phase_from_reads_alone(metadata, ploidy);
    if phased_from_reads_alone {
        lines.push(format!(
            "##readBackedPhase={}",
            read_backed_phase_header_value()
        ));
    }

    lines.extend(INFO_DECLARATIONS.iter().map(ToString::to_string));
    if *low_base_quality_test {
        lines.push(LOW_BASE_QUALITY_DECLARATION.to_string());
    }
    lines.extend(FILTER_DECLARATIONS.iter().map(ToString::to_string));
    // Only where the filter ran — see `HIDDEN_PARALOG_DECLARATIONS`.
    if hidden_paralog.is_some() {
        lines.extend(HIDDEN_PARALOG_DECLARATIONS.iter().map(ToString::to_string));
    }
    // `GP` says whose posterior it is: the pass's, where it ran (§4.1).
    let refined = neighbour_evidence
        .as_ref()
        .is_some_and(|decision| decision.ran);
    for declaration in FORMAT_DECLARATIONS {
        if refined && *declaration == GENOTYPE_POSTERIOR_DECLARATION {
            lines.push(REFINED_GENOTYPE_POSTERIOR_DECLARATION.to_string());
        } else if (refined || phased_from_reads_alone)
            && *declaration == UNPHASED_GENOTYPE_DECLARATION
        {
            lines.extend(phased_genotype_declarations());
        } else {
            lines.push((*declaration).to_string());
        }
    }

    let mut headings = FIXED_COLUMN_HEADINGS.to_string();
    for name in metadata.sample_names() {
        headings.push('\t');
        headings.push_str(name);
    }
    lines.push(headings);

    let mut text = lines.join("\n");
    text.push('\n');
    text
}

/// **Whether a run writes phase from reads alone** (read phase spec §2.6): where the
/// neighbour-evidence pass does not run, at ploidy two. The writer runs the stage and the header
/// declares what it writes on this one condition, so the two cannot disagree.
#[must_use]
pub fn writes_phase_from_reads_alone(metadata: &VcfHeaderMetadata, ploidy: Ploidy) -> bool {
    ploidy.get() == 2
        && !metadata
            .neighbour_evidence()
            .is_some_and(|decision| decision.ran)
}

/// **`##readBackedPhase=`'s value**: the thresholds phase from reads alone was written with (read
/// phase spec §3).
#[must_use]
pub fn read_backed_phase_header_value() -> String {
    format!(
        "<link_min={:.2},break_min={:.2},error_floor={},gq_min={},reach={},read_cap={}>",
        crate::read_phase::link::LINK_MIN,
        crate::read_phase::link::BREAK_MIN,
        crate::read_phase::link::ERROR_FLOOR,
        crate::read_phase::link::GQ_MIN,
        crate::read_phase::fragments::READ_REACH,
        crate::read_phase::capture::READ_ALLELES_KEPT,
    )
}

/// One `##contig` line. The digest is written only where the run has one — see
/// [`HeaderContig::md5`].
fn contig_line(contig: &HeaderContig) -> String {
    let mut line = format!("##contig=<ID={},length={}", contig.name, contig.length);
    if let Some(digest) = contig.md5 {
        line.push_str(",md5=");
        line.push_str(&crate::reference_info::format_md5_hex(digest));
    }
    line.push('>');
    line
}

#[cfg(test)]
mod header_text_tests {
    use super::*;

    fn metadata_with(contigs: Vec<HeaderContig>, samples: &[&str]) -> VcfHeaderMetadata {
        VcfHeaderMetadata::try_new(
            contigs,
            samples.iter().map(|name| (*name).to_string()).collect(),
            "ng call --reference ref.fa cohort/*.cram".to_string(),
            "/genomes/ref.fa".to_string(),
            "pvc_calls.log".to_string(),
            "defaults".to_string(),
        )
        .expect("a well-formed header")
    }

    /// **The id a removed record carries is the id the header declares.**
    ///
    /// A `FILTER` value and the `##FILTER` line declaring it are one fact spelled twice, and a
    /// file whose records carry an id its header does not declare is invalid VCF. The two lived
    /// in different modules for one commit; this is what stops them drifting apart again.
    #[test]
    fn the_declared_filter_id_is_the_one_a_record_carries() {
        let declaration = HIDDEN_PARALOG_DECLARATIONS
            .iter()
            .find(|line| line.starts_with("##FILTER="))
            .expect("the filter declares itself");

        assert!(
            declaration.contains(&format!("<ID={HIDDEN_PARALOG_FILTER_ID},")),
            "the declaration must name the id records carry: {declaration}"
        );
    }

    /// **The header writes its two numbers to the precisions a record's own fields use.**
    ///
    /// An operator auditing why a record went compares its `PARALOG_LR` against the header's
    /// `lr_cut`; if the two were rounded differently, a difference between them would not say
    /// whether the record was above the cut or merely printed differently.
    #[test]
    fn the_provenance_writes_the_cut_and_the_rate_to_the_records_own_precisions() {
        let stated = HiddenParalogProvenance {
            target_fdr: 0.01,
            paralog_rate: 0.031_25,
            lr_cut: Some(4.211_712_3),
            rate_was_fitted: true,
            samples_with_a_coverage_model: 61,
            samples_in_the_run: 63,
            windowed: None,
        }
        .as_header_value();

        assert_eq!(
            stated,
            "target_fdr=0.0100;pi=0.031250;lr_cut=4.2117;em_converged=true;\
samples_with_coverage_model=61/63",
        );
        assert_eq!(PARALOG_RATIO_DECIMALS, 4);
        assert_eq!(PARALOG_POSTERIOR_DECIMALS, 6);
    }

    /// **A windowed run appends its window, its pull and the probability it cut at.**
    #[test]
    fn a_windowed_run_appends_its_knobs_to_the_calibration_line() {
        let stated = HiddenParalogProvenance {
            target_fdr: 0.01,
            paralog_rate: 0.031_25,
            lr_cut: Some(4.211_712_3),
            rate_was_fitted: true,
            samples_with_a_coverage_model: 1,
            samples_in_the_run: 1,
            windowed: Some(WindowedPriorProvenance {
                window_bases: 50_000,
                shrink_records: 10.0,
                pulled_towards: 0.018_439_2,
                posterior_cut: Some(0.987_654_321),
            }),
        }
        .as_header_value();

        assert_eq!(
            stated,
            "target_fdr=0.0100;pi=0.031250;lr_cut=4.2117;em_converged=true;\
samples_with_coverage_model=1/1;window=50000;shrink=10;pull_to=0.018439;post_cut=0.987654",
        );
    }

    /// **A run whose target the curve never reaches says so in words, not with a number.**
    #[test]
    fn the_provenance_says_none_where_no_ratio_reached_the_target() {
        let stated = HiddenParalogProvenance {
            target_fdr: 0.0,
            paralog_rate: 0.03,
            lr_cut: None,
            rate_was_fitted: false,
            samples_with_a_coverage_model: 0,
            samples_in_the_run: 2,
            windowed: None,
        }
        .as_header_value();

        assert!(
            stated.contains("lr_cut=none;"),
            "an unreachable target has no cut to state: {stated}"
        );
        assert!(stated.contains("em_converged=false"));
        assert!(stated.contains("samples_with_coverage_model=0/2"));
    }

    /// **The calibration line comes before the declarations, where the provenance lines are.**
    ///
    /// The header's order is spec §4's: what wrote the file and how, then what it was called
    /// against, then the contigs, then the declarations. `##paralogFilter=` is provenance — what
    /// the run was calibrated to — so it belongs with the first group and not among the `##INFO`
    /// lines. Moving it is a change a reader of the file would see and no other test would.
    #[test]
    fn the_calibration_line_comes_before_the_info_declarations() {
        let metadata = metadata_with(
            vec![HeaderContig {
                name: "chr1".to_string(),
                length: 1000,
                md5: None,
            }],
            &["one"],
        )
        .the_hidden_duplication_filter_ran(HiddenParalogProvenance {
            target_fdr: 0.01,
            paralog_rate: 0.03,
            lr_cut: Some(4.2),
            rate_was_fitted: true,
            samples_with_a_coverage_model: 1,
            samples_in_the_run: 1,
            windowed: None,
        });

        let text = header_text(&metadata, Ploidy::try_new(2).expect("diploid"));
        let lines: Vec<&str> = text.lines().collect();
        let calibration = lines
            .iter()
            .position(|line| line.starts_with("##paralogFilter="))
            .expect("the calibration line is written");
        let first_info = lines
            .iter()
            .position(|line| line.starts_with("##INFO="))
            .expect("the INFO declarations are written");
        let contigs = lines
            .iter()
            .position(|line| line.starts_with("##contig="))
            .expect("the contigs are written");

        assert!(
            contigs < calibration && calibration < first_info,
            "the calibration sits after the contigs and before the declarations; \
             contigs at {contigs}, calibration at {calibration}, first INFO at {first_info}"
        );
    }

    #[test]
    fn the_whole_header_of_a_two_sample_run() {
        let metadata = metadata_with(
            vec![HeaderContig {
                name: "chr1".to_string(),
                length: 248_956_422,
                md5: None,
            }],
            &["HG002", "HG003"],
        );

        let expected = |read_backed: &str, format: &str| {
            format!(
                "##fileformat=VCFv4.4\n\
                 ##source=pvc {version}\n\
                 ##commandline=ng call --reference ref.fa cohort/*.cram\n\
                 ##reference=/genomes/ref.fa\n\
                 ##pvcLog=pvc_calls.log\n\
                 ##pvcParameters=defaults\n\
                 ##contig=<ID=chr1,length=248956422>\n\
                 {read_backed}{info}\n{filter}\n{format}\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\tHG003\n",
                version = env!("CARGO_PKG_VERSION"),
                info = INFO_DECLARATIONS.join("\n"),
                filter = FILTER_DECLARATIONS.join("\n"),
            )
        };

        // **Diploid, refinement not run: phase from reads alone**, stated whether or not anything
        // is phased (read phase spec §3): its thresholds, and `GT` and `PS` as the pass declares
        // them.
        let phased_format: Vec<String> = FORMAT_DECLARATIONS
            .iter()
            .flat_map(|declaration| {
                if *declaration == UNPHASED_GENOTYPE_DECLARATION {
                    phased_genotype_declarations().to_vec()
                } else {
                    vec![(*declaration).to_string()]
                }
            })
            .collect();
        assert_eq!(
            header_text(&metadata, Ploidy::try_new(2).expect("diploid")),
            expected(
                "##readBackedPhase=<link_min=5.29,break_min=2.20,error_floor=0.01,gq_min=30,reach=1000,read_cap=32>\n",
                &phased_format.join("\n")
            )
        );
        // **Any other ploidy writes no phase**, and the header says nothing of it.
        assert_eq!(
            header_text(&metadata, Ploidy::try_new(4).expect("tetraploid")),
            expected("", &FORMAT_DECLARATIONS.join("\n"))
        );
    }

    #[test]
    fn a_contig_digest_is_written_as_hexadecimal_when_the_run_read_the_bases() {
        let metadata = metadata_with(
            vec![HeaderContig {
                name: "chr1".to_string(),
                length: 1_000,
                md5: Some([
                    0x6a, 0xef, 0x89, 0x7c, 0x3d, 0x6f, 0xf0, 0xc7, 0x8a, 0xff, 0x06, 0xac, 0x18,
                    0x91, 0x78, 0xdd,
                ]),
            }],
            &["one"],
        );

        assert!(
            header_text(&metadata, Ploidy::try_new(2).expect("diploid"))
                .contains("##contig=<ID=chr1,length=1000,md5=6aef897c3d6ff0c78aff06ac189178dd>"),
            "got {}",
            header_text(&metadata, Ploidy::try_new(2).expect("diploid"))
        );
    }

    #[test]
    fn a_run_without_the_reference_bases_writes_a_contig_line_with_no_digest() {
        let metadata = metadata_with(
            vec![HeaderContig {
                name: "chr1".to_string(),
                length: 1_000,
                md5: None,
            }],
            &["one"],
        );
        assert!(
            header_text(&metadata, Ploidy::try_new(2).expect("diploid"))
                .contains("##contig=<ID=chr1,length=1000>\n")
        );
        assert!(!header_text(&metadata, Ploidy::try_new(2).expect("diploid")).contains("md5="));
    }

    #[test]
    fn a_provenance_line_with_nothing_to_say_is_omitted_rather_than_written_empty() {
        // Production's rule: `##reference=` states nothing and invites a reader to think the
        // run had a reference it could not name.
        let metadata = VcfHeaderMetadata::try_new(
            Vec::new(),
            vec!["one".to_string()],
            String::new(),
            String::new(),
            "pvc_calls.log".to_string(),
            "defaults".to_string(),
        )
        .expect("a well-formed header");

        let text = header_text(&metadata, Ploidy::try_new(2).expect("diploid"));
        assert!(!text.contains("##commandline"), "got {text}");
        assert!(!text.contains("##reference"), "got {text}");
        // The one that is present still is.
        assert!(text.contains("##pvcLog=pvc_calls.log\n"));
        // And `##source` is derived, so it is always there.
        assert!(text.contains("##source=pvc "));
    }

    /// **A newline in the command line or a path cannot split a header line.** Every line of the
    /// header must start with `#`; an argument or a path holding `\n`, `\r` or `\t` is written
    /// with those as two-character escapes, and an ordinary value is written as it came.
    #[test]
    fn a_newline_in_a_provenance_value_stays_on_its_line() {
        let metadata = VcfHeaderMetadata::try_new(
            Vec::new(),
            vec!["one".to_string()],
            "pvc call --reference odd\nname.fa\r --out a\tb.vcf".to_string(),
            "/genomes/odd\nname.fa".to_string(),
            "pvc_calls.log".to_string(),
            "defaults".to_string(),
        )
        .expect("a well-formed header");

        let text = header_text(&metadata, Ploidy::try_new(2).expect("diploid"));
        for line in text.lines() {
            assert!(line.starts_with('#'), "a header line without '#': {line:?}");
        }
        assert!(
            text.contains("##commandline=pvc call --reference odd\\nname.fa\\r --out a\\tb.vcf\n"),
            "got {text}"
        );
        assert!(
            text.contains("##reference=/genomes/odd\\nname.fa\n"),
            "got {text}"
        );
        assert_eq!(on_one_line("/genomes/ref.fa"), "/genomes/ref.fa");
    }

    #[test]
    fn every_value_the_records_can_write_is_declared() {
        // The rule that keeps a file self-describing: nothing may appear in a record that the
        // header did not declare. These are the ids the encoder emits.
        let metadata = metadata_with(Vec::new(), &["one"]);
        let text = header_text(&metadata, Ploidy::try_new(2).expect("diploid"));

        for id in [
            "AF", "AC", "AN", "DP", "ABPEN", "SPPEN", "MQREF", "MQALT", "MQDIFF", "STR", "RU",
            "PERIOD",
        ] {
            assert!(text.contains(&format!("##INFO=<ID={id},")), "INFO {id}");
        }
        for id in ["GT", "GQ", "DP", "AD", "REPCN"] {
            assert!(text.contains(&format!("##FORMAT=<ID={id},")), "FORMAT {id}");
        }
        for id in ["PASS", "EMNoConv", "tooManyAlleles"] {
            assert!(text.contains(&format!("##FILTER=<ID={id},")), "FILTER {id}");
        }
        // **Only values this caller can write.** `lowDepth` was declared until 2026-11-28 and
        // never written: a header describes the file it heads.
        assert!(
            !text.contains("lowDepth"),
            "a FILTER no record can carry is declared"
        );
        assert_eq!(
            text.matches("##FILTER=").count(),
            3,
            "one line per FilterVerdict"
        );
    }

    #[test]
    fn every_filter_verdict_the_encoder_can_write_has_a_declaration() {
        // Stronger than the list above: it walks the enum, so a verdict added later without a
        // declaration fails here rather than in a consumer.
        use crate::vcf::FilterVerdict;

        let text = header_text(
            &metadata_with(Vec::new(), &["one"]),
            Ploidy::try_new(2).expect("diploid"),
        );
        for verdict in [
            FilterVerdict::Pass,
            FilterVerdict::EmDidNotConverge,
            FilterVerdict::TooManyAlleles,
        ] {
            assert!(
                text.contains(&format!("##FILTER=<ID={},", verdict.as_str())),
                "no declaration for {}",
                verdict.as_str()
            );
        }
    }

    #[test]
    fn the_header_ends_with_a_newline_so_the_first_record_follows_directly() {
        let text = header_text(
            &metadata_with(Vec::new(), &["one"]),
            Ploidy::try_new(2).expect("diploid"),
        );
        assert!(text.ends_with('\n'));
        assert!(!text.ends_with("\n\n"));
    }

    #[test]
    fn the_sample_names_close_the_column_headings_in_the_run_s_order() {
        let text = header_text(
            &metadata_with(Vec::new(), &["c", "a", "b"]),
            Ploidy::try_new(2).expect("diploid"),
        );
        let headings = text
            .lines()
            .next_back()
            .expect("the column headings are the last line");
        assert!(headings.ends_with("\tFORMAT\tc\ta\tb"), "got {headings}");
    }
}
