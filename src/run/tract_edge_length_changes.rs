//! **A repeat tract's length change that the mapper wrote a few bases outside the tract** —
//! who genotypes it, checked over both calling paths at once, end to end (GitHub issue 1).
//!
//! A read that differs from the reference a base or two from a tract's edge can be aligned in
//! two ways that score the same: the extra repeat units inside the tract with a mismatch in the
//! flank, or the units as an insertion in the flank with the mismatch moved. minimap2 takes the
//! left-most of the two, which puts the insertion in the flank, where the SNP/indel path owns
//! it. The tract then misses the units, or, where some reads of the haplotype were aligned the
//! other way, both records count them
//! (`doc/devel/reports/reviews/issue1_str_neighbour_split_2026-11-28.md`).
//!
//! Each test copies one of the reporter's three cases: the reference is the reporter's own
//! hundred bases around the tract, shifted so the tract starts at chr1:41, and the reads carry
//! the CIGAR and bases minimap2 gave the carrier reads there (§1 and §3 of the analysis). The
//! fixture is the one `tract_junction_ownership.rs` uses — a real reference on disk, a typed
//! ground with the tract declared, one sample's reads in an indexed BAM, and the whole calling
//! run — with the reference and the tract made parameters.

use std::io::Write as _;
use std::path::PathBuf;
use std::sync::Arc;

use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::cigar::Op;
use noodles_sam::alignment::record::cigar::op::Kind;
use noodles_sam::alignment::record_buf::{QualityScores, Sequence};
use tempfile::TempDir;

use crate::calling::LocusInference;
use crate::calling::allele_candidates::CandidateSelectionConfig;
use crate::calling::genotype_prior::dirichlet_multinomial::MarginalizedDirichletPrior;
use crate::calling::inference::CallingLoopConfig;
use crate::calling::inference::summarise_condition::SummariseConditionLoop;
use crate::calling::likelihood::ssr_emission::StutterSubstitutionEmission;
use crate::calling::parameters_file::DeclaredInbreeding;
use crate::calling::run_parameters::RunParameters;
use crate::locus_generation::LocusKind;
use crate::locus_generation::pileup::PileupGeneratorConfig;
use crate::read::filtering::ReadFilterConfig;
use crate::read::input::read_groups::build_read_groups;
use crate::read::input::reference::OpenReference;
use crate::read::input::test_fixtures::{
    header, indexed_named_bam, matching_contigs, read_named_with_length,
};
use crate::reference_info::{ReferenceSource, read_reference_info};
use crate::region_typing::segment_criteria::SsrSegment;
use crate::region_typing::{GenomeRegions, RegionKind, TypedRegion};
use crate::regions::ContigBounds;
use crate::repeat_catalog::{RepeatCatalogHeader, StrRepeatCriteria};
use crate::run::callers::{AlignedFilesVariantCaller, AlignmentInputs, MergeParameters};
use crate::run::segments::Segmentation;
use crate::tandem_repeat::ScanParams;
use crate::types::{AlleleId, ContigId, GenomeRegion, Motif, Ploidy, Position};

// ---------------------------------------------------------------------------
// The three references, and the fixture built over one of them.
// ---------------------------------------------------------------------------

/// Case 1: the reporter's chr1:868–967. `(AC)9` at 41–58 (their 908–925), the flank ending
/// `G A A G` at 37–40 (their 904–907).
const CASE1_CHR1: &[u8] = b"GATTACCCCTCTGGGAACTTACGATGCCCGATCACTGAAGACACACACACACACACACGCGTAGTTTTTATCTGTATCACTGGACCCTATCTTAAGAGTC";

/// Case 2: the reporter's chr1:60017–60116. `A14` at 41–54 (their 60057–60070), followed by
/// `T C A A C` at 55–59.
const CASE2_CHR1: &[u8] = b"GAGAAAAGGTACCTAAAGCAATAGGTATTGTAGCCTCGATAAAAAAAAAAAAAATCAACGTGGATGAAAGGACCGAACTTTTTGGTGTGGTTCATCTGCA";

/// Case 3: the reporter's chr1:35807–35906. `(AT)7` at 41–54 (their 35847–35860), the flank
/// ending `G G A G` at 37–40 (their 35843–35846).
const CASE3_CHR1: &[u8] = b"ACATCACCTTTTCCCCCTCTAGTAGTTCTGCCCCCAGGAGATATATATATATATTGGGGAATCACGCGTAGTAGTGTAGAAATTATGCATAAACCAAACA";

/// Every read here starts at chr1:20 and its alignment runs to chr1:80, so it crosses the tract
/// with the fifteen flank bases the tract path holds either side.
const READ_START: usize = 20;
const READ_END: usize = 80;

/// One case's chr1, and the tract on it.
struct Fixture {
    chr1: &'static [u8],
    /// The tract, 1-based inclusive.
    tract: (u64, u64),
    motif: &'static [u8],
    /// The ground the run is asked to call, 1-based inclusive on chr1; `None` is the whole
    /// contig.
    asked: Option<(u32, u32)>,
}

impl Fixture {
    /// Reference bases over 1-based inclusive positions `start..=end` of chr1.
    fn window(&self, start: usize, end: usize) -> Vec<u8> {
        self.chr1[start - 1..end].to_vec()
    }

    fn tract_len(&self) -> usize {
        (self.tract.1 - self.tract.0 + 1) as usize
    }

    /// The reference on disk, opened the way a real run holds it — the shape of
    /// `tract_junction_ownership.rs`'s, with this case's chr1. chr2 stays 200 `A`s so the FASTA
    /// agrees with the shared header fixture's contig list.
    fn reference(&self) -> (TempDir, OpenReference) {
        assert_eq!(
            self.chr1.len(),
            100,
            "chr1 is the fixture header's 100 bases"
        );
        let dir = tempfile::tempdir().expect("a tempdir for the reference");
        let fasta = dir.path().join("ref.fa");
        let fai = dir.path().join("ref.fa.fai");
        let contigs: [(&str, Vec<u8>); 2] =
            [("chr1", self.chr1.to_vec()), ("chr2", vec![b'A'; 200])];

        let mut fa = std::fs::File::create(&fasta).expect("the FASTA opens for writing");
        let mut index = std::fs::File::create(&fai).expect("the index opens for writing");
        let mut offset: u64 = 0;
        for (name, bases) in &contigs {
            let heading = format!(">{name}\n");
            fa.write_all(heading.as_bytes()).expect("heading written");
            offset += heading.len() as u64;
            fa.write_all(bases).expect("bases written");
            fa.write_all(b"\n").expect("newline written");
            let line_bases = bases.len() as u64;
            writeln!(
                index,
                "{name}\t{line_bases}\t{offset}\t{line_bases}\t{}",
                line_bases + 1
            )
            .expect("index row written");
            offset += line_bases + 1;
        }

        let from_the_index =
            read_reference_info(ReferenceSource::Fai(fai)).expect("the index reads back");
        (
            dir,
            OpenReference::new(Arc::new(crate::reference_info::ReferenceInfo {
                fasta_path: Some(fasta),
                md5: from_the_index.md5,
                contigs: from_the_index.contigs.clone(),
            })),
        )
    }

    /// The analysed ground: ordinary stretch, the tract, ordinary stretch.
    fn ground(&self) -> Segmentation {
        let chr1 = |start: u64, end: u64| GenomeRegion {
            contig: ContigId(0),
            start: Position(start),
            end: Position(end),
        };
        let bounds = [ContigBounds {
            name: "chr1",
            length: 100,
        }];
        let (tract_start, tract_end) = self.tract;
        // Typing hands the walk a tract that straddles a requested region's start whole, and
        // cuts the generic ground to the request: no generic region before such a tract.
        let mut segments = Vec::new();
        if self
            .asked
            .is_none_or(|(from, _)| u64::from(from) < tract_start)
        {
            segments.push(TypedRegion {
                region: chr1(
                    self.asked.map_or(1, |(from, _)| u64::from(from)),
                    tract_start - 1,
                ),
                kind: RegionKind::Generic,
            });
        }
        segments.extend([
            TypedRegion {
                region: chr1(tract_start, tract_end),
                kind: RegionKind::SsrSegment(
                    SsrSegment::new(
                        "chr1".into(),
                        tract_start,
                        tract_end,
                        Motif::new(self.motif).expect("a motif"),
                        1.0,
                    )
                    .expect("a tract inside the contig"),
                ),
            },
            TypedRegion {
                region: chr1(tract_end + 1, 100),
                kind: RegionKind::Generic,
            },
        ]);
        let analysed = match self.asked {
            None => GenomeRegions::whole_contigs(&bounds),
            Some((start, end)) => GenomeRegions::from_normalized_spans(
                vec![crate::regions::Region {
                    chrom_id: 0,
                    start,
                    end,
                }],
                &bounds,
            )
            .expect("one span inside chr1"),
        };
        Segmentation::build(
            segments.into_iter().map(Ok),
            analysed,
            RepeatCatalogHeader {
                contigs: Vec::new(),
                reference_md5: [7; 16],
                built_under: StrRepeatCriteria::default(),
                scan: ScanParams::default(),
                tool_version: "test".to_string(),
                longest_tract_bp: Vec::new(),
            },
            StrRepeatCriteria::default(),
            PathBuf::from("/genomes/test.catalog.parquet"),
        )
        .expect("a clean stream builds")
    }

    /// Every locus the run came back with, one sample of `reads`, the shipped settings.
    fn called(&self, reads: Vec<RecordBuf>, file_name: &str) -> Vec<LocusInference> {
        let (_reference_dir, reference) = self.reference();
        let (_bam_dir, bam) = indexed_named_bam(
            &header(
                Some("coordinate"),
                &matching_contigs(),
                &[("rg1", Some("edge"))],
            ),
            &reads,
            file_name,
        );
        let paths = std::slice::from_ref(&bam);
        let read_groups = build_read_groups(paths).expect("the fixture declares a read group");
        let parameters = RunParameters::of_defaults(
            &read_groups,
            Ploidy::try_new(2).expect("a diploid"),
            &DeclaredInbreeding::nothing_said(),
        );
        AlignedFilesVariantCaller::open(
            AlignmentInputs {
                read_groups: &read_groups,
                reference: &reference,
                read_filters: ReadFilterConfig::default(),
                build_index_if_missing: false,
                locus_generator_settings: PileupGeneratorConfig::default(),
                reference_with_checksums: reference.info(),
            },
            self.ground(),
            parameters,
            CallingLoopConfig::DEFAULT
                .validate()
                .expect("the shipped calling-loop settings are runnable"),
            CandidateSelectionConfig::DEFAULT,
            MergeParameters::DEFAULT,
        )
        .expect("one readable sample over a readable reference opens")
        .call_cohort(&SummariseConditionLoop::new(
            StutterSubstitutionEmission,
            MarginalizedDirichletPrior,
        ))
        .expect("the fixture cohort calls")
        .called_loci
    }
}

/// A read starting at chr1:20 with the CIGAR and bases a test states.
fn read(name: &str, cigar: &[(Kind, usize)], sequence: Vec<u8>) -> RecordBuf {
    let read_len: usize = cigar
        .iter()
        .filter(|(kind, _)| matches!(kind, Kind::Match | Kind::Insertion))
        .map(|(_, len)| len)
        .sum();
    assert_eq!(
        read_len,
        sequence.len(),
        "the CIGAR spells the read's bases"
    );
    let reference_len: usize = cigar
        .iter()
        .filter(|(kind, _)| matches!(kind, Kind::Match | Kind::Deletion))
        .map(|(_, len)| len)
        .sum();
    assert_eq!(
        READ_START + reference_len - 1,
        READ_END,
        "the alignment runs to chr1:80"
    );
    let mut record = read_named_with_length(name, 0, READ_START, sequence.len());
    *record.cigar_mut() = cigar
        .iter()
        .map(|(kind, len)| Op::new(*kind, *len))
        .collect();
    *record.quality_scores_mut() = QualityScores::from(vec![30u8; sequence.len()]);
    *record.sequence_mut() = Sequence::from(sequence);
    record
}

/// `copies` reads of one shape, named `<prefix>-r<n>`.
fn copies_of(prefix: &str, copies: usize, shape: impl Fn(&str) -> RecordBuf) -> Vec<RecordBuf> {
    (0..copies)
        .map(|n| shape(&format!("{prefix}-r{n}")))
        .collect()
}

/// The loci that carry any allele beyond the reference.
fn variant_loci(called: &[LocusInference]) -> Vec<&LocusInference> {
    let mut variants: Vec<&LocusInference> = called
        .iter()
        .filter(|locus| locus.alleles().len() > 1)
        .collect();
    variants.sort_by_key(|locus| locus.region.start.get());
    variants
}

fn regions_of(loci: &[&LocusInference]) -> Vec<(u64, u64)> {
    loci.iter()
        .map(|locus| (locus.region.start.get(), locus.region.end.get()))
        .collect()
}

/// The one sample's called genotype at `locus` is two copies of one non-reference allele.
fn assert_called_homozygous_alternative(locus: &LocusInference, what: &str) {
    let genotype = locus.per_sample[0]
        .genotype()
        .unwrap_or_else(|| panic!("{what}: the sample was called, not set aside"));
    let alleles = genotype.alleles();
    assert_eq!(
        alleles.len(),
        2,
        "{what}: a diploid call carries two copies"
    );
    assert_eq!(
        alleles[0], alleles[1],
        "{what}: every read carries the event, so both copies are the same allele",
    );
    assert_ne!(
        alleles[0],
        AlleleId::REFERENCE,
        "{what}: the called allele is the event, not the reference",
    );
}

/// The tract locus among `variants`: its own span, called through the tract path.
fn the_tract<'a>(variants: &[&'a LocusInference], fixture: &Fixture) -> &'a LocusInference {
    let tract = variants
        .iter()
        .find(|locus| (locus.region.start.get(), locus.region.end.get()) == fixture.tract)
        .unwrap_or_else(|| {
            panic!(
                "the tract is a variant locus; the run called variants at {:?}",
                regions_of(variants)
            )
        });
    assert!(
        matches!(tract.alleles().kind(), LocusKind::Ssr(_)),
        "the tract was called through the tract path, its candidates saying {:?}",
        tract.alleles().kind(),
    );
    tract
}

/// A generic locus whose alleles are the reference base at `position` and one other base: a
/// SNP and nothing else.
fn assert_snp_only(locus: &LocusInference, position: u64, reference_base: u8, read_base: u8) {
    assert!(
        matches!(locus.alleles().kind(), LocusKind::Generic),
        "the SNP is called through the SNP/indel path, its candidates saying {:?}",
        locus.alleles().kind(),
    );
    assert_eq!(
        (locus.region.start.get(), locus.region.end.get()),
        (position, position),
        "the SNP's locus is its one base",
    );
    assert_eq!(
        locus
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect::<Vec<_>>(),
        vec![vec![reference_base], vec![read_base]],
        "the SNP's alleles are one base each — no length change rides on it",
    );
    assert_called_homozygous_alternative(locus, "the SNP locus");
}

// ---------------------------------------------------------------------------
// The tests.
// ---------------------------------------------------------------------------

/// **Case 1: a SNP on the flank's last base and one extra `AC` unit, which minimap2 wrote as a
/// two-base insertion three bases before the tract.**
///
/// The haplotype is `…G A A C` then ten `AC` units, against the reference's `…G A A G` and nine.
/// Every carrier read comes as `AC` inserted after chr1:38 with a `C` read at 40, which scores the
/// same as the truth's own spelling — the `G>C` at 40 and the unit inserted on the 40/41 edge.
/// The length change is the tract's, so the run must call **two loci: the tract one unit
/// longer, and a SNP at chr1:40 with no length change on it**. Before the fix the insertion was
/// the SNP/indel path's (`AAG>AACAC` at 38) and the tract was called at the reference length.
#[test]
fn a_unit_inserted_three_bases_before_the_tract_with_a_flank_snp_is_the_tracts() {
    let fixture = Fixture {
        chr1: CASE1_CHR1,
        tract: (41, 58),
        motif: b"AC",
        asked: None,
    };
    let sequence = [
        fixture.window(READ_START, 38),
        b"AC".to_vec(),
        fixture.window(39, 39),
        b"C".to_vec(),
        fixture.window(41, READ_END),
    ]
    .concat();
    let reads = copies_of("case1", 4, |name| {
        read(
            name,
            &[(Kind::Match, 19), (Kind::Insertion, 2), (Kind::Match, 42)],
            sequence.clone(),
        )
    });

    let called = fixture.called(reads, "case1.bam");

    let variants = variant_loci(&called);
    assert_eq!(
        regions_of(&variants),
        vec![(40, 40), fixture.tract],
        "one SNP locus and the tract, and nothing else carrying a variant",
    );
    assert_snp_only(variants[0], 40, b'G', b'C');
    let tract = the_tract(&variants, &fixture);
    assert_eq!(
        tract
            .alleles()
            .iter()
            .skip(1)
            .map(<[u8]>::len)
            .collect::<Vec<_>>(),
        vec![fixture.tract_len() + 2],
        "the tract's alternative is one `AC` unit longer than its reference",
    );
    assert_called_homozygous_alternative(tract, "the tract locus");
}

/// **Case 2: one extra `A` in a homopolymer and a `CTC` insertion two bases after it, which
/// minimap2 wrote as one four-base insertion `ATCT` on the tract's last base and a mismatch.**
///
/// The haplotype is fifteen `A`s, `T`, `CTC`, `C A A C`. minimap2's scoring makes one gap of four
/// plus a mismatch cheaper than two gaps, so every carrier read has `ATCT` inserted after chr1:54
/// (the tract's last base) and a `C` read at 55. The insertion's leading `A` extends the repeat
/// and the rest, `TCT`, is the flank's, so the run must call **the tract one `A` longer, and a
/// flank locus whose allele spells `TCT` before its reference bases — `A`-free**. Before the fix
/// the rule judged the insertion whole, by its last base `T`, and gave all four bases to the
/// flank: the tract stayed at fourteen `A`s.
#[test]
fn an_edge_insertion_starting_with_a_repeat_unit_is_split_between_tract_and_flank() {
    let fixture = Fixture {
        chr1: CASE2_CHR1,
        tract: (41, 54),
        motif: b"A",
        asked: None,
    };
    let sequence = [
        fixture.window(READ_START, 54),
        b"ATCT".to_vec(),
        b"C".to_vec(),
        fixture.window(56, READ_END),
    ]
    .concat();
    let reads = copies_of("case2", 4, |name| {
        read(
            name,
            &[(Kind::Match, 35), (Kind::Insertion, 4), (Kind::Match, 26)],
            sequence.clone(),
        )
    });

    let called = fixture.called(reads, "case2.bam");

    let variants = variant_loci(&called);
    assert_eq!(
        variants.len(),
        2,
        "the tract and one flank locus, and the run called variants at {:?}",
        regions_of(&variants),
    );
    let tract = the_tract(&variants, &fixture);
    assert_eq!(
        tract
            .alleles()
            .iter()
            .skip(1)
            .map(<[u8]>::len)
            .collect::<Vec<_>>(),
        vec![fixture.tract_len() + 1],
        "the tract's alternative is one `A` longer than its reference",
    );
    assert_called_homozygous_alternative(tract, "the tract locus");

    let flank = variants[1];
    assert!(
        matches!(flank.alleles().kind(), LocusKind::Generic),
        "the flank's part is called through the SNP/indel path, its candidates saying {:?}",
        flank.alleles().kind(),
    );
    let (start, end) = (
        flank.region.start.get() as usize,
        flank.region.end.get() as usize,
    );
    assert_eq!(
        start, 55,
        "the flank locus starts on the flank's first base"
    );
    let mut read_bases = fixture.window(start, end);
    read_bases[0] = b'C';
    assert_eq!(
        flank
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect::<Vec<_>>(),
        vec![
            fixture.window(start, end),
            [b"TCT".to_vec(), read_bases].concat()
        ],
        "the flank's allele is `TCT` inserted before its first base, plus the `T>C` there",
    );
    assert_called_homozygous_alternative(flank, "the flank locus");
}

/// **Case 3: a SNP two bases before the tract and three extra `AT` units, in one sample whose
/// reads minimap2 aligned two ways.**
///
/// The haplotype is `G C G` then ten `AT` units, against the reference's `G A G` and seven.
/// Four reads come as `CGATAT` inserted after chr1:38 with a `T` read at 40; four more of the
/// same haplotype come as the truth spells it, the `A>C` at 39 and `ATATAT` inserted on the 40/41
/// edge. Both are one haplotype, so the run must call **the length change once — the tract six
/// bases longer — and a SNP at chr1:39 with no length change on it**. Before the fix the first
/// four reads gave the SNP/indel path a `GAG>GCGATATAT` record while the other four gave the
/// tract the same three units: two records carrying one event.
#[test]
fn a_length_change_aligned_two_ways_within_one_sample_is_counted_once() {
    let fixture = Fixture {
        chr1: CASE3_CHR1,
        tract: (41, 54),
        motif: b"AT",
        asked: None,
    };
    let in_the_flank = [
        fixture.window(READ_START, 38),
        b"CGATAT".to_vec(),
        fixture.window(39, 39),
        b"T".to_vec(),
        fixture.window(41, READ_END),
    ]
    .concat();
    let on_the_edge = [
        fixture.window(READ_START, 38),
        b"C".to_vec(),
        fixture.window(40, 40),
        b"ATATAT".to_vec(),
        fixture.window(41, READ_END),
    ]
    .concat();
    let mut reads = copies_of("case3-flank", 4, |name| {
        read(
            name,
            &[(Kind::Match, 19), (Kind::Insertion, 6), (Kind::Match, 42)],
            in_the_flank.clone(),
        )
    });
    reads.extend(copies_of("case3-edge", 4, |name| {
        read(
            name,
            &[(Kind::Match, 21), (Kind::Insertion, 6), (Kind::Match, 40)],
            on_the_edge.clone(),
        )
    }));

    let called = fixture.called(reads, "case3.bam");

    let variants = variant_loci(&called);
    assert_eq!(
        regions_of(&variants),
        vec![(39, 39), fixture.tract],
        "one SNP locus and the tract, and nothing else carrying a variant",
    );
    assert_snp_only(variants[0], 39, b'A', b'C');
    let tract = the_tract(&variants, &fixture);
    assert_eq!(
        tract
            .alleles()
            .iter()
            .skip(1)
            .map(<[u8]>::len)
            .collect::<Vec<_>>(),
        vec![fixture.tract_len() + 6],
        "the tract's alternative is three `AT` units longer than its reference",
    );
    assert_called_homozygous_alternative(tract, "the tract locus");
}

/// **Case 2's reads, with the run asked to call from chr1:43 — inside the tract.** A tract that
/// starts before the requested ground is walked whole but called by no part of the run, since a
/// locus belongs to the ground holding its first base. Splitting the `ATCT` insertion would hand
/// its leading `A` to a record nobody writes, as it did at HG002 chr13:36,219,100. So the flank
/// keeps the whole insertion — **one locus, starting on the flank's first base, its allele
/// `ATCT` before the reference bases with the `T>C`** — and the tract is not called.
#[test]
fn an_edge_insertion_beside_a_tract_this_run_does_not_call_is_left_whole() {
    let fixture = Fixture {
        chr1: CASE2_CHR1,
        tract: (41, 54),
        motif: b"A",
        asked: Some((43, 100)),
    };
    let sequence = [
        fixture.window(READ_START, 54),
        b"ATCT".to_vec(),
        b"C".to_vec(),
        fixture.window(56, READ_END),
    ]
    .concat();
    let reads = copies_of("case2-cut", 4, |name| {
        read(
            name,
            &[(Kind::Match, 35), (Kind::Insertion, 4), (Kind::Match, 26)],
            sequence.clone(),
        )
    });

    let called = fixture.called(reads, "case2_cut.bam");

    let variants = variant_loci(&called);
    assert_eq!(
        variants.len(),
        1,
        "the flank locus alone, and the run called variants at {:?}",
        regions_of(&variants),
    );
    let flank = variants[0];
    let (start, end) = (
        flank.region.start.get() as usize,
        flank.region.end.get() as usize,
    );
    assert_eq!(
        start, 55,
        "the flank locus starts on the flank's first base"
    );
    let mut read_bases = fixture.window(start, end);
    read_bases[0] = b'C';
    assert_eq!(
        flank
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect::<Vec<_>>(),
        vec![
            fixture.window(start, end),
            [b"ATCT".to_vec(), read_bases].concat()
        ],
        "the flank's allele keeps the whole insertion, its leading `A` included",
    );
}
