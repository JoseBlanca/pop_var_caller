//! What a record needs that the called locus does not carry — the padding base, the rule that
//! decides which loci reach the file, and the four numberings the per-allele counts cross.

use super::*;
use crate::calling::allele_candidates::generic::select_generic;
use crate::calling::allele_candidates::{CandidateSelectionConfig, SelectionScratch};
use crate::calling::quality::ArtifactTestCounts;
use crate::calling::{ExpectedAlleleCopies, RepeatTractProvenance};
use crate::cohort_observation::{
    AlleleSupport, PartialObservation, SampleSupport, SupportedAllele,
};
use crate::locus_generation::{LocusKind, WitnessedLocusPositions};
use crate::parameter_estimation::Provenance;
use crate::parameter_estimation::joint::stratum_fits::AlleleLengthVariationRung;
use crate::ref_seq::InMemoryRefSeq;
use crate::types::Position;
use crate::types::{AlleleId, ContigId, Genotype, Phred, ReadGroupId};
use crate::window_coverage::WindowCoverage;

/// A one-contig reference spelling `bases`, so a fetch's answer is legible from the fixture.
fn reference_of(bases: &[u8]) -> InMemoryRefSeq {
    InMemoryRefSeq::from_contigs(vec![bases.to_vec()])
}

/// A region on contig 0, 1-based and inclusive at both ends.
fn region(start: u64, end: u64) -> GenomeRegion {
    GenomeRegion {
        contig: ContigId(0),
        start: Position(start),
        end: Position(end),
    }
}

/// An allele table over `alleles`, the reference first.
fn table_of(alleles: &[&[u8]]) -> CandidateAlleles {
    let mut table = CandidateAlleles::new(Box::from(alleles[0]), LocusKind::Generic);
    for allele in &alleles[1..] {
        table.admit(Box::from(*allele));
    }
    table
}

// ---------------------------------------------------------------------
// The padding base
// ---------------------------------------------------------------------

/// **A record every allele of which spells bases needs no padding base**, and asking for one
/// would move its `POS` a base to the left of where the locus is.
#[test]
fn a_record_whose_alleles_all_spell_bases_takes_no_padding_base() {
    let reference = reference_of(b"ACGTACGT");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(3, 3),
        &table_of(&[b"G", b"T"]),
        &mut scratch,
    )
    .expect("a fetch that is never made cannot fail");

    assert_eq!(answer, None);
}

/// **An empty allele takes the reference base immediately to the left of the span.**
///
/// The reference is `ACGTACGT` and the span is bases 3 and 4 — `GT` — so the base to its left
/// is the `C` at position 2. A rule that read the span's own first base would answer `G`, and a
/// rule off by one the other way would answer `A`; both are legal bases, so the fixture spells
/// four different letters to tell them apart.
#[test]
fn an_empty_allele_takes_the_reference_base_to_the_left_of_the_span() {
    let reference = reference_of(b"ACGTACGT");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(3, 4),
        &table_of(&[b"GT", b""]),
        &mut scratch,
    )
    .expect("the reference holds a base at position 2");

    assert_eq!(answer, Some(PaddingBase::Left(b'C')));
}

/// **At a span starting at the contig's first base there is nothing to the left**, so the base
/// immediately to the right is appended instead and `POS` does not move (spec §5).
///
/// The span is bases 1 and 2 — `AC` — so the base to its right is the `G` at position 3.
#[test]
fn a_span_at_the_contigs_first_base_takes_the_base_to_its_right() {
    let reference = reference_of(b"ACGTACGT");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(1, 2),
        &table_of(&[b"AC", b""]),
        &mut scratch,
    )
    .expect("the reference holds a base at position 3");

    assert_eq!(answer, Some(PaddingBase::Right(b'G')));
}

/// **The shape the generic path actually produces needs no padding base**; only a
/// repeat-tract locus exercises the rule above.
///
/// The generic mint anchors its indels — a deletion's reference span is the anchor plus the
/// deleted run and an insertion's is the anchor plus its own inserted length
/// (`ReadEvent::record_span`, `locus_generation/pileup/decompose.rs`) — so a five-base deletion
/// is `REF ACGTTG` against `ALT A`, and the alternative spells a base rather than nothing. The
/// empty allele spec §5 was written for is the repeat-tract path's full-tract deletion.
#[test]
fn a_deletion_shaped_the_way_the_generic_mint_shapes_one_needs_no_padding_base() {
    let reference = reference_of(b"ACGTTGCA");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(1, 6),
        &table_of(&[b"ACGTTG", b"A"]),
        &mut scratch,
    )
    .expect("a fetch that is never made cannot fail");

    assert_eq!(
        answer, None,
        "the deletion's alternative is its anchor base, so no allele of the record is empty",
    );
}

/// **A span starting at the contig's *second* base still takes the base to its left.**
///
/// The contig-start branch is the one case with no base to the left, and it is exactly one
/// position wide. A rule relaxed by one — `<= 2` where it means `== 1` — appends the base to
/// the right instead and leaves `POS` where it was, which is a wrong `REF`, a wrong `ALT` and a
/// wrong position on every indel near a contig's start. Nothing but a fixture at position 2 can
/// tell the two apart.
#[test]
fn a_span_starting_at_the_second_base_of_a_contig_still_pads_from_the_left() {
    let reference = reference_of(b"ACGTACGT");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(2, 3),
        &table_of(&[b"CG", b""]),
        &mut scratch,
    )
    .expect("the reference holds a base at position 1");

    assert_eq!(
        answer,
        Some(PaddingBase::Left(b'A')),
        "the `A` at position 1, prefixed, with POS moving onto it — not the `T` at position 4",
    );
}

/// **A base the reference cannot serve is an error, never an invented `N`.**
///
/// The caller this one replaced put the letter `N` at a span it could not read beside; spec §5
/// declines to do that, because a base the reference does not contain, written at an unshifted
/// position, is a record that parses and lies. The state is unreachable from real reads — it
// needs a span covering a whole contig — and the refusal is what makes that a claim rather
/// than a hope.
#[test]
fn a_padding_base_the_reference_cannot_serve_is_refused_rather_than_invented() {
    let reference = reference_of(b"AC");
    let mut scratch = Vec::new();

    let answer = padding_base_beside(
        &reference,
        region(1, 2),
        &table_of(&[b"AC", b""]),
        &mut scratch,
    );

    assert!(
        matches!(answer, Err(RefSeqError::OutOfBounds { .. })),
        "a span covering the whole contig has no base on either side of it, and got {answer:?}",
    );
}

/// **The scratch buffer is the fetch's destination and not a place an answer can survive
/// from.** A run reuses one buffer over a genome, so a fetch that appended, or one whose answer
/// was read before the write, would hand the previous locus's base to this one.
#[test]
fn a_reused_scratch_buffer_carries_no_base_from_the_locus_before() {
    // `ACGTTGCA`: position 2 is `C` and position 6 is `G`, so the two answers differ and a
    // stale buffer would show.
    let reference = reference_of(b"ACGTTGCA");
    let mut scratch = Vec::new();

    let first = padding_base_beside(
        &reference,
        region(3, 4),
        &table_of(&[b"GT", b""]),
        &mut scratch,
    )
    .expect("a base at position 2");
    let second = padding_base_beside(
        &reference,
        region(7, 8),
        &table_of(&[b"CA", b""]),
        &mut scratch,
    )
    .expect("a base at position 6");

    assert_eq!(first, Some(PaddingBase::Left(b'C')));
    assert_eq!(
        second,
        Some(PaddingBase::Left(b'G')),
        "the base at position 6, not the one the first call left behind",
    );
}

// ---------------------------------------------------------------------
// Which loci reach the file
// ---------------------------------------------------------------------

/// A call of `genotype`, at a fixed quality, whose reads either said something or did not.
fn called(genotype: &[u16], reads_were_uninformative: bool) -> SampleGenotypeCall {
    SampleGenotypeCall::Called {
        genotype: Genotype::new(genotype.iter().map(|allele| AlleleId(*allele)).collect()),
        genotype_quality: Phred::try_new(30.0).expect("a quality"),
        reads_were_uninformative,
        genotype_rows: crate::calling::placeholder_genotype_rows(),
    }
}

/// A locus over one reference and one alternative, called `per_sample`.
fn locus_called(per_sample: Vec<SampleGenotypeCall>) -> LocusInference {
    locus_called_over(&[b"A", b"C"], per_sample, true, None)
}

/// A locus over `alleles`, called `per_sample`, with the loop's own verdict and its artifact
/// counts named.
fn locus_called_over(
    alleles: &[&[u8]],
    per_sample: Vec<SampleGenotypeCall>,
    converged: bool,
    artifact_test_counts: Option<ArtifactTestCounts>,
) -> LocusInference {
    let table = table_of(alleles);
    let per_sample = per_sample
        .into_iter()
        .map(|call| call.with_flat_rows(table.len()))
        .collect();
    let copies = ExpectedAlleleCopies::new(vec![1.0; table.len()], &table);
    LocusInference::new(
        region(100, 100),
        table,
        per_sample,
        copies,
        converged,
        1,
        Provenance::Defaulted,
        None,
        Phred::try_new(60.0).expect("a quality"),
        artifact_test_counts,
    )
}

/// **A covering sample's window lands on the run sample it names, not on its own position in the
/// merge's list.** The two are the same only when every sample of the run covered the locus.
///
/// The merge's windows are one per *covering* sample and the record's evidence is one per *run*
/// sample; this is the only place the two orders meet, and getting it backwards is a wrong number
/// rather than a failure — every sample would carry a neighbour's depth. The fixture has three
/// run samples with the merge covering the first and the **third**, so the two indices differ.
#[test]
fn a_covering_samples_window_lands_on_the_run_sample_it_names() {
    let first = WindowCoverage {
        gc_fraction: 0.25,
        mean_depth: 3.0,
    };
    let third = WindowCoverage {
        gc_fraction: 0.75,
        mean_depth: 9.0,
    };
    let mut observation = observed(
        &[b"A", b"C"],
        vec![
            covering(0, vec![row(1, 3, 180)]),
            covering(2, vec![row(1, 3, 180)]),
        ],
    );
    observation.window_coverage = vec![first, third];
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(
        &[b"A", b"C"],
        vec![
            called(&[0, 1], false),
            SampleGenotypeCall::Missing,
            called(&[0, 1], false),
        ],
        true,
        None,
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].window_coverage, first);
    assert_eq!(
        evidence.samples[1].window_coverage,
        WindowCoverage::absent(),
        "a run sample the merge did not cover keeps the absent pair it was built with",
    );
    assert_eq!(
        evidence.samples[2].window_coverage, third,
        "the merge's second covering sample names run sample 2, and its window belongs there",
    );
}

/// **A locus every sample was called homozygous-reference at establishes no variant**, so it is
/// left out of the file: its absence is what says *nothing here* (spec §9).
#[test]
fn a_locus_every_sample_is_reference_at_is_not_written() {
    let locus = locus_called(vec![called(&[0, 0], false), called(&[0, 0], false)]);

    assert!(!a_written_genotype_carries_an_alternative(&locus));
}

/// One sample carrying an alternative is what keeps the locus in the file.
#[test]
fn a_locus_one_sample_carries_an_alternative_at_is_written() {
    let locus = locus_called(vec![called(&[0, 0], false), called(&[0, 1], false)]);

    assert!(a_written_genotype_carries_an_alternative(&locus));
}

/// **The test is on the calls the file would write, not on the ones the loop made.**
///
/// A sample whose reads said nothing is written `./.` (spec §7.1), so its genotype — which the
/// prior alone produced — carries no allele into the file and cannot be what keeps a locus in
/// it. A rule reading `genotype` without asking `reads_were_uninformative` would write this
/// record with an `ALT` no written sample carries.
#[test]
fn a_heterozygote_no_sample_showed_reads_for_does_not_keep_a_locus_in_the_file() {
    let locus = locus_called(vec![called(&[0, 0], false), called(&[0, 1], true)]);

    assert!(!a_written_genotype_carries_an_alternative(&locus));
}

/// A locus where every sample was set aside by the candidate step has no genotype to write,
/// so nothing establishes a variant there either.
#[test]
fn a_locus_every_sample_was_set_aside_at_is_not_written() {
    let locus = locus_called(vec![
        SampleGenotypeCall::Missing,
        SampleGenotypeCall::Missing,
    ]);

    assert!(!a_written_genotype_carries_an_alternative(&locus));
}

// ---------------------------------------------------------------------
// What a record's per-sample and per-allele numbers are read off
// ---------------------------------------------------------------------

/// One allele's row from the sample's first read group — the shape of a sample carrying one
/// library, which is most samples of most runs.
fn row(allele: usize, num_reads: u32, mapq_sum: u32) -> SupportedAllele {
    row_from_group(allele, ReadGroupId(0), num_reads, mapq_sum)
}

/// One `(allele, read group)` row, naming the group — for the fixtures about a sample
/// sequenced from two libraries.
fn row_from_group(
    allele: usize,
    read_group: ReadGroupId,
    num_reads: u32,
    mapq_sum: u32,
) -> SupportedAllele {
    SupportedAllele {
        allele,
        read_group,
        support: AlleleSupport {
            num_reads,
            q_sum: -f64::from(num_reads),
            mapq_sum,
            ..AlleleSupport::default()
        },
        classes: crate::read::read_class::ReadClassSplit::none(),
    }
}

/// One covering sample, naming which sample of the run it is.
fn covering(sample: usize, rows: Vec<SupportedAllele>) -> SampleSupport {
    SampleSupport {
        shared_differences: Vec::new(),
        sample,
        supported: rows,
        partials: Vec::new(),
        reads_without_observation: 0,
        reads_removed_as_evidence: 0,
        reads_composed_across_records: 0,
    }
}

/// A cohort locus over `alleles`, covered by `per_sample`.
fn observed(alleles: &[&[u8]], per_sample: Vec<SampleSupport>) -> CohortObservation {
    CohortObservation {
        allele_flank_deletions: Vec::new(),
        region: region(100, 100),
        alleles: alleles.iter().map(|bases| Box::from(*bases)).collect(),
        window_coverage: vec![WindowCoverage::absent(); per_sample.len()],
        per_sample,
        kind: LocusKind::Generic,
    }
}

/// Narrow an observation the way a run does, and hand back what a record is built from.
fn selected(observation: &CohortObservation) -> (AlleleRemap, Vec<UnmatchedSupport>) {
    let selection = select_generic(
        observation,
        &CandidateSelectionConfig::DEFAULT,
        &mut SelectionScratch::new(),
    );
    let (_alleles, _verdict, unmatched, remap) = selection.into_parts();
    (remap, unmatched)
}

/// **A read on an allele candidate selection dropped belongs in `DP` and in no `AD` slot**, and
/// the surviving alleles' counts land on the *record's* dense ids rather than the merge's.
///
/// The merge's table here holds five sequences and the sample shows all five; the support rule
/// drops the one it showed a single read of, so the merge's indices 4, 1 and 3 (`AA`, `C`, `T`,
/// in the order of their bases) become the record's 1, 2 and 3, with a hole where index 2 was. **A table without a hole cannot tell a
/// correct remapping from one that merely counts up**, which is why this fixture has one: an
/// off-by-one would put one allele's reads under another's `ALT`, and the record would look
/// ordinary.
#[test]
fn ad_is_keyed_by_the_records_allele_table_and_not_the_merges() {
    let observation = observed(
        &[b"A", b"C", b"G", b"T", b"AA"],
        vec![covering(
            0,
            vec![
                row(0, 4, 240),
                row(1, 3, 180),
                row(2, 1, 60),
                row(3, 2, 120),
                row(4, 2, 120),
            ],
        )],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(
        &[b"A", b"AA", b"C", b"T"],
        vec![called(&[0, 1], false)],
        true,
        None,
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(
        evidence.samples[0].allele_reads,
        vec![4, 2, 3, 2],
        "the reference's four reads, then the three surviving alternatives in the record's own \
         order — the merge's allele 1 (C, three reads) is the record's allele 2",
    );
    assert_eq!(
        evidence.samples[0].reads_no_written_allele_explains, 1,
        "the one read on the sequence the support rule dropped",
    );
}

/// **The cohort's mapping qualities are pooled over the same reads `AD` counts**, which is the
/// invariant `VcfRecord::new` refuses a record for breaking: `MQREF` and `MQALT` are means over
/// the reads `AD` names, so two totals that differ are two different pools.
#[test]
fn the_pooled_mapping_qualities_count_the_same_reads_as_ad() {
    let observation = observed(
        &[b"A", b"C"],
        vec![
            covering(0, vec![row(0, 4, 240), row(1, 3, 150)]),
            covering(1, vec![row(0, 2, 100), row(1, 5, 200)]),
        ],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(
        &[b"A", b"C"],
        vec![called(&[0, 1], false), called(&[1, 1], false)],
        true,
        None,
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    for allele in 0..2 {
        let attributed: u64 = evidence
            .samples
            .iter()
            .map(|sample| u64::from(sample.allele_reads[allele]))
            .sum();
        assert_eq!(
            evidence.allele_mapq[allele].reads, attributed,
            "allele {allele}'s pool and the samples' AD count different reads",
        );
    }
    assert_eq!(evidence.allele_mapq[0].mapq_sum, 340);
    assert_eq!(evidence.allele_mapq[1].mapq_sum, 350);
}

/// **Each covering sample's evidence lands on the run sample it names, not on where it sits in
/// the merge's list.**
///
/// The merge holds only the samples that covered the locus, each naming its index in the run's
/// order; the record holds one entry per sample of the run. Here the run has three samples and
/// its sample 1 covered nothing, so the merge's two entries name the run's samples 0 and 2 —
/// and a record built positionally would write sample 2's seven alternative reads under sample
/// 1's name and leave sample 2 with none.
#[test]
fn a_covering_samples_reads_land_on_the_run_sample_it_names() {
    let observation = observed(
        &[b"A", b"C"],
        vec![
            covering(0, vec![row(0, 9, 540), row(1, 2, 120)]),
            covering(2, vec![row(0, 1, 60), row(1, 7, 420)]),
        ],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(
        &[b"A", b"C"],
        vec![
            called(&[0, 0], false),
            called(&[0, 0], true),
            called(&[1, 1], false),
        ],
        true,
        None,
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].allele_reads, vec![9, 2]);
    assert_eq!(
        evidence.samples[1].allele_reads,
        vec![0, 0],
        "the run's sample 1 covered nothing, and a record says so with zeros rather than with \
         somebody else's reads",
    );
    assert_eq!(evidence.samples[2].allele_reads, vec![1, 7]);
}

/// **A read that stopped inside the locus is in `DP` and in no `AD` slot.**
///
/// A partial observation says the sample carries *at least* this much and never reached the
/// allele table, so no written allele explains it — which is exactly what `DP − ΣAD` is for
/// (spec §7). It is a different fact from a dropped candidate's reads and the two are added.
#[test]
fn a_read_that_stopped_inside_the_locus_is_in_dp_and_in_no_ad_slot() {
    let mut sample = covering(0, vec![row(0, 4, 240), row(1, 3, 180)]);
    sample.partials = vec![PartialObservation {
        misplacement: crate::types::MisplacementSums::NONE,
        held_flank: None,
        witnessed_in_locus: WitnessedLocusPositions::one_run_from_offset_and_length(0, 1)
            .expect("a one-position witness"),
        read_group: ReadGroupId(0),
        bases: Box::from(b"A".as_slice()),
        num_reads: 5,
        q_sum: -5.0,
        sequence_may_run_on_past: None,
        classes: crate::read::read_class::ReadClassSplit::none(),
    }];
    let observation = observed(&[b"A", b"C"], vec![sample]);
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].allele_reads, vec![4, 3]);
    assert_eq!(
        evidence.samples[0].reads_no_written_allele_explains, 5,
        "the five reads that stopped inside the locus, which no allele of the record spells",
    );
}

/// **Pooled counts the two artifact tests both charge on**: 20 reads at the reference and 4 at
/// the alternative where a heterozygote expects 12, and every one of the alternative's reads on
/// one strand and one side of its record.
///
/// A fixture the tests charged nothing on could not tell the corrected quality from the
/// baseline, which is the whole of what the assertion above is for.
fn counts_the_tests_charge_on() -> ArtifactTestCounts {
    ArtifactTestCounts {
        primary_alternative: AlleleId(1),
        reference_reads: 20.0,
        reference_forward_reads: 10.0,
        reference_placed_left_reads: 10.0,
        alternative_reads: 4.0,
        alternative_forward_reads: 4.0,
        alternative_placed_left_reads: 4.0,
        reference_low_quality_reads: 0.0,
        alternative_low_quality_reads: 0.0,
        alternative_fragments: 4.0,
        homozygous_carriers: 0.0,
        total_reads: 24.0,
        genotype_expected_alternative_reads: 12.0,
    }
}

/// **The record carries the site quality after the artifact correction, and the two penalties
/// it charged** — never the loop's own field, which is the uncorrected baseline
/// (`doc/devel/ng/spec/calling_quality.md` §3.5).
#[test]
fn the_records_site_quality_is_the_corrected_one_and_the_penalties_are_beside_it() {
    let observation = observed(
        &[b"A", b"C"],
        vec![covering(0, vec![row(0, 4, 240), row(1, 3, 180)])],
    );
    let (remap, unmatched) = selected(&observation);
    let counts = counts_the_tests_charge_on();
    let locus = locus_called_over(
        &[b"A", b"C"],
        vec![called(&[0, 1], false)],
        true,
        Some(counts),
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    let (expected, penalties) =
        correct_site_quality(locus.uncorrected_site_quality(), &counts, 0.0);
    assert_eq!(evidence.corrected_site_quality, expected);
    assert_eq!(evidence.artifact_penalties, Some(penalties));
    assert!(
        evidence.corrected_site_quality < locus.uncorrected_site_quality(),
        "a fixture whose tests charge nothing could not tell the corrected number from the \
         baseline: {:?} against {:?}",
        evidence.corrected_site_quality,
        locus.uncorrected_site_quality(),
    );
}

/// **A locus that gave the two artifact tests nothing to weigh keeps its baseline**, and says
/// the tests did not run rather than writing two zeroed penalties — which a reader could not
/// tell from two tests that ran and charged nothing.
#[test]
fn a_locus_the_artifact_tests_did_not_run_on_carries_no_penalties() {
    let observation = observed(
        &[b"A", b"C"],
        vec![covering(0, vec![row(0, 4, 240), row(1, 3, 180)])],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.artifact_penalties, None);
    assert_eq!(
        evidence.corrected_site_quality,
        locus.uncorrected_site_quality()
    );
}

/// **A locus whose loop did not settle is written on the `EMNoConv` filter, not dropped** — one
/// hard locus must not cost a cohort its record, and a genotype from a loop that did not settle
/// is a weaker claim than one from a loop that did (spec §8).
#[test]
fn a_locus_whose_loop_did_not_settle_carries_the_filter_that_says_so() {
    let observation = observed(
        &[b"A", b"C"],
        vec![covering(0, vec![row(0, 4, 240), row(1, 3, 180)])],
    );
    let (remap, unmatched) = selected(&observation);

    let settled = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);
    let did_not = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], false, None);

    assert_eq!(
        evidence_for_output(
            &settled,
            &observation,
            &remap,
            &unmatched,
            SelectionVerdict::Selected,
            None,
            None,
            0.0,
        )
        .filter,
        FilterVerdict::Pass,
    );
    assert_eq!(
        evidence_for_output(
            &did_not,
            &observation,
            &remap,
            &unmatched,
            SelectionVerdict::Selected,
            None,
            None,
            0.0,
        )
        .filter,
        FilterVerdict::EmDidNotConverge,
    );
}

/// **One sample's reads for one allele are summed over its read groups.**
///
/// A sample sequenced from two libraries has two rows for one allele, and `AD` is a count of
/// reads however many lanes produced them — the merge keeps the rows apart because a read
/// likelihood may not pool two error rates, which is a rule about the model and not about the
/// file (`doc/devel/ng/spec/read_groups.md` §2.3). Assigning rather than summing keeps only the
/// last lane, and that does not read as a wrong number: it makes `AD` disagree with the pooled
/// mapping-quality count beside it, which `VcfRecord::new` refuses — **a run that panics at the
/// first two-library sample it meets**. Measured in a surveyed tomato archive, 157 samples in
/// 1,707 carry more than one read group, so that is about one sample in eleven.
#[test]
fn a_samples_reads_for_one_allele_are_summed_over_its_read_groups() {
    let observation = observed(
        &[b"A", b"C"],
        vec![covering(
            0,
            vec![
                row(0, 4, 240),
                row_from_group(1, ReadGroupId(0), 3, 180),
                row_from_group(1, ReadGroupId(1), 2, 100),
            ],
        )],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(
        evidence.samples[0].allele_reads,
        vec![4, 5],
        "three reads from one lane and two from the other are five reads on the alternative",
    );
    assert_eq!(evidence.allele_mapq[1].reads, 5);
    assert_eq!(evidence.allele_mapq[1].mapq_sum, 280);
}

/// **What candidate selection set aside for a sample is read off the merge's covering list, not
/// the run's sample order** — and the two differ whenever some sample of the run covered
/// nothing.
///
/// Here the run has three samples and its sample 1 covered nothing, so the merge's two entries
/// name the run's samples 0 and 2 while selection's leftover is parallel to the merge's list.
/// The covering sample that lost a sequence is the merge's entry 1, which is the run's sample 2
/// — so a leftover read by the run index would credit the reads to nobody and leave sample 2's
/// depth one short, which is a wrong number in the file and no crash anywhere.
#[test]
fn a_samples_leftover_is_read_off_the_merges_covering_list_and_not_the_runs_order() {
    let observation = observed(
        &[b"A", b"C", b"G"],
        vec![
            covering(0, vec![row(0, 5, 300), row(1, 4, 240)]),
            covering(2, vec![row(0, 5, 300), row(1, 4, 240), row(2, 1, 60)]),
        ],
    );
    let (remap, unmatched) = selected(&observation);
    assert_eq!(
        remap.candidate_for(2),
        None,
        "the fixture depends on the `G` being dropped: one read against a floor of two",
    );
    let locus = locus_called_over(
        &[b"A", b"C"],
        vec![
            called(&[0, 1], false),
            called(&[0, 0], true),
            called(&[0, 1], false),
        ],
        true,
        None,
    );

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(
        evidence.samples[2].reads_no_written_allele_explains, 1,
        "the run's sample 2 is the merge's entry 1, and it is the one that lost a sequence",
    );
    assert_eq!(evidence.samples[0].reads_no_written_allele_explains, 0);
    assert_eq!(
        evidence.samples[1].reads_no_written_allele_explains, 0,
        "the run's sample 1 covered nothing and lost nothing",
    );
}

/// **A read removed as evidence is in `DP` and in no `AD` slot** — spec §7's `DP` is every read
/// observation the sample had at the locus, and a read named at some of that sample's records
/// inside the locus and not at all of them was observed there. The merge calls it lost depth and
/// counts it for exactly this reason; leaving it out makes `DP` understate the depth at the loci
/// that span several of a sample's records.
#[test]
fn a_read_removed_as_evidence_is_in_dp_and_in_no_ad_slot() {
    let mut sample = covering(0, vec![row(0, 4, 240), row(1, 3, 180)]);
    sample.reads_removed_as_evidence = 2;
    let observation = observed(&[b"A", b"C"], vec![sample]);
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].allele_reads, vec![4, 3]);
    assert_eq!(
        evidence.samples[0].reads_no_written_allele_explains, 2,
        "the two reads the merge could not attribute to any of this sample's alleles",
    );
}

/// **The three kinds of unexplained read are added, not chosen between.**
///
/// A dropped candidate's reads, a read that stopped inside the locus, and a read removed as
/// evidence are three different facts about one sample, and `DP − ΣAD` is all of them. A
/// version that kept any one would understate the depth on a sample carrying the other two.
#[test]
fn the_three_kinds_of_unexplained_read_are_added_together() {
    let mut sample = covering(0, vec![row(0, 4, 240), row(1, 3, 180), row(2, 1, 60)]);
    sample.reads_removed_as_evidence = 2;
    sample.partials = vec![PartialObservation {
        misplacement: crate::types::MisplacementSums::NONE,
        held_flank: None,
        witnessed_in_locus: WitnessedLocusPositions::one_run_from_offset_and_length(0, 1)
            .expect("a one-position witness"),
        read_group: ReadGroupId(0),
        bases: Box::from(b"A".as_slice()),
        num_reads: 5,
        q_sum: -5.0,
        sequence_may_run_on_past: None,
        classes: crate::read::read_class::ReadClassSplit::none(),
    }];
    let observation = observed(&[b"A", b"C", b"G"], vec![sample]);
    let (remap, unmatched) = selected(&observation);
    assert_eq!(
        remap.candidate_for(2),
        None,
        "the `G` is dropped at one read"
    );
    let locus = locus_called_over(&[b"A", b"C"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].allele_reads, vec![4, 3]);
    assert_eq!(
        evidence.samples[0].reads_no_written_allele_explains,
        1 + 5 + 2,
        "one read on the dropped sequence, five that stopped inside the locus, two removed as \
         evidence — three counts, and the file states their sum",
    );
}

// ---------------------------------------------------------------------
// The repeat tract's two inputs
// ---------------------------------------------------------------------

/// A tract's motif — a dinucleotide, so a wrong period is visible in `PERIOD` and in `REPCN`.
fn tract_detail() -> crate::locus_generation::SsrDetail {
    crate::locus_generation::SsrDetail {
        motif: crate::types::Motif::new(b"AT").expect("a dinucleotide"),
        left_flank: Box::from(&b"CCCC"[..]),
        right_flank: Box::from(&b"GGGG"[..]),
    }
}

/// A locus over `alleles` **called as a repeat tract**: the kind selection stamps on the
/// candidate table is what the record reads the motif off.
fn tract_called_over(
    alleles: &[&[u8]],
    per_sample: Vec<SampleGenotypeCall>,
    converged: bool,
) -> LocusInference {
    let mut table = CandidateAlleles::new(Box::from(alleles[0]), LocusKind::Ssr(tract_detail()));
    for allele in &alleles[1..] {
        table.admit(Box::from(*allele));
    }
    let copies = ExpectedAlleleCopies::new(vec![1.0; table.len()], &table);
    LocusInference::new(
        region(100, 100),
        table,
        per_sample,
        copies,
        converged,
        1,
        Provenance::Defaulted,
        // **A stand-in for what this tract's parameters rested on**, which the inference asserts
        // a tract carries and no test here reads: the record's own tract fields come from the
        // candidate table's kind, not from this.
        Some(RepeatTractProvenance::new(
            AlleleLengthVariationRung::StatedFlat,
            0,
            0,
            0,
            0,
            false,
        )),
        Phred::try_new(60.0).expect("a quality"),
        None,
    )
}

/// **A tract record carries its motif, and a SNP/indel record carries none** — the input that
/// was `None` at every locus until the driver learned to dispatch on the observation's kind.
///
/// Everything the file says about the repeat is written from this one value: the `STR` flag,
/// `RU`, `PERIOD`, and each called allele's `REPCN`. A record left with `None` here would be a
/// well-formed SNP/indel record over a repeat tract's ground.
#[test]
fn a_tract_record_carries_its_motif_and_an_ordinary_one_carries_none() {
    let observation = observed(
        &[b"ATAT", b"ATATAT"],
        vec![covering(0, vec![row(0, 4, 240), row(1, 3, 180)])],
    );
    let (remap, unmatched) = selected(&observation);
    let per_sample = vec![called(&[0, 1], false)];

    let tract = tract_called_over(&[b"ATAT", b"ATATAT"], per_sample.clone(), true);
    let annotation = evidence_for_output(
        &tract,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    )
    .repeat_tract
    .expect("a tract record carries its motif");
    assert_eq!(annotation.motif(), b"AT");
    assert_eq!(annotation.period(), 2);
    assert_eq!(annotation.repeat_copies_of(b"ATATAT"), 3);

    let ordinary = locus_called_over(&[b"ATAT", b"ATATAT"], per_sample, true, None);
    assert_eq!(
        evidence_for_output(
            &ordinary,
            &observation,
            &remap,
            &unmatched,
            SelectionVerdict::Selected,
            None,
            None,
            0.0,
        )
        .repeat_tract,
        None,
        "an ordinary locus over repeat-looking bases is not a tract record",
    );
}

/// **Selection's tract verdicts reach the `FILTER` column, and a loop that did not settle
/// outranks them.**
///
/// The precedence is not a preference: `assemble_record` asserts that the filter is `EMNoConv`
/// exactly when the loop failed to converge, so the two cannot be carried together.
#[test]
fn a_tracts_filter_comes_from_selection_unless_the_loop_did_not_settle() {
    let observation = observed(
        &[b"ATAT", b"ATATAT"],
        vec![covering(0, vec![row(0, 4, 240), row(1, 3, 180)])],
    );
    let (remap, unmatched) = selected(&observation);
    let per_sample = vec![called(&[0, 1], false)];
    let filter_of = |locus: &LocusInference, verdict| {
        evidence_for_output(
            locus,
            &observation,
            &remap,
            &unmatched,
            verdict,
            None,
            None,
            0.0,
        )
        .filter
    };

    let settled = tract_called_over(&[b"ATAT", b"ATATAT"], per_sample.clone(), true);
    assert_eq!(
        filter_of(&settled, SelectionVerdict::Selected),
        FilterVerdict::Pass,
    );
    assert_eq!(
        filter_of(&settled, SelectionVerdict::Truncated { dropped: 3 }),
        FilterVerdict::TooManyAlleles,
    );

    let did_not = tract_called_over(&[b"ATAT", b"ATATAT"], per_sample.clone(), false);
    assert_eq!(
        filter_of(&did_not, SelectionVerdict::Truncated { dropped: 3 }),
        FilterVerdict::EmDidNotConverge,
        "the loop's own answer is the one the file has to carry",
    );

    // And the ordinary path is unchanged: its cap cuts and calls, and does not filter.
    let ordinary = locus_called_over(&[b"ATAT", b"ATATAT"], per_sample, true, None);
    assert_eq!(
        filter_of(&ordinary, SelectionVerdict::Truncated { dropped: 3 }),
        FilterVerdict::Pass,
        "`tooManyAlleles` is a tract filter, and a truncated SNP/indel locus is still a PASS",
    );
}

// ---------------------------------------------------------------------
// Spellings cut short: reads the mapper laid straight across a longer allele.
// ---------------------------------------------------------------------

/// `TTTTT`, then the locus `ACG` at 6..=8, then `TTTTT`.
const CUT_SHORT_CONTIG: &[u8] = b"TTTTTACGTTTTT";

/// One sample over the locus at 6..=8, its complete reads `(allele, reads)`.
fn cut_short_locus(alleles: &[&[u8]], rows: &[(usize, u32)]) -> CohortObservation {
    let mut observation = observed(
        alleles,
        vec![covering(
            0,
            rows.iter()
                .map(|&(allele, reads)| row(allele, reads, 60 * reads))
                .collect(),
        )],
    );
    observation.region = region(6, 8);
    observation
}

/// The re-read **as it is without the read-level rule** (`PVC_INDEL_READ_END=one-base`): these
/// fixtures give the cohort's counts only, and the rule's default since 2026-12-22 also asks
/// where each sample's reads lie, which the tests from
/// `the_longer_reread_is_judged_by_side_only_with_the_read_level_rule` on cover.
fn reread(observation: &mut CohortObservation) {
    reread_spellings_cut_short_under(
        &reference_of(CUT_SHORT_CONTIG),
        observation,
        &mut ReferenceBesideScratch::default(),
        OneBaseReread::WhereTheReadsLieOnTheCutSide,
        LongerReread::EverySample,
    )
    .expect("the fixture reference serves every flank");
}

/// **Reads showing exactly the start of a longer allele are re-read as partial**, marked to run on
/// past the right border, and then fit that allele and not the reference. `AGG` is the first three
/// bases of the insertion allele `AGGCG`: what a carrier's read laid straight across the locus
/// shows, as two substitutions.
#[test]
fn a_spelling_that_is_the_start_of_a_longer_allele_is_reread_as_partial() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGGCG", b"AGG"], &[(0, 6), (1, 10), (2, 4)]);
    reread(&mut observation);

    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![0, 1],
        "the cut-short spelling no longer has complete reads",
    );
    let [partial] = sample.partials.as_slice() else {
        panic!("one re-read row: {:?}", sample.partials);
    };
    assert_eq!(partial.sequence_may_run_on_past, Some(LocusBorder::Right));
    assert_eq!((&*partial.bases, partial.num_reads), (&b"AGG"[..], 4));

    let mut scratch = ReferenceBesideScratch::default();
    let beside =
        reference_beside_locus(&reference_of(CUT_SHORT_CONTIG), &observation, &mut scratch)
            .expect("the fixture reference serves every flank");
    let fits = |allele: &[u8]| {
        crate::calling::partial_row_fits_allele(
            partial,
            allele,
            beside,
            crate::locus_generation::LocusLen::from_positions(3),
        )
    };
    assert!(
        fits(b"AGGCG"),
        "a carrier of the insertion shows AGG over the locus"
    );
    assert!(!fits(b"ACG"), "the reference shows ACG there");
}

/// **The mirror image, at the left border**: `TCG` is the last three bases of `ATTCG`, what a
/// carrier's read that began inside the insertion shows.
#[test]
fn a_spelling_that_is_the_end_of_a_longer_allele_is_reread_at_the_left_border() {
    let mut observation = cut_short_locus(&[b"ACG", b"ATTCG", b"TCG"], &[(0, 6), (1, 10), (2, 4)]);
    reread(&mut observation);
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Left)
    );
}

/// **A spelling two longer alleles could have been cut from is re-read against the better-supported
/// one, whatever order the merge's table lists them in.** `TTG` is the start of `TTGCG` (cut on
/// the right) and the end of `ACTTG` (cut on the left), and `ACTTG` has more reads. The table's
/// order is the order the samples were given, and trying its alleles in that order once made the
/// border follow the cohort's order (SL4.0ch10:57543357, 63 tomato accessions).
#[test]
fn a_spelling_two_longer_alleles_explain_takes_the_better_supported_ones_border() {
    for (alleles, rows) in [
        (
            [&b"ACG"[..], b"TTGCG", b"ACTTG", b"TTG"],
            [(0, 6), (1, 10), (2, 12), (3, 2)],
        ),
        (
            [&b"ACG"[..], b"ACTTG", b"TTGCG", b"TTG"],
            [(0, 6), (1, 12), (2, 10), (3, 2)],
        ),
    ] {
        let mut observation = cut_short_locus(&alleles, &rows);
        reread(&mut observation);
        let partials = &observation.per_sample[0].partials;
        assert_eq!(partials.len(), 1, "{alleles:?}: {partials:?}");
        assert_eq!(
            partials[0].sequence_may_run_on_past,
            Some(LocusBorder::Left),
            "{alleles:?}: ACTTG has the more reads, and TTG is its end",
        );
    }
}

/// **A substitution haplotype is not re-read as the longer allele cut short when that allele is
/// the same haplotype with an insertion.** `ACA` carries `G>A` on the locus's last base; `ACACA`
/// carries the same substitution after an inserted `CA`. `ACA` is the start of `ACACA`, but its
/// departure from the reference, the final `A`, is how `ACACA` ends too, so its reads crossed
/// the locus showing a haplotype of their own. GIAB HG002 chr22:37788634 in miniature: a
/// heterozygous insertion beside a homozygous SNP, called `1/1` when the SNP's reads were
/// re-read.
#[test]
fn a_substitution_haplotype_the_longer_allele_carries_too_is_left_alone() {
    let mut observation = cut_short_locus(&[b"ACG", b"ACACA", b"ACA"], &[(1, 10), (2, 8)]);
    reread(&mut observation);
    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![1, 2],
        "the substitution's reads stay complete",
    );
    assert!(sample.partials.is_empty(), "{:?}", sample.partials);
}

/// **…and at a homozygote it is re-read after all.** The same two spellings, but `ACA` has 3 reads
/// against `ACACA`'s 20: what a homozygous carrier of both changes leaves when a few of its reads
/// stop inside the insertion's reach, which spell exactly the substitution alone. Kept complete
/// they would be an allele no haplotype carries, and the homozygote a `1/2`.
#[test]
fn a_substitution_spelling_far_outnumbered_by_the_longer_allele_is_reread() {
    let mut observation = cut_short_locus(&[b"ACG", b"ACACA", b"ACA"], &[(1, 20), (2, 3)]);
    reread(&mut observation);
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Right)
    );
}

/// **The mirror image at the left border.** `TCG` carries `A>T` on the locus's first base and is
/// the end of `TTTCG`, which carries the same substitution before an inserted `TT`: `TTTCG` starts
/// with `TCG`'s departure, so `TCG`'s reads are a haplotype of their own, not reads of `TTTCG`
/// that began inside its insertion.
#[test]
fn a_substitution_haplotype_is_left_alone_at_the_left_border() {
    let mut observation = cut_short_locus(&[b"ACG", b"TTTCG", b"TCG"], &[(1, 10), (2, 8)]);
    reread(&mut observation);
    assert!(
        observation.per_sample[0].partials.is_empty(),
        "{:?}",
        observation.per_sample[0].partials
    );
}

/// **A spelling better supported than the allele it would be cut from is left alone**: a few odd
/// reads must not re-read an allele most of the cohort's reads show whole.
#[test]
fn a_spelling_with_more_reads_than_the_longer_allele_is_left_alone() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGGCG", b"AGG"], &[(0, 6), (1, 3), (2, 9)]);
    reread(&mut observation);
    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![0, 1, 2],
        "every complete row stays where it was",
    );
    assert!(sample.partials.is_empty(), "{:?}", sample.partials);
}

/// **A deletion is never re-read, though its allele is a prefix of the reference's.** `A` is the
/// anchor alone, what every read carrying the two-base deletion shows over the locus, and it is
/// the start of `ACG`. A read that carried the deletion crossed the locus with it; only a spelling
/// as long as the reference is a read laid straight across.
#[test]
fn a_deletion_allele_is_not_reread_as_a_cut_short_reference() {
    let mut observation = cut_short_locus(&[b"ACG", b"A", b"AGG"], &[(0, 20), (1, 10), (2, 1)]);
    reread(&mut observation);
    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![0, 1, 2],
        "every complete row stays where it was",
    );
    assert!(sample.partials.is_empty(), "{:?}", sample.partials);
}

/// **A spelling one base shorter than the longer allele is left alone where the one-base re-read
/// is off.** `AGT` is the start of the one-base insertion `AGTG`, but a one-base shift is
/// invisible inside a homopolymer, so a real SNP just before one spells exactly this
/// (SL4.0ch12:18047655 on the tomato panel).
///
/// The four reads lie left of the locus, where reads cut at the right border lie, so with the
/// one-base re-read on they are re-read
/// (`a_one_base_spelling_whose_reads_end_just_past_the_locus_is_reread`): it is the switch that
/// leaves them alone here. Until the review of 2026-12-25 this test ran with the switch on and
/// no read placed on either side, and passed because of where the reads lay.
#[test]
fn a_spelling_one_base_shorter_than_the_longer_allele_is_left_alone() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGTG", b"AGT"], &[(0, 6), (1, 10), (2, 4)]);
    observation.per_sample[0].supported[2].support.placed_left = 4.0;
    reread_spellings_cut_short_under(
        &reference_of(CUT_SHORT_CONTIG),
        &mut observation,
        &mut ReferenceBesideScratch::default(),
        OneBaseReread::Never,
        LongerReread::EverySample,
    )
    .expect("the fixture reference serves every flank");
    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![0, 1, 2],
    );
    assert!(sample.partials.is_empty(), "{:?}", sample.partials);
}

/// **A spelling carrying a shorter insertion than the allele it was cut from is re-read.** `TCTCG`
/// is the last five bases of `AGTCTCG`: a read that began inside the inserted bases, which the
/// mapper fitted with two inserted bases where its carrier has four (GIAB HG002
/// chr1:243535155, a 19-base insertion spelled as 7 by 37 reads).
#[test]
fn a_spelling_with_a_shorter_insertion_is_reread_at_the_left_border() {
    let mut observation =
        cut_short_locus(&[b"ACG", b"AGTCTCG", b"TCTCG"], &[(0, 2), (1, 10), (2, 4)]);
    reread(&mut observation);
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Left)
    );
}

/// **…and one carrying a longer insertion than the other allele is not.** `AGTCGTT` is the shorter
/// insertion `AGTCG` followed by the reference after the locus, but a read cut short spells fewer
/// inserted bases than its carrier, never more.
#[test]
fn a_spelling_with_a_longer_insertion_is_left_alone() {
    let mut observation =
        cut_short_locus(&[b"ACG", b"AGTCG", b"AGTCGTT"], &[(0, 2), (1, 10), (2, 4)]);
    reread(&mut observation);
    assert!(observation.per_sample[0].partials.is_empty());
}

/// **Two spellings with as many reads as each other: the longer allele is re-read from.** The
/// guard asks the longer allele for *at least* the spelling's reads, so a tie passes it — a
/// guard that asked for more would leave a homozygous insertion whose reads stop half inside it
/// and half beyond as `1/2`.
#[test]
fn a_spelling_with_as_many_reads_as_the_longer_allele_is_reread() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGGCG", b"AGG"], &[(0, 6), (1, 4), (2, 4)]);
    reread(&mut observation);
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Right)
    );
}

/// **Many reads alone do not make a spelling a haplotype of its own.** `AGG` has 6 reads against
/// `AGGCG`'s 10, enough for the reads guard, but it departs from the reference at its `G` and
/// `AGGCG` does not end with `GG`: it is no substitution `AGGCG` carries after its insertion, so
/// the reads are `AGGCG`'s cut short whatever their number.
#[test]
fn a_well_supported_spelling_that_is_no_haplotype_of_the_longer_allele_is_reread() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGGCG", b"AGG"], &[(0, 6), (1, 10), (2, 6)]);
    reread(&mut observation);
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Right)
    );
}

/// **The reads of a deletion that stop just past it are re-read as the deletion.** At `ACGCAT`,
/// the deletion `AT` followed by the reference after the locus spells `ATCCCC`, as long as the
/// reference: a read the mapper laid straight across rather than open a gap so near its end. The
/// flank this needs is the whole length difference, four bases, so a flank cut short of it
/// misses the match.
#[test]
fn a_spelling_that_is_a_deletion_followed_by_the_reference_is_reread() {
    const CONTIG: &[u8] = b"TTTTTACGCATCCCCC";
    let mut observation = observed(
        &[b"ACGCAT", b"AT", b"ATCCCC"],
        vec![covering(
            0,
            vec![row(0, 6, 360), row(1, 10, 600), row(2, 3, 180)],
        )],
    );
    observation.region = region(6, 11);
    reread_spellings_cut_short_under(
        &reference_of(CONTIG),
        &mut observation,
        &mut ReferenceBesideScratch::default(),
        // Without the read-level rule, as in `reread` above.
        OneBaseReread::WhereTheReadsLieOnTheCutSide,
        LongerReread::EverySample,
    )
    .expect("the fixture reference serves every flank");
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(&*partials[0].bases, b"ATCCCC");
    assert_eq!(
        partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Right)
    );
}

/// **A substitution that spells a deletion cut short is re-read however many reads it has.**
/// `TAAAAAG` sits before an `A` run: the deletion `T` followed by the run spells `TAAAAAA`, and so
/// does a `G>A` joining the flank to the run. At GIAB HG002 chr10:28,797,709 that `G>A` is real,
/// and an exception kept it as a haplotype when it had enough reads (fix 2). That site now lies in
/// the `A15` run's STR flank window, where each read's bases are one sequence whatever its
/// alignment (two-alignments fix A), so the generic path no longer needs the exception, and 7
/// reads against the deletion's 9 are re-read as the deletion here.
#[test]
fn a_substitution_spelling_a_deletion_cut_short_is_reread_however_many_reads_it_has() {
    const CONTIG: &[u8] = b"CCCCCTAAAAAGAAAAAAAAAAAAAAACCCC";
    let mut observation = observed(
        &[b"TAAAAAG", b"T", b"TAAAAAA"],
        vec![covering(0, vec![row(1, 9, 540), row(2, 7, 420)])],
    );
    observation.region = region(6, 12);
    reread_spellings_cut_short_under(
        &reference_of(CONTIG),
        &mut observation,
        &mut ReferenceBesideScratch::default(),
        // Without the read-level rule, as in `reread` above.
        OneBaseReread::WhereTheReadsLieOnTheCutSide,
        LongerReread::EverySample,
    )
    .expect("the fixture reference serves every flank");
    let partials = &observation.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(&*partials[0].bases, b"TAAAAAA");
}

/// **A few reads are re-read as the deletion cut short** — the chr10 shape above with the counts
/// of one sample at 5×. At GIAB HG002 5× keeping them called `1/2` with an allele no haplotype
/// carries at chr1:231,886,865 (2 reads against 4) and chr2:106,069,167 (2 against 2), where the
/// truth has the deletion alone.
#[test]
fn a_snp_against_a_deletion_with_few_complete_reads_is_reread() {
    const CONTIG: &[u8] = b"CCCCCTAAAAAGAAAAAAAAAAAAAAACCCC";
    for (snp_reads, deletion_reads) in [(1, 2), (2, 2), (2, 4), (3, 5)] {
        let mut observation = observed(
            &[b"TAAAAAG", b"T", b"TAAAAAA"],
            vec![covering(
                0,
                vec![
                    row(1, deletion_reads, 60 * deletion_reads),
                    row(2, snp_reads, 60 * snp_reads),
                ],
            )],
        );
        observation.region = region(6, 12);
        reread_spellings_cut_short_under(
            &reference_of(CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            // Without the read-level rule, as in `reread` above.
            OneBaseReread::WhereTheReadsLieOnTheCutSide,
            LongerReread::EverySample,
        )
        .expect("the fixture reference serves every flank");
        let partials = &observation.per_sample[0].partials;
        assert_eq!(
            partials.len(),
            1,
            "{snp_reads} against {deletion_reads}: {partials:?}"
        );
        assert_eq!(&*partials[0].bases, b"TAAAAAA");
        assert_eq!(
            partials[0].sequence_may_run_on_past,
            Some(LocusBorder::Right)
        );
    }
}

/// **A repeat tract is never re-read**: its reads are re-aligned against flanks the tract carries,
/// and the rule is the generic path's. The same alleles and reads that re-read `AGG` at an
/// ordinary locus leave every row complete at a tract.
#[test]
fn a_repeat_tract_is_not_reread() {
    let mut observation = cut_short_locus(&[b"ACG", b"AGGCG", b"AGG"], &[(0, 6), (1, 10), (2, 4)]);
    observation.kind = LocusKind::Ssr(tract_detail());
    reread(&mut observation);
    assert!(
        observation.per_sample[0].partials.is_empty(),
        "{:?}",
        observation.per_sample[0].partials
    );
}

// ---------------------------------------------------------------------
// The reference beside an ordinary locus
// ---------------------------------------------------------------------

/// `CATGC`, then the locus `ACG` at 6..=8, then `TAGCT` — every neighbour of the locus a
/// different letter from the next, so a fetch one base off is visible.
const BESIDE_CONTIG: &[u8] = b"CATGCACGTAGCT";

/// One partial row of `bases` over `witness`, with the re-read mark `mark`.
fn partial_over(
    witness: WitnessedLocusPositions,
    bases: &[u8],
    mark: Option<LocusBorder>,
) -> PartialObservation {
    PartialObservation {
        misplacement: crate::types::MisplacementSums::NONE,
        held_flank: None,
        witnessed_in_locus: witness,
        read_group: ReadGroupId(0),
        bases: Box::from(bases),
        num_reads: 1,
        q_sum: -1.0,
        sequence_may_run_on_past: mark,
        classes: crate::read::read_class::ReadClassSplit::none(),
    }
}

/// A locus over `alleles` at `region` on [`BESIDE_CONTIG`], its one sample holding `partials`.
fn locus_with_partials(
    alleles: &[&[u8]],
    at: GenomeRegion,
    partials: Vec<PartialObservation>,
) -> CohortObservation {
    let mut sample = covering(0, vec![row(0, 4, 240)]);
    sample.partials = partials;
    let mut observation = observed(alleles, vec![sample]);
    observation.region = at;
    observation
}

fn one_run(offset: u16, positions: u16) -> WitnessedLocusPositions {
    WitnessedLocusPositions::one_run_from_offset_and_length(offset, positions)
        .expect("a run of at least one position")
}

/// **Each side is read as far as the longest partial anchored there showed past the shortest
/// allele.** The locus's shortest allele is three bases. A read flush to the left border showed
/// five, so two reference bases after the locus (`TA`); one flush to the right showed six, so
/// three before it (`TGC`). A read with a hole in its witness is anchored at neither border and
/// asks for nothing, though it showed ten bases.
#[test]
fn the_reference_beside_a_locus_reaches_as_far_as_its_partials_showed() {
    let observation = locus_with_partials(
        &[b"ACG", b"AGGCG"],
        region(6, 8),
        vec![
            partial_over(one_run(0, 2), b"AGGCG", None),
            partial_over(one_run(1, 2), b"TTAGCG", None),
            partial_over(
                WitnessedLocusPositions::from_half_open_runs([(0, 1), (2, 3)]).expect("two runs"),
                b"AAAAAAAAAA",
                None,
            ),
        ],
    );
    let mut scratch = ReferenceBesideScratch::default();
    let beside = reference_beside_locus(&reference_of(BESIDE_CONTIG), &observation, &mut scratch)
        .expect("the fixture reference serves every flank");
    assert_eq!((beside.before, beside.after), (&b"TGC"[..], &b"TA"[..]));
}

/// **A re-read row asks for the side its mark names, whatever its witness.** Both cover the whole
/// locus; the one marked to run on past the right border showed five bases, so two after, and the
/// one marked left showed four, so one before.
#[test]
fn a_reread_row_asks_for_the_flank_its_mark_names() {
    let observation = locus_with_partials(
        &[b"ACG", b"AGGCG"],
        region(6, 8),
        vec![
            partial_over(one_run(0, 3), b"AGGCG", Some(LocusBorder::Right)),
            partial_over(one_run(0, 3), b"GACG", Some(LocusBorder::Left)),
        ],
    );
    let mut scratch = ReferenceBesideScratch::default();
    let beside = reference_beside_locus(&reference_of(BESIDE_CONTIG), &observation, &mut scratch)
        .expect("the fixture reference serves every flank");
    assert_eq!((beside.before, beside.after), (&b"C"[..], &b"TA"[..]));
}

/// **A contig's ends clamp the flank rather than fail.** At 2..=4, four bases before are asked
/// for and only the contig's first, `C`, exists; at 11..=12, four after are asked for and only the
/// last, `T`, exists; at the contig's last base nothing exists after it.
#[test]
fn the_reference_beside_a_locus_stops_at_the_contigs_ends() {
    let reference = reference_of(BESIDE_CONTIG);
    let mut scratch = ReferenceBesideScratch::default();

    let at_start = locus_with_partials(
        &[b"ATG", b"ATTTG"],
        region(2, 4),
        vec![partial_over(one_run(1, 2), b"AAAAAAA", None)],
    );
    let beside = reference_beside_locus(&reference, &at_start, &mut scratch)
        .expect("a fetch past the contig's start is clamped");
    assert_eq!((beside.before, beside.after), (&b"C"[..], &b""[..]));

    let near_end = locus_with_partials(
        &[b"GC", b"GTTC"],
        region(11, 12),
        vec![partial_over(one_run(0, 1), b"GCAAAA", None)],
    );
    let beside = reference_beside_locus(&reference, &near_end, &mut scratch)
        .expect("a fetch past the contig's end is clamped");
    assert_eq!((beside.before, beside.after), (&b""[..], &b"T"[..]));

    let at_end = locus_with_partials(
        &[b"T", b"TTT"],
        region(13, 13),
        vec![partial_over(
            one_run(0, 1),
            b"TAAA",
            Some(LocusBorder::Right),
        )],
    );
    let beside = reference_beside_locus(&reference, &at_end, &mut scratch)
        .expect("a fetch past the contig's end is clamped");
    assert_eq!((beside.before, beside.after), (&b""[..], &b""[..]));
}

/// **The flanks the re-read compares against are `flank` bases either side, clamped at the
/// contig's ends.**
#[test]
fn the_rereads_flanks_are_clamped_at_the_contigs_ends() {
    let reference = reference_of(BESIDE_CONTIG);
    let mut scratch = ReferenceBesideScratch::default();

    fetch_flanks(&reference, region(6, 8), 3, &mut scratch).expect("inside the contig");
    assert_eq!(
        (&*scratch.before, &*scratch.after),
        (&b"TGC"[..], &b"TAG"[..])
    );

    fetch_flanks(&reference, region(2, 3), 3, &mut scratch).expect("clamped at the start");
    assert_eq!(
        (&*scratch.before, &*scratch.after),
        (&b"C"[..], &b"GCA"[..])
    );

    fetch_flanks(&reference, region(12, 12), 3, &mut scratch).expect("clamped at the end");
    assert_eq!(
        (&*scratch.before, &*scratch.after),
        (&b"TAG"[..], &b"T"[..])
    );

    fetch_flanks(&reference, region(13, 13), 3, &mut scratch).expect("clamped at the end");
    assert_eq!((&*scratch.before, &*scratch.after), (&b"AGC"[..], &b""[..]));
}

/// **The base before a repeat tract's left flank is the reference's, one past the flank.**
///
/// The tract `ATAT` at bases 9–12 holds the four-base flank `CCCC` at bases 5–8, so the base
/// before it is the `T` at position 4 — the base a record widened over the whole flank is padded
/// with. Every letter around it differs, so an answer one base off either way, or the flank's own
/// first base, is visible.
#[test]
fn the_base_before_a_tracts_left_flank_is_read_off_the_reference() {
    let mut scratch = Vec::new();
    let mut tract = CandidateAlleles::new(Box::from(&b"ATAT"[..]), LocusKind::Ssr(tract_detail()));
    // A tract with no empty allele never needs the base: widening cannot empty an allele.
    let answer = base_before_left_flank(
        &reference_of(b"ACGTCCCCATATGGGG"),
        region(9, 12),
        &tract,
        &mut scratch,
    )
    .expect("a fetch that is never made cannot fail");
    assert_eq!(answer, None);
    tract.admit(Box::from(&b""[..]));

    let answer = base_before_left_flank(
        &reference_of(b"ACGTCCCCATATGGGG"),
        region(9, 12),
        &tract,
        &mut scratch,
    )
    .expect("the reference holds a base at position 4");
    assert_eq!(answer, Some(b'T'));

    // A flank that starts at the contig's first base has nothing before it.
    let answer = base_before_left_flank(
        &reference_of(b"CCCCATATGGGG"),
        region(5, 8),
        &tract,
        &mut scratch,
    )
    .expect("a fetch that is never made cannot fail");
    assert_eq!(answer, None);

    // One base further in, the flank starts at position 2 and the contig's first base is before
    // it: the boundary, which an off-by-one in either direction gets wrong.
    let answer = base_before_left_flank(
        &reference_of(b"GCCCCATATGGGG"),
        region(6, 9),
        &tract,
        &mut scratch,
    )
    .expect("the reference holds a base at position 1");
    assert_eq!(answer, Some(b'G'));

    // A SNP or indel locus holds no flank.
    let answer = base_before_left_flank(
        &reference_of(b"ACGTCCCCATATGGGG"),
        region(9, 12),
        &table_of(&[b"ATAT", b""]),
        &mut scratch,
    )
    .expect("a fetch that is never made cannot fail");
    assert_eq!(answer, None);
}

/// **A dropped spelling with an unknown base counts in `AD` for the one written allele it agrees
/// with** (a flank-window base read below Phred 20 is written `N`): `NTG` agrees with `ATG` alone
/// and is its read; `ANG` agrees with both written alleles, so it is evidence for neither and stays
/// in the reads no written allele explains. `DP` is unchanged either way.
#[test]
fn a_spelling_with_an_unknown_base_counts_for_the_one_written_allele_it_agrees_with() {
    let observation = observed(
        &[b"ACG", b"ATG", b"ANG", b"NTG"],
        vec![covering(
            0,
            vec![row(0, 4, 240), row(1, 3, 180), row(2, 1, 60), row(3, 1, 60)],
        )],
    );
    let (remap, unmatched) = selected(&observation);
    let locus = locus_called_over(&[b"ACG", b"ATG"], vec![called(&[0, 1], false)], true, None);

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        0.0,
    );

    assert_eq!(evidence.samples[0].allele_reads, vec![4, 4]);
    assert_eq!(evidence.samples[0].reads_no_written_allele_explains, 1);
    assert_eq!(evidence.allele_mapq[1].reads, 4);
}

// ---------------------------------------------------------------------
// Spellings cut short, two bases or more apart, under the read-level rule
// (`PVC_INDEL_READ_END=reads`): each sample's reads decide by where they lie.
// ---------------------------------------------------------------------

/// The `TAAAAAG` locus of the tests above (6..=12): the deletion `T` and the `G>A` spelling
/// `TAAAAAA`, which is the deletion cut short at the right border. One sample per entry, its
/// complete reads `(allele, reads, reads lying mostly left of the locus)`.
fn longer_locus(samples: &[&[(usize, u32, u32)]], longer: LongerReread) -> CohortObservation {
    const CONTIG: &[u8] = b"CCCCCTAAAAAGAAAAAAAAAAAAAAACCCC";
    let samples = samples
        .iter()
        .enumerate()
        .map(|(sample, rows)| one_base_sample(sample, rows))
        .collect();
    let mut observation = observed(&[b"TAAAAAG", b"T", b"TAAAAAA"], samples);
    observation.region = region(6, 12);
    reread_spellings_cut_short_under(
        &reference_of(CONTIG),
        &mut observation,
        &mut ReferenceBesideScratch::default(),
        OneBaseReread::WhereTheReadsLieOnTheCutSide,
        longer,
    )
    .expect("the fixture reference serves every flank");
    observation
}

/// **A SNP on the other chromosome copy from a deletion keeps its reads** under the read-level
/// rule: 16 reads of the deletion and 16 of the SNP, the SNP's lying on both sides of the locus as
/// a haplotype's reads do. The shape of GIAB HG06807 chr14:73937068, where the read-level rule had
/// clipped four ambiguous SNP reads, the counts tied, and the 16 left were re-read as the deletion
/// cut short: a true `1|2` called `1/1`. Without the read-level rule the same rows are re-read.
#[test]
fn under_the_read_level_rule_a_snp_whose_reads_lie_on_both_sides_is_not_reread_as_a_deletion() {
    let rows: &[(usize, u32, u32)] = &[(1, 16, 8), (2, 16, 8)];
    let kept = longer_locus(&[rows], LongerReread::WhereTheReadsLieOnTheCutSide);
    assert!(kept.per_sample[0].partials.is_empty(), "{kept:?}");
    assert_eq!(kept.per_sample[0].supported.len(), 2);

    let in_every_sample = longer_locus(&[rows], LongerReread::EverySample);
    let partials = &in_every_sample.per_sample[0].partials;
    assert_eq!(partials.len(), 1, "{partials:?}");
    assert_eq!(&*partials[0].bases, b"TAAAAAA");
}

/// **Reads that lie where a read cut short lies are still re-read** under the read-level rule:
/// the deletion is cut at the right border, so a read cut short ends just past the locus and lies
/// left of it. Three of four there is enough, two of four is not, and reads lying right of the
/// locus are the wrong side.
#[test]
fn under_the_read_level_rule_a_spelling_on_the_cut_side_is_reread() {
    for (left, reread) in [(4, true), (3, true), (2, false), (0, false)] {
        let observation = longer_locus(
            &[&[(1, 9, 4), (2, 4, left)]],
            LongerReread::WhereTheReadsLieOnTheCutSide,
        );
        let partials = &observation.per_sample[0].partials;
        assert_eq!(partials.len(), usize::from(reread), "{left} of 4 left");
        if reread {
            assert_eq!(
                partials[0].sequence_may_run_on_past,
                Some(LocusBorder::Right)
            );
        }
    }
}

/// **Each sample's reads decide for that sample**: in a cohort the count guard is cohort-wide, and
/// one sample's SNP haplotype must not be re-read because another sample's reads were cut short.
#[test]
fn under_the_read_level_rule_each_sample_is_judged_by_its_own_reads() {
    let observation = longer_locus(
        &[&[(1, 10, 5), (2, 10, 5)], &[(1, 10, 5), (2, 3, 3)]],
        LongerReread::WhereTheReadsLieOnTheCutSide,
    );
    assert!(observation.per_sample[0].partials.is_empty());
    assert_eq!(observation.per_sample[1].partials.len(), 1);
}

/// **The re-read follows the rule it is handed, not this process's environment**: the same locus
/// (a deletion and a SNP on the other chromosome copy, 16 reads each) keeps the SNP's reads when
/// the reads were collected under the read-level rule, and has them re-read as the deletion cut
/// short when they were collected before it. A run from psp files hands in what its files
/// record, so files written before 2026-12-22 are called as they were then.
#[test]
fn the_reread_follows_the_read_end_rule_it_is_handed() {
    use crate::read::indel_read_end::IndelReadEndSetting;
    const CONTIG: &[u8] = b"CCCCCTAAAAAGAAAAAAAAAAAAAAACCCC";
    let reread_under = |rule: IndelReadEndSetting| {
        let rows: &[(usize, u32, u32)] = &[(1, 16, 8), (2, 16, 8)];
        let mut observation = observed(
            &[b"TAAAAAG", b"T", b"TAAAAAA"],
            vec![one_base_sample(0, rows)],
        );
        observation.region = region(6, 12);
        reread_spellings_cut_short(
            &reference_of(CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            rule,
        )
        .expect("the fixture reference serves every flank");
        observation.per_sample[0].partials.len()
    };
    for collected_under_the_rule in [IndelReadEndSetting::Reads, IndelReadEndSetting::ReadsOnly] {
        assert_eq!(reread_under(collected_under_the_rule), 0);
    }
    for collected_before_it in [
        IndelReadEndSetting::OneBaseAtCalling,
        IndelReadEndSetting::Off,
    ] {
        assert_eq!(reread_under(collected_before_it), 1);
    }
}

/// **Which settings judge the longer case by side**: those that run the read-level rule, the
/// default among them.
#[test]
fn the_longer_reread_is_judged_by_side_only_with_the_read_level_rule() {
    use crate::read::indel_read_end::IndelReadEndSetting;
    let longer = |value| IndelReadEndSetting::parse(value).map(longer_reread_under);
    for value in [Some("one-base"), Some("off")] {
        assert_eq!(longer(value), Ok(LongerReread::EverySample), "{value:?}");
    }
    for value in [None, Some("on"), Some("reads"), Some("reads-only")] {
        assert_eq!(
            longer(value),
            Ok(LongerReread::WhereTheReadsLieOnTheCutSide),
            "{value:?}"
        );
    }
}

// ---------------------------------------------------------------------
// Spellings cut short, one base apart (off under `PVC_INDEL_READ_END=off`).
// ---------------------------------------------------------------------

/// The reference around GIAB HG002 chr1:208,493,696: a run of six `T`, then the `G` the sample
/// has lost on both haplotypes. The locus is `TG` at 9..=10.
const ONE_BASE_CONTIG: &[u8] = b"CTCTTTTTTGTGTTGTTTTTT";

/// One sample over the `TG` locus; its complete reads `(allele, reads, reads lying mostly left of
/// the locus)`. Alleles: the reference `TG`, the deletion `T`, the substitution `TT`.
fn one_base_sample(sample: usize, rows: &[(usize, u32, u32)]) -> SampleSupport {
    covering(
        sample,
        rows.iter()
            .map(|&(allele, reads, left)| {
                let mut row = row(allele, reads, 60 * reads);
                row.support.placed_left = f64::from(left);
                row
            })
            .collect(),
    )
}

fn one_base_locus(samples: Vec<SampleSupport>, one_base: OneBaseReread) -> CohortObservation {
    let mut observation = observed(&[b"TG", b"T", b"TT"], samples);
    observation.region = region(9, 10);
    reread_spellings_cut_short_with(
        &reference_of(ONE_BASE_CONTIG),
        &mut observation,
        &mut ReferenceBesideScratch::default(),
        one_base,
    )
    .expect("the fixture reference serves every flank");
    observation
}

const ONE_BASE_ON: OneBaseReread = OneBaseReread::WhereTheReadsLieOnTheCutSide;

/// **The site the switch was written for.** 30 reads carry the deletion; three reads starting 1,
/// 2 and 5 bases before the lost `G` were laid without the gap and spell `TT`, as does one read
/// with errors of its own that lies left of the locus. Three of the four lie right of it, where a
/// read cut at the left border lies, so the row is re-read as the deletion cut short.
#[test]
fn a_one_base_spelling_whose_reads_start_just_before_the_locus_is_reread() {
    let observation = one_base_locus(
        vec![one_base_sample(0, &[(1, 30, 15), (2, 4, 1)])],
        ONE_BASE_ON,
    );
    let sample = &observation.per_sample[0];
    assert_eq!(
        sample
            .supported
            .iter()
            .map(|row| row.allele)
            .collect::<Vec<_>>(),
        vec![1],
    );
    assert_eq!(sample.partials.len(), 1, "{:?}", sample.partials);
    assert_eq!(&*sample.partials[0].bases, b"TT");
    assert_eq!(sample.partials[0].num_reads, 4);
    assert_eq!(
        sample.partials[0].sequence_may_run_on_past,
        Some(LocusBorder::Left)
    );
}

/// **Off unless switched on**: the same reads are left complete.
#[test]
fn a_one_base_spelling_is_left_alone_without_the_switch() {
    let observation = one_base_locus(
        vec![one_base_sample(0, &[(1, 30, 15), (2, 4, 1)])],
        OneBaseReread::Never,
    );
    assert!(observation.per_sample[0].partials.is_empty());
    assert_eq!(observation.per_sample[0].supported.len(), 2);
}

/// **A real SNP beside the run keeps its reads**: they lie on both sides of the locus, which reads
/// cut short do not. One or two reads on the wrong side of four are enough to keep them.
#[test]
fn a_one_base_spelling_whose_reads_lie_on_both_sides_is_left_alone() {
    for (reads, left) in [(4, 2), (2, 1), (10, 5), (10, 3), (10, 7)] {
        let observation = one_base_locus(
            vec![one_base_sample(0, &[(1, 30, 15), (2, reads, left)])],
            ONE_BASE_ON,
        );
        let sample = &observation.per_sample[0];
        assert!(sample.partials.is_empty(), "{reads} reads, {left} left");
        assert_eq!(sample.supported.len(), 2, "{reads} reads, {left} left");
    }
}

/// **Half the deletion's reads or more is a haplotype of its own**, wherever the reads lie: reads
/// cut short are the few carriers whose read stopped beside the indel.
#[test]
fn a_one_base_spelling_with_half_the_other_alleles_reads_is_left_alone() {
    let observation = one_base_locus(
        vec![one_base_sample(0, &[(1, 30, 15), (2, 15, 0)])],
        ONE_BASE_ON,
    );
    assert!(observation.per_sample[0].partials.is_empty());
}

/// **Each sample is judged by its own reads.** In a cohort where one sample carries the deletion
/// with three reads cut short and another carries a real `G>T` with reads on both sides, the first
/// sample's row is re-read and the second's stays complete, so the SNP stays a candidate.
#[test]
fn a_one_base_spelling_is_reread_sample_by_sample() {
    let observation = one_base_locus(
        vec![
            one_base_sample(0, &[(1, 30, 15), (2, 3, 0)]),
            one_base_sample(1, &[(2, 6, 3)]),
        ],
        ONE_BASE_ON,
    );
    assert_eq!(observation.per_sample[0].partials.len(), 1);
    assert_eq!(observation.per_sample[0].supported.len(), 1);
    assert!(observation.per_sample[1].partials.is_empty());
    assert_eq!(observation.per_sample[1].supported.len(), 1);
}

/// **Cut at the right border, the reads lie left of the locus.** `AGT` is the start of the
/// one-base insertion `AGTG` followed by the reference; reads ending just past the locus spell it.
#[test]
fn a_one_base_spelling_whose_reads_end_just_past_the_locus_is_reread() {
    for (left, reread) in [(2, true), (1, false), (0, false)] {
        let mut observation = observed(
            &[b"ACG", b"AGTG", b"AGT"],
            vec![covering(0, {
                let mut rows = vec![row(0, 6, 360), row(1, 10, 600), row(2, 2, 120)];
                rows[2].support.placed_left = f64::from(left);
                rows
            })],
        );
        observation.region = region(6, 8);
        reread_spellings_cut_short_with(
            &reference_of(CUT_SHORT_CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            ONE_BASE_ON,
        )
        .expect("the fixture reference serves every flank");
        let partials = &observation.per_sample[0].partials;
        assert_eq!(partials.len(), usize::from(reread), "{left} of 2 left");
        if reread {
            assert_eq!(
                partials[0].sequence_may_run_on_past,
                Some(LocusBorder::Right)
            );
        }
    }
}

/// **A locus with any indel allele is spared the low-base-quality penalty**, and a locus of
/// substitutions alone keeps it; under `PVC_LBQ_SNPS_ONLY=off` nothing is spared.
#[test]
fn the_low_base_quality_penalty_for_snps_only_spares_loci_with_an_indel_allele() {
    let alleles = |list: &'static [&'static [u8]]| list.iter().copied();
    assert!(!low_base_quality_spares_this_locus(
        true,
        alleles(&[b"A", b"G"])
    ));
    assert!(!low_base_quality_spares_this_locus(
        true,
        alleles(&[b"AC", b"GC", b"GT"])
    ));
    assert!(low_base_quality_spares_this_locus(
        true,
        alleles(&[b"AC", b"A"])
    ));
    assert!(low_base_quality_spares_this_locus(
        true,
        alleles(&[b"A", b"G", b"AT"])
    ));
    assert!(!low_base_quality_spares_this_locus(
        false,
        alleles(&[b"AC", b"A"])
    ));
    assert!(!low_base_quality_spares_this_locus(true, alleles(&[])));
}
/// **Review, 2026-12-20.** A sample's one read of a real `G>T` is not the deletion cut short just
/// because another sample carries the deletion: this sample has no read of the deletion at all.
#[test]
fn a_lone_snp_read_is_not_reread_for_a_deletion_its_sample_does_not_carry() {
    for left in [0, 1] {
        let observation = one_base_locus(
            vec![
                one_base_sample(0, &[(1, 30, 15)]),
                one_base_sample(1, &[(0, 2, 1), (2, 1, left)]),
            ],
            ONE_BASE_ON,
        );
        let carrier = &observation.per_sample[1];
        assert!(
            carrier.partials.is_empty(),
            "the SNP read lying {} of the locus was re-read: {:?}",
            if left == 1 { "left" } else { "right" },
            carrier.partials
        );
    }
}
/// **Review, 2026-12-20.** Turning the one-base re-read on does not stop a spelling from being
/// re-read as a two-base insertion cut short, which happened before regardless of where its reads
/// lie.
#[test]
fn a_one_base_match_does_not_block_a_two_base_reread() {
    let partials = |one_base| {
        let mut observation = observed(
            &[b"ACG", b"AGTG", b"AGTGC", b"AGT"],
            vec![covering(0, {
                let mut rows = vec![
                    row(0, 6, 360),
                    row(1, 20, 1200),
                    row(2, 10, 600),
                    row(3, 4, 240),
                ];
                rows[3].support.placed_left = 2.0;
                rows
            })],
        );
        observation.region = region(6, 8);
        reread_spellings_cut_short_with(
            &reference_of(CUT_SHORT_CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            one_base,
        )
        .expect("the fixture reference serves every flank");
        observation.per_sample[0].partials.len()
    };
    assert_eq!(
        partials(OneBaseReread::Never),
        1,
        "re-read as AGTGC cut short"
    );
    assert_eq!(
        partials(ONE_BASE_ON),
        1,
        "turning the one-base rule on keeps that re-read"
    );
}

/// **The penalty is spared by an indel allele the record writes, not by any candidate.** A locus
/// over `A`, `C` and the insertion `AT`, its one sample called `0/1`: the record writes `A` and
/// `C` only, a substitution, and is charged, with every alternative read of low base quality.
/// Spared by the candidate `AT`, the false SNP beside a G or C run that the penalty exists for
/// escaped it whenever a slippage indel there was a candidate (review 2026-12-20, finding 6).
#[test]
fn an_indel_candidate_no_genotype_names_does_not_spare_the_low_base_quality_penalty() {
    let observation = observed(
        &[b"A", b"C", b"AT"],
        vec![covering(
            0,
            vec![row(0, 20, 1200), row(1, 4, 240), row(2, 2, 120)],
        )],
    );
    let (remap, unmatched) = selected(&observation);
    let counts = ArtifactTestCounts {
        alternative_low_quality_reads: 4.0,
        ..counts_the_tests_charge_on()
    };
    let locus = locus_called_over(
        &[b"A", b"C", b"AT"],
        vec![called(&[0, 1], false)],
        true,
        Some(counts),
    );
    let low_base_quality_weight = 1.0;

    let evidence = evidence_for_output(
        &locus,
        &observation,
        &remap,
        &unmatched,
        SelectionVerdict::Selected,
        None,
        None,
        low_base_quality_weight,
    );

    let (charged, _) = correct_site_quality(
        locus.uncorrected_site_quality(),
        &counts,
        low_base_quality_weight,
    );
    let (spared, _) = correct_site_quality(locus.uncorrected_site_quality(), &counts, 0.0);
    assert_ne!(
        charged, spared,
        "the fixture must give the penalty something to charge"
    );
    assert_eq!(evidence.corrected_site_quality, charged);
}

/// **The alleles a record writes**: the reference and every alternative a called genotype names;
/// every candidate where no sample is called, as the VCF writer does.
#[test]
fn the_alleles_a_record_writes_are_the_reference_and_those_a_genotype_names() {
    let candidates: [&[u8]; 3] = [b"A", b"C", b"AT"];
    assert_eq!(
        alleles_the_record_writes(candidates.iter().copied(), &[called(&[0, 1], false)]),
        vec![&b"A"[..], b"C"]
    );
    assert_eq!(
        alleles_the_record_writes(
            candidates.iter().copied(),
            &[called(&[1, 1], false), called(&[0, 2], false)]
        ),
        candidates.to_vec()
    );
    assert_eq!(
        alleles_the_record_writes(candidates.iter().copied(), &[SampleGenotypeCall::Missing]),
        candidates.to_vec()
    );
}

/// **The two switches' values**: the default, each restoring value, and a mistyped one refused
/// rather than run as the default (review 2026-12-20, finding 11).
#[test]
fn the_calling_rules_switches_refuse_a_value_they_do_not_name() {
    use crate::read::indel_read_end::IndelReadEndSetting;
    let one_base = |value| IndelReadEndSetting::parse(value).map(one_base_reread_under);
    assert_eq!(
        one_base(None),
        Ok(OneBaseReread::WhereTheReadsLieOnTheCutSide)
    );
    assert_eq!(
        one_base(Some("on")),
        Ok(OneBaseReread::WhereTheReadsLieOnTheCutSide)
    );
    assert_eq!(one_base(Some("off")), Ok(OneBaseReread::Never));
    // `one-base` is the one-base re-read without the read-level rule; `reads-only` is the
    // read-level rule alone.
    assert_eq!(
        one_base(Some("one-base")),
        Ok(OneBaseReread::WhereTheReadsLieOnTheCutSide)
    );
    assert_eq!(
        one_base(Some("reads")),
        Ok(OneBaseReread::WhereTheReadsLieOnTheCutSide)
    );
    assert_eq!(one_base(Some("reads-only")), Ok(OneBaseReread::Never));
    let in_the_stream = |value| {
        IndelReadEndSetting::parse(value).map(IndelReadEndSetting::rereads_ends_in_the_stream)
    };
    assert_eq!(in_the_stream(None), Ok(true));
    assert_eq!(in_the_stream(Some("on")), Ok(true));
    assert_eq!(in_the_stream(Some("one-base")), Ok(false));
    assert_eq!(in_the_stream(Some("off")), Ok(false));
    assert_eq!(in_the_stream(Some("reads")), Ok(true));
    assert_eq!(in_the_stream(Some("reads-only")), Ok(true));
    for typo in ["Off", "of", "0", "false", "read", "reads_only", "both"] {
        assert!(one_base(Some(typo)).is_err(), "PVC_INDEL_READ_END={typo}");
    }
    assert_eq!(low_base_quality_for_snps_only_under(None), Ok(true));
    assert_eq!(low_base_quality_for_snps_only_under(Some("on")), Ok(true));
    assert_eq!(low_base_quality_for_snps_only_under(Some("off")), Ok(false));
    for typo in ["Off", "0", "false", "no"] {
        assert!(
            low_base_quality_for_snps_only_under(Some(typo)).is_err(),
            "PVC_LBQ_SNPS_ONLY={typo}"
        );
    }
}

// Tests added by the review of the tests of 2026-12-25
// (`doc/devel/reports/reviews/tests_of_the_new_code_2026-12-25.md`).

/// **Under the read-level rule a spelling cut short at the left border is re-read where its
/// reads lie right of the locus**, the mirror image of
/// `under_the_read_level_rule_a_spelling_on_the_cut_side_is_reread`, which is at the right
/// border. `TCG` is the end of the insertion allele `ATTCG`: a carrier's read that began inside
/// the inserted bases starts just before the locus and lies right of it. Three reads of four
/// there is enough, two of four is not, and reads lying left of the locus are the wrong side.
#[test]
fn under_the_read_level_rule_a_spelling_cut_at_the_left_border_is_reread_where_its_reads_lie_right()
{
    for (left, reread) in [(0, true), (1, true), (2, false), (4, false)] {
        let mut observation = observed(
            &[b"ACG", b"ATTCG", b"TCG"],
            vec![one_base_sample(0, &[(0, 6, 3), (1, 10, 5), (2, 4, left)])],
        );
        observation.region = region(6, 8);
        reread_spellings_cut_short_under(
            &reference_of(CUT_SHORT_CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            OneBaseReread::WhereTheReadsLieOnTheCutSide,
            LongerReread::WhereTheReadsLieOnTheCutSide,
        )
        .expect("the fixture reference serves every flank");
        let partials = &observation.per_sample[0].partials;
        assert_eq!(partials.len(), usize::from(reread), "{left} of 4 left");
        if reread {
            assert_eq!(
                partials[0].sequence_may_run_on_past,
                Some(LocusBorder::Left)
            );
        }
    }
}

/// **A sample with as many reads of the deletion as of the one-base spelling has its spelling
/// re-read; one with fewer has it left alone** (review 2026-12-20, finding 2, whose test is the
/// sample with no read of the deletion at all). Another sample carries the deletion with 30
/// reads, so the cohort's count lets the re-read be tried; this sample's one `TT` read lies
/// right of the locus, where a read cut at the left border lies.
#[test]
fn a_one_base_spelling_is_reread_in_a_sample_with_as_many_reads_of_the_deletion() {
    let partials_with = |deletion_reads: u32, spelling_reads: u32| {
        let observation = one_base_locus(
            vec![
                one_base_sample(0, &[(1, 30, 15)]),
                one_base_sample(1, &[(1, deletion_reads, 0), (2, spelling_reads, 0)]),
            ],
            ONE_BASE_ON,
        );
        observation.per_sample[1].partials.len()
    };
    assert_eq!(partials_with(1, 1), 1, "one read of each");
    assert_eq!(partials_with(1, 2), 0, "fewer reads of the deletion");
}

/// **The re-read of a one-base spelling follows the read-end rule it is handed**, as the longer
/// one does (`the_reread_follows_the_read_end_rule_it_is_handed`): the site of
/// `a_one_base_spelling_whose_reads_start_just_before_the_locus_is_reread` is re-read under
/// `reads` and `one-base`, and left alone under `reads-only` and `off`.
#[test]
fn the_one_base_reread_follows_the_read_end_rule_it_is_handed() {
    use crate::read::indel_read_end::IndelReadEndSetting;
    for (value, reread) in [("reads", 1), ("one-base", 1), ("reads-only", 0), ("off", 0)] {
        let mut observation = observed(
            &[b"TG", b"T", b"TT"],
            vec![one_base_sample(0, &[(1, 30, 15), (2, 4, 1)])],
        );
        observation.region = region(9, 10);
        reread_spellings_cut_short(
            &reference_of(ONE_BASE_CONTIG),
            &mut observation,
            &mut ReferenceBesideScratch::default(),
            IndelReadEndSetting::parse(Some(value)).expect("a setting"),
        )
        .expect("the fixture reference serves every flank");
        assert_eq!(
            observation.per_sample[0].partials.len(),
            reread,
            "PVC_INDEL_READ_END={value}"
        );
    }
}
