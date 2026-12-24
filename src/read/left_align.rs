//! Step 2's v1 implementation — **pass-through + left-alignment**, producing ng's
//! [`PreparedRead`].
//!
//! The read it hands back is production's `prepare_passthrough` output plus the read group —
//! ng owns the type precisely because production's has nowhere to put that field
//! (`doc/devel/ng/spec/locus_generation_pileup.md` §6).
//!
//! A read whose CIGAR carries no indel is built straight from the record: nothing to shift, no
//! reference fetched, no buffer touched. A read that does carry one has its indels rewritten into
//! their leftmost equivalent spelling, so that equivalent variants get an identical one and the
//! reads supporting them pool into a single candidate instead of scattering across several weak
//! ones. Bases and qualities are copied through untouched; only the CIGAR changes.
//!
//! **The shifting is not implemented here.** It is
//! [`left_align_indels`], a port of GATK's
//! `AlignmentUtils.leftAlignIndels`, called directly — this module supplies the reference window
//! and the policy of when to fetch at all.
//!
//! Design: `doc/devel/ng/spec/read_preparation.md`, `doc/devel/ng/arch/read_preparation.md`.

use super::{ReadPrepError, ReadPreparer};
use crate::alignment::indel_norm::left_align_indels;
use crate::bam::alignment_input::CigarOp;
use crate::bam::alignment_input::cigar_ref_span;
use crate::read::aligned_read::AlignedRead;
use crate::read::prepared_read::PreparedRead;
use crate::read::prepared_read::prepare_passthrough;
use crate::read::quality_errors::SampleQualityErrors;
use crate::read::read_class::ReadClassCode;
use crate::ref_seq::{EvictableRefSeq, RefSeq};
use crate::types::ContigId;

/// Whether this line-up carries anything left-alignment could move.
///
/// **It must stay exactly `is_indel` in `alignment/indel_norm.rs`** — insertion or deletion,
/// nothing else. This predicate is what decides whether a read fetches a reference window at
/// all, so a narrower one here would silently skip normalization for a read `left_align_indels`
/// *would* shift: a mis-placed indel, with no error and nothing in the output to show for it.
///
/// The aligner reaches the same conclusion one layer down — `left_align_indels` early-returns on
/// a CIGAR with no indel before it touches the reference. ng asks first instead, because unlike
/// production it has nothing else to fetch the window *for*: the mismatch-fraction filter moved
/// to step 1, so
/// left-alignment is the reference's only consumer here (spec §5).
fn cigar_has_indel(cigar: &[CigarOp]) -> bool {
    cigar
        .iter()
        .any(|op| matches!(op, CigarOp::Insertion(_) | CigarOp::Deletion(_)))
}

/// Reused buffers for [`LeftAlignPreparer`] — allocated once per worker, never per read.
///
/// Holding these is the whole reason the scratch exists: [`ReadPreparer::prepare_read`] takes
/// `&self`, and [`RefSeq::fetch_into`] writes the window into a buffer the *caller* owns — so
/// without a scratch every read would allocate one. A read with no indel leaves
/// `reference_window` alone; **every read fills `shift_window`** while the shift check is on
/// ([`crate::read::shift_check`]), which it is by default.
///
/// Buffers only. Nothing here may change a result, which is what makes `Default` a safe way to
/// build it: whatever `Default` picks is invisible at every call site. When the gated re-align
/// mode lands, its alignment matrices join this struct.
#[derive(Debug, Default)]
pub struct LeftAlignScratch {
    /// The reference window for the read being prepared, refilled per indel-bearing read.
    reference_window: Vec<u8>,
    /// The widened window the shift check reads, and its buffers.
    shift_window: Vec<u8>,
    shift: crate::read::shift_check::ShiftScratch,
}

/// Step 2's v1 preparer: **pass through, or canonicalise the indels** a read already carries.
///
/// `R` is the reference it fetches windows from. It is held as a field rather than passed per
/// call because a preparer that needs no reference should not have to carry an unused one — the
/// pass-through-only arm holds nothing, and "needs no reference" stays a compile-time fact.
///
/// # Per worker, never shared
///
/// One instance belongs to one worker thread. The reference accessors carry state — a resident
/// window and a reader sliding forward through the contig — and sharing that state across threads
/// would mean synchronising a cache on a per-read path, to save an amount of memory that does not
/// matter (arch §4). So the driver builds one of these inside each worker.
///
/// Deliberately **not** `Clone` or `Copy`: no real reference accessor is either — a windowed one
/// holds an open file and a sliding buffer — and a derive that can never fire would still suggest
/// the wrong ownership model, that a preparer is something to hand around rather than something a
/// worker owns.
#[derive(Debug)]
pub struct LeftAlignPreparer<R: RefSeq> {
    /// The reference this preparer fetches its windows from — **the uppercased, canonical view**
    /// ([`RefSeq::fetch_into`]), not production's raw bytes. An alignment has no business
    /// treating a base differently because a masking tool lowercased it (spec §6).
    reference: R,
    /// The prior of the repeat-shift check ([`crate::read::shift_check`]), in Phred; `None`
    /// skips the check, and then a read with no indel fetches no reference at all.
    shift_prior: Option<f64>,
    /// The sample's base-quality recalibration tables, one per read group: each read prepared
    /// carries its read group's ([`PreparedRead::quality_errors`]). `None` leaves every read on
    /// the identity table, its stated qualities.
    quality_errors: Option<std::sync::Arc<SampleQualityErrors>>,
}

impl<R: RefSeq> LeftAlignPreparer<R> {
    /// Build over `reference`.
    pub fn new(reference: R) -> Self {
        Self {
            reference,
            shift_prior: crate::read::shift_check::shift_prior_phred(),
            quality_errors: None,
        }
    }

    /// The same preparer, giving each read its read group's table from `quality_errors`
    /// (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4).
    #[must_use]
    pub fn with_quality_errors(
        mut self,
        quality_errors: std::sync::Arc<SampleQualityErrors>,
    ) -> Self {
        self.quality_errors = Some(quality_errors);
        self
    }

    /// The same preparer without the repeat-shift check: indels left-aligned, qualities as the
    /// file has them.
    #[must_use]
    pub fn without_shift_check(mut self) -> Self {
        self.shift_prior = None;
        self
    }

    /// The reference this preparer reads from. **Test/diagnostic only** — a driver holds the
    /// reference before it builds the preparer, so nothing in production needs it back, and
    /// eviction needs `&mut` which this cannot give.
    #[cfg(test)]
    pub fn reference(&self) -> &R {
        &self.reference
    }

    /// Rewrite this read's indels into their leftmost equivalent spelling, in place.
    ///
    /// Only the CIGAR changes: bases, qualities and the placement start are all left where they
    /// are. [`left_align_indels`] runs with end-deletion stripping *off*, so a deletion that
    /// slides to the read's start stays a leading deletion rather than moving `alignment_start`
    /// (spec §5).
    fn canonicalize(
        &self,
        read: &mut AlignedRead,
        scratch: &mut LeftAlignScratch,
    ) -> Result<(), ReadPrepError> {
        let reference_span = u64::from(cigar_ref_span(&read.cigar));
        // A read that consumes no reference — an all-insertion CIGAR — has nothing to align
        // against, and asking for a zero-length window would be asking a question with no
        // answer. Production skips left-alignment entirely when its span is zero
        // (`fetch_raw_slice` returns `None`), so skipping here keeps the two in step.
        if reference_span == 0 {
            return Ok(());
        }

        // `ref_id` indexes the `u32` contig table, so a value that did not fit would be a corrupt
        // record rather than a legal one — step 1 makes the same conversion with the same reason.
        let contig = ContigId(u32::try_from(read.ref_id).expect("ref_id fits u32"));
        // The **uppercased** view, not production's raw bytes: an alignment must not treat a base
        // differently because a masking tool lowercased it. Production compares raw reference
        // bytes against read bases that were uppercased at decode, so its left-alignment does
        // nothing at all on a soft-masked reference (spec §6).
        self.reference
            .fetch_into(
                contig,
                read.pos,
                reference_span,
                &mut scratch.reference_window,
            )
            .map_err(ReadPrepError::Reference)?;
        // The window must cover the read's whole footprint, and `fetch_into` guarantees it: on
        // success it writes exactly `length` bases, on failure it returns `Err`. Worth asserting
        // because the failure mode of a short window is silent — `left_align_indels` fails
        // *safe*, handing back the CIGAR untouched, so normalization would simply not happen and
        // nothing would say so.
        debug_assert_eq!(
            scratch.reference_window.len() as u64,
            reference_span,
            "a successful fetch must fill the whole window"
        );

        // The window *starts* at the read's first aligned base, which is the reference
        // `left_align_indels` expects (its `ref_seq[0]`).
        left_align_indels(&mut read.cigar, &read.seq, &scratch.reference_window);
        Ok(())
    }

    /// Cap the qualities of bases whose mismatch a shifted alignment explains
    /// ([`crate::read::shift_check`]).
    fn check_shift(
        &self,
        read: &mut AlignedRead,
        scratch: &mut LeftAlignScratch,
        prior: f64,
    ) -> Result<(), ReadPrepError> {
        use crate::read::shift_check::{cap_shift_explained_bases, max_shift};
        use crate::ref_seq::RefSeqError;
        let span = u64::from(cigar_ref_span(&read.cigar));
        if span == 0 || read.qual.len() != read.seq.len() {
            return Ok(());
        }
        let contig = ContigId(u32::try_from(read.ref_id).expect("ref_id fits u32"));
        let margin = max_shift() as u64;
        let start = read.pos.saturating_sub(margin).max(1);
        let mut length = read.pos + span + margin - start;
        match self
            .reference
            .fetch_into(contig, start, length, &mut scratch.shift_window)
        {
            Ok(()) => {}
            Err(RefSeqError::OutOfBounds { contig_length, .. }) => {
                length = (contig_length + 1).saturating_sub(start);
                self.reference
                    .fetch_into(contig, start, length, &mut scratch.shift_window)
                    .map_err(ReadPrepError::Reference)?;
            }
            Err(e) => return Err(ReadPrepError::Reference(e)),
        }
        cap_shift_explained_bases(
            &read.cigar,
            read.pos,
            &read.seq,
            &mut read.qual,
            &scratch.shift_window,
            start,
            prior,
            crate::read::shift_check::min_shifted_span(),
            &mut scratch.shift,
        );
        Ok(())
    }
}

impl<R: RefSeq + EvictableRefSeq> ReadPreparer for LeftAlignPreparer<R> {
    type Scratch = LeftAlignScratch;

    /// Prepare one read: canonicalise its indels if it has any, otherwise hand back what the
    /// record already says.
    ///
    /// **A read with no indel is not left-aligned**: one CIGAR scan decides it, which is most
    /// reads. It is not free of the reference, though. While the shift check is on, which is the
    /// default, every read fetches its footprint widened by the check's reach either side (500
    /// bases, [`crate::read::shift_check::max_shift`]): a copy from the resident window, 0.3
    /// microseconds a read. Only with `PVC_SHIFT_PRIOR_PHRED=off` does a read with no indel
    /// fetch nothing.
    fn prepare_read(
        &self,
        mut read: AlignedRead,
        scratch: &mut LeftAlignScratch,
    ) -> Result<Option<PreparedRead>, ReadPrepError> {
        if cigar_has_indel(&read.cigar) {
            self.canonicalize(&mut read, scratch)?;
        }
        // The check does not run on every read, and what it lowered is asked below.
        scratch.shift.forget_lowered();
        if let Some(prior) = self.shift_prior {
            self.check_shift(&mut read, scratch, prior)?;
        }
        // The rest of the build — `alignment_end`, mate role, strand, `mq_log_err`, `qname`, the
        // raw qualities as `bq_baq` and the read group — is production's `--no-baq` arm, called
        // rather than re-derived, which is what makes the parity fixture exact on every field this
        // step does not itself compute (spec §9, §11).
        let mut prepared = prepare_passthrough(read);
        // The qualities the shift check overwrote, kept for the read-level indel rule
        // ([`PreparedRead::shift_lowered`]). No allocation for a read the check left alone.
        prepared.shift_lowered.extend(
            scratch
                .shift
                .lowered()
                .iter()
                .map(|&(at, quality)| (at as u32, quality)),
        );
        if let Some(tables) = &self.quality_errors {
            prepared.quality_errors = tables.of(prepared.read_group);
            // The read's class against its read group's shape (`read_stray.md` §2).
            prepared.class = ReadClassCode::of_read(
                prepared.mapq,
                prepared.mate,
                tables.shape_of(prepared.read_group),
            );
            // A base that extends the run read just before it takes the quality its run class
            // was measured at, before anything converts a quality into an error
            // (`crate::read::quality_errors`; spec `base_quality_recalibration.md` §3.5).
            let table = std::sync::Arc::clone(&prepared.quality_errors);
            table.apply_run_extension(
                &prepared.seq,
                &mut prepared.bq_baq,
                prepared.is_reverse_strand,
            );
            // The kept qualities go through the same classes: each is what `bq_baq` would hold
            // had the shift check not run.
            for (at, quality) in &mut prepared.shift_lowered {
                if let Some(class) = crate::read::quality_errors::run_extension_class(
                    &prepared.seq,
                    *at as usize,
                    prepared.is_reverse_strand,
                ) {
                    *quality = table.run_extended_quality(class, *quality);
                }
            }
        }
        Ok(Some(prepared))
    }

    /// Release the reference bases already left behind — see the trait method.
    ///
    /// With the shift check on this preparer fetches for every read, 500 bases either side of
    /// it, so its window follows the walk's; with the check off it fetches only for reads that
    /// carry an indel and its window is sparse. Either way it grows until released.
    fn evict_reference_before(&self, pos: u64) {
        self.reference.evict_before(pos);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read::PLACEHOLDER_READ_GROUP;
    use crate::ref_seq::{InMemoryRefSeq, RefSeqError};
    use crate::types::ReadGroupId;

    fn reference() -> InMemoryRefSeq {
        InMemoryRefSeq::from_contigs(vec![b"ACGTACGTAC".to_vec()])
    }

    /// A reference that **fails the test if anything fetches from it**.
    ///
    /// This is how "a read with no indel never touches the reference" is pinned as behaviour
    /// rather than left as a claim in a doc comment: the assertion is that the fetch is not
    /// reached at all, which no amount of inspecting the returned read could show.
    struct NeverFetched;
    impl EvictableRefSeq for NeverFetched {
        /// Holds no window, so there is nothing to release.
        fn evict_before(&self, _pos: u64) {}
    }

    impl RefSeq for NeverFetched {
        fn fetch_into(
            &self,
            _contig: ContigId,
            _start_1based: u64,
            _length: u64,
            _dst: &mut Vec<u8>,
        ) -> Result<(), RefSeqError> {
            panic!("a read with no indel must not fetch a reference window");
        }
    }

    /// A reference whose every fetch fails — for proving a broken fetch ends the run.
    struct AlwaysFailsToFetch;
    impl EvictableRefSeq for AlwaysFailsToFetch {
        /// Holds no window, so there is nothing to release.
        fn evict_before(&self, _pos: u64) {}
    }

    impl RefSeq for AlwaysFailsToFetch {
        fn fetch_into(
            &self,
            contig: ContigId,
            _start_1based: u64,
            _length: u64,
            _dst: &mut Vec<u8>,
        ) -> Result<(), RefSeqError> {
            Err(RefSeqError::UnknownContig(contig))
        }
    }

    /// A read at 1-based `pos` with `cigar` over `seq`.
    fn read_with(pos: u64, cigar: Vec<CigarOp>, seq: &[u8]) -> AlignedRead {
        AlignedRead {
            qname: b"read1".to_vec(),
            flag: 0,
            ref_id: 0,
            pos,
            mapq: 60,
            cigar,
            seq: seq.to_vec(),
            qual: vec![30; seq.len()],
            mate_ref_id: None,
            mate_pos: None,
            template_length: 0,
            adaptor_boundary: None,
            read_group: PLACEHOLDER_READ_GROUP,
        }
    }

    /// **A prepared read remembers the qualities the shift check lowered**, and a read prepared
    /// after it with the same scratch does not inherit them. The reference holds five 10-base
    /// copies of a unit, the third differing at one base; the read comes from a haplotype
    /// without the second copy and is laid without the gap, so it shows the odd copy's
    /// neighbour as a mismatch that a 10-base shift removes.
    #[test]
    fn a_prepared_read_keeps_the_qualities_the_shift_check_lowered() {
        let mut contig = b"GATTACAGGCTTAGCCATGAGTCCTA".to_vec();
        for copy in [
            b"ACGTTGCAAC",
            b"ACGTTGCAAC",
            b"ACGTAGCAAC",
            b"ACGTTGCAAC",
            b"ACGTTGCAAC",
        ] {
            contig.extend_from_slice(copy);
        }
        contig.extend_from_slice(b"TGGCATCCGATTGCATGGACTTCAGC");
        let mut haplotype = contig[..36].to_vec();
        haplotype.extend_from_slice(&contig[46..]);
        let seq = haplotype[20..80].to_vec();
        let clean = contig[20..80].to_vec();
        let preparer = LeftAlignPreparer::new(InMemoryRefSeq::from_contigs(vec![contig]));
        let mut scratch = LeftAlignScratch::default();
        let prepared = preparer
            .prepare_read(read_with(21, vec![CigarOp::Match(60)], &seq), &mut scratch)
            .expect("in range")
            .expect("kept");
        assert!(
            !prepared.shift_lowered.is_empty(),
            "the check lowered a base"
        );
        for (at, quality) in prepared.bq_baq.iter().enumerate() {
            match prepared
                .shift_lowered
                .iter()
                .find(|&&(lowered, _)| lowered as usize == at)
            {
                Some(&(_, before)) => {
                    assert_eq!(before, 30, "the stated quality is kept");
                    assert!(*quality < 30, "and the one in force is lower");
                }
                None => assert_eq!(*quality, 30, "base {at} was not lowered"),
            }
        }
        let prepared = preparer
            .prepare_read(
                read_with(21, vec![CigarOp::Match(60)], &clean),
                &mut scratch,
            )
            .expect("in range")
            .expect("kept");
        assert!(prepared.shift_lowered.is_empty());
    }

    /// The scratch starts empty and allocates nothing: a preparer that never meets an
    /// indel-bearing read never grows it.
    #[test]
    fn a_fresh_scratch_holds_no_window() {
        let scratch = LeftAlignScratch::default();
        assert!(scratch.reference_window.is_empty());
        assert_eq!(
            scratch.reference_window.capacity(),
            0,
            "Default must not pre-allocate — it decides nothing"
        );
    }

    /// The preparer keeps the reference it was handed.
    #[test]
    fn the_constructor_holds_its_reference() {
        let preparer = LeftAlignPreparer::new(reference());
        let mut window = Vec::new();
        preparer
            .reference()
            .fetch_into(ContigId(0), 1, 4, &mut window)
            .expect("the fixture contig is 10 bases long");
        assert_eq!(window, b"ACGT");
    }

    #[test]
    fn the_indel_predicate_is_exactly_production_s() {
        assert!(cigar_has_indel(&[CigarOp::Match(4), CigarOp::Insertion(2)]));
        assert!(cigar_has_indel(&[CigarOp::Match(4), CigarOp::Deletion(2)]));
        assert!(!cigar_has_indel(&[CigarOp::Match(10)]));
        // Everything else a CIGAR can carry is *not* an indel — a narrower predicate here would
        // skip normalization for a read production would shift.
        assert!(!cigar_has_indel(&[
            CigarOp::SoftClip(3),
            CigarOp::Match(4),
            CigarOp::Skip(5),
            CigarOp::HardClip(2),
            CigarOp::Padding(1),
            CigarOp::SeqMatch(4),
            CigarOp::SeqMismatch(1),
        ]));
    }

    /// **The conditional fetch, pinned.** Without the repeat-shift check, a read with no indel is
    /// built straight from the record: the reference is never consulted, which is why this passes
    /// a reference that panics. (The check reads the reference for every read.)
    #[test]
    fn a_read_with_no_indel_never_fetches_a_reference_window() {
        let preparer = LeftAlignPreparer::new(NeverFetched).without_shift_check();
        let mut scratch = LeftAlignScratch::default();
        let prepared = preparer
            .prepare_read(read_with(3, vec![CigarOp::Match(4)], b"ACGT"), &mut scratch)
            .expect("no fetch, so nothing can fail")
            .expect("v1 never declines a read");

        assert_eq!(prepared.cigar, vec![CigarOp::Match(4)]);
        assert_eq!(prepared.seq, b"ACGT");
        assert_eq!(prepared.alignment_start, 3);
        assert!(
            scratch.reference_window.is_empty(),
            "the scratch is not touched either"
        );
    }

    /// Qualities pass through **uncapped** — production's `--no-baq` behaviour, and all of v1's
    /// quality handling, since BAQ is deferred.
    #[test]
    fn base_qualities_pass_through_uncapped() {
        let preparer = LeftAlignPreparer::new(NeverFetched).without_shift_check();
        let mut scratch = LeftAlignScratch::default();
        let mut read = read_with(1, vec![CigarOp::Match(4)], b"ACGT");
        read.qual = vec![2, 40, 11, 37];

        let prepared = preparer
            .prepare_read(read, &mut scratch)
            .expect("no fetch")
            .expect("prepared");
        assert_eq!(prepared.bq_baq, vec![2, 40, 11, 37]);
    }

    /// **The transform itself.** A deletion sitting inside a homopolymer run can be written at
    /// several equivalent positions; left-alignment picks the leftmost, so that two reads showing
    /// the same event spell it the same way and pool into one candidate.
    ///
    /// Reference `TAAAAG`, read `TAAAG` — one `A` deleted from the run. The mapper spelled the
    /// deletion at the run's right end (`M4 D1 M1`); leftmost is its left end (`M1 D1 M4`).
    #[test]
    fn an_indel_in_a_homopolymer_is_moved_to_its_leftmost_spelling() {
        let reference = InMemoryRefSeq::from_contigs(vec![b"TAAAAG".to_vec()]);
        let preparer = LeftAlignPreparer::new(reference);
        let mut scratch = LeftAlignScratch::default();

        let prepared = preparer
            .prepare_read(
                read_with(
                    1,
                    vec![CigarOp::Match(4), CigarOp::Deletion(1), CigarOp::Match(1)],
                    b"TAAAG",
                ),
                &mut scratch,
            )
            .expect("the window is in range")
            .expect("prepared");

        assert_eq!(
            prepared.cigar,
            vec![CigarOp::Match(1), CigarOp::Deletion(1), CigarOp::Match(4)],
            "the deletion should sit at the leftmost equivalent position"
        );
        // The placement start does not move: production strips no end deletions, so a shifted
        // indel never changes where the read begins.
        assert_eq!(prepared.alignment_start, 1);
        assert_eq!(prepared.seq, b"TAAAG", "bases are untouched");
    }

    /// A failed fetch ends the run — it is never folded into `Ok(None)`, which would look like a
    /// read that simply produced nothing.
    #[test]
    fn a_failed_fetch_is_an_error_not_a_decline() {
        let preparer = LeftAlignPreparer::new(AlwaysFailsToFetch);
        let mut scratch = LeftAlignScratch::default();
        let outcome = preparer.prepare_read(
            read_with(
                1,
                vec![CigarOp::Match(2), CigarOp::Deletion(1), CigarOp::Match(2)],
                b"ACGT",
            ),
            &mut scratch,
        );
        assert!(matches!(
            outcome,
            Err(ReadPrepError::Reference(RefSeqError::UnknownContig(_)))
        ));
    }

    /// **The read group survives preparation — on both paths.**
    ///
    /// This is the whole point of ng owning the read type: production's `prepare_passthrough`
    /// drops the group, so a preparer that simply returned its output would leave the pileup with
    /// nothing to key an observation's group cell on. Both arms are driven because they build the
    /// read through different code — the indel arm rewrites the CIGAR first — and **two different
    /// non-zero ids** are used: a non-zero id rules out a defaulted field (`ReadGroupId(0)` reads
    /// the same either way), and two different ones additionally rule out a preparer that latched
    /// the first group it saw.
    #[test]
    fn the_read_group_rides_through_both_paths() {
        let preparer =
            LeftAlignPreparer::new(InMemoryRefSeq::from_contigs(vec![b"TAAAAG".to_vec()]));
        let mut scratch = LeftAlignScratch::default();

        let mut no_indel = read_with(1, vec![CigarOp::Match(5)], b"TAAAA");
        no_indel.read_group = ReadGroupId(7);
        let prepared = preparer
            .prepare_read(no_indel, &mut scratch)
            .expect("in range")
            .expect("prepared");
        assert_eq!(prepared.read_group, ReadGroupId(7), "pass-through path");

        let mut with_indel = read_with(
            1,
            vec![CigarOp::Match(4), CigarOp::Deletion(1), CigarOp::Match(1)],
            b"TAAAG",
        );
        with_indel.read_group = ReadGroupId(9);
        let prepared = preparer
            .prepare_read(with_indel, &mut scratch)
            .expect("in range")
            .expect("prepared");
        assert_eq!(
            prepared.cigar,
            vec![CigarOp::Match(1), CigarOp::Deletion(1), CigarOp::Match(4)],
            "the fixture must actually take the canonicalize arm"
        );
        assert_eq!(prepared.read_group, ReadGroupId(9), "canonicalize path");
    }

    /// Each read keeps **its own** group across one preparer and one scratch.
    ///
    /// The scratch is where a latching bug would be introduced — it is the one piece of state that
    /// survives between reads — and a fixture using one id twice cannot see it. Distinct non-zero
    /// ids, compared as a sequence, so a preparer that stamped the first group it saw on every
    /// subsequent read fails here.
    #[test]
    fn two_reads_from_different_groups_keep_their_own() {
        let preparer = LeftAlignPreparer::new(reference());
        let mut scratch = LeftAlignScratch::default();
        let groups: Vec<ReadGroupId> = [ReadGroupId(3), ReadGroupId(11)]
            .into_iter()
            .map(|group| {
                let mut read = read_with(1, vec![CigarOp::Match(4)], b"ACGT");
                read.read_group = group;
                preparer
                    .prepare_read(read, &mut scratch)
                    .expect("no fetch")
                    .expect("prepared")
                    .read_group
            })
            .collect();
        assert_eq!(groups, vec![ReadGroupId(3), ReadGroupId(11)]);
    }

    /// A read that consumes no reference has nothing to align against. Production skips
    /// left-alignment for it; so does this, rather than asking for a zero-length window.
    #[test]
    fn an_all_insertion_read_is_passed_through_without_fetching() {
        let preparer = LeftAlignPreparer::new(NeverFetched);
        let mut scratch = LeftAlignScratch::default();
        let prepared = preparer
            .prepare_read(
                read_with(1, vec![CigarOp::Insertion(4)], b"ACGT"),
                &mut scratch,
            )
            .expect("no fetch is attempted")
            .expect("prepared");
        assert_eq!(prepared.cigar, vec![CigarOp::Insertion(4)]);
    }
}
