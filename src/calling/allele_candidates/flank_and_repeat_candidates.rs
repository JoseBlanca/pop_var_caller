//! **Window sequences built from a flank and a repeat seen apart** — extra candidates at an STR
//! bundle, whose window holds flank bases beside its runs (`str_bundle_loci.md` §7.2, "Flank and
//! repeat seen apart", adopted 2026-12-01).
//!
//! **Why.** A bundle's candidate is a whole window sequence that two crossing reads of one sample
//! show, and a tenth of them. A flank SNP inside the window is therefore a candidate only where two
//! crossing reads carry it **with the same repeat**. At a few reads a position that often fails
//! although the SNP is plain in the reads: its carriers stop inside the repeat (partial reads), or
//! they cross with different repeat lengths — a heterozygous repeat, or stutter — so no one window
//! sequence has two. On HG002 at 5× that lost 76 of the 80 true flank variants `main` calls and the
//! window does not (`two_alignments_fix_a_flank_snps_2026-12-01.md` §2).
//!
//! **The rule.** Per sample, the window is cut into three parts at the bundle's reference runs: the
//! *left flank* (the window's bases before the first run), the *repeat part* (from the first run's
//! start to the last run's end, with any fixed bases between runs) and the *right flank*. Each part
//! is read from the reads that show it:
//!
//! - **a flank** is read from every read that holds it whole — the crossing reads, and the partial
//!   reads that held that side and reached past it — as the window's first (or last) bases. A
//!   flank's bases are *agreed* when at least two of those reads show them and at least a tenth of
//!   them: the bar candidates already use ([`MinAltReads`]), asked of the flank alone;
//! - **a repeat part** is read from the crossing reads only, as what lies between the two flanks.
//!   A repeat part *stands* where the sample's crossing reads show it at the same bar, whatever
//!   flanks they carry, or where it is the repeat part of a sequence that cleared the bar on its
//!   own reads in some sample, or the reference's.
//!
//! Where some agreed flank differs from the reference's on either side, every combination of an
//! agreed left flank and an agreed right flank that holds such a flank (a side with no agreed flank
//! uses the reference's) is paired with repeat parts, and each pairing is a window sequence offered
//! to selection. **The repeat parts are the carriers' where there are carriers**:
//!
//! 1. the crossing reads that show the combination's changed flanks are its *carriers*; the
//!    standing repeat parts among theirs are paired with it;
//! 2. where none of the carriers' repeat parts stands, each of them that reads as whole copies of
//!    the runs, with no base edited inside, is — a homozygous flank SNP beside a heterozygous
//!    repeat, read at three reads, shows each length once. A carrier whose repeat part holds a
//!    misread is left out: in a long repeat every read's repeat part is then its own;
//! 3. where no crossing read carries it (its reads all stopped inside the repeat), the sample's
//!    standing repeat parts that its crossing reads show are, or the reference's where there are
//!    none.
//!
//! *Three earlier versions were measured and dropped*
//! (`reports/reviews/two_alignments_fix_a_flank_candidates_2026-12-01.md` §2): pairing with every
//! repeat part a tenth of the sample's crossing reads showed let stutter lengths in, and turned
//! right homozygous calls into false heterozygotes; pairing with the standing repeat parts alone
//! paired a flank SNP with the reference's length although its one crossing carrier showed another,
//! and the repeat prior, which favours the reference's length, then chose the wrong pair; and taking
//! every carrier's repeat part in step 2, misreads included, invented alleles at an 83-base repeat
//! read at 3 reads a position.
//!
//! **What selection does with them** (`ssr.rs`, `select_ssr_bundle`): a sequence already in the
//! merge's table is admitted as it is, whatever its own reads; one that is not is appended to the
//! table with no reads. Either way it is admitted only into the room the cap leaves after the
//! sequences that cleared the bar, so it never displaces one of those nor turns a locus
//! `tooManyAlleles`. The read model then prices every read against it as against any candidate, so
//! a flank misread by two reads still has to beat the reference.
//!
//! **Left out.** An allele that deletes across the window's edge has no flank to read and counts in
//! the denominators only; a partial read the calling run re-read after the merge counts nowhere; a
//! bundle with no run, or with no window bases on either side, offers nothing.
//!
//! **In order of support**: the sequences are returned deduplicated, the one offered by the most
//! samples first, ties in byte order. Selection admits them in that order into whatever room the
//! cap leaves, so where the offer outgrows the room — more likely the more samples a cohort has,
//! since each sample offers its own pairings — the room goes to what most samples' reads support
//! rather than to whichever sequence's bases sort first (byte order until 2026-12-05). Nothing
//! depends on the order samples or rows were visited in, so the answer is the same at any thread
//! count.

use std::collections::{BTreeMap, BTreeSet};

use crate::cohort_observation::{CohortObservation, MinAltReads, SampleSupport};
use crate::locus_generation::{
    HeldFlank, LocusLen, ReadWitness, SsrBundleDetail, agrees_where_known, has_unknown_base,
};
use crate::region_typing::reference_runs::ReferenceRun;
use crate::region_typing::run_parse::parse_into_runs;

/// **Every window sequence the rule offers at one bundle**, deduplicated over every covering
/// sample, the sequence offered by the most samples first and ties by bases. Empty where no
/// sample agrees on a flank other than the reference's.
///
/// `bar` is the candidate bar ([`CandidateSelectionConfig::min_allele_support`]): its floor and
/// share decide whether a flank is agreed, and its share alone whether a repeat part is kept.
///
/// [`CandidateSelectionConfig::min_allele_support`]: super::CandidateSelectionConfig::min_allele_support
pub(super) fn flank_and_repeat_candidates(
    observation: &CohortObservation,
    detail: &SsrBundleDetail,
    bar: MinAltReads,
) -> Vec<Vec<u8>> {
    let Some(parts) = WindowParts::of(&observation.alleles[0], detail) else {
        return Vec::new();
    };
    let locus_len = LocusLen::of_region(observation.region);
    let standing = repeats_of_standing_sequences(observation, &parts, bar);
    let mut samples_offering: BTreeMap<Vec<u8>, u32> = BTreeMap::new();
    let mut offered = BTreeSet::new();
    for sample in &observation.per_sample {
        offered.clear();
        offer_for_sample(
            observation,
            sample,
            &parts,
            &standing,
            locus_len,
            bar,
            &mut offered,
        );
        for sequence in std::mem::take(&mut offered) {
            *samples_offering.entry(sequence).or_default() += 1;
        }
    }
    let mut by_support: Vec<(Vec<u8>, u32)> = samples_offering.into_iter().collect();
    // Stable, over a list already in byte order: equal counts keep it.
    by_support.sort_by_key(|&(_, samples)| std::cmp::Reverse(samples));
    by_support
        .into_iter()
        .map(|(sequence, _)| sequence)
        .collect()
}

/// **Where the window's flanks end**: how many bases before the first reference run and after the
/// last one, and the reference's three parts.
struct WindowParts<'a> {
    hull: &'a [u8],
    runs: &'a [ReferenceRun],
    left_len: usize,
    right_len: usize,
    reference_left: &'a [u8],
    reference_repeat: &'a [u8],
    reference_right: &'a [u8],
}

impl<'a> WindowParts<'a> {
    /// `None` for a bundle with no run, or with no window bases on either side.
    fn of(hull: &'a [u8], detail: &'a SsrBundleDetail) -> Option<Self> {
        let first = detail.runs.first()?;
        let last = detail.runs.last()?;
        let left_len = usize::try_from(first.offset()).ok()?;
        let repeat_end = usize::try_from(last.end()).ok()?;
        if repeat_end > hull.len() || left_len > repeat_end {
            return None;
        }
        let right_len = hull.len() - repeat_end;
        if left_len == 0 && right_len == 0 {
            return None;
        }
        Some(Self {
            hull,
            runs: &detail.runs,
            left_len,
            right_len,
            reference_left: &hull[..left_len],
            reference_repeat: &hull[left_len..repeat_end],
            reference_right: &hull[repeat_end..],
        })
    }

    /// A crossing sequence cut into its three parts, or `None` where it is shorter than the two
    /// flanks together.
    fn split<'s>(&self, sequence: &'s [u8]) -> Option<(&'s [u8], &'s [u8], &'s [u8])> {
        if sequence.len() < self.left_len + self.right_len {
            return None;
        }
        let right_start = sequence.len() - self.right_len;
        Some((
            &sequence[..self.left_len],
            &sequence[self.left_len..right_start],
            &sequence[right_start..],
        ))
    }
}

/// **The repeat parts of the sequences that cleared the bar on their own reads** in some sample —
/// two crossing reads and a tenth of that sample's — and the reference's: the repeat lengths
/// selection will admit anyway.
fn repeats_of_standing_sequences<'s>(
    observation: &'s CohortObservation,
    parts: &WindowParts<'_>,
    bar: MinAltReads,
) -> BTreeSet<&'s [u8]> {
    // The reference is always a candidate, so its repeat part always stands.
    let mut standing = BTreeSet::from([
        &observation.alleles[0][parts.left_len..observation.alleles[0].len() - parts.right_len]
    ]);
    for sample in &observation.per_sample {
        let crossing = sample
            .supported
            .iter()
            .fold(0u32, |sum, row| sum.saturating_add(row.support.num_reads));
        let mut reads_of: BTreeMap<usize, u32> = BTreeMap::new();
        for row in &sample.supported {
            let entry = reads_of.entry(row.allele).or_default();
            *entry = entry.saturating_add(row.support.num_reads);
        }
        for (allele, reads) in reads_of {
            if !observation.flank_deletion_of(allele).is_none() || !bar.reached_by(reads, crossing)
            {
                continue;
            }
            if let Some((_, repeat, _)) = parts.split(&observation.alleles[allele]) {
                standing.insert(repeat);
            }
        }
    }
    standing
}

/// One side's flank tally: reads per flank sequence, and the reads that held that flank whole.
#[derive(Default)]
struct FlankTally<'s> {
    reads_of: BTreeMap<&'s [u8], u32>,
    covering: u32,
}

impl<'s> FlankTally<'s> {
    fn add(&mut self, flank: &'s [u8], reads: u32) {
        let entry = self.reads_of.entry(flank).or_default();
        *entry = entry.saturating_add(reads);
        self.covering = self.covering.saturating_add(reads);
    }

    /// **The flank a read's bases over it stand for**: its own where every base is known, else the
    /// one flank without unknown bases — of this tally's, or the reference's — that they agree with
    /// wherever known ([`agrees_where_known`]). `None` where two such flanks agree or none does:
    /// the read is evidence for no flank over another.
    fn known_flank(&self, flank: &'s [u8], reference: &'s [u8]) -> Option<&'s [u8]> {
        if !has_unknown_base(flank) {
            return Some(flank);
        }
        let mut agreeing = self
            .reads_of
            .keys()
            .copied()
            .chain(std::iter::once(reference))
            .filter(|&known| !has_unknown_base(known) && agrees_where_known(flank, known));
        let first = agreeing.next()?;
        agreeing.all(|other| other == first).then_some(first)
    }

    /// The reads by flank, each read with unknown bases counted for the flank it stands for
    /// ([`Self::known_flank`]) and, where it stands for none, under its own bases.
    fn reads_by_known_flank(&self, reference: &'s [u8]) -> BTreeMap<&'s [u8], u32> {
        let mut by_flank: BTreeMap<&'s [u8], u32> = BTreeMap::new();
        for (&flank, &reads) in &self.reads_of {
            let entry = by_flank
                .entry(self.known_flank(flank, reference).unwrap_or(flank))
                .or_default();
            *entry = entry.saturating_add(reads);
        }
        by_flank
    }

    /// The flanks agreed by the bar, or the reference's alone where none is. A flank holding an
    /// unknown base is never agreed: its reads count for the flank they stand for.
    fn agreed(&self, bar: MinAltReads, reference: &'s [u8]) -> Vec<&'s [u8]> {
        let agreed: Vec<&[u8]> = self
            .reads_by_known_flank(reference)
            .into_iter()
            .filter(|&(flank, reads)| {
                !has_unknown_base(flank) && bar.reached_by(reads, self.covering)
            })
            .map(|(flank, _)| flank)
            .collect();
        if agreed.is_empty() {
            vec![reference]
        } else {
            agreed
        }
    }
}

/// **Add a sample's partial reads to the flank tallies**: each read that held one flank and
/// reached past it shows that flank as its first (or last) bases. A read whose sequence may run
/// on past what it showed, and one the window's lengths do not fit, are left out.
fn add_partial_reads<'s>(
    sample: &'s SampleSupport,
    parts: &WindowParts<'_>,
    locus_len: LocusLen,
    left: &mut FlankTally<'s>,
    right: &mut FlankTally<'s>,
) {
    for partial in &sample.partials {
        if partial.sequence_may_run_on_past.is_some() {
            continue;
        }
        let witness = ReadWitness::Partial {
            positions: partial.witnessed_in_locus.clone(),
        };
        let bases = &partial.bases[..];
        match HeldFlank::of_witness(&witness, locus_len, partial.held_flank) {
            Some(HeldFlank::Left) if parts.left_len > 0 && bases.len() >= parts.left_len => {
                left.add(&bases[..parts.left_len], partial.num_reads);
            }
            Some(HeldFlank::Right) if parts.right_len > 0 && bases.len() >= parts.right_len => {
                right.add(&bases[bases.len() - parts.right_len..], partial.num_reads);
            }
            _ => {}
        }
    }
}

/// **Every covering sample's reads by the bases they show over each window flank** — the reads
/// that hold that flank whole, crossing or partial, as the rule above reads them. The
/// hidden-duplication filter scores a window record's flank changes on these reads when it writes
/// them as a record of their own (`run::paralog_filter::flank_changes`): they are the reads a
/// SNP/indel record there would count. `None` for a bundle with no run, or with no window bases
/// on either side. A crossing read whose allele deletes across the window's edge counts in
/// `covering` only.
pub(crate) fn flank_reads_by_sample(
    observation: &CohortObservation,
    detail: &SsrBundleDetail,
) -> Option<Vec<SampleFlankReads>> {
    let parts = WindowParts::of(&observation.alleles[0], detail)?;
    let locus_len = LocusLen::of_region(observation.region);
    // A read with unknown bases over a flank counts for the flank it stands for, where it stands
    // for one (`FlankTally::known_flank`), so a carrier's low-quality bases are not reads of
    // another flank.
    let owned = |tally: FlankTally<'_>, reference: &[u8]| FlankReads {
        reads_by_bases: tally
            .reads_by_known_flank(reference)
            .into_iter()
            .map(|(bases, reads)| (bases.to_vec().into_boxed_slice(), reads))
            .collect(),
        covering: tally.covering,
    };
    Some(
        observation
            .per_sample
            .iter()
            .map(|sample| {
                let mut left = FlankTally::default();
                let mut right = FlankTally::default();
                for row in &sample.supported {
                    let reads = row.support.num_reads;
                    let split = observation
                        .flank_deletion_of(row.allele)
                        .is_none()
                        .then(|| parts.split(&observation.alleles[row.allele]))
                        .flatten();
                    match split {
                        Some((left_flank, _, right_flank)) => {
                            left.add(left_flank, reads);
                            right.add(right_flank, reads);
                        }
                        None => {
                            left.covering = left.covering.saturating_add(reads);
                            right.covering = right.covering.saturating_add(reads);
                        }
                    }
                }
                add_partial_reads(sample, &parts, locus_len, &mut left, &mut right);
                SampleFlankReads {
                    sample: sample.sample,
                    left: owned(left, parts.reference_left),
                    right: owned(right, parts.reference_right),
                }
            })
            .collect(),
    )
}

/// **One sample's reads over each window flank of an STR bundle**, by the bases they show there
/// (`vcf::TractAnnotation::flank_reads`).
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct SampleFlankReads {
    /// The run sample, as the record's columns number them.
    pub sample: usize,
    /// Over the left flank.
    pub left: FlankReads,
    /// Over the right flank.
    pub right: FlankReads,
}

/// Reads over one window flank: how many show each sequence there, and how many held the flank in
/// all (some show it as no sequence: an allele deleting across the window's edge).
#[derive(Clone, PartialEq, Eq, Debug, Default)]
pub struct FlankReads {
    /// Reads by the flank's bases, sorted by the bases.
    pub reads_by_bases: Vec<(Box<[u8]>, u32)>,
    /// Every read that held the flank.
    pub covering: u32,
}

/// One sample's offered sequences, added to `offered`.
fn offer_for_sample<'s>(
    observation: &'s CohortObservation,
    sample: &'s SampleSupport,
    parts: &WindowParts<'s>,
    standing: &BTreeSet<&[u8]>,
    locus_len: LocusLen,
    bar: MinAltReads,
    offered: &mut BTreeSet<Vec<u8>>,
) {
    let mut left = FlankTally::default();
    let mut right = FlankTally::default();
    let mut repeats: BTreeMap<&[u8], u32> = BTreeMap::new();
    // Each crossing sequence's three parts, for finding the carriers of a flank below.
    let mut crossing_parts: Vec<(&[u8], &[u8], &[u8])> = Vec::new();
    let mut crossing = 0u32;

    for row in &sample.supported {
        let reads = row.support.num_reads;
        crossing = crossing.saturating_add(reads);
        let split = observation
            .flank_deletion_of(row.allele)
            .is_none()
            .then(|| parts.split(&observation.alleles[row.allele]))
            .flatten();
        match split {
            Some((left_flank, repeat, right_flank)) => {
                left.add(left_flank, reads);
                right.add(right_flank, reads);
                let entry = repeats.entry(repeat).or_default();
                *entry = entry.saturating_add(reads);
                crossing_parts.push((left_flank, repeat, right_flank));
            }
            // Held both flanks, but shows neither as bases: the denominators only.
            None => {
                left.covering = left.covering.saturating_add(reads);
                right.covering = right.covering.saturating_add(reads);
            }
        }
    }
    add_partial_reads(sample, parts, locus_len, &mut left, &mut right);

    let lefts = left.agreed(bar, parts.reference_left);
    let rights = right.agreed(bar, parts.reference_right);
    let new_left = |flank: &[u8]| flank != parts.reference_left;
    let new_right = |flank: &[u8]| flank != parts.reference_right;
    if !lefts.iter().any(|&f| new_left(f)) && !rights.iter().any(|&f| new_right(f)) {
        return;
    }

    // A repeat part the sample's crossing reads show at the bar, whatever their flanks, or one
    // they show at all that some sequence standing on its own reads carries.
    let kept = |repeat: &[u8]| {
        standing.contains(repeat)
            || repeats
                .get(repeat)
                .is_some_and(|&reads| bar.reached_by(reads, crossing))
    };
    let mut sample_repeats: Vec<&[u8]> = repeats.keys().copied().filter(|&r| kept(r)).collect();
    if sample_repeats.is_empty() {
        sample_repeats.push(parts.reference_repeat);
    }

    for &left_flank in &lefts {
        for &right_flank in &rights {
            if !new_left(left_flank) && !new_right(right_flank) {
                continue;
            }
            // The crossing reads that carry this combination's changed flanks: their repeat parts
            // are the lengths it was seen with. Those that stand are kept; where none stands, all
            // the carriers showed are (each carrier read the change with its own length).
            let carried: BTreeSet<&[u8]> = crossing_parts
                .iter()
                .filter(|&&(l, _, r)| {
                    (!new_left(left_flank)
                        || left.known_flank(l, parts.reference_left) == Some(left_flank))
                        && (!new_right(right_flank)
                            || right.known_flank(r, parts.reference_right) == Some(right_flank))
                })
                .map(|&(_, repeat, _)| repeat)
                .collect();
            let standing_carried: Vec<&[u8]> =
                carried.iter().copied().filter(|&r| kept(r)).collect();
            let paired: Vec<&[u8]> = if !standing_carried.is_empty() {
                standing_carried
            } else {
                // A carrier's own repeat part, where it reads as whole copies of the runs with no
                // base edited inside them: a misread inside a long repeat makes every read's
                // repeat part its own, and is not a length the flank was seen with.
                let edits = |repeat: &[u8]| {
                    parse_into_runs(
                        &[left_flank, repeat, right_flank].concat(),
                        parts.hull,
                        parts.runs,
                    )
                    .edited_bases()
                };
                let flank_edits = edits(parts.reference_repeat);
                let whole_copies: Vec<&[u8]> = carried
                    .into_iter()
                    .filter(|&repeat| edits(repeat) <= flank_edits)
                    .collect();
                if whole_copies.is_empty() {
                    sample_repeats.clone()
                } else {
                    whole_copies
                }
            };
            for repeat in paired {
                offered.insert([left_flank, repeat, right_flank].concat());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::fixtures::*;
    use super::*;
    use crate::cohort_observation::PartialObservation;
    use crate::locus_generation::{LocusKind, WitnessedLocusPositions};
    use crate::region_typing::reference_runs::ReferenceRun;
    use crate::types::{Motif, Position, ReadGroupId};

    const LEFT_ANCHOR: &[u8] = b"GGTCAGTCAGGGTCA";
    const RIGHT_ANCHOR: &[u8] = b"TTCAGTCAGGTTCAG";
    /// The window's flanks: six bases each side of an `A` run.
    const LEFT: &[u8] = b"CGTGCC";
    const RIGHT: &[u8] = b"GTCCAG";
    /// The same left flank with its third base `T>G`, and the right with its first `G>C`.
    const LEFT_SNP: &[u8] = b"CGGGCC";
    const RIGHT_SNP: &[u8] = b"CTCCAG";

    fn window(left: &[u8], a_copies: usize, right: &[u8]) -> Vec<u8> {
        [left, &b"A".repeat(a_copies), right].concat()
    }

    fn bar() -> MinAltReads {
        support_rule_of(2, 0.1)
    }

    /// A one-run bundle over `alleles` (the reference first, an `A10` window), the region as long
    /// as the reference window.
    fn bundle(alleles: &[&[u8]], per_sample: Vec<SampleSupport>) -> CohortObservation {
        let mut observation = locus_of(alleles, per_sample);
        observation.region.end =
            Position(observation.region.start.get() + alleles[0].len() as u64 - 1);
        observation.kind = LocusKind::SsrBundle(detail());
        observation
    }

    fn detail() -> SsrBundleDetail {
        SsrBundleDetail {
            left_flank: Box::from(LEFT_ANCHOR),
            right_flank: Box::from(RIGHT_ANCHOR),
            runs: vec![ReferenceRun::new(6, 10, Motif::new(b"A").unwrap()).unwrap()]
                .into_boxed_slice(),
        }
    }

    /// `num_reads` reads that held `held` and showed `bases`, on the 22-position reference window.
    fn partial(bases: &[u8], held: HeldFlank, num_reads: u32) -> PartialObservation {
        let locus_len = 22u16;
        let reach = (bases.len() as u16).min(locus_len);
        let witnessed = match held {
            HeldFlank::Left => WitnessedLocusPositions::one_run_from_offset_and_length(0, reach),
            HeldFlank::Right => {
                WitnessedLocusPositions::one_run_from_offset_and_length(locus_len - reach, reach)
            }
        }
        .expect("a witness of at least one position");
        PartialObservation {
            misplacement: crate::types::MisplacementSums::NONE,
            witnessed_in_locus: witnessed,
            read_group: ReadGroupId(0),
            bases: Box::from(bases),
            num_reads,
            q_sum: -1.0,
            sequence_may_run_on_past: None,
            held_flank: (reach == locus_len).then_some(held),
            classes: crate::read::read_class::ReadClassSplit::none(),
        }
    }

    /// With one sample offering, every count is one and the offer comes back sorted by bases;
    /// the expectations are written in reading order.
    fn sorted(mut sequences: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
        sequences.sort();
        sequences
    }

    fn offered(observation: &CohortObservation) -> Vec<Vec<u8>> {
        flank_and_repeat_candidates(observation, &detail(), bar())
    }

    /// **The case the rule is for: the SNP's reads stop inside the repeat.** One crossing read,
    /// on the reference; two left-held partial reads carry `T>G`. The flank is agreed (two of
    /// three reads) and paired with the one repeat length the crossing read showed.
    #[test]
    fn partial_reads_agreeing_on_a_flank_offer_it_with_the_crossing_repeat() {
        let reference = window(LEFT, 10, RIGHT);
        let mut sample = sample_showing(0, vec![row(0, 1, -1.0)]);
        let stopped = [LEFT_SNP, &b"AAAA"[..]].concat();
        sample.partials = vec![partial(&stopped, HeldFlank::Left, 2)];
        let observation = bundle(&[&reference], vec![sample]);
        assert_eq!(offered(&observation), vec![window(LEFT_SNP, 10, RIGHT)]);
    }

    /// **The second case: the carriers cross, each with another repeat length.** A heterozygous
    /// `A10`/`A12` with a homozygous flank SNP, at three reads, one of them a stutter `A11`: no
    /// window sequence has two reads, the flank has three. The `A12` stands in another sample, and
    /// the `A10` is the reference's, so both are paired with the flank; the `A11` stands nowhere
    /// and is not.
    #[test]
    fn carriers_with_different_repeat_lengths_offer_the_flank_with_each_standing_length() {
        let reference = window(LEFT, 10, RIGHT);
        let snp_10 = window(LEFT_SNP, 10, RIGHT);
        let snp_12 = window(LEFT_SNP, 12, RIGHT);
        let snp_11 = window(LEFT_SNP, 11, RIGHT);
        let ref_12 = window(LEFT, 12, RIGHT);
        let carrier = sample_showing(0, vec![row(1, 1, -1.0), row(2, 1, -1.0), row(3, 1, -1.0)]);
        let other = sample_showing(1, vec![row(0, 2, -2.0), row(4, 2, -2.0)]);
        let observation = bundle(
            &[&reference, &snp_10, &snp_12, &snp_11, &ref_12],
            vec![carrier.clone(), other],
        );
        assert_eq!(offered(&observation), sorted(vec![snp_10.clone(), snp_12]));
        // Alone, only the reference's length stands.
        let alone = bundle(
            &[&reference, &snp_10, &window(LEFT_SNP, 12, RIGHT), &snp_11],
            vec![carrier],
        );
        assert_eq!(offered(&alone), vec![snp_10]);
    }

    /// **A carrier whose repeat part holds a misread is not a length**: of two crossing carriers,
    /// one an `A12` and one an `A11` with a base misread inside the run, only the `A12` is paired.
    #[test]
    fn a_carrier_with_a_misread_inside_the_repeat_is_not_paired() {
        let reference = window(LEFT, 10, RIGHT);
        let snp_12 = window(LEFT_SNP, 12, RIGHT);
        let misread = [LEFT_SNP, &b"AAAAAGAAAAA"[..], RIGHT].concat();
        let sample = sample_showing(0, vec![row(1, 1, -1.0), row(2, 1, -1.0)]);
        let observation = bundle(&[&reference, &snp_12, &misread], vec![sample]);
        assert_eq!(offered(&observation), vec![snp_12]);
    }

    /// **A heterozygous flank SNP beside a heterozygous repeat is paired with the length its
    /// crossing carrier shows**: the SNP's one crossing read is an `A12`, so the SNP is offered with
    /// the `A12` and not with the reference's `A10`, though both lengths stand in the sample.
    #[test]
    fn a_flank_is_paired_with_the_length_its_carriers_show() {
        let reference = window(LEFT, 10, RIGHT);
        let ref_12 = window(LEFT, 12, RIGHT);
        let snp_12 = window(LEFT_SNP, 12, RIGHT);
        // 4 reads: two reference A10, one reference-flank A12, one SNP A12; one partial SNP read.
        let mut sample = sample_showing(0, vec![row(0, 2, -2.0), row(1, 1, -1.0), row(2, 1, -1.0)]);
        sample.partials = vec![partial(
            &[LEFT_SNP, &b"AAA"[..]].concat(),
            HeldFlank::Left,
            1,
        )];
        let observation = bundle(
            &[&reference, &ref_12, &snp_12.clone()],
            vec![sample.clone()],
        );
        assert_eq!(offered(&observation), vec![snp_12]);
        // With no crossing carrier, the flank goes with every standing length the sample shows.
        let mut no_carrier = sample;
        no_carrier.supported = vec![row(0, 2, -2.0), row(1, 2, -2.0)];
        no_carrier.partials[0].num_reads = 2;
        let observation = bundle(&[&reference, &ref_12], vec![no_carrier]);
        assert_eq!(
            offered(&observation),
            sorted(vec![
                window(LEFT_SNP, 10, RIGHT),
                window(LEFT_SNP, 12, RIGHT)
            ])
        );
    }

    /// **The right flank is read from the right**, from right-held partial reads' last bases, and
    /// the two sides combine: a changed left flank and a changed right flank, each agreed on its
    /// own, offer each alone and both together.
    #[test]
    fn both_flanks_are_read_from_their_own_side_and_combined() {
        let reference = window(LEFT, 10, RIGHT);
        let mut sample = sample_showing(0, vec![row(0, 2, -2.0)]);
        sample.partials = vec![
            partial(&[LEFT_SNP, &b"AAAA"[..]].concat(), HeldFlank::Left, 2),
            partial(&[&b"AAAAA"[..], RIGHT_SNP].concat(), HeldFlank::Right, 2),
        ];
        let observation = bundle(&[&reference], vec![sample]);
        assert_eq!(
            offered(&observation),
            sorted(vec![
                window(LEFT, 10, RIGHT_SNP),
                window(LEFT_SNP, 10, RIGHT),
                window(LEFT_SNP, 10, RIGHT_SNP),
            ])
        );
    }

    /// **The bar is a flank's own**: one read of a changed flank is a misread, and a changed flank
    /// under a tenth of the reads holding it is too, however many reads that is.
    #[test]
    fn a_flank_under_the_bar_offers_nothing() {
        let reference = window(LEFT, 10, RIGHT);
        let snp = window(LEFT_SNP, 10, RIGHT);
        let once = bundle(
            &[&reference, &snp],
            vec![sample_showing(0, vec![row(0, 5, -5.0), row(1, 1, -1.0)])],
        );
        assert!(offered(&once).is_empty());
        let mut deep = sample_showing(0, vec![row(0, 40, -40.0)]);
        deep.partials = vec![partial(
            &[LEFT_SNP, &b"AA"[..]].concat(),
            HeldFlank::Left,
            3,
        )];
        assert!(offered(&bundle(&[&reference], vec![deep])).is_empty());
    }

    /// **A flank read with an unknown base counts for the one flank it agrees with, and is never
    /// offered itself.** `NGGGCC` agrees with the SNP flank only (the reference has `T` at the
    /// third base), so with one read of the SNP flank it makes two and the SNP is offered.
    /// `CGNGCC` agrees with both, so it counts for neither: two reads of it and one of the SNP
    /// offer nothing, and the `N` flank is not offered though two reads show it.
    #[test]
    fn a_flank_with_an_unknown_base_counts_for_the_one_flank_it_agrees_with() {
        let reference = window(LEFT, 10, RIGHT);
        let stopped =
            |flank: &[u8], reads| partial(&[flank, &b"AA"[..]].concat(), HeldFlank::Left, reads);
        let mut lifted = sample_showing(0, vec![row(0, 1, -1.0)]);
        lifted.partials = vec![stopped(LEFT_SNP, 1), stopped(b"NGGGCC", 1)];
        assert_eq!(
            offered(&bundle(&[&reference], vec![lifted.clone()])),
            vec![window(LEFT_SNP, 10, RIGHT)]
        );
        let mut ambiguous = sample_showing(0, vec![row(0, 1, -1.0)]);
        ambiguous.partials = vec![stopped(LEFT_SNP, 1), stopped(b"CGNGCC", 2)];
        assert!(offered(&bundle(&[&reference], vec![ambiguous])).is_empty());

        // The hidden-duplication filter's tallies fold the same way.
        let reads = flank_reads_by_sample(&bundle(&[&reference], vec![lifted]), &detail())
            .expect("a bundle with window flanks");
        assert_eq!(
            reads[0].left.reads_by_bases,
            vec![(Box::from(LEFT_SNP), 2), (Box::from(LEFT), 1)]
        );
        assert_eq!(reads[0].left.covering, 3);
    }

    /// **Samples are read apart**: two samples with one partial carrier each do not agree on a
    /// flank between them.
    #[test]
    fn a_flank_is_agreed_within_one_sample() {
        let reference = window(LEFT, 10, RIGHT);
        let one_carrier = |sample| {
            let mut support = sample_showing(sample, vec![row(0, 1, -1.0)]);
            support.partials = vec![partial(
                &[LEFT_SNP, &b"AA"[..]].concat(),
                HeldFlank::Left,
                1,
            )];
            support
        };
        let observation = bundle(&[&reference], vec![one_carrier(0), one_carrier(1)]);
        assert!(offered(&observation).is_empty());
    }

    /// **No crossing read**: the flank is paired with the reference's repeat.
    #[test]
    fn with_no_crossing_read_the_reference_repeat_stands_in() {
        let reference = window(LEFT, 10, RIGHT);
        let mut sample = sample_showing(0, Vec::new());
        sample.partials = vec![partial(
            &[LEFT_SNP, &b"AAA"[..]].concat(),
            HeldFlank::Left,
            2,
        )];
        let observation = bundle(&[&reference], vec![sample]);
        assert_eq!(offered(&observation), vec![window(LEFT_SNP, 10, RIGHT)]);
    }

    /// **At depth a stutter length under a tenth of the crossing reads is not paired**, while
    /// both true lengths are.
    #[test]
    fn repeat_parts_under_a_tenth_of_the_crossing_reads_are_not_paired() {
        let reference = window(LEFT, 10, RIGHT);
        let snp_10 = window(LEFT_SNP, 10, RIGHT);
        let snp_12 = window(LEFT_SNP, 12, RIGHT);
        let snp_9 = window(LEFT_SNP, 9, RIGHT);
        // 30 crossing reads: 14 and 14 of the two lengths, 2 of a stutter length (under 3).
        let sample = sample_showing(
            0,
            vec![row(1, 14, -14.0), row(2, 14, -14.0), row(3, 2, -2.0)],
        );
        let observation = bundle(&[&reference, &snp_10, &snp_12, &snp_9], vec![sample]);
        assert_eq!(offered(&observation), sorted(vec![snp_10, snp_12]));
    }

    /// **The answer does not depend on the order samples arrive in.**
    #[test]
    fn the_offer_is_the_same_whatever_the_sample_order() {
        let reference = window(LEFT, 10, RIGHT);
        let left_carrier = {
            let mut support = sample_showing(0, vec![row(0, 1, -1.0)]);
            support.partials = vec![partial(
                &[LEFT_SNP, &b"AA"[..]].concat(),
                HeldFlank::Left,
                2,
            )];
            support
        };
        let right_carrier = {
            let mut support = sample_showing(1, vec![row(0, 1, -1.0)]);
            support.partials = vec![partial(
                &[&b"AA"[..], RIGHT_SNP].concat(),
                HeldFlank::Right,
                2,
            )];
            support
        };
        let forward = bundle(
            &[&reference],
            vec![left_carrier.clone(), right_carrier.clone()],
        );
        let backward = bundle(&[&reference], vec![right_carrier, left_carrier]);
        assert_eq!(offered(&forward), offered(&backward));
        assert_eq!(offered(&forward).len(), 2);
    }

    /// **The offer is ordered by how many samples make it**, bases breaking ties: the right-flank
    /// SNP, offered by two samples, goes before the left-flank one offered by one, although its
    /// bases (`CGT…`) sort after the left's (`CGG…`). Until 2026-12-05 the order was the bases'
    /// alone, so the last room under the cap went to whichever spelling sorted first.
    #[test]
    fn the_offer_is_ordered_by_the_samples_that_make_it() {
        let reference = window(LEFT, 10, RIGHT);
        let carrier = |sample, bases: Vec<u8>, held| {
            let mut support = sample_showing(sample, vec![row(0, 1, -1.0)]);
            support.partials = vec![partial(&bases, held, 2)];
            support
        };
        let left = |sample| carrier(sample, [LEFT_SNP, &b"AA"[..]].concat(), HeldFlank::Left);
        let right = |sample| carrier(sample, [&b"AA"[..], RIGHT_SNP].concat(), HeldFlank::Right);
        let observation = bundle(&[&reference], vec![left(0), right(1), right(2)]);
        assert_eq!(
            offered(&observation),
            vec![window(LEFT, 10, RIGHT_SNP), window(LEFT_SNP, 10, RIGHT)]
        );
        // With room for one offered sequence, the better-supported one is admitted.
        use crate::calling::allele_candidates::SelectionScratch;
        use crate::calling::allele_candidates::ssr::select_ssr_bundle;
        let selected =
            select_ssr_bundle(&observation, &ssr_config(2), &mut SelectionScratch::new());
        let admitted: Vec<Vec<u8>> = selected
            .selection
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect();
        assert_eq!(admitted, vec![reference, window(LEFT, 10, RIGHT_SNP)]);
    }

    /// **An offered sequence holding an unknown base is not admitted**, as no other candidate
    /// holding one is (`SelectionGround::can_score`): two crossing reads show the left-flank SNP
    /// with the same sequencer `N` inside the repeat, so that repeat part stands and the pairing
    /// is offered, but it is a read's spelling, not a haplotype's.
    #[test]
    fn an_offered_sequence_with_an_unknown_base_is_not_admitted() {
        use crate::calling::allele_candidates::SelectionScratch;
        use crate::calling::allele_candidates::ssr::select_ssr_bundle;
        let reference = window(LEFT, 10, RIGHT);
        let with_n = [LEFT_SNP, &b"AAAANAAAAA"[..], RIGHT].concat();
        let sample = sample_showing(0, vec![row(0, 1, -1.0), row(1, 2, -2.0)]);
        let observation = bundle(&[&reference, &with_n], vec![sample]);
        assert!(
            offered(&observation).contains(&with_n),
            "the premise: the N spelling is offered"
        );
        let selected =
            select_ssr_bundle(&observation, &ssr_config(32), &mut SelectionScratch::new());
        assert!(
            selected
                .selection
                .alleles()
                .iter()
                .all(|allele| !allele.contains(&b'N')),
            "admitted {:?}",
            selected.selection.alleles()
        );
    }

    fn ssr_config(max_alleles: u16) -> crate::calling::allele_candidates::ssr::SsrSelectionConfig {
        let mut config = crate::calling::allele_candidates::ssr::SsrSelectionConfig::at_ploidy(
            crate::types::Ploidy::try_new(2).unwrap(),
        );
        config.shared.max_candidate_alleles =
            crate::calling::allele_candidates::MaxCandidateAlleles::new(max_alleles).unwrap();
        config
    }

    /// **Selection admits an offered sequence the table lacked**, appended to the table: the
    /// remapping covers the longer table, and the merge's own allele keeps its index.
    #[test]
    fn selection_admits_an_offered_sequence_the_table_lacked() {
        use crate::calling::allele_candidates::SelectionScratch;
        use crate::calling::allele_candidates::ssr::select_ssr_bundle;
        let reference = window(LEFT, 10, RIGHT);
        let mut sample = sample_showing(0, vec![row(0, 1, -1.0)]);
        sample.partials = vec![partial(
            &[LEFT_SNP, &b"AAAA"[..]].concat(),
            HeldFlank::Left,
            2,
        )];
        let observation = bundle(&[&reference], vec![sample]);
        let selected =
            select_ssr_bundle(&observation, &ssr_config(32), &mut SelectionScratch::new());
        let admitted: Vec<Vec<u8>> = selected
            .selection
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect();
        assert_eq!(admitted, vec![reference, window(LEFT_SNP, 10, RIGHT)]);
        assert_eq!(selected.selection.remap().table_len(), 2);
        assert_eq!(selected.parses.len(), 2);
        assert_eq!(
            selected.selection.verdict(),
            crate::calling::allele_candidates::SelectionVerdict::Selected
        );
    }

    /// **Selection admits an offered sequence already in the table**, though no two of its reads
    /// showed it, and adds nothing to the table.
    #[test]
    fn selection_admits_an_offered_sequence_already_in_the_table() {
        use crate::calling::allele_candidates::SelectionScratch;
        use crate::calling::allele_candidates::ssr::select_ssr_bundle;
        let reference = window(LEFT, 10, RIGHT);
        let snp_10 = window(LEFT_SNP, 10, RIGHT);
        let snp_12 = window(LEFT_SNP, 12, RIGHT);
        let sample = sample_showing(0, vec![row(1, 1, -1.0), row(2, 1, -1.0)]);
        let observation = bundle(&[&reference, &snp_10, &snp_12], vec![sample]);
        let selected =
            select_ssr_bundle(&observation, &ssr_config(32), &mut SelectionScratch::new());
        let admitted: Vec<Vec<u8>> = selected
            .selection
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect();
        // The `A12` stands nowhere, so only the reference's length is paired with the flank.
        assert_eq!(admitted, vec![reference, snp_10]);
        assert_eq!(selected.selection.remap().table_len(), 3);
    }

    /// **An offered sequence takes only the room the cap leaves**: with one alternative allowed
    /// and one that cleared the bar, the offer is not admitted and the locus is not truncated.
    #[test]
    fn an_offered_sequence_never_takes_a_place_the_bar_earned() {
        use crate::calling::allele_candidates::SelectionScratch;
        use crate::calling::allele_candidates::ssr::select_ssr_bundle;
        let reference = window(LEFT, 10, RIGHT);
        let longer = window(LEFT, 12, RIGHT);
        let mut sample = sample_showing(0, vec![row(0, 3, -3.0), row(1, 3, -3.0)]);
        sample.partials = vec![partial(
            &[LEFT_SNP, &b"AAAA"[..]].concat(),
            HeldFlank::Left,
            3,
        )];
        let observation = bundle(&[&reference, &longer], vec![sample]);
        let capped = select_ssr_bundle(&observation, &ssr_config(2), &mut SelectionScratch::new());
        let admitted: Vec<Vec<u8>> = capped
            .selection
            .alleles()
            .iter()
            .map(<[u8]>::to_vec)
            .collect();
        assert_eq!(admitted, vec![reference.clone(), longer.clone()]);
        assert_eq!(
            capped.selection.verdict(),
            crate::calling::allele_candidates::SelectionVerdict::Selected
        );
        let roomy = select_ssr_bundle(&observation, &ssr_config(32), &mut SelectionScratch::new());
        assert_eq!(
            roomy.selection.alleles().len(),
            4,
            "the SNP with each of the two lengths"
        );
    }
}
