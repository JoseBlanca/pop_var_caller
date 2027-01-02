//! The SNP/indel closed form — how probable one sample's reads are at an ordinary site,
//! given each candidate genotype.
//!
//! Spec §3 in code. This file starts with the one piece the formula needs before it can be
//! written: **where a wrong read's probability goes.**

use super::MAX_PLOIDY_COPIES;
#[cfg(test)]
use crate::calling::GenotypeIdx;
use crate::calling::{CandidateAlleles, GenotypeTableView};
use crate::cohort_observation::{LocusBorder, PartialObservation};
use crate::float;
use crate::locus_generation::{LocusKind, LocusLen, WitnessedLocusPositions};
pub(crate) use crate::locus_generation::{
    carrier_sequence_ends_with, carrier_sequence_starts_with,
};
use crate::types::{AlleleId, LogProb};

/// How many bases a misread could have gone to — **three, and it is a physical fact rather
/// than a tuning choice**: three bases to go wrong into, one to come back to.
///
/// Named because it is kept in sync with two other places — spec §3.5 and the parameter
/// pre-pass's own noise model — and because **it is what the table stores and the row divides
/// by**, `m` in the specification's own terms.
///
/// **The table held `log m` until 2026-08-24 and no longer does.** The logarithm was chosen
/// with a stated argument: spec §3.3's closed form takes no logarithm inside its loop, so a
/// table of `m` would have put one there. **The contamination mixture made that argument
/// false** — spec §3.6's mixture
/// is evaluated in probability space and takes one logarithm per term by specification (§8), so
/// the loop has one either way, and what it needs there is `m`. Storing the logarithm then cost
/// an `exp` on every error-side term to undo, and left the log form with no consumer at all.
/// So the table yields `3` and `1`, and *divisor* is the right word again: the row divides.
/// (Since 2026-10-21 it stores [`WrongReadCharge`] cells, which yield the divisor and whether
/// the scale applies.)
pub const ERROR_SPREAD_BASES: f64 = 3.0;

/// What a wrong read's charge is divided by where the model has nothing to say — **one, because
/// the error mass is left unspread**, which is the conservative direction and favours the
/// reference.
pub const NO_ERROR_SPREAD: f64 = 1.0;

/// **How a read the genotype cannot explain is charged**, at one `(genotype, observed allele)`
/// pair — one cell of the table [`fill_wrong_read_charges`] fills.
///
/// Two questions decide the charge and both are answered by the allele pair, never by the read:
/// what the charge is divided by (`m`, spec §3.5) and whether the read group's calibration
/// scale applies (spec §3.5's 2026-10-21 amendment). They are one value rather than two
/// tables so that they cannot be filled from different loci or read at different strides.
///
/// **Why the scale skips an indel.** The scale is the parameter pre-pass's fitted error rate
/// over the reads' mean minted error (spec §3.2), and that rate is learned almost wholly from
/// substitutions, so it says nothing about indel errors in either direction. On HG002 at 300× a
/// read shows an indel the sample does not carry 0.4 to 13 times in 10,000 on the SNP/indel
/// path's ground (no repeat up to a 5-copy dinucleotide), while a fitted scale of 6 to 14 lifts
/// the charge to 30 to 95 in 10,000 and a fitted run misses the indels whose reads it explains
/// away. So an indel error is charged the read's own minted error, whatever the scale — below
/// one as well as above, where the charge is the `--defaults` one either way.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum WrongReadCharge {
    /// The observation differs from **every** carried allele by a substitution at exactly one
    /// position: the scaled error, spread over [`ERROR_SPREAD_BASES`].
    OneSubstitutionAway,
    /// The observation differs from **every** carried allele by exactly one insertion or
    /// deletion: the read's minted error, **unscaled** and unspread.
    OneIndelAway,
    /// Anything else — several substitutions, an insertion with a substitution, or carried
    /// alleles that differ from the observation in different ways: the scaled error, unspread.
    /// The default, so a cell nothing wrote takes main's conservative charge.
    #[default]
    OtherwiseDifferent,
}

impl WrongReadCharge {
    /// `m`: what the charge is divided by.
    #[must_use]
    pub fn divisor(self) -> f64 {
        match self {
            Self::OneSubstitutionAway => ERROR_SPREAD_BASES,
            Self::OneIndelAway | Self::OtherwiseDifferent => NO_ERROR_SPREAD,
        }
    }

    /// Whether the read group's calibration scale multiplies the charge.
    #[must_use]
    pub fn is_scaled(self) -> bool {
        !matches!(self, Self::OneIndelAway)
    }
}

/// **How a wrong read is charged, per `(genotype, observed allele)`** — `m(a, g)`, how many
/// things a wrong read could have shown given what the genotype carries (spec §3.5), and
/// whether the read group's calibration scale applies (spec §3.5, amended 2026-10-21). Each
/// cell is a [`WrongReadCharge`].
///
/// [`WrongReadCharge::OneSubstitutionAway`] — divided by [`ERROR_SPREAD_BASES`] — where the
/// observation differs from **every** allele the genotype carries by a substitution at exactly
/// one position; [`WrongReadCharge::OneIndelAway`] — unscaled, undivided — where it differs from
/// every carried allele by exactly one insertion or deletion; [`WrongReadCharge::OtherwiseDifferent`]
/// — scaled, divided by [`NO_ERROR_SPREAD`] — otherwise. In spec §3.5's own terms `m` is `3` and
/// `1`, and [`WrongReadCharge::divisor`] gives exactly those: the row's inner loop divides by `m`
/// inside the logarithm spec §3.6's mixture takes, so a table of logarithms would have to be
/// undone to be used.
///
/// # Why a spread at all
///
/// A read the genotype cannot produce is wrong. **But wrong how?** If the individual carries
/// `A` at this base and the read shows `C`, the chance of *that particular* misread is not the
/// chance of any misread — there were three bases it could have gone to. Dividing the error
/// mass by three is the physical fact, and it is what the parameter pre-pass's own noise model
/// already assumes: *three bases to go wrong into, one to come back to*.
///
/// **The size is `log 3` per wrongly-explained read — 1.10 nats, 4.8 Phred — and it does not
/// cancel**, because how many reads a genotype calls wrong varies by genotype. Dividing by
/// three makes a wrong read *less* probable, so calling a read wrong costs more, and the
/// divisor therefore **favours the heterozygote**.
///
/// The three vendored callers disagree about this and so do the two halves of production:
/// GATK divides by three, freebayes and production's SNP path divide by nothing, and
/// production's own STR substitution term divides by three.
///
/// # Why `1.0` everywhere else, and why *every* allele
///
/// The second case covers insertions, deletions and multi-position differences, where there is
/// **no finite set of things a wrong read could have shown** and any divisor would be invented.
/// Leaving the mass unspread is the conservative choice, and conservative here means favouring
/// the reference — the direction a caller should err in when its model runs out.
///
/// **"Every allele the genotype carries", not "some":** a read one substitution from one of a
/// heterozygote's alleles and an insertion away from the other has no clean three-way spread
/// either, so it takes the conservative divisor. That is what makes `m` a property of the
/// `(allele, genotype)` pair rather than of the allele pair alone.
///
/// # Why it is computed once per locus
///
/// **`m` is a property of the allele pair and not of the read**, so it costs nothing per read:
/// the table is filled once per locus over the projected sequences the merge already unified,
/// and the row function reads it. That unification is by exact byte match, which is sound only
/// because indels were left-aligned upstream — the same reason two samples showing one deletion
/// land on one allele.
///
/// # The layout
///
/// `out` is `genotype_count × allele_count`, **row-major by genotype** — the same shape and the
/// same order as [`GenotypeTableView::genotype_allele_counts`], so a reader holding one row of
/// counts holds the matching row of spreads at the same offset. [`WrongReadChargeTable`] is
/// the one way to read it, and it carries the stride so no caller has to supply one.
///
/// # Panics
///
/// **In release as well as debug**, on three caller bugs (spec §8): an `out` whose length is
/// not exactly `genotype_count × allele_count`; a genotype table whose allele count disagrees
/// with the candidate table's, which is a table built for a different locus and would divide
/// the wrong reads by three with nothing saying so; and a locus that is not
/// [`LocusKind::Generic`], whose substitution term is a different rate on a different model
/// (spec §4.3).
///
/// **The length check is an equality and not "at least enough", which matters twice over.** A
/// longer buffer leaves its tail unwritten, so every genotype past the first reads a slot the
/// fill never touched — a real number and a wrong one. And it is what makes
/// [`WrongReadChargeTable`]'s own bound meaningful: a longer table admits a genotype index that
/// should have been out of range.
pub fn fill_wrong_read_charges(
    alleles: &CandidateAlleles,
    genotypes: &GenotypeTableView<'_>,
    out: &mut [WrongReadCharge],
) {
    // **A repeat tract has no business here.** Its substitution term is a different rate on a
    // different model (spec §4.3), and this spread describes neither — so a table filled for
    // one would be a number with no meaning quietly reaching the wrong row builder.
    assert!(
        matches!(alleles.kind(), LocusKind::Generic),
        "the error spread is the SNP/indel path's; this locus is {:?}",
        alleles.kind()
    );
    let allele_count = alleles.len();
    assert_eq!(
        allele_count,
        genotypes.allele_count(),
        "the genotype table is built over {} alleles and the candidate table holds {}, so one \
         of them belongs to a different locus",
        genotypes.allele_count(),
        allele_count
    );
    assert_eq!(
        out.len(),
        genotypes.genotype_count() * allele_count,
        "the wrong-read charge table needs one entry per (genotype, allele) — {} genotypes × {} alleles \
         = {}, not {}",
        genotypes.genotype_count(),
        allele_count,
        genotypes.genotype_count() * allele_count,
        out.len()
    );

    // How two alleles differ is a property of the allele pair, so it is answered once here and
    // looked up below rather than recomputed for every genotype that carries the allele.
    let mut difference = vec![WrongReadCharge::OtherwiseDifferent; allele_count * allele_count];
    for (left, left_bases) in alleles.iter().enumerate() {
        for (right, right_bases) in alleles.iter().enumerate() {
            difference[left * allele_count + right] =
                if differ_by_one_substitution(left_bases, right_bases) {
                    WrongReadCharge::OneSubstitutionAway
                } else if differ_by_one_indel(left_bases, right_bases) {
                    WrongReadCharge::OneIndelAway
                } else {
                    WrongReadCharge::OtherwiseDifferent
                };
        }
    }

    let counts = genotypes.genotype_allele_counts();
    for genotype in 0..genotypes.genotype_count() {
        let carried_copies = &counts[genotype * allele_count..(genotype + 1) * allele_count];
        for observed_allele in 0..allele_count {
            // **Every carried allele must differ the same way, or the cell is `Otherwise`.** An
            // allele the genotype carries is `OtherwiseDifferent` from itself — it differs at
            // zero positions and by no indel — so a carried observation lands there without a
            // special case, and its cell is never read anyway: the genotype explains it.
            let mut carried_differences = carried_copies
                .iter()
                .enumerate()
                .filter(|&(_, &copies)| copies > 0)
                .map(|(carried_allele, _)| {
                    difference[observed_allele * allele_count + carried_allele]
                });
            let first = carried_differences
                .next()
                .unwrap_or(WrongReadCharge::OtherwiseDifferent);
            out[genotype * allele_count + observed_allele] =
                if carried_differences.all(|other| other == first) {
                    first
                } else {
                    WrongReadCharge::OtherwiseDifferent
                };
        }
    }
}

/// A filled wrong-read charge table, with the stride it was filled at.
///
/// **The stride travels with the buffer rather than being handed in at each lookup, and that
/// is the whole reason this type exists.** An accessor taking `(values, allele_count, genotype,
/// allele)` cannot check that `allele_count` is the stride the buffer was actually filled at —
/// so reading a three-allele table at a stride of two returns a real spread from the wrong
/// row, on half the lookups, with nothing to panic about. Measured on one three-allele diploid
/// locus: six of twelve lookups silently disagree.
///
/// That is exactly the failure this step exists to prevent — `log 3` in the wrong direction and
/// nothing crashes — so the fix is structural rather than another assertion. The crate argues
/// the same case against itself twice already: [`CandidateAlleles::bases_of`] returns an
/// `Option` because indexing "would hand back a real but wrong allele without complaint", and
/// `GenotypeIdx` carries the same warning about rows meaning different genotypes at different
/// shapes.
///
/// [`CandidateAlleles::bases_of`]: super::super::CandidateAlleles::bases_of
#[derive(Copy, Clone, Debug)]
pub struct WrongReadChargeTable<'a> {
    values: &'a [WrongReadCharge],
    allele_count: usize,
}

impl<'a> WrongReadChargeTable<'a> {
    /// Wrap a buffer [`fill_wrong_read_charges`] filled, against the genotype table it was
    /// filled for.
    ///
    /// **The genotype view is the argument rather than a bare stride**, so the two dimensions
    /// come from the same place the fill got them and cannot be supplied separately.
    ///
    /// # Panics
    ///
    /// **In release as well as debug**, on a buffer whose length is not
    /// `genotype_count × allele_count` — the same check the fill makes, repeated here because a
    /// caller can wrap any slice.
    #[must_use]
    pub fn over(values: &'a [WrongReadCharge], genotypes: &GenotypeTableView<'_>) -> Self {
        assert_eq!(
            values.len(),
            genotypes.genotype_count() * genotypes.allele_count(),
            "an wrong-read charge table for {} genotypes over {} alleles holds {} entries, not {}",
            genotypes.genotype_count(),
            genotypes.allele_count(),
            genotypes.genotype_count() * genotypes.allele_count(),
            values.len()
        );
        Self {
            values,
            allele_count: genotypes.allele_count(),
        }
    }

    #[cfg(test)]
    /// One genotype's whole row of cells — one entry per allele, in allele order.
    ///
    /// **The shape the row function wants**, because its inner loop already holds the matching
    /// row of copy counts as a slice and walks the two together.
    ///
    /// `None` where this table holds no such genotype, for the reason [`GenotypeIdx`] gives:
    /// row 4 of a triallelic diploid table and row 4 of a tetraploid one are different
    /// genotypes, so an index from another shape must not quietly resolve.
    #[must_use]
    pub fn charges_for(&self, genotype: GenotypeIdx) -> Option<&'a [WrongReadCharge]> {
        let start = (genotype.get() as usize).checked_mul(self.allele_count)?;
        self.values.get(start..start + self.allele_count)
    }

    #[cfg(test)]
    /// How a wrong read is charged at one `(genotype, allele)` pair.
    ///
    /// # Panics
    ///
    /// **In release as well as debug**, on a pair this table does not hold — a genotype from
    /// another shape, or an allele id minted at another locus, which is exactly the case
    /// [`AlleleId`]'s own documentation says is caught when the table is read.
    #[must_use]
    pub fn at(&self, genotype: GenotypeIdx, allele: AlleleId) -> WrongReadCharge {
        let allele = usize::from(allele.get());
        assert!(
            allele < self.allele_count,
            "allele {allele} is past the {} this locus is called over",
            self.allele_count
        );
        let row = self.charges_for(genotype).unwrap_or_else(|| {
            panic!(
                "genotype {} is past the {} this table was filled for",
                genotype.get(),
                self.values.len() / self.allele_count
            )
        });
        row[allele]
    }

    /// One allele's column of cells — its entry for every genotype, in genotype order.
    ///
    /// **Test-only**: the row reads a genotype's cells through [`Self::charges_for`]. Walking a
    /// column checks the allele once and then strides; calling `at` per genotype would put a
    /// bounds check, a `checked_mul` and a formatting closure in each step.
    ///
    /// # Panics
    ///
    /// **In release as well as debug**, on an allele this locus is not called over.
    #[cfg(test)]
    pub fn charges_of(&self, allele: AlleleId) -> impl Iterator<Item = WrongReadCharge> + use<'a> {
        let allele = usize::from(allele.get());
        assert!(
            allele < self.allele_count,
            "allele {allele} is past the {} this locus is called over",
            self.allele_count
        );
        self.values[allele..]
            .iter()
            .step_by(self.allele_count)
            .copied()
    }

    /// How many alleles the locus is called over — the table's stride.
    #[must_use]
    pub fn allele_count(&self) -> usize {
        self.allele_count
    }

    /// How many genotypes the table was filled for — the number of rows behind the stride.
    ///
    /// **The row needs this to refuse a table from another ploidy**, and could not ask for it
    /// until now. A row walks a column by striding, and a column shorter than the genotype
    /// count does not fail: it `zip`s short, so the genotypes past the table's end keep
    /// whatever they were seeded with and the row comes back a plausible length. Measured on a
    /// tetraploid handed a diploid's table, the last genotype scored `0.0` against its own
    /// `−0.863` — and it was the winning genotype in the truncated row.
    #[must_use]
    pub fn genotype_count(&self) -> usize {
        self.values.len() / self.allele_count
    }

    /// The charge for a read showing `observed` under genotype row `genotype`.
    fn cell(&self, genotype: usize, observed: usize) -> WrongReadCharge {
        self.values[genotype * self.allele_count + observed]
    }
}

/// **The largest error a read is charged** — the point at which a read becomes uninformative.
/// At an error of one half, `1 − ε` is no smaller than the charge any other allele's copy gives
/// the read, so a read can never argue *against* the allele it shows; uncapped, reads minted at
/// `ε ≈ 0.84` on BAQ-lowered qualities beside indels called genotypes carrying none of their
/// allele (found 2026-10-31).
pub const MAX_CHARGED_ERROR: f64 = 0.5;

/// Whether two projected allele sequences differ by a substitution at exactly one position.
///
/// **Different lengths are never a substitution, and the early return is what says so.** An
/// insertion or a deletion changes how many bases there are, and no count of differing
/// positions describes it — which is the whole of why those get the conservative divisor.
/// Without that return the comparison below would `zip`, which **truncates to the shorter
/// sequence**, so `ACGT` against `ATG` would come back as one differing position and be called
/// a substitution. (It would not go wrong on a prefix or a suffix, where truncation leaves zero
/// differences — which is why a fixture built only from those cannot see the check disappear.)
///
/// Two identical sequences differ at zero positions, which is not exactly one, so an allele is
/// never one substitution from itself.
fn differ_by_one_substitution(left: &[u8], right: &[u8]) -> bool {
    if left.len() != right.len() {
        return false;
    }
    let mut differing = 0usize;
    for (a, b) in left.iter().zip(right) {
        if a != b {
            differing += 1;
            if differing > 1 {
                return false;
            }
        }
    }
    differing == 1
}

/// Whether two projected allele sequences differ by exactly one insertion or deletion: one
/// contiguous run of bases present in the longer and absent from the shorter, with everything
/// before and after it identical.
///
/// **Measured by the longest common prefix and the longest common suffix**, the suffix limited
/// to what the prefix left of the shorter sequence: the two are one indel apart exactly when
/// together they cover the whole of the shorter one. Inside a repeat the run can sit at several
/// places — `ACCG` against `ACCCG` — and the prefix simply takes the right-most of them; where it
/// sits does not change the answer.
///
/// Equal lengths are never one indel apart, so an allele is not one indel from itself, and a
/// substitution beside an indel (`ACGT` against `AGGTT`) is not one indel.
fn differ_by_one_indel(left: &[u8], right: &[u8]) -> bool {
    if left.len() == right.len() {
        return false;
    }
    let shorter = left.len().min(right.len());
    let prefix = left.iter().zip(right).take_while(|(a, b)| a == b).count();
    let suffix = left
        .iter()
        .rev()
        .zip(right.iter().rev())
        .take(shorter - prefix)
        .take_while(|(a, b)| a == b)
        .count();
    prefix + suffix == shorter
}

/// Whether an allele could have produced a read that saw only part of the locus — spec §5.3's
/// compatibility rule.
///
/// # What a partial read can and cannot say
///
/// **An allele is the whole locus, as a sample carrying it has it** — not the reference with
/// gaps punched in. So a read from a carrier shows a stretch of that carrier's own sequence,
/// and comparing the read's bases against the allele's bases is comparing like with like. What
/// is *not* like with like is the witness: it counts **locus positions**, while the bases are
/// **read content**, and the two differ by whatever indel the read carried over the stretch
/// (`PartialObservation`'s bases). So the witness may never be used to index the bases.
///
/// What it may be used for is the one thing it settles: **which end of the allele the read is
/// anchored to.** A read flush to the locus's left border showed the start of its carrier's
/// sequence, so its bases are a **prefix** of that carrier's sequence; one flush to the right
/// border, a **suffix**. `WitnessedLocusPositions`' two predicates are documented as exactly
/// these constraints, and this is their consumer.
///
/// # A carrier's sequence does not stop at the border
///
/// **After the allele comes the reference beyond the locus**, because every allele replaces the
/// same reference span and leaves what follows alone. So a read flush left is a prefix of the
/// allele *followed by* `beside.after`, and one flush right a suffix of `beside.before`
/// *followed by* the allele. The flank is consulted only when the read showed more bases than the
/// allele has; while they fit inside it, this is the comparison against the allele alone.
///
/// **This is what a deletion's own reads need** (spec §5.3, corrected 2026-10-03). A deletion's
/// allele is usually its one anchor base. A read from its carrier ending a few bases past the
/// anchor is aligned straight across by the mapper, so it arrives as a partial showing the anchor
/// and then the reference *beyond* the deletion. Compared against `C` alone, `CTTA` matches
/// nothing and read as evidence for the reference: on GIAB HG002 at 300× that called homozygous
/// deletions heterozygous at GQ 99. Against `C` followed by the flank it matches, as it should.
///
/// **A flank shorter than the read needs makes the allele incompatible**, which is right at a
/// contig's end — a carrier's read cannot run past it — and is why the caller must read as much as
/// the locus's partials need (`run::records::reference_beside_locus`). Passing
/// [`ReferenceBesideLocus::NONE`] is the comparison against the allele alone.
///
/// # The rule, and why the cases are the cases
///
/// **A partial constrains an allele only when every base it showed belongs to a run anchored at
/// a border.** That is the whole rule, and the four shapes below are what satisfy it rather than
/// a list to remember:
///
/// - **One run, flush left** — every base is in it, and it is anchored left: a **prefix** of the
///   allele followed by the reference after the locus.
/// - **One run, flush right** — a **suffix** of the reference before the locus followed by the
///   allele.
/// - **One run, flush both** — the read witnessed every position, so it showed its carrier's
///   whole sequence: **equality**.
/// - **Two runs, flush both** — the bases divide into a prefix and a suffix which between them
///   account for every base. **Where they divide is not known**, since the hole swallowed however
///   many the read did not show, so the test is that *some* division works
///   ([`splits_into_a_prefix_and_a_suffix`]).
///
/// **Everything else is vacuous, not merely weak**, and this is the part the first version of
/// the partial-read rule shipped wrong and its review caught. Any other shape leaves at least one
/// run anchored to neither border — and the bases in that run are unconstrained, so they can absorb
/// any disagreement. A three-run witness flush at both borders is satisfied by taking its prefix
/// and its suffix to be empty; a two-run witness flush at one border, the same. Testing such a
/// witness as though its bases were one contiguous stretch does not weaken the verdict, it
/// **inverts** it: measured on a six-position locus, the allele agreeing with the read at every
/// position it actually saw was charged 14 nats and the allele disagreeing was charged nothing. So
/// *compatible with everything* is the arithmetic these shapes genuinely imply.
///
/// # Why an unplaceable read says nothing rather than matching anywhere
///
/// A read whose bases cannot be placed could be matched against the allele by content — does its
/// sequence occur anywhere inside? — and that is *sound* in one direction only: a carrier's
/// read does occur in its carrier's sequence, but so may a few bases in an allele the read
/// never came from, and short reads in repetitive sequence make that ordinary rather than rare.
/// **Counting it compatible with everything costs the information we cannot justify claiming
/// and invents none**: the observation then contributes the same amount to every genotype and
/// cancels, which is spec §5.3's own account of what a read that saw little should do.
///
/// # Panics
///
/// **In release as well as debug**, on a locus of no positions — a locus is at least its
/// reference base, and a zero length would make every witness flush right.
#[must_use]
pub fn allele_is_compatible_with_partial(
    witnessed_in_locus: &WitnessedLocusPositions,
    bases: &[u8],
    allele: &[u8],
    beside: ReferenceBesideLocus<'_>,
    locus_len: LocusLen,
) -> bool {
    assert!(
        locus_len.get() > 0,
        "a locus covers at least one reference position"
    );
    match (
        witnessed_in_locus.runs().len(),
        witnessed_in_locus.is_flush_left(),
        witnessed_in_locus.is_flush_right(locus_len),
    ) {
        // Saw every position, so it showed its carrier's whole sequence.
        (1, true, true) => allele == bases,
        (1, true, false) => carrier_sequence_starts_with(allele, beside.after, bases),
        (1, false, true) => carrier_sequence_ends_with(beside.before, allele, bases),
        (2, true, true) => splits_into_a_prefix_and_a_suffix(bases, allele),
        // Some run is anchored to neither border, so the bases it holds are unconstrained and
        // absorb any disagreement: the test is vacuous rather than merely weak. See above.
        _ => true,
    }
}

/// **Whether a carrier of `allele` could have shown what one partial row of the merge shows** —
/// [`allele_is_compatible_with_partial`], read off the row, and honouring the row's
/// [`sequence_may_run_on_past`](crate::cohort_observation::PartialObservation::sequence_may_run_on_past).
///
/// A row marked to run on past a border covers the whole locus, but is compared as a read flush to
/// that border alone is: the allele and then the reference past the locus must start with its
/// bases (`Right`), or the reference before the locus and then the allele must end with them
/// (`Left`). Its witness would make it a read that crossed both borders, compared against the
/// allele alone, and the mark exists because these reads did not (spec §5.3).
#[must_use]
pub fn partial_row_fits_allele(
    partial: &PartialObservation,
    allele: &[u8],
    beside: ReferenceBesideLocus<'_>,
    locus_len: LocusLen,
) -> bool {
    match partial.sequence_may_run_on_past {
        Some(LocusBorder::Right) => {
            carrier_sequence_starts_with(allele, beside.after, &partial.bases)
        }
        Some(LocusBorder::Left) => {
            carrier_sequence_ends_with(beside.before, allele, &partial.bases)
        }
        None => allele_is_compatible_with_partial(
            &partial.witnessed_in_locus,
            &partial.bases,
            allele,
            beside,
            locus_len,
        ),
    }
}

/// **The reference on either side of an ordinary locus** — what a carrier's sequence continues
/// into past the locus's borders, and so what a read that ran out inside the locus may have shown
/// after the allele (spec §5.3).
///
/// `before` ends at the base just before the locus's first position; `after` starts at the base
/// just after its last. **Each holds only as much as the locus's partial reads need**, which is
/// usually nothing: a flank is read only where some partial showed more bases than the shortest
/// allele has, and a contig's end clamps it.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct ReferenceBesideLocus<'a> {
    /// The reference ending just before the locus's first position.
    pub before: &'a [u8],
    /// The reference starting just after the locus's last position.
    pub after: &'a [u8],
}

impl ReferenceBesideLocus<'_> {
    /// No flank at all: every partial is compared against the allele alone, which is the right
    /// comparison for every read whose bases fit inside the allele it is tested against.
    pub const NONE: ReferenceBesideLocus<'static> = ReferenceBesideLocus {
        before: &[],
        after: &[],
    };
}

/// Whether `bases` can be cut in two so that the allele starts with the first part and ends
/// with the second — the test for a read that reached both borders with a hole in between.
///
/// **Where the cut falls is exactly what is unknown.** The read's bases are what it showed
/// across every run of its witness, and the hole swallowed an unknown number of them, so the
/// question is whether *any* cut is consistent rather than whether a particular one is.
///
/// It is answered without trying every cut: take how far the allele agrees with the bases from
/// the left, and how far from the right. A consistent cut exists exactly when those two
/// agreements between them cover the whole of the bases — and the allele is long enough to hold
/// them without the two halves overlapping, since a read cannot have shown more bases than its
/// carrier's sequence has.
fn splits_into_a_prefix_and_a_suffix(bases: &[u8], allele: &[u8]) -> bool {
    if allele.len() < bases.len() {
        return false;
    }
    let bases_agreeing_from_the_left = bases
        .iter()
        .zip(allele)
        .take_while(|(base, allele_base)| base == allele_base)
        .count();
    let bases_agreeing_from_the_right = bases
        .iter()
        .rev()
        .zip(allele.iter().rev())
        .take_while(|(base, allele_base)| base == allele_base)
        .count();
    bases_agreeing_from_the_left + bases_agreeing_from_the_right >= bases.len()
}

#[cfg(test)]
/// One sample's whole `Lg` row at an ordinary site — one log-probability per candidate
/// genotype: spec §3.6's contamination mixture, which is spec §3.3 wherever nothing is
/// contaminated.
///
/// **Test-only, and it scores without the locus's flanks.** The calling loop builds the row in
/// two calls, [`fill_generic_emissions`] with the reference beside the locus and then
/// [`assemble_genotype_log_likelihood_row`]; this wrapper makes the same two calls with
/// [`ReferenceBesideLocus::NONE`]. A partial read longer than an allele can be compatible
/// with a carrier's sequence when the flank is known and incompatible here, so a test that
/// scores a partial read through this wrapper checks a stricter comparison than the caller
/// runs.
///
/// ```text
/// log Lg(g)  =   Σ  n_o · log[ (1 − c_{r(o)}) · own(o | g)  +  c_{r(o)} · q(o) ]
///                o
///
///             +  q_sum_other                                       ← the pooled leftover
/// ```
///
/// **A read came from one of the genotype's `P` copies, each equally likely**, so `own(o | g)` is
/// the average over the copies of what one copy gives the read: `1 − ε` for a copy of the allele
/// the read shows, and the allele pair's error charge for a copy of any other allele —
/// `ε/m(o, b)`, `ε` scaled by the read group's calibration, except where the two alleles are one
/// indel apart ([`WrongReadCharge::OneIndelAway`], spec §3.5 amended 2026-10-21), where it is the
/// unscaled minted error:
///
/// ```text
/// own(o | g)  =  Σ  (k_b / P) · e(o | b),     e(o | o) = 1 − ε,   e(o | b) = ε_b / m(o, b)
///                b
/// ```
///
/// **`ε` is capped at [`MAX_CHARGED_ERROR`], one half** (spec §3.3, amended 2026-10-31). Below
/// the cap `1 − ε` is at least every error charge, so carrying a copy of the read's own allele
/// never lowers a genotype's score; at the cap the read says nothing. Without it a read whose
/// minted error was near one — a base at Phred 0 to 2, or the silenced half of an overlapping
/// pair — argued *against* the allele it showed, and uncapped scaling could lift the charge
/// above one and the row's values above zero. Beside `own` sits the
/// chance the read is not this individual's at all: `c` of this read group's reads came from
/// somebody else, and `q(o)` is how often that somebody else shows the allele this observation
/// shows. `q_sum_other` is the same number in every row so it cancels when the caller
/// normalises, and it is kept because the data likelihood also feeds emission and QUAL, where an
/// absolute value is compared between loci.
///
/// # There is no `c == 0` branch, and that is a decision rather than an omission
///
/// With a `ContaminationMixture` of none the mixture is `1 · own(o | g) + 0`, which is
/// `own(o | g)` bit for bit, and the row computes spec §3.3. It does not compute it *bitwise*:
/// §3.3 charges a wrong read `q_sum + n·(log scale − log m)` in log space (no `log scale` for an
/// indel error) where this takes one
/// logarithm of `ε̄/m` in probability space, and `ε̄` is `exp(q_sum/n)` by construction — so the
/// two forms differ by an `exp`/`log` round trip, a few units in the last place.
/// `tests::the_mixture_at_no_contamination_is_the_plain_formula` measures it across the sweep.
/// **Production does keep such a branch and can afford to**: its own two forms differ
/// algebraically, by an extra `(1 − ε)` factor and an allele-count divisor, so it has a real
/// discontinuity to jump rather than a rounding one (spec §3.6).
///
/// # One logarithm per term, and what it costs
///
/// Spec §8 puts exactly one logarithm on each `(observation, genotype)` pair. What one copy of
/// each allele gives the observation is computed once per observation into an `alleles`-long
/// array, and each genotype then sums its carried copies' entries — at most `ploidy` non-zero
/// terms — before its one logarithm.
///
/// # What pooling costs, with its size
///
/// **`1 − ε` and the cap use the geometric mean of the observation's errors**, the one average
/// `q_sum` carries (spec §1.4), where the exact terms need each read's own `ε`. For reads of
/// one quality the two are the same and pooling changes nothing. For reads of mixed quality the
/// geometric mean is far below the arithmetic one — Phred 93 and Phred 1 alternating fold to
/// `2 × 10⁻⁵` while half the reads sit at 0.79 — so the fold scores such a pool very nearly as
/// the formula before the amendment did, and it sits up to 0.69 nats a read from the reads
/// scored singly (spec §2.3 as amended 2026-10-31). **Pooled, the amendment acts where most of a
/// pool's reads are poor.**
///
/// # What contamination costs the aggregation contract, with its size
///
/// Once `c` is above zero the logarithm sits outside a sum, so the reads pooled into one
/// observation can no longer each carry their own error probability and the geometric mean is
/// substituted for them (spec §1.4). Spec §3.6 measures it: on 20 reads none of which the
/// genotype explains, half at Phred 30 and half at Phred 20, at `c = 0.03` with the contaminant
/// carrying that allele at 1 in 1,000, **0.14 nats — six-tenths of a Phred**. It is zero at
/// `c = 0`, it grows with `c`, and it grows with the contaminant's own frequency for the allele:
/// 1.13 nats at 1 in 100 and 1.89 at 1 in 2. **So it is small where a contaminant allele is rare
/// and not where it is common**, and the aggregation identity spec §12 test 9 pins is a property
/// of the uncontaminated row.
///
/// # Reads that saw only part of the locus
///
/// They are scored beside the complete observations, by spec §5.3's compatibility rule:
/// **an allele could have produced a partial read when the read's bases are a prefix of the
/// allele followed by the reference after the locus (the read reached the locus's left border)
/// or a suffix of the reference before it followed by the allele (the right)**, since an allele
/// is the whole locus as a carrier has it and a read from a carrier shows the start or the end of
/// that carrier's sequence. **This convenience row passes no flank**
/// ([`ReferenceBesideLocus::NONE`]), so a partial longer than an allele is compared against the
/// allele alone; the calling loop fills through [`fill_generic_emissions`] with the locus's
/// flanks. A partial is scored as a complete read is, averaged over the genotype's copies: a
/// compatible copy gives it `1 − ε`, any other copy `ε` **with no spread**, because a read
/// disagreeing over several positions has no finite set of wrong outcomes to divide by — `ε`
/// capped at [`MAX_CHARGED_ERROR`] here too. [`allele_is_compatible_with_partial`] carries the rule and what it declines to
/// decide; the verdicts are cached in the caller's
/// [`GenericRowScratch`](crate::calling::likelihood::GenericRowScratch), once per
/// `(partial, allele)` rather than once per genotype.
///
/// # What is not here
///
/// **No multinomial coefficient** — production carries one and this does not (spec §3.4), which
/// is a genotype-changing decision the plan measures rather than asserts. **No producer for
/// `q(o)` here**: the frequencies are filled by the caller, once per locus and once per sample
/// (`fill_batch_allele_copies` and `fill_contaminant_allele_frequencies`).
///
/// # Panics
///
/// **In release as well as debug**, on a caller bug (spec §8): an `out` whose length is not the
/// genotype count, a read group with no calibration or no contamination fraction, an observation
/// naming an allele the locus is not called over, a mixture holding a frequency per allele for a
/// different locus's allele table, or a candidate table whose allele count is not the genotype
/// table's. Production holds the analogous assertion in release because a scratch array too
/// short for the allele count would otherwise be indexed out of bounds silently.
///
/// [`GenericSampleEvidence::partials`]: super::GenericSampleEvidence::partials
pub fn genotype_log_likelihood_row(
    evidence: &super::GenericSampleEvidence<'_>,
    alleles: &CandidateAlleles,
    genotypes: &GenotypeTableView<'_>,
    read_groups: super::ReadGroupParameters<'_>,
    wrong_read_charges: WrongReadChargeTable<'_>,
    scratch: &mut super::GenericRowScratch,
    out: &mut [LogProb],
) {
    fill_generic_emissions(
        evidence,
        alleles,
        ReferenceBesideLocus::NONE,
        read_groups.calibrations(),
        scratch,
    );
    assemble_genotype_log_likelihood_row(
        evidence,
        genotypes,
        read_groups,
        wrong_read_charges,
        scratch,
        out,
    );
}

/// **The frequency-free half of one sample's row** — what spec §6.1 calls the emission, one
/// value per `(observation, candidate allele)`, computed **once per locus** and read by every
/// pass of the frequency loop.
///
/// # Why this is a function of its own
///
/// With contamination on, the row is no longer a constant across the loop: `q(o)`, the
/// contaminating population's frequency for the allele an observation shows, is the locus's own
/// number and moves with every pass (spec §3.6, corrected 2026-08-24). **What does not move is
/// everything answering how one copy of one allele produced one observed sequence**, and that is
/// what this fills:
///
/// - **per observation**, the charged error `ε̄` — the geometric mean of its reads' own error
///   probabilities, scaled by the read group's calibration. It reads no frequency;
/// - **per complete observation**, the same geometric mean **without** the scale — what an
///   indel error is charged (spec §3.5, amended 2026-10-21);
/// - **per `(partial read, candidate)`**, whether that allele could have produced that read.
///   This is the byte comparison, and it is the reason the split is worth making: without a
///   cache surviving the loop it is redone at every pass.
///
/// So this half stays `candidates × Σ_s (observations in sample s)` however many passes a locus
/// takes, and what a pass costs is [`assemble_genotype_log_likelihood_row`] — one multiply and
/// one add inside a logarithm the row was taking anyway (spec §6.1).
///
/// **Which of the two halves is the larger depends on the evidence**, and on this path it is
/// often the assembly: at a diploid locus over `A` alleles the assembly walks `genotypes`, which
/// grows as `C(A + 1, 2)`, while this walks `A`. What is genuinely expensive here is the byte
/// comparison per `(partial read, candidate)` — and on the repeat-tract path, an alignment per
/// `(observation, candidate)`, which is what spec §6.1 calls *the expensive part*. **The split's
/// point on this path is the count rather than the clock**: it is what keeps the emission
/// evaluations from growing with the pass count.
///
/// **It takes the calibration and not [`super::ReadGroupParameters`]**, which is the whole point
/// stated in the signature: a fill that could reach the mixture could read a frequency, and then
/// caching it across passes would be wrong.
///
/// # Panics
///
/// **In release as well as debug** (spec §8), on an observation naming an allele the locus is
/// not called over, and on a read group the run supplied no calibration for.
pub fn fill_generic_emissions(
    evidence: &super::GenericSampleEvidence<'_>,
    alleles: &CandidateAlleles,
    beside: ReferenceBesideLocus<'_>,
    calibration: super::ReadGroupCalibrations<'_>,
    scratch: &mut super::GenericRowScratch,
) {
    let allele_count = alleles.len();
    scratch.prepare_emissions(
        evidence.supported.len(),
        evidence.partials.len(),
        allele_count,
    );

    for (at, observation) in evidence.supported.iter().enumerate() {
        assert!(
            usize::from(observation.allele.get()) < allele_count,
            "an observation names allele {}, past the {allele_count} this locus is called over",
            observation.allele.get()
        );
        let read_group = calibration.of(observation.read_group);
        scratch.set_supported_charged_error(
            at,
            read_group.charged_error(observation.q_sum, observation.num_reads),
        );
        scratch.set_supported_minted_error(
            at,
            read_group.minted_error(observation.q_sum, observation.num_reads),
        );
    }
    scratch.fill_mismapped_shares(evidence.supported);

    if evidence.partials.is_empty() {
        return;
    }
    // The locus's own length in reference positions — what decides whether a witness reached a
    // border, and the only thing the witness is used for.
    let locus_len = LocusLen::from_positions(alleles.reference().len() as u64);
    for (partial_at, partial) in evidence.partials.iter().enumerate() {
        // A partial the genotype cannot explain is charged with **no spread**: `m = 1`, which
        // is what [`NO_ERROR_SPREAD`] is, so this is the same quantity the observation walk
        // charges an unexplained read and carries the same name.
        scratch.set_partial_charged_error(
            partial_at,
            calibration
                .of(partial.read_group)
                .charged_error(partial.q_sum, partial.num_reads)
                / NO_ERROR_SPREAD,
        );
        for (allele_at, allele_bases) in alleles.iter().enumerate() {
            scratch.set_compatible(
                partial_at,
                AlleleId(allele_at as u16),
                partial_row_fits_allele(partial, allele_bases, beside, locus_len),
            );
        }
    }
}

/// **The per-genotype half of one sample's row** — spec §3.6's mixture, assembled from the
/// emissions [`fill_generic_emissions`] cached, into one log-probability per candidate genotype.
///
/// **This is the half that runs again when the frequencies move.** Every quantity it reads
/// beyond the cache is either frozen for the run — the contamination fraction — or a property of
/// the locus's current frequency estimate: `q(o)`. An uncontaminated run's `q(o)` is not read at
/// all, so its row is the same value at every pass and the driver assembles it once.
///
/// The formula, the two approximations inside it and what contamination costs the aggregation
/// contract are all `genotype_log_likelihood_row`'s, which is this and the fill together.
///
/// # Panics
///
/// **In release as well as debug** (spec §8), for `genotype_log_likelihood_row`'s reasons, and
/// additionally on a cache prepared for a different locus's allele count or for a different
/// sample's observations — the two are what makes a fill and an assembly that were not paired a
/// stop rather than a wrong genotype.
pub fn assemble_genotype_log_likelihood_row(
    evidence: &super::GenericSampleEvidence<'_>,
    genotypes: &GenotypeTableView<'_>,
    read_groups: super::ReadGroupParameters<'_>,
    wrong_read_charges: WrongReadChargeTable<'_>,
    scratch: &super::GenericRowScratch,
    out: &mut [LogProb],
) {
    let divergence = match read_groups
        .read_stray()
        .and_then(crate::calling::read_stray::ReadStrayParameters::site_divergence)
    {
        Some(divergence) => divergence,
        _ => {
            return assemble_row_with(
                evidence,
                genotypes,
                read_groups,
                wrong_read_charges,
                scratch,
                Elsewhere::Uniform,
                out,
            );
        }
    };
    // **The reads placed here from elsewhere share the other copy's base** (`read_stray.md` §3.1,
    // amended 2026-12-14): with chance 1 − δ it is the reference and every such read shows it,
    // with δ a variant. The two rows are mixed per genotype.
    assemble_row_with(
        evidence,
        genotypes,
        read_groups,
        wrong_read_charges,
        scratch,
        Elsewhere::ShowsReference,
        out,
    );
    let mut variant = vec![LogProb(0.0); out.len()];
    assemble_row_with(
        evidence,
        genotypes,
        read_groups,
        wrong_read_charges,
        scratch,
        Elsewhere::ShowsVariant,
        &mut variant,
    );
    let (ln_same, ln_differs) = (float::ln(1.0 - divergence), float::ln(divergence));
    for (slot, other) in out.iter_mut().zip(&variant) {
        let a = ln_same + slot.0;
        let b = ln_differs + other.0;
        let top = a.max(b);
        slot.0 = if top == f64::NEG_INFINITY {
            top
        } else {
            top + float::ln(float::exp(a - top) + float::exp(b - top))
        };
    }
}

/// **The least chance a read is scored as placed here**, 1 in 10³⁰⁰. Under the other-copy mixture
/// a read placed elsewhere shows exactly the other copy's base, so a read with no chance of being
/// placed here is impossible in one of the two rows: reads of both alleles in one sample made every
/// genotype −∞ in both, and the sample's row said nothing (review 2026-12-20, finding 13). A chance
/// of 0 needs a table entry of 1, which a file may hold and the fit never writes (it caps at 0.9),
/// or a read at MAPQ 0, which the default MAPQ floor of 20 keeps out; no default run reaches this
/// floor, so it moves no default output.
const LEAST_CHANCE_PLACED_HERE: f64 = 1e-300;

/// What reads placed here from elsewhere show, under the read-stray model (`read_stray.md` §3.1).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Elsewhere {
    /// `u = 1` for every allele: the row without the read-stray model, or with the site mixture
    /// switched off.
    Uniform,
    /// The other copy carries the reference here: such a read shows the reference.
    ShowsReference,
    /// The other copy carries a variant here: such a read shows a variant.
    ShowsVariant,
}

impl Elsewhere {
    /// What a misplaced read showing `allele` scores; `uniform` is the as-built value.
    fn shows(self, allele_is_reference: bool, uniform: f64) -> f64 {
        match self {
            Self::Uniform => uniform,
            Self::ShowsReference => f64::from(u8::from(allele_is_reference)),
            Self::ShowsVariant => f64::from(u8::from(!allele_is_reference)),
        }
    }
}

/// What a foreign read showing the reference (or a variant) scores: `1 − q` (or `q`), or `uniform`
/// where `q` is `None`.
fn foreign_shows(q: Option<f64>, allele_is_reference: bool, uniform: f64) -> f64 {
    match q {
        None => uniform,
        Some(q) if allele_is_reference => 1.0 - q,
        Some(q) => q,
    }
}

#[allow(clippy::too_many_arguments)]
fn assemble_row_with(
    evidence: &super::GenericSampleEvidence<'_>,
    genotypes: &GenotypeTableView<'_>,
    read_groups: super::ReadGroupParameters<'_>,
    wrong_read_charges: WrongReadChargeTable<'_>,
    scratch: &super::GenericRowScratch,
    elsewhere: Elsewhere,
    out: &mut [LogProb],
) {
    let contamination = read_groups.contamination();
    let genotype_count = genotypes.genotype_count();
    let allele_count = genotypes.allele_count();
    assert_eq!(
        out.len(),
        genotype_count,
        "a row holds one entry per candidate genotype — {genotype_count}, not {}",
        out.len()
    );
    // **The cache is checked against this locus and this sample**, because an assembly reading
    // a cache filled for another is the failure the split introduces and nothing else catches:
    // every emission it reads is a real number from the wrong row.
    assert_eq!(
        scratch.allele_count(),
        allele_count,
        "the emission cache was filled over {} alleles and this locus is called over \
         {allele_count}, so the fill and this assembly are for different loci",
        scratch.allele_count()
    );
    assert_eq!(
        (scratch.supported_count(), scratch.partial_count()),
        (evidence.supported.len(), evidence.partials.len()),
        "the emission cache holds {} complete observations and {} partials, and this sample \
         showed {} and {}; the fill and this assembly are for different samples",
        scratch.supported_count(),
        scratch.partial_count(),
        evidence.supported.len(),
        evidence.partials.len()
    );
    assert_eq!(
        wrong_read_charges.allele_count(),
        allele_count,
        "the wrong-read charge table is for {} alleles and this genotype table for {allele_count}, so \
         one of them belongs to a different locus",
        wrong_read_charges.allele_count()
    );
    // **The genotype count as well as the stride**, because the inner loop walks a column by
    // striding and `zip` stops at the shorter of the two: a table filled at another ploidy
    // truncates the walk silently, leaving the genotypes past its end holding whatever seeded
    // them. Measured on a tetraploid handed a diploid's table, the last genotype came back
    // `0.0` against its own `−0.863`, and won. (Found in review; the check was missing
    // when the stride check beside it was added.)
    assert_eq!(
        wrong_read_charges.genotype_count(),
        genotype_count,
        "the wrong-read charge table was filled for {} genotypes and this row is over \
         {genotype_count}, so one of them belongs to a different ploidy",
        wrong_read_charges.genotype_count()
    );
    // **Both halves of the mixture are checked against what they index, and both are checked
    // here rather than per observation** — which is what makes `contaminant_frequency_of` and
    // `fraction_of` unable to panic in a run: an allele or a read group an observation names
    // is already known to be one the mixture covers. Lazily, the read-group half would surface
    // only at whichever locus first reached past the end, or never (found in review).
    assert!(
        contamination.is_absent() || contamination.allele_count() == allele_count,
        "the mixture holds a contaminant frequency for {} alleles and this locus is called over \
         {allele_count}, so one of them belongs to a different locus",
        contamination.allele_count()
    );

    // **The pooled leftover seeds every genotype**, which is what makes it cancel: it is the
    // same number in every row. An empty evidence row therefore leaves the row at zero without
    // a branch, because `empty()` carries a zero leftover — the prior decides, which is the
    // right answer rather than a special case (spec §3.3).
    for slot in out.iter_mut() {
        *slot = LogProb(evidence.unmatched_q_sum);
    }

    // `k / P` for every copy count a genotype can carry — the probability a read came from a
    // copy carrying this observation's allele. `k = 0` is never read — that is the error side —
    // and is filled with a value that would be visible if it ever were.
    let copies_of_the_genome = usize::from(genotypes.ploidy().get());
    // A property of the ploidy alone, and shared with the STR row so the two cannot disagree
    // about what `k / P` is.
    let copy_share = super::copy_shares(genotypes.ploidy());

    let counts = genotypes.genotype_allele_counts();
    // **Each allele's homozygote row**, which is where the charge for one allele pair lives: a
    // genotype carrying only `b` charges a read showing `o` exactly as one copy of `b` does.
    let homozygote_of: Vec<usize> = (0..allele_count)
        .map(|allele| {
            (0..genotype_count)
                .find(|&genotype| {
                    counts[genotype * allele_count + allele] as usize == copies_of_the_genome
                })
                .expect("every allele has its homozygote in the genotype table")
        })
        .collect();
    // What one copy of each allele gives this observation, refilled per observation.
    let mut per_copy = vec![0.0_f64; allele_count];
    for (at, observation) in evidence.supported.iter().enumerate() {
        let allele = usize::from(observation.allele.get());
        assert!(
            allele < allele_count,
            "an observation names allele {allele}, past the {allele_count} this locus is called \
             over"
        );
        // Hoisted out of the genotype loop: every one of these is a property of the observation
        // and of the read group it came from, not of the genotype being scored.
        let contamination_fraction = contamination.fraction_of(observation.read_group);
        let from_this_individual = 1.0 - contamination_fraction;
        // The whole of the mixture's second half for this observation: `c · q(o)` does not
        // depend on the genotype at all, because what the contaminant would have shown is a
        // property of the allele and of the batch, never of what this sample carries.
        // **The read group decides whose frequency this is, not only how much of it.** The
        // batching says which samples ran beside this library, and the contaminant is drawn
        // from those (spec §3.6). Under the default batching every read group reads the same
        // row and this is the cohort frequency.
        let from_somebody_else_carrying_this_allele = contamination_fraction
            * contamination.contaminant_frequency_of(observation.read_group, observation.allele);
        // **Capped at the point where a read stops carrying information** — see
        // [`MAX_CHARGED_ERROR`]. `ε` comes from the cache: it reads no frequency.
        let charged_error = scratch
            .charged_error_of_supported(at)
            .min(MAX_CHARGED_ERROR);
        // **The chance these reads were placed here from elsewhere**, judged against the
        // sample's other reads at this locus (fix A, `mapping_contrast`). Such a read shows what
        // it shows whatever the genotype, so its term is a constant `m` beside the mixture; at
        // `m = 0`, nearly every observation, the expression is the old one bit for bit.
        //
        // **Under the read-stray model, off where the read group's table is fitted**: the table
        // measured what a read of each MAPQ class does, so the contrast would count the same
        // MAPQ a second time (`read_stray.md` §7, §10 Q1).
        let stray = read_groups.read_stray();
        let contrast_elsewhere =
            if stray.is_some_and(|tables| tables.table_fitted(observation.read_group)) {
                0.0
            } else {
                scratch.mismapped_share_of_supported(at)
            };
        let contrast_here = 1.0 - contrast_elsewhere;
        // **And each read's own chance of having come from elsewhere**, from its differences
        // against its columns (`read::misplacement`), pooled in three groups (spec §2.3). Each
        // group is scored at its geometric mean of `1 − m`. A read from elsewhere shows
        // `u(o)` whatever the genotype ([`read_from_elsewhere_shows`]).
        //
        // **Under the read-stray model the groups are per read class**, each with the aligner's
        // share `ln(1 − a_k)` added to the unseen copy's `ln(1 − d)` the psp pooled
        // (`read_stray.md` §3.1): `ln(1 − m) = ln(1 − a) + ln(1 − d)`.
        let groups: ReadGroupsOfAnObservation = match stray {
            None => read_weight_groups(observation).into_iter().collect(),
            Some(tables) => read_stray_groups(
                tables,
                observation.read_group,
                evidence.classes_of(observation),
                (
                    observation.num_reads,
                    observation.mapq_sum,
                    observation.misplacement,
                ),
            ),
        };
        // **And the foreign share `s`, chosen per read group** (`read_stray.md` §5.1, amended
        // 2026-12-17): the floor's `s` where the read group has one, and then its contamination
        // `c`, if any, is not read; otherwise `c`, which is zero for a read group the
        // contamination fit did not measure. A foreign read shows `u` whatever the genotype, and
        // no read counts in both slots.
        let foreign_share = stray.and_then(|tables| tables.foreign_share(observation.read_group));
        let shown_from_elsewhere = read_from_elsewhere_shows(observation.allele);
        let is_reference = observation.allele.get() == 0;
        let misplaced_shows = elsewhere.shows(is_reference, shown_from_elsewhere);
        let foreign_shown = foreign_shows(
            stray.and_then(
                crate::calling::read_stray::ReadStrayParameters::foreign_variant_frequency,
            ),
            is_reference,
            shown_from_elsewhere,
        );
        // The same, unscaled — what an indel error is charged (spec §3.5, amended 2026-10-21).
        let minted_error = scratch.minted_error_of_supported(at).min(MAX_CHARGED_ERROR);

        let placed_groups = chance_placed_here(groups);

        // **What one copy of each allele gives this read.** A copy of the read's own allele
        // produced it correctly, `1 − ε`; a copy of another allele produced it by an error,
        // charged as that allele pair's homozygote charges it — spread over the bases it could
        // have shown, and unscaled when only an indel could have made it.
        for (carried, value) in per_copy.iter_mut().enumerate() {
            *value = if carried == allele {
                1.0 - charged_error
            } else {
                let charge = wrong_read_charges.cell(homozygote_of[carried], allele);
                let error = if charge.is_scaled() {
                    charged_error
                } else {
                    minted_error
                };
                error / charge.divisor()
            };
        }

        // **A genotype's chance of the read is the average over its copies** — the read came
        // from one copy, each equally likely.
        for (genotype, slot) in out.iter_mut().enumerate() {
            let carried = &counts[genotype * allele_count..(genotype + 1) * allele_count];
            let own: f64 = carried
                .iter()
                .zip(&per_copy)
                .filter(|&(&copies, _)| copies > 0)
                .map(|(&copies, &value)| copy_share[copies as usize] * value)
                .sum();
            let this_sample = match foreign_share {
                None => from_this_individual * own + from_somebody_else_carrying_this_allele,
                Some(share) => (1.0 - share) * own + share * foreign_shown,
            };
            for &(group_reads, placed) in &placed_groups {
                if group_reads == 0 {
                    continue;
                }
                slot.0 += f64::from(group_reads)
                    * float::ln(
                        contrast_here * (placed * this_sample + (1.0 - placed) * misplaced_shows)
                            + contrast_elsewhere,
                    );
            }
        }
    }

    score_partials(evidence, genotypes, read_groups, scratch, elsewhere, out);

    // **Every row value is the logarithm of a probability, so none may be above zero** — up to
    // rounding. Positive values were how the 2026-10-31 likelihood defect showed itself, in
    // `--explain-loci` output, before anything else noticed; a soak build stops on the first.
    debug_assert!(
        out.iter()
            .all(|value| value.0 <= super::ROW_ROUNDING_ALLOWANCE),
        "a genotype log-likelihood is above zero, which no probability can be: {out:?}"
    );
}

/// **Whether the per-read weight is in force** — `PVC_READ_WEIGHT=off` scores every read as
/// belonging here (`m = 0`), so the term can be measured against its absence in one build. An
/// experiment's switch, not an interface.
fn read_weight_in_force() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| !std::env::var("PVC_READ_WEIGHT").is_ok_and(|v| v == "off" || v == "0"))
}

/// What a read placed here from elsewhere shows, `u(o)` in spec §2.1: **1 for every allele** — the
/// read's own allele fully explained, as the mapping-quality contrast takes it
/// ([`super::mapping_contrast`]) — unless `PVC_READ_WEIGHT_U=reference` asks for the reference
/// copy's view, `1 − X` for the reference allele and `X/3` for any other, `X` the misplacement
/// model's divergence (3 in 100). An experiment's switch; spec §2.1 as amended 2026-12-11 says
/// why the default is 1.
fn read_from_elsewhere_shows(allele: AlleleId) -> f64 {
    static REFERENCE_VIEW: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    let reference_view = *REFERENCE_VIEW
        .get_or_init(|| std::env::var("PVC_READ_WEIGHT_U").is_ok_and(|v| v == "reference"));
    if !reference_view {
        return 1.0;
    }
    let divergence = crate::read::misplacement::DEFAULT_MODEL.divergence;
    if allele.get() == 0 {
        1.0 - divergence
    } else {
        divergence / 3.0
    }
}

/// [`read_from_elsewhere_shows`] for a partial read: under the reference copy's view, `1 − X`
/// where the reference allele is compatible with what the read showed and `X/3` where it is not;
/// 1 otherwise.
fn partial_from_elsewhere_shows(partial_at: usize, scratch: &super::GenericRowScratch) -> f64 {
    if read_from_elsewhere_shows(AlleleId(1)) == 1.0 {
        return 1.0;
    }
    let reference = AlleleId(0);
    read_from_elsewhere_shows(if scratch.is_compatible(partial_at, reference) {
        reference
    } else {
        AlleleId(1)
    })
}

/// An observation's reads in the three groups its misplacement sums keep, each as
/// `(reads, mean ln(1 − m))` ([`MisplacementSums::groups`](crate::types::MisplacementSums::groups));
/// one group of every read at `m = 0` when the weight is switched off.
fn read_weight_groups(observation: &super::GenericObservation) -> [(u32, f64); 3] {
    if read_weight_in_force() {
        observation.misplacement.groups(observation.num_reads)
    } else {
        [(0, 0.0), (0, 0.0), (observation.num_reads, 0.0)]
    }
}

/// An observation's reads as `(reads, ln(1 − m))` groups: three under principled's model, up to
/// three per read class under the read-stray model. Inline for the common case of one class.
type ReadGroupsOfAnObservation = smallvec::SmallVec<[(u32, f64); 3]>;

/// **Each group's chance of having been placed here, `1 − m`, from its logarithm** — taken once
/// for an observation, because no genotype changes it, and floored at
/// [`LEAST_CHANCE_PLACED_HERE`]. The pairs come back as `(reads, chance)` where they went in as
/// `(reads, ln chance)`, in the same buffer.
fn chance_placed_here(mut groups: ReadGroupsOfAnObservation) -> ReadGroupsOfAnObservation {
    for (_, placed) in &mut groups {
        *placed = float::exp(*placed).max(LEAST_CHANCE_PLACED_HERE);
    }
    groups
}

/// **An observation's reads under the read-stray model** (`read_stray.md` §3.1): for each read
/// class in `classes`, its reads in the misplacement sums' three groups, each at
/// `ln(1 − d) + ln(1 − a_k)` — `d` the unseen copy's chance the psp pooled, `a_k` the class's
/// entry in the read group's table or the aligner's stated chance at the class's mean MAPQ.
///
/// Where the observation carries no classes (built without a merge row, in tests), `whole` — its
/// reads, MAPQ sum and misplacement sums — stands in as one class at its mean MAPQ.
fn read_stray_groups(
    tables: &crate::calling::read_stray::ReadStrayParameters,
    read_group: crate::types::ReadGroupId,
    classes: Option<&crate::read::read_class::ReadClassSplit>,
    whole: (u32, u32, crate::types::MisplacementSums),
) -> ReadGroupsOfAnObservation {
    let mut out = ReadGroupsOfAnObservation::new();
    let mut add =
        |class, reads: u32, mapq_sum: u32, misplacement: crate::types::MisplacementSums| {
            let ln_aligner = tables.ln_aligner_placed(read_group, class, reads, mapq_sum);
            let groups = if read_weight_in_force() {
                misplacement.groups(reads)
            } else {
                [(0, 0.0), (0, 0.0), (reads, 0.0)]
            };
            for (group_reads, ln_unseen) in groups {
                if group_reads > 0 {
                    out.push((group_reads, ln_unseen + ln_aligner));
                }
            }
        };
    match classes {
        Some(split) => {
            debug_assert_eq!(
                split.reads(),
                whole.0,
                "an observation's classes hold {} reads and the observation {}",
                split.reads(),
                whole.0
            );
            for class in split.iter() {
                add(class.class, class.reads, class.mapq_sum, class.misplacement);
            }
        }
        None => add(
            crate::calling::read_stray::UNCLASSED,
            whole.0,
            whole.1,
            whole.2,
        ),
    }
    out
}

/// Add what the reads that saw only part of the locus are worth — spec §5.3.
///
/// **Split out of the row rather than inlined**, because it is a different walk over different
/// evidence: the supported observations are folded onto alleles and these are not, so nothing
/// above is reused but the copy shares and the mixture.
///
/// # The shape, and where the cost goes
///
/// Compatibility is decided **once per `(partial, allele)`** into the caller's scratch, then
/// read `genotypes` times — the cache is what makes this `partials × alleles` rather than
/// `partials × genotypes × alleles`, a factor of 3.5 at a six-allele diploid.
///
/// For one genotype holding `c` of its `P` copies compatible with the partial, the partial's own
/// term is `(c/P)·(1 − ε) + (1 − c/P)·ε` — **a sum over copies, not a maximum**, because the read
/// could have come from any copy the genotype holds. An incompatible copy charges `ε` with
/// **`m = 1`**: a read that disagrees over several positions has no finite set of wrong outcomes
/// to divide by. `ε` is capped at [`MAX_CHARGED_ERROR`], as for a complete observation.
///
/// The contaminant's half is the same sum over the same alleles, weighted by their frequency in
/// the batch — the chance a neighbour's DNA would have shown what this read showed is the chance
/// it carries any allele compatible with it.
fn score_partials(
    evidence: &super::GenericSampleEvidence<'_>,
    genotypes: &GenotypeTableView<'_>,
    read_groups: super::ReadGroupParameters<'_>,
    scratch: &super::GenericRowScratch,
    elsewhere: Elsewhere,
    out: &mut [LogProb],
) {
    let contamination = read_groups.contamination();
    let allele_count = genotypes.allele_count();
    if evidence.partials.is_empty() {
        return;
    }

    let counts = genotypes.genotype_allele_counts();
    let copies_of_the_genome = usize::from(genotypes.ploidy().get());
    let mut log_mixture = [f64::NAN; MAX_PLOIDY_COPIES + 1];
    for (partial_at, partial) in evidence.partials.iter().enumerate() {
        // **Each read's chance of having come from elsewhere**, weighed as a complete read's is
        // (spec §2.1, amended 2026-12-11): the reads in their three groups, each at its geometric
        // mean of `1 − m`, a read from elsewhere showing `u` whatever the genotype.
        let stray = read_groups.read_stray();
        // **A partial carries no MAPQ sum of its own, only its classes'.** Without classes there
        // is no MAPQ to state the aligner's chance from, so its reads count as placed by the
        // aligner and are weighed by their misplacement sums alone, as without the read-stray
        // model. Asking the tables with a MAPQ sum of zero instead states MAPQ 0, a read surely
        // from elsewhere. Every partial a walk under the read-stray model writes has classes.
        let groups: ReadGroupsOfAnObservation = match stray.filter(|_| !partial.classes.is_empty())
        {
            None => if read_weight_in_force() {
                partial.misplacement.groups(partial.num_reads)
            } else {
                [(0, 0.0), (0, 0.0), (partial.num_reads, 0.0)]
            }
            .into_iter()
            .collect(),
            Some(tables) => read_stray_groups(
                tables,
                partial.read_group,
                Some(&partial.classes),
                (partial.num_reads, 0, partial.misplacement),
            ),
        };
        // Per read group, as for a complete observation.
        let foreign_share = stray.and_then(|tables| tables.foreign_share(partial.read_group));
        let shown_from_elsewhere = partial_from_elsewhere_shows(partial_at, scratch);
        let reference_compatible = scratch.is_compatible(partial_at, AlleleId(0));
        let misplaced_shows = match elsewhere {
            Elsewhere::Uniform => shown_from_elsewhere,
            Elsewhere::ShowsReference => f64::from(u8::from(reference_compatible)),
            Elsewhere::ShowsVariant => f64::from(u8::from(
                (1..allele_count).any(|a| scratch.is_compatible(partial_at, AlleleId(a as u16))),
            )),
        };
        let foreign_shown = foreign_shows(
            stray.and_then(
                crate::calling::read_stray::ReadStrayParameters::foreign_variant_frequency,
            ),
            reference_compatible,
            shown_from_elsewhere,
        );
        let contamination_fraction = contamination.fraction_of(partial.read_group);
        let from_this_individual = 1.0 - contamination_fraction;
        // **The contaminant's half is over the same alleles**: a neighbour's DNA shows what this
        // read showed exactly when it carries an allele compatible with it, so the frequencies
        // of those alleles add.
        let compatible_allele_frequency: f64 = (0..allele_count)
            .map(|allele_at| AlleleId(allele_at as u16))
            .filter(|&allele| scratch.is_compatible(partial_at, allele))
            .map(|allele| contamination.contaminant_frequency_of(partial.read_group, allele))
            .sum();
        let from_somebody_else_carrying_a_compatible_allele =
            contamination_fraction * compatible_allele_frequency;
        // A partial the genotype cannot explain is charged with **no spread**: `m = 1`, which
        // is what `NO_ERROR_SPREAD` is, so this is the same quantity the observation walk
        // charges an unexplained read and carries the same name. The cache holds it already
        // divided, for the reason it holds the other half: it reads no frequency.
        // Capped as a complete observation's is — see [`MAX_CHARGED_ERROR`].
        let charged_error = scratch
            .charged_error_of_partial(partial_at)
            .min(MAX_CHARGED_ERROR);

        let placed_groups = chance_placed_here(groups);

        // **The genotype matters only through how many compatible copies it carries**, so the
        // logarithm is taken once per copy count rather than once per genotype. A compatible
        // copy produced the read correctly, `1 − ε`; any other produced it by an error, with no
        // spread.
        let copies_in_all = copies_of_the_genome as f64;
        for (copies, log_term) in log_mixture
            .iter_mut()
            .enumerate()
            .take(copies_of_the_genome + 1)
        {
            let compatible_share = copies as f64 / copies_in_all;
            let own =
                compatible_share * (1.0 - charged_error) + (1.0 - compatible_share) * charged_error;
            let this_sample = match foreign_share {
                None => {
                    from_this_individual * own + from_somebody_else_carrying_a_compatible_allele
                }
                Some(share) => (1.0 - share) * own + share * foreign_shown,
            };
            *log_term = placed_groups
                .iter()
                .filter(|&&(group_reads, _)| group_reads > 0)
                .map(|&(group_reads, placed)| {
                    f64::from(group_reads)
                        * float::ln(placed * this_sample + (1.0 - placed) * misplaced_shows)
                })
                .sum();
        }

        for (genotype, slot) in out.iter_mut().enumerate() {
            let carried = &counts[genotype * allele_count..(genotype + 1) * allele_count];
            let compatible_copies: u32 = carried
                .iter()
                .enumerate()
                .filter(|&(allele_at, _)| {
                    scratch.is_compatible(partial_at, AlleleId(allele_at as u16))
                })
                .map(|(_, &copies)| copies)
                .sum();

            slot.0 += log_mixture[compatible_copies as usize];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calling::GenotypeTable;
    use crate::locus_generation::{LocusKind, LocusLen, WitnessedLocusPositions};
    use crate::types::Ploidy;

    /// A locus over the bases given, the first of them the reference.
    fn locus(alleles: &[&[u8]]) -> CandidateAlleles {
        let mut table = CandidateAlleles::new(alleles[0].into(), LocusKind::Generic);
        for bases in &alleles[1..] {
            table.admit((*bases).into());
        }
        table
    }

    fn diploid(allele_count: usize) -> std::sync::Arc<GenotypeTable> {
        GenotypeTable::build(Ploidy::try_new(2).expect("two is a ploidy"), allele_count)
    }

    /// Fill the table, so a test reads it through [`WrongReadChargeTable`] rather than
    /// open-coding the stride.
    fn spreads(alleles: &CandidateAlleles, table: &GenotypeTable) -> Vec<WrongReadCharge> {
        let view = table.view();
        let mut out = vec![WrongReadCharge::default(); view.genotype_count() * alleles.len()];
        fill_wrong_read_charges(alleles, &view, &mut out);
        out
    }

    /// The filled buffer, read through the type that carries its stride.
    fn table_over<'a>(
        out: &'a [WrongReadCharge],
        table: &GenotypeTable,
    ) -> WrongReadChargeTable<'a> {
        WrongReadChargeTable::over(out, &table.view())
    }

    /// Which genotype index carries exactly these copies, so a test can name a genotype by what
    /// it is rather than by an index the table's ordering happens to give it.
    fn genotype_carrying(table: &GenotypeTable, copies: &[u32]) -> GenotypeIdx {
        let view = table.view();
        let allele_count = view.allele_count();
        (0..view.genotype_count())
            .find(|genotype| {
                &view.genotype_allele_counts()
                    [genotype * allele_count..(genotype + 1) * allele_count]
                    == copies
            })
            .map(|genotype| GenotypeIdx(genotype as u32))
            .expect("the fixture names a genotype the table holds")
    }

    // ---- the one-substitution predicate ----

    #[test]
    fn one_differing_base_is_a_substitution_and_two_are_not() {
        assert!(differ_by_one_substitution(b"ACGT", b"ACCT"));
        assert!(!differ_by_one_substitution(b"ACGT", b"ATCT"));
        assert!(!differ_by_one_substitution(b"ACGT", b"ACGT"));
    }

    /// An insertion or a deletion is not a substitution however few bases it moves, because no
    /// count of differing positions describes it.
    ///
    /// **The last pair is the one that guards the length check**, and the first three cannot.
    /// The comparison `zip`s, and `zip` truncates to the shorter sequence — so on a prefix or a
    /// suffix relation it sees zero differing positions and answers `false` whether the length
    /// check is there or not. `ACGT` against `ATG` truncates to three positions differing at
    /// one, so without the check it would come back a substitution.
    #[test]
    fn an_indel_is_never_one_substitution_however_short() {
        assert!(!differ_by_one_substitution(b"AC", b"ACGT"));
        assert!(!differ_by_one_substitution(b"ACGT", b"ACG"));
        assert!(!differ_by_one_substitution(b"A", b"AC"));
        assert!(!differ_by_one_substitution(b"ACGT", b"ATG"));
        assert!(!differ_by_one_substitution(b"ATG", b"ACGT"));
        assert!(!differ_by_one_substitution(b"AT", b"ACGT"));
        assert!(!differ_by_one_substitution(b"ACG", b"ACCT"));
    }

    /// The predicate does not care which way round it is asked.
    ///
    /// **This carries more weight than it looks.** The pair table is filled over every ordered
    /// pair, so its layout is unobservable *because* the predicate is symmetric — transposing
    /// either the write or the read is a no-op, and nothing else in the file would notice. This
    /// test is what makes that safe rather than lucky.
    ///
    /// **The unequal-length pairs differ inside the overlap on purpose.** A prefix pair like
    /// `AC` against `ACGT` answers `false` both ways under a one-sided length test — one written
    /// as *left longer than right* rather than *lengths differ* — as well as under the real one,
    /// so a fixture built only from prefixes cannot see the asymmetry it is named for.
    #[test]
    fn the_predicate_is_symmetric() {
        for (left, right) in [
            (&b"ACGT"[..], &b"ACCT"[..]),
            (&b"ACGT"[..], &b"ATCT"[..]),
            (&b"AC"[..], &b"ACGT"[..]),
            (&b"AT"[..], &b"ACGT"[..]),
            (&b"ACG"[..], &b"ACCT"[..]),
            (&b"A"[..], &b"CG"[..]),
        ] {
            assert_eq!(
                differ_by_one_substitution(left, right),
                differ_by_one_substitution(right, left),
                "{} against {}",
                String::from_utf8_lossy(left),
                String::from_utf8_lossy(right)
            );
        }
    }

    // ---- the three classes spec §3.5 names ----

    /// **The substitution class.** A biallelic SNP: the reference homozygote cannot explain the
    /// alternative read, and the two alleles differ at exactly one position, so the alternative
    /// gets the three-way spread.
    #[test]
    fn a_read_one_substitution_from_the_only_carried_allele_gets_the_three_way_spread() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0]);

        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor(),
            ERROR_SPREAD_BASES
        );
    }

    /// **The multi-position class.** Two alleles the same length differing at two positions have
    /// no three-way spread: there is no single base that went wrong.
    #[test]
    fn a_read_differing_at_two_positions_gets_no_spread() {
        let alleles = locus(&[b"ACGT", b"ATCT"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0]);

        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor(),
            NO_ERROR_SPREAD
        );
    }

    /// **The indel class.** A deletion has no finite set of things a wrong read could have
    /// shown, so the mass is left unspread — the conservative choice, which favours the
    /// reference.
    #[test]
    fn a_read_carrying_an_indel_gets_no_spread() {
        let alleles = locus(&[b"ACGT", b"AT"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0]);

        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor(),
            NO_ERROR_SPREAD
        );
    }

    /// **Every carried allele, not some** — the case that distinguishes the rule from the
    /// looser one, and the reason `m` is a property of the pair and not of the allele.
    ///
    /// A heterozygote carrying the reference and a deletion, against an observation one
    /// substitution from the reference: one carried allele is a substitution away, the other is
    /// an indel away, so the spread is refused. Under an `any` rule this would be 3.0, and the
    /// two single-allele tests above would pass either way.
    #[test]
    fn a_genotype_carrying_an_indel_refuses_the_spread_for_every_observation() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let het_ref_and_deletion = genotype_carrying(&table, &[1, 0, 1]);
        let hom_ref = genotype_carrying(&table, &[2, 0, 0]);

        // Allele 1 is one substitution from allele 0 and a different length from allele 2.
        assert_eq!(
            table_over(&out, &table)
                .at(het_ref_and_deletion, AlleleId(1))
                .divisor(),
            NO_ERROR_SPREAD
        );
        // …and against the reference homozygote alone it does get the spread, so the fixture is
        // not simply one where nothing ever would.
        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor(),
            ERROR_SPREAD_BASES
        );
    }

    /// A heterozygote whose two alleles are *both* one substitution from the observation does
    /// get the spread — the other side of the same rule.
    #[test]
    fn a_genotype_whose_every_allele_is_one_substitution_away_gets_the_spread() {
        // Three alleles at one base: the observation `G` is one substitution from both `A` and
        // `C`.
        let alleles = locus(&[b"A", b"C", b"G"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let het = genotype_carrying(&table, &[1, 1, 0]);

        assert_eq!(
            table_over(&out, &table).at(het, AlleleId(2)).divisor(),
            ERROR_SPREAD_BASES
        );
    }

    /// An allele the genotype carries never gets the spread, because it differs from itself at
    /// zero positions rather than at one. The spread is not read for such an observation — it
    /// is on the explained side of the formula — but a table that gave it 3.0 would mean the
    /// predicate had been written as *at most* one rather than *exactly* one, which would also
    /// give an identical pair of alleles the spread.
    #[test]
    fn an_allele_the_genotype_carries_is_not_one_substitution_from_itself() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0]);
        let het = genotype_carrying(&table, &[1, 1]);

        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(0)).divisor(),
            NO_ERROR_SPREAD
        );
        assert_eq!(
            table_over(&out, &table).at(het, AlleleId(0)).divisor(),
            NO_ERROR_SPREAD
        );
        assert_eq!(
            table_over(&out, &table).at(het, AlleleId(1)).divisor(),
            NO_ERROR_SPREAD
        );
    }

    // ---- shape and layout ----

    /// The table is genotype-major, matching the genotype table's own counts row for row. A
    /// fill written allele-major produces the same *set* of numbers, so only reading a
    /// specific pair catches the transposition — and the fixture is deliberately not square,
    /// because a square one cannot.
    #[test]
    fn the_table_is_genotype_major_and_matches_the_counts_row_for_row() {
        // Three alleles, so six diploid genotypes: not square, and 3 ≠ 6.
        let alleles = locus(&[b"A", b"C", b"AT"]);
        let table = diploid(3);
        let view = table.view();
        let out = spreads(&alleles, &table);

        assert_eq!(out.len(), 6 * 3);
        for genotype in 0..view.genotype_count() {
            let carried = &view.genotype_allele_counts()[genotype * 3..(genotype + 1) * 3];
            for observed in 0..3 {
                let expected = if carried
                    .iter()
                    .enumerate()
                    .filter(|&(_, &copies)| copies > 0)
                    .all(|(carried_allele, _)| {
                        differ_by_one_substitution(
                            alleles
                                .bases_of(AlleleId(observed as u16))
                                .expect("an allele"),
                            alleles
                                .bases_of(AlleleId(carried_allele as u16))
                                .expect("an allele"),
                        )
                    }) {
                    ERROR_SPREAD_BASES
                } else {
                    NO_ERROR_SPREAD
                };
                assert_eq!(
                    table_over(&out, &table)
                        .at(GenotypeIdx(genotype as u32), AlleleId(observed as u16))
                        .divisor(),
                    expected,
                    "genotype {genotype}, allele {observed}"
                );
                // …and the row accessor agrees with the pair accessor, which is what lets the
                // row function walk a genotype's spreads beside its copy counts.
                assert_eq!(
                    table_over(&out, &table)
                        .charges_for(GenotypeIdx(genotype as u32))
                        .expect("the table holds this genotype")[observed]
                        .divisor(),
                    expected
                );
            }
        }
    }

    /// Ploidy is not in the rule: what a genotype carries is what matters, not how many copies
    /// of it. A tetraploid carrying one copy of an indel refuses the spread exactly as a diploid
    /// heterozygote does.
    #[test]
    fn the_rule_reads_which_alleles_are_carried_and_not_how_many_copies() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let tetraploid = GenotypeTable::build(Ploidy::try_new(4).expect("four is a ploidy"), 3);
        let view = tetraploid.view();
        let mut out = vec![WrongReadCharge::default(); view.genotype_count() * 3];
        fill_wrong_read_charges(&alleles, &view, &mut out);

        let three_ref_one_deletion = genotype_carrying(&tetraploid, &[3, 0, 1]);
        let four_ref = genotype_carrying(&tetraploid, &[4, 0, 0]);

        assert_eq!(
            table_over(&out, &tetraploid)
                .at(three_ref_one_deletion, AlleleId(1))
                .divisor(),
            NO_ERROR_SPREAD
        );
        assert_eq!(
            table_over(&out, &tetraploid)
                .at(four_ref, AlleleId(1))
                .divisor(),
            ERROR_SPREAD_BASES
        );
    }

    /// **A locus with only its reference**, which is what `CandidateAlleles::new` produces and
    /// the commonest shape in a genome. One genotype at any ploidy, one entry, and the spread
    /// is 1.0 — the reference is not one substitution from itself. Nothing else here goes below
    /// two alleles.
    #[test]
    fn a_locus_with_only_its_reference_has_one_entry_and_no_spread() {
        let alleles = locus(&[b"ACGT"]);
        for copies in [1u8, 2, 4] {
            let table = GenotypeTable::build(Ploidy::try_new(copies).expect("a fixture ploidy"), 1);
            let view = table.view();
            assert_eq!(view.genotype_count(), 1);

            let mut out = vec![WrongReadCharge::default(); 1];
            fill_wrong_read_charges(&alleles, &view, &mut out);

            assert_eq!(
                table_over(&out, &table)
                    .at(GenotypeIdx(0), AlleleId::REFERENCE)
                    .divisor(),
                NO_ERROR_SPREAD
            );
        }
    }

    /// **At the top of the range**, where nothing else in this file reaches: six alleles, ng's
    /// own default cap, and sixteen, the ceiling production refuses to be configured above. The
    /// point is not the arithmetic — the classes are already pinned — but that the fill's own
    /// shape holds at `21` and `136` genotypes, where an off-by-one in either loop bound or in
    /// the stride has room to show.
    #[test]
    fn the_fill_holds_its_shape_at_the_top_of_the_allele_range() {
        for allele_count in [6usize, 16] {
            // Every allele one substitution from every other: one shared prefix, one varying
            // base, so every pair differs at exactly one position.
            let bases: Vec<Vec<u8>> = (0..allele_count)
                .map(|at| {
                    let mut spelled = b"ACGTACGTAC".to_vec();
                    spelled.push(b'A' + at as u8);
                    spelled
                })
                .collect();
            let refs: Vec<&[u8]> = bases.iter().map(Vec::as_slice).collect();
            let alleles = locus(&refs);
            let table = diploid(allele_count);
            let view = table.view();
            let mut out = vec![WrongReadCharge::default(); view.genotype_count() * allele_count];

            fill_wrong_read_charges(&alleles, &view, &mut out);

            let spread_table = table_over(&out, &table);
            assert_eq!(spread_table.allele_count(), allele_count);
            // A homozygote's own allele is never one substitution from itself; every other
            // allele is one substitution from it, so every other allele gets the spread.
            let hom_ref_counts: Vec<u32> = std::iter::once(2)
                .chain(std::iter::repeat_n(0, allele_count - 1))
                .collect();
            let hom_ref = genotype_carrying(&table, &hom_ref_counts);
            let row = spread_table
                .charges_for(hom_ref)
                .expect("a genotype the table holds");
            assert_eq!(row[0].divisor(), NO_ERROR_SPREAD);
            assert!(
                row[1..]
                    .iter()
                    .all(|&spread| spread.divisor() == ERROR_SPREAD_BASES)
            );
        }
    }

    /// **Every cell is written, whatever the buffer held.** The buffer is caller scratch reused
    /// across loci, so what it holds is the previous locus's answer. Every value a cell can take
    /// is a legitimate answer, so no single poison exposes a skipped cell; filling over two
    /// buffers poisoned with different values does — a skipped cell keeps its poison and the
    /// two disagree there.
    #[test]
    fn every_cell_is_written_over_whatever_the_buffer_held() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let view = table.view();
        let mut over_substitutions =
            vec![WrongReadCharge::OneSubstitutionAway; view.genotype_count() * 3];
        let mut over_indels = vec![WrongReadCharge::OneIndelAway; view.genotype_count() * 3];

        fill_wrong_read_charges(&alleles, &view, &mut over_substitutions);
        fill_wrong_read_charges(&alleles, &view, &mut over_indels);

        assert_eq!(over_substitutions, over_indels);
    }

    #[test]
    #[should_panic(expected = "one entry per (genotype, allele)")]
    fn a_buffer_too_short_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let mut out = vec![WrongReadCharge::default(); 5];

        fill_wrong_read_charges(&alleles, &table.view(), &mut out);
    }

    /// **A buffer that is too long is a caller bug too, and only this test says so.** The
    /// check has to be an equality rather than "at least enough": the trailing entries would
    /// never be written, and every genotype past the first would then read a slot the fill
    /// left alone — which is a real number and a wrong one. It is also what makes
    /// [`WrongReadChargeTable`]'s bound meaningful, since a longer table admits a genotype
    /// should have been out of range.
    #[test]
    #[should_panic(expected = "one entry per (genotype, allele)")]
    fn a_buffer_too_long_is_a_caller_bug_as_well() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let needed = table.view().genotype_count() * 2;
        let mut out = vec![WrongReadCharge::default(); needed + 1];

        fill_wrong_read_charges(&alleles, &table.view(), &mut out);
    }

    /// A repeat tract's substitution term is a different rate on a different model, so a
    /// spread table filled for one would be a number with no meaning reaching the wrong row
    /// builder.
    #[test]
    #[should_panic(expected = "the SNP/indel path's")]
    fn a_repeat_tract_is_not_this_paths_locus() {
        use crate::types::Motif;
        let detail = crate::locus_generation::SsrDetail {
            motif: Motif::new(b"AC").expect("AC is a motif"),
            left_flank: b"GGTT"[..].into(),
            right_flank: b"TTGG"[..].into(),
        };
        let alleles = CandidateAlleles::new(b"ACAC"[..].into(), LocusKind::Ssr(detail));
        let table = diploid(1);
        let mut out = vec![WrongReadCharge::default(); table.view().genotype_count()];

        fill_wrong_read_charges(&alleles, &table.view(), &mut out);
    }

    /// An allele id from another locus, or a genotype index past what the table holds, is
    /// caught when the table is read — which is what [`AlleleId`]'s own documentation promises
    /// and what nothing else here checks.
    #[test]
    #[should_panic(expected = "is past the 2 this locus is called over")]
    fn an_allele_the_locus_does_not_have_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);

        let _ = table_over(&out, &table)
            .at(GenotypeIdx(0), AlleleId(2))
            .divisor();
    }

    /// A genotype index from another shape must not quietly resolve: row 3 of a triallelic
    /// diploid table is a genotype this biallelic one does not have, and the two would be
    /// different genotypes even where both tables are long enough to hold the index.
    #[test]
    #[should_panic(expected = "genotype 3 is past the 3 this table was filled for")]
    fn a_genotype_the_table_was_not_filled_for_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);

        // Three genotypes over two alleles: six entries, and no row 3.
        assert_eq!(out.len(), 6);
        let _ = table_over(&out, &table)
            .at(GenotypeIdx(3), AlleleId(0))
            .divisor();
    }

    /// The row accessor answers `None` where the pair accessor panics — the same fact, in the
    /// shape a caller that wants to handle it reaches for.
    #[test]
    fn the_row_accessor_refuses_a_genotype_the_table_does_not_hold() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let out = spreads(&alleles, &table);
        let spread_table = table_over(&out, &table);

        assert!(spread_table.charges_for(GenotypeIdx(2)).is_some());
        assert!(spread_table.charges_for(GenotypeIdx(3)).is_none());
        assert_eq!(spread_table.allele_count(), 2);
    }

    #[test]
    #[should_panic(expected = "belongs to a different locus")]
    fn a_genotype_table_from_another_locus_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(3);
        let mut out = vec![WrongReadCharge::default(); table.view().genotype_count() * 2];

        fill_wrong_read_charges(&alleles, &table.view(), &mut out);
    }

    /// The size the divisor is worth, **taken from a filled table rather than from a literal**:
    /// the difference in what a wrongly-explained read is charged, between an allele that gets
    /// the spread and one that does not, at the same locus and the same genotype.
    ///
    /// It is 1.0986 nats, 4.77 on the Phred scale — the number spec §3.5 uses to argue the
    /// choice matters. Computed from `float::ln(3.0)` instead, this would be a test of
    /// the logarithm: it would pass with the fill deleted and the divisor hardcoded, which is
    /// exactly the shape of test the plan's production differential must also avoid.
    #[test]
    fn the_spread_is_worth_one_point_one_nats_per_wrongly_explained_read() {
        // Allele 1 is one substitution from the reference; allele 2 is a deletion.
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0, 0]);

        let spread = float::ln(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor()
                / table_over(&out, &table).at(hom_ref, AlleleId(2)).divisor(),
        );

        assert!(
            (spread - 1.0986).abs() < 5e-5,
            "the spread is {spread} nats"
        );
        assert!(
            (spread * 10.0 / std::f64::consts::LN_10 - 4.77).abs() < 5e-3,
            "the spread is {} Phred",
            spread * 10.0 / std::f64::consts::LN_10
        );
    }

    // ---- the closed form ----

    use super::super::test_batching::one_batch;
    use super::super::{
        ContaminationMixture, ContaminationView, GenericObservation, GenericRowScratch,
        GenericSampleEvidence, ReadGroupCalibration, ReadGroupParameters,
    };
    use crate::parameter_estimation::Provenance;
    use crate::parameter_estimation::joint::contamination::ContaminationSource;
    use crate::types::{BatchId, BatchOfEachReadGroup, LogProb, ReadGroupId};

    /// An observation of `num_reads` reads on one allele from one read group, carrying the
    /// summed log error the merge would have folded.
    ///
    /// **The two site-quality counters are set to half the reads and left alone**, because
    /// nothing in this file reads them: they are the artifact correction's, not the read
    /// model's (`doc/devel/ng/spec/calling_quality.md` §3.3). Half rather than zero so that a
    /// fixture copied out of here into a test that *does* read them starts from a balanced
    /// split rather than from one that looks like total strand bias.
    fn observation(allele: u16, read_group: u32, num_reads: u32, q_sum: f64) -> GenericObservation {
        GenericObservation {
            source_row: crate::calling::likelihood::GenericObservation::NO_SOURCE_ROW,
            misplacement: crate::types::MisplacementSums::NONE,
            allele: AlleleId(allele),
            read_group: ReadGroupId(read_group),
            num_reads,
            q_sum,
            forward_reads: f64::from(num_reads / 2),
            placed_left_reads: f64::from(num_reads / 2),
            low_quality_reads: 0,
            fragments: num_reads,
            mapq_sum: 60 * num_reads,
            mapq_sum_sq: 3_600 * u64::from(num_reads),
        }
    }

    /// A calibration whose scale is one, so `log scale` is exactly zero and the arithmetic a
    /// test hand-computes has nothing in it but the terms under examination.
    fn uncalibrated() -> Vec<ReadGroupCalibration> {
        vec![ReadGroupCalibration::unscaled(); 4]
    }

    /// A calibration with a scale that is not one.
    ///
    /// **On its own this catches nothing**, and an earlier version of this comment claimed it
    /// caught a dropped `log scale`: every fixture that used it compared the row against itself
    /// under a fold or a permutation, where the scale cancels. What catches that is
    /// `at_a_scale_of_three_the_calibration_cancels_the_spread` and the production differential,
    /// which now runs at a scale of 2.5.
    fn calibrated(scale: f64) -> Vec<ReadGroupCalibration> {
        vec![
            ReadGroupCalibration {
                scale,
                provenance: Provenance::FittedHere,
                scale_standard_error: None,
            };
            4
        ]
    }

    /// The row on an uncontaminated sample — spec §3.3, which is what most of these fixtures
    /// are about.
    fn row(
        evidence: &GenericSampleEvidence<'_>,
        alleles: &CandidateAlleles,
        table: &GenotypeTable,
        calibration: &[ReadGroupCalibration],
    ) -> Vec<f64> {
        contaminated_row(
            evidence,
            alleles,
            table,
            calibration,
            ContaminationMixture::uncontaminated(),
        )
    }

    fn contaminated_row(
        evidence: &GenericSampleEvidence<'_>,
        alleles: &CandidateAlleles,
        table: &GenotypeTable,
        calibration: &[ReadGroupCalibration],
        contamination: ContaminationMixture<'_>,
    ) -> Vec<f64> {
        let view = table.view();
        let spreads = spreads(alleles, table);
        let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
        genotype_log_likelihood_row(
            evidence,
            alleles,
            &view,
            ReadGroupParameters::new(calibration, contamination),
            WrongReadChargeTable::over(&spreads, &view),
            &mut GenericRowScratch::default(),
            &mut out,
        );
        out.into_iter().map(LogProb::get).collect()
    }

    /// A contamination fraction for every read group the fixtures use, with the counts that
    /// say it was measured rather than shrugged at.
    fn every_read_group_contaminated_at(fraction: f64) -> Vec<ContaminationView> {
        vec![
            ContaminationView {
                fraction,
                markers_with_reads: 5_000,
                reads_on_markers: 40_000,
                source: ContaminationSource::ThisReadGroupsReads,
            };
            4
        ]
    }

    /// **A read surely placed from elsewhere costs every genotype the same, and one surely placed
    /// here counts in full** (spec §2.1, amended 2026-12-11). Eighteen reads show the alternative
    /// and two the reference, at a homozygous-alternative site in a copy another place in the
    /// genome also holds. Scored as belonging here the two reference reads make the call `0/1`;
    /// marked as misplaced (`m` within `e⁻³⁰` of one) the row differs between genotypes exactly as
    /// the eighteen alternative reads alone make it differ.
    #[test]
    fn a_read_from_elsewhere_is_neutral_between_genotypes() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let error = float::ln(1e-4);

        let placed = [
            observation(0, 0, 2, 2.0 * error),
            observation(1, 0, 18, 18.0 * error),
        ];
        let scored = row(
            &GenericSampleEvidence::new(&placed, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        assert!(scored[het] > scored[hom_alt], "{scored:?}");

        let mut misplaced = placed;
        misplaced[0].misplacement = crate::types::MisplacementSums {
            likely_misplaced_reads: 2,
            likely_misplaced_ln_placed: crate::types::SummedLnPlaced::from_nats(-60.0),
            other_ln_placed: crate::types::SummedLnPlaced::NONE,
            ..crate::types::MisplacementSums::NONE
        };
        let weighed = row(
            &GenericSampleEvidence::new(&misplaced, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        let alternative_only = row(
            &GenericSampleEvidence::new(&placed[1..], 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        assert!(weighed[hom_alt] > weighed[het], "{weighed:?}");
        let gap = |r: &[f64]| r[hom_alt] - r[het];
        assert!(
            (gap(&weighed) - gap(&alternative_only)).abs() < 1e-9,
            "{} against {}",
            gap(&weighed),
            gap(&alternative_only)
        );
    }

    /// **At `m = 0` the weighted row is the unweighted one bit for bit**, so an observation with
    /// no misplacement scores as it did before the weight existed.
    #[test]
    fn reads_surely_placed_here_score_as_before_bit_for_bit() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let plain = [observation(0, 0, 7, -40.0), observation(1, 0, 5, -31.0)];
        let mut zero_sums = plain;
        zero_sums[1].misplacement = crate::types::MisplacementSums {
            likely_misplaced_reads: 0,
            likely_misplaced_ln_placed: crate::types::SummedLnPlaced::NONE,
            other_ln_placed: crate::types::SummedLnPlaced::NONE,
            ..crate::types::MisplacementSums::NONE
        };
        let a = row(
            &GenericSampleEvidence::new(&plain, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        let b = row(
            &GenericSampleEvidence::new(&zero_sums, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.to_bits(), y.to_bits());
        }
    }

    /// **A hand-computed biallelic diploid case**, every term written out.
    ///
    /// Two reads showing the reference with a summed log error of −6, so `ε₀ = e⁻³` each, and one
    /// read showing the alternative at −7, `ε₁ = e⁻⁷`; the two alleles differ at one position, so
    /// a copy of the other allele gives a read `ε/3`. A genotype's chance of a read is the average
    /// over its two copies of what each gives it (spec §3.3, amended 2026-10-31). With the scale at
    /// one:
    ///
    /// - **reference homozygote**: each reference read `1 − ε₀`; the alternative read `ε₁/3`.
    /// - **heterozygote**: each reference read `½(1 − ε₀) + ½·ε₀/3`; the alternative read
    ///   `½(1 − ε₁) + ½·ε₁/3`.
    /// - **alternative homozygote**: each reference read `ε₀/3`; the alternative read `1 − ε₁`.
    #[test]
    fn a_biallelic_diploid_row_is_what_the_formula_says_term_by_term() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(0, 0, 2, -6.0), observation(1, 0, 1, -7.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let expected = |scale: f64| {
            let (reference, alternative) = (scale * float::exp(-3.0), scale * float::exp(-7.0));
            let het_of = |error: f64| 0.5 * (1.0 - error) + 0.5 * error / 3.0;
            [
                2.0 * float::ln(1.0 - reference) + float::ln(alternative / 3.0),
                2.0 * float::ln(het_of(reference)) + float::ln(het_of(alternative)),
                2.0 * float::ln(reference / 3.0) + float::ln(1.0 - alternative),
            ]
        };

        let scored = row(&evidence, &alleles, &table, &uncalibrated());
        let [want_hom_ref, want_het, want_hom_alt] = expected(1.0);
        assert!((scored[hom_ref] - want_hom_ref).abs() < 1e-12);
        assert!((scored[het] - want_het).abs() < 1e-12);
        assert!((scored[hom_alt] - want_hom_alt).abs() < 1e-12);

        // The heterozygote wins here, which is the answer two reads against one should give.
        assert!(scored[het] > scored[hom_ref] && scored[het] > scored[hom_alt]);

        // **And again with a scale that is not one**, because at a scale of one the scale is
        // invisible: at 2.5 every read's error, on both sides of every copy, is 2.5 times larger.
        let calibrated_scored = row(&evidence, &alleles, &table, &calibrated(2.5));
        let [want_hom_ref, want_het, want_hom_alt] = expected(2.5);
        assert!((calibrated_scored[hom_ref] - want_hom_ref).abs() < 1e-12);
        assert!((calibrated_scored[het] - want_het).abs() < 1e-12);
        assert!((calibrated_scored[hom_alt] - want_hom_alt).abs() < 1e-12);
    }

    /// **Fix A, in the row: a badly mapped reference minority stops making a homozygote
    /// heterozygous.** 13 variant reads at mapping quality 65 and 3 reference reads at 28, the
    /// typical site of the defect, each read charged its mapping error. With the reads' mapping
    /// qualities equal the heterozygote wins, as it should; with the contrast, `1/1` does, and the
    /// reference reads' term is exactly `ln((1 − m)·own + m)`.
    #[test]
    fn a_reference_minority_mapping_far_worse_than_the_variant_reads_is_discounted() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let with_mapq = |allele: u16, reads: u32, mapq: u32| GenericObservation {
            mapq_sum: mapq * reads,
            mapq_sum_sq: u64::from(mapq * mapq * reads),
            // Each read's error is its mapping error, as the mint charges it.
            q_sum: f64::from(reads) * (-f64::from(mapq) / 10.0 * std::f64::consts::LN_10),
            ..observation(allele, 0, reads, -1.0)
        };

        let level = [with_mapq(0, 3, 65), with_mapq(1, 13, 65)];
        let scored = row(
            &GenericSampleEvidence::new(&level, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        assert!(scored[het] > scored[hom_alt] + 10.0, "{scored:?}");

        let contrast = [with_mapq(0, 3, 28), with_mapq(1, 13, 65)];
        let scored = row(
            &GenericSampleEvidence::new(&contrast, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        assert!(scored[hom_alt] > scored[het] + 5.0, "{scored:?}");

        let mut m = vec![0.0; 2];
        super::super::mapping_contrast::fill_mismapped_shares_with(
            &contrast,
            super::super::mapping_contrast::LOCUS_SPREAD_FLOOR,
            &mut m,
        );
        let (reference_error, variant_error) = (float::powf(10.0, -2.8), float::powf(10.0, -6.5));
        let expected_hom_alt = 3.0 * float::ln((1.0 - m[0]) * reference_error / 3.0 + m[0])
            + 13.0 * float::ln(1.0 - variant_error);
        assert!(
            (scored[hom_alt] - expected_hom_alt).abs() < 1e-9,
            "{} against {expected_hom_alt}",
            scored[hom_alt]
        );
    }

    /// **What counts as one insertion or deletion.** One contiguous run present in one sequence
    /// and absent from the other, identical either side — wherever inside a repeat the run is
    /// written. Not: equal lengths, two separate runs, or an indel beside a substitution.
    #[test]
    fn one_indel_is_one_run_added_or_removed_and_nothing_else() {
        // An insertion and a deletion, in the middle and at either end.
        assert!(differ_by_one_indel(b"ACGT", b"ACGGT"));
        assert!(differ_by_one_indel(b"ACGGT", b"ACGT"));
        assert!(differ_by_one_indel(b"ACGT", b"AT"));
        assert!(differ_by_one_indel(b"ACGT", b"TACGT"));
        assert!(differ_by_one_indel(b"ACGT", b"ACG"));
        // Inside a repeat, where the run could be written at several places.
        assert!(differ_by_one_indel(b"ACACACG", b"ACACG"));
        assert!(differ_by_one_indel(b"GAAAAT", b"GAAAAAAT"));

        assert!(!differ_by_one_indel(b"ACGT", b"ACGT"));
        assert!(!differ_by_one_indel(b"ACGT", b"ACCT"));
        // Two separate runs removed: the prefix and suffix leave a gap in the shorter.
        assert!(!differ_by_one_indel(b"AACGTT", b"ACGT"));
        // An insertion beside a substitution.
        assert!(!differ_by_one_indel(b"ACGT", b"AGGTT"));
    }

    /// **Each cell names how the wrong read is charged**, and only a genotype whose every
    /// carried allele is an indel away gets the unscaled charge. Alleles: the reference, a SNP
    /// one substitution from it, and an insertion one indel from it; the SNP and the insertion
    /// are neither from each other.
    #[test]
    fn a_cell_is_an_indel_only_when_every_carried_allele_is_an_indel_away() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"ACGGT"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let cells = table_over(&out, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0, 0]);
        let ref_and_snp = genotype_carrying(&table, &[1, 1, 0]);
        let snp_and_insertion = genotype_carrying(&table, &[0, 1, 1]);
        let hom_insertion = genotype_carrying(&table, &[0, 0, 2]);

        assert_eq!(
            cells.at(hom_ref, AlleleId(1)),
            WrongReadCharge::OneSubstitutionAway
        );
        assert_eq!(
            cells.at(hom_ref, AlleleId(2)),
            WrongReadCharge::OneIndelAway
        );
        assert_eq!(
            cells.at(hom_insertion, AlleleId(0)),
            WrongReadCharge::OneIndelAway
        );
        // The insertion seen under reference + SNP: an indel from one, neither from the other.
        assert_eq!(
            cells.at(ref_and_snp, AlleleId(2)),
            WrongReadCharge::OtherwiseDifferent
        );
        // The reference seen under SNP + insertion: a substitution from one, an indel from the
        // other — mixed, so the conservative charge.
        assert_eq!(
            cells.at(snp_and_insertion, AlleleId(0)),
            WrongReadCharge::OtherwiseDifferent
        );
        // The divisor is unchanged by the amendment: an indel is never spread.
        assert_eq!(WrongReadCharge::OneIndelAway.divisor(), NO_ERROR_SPREAD);
    }

    /// **The scale reaches substitution errors and not indel errors** (spec §12's twentieth
    /// test; §3.5 as amended 2026-10-21). One read on each allele of the previous fixture, at a
    /// scale of four, `εᵢ = e^qᵢ`. Each copy charges a read by the allele pair: a copy of `ACCT`
    /// gives a reference read `4ε/3` (one substitution, scaled and spread), a copy of `ACGGT`
    /// gives it `ε` (one insertion, unscaled), and `ACCT` and `ACGGT` give each other's reads `4ε`
    /// (neither, scaled and unspread). A copy of the read's own allele gives `1 − 4ε`.
    #[test]
    fn an_indel_error_is_charged_without_the_scale_and_a_substitution_with_it() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"ACGGT"]);
        let table = diploid(3);
        let supported = [
            observation(0, 0, 1, -5.0),
            observation(1, 0, 1, -6.0),
            observation(2, 0, 1, -7.0),
        ];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);
        let (reference, snp, insertion) = (float::exp(-5.0), float::exp(-6.0), float::exp(-7.0));

        let scored = row(&evidence, &alleles, &table, &calibrated(4.0));

        let hom_ref = genotype_carrying(&table, &[2, 0, 0]).get() as usize;
        let snp_and_insertion = genotype_carrying(&table, &[0, 1, 1]).get() as usize;
        let hom_insertion = genotype_carrying(&table, &[0, 0, 2]).get() as usize;
        let want_hom_ref =
            float::ln(1.0 - 4.0 * reference) + float::ln(4.0 * snp / 3.0) + float::ln(insertion);
        assert!((scored[hom_ref] - want_hom_ref).abs() < 1e-12);
        let want_snp_and_insertion = float::ln(0.5 * 4.0 * reference / 3.0 + 0.5 * reference)
            + float::ln(0.5 * (1.0 - 4.0 * snp) + 0.5 * 4.0 * snp)
            + float::ln(0.5 * 4.0 * insertion + 0.5 * (1.0 - 4.0 * insertion));
        assert!((scored[snp_and_insertion] - want_snp_and_insertion).abs() < 1e-12);
        // Under the insertion homozygote the reference read is one indel away (unscaled) and
        // the SNP read is not one indel from `ACGGT` (scaled, unspread).
        let want_hom_insertion =
            float::ln(reference) + float::ln(4.0 * snp) + float::ln(1.0 - 4.0 * insertion);
        assert!((scored[hom_insertion] - want_hom_insertion).abs() < 1e-12);

        let unscaled = row(&evidence, &alleles, &table, &uncalibrated());
        let want_unscaled_hom_ref =
            float::ln(1.0 - reference) + float::ln(snp / 3.0) + float::ln(insertion);
        assert!((unscaled[hom_ref] - want_unscaled_hom_ref).abs() < 1e-12);
    }

    /// **"Every carried allele", where the genotype carries two different indels.** An
    /// insertion `ACGGT` and a deletion `AT` are each one indel from the reference `ACGT`, so a
    /// reference read under the heterozygote of the two is an indel error — at ploidy two and at
    /// four. (The two alternatives are also one indel from each other: `ACGGT` less `CGG` is
    /// `AT`.)
    #[test]
    fn a_heterozygote_of_two_indels_charges_a_reference_read_unscaled() {
        let alleles = locus(&[b"ACGT", b"ACGGT", b"AT"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let insertion_and_deletion = genotype_carrying(&table, &[0, 1, 1]);
        assert_eq!(
            table_over(&out, &table).at(insertion_and_deletion, AlleleId(0)),
            WrongReadCharge::OneIndelAway
        );

        let tetraploid = GenotypeTable::build(Ploidy::try_new(4).expect("four is a ploidy"), 3);
        let mut tetraploid_out =
            vec![WrongReadCharge::default(); tetraploid.view().genotype_count() * 3];
        fill_wrong_read_charges(&alleles, &tetraploid.view(), &mut tetraploid_out);
        assert_eq!(
            table_over(&tetraploid_out, &tetraploid)
                .at(genotype_carrying(&tetraploid, &[0, 2, 2]), AlleleId(0)),
            WrongReadCharge::OneIndelAway
        );
    }

    /// An empty allele — a deletion projected with no anchor base — is one indel from any
    /// non-empty one, and not from itself.
    #[test]
    fn an_empty_allele_is_one_deletion_from_any_other() {
        assert!(differ_by_one_indel(b"", b"A"));
        assert!(differ_by_one_indel(b"ACG", b""));
        assert!(!differ_by_one_indel(b"", b""));
    }

    /// At a scale of one the unscaled charge and the scaled one are the same number to the last
    /// bit, which is what keeps a `--defaults` run byte-identical to the formula before the
    /// amendment.
    #[test]
    fn at_a_scale_of_one_the_minted_error_is_the_charged_error() {
        let calibration = ReadGroupCalibration::unscaled();
        for (q_sum, reads) in [(-6.9, 1u32), (-41.3, 7), (-0.0, 3), (-1.0e4, 300)] {
            assert_eq!(
                calibration.minted_error(q_sum, reads).to_bits(),
                calibration.charged_error(q_sum, reads).to_bits()
            );
        }
    }

    /// **The pooled leftover is added to every genotype alike**, so it cancels when the caller
    /// normalises and survives for the data likelihood, which compares loci. A row that dropped
    /// it would move no genotype call and every QUAL.
    #[test]
    fn the_pooled_leftover_shifts_every_genotype_by_the_same_amount() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(0, 0, 2, -6.0), observation(1, 0, 1, -7.0)];

        let without = row(
            &GenericSampleEvidence::new(&supported, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
        let with = row(
            &GenericSampleEvidence::new(&supported, -4.25, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );

        for (bare, pooled) in without.iter().zip(&with) {
            assert!((pooled - bare - (-4.25)).abs() < 1e-12);
        }
    }

    /// **A sample that showed nothing scores every genotype at zero, and no branch makes it
    /// so** — an empty sum is zero, so the prior decides alone (spec §3.3).
    #[test]
    fn a_sample_with_no_evidence_scores_every_genotype_at_zero() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);

        let scored = row(
            &GenericSampleEvidence::empty(),
            &alleles,
            &table,
            &uncalibrated(),
        );

        assert!(scored.iter().all(|&value| value == 0.0));
    }

    /// **The aggregation contract where it still holds exactly** (spec §12 test 9, as amended
    /// 2026-10-31).
    ///
    /// The merge folds every read showing one allele from one read group into a single
    /// observation with a count and a summed log error, from which only the geometric mean of
    /// the reads' errors comes back. **When every read in the fold carries the same quality,
    /// that mean is each read's own error**, so the fold must give exactly what the reads give
    /// one at a time — up to the order floating-point additions happen in, which
    /// [`WORST_AGGREGATION_RELATIVE`] bounds. Swept over read counts from 2 to 300, the three
    /// single-quality profiles (Phred 30, 93 and 1, the last above the cap at every scale here),
    /// three scales and two ploidies.
    ///
    /// **The per-read form is built by struct literal rather than through `new`**, because the
    /// constructor requires strictly ascending `(allele, read group)` pairs and the reads of one
    /// allele are rows sharing a pair. That is the merge's invariant, not the formula's.
    #[test]
    fn pooling_reads_of_one_quality_does_not_change_the_answer() {
        let alleles = locus(&[b"A", b"C"]);
        let mut worst_relative = 0.0_f64;
        let mut worst_where = String::new();
        for reads in [2usize, 3, 5, 8, 13, 20, 50, 120, 300] {
            for phred in [30u8, 93, 1] {
                let (worst, at) = fold_against_reads(&alleles, &vec![phred; reads]);
                if worst.relative > worst_relative {
                    worst_relative = worst.relative;
                    worst_where = format!("{reads} reads at Phred {phred}, {at}");
                }
            }
        }
        assert!(
            worst_relative <= WORST_AGGREGATION_RELATIVE,
            "pooling reads of one quality moved the answer by a relative {worst_relative}, past \
             {WORST_AGGREGATION_RELATIVE} — worst at {worst_where}"
        );
    }

    /// **What pooling reads of different quality costs**, measured (spec §2.3 as amended
    /// 2026-10-31).
    ///
    /// A copy of the read's own allele gives it `1 − ε`, and that wants each read's own `ε`
    /// where the fold carries only their geometric mean, which is far below the arithmetic one
    /// when qualities are mixed — the 93/1 alternation folds to `2 × 10⁻⁵` while half its reads
    /// sit at 0.79. So the fold scores such a pool as nearly error-free on the explained side,
    /// which is what the formula before the amendment did for every pool: **pooled, the
    /// amendment acts only where most of a pool's reads are poor.** The cap is the other
    /// source, and on this sweep the larger: it binds on single reads the fold averages below it.
    ///
    /// The bound is per read, because the gap is a per-read term summed:
    /// [`WORST_POOLING_COST_PER_READ`], measured on the 93/1 alternation.
    #[test]
    fn what_pooling_reads_of_different_quality_costs() {
        let alleles = locus(&[b"A", b"C"]);
        let mut worst_per_read = 0.0_f64;
        let mut worst_where = String::new();
        for reads in [2usize, 3, 5, 8, 13, 20, 50, 120, 300] {
            for profile in [MIXED_QUALITY_PROFILES[0], MIXED_QUALITY_PROFILES[1]] {
                let qualities: Vec<u8> = (0..reads).map(|at| profile(at, reads)).collect();
                let (worst, at) = fold_against_reads(&alleles, &qualities);
                if worst.per_read > worst_per_read {
                    worst_per_read = worst.per_read;
                    worst_where = format!("{reads} reads, {at}");
                }
            }
        }
        assert!(
            worst_per_read > 0.0,
            "pooling reads of mixed quality cost nothing, so this sweep pins nothing"
        );
        assert!(
            worst_per_read <= WORST_POOLING_COST_PER_READ,
            "pooling reads of mixed quality cost {worst_per_read} nats a read, past the \
             {WORST_POOLING_COST_PER_READ} measured — worst at {worst_where}"
        );
    }

    /// How far the fold sits from scoring the same reads one at a time, worst over three scales
    /// (one, 2.5 and 0.37), ploidy two and four, and every genotype: the relative gap and the
    /// absolute one per read. The reads all show the alternative allele, so every genotype has
    /// copies that explain them and, below the homozygote, copies that do not.
    fn fold_against_reads(alleles: &CandidateAlleles, qualities: &[u8]) -> (FoldGap, String) {
        let errors: Vec<f64> = qualities
            .iter()
            .map(|&phred| -f64::from(phred) / 10.0 * std::f64::consts::LN_10)
            .collect();
        let one_at_a_time: Vec<GenericObservation> =
            errors.iter().map(|&q| observation(1, 0, 1, q)).collect();
        let folded = [observation(
            1,
            0,
            qualities.len() as u32,
            errors.iter().sum(),
        )];

        let mut worst = FoldGap::default();
        let mut worst_where = String::new();
        for scale in [1.0_f64, 2.5, 0.37] {
            let calibration = calibrated(scale);
            for copies in [2u8, 4] {
                let table =
                    GenotypeTable::build(Ploidy::try_new(copies).expect("a fixture ploidy"), 2);
                let from_reads = row(
                    &GenericSampleEvidence {
                        class_rows: &[],
                        supported: &one_at_a_time,
                        unmatched_q_sum: 0.0,
                        partials: &[],
                    },
                    alleles,
                    &table,
                    &calibration,
                );
                let from_fold = row(
                    &GenericSampleEvidence::new(&folded, 0.0, &[]),
                    alleles,
                    &table,
                    &calibration,
                );
                for (genotype, (by_read, by_fold)) in from_reads.iter().zip(&from_fold).enumerate()
                {
                    let gap = (by_read - by_fold).abs();
                    let relative = gap / by_read.abs().max(by_fold.abs()).max(f64::MIN_POSITIVE);
                    let per_read = gap / qualities.len() as f64;
                    if relative > worst.relative || per_read > worst.per_read {
                        worst_where = format!(
                            "scale {scale}, ploidy {copies}, genotype {genotype}: {by_read} from \
                             the reads, {by_fold} from the fold"
                        );
                    }
                    worst.relative = worst.relative.max(relative);
                    worst.per_read = worst.per_read.max(per_read);
                }
            }
        }
        (worst, worst_where)
    }

    #[derive(Default)]
    struct FoldGap {
        relative: f64,
        per_read: f64,
    }

    /// How far pooling reads of one quality may move the answer, relative — floating-point
    /// summation order only, since the fold's geometric mean is then every read's own error. A
    /// read at a time accumulates per-read terms where the fold multiplies one term by the
    /// count, so the two round differently, and the count of units in the last place grows
    /// with depth while the relative size does not. Measured worst over the sweep: `4.3 × 10⁻¹⁴`,
    /// at 120 reads at Phred 30, scale 2.5 — `10⁻¹²` Phred in the units a genotype is decided in.
    const WORST_AGGREGATION_RELATIVE: f64 = 1.0e-13;

    /// The most pooling reads of mixed quality costs a read, in nats — see
    /// [`what_pooling_reads_of_different_quality_costs`]. Measured worst over the sweep: 0.690
    /// nats, on the 93/1 alternation under a genotype that carries none of the reads' allele —
    /// one at a time the cap binds on every Phred-1 read, while the fold's geometric mean sits
    /// far below it.
    const WORST_POOLING_COST_PER_READ: f64 = 0.70;

    /// The two mixed-quality profiles of [`QUALITY_PROFILES`]: a 93/1 alternation and a fall from
    /// 45 to 3.
    const MIXED_QUALITY_PROFILES: [fn(usize, usize) -> u8; 2] =
        [QUALITY_PROFILES[2], QUALITY_PROFILES[3]];

    /// Four quality shapes, as a function of a read's position and how many reads there are:
    /// all reads at Phred 30, all at Phred 93 (the highest the read preparation admits), a
    /// 93/1 alternation, and a monotone fall from 45 to 3. The all-equal profiles matter
    /// because they are where repeated addition of one value is least forgiving.
    const QUALITY_PROFILES: [fn(usize, usize) -> u8; 5] = [
        |_, _| 30,
        |_, _| 93,
        |at, _| if at % 2 == 0 { 93 } else { 1 },
        |at, reads| {
            let span = (reads - 1).max(1) as f64;
            (45.0 - 42.0 * (at as f64 / span)).round() as u8
        },
        // **Every read at Phred 1**, which is the only profile here whose *fold* is charged
        // more than an error of a half — 0.794 at a scale of one, 1.99 at 2.5 — and so the
        // only one on which [`MAX_CHARGED_ERROR`] binds. Every other profile's geometric mean
        // sits far below the cap even when single reads do not (the 93/1 alternation folds to
        // 2 × 10⁻⁵), so without this one no fixture can tell a capped charge from an uncapped
        // one.
        |_, _| 1,
    ];

    /// **Order independence** (spec §12 test 8): permuting the observations must not move a
    /// genotype's log-likelihood by more than the summation order costs.
    ///
    /// **Not "by a single bit", which is what §12 test 8 says and what this test used to be
    /// named for.** Permuting the observations *is* changing the summation order, so the two
    /// runs round differently — measured on this fixture, one unit in the last place at genotype
    /// 1. The specification is corrected.
    ///
    /// **The property that matters is that the row imposes no order of its own**, which is what
    /// makes a run reproducible at any worker count: the caller always hands it the merge's
    /// order, and the row must not sort, bucket or re-group behind that.
    #[test]
    fn permuting_the_observations_moves_a_row_only_by_what_the_order_costs() {
        let alleles = locus(&[b"A", b"C", b"AT"]);
        let table = diploid(3);
        let calibration = calibrated(1.7);

        let forward = [
            observation(0, 0, 3, -0.3),
            observation(1, 0, 7, -19.25),
            observation(2, 1, 2, -1e-9),
        ];
        let mut reversed = forward;
        reversed.reverse();

        let scored = row(
            &GenericSampleEvidence::new(&forward, -2.5, &[]),
            &alleles,
            &table,
            &calibration,
        );
        let permuted = row(
            &GenericSampleEvidence {
                class_rows: &[],
                supported: &reversed,
                unmatched_q_sum: -2.5,
                partials: &[],
            },
            &alleles,
            &table,
            &calibration,
        );

        // The bound is the same relative one the aggregation sweep measured, so the two
        // properties are quoted on one scale rather than two.
        for (genotype, (a, b)) in scored.iter().zip(&permuted).enumerate() {
            let relative = (a - b).abs() / a.abs().max(b.abs()).max(f64::MIN_POSITIVE);
            assert!(
                relative <= WORST_AGGREGATION_RELATIVE,
                "genotype {genotype}: {a} forward, {b} reversed, a relative {relative} apart"
            );
        }
    }

    /// **The production differential** — the whole claim of the SNP/indel closed form, and the
    /// reason it is not merely "a formula that looks right".
    ///
    /// ng's row and production's `standard_log_likelihood` are the same closed form with two
    /// recorded changes: production carries a multinomial coefficient that ng drops (spec §3.4),
    /// and ng divides a wrong read's error mass by three where production divides by nothing
    /// (spec §3.5). Add the coefficient back and take the spread out, and the two must agree —
    /// **every difference attributed, none unexplained.**
    ///
    /// **Four differences, not two.** The fourth is spec §3.3's amendment of 2026-10-31: ng
    /// scores a read as the average over the genotype's copies, `1 − ε` from a copy of its own
    /// allele and `ε/m` from any other, with `ε` capped at a half, where both production and ng
    /// before it scored `k/P` for an explained read and `ε/m` for a wrong one. It is written out
    /// below in closed form, from the fixture's numbers and not from the row. The third is why
    /// this runs at a scale that is not one: production has no calibration at all, so ng's `n·log scale` on the error side has to
    /// come back out too. At a defaulted calibration that term is exactly zero and the whole
    /// reconciliation is blind to it — which is how a mutation deleting `log scale` outright
    /// survived every test in this file, at a cost of 372.84 nats on a four-allele fixture.
    ///
    /// **The spread comes out of the table rather than out of a literal `n · ln 3`**, and the
    /// coefficient's `ln(n!)` is written here rather than borrowed from production's table.
    /// Either shortcut would let the comparison agree with itself: the first passes with the
    /// whole error-spread step deleted and the value hardcoded, which is the shape a test of the
    /// error-spread table once shipped and had to repair; the second cancels a wrong table entry on
    /// both sides.
    ///
    /// **Production's side is frozen since production was deleted.** What
    /// `var_calling::per_group_merger::standard_log_likelihood` returned for each of the six
    /// genotypes of this fixture — the three supported rows as its per-allele summaries, the
    /// unmatched `q_sum` as its `other` row, three alleles, ploidy 2 — was recorded at commit
    /// `d9e7b076` and is [`PRODUCTION_ROW`] below, as bit patterns.
    #[test]
    fn ng_and_production_agree_once_the_two_recorded_changes_are_undone() {
        /// Production's log-likelihood for each genotype of the fixture, in the table's genotype
        /// order (`0/0, 0/1, 1/1, 0/2, 1/2, 2/2`), as recorded at commit `d9e7b076`.
        const PRODUCTION_ROW: [u64; 6] = [
            0xc03d_0000_0000_0000,
            0xc02a_5b49_e024_95e8,
            0xc02b_0000_0000_0000,
            0xc039_6779_f28c_d3fe,
            0xc01a_cda7_2295_0763,
            0xc038_4000_0000_0000,
        ];

        /// `ln(n!)`, written here rather than borrowed from production's table.
        ///
        /// Production's own `ln_factorial` would cancel on both sides of the comparison, so a
        /// wrong entry in its table would be invisible to this test — which is the whole thing
        /// a differential is for.
        fn ln_factorial(n: u64) -> f64 {
            (2..=n).map(|i| float::ln(i as f64)).sum()
        }

        let alleles = locus(&[b"A", b"C", b"G"]);
        let table = diploid(3);
        let view = table.view();

        // One read group, so ng's per-(allele, read group) rows line up with production's
        // per-allele ones. Awkward counts and qualities on purpose.
        let supported = [
            observation(0, 0, 11, -3.5),
            observation(1, 0, 4, -19.0),
            observation(2, 0, 2, -8.25),
        ];
        let unmatched = -1.75;
        let evidence = GenericSampleEvidence::new(&supported, unmatched, &[]);

        // **A read-group scale that is not one**, because production has none and a row that
        // dropped `log scale` altogether would otherwise reconcile perfectly: at a defaulted
        // calibration `log scale` is exactly zero, so three of this file's hand-computed tests
        // used to be blind to it. Measured worst case for that mutation, on a four-allele
        // fixture at scale 0.37: 372.84 nats, about 1,620 Phred, with every test green.
        let scale = 2.5_f64;
        let log_scale = float::ln(scale);
        let spread_values = spreads(&alleles, &table);
        let spread_table = WrongReadChargeTable::over(&spread_values, &view);
        let mut ours = vec![LogProb(f64::NAN); view.genotype_count()];
        genotype_log_likelihood_row(
            &evidence,
            &alleles,
            &view,
            ReadGroupParameters::uncontaminated(&calibrated(scale)),
            spread_table,
            &mut GenericRowScratch::default(),
            &mut ours,
        );

        let mut compared = 0usize;
        for (genotype, ours) in ours.iter().enumerate() {
            let counts = &view.genotype_allele_counts()[genotype * 3..(genotype + 1) * 3];
            // Production took the genotype as a multiset of allele indices, one per copy.
            let as_copies: Vec<u8> = counts
                .iter()
                .enumerate()
                .flat_map(|(allele, &copies)| std::iter::repeat_n(allele as u8, copies as usize))
                .collect();
            let theirs = f64::from_bits(PRODUCTION_ROW[genotype]);

            // The coefficient production carries and ng drops, in closed form.
            let carried_reads: u64 = counts
                .iter()
                .enumerate()
                .filter(|&(_, &copies)| copies > 0)
                .map(|(allele, _)| u64::from(supported[allele].num_reads))
                .sum();
            let coefficient = ln_factorial(carried_reads)
                - counts
                    .iter()
                    .enumerate()
                    .filter(|&(_, &copies)| copies > 0)
                    .map(|(allele, _)| ln_factorial(u64::from(supported[allele].num_reads)))
                    .sum::<f64>();

            // The spread ng subtracts and production does not — taken from the table, whose
            // entries are `m` itself, so the logarithm is taken here rather than stored.
            let spread_effect: f64 = supported
                .iter()
                .filter(|o| counts[usize::from(o.allele.get())] == 0)
                .map(|o| {
                    f64::from(o.num_reads)
                        * float::ln(
                            spread_table
                                .at(GenotypeIdx(genotype as u32), o.allele)
                                .divisor(),
                        )
                })
                .sum();

            // Production charges a wrong read its bare `q_sum`; ng charges it
            // `q_sum + n·log scale`. Taking the scale back out is the third and last difference.
            // (Spec §3.5's 2026-10-21 amendment leaves the scale off an indel error; this fixture
            // is substitutions only, so no cell reaches that case, and the filter keeps the
            // reconciliation right if one ever does.)
            let scale_effect: f64 = supported
                .iter()
                .filter(|o| counts[usize::from(o.allele.get())] == 0)
                .filter(|o| {
                    spread_table
                        .at(GenotypeIdx(genotype as u32), o.allele)
                        .is_scaled()
                })
                .map(|o| f64::from(o.num_reads) * log_scale)
                .sum();

            // The amendment, per observation: what the averaged, capped form gives the reads
            // against what the form before it gave them. Every allele pair here is one
            // substitution apart, so every charge is scaled and spread over three.
            let amendment_effect: f64 = supported
                .iter()
                .map(|o| {
                    let observed = usize::from(o.allele.get());
                    let error = scale * float::exp(o.q_sum / f64::from(o.num_reads));
                    let capped = error.min(MAX_CHARGED_ERROR);
                    let averaged: f64 = counts
                        .iter()
                        .enumerate()
                        .map(|(carried, &copies)| {
                            let share = f64::from(copies) / 2.0;
                            share
                                * if carried == observed {
                                    1.0 - capped
                                } else {
                                    capped / ERROR_SPREAD_BASES
                                }
                        })
                        .sum();
                    let before = if counts[observed] > 0 {
                        f64::from(counts[observed]) / 2.0
                    } else {
                        error / ERROR_SPREAD_BASES
                    };
                    f64::from(o.num_reads) * (float::ln(averaged) - float::ln(before))
                })
                .sum();

            let reconciled =
                ours.get() - amendment_effect + coefficient + spread_effect - scale_effect;
            assert!(
                (reconciled - theirs).abs() < 1e-9,
                "genotype {genotype} ({as_copies:?}): ng {} − amendment {amendment_effect} + \
                 coefficient {coefficient} + spread {spread_effect} − scale {scale_effect} = \
                 {reconciled}, production {theirs}",
                ours.get()
            );
            compared += 1;
        }
        assert_eq!(
            compared, 6,
            "a diploid over three alleles has six genotypes"
        );
    }

    /// The spread is not zero in that fixture, so the reconciliation is moving a real number.
    ///
    /// **It does not follow that the differential would fail if the fill returned zero
    /// everywhere**, and an earlier version of this comment claimed it would: the differential
    /// adds back the same table value it subtracts, so a uniformly zero table cancels on both
    /// sides. What catches a constant fill is the error-spread table's own class
    /// tests, and
    /// `a_wrong_read_that_could_not_be_a_misread_takes_no_spread` above.
    #[test]
    fn the_spread_is_not_zero_in_the_production_differentials_fixture() {
        let alleles = locus(&[b"A", b"C", b"G"]);
        let table = diploid(3);
        let out = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0, 0]);

        assert_eq!(
            table_over(&out, &table).at(hom_ref, AlleleId(1)).divisor(),
            ERROR_SPREAD_BASES
        );
    }

    /// **What a wrongly explained read is charged in log space**, which is what the row's own
    /// fixtures hand-compute against. It is derived from the stored constant rather than
    /// transcribed, so the two cannot drift — the size test above admits any value within
    /// 5 × 10⁻⁵ of 1.0986, a band a typo in the fifth decimal fits inside.
    ///
    /// **The table stored this and now stores `ERROR_SPREAD_BASES` instead** (owner,
    /// 2026-08-24). The logarithm survives only here, in the fixtures that state spec §3.3's
    /// log-space form by hand.
    ///
    /// **The literal is libm's `ln 3`, one unit below the correctly rounded `…109_7`**, because
    /// the test below ties it to [`crate::float::ln`] exactly. Do not round it back.
    const LOG_SPREAD: f64 = 1.098_612_288_668_109_6;

    #[test]
    fn the_log_spread_the_fixtures_use_is_the_logarithm_of_what_the_table_stores() {
        assert_eq!(LOG_SPREAD, float::ln(ERROR_SPREAD_BASES));
        assert_eq!(NO_ERROR_SPREAD, 1.0);
        assert_eq!(float::ln(NO_ERROR_SPREAD), 0.0);
    }

    /// **At a scale of three the calibration and the spread cancel exactly**, so a wrongly
    /// explained read is charged its `q_sum` and nothing else. That is a term-by-term statement
    /// about the scale which does not restate `f64::ln`; the reads a homozygote explains add
    /// `n·ln(1 − 3ε)` beside it, and that is taken off first.
    ///
    /// A row that dropped the scale charges `q_sum − n·ln 3` here instead. Every fixture with a
    /// scale other than one that came before this compared the row against *itself* under a fold
    /// or a permutation, where the scale cancels — so a review mutation deleting the term outright
    /// survived the whole file.
    #[test]
    fn at_a_scale_of_three_the_calibration_cancels_the_spread() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(0, 0, 2, -6.0), observation(1, 0, 1, -7.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let scored = row(&evidence, &alleles, &table, &calibrated(3.0));

        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let explained_reference = 2.0 * float::ln(1.0 - 3.0 * float::exp(-3.0));
        let explained_alternative = float::ln(1.0 - 3.0 * float::exp(-7.0));

        assert!(
            (scored[hom_ref] - explained_reference - -7.0).abs() < 1e-12,
            "the wrongly explained read is charged {}, not its own q_sum",
            scored[hom_ref] - explained_reference
        );
        assert!(
            (scored[hom_alt] - explained_alternative - -6.0).abs() < 1e-12,
            "the two wrongly explained reads are charged {}, not their own q_sum",
            scored[hom_alt] - explained_alternative
        );
    }

    /// **Two read groups a hundredfold apart, and which one the wrong reads came from changes the
    /// genotype called.** Five good reference reads, `ε = e⁻⁶`, and two alternative reads with a
    /// summed log error of −2. From a group at scale one the two are charged `e⁻¹ = 0.37` each and
    /// the reference homozygote wins; from a group at scale 0.01 they are charged 0.0037 and the
    /// heterozygote wins. A row ignoring the scale calls the same genotype both times.
    #[test]
    fn which_read_group_the_wrong_reads_came_from_changes_the_call() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let calibration = vec![
            ReadGroupCalibration {
                scale: 0.01,
                provenance: Provenance::FittedHere,
                scale_standard_error: None,
            },
            ReadGroupCalibration::unscaled(),
        ];
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let reference = float::exp(-6.0);
        let expected = |alternative: f64| {
            let reference_read = |own: f64| own * (1.0 - reference) + (1.0 - own) * reference / 3.0;
            let alternative_read =
                |own: f64| own * (1.0 - alternative) + (1.0 - own) * alternative / 3.0;
            [0.0, 0.5, 1.0].map(|alternative_share| {
                5.0 * float::ln(reference_read(1.0 - alternative_share))
                    + 2.0 * float::ln(alternative_read(alternative_share))
            })
        };

        for (alternative_group, alternative, winner) in [
            (1, float::exp(-1.0), hom_ref),
            (0, 0.01 * float::exp(-1.0), het),
        ] {
            let supported = [
                observation(0, 1, 5, -30.0),
                observation(1, alternative_group, 2, -2.0),
            ];
            let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);
            let scored = row(&evidence, &alleles, &table, &calibration);

            let [want_hom_ref, want_het, want_hom_alt] = expected(alternative);
            assert!((scored[hom_ref] - want_hom_ref).abs() < 1e-12);
            assert!((scored[het] - want_het).abs() < 1e-12);
            assert!((scored[hom_alt] - want_hom_alt).abs() < 1e-12);
            assert!(
                (0..3).all(|genotype| genotype == winner || scored[winner] > scored[genotype]),
                "with the alternative reads from group {alternative_group}, genotype {winner} \
                 should win: {scored:?}"
            );
        }
    }

    /// **The copy share is the genotype's own ploidy**, term by term at four copies — the one
    /// thing a diploid fixture cannot say. Three reference reads at `ε₀ = e⁻²` and one alternative
    /// read at `ε₁ = e⁻⁷`; a genotype with `k` alternative copies gives a reference read
    /// `(4 − k)/4·(1 − ε₀) + k/4·ε₀/3` and the alternative read `k/4·(1 − ε₁) + (4 − k)/4·ε₁/3`.
    ///
    /// A row reading the copy share off a hardcoded ploidy of two returns **positive**
    /// log-probabilities here and reorders the genotypes. The aggregation sweep does not see it,
    /// because it compares a tetraploid row against another tetraploid row.
    #[test]
    fn the_copy_share_is_the_genotypes_own_ploidy() {
        let alleles = locus(&[b"A", b"C"]);
        let table = GenotypeTable::build(Ploidy::try_new(4).expect("four is a ploidy"), 2);
        let supported = [observation(0, 0, 3, -6.0), observation(1, 0, 1, -7.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let scored = row(&evidence, &alleles, &table, &uncalibrated());
        let at = |copies: &[u32]| scored[genotype_carrying(&table, copies).get() as usize];
        let (reference, alternative) = (float::exp(-2.0), float::exp(-7.0));

        for alternative_copies in 0..=4u32 {
            let share = f64::from(alternative_copies) / 4.0;
            let want = 3.0 * float::ln((1.0 - share) * (1.0 - reference) + share * reference / 3.0)
                + float::ln(share * (1.0 - alternative) + (1.0 - share) * alternative / 3.0);
            let got = at(&[4 - alternative_copies, alternative_copies]);
            assert!(
                (got - want).abs() < 1e-12,
                "{alternative_copies} alternative copies: {got}, not {want}"
            );
        }
        assert!(
            scored.iter().all(|&value| value < 0.0),
            "a log-probability cannot be positive: {scored:?}"
        );
    }

    /// **A wrongly explained read that could not have been a misread takes no spread, and the row
    /// has to read that out of the table.** Every row fixture before this one used single-base
    /// alleles, where every pair is one substitution apart — so the whole table could be replaced
    /// by the constant `LOG_SPREAD` and every test still passed. **That is the gate this
    /// step set for the production differential, still open one level down in the row itself.**
    ///
    /// Here the locus carries a deletion. Against the reference homozygote the substitution allele
    /// takes `ln 3` and the deletion takes nothing; against the deletion homozygote *neither*
    /// wrong read is one substitution away, so the charge is the two `q_sum`s alone, beside what
    /// the deletion reads it explains add.
    #[test]
    fn a_wrong_read_that_could_not_be_a_misread_takes_no_spread() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let supported = [observation(1, 0, 2, -4.0), observation(2, 0, 3, -5.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let scored = row(&evidence, &alleles, &table, &uncalibrated());
        let at = |copies: &[u32]| scored[genotype_carrying(&table, copies).get() as usize];

        assert!((at(&[2, 0, 0]) - (-4.0 - 2.0 * LOG_SPREAD - 5.0)).abs() < 1e-12);
        // The deletion homozygote explains the three deletion reads, `3·ln(1 − e^(−5/3))`, and
        // charges the two others their `q_sum` with no spread.
        let explained = 3.0 * float::ln(1.0 - float::exp(-5.0 / 3.0));
        assert!(
            (at(&[0, 0, 2]) - explained - -4.0).abs() < 1e-12,
            "a genotype whose every wrong read is an indel away is charged {}, not −4",
            at(&[0, 0, 2]) - explained
        );
    }

    /// An wrong-read charge table filled at another locus's stride must not reach the row: its lookups
    /// would return real numbers off the wrong rows.
    #[test]
    #[should_panic(expected = "belongs to a different locus")]
    fn an_error_spread_table_from_another_locus_is_a_caller_bug() {
        let wide = locus(&[b"A", b"C", b"G"]);
        let wide_table = diploid(3);
        let wide_view = wide_table.view();
        let spread_values = spreads(&wide, &wide_table);

        let narrow = locus(&[b"A", b"C"]);
        let narrow_table = diploid(2);
        let narrow_view = narrow_table.view();
        let mut out = vec![LogProb(f64::NAN); narrow_view.genotype_count()];

        genotype_log_likelihood_row(
            &GenericSampleEvidence::empty(),
            &narrow,
            &narrow_view,
            ReadGroupParameters::uncontaminated(&uncalibrated()),
            WrongReadChargeTable::over(&spread_values, &wide_view),
            &mut GenericRowScratch::default(),
            &mut out,
        );
    }

    /// An observation naming an allele the locus is not called over reaches the copy counts before
    /// it reaches the table, and would index a neighbouring genotype's count — a real number and a
    /// wrong one. The row says so first.
    #[test]
    #[should_panic(expected = "an observation names allele 3, past the 3")]
    fn an_observation_naming_an_allele_the_locus_lacks_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C", b"G"]);
        let table = diploid(3);
        let supported = [observation(3, 0, 4, -3.0)];

        let _ = row(
            &GenericSampleEvidence {
                class_rows: &[],
                supported: &supported,
                unmatched_q_sum: 0.0,
                partials: &[],
            },
            &alleles,
            &table,
            &uncalibrated(),
        );
    }

    /// A buffer longer than the table it is wrapped against admits a genotype index that should
    /// have been out of range — the case [`WrongReadChargeTable`]'s own documentation names, and
    /// which only the *fill*'s length check was tested for.
    #[test]
    #[should_panic(expected = "holds 6 entries, not 8")]
    fn a_buffer_longer_than_its_table_cannot_be_wrapped() {
        let table = diploid(2);
        let values = vec![WrongReadCharge::default(); 8];

        let _ = WrongReadChargeTable::over(&values, &table.view());
    }

    #[test]
    #[should_panic(expected = "a row holds one entry per candidate genotype")]
    fn a_row_of_the_wrong_length_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let mut out = vec![LogProb(0.0); 2];

        genotype_log_likelihood_row(
            &GenericSampleEvidence::empty(),
            &alleles,
            &view,
            ReadGroupParameters::uncontaminated(&uncalibrated()),
            WrongReadChargeTable::over(&spread_values, &view),
            &mut GenericRowScratch::default(),
            &mut out,
        );
    }

    #[test]
    #[should_panic(expected = "has no calibration")]
    fn an_observation_from_an_uncalibrated_read_group_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(1, 9, 1, -7.0)];

        let _ = row(
            &GenericSampleEvidence::new(&supported, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
        );
    }

    /// **The fill refuses an observation naming an allele the locus is not called over**, on its
    /// own rather than through the assembly that follows it.
    ///
    /// The two halves are separate public functions now, and a caller may hold a fill's results
    /// across the loop's passes — so the fill has to refuse the shapes it cannot cache, rather
    /// than leaving that to whoever assembles a row from them.
    #[test]
    #[should_panic(expected = "an observation names allele 3, past the 3")]
    fn the_fill_refuses_an_observation_naming_an_allele_the_locus_lacks() {
        let alleles = locus(&[b"A", b"C", b"G"]);
        let supported = [observation(3, 0, 4, -3.0)];
        let calibration = uncalibrated();

        fill_generic_emissions(
            &GenericSampleEvidence::new(&supported, 0.0, &[]),
            &alleles,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut GenericRowScratch::default(),
        );
    }

    /// **An assembly reading a cache filled at another locus is refused**, and it is the failure the
    /// split introduces: every emission it reads is a real number from the wrong locus.
    #[test]
    #[should_panic(expected = "the fill and this assembly are for different loci")]
    fn an_assembly_over_another_locuss_emissions_is_a_caller_bug() {
        let wide = locus(&[b"A", b"C", b"G"]);
        let narrow = locus(&[b"A", b"C"]);
        let narrow_table = diploid(2);
        let narrow_view = narrow_table.view();
        let spread_values = spreads(&narrow, &narrow_table);
        let calibration = uncalibrated();
        let mut scratch = GenericRowScratch::default();

        fill_generic_emissions(
            &GenericSampleEvidence::empty(),
            &wide,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut scratch,
        );
        let mut out = vec![LogProb(f64::NAN); narrow_view.genotype_count()];
        assemble_genotype_log_likelihood_row(
            &GenericSampleEvidence::empty(),
            &narrow_view,
            ReadGroupParameters::uncontaminated(&calibration),
            WrongReadChargeTable::over(&spread_values, &narrow_view),
            &scratch,
            &mut out,
        );
    }

    /// **And an assembly reading a cache filled for another *sample*** — the same locus, a different
    /// row. With one cache per scratch row this is what a driver that walked the rows out of
    /// step would produce, and every charged error it reads belongs to somebody else.
    #[test]
    #[should_panic(expected = "the fill and this assembly are for different samples")]
    fn an_assembly_over_another_samples_emissions_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let calibration = uncalibrated();
        let mut scratch = GenericRowScratch::default();

        let filled = [observation(0, 0, 4, -3.0), observation(1, 0, 4, -3.0)];
        fill_generic_emissions(
            &GenericSampleEvidence::new(&filled, 0.0, &[]),
            &alleles,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut scratch,
        );

        let folded = [observation(0, 0, 4, -3.0)];
        let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
        assemble_genotype_log_likelihood_row(
            &GenericSampleEvidence::new(&folded, 0.0, &[]),
            &view,
            ReadGroupParameters::uncontaminated(&calibration),
            WrongReadChargeTable::over(&spread_values, &view),
            &scratch,
            &mut out,
        );
    }

    /// **The fill and the assembly together are the whole row**, and this is what says the split
    /// moved no arithmetic: the composed function's answer is the two halves called in order.
    #[test]
    fn the_composed_row_is_its_two_halves_called_in_order() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let calibration = uncalibrated();
        let supported = [observation(0, 0, 6, -4.0), observation(1, 0, 2, -3.0)];
        let evidence = GenericSampleEvidence::new(&supported, -1.5, &[]);

        let mut composed = vec![LogProb(f64::NAN); view.genotype_count()];
        genotype_log_likelihood_row(
            &evidence,
            &alleles,
            &view,
            ReadGroupParameters::uncontaminated(&calibration),
            WrongReadChargeTable::over(&spread_values, &view),
            &mut GenericRowScratch::default(),
            &mut composed,
        );

        let mut scratch = GenericRowScratch::default();
        fill_generic_emissions(
            &evidence,
            &alleles,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut scratch,
        );
        let mut apart = vec![LogProb(f64::NAN); view.genotype_count()];
        assemble_genotype_log_likelihood_row(
            &evidence,
            &view,
            ReadGroupParameters::uncontaminated(&calibration),
            WrongReadChargeTable::over(&spread_values, &view),
            &scratch,
            &mut apart,
        );

        assert_eq!(
            composed, apart,
            "the two halves called in order are the composed row, to the bit"
        );
        assert!(
            composed.iter().all(|value| value.0.is_finite()),
            "and the fixture actually scored something: {composed:?}"
        );
    }

    /// **One emission cache, two contaminant frequency tables, two different rows — and the
    /// same table twice gives the same row.** This is the property the loop rests on: with
    /// contamination on the assembly runs again at every pass against a table that has moved,
    /// and nothing it reads may have been consumed by the assembly before it.
    ///
    /// **The uncontaminated version of this test could not fail** and is what stood here first:
    /// `assemble_genotype_log_likelihood_row` takes the cache by shared reference and
    /// `GenericRowScratch` has no interior mutability, so calling it twice with identical
    /// arguments returns identical rows whatever the body does. What makes it a test is the pair
    /// of *different* tables — it says the second assembly really read the second one, which is
    /// the half a repeatability check cannot see.
    #[test]
    fn one_fill_assembles_two_different_rows_from_two_frequency_tables() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let calibration = uncalibrated();
        let supported = [observation(0, 0, 6, -4.0), observation(1, 0, 2, -3.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let mut scratch = GenericRowScratch::default();
        fill_generic_emissions(
            &evidence,
            &alleles,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut scratch,
        );

        // **One fraction per calibration**, which `ReadGroupParameters::new` checks: the
        // fixture's `uncalibrated()` covers four read groups even though this sample uses one.
        let fractions = vec![crate::calling::likelihood::ContaminationView {
            fraction: 0.2,
            markers_with_reads: 1_000,
            reads_on_markers: 9_000,
            source: crate::parameter_estimation::joint::contamination::ContaminationSource::ThisReadGroupsReads,
        }; calibration.len()];
        let one_batch = vec![crate::types::BatchId::ALL_TOGETHER; calibration.len()];
        let frozen = crate::calling::likelihood::FrozenContamination::new(
            &fractions,
            crate::types::BatchOfEachReadGroup(&one_batch),
            1,
        );
        let assemble = |frequencies: &[f64]| {
            let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
            assemble_genotype_log_likelihood_row(
                &evidence,
                &view,
                crate::calling::likelihood::ReadGroupParameters::new(
                    &calibration,
                    frozen.with_frequencies(frequencies, 2),
                ),
                WrongReadChargeTable::over(&spread_values, &view),
                &scratch,
                &mut out,
            );
            out
        };

        // The contaminating population almost all reference, then almost all alternative.
        let mostly_reference = assemble(&[0.99, 0.01]);
        let mostly_alternative = assemble(&[0.01, 0.99]);
        assert_ne!(
            mostly_reference, mostly_alternative,
            "one emission cache assembled against two contaminating populations must give two \
             rows; the same row twice means the second assembly did not read the table"
        );
        assert_eq!(
            mostly_reference,
            assemble(&[0.99, 0.01]),
            "and the same table twice gives the same row — nothing the assembly reads is \
             consumed by it"
        );
        assert!(
            mostly_reference.iter().all(|value| value.0.is_finite()),
            "and the fixture actually scored something: {mostly_reference:?}"
        );
    }

    /// **Assembling twice over one fill gives the same row twice** — the repeatability half, on
    /// the uncontaminated path, where there is no table to vary.
    #[test]
    fn assembling_twice_over_one_fill_gives_the_same_row_twice() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let calibration = uncalibrated();
        let supported = [observation(0, 0, 6, -4.0), observation(1, 0, 2, -3.0)];
        let partials = [partial(&[(0_u16, 1_u16)], b"A", 3, -6.0)];
        let evidence = GenericSampleEvidence::new(&supported, -1.5, &partials);

        let mut scratch = GenericRowScratch::default();
        fill_generic_emissions(
            &evidence,
            &alleles,
            ReferenceBesideLocus::NONE,
            crate::calling::likelihood::ReadGroupCalibrations::over(&calibration),
            &mut scratch,
        );
        let assemble = |scratch: &GenericRowScratch| {
            let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
            assemble_genotype_log_likelihood_row(
                &evidence,
                &view,
                ReadGroupParameters::uncontaminated(&calibration),
                WrongReadChargeTable::over(&spread_values, &view),
                scratch,
                &mut out,
            );
            out
        };
        assert_eq!(assemble(&scratch), assemble(&scratch));
    }

    // ---- the contamination mixture ----

    /// How far the mixture at no contamination may sit from spec §3.3's own arithmetic,
    /// **relative**, over the sweep below — rounding only, since at `c = 0` the mixture is
    /// `1 · own + 0`. A relative bound rather than a unit-in-the-last-place count, for the reason
    /// spec §2.3 gives: a rounding of a sum grows with depth, its relative size does not.
    const MIXTURE_AT_ZERO_RELATIVE_TOLERANCE: f64 = 2.0e-14;

    /// **Spec §3.3's formula, written out again independently of the row** — the oracle the
    /// mixture is checked against at zero contamination.
    ///
    /// A read's chance under a genotype is the average over its copies: `1 − ε` from a copy of
    /// the read's own allele, and from a copy of any other allele the pair's charge — `ε/3` one
    /// substitution away, the unscaled minted error one indel away, `ε` otherwise — with both
    /// errors capped at [`MAX_CHARGED_ERROR`] (spec §3.3 as amended 2026-10-31, §3.5 as amended
    /// 2026-10-21). It is deliberately not a call into the row under a flag — a shared
    /// implementation would agree with itself whatever either of them did — and **it classifies
    /// each allele pair from the bases** with [`differ_by_one_substitution`] and
    /// [`differ_by_one_indel`], where the row reads the charge table's homozygote rows, so a
    /// table filled or read wrongly shows here.
    fn plain_log_likelihood_row(
        evidence: &GenericSampleEvidence<'_>,
        alleles: &CandidateAlleles,
        table: &GenotypeTable,
        calibration: &[ReadGroupCalibration],
    ) -> Vec<f64> {
        let view = table.view();
        let allele_count = view.allele_count();
        let ploidy = f64::from(view.ploidy().get());
        let counts = view.genotype_allele_counts();
        let bases: Vec<&[u8]> = alleles.iter().collect();

        (0..view.genotype_count())
            .map(|genotype| {
                let mut total = evidence.unmatched_q_sum;
                for observation in evidence.supported {
                    let observed = usize::from(observation.allele.get());
                    let read_group = calibration[observation.read_group.get() as usize];
                    let charged = read_group
                        .charged_error(observation.q_sum, observation.num_reads)
                        .min(MAX_CHARGED_ERROR);
                    let minted = read_group
                        .minted_error(observation.q_sum, observation.num_reads)
                        .min(MAX_CHARGED_ERROR);
                    let own: f64 = (0..allele_count)
                        .map(|carried| {
                            let share =
                                f64::from(counts[genotype * allele_count + carried]) / ploidy;
                            let from_this_copy = if carried == observed {
                                1.0 - charged
                            } else if differ_by_one_substitution(bases[observed], bases[carried]) {
                                charged / ERROR_SPREAD_BASES
                            } else if differ_by_one_indel(bases[observed], bases[carried]) {
                                minted
                            } else {
                                charged
                            };
                            share * from_this_copy
                        })
                        .sum();
                    total += f64::from(observation.num_reads) * float::ln(own);
                }
                total
            })
            .collect()
    }

    /// **Spec §12's eleventh test: the mixture is the plain formula at zero, and there is no
    /// `c == 0` branch making it so.**
    ///
    /// The row runs its one shipped code path with every fraction at zero; the oracle runs spec
    /// §3.3 on its own. They agree to [`MIXTURE_AT_ZERO_RELATIVE_TOLERANCE`], which is what lets
    /// contamination default on: a clean cohort is untouched by the default.
    ///
    /// **What this test fails on, beyond a wrong number.** It fails if the cap is taken off or
    /// moved — every read at Phred 1 folds to a charged error of 0.794 at a scale of one and 1.99
    /// at 2.5, both above it — if a copy of the read's own allele stops giving `1 − ε`, or if a
    /// pair's charge is read off the wrong homozygote.
    #[test]
    fn the_mixture_at_no_contamination_is_the_plain_formula() {
        let loci = [
            &[&b"ACGT"[..], &b"ACCT"[..]][..],
            &[&b"ACGT"[..], &b"ACCT"[..], &b"AGGT"[..]][..],
            &[&b"ACGT"[..], &b"ACCT"[..], &b"AT"[..], &b"ACGTT"[..]][..],
        ];

        let mut worst_relative = 0.0_f64;
        let mut worst_where = String::new();
        let mut compared = 0usize;

        for bases in loci {
            let alleles = locus(bases);
            let allele_count = bases.len();
            for reads in [1usize, 4, 37, 300] {
                for profile in QUALITY_PROFILES {
                    let q_sum: f64 = (0..reads)
                        .map(|at| -f64::from(profile(at, reads)) / 10.0 * std::f64::consts::LN_10)
                        .sum();
                    // One observation on the reference and one on the last alternative, so
                    // every genotype has both an explained and a wrong read to charge.
                    let supported = [
                        observation(0, 0, reads as u32, q_sum),
                        observation((allele_count - 1) as u16, 1, reads as u32, q_sum),
                    ];
                    let evidence = GenericSampleEvidence::new(&supported, -1.75, &[]);

                    for scale in [1.0_f64, 2.5, 0.37] {
                        let calibration = calibrated(scale);
                        for copies in [2u8, 4] {
                            let table = GenotypeTable::build(
                                Ploidy::try_new(copies).expect("a fixture ploidy"),
                                allele_count,
                            );
                            let mixed = row(&evidence, &alleles, &table, &calibration);
                            let plain =
                                plain_log_likelihood_row(&evidence, &alleles, &table, &calibration);

                            for (genotype, (from_mixture, from_plain)) in
                                mixed.iter().zip(&plain).enumerate()
                            {
                                let relative = (from_mixture - from_plain).abs()
                                    / from_mixture
                                        .abs()
                                        .max(from_plain.abs())
                                        .max(f64::MIN_POSITIVE);
                                if relative > worst_relative {
                                    worst_relative = relative;
                                    worst_where = format!(
                                        "{allele_count} alleles, {reads} reads, scale {scale}, \
                                         ploidy {copies}, genotype {genotype}: {from_mixture} \
                                         from the mixture, {from_plain} from §3.3"
                                    );
                                }
                                compared += 1;
                            }
                        }
                    }
                }
            }
        }

        // 4 read counts × 5 profiles × 3 scales, over (3 + 5) genotypes at two alleles,
        // (6 + 15) at three and (10 + 35) at four: 60 × 74 = 4,440.
        assert_eq!(compared, 4_440, "the sweep covers 4,440 comparisons");

        assert!(
            worst_relative <= MIXTURE_AT_ZERO_RELATIVE_TOLERANCE,
            "the mixture at zero contamination is off from §3.3 by a relative \
             {worst_relative}, past the {MIXTURE_AT_ZERO_RELATIVE_TOLERANCE} allowed — worst at \
             {worst_where}"
        );
    }

    /// **One contaminated case, every term written out** (spec §3.6).
    ///
    /// A diploid at a two-allele locus: two reads showing the reference at a summed log error of
    /// −6, one showing the alternative at −7, and the read groups 3% contaminated. The
    /// contaminating population carries the reference at 999 in 1,000 and the alternative at 1 in
    /// 1,000 — a rare contaminant allele, which is where §3.6 says the mixture costs least and
    /// where the reference homozygote has most to gain.
    ///
    /// For the **reference homozygote**, at a scale of one:
    ///
    /// - the two reference reads are explained, `own = 1 − e⁻³`, so each is charged
    ///   `log(0.97 · (1 − e⁻³) + 0.03 · 0.999)`;
    /// - the alternative read is not, and the two alleles differ at one position so its error is
    ///   spread three ways: `own = e⁻⁷/3`, charged `log(0.97 · e⁻⁷/3 + 0.03 · 0.001)`.
    ///
    /// **What the second term shows is the whole point of the mixture.** `0.97 · e⁻⁷/3` is
    /// `2.9 × 10⁻⁴` and the contaminant's own contribution is `3.0 × 10⁻⁵` — a tenth as much
    /// again — so a read the genotype cannot explain stops being quite as damning as it was.
    #[test]
    fn a_contaminated_biallelic_diploid_row_is_what_the_mixture_says_term_by_term() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(0, 0, 2, -6.0), observation(1, 0, 1, -7.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let fractions = every_read_group_contaminated_at(0.03);
        let frequencies = [0.999, 0.001];
        let scored = contaminated_row(
            &evidence,
            &alleles,
            &table,
            &uncalibrated(),
            one_batch(&fractions, &frequencies),
        );

        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;

        let (own, other) = (0.97_f64, 0.03_f64);
        let (q_ref, q_alt) = (0.999_f64, 0.001_f64);
        let (error_ref, error_alt) = (float::exp(-6.0 / 2.0), float::exp(-7.0));

        // The reference homozygote: both reference reads produced correctly by either copy, the
        // alternative read wrong with its error spread three ways.
        let expected_hom_ref = 2.0 * float::ln(own * (1.0 - error_ref) + other * q_ref)
            + float::ln(own * error_alt / ERROR_SPREAD_BASES + other * q_alt);
        // The heterozygote: each read from its own allele's copy half the time and from the
        // other copy, by a misread, the other half.
        let het_of = |error: f64| 0.5 * (1.0 - error) + 0.5 * error / ERROR_SPREAD_BASES;
        let expected_het = 2.0 * float::ln(own * het_of(error_ref) + other * q_ref)
            + float::ln(own * het_of(error_alt) + other * q_alt);
        // The alternative homozygote: the alternative read explained, both reference reads
        // wrong — and `q_sum` is −6 over two reads, so each is charged the geometric mean e⁻³.
        let expected_hom_alt = 2.0
            * float::ln(own * error_ref / ERROR_SPREAD_BASES + other * q_ref)
            + float::ln(own * (1.0 - error_alt) + other * q_alt);

        assert!((scored[hom_ref] - expected_hom_ref).abs() < 1e-12);
        assert!((scored[het] - expected_het).abs() < 1e-12);
        assert!((scored[hom_alt] - expected_hom_alt).abs() < 1e-12);
    }

    /// **What contamination is for: it stops one stray read making a heterozygote — and how much
    /// it does that depends almost entirely on how common the stray allele is in the
    /// contaminant.**
    ///
    /// The same fixture as the hand-computed case above — two reference reads and one
    /// alternative read at a 3% fraction — scored against a rising contaminant frequency for the
    /// alternative allele. What is measured is the gap the heterozygote holds over the reference
    /// homozygote, which is what decides the call:
    ///
    /// | the contaminant shows the alternative at | the heterozygote leads by |
    /// |---|---|
    /// | never (no mixture) | 6.053 nats |
    /// | 1 in 1,000 | 6.016 |
    /// | 1 in 100 | 5.411 |
    /// | 1 in 2 | 2.166 |
    ///
    /// (Each is 0.035 nats above what it was before spec §3.3's amendment of 2026-10-31, which
    /// charges the reference homozygote `ln(1 − e⁻³)` for each reference read it explains.)
    ///
    /// **So a rare contaminant allele buys almost nothing and a common one buys 3.9 nats, 17
    /// Phred.** That is the same lever spec §3.6 measures for what the mixture costs the
    /// aggregation contract — 0.14 nats at 1 in 1,000 against 1.89 at 1 in 2 — and it points the
    /// same way, which is worth knowing: the fixture where contamination changes a call most is
    /// the fixture where pooling reads costs most.
    ///
    /// **The monotone fall is the assertion and the sizes are recorded beside it**, because the
    /// sizes belong to this fixture — one wrong read at a summed log error of −7, three copies
    /// against a diploid — and not to the model. §3.6 names the direction to watch: an
    /// overestimated fraction suppresses real heterozygotes by attributing their alternative
    /// reads to the contaminant, and the last row is what that looks like.
    #[test]
    fn a_contaminated_sample_is_pulled_away_from_the_heterozygote() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(0, 0, 2, -6.0), observation(1, 0, 1, -7.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let gap = |scored: &[f64]| scored[het] - scored[hom_ref];

        let clean = gap(&row(&evidence, &alleles, &table, &uncalibrated()));

        let fractions = every_read_group_contaminated_at(0.03);
        let contaminated: Vec<f64> = [0.001_f64, 0.01, 0.5]
            .into_iter()
            .map(|alternative| {
                let frequencies = [1.0 - alternative, alternative];
                gap(&contaminated_row(
                    &evidence,
                    &alleles,
                    &table,
                    &uncalibrated(),
                    one_batch(&fractions, &frequencies),
                ))
            })
            .collect();

        assert!(
            contaminated[0] < clean,
            "contamination should move the reference homozygote toward the heterozygote, and \
             the gap went from {clean} to {} nats",
            contaminated[0]
        );
        assert!(
            contaminated.windows(2).all(|pair| pair[1] < pair[0]),
            "a commoner contaminant allele should close the gap further, and the gaps are \
             {contaminated:?} nats"
        );

        let measured = [clean, contaminated[0], contaminated[1], contaminated[2]];
        for (found, recorded) in measured.into_iter().zip([6.053, 6.016, 5.411, 2.166]) {
            assert!(
                (found - recorded).abs() < 1e-3,
                "the gaps are {measured:?} nats, and the table above says \
                 [6.053, 6.016, 5.411, 2.166]"
            );
        }
    }

    /// **What the mixture does at 300 reads a position, which is the end of the range this
    /// caller commits to and where every other contaminated fixture here stops short.**
    ///
    /// Reads showing the alternative at Phred 60, a 3% fraction, the contaminant carrying that
    /// allele at 1 in 100, scored under a reference homozygote — the genotype that has to
    /// explain them all as errors. Per read, a misread costs `e⁻¹³·⁸/3`, 3 in ten million,
    /// against `0.03 × 0.01`, 3 in ten thousand from the contaminant: **the contaminant route
    /// is 900 times the likelier, so each wrong read is 6.80 nats cheaper than it was.**
    ///
    /// **That is a per-read constant, so it grows linearly with depth** — 20.4 nats at 3 reads
    /// and 2,041 at 300 — and the mechanism is worth stating because it is not the mechanism
    /// the shallow fixtures show. Once `c·q(o)` exceeds `(1 − c)·ε̄/m`, the mixture *floors what
    /// a wrong read can cost*, so evidence against a homozygote stops accumulating at the rate
    /// the read qualities would give. At three reads that is a nudge; at three hundred it is
    /// what decides the call.
    ///
    /// **So an overestimated fraction is worse at depth, not merely as bad**, which is the
    /// direction spec §3.6 names as the one to watch.
    #[test]
    fn the_mixture_floors_what_a_wrong_read_costs_and_that_grows_with_depth() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let per_read_log_error = -6.0 * std::f64::consts::LN_10;

        let fractions = every_read_group_contaminated_at(0.03);
        let frequencies = [0.99, 0.01];

        let gain_at = |reads: u32| {
            let supported = [observation(
                1,
                0,
                reads,
                per_read_log_error * f64::from(reads),
            )];
            let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);
            let clean = row(&evidence, &alleles, &table, &uncalibrated());
            let contaminated = contaminated_row(
                &evidence,
                &alleles,
                &table,
                &uncalibrated(),
                one_batch(&fractions, &frequencies),
            );
            contaminated[hom_ref] - clean[hom_ref]
        };

        let (shallow, deep) = (gain_at(3), gain_at(300));

        assert!(
            (shallow - 20.41).abs() < 5e-2 && (deep - 2041.0).abs() < 5.0,
            "the reference homozygote gains {shallow} nats at 3 reads and {deep} at 300"
        );
        // **Linear in depth, because the saving is per read** — the property that makes the
        // shallow fixtures an understatement rather than a smaller version of the same thing.
        assert!(
            (deep / shallow - 100.0).abs() < 1e-6,
            "a hundred times the reads should be a hundred times the gain, and it is \
             {}",
            deep / shallow
        );
    }

    /// A contaminated locus at a ploidy above two, since every other contaminated fixture here
    /// is a diploid and the copy share is the one term that varies with ploidy.
    ///
    /// A tetraploid carrying one copy of the alternative explains a read of it at `1/4`; the
    /// mixture adds the contaminant's own `c · q`, so the reads it explains move too — which a
    /// diploid fixture also shows, but not at a copy share this far from a half.
    #[test]
    fn the_copy_share_and_the_contaminant_mix_at_a_tetraploid_too() {
        let alleles = locus(&[b"A", b"C"]);
        let table = GenotypeTable::build(Ploidy::try_new(4).expect("a fixture ploidy"), 2);
        let one_copy = genotype_carrying(&table, &[3, 1]).get() as usize;
        let supported = [observation(1, 0, 2, -14.0)];
        let evidence = GenericSampleEvidence::new(&supported, 0.0, &[]);

        let fractions = every_read_group_contaminated_at(0.05);
        let frequencies = [0.8, 0.2];
        let scored = contaminated_row(
            &evidence,
            &alleles,
            &table,
            &uncalibrated(),
            one_batch(&fractions, &frequencies),
        );

        // Two reads the genotype explains at a quarter share, each charged
        // `ln(0.95 · 0.25 + 0.05 · 0.2)`.
        let expected = 2.0 * float::ln(0.95 * 0.25 + 0.05 * 0.2);
        assert!((scored[one_copy] - expected).abs() < 1e-12);
    }

    /// **The batch decides whose frequency a read is scored against, and two libraries at one
    /// locus get different answers.**
    ///
    /// The same three alternative reads, once from a library that ran beside samples where the
    /// alternative is common (1 in 2) and once from one that ran beside samples where it is
    /// rare (1 in 1,000). Under a reference homozygote the first library's reads are far less
    /// surprising, because a neighbour on that run plausibly carries the allele — **measured,
    /// 12.34 nats, 54 Phred, between two libraries of the same cohort at the same locus with
    /// the same reads and the same contamination fraction.** Per read that is `ln(0.0203 /
    /// 0.000332)`: in the first batch the contaminant route contributes `0.04 × 0.5`, which
    /// swamps the misread's `0.96 × e⁻⁷/3`; in the second it contributes `0.04 × 0.001`, which
    /// does not.
    ///
    /// **A row that ignored the batching would give both the same number**, and that is the
    /// whole of what this step added: the frequency was one vector for the locus and is now one
    /// per batch. It is also why the default batching is safe — with one batch both libraries
    /// land on the same row and the answer is the cohort frequency, which is what
    /// `an_explicit_zero_fraction_is_the_same_as_no_mixture` and the sweep rest on.
    #[test]
    fn two_libraries_of_one_cohort_are_scored_against_their_own_neighbours() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        let fractions = every_read_group_contaminated_at(0.04);
        // Read groups 0 and 1 ran in a batch where the alternative is common; 2 and 3 in one
        // where it is rare. Batch-major, two alleles to a row.
        let batch_of_each_read_group = [BatchId(0), BatchId(0), BatchId(1), BatchId(1)];
        let frequencies = [0.5, 0.5, 0.999, 0.001];
        let mixture = ContaminationMixture::new(
            &fractions,
            BatchOfEachReadGroup(&batch_of_each_read_group),
            &frequencies,
            2,
        );

        let scored_from = |read_group: u32| {
            let supported = [observation(1, read_group, 3, -21.0)];
            contaminated_row(
                &GenericSampleEvidence::new(&supported, 0.0, &[]),
                &alleles,
                &table,
                &uncalibrated(),
                mixture,
            )[hom_ref]
        };

        let beside_carriers = scored_from(0);
        let beside_non_carriers = scored_from(2);

        assert!(
            beside_carriers > beside_non_carriers,
            "the library that ran beside carriers should find three alternative reads less \
             surprising under a reference homozygote — {beside_carriers} against \
             {beside_non_carriers}"
        );
        let gap = beside_carriers - beside_non_carriers;
        assert!(
            (gap - 12.340).abs() < 1e-3,
            "the two libraries differ by {gap} nats"
        );
    }

    /// **One batch is the default and it must lose nothing**: every read group lands on the
    /// same row, so the batching cannot change an answer no matter which read group an
    /// observation came from.
    #[test]
    fn under_one_batch_the_read_group_does_not_change_the_frequency() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let fractions = every_read_group_contaminated_at(0.04);
        let frequencies = [0.7, 0.3];
        let mixture = one_batch(&fractions, &frequencies);

        let scored_from = |read_group: u32| {
            let supported = [observation(1, read_group, 3, -21.0)];
            contaminated_row(
                &GenericSampleEvidence::new(&supported, 0.0, &[]),
                &alleles,
                &table,
                &uncalibrated(),
                mixture,
            )
        };

        // Not merely close: the same row, since the same frequency and the same fraction reach
        // the same arithmetic.
        assert_eq!(scored_from(0), scored_from(3));
    }

    /// A fraction of zero is not a special case, but it must also not be a *different* case
    /// from having no mixture at all — the two ways a caller can say *nothing is contaminated*
    /// have to give one answer.
    #[test]
    fn an_explicit_zero_fraction_is_the_same_as_no_mixture() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let supported = [
            observation(0, 0, 5, -14.0),
            observation(1, 1, 2, -9.5),
            observation(2, 0, 1, -3.25),
        ];
        let evidence = GenericSampleEvidence::new(&supported, -0.5, &[]);

        let fractions = every_read_group_contaminated_at(0.0);
        let frequencies = [0.6, 0.3, 0.1];
        let explicit = contaminated_row(
            &evidence,
            &alleles,
            &table,
            &calibrated(1.8),
            one_batch(&fractions, &frequencies),
        );
        let absent = row(&evidence, &alleles, &table, &calibrated(1.8));

        assert_eq!(explicit, absent);
    }

    /// Two read groups of one sample, one contaminated and one not: the row must charge each
    /// observation the fraction of the group it came from, and not the sample's.
    ///
    /// **This is the whole reason the fraction takes the read-group grain** (spec §3.6): a
    /// second seedling in the tube contaminates every library alike, an index hop contaminates
    /// one, and only the finer grain can say the second. A row that averaged the two, or read
    /// the first group's fraction for every observation, passes every other test in this file.
    ///
    /// Three alternative reads at a summed log error of −21, against a contaminant carrying that
    /// allele at 1 in 10 and a library 5% contaminated. **The reference homozygote finds them
    /// 8.57 nats — 37 Phred — less surprising in the contaminated library.** A read from the
    /// contaminant explains one at `0.05 × 0.1`, 1 in 200; a misread explains it at `e⁻⁷/3`,
    /// 3 in 10,000 — sixteen times less. With both routes open each read is 17.4 times likelier
    /// than by misreading alone, and the three together are worth `3 × ln 17.4`. The
    /// heterozygote explains them either way and moves 0.12 nats the *other* way, since the
    /// contaminant shows the allele at 1 in 10 where a carried copy shows it at 1 in 2.
    #[test]
    fn each_read_group_is_charged_its_own_fraction() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        // The same wrong read, once from read group 0 and once from read group 1.
        let from_group_0 = [observation(1, 0, 3, -21.0)];
        let from_group_1 = [observation(1, 1, 3, -21.0)];

        let mut fractions = every_read_group_contaminated_at(0.0);
        fractions[1].fraction = 0.05;
        let frequencies = [0.9, 0.1];
        let mixture = one_batch(&fractions, &frequencies);

        let clean_group = contaminated_row(
            &GenericSampleEvidence::new(&from_group_0, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
            mixture,
        );
        let dirty_group = contaminated_row(
            &GenericSampleEvidence::new(&from_group_1, 0.0, &[]),
            &alleles,
            &table,
            &uncalibrated(),
            mixture,
        );

        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;

        let on_the_error_side = dirty_group[hom_ref] - clean_group[hom_ref];
        let on_the_explained_side = dirty_group[het] - clean_group[het];

        assert!(
            on_the_error_side > 0.0 && on_the_explained_side < 0.0,
            "the contaminated library should find three alternative reads less surprising under \
             a reference homozygote and slightly more so under a heterozygote, and it moved \
             {on_the_error_side} and {on_the_explained_side} nats"
        );
        assert!(
            (on_the_error_side - 8.569).abs() < 1e-3
                && (on_the_explained_side + 0.1225).abs() < 1e-4,
            "the two moves are {on_the_error_side} and {on_the_explained_side} nats, against the \
             8.569 and −0.1225 this test records"
        );
    }

    /// **The allele-range check both column readers rest on**, which had no test until a
    /// review disabled it and watched the module stay green.
    ///
    /// It is not a bounds check standing in for a panic that would happen anyway: a stride walk
    /// starting past the first row returns a *shorter* column, not an out-of-range one — three
    /// alleles read at a two-allele stride gives two entries where three genotypes want three —
    /// and the row's `zip` then drops a genotype's term in silence. The row's own assertion
    /// makes this unreachable from `genotype_log_likelihood_row`; the table is public, so the
    /// check has to hold on its own.
    #[test]
    #[should_panic(expected = "past the 2 this locus is called over")]
    fn a_column_for_an_allele_the_table_lacks_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let values = spreads(&alleles, &table);

        let _ = table_over(&values, &table).charges_of(AlleleId(2)).count();
    }

    /// **A column holds only the two numbers the model has, exactly** — `3` where the error
    /// mass spreads three ways and `1` where it does not — so the row's division is by a value
    /// the specification names rather than by anything derived.
    ///
    /// It is exactness that this pins. While the table stored `log m`, the row recovered `m`
    /// with an `exp`, and `exp(ln 3)` is not `3`; nothing downstream could see the difference,
    /// which is why it took an argument rather than a test to remove it (owner, 2026-08-24).
    #[test]
    fn a_column_holds_the_two_spreads_the_model_has_and_nothing_between() {
        let alleles = locus(&[b"ACGT", b"ACCT", b"AT"]);
        let table = diploid(3);
        let values = spreads(&alleles, &table);
        let read = table_over(&values, &table);

        let mut spread_seen = false;
        let mut unspread_seen = false;
        for allele in [AlleleId(0), AlleleId(1), AlleleId(2)] {
            for spread in read.charges_of(allele).map(WrongReadCharge::divisor) {
                assert!(
                    spread == ERROR_SPREAD_BASES || spread == NO_ERROR_SPREAD,
                    "a spread came back as {spread}, which is neither                      {ERROR_SPREAD_BASES} nor {NO_ERROR_SPREAD}"
                );
                spread_seen |= spread == ERROR_SPREAD_BASES;
                unspread_seen |= spread == NO_ERROR_SPREAD;
            }
        }
        assert!(
            spread_seen && unspread_seen,
            "the fixture has to show both spreads or it pins only one"
        );
    }

    /// A mixture built for a locus with a different number of alleles would read a real
    /// frequency from the wrong allele, or run off the end — the same failure shape the spread
    /// table's own stride check exists for.
    #[test]
    #[should_panic(expected = "belongs to a different locus")]
    fn a_mixture_from_another_locus_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let fractions = every_read_group_contaminated_at(0.02);
        let frequencies = [0.5, 0.3, 0.2];

        let _ = contaminated_row(
            &GenericSampleEvidence::empty(),
            &alleles,
            &table,
            &uncalibrated(),
            one_batch(&fractions, &frequencies),
        );
    }

    /// **A spread table filled at another ploidy truncates the walk instead of failing.** The
    /// inner loop strides a column and `zip` stops at the shorter of the two, so a tetraploid
    /// row handed a diploid's table leaves its last genotypes holding what seeded them —
    /// measured at `0.0` against their own `−0.863`, which made the truncated genotype the
    /// winner. The check that refuses it was added in review, beside the stride check that
    /// was already there.
    #[test]
    #[should_panic(expected = "belongs to a different ploidy")]
    fn an_error_spread_table_from_another_ploidy_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let diploid_table = diploid(2);
        let diploid_spreads = spreads(&alleles, &diploid_table);

        let tetraploid_table =
            GenotypeTable::build(Ploidy::try_new(4).expect("a fixture ploidy"), 2);
        let tetraploid_view = tetraploid_table.view();
        let mut out = vec![LogProb(f64::NAN); tetraploid_view.genotype_count()];

        genotype_log_likelihood_row(
            &GenericSampleEvidence::empty(),
            &alleles,
            &tetraploid_view,
            ReadGroupParameters::uncontaminated(&uncalibrated()),
            WrongReadChargeTable::over(&diploid_spreads, &diploid_table.view()),
            &mut GenericRowScratch::default(),
            &mut out,
        );
    }

    /// **A mixture that does not cover every read group the run calibrated is refused before
    /// the first observation is scored**, not when one of them happens to name a group past
    /// the end.
    ///
    /// The fixture is what makes the difference visible: four fractions against ten
    /// calibrations, and an observation from read group 1 — which the mixture *does* cover. A
    /// lazy check passes here and would surface only at whichever locus first held a read from
    /// group 4 or beyond, or never. (Found in review; this test asserted the lazy message until
    /// the eager check made it unreachable.)
    #[test]
    #[should_panic(expected = "belongs to a different run")]
    fn a_mixture_that_misses_a_calibrated_read_group_is_a_caller_bug() {
        let alleles = locus(&[b"A", b"C"]);
        let table = diploid(2);
        let supported = [observation(1, 1, 1, -7.0)];
        let fractions = every_read_group_contaminated_at(0.02);
        let frequencies = [0.9, 0.1];
        let calibration = [ReadGroupCalibration::unscaled(); 10];

        let _ = contaminated_row(
            &GenericSampleEvidence::new(&supported, 0.0, &[]),
            &alleles,
            &table,
            &calibration,
            one_batch(&fractions, &frequencies),
        );
    }
    // ---- reads that saw only part of the locus ----

    use crate::cohort_observation::PartialObservation;

    /// A partial read over the given locus runs, showing `bases`.
    fn partial(
        runs: &[(u16, u16)],
        bases: &[u8],
        num_reads: u32,
        q_sum: f64,
    ) -> PartialObservation {
        PartialObservation {
            misplacement: crate::types::MisplacementSums::NONE,
            held_flank: None,
            witnessed_in_locus: WitnessedLocusPositions::from_half_open_runs(runs.iter().copied())
                .expect("the fixture's runs are a witness"),
            read_group: ReadGroupId(0),
            bases: bases.into(),
            num_reads,
            q_sum,
            sequence_may_run_on_past: None,
            classes: crate::read::read_class::ReadClassSplit::none(),
        }
    }

    fn row_with_partials(
        supported: &[GenericObservation],
        partials: &[PartialObservation],
        alleles: &CandidateAlleles,
        table: &GenotypeTable,
    ) -> Vec<f64> {
        contaminated_row(
            &GenericSampleEvidence::new(supported, 0.0, partials),
            alleles,
            table,
            &uncalibrated(),
            ContaminationMixture::uncontaminated(),
        )
    }

    /// **What a partial of `reads` reads at an error of `e⁻⁷` each adds under a genotype whose
    /// every copy is compatible with it**: `ln(1 − e⁻⁷)` a read, the chance each was read
    /// correctly (spec §5.3 as amended 2026-10-31). It is the same for every genotype whose copies
    /// all fit the read, so such a read moves none of them against another.
    fn every_copy_compatible(reads: f64) -> f64 {
        reads * float::ln(1.0 - float::exp(-7.0))
    }

    /// **A partial compatible with both of a heterozygote's alleles says nothing** — every copy
    /// fits it, so it adds what it adds to any genotype that fits it entirely. —
    ///
    /// The read saw the locus's first two positions and showed `AC`, which both alleles start
    /// with; they differ only at the third position, which it never reached. So the heterozygote
    /// and the reference homozygote get the same number — and that is the property, not an
    /// accident of the fixture: a read that cannot tell two alleles apart must not move the
    /// genotype carrying both against one carrying either.
    #[test]
    fn a_partial_compatible_with_both_of_a_heterozygotes_alleles_says_nothing() {
        let alleles = locus(&[b"ACG", b"ACT"]);
        let table = diploid(2);
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        let seen_the_first_two = [partial(&[(0, 2)], b"AC", 3, -21.0)];
        let scored = row_with_partials(&[], &seen_the_first_two, &alleles, &table);

        assert_eq!(scored[het], every_copy_compatible(3.0));
        // And the homozygote too, since it also carries a compatible allele at full share.
        assert_eq!(scored[hom_ref], every_copy_compatible(3.0));
    }

    /// **A partial read from elsewhere is weighed as a complete one is** (spec §2.1, amended
    /// 2026-12-11). Three reads that showed only the alternative's first two bases separate the
    /// homozygotes by 21 natural-log units when they surely belong here; marked as surely placed
    /// from elsewhere (`m` within `e⁻³⁰` of one) they separate them by less than a millionth.
    #[test]
    fn a_partial_read_from_elsewhere_is_neutral_between_genotypes() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;

        let placed = [partial(&[(0, 2)], b"TT", 3, -21.0)];
        let scored = row_with_partials(&[], &placed, &alleles, &table);
        assert!(scored[hom_alt] - scored[hom_ref] > 20.0, "{scored:?}");

        let mut misplaced = placed.clone();
        misplaced[0].misplacement = crate::types::MisplacementSums {
            likely_misplaced_reads: 3,
            likely_misplaced_ln_placed: crate::types::SummedLnPlaced::from_nats(-90.0),
            other_ln_placed: crate::types::SummedLnPlaced::NONE,
            ..crate::types::MisplacementSums::NONE
        };
        let weighed = row_with_partials(&[], &misplaced, &alleles, &table);
        assert!(
            (weighed[hom_alt] - weighed[hom_ref]).abs() < 1e-6,
            "{weighed:?}"
        );
    }

    /// **A partial no allele of the genotype can have produced is charged as an error, with no
    /// spread.** Three reads at a summed log error of −21 are charged `3 × ln(e⁻⁷)` — their own
    /// quality and nothing else, because a read disagreeing over several positions has no finite
    /// set of wrong outcomes to divide by (spec §5.3).
    #[test]
    fn a_partial_no_carried_allele_explains_is_charged_its_own_quality() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;

        // Flush left, showing what only the alternative starts with.
        let showed_the_alternative = [partial(&[(0, 2)], b"TT", 3, -21.0)];
        let scored = row_with_partials(&[], &showed_the_alternative, &alleles, &table);

        assert!((scored[hom_ref] - 3.0 * (-7.0)).abs() < 1e-12);
        assert_eq!(scored[hom_alt], every_copy_compatible(3.0));
        // **No spread**: `ln 3` per read away from what the complete path charges a
        // one-substitution mismatch.
        assert!((scored[hom_ref] - (3.0 * -7.0 - 3.0 * LOG_SPREAD)).abs() > 3.0);
    }

    /// **A partial read that no allele fits keeps the scale** (spec §5.3, as amended 2026-10-21),
    /// even at an indel locus where a complete read showing the same allele does not. Reference
    /// `ACG`, insertion `ACCG`, scale four. Under the reference homozygote a complete read of the
    /// insertion is charged its unscaled `−7`; a partial flush left showing `ACC` — only the
    /// insertion starts that way — is charged `−7 + ln 4` a read.
    #[test]
    fn a_partial_no_allele_fits_keeps_the_scale_where_a_complete_read_drops_it() {
        let alleles = locus(&[b"ACG", b"ACCG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let log_scale = float::ln(4.0);

        let complete = [observation(1, 0, 2, -14.0)];
        let partial_only = [partial(&[(0, 3)], b"ACC", 3, -21.0)];
        let calibration = calibrated(4.0);

        let from_complete = contaminated_row(
            &GenericSampleEvidence::new(&complete, 0.0, &[]),
            &alleles,
            &table,
            &calibration,
            ContaminationMixture::uncontaminated(),
        );
        let from_partial = contaminated_row(
            &GenericSampleEvidence::new(&[], 0.0, &partial_only),
            &alleles,
            &table,
            &calibration,
            ContaminationMixture::uncontaminated(),
        );

        assert!((from_complete[hom_ref] - 2.0 * (-7.0)).abs() < 1e-12);
        assert!((from_partial[hom_ref] - 3.0 * (-7.0 + log_scale)).abs() < 1e-12);
    }

    /// A read flush to the locus's **right** border constrains the allele's suffix, and the same
    /// bases flush left constrain its prefix — different questions, and an implementation asking
    /// only one answers this fixture wrongly.
    #[test]
    fn which_border_a_partial_reached_decides_which_end_of_the_allele_it_constrains() {
        let alleles = locus(&[b"ACG", b"TCG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        // `CG` at the right border: both alleles end with it, so neither is refused.
        let at_the_right_border = [partial(&[(1, 3)], b"CG", 2, -14.0)];
        let scored = row_with_partials(&[], &at_the_right_border, &alleles, &table);
        assert_eq!(scored[hom_ref], every_copy_compatible(2.0));

        // The same bases at the left border: neither allele starts with `CG`, so every genotype
        // is charged.
        let at_the_left_border = [partial(&[(0, 2)], b"CG", 2, -14.0)];
        let scored = row_with_partials(&[], &at_the_left_border, &alleles, &table);
        assert!((scored[hom_ref] - 2.0 * (-7.0)).abs() < 1e-12);
    }

    /// **A witness with a hole in it, against an allele differing only inside the hole** — the
    /// case a contiguous-range implementation gets wrong and no single-run fixture can see.
    ///
    /// The read reached both borders and missed the middle, so its bases split into a prefix and
    /// a suffix of whatever allele produced it — **and where they split is unknown**, since the
    /// hole swallowed however many bases the read did not show. An allele that differs *only*
    /// inside the hole must stay compatible: the read has no evidence against it. One that
    /// differs at a witnessed position must not.
    #[test]
    fn an_allele_differing_only_inside_the_hole_stays_compatible() {
        // Position 2 is the hole. The three alternatives differ inside it, before it, and after
        // it.
        let alleles = locus(&[b"ACGTT", b"ACATT", b"AGGTT", b"ACGTA"]);
        let table = diploid(4);
        let carries = |copies: &[u32]| genotype_carrying(&table, copies).get() as usize;

        let missed_the_middle = [partial(&[(0, 2), (3, 5)], b"ACTT", 2, -14.0)];
        let scored = row_with_partials(&[], &missed_the_middle, &alleles, &table);

        // Differs only inside the hole — the read cannot tell it from the reference.
        assert_eq!(scored[carries(&[2, 0, 0, 0])], every_copy_compatible(2.0));
        assert_eq!(scored[carries(&[0, 2, 0, 0])], every_copy_compatible(2.0));
        // Differs at position 1, which the read saw.
        assert!((scored[carries(&[0, 0, 2, 0])] - 2.0 * (-7.0)).abs() < 1e-12);
        // Differs at position 4, which the read also saw.
        assert!((scored[carries(&[0, 0, 0, 2])] - 2.0 * (-7.0)).abs() < 1e-12);
    }

    /// A read anchored to neither border is anchored to nothing, so it constrains nothing and
    /// every genotype is charged alike — which cancels when the caller normalises.
    ///
    /// **It is not matched by content anywhere in the allele**, and that is a decision rather
    /// than an omission: a carrier's read does occur inside its carrier's sequence, but so may a
    /// few bases in an allele it never came from, and inventing a verdict there would move a
    /// genotype on no evidence. [`allele_is_compatible_with_partial`] carries the argument.
    #[test]
    fn a_partial_anchored_to_neither_border_says_nothing_about_anything() {
        let alleles = locus(&[b"ACGTT", b"AGGTT"]);
        let table = diploid(2);

        let saw_only_the_middle = [partial(&[(1, 3)], b"CG", 2, -14.0)];
        let scored = row_with_partials(&[], &saw_only_the_middle, &alleles, &table);

        assert!(
            scored
                .iter()
                .all(|&score| score == every_copy_compatible(2.0)),
            "every genotype should be charged alike, and they are {scored:?}"
        );
    }

    /// **The verdict is the same however the reads were pooled**, which is what makes the rule
    /// exactly aggregable: the witnessed positions are part of an observation's identity, so
    /// every read folded into one partial saw the same positions and gets the same answer.
    #[test]
    fn pooling_a_partials_reads_does_not_change_the_verdict() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);

        let one_at_a_time = [
            partial(&[(0, 2)], b"TT", 1, -7.0),
            partial(&[(0, 2)], b"TT", 1, -7.0),
            partial(&[(0, 2)], b"TT", 1, -7.0),
        ];
        let folded = [partial(&[(0, 2)], b"TT", 3, -21.0)];

        let from_reads = row_with_partials(&[], &one_at_a_time, &alleles, &table);
        let from_fold = row_with_partials(&[], &folded, &alleles, &table);

        for (individually, pooled) in from_reads.iter().zip(&from_fold) {
            assert!((individually - pooled).abs() < 1e-12);
        }
    }

    /// A partial is scored beside the complete observations, not instead of them: the two walks
    /// add.
    #[test]
    fn partials_and_complete_observations_are_both_charged() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        let complete = [observation(1, 0, 2, -14.0)];
        let unexplained = [partial(&[(0, 2)], b"TT", 3, -21.0)];

        let alone = row_with_partials(&complete, &[], &alleles, &table);
        let together = row_with_partials(&complete, &unexplained, &alleles, &table);

        assert!((together[hom_ref] - alone[hom_ref] - 3.0 * (-7.0)).abs() < 1e-12);
    }

    /// The contaminant's half of the mixture is over the same alleles the partial is compatible
    /// with: a neighbour's DNA shows what this read showed exactly when it carries one of them,
    /// so their frequencies add.
    #[test]
    fn a_contaminated_partial_is_explained_by_whatever_the_neighbours_carry() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        let unexplained = [partial(&[(0, 2)], b"TT", 3, -21.0)];
        let evidence = GenericSampleEvidence::new(&[], 0.0, &unexplained);

        let fractions = every_read_group_contaminated_at(0.05);
        let frequencies = [0.7, 0.3];
        let contaminated = contaminated_row(
            &evidence,
            &alleles,
            &table,
            &uncalibrated(),
            one_batch(&fractions, &frequencies),
        );

        // Only the alternative is compatible, so the contaminant explains the read at
        // `0.05 × 0.3`, against a misread's `0.95 × e⁻⁷`.
        let expected = 3.0 * float::ln(0.95 * float::exp(-7.0) + 0.05 * 0.3);
        assert!((contaminated[hom_ref] - expected).abs() < 1e-12);
        // And where the genotype explains it, the contaminant's share adds to the individual's
        // rather than taking from it. One compatible copy in two gives `½(1 − ε) + ½ε`, exactly a
        // half; two give `1 − ε`.
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        let expected_het = 3.0 * float::ln(0.95 * 0.5 + 0.05 * 0.3);
        let expected_hom_alt = 3.0 * float::ln(0.95 * (1.0 - float::exp(-7.0)) + 0.05 * 0.3);
        assert!((contaminated[het] - expected_het).abs() < 1e-12);
        assert!((contaminated[hom_alt] - expected_hom_alt).abs() < 1e-12);
    }

    /// **A carrier's sequence is the flank and then the whole allele, or the allele and then the
    /// whole flank**: matching one part is not enough. `TAAA` ends with the `T` before the locus
    /// but its last three bases are not `ACG`, and `ACGA` starts with `ACG` but the reference after
    /// is `TT`.
    #[test]
    fn a_carriers_sequence_needs_both_the_allele_and_the_flank() {
        assert!(carrier_sequence_ends_with(b"TT", b"ACG", b"TACG"));
        assert!(!carrier_sequence_ends_with(b"TT", b"ACG", b"TAAA"));
        assert!(!carrier_sequence_ends_with(b"TT", b"ACG", b"AACG"));
        assert!(carrier_sequence_starts_with(b"ACG", b"TT", b"ACGT"));
        assert!(!carrier_sequence_starts_with(b"ACG", b"TT", b"AAAT"));
        assert!(!carrier_sequence_starts_with(b"ACG", b"TT", b"ACGA"));
    }

    /// **The largest ploidy the caller accepts is scored**, complete reads and partial ones: both
    /// hold a copy count's term in an array sized for that ploidy, so this is where one a slot
    /// short would show.
    #[test]
    fn a_row_at_the_largest_ploidy_is_scored() {
        let ploidy = crate::calling::likelihood::MAX_PLOIDY_COPIES;
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = GenotypeTable::build(
            Ploidy::try_new(u8::try_from(ploidy).expect("a small ploidy")).expect("a ploidy"),
            2,
        );
        let every_copy_alternative = genotype_carrying(&table, &[0, ploidy as u32]).get() as usize;
        let supported = [observation(1, 0, 3, -21.0)];
        let partials = [partial(&[(0, 2)], b"TT", 2, -14.0)];
        let scored = row_with_partials(&supported, &partials, &alleles, &table);
        assert!(scored.iter().all(|score| score.is_finite()), "{scored:?}");
        // Five reads, three complete and two partial, every one fitting every copy.
        assert_eq!(scored[every_copy_alternative], every_copy_compatible(5.0));
    }

    /// **A run anchored to neither border makes the whole test vacuous, and the rule has to say
    /// so** — this is the defect the rule's first version shipped, found by its own
    /// review.
    ///
    /// The read is flush left with a hole, and its second run stops short of the right border.
    /// Its bases are one blob and the witness never says how many of them fell in each run, so
    /// asking whether the allele *starts with* all of them compares bases the read showed at
    /// positions 0, 1 and 3 as though they were adjacent. Measured before the fix, on a
    /// six-position locus: the allele agreeing with the read at every position it actually saw
    /// was charged 14 nats, and the allele disagreeing at position 3 was charged nothing —
    /// **the verdicts inverted**, which is the over-restrictive direction spec §5.1 names as the
    /// danger.
    #[test]
    fn a_hole_beside_an_unanchored_run_constrains_nothing() {
        let alleles = locus(&[b"ACGTTT", b"ACTGGG"]);
        let table = diploid(2);

        // Flush left, a hole at position 2, and stopping short of the right border.
        let read = [partial(&[(0, 2), (3, 4)], b"ACT", 2, -14.0)];
        let scored = row_with_partials(&[], &read, &alleles, &table);

        assert!(
            scored
                .iter()
                .all(|&score| score == every_copy_compatible(2.0)),
            "no genotype may be charged more than another when the read's bases cannot be \
             placed, and they are {scored:?}"
        );
    }

    /// The same for a witness reaching both borders with **two** holes: the middle run is
    /// anchored to nothing, so its bases absorb any disagreement and no allele can be refused.
    ///
    /// One hole is different, and the fixture above it shows why: with two runs the bases split
    /// into a prefix and a suffix that between them account for every base, so the test binds.
    #[test]
    fn two_holes_leave_a_run_anchored_to_nothing_and_constrain_nothing() {
        let alleles = locus(&[b"AXBYC", b"ABCYC"]);
        let table = diploid(2);

        let read = [partial(&[(0, 1), (2, 3), (4, 5)], b"ABC", 2, -14.0)];
        let scored = row_with_partials(&[], &read, &alleles, &table);

        assert!(
            scored
                .iter()
                .all(|&score| score == every_copy_compatible(2.0)),
            "every genotype should be charged alike, and they are {scored:?}"
        );
    }

    /// A read that witnessed every position of the locus showed its carrier's whole sequence, so
    /// the test is equality — not the weaker prefix-and-suffix one, which would also accept an
    /// allele the read only half agrees with.
    ///
    /// Such a read should have been minted `Complete` rather than `Partial`, and the type does
    /// not enforce that; equality is what it means if one arrives.
    #[test]
    fn a_partial_that_saw_every_position_must_equal_the_allele() {
        let alleles = locus(&[b"ACGT", b"ACGG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;

        let saw_everything = [partial(&[(0, 4)], b"ACGT", 2, -14.0)];
        let scored = row_with_partials(&[], &saw_everything, &alleles, &table);

        assert_eq!(scored[hom_ref], every_copy_compatible(2.0));
        assert!((scored[hom_alt] - 2.0 * (-7.0)).abs() < 1e-12);
    }

    /// **A read whose carrier carries an insertion**, which is where the implemented rule and the
    /// positional one the specification used to state come apart — and where every other fixture
    /// here cannot tell them apart, because all of theirs spell alleles the reference's length
    /// and show as many bases as positions (found in review).
    ///
    /// Four reference positions, a carrier spelling five bases over them. The read reached both
    /// borders and missed position 2, so its bases divide into the prefix `AXC` and the suffix
    /// `T` of `AXCGT` — **and the dividing point is not a position index**, which is the whole
    /// difference. Indexing the allele by the witness's positions would gather `AXG` and refuse
    /// the carrier the read came from.
    #[test]
    fn a_holed_read_whose_carrier_carries_an_insertion_is_a_prefix_and_a_suffix() {
        let witness = WitnessedLocusPositions::from_half_open_runs([(0, 2), (3, 4)])
            .expect("the fixture's runs are a witness");

        assert!(allele_is_compatible_with_partial(
            &witness,
            b"AXCT",
            b"AXCGT",
            ReferenceBesideLocus::NONE,
            LocusLen::from_positions(4)
        ));
        // And the same read refuses a carrier that differs where it did look.
        assert!(!allele_is_compatible_with_partial(
            &witness,
            b"AXCT",
            b"AYCGT",
            ReferenceBesideLocus::NONE,
            LocusLen::from_positions(4)
        ));
    }

    /// GIAB HG002's `CTTACAT → C` at chr1:21,684,679, whose reference continues `TTAAGTCTTT`
    /// after the locus — the locus spec §5.3's correction is about.
    const GIAB_DELETION_REF: &[u8] = b"CTTACAT";
    const GIAB_DELETION_ALT: &[u8] = b"C";
    const GIAB_DELETION_AFTER: &[u8] = b"TTAAGTCTTT";

    fn after_the_giab_deletion() -> ReferenceBesideLocus<'static> {
        ReferenceBesideLocus {
            before: &[],
            after: GIAB_DELETION_AFTER,
        }
    }

    /// **A read from the deletion's carrier that ran three bases past the anchor fits both
    /// alleles**, because past the anchor the carrier shows the reference beyond the deletion,
    /// and `TTA` is where both the deleted bases and that reference begin. Compared against the
    /// one-base allele alone it fitted the reference only, which is the defect spec §5.3 records:
    /// the read then counted against the deletion.
    #[test]
    fn a_read_that_ran_past_a_deletions_anchor_into_the_flank_fits_the_deletion() {
        let flush_left_four = WitnessedLocusPositions::from_half_open_runs([(0, 4)])
            .expect("the fixture's runs are a witness");
        let seven = LocusLen::from_positions(7);
        let beside = after_the_giab_deletion();

        assert!(allele_is_compatible_with_partial(
            &flush_left_four,
            b"CTTA",
            GIAB_DELETION_ALT,
            beside,
            seven
        ));
        assert!(allele_is_compatible_with_partial(
            &flush_left_four,
            b"CTTA",
            GIAB_DELETION_REF,
            beside,
            seven
        ));
        // The old comparison, against the allele alone, refused the deletion's own read.
        assert!(!allele_is_compatible_with_partial(
            &flush_left_four,
            b"CTTA",
            GIAB_DELETION_ALT,
            ReferenceBesideLocus::NONE,
            seven
        ));
    }

    /// **One base further and the read tells the two apart, in the deletion's favour**: the
    /// carrier of the deletion shows `CTTAA`, the reference `CTTAC`.
    #[test]
    fn a_read_that_ran_far_enough_past_a_deletion_is_evidence_for_it() {
        let flush_left_five = WitnessedLocusPositions::from_half_open_runs([(0, 5)])
            .expect("the fixture's runs are a witness");
        let seven = LocusLen::from_positions(7);
        let beside = after_the_giab_deletion();

        assert!(allele_is_compatible_with_partial(
            &flush_left_five,
            b"CTTAA",
            GIAB_DELETION_ALT,
            beside,
            seven
        ));
        assert!(!allele_is_compatible_with_partial(
            &flush_left_five,
            b"CTTAA",
            GIAB_DELETION_REF,
            beside,
            seven
        ));
        // And a reference read the same length fits the reference alone.
        assert!(allele_is_compatible_with_partial(
            &flush_left_five,
            b"CTTAC",
            GIAB_DELETION_REF,
            beside,
            seven
        ));
        assert!(!allele_is_compatible_with_partial(
            &flush_left_five,
            b"CTTAC",
            GIAB_DELETION_ALT,
            beside,
            seven
        ));
    }

    /// **The right border is the mirror**: a read that entered the locus from the right and ran
    /// out going left shows the reference *before* the locus and then the allele.
    #[test]
    fn a_read_flush_right_is_compared_against_the_reference_before_then_the_allele() {
        let flush_right_four = WitnessedLocusPositions::from_half_open_runs([(3, 7)])
            .expect("the fixture's runs are a witness");
        let seven = LocusLen::from_positions(7);
        let beside = ReferenceBesideLocus {
            before: b"GGAAGT",
            after: &[],
        };

        assert!(allele_is_compatible_with_partial(
            &flush_right_four,
            b"AGTC",
            GIAB_DELETION_ALT,
            beside,
            seven
        ));
        assert!(!allele_is_compatible_with_partial(
            &flush_right_four,
            b"AGTC",
            GIAB_DELETION_REF,
            beside,
            seven
        ));
        assert!(allele_is_compatible_with_partial(
            &flush_right_four,
            b"ACAT",
            GIAB_DELETION_REF,
            beside,
            seven
        ));
    }

    /// **A flank shorter than the read refuses the allele**: a carrier's read cannot run past a
    /// contig's end, and a caller that read too little flank must not be read as agreement.
    #[test]
    fn a_read_longer_than_the_allele_and_the_flank_together_fits_neither() {
        let flush_left_five = WitnessedLocusPositions::from_half_open_runs([(0, 5)])
            .expect("the fixture's runs are a witness");
        let beside = ReferenceBesideLocus {
            before: &[],
            after: b"TTA",
        };

        assert!(!allele_is_compatible_with_partial(
            &flush_left_five,
            b"CTTAA",
            GIAB_DELETION_ALT,
            beside,
            LocusLen::from_positions(7)
        ));
    }

    /// **The call the correction exists for, at its real sizes.** HG002 at 300× showed 232
    /// complete reads carrying the deletion, none carrying the reference, and 27 reads that ran
    /// out a few bases past the anchor. Compared against the allele alone those 27 fitted the
    /// reference only, and the heterozygote outscored the homozygous deletion. With the flank
    /// they fit both alleles, and the homozygous deletion wins by the complete reads' margin.
    #[test]
    fn the_giab_homozygous_deletion_is_called_homozygous_once_partials_see_the_flank() {
        let alleles = locus(&[GIAB_DELETION_REF, GIAB_DELETION_ALT]);
        let table = diploid(2);
        let view = table.view();
        let het = genotype_carrying(&table, &[1, 1]).get() as usize;
        let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
        // Base quality 30 throughout: ln(10⁻³) per read.
        let q30 = float::ln(1e-3);
        let complete = [observation(1, 0, 232, 232.0 * q30)];
        let ran_past_the_anchor = [partial(&[(0, 4)], b"CTTA", 27, 27.0 * q30)];
        let evidence = GenericSampleEvidence::new(&complete, 0.0, &ran_past_the_anchor);
        let calibration = uncalibrated();
        let spreads = spreads(&alleles, &table);

        let row = |beside: ReferenceBesideLocus<'_>| {
            let mut scratch = GenericRowScratch::default();
            let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
            let read_groups =
                ReadGroupParameters::new(&calibration, ContaminationMixture::uncontaminated());
            fill_generic_emissions(
                &evidence,
                &alleles,
                beside,
                read_groups.calibrations(),
                &mut scratch,
            );
            assemble_genotype_log_likelihood_row(
                &evidence,
                &view,
                read_groups,
                WrongReadChargeTable::over(&spreads, &view),
                &scratch,
                &mut out,
            );
            out.into_iter().map(LogProb::get).collect::<Vec<f64>>()
        };

        let without_flank = row(ReferenceBesideLocus::NONE);
        assert!(
            without_flank[het] > without_flank[hom_alt],
            "the defect: against the allele alone the heterozygote wins, {without_flank:?}"
        );
        let with_flank = row(after_the_giab_deletion());
        assert!(
            with_flank[hom_alt] > with_flank[het],
            "with the flank the homozygous deletion wins, {with_flank:?}"
        );
        // The partials now fit both alleles, so they cost the same under either genotype and
        // the margin is the complete reads' alone: `1 − ε` a read under the homozygote against
        // `½(1 − ε) + ½ε = ½` under the heterozygote, so 232 × ln(2(1 − 10⁻³)).
        let margin = with_flank[hom_alt] - with_flank[het];
        assert!(
            (margin - 232.0 * float::ln(2.0 * (1.0 - 1e-3))).abs() < 1e-9,
            "{margin}"
        );
    }

    /// **The locus's length is the reference's, not the longest allele's.** A carrier with an
    /// insertion spells more bases than the locus has positions, so measuring the locus by the
    /// widest allele would put the right border past where any read can reach — and every
    /// suffix test would stop binding.
    #[test]
    fn the_locus_length_comes_from_the_reference_not_the_longest_allele() {
        let alleles = locus(&[b"ACG", b"ACGG"]);
        let table = diploid(2);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;

        // Positions 1..3 reach the reference's right border, so this is a suffix test — and
        // neither allele ends with `TT`.
        let at_the_right_border = [partial(&[(1, 3)], b"TT", 2, -14.0)];
        let scored = row_with_partials(&[], &at_the_right_border, &alleles, &table);

        assert!((scored[hom_ref] - 2.0 * (-7.0)).abs() < 1e-12, "{scored:?}");
    }

    /// **A read cannot have shown more bases than its carrier's sequence has**, and without the
    /// length guard the two agreements overlap and say a split exists where none does: the left
    /// walk runs out of allele after three, the right agrees on one, and `3 + 1` covers four
    /// bases that are not there. Deleting the guard left the whole module green (found in
    /// review).
    #[test]
    fn a_split_refuses_bases_longer_than_the_allele() {
        assert!(!splits_into_a_prefix_and_a_suffix(b"ACTT", b"ACT"));
    }

    /// **The counting form against its own definition, over every word it can be asked about.**
    ///
    /// `splits_into_a_prefix_and_a_suffix` does not try every cut — it counts how far the allele
    /// agrees from each end and asks whether the two reach — so the two forms could differ at an
    /// off-by-one or at the length guard and nothing else would say so. This runs both over every
    /// word of up to four bases against every word of up to five, on a two-letter alphabet: 2,046
    /// pairs, which is small enough to be exhaustive and wide enough that a boundary cannot hide.
    #[test]
    fn the_counted_split_agrees_with_trying_every_cut() {
        fn some_cut_works(bases: &[u8], allele: &[u8]) -> bool {
            if allele.len() < bases.len() {
                return false;
            }
            (0..=bases.len())
                .any(|cut| allele.starts_with(&bases[..cut]) && allele.ends_with(&bases[cut..]))
        }
        fn words(max: u32) -> Vec<Vec<u8>> {
            let mut out = vec![Vec::new()];
            for len in 1..=max {
                for n in 0..(1u32 << len) {
                    out.push(
                        (0..len)
                            .map(|at| if n >> at & 1 == 0 { b'A' } else { b'C' })
                            .collect(),
                    );
                }
            }
            out
        }

        let mut compared = 0usize;
        let mut disagreeing_pairs = 0usize;
        for bases in words(4) {
            for allele in words(5) {
                let counted = splits_into_a_prefix_and_a_suffix(&bases, &allele);
                let by_hand = some_cut_works(&bases, &allele);
                assert_eq!(
                    counted,
                    by_hand,
                    "bases {} against allele {}",
                    String::from_utf8_lossy(&bases),
                    String::from_utf8_lossy(&allele)
                );
                compared += 1;
                disagreeing_pairs += usize::from(!counted);
            }
        }
        assert_eq!(compared, 31 * 63, "the sweep covers every pair");
        // **Both answers have to occur**, or the sweep is comparing one constant against another.
        assert!(disagreeing_pairs > 0 && disagreeing_pairs < compared);
    }

    /// **A partial compatible with several of a tetraploid's alleles sums their copies**, which
    /// indexes the copy-share table further than any diploid fixture reaches — and the array is
    /// sized by ploidy, so an implementation that took a maximum instead, or sized the table by
    /// something else, is only visible above two copies (found in review).
    ///
    /// The genotype carries two copies each of two alleles the read cannot tell apart, so all
    /// four copies are compatible and the share is one: the read says nothing, which is right.
    /// The genotype carrying one compatible allele and three of an incompatible one keeps a
    /// quarter.
    #[test]
    fn a_partial_compatible_with_several_alleles_sums_their_copies_at_a_tetraploid() {
        let alleles = locus(&[b"ACG", b"ACT", b"TTT"]);
        let table = GenotypeTable::build(Ploidy::try_new(4).expect("a fixture ploidy"), 3);
        let carries = |copies: &[u32]| genotype_carrying(&table, copies).get() as usize;

        // Flush left over the first two positions: `AC` matches both of the first two alleles.
        let saw_the_first_two = [partial(&[(0, 2)], b"AC", 2, -14.0)];
        let scored = row_with_partials(&[], &saw_the_first_two, &alleles, &table);

        // Two copies each of two compatible alleles — all four copies.
        assert_eq!(scored[carries(&[2, 2, 0])], every_copy_compatible(2.0));
        // One compatible copy in four, `¼(1 − ε) + ¾ε` a read; three in four, `¾(1 − ε) + ¼ε`.
        let error = float::exp(-7.0);
        let one_in_four = 2.0 * float::ln(0.25 * (1.0 - error) + 0.75 * error);
        assert!((scored[carries(&[1, 0, 3])] - one_in_four).abs() < 1e-12);
        let three_in_four = 2.0 * float::ln(0.75 * (1.0 - error) + 0.25 * error);
        assert!((scored[carries(&[2, 1, 1])] - three_in_four).abs() < 1e-12);
        // None — charged the reads' own quality, with no spread.
        assert!((scored[carries(&[0, 0, 4])] - 2.0 * (-7.0)).abs() < 1e-12);
    }

    /// **One scratch across two samples at one locus**, which is how the loop will use it and
    /// which no other fixture here exercises: every one of them stands up a fresh scratch, so a
    /// verdict left by the previous sample could not show up.
    ///
    /// The second sample has fewer partials than the first and different bases, so a cache that
    /// kept the first sample's rows would score it against the wrong reads.
    #[test]
    fn one_scratch_carries_two_samples_of_a_locus_without_mixing_them() {
        let alleles = locus(&[b"ACG", b"TTG"]);
        let table = diploid(2);
        let view = table.view();
        let spread_values = spreads(&alleles, &table);
        let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
        let mut scratch = GenericRowScratch::default();

        let mut score = |partials: &[PartialObservation]| {
            let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
            genotype_log_likelihood_row(
                &GenericSampleEvidence::new(&[], 0.0, partials),
                &alleles,
                &view,
                ReadGroupParameters::uncontaminated(&uncalibrated()),
                WrongReadChargeTable::over(&spread_values, &view),
                &mut scratch,
                &mut out,
            );
            out.into_iter().map(LogProb::get).collect::<Vec<_>>()
        };

        // A sample whose two partials both show the alternative.
        let showed_the_alternative = [
            partial(&[(0, 2)], b"TT", 1, -7.0),
            partial(&[(0, 2)], b"TT", 1, -7.0),
        ];
        let first = score(&showed_the_alternative);
        assert!((first[hom_ref] - 2.0 * (-7.0)).abs() < 1e-12);

        // A narrower sample whose one partial shows the reference: the reference homozygote
        // explains it, which it would not if the previous sample's verdicts survived.
        let showed_the_reference = [partial(&[(0, 2)], b"AC", 1, -7.0)];
        let second = score(&showed_the_reference);
        assert_eq!(second[hom_ref], every_copy_compatible(1.0));
    }

    /// **Spec §9's tests of the read-stray row** (`doc/devel/ng/spec/read_stray.md` §3.1, §5).
    mod read_stray_rows {
        use super::*;
        use crate::calling::read_stray::{ReadStrayParameters, stated_ln_placed};
        use crate::cohort_observation::{AlleleSupport, SupportedAllele};
        use crate::read::read_class::{ClassReads, ReadClassCode, ReadClassSplit};
        use crate::types::MisplacementSums;

        const BAND_ONE_IN_PLACE: ReadClassCode = ReadClassCode(3);
        const BAND_ONE_ELSEWHERE: ReadClassCode = ReadClassCode(4);

        fn stray_row(
            evidence: &GenericSampleEvidence<'_>,
            alleles: &CandidateAlleles,
            table: &GenotypeTable,
            contamination: ContaminationMixture<'_>,
            tables: &ReadStrayParameters,
        ) -> Vec<f64> {
            let calibration = uncalibrated();
            let view = table.view();
            let spreads = spreads(alleles, table);
            let mut out = vec![LogProb(f64::NAN); view.genotype_count()];
            genotype_log_likelihood_row(
                evidence,
                alleles,
                &view,
                ReadGroupParameters::new(&calibration, contamination).with_read_stray(Some(tables)),
                WrongReadChargeTable::over(&spreads, &view),
                &mut GenericRowScratch::default(),
                &mut out,
            );
            out.into_iter().map(LogProb::get).collect()
        }

        /// `observation` with every read at `mapq`.
        fn at_mapq(mut observation: GenericObservation, mapq: u32) -> GenericObservation {
            observation.mapq_sum = mapq * observation.num_reads;
            observation.mapq_sum_sq = u64::from(mapq * mapq) * u64::from(observation.num_reads);
            observation
        }

        /// The misplacement sums of `reads` reads each at `ln(1 − m) = ln_placed`.
        fn sums_of(reads: u32, ln_placed: f64) -> MisplacementSums {
            (0..reads).fold(MisplacementSums::NONE, |sums, _| sums.plus_read(ln_placed))
        }

        /// The merge row an observation came from, with its reads split as `classes`.
        fn merge_row(observation: &GenericObservation, classes: ReadClassSplit) -> SupportedAllele {
            SupportedAllele {
                allele: usize::from(observation.allele.get()),
                read_group: observation.read_group,
                support: AlleleSupport {
                    num_reads: observation.num_reads,
                    q_sum: observation.q_sum,
                    ..AlleleSupport::default()
                },
                classes,
            }
        }

        /// `observations` with [`GenericObservation::source_row`] pointing at their own index.
        fn linked(observations: &[GenericObservation]) -> Vec<GenericObservation> {
            observations
                .iter()
                .enumerate()
                .map(|(at, observation)| GenericObservation {
                    source_row: at as u32,
                    ..*observation
                })
                .collect()
        }

        /// Read group `0..4` with its table fitted and holding `entries`, no foreign share.
        fn fitted(entries: &[(ReadClassCode, f64)]) -> ReadStrayParameters {
            let mut tables = ReadStrayParameters::absent(4);
            for read_group in 0..4 {
                let mut table = vec![None; ReadClassCode::COUNT];
                for &(class, chance) in entries {
                    table[usize::from(class.0)] = Some(float::ln_1p(-chance));
                }
                tables.set_read_group(ReadGroupId(read_group), Some(table), None);
            }
            tables
        }

        fn close(one: &[f64], other: &[f64], tolerance: f64) -> bool {
            one.iter()
                .zip(other)
                .all(|(a, b)| (a - b).abs() <= tolerance)
        }

        /// **Test 1, second half.** With every table absent and the reads of a class at one
        /// MAPQ, the row is the one built read by read with `a_r` at that MAPQ: under principled's
        /// model, the same reads carrying `ln(1 − 10^(−MAPQ/10))` in their misplacement sums.
        #[test]
        fn with_every_table_absent_a_class_scores_at_its_stated_mapq() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let stated = float::ln_1p(-0.01);
            assert!((stated_ln_placed(1, 20) - stated).abs() < 1e-15);

            let bare = [
                at_mapq(observation(0, 0, 8, -24.0), 20),
                at_mapq(observation(1, 0, 4, -12.0), 20),
            ];
            let mut weighted = bare;
            weighted[0].misplacement = sums_of(8, stated);
            weighted[1].misplacement = sums_of(4, stated);
            let principled = row(
                &GenericSampleEvidence::new(&weighted, 0.0, &[]),
                &alleles,
                &table,
                &uncalibrated(),
            );

            // Without classes: each observation is one class at its mean MAPQ.
            let unclassed = stray_row(
                &GenericSampleEvidence::new(&bare, 0.0, &[]),
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &ReadStrayParameters::absent(4).with_uniform_elsewhere(),
            );
            // With classes: one class each, its reads at MAPQ 20.
            let rows: Vec<SupportedAllele> = bare
                .iter()
                .map(|observation| {
                    merge_row(
                        observation,
                        ReadClassSplit::of_class(
                            BAND_ONE_IN_PLACE,
                            observation.num_reads,
                            observation.mapq_sum,
                            MisplacementSums::NONE,
                        ),
                    )
                })
                .collect();
            let classed_observations = linked(&bare);
            let classed = stray_row(
                &GenericSampleEvidence::new(&classed_observations, 0.0, &[]).with_class_rows(&rows),
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &ReadStrayParameters::absent(4).with_uniform_elsewhere(),
            );
            // The misplacement sums round each read to a step of 2⁻³² nats, and a read the genotype
            // cannot explain magnifies that about a hundredfold (its term is near `1 − m`).
            assert!(
                close(&unclassed, &principled, 1e-6),
                "{unclassed:?} against {principled:?}"
            );
            assert!(
                close(&classed, &principled, 1e-6),
                "{classed:?} against {principled:?}"
            );
        }

        /// **A partial read whose classes are not recorded counts as placed by the aligner.** A
        /// partial carries no MAPQ sum of its own, so without classes there is no MAPQ to state a
        /// chance from, and its reads are weighed by their misplacement sums alone: the row is the
        /// one principled's model gives. Read as a MAPQ sum of zero, the three reads below were
        /// taken as certainly placed here from elsewhere: under `u = 1` they said nothing about
        /// the genotype (every genotype 0), and under the other-copy mixture each cost a genotype
        /// that explains them 690 natural-log units.
        #[test]
        fn a_partial_without_classes_counts_as_placed_by_the_aligner() {
            let alleles = locus(&[b"ACG", b"TTG"]);
            let table = diploid(2);
            let showing_the_variant = [partial(&[(0, 2)], b"TT", 3, -21.0)];
            let evidence = GenericSampleEvidence::new(&[], 0.0, &showing_the_variant);
            let principled = row(&evidence, &alleles, &table, &uncalibrated());
            let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
            let hom_alt = genotype_carrying(&table, &[0, 2]).get() as usize;
            assert!(
                principled[hom_alt] - principled[hom_ref] > 20.0,
                "the fixture's reads tell the genotypes apart: {principled:?}"
            );

            let uniform = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &ReadStrayParameters::absent(4).with_uniform_elsewhere(),
            );
            assert_eq!(uniform, principled);

            // Under the other-copy mixture a read placed here shows the same in both rows, so
            // the mixture of two equal rows is the row.
            let mixed = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &ReadStrayParameters::absent(4),
            );
            assert!(
                close(&mixed, &principled, 1e-12),
                "{mixed:?} against {principled:?}"
            );
        }

        /// **From a chance of misplacement of zero to one, variant reads never count against the
        /// variant.** Four reference and four variant reads in one sample, the variant reads' class
        /// fitted at each chance in turn. At zero the row is the one without the model; as the
        /// chance rises, what the variant reads add to the heterozygote over the reference
        /// homozygote falls and stays positive, also above one half, where no cap is applied and
        /// none is needed; at one the variant reads say nothing and the row is still finite.
        #[test]
        fn variant_reads_of_any_misplacement_chance_never_count_against_the_variant() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let reads = [observation(0, 0, 4, -28.0), observation(1, 0, 4, -28.0)];
            let hom_ref = genotype_carrying(&table, &[2, 0]).get() as usize;
            let het = genotype_carrying(&table, &[1, 1]).get() as usize;
            let rows = [
                merge_row(
                    &reads[0],
                    ReadClassSplit::of_class(BAND_ONE_IN_PLACE, 4, 240, MisplacementSums::NONE),
                ),
                merge_row(
                    &reads[1],
                    ReadClassSplit::of_class(BAND_ONE_ELSEWHERE, 4, 240, MisplacementSums::NONE),
                ),
            ];
            let observations = linked(&reads);
            let evidence =
                GenericSampleEvidence::new(&observations, 0.0, &[]).with_class_rows(&rows);
            let support_for_the_heterozygote = |chance: f64| {
                let scored = stray_row(
                    &evidence,
                    &alleles,
                    &table,
                    ContaminationMixture::uncontaminated(),
                    &fitted(&[(BAND_ONE_IN_PLACE, 0.0), (BAND_ONE_ELSEWHERE, chance)])
                        .with_uniform_elsewhere(),
                );
                assert!(
                    scored.iter().all(|value| value.is_finite()),
                    "at a chance of {chance}: {scored:?}"
                );
                (scored, chance)
            };

            let (at_zero, _) = support_for_the_heterozygote(0.0);
            let without_the_model = row(
                &GenericSampleEvidence::new(&reads, 0.0, &[]),
                &alleles,
                &table,
                &uncalibrated(),
            );
            assert!(
                close(&at_zero, &without_the_model, 1e-12),
                "{at_zero:?} against {without_the_model:?}"
            );

            // At one, only the reference reads speak: each is half as likely under the
            // heterozygote.
            let (at_one, _) = support_for_the_heterozygote(1.0);
            let reference_reads_alone = at_one[het] - at_one[hom_ref];
            assert!(
                (reference_reads_alone - 4.0 * float::ln(0.5)).abs() < 1e-2,
                "{at_one:?}"
            );

            let mut previous = f64::INFINITY;
            for chance in [0.0, 0.01, 0.3, 0.5, 0.6, 0.9, 0.999] {
                let (scored, _) = support_for_the_heterozygote(chance);
                let from_the_variant_reads = scored[het] - scored[hom_ref] - reference_reads_alone;
                assert!(
                    from_the_variant_reads > 0.0 && from_the_variant_reads < previous,
                    "at a chance of {chance} the four variant reads favour the heterozygote by \
                     {from_the_variant_reads}, after {previous}"
                );
                previous = from_the_variant_reads;
            }
        }

        /// **Test 2.** With a fitted table, a read's MAPQ enters once: the mapping-quality contrast
        /// is off, so reads whose MAPQs differ between alleles score as the same reads would at one
        /// MAPQ, with the table's chances as their misplacement weights. With the table absent the
        /// contrast is on and the row differs.
        #[test]
        fn a_fitted_table_switches_the_mapping_quality_contrast_off() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let (top_chance, band_one_chance) = (1e-6, 0.1);
            let mixed = linked(&[
                at_mapq(observation(0, 0, 10, -30.0), 60),
                at_mapq(observation(1, 0, 4, -12.0), 10),
            ]);
            let rows = [
                merge_row(
                    &mixed[0],
                    ReadClassSplit::of_class(
                        ReadClassCode::TOP_IN_PLACE,
                        10,
                        600,
                        MisplacementSums::NONE,
                    ),
                ),
                merge_row(
                    &mixed[1],
                    ReadClassSplit::of_class(BAND_ONE_IN_PLACE, 4, 40, MisplacementSums::NONE),
                ),
            ];
            let evidence = GenericSampleEvidence::new(&mixed, 0.0, &[]).with_class_rows(&rows);
            let with_table = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &fitted(&[
                    (ReadClassCode::TOP_IN_PLACE, top_chance),
                    (BAND_ONE_IN_PLACE, band_one_chance),
                ])
                .with_uniform_elsewhere(),
            );
            let without_table = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &ReadStrayParameters::absent(4).with_uniform_elsewhere(),
            );

            let mut one_mapq = [
                at_mapq(observation(0, 0, 10, -30.0), 60),
                at_mapq(observation(1, 0, 4, -12.0), 60),
            ];
            one_mapq[0].misplacement = sums_of(10, float::ln_1p(-top_chance));
            one_mapq[1].misplacement = sums_of(4, float::ln_1p(-band_one_chance));
            let principled_at_one_mapq = row(
                &GenericSampleEvidence::new(&one_mapq, 0.0, &[]),
                &alleles,
                &table,
                &uncalibrated(),
            );
            assert!(
                close(&with_table, &principled_at_one_mapq, 1e-8),
                "{with_table:?} against {principled_at_one_mapq:?}"
            );
            assert!(
                !close(&without_table, &with_table, 1e-6),
                "the contrast should move the row where the table is absent: {without_table:?}"
            );
        }

        /// **The site mixture, where nothing is misplaced, is the row without it**: with every
        /// class's chance zero both branches are the same row, and `(1 − δ)·x + δ·x = x`.
        #[test]
        fn with_no_misplacement_the_site_mixture_leaves_the_row_alone() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let reads = linked(&[
                at_mapq(observation(0, 0, 8, -24.0), 60),
                at_mapq(observation(1, 0, 2, -6.0), 60),
            ]);
            let rows: Vec<SupportedAllele> = reads
                .iter()
                .map(|observation| {
                    merge_row(
                        observation,
                        ReadClassSplit::of_class(
                            ReadClassCode::TOP_IN_PLACE,
                            observation.num_reads,
                            observation.mapq_sum,
                            MisplacementSums::NONE,
                        ),
                    )
                })
                .collect();
            let evidence = GenericSampleEvidence::new(&reads, 0.0, &[]).with_class_rows(&rows);
            let none_misplaced = fitted(&[(ReadClassCode::TOP_IN_PLACE, 0.0)]);
            let mixed = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &none_misplaced,
            );
            let uniform = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &none_misplaced.clone().with_uniform_elsewhere(),
            );
            assert!(
                close(&mixed, &uniform, 1e-12),
                "{mixed:?} against {uniform:?}"
            );
        }

        /// **Two well-placed variant reads are no longer explained away read by read.** Under
        /// `u = 1` each variant read at `0/0` costs about `ln t`; under the site mixture a
        /// misplaced-variant explanation costs `δ` once, so `0/0` sits further below `0/1`.
        #[test]
        fn the_site_mixture_keeps_a_heterozygote_with_two_well_placed_variant_reads() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let reads = linked(&[
                at_mapq(observation(0, 0, 8, -80.0), 60),
                at_mapq(observation(1, 0, 2, -20.0), 60),
            ]);
            let rows: Vec<SupportedAllele> = reads
                .iter()
                .map(|observation| {
                    merge_row(
                        observation,
                        ReadClassSplit::of_class(
                            ReadClassCode::TOP_IN_PLACE,
                            observation.num_reads,
                            observation.mapq_sum,
                            MisplacementSums::NONE,
                        ),
                    )
                })
                .collect();
            let evidence = GenericSampleEvidence::new(&reads, 0.0, &[]).with_class_rows(&rows);
            let tables = fitted(&[(ReadClassCode::TOP_IN_PLACE, 1e-3)]);
            let mixed = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables,
            );
            let uniform = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables.clone().with_uniform_elsewhere(),
            );
            // Genotype order: 0/0, 0/1, 1/1.
            let gap = |row: &[f64]| row[1] - row[0];
            assert!(
                gap(&mixed) > gap(&uniform) + 2.0,
                "0/1 over 0/0: {} with the site mixture, {} at u = 1",
                gap(&mixed),
                gap(&uniform)
            );
        }

        /// **Test 3.** An observation split by class scores as its classes scored apart: one
        /// observation of five reads, two in a low-MAPQ class and three at the top, against the
        /// same reads as two observations of one class each.
        #[test]
        fn an_observation_split_by_class_scores_as_its_classes_apart() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let tables = fitted(&[(BAND_ONE_ELSEWHERE, 0.2)]);
            let two_low = ClassReads {
                class: BAND_ONE_ELSEWHERE,
                reads: 2,
                mapq_sum: 30,
                misplacement: sums_of(2, -0.5),
            };
            let three_top = ClassReads {
                class: ReadClassCode::TOP_IN_PLACE,
                reads: 3,
                mapq_sum: 180,
                misplacement: MisplacementSums::NONE,
            };
            let reference_reads = at_mapq(observation(0, 0, 6, -18.0), 60);
            let reference_split = ReadClassSplit::of_class(
                ReadClassCode::TOP_IN_PLACE,
                6,
                360,
                MisplacementSums::NONE,
            );

            let pooled = linked(&[reference_reads, at_mapq(observation(1, 0, 5, -15.0), 42)]);
            let pooled_rows = [
                merge_row(&pooled[0], reference_split.clone()),
                merge_row(
                    &pooled[1],
                    ReadClassSplit::from_entries([two_low, three_top]),
                ),
            ];
            let as_one = stray_row(
                &GenericSampleEvidence::new(&pooled, 0.0, &[]).with_class_rows(&pooled_rows),
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables,
            );

            let apart = linked(&[
                reference_reads,
                at_mapq(observation(1, 0, 2, -6.0), 15),
                at_mapq(observation(1, 1, 3, -9.0), 60),
            ]);
            let apart_rows = [
                merge_row(&apart[0], reference_split),
                merge_row(&apart[1], ReadClassSplit::from_entries([two_low])),
                merge_row(&apart[2], ReadClassSplit::from_entries([three_top])),
            ];
            let as_two = stray_row(
                &GenericSampleEvidence::new(&apart, 0.0, &[]).with_class_rows(&apart_rows),
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables,
            );
            assert!(
                close(&as_one, &as_two, 1e-12),
                "{as_one:?} against {as_two:?}"
            );
        }

        /// **Test 5.** The slot is chosen per read group (`read_stray.md` §5.1, amended
        /// 2026-12-17): a read group with `s` is scored with `s` alone, its own `c` ignored, so
        /// no read counts twice; a read group without `s` is scored with `c` alone; and a run
        /// with no `s` anywhere gives the rows it gave before `s` existed.
        ///
        /// Read group 0 carries `s = 0.05`; read group 1 none. Every read group is contaminated at
        /// `c = 0.02`.
        #[test]
        fn each_read_group_is_scored_with_its_own_share_or_with_contamination() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let of_read_group = |read_group: u32| {
                [
                    observation(0, read_group, 9, -27.0),
                    observation(1, read_group, 3, -9.0),
                ]
            };
            let mut with_share = ReadStrayParameters::absent(4);
            with_share.set_read_group(ReadGroupId(0), None, Some(0.05));
            let without_share = ReadStrayParameters::absent(4);
            let fractions = every_read_group_contaminated_at(0.02);
            let frequencies = [0.9, 0.1];
            let row = |supported: &[GenericObservation],
                       contamination: ContaminationMixture<'_>,
                       tables: &ReadStrayParameters| {
                stray_row(
                    &GenericSampleEvidence::new(supported, 0.0, &[]),
                    &alleles,
                    &table,
                    contamination,
                    tables,
                )
            };

            // Read group 0: `s`, whatever the contamination says.
            let shared = of_read_group(0);
            let contaminated = row(&shared, one_batch(&fractions, &frequencies), &with_share);
            let clean = row(&shared, ContaminationMixture::uncontaminated(), &with_share);
            assert_eq!(contaminated, clean, "`c` is ignored where `s` is taken");
            let under_c_alone = row(&shared, one_batch(&fractions, &frequencies), &without_share);
            assert!(
                !close(&contaminated, &under_c_alone, 1e-6),
                "`s` moves the row away from the one `c` alone gives"
            );

            // Read group 1: no `s`, so `c`, exactly as a run without any `s` scores it.
            let unshared = of_read_group(1);
            assert_eq!(
                row(&unshared, one_batch(&fractions, &frequencies), &with_share),
                row(
                    &unshared,
                    one_batch(&fractions, &frequencies),
                    &without_share
                ),
            );
            assert!(!close(
                &row(&unshared, one_batch(&fractions, &frequencies), &with_share),
                &row(
                    &unshared,
                    ContaminationMixture::uncontaminated(),
                    &with_share
                ),
                1e-6
            ));
        }
        /// **Review 2026-12-20.** Reads of both alleles whose chance of being placed here is zero leave
        /// a row that still ranks the genotypes: under the other-copy mixture each such read is
        /// impossible in one of the two rows, and both rows become −∞ for every genotype.
        #[test]
        fn reads_placed_nowhere_of_both_alleles_leave_a_finite_row() {
            let alleles = locus(&[b"A", b"C"]);
            let table = diploid(2);
            let both = linked(&[
                at_mapq(observation(0, 0, 5, -15.0), 60),
                at_mapq(observation(1, 0, 5, -15.0), 60),
            ]);
            let rows: Vec<SupportedAllele> = both
                .iter()
                .map(|observation| {
                    merge_row(
                        observation,
                        ReadClassSplit::of_class(
                            ReadClassCode::TOP_IN_PLACE,
                            observation.num_reads,
                            observation.mapq_sum,
                            MisplacementSums::NONE,
                        ),
                    )
                })
                .collect();
            let evidence = GenericSampleEvidence::new(&both, 0.0, &[]).with_class_rows(&rows);
            // A chance of 1, which `from_section` accepts from a file.
            let tables = fitted(&[(ReadClassCode::TOP_IN_PLACE, 1.0)]);
            assert!(
                tables.site_divergence().is_some(),
                "run without PVC_READ_STRAY_SITE: the mixture is the default"
            );

            // As before the amendment: reads from elsewhere at `u`, a finite row.
            let uniform = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables.clone().with_uniform_elsewhere(),
            );
            assert!(uniform.iter().all(|value| value.is_finite()), "{uniform:?}");

            // Under the mixture: fails today, every entry −∞.
            let mixed = stray_row(
                &evidence,
                &alleles,
                &table,
                ContaminationMixture::uncontaminated(),
                &tables,
            );
            assert!(mixed.iter().all(|value| value.is_finite()), "{mixed:?}");
        }
    }
}
