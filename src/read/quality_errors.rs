//! **The error each stated base quality is charged**: a read group's base-quality recalibration
//! table ([`RecalibrationTable`]) and one sample's set of them ([`SampleQualityErrors`]).
//!
//! The types a prepared read carries and the walk looks a quality up in. How a table is measured
//! is [`crate::base_quality_recalibration`]'s; this module holds only the lookup, so the read
//! does not depend on the measuring (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4).
//!
//! **A base that repeats the base read just before it** (spec `base_quality_recalibration.md`
//! §3.5). An Illumina read that has just been sequenced through a run of one base misreads
//! the next base as one more base of the run far more often than its stated quality says:
//! on HG002 at 30x, a base of stated quality 15 to 24 that extends a run of 3 or 4 is wrong 1.5 to
//! 2.3 times its stated rate, against 0.3 to 0.4 times for a base that does not extend a run. A
//! table may therefore carry, for each [run class](run_extension_class), the quality whose error
//! is the one measured for that class; [`RecalibrationTable::apply_run_extension`] writes it into
//! a read's qualities before the walk converts any of them, so every place that turns a quality
//! into an error charges the class's error. The run is read off the read's own bases, in the
//! direction it was sequenced.

use crate::read::read_class::ReadGroupShape;
use std::sync::{Arc, OnceLock};

use crate::read::prepared_read::phred_to_ln_perr;
use crate::types::ReadGroupId;

/// One entry per possible `u8` quality, so a quality indexes a table without a bounds check. SAM
/// qualities run 0 to 93; the rest are never filled by real data.
pub const QUALITY_SLOTS: usize = 256;

/// How many classes of run a base can extend: the run of identical bases read just before it,
/// 1, 2, 3, 4 to 5, or 6 or more bases long.
pub const RUN_EXTENSION_CLASSES: usize = 5;

/// The longest run [`run_extension_class`] counts; longer runs share the last class.
const LONGEST_RUN_COUNTED: usize = 6;

/// **Which run the base at `offset` extends**, in the direction the read was sequenced: `None`
/// when the base read just before it is a different base (or there is none, or either is not
/// `A`, `C`, `G` or `T`); otherwise the class of the number of identical bases read just before
/// it: 0 for 1 base, 1 for 2, 2 for 3, 3 for 4 or 5, 4 for 6 or more.
///
/// `seq` is the read's bases as stored, left to right on the reference. A forward read was
/// sequenced left to right, so the bases read before `offset` are on its left; a reverse read was
/// sequenced right to left, so they are on its right.
#[must_use]
pub fn run_extension_class(seq: &[u8], offset: usize, reverse: bool) -> Option<usize> {
    let base = *seq.get(offset)?;
    if !matches!(base, b'A' | b'C' | b'G' | b'T') {
        return None;
    }
    let mut run = 0usize;
    while run < LONGEST_RUN_COUNTED {
        let before = if reverse {
            seq.get(offset + run + 1)
        } else {
            offset.checked_sub(run + 1).and_then(|at| seq.get(at))
        };
        if before != Some(&base) {
            break;
        }
        run += 1;
    }
    match run {
        0 => None,
        1 => Some(0),
        2 => Some(1),
        3 => Some(2),
        4 | 5 => Some(3),
        _ => Some(4),
    }
}

/// For every stated quality, the natural log of the error the walk charges a base of that quality.
#[derive(Debug, Clone, PartialEq)]
pub struct RecalibrationTable {
    ln_errors: [f64; QUALITY_SLOTS],
    /// For each [run class](run_extension_class), the quality a base of that class is given in
    /// place of its stated one: the highest quality this table charges at least the class's own
    /// measured error. `None` when no class was measured; a class not measured maps every
    /// quality to itself.
    run_extension_quality: Option<Arc<[[u8; QUALITY_SLOTS]; RUN_EXTENSION_CLASSES]>>,
}

impl RecalibrationTable {
    /// The table that charges every quality its stated error: exactly what
    /// [`phred_to_ln_perr`] gives, bit for bit.
    #[must_use]
    pub fn identity() -> Self {
        let mut ln_errors = [0.0; QUALITY_SLOTS];
        for (quality, ln_error) in ln_errors.iter_mut().enumerate() {
            *ln_error = phred_to_ln_perr(quality as u8);
        }
        Self {
            ln_errors,
            run_extension_quality: None,
        }
    }

    /// A table from its natural-log errors, one per quality; for
    /// [`crate::base_quality_recalibration`], which measures them.
    #[must_use]
    pub(crate) fn from_ln_errors(ln_errors: [f64; QUALITY_SLOTS]) -> Self {
        Self {
            ln_errors,
            run_extension_quality: None,
        }
    }

    /// This table, with each measured run class's errors: `class_tables[c]` is the table measured
    /// on the bases of class `c` alone, `None` where that class was not measured. A base of a
    /// measured class is then given the highest quality this table charges at least the class
    /// table's error at its stated quality, so this table's lookup charges it the class's error,
    /// rounded toward the larger error by at most one quality step. A base of stated quality 0
    /// keeps 0, and no other base is given 0, which the walk reserves for a base it charges
    /// nothing.
    #[must_use]
    pub fn with_run_extension(
        mut self,
        class_tables: &[Option<RecalibrationTable>; RUN_EXTENSION_CLASSES],
    ) -> Self {
        if class_tables.iter().all(Option::is_none) {
            self.run_extension_quality = None;
            return self;
        }
        let mut remap = [[0u8; QUALITY_SLOTS]; RUN_EXTENSION_CLASSES];
        for (table, class_remap) in class_tables.iter().zip(remap.iter_mut()) {
            for (quality, slot) in class_remap.iter_mut().enumerate() {
                let stated = quality as u8;
                *slot = match table {
                    Some(table) if quality > 0 => self
                        .highest_quality_charging_at_least(table.ln_error(stated))
                        .max(1),
                    _ => stated,
                };
            }
        }
        self.run_extension_quality = Some(Arc::new(remap));
        self
    }

    /// Whether this table gives some run class its own errors.
    #[cfg(test)]
    #[must_use]
    pub fn has_run_extension(&self) -> bool {
        self.run_extension_quality.is_some()
    }

    /// The quality a base of stated `quality` and run class `class` is given (see
    /// [`with_run_extension`](Self::with_run_extension)); the stated quality where no class was
    /// measured.
    #[must_use]
    pub fn run_extended_quality(&self, class: usize, quality: u8) -> u8 {
        match &self.run_extension_quality {
            Some(remap) => remap[class][usize::from(quality)],
            None => quality,
        }
    }

    /// **Give every base of a read that extends a run the quality of its class**, in place:
    /// `seq` and `qualities` are the read's bases and stated qualities, as stored, and `reverse`
    /// whether it was sequenced right to left. Nothing changes where no class was measured.
    pub fn apply_run_extension(&self, seq: &[u8], qualities: &mut [u8], reverse: bool) {
        let Some(remap) = &self.run_extension_quality else {
            return;
        };
        for (offset, quality) in qualities.iter_mut().enumerate() {
            if let Some(class) = run_extension_class(seq, offset, reverse) {
                *quality = remap[class][usize::from(*quality)];
            }
        }
    }

    /// The identity table behind one shared handle, made once: what every read prepared without
    /// a recalibration carries, at the cost of a reference count rather than 2 KB a read.
    #[must_use]
    pub fn shared_identity() -> Arc<Self> {
        static IDENTITY: OnceLock<Arc<RecalibrationTable>> = OnceLock::new();
        Arc::clone(IDENTITY.get_or_init(|| Arc::new(Self::identity())))
    }

    /// Each quality's error multiplied by `factor`, for tests of the places a quality becomes an
    /// error: a table that doubles every error must double what each of them charges.
    #[cfg(test)]
    #[must_use]
    pub fn scaled_identity(factor: f64) -> Self {
        let mut table = Self::identity();
        for ln_error in table.ln_errors.iter_mut().skip(1) {
            *ln_error += crate::float::ln(factor);
        }
        table
    }

    /// **The highest stated quality this table charges at least `ln_error`**: the inverse of
    /// [`ln_error`](Self::ln_error), rounding toward the larger error.
    ///
    /// For the mate-overlap rule, which combines two bases into one quality: the combined error is
    /// worked out from each mate's own charged error, and this finds the stated quality that the
    /// keeper's table charges that error. With the identity table it is the Phred value of
    /// `ln_error` rounded down, so the rule's old integer arithmetic comes back exactly. The table's
    /// errors never fall as quality falls, so the qualities charging at least `ln_error` are 0 up
    /// to some highest one. A tolerance of 10⁻⁹ in the logarithm keeps a sum that should land
    /// exactly on a quality from missing it by a rounding error.
    #[must_use]
    pub fn highest_quality_charging_at_least(&self, ln_error: f64) -> u8 {
        let charged = self
            .ln_errors
            .partition_point(|&error| error >= ln_error - 1e-9);
        u8::try_from(charged.saturating_sub(1)).expect("a table has 256 entries")
    }

    /// The natural log of the error charged to a base of stated quality `quality`.
    #[inline]
    #[must_use]
    pub fn ln_error(&self, quality: u8) -> f64 {
        self.ln_errors[usize::from(quality)]
    }
}

/// **One sample's tables, one per read group**, as the walk applies them: the table of every read
/// group the first pass measured, indexed by [`ReadGroupId`], and the identity for any other.
///
/// Indexed by the run's read-group numbering, which is what a read carries, so a lookup is one
/// index. A read group with no entry, such as another sample's, is charged its stated qualities.
///
/// **It also carries each read group's [`ReadGroupShape`]** (`read_stray.md` §3.4): the first pass
/// measures both, and both travel the same road to the read preparer, which gives each read its
/// class from the shape.
#[derive(Debug, Clone, Default)]
pub struct SampleQualityErrors {
    by_read_group: ByReadGroup<Arc<RecalibrationTable>>,
    shapes: ByReadGroup<ReadGroupShape>,
}

/// **One value a read group, indexed from the sample's lowest read-group number.** A run numbers
/// read groups across all its samples, so indexing from 0 made every sample's vectors as long as
/// the run's read-group count: 16 bytes × N² over N samples of one read group (8 for a table
/// pointer, 8 for a shape), 400 MB at 5,000 (review `base_quality_recalibration_2026-12-21.md`).
/// A sample's read groups are numbered together, so the span from its lowest to its highest is
/// its own count, and the lookup stays an index.
#[derive(Debug, Clone)]
struct ByReadGroup<T> {
    first: usize,
    slots: Vec<Option<T>>,
}

impl<T> Default for ByReadGroup<T> {
    fn default() -> Self {
        Self {
            first: 0,
            slots: Vec::new(),
        }
    }
}

impl<T: Clone> ByReadGroup<T> {
    fn insert(&mut self, read_group: ReadGroupId, value: T) {
        let id = read_group.get() as usize;
        if self.slots.is_empty() {
            self.first = id;
        } else if id < self.first {
            let mut grown = vec![None; self.first - id];
            grown.append(&mut self.slots);
            self.slots = grown;
            self.first = id;
        }
        let at = id - self.first;
        if at >= self.slots.len() {
            self.slots.resize(at + 1, None);
        }
        self.slots[at] = Some(value);
    }

    fn get(&self, read_group: ReadGroupId) -> Option<&T> {
        let at = (read_group.get() as usize).checked_sub(self.first)?;
        self.slots.get(at)?.as_ref()
    }
}

impl SampleQualityErrors {
    /// A set holding `tables`, each under its read group.
    #[must_use]
    pub fn from_tables(
        tables: impl IntoIterator<Item = (ReadGroupId, RecalibrationTable)>,
    ) -> Self {
        let mut by_read_group = ByReadGroup::default();
        for (read_group, table) in tables {
            by_read_group.insert(read_group, Arc::new(table));
        }
        Self {
            by_read_group,
            shapes: ByReadGroup::default(),
        }
    }

    /// The same set, giving each read group of `shapes` its shape.
    #[must_use]
    pub fn with_shapes(
        mut self,
        shapes: impl IntoIterator<Item = (ReadGroupId, ReadGroupShape)>,
    ) -> Self {
        for (read_group, shape) in shapes {
            self.shapes.insert(read_group, shape);
        }
        self
    }

    /// The shape a read of `read_group` is classed against: [`ReadGroupShape::FALLBACK`] where
    /// none was measured.
    #[must_use]
    pub fn shape_of(&self, read_group: ReadGroupId) -> ReadGroupShape {
        self.shapes
            .get(read_group)
            .copied()
            .unwrap_or(ReadGroupShape::FALLBACK)
    }

    /// The table a read of `read_group` is charged by.
    #[must_use]
    pub fn of(&self, read_group: ReadGroupId) -> Arc<RecalibrationTable> {
        match self.by_read_group.get(read_group) {
            Some(table) => Arc::clone(table),
            None => RecalibrationTable::shared_identity(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **A sample's lookups hold its own read groups, not the run's**, and answer for each as
    /// before: read groups numbered 4,995 to 4,997 in a run of 5,000 take three slots, not 4,998;
    /// one added below the first still answers; one never given takes the identity table and the
    /// fallback shape.
    #[test]
    fn a_samples_lookups_span_its_own_read_groups() {
        let id = ReadGroupId;
        let errors = SampleQualityErrors::from_tables([
            (id(4_997), RecalibrationTable::identity()),
            (id(4_995), RecalibrationTable::identity()),
        ])
        .with_shapes([(id(4_996), ReadGroupShape::FALLBACK)]);
        assert_eq!(errors.by_read_group.slots.len(), 3);
        assert_eq!(errors.shapes.slots.len(), 1);
        assert!(errors.by_read_group.get(id(4_995)).is_some());
        assert!(errors.by_read_group.get(id(4_996)).is_none());
        assert!(errors.by_read_group.get(id(4_997)).is_some());
        assert!(errors.by_read_group.get(id(4_998)).is_none());
        assert!(errors.by_read_group.get(id(0)).is_none());
        assert_eq!(errors.shape_of(id(7)), ReadGroupShape::FALLBACK);
    }

    #[test]
    fn a_base_extends_the_run_read_just_before_it_in_its_own_direction() {
        // Left to right: G G G T G. A forward read reads the T after three Gs, and the last G
        // after one T.
        let seq = b"GGGTG";
        assert_eq!(run_extension_class(seq, 0, false), None);
        assert_eq!(run_extension_class(seq, 1, false), Some(0));
        assert_eq!(run_extension_class(seq, 2, false), Some(1));
        assert_eq!(run_extension_class(seq, 3, false), None);
        assert_eq!(run_extension_class(seq, 4, false), None);
        // A reverse read reads right to left: the T is read after one G, the third G after the T.
        assert_eq!(run_extension_class(seq, 4, true), None);
        assert_eq!(run_extension_class(seq, 3, true), None);
        assert_eq!(run_extension_class(seq, 2, true), None);
        assert_eq!(run_extension_class(seq, 1, true), Some(0));
        assert_eq!(run_extension_class(seq, 0, true), Some(1));
    }

    #[test]
    fn runs_of_four_and_five_share_a_class_and_six_or_more_share_the_last() {
        let seq = b"AAAAAAAAAC";
        assert_eq!(run_extension_class(seq, 4, false), Some(3));
        assert_eq!(run_extension_class(seq, 5, false), Some(3));
        assert_eq!(run_extension_class(seq, 6, false), Some(4));
        assert_eq!(run_extension_class(seq, 8, false), Some(4));
        assert_eq!(run_extension_class(b"NNNN", 2, false), None);
    }

    #[test]
    fn a_class_table_sets_the_quality_whose_error_this_table_charges() {
        let base = RecalibrationTable::identity();
        // Class 2 (a run of 3) measured at ten times the stated error at every quality.
        let mut classes: [Option<RecalibrationTable>; RUN_EXTENSION_CLASSES] = Default::default();
        classes[2] = Some(RecalibrationTable::scaled_identity(10.0));
        let table = base.with_run_extension(&classes);
        assert!(table.has_run_extension());
        assert_eq!(table.run_extended_quality(2, 30), 20);
        assert_eq!(table.run_extended_quality(2, 0), 0);
        // Ten times a quality-5 error is above 1; the base still keeps a quality above 0.
        assert_eq!(table.run_extended_quality(2, 5), 1);
        // A class not measured keeps its stated quality.
        assert_eq!(table.run_extended_quality(0, 30), 30);
        // GGGTGGG T at quality 30 read forward: only the bases that extend a run of 3 move.
        let seq = b"GGGGTTTT";
        let mut qualities = vec![30u8; seq.len()];
        table.apply_run_extension(seq, &mut qualities, false);
        assert_eq!(qualities, vec![30, 30, 30, 20, 30, 30, 30, 20]);
        let mut qualities = vec![30u8; seq.len()];
        table.apply_run_extension(seq, &mut qualities, true);
        assert_eq!(qualities, vec![20, 30, 30, 30, 20, 30, 30, 30]);
    }

    #[test]
    fn no_measured_class_leaves_the_table_and_the_qualities_unchanged() {
        let classes: [Option<RecalibrationTable>; RUN_EXTENSION_CLASSES] = Default::default();
        let table = RecalibrationTable::identity().with_run_extension(&classes);
        assert_eq!(table, RecalibrationTable::identity());
        let mut qualities = vec![30u8; 6];
        table.apply_run_extension(b"GGGGGG", &mut qualities, false);
        assert_eq!(qualities, vec![30u8; 6]);
    }
}
