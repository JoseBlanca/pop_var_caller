//! **The error each stated base quality is charged**: a read group's base-quality recalibration
//! table ([`RecalibrationTable`]) and one sample's set of them ([`SampleQualityErrors`]).
//!
//! The types a prepared read carries and the walk looks a quality up in. How a table is measured
//! is [`crate::base_quality_recalibration`]'s; this module holds only the lookup, so the read
//! does not depend on the measuring (`doc/devel/ng/spec/base_quality_recalibration.md` §3.4).

use std::sync::{Arc, OnceLock};

use crate::read::prepared_read::phred_to_ln_perr;
use crate::types::ReadGroupId;

/// One entry per possible `u8` quality, so a quality indexes a table without a bounds check. SAM
/// qualities run 0 to 93; the rest are never filled by real data.
pub const QUALITY_SLOTS: usize = 256;

/// For every stated quality, the natural log of the error the walk charges a base of that quality.
#[derive(Debug, Clone, PartialEq)]
pub struct RecalibrationTable {
    ln_errors: [f64; QUALITY_SLOTS],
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
        Self { ln_errors }
    }

    /// A table from its natural-log errors, one per quality; for
    /// [`crate::base_quality_recalibration`], which measures them.
    #[must_use]
    pub(crate) fn from_ln_errors(ln_errors: [f64; QUALITY_SLOTS]) -> Self {
        Self { ln_errors }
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
#[derive(Debug, Clone, Default)]
pub struct SampleQualityErrors {
    by_read_group: Vec<Option<Arc<RecalibrationTable>>>,
}

impl SampleQualityErrors {
    /// A set holding `tables`, each under its read group.
    #[must_use]
    pub fn from_tables(
        tables: impl IntoIterator<Item = (ReadGroupId, RecalibrationTable)>,
    ) -> Self {
        let mut by_read_group: Vec<Option<Arc<RecalibrationTable>>> = Vec::new();
        for (read_group, table) in tables {
            let at = read_group.get() as usize;
            if at >= by_read_group.len() {
                by_read_group.resize(at + 1, None);
            }
            by_read_group[at] = Some(Arc::new(table));
        }
        Self { by_read_group }
    }

    /// The table a read of `read_group` is charged by.
    #[must_use]
    pub fn of(&self, read_group: ReadGroupId) -> Arc<RecalibrationTable> {
        match self.by_read_group.get(read_group.get() as usize) {
            Some(Some(table)) => Arc::clone(table),
            _ => RecalibrationTable::shared_identity(),
        }
    }
}
