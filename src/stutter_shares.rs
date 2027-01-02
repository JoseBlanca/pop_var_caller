//! **What stutter moves between one sample's reference and alternative read counts at one
//! record** — the two numbers the hidden-duplication filter needs to tell a homozygote whose reads
//! stuttered from a sample with an extra copy
//! (`doc/devel/ng/spec/hidden_paralog_filter.md` §3.2).
//!
//! Computed where the record is built ([`crate::run::stutter_moves`]), carried on the record and on
//! the filter's spill, and read by the scorer ([`crate::paralog::locus_score`]).

/// The two shares, each in units of 1/65535, so that a sample costs the spill four bytes and what
/// is scored is what was written, bit for bit.
///
/// **Both zero ([`Self::NONE`]) wherever stutter moves nothing**: every SNP and indel outside an
/// STR segment, and every STR record none of whose alleles stutters into another.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StutterShares {
    /// Of the counted reads of reference molecules, the share counted to an alternative.
    reference_as_alternative: u16,
    /// Of the counted reads of alternative molecules, the share counted to the reference.
    alternative_as_reference: u16,
}

impl StutterShares {
    /// Stutter moves no read.
    pub const NONE: Self = Self {
        reference_as_alternative: 0,
        alternative_as_reference: 0,
    };

    /// The nearest representable pair to two shares in `[0, 1]`. A share below 1 in 131,070 is
    /// zero.
    #[must_use]
    pub fn new(reference_as_alternative: f64, alternative_as_reference: f64) -> Self {
        // `as` saturates, and sends a `NaN` to zero.
        let units = |share: f64| (share * f64::from(u16::MAX)).round() as u16;
        Self {
            reference_as_alternative: units(reference_as_alternative),
            alternative_as_reference: units(alternative_as_reference),
        }
    }

    /// Of the counted reads of reference molecules, the share counted to an alternative.
    #[inline]
    #[must_use]
    pub fn reference_as_alternative(self) -> f64 {
        f64::from(self.reference_as_alternative) / f64::from(u16::MAX)
    }

    /// Of the counted reads of alternative molecules, the share counted to the reference.
    #[inline]
    #[must_use]
    pub fn alternative_as_reference(self) -> f64 {
        f64::from(self.alternative_as_reference) / f64::from(u16::MAX)
    }

    /// The pair as the spill writes it, the reference's share first.
    #[inline]
    #[must_use]
    pub fn to_units(self) -> [u16; 2] {
        [self.reference_as_alternative, self.alternative_as_reference]
    }

    /// The pair [`Self::to_units`] gave.
    #[inline]
    #[must_use]
    pub fn from_units([reference_as_alternative, alternative_as_reference]: [u16; 2]) -> Self {
        Self {
            reference_as_alternative,
            alternative_as_reference,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_share_comes_back_in_its_own_place_to_within_half_a_unit() {
        let shares = StutterShares::new(0.2, 0.07);
        assert!((shares.reference_as_alternative() - 0.2).abs() < 1e-5);
        assert!((shares.alternative_as_reference() - 0.07).abs() < 1e-5);
        assert_eq!(StutterShares::from_units(shares.to_units()), shares);
    }

    #[test]
    fn a_share_too_small_to_write_is_no_stutter() {
        assert_eq!(StutterShares::new(1e-300, 5e-6), StutterShares::NONE);
        assert_eq!(StutterShares::new(f64::NAN, -0.1), StutterShares::NONE);
    }
}
