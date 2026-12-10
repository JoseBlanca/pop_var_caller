//! **One marker per stretch of genome**, so that a stretch dense in variants does not outvote the
//! rest (owner decision 2026-12-08; `doc/devel/reports/cohort_groups_2026-12-08.md` §9).
//!
//! The similarity between samples is a sum over markers, so a wild introgression carrying seven
//! times the background's variants would otherwise count seven times. Cutting the genome into
//! segments and keeping one marker in each gives every stretch one vote.
//!
//! **Segments are counted in census positions, not bases.** The census draws its ordinary
//! positions uniformly over the analysed genome outside repeats, so equal runs of census positions
//! are stretches of nearly equal length: about 400 positions a segment at the two-million budget
//! and 5,000 segments, so the lengths agree within about 5%. This needs no contig lengths, and an
//! analysed genome made of separate windows needs no special case.

use crate::splitmix::splitmix64;

/// The markers kept, one per segment where a segment holds any: indices into `census_index`,
/// ascending.
///
/// `census_index` is each marker's index among the census's ordinary positions, ascending;
/// `census_positions` how many such positions there are. The positions are cut into `segments`
/// runs of equal count, and in each run the marker kept is the one whose index has the lowest
/// `splitmix64` value: random within the segment, the same in every run, and not tilted towards a
/// segment's start.
///
/// # Panics
///
/// When an index is not below `census_positions`, or `census_index` is not ascending.
#[must_use]
pub fn one_marker_per_segment(
    census_index: &[u64],
    census_positions: u64,
    segments: u64,
) -> Vec<usize> {
    assert!(
        census_index.windows(2).all(|pair| pair[0] < pair[1]),
        "markers in census order"
    );
    let segments = segments.max(1);
    let segment_of = |index: u64| -> u64 {
        assert!(
            index < census_positions,
            "a census index below {census_positions}"
        );
        u64::try_from(u128::from(index) * u128::from(segments) / u128::from(census_positions))
            .expect("below the segment count")
    };
    let mut kept = Vec::new();
    let mut current: Option<(u64, usize, u64)> = None; // segment, marker, its rank
    for (marker, &index) in census_index.iter().enumerate() {
        let segment = segment_of(index);
        let rank = splitmix64(index);
        match current {
            Some((at, _, best)) if at == segment => {
                if rank < best {
                    current = Some((segment, marker, rank));
                }
            }
            _ => {
                if let Some((_, chosen, _)) = current {
                    kept.push(chosen);
                }
                current = Some((segment, marker, rank));
            }
        }
    }
    if let Some((_, chosen, _)) = current {
        kept.push(chosen);
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_marker_is_kept_in_each_segment_that_holds_any() {
        // 1,000 census positions in 10 segments of 100; markers at every third position except in
        // segment 4, which holds none.
        let markers: Vec<u64> = (0..1000)
            .step_by(3)
            .filter(|i| !(400..500).contains(i))
            .collect();
        let kept = one_marker_per_segment(&markers, 1000, 10);
        let segments: Vec<u64> = kept.iter().map(|&m| markers[m] / 100).collect();
        assert_eq!(segments, vec![0, 1, 2, 3, 5, 6, 7, 8, 9]);
        // The one kept has the lowest rank in its segment.
        for &m in &kept {
            let segment = markers[m] / 100;
            let lowest = markers
                .iter()
                .filter(|&&i| i / 100 == segment)
                .map(|&i| splitmix64(i))
                .min()
                .expect("the segment holds markers");
            assert_eq!(splitmix64(markers[m]), lowest);
        }
    }

    #[test]
    fn more_segments_than_markers_keeps_every_marker() {
        let markers = [5, 17, 900];
        assert_eq!(one_marker_per_segment(&markers, 1000, 5000), vec![0, 1, 2]);
    }
}
