//! **How alike two samples' genotypes are, summed over markers**: the samples × samples matrix
//! the cohort's axes of variation are the eigenvectors of.
//!
//! Each marker contributes, for every pair of samples, the product of their expected allele
//! copies, each centred on twice the marker's pooled frequency and divided by `√(p(1−p))`, so a
//! rare allele's contribution is not swamped by a common one. This is the matrix population
//! structure methods build (`PCAngsd` starts from it), and the one the contamination fit uses for
//! each sample's place in the cohort.

use rayon::prelude::*;

/// How many markers' centred values [`similarity_matrix`] holds at once: 256 markers of 2,000
/// samples is 4 MB.
pub const MARKERS_A_BLOCK: usize = 256;

/// The samples × samples sum, over `markers` markers, of the products of two samples' centred and
/// scaled values; row-major.
///
/// `centred_row(marker, row)` writes marker `marker`'s value for every sample into `row` (one entry
/// a sample), already centred and scaled. The caller decides how: the contamination fit and the
/// group fit centre expected copies the same way, but hold them differently.
///
/// **Built a row at a time across threads, and the same to the bit as one thread adding marker
/// after marker**: each entry is the sum of its products in marker order, starting from zero, so
/// how the rows are shared out changes nothing. The cost is samples² × markers; at 2,000 samples
/// and 35,000 markers one thread took 40 s (B15, 2026-11-30). The markers are taken a block at a
/// time so the centred values held are a block's, not every marker's.
pub fn similarity_matrix(
    samples: usize,
    markers: usize,
    mut centred_row: impl FnMut(usize, &mut [f64]),
) -> Vec<f64> {
    let mut gram = vec![0.0_f64; samples * samples];
    if samples == 0 {
        return gram;
    }
    let mut centred = vec![0.0_f64; MARKERS_A_BLOCK * samples];
    let mut start = 0;
    while start < markers {
        let in_block = (markers - start).min(MARKERS_A_BLOCK);
        for (offset, row) in centred.chunks_mut(samples).take(in_block).enumerate() {
            centred_row(start + offset, row);
        }
        let centred = &centred[..in_block * samples];
        gram.par_chunks_mut(samples)
            .enumerate()
            .for_each(|(i, out)| {
                for marker in centred.chunks(samples) {
                    let here = marker[i];
                    for (slot, there) in out[i..].iter_mut().zip(&marker[i..]) {
                        *slot += here * there;
                    }
                }
            });
        start += in_block;
    }
    for i in 0..samples {
        for j in 0..i {
            gram[i * samples + j] = gram[j * samples + i];
        }
    }
    gram
}

/// A marker's expected copies of the allele, centred on twice its pooled frequency `pooled` and
/// divided by `√(p(1−p))`, written over `row`.
pub fn centre_and_scale(pooled: f64, dosages: &[f64], row: &mut [f64]) {
    let mean = 2.0 * pooled;
    let scale = (pooled * (1.0 - pooled)).sqrt().max(1e-6);
    for (slot, dosage) in row.iter_mut().zip(dosages) {
        *slot = (dosage - mean) / scale;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_matrix_is_the_sum_of_products_and_symmetric() {
        // Two markers, three samples; written straight from the definition.
        let rows = [[1.0, -1.0, 0.5], [0.0, 2.0, -1.0]];
        let gram = similarity_matrix(3, 2, |m, row| row.copy_from_slice(&rows[m]));
        for i in 0..3 {
            for j in 0..3 {
                let want: f64 = rows.iter().map(|r| r[i] * r[j]).sum();
                assert_eq!(gram[i * 3 + j], want, "entry {i},{j}");
            }
        }
    }

    #[test]
    fn more_markers_than_a_block_are_all_counted() {
        let markers = MARKERS_A_BLOCK * 2 + 3;
        let gram = similarity_matrix(2, markers, |_, row| row.copy_from_slice(&[1.0, 2.0]));
        assert_eq!(
            gram,
            vec![
                markers as f64,
                2.0 * markers as f64,
                2.0 * markers as f64,
                4.0 * markers as f64
            ]
        );
    }
}
