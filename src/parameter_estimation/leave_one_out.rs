//! **An allele's frequency in a cohort with one sample left out**: what the windowed inbreeding's
//! emissions read (`doc/devel/ng/spec/local_autozygosity.md` §3.2), what the misplacement fit's
//! settled sites read (`read_stray.md` §3.3), and what a deep sample's `E[1 − p]` is averaged from
//! (`read_stray.md` §5.2). Here rather than in `calling::local_inbreeding`, which re-exports it,
//! so that `estimate-parameters` can read it without the two modules importing each other.

/// **The alternative allele's frequency with one sample left out, held inside the open interval**
/// (`local_autozygosity.md` §3.2): `(2N·p − E) / (2N − 2)`, where `E` is the sample's expected count of the
/// alternative allele under `p` and random mating, clamped to `[1/(4N), 1 − 1/(4N)]`.
#[must_use]
pub fn frequency_without_sample(frequency: f64, samples_scored: f64, likelihoods: [f64; 3]) -> f64 {
    let floor = 1.0 / (4.0 * samples_scored.max(1.0));
    frequency_without_sample_unbounded(frequency, samples_scored, likelihoods)
        .clamp(floor, 1.0 - floor)
}

/// **[`frequency_without_sample`] without its `1/(4N)` margin**, only held in `[0, 1]`: what the
/// misplacement fit's settled sites read (`read_stray.md` §3.3). The margin keeps the windowed
/// inbreeding's emissions off 0 and 1; it also caps the frequency at `1 − 1/(4N)`, which below
/// 250 samples keeps every prior under the settled bar of 0.999, so the settled route found no
/// site in any smaller cohort (found 2026-12-16 on the structured simulation, 48 samples).
#[must_use]
pub fn frequency_without_sample_unbounded(
    frequency: f64,
    samples_scored: f64,
    likelihoods: [f64; 3],
) -> f64 {
    let n = samples_scored.max(1.0);
    let p = frequency.clamp(0.0, 1.0);
    let q = 1.0 - p;
    let weights = [
        likelihoods[0] * q * q,
        likelihoods[1] * 2.0 * p * q,
        likelihoods[2] * p * p,
    ];
    let total = weights[0] + weights[1] + weights[2];
    let expected_alternative = if total > 0.0 {
        (weights[1] + 2.0 * weights[2]) / total
    } else {
        2.0 * p
    };
    let without = if n > 1.0 {
        (2.0 * n * p - expected_alternative) / (2.0 * n - 2.0)
    } else {
        p
    };
    without.clamp(0.0, 1.0)
}
