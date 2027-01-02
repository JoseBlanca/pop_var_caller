//! **From a read group's tally to its recalibration table** (spec §3.3).
//!
//! The table gives, for every stated quality, the error the walk charges a base of that quality,
//! as a natural log. It comes from the rate at which the read group's own bases of each quality
//! were seen to disagree with the reference.
//!
//! For each read group:
//!
//! 1. A sample averaging fewer than [`MIN_MEAN_DEPTH`] reads a position keeps its stated
//!    qualities: the table is the identity.
//! 2. So does a read group with fewer than [`MIN_GROUP_MISMATCHES`] counted mismatches.
//! 3. Otherwise **each counted quality keeps its own measured rate, pulled toward a parabola by how
//!    few mismatches it has.** The work is in Phred units:
//!    - a counted quality's *measured quality* is the Phred value of its rate, and its *counting
//!      noise* the standard deviation the count alone gives that value ([`CountedQuality`]);
//!    - a curve is fitted to the *correction*, measured minus stated quality, against the stated
//!      quality, each point weighted by its counting noise and the scatter below: a parabola with 4
//!      or more counted qualities, and with fewer as many parameters as there are points, so the
//!      curve passes through each of them ([`CorrectionCurve`]);
//!    - the *scatter* is how far the true measured qualities lie from the parabola beyond counting
//!      noise, estimated from the same counts ([`scatter_variance`]);
//!    - each counted quality's recalibrated quality is its measured quality and the curve's value,
//!      weighted by scatter² against its counting noise²: thousands of mismatches keep nearly
//!      their own value, a handful take the curve's;
//!    - an uncounted quality between counted ones takes the curve's value; below the lowest or above
//!      the highest counted quality, it takes the nearest counted quality's correction, because a
//!      parabola extended past its points can turn sharply.
//!
//!    With tomato's five quality values each quality has thousands of mismatches and keeps nearly
//!    its own rate; with forty values the curve keeps a rare quality from being set by a few counts.
//! 4. The errors are made non-increasing in quality by weighted averaging: where a higher quality
//!    has a larger error than a lower one, both take their average recalibrated quality, each
//!    weighted by its mismatches + ½, until no such pair is left ([`pool_adjacent_violators`]). A
//!    quality seen on a handful of bases then gives way to its well-counted neighbours instead of
//!    raising them. Some places in the walk take the lowest quality over several bases and convert
//!    that one; the lowest quality must then give the largest error.
//! 5. Quality 0 keeps error 1. The walk sets a quality to 0 to charge a base nothing, and the table
//!    leaves that alone.
//! 6. No error is raised above [`MAX_RECALIBRATED_ERROR`] (¾); where the recalibration would, the
//!    error is ¾, or the stated error if that is higher. So an identity table leaves every quality
//!    exactly as stated.

use super::position::SampleTally;
use super::{MAX_RECALIBRATED_ERROR, MIN_GROUP_MISMATCHES, MIN_MEAN_DEPTH};
use crate::float;
use crate::read::prepared_read::phred_to_ln_perr;
use crate::read::quality_errors::{
    QUALITY_SLOTS, RUN_EXTENSION_CLASSES, RecalibrationTable, SampleQualityErrors,
};
use crate::types::ReadGroupId;

/// One read group's counts from the first pass: for each stated quality, the counted bases and how
/// many of them differ from the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QualityTally {
    /// Counted bases at each stated quality.
    pub counted_bases: [u64; QUALITY_SLOTS],
    /// Of those, the bases that differ from the reference.
    pub mismatches: [u64; QUALITY_SLOTS],
}

impl Default for QualityTally {
    fn default() -> Self {
        Self {
            counted_bases: [0; QUALITY_SLOTS],
            mismatches: [0; QUALITY_SLOTS],
        }
    }
}

impl QualityTally {
    /// Count one base of stated quality `quality`, a mismatch or not.
    pub fn add(&mut self, quality: u8, is_mismatch: bool) {
        self.counted_bases[usize::from(quality)] += 1;
        if is_mismatch {
            self.mismatches[usize::from(quality)] += 1;
        }
    }

    /// Add `other`'s counts to these, quality by quality.
    pub fn add_counts(&mut self, other: &QualityTally) {
        for quality in 0..QUALITY_SLOTS {
            self.counted_bases[quality] += other.counted_bases[quality];
            self.mismatches[quality] += other.mismatches[quality];
        }
    }

    /// Counted bases over every quality above 0. Quality 0 is the walk's mark for a base it
    /// charges nothing; its error is never recalibrated, so its bases do not enter the table.
    #[must_use]
    pub fn total_counted_bases(&self) -> u64 {
        self.counted_bases[1..].iter().sum()
    }

    /// Mismatches over every quality above 0 (see [`total_counted_bases`](Self::total_counted_bases)).
    #[must_use]
    pub fn total_mismatches(&self) -> u64 {
        self.mismatches[1..].iter().sum()
    }
}

/// The tables of `outcomes`, each under its read group, as the walk applies them.
#[must_use]
pub fn quality_errors_of(outcomes: &[ReadGroupRecalibration]) -> SampleQualityErrors {
    SampleQualityErrors::from_tables(
        outcomes
            .iter()
            .map(|outcome| (outcome.read_group, outcome.table.clone())),
    )
}

/// Why a read group keeps its stated qualities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StatedQualitiesKept {
    /// The sample averaged fewer than 15 reads a position over the first pass (its mean depth).
    ShallowSample { mean_depth: f64 },
    /// The read group had fewer than 100 counted mismatches (its count).
    TooFewMismatches { mismatches: u64 },
}

/// One read group's outcome: its table, the counts it came from, and, for an identity table, why.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadGroupRecalibration {
    pub read_group: ReadGroupId,
    pub counted_bases: u64,
    pub mismatches: u64,
    /// `None` when the table was measured; the reason when the stated qualities were kept.
    pub stated_qualities_kept: Option<StatedQualitiesKept>,
    /// The counted mismatches among the read group's bases of each
    /// [run class](crate::read::quality_errors::run_extension_class).
    pub run_extension_mismatches: [u64; RUN_EXTENSION_CLASSES],
    /// Where each run class's error came from (see [`recalibrate`]).
    pub run_extension_measured_from: [RunClassMeasuredFrom; RUN_EXTENSION_CLASSES],
    pub table: RecalibrationTable,
}

/// **Whose counts a run class's correction was measured on**, for one read group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunClassMeasuredFrom {
    /// The read group's own: the class has [`MIN_GROUP_MISMATCHES`] or more counted mismatches in
    /// it.
    ReadGroup,
    /// The sample's read groups pooled: the read group's own class is short of
    /// [`MIN_GROUP_MISMATCHES`] mismatches, the pooled class is not.
    SampleReadGroupsPooled,
    /// Neither has enough mismatches; the class's bases are charged the read group's table.
    NotMeasured,
}

/// Every read group's outcome from one sample's tally (see the module documentation), in the order
/// of `tally.read_groups`.
///
/// **Bases that extend a run** (spec §3.5). Each run class's error is the read group's table times
/// the class's *correction*: at each stated quality, the class's measured error divided by the
/// error measured on all the bases of the same counts, each made by steps 3 to 6. The counts are
/// the read group's own when its class has [`MIN_GROUP_MISMATCHES`] or more mismatches, otherwise
/// those of all the sample's read groups pooled, otherwise there is no correction. This holds at any
/// depth and for an identity table too: the correction is a ratio between two rates of the same
/// reads, which a shallow sample's own heterozygous sites move little (HG002 at 3 reads a position
/// measured within 10% of 30, `doc/devel/reports/implementations/runclass_shallow_2026-12-11.md`).
/// Where the read group's table is measured from the same counts, the class's error is its own
/// measured table, as before.
#[must_use]
pub fn recalibrate(tally: &SampleTally) -> Vec<ReadGroupRecalibration> {
    let mean_depth = tally.mean_depth();
    let pooled = PooledCounts::of(tally);
    tally
        .read_groups
        .iter()
        .enumerate()
        .map(|(index, (read_group, counts))| {
            let mismatches = counts.total_mismatches();
            let stated_qualities_kept = if mean_depth < MIN_MEAN_DEPTH {
                Some(StatedQualitiesKept::ShallowSample { mean_depth })
            } else if mismatches < MIN_GROUP_MISMATCHES {
                Some(StatedQualitiesKept::TooFewMismatches { mismatches })
            } else {
                None
            };
            let no_classes: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
            let classes = tally.run_extension.get(index).unwrap_or(&no_classes);
            let run_extension_mismatches: [u64; RUN_EXTENSION_CLASSES] =
                std::array::from_fn(|c| classes[c].total_mismatches());
            let group_table = match stated_qualities_kept {
                Some(_) => RecalibrationTable::identity(),
                None => table_from_tally(counts),
            };
            let mut own_all = None;
            let run_extension_measured_from: [RunClassMeasuredFrom; RUN_EXTENSION_CLASSES] =
                std::array::from_fn(|c| {
                    if run_extension_mismatches[c] >= MIN_GROUP_MISMATCHES {
                        RunClassMeasuredFrom::ReadGroup
                    } else if pooled.classes[c].total_mismatches() >= MIN_GROUP_MISMATCHES {
                        RunClassMeasuredFrom::SampleReadGroupsPooled
                    } else {
                        RunClassMeasuredFrom::NotMeasured
                    }
                });
            let class_tables: [Option<RecalibrationTable>; RUN_EXTENSION_CLASSES] =
                std::array::from_fn(|c| match run_extension_measured_from[c] {
                    // The read group's table is measured from these same counts: the class's
                    // error is its own measured table.
                    RunClassMeasuredFrom::ReadGroup if stated_qualities_kept.is_none() => {
                        Some(table_from_tally(&classes[c]))
                    }
                    RunClassMeasuredFrom::ReadGroup => {
                        let all = own_all.get_or_insert_with(|| table_from_tally(counts));
                        Some(corrected_table(
                            &group_table,
                            &table_from_tally(&classes[c]),
                            all,
                        ))
                    }
                    RunClassMeasuredFrom::SampleReadGroupsPooled => Some(corrected_table(
                        &group_table,
                        &pooled.class_tables[c],
                        &pooled.all_table,
                    )),
                    RunClassMeasuredFrom::NotMeasured => None,
                });
            ReadGroupRecalibration {
                read_group: *read_group,
                counted_bases: counts.total_counted_bases(),
                mismatches,
                stated_qualities_kept,
                run_extension_mismatches,
                run_extension_measured_from,
                table: group_table.with_run_extension(&class_tables),
            }
        })
        .collect()
}

/// The counts of all a sample's read groups added together, and the tables measured from them, for
/// a read group whose own run class is too sparsely counted.
struct PooledCounts {
    classes: [QualityTally; RUN_EXTENSION_CLASSES],
    /// Measured from the pooled counts of every base; the identity when no class is measured.
    all_table: RecalibrationTable,
    /// Measured from each pooled class; the identity for a class with too few mismatches.
    class_tables: [RecalibrationTable; RUN_EXTENSION_CLASSES],
}

impl PooledCounts {
    fn of(tally: &SampleTally) -> Self {
        let mut all = QualityTally::default();
        let mut classes: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
        for (_, counts) in &tally.read_groups {
            all.add_counts(counts);
        }
        for group_classes in &tally.run_extension {
            for (pooled, class) in classes.iter_mut().zip(group_classes) {
                pooled.add_counts(class);
            }
        }
        let measured = |class: &QualityTally| class.total_mismatches() >= MIN_GROUP_MISMATCHES;
        let any_measured = classes.iter().any(measured);
        Self {
            all_table: if any_measured {
                table_from_tally(&all)
            } else {
                RecalibrationTable::identity()
            },
            class_tables: std::array::from_fn(|c| {
                if measured(&classes[c]) {
                    table_from_tally(&classes[c])
                } else {
                    RecalibrationTable::identity()
                }
            }),
            classes,
        }
    }
}

/// **A run class's table**: at each stated quality, `group`'s error times the class's correction,
/// `class`'s error over `all`'s, where `class` and `all` were measured on the same counts. Capped
/// as step 6 caps (¾, or the stated error if that is higher); quality 0 keeps error 1.
fn corrected_table(
    group: &RecalibrationTable,
    class: &RecalibrationTable,
    all: &RecalibrationTable,
) -> RecalibrationTable {
    let mut ln_errors = [0.0_f64; QUALITY_SLOTS];
    for (quality, ln_error) in ln_errors.iter_mut().enumerate().skip(1) {
        let stated = quality as u8;
        let corrected = group.ln_error(stated) + class.ln_error(stated) - all.ln_error(stated);
        let cap = float::ln(MAX_RECALIBRATED_ERROR.max(stated_error(quality)));
        *ln_error = corrected.min(cap);
    }
    RecalibrationTable::from_ln_errors(ln_errors)
}

/// Phred units per unit of natural log: an error `e` is `-PHRED_PER_LN · ln e` in Phred.
const PHRED_PER_LN: f64 = 10.0 / std::f64::consts::LN_10;

/// The Phred value of an error probability.
fn phred_of(error: f64) -> f64 {
    -PHRED_PER_LN * float::ln(error)
}

/// The error probability of a Phred value.
fn error_of(phred: f64) -> f64 {
    float::exp(-phred / PHRED_PER_LN)
}

/// The stated error of quality `quality`, as a probability.
fn stated_error(quality: usize) -> f64 {
    float::exp(phred_to_ln_perr(quality as u8))
}

/// One stated quality with counted bases, as the curve and the pull see it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct CountedQuality {
    stated: f64,
    /// The Phred value of the measured rate, −10·log₁₀((mismatches + ½) / (bases + 1)). The halves
    /// keep a quality with no mismatch finite.
    measured: f64,
    /// The variance, in Phred units squared, that counting alone gives `measured`:
    /// (10 / ln 10)² / (mismatches + ½).
    noise_variance: f64,
}

impl CountedQuality {
    fn from_counts(quality: usize, bases: u64, mismatches: u64) -> Self {
        let mismatches = mismatches as f64 + 0.5;
        Self {
            stated: quality as f64,
            measured: phred_of(mismatches / (bases as f64 + 1.0)),
            noise_variance: PHRED_PER_LN * PHRED_PER_LN / mismatches,
        }
    }

    /// How far the measured quality lies from the stated one, in Phred units.
    fn correction(&self) -> f64 {
        self.measured - self.stated
    }
}

/// The correction, measured minus stated quality, as a polynomial in the stated quality: a parabola
/// through 4 or more counted qualities, fitted by weighted least squares, and with fewer, the
/// polynomial with as many parameters as points, which passes through each of them.
///
/// Fitting the correction rather than the measured quality makes the one-point case a constant
/// correction, the same Phred shift for every quality, which is the stated rates times one ratio.
/// For 2 or more points the two fits are the same curve.
#[derive(Debug, Clone, Copy, PartialEq)]
struct CorrectionCurve {
    /// The stated quality the polynomial is centred on, and the scale of its argument, so the
    /// normal equations stay well conditioned: the argument is (stated − centre) / 10.
    centre: f64,
    /// Constant, linear and square terms; the unused ones are 0.
    coefficients: [f64; 3],
}

impl CorrectionCurve {
    /// Fit to `points`, each weighted by 1 / (its counting noise variance + `scatter_variance`).
    /// `points` holds at least one quality, each stated quality once.
    fn fit(points: &[CountedQuality], scatter_variance: f64) -> Self {
        let parameters = points.len().min(3);
        let centre = points.iter().map(|point| point.stated).sum::<f64>() / points.len() as f64;
        let mut normal = [[0.0_f64; 3]; 3];
        let mut target = [0.0_f64; 3];
        for point in points {
            let weight = 1.0 / (point.noise_variance + scatter_variance);
            let basis = Self::basis(centre, point.stated);
            for row in 0..parameters {
                target[row] += weight * basis[row] * point.correction();
                for column in 0..parameters {
                    normal[row][column] += weight * basis[row] * basis[column];
                }
            }
        }
        Self {
            centre,
            coefficients: solve(normal, target, parameters),
        }
    }

    fn basis(centre: f64, stated: f64) -> [f64; 3] {
        let argument = (stated - centre) / 10.0;
        [1.0, argument, argument * argument]
    }

    /// The curve's correction at stated quality `stated`.
    fn at(&self, stated: f64) -> f64 {
        let basis = Self::basis(self.centre, stated);
        (0..3)
            .map(|term| self.coefficients[term] * basis[term])
            .sum()
    }
}

/// Solve the first `size` rows and columns of `matrix · x = target` by Gaussian elimination with
/// partial pivoting; the other entries of the result are 0. The matrix is a weighted least-squares
/// normal matrix over distinct stated qualities, so it is not singular.
fn solve(mut matrix: [[f64; 3]; 3], mut target: [f64; 3], size: usize) -> [f64; 3] {
    for column in 0..size {
        let pivot = (column..size)
            .max_by(|&a, &b| matrix[a][column].abs().total_cmp(&matrix[b][column].abs()))
            .expect("at least one row");
        matrix.swap(column, pivot);
        target.swap(column, pivot);
        let pivot_row = matrix[column];
        for row in column + 1..size {
            let factor = matrix[row][column] / pivot_row[column];
            for (entry, pivot_entry) in matrix[row][column..size]
                .iter_mut()
                .zip(&pivot_row[column..size])
            {
                *entry -= factor * pivot_entry;
            }
            target[row] -= factor * target[column];
        }
    }
    let mut solution = [0.0_f64; 3];
    for row in (0..size).rev() {
        let known: f64 = (row + 1..size)
            .map(|entry| matrix[row][entry] * solution[entry])
            .sum();
        solution[row] = (target[row] - known) / matrix[row][row];
    }
    solution
}

/// The scatter variance, in Phred units squared: how far the read group's true measured qualities
/// lie from the parabola beyond counting noise, by the Paule–Mandel estimator.
///
/// It is the smallest value for which the misfit — the sum, over counted qualities, of each one's
/// squared miss from the parabola divided by its variance (counting noise + scatter) — is no more
/// than its degrees of freedom, the counted qualities minus the parabola's 3 parameters. With 3 or
/// fewer counted qualities the curve passes through every point, there is nothing to estimate, and
/// it is 0.
///
/// The misfit falls as the scatter grows, so the value is found by doubling an upper bound until
/// the misfit is low enough, then halving the interval 100 times.
fn scatter_variance(points: &[CountedQuality]) -> f64 {
    let degrees_of_freedom = points.len() as f64 - 3.0;
    if degrees_of_freedom <= 0.0 {
        return 0.0;
    }
    let misfit = |scatter: f64| {
        let curve = CorrectionCurve::fit(points, scatter);
        points
            .iter()
            .map(|point| {
                let miss = point.correction() - curve.at(point.stated);
                miss * miss / (point.noise_variance + scatter)
            })
            .sum::<f64>()
    };
    if misfit(0.0) <= degrees_of_freedom {
        return 0.0;
    }
    // A scatter of 10⁶ Phred units squared is far beyond any real data; stop there.
    let mut upper = 1.0;
    while misfit(upper) > degrees_of_freedom && upper < 1e6 {
        upper *= 2.0;
    }
    let mut lower = 0.0;
    for _ in 0..100 {
        let middle = 0.5 * (lower + upper);
        if misfit(middle) > degrees_of_freedom {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    upper
}

/// Each stated quality's recalibrated quality, in Phred units: step 3 of the module documentation.
/// Entry 0 is unused. `counts` has at least one counted base at a quality above 0.
fn recalibrated_qualities(counts: &QualityTally) -> [f64; QUALITY_SLOTS] {
    let points: Vec<CountedQuality> = (1..QUALITY_SLOTS)
        .filter(|&quality| counts.counted_bases[quality] > 0)
        .map(|quality| {
            CountedQuality::from_counts(
                quality,
                counts.counted_bases[quality],
                counts.mismatches[quality],
            )
        })
        .collect();
    let scatter = scatter_variance(&points);
    let curve = CorrectionCurve::fit(&points, scatter);

    // Each counted quality's correction: its own with 3 or fewer points, which the curve passes
    // through; otherwise its own and the curve's, weighted by scatter against counting noise.
    let mut counted_correction = [None::<f64>; QUALITY_SLOTS];
    for point in &points {
        let correction = if points.len() <= 3 {
            point.correction()
        } else {
            let own_weight = scatter / (scatter + point.noise_variance);
            own_weight * point.correction() + (1.0 - own_weight) * curve.at(point.stated)
        };
        counted_correction[point.stated as usize] = Some(correction);
    }

    let lowest = points.first().expect("a counted quality").stated as usize;
    let highest = points.last().expect("a counted quality").stated as usize;
    let mut recalibrated = [0.0_f64; QUALITY_SLOTS];
    for (quality, value) in recalibrated.iter_mut().enumerate().skip(1) {
        let correction = match counted_correction[quality] {
            Some(correction) => correction,
            // Not extended past the counted qualities: a parabola can turn sharply there.
            None if quality < lowest => counted_correction[lowest].expect("counted"),
            None if quality > highest => counted_correction[highest].expect("counted"),
            None => curve.at(quality as f64),
        };
        *value = quality as f64 + correction;
    }
    recalibrated
}

/// The table measured from one read group's counts: steps 3 to 6 of the module documentation.
/// The 15-read and 100-mismatch rules are [`recalibrate`]'s, which alone calls this; with no
/// mismatches the table is the identity, so a read group is never charged a rate measured from
/// nothing.
fn table_from_tally(counts: &QualityTally) -> RecalibrationTable {
    if counts.total_mismatches() == 0 {
        return RecalibrationTable::identity();
    }
    let mut recalibrated = recalibrated_qualities(counts);
    // Step 4: non-increasing errors, that is non-decreasing recalibrated qualities, by weighted
    // pooling. Each quality weighs its mismatches + ½, as in its counting noise.
    let mut weights = [0.0_f64; QUALITY_SLOTS];
    for (quality, weight) in weights.iter_mut().enumerate() {
        *weight = counts.mismatches[quality] as f64 + 0.5;
    }
    pool_adjacent_violators(&mut recalibrated[1..], &weights[1..]);
    let mut ln_errors = [0.0_f64; QUALITY_SLOTS];
    for quality in 1..QUALITY_SLOTS {
        let error = error_of(recalibrated[quality]);
        // Step 6: no error raised above ¾ (or above the stated error, where that is higher). A
        // minimum, so an error the recalibration lowered is never raised back.
        let error = error.min(MAX_RECALIBRATED_ERROR.max(stated_error(quality)));
        ln_errors[quality] = float::ln(error);
    }
    // Step 5: quality 0 keeps error 1, whose log is 0.
    ln_errors[0] = 0.0;
    RecalibrationTable::from_ln_errors(ln_errors)
}

/// Make `values` non-decreasing by weighted pooling (the pool-adjacent-violators algorithm): where a
/// value is above the one after it, the two are replaced by their weighted average, and this repeats
/// until no such pair is left. The result is the non-decreasing sequence closest to `values` in
/// weighted squares, so a value with little weight gives way to its well-weighted neighbours instead
/// of moving them. `weights` are positive and as many as `values`.
fn pool_adjacent_violators(values: &mut [f64], weights: &[f64]) {
    // Each block: its weighted mean, total weight, and how many values it holds.
    let mut blocks: Vec<(f64, f64, usize)> = Vec::with_capacity(values.len());
    for (&value, &weight) in values.iter().zip(weights) {
        blocks.push((value, weight, 1));
        while blocks.len() >= 2 && blocks[blocks.len() - 2].0 > blocks[blocks.len() - 1].0 {
            let (mean_after, weight_after, count_after) = blocks.pop().expect("two blocks");
            let (mean_before, weight_before, count_before) = blocks.pop().expect("two blocks");
            let weight = weight_before + weight_after;
            let mean = (mean_before * weight_before + mean_after * weight_after) / weight;
            blocks.push((mean, weight, count_before + count_after));
        }
    }
    let mut at = 0;
    for (mean, _, count) in blocks {
        values[at..at + count].fill(mean);
        at += count;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tally with, at each `(quality, bases, mismatches)`, those counts.
    fn tally(entries: &[(u8, u64, u64)]) -> QualityTally {
        let mut counts = QualityTally::default();
        for &(quality, bases, mismatches) in entries {
            counts.counted_bases[usize::from(quality)] = bases;
            counts.mismatches[usize::from(quality)] = mismatches;
        }
        counts
    }

    fn error(table: &RecalibrationTable, quality: u8) -> f64 {
        float::exp(table.ln_error(quality))
    }

    /// The table's error at `quality` as a Phred value.
    fn phred(table: &RecalibrationTable, quality: u8) -> f64 {
        phred_of(error(table, quality))
    }

    /// The measured rate of `mismatches` among `bases`, as the table computes it.
    fn rate(bases: u64, mismatches: u64) -> f64 {
        (mismatches as f64 + 0.5) / (bases as f64 + 1.0)
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
    }

    /// Counts of 10¹² bases at `quality` whose measured quality is `quality + correction`, so
    /// precise that counting noise is negligible (about ±0.0005 Phred units).
    fn exact(quality: u8, correction: f64) -> (u8, u64, u64) {
        let bases = 1_000_000_000_000_u64;
        let mismatches = (bases as f64 * error_of(f64::from(quality) + correction)).round() as u64;
        (quality, bases, mismatches)
    }

    #[test]
    fn the_identity_table_is_the_stated_conversion_bit_for_bit() {
        let identity = RecalibrationTable::identity();
        for quality in 0..=255u8 {
            assert_eq!(
                identity.ln_error(quality).to_bits(),
                phred_to_ln_perr(quality).to_bits()
            );
        }
    }

    #[test]
    fn one_counted_quality_shifts_every_quality_by_its_correction() {
        let counts = tally(&[(30, 100_000, 500)]);
        let table = table_from_tally(&counts);
        let correction = phred_of(rate(100_000, 500)) - 30.0;
        assert!(close(error(&table, 30), rate(100_000, 500)));
        for quality in [10u8, 25, 40, 60] {
            assert!(close(
                error(&table, quality),
                error_of(f64::from(quality) + correction)
            ));
        }
    }

    #[test]
    fn two_counted_qualities_keep_their_own_rates_and_a_line_joins_them() {
        let counts = tally(&[(30, 200_000, 400), (20, 20_000, 300)]);
        let table = table_from_tally(&counts);
        let (at_30, at_20) = (phred_of(rate(200_000, 400)), phred_of(rate(20_000, 300)));
        assert!(close(phred(&table, 30), at_30));
        assert!(close(phred(&table, 20), at_20));
        assert!(close(phred(&table, 25), 0.5 * (at_20 + at_30)));
    }

    #[test]
    fn three_counted_qualities_keep_their_own_rates_and_a_parabola_joins_them() {
        let entries = [
            (36, 1_000_000, 600),
            (27, 1_000_000, 4_000),
            (14, 100_000, 8_000),
        ];
        let table = table_from_tally(&tally(&entries));
        let corrections: Vec<(f64, f64)> = entries
            .iter()
            .map(|&(q, bases, mismatches)| {
                (
                    f64::from(q),
                    phred_of(rate(bases, mismatches)) - f64::from(q),
                )
            })
            .collect();
        for &(q, correction) in &corrections {
            assert!(close(phred(&table, q as u8), q + correction));
        }
        // The parabola through the three corrections, by Lagrange's formula, at quality 20.
        let at = 20.0;
        let lagrange: f64 = (0..3)
            .map(|i| {
                let (xi, yi) = corrections[i];
                (0..3)
                    .filter(|&j| j != i)
                    .map(|j| (at - corrections[j].0) / (xi - corrections[j].0))
                    .product::<f64>()
                    * yi
            })
            .sum();
        assert!((phred(&table, 20) - (at + lagrange)).abs() < 1e-9);
    }

    /// Corrections on a parabola with its lowest point at quality 25.
    fn parabola(quality: f64) -> f64 {
        -3.0 + 0.01 * (quality - 25.0) * (quality - 25.0)
    }

    #[test]
    fn counts_on_a_parabola_give_its_values_between_them_and_the_end_corrections_beyond() {
        let entries: Vec<_> = [14u8, 21, 27, 32, 36]
            .iter()
            .map(|&q| exact(q, parabola(f64::from(q))))
            .collect();
        let counts = tally(&entries);
        let points: Vec<CountedQuality> = entries
            .iter()
            .map(|&(q, b, m)| CountedQuality::from_counts(usize::from(q), b, m))
            .collect();
        assert_eq!(scatter_variance(&points), 0.0);
        let table = table_from_tally(&counts);
        for quality in [21u8, 25, 30] {
            assert!(
                (phred(&table, quality) - (f64::from(quality) + parabola(f64::from(quality))))
                    .abs()
                    < 1e-3
            );
        }
        // Past the counted qualities the parabola is not extended: quality 40 takes quality 36's
        // correction (−1.79), not the parabola's (−0.75).
        assert!((phred(&table, 40) - (40.0 + parabola(36.0))).abs() < 1e-3);
        assert!((phred(&table, 10) - (10.0 + parabola(14.0))).abs() < 1e-3);
    }

    #[test]
    fn a_well_counted_quality_keeps_its_own_rate_and_a_sparse_one_takes_the_curve() {
        // Five qualities counted so precisely that their zigzag about the parabola (up to half a
        // Phred unit) is real scatter, not noise; and quality 30 with 5 mismatches (counting noise
        // ±1.9 units), measured 2 units above the parabola.
        let zigzag = [(14u8, 0.0), (21, -0.5), (27, 0.5), (32, -0.3), (36, 0.0)];
        let mut entries: Vec<_> = zigzag
            .iter()
            .map(|&(q, off)| exact(q, parabola(f64::from(q)) + off))
            .collect();
        let sparse_bases = (5.5 / error_of(30.0 + parabola(30.0) + 2.0) - 1.0).round() as u64;
        entries.push((30, sparse_bases, 5));
        let counts = tally(&entries);
        let points: Vec<CountedQuality> = (1..QUALITY_SLOTS)
            .filter(|&q| counts.counted_bases[q] > 0)
            .map(|q| CountedQuality::from_counts(q, counts.counted_bases[q], counts.mismatches[q]))
            .collect();
        let scatter = scatter_variance(&points);
        assert!(scatter > 0.01, "scatter variance {scatter}");
        let curve = CorrectionCurve::fit(&points, scatter);
        let table = table_from_tally(&counts);
        for &(q, off) in &zigzag {
            let measured = f64::from(q) + parabola(f64::from(q)) + off;
            assert!((phred(&table, q) - measured).abs() < 0.01, "quality {q}");
        }
        let sparse = points.iter().find(|p| p.stated == 30.0).expect("counted");
        let own_miss = sparse.correction() - curve.at(30.0);
        let table_miss = phred(&table, 30) - 30.0 - curve.at(30.0);
        assert!(own_miss > 1.5);
        assert!(
            table_miss.abs() < 0.2 * own_miss,
            "{table_miss} against {own_miss}"
        );
    }

    #[test]
    fn a_counted_quality_without_mismatches_gets_a_finite_error() {
        let counts = tally(&[(30, 1_000_000, 0), (20, 100_000, 1_000)]);
        let table = table_from_tally(&counts);
        assert!(error(&table, 30) > 0.0 && error(&table, 30) < error(&table, 20));
        assert!(close(error(&table, 30), rate(1_000_000, 0)));
    }

    #[test]
    fn a_lower_quality_is_never_charged_less_than_a_higher_one() {
        // Quality 20 measured at half its stated rate would fall below quality 25 measured at four
        // times its own.
        let counts = tally(&[(25, 100_000, 1_265), (20, 100_000, 500)]);
        let table = table_from_tally(&counts);
        assert!(error(&table, 20) >= error(&table, 25));
        for quality in 1..255u8 {
            assert!(table.ln_error(quality) >= table.ln_error(quality + 1));
        }
    }

    #[test]
    fn quality_0_keeps_error_1() {
        let counts = tally(&[(0, 1_000, 900), (30, 100_000, 500)]);
        let table = table_from_tally(&counts);
        assert_eq!(table.ln_error(0), 0.0);
        // Quality 0's counts do not enter quality 30's rate.
        assert!(close(error(&table, 30), rate(100_000, 500)));
    }

    #[test]
    fn no_error_is_raised_above_three_quarters() {
        // Quality 3 (stated 0.5) measured at 0.99; quality 2 (stated 0.63) shifted as much.
        let counts = tally(&[(3, 1_000, 990)]);
        let table = table_from_tally(&counts);
        assert!(close(error(&table, 3), 0.75));
        assert!(close(error(&table, 2), 0.75));
        // Quality 1 states 0.79, above ¾ already, and keeps it.
        assert!(close(error(&table, 1), stated_error(1)));
    }

    #[test]
    fn a_tally_without_mismatches_gives_the_identity_table() {
        let counts = tally(&[(30, 100_000, 0)]);
        assert_eq!(table_from_tally(&counts), RecalibrationTable::identity());
    }

    #[test]
    fn with_three_or_fewer_counted_qualities_there_is_no_scatter_to_estimate() {
        let points = [
            CountedQuality::from_counts(30, 1_000, 900),
            CountedQuality::from_counts(20, 1_000, 1),
            CountedQuality::from_counts(10, 1_000, 500),
        ];
        assert_eq!(scatter_variance(&points), 0.0);
    }

    #[test]
    fn pooling_averages_each_out_of_order_run_by_weight() {
        let mut values = [1.0, 3.0, 2.0, 4.0];
        pool_adjacent_violators(&mut values, &[1.0, 1.0, 1.0, 1.0]);
        assert_eq!(values, [1.0, 2.5, 2.5, 4.0]);
        // 3 weighs 1 and 2 weighs 3: (3 + 6) / 4.
        let mut weighted = [1.0, 3.0, 2.0];
        pool_adjacent_violators(&mut weighted, &[1.0, 1.0, 3.0]);
        assert_eq!(weighted, [1.0, 2.25, 2.25]);
        // A violation found late reaches back through earlier blocks.
        let mut chain = [2.0, 3.0, 4.0, 0.0];
        pool_adjacent_violators(&mut chain, &[1.0, 1.0, 1.0, 3.0]);
        assert_eq!(chain, [1.5, 1.5, 1.5, 1.5]);
    }

    #[test]
    fn a_quality_seen_on_two_bases_does_not_raise_the_error_of_the_qualities_below_it() {
        // Quality 30 on 100,000 bases with 500 mismatches (1 in 200); quality 40 on 2 bases with
        // none, a measured rate of ½ / 3, 1 in 6.
        let counts = tally(&[(30, 100_000, 500), (40, 2, 0)]);
        let table = table_from_tally(&counts);
        let own = phred_of(rate(100_000, 500));
        // Quality 30 weighs 500.5; qualities 31 to 40 weigh ½ each, 5 in all.
        assert!(
            (phred(&table, 30) - own).abs() < 0.3,
            "{}",
            phred(&table, 30)
        );
        // Quality 20, below the counted range, takes quality 30's correction, as without quality 40.
        let without = table_from_tally(&tally(&[(30, 100_000, 500)]));
        assert!((phred(&table, 20) - phred(&without, 20)).abs() < 0.3);
    }

    /// A sample tally of one read group with these counts and this mean depth.
    fn sample(counts: QualityTally, mean_depth: u64) -> SampleTally {
        let mut tally = SampleTally::default();
        tally.read_groups = vec![(ReadGroupId(7), counts)];
        tally.positions = 1_000;
        tally.depth_sum = 1_000 * mean_depth;
        tally
    }

    /// A run class with enough mismatches gets its own errors: its bases at quality 30 err ten times
    /// as often as the read group's, so they are given quality 20. A class below 100 mismatches
    /// keeps the read group's, and a shallow sample gives no class its own.
    #[test]
    fn a_well_counted_run_class_gets_its_own_errors() {
        let mut deep = sample(tally(&[(30, 1_000_000, 1_000)]), 20);
        let mut classes: [QualityTally; RUN_EXTENSION_CLASSES] =
            std::array::from_fn(|_| QualityTally::default());
        classes[2] = tally(&[(30, 20_000, 199)]);
        classes[3] = tally(&[(30, 1_000, 99)]);
        deep.run_extension = vec![classes.clone()];
        let outcome = recalibrate(&deep);
        assert_eq!(outcome[0].run_extension_mismatches, [0, 0, 199, 99, 0]);
        assert!(outcome[0].table.has_run_extension());
        assert_eq!(outcome[0].table.run_extended_quality(2, 30), 20);
        assert_eq!(outcome[0].table.run_extended_quality(3, 30), 30);
        assert_eq!(outcome[0].table.run_extended_quality(0, 30), 30);
        assert_eq!(
            outcome[0].run_extension_measured_from,
            [
                RunClassMeasuredFrom::NotMeasured,
                RunClassMeasuredFrom::NotMeasured,
                RunClassMeasuredFrom::ReadGroup,
                RunClassMeasuredFrom::NotMeasured,
                RunClassMeasuredFrom::NotMeasured,
            ]
        );
    }

    /// In a shallow sample the read group keeps its stated qualities, and a well-counted class is
    /// charged the stated error times its *correction*, its error over the read group's: here 20
    /// times (1 in 100 against 1 in 2,000), so quality 30 (1 in 1,000) becomes 1 in 50, quality 17.
    /// Charging the class's own measured error instead would give quality 20.
    #[test]
    fn a_shallow_sample_charges_a_run_class_its_correction_on_the_stated_qualities() {
        let mut shallow = sample(tally(&[(30, 1_000_000, 500)]), 3);
        let mut classes: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
        classes[2] = tally(&[(30, 20_000, 199)]);
        classes[3] = tally(&[(30, 1_000, 99)]);
        shallow.run_extension = vec![classes];
        let outcome = recalibrate(&shallow);
        assert!(matches!(
            outcome[0].stated_qualities_kept,
            Some(StatedQualitiesKept::ShallowSample { .. })
        ));
        assert_eq!(
            outcome[0].table.ln_error(30),
            RecalibrationTable::identity().ln_error(30)
        );
        assert_eq!(outcome[0].table.run_extended_quality(2, 30), 17);
        assert_eq!(outcome[0].table.run_extended_quality(3, 30), 30);
        assert_eq!(outcome[0].table.run_extended_quality(2, 0), 0);
    }

    /// A read group whose own class is short of 100 mismatches takes the correction measured on all
    /// the sample's read groups pooled; with too few pooled, none.
    #[test]
    fn a_sparse_read_group_takes_the_correction_of_the_sample_s_read_groups_pooled() {
        let mut tally_of_two = SampleTally::default();
        tally_of_two.read_groups = vec![
            (ReadGroupId(1), tally(&[(30, 1_000_000, 1_000)])),
            (ReadGroupId(2), tally(&[(30, 100_000, 100)])),
        ];
        tally_of_two.positions = 1_000;
        tally_of_two.depth_sum = 20_000;
        let mut first: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
        first[2] = tally(&[(30, 20_000, 199)]);
        first[4] = tally(&[(30, 2_000, 40)]);
        let mut second: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
        second[2] = tally(&[(30, 2_000, 20)]);
        second[4] = tally(&[(30, 200, 4)]);
        tally_of_two.run_extension = vec![first, second];
        let outcome = recalibrate(&tally_of_two);
        assert_eq!(
            outcome[1].run_extension_measured_from[2],
            RunClassMeasuredFrom::SampleReadGroupsPooled
        );
        assert_eq!(
            outcome[1].run_extension_measured_from[4],
            RunClassMeasuredFrom::NotMeasured
        );
        // Pooled, the class errs about ten times as often as all the bases: quality 30 → 20.
        assert_eq!(outcome[1].table.run_extended_quality(2, 30), 20);
        assert_eq!(outcome[1].table.run_extended_quality(4, 30), 30);
    }

    /// Several hundred read groups, each too sparsely counted for a table or a class of its own,
    /// all take the sample's pooled correction on their stated qualities.
    #[test]
    fn many_sparse_read_groups_share_the_pooled_correction() {
        let groups = 960u32;
        let mut many = SampleTally::default();
        many.read_groups = (0..groups)
            .map(|id| (ReadGroupId(id), tally(&[(30, 10_000, 10)])))
            .collect();
        many.run_extension = (0..groups)
            .map(|_| {
                let mut classes: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
                classes[3] = tally(&[(30, 240, 2)]);
                classes
            })
            .collect();
        many.positions = 1_000;
        many.depth_sum = 30_000;
        for outcome in recalibrate(&many) {
            assert!(matches!(
                outcome.stated_qualities_kept,
                Some(StatedQualitiesKept::TooFewMismatches { mismatches: 10 })
            ));
            assert_eq!(
                outcome.run_extension_measured_from[3],
                RunClassMeasuredFrom::SampleReadGroupsPooled
            );
            // Pooled, 1 in 120 against 1 in 1,000: 8.3 times, quality 30 → 20.
            assert_eq!(outcome.table.run_extended_quality(3, 30), 20);
        }
    }

    #[test]
    fn a_sample_below_15_reads_a_position_keeps_its_stated_qualities() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 500)]), 14));
        assert_eq!(
            outcome[0].stated_qualities_kept,
            Some(StatedQualitiesKept::ShallowSample { mean_depth: 14.0 })
        );
        assert_eq!(outcome[0].table, RecalibrationTable::identity());
    }

    #[test]
    fn a_read_group_with_fewer_than_100_mismatches_keeps_its_stated_qualities() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 99)]), 20));
        assert_eq!(
            outcome[0].stated_qualities_kept,
            Some(StatedQualitiesKept::TooFewMismatches { mismatches: 99 })
        );
        assert_eq!(outcome[0].table, RecalibrationTable::identity());
    }

    #[test]
    fn a_deep_well_counted_read_group_is_recalibrated() {
        let outcome = recalibrate(&sample(tally(&[(30, 100_000, 100)]), 15));
        assert_eq!(outcome[0].read_group, ReadGroupId(7));
        assert_eq!(outcome[0].stated_qualities_kept, None);
        assert_eq!(
            (outcome[0].counted_bases, outcome[0].mismatches),
            (100_000, 100)
        );
        assert!(close(error(&outcome[0].table, 30), rate(100_000, 100)));
    }

    /// Tests added by the review of 2026-12-25
    /// (`doc/devel/reports/reviews/tests_of_the_older_new_code_2026-12-25.md`).
    mod review_2026_12_25 {
        use super::*;

        fn table_of(error_at: impl Fn(usize) -> f64) -> RecalibrationTable {
            RecalibrationTable::from_ln_errors(std::array::from_fn(|q| float::ln(error_at(q))))
        }

        /// **A run class's table by hand**: the read group's error times the class's error over
        /// the error of all the bases the class was measured among, capped at three quarters
        /// or at the stated error where that is higher, quality 0 left at error 1. A group
        /// charging twice the stated error, a class measured at 0.006 where all bases were at
        /// 0.002: at quality 30 that is 0.002 × 3 = 0.006; at quality 5 (stated 0.316, group
        /// 0.632) the product 1.9 stops at 0.75; at quality 1 (stated 0.794) the cap is the
        /// stated error.
        #[test]
        fn a_run_class_table_is_the_group_s_error_times_the_class_s_correction() {
            let group = table_of(|q| if q == 0 { 1.0 } else { 2.0 * stated_error(q) });
            let class = table_of(|q| if q == 0 { 0.5 } else { 0.006 });
            let all = table_of(|q| if q == 0 { 0.25 } else { 0.002 });
            let corrected = corrected_table(&group, &class, &all);
            assert!(
                (error(&corrected, 30) - 0.006).abs() < 1e-12,
                "{}",
                error(&corrected, 30)
            );
            assert!(
                (error(&corrected, 5) - 0.75).abs() < 1e-12,
                "{}",
                error(&corrected, 5)
            );
            assert!(
                (error(&corrected, 1) - stated_error(1)).abs() < 1e-12,
                "{}",
                error(&corrected, 1)
            );
            assert_eq!(corrected.ln_error(0), 0.0);
        }

        /// **Quality 0 is not counted**: the walk's mark for a base it charges nothing adds
        /// neither to the bases nor to the mismatches a table rests on.
        #[test]
        fn bases_of_quality_0_are_not_among_the_counted() {
            let counts = tally(&[(0, 1_000, 400), (30, 5_000, 7)]);
            assert_eq!(counts.total_counted_bases(), 5_000);
            assert_eq!(counts.total_mismatches(), 7);
        }
    }

    /// **The pooled correction is the pooled class's error over the pooled error of every base**,
    /// whichever of the two a read group's own errors are nearer to. Two read groups, one erring
    /// at 1 in 1,000 and one at 1 in 100, each with 99 mismatches in the class: pooled, the class
    /// errs 4.5 times as often as all the bases (198 in 8,000 against 11,000 in 2,000,000), so in
    /// both groups its bases at quality 30 are charged as quality 23 is.
    #[test]
    fn the_pooled_correction_is_measured_on_every_read_group() {
        let classes = || {
            let mut classes: [QualityTally; RUN_EXTENSION_CLASSES] = Default::default();
            classes[2] = tally(&[(30, 4_000, 99)]);
            classes
        };
        let mut two = SampleTally::default();
        two.read_groups = vec![
            (ReadGroupId(1), tally(&[(30, 1_000_000, 1_000)])),
            (ReadGroupId(2), tally(&[(30, 1_000_000, 10_000)])),
        ];
        two.run_extension = vec![classes(), classes()];
        two.positions = 1_000;
        two.depth_sum = 20_000;
        for outcome in recalibrate(&two) {
            assert_eq!(
                outcome.run_extension_measured_from[2],
                RunClassMeasuredFrom::SampleReadGroupsPooled
            );
            assert_eq!(
                outcome.table.run_extended_quality(2, 30),
                23,
                "{:?}",
                outcome.read_group
            );
        }
    }

    /// **Where the qualities scatter far more than their counts explain, no quality rules the
    /// curve.** Five qualities, one of them counted so often that its noise is nil: with a scatter
    /// a hundred times the others' noise, the curve at it is the plain least-squares parabola's
    /// (17 in 35 of its correction of 5), not its own value.
    #[test]
    fn a_large_scatter_gives_every_counted_quality_the_same_say() {
        let points: Vec<CountedQuality> = [10.0, 20.0, 30.0, 40.0, 50.0]
            .into_iter()
            .map(|stated| CountedQuality {
                stated,
                measured: if stated == 30.0 { 35.0 } else { stated },
                noise_variance: if stated == 30.0 { 1e-6 } else { 1.0 },
            })
            .collect();
        let at_30 = CorrectionCurve::fit(&points, 100.0).at(30.0);
        assert!((at_30 - 5.0 * 17.0 / 35.0).abs() < 0.05, "{at_30}");
    }
}
