//! **Hard groups from the samples' coordinates**: k-means, the starting point of the membership
//! fit.
//!
//! The samples are points in the space of the kept axes, each axis scaled by the square root of its
//! eigenvalue so a stronger axis spreads the samples further. Lloyd's iteration from k-means++
//! seeding, repeated from several seedings; the one with the smallest sum of squared distances to
//! the group centres is kept. Seeding draws from a fixed `splitmix64` sequence, so the answer is the
//! same in every run.

use crate::splitmix::splitmix64;

/// Lloyd's iterations per start, at most; a start usually settles in a handful.
const MAX_ITERATIONS: usize = 100;

/// The hard group of each point, `0..groups`, for `points` (one row per sample, `width`
/// coordinates).
///
/// # Panics
///
/// When `groups` is zero or exceeds the number of points, or `points` is not a whole number of
/// rows.
#[must_use]
pub fn kmeans(points: &[f64], width: usize, groups: usize, starts: usize) -> Vec<usize> {
    assert!(
        width > 0 && points.len().is_multiple_of(width),
        "whole rows"
    );
    let count = points.len() / width;
    assert!(
        (1..=count).contains(&groups),
        "between one group and one a point"
    );
    let mut best: Option<(f64, Vec<usize>)> = None;
    let mut state = 0x5eed_6e0e_71c5_u64;
    for _ in 0..starts.max(1) {
        let centres = seeded_centres(points, width, groups, &mut state);
        let (cost, labels) = lloyd(points, width, centres);
        if best.as_ref().is_none_or(|(least, _)| cost < *least) {
            best = Some((cost, labels));
        }
    }
    best.expect("at least one start").1
}

/// A uniform draw in `[0, 1)` from the next value of the sequence.
fn uniform(state: &mut u64) -> f64 {
    *state = splitmix64(*state);
    (*state >> 11) as f64 / (1_u64 << 53) as f64
}

fn squared_distance(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

/// k-means++: the first centre a uniformly drawn point, each next one a point drawn with chance
/// proportional to its squared distance from the nearest centre so far.
fn seeded_centres(points: &[f64], width: usize, groups: usize, state: &mut u64) -> Vec<f64> {
    let count = points.len() / width;
    let first = ((uniform(state) * count as f64) as usize).min(count - 1);
    let mut centres = points[first * width..(first + 1) * width].to_vec();
    let mut nearest: Vec<f64> = (0..count)
        .map(|p| squared_distance(&points[p * width..(p + 1) * width], &centres))
        .collect();
    while centres.len() < groups * width {
        let total: f64 = nearest.iter().sum();
        let chosen = if total > 0.0 {
            let mut target = uniform(state) * total;
            let mut chosen = count - 1;
            for (p, &d) in nearest.iter().enumerate() {
                if target < d {
                    chosen = p;
                    break;
                }
                target -= d;
            }
            chosen
        } else {
            // Every point sits on a centre already: any point will do.
            ((uniform(state) * count as f64) as usize).min(count - 1)
        };
        let centre = points[chosen * width..(chosen + 1) * width].to_vec();
        for (p, d) in nearest.iter_mut().enumerate() {
            *d = d.min(squared_distance(
                &points[p * width..(p + 1) * width],
                &centre,
            ));
        }
        centres.extend(centre);
    }
    centres
}

/// Lloyd's iteration from `centres` until no point changes group, or [`MAX_ITERATIONS`]: the sum
/// of squared distances and each point's group. A group left empty keeps its centre. The sum
/// returned is always the one of the groups returned, against the centres they were assigned to,
/// so starts that stopped at the limit are compared fairly with those that settled.
fn lloyd(points: &[f64], width: usize, mut centres: Vec<f64>) -> (f64, Vec<usize>) {
    let count = points.len() / width;
    let groups = centres.len() / width;
    let mut labels = vec![usize::MAX; count];
    let mut cost = 0.0;
    for iteration in 0..=MAX_ITERATIONS {
        let mut changed = false;
        cost = 0.0;
        for (p, label) in labels.iter_mut().enumerate() {
            let point = &points[p * width..(p + 1) * width];
            let (group, distance) = (0..groups)
                .map(|g| {
                    (
                        g,
                        squared_distance(point, &centres[g * width..(g + 1) * width]),
                    )
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .expect("at least one group");
            cost += distance;
            if *label != group {
                *label = group;
                changed = true;
            }
        }
        if !changed || iteration == MAX_ITERATIONS {
            break;
        }
        let mut sums = vec![0.0; groups * width];
        let mut sizes = vec![0_usize; groups];
        for (p, &label) in labels.iter().enumerate() {
            sizes[label] += 1;
            for (sum, x) in sums[label * width..(label + 1) * width]
                .iter_mut()
                .zip(&points[p * width..(p + 1) * width])
            {
                *sum += x;
            }
        }
        for g in 0..groups {
            if sizes[g] > 0 {
                for (centre, sum) in centres[g * width..(g + 1) * width]
                    .iter_mut()
                    .zip(&sums[g * width..(g + 1) * width])
                {
                    *centre = sum / sizes[g] as f64;
                }
            }
        }
    }
    (cost, labels)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn three_clouds_are_three_groups() {
        // Three tight clouds on a line, ten points each, listed interleaved.
        let mut points = Vec::new();
        let mut truth = Vec::new();
        for i in 0..30 {
            let cloud = i % 3;
            points.push(cloud as f64 * 10.0 + (i as f64) * 0.01);
            points.push(-(cloud as f64) * 5.0);
            truth.push(cloud);
        }
        let labels = kmeans(&points, 2, 3, 20);
        for i in 0..30 {
            for j in 0..30 {
                assert_eq!(
                    labels[i] == labels[j],
                    truth[i] == truth[j],
                    "points {i} and {j}"
                );
            }
        }
    }

    #[test]
    fn the_answer_is_the_same_every_run() {
        let points: Vec<f64> = (0..200).map(|i| ((i * 37) % 101) as f64).collect();
        assert_eq!(kmeans(&points, 2, 4, 20), kmeans(&points, 2, 4, 20));
    }
}
