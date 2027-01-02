//! **One sample's state probabilities along a contig, kept in little space** between two rounds
//! of the fit: to the nearest 1 in 255, one entry for each run of equal windows.

use super::chain::STATES;

/// Probabilities by state, in 255ths.
pub(super) type RoundedStates = [u8; STATES];

/// See the module.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct StateTrack {
    /// First window of each run, ascending.
    starts: Vec<u32>,
    states: Vec<RoundedStates>,
    windows: usize,
}

impl StateTrack {
    pub(super) fn uniform(states: RoundedStates, windows: usize) -> Self {
        Self {
            starts: vec![0],
            states: vec![states],
            windows,
        }
    }

    pub(super) fn of(posterior: &[[f64; STATES]]) -> Self {
        let mut track = Self {
            windows: posterior.len(),
            ..Self::default()
        };
        for (window, probabilities) in posterior.iter().enumerate() {
            let rounded = probabilities.map(|p| (p * 255.0).round() as u8);
            if track.states.last() != Some(&rounded) {
                track.starts.push(window as u32);
                track.states.push(rounded);
            }
        }
        track
    }

    /// **Move `posterior` halfway back to this track**, in whole 255ths: half the distance, and where that
    /// is not whole, the 255th nearer to where `posterior` was. So the steps get there: rounded back, one
    /// 255th never went, and every state that a sample once had kept one for ever.
    pub(super) fn halve_the_way(&self, posterior: &mut [[f64; STATES]]) {
        for ((_, before), now) in self.range(0, self.windows).zip(posterior) {
            for (value, &was) in now.iter_mut().zip(before) {
                let (was, to) = (i32::from(was), (*value * 255.0).round() as i32);
                let left = (to - was) / 2;
                *value = f64::from(to - left) / 255.0;
            }
        }
    }

    /// The windows from `first` to `end`, each with its probabilities.
    pub(super) fn range(
        &self,
        first: usize,
        end: usize,
    ) -> impl Iterator<Item = (usize, &RoundedStates)> {
        let mut run = self
            .starts
            .partition_point(|&start| start as usize <= first)
            .saturating_sub(1);
        (first..end.min(self.windows)).map(move |window| {
            while self
                .starts
                .get(run + 1)
                .is_some_and(|&next| next as usize <= window)
            {
                run += 1;
            }
            (window, &self.states[run])
        })
    }

    /// How many windows changed state since `before`: the sum over windows of the probability that
    /// moved.
    pub(super) fn changed_windows_since(&self, before: &Self) -> f64 {
        let moved: u64 = self
            .range(0, self.windows)
            .zip(before.range(0, before.windows))
            .map(|((_, a), (_, b))| {
                a.iter()
                    .zip(b)
                    .map(|(x, y)| u64::from(x.abs_diff(*y)))
                    .sum::<u64>()
            })
            .sum();
        moved as f64 / (2.0 * 255.0)
    }

    pub(super) fn bytes(&self) -> usize {
        self.starts.len() * (4 + STATES)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **Halfway steps arrive**: a state that nothing speaks for any more has no part left. Before, 25 in 255
    /// of what was duplicated stayed for ever, and the states added up to 280.
    #[test]
    fn halfway_steps_arrive() {
        let mut was = [0; STATES];
        let mut to = [0.0; STATES];
        for state in 0..25 {
            was[state + 10] = 10;
        }
        was[0] = 5;
        to[0] = 1.0;
        let mut track = StateTrack::uniform(was, 1);
        for _ in 0..9 {
            let mut posterior = [to];
            track.halve_the_way(&mut posterior);
            track = StateTrack::of(&posterior);
        }
        let (_, states) = track.range(0, 1).next().expect("it has one window");
        assert_eq!(states[0], 255);
        assert_eq!(states[1..], [0; STATES - 1]);
    }

    #[test]
    fn a_track_gives_back_each_window_rounded() {
        let mut posterior = vec![[0.0; STATES]; 50];
        for (window, probabilities) in posterior.iter_mut().enumerate() {
            probabilities[usize::from(window >= 20)] = 1.0;
        }
        let track = StateTrack::of(&posterior);
        assert_eq!(track.starts, [0, 20]);
        for (window, states) in track.range(17, 23) {
            assert_eq!(states[usize::from(window >= 20)], 255, "{window}");
        }
        assert_eq!(track.range(17, 23).count(), 6);
        assert_eq!(track.changed_windows_since(&track), 0.0);
    }

    #[test]
    fn a_halfway_step_goes_half_of_the_way() {
        let mut was = [0; STATES];
        was[0] = 255;
        let mut posterior = [[0.0; STATES]];
        posterior[0][1] = 1.0;
        StateTrack::uniform(was, 1).halve_the_way(&mut posterior);
        for state in [0, 1] {
            assert!((posterior[0][state] - 0.5).abs() < 0.01, "{posterior:?}");
        }
    }
}
