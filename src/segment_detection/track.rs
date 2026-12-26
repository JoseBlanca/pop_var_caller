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

    /// Move `posterior` halfway back to this track.
    pub(super) fn halve_the_way(&self, posterior: &mut [[f64; STATES]]) {
        for ((_, before), now) in self.range(0, self.windows).zip(posterior) {
            for (value, &was) in now.iter_mut().zip(before) {
                *value = 0.5 * (*value + f64::from(was) / 255.0);
            }
        }
    }

    pub(super) fn windows(&self) -> usize {
        self.windows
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

    /// How much of the contig changed state since `before`: the mean over windows of the
    /// probability that moved.
    pub(super) fn change_since(&self, before: &Self) -> f64 {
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
        moved as f64 / (2.0 * 255.0 * self.windows.max(1) as f64)
    }

    pub(super) fn bytes(&self) -> usize {
        self.starts.len() * (4 + STATES)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        assert_eq!(track.change_since(&track), 0.0);
    }
}
