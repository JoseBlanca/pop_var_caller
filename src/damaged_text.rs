//! **Text files damaged at random, the same way every time**, for the tests of the readers of the
//! files pvc writes for itself: what a cut copy, a bad disk or a careless edit makes of them.
//!
//! `fuzz/` covers the inputs a user brings and needs the nightly compiler. These run with the other
//! tests.

/// Values that a number is replaced by: not numbers, the ends of each type, the bit patterns of
/// `NaN`, infinity and 1, and values of other files.
const INSTEAD_OF_A_NUMBER: &[&str] = &[
    "NaN",
    "inf",
    "-1",
    "-0.0",
    "0",
    "1",
    "2",
    "0.5",
    "0.999999999",
    "1e-320",
    "1e308",
    "65536",
    "4294967295",
    "4294967296",
    "18446744073709551615",
    "18446744073709551616",
    "9221120237041090560",
    "9218868437227405312",
    "4607182418800017408",
    "",
    "0x10",
];

/// A source of damage that depends on nothing but its seed (splitmix64).
pub(crate) struct Damage(u64);

impl Damage {
    pub(crate) fn seeded(seed: u64) -> Self {
        Self(seed)
    }

    /// A number below `limit`, which is not zero.
    fn below(&mut self, limit: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut mixed = self.0;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((mixed ^ (mixed >> 31)) % limit as u64) as usize
    }

    /// `text`, which is ASCII, with one thing wrong in it: a number or a word changed, a line lost,
    /// repeated or out of its place, a character changed, or the end cut off. Now and then the
    /// result is `text` again.
    pub(crate) fn of(&mut self, text: &str) -> String {
        assert!(text.is_ascii() && !text.is_empty());
        let mut lines: Vec<&str> = text.lines().collect();
        let (one, other) = (self.below(lines.len()), self.below(lines.len()));
        match self.below(10) {
            0..=3 => {
                let numbers = words(text, |c| c.is_ascii_digit() || "+-.".contains(c));
                let instead = INSTEAD_OF_A_NUMBER[self.below(INSTEAD_OF_A_NUMBER.len())];
                return self.one_of_them_replaced(text, &numbers, instead);
            }
            4 => {
                let all = words(text, |c| c.is_ascii_alphanumeric() || "_.-".contains(c));
                let (start, end) = all[self.below(all.len())];
                return self.one_of_them_replaced(text, &all, &text[start..end]);
            }
            5 => return text[..self.below(text.len())].to_owned(),
            6 => {
                let at = self.below(text.len());
                let character = char::from(u8::try_from(self.below(128)).expect("below 128"));
                return format!("{}{character}{}", &text[..at], &text[at + 1..]);
            }
            7 => {
                lines.remove(one);
            }
            8 => lines.insert(other, lines[one]),
            _ => lines.swap(one, other),
        }
        lines.join("\n") + "\n"
    }

    fn one_of_them_replaced(
        &mut self,
        text: &str,
        places: &[(usize, usize)],
        instead: &str,
    ) -> String {
        let (start, end) = places[self.below(places.len())];
        format!("{}{instead}{}", &text[..start], &text[end..])
    }
}

/// Where each unbroken run of characters that `belongs` begins and ends.
fn words(text: &str, belongs: impl Fn(char) -> bool) -> Vec<(usize, usize)> {
    let mut found = Vec::new();
    let mut start = None;
    for (at, character) in text.char_indices().chain([(text.len(), '\n')]) {
        match (start, belongs(character)) {
            (None, true) => start = Some(at),
            (Some(from), false) => {
                found.push((from, at));
                start = None;
            }
            _ => {}
        }
    }
    found
}
