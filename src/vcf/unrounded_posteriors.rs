//! **A sample's genotype posteriors, carried unrounded inside its record's line from the encoder
//! to the writer's last step** (`vcf_output.md` §3.4).
//!
//! The file writes `GP` with three decimals. The writer's last step ([`super::str_split`]) cuts
//! an STR record read through a window into a repeat record and one record per changed flank
//! base. Where two of the window's alleles become one allele of such a record, the record's
//! `GP`, `GQ` and `QUAL` are sums of the window's posteriors, and summed from the three-decimal
//! text they were wrong: a genotype at 0.9995 was written as certain (review
//! `behaviour_across_input_range_2026-12-25.md` §3.1). So a line from which that step can write
//! such sums carries each sample's posterior row exactly, under an internal `FORMAT` key that
//! the step reads and removes. **No line of the file holds it.**
//!
//! **Why inside the line and not beside it.** Between the encoder and the last step a record
//! exists only as its line: the hidden-duplication filter parks every line in a file on disk and
//! reads it back a pass later, and refinement and phase from reads hold lines, rewrite them and
//! release them. Whatever travels in the line travels through all three and is counted by every
//! budget that counts line bytes; a second channel in memory would need a place in the spill's
//! layout, in both stages' buffers and in refinement's windows on disk.
//!
//! **What it costs.** Eleven characters a genotype and one separator a sample, on the lines from
//! which the last step writes a sum of posteriors and on no other: an STR record read through a
//! window, or a flank record of the hidden-duplication filter, with three or more alleles of
//! which two can become one in a record cut from it (`encode::record_line`). A record whose
//! alleles stay apart keeps the window's own `GQ`, `GP` and `QUAL` and needs no row. At three
//! alleles, six genotypes, that is 67 bytes a sample a record; at ten alleles, 55 genotypes, 606.
//!
//! **The text.** Each posterior is its 64-bit pattern as eleven characters of a 64-letter
//! alphabet (`A`–`Z`, `a`–`z`, `0`–`9`, `-`, `_`), most significant bits first, the values joined
//! with nothing between them. None of those characters separates anything in a VCF line. A
//! sample without rows writes `.`.

/// The internal `FORMAT` key the rows travel under; never reaches the file.
pub const UNROUNDED_POSTERIORS_KEY: &str = "_PVC_GP";

/// Characters one posterior takes: 64 bits, six a character.
const CHARACTERS_A_VALUE: usize = 11;

const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";

/// **A posterior row as the internal key's value**: every bit of every entry.
#[must_use]
pub fn unrounded_posteriors_text(posteriors: &[f64]) -> String {
    let mut out = String::with_capacity(posteriors.len() * CHARACTERS_A_VALUE);
    append_unrounded_posteriors(&mut out, posteriors);
    out
}

/// [`unrounded_posteriors_text`], appended to `out`.
pub fn append_unrounded_posteriors(out: &mut String, posteriors: &[f64]) {
    for posterior in posteriors {
        let bits = posterior.to_bits();
        for character in 0..CHARACTERS_A_VALUE {
            // The first character holds the top four bits, each later one the next six.
            let shift = 6 * (CHARACTERS_A_VALUE - 1 - character);
            let six_bits = ((bits >> shift) & 0x3f) as usize;
            // PANIC-FREE: `six_bits` is under 64, the alphabet's length.
            out.push(ALPHABET[six_bits] as char);
        }
    }
}

/// **The row an internal key's value holds**, or `None` where it is `.`, is not whole values, or
/// holds a character outside the alphabet.
#[must_use]
pub fn read_unrounded_posteriors(text: &str) -> Option<Vec<f64>> {
    let bytes = text.as_bytes();
    if bytes.is_empty() || !bytes.len().is_multiple_of(CHARACTERS_A_VALUE) {
        return None;
    }
    bytes
        .as_chunks::<CHARACTERS_A_VALUE>()
        .0
        .iter()
        .map(|value| {
            // The first character carries four bits only; more would not fit 64.
            let mut bits = 0_u64;
            for (index, &character) in value.iter().enumerate() {
                let six_bits = match character {
                    b'A'..=b'Z' => character - b'A',
                    b'a'..=b'z' => character - b'a' + 26,
                    b'0'..=b'9' => character - b'0' + 52,
                    b'-' => 62,
                    b'_' => 63,
                    _ => return None,
                };
                if index == 0 && six_bits > 0x0f {
                    return None;
                }
                bits = (bits << 6) | u64::from(six_bits);
            }
            Some(f64::from_bits(bits))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_bit_of_a_row_comes_back() {
        let row = [
            0.0,
            1.0,
            0.999_504,
            1.94e-4,
            f64::MIN_POSITIVE,
            5e-324,
            1.0 - f64::EPSILON,
            0.1 + 0.2,
        ];
        let text = unrounded_posteriors_text(&row);
        assert_eq!(text.len(), 11 * row.len());
        let back = read_unrounded_posteriors(&text).expect("a row");
        assert_eq!(
            back.iter().map(|value| value.to_bits()).collect::<Vec<_>>(),
            row.iter().map(|value| value.to_bits()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn the_text_holds_no_character_that_separates_fields_of_a_line() {
        // Every bit pattern's characters are drawn from the alphabet, so the alphabet is the test.
        for &character in ALPHABET {
            assert!(
                !b"\t:;,=/|. \n".contains(&character),
                "{}",
                character as char
            );
        }
        assert_eq!(unrounded_posteriors_text(&[0.0]), "AAAAAAAAAAA");
        assert_eq!(unrounded_posteriors_text(&[1.0]), "D_wAAAAAAAA");
    }

    #[test]
    fn a_value_that_is_not_a_row_is_refused() {
        assert_eq!(read_unrounded_posteriors("."), None);
        assert_eq!(read_unrounded_posteriors(""), None);
        assert_eq!(read_unrounded_posteriors("AAAAAAAAAA"), None, "ten");
        assert_eq!(read_unrounded_posteriors("AAAAA.AAAAA"), None);
        assert_eq!(read_unrounded_posteriors("QAAAAAAAAAA"), None, "65 bits");
        assert_eq!(read_unrounded_posteriors("AAAAAAAAAAA"), Some(vec![0.0]));
    }
}
