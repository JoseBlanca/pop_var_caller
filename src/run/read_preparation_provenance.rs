//! **How a walk prepared its reads, written into its psp header**, and the key prefix a calling
//! run uses to pick those entries back out (spec `run_streaming.md` §6.1).
//!
//! A psp holds reads after they were prepared: a part of a read the shift check judged misplaced
//! has had its base qualities lowered, a read end that stopped inside an indel has been re-read,
//! two overlapping mates have become one read. None of that is undone or repeated at calling, so
//! the settings those steps ran with are part of what the file is. Until 2026-12-24 nothing in
//! the file said what they were, and two of the defaults moved within one week with no change of
//! format number: a cohort of files written before and after was called as one, with nothing
//! said (review `psp_route_2026-12-23.md` §1).
//!
//! **The values in force are recorded, not the variables that were set.** Every setting here is a
//! `PVC_*` research switch with a default. Recording the resolved value means a default that
//! moves is recorded without anyone having to remember it.
//!
//! **Recorded, compared by the run report, refused over by nothing**: the same treatment as the
//! read filters ([`read_filter_provenance`](super::read_filter_provenance)), in the same
//! `[writer.parameters]` table, under a prefix of their own.

use crate::locus_generation::pileup::{MateOverlapRule, PileupGeneratorConfig};
use crate::psp::ParameterValue;
use crate::read::indel_read_end::IndelReadEndSetting;
use crate::read::misplacement::ReadStray;

/// **The prefix every read-preparation key begins with**, so a reader can pick the whole family
/// out of a header another build wrote, including a key that build had and this one does not.
pub const READ_PREPARATION_PROVENANCE_PREFIX: &str = "read-preparation-";

#[cfg(test)]
/// Every key [`ReadPreparation::parameters`] writes. All of them are written by every walk.
pub const READ_PREPARATION_PROVENANCE_KEYS: [&str; 12] = [
    "read-preparation-indel-read-end",
    "read-preparation-mate-overlap",
    "read-preparation-shift-check-prior-phred",
    "read-preparation-shift-check-reach-bp",
    "read-preparation-shift-check-min-moved-bp",
    "read-preparation-clip-mismatches",
    "read-preparation-reference-at-homozygous-variants",
    "read-preparation-clipped-snp-evidence",
    "read-preparation-clipped-snp-min-matching-bases",
    "read-preparation-clipped-snp-ends",
    "read-preparation-partial-read-rescore-min-indel-bp",
    "read-preparation-own-variant-positions",
];

/// How a setting that is switched off is spelled: a value, as for the read filters, because an
/// absent key means "this file does not record it", which is another fact.
const OFF: &str = "off";

/// **Every setting that changes what a walk writes into a psp and that no option of the command
/// line sets**, by the value the walk ran with.
///
/// One field a switch of `src/cli/environment_switches.rs` that acts while reads are collected.
/// The switches left out are those recorded elsewhere in the header (`PVC_MIN_MAPQ`, as
/// `read-filter-min-mapq`; `PVC_READ_STRAY`, as `read-stray`), `PVC_FAST_COLUMN`, which chooses
/// between two routes to the same records, and the ones that write a side file and change no
/// record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ReadPreparation {
    /// `PVC_INDEL_READ_END`: whether a read end that stops inside an indel is re-read while
    /// reads are collected, and whether calling re-reads a spelling one base apart.
    pub indel_read_end: IndelReadEndSetting,
    /// `PVC_MATE_OVERLAP`: how the two reads of a pair are counted where they overlap.
    pub mate_overlap: MateOverlapRule,
    /// `PVC_SHIFT_PRIOR_PHRED`: the shift check's prior that a part of a read belongs some
    /// bases along, in Phred. `None` where the check is off.
    pub shift_check_prior_phred: Option<f64>,
    /// `PVC_SHIFT_REACH`: how many bases to either side the shift check looks.
    pub shift_check_reach_bp: i64,
    /// `PVC_SHIFT_MIN_SPAN`: the fewest aligned bases of a part the shift check may move.
    pub shift_check_min_moved_bp: usize,
    /// `PVC_CLIP_MISMATCH`, as the switch spells it (`off`, `on`, `confirmed`): whether the
    /// mismatches inside a read's soft clips count among its unexplained differences.
    pub clip_mismatches: &'static str,
    /// `PVC_MISPLACE_REF_AT_HOM`, or the misplacement model's own answer where the switch is
    /// unset: whether a read's reference bases at its column's homozygous variants count among
    /// its unexplained differences.
    pub reference_at_homozygous_variants: bool,
    /// `PVC_SOFTCLIP`, `PVC_SOFTCLIP_MIN_MATCH` and `PVC_SOFTCLIP_ENDS`: whether soft-clipped
    /// bases give SNP evidence, and under which conditions. `None` where they give none.
    pub clipped_snp_evidence: Option<ClippedSnpEvidence>,
    /// `PVC_EXP_PARTIAL`: the shortest indel whose partial reads are re-scored with their
    /// soft-clipped bases. `None` where none is.
    pub partial_read_rescore_min_indel_bp: Option<u32>,
    /// `PVC_FINGERPRINT_OWN`: how many positions the research list of the sample's own variants
    /// held. `None` without a list, which is every run but a research one.
    pub own_variant_positions: Option<usize>,
}

/// The conditions under which soft-clipped bases give SNP evidence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClippedSnpEvidence {
    /// Whether an aligned read of the sample must also show the reference base; not under
    /// `PVC_SOFTCLIP=capped`.
    pub needs_reference_read: bool,
    /// The fewest clipped bases, besides the one at the locus, that must match the reference.
    pub min_matching_bases: usize,
    /// Whether only a clip at the read's 5′ end is used.
    pub five_prime_only: bool,
}

impl ReadPreparation {
    /// **The settings this process prepares reads with**, each from where the walk itself takes
    /// it: the generator's settings for the two rules they hold, and for the rest the switch's
    /// own accessor, which reads the environment once a process and so answers here what it
    /// answers the walk.
    ///
    /// # Panics
    /// Where a switch holds a value it does not take. The command line refuses those before
    /// anything runs (`cli::environment_switches::check`).
    #[must_use]
    pub(crate) fn in_force(generator: &PileupGeneratorConfig) -> Self {
        Self {
            indel_read_end: IndelReadEndSetting::from_environment(),
            mate_overlap: MateOverlapRule::from_env(),
            shift_check_prior_phred: crate::read::shift_check::shift_prior_phred(),
            shift_check_reach_bp: crate::read::shift_check::max_shift(),
            shift_check_min_moved_bp: crate::read::shift_check::min_shifted_span(),
            clip_mismatches: crate::read::misplacement::clip_mismatch_in_force(),
            reference_at_homozygous_variants: ReadStray::from_environment()
                .reference_at_homozygous_variants(),
            clipped_snp_evidence: generator.clipped_snp_rule.map(|rule| ClippedSnpEvidence {
                needs_reference_read: rule.needs_reference_read,
                min_matching_bases: rule.min_matching_bases,
                five_prime_only: rule.five_prime_only,
            }),
            partial_read_rescore_min_indel_bp: generator.clipped_partials_min_indel_len,
            own_variant_positions: crate::locus_generation::pileup::own_variant_positions_listed(),
        }
    }

    /// **The settings as psp-header parameters**, one key a setting, every key every time.
    ///
    /// A setting that is off is the string `"off"`, and so are the two conditions of the
    /// clipped-base rule when the rule is off: the key is still there, so that "off" in one file
    /// and a number in another reads as a difference between two recorded values.
    #[must_use]
    pub(crate) fn parameters(&self) -> Vec<(String, ParameterValue)> {
        // Exhaustive, so a setting added to the struct fails to compile here and cannot go
        // unrecorded.
        let Self {
            indel_read_end,
            mate_overlap,
            shift_check_prior_phred,
            shift_check_reach_bp,
            shift_check_min_moved_bp,
            clip_mismatches,
            reference_at_homozygous_variants,
            clipped_snp_evidence,
            partial_read_rescore_min_indel_bp,
            own_variant_positions,
        } = *self;

        let text = |value: &str| ParameterValue::String(value.to_owned());
        let off = || text(OFF);
        // A count is written as a number while it fits TOML's signed integer, and as its own
        // digits past that, which no real run reaches: a writer must not build a header its own
        // reader refuses.
        let count = |value: u64| match i64::try_from(value) {
            Ok(value) => ParameterValue::Integer(value),
            Err(_) => ParameterValue::String(value.to_string()),
        };

        let (clipped, clipped_min_matching, clipped_ends) = match clipped_snp_evidence {
            None => (off(), off(), off()),
            Some(ClippedSnpEvidence {
                needs_reference_read,
                min_matching_bases,
                five_prime_only,
            }) => (
                text(if needs_reference_read { "on" } else { "capped" }),
                count(min_matching_bases as u64),
                text(if five_prime_only { "five" } else { "both" }),
            ),
        };

        [
            ("indel-read-end", text(indel_read_end.spelled())),
            ("mate-overlap", text(mate_overlap.spelled())),
            (
                "shift-check-prior-phred",
                match shift_check_prior_phred {
                    Some(prior) => ParameterValue::Float(prior),
                    None => off(),
                },
            ),
            (
                "shift-check-reach-bp",
                ParameterValue::Integer(shift_check_reach_bp),
            ),
            (
                "shift-check-min-moved-bp",
                count(shift_check_min_moved_bp as u64),
            ),
            ("clip-mismatches", text(clip_mismatches)),
            (
                "reference-at-homozygous-variants",
                ParameterValue::Boolean(reference_at_homozygous_variants),
            ),
            ("clipped-snp-evidence", clipped),
            ("clipped-snp-min-matching-bases", clipped_min_matching),
            ("clipped-snp-ends", clipped_ends),
            (
                "partial-read-rescore-min-indel-bp",
                match partial_read_rescore_min_indel_bp {
                    Some(length) => ParameterValue::Integer(i64::from(length)),
                    None => off(),
                },
            ),
            (
                "own-variant-positions",
                match own_variant_positions {
                    Some(positions) => count(positions as u64),
                    None => off(),
                },
            ),
        ]
        .into_iter()
        .map(|(setting, value)| {
            (
                format!("{READ_PREPARATION_PROVENANCE_PREFIX}{setting}"),
                value,
            )
        })
        .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    /// A set of settings in which nothing is at its default and no two values are equal, so a
    /// value written under another setting's key cannot pass.
    fn unusual() -> ReadPreparation {
        ReadPreparation {
            indel_read_end: IndelReadEndSetting::ReadsOnly,
            mate_overlap: MateOverlapRule::SummedPair,
            shift_check_prior_phred: Some(42.5),
            shift_check_reach_bp: 61,
            shift_check_min_moved_bp: 9,
            clip_mismatches: "confirmed",
            reference_at_homozygous_variants: false,
            clipped_snp_evidence: Some(ClippedSnpEvidence {
                needs_reference_read: false,
                min_matching_bases: 3,
                five_prime_only: true,
            }),
            partial_read_rescore_min_indel_bp: Some(21),
            own_variant_positions: Some(1_234),
        }
    }

    fn written(settings: &ReadPreparation) -> BTreeMap<String, ParameterValue> {
        settings.parameters().into_iter().collect()
    }

    /// Every setting lands under its own key with its own value.
    #[test]
    fn every_setting_is_written_under_its_own_key() {
        let text = |value: &str| ParameterValue::String(value.to_owned());
        let expected: BTreeMap<String, ParameterValue> = [
            ("read-preparation-indel-read-end", text("reads-only")),
            ("read-preparation-mate-overlap", text("sum")),
            (
                "read-preparation-shift-check-prior-phred",
                ParameterValue::Float(42.5),
            ),
            (
                "read-preparation-shift-check-reach-bp",
                ParameterValue::Integer(61),
            ),
            (
                "read-preparation-shift-check-min-moved-bp",
                ParameterValue::Integer(9),
            ),
            ("read-preparation-clip-mismatches", text("confirmed")),
            (
                "read-preparation-reference-at-homozygous-variants",
                ParameterValue::Boolean(false),
            ),
            ("read-preparation-clipped-snp-evidence", text("capped")),
            (
                "read-preparation-clipped-snp-min-matching-bases",
                ParameterValue::Integer(3),
            ),
            ("read-preparation-clipped-snp-ends", text("five")),
            (
                "read-preparation-partial-read-rescore-min-indel-bp",
                ParameterValue::Integer(21),
            ),
            (
                "read-preparation-own-variant-positions",
                ParameterValue::Integer(1_234),
            ),
        ]
        .into_iter()
        .map(|(key, value)| (key.to_owned(), value))
        .collect();

        assert_eq!(written(&unusual()), expected);
    }

    /// A setting that is off is written as `off` under its key, and the key list is the same
    /// whatever is off: an absent key would read as a file that does not record the setting.
    #[test]
    fn a_setting_that_is_off_keeps_its_key() {
        let all_off = ReadPreparation {
            indel_read_end: IndelReadEndSetting::Off,
            shift_check_prior_phred: None,
            clip_mismatches: "off",
            clipped_snp_evidence: None,
            partial_read_rescore_min_indel_bp: None,
            own_variant_positions: None,
            ..unusual()
        };
        let entries = written(&all_off);
        for key in [
            "read-preparation-indel-read-end",
            "read-preparation-shift-check-prior-phred",
            "read-preparation-clip-mismatches",
            "read-preparation-clipped-snp-evidence",
            "read-preparation-clipped-snp-min-matching-bases",
            "read-preparation-clipped-snp-ends",
            "read-preparation-partial-read-rescore-min-indel-bp",
            "read-preparation-own-variant-positions",
        ] {
            assert_eq!(
                entries.get(key),
                Some(&ParameterValue::String("off".to_owned())),
                "{key}"
            );
        }
        assert_eq!(
            entries.keys().collect::<Vec<_>>(),
            written(&unusual()).keys().collect::<Vec<_>>(),
        );
    }

    /// The published list is what is written, and every key of it carries the prefix a reader
    /// picks the family out by.
    #[test]
    fn the_published_keys_are_the_keys_written_and_carry_the_prefix() {
        let entries = written(&unusual());
        let mut published: Vec<&str> = READ_PREPARATION_PROVENANCE_KEYS.to_vec();
        published.sort_unstable();
        assert_eq!(
            entries.keys().map(String::as_str).collect::<Vec<_>>(),
            published
        );
        for key in READ_PREPARATION_PROVENANCE_KEYS {
            assert!(key.starts_with(READ_PREPARATION_PROVENANCE_PREFIX), "{key}");
        }
    }

    /// **What this process would write is what its switches' own accessors answer**, and with
    /// the clipped-base rule on, its three keys describe the rule the generator holds. The
    /// values are not pinned: they follow the defaults, and the environment the tests run in.
    #[test]
    fn the_settings_in_force_are_the_ones_the_walk_reads() {
        let generator = PileupGeneratorConfig::default();
        let in_force = ReadPreparation::in_force(&generator);

        assert_eq!(
            in_force.shift_check_reach_bp,
            crate::read::shift_check::max_shift()
        );
        assert_eq!(
            in_force.shift_check_min_moved_bp,
            crate::read::shift_check::min_shifted_span()
        );
        assert_eq!(
            in_force.indel_read_end.rereads_ends_in_the_stream(),
            crate::read::indel_read_end::in_force_from_environment()
        );
        assert_eq!(
            in_force.clipped_snp_evidence.is_some(),
            generator.clipped_snp_rule.is_some()
        );
        assert_eq!(
            in_force.partial_read_rescore_min_indel_bp,
            generator.clipped_partials_min_indel_len
        );
        assert_eq!(in_force.parameters().len(), 12);
    }
}
