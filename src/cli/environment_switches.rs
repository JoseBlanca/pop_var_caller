//! **The `PVC_*` environment switches, checked and recorded when a command starts.**
//!
//! pvc reads about fifty environment variables named `PVC_…`: switches for comparison runs, each
//! read where it acts, the first time that code runs. Three things followed from that, and this
//! module is what answers them (review `psp_route_2026-12-23.md`):
//!
//! - **A run left no record of the switches it ran under.** The log lists every option of the
//!   command line and none of these. [`as_settings`] puts each one set into the log's header.
//! - **A value a switch does not take stopped the run where the switch was first read**, by a
//!   panic, which a release build turns into an abort: `PVC_FOREIGN_SHARE=x` stopped
//!   `call-from-psps` in the hidden-duplication filter, after the whole cohort had been called.
//!   Other switches took a value they could not read as *off* (`PVC_READ_STRAY_SITE=x`) or as the
//!   default (`PVC_SHIFT_REACH=6o`), and said nothing. [`check`] refuses both before anything is
//!   read.
//! - **A name no switch reads was ignored.** `PVC_SHIFT_REACHH=60`, or a switch that exists only on
//!   another branch, ran the defaults under a label saying otherwise. [`check`] returns a warning
//!   for each. A warning and not a refusal, because scripts keep variables of their own under the
//!   same prefix.
//!
//! **The table restates what each switch takes; it does not replace the switch's own reading.**
//! Each is still read where it acts. A test holds the table's names against the sources, so a
//! switch added to the code without a row here fails the suite.

use super::run_output::Setting;

/// What one switch takes as its value.
#[derive(Clone, Copy)]
enum Takes {
    /// One of these words. An empty word in the list means the variable may be set to nothing.
    Words(&'static [&'static str]),
    /// A whole number from `from` to `to`, both included, written without a minus sign: the
    /// switches read theirs as unsigned numbers, which take `+5` and `007` and stop on `-0`.
    /// `or_nothing` says the switch reads an empty value as unset.
    Whole {
        from: u32,
        to: u32,
        or_nothing: bool,
    },
    /// A finite number from `from` to `to`, or one of `words`. `ends_included` says whether
    /// `from` and `to` themselves are taken.
    Number {
        from: f64,
        to: f64,
        ends_included: bool,
        words: &'static [&'static str],
    },
    /// One number, or four separated by commas.
    OneRateOrFour,
    /// What the switch's own parser takes.
    ReadBy(fn(&str) -> Result<(), String>),
    /// Anything: a path, or a switch that only asks whether it is set.
    Anything,
}

const ON_OR_OFF: Takes = Takes::Words(&["on", "off"]);
const ON_OR_OFF_OR_DIGIT: Takes = Takes::Words(&["on", "1", "off", "0"]);

/// **Every `PVC_*` variable this pvc reads, and what each takes.** In name order.
const SWITCHES: &[(&str, Takes)] = &[
    ("PVC_ALLELE_BALANCE_PENALTY", ON_OR_OFF),
    ("PVC_ARTIFACT_DUMP", Takes::Anything),
    ("PVC_ARTIFACT_ODDS", ON_OR_OFF),
    ("PVC_ARTIFACT_PENALTIES", ON_OR_OFF),
    ("PVC_ARTIFACT_PRIOR", Takes::OneRateOrFour),
    // `off` makes `estimate-parameters` leave the inbreeding segments out. The words that chose
    // what `call-from-psps` did until 2026-12-24 (`estimate`, `use`, `estimate-and-call`) are
    // refused: a script still setting one is told.
    ("PVC_AUTOZYGOSITY", Takes::Words(&["", "off"])),
    (
        "PVC_AUTOZYGOSITY_CLUSTERS",
        Takes::Words(&["", "on", "off"]),
    ),
    ("PVC_AUTOZYGOSITY_KEEP_EMISSIONS", Takes::Anything),
    (
        "PVC_AUTOZYGOSITY_PRIOR",
        Takes::Words(&["", "segments", "not_inbred"]),
    ),
    (
        "PVC_CLIP_MISMATCH",
        Takes::Words(&["", "off", "on", "1", "confirmed"]),
    ),
    ("PVC_DETERMINISM_CHILD", Takes::Anything),
    ("PVC_DETERMINISM_PARENT", Takes::Anything),
    ("PVC_DUMP_READ_WEIGHTS", Takes::Anything),
    ("PVC_EXP_PARTIAL", Takes::Words(&["0", "1"])),
    ("PVC_FAST_COLUMN", Takes::Words(&["0", "1"])),
    ("PVC_FINGERPRINT_FLOOR", Takes::Words(&["plain", "pooled"])),
    ("PVC_FINGERPRINT_OWN", Takes::Anything),
    (
        "PVC_FINGERPRINT_SET_ASIDE",
        Takes::Words(&["whole", "unfingerprinted"]),
    ),
    ("PVC_FIXA", ON_OR_OFF_OR_DIGIT),
    (
        "PVC_FIXA_SPREAD",
        Takes::Number {
            from: 0.0,
            to: f64::INFINITY,
            ends_included: false,
            words: &[],
        },
    ),
    (
        "PVC_FOREIGN_GATE",
        Takes::Number {
            from: 0.0,
            to: 1.0,
            ends_included: true,
            words: &["off"],
        },
    ),
    ("PVC_FOREIGN_SHARE", Takes::Words(&["off", "nocall", "ref"])),
    ("PVC_INDEL_READ_END", Takes::ReadBy(indel_read_end)),
    (
        "PVC_INDEL_READ_END_LEFT",
        Takes::ReadBy(indel_read_end_left),
    ),
    ("PVC_INDEL_READ_END_LOG", Takes::Anything),
    ("PVC_JOINT_FIT_TRACE", Takes::Anything),
    ("PVC_LBQ_SNPS_ONLY", Takes::Words(&["", "on", "off"])),
    (
        "PVC_MATE_OVERLAP",
        Takes::Words(&["", "sum", "fragment", "fragment-posterior"]),
    ),
    (
        "PVC_MIN_MAPQ",
        Takes::Whole {
            from: 0,
            to: 255,
            or_nothing: false,
        },
    ),
    ("PVC_MISPLACEMENT_DUMP", Takes::Anything),
    ("PVC_MISPLACEMENT_KEPT_SITES", Takes::Anything),
    ("PVC_MISPLACEMENT_SITES", Takes::Anything),
    ("PVC_MISPLACE_REF_AT_HOM", ON_OR_OFF_OR_DIGIT),
    ("PVC_PARITY_CASES", Takes::Anything),
    ("PVC_PENALTY_CONTAMINATION_SCALE", ON_OR_OFF),
    ("PVC_READ_STRAY", Takes::Words(&["", "on", "off"])),
    (
        "PVC_READ_STRAY_FOREIGN_Q",
        Takes::Number {
            from: 0.0,
            to: 1.0,
            ends_included: true,
            words: &["off"],
        },
    ),
    (
        "PVC_READ_STRAY_SITE",
        Takes::Number {
            from: 0.0,
            to: 1.0,
            ends_included: false,
            words: &["off"],
        },
    ),
    ("PVC_READ_WEIGHT", ON_OR_OFF_OR_DIGIT),
    ("PVC_READ_WEIGHT_U", Takes::Words(&["reference"])),
    (
        "PVC_SHIFT_MIN_SPAN",
        Takes::Whole {
            from: 1,
            to: 50,
            or_nothing: true,
        },
    ),
    (
        "PVC_SHIFT_PRIOR_PHRED",
        Takes::Number {
            from: 0.0,
            to: f64::INFINITY,
            ends_included: true,
            words: &["", "off"],
        },
    ),
    (
        "PVC_SHIFT_REACH",
        Takes::Whole {
            from: 1,
            to: 2_000,
            or_nothing: true,
        },
    ),
    ("PVC_SHIFT_RESTORE", ON_OR_OFF),
    (
        "PVC_SOFTCLIP",
        Takes::Words(&["on", "1", "off", "0", "capped"]),
    ),
    ("PVC_SOFTCLIP_ENDS", Takes::Words(&["five", "both"])),
    (
        "PVC_SOFTCLIP_MIN_MATCH",
        Takes::Whole {
            from: 0,
            to: 1_000_000,
            or_nothing: false,
        },
    ),
];

/// **Variables under the same prefix that the project's own scripts keep for themselves**: the
/// binary to run, where a benchmark lives. Set in the environment of the pvc those scripts start,
/// they are not switches and are not warned about.
const KEPT_BY_SCRIPTS: &[&str] = &["PVC_BIN", "PVC_EVAL_PYTHON", "PVC_GIAB_BENCH_DIR"];

/// `PVC_INDEL_READ_END` as its own parser reads it.
fn indel_read_end(value: &str) -> Result<(), String> {
    crate::read::indel_read_end::IndelReadEndSetting::parse(Some(value)).map(|_| ())
}

/// `PVC_INDEL_READ_END_LEFT` as its own parser reads it.
fn indel_read_end_left(value: &str) -> Result<(), String> {
    crate::read::indel_read_end::LeftEndCorrections::parse(Some(value)).map(|_| ())
}

impl Takes {
    /// Whether `value` is one this switch takes.
    fn takes(self, value: &str) -> bool {
        match self {
            Takes::Words(words) => words.contains(&value),
            Takes::Whole {
                from,
                to,
                or_nothing,
            } => {
                (or_nothing && value.is_empty())
                    || value
                        .parse::<u32>()
                        .is_ok_and(|number| (from..=to).contains(&number))
            }
            Takes::Number {
                from,
                to,
                ends_included,
                words,
            } => {
                words.contains(&value)
                    || value.parse::<f64>().is_ok_and(|number| {
                        // `inf` parses as a number, and no switch takes it.
                        if !number.is_finite() {
                            false
                        } else if ends_included {
                            number >= from && number <= to
                        } else {
                            number > from && number < to
                        }
                    })
            }
            Takes::OneRateOrFour => {
                let rates: Vec<Option<f64>> = value
                    .split(',')
                    .map(|rate| rate.trim().parse::<f64>().ok())
                    .collect();
                matches!(rates.len(), 1 | 4) && rates.iter().all(Option::is_some)
            }
            Takes::ReadBy(parse) => parse(value).is_ok(),
            Takes::Anything => true,
        }
    }

    /// What this switch takes, in words, for a refusal.
    fn in_words(self) -> String {
        let listed = |words: &[&str]| {
            words
                .iter()
                .map(|word| {
                    if word.is_empty() {
                        "nothing".to_owned()
                    } else {
                        format!("`{word}`")
                    }
                })
                .collect::<Vec<_>>()
                .join(", ")
        };
        match self {
            Takes::Words(words) => listed(words),
            Takes::Whole {
                from,
                to,
                or_nothing,
            } => format!(
                "a whole number from {from} to {to}{}",
                if or_nothing { ", or nothing" } else { "" }
            ),
            Takes::Number {
                from,
                to,
                ends_included,
                words,
            } => {
                let range = match (to.is_finite(), ends_included) {
                    (true, true) => format!("a number from {from} to {to}"),
                    (true, false) => format!("a number above {from} and below {to}"),
                    (false, true) => format!("a number, {from} or more"),
                    (false, false) => format!("a number above {from}"),
                };
                if words.is_empty() {
                    range
                } else {
                    format!("{range}, or {}", listed(words))
                }
            }
            Takes::OneRateOrFour => "one number, or four separated by commas".to_owned(),
            Takes::ReadBy(_) | Takes::Anything => String::new(),
        }
    }
}

/// **Every variable named `PVC_…` or `NG_…` set for this process**, with its value, in name order.
/// A value that is not text is given as the text nearest to it.
#[must_use]
pub fn set_in_the_environment() -> Vec<(String, String)> {
    let mut set: Vec<(String, String)> = std::env::vars_os()
        .map(|(name, value)| {
            (
                name.to_string_lossy().into_owned(),
                value.to_string_lossy().into_owned(),
            )
        })
        .filter(|(name, _)| name.starts_with("PVC_") || name.starts_with("NG_"))
        .collect();
    set.sort();
    set
}

/// **The variables as lines for the run's log**, one a variable, beside the command line's
/// options: `environment PVC_SHIFT_REACH = 60`.
#[must_use]
pub fn as_settings(set: &[(String, String)]) -> Vec<Setting> {
    set.iter()
        .map(|(name, value)| Setting {
            name: format!("environment {name}"),
            value: Some(value.clone()),
            typed: true,
        })
        .collect()
}

/// **Judge the variables before the command reads anything.**
///
/// Returns one warning for each `PVC_…` name that no switch of this pvc has. `NG_…` names are
/// recorded and not judged.
///
/// # Errors
///
/// The first variable whose value its switch does not take, with what the switch does take.
pub fn check(set: &[(String, String)]) -> Result<Vec<String>, String> {
    let mut warnings = Vec::new();
    for (name, value) in set {
        if !name.starts_with("PVC_") || KEPT_BY_SCRIPTS.contains(&name.as_str()) {
            continue;
        }
        let Some((_, takes)) = SWITCHES.iter().find(|(known, _)| known == name) else {
            warnings.push(format!(
                "the environment sets {name}={value}, and this pvc has no switch of that name, so \
                 it changes nothing in this run; a mistyped name, or a switch of another build{}",
                nearest_name(name)
                    .map(|near| format!(" (did you mean {near}?)"))
                    .unwrap_or_default()
            ));
            continue;
        };
        if takes.takes(value) {
            continue;
        }
        return Err(match takes {
            Takes::ReadBy(parse) => parse(value).err().unwrap_or_default(),
            other => format!(
                "the environment sets {name}={value}, which that switch does not take: it takes {}",
                other.in_words()
            ),
        });
    }
    Ok(warnings)
}

/// The switch whose name is one edit from `name` (a letter changed, dropped or added), where
/// there is exactly one.
fn nearest_name(name: &str) -> Option<&'static str> {
    let mut near = SWITCHES
        .iter()
        .map(|(known, _)| *known)
        .filter(|known| one_edit_apart(known.as_bytes(), name.as_bytes()));
    match (near.next(), near.next()) {
        (Some(only), None) => Some(only),
        _ => None,
    }
}

/// Whether `a` becomes `b` by changing, dropping or adding one byte.
fn one_edit_apart(a: &[u8], b: &[u8]) -> bool {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if long.len() - short.len() > 1 {
        return false;
    }
    let same_at_start = short
        .iter()
        .zip(long)
        .take_while(|(one, other)| one == other)
        .count();
    if short.len() == long.len() {
        same_at_start < short.len() && short[same_at_start + 1..] == long[same_at_start + 1..]
    } else {
        short[same_at_start..] == long[same_at_start + 1..]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
        pairs
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
            .collect()
    }

    /// **A value a switch does not take is refused before the run starts, and told what the
    /// switch takes.** Each of these ran until the switch was first read: `PVC_FOREIGN_SHARE=x`
    /// aborted `call-from-psps` in the hidden-duplication filter, after every record was called;
    /// `PVC_READ_STRAY_SITE=x` was read as `off`; `PVC_SHIFT_REACH=6o` as the default reach.
    #[test]
    fn a_value_a_switch_does_not_take_is_refused() {
        for (name, value, takes) in [
            ("PVC_FOREIGN_SHARE", "x", "`off`, `nocall`, `ref`"),
            ("PVC_READ_STRAY_SITE", "x", "above 0 and below 1, or `off`"),
            ("PVC_READ_STRAY_SITE", "1", "above 0 and below 1"),
            ("PVC_SHIFT_REACH", "6o", "a whole number from 1 to 2000"),
            ("PVC_SHIFT_REACH", "0", "a whole number from 1 to 2000"),
            (
                "PVC_SHIFT_PRIOR_PHRED",
                "sixty",
                "a number, 0 or more, or nothing, `off`",
            ),
            ("PVC_MIN_MAPQ", "300", "a whole number from 0 to 255"),
            ("PVC_FIXA", "ref-only", "`on`, `1`, `off`, `0`"),
            ("PVC_ARTIFACT_PRIOR", "0.1,0.2", "one number, or four"),
            ("PVC_LBQ_SNPS_ONLY", "yes", "nothing, `on`, `off`"),
            ("PVC_INDEL_READ_END", "reed", "names no setting"),
            ("PVC_EXP_PARTIAL", "off", "`0`, `1`"),
        ] {
            let refused = check(&set(&[(name, value)]))
                .expect_err(&format!("{name}={value} must be refused"));
            assert!(
                refused.contains(&format!("{name}={value}")) && refused.contains(takes),
                "{refused}"
            );
        }
    }

    /// **The test suite runs with no `PVC_*` variable set.**
    ///
    /// The tests that run a whole command inside the test process (those of
    /// `call-from-alignments`, `call-from-psps`, `generate-psps`, `estimate-parameters`, the
    /// comparisons of the two calling modes and the recorded digests) reach the code that reads
    /// the caller's switches from the environment, each once a process. With one set in the
    /// shell that started the suite, those tests test the caller under that switch: some fail
    /// far from the cause, and the rest pass for a caller that is not the default one. A test
    /// cannot take a variable away from its own process safely, because other tests are
    /// reading the environment on other threads. So the suite says it, here, by name.
    ///
    /// The tests that run the `pvc` binary are not concerned: they take every `PVC_*` variable
    /// out of the child's environment (`tests/call_from_psps_recorded_settings.rs`) or the ones
    /// they set (`tests/inbreeding_segments.rs`).
    #[test]
    fn the_tests_run_with_no_switch_set() {
        let set: Vec<String> = std::env::vars_os()
            .map(|(name, _)| name.to_string_lossy().into_owned())
            .filter(|name| name.starts_with("PVC_"))
            .collect();
        assert!(
            set.is_empty(),
            "the test suite was started with {} set. The tests that run a whole command in this \
             process read these switches, so their results are those of the caller under them, \
             not of the default caller. Unset {} and run the suite again.",
            set.join(", "),
            if set.len() == 1 { "it" } else { "them" },
        );
    }

    /// **The values in use pass**: every value the comparison runs of December 2026 gave these
    /// switches, and each switch's documented ones.
    #[test]
    fn the_values_the_switches_take_pass() {
        let taken = set(&[
            ("PVC_READ_STRAY", "on"),
            ("PVC_READ_STRAY", "off"),
            ("PVC_INDEL_READ_END", "reads"),
            ("PVC_INDEL_READ_END", "on"),
            ("PVC_INDEL_READ_END", "one-base"),
            ("PVC_INDEL_READ_END", "reads-only"),
            ("PVC_INDEL_READ_END", "off"),
            ("PVC_INDEL_READ_END_LEFT", "off"),
            ("PVC_INDEL_READ_END_LEFT", "ground"),
            ("PVC_INDEL_READ_END_LEFT", "fit"),
            ("PVC_INDEL_READ_END_LEFT", "ground+fit"),
            ("PVC_INDEL_READ_END_LOG", "each"),
            ("PVC_LBQ_SNPS_ONLY", "on"),
            ("PVC_LBQ_SNPS_ONLY", "off"),
            ("PVC_MIN_MAPQ", "5"),
            ("PVC_MATE_OVERLAP", "fragment-posterior"),
            ("PVC_MATE_OVERLAP", "fragment"),
            ("PVC_MATE_OVERLAP", "sum"),
            ("PVC_CLIP_MISMATCH", "confirmed"),
            ("PVC_SHIFT_REACH", "60"),
            ("PVC_SHIFT_REACH", "2000"),
            ("PVC_SHIFT_MIN_SPAN", "8"),
            ("PVC_SHIFT_PRIOR_PHRED", "40"),
            ("PVC_SHIFT_PRIOR_PHRED", "off"),
            ("PVC_SHIFT_RESTORE", "on"),
            ("PVC_SHIFT_RESTORE", "off"),
            ("PVC_FIXA", "off"),
            ("PVC_FIXA_SPREAD", "12.5"),
            ("PVC_READ_STRAY_SITE", "0.03"),
            ("PVC_READ_STRAY_SITE", "off"),
            ("PVC_READ_STRAY_FOREIGN_Q", "0"),
            ("PVC_FOREIGN_GATE", "0.5"),
            ("PVC_FOREIGN_SHARE", "nocall"),
            ("PVC_ARTIFACT_PRIOR", "0.01"),
            ("PVC_ARTIFACT_PRIOR", "0.01, 0.02,0.03,0.04"),
            ("PVC_AUTOZYGOSITY", "off"),
            ("PVC_AUTOZYGOSITY", ""),
            ("PVC_AUTOZYGOSITY_PRIOR", "not_inbred"),
            ("PVC_SOFTCLIP", "capped"),
            ("PVC_SOFTCLIP_ENDS", "five"),
            ("PVC_ARTIFACT_DUMP", "/some/where.tsv"),
            (
                "NG_TRACT_DISCOVERY",
                "anything: recorded, judged where it is read",
            ),
        ]);
        assert_eq!(check(&taken), Ok(Vec::new()));
    }

    /// **A `PVC_…` name no switch has is warned about, with the switch it is one letter from**; a
    /// script's own variable is not.
    #[test]
    fn a_name_no_switch_has_is_warned_about() {
        // Built from two pieces so that the scan below does not read it as a switch of pvc's.
        let mistyped = format!("{}_SHIFT_REACHH", "PVC");
        let of_another_build = format!("{}_CLIP_INDEL", "PVC");
        let warnings = check(&set(&[
            (&mistyped, "60"),
            (&of_another_build, "on"),
            ("PVC_BIN", "target/release/pvc"),
        ]))
        .expect("a name is not a refusal");
        assert_eq!(warnings.len(), 2, "{warnings:?}");
        assert!(
            warnings[0].contains("PVC_SHIFT_REACHH=60")
                && warnings[0].contains("did you mean PVC_SHIFT_REACH?"),
            "{}",
            warnings[0]
        );
        assert!(
            warnings[1].contains("no switch of that name") && !warnings[1].contains("did you mean"),
            "{}",
            warnings[1]
        );
    }

    /// **The table refuses what the switch's own reader stops on, and takes what that reader
    /// takes.** Each value here passed the table and then met a reader that read it otherwise
    /// (review `coverage_and_remainder_2026-12-24.md`): an infinite prior, which
    /// `read::shift_check::shift_prior_of` refuses with a panic at the first read prepared; `-0`,
    /// which the table read as the whole number 0 and `PVC_MIN_MAPQ`'s reader, parsing a `u8`,
    /// stopped on, and `PVC_SOFTCLIP_MIN_MATCH`'s, parsing a `usize`, read as unset (1, not 0).
    /// And the three shift switches read an empty value as unset, which the table refused.
    #[test]
    fn the_table_reads_a_value_as_its_switch_does() {
        for (name, value) in [
            ("PVC_SHIFT_PRIOR_PHRED", "inf"),
            ("PVC_SHIFT_PRIOR_PHRED", "1e999"),
            ("PVC_MIN_MAPQ", "-0"),
            ("PVC_SOFTCLIP_MIN_MATCH", "-0"),
        ] {
            assert!(
                check(&set(&[(name, value)])).is_err(),
                "{name}={value} must be refused: its reader does not take it"
            );
        }
        let taken = set(&[
            ("PVC_SHIFT_MIN_SPAN", ""),
            ("PVC_SHIFT_PRIOR_PHRED", ""),
            ("PVC_SHIFT_REACH", ""),
            ("PVC_MIN_MAPQ", "+5"),
            ("PVC_MIN_MAPQ", "007"),
        ]);
        assert_eq!(check(&taken), Ok(Vec::new()));
    }

    /// **Each variable set becomes a line of the log**, named so that it cannot be taken for an
    /// option of the command line.
    #[test]
    fn each_variable_set_is_a_setting_of_the_log() {
        let settings = as_settings(&set(&[("PVC_SHIFT_REACH", "60")]));
        assert_eq!(
            settings,
            vec![Setting {
                name: "environment PVC_SHIFT_REACH".to_owned(),
                value: Some("60".to_owned()),
                typed: true,
            }]
        );
    }

    /// Every `PVC_…` name that opens a string literal somewhere under `src/`, outside this file.
    fn names_in_the_sources() -> std::collections::BTreeSet<String> {
        fn visit(directory: &std::path::Path, names: &mut std::collections::BTreeSet<String>) {
            for entry in std::fs::read_dir(directory).expect("src/ lists") {
                let path = entry.expect("an entry").path();
                if path.is_dir() {
                    visit(&path, names);
                    continue;
                }
                if path.extension().is_none_or(|extension| extension != "rs")
                    || path.ends_with("cli/environment_switches.rs")
                {
                    continue;
                }
                let text = std::fs::read_to_string(&path).expect("a source file reads");
                let opening = "\"PVC_";
                for (at, _) in text.match_indices(opening) {
                    let name: String = text[at + 1..]
                        .chars()
                        .take_while(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == '_')
                        .collect();
                    if name.len() > "PVC_".len() {
                        names.insert(name);
                    }
                }
            }
        }
        let mut names = std::collections::BTreeSet::new();
        visit(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src"),
            &mut names,
        );
        names
    }

    /// **The table and the code name the same switches.** A switch read somewhere under `src/`
    /// with no row here would be warned about as unknown while it acts; a row for a switch the
    /// code no longer reads would let a dead name pass in silence.
    #[test]
    fn the_table_names_the_switches_the_code_reads() {
        let in_the_code = names_in_the_sources();
        let in_the_table: std::collections::BTreeSet<String> = SWITCHES
            .iter()
            .map(|(name, _)| (*name).to_owned())
            .collect();
        assert_eq!(
            in_the_table, in_the_code,
            "left: the table of this module; right: the names in string literals under src/"
        );
        assert!(
            SWITCHES.windows(2).all(|pair| pair[0].0 < pair[1].0),
            "the table is in name order, one row a switch"
        );
    }
}
