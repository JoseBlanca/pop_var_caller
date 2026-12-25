//! **What a run records about itself**: the command line that invoked it and the time it ran, for
//! the `##commandline` VCF header line and a psp's provenance block.
//!
//! Copied unchanged from production's `pop_var_caller::common` when production was deleted: ng's
//! commands had been calling production's copies.

use std::ffi::OsString;
use std::time::{SystemTime, UNIX_EPOCH};

/// **The commit this pvc was built from**, which a psp file records as the build that wrote it.
///
/// The last commit that changed anything the binary is compiled from (the sources, the
/// dependencies' versions, the toolchain), so a commit of documents or scripts alone does not
/// change it. Followed by `-dirty` where one of those files had an uncommitted change when the
/// binary was built: such a build cannot be rebuilt from the commit alone. `unknown` where the
/// build could not ask git.
///
/// Set by `build.rs`, which says how the answer reaches it.
pub const BUILD_COMMIT: &str = env!("POP_VAR_CALLER_SOURCE_COMMIT");

/// Reconstruct the invoking process's command line as a single
/// space-joined string suitable for `WriterProvenance.command_line`
/// / VCF `##commandline=`. Lossy-UTF-8 for non-Unicode argv entries.
pub(crate) fn current_command_line() -> String {
    std::env::args_os()
        .map(|a: OsString| a.to_string_lossy().into_owned())
        .collect::<Vec<_>>()
        .join(" ")
}

/// Format the current UTC time as a TOML-compatible RFC3339 string
/// (`YYYY-MM-DDTHH:MM:SSZ`). Done by hand so we don't pull in a date
/// crate just for this one call; uses Howard Hinnant's civil-date
/// algorithm ([`civil_from_days`]) to turn days-since-epoch into
/// (year, month, day).
pub(crate) fn rfc3339_now() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let days = (secs / 86_400) as i64;
    let sod = secs % 86_400;
    let (y, m, d) = civil_from_days(days);
    let h = sod / 3600;
    let min = (sod % 3600) / 60;
    let s = sod % 60;
    format!("{y:04}-{m:02}-{d:02}T{h:02}:{min:02}:{s:02}Z")
}

/// Howard Hinnant's `civil_from_days` — translate days-since-epoch
/// (1970-01-01 = 0) into a proleptic Gregorian (year, month, day).
/// Verified by external reference; see
/// <http://howardhinnant.github.io/date_algorithms.html>.
fn civil_from_days(z: i64) -> (i64, u32, u32) {
    let z = z + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64; // [0, 146096]
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365; // [0, 399]
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100); // [0, 365]
    let mp = (5 * doy + 2) / 153; // [0, 11]
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32; // [1, 31]
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32; // [1, 12]
    let y = if m <= 2 { y + 1 } else { y };
    (y, m, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn civil_from_days_matches_known_dates() {
        // Unix epoch
        assert_eq!(civil_from_days(0), (1970, 1, 1));
        // 1970-12-31 (day 364, 1970 is not a leap year)
        assert_eq!(civil_from_days(364), (1970, 12, 31));
        // 2000-01-01 (day 10957 since epoch, common Y2K test)
        assert_eq!(civil_from_days(10957), (2000, 1, 1));
        // 2024-02-29 — leap day
        assert_eq!(civil_from_days(19782), (2024, 2, 29));
    }

    /// The build's commit is a whole commit id, with `-dirty` after it or not, or the word
    /// `unknown`: never empty, and never text that could not be one line of a psp header.
    #[test]
    fn the_build_commit_is_a_commit_id_or_unknown() {
        let id = BUILD_COMMIT.strip_suffix("-dirty").unwrap_or(BUILD_COMMIT);
        let is_a_commit_id = id.len() == 40 && id.bytes().all(|byte| byte.is_ascii_hexdigit());
        assert!(
            is_a_commit_id || BUILD_COMMIT == "unknown",
            "the build recorded {BUILD_COMMIT:?}"
        );
    }

    #[test]
    fn rfc3339_now_parses_as_toml_datetime() {
        let s = rfc3339_now();
        let _: toml::value::Datetime = s.parse().expect("must parse as toml Datetime");
    }

    /// **This build's own record is one of the three forms a psp can hold**
    /// (`run_streaming.md` §6.1): 40 hexadecimal digits, the same followed by `-dirty`, or
    /// `unknown`. What `scripts/source_commit.sh` prints in each case is checked in
    /// `tests/source_commit.rs`.
    #[test]
    fn the_commit_this_build_records_is_one_of_the_three_forms() {
        let commit = BUILD_COMMIT.strip_suffix("-dirty").unwrap_or(BUILD_COMMIT);
        let is_a_commit = commit.len() == 40
            && commit
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte));
        assert!(
            is_a_commit || BUILD_COMMIT == "unknown",
            "this build records {BUILD_COMMIT:?}"
        );
    }
}
