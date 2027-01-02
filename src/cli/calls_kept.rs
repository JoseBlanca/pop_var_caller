//! **What a run leaves when it stops after calling has ended, and how it is told to the user.**
//!
//! Calling a large cohort takes hours or days. The steps after it — the hidden-duplication
//! filter, genotype refinement and the writing of the VCF — can still fail: a full disk, a window
//! over its memory budget, a killed process. From the moment calling ends, the run's scratch
//! directory holds everything those steps read ([`crate::run::paralog_filter::resume`]), so it is
//! kept, and the error says which `pvc resume-calling` command finishes the run.
//!
//! Spec: `doc/devel/ng/spec/command_line.md` §7.5.
use std::fmt;
use std::path::{Path, PathBuf};

use crate::run::paralog_filter::ParalogFilterError;
use crate::run::paralog_filter::spill::SpillError;
use crate::vcf::writer::is_standard_output;

/// What is left of the calling when a step after it fails. **Its text opens the run's error**, and
/// the cause follows it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CallsAfterAFailure {
    /// The scratch directory holds the finished calling.
    Kept {
        /// The command that finishes the run.
        resume: String,
    },
    /// The scratch directory holds the finished calling, but its bytes are not the ones written.
    /// **Kept all the same**: a disk or a network can return wrong bytes once and right ones the
    /// next time, and reading them again costs little beside calling again.
    KeptButDamaged {
        /// The scratch directory.
        scratch: PathBuf,
        /// The command that reads it again.
        resume: String,
    },
    /// What resuming needs could not be written when calling ended, so nothing is kept.
    Lost,
}

impl CallsAfterAFailure {
    /// What is left after `error` stopped a run whose scratch directory is `scratch`, `None` where
    /// the directory holds no resume point.
    #[must_use]
    pub fn of(
        error: &ParalogFilterError,
        scratch: Option<&Path>,
        output: &Path,
        log: &Path,
    ) -> Self {
        let Some(scratch) = scratch else {
            return Self::Lost;
        };
        let resume = the_resume_command(scratch, output, log);
        if the_stored_calls_are_damaged(error) {
            Self::KeptButDamaged {
                scratch: scratch.to_path_buf(),
                resume,
            }
        } else {
            Self::Kept { resume }
        }
    }
}

impl fmt::Display for CallsAfterAFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Kept { resume } => write!(
                f,
                "calling finished, but a later step failed. The calls are kept: once the cause \
                 below is solved, finish the run without calling again with `{resume}`. The cause"
            ),
            Self::KeptButDamaged { scratch, resume } => write!(
                f,
                "calling finished, but the calls stored in `{}` could not be read back as they \
                 were written. Check that disk, then try `{resume}`, which reads them again; if \
                 it stops in the same way the samples have to be called again. The cause",
                scratch.display()
            ),
            Self::Lost => f.write_str(
                "calling finished, but a later step failed, and the calls are lost because what \
                 resuming the run needs could not be written when calling ended. The cause",
            ),
        }
    }
}

/// Whether `error` says that the stored calls hold other bytes than the ones written, as opposed
/// to a disk that refused to read them or a failure elsewhere.
fn the_stored_calls_are_damaged(error: &ParalogFilterError) -> bool {
    let mut next: Option<&(dyn std::error::Error + 'static)> = Some(error);
    let mut read_from_the_spill = false;
    while let Some(this) = next {
        if this.is::<std::io::Error>() {
            return false;
        }
        read_from_the_spill |= this.is::<SpillError>();
        next = this.source();
    }
    read_from_the_spill
}

/// **The `pvc resume-calling` command that finishes a run** from `scratch`, written so that it
/// runs as printed: absolute paths, quoted for a shell where they need it; `--force` where the
/// VCF is already there, which the run was told to replace; a log of its own, so that the stopped
/// run's is not overwritten and a killed run's is not in the way; and the stopped run's threads
/// where it did not use every core.
#[must_use]
pub fn the_resume_command(scratch: &Path, output: &Path, log: &Path) -> String {
    let mut command = format!(
        "pvc resume-calling --scratch-dir {} --output {}",
        for_a_shell(&absolute(scratch)),
        if is_standard_output(output) {
            "-".to_owned()
        } else {
            for_a_shell(&absolute(output))
        }
    );
    if !is_standard_output(output) && output.exists() {
        command.push_str(" --force");
    }
    command.push_str(" --log ");
    command.push_str(&for_a_shell(&absolute(&a_log_for_the_resumed_run(log))));
    let threads = rayon::current_num_threads();
    if std::thread::available_parallelism().is_ok_and(|cores| cores.get() != threads) {
        command.push_str(&format!(" --threads {threads}"));
    }
    command
}

/// A log beside `log` that is not there yet: `calls.resumed.log`, then `calls.resumed-2.log` and so
/// on, for a run whose log is `calls.log` or any of these.
fn a_log_for_the_resumed_run(log: &Path) -> PathBuf {
    let stem = log
        .file_stem()
        .map_or_else(|| "pvc_calls".into(), |stem| stem.to_string_lossy());
    let first_run = match stem.rsplit_once(".resumed") {
        Some((before, after))
            if after.is_empty()
                || after
                    .strip_prefix('-')
                    .is_some_and(|number| number.parse::<u32>().is_ok()) =>
        {
            before
        }
        _ => &stem,
    };
    let named = |ending: &str| log.with_file_name(format!("{first_run}.resumed{ending}.log"));
    std::iter::once(named(""))
        .chain((2_u32..).map(|number| named(&format!("-{number}"))))
        .find(|candidate| !candidate.exists())
        .unwrap_or_else(|| named(""))
}

/// `path` from the root, so that the command works from any directory; as given where the working
/// directory cannot be read.
fn absolute(path: &Path) -> PathBuf {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf())
}

/// `path` as one word of a shell command.
fn for_a_shell(path: &Path) -> String {
    let path = path.to_string_lossy();
    let plain = |c: char| c.is_alphanumeric() || "/._-+,:@%=".contains(c);
    if !path.is_empty() && path.chars().all(plain) {
        path.into_owned()
    } else {
        format!("'{}'", path.replace('\'', r"'\''"))
    }
}

#[cfg(test)]
mod tests;
