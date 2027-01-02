use super::*;
use crate::run::paralog_filter::{PassTwoError, SpillFileError};

/// **The command names every path from the root, and quotes the ones a shell would split.**
#[test]
fn the_command_runs_as_printed() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let here = directory.path();
    let command = the_resume_command(
        &here.join("pvc_tmp_ab"),
        &here.join("my calls.vcf"),
        &here.join("calls.log"),
    );
    let here = here.display();
    assert!(
        command.starts_with(&format!(
            "pvc resume-calling --scratch-dir {here}/pvc_tmp_ab --output '{here}/my calls.vcf' \
             --log {here}/calls.resumed.log"
        )),
        "{command}"
    );
    assert!(!command.contains("--force"), "{command}");

    let relative = the_resume_command(Path::new("pvc_tmp_ab"), Path::new("-"), Path::new("a.log"));
    let working = std::env::current_dir().expect("a working directory");
    assert!(
        relative.starts_with(&format!(
            "pvc resume-calling --scratch-dir {}/pvc_tmp_ab --output - --log ",
            working.display()
        )),
        "{relative}"
    );
    assert_eq!(for_a_shell(Path::new("it's")), r"'it'\''s'");
}

/// **A VCF that is already there is one the stopped run was told to replace**, so the command
/// replaces it too instead of being refused.
#[test]
fn the_command_replaces_a_vcf_that_is_there() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let output = directory.path().join("calls.vcf");
    std::fs::write(&output, b"an older run's calls").expect("the older VCF");
    let command = the_resume_command(directory.path(), &output, Path::new("calls.log"));
    assert!(command.contains("calls.vcf --force --log"), "{command}");
}

/// **Each resumed run has a log of its own**, however many times the run is resumed.
#[test]
fn each_resumed_run_has_its_own_log() {
    let directory = tempfile::tempdir().expect("a temporary directory");
    let log = directory.path().join("calls.log");
    let mut used = vec![log.clone()];
    for expected in [
        "calls.resumed.log",
        "calls.resumed-2.log",
        "calls.resumed-3.log",
    ] {
        let last = used.last().expect("a log");
        std::fs::write(last, b"a log").expect("the log of the run before");
        let next = a_log_for_the_resumed_run(last);
        assert_eq!(next, directory.path().join(expected));
        used.push(next);
    }
}

/// **Calls that read back wrong are told apart from a disk that did not read**: only the first may
/// mean that the samples have to be called again.
#[test]
fn damaged_calls_are_told_apart_from_a_failed_read() {
    let reading = |source| {
        ParalogFilterError::Scoring(PassTwoError::Spill(SpillFileError::Read {
            path: PathBuf::from("spill"),
            source,
        }))
    };
    let of = |error: &ParalogFilterError| {
        CallsAfterAFailure::of(
            error,
            Some(Path::new("/scratch")),
            Path::new("calls.vcf"),
            Path::new("calls.log"),
        )
    };
    let damaged = reading(SpillError::Truncated { field: "position" });
    assert!(matches!(
        of(&damaged),
        CallsAfterAFailure::KeptButDamaged { .. }
    ));
    let not_read = reading(SpillError::Read {
        field: "position",
        source: std::io::Error::other("input/output error"),
    });
    assert!(matches!(of(&not_read), CallsAfterAFailure::Kept { .. }));
    assert_eq!(
        CallsAfterAFailure::of(&not_read, None, Path::new("c.vcf"), Path::new("c.log")),
        CallsAfterAFailure::Lost
    );
}
