//! **The commit a build records, as `scripts/source_commit.sh` works it out**
//! (`doc/devel/ng/spec/run_streaming.md` §6.1, "The build that wrote the file").
//!
//! A psp records the build that wrote it in one of three forms: a commit, a commit followed by
//! `-dirty`, or `unknown`. The script gives the first two and fails where git cannot answer,
//! which is what makes `build.rs` record the third. It is run here in a small repository of its
//! own, so that what is checked is the script's rule and not the state of this checkout.

use std::path::Path;
use std::process::{Command, Output};

/// Run `git` with `arguments` in `directory`; it must succeed. What it printed, trimmed.
fn git(directory: &Path, arguments: &[&str]) -> String {
    let output = Command::new("git")
        .args([
            "-c",
            "user.name=a test",
            "-c",
            "user.email=test@example.org",
        ])
        .args(arguments)
        .current_dir(directory)
        .output()
        .expect("git starts");
    assert!(
        output.status.success(),
        "git {} failed:\n{}",
        arguments.join(" "),
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8_lossy(&output.stdout).trim().to_owned()
}

/// Run the copy of the script that lies in `project`. Git looks for a repository no higher
/// than `project`'s parent, so a repository the temporary directory happens to lie in is not
/// found.
fn the_script_in(project: &Path) -> Output {
    Command::new("sh")
        .arg(project.join("scripts/source_commit.sh"))
        .env(
            "GIT_CEILING_DIRECTORIES",
            project.parent().expect("a parent directory"),
        )
        .output()
        .expect("sh starts")
}

/// What the script printed, for a run that must succeed.
fn printed_by(output: &Output) -> String {
    assert!(
        output.status.success(),
        "the script failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8_lossy(&output.stdout).into_owned()
}

/// A directory `project/` in `here` holding a copy of this tree's script, one source file and
/// one document, not yet a repository.
fn a_project_in(here: &Path) -> std::path::PathBuf {
    let project = here.join("project");
    for directory in ["scripts", "src", "doc"] {
        std::fs::create_dir_all(project.join(directory)).expect("a directory");
    }
    std::fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("scripts/source_commit.sh"),
        project.join("scripts/source_commit.sh"),
    )
    .expect("the script is copied");
    std::fs::write(project.join("src/lib.rs"), "// a source\n").expect("a source");
    std::fs::write(project.join("doc/notes.md"), "notes\n").expect("a document");
    project
}

/// **The three forms, and what moves the commit.**
///
/// - The commit is the last one that changed a source, written as its 40 hexadecimal digits.
/// - A later commit of a document alone does not move it.
/// - An uncommitted change to a source adds `-dirty`; an uncommitted change to a document, or a
///   new file git does not track, adds nothing.
/// - Outside a repository the script prints nothing and fails, and `build.rs` then records
///   `unknown`.
#[test]
fn the_script_prints_the_last_commit_of_the_sources_and_marks_uncommitted_changes() {
    let kept = tempfile::tempdir().expect("a temporary directory");
    let project = a_project_in(kept.path());

    // No repository: nothing printed, and a failing exit status.
    let outside = the_script_in(&project);
    assert!(!outside.status.success(), "no repository, so no answer");
    assert_eq!(String::from_utf8_lossy(&outside.stdout), "");

    git(&project, &["init", "--quiet"]);
    git(&project, &["add", "."]);
    git(&project, &["commit", "--quiet", "-m", "the sources"]);
    let of_the_sources = git(&project, &["rev-parse", "HEAD"]);
    assert_eq!(of_the_sources.len(), 40, "git names a commit by 40 digits");
    assert_eq!(
        printed_by(&the_script_in(&project)),
        format!("{of_the_sources}\n"),
        "the whole commit, on one line"
    );

    // A commit of a document alone.
    std::fs::write(project.join("doc/notes.md"), "more notes\n").expect("a document");
    git(&project, &["commit", "--quiet", "-am", "notes"]);
    assert_ne!(git(&project, &["rev-parse", "HEAD"]), of_the_sources);
    assert_eq!(
        printed_by(&the_script_in(&project)),
        format!("{of_the_sources}\n"),
        "a commit that changes no source does not move the recorded commit"
    );

    // Uncommitted changes that are not to a tracked source.
    std::fs::write(project.join("doc/notes.md"), "notes again\n").expect("a document");
    std::fs::write(project.join("src/new.rs"), "// not tracked\n").expect("a new file");
    assert_eq!(
        printed_by(&the_script_in(&project)),
        format!("{of_the_sources}\n"),
        "a changed document and an untracked file do not make the build dirty"
    );

    // An uncommitted change to a source.
    std::fs::write(project.join("src/lib.rs"), "// a source, changed\n").expect("a source");
    assert_eq!(
        printed_by(&the_script_in(&project)),
        format!("{of_the_sources}-dirty\n"),
    );

    // Committed, the change is the new commit of the sources.
    git(
        &project,
        &["commit", "--quiet", "-m", "a change", "src/lib.rs"],
    );
    let of_the_change = git(&project, &["rev-parse", "HEAD"]);
    assert_eq!(
        printed_by(&the_script_in(&project)),
        format!("{of_the_change}\n"),
    );
}
