//! Tells the compiler which commit this build is made from, so that a psp file can record the
//! build that wrote it (`BUILD_COMMIT`, `src/cli/provenance.rs`; spec `run_streaming.md` §6.1).
//!
//! The answer is the last commit that changed anything the binary is compiled from, with
//! `-dirty` after it when one of those files has an uncommitted change. It comes from
//! `scripts/source_commit.sh`, by one of two routes:
//!
//! - **`POP_VAR_CALLER_SOURCE_COMMIT`, where it is set.** `scripts/dev.sh` runs the script on the
//!   host and sets the variable for the container, because a build in the container often cannot
//!   ask git: a worktree's repository lies outside the directory the container mounts. Cargo
//!   runs this file again only when the variable's value changes, so a commit that touches no
//!   source rebuilds nothing.
//! - **The script, run from here, otherwise** (`cargo` on the host). This file then runs again
//!   when a source changes and when the checked-out commit moves, and cargo rebuilds the crate
//!   each time, also after a commit that touched no source.
//!
//! Where neither gives an answer the build records `unknown` and does not fail.

use std::path::Path;
use std::process::Command;

/// The variable `scripts/dev.sh` sets, and the name the crate reads the answer under.
const VARIABLE: &str = "POP_VAR_CALLER_SOURCE_COMMIT";

/// What the binary is compiled from: the list `scripts/source_commit.sh` asks git about.
const SOURCES: &[&str] = &[
    "src",
    "Cargo.toml",
    "Cargo.lock",
    "rust-toolchain.toml",
    ".cargo",
    "vendor",
    "tools",
];

fn main() {
    println!("cargo:rerun-if-env-changed={VARIABLE}");
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=scripts/source_commit.sh");

    let handed_in = std::env::var(VARIABLE)
        .ok()
        .map(|value| value.trim().to_owned())
        .filter(|value| !value.is_empty());
    let commit = match handed_in {
        Some(commit) => commit,
        None => {
            // No one handed the answer in, so it has to follow the tree: an edit changes
            // whether the build is `-dirty`, and a commit changes which commit it is.
            for source in SOURCES {
                println!("cargo:rerun-if-changed={source}");
            }
            if let Some(head_log) = git_path("logs/HEAD") {
                println!("cargo:rerun-if-changed={head_log}");
            }
            asked_of_the_script().unwrap_or_else(|| "unknown".to_owned())
        }
    };
    println!("cargo:rustc-env={VARIABLE}={commit}");
}

/// What `scripts/source_commit.sh` prints, `None` where it fails or prints something that is not
/// one line of a commit.
fn asked_of_the_script() -> Option<String> {
    let output = Command::new("sh")
        .arg(Path::new("scripts").join("source_commit.sh"))
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let printed = String::from_utf8(output.stdout).ok()?;
    let commit = printed.trim();
    let is_a_commit = !commit.is_empty()
        && commit
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-');
    is_a_commit.then(|| commit.to_owned())
}

/// Where git keeps `file` for this checkout (a worktree keeps its own `HEAD` log), `None` where
/// git cannot say.
fn git_path(file: &str) -> Option<String> {
    let output = Command::new("git")
        .args(["rev-parse", "--git-path", file])
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let path = String::from_utf8(output.stdout).ok()?;
    let path = path.trim();
    (!path.is_empty()).then(|| path.to_owned())
}
