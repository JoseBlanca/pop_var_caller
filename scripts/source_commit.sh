#!/bin/sh
# Print the commit a pvc built from this tree is built from, for the binary to carry.
#
# What is printed: the last commit that changed anything the binary is compiled from, with
# "-dirty" after it when one of those files has a change that is not committed. A commit that
# touches only documents, scripts, tests or benchmarks does not move it, so such a commit does
# not force a rebuild; checking the printed commit out gives the sources of the build.
#
# Exits 1 and prints nothing where git cannot answer (no git, no repository, a worktree whose
# repository is not reachable from inside a container). build.rs then records "unknown".
#
# Two callers: scripts/dev.sh, on the host, which hands the answer to the container build in
# POP_VAR_CALLER_SOURCE_COMMIT; and build.rs, when that variable is not set.

project_dir="$(cd "$(dirname "$0")/.." && pwd)" || exit 1

# Everything the binary is compiled from. Untracked files are not looked at: a new source file
# is only compiled once a tracked file names it, and that file then shows as changed.
set -- src build.rs Cargo.toml Cargo.lock rust-toolchain.toml .cargo vendor tools

commit="$(git -C "$project_dir" log -1 --format=%H -- "$@" 2>/dev/null)" || exit 1
[ -n "$commit" ] || exit 1

changed="$(git -C "$project_dir" status --porcelain --untracked-files=no -- "$@" 2>/dev/null)" || exit 1
if [ -n "$changed" ]; then
    printf '%s-dirty\n' "$commit"
else
    printf '%s\n' "$commit"
fi
