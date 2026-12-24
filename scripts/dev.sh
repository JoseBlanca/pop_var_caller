#!/usr/bin/env bash
# Open a shell (or run a command) inside the project's development container.
#
# Usage:
#   ./scripts/dev.sh                 # interactive bash
#   ./scripts/dev.sh cargo test      # run a one-off command
#
# The project directory is bind-mounted at the same absolute path inside the
# container as on the host. Keeping paths identical avoids surprises with
# tools that embed cwd into state files (Claude auto-memory, cargo target
# fingerprints, editor configs).
#
# $HOME/genomes is additionally bind-mounted read-only when it exists, so
# benchmark references resolve inside the container at their host paths.
# Override the location with DEV_GENOMES_DIR; add one more path with
# DEV_EXTRA_MOUNT.
#
# Supported runtimes (picked in this order):
#   1. podman          — Linux dev box (rootless OK).
#   2. container       — Apple's container CLI on macOS
#                        (https://github.com/apple/container).
set -euo pipefail

IMAGE="${IMAGE:-pop-var-caller-dev}"
PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"

if command -v podman >/dev/null 2>&1; then
    RUNTIME=podman
elif command -v container >/dev/null 2>&1; then
    RUNTIME=container
    # Apple container needs its apiserver running; fail loudly if it isn't.
    if ! container system status >/dev/null 2>&1; then
        echo "Error: Apple 'container' apiserver is not running." >&2
        echo "Start it once per boot with:  container system start" >&2
        exit 1
    fi
else
    # **Not every machine that runs this project has a container runtime**, and rick — the Linux
    # box the archive walks run on — is one of them. Say what to do instead rather than only what
    # is missing, and do not quietly fall through to running the command on the host: the whole
    # point of this wrapper is that a build cannot write outside the project tree, and a silent
    # fallback would remove that guarantee exactly when nobody is looking for it.
    cat >&2 <<'NO_RUNTIME'
Error: no container runtime on PATH — looked for 'podman' and Apple's 'container'.

This wrapper exists to keep builds from writing outside the project tree, so it will not
run your command on the host for you. On a machine with no runtime, run cargo directly:

    cargo build --release --example <name>

Two differences to expect when you do:

  * the binary lands in  target/release/...  and not  target-container/release/...
    (the container build sets CARGO_TARGET_DIR to the second). Scripts that look for a
    built binary check both and take the newer.
  * cargo will write to ~/.cargo and ~/.rustup as usual, which the container run does not.

To get the sandbox back, install podman (Linux) or Apple's container CLI (macOS):
https://github.com/apple/container
NO_RUNTIME
    exit 1
fi

image_exists() {
    case "$RUNTIME" in
        podman)    podman image exists "$IMAGE" ;;
        container) container image inspect "$IMAGE" >/dev/null 2>&1 ;;
    esac
}

if ! image_exists; then
    "$RUNTIME" build -t "$IMAGE" -f "$PROJECT_DIR/Containerfile" "$PROJECT_DIR"
fi

# Podman needs the :z SELinux relabel suffix on RHEL/Fedora hosts; Apple
# container uses virtio-fs and has no equivalent (the suffix is rejected).
MOUNT_SPEC="$PROJECT_DIR:$PROJECT_DIR"
[[ "$RUNTIME" == podman ]] && MOUNT_SPEC="$MOUNT_SPEC:z"

# Read-only bind mounts for data that lives outside the project tree.
# Same path inside the container as on the host, matching the convention
# used for the project mount.
#
# They stay **read-only** on purpose: the sandbox property worth keeping
# is not "the container sees only the project" but "the container can
# only *write* to the project". Reference genomes are read, never
# written, so `ro` costs nothing and preserves that guarantee.
EXTRA_MOUNTS=()
add_ro_mount() {
    local path="$1"
    local opts="ro"
    [[ "$RUNTIME" == podman ]] && opts="${opts},z"
    EXTRA_MOUNTS+=(-v "${path}:${path}:${opts}")
}

# Reference genomes are mounted by default when present. Benchmark
# configs point at $HOME/genomes/... (e.g. benchmarks/tomato1's
# S_lycopersicum_chromosomes.4.00.fa), so requiring an env var to reach
# them made every reference-touching run a two-step affair.
DEV_GENOMES_DIR="${DEV_GENOMES_DIR:-$HOME/genomes}"
[[ -d "$DEV_GENOMES_DIR" ]] && add_ro_mount "$DEV_GENOMES_DIR"

# Opt-in additional mounts for data living somewhere else again: one
# directory, or several separated by colons (the benchmark suite on a
# server needs its tomato collection and its GIAB alignments both).
if [[ -n "${DEV_EXTRA_MOUNT:-}" ]]; then
    IFS=: read -r -a extra_dirs <<< "$DEV_EXTRA_MOUNT"
    for extra_dir in "${extra_dirs[@]}"; do
        [[ -z "$extra_dir" ]] && continue
        if [[ ! -d "$extra_dir" ]]; then
            echo "Error: DEV_EXTRA_MOUNT names '$extra_dir', which is not a directory." >&2
            exit 1
        fi
        # Skip one that duplicates the genomes mount — bind-mounting the
        # same path twice is an error on Apple container and on podman.
        if [[ "$extra_dir" != "$DEV_GENOMES_DIR" ]]; then
            add_ro_mount "$extra_dir"
        fi
    done
fi

# Only request a TTY when stdin actually is one; -t fails when invoked
# from non-interactive contexts (CI, editor-spawned tooling).
TTY_FLAGS=(-i)
[[ -t 0 ]] && TTY_FLAGS+=(-t)

# Apple container runs the workload in a Linux VM with a small default
# memory cap (~2 GiB) that OOM-kills rustc/ld on this project. Bump
# memory + CPUs; podman inherits the host's resources directly and
# needs neither flag.
RESOURCE_FLAGS=()
if [[ "$RUNTIME" == container ]]; then
    RESOURCE_FLAGS+=(--memory "${DEV_MEM:-16g}" --cpus "${DEV_CPUS:-8}")
elif [[ -n "${DEV_LIMIT_PODMAN:-}" ]]; then
    # Opt-in for podman, which otherwise uses the whole host: the benchmark suite sets it so a run
    # on a shared server stays within the cores and memory its profile allows.
    RESOURCE_FLAGS+=(--memory "${DEV_MEM:-16g}" --cpus "${DEV_CPUS:-8}")
fi

# **Build-affecting environment is forwarded, because otherwise it is silently
# dropped.** The container starts with a fresh environment, so
# `RUSTFLAGS=… ./scripts/dev.sh cargo build` used to run with no `RUSTFLAGS` at
# all — no error, no warning, and a measurement that looks like it tested
# something it did not. Every `CARGO_*` variable the caller exported is passed
# through, along with the handful of `RUST*` ones cargo reads.
#
# **Three names are excluded, and each would break the container if forwarded.**
# `CARGO_TARGET_DIR` is set below instead: the whole point of the separate
# `target-container/` tree is that the container and the host can hold different
# builds of the same binary, and letting the host override it would merge them.
# `CARGO_HOME` and `RUSTUP_HOME` point at the container's own toolchain
# (`/usr/local/cargo`); a host that exports them — which rustup installs
# commonly do — would send cargo looking for a registry at a path that is not
# mounted.
#
# **`NG_*` is forwarded for the same reason, added 2026-09-04 after it bit
# someone.** The project's measuring programs read their own settings from the
# environment — `NG_SAMPLES`, `NG_REGIONS` and the rest, which the probes' usage
# text documents — and those names matched none of the patterns below, so
# `NG_SAMPLES=63 ./scripts/dev.sh ./target-container/…` ran at the probe's
# default and printed as though it had not. A cohort-size sweep came back five
# times at six samples with nothing saying so. That is the exact failure the
# paragraph above describes for `RUSTFLAGS`, in a second family of names, and
# the fix is the same one.
#
# **`PVC_*` is forwarded too, added 2026-12-13.** pvc reads its measurement
# switches from the environment (`PVC_AUTOZYGOSITY`, `PVC_POP_STRUCTURE`, ...),
# and the benchmark suite runs pvc inside this container, so
# `PVC_AUTOZYGOSITY=estimate-and-call benchmarks/suite/run_suite.sh` would
# otherwise measure the default and label it as the switch.
#
# `compgen -e` lists exported names only, so shell-local variables cannot leak
# in. Indirect expansion `${!name}` reads each one's value.
FORWARDED_ENV=()
while read -r forwarded_name; do
    case "$forwarded_name" in
        CARGO_TARGET_DIR | CARGO_HOME | RUSTUP_HOME | HOME) continue ;;
        CARGO_* | NG_* | PVC_* | RUSTFLAGS | RUSTDOCFLAGS | RUSTC_WRAPPER | RUST_BACKTRACE | RUST_LOG)
            FORWARDED_ENV+=(-e "$forwarded_name=${!forwarded_name}")
            ;;
    esac
done < <(compgen -e)

# **The commit the sources are at, asked of git here on the host**, for the build
# to record in the binary (`build.rs`; a psp file names the build that wrote it).
# Asked here because the container often cannot: a git worktree's repository
# lies outside the one directory mounted. Where git has no answer the variable
# is left unset and the build records `unknown`.
#
# Not under the `PVC_` prefix: pvc reports every `PVC_*` variable set when it
# runs as a switch of the run, and this one is read by the build alone.
SOURCE_COMMIT_ENV=()
if source_commit="$(sh "$PROJECT_DIR/scripts/source_commit.sh")"; then
    SOURCE_COMMIT_ENV=(-e "POP_VAR_CALLER_SOURCE_COMMIT=$source_commit")
fi

# Empty-array expansions trip `set -u` on bash 3.2 (macOS default).
# The `${arr[@]+"${arr[@]}"}` form expands to zero args when the
# array is empty rather than erroring. TTY_FLAGS is always populated
# with at least `-i` so doesn't need the guard.
#
# HOME is propagated from the host so scripts that compute paths via
# `Path.home()` resolve to the same location as on the host (used by
# DEV_EXTRA_MOUNT consumers like the perf scripts, which default the
# reference path to $HOME/genomes/...).
exec "$RUNTIME" run --rm "${TTY_FLAGS[@]}" ${RESOURCE_FLAGS[@]+"${RESOURCE_FLAGS[@]}"} \
    -v "$MOUNT_SPEC" ${EXTRA_MOUNTS[@]+"${EXTRA_MOUNTS[@]}"} \
    -w "$PROJECT_DIR" \
    ${FORWARDED_ENV[@]+"${FORWARDED_ENV[@]}"} \
    ${SOURCE_COMMIT_ENV[@]+"${SOURCE_COMMIT_ENV[@]}"} \
    -e CARGO_TARGET_DIR="$PROJECT_DIR/target-container" \
    -e HOME="$HOME" \
    "$IMAGE" \
    "$@"
