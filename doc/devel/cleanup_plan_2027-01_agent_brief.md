# Brief for an agent working on the cleanup

Read first: the repository's `CLAUDE.md`; `doc/devel/cleanup_plan_2027-01.md` (the plan; your item's
number is in your prompt); `ai/skills/clear-technical-writing/SKILL.md` before writing a report, a
comment or a commit message.

## Where to work

- **A survey** (no code changed): read in `/Users/jose/devel/pop_var_caller-cruft-removal` and write
  only the one file your prompt names. Run no `cargo`, no pvc and no script: the baseline may be
  recording its times. Do not commit; the manager does.
- **A change**: make your own worktree and work only there:
  `git -C /Users/jose/devel/pop_var_caller-cruft-removal worktree add -b cruft-<item> /Users/jose/devel/pop_var_caller-cruft-<item> cruft-removal`.
  Do not merge, push, or touch another worktree. Scratch goes in your worktree's `tmp/`, never `/tmp`.
  Python through `uv run`. Never a bare `git stash`: the stash is shared between worktrees.

## The owner's rules

- Weigh each change; no principle is absolute. If an item turns out not to be worth doing, skip it
  and say why.
- You act alone only where no output changes, nothing gets slower and no memory is added. Anything
  else: stop that item, revert it and report it with the evidence.
- pvc is a command, not a library: code the `pvc` command cannot reach is dead, unless a test that
  protects live code needs it.
- Most of this code was written by agents. That it exists is no evidence that the owner decided it.
  A dated owner decision in a spec, report or `todo.md` is.
- Say what you checked and what you only inferred. Cite file and line, and read each citation again
  before you finish.

## Building and testing

- `CARGO_TARGET_DIR=<your worktree>/target-host CARGO_BUILD_JOBS=4 cargo test --lib <module path>`
  while working; `cargo test --lib --tests` once before you finish. No `--release` on tests.
- `cargo clippy --all-targets` has no new warning. `rustfmt` the files you touched, never
  `cargo fmt` on the whole crate. `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --lib` passes.
- `cargo clippy --all-targets --all-features` too if you touched anything behind a feature.
- Every commit that touches program code: `scripts/code_quality_oracle.sh --identity` exits 0. Do not
  run its timed mode. Say in your reply if you touched a hot loop.

## Commits and reply

Small commits with one purpose, in plain words, ending with
`Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`. Reply briefly: branch and commits; what was
done, skipped and stopped, each with its reason; results of the checks; anything that needs a decision.
