# CRUCIBLE: current instructions

Start with `docs/SESSION_HANDOFF.md` (state, Ben's decisions, next steps). Ben's December 2026 review
(`~/website/research/rocket-engine-review.pdf`) is the authority on purpose. Nothing under `archive/` governs new work.

- **Layout:** `checker/` is the old C++ engine, used only to check new results; do not extend it. `prototypes/` is throwaway.
  The Rust core is `crates/crucible`, with `crates/cli` and `crates/app` on top. `docs/SCOPE.md` is the approved plan.
- **Blind validation:** commit a prediction before reading a case's measured outcome. Never let a research agent read out or report
  measured outcomes for a case still awaiting its prediction. Files with registered checksums (`docs/validation/rl10a33a/`) must not change.
- **Reduced models by default.** Each states the range where it is valid. A result outside that range is labelled or refused.
- **Never tune a model to the engine being predicted.** Fast models may be calibrated on separate published data, named in the code.
- One line of work: commit to `main`, no PRs. Remove a worktree when its work is in `main`.
- The remote (`bengreff/crucible`) is public. Backhouse copy: `/home/greff/crucible`; never write to `/home/greff/inquiry-project`.
