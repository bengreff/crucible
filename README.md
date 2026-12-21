# CRUCIBLE

An open tool for comparing rocket engines of very different kinds on one basis: chemical, magnetic-nozzle plasma, magnetically confined
fusion, pulsed fusion and antimatter. You draw an engine's 2-D shape, the tool computes its performance, an itemized list of losses, an
uncertainty band and a 3-D view of what happens inside.

**Status, 21 December 2026.** The repository was reorganized for a new Rust core. Work on
that core started the same day, in `crates/`. The older C++ engine in `checker/` is kept to check it against.

- [Scope and plan](docs/SCOPE.md): what the tool is for and the order of work.
- [Session handoff](docs/SESSION_HANDOFF.md): current state, Ben's decisions, next steps. Start here.
- [Performance ledger](docs/LEDGER.md): how every engine's losses are defined and added up.
- `docs/validation/`: real-engine inputs and sealed blind predictions (31 engines in `engine_db/`).
- `checker/`: the C++ engine, its tests, tools and verification records. [How to build it](checker/README.md).
- `prototypes/`: small throwaway programs that measured what the new approach costs.
- `archive/`: superseded plans and earlier versions. Historical only. [Index](archive/README.md).

The scientific case is Ben's review, "Simulating Rocket Engines Across Families" (December 2026).
