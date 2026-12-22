# CRUCIBLE

An open tool for comparing rocket engines of very different kinds on one basis: chemical, magnetic-nozzle plasma, magnetically confined
fusion, pulsed fusion and antimatter. You draw an engine's 2-D shape, the tool computes its performance, an itemized list of losses, an
uncertainty band and a 3-D view of what happens inside.

**Working today:** chemical and nuclear thermal engines (tested on real engines), plasma in a magnetic nozzle and beamed-core antimatter (checked against
known answers, not tested: no such engine has been measured). Fusion is planned.

```
cargo run --release -p crucible-cli -- run engines/hydrogen-oxygen.json     one engine: numbers, error bands, where the energy goes
cargo run --release -p crucible-cli                                         everything else it can do
cargo build --profile app -p crucible-app && target/app/crucible-app        the window
```

The program is written in Rust, in `crates/`. The older C++ engine in `checker/` is kept to check it against.

**How good is it?** [Every measured case, solved with today's code](docs/VALIDATION.md): whole engines, differences between nozzle shapes,
wall heat, cooling. Misses are listed as they are, with what each one means in `docs/validation/`.

- [Scope and plan](docs/SCOPE.md): what the tool is for and the order of work.
- [Session handoff](docs/SESSION_HANDOFF.md): current state, how the code is put together, next steps. Start here.
- [Performance ledger](docs/LEDGER.md): how every engine's losses are defined and added up.
- [Comparisons with measurements](docs/validation/README.md): one folder per test, with its inputs, measurements, our result and the misses.
- `checker/`: the C++ engine, its tests, tools and verification records. [How to build it](checker/README.md).
- `prototypes/`: small throwaway programs that measured what the new approach costs.
- `archive/`: superseded plans and earlier versions. Historical only. [Index](archive/README.md).

The scientific case is Ben's review, "Simulating Rocket Engines Across Families" (December 2026).
