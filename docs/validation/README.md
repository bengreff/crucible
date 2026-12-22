# Comparisons with measurements

**The results are in [VALIDATION.md](../VALIDATION.md)**, written by a program:

    cargo run --release --example validate                   every case, central values, about two minutes on 8 cores
    cargo run --release --example validate full cells=24      error bands too, finer grid: use backhouse (tools/far.sh)
    cargo run --release --example validate storable plug      only these folders

It writes `VALIDATION.md`, `results.json` (all points, for the window) and each folder's `result.csv`. A quick run keeps the band widths of the last full one and moves them with the central values. It prints what changed since the last run.

Each folder is one case: its inputs (`engine.json` in the program's own format where that fits, else csv), the measurements, `result.csv`, and a `README.md` with the source, what is assumed and what the misses mean.

**To add a case:** make the folder, then add one entry to `cases()` in the matching file of `crates/crucible/examples/validate/`. Say in `learned` whether any model was set or changed with this data in view. Never tune a model to an
engine it is judged on.

| Whole engines | Shape against shape | Parts |
|---|---|---|
| `hydrogen_gas`, `hydrogen_lox`, `storable`, `kerosene`, `film_thruster`, `rl10a33a`, `nuclear_thermal`, `engines`, `plug_hot` | `shapes_cold_air`, `shapes_cones`, `shapes_storable`, `shapes_small_thruster` | `plug` (aerospikes, cold), `heat_flux_jpl`, `calming`, `film`, `cooling`, `injector`, `separation` |

`beamed_core/` compares with another calculation. `not_compared/` lists tests that were looked at and why they cannot be used.
