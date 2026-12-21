# Brief: compile the sealed outcomes for batches b1_tier0 and b3_rust

You are the sealed step (step 5) of `docs/validation/engine_db/PREDICTION_PROTOCOL.md` in `/Users/ben/inquiry-project`. Two blind predictions of 27 rocket engines are committed. You look up what
the engines' published performance is, so that a third step can score them. You must stay blind to the predictions.

**Do not open** anything under `docs/validation/engine_db/predictions/`, `/tmp/b3*`, any run output, or the git diff of a commit that touches them. Do not run the simulator or CEA.
If you see a predicted number by accident, say so in your report.

1. **Check the order first.** For each batch line in `docs/validation/engine_db/REGISTER.md`: `git merge-base --is-ancestor P HEAD` must succeed, and `git show P:<file> | shasum -a 256` must equal
   the register's value (piping to shasum shows you nothing). If either fails, stop and report.
2. **Compile.** The engines are those in `docs/validation/engine_db/engines.json` except `rs68a_rated`, `rd107_8d74k`, `vinci_a5me_full` and `cuip_psu_shear_coax_case1`. For each, find the printed values at the
   spec's own operating point (`operating_point.label`), starting from its `outcome_pointers`, whose source ids are defined in the engine's `sources` with links. Quantities: vacuum Isp, sea-level Isp, vacuum
   and sea-level thrust, c*, total mass flow.
   - Vacuum Isp matters most. If the pointed source has none, look in the engine's other listed sources, then for another source (primary first: NASA NTRS, AIAA, maker sheets; Wikipedia and Astronautix last).
   - Prefer test or flight values over rated ones. Give each its source's own label: `test`, `flight`, `rated` (also nominal, catalog, specification), `design` (targets, minimum requirements, assumed values), `cycle_model`, `unknown`.
   - The point must match: same engine version, nozzle and power level. le8's test had a low-expansion nozzle and its printed Isp is extrapolated to another nozzle; lm10mira's Isp is a target for a different configuration.
     Leave out any value that does not belong to the spec's configuration (chamber pressure, mixture ratio, area ratio), and say so in `operating_point_match`. A missing value is a good answer; a mismatched one is not.
   - A c* or combustion *efficiency* is not a c*. Record c* only if a speed is printed.
   - `basis`: `engine` if it counts the turbine's flow, `thrust_chamber` if the source says so, otherwise `unspecified`. Do not guess.
   - Other printed values for the same point go in `alternates`, with their sources. Copy the printed figure and unit into `original`, and convert: lbf x 4.4482216 N, lb/s x 0.45359237 kg/s, ft/s x 0.3048 m/s, N s/kg / 9.80665 s.
   - Do not choose between values by which seems more plausible physically, and never compute one value from others.
3. **Write** `docs/validation/engine_db/sealed/b1_b3.json`, valid against `sealed_outcome.schema.json`: `batch` "b1_b3", `prediction_commit` and `prediction_sha256` from the b3_rust line, `spec_sha256` the hash of
   `engines.json` now. Every engine gets an entry, with empty `quantities` where nothing matched. Validate it with a small script of your own (jsonschema through `uv run --with jsonschema` if you like).
4. **Do not commit and do not edit any other file.** Save progress every few engines.

Your report: how many engines have each quantity, how many are test or flight values, which engines have none and why, and any doubt about a match. **Do not print any performance value in the report.**
Use at most about 60 tool calls. Never put a name, email address or project name in a request to a website.
