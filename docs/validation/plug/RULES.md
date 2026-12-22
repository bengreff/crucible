# Plug nozzles: rules, written before the predictions were run at full resolution and before any outcome was read

Predictor: `crates/crucible/examples/plug_nozzles.rs a 24` and `b 24` (24 cells across), with the general solver. Nothing in it was fitted to these cases.
Inputs: `INPUTS.md`. Outcomes: `SEALED_outcomes.md`, unread at this commit. Base pressure behind cut-off plugs uses the open calibration set (another experiment).

**Choices the report leaves open**
- Case A: flow rounded into the drawn walls with 10 mm (plug) and 30 mm (shroud) corner arcs; outside pressure 101,325 Pa; insulated walls; drag on the outside of the shroud left out.
- Case B: the plug's crest is rounded (3.7 mm) so that the throat gives the stated internal area ratio of 6.3; air at 290 K; insulated walls; base behind the plug taken flat.

**What would count as good**
| Quantity | Good if |
|---|---|
| Case A static thrust coefficient (11 points) | RMS error at most 3% |
| Case A plug wall pressure, first 40% of the plug (x/l up to 0.401) | RMS error at most 0.04 of chamber pressure |
| Case A plug wall pressure, further down | expected to be worse: the solver has no mixing at the jet's edge, so its pressure waves do not die out as real ones do |
| Case A base pressure coefficient | within 0.1 |
| Case B thrust over ideal thrust (all four plugs) | RMS error at most 1.5% |
| Case B base pressure over outside pressure | within the range given for at least 80% of points |

Error band for each thrust: change from the half grid, plus or minus 30% of the friction loss, and the range of the base pressure scale (1.0 to 1.7), added up.
