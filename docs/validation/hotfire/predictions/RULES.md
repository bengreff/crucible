# Rules for the blind predictions of hot-fire cases 1, 2, 3, 4 and 7

Written on 21 December 2026, before any simulator run for these cases. Inputs come only from `../INPUTS.md`. Labels: **given** = in INPUTS.md;
**derived** = computed from given numbers; **guessed** = my choice. `make.py` holds the exact numbers and writes every engine file.

Tool: the frozen `crucible` build, 16 cells across, no `--fine`. No code, constant or data file was changed.

## How blind
- The predictor (a separate agent) did not open `SEALED_outcomes.md` or any source report, and remembers no measured number from these reports.
- Cases 2, 3, 4: the model's author has seen the outcomes (see `../README.md`). Cases 1 and 7: unread by both.
- **Case 4 is not independent of the model.** The carbon-layer constant in `crates/crucible/src/cooling.rs` is stated there to come from figures 10, 11c
  and 12 of NASA TP-2862, which is the source of case 4. The predictor read that comment while learning the format. The runs here give a fixed wall
  temperature and no cooling block, so no printed number uses the constant.
- The calibration tables were checked by source name only: none of the five reports is in them.

## What the tool does not give
The saved run holds single values only. It has no wall pressure along the nozzle and no heat flux along the wall. So these are **not predicted**: case 1 (e) and
(f), case 2 (c), (d) and (e), case 4 (c) away from the throat, case 7 wall pressure and wall temperature. The engine files are enough to
extract them later, but that must happen before those outcomes are opened.

## Pressure
The tool wants stagnation pressure where the nozzle starts to narrow (p0).
| Case | What is given | p0 used |
|---|---|---|
| 1, 2 | face static, and a momentum-corrected (total) value | the corrected value, as it is |
| 3 | total pressure at the throat, 100 psia nominal | 0.6895 MPa, as it is (friction only acts at the wall) |
| 4 | "Pc", location not stated; taken as face static (guessed) | 0.983 Pc: heat added in a constant-area duct, contraction 3.43, gamma 1.14 (derived) |
| 7 | nominal Pc, location not stated; taken as face static (guessed) | 0.987 Pc: the same, contraction 4.0, gamma 1.15 to 1.25 (derived) |

## Quantities
- **Isp**: vacuum specific impulse as printed. **Thrust**, **flow** and **c\***: as printed. c\* = p0 A_t / flow, with the geometric throat area.
- **CF**: vacuum thrust / (p0 A_t). Low and high come from the thrust band without its pressure source, since p0 is in the denominator.
- **c\* efficiency**: c\* / ideal c\* at the same p0 and mixture. The tool does not print the ideal value. It is taken from "ref" runs of the same tool:
  1 m throat radius, gentle walls, complete burning (derived; expected within 0.1% of one-dimensional equilibrium), interpolated in mixture ratio.
  It therefore includes the throat's discharge coefficient as well as burning.
- If a source builds c\* on uncorrected face pressure (cases 4, 7), multiply the predicted c\* by 1/0.983 or 1/0.987 before comparing.
- **Peak heat flux** (case 4): the tool's value, near the throat: convection to a clean wall, no soot, no gas radiation, complete burning. The tool prints no
  band for it. Stand-in band, set here: 0.8 times the flux with an 800 K wall to 1.2 times the flux with a 400 K wall (guessed; 20% is the tool's own range on
  wall-layer mixing). The wall-temperature effect is computed for runs 28 and 33 and applied in proportion to the rest.

## Which run is THE prediction
| Case | THE prediction | Also given |
|---|---|---|
| 1 | class average 0.980 (0.978 to 0.990), no injector block | what the tool picks if left alone, one run |
| 2 | class average 0.980 (0.978 to 0.990), no injector block | injector model as a coaxial element; what the tool picks alone, one run |
| 3 | injector model, injector C | class average as the tool picks it: 0.941 (0.877 to 0.973) |
| 4 | injector model | class average as the tool picks it: 0.967 (0.939 to 0.992) |
| 7 | injector block used for its fuel film (see below) | class average 0.980 (0.978 to 0.990), which ignores the film |

Reasons:
- **Class trap.** With no injector block the tool picks a class by propellant name. Ambient hydrogen is "H2", not "H2(L)", so it would use the storable class in
  cases 1 and 7 and the kerosene class in case 2. That is plainly wrong, so the hydrogen/liquid-oxygen class is typed in through `burning`. For gas/gas injectors
  (cases 1 and 7) there is no class at all; using this one is guessed.
- **Case 1**: both propellants are gases. The injector model can take only one side as a gas.
- **Case 2**: liquid-oxygen tubes in a porous hydrogen face are not among the model's elements. The coaxial variant gives each tube its share of the
  face area as the hydrogen passage (8.47 mm equivalent diameter, derived). I expect it to fall outside the model's tested range, so it is not THE prediction.
- **Case 7**: 60 or 75% of the fuel is a film. The class average knows nothing about that. The injector block's film bookkeeping does, so it is
  used with the oxygen as a very fine spray that should vanish at once (0.2 mm holes, 40 elements, mixing 0.95: all guessed). This stretches the model.

## Mapping, case by case
**Cases 1 and 2.** Throat radius 12.7 mm (12.62 for the 440 nozzle); contraction 4.22 / 4.223 / 4.274; 25 degrees converging; throat curvature 2 upstream
(given) and 0.4 downstream (given for case 2, used for 1). Straight chamber 152.4 mm (given for case 2; its end point is ambiguous for case 1).
Contour: the printed table, as a parabolic bell with best-fit angles: 43.0 and 8.5 degrees for 1025, 42.5 and 15.0 for 428 and 440. Radius error 0.8% RMS (derived).
At x = 3.2062 cm the smooth value 3.8572 cm is used, not 4.2001 (derived: the latter is off the curve).
The table ends at area ratio 1025.0, not 1030, so 1025 is used in both cases. The table reaches area ratio 428 at 55.7 cm, not at the printed 63.147 cm
(where it gives 493); the area ratio is trusted. Chamber corner curvature is fixed at 1 throat radius in the tool (2 given).
Propellants enter at 298 K, and oxygen at 90 K in case 2; the real temperatures change Isp by about 0.1% (guessed). Wall: one temperature, 500 +-200 K in case 1 and
600 +-200 K in case 2 (guessed); its heat is lost. Input ranges: mixture 0.7% (derived from two venturis at 0.5%), pressure 0.5% (guessed).
Low-area tests of case 1: the same chamber with a 15 degree cone (guessed) to area ratio 1.4, at mixture 3, 4, 5 and 6.

**Case 3.** Throat radius 3.91 in. Curvature 2 throat radii both sides and 15 degrees converging (given; with these the throat section comes out
7.05 in long against 7.94 printed). Straight length set so that face to throat equals the printed length. The two conical chambers cannot be drawn and are skipped.
Mixture 1.4, 1.6, 1.8, 2.0 and 2.2. The tool's triplet has 2 oxidizer jets on 1 fuel jet; injector C has the reverse. Hole sizes are therefore converted to
keep both jet speeds (derived): oxidizer 1.410 mm, fuel 1.545 mm. Drop sizes shift by about 10%. Both liquids at 290 K (guessed). Wall surface
1500 +-500 K (guessed; the liner is ceramic). Large nozzles: chamber L* 42.6 in (guessed, not stated); cone 60:1; the SPS and transtage contours
are not in INPUTS.md, so an 80% Rao bell stands in for both (guessed). Transtage throat radius 3.738 in (derived). Input ranges: mixture 1%, pressure 0.5% (guessed).

**Case 4.** Throat radius 32.95 mm, contraction 3.43, area ratio 5.8, 15 degree cone. The converging part is not dimensioned. The long chamber's
printed lengths leave 19.1 cm for it, which means about 8.7 degrees (derived); used for the short chamber, with 6.4 cm of straight part. A 25 degree version is run as a check
for runs 28 and 33. Throat curvature 1.5 and 0.382 (guessed). The printed overall length does not fit a 15 degree cone to area ratio 5.8 (17.4 cm needed, 7.6 left); this matters
only for thrust, which is not compared. Injectors: 37 triplets with the printed holes. Oxygen 100 K, RP-1 298 K, wall 600 +-200 K (all guessed). Point "x" is added
at 4.32 MPa and mixture 3.32, since a heat flux profile is listed there; its pressure is guessed. Input ranges: mixture 1%, pressure 1% (guessed).

**Case 7.** Throat radius 6.35 mm, contraction 4, area ratio 33, 19 degree cone. Face to throat 11.55 cm: overall length minus the cone (derived; it
ignores the injector's own thickness). Converging 30 degrees, curvatures 1.5 and 0.382 (guessed). Wall 450 +-150 K (guessed). Nominal pressures 255, 370 and 500 kPa,
overall mixture 4 to 8, film 60 and 75%. The two injectors (SN02, SN03) cannot be told apart from the inputs. Input ranges: mixture 1%, pressure 1% (guessed).

**Case 8: not predicted.** Missing: throat size, contour, contraction, element count, holes, and the film share, which probably sets the performance.
The test also varies inlet temperature, which this tool feeds only into the spray model, not into the energy. A prediction would test my guesses.

## Hit and good result
A **hit** is a measured value between the low and high given in `PREDICTIONS.md`. A **good result** is a central value within this distance of the measurement, over all points of a case as RMS:
| Quantity | Case 1, 2 | Case 3 | Case 4 | Case 7 |
|---|---|---|---|---|
| Isp | 1.5% | 2.5% | | 5% |
| thrust, CF | 1.5% | 2% | | 5% |
| flow, c\*, c\* efficiency | 1.5% | 2.5% | 2.5% | 5% |
| peak heat flux | | | 20% | |

Trends count separately: the sign of the change of Isp or c\* with mixture ratio, and in case 3 the change of c\* efficiency from L* 32.6 to 62.5 in, within 1.5 points.

If a run fails, the message goes to `failures.txt` and the point stays unpredicted. Any later change to these rules is added below with its reason.

## Changes after the rules were committed (21 December 2026, before any outcome was opened)
Only one result had been computed when these were written (case 1, reading 112).
1. **Build.** The lead replaced the simulator with a corrected build, `crucible_v2` (sha256 4c9679f8...1d0f8). The first build (sha256 7630d058...fdf7) lost
   the wall's heat in engines cooled by their own propellant through a `cooling` block. The bug was found by comparing two of our solvers. No engine here has a
   `cooling` block, so no change is expected. Everything is run with the new build; the one earlier run is kept in `superseded/` and rerun.
2. **Fewer runs.** A run takes about 40 s on a laptop on battery, not a few seconds, so runs that add little were dropped:
   - Class-average values for cases 3, 4 and 7, and the "what the tool picks alone" values for cases 1 and 2, are derived. The simulator applies burning as
     one factor b: Isp and c\* scale with b, flow with 1/b, thrust not at all. b of a run follows from its saved energy ledger: b = (1 + unmixed / jet)^-0.5.
     The derived band keeps the run's other sources and replaces the burning source.
   - Case 2, injector variant: readings 569, 570 and 602 only, without input ranges.
   - Case 3: mixture 1.4, 1.8 and 2.2. Values between come from a parabola through the three.
   - Case 7: five mixtures at 370 kPa; 4, 6 and 8 at 255 and 500 kPa.
   - No c\* efficiency for case 2: its comparison list has c\* and flow only.
3. **Battery stop.** The batch was set to stop at a low charge (45%, then 38% to let the short reference runs finish). It stopped with 12 of the 22 case 7 runs done.
   The other 10 can be run later with the same files and build.
4. The output folder is called `results`, because git ignores folders called `runs`.

## Second batch (21 December 2026, evening, by the lead, before cases 1 and 7 were opened by anyone)
Runs on backhouse with build 922c9c6. The solver was changed for robustness only: the gas model no longer fails below 200 K (no reactions there), and the steady solver shortens its step where it could not settle.
No constant changed. The second batch adds what the first could not give; **the first batch stays THE prediction wherever it has a value.** Engine files are the same.
- Case 1 readings 116, 117, 123 and 124, and the ten missing case 7 runs: same quantities, bands and tolerances as above.
- **Wall static pressure**, cases 1 and 2, at the printed area ratios. The tool prints no band. Stand-in: 10% either way up to area ratio 500 and 20% beyond (guessed). Good result: 10% RMS up to 500.
- **Wall heat flux** along the wall, cases 2 and 4. Stand-in band as for case 4's peak: 0.8 to 1.2 times the value, widened by the wall-temperature effect of the case 4 runs. Good result: 20% RMS. Case 2's wall is taken at 600 K everywhere;
  the uncooled skirt was colder during the test, so its flux should come out a little higher than predicted.
- Cases 2 and 4 are open to the lead (see `../README.md`): I have seen some of their outcomes, so these profiles are **not blind**. Nothing was adjusted to them.
