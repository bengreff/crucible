# Measured hot-fire and cold-flow tests

`INPUTS.md` holds what a predictor needs; `SEALED_outcomes.md` the measurements. Compiled on 21 December 2026 by an agent that wrote the two files apart.

**Exposure, 21 December 2026, about 19:45.** While opening case 5 (its prediction was committed in 278ca4a), a badly written text filter also printed the outcomes of cases 2, 3 and 4 to the lead who is building
the models. So:
- cases 2, 3 and 4 are **not blind for the model's author**. No constant may be changed because of them;
- they will be set up and run by a separate agent that has not seen the outcomes, from `INPUTS.md` alone, and labelled "blind set-up, author exposed";
- cases 1, 7 and 8 are still unread by everyone but the compiler. Case 1 uses the same throat and similar nozzles as case 2, so it is only partly independent.
- **Opening rule from now on:** print one case by exact line numbers, never by a pattern.

## Wall layer in small nozzles: the rule for the fix, written before it was tried (21 December 2026, committed 21:29, 6f7be5d)
**Not blind:** cases 1 and 2 are open. So the limits come from the literature and may not be moved to fit them.
- **Model.** Strong acceleration suppresses turbulence in the wall layer. The throat-diameter Reynolds number decides: laminar below 2e5, fully turbulent above 17e5 (range quoted by Smith, NASA TM-100917, 1988, from studies older than
  the nozzle tests here). Between them the eddy viscosity is multiplied by the position on a logarithmic scale (my choice of interpolation; guessed). It acts from the start of the convergence to the exit.
- **Band.** The Reynolds number is varied by a factor of 1.5 either way (guessed; the source says the range depends on the convergence angle).
- **Judged on** cases 1 and 2 and the JPL air nozzle (`docs/validation/heat_flux_jpl`, mean -0.3%, RMS 12.4% before). It stays if case 1 improves and the JPL nozzle's RMS does not get worse by more than 3 points. If the JPL nozzle gets worse by more, it is
  not used by default and only widens the band.

**Result (21 December 2026, committed 21:37, 57f0024): the rule rejects it as the default.** Isp at a 400 K wall, before the burning loss:

| | fully turbulent | calmed |
|---|---|---|
| case 1, reading 112 | 463.5 s | 472.6 s |
| case 1, reading 124 | 460.1 s | 467.3 s |
| case 1, reading 114 | 460.8 s | 470.7 s |
| case 2, reading 570 | 474.8 s | 475.6 s |
| JPL nozzle, wall heat | mean -0.3%, RMS 12.4% | mean -11.3%, RMS 16.1% |

The JPL nozzle gets 3.7 points worse, and the limit was 3. So the layer stays fully turbulent by default, and the calmed answer (Reynolds number divided by 1.5) only widens the error band. The central Isp of cases 1 and 2 is as far off as
before. Reading 570's heat flux falls by only 5 to 7% between the throat and area ratio 500, against a
miss of 45 to 68% in case 2, so calming does not explain it.

## Cooling film: the rule for the fix, written before it was tried (21 December 2026, committed 21:42, 99dcf65)
**Not blind:** case 7 is open. The numbers come from another engine and may not be moved to fit it.
- **Source.** Rousar and Ewen, NASA CR-135052 (1976), Fig. 29: gas films in a firing hydrogen/oxygen chamber. The film takes up core gas at a fraction k of the core's mass flux per unit of wall area. For film as fast as the core, k falls from 0.0213
  at core mixture ratio 2 to 0.0150 at 8; for 0.8 times as fast, 0.016 (at 4) to 0.012; for 1.25 times, 0.029 to 0.021 (read from the graph).
- **Model.** Core gas taken up = k x wall area / flow area, summed from the injector to the throat (the report's design method uses the same k in the convergence, turning factor 1.0 to 1.05). It replaces the guess "as much core gas as film".
  Film speed is not an input, so the line for equal speeds is the central value (guessed) and the other two lines are the band. Core mixture ratios outside 2 to 8 use the nearest end; case 7's cores (10 to 32) are all outside.
- **Applies to** gaseous fuel films. Liquid films keep the old guess and its wide band.
- **Accepted if** case 7's Isp RMS improves for both film shares (8.7% and 16.6% now). Otherwise it only sets the band.

**Result (21 December 2026, committed 21:45, 01f3eab): accepted.** Vacuum Isp of case 7, predicted against measured, no longer blind:

| | before | now |
|---|---|---|
| 60% of the fuel as film | mean -7.9%, RMS 8.7% | mean +0.3%, RMS 1.7% |
| 75% as film | mean -15.7%, RMS 16.6% | mean -5.2%, RMS 6.1%, worst -10.1% |

Computed from the burning factor alone; two full runs agree within 0.03 s. **Read with care:** the cores burn at mixture ratios of 10 to 32, outside the 2 to 8 of the source, and this tiny thruster's wall layer may be laminar, which would add Isp.
Part of the agreement may be two errors cancelling. It needs a blind test on another film-cooled engine.
