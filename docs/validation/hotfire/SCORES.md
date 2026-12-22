# Hot-fire scores, 21 December 2026

Predictions: `predictions/PREDICTIONS.md` and `predictions/SECOND_BATCH.md`, all committed before the outcomes were opened. Numbers for cases 1 and 2 come from `predictions/score.py`. Those for case 7 come from
`predictions/score7.py`. **Blind:** cases 1 and 7 for everyone; cases 2, 3 and 4 only for the agent that made the predictions (see `README.md`), and their wall profiles not at all.

| Case | Quantity | Predicted against measured | In band | Good result, as set beforehand? |
|---|---|---|---|---|
| 1. GH2/GO2, area ratio 1030 and 428 | vacuum Isp | mean -3.1%, RMS 3.7% | 4 of 13 | **no** (1.5%) |
| | thrust coefficient | mean -3.4%, RMS 3.4% | 0 of 13 | **no** |
| | c* | mean +0.3%, RMS 1.7% | 5 of 13 | nearly (1.5%) |
| | wall pressure to area ratio 500 | RMS 7% over 88 points | | yes (10%) |
| 2. LOX/GH2, area ratio 1025 and 440 | vacuum Isp | mean -3.6%, RMS 3.7% | 0 of 10 | **no** (1.5%) |
| | thrust | mean +0.1%, RMS 0.9% | 8 of 10 | yes |
| | flow | mean +3.8%, RMS 3.8% | 0 of 10 | **no** |
| | wall pressure (not blind) | RMS 5% | | yes |
| | wall heat flux (not blind) | 1.7 times too high at area ratio 50, 1.1 times at 975 | | **no** (20%) |
| 3. N2O4/A-50, 0.69 MPa | vacuum Isp, three nozzles | mean +0.7%, RMS 0.8% | 12 of 12 | yes (2.5%) |
| | c* efficiency, normal chambers | 100% against 97 to 98.5% | none | nearly (1.5 to 3 points high) |
| | c* efficiency, shortest chamber | 100% against 90 to 93.5% | none | **no** (7 to 10 points high) |
| 4. LOX/RP-1 calorimeter | c* efficiency | 99.5% against 99.5% (101.2% if the source used face pressure) | yes | yes |
| | peak heat flux, 8.87 MPa | 80 against about 80 MW/m2 | yes | yes |
| | peak heat flux, 4.3 MPa | 1.75 times too high at mixture 2.4, 1.24 at 3.0, and the trend with mixture is reversed | no | **no** |
| 7. GH2/GO2 film-cooled thruster, 110 N | vacuum Isp, 60% of the fuel as film | mean -7.9%, RMS 8.7% | 11 of 11 | **no** (5%) |
| | vacuum Isp, 75% as film | mean -15.7%, RMS 16.6% | 11 of 11 | **no** |

Case 7 lies inside bands of about -25% to +25%, so its hits mean little.

Cases 3, 4 and 7 are read from graphs by eye (about 0.5 points, 2 s and 3 MW/m2).

## What this says
1. **The frictionless flow is good.** Wall pressure is right within 7% RMS out to area ratio 500 (blind, case 1) and 11% beyond, and case 2's thrust within 1%.
2. **Burning is assumed too poor for good hydrogen injectors.** Case 2 reached 98.6 to 100.2% of ideal c*; the class average of 98% (97.8 to 99.0) was derived from rated engines. That is most of case 2's Isp miss.
3. **Friction and wall heat are too high where the wall layer is thin.** Case 1's Isp lies between a turbulent layer (455 s for reading 112) and a laminar one (474 s; measured 468.9). Its thrust coefficient is 3.4% low for that reason. Case 2's
   heat flux is 1.4 to 1.7 times too high up to area ratio 500, although its layer should be turbulent. **Not explained yet.**
4. **The injector model cannot see the loss in a short chamber** burning storables, and its band was far too narrow.
5. **Soot matters at low pressure.** The clean-wall flux is right at 8.87 MPa and far too high at 4.3 MPa and fuel-rich mixtures, where the source reports soot.
6. **A cooling film mixes with the core far more than assumed.** The model lets the film take up only its own mass of hot gas (a guess). In case 7 the miss grows with mixture ratio and with the film's share, from 4% to 20%,
   as it would if too much hydrogen were left unburned at the wall. That thruster is tiny (110 N), so the size of the error may not carry over to larger engines.

## What was changed because of it (only the film mixing moves a central value)
- The error band reaches the laminar answer where momentum Reynolds number over Mach number falls below 300, and the answer with a calmed layer where the throat Reynolds number is below published limits.
- Calming the wall layer by default was tried and **rejected** by a rule written beforehand: it helped case 1 but made the JPL nozzle's wall heat worse (RMS 16.1% against 12.4%). See `README.md`, last section.
- **Cooling film mixing** comes from measurements in a firing chamber (NASA CR-135052) instead of a guess, accepted by a rule written beforehand. This one does move central values: case 7 is now at RMS 1.7% (60% film) and 6.1% (75%), not blind.
- The hydrogen burning range now reaches 100%, as case 2 measured.
- The injector model's band is never narrower than its own scatter in calibration (2.5 points).
- Still to do: a better account of the wall layer in small nozzles, and the cause of case 2's high heat flux; burning classes recalibrated with cases 1 to 3, judged on engines not used; a blind
  test of the new film mixing on another film-cooled engine.

**Consequence for the blind engine test (24 of 24 in band):** 22 of those 24 values are ratings. Against real measurements of small hydrogen engines the tool was 3 to 4% low. Do not quote the engine test as its accuracy.
