# One coaxial element, oxygen and methane gas, round chamber (TU Munich)

What is published, 30 September 2026. Not compared: see "Missing inputs".

Sources:

| Key | Source |
|---|---|
| [R/S] | Silvestri, Celano, Schlieben, Knab, Haidn, "Comparison of Single Element Rocket Combustion Chambers with Round and Square Cross Section", 6th EUCASS 2015 |
| [Roth17] | Roth, Silvestri, Perakis, Haidn, ISTS 2017-o-4-01 |
| [Zhukov19] | Zhukov, van Schyndel, Gomez, ISTS 2019-a-46 |
| [Aero21] | Strokach et al., Aerospace 2021, 8(11), 341 |

## Inputs found (published, with source)

| Input | Value | Source |
|---|---|---|
| Chamber inner diameter | 12 mm | [R/S] Table 1; [Roth17] 2.1 |
| Cylindrical length | 285 mm | [R/S] Table 1 |
| Total length | 305 mm | [Roth17] 2.1 |
| Throat diameter | 7.6 mm (contraction 2.5) | [R/S] Table 1 |
| Nozzle | "conical" | [Roth17] 2.1 |
| GOX post | inner diameter 4 mm, wall 0.5 mm, length 96 mm, flush (recess 0), tip not tapered | [R/S] Table 2; [Roth17] Table 1 |
| Fuel annulus | outer diameter 6 mm. Area ratio fuel/ox 0.69 from the dimensions; a 2013 paper's "1.26" is inconsistent with its own dimensions | [R/S] Table 2 |
| Operating points (CH4) | O/F 2.2, 2.6, 3.0, 3.4 at nominal 20 bar | [Roth17] Table 2 |
| Inlet temperatures (fuel / ox) | 268/276, 269/275, 270/274, 271/273 K | [Roth17] Table 2 |
| Mass flows at O/F 2.2 | CH4 15.3 g/s, O2 33.9 g/s | [Aero21] 2.1; [Zhukov19] Table 1 |
| Mass flows at the other points | Fig. 3 only, to be digitised as **inputs** | [Roth17] Fig. 3 |
| Wall temperature profile | figure only, to be digitised as an **input** | [Aero21] Fig. 2 |
| Pressure transducers | 9, 34 mm pitch; absolute positions only in figures | [R/S] 3.2 |
| Thermocouples | 1 mm row at 17 mm pitch; inverse heat-conduction method | [R/S], [Roth17] |
| Uncertainty | pressure 4% (dominated by mass flow); heat flux 10-15% | [Aero21]; [Zhukov19] |
| Burn | 3 s evaluation window (facility practice; not restated for this dataset) | [R/S] 3.3 |

## Missing inputs (exact)

1. **Convergent nozzle contour.** The convergent half-angle and the throat radius of curvature are not
   published in any source found.
   - Not needed for the chamber-wall observables: the divergent section is downstream of the sonic throat and
     cannot influence them.
   - Needed for the convergent section: it sets the throat discharge coefficient, and therefore chamber pressure
     for a given mass flow (inferred: of order 1-2% for conical inlets), and the flow near the last transducer.
2. **The TRR40 "Test Case 1" master description** (Celano et al., Space Propulsion 2014 / AIAA 2016-2148). It is
   not open access. It is likely to contain the dimensioned drawing and the operating table.
3. **Thermal condition on the nozzle wall.** The measured wall-temperature profile covers the chamber sidewall
   only.
4. **Propellant purity.** Not stated.
