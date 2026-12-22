# Film-cooled hydrogen and oxygen chamber: what the report gives

Labels: [printed]; [derived]; [guess]; [missing]. "p." = printed page.

Source: Quentmeyer, Schacht, Jones, "Hot-Gas-Side Heat Transfer With and Without Film Cooling on a Simulated Nuclear Rocket Thrust Chamber Using H2-O2",
NASA TN D-6638, 1972. https://ntrs.nasa.gov/citations/19720009286   (PDF page = printed page + 2 in the pages cited.)
Neither the thruster of `../film_thruster` nor the hardware the film law was taken from.

## Geometry [printed Fig.1 p.5 unless marked]
- Chamber diameter 37.846 cm; throat diameter 10.922 cm; contraction area ratio 12; exit area ratio 8.
- Injector face to throat 40.640 cm (at the wall). The face is conical ("75 deg" on the drawing).
- Convergence: 12.7 cm radius arc starting 21.874 cm upstream of the throat, then a 45 deg cone, then the throat arc, radius 7.62 cm; divergence 15 deg cone, 38.10 cm from throat to exit.
- `contour_d6638.csv` [derived from those numbers]; exit diameter 30.80 cm, area ratio 7.95. It reproduces the printed station area ratios at station 8 and downstream; at station 7 it gives 11.16
  against 11.56 printed.
- `stations_d6638.csv`: heat-flux stations [printed Fig.8 p.11].
- Wall: heavy copper heat sink (no coolant), 5.08 to 6.35 cm thick; transient.

## Propellants and injector
- Gaseous H2 and liquid O2 [printed p.12]. Inlet temperatures [missing]; take H2 ambient about 290 K and O2 at its normal boiling point, 90 K [guess].
- 270-element porous-face coaxial injectors, three builds [printed p.6]: no.1 for low chamber pressure, no.2 and no.3 for high. Element sizes [missing].
- Film [printed p.6-7, Figs 3-4]: part of the gaseous hydrogen leaves small holes at the edge of the face, angled 15 deg toward the wall so the jets strike it about 2.54 cm downstream
  (0.635 cm from the wall at the face). Given as percent of the hydrogen propellant weight flow [printed p.2].
  - Injector 1: three 120 deg sectors with 0, 2.0 and 3.75 %. Holes: one per outer element, 0.0660 cm (2.0 %) or 0.0940 cm (3.75 %).
  - Injector 2: sectors with 0, 3.75 and 7.5 %. Holes 0.0838 cm, 2 per outer element (3.75 %) or 4 (7.5 %).
  - Injector 3: 2.28 % all round; one 0.0940 cm hole per outer element.
  - Whether a sector's percentage is of that sector's hydrogen (assumed) or of the whole is [missing]. Number of outer elements [missing].
- Core mixture ratio with film: not printed. Table I gives one O/F per run for the whole injector.

## Runs [printed Table I p.17]
| run | injector | Pc, 1e4 N/m2 (psia) | O/F | film % by sector |
|---|---|---|---|---|
| 11 | 1 | 211.0 (306) | 5.33 | 0, 2.0, 3.75 |
| 12 | 1 | 211.0 (306) | 4.01 | same |
| 15 | 1 | 210.3 (305) | 3.11 | same |
| 18 | 1 | 286.1 (415) | 5.44 | same |
| 25 | 1 | 105.5 (153) | 5.50 | same |
| 28 | 3 | 364.0 (528) | 5.00 | 2.28 |
| 31 | 3 | 488.8 (709) | 5.80 | 2.28 |
| 34 | 3 | 486.8 (706) | 4.86 | 2.28 |
| 37 | 3 | 428.2 (621) | 3.08 | 2.28 |
| 43 | 3 | 570.9 (828) | 4.88 | 2.28 |
| 47 | 2 | 433.0 (628) | 3.75 | 0, 3.75, 7.5 |
| 48 | 2 | 433.7 (629) | 3.43 | same |
| 51 | 2 | 426.1 (618) | 5.23 | same |
| 54 | 2 | 584.0 (847) | 5.28 | same |

Ambient: sea-level test stand [guess; not read].

## Wall condition
Heat sink. Wall temperature at the data instant for the film runs [missing]. The chamber starts at ambient; use one assumed wall temperature for the film and no-film cases (about 600 K, guess)
and compare ratios, which depend weakly on it.

## What was measured
- Local heat-transfer coefficient h at 18 stations per run, from transient calorimeters. h = q / (H_aw - H_w) in enthalpy form; **the adiabatic wall state is taken from the injector O/F
  without film, for film sectors too** [printed p.14], so the film's effect appears entirely in h. Compare predicted q_film / q_nofilm (same Pc, O/F, wall temperature) with measured.
- The report's summary quantity, per station and film percentage, fitted over all runs of one injector: C_d in St* Pr*^0.7 = C_d Re_d*^-0.2, St* = h / (rho* V c_p*),
  local diameter, properties at Eckert's reference enthalpy [printed p.14-16].
- Where: single-thermocouple calorimeters in each film sector at stations 1-5; rod calorimeters at station 6 (all sectors) and at 7-19. In the source's figures stations 8-19 are
  averaged over sectors (one curve per injector); station 10 has no value for injector 2; station 2 has none for the 3.75 % sector of injector 1.
- Also measured: wall static pressures; combustion performance (c*) from measured flows.
- Compared: C_d(film) / C_d(no film) at stations 1-6 for injectors 1 and 2 (same firing, same station, so instrument and position effects largely cancel).
  Injector 3 has no film-free sector.
- Uncertainty [missing: no number found in the pages read]. Graph reading error on C_d about 0.0005, 0.001 where symbols overlap.

## Further measurements (fig. 12, correlation coefficient C_d)

Injector 3, which fed 2.28% of the hydrogen as film everywhere: 0.0317, 0.0296, 0.0328, 0.0302, 0.0279, 0.0357 at stations 1 to 6.

### Downstream, averaged over sectors
| station | inj1 | inj2 | inj3 |
|---|---|---|---|
| 7 | 0.0283 | 0.0335 | 0.0346 |
| 8 | 0.0195 | 0.0230 | 0.0212 |
| 9 | 0.0211 | 0.0335 | 0.0309 |
| 10 | 0.0232 | - | 0.0235 |
| 11 | 0.0195 | 0.0195 | 0.0187 |
| 12 | 0.0183 | 0.0222 | 0.0208 |
| 14 | 0.0174 | 0.0152 | 0.0180 |
| 15 | 0.0180 | 0.0151 | 0.0205 |
| 16 | 0.0179 | 0.0204 | 0.0205 |
| 17 | 0.0178 | 0.0199 | 0.0196 |
| 18 | 0.0182 | 0.0193 | 0.0211 |
| 19 | 0.0163 | 0.0212 | 0.0200 |

The report states 100% combustion efficiency from its measured flows (p. 15).

## Sources

### Used
- NASA TN D-6638: https://ntrs.nasa.gov/api/citations/19720009286/downloads/19720009286.pdf

### Spare (not transcribed)
- NASA TP-1098, hydrogen film in a small LOX/GH2 chamber, c* against mixture ratio at several film flows (graph), ablative walls, no Isp: https://ntrs.nasa.gov/citations/19780005181
- NASA TN D-1988 and D-3836, gaseous film in a JP-4/GOX chamber, adiabatic wall temperatures, no performance: https://ntrs.nasa.gov/citations/19630012015 , https://ntrs.nasa.gov/citations/19670008176

### Rejected
- NASA TM-105967 (110 N GH2/GO2): the same hardware as `../film_thruster`.
- NASA CR-135052, CR-121235 (Rousar, Ewen): the film law in use came from this work.
- NASA CR-120926: heated-nitrogen laboratory rig, not a hot fire, same film modeling programme.
- NASA TM-X-3523 (6670 N thruster): one film fraction only.
- TUM GOX/methane film studies: see `../not_compared/tum_round_chamber.md`.

### Not found
- A gaseous-film thruster with measured vacuum Isp at several film flows, other than that of `../film_thruster`.
