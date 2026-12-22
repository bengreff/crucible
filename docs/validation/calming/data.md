# Calming of the wall layer: what the reports give

Labels: [printed] = stated in the source; [derived] = computed from printed numbers; [guess]; [missing].
"p." = printed page, "PDF p." = page of the NTRS PDF. Everything here is taken from printed tables or text; nothing was read off a graph unless marked.

---
## A1a and A1b. Two heated-air nozzles, water cooled, six stagnation pressures each
Source: Boldman and Ehlers, "Heat Transfer and Boundary Layer in Conical Nozzles", NASA TN D-6594, 1972. https://ntrs.nasa.gov/citations/19720008558
A different nozzle and laboratory from the JPL case in `../heat_flux_jpl/`. A1a and A1b share facility, inlet and throat size.

### Common
- Gas: air. Nominal T0 = 539 K (970 R) [printed p.6]; per-run values below [printed Table VII, PDF p.47-48].
- Upstream: constant-diameter inlet pipe, inner diameter 16.51 cm, "inlet 2": uncooled (adiabatic wall), 43.1 cm from its leading edge to the nozzle entrance. The boundary layer is bled off
  at the leading edge, so it starts there [printed p.6, Fig.2a PDF p.52, Table I p.23]. (A survey station 1 sits 22.9 cm after the leading edge.)
- Nozzles: stainless steel, water cooled, throat diameter and throat radius of curvature both nominally 3.8 cm (1.5 in) [printed p.5]. "Smooth" surface is the case used here
  (the source also ran roughened walls; not used). Roughness value of the smooth wall [missing in the pages read].
- Exhaust: facility exhaust; back pressure [missing]. The diverging part is taken as flowing full [guess].

| | A1a, 30-15 | A1b, 60-15 |
|---|---|---|
| convergent half-angle | 30 deg | 60 deg |
| divergent half-angle | 15 deg | 15 deg |
| throat diameter, measured station table | 3.790 cm | 3.807 cm |
| exit/throat area ratio [printed p.5] | 25.3 | 3.32 |
| throat to nozzle entrance [printed Tables II, III, p.24-25] | 12.032 cm (4.737 in) | 5.852 cm (2.304 in) |
| throat to exit, drawing [printed same] | 28.9 cm | 6.4 cm |
| contraction area ratio [printed same] | 18.98 | 18.80 |

### Geometry files
- `stations_30deg.csv`, `stations_60deg.csv`: measuring stations, x from the throat (negative upstream) and local diameter [printed Tables II p.24, III p.25].
- `contour_30deg.csv`, `contour_60deg.csv`: full wall, x_m and r_m, [derived]: cone, circular throat arc of radius 3.8 cm, cone, from the 16.51 cm entrance to the exit (19.1 cm and
  6.93 cm diameter, from the drawings). Matches the printed station diameters within 0.055 cm (30 deg) and 0.039 cm (60 deg). Any rounding of the entrance corner is [missing]; taken sharp.

### Runs (smooth wall, inlet 2) [printed Table VII, PDF p.47-48]
| nominal P0, N/cm2 | A1a: P0 N/cm2, T0 K | A1b: P0 N/cm2, T0 K |
|---|---|---|
| 206.8 | 206.8, 539.3 | 206.8, 539.2 |
| 110.3 | 109.6, 539.6 | 110.6, 539.2 |
| 75.8 | 75.8, 537.9 | 75.8, 539.2 |
| 51.7 | 51.9, 540.4 | 52.0, 539.2 |
| 31.0 | 30.9, 539.0 | 30.6, 539.2 |
| 20.7 | 20.1, 538.3 | 20.3, 539.2 |

(1 N/cm2 = 10 kPa.) Throat-diameter Reynolds number runs from roughly 5e5 to 5e6 [derived, rough: choked air, viscosity at throat static temperature].

### Wall temperature (measured input)
`wall_temperature_30deg.csv`, `wall_temperature_60deg.csv`: K at every station for each run [printed Table VI, PDF p.39 and 41; checked against the U.S.-unit copy, PDF p.40 and 42, all agree].
In the printed 30-deg SI table station 18 shows x = 18.889 cm in one block; 13.889 cm is right (other tables). Inlet wall: adiabatic.

### What was measured, where
- Heat transfer coefficient at each station, each run: 19 stations (A1a, numbered 2-20), 14 stations (A1b, numbered 2-15).
- Definition [printed p.7]: h_i = q / (i_ad - i_w), an enthalpy-based coefficient in g/(cm2 s); 1 g/(cm2 s) = 10 kg/(m2 s), so q [W/m2] = 10 h_i (i_ad - i_w) with i in J/kg.
  i_ad = i_s + r (i_0 - i_s), r = Pr^(1/3), Pr = 0.71 [printed p.7]; i_s static, i_0 stagnation, i_w at the measured wall temperature.
- Also measured, not transcribed: wall static pressure ratio (Table IV), boundary-layer surveys in the inlet and nozzle.
- Uncertainty: the plug heat-flux meters have an air gap that can make measured heat flux high by up to 10 %; other heat-flux errors < 3 %; wall temperature about 1 %
  [printed in the companion report NASA TN D-4177, p.8-9, same method].

---
## A2. Flat wall of a water-table-sized air channel with a constant-acceleration region and recovery
Source: Kearney, Moffat, Kays, "The Turbulent Boundary Layer: Experimental Heat Transfer with Strong Favorable Pressure Gradients and Blowing", NASA CR-110653, Stanford HMT-12, 1970.
https://ntrs.nasa.gov/citations/19700023543   Run 070869-1 (no blowing, nominal K = 2.55e-6). K = (nu/U^2) dU/dx.

- Gas: air, low speed (23 to 68 ft/s). Run conditions [printed PDF p.146]: free-stream gas temperature 72.37 F (295.6 K); barometer 29.90 inHg (101.25 kPa); relative humidity 0.56.
- Channel: rectangular, 6 x 20 in at entrance (0.152 x 0.508 m), 8 ft long; heated lower wall is the test surface; upper wall shaped to give the velocity history. Boundary-layer trip
  1/16 in high x 1/4 in wide; the acceleration region is 20 in long and begins 16 in downstream of the trip [printed p.15].
- Test wall: 24 porous bronze segments, each 4 in (0.1016 m) long, electrically heated; x in inches, plate n centred at x = 4n - 2 in. No blowing. Zero transpiration.
- Free-stream turbulence intensity nominally 0.7 % [printed PDF p.116].
- `plate_kearney_070869_inputs.csv`: free-stream velocity (the imposed acceleration history) and wall temperature against x [printed PDF p.146].
- Starting condition at x = 13.81 in (0.3508 m), upstream of the acceleration (measured, an input) [printed PDF p.146, profile summary]:
  momentum thickness 0.0646 in (1.641 mm); enthalpy thickness 0.0536 in (1.361 mm); velocity thickness 0.540 in (13.72 mm); thermal thickness 0.556 in (14.12 mm).
- Heating starts at the first segment [guess from the tabulated data starting at plate 2; check against the starting enthalpy thickness above].

### What was measured, where
- Stanton number (plate average) on plates 2-23, x = 6 to 90 in, covering before, during and after the acceleration; two repeat runs.
- Enthalpy-thickness Reynolds number on the same plates.
- Momentum-thickness Reynolds number and cf/2 at x = 21.81, 25.86, 29.81, 33.59, 37.46 in.
- Also in the source, not transcribed: mean and turbulence profiles.
- Uncertainty intervals: source Table VI and VII (PDF p.125-126), 20:1 odds; a single Stanton-number figure was not extracted.

### Further measurements on the flat wall (run 070869-1)

Skin friction from velocity profiles: at x = 13.81, 21.81, 25.86, 29.81, 33.59 and 37.46 in, momentum Reynolds number 754, 817, 738, 665, 595, 550 and cf/2 0.00250, 0.00255, 0.00260, 0.00260, 0.00257, 0.00248.
Two repeats of the Stanton numbers (070869-2 and, another day, 071669-1) agree within 1.7%.
The U.S.-unit page of the 60 degree nozzle's heat transfer sits 0.6 to 0.7% above the SI page; SI is used.

## Sources

### Used
- NASA TN D-6594, conical 30-15 and 60-15 nozzles, tabulated: https://ntrs.nasa.gov/api/citations/19720008558/downloads/19720008558.pdf
- NASA TN D-4177, same facility, used only for the heat-flux meter error statement: https://ntrs.nasa.gov/api/citations/19670026608/downloads/19670026608.pdf
- NASA CR-110653 (Stanford HMT-12), tabulated accelerated wall: https://ntrs.nasa.gov/api/citations/19700023543/downloads/19700023543.pdf

### Looked at or found, not used
- NASA TN D-4788 (conical nozzles, same facility): overlaps TN D-6594, data mainly in figures. https://ntrs.nasa.gov/citations/19680024170
- NASA TN D-3221, D-5356, D-5887, D-6595: same facility; graphs, roughness study or analysis.
- JPL CR-67025 / CR-57326 (Back, Massier, Gier): same nozzle family as the case already in heat_flux_jpl.
- JPL TR 32-728: laminar prediction method, not a new test. NASA TM-X-61900: solid motor, combustion gas with particles.
- NASA CR-110618 and CR-103308 (Thielbahr, HMT-6): same apparatus as HMT-12; a spare case if another is wanted.
- NASA CR-104140 (HMT-4): same apparatus, hydrodynamics only.
- Moretti and Kays; Jones and Launder: not found by the NTRS searches made; not pursued.
- JPL nozzle tests of laminarization by Back, Cuffel, Massier (ASME 69-HT-56): no open copy searched out.

### Not done
- A second laboratory for the nozzle cases. NASA TM-100917 and its references were not opened.
