# Plug nozzle blind cases: inputs only

No measured outcomes here. Coordinates are in geometry_caseA.csv / geometry_caseB.csv (x from shroud lip, positive downstream, r from axis, metres, plus the printed values). Page numbers are the report's printed page numbers. "Tab" = printed number; "dwg" = printed on a drawing; "der" = derived by me.

## Case A: 15 deg conical plug, full-length and truncated (PRIMARY, has wall pressures)

Report: B. L. Berrier, "Effect of plug and shroud geometry variables on plug-nozzle performance at transonic speeds", NASA TN, NTRS 19690012101 (March 1969).
Configurations: **8-R-0** (full length) and **8-F-30** (30 percent of length cut off, flat base). Extras with the same shroud: 8-F-73 and 8-F-100. Run at M = 0 (static) only.

| quantity | as printed | SI | source |
|---|---|---|---|
| gas | decomposition products of 90 percent H2O2, gamma 1.266 | same | p1, p6 |
| jet total temperature | 1013 K (summary; individual runs not listed) | 1013 K | p1 |
| molar mass, gas constant | not printed | 22.10 g/mol, R = 376 J/(kg K) (der: 90 percent by mass, fully decomposed) | |
| ambient | atmospheric, static test; value not printed (the report's theory runs use 1.0133e5 N/m2) | about 101.3 kPa (assumed) | p20 |
| pressure ratio pt,j/p_inf | set per run (lists below) | pt = ratio x ambient | figs 11, 17, 23 |
| design pressure ratio | 16.5 (exit Mach 2.46) | | p6 |
| A*/A_max | 0.25 (A_max diameter 15.24 cm) | A* = 45.60 cm2 = 4.560e-3 m2 (der) | Table I p33 |
| Ae/A* | 2.94 | | Table I |
| throat | inclined annulus from shroud lip to plug, flow angle set by the 15 deg plug | | Table I sketch |
| shroud A | boattail angle 8 deg, internal lip angle 8 deg; lip inner dia 12.95 cm, outer 13.36 cm; max inner dia 13.72 cm; inlet dia 12.57 cm with 15 deg divergence | | dwg, fig 5(a) p38 |
| plug | tabulated r(x2), then 15 deg cone; max radius 5.36 cm | | tab on dwg, fig 5(b) p39 |
| reference length l | 19.51 cm, lip to tip of the full plug | 0.1951 m | Table I, p4 |
| lip station in plug frame | not printed: x2 = 6.14 cm (der: full tip 25.65 minus 19.51) | | |
| truncation | 8-F-30: flat base at x2 = 19.76 cm, r = 1.57 cm | x = 0.1362 m, r = 0.0157 m | fig 5(b) |
| base flow | none (no bleed) | | |

Unclear: (1) Shroud inner blends are not dimensioned; the drawing's 3.12 cm station for the last convergence does not match a straight 8 deg line (2.74 cm), so there is a fillet. (2) Using the printed lip diameter, the annulus gives Ae/A* slightly different from 2.94; check your throat area against 45.60 cm2. (3) Shroud-to-plug axial registration rests on the derived x2 = 6.14 cm. (4) Thrust scatter: report cites catalyst-bed and throat-area errors, p9.

Measured (values sealed):
- Plug wall static pressure p/pt. Rows at 22.5 deg (all stations) and 202.5 deg (some); the figures call the second row "180 deg". Stations x/l = -0.028, -0.005, 0.076, 0.141, 0.206, 0.271, 0.336, 0.401, 0.466, 0.531, 0.597, 0.662, and on 8-R-0 also 0.727, 0.792, 0.857, 0.929 (orifice list fig 5(b); x = x2 - 6.14 cm).
  - 8-R-0 at NPR 1.38, 1.99, 2.47, 2.87, 4.04
  - 8-F-30 at NPR 1.50, 2.07, 2.61, 3.14, 4.03
- Base pressure on 8-F-30: orifices at r = 0, 0.51, 0.76, 1.02, 1.40 cm. Average pb/pt at NPR 1.50, 2.07, 2.61, 3.14, 4.03; Cp,b = (pb - p_inf)/p_inf also at 3.78.
- Static thrust-minus-drag coefficient (F - D)/(p_inf A_max), A_max = 182.41 cm2. D is external boattail pressure plus friction drag (p8, eq. 1). 8-R-0 at NPR 2.00, 2.47, 2.87, 4.04; 8-F-30 at 1.90, 2.07, 2.61, 2.78, 3.14, 3.78, 4.03.
- Ideal thrust for reference: eq. 3 p8, F_i = mdot sqrt(2 R g/(g-1) Tt (1 - (p_inf/pt)^((g-1)/g))).

Limitation: every static point is far below the design pressure ratio (overexpanded). Case B covers high ratios.

## Case B: annular isentropic plug, rocket-like, high pressure ratio (PRIMARY for thrust and base pressure)

Report: R. A. Wasko, "Performance of annular plug and expansion-deflection nozzles including external flow effects at transonic Mach numbers", NASA TN D-4462 (April 1968), NTRS 19680010861. Read its errata sheet (page 2 of the PDF).
Configurations: full-length plug, and 21, 10 and 0 percent length plugs (percent of lip-to-tip length), all with internal expansion. Quiescent, no secondary flow.

| quantity | as printed | SI | source |
|---|---|---|---|
| gas | dried air, gamma 1.4 | | p3, p8 |
| total temperature | NOT PRINTED | assume about 290 K (guess); ratios are nearly independent of it | |
| chamber pressure | 1000 psia; lower for the points with NPR below 68 | 6.895 MPa | p12-13 |
| pressure ratio Pc/p0 | about 20 to 900 | ambient = Pc/NPR | figs 7, 8 |
| internal design Pc/p0, area ratio | 68, 6.3 | | p8 |
| overall design Pc/p0, area ratio, exit Mach | 290, 16.56, 4.5 | | p8 |
| average lip-station Mach | 3.42 | | p8 |
| lip station | X = 13.074 in from full-plug tip | 0.33208 m | dwg fig 4(a) p6 |
| lip diameter label | 7.62 in (19.35 cm), read as outer lip diameter (der); inner wall r = 3.764 in at lip | 0.09561 m inner | fig 4(a) |
| plug and shroud walls | table of X, R1 (plug), R2 (shroud) | | tab on dwg, fig 4(a) |
| plug between X = 10.25 and 16.344 | straight cone, 16.6 deg | | fig 4(a) |
| external boattail | 15 deg conical, model dia 8.5 in | 0.2159 m | fig 4(a), p9 |
| 21 percent plug | ends 2.824 in past lip, base dia 3.974 in | x = 0.07173 m, dia 0.10094 m | fig 4(b) p7 |
| 10 percent plug | ends 1.307 in past lip, base dia 4.879 in | x = 0.03320 m, dia 0.12393 m | fig 4(b) |
| 0 percent plug | base at lip station; dia not printed | dia 0.1437 m (der from cone) | |
| base passage | central passage 3.44 in dia (8.74 cm) for bleed, open or covered by a perforated plate | 0.0874 m | p9 |

Unclear: (1) Throat area is not printed. Take it from the internal area ratio: annulus at lip / 6.3 (about 1.98e-3 m2, der). The minimum plug-to-shroud distance computed from the coarse table is near the plug corner and gives about 1.63e-3 m2 (der, linear interpolation); the two disagree, so smooth the throat or scale to the stated 6.3 and say which. (2) Which base cover was on for the no-bleed runs is not stated clearly. (3) Table R2 column header and one arrow label are corrected by the errata. (4) Figure 7(b) ordinate labels are corrected by the errata. (5) No plug wall pressures.

Measured (values sealed):
- Primary weight flow and axial force. Reported as F/Fi (Fi from measured weight flow and Pc/p0). Full plug about 22 points from NPR 22 to 840 (fig 7(b)); 21 percent at about 69, 90, 121, 132, 275, 536, 806; 10 percent at 70, 132, 213, 270, 524, 886; 0 percent at 70, 214, 269, 280, 529, 875 (fig 7(c)).
- Average base pb/p0 for 10 percent (orifices at r = 2.113 and 2.33 in) at NPR 72, 93, 123, 142, 223, 290, 375, 531, 920 and 0 percent (r = 2.33 and 2.65 in) at 72, 92, 137, 221, 286, 370, 539, 883 (fig 8, instrumentation fig 5 p11). Not measured on the 21 percent plug.
- Item 3 extra: expansion-deflection nozzle (coordinates fig 4(d)), thrust and base pressure. Not transcribed to CSV.

## Case C (RESERVE, not transcribed): 10 deg conical plug with wall pressures up to high ratio

Bresnahan and Johns, NASA report NTRS 19680020481 (1968). Dry air at room temperature. Full, 50 and 30 percent plugs; design pressure ratio 26.3; static pressure ratios up to about 22; plug wall pressures (fig 10), efficiency (figs 8, 13, 17). Geometry (fig 3, p14): 10 deg half angle, 19.4 in throat to tip, plug max dia 6.73 in, model dia 8.5 in, lip dia 8.0 in, shroud positions x/d and internal area ratios in Table I. Missing: plug throat contour coordinates. Use only if you accept a reconstructed throat.
