# Hot-firing linear aerospikes: what the reports give

Labels: "printed" = number in a table or text; "dwg" = read off a drawing or graph; "der" = derived by me; "guess"; "missing".
Page numbers are the report's printed page; "pdf" is the page of the PDF file.

## Case A: Rocketdyne linear aerospike test beds, LOX/LH2

Sources (both Rocketdyne R-9049, open on NTRS):
- **V1**: Linear Test Bed Final Report, Vol. 1, Test Bed No. 1. https://ntrs.nasa.gov/citations/19740011779
- **V2**: Vol. 2, Test Bed No. 2 (1974). https://ntrs.nasa.gov/citations/19740011780

Two-sided linear plug: two rows of rectangular combustor segments, each row firing along one curved, regeneratively cooled ramp, flat base between the ramp ends,
water-cooled side fences 9 in high (printed, V2 summary, about p3). Sea-level static firing, Santa Susana.

| | TB1 (cases A-01..32) | TB2 (cases A2-01..23) |
|---|---|---|
| segments | 20 (10 per side) | 10 (5 per side) |
| ramp width (along the row) | 10 ft = 3.048 m | 5 ft = 1.524 m |
| total throat area, measured/corrected | 111.38 in2 (V1 p103; test 624-029; printed) | 54.35, 54.89, 55.27 in2 (V2 p85; tests 624-011, -006, -013; printed) |
| design throat area (20 or 10 x 5.13 in2) | 102.6 in2 (der) | 51.3 in2 (der) |
| report's estimated overall area ratio | 115.82 (V1 p103) | 115.82 (V2 p85) |
| base bleed (turbine exhaust) | 2 percent of primary flow, nominal (V2 p93) | 1 or 3 percent of primary flow (V2 p93) |

### Combustor segment (V1 pdf p43, Tables 1 and 2; all printed)
Throat gap 0.456 in (11.58 mm, as cast); throat width (transverse length) 11.250 in; contraction ratio 3.25; combustor convergence half angle 6 deg straight wall;
injector face to throat 5.0 in; internal nozzle: ideal plane-flow bell of area ratio 4.3 truncated to 3.88; throat to segment exit 2.55 in axial.
Design: injector-end chamber pressure 1224 psia, engine MR 5.50, segment MR 5.85. Segment pitch 12 in (der: 10 ft / 10 per side).

### External ramp contour: contour_ltb.csv
- Design (V1 p55, printed): ideal spike for expansion ratio 112.94, truncated at X/Rt = 100 (Rt = throat gap 0.456 in), 24 percent of the length of a 15 deg plane
  conical nozzle of equal area ratio. "A minor contour change" just downstream of the combustor exit reduces the local divergence; it is not dimensioned (missing).
- Coordinates: traced by me from V2 Fig. A-15, p A-38 (pdf p183), a hand-drawn figure in the thrust-vector study appendix. X from the cowl (combustor exit), Y from the
  engine centreplane. Reading error about +/-1 in Y/Rt (+/-12 mm) over most of the length, more at X/Rt < 2 (guess). It is a plot, not a coordinate table.
- Base: at X/Rt = 100 the ramp ends at Y/Rt = 47.5, so base height about 2 x 47.5 x 11.58 mm = 1.10 m (der). Base length = ramp width above.
- Check: cowl-station Y/Rt = 106 (der from the trace) equals 112.94 x (5.13 in2 / 12 in pitch) / 0.456 in = 105.9.
- **Missing**: the angle of the combustor axis to the engine axis, the throat coordinates, and the cowl-side shape. Derive the tilt from the design area ratios by
  Prandtl-Meyer turning, and say so. The ramp tubes are 0.200 in outside diameter (V1 p53), so the real surface is corrugated.

### Operating points: firings.csv
- TB1: V1 Table 5, p99-102 (pdf p115-118). 32 time slices. Pc (injector-end static, printed), engine MR (printed). Thrust-chamber MR, gas-generator/chamber flow ratio
  and gas-generator MR are derived by me from the printed flows.
- TB2: V2 Table 7, p110-112 (pdf p126-128). Pc (average), engine MR, thrust-chamber MR, all printed. A2-01..14 have the ramps in the design position (0,0);
  A2-15..23 have each ramp swung 7 deg outboard (+7,+7) about an upper hinge pin whose position is not dimensioned (missing). Predict (0,0) first.
  Slice time of A2-08 is hard to read (219.0; 212.0 possible). Table 5 of V2 (p85) prints a slightly different chamber MR for 624-006 at 58 s (4.33 vs 4.217).
- **Ambient**: 13.8 psia (printed on V1 p125-127 figures; 13.81 V1 p103; 13.77 V2 p90). Pc_over_Pa uses 13.8.
- **Propellants**: LH2 and LOX, turbopump fed from a gas-generator cycle; combustors regeneratively cooled. Injector inlet temperatures: missing (V1 design figures use
  537 R for the injection temperature; treat as unconfirmed).
- **Base gas**: fuel-rich turbine exhaust. V1 p104, test 624-029: fuel turbine exit 1030 R, oxidizer turbine exit (in series) 886 R (printed). For TB1 all of it
  goes to the base (der: 2.1 percent of chamber flow). For TB2 only part does; the rest is dumped overboard through a system whose thrust contribution is not stated.
  Which TB2 tests used 1 percent and which 3 percent: missing (3 percent appears to be the usual setting).

### What was measured (values in the csv files)
- Engine axial thrust and specific impulse (includes the gas-generator flow); chamber characteristic velocity efficiency.
- TB1: ramp wall static pressure at about X/Rt = 10.5, 28, 47, 68, 88 (station positions dwg, V1 p125-127) in three chamber-pressure groups
  (about 650, 860-900, 1220 psia); average base pressure over pressure ratio about 45-85, and its distribution (V1 p130-131). Ramp tubes were rippled near the
  upstream tap (V1 p123).
- TB2: average base pressure (20 taps) against pressure ratio (V2 p97); thrust with hinged ramps.

### Cautions
- Throat area changed with run time by erosion (about 2 percent steps, V2 p88), so the single printed At per test bed carries about +/-2 percent (der).
  Thrust scales with At x Pc: state which At you used. The design At is about 6-8 percent below the measured one.
- Pc is injector-end; the nozzle stagnation pressure is lower by the Rayleigh loss (contraction ratio 3.25).

## Case B: 3-cell linear (one-sided) aerospike ramp, GH2/GO2 (not compared: no contour)

Source: C.-H. Wang, Y. Liu, L.-Z. Qin, "Aerospike nozzle contour design and its performance validation", Acta Astronautica 64 (2009) 1264-1275.
Open copy used: http://servidor.demec.ufpr.br/CFD/bibliografia/propulsao/2009_AA_Wang_Liu_Qin.pdf  (journal page numbers below). Only section 7 is this case.

| quantity | value | source |
|---|---|---|
| layout | three round-to-rectangle primary nozzles on one plug ramp | p1271, Fig. 11 |
| primary throat diameter (each of 3) | 16 mm, so total At = 603 mm2 (der) | p1271 |
| primary area ratio | 5.77; transition to rounded rectangle starts at area ratio 1.38; exit 39.5 x 31.6 mm, corner radius 10 mm | p1271, Fig. 12 (dwg) |
| primary nozzle length label, outer dia | 120.0 mm, 56 mm; chamber bore 40 mm | Fig. 12 |
| cell pitch, ramp width | 66 mm, 200 mm | p1271 |
| nozzle inclination | 37.5 deg | p1271 |
| overall area ratio, design NPR | 80, 1139 | p1271 |
| design Pc, MR, Tc, gamma, R, total flow | 3.85 MPa, 5.46, 3427 K, 1.198, 632 J/(kg K), 0.901 kg/s | Table 1 p1272 (printed design values) |
| contour recipe | Angelino plug approximated by parabola + cubic; primary arcs Rtu = 3 Rt, Rtd = Rt, then parabola | p1265-1267 |
| propellants | gaseous H2 and O2 at ambient temperature; H2 film holes in the injector face (36 x 1 mm) | p1268, p1272 |

Operating points (two tests, p1272-1273):
| case | Pc | ambient | MR |
|---|---|---|---|
| B-1 (NPR about 50) | 3.4 MPa | 68 kPa (der = Pc/NPR) | 5.62 or 5.36 (pairing not stated) |
| B-2 (NPR about 350) | 3.4 MPa | 9.7 kPa (der) | the other one |

**Missing**: contour coordinates and polynomial coefficients; plug length and truncation (pressure taps reach X = 0.446 m, so the ramp is at least that long, dwg
Fig. 16); base bleed flow for these two tests; measured throat area; MR pairing. Tap positions X = 0.046, 0.133, 0.226, 0.335, 0.446 m (dwg, Fig. 16, +/-0.005 m).
No CSV: rebuild the contour from the recipe and state the assumptions.

Measured: thrust efficiency (measured CF over the isentropic CF at that NPR, CF = F/(Pc At), p1268), thrust, ramp wall pressure at the five taps.

## Further measurements on case A

- Test 624-029 (V1 p. 103): 206,520 lbf, 340.87 s, c* 7,541.6 ft/s, "c* efficiency nozzle" 0.971, oxygen 512.99 and fuel 92.87 lb/s, of which 507.17 and 86.07 through the chambers.
- V2 p. 85: 624-011, 53,728 lbf, 334.45 s, c* efficiency 1.017; 624-006, 76,070 lbf (Table 7 prints 75,945), 340.95 s, 1.029; 624-013, 95,929 lbf, 339.72 s, 1.023.
- V2 p. 90 to 93: test bed 1's mean at 1,120 psia, mixture 5.5: 345.5 s (2 sigma 1.6%). Vacuum Isp projected from the stand's data, not measured: 455.7 s.
- Base pressure, in the text: 0.96 of the outside pressure on bed 1, 0.96 to 1.00 on bed 2.

### Case B, measured

- Thrust efficiency (p.1273, Figs. 17 text): 92.0-93.5 percent near NPR 50; 95.0-96.0 percent near NPR 350.
- Thrust and chamber pressure (p.1272-1273, text and Fig. 15): 3500 N and 3.4 MPa for one test, 3000 N and 3.4 MPa for the other. The text (p.1272) attaches 3500 N to NPR 350
  (Fig. 15) and gives the 3000 N values as the NPR 50 test.
- Ramp wall pressure, MPa (Fig. 16, p.1273; reading error +/-0.003):

| X, m | NPR 50 | NPR 350 |
|---|---|---|
| 0.046 | 0.069 | 0.076 |
| 0.133 | 0.119 | 0.022 |
| 0.226 | 0.072 | 0.017 |
| 0.335 | 0.083 | 0.012 |
| 0.446 | 0.086 | 0.013 |

- The paper also plots its own CFD (about 90 percent efficiency at NPR 50): not a measurement.
