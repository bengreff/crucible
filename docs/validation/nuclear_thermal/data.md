# Nuclear thermal tests: what the reports give

Compiled 21 December 2026. "PDF p." = page of the PDF, not the printed number.
Labels: MEASURED / DESIGN / PREDICTED (pre-test calculation) / DERIVED (by me) / NOT FOUND.

## Sources
- [F] J. L. Finseth, "Rover nuclear rocket engine program: Overview of Rover engine tests", NASA CR-184270, Feb 1991. https://ntrs.nasa.gov/api/citations/19920005899/downloads/19920005899.pdf (secondary compilation; scanned, OCR'd)
- [S] Aerojet, "XE-Prime EP-5C full power test, SPEAR report", NTO-R-0171, 1969. https://www.osti.gov/servlets/purl/4234540 (primary)
- [X] XE-Prime engine final report Vol. 2, RN-S-0510. https://www.osti.gov/servlets/purl/4217473
- [A] Aerojet NERVA Summary Report CY'67, RN-A-0010. https://www.osti.gov/servlets/purl/4246606 (primary)
- [P2] Phoebus-2 nozzle design program, preliminary design summary, RP-SR-0001 Vol. I, 1965. https://www.osti.gov/servlets/purl/4160026

=====================================================================
## 1. XE-Prime (XE'), EP-5C full power test, 11 June 1969   [MOST COMPLETE]
Engine test stand ETS-1, fired DOWNWARD into a diffuser duct. Hot-bleed turbopump cycle.

### Chamber conditions, six steady-state holds (MEASURED) [S] SPEAR Memo No. 26, table of steady state parameters, PDF p.321 (same values PDF p.9)
| Range time (s) | Tc (deg R) | Pc (psia) | Ambient, test compartment (psia) [F] App. D |
|---|---|---|---|
| 38630-35 | 2387.6 | 191.6 | 1.19 (F p.254) |
| 38690-95 | 3127.6 | 260.8 | 1.13 (F p.255) |
| 38830-35 | 3643.8 | 336.8 | 1.23 (F p.258) |
| 38858-63 | 3800.2 | 419.6 | 1.36 (F p.259) |
| 38935-40 (FULL POWER) | 4100.0 | 552.5 | 1.64 (F p.260) |
| 39200-05 | 1956.5 | 150.9 | OCR reads "243", probably 2.43 (F p.253; check the scan) |

- Full-power ambient cross-check: [S] PDF p.10 and p.135: test cell (ETC) pressure "I.65 psia" at "557.5 psia" peak chamber pressure; says it was never high enough to cause nozzle flow separation.
- Tc method: MEASURED, average of five W-5Re/W-26Re chamber thermocouples TE138, TE139, TE140, TE141, TE144. TE141 read about 160 deg R below the other four and was kept in the average. [S] PDF p.322
- Pc method: average of transducers PT148, PT149, PT151. [S] PDF p.322
- Caveat: the report says the full-power hold was too short for complete stabilization before transfer-function steps began. [S] PDF p.322

### Uncertainty (chamber averages) [S] SPEAR Memo 26 Table I, PDF p.323 (order = 38630, 38690, 38830, 38858, 38935, 39200)
- Pc predicted uncertainty "U" (psia): 2.22, 2.22, 2.22, 2.25, 3.22, 2.22. Data scatter 3 sigma (psia): 0.63, 0.57, 0.66, 1.02, 1.11, 1.44
- Tc predicted uncertainty "U" (deg R): 15.90, 20.08, 22.24, 22.73, 24.00, 14.03. Data scatter 3 sigma (deg R): 3.00, 3.42, 4.89, 6.81, 5.70, 3.03
- Thrust-chamber W-Re thermocouples: "3-sigma predicted system measurement uncertainty of +35-58 R and no bias" (sign is probably +/-, OCR) [X] PDF p.395. This is larger than the SPEAR average above; use it as the conservative figure.
- These are instrument uncertainties. They do not include stratification (how well wall-region probes represent the mixed-mean gas).

### Nozzle
- Convergent-divergent, CONICAL: convergent half angle 45 deg, divergent half angle 17.5 deg, expansion area ratio 10:1. [F] PDF p.123
- Cooling: regenerative, hydrogen in stainless U-tubes in a steel jacket. Pump discharge -> nozzle tubes -> reflector -> core. [F] PDF p.123
- Hot bleed port in the convergent section takes chamber gas (diluted) to drive the turbine; turbine exhaust leaves through separate small nozzles. So total pump flow is not main-nozzle flow. [F] PDF p.123-124
- Throat diameter/area: NOT FOUND for the XE nozzle. See "proxy" below.
- Contraction area ratio, exit diameter, wall temperature, throat radius of curvature: NOT FOUND.
- PROXY (not confirmed for XE): NRX-A6 as-measured nozzle throat area 59.173 in^2 [A] PDF p.238. [F] p.105 and p.123 indicate XE and the NRX engine-series nozzles share the Aerojet U-tube 10:1 design. DERIVED from that area: throat diameter 8.680 in, exit area 591.73 in^2, exit diameter 27.45 in (geometric, cold).

### Power and duration
- Reactor power: not usable as an input: the report's steady-state thermal power is computed from hydrogen flow and temperature rise (NERVA Best Estimate program, [S] PDF p.322).
- Full-power hold about 3.5 minutes. [S] PDF p.9, [F] p.124
- Chamber bypass: core inlet flow is less than total reflector/shield flow (some cooling/diluent flow is routed elsewhere). Whether any unfueled-channel / tie-rod coolant mixes into the chamber: not stated in what I read.

=====================================================================
## 2. NRX-A6, full power run 15 December 1967 (test cell reactor test, not an engine)

- Pc: "4089 kPa (593 psia)" nominal [F] PDF p.116; Table C-1 (p.144) prints average 4151 kPa. The two disagree.
- Tc: "2300 K (4140 R)" [F] p.116; hold "at or above 2278 K (4100 R)"; Table C-1 (p.144) prints "2406" K chamber, 2558 K fuel exit. The two Tc values disagree by about 100 K.
- Tc method: thermocouples near the nozzle wall; [F] p.116 says they read LOWER than predicted, attributed to gas stratification / non-turbulent flow at the wall. So the indicated Tc is suspect.
- Uncertainty: the thermocouple figure in [X] p.395 is stated for "NRX and XE" thrust-chamber thermocouples: 3-sigma +35-58 R. Pc uncertainty: NOT FOUND.
- Nozzle: throat area "59.173 in^2", as measured [A] PDF p.238 (footnote to Table 10). DERIVED throat diameter 8.680 in.
- Expansion ratio 10:1, Aerojet steel-jacketed U-tube, regeneratively hydrogen cooled: stated for the NRX/EST / NRX-A3 nozzle [F] p.105, NOT restated for A6. Conical 45/17.5 deg is stated for XE only [F] p.123.
- Contraction ratio, wall temperature: NOT FOUND. Exit diameter: DERIVED 27.45 in if 10:1 holds.
- Pre-test PREDICTED state point, 100% case [A] Table 10, PDF p.238: nozzle (coolant) inlet 883 psia / 53 R; core inlet 704 psia / 210 R; core outlet 571 psia / 4090 R.
- Ambient: NOT FOUND in sources. Guess only: open air at the Nevada site, roughly 12.5-13 psia, exhaust upward.
- Time: full power hold 60 min [F] p.116; Table C-1 "3623" s at full power; Table C-2 (p.145) 3717 s at 4100 R and over.
- Reactor power: determination method not established; NOT supplied.
- Bypass/tie-rod flow into chamber: NOT FOUND.

=====================================================================
## 3. Pewee 1, endurance run 4 December 1968 (test cell C; reactor test)
(An NRDS effluent report dates the third run 11 Dec 1968; [F] says 4 Dec.)
- DESIGN full-power state point, [F] Fig. 37, PDF p.85: nozzle chamber P = 621 psia, T = 3306 deg R. Text p.86: "4275 kPa (620 psia)", "1833 K (3300 R)".
- Test values [F] Table C-1 p.144 (MEASURED/compiled): chamber T 1803 K, chamber P 4344 kPa. Fuel exit (not chamber) 2539 K.
- Tc method: NOT FOUND (chamber is a mix of fuel-exit gas and cold tie-tube gas).
- Bypass: YES. Tie-tube (support element) coolant discharges into the nozzle chamber and mixes [F] p.86. (The split is a flow value and is left out.)
- Nozzle: regeneratively cooled U-tube (LA-3962-MS, OSTI 1083322, mentions Pewee 1 nozzle U-tubes). Throat, area ratios, contour: NOT FOUND. So Pewee cannot be compared.
- Time: two 20 min full power holds, "40 minutes" total [F] p.86.
- Ambient, uncertainty: NOT FOUND. Power: method not established; not supplied.
- Primary report LA-4217(-MS), OSTI 4454283: no full text online.

=====================================================================
## 4. Phoebus 2A, June-July 1968
- Chamber T 2256 K, chamber P 3827 kPa (average full power) [F] Table C-1 p.144. Method NOT FOUND; [F] p.78 area says nozzle-inlet thermocouples performed poorly in the 8 June run.
- Nozzle: PRELIMINARY DESIGN ONLY [P2] PDF p.37: conical, 45 deg convergence, 17.5 deg divergence, throat diameter "16.912 in" (area 224.641 in^2; sized from design flow), expansion ratio 7.0:1, chamber diameter 59.00 in, upstream/downstream throat radius 8.0 / 4.0 in (second OCR'd digit, check scan). DERIVED chamber/throat area ratio 12.2. As-built values NOT confirmed. Regeneratively cooled U-tube.
- Time at full power 744 s (Table C-1); "12.5 minutes above 4000 MW" [F] p.76.
- Tie-tube flow exists; mixing into chamber not confirmed here. Ambient, uncertainty, as-built geometry: NOT FOUND.

## 5. Phoebus 1B, 23 February 1967
- Chamber T 2094 K (2244 peak), chamber P 5075 kPa [F] Table C-1 p.144. Geometry, method, ambient, uncertainty: NOT FOUND.
- 46 minutes duration, 30 min above 1250 MW [F] p.73 (power method not established).

## 6. NRX/EST, Feb-Mar 1966
- Chamber T 2292 K, chamber P 4047 kPa [F] Table C-1 p.144. Hot-bleed cycle, Aerojet 10:1 U-tube nozzle with bleed port [F] p.105. Throat NOT FOUND (A6 proxy as above). 830 s at full power.

=====================================================================
## Missing overall
- XE-Prime throat area as built (look in Aerojet Design Data Book RN-S-0289A, which [S] cites for throat area; not found online), contraction ratio, wall temperature.
- Pewee nozzle geometry entirely. Phoebus 1B geometry. As-built Phoebus 2A geometry.
- Independently determined reactor power for any test.

## What was measured

M = measured, I = inferred or calculated, D = design or predicted. Sources by the letters above.

### XE-Prime EP-5C, 11 June 1969
[S] PDF p.321 (also p.9). "CHAMBER NOZZLE FLOW" is I: arithmetic mean of choked-flow formula from Pc,Tc and the pump-inlet turbine flowmeter FE014 minus off-takes (p.322).
| E | hold | flow lb/s | provenance |
|---|---|---|---|
| E1 | 38630-35 | 32.5 | I |
| E2 | 38690-95 | 38.3 | I |
| E3 | 38830-35 | 45.8 | I |
| E4 | 38858-63 | 55.7 | I |
| E5 | 38935-40 full power | 70.5 | I |
| E6 | 39200-05 | 28.8 | I |

E7. [S] PDF p.323 Table I: flow uncertainty U (lb/s), choked: 0.63,0.71,0.82,0.98,1.21,0.53; engine balance: 0.59,0.69,0.81,0.98,1.24,0.53.
E8. [S] p.~(Flow section, near line 14760 of text): at range 38690 and 38940 flowmeter-based and choked-flow values differ by about 2 and 4 lb/s; a listed throat flow of 69.03 lb/s at 38940. I.
E9. [F] App. D PDF p.249-260 station tables: nozzle chamber flow and pump-inlet flow per hold (pump inlet/outlet flow M by flowmeter; chamber flow I). Full power (p.260): pump inlet 79.7 actual / 79.0 predicted lb/s. Other holds: 16.0, 16.7, 22.7, 26.3, 32.7, 37.1, 43.6, 56.2, 42.7, 63.3 lb/s pump inlet (various EPs); chamber flow 14.6, 15.0, 23.8 lb/s on low-power holds.
E10. [F] p.123 (D): engine thrust 246663 N (55430 lb); nozzle flow 31.8 kg/s (70.0 lb/s); total flow 35.8 kg/s (79.0 lb/s); overall Isp 710 s at rated conditions.
E11. [F] Table C-1 p.144 (compiled): flow 32.8 kg/s; ideal vacuum Isp ">841" s (I, theoretical from fuel exit temperature).
E12. [F] summary text PDF p.10: XE-Prime "achieved 244750 N (55000 lb)" thrust (provenance unclear).
E13. Aerojet RN-Q-0050 (OSTI 4237615) Tables 8 and 9 (EP-III, not EP-5C; intermediate holds, 196 and 266 psia chamber): overall thrust 18518 / 25477 lbf; main chamber thrust 17926 / 24620; turbine exhaust thrust 592 / 857; overall Isp 530 / 611; chamber Isp 570 / 654; turbine Isp 170 / 212; chamber flow 32.3 / 38.0 lb/s actual (31.5 / 37.7 predicted). Thrust provenance not stated, probably I (computed).

### NRX-A6
E14. [F] p.116: propellant flow 32.7 kg/s (72 lb/s), nominal (compiled; likely M/I).
E15. [F] Table C-1 p.144: flow 32.7 kg/s; ideal vacuum Isp 869 s (I).
E16. [A] Table 10 PDF p.238 (D/predicted): flow 71.3 lb/s at 100% (56.3 at 60%, 40.7 at 30%).

### Pewee 1
E17. [F] Fig. 37 p.85 (D): nozzle chamber flow 41.0 lb/s; core exit flow "2674" (OCR, likely 26.74) ; tie-tube 10.0; core inlet 31.0; inlet 29.2 (OCR) lb/s. Text p.86: total 18.6 kg/s (41 lb/s), tie-tube 4.536 kg/s.
E18. [F] p.86: short run 18.1 kg/s (40 lb/s) at 472 MW (compiled).
E19. [F] Table C-1: flow 18.8 kg/s; ideal vacuum Isp 865 s (901 peak) (I).

### Phoebus 2A / 1B / NRX-EST
E20. [F] Table C-1: Phoebus 2A flow 119.0 kg/s, ideal Isp 821 s. Phoebus 1B 38.1 kg/s, 825 s (851 peak). NRX/EST 39.3 kg/s, >841 s. (compiled; Isp I)
E21. [P2] PDF p.37 (D): Phoebus-2 design flow 285 lb/s at 625 psia; c* used 15850 ft/s.

### Nozzle coefficients
E22. LA-3962-MS (OSTI 1083322) p.4: Phoebus 2 CF AGC nozzle measured discharge coefficient 0.984 falling to 0.971 with flow (M); analytic 0.972; revised nozzle-tube sonic flow coefficient 2.936.
E23. [A] NERVA nozzle design: throat discharge coefficient 0.980 assumed (D).
