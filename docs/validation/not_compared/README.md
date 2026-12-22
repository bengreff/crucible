# Tests looked at and not compared

- `tum_round_chamber.md`: one coaxial element burning oxygen and methane gas in a 12 mm chamber. Missing: the converging wall and the wall temperature as numbers.
- `mascotte_a10.md`: one coaxial element with liquid oxygen and hydrogen at 1 MPa. Measured: temperature and light from the flame, not performance. This program has no flame to compare with it.
- **445 N methane thruster:** Marshall, Kleinhenz, 100 lbf LOX/LCH4 reaction control engine, https://ntrs.nasa.gov/citations/20100040703. 1.21 MPa, mixture 2.0 to 3.0, area ratio 45, 80% bell, propellants at 94 to 124 K, vacuum Isp, c* and thrust
  measured. Missing: throat, contour, injector holes.
- **Bresnahan and Johns, 10 degree plug:** https://ntrs.nasa.gov/citations/19680020481, wall pressures up to pressure ratio 22. Missing: the throat's coordinates.
- **Conical plugs at area ratio 15 and 25:** NASA TN D-1049, https://ntrs.nasa.gov/citations/19980227284. Ramp pressures and thrust, no wall coordinates.
- Rover and NERVA tests other than XE-Prime: `../nuclear_thermal/data.md`.

## Survey of rocket chambers and engines with published data (30 September 2026)

"Verified" means read in the source, "secondary" quoted by another paper, "unverified" from search results only.

| Rig / engine | Propellants | Geometry published | Feed / operating points | Measured (uncertainty) | Access | Missing inputs | Sources |
|---|---|---|---|---|---|---|---|
| **TUM single-element, square chamber (SFB/TRR40 Test Case 1)** | GOX/GCH4, gas/gas | Yes. Square cross-section, one coaxial element flush with the face plate, rectangular throat, contraction ratio 2.5 (**verified**). The 12x12 mm section size is **unverified** | Pc 20 bar, O/F 2.6 nominal (**verified**). Mass flows set by sonic orifices (**verified**). The 5-20 bar and O/F 2.6/3.0/3.4 sweep is **unverified** | Axial wall-pressure profile, wall heat flux reconstructed from thermocouples in the copper wall, combustion efficiency (**verified**). Uncertainty is not stated in the report | Open. TUM report PDF; EUCASS proceedings | Exact injector dimensions (post, recess, annulus), inflow turbulence, the measured values themselves, all stated in the Test Case 1 description (Haidn et al. 2015, 6th TRR40 technical report), which is not yet in hand | Roth, Haidn et al., SFB/TRR40 Summer Program Report 2015, pp. 101ff; Celano et al., EUCASS 2015 (round vs square chambers); Celano et al., EUCASS 2016 (injector characterization) |
| TUM single-element, round chamber | GOX/GCH4 (also GH2), gas/gas | Yes, 2-D axisymmetric case (**secondary**) | O/F 2.2: CH4 0.0153 kg/s at 268 K, O2 0.0339 kg/s at 276 K (**secondary**) | Pressure about 4%, heat flux about 10% (**secondary**, from Aerospace 2021 8(11):341, citing the TUM authors) | Open (MDPI, DLR elib) | Same as above | Celano et al. EUCASS 2015; Aerospace 2021, 8, 341 |
| **Penn State single-element shear-coaxial** | GO2/GH2, gas/gas | Yes, 1.5 in (38.1 mm) round chamber (**verified**, NTRS abstract) | Pc 750/600/450/300 psia. O/F 6.6 (preburner, vitiated) and 6.0 (ambient). About 0.27-0.29 lbm/s at 750 psia, scaled linearly (**verified**) | Axial wall heat flux from Gardon gauges and coaxial thermocouples (**verified**). Uncertainty is **unverified** (needs full text) | Open. NTRS 20050209932 | Injector recess and lip dimensions, preburner product composition for the 6.6 case, inflow profiles | Marshall, Pal, Woodward, Santoro, AIAA 2005-3572; Tucker, Menon, Merkle, Oefelein, Yang, AIAA 2008-5226 (NTRS 20080048109, multi-code RANS/LES comparison, **verified**) |
| TUM 7-element | GOX/GCH4, gas/gas | Yes, 30 mm bore, 7 coaxial elements (**unverified**) | Per paper, not consolidated | Wall heat flux and temperature | Open (TRR40 reports, EUCASS) | Element-to-element flow split | Perakis et al. TRR40 SS2017; Zhang 2017/2019 |
| DLR/ONERA Mascotte | LOX/GH2, LOX/GCH4 (liquid oxidizer) | Partial, varies by campaign | Per campaign | OH* imaging, flame structure | Open (DLR elib, EUCASS) | Spray atomization (droplet sizes): an extra unresolved physics layer | Yang et al., DLR elib |
| DLR P8 BKD/BKH | LOX/H2, LOX/CH4 (liquid) | Partial | Pc up to about 65 bar | Heat flux by inverse method plus calorimetry | Open papers, partial matrices | Atomization; cooling-channel details | AIAA JPP papers (**unverified**) |
| Purdue CVRC | GO2/GCH4 (varies by campaign) | Yes | Instability operating points | High-frequency pressure, OH* | Open (AIAA 2009-234) | It is an instability rig, not a steady performance benchmark | Yu et al. AIAA 2009-234 |
| RL10A-3-3A | LOX/LH2, full engine | No chamber or injector geometry | Pc about 475 psia, O/F 5 | Thrust, Isp, Pc: global only | Open (NASA TM-107318, cycle model) | Chamber and injector geometry, any local data | NASA TM-107318 |
| SSME/RS-25 | LOX/LH2, full engine | No | Engine level | Engine level | Partial | Geometry and local data | NASA-TM-103274 |
| JAXA LE-5B | LOX/LH2, full engine | No | Pc about 3.6 MPa, O/F 5 | Isp about 447 s, global | Open summaries | Geometry and local data | MHI Tech. Review 53(4) 2016; EUCASS 2019-0626 |
| Raptor / Merlin | CH4/LOX, RP-1/LOX | No | Not published | Not published | Not open | Everything | None credible: unusable |
