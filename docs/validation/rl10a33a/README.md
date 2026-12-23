# RL10A-3-3A

**Source:** Binder, Tomsik, Veres, NASA TM-107318 (1997), https://ntrs.nasa.gov/citations/19970010379.

- `engine.json`: 473.5 psia at the nozzle, combustion mixture 5.055, throat radius 2.47 in, chamber radius 5.13 in, area ratio 61. The wall past the throat is Table E1 given as points.
  The report's Table 2.5.1 calls 2.47 and 5.13 in diameters; they are radii. Flow, pressure and c* give 2.45 in, and fig. E1's axis agrees.
- `tm107318_table_E1.csv` as printed and `_si.csv` in meters. The old checker's tests read the second one; keep its name.
- `measured.json`: Table 6.1.1. `result.csv`: ours. `injector.md`: what is published on the injector (216 coaxial elements, 162 with swirlers; no hole sizes).

**This is a comparison with another model.** Table 6.1.1 is the output of NASA's cycle model at a typical point. The report holds that model to ten ground tests, most values within 4%.

**What the misses mean**
- Isp 1% low. The report's c* efficiency is 98.9%, the program's average for hydrogen injectors 98%.
- Thrust and flow 2 to 3% high at the same pressure: the report's own c*, flow and pressure need a throat 1.6% smaller in area than the one it prints.
- **Heat into the walls 21% low, and the tubes can explain it.** The report counts 7,200 in2 of hot surface; a smooth wall of the same shape has about 4,250 (derived), so the tubes make it 1.70 times larger. The program counts a smooth wall and would need
  1.27. All of the tubes' surface at full strength would read 34% high: their flanks see less heat than their crowns, by an amount nobody measured here. The report itself raised its heat coefficient by 8% to match tests that differ by 10% from engine to engine.

Other facts from the report: rated 482 psia, mixture 5.26, 37.36 lb/s, 16,452 lbf, 440.3 s (Table 2.5.1). Hydrogen enters the injector at 359.4 R, oxygen at 182.1 R. Cooling jacket: 360 tubes, 0.013 in walls, 7,200 in2,
966 in3 of coolant. Hottest metal 1,500.8 R. Injector face 13.1 in ahead of the throat, exit 46.0 in past it (fig. E1, within 0.3 in). A silver insert narrows the throat from area ratio 57 to 61.
