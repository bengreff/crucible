# Hot-firing linear aerospike (Rocketdyne test beds): blind result, 22 December 2026

Rules committed in 3432ff7, predictions in ae9c226, then the measurements were opened. `python3 score.py` reprints this.

| Quantity | Limit set beforehand | Blind result | |
|---|---|---|---|
| Thrust, 46 firings | RMS 4% | mean +3.3%, **RMS 4.4%** | failed, narrowly |
| Engine Isp, 32 firings | RMS 3% | mean +2.7%, **RMS 3.4%** | failed, narrowly |
| Average base pressure, 33 points | RMS 15% | mean +7.8%, **RMS 7.9%** | passed |
| Ramp pressure, 14 points | RMS 20% | mean +3%, **RMS 27.9%** | failed |

One row (A-26) prints a thrust that contradicts its own flow; it was scored with the value derived from the flow. Without it thrust is mean +3.0%, RMS 3.7% over 45 firings, inside the limit. That was not in the
rules, so the result stands as failed.

**Where the miss is:** by pressure ratio, engine Isp is 1.9 to 2.2% high above 56 and **6.5% high below 56**. There the predicted pressure waves at the end of the ramp are too strong (19.6 psia against 14 measured at the
last tap; the outside is 13.8). Two suspects, not separated:
- **The ramp's shape.** It was traced from a hand drawing (about 12 mm either way). Another fair curve through the same points (7 terms instead of 5, `plug_hot 16 10 7`) moves the tap pressures by 16% RMS, at worst
  38%, and Isp by -1.0 to +0.8%. So a good part of the 28% may be the drawing.
- **The jet's edge** is computed as clean; a real one mixes with the air and weakens the waves. The cold plug of case A, whose shape is printed, also showed waves that were too strong. A rough estimate (published growth
  rates at this speed, about 3% of the distance) gives a layer of 35 to 40 mm at the ramp's end against a jet of about 200 mm: some effect, probably not all of it.

**The steady 2%** is about what is left out: gaps between the 20 segments, side fences, corrugated tubes, and a contour change the source mentions but does not dimension. It cannot be told apart from burning
(the source gives c* efficiencies between 97 and 102%).

**Base pressure:** measured 0.96 of the outside pressure with 1 to 3% of the flow bled in; the rule says 1.05, from cold plugs. Not changed: the bleed and the two-sided flat base differ from the rule's case.

**What changed because of it:** every aerospike's error band now carries what the tests missed by (sea-level thrust -4.5 to +1%). No central value was tuned.
