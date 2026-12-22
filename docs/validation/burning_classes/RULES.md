# How completely real engines burn: recalibrated classes, and the rule for accepting them

Written 22 December 2026, about 01:35, before any input or outcome of the second engine set (`docs/validation/engines_2/`) was seen.

**Why:** when no injector is described, the program uses the average c* efficiency of *research* injectors. On the 24 engines of batch b3 (now open) the errors followed the propellant: kerosene too high,
storables too low. An engine's published Isp implies its own number: class value x published Isp / predicted Isp. That lumps together burning, mixing, film cooling and whatever else the cycle costs that this
program does not model, so the new classes are "what engines deliver", not a property of injectors alone.

| Class | Now: central (low, high) | Implied by b3: median (10th, 90th percentile) | Engines |
|---|---|---|---|
| hydrogen | 0.980 (0.978, 1.000) | **0.981 (0.973, 0.989)** | 8 |
| hydrocarbon, liquid injection | 0.967 (0.939, 0.992) | **0.923 (0.908, 0.951)** | 5 |
| hydrocarbon, staged combustion | 0.980 (0.978, 0.990) in b3 | **0.956 (0.934, 0.978)**, width guessed from the class above | 2 |
| storable | 0.941 (0.877, 0.973) | **0.964 (0.941, 0.984)** | 8, plus RD-253 at 0.964 |

**Judged on:** vacuum Isp of the engines in `engines_2`, none of which is in b3. Same program (`blind_b3.rs`), once with today's classes and once with these, both predictions committed before the outcomes are opened.
**Accepted if** at least 6 engines have an outcome, the RMS error falls, and at least 75% of the outcomes lie inside the new bands. Class by class it is only reported, because each class will have few engines.
**If accepted** these become the defaults in `spec.rs` for an engine without a described injector. Research chambers and described injectors keep their own numbers. If not, nothing changes.

## Status, 22 December 2026, 01:45
The second engine set does not exist: the helper that was collecting it was stopped by a safety filter before it wrote anything. **So these classes are not accepted and nothing changed in `spec.rs`.**
