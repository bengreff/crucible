# Injector and burning: what the model was checked against

Code: `crates/crucible/src/injector.rs`. Data: `data/calibration/injector_firings.csv` (96 rows: firings, or means of repeated firings, from NASA reports).
Reproduce: `cargo run --release --example injector_fit -- [fit | count]` and `--example injector_engines`.

## The verdict

For a described injector (element count, hole sizes, chamber) that burns 90% or more of its propellant, predicted c* efficiency is within
**2.6 points RMS on 20 fitted firings and 2.5 points on 14 held-out ones**. The stated band, widened by 1% for measurement error, holds
15 of 20 and 12 of 14.
For an engine known only by thrust and element kind the default count and hole sizes decide the answer, and it is **not yet better than the
fixed efficiencies it was meant to replace** (last section).

## Data

| Report (NTRS) | What was varied | Firings | Used for |
|---|---|---|---|
| 19980231063, Clark, Hersch, Priem 1959 | propellant and chamber length (1, 3, 8 in), one pair of 2.26 mm jets | 24 means | fit |
| 19670026337, Hersch and Rice 1967 | one coaxial element, pressure 2 to 13 MPa, length 2 to 10 in, contraction 10 and 2 | 43 | contraction 10 fit, 2 held out |
| 19800004908, Pavli 1979 | triplets and like doublets, pressure drop, length, RP-1, JP-10, LNG | 13 + 11 | RP-1 fit, others held out |
| 19720024297, 1972 | 19 coaxial elements, cold hydrogen | 1 | fit |
| 19750010243 | 229 like doublets, N2O4/MMH | 1 | fit |
| 19770012219 | 36 and 60 like-doublet pairs, N2O4/A-50, two lengths | 3 | held out, but see below |

Chamber flows for 19800004908 and 19770012219 are derived from pressure, throat and measured efficiency. JP-10 burns as RP-1 in the gas and
as JP-10 in the drop. In 19980231063 the second propellant came as gas or through many fine holes; it is taken as well mixed (assumed 0.95).

"Held out" means left out of the fit of the numbers. It does not mean blind: every row was in view while the form of the model was being
chosen, and the two single full-size injectors moved from held out to fitted after the first version missed them by 10 points.

## What was fitted

| Number | Value | Set by |
|---|---|---|
| drop size, coaxial (Burick's cold-flow curve times) | 0.25 | firings |
| drop size, doublets (SP-8089 times gas density to the -1/4, times) | 0.83 | firings |
| drop size, triplets (Zajac, times) | 0.21 | firings; nearly all of these burned completely, so only an upper limit is known |
| evaporation of storables over plain evaporation | 7.3 | hydrazine firings; extending it to N2O4 was decided after seeing 19770012219 fail without it |
| breakup distance | 10 hole diameters | firings |
| mixing efficiency at 4 element spacings: like doublet, triplet | 0.63, 0.98 | firings; published cold-flow value for like-doublet pairs is 0.77 |
| streaks fade with distance to the power | 0.5 | assumed |
| unlike doublet and pintle mixing | 0.80 | guessed, no firing behind it |
| band: drop size, mixing | 1.3 times, 25% | guessed, then checked by the coverage above |

Each error in the fit counts relative to 2 points plus 0.3 of the measured shortfall. Gas-driven breakup of drops was tried and removed: with
it, the 1 in chambers burned far more than measured.

## Scatter (points of c* efficiency, predicted minus measured)

| Group | n | mean | RMS |
|---|---|---|---|
| measured 90% and up, fitted | 20 | -1.2 | 2.6 |
| measured 90% and up, held out | 14 | -0.5 | 2.5 |
| measured 75 to 90%, fitted | 15 | +6.3 | 7.7 |
| measured below 75%, fitted | 22 | +3.2 | 12.0 |
| coaxial at contraction 2, held out | 24 | -6.1 | 8.3 |
| triplets, all | 13 | +0.2 | about 0.5 |
| storable like-doublet pairs, held out | 3 | +0.6 | 1.3 |

Known misfits: coaxial efficiency falls with pressure in short chambers (82 to 71% from 2.3 to 7.9 MPa at 2 in), the model has it rise.
Contraction-2 readings above 100% are partly pressure-tap error (up to 12%, by their authors). Like doublets with the largest holes come out
5 to 7 points low. Ammonia injected near its boiling point comes out 11 points high.

## Where it is valid

Holes 0.7 to 3 mm, chambers 2.5 to 60 cm long, 0.7 to 13 MPa, contraction 2 to 10; oxygen with hydrogen, methane, RP-1, JP-10, heptane,
ammonia; N2O4 or oxygen with hydrazines. Outside every test here: swirl coaxial, unlike doublet and pintle elements, ethanol, propane, peroxide,
two-liquid coaxial elements, and coaxial elements outside Burick's range. The result carries a note in the cases it can detect.

Liquid properties: the first six entries of `LIQUIDS` are from CoolProp 7. The others, and several heat and mass
transfer relations marked "recalled" in the code, are from memory and were not checked against a source.

## Once, not blind: the opened engine set

`injector_engines` swaps this model's efficiency for the fixed one in batch b3_rust (24 vacuum Isp values). No number was changed afterwards; only
two warning notes were added.

| | mean | RMS |
|---|---|---|
| fixed efficiencies | -0.27% | 2.84% |
| this model, mostly default inputs | -4.59% | 8.47% |

The element count was missing for 19 of the 24 and the chamber length for 21, so rules of thumb filled them in. The worst: J-2X (-21%; its "52 elements" is a printed
count that makes posts about 11 mm wide, derived), LM descent pintle (-17%), SPS (-14%, count and element both assumed), LM ascent and R-4D unlike doublets (-11%).
Shear coaxial engines with a plausible printed count: RS-25 -0.8%, J-2 -2.4%. The model reads low when elements are assumed large: at 100 kg/s
of LOX/RP-1, going from 100 to 1600 like doublets raises predicted c* efficiency from 0.89 to 0.98 (calculated).
