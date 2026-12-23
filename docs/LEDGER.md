# The ledger: where the energy goes

One set of books for every engine family, so that a difference between two engines is never a difference of definitions.
Code: `crates/crucible/src/ledger.rs`. Tests: `crates/crucible/tests/ledger.rs` and `families.rs`. (The old C++ engine's ledger and its test log: `checker/docs/LEDGER.md`.)

## What is counted

Everything that crosses the engine's outer boundary: from where propellant and power come in, to the exit plane or the last plane of the calculation.
The exhaust is a list of pieces (rings of gas or plasma, or single particles). Each piece carries a mass flow `dm`, a speed along the axis `uz`
and across it `ut`, a pressure force, and heat.

- **Released power.** What an ideal machine could turn into a directed jet: the supplies' energy above the lowest state their elements can reach,
  which is the burned, neutral gas at 0 K. For annihilation it is the whole mass, 2 m c^2 per pair.
- **Steerable power.** The part a nozzle of that kind could steer. For a hot gas, all of it. For a magnetic nozzle, what the plasma carries besides its
  ionization. For antimatter, the motion of the charged pions.
- **Thrust** F: momentum of all pieces plus pressure force, in vacuum. **Specific impulse**: F / (mass flow x 9.80665 m/s^2).
- **Jet power** F^2 / (2 x mass flow): the power of an even, straight jet with this thrust and flow.
- **Efficiency**: jet power over released power. **Efficiency of the nozzle**: jet power over steerable power.

Both efficiencies are always shown. The first compares engines; the second compares nozzles. For antimatter they differ by almost a factor of three
(22% and 61% in the example), and published numbers often do not say which is meant.

## The four stages

The review's Fig. 7: efficiency = (1 - L1)(1 - L2)(1 - L3)(1 - L4). Each stage hands on what it does not lose; `kept()` gives the four factors.

| Stage | Line | Gas | Magnetic nozzle | Beamed core |
|---|---|---|---|---|
| 1 Release | unmixed or unburned | x | | |
| | neutral particles and gamma rays | | | x |
| | neutrons | | (fusion, later) | |
| 2 Convert | X-rays | | (fusion, later) | |
| | locked in broken molecules or ions | x | x | |
| | mass of the exhaust particles | | | x |
| | heat into the walls | x | | |
| | particles into walls and coils | | | x |
| 3 Expand | neutrinos | | | x |
| | heat left in the exhaust | x | x | |
| | motion off the axis | x | x | x |
| | uneven speed | x | x | x |
| | friction at the walls | x | | |
| | exit pressure credit (a gain) | x | x | neutrinos' push |
| 4 Detach | still held by the field | | x | |

Lines that need a word:
- **Uneven speed** is the kinetic power along the axis less that of an even jet with the same momentum. It is never negative. Exhaust thrown backward lands here.
- **Exit pressure credit.** Pressure left at the exit still pushes, so part of the heat left there is not lost.
- **Friction** is what the wall layers take from the jet and leave in the exhaust. What the walls take away for good is **heat into the walls**. Heat a coolant
  brings back is neither: it goes round inside the engine and is reported beside the ledger.
- **Still held by the field** is power that leaves the calculation as the plasma's own magnetic field. It can be slightly negative, when the plasma has
  weakened the field it leaves in. It is not the whole cost of letting go: how a plasma detaches is an open question, and it is in the error band.
- **Not accounted for** is the books' own error, and is always shown.

## Near the speed of light

`Ledger::fast` keeps every line and replaces the arithmetic. `uz` and `ut` become momentum per rest mass; kinetic energy per rest mass is u^2 / (g + 1),
with g = sqrt(1 + u^2/c^2). Far below the speed of light it is the ordinary ledger. Specific impulse counts all the mass used up, not only what is left
of it in the exhaust, so it can never exceed c / 9.80665 m/s^2, about 30.6 million seconds.

## Error bands

Every number carries its causes of error, each moved alone to both ends of its range. The band is the central value plus the sum of the worst rises and
the sum of the worst falls. Adding them straight, not in quadrature, is on the safe side.

Between two engines, a cause they share is moved in both at once and mostly cancels. What is left over is measured: 40 differences between nozzle shapes in real
tests were off by up to 0.6% of thrust, the tests' own error included, so two different shapes never get a band narrower than that.

## Answers that are refused

A number that cannot be right must never be shown, least of all to a search, which climbs toward errors as gladly as toward good shapes. So:
- **Thrust is added up twice,** from the forces on the walls and from what crosses the exit. For every ordinary gas engine the two agree within 0.2%, at any area
  ratio tried. Above 0.5% the wall layer has outgrown the model and the answer is refused; below that the difference is one more cause in the error band.
  The magnetic nozzle does the same with the push on its coils.
- **No engine may give more power than it releases.**
- **Every wall is checked as a shape** before it is solved: no pinching, folding, narrowing again or cliffs.
- **A search ranks a try by what it surely reaches:** its value less what two grids disagree about.

## What the tests hold it to

- 1,000 random exhausts, slow and near the speed of light: every line adds up to round-off, and "uneven" and "off the axis" are never negative.
- A cone of even speed: efficiency ((1 + cos a) / 2)^2, and the two geometric losses, against their closed forms.
- An ideal nozzle: one stream of perfect gas to Mach 3, every line against its closed form.
- The three families' examples: what is not accounted for stays under 0.001% of the power released.
