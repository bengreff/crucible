# Film-cooled GH2/LOX chamber (NASA TN D-6638): blind result, 22 December 2026

Predictions committed in 2bd6977, then the measurements were opened. `python3 score.py` reprints this.

**Heat flux with film over without: RMS error 0.143 over 21 points (limit 0.15), mean -0.055. It passes the limit, but the test is weak:** always guessing the measured average, 0.80, would have given
0.11. So this shows the film's effect has the right size, not that the model knows where and how much.

- **Close to the injector (station 1) the film cools far less than predicted:** 0.59 to 0.88 against 0.38 to 0.74. Expected beforehand: the real film leaves separate holes and lands 2.5 cm downstream.
- **Further on, the thickest film (7.5%) wears off faster than predicted:** 0.82 and 0.96 at 13 and 15 cm against 0.62 and 0.66.
- **The measured order of the film shares is not clean:** 3.75% cooled less than 2.0% at four of five comparable places for injector 1. The scatter of the measurement is about as large as the effect.
- The source reports 100% combustion efficiency from its measured flows; this program's average for such injectors is 98% (97.8 to 100).

Nothing was changed because of it.
