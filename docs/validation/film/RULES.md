# Film-cooled GH2/LOX chamber (NASA TN D-6638): rules, written before predicting (22 December 2026)

**Quantity:** heat flux with the hydrogen film over heat flux without it, at the same place, pressure, mixture ratio and wall temperature (600 K, guessed for all). It is compared with the measured
C_d(film) / C_d(no film), which is the same ratio because the source refers both to the wall state without a film.
**Scored:** injectors 1 (2.0 and 3.75%) and 2 (3.75 and 7.5%), stations 1 to 6. The prediction is the average over that injector's runs, as the source fits one C_d to all of them.
**Model:** the engine model as committed: hydrogen gas laid along the wall from the injector (`Cooling::Film`, 290 K, same speed as the gas), with its share of a sector's hydrogen equal to the printed percentage.
Nothing is tuned to this case. The film model's mixing was set on another chamber (NASA CR-135052).
**A good result:** RMS error of the ratio at most 0.15 over the 24 or so points, and the right order of the film percentages at every station.
**Expected trouble:** the real film leaves small holes aimed at the wall, 2.5 cm upstream of where it lands, so station 1 (2.54 cm from the face) may see it before it has spread. The model takes a slot.
**Also reported, not scored:** injector 3 has no film-free sector.
