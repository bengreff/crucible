# The beamed-core nozzle against Keane and Zhang (2012): a blind comparison

Written 29 November 2026 from about 23:30 CST by worker "compare", after the paper was opened for the first time at about 23:23. The paper: R. L. Keane and W.-M. Zhang, "Beamed Core Antimatter Propulsion: Engine Design and Optimization", arXiv:1205.2281v2 (16 May 2012; the comments say to be published in J. British Interplanetary Society). Our predictions: docs/evidence/ANTIMATTER.md sections 5, 7, 11 and 12.

**Verdict.** The row that matches the paper's geometry is section 7's z_a = 3L/4 with the back open, predicted eta_n = 0.769 +- 0.002. The paper reports f_n of about 0.855 at those conditions (its headline is 0.85). Our prediction is 0.086 lower (10% of the published value). The published value lies outside every band we registered for this position, and above every value we registered there. It is a miss. Part of it has candidate causes in differences between the two calculations (the source, decay, and how the thrust is tallied), which the paper does not state fully. Runs made after the reading, and labelled not blind (section 7), size them: the one difference the paper states, its source moving toward the exhaust, is worth +0.031, about a third of the miss. The remaining 0.054 is the size of either of two differences in how the thrust is tallied (decay losses +0.038; backward escapes counted as zero +0.043), but the paper does not describe its tally, so that part stays unexplained.

## 1. Order of events (the commits prove the prediction preceded the reading)

| When (CST, 29 November) | Commit on main's line | What |
|---|---|---|
| 22:31:16 | ce904fb | the beamed-core driver and core/energetic, the source of section 7's runs |
| 22:35:31 | f73f007 | section 7's blind prediction committed: the table over z_a in {0, L/4, L/2, 3L/4} and the back face (open, absorbing), the central entry and its band |
| 23:10:06 | 8ead800 (64a9fa1, then 4acc7a8, before rebases) | section 11, the mirror rows, registered before their code or any run |
| 23:21:47 | 569d5e8 (298ef79, then 15f26d3, before rebases) | section 12, the mirror rows' results |
| about 23:23 | (none) | this worker opens the paper for the first time |

The times are the commits' author times, which a rebase keeps; the SHAs in brackets are the same commits before this worker's rebases onto main. Section 5 records that its inputs came from the lead's brief, and lead.md (night of 29 November) records that the lead knew the paper's headline from the literature review: the prediction is blind for the workers who ran it, not for the lead. The brief did not give the annihilation point's position, and section 7 pre-registered the whole table for that reason.

Nothing in sections 5 to 12 was changed after the paper was opened. Nothing is retuned here.

## 2. What the paper simulated

All from the paper's sections 4 and 5 and figures 1 to 4 (page numbers of the arXiv PDF). Values read from the figures are read by eye and carry about +-0.01 of reading error (guessed).

- **Code.** Geant4 with the CHIPS event generator for antiproton-proton annihilation (section 3, p. 4). So the published numbers are themselves a simulation, not a measurement: agreement or disagreement here is code to code.
- **Source.** Antiproton on proton (hydrogen) only (p. 6). The antiproton arrives with kinetic energy T_in = 10 MeV, "set at 10 MeV throughout the exploration", and "the optimum direction of the incoming antiproton was to the aft" (p. 7), the aft being the exhaust end. T_in "only weakly" affects f_n up to 10 MeV (p. 7). The annihilation products are CHIPS's: charged pions of both signs with their spectrum, neutral pions (seen as gammas in figure 4), and whatever else CHIPS emits. The mean charged-pion speed 0.81c is the earlier paper's (their ref. 35), used in v_e = 0.81c f_n.
- **Field.** "A modified solenoid" with B_z(z) = B_max (1 - g z) and B_r = B_max r g / 2 (p. 5): the linear paraxial field, strongest at the forward end and weakest at the aft (exhaust) end, parametrized by B_max and B_min (the field at the aft end). "The fringe magnetic field beyond the interior volume of the coil can be neglected. In the present Geant simulation, this field is set to zero" (p. 6). Interactions with the coil's material are assumed negligible (p. 6).
- **Geometry.** L_coil = 3.8 m and R_coil = 1.5 m for every test after figure 1 (figure 1's caption, p. 7). The annihilation point sits on the axis at L_annih from the forward (strong-field) end, as a percentage of L_coil. Figure 2 uses L_annih = 75%; figure 3 scans it and finds the best near 77%; figure 4 has "the forward end of the nozzle 2.9 m to the left of the annihilation point" (76% of 3.8 m, derived).
- **The back.** Nothing bounds the forward end: the field is zero beyond the coil, and no absorber is modelled ("all calculations to date have ignored" an absorber forward of the annihilation point, p. 12). Particles that leave through the forward end leave in zero field.
- **Definition (p. 5).** "The momentum imparted to the vehicle will only be a certain fraction f_n of the sum of the momentum magnitudes of the charged reaction products. The fraction f_n is called the nozzle efficiency", equivalent to f_n = v_e / <v_pi+->. The paper does not say how the momentum imparted to the vehicle is tallied: at which surface, whether particles leaving forward count against it, how decays (pi -> mu nu) and their neutrinos are booked, or whether only pions or all charged products enter.
- **Reported values** (B_min = 0 unless stated; L_coil 3.8 m and R_coil 1.5 m from figure 2 on):

| Where | Conditions | f_n |
|---|---|---|
| Summary, sections 5 and 6 | the optimum region; "saturates at about 85% for B_max ~ 12 T" | 0.85 (v_e = 0.81c x 0.85 = 0.69c) |
| Figure 2 upper | L_annih 75%, B_max 10, 11.5, 12.5, 13.5, 15 T | about 0.82, 0.81, 0.855, 0.855, 0.80 |
| Figure 2 upper | B_max 2, 3, 5, 7 T | about 0.08, 0.26, 0.61, 0.68 |
| Figure 2 lower | L_annih 75%, B_max 12.5 T, B_min 0, 2.5, 5, 10, 15% of B_max | about 0.857, 0.80, 0.80, 0.79, 0.70 |
| Figure 3 | B_max 12.5 T, B_min 0.325 T, L_annih 60, 64, 67, 69, 73, 75, 77, 80, 85, 91% | about 0.71, 0.75, 0.805, 0.853, 0.82, 0.855, 0.88, 0.787, 0.765, 0.74 |
| Figure 1 | B_max 10 T, L_annih 75%; lengths 1, 3, 5, 8 m; radii 1, 1.5, 2 m (other dimension not stated) | about 0.64, 0.70, 0.77, 0.755; 0.73, 0.765, 0.765 |

The error bars in the figures are about +-0.01 to +-0.04. The number of annihilations per point is not given. The points scatter by more than their bars in places: at L_annih 75% the 11.5 T point (0.81) sits 0.045 below the 12.5 T point; figure 3 goes 0.853, 0.82, 0.855, 0.88, 0.787 across 69 to 80%.

## 3. Which registered row matches

**Section 7, z_a = 3L/4, back open** (the idealized field, ANTIMATTER.md section 7, committed in f73f007). In our coordinates the peak is at z = 0 and the exit at z = L, so the paper's L_annih = 75% is z_a = 0.75 L exactly.

| Item | Paper (figure 2, L_annih 75%) | Section 7's row | Difference |
|---|---|---|---|
| Field profile | B_max (1 - g z), B_r = B_max g r / 2 | B0 (1 - z / L), B_r = -(r/2) b' | the same field |
| Fringe | zero outside the coil | zero outside 0 <= z <= L, r <= R | the same |
| Peak field | 12.5 T | 12 T | 0.5 T; our band moves eta_n by less than 0.002 across 11.5 to 12.5 T at this position (section 12, 3L/4: -0.0011, +0.0014) |
| Field at the exit | 0 | 0 | none |
| Length, radius | 3.8 m, 1.5 m | 3.8 m, 1.5 m | none |
| Annihilation point | on the axis, 75% from the strong end | on the axis, z_a = 0.75 L | none (the paper's optimum, 77%, is 0.08 m further aft) |
| The back | open, field-free, no absorber | open (back face at z = 0, the field's end) | none |
| Coil material | neglected | not modelled | none |
| Source | CHIPS antiproton-proton annihilation, antiproton at 10 MeV moving aft | every pion pi+ at beta 0.81, isotropic at rest in the lab | **different** (section 4) |
| Products | pi+ and pi- with a spectrum, other charged products, neutrals | monoenergetic pi+ only | **different** |
| Decay | Geant4's (the physics list is not stated) | pi -> mu nu with dilation, muons stable | **possibly different**; not stated |
| Numerator | "momentum imparted to the vehicle" (tally not stated) | escaped charged p_z, backward escapes negative, neutrinos excluded | **possibly different**; not stated |
| Denominator | sum of the charged products' momentum magnitudes | the born pions' summed |p| | the same in words |

Section 11's mirror rows do not match: the paper has no field behind its forward end, and section 11's whole point is the fitted coils' field there. Its 3L/4 row (0.761, band [0.742, 0.808]) is reported below only as the nearest registered band at this position.

## 4. Predicted against published

| | Value |
|---|---|
| Predicted (section 7, z_a = 3L/4, back open; measured, blind) | **0.769 +- 0.002** (one standard error) |
| Published at the matching conditions (figure 2, L_annih 75%, B_max 12.5 T, B_min 0; read from the figure) | **about 0.855** (bar about +-0.01) |
| Published headline | 0.85 |
| Central error, predicted minus published | **-0.086** (derived; -0.081 against the headline), 10% of the published value |
| Is the published value inside the band? | **No.** Section 7 registered no band for this row, only its standard error (+-0.002), and 0.855 is 43 of those above it. The nearest registered band at this position, section 12's fitted-coil row, is [0.742, 0.808]; 0.855 is 0.047 above its upper edge. Section 7's back-absorbing row at 3L/4 (0.812), where backward pions add nothing instead of counting against, is also below. |

Against the paper's other points, read the same way: at L_annih 60% figure 3 gives about 0.71 (with B_min 0.325 T); our table has no row there, and a straight line between our L/2 and 3L/4 rows would give about 0.70 (derived by interpolation, not run). At 75% the paper's 11.5 T point (0.81) is also above our 0.769.

## 5. What could cause the miss (none of it measured here)

Each item says which way it moves our number and how large it could be, labelled.

1. **The source moves toward the exhaust in the paper.** A 10 MeV antiproton on a proton at rest gives the annihilation's centre of mass a speed of 0.0728 c along the antiproton (derived: p = 137.35 MeV/c, E = 1886.54 MeV). With the antiproton moving aft, every product is boosted toward the exhaust. For pions at 0.81 c that is a net momentum along the exhaust of about 0.0728 / 0.81 = 9% of their summed |p| at birth (derived, monoenergetic estimate), and the backward loss cone holds fewer of them. This raises f_n; how much the nozzle passes on is not derived. The paper calls T_in's effect weak, but names the aft direction as the optimum.
2. **Decay.** Our pions decay to muons and neutrinos, and the neutrinos' momentum is not charged efflux: decay costs 0.036 to 0.041 of eta_n at our rows (section 12; section 7's central band 0.040). If the paper's tally does not lose that momentum (for example by recording the pions' momenta before they decay, or a physics list without decay), its value would sit about 0.04 above ours from this alone (guessed; the paper does not say).
3. **How backward escapes count.** We count a pion that leaves through the open back against the thrust. At 3L/4, 7.0% of our pions leave that way; booking them as zero instead of negative gives section 7's absorbing row, 0.812, which is +0.043. The paper's definition in words ("momentum imparted to the vehicle") implies they count against, but the tally is not stated.
4. **The spectrum.** CHIPS gives charged pions over a broad spectrum, from tens to several hundred MeV/c (guessed from annihilation kinematics; the paper shows no spectrum); ours are all at 192.8 MeV/c. Our synthetic spread (beta sd 0.08) moved the 3L/4 rows by -0.008 (section 12); the real spread is wider and its effect is not known. The paper's steep fall of f_n below 10 T (0.08 at 2 T) is what a spectrum with fast pions would give (their gyroradius grows past the bore), while our monoenergetic pions have r_g = 0.32 m at 2 T (derived), so the two calculations probably differ in the spectrum's tail (guessed).
5. **pi-.** In an axisymmetric field a pi- follows the mirror image of a pi+'s orbit and has the same efficiency (guessed in section 7, not run). Not a candidate.
6. **The paper's own scatter.** Neighbouring points at the same nominal conditions differ by 0.03 to 0.09 (section 2), more than their bars. If the 75%, 12.5 T point is high by that much, the gap narrows; this cannot be judged from the paper.

Items 1 to 3 each could be several hundredths and all point the same way (the paper's number higher than ours). Together they could plausibly cover the 0.086, but that is a guess: none has been run, and items 2 and 3 depend on how the paper tallied, which it does not state. **The miss is therefore reported as unexplained**, with these as the candidates to test. (Written before section 7's not-blind runs, which then measured items 1 to 3.)

## 6. What the comparison does and does not show

- It is code to code: Geant4 with CHIPS against CRUCIBLE's particle population. Neither number is a measurement.
- The field, its idealization (no fringe), the geometry, the annihilation point and the open back match the paper exactly in the section 7 row. The differences that remain are in the source, decay and the tally, as above.
- The named central entry of section 7 (z_a = 0, eta_n 0.197) does not match the paper's geometry; the brief did not give the annihilation point, and the paper's lies at 75 to 77% of the length from the strong end. The whole table was registered for that reason, and the comparison uses its 3L/4 row.
- Nothing was retuned. Any further run that brings the case closer to the paper (the boosted source, 12.5 T, decay off, z_a = 0.77 L) is not blind, and is labelled so where it is reported.

## 7. NOT BLIND: the three candidates run on the idealized field (written 23:32 CST, before the run)

Everything in this section was run after the paper was read. It is not a prediction and changes nothing above. It asks whether the candidates of section 5 are large enough to cover the miss, on section 7's idealized field with the paper's 12.5 T, the back open, at L_annih 75% and 77%: (a) as registered; (b) the source's centre of mass moving toward the exhaust at 0.072807 c (the 10 MeV antiproton on a proton at rest, derived in section 5); (c) decay off; (d) the back absorbing, so backward pions count zero; then (b) with (c), and all three. Section 7's 3L/4 row at 12 T is run first and must print 0.76889 again. The spectrum (item 4) is not run: no published spectrum has been read. Driver: `crucible_beamed_core paper`.

**Results (measured, NOT BLIND; backhouse RAM disk, 0 warnings, one thread, 23:33 to 23:35 CST; output in antimatter/paper_not_blind_2026-11-29.txt).** Section 7's 3L/4 row printed 0.76889 again. The boosted source with the back absorbing (decay on) was added before the second run; every other line of the second run repeats the first.

| Case (idealized field, 12.5 T, back open unless stated) | eta_n at 75% | at 77% | change at 75% |
|---|---|---|---|
| as registered | 0.7700 +- 0.0021 | 0.7762 +- 0.0020 | (12 T: 0.7689) |
| (b) source boosted toward the exhaust | 0.8012 | 0.8040 | +0.031 |
| (c) decay off | 0.8083 | 0.8133 | +0.038 |
| (d) back absorbing | 0.8133 | 0.8164 | +0.043 |
| (b) and (c) | 0.8379 | 0.8391 | +0.068 |
| (b) and (d) | 0.8342 | 0.8345 | +0.064 |
| all three | 0.8728 | 0.8714 | +0.103 |
| **paper** (figures 2 and 3, read by eye) | **about 0.855** | **about 0.88** | |

What this says, with the label it deserves:
- The one difference the paper states plainly, the source moving aft (10 MeV antiproton), is worth +0.031 at 75%: about a third of the miss (measured here, not blind). With it, 0.801 against about 0.855 leaves 0.054.
- The rest is about the size of either of the two tally questions: decay losses (0.038) or backward escapes booked as zero (0.043). With the boost and either one, our number is 0.834 to 0.838, 0.017 to 0.021 below the paper's 75% point (one to two of its error bars); with all three it is 0.873, 0.018 above. So the published value sits inside the range these differences span. Whether either tally difference is real cannot be told from the paper, which does not describe its tally.
- At 77% the paper's 0.88 is 0.025 above its own 75% point, while our model moves by 0.006 between them; that step is the paper's scatter (section 2), not something this model reproduces.
- So the miss of the blind prediction stands as registered (-0.086). The candidates now have measured sizes, and the stated one (the source's motion) explains about a third. The remaining 0.054 is unexplained until the paper's tally (decay, and how backward escapes count) or its pion spectrum is known. Nothing above was retuned.
