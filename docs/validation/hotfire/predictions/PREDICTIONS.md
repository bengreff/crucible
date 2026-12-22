# Blind predictions: hot-fire cases 1, 2, 3, 4 and 7

Computed on 21 December 2026 and committed before any measured outcome was opened by the predictor. The rules were fixed first: see `RULES.md`. Not scored here.

**Build.** Every number comes from the lead's corrected frozen build `crucible_v2` (sha256 4c9679f8e982126acb227cabd1c95da79eb015e7d91ee20abaedc2602b21d0f8),
16 cells across. One run had been made with the first build (sha256 7630d0583337530e355602e27252bce2c45ac74af620feac27bc40974ba6fdf7) and is superseded: that
build lost the wall's heat in engines cooled by their own propellant. It is kept in `superseded/`. Repeated with the new build it is identical, as expected,
since no engine here has a `cooling` block.

**How to read a cell:** central (low to high). The band adds up every source's worst case, as the tool prints it. "none" means no result; the reasons are listed near the end.
Values marked "derived" follow from another run by a fixed factor. In case 3, mixtures 1.6 and 2 are interpolated.

**How blind.** Case 1: predictor and model's author both unexposed. Case 7: the same. Cases 2 and 3: predictor unexposed, author exposed. Case 4: the same, and the model's
carbon-layer constant was taken from this case's own report. No number below uses that constant.

## What I doubt
1. **Case 3, chamber length.** The injector model burns 99.9% or more in every chamber but the shortest, so c\* efficiency is 100% and does not rise with L\*. It even falls by 0.2 points, from heat
   lost to the wall. The factors for triplets and for storables (7.3 times faster evaporation) were fitted where nearly everything burned or on other propellants, so the model probably
   cannot see a shortfall here. Its band of about 0.4 points is far too narrow.
2. **Case 4, heat flux.** This is a clean wall without soot, and the source notes soot deposits. Soot lowers the flux; gas radiation, also left out, raises it. The central value is
   more likely high than low. The converging part is not dimensioned; 25 degrees instead of 8.7 changes run 28 by -0.3 points of c\* efficiency and +3% of peak flux.
3. **Case 7, film.** The film is assumed to mix with only its own mass of core gas over the whole chamber (guessed inside the model). That gives very low performance and a band so wide that a hit
   means little. The class average ignores the film and is an upper guide. The tool itself warns that results below 90% have been wrong by 8 to 12 points,
   and that the wall layer at the throat is barely turbulent.
4. **Case 1, cold exhaust.** The 1025:1 runs crash at mixtures 3.19 and below, where the exhaust falls under about 150 K. The runs that finished are near that edge, and the gas
   data have no liquid or solid water, so any condensation in the nozzle is missing.
5. **Cases 1 and 2, wall layer.** The throat is small, so friction takes about 11% of the energy in case 1. The result leans on the wall-layer model and on a guessed wall temperature.
6. **Case 2, injector variant.** Its hydrogen speed and mixing parameters are far outside the model's tests (printed warnings). Use it only as a curiosity.
7. The class average of 0.980 for gas/gas injectors (cases 1 and 7) is borrowed from liquid-oxygen injectors.

## Not predicted
- Four readings of case 1 (116, 117, 123, 124): the tool crashed. No input was changed to get around it.
- Ten of 22 runs of case 7 (mixtures 7 and 8 at 370 kPa, everything at 500 kPa): the laptop was on battery and the batch stopped itself at 37%. To finish, on mains power and before case 7 is opened: `python3 make.py run BINARY`, then `python3 make.py table`.
- Wall pressure and heat flux along the nozzle (cases 1, 2, 4) and wall temperature (case 7): the saved runs do not hold them.
- Case 8: inputs too weak, see `RULES.md`.

<!-- tables below are written by table.py -->

## Case 1: gaseous hydrogen and oxygen, 25.4 mm throat

**THE prediction** (class average 0.980, 0.978 to 0.990). Area ratio 1025 stands for the printed 1030.

| reading, area ratio, mixture | Isp, s | thrust, kN | CF | flow, kg/s | c\*, m/s |
|---|---|---|---|---|---|
| 112, 1025, 3.84 | 454.9 (449.0 to 465.1) | 2.2804 (2.2480 to 2.3143) | 1.8376 (1.8209 to 1.8556) | 0.5111 (0.5009 to 0.5171) | 2428 (2412 to 2464) |
| 113, 1025, 4.36 | 453.9 (447.5 to 464.6) | 2.2896 (2.2519 to 2.3287) | 1.8595 (1.8385 to 1.8817) | 0.5144 (0.5042 to 0.5202) | 2394 (2378 to 2430) |
| 114, 1025, 5.08 | 451.5 (444.2 to 463.0) | 2.3588 (2.3123 to 2.4070) | 1.8923 (1.8648 to 1.9213) | 0.5327 (0.5223 to 0.5386) | 2340 (2326 to 2374) |
| 115, 1025, 5.49 | 449.3 (441.2 to 461.3) | 2.3449 (2.2943 to 2.3970) | 1.9099 (1.8786 to 1.9425) | 0.5322 (0.5220 to 0.5381) | 2307 (2293 to 2340) |
| 116, 1025, 2.85 | none | none | none | none | none |
| 117, 1025, 3.19 | none | none | none | none | none |
| 120, 1025, 4.3 | 454.0 (447.6 to 464.6) | 2.2748 (2.2380 to 2.3131) | 1.8566 (1.8361 to 1.8784) | 0.5109 (0.5008 to 0.5168) | 2398 (2383 to 2434) |
| 121, 1025, 4.11 | 454.6 (448.4 to 465.0) | 2.2954 (2.2602 to 2.3318) | 1.8490 (1.8301 to 1.8688) | 0.5149 (0.5047 to 0.5208) | 2411 (2395 to 2447) |
| 123, 1025, 3.19 | none | none | none | none | none |
| 124, 1025, 2.78 | none | none | none | none | none |
| 125, 1025, 3.74 | 454.8 (448.9 to 464.9) | 2.2365 (2.2056 to 2.2690) | 1.8330 (1.8170 to 1.8503) | 0.5015 (0.4915 to 0.5073) | 2433 (2417 to 2470) |
| 136, 428, 3.04 | 446.0 (440.8 to 455.1) | 2.1175 (2.0950 to 2.1408) | 1.7760 (1.7661 to 1.7866) | 0.4842 (0.4744 to 0.4899) | 2463 (2446 to 2500) |
| 137, 428, 4.29 | 447.0 (441.1 to 456.9) | 2.2467 (2.2143 to 2.2802) | 1.8277 (1.8106 to 1.8457) | 0.5126 (0.5025 to 0.5184) | 2398 (2383 to 2434) |

Same chamber, nozzle of area ratio 1.4 (p0 2.44 MPa):

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 3 | 2461 (2446 to 2498) | 96.4 (95.8 to 97.8) |
| 4 | 2415 (2401 to 2449) | 96.5 (96.0 to 97.9) |
| 5 | 2343 (2330 to 2376) | 96.7 (96.2 to 98.1) |
| 6 | 2263 (2251 to 2294) | 97.0 (96.5 to 98.3) |

For the record, reading 112 with the class the tool picks alone (storables, 0.941; derived):

| reading | Isp, s | thrust, kN | CF | flow, kg/s | c\*, m/s |
|---|---|---|---|---|---|
| 112 | 436.8 (402.3 to 457.0) | 2.2804 (2.2480 to 2.3143) | 1.8376 (1.8209 to 1.8556) | 0.5323 (0.5096 to 0.5762) | 2331 (2162 to 2422) |

## Case 2: liquid oxygen and gaseous hydrogen, 25.4 mm throat

**THE prediction** (class average 0.980, 0.978 to 0.990).

| reading, area ratio, mixture | Isp, s | thrust, kN | CF | flow, kg/s | c\*, m/s |
|---|---|---|---|---|---|
| 569, 1025, 3.89 | 464.3 (459.4 to 473.1) | 11.8555 (11.7246 to 11.9874) | 1.8796 (1.8683 to 1.8910) | 2.6039 (2.5542 to 2.6319) | 2422 (2408 to 2457) |
| 570, 1025, 5.97 | 466.1 (460.3 to 475.2) | 12.9398 (12.7521 to 13.1106) | 1.9955 (1.9767 to 2.0118) | 2.8312 (2.7781 to 2.8609) | 2290 (2278 to 2322) |
| 571, 1025, 4.7 | 466.3 (461.3 to 475.2) | 12.3004 (12.1504 to 12.4479) | 1.9234 (1.9096 to 1.9368) | 2.6897 (2.6386 to 2.7183) | 2378 (2364 to 2411) |
| 575, 1025, 4.65 | 467.1 (462.3 to 475.8) | 14.1283 (13.9626 to 14.2923) | 1.9227 (1.9098 to 1.9353) | 3.0841 (3.0257 to 3.1168) | 2383 (2369 to 2416) |
| 576, 1025, 5.68 | 467.6 (462.4 to 476.5) | 14.8352 (14.6383 to 15.0181) | 1.9816 (1.9652 to 1.9960) | 3.2349 (3.1741 to 3.2687) | 2314 (2302 to 2347) |
| 577, 1025, 4.47 | 466.8 (461.9 to 475.5) | 13.9297 (13.7692 to 14.0891) | 1.9127 (1.9003 to 1.9249) | 3.0432 (2.9855 to 3.0756) | 2393 (2380 to 2427) |
| 580, 1025, 4.27 | 467.0 (462.3 to 475.6) | 15.9466 (15.7723 to 16.1214) | 1.9038 (1.8925 to 1.9150) | 3.4819 (3.4162 to 3.5189) | 2406 (2392 to 2439) |
| 601, 440, 6.15 | 454.9 (449.5 to 463.6) | 12.6714 (12.4952 to 12.8282) | 1.9597 (1.9423 to 1.9741) | 2.8403 (2.7873 to 2.8698) | 2276 (2264 to 2308) |
| 602, 440, 5.11 | 456.4 (451.8 to 464.7) | 12.0808 (11.9392 to 12.2143) | 1.9040 (1.8913 to 1.9155) | 2.6989 (2.6479 to 2.7273) | 2351 (2338 to 2384) |
| 603, 440, 4.01 | 454.8 (450.5 to 462.9) | 11.6201 (11.5044 to 11.7352) | 1.8460 (1.8369 to 1.8550) | 2.6054 (2.5559 to 2.6333) | 2416 (2402 to 2450) |

Injector variant (oxygen tubes treated as coaxial elements with slow hydrogen; outside the model's tested range; no input ranges in the band):

| reading | Isp, s | thrust, kN | CF | flow, kg/s | c\*, m/s |
|---|---|---|---|---|---|
| 569 | 463.4 (440.9 to 476.5) | 11.8555 (11.8017 to 11.9064) | 1.8796 (1.8711 to 1.8877) | 2.6087 (2.5464 to 2.7299) | 2418 (2310 to 2477) |
| 570 | 449.1 (424.9 to 470.7) | 12.9398 (12.8323 to 13.0268) | 1.9955 (1.9790 to 2.0090) | 2.9384 (2.8204 to 3.0783) | 2207 (2106 to 2299) |
| 602 | 445.1 (422.8 to 465.8) | 12.0808 (12.0140 to 12.1359) | 1.9040 (1.8935 to 1.9127) | 2.7676 (2.6557 to 2.8967) | 2293 (2190 to 2389) |

For the record, reading 569 with the class the tool picks alone (liquid hydrocarbon, 0.967; derived):

| reading | Isp, s | thrust, kN | CF | flow, kg/s | c\*, m/s |
|---|---|---|---|---|---|
| 569 | 458.1 (441.0 to 474.0) | 11.8555 (11.7246 to 11.9874) | 1.8796 (1.8683 to 1.8910) | 2.6389 (2.5487 to 2.7406) | 2390 (2312 to 2462) |

## Case 3: N2O4 with 50/50 hydrazine and UDMH, 0.6895 MPa

**THE prediction: injector model, injector C.** Short nozzles, by chamber (nominal L\*):

L\* 12.7 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1742 (1731 to 1747) | 100.2 (99.6 to 100.5) |
| 1.6 | 1741 (1728 to 1747) | 100.2 (99.4 to 100.5) |
| 1.8 | 1732 (1716 to 1739) | 100.1 (99.2 to 100.5) |
| 2 | 1714 (1696 to 1721) | 100.1 (99.1 to 100.6) |
| 2.2 | 1687 (1667 to 1695) | 100.1 (98.9 to 100.6) |

L\* 32.6 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1739 (1731 to 1746) | 100.0 (99.6 to 100.4) |
| 1.6 | 1739 (1732 to 1746) | 100.1 (99.6 to 100.4) |
| 1.8 | 1731 (1724 to 1737) | 100.1 (99.7 to 100.4) |
| 2 | 1713 (1706 to 1720) | 100.1 (99.7 to 100.4) |
| 2.2 | 1687 (1680 to 1694) | 100.1 (99.7 to 100.5) |

L\* 42.6 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1738 (1729 to 1745) | 100.0 (99.5 to 100.4) |
| 1.6 | 1738 (1730 to 1745) | 100.0 (99.5 to 100.4) |
| 1.8 | 1729 (1722 to 1736) | 100.0 (99.6 to 100.4) |
| 2 | 1712 (1705 to 1719) | 100.0 (99.6 to 100.4) |
| 2.2 | 1686 (1679 to 1693) | 100.0 (99.6 to 100.4) |

L\* 52.5 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1736 (1727 to 1745) | 99.9 (99.3 to 100.4) |
| 1.6 | 1737 (1728 to 1744) | 99.9 (99.4 to 100.4) |
| 1.8 | 1728 (1720 to 1736) | 99.9 (99.5 to 100.4) |
| 2 | 1711 (1704 to 1718) | 99.9 (99.5 to 100.4) |
| 2.2 | 1685 (1677 to 1692) | 100.0 (99.5 to 100.4) |

L\* 62.5 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1735 (1724 to 1744) | 99.8 (99.2 to 100.3) |
| 1.6 | 1735 (1726 to 1744) | 99.8 (99.3 to 100.3) |
| 1.8 | 1727 (1719 to 1735) | 99.9 (99.4 to 100.3) |
| 2 | 1710 (1702 to 1718) | 99.9 (99.4 to 100.3) |
| 2.2 | 1684 (1676 to 1692) | 99.9 (99.4 to 100.4) |

L\* 45.9 in:

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1739 (1732 to 1746) | 100.1 (99.7 to 100.4) |
| 1.6 | 1740 (1733 to 1746) | 100.1 (99.7 to 100.4) |
| 1.8 | 1731 (1725 to 1737) | 100.1 (99.7 to 100.4) |
| 2 | 1714 (1708 to 1719) | 100.1 (99.8 to 100.4) |
| 2.2 | 1688 (1682 to 1694) | 100.1 (99.8 to 100.5) |

The same with the class average (derived; the L\* 42.6 in chamber, but the class does not depend on L\*):

| mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 1.4 | 1635 (1516 to 1698) | 94.1 (87.2 to 97.7) |
| 1.6 | 1636 (1517 to 1698) | 94.1 (87.3 to 97.7) |
| 1.8 | 1628 (1510 to 1689) | 94.1 (87.3 to 97.7) |
| 2 | 1611 (1495 to 1672) | 94.1 (87.3 to 97.7) |
| 2.2 | 1586 (1472 to 1647) | 94.1 (87.3 to 97.7) |

60:1 cone, **THE prediction** (injector model):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 315.6 (311.1 to 319.6) | 1.7805 (1.7610 to 1.7982) | 100.0 (99.5 to 100.4) |
| 1.6 | 319.9 (315.0 to 324.2) | 1.8042 (1.7791 to 1.8264) | 100.0 (99.6 to 100.4) |
| 1.8 | 321.6 (316.1 to 326.3) | 1.8228 (1.7937 to 1.8483) | 100.0 (99.6 to 100.4) |
| 2 | 320.6 (314.6 to 325.9) | 1.8363 (1.8048 to 1.8639) | 100.0 (99.6 to 100.4) |
| 2.2 | 317.0 (310.4 to 323.0) | 1.8446 (1.8123 to 1.8732) | 100.0 (99.5 to 100.5) |

60:1 cone, class average (derived):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 297.0 (272.6 to 310.9) | 1.7805 (1.7610 to 1.7982) | 94.1 (87.3 to 97.7) |
| 1.6 | 301.0 (275.9 to 315.3) | 1.8042 (1.7791 to 1.8264) | 94.1 (87.3 to 97.7) |
| 1.8 | 302.6 (276.9 to 317.4) | 1.8228 (1.7937 to 1.8483) | 94.1 (87.4 to 97.7) |
| 2 | 301.8 (275.7 to 317.0) | 1.8363 (1.8048 to 1.8639) | 94.2 (87.4 to 97.7) |
| 2.2 | 298.5 (272.2 to 314.2) | 1.8446 (1.8123 to 1.8732) | 94.2 (87.4 to 97.7) |

60:1 SPS contour (80% Rao bell stands in), **THE prediction** (injector model):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 316.6 (312.3 to 320.4) | 1.7859 (1.7681 to 1.8025) | 100.0 (99.5 to 100.4) |
| 1.6 | 320.6 (316.0 to 324.9) | 1.8084 (1.7854 to 1.8297) | 100.0 (99.6 to 100.4) |
| 1.8 | 322.1 (317.0 to 326.9) | 1.8260 (1.7992 to 1.8510) | 100.0 (99.6 to 100.4) |
| 2 | 321.0 (315.4 to 326.4) | 1.8386 (1.8095 to 1.8664) | 100.0 (99.6 to 100.4) |
| 2.2 | 317.3 (311.1 to 323.5) | 1.8464 (1.8164 to 1.8758) | 100.0 (99.5 to 100.5) |

60:1 SPS contour (80% Rao bell stands in), class average (derived):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 297.9 (273.7 to 311.7) | 1.7859 (1.7681 to 1.8025) | 94.1 (87.3 to 97.7) |
| 1.6 | 301.7 (276.8 to 316.0) | 1.8084 (1.7854 to 1.8297) | 94.1 (87.3 to 97.7) |
| 1.8 | 303.2 (277.7 to 317.9) | 1.8260 (1.7992 to 1.8510) | 94.1 (87.4 to 97.7) |
| 2 | 302.2 (276.4 to 317.4) | 1.8386 (1.8095 to 1.8664) | 94.2 (87.4 to 97.7) |
| 2.2 | 298.8 (272.8 to 314.6) | 1.8464 (1.8164 to 1.8758) | 94.2 (87.4 to 97.7) |

40:1 transtage contour (80% Rao bell stands in), **THE prediction** (injector model):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 312.8 (308.8 to 316.5) | 1.7649 (1.7480 to 1.7806) | 100.0 (99.5 to 100.4) |
| 1.6 | 316.5 (312.1 to 320.6) | 1.7852 (1.7634 to 1.8055) | 100.0 (99.6 to 100.4) |
| 1.8 | 317.7 (312.8 to 322.2) | 1.8009 (1.7755 to 1.8246) | 100.0 (99.6 to 100.4) |
| 2 | 316.4 (311.0 to 321.5) | 1.8120 (1.7844 to 1.8381) | 100.0 (99.6 to 100.4) |
| 2.2 | 312.5 (306.6 to 318.3) | 1.8184 (1.7901 to 1.8458) | 100.0 (99.6 to 100.5) |

40:1 transtage contour (80% Rao bell stands in), class average (derived):

| mixture | Isp, s | CF | c\* efficiency, % |
|---|---|---|---|
| 1.4 | 294.4 (270.6 to 307.9) | 1.7649 (1.7480 to 1.7806) | 94.1 (87.3 to 97.7) |
| 1.6 | 297.8 (273.4 to 311.8) | 1.7852 (1.7634 to 1.8055) | 94.1 (87.3 to 97.7) |
| 1.8 | 299.0 (274.1 to 313.4) | 1.8009 (1.7755 to 1.8246) | 94.1 (87.4 to 97.7) |
| 2 | 297.8 (272.5 to 312.6) | 1.8120 (1.7844 to 1.8381) | 94.1 (87.4 to 97.7) |
| 2.2 | 294.3 (268.8 to 309.6) | 1.8184 (1.7901 to 1.8458) | 94.2 (87.4 to 97.7) |

## Case 4: LOX/RP-1 calorimeter, short chamber

**THE prediction** (injector model). The heat flux is for a clean wall at 600 K; its band was set in RULES.md, not printed by the tool.

| run, pressure, mixture | c\*, m/s | c\* efficiency, % | peak heat flux, MW/m2 |
|---|---|---|---|
| 28, 4.29 MPa, 2.626 | 1771 (1729 to 1791) | 99.5 (97.1 to 100.6) | 47.3 (35.8 to 58.1) |
| 29a, 4.34 MPa, 2.795 | 1758 (1715 to 1779) | 99.5 (97.1 to 100.7) | 46.4 (35.1 to 57.1) |
| 29b, 4.33 MPa, 3.006 | 1739 (1695 to 1762) | 99.6 (97.1 to 100.9) | 44.5 (33.7 to 54.7) |
| 31a, 4.34 MPa, 2.86 | 1752 (1709 to 1774) | 99.6 (97.1 to 100.8) | 45.9 (34.7 to 56.4) |
| 31b, 4.31 MPa, 2.99 | 1740 (1696 to 1763) | 99.5 (97.1 to 100.9) | 44.5 (33.7 to 54.7) |
| 32a, 4.35 MPa, 2.386 | 1786 (1750 to 1801) | 99.5 (97.6 to 100.4) | 49.0 (37.1 to 60.2) |
| 32b, 4.32 MPa, 2.664 | 1769 (1726 to 1789) | 99.5 (97.1 to 100.7) | 47.3 (35.8 to 58.1) |
| x, 4.32 MPa, 3.32 | 1707 (1665 to 1733) | 99.4 (97.0 to 101.0) | 42.6 (32.2 to 52.4) |
| 33, 8.87 MPa, 3.324 | 1739 (1718 to 1748) | 100.4 (99.2 to 101.0) | 79.8 (60.3 to 98.0) |

Class average (derived):

| run, pressure, mixture | c\*, m/s | c\* efficiency, % |
|---|---|---|
| 28, 4.29 MPa, 2.626 | 1723 (1664 to 1777) | 96.8 (93.5 to 99.8) |
| 29a, 4.34 MPa, 2.795 | 1711 (1653 to 1765) | 96.9 (93.6 to 99.9) |
| 29b, 4.33 MPa, 3.006 | 1695 (1637 to 1748) | 97.0 (93.7 to 100.1) |
| 31a, 4.34 MPa, 2.86 | 1706 (1648 to 1760) | 97.0 (93.7 to 100.0) |
| 31b, 4.31 MPa, 2.99 | 1696 (1638 to 1749) | 97.0 (93.7 to 100.1) |
| 32a, 4.35 MPa, 2.386 | 1733 (1675 to 1787) | 96.6 (93.3 to 99.6) |
| 32b, 4.32 MPa, 2.664 | 1720 (1662 to 1774) | 96.8 (93.5 to 99.8) |
| x, 4.32 MPa, 3.32 | 1667 (1610 to 1719) | 97.1 (93.8 to 100.2) |
| 33, 8.87 MPa, 3.324 | 1683 (1626 to 1734) | 97.2 (93.9 to 100.2) |

Check with a 25 degree converging part instead of 8.7 (no input ranges in the band; wall 600 K):

- run 28: c\* 1767 (1733 to 1776) m/s, efficiency 99.3 (97.4 to 99.8)%, peak heat flux 48.6 MW/m2
- run 33: none

Wall-temperature effect used for the flux band: 1.024 times at 400 K, 0.946 times at 800 K (mean of runs 28 and 33: [(1.0286161054922383, 0.9269381955191215), (1.019309300673534, 0.9644160441116554)]).

## Case 7: film-cooled gaseous hydrogen/oxygen thruster

**THE prediction**, 60% of the fuel as film:

| nominal pressure kPa, mixture | Isp, s | thrust, kN | c\*, m/s | c\* efficiency, % |
|---|---|---|---|---|
| 255, 4 | 337.5 (262.2 to 379.0) | 0.0521 (0.0511 to 0.0531) | 2027 (1579 to 2267) | 82.1 (63.9 to 91.8) |
| 255, 6 | 292.6 (232.3 to 335.6) | 0.0523 (0.0511 to 0.0537) | 1749 (1404 to 1985) | 76.9 (61.7 to 87.3) |
| 255, 8 | 268.6 (217.0 to 309.8) | 0.0530 (0.0517 to 0.0545) | 1584 (1298 to 1803) | 75.4 (61.8 to 85.8) |
| 370, 4 | 344.2 (267.7 to 386.3) | 0.0764 (0.0751 to 0.0779) | 2044 (1597 to 2282) | 82.6 (64.5 to 92.1) |
| 370, 5 | 318.4 (250.4 to 362.4) | 0.0765 (0.0749 to 0.0785) | 1887 (1496 to 2129) | 79.3 (62.8 to 89.4) |
| 370, 6 | 298.7 (236.8 to 342.8) | 0.0769 (0.0750 to 0.0791) | 1762 (1415 to 1997) | 77.1 (62.0 to 87.5) |
| 370, 7 | none | none | none | none |
| 370, 8 | none | none | none | none |
| 500, 4 | none | none | none | none |
| 500, 6 | none | none | none | none |
| 500, 8 | none | none | none | none |

**THE prediction**, 75% of the fuel as film:

| nominal pressure kPa, mixture | Isp, s | thrust, kN | c\*, m/s | c\* efficiency, % |
|---|---|---|---|---|
| 255, 4 | 305.5 (199.0 to 381.1) | 0.0521 (0.0511 to 0.0531) | 1835 (1200 to 2280) | 74.3 (48.6 to 92.3) |
| 255, 6 | 259.9 (177.3 to 328.2) | 0.0523 (0.0511 to 0.0537) | 1554 (1074 to 1943) | 68.3 (47.2 to 85.5) |
| 255, 8 | 235.6 (166.2 to 297.2) | 0.0530 (0.0517 to 0.0545) | 1390 (997 to 1731) | 66.2 (47.5 to 82.4) |
| 370, 4 | 311.1 (202.9 to 388.0) | 0.0764 (0.0751 to 0.0779) | 1848 (1212 to 2293) | 74.6 (48.9 to 92.6) |
| 370, 5 | 284.9 (190.4 to 358.6) | 0.0765 (0.0749 to 0.0785) | 1688 (1140 to 2107) | 70.9 (47.9 to 88.5) |
| 370, 6 | 265.0 (180.5 to 335.0) | 0.0769 (0.0750 to 0.0791) | 1563 (1081 to 1954) | 68.5 (47.3 to 85.6) |
| 370, 7 | none | none | none | none |
| 370, 8 | none | none | none | none |
| 500, 4 | none | none | none | none |
| 500, 6 | none | none | none | none |
| 500, 8 | none | none | none | none |

Class average 0.980 (0.978 to 0.990), no film (derived):

| nominal pressure kPa, mixture | Isp, s | thrust, kN | c\*, m/s | c\* efficiency, % |
|---|---|---|---|---|
| 255, 4 | 388.0 (383.0 to 397.4) | 0.0521 (0.0511 to 0.0531) | 2331 (2304 to 2377) | 94.4 (93.3 to 96.2) |
| 255, 6 | 362.3 (356.1 to 373.0) | 0.0523 (0.0511 to 0.0537) | 2166 (2146 to 2204) | 95.3 (94.4 to 97.0) |
| 255, 8 | 341.2 (334.7 to 351.8) | 0.0530 (0.0517 to 0.0545) | 2012 (1997 to 2045) | 95.8 (95.1 to 97.4) |
| 370, 4 | 395.0 (389.7 to 404.9) | 0.0764 (0.0751 to 0.0779) | 2346 (2321 to 2391) | 94.8 (93.7 to 96.6) |
| 370, 5 | 382.5 (376.4 to 393.3) | 0.0765 (0.0749 to 0.0785) | 2267 (2244 to 2308) | 95.2 (94.3 to 96.9) |
| 370, 6 | 370.2 (363.2 to 381.7) | 0.0769 (0.0750 to 0.0791) | 2183 (2164 to 2221) | 95.6 (94.8 to 97.3) |
| 370, 7 | none | none | none | none |
| 370, 8 | none | none | none | none |
| 500, 4 | none | none | none | none |
| 500, 6 | none | none | none | none |
| 500, 8 | none | none | none | none |

## Points without a result

- c1 116 class: the tool stopped: "engines/c1-116-class.json: outside what the gas model covers"
- c1 117 class: the tool stopped: "engines/c1-117-class.json: outside what the gas model covers"
- c1 123 class: the tool stopped: "engines/c1-123-class.json: outside what the gas model covers"
- c1 124 class: the tool stopped: "engines/c1-124-class.json: outside what the gas model covers"
- c4 33 converge25: the tool stopped: "engines/c4-33-converge25.json: the flow did not settle for this shape"
- c7 p370 of7 film60: not run
- c7 p370 of7 film75: not run
- c7 p370 of8 film60: not run
- c7 p370 of8 film75: not run
- c7 p500 of4 film60: not run
- c7 p500 of4 film75: not run
- c7 p500 of6 film60: not run
- c7 p500 of6 film75: not run
- c7 p500 of8 film60: not run
- c7 p500 of8 film75: not run

## Warnings the tool printed

- At sea level the flow would separate from the wall inside this nozzle, which the steady solver does not cover, so it gives no sea-level numbers. The resolved flow in the window can work it out. (43 runs: c1 112 class, c1 113 class, c1 114 class, c1 115 class, ...)
- coaxial velocity parameter 0.0 is outside the drop-size tests (0.24 to 15) (3 runs: c2 569 injector, c2 570 injector, c2 602 injector)
- O2(L): chamber pressure is above critical, so drops become gas on reaching 155 K; the correlations were measured below critical (4 runs: c2 569 injector, c2 570 injector, c2 602 injector, c4 33 injector)
- coaxial mixing parameter 6 is outside the tests (260 to 6500) (1 runs: c2 569 injector)
- coaxial mixing parameter 2 is outside the tests (260 to 6500) (1 runs: c2 570 injector)
- coaxial mixing parameter 3 is outside the tests (260 to 6500) (1 runs: c2 602 injector)
- RP-1: chamber pressure is above critical, so drops become gas on reaching 660 K; the correlations were measured below critical (10 runs: c4 28 injector, c4 28 converge25, c4 29a injector, c4 29b injector, ...)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 217); the friction model assumes full turbulence. (2 runs: c7 p255 of4 film60, c7 p255 of4 film75)
- The injector is computed to burn only 83% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (2 runs: c7 p255 of4 film60, c7 p370 of4 film60)
- coaxial velocity parameter 19.0 is outside the drop-size tests (0.24 to 15) (2 runs: c7 p255 of4 film60, c7 p255 of4 film75)
- The injector is computed to burn only 77% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (2 runs: c7 p255 of4 film75, c7 p370 of4 film75)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 169); the friction model assumes full turbulence. (2 runs: c7 p255 of6 film60, c7 p255 of6 film75)
- The injector is computed to burn only 82% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (2 runs: c7 p255 of6 film60, c7 p370 of5 film60)
- The injector is computed to burn only 75% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (2 runs: c7 p255 of6 film75, c7 p370 of6 film75)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 162); the friction model assumes full turbulence. (2 runs: c7 p255 of8 film60, c7 p255 of8 film75)
- The injector is computed to burn only 81% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (2 runs: c7 p255 of8 film60, c7 p370 of6 film60)
- The injector is computed to burn only 74% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (1 runs: c7 p255 of8 film75)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 279); the friction model assumes full turbulence. (2 runs: c7 p370 of4 film60, c7 p370 of4 film75)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 238); the friction model assumes full turbulence. (2 runs: c7 p370 of5 film60, c7 p370 of5 film75)
- The injector is computed to burn only 76% of ideal. Below 90% the model has been wrong by 8 to 12 points in tests, so take this as a rough guess. (1 runs: c7 p370 of5 film75)
- The wall layer at the throat is barely turbulent (momentum Reynolds number 214); the friction model assumes full turbulence. (2 runs: c7 p370 of6 film60, c7 p370 of6 film75)
