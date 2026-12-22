"""Case 7 against NASA TM-106281, Figs. 6 and 14, vacuum Isp read by eye (+-2 s), injector SN 02, at the predicted mixtures. python3 score7.py"""
import re, statistics as st
M = {60: {(255, 4): 363, (255, 6): 324, (255, 8): 303.5, (370, 4): 350.5, (370, 5): 334, (370, 6): 329, (370, 7): 313, (370, 8): 312.5, (500, 4): 355, (500, 6): 333, (500, 8): 312},
     75: {(255, 4): 335, (255, 6): 321, (255, 8): 294.5, (370, 4): 327, (370, 5): 325.5, (370, 6): 328, (370, 7): 308.5, (370, 8): 298.5, (500, 4): 347, (500, 6): 338, (500, 8): 306}}
T = open("SECOND_BATCH.md").read().split("## Case 7")[1]
for film in (60, 75):
    part = T.split(f"{film}% of the fuel as film:")[1].split("% of the fuel")[0]
    d, hit = [], 0
    for (p, of), m in M[film].items():
        c = [float(x) for x in re.findall(r"\d+\.?\d*", next(l for l in part.split("\n") if l.startswith(f"| {p}, {of} |")).split("|")[2])]
        d.append(100 * (c[0] / m - 1)); hit += c[1] <= m <= c[2]
    print(f"{film}% film: Isp predicted over measured: mean {st.fmean(d):+.1f}%, RMS {st.fmean(x * x for x in d) ** .5:.1f}%, worst {max(d, key=abs):+.1f}%; in band {hit} of {len(d)}; by mixture 4, 6, 8: " + ", ".join(f"{st.fmean(x for x, (k, _) in zip(d, M[film].items()) if k[1] == of):+.0f}%" for of in (4, 6, 8)))
