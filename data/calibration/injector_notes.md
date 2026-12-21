# Injector c* efficiency: review statements and caveats (all read in the document unless marked)

PDFs and text: ./pdf/  (NTRS: https://ntrs.nasa.gov/api/citations/<id>/downloads/<id>.pdf). Data: data.csv, stats: stats.txt (from mk.py).

## Normal ranges
- NASA SP-125, Huzel & Huang 1971 (NTRS 19710019929), printed p.16: "The values for eta_v* range from 0.87 to 1.03." (general c* correction factor, all engines).
- Same, thrust chamber chapter (PDF pp.94-95): for "a good combustion chamber and injector design, the c* correction factor for LO2/RP-1 ... will be about 0.975"; also about 0.975 in the LO2/LH2 example.
- Hulka and Jones (NTRS 20100034924), intro: gaseous-CH4 coax "High performance (>98% C*)"; with LCH4 injectors "Performance ... has generally been moderate (C*~93-96%)".
- NASA TM 79319 (19800004908), p.7: like-on-like doublet is mixing limited; triplets are vaporization limited.

## Mixture-ratio maldistribution, Rupe E_m
- 19810007661, p.7: E_m "82%" for transverse like-on-like (TLOL-1200) vs "73%" pre-atomized triplet (hot-fire inferred; LOX/RP-1). p.51: PAT-2000 73-77%. Not significantly changed by chamber length or fuel heating.
- 20100034924 p.11: like-on-like pairs E_m predicted 77% by correlation (matched measured c* 95.6%), "can be increased from 77% to 84% and c* can improve up to 2%".
- same, p.9-10: Burick correlation for recessed/non-recessed shear coax used at 83%; anchoring values 79.5% and 89% (model anchors, single-element cases from a university rig; only the E_m values are copied here).
- same, p.11-12: swirl coax uni-element E_m about 94% and 95% (from Hulka et al. liquid/liquid cold flow).
- 19930003780: E_m 0.85 assumed in the analysis (assumption, not measurement).
- NASA SP-8089 (19760023196, OCR): gives the optimum-mixing correlation and Table IV mixing factors M (not E_m values). Impingement misalignment: "a 20-percent variation in the misimpingement of the jet centerline causes a 15-percent change in mixing uniformity" (OCR reads "1S-pereent"); impingement angle 0 to 41 deg "increases mixing uniformity by about 30 to 40 percent". I found no table of E_m ranges by element type in it (OCR text search only).

## Nozzle / chamber heat transfer uncertainty
- 19690030691 (NASA TM 1969), PDF p.20, citing an earlier liquid-engine study: measured vs Bartz-type prediction "from 80 percent above to 45 percent below in the throat region, with the best correlation in the divergent section" (the passage wording on which is above which should be re-read on the page before use).
- same, PDF p.39 and conclusions (solid motor): both Bartz methods "overpredict the heat transfer coefficients"; at the throat, early data "slightly overpredicted".
- 19810007661, p.7-9: calorimeter heat flux below prediction near the injector and 10% greater than predicted at the throat.
- NASA SP-8087 (19730022965), p.15: "The weakest link in the analysis is the analytical description of the gas-side thermal conditions"; Bartz-derived methods "must be used with real caution".
- Friction: nothing found.

## Caveats
- Points are mostly small NASA-contract hardware, 0.6-7 MPa. Few high-pressure data.
- Several values read off bar charts/plots (+/-0.3 to 1.5) or derived from "about 1 point higher" statements; see notes column.
- ERE rows (19810007661) kept in CSV but left out of c* statistics.
- 19750010239/43 are Rocketdyne research injectors from the shuttle orbit-maneuvering technology program, not the flown engine. Drop if that is too close.
- Some source documents (19810007661, 19930003780, 20100034924, SP-8089) also mention excluded flight engines; none of those values were copied. A secondhand MMH/NTO high-pressure swirl-coax result was also omitted because it could be an excluded engine's development line.

## Seen only as a search snippet (not opened)
- Rahman et al. LOX/GH2 swirl coax c* > 92% (quoted inside 19990100639; secondhand).
- NTRS 20090014736 (Ares subscale LOX/LH2): swirl above shear at cold H2; no numbers; PDF not downloadable.

## Not found
CPIA 178/245/246, SP-8120, SP-8113, Sutton's own range, M. Popp, Purdue single-element, DTIC PDFs (download failed), hydrazine monopropellant-class data, LOX/HC pintle c*.
