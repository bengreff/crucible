# Antiproton annihilation: measured data (collected 2026-12-21)

Labels: measured / evaluated / Monte Carlo (MC) / theory / derived (my arithmetic).
No nozzle efficiency, thrust or Isp figure was recorded.

## Sources
- KL = Klempt, Batty, Richard review, https://arxiv.org/abs/hep-ex/0501020
- CB = Amsler, Rev. Mod. Phys. 70, 1293, https://arxiv.org/abs/hep-ex/9708025
- A19 = Amsler LEAR review, https://arxiv.org/abs/1908.08455

## CSV files (this folder)
multiplicity, final_states, kaon_states, resonance_channels, spectrum_cbarrel_{pip,pim,pi0},
pbarp_annihilation_xsec, nuclear_targets, particles, dedx_H2_gas (all .csv).

## 1. At rest in liquid H2
Charged prongs (measured, Ghesquiere 1974; KL Table 6): 0: 4.1 +0.2/-0.6 %; 2: 43.2 +0.9/-0.7; 4: 48.6 +0.9/-0.7; 6: 4.1 +-0.2.
Prongs include charged kaons.
Mean multiplicities:
- n(pi+-) = 3.054 +0.040/-0.036 (measured, KL eq 5.1)
- evaluated fit (KL eq 5.3): n(pi) = 4.98 +-0.13, n(pi+-) = 3.05 +-0.04, n(pi0) = 1.93 +-0.12
- from CB inclusive spectra (KL eq 5.5): n(pi) 5.19 +-0.15, pi+- 3.12 +-0.12, pi0 2.07 +-0.08
- CB review p.3: 3.0 +-0.2 charged, 2.0 +-0.2 pi0; all neutral 3.9 +-0.3 %
Total pion number (KL Table 8), % of all annihilations: 2: 0.38+-0.03; 3: 7.4+-0.3; 4: 18.1+-1.8; 5: 35.2+-3.7;
6: 23.3+-2.8; 7: 3.3+-0.3. Sum 87.7 (derived); the rest is non-pionic-only or unreconstructed.
A pi0-number distribution was not found as a single table; it must be built from exclusive states (final_states.csv), which is incomplete (MM = missing mass rows).
Note KL Fig. 11 / eq. text gives mean 5.03+-0.05 pions, width 1.13+-0.07 (Gaussian fit).
eta: 0.0698 +-0.0079 per annihilation (KL eq 5.4). Inclusive omega rate: stated unknown (KL p.33).
Kaons: (5.4 +-1.7) % of annihilations; Ks+anything (1.55+-0.06) % (KL eq 5.10, 5.11).
Liquid H2 is S-wave dominated; two-body fractions change in gas (KL Tables 15-20), relevant to a gas target.

## 2. Charged pion momentum at rest
Spectrum: Crystal Barrel, measured, KL Fig. 12, digitised by me from a 600 dpi render, 10 MeV/c bins.
Acceptance range about 60 to 915 MeV/c. Acceptance correction not stated. Digitisation error not formally estimated.
Derived from the digitised histogram (as drawn, pi+ / pi- agree to 0.1 MeV/c):
- mean p 330 MeV/c (328 if the missing region below 60 is filled as p^2; adds 0.7 %)
- median p 305; rms p 365
- mean kinetic energy 224 MeV (223 filled); mean total energy 364 MeV
- mean beta 0.876 (0.872 filled); median beta 0.91
- beta evaluated at the mean p or mean energy: 0.92
- fraction of charged pions with beta < 0.81 (p < 193 MeV/c): about 19 %
pi0: mean p 367, mean T 263, mean total E 397 MeV, mean beta 0.887.
Energy check (derived): 3.05*364 + 1.93*397 = 1876 MeV vs 2 m_p = 1876.5. Supports the digitisation (kaons neglected, so agreement is partly luck).

Other statements:
- ASTERIX, gaseous H2: "average pion momentum is 350 MeV/c" (measured, A19 Fig. 3 caption; low cut from acceptance, which raises a mean).
- Mean charged-pion kinetic energy 230 MeV, quoted in the introduction of https://arxiv.org/abs/2407.06721 (secondary; its refs 8, 9 not opened).

0.94c against 0.81c:
- Measured spectrum: the average speed <v> is 0.87-0.88c. The speed of a pion with the average momentum or energy is 0.92c.
- 0.94c would be a pion with T about 270 MeV (p 385). No measured charged mean reaches it. (A pi0 at its mean energy has beta 0.94.)
- 0.81c would be T about 98 MeV (p 193). It is near neither the measured mean nor the median.
- I did not open the propulsion papers, so I do not know how they define either number.
- A simulator should sample the spectrum, not use one speed.
- The Maxwell-Boltzmann curve (T about 120 MeV) drawn in Fig. 12 is a fit (theory) and overshoots at low p; do not sample it.

## 3. In flight and cross-section
pbarp_annihilation_xsec.csv: measured. OBELIX 43.6-174 MeV/c (T 1-16 MeV; HEPData gives beta*sigma, sigma derived; extra 3.4 % normalisation).
Brueckner 1990, 177-about 600 MeV/c (thick: further 2.2 %, thin: 4.4 % normalisation). Around 100 MeV kinetic (447 MeV/c): about 101 mb.
Thin and thick sets disagree at the lowest overlapping momenta (e.g. 267 mb at 176.8 vs 222 mb at 174.4 OBELIX).
Multiplicity at 10-100 MeV for free pbar p: NO measurement found.
Nearest point: 1.6 GeV/c (T about 0.92 GeV): n(pi+-) = 3.46+-0.04, n(pi0) = 1.92+-0.04
(measured, Gargamelle propane-freon, A19 p.4 and Fig. 4; original not opened).

## 4. Nuclei at rest (nuclear_targets.csv)
Charged pions per pbar (measured, Polster 1995): C 2.77+-0.08, Al 2.68, Cu 2.53, Ag 2.51, Au 2.47, U 2.41+-0.06.
Protons per pbar 15-200 MeV (Hofmann 1990): C 0.60, U 1.23 (sys 0.39). d and t also in the CSV.
pbar n (measured, KL Table 10, liquid D2, proton-spectator cut): pions by topology: 1 charged 16.4+-0.5 %, 3: 59.7+-1.2, 5: 23.4+-0.7, 7: 0.39+-0.07.
  derived means: pi+ 1.08, pi- 2.07, charged 3.15 (quoted 1.07+-0.04 and 2.07+-0.04 in arXiv 2407.06721).
Deuterium: annihilates on p vs n = 0.571 : 0.429 (KL eq 5.14 text). Derived charged pions = 0.571*3.05 + 0.429*3.15 = 3.09
  (ignores final-state interaction; NOT a measurement).
Helium-4: charged-pair distribution K = 0,1,2,3: 4.96+-0.52, 46.64+-1.65, 43.83+-2.52, 4.20+-1.42 % (measured streamer chamber, as tabulated in
  https://arxiv.org/abs/2611.04991 Table IX; originals not opened). Derived mean charged = 2.94. p-bar p and p-bar n lumped, odd-charge states absent.
A19 p.23: average pion momentum on nuclei 350 MeV/c (no original opened).
Fragment energy: Hofmann gives spectral slopes (HEPData ins303944 Tables 1-3; C protons two-slope 7.1 and 99.1 MeV, U 6.0 and 76.1 MeV).
Total energy carried by fragments and neutron yields: NOT obtained (in Polster's paper, PRC 51, 1167; only its pion table is on HEPData).
Recent cross-check of multiplicities on C, Mo, Au: arXiv 2407.06721 (detector-level, compare to MC).

## 5. Particles (particles.csv, PDG 2025 summary tables, evaluated)
pi+- 139.57039 MeV, 2.6033e-8 s, mu nu 99.98770 %. pi0 134.9768 MeV, 8.43e-17 s, 2 gamma 98.823 %.
mu 105.6583755 MeV, 2.1969811e-6 s, e nu nu about 100 %.

## 6. Energy loss
H2 gas (evaluated/theory), https://pdg.lbl.gov/2024/AtomicNuclearProperties/MUE/muE_hydrogen_gas.txt: I = 19.2 eV,
muon minimum ionisation 4.103 MeV cm2/g at p 373 MeV/c (beta gamma 3.53), density 8.376e-5 g/cm3.
dedx_H2_gas.csv: pions and antiprotons at the same beta gamma (derived), plus a computed Bethe column. At low speed the Barkas effect
(negative particles lose less than positive) is not included; see PDG passage review https://pdg.lbl.gov/2024/reviews/rpp2024-rev-passage-particles-matter.pdf.
Below about 50 MeV antiproton kinetic energy the Bethe values have no tabulated check here.
NIST PSTAR (protons) could not be queried (form refused the request).
Ionised hydrogen:
- Theory, fast particle: the PDG review says that at high energy the density correction makes the plasma energy hbar*wp replace I
  (hbar*wp = 28.816 eV * sqrt(rho<Z/A>), rho in g/cm3). Extending this to a fully ionised gas, with free electrons at all speeds, gives
  -dE/dx ~ K z^2 (Z/A)/beta^2 [ln(2 m_e c^2 beta^2 gamma^2 / hbar wp) - beta^2/2]. This formula is my inference, not quoted from a source; verify.
- Non-relativistic full theory: Brown, Preston, Singleton, https://arxiv.org/abs/physics/0501084 (abstract opened).
- Li and Petrasso 1993 (PRL 70, 3059) is the common model; not opened.
