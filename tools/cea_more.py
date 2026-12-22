"""NASA CEA's answers for propellants beyond the main table, from CEA's own reactant data: data/reference/cea_more.csv.
Usage: checker/.venv-cea/bin/python tools/cea_more.py"""
from rocketcea.cea_obj import CEA_Obj, add_new_fuel, add_new_oxidizer
OX = {"O2(L)": "", "HNO3(L)": "", "H2O2(L)": " t(k)=298.15"}
FUEL = {"NH3(L)": "", "C2H5OH(L)": " t(k)=298.15", "CH3OH(L)": " t(k)=298.15", "C2H6(L)": "", "C2H4(L)": "", "C3H8(L)": "", "C3H6(L),propyle": "",
        "C2H2(L),acetyle": "", "C4H10(L),n-buta": "", "C6H14(L),n-hexa": " t(k)=298.15", "C7H16(L),n-hept": " t(k)=298.15", "JP-10(L)": "", "CH3NO2(L)": "",
        "C6H5NH2(L)": " t(k)=298.15", "RP-1": ""}
RUNS = [("O2(L)", f, r) for f, r in [("NH3(L)", 1.3), ("C2H5OH(L)", 1.8), ("CH3OH(L)", 1.3), ("C2H6(L)", 3.0), ("C2H4(L)", 2.6), ("C3H8(L)", 2.9), ("C3H6(L),propyle", 2.7),
        ("C2H2(L),acetyle", 2.4), ("C4H10(L),n-buta", 2.8), ("C6H14(L),n-hexa", 2.7), ("C7H16(L),n-hept", 2.7), ("JP-10(L)", 2.5), ("CH3NO2(L)", 0.3)]] + [("HNO3(L)", "C6H5NH2(L)", 2.8), ("H2O2(L)", "RP-1", 7.0)]
card = lambda role, n, t: f"{role} {n} wt%=100.{t}\n"
# RocketCEA dislikes hyphens and brackets in names, so its own names are plain numbers.
KEY = {n: f"p{i}" for i, n in enumerate([*OX, *FUEL])}
for n, t in OX.items(): add_new_oxidizer(KEY[n], card("oxid", n, t))
for n, t in FUEL.items(): add_new_fuel(KEY[n], card("fuel", n, t))
lines = ["oxidizer;fuel;mixture_ratio;chamber_mpa;area_ratio;chamber_k;cstar;isp_vac;isp_vac_frozen_throat"]
for o, f, r in RUNS:
    c = CEA_Obj(oxName=KEY[o], fuelName=KEY[f])
    for p, e in [(2., 10.), (10., 60.)]:
        psi = p * 1e6 / 6894.757293168
        g = 9.80665 / 32.174049
        lines.append(f"{o};{f};{r};{p};{e};{c.get_Tcomb(psi, r) / 1.8:.3f};{c.get_Cstar(psi, r) * .3048:.3f};{c.get_Isp(psi, r, e):.4f};{c.get_Isp(psi, r, e, frozen=1, frozenAtThroat=1):.4f}")
open("data/reference/cea_more.csv", "w").write("\n".join(lines) + "\n")
