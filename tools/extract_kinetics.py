"""Recombination chemistry for nozzle flow: the reactions of GRI-Mech 3.0 (gri30.yaml, distributed with Cantera) whose species are all in SMALL.
Writes data/kinetics.json in SI units (mol, m3, s, K). Usage: ~/venvs/crucible/bin/python tools/extract_kinetics.py"""
import cantera as ct, json, re
from pathlib import Path
SMALL="H H2 O O2 OH H2O HO2 H2O2 CO CO2 HCO N N2 NO NO2 N2O NH HNO".split()
g=ct.Solution('gri30.yaml'); out=[]
def arr(r): return [r.pre_exponential_factor,r.temperature_exponent,r.activation_energy/ct.gas_constant]   # kmol units
for r in g.reactions():
    sp=set(r.reactants)|set(r.products)
    if not sp<=set(SMALL): continue
    n=sum(r.reactants.values()); t=r.rate.type; d=dict(eq=r.equation,reactants=r.reactants,products=r.products)
    tb=r.third_body; k=1e-3**(n-1)      # kmol -> mol for the bimolecular concentrations
    if t=='Arrhenius':
        a=arr(r.rate)
        if tb is not None: d['third']={k_:v for k_,v in tb.efficiencies.items() if k_ in SMALL}; d['default']=tb.default_efficiency; a[0]*=1e-3**n
        else: a[0]*=k
        d['k']=a
    else:
        lo,hi=arr(r.rate.low_rate),arr(r.rate.high_rate); lo[0]*=1e-3**n; hi[0]*=k
        d.update(k=hi,low=lo,third={k_:v for k_,v in tb.efficiencies.items() if k_ in SMALL},default=tb.default_efficiency)
        if isinstance(r.rate,ct.TroeRate): d['troe']=list(r.rate.falloff_coeffs)
        elif not isinstance(r.rate,ct.LindemannRate): raise SystemExit(type(r.rate))
    out.append(d)
Path('data/kinetics.json').write_text(json.dumps(dict(source='GRI-Mech 3.0 via Cantera gri30.yaml; subset by tools/extract_kinetics.py',species=SMALL,reactions=out)))
print(len(out)); print([d['eq'] for d in out][:12]); print([ (d['eq'],d['k']) for d in out if 'low' in d][:4])
