"""Independent reference for tests/kinetics.rs: the same reactions through Cantera's rate evaluator and SciPy's BDF integrator,
along a made-up pressure history p(x) = p0 / (1 + (x/L)^2)^2. Usage: ~/venvs/crucible/bin/python tools/kinetics_reference.py"""
import cantera as ct, numpy as np, json
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from pathlib import Path
K=json.loads(Path('data/kinetics.json').read_text())
def case(c):
    ox,fu,of,T0,p0,L=c; full=ct.Solution('gri30.yaml')
    keep=[s for s in K['species'] if 'N' not in full.species(s).composition and (fu!='H2' or 'C' not in full.species(s).composition)]
    g=ct.Solution(thermo='ideal-gas',kinetics='gas',species=[full.species(s) for s in keep],reactions=[r for r in full.reactions() if set(r.reactants)|set(r.products)<=set(keep)])
    el={'H2':dict(H=2),'CH4':dict(C=1,H=4)}[fu]; b=dict(O=2*of/31.998); mw=dict(H2=2.016,CH4=16.043)[fu]
    for e,n in el.items(): b[e]=b.get(e,0)+n/mw
    g2=ct.Solution(thermo='ideal-gas',species=[full.species(s) for s in keep]+([full.species('C')] if fu=='CH4' else []))
    g2.TPX=T0,p0,b; g2.equilibrate('TP',rtol=1e-12); g.TPX=T0,p0,{s:g2.X[g2.species_index(s)] for s in keep}
    S,H=g2.s,g2.h; W=g.molecular_weights; u0=1000.
    p=lambda x:p0/(1+(x/L)**2)**2; dp=lambda x:-4*x/L**2*p0/(1+(x/L)**2)**3
    def f(x,y):                                   # y = u, T, mass fractions
        u,T=y[0],y[1]; g.set_unnormalized_mass_fractions(y[2:]); g.TP=T,p(x); r=g.density; w=g.net_production_rates
        du=-dp(x)/(r*u); return np.r_[du,(-u*du-np.dot(w,g.partial_molar_enthalpies)/(r*u))/g.cp,w*W/(r*u)]
    s=solve_ivp(f,(0,3*L),np.r_[u0,T0,g.Y],method='BDF',rtol=1e-8,atol=np.r_[1e-6,1e-6,np.full(len(keep),1e-13)])
    g2.SP=S,p(3*L); g2.equilibrate('SP',rtol=1e-12); ue=np.sqrt(2*(H-g2.h)+u0*u0)
    return [ox,fu,of,T0,p0,L,s.y[0,-1],s.y[1,-1],ue,g2.T]
if __name__=='__main__':
    C=[(o,f,r,T,p,L) for o,f,r,T in (('O2','H2',6.,3400.),('O2','H2',4.,2900.),('O2','CH4',3.2,3400.)) for p,L in ((2e6,.01),(2e5,.01),(2e5,.2))]
    with Pool(6) as P: rows=P.map(case,C,chunksize=1)
    for r in rows: print(r)
    Path('data/reference/kinetics.csv').write_text('ox,fuel,of,t0,p0,L,u_kinetic,t_kinetic,u_equilibrium,t_equilibrium\n'+'\n'.join(','.join(map(str,r)) for r in rows)+'\n')
