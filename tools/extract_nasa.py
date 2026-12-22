"""Extract the species CRUCIBLE uses from NASA CEA's thermo.inp and trans.inp (public NASA data) into data/nasa.json.
Usage: python3 tools/extract_nasa.py checker/.venv-cea/lib/python3.14/site-packages/rocketcea [OUTPUT]"""
import json,re,sys
from pathlib import Path
src=Path(sys.argv[1]); L=src.joinpath('thermo.inp').read_text(errors='replace').splitlines()
GAS="""H H2 O O2 O3 OH H2O HO2 H2O2 C CO CO2 HCO HCHO,formaldehy CH CH2 CH3 CH4 COOH HCOOH C2H2,acetylene C2H4 C2H6
N N2 NO NO2 N2O NH NH2 NH3 HNO HCN CN NCO HNCO HNO2 He Ar""".split()
LIQ=["O2(L)","H2(L)","CH4(L)","RP-1","Jet-A(L)","N2O4(L)","CH6N2(L)","C2H8N2(L),UDMH","N2H4(L)","H2O2(L)","C2H5OH(L)","C3H8(L)",
"NH3(L)","CH3OH(L)","C2H6(L)","C2H4(L)","C3H6(L),propyle","C2H2(L),acetyle","C4H10(L),n-buta","C6H14(L),n-hexa","C7H16(L),n-hept","JP-10(L)","CH3NO2(L)","HNO3(L)","C6H5NH2(L)"]
num=lambda s: float(s.replace('D','E').replace(' ','') or 0)
def parse(name):
    hits=[i for i,l in enumerate(L) if l[:18].strip()==name or l.split(' ')[0]==name and l[:1] not in ' !-']
    if not hits: return None
    i=hits[0]; h=L[i+1]; n=int(h[:2]); el={}
    for k in range(5):
        a=h[10+8*k:12+8*k].strip(); c=h[12+8*k:18+8*k].strip()
        if a and float(c or 0): el[a.capitalize()]=el.get(a.capitalize(),0)+float(c)
    d=dict(name=name,elements=el,phase=int(h[50:52]),mw=num(h[52:65]),hf=num(h[65:80])); ref=h[3:9].strip(); d['ref']=ref; iv=[]
    if n==0:
        d['T']=float(L[i+2][:11]); return d
    for k in range(n):
        a,b,c=L[i+2+3*k:i+5+3*k]; ex=[float(x) for x in a[23:63].split()][:7]
        assert ex==[-2,-1,0,1,2,3,4],(name,ex)
        iv.append(dict(lo=float(a[:11]),hi=float(a[11:22]),a=[num(b[16*j:16*j+16]) for j in range(5)]+[num(c[0:16]),num(c[16:32])],b=[num(c[48:64]),num(c[64:80])]))
    d['dh0']=num(L[i+2][65:80]); d['intervals']=iv; return d
out=dict(source='NASA Glenn CEA2 thermo.inp and trans.inp, public domain; extracted by tools/extract_nasa.py',gas=[],reactants=[])
for g in GAS:
    d=parse(g); 
    if d is None: print('missing',g); continue
    out['gas'].append(d)
for g in LIQ:
    d=parse(g)
    if d is None: print('missing reactant',g); continue
    out['reactants'].append(d)
# transport: pure-species viscosity and conductivity fits  ln(eta)=A ln T + B/T + C/T^2 + D  (micropoise ; microW/cm K)
T=src.joinpath('trans.inp').read_text(errors='replace').splitlines(); tr={}; i=0
while i<len(T):
    m=re.match(r'^(\S+)\s+(\S+)?\s*V(\d)C(\d)',T[i])
    if m and not T[i][16:32].strip():
        nv,nc=int(m[3]),int(m[4]); v=[];c=[]
        for k in range(nv+nc):
            l=T[i+1+k]; kind=l[1]; row=dict(lo=float(l[2:11]),hi=float(l[11:20]),c=[num(l[20+15*j:35+15*j]) for j in range(4)]); (v if kind=='V' else c).append(row)
        tr[m[1]]=dict(v=v,c=c); i+=nv+nc+1
    else: i+=1
names={g['name'] for g in out['gas']}; out['transport']={k:v for k,v in tr.items() if k in names}
Path(sys.argv[2] if len(sys.argv)>2 else 'data/nasa.json').write_text(json.dumps(out))
print(len(out['gas']),'gas',[ (r['name'],r['elements'],r['hf'],r.get('T'),round(r['mw'],3)) for r in out['reactants']]); print('transport',sorted(out['transport']))
