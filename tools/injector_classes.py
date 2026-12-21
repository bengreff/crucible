"""Combustion efficiency by injector class from data/calibration/injector_cstar_efficiency.csv: every source weighs the same, however many
points it has. Prints the weighted 10th, 50th and 90th percentiles. Usage: python3 tools/injector_classes.py"""
import csv,re
R=[r for r in csv.DictReader(open('data/calibration/injector_cstar_efficiency.csv'))]
C={'gas_liquid':lambda r:'coax' in r['injector'] and r['propellant'].startswith('LOX/H2'),
   'lox_hydrocarbon':lambda r:any(k in r['propellant'] for k in('RP-1','LCH4','LNG','JP-10')),
   'storable':lambda r:any(k in r['propellant'] for k in('N2O4','MON'))}
def v(r):
    m=re.match(r'^[~>]?([\d.]+)',r['cstar_eff'] or ''); return min(float(m[1]),100.) if m and float(m[1])>50 else None
for n,f in C.items():
    p=[(v(r),re.search(r'\d{11}',r['source'])[0]) for r in R if f(r) and v(r)]; S={s for _,s in p}
    w=sorted((a,1/len(S)/sum(1 for q in p if q[1]==s)) for a,s in p); out=[]
    for q in(.1,.5,.9):
        c=0
        for i,(a,x) in enumerate(w):
            if c+x/2>=q or i==len(w)-1:
                if i==0: out.append(a)
                else: a0,c0=w[i-1][0],prev; out.append(a0+(a-a0)*min(1,(q-c0)/(c+x/2-c0)))
                break
            prev=c+x/2; c+=x
    print(f"{n}: {len(p)} points, {len(S)} sources, 10% {out[0]:.1f}  50% {out[1]:.1f}  90% {out[2]:.1f}")
