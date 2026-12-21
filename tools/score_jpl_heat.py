"""Score heat-flux predictions against docs/validation/heat_flux_jpl/measured.csv. Usage: python3 tools/score_jpl_heat.py FILE..."""
import csv,sys,math
m={float(r['z_over_L']):float(r['q_W_m2']) for r in csv.DictReader(l for l in open('docs/validation/heat_flux_jpl/measured.csv') if l[0]!='#')}
for f in sys.argv[1:]:
    rows=list(csv.DictReader(l for l in open(f) if l[0]!='#')); print(f)
    for c in list(rows[0])[1:]:
        e=[float(r[c])/m[float(r['z_over_L'])]-1 for r in rows if float(r['z_over_L']) in m]
        print(f"  {c[2:-5]:24} mean {100*sum(e)/len(e):+6.1f}%  rms {100*math.sqrt(sum(x*x for x in e)/len(e)):5.1f}%  worst {100*max(e,key=abs):+6.1f}%")
    if len(sys.argv)==2:
        c=list(rows[0])[1]; print('  z/L  measured  central (MW/m2)'); [print(f"  {r['z_over_L']:5} {m[float(r['z_over_L'])]/1e6:.3f}  {float(r[c])/1e6:.3f}  {100*(float(r[c])/m[float(r['z_over_L'])]-1):+.0f}%") for r in rows if float(r['z_over_L']) in m]
