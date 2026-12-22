"""Separation point of each run in a separation.rs output: the first place downstream of the throat where the wall pressure stands more than
5% above the fully attached curve (the run at the highest pressure). Usage: python3 tools/separation_points.py FILE.json"""
import json, sys
d = json.load(open(sys.argv[1]))
cold = "npr" in d[0]
kx, kp, ka = ("x_over_xt", "p_over_p0", "npr") if cold else ("area_ratio", "p_over_pc", "pc_psia")
full = max(d, key=lambda r: r[ka])
start = min(range(len(full[kx])), key=lambda i: abs(full[kx][i] - 1)) if cold else full[kx].index(min(full[kx]))
for r in d:
    s = next((i for i in range(start + 1, len(r[kx])) if r[kp][i] > 1.05 * full[kp][i]), None)
    # Interpolate the 5% crossing between planes.
    if s is None: print(f"{ka} {r[ka]:.3f}: attached"); continue
    f = lambda i: r[kp][i] / full[kp][i] - 1.05
    t = -f(s - 1) / (f(s) - f(s - 1)); x = r[kx][s - 1] + t * (r[kx][s] - r[kx][s - 1]); p = full[kp][s - 1] + t * (full[kp][s] - full[kp][s - 1])
    print(f"{ka} {r[ka]:.3f}: separates at {'x/xt' if cold else 'area ratio'} {x:.3f}, wall pressure there {p:.4f} of chamber")
