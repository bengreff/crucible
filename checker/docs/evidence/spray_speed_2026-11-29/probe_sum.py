#!/usr/bin/env python3
"""Sums SPRAYPROBE lines (the print-only probe, probe.patch) over base steps and prints the shares.
Usage: probe_sum.py run.log [first_step [last_step]]. Run on backhouse (no number crunching on the Mac)."""
import sys

BIND = ["end", "drag", "mass", "thermal", "cell", "eddy", "retaken", "unmatched"]
STATE = ["condensing", "below saturation", "boiling"]
DIA = ["<0.3", "0.3-1", "1-3", "3-10", "10-30", "30-100", ">100"]
ZB = ["<2", "2-7", "7-20", "20-50", ">50"]
HIST = ["1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", "65-128", "129-256", ">256"]


def parse(line):
    w = line.split()[1:]
    out, i = {}, 0
    while i < len(w):
        key = w[i]
        vals = []
        i += 1
        while i < len(w):
            try:
                vals.append(float(w[i]))
                i += 1
            except ValueError:
                break
        out[key] = vals
    return out


lines = [parse(l) for l in open(sys.argv[1]) if l.startswith("SPRAYPROBE")]
a = int(sys.argv[2]) if len(sys.argv) > 2 else 0
b = int(sys.argv[3]) if len(sys.argv) > 3 else len(lines)
lines = lines[a:b]
n = len(lines)
tot = {}
for d in lines:
    for k, v in d.items():
        if k in ("t", "dt", "parcels"):
            continue
        tot[k] = [x + y for x, y in zip(tot.get(k, [0] * len(v)), v)]
moved = tot["moved"][0]
sub = [[0] * 8 for _ in range(3)]
for s in range(3):
    sub[s] = tot["state%d" % s]
allsub = sum(sum(s) for s in sub)
print(f"base steps {n} (t {lines[0]['t'][0]:.6e} to {lines[-1]['t'][0]:.6e} s), parcels moved {moved:.0f} "
      f"({moved / n:.0f} a step), sub-steps {allsub:.0f} ({allsub / moved:.3f} a parcel), retakes {tot['retakes'][0]:.0f}")
print("sub-steps by binding limit:", ", ".join(f"{BIND[j]} {sum(sub[s][j] for s in range(3)):.0f} "
                                              f"({100 * sum(sub[s][j] for s in range(3)) / allsub:.1f}%)" for j in range(8)))
for s in range(3):
    t = sum(sub[s])
    if t:
        print(f"  {STATE[s]}: {t:.0f} ({100 * t / allsub:.1f}%):", ", ".join(f"{BIND[j]} {sub[s][j]:.0f}" for j in range(8) if sub[s][j]))
print("parcels by sub-steps in one move:", ", ".join(f"{HIST[j]}: {v:.0f} ({100 * v / moved:.1f}%)" for j, v in enumerate(tot["hist"])))
print("by start diameter [um]: parcels, sub-steps, a parcel, share of sub-steps")
for j in range(7):
    p, s = tot["diapar"][j], tot["diasub"][j]
    print(f"  {DIA[j]:>7}: {p:8.0f} {s:9.0f} {s / p if p else 0:8.2f} {100 * s / allsub:6.1f}%")
print("by start z [mm]: parcels, sub-steps, a parcel")
for j in range(5):
    p, s = tot["zpar"][j], tot["zsub"][j]
    print(f"  {ZB[j]:>6}: {p:8.0f} {s:9.0f} {s / p if p else 0:8.2f}")
calls, ctime = tot["calls"], tot["ctime"]
names = ["applyLoads", "stage 1", "stage 2", "exchangeDt"]
rt = sum(ctime)
print(f"rates() calls {sum(calls):.0f} ({sum(calls) / moved:.2f} a parcel), wall {rt:.3f} s:",
      ", ".join(f"{names[j]} {calls[j]:.0f} in {ctime[j]:.3f} s ({1e6 * ctime[j] / calls[j] if calls[j] else 0:.2f} us each)" for j in range(4)))
inner = tot["inner"]
iname = ["Medium::transport", "two Medium::properties", "film integrals", "B_T solves"]
print("inside rates():", ", ".join(f"{iname[j]} {inner[j]:.3f} s ({100 * inner[j] / rt:.1f}%)" for j in range(4)),
      f", the rest {rt - sum(inner):.3f} s ({100 * (rt - sum(inner)) / rt:.1f}%)")
ph = tot["phase"]
pname = ["snapshot and locate", "moved list", "gatherGas", "applyLoads", "parcel loop", "merge", "Flow::exchange", "release"]
spray = sum(ph) + tot["exdt"][0]
cycle = sum(d["cycle"][0] for d in lines[1:])  # the first cycle has no start
cyc_spray = spray - (sum(lines[0]["phase"]) + lines[0]["exdt"][0])
print(f"wall over the steps: spray {spray:.3f} s ({spray / n:.3f} s a step), moveParcel {tot['move'][0]:.3f} s;",
      ", ".join(f"{pname[j]} {ph[j]:.4f}" for j in range(8)), f", exchangeDt {tot['exdt'][0]:.4f}")
if n > 1:
    print(f"cycles 2..{n}: {cycle:.3f} s ({cycle / (n - 1):.3f} s a base step); the spray's share {100 * cyc_spray / cycle:.1f}% "
          f"(exchangeDt included; the run's own share line leaves it out)")
if "stiff" in tot:
    print(f"sub-steps past the old thermal limit in one step (the exponential or implicit form): {tot['stiff'][0]:.0f} "
          f"({100 * tot['stiff'][0] / allsub:.1f}%)")
