import sys, csv, math
def load(p):
    rows = [r for r in csv.reader(open(p)) if r and not r[0].startswith('#')]
    return rows[0], rows[1:]
ha, a = load(sys.argv[1]); hb, b = load(sys.argv[2])
n = min(len(a), len(b)); nc = min(len(ha), len(hb), 11)
first = None; worst = [0.0] * nc; at = {}
marks = [100, 150, 200, 250, 300]
for i in range(n):
    for c in range(1, nc):
        try: x, y = float(a[i][c]), float(b[i][c])
        except ValueError: continue
        if math.isnan(x) or math.isnan(y) or x == y: continue
        d = abs(x - y) / max(abs(x), abs(y))
        if first is None: first = (a[i][0], ha[c], '%.2e' % d)
        worst[c] = max(worst[c], d)
    if i in marks: at[i] = max(worst)
print(sys.argv[1].split('/')[-2], 'against', sys.argv[2].split('/')[-2], ':', n, 'common rows; first difference', first)
print('  largest so far by row:', ' '.join(f'{a[i][0][:7]}:{v:.1e}' for i, v in at.items()))
print('  largest per column:', ' '.join(f'{ha[c][:10]}={worst[c]:.1e}' for c in range(1, nc)))
