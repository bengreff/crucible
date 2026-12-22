"""Draw snapshots of the live solver. Usage: python3 tools/draw_live.py DIR FRAME[,FRAME...] FIELD OUT.png   (needs numpy, scipy, pillow)
FIELD: schlieren, T, mach, p, z (fuel share), air."""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage
d, frames, field, out = sys.argv[1:5]
g = np.fromfile(f"{d}/grid.bin", "<f4"); nz, nr = int(g[0]), int(g[1])
z, rw, s = g[2:3 + nz], g[3 + nz:4 + 2 * nz], g[4 + 2 * nz:]
W = 1500; L = z[-1] - z[0]; R = rw.max(); px = L / (W - 60); H = int(2 * R / px) + 60
x = z[0] + (np.arange(W) - 29.5) * px; y = (H / 2 - 0.5 - np.arange(H)) * px
r = np.interp(x, z, rw, left=np.nan, right=np.nan)
fi = np.interp(x, 0.5 * (z[1:] + z[:-1]), np.arange(nz)); q = np.abs(y)[:, None] / r[None]
fj = np.interp(np.nan_to_num(q, nan=2), 0.5 * (s[1:] + s[:-1]), np.arange(nr)); inside = q <= 1
rows = []
for f in frames.split(","):
    c = np.fromfile(f"{d}/{int(f):04}.bin", "<f4").reshape(nz, nr, 12)
    v = {"schlieren": c[..., 0], "T": c[..., 8], "mach": np.hypot(c[..., 1], c[..., 2]) / c[..., 9], "p": np.log10(c[..., 3]), "z": c[..., 5], "air": c[..., 6]}[field]
    if field == "schlieren": v = np.log(v)
    im = ndimage.map_coordinates(v, [np.broadcast_to(fi, q.shape), fj], order=1, mode="nearest")
    if field == "schlieren":
        k = np.hypot(np.gradient(im, axis=1), np.gradient(im, axis=0)); k[~inside] = 0
        k = ndimage.binary_erosion(inside, iterations=2) * k
        m = 1 - np.exp(-k / (np.percentile(k[inside], 85) + 1e-12)); lo = np.array([4, 12, 28]); mid = np.array([52, 110, 165]); hi = np.array([255, 255, 255])
        rgb = np.where(m[..., None] < .6, lo + (mid - lo) * (m[..., None] / .6), mid + (hi - mid) * ((m[..., None] - .6) / .4))
    else:
        a, b = np.nanpercentile(im[inside], [0.5, 99.5]); m = np.clip((im - a) / (b - a + 1e-30), 0, 1)
        P = np.array([[0, 0, 4], [31, 12, 72], [81, 18, 124], [131, 38, 129], [183, 55, 121], [230, 82, 99], [250, 136, 66], [252, 196, 77], [252, 254, 164]], float)
        rgb = np.stack([np.interp(m * 8, range(9), P[:, k]) for k in range(3)], -1); print(field, "from", a, "to", b)
    rgb[~inside] = [3, 4, 12]
    wall = ndimage.binary_dilation(inside, iterations=9) & ~inside & (x > z[0] - 9 * px)[None] & (x < z[-1])[None]; rgb[wall] = [44, 48, 58]
    rows.append(rgb.astype(np.uint8))
Image.fromarray(np.vstack(rows)).save(out)
