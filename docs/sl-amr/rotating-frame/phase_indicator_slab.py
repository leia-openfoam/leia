#!/usr/bin/env python3
"""phase_indicator_slab.py OUT: the volume fractions of the solver on a sheet between two planes (STATUS 11.49 item 173).

Reads the fields that phase_indicator_slab.sh wrote (OUT/alpha/d<k>_<profile>_w<w>_b<b>.alpha and .csv) and compares
them with the exact volume fractions of the sheet, cell by cell, in the cells that are 3 cells or more from the walls.
E  = sum|alpha - alpha_exact| / sum(alpha_exact)      dV = (sum(alpha) - sum(alpha_exact)) / sum(alpha_exact)
The mesh frame: cell (i, j, k) of blockMesh has the label i + N (j + N k) and the centre (i + 1/2, j + 1/2, k + 1/2) h;
the sheet has the normal n and the mid-plane through (N/2, N/2, N/2) h + b h n (the driver turns the mesh, not the sheet).
The rows 'numpy' repeat the solver's plane (offset: the mean of the cell and its 6 face neighbours, slope: central differences)
on the exact psi. The rows 'anchored' are an instrument in numpy, not the solver: one plane for each band cell through the
cell value with the central-difference slope, same band."""
import numpy as np, sys, re, glob, os
def cut(q, a, b, c):                                    # share of the unit cube with q + a x + b y + c z < 0 (thin_slab_fit.py)
    mm = np.stack([abs(a), abs(b), abs(c)]) + 1e-14; L = mm.sum(0); e = L/2 - q; mm = np.maximum(mm, 1e-6*L); L = mm.sum(0); ee = np.clip(e, 0, L); s = 0
    for k in range(8):
        g = ee.copy(); n = 0
        for j in range(3):
            if k >> j & 1: g = g - mm[j]; n += 1
        s = s + (-1)**n*np.where(g > 0, g, 0)**3
    return np.clip(s/(6*mm[0]*mm[1]*mm[2]), 0, 1)
# self-check of cut: a plane along the mesh, and oblique planes against 40^3 sub-points
# (a normal along one mesh direction divides by two regularised components and has a round-off of 1e-4: the script uses the closed form there)
rng = np.random.default_rng(1); m = 40; sub = (np.arange(m) + .5)/m - .5; Z = np.stack(np.meshgrid(sub, sub, sub, indexing="ij"), -1).reshape(-1, 3)
for _ in range(20):
    n = rng.normal(size=3); n /= np.linalg.norm(n); q0 = rng.uniform(-.8, .8)
    assert abs(float(cut(np.array([q0]), *[np.array([v]) for v in n])[0]) - (q0 + Z@n < 0).mean()) < 5e-3
def read_alpha(f):
    t = open(f).read(); h = t[t.index("internalField"):]
    u = re.match(r"internalField\s+uniform\s+(\S+);", h)
    if u: return float(u.group(1))
    c = re.match(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(", h); return np.array(h[c.end():h.index(")", c.end())].split(), float)
OUT = sys.argv[1]; DIRS = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 2, 3)]; W = ("0.5", "1", "1.5", "2", "3", "4", "6")
PROTO = {"parabola": (.9439, .6838, .1990, .0983, .0332, .0120, .0000), "distance": (.9297, .3192, .0451, .0187, .0071, .0035, .0000)}  # data/thin_slab_fit.txt, rows 'fractions'
res = {}; nfile = 0; volmax = 0
for f in sorted(glob.glob(OUT + "/alpha/*.alpha")):
    k, p, w, b = re.match(r"d(\d)_(\w+)_w([\d.]+)_b(\d)\.alpha", os.path.basename(f)).groups(); al = read_alpha(f)
    v = float(open(f[:-6] + ".csv").read().split("\n")[1].split(",")[1])
    if np.isscalar(al): N = 32 if len(sys.argv) < 3 else int(sys.argv[2]); al = np.full(N**3, al)
    N = round(al.size**(1/3)); assert N**3 == al.size; volmax = max(volmax, abs(al.sum()/N**3 - v)); nfile += 1
    n = np.array(DIRS[int(k)], float); n /= np.linalg.norm(n); a = float(w)/2; bb = (int(b) + .5)/8
    K, J, I = np.meshgrid(*[np.arange(N) + .5]*3, indexing="ij"); s = (I - N/2)*n[0] + (J - N/2)*n[1] + (K - N/2)*n[2] - bb
    A = (lambda v: np.clip(.5 - v, 0, 1)) if k == "0" else (lambda v: cut(v, n[0] + 0*v, n[1] + 0*v, n[2] + 0*v)); ae = A(s - a) - A(s + a); al = al.reshape(N, N, N)
    psi = s*s - a*a if p == "parabola" else abs(s) - a                       # the anchored plane (instrument)
    g = np.gradient(psi); sl = [g[2], g[1], g[0]]; band = np.zeros(psi.shape, bool)
    for ax in range(3):
        d = np.take(psi, range(1, N), ax)*np.take(psi, range(N - 1), ax) <= 0
        i0 = [slice(None)]*3; i1 = [slice(None)]*3; i0[ax] = slice(0, N - 1); i1[ax] = slice(1, N); band[tuple(i0)] |= d; band[tuple(i1)] |= d
    an = np.where(band, cut(psi, sl[0], sl[1], sl[2]), psi < 0)
    P = np.pad(psi, 1, mode="edge"); nb = [P[1:-1, 1:-1, :-2], P[1:-1, 1:-1, 2:], P[1:-1, :-2, 1:-1], P[1:-1, 2:, 1:-1], P[:-2, 1:-1, 1:-1], P[2:, 1:-1, 1:-1]]   # the solver's plane in numpy: the mean of 7 values
    mp = np.where(band, cut((psi + sum(nb))/7, (nb[1] - nb[0])/2, (nb[3] - nb[2])/2, (nb[5] - nb[4])/2), psi < 0)
    c = (slice(3, N - 3),)*3; e = ae[c].sum()
    res.setdefault((p, w), []).append((int(k), abs(al[c] - ae[c]).sum()/e, (al[c].sum() - e)/e, abs(an[c] - ae[c]).sum()/e, (an[c].sum() - e)/e, abs(mp[c] - ae[c]).sum()/e, abs(mp[c] - al[c]).max()))
print(f"{nfile} fields, N = {N}; largest difference between sum(alpha)/N^3 of a field and VOL_ALPHA_0 of its CSV: {volmax:.1e}")
pr = lambda v: " ".join(f"{x:8.4f}" for x in v)
print("thickness w (cells)                  " + " ".join(f"{float(w):8.1f}" for w in W))
for p in ("parabola", "distance"):
    r = {w: np.array(res[(p, w)]) for w in W}
    print(f"{p:9s} solver   E               {pr([r[w][:, 1].mean() for w in W])}")
    print(f"{'':9s} numpy    E (mean plane) {pr([r[w][:, 5].mean() for w in W])}")
    print(f"{'':9s} largest |alpha - numpy| {" ".join(f"{r[w][:, 6].max():8.1e}" for w in W)}")
    for k in range(4): print(f"{'':9s}   the same, n = {str(DIRS[k]):9s}{' '.join(f'{r[w][r[w][:, 0] == k, 6].max():8.1e}' for w in W)}")
    print(f"{'':9s} item 170 E (ball 2.5)   {pr(PROTO[p])}")
    print(f"{'':9s} solver   dV              {pr([r[w][:, 2].mean() for w in W])}")
    for k in range(4): print(f"{'':9s} solver   E, n = {str(DIRS[k]):10s}{pr([r[w][r[w][:, 0] == k, 1].mean() for w in W])}")
    for k in range(4): print(f"{'':9s}   E, 2 digits, {str(DIRS[k]):9s}  {' '.join(f'{r[w][r[w][:, 0] == k, 1].mean():8.1e}' for w in W)}")
    print(f"{'':9s} anchored E (instrument) {pr([r[w][:, 3].mean() for w in W])}")
    print(f"{'':9s} anchored dV             {pr([r[w][:, 4].mean() for w in W])}")
