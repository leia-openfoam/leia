#!/usr/bin/env python3
"""Mirror symmetry of the fields of a droplet at rest in the centre of a uniform cube. usage: mirror.py CASE N L TIME
For each field: rms of the part that is odd under the mirror of each axis (even for the normal component), in the cells |r - R| < 3h; the mean velocity of the droplet."""
import sys, os, re, numpy as np
case, N, L, T = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; h = L / N; R = 1e-3
def rd(f):
    b = open(f).read(); i = b.index("internalField"); t = b[i:b.index("boundaryField", i)]; k = 3 if "vector" in t[:80] else 1; s = t[t.index("(\n") + 2:t.rindex(")")]
    a = np.array(s.replace("(", " ").replace(")", " ").split(), float); return a.reshape((N, N, N, 3)).transpose(2, 1, 0, 3) if k == 3 else a.reshape(N, N, N).transpose(2, 1, 0)
t = min((x for x in os.listdir(case) if re.match(r"^[0-9.]+$", x) and float(x) > 0), key=lambda x: abs(float(x) - float(T)))
g = (np.arange(N) + .5 - N / 2); X, Y, Z = np.meshgrid(g, g, g, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2); b = np.abs(r - R / h) < 3
print("time", t)
al = rd(f"{case}/{t}/alpha.water"); U = rd(f"{case}/{t}/U"); print("mean velocity of the droplet", (U * al[..., None]).sum((0, 1, 2)) / al.sum(), " outside", (U * (1 - al)[..., None]).sum((0, 1, 2)) / (1 - al).sum())
for f in ("alpha.water", "psi", "kappa", "p_rgh"):
    if not os.path.exists(f"{case}/{t}/{f}"): continue
    a = rd(f"{case}/{t}/{f}"); c = b & (a != 0); o = [np.sqrt(((a - np.flip(a, d))[c]**2).mean()) / 2 for d in range(3)]; print("%-12s odd part x %.2e y %.2e z %.2e  (rms of the field %.2e)" % (f, *o, np.sqrt((a[c]**2).mean())), " centroid of alpha:" if f == "alpha.water" else "", [float("%.2e" % ((q * a).sum() / a.sum())) for q in (X, Y, Z)] if f == "alpha.water" else "")
    if f in ("kappa", "alpha.water", "psi"):
        q = np.abs(a - np.flip(a, 0)) * c; i = np.argsort(-q.ravel())[:6]; print("      largest differences in x-mirror at", [tuple(int(v) for v in np.unravel_index(k, q.shape)) + (float("%.1e" % q.ravel()[k]),) for k in i])
