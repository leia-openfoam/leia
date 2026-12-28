#!/usr/bin/env python3
"""Error of psi for a sphere that moves with the stream, on an adapted (or uniform) mesh. usage: adapted_psi_error.py CASE N L U X0 TIME [TIME ...]
psi = (r^2 - R^2)/(2R) about (X0 + U t, L/2, L/2), R = 1 mm. Reads the reconstructed time or the processor folders. Per cell size and per distance to
the walls and to the interface: rms and largest error in units of the fine cell size; then the places of the largest errors."""
import sys, os, re, glob, numpy as np
from multiprocessing import Pool
case, N, L, U, X0 = sys.argv[1], int(sys.argv[2]), *map(float, sys.argv[3:6]); h = L / N; R = 1e-3
num = lambda p: sorted((x for x in os.listdir(p) if re.match(r"^[0-9.e-]+$", x)), key=float)
def body(f):
    b = open(f).read(); b = b[b.index("}") + 1:]; i = b.index("\n(") + 2; return b[i:b.rindex("\n)")]
def mesh(root, t):
    d = next(f"{root}/{x}/polyMesh" for x in [y for y in num(root)[::-1] if float(y) <= float(t) + 1e-12] + ["constant"] if os.path.exists(f"{root}/{x}/polyMesh/faces"))
    dp = d if os.path.exists(d + "/points") else f"{root}/constant/polyMesh"
    P = np.array(body(dp + "/points").replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
    F = body(d + "/faces").split("\n"); F = [x for x in F if x]
    n = np.array([int(x[:x.index("(")]) for x in F]); idx = np.array(" ".join(x[x.index("(") + 1:-1] for x in F).split(), int)
    own = np.array(body(d + "/owner").split(), int); nei = np.array(body(d + "/neighbour").split(), int); nc = max(own.max(), nei.max()) + 1
    lo = np.full((nc, 3), 1e9); hi = -lo; fo = np.repeat(np.arange(len(n)), n)
    for cells, m in ((own[fo], slice(None)), (nei[fo[fo < len(nei)]], fo < len(nei))):
        for a in range(3): np.minimum.at(lo[:, a], cells, P[idx[m], a]); np.maximum.at(hi[:, a], cells, P[idx[m], a])
    return (lo + hi) / 2, (hi - lo)[:, 0]
def field(f):
    b = open(f).read(); i = b.index("internalField"); t = b[i:b.index("boundaryField", i)]; return np.array(t[t.index("(\n") + 2:t.rindex("\n)")].split(), float)
def one(a): root, t = a; C, s = mesh(root, t); return C, s, field(f"{root}/{t}/psi")
if __name__ == "__main__":
    procs = sorted(glob.glob(case + "/processor[0-9]*")); roots = procs if len(procs) > 1 else [case]
    times = [x for x in num(roots[0]) if float(x) > 0]
    with Pool(8) as p:
        for T in sys.argv[6:]:
            t = min(times, key=lambda x: abs(float(x) - float(T))); q = p.map(one, [(r, t) for r in roots]); C = np.vstack([a[0] for a in q]); s = np.concatenate([a[1] for a in q]); v = np.concatenate([a[2] for a in q])
            r = C - [X0 + U * float(t), L / 2, L / 2]; e = (v - ((r**2).sum(1) - R * R) / (2 * R)) / h; d = np.abs(np.sqrt((r**2).sum(1)) - R) / h; w = np.minimum(C, L - C).min(1) / h; print("t = %.2f ms, %d cells" % (1e3 * float(t), len(v)))
            for nm, m in (("band 3 h of the interface", d < 3), ("band 3 to 12 h", (d >= 3) & (d < 12)), ("wall cells", w < 1.01 * s / h), ("outflow, 6 h", C[:, 0] > L - 6 * h), ("inflow, 6 h", C[:, 0] < 6 * h), ("cells of size 1", s < 1.5 * h), ("size 2", (s > 1.5 * h) & (s < 3 * h)), ("size 4", s > 3 * h)):
                if m.any(): print("   %-28s %8d  rms %.2e  max %.2e" % (nm, m.sum(), np.sqrt((e[m]**2).mean()), np.abs(e[m]).max()))
            k = np.argsort(-np.abs(e))[:4]; print("   largest at (x, y, z)/h, size, error:", [tuple(np.round(C[i] / h, 1)) + (round(s[i] / h, 1), float("%.2e" % e[i])) for i in k])
