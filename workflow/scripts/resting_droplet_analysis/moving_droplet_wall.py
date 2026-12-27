#!/usr/bin/env python3
"""Where the error of a translating droplet starts (STATUS 11.49 item 117). Reads psi and U of every rank (ascii, uniform cube, blockMesh numbering).
usage: moving_droplet_fields.py CASE N L t1 t2 ...   prints per time: place of the largest error velocity relative to the centre in cells; the error of psi per
layer of cells in x (relative to the centre, rms over the cells with |y|,|z| < R/2) and the third difference of psi in x (zero for a quadratic)."""
import sys, glob, os, re, numpy as np
from multiprocessing import Pool
case, N, L = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); h = L / N; R = 1e-3; U0 = np.array([.05, 0, 0])
def rd(fn):
    b = open(fn).read(); i = b.index("internalField"); t = b[i:b.index("boundaryField", i)]
    k = 3 if "vector" in t[:80] else 1
    j = t.index("(") if k == 1 else t.index("(\n") ; m = int(re.findall(r"\n(\d+)\s*\n\(", t)[0]); s = t[t.index("(\n") + 2:t.rindex(")")]
    return np.array(s.replace("(", " ").replace(")", " ").split(), float).reshape(m, k)
def ad(fn): t = open(fn).read(); t = t[t.index("(\n") + 2:] if "(\n" in t else t; return np.array(t[:t.index(")")].split(), int)
procs = sorted(glob.glob(case + "/processor[0-9]*"))
def one(a): p, t = a; return ad(p + "/constant/polyMesh/cellProcAddressing"), rd(f"{p}/{t}/psi"), rd(f"{p}/{t}/U")
def load(T):
    if not os.path.exists(procs[0] + "/constant/polyMesh/cellProcAddressing") if procs else True:   # reconstructed case: one file per field
        t = min((x for x in os.listdir(case) if re.match(r"^[0-9.]+$", x)), key=lambda x: abs(float(x) - T)); p = rd(f"{case}/{t}/psi")[:, 0]; u = rd(f"{case}/{t}/" + ("Uext" if "Uext" in open(__file__).read().split("def one")[1][:200] else "U"))
        return float(t), p.reshape(N, N, N).transpose(2, 1, 0), u.reshape(N, N, N, 3).transpose(2, 1, 0, 3)
    t = min(os.listdir(procs[0]), key=lambda x: abs(float(x) - T) if re.match(r"^[0-9.e-]+$", x) else 1e9)
    psi = np.zeros(N**3); U = np.zeros((N**3, 3))
    with Pool(16) as P:
        for c, a, b in P.map(one, [(p, t) for p in procs]): psi[c] = a[:, 0]; U[c] = b
    return float(t), psi.reshape(N, N, N).transpose(2, 1, 0), U.reshape(N, N, N, 3).transpose(2, 1, 0, 3)
g = (np.arange(N) + .5) * h
for T in sys.argv[4:]:
    t, psi, U = load(float(T)); j = N // 2; X = (g - 1.5e-3 - .05 * t)
    print(f"t = {1e3*t:.2f} ms, psi error / h along x")
    for jj, kk in ((j, j), (5, 5), (15, 50)):
        ex = (X**2 + (g[jj] - L/2)**2 + (g[kk] - L/2)**2 - R**2) / (2 * R); e = (psi[:, jj, kk] - ex) / h
        print("   y,z %d %d  outflow, cells 66-79: " % (jj, kk) + " ".join("%8.1e" % v for v in e[66:])); print("            inflow, cells 0-7:    " + " ".join("%8.1e" % v for v in e[:8]))
    print("   velocity error Ux at cells 72-79: " + " ".join("%8.1e" % (v - .05) for v in U[72:, j, j, 0]), flush=True)
