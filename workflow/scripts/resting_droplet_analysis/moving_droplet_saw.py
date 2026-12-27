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
def one(a): p, t = a; return ad(p + "/constant/polyMesh/cellProcAddressing"), rd(f"{p}/{t}/psi"), rd(f"{p}/{t}/Uext")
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
    t, psi, U = load(float(T)); j = N // 2
    d = np.zeros_like(psi); d[2:-2] = (psi[4:] - 4 * psi[3:-1] + 6 * psi[2:-2] - 4 * psi[1:-3] + psi[:-4]) / 16 / h   # amplitude of the shortest wave in x
    dy = np.zeros_like(psi); dy[:, 2:-2] = (psi[:, 4:] - 4 * psi[:, 3:-1] + 6 * psi[:, 2:-2] - 4 * psi[:, 1:-3] + psi[:, :-4]) / 16 / h
    A = np.abs(d); m = np.unravel_index(A[30:].argmax(), A[30:].shape); m = (m[0] + 30, m[1], m[2]); front = (1.5e-3 + .05 * t + 1e-3) / h
    print(f"t = {1e3*t:.1f} ms, front at cell {front:.1f}; largest sawtooth in x (cells 30 to 79) {A[m]:.1e} at cell {m}; in y {np.abs(dy[30:]).max():.1e} at {np.unravel_index(np.abs(dy[30:]).argmax(), dy[30:].shape)} (+30)")
    ii = list(range(40, 80, 3)) + [76, 77]
    print("   cell            " + " ".join("%7d" % i for i in ii)); print("   axis            " + " ".join("%7.0e" % A[i, j, j] for i in ii)); print("   max over y, z   " + " ".join("%7.0e" % A[i].max() for i in ii)); print("   at y = z = 5    " + " ".join("%7.0e" % A[i, 5, 5] for i in ii))
    print("   Uext x - 0.05, axis " + " ".join("%7.0e" % (U[i, j, j, 0] - .05) for i in ii), flush=True)
