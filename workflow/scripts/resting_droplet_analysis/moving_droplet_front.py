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
    t, psi, U = load(float(T)); X, Y, Z = np.meshgrid(g, g, g, indexing="ij"); c = np.array([1.5e-3 + .05 * t, L / 2, L / 2]); D = np.stack([X - c[0], Y - c[1], Z - c[2]], -1); r = np.linalg.norm(D, axis=-1)
    er = (psi - (r**2 - R**2) / (2 * R)) / h; b = np.abs(r - R) < 3 * h; A = np.stack([np.ones(b.sum()), *(D[b].T / h), (r[b] / h)**2, (D[b][:, 0] / h)**2], 1); q = np.linalg.lstsq(A, er[b], rcond=None)[0]
    A_ = np.stack([np.ones(er.size), *(D.reshape(-1, 3).T / h), (r.ravel() / h)**2, (D[..., 0].ravel() / h)**2], 1); e2 = er - (A_ @ q).reshape(er.shape)
    print(f"t = {1e3*t:.2f} ms: quadratic part of the psi error in the band: const {q[0]:.2e} x {q[1]:.2e} y {q[2]:.1e} z {q[3]:.1e} r2 {q[4]:.2e} x2 {q[5]:.2e}; rest rms {np.sqrt((e2[b]**2).mean()):.2e}")
    mu = D[..., 0] / np.maximum(r, 1e-12); vr = ((U - U0) * D).sum(-1) / np.maximum(r, 1e-12)
    for lo in np.arange(-1, 1, .25):
        k = b & (mu >= lo) & (mu < lo + .25); w = np.abs(r - R) < 1 * h; k2 = k & w
        print("   cos %5.2f to %5.2f: rest of psi %.1e (near interface %.1e)  error velocity rms %.1e max %.1e  radial mean %+.1e" % (lo, lo + .25, np.sqrt((e2[k]**2).mean()), np.sqrt((e2[k2]**2).mean()), np.sqrt((((U - U0)[k]**2).sum(-1)).mean()), np.linalg.norm((U - U0)[k], axis=-1).max(), vr[k2].mean()))
    j = N // 2; i0 = int(c[0] / h); print("   axis cells ahead, x/h : " + " ".join("%7.1f" % ((g[i] - c[0]) / h) for i in range(i0 + 9, i0 + 20))); print("      rest of psi/h      : " + " ".join("%7.0e" % e2[i, j, j] for i in range(i0 + 9, i0 + 20))); print("      Ux error           : " + " ".join("%7.0e" % (U[i, j, j, 0] - .05) for i in range(i0 + 9, i0 + 20)), flush=True)
