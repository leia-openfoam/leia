#!/usr/bin/env python3
"""(STATUS 11.49 item 72, 2026-12-26) Slices of alpha.water and U of a decomposed uniform 80^3 droplet case, read from the processor fields.
  python3 field_slices_extract.py <case dir> <out.npz> <t max in s>
Slice A: the x-y plane of the cell layer k = 40 (z_c = 3.0375 mm; the drop centre z = 3 mm is the face between the
layers 39 and 40). Slice B: the y-z plane of the cell layer i = 42 (x_c = 3.1875 mm, x/R = +0.1875).
Window: the cell indices 16 to 63 in both in-plane directions (0.6 mm away from every wall). Only the states of
every 20 steps are taken (the three regular write times in between are left out, so the cadence is uniform)."""
import os, sys
import numpy as np
from multiprocessing import Pool

n = 80; LO, HI = 16, 64; KA, IB = 40, 42
case, out, tmax = sys.argv[1], sys.argv[2], float(sys.argv[3])
procs = sorted([d for d in os.listdir(case) if d.startswith("processor")], key=lambda s: int(s[9:]))
DT20 = 20*7.05443e-6

def body(path):
    txt = open(path).read()
    i = txt.index("internalField")
    j = txt.index("\n", i)
    head = txt[i:j]
    if "nonuniform" not in head:
        val = head.split("uniform", 1)[1].strip().rstrip(";")
        return ("uniform", np.array(val.replace("(", " ").replace(")", " ").split(), dtype=float))
    start = txt.index("(", j) + 1
    end = txt.index("\n)\n", start)
    return ("list", np.array(txt[start:end].replace("(", " ").replace(")", " ").split(), dtype=float))

def labels(path):
    txt = open(path).read()
    i = txt.index("\n(\n") + 3
    return np.array(txt[i:txt.index("\n)\n", i)].split(), dtype=np.int64)

ADDR = [labels(os.path.join(case, p, "constant/polyMesh/cellProcAddressing")) for p in procs]

def one(t):
    al = np.zeros(n**3); U = np.zeros((n**3, 3))
    for p, addr in zip(procs, ADDR):
        kind, a = body(os.path.join(case, p, t, "alpha.water"))
        al[addr] = a[0] if kind == "uniform" else a
        kind, u = body(os.path.join(case, p, t, "U"))
        U[addr] = u if kind == "uniform" else u.reshape(-1, 3)
    al = al.reshape(n, n, n); U = U.reshape(n, n, n, 3)          # (z, y, x)
    mag = np.sqrt((U**2).sum(-1))
    c = np.unravel_index(mag.argmax(), mag.shape)
    return (float(t),
            al[KA, LO:HI, LO:HI].astype(np.float32), U[KA, LO:HI, LO:HI, :].astype(np.float32),
            al[LO:HI, LO:HI, IB].astype(np.float32), U[LO:HI, LO:HI, IB, :].astype(np.float32),
            float(mag.max()), np.array(c), float(al[c]))

times = sorted([d for d in os.listdir(os.path.join(case, procs[0])) if d.replace(".", "").isdigit()], key=float)
keep = [t for t in times if float(t) <= tmax and abs(float(t)/DT20 - round(float(t)/DT20)) < 1e-3
        and os.path.exists(os.path.join(case, procs[0], t, "U"))]
with Pool(8) as pool:
    res = pool.map(one, keep)
np.savez_compressed(out, t=np.array([r[0] for r in res]),
                    alphaA=np.stack([r[1] for r in res]), UA=np.stack([r[2] for r in res]),
                    alphaB=np.stack([r[3] for r in res]), UB=np.stack([r[4] for r in res]),
                    umaxGlobal=np.array([r[5] for r in res]), umaxCell=np.stack([r[6] for r in res]),
                    umaxAlpha=np.array([r[7] for r in res]), lo=LO, hi=HI, kA=KA, iB=IB, n=n, h=0.006/n)
print("frames", len(res), "t", res[0][0], "to", res[-1][0], "->", out)
