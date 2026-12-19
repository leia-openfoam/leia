#!/usr/bin/env python3
"""Multiply psi by a factor that changes |grad psi| off the zero set only (2026-12-19, STATUS 11.49 item 44).

    psi' = psi * exp(b_in P2(cos t))            where psi < 0 (inside),
    psi' = psi * exp(c + b_out P2(cos t))       where psi > 0 (outside),

cos t = (x - x0)/|x - x0| about the axis (1 0 0) through the centre x0. The zero set does not move, so the exact
curvature and the volume fraction stay those of the unmodified state. On the zero set ln|grad psi| changes by
b P2(cos t) per side (the angular variation that the coupled droplet shows, item 40) and by c on the outside
(a jump of ln|grad psi| across the zero set, J = c, without angular variation).

Usage: modify_psi_gradient_variation.py <psi file> <C file> --centre x y z --b-in B --b-out B --c C
<C file> is the cell-centre field written by `postProcess -func writeCellCentres` (ascii). The psi file is
rewritten in place (ascii, internal field only; the boundary entries are kept as they are).
"""
import argparse
import numpy as np


def split_internal(txt):
    i = txt.index("internalField")
    s = txt.index("(", txt.index("List<", i)) + 1
    e = txt.index("\n)\n", s)
    return s, e


ap = argparse.ArgumentParser()
ap.add_argument("psi"); ap.add_argument("C")
ap.add_argument("--centre", nargs=3, type=float, required=True)
ap.add_argument("--b-in", type=float, default=0.0)
ap.add_argument("--b-out", type=float, default=0.0)
ap.add_argument("--c", type=float, default=0.0)
a = ap.parse_args()

txt = open(a.psi).read()
s, e = split_internal(txt)
psi = np.array(txt[s:e].split(), dtype=float)
ctxt = open(a.C).read()
cs, ce = split_internal(ctxt)
C = np.array(ctxt[cs:ce].replace("(", " ").replace(")", " ").split(), dtype=float).reshape(-1, 3)
assert C.shape[0] == psi.size, (C.shape, psi.size)
d = C - np.array(a.centre)
r = np.linalg.norm(d, axis=1)
ct = d[:, 0]/np.maximum(r, 1e-300)
P2 = 0.5*(3*ct**2 - 1)
f = np.where(psi < 0, np.exp(a.b_in*P2), np.exp(a.c + a.b_out*P2))
new = psi*f
body = "\n" + "\n".join(f"{v:.17g}" for v in new)
open(a.psi, "w").write(txt[:s] + body + txt[e:])
print(f"modified {psi.size} values: b_in {a.b_in} b_out {a.b_out} c {a.c}; "
      f"sign changes {int(np.sum(np.sign(new) != np.sign(psi)))}")
