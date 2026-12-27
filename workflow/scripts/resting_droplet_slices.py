#!/usr/bin/env python3
"""Slices of psi, alpha.water and U of every written time of a resting droplet, for resting_droplet_gif.py (STATUS 11.49 item 116).

usage: resting_droplet_slices.py CASE_DIR OUT.npz [--layer K] [--axis A] [--jobs J]
Uniform hexahedral mesh of N^3 cells, reconstructed ascii fields. The layer is counted from the centre in cells (K = -6.5: the cell centres 6.5 h below).
"""
import argparse, os, re
from multiprocessing import Pool
import numpy as np
a = argparse.ArgumentParser(); a.add_argument("case"); a.add_argument("out"); a.add_argument("--layer", type=float, default=-6.5); a.add_argument("--axis", type=int, default=2); a.add_argument("--jobs", type=int, default=6); a = a.parse_args()
def cells(path, vec=False):
    b = open(path, "rb").read(); i = b.index(b"internalField"); j = b.index(b"(", i); n = int(b[i:j].split()[-1]); k = b.index(b"\n)", j); b = b[j + 1:k]
    v = np.array((b.replace(b"(", b" ").replace(b")", b" ") if vec else b).split(), dtype=float); assert v.size == n * (3 if vec else 1), path
    return v.reshape(-1, 3) if vec else v
def one(t):
    d = f"{a.case}/{t}/"; psi = cells(d + "psi"); N = round(psi.size ** (1 / 3)); k = round(a.layer + N / 2 - .5); s = [slice(None)] * 3; s[2 - a.axis] = k; s = tuple(s)
    # blockMesh numbers the cells of one block with x first: index [z, y, x]
    al = cells(d + "alpha.water"); U = cells(d + "U", True); keep = [q for q in range(3) if q != a.axis]
    return float(t), psi.reshape(N, N, N)[s], al.reshape(N, N, N)[s], U.reshape(N, N, N, 3)[s][..., keep], np.linalg.norm(U, axis=1).max()
if __name__ == "__main__":
    T = sorted((t for t in os.listdir(a.case) if re.fullmatch(r"[0-9.e-]+", t) and float(t) > 0 and os.path.exists(f"{a.case}/{t}/psi")), key=float)
    with Pool(a.jobs) as p: r = p.map(one, T)
    np.savez_compressed(a.out, t=[q[0] for q in r], psi=np.array([q[1] for q in r]), alpha=np.array([q[2] for q in r], dtype=np.float32), U=np.array([q[3] for q in r]), umax=[q[4] for q in r], layer=a.layer, axis=a.axis)
    print("times", len(T), "alpha range", r[-1][2].min(), r[-1][2].max(), "umax", ["%.1e" % q[4] for q in r][-5:])
