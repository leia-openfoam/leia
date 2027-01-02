#!/usr/bin/env python3
"""Locate return sign errors on uniform and blastAMR shear meshes.

Use the case paths and verified end geometry of astra_amr.py, then
compare the same physical cell centers with the uniform counterpart.
"""
import csv
from pathlib import Path
import sys
import numpy as np
from astra_amr import data, read_list, read_scalar
from astra_measure import G


def cases(root, flow, arm, n, ranks, suffix):
    key = f"{suffix}N48" if n == 48 else suffix
    index = {32: "00000", 48: "00000", 64: "00001"}[n]
    return root/f"astra{arm}{flow}{ranks}{key}"/f"3D{flow.lower()}_{index}"


def examine(root, arm, n, ranks, suffix):
    case = cases(root, "Shear", "Amr"+arm, n, ranks, suffix)
    row = list(data(case))[-1]
    assert row["time"] == 3 and row["ranks"] == ranks and row["finest"] == n
    static = cases(root, "Shear", arm, n, 8, "Flux")
    full = G.read_scalar(static/"3"/"psi").reshape((n,n,n))
    with (root.parent/f"astra-{arm}Shear{n}r8Flux.csv").open() as stream:
        measured = list(csv.DictReader(stream))[-1]
    assert float(measured["time"]) == 3 and int(measured["steps"]) == row["steps"]
    cell, vol, val = [], [], []
    for i in range(ranks):
        p = case/f"processor{i}"
        cell.append(read_list(p/row["meshTime"]/"C", vector=True))
        vol.append(read_scalar(p/row["meshTime"]/"V", len(cell[-1])))
        val.append(read_scalar(p/"3"/"psi", len(cell[-1])))
    x, v, a = map(np.concatenate, (cell, vol, val))
    h = 1/n
    r = np.linalg.norm(x-np.array([.35,.75,.25]), axis=1)
    fine = np.isclose(v, h**3, rtol=1e-8, atol=0)
    assert np.all(fine[abs(r-.15) < h])
    same = np.full(a.shape, np.nan)
    same[fine] = full[tuple(np.floor(x[fine]*n).astype(int).T[::-1])]
    for key, bad, old in (("generated", (a<0)&(r>=.15), same<0),
                          ("lost", (a>=0)&(r<.15), same>=0)):
        assert bad.sum() == row[key]
        both = (bad&fine&old).sum()
        change = np.abs(r[bad]-.15)/h
        close = (np.minimum(x[bad],1-x[bad]) < 2*h).any(axis=1)
        print(n, arm, ranks, key, "uniform", measured[key], "adaptive", bad.sum(),
              "coarse", (bad&~fine).sum(), "alsoUniform", both,
              "nearWall", close.sum(), "beyondCell", (change>1).sum(),
              "meanDistance", f"{change.mean():.6g}" if len(change) else "-",
              "rmsDistance", f"{np.sqrt((change**2).mean()):.6g}" if len(change) else "-")


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        arm, n, ranks, suffix = raw.split(":")
        examine(Path("studies/slAmr"), arm, int(n), int(ranks), suffix)
