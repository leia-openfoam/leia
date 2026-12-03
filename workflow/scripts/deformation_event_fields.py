#!/usr/bin/env python3
"""Fields of an adapted kinematic run at the steps where the band finds seed cells below the finest level.

Usage:
  deformation_event_fields.py <adapted case> <uniform case> --base-h <h of level 0> [--max-level 2]

Both cases are RECONSTRUCTED at the times to examine (time directories with psi, C and, for the
adapted case, polyMesh/cellLevel, owner and neighbour), e.g. by
  reconstructParMesh -time <a>:<b> -withZero; reconstructPar -time <a>:<b>;
  postProcess -func writeCellCentres -time <a>:<b>
For every time of the adapted case (newest last) the script lists the seed cells below the finest
level (a sign change of psi across an internal face, the cell level below --max-level), their
centres, levels and psi, and the psi of the uniform case in the cell that contains each centre
(the nearest centre of the uniform mesh at the time closest to it), plus the smallest psi of the
uniform case in a box of one coarse cell around it. A negative uniform psi where the adapted
cells are positive at the step before the event means a part of the interface that the adapted
mesh lost (the sheet-thinner-than-a-cell hypothesis of config/slAmr/amrDeformationGuard5B64.yaml).
"""
import argparse
import os
import re

import numpy as np


def read_list(path, dtype=float, vector=False):
    """internalField or a plain list of an ASCII OpenFOAM file."""
    txt = open(path, errors="replace").read()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", txt)
    if m:
        n, start = int(m.group(1)), m.end()
    else:
        m = re.search(r"\n(\d+)\s*\n\(", txt)
        n, start = int(m.group(1)), m.end()
    body = txt[start:]
    if vector:
        vals = re.findall(r"\(([^()]*)\)", body[: body.find("\n)")])
        return np.array([[float(x) for x in v.split()] for v in vals[:n]])
    end = body.find("\n)")
    return np.array(body[:end].split()[:n], dtype=dtype)


def times(case):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and os.path.exists(os.path.join(case, d, "psi")) and os.path.exists(os.path.join(case, d, "C")):
            out.append((t, d))
    return sorted(out)


def mesh_dir(case, d):
    p = os.path.join(case, d, "polyMesh")
    return p if os.path.exists(os.path.join(p, "owner")) else os.path.join(case, "constant", "polyMesh")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("adapted")
    ap.add_argument("uniform")
    ap.add_argument("--max-level", type=int, default=2)
    ap.add_argument("--base-h", type=float, required=True, help="the cell size of level 0")
    a = ap.parse_args()
    ut = times(a.uniform)
    ucache = {}
    for t, d in times(a.adapted):
        psi = read_list(os.path.join(a.adapted, d, "psi"))
        C = read_list(os.path.join(a.adapted, d, "C"), vector=True)
        md = mesh_dir(a.adapted, d)
        lev = read_list(os.path.join(md, "cellLevel"), dtype=int)
        own = read_list(os.path.join(md, "owner"), dtype=int)
        nei = read_list(os.path.join(md, "neighbour"), dtype=int)
        own = own[: len(nei)]
        sc = (psi[own] > 0) != (psi[nei] > 0)
        seeds = np.unique(np.concatenate([own[sc], nei[sc]]))
        coarse = seeds[lev[seeds] < a.max_level]
        print("t = %s: %d seed cells, %d below level %d; psi min %.4g" % (d, len(seeds), len(coarse), a.max_level, psi.min()))
        if not ut:
            continue
        tu, du = min(ut, key=lambda x: abs(x[0] - t))
        if du not in ucache:
            ucache[du] = (read_list(os.path.join(a.uniform, du, "psi")),
                          read_list(os.path.join(a.uniform, du, "C"), vector=True))
        upsi, uC = ucache[du]
        for c in coarse[:20]:
            dist = np.linalg.norm(uC - C[c], axis=1)
            j = int(np.argmin(dist))
            hc = a.base_h * 2.0 ** (-lev[c])          # the size of the adapted cell
            box = np.all(np.abs(uC - C[c]) <= 0.5 * hc + 1e-12, axis=1)
            print("   cell %d level %d centre (%.5f %.5f %.5f) psi %.5g | uniform t %s: psi %.5g at the nearest centre, min %.5g in the cell box (%d cells)"
                  % (c, lev[c], *C[c], psi[c], du, upsi[j], upsi[box].min() if box.any() else float("nan"), int(box.sum())))


if __name__ == "__main__":
    main()
