#!/usr/bin/env python3
"""Error of the level-set field of a quadratic sphere at the last written time of a case.

    sl_psi_error.py <case> <cx> <cy> <cz> <R>

Reads <case>/<last time>/{psi,C} (ascii; C from `postProcess -func writeCellCentres
-latestTime`), compares psi with the exact quadratic profile
    psi_e(x) = (|x - c|^2 - R^2)/(2 R),
c = the centre of the sphere at that time, and writes <case>/psiError.csv with one row:

    TIME,H,N_INTERFACE,E_L1,E_L2,E_ALL_L1,E_ALL_L2,E_ALL_MAX,E_WALL_L1,E_WALL_L2

All errors are |psi - psi_e| in units of the cell size H (uniform cubic mesh).
E_L1, E_L2:      mean and root mean square over the interface cells, |r - R| < H.
E_ALL_*:         over all cells (E_ALL_MAX is for exactness tests only, not for orders).
E_WALL_*:        over the cells in the first layer at a wall of the bounding box.
"""
import os, re, sys
import numpy as np

def read_field(path):
    s = open(path).read(); b = s[s.index("internalField"):]
    m = re.search(r"nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", b); n = int(m.group(2)); body = b[m.end():]
    if m.group(1) == "vector":
        v = re.findall(r"\(([^()]*)\)", body[:body.index("\n)") + 2])[:n]
        return np.array([[float(x) for x in t.split()] for t in v])
    return np.array(body[:body.index(")")].split()[:n], dtype=float)

def main():
    case = sys.argv[1]; c = np.array([float(x) for x in sys.argv[2:5]]); R = float(sys.argv[5])
    times = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d)], key=float)
    t = times[-1]
    psi = read_field(f"{case}/{t}/psi"); C = read_field(f"{case}/{t}/C")
    # cell size: the median spacing of the distinct x coordinates (rounded: the centres of a
    # mesh with h not a power of 1/2 differ in the last digits)
    h = float(np.median(np.diff(np.unique(np.round(C[:, 0], 9)))))
    r = np.linalg.norm(C - c, axis=1)
    e = np.abs(psi - (r*r - R*R)/(2*R))/h
    lo = C.min(axis=0); hi = C.max(axis=0)
    wall = np.min(np.stack([C[:, a] - lo[a] for a in range(3)] + [hi[a] - C[:, a] for a in range(3)]), axis=0)/h
    I = np.abs(r - R) < h; W = wall < 0.5
    l1 = lambda m: float(e[m].mean()) if m.any() else float("nan")
    l2 = lambda m: float(np.sqrt((e[m]**2).mean())) if m.any() else float("nan")
    A = np.ones(len(e), bool)
    row = [float(t), h, int(I.sum()), l1(I), l2(I), l1(A), l2(A), float(e.max()), l1(W), l2(W)]
    with open(f"{case}/psiError.csv", "w") as f:
        f.write("TIME,H,N_INTERFACE,E_L1,E_L2,E_ALL_L1,E_ALL_L2,E_ALL_MAX,E_WALL_L1,E_WALL_L2\n")
        f.write(",".join(repr(x) for x in row) + "\n")
    print(open(f"{case}/psiError.csv").read().strip())

if __name__ == "__main__":
    main()
