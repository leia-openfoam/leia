#!/usr/bin/env python3
"""Compare the prototype with equal-volume forward samples at the exact writes.

Usage from the clone root, with the log's prefixes
  python3 docs/sl-amr/thin-gap/astra_physical.py studies 192 384
Use the field dumps of astra.cpp and the histograms of astra_volume.cpp.
"""
import math
import sys
from pathlib import Path

import numpy as np
from astra_graph import indicator


def measures(directory, n, suffix, sizes):
    plain = np.fromfile(directory/f"astra-plain-{n}-{suffix}.bin").reshape((2,n,n,n))
    proj = np.fromfile(directory/f"astra-projectFlux-{n}-d-{suffix}.bin").reshape((4,n,n,n))
    assert np.array_equal(plain[0], proj[0])
    truth = plain[0] < 0
    cells = n**3*(4*np.pi/3)*.15**3
    targets = []
    for m in sizes:
        c = np.fromfile(directory/f"astra-exact{m}-{n}.bin", dtype=np.uint64).reshape((2,n,n,n))
        assert c[0].sum() == c[1].sum() > 0
        targets.append(c[int(suffix=="end")].T/c[0].sum())
    for method, p in (("plain", plain[1]), ("projection", proj[1])):
        assert np.isfinite(p).all()
        g = int(((p < 0) & ~truth).sum())
        l = int(((p >= 0) & truth).sum())
        a = indicator(p)/cells
        for m, target in zip(sizes, targets):
            d = a-target
            excess, missing = np.maximum(d,0).sum(), np.maximum(-d,0).sum()
            yield (method,n,m), (g,l,excess,missing,excess+missing,excess-missing)


def print_table(directory, sizes):
    print("""# Independent volume comparison in the prototype

The level sets use the exact same writes at maximum stretch and return.
The phase fraction comes from the seven-sample plane on the computed
field. The reference is a histogram of equally weighted material points
traced forward in the sphere. All volumes use the analytical volume of
the initial sphere. The columns E and M integrate the positive and
negative parts of the difference of the two cell averages. The last
two columns show the change in each estimate from the next coarser
quadrature. These differences measure sensitivity to quadrature, without
providing rigorous bounds. For orders, G and L use their cell volumes.
The two meshes in the order columns differ by a factor of two.
""")
    for suffix in ("half", "end"):
        print("##", "Maximum stretch" if suffix=="half" else "Return")
        table = {}
        for n in (32,64,128):
            table.update(measures(directory,n,suffix,sizes))
        print(f"\nQuadrature with {sizes[-1]} samples per diameter, compared with {sizes[-2]}.\n")
        print("| Arm | N | G | L | E | M | Shape | Signed | ΔE | ΔM |")
        print("|"+"---|"*10)
        rates = []
        for arm in ("plain","projection"):
            old = None
            for n in (32,64,128):
                a = table[arm,n,sizes[-1]]
                b = table[arm,n,sizes[-2]]
                g,l,e,m,shape,signed = a
                print(f"| {arm} | {n} | {g} | {l} | {e:.6f} | {m:.6f} | {shape:.6f} | "
                      f"{signed:+.6f} | {e-b[2]:+.6f} | {m-b[3]:+.6f} |")
                if old:
                    cols = []
                    for j, (x,y) in enumerate(zip(old,a)):
                        value = math.log2(abs(x/y)) + (3 if j < 2 else 0) if x and y else None
                        cols.append("n/a" if value is None else f"{value:.2f}")
                    rates.append(f"| {arm} | {n//2} to {n} | " + " | ".join(cols) + " |")
                old = a
        print("\n| Arm | N | p(G) | p(L) | p(E) | p(M) | p(shape) | p(signed) |")
        print("|"+"---|"*8)
        print("\n".join(rates))
        if suffix=="half":
            print()


if __name__ == "__main__":
    m = list(map(int, sys.argv[2:]))
    assert len(m) == 2 and m[0] < m[1]
    print_table(Path(sys.argv[1]),m)
