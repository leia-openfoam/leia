#!/usr/bin/env python3
"""Compare correlated and independent residual costs on the point stencil."""
from pathlib import Path
import numpy as np
from astra_graph import indicator, ls_grad
from astra_smooth import energies
from astra_shear import shape
import sys


def estimates(b, m):
    q = np.sum(ls_grad(m)**2, axis=0)
    yield "point", b+(m-b)/(1+q)
    # Sum of 1/r^2 over the 26 neighbors.
    eb, em, diff = (energies(field)[2]/(6+6+8/3) for field in (b, m, b-m))
    cross = (eb+em-diff)*.5
    def solve(x, y, c, d):
        s = x+y-2*c+(1+q)*d*d
        return np.divide(y-c+q*d*d, s, out=q/(1+q), where=s>0)
    for name, gain in (("unit", np.ones_like(q)), ("graph", np.sqrt(q))):
        for kind, a in (("full", cross), ("independent", 0.)):
            w = solve(eb, gain**2*em, gain*a, b-m)
            check = solve(64*eb, 64*gain**2*em, 64*gain*a, 8*(b-m))
            assert np.allclose(w, check, rtol=1e-12, atol=1e-12)
            yield name+kind, m+w*(b-m)


def main(n, root, flow):
    path = Path(root)
    if flow == "d":
        counts = np.fromfile(path/f"astra-exact384-{n}.bin", dtype=np.uint64).reshape((2,n,n,n))
    for j, time in enumerate(("half", "end")):
        file = path/f"astra-projectFlux-{n}-{flow}-{time}.bin"
        exact, reported, m, db = np.fromfile(file).reshape((4,n,n,n))
        b = reported+db
        if flow == "s":
            ref = shape(exact)
        for key, p in estimates(b, m):
            assert np.isfinite(p).all()
            wrong = ((p < 0)&(exact >= 0)).sum(), ((p >= 0)&(exact < 0)).sum()
            a = shape(p) if flow == "s" else indicator(p)
            if flow == "d":
                delta = a/(4*np.pi*.15**3/3*n**3)-counts[j].T/counts[j].sum()
            else:
                delta = (a-ref)/(4*np.pi*.15**3/3*n**3)
            print(n, time, key, *wrong, "%.6f %.6f %.6f"%(np.maximum(delta,0).sum(),
                  np.maximum(-delta,0).sum(), np.abs(delta).sum()), flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3])
