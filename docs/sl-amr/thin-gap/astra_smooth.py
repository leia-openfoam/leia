#!/usr/bin/env python3
"""Read out the uncertainty of the two scalar estimates using the point fit."""
from pathlib import Path
import itertools
import numpy as np
from astra_graph import indicator, ls_grad
from astra_shear import shape
import sys


def energies(field):
    n = len(field)
    xyz = np.array([x for x in itertools.product((-1, 0, 1), repeat=3) if any(x)], float)
    x, y, z = xyz.T
    basis = np.column_stack((xyz, x*x, y*y, z*z, x*y, x*z, y*z))
    w = 1/np.sum(xyz**2, axis=1)
    fit = np.linalg.solve(
        (basis.T*w)@basis, basis.T*w)
    assert np.linalg.norm(fit@basis-np.eye(9)) < 1e-12
    a = np.pad(field, 1, mode='edge')
    out = np.zeros((4, n, n, n))
    for i in range(0, n, 8):
        b = field[i:i+8]
        s = np.stack([a[i+u:i+u+len(b), v:v+n, t:t+n] - b
                      for u, v, t in (xyz.astype(int)+1)]).reshape((26, -1))
        c = fit@s
        r = s-basis@c
        def energy(v):
            return w@(v*v)
        result = np.stack((energy(s), energy(s-basis[:, :3]@c[:3]),
                           energy(r), np.sum(c[:3]**2, axis=0)))
        out[:, i:i+len(b)] = result.reshape((4,)+b.shape)
    return out


def estimates(b, m):
    eb, em = energies(b), energies(m)
    q = np.sum(ls_grad(m)**2, axis=0)
    assert np.allclose((em[-1]*len(b)**2-q)[1:-1,1:-1,1:-1], 0, atol=1e-9)
    yield "point", q
    def ratio(a, b):
        return np.divide(a,b,out=np.ones_like(a),where=b!=0)
    for k, name in enumerate(("variation", "curvature", "residual", "slope")):
        w = ratio(em[k], eb[k])
        yield name, w
        yield name+"Graph", q*w
        if k in (1, 2):
            yield name+"Relative", q*ratio(em[k]*eb[0], eb[k]*em[0])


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
        for key, w in estimates(b, m):
            p = b+(m-b)/(1+w)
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
