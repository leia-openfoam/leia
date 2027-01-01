#!/usr/bin/env python3
"""Read the five cube fields from astra.cpp pairTensor / pairFit.

Usage: python3 astra_graph.py N prefix [quadrature-N.bin]
Data in x,y,z order. The quadrature histogram is x-fastest.
These are read-outs of a diagnostic, never an update of psi.
"""
import itertools
from pathlib import Path
import sys

import numpy as np


def indicator(p, padded=False):
    # Seven-sample plane and its cut, matching the diagnostic in
    # deformation-diagnosis/deform_proto.cpp on interior cells.
    alpha = (p < 0).astype(float)
    nbr = np.array([np.roll(p, i, axis) for axis in range(3) for i in (1, -1)])
    cross = (nbr*p <= 0).any(axis=0)
    if padded:
        for k in range(3):
            np.swapaxes(cross, 0, k)[[0,-1]] = False
    assert not any(np.take(cross, [0, -1], k).any() for k in range(3))
    nbr = nbr[:, cross]
    offset = (p[cross] + nbr.sum(axis=0))/7
    slope = np.abs(nbr[1::2]-nbr[::2])/2
    length = slope.sum(axis=0)
    slope = np.maximum(slope, 1.e-7*length)
    assert (slope > 0).all()
    # Reflect cuts above 1/2 for less cancellation.
    z = (.5*slope.sum(axis=0)-np.abs(offset)).astype(np.longdouble)
    area = np.zeros_like(z)
    for bits in itertools.product((0, 1), repeat=3):
        area += (-1)**sum(bits)*np.maximum(0, z-sum(v for v, bit in zip(slope, bits) if bit))**3
    area /= 6*slope.prod(axis=0)
    assert np.isfinite(area).all()
    alpha[cross] = np.where(offset < 0, 1-area, area).clip(0, 1)
    return alpha


def ls_grad(p):
    # Interior gradient of the anchored quadratic fit on point neighbors.
    # Retain centered (one-sided at walls) reference derivatives in the
    # outermost layer, which does not intersect the sphere in this test.
    n = p.shape[-1]
    result = np.array(np.gradient(p, 1/n, edge_order=2))
    q = result[:, 1:-1, 1:-1, 1:-1]
    q[:] = 0
    for r in itertools.product((-1, 0, 1), repeat=3):
        length = sum(a*a for a in r)
        if length == 0:
            continue
        v = p[tuple(slice(1+a,n-1+a) for a in r)]
        for k, a in enumerate(r):
            if a:
                q[k] += a*(n*3/26/length)*v
    return result


def estimates(direct, label):
    r = label - .35
    g2 = np.sum(r*r, axis=0)/.15**2
    mapped = .075*(g2-1)
    yield "direct", direct
    yield "map", mapped
    yield "pair", (direct+mapped)/2
    yield "graph", direct+(mapped-direct)/(1+g2)

    # A spatial position uncertainty produces a material displacement
    # (grad A) dx. The scalar sensitivity is the pullback of G.
    n = direct.shape[0]
    sensitivity = np.zeros_like(direct)
    stretch = np.zeros_like(direct)
    for k in range(3):
        j = np.gradient(label, 1/n, axis=k+1, edge_order=2)
        sensitivity += np.sum(j*r/.15, axis=0)**2
        stretch += np.sum(j*j, axis=0)/3
    for name, gain in (("normal", sensitivity), ("isotropic", stretch)):
        yield name, direct+(mapped-direct)/(1+gain)

    pull = np.zeros_like(label)
    for k in range(3):
        pull += ls_grad(label[k])*(r[k]/.15)
    for name, grad in (("normalFit", pull), ("scalarFit", ls_grad(mapped))):
        yield name, direct+(mapped-direct)/(1+np.sum(grad**2, axis=0))


def main(n, prefix, quadrature=None):
    if quadrature:
        counts = np.fromfile(quadrature, dtype=np.uint64).reshape((2, n, n, n))
        assert counts[0].sum() == counts[1].sum()
    print("N time estimate G L band volume excess missing shape")
    cells = n**3*(4*np.pi/3)*.15**3
    for ix, name in enumerate(("half", "end")):
        fields = np.fromfile(Path(prefix+"-"+name+".bin")).reshape((-1,n,n,n))
        assert np.isfinite(fields).all()
        exact, direct = fields[:2]
        assert len(fields) in (2, 4, 5)
        arms = estimates(direct, fields[2:]) if len(fields)==5 else [("project", direct)]
        for kind, p in arms:
            g = ((p < 0) & (exact >= 0)).sum()
            l = ((p >= 0) & (exact < 0)).sum()
            band = np.abs(p-exact)[np.abs(exact) < 1/n].sum()
            values = [n, name, kind, g, l, f"{band:.7g}"]
            if quadrature:
                a = indicator(p)/cells
                diff = a-counts[ix].T/counts[ix].sum()
                values.extend(f"{v:.7g}" for v in (a.sum(), np.maximum(diff,0).sum(),
                              np.maximum(-diff,0).sum(), np.abs(diff).sum()))
            print(*values)


if __name__ == "__main__":
    main(int(sys.argv[1]), *sys.argv[2:])
