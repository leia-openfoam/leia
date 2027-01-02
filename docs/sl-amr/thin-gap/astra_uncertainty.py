#!/usr/bin/env python3
"""Compare sensitivity of the disagreement and of the map itself."""
from pathlib import Path
import numpy as np
from astra_graph import indicator, ls_grad
import sys


def estimates(b,m,a):
    def norm2(x):
        return np.sum(x*x,axis=0)
    gm = ls_grad(m)
    gb = ls_grad(b)
    yield 'point', norm2(gm)
    yield 'shared', norm2(gm-gb)
    yield 'independent', norm2(gm)+norm2(gb)
    if a is None:
        return
    g = (a-.35)/.15
    yield 'scalarDisplacement',norm2(gm-g)
    yield 'magnitude', (np.sqrt(norm2(gm))-np.sqrt(norm2(g)))**2
    j = np.stack([ls_grad(y) for y in a])
    yield 'displacement', norm2(np.einsum("ij...,i...->j...",j,g)-g)
    yield 'determinant', (np.linalg.det(np.moveaxis(j,(0,1),(-2,-1)))-1)**2
    for i in range(3):
        j[i,i] -= 1
    yield 'rmsD', np.sum(j*j,axis=(0,1))/3


def main(n,root):
    path=Path(root)
    counts=np.fromfile(path/f"astra-exact384-{n}.bin",dtype=np.uint64).reshape((2,n,n,n))
    for j,time in enumerate(("half","end")):
        exact,reported,m,db = np.fromfile(path/f"astra-projectFlux-{n}-d-{time}.bin").reshape((4,n,n,n))
        b=reported+db
        f=path/f"astra-graph{n}-pairTensor-{time}.bin"
        a=np.fromfile(f).reshape((5,n,n,n))[2:] if f.exists() else None
        for key,w in estimates(b,m,a):
            p=b+(m-b)/(1+w)
            assert np.isfinite(p).all()
            wrong=((p<0)&(exact>=0)).sum(),((p>=0)&(exact<0)).sum()
            delta=indicator(p)/(4*np.pi*.15**3/3*n**3)-counts[j].T/counts[j].sum()
            print(n,time,key,*wrong,"%.6f %.6f %.6f"%(np.maximum(delta,0).sum(),
                  np.maximum(-delta,0).sum(),np.abs(delta).sum()),flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]),sys.argv[2])
