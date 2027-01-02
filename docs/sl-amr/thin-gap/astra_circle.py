#!/usr/bin/env python3
"""Translation of a quadratic on square cells with no prescribed inflow."""
import sys
import numpy as np
from scipy import sparse
from astra_poly import power


def check(n, mode="free"):
    x = (np.indices((n,n)).reshape((2,-1)).T+.5)/n
    def evaluation(idx, shift):
        row, col, val = [], [], []
        for i in idx:
            a,b = divmod(i,n)
            adj = [i+j*n+k for j in range(-2,3) for k in range(-2,3)
                   if 0 < abs(j)+abs(k) <= 2 and 0<=a+j<n and 0<=b+k<n]
            r = (x[adj]-x[i])*n
            w = np.linalg.norm(r,axis=1)**-3
            def phi(r):
                u,v = r.T
                return np.array([u,v,u*u,v*v,u*v]).T
            c = phi(np.array([shift,0]))@np.linalg.pinv(phi(r)*w[:,None])*w
            row.extend([i]*(len(adj)+1))
            col.extend(adj+[i])
            val.extend([*c,1-c.sum()])
        return sparse.csr_matrix((val,(row,col)),shape=(n*n,n*n))
    co = .3
    target = np.arange(n*n)
    a = evaluation(target,-co)
    left = evaluation(target[n:],-.5)
    right = evaluation(target[:-n],.5)
    jump = sparse.vstack([left[:n],right[:-n]]) - left
    b = a + co*jump
    def q(t):
        return (((x-[.25+t,.5])**2).sum(axis=1)-.15**2)/.3
    assert np.mean((b@q(0)-q(co/n))**2)**.5<1.e-12
    if mode=="freeze":
        b = sparse.vstack([sparse.eye(n*n,format="csr")[:n],b[n:]], format="csr")
    if mode=="patch":
        b += co*(sparse.diags((target<n).astype(float))-evaluation(target[:n],-.5))
    perturb = b
    if mode=="datum":
        perturb = b - co*evaluation(target[:n],-.5)
    print("growth",power(perturb,np.full(n*n,1/n**2)))
    y = q(0)
    steps = round(.5*n/co)
    for k in range(steps):
        y = b@y
    ref = q(steps*co/n)
    print(n,steps,"rms",np.mean((y-ref)**2)**.5,"sign errors",int((y*ref<0).sum()))


if __name__=="__main__":
    check(int(sys.argv[1]), *sys.argv[2:])
