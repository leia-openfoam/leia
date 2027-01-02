#!/usr/bin/env python3
"""Fourier symbol of a compact correction using a spatial gradient.

Inputs are a cell value and h times each derivative. Nonnegative
displacements suffice by reflection. Test the first half of each edge.
"""
import numpy as np
import sys


def edge(phase,s,jet,base):
    z = np.exp(1j*phase)
    m = z-1
    if base=="linear":
        value,der = 1+s*m, m
    else:
        delta,curv = 1j*np.sin(phase), 2*(np.cos(phase)-1)
        value,der = 1+s*delta+.5*s*s*curv, delta+s*curv
    if jet=="spline":
        a,b = 1+2*s*s*m,s-.5*s*s*(3+z)
        c,d = 4*s*m,1-s*(3+z)
    elif jet=="cubic":
        a,b = 1+s*s*(3-2*s)*m,s*(1-s)*(1-s-s*z)
        c,d = 6*s*(1-s)*m,1+s*(3*s-4)+s*(3*s-2)*z
    elif jet=="mean":
        a,b = 1+s*m,.5*s*(s-1)*m
        c,d = m,(s-.5)*m
    else:
        raise ValueError(jet)
    return value,der,a-value,b,c-der,d


def symbol(theta,s,jet,base):
    dim = theta.shape[1]
    result = np.zeros((len(theta),dim+1,dim+1),complex)
    e = [edge(theta[:,i],s[:,i],jet,base) for i in range(dim)]
    for j in range(dim+1):
        row = np.ones(len(theta),complex)
        for k,r in enumerate(e):
            row *= r[int(j==k+1)]
        result[:,j,0] = row
        for i,r in enumerate(e):
            f = np.ones(len(theta),complex)
            for k,t in enumerate(e):
                if k!=i:
                    f *= t[int(j==k+1)]
            p = 4 if j==i+1 else 2
            result[:,j,0] += r[p]*f
            result[:,j,i+1] = r[p+1]*f
    return result


if __name__=="__main__":
    rng=np.random.default_rng(535)
    for dim in (1,2,3):
        modes=rng.uniform(-np.pi,np.pi,(40000,dim))
        delta=rng.dirichlet(np.ones(dim),len(modes))*.3
        delta[:20000] *= rng.uniform(0,1,(20000,1))
        for base in (("linear",) if dim==1 else ("linear","quadratic")):
            for jet in ("spline","cubic","mean"):
                a=symbol(modes,delta,jet,base)
                if "bfecc" in sys.argv:
                    signs=np.ones(dim+1)
                    signs[1:] = -1
                    back = a.conjugate()*signs[None,None,:]*signs[None,:,None]
                    a = a@(1.5*np.eye(dim+1)-.5*back@a)
                rho = np.abs(np.linalg.eigvals(a)).max(axis=1)
                i = rho.argmax()
                gain = np.linalg.norm(np.linalg.matrix_power(a,256),axis=(1,2))
                print(dim,base,jet,(rho>1+1e-10).sum(),
                      "%.11f %.3g"%(rho[i],gain.max()),"theta",modes[i],"s",delta[i],flush=True)
