#!/usr/bin/env python3
"""Read out the local quadratic graph on saved cubic transport fields."""
import itertools
from pathlib import Path
import sys
import numpy as np
from astra_graph import indicator, ls_grad


def hessian(p):
    n = len(p)
    h = np.zeros((n,n,n,3,3))
    a = h[1:-1,1:-1,1:-1]
    core = p[1:-1,1:-1,1:-1]
    for r in itertools.product((-1,0,1),repeat=3):
        length = sum(k*k for k in r)
        if length==0:
            continue
        v = (p[tuple(slice(1+k,n-1+k) for k in r)]-core)*(n*n/length)
        for k,b in enumerate(r):
            if b:
                a[...,k,k] += v/2
                for j in range(k):
                    if r[j]:
                        a[...,k,j] += (3*b*r[j]/14)*v
                        a[...,j,k] = a[...,k,j]
    w = np.trace(a,axis1=-1,axis2=-2)*(14/54)
    for k in range(3):
        a[...,k,k] -= w
    return h


def project(delta,g,h):
    # lambda = B - Q(x+d). Stationarity gives
    # (I-lambda H)d = lambda g. On the interval containing zero with
    # positive semidefinite I-lambda H the residual is monotone.
    eig,u = np.linalg.eigh(h)
    sq = np.einsum("...ij,...i->...j",u,g)**2
    sign = np.sign(delta)
    target = np.abs(delta)
    k = eig*sign[...,None]
    curvature = np.maximum(0,k.max(axis=-1))
    low = np.zeros_like(delta)
    high = np.minimum(target,np.divide(1,curvature,out=target.copy(),where=curvature>0))
    for j in range(52):
        x = (low+high)*.5
        a = 1-x[...,None]*k
        with np.errstate(divide="ignore"):
            f = x*(1+np.sum(.5*sq*(1+a)/a**2,axis=-1))
        left = f<target
        low = np.where(left,x,low)
        high = np.where(left,high,x)
    return sign*.5*(low+high)


def estimates(b,m):
    n = len(m)
    g = np.moveaxis(ls_grad(m),0,-1)
    h = hessian(m)
    sq = np.sum(g**2,axis=-1)
    spread = np.sum(h**2,axis=(-1,-2))/(12*n*n)
    yield "point",b+(m-b)/(1+sq)
    yield "cell",b+(m-b)/(1+sq+spread)
    yield "quad",b-project(b-m,g,h)


def unit():
    n=12
    x=np.moveaxis(np.indices((n,)*3),0,-1)/n
    h=np.array([[2,-1,.3],[-1,3,2],[.3,2,-1]])
    p=.5*np.einsum("...i,ij,...j->...",x,h,x)
    assert np.mean((hessian(p)[1:-1,1:-1,1:-1]-h)**2)**.5<1.e-12
    g=np.moveaxis(ls_grad(p),0,-1)
    shift=project(p,g,np.zeros_like(hessian(p)))
    assert np.mean(abs(shift-p/(1+np.sum(g**2,axis=-1))))<1.e-12
    assert np.allclose(project(np.ones((2,)),np.zeros((2,3)),np.array([h,h])),1/np.max(np.linalg.eigvalsh(h)))
    print("mixed quadratic, plane, zero gradient passed")


def main(n,prefix,hist):
    unit()
    counts=np.fromfile(hist,dtype=np.uint64).reshape((2,n,n,n))
    for j,name in enumerate(("half","end")):
        exact,reported,m,db=np.fromfile(Path(prefix+"-"+name+".bin")).reshape((4,n,n,n))
        b=reported+db
        for key,y in estimates(b,m):
            if key=="point":
                assert np.mean(abs(reported-y))<1.e-12
            assert np.isfinite(y).all()
            wrong=((y<0)&(exact>=0)).sum(),((y>=0)&(exact<0)).sum()
            delta=indicator(y)/(4*np.pi*.15**3/3*n**3)-counts[j].T/counts[j].sum()
            print(n,name,key,*wrong,"%.7f %.7f %.7f"%(np.maximum(delta,0).sum(),
                  np.maximum(-delta,0).sum(),np.abs(delta).sum()),flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
