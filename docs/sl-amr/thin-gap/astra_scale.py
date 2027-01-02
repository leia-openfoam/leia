#!/usr/bin/env python3
"""Compare graphs in scalar, initial normal, and present normal units."""
import sys
import numpy as np
from astra_graph import indicator, ls_grad


def norm2(a):
    return np.einsum("i...,i...->...",a,a)


def blend(b,m,wb,wm):
    t = wb+wm
    return b+np.divide(wm,t,out=np.full(t.shape,.5),where=t>0)*(m-b)


def estimates(b,m,g):
    gb,gm = norm2(ls_grad(b)),norm2(ls_grad(m))
    yield "scalarFit",blend(b,m,gm,1.)
    yield "reference",blend(b,m,gm,norm2(g))
    yield "present",blend(b,m,gm,gb)
    yield "pullback",blend(b,m,gm,norm2(ls_grad((b+m)/2)))


def main(n,prefix,hist):
    counts=np.fromfile(hist,dtype=np.uint64).reshape((2,n,n,n))
    for j,time in enumerate(("half","end")):
        values=np.fromfile(prefix+"-"+time+".bin").reshape((-1,n,n,n))
        exact,b=values[:2]
        if len(values)==5:
            g=(values[2:]-.35)/.15
            m=.075*(norm2(g)-1)
        elif len(values)==2:
            arr=np.fromfile(prefix.replace("spline","tensor")+"-"+time+".bin").reshape((2,n,n,n))
            assert np.array_equal(arr[0],exact)
            b,m=arr[1],b
            g=ls_grad(m)
        else:
            raise ValueError(len(values))
        check=list(estimates(8*b,8*m,8*g))
        for k,(key,p) in enumerate(estimates(b,m,g)):
            defect = np.mean(abs(p-check[k][1]/8))
            wrong = ((p<0)&(exact>=0)).sum(),((p>=0)&(exact<0)).sum()
            delta=indicator(p)/(4*np.pi*.15**3/3*n**3)-counts[j].T/counts[j].sum()
            print(n,time,key,*wrong,"%.6f %.6f %.3g"%(np.maximum(delta,0).sum(),
                  np.maximum(-delta,0).sum(),defect))


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
