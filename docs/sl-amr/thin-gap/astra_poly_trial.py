#!/usr/bin/env python3
"""Polyhedral trial with analytic feet, old-time inflow and reversed shear.

Use the open case's own points and faces, and the same fit as astra_poly.
The initial sphere has constant Hessian 1/R. For this diagnostic the
advected gradient difference is D/R, so carry only displacement D.
"""
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from astra_poly import geometry, fits, support
import sl_exact_field as exact


def sphere(x):
    return (np.sum((x-[.35,.75,.25])**2,axis=1)-.15**2)/.3


def propagate(case,arm="extend"):
    assert arm in ("extend", "taylor", "face2")
    x,vol,i,j,sf,wall,around,face = geometry(case)
    n = len(x)
    around = support(x,i,j,around,arm)
    reduced,gradient,foot,_,inlet = fits(x,vol,around,arm)
    assert not reduced.any()
    flux = np.einsum("ij,ij->i",exact.v0_shear(x.T).T[i],sf)
    half = 3/np.pi
    steps = int(np.ceil(half*np.max(.5*np.bincount(i,abs(flux))/vol)/.3))
    dt = half/steps
    print("steps per half",steps,flush=True)
    p = sphere(x)
    plain = p.copy()
    disp = np.zeros_like(x)
    gap = np.zeros(n)
    for sign in (1,-1):
        d = exact.trace_back(x.T,exact.v0_shear,sign*dt,dt).T-x
        flow = np.maximum(0,np.einsum("ij,ij->i",d[i],sf))/vol[i]
        rows = (j>=0) & (flow>0)
        own = i[rows]
        nbr = j[rows]
        weight = flow[rows]
        def scatter(w):
            a = sparse.csr_matrix((w,(own,nbr)),shape=(n,n))
            return a - sparse.diags(a@np.ones(n))
        low = scatter(weight)
        residual = low.copy()
        for k,g in enumerate(gradient):
            w = weight*(x[nbr,k]-x[own,k])/2
            edge = sparse.csr_matrix((w,(own,nbr)),shape=(n,n))
            residual -= (edge+sparse.diags(edge@np.ones(n)))@g
        enter = (j<0) & (flow>0)
        rows = i[enter]
        w = flow[enter]
        boundary = face[enter]
        inflow = sparse.diags(np.bincount(rows,w,minlength=n))
        op = (foot(d)+residual-inflow-inlet(rows,boundary-x[rows],w)).tocsr()
        op.sort_indices()
        wallop = low[wall,:]
        f = boundary.T.copy()
        if sign < 0:
            f = exact.trace_back(f,exact.v0_shear,half,dt)
        for step in range(steps):
            bc = np.bincount(rows,w*sphere(f.T),minlength=n)
            f = exact.trace_back(f,exact.v0_shear,sign*dt,dt)
            # C(D,G+G0) for D = A - x and G+G0 = (D+2x-2center)/R.
            # The constant center cancels in the covariance.
            g = (disp+2*x)/.15
            prod = np.einsum("ij,ij->i",disp,g)
            values = op@np.column_stack((p,plain,gap,disp,prod))
            adv = values[:,3:6]
            cov = values[:,6]-np.einsum("ij,ij->i",adv,(adv+2*(x+d))/.15)
            cov[wall] = 0
            p = values[:,0]+bc-.25*cov
            plain = values[:,1]+bc
            gap = values[:,2]+.25*cov
            gap[wall] = 0
            adv[wall] = disp[wall]+wallop@disp
            disp = adv+d
        sensitivity = sum((g@(p-gap))**2 for g in gradient)
        projection = p + gap*(1-2/(1+sensitivity))
        ref = sphere(exact.trace_back(x.T,exact.v0_shear,half,.005).T) if sign>0 else sphere(x)
        for key,field in (("face",plain),("pair",p),("projection",projection)):
            assert np.isfinite(field).all()
            err = field-ref
            spur = (field<0)&(ref>=0)
            lost = (field>=0)&(ref<0)
            v = vol/(4*np.pi*.15**3/3)
            print("half" if sign>0 else "end",key,"rms",np.sqrt(vol@(err**2)),
                  "G/L",spur.sum(),lost.sum(),"volume",v[spur].sum(),v[lost].sum(),
                  "exact",v[ref<0].sum(),flush=True)


if __name__=="__main__":
    propagate(Path(sys.argv[1]), *sys.argv[2:])
