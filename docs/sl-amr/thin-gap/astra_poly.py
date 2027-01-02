#!/usr/bin/env python3
"""Frozen shear diagnostic on an ASCII pMesh case. Run from the clone root.

OPENBLAS_NUM_THREADS=1 python3 docs/sl-amr/thin-gap/astra_poly.py CASE
Physical boundary perturbations are zero. No production wall treatment
is under test. Power ratios measure finite-time growth, not a proof.
"""
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from astra_stencils import entries, read_scalar


def geometry(case):
    mesh = case/"constant/polyMesh"
    points = np.array([np.fromstring(line[1:-1], sep=" ") for line in entries(mesh/"points")])
    own = np.array(entries(mesh/"owner"), dtype=int)
    stop = np.array(entries(mesh/"neighbour"), dtype=int)
    inside = stop >= 0
    size = int(max(stop.max(), own.max()))+1
    cells = [set() for _ in range(size)]
    groups = {}
    for i, line in enumerate(entries(mesh/"faces")):
        m, row = line[:-1].split("(")
        pts = list(map(int, row.split()))
        assert int(m) == len(pts)
        cells[own[i]].update(pts)
        if inside[i]:
            cells[stop[i]].update(pts)
        groups.setdefault(len(pts),[]).append([i]+pts)
    assert i+1 == len(own) == len(stop)
    # Face areas and centroids from triangles about the vertex mean.
    fc = np.zeros((len(own),3))
    sf = np.zeros_like(fc)
    for group in groups.values():
        idx = np.array(group)
        a = points[idx[:,1:]]
        b = np.roll(a,-1,axis=1)
        c = a.mean(axis=1,keepdims=True)
        s = .5*np.cross(a-c, b-c)
        w = np.linalg.norm(s,axis=2,keepdims=True)
        fc[idx[:,0]] = ((a+b+c)*w).sum(axis=1)/(3*w.sum(axis=1))
        sf[idx[:,0]] = s.sum(axis=1)
    # Cell volumes and first moments from pyramids, in outward orientation.
    i = np.r_[own,stop[inside]]
    j = np.r_[stop,own[inside]]
    face = np.r_[fc,fc[inside]]
    area = np.r_[sf,-sf[inside]]
    base = np.array([np.bincount(i,a)/np.bincount(i) for a in face.T]).T
    v = np.einsum("ij,ij->i", face-base[i], area)/3
    vol = np.bincount(i,v)
    assert vol.min()>0 and abs(vol.sum()-1)<1e-8
    x = .25*base + .75*np.array([np.bincount(i,v*a)/vol for a in face.T]).T
    # Compare with the stored field solely to validate the coordinate reader.
    psi = read_scalar(case/"0/psi")
    q = (np.sum((x-[.35,.75,.25])**2,axis=1)-.15**2)/.3
    print("cells",size,"volume",vol.sum(),"psi rms",np.mean((psi-q)**2)**.5,flush=True)
    if np.mean((psi-q)**2)**.5 >= 1.e-6:
        print("first cell", x[0], q[0], psi[0], "rms by distance from wall")
        print(np.percentile(abs(psi-q), [25,50,75,95,99]))
        raise ValueError("Validate centroid calculation")
    touching = [set() for _ in points]
    for k, verts in enumerate(cells):
        for p in verts:
            touching[p].add(k)
    around = [np.array(sorted(set().union(*(touching[p] for p in verts))-{k}),dtype=int)
              for k,verts in enumerate(cells)]
    wall = np.zeros(size,bool)
    wall[own[~inside]] = True
    return x,vol,i,j,area,wall,around,face


def basis(r):
    a,b,c = r.T
    return np.column_stack((a,b,c,a*a,b*b,c*c,a*b,a*c,b*c))


def fits(x,vol,around,arm):
    n = len(x)
    h = vol**(1/3)
    count = np.array(list(map(len,around)))
    col = np.concatenate(around)
    row = np.repeat(np.arange(n),count)
    start = np.r_[0,np.cumsum(count)]
    matrix = np.zeros((len(col),9))
    reduced = np.zeros(n,bool)
    pivots = np.zeros(n)
    for k, nbr in enumerate(around):
        r = (x[nbr]-x[k])/h[k]
        w = 1/np.linalg.norm(r,axis=1)
        if arm in ("taylor", "near"):
            w = w**3
        b = basis(r)*w[:,None]
        # Squared diagonals in QR after column scaling equal the
        # successive pivots of the scaled normal equations.
        if len(nbr)>=9:
            norm = np.linalg.norm(b,axis=0)
            if np.all(norm):
                pivots[k] = np.min(np.diag(np.linalg.qr(b/norm,mode="r"))**2)
        if pivots[k] <= 1.e-10:
            reduced[k] = True
            b = b[:,:3]
        matrix[start[k]:start[k+1],:b.shape[1]] = (np.linalg.pinv(b)*w).T
    def operator(coeff):
        a = sparse.csr_matrix((coeff,(row,col)),shape=(n,n))
        return a - sparse.diags(a@np.ones(n))
    gradient = [operator(matrix[:,k]/h[row]) for k in range(3)]
    def at_foot(d):
        increment = np.einsum("ij,ij->i",basis(d/h[:,None])[row],matrix)
        return sparse.eye(n)+operator(increment)
    def boundary_values(own,d,w,target=None):
        if target is not None:
            # Accumulate moments by target cell, and source polynomial.
            # All directed faces connect a single pair on these meshes.
            pick = sparse.csr_matrix((w,(target,np.arange(len(w)))),shape=(n,len(w)))
            b = basis(d/h[own,None])
            return sum((pick.multiply(b[:,k][None,:])@operator(matrix[:,k])[own]
                        for k in range(9)))
        # Rows for the increment between the owner and the inflow sample.
        # Sum the rows of the patch faces belonging to a single owner.
        avg = np.zeros((n,9))
        np.add.at(avg,own,basis(d/h[own,None])*w[:,None])
        return operator(np.einsum("ij,ij->i",avg[row],matrix))
    return reduced,gradient,at_foot,pivots,boundary_values


def power(matrix,vol,steps=400):
    rng = np.random.default_rng(42)
    x = rng.normal(size=matrix.shape[0])
    def norm(x):
        return np.sqrt(np.dot(vol,x*x))
    x /= norm(x)
    series = []
    for _ in range(steps):
        x = matrix@x
        scale = norm(x)
        assert scale>0 and np.isfinite(scale)
        x /= scale
        series.append(np.log(scale))
    return np.exp(np.mean(series[steps//2:])),sum(series)/np.log(10)


def support(x,i,j,around,arm):
    if arm=="point":
        return around
    adj = [set() for _ in x]
    for c,other in zip(i,j):
        if other>=0:
            adj[c].add(other)
    source = adj if arm in ("face2","near") else around
    return [np.array(sorted(set(nbr).union(*(source[k] for k in adj[c]))-{c}))
            if arm!="extendSmall" or len(nbr)<=10 else nbr for c,nbr in enumerate(around)]


def internal(x,own,nbr,weight,d,face,gradient,inlet,rule):
    """Residual to the fitted foot. The face points into the source."""
    n = len(x)
    w = weight**2*(3-2*weight) if rule=="cubic" else weight
    def scatter(w):
        a = sparse.csr_matrix((w,(own,nbr)),shape=(n,n))
        return a - sparse.diags(a@np.ones(n))
    low = scatter(weight)
    residual = scatter(w)
    if rule in ("swept", "jump"):
        # Difference of the two polynomial traces at the same position.
        r = face + (d[own]/2 if rule=="swept" else 0)
        residual += inlet(nbr,r-x[nbr],w,own)-inlet(own,r-x[own],w)
    else:
        assert rule in ("hermite", "cubic")
        for k,g in enumerate(gradient):
            delta = w*(x[nbr,k]-x[own,k])/2
            edge = sparse.csr_matrix((delta,(own,nbr)),shape=(n,n))
            residual -= (edge+sparse.diags(edge@np.ones(n)))@g
    return low,residual.tocsr()


def test(case, arm="point", boundary="pinned",rule="hermite"):
    assert arm in ("point", "extendSmall", "extend", "taylor", "face2", "near")
    assert boundary in ("free", "pinned", "inflow")
    x,vol,i,j,sf,wall,around,face = geometry(case)
    around = support(x,i,j,around,arm)
    count = np.array(list(map(len,around)))
    reduced,gradient,foot,pivots,inlet = fits(x,vol,around,arm)
    print("wall",wall.sum(),"reduced",reduced.sum(),"interior reduced",(reduced&~wall).sum())
    a,b,c = x.T
    u = np.column_stack((np.sin(np.pi*a)**2*np.sin(2*np.pi*b),
                         -np.sin(np.pi*b)**2*np.sin(2*np.pi*a),
                         (1-2*np.hypot(a-.5,b-.5))**2))
    flux = np.einsum("ij,ij->i",u[i],sf)
    dt = .3/np.max(.5*np.bincount(i,abs(flux))/vol)
    n = len(x)
    active = (~wall).astype(float) if boundary=="pinned" else np.ones(n)
    pin = sparse.diags(active)
    check = ~wall & ~reduced
    check[i[(j>=0) & reduced[j]]] = False
    print("fully quadratic rows",check.sum(),"dt",dt,flush=True)
    f = basis(x)
    for sign in (-1,1):
        d = sign*dt*u
        direct = foot(d)
        q = np.abs(direct).sum(axis=1).A1
        worst = np.argmax(q*active)
        print("largest active row sum at cell",worst,"neighbors",count[worst],
              "pivot",pivots[worst],"rows above 2",np.sum((q>2)&~wall),
              "of which nine",np.sum((q>2)&~wall&(count==9)),flush=True)
        rows = (j>=0) & (sign*flux>0)
        own = i[rows]
        nbr = j[rows]
        weight = sign*dt*flux[rows]/vol[own]
        _,residual = internal(x,own,nbr,weight,d,face[rows],gradient,inlet,rule)
        if boundary=="inflow":
            enter = (j<0) & (sign*flux>0)
            rows = i[enter]
            w = sign*dt*flux[enter]/vol[rows]
            inflow = sparse.diags(np.bincount(rows,w,minlength=n))
            residual -= inflow + inlet(rows,face[enter]-x[rows],w)
        for tag,op in (("plain",direct),(rule,direct+residual)):
            err = np.mean(((op@f-basis(x+d))[check])**2)**.5
            assert err < 1.e-10
            growth,total = power(pin@op@pin,vol)
            print(sign,tag,"defect",err,"growth",growth,"log10 gain",total,flush=True)


if __name__=="__main__":
    test(Path(sys.argv[1]), *sys.argv[2:])
