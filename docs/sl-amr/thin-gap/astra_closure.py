#!/usr/bin/env python3
"""Check material identities on complete cubic stencils after mesh transfer.

Use two scheduled writes with the projection state. At N=64 the second
write precedes T slightly. Do not mix it with the forced write at T.
"""
from pathlib import Path
import sys
import numpy as np
from astra_amr_signs import cases
from astra_amr import read_list, read_scalar
from astra_measure import G, E


def snapshot(folder, n, amr):
    parts = [folder/f"processor{i}" for i in range(8)] if amr else [folder]
    names = [p.name for p in parts[0].iterdir() if (p/"slProjectedGap").is_file() and float(p.name)>0]
    assert len(names)>=2, names
    for name in sorted(names,key=float)[-2:]:
        data = np.full((n,n,n,12), np.nan)
        for part in parts:
            p = part/name
            if amr:
                centers = read_list(p/"C", vector=True)
                count = len(centers)
                fine = np.isclose(read_scalar(p/"V", count), n**-3, rtol=1e-8, atol=0)
                loc = tuple(np.floor(centers[fine]*n).astype(int).T[::-1])
            else:
                count = n**3
                fine = slice(None)
                loc = np.unravel_index(np.arange(count),(n,n,n))
            def vector(key):
                return read_list(p/("slProjected"+key),vector=True)[fine]
            def scalar(key):
                return read_scalar(p/key,count)[fine]
            data[loc] = np.column_stack((scalar("psi"),scalar("slProjectedGap"),
                scalar("slProjectedOffset"),vector("Displacement"),vector("Gradient"),
                vector("FixedGradient")))
        yield name, data


def diagnostics(root, n, flow):
    suffix = "M4" if n==48 or (flow=="Shear" and n==64) else "M3"
    static = cases(root, flow, "Projection", n, 8, "Flux")
    adaptive = cases(root, flow, "AmrProjection", n, 8, suffix)
    xyz = np.stack(np.meshgrid(*([(np.arange(n)+.5)/n]*3),indexing="ij")[::-1],axis=3)
    c = np.array([.35,.75,.25] if flow=="Shear" else [.35]*3)
    velocity = E.v0_shear if flow=="Shear" else E.v0_deformation
    def quadratic(t):
        return (np.sum((t-c)**2,axis=3)-.15**2)/.3
    for (time,a),(t,b) in zip(snapshot(static,n,False),snapshot(adaptive,n,True)):
        assert abs(float(time)-float(t))<1e-6
        s = 3/np.pi*np.sin(np.pi*float(t)/3)
        ref = quadratic(np.moveaxis(E.trace_back(np.moveaxis(xyz,-1,0).copy(),velocity,s,.005),0,-1))
        def unpack(d):
            psi, gap, offset = np.moveaxis(d[:,:,:,:3],-1,0)
            direct, mapped = psi+offset+gap, psi+offset-gap
            label = xyz+d[:,:,:,3:6]
            g = d[:,:,:,6:9]
            initial = d[:,:,:,9:]
            return psi, direct, mapped, quadratic(label), g-(label-c)/.15, initial-(xyz-c)/.15
        stat, dyn = unpack(a), unpack(b)
        g, ok = G.fit_gradient(dyn[2], 1/n)
        mask = ok & np.isfinite(g).all(axis=0)
        shell = mask & (abs(ref)<1/n)
        assert shell.any()
        def rms(field):
            y = field[shell]
            return np.sqrt(np.sum(y*y)/len(y))
        def signs(field):
            return ((mask&(field<0)&(ref>=0)).sum(),(mask&(field>=0)&(ref<0)).sum())
        def project(direct, mapped):
            grad,_ = G.fit_gradient(mapped,1/n)
            return direct+(mapped-direct)/(1+np.sum(grad*grad,axis=0))
        for mode,(psi, direct, mapped, q, dg, di) in (("uniform",stat), ("adaptive",dyn)):
            check = rms(project(direct,mapped)-psi)
            print(n,flow,t,mode,"shell",shell.sum(),"defect",f"{check:.4g}",
                  "G0",f"{rms(di):.5g}","G",f"{rms(dg):.5g}","M",f"{rms(mapped-q):.5g}",
                  "G/L",*signs(psi),"Q(A)",*signs(project(direct,q)),flush=True)
            assert check < 1e-8
        print("adaptive minus uniform RMS in h",
              *[f"{n*rms(y-x):.6g}" for x,y in zip(stat[:4],dyn[:4])],
              "B only from uniform",*signs(project(stat[1],dyn[2])),
              "M only from uniform",*signs(project(dyn[1],stat[2])),flush=True)


if __name__=="__main__":
    for n in sys.argv[1:]:
        for flow in ("Deformation", "Shear"):
            diagnostics(Path("studies/slAmr"),int(n),flow)
