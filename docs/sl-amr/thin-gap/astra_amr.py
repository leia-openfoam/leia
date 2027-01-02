#!/usr/bin/env python3
"""Measure generated and lost liquid on blastAMR cubes at actual writes.

Run in the repository root with a completed astraAmr case. The processor
fields C and V give the common physical coordinates, with no reconstruction.
For T/2 the exact trajectory uses the same step as astra_measure.py.
"""
import csv
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from astra_measure import G, E, solver, scripts
from deformation_event_fields import read_list
from amr_reversibility_r1 import read_scalar


def data(case):
    state = subprocess.check_output([scripts/"foam_log_state.sh",case/f"log.{solver}"],text=True)
    assert state.startswith("COMPLETED")
    steps,ranks = [int(re.search(key+r"=(\d+)",state)[1]) for key in ("steps","nprocs")]
    tokens = json.loads((case/"case_params.json").read_text())["tokens"]
    n = 4*int(tokens["N_CELLS"])
    assert tokens["DYNAMIC_MESH"]=="blastAMRgraded" and int(tokens["AMR_MAX_LEVEL"])==2
    assert tokens["SL_REFINEMENT_BAND"]=="interfaceStencilAndWallsTravel"
    transfer = ("quadraticFitInteriorExtended" if case.parent.name.startswith("astraAmrWall")
                else "quadraticFit")
    assert tokens["SL_MESH_TRANSFER"]==transfer and tokens["PROFILE"]=="quadraticSphere"
    fs = (case/"system/fvSolution").read_text()
    schemes = (case/"system/fvSchemes").read_text()
    assert re.search(r"^\s*meshTransfer\s+"+transfer+";", fs, re.M)
    assert re.search(r"nNonOrthogonalCorrectors\s+1;",fs)
    assert "Gauss linear corrected;" in schemes and re.search(r"default\s+corrected;",schemes)
    assert not re.search(r"\borthogonal;",schemes)
    names = r"^\s*(\w+)\s*\n\s*\{"
    boundary = (case/"constant/polyMesh/boundary").read_text()
    patches = set(re.findall(names,boundary,re.M))-{"FoamFile"}
    assert len(patches)==6, patches
    proc = [case] if ranks==1 else [case/f"processor{i}" for i in range(ranks)]
    for p in proc:
        for field in ("psi","U","alpha"):
            text = (p/"0"/field).read_text().split("boundaryField")[-1]
            local = (p/"constant/polyMesh/boundary").read_text()
            assert patches <= set(re.findall(names,local,re.M))
            assert patches <= set(re.findall(names,text,re.M)),(p,field,patches)
    model = tokens["SL_RECONSTRUCTION"]
    assert re.search(r"^\s*reconstruction\s+"+model+";",fs,re.M)
    corr = tokens.get("SL_CORRECTION","direct")
    assert re.search(r"^\s*correction\s+"+corr+";",fs,re.M)
    center = np.fromstring(re.search(r"\bcenter\s*\(([^)]*)\)",fs)[1],sep=" ")
    radius = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;",fs)[1])
    end = float(tokens["END_TIME"])
    flow = case.name.split("_")[0]
    translate = flow=="3Dtranslation"
    with (case/f"{solver}.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert float(rows[-1]["TIME"])==end
    sizes = [len(read_list(p/"0/psi")) for p in proc]
    empty = sum(not np.any(read_list(p/"0/psi")<0) for p in proc)
    print("base cells",sum(sizes),"initially empty ranks",empty,file=sys.stderr)
    times = [d.name for d in proc[0].iterdir() if re.fullmatch(r"[0-9.e+-]+",d.name)
             and float(d.name)>0 and (d/"psi").exists()]
    for target in ((end,) if translate else (end/2,end)):
        name = min(times,key=lambda s:abs(float(s)-target))
        row = min(rows,key=lambda a:abs(float(a["TIME"])-float(name)))
        t = float(row["TIME"])
        assert abs(float(name)-t)<1e-4 and abs(t-target)<(1e-6 if target==end else 1/np.sqrt(n))
        paths = [p/name for p in proc]
        # The solver can force psi and alpha at T after the last scheduled
        # runTime.write(). Check agreement before inferring the geometry.
        scheduled = [a for a in times if (proc[0]/a/"C").exists() and (proc[0]/a/"V").exists()]
        geom = max((a for a in scheduled if float(a)<=float(name)),key=float)
        grid = [p/geom for p in proc]
        cells = [read_list(p/"C",vector=True) for p in grid]
        def scalar(key):
            return np.concatenate([read_scalar(p/key,len(x)) for p,x in zip(paths,cells)])
        x = np.concatenate(cells)
        v = np.concatenate([read_scalar(p/"V",len(x)) for p,x in zip(grid,cells)])
        psi,alpha = scalar("psi"),scalar("alpha")
        if geom!=name:
            assert t==end and 0<end-float(geom)<.01
            for old,new,xp in zip(grid,paths,cells):
                a,b = (read_scalar(p/"psi",len(xp)) for p in (old,new))
                assert a.shape==b.shape==(len(xp),)
                assert np.mean((a-b)**2)**.5<.005
            reference = float(row["E_GEOM_ALPHA"])/float(row["E_GEOM_ALPHA_REL"])
            assert abs(v@alpha-reference-float(row["E_VOL_ALPHA_SIGNED"]))<1e-9*4*np.pi*radius**3/3
        assert abs(v.sum()-(2 if translate else 1)) < 1.e-8
        level = np.rint(2-np.log2(n*np.cbrt(v))).astype(int)
        assert np.isin(level,[0,1,2]).all() and (level==2).any()
        assert np.allclose(v,(2.**(2-level)/n)**3,rtol=1.e-8,atol=0.)
        assert np.isfinite(psi).all() and np.isfinite(alpha).all()
        point = x.copy()
        if translate:
            point[:,0] -= t
        elif t!=end:
            u = {"3Ddeformation":E.v0_deformation,"3Dshear":E.v0_shear}[flow]
            point = E.trace_back(point.T.copy(),u,end/np.pi*np.sin(np.pi*t/end),.005).T
        exact = (np.sum((point-center)**2,axis=1)-radius**2)/(2*radius)
        sp = (psi<0)&(exact>=0)
        ls = (psi>=0)&(exact<0)
        band = abs(exact)<1/n
        fine = level==2
        # Same central fit as the uniform analysis, only if all 26
        # neighbours and the center exist on the finest level.
        dense = np.full((n,n,2*n if translate else n),np.nan)
        index = tuple(np.floor(n*x[fine]).astype(int).T[::-1])
        dense[index] = (psi-exact)[fine]
        assert np.isfinite(dense).sum()==fine.sum()
        grad,ok = G.fit_gradient(dense,1/n)
        q = np.linalg.norm(grad,axis=0)[index]
        error = q[ok[index]&np.isfinite(q)&band[fine]]
        assert error.size
        fixed = 0.
        if corr=="materialProjection" and not (grid[0]/"slProjectedFixedGradient").exists():
            assert t==end and geom==name
            fixed = float("nan")
        elif corr=="materialProjection":
            g0 = np.concatenate([read_list(p/"slProjectedFixedGradient",vector=True) for p in grid])
            fixed = np.sqrt((v@np.sum((g0-(x-center)/radius)**2,axis=1))/v.sum())
        v0 = 4*np.pi*radius**3/3
        yield dict(study=case.parent.name,flow=flow,finest=n,ranks=ranks,
                   steps=steps,time=t,meshTime=geom,cells=len(v),fine=int(fine.sum()),
                   exact=int((exact<0).sum()),generated=int(sp.sum()),lost=int(ls.sum()),
                   genFine=v[sp].sum()*n**3,lostFine=v[ls].sum()*n**3,
                   coarseBand=int((band&~fine).sum()),liquid=(v@alpha)/v0,
                   shape=float(row["E_GEOM_ALPHA"])/v0,
                   signed=float(row["E_VOL_ALPHA_SIGNED"])/v0,
                   shapeRel=float(row["E_GEOM_ALPHA_REL"]),
                   bound=float(row["E_BOUND_ALPHA"]),fixedRms=fixed,
                   gradSamples=len(error),gradL1=error.mean(),
                   gradL2=np.sqrt(np.mean(error**2)),seconds=float(row["ELAPSED_CLOCK_TIME"]))


if __name__=="__main__":
    writer=None
    for folder in sys.argv[1:]:
        for row in data(Path(folder)):
            if writer is None:
                writer=csv.DictWriter(sys.stdout,list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
