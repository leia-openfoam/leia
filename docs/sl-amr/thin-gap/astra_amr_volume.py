#!/usr/bin/env python3
"""Read blastAMR deformation fields against forward material quadrature.

Usage: astra_amr_volume.py TIME HISTOGRAM CASE [CASE ...]
Generate HISTOGRAM for the same TIME on the finest grid with astra_volume.
The comparison integrates over actual cells, adding all bins in each cube.
"""
import csv
from itertools import product
from pathlib import Path
import sys
import numpy as np
from astra_amr import data, read_list, read_scalar


def bins(hist,x,v):
    n = len(hist)
    side = np.rint(n*np.cbrt(v)).astype(int)
    start = n*x-side[:,None]/2
    assert np.allclose(start,np.rint(start),rtol=0,atol=1.e-6)
    start = np.rint(start).astype(int)
    assert (start>=0).all() and (start+side[:,None]<=n).all()
    assert np.isin(side,(1,2,4)).all()
    filled = np.zeros_like(hist,dtype=bool)
    count = np.zeros(len(x),dtype=np.uint64)
    for length in (1,2,4):
        mask = side==length
        if not mask.any():
            continue
        origin = start[mask]
        for offset in product(range(length),repeat=3):
            idx = tuple((origin+offset).T[::-1])
            filled[idx] = True
            count[mask] += hist[idx]
    assert filled.all() and (side**3).sum()==n**3 and count.sum()==hist.sum()
    return count


def compare(case,t,n,counts):
    for j,r in enumerate(data(case)):
        assert r['flow']=='3Ddeformation' and r['finest']==n
        assert abs(r['time']-(3. if j else t))<1.e-6
        procs = ([case] if r['ranks']==1 else
                 [case/f"processor{i}" for i in range(r['ranks'])])
        dirs = [d for d in procs[0].iterdir() if (d/"psi").exists()]
        label = min(dirs,key=lambda d:abs(float(d.name)-r['time'])).name
        x,v,a=[],[],[]
        for proc in procs:
            d=proc/r["meshTime"]
            x.append(read_list(d/"C",vector=True))
            v.append(read_scalar(d/"V",len(x[-1])))
            a.append(read_scalar(proc/label/"alpha",len(x[-1])))
        vol = np.concatenate(v)
        cell = bins(counts[j],np.concatenate(x),vol)
        actual = np.concatenate(a)*vol/(4*np.pi*.15**3/3)
        assert abs(actual.sum()-r['liquid'])<1.e-10
        diff = actual-cell/cell.sum()
        yield dict(study=r['study'],finest=n,time=r['time'],cells=r['cells'],
                   samples=cell.sum(),volume=actual.sum(),
                   excess=np.maximum(diff,0).sum(),missing=np.maximum(-diff,0).sum(),
                   shape=np.abs(diff).sum(),signed=diff.sum())


if __name__=="__main__":
    t=float(sys.argv[1])
    path=Path(sys.argv[2])
    n=int(path.stem.split("-")[-1])
    counts=np.fromfile(path,dtype=np.uint64).reshape((2,n,n,n))
    assert counts[0].sum()==counts[1].sum() and counts[0].sum()>0
    writer=None
    for folder in sys.argv[3:]:
        for row in compare(Path(folder),t,n,counts):
            if writer is None:
                writer=csv.DictWriter(sys.stdout,list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
