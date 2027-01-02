#!/usr/bin/env python3
"""Locate departure errors in the 1/64 cubic translation controls."""
import csv
from pathlib import Path
import numpy as np
import sys
from astra_amr import read_scalar, read_list
from astra_measure import solver


def check(case, ranks):
    with (case/(solver+".csv")).open() as f:
        rows = list(csv.DictReader(f))
    visible = [x for x in rows if float(x["TIME"])>0 and float(x["E_GEOM_ALPHA_REL"])>1e-10]
    print(case.parent.name, "first above 1e-10", visible[0]["TIME"] if visible else "none")
    paths = [case/f"processor{i}" for i in range(ranks)]
    times = sorted([d.name for d in paths[0].iterdir() if (d/"C").is_file() and float(d.name)>0],key=float)
    for name in times:
        t = min((float(x["TIME"]) for x in rows),key=lambda a:abs(a-float(name)))
        assert abs(t-float(name))<1e-5
        folders = [p/name for p in paths]
        coords = [read_list(p/"C",vector=True) for p in folders]
        x = np.concatenate(coords)
        def scalar(key):
            return np.concatenate([read_scalar(p/key,len(y)) for p,y in zip(folders,coords)])
        v, psi = scalar("V"), scalar("psi")
        ex = (np.sum((x-[.5+t,.5,.5])**2,axis=1)-.15**2)/.3
        def rms(err,mask):
            return np.sqrt(np.dot(err[mask]**2,v[mask])/v[mask].sum())
        layers = {"all":v>0,"band":abs(ex)<1/64,"wall":x[:,0]>2-1/64,
                  "inlet":x[:,0]<1/64,"coarse":v>1.1*(1/64)**3}
        errors = {"psi":psi-ex}
        if (folders[0]/"slProjectedGap").exists():
            d = np.concatenate([read_list(p/"slProjectedDisplacement",vector=True) for p in folders])
            errors["disp"] = np.linalg.norm(d+[t,0,0],axis=1)
            errors["gap"] = scalar("slProjectedGap")
            errors["offset"] = scalar("slProjectedOffset")
        outlet = np.abs(x[:,0]+.5*np.cbrt(v)-2) < 1e-9
        side = np.rint(64*np.cbrt(v[outlet])).astype(int)
        assert np.isin(side,[1,2,4]).all() and np.sum(side**2)==64**2
        print(name, "cells",len(x),"face width in h",np.unique(side),
              "count |psi-ex| > 1e-8",np.count_nonzero(abs(psi-ex)>1e-8))
        for key,err in errors.items():
            print(key, *(f"{group}={rms(err,mask):.5g}" for group,mask in layers.items() if mask.any()))
        active = abs(psi-ex)>1e-8
        if active.any():
            print("physical error volume by 1/4 unit in x",
                  " ".join(f"{z:.4g}" for z in np.histogram(x[active,0],bins=8,range=(0,2),
                                                            weights=v[active])[0]))


if __name__=="__main__":
    for raw in sys.argv[1:]:
        arm,ranks = raw.split(":")
        check(Path("studies/slAmr")/f"astraAmr{arm}Translation{ranks}M4"/"3Dtranslation_00001",int(ranks))
