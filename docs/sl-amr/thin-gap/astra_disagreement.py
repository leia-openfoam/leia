#!/usr/bin/env python3
"""Read the signs of both projected estimates. No use in transport."""
from pathlib import Path
import numpy as np
import sys


def count(file,n):
    exact,p,m,db = np.fromfile(file).reshape((4,n,n,n))
    b = p+db
    assert np.isfinite(b).all() and np.isfinite(m).all()
    for key,want in (("G",False),("L",True)):
        rows = (exact<0)==want
        bad_b = (b<0)!=want
        bad_m = (m<0)!=want
        bad_p = (p<0)!=want
        assert not (rows&bad_p&~bad_b&~bad_m).any()
        assert not (rows&~bad_p&bad_b&bad_m).any()
        print(n,file.stem.split("-")[-1],key,(rows&bad_p).sum(),
              (rows&bad_b&bad_m).sum(),(rows&bad_p&bad_b&~bad_m).sum(),
              (rows&bad_p&~bad_b&bad_m).sum(),(rows&bad_b&~bad_m).sum(),(rows&~bad_b&bad_m).sum())


if __name__=="__main__":
    print("N time error P common fromB fromM onlyB onlyM")
    for n in (32,64,128):
        for t in ("half","end"):
            count(Path(sys.argv[1])/f"astra-projectFlux-{n}-d-{t}.bin",n)
