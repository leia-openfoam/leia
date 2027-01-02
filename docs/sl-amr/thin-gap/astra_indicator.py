#!/usr/bin/env python3
"""Separate sign mistakes from phase error with the same indicator."""
from pathlib import Path
import sys
import numpy as np
from astra_graph import indicator


def run(n,root,m):
    counts=np.fromfile(root/f"astra-exact{m}-{n}.bin",dtype=np.uint64).reshape((2,n,n,n))
    scale=n**3*4*np.pi*.15**3/3
    for j,time in enumerate(("half","end")):
        exact,plain=np.fromfile(root/f"astra-plain-{n}-{time}.bin").reshape((2,n,n,n))
        check,project,_,db=np.fromfile(root/f"astra-projectFlux-{n}-d-{time}.bin").reshape((4,n,n,n))
        assert np.array_equal(exact<0,check<0)
        ref=counts[j].T/counts[j].sum()
        for key,p in (("trace",exact),("plain",plain),("tensor",project+db),("projection",project)):
            a=indicator(p)/scale
            gen,loss=np.maximum(a-ref,0),np.maximum(ref-a,0)
            wrong=(p<0)!=(exact<0)
            outside=(ref==0)
            # On cut cells the two signed errors cannot cancel locally.
            print(n,time,key,*["%.6f"%v for v in (a.sum(),gen.sum(),loss.sum(),
                gen[wrong].sum(),loss[wrong].sum(),gen[outside].sum(),
                gen[~wrong].sum(),loss[~wrong].sum())])


if __name__=="__main__":
    print("N time estimate volume excess missing excessWrong missingWrong emptyBins excessCorrect missingCorrect")
    for n in (32,64,128):
        run(n,Path(sys.argv[1]),int(sys.argv[2]))
