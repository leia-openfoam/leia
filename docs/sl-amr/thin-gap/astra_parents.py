#!/usr/bin/env python3
"""Separate the effects of changing the direct and the material-coordinate fit.

Use archived pairFit and pairTensor trajectories from Section 44.
The analytical composition isolates interpolation error. This readout
does not include the common projected wall history of the solver.
"""
from pathlib import Path
import sys
import numpy as np
from astra_graph import indicator, ls_grad


def read(root, n, time, interp):
    path = root/f"astra-graph{n}-pair{interp}-{time}.bin"
    ref, b, *labels = np.fromfile(path).reshape((5,n,n,n))
    m = (np.sum((np.stack(labels)-.35)**2, axis=0)-.15**2)/.3
    return ref, b, m


def compare(root, n):
    counts = np.fromfile(root/f"astra-exact384-{n}.bin", dtype=np.uint64).reshape((2,n,n,n))
    for j, time in enumerate(("half", "end")):
        data = {k: read(root, n, time, k) for k in ("Fit", "Tensor")}
        for source, (ref, b, _) in data.items():
            for interp, (other, _, m) in data.items():
                assert np.array_equal(ref, other)
                weight = 1/(1+np.sum(ls_grad(m)**2, axis=0))
                p = b+weight*(m-b)
                excess = ((ref>=0)&(p<0)).sum()
                lost = ((ref<0)&(p>=0)).sum()
                delta = indicator(p)/(n**3*4*np.pi*.15**3/3)-counts[j].T/counts[j].sum()
                print(n, time, source, interp, excess, lost,
                      f"{np.maximum(delta,0).sum():.6f} {np.maximum(-delta,0).sum():.6f}")


if __name__ == "__main__":
    for size in (32, 64):
        compare(Path(sys.argv[1]), size)
