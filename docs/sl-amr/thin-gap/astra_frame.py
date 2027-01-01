#!/usr/bin/env python3
"""Read clamped frame A diagnostics from astra_frame.cpp."""
import sys
import numpy as np
from astra_graph import estimates
from astra_shear import shape


def read(n, prefix):
    cells = n**3*(4*np.pi/3)*.15**3
    for name in ("half", "end"):
        a = np.fromfile(prefix+"-"+name+".bin").reshape((6,n,n,n))
        assert np.isfinite(a).all()
        ref = a[0]
        truth = shape(ref)
        print(n, name, "exact", (ref<0).sum(), "reference", truth.sum()/cells)
        tests = {"plain":a[1]}
        for key, p in estimates(a[2], a[3:]):
            if key in ("direct","map","pair","scalarFit"):
                tests[key] = p
        for key, p in tests.items():
            error = (shape(p)-truth)/cells
            g = ((p < 0) & (ref >= 0)).sum()
            lost = ((p >= 0) & (ref < 0)).sum()
            print(n, name, key, g, lost, "shape", round(np.abs(error).sum(),7),
                  "signed", round(error.sum(),7), "missing", round(np.maximum(-error,0).sum(),7))


if __name__ == "__main__":
    read(int(sys.argv[1]), sys.argv[2])
