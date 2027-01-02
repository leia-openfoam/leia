#!/usr/bin/env python3
"""psi near the jet at chosen times, in the layout of jetProfiles.npz (input of render_capillary_jet.py).

The values are cut to +-c (a small file), c the largest value within four layers of a change of sign: the drawing reads two layers. A jump to +-1
in place of the cut makes the cubic interpolation of the drawing change its sign there (seen 2027-01-02).

    capillary_jet_snapshots.py <case or directory with the fields psi, constant and case_params.json> out.npz t/T [t/T ...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from capillary_jet_table import Case                                                        # noqa: E402

case = Case(sys.argv[1]); out = {}
w = np.abs(case.y) < 3*case.r0
for m, s in enumerate(sorted(float(a) for a in sys.argv[3:])):
    name = min(case.times, key=lambda t: abs(float(t)/case.t_sigma - s))
    psi = case.field("psi", name)[np.ix_(w, w, np.ones(case.n, bool))]
    n = np.pad(psi < 0, 1, mode="edge"); near = np.zeros(n.shape, bool)
    for ax in range(3):
        c = np.diff(n, axis=ax); lo = [slice(None)]*3; hi = [slice(None)]*3; lo[ax] = slice(0, -1); hi[ax] = slice(1, None)
        near[tuple(lo)] |= c; near[tuple(hi)] |= c
    for _ in range(4):
        g = near.copy()
        for ax in range(3):
            lo = [slice(None)]*3; hi = [slice(None)]*3; lo[ax] = slice(0, -1); hi[ax] = slice(1, None)
            a = g.copy(); g[tuple(lo)] |= a[tuple(hi)]; g[tuple(hi)] |= a[tuple(lo)]
        near = g
    c = np.abs(psi[near[1:-1, 1:-1, 1:-1]]).max(); psi = np.clip(psi, -c, c)
    out.update({f"snap{m}_t": float(name)/case.t_sigma, f"snap{m}_psi": psi.astype(np.float32), f"snap{m}_y": case.y[w]})
    print("t/T %.3f -> %s (%.4f)" % (s, name, float(name)/case.t_sigma))
np.savez_compressed(sys.argv[2], x=case.x, quarter=case.quarter, **out)
