#!/usr/bin/env python3
"""Cut the block of cells around the zero level set out of an ASCII OpenFOAM field on one uniform blockMesh block (x fastest).

    extract_interface_block.py <out.npz> <N> <name>=<psi file> [...]      (cells per unit length N, unit cube N^3)
Keys of the archive: <name> (float32, index [z, y, x]), <name>_lo (first cell index x, y, z of the block), N. Three cells of margin.
Cells more than three cells away from the interface hold +1 or -1 (the sign of the field): no interface passes there and the archive compresses.
The archive holds the interface to single precision and is small enough for the repository (make_sl_amr_interface_figure.py)."""
import re
import sys

import numpy as np

out, N = sys.argv[1], int(sys.argv[2])
data = {"N": N}
for a in sys.argv[3:]:
    name, path = a.split("=", 1)
    with open(path) as f:
        t = f.read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
    assert int(m.group(1)) == N**3, "%s has %s values" % (path, m.group(1))
    v = np.array(t[m.end():t.index(")", m.end())].split(), dtype=np.float64).reshape(N, N, N)
    s = v < 0
    e = np.zeros_like(s)                       # cells next to a change of the sign
    for ax in range(3):
        d = np.diff(s, axis=ax)
        lo = [slice(None)]*3; hi = [slice(None)]*3
        lo[ax], hi[ax] = slice(0, -1), slice(1, None)
        e[tuple(lo)] |= d; e[tuple(hi)] |= d
    ix = np.nonzero(e)
    near = np.pad(e, 3)
    near = np.lib.stride_tricks.sliding_window_view(near, (7, 7, 7)).any((3, 4, 5))
    v = np.where(near, v, np.where(s, -1.0, 1.0))
    lo = [max(0, int(i.min()) - 3) for i in ix]; hi = [min(N, int(i.max()) + 4) for i in ix]
    b = v[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]].astype(np.float32)
    data[name], data[name + "_lo"] = b, np.array(lo[::-1])
    print(name, "block", b.shape, "first cell", lo[::-1], "cells at the interface", int(e.sum()))
np.savez_compressed(out, **data)
