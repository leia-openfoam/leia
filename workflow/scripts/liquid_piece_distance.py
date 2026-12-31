#!/usr/bin/env python3
"""liquid_piece_distance.py CASE TIME: how far the small liquid pieces are from the largest one, in cell layers (STATUS.md 11.54).

The liquid is psi < 0 of one written time (uniform cubes, serial field). Components by face neighbours. The layers are
those of the band of the velocity extension: layer 0 = the cells that share a point with the largest component, layer k
= the point neighbours of layer k - 1. For every other component: its smallest layer. Printed: the count of pieces and
of their cells by layer (1 to 3, 4 to 6, 7 to 8, above 8). A piece above layer 8 lies outside a band of 8 layers around
the largest body. numpy only."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G
case, t = sys.argv[1].rstrip("/"), sys.argv[2]
v = G.read_scalar(f"{case}/{t}/psi"); N = round(v.size**(1/3)); liq = (v.reshape(N, N, N) < 0)


def shifted(a, ax, s, fill):
    out = np.full_like(a, fill); sl = [slice(None)]*3; sr = [slice(None)]*3
    if s > 0: sl[ax] = slice(1, None); sr[ax] = slice(None, -1)
    else: sl[ax] = slice(None, -1); sr[ax] = slice(1, None)
    out[tuple(sl)] = a[tuple(sr)]; return out


lab = np.where(liq, np.arange(liq.size).reshape(liq.shape) + 1, 0)
while True:
    new = lab.copy()
    for ax in range(3):
        for s in (1, -1): new = np.maximum(new, shifted(lab, ax, s, 0))
    new = np.where(liq, new, 0)
    if (new == lab).all(): break
    lab = new
ids, counts = np.unique(lab[lab > 0], return_counts=True)
big = ids[np.argmax(counts)]
layer = np.where(lab == big, 0, -1)
k = 0
while (layer < 0).any() and k < 3*N:
    k += 1
    reach = layer >= 0
    for ax in range(3): reach = reach | shifted(reach, ax, 1, False) | shifted(reach, ax, -1, False)   # separable: the 3x3x3 block
    layer = np.where((layer < 0) & reach, k, layer)
bins = (("1 to 3", 1, 3), ("4 to 6", 4, 6), ("7 to 8", 7, 8), ("above 8", 9, 10**9))
res = {b[0]: [0, 0] for b in bins}
for i, n in zip(ids, counts):
    if i == big: continue
    d = int(layer[lab == i].min())
    for name, lo, hi in bins:
        if lo <= d <= hi: res[name][0] += 1; res[name][1] += int(n)
print("PIECES N %d t %s: largest body %d cells, other pieces %d with %d cells; by the layer of the piece from the largest body: " % (
      N, t, int(counts.max()), len(ids) - 1, int(counts.sum() - counts.max()))
      + "; ".join("%s: %d pieces, %d cells" % (name, res[name][0], res[name][1]) for name, _, _ in bins))
