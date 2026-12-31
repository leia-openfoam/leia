#!/usr/bin/env python3
"""liquid_components.py CASE TIME [FIELD [THRESHOLD]]: connected components of the liquid of one written time.

FIELD alpha (default, liquid = alpha > THRESHOLD, default 1e-6) or psi (liquid = psi < 0). Uniform cubes, serial
field. Components by face neighbours (and, second line, by face, edge and corner neighbours). For each component:
cells, volume (sum of alpha, or the cell count for psi) over the volume of all liquid, the centre and the bounding box.
Then the same for the exact field of sl_exact_field.py on the same cells (psi_exact < 0), for comparison, and one line
TOPOLOGY for the computed and for the exact liquid (STATUS.md 11.52 item 19): the liquid and the gas components by face
neighbours, the cells of the largest liquid component, and the Euler characteristic of the union of the liquid cells
as a cubical complex. numpy only."""
import sys, os, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E
case, t = sys.argv[1].rstrip("/"), sys.argv[2]; field = sys.argv[3] if len(sys.argv) > 3 else "alpha"; thr = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
v = G.read_scalar(f"{case}/{t}/{field}"); N = round(v.size**(1/3)); v = v.reshape(N, N, N)
liq = v > thr if field != "psi" else v < 0; w = np.where(liq, v, 0.) if field != "psi" else liq.astype(float)
def components(liq, corners):
    lab = np.where(liq, np.arange(liq.size).reshape(liq.shape) + 1, 0)
    sh = [(a, s) for a in range(3) for s in (1, -1)]
    while True:
        new = lab.copy()
        if corners:
            for ax in range(3): new = np.maximum(new, np.maximum(np.roll(new, 1, ax), np.roll(new, -1, ax)))     # separable: the 3x3x3 block
        else:
            for a, s in sh: new = np.maximum(new, np.roll(lab, s, a))
        new = np.where(liq, new, 0)
        if (new == lab).all(): return lab
        lab = new
def report(liq, w, name):
    for corners in (False, True):
        lab = components(liq, corners); ids, cnt = np.unique(lab[lab > 0], return_counts=True); vol = np.array([w[lab == i].sum() for i in ids]); o = np.argsort(-vol)
        print(f"{name}, {'face, edge and corner' if corners else 'face'} neighbours: {len(ids)} components; volume shares " + " ".join(f"{x:.4f}" for x in vol[o][:8]/vol.sum()) + (" ..." if len(ids) > 8 else "") + f"; cells {' '.join(str(c) for c in cnt[o][:8])}; all but the largest: {1 - vol[o][0]/vol.sum():.4f} of the volume in {len(ids) - 1} components")
        if corners:
            for i in ids[o][1:6]:
                k = np.argwhere(lab == i); print(f"    component of {len(k)} cells: centre (x y z) = {(k.mean(0)[::-1] + .5)/N}, extent in cells (x y z) = {(k.max(0) - k.min(0) + 1)[::-1]}")
report(liq, w, f"N {N}, t {t}, computed {field}")
fs = open(f"{case}/system/fvSolution").read(); c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float); R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
T = float(re.search(r"^endTime\s+([0-9.eE+-]+)\s*;", open(f"{case}/system/controlDict").read(), re.M).group(1))
# the flow of the exact field: the case selects it, as in sl_exact_field.py (the deformation flow unless the path or the
# velocity model names the shear flow)
shear = "shear" in os.path.basename(os.path.dirname(case)).lower() or "shear" in case.lower() or re.search(r"type\s+shear", fs) is not None
le = E.exact_field(N, float(t), T, E.v0_shear if shear else E.v0_deformation, "quadraticSphere", c, R, 0.005) < 0; report(le, le.astype(float), "exact psi < 0 on the same cells")


def topology(liq):
    """Liquid and gas components by face neighbours, the cells of the largest liquid component, and the Euler
    characteristic of the union of the liquid cells as a cubical complex: vertices - edges + faces - cells
    (1 for one body without a handle or a cavity; a further body adds 1, a handle subtracts 1, a cavity adds 1)."""
    lab = components(liq, False); ids, cnt = np.unique(lab[lab > 0], return_counts=True)
    gas = components(~liq, False); ng = len(np.unique(gas[gas > 0]))
    p = np.pad(liq, 1)
    faces = sum(int((np.take(p, range(1, p.shape[a]), a) | np.take(p, range(0, p.shape[a] - 1), a))[tuple(slice(1, -1) if b != a else slice(None) for b in range(3))].sum()) for a in range(3))
    edges = 0
    for a in range(3):          # edges along the axis a: one of the four cells around them is liquid
        b, d = [x for x in range(3) if x != a]
        q = p
        q = np.take(q, range(1, q.shape[b]), b) | np.take(q, range(0, q.shape[b] - 1), b)
        q = np.take(q, range(1, q.shape[d]), d) | np.take(q, range(0, q.shape[d] - 1), d)
        edges += int(q[tuple(slice(1, -1) if x == a else slice(None) for x in range(3))].sum())
    q = p
    for a in range(3): q = np.take(q, range(1, q.shape[a]), a) | np.take(q, range(0, q.shape[a] - 1), a)
    vertices = int(q.sum()); cells = int(liq.sum())
    return len(ids), ng, int(cnt.max()) if len(cnt) else 0, cells, vertices - edges + faces - cells


for name, f in (("computed", liq), ("exact", le)):
    print("TOPOLOGY %s N %d t %s: liquid components %d, gas components %d, largest liquid component %d of %d cells, Euler characteristic %d" % ((name, N, t) + topology(f)))
