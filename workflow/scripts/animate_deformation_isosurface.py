#!/usr/bin/env python3
"""animate_deformation_isosurface.py CASE OUT.gif [--exact-n 128] [--jobs 8] [--every 1]

Animation of the zero level set of a reversed prescribed flow (deformation or shear, uniform cubes): the computed
level set of the case (every written time with a serial psi) next to the exact interface at the same time.
The exact field is the initial quadratic at the foot of the characteristic (sl_exact_field.py), sampled on
--exact-n cells for each direction, so that the exact sheet is resolved where the computed mesh does not resolve it.
The iso-surface: marching tetrahedra on the lattice of the cell centres (six tetrahedra for each cube), numpy only.
Rendering: matplotlib, one PNG for each time (in OUT.frames/), then one GIF with Pillow. No number is read off
this animation; it shows where and when the interface changes its topology."""
import sys, os, re, json, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E
CORN = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)])   # (i, j, k) of the cube corners
TETS = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]                # around the diagonal 0-6
def surface(V, h):
    """Triangles (M, 3, 3) of the zero set of V[k, j, i] at the cell centres, oriented from V < 0 to V > 0."""
    N = V.shape[0]; sl = lambda c: (slice(c[2], N - 1 + c[2]), slice(c[1], N - 1 + c[1]), slice(c[0], N - 1 + c[0]))
    val = [V[sl(c)] for c in CORN]; lo = np.minimum.reduce(val); hi = np.maximum.reduce(val); k, j, i = np.nonzero((lo < 0) & (hi >= 0))
    if len(k) == 0: return np.zeros((0, 3, 3))
    base = np.stack([i, j, k], 1); out = []
    for t in TETS:
        P = np.stack([(base + CORN[v] + .5)*h for v in t], 1); S = np.stack([val[v][k, j, i] for v in t], 1)       # (M, 4, 3), (M, 4)
        o = np.argsort(S >= 0, axis=1, kind="stable"); S = np.take_along_axis(S, o, 1); P = np.take_along_axis(P, o[:, :, None], 1); n = (S < 0).sum(1)
        cut = lambda m, a, b: P[m, a] + (S[m, a]/(S[m, a] - S[m, b]))[:, None]*(P[m, b] - P[m, a])
        tri = []
        m = n == 1; tri.append(np.stack([cut(m, 0, 1), cut(m, 0, 2), cut(m, 0, 3)], 1))
        m = n == 3; tri.append(np.stack([cut(m, 3, 0), cut(m, 3, 1), cut(m, 3, 2)], 1))
        m = n == 2; a, b, c, d = cut(m, 0, 2), cut(m, 0, 3), cut(m, 1, 3), cut(m, 1, 2); tri += [np.stack([a, b, c], 1), np.stack([a, c, d], 1)]
        ref = []                                                                                                    # direction from the inside to the outside
        for m, nn in ((n == 1, 1), (n == 3, 3), (n == 2, 2), (n == 2, 2)): ref.append(P[m, nn:].mean(1) - P[m, :nn].mean(1))
        for T, r in zip(tri, ref):
            nv = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); f = (nv*r).sum(1) < 0; T[f] = T[f][:, ::-1]; out.append(T)
    return np.concatenate(out)
LIGHT = np.array([-0.4, -0.6, 0.7]); LIGHT /= np.linalg.norm(LIGHT)
def draw(ax, T, colour, title):
    if len(T):
        nv = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); nv /= np.maximum(np.linalg.norm(nv, axis=1), 1e-300)[:, None]
        s = 0.45 + 0.55*np.abs(nv@LIGHT); col = np.clip(np.array(matplotlib.colors.to_rgb(colour))[None]*s[:, None], 0, 1)
        ax.add_collection3d(Poly3DCollection(T, facecolors=col, edgecolors="none", linewidths=0))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_zlim(0, 1); ax.set_box_aspect((1, 1, 1)); ax.view_init(elev=22, azim=-58)
    ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1]); ax.set_zticks([0, .5, 1]); ax.tick_params(labelsize=9); ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
    ax.set_title(title, fontsize=14)
def frame(a):
    case, t, T, N, NE, v0, c, R, png = a
    psi = G.read_scalar(f"{case}/{t}/psi").reshape(N, N, N); tf = float(t)
    pe = E.exact_field(NE, tf, T, v0, "quadraticSphere", c, R, 0.005) if tf > 0 else G.exact("quadraticSphere", np.stack(np.meshgrid(*[(np.arange(NE) + .5)/NE]*3, indexing="ij")[::-1]), c, R)[0]
    fig = plt.figure(figsize=(10.4, 5.4), dpi=90)
    draw(fig.add_subplot(1, 2, 1, projection="3d"), surface(psi, 1/N), "#f47230", f"level set, N = {N}")
    draw(fig.add_subplot(1, 2, 2, projection="3d"), surface(pe, 1/NE), "#8a8a8a", f"exact interface (sampled on {NE} cells)")
    vol = (psi < 0).mean()/max((pe < 0).mean(), 1e-300)
    fig.suptitle(f"t = {tf:.2f}  (t/T = {tf/T:.2f})      cells with psi < 0, computed / exact: {vol:.2f}", fontsize=14)
    fig.subplots_adjust(left=0, right=1, bottom=0.02, top=0.9, wspace=0); fig.savefig(png); plt.close(fig); return png
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("case"); ap.add_argument("out"); ap.add_argument("--exact-n", type=int, default=128); ap.add_argument("--jobs", type=int, default=8); ap.add_argument("--every", type=int, default=1)
    a = ap.parse_args(); case = a.case.rstrip("/"); name = os.path.basename(case)
    v0 = E.v0_deformation if "deformation" in name.lower() else E.v0_shear
    fs = open(f"{case}/system/fvSolution").read(); c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float); R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    T = float(re.search(r"^endTime\s+([0-9.eE+-]+)\s*;", open(f"{case}/system/controlDict").read(), re.M).group(1))
    times = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{case}/{d}/psi")], key=float)[::a.every]
    N = round(G.read_scalar(f"{case}/{times[0]}/psi").size**(1/3)); fd = a.out + ".frames"; os.makedirs(fd, exist_ok=True)
    jobs = [(case, t, T, N, a.exact_n, v0, c, R, f"{fd}/f{n:04d}.png") for n, t in enumerate(times)]
    if a.jobs > 1:
        import multiprocessing as mp
        with mp.Pool(a.jobs) as p: pngs = p.map(frame, jobs)
    else: pngs = [frame(j) for j in jobs]
    from PIL import Image
    im = [Image.open(p).convert("P", palette=Image.ADAPTIVE, colors=128) for p in pngs]
    im[0].save(a.out, save_all=True, append_images=im[1:], duration=[1200] + [140]*(len(im) - 2) + [2500], loop=0, optimize=True)
    print(f"{len(im)} frames, N = {N}, exact on {a.exact_n}, {os.path.getsize(a.out)/1e6:.1f} MB: {a.out}")
if __name__ == "__main__": main()
