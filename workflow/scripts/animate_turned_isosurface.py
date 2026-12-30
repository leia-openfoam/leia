#!/usr/bin/env python3
"""animate_turned_isosurface.py CASE_A CASE_B|- OUT.gif [--flow deformation|shear --label-a .. --label-b .. --pad 0.25 --turns 1 --exact-factor 2 --jobs 8]

Animation of the zero level set of the 3D deformation or shear flow, plain (--turns 0) or in the turning frame (velocityModel
rotatingFrame): one or two computed cases with the same mesh (CASE_B = - for one) next to the exact interface.
The exact field: the initial quadratic at the foot of the characteristic of the deformation flow (sl_exact_field.py),
evaluated at y = p + R(-theta) (x - p), theta = 2 pi turns t / T, p on the axis through (0.5 0.5) along z; sampled on
exact-factor times the cells and only within the radius 0.55 of the axis (the material stays within 0.46).
The mesh: cubes of the size 1/N, the box (-pad, 1 + pad)^2 x (0, 1), cell label i + nx (j + ny k).
The iso-surface and the rendering are those of animate_deformation_isosurface.py. No number is read off the animation."""
import sys, os, re, argparse
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E, animate_deformation_isosurface as A
def lattice(N, pad):
    nxy = int(round((1 + 2*pad)*N)); h = 1.0/N; x = -pad + (np.arange(nxy) + .5)*h; z = (np.arange(N) + .5)*h
    Z, Y, X = np.meshgrid(z, x, x, indexing="ij"); return X, Y, Z, nxy
def surface(V, h, origin):
    """As A.surface for an array V[k, j, i] of any shape; origin = the corner of the lattice of the cell centres."""
    nz, ny, nx = V.shape; sl = lambda c: (slice(c[2], nz - 1 + c[2]), slice(c[1], ny - 1 + c[1]), slice(c[0], nx - 1 + c[0]))
    val = [V[sl(c)] for c in A.CORN]; lo = np.minimum.reduce(val); hi = np.maximum.reduce(val); k, j, i = np.nonzero((lo < 0) & (hi >= 0))
    if len(k) == 0: return np.zeros((0, 3, 3))
    base = np.stack([i, j, k], 1); out = []
    for t in A.TETS:
        P = np.stack([(base + A.CORN[v])*h + origin for v in t], 1); S = np.stack([val[v][k, j, i] for v in t], 1)
        o = np.argsort(S >= 0, axis=1, kind="stable"); S = np.take_along_axis(S, o, 1); P = np.take_along_axis(P, o[:, :, None], 1); n = (S < 0).sum(1)
        cut = lambda m, a, b: P[m, a] + (S[m, a]/(S[m, a] - S[m, b]))[:, None]*(P[m, b] - P[m, a])
        tri = []; m = n == 1; tri.append(np.stack([cut(m, 0, 1), cut(m, 0, 2), cut(m, 0, 3)], 1)); m = n == 3; tri.append(np.stack([cut(m, 3, 0), cut(m, 3, 1), cut(m, 3, 2)], 1))
        m = n == 2; a, b, c, d = cut(m, 0, 2), cut(m, 0, 3), cut(m, 1, 3), cut(m, 1, 2); tri += [np.stack([a, b, c], 1), np.stack([a, c, d], 1)]
        ref = [P[m, nn:].mean(1) - P[m, :nn].mean(1) for m, nn in ((n == 1, 1), (n == 3, 3), (n == 2, 2), (n == 2, 2))]
        for T, r in zip(tri, ref):
            nv = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); f = (nv*r).sum(1) < 0; T[f] = T[f][:, ::-1]; out.append(T)
    return np.concatenate(out)
def exact(N, pad, t, T, turns, c, R, v0=E.v0_deformation):
    X, Y, Z, nxy = lattice(N, pad); th = 2*np.pi*turns*t/T; dx, dy = X - .5, Y - .5
    yx = .5 + np.cos(th)*dx + np.sin(th)*dy; yy = .5 - np.sin(th)*dx + np.cos(th)*dy; near = dx*dx + dy*dy < 0.55**2
    P = np.stack([yx[near], yy[near], Z[near]]); s = (T/np.pi)*np.sin(np.pi*t/T)
    P0 = E.trace_back(P, v0, s, 0.01) if abs(s) > 1e-12 else P
    d = P0 - c.reshape(3, 1); pe = np.ones(X.shape); pe[near] = ((d*d).sum(0) - R*R)/(2*R); return pe
def frame(a):
    ca, cb, ta, tb, la, lb, T, N, pad, turns, fac, c, R, png, flow = a; v0 = E.v0_shear if flow == "shear" else E.v0_deformation
    X, Y, Z, nxy = lattice(N, pad); h = 1/N; org = np.array([-pad + .5*h, -pad + .5*h, .5*h]); tf = float(ta)
    NE = fac*N; he = 1/NE; pe = exact(NE, pad, tf, T, turns, c, R, v0); oe = np.array([-pad + .5*he, -pad + .5*he, .5*he]); ve = (pe < 0).mean()
    panels = []
    for case, tt, lab, col in ((ca, ta, la, "#f47230"), (cb, tb, lb, "#6a4ce2")):
        if case == "-": continue
        p = G.read_scalar(f"{case}/{tt}/psi").reshape(N, nxy, nxy); panels.append((p, h, org, col, f"{lab}: liquid cells / exact {(p < 0).mean()/ve:.2f}"))
    panels.append((pe, he, oe, "#8a8a8a", f"exact interface (sampled on {NE} cells for each unit length)"))
    fig = plt.figure(figsize=(5.2*len(panels), 5.6), dpi=80)
    for n, (V, hh, oo, col, lab) in enumerate(panels):
        ax = fig.add_subplot(1, len(panels), n + 1, projection="3d"); A.draw(ax, surface(V, hh, oo), col, lab); ax.set_xlim(-pad, 1 + pad); ax.set_ylim(-pad, 1 + pad); ax.set_zlim(0, 1); ax.set_box_aspect((1 + 2*pad, 1 + 2*pad, 1)); ax.title.set_fontsize(12)
        ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
    fig.suptitle(f"{flow} flow{' in the turning frame' if turns else ''}, N = {N}:   t = {tf:.2f}  (t/T = {tf/T:.2f})", fontsize=14)
    fig.subplots_adjust(left=0, right=1, bottom=0.02, top=0.9, wspace=0); fig.savefig(png); plt.close(fig); return png
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("case_a"); ap.add_argument("case_b"); ap.add_argument("out"); ap.add_argument("--label-a", default="without extension"); ap.add_argument("--label-b", default="with extension")
    ap.add_argument("--flow", default="deformation"); ap.add_argument("--pad", type=float, default=0.25); ap.add_argument("--turns", type=float, default=1.0); ap.add_argument("--exact-factor", type=int, default=2); ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args(); ca, cb = a.case_a.rstrip("/"), a.case_b.rstrip("/")
    fs = open(f"{ca}/system/fvSolution").read(); c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float); R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    T = float(re.search(r"^endTime\s+([0-9.eE+-]+)\s*;", open(f"{ca}/system/controlDict").read(), re.M).group(1))
    times = lambda q: sorted([d for d in os.listdir(q) if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{q}/{d}/psi")], key=float)
    ta = times(ca); tb = times(cb) if cb != "-" else ta; n = min(len(ta), len(tb)); size = G.read_scalar(f"{ca}/{ta[0]}/psi").size; N = round((size/(1 + 2*a.pad)**2)**(1/3))
    assert max(abs(float(x) - float(y)) for x, y in zip(ta[:n], tb[:n])) < 0.02, "the written times of the two cases differ"
    fd = a.out + ".frames"; os.makedirs(fd, exist_ok=True)
    jobs = [(ca, cb, ta[k], tb[k], a.label_a, a.label_b, T, N, a.pad, a.turns, a.exact_factor, c, R, f"{fd}/f{k:04d}.png", a.flow) for k in range(n)]
    if a.jobs > 1:
        import multiprocessing as mp
        with mp.Pool(a.jobs) as p: pngs = p.map(frame, jobs)
    else: pngs = [frame(j) for j in jobs]
    from PIL import Image
    im = [Image.open(p).convert("P", palette=Image.ADAPTIVE, colors=128) for p in pngs]
    im[0].save(a.out, save_all=True, append_images=im[1:], duration=[1200] + [140]*(len(im) - 2) + [2500], loop=0, optimize=True)
    print(f"{len(im)} frames, N = {N}, box pad {a.pad}, exact factor {a.exact_factor}, {os.path.getsize(a.out)/1e6:.1f} MB: {a.out}")
if __name__ == "__main__": main()
