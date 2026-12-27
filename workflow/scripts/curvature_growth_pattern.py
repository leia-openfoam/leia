#!/usr/bin/env python3
"""Where on a resting droplet does the curvature error grow (STATUS 11.49 item 116).

usage: curvature_growth_pattern.py CASE_DIR [--ref TIME] [--radius R] [--kappa K]

Reads the reconstructed ascii fields kappaStableFootFace and alpha.water of a uniform hexahedral
case. e = face curvature on the force faces (alpha differs across the face) minus the same field at the time
--ref (default: the first written time). Prints for every later time the L2 norm of e, the growth rate, the correlation with the state
before, the share of sum(e^2) by the direction of the normal against the share of the faces, the largest
values, and the correlation of e over the distance along the sphere in cells (4 times its first zero is about the wavelength).
"""
import argparse, os, re
import numpy as np

def body(path):
    return open(path, "rb").read()

def internal(path):
    b = body(path); i = b.index(b"internalField"); j = b.index(b"(", i)
    n = int(b[i:j].split()[-1]); k = b.index(b")", j)
    v = np.array(b[j + 1:k].split(), dtype=float); assert v.size == n, path
    return v

def listfile(path, vector=False):
    b = body(path); b = b[b.index(b"}") + 1:]
    m = re.search(rb"\n(\d+)\s*\n\(", b); n = int(m.group(1)); s = b[m.end():b.rindex(b")")]
    if vector:
        return np.array(s.replace(b"(", b" ").replace(b")", b" ").split(), dtype=float).reshape(n, 3)
    return np.array(s.split(), dtype=int)

a = argparse.ArgumentParser(); a.add_argument("case"); a.add_argument("--ref"); a.add_argument("--radius", type=float, default=1e-3)
a.add_argument("--kappa", type=float, default=2000.0); a = a.parse_args()
P = a.case + "/constant/polyMesh/"
pts = listfile(P + "points", True); nb = listfile(P + "neighbour"); ow = listfile(P + "owner")[:nb.size]
b = body(P + "faces"); b = b[b.index(b"}") + 1:]; m = re.search(rb"\n(\d+)\s*\n\(", b)
f = np.array(re.findall(rb"4\((\d+) (\d+) (\d+) (\d+)\)", b[m.end():])[:nb.size], dtype=int)
h = np.sqrt(np.linalg.norm(np.cross(pts[f[0, 2]] - pts[f[0, 0]], pts[f[0, 3]] - pts[f[0, 1]])) / 2)
times = sorted((t for t in os.listdir(a.case) if re.fullmatch(r"[0-9.e-]+", t) and os.path.exists(f"{a.case}/{t}/kappaStableFootFace")), key=float)
cen = pts.mean(0); ref = a.ref; prev = None
K = {}
for t in times:
    al = internal(f"{a.case}/{t}/alpha.water"); K[t] = (internal(f"{a.case}/{t}/kappaStableFootFace"), al[ow] != al[nb])
ref = ref or times[0]
on = np.logical_and.reduce([v[1] for v in K.values()]); xf = pts[f[on]].mean(1); r = xf - cen; n = r / np.linalg.norm(r, axis=1)[:, None]
s = np.sort(np.abs(n), axis=1)[:, ::-1]
ang = np.degrees(np.arccos(np.clip(np.stack([s[:, 0], (s[:, 0] + s[:, 1]) / 2**.5, s.sum(1) / 3**.5], 1), -1, 1)))
near = np.where(ang.min(1) < 12, ang.argmin(1), 3); names = ("axis", "faceDiag", "spaceDiag", "between")
print(f"case {a.case}\nh {h:.4e} R/h {a.radius/h:.2f} force faces {on.sum()} reference time {ref}; share of the faces:", {q: round(float((near == i).mean()), 3) for i, q in enumerate(names)})
arc = a.radius / h * np.arccos(np.clip(n @ n.T, -1, 1)); iu = np.triu_indices(len(n), 1); d = arc[iu]; bins = np.arange(0, 13.0); ib = np.digitize(d, bins)
for t in times:
    raw = K[t][0][on] - abs(a.kappa) * np.sign(K[t][0][on].mean()); e = K[t][0][on] - K[ref][0][on]; l2 = np.sqrt((e**2).mean())
    line = f"t {float(t)*1e3:6.2f} ms raw L2 {np.sqrt((raw**2).mean()):.3e} e L2 {l2:.3e}"
    if t == ref or l2 == 0:
        print(line); continue
    if prev is not None and prev[1] > 0:
        c = float((e * prev[2]).mean() / l2 / prev[1]); line += f" growth {np.log(l2/prev[1])/(float(t)-float(prev[0])):.0f} 1/s corr {c:.3f}"
    prev = (t, l2, e); print(line)
    print("    share of e^2:", {q: round(float((e[near == i]**2).sum() / (e**2).sum()), 3) for i, q in enumerate(names)}, "in the largest 5 % of the faces:", round(float(np.sort(e**2)[::-1][:len(e)//20].sum() / (e**2).sum()), 3))
    p = np.outer(e, e)[iu] / l2**2; cnt = np.bincount(ib, minlength=14); q = np.bincount(ib, weights=p, minlength=14)
    print("    correlation over arc, cells 0-1 .. 11-12:", " ".join(f"{q[i]/max(cnt[i],1):+.2f}" for i in range(1, 13)))
    for j in np.argsort(-np.abs(e))[:4]:
        print(f"    max e {e[j]:+.3e} normal ({n[j,0]:+.3f} {n[j,1]:+.3f} {n[j,2]:+.3f}) distance {(np.linalg.norm(r[j])-a.radius)/h:+.2f} h")
