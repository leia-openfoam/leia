#!/usr/bin/env python3
"""History of the per-cell curvature residual of oscillating-droplet runs from the processor fields (STATUS 11.49 item 80,
2026-12-26): rms of kappa R of the cells that hold their closest point about its fit with 1, P2, P4 (KRES of
sl_psi_defect_locate.py), the amplitude of its P2 part, and the rms of the radius about 1, P2, P4, P6, K4, K6, P2 K4 (1e-3 cells).
  python3 curvature_residual_history.py <t ms>,<t ms>,... <name>=<case dir> ...     (nearest stored state; uniform 80^3)"""
import os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr
from interface_flux_mismatch import labels, body, basis
n = 80; h = 7.5e-5; R = 1e-3; ax = (np.arange(n) + .5)*h - n*h/2

def one(a):
    nm, case, tw = a; pr = [d for d in os.listdir(case) if d.startswith("processor")]
    ts = [t for t in os.listdir(f"{case}/{pr[0]}") if t[0].isdigit() and float(t) > 0 and all(os.path.exists(f"{case}/{q}/{t}/psi") for q in pr)]
    t = min(ts, key=lambda x: abs(float(x) - tw)) if ts else None
    if t is None or abs(float(t) - tw) > 1.5e-4: return nm, tw, None
    p = np.zeros(n**3)
    for q in pr:
        v, _ = body(f"{case}/{q}/{t}/psi"); p[labels(f"{case}/{q}/constant/polyMesh/cellProcAddressing")] = v
    p = p.reshape(n, n, n).transpose(2, 1, 0); g = np.sqrt(sum(x*x for x in np.gradient(p, h)))
    i = np.argwhere(np.abs(p) < h*g); i = i[((i > 2) & (i < n - 3)).all(1)]; pc, G, H = clr.fit(p, i, h); s = clr.foot(pc, G, H)
    o = np.abs(s).max(1) <= .5*h*(1 + 1e-9); x = np.stack([ax[i[:, d]] for d in range(3)], 1)[o] + s[o]; r = np.linalg.norm(x, axis=1)
    k = clr.kappa_of(G + np.einsum("nij,nj->ni", H, s), H)[o]*R; B = basis(x/r[:, None]); c = np.linalg.lstsq(B[:, :3], k, rcond=None)[0]
    q = r/h - B @ np.linalg.lstsq(B, r/h, rcond=None)[0]
    return nm, tw, (float(t)*1e3, np.sqrt(np.mean((k - B[:, :3] @ c)**2)), c[1], 1e3*np.sqrt(np.mean(q**2)))

if __name__ == "__main__":
    T = [float(x)*1e-3 for x in sys.argv[1].split(",")]; J = [(*a.split("=", 1), t) for a in sys.argv[2:] for t in T]
    with Pool(min(len(J), 14)) as pool: res = pool.map(one, J)
    print("run        t(ms)   K residual  K(P2)   X(1e-3 cells)")
    for nm, tw, v in res: print("%-9s %7.3f  %s" % (nm, tw*1e3, "-" if v is None else "%.4f  %+.3f  %.2f" % v[1:]))
