#!/usr/bin/env python3
"""Phase of the interface speed from the flux balance of the cut cells (STATUS 11.49 item 86, 2026-12-27).
  FIT=0|1|2 python3 flux_speed_phase.py <case> <keBudget.csv> <t max ms>       uniform 80^3, R = 1 mm
w_ext, w_flux, w_flux1 of interface_flux_mismatch.py (point speed; -sum alpha_f phi_f/A with a fit along the tangent plane; the same with the
flux at the wetted centroid): their l = 2 parts v/R = c eps' + e eps, and the grid-scale rms of w_flux - w_ext over the interface."""
import csv, os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import interface_flux_mismatch as m
case, bud, tm = sys.argv[1], sys.argv[2], float(sys.argv[3])*1e-3; n = 80; h = m.L/n; R = m.R
pr = sorted([d for d in os.listdir(case) if d.startswith("processor")]); own = m.labels(case + "/constant/polyMesh/owner"); nei = m.labels(case + "/constant/polyMesh/neighbour"); nI = len(nei); o = own[:nI]; dd = nei - o
adr = [(p, m.labels(f"{case}/{p}/constant/polyMesh/cellProcAddressing"), m.labels(f"{case}/{p}/constant/polyMesh/faceProcAddressing"), m.patches(f"{case}/{p}/constant/polyMesh/boundary")) for p in pr]
def one(t):
    ps = np.zeros(n**3); pf = np.zeros(nI)
    for p, ca, fa, pat in adr:
        v, _ = m.body(f"{case}/{p}/{t}/psi"); ps[ca] = v; v, tx = m.body(f"{case}/{p}/{t}/phi"); q = np.zeros(len(fa)); q[:pat[0][2]] = v
        for nm, nf, sf in pat: q[sf:sf + nf] = m.patch_values(tx, nm, nf)
        k = np.abs(fa) - 1 < nI; pf[np.abs(fa[k]) - 1] = q[k]*np.sign(fa[k])
    ph = []
    for d, st in enumerate((1, n, n*n)):
        z = np.zeros(n**3); s = dd == st; z[o[s]] = pf[s]; pad = [(0, 0)]*3; pad[d] = (1, 0); ph.append(np.pad(z.reshape(n, n, n).transpose(2, 1, 0), pad))
    xp, nr, we, wf, wf1 = m.state(ps.reshape(n, n, n).transpose(2, 1, 0), ph, n); F = m.to_dirs(xp, np.stack([we, wf, wf1], 1), h)
    c = np.linalg.lstsq(m.BD[:, :3], F, rcond=None)[0][1]; g = [np.sqrt(np.mean(m.grid_part(F[:, k] - F[:, 0])**2)) for k in (1, 2)]
    return float(t), c, g, np.sqrt(np.mean(F[:, 0]**2))
if __name__ == "__main__":
    ts = sorted([t for t in os.listdir(f"{case}/{pr[0]}") if t[0].isdigit() and 0 < float(t) <= tm and os.path.exists(f"{case}/{pr[0]}/{t}/phi") and os.path.exists(f"{case}/{pr[0]}/{t}/psi")], key=float)
    with Pool(int(os.environ.get("NPROC", 8))) as pool: res = pool.map(one, ts, chunksize=1)
    t = np.array([r[0] for r in res]); V = np.array([r[1] for r in res]); G = np.array([r[2] for r in res]); W = np.array([r[3] for r in res]); r = list(csv.DictReader(open(bud))); T = np.array([float(x["TIME"]) for x in r])
    j = [np.argmin(np.abs(T - x)) for x in t]; k = np.abs(T[j] - t) < 1e-6; eps = np.array([5*float(r[i]["Q20"]) for i in j])/(4*np.pi*R**3*1e-6); t, V, eps = t[k], V[k], eps[k]
    dt = np.median(np.diff(t)); w = 763.; d = np.gradient(eps, t)*(w*dt)/np.sin(w*dt); s = slice(3, -2); M = np.stack([d, eps, eps*d, np.ones_like(d)], 1)[s]
    print("FIT %d, %d states; rms speed %.3e m/s; grid-scale rms of w_flux - w_ext %.2e, w_flux1 - w_ext %.2e m/s" % (m.FIT, len(t), W.mean(), G[:, 0].mean(), G[:, 1].mean()))
    for i, nm in enumerate(("w_ext", "w_flux", "w_flux1")): c = np.linalg.lstsq(M, (V[:, i]/R)[s], rcond=None)[0]; print("  %-8s c %.4f e %+.2f 1/s" % (nm, c[0], c[1]))
