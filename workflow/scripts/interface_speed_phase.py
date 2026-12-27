#!/usr/bin/env python3
"""Which interface speed is in phase with the velocity that receives the capillary force (STATUS 11.49 item 86, 2026-12-27).
  python3 interface_speed_phase.py <case dir (uniform n^3, psi and phi every 20 steps)> <keBudget.csv> <n> <t max ms>
Per stored state, on the cells next to a sign change of psi: x_p the closest point of the per-cell quadric, n its normal, U = reconstruct(phi)
interpolated trilinearly. Speeds: point = n.U(x_p); hat<a> = the mean of n.U(x_p + s n) over the hat kernel of half width a cells
(five points); u2 of the budget table = the l = 2 part of the face flux on the force faces. Their l = 2 parts v (least squares with
1, P2, P4) are fitted by v/R = c eps' + e eps. The work of the force is conservative if the interface moves with the velocity that
the force acts on, so the smooth capillary source is about (e_u2/c_u2 - e_v/c_v)/2 for the speed v that moves the interface."""
import csv, os, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr
from interface_flux_mismatch import labels, body, patches, patch_values, basis, face_wet
# Dc = -sum_f phi_f mean(alpha)_f (P2_N - P2_P): by summation by parts EXACTLY the velocity conjugate to the l = 2 part of the CSF
# force; Dg = the same with the wetted face fraction of the donor cell's plane (the flux that the mass flux carries); both are
# rates of M2 = sum_c V alpha_c P2(x_c), whose own rate is dM2/dt.
case, bud, n, tm = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])*1e-3; L = 6e-3; h = L/n; R = 1e-3; ax = (np.arange(n) + .5)*h - L/2
pr = sorted([d for d in os.listdir(case) if d.startswith("processor")]); own = labels(case + "/constant/polyMesh/owner"); nei = labels(case + "/constant/polyMesh/neighbour"); nI = len(nei); o = own[:nI]; dd = nei - o
adr = [(p, labels(f"{case}/{p}/constant/polyMesh/cellProcAddressing"), labels(f"{case}/{p}/constant/polyMesh/faceProcAddressing"), patches(f"{case}/{p}/constant/polyMesh/boundary")) for p in pr]
A = [0, .5, 1., 1.5, 2.]
def one(t):
    ps = np.zeros(n**3); pf = np.zeros(nI); al = np.zeros(n**3)
    for p, ca, fa, pat in adr:
        v, _ = body(f"{case}/{p}/{t}/psi"); ps[ca] = v; v, _ = body(f"{case}/{p}/{t}/alpha.water"); al[ca] = v; v, tx = body(f"{case}/{p}/{t}/phi"); q = np.zeros(len(fa)); q[:pat[0][2]] = v
        for nm, nf, sf in pat: q[sf:sf + nf] = patch_values(tx, nm, nf)
        m = np.abs(fa) - 1 < nI; pf[np.abs(fa[m]) - 1] = q[m]*np.sign(fa[m])
    al = al.reshape(n, n, n).transpose(2, 1, 0); q3 = ps.reshape(n, n, n).transpose(2, 1, 0); q3 = q3 if q3[n//2, n//2, n//2] < 0 else -q3
    Xc = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1); rc = np.linalg.norm(Xc, axis=-1); P2 = .5*(3*(Xc[..., 0]/np.maximum(rc, 1e-300))**2 - 1); Dc = Dg = 0.
    gr = np.stack([.5*(np.roll(q3, -1, d) - np.roll(q3, 1, d)) for d in range(3)], -1); mn = (q3 + sum(np.roll(q3, k, d) for d in range(3) for k in (1, -1)))/7
    U = np.zeros((n, n, n, 3))
    for d, st in enumerate((1, n, n*n)):
        z = np.zeros(n**3); s = dd == st; z[o[s]] = pf[s]; z = z.reshape(n, n, n).transpose(2, 1, 0)
        an, pn = np.roll(al, -1, d), np.roll(P2, -1, d); Dc -= (z*.5*(al + an)*(pn - P2)).sum()*-1
        cut = np.argwhere((al != an) | ((al > 0) & (al < 1))); don = cut.copy(); zc = z[tuple(cut.T)]; don[:, d] += (zc < 0); don %= n; D = tuple(don.T); af = np.zeros(len(cut))
        for sd in (1, -1): m = (zc >= 0) if sd > 0 else (zc < 0); af[m] = face_wet(mn[D][m], gr[D][m], d, sd)[0]
        full = .5*(al + an); full[tuple(cut.T)] = af; Dg += (z*full*(pn - P2)).sum(); U[..., d] = .5*(z + np.roll(z, 1, d))/h**2
    p = ps.reshape(n, n, n).transpose(2, 1, 0); p = p if p[n//2, n//2, n//2] < 0 else -p
    sg = p < 0; ch = np.zeros(p.shape, bool)
    for d in range(3): x = sg != np.roll(sg, -1, d); ch |= x | np.roll(x, 1, d)
    I = np.argwhere(ch); pc, g, H = clr.fit(p, I, h); s = clr.foot(pc, g, H); gp = g + np.einsum("nij,nj->ni", H, s); nr = gp/np.linalg.norm(gp, axis=1)[:, None]
    xp = np.stack([ax[I[:, d]] for d in range(3)], 1) + s; ok = np.abs(s).max(1) <= .5*h*(1 + 1e-9); xp, nr = xp[ok], nr[ok]
    def un(x):
        q = (x + L/2)/h - .5; i0 = np.floor(q).astype(int); f = q - i0; u = 0
        for c in range(8):
            k = np.array([c & 1, c >> 1 & 1, c >> 2 & 1]); u = u + np.prod(np.where(k, f, 1 - f), 1)[:, None]*U[tuple((i0 + k).T)]
        return np.einsum("ni,ni->n", u, nr)
    B = basis(xp/np.linalg.norm(xp, axis=1)[:, None])[:, :3]; w = np.linalg.pinv(B); out = []
    for a in A:
        if a == 0: v = un(xp)
        else:
            z = np.array([-2/3, -1/3, 0, 1/3, 2/3]); k = 1 - np.abs(z); k /= k.sum(); v = sum(ki*un(xp + zi*a*h*nr) for ki, zi in zip(k, z))
        out.append((w @ v)[1])
    return float(t), out + [Dc, Dg, (al*P2).sum()*h**3]
if __name__ == "__main__":
    ts = sorted([t for t in os.listdir(f"{case}/{pr[0]}") if t[0].isdigit() and 0 < float(t) <= tm and os.path.exists(f"{case}/{pr[0]}/{t}/phi") and os.path.exists(f"{case}/{pr[0]}/{t}/psi")], key=float)
    with Pool(int(os.environ.get("NPROC", 14))) as pool: res = pool.map(one, ts, chunksize=1)
    t = np.array([r[0] for r in res]); V = np.array([r[1] for r in res]); r = list(csv.DictReader(open(bud))); T = np.array([float(x["TIME"]) for x in r])
    j = [np.argmin(np.abs(T - x)) for x in t]; k = np.abs(T[j] - t) < 1e-6; g = lambda c: np.array([float(r[i][c]) for i in j]); eps = 5*g("Q20")/(4*np.pi*R**3*1e-6); u2 = g("u2")
    t, V, eps, u2 = t[k], V[k], eps[k], u2[k]; dt = np.median(np.diff(t)); w = 763.; d = np.gradient(eps, t)*(w*dt)/np.sin(w*dt); s = slice(3, -2); M = np.stack([d, eps, eps*d, np.ones_like(d)], 1)[s]
    f = lambda v: np.linalg.lstsq(M, (v/R)[s], rcond=None)[0]; cu = f(u2)
    print("%d states to %.2f ms; force-weighted flux velocity: c %.4f e %+.2f" % (len(t), t[-1]*1e3, cu[0], cu[1]))
    sc = 4*np.pi*R**3/5*R/R; M2 = V[:, -1]; dM = np.gradient(M2, t)*(w*dt)/np.sin(w*dt)
    for nm, v in (("Dc", V[:, -3]), ("Dg", V[:, -2]), ("dM2/dt", dM)): c = f(v/sc*R); print("  %-8s c %.4f e %+.2f 1/s" % (nm, c[0], c[1]))
    for a, v in zip(A, V.T): c = f(v); print("  %-8s c %.4f e %+.2f 1/s -> source from the mismatch %+.2f 1/s" % ("point" if a == 0 else "hat%.1f" % a, c[0], c[1], (cu[1]/cu[0] - c[1]/c[0])/2))
