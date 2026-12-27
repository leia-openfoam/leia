#!/usr/bin/env python3
"""Sign of the capillary power of every disturbance of a resting sphere (STATUS 11.49 item 117). No flow, no run.

The face force does the power sigma sum_c kappa_c b_c, b_c = |N_c| w_c (N_c = sum_f w_cf dAlpha_f S_f). A sampler M turns the speeds w_c of the support cells into
the motion of the level set, the curvature operator K (the cubic-lattice fit with the Hessian at the interface point) turns that into kappa'_c. The energy that
the disturbance w takes OUT of the flow per unit time is w^T A K M w: all eigenvalues of the symmetric part (scaled with A^-1/2) must be >= 0, else a flow with
this pattern gains energy from the force. Printed per variant: eigenvalues scaled with h^2 (an exact sphere has (l-1)(l+2) h^2/R^2 >= 0).
usage: energy_form.py --alpha ALPHA.npz --variants "deg:reach" ... [--jobs J]   ALPHA.npz: alpha on the lattice N^3 (index [x,y,z]), h = 1
"""
import argparse, os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
from multiprocessing import Pool
import numpy as np
a = argparse.ArgumentParser(); a.add_argument("--alpha", required=True); a.add_argument("--variants", nargs="+", default=["2:2"]); a.add_argument("--jobs", type=int, default=96); a.add_argument("--R", type=float, default=13.33333333); a.add_argument("--save"); a = a.parse_args()
al = np.load(a.alpha)["alpha"]; N0 = al.shape[0]; N = 2 * int(np.ceil(a.R + 6)); k = (N0 - N) // 2; al = al[k:k + N, k:k + N, k:k + N]; R = a.R
g1 = np.arange(N) - N / 2 + .5; X = np.stack(np.meshgrid(g1, g1, g1, indexing="ij"), -1); r = np.linalg.norm(X, axis=-1); P0 = r**2 - R**2
OFF = [(i, j, l) for i in (-1, 0, 1) for j in (-1, 0, 1) for l in (-1, 0, 1) if (i, j, l) != (0, 0, 0)]
B = np.array([[*o, .5 * o[0]**2, .5 * o[1]**2, .5 * o[2]**2, o[0] * o[1], o[0] * o[2], o[1] * o[2]] for o in OFF], float); W = np.diag([1 / (np.array(o) @ np.array(o)) for o in OFF]); PP = np.linalg.solve(B.T @ W @ B, B.T @ W)
Nv = np.zeros((N, N, N, 3))
for d in range(3):
    s0 = [slice(None)] * 3; s1 = [slice(None)] * 3; s0[d] = slice(0, -1); s1[d] = slice(1, None); dA = al[tuple(s1)] - al[tuple(s0)]
    Nv[tuple(s0) + (d,)] += .5 * dA; Nv[tuple(s1) + (d,)] += .5 * dA
sup = np.argwhere(np.linalg.norm(Nv, axis=-1) > 1e-9); ts = tuple(sup.T); Ns = Nv[ts]; As = np.linalg.norm(Ns, axis=1); ns = Ns / As[:, None]; xs = X[ts] / r[ts][:, None] * R; ns = ns * np.sign((ns * xs).sum(1))[:, None]
bnd = np.argwhere(np.abs(r - R) < 5.5); tb = tuple(bnd.T); xb = X[tb] / r[tb][:, None] * R; nb = xb / R; slope = 2 * r[tb]
ev = np.argwhere(np.abs(r - R) < 2.6); te = tuple(ev.T); idx = -np.ones((N, N, N), int); idx[te] = np.arange(len(ev))
def kappa(dp):   # curvature at the support cells
    A = P0.copy(); A[tb] += dp; D = np.zeros((9, len(ev)))
    for m, o in enumerate(OFF): D += PP[:, m:m + 1] * (A[ev[:, 0] + o[0], ev[:, 1] + o[1], ev[:, 2] + o[2]] - A[te])[None]
    H = np.zeros((len(ev), 3, 3))
    for q, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))): H[:, i, j] = H[:, j, i] = D[3 + q]
    e = idx[ts]; g = D[:3].T[e]; h = H[e]; p = A[ts]; s = np.zeros_like(g)
    for _ in range(40): gs = g + np.einsum("nij,nj->ni", h, s); v = p + (g * s).sum(1) + .5 * np.einsum("ni,nij,nj->n", s, h, s); s = (((s * gs).sum(1) - v) / (gs**2).sum(1))[:, None] * gs
    gs = g + np.einsum("nij,nj->ni", h, s); f = sup + s; l = np.floor(f).astype(int); u = f - l; Hf = 0
    for i in (0, 1):
        for j in (0, 1):
            for q in (0, 1): e = idx[l[:, 0] + i, l[:, 1] + j, l[:, 2] + q]; assert (e >= 0).all(); Hf = Hf + ((u[:, 0] if i else 1 - u[:, 0]) * (u[:, 1] if j else 1 - u[:, 1]) * (u[:, 2] if q else 1 - u[:, 2]))[:, None, None] * H[e]
    G = (gs**2).sum(1); return (np.trace(Hf, axis1=1, axis2=2) * G - np.einsum("ni,nij,nj->n", gs, Hf, gs)) / G**1.5
def sampler(deg, reach):   # rows: normal speed at the band points from the speeds w of the support cells
    M = np.zeros((len(xb), len(sup))); nq = {1: 0, 3: 0, 6: 0}
    for i, x in enumerate(xb):
        q = ((xs - x)**2).sum(1) / reach**2; j = np.where(q < 1)[0]; om = As[j] * (1 - q[j])**2; n = ((1 - q[j])**2)[:, None] * Ns[j]; n = n.sum(0); n /= np.linalg.norm(n); n *= np.sign(n @ x)
        t = np.zeros(3); t[np.abs(n).argmin()] = 1; t -= (t @ n) * n; t /= np.linalg.norm(t); y = (xs[j] - x) / reach; s = y @ t; u = y @ np.cross(n, t); F = np.stack([np.ones(len(j)), s, u, s * s, s * u, u * u], 1)
        for nb_ in [m for m in (6, 3, 1) if m <= {0: 1, 1: 3, 2: 6}[deg]]:
            m = F[:, :nb_].T @ (om[:, None] * F[:, :nb_])
            if len(j) >= nb_ and np.linalg.cond(m / np.sqrt(np.outer(np.diag(m), np.diag(m)))) < 1e4: break
        nq[nb_] += 1; w = om * (F[:, :nb_] @ np.linalg.solve(m, np.eye(nb_)[0])); M[i, j] = w * (ns[j] @ nb[i])
    return M, nq
EPS = 1e-6
def col(c): v = Mg[:, c] * slope * EPS; return (kappa(-v) - kappa(v)) / (2 * EPS)
k0 = kappa(np.zeros(len(xb))); print(f"support cells {len(sup)}, band cells {len(bnd)}, area {As.sum()/ (4*np.pi*R*R):.4f} of the sphere, curvature {k0.mean():.6f} against {2/R:.6f}, rms error {k0.std():.1e}", flush=True)
sg = np.sign(k0.mean())
for var in a.variants:
    deg, reach = var.split(":"); Mg, nq = sampler(int(deg), float(reach))
    with Pool(a.jobs) as p: K = sg * np.array(p.map(col, range(len(sup)), chunksize=16)).T
    S = As[:, None] * K; T = S / np.sqrt(np.outer(As, As)); sy = (T + T.T) / 2; os.environ["OMP_NUM_THREADS"] = "48"; e, V = np.linalg.eigh(sy)
    # the disturbances that gain energy: their wavelength from the exact form of the l = 2 to 30 harmonics is not needed; print their number, size and share of the asymmetric part
    print(f"degree {deg} reach {reach}: fits {nq}; eigenvalues h^2: lowest {np.array2string(e[:6], precision=4)}, highest {e[-1]:.3f}, number below -1e-3: {(e < -1e-3).sum()} of {len(e)}, sum of the negative {e[e<0].sum():.3f}, of the positive {e[e>0].sum():.1f}; asymmetric part {np.linalg.norm(T-T.T)/np.linalg.norm(T+T.T):.3f}", flush=True)
    v = V[:, 0] / np.sqrt(As); o = np.argsort(-np.abs(V[:, 0]))[:6]; print("   lowest pattern:", "; ".join(f"cell {X[ts][i]} alpha {al[ts][i]:.3f} area {As[i]:.3f} share {V[i,0]**2:.2f}" for i in o), flush=True)
    if a.save: np.savez_compressed(f"{a.save}_{deg}_{reach}.npz", e=e, T=T, V0=V[:, :20])
