#!/usr/bin/env python3
"""Growth rates of the linearised droplet at rest, without viscosity (STATUS 11.49 item 117). No solver run; seconds per variant.

State: the curvature kappa_c of the support cells. One turn of the loop, as the solver does it on a cubic mesh:
  face force sigma kappa_f dAlpha_f / rho_f (rho_f: mean density) -> projection (div phi = 0) -> trace velocity at the interface points (sampler)
  -> d(psi)/dt = -v . grad(psi) in the band -> d(kappa)/dt of the cubic-lattice fit (Hessian of 8 cells) at the interface points.
kappa'' = T kappa, growth = max Re sqrt(eig T); all eigenvalues of a stable method are real and negative. The mirror planes of the mesh split the problem
into parity sectors (000, 100, 110, 111; the others are permutations). Unit of time sqrt(rho h^3/sigma); --dt-unit gives 1/s.
--shift S moves the centre by S cells along x (mirror planes y and z only).
usage: linear_growth.py --alpha ALPHA.npz|exact [--R R/h --tunit seconds] --variants SAMPLER[/FORCE] ...    SAMPLER: cellPoint | fluxBalance | fit0 fit1 fit2 (forceConjugate, degree)[:reach]
       FORCE: plain | adjointD[:reach] (kappa replaced by the transpose of the fit of degree D) | adjointDn (its rows divided by their sum, so that a constant
       curvature stays constant) | sameD[:reach] (kappa replaced by the fit itself). The last lines give the modes nearest to the frequencies of Lamb, l = 2 and 4.
"""
import argparse, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as la
a = argparse.ArgumentParser(); a.add_argument("--alpha", required=True); a.add_argument("--variants", nargs="+", required=True); a.add_argument("--jobs", type=int, default=96)
a.add_argument("--R", type=float, default=13.33333333); a.add_argument("--rhog", type=float, default=1.2e-3); a.add_argument("--tunit", type=float, default=7.616e-5); a.add_argument("--sectors", default="000,100,110,111"); a.add_argument("--shift", type=float, default=0.0); a.add_argument("--save"); a = a.parse_args(); C0 = np.array([a.shift, 0, 0]); MIR = (1, 2) if a.shift else (0, 1, 2)   # mirror planes
if a.shift and a.sectors == "000,100,110,111": a.sectors = "000,010,011"
R = a.R; N = 2 * int(np.ceil(R + 8)); n2 = N // 2
if a.alpha == "exact":   # volume fractions of the exact sphere, 16^3 points per cut cell
    g = np.arange(N) - N / 2 + .5; Y = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1); Y = Y - C0; q = np.linalg.norm(Y, axis=-1); al = (q < R).astype(float); c = np.argwhere(np.abs(q - R) < .9); u = (np.arange(16) + .5) / 16 - .5
    for i in c: x = Y[tuple(i)]; al[tuple(i)] = ((x[0] + u[:, None, None])**2 + (x[1] + u[None, :, None])**2 + (x[2] + u[None, None, :])**2 < R * R).mean()
else: al = np.load(a.alpha)["alpha"]; k = (al.shape[0] - N) // 2; al = al[k:k + N, k:k + N, k:k + N]
g1 = np.arange(N) - N / 2 + .5; X = np.stack(np.meshgrid(g1, g1, g1, indexing="ij"), -1); XC = X - C0; r = np.linalg.norm(XC, axis=-1); P0 = r**2 - R**2; NC = N**3
cid = np.arange(NC).reshape(N, N, N)
OFF = [(i, j, l) for i in (-1, 0, 1) for j in (-1, 0, 1) for l in (-1, 0, 1) if (i, j, l) != (0, 0, 0)]
B = np.array([[*o, .5 * o[0]**2, .5 * o[1]**2, .5 * o[2]**2, o[0] * o[1], o[0] * o[2], o[1] * o[2]] for o in OFF], float); W = np.diag([1 / (np.array(o) @ np.array(o)) for o in OFF]); PP = np.linalg.solve(B.T @ W @ B, B.T @ W)
dA = [np.diff(al, axis=d) for d in range(3)]; rho = a.rhog + (1 - a.rhog) * al
mob = [1 / (.5 * (np.take(rho, range(N - 1), d) + np.take(rho, range(1, N), d))) for d in range(3)]
def lo(d): s = [slice(None)] * 3; s[d] = slice(0, -1); return tuple(s)
def hi(d): s = [slice(None)] * 3; s[d] = slice(1, None); return tuple(s)
Nv = np.zeros((N, N, N, 3))
for d in range(3): Nv[lo(d) + (d,)] += .5 * dA[d]; Nv[hi(d) + (d,)] += .5 * dA[d]
sup = np.argwhere(np.linalg.norm(Nv, axis=-1) > 1e-9); ts = tuple(sup.T); Ns = Nv[ts]; As = np.linalg.norm(Ns, axis=1); xs = C0 + XC[ts] / r[ts][:, None] * R
bnd = np.argwhere(np.abs(r - R) < 5.2); tb = tuple(bnd.T); nb = XC[tb] / r[tb][:, None]; xb = C0 + nb * R; slope = 2 * r[tb]
ev = np.argwhere(np.abs(r - R) < 2.7); te = tuple(ev.T); idx = -np.ones((N, N, N), int); idx[te] = np.arange(len(ev))
oct_ = np.where((sup[:, list(MIR)] >= n2).all(1))[0]; LOW = np.array([n2 if d in MIR else 0 for d in range(3)]); SH = tuple(N - LOW); OCT = tuple(slice(l, None) for l in LOW); sidx = -np.ones((N, N, N), int); sidx[ts] = np.arange(len(sup))
def kappa(dp):
    A = P0.copy(); A[tb] += dp; D = np.zeros((9, len(ev)))
    for m, o in enumerate(OFF): D += PP[:, m:m + 1] * (A[ev[:, 0] + o[0], ev[:, 1] + o[1], ev[:, 2] + o[2]] - A[te])[None]
    Hs = np.zeros((len(ev), 3, 3))
    for q, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))): Hs[:, i, j] = Hs[:, j, i] = D[3 + q]
    so = sup[oct_]; e = idx[tuple(so.T)]; g = D[:3].T[e]; h = Hs[e]; p = A[tuple(so.T)]; s = np.zeros_like(g)
    for _ in range(40): gs = g + np.einsum("nij,nj->ni", h, s); v = p + (g * s).sum(1) + .5 * np.einsum("ni,nij,nj->n", s, h, s); s = (((s * gs).sum(1) - v) / (gs**2).sum(1))[:, None] * gs
    gs = g + np.einsum("nij,nj->ni", h, s); f = so + s; l = np.floor(f).astype(int); u = f - l; Hf = 0
    for i in (0, 1):
        for j in (0, 1):
            for q in (0, 1): e = idx[l[:, 0] + i, l[:, 1] + j, l[:, 2] + q]; assert (e >= 0).all(); Hf = Hf + ((u[:, 0] if i else 1 - u[:, 0]) * (u[:, 1] if j else 1 - u[:, 1]) * (u[:, 2] if q else 1 - u[:, 2]))[:, None, None] * Hs[e]
    G = (gs**2).sum(1); return (np.trace(Hf, axis1=1, axis2=2) * G - np.einsum("ni,nij,nj->n", gs, Hf, gs)) / G**1.5
sg = 1.0 if kappa(np.zeros(len(xb))).mean() > 0 else -1.0
def cellpoint(x):   # OpenFOAM's tetrahedra: cell centre, face triangle (both diagonals of the square, mean)
    c = np.floor(x + N / 2).astype(int); y = x + N / 2 - c - .5; m = len(x); I = []; J = []; V = []
    d = np.abs(y).argmax(1); s = np.sign(y[np.arange(m), d]); lam = 2 * np.abs(y[np.arange(m), d]); o1 = (d + 1) % 3; o2 = (d + 2) % 3
    with np.errstate(all="ignore"): p = np.where(lam > 0, y[np.arange(m), o1] / lam, 0) + .5; q = np.where(lam > 0, y[np.arange(m), o2] / lam, 0) + .5
    A1 = [np.where(p > q, 1 - p, 1 - q), np.where(p > q, p - q, 0), np.where(p > q, 0, q - p), np.where(p > q, q, p)]     # corners 00 10 01 11, diagonal 00-11
    t = 1 - q; A2 = [np.where(p > t, 0, 1 - p - q), np.where(p > t, 1 - q, p), np.where(p > t, 1 - p, q), np.where(p > t, p + q - 1, 0)]   # diagonal 10-01
    I.append(np.arange(m)); J.append(cid[tuple(c.T)]); V.append(1 - lam)
    for w1, w2, (i, j) in zip(A1, A2, ((0, 0), (1, 0), (0, 1), (1, 1))):
        v = np.zeros((m, 3), int); v[np.arange(m), d] = (s > 0); v[np.arange(m), o1] = i; v[np.arange(m), o2] = j
        for o in np.ndindex(2, 2, 2): cc = c + v - 1 + np.array(o); I.append(np.arange(m)); J.append(cid[tuple(cc.T)]); V.append(lam * .5 * (w1 + w2) / 8)
    return sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (m, NC))
def fit(x, xj, Nj, deg, reach):   # weights of the value at x of the fit along the interface; also the mean normal
    from scipy.spatial import cKDTree
    T = cKDTree(xj); I = []; J = []; V = []; nn = np.zeros((len(x), 3)); Aj = np.linalg.norm(Nj, axis=1)
    for i, j in enumerate(T.query_ball_point(x, reach * (1 - 1e-12))):
        j = np.array(j); q = ((xj[j] - x[i])**2).sum(1) / reach**2; om = Aj[j] * (1 - q)**2; n = (((1 - q)**2)[:, None] * Nj[j]).sum(0); n /= np.linalg.norm(n); nn[i] = n
        t = np.zeros(3); t[np.abs(n).argmin()] = 1; t -= (t @ n) * n; t /= np.linalg.norm(t); y = (xj[j] - x[i]) / reach; s = y @ t; u = y @ np.cross(n, t); F = np.stack([np.ones(len(j)), s, u, s * s, s * u, u * u], 1)[:, :{0: 1, 1: 3, 2: 6}[deg]]
        w = om * (F @ np.linalg.solve(F.T @ (om[:, None] * F), np.eye(F.shape[1])[0])); I.append(np.full(len(j), i)); J.append(j); V.append(w)
    return sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (len(x), len(xj))), nn
def cutcells():   # wetted fractions of the faces and the centroid of the interface in every cut cell, exact sphere
    m = 48; q = (np.arange(m) + .5) / m - .5; af = []
    for d in range(3):
        f = np.zeros_like(dA[d]); o1, o2 = [e for e in range(3) if e != d]; xf = .5 * (XC[lo(d)] + XC[hi(d)]); rf = np.linalg.norm(xf, axis=-1); f[rf < R] = 1; c = np.argwhere(np.abs(rf - R) < .8)
        xx = xf[tuple(c.T)]; a_ = ((xx[:, d]**2)[:, None, None] + ((xx[:, o1][:, None] + q)**2)[:, :, None] + ((xx[:, o2][:, None] + q)**2)[:, None, :] < R * R).mean((1, 2)); f[tuple(c.T)] = a_; af.append(f)
    M = 4000000; i = np.arange(M) + .5; z = 1 - 2 * i / M; ph = np.pi * (1 + 5**.5) * i; s = R * np.stack([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z], 1); s = s + C0; c = cid[tuple(np.floor(s + N / 2).astype(int).T)]
    cnt = np.bincount(c, minlength=NC); cut = np.where(cnt > 20)[0]; xc = np.stack([np.bincount(c, s[:, d], NC)[cut] / cnt[cut] for d in range(3)], 1); return af, cut, xc
def fluxsum(w, F):   # sum over the faces of a cell of w_f F_f (outward)
    b = np.zeros((N, N, N))
    for d in range(3): b[lo(d)] += w[d] * F[d]; b[hi(d)] -= w[d] * F[d]
    return b
def ucell(F): U = np.zeros((NC, 3)); 
def reconstruct(F):
    U = np.zeros((N, N, N, 3))
    for d in range(3): U[lo(d) + (d,)] += .5 * F[d]; U[hi(d) + (d,)] += .5 * F[d]
    return U.reshape(NC, 3)
CB = cellpoint(xb); CS = cellpoint(xs); need = {v.split("/")[0].split(":")[0] for v in a.variants}
if "fluxBalance" in need:
    af, cut, xc = cutcells(); one = [np.ones_like(f) for f in af]; Nj = np.zeros((NC, 3))
    for d in range(3): e = [np.zeros_like(f) for f in af]; e[d] = af[d]; Nj[:, d] = -fluxsum(e, one).ravel()
    Nj = Nj[cut]; Aj = np.linalg.norm(Nj, axis=1); CC = cellpoint(xc); FL, nFL = fit(xb, xc, Nj, 1, 2.)
def speed(F, smp):   # normal speed at the band points
    U = reconstruct(F)
    if smp == "cellPoint": return ((CB @ U) * nb).sum(1)
    if smp == "fluxBalance":
        b = -fluxsum(af, F).ravel()[cut]; dj = (b - (Nj * (CC @ U)).sum(1)) / Aj; return ((CB @ U) * nb).sum(1) + (FL @ dj) * (nFL * nb).sum(1)
    b = np.zeros((N, N, N))
    for d in range(3): b[lo(d)] += .5 * dA[d] * F[d]; b[hi(d)] += .5 * dA[d] * F[d]
    u = CS @ U; u += ((b[ts] - (Ns * u).sum(1)) / As**2)[:, None] * Ns; return ((FT[smp][0] @ u) * nb).sum(1)
def nodal(x, xj, Nj, kind, rb, reach=3.):   # candidate A: polynomials stored at the support points, blended at x
    from scipy.spatial import cKDTree
    T = cKDTree(xj); Aj = np.linalg.norm(Nj, axis=1); C = []
    for i, j in enumerate(T.query_ball_point(xj, reach * (1 - 1e-12))):
        j = np.array(j); q = ((xj[j] - xj[i])**2).sum(1) / reach**2; om = Aj[j] * (1 - q)**2; n = (((1 - q)**2)[:, None] * Nj[j]).sum(0); n /= np.linalg.norm(n)
        t = np.zeros(3); t[np.abs(n).argmin()] = 1; t -= (t @ n) * n; t /= np.linalg.norm(t); t2 = np.cross(n, t); y = (xj[j] - xj[i]) / reach; s = y @ t; u = y @ t2
        F = np.stack([np.ones(len(j)), s, u, s * s, s * u, u * u], 1); C.append((j, np.linalg.solve(F.T @ (om[:, None] * F), (om[:, None] * F).T), t, t2))
    I = []; J = []; V = []; nn = np.zeros((len(x), 3))
    for i, near in enumerate(T.query_ball_point(x, rb)):
        d = np.linalg.norm(xj[near] - x[i], axis=1); near = np.array(near); k = d.argmin()
        if kind == "nearest" or d[k] < 1e-10: near = near[k:k + 1]; w = np.ones(1)
        elif kind == "renka": w = ((1 - d / rb) / d)**2; w /= w.sum()
        else: w = (1 - d**2 / rb**2)**2; w /= w.sum()
        for m, wm in zip(near, w):
            j, c, t, t2 = C[m]; y = (x[i] - xj[m]) / reach; s = y @ t; u = y @ t2; I.append(np.full(len(j), i)); J.append(j); V.append(wm * (np.array([1, s, u, s * s, s * u, u * u]) @ c))
    return sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (len(x), len(xj))), nn
FT = {}; QT = {}
for v in a.variants:
    s = v.split("/")[0]
    if s.startswith("node"): _, kind, rb = s.split(":"); FT[s] = nodal(xb, xs, Ns, kind, float(rb))
for v in a.variants:
    s, _, f = v.partition("/")
    if s.startswith("fit") and s not in FT: d, _, rch = s[3:].partition(":"); FT[s] = fit(xb, xs, Ns, int(d), float(rch or 2))
    if f.startswith(("adjoint", "same")):
        d, _, rch = f.replace("adjoint", "").replace("same", "").partition(":"); q, _ = fit(xs, xs, Ns, int(d[0]), float(rch or 2)); Q = q if f.startswith("same") else sp.diags(1 / As) @ q.T @ sp.diags(As)
        rs = np.asarray(Q.sum(1)).ravel(); QT[f] = sp.diags(1 / rs) @ Q if d.endswith("n") else Q; print(f"{f}: row sums {rs.min():.4f} to {rs.max():.4f}", flush=True)
def poisson(par):   # one quarter or octant with the parity of p at the mirror planes; the outer walls have no flux
    n = int(np.prod(SH)); i3 = np.arange(n).reshape(SH); I = []; J = []; V = []
    for d in range(3):
        sl = list(OCT); sl[d] = slice(None); m = np.moveaxis(mob[d][tuple(sl)], d, 0); q = np.moveaxis(i3, d, 0); mi = m[LOW[d]:] if LOW[d] else m
        P, Q_, c = q[:-1].ravel(), q[1:].ravel(), mi.ravel(); I += [P, Q_, P, Q_]; J += [P, Q_, Q_, P]; V += [c, c, -c, -c]
        if par[d]: I.append(q[0].ravel()); J.append(q[0].ravel()); V.append(2 * m[LOW[d] - 1].ravel())
    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (n, n))
    if not any(par): A = A + sp.csc_matrix(([1.0], ([0], [0])), A.shape)
    return sla.splu(A)
def unfold(o, par):   # octant field -> full field
    for d in MIR: m = np.flip(o, d); o = np.concatenate([-m if par[d] else m, o], d)
    return o
def column(j):
    out = []; c = sup[oct_[j]] - LOW; e = np.zeros(SH); e[tuple(c)] = 1; ks = unfold(e, PAR)[ts]
    for v in a.variants:
        s, _, f = v.partition("/"); q = QT[f] @ ks if f in QT else ks; K = np.zeros((N, N, N)); K[ts] = q
        F = [mob[d] * .5 * (K[lo(d)] + K[hi(d)]) * dA[d] for d in range(3)]; b = -fluxsum([1, 1, 1], F)[OCT].ravel()
        p = unfold(LU.solve(b).reshape(SH), PAR); F = [F[d] - mob[d] * np.diff(p, axis=d) for d in range(3)]
        dp = -speed(F, s) * slope; x = 1e-6 / max(np.abs(dp).max(), 1e-30); out.append(sg * (kappa(x * dp) - kappa(-x * dp)) / (2 * x))
    return np.array(out)
print(f"N {N}, support cells {len(sup)} (octant {len(oct_)}), band {len(bnd)}, sign of kappa {sg}, area {As.sum()/(4*np.pi*R*R):.4f}", flush=True)
res = {v: [] for v in a.variants}
for sec in a.sectors.split(","):
    PAR = [int(c) for c in sec]; LU = poisson(PAR)
    with Pool(a.jobs) as p: C = np.array(p.map(column, range(len(oct_)), chunksize=2))
    for iv, v in enumerate(a.variants):
        T = C[:, iv].T; mu, vec = la.eig(T); s = np.sqrt(mu.astype(complex)); g = np.abs(s.real) / a.tunit; o = np.argsort(-g); low = np.sort(-mu.real)[:3]
        res[v].append(g[o[0]]); print(f"  {v:28s} sector {sec}: growth 1/s {np.array2string(g[o[:4]], precision=0)}  frequency rad/s {np.array2string(np.abs(s.imag[o[:4]])/a.tunit, precision=0)}  above 100: {(g>100).sum()} of {len(g)}; largest frequency {np.abs(s.imag).max()/a.tunit:.0f}", flush=True)
        if sec == "000":
            for l in (2, 4):
                w = np.sqrt(l * (l - 1) * (l + 2) / R**3 / (1 + a.rhog * l / (l + 1))) / a.tunit; m = np.argsort(np.abs(np.abs(s.imag) / a.tunit - w))[:2]
                print(f"      l = {l}: Lamb {w:.1f} rad/s; nearest modes {np.array2string(np.abs(s.imag[m])/a.tunit, precision=1)}, growth or damping {np.array2string(g[m], precision=2)} 1/s", flush=True)
        if a.save: np.savez_compressed(f"{a.save}_{v.replace('/','_').replace(':','r')}_{sec}.npz", mu=mu[o[:40]], vec=vec[:, o[:40]], cells=sup[oct_])
print("variant                       largest growth 1/s"); [print(f"{v:30s}{max(x):8.0f}") for v, x in res.items()]
