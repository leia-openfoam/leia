#!/usr/bin/env python3
"""The interface speed of the velocity extension against the speed that the face flux gives (STATUS 11.49 item 78, S0.2 of
docs/sl-amr/plan-overdamping.md, 2026-12-26). Decomposed uniform n^3 droplet case, fields psi and phi every 20 steps.

  python3 interface_flux_mismatch.py <case dir> <t max in s> [--every k] [--test]

DEFINITIONS
  plane of a cell    the solver's linear least-squares plane through the values of the cell and its 6 face neighbours
                     (leastSquaresPlaneCoeffs); wetted fraction of a face: the donor cell's plane (alphaFSource donorPlane).
  cut cell           a cell with N_c = -sum_f alpha_f S_f different from zero (S_f outward) next to a sign change of psi.
                     |N_c| is the area of the plane in the cell, N_c/|N_c| the normal out of the liquid.
  w_flux             the speeds s_j = b_j/|N_j|, b_j = -sum_f alpha_f phi_f, of the cut cells j of the 27 cells around a cut
                     cell belong to the centroids of their planes; w_flux is the area-weighted least-squares fit of s_j
                     along the tangent plane (FIT: 0 mean, 1 linear, 2 quadratic) at the closest point of the cell.
  w_flux1            the same with b_j corrected to the flux at the centroid of the wetted part (linear velocity):
                     alpha_f (phi_f + (x_wet - x_f) . grad(u) . S_f), u = reconstruct(phi), grad(u) by central differences,
                     linear interpolate to the face.
  w_ext              n . (trilinear interpolate of reconstruct(phi)) at the closest point of the cell on its own quadric:
                     the speed of closestPointTrace (its sampler uses the cell-point interpolation; here trilinear).
  directions         1500 points of a Fibonacci lattice on the sphere; a field on the cut cells goes to a direction as the
                     Gaussian mean (width 0.5 h) of the cells within 1.5 h of the interface along that direction.
  grid-scale part    the field on the directions minus its fit with 1, P2, P4, P6, K4, K6, P2 K4.
  M(t)               the time integral of the grid-scale part of (w_ext - w_flux), in cells.
  X(t)               the grid-scale part of the radius of the zero set (closest points), in cells.
PRE-REGISTERED (S0.2; criterion of the plan): H-flux SUPPORTED if the correlation of M(t) and X(t) - X(0) over the
  directions is 0.5 or more at 5 and 7.5 ms in EXThr16; FALSIFIED below 0.2 at both. Reported: the rms of both (a mismatch
  that integrates to less than 0.3 of X cannot carry it, whatever the correlation), the same for w_flux1, and BASEhr.
  Limit of the test: the states are 20 steps apart; a pattern that changes faster is not integrated.
  --test: the exact checks on a sphere: constant velocity (w_flux - u.n: round-off of the weights) and a linear velocity.
"""
import os, re, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

R = 1e-3; L = 6e-3
CORN = np.array([(0, 0), (1, 0), (1, 1), (0, 1)], float) - .5

def labels(p):
    t = open(p).read(); i = t.index("\n(\n") + 3
    return np.array(t[i:t.index("\n)\n", i)].split(), dtype=np.int64)

def body(p):
    t = open(p).read(); i = t.index("internalField"); j = t.index("\n", i)
    if "nonuniform" not in t[i:j]:
        return np.array([float(t[i:j].split("uniform", 1)[1].strip().rstrip(";"))]), t
    s = t.index("(", j) + 1
    return np.array(t[s:t.index("\n)\n", s)].split(), float), t

def patches(p):
    t = open(p).read(); t = t[t.index("\n(\n"):]
    return [(a, int(re.search(r"nFaces\s+(\d+);", b).group(1)), int(re.search(r"startFace\s+(\d+);", b).group(1)))
            for a, b in re.findall(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", t)]

def patch_values(t, name, nf):
    i = t.index("\n    " + name + "\n", t.index("boundaryField")); blk = t[i:t.index("\n    }", i)]
    if nf == 0 or "value" not in blk: return np.zeros(nf)
    v = blk[blk.index("value") + 5:]
    if "nonuniform" not in v: return np.full(nf, float(v.split("uniform", 1)[1].strip().rstrip(";").split()[0]))
    s = v.index("(") + 1
    return np.array(v[s:v.rindex(")")].split(), float)

def tri_frac_cent(v, P):
    """wetted area fraction and wetted first moment (relative, per unit triangle area) of triangles; v (m,3), P (m,3,2)."""
    m = len(v); fr = np.zeros(m); mo = np.zeros((m, 2))
    o = np.argsort(v, axis=1); q = np.take_along_axis(v, o, 1); Q = np.take_along_axis(P, o[:, :, None], 1)
    cen = Q.mean(1)
    full = q[:, 2] <= 0; fr[full] = 1; mo[full] = cen[full]
    one = (q[:, 0] <= 0) & (q[:, 1] > 0)
    two = (q[:, 1] <= 0) & (q[:, 2] > 0)
    for sel, a, b, c, comp in ((one, 0, 1, 2, False), (two, 2, 0, 1, True)):
        if not sel.any(): continue
        sa = q[sel, a]/(q[sel, a] - q[sel, b]); sb = q[sel, a]/(q[sel, a] - q[sel, c])
        A = Q[sel, a]; e1 = A + sa[:, None]*(Q[sel, b] - A); e2 = A + sb[:, None]*(Q[sel, c] - A)
        f = sa*sb; g = (A + e1 + e2)/3
        if comp: fr[sel] = 1 - f; mo[sel] = cen[sel] - f[:, None]*g
        else: fr[sel] = f; mo[sel] = f[:, None]*g
    return fr, mo

def face_wet(ps, n, axis, side):
    """fraction and centroid offset (units of h) of the wetted part of the face of a cell at +-h/2 along axis; plane ps +
    n.x (n per cell width). The solver's fan about the face centre."""
    a1, a2 = [d for d in range(3) if d != axis]
    c0 = ps + side*.5*n[:, axis]
    fr = np.zeros(len(ps)); mo = np.zeros((len(ps), 2))
    for k in range(4):
        P = np.stack([np.zeros(2), CORN[k], CORN[(k + 1) % 4]])
        v = c0[:, None] + n[:, a1][:, None]*P[:, 0] + n[:, a2][:, None]*P[:, 1]
        f, m = tri_frac_cent(v, np.broadcast_to(P, (len(ps), 3, 2)))
        fr += .25*f; mo += .25*m
    off = np.zeros((len(ps), 3)); ok = fr > 1e-14
    off[ok, a1] = mo[ok, 0]/fr[ok]; off[ok, a2] = mo[ok, 1]/fr[ok]
    return fr, off

FIB = np.arange(1500) + .5
_th = np.arccos(1 - 2*FIB/1500); _ph = np.pi*(1 + 5**.5)*FIB
DIR = np.stack([np.cos(_th), np.sin(_th)*np.cos(_ph), np.sin(_th)*np.sin(_ph)], 1)

def basis(u):
    c = u[:, 0]; P2 = .5*(3*c**2 - 1); P4 = (35*c**4 - 30*c**2 + 3)/8; P6 = (231*c**6 - 315*c**4 + 105*c**2 - 5)/16
    K4 = (u**4).sum(1) - .6; K6 = (u[:, 0]*u[:, 1]*u[:, 2])**2 + K4/22 - 1/105
    return np.stack([np.ones(len(c)), P2, P4, P6, K4, K6, P2*K4], 1)

BD = basis(DIR)
def grid_part(f): return f - BD @ np.linalg.lstsq(BD, f, rcond=None)[0]

def state(psi, ph, n):
    """psi (n,n,n) indexed x,y,z; ph[d] (n+1 along d) face fluxes in +d. Returns per cut cell: x, normal, speeds, radius."""
    h = L/n; ax = (np.arange(n) + .5)*h - L/2
    p = psi if psi[n//2, n//2, n//2] < 0 else -psi
    u = np.stack([.5*(np.take(ph[d], range(1, n + 1), d) + np.take(ph[d], range(n), d)) for d in range(3)], -1)/h**2
    sg = p < 0; ch = np.zeros(p.shape, bool)
    for d in range(3):
        a = [slice(None)]*3; b = [slice(None)]*3; a[d] = slice(0, -1); b[d] = slice(1, None)
        x = sg[tuple(a)] != sg[tuple(b)]; ch[tuple(a)] |= x; ch[tuple(b)] |= x
    w = ch.copy()                                   # the cells whose plane or fluxes enter: the 27 cells of a changed cell
    for d in range(3): w |= np.roll(w, 1, d) | np.roll(w, -1, d)
    N = np.zeros(p.shape + (3,)); bb = np.zeros(p.shape); b1 = np.zeros(p.shape)
    idx = np.argwhere(w); I = tuple(idx.T)
    nb = lambda q, d, s: q[tuple((idx + s*np.eye(3, dtype=int)[d]).T)]
    pl = lambda ii: None
    # planes of all cells of w and of their neighbours
    w2 = w.copy()
    for d in range(3): w2 |= np.roll(w, 1, d) | np.roll(w, -1, d)
    J = np.argwhere(w2); T = tuple(J.T)
    gr = np.zeros(p.shape + (3,)); mean = np.zeros(p.shape); s7 = p[T].copy()
    for d in range(3):
        e = np.eye(3, dtype=int)[d]; hi = p[tuple((J + e).T)]; lo = p[tuple((J - e).T)]
        gr[T + (np.full(len(J), d),)] = .5*(hi - lo); s7 += hi + lo
    mean[T] = s7/7
    gu = np.stack([np.stack([(np.roll(u[..., k], -1, d) - np.roll(u[..., k], 1, d))/2 for d in range(3)], -1) for k in range(3)], -2)
    for d in range(3):
        e = np.eye(3, dtype=int)[d]
        for s in (1, -1):
            out = s*ph[d][tuple((idx + (e if s > 0 else 0*e)).T)]        # outward flux
            don = np.where((out >= 0)[:, None], idx, idx + s*e); D = tuple(don.T)
            sd = np.where(out >= 0, s, -s)
            nn = gr[D]; pm = mean[D]
            fr = np.zeros(len(idx)); off = np.zeros((len(idx), 3))
            for q in (1, -1):
                m = sd == q; fr[m], off[m] = face_wet(pm[m], nn[m], d, q)
            N[I + (np.full(len(idx), d),)] -= fr*s
            bb[I] -= fr*out
            guf = .5*(gu[I] + gu[tuple((idx + s*e).T)])[:, d, :]          # d u_d / d x_k per cell width
            b1[I] -= fr*(out + s*h**2*np.einsum("nk,nk->n", guf, off))
    A = np.linalg.norm(N, axis=-1); cut = ch & (A > 1e-9)
    bb[~ch] = 0; b1[~ch] = 0; Aw = np.where(ch, A, 0)
    def box(q):
        for d in range(3): q = q + np.roll(q, 1, d) + np.roll(q, -1, d)
        return q
    C = np.argwhere(cut); K = tuple(C.T)
    pc, g, H = clr.fit(p, C, h); s = clr.foot(pc, g, H)
    gp = g + np.einsum("nij,nj->ni", H, s); nr = gp/np.linalg.norm(gp, axis=1)[:, None]
    xc = np.stack([ax[C[:, d]] for d in range(3)], 1); xp = xc + s
    cen = np.zeros(p.shape + (3,)); cc = plane_centroid(mean[K], gr[K]); cen[K] = xc + cc*h; good = np.zeros(p.shape, bool); good[K] = np.isfinite(cc).all(1)
    wf = tangent_fit(bb/h**2, Aw, cen, good, C, xp, nr, h); wf1 = tangent_fit(b1/h**2, Aw, cen, good, C, xp, nr, h)
    q = (xp + L/2)/h - .5; i0 = np.floor(q).astype(int); fq = q - i0; ue = np.zeros((len(C), 3))
    for c in range(8):
        o = np.array([c & 1, c >> 1 & 1, c >> 2 & 1])
        ue += np.prod(np.where(o, fq, 1 - fq), 1)[:, None]*u[tuple((i0 + o).T)]
    return xp, nr, np.einsum("ni,ni->n", ue, nr), wf, wf1

EDG = [(np.array(a, float) - .5, np.array(b, float) - .5) for a in np.ndindex(2, 2, 2) for b in np.ndindex(2, 2, 2)
       if sum(abs(p - q) for p, q in zip(a, b)) == 1 and a < b]
def plane_centroid(ps, n):
    """centroid (units of h, from the cell centre) of the plane ps + n.x = 0 in the unit cube; nan without a polygon."""
    m = len(ps); P = np.full((m, 12, 3), np.nan)
    for e, (a, b) in enumerate(EDG):
        va = ps + n @ a; vb = ps + n @ b; c = (va > 0) != (vb > 0); t = va[c]/(va[c] - vb[c]); P[c, e] = a + t[:, None]*(b - a)
    c0 = np.nanmean(P, 1); nn = n/np.linalg.norm(n, axis=1)[:, None]
    ref = np.where(np.abs(nn[:, :1]) < .9, [[1., 0, 0]], [[0, 1., 0]]); t1 = np.cross(nn, ref); t1 /= np.linalg.norm(t1, axis=1)[:, None]; t2 = np.cross(nn, t1)
    d = P - c0[:, None]; an = np.arctan2(np.einsum("nek,nk->ne", d, t2), np.einsum("nek,nk->ne", d, t1)); o = np.argsort(an, 1)
    d = np.take_along_axis(d, o[:, :, None], 1); k = np.sum(~np.isnan(an), 1); A = np.zeros(m); C = np.zeros((m, 3))
    for j in range(6):
        use = j < k; q = np.where(j + 1 < k, j + 1, 0); a = d[np.arange(m), j]; b = d[np.arange(m), q]
        w = .5*np.linalg.norm(np.cross(a, b), axis=1); w = np.where(use, np.nan_to_num(w), 0); A += w; C += w[:, None]*np.nan_to_num(a + b)/3
    return c0 + C/np.maximum(A, 1e-300)[:, None]

FIT = int(os.environ.get("FIT", "2"))
def tangent_fit(val, area, cen, cut, C, xp, nr, h):
    """area-weighted least-squares fit of val/area at the plane centroids along the tangent plane at xp"""
    out = np.zeros(len(C)); ref = np.where(np.abs(nr[:, :1]) < .9, [[1., 0, 0]], [[0, 1., 0]])
    t1 = np.cross(nr, ref); t1 /= np.linalg.norm(t1, axis=1)[:, None]; t2 = np.cross(nr, t1)
    off = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    Q = C[:, None] + off[None]; T = tuple(np.moveaxis(Q, -1, 0)); ok = cut[T]
    w = np.where(ok, area[T], 0); sp = np.where(ok, val[T]/np.maximum(area[T], 1e-300), 0); y = np.where(ok[..., None], cen[T] - xp[:, None], 0)/h
    a = np.einsum("njk,nk->nj", y, t1); b = np.einsum("njk,nk->nj", y, t2)
    B = np.stack([np.ones_like(a), a, b, a*a, a*b, b*b][:{0: 1, 1: 3, 2: 6}[FIT]], -1)
    M = np.einsum("nj,njp,njq->npq", w, B, B); r = np.einsum("nj,njp,nj->np", w, B, sp); k = B.shape[-1]
    M += 1e-9*np.trace(M, axis1=1, axis2=2)[:, None, None]*np.eye(k)
    return np.linalg.solve(M, r[..., None])[:, 0, 0]

def to_dirs(xp, f, h):
    r = np.linalg.norm(xp, axis=1); u = xp/r[:, None]; out = np.zeros((len(DIR), f.shape[1]))
    c = DIR @ u.T; ds = R*np.sqrt(np.maximum(2 - 2*c, 0))/h
    W = np.exp(-.5*(ds/.5)**2)*(ds < 1.5); return (W @ f)/W.sum(1)[:, None]

def main():
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    if "--test" in sys.argv:
        n = 80; h = L/n; ax = (np.arange(n) + .5)*h - L/2; c0 = np.array([.13, -.21, .37])*h
        X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1) - c0
        psi = ((X**2).sum(-1) - R**2)/(2*R); fx = np.arange(n + 1)*h - L/2
        G = np.array([[.4, .3, -.2], [.1, -.9, .5], [.6, -.3, .5]])*50.0
        for nm, U0, GG in (("constant", np.array([.05, -.03, .08]), 0*G), ("linear", np.zeros(3), G)):
            ph = []
            for d in range(3):
                axs = [ax, ax, ax]; axs[d] = fx
                P = np.stack(np.meshgrid(*axs, indexing="ij"), -1); ph.append(h**2*(U0[d] + P @ GG[d]))
            xp, nr, we, wf, wf1 = state(psi, ph, n)
            ex = np.einsum("ni,ni->n", U0 + xp @ GG.T, (xp - c0)/np.linalg.norm(xp - c0, axis=1)[:, None]); rm = lambda q: np.sqrt(np.mean(q**2))
            print("TEST %-8s rms speed %.4e, relative rms error: w_ext %.2e, w_flux %.2e, w_flux1 %.2e (%d cut cells)" %
                  (nm, rm(ex), rm(we - ex)/rm(ex), rm(wf - ex)/rm(ex), rm(wf1 - ex)/rm(ex), len(ex)))
        return
    case, tmax = a[0], float(a[1]); n = 80; h = L/n
    procs = sorted([d for d in os.listdir(case) if d.startswith("processor")], key=lambda s: int(s[9:]))
    own = labels(case + "/constant/polyMesh/owner"); nei = labels(case + "/constant/polyMesh/neighbour"); nI = len(nei)
    adr = [(p, labels(f"{case}/{p}/constant/polyMesh/cellProcAddressing"), labels(f"{case}/{p}/constant/polyMesh/faceProcAddressing"),
            patches(f"{case}/{p}/constant/polyMesh/boundary")) for p in procs]
    o = own[:nI]; dd = nei - o; assert set(np.unique(dd)) <= {1, n, n*n}
    global one
    def one(t):
        ps = np.zeros(n**3); pf = np.zeros(nI)
        for p, ca, fa, pat in adr:
            v, _ = body(f"{case}/{p}/{t}/psi"); ps[ca] = v
            v, tx = body(f"{case}/{p}/{t}/phi"); q = np.zeros(len(fa)); q[:pat[0][2]] = v
            for nm, nf, sf in pat: q[sf:sf + nf] = patch_values(tx, nm, nf)
            m = np.abs(fa) - 1 < nI; pf[np.abs(fa[m]) - 1] = q[m]*np.sign(fa[m])
        ph = []
        for d, st in enumerate((1, n, n*n)):
            z = np.zeros(n**3); s = dd == st; z[o[s]] = pf[s]; z = z.reshape(n, n, n).transpose(2, 1, 0)
            pad = [(0, 0)]*3; pad[d] = (1, 0); ph.append(np.pad(z, pad))
        xp, nr, we, wf, wf1 = state(ps.reshape(n, n, n).transpose(2, 1, 0), ph, n)
        return float(t), to_dirs(xp, np.stack([np.linalg.norm(xp, axis=1)/h, we, wf, wf1], 1), h)
    DT = 20*7.05443e-6
    ts = sorted([d for d in os.listdir(f"{case}/{procs[0]}") if d.replace(".", "").replace("e-", "").isdigit()], key=float)
    ts = [t for t in ts if float(t) <= tmax and abs(float(t)/DT - round(float(t)/DT)) < 1e-3 and os.path.exists(f"{case}/{procs[0]}/{t}/phi")
          and os.path.exists(f"{case}/{procs[0]}/{t}/psi")]
    with Pool(8) as pool: res = pool.map(one, ts)
    t = np.array([r[0] for r in res]); F = np.stack([r[1] for r in res]); G = np.stack([np.stack([grid_part(F[i, :, k]) for k in range(4)], 1) for i in range(len(t))])
    dm = (G[:, :, 1] - G[:, :, 2])/h; d1 = (G[:, :, 1] - G[:, :, 3])/h
    cum = lambda q: np.concatenate([np.zeros((1, q.shape[1])), np.cumsum(.5*(q[1:] + q[:-1])*np.diff(t)[:, None], 0)])
    M, M1 = cum(dm), cum(d1); X = G[:, :, 0] - G[0, :, 0]; rm = lambda q: np.sqrt(np.mean(q**2)); co = lambda a, b: np.mean(a*b)/max(rm(a)*rm(b), 1e-300)
    print("t(ms) rms X(t)-X(0) (1e-3 cells) | rms M, corr(M,X) | rms M1, corr(M1,X) | grid-scale rms (1e-3 m/s): w_ext, w_flux, w_flux1, w_ext-w_flux, w_ext-w_flux1 | rms w_ext")
    for i in range(1, len(t)):
        if i % 6 == 0 or i == len(t) - 1:
            print("%.3f %.3f | %.3f %+.2f | %.3f %+.2f | %.3f %.3f %.3f %.3f %.3f | %.2f" % (t[i]*1e3, 1e3*rm(X[i]), 1e3*rm(M[i]), co(M[i], X[i]), 1e3*rm(M1[i]), co(M1[i], X[i]),
                  *(1e3*rm(G[i, :, k]) for k in (1, 2, 3)), 1e3*h*rm(dm[i]), 1e3*h*rm(d1[i]), 1e3*rm(F[i, :, 1])))
if __name__ == "__main__":
    main()
