#!/usr/bin/env python3
"""The contour-integral curvature of the quadratic level set, python replica (STATUS 11.49 item 69, 2026-12-25;
supervisor: "run the python replica of the contour-integral curvature"). Cubic lattice, numpy only.

For the interface patch S_c of a cut cell, with the unit normal n and the outward conormal m (tangent to the
surface, normal to the boundary curve):
    sum over the boundary curve of m dl = - integral of kappa n over S_c        (kappa = div_s n)
    a_c = integral of n over S_c = (1/2) sum over the boundary curve of x cross dl
so kappa_c = -(sum m dl) . a_c / |a_c|^2 needs the boundary curve only. The curve is the zero set of psi on the six
faces of the cell: zero crossings on the 12 edges (the root of the parabola through the two vertex values and the
edge midpoint value), one straight segment per face with two crossings, the normal at the segment midpoint.
  own     every value and gradient from the anchored weighted quadric of the cell itself (the production fit);
          by the identity this is the mean curvature of that quadric over the patch (CONTROL);
  shared  vertex value = mean of the quadrics of the 8 cells around the vertex; edge midpoint value = mean of the 4
          cells around the edge; gradient at a point of a face = mean of the 2 cells of the face. The curve of a
          face is the same for both of its cells.
  ownliq, sharedliq  the same with the liquid-side quadric of every cell (clr.fit_liquid; psi < 0 is the liquid).
Face value for the force: the mean of the two cells of a face where both hold a patch, else the cell that holds one.

Modes:
Kinds cell@cut and cell@face (added 2026-12-25): the per-cell quadric with the cut-cell choice of the solver (the
value of the cell that holds its closest point, taken at the closest point of the CELL), and with the quadric of
that cell evaluated at the closest point of the FACE centre.
A kind that ends with +union (ci-own+union, ci-shared+union) gives the face the contour-integral curvature of the
two patches of its cells taken as one patch: -(M_o + M_n) . (a_o + a_n)/|a_o + a_n|^2 (added 2026-12-25 after the
first run: the cell value of a small patch is ill-conditioned, its conormal sum is not).

  --static                the quadratic sphere and the ellipsoid --axes (units of R): relative L2 of the face
                          curvature against the exact curvature at the closest point of each face centre, weight
                          |alpha_o - alpha_n|, per R/h of --rh, with the order.
  --smooth                the signed distance of the sphere (not a quadric, exact curvature 2/R): relative L2.
  --response              the linear response on the sphere at --rh (first value): S(l) and rest/ref for the fields
                          of --fields and the degrees of --l (the read-out of curvature_linear_response.py).
  --case <dir> <times>    stored states (serial psi, uniform mesh --n, --L, --R, mode axis x): kappa R of the cut
                          cells, its fit with 1, P2, P4 of the direction of the patch centre, the rms of the rest.
                          cell+face and the +union kinds: on the faces with a patch in one of their two cells.
PRE-REGISTERED read-out CI-A, CI-B: STATUS 11.49 item 69."""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

AX = np.eye(3, dtype=int)


def dense_fit(psi, idx, h, liquid=False):
    """The quadric of every cell in the 3 x 3 x 3 blocks around idx, as dense arrays PC, G, H (nan elsewhere): the
    production fit, or with liquid the liquid-side fit (clr.fit_liquid: a gas-side cell takes the quadric of its
    nearest liquid-side neighbour)."""
    off = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    key = np.unique((idx[:, None, :] + off[None]).reshape(-1, 3), axis=0)
    pc, g, H = (clr.fit_liquid if liquid else clr.fit)(psi, key, h)
    PC = np.full(psi.shape, np.nan); G = np.full(psi.shape + (3,), np.nan); HH = np.full(psi.shape + (3, 3), np.nan)
    PC[tuple(key.T)] = pc; G[tuple(key.T)] = g; HH[tuple(key.T)] = H
    return PC, G, HH


def ci_kappa(psi, idx, h, variant="shared", full=False):
    """kappa of the cells idx (nan where the cell holds no valid patch) and the patch centre relative to the cell
    centre, in units of h."""
    liquid = variant.endswith("liq")
    if liquid:
        variant = variant[:-3]
    PC, G, HH = dense_fit(psi, idx, h, liquid)
    N = len(idx)

    def val(J, s):                      # the quadric of the cells J (N,3) at the offsets s (3,) or (N,3), units h
        s = np.broadcast_to(np.asarray(s, float)*h, (N, 3))
        t = tuple(J.T)
        return PC[t] + np.einsum("ni,ni->n", G[t], s) + .5*np.einsum("ni,nij,nj->n", s, HH[t], s)

    def grad(J, s):
        s = np.asarray(s, float)*h
        t = tuple(J.T)
        return G[t] + np.einsum("nij,nj->ni", HH[t], s)

    def vertex(v):                      # v in {0,1}^3; position (v - 1/2) from the cell centre
        v = np.array(v)
        if variant == "own":
            return val(idx, v - .5)
        acc = 0
        for a in ((i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)):
            acc = acc + val(idx + v - 1 + np.array(a), .5 - np.array(a))
        return acc/8

    def edge_mid(e, vp, vq):            # the edge along e with the other two coordinates vp, vq in {0,1}
        p, q = [d for d in range(3) if d != e]
        if variant == "own":
            s = np.zeros(3); s[p] = vp - .5; s[q] = vq - .5
            return val(idx, s)
        acc = 0
        for a in (0, 1):
            for b in (0, 1):
                s = np.zeros(3); s[p] = .5 - a; s[q] = .5 - b
                acc = acc + val(idx + (vp - 1 + a)*AX[p] + (vq - 1 + b)*AX[q], s)
        return acc/4

    V = {v: vertex(v) for v in ((i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1))}
    # the zero crossing of every edge: flag and position (units h, from the cell centre)
    E = {}
    for e in range(3):
        p, q = [d for d in range(3) if d != e]
        for vp in (0, 1):
            for vq in (0, 1):
                v0 = [0, 0, 0]; v0[p] = vp; v0[q] = vq; v1 = list(v0); v1[e] = 1
                f0, f1 = V[tuple(v0)], V[tuple(v1)]; fm = edge_mid(e, vp, vq)
                c = 2*(f0 + f1 - 2*fm); b = f1 - f0 - c
                disc = np.maximum(b*b - 4*c*f0, 0)
                qq = -.5*(b + np.where(b >= 0, 1, -1)*np.sqrt(disc))
                with np.errstate(all="ignore"):
                    t1 = qq/c; t2 = f0/qq
                tl = -f0/(f1 - f0 + 1e-300)
                ok1 = np.isfinite(t1) & (t1 >= 0) & (t1 <= 1); ok2 = np.isfinite(t2) & (t2 >= 0) & (t2 <= 1)
                t = np.where(ok2, t2, np.where(ok1, t1, tl))
                flag = (f0 >= 0) != (f1 >= 0)
                x = np.zeros((N, 3)); x[:, p] = vp - .5; x[:, q] = vq - .5; x[:, e] = t - .5
                E[(e, vp, vq)] = (flag, x)
    Msum = np.zeros((N, 3)); a = np.zeros((N, 3)); cen = np.zeros((N, 3)); nseg = np.zeros(N, int)
    bad = np.zeros(N, bool)
    for d in range(3):
        p, q = [k for k in range(3) if k != d]
        for side in (0, 1):
            # the four edges of the face: two along p (q fixed at 0, 1), two along q (p fixed at 0, 1)
            keys = []
            for vq in (0, 1):
                k = [None, None]; o = [k_ for k_ in range(3) if k_ != p]      # edge along p: others are (d, q) sorted
                vals = {d: side, q: vq}; keys.append((p, vals[o[0]], vals[o[1]]))
            for vp in (0, 1):
                o = [k_ for k_ in range(3) if k_ != q]
                vals = {d: side, p: vp}; keys.append((q, vals[o[0]], vals[o[1]]))
            fl = np.stack([E[k][0] for k in keys], 1); xs = np.stack([E[k][1] for k in keys], 1)
            cnt = fl.sum(1)
            bad |= (cnt == 4) | (cnt == 1) | (cnt == 3)
            two = cnt == 2
            order = np.argsort(~fl, axis=1, kind="stable")
            P = xs[np.arange(N), order[:, 0]]; Q = xs[np.arange(N), order[:, 1]]
            M = .5*(P + Q)
            sgn = 2*side - 1
            gI = grad(idx, M)
            if variant == "own":
                gm = gI
            else:
                gm = .5*(gI + grad(idx + sgn*AX[d], M - sgn*AX[d]))
            n = gm/np.maximum(np.linalg.norm(gm, axis=1), 1e-300)[:, None]
            t = Q - P; L = np.linalg.norm(t, axis=1)
            m = np.cross(t, n); mn = np.linalg.norm(m, axis=1)
            m = m/np.maximum(mn, 1e-300)[:, None]
            m *= np.where(m[:, d]*sgn >= 0, 1, -1)[:, None]               # outward: along the face normal
            dl = t*np.where(np.einsum("ni,ni->n", t, np.cross(n, m)) >= 0, 1, -1)[:, None]
            w = two & (L > 1e-12)
            Msum[w] += (m*L[:, None])[w]; a[w] += .5*np.cross(M, dl)[w]; cen[w] += M[w]; nseg[w] += 1
    aa = np.einsum("ni,ni->n", a, a)
    ok = (~bad) & (nseg >= 3) & (aa > 1e-12)
    kap = np.full(N, np.nan)
    kap[ok] = -np.einsum("ni,ni->n", Msum[ok], a[ok])/aa[ok]/h
    cen = cen/np.maximum(nseg, 1)[:, None]
    if full:
        Msum[~ok] = 0; a[~ok] = 0
        return kap, cen, Msum, a
    return kap, cen


def cell_kappa(psi, idx, h):
    pc, g, H = clr.fit(psi, idx, h); s = clr.foot(pc, g, H)
    return clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)


def deliver(psi, idx, h, kind):
    """cell values of a kind; for a kind that ends with +union the tuple (conormal sums, area vectors, h); for
    cell@cut and cell@face the tuple ("cut" or "face", cell values, holds-its-closest-point flags, pc, g, H)."""
    if kind == "cell":
        return cell_kappa(psi, idx, h)
    if kind in ("cell@cut", "cell@face"):
        pc, g, H = clr.fit(psi, idx, h); s = clr.foot(pc, g, H)
        hold = np.max(np.abs(s), axis=1) <= 0.5*h*(1 + 1e-9)
        return (kind[5:], clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H), hold, pc, g, H, h)
    if kind.endswith("+union"):
        _, _, M, a = ci_kappa(psi, idx, h, kind[3:-6], True)
        return (M, a, h)
    return ci_kappa(psi, idx, h, kind[3:])[0]


def face_values(faces, supmap, kc):
    """mean of the finite cell values of each active face; value, weight, mask."""
    out, wts = [], []
    if isinstance(kc, tuple) and isinstance(kc[0], str):
        # cell@cut: the cut-cell choice of the solver (cutCellFootPointEvaluatedFace): where exactly one cell holds
        # its closest point the face takes that cell's value, else the mean. cell@face: where exactly one cell
        # holds, the quadric of that cell is evaluated at the closest point of the FACE centre; else the mean of
        # the two quadrics evaluated there.
        mode, kk, hold, pc, g, H, h = kc
        for d, (ii, jj, w) in enumerate(faces):
            a = supmap[tuple(ii.T)]; b = supmap[tuple(jj.T)]
            wa = np.where(hold[a] == hold[b], .5, hold[a].astype(float))
            if mode == "cut":
                k = wa*kk[a] + (1 - wa)*kk[b]
            else:
                ks = []
                for c, sg in ((a, +.5), (b, -.5)):
                    o = np.zeros(3); o[d] = sg*h           # the face centre from the cell centre
                    gf = g[c] + np.einsum("nij,j->ni", H[c], o)
                    pf = pc[c] + np.einsum("ni,i->n", g[c], o) + .5*np.einsum("i,nij,j->n", o, H[c], o)
                    sf = clr.foot(pf, gf, H[c])
                    ks.append(clr.kappa_of(gf + np.einsum("nij,nj->ni", H[c], sf), H[c]))
                k = wa*ks[0] + (1 - wa)*ks[1]
            out.append(k); wts.append(w)
        k = np.concatenate(out); w = np.concatenate(wts)
        return k, w, np.isfinite(k)
    if isinstance(kc, tuple):           # +union: the contour-integral curvature of the two patches of the face as one
        M, av, h = kc
        for ii, jj, w in faces:
            a = supmap[tuple(ii.T)]; b = supmap[tuple(jj.T)]
            Ms = M[a] + M[b]; As = av[a] + av[b]
            aa = np.einsum("ni,ni->n", As, As)
            with np.errstate(all="ignore"):
                k = np.where(aa > 1e-12, -np.einsum("ni,ni->n", Ms, As)/aa/h, np.nan)
            out.append(k); wts.append(w)
        k = np.concatenate(out); w = np.concatenate(wts)
        return k, w, np.isfinite(k)
    for ii, jj, w in faces:
        a = supmap[tuple(ii.T)]; b = supmap[tuple(jj.T)]
        ka, kb = kc[a], kc[b]
        fa, fb = np.isfinite(ka), np.isfinite(kb)
        k = np.where(fa & fb, .5*(ka + kb), np.where(fa, ka, kb))
        out.append(k); wts.append(w)
    k = np.concatenate(out); w = np.concatenate(wts)
    return k, w, np.isfinite(k)


class Quadric:
    """The frozen quadratic level set psi0 = (R/2) (x^2/a^2 + y^2/b^2 + z^2/c^2 - 1) on a shifted lattice."""
    def __init__(self, rh, axes=(1.0, 1.0, 1.0), R=1.0, shift=(0.31, 0.17, 0.43)):
        self.h = h = R/rh; self.R = R
        amax = max(axes)*R
        n = int(np.ceil((amax + 8*h)/h))*2 + 1
        ax = (np.arange(n) - n//2)*h
        c0 = np.array(shift)*h
        self.X = np.stack(np.meshgrid(ax - c0[0], ax - c0[1], ax - c0[2], indexing="ij"), -1)
        self.Hq = np.diag([R/(s*R)**2 for s in axes])            # psi0 = x.Hq.x/2 - R/2
        f = lambda x: .5*np.einsum("...i,ij,...j->...", x, self.Hq, x) - .5*R
        self.f = f
        self.psi0 = f(self.X)
        g = np.einsum("ij,...j->...i", self.Hq, self.X)
        band = np.abs(self.psi0)/np.maximum(np.linalg.norm(g, axis=-1), 1e-300) < 1.0*h
        alpha = (self.psi0 < 0).astype(float)
        sub = (np.arange(4) + .5)/4 - .5
        cnt = np.zeros_like(alpha)
        for a in sub:
            for b in sub:
                for c in sub:
                    cnt[band] += f(self.X[band] + np.array([a, b, c])*h) < 0
        alpha[band] = cnt[band]/64.0
        faces = []; sup = np.zeros(alpha.shape, bool)
        for d in range(3):
            sl0 = [slice(3, n - 4)]*3; sl1 = [slice(3, n - 4)]*3
            sl1[d] = slice(4, n - 3)
            w = np.abs(alpha[tuple(sl0)] - alpha[tuple(sl1)])
            ii = np.argwhere(w > 1e-12) + 3
            jj = ii.copy(); jj[:, d] += 1
            faces.append((ii, jj, w[w > 1e-12]))
            sup[tuple(ii.T)] = True; sup[tuple(jj.T)] = True
        self.faces = faces; self.sup = np.argwhere(sup)
        self.supmap = -np.ones(alpha.shape, int); self.supmap[sup] = np.arange(len(self.sup))

    def exact_faces(self):
        ks = []
        for ii, jj, w in self.faces:
            xf = .5*(self.X[tuple(ii.T)] + self.X[tuple(jj.T)])
            g = np.einsum("ij,nj->ni", self.Hq, xf); H = np.broadcast_to(self.Hq, (len(xf), 3, 3))
            s = clr.foot(self.f(xf), g, H)
            ks.append(clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H))
        return np.concatenate(ks)


def static(rhs, axes, kinds):
    for name, ax in (("sphere", (1.0, 1.0, 1.0)), ("ellipsoid", axes)):
        prev = {}
        for rh in rhs:
            Q = Quadric(rh, ax)
            kex = Q.exact_faces()
            for kind in kinds:
                kf, w, ok = face_values(Q.faces, Q.supmap, deliver(Q.psi0, Q.sup, Q.h, kind))
                e = np.sqrt(np.sum((w*(kf - kex)**2)[ok])/np.sum((w*kex**2)[ok]))
                o = ""
                if kind in prev and e > 0 and prev[kind][1] > 0:
                    o = "order %.2f" % (np.log(prev[kind][1]/e)/np.log(rh/prev[kind][0]))
                prev[kind] = (rh, e)
                print("STATIC %-9s R/h=%5.1f %-10s L2rel=%.3e faces %d without a value %d %s" %
                      (name, rh, kind, e, len(w), (~ok).sum(), o), flush=True)
                if kind.startswith("ci-") and not kind.endswith("+union"):      # the estimator alone: the cell value against the exact curvature at the patch centre
                    kc, cen = ci_kappa(Q.psi0, Q.sup, Q.h, kind[3:])
                    xo = Q.X[tuple(Q.sup.T)] + cen*Q.h
                    g = np.einsum("ij,nj->ni", Q.Hq, xo); H = np.broadcast_to(Q.Hq, (len(xo), 3, 3))
                    sx = clr.foot(Q.f(xo), g, H)
                    kx = clr.kappa_of(g + np.einsum("nij,nj->ni", H, sx), H)
                    okc = np.isfinite(kc)
                    ec = np.sqrt(np.mean((kc[okc] - kx[okc])**2)/np.mean(kx[okc]**2))
                    oc = ""
                    if (kind, "c") in prev:
                        oc = "order %.2f" % (np.log(prev[(kind, "c")][1]/ec)/np.log(rh/prev[(kind, "c")][0]))
                    prev[(kind, "c")] = (rh, ec)
                    # faces with a patch on both sides
                    both = np.concatenate([np.isfinite(kc[Q.supmap[tuple(ii.T)]]) & np.isfinite(kc[Q.supmap[tuple(jj.T)]]) for ii, jj, _ in Q.faces])
                    eb = np.sqrt(np.sum((w*(kf - kex)**2)[both])/np.sum((w*kex**2)[both]))
                    print("STATICC %-9s R/h=%5.1f %-10s cells: L2rel=%.3e (%d cells) %s; faces with two patches: L2rel=%.3e (%d of %d, weight share %.2f)" %
                          (name, rh, kind, ec, okc.sum(), oc, eb, both.sum(), len(both), w[both].sum()/w.sum()), flush=True)


def smooth(rhs, kinds):
    """A level set that is not a quadric: the signed distance r - R of the sphere (exact curvature 2/R)."""
    for rh in rhs:
        Q = Quadric(rh)
        psi = np.linalg.norm(Q.X, axis=-1) - Q.R
        for kind in kinds:
            kf, w, ok = face_values(Q.faces, Q.supmap, deliver(psi, Q.sup, Q.h, kind))
            e = np.sqrt(np.sum((w*(kf - 2/Q.R)**2)[ok])/np.sum(w[ok]*(2/Q.R)**2))
            print("SMOOTH distance-sphere R/h=%5.1f %-16s L2rel=%.3e faces %d without a value %d" %
                  (rh, kind, e, len(w), (~ok).sum()), flush=True)


def response(rh, ls, fields, kinds, eps=1e-7):
    C = clr.Case(rh); R = C.R; h = C.h
    xf = np.concatenate([.5*(np.stack([C.X[tuple(ii.T)], C.Y[tuple(ii.T)], C.Z[tuple(ii.T)]], 1)
                             + np.stack([C.X[tuple(jj.T)], C.Y[tuple(jj.T)], C.Z[tuple(jj.T)]], 1)) for ii, jj, _ in C.faces])
    ctf = xf[:, 2]/np.linalg.norm(xf, axis=1)
    for l in ls:
        Pl = np.polynomial.legendre.legval(C.ct, [0]*l + [1])
        Plf = np.polynomial.legendre.legval(ctf, [0]*l + [1])
        ref = (l - 1)*(l + 2)/R**2*Plf
        for field in fields:
            dpsi = C.psi0*Pl if field == "gauge" else -(C.r/R)*C.xi_r(field, l, Pl)
            for kind in kinds:
                kp, w, okp = face_values(C.faces, C.supmap, deliver(C.psi0 + eps*dpsi, C.sup, h, kind))
                km, _, okm = face_values(C.faces, C.supmap, deliver(C.psi0 - eps*dpsi, C.sup, h, kind))
                ok = okp & okm
                dk = ((kp - km)/(2*eps))[ok]; wr = w[ok]; rf = ref[ok]
                S = np.sum(wr*dk*rf)/np.sum(wr*rf*rf)
                rest = dk if field == "gauge" else dk - S*rf
                rel = np.sqrt(np.sum(wr*rest**2)/np.sum(wr*rf**2))
                print("RESPONSE R/h=%5.1f l=%2d %-8s %-10s S=%+.4f rest/ref=%.3e faces %d of %d" %
                      (rh, l, field, kind, 0.0 if field == "gauge" else S, rel, ok.sum(), len(ok)), flush=True)


def stored(case, times, n, L, R, kinds):
    h = L/n
    ax = (np.arange(n) + .5)*h - L/2
    X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1)
    for tn in times:
        txt = open(os.path.join(case, tn, "psi")).read(); i = txt.index("internalField"); j = txt.index("(", i)
        k = txt.index("\n)\n", j)
        psi = np.array(txt[j + 1:k].split(), float).reshape(n, n, n).transpose(2, 1, 0)
        p = psi if psi[n//2, n//2, n//2] < 0 else -psi
        cut = np.zeros(p.shape, bool); c = (slice(4, n - 4),)*3
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                for dk in (-1, 0, 1):
                    if di or dj or dk:
                        cut[c] |= (p[c]*p[4 + di:n - 4 + di, 4 + dj:n - 4 + dj, 4 + dk:n - 4 + dk] < 0)
        idx = np.argwhere(cut)
        rowmap = -np.ones(p.shape, int); rowmap[tuple(idx.T)] = np.arange(len(idx))
        xc = X[tuple(idx.T)]
        pairs = []
        for d in range(3):
            r2 = rowmap[tuple((idx + AX[d]).T)]
            pairs.append((np.where(r2 >= 0)[0], r2[r2 >= 0]))
        ra = np.concatenate([q[0] for q in pairs]); rb = np.concatenate([q[1] for q in pairs])
        patch = np.isfinite(ci_kappa(p, idx, h, "own")[0])
        fsel = patch[ra] | patch[rb]             # the faces with a patch in one of their cells or in both

        def report(tag, kk, xo, wt=None):
            ok = np.isfinite(kk)
            co = xo[ok, 0]/np.linalg.norm(xo[ok], axis=1)
            B = np.stack([np.ones(ok.sum()), .5*(3*co*co - 1), (35*co**4 - 30*co*co + 3)/8], 1)
            cf = np.linalg.lstsq(B, kk[ok], rcond=None)[0]; res = kk[ok] - B @ cf
            extra = "" if wt is None else " area-weighted rms %.4f" % np.sqrt(np.sum(wt[ok]*res**2)/np.sum(wt[ok]))
            print("STORED %.4f %-22s fit %.4f %+.4f %+.4f rms %.4f largest %.3f n %d%s" %
                  (float(tn)*1e3, tag, *cf, np.sqrt(np.mean(res**2)), np.abs(res).max(), ok.sum(), extra), flush=True)

        for kind in kinds:
            if kind == "cell+face":      # the mean of the two cells of a face, on the faces of the joined patches
                pc, g, H = clr.fit(p, idx, h); s = clr.foot(pc, g, H)
                kk = clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)*R
                report(kind, (.5*(kk[ra] + kk[rb]))[fsel], (.5*(xc[ra] + s[ra] + xc[rb] + s[rb]))[fsel])
                continue
            if kind.endswith("+union"):
                _, cen, M, av = ci_kappa(p, idx, h, kind[3:-6], True)
                Ms = M[ra] + M[rb]; As = av[ra] + av[rb]; aa = np.einsum("ni,ni->n", As, As)
                A1 = np.linalg.norm(av[ra], axis=1); A2 = np.linalg.norm(av[rb], axis=1)
                kf = np.where(aa > 1e-12, -np.einsum("ni,ni->n", Ms, As)/np.maximum(aa, 1e-300)/h, np.nan)*R
                xf = (A1[:, None]*(xc[ra] + cen[ra]*h) + A2[:, None]*(xc[rb] + cen[rb]*h))/np.maximum(A1 + A2, 1e-300)[:, None]
                report(kind, kf[fsel], xf[fsel], np.sqrt(aa)[fsel])
                continue
            if kind == "cell":
                pc, g, H = clr.fit(p, idx, h); s = clr.foot(pc, g, H)
                kk = clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)*R
                kk[np.max(np.abs(s), axis=1) > 0.5*h*(1 + 1e-9)] = np.nan       # the cells that hold their closest point
                xo = X[tuple(idx.T)] + s
            else:
                kk, cen = ci_kappa(p, idx, h, kind[3:]); kk = kk*R
                xo = X[tuple(idx.T)] + cen*h
            report(kind, kk, xo)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--static", action="store_true"); ap.add_argument("--response", action="store_true")
    ap.add_argument("--smooth", action="store_true")
    ap.add_argument("--case", default=""); ap.add_argument("times", nargs="*")
    ap.add_argument("--rh", default="10,13.3,20,26.6"); ap.add_argument("--axes", default="1.2,0.9,0.9")
    ap.add_argument("--l", default="8,16,24,32,40"); ap.add_argument("--fields", default="flat")
    ap.add_argument("--kinds", default="cell,ci-own,ci-shared")
    ap.add_argument("--n", type=int, default=80); ap.add_argument("--L", type=float, default=0.006)
    ap.add_argument("--R", type=float, default=1e-3)
    a = ap.parse_args()
    np.seterr(all="ignore")
    kinds = a.kinds.split(","); rhs = [float(x) for x in a.rh.split(",")]
    if a.static:
        static(rhs, tuple(float(x) for x in a.axes.split(",")), kinds)
    if a.smooth:
        smooth(rhs, kinds)
    if a.response:
        response(rhs[0], [int(x) for x in a.l.split(",")], a.fields.split(","), kinds)
    if a.case:
        stored(a.case, a.times, a.n, a.L, a.R, kinds)
