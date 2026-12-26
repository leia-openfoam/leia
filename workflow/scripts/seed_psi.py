#!/usr/bin/env python3
"""A small seed on the level set of a drop at rest (STATUS 11.49 item 78, 2026-12-26; stage 1 of
docs/sl-amr/plan-overdamping.md). Serial 0/psi of a uniform n^3 case in a box of edge L, drop in the box centre.

  python3 seed_psi.py <case dir> gauge|wrinkle <amplitude> [--n 80] [--L 0.006] [--l 21]     (edits 0/psi)
  python3 seed_psi.py --test                                                                 (the numbers of the seeds)

  gauge     psi <- psi (1 + a q w): the zero set does not move, |grad psi| changes. The exact answer is rest.
  wrinkle   psi <- psi - a h |grad psi| q w: the zero set moves by a q cells, |grad psi| stays to first order.
  q         a fixed random pattern along the interface, constant along the normal: the sum of 60 plane waves
            cos(l e_k . u + p_k) of the unit vector u from the centre, scaled to rms 1. l = 21 is a wavelength of 4 cells at
            R/h = 13.3. The random numbers have a fixed seed, so every arm gets the same q.
  w         1 within 6 cells of the zero set, a cosine to 0 at 10 cells. No seed at the walls or at the centre.
With equal a the two seeds change psi by the same amount one cell off the zero set."""
import sys
import numpy as np

def pattern(u, l):
    g = np.random.default_rng(20261226); e = g.normal(size=(60, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; p = g.uniform(0, 2*np.pi, 60)
    f = lambda v: np.cos(l*v @ e.T + p).sum(-1)
    s = g.normal(size=(40000, 3)); s /= np.linalg.norm(s, axis=1)[:, None]; r = f(s)
    return (f(u) - r.mean())/r.std()

def seed(psi, kind, a, n, L, l):
    """psi indexed x, y, z"""
    h = L/n; ax = (np.arange(n) + .5)*h - L/2; X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1)
    gm = np.sqrt(sum(g*g for g in np.gradient(psi, h))); d = np.abs(psi)/np.maximum(gm, 1e-300)/h
    w = np.where(d < 6, 1, np.where(d < 10, .5*(1 + np.cos(np.pi*(d - 6)/4)), 0)); out = psi.copy(); s = w > 0
    q = pattern(X[s]/np.linalg.norm(X[s], axis=1)[:, None], l)
    out[s] = psi[s]*(1 + a*q*w[s]) if kind == "gauge" else psi[s] - a*h*gm[s]*q*w[s]
    return out

def main():
    a = sys.argv[1:]; opt = {"n": 80, "L": .006, "l": 21}; pos = []
    i = 0
    while i < len(a):
        if a[i] in ("--n", "--L", "--l"): opt[a[i][2:]] = float(a[i + 1]); i += 2
        else: pos.append(a[i]); i += 1
    n, L, l = int(opt["n"]), opt["L"], opt["l"]; h = L/n
    if pos and pos[0] == "--test":
        import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import curvature_linear_response as clr
        ax = (np.arange(n) + .5)*h - L/2; r2 = sum(x*x for x in np.meshgrid(ax, ax, ax, indexing="ij")); p0 = (r2 - 1e-6)/2e-3
        idx = np.argwhere(np.abs(p0) < .87*h); rm = lambda f: np.sqrt(np.mean(f**2))
        def read(p):
            pc, g, H = clr.fit(p, idx, h); s = clr.foot(pc, g, H); k = clr.kappa_of(g + np.einsum("nij,nj->ni", H, s), H)*1e-3
            x = np.stack([ax[idx[:, d]] for d in range(3)], 1) + s; I = tuple(idx.T); v = p[I].copy(); gr = np.zeros((len(idx), 3))
            for d in range(3):
                e = np.eye(3, dtype=int)[d]; a1 = p[tuple((idx + e).T)]; a0 = p[tuple((idx - e).T)]; v += a1 + a0; gr[:, d] = .5*(a1 - a0)
            return np.linalg.norm(x, axis=1)/h, k, v/7/np.linalg.norm(gr, axis=1)
        b = read(p0)
        for kind in ("gauge", "wrinkle"):
            q = read(seed(p0, kind, 1e-3, n, L, l))
            print("SEED %-8s a = 1e-3: rms change of the zero set of the cell quadric %.3e cells, of the interface plane %.3e cells, of kappa R %.3e" % (kind, rm(q[0] - b[0]), rm(q[2] - b[2]), rm(q[1] - b[1])))
        print("exact kappa R of the wrinkle: %.3e" % ((l - 1)*(l + 2)*1e-3*h/1e-3))
        return
    f = pos[0] + "/0/psi"; t = open(f).read(); i = t.index("internalField"); s = t.index("(", t.index("\n", i)) + 1; e = t.index("\n)\n", s)
    p = np.array(t[s:e].split(), float).reshape(n, n, n).transpose(2, 1, 0)
    q = seed(p, pos[1], float(pos[2]), n, L, l)
    open(f, "w").write(t[:s] + "\n" + "\n".join(repr(float(x)) for x in q.transpose(2, 1, 0).ravel()) + t[e:])
    print("seed_psi: %s, amplitude %s, l = %g: %d values changed, rms change %.3e m" % (pos[1], pos[2], l, (q != p).sum(), np.sqrt(np.mean((q - p)[q != p]**2))))
if __name__ == "__main__": main()
