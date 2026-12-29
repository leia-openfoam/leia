#!/usr/bin/env python3
"""compact_order.py FIELDS N ARM...: frozen sheet with a cubic fit of the 27 values and the 27 gradients of the one-ring (STATUS 11.49 item 165).
ARM = quadratic | A (gradients from the quadratic fit) | B (gradient transported) | stability."""
import sys, os, math, itertools, numpy as np
arms = sys.argv[3:]; sys.argv = sys.argv[:3]; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "why_worse.py")).read())
E3 = [e for e in itertools.product(range(4), repeat=3) if 1 <= sum(e) <= 3]                            # powers of x, y, z; 19 terms
mono = lambda x, y, z: np.array([x**a*y**b*z**c + 0.*x for a, b, c in E3])
def dmono(l, x, y, z):
    r = []
    for e in E3:
        f = list(e); n = f[l]; f[l] = max(n - 1, 0); r.append(n*x**f[0]*y**f[1]*z**f[2] + 0.*x)
    return np.array(r)
rv = np.array([mono(float(o[2]), float(o[1]), float(o[0])) for o in O]); rg = [np.array([dmono(l, float(o[2]), float(o[1]), float(o[0])) for o in O]) for l in range(3)]
wg = np.where(w > 0, w, 1.); MM = rv.T@(w[:, None]*rv) + sum(g.T@(wg[:, None]*g) for g in rg)
CV = np.linalg.solve(MM, rv.T*w); CG = [np.linalg.solve(MM, g.T*wg) for g in rg]; iC = O.index((0, 0, 0)); CV[:, iC] -= CV.sum(1)   # coefficients from values, gradients (times h)
def kernels(z):
    m = mono(*z); kv = m@CV; kv[iC] += 1; K = [[kv.reshape(3, 3, 3)] + [(m@CG[l]).reshape(3, 3, 3) for l in range(3)]]
    for q in range(3): dm = dmono(q, *z); K.append([(dm@CV).reshape(3, 3, 3)] + [(dm@CG[l]).reshape(3, 3, 3) for l in range(3)])
    return K
A0 = A.copy(); A0[:, iC] -= A0.sum(1); GR = [A0[l].reshape(3, 3, 3) for l in range(3)]                    # gradient (times h) of the quadratic fit
def alpha3(p, g):                                                                                      # volume fraction from the cubic fit
    nb = lambda f: np.stack([f[P+o[0]:P+o[0]+N, P+o[1]:P+o[1]+N, P+o[2]:P+o[2]+N].ravel() for o in O]); v = nb(p); q = v[iC]; near = np.abs(q) <= 3*np.abs(v - q).max(0); a = (q < 0).astype(float)
    c = CV@v[:, near] + sum(CG[l]@nb(g[l])[:, near] for l in range(3)); q = q[near]; t = 0; m = 4; s = (np.arange(m) + .5)/m - .5
    for z, y, x in itertools.product(s, s, s): t = t + cut(q + mono(x, y, z)@c, *(dmono(l, x, y, z)@c/m for l in range(3)))
    a[near] = t/m**3; return a
def growth(kind, n=4000):
    r = np.random.default_rng(1); best = 0; off = np.array([(o[2], o[1], o[0]) for o in O], float)
    for i in range(n):
        th = r.uniform(-math.pi, math.pi, 3)*(1 if i % 4 else .2); z = r.uniform(-.5, .5, 3); ph = np.exp(1j*off@th); K = np.array([[np.sum(k.ravel()*ph) for k in row] for row in kernels(z)])
        if kind == "B": g = np.abs(np.linalg.eigvals(K)).max()
        elif kind == "A": g = abs(K[0, 0] + sum(K[0, 1 + l]*np.sum(GR[l].ravel()*ph) for l in range(3)))
        else: g = abs(np.sum(fitkernel(z).ravel()*ph))
        best = max(best, g)
    return best
for arm in arms:
    if arm == "stability":
        for k in ("quadratic", "A", "B"): print(f"largest growth factor {k}: {growth(k):.6f}")
        continue
    nq = math.ceil(.05/(.1*h*math.sqrt(3))); ds = .05/nq; z = -ds*n0/h; K = [[kern(k) for k in row] for row in kernels(z)]; Kq = kern(fitkernel(z)); Gk = [kern(k) for k in GR]
    p = psi(0.); g = list(np.fromfile(F + "/grad_000.bin").reshape(3, L, L, L)); pos = 0; cv = lambda f, k: convolve(f, k, mode="nearest"); e0 = norm(alpha(p) - ref(0.))
    print(f"N {N} {arm} start error {e0:.4f}" + (f", cubic with gradient {norm(alpha3(p, g) - ref(0.)):.4f}" if arm == "B" else ""))
    for s in (.05, .1, .2):
        for _ in range(round((s - pos)/ds)):
            if arm == "quadratic": p = cv(p, Kq)
            else:
                if arm == "A": g = [cv(p, k) for k in Gk]
                new = [sum(cv(f, k) for f, k in zip([p] + g, row)) for row in (K if arm == "B" else K[:1])]; p = new[0]; g = new[1:] if arm == "B" else g
        pos = s; a = alpha(p); print(f"N {N} {arm} {s} transport {norm(a - alpha(psi(s))):.4f} error {norm(a - ref(s)):.4f}" + (f", read with the cubic and the gradient {norm(alpha3(p, g) - ref(s)):.4f}" if arm == "B" else ""), flush=True)
