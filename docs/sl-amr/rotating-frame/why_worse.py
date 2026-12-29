#!/usr/bin/env python3
"""why_worse.py FIELDS N ARM...: the frozen sheet with one change for each arm (hypotheses of STATUS 11.49 item 161).
FIELDS holds psi_<s>.bin and surface.bin (frozen_sheet_fields.cpp), ref_<s>.bin (frozen_sheet_compare.cpp), plic_<s> (the alpha.water of plicRDF).
ARM = <kernel>:<profile>:<Courant>; kernel fit | t3 | t5 | t7 | once (one interpolation with t3); profile psi | distance."""
import sys, re, math, itertools, numpy as np
from scipy.ndimage import convolve
from scipy.spatial import cKDTree
F, N = sys.argv[1], int(sys.argv[2]); P = 10; L = N + 2*P; h = 1/N; V0 = 4/3*math.pi*.15**3
n0 = np.array([-1, -1, 1])/math.sqrt(3); O = list(itertools.product((-1, 0, 1), repeat=3))          # offsets z, y, x
basis = lambda x, y, z: np.array([x, y, z, x*x, y*y, z*z, x*y, y*z, x*z])
rows = np.array([basis(o[2], o[1], o[0]) for o in O], float); w = np.array([0 if o == (0, 0, 0) else 1/sum(q*q for q in o) for o in O])
A = np.linalg.solve(rows.T@(w[:, None]*rows), rows.T*w)                                             # 9 x 27, for the differences to the centre
def kern(W): return W[::-1, ::-1, ::-1]                                                              # convolve flips
def fitkernel(z):
    k = basis(*z)@A; k[O.index((0, 0, 0))] += 1 - k.sum(); return k.reshape(3, 3, 3)
def tensor(z, p):
    q = np.arange(p) - p//2; l = [np.array([np.prod([(t - a)/(b - a) for a in q if a != b]) for b in q]) for t in z]
    return np.einsum("k,j,i->kji", l[2], l[1], l[0])
def cut(q, a, b, c):
    m = np.abs(np.stack([a, b, c])) + 1e-14; S = m.sum(0); m = np.maximum(m, 1e-6*S); S2 = m.sum(0); e = S2/2 - q; s = 0
    g0 = np.clip(e, 0, S2)
    for bits in itertools.product((0, 1), repeat=3):
        g = np.maximum(g0 - sum(m[i]*bits[i] for i in range(3)), 0); s = s + (-1)**sum(bits)*g**3
    return np.where(e <= 0, 0., np.where(e >= S2, 1., np.clip(s/(6*m[0]*m[1]*m[2]), 0, 1)))
def alpha(p):                                                                                         # as in frozen_sheet_compare.cpp
    lo = p; big = 0; box = (slice(P, -P),)*3; q = p[box].ravel()
    nb = np.stack([p[P+o[0]:P+o[0]+N, P+o[1]:P+o[1]+N, P+o[2]:P+o[2]+N].ravel() - q for o in O]); big = np.abs(nb).max(0); near = np.abs(q) <= 3*big
    a = (q < 0).astype(float); g = A@nb[:, near]; c = q[near]; t = 0; m = 4; s = (np.arange(m) + .5)/m - .5
    for z, y, x in itertools.product(s, s, s):
        t = t + cut(c + basis(x, y, z)@g, (g[0] + 2*g[3]*x + g[6]*y + g[8]*z)/m, (g[1] + 2*g[4]*y + g[6]*x + g[7]*z)/m, (g[2] + 2*g[5]*z + g[7]*y + g[8]*x)/m)
    a[near] = t/m**3; return a
psi = lambda s: np.fromfile(f"{F}/psi_{round(1000*s):03d}.bin").reshape(L, L, L)
ref = lambda s: np.fromfile(f"{F}/ref_{round(1000*s):03d}.bin")
su = np.fromfile(F + "/surface.bin").reshape(-1, 7); tree = cKDTree(su[:, :3])
g1 = (np.arange(L) - P + .5)*h; Z, Y, X = np.meshgrid(g1, g1, g1, indexing="ij"); xyz = np.stack([X, Y, Z], -1).reshape(-1, 3)
def distance(s):
    d, i = tree.query(xyz - s*n0, workers=2); r = np.einsum("ij,ij->i", xyz - s*n0 - su[i, :3], su[i, 3:6]); m = np.where((d < .01) & (np.abs(r) > .3*d), np.abs(r), d)
    return (np.sign(psi(s)).ravel()*m).reshape(L, L, L)
inner = np.stack(np.meshgrid(*(((np.arange(N) + .5)*h,)*3), indexing="ij"), -1).reshape(-1, 3)[:, ::-1]
def classes(e, s):
    t = su[tree.query(inner - s*n0, workers=2)[1], 6]*N; return " ".join(f"{np.abs(e[(t >= a) & (t < b)]).sum()*h**3/V0:.3f}" for a, b in ((0, 1), (1, 2), (2, 4), (4, 99)))
norm = lambda e: np.abs(e).sum()*h**3/V0
for arm in sys.argv[3:]:
    if arm == "plic":
        t = su[tree.query(inner, workers=2)[1], 6]*N; r = ref(0)
        print(f"N {N} liquid in the classes of the thickness 0-1 1-2 2-4 4- cells:", " ".join(f"{r[(t >= a) & (t < b)].sum()*h**3/V0:.3f}" for a, b in ((0, 1), (1, 2), (2, 4), (4, 99))))
        for s in (.05, .1, .2):
            f = open(f"{F}/plic_{s}").read(); x = np.array(re.search(r"nonuniform List<scalar>\s*\d+\s*\((.*?)\)", f, re.S).group(1).split(), float); e = x - ref(s)
            print(f"N {N} plicRDF {s} error {norm(e):.4f} by thickness {classes(e, s)}")
        continue
    k, pr, C = arm.split(":"); C = float(C); fld = psi if pr == "psi" else distance; p = fld(0.); print(f"N {N} {arm} start error {norm(alpha(p) - ref(0.)):.4f}")
    if k == "once":                                                                                    # exact way back, one interpolation
        sh = -.2*n0/h; near = np.rint(sh).astype(int); q = convolve(p, kern(tensor(sh - near, 3)), mode="nearest"); p = np.roll(q, tuple(-near[::-1]), (0, 1, 2)); st = [(.2, 0)]
    else: st = [(.05, 0), (.1, 0), (.2, 0)]
    nq = math.ceil(.05/(C*h*math.sqrt(3))); ds = .05/nq; z = -ds*n0/h; K = kern(fitkernel(z) if k == "fit" else tensor(z, int(k[1]))) if k != "once" else None; pos = 0
    for s, _ in st:
        if K is not None:
            for _ in range(round((s - pos)/ds)): p = convolve(p, K, mode="nearest")
            pos = s
        a = alpha(p); e = a - ref(s); b = alpha(fld(s)); print(f"N {N} {arm} {s} transport {norm(a - b):.4f} error {norm(e):.4f} by thickness {classes(e, s)} | transport by thickness {classes(a - b, s)}", flush=True)
