#!/usr/bin/env python3
"""phase_indicator_sphere.py OUT: the volume fraction of a sphere and an ellipsoid at rest (STATUS 11.49 item 177).

Reads OUT/alpha/<shape>_<type>_N<N>.alpha and .csv of phase_indicator_sphere.sh.
dV = sum(alpha) h^3 / V - 1 with the exact volume V = 4 pi a b c / 3;  E = sum|alpha - alpha_exact| / sum(alpha_exact).
The exact fraction of a cell: 1 or 0 when the convex function F = sum(((x - c)/a)^2) - 1 has one sign in the cell (its
largest value is at a corner, its smallest value at the point of the cell that is closest to c); else the integral, over
the cell face across the largest component of grad F at the cell centre, of the length of the ellipsoid chord in the cell
(8 x 8 panels with 3 x 3 Gauss points). 'quad' is the error of the sum of these fractions against V.
Cell (i, j, k) of blockMesh has the label i + N (j + N k). c = dV / (h/R)^2 for the spheres."""
import numpy as np, sys, re, glob, os
SHAPES = {"sphereQ": ((.35, .35, .35), (.15, .15, .15)), "sphereD": ((.35, .35, .35), (.15, .15, .15)), "ellipsoidQ": ((.47, .52, .49), (.3, .2, .15))}
def read_alpha(f, n):
    t = open(f).read(); h = t[t.index("internalField"):]
    u = re.match(r"internalField\s+uniform\s+(\S+);", h)
    if u: return np.full(n, float(u.group(1)))
    c = re.match(r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(", h); return np.array(h[c.end():h.index(")", c.end())].split(), float)
gx, gw = np.polynomial.legendre.leggauss(3); P = 8
qx = np.concatenate([(p + .5 + gx/2)/P - .5 for p in range(P)]); qw = np.concatenate([gw/2/P for p in range(P)])     # on (-1/2, 1/2), weights sum to 1
def exact_alpha(N, cen, ax):
    h = 1/N; g = (np.arange(N) + .5)*h; X = np.stack(np.meshgrid(g, g, g, indexing="ij")[::-1], -1)                # X[k, j, i] = (x, y, z)
    cen = np.array(cen); ax = np.array(ax); d = X - cen
    fmax = ((abs(d) + h/2)**2/ax**2).sum(-1) - 1; fmin = (np.maximum(abs(d) - h/2, 0)**2/ax**2).sum(-1) - 1
    al = np.where(fmax <= 0, 1., 0.); cutc = (fmax > 0) & (fmin < 0); xc = X[cutc]; dc = xc - cen; m = np.argmax(abs(dc)/ax**2, 1); out = np.zeros(len(xc))
    for a in range(3):
        s = m == a
        if not s.any(): continue
        u, v = [i for i in range(3) if i != a]; x = xc[s]
        U = x[:, u, None, None] + qx[None, :, None]*h; V = x[:, v, None, None] + qx[None, None, :]*h
        rem = 1 - ((U - cen[u])/ax[u])**2 - ((V - cen[v])/ax[v])**2; half = ax[a]*np.sqrt(np.maximum(rem, 0))
        lo = np.maximum(x[:, a, None, None] - h/2, cen[a] - half); hi = np.minimum(x[:, a, None, None] + h/2, cen[a] + half)
        out[s] = (np.where(rem > 0, np.maximum(hi - lo, 0), 0)*qw[None, :, None]*qw[None, None, :]).sum((1, 2))/h
    al[cutc] = out; return al.ravel()                                                                                  # [k, j, i] ravel = label i + N (j + N k)
OUT = sys.argv[1]; rows = {}
for f in sorted(glob.glob(OUT + "/alpha/*.alpha")):
    s, pi, N = re.match(r"(\w+?)_(\w+)_N(\d+)\.alpha", os.path.basename(f)).groups(); N = int(N); cen, ax = SHAPES[s]
    al = read_alpha(f, N**3); ae = exact_alpha(N, cen, ax); V = 4*np.pi*ax[0]*ax[1]*ax[2]/3*N**3
    vcsv = float(open(f[:-6] + ".csv").read().split("\n")[1].split(",")[1]); assert abs(al.sum()/N**3 - vcsv) < 1e-9*vcsv
    rows[(s, pi, N)] = (al.sum()/V - 1, abs(al - ae).sum()/ae.sum(), ae.sum()/V - 1)
for s in SHAPES:
    for pi in ("detrixheAslam", "quadricRoots"):
        Ns = sorted(N for (a, b, N) in rows if a == s and b == pi)
        if not Ns: continue
        print(f"{s}, {pi}\n      N   R/h          dV   order            E   order        quad" + ("        c" if s[:6] == "sphere" else ""))
        for i, N in enumerate(Ns):
            dv, e, q = rows[(s, pi, N)]; o = lambda j: "     " if i == 0 else f"{np.log(abs(rows[(s, pi, Ns[i - 1])][j]/rows[(s, pi, N)][j]))/np.log(N/Ns[i - 1]):5.2f}"
            print(f"  {N:5d} {min(SHAPES[s][1])*N:5.1f} {dv:+11.4e}   {o(0)}   {e:10.4e}   {o(1)}   {q:+9.1e}" + (f"   {dv*(.15*N)**2:+6.3f}" if s[:6] == "sphere" else ""))
