#!/usr/bin/env python3
"""Static capillary-power gate (2026-12-15).

For a FROZEN interface and a prescribed divergence-free linear velocity
u(x) = G (x - c), compute the discrete capillary power of every curvature
delivery in leiaTestFaceCurvatureField.csv (the per-active-face dump of
leiaTestMeanCurvature):

    P_h / sigma = sum_f kappa_f (alpha_N - alpha_P) phi_f,    phi_f = u(C_f) . S_f,

which is the face form of the solver's energy record (writeDropletMetrics.H:
sum_f G_f phi_f / (|S_f| deltaCoeff_f) with G_f = sigma kappa_f snGrad(alpha) |S_f|).
It compares P_h with
  * the same sum with the EXACT curvature at the face centre (the discrete
    reference: only the curvature differs), and
  * the continuum value -dA/dt of the ellipsoid whose semi-axes move with the
    flow, a_i' = G_ii a_i (DERIVED: a diagonal linear flow maps the ellipsoid
    to an ellipsoid; the capillary power is -sigma dA/dt).

The mesh must be the uniform hexahedral blockMesh mesh with axis-aligned faces
and owner -> neighbour along +x, +y, +z (true for blockMesh internal faces).
The face normal is the axis whose coordinate sits on a grid plane; h = sqrt(|S_f|).

Also prints WHERE the power error of each delivery sits: the sum of
(kappa_f - kappa_exact)(alpha_N - alpha_P) phi_f in bins of the polar angle of
the face centre about the long axis.

Usage: static_capillary_power.py --center cx cy cz --axes a b c [--origin ox oy oz]
       --gradient gxx gyy gzz  dump1.csv [dump2.csv ...]
"""
import argparse
import csv
import math
import sys

MODELS = ["solverCellFootEvalFace_fp0", "solverFootEvalFace_fp0",
          "solverCellCentreInverse_fp1", "solverStabFootFace_fp1",
          "quadraticCellCentre_fp0"]


def ellipsoid_area(a, b, c, n=600):
    """Surface area of the ellipsoid by midpoint quadrature in (theta, phi)."""
    area = 0.0
    dt = math.pi/n
    dp = 2*math.pi/(2*n)
    for i in range(n):
        t = (i + 0.5)*dt
        st, ct = math.sin(t), math.cos(t)
        for j in range(2*n):
            p = (j + 0.5)*dp
            sp, cp = math.sin(p), math.cos(p)
            # |r_t x r_p| for r = (a st cp, b st sp, c ct)
            nx = b*c*st*st*cp
            ny = a*c*st*st*sp
            nz = a*b*st*ct
            area += math.sqrt(nx*nx + ny*ny + nz*nz)*dt*dp
    return area


def continuum_power(axes, g, eps=1e-6):
    """-dA/dt per unit sigma for a_i' = g_i a_i (central difference)."""
    ap = [axes[i]*(1 + eps*g[i]) for i in range(3)]
    am = [axes[i]*(1 - eps*g[i]) for i in range(3)]
    return -(ellipsoid_area(*ap) - ellipsoid_area(*am))/(2*eps)


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    return rows


def face_axis(x, origin, h):
    """Index of the coordinate on a grid plane (fraction of (x-o)/h near 0)."""
    d = []
    for i in range(3):
        s = (x[i] - origin[i])/h
        d.append(abs(s - round(s)))
    k = min(range(3), key=lambda i: d[i])
    others = sorted(d[j] for j in range(3) if j != k)
    if d[k] > 0.1 or others[0] < 0.4:
        raise ValueError(f"face at {x} is not on a grid plane (fractions {d})")
    return k


def analyse(path, center, axes, g, origin, nbins=6):
    rows = load(path)
    models = [m for m in MODELS if m in rows[0]]
    P = {m: 0.0 for m in models}
    P["exact"] = 0.0
    bins = {m: [0.0]*nbins for m in models}
    absP = 0.0
    h = None
    for r in rows:
        x = (float(r["x"]), float(r["y"]), float(r["z"]))
        magSf = float(r["magSf"])
        if h is None:
            h = math.sqrt(magSf)
        k = face_axis(x, origin, h)
        u_k = g[k]*(x[k] - center[k])
        phi = u_k*magSf
        dalpha = float(r["snGradAlpha"])*h
        w = dalpha*phi
        ke = float(r["kappaExact"])
        P["exact"] += ke*w
        absP += abs(ke*w)
        # polar angle of the face centre about the x axis (the long axis)
        d = [x[i] - center[i] for i in range(3)]
        ct = d[0]/max(math.sqrt(d[0]**2 + d[1]**2 + d[2]**2), 1e-300)
        b = min(int((ct + 1)/2*nbins), nbins - 1)
        for m in models:
            km = float(r[m])
            P[m] += km*w
            bins[m][b] += (km - ke)*w
    return h, len(rows), models, P, bins, absP


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--center", nargs=3, type=float, required=True)
    ap.add_argument("--axes", nargs=3, type=float, required=True)
    ap.add_argument("--origin", nargs=3, type=float, default=[0.0, 0.0, 0.0])
    ap.add_argument("--gradient", nargs=3, type=float, default=[-2.0, 1.0, 1.0])
    ap.add_argument("dumps", nargs="+")
    a = ap.parse_args()
    g = a.gradient
    if abs(sum(g)) > 1e-12:
        sys.exit("the gradient must be traceless (divergence-free flow)")
    Pc = continuum_power(a.axes, g)
    print(f"# G = diag{tuple(g)}, axes {tuple(a.axes)}, continuum -dA/dt = {Pc:.6e}")
    print("# per dump: N_faces, h, P_exact_kappa/P_continuum - 1, then per model "
          "P_model/P_exact_kappa - 1")
    for p in a.dumps:
        h, n, models, P, bins, absP = analyse(p, a.center, a.axes, g, a.origin)
        line = [f"h={h:.4e} faces={n} exactK/cont-1={P['exact']/Pc - 1:+.3e}"]
        for m in models:
            line.append(f"{m.split('_')[0]}={P[m]/P['exact'] - 1:+.3e}")
        print(p)
        print("   " + "  ".join(line))
        print("   power error by bins of cos(polar angle about x), "
              "relative to |P_exact| (bins from -1 to +1):")
        for m in models:
            print("     %-28s" % m + " ".join("%+.2e" % (v/abs(P["exact"])) for v in bins[m]))


if __name__ == "__main__":
    main()
