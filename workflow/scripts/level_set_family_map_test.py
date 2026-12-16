#!/usr/bin/env python3
"""Level-set-family map of the curvature, static test on the transported states (2026-12-16).

QUESTION (supervisor, 2026-12-16: "yes"). The per-cell delivery evaluates the cell's quadratic fit at the
closest point and over-damps the oscillating droplet; the parallel surface evaluates the fit at the cell
centre and maps the curvature with the distance model, and does not over-damp. Does a map from the centre
that does NOT assume parallel level sets keep the advantage of the centre evaluation?

DERIVED (STATUS 11.49 item 25). For the level sets Gamma_s = {psi = s}, the normal speed per unit level is
V = 1/|grad psi|, and the mean curvature (kappa = div n) changes as
    d kappa/ds = -(Delta_s V + |A|^2 V),
so to first order from the cell centre to the zero level:
    kappa_Sigma ~ kappa_c + psi_c (Delta_s V + |A|^2 V).
For the fitted quadric q(d) = psi_c + g.d + 1/2 d.H.d, with G = g + H d and n = G/|G|:
    grad V = -H G/|G|^3,   grad grad V = -H H/|G|^3 + 3 (H G)(H G)^T/|G|^5,
    Delta_s V = tr(grad grad V) - n.(grad grad V).n - kappa n.grad V,
    |A|^2 = tr((P H P)^2)/|G|^2,  P = I - n n.
The distance model (parallel surfaces) keeps |A|^2 V and drops Delta_s V. On a sphere of the quadratic
psi = r^2 - R^2, |grad psi| is constant on every level set, so Delta_s V = 0 there; on an ellipsoid it is not.

ARMS, all from the replica of the production fit (anchored at psi_c, 9 terms, the 26 neighbours, squared
weights 1/|d|^2; it equals the solver's per-cell delivery to 1e-4 1/m, foot_centred_fit_test.py arm A2).
The face value is the arithmetic mean of the two cells, as in the solver.
  pyCentreNoExt   kappa of the fit at the cell centre, no extension (reference of the maps)
  pyPs1           first order, distance model:      kappa_c + psi_c |A|^2 V
  pyLsf1          first order, level-set family:    kappa_c + psi_c (Delta_s V + |A|^2 V)
                  (pyLsf1 - pyPs1 is the Delta_s V term ALONE: one variable)
  pyPsExact       the solver's parallel-surface map (kappa - 2 K d)/(1 - d kappa + K d^2), K the Gaussian
                  curvature of the level set at the centre, d the stable quadratic root along the normal:
                  CONTROL of this replica against the solver row solverCellCentreInverse_fp1
  pyLsfTraj       all orders for the fitted quadric: follow the gradient trajectory dx/ds = G/|G|^2 from
                  the centre (s = psi_c) to the zero level (RK4, 16 steps, then Newton onto q = 0) and take
                  the curvature of the zero set there. DERIVED: equal to the per-cell foot point up to the
                  difference between the trajectory end and the closest point.

PRE-REGISTERED READ-OUT (2026-12-16, before the run), scored by axisym_reference_curvature.py on the five
states of qvDropOscN80CellFields (0, 0.5, 1, 2, 3 ms), power error P/P_ref - 1 in % of the initial power:
  C1 control: pyPsExact power within 0.5 %-points of solverCellCentreInverse_fp1 at every state; else the
     replica is not trusted and nothing below is read.
  C2 control: pyLsfTraj within 0.5 %-points of pyProdCellFoot (A2) at every state (DERIVED equivalence).
  M  main: if pyLsf1 is within 1.5 %-points of A2 at 1, 2 and 3 ms, the general map behaves like the
     per-cell delivery (PREDICTED from the smooth-data equivalence); the route then adds nothing for the
     over-damping. If |pyLsf1| stays within 2.5 % at every state, like the parallel surface, the centre
     evaluation is what removes the deficit, and the map is a candidate (next: the static quadric gate,
     second order expected, then a coupled screen). Anything between is reported as it is.
  D  mechanism: if pyPs1 is within 1.5 %-points of the solver's parallel surface AND pyLsf1 within 1.5
     %-points of A2, the deficit enters through Delta_s V, the tangential variation of |grad psi| of the
     fit (computed from H). pyPs1 and pyLsf1 differ ONLY by that term.
  T  truncation floor: the first-order maps at t = 0 (an exact quadric state); their error there is the
     O(psi_c^2) truncation, reported next to every later value.

Usage: level_set_family_map_test.py --n 80 --length 0.006 psi_file dump_in dump_out
"""
import argparse
import csv

import numpy as np


def read_internal(path, ncells):
    with open(path) as fh:
        txt = fh.read()
    i = txt.index("internalField")
    start = txt.index("(", txt.index("List<", i)) + 1
    end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]


def kappa_of(G, H):
    gg = G @ G
    return (np.trace(H)*gg - G @ H @ G)/gg**1.5


def map_terms(G, H):
    """Delta_s V and |A|^2 V on the level set through the point with fit gradient G (H constant)."""
    gm = np.linalg.norm(G)
    n = G/gm
    P = np.eye(3) - np.outer(n, n)
    HG = H @ G
    gradV = -HG/gm**3
    hessV = -(H @ H)/gm**3 + 3.0*np.outer(HG, HG)/gm**5
    k = kappa_of(G, H)
    lapsV = np.trace(hessV) - n @ hessV @ n - k*(n @ gradV)
    S = P @ H @ P/gm
    A2 = np.trace(S @ S)
    return lapsV, A2/gm, k


def gaussian(G, H):
    """Gaussian curvature of the level set: G^T adj(H) G/|G|^4."""
    adj = np.array([[H[1, 1]*H[2, 2] - H[1, 2]*H[2, 1], H[0, 2]*H[2, 1] - H[0, 1]*H[2, 2], H[0, 1]*H[1, 2] - H[0, 2]*H[1, 1]],
                    [H[1, 2]*H[2, 0] - H[1, 0]*H[2, 2], H[0, 0]*H[2, 2] - H[0, 2]*H[2, 0], H[0, 2]*H[1, 0] - H[0, 0]*H[1, 2]],
                    [H[1, 0]*H[2, 1] - H[1, 1]*H[2, 0], H[0, 1]*H[2, 0] - H[0, 0]*H[2, 1], H[0, 0]*H[1, 1] - H[0, 1]*H[1, 0]]])
    return (G @ adj @ G)/(G @ G)**2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("psi")
    ap.add_argument("dump_in")
    ap.add_argument("dump_out")
    a = ap.parse_args()
    n, L = a.n, a.length
    h = L/n
    psi = read_internal(a.psi, n**3).reshape(n, n, n)   # [k, j, i]
    nb26 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)
                     if (dk, dj, di) != (0, 0, 0)])

    def prod_fit(cell):
        idx = np.array(cell) + nb26
        D = (idx[:, ::-1] - np.array(cell)[::-1]).astype(float)
        f = psi[idx[:, 0], idx[:, 1], idx[:, 2]] - psi[cell]
        x, y, z = D[:, 0], D[:, 1], D[:, 2]
        M = np.stack([x, y, z, x*x, y*y, z*z, x*y, x*z, y*z], axis=-1)
        sw = 1.0/np.linalg.norm(D, axis=1)
        c, *_ = np.linalg.lstsq(M*sw[:, None], f*sw, rcond=None)
        g = c[:3]/h
        H = np.array([[2*c[3], c[6], c[7]], [c[6], 2*c[4], c[8]], [c[7], c[8], 2*c[5]]])/h**2
        return psi[cell], g, H

    cache = {}

    def arms(cell):
        if cell in cache:
            return cache[cell]
        pc, g, H = prod_fit(cell)
        lapsV, A2V, kc = map_terms(g, H)
        ps1 = kc + pc*A2V
        lsf1 = kc + pc*(lapsV + A2V)
        # the solver's parallel-surface map (cellCentreInverseCurvature.H, signedOffset)
        gm = np.linalg.norm(g)
        hnn = (g @ H @ g)/(gm*gm)
        D = gm*gm - 2.0*pc*hnn
        d = 2.0*pc/(gm + np.sqrt(D)) if D > 0.01*gm*gm else pc/gm
        K = gaussian(g, H)
        psx = (kc - 2.0*K*d)/(1.0 - d*kc + K*d*d)
        # all orders for the fitted quadric: the gradient trajectory to the zero level
        dd = np.zeros(3)
        ns = 16
        ds = -pc/ns

        def rhs(dv):
            G = g + H @ dv
            return G/(G @ G)
        for _ in range(ns):
            k1 = rhs(dd); k2 = rhs(dd + 0.5*ds*k1); k3 = rhs(dd + 0.5*ds*k2); k4 = rhs(dd + ds*k3)
            dd = dd + ds*(k1 + 2*k2 + 2*k3 + k4)/6.0
        for _ in range(4):
            G = g + H @ dd
            q = pc + g @ dd + 0.5*dd @ H @ dd
            dd = dd - q*G/(G @ G)
        ktr = kappa_of(g + H @ dd, H)
        cache[cell] = (kc, ps1, lsf1, psx, ktr, abs(pc)/gm/h)
        return cache[cell]

    rows = list(csv.DictReader(open(a.dump_in)))
    names = ["pyCentreNoExt_fp0", "pyPs1_fp0", "pyLsf1_fp0", "pyPsExact_fp1", "pyLsfTraj_fp0"]
    dist = []
    for q in rows:
        X = np.array([float(q["x"]), float(q["y"]), float(q["z"])])
        frac = np.abs(X/h - np.round(X/h))
        ax = int(np.argmin(frac))
        cl = X.copy(); cl[ax] -= 0.5*h
        cr = X.copy(); cr[ax] += 0.5*h
        il = tuple(np.floor(cl/h).astype(int)[::-1])
        ir = tuple(np.floor(cr/h).astype(int)[::-1])
        a1, a2 = arms(il), arms(ir)
        for j, nm in enumerate(names):
            q[nm] = 0.5*(a1[j] + a2[j])
        dist += [a1[5], a2[5]]
    with open(a.dump_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    kS = np.array([float(q["solverCellCentreInverse_fp1"]) for q in rows])
    kP = np.array([q["pyPsExact_fp1"] for q in rows], dtype=float)
    kA = np.array([float(q["pyProdCellFoot_fp0"]) for q in rows])
    kT = np.array([q["pyLsfTraj_fp0"] for q in rows], dtype=float)
    print(f"{a.psi}: faces {len(rows)}, cells {len(cache)}, |psi_c|/|g| mean {np.mean(dist):.3f} h, "
          f"max {np.max(dist):.3f} h")
    print(f"   replica pyPsExact vs solver parallel surface: rms {np.sqrt(np.mean((kP - kS)**2)):.4f} 1/m; "
          f"pyLsfTraj vs A2: rms {np.sqrt(np.mean((kT - kA)**2)):.4f} 1/m")


if __name__ == "__main__":
    main()
