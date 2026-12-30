#!/usr/bin/env python3
"""wavy_sheet.py: a flat sheet with a thickness that varies along the sheet, in rigid translation (STATUS 11.49 item 186).

numpy, cell size 1, no solver. psi_0(x, z) = (z - z_0)^2 / a(x)^2 - 1 with a(x) = m (1 + eps cos(2 pi x / lam)):
the half thickness m in cells, the wave length lam = rho m of the thickness in cells. The exact solution at every time
is psi_0 shifted by the path. One step: psi_c <- P_c(x_c - xi), xi the shift of one step in cells, largest component 0.3.
Two fits P_c on the 27 cells around c, weights 1/d^2, anchored at the cell value: quadratic (9 coefficients, the fit of
the method) and linear (3 coefficients). Periodic along x and y (the field does not depend on y), the exact values in
the two outer layers along z in every step. Travel: D = travel * lam cells along x.
Read-out at the end, the same for both fits:
  delta   mean of |psi - psi_e| / |d psi_e / dz| over the cells within half a cell of an exact surface, in cells and over m
  E, dV   zero set of the quadratic fit of the final field against the exact sheet on 6 x 6 points (x, z) for each cell:
          volume of the wrong sign over the exact sheet volume, and the signed volume error
Refinement of one physical problem = m, lam and D grow together (rho and travel fixed)."""
import numpy as np, itertools, sys
O = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)
BQ = lambda z: np.stack([z[..., 0], z[..., 1], z[..., 2], z[..., 0]**2, z[..., 1]**2, z[..., 2]**2, z[..., 0]*z[..., 1], z[..., 1]*z[..., 2], z[..., 0]*z[..., 2]], -1)
BL = lambda z: z
def fitmatrix(B):
    w = (O**2).sum(1)**-1.; b = B(O); return np.linalg.solve(b.T@(w[:, None]*b), b.T*w)        # coefficients from the 26 differences to the centre value
CQ, CL = fitmatrix(BQ), fitmatrix(BL)
def diffs(F): return np.stack([np.roll(F, (-int(o[0]), -int(o[1]), -int(o[2])), (0, 1, 2)) - F for o in O], -1)
def run(m, rho, eps, travel, direction, fit):
    lam = int(round(rho*m)); xi = 0.3*np.array(direction, float)/np.abs(direction).max(); K = int(round(travel*lam/xi[0])); A = m*(1 + eps) + 8
    nz = int(np.ceil(2*A + abs(K*xi[2]))) + 1; z0 = A if xi[2] >= 0 else nz - 1 - A; nx, ny = lam, 3
    X, Y, Z = np.meshgrid(np.arange(nx, dtype=float), np.arange(ny, dtype=float), np.arange(nz, dtype=float), indexing="ij")
    a = lambda x: m*(1 + eps*np.cos(2*np.pi*x/lam)); ex = lambda x, z, s: (z - z0 - s[2])**2/a(x - s[0])**2 - 1
    B, C = (BQ, CQ) if fit == "quadratic" else (BL, CL); k = B(-xi[None])[0]@C; F = ex(X, Z, 0*xi)
    for n in range(1, K + 1):
        F = F + diffs(F)@k; e = ex(X, Z, n*xi); F[:, :, :2] = e[:, :, :2]; F[:, :, -2:] = e[:, :, -2:]
    s = K*xi; Fe = ex(X, Z, s); zs = Z - z0 - s[2]; aa = a(X - s[0])
    near = np.abs(np.abs(zs) - aa) < 0.5; delta = (np.abs(F - Fe)*aa/2)[near].mean()                # |d psi_e / dz| = 2 / a at the surface
    sel = np.abs(zs) <= aa + 2; d = diffs(F)[sel]; q = (np.arange(6) + .5)/6 - .5; P = np.stack([np.repeat(q, 6), np.zeros(36), np.tile(q, 6)], 1)
    ph = F[sel][:, None] + (d@CQ.T)@BQ(P).T; pe = ex(X[sel][:, None] + P[None, :, 0], Z[sel][:, None] + P[None, :, 2], s)
    return delta, ((ph < 0) != (pe < 0)).sum()/(pe < 0).sum(), ((ph < 0).sum() - (pe < 0).sum())/(pe < 0).sum(), K
if __name__ == "__main__":
    MS = (0.5, 1, 2, 4, 8, 16); DIRS = {"along the sheet (1 0.5 0)": (1, .5, 0), "oblique (1 0.5 0.25)": (1, .5, .25)}
    def ladder(rho, eps, travel, direction, fit):
        r = [run(m, rho, eps, travel, direction, fit) for m in MS]; o = lambda j: ["     "] + [f"{np.log(max(a[j], 1e-300)/max(b[j], 1e-300))/np.log(2):5.2f}" for a, b in zip(r, r[1:])]
        print(f"  {fit:9s} delta/m " + " ".join(f"{x[0]/m:9.2e}" for x, m in zip(r, MS)) + " | order " + " ".join(o(0)))            # delta in cells doubles its unit with m: order from delta/m needs +0
        print(f"  {'':9s} E       " + " ".join(f"{x[1]:9.2e}" for x in r) + " | order " + " ".join(o(1)))
        print(f"  {'':9s} dV      " + " ".join(f"{x[2]:+9.2e}" for x in r) + f" | steps {' '.join(str(x[3]) for x in r)}")
        return r
    print("half thickness m (cells)   " + " ".join(f"{m:9.1f}" for m in MS))
    for name, d in DIRS.items():
        print(f"CONTROL eps = 0 (the sheet between two planes), {name}, rho 8, travel 2 wave lengths")
        for fit in ("quadratic", "linear"): ladder(8, 0., 2, d, fit)
    for rho in (8, 16):
        for name, d in DIRS.items():
            print(f"eps = 0.3, rho = lam/m = {rho}, travel 2 wave lengths, {name}")
            for fit in ("quadratic", "linear"): ladder(rho, .3, 2, d, fit)
    print("eps = 0.3, rho 8, along the sheet, m = 2 and 4: E over the travelled distance in wave lengths (0.5, 1, 2, 4, 8)")
    for fit in ("quadratic", "linear"):
        for m in (2, 4): print(f"  {fit:9s} m = {m}: " + " ".join(f"{run(m, 8, .3, t, (1, .5, 0), fit)[1]:9.2e}" for t in (.5, 1, 2, 4, 8)))
