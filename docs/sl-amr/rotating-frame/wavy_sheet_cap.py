#!/usr/bin/env python3
"""wavy_sheet_cap.py: the sheet of wavy_sheet.py with a bounded far field of psi (STATUS 11.49 item 199, candidate G5).

psi = g(q), q = (z - z_0)^2 / a(x)^2 - 1, g(q) = q for q <= c and c + c tanh((q - c)/c) above: the quadratic up to the
value c, a constant 2c far away. c = inf is the profile of wavy_sheet.py. The zero set, the motion and the read-out are
those of wavy_sheet.py (quadratic fit of the method, rho = 8, eps = 0.3, 2 wave lengths). numpy, no solver."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wavy_sheet as W
def run(m, c, eps=.3, rho=8, travel=2, direction=(1, .5, 0)):
    lam = int(round(rho*m)); xi = 0.3*np.array(direction, float)/np.abs(direction).max(); K = int(round(travel*lam/xi[0])); A = m*(1 + eps) + 8
    nz = int(np.ceil(2*A + abs(K*xi[2]))) + 1; z0 = A; nx, ny = lam, 3
    X, Y, Z = np.meshgrid(np.arange(nx, dtype=float), np.arange(ny, dtype=float), np.arange(nz, dtype=float), indexing="ij")
    a = lambda x: m*(1 + eps*np.cos(2*np.pi*x/lam)); g = (lambda q: q) if not np.isfinite(c) else (lambda q: np.where(q <= c, q, c + c*np.tanh((np.maximum(q, c) - c)/c)))
    ex = lambda x, z, s: g((z - z0 - s[2])**2/a(x - s[0])**2 - 1); k = W.BQ(-xi[None])[0]@W.CQ; F = ex(X, Z, 0*xi)
    for n in range(1, K + 1):
        F = F + W.diffs(F)@k; e = ex(X, Z, n*xi); F[:, :, :2] = e[:, :, :2]; F[:, :, -2:] = e[:, :, -2:]
    s = K*xi; Fe = ex(X, Z, s); zs = Z - z0 - s[2]; aa = a(X - s[0]); near = np.abs(np.abs(zs) - aa) < 0.5; delta = (np.abs(F - Fe)*aa/2)[near].mean()
    sel = np.abs(zs) <= aa + 2; d = W.diffs(F)[sel]; q = (np.arange(6) + .5)/6 - .5; P = np.stack([np.repeat(q, 6), np.zeros(36), np.tile(q, 6)], 1)
    ph = F[sel][:, None] + (d@W.CQ.T)@W.BQ(P).T; pe = ex(X[sel][:, None] + P[None, :, 0], Z[sel][:, None] + P[None, :, 2], s)
    return ((ph < 0) != (pe < 0)).sum()/(pe < 0).sum(), ((ph < 0).sum() - (pe < 0).sum())/(pe < 0).sum(), delta/m
if __name__ == "__main__":
    MS = (0.5, 1, 2, 4, 8); CS = (np.inf, 8, 4, 2, 1)
    print("E after 2 wave lengths, along the sheet (1 0.5 0), eps 0.3, rho 8; in brackets the signed volume error\nhalf thickness m      " + " ".join(f"{m:16.1f}" for m in MS))
    for c in CS: print(f"  cap c = {c:<5}       " + " ".join("%8.3f (%+.2f)" % run(m, c)[:2] for m in MS))
    print("oblique (1 0.5 0.25)")
    for c in CS: print(f"  cap c = {c:<5}       " + " ".join("%8.3f (%+.2f)" % run(m, c, direction=(1, .5, .25))[:2] for m in MS))
    print("CONTROL eps = 0 (sheet between two planes), oblique: E")
    for c in CS: print(f"  cap c = {c:<5}       " + " ".join("%8.1e        " % run(m, c, eps=0., direction=(1, .5, .25))[0] for m in MS))
