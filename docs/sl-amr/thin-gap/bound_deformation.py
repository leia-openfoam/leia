#!/usr/bin/env python3
"""Bounds of the quadratic step in the reversed deformation flow, numpy (STATUS.md 11.58 item 6: predictions and limits).

    python3 bound_deformation.py N variant [cap]        one run; prints one row
The step of ridge_fit_deformation.py (exact departure points, no ridge), and after each step the new value is limited:
  none     no bound (control: 1069 / 190 cells at N = 32, 3734 / 738 at N = 64)
  range    [smallest, largest value of the initial psi] in the whole box: the exact solution keeps it, no parameter
  low      the lower end of `range` only
  stencil  [smallest, largest] value of the 27 cells of the fit (SL_VALUE_BOUND stencilBounds)
  keep     as stencil, but a cell that is the extremum of its own 27 cells is free (SL_CLIP_KEEP_EXTREMA)
  slow     the lower end of `stencil` only (no new minimum, maxima free)
  shigh    the upper end of `stencil` only
cap (added after the first table): the initial psi of ridge_fit_deformation.py, quadratic up to R/2, then at most R.
READ-OUT at T/2 and T: SPUR, LOST, exact liquid cells, smallest psi over -R/2, cells below -R/2 (1 %); the share of the
cell-steps that the bound changed."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ridge_fit_deformation import XI, basis, operator, rk4, vel


def run(N, kind, profile="quad"):
    R = 0.15; h = 1.0/N; c = (np.arange(N) + .5)*h; X = np.stack(np.meshgrid(c, c, c, indexing="ij"))
    q0 = lambda x: (((x - 0.35)**2).sum(0) - R*R)/(2*R); low = -R/2; qc = R/2
    f0 = q0 if profile == "quad" else lambda x: np.where(q0(x) < qc, q0(x), qc + qc*(1 - np.exp(-(np.maximum(q0(x), qc) - qc)/qc)))
    S = 3.0/np.pi; vmax = np.abs(vel(X)).sum(0).max(); n = int(np.ceil(S/(0.3*h/vmax))); ds = S/n
    B = operator("H", 0.0); psi = f0(X); glo, ghi = low, f0(np.zeros((3, 1)) + 1.0)[0]; out = []; hit = 0
    for sgn in (1.0, -1.0):
        d = (rk4(X, -sgn*ds) - X)/h; C = np.moveaxis(np.tensordot(basis(d), B, axes=(0, 0)), -1, 0).copy()
        sl = lambda a: slice(1 + int(a), N + 1 + int(a))
        for _ in range(n):
            p = np.pad(psi, 1)
            for ax in range(3):
                q = np.moveaxis(p, ax, 0); q[0] = 3*q[1] - 3*q[2] + q[3]; q[-1] = 3*q[-2] - 3*q[-3] + q[-4]
            new = psi.copy(); lo = psi.copy(); hi = psi.copy()
            for m in range(26):
                v = p[sl(XI[m, 0]), sl(XI[m, 1]), sl(XI[m, 2])]; new += C[m]*(v - psi); lo = np.minimum(lo, v); hi = np.maximum(hi, v)
            if kind == "range": b = np.clip(new, glo, ghi)
            elif kind == "low": b = np.maximum(new, glo)
            elif kind == "stencil": b = np.clip(new, lo, hi)
            elif kind == "keep": b = np.where((psi == lo) | (psi == hi), new, np.clip(new, lo, hi))
            elif kind == "slow": b = np.maximum(new, lo)
            elif kind == "shigh": b = np.minimum(new, hi)
            else: b = new
            hit += (b != new).sum(); psi = b
        if sgn > 0:
            x = X.copy()
            for _ in range(200): x = rk4(x, -S/200)
            ex = f0(x)
        else: ex = f0(X)
        out += [((psi < 0) & (ex >= 0)).sum(), ((psi >= 0) & (ex < 0)).sum(), (ex < 0).sum(), f"{psi.min()/low:.2f}", (psi < low*1.01).sum()]
    print(f"| {N} | {profile} {kind} | " + " | ".join(str(o) for o in out) + f" | {hit/(2*n*N**3):.2%} |", flush=True)


if __name__ == "__main__": run(int(sys.argv[1]), *sys.argv[2:4])
