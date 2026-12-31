#!/usr/bin/env python3
"""The price of an initial psi that levels off away from the drop: rigid translation (numpy, up to a minute).

    python3 cap_translation.py N form(H|T) profile(quad|cap)
The sphere (R = 0.15) moves by 0.4 along (4, 2, 1), Courant number 0.3 in the sum norm, exact values in the two outer cell layers. The
quadratic psi_0 is transported exactly. The capped one (ridge_fit_deformation.py: quadratic up to R/2, that is 0.41 R outside the
interface, then at most R) is not a quadratic there. Its error starts at that shell and reaches the interface through the stencils.
READ-OUT in the cells next to the interface (|psi| < h/2): mean and root mean square of psi - psi_exact over R (|grad psi| = 1 at the
interface, so this is its displacement over R), and cells with the wrong sign.
PREDICTION (written before the run): quad at round-off; cap below 1e-3 R at N = 64 with at least second order between N = 64 and 128.
FALSIFIED as a small price: above 5e-3 R at N = 64 or an order below 1.5 between 64 and 128."""
import sys
import numpy as np
from ridge_fit_deformation import XI, basis, operator, tensor

def main(N, form, profile):
    R = 0.15; h = 1.0/N; u = np.array([4., 2., 1.])/7.0*0.3; n = int(round(0.4/(np.linalg.norm(u)*h))); c0 = np.array([.3, .3, .3])
    ax = [(np.arange(m) + .5)*h for m in (int(.9*N), int(.75*N), int(.65*N))]; X = np.stack(np.meshgrid(*ax, indexing="ij")); q = R/2
    def f(t):
        v = (((X - (c0 + t*u*h)[:, None, None, None])**2).sum(0) - R*R)/(2*R)
        return v if profile == "quad" else np.where(v < q, v, q + q*(1 - np.exp(-(np.maximum(v, q) - q)/q)))
    d = -u; C = tensor(d) if form == "T" else basis(d) @ operator("H", 0.0); psi = f(0); i = (slice(2, -2),)*3
    for k in range(1, n + 1):
        new = f(k); core = psi[i].copy()
        for m in range(26):
            s = tuple(slice(2 + int(a), psi.shape[b] - 2 + int(a)) for b, a in enumerate(XI[m])); core += C[m]*(psi[s] - psi[i])
        ex = new; new = ex.copy(); new[i] = core; psi = new
    e = f(n); b = np.abs(e) < h/2; E = (psi - e)[b]/R
    print(f"| {N} | {form} | {profile} | {n} | {E.mean():+.2e} | {np.sqrt((E**2).mean()):.2e} | {((psi < 0) != (e < 0)).sum()} | {(e < 0).sum()} |", flush=True)

if __name__ == "__main__": main(int(sys.argv[1]), *sys.argv[2:4])
