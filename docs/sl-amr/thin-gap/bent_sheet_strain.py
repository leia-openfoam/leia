#!/usr/bin/env python3
"""One drop squeezed to a thin sheet, once straight and once bent, by the same strain (numpy, seconds).

    python3 bent_sheet_strain.py 1/kappa [quad|cap] [H|T]      one run; 1/kappa in cells, 0 = straight; H least squares, T tensor

Question: does the generated liquid of the 3D deformation flow come from the BENDING of the squeezed sheet?
EXACT FLOW. In coordinates (X, Y) a pure strain X -> X exp(-s), Y -> Y exp(s). The map x = X + kappa Y^2 / 2, y = Y bends the axis of the
sheet into a parabola with the curvature kappa and keeps areas. The velocity in (x, y) is steady: u = -x + (3/2) kappa y^2, v = y. The
curved axis is a streamline, so the sheet stays on it while its thickness falls as exp(-s). kappa = 0 is a linear flow.
STEP. The quadratic weighted least-squares step of the method (operator of ridge_fit_deformation.py; the field does not depend on z),
exact departure points, Courant number 0.3, cells of size 1, exact values in the three outer cell layers.
DROP. psi_0 = (x^2 + y^2 - R^2) / (2R), R = 9.6 cells (the drop of the 3D case at N = 64); cap: levels off beyond R/2 as in
ridge_fit_deformation.py. READ-OUT against the thickness w of the exact sheet at y = 0: generated and lost cells over the exact liquid
cells; mean error of psi over R/2 in the cells within half a cell of the axis (negative = the valley floor sinks); smallest psi over -R/2.
PREDICTION (HYPOTHESIS, 50 %, written before the run): straight: no generated cell at any thickness. Bent: generated cells grow with
kappa, about in proportion, and the valley floor sinks. FALSIFIED if at w = 1 the bent sheets have less than 10 % generated cells for
1/kappa = 32 (half of the box size of the 3D case at N = 64), or if the count does not rise with kappa.
FORM T (written after the first table): the tensor-product quadratic on the same points holds x y^2. PREDICTION: the error of the valley
floor falls to less than a third for every kappa."""
import sys
import numpy as np
from ridge_fit_deformation import XI, basis, operator, tensor

def main(rk, profile, form="H"):
    k = 1.0 / rk if rk else 0.0; R = 9.6; marks = [8, 4, 2, 1.5, 1, 0.75, 0.5]; ymax = 60
    x = np.arange(-24, 25 + int(k * ymax**2 / 2)) + 0.5; y = np.arange(-ymax, ymax) + 0.5; X, Y = np.meshgrid(x, y, indexing="ij")
    def back(x, y, s):                                               # exact position a time s earlier
        A = x - 0.5 * k * y * y; A, B = A * np.exp(s), y * np.exp(-s); return A + 0.5 * k * B * B, B
    def f0(x, y):
        q = (x * x + y * y - R * R) / (2 * R); c = R / 2
        return q if profile == "quad" else np.where(q < c, q, c + c * (1 - np.exp(-(np.maximum(q, c) - c) / c)))
    ds = 0.3 / (np.abs(-X + 1.5 * k * Y * Y) + np.abs(Y)).max(); xd, yd = back(X, Y, ds); d = np.stack([xd - X, yd - Y, 0 * X])
    C26 = tensor(d) if form == "T" else np.tensordot(basis(d), operator("H", 0.0), axes=(0, 0)); C = {}
    for m in range(26):
        ij = (int(XI[m, 0]), int(XI[m, 1]))
        if ij != (0, 0): C[ij] = C.get(ij, 0) + C26[..., m]
    psi = f0(X, Y); s = 0.0; n = 0; axis = np.abs(X - 0.5 * k * Y * Y) <= 0.5; edge = np.ones_like(axis); edge[3:-3, 3:-3] = False; row = []
    i = slice(1, -1)
    while marks:
        new = psi.copy()
        for (a, b), c in C.items(): new[i, i] += c[i, i] * (psi[1 + a:psi.shape[0] - 1 + a, 1 + b:psi.shape[1] - 1 + b] - psi[i, i])
        s += ds; n += 1; ex = f0(*back(X[edge], Y[edge], s)); new[edge] = ex; psi = new
        if 2 * R * np.exp(-s) <= marks[0]:
            e = f0(*back(X, Y, s)); liq = max((e < 0).sum(), 1); v = axis & (np.abs(Y) < 0.8 * min(ymax, R * np.exp(s)))
            row.append((marks.pop(0), ((psi < 0) & (e >= 0)).sum() / liq, ((psi >= 0) & (e < 0)).sum() / liq, (psi - e)[v].mean() / (R / 2), psi.min() / (-R / 2), liq))
    for w, g, l, m, lo, liq in row: print(f"| {rk:g} | {profile} {form} | {w:g} | {g:.1%} | {l:.1%} | {m:+.3f} | {lo:.2f} | {liq} | {n} |", flush=True)

if __name__ == "__main__": main(float(sys.argv[1]), *sys.argv[2:4])
