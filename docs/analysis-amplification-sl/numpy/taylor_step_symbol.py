#!/usr/bin/env python3
"""Symbol of one semi-Lagrangian step with the reconstruction quadraticTaylor (the linear line).

    taylor_step_symbol.py

The reconstruction is psi(x) = psi_c + g_c . d + 1/2 d^T H_c d about the ARRIVAL cell, with
g_c the cell-point-cell least-squares gradient (weights 1/|d|^2) and H_c the same gradient
of g_c. At a uniform velocity the departure point is d = -c h (c = the Courant vector). For
a Fourier mode exp(i k . x) the gradient is g = (i/h) S(k) psi with a real vector S, and
the nested Hessian is H = -(1/h^2) S S^T psi, so that the step has the factor

    G = 1 - i theta - theta^2 / 2,   theta = c . S(k),   |G|^2 = 1 + theta^4 / 4.

DERIVED: |G| > 1 for every mode with theta != 0. The step does not damp any mode and
amplifies every mode a little: it is linearly unstable. Along an axis S = sin(k h), so the
largest growth per step is about c^4/8, at the wave of 4 cells.

RESULT (2026-12-01, this script):
  c = (0.3, 0, 0):       largest |G| - 1 = 1.0e-3 per step (2.9, 8.0, 61 times over 1046,
                         2053, 4069 steps at a constant Courant vector)
  c = (0.3, 0.3, 0.3):   5.3e-3 per step
  c = (0.5, 0, 0):       7.8e-3 per step
  c = (1, 0, 0):         1.2e-1 per step
The unit-cube least-squares VALUE fit of the pre-print has |G| <= 1 and damps a wave of 8
cells to 0.31 over 100 cells at Co 0.3 (sympy/damping_marginal_waves.py).

MEASURED consequence (config/slAmr/linearQuadraticMatched3D.yaml, deformation flow, the
same meshes, Courant number and reference): the two reconstructions have the same shape
error at T/2 against the exact field, and at T the Taylor reconstruction has the smaller
error (N = 128, quadratic: 4.8e-3 against 5.8e-2). The error at T of a reversed flow
measures the damping; a step without damping has almost none of it, stable or not.
"""
import itertools
import numpy as np


def gradient_symbol():
    offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)
    w = 1.0/np.sum(offs**2, axis=1)
    minv = np.linalg.inv((offs*w[:, None]).T @ offs)
    return lambda k: minv @ ((offs*w[:, None]).T @ np.sin(offs @ k))


def main():
    S = gradient_symbol()
    ks = np.linspace(0.0, np.pi, 181)
    for c in ([0.3, 0, 0], [0.3, 0.3, 0.3], [0.5, 0, 0], [1.0, 0, 0]):
        c = np.array(c, float)
        best = (0.0, None)
        for kx in ks:
            for ky, kz in ((0.0, 0.0), (kx, 0.0), (kx, kx)):
                k = np.array([kx, ky, kz])
                th = float(c @ S(k))
                g = abs(1 - 1j*th - 0.5*th*th)
                assert abs(g*g - (1 + th**4/4)) < 1e-12
                if g > best[0]:
                    best = (g, k)
        g, k = best
        print(f"c = {c}: largest |G| - 1 = {g - 1:.2e} per step at k h = {np.round(k, 3)}; "
              f"over 1046 / 2053 / 4069 steps: {g**1046:.3g} / {g**2053:.3g} / {g**4069:.3g}")
    # along an axis the gradient symbol is sin(k h)
    assert abs(S(np.array([0.7, 0.0, 0.0]))[0] - np.sin(0.7)) < 1e-12
    print("closed form: |G|^2 = 1 + theta^4/4, theta = c . S(k); along an axis S = sin(k h)")


if __name__ == "__main__":
    main()
