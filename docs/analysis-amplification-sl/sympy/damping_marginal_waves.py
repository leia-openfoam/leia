#!/usr/bin/env python3
"""Damping of marginally resolved waves by the semi-Lagrangian step on a uniform cubic mesh.

WHY (2026-12-01; the deformation flow of the pre-print). MEASURED on a fixed mesh (N = 64,
config/slAmr/deformationCflProbe3D.yaml): the shape error at T of the deformation flow
rises with the time step, 8.4e-2, 1.53e-1, 2.60e-1, 3.43e-1 at CFL 0.15, 0.3, 0.6, 0.9
(quadratic level set). The foot integrator does not change it (deformationFootProbe3D),
and the Taylor departure point with the exact velocity gives a displacement of 1e-5
(laptop, 2026-12-01). The exact phase at T/2 is a sheet of 2 to 4 cells at N = 128
(workflow/scripts/sl_exact_field.py). This script gives the damping of a plane wave
exp(i k.x) by one step, the symbol of the interpolation at the departure point
x - Co d (d = the unit vector of the flow, lengths in cell sizes):

    LSQ     the anchored weighted least-squares quadratic on the 26 point neighbours
            (weights 1/|d|^2), the fit of the method;
    tensor  the tensor-product quadratic Lagrange interpolant on the same 27 points.

Printed: |G|^(L/Co), the amplitude that is left after a transport over L = 100 cells.

RESULT (2026-12-01, laptop; DERIVED from the symbols).
  1. A wave of 8 cells along a mesh axis keeps 0.73, 0.53, 0.31, 0.19, 0.48 of its
     amplitude at Co 0.075, 0.15, 0.3, 0.6, 0.9 (both interpolants are equal there); a wave
     of 12 cells keeps 0.94, 0.88, 0.78, 0.71, 0.86. The damping is about proportional to
     Co for Co <= 0.3: the accumulated error of a marginally resolved structure rises with
     the time step, as MEASURED in the deformation flow.
  2. For a wave vector along an oblique flow the least-squares fit damps more than the
     tensor interpolant (flow and wave along (1,1,1), 8 cells, Co 0.3: 0.29 against 0.86).
     For an oblique flow PARALLEL to the wave fronts (a sheet that is carried along itself)
     the order is reversed (0.93 against 0.72). Neither interpolant is better in every
     direction.
  3. A structure needs a wavelength of clearly more than 12 cells (a sheet of more than 6
     cells) to be transported over 100 cells with less than 10 % damping at Co 0.3.

Usage: python3 damping_marginal_waves.py [--L 100]
"""
import argparse, itertools
import numpy as np


def basis(s):
    s = np.atleast_2d(np.asarray(s, float))
    return np.stack([s[:, 0], s[:, 1], s[:, 2], .5*s[:, 0]**2, .5*s[:, 1]**2, .5*s[:, 2]**2,
                     s[:, 0]*s[:, 1], s[:, 0]*s[:, 2], s[:, 1]*s[:, 2]], axis=1)


OFFS = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)
_W = 1.0/np.sum(OFFS**2, axis=1)
_B = basis(OFFS)
_A = np.linalg.solve((_B*_W[:, None]).T @ _B, (_B*_W[:, None]).T)        # 9 x 26


def g_lsq(k, x):
    """Symbol of the anchored least-squares quadratic, evaluated at the displacement -x."""
    wt = basis(-np.asarray(x))[0] @ _A
    return 1 - wt.sum() + np.sum(wt*np.exp(1j*(OFFS @ k)))


def g_tensor(k, x):
    g = 1.0
    for a in range(3):
        s = -x[a]
        L = (s*(s - 1)/2, 1 - s*s, s*(s + 1)/2)                          # nodes -1, 0, 1
        g *= L[0]*np.exp(-1j*k[a]) + L[1] + L[2]*np.exp(1j*k[a])
    return g


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--L", type=float, default=100.0)
    a = ap.parse_args()
    unit = lambda v: np.asarray(v, float)/np.linalg.norm(v)
    cos = (0.075, 0.15, 0.3, 0.6, 0.9)
    pairs = [((1, 0, 0), (1, 0, 0)), ((1, 1, 0), (1, 1, 0)), ((1, 1, 1), (1, 1, 1)),
             ((2, 1, 0), (2, 1, 0)), ((1, 1, 0), (1, -1, 0)), ((1, 0, 0), (1, 1, 0))]
    print(f"amplitude left after {a.L:g} cells: least-squares fit / tensor interpolant")
    print("flow        wave        cells  " + "  ".join(f"Co {c:<11g}" for c in cos))
    worst = 0.0
    for fd, kd in pairs:
        for lam in (4, 6, 8, 12, 16, 24):
            k = 2*np.pi/lam*unit(kd); row = []
            for co in cos:
                gl = abs(g_lsq(k, co*unit(fd))); gt = abs(g_tensor(k, co*unit(fd)))
                worst = max(worst, gl, gt)
                row.append(f"{gl**(a.L/co):.3f} / {gt**(a.L/co):.3f}")
            print(f"{str(fd):11s} {str(kd):11s} {lam:5d}  " + "  ".join(row))
    print(f"largest |G| of the scan: {worst:.12f} (no amplification if <= 1)")


if __name__ == "__main__":
    main()
