#!/usr/bin/env python3
"""Where does the material next to the interface come from? Exact characteristics of the
reversed 3D deformation and shear flows (no solver, no mesh).

    band_material_history.py

A band of L finest cell layers around the interface holds the interface and the cells that
its stencils read, at every instant. But the level-set values are carried by the flow. If
the flow compresses the field normal to the interface, material from outside the band
comes next to the interface, and its values were carried on coarser cells before.

MEASURE 1 (exact). Points on the exact interface at T/2, offset by k cells along the normal
of the exact field (both sides), are carried back to t = 0; their initial distance from the
sphere is given in cells. |grad psi_e| of the distance function at T/2 is the compression.
MEASURE 2 (an upper bound). Pairs of material points at t = 0, one on the sphere and one k
cells away along the normal: their largest separation over [0, T/2], in cells. (A pair can
separate along the interface; the distance of the second point from the interface is at
most the separation.)

RESULT (DERIVED, 2026-12-01; h = 1/N, the numbers hold for N = 64, 128, 256 within 3 points):
  compression |grad psi_e| on the interface at T/2: deformation median 2.4, 90 % 7.4,
      largest 187; shear median 2.6, 90 % 4.4, largest 5.4
  MEASURE 1, share of the points k cells from the interface at T/2 that started more than
  6 cells from it (more than 18 cells):
      deformation  k = 1: 13 to 16 % (2 to 3 %)   k = 2: 33 to 35 % (6 to 8 %)
                   k = 3: 49 to 57 % (11 to 16 %)
      shear        k = 1: 0 %                     k = 2: 31 to 37 % (0 %)
                   k = 3: 47 to 62 % (0 %)
  MEASURE 2, share of the pairs with a largest separation above 6 cells (18 cells):
      deformation  k = 1: 3 %     k = 2: 33 to 35 %   k = 3: 58 to 59 % (3 %)
      shear        k = 1: 8 %     k = 2: 33 to 34 %   k = 3: 61 % (3 to 8 %)
CONSEQUENCE. In every step the interface is inside the band of finest cells. The values
that its stencils read are not: under a compression of 2.4 (median), one third of the
second neighbours of the interface at T/2 hold material that was outside a band of 6 layers
at t = 0. A band of a fixed count of layers keeps the interface in finest cells; it does
not keep the history of the values next to it in finest cells. A flow without compression
normal to the interface (a rigid rotation) has no such exchange, and there the adapted run
equals the uniform run (config/slAmr/wallBandRotationAmr3D.yaml).
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                                "workflow", "scripts"))
import sl_exact_field as E  # noqa: E402

T, R, DS = 3.0, 0.15, 0.004


def sphere(n):
    i = np.arange(n) + 0.5
    ph = np.arccos(1 - 2*i/n)
    th = np.pi*(1 + 5**0.5)*i
    return np.stack([np.cos(th)*np.sin(ph), np.sin(th)*np.sin(ph), np.cos(ph)])


def run(name, v0, c):
    c = np.array(c)
    s = T/np.pi
    nrm0 = sphere(6000)
    X = E.trace_back(c[:, None] + R*nrm0, v0, -s, DS)          # the interface at T/2

    def psi(Y):
        Y0 = E.trace_back(Y.copy(), v0, s, DS)
        return np.sqrt(((Y0 - c[:, None])**2).sum(0)) - R

    eps = 1e-5
    g = np.stack([(psi(X + eps*np.eye(3)[:, [a]]) - psi(X - eps*np.eye(3)[:, [a]]))/(2*eps)
                  for a in range(3)])
    gn = np.sqrt((g**2).sum(0))
    nrm = g/gn
    print(f"== {name}: compression |grad psi_e| at T/2: median {np.median(gn):.2f}, "
          f"90 % {np.percentile(gn, 90):.2f}, largest {gn.max():.1f}")
    for N in (64, 128, 256):
        h = 1.0/N
        out1, out2 = [], []
        for k in (1, 2, 3):
            d0 = []
            for sg in (+1, -1):
                Y = X + sg*k*h*nrm
                ok = ((Y > 0) & (Y < 1)).all(0)
                d0.append(np.abs(psi(Y[:, ok]))/h)
            d0 = np.concatenate(d0)
            out1.append(f"k={k}: {100*(d0 > 6).mean():.0f} % ({100*(d0 > 18).mean():.0f} %)")
            n2 = sphere(4000)
            a = np.concatenate([c[:, None] + R*n2]*2, axis=1)
            b = np.concatenate([c[:, None] + (R + k*h)*n2, c[:, None] + (R - k*h)*n2], axis=1)
            sep = np.zeros(b.shape[1])
            for _ in range(24):
                a = E.trace_back(a, v0, -s/24, DS)
                b = E.trace_back(b, v0, -s/24, DS)
                sep = np.maximum(sep, np.sqrt(((a - b)**2).sum(0))/h)
            out2.append(f"k={k}: {100*(sep > 6).mean():.0f} % ({100*(sep > 18).mean():.0f} %)")
        print(f"  N={N}  measure 1, started beyond 6 (18) cells: " + ", ".join(out1))
        print(f"  N={N}  measure 2, separation above 6 (18) cells: " + ", ".join(out2))


if __name__ == "__main__":
    run("deformation", E.v0_deformation, (0.35, 0.35, 0.35))
    run("shear", E.v0_shear, (0.35, 0.75, 0.25))
