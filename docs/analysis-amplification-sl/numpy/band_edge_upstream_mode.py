#!/usr/bin/env python3
"""How far does a disturbance at the downstream edge of the fine band reach upstream?

    band_edge_upstream_mode.py

ONE DIMENSION. The semi-Lagrangian step with the quadratic through the cells i-1, i, i+1,
evaluated at the departure point x_i - c h (c = the Courant number, 0 < c < 1), is

    psi_i^{n+1} = psi_i - (c/2)(psi_{i+1} - psi_{i-1}) + (c^2/2)(psi_{i+1} - 2 psi_i + psi_{i-1}).

The cell i reads its DOWNSTREAM neighbour i+1 with the weight (c^2 - c)/2. A steady state
of this step has two modes psi_i = rho^i: rho = 1 and the parasitic mode
rho = -(1 + c)/(1 - c). A disturbance that is held at a downstream cell (the edge of the
band, where the fine cells read values of the coarse cells in every step) therefore decays
UPSTREAM by the factor

    q(c) = (1 - c)/(1 + c)   per cell, with alternating sign.

DERIVED: q(0.3) = 0.54, q(0.15) = 0.74, q(0.075) = 0.86, q(0.03) = 0.94. After L = 6 cells:
0.024, 0.16, 0.41, 0.70 of the disturbance at the edge. The band of 6 layers shields the
interface where the LOCAL Courant number is near its largest value, and it does not
where the flow is slow against the velocity that sets the time step.

RESULT (this script, the 1D step with a disturbance of 1 held at the cell 60, to the steady
state): the value 6 cells upstream is 0.0244, 0.163, 0.406, 0.698 for c = 0.3, 0.15, 0.075,
0.03 (0.689 after 40 000 steps for c = 0.03), equal to q^6 within 1.3 %. The steady state
needs a number of steps that grows faster than 1/c.

MEASURED in three dimensions (scratch prototype sl_proto_amr.py with FLOW=translate: a
signed-distance sphere in a uniform velocity, N = 64, the field outside 6 layers replaced by
its representation on cells 4 times larger; sign-mismatch volume at the end):
    64 steps (Co 0.3):     uniform 0.0121, banded 0.0121   (no influence)
    256 steps (Co 0.075):  uniform 0.0130, banded 0.0640   (4.9 times)
There is no compression in this flow. The influence of the coarse cells on the interface
is a property of the centred stencil, and it is set by the local Courant number.
The same holds for the adapted solver runs on record: the translation ladder of 2026-11-23
(STATUS 11.44, AMR 1.80e-2 against uniform 2.31e-3 on the finest rung).
"""
import numpy as np


def steady_penetration(c, n=121, edge=60, depth=6, steps=4000):
    psi = np.zeros(n)
    for _ in range(steps):
        psi[edge] = 1.0                       # the disturbance, held in every step
        new = psi.copy()
        new[1:-1] = (psi[1:-1] - 0.5*c*(psi[2:] - psi[:-2])
                     + 0.5*c*c*(psi[2:] - 2*psi[1:-1] + psi[:-2]))
        new[edge:] = psi[edge:]               # only the cells upstream of the edge are free
        psi = new
    return abs(psi[edge - depth])


def main():
    for c in (0.3, 0.15, 0.075, 0.03):
        q = (1 - c)/(1 + c)
        num = steady_penetration(c, steps=int(4000*0.3/c))
        print(f"c = {c}: q = {q:.3f}, q^6 = {q**6:.4f}, 1D step 6 cells upstream: {num:.4f}")
        assert abs(num - q**6) < 2e-2*q**6, (c, num, q**6)


if __name__ == "__main__":
    main()
