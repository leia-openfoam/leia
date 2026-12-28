#!/usr/bin/env python3
"""Frequency and decay rate of the mode l of a viscous droplet in a viscous gas: the exact linear eigenvalue problem (Miller and Scriven 1968 pose the same one).
usage: two_fluid_droplet_mode.py [--wall RADIUS_IN_M]     water in air, R = 1 mm; an outer spherical no-slip wall is optional (the size of the box)
DERIVATION. u = (U(r) Y, V(r) grad_s Y) exp(s t), div u = 0: V = (r U' + 2 U)/(l(l+1)). In each phase U = potential part + viscous part with k = sqrt(s/nu), Re k > 0:
  liquid U = A r^(l-1) + B i_l(k r)/r,  p = -rho s A r^l/l;   gas U = C r^(-l-2) + D k_l(k r)/r (+ E r^(l-1) + F i_l(k r)/r with a wall),  p = rho s C r^(-l-1)/(l+1) - rho s E r^l/l
At r = R: U, V and the shear stress mu (V' - V/r + U/r) are continuous, and p1 - p2 - 2 mu1 U1' + 2 mu2 U2' = sigma (l-1)(l+2) U/(R^2 s). Determinant = 0 for the complex s.
TESTS: no viscosity gives the frequency of Lamb, no gas and a small viscosity give (l-1)(2l+1) nu/R^2."""
import sys
import mpmath as mp
mp.mp.dps = 40
R, sig, l = mp.mpf("1e-3"), mp.mpf("0.07274"), 2


def mode(r1, m1, r2, m2, wall=None, scale=1):
    n1, n2 = m1 / r1, m2 / r2; w0 = mp.sqrt(l * (l - 1) * (l + 2) * (l + 1) * sig / (((l + 1) * r1 + l * r2) * R**3))
    i_ = lambda x: mp.sqrt(mp.pi / (2 * x)) * mp.besseli(l + mp.mpf(1) / 2, x); k_ = lambda x: mp.sqrt(mp.pi / (2 * x)) * mp.besselk(l + mp.mpf(1) / 2, x)
    def cols(s):
        k1, k2 = mp.sqrt(s / n1), mp.sqrt(s / n2); a, b, c = i_(k1 * R), k_(k2 * R), i_(k2 * (wall or R))
        f = [(1, lambda r: (r / R)**(l - 1), lambda: -r1 * s * R / l), (1, lambda r: i_(k1 * r) / a * R / r, lambda: 0), (2, lambda r: (r / R)**(-l - 2), lambda: r2 * s * R / (l + 1)), (2, lambda r: k_(k2 * r) / b * R / r, lambda: 0)]
        return f + ([(2, lambda r: (r / wall)**(l - 1), lambda: -r2 * s * R / l * (R / wall)**(l - 1)), (2, lambda r: i_(k2 * r) / c * R / r, lambda: 0)] if wall else [])
    def det(s):
        M = []
        for ph, U, p in cols(s):
            m = m1 if ph == 1 else m2; q = 1 if ph == 1 else -1; u, d, dd = [mp.diff(U, R, j) for j in (0, 1, 2)]; L = l * (l + 1)
            V = (R * d + 2 * u) / L; Vp = (R * dd + 3 * d) / L
            row = [q * u, q * V, q * m * (Vp - V / R + u / R) * R / m1, (q * (p() - 2 * m * d) - (sig * (l - 1) * (l + 2) / (R**2 * s) * u if ph == 1 else 0)) / (r1 * w0 * R)]
            if wall: uw, dw = U(wall), mp.diff(U, wall); row += [uw if ph == 2 else 0, (wall * dw + 2 * uw) if ph == 2 else 0]
            M.append(row)
        return mp.det(mp.matrix(M))
    g = (l - 1) * (2 * l + 1) * n1 / R**2; s = mp.findroot(det, (-g + 1j * w0, -1.1 * g + 1j * w0 * mp.mpf("0.999"), -1.3 * g + 1j * w0 * mp.mpf("0.998")), solver="muller", tol=1e-25)
    return -s.real, s.imag, w0


r1, m1, r2, m2 = [mp.mpf(x) for x in ("998.2", "9.982e-4", "1.19", "1.8207e-5")]
wall = mp.mpf(sys.argv[sys.argv.index("--wall") + 1]) if "--wall" in sys.argv else None
def show(name, *a, **k):
    d, w, w0 = mode(*a, **k); print("%-58s decay rate %.4f 1/s, period %.4f ms (frequency / inviscid %.5f)" % (name, d, 2e3 * mp.pi / w, w / w0))
show("TEST almost no gas, viscosity / 1000 (expect 0.005)", r1, m1 / 1000, r2 / 10**6, m2 / 10**9)
show("almost no gas, water (Lamb 5.0)", r1, m1, r2 / 10**6, m2 / 10**6)
show("water in air, unbounded", r1, m1, r2, m2)
for x in ([wall] if wall else [mp.mpf("3e-3"), mp.mpf("3.7e-3")]): show("water in air, spherical no-slip wall at %s mm" % mp.nstr(x * 1000, 3), r1, m1, r2, m2, wall=x)
