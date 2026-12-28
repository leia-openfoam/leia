#!/usr/bin/env python3
"""Which cell gradient may linearUpwind read next to the interface? (STATUS.md 11.49 item 134; no solver run)

Exact solution: two fluids sheared along a plane interface, u(n) = G1 n in the liquid (n < 0), G2 n in the gas, with the
same tangential stress, mu1 G1 = mu2 G2. The cells hold the mass-weighted mean of u (the U of the conservative one-field
momentum). The exact face value is the mass-weighted mean of u on the face: rho_f U_f phi is then the exact momentum flux of
a uniform convecting velocity. 2D square cells, random angle and position of the interface, upwind cell C, face on its east side.
Error: root mean square over the faces, weighted by the face density, divided by G1 h.
"""
import numpy as np

rng = np.random.default_rng(1)
M, Q = 20000, 20
s = (np.arange(Q) + 0.5) / Q - 0.5


def run(name, rr, mr):
    """rr, mr: density and viscosity ratio liquid / gas."""
    th, d = rng.uniform(0, 2 * np.pi, M), rng.uniform(-1.5, 1.5, M)
    nx, ny = np.cos(th), np.sin(th)

    def mean(x, y):
        n = nx[:, None] * x[None] + ny[:, None] * y[None] + d[:, None]
        liq = n < 0
        rho = np.where(liq, rr, 1.0)
        return liq.mean(1), (rho * n * np.where(liq, 1.0, mr)).mean(1) / rho.mean(1), rho.mean(1)

    X, Y = (a.ravel() for a in np.meshgrid(s, s))
    aC, uC, _ = mean(X, Y)
    aE, uE, _ = mean(X + 1, Y)
    aW, uW, _ = mean(X - 1, Y)
    aF, uF, rF = mean(np.full(Q * 8, 0.5), (np.arange(Q * 8) + 0.5) / (Q * 8) - 0.5)
    mass = lambda a: a * rr / (a * rr + 1 - a)

    def lsq(wE, wW):  # least squares along the axis; no neighbour: zero, i.e. upwind
        w = wE + wW
        return np.where(w > 0, (wE * (uE - uC) + wW * (uC - uW)) / np.where(w > 0, w, 1), 0.0)

    liq = lambda f: f >= 0.5
    same = lambda f: lsq((liq(f(aE)) == liq(f(aC))) * 1.0, (liq(f(aW)) == liq(f(aC))) * 1.0)
    vol = lambda a: a
    gV = same(vol)
    mF = aF * rr / rF
    mC, mE, mW = mass(aC), mass(aE), mass(aW)
    of = lambda k: lsq((liq(aE) == k) * 1.0, (liq(aW) == k) * 1.0)  # gradient from the neighbours of one phase, C as anchor
    sch = {
        "upwind (no gradient)": 0 * uC,
        "linearUpwind, all neighbours (Gauss linear)": lsq(np.ones(M), np.ones(M)),
        "weight = volume fraction of the phase of C": lsq(np.where(liq(aC), aE, 1 - aE), np.where(liq(aC), aW, 1 - aW)),
        "only neighbours of the same phase, by volume": gV,
        "only neighbours of the same phase, by mass": same(mass),
        "weight = mass fraction of the phase of C": lsq(np.where(liq(mC), mE, 1 - mE), np.where(liq(mC), mW, 1 - mW)),
        "both phase gradients, by their share of the mass flux": mF * of(True) + (1 - mF) * of(False),
        "same phase by volume, times its share of the mass flux": gV * np.where(liq(aC), mF, 1 - mF),
    }
    # faces whose upwind cell has a neighbour on the other side of the interface or is cut
    near = ((aC > 0) & (aC < 1)) | (liq(aE) != liq(aC)) | (liq(aW) != liq(aC))
    print("%s: density ratio %.0f, viscosity ratio %.0f, %d faces near the interface" % (name, rr, mr, near.sum()))
    print("   %-56s %8s %14s %14s" % ("", "all", "C mostly liquid", "C mostly gas"))
    for k, g in sch.items():
        e = uC + g / 2 - uF
        rms = lambda m: np.sqrt((rF[m] * e[m] ** 2).sum() / rF[m].sum())
        print("   %-56s %8.3f %14.3f %14.3f" % (k, rms(near), rms(near & liq(aC)), rms(near & ~liq(aC))))


run("water and air", 838.8, 54.8)
run("bubble, case A", 10.0, 10.0)
run("control, no jump", 1.0, 1.0)
