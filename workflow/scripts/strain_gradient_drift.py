#!/usr/bin/env python3
"""The kinematic potential-flow test of the drop oscillation: the drift of ln|grad psi| per side
(2026-12-18, STATUS 11.49 item 41; case cases/oscillatingStrain3D, configs
config/slAmr/qvStrainOsc*.yaml).

The coupled oscillating droplet leaves a change of ln|grad psi| on the WATER side that does not
return with the motion (item 40, P1: P0 -0.025 after 3.1 periods). Inside the drop the l = 2
potential flow is the linear strain u = A(t) (2x, -y, -z). This case prescribes exactly that flow,
A(t) = A0 cos(pi t/tau), in the whole domain, with no momentum equation. The exact solution is
    psi(x, t) = psi0(c + diag(e^{-2S}, e^{S}, e^{S}) (x - c)),   S(t) = A0 tau/pi sin(pi t/tau),
which returns to psi0 at t = k tau.

Measurement per written state, the same on the numerical psi and on the exact psi of that instant
(both on the cell centres of the uniform lattice): |g| by central differences, d = psi/|g|; per
side the linear fit of ln|g| against d over 1.5 h < |d| < 4 h in 20 bins of the polar angle about
the x axis, extrapolated to d = 0; the side values projected on P0 and P2 (as
gradient_jump_test.py). Printed: the P0 and P2 changes from t = 0 per side, numerical minus exact,
and the L2 error of psi against the exact psi over |d| < 4 h, divided by h.

For OSC_STRAIN_MODEL dropOscillationPotential (item 42) the closed form holds only for the water
side (the band cells there stay inside the mean sphere r = R): the air-side exact columns are then
printed as nan, and the psi error is taken over the water half of the band only.

Usage: strain_gradient_drift.py <case dir> [<case dir> ...]   (reconstructed, ascii, uniform N^3
unit cube; N, PROFILE, OSC_STRAIN_A, OSC_STRAIN_TAU from case_params.json)
"""
import json
import os
import sys

import numpy as np

R, C = 1.0/6.0, 0.5


def read_internal(path, ncells):
    txt = open(path).read()
    i = txt.index("internalField")
    if "nonuniform" not in txt[i:i + 80]:
        raise ValueError("uniform internalField in " + path)
    start = txt.index("(", txt.index("List<", i)) + 1
    end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]


def side_values(psi, h, ct):
    n = psi.shape[0]
    g = np.zeros((3,) + psi.shape)
    for a in range(3):
        g[a] = (np.roll(psi, -1, axis=a) - np.roll(psi, 1, axis=a))/(2*h)
    gm = np.sqrt((g**2).sum(0))
    d = psi/np.maximum(gm, 1e-300)
    lg = np.log(np.maximum(gm, 1e-300))
    sel = (np.abs(d) > 1.5*h) & (np.abs(d) < 4*h)
    sel[:2] = sel[-2:] = False
    sel[:, :2] = sel[:, -2:] = False
    sel[:, :, :2] = sel[:, :, -2:] = False
    bins = np.linspace(-1, 1, 21)
    cb, vin, vout = [], [], []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        m = sel & (ct >= b0) & (ct < b1)
        vals = []
        for sgn in (-1, 1):
            mm = m & (np.sign(d) == sgn)
            if mm.sum() < 8:
                vals = None
                break
            A = np.stack([np.ones(mm.sum()), d[mm]/h], 1)
            c, *_ = np.linalg.lstsq(A, lg[mm], rcond=None)
            vals.append(c[0])
        if vals is None:
            continue
        cb.append(.5*(b0 + b1)); vin.append(vals[0]); vout.append(vals[1])
    cb = np.array(cb)
    A = np.stack([np.ones_like(cb), .5*(3*cb**2 - 1)], 1)
    ci, *_ = np.linalg.lstsq(A, np.array(vin), rcond=None)
    co, *_ = np.linalg.lstsq(A, np.array(vout), rcond=None)
    return np.array([ci[0], ci[1], co[0], co[1]]), d


for case in sys.argv[1:]:
    tok = json.load(open(os.path.join(case, "case_params.json")))["tokens"]
    n = int(tok["N_CELLS"]); prof = tok["PROFILE"]
    A0 = float(tok["OSC_STRAIN_A"]); tau = float(tok["OSC_STRAIN_TAU"])
    model = tok.get("OSC_STRAIN_MODEL", "linearFlow")
    h = 1.0/n
    ax = (np.arange(n) + .5)*h - C
    Z, Y, X = np.meshgrid(ax, ax, ax, indexing="ij")     # (k, j, i) = (z, y, x), x fastest
    r = np.sqrt(X**2 + Y**2 + Z**2)
    ct = X/np.maximum(r, 1e-300)

    def exact(t):
        S = A0*tau/np.pi*np.sin(np.pi*t/tau)
        q = np.sqrt((X*np.exp(-2*S))**2 + (Y*np.exp(S))**2 + (Z*np.exp(S))**2)
        return (q**2 - R**2)/(2*R) if prof == "quadraticSphere" else q - R

    times = sorted([x for x in os.listdir(case)
                    if x.replace(".", "").replace("e-", "").isdigit()], key=float)
    print("== %s  N = %d  profile %s  model %s  A0 = %g  tau = %g" % (case, n, prof, model, A0, tau))
    print("  t/tau |  dP0_in num   exact    num-ex  |  dP0_out num  exact    num-ex  |"
          "  dP2_in num-ex  dP2_out num-ex | L2(psi-ex)/h band")
    base_n = base_e = None
    for t in times:
        f = os.path.join(case, t, "psi")
        if not os.path.exists(f):
            continue
        psi = read_internal(f, n**3).reshape(n, n, n)
        pe = exact(float(t))
        vn, d = side_values(psi, h, ct)
        ve, _ = side_values(pe, h, ct)
        if base_n is None:
            base_n, base_e = vn.copy(), ve.copy()
        dn, de = vn - base_n, ve - base_e
        band = np.abs(d) < 4*h
        if model != "linearFlow":
            de[2] = de[3] = np.nan
            band &= d < 0
        err = np.sqrt(np.mean((psi - pe)[band]**2))/h
        print("  %5.2f | %+.2e %+.2e %+.2e | %+.2e %+.2e %+.2e | %+.2e %+.2e | %.3e"
              % (float(t)/tau, dn[0], de[0], dn[0] - de[0], dn[2], de[2], dn[2] - de[2],
                 dn[1] - de[1], dn[3] - de[3], err), flush=True)
