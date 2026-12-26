#!/usr/bin/env python3
"""The jump of |grad psi| across the interface on the transported states (2026-12-17, STATUS 11.49 item 36).

DERIVED (item 34/36): the two phases strain the band differently. For the mode-l potential flows the normal strain at
the interface is -(l-1)/R and +(l+2)/R times the normal velocity inside and outside, and the SL transport gives
D ln|grad psi|/Dt = -n.grad(u).n, so ln|grad psi| becomes discontinuous across the zero set:
    J = ln|g|_out - ln|g|_in = (2l + 1) (eta(t) - eta(0))/R      (l = 2: 5 Delta m2 / R),
smoothed by viscosity (Stokes layers 0.051 mm water, 0.2 mm air) and by the discretization.
Measurement per state: |g| by central differences on the uniform lattice; per side the linear fit of ln|g| against
d = psi/|g| over 1.5 h < |d| < 4 h in bins of the polar angle about the drop axis (x); both fits extrapolated to d = 0;
J(theta) projected on P2(cos theta); every value is the change from the t = 0 state. Also the mean of ln|g| per side and the P2 part of the side values.
ADDED 2026-12-18 (item 40): the P0 part of each side value (no first-order response to the l = 2 motion, so it
shows the part of the change of |grad psi| that does not return with the motion, per side).
PRE-REGISTERED (before the run): the P2 coefficient of J follows 5 Delta m2/R within a factor 2 at 1, 2 and 3 ms in
the per-cell arm (the jump exists at the predicted size); FALSIFIED if |J_P2| < 0.2 |5 Delta m2/R| at 2 ms.
Usage: gradient_jump_test.py <case dir> [<case dir> ...]   (uniform N = 80, L = 6 mm, centre (3,3,3) mm)"""
import csv, os, sys
import numpy as np

def read_internal(path, ncells):
    txt = open(path).read()
    i = txt.index("internalField")
    start = txt.index("(", txt.index("List<", i)) + 1
    end = txt.index("\n)\n", start)
    return np.array(txt[start:end].split(), dtype=float)[:ncells]

n, L, R = 80, 0.006, 1e-3
# the fit window in cells; GJ_WINDOW=lo,hi changes it (item 71, 2026-12-25: 0.5,2.5 for a band-limited extension)
WLO, WHI = [float(x) for x in os.environ.get("GJ_WINDOW", "1.5,4").split(",")]
h = L/n
ax = (np.arange(n) + .5)*h - 3e-3
Z, Y, X = np.meshgrid(ax, ax, ax, indexing="ij")          # psi reshaped (k, j, i) = (z, y, x)
r = np.sqrt(X**2 + Y**2 + Z**2); ct = X/np.maximum(r, 1e-30)
P2 = .5*(3*ct**2 - 1)
for case in sys.argv[1:]:
    # a running solver leaves a last row that is not complete: skip it
    rows = [x for x in csv.DictReader(open(os.path.join(case, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv")))
            if x.get("TIME") not in (None, "") and x.get("m2CosCoefficient") not in (None, "")]
    tm = np.array([float(x["TIME"]) for x in rows]); m2 = np.array([float(x["m2CosCoefficient"]) for x in rows])
    m20 = m2[0]
    times = sorted([d for d in os.listdir(case) if d.replace(".", "").replace("e-", "").isdigit() and d != "0"],
                   key=float)
    times = ["0"] + times
    base = None
    print("==", os.path.basename(os.path.dirname(case.rstrip("/"))))
    for t in times:
        f = os.path.join(case, t, "psi")
        if not os.path.exists(f):
            continue
        psi = read_internal(f, n**3).reshape(n, n, n)
        g = np.zeros((3, n, n, n))
        for a in range(3):
            g[a] = (np.roll(psi, -1, axis=a) - np.roll(psi, 1, axis=a))/(2*h)
        gm = np.sqrt((g**2).sum(0)); d = psi/np.maximum(gm, 1e-30)
        lg = np.log(np.maximum(gm, 1e-30))
        sel = (np.abs(d) > WLO*h) & (np.abs(d) < WHI*h)
        sel[:2] = sel[-2:] = False; sel[:, :2] = sel[:, -2:] = False; sel[:, :, :2] = sel[:, :, -2:] = False
        bins = np.linspace(-1, 1, 21)
        J, W, cb = [], [], []
        side = {}
        for b0, b1 in zip(bins[:-1], bins[1:]):
            m = sel & (ct >= b0) & (ct < b1)
            vals = []
            for sgn in (-1, 1):
                mm = m & (np.sign(d) == sgn)
                if mm.sum() < 8:
                    vals = None; break
                A = np.stack([np.ones(mm.sum()), d[mm]/h], 1)
                c, *_ = np.linalg.lstsq(A, lg[mm], rcond=None)
                vals.append(c[0])
            if vals is None:
                continue
            J.append(vals[1] - vals[0]); cb.append(.5*(b0 + b1)); W.append(1.0)
            side.setdefault("in", []).append(vals[0]); side.setdefault("out", []).append(vals[1])
        J, cb = np.array(J), np.array(cb)
        p2 = .5*(3*cb**2 - 1)
        A = np.stack([np.ones_like(cb), p2], 1)
        cJ, *_ = np.linalg.lstsq(A, J, rcond=None)
        ci, *_ = np.linalg.lstsq(A, np.array(side["in"]), rcond=None)
        co, *_ = np.linalg.lstsq(A, np.array(side["out"]), rcond=None)
        if base is None:
            base = (cJ.copy(), ci.copy(), co.copy())
        cJ, ci, co = cJ - base[0], ci - base[1], co - base[2]
        dm2 = np.interp(float(t), tm, m2) - m20
        pred = 5*dm2/R
        print("t=%s  J_P2=%+.4f  pred 5*dm2/R=%+.4f  ratio=%.2f | J_mean=%+.4f | lng_in P2=%+.4f (pred -1*dm2/R=%+.4f) "
              "lng_out P2=%+.4f (pred +4*dm2/R=%+.4f) | P0 in=%+.4f out=%+.4f" % (t, cJ[1], pred, cJ[1]/pred if pred else
              float("nan"), cJ[0], ci[1], -dm2/R, co[1], 4*dm2/R, ci[0], co[0]), flush=True)
