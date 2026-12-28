#!/usr/bin/env python3
"""One transport step of psi, replayed from the written fields of a bubble run: which operator makes the volume? (STATUS 11.49 item 122, exploratory)
  volume_step_replay.py <run dir> [...]
At every instant with psi and Uext, rates in % of the initial volume per unit of time:
  csv      slope of phaseVolumeChange of the solver (its own volume fraction)
  Vtri     the volume of the trilinear psi against the initial volume, in % (does the solver's volume describe the same body?)
  central  rate of the volume of the trilinear psi under psi_t = -Uext.g, g = central differences
  fit      the same, g = the weighted least-squares fit over the 26 point neighbours (weights 1/|d|^2, anchored) of the solver
  step     one full step psi(x_c - d) of that quadratic polynomial, d = dt Uext - dt^2/2 (Uext.grad)Uext, dt = the step of the run
and the rate 'fit' split by the thickness of the thinner phase at the interface: below 3 cells, 3 to 6, above 6 (marching along the normal)."""
import csv, itertools, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun
from volume_source import read
from volume_flux_split import subs
O = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)]); W = 1. / (O**2).sum(1)
A = np.array([[x, y, z, x*x/2, y*y/2, z*z/2, x*y, x*z, y*z] for x, y, z in O], float); PINV = np.linalg.solve(A.T @ (W[:, None] * A), A.T * W)   # 9 x 26, in cells
M = 6; SUB = [np.array(p) for p in itertools.product((np.arange(M) + .5) / M - .5, repeat=3)]


def fit(psi):
    q = np.pad(psi, 1, mode="edge"); c = np.zeros((9,) + psi.shape)
    for k, o in enumerate(O):
        d = q[tuple(slice(1 + o[a], q.shape[a] - 1 + o[a]) for a in range(3))] - psi
        for j in range(9): c[j] += PINV[j, k] * d
    return c


def vol(psi, near, gn, dpsi=0.):
    p = psi + dpsi; r = np.zeros(len(near)); w = 1. / M
    for d in SUB: r += np.clip(.5 - subs(p[..., None], near, d)[:, 0] / (subs(gn[..., None], near, d)[:, 0] * w), 0, 1)
    return r / M**3


for D in (sys.argv[1:] if __name__ == "__main__" else []):
    N = int(D.split("N")[-1].split("/")[0][:2]); run = FoamRun(D, N, 3); V0 = .0654498 * N**3
    T = np.array(run.times); K = [k for k in range(len(T)) if T[k] > .3 and os.path.exists(os.path.join(run.procs[0], run.names[k], "Uext"))]
    r = [x for x in csv.DictReader(open(os.path.join(D, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"))) if x["phaseVolumeChange"]]; tt, vv = (np.array([float(x[c]) for x in r]) for c in ("TIME", "phaseVolumeChange"))
    print("==", D.split("/")[-2], "\n   t   csv V [%]  Vtri [%] |  csv    central   fit     step  | fit by thickness <3, 3-6, >6 cells (share of the area)", flush=True)
    for k in K:
        m = np.abs(tt - T[k]) < .06; s = np.polyfit(tt[m], vv[m], 1)[0]; dt = np.median(np.diff(tt[m]))
        psi = read(run, k, "psi", 1)[..., 0] * N; u = read(run, k, "Uext", 3)[..., ::-1] * N   # cells, z y x
        gc = np.stack(np.gradient(psi), -1); gn = np.maximum(np.linalg.norm(gc, axis=-1), .2); near = np.argwhere(np.abs(psi) < 2.5 * gn); inside = ((psi < 0) & (np.abs(psi) >= 2.5 * gn)).sum()
        c = fit(psi); gf = np.stack(c[:3], -1); base = vol(psi, near, gn); e = .2 / np.abs(u).max()
        rate = lambda g: (vol(psi, near, gn, -e * (u * g).sum(-1)) - vol(psi, near, gn, e * (u * g).sum(-1))) / (2 * e)
        a, b = rate(gc), rate(gf); du = np.stack([np.stack(np.gradient(u[..., i]), -1) for i in range(3)], -2); d = dt * u - dt**2 / 2 * np.einsum("...ij,...j->...i", du, u); x, y, z = -d[..., 0], -d[..., 1], -d[..., 2]
        new = psi + c[0]*x + c[1]*y + c[2]*z + c[3]*x*x/2 + c[4]*y*y/2 + c[5]*z*z/2 + c[6]*x*y + c[7]*x*z + c[8]*y*z; st = (vol(new, near, gn) - base) / dt
        n = (gf / np.maximum(np.linalg.norm(gf, axis=-1, keepdims=True), 1e-9))[tuple(near.T)]; p0 = psi[tuple(near.T)]; off = -(p0 / gn[tuple(near.T)])[:, None] * n; th = np.full(len(near), 99.)
        for q in np.arange(.75, 8.1, .25):
            for sg in (-1, 1):
                v = subs(psi[..., None], near, off + sg * q * n)[:, 0]; hit = (v * sg < 0) & (th > 98); th[hit] = q
        ar = np.abs(vol(psi, near, gn, .1) - vol(psi, near, gn, -.1)); cl = [th < 3, (th >= 3) & (th < 6), th >= 6]; f = 100. / V0
        print("%.2f  %+7.2f  %+7.2f  | %+6.2f  %+6.2f  %+6.2f  %+6.2f | %s (%s)" % (T[k], 100 * np.interp(T[k], tt, vv), f * (inside + base.sum()) - 100, 100 * s, f * a.sum(), f * b.sum(), f * st.sum(),
              " ".join("%+.2f" % (f * b[q].sum()) for q in cl), " ".join("%.0f%%" % (100 * ar[q].sum() / ar.sum()) for q in cl)), flush=True)
