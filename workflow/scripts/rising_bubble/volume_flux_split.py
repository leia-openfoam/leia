#!/usr/bin/env python3
"""Does the interface velocity or the transport of psi change the volume of the bubble? (STATUS 11.49 item 122)
  volume_flux_split.py <t from> <t to> <run dir> [...]
At every written instant: Q(u) = d/de V(psi - e u.grad psi) at e = 0 = the volume flux of the velocity u through the zero level set, for u = Uext
(what the solver transports psi with) and u = U (the velocity of the cells), central difference with a displacement of 0.2 cells; V(psi) from 6^3 sub-points per cell near
the interface, trilinear psi, a linear step over one sub-point. Beside it the measured rate dV/dt: the slope of phaseVolumeChange of the solver CSV over
t -+ 0.06. Only the instants with psi and Uext (every 0.5).
  Q(Uext) = dV/dt      the interface velocity makes the volume
  Q(Uext) = 0          the transport of psi makes it
Parts of Q(Uext) by the direction of the interface, n_y of the normal out of the gas: top (> 0.5), side, bottom (< -0.5). In % of the initial volume per unit of time."""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bubble_metrics import FoamRun
from volume_source import read
M = 6; o = (np.arange(M) + .5) / M - .5


def subs(F, idx, off):
    """trilinear F at the point (cell idx) + off, in cells"""
    x = idx + off   # arrays are [z, y, x]
    i0 = np.clip(np.floor(x).astype(int), 0, np.array(F.shape[:3]) - 2); s = np.clip(x - i0, 0, 1); r = 0
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1):
                w = (s[:, 0] if a else 1 - s[:, 0]) * (s[:, 1] if b else 1 - s[:, 1]) * (s[:, 2] if c else 1 - s[:, 2])
                r = r + (w[:, None] * F[i0[:, 0] + a, i0[:, 1] + b, i0[:, 2] + c])
    return r


def one(run, k, sg):
    h = 1. / run.shape[2]; psi = sg * read(run, k, "psi", 1); g = np.stack(np.gradient(psi[..., 0], h), -1); gm = np.linalg.norm(g, axis=-1)
    adv = {n: (read(run, k, n, 3)[..., ::-1] * g).sum(-1, keepdims=True) for n in ("Uext", "U")}
    near = np.argwhere(np.abs(psi[..., 0]) < 2.5 * h * gm); inside = (psi[..., 0] < 0) & ~(np.abs(psi[..., 0]) < 2.5 * h * gm)
    cl = np.zeros(len(near)); ny = (g[..., 1] / np.maximum(gm, 1e-300))[tuple(near.T)]
    V = inside.sum() * float(M**3); w = h / M; e = {n: .2 * h / max(np.abs(adv[n][..., 0] / np.maximum(gm, 1e-300))[tuple(near.T)].max(), 1e-12) for n in adv}
    Q = {n: np.zeros(len(near)) for n in adv}; gn = gm[..., None]
    H = lambda p, q: np.clip(.5 - p / (q * w), 0, 1)
    for a in o:
        for b in o:
            for c in o:
                d = np.array([a, b, c]); p = subs(psi, near, d)[:, 0]; q = subs(gn, near, d)[:, 0]; V += H(p, q).sum()
                for n in adv:
                    r = subs(adv[n], near, d)[:, 0]; Q[n] += (H(p - e[n] * r, q) - H(p + e[n] * r, q)) / (2 * e[n])
    s = h**3 / M**3
    return V * s, Q["Uext"].sum() * s, Q["U"].sum() * s, [Q["Uext"][m].sum() * s for m in (ny > .5, np.abs(ny) <= .5, ny < -.5)]


if __name__ == "__main__":
    t0, t1 = map(float, sys.argv[1:3])
    for d in sys.argv[3:]:
        j = json.load(open(os.path.join(d, "run.json"))) if os.path.exists(os.path.join(d, "run.json")) else dict(N=int(d.split("N")[-1].split("/")[0][:2]), dims=3); run = FoamRun(d, j["N"], j["dims"])
        T = np.array([float(x) for x in run.names]); K = [k for k in range(len(T)) if t0 - .03 <= T[k] <= t1 + .03 and os.path.exists(os.path.join(run.procs[0], run.names[k], "Uext"))]
        p0 = read(run, K[0], "psi", 1); sg = 1. if (p0 < 0).mean() < .5 else -1.; V0 = 0.0654498
        r = [x for x in csv.DictReader(open(os.path.join(d, "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"))) if x["phaseVolumeChange"]]
        tt, vv = (np.array([float(x[c]) for x in r]) for c in ("TIME", "phaseVolumeChange"))
        print("==", d.split("/")[-2], " rates in %/time\n   t    V/V0-1 [%]   dV/dt  Q(Uext)   Q(U)  |   top    side   bottom")
        for k in K:
            m = np.abs(tt - T[k]) < .06; s = np.polyfit(tt[m], vv[m], 1)[0]; V, q, u, c = one(run, k, sg)
            print("%.2f  %+8.3f  %+8.2f %+8.2f %+8.2f | %+7.2f %+7.2f %+7.2f" % ((T[k], 100 * np.interp(T[k], tt, vv), 100 * s, 100 * q / V0, 100 * u / V0) + tuple(100 * x / V0 for x in c)), flush=True)
