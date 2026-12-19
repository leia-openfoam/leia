#!/usr/bin/env python3
"""The strain budget of the recorded oscillating droplet (2026-12-19, STATUS 11.49 item 45).

Reads slStrainBudget.csv of leiaReplaySLAdvection -strainBudget (bins: side x 8 distance bins of h/2 from h/2 x
10 bins of cos t). Per step and side: the bin means of s = n.grad(u).n and of div(u); their P0 and P2 parts per distance bin
(least-squares fit c0 + c2 P2(cos t) over the cos t bins); the linear fit over the distance bins
with centres in [1.5 h, 4 h] (k = 2 ... 6), extrapolated to the zero set, as gradient_jump_test.py does for
ln|grad psi|. Since D ln|grad psi|/Dt = -n.grad(u).n, the predicted change of ln|grad psi| is
    I(t) = - sum over steps of s_extrapolated * deltaT,
per side, for P0 and P2. It is compared at the write times with the measured change of ln|grad psi| of the coupled
run (the coupled block of sl_replay_gradient_p0.txt: lng_in/out P2 and P0 in/out).
PRE-REGISTERED READ-OUT (B0, B1, B2): STATUS 11.49 item 45, written before the run.
Usage: strain_budget_eval.py <slStrainBudget.csv> <sl_replay_gradient_p0.txt>
"""
import csv
import re
import sys
import numpy as np

ND, NA = 8, 10
rows = list(csv.reader(open(sys.argv[1])))
head = rows[0]
data = np.array([r for r in rows[1:] if len(r) == len(head)], dtype=float)   # a row being written is incomplete
nb = 2*ND*NA
t, dt, h = data[:, 1], data[:, 2], data[:, 3]
S = data[:, 4:4 + nb].reshape(-1, 2, ND, NA)
D = data[:, 4 + nb:4 + 2*nb].reshape(-1, 2, ND, NA)
N = data[:, 4 + 2*nb:4 + 3*nb].reshape(-1, 2, ND, NA)
print(f"# {len(t)} steps, t = {t[0]:.6g} ... {t[-1]:.6g}; empty bins (k = 2..6) {int(np.sum(N[:, :, 2:7, :] == 0))}")
ct = -0.9 + 0.2*np.arange(NA)
P2a = 0.5*(3*ct**2 - 1)
with np.errstate(invalid="ignore", divide="ignore"):
    mS, mD = S/N, D/N
# least-squares fit m = c0 + c2 P2(cos t) over the cos t bins (the discrete sums of P2 over the bins are not zero)
Bfit = np.linalg.pinv(np.c_[np.ones(NA), P2a])        # (2, NA)
p0 = lambda m: np.nan_to_num(m) @ Bfit[0]
p2 = lambda m: np.nan_to_num(m) @ Bfit[1]
dk = (0.75 + 0.5*np.arange(ND))                       # bin centres in units of h
K = slice(2, 7)


def extrap(v):                                        # v: (steps, 2, ND) -> (steps, 2), linear fit to |d| = 0
    out = np.empty(v.shape[:2])
    A = np.c_[np.ones(5), dk[K]]
    for i in range(v.shape[0]):
        for s in range(2):
            c, *_ = np.linalg.lstsq(A, v[i, s, K], rcond=None)
            out[i, s] = c[0]
    return out


sP0, sP2, dP0 = extrap(p0(mS)), extrap(p2(mS)), extrap(p0(mD))
IP0 = -np.cumsum(sP0*dt[:, None], axis=0)
IP2 = -np.cumsum(sP2*dt[:, None], axis=0)
ID0 = np.cumsum(dP0*dt[:, None], axis=0)

meas = []
blk = open(sys.argv[2]).read().split("== ")
cpl = [b for b in blk if b.startswith("qvDropOscN80CellRec")][0]
for ln in cpl.splitlines():
    m = re.search(r"t=([0-9.e-]+).*lng_in P2=([+-][0-9.]+).*lng_out P2=([+-][0-9.]+).*P0 in=([+-][0-9.]+) out=([+-][0-9.]+)", ln)
    if m:
        meas.append([float(x) for x in m.groups()])
meas = np.array(meas)
print("# side 0 = inside (water), 1 = outside (air); I = -int s dt extrapolated to the zero set; Idiv = int div(u) dt")
print("# t(ms)   | P0 water: meas  budget | P0 air: meas  budget | P2 water: meas  budget | P2 air: meas  budget | Idiv P0 water  air")
for tm, li, lo, pi, po in meas[1:]:
    i = int(np.argmin(abs(t - tm)))
    print(f"{tm*1e3:7.3f}   | {pi:+.4f} {IP0[i,0]:+.4f}        | {po:+.4f} {IP0[i,1]:+.4f}      | {li:+.4f} {IP2[i,0]:+.4f}        "
          f"| {lo:+.4f} {IP2[i,1]:+.4f}      | {ID0[i,0]:+.4f} {ID0[i,1]:+.4f}")
for s, name in ((0, "water"), (1, "air")):
    mp2 = meas[1:, 1 + s]
    bp2 = np.array([IP2[int(np.argmin(abs(t - tm))), s] for tm in meas[1:, 0]])
    print(f"# B1 {name}: RMS(budget - measured P2) / RMS(measured P2) = "
          f"{np.sqrt(np.mean((bp2 - mp2)**2))/np.sqrt(np.mean(mp2**2)):.3f}")
print(f"# B2: P0 water at the last write time: measured {meas[-1,3]:+.4f}, budget "
      f"{IP0[int(np.argmin(abs(t - meas[-1,0]))),0]:+.4f}")
