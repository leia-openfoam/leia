#!/usr/bin/env python3
"""The oscillating-droplet ladder against Lamb's linear viscous solution (2026-12-17).

Usage: plot_osc_ladder_vs_lamb.py <histories.csv> <out.png>
histories.csv: rows "study,TIME,m2CosCoefficient" (the solver CSVs of qvDropOscAmrN60, qvDropOscN80Cell,
qvDropOscAmrN104, qvDropOscAmrN136, qvDropOscAmrN176 and qvDropOscAmrN136QuadPS; N136 and N176 added 2026-12-17). Top: a(t)/a0 per rung and Lamb. Bottom: |a| at each extremum
(one per half period of Lamb) and Lamb's envelope. Water drop in air, R = 1 mm: rho 998.2/1.19, nu 1e-6/1.53e-5,
sigma 0.07274; Lamb: omega^2 = 24 sigma/((3 rho- + 2 rho+) R^3), rate 5 nu-/R^2."""
import csv, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
rows = list(csv.reader(open(sys.argv[1])))
def get(k):
    t = np.array([float(r[1]) for r in rows if r[0] == k]); a = np.array([float(r[2]) for r in rows if r[0] == k])
    return t, a/a[0]
sigma, r1, r2, nu1, R = 0.07274, 998.2, 1.19, 1e-6, 1e-3
w0 = np.sqrt(24*sigma/((3*r1 + 2*r2)*R**3)); lam = 5*nu1/R**2; wd = np.sqrt(w0**2 - lam**2); T = 2*np.pi/wd
lamb = lambda t: np.exp(-lam*t)*(np.cos(wd*t) + lam/wd*np.sin(wd*t))
ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
cell = {"qvDropOscAmrN60": ("per cell, $N_f$ = 60 (R/h = 10)", "#a9cdf6"),
        "qvDropOscN80Cell": ("per cell, $N_f$ = 80 (R/h = 13.3)", "#5a9eea"),
        "qvDropOscAmrN104": ("per cell, $N_f$ = 104 (R/h = 17.3)", "#257de0"),
        "qvDropOscAmrN136": ("per cell, $N_f$ = 136 (R/h = 22.7)", "#0f4a96"),
        "qvDropOscAmrN176": ("per cell, $N_f$ = 176 (R/h = 29.3)", "#08254d")}
ps = ("qvDropOscAmrN136QuadPS", "parallel surface, $N_f$ = 136", "#f47230")
fig, axs = plt.subplots(2, 1, figsize=(8.5, 8.2), sharex=True, gridspec_kw={"height_ratios": [3, 2], "hspace": 0.14})
t = np.linspace(0, 0.025, 3000)
ax = axs[0]
ax.plot(t*1e3, lamb(t), color=ink, lw=1.6, ls=(0, (5, 3)), label="Lamb, 5.0 1/s", zorder=4)
for k, (nm, c) in cell.items():
    tt, a = get(k); ax.plot(tt*1e3, a, color=c, lw=2, label=nm)
ax.axhline(0, color=ink2, lw=0.8, zorder=0)
ax.set_ylabel("mode-2 amplitude a(t)/a$_0$", color=ink)
fig.suptitle("Oscillating droplet (water in air, R = 1 mm): per-cell foot-point curvature against Lamb",
             color=ink, fontsize=11, x=0.08, ha="left", y=0.995)
ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=8.5, labelcolor=ink)
ax2 = axs[1]
win = [(k*T/2 - T/4, k*T/2 + T/4) for k in range(1, 7)]
def env(k):
    tt, a = get(k); te = [0.0]; ev = [1.0]
    for lo, hi in win:
        m = (tt >= lo) & (tt <= hi)
        if m.sum():
            j = np.argmax(np.abs(a[m])); te.append(tt[m][j]); ev.append(abs(a[m][j]))
    return np.array(te), np.array(ev)
tl = np.array([0] + [k*T/2 for k in range(1, 7)])
ax2.plot(tl*1e3, np.exp(-lam*tl), color=ink, lw=1.6, ls=(0, (5, 3)), marker="o", ms=5, label="Lamb")
for k, (nm, c) in cell.items():
    te, ev = env(k); ax2.plot(te*1e3, ev, color=c, lw=2, marker="o", ms=6, markeredgecolor="white", markeredgewidth=1)
te, ev = env(ps[0])
ax2.plot(te*1e3, ev, color=ps[2], lw=2, marker="s", ms=6, markeredgecolor="white", markeredgewidth=1, label=ps[1])
ax2.set_ylim(0, 1.05); ax2.set_ylabel("|a| at each extremum", color=ink); ax2.set_xlabel("time (ms)", color=ink)
ax2.legend(frameon=False, loc="lower left", fontsize=8.5, labelcolor=ink)
ax2.annotate("16 to 23 % lost in the first half period,\nslowly less on finer meshes", xy=(4.1, 0.79), xytext=(6.0, 0.18),
             fontsize=8.5, color=ink, arrowprops=dict(arrowstyle="-", color=ink2, lw=0.8))
for a_ in axs:
    a_.grid(True, color=grid, lw=0.8); a_.set_axisbelow(True)
    for s in ("top", "right"): a_.spines[s].set_visible(False)
    for s in ("left", "bottom"): a_.spines[s].set_color(ink2)
    a_.tick_params(colors=ink2)
fig.text(0.01, 0.0, "Lamb: linear viscous solution, rate 5ν⁻/R², period 8.23 ms. a(t): fitted mode-2 coefficient of the "
         "interface. Adapted mesh; the uniform mesh agrees within 1e-5.", fontsize=7.5, color=ink2)
fig.savefig(sys.argv[2], dpi=150, bbox_inches="tight")
