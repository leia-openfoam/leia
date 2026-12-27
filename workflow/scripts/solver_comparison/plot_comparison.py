#!/usr/bin/env python3
"""The figure of the three-solver droplet comparison (STATUS.md 11.49 item 88), R/h = 13.33, 64^3 cells, 8 ranks.
Usage: plot_comparison.py <runs dir> <out.png> [prefix of the interFlow runs at the bounded step, e.g. x33]. Input: series.csv and metrics.json of droplet_metrics.py, wall.txt.
Lamb: eps(t) = eps(0) exp(-beta t) cos(omega t), beta = 5 nu/R^2, omega^2 = 24 sigma/((3 rho_w + 2 rho_a) R^3)."""
import json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
runs, out = sys.argv[1:3]; X = sys.argv[3] if len(sys.argv) > 3 else "x23"; F = {"x50": "0.5", "x33": "0.33", "x23": "0.23"}[X]
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
ARMS = [("bas", "#ee7fac", "Basilisk, common step"), ("ifd", "#257de0", "interFlow, RDF, common step"),
        ("ifx", "#2a9d6f", "interFlow, height function, %s x step" % F), ("ifh", "#f2a600", "interFlow, height function, common step: unstable"),
        ("slf", "#f47230", "SLLS final setup")]
UNSTABLE = ("ifh",)      # its false velocity is shown; its oscillation, rates and cost carry no meaning
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "text.color": INK})
def run(arm, case):
    """The run at the common capillary step (k_; Basilisk has it by itself, m_); an SLLS run of the first set (ladder
    step, 4.3 times smaller) stands in only where the common-step run does not exist, and the legend says so."""
    if arm == "ifx":     # x23r: the repeat with a clean wall clock (the same fields)
        q = os.path.join(runs, "%sr_ifh_%s" % (X, case)); return q if os.path.exists(q) else os.path.join(runs, "%s_ifh_%s" % (X, case))
    k = os.path.join(runs, "k_%s_%s" % (arm, case)); m = os.path.join(runs, "m_%s_%s" % (arm, case))
    return m if arm == "bas" or (arm.startswith("sl") and not os.path.exists(k)) else k
def note(arm):
    return ", 0.23 x step (interim)" if arm.startswith("sl") and "/m_" in run(arm, "osc10") else ""
def series(arm, case):
    f = os.path.join(run(arm, case), "series.csv")
    return np.genfromtxt(f, delimiter=",", names=True) if os.path.exists(f) else None
def metric(arm, case, k):
    f = os.path.join(run(arm, case), "metrics.json")
    return json.load(open(f)).get(k) if os.path.exists(f) else None
def wall(arm, case):
    f = os.path.join(run(arm, case), "wall.txt")
    return float(re.search(r"wall=(\S+)", open(f).read()).group(1)) if os.path.exists(f) else None
beta = 5e-6/1e-6; om = np.sqrt(24*0.07274/((3*998.2 + 2*1.19)*1e-9)); t = np.linspace(0, 0.025, 2000)
fig = plt.figure(figsize=(12, 12.5)); G = fig.add_gridspec(3, 2, height_ratios=[1.15, 1, 1], hspace=0.55, wspace=0.24)
a = fig.add_subplot(G[0, :]); a.axhline(0, color=GRID, lw=0.8)
a.plot(t*1e3, np.exp(-beta*t)*np.cos(om*t), color=INK, lw=1.5, ls=(0, (5, 3)), label="Lamb (5.0 1/s)")
for k, c, n in ARMS:
    if k in UNSTABLE: continue
    s = series(k, "osc10")
    if s is not None: a.plot(s["t"]*1e3, s["eps"]/s["eps"][0], color=c, lw=2, label=n + note(k))
a.set(title="Oscillating droplet, 10 %: amplitude of the l = 2 mode over its initial value", xlabel="time, ms", xlim=(0, 25))
a.legend(ncol=3, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=10)
for i, (case, ttl) in enumerate((("stat", "Droplet at rest"), ("trans", "Translating droplet"))):
    a = fig.add_subplot(G[1, i]); a.grid(axis="y", color=GRID, lw=0.6)
    for k, c, n in ARMS:
        s = series(k, case)
        if s is not None: a.semilogy(s["t"][1:]*1e3, np.maximum(s["uL2"][1:], 1e-14), color=c, lw=2, label=n)
    a.set(title=ttl + ": false velocity, L2, m/s", xlabel="time, ms")
    if i == 0 and series("ifh", case) is not None: a.text(24.5, 0.2, "interFlow, height function, common step: unstable", ha="right", va="bottom", fontsize=9, color=INK2)
    a.set_ylim(top=2)
a = fig.add_subplot(G[2, 0]); a.grid(axis="x", color=GRID, lw=0.6)
a.axvline(5, color=INK, lw=1.5, ls=(0, (5, 3)))
for j, (case, lab) in enumerate((("osc5", "5 %"), ("osc10", "10 %"))):
    for i, (k, c, n) in enumerate([x for x in ARMS if x[0] not in UNSTABLE]):
        v = metric(k, case, "rate16")
        if v is not None:
            y = j*5 + i; a.barh(y, v, height=0.78, color=c); a.text(v + 0.4, y, "%.1f" % v, va="center", fontsize=9, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
a.set_yticks([1.5, 6.5], ["5 %", "10 %"])
a.set(title="Damping rate (dashed: Lamb)", xlabel="rate over six energy peaks, 1/s", ylim=(8.7, -0.7), ylabel="initial amplitude")
a = fig.add_subplot(G[2, 1]); a.grid(axis="x", color=GRID, lw=0.6)
cs = ["stat", "trans", "osc5", "osc10"]
for i, (k, c, n) in enumerate(ARMS):
    if k in UNSTABLE: continue
    w = [wall(k, x) for x in cs]
    P = [(x/60, j) for j, x in enumerate(w) if x]
    if P: a.scatter(*zip(*P), s=80, color=c, edgecolor="white", linewidth=1.2, zorder=3)
a.set_xscale("log"); a.set_yticks(range(4), ["at rest", "translating", "5 %", "10 %"])
a.set(title="Wall clock of the whole case, 8 ranks", xlabel="minutes, log scale", ylim=(3.5, -0.5))
fig.savefig(out, dpi=140, bbox_inches="tight", facecolor="white")
