#!/usr/bin/env python3
"""The largest velocity over time, the plot that goes next to every table (supervisor, 2026-12-27).

usage: plot_max_velocity.py --out FIG.png --panel "TITLE" SERIES... [--panel "TITLE" SERIES...] [--caption TEXT] [--ylabel TEXT]
SERIES = LABEL|CSV|RUN|COLOR   CSV has the columns run,t_ms,umax,... ; RUN selects the rows.
The curves are the raw histories, thinned; no smoothing. The verdicts and orders stay on L2 and L1 (single-cell maxima do not converge).
"""
import argparse, csv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
a = argparse.ArgumentParser(); a.add_argument("--out", required=True); a.add_argument("--panel", nargs="+", action="append", required=True)
a.add_argument("--caption", default=""); a.add_argument("--ylabel", default="largest false velocity, m/s"); a.add_argument("--ylim", nargs=2, type=float)
a.add_argument("--xlabel", default="time, ms"); a.add_argument("--linear", action="store_true"); a = a.parse_args()
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#777", "text.color": "#222"})
fig, ax = plt.subplots(1, len(a.panel), figsize=(6.4 * len(a.panel), 5.2), sharey=True, squeeze=False); cache = {}
for x, p in zip(ax[0], a.panel):
    for s in p[1:]:
        label, f, run, col = s.split("|"); r = cache.setdefault(f, [q for q in csv.reader(open(f)) if len(q) > 2 and q[1] != "t_ms"])
        t, u = zip(*[(float(q[1]), float(q[2])) for q in r if q[0] == run and float(q[2]) > 0])
        x.plot(t, u, color=col, lw=2, label=label, solid_capstyle="round")
    x.set_yscale("linear" if a.linear else "log"); x.set_title(p[0], loc="left", fontsize=12.5); x.set_xlabel(a.xlabel); x.set_xlim(0, None)
    x.grid(axis="y", color="#e3e3e3", lw=.8); x.set_axisbelow(True); x.tick_params(colors="#555")
    x.legend(loc="upper center", bbox_to_anchor=(.5, -.13), ncol=2, frameon=False, fontsize=10)
ax[0][0].set_ylabel(a.ylabel)
if a.ylim: ax[0][0].set_ylim(*a.ylim)
if a.caption: fig.text(.01, .005, a.caption, fontsize=9, color="#555", va="bottom")
fig.tight_layout(rect=(0, .04 if a.caption else 0, 1, 1)); fig.savefig(a.out, dpi=130, facecolor="white")
