#!/usr/bin/env python3
"""The mechanism of the per-cell over-damping, two panels (2026-12-18, STATUS 11.49 items 35 and 36).

Left: the P2 part of the jump of ln|grad psi| across the zero set on the field runs (gradient_jump_test.py output,
docs/sl-amr/sl-amr-technical-report/data/tables/gradient_jump_fields.txt), per cell and parallel surface, against the
potential-flow value 5 (m2(t) - m2(0))/R of each run. Right: the excess damping over Lamb of the per-cell delivery at
N_f = 80 against the initial amplitude (items 31, 35).
Usage: plot_overdamping_mechanism.py <gradient_jump_fields.txt> <out.png>"""
import re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs, cur = {}, None
for line in open(sys.argv[1]):
    if line.startswith("=="):
        cur = line.split()[1]; runs[cur] = []
        continue
    m = re.match(r"t=(\S+)\s+J_P2=(\S+)\s+pred 5\*dm2/R=(\S+)", line)
    if m and cur:
        runs[cur].append([float(m.group(1)), float(m.group(2)), float(m.group(3))])
ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
col = {"qvDropOscN80CellFields": ("per cell", "#1f5fbf"), "qvDropOscN80QuadPSFields": ("parallel surface", "#e2731d")}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"wspace": 0.32})
for k, (nm, c) in col.items():
    d = np.array(runs[k])
    a1.plot(d[:, 0]*1e3, -d[:, 1], color=c, lw=2, marker="o", ms=5, markeredgecolor="white", label=nm + ", measured")
    a1.plot(d[:, 0]*1e3, -d[:, 2], color=c, lw=1.5, ls=(0, (4, 3)), label=nm + ", 5 (m2(t) - m2(0))/R")
a1.set_xlabel("time (ms)", color=ink); a1.set_ylabel("- P2 part of the jump of ln|grad psi|", color=ink)
a1.set_title("Jump of |grad psi| across the zero set, N = 80", color=ink, fontsize=10, loc="left")
a1.legend(frameon=False, fontsize=8, labelcolor=ink, loc="upper left")
amp = np.array([2.5, 5.0, 10.0]); exc = np.array([31.0, 27.1, 21.9])
a2.plot(amp, exc, color="#1f5fbf", lw=2, marker="o", ms=7, markeredgecolor="white")
for x, y in zip(amp, exc):
    a2.annotate("%.1f 1/s" % y, (x, y), textcoords="offset points", xytext=(6, 6), fontsize=8.5, color=ink)
a2.set_xlim(0, 11); a2.set_ylim(0, 40)
a2.set_xlabel("initial mode-2 amplitude a0 (% of R)", color=ink); a2.set_ylabel("damping - Lamb's 5.0 (1/s)", color=ink)
a2.set_title("Per-cell excess damping, N_f = 80 (parallel surface: -2.3 1/s at 10 %)", color=ink, fontsize=10, loc="left")
for a in (a1, a2):
    a.grid(True, color=grid, lw=0.8); a.set_axisbelow(True)
    for s in ("top", "right"): a.spines[s].set_visible(False)
    for s in ("left", "bottom"): a.spines[s].set_color(ink2)
    a.tick_params(colors=ink2)
fig.text(0.01, -0.02, "Left: the two phases strain the band differently; ln|grad psi| jumps by (2l+1)(eta - eta0)/R "
         "across the zero set in potential flow. Right: the excess does not fall with the amplitude (a linear defect).",
         fontsize=7.5, color=ink2)
fig.savefig(sys.argv[2], dpi=150, bbox_inches="tight")
