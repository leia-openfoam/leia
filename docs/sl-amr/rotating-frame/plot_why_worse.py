#!/usr/bin/env python3
"""plot_why_worse.py DATA OUT.png: shape error after the shift of 0.2, stacked by the local thickness of the sheet (why_worse.py)."""
import re, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = (("plicRDF", "plicRDF"), ("fit:psi:0.1", "level set, present"), ("fit:psi:0.5", "larger time step (Courant 0.5)"), ("fit:distance:0.1", "distance function as ψ"), ("t5:psi:0.1", "5-point interpolation"),
     ("t5:distance:0.1", "distance + 5-point"), ("once:psi:0.1", "one single interpolation"))
T = open(sys.argv[1]).read(); plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.1), sharey=True); C = ("#0b3d73", "#257de0", "#86b6ef", "#d3e4f8"); L = ("below 1 cell", "1 to 2", "2 to 4", "above 4")
for a, n in zip(ax, (32, 64)):
    for i, (k, lab) in enumerate(R):
        m = re.search(rf"^N {n} {re.escape(k)} 0\.2 .*?error ([\d.]+) by thickness ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+)", T, re.M); x = 0
        for q in range(4):
            v = float(m.group(2 + q)); a.barh(i, v, left=x, height=.62, color=C[q], edgecolor="white", lw=1.2, label=L[q] if i == 0 else None); x += v
        a.text(x + .015, i, f"{float(m.group(1)):.2f}", va="center", color="#333333")
    a.set_title(f"N = {n}"); a.set_xlabel("shape error / initial volume"); a.grid(axis="x", alpha=.25); a.set_axisbelow(True)
ax[0].set_yticks(range(len(R)), [r[1] for r in R]); ax[0].invert_yaxis()
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=4, frameon=False, title="error where the sheet is this thick"); fig.tight_layout(rect=(0, 0, 1, .87)); fig.savefig(sys.argv[2], dpi=150)
