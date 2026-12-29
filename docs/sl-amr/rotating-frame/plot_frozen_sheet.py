#!/usr/bin/env python3
"""plot_frozen_sheet.py DATA OUT.png: shape error of the shifted frozen sheet against the distance (oblique shift)."""
import sys, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = collections.defaultdict(list)
for l in open(sys.argv[1]):
    w = l.split()
    if len(w) > 8 and w[1] == "oblique" and w[4] in ("start", "out"): d[w[0], int(w[3])].append((float(w[6]), float(w[8])))
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.9), sharey=True)
S = (("levelset", "level set, against the exact volume", "#f47230", "-", "o"), ("transportOnly", "level set, transport error only", "#f47230", "--", "s"), ("plicRDF", "plicRDF", "#257de0", "-", "o"))
for a, n in zip(ax, (32, 64, 128)):
    for k, lab, c, ls, m in S:
        x, y = zip(*sorted(d[k, n])); a.plot(x, y, ls, color=c, marker=m, ms=7, lw=2, mfc=c if ls == "-" else "white", label=lab)
        if k != "transportOnly": a.annotate(f"{y[-1]:.2f}", (x[-1], y[-1]), xytext=(7, -4), textcoords="offset points", color="#333333")
    a.set_title(f"N = {n}"); a.grid(alpha=.25); a.set_xlim(-.01, .235); a.set_ylim(0); a.set_xlabel("distance / box length")
ax[0].set_ylabel("shape error / initial volume")
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="upper center", ncol=3, frameon=False); fig.tight_layout(rect=(0, 0, 1, .92)); fig.savefig(sys.argv[2], dpi=150)
