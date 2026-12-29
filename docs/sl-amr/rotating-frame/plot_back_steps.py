#!/usr/bin/env python3
"""plot_back_steps.py DATA OUT.png: turning frame, shape error and volume at T against the number of time steps for one interpolation (back_steps.cpp)."""
import re, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = {}
for l in open(sys.argv[1]):
    m = re.match(r"T   N (\d+) steps \d+ K (\d+) velocity exact .*shape/V0 ([\d.]+) volume/V0 ([\d.]+) \(exact field ([\d.]+)\)", l)
    if m: d.setdefault(int(m[1]), []).append((int(m[2]), float(m[3]), float(m[4])/float(m[5])))
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
for n, c, rdf in ((32, "#f7b38a", .745), (64, "#f47230", .377)):
    k, e, v = zip(*sorted(d[n])); ax[0].plot(k, e, "-o", color=c, lw=2, ms=7); ax[1].plot(k, v, "-o", color=c, lw=2, ms=7, label=f"level set, N = {n}")
    ax[0].axhline(rdf, color={32: "#9cc3f0", 64: "#257de0"}[n], ls="--", lw=2); ax[0].text(1, rdf + .03, f"plicRDF, N = {n}", color="#333333", fontsize=10)
    ax[0].annotate(f"level set, N = {n}", (k[0], e[0]), xytext=(9, 5) if n == 32 else (-4, -22), textcoords="offset points", color="#333333", fontsize=10)
ax[1].axhline(1, color="#444444", lw=1.2); ax[1].text(1, 1.02, "exact", color="#333333", fontsize=10); ax[1].legend(frameon=False)
for a, t in zip(ax, ("shape error at T / initial volume", "volume at T / exact volume")):
    a.set_xscale("log", base=2); a.set_xticks((1, 2, 4, 8, 16, 32), ("1", "2", "4", "8", "16", "32")); a.set_ylim(0); a.set_xlabel("time steps per interpolation"); a.set_ylabel(t); a.grid(alpha=.25)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=150)
