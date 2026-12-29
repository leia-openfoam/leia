#!/usr/bin/env python3
"""Schematic of the band of the finest cells and of the fit at a level edge (pre-print, fig:band).

    make_sl_amr_band_figure.py <out.pdf>
(a) A quarter of a circular droplet on a 2D mesh. The layers follow eq:band: seed = cells with a face across which psi changes its sign, a layer
= the point neighbors of the layer before it; 3 + 1 + 5 + 1 = 10 finest layers, then 11 layers of the next coarser level at least (all other cells keep the base size).
(b) The data of the fit at a level edge: the mean of the children at the center of their parent, and the ghost value of a coarse cell."""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle

LIQ, LFILL, ACT, GRID, INK = "#1f6fd0", "#dcebfc", "#d9480f", "#9aa7b8", "#39424e"
C = {"seed": "#1f6fd0", "need": "#6ea9ee", "guard": "#c3dcf8", "mid": "#f3f6fa", "base": "#ffffff"}
plt.rcParams.update({"mathtext.fontset": "cm", "font.size": 8.5})
NX, NY, R, NB = 72, 56, 27.3, 10
x, y = np.meshgrid(np.arange(NX) + .5, np.arange(NY) + .5)
s = np.hypot(x, y) < R
seed = np.zeros_like(s)
seed[:, 1:] |= s[:, 1:] != s[:, :-1]; seed[:, :-1] |= s[:, 1:] != s[:, :-1]
seed[1:] |= s[1:] != s[:-1]; seed[:-1] |= s[1:] != s[:-1]


def grow(m):
    q = np.pad(m, 1)
    return np.max([np.roll(np.roll(q, i, 0), j, 1) for i in (-1, 0, 1) for j in (-1, 0, 1)], axis=0)[1:-1, 1:-1]


layer = np.full(s.shape, 99); layer[seed] = 0; m = seed
for k in range(1, NB + 1):
    m = grow(m); layer[m & (layer == 99)] = k
P = lambda q: q.reshape(q.shape[0]//2, 2, q.shape[1]//2, 2).max((1, 3))      # a parent is refined if a part of it lies in the band
fine = P(layer <= NB)
b = fine
for _ in range(3):                                                         # drawn: 3 layers of the middle level, the caption gives the rule
    b = grow(b)
mid = P(b)                                                                  # base cells that are refined once

fig = plt.figure(figsize=(7.1, 2.95))
a = fig.add_axes((.005, .02, .535, .9))
for J in range(mid.shape[0]):
    for I in range(mid.shape[1]):
        if not mid[J, I]:
            a.add_patch(Rectangle((4*I, 4*J), 4, 4, fc=C["base"], ec=GRID, lw=.5)); continue
        for j in (2*J, 2*J + 1):
            for i in (2*I, 2*I + 1):
                if not fine[j, i]:
                    a.add_patch(Rectangle((2*i, 2*j), 2, 2, fc=C["mid"], ec=GRID, lw=.4)); continue
                for v in (2*j, 2*j + 1):
                    for u in (2*i, 2*i + 1):
                        l = layer[v, u]
                        a.add_patch(Rectangle((u, v), 1, 1, fc=C["seed" if l == 0 else "need" if l <= 3 else "guard" if l <= NB else "mid"], ec=GRID, lw=.22))
t = np.linspace(0, np.pi/2, 200)
a.plot(R*np.cos(t), R*np.sin(t), color="white", lw=2.6); a.plot(R*np.cos(t), R*np.sin(t), color="#101418", lw=1.6)
a.set(xlim=(0, NX), ylim=(0, NY), xticks=(), yticks=(), aspect="equal")
box = dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.9)
a.text(3.2, 3.0, r"$\Omega^-$", fontsize=10, bbox=box); a.text(64, 49, r"$\Omega^+$", fontsize=10, bbox=box)
h = [Rectangle((0, 0), 1, 1, fc=C[k], ec=GRID, lw=.5) for k in ("seed", "need", "guard", "mid", "base")]
h.insert(0, plt.Line2D([], [], color="#101418", lw=1.6))
a.legend(h, [r"interface, $\phi = 0$", "seed", r"needed by the force, $l \leq 3$", r"margin, guard $n_g$, travel $n_t$", "next coarser level", "base mesh"], loc="lower right",
         fontsize=6.8, framealpha=.95, edgecolor="none", handlelength=1.1, handleheight=1.0, labelspacing=.35, borderpad=.5, bbox_to_anchor=(1.0, .0))
fig.text(.005, .945, "(a) band of the finest cells", fontsize=8.8)

b = fig.add_axes((.57, .02, .425, .9))
for j in range(3):
    b.add_patch(Rectangle((0, 2*j), 2, 2, fc="white", ec=GRID, lw=.9)); b.plot(1, 2*j + 1, "o", ms=4.2, color=INK)
for j in range(6):
    for i in range(4):
        b.add_patch(Rectangle((2 + i, j), 1, 1, fc=LFILL, ec=GRID, lw=.6))
        b.plot(2.5 + i, j + .5, "o", ms=2.6, color=INK, alpha=.55)
b.add_patch(Rectangle((2, 4), 2, 2, fill=False, ec=ACT, lw=1.6))                 # a refined parent
for i in (2.5, 3.5):
    for j in (4.5, 5.5):
        b.annotate("", (3 + .30*(i - 3), 5 + .30*(j - 5)), (i, j), arrowprops=dict(arrowstyle="-|>", color=ACT, lw=.9, shrinkA=2, shrinkB=0, mutation_scale=6))
b.plot(3, 5, "s", ms=5.5, color=ACT)
b.annotate("", (2.84, 5), (1.12, 5), arrowprops=dict(arrowstyle="-", color=ACT, lw=.9, ls=(0, (4, 2))))
b.text(4.12, 5.0, r"$\bar\phi_p$: mean of the children,"+"\n"+r"one datum of the coarse cell", fontsize=7.2, color=ACT, va="center", bbox=box)
b.plot(2.5, 1.5, "o", ms=5, color=LIQ)
for q in ((1.5, .5), (1.5, 1.5), (1.5, 2.5)):
    b.plot(*q, "o", ms=5, mfc="white", mec=LIQ, mew=1.3); b.plot((q[0] + .1, 2.4), (q[1] + .1*(1.5 - q[1]), 1.5 - .1*(1.5 - q[1])), color=LIQ, lw=.8, ls=(0, (4, 2)))
b.text(4.12, 1.5, r"ghost values $P_q$ of the coarse"+"\n"+"cells, data of the fine cell", fontsize=7.2, color=LIQ, va="center", bbox=box)
b.annotate("", (2.62, 1.5), (4.1, 1.5), arrowprops=dict(arrowstyle="-", color=LIQ, lw=.7))
b.text(1, -.12, r"level $\ell$", ha="center", va="top", fontsize=7.8); b.text(4, -.12, r"level $\ell+1$", ha="center", va="top", fontsize=7.8)
b.set(xlim=(-.05, 7.9), ylim=(-.6, 6.05), aspect="equal"); b.axis("off")
fig.text(.57, .945, "(b) data of the fit at a level edge", fontsize=8.8)
fig.savefig(sys.argv[1], facecolor="white"); fig.savefig(sys.argv[1].replace(".pdf", "_preview.png"), dpi=170, facecolor="white") if "--preview" in sys.argv else None
print("finest cells drawn %d, seed %d" % (fine.sum()*4, seed.sum()))
