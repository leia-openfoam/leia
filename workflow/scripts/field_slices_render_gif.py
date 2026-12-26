#!/usr/bin/env python3
"""Two-panel GIF (baseline | velocity extension) of alpha.water with velocity glyphs, from the slice files of
field_slices_extract.py (item 72).   python3 field_slices_render_gif.py <A|B> <out.gif> [--frames i,j,k (PNG stills next to the GIF)]
Glyphs: the in-plane velocity of every cell; colour = magnitude of the FULL velocity vector, saturated at CLIP;
length proportional to the in-plane speed, saturated at LCLIP (LEN cells long there). Background: alpha.water (white = gas, light blue = liquid), black line = alpha 0.5."""
import sys, io
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image

which, out = sys.argv[1], sys.argv[2]
stills = [int(x) for x in sys.argv[sys.argv.index("--frames") + 1].split(",")] if "--frames" in sys.argv else []
CLIP = 0.15                      # m/s, colour
LCLIP = 0.05                     # m/s, glyph length
LEN = 1.25                       # glyph length in cells at LCLIP
W0, W1 = 3, 45                   # window of the plot inside the stored window (42 cells, +-1.575 R)
base = np.load("slices_veBASE.npz"); ext = np.load("slices_veEXT.npz")
assert np.allclose(base["t"], ext["t"])
t = base["t"]*1e3
h = float(base["h"])*1e3; lo, hi = int(base["lo"]), int(base["hi"])
c = ((np.arange(lo, hi) + 0.5)*h - 3.0)[W0:W1]   # mm from the drop centre = units of R (R = 1 mm)
X, Y = np.meshgrid(c, c)
ext_im = [c[0] - h/2, c[-1] + h/2, c[0] - h/2, c[-1] + h/2]
if which == "A":
    key, comp, xl, yl = "A", (0, 1), "x / R", "y / R"
    where = "x-y plane through the drop centre (cell layer k = 40, z = +0.04 R); mode axis x horizontal"
else:
    key, comp, xl, yl = "B", (1, 2), "y / R", "z / R"
    where = "y-z plane at x = +0.19 R (cell layer i = 42); mode axis x normal to the plane"
bg = LinearSegmentedColormap.from_list("bg", ["#ffffff", "#cfe0f1"])
cm = LinearSegmentedColormap.from_list("mag", ["#f0b060", "#e07b1f", "#ad3a0c", "#4f1003"])
norm = Normalize(0, CLIP)
INK, MUTED = "#1f2328", "#57606a"
plt.rcParams.update({"font.size": 13, "font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": MUTED})

def frame(k):
    fig = plt.figure(figsize=(13.0, 7.3), dpi=100)
    axs = [fig.add_axes([0.065, 0.165, 0.405, 0.725]), fig.add_axes([0.495, 0.165, 0.405, 0.725])]
    cax = fig.add_axes([0.918, 0.165, 0.018, 0.725])
    for ax, d, title in zip(axs, (base, ext), ("without velocity extension (baseline)",
                                              "with velocity extension (closestPointTrace)")):
        al = d["alpha" + key][k][W0:W1, W0:W1]; U = d["U" + key][k][W0:W1, W0:W1]
        mag = np.sqrt((U**2).sum(-1))
        u, v = U[..., comp[0]], U[..., comp[1]]
        inpl = np.sqrt(u**2 + v**2)
        f = np.minimum(1.0, LCLIP/np.maximum(inpl, 1e-30))*(LEN*h/LCLIP)
        ax.imshow(al, origin="lower", extent=ext_im, cmap=bg, vmin=0, vmax=1, interpolation="nearest")
        if al.max() > 0.5 > al.min():
            ax.contour(X, Y, al, levels=[0.5], colors=[INK], linewidths=1.3)
        ax.quiver(X, Y, u*f, v*f, mag, cmap=cm, norm=norm, angles="xy", scale_units="xy", scale=1.0,
                  width=0.0042, headwidth=3.2, headlength=3.6, headaxislength=3.3, minlength=0.0, pivot="mid")
        ax.set_xlim(ext_im[0], ext_im[1]); ax.set_ylim(ext_im[2], ext_im[3]); ax.set_aspect("equal")
        ax.set_title(title, fontsize=14, color=INK, pad=8)
        ax.set_xlabel(xl)
        ax.text(0.02, 0.975, "max |U| in this plane: %.3f m/s" % mag.max(), transform=ax.transAxes, va="top",
                ha="left", fontsize=13, color=INK, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d0d7de", alpha=0.92))
        ax.text(0.02, 0.905, "max |U| in the domain: %.3f m/s" % float(d["umaxGlobal"][k]), transform=ax.transAxes,
                va="top", ha="left", fontsize=11.5, color=MUTED,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d0d7de", alpha=0.92))
    axs[0].set_ylabel(yl); axs[1].set_yticklabels([])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, extend="max")
    cb.set_label("|U| (m/s); colour saturates at %.2f" % CLIP, fontsize=12.5)
    fig.text(0.065, 0.962, "t = %5.2f ms" % t[k], fontsize=17, color=INK, weight="bold", va="center")
    fig.text(0.225, 0.962, where, fontsize=12, color=MUTED, va="center")
    fig.text(0.065, 0.045, "oscillating droplet, N = 80, R/h = 13.3. Background: volume fraction (white gas, blue liquid), black line "
             "alpha = 0.5. One glyph per cell: in-plane velocity,\nlength saturates at %.2f m/s, colour = magnitude of the "
             "full velocity vector." % LCLIP, fontsize=10.5, color=MUTED, va="center", linespacing=1.35)
    buf = io.BytesIO(); fig.savefig(buf, format="png"); plt.close(fig); buf.seek(0)
    return Image.open(buf).convert("RGB")

frames = [frame(k) for k in range(len(t))]
for k in stills:
    frames[k].save(out.replace(".gif", "_frame%02d.png" % k))
pal = [f.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for f in frames]
dur = [140]*len(pal); dur[0] = 900; dur[-1] = 1800
pal[0].save(out, save_all=True, append_images=pal[1:], duration=dur, loop=0, optimize=True)
print(out, len(pal), "frames", "t = %.3f to %.3f ms" % (t[0], t[-1]))
