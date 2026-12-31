#!/usr/bin/env python3
"""Two liquid layers pressed onto each other: the semi-Lagrangian step with the quadratic fit in 1D (laptop, numpy, seconds).

    python3 docs/sl-amr/thin-gap/gap_compression_1d.py

Idea of the supervisor (2026-12-31): "the problem is when two fillaments are pressed onto each other, that there is a sign
change. Can't we do like two parabola translated towards each other? Like in python?"

MODEL. A line across two liquid layers with a gas gap between them. The flow compresses the line towards x = 0:
u = -eps x (the normal part of a stagnation flow; in 3D the layers stretch along the sheet, which a line across it does
not see). Exact solution: psi(x, t) = psi0(x exp(eps t)): the values of psi are carried, the widths shrink by exp(-eps t).
For data that vary in one direction, the least-squares quadratic of the 27 point neighbours is the parabola through three
cell values, so the 1D step is: departure point x_d = x exp(eps dt) (exact), psi_new(x) = parabola of the cell that holds
x_d and its two neighbours, evaluated at x_d. Cells of size h = 1, centres at i + 0.5, CFL 0.3 at the edge of the layers.

Profiles (liquid where psi < 0):
  twopar: psi0 = min((x - c)^2 - r^2, (x + c)^2 - r^2), two parabolas, layers of 8 cells, gap of 8 cells (kink at x = 0)
  cos:    psi0 = -a cos(2 pi x / L) - m, smooth layers; m shifts the zero level: the positive bump of the gap has the
          height B = a - m... (see code), the trough of a layer the depth D; B/D = 3, 1, 1/3.
Variants of the interpolation: quad (the method), quadclip (the parabola limited to the smallest and largest of its three
values), linear.
READ-OUT against the compression: the gap and the layer thickness of the exact solution in cells; the liquid length of the
computed psi (linear roots between cell centres) over the exact one, minus 1 (+ = generated liquid); the count of liquid
pieces among the two central layers (exact: 2); the smallest and largest psi between the layer centres.
EXPECTED (HYPOTHESIS, written before the run): a feature narrower than about 1.5 cells is erased; which one is erased
first, the gas gap (liquid is generated, the two layers merge) or the liquid layers (liquid is lost), is decided by the
sizes of psi: the side with the smaller |psi| loses. FALSIFIED if the sign of the volume error does not follow B/D."""
import numpy as np

def step(psi, xc, f, kind):
    xd = xc * f                                  # exact departure points for u = -eps x over one step
    j = np.clip(np.floor(xd - xc[0] + 0.5).astype(int), 1, len(xc) - 2)   # the cell that holds x_d
    s = xd - xc[j]
    a, b, c = psi[j - 1], psi[j], psi[j + 1]
    if kind == "linear":
        k = np.where(s >= 0, j + 1, j - 1); k = np.clip(k, 0, len(xc) - 1)
        return b + (psi[k] - b) * np.abs(s)
    q = b + 0.5 * (c - a) * s + 0.5 * (c - 2 * b + a) * s * s
    if kind == "quadclip":
        q = np.minimum(np.maximum(q, np.minimum(np.minimum(a, b), c)), np.maximum(np.maximum(a, b), c))
    return q

def liquid(psi, xc, lo, hi):
    """Liquid length in [lo, hi] with linear roots between cell centres, and the count of liquid pieces."""
    m = (xc >= lo) & (xc <= hi); p = psi[m]; L = 0.0; pieces = 0; inside = p[0] < 0
    if inside: pieces = 1
    for i in range(len(p) - 1):
        a, b = p[i], p[i + 1]
        if a < 0 and b < 0: L += 1.0
        elif a < 0 <= b: L += a / (a - b)
        elif b < 0 <= a: L += b / (b - a); pieces += 1
    return L, pieces

def run(name, psi0, kind, half=400, eps=1.0, cfl=0.3, edge=40.0):
    xc = np.arange(-half, half) + 0.5
    psi = psi0(xc); dt = cfl / (eps * edge); f = np.exp(eps * dt); t = 0.0; rows = []; marks = [1.0, 2.0, 4.0, 5.33, 8.0, 10.7, 16.0, 32.0]
    k = 0
    while k < len(marks):
        if np.exp(eps * t) >= marks[k] - 1e-9:
            F = np.exp(eps * t); ex = psi0(xc * F)
            # the exact liquid length of the two central layers, from a fine sampling
            xf = np.linspace(-edge / F * 1.5, edge / F * 1.5, 400001); pe = psi0(xf * F); Lex = (pe < 0).mean() * (xf[-1] - xf[0])
            Ln, pc = liquid(psi, xc, xf[0], xf[-1]); mid = np.abs(xc) < 12.0 / F + 1.0
            rows.append((F, 8.0 / F, 8.0 / F, Ln / Lex - 1.0, pc, psi[mid].min(), psi[mid].max()))
            k += 1
        psi = step(psi, xc, f, kind); t += dt
        # exact inflow at the two ends (the far field is not the question here)
        ex = psi0(xc * np.exp(eps * t)); psi[:3] = ex[:3]; psi[-3:] = ex[-3:]
    print(f"{name}, {kind}")
    print("   compression  gap  layer (cells, exact)   liquid over exact - 1   pieces   psi between the layers: min, max")
    for r in rows: print(f"   {r[0]:8.2f}   {r[1]:5.2f}  {r[2]:5.2f}            {r[3]:+8.3f}            {r[4]:3d}     {r[5]:+9.2e} {r[6]:+9.2e}")

r_, c_ = 4.0, 8.0
twopar = lambda x: np.minimum((x - c_)**2 - r_**2, (x + c_)**2 - r_**2)
def cosine(m):   # layers centred at +-8, period 16: gap 8 and layers 8 at m = 0
    return lambda x: -np.cos(2 * np.pi * (np.abs(x) - 8.0) / 16.0) * 16.0 - m if np.isscalar(x) else np.where(np.abs(x) < 16.0, -np.cos(2 * np.pi * (np.abs(x) - 8.0) / 16.0) * 16.0 - m, 16.0 - m + (np.abs(x) - 16.0)**2)
if __name__ == "__main__":
    for kind in ("quad", "quadclip", "linear"):
        run("two parabolas (bump 48, trough 16: B/D = 3)", twopar, kind)
    for m, lab in ((-8.0, "B/D = 3"), (0.0, "B/D = 1"), (8.0, "B/D = 1/3")):
        run(f"cosine layers, {lab} (bump {16+ -m if False else 16 - m:.0f}, trough {16 + m:.0f})", cosine(m), "quad")
