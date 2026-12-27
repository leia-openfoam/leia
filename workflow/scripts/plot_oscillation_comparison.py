#!/usr/bin/env python3
"""Oscillating droplet: our solver against Lamb's solution, interFlow and Basilisk (STATUS 11.49 item 74, 2026-12-26).
  python3 plot_comparison.py <repo tables dir> <dir with osc_veBASE.csv osc_veEXT.csv bench_basilisk.csv bench_interFlow.csv> <out dir>
Figure 1: our case (R = 1 mm, 10 % l = 2, uniform N = 80, R/h = 13.3): the mode amplitude and the kinetic energy.
Figure 2: the case of the published benchmark (R = 0.5 mm, 5 %, water-air): the major semi-axis at R/h = 10 and 20.
Lamb: a(t) = a(0) exp(-beta t) cos(omega t), beta = 5 nu/R^2, omega^2 = 24 sigma/((3 rho_l + 2 rho_g) R^3);
E_k(t) = dE_s(0) exp(-2 beta t) sin^2(omega t), dE_s(0) = sigma (area of the initial spheroid - 4 pi R^2)."""
import csv, sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

tab, dat, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
C = dict(cell="#257de0", ext="#f47230", rdf="#00b894", hf="#f2a600", bas="#ee7fac", fp="#6a4ce2", lamb="#191919")
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "text.color": INK})
sigma, rl, rg, nu = 0.07274, 998.2, 1.19, 1e-6

def cols(path, *names):
    rows = [r for r in csv.DictReader(open(path)) if all(r.get(n) not in (None, "") for n in names)]
    return [np.array([float(r[n]) for r in rows]) for n in names]

def lamb(R):
    return 5*nu/R**2, np.sqrt(24*sigma/((3*rl + 2*rg)*R**3))

# ---------------- figure 1: our case
R = 1e-3; beta, om = lamb(R)
a, b = 1.1e-3, 0.9534626e-3; e = np.sqrt(1 - b*b/(a*a))
dEs = sigma*(2*np.pi*b*b*(1 + a/(b*e)*np.arcsin(e)) - 4*np.pi*R*R)
t = np.linspace(0, 0.025, 4000)
tb, ekb, m2b = cols(os.path.join(dat, "osc_veBASE.csv"), "TIME", "kineticEnergy", "m2CosCoefficient")
te, eke, m2e = cols(os.path.join(dat, "osc_veEXT.csv"), "TIME", "kineticEnergy", "m2CosCoefficient")
ke = te <= 7.0e-3                                   # the extension arm is read to 7 ms (item 72)
tr, m2r = cols(os.path.join(tab, "interflow_osc_m2_ifOscN80.csv"), "TIME", "m2CosCoefficient")
th, m2h = cols(os.path.join(tab, "interflow_osc_m2_ifKeOscN80HF.csv"), "TIME", "m2CosCoefficient")
trk, ekr = cols(os.path.join(tab, "ke_budget_N80_rdf.csv"), "TIME", "Ek")
thk, ekh = cols(os.path.join(tab, "ke_budget_N80_hf.csv"), "TIME", "Ek")
fig, ax = plt.subplots(2, 1, figsize=(11, 8.6), sharex=True)
A = ax[0]
A.axhline(0, color=GRID, lw=0.8)
A.plot(t*1e3, np.exp(-beta*t)*np.cos(om*t), color=C["lamb"], lw=1.6, label="Lamb, analytical (5.0 1/s)")
A.plot(t*1e3, np.exp(-4.3*t), color=C["bas"], lw=1.4, ls=(0, (5, 3)), label="Basilisk: envelope from the relayed rate 4.3 1/s (no time series here)")
A.plot(t*1e3, -np.exp(-4.3*t), color=C["bas"], lw=1.4, ls=(0, (5, 3)))
A.plot(th*1e3, m2h/m2h[0], color=C["hf"], lw=2, label="interFlow, plicRDF + height function (12.8 1/s)")
A.plot(tr*1e3, m2r/m2r[0], color=C["rdf"], lw=2, label="interFlow, plicRDF + RDF curvature (20.7 1/s)")
A.plot(tb*1e3, m2b/m2b[0], color=C["cell"], lw=2, label="SLLS, per-cell curvature, baseline (26.9 1/s)")
NEW = os.path.exists(os.path.join(dat, "osc_hyOSC.csv"))      # item 82: the arm that completes 25 ms
if NEW:
    tx, ekx, m2x = cols(os.path.join(dat, "osc_hyOSC.csv"), "TIME", "kineticEnergy", "m2CosCoefficient")
    A.plot(tx*1e3, m2x/m2x[0], color=C["ext"], lw=2.6, label="SLLS, extension + curvature at the interface point + mean density (3.6 1/s)")
elif os.path.exists(os.path.join(dat, "osc_ve4BASEhr.csv")):
    tbh, ekbh, m2bh = cols(os.path.join(dat, "osc_ve4BASEhr.csv"), "TIME", "kineticEnergy", "m2CosCoefficient")
    tx, ekx, m2x = cols(os.path.join(dat, "osc_ve4EXThr16.csv"), "TIME", "kineticEnergy", "m2CosCoefficient")
    kx = tx <= 16.5e-3                              # readable part; the arm grows from about 9 ms and DIVERGED at 23.6 ms (item 75)
    tx, ekx, m2x = tx[kx], ekx[kx], m2x[kx]
    A.plot(tbh*1e3, m2bh/m2bh[0], color=C["fp"], lw=1.6, label="SLLS baseline + face mobility of the mean density")
    A.plot(tx*1e3, m2x/m2x[0], color=C["ext"], lw=2.6, label="SLLS extension + that face mobility (grows from 9 ms, diverged at 23.6 ms)")
else:
    A.plot(te[ke]*1e3, m2e[ke]/m2e[0], color=C["ext"], lw=2, label="SLLS with velocity extension (read to 7 ms; lost later)")
A.set_ylabel("mode amplitude a(t) / a(0)"); A.set_ylim(-1.05, 1.05)
fig.legend(*A.get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.06, 0.955), fontsize=9.5, frameon=False, ncol=2)
fig.suptitle("Oscillating water droplet in air: R = 1 mm, 10 % initial amplitude, uniform N = 80 (R/h = 13.3); the same case in every run", fontsize=11.5, x=0.01, ha="left", color=INK)
B = ax[1]
B.plot(t*1e3, dEs*np.exp(-2*beta*t)*np.sin(om*t)**2*1e9, color=C["lamb"], lw=1.6, label="Lamb")
B.plot(thk*1e3, ekh*1e9, color=C["hf"], lw=2, label="interFlow HF")
B.plot(trk*1e3, ekr*1e9, color=C["rdf"], lw=2, label="interFlow RDF")
B.plot(tb*1e3, ekb*1e9, color=C["cell"], lw=2, label="SLLS baseline")
if NEW:
    B.plot(tx*1e3, ekx*1e9, color=C["ext"], lw=2.6)
elif os.path.exists(os.path.join(dat, "osc_ve4BASEhr.csv")):
    B.plot(tbh*1e3, ekbh*1e9, color=C["fp"], lw=1.6)
    B.plot(tx*1e3, ekx*1e9, color=C["ext"], lw=2.6)
else:
    B.plot(te[ke]*1e3, eke[ke]*1e9, color=C["ext"], lw=2, label="SLLS extension")
B.set_ylabel("kinetic energy (nJ)"); B.set_xlabel("time (ms)"); B.set_xlim(0, 25); B.set_ylim(0, 3.5)
B.grid(axis="y", color=GRID, lw=0.6); A.grid(axis="y", color=GRID, lw=0.6)
B.text(0.995, 0.96, "Lamb: excess surface energy of the initial spheroid (3.25 nJ) x exp(-2 beta t) sin^2(omega t)", transform=B.transAxes, ha="right", va="top", fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.84))
fig.savefig(os.path.join(out, "oscillation_our_case_N80.png"), dpi=140)
# the kinetic-energy peaks, for the text
def peaks(tt, ee, W):
    return [(tt[i]*1e3, ee[i]*1e9) for i in range(W, len(ee) - W) if ee[i] == ee[i - W:i + W + 1].max() and ee[i] > ee[i - W] and ee[i] > ee[i + W]]
print("Lamb: beta %.3f 1/s, omega %.1f rad/s, period %.4f ms, dEs(0) %.4e J" % (beta, om, 2e3*np.pi/om, dEs))
tp = (np.arange(6) + 0.5)*np.pi/om
print("Lamb peaks (ms: nJ):", " ".join("%.3f:%.3f" % (x*1e3, dEs*np.exp(-2*beta*x)*1e9) for x in tp))
print("baseline peaks:", " ".join("%.3f:%.3f" % p for p in peaks(tb, ekb, 40)))
print("extension peaks (to 7 ms):", " ".join("%.3f:%.3f" % p for p in peaks(te[ke], eke[ke], 40)))
print("interFlow RDF peaks:", " ".join("%.3f:%.3f" % p for p in peaks(trk, ekr, 3)))
print("interFlow HF peaks:", " ".join("%.3f:%.3f" % p for p in peaks(thk, ekh, 3)))

# ---------------- figure 2: the published benchmark case
R = 0.5e-3; beta, om = lamb(R)
def bench(path):
    d = {}
    for r in csv.DictReader(open(path)):
        d.setdefault((r["solver"], r["resolution"]), []).append((float(r["time"]), float(r["major_semi_axis_length"])))
    return {k: np.array(sorted(v)) for k, v in d.items()}
bb = bench(os.path.join(dat, "bench_basilisk.csv")); bi = bench(os.path.join(dat, "bench_interFlow.csv"))
fig, ax = plt.subplots(2, 1, figsize=(11, 8.6), sharex=True)
for A, res in zip(ax, ("100", "200")):
    s0 = bb[("Basilisk", res)]
    a0 = s0[0, 1] - R
    tt = np.linspace(0, s0[-1, 0], 4000)
    A.axhline(1, color=GRID, lw=0.8)
    A.plot(tt*1e3, 1 + a0/R*np.exp(-beta*tt)*np.cos(om*tt), color=C["lamb"], lw=1.6, label="Lamb, analytical (20.0 1/s)")
    A.plot(s0[:, 0]*1e3, s0[:, 1]/R, color=C["bas"], lw=2, label="Basilisk (published)")
    for key, col, lab in ((("interFlow-RDF", res), C["rdf"], "interFlow, plicRDF + RDF curvature (published)"),
                          (("interFlow-fP", res), C["fp"], "interFlow, plicRDF + fitParaboloid (published)")):
        s = bi[key]; A.plot(s[:, 0]*1e3, s[:, 1]/R, color=col, lw=2, label=lab)
    A.set_ylabel("major semi-axis / R"); A.grid(axis="y", color=GRID, lw=0.6)
    A.set_title("resolution %s cells per box edge, R/h = %d" % (res, int(res)//10), fontsize=11, loc="left", color=INK)
    print("benchmark res", res, "a0/R = %.4f" % (a0/R), "t end %.3f ms" % (s0[-1, 0]*1e3))
fig.legend(*ax[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.06, 0.955), fontsize=9.5, frameon=False, ncol=2)
ax[1].set_xlabel("time (ms)")
fig.suptitle("Published benchmark (doi:10.48328/tudatalib-989): water droplet in air, R = 0.5 mm, 5 % initial amplitude; curves as published", fontsize=11.5, x=0.01, ha="left", color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.90))
fig.savefig(os.path.join(out, "oscillation_published_benchmark.png"), dpi=140)
