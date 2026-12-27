#!/usr/bin/env python3
"""Table and figure of the rising bubble: the runs of run_bubble.sh against the published data (STATUS.md 11.49 item 90).

  compare_bubble.py --case A|B --ref <folder of fetch_reference.sh> --out <prefix> <run dir> [...]
  compare_bubble.py --gate5 --ref <folder> <run dir of run_published.sh>      gate G5: against the published run of the same N

Reads run.json, wall.txt, series.csv (bubble_metrics.py) and the per-step history of each solver (rise velocity, centroid).
Writes <prefix>_values.csv (one row per run, quantity and instant: value, reference, error, relative error, u_ref), and
<prefix>_curves.png. Values between two snapshots: cubic interpolation in time (interval 0.1); velocity and centroid
from the per-step history (linear). Error = value - reference; the reading rule of item 90 is applied by eye of the table
of errors at N = 128 and printed for each quantity (slls against bas and ifhf).
"""
import argparse
import csv
import glob
import json
import os
import re

import numpy as np

# Turek, Mierka, Baeumler 2017, Table 2, finest level; centroid = 0.5 + rise, sizes = ratio times 0.5
TUREK = {1.0: dict(rise=0.35709, cy=0.77583, sphericity=0.97418, dy=0.78708*0.5, dx=1.10608*0.5),
         3.0: dict(rise=0.34876, cy=1.47266, sphericity=0.95925, dy=0.73368*0.5, dx=1.15776*0.5)}
# |Turek - NaSt3DGPF| at t = 3 (pre-registered): 0.3 % velocity, 0.5 % centroid displacement, 0.05 % sphericity, 0.4 % sizes
UREF_A = dict(rise=0.003, cy=0.005, sphericity=0.0005, dy=0.004, dx=0.004)
NAMES = dict(rise="rise velocity", cy="centroid height", sphericity="sphericity", dy="height of the bubble", dx="width of the bubble",
             volErr="relative volume change")
INK, INK2, GRID = "#191919", "#666666", "#e4e4e4"
COLOR = dict(slls="#257de0", ifhf="#f47230", bas="#00b894", basc="#f2a600", sllslu="#6a4ce2", ifhfm="#ee7fac", ifrdf="#008a17",
             published="#8a5a2b", basb="#ec4647", bast="#ec4647", basd="#ec4647")
LABEL = dict(published="interFlow, published case re-run (gate G5)", slls="SLLS", ifhf="interFlow, height function", bas="Basilisk", basc="Basilisk, conserving", sllslu="SLLS, linearUpwind (diagnostic)",
             ifhfm="interFlow, backward and upwind (control)", ifrdf="interFlow, RDF curvature", basb="Basilisk, body force (control)",
             bast="Basilisk, TOLERANCE 1e-6 (control)", basd="Basilisk, time step of SLLS (control)")


def table(path):
    """Numeric rows of a text file; rows with another column count are dropped."""
    r = []
    for l in open(path):
        try:
            r.append([float(x) for x in l.replace(",", " ").split()])
        except ValueError:
            pass
    n = max(map(len, r))
    return np.array([x for x in r if len(x) == n])


def published(case, ref):
    """{name: {quantity: (t, value)}}"""
    out = {}
    if case == "A":
        for s in ("DROPS", "NaSt3D"):
            f = lambda q: table(os.path.join(ref, "adelsberger", f"TC1_{q}_{s}.txt"))
            d = f("diameter")
            out[s] = {q: (a[:, 0], a[:, 1]) for q, a in (("rise", f("riseVelocity")), ("cy", f("centerOfMass")),
                                                        ("sphericity", f("sphericity")))}
            out[s]["dx"], out[s]["dy"] = (d[:, 0], d[:, 1]), (d[:, 0], d[:, 2])
    else:
        for s, nm in (("interFlow", "interFlow N = 320 (published)"), ("interIsoFoam", "interIsoFoam N = 320 (published)")):
            f = lambda q: table(os.path.join(ref, "gamet/HysingBenchmark_Results/3D", f"C2RESULTS_{s}", "320x640x320", f"bubble_{q}.dat"))
            v, c, p = f("velocity"), f("centroid"), f("sphericity")
            out[nm] = dict(rise=(v[:, 0], v[:, 2]), cy=(c[:, 0], c[:, 2]), sphericity=(p[:, 0], p[:, 1]))
    return out


def reference(case, pub):
    """{t: {q: (value, uncertainty)}}"""
    if case == "A":
        return {t: {q: (v, UREF_A[q]*(v - 0.5 if q == "cy" else v)) for q, v in d.items()} for t, d in TUREK.items()}
    a, b = pub.values()
    out = {}
    for t in (1.0, 1.5, 3.0, 3.5):
        out[t] = {}
        for q in ("rise", "cy", "sphericity"):
            if q == "sphericity" and t > 1.5:
                continue
            u, v = np.interp(t, *a[q]), np.interp(t, *b[q])
            out[t][q] = (0.5*(u + v), abs(u - v))
    return out


def load(d):
    r = json.load(open(os.path.join(d, "run.json")))
    r["dir"] = d
    s = np.genfromtxt(os.path.join(d, "series.csv"), delimiter=",", names=True)
    r["series"] = {k: np.atleast_1d(s[k]) for k in s.dtype.names}
    if r["solver"] == "basilisk":
        a = np.genfromtxt(os.path.join(d, "steps.csv"), delimiter=",", names=True)
        r["hist"] = dict(t=a["t"], rise=a["riseVelocity"], cy=a["cy"], uMax=a["maxU"])
    else:
        rows = []
        for l in open(glob.glob(os.path.join(d, "postProcessing/bubbleMeans/0/*.dat"))[0]):
            if not l.startswith("#"):
                rows.append([float(x) for x in re.sub(r"[()]", " ", l).split()])
        a = np.array(rows)
        r["hist"] = dict(t=a[:, 0], rise=a[:, 2], cy=a[:, 5])
    w = os.path.join(d, "wall.txt")
    m = re.search(r"wall=([0-9.]+)", open(w).read()) if os.path.exists(w) else None
    r["wall"] = float(m.group(1)) if m else np.nan
    r["steps"] = len(r["hist"]["t"])
    return r


def value(r, q, t):
    if q in ("rise", "cy"):
        h = r["hist"]
        return float(np.interp(t, h["t"], h[q])) if t <= h["t"][-1] + 0.02 else np.nan   # a fixed step can end just before t
    from scipy.interpolate import CubicSpline
    s = r["series"]
    if t > s["t"][-1] + 0.02 or len(s["t"]) < 4:
        return np.nan
    return float(CubicSpline(s["t"], s[q])(t))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices="AB")
    ap.add_argument("--gate5", action="store_true")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out")
    ap.add_argument("--title", default="")
    ap.add_argument("--orders", action="store_true", help="observed order between two consecutive meshes of the same arm (give one run per mesh)")
    ap.add_argument("runs", nargs="+")
    a = ap.parse_args()
    if a.gate5:
        return gate5(a.ref, a.runs[0])
    pub = published(a.case, a.ref)
    ref = reference(a.case, pub)
    runs = [load(d) for d in a.runs]
    for r in runs:                      # two runs can have the same arm and mesh (locator, time step): the name tells them apart
        r["name"] = os.path.basename(r["dir"].rstrip("/"))
    rows = []
    for r in runs:
        for t, qs in ref.items():
            for q, (v0, u) in qs.items():
                v = value(r, q, t)
                scale = v0 - 0.5 if q == "cy" else v0
                rows.append(dict(run=r["name"], arm=r["arm"], N=r["N"], ranks=r["ranks"], t=t, quantity=q, value=v, reference=v0, error=v - v0,
                                 percent=100*(v - v0)/scale, u_ref_percent=100*u/scale))
    with open(a.out + "_values.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader()
        w.writerows({k: ("%.6g" % x if isinstance(x, float) else x) for k, x in r.items()} for r in rows)
    print("error in % of the reference (centroid: of the rise)")
    print("%-20s %4s %5s" % ("run", "N", "t") + "".join("%12s" % q for q in ("rise", "cy", "sphericity", "dy", "dx")))
    for r in runs:
        for t in ref:
            e = {x["quantity"]: x["percent"] for x in rows if x["run"] == r["name"] and x["t"] == t}
            print("%-20s %4d %5.1f" % (r["name"], r["N"], t) + "".join("%12.3f" % e.get(q, np.nan) for q in ("rise", "cy", "sphericity", "dy", "dx")))
    print("%-20s %9s %8s %5s %10s %7s %6s %9s %8s %10s %10s" % ("run", "cells", "h", "R/h", "mean dt", "steps", "ranks", "wall s", "CPU h",
                                                                "vol. end", "vol. max"))
    for r in runs:
        t = r["hist"]["t"]
        late = t > 0.3                  # after the start-up of Basilisk
        n = r["N"]**r["dims"]*2
        v = r["series"]["volErr"]
        print("%-20s %9d %8.5f %5.1f %10.3e %7d %6d %9.1f %8.2f %+10.1e %+10.1e" % (r["name"], n, 1/r["N"], 0.25*r["N"], np.diff(t[late]).mean(), r["steps"], r["ranks"],
              r["wall"], r["ranks"]*r["wall"]/3600, v[-1], v[np.argmax(np.abs(v))]))
    # the criterion of 2026-12-27 (STATUS 11.49 item 90): rise speed about 2 %, volume error at most 5 %
    for r in runs:
        if r["arm"] == "slls":
            e = [x["percent"] for x in rows if x["run"] == r["name"] and x["quantity"] == "rise"]
            print("%s: rise speed errors in %% %s, largest volume error %.1f %%" % (r["name"], " ".join("%+.1f" % x for x in e), 100*np.abs(r["series"]["volErr"]).max()))
    if a.orders:
        orders(runs, rows, ref)
    figure(a, pub, ref, runs)


def orders(runs, rows, ref):
    """ln(|e1|/|e2|)/ln(h1/h2) of the error against the reference; no order where the error changes its sign. The volume: exact reference 0."""
    print("observed order between two meshes (error against the reference)")
    for arm in dict.fromkeys(r["arm"] for r in runs):
        g = sorted((r for r in runs if r["arm"] == arm), key=lambda r: r["N"])
        lines = [("%s t %.1f" % (q, t), [next(x["error"]/(x["reference"] - 0.5*(q == "cy")) for x in rows
                                              if (x["run"], x["quantity"], x["t"]) == (r["name"], q, t)) for r in g])
                 for t in ref for q in ref[t] if q in ("rise", "cy", "sphericity")]
        lines += [("volume error, end", [r["series"]["volErr"][-1] for r in g]),
                  ("volume error, largest", [r["series"]["volErr"][np.argmax(np.abs(r["series"]["volErr"]))] for r in g])]
        for nm, e in lines:
            o = ["%5.2f" % (np.log(e[i]/e[i + 1])/np.log(g[i + 1]["N"]/g[i]["N"])) if e[i]*e[i + 1] > 0 else " sign" for i in range(len(g) - 1)]
            print("  %-5s %-22s" % (arm, nm) + " ".join("N=%d %+8.3f %%" % (r["N"], 100*x) for r, x in zip(g, e)) + "   order " + " ".join(o))


def gate5(ref, d):
    """Velocity and centroid from the step history, sphericity from area.dat (iso-surface 0.5, the definition of the published
    data: postProcessing/isoArea of run_published.sh) and the volume of the gas."""
    N = int(json.load(open(os.path.join(d, "run.json")))["N"])
    p = os.path.join(ref, "gamet/HysingBenchmark_Results/3D/C2RESULTS_interFlow", "%03dx%03dx%03d" % (N, 2*N, N))
    f = {q: table(os.path.join(p, f"bubble_{q}.dat")) for q in ("velocity", "centroid", "sphericity")}
    h = load(d)
    ar = table(glob.glob(os.path.join(d, "postProcessing/isoArea/*/*.dat"))[0])
    V = np.interp(ar[:, 0], h["series"]["t"], h["series"]["volume"])
    psi = np.pi**(1/3)*(6*V)**(2/3)/ar[:, 1]
    print("     t   velocity   published       %    centroid   published       %  sphericity   published       %")
    worst = [0, 0, 0]
    for t in (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5):
        a = np.interp(t, h["hist"]["t"], h["hist"]["rise"]), np.interp(t, h["hist"]["t"], h["hist"]["cy"]), np.interp(t, ar[:, 0], psi)
        b = [np.interp(t, x[:, 0], x[:, k]) for x, k in ((f["velocity"], 2), (f["centroid"], 2), (f["sphericity"], 1))]
        e = [100*(a[0]/b[0] - 1), 100*(a[1]/b[1] - 1), 100*(a[2]/b[2] - 1)]
        worst = [max(w, abs(x)) for w, x in zip(worst, e)]
        print("%6.2f" % t + "".join(" %10.5f %10.5f %8.3f " % (x, y, z) for x, y, z in zip(a, b, e)))
    print("gate G5:", "PASS" if worst[0] < 0.5 and worst[1] < 0.5 and worst[2] < 1 else "FAIL", "largest difference in %:", np.round(worst, 3))


def figure(a, pub, ref, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(2, 3, figsize=(14, 7.6))
    qs = ["rise", "cy", "sphericity", "dy", "dx", "volErr"]
    Nmax = max(r["N"] for r in runs)
    for p, q in zip(ax.flat, qs):
        for (nm, d), ls in zip(pub.items(), ((0, (1, 1.5)), (0, (6, 2, 1, 2)))):
            if q in d:
                p.plot(*d[q], color=INK, lw=1.3, ls=ls, label=nm if nm.startswith("inter") else nm + " (published)", zorder=1)
        for r in runs:
            s, h = r["series"], r["hist"]
            x, y = (h["t"], h[q]) if q in h else (s["t"], s[q])
            p.plot(x, y, color=COLOR[r["arm"]], lw=2 if r["N"] == Nmax else 1.4, ls="-" if r["N"] == Nmax else (0, (4, 2)),
                   label=f"{LABEL[r['arm']]}, N = {r['N']}" + (f" ({r['name']})" if sum((o["arm"], o["N"]) == (r["arm"], r["N"]) for o in runs) > 1 else ""), zorder=3)
        if a.case == "A" and q in TUREK[1.0]:
            p.plot(list(TUREK), [TUREK[t][q] for t in TUREK], "o", ms=8, mfc="white", mec=INK, mew=1.6, label="Turek et al. 2017, Table 2", zorder=4)
        p.set_title(NAMES[q], loc="left", fontsize=11)
        p.set_xlabel("t")
        p.grid(color=GRID, lw=0.7)
        p.set_axisbelow(True)
        p.margins(x=0.01)
    hd, lb = [], []
    for p in ax.flat:
        for h, l in zip(*p.get_legend_handles_labels()):
            if l not in lb:
                hd.append(h)
                lb.append(l)
    fig.suptitle(a.title or {"A": "Rising bubble, case A: Eo = 10, density ratio 10, no-slip walls",
                             "B": "Rising bubble, case B: Eo = 125, density ratio 1000, slip side walls"}[a.case], x=0.01, ha="left", fontsize=13)
    fig.legend(hd, lb, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.035*(1 + (len(lb) + 2)//3), 1, 0.98))
    fig.savefig(a.out + "_curves.png", dpi=130)


if __name__ == "__main__":
    main()
