#!/usr/bin/env python3
"""Tables of the adaptive-mesh part of the sl-amr pre-print (version 2).

    make_sl_amr_v2_tables.py <root> <out dir>

<root> holds the build trees with their studies (<root>/<tree>/studies/slAmr/<study>/<case>). The
script reads the solver CSVs and logs and writes <out>/<name>.csv and <out>/<name>.tex (booktabs
bodies, copied into ms.tex by docs/sl-amr/sl-amr-article/sync_tables.py):

  amr_translation   the oscillating translation (refinement and coarsening without strain):
                    the unit-cube fit with the band interfaceStencil and the wall treatment with
                    the wall zone, coarsening on and off, one and two levels
  amr_deformation   the deformation flow on adapted meshes against the uniform mesh, at T/2 (exact
                    reference) and at T
  amr_balance       load balancing: largest relative change of the metrics, speed-up

Every value comes from a file of a study; the study and the case are written into the CSV.
"""
import csv
import glob
import json
import math
import os
import re
import sys

ROOT, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)


def case_dirs(tree, study):
    return sorted(glob.glob(os.path.join(ROOT, tree, "studies", "slAmr", study, "*_0*")))


def params(c):
    return json.load(open(os.path.join(c, "case_params.json")))["tokens"]


def rows(c, solver):
    f = os.path.join(c, solver + ".csv")
    with open(f) as fh:
        r = list(csv.DictReader(fh))
    for x in r:
        for k in list(x):
            try:
                x[k] = float(x[k])
            except (TypeError, ValueError):
                pass
    return r


def near(r, t):
    return min(r, key=lambda x: abs(x["TIME"] - t))


def log_of(c, solver):
    return os.path.join(c, "log." + solver)


def mean_cells(c, solver):
    """The mean cell count over the mesh changes in the time loop; a mesh that does not change
    after the initial adaptation has the count of the initial adaptation."""
    n, init = [], None
    for line in open(log_of(c, solver), errors="replace"):
        m = re.match(r"Mesh changed: (\d+) cells", line)
        if m:
            n.append(int(m.group(1)))
        m = re.match(r"Initial adaptation: \d+ mesh update\(s\), (\d+) cells", line)
        if m:
            init = int(m.group(1))
    if n:
        return sum(n)/len(n)
    return float(init) if init else float("nan")


def ncells_static(c):
    p = params(c)
    n = int(p["N_CELLS"])
    return n**3 * (2 if p.get("DOMAIN_LENGTH_X") else 1)


def wall_clock(c, solver):
    t = float("nan")
    for line in open(log_of(c, solver), errors="replace"):
        m = re.match(r"ExecutionTime = ([\d.]+) s\s+ClockTime = ([\d.]+) s", line)
        if m:
            t = float(m.group(2))
    return t


def sci(v, d=2):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "--"
    if v == 0:
        return "$0$"
    m, e = ("%.*e" % (d, v)).split("e")
    return "$%s\\times10^{%d}$" % (m, int(e))


def write(name, header, data, tex_head, tex_rows):
    with open(os.path.join(OUT, name + ".csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(data)
    with open(os.path.join(OUT, name + ".tex"), "w") as f:
        f.write(tex_head + "\n" + "\n".join(tex_rows) + "\n\\bottomrule\n\\end{tabular}")
    print("written", name, len(data), "rows")


# ------------------------------------------------------------------ amr_translation
K = "leiaSemiLagrangeLevelSetFoam"
T = 1.9
sets = [("unit-cube fit", "amrDiagOscTranslationTwoLevel3D", "leia-amr-sg"),
        ("unit-cube fit", "amrDiagOscTranslationOneLevel3D", "leia-amr-sg"),
        ("wall treatment", "amrDiagOscTranslationWallTensor3D", "leia-amr-sg")]
acc = {}
for cfg, st, tree in sets:
    for c in case_dirs(tree, st):
        p = params(c)
        lev = int(p.get("AMR_MAX_LEVEL", 2)) if "OneLevel" not in st else 1
        nf = int(p["N_CELLS"])*2**lev
        coars = p.get("AMR_UNREFINE", "true")
        prof = p["PROFILE"]
        r = rows(c, K)
        key = (cfg, nf, lev, coars)
        a = acc.setdefault(key, {"study": st})
        if prof == "quadraticSphere":
            a["epsi_q"] = max(x["L_INF_E_PSI"] for x in r)
            a["shapeT_q"] = r[-1]["E_GEOM_ALPHA_REL"]
        else:
            a["shapeH_d"] = near(r, T/2)["E_GEOM_ALPHA_REL"]
            a["tH"] = near(r, T/2)["TIME"]
            a["shapeT_d"] = r[-1]["E_GEOM_ALPHA_REL"]
            a["volT_d"] = abs(r[-1]["E_VOL_ALPHA_REL"])
            a["cells"] = mean_cells(c, K)
hdr = ["configuration", "finest_N", "levels", "coarsening", "epsi_max_quadratic", "shape_T_quadratic",
       "t_half", "shape_half_distance", "shape_T_distance", "volume_T_distance", "mean_cells", "study"]
data, tex = [], []
order = sorted(acc, key=lambda k: (k[0] != "unit-cube fit", k[1], -k[2], k[3] != "true"))
for k in order:
    a = acc[k]
    data.append([k[0], k[1], k[2], k[3], a.get("epsi_q"), a.get("shapeT_q"), a.get("tH"), a.get("shapeH_d"),
                 a.get("shapeT_d"), a.get("volT_d"), a.get("cells"), a["study"]])
    tex.append("%s & $%d$ & $%d$ & %s & %s & %s & %s & %s & %s & $%.2f$ \\\\" % (
        k[0], k[1], k[2], "yes" if k[3] == "true" else "no", sci(a.get("epsi_q")), sci(a.get("shapeT_q")),
        sci(a.get("shapeH_d")), sci(a.get("shapeT_d")), sci(a.get("volT_d")), a.get("cells", float("nan"))/1e6))
head = ("\\begin{tabular}{lrrlrrrrrr}\n\\toprule\n"
        " & & & & \\multicolumn{2}{c}{quadratic $\\ls$} & \\multicolumn{3}{c}{signed distance} & \\\\\n"
        "\\cmidrule(lr){5-6}\\cmidrule(lr){7-9}\n"
        "configuration & $N_f$ & levels & coarsening & $e_{\\ls}^{\\max}$ & $\\Eg(T)$ & $\\Eg(T/2)$ & $\\Eg(T)$ & $\\Ev(T)$ & cells \\\\\n"
        " & & & & & & & & & ($10^6$) \\\\\n\\midrule")
write("amr_translation", hdr, data, head, tex)

# ------------------------------------------------------------------ amr_deformation
# uniform: T from the static ladders (reference none, valid at T of a returning flow), T/2 from the
# runs with the exact reference (exactDeformation3D, N = 64 and 128).
def uniform_value(N, when):
    if when == "T":
        for st, tree in (("paperDeformationUnitCube3D", "leia-amr-d"), ("paperDeformationUnitCubeN256", "leia-amr-d")):
            for c in case_dirs(tree, st):
                p = params(c)
                if int(p["N_CELLS"]) == N and p["PROFILE"] == "quadraticSphere":
                    return rows(c, K)[-1]["E_GEOM_ALPHA_REL"], st
    else:
        for c in case_dirs("leia-amr-e", "exactDeformation3D"):
            p = params(c)
            if int(p["N_CELLS"]) == N and p["PROFILE"] == "quadraticSphere" and p.get("SL_RESCALE_EVENTS", "0") in ("0",) \
                    and p.get("SL_SCHEME", "pointValue") == "pointValue":
                return near(rows(c, K), 1.5)["E_GEOM_ALPHA_REL"], "exactDeformation3D"
    return float("nan"), ""


arms = [("two levels, coarsening", [("amrDeformationGuard5B16B32", "leia-amr-x"), ("amrDeformationGuard5B64", "leia-amr-x")], 2, "true"),
        ("two levels, no coarsening", [("amrDeformationNoUnrefineB16B32", "leia-amr-x"), ("amrDeformationNoUnrefineB64", "leia-amr-x")], 2, "false"),
        ("one level, coarsening", [("amrDeformationOneLevelB64", "leia-amr-ff"), ("amrDeformationOneLevelB128", "leia-amr-x")], 1, "true")]
hdr = ["mesh", "finest_N", "shape_half", "shape_half_over_uniform", "shape_T", "shape_T_over_uniform", "mean_cells_fraction", "study"]
data, tex = [], []
for N in (64, 128, 256):
    uh, sh = uniform_value(N, "H")
    ut, st_ = uniform_value(N, "T")
    data.append(["uniform", N, uh, 1.0, ut, 1.0, 1.0, "%s; %s" % (sh, st_)])
    tex.append("uniform & $%d$ & %s & & %s & & $1$ \\\\" % (N, sci(uh), sci(ut)))
    for name, studies, lev, coars in arms:
        for st, tree in studies:
            for c in case_dirs(tree, st):
                p = params(c)
                if p.get("AMR_UNREFINE", "true") != coars:
                    continue
                nf = int(p["N_CELLS"])*2**lev
                if nf != N:
                    continue
                r = rows(c, K)
                h = near(r, 1.5)["E_GEOM_ALPHA_REL"]
                t = r[-1]["E_GEOM_ALPHA_REL"]
                fr = mean_cells(c, K)/N**3
                data.append([name, N, h, h/uh if uh == uh else None, t, t/ut, fr, st])
                tex.append("%s & $%d$ & %s & $%.3f$ & %s & $%.3f$ & $%.2f$ \\\\" % (
                    name, N, sci(h), h/uh if uh == uh else float("nan"), sci(t), t/ut, fr))
    if N != 256:
        tex.append("\\midrule")
head = ("\\begin{tabular}{lrrrrrr}\n\\toprule\n"
        "mesh & $N_f$ & $\\Eg(T/2)$ & ratio & $\\Eg(T)$ & ratio & cells \\\\\n"
        " & & & & & & (uniform $=1$) \\\\\n\\midrule")
write("amr_deformation", hdr, data, head, tex)

# ------------------------------------------------------------------ amr_balance
# make_balance_table.py writes, per study, the redistributions, the wall clock and the relative
# differences of the metrics at T between balance yes and no (imbalance 0.2).
import subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
bal = [("deformation flow (kinematic)", "amrBalanceDeformation3D", "kinematic", 32*4, 16),
       ("stationary droplet", "amrBalanceStationary3D", "stationary", 60, 16),
       ("oscillating droplet", "amrBalanceOscillating3D", "oscillating", 60, 16),
       ("translating droplet", "amrBalanceTranslating3D", "translating", 60, 16),
       ("translating droplet", "amrBalanceTranslatingN104np48", "translating", 104, 48)]
hdr = ["case", "finest_N", "ranks", "redistributions", "largest_rel_change", "wall_no", "wall_yes", "speedup", "study"]
data, tex = [], []
for name, st, flow, nf, ranks in bal:
    sd = os.path.join(ROOT, "leia-amr-x", "studies", "slAmr", st)
    outp = os.path.join(OUT, "balance_" + st)
    subprocess.run([sys.executable, os.path.join(HERE, "make_balance_table.py"), sd, "--flow", flow, "--out", outp],
                   capture_output=True, text=True)
    rr = list(csv.DictReader(open(outp + ".csv")))
    yes = [r for r in rr if r.get("balance") == "yes" and r.get("imbalance") == "0.2" and r.get("wallClock")]
    no = [r for r in rr if r.get("balance") == "no" and r.get("imbalance") == "0.2" and r.get("wallClock")]
    worst = 0.0
    for r in rr:
        if r.get("balance") == "yes" and r.get("imbalance") == "0.2" and r.get("metric") \
                and r["metric"] not in ("pressureJumpError", "volumeError", "volumeErrorHalf", "volumeT", "volumeHalf"):
            worst = max(worst, float(r["relDiff"]))
    wy, wn = float(yes[0]["wallClock"]), float(no[0]["wallClock"])
    nred = yes[0]["redistributions"]
    data.append([name, nf, ranks, nred, worst, wn, wy, wn/wy, st])
    tex.append("%s & $%d$ & $%d$ & $%s$ & %s & $%.0f$ & $%.0f$ & $%.2f$ \\\\" % (name, nf, ranks, nred, sci(worst, 1), wn, wy, wn/wy))
head = ("\\begin{tabular}{lrrrrrrr}\n\\toprule\n"
        "case & $N_f$ & ranks & redistributions & largest change & \\multicolumn{2}{c}{wall clock (s)} & speed-up \\\\\n"
        "\\cmidrule(lr){6-7}\n & & & & (relative) & without & with & \\\\\n\\midrule")
write("amr_balance", hdr, data, head, tex)


# ------------------------------------------------------------------ amr_droplets
# The stationary and the oscillating droplet of the 3D method gate, adapted (guard 5) against
# uniform, N = 60, 80, 104 at the finest level. N = 60 adapted: the case (balance yes, 0.2) of
# the load-balancing study (the same rendered tokens as the ladder, config RESULT blocks).
sys.path.insert(0, HERE)
import yaml  # noqa: E402
import make_gate_summary as G  # noqa: E402
import make_amr_ladder_table as L  # noqa: E402
TP = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
gate = yaml.safe_load(open(os.path.join(G.REPO, "config", "gates", "methodGate3D.yaml")))


def drop_vec(c, flow):
    arm = dict(gate["arms"][flow]); arm["_name"] = flow
    v = G.case_vector(c, arm, gate, {"tokens": {}}, TP)
    v["cells"] = mean_cells(c, TP)/int(params(c)["N_CELLS"])**3 if os.path.exists(log_of(c, TP)) else float("nan")
    return v


def completed(c, solver):
    f = log_of(c, solver)
    return os.path.exists(f) and any(line.strip() == "End" for line in open(f, errors="replace"))


def pick(tree, study, N, balance=None):
    for c in case_dirs(tree, study):
        if "VOID" in os.path.basename(c) or not completed(c, TP):
            continue
        p = params(c)
        if int(p["N_CELLS"]) != N:
            continue
        if balance and (p.get("AMR_BALANCE"), p.get("AMR_ALLOWABLE_IMBALANCE")) != balance:
            continue
        return c
    return None


D = {"stationary": (["shapeError", "volumeError", "l2MagUPrime", "pressureJumpError", "curvatureError"],
                    "amrLadderStationaryUniform3D", [], "amrLadderStationaryGuard5Amr3D", "amrBalanceStationary3D"),
     "oscillating": (["periodVsLamb", "oscDampingRate", "volumeError", "oscL2MagU"],
                     "amrLadderOscillatingUniform3D", ["amrLadderOscillatingUniformLow3D"],
                     "amrLadderOscillatingGuard5Amr3D", "amrBalanceOscillating3D")}
hdr = ["flow", "N", "arm", "metric", "value", "ratio_to_uniform", "cells_fraction", "case"]
HEADS = {
    "stationary": " & & $E_R$ & $\\Ev$ & $\\|\\v\\|_{L_2}$ (\\si{m/s}) & $E_{\\Delta p}$ & $E_{\\kappa,\\mathrm{b}}$ \\\\",
    "oscillating": " & & $T_2/T_L - 1$ & $\\lambda$ (\\si{1/s}) & $\\Ev$ & $\\|\\v\\|_{L_2}$ (\\si{m/s}) \\\\",
}
for flow, (mets, uni, uni2, amr, bal) in D.items():
    data, tex = [], []
    U, A = {}, {}
    for N in (60, 80, 104):
        cu = pick("leia-amr-t", uni, N) or next((pick("leia-amr-t", s2, N) for s2 in uni2 if pick("leia-amr-t", s2, N)), None)
        ca = pick("leia-amr-x", bal, N, ("yes", "0.2")) if N == 60 else pick("leia-amr-x", amr, N)
        U[N], A[N] = drop_vec(cu, flow), drop_vec(ca, flow)
        for m in mets:
            u, a = L.num(U[N].get(m)), L.num(A[N].get(m))
            data.append([flow, N, "uniform", m, u, 1.0, 1.0, os.path.relpath(cu, ROOT)])
            data.append([flow, N, "adapted", m, a, a/u if u else None, A[N]["cells"], os.path.relpath(ca, ROOT)])
    hs = {N: 0.006/N for N in (60, 80, 104)}
    for arm, V in (("uniform", U), ("adapted / uniform", A)):
        for N in (60, 80, 104):
            vals = []
            for m in mets:
                v = L.num(V[N].get(m))
                if arm != "uniform":
                    u = L.num(U[N].get(m))
                    vals.append("$%.4f$" % (v/u) if (u and v is not None) else "--")
                elif m == "oscDampingRate":
                    vals.append("$%.1f$" % v)
                elif m == "periodVsLamb":
                    vals.append("$%.4f$" % v)
                else:
                    vals.append(sci(v))
            cells = "" if arm == "uniform" else " ($%.2f$)" % V[N]["cells"]
            tex.append("%s & $%d$%s & %s \\\\" % (arm if N == 60 else "", N, cells, " & ".join(vals)))
        if flow == "stationary" and arm == "uniform":
            o = []
            for m in mets:
                od = L.lsq_order([dict(h=hs[N], **{m: V[N].get(m)}) for N in (60, 80, 104)], m)
                o.append("$%.2f$" % od if od is not None else "--")
                data.append([flow, "order", arm, m, od, None, None, ""])
            tex.append(" & order & %s \\\\" % " & ".join(o))
        if arm == "uniform":
            tex.append("\\midrule")
    head = ("\\begin{tabular}{ll" + "r"*len(mets) + "}\n\\toprule\n"
            "mesh & $N_f$ (cells) " + HEADS[flow][3:] + "\n\\midrule")
    write("amr_droplet_" + flow, hdr, data, head, tex)
