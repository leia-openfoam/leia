#!/usr/bin/env python3
"""Every table of the pre-print, version 3 (2026-12-15): one method for every verification
case, the quadratic level set (workflow/scripts/make_sl_amr_v3_configs.py).

    make_sl_amr_v3_tables.py <studies dir> <out dir> [--curvature cell|face]

<studies dir> holds the study folders <study>/<case>_0000k/ (on the FE host a folder of
symbolic links to the qv* studies of the tree leia-amr-qv and to the three earlier studies
named below). The script writes <out>/<name>.csv (the numbers, full precision, with study
and case) and <out>/<name>.tex (a booktabs tabular, copied into ms.tex by sync_tables.py):

  translation_exact   qvTranslationExactSerial, qvTranslationExactNp4
  rotation            qvRotationDt (with the two earlier arms that are NOT the method:
                      wallTensorRotationDt3D, the Gauss gradient in the departure point, and
                      quadSphereRotationUniformDt3D, the standard boundary data) and the
                      ladder qvRotationN72, N102, N144
  kinematic_ladders   qvShear (+ exactShearWallN256, see SHEAR_N256), qvDeformation,
                      qvDeformationN256: shape error at T/2 and T, volume error at T
  static_geometry     qvCurvatureSphere, qvCurvatureEllipsoid: the curvature of the method
                      and the volume fraction
  amr_translation     qvAmrTranslation, qvAmrTranslationNoCoarsening
  amr_deformation     qvAmrDeformation{B16B32,B64}, qvAmrDeformationNoCoarseningB16B32
                      against the uniform ladder
  droplet_decision    qvDrop*N80{Cell,Face} and the signed-distance reference dropDec*AmrWall
  droplets            the droplet ladders qvDrop{Stat,Osc,Trans}{Amr,Uni}N* of the adopted
                      curvature

SHEAR_N256: the rung N = 256 of the shear flow is the run exactShearWallN256 (2026-12-01,
cubicLatticeWallTensor). The shear case fixes psi on every inflow face, where the class of the
method (cubicLatticeWallTensorKeptInflow) runs the code of cubicLatticeWallTensor; the table
uses that run only if qvShear is bit-identical to exactShearWall3D on N = 32, 64, 128
(compared here, column by column, timing columns excluded), and says so in the CSV.

Orders: p = ln(e1/e2)/ln(h1/h2) for L1 and L2 quantities only, never for a maximum.
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_sl_amr_tables as m1  # noqa: E402

K = "leiaSemiLagrangeLevelSetFoam"
TP = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
ME = "workflow/scripts/make_sl_amr_v3_tables.py"
m1.ME = ME
CURV_ROW = {"cell": "solverCellFootEvalFace", "face": "solverFootEvalFace"}
SKIP = {"ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME"}
FLOOR = 1e-7   # a droplet metric below this value is at round-off: no ratio, no order


def note(msg):
    print(f"[v3 tables] {msg}")


def cases(sd, study):
    return [c for c in m1.study_cases(sd, study) if "VOID" not in os.path.basename(c)]


def tok(c):
    return m1.load_params(c)[0]


def meta(c):
    return m1.load_params(c)[1]


def rows(c, name):
    return m1.read_csv(os.path.join(c, name))


def f(x):
    return m1._f(x)


def completed(c, solver):
    log = os.path.join(c, "log." + solver)
    return os.path.isfile(log) and any(l.strip() == "End" for l in open(log, errors="replace"))


def near(rr, t, col="TIME"):
    good = [r for r in rr if f(r.get(col)) is not None]
    return min(good, key=lambda r: abs(f(r[col]) - t)) if good else None


def mean_cells(c, solver):
    n, init = [], None
    log = os.path.join(c, "log." + solver)
    if not os.path.isfile(log):
        return None
    for line in open(log, errors="replace"):
        m = re.match(r"Mesh changed: (\d+) cells", line)
        if m:
            n.append(int(m.group(1)))
        m = re.match(r"Initial adaptation: \d+ mesh update\(s\), (\d+) cells", line)
        if m:
            init = int(m.group(1))
    if n:
        return sum(n) / len(n)
    return float(init) if init else None


def wall_clock(c, solver):
    t = None
    log = os.path.join(c, "log." + solver)
    if not os.path.isfile(log):
        return None
    for line in open(log, errors="replace"):
        m = re.match(r"ExecutionTime = ([\d.]+) s\s+ClockTime = ([\d.]+) s", line)
        if m:
            t = float(m.group(2))
    return t


def num(x, d=2):
    return m1.tex_num(x, d)


def ordr(p):
    return m1.tex_order(p)


def ratio(a, b, d=3):
    return f"${a / b:.{d}f}$" if a is not None and b else m1.EMDASH


def write(out, name, header, recs, colspec, head_rows, body, prov, cmid=None):
    m1.write_csv(os.path.join(out, name + ".csv"), header, recs)
    m1.write_tex(os.path.join(out, name + ".tex"), colspec, head_rows, body, prov, cmidrules=cmid)


# --------------------------------------------------------------------- kinematic
def table_translation_exact(sd, out):
    """psiError.csv at T: E_ALL_L1, E_ALL_L2 over all cells (in units of h); no maximum."""
    recs = []
    for st, ranks in (("qvTranslationExactSerial", 1), ("qvTranslationExactNp4", 4)):
        for c in cases(sd, st):
            r = m1.last_row(rows(c, m1.PSI_CSV), "E_ALL_L1")
            if r is None:
                continue
            recs.append({"study": st, "case": os.path.basename(c), "N": m1.n_cells(tok(c)),
                         "ranks": ranks, "TIME": f(r.get("TIME")), "E_ALL_L1": f(r.get("E_ALL_L1")),
                         "E_ALL_L2": f(r.get("E_ALL_L2")), "E_WALL_L1": f(r.get("E_WALL_L1")),
                         "E_WALL_L2": f(r.get("E_WALL_L2"))})
    if not recs:
        return False
    recs.sort(key=lambda r: (r["N"], r["ranks"]))
    keys = ("E_ALL_L1", "E_ALL_L2", "E_WALL_L1", "E_WALL_L2")
    body = []
    for n in sorted({r["N"] for r in recs}):
        sel = [r for r in recs if r["N"] == n]
        same = all(num(sel[0][k]) == num(x[k]) for x in sel for k in keys)
        groups = [sel] if same else [[x] for x in sel]
        for g in groups:
            ranks = " and ".join(str(x["ranks"]) for x in g)
            body.append([f"${n}$", ranks] + [num(g[0][k]) for k in keys])
    write(out, "translation_exact", list(recs[0].keys()), recs, "rrcccc",
          [["$N$", "processes", r"$E_{\ls}^{L_1}(C)$", r"$E_{\ls}^{L_2}(C)$",
            r"$E_{\ls}^{L_1}(\mathcal{W})$", r"$E_{\ls}^{L_2}(\mathcal{W})$"]], body,
          f"Studies qvTranslationExactSerial, qvTranslationExactNp4; file {m1.PSI_CSV} at T.")
    return True


def table_rotation(sd, out):
    # The time-step study of the method is wallTensorRotationCellGradDt3D (cubicLatticeWallTensor,
    # FE host, 2026-11-30): qvRotationDtIdentity (cubicLatticeWallTensorKeptInflow, Lichtenberg)
    # gives the psi errors of its coarsest step to 11-12 significant digits (STATUS 11.49).
    m1.ROT_DT_STUDY = "wallTensorRotationCellGradDt3D"
    m1.ROT_DT_BLOCKS = (
        ("wallTensorRotationCellGradDt3D", "the method"),
        ("wallTensorRotationDt3D", "Gauss gradient in the departure point"),
        ("quadSphereRotationUniformDt3D", "standard boundary data, Gauss gradient"),
    )
    m1.ROT_LADDER = ("qvRotationN72", "qvRotationN102", "qvRotationN144")
    a = m1.table_rotation_dt(sd, out)
    b = m1.table_rotation_ladder(sd, out)
    return a and b


def identical_csv(a, b):
    """True if the two solver CSVs agree in every column except the timing columns and the
    maximum-norm columns (L_INF_*, which no table uses; on qvShear N = 64 one report row of
    L_INF_E_PSI differs by 6e-12 relative from exactShearWall3D, every other column is equal)."""
    ra, rb = rows(a, K + ".csv"), rows(b, K + ".csv")
    if not ra or len(ra) != len(rb):
        return False
    for x, y in zip(ra, rb):
        for k in x:
            if k in SKIP or k.startswith("L_INF"):
                continue
            if x.get(k) != y.get(k):
                return False
    return True


def table_kinematic_ladders(sd, out):
    recs, body, used = [], [], []
    shear_identity = None
    pairs = []
    for c in cases(sd, "qvShear"):
        n = m1.n_cells(tok(c))
        old = [o for o in cases(sd, "exactShearWall3D")
               if m1.n_cells(tok(o)) == n and tok(o).get("PROFILE") == "quadraticSphere"]
        if old:
            pairs.append((n, identical_csv(c, old[0])))
    if pairs:
        shear_identity = all(p[1] for p in pairs) and len(pairs) >= 3
        note(f"qvShear against exactShearWall3D: {pairs} -> identity {shear_identity}")
    flows = (("shear flow", ["qvShear"] + (["exactShearWallN256"] if shear_identity else [])),
             ("deformation flow", ["qvDeformation", "qvDeformationN256"]))
    for flow, studies in flows:
        by = {}
        for st in studies:
            for c in cases(sd, st):
                t = tok(c)
                if t.get("PROFILE") != "quadraticSphere":
                    continue
                n = m1.n_cells(t)
                if n in by or not completed(c, K):
                    continue
                hf = m1._half_and_final(c)
                fe = m1._final_errors(c)
                if not hf or not fe:
                    continue
                by[n] = {"study": st, "case": os.path.basename(c), "half": hf["E_HALF"],
                         "final": hf["E_FINAL"], "vol": fe["E_VOL_ALPHA_REL"], "t_half": hf["T_HALF"]}
                used.append(st)
        if not by:
            continue
        body.append(m1.block_header(7, flow))
        prev = None
        for n in sorted(by):
            r = by[n]
            o = {}
            for k in ("half", "final", "vol"):
                o[k] = m1.order(prev[k], r[k], 1.0 / prev["N"], 1.0 / n) if prev else None
            body.append([f"${n}$", num(r["half"]), ordr(o["half"]), num(r["final"]),
                         ordr(o["final"]), num(r["vol"]), ordr(o["vol"])])
            recs.append(dict(flow=flow, N=n, **r, O_half=o["half"], O_final=o["final"], O_vol=o["vol"],
                             shear_N256_by_identity=shear_identity if flow == "shear flow" else ""))
            prev = dict(r, N=n)
    if not recs:
        return False
    write(out, "kinematic_ladders",
          ["flow", "N", "study", "case", "t_half", "half", "O_half", "final", "O_final", "vol", "O_vol",
           "shear_N256_by_identity"], recs, "rrrrrrr",
          [["$N$", r"$\Eg(T/2)$", r"$\mathcal{O}$", r"$\Eg(T)$", r"$\mathcal{O}$", r"$\Ev(T)$",
            r"$\mathcal{O}$"]], body,
          f"Studies: {', '.join(sorted(set(used)))}; file {K}.csv; shear N = 256 by identity: "
          f"{shear_identity}.")
    return True


def table_static_geometry(sd, out, curv, studies=("qvCurvatureSphere", "qvCurvatureEllipsoid")):
    model = CURV_ROW[curv]
    recs = []
    for shape, st in zip(("sphere", "ellipsoid"), studies):
        for c in cases(sd, st):
            t = tok(c)
            n = m1.n_cells(t)
            hit = [r for r in rows(c, m1.CURV_CSV) if r.get("MODEL") == model
                   and f(r.get("FOOT_POINT")) is not None and int(f(r["FOOT_POINT"])) == 0]
            init = m1.last_row(rows(c, m1.INIT_CSV), "VOL_ALPHA_0")
            rec = {"shape": shape, "study": st, "case": os.path.basename(c), "N": n,
                   "h": 1.0 / n, "model": model}
            if hit:
                r = hit[-1]
                kref = f(r.get("KAPPA_EXACT"))
                rec.update(E_L1=f(r.get("E_L1")), E_L2=f(r.get("E_L2")), KAPPA_EXACT=kref,
                           N_FOOT_FAIL=f(r.get("N_FOOT_FAIL")))
                rec["E_L1_REL"] = rec["E_L1"] / kref if kref else None
                rec["E_L2_REL"] = rec["E_L2"] / kref if kref else None
                if f(r.get("DELTA_X")):
                    rec["h"] = f(r.get("DELTA_X"))
            if init is not None:
                rec2 = {"_case": c, "_tok": t}
                ve, src = (m1._sphere_volume(rec2, None) if shape == "sphere"
                           else m1._ellipsoid_volume(rec2, None))
                v0 = f(init["VOL_ALPHA_0"])
                rec.update(VOL=v0, VOL_EXACT=ve, E_VOL=abs(v0 - ve) / ve, VOL_SOURCE=src)
            recs.append(rec)
    if not recs:
        return False
    for shape in ("sphere", "ellipsoid"):
        sel = sorted([r for r in recs if r["shape"] == shape], key=lambda r: r["N"])
        for i, r in enumerate(sel):
            r["O_E_VOL"] = (m1.order(sel[i - 1].get("E_VOL"), r.get("E_VOL"), sel[i - 1]["h"], r["h"])
                            if i else None)
    by = {(r["shape"], r["N"]): r for r in recs}
    body = []
    for n in sorted({r["N"] for r in recs}):
        s, e = by.get(("sphere", n), {}), by.get(("ellipsoid", n), {})
        body.append([f"${n}$", num(s.get("E_L1_REL")), num(s.get("E_L2_REL")), num(e.get("E_L1_REL")),
                     num(e.get("E_L2_REL")), num(s.get("E_VOL")), ordr(s.get("O_E_VOL")),
                     num(e.get("E_VOL")), ordr(e.get("O_E_VOL"))])
    write(out, "static_geometry",
          ["shape", "study", "case", "N", "h", "model", "KAPPA_EXACT", "E_L1", "E_L2", "E_L1_REL",
           "E_L2_REL", "N_FOOT_FAIL", "VOL", "VOL_EXACT", "E_VOL", "O_E_VOL", "VOL_SOURCE"],
          recs, "rcccccccc",
          [["", r"\multicolumn{4}{c}{curvature, relative}", r"\multicolumn{4}{c}{volume}"],
           ["", r"\multicolumn{2}{c}{sphere}", r"\multicolumn{2}{c}{ellipsoid}",
            r"\multicolumn{2}{c}{sphere}", r"\multicolumn{2}{c}{ellipsoid}"],
           ["$N$", r"$E_\kappa^{L_1}$", r"$E_\kappa^{L_2}$", r"$E_\kappa^{L_1}$", r"$E_\kappa^{L_2}$",
            r"$\Ev$", r"$\mathcal{O}$", r"$\Ev$", r"$\mathcal{O}$"]], body,
          f"Studies {', '.join(studies)}; rows {model}/0 of {m1.CURV_CSV}, "
          f"relative to KAPPA_EXACT; volume from {m1.INIT_CSV}.",
          cmid=r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    return True


# --------------------------------------------------------------------- adapted meshes
def table_amr_translation(sd, out):
    recs, body = [], []
    for st, coars in (("qvAmrTranslationUniform", "uniform"), ("qvAmrTranslation", "yes"),
                      ("qvAmrTranslationNoCoarsening", "no")):
        for c in cases(sd, st):
            t = tok(c)
            if not completed(c, K):
                continue
            rr = rows(c, K + ".csv")
            nf = (m1.n_cells(t) if coars == "uniform"
                  else m1.n_cells(t) * 2 ** int(t.get("AMR_MAX_LEVEL", 2)))
            hf = m1._half_and_final(c)
            last = m1.last_row(rr, "E_GEOM_ALPHA_REL")
            cells = mean_cells(c, K)
            recs.append({"study": st, "case": os.path.basename(c), "N_f": nf, "coarsening": coars,
                         "shape_half": hf["E_HALF"] if hf else None, "shape_T": f(last["E_GEOM_ALPHA_REL"]),
                         "vol_T": abs(f(last["E_VOL_ALPHA_REL"])), "mean_cells": cells,
                         "cells_fraction": cells / (2 * nf ** 3) if cells else None,
                         "wall_clock": wall_clock(c, K)})
    if not recs:
        return False
    recs.sort(key=lambda r: (r["N_f"], {"uniform": 0, "yes": 1, "no": 2}[r["coarsening"]]))
    for r in recs:
        if r["coarsening"] == "uniform":
            r["cells_fraction"] = 1.0
        label = {"uniform": "uniform", "yes": "adapted, coarsening", "no": "adapted, no coarsening"}[r["coarsening"]]
        body.append([f"${r['N_f']}$", label, num(r["shape_half"]), num(r["shape_T"]),
                     num(r["vol_T"]), f"${r['cells_fraction']:.2f}$" if r["cells_fraction"] else m1.EMDASH])
    write(out, "amr_translation", list(recs[0].keys()), recs, "rlrrrr",
          [["$N_f$", "mesh", r"$\Eg(T/2)$", r"$\Eg(T)$", r"$\Ev(T)$", "cells"],
           ["", "", "", "", "", "(uniform $=1$)"]], body,
          "Studies qvAmrTranslationUniform, qvAmrTranslation, qvAmrTranslationNoCoarsening; shape error against the "
          "translated initial function; cells = mean over the mesh changes / (2 N_f^3).")
    return True


def table_amr_deformation(sd, out):
    uni = {}
    for st in ("qvDeformation", "qvDeformationN256"):
        for c in cases(sd, st):
            if not completed(c, K):
                continue
            n = m1.n_cells(tok(c))
            hf = m1._half_and_final(c)
            if hf and n not in uni:
                uni[n] = (hf["E_HALF"], hf["E_FINAL"], st, wall_clock(c, K))
    recs, body = [], []
    arms = (("coarsening", ("qvAmrDeformationB16B32", "qvAmrDeformationB64")),
            ("no coarsening", ("qvAmrDeformationNoCoarseningB16B32",)))
    for nf in (64, 128, 256):
        if nf not in uni:
            continue
        uh, ut, ust, uwc = uni[nf]
        rows_nf = [["uniform", f"${nf}$", num(uh), "", num(ut), "", "$1$"]]
        recs.append({"mesh": "uniform", "N_f": nf, "half": uh, "half_ratio": 1.0, "final": ut,
                     "final_ratio": 1.0, "cells_fraction": 1.0, "study": ust, "wall_clock": uwc})
        for name, studies in arms:
            for st in studies:
                for c in cases(sd, st):
                    t = tok(c)
                    if m1.n_cells(t) * 4 != nf or not completed(c, K):
                        continue
                    hf = m1._half_and_final(c)
                    fr = (mean_cells(c, K) or float("nan")) / nf ** 3
                    recs.append({"mesh": name, "N_f": nf, "half": hf["E_HALF"],
                                 "half_ratio": hf["E_HALF"] / uh if uh else None,
                                 "final": hf["E_FINAL"], "final_ratio": hf["E_FINAL"] / ut if ut else None,
                                 "cells_fraction": fr, "study": st, "wall_clock": wall_clock(c, K)})
                    rows_nf.append([f"adapted, {name}", f"${nf}$", num(hf["E_HALF"]), ratio(hf["E_HALF"], uh),
                                    num(hf["E_FINAL"]), ratio(hf["E_FINAL"], ut), f"${fr:.2f}$"])
        if len(rows_nf) > 1:
            if body:
                body.append("\\midrule")
            body += rows_nf
    if not recs:
        return False
    write(out, "amr_deformation", list(recs[0].keys()), recs, "lrrrrrr",
          [["mesh", "$N_f$", r"$\Eg(T/2)$", "ratio", r"$\Eg(T)$", "ratio", "cells"],
           ["", "", "", "", "", "", "(uniform $=1$)"]], body,
          "Studies qvDeformation, qvDeformationN256, qvAmrDeformation*; the ratio is adapted / "
          "uniform at the same finest cell size.")
    return True


# --------------------------------------------------------------------- droplets
def drop_metrics(c):
    """The gated droplet metrics of one coupled run at T, and the growth of the face
    curvature error of the force from the first row to T."""
    sys.path.insert(0, HERE)
    import yaml  # noqa: F401
    import make_gate_summary as G
    gate = __import__("yaml").safe_load(open(os.path.join(G.REPO, "config", "gates", "methodGate3D.yaml")))
    case = tok(c).get("_case") or meta(c).get("case")
    flow = {"stationaryDroplet3D": "stationary", "oscillatingDroplet3D": "oscillating",
            "translatingDroplet3D": "translating"}[case]
    arm = dict(gate["arms"][flow])
    arm["_name"] = flow
    v = G.case_vector(c, arm, gate, {"tokens": {}}, TP)
    rr = rows(c, TP + ".csv")
    R = 1e-3
    if rr and "kErrL2ForceFaces" in rr[0]:
        k0, kT = f(rr[0]["kErrL2ForceFaces"]), f(rr[-1]["kErrL2ForceFaces"])
        v["kappaForceErrT"] = kT * R / 2 if kT is not None else None
        v["kappaForceErr0"] = k0 * R / 2 if k0 is not None else None
    elif rr:
        # runs before 2026-12-15 (cellCentreInverse with FACE_CURVATURE_SOURCE model: the force
        # uses interpolate(kappa) of the corrected cell field). The same face norm as
        # kErrL2ForceFaces: sqrt((mean - 2/R)^2 + std^2) of the |Sf|-weighted face statistics.
        def facenorm(x):
            mn, sd = f(x.get("kappaMeanActiveFaces")), f(x.get("kappaStdDevActiveFaces"))
            return math.sqrt((mn - 2.0 / R) ** 2 + sd ** 2) if mn is not None and sd is not None else None
        k0, kT = facenorm(rr[0]), facenorm(rr[-1])
        v["kappaForceErrT"] = kT * R / 2 if kT is not None else None
        v["kappaForceErr0"] = k0 * R / 2 if k0 is not None else None
    v["kappaGrowth"] = (v["kappaForceErrT"] / v["kappaForceErr0"]
                        if v.get("kappaForceErr0") else None)
    v["flow"] = flow
    v["cells"] = mean_cells(c, TP)
    v["wall_clock"] = wall_clock(c, TP)
    v["N"] = m1.n_cells(tok(c))
    return v


METRICS = {"stationary": ("shapeError", "volumeError", "l2MagUPrime", "pressureJumpError", "kappaForceErrT"),
           "oscillating": ("periodVsLamb", "oscDampingRate", "volumeError", "oscL2MagU"),
           "translating": ("shapeError", "volumeError", "l2MagUPrime", "pressureJumpError", "kappaForceErrT")}
TEXHEAD = {"shapeError": r"$E_R$", "volumeError": r"$\Ev$", "l2MagUPrime": r"$\|\v\|_{L_2}$",
           "pressureJumpError": r"$E_{\Delta p}$", "kappaForceErrT": r"$E_{\kappa}$",
           "periodVsLamb": r"$T_2/T_L - 1$", "oscDampingRate": r"$\lambda$ (\si{1/s})",
           "oscL2MagU": r"$\|\v\|_{L_2}$", "kappaGrowth": r"$E_\kappa(T)/E_\kappa(0)$"}


def fmt(m, v):
    if v is None:
        return m1.EMDASH
    if m == "periodVsLamb":
        return f"${v:.4f}$"
    if m in ("oscDampingRate", "kappaGrowth"):
        return f"${v:.1f}$"
    return num(v)


def table_droplet_decision(sd, out):
    arms = (("signed distance, parallel-surface", "qvDrop{t}N80SD"),
            ("signed distance, foot point per cell", "qvDrop{t}N80SDCell"),
            ("quadratic, foot point per cell", "qvDrop{t}N80Cell"),
            ("quadratic, foot point per face", "qvDrop{t}N80Face"))
    recs, body = [], []
    for tag, flow in (("Stat", "stationary"), ("Osc", "oscillating"), ("Trans", "translating")):
        if body:
            body.append("\\midrule")
        heads = [TEXHEAD[m] for m in METRICS[flow]]
        body.append([f"\\emph{{{flow} droplet}}"] + heads + [""] * (5 - len(heads)))
        for name, pat in arms:
            st = pat.format(t=tag)
            if not os.path.isdir(os.path.join(sd, st)):
                continue   # an arm that this droplet does not have (SDCell: oscillating only)
            cc = [c for c in cases(sd, st) if completed(c, TP)]
            if not cc:
                body.append([name] + [m1.EMDASH] * 5)
                continue
            v = drop_metrics(cc[0])
            ms = METRICS[flow]
            recs.append(dict(study=st, arm=name, **{k: v.get(k) for k in
                             set(ms) | {"kappaForceErr0", "cells", "wall_clock", "N"}}))
            body.append([name] + [fmt(m, v.get(m)) for m in ms] + [m1.EMDASH] * (5 - len(ms)))
    if not recs:
        return False
    keys = sorted({k for r in recs for k in r})
    write(out, "droplet_decision", keys, recs, "lrrrrr",
          [["level-set function, curvature", "", "", "", "", ""]], body,
          "Studies qvDrop*N80{SD,SDCell,Cell,Face}, one commit; metrics at T, "
          "make_gate_summary.case_vector; E_kappa = R/2 * the |Sf|-weighted L2 error of the face "
          "curvature of the force on the active faces (kErrL2ForceFaces, or for the signed "
          "distance sqrt((kappaMeanActiveFaces - 2/R)^2 + kappaStdDevActiveFaces^2)).")
    return True


def v3_droplet_study(tag, mesh, n, curv_tag):
    return f"qvDrop{tag}N80{curv_tag}" if (mesh, n) == ("Amr", 80) else f"qvDrop{tag}{mesh}N{n}"


V3_DROPLETS = (("Stat", "stationary", "stationary"), ("Osc", "oscillating", "oscillating"),
               ("Trans", "translating", "translating"))


def table_droplets(sd, out, curv_tag, study=v3_droplet_study, flows=V3_DROPLETS, uniform=(60, 80)):
    """flows: (tag of the study name, flow of METRICS, name of the table)."""
    recs, written = [], 0
    for tag, flow, table in flows:
        ms = METRICS[flow]
        A, U = {}, {}
        for n in (60, 80, 104):
            cc = [c for c in cases(sd, study(tag, "Amr", n, curv_tag)) if completed(c, TP)]
            if cc:
                A[n] = drop_metrics(cc[0])
            if n in uniform:
                cc = [c for c in cases(sd, study(tag, "Uni", n, curv_tag)) if completed(c, TP)]
                if cc:
                    U[n] = drop_metrics(cc[0])
        if not A:
            continue
        body = []
        hs = {n: 0.006 / n for n in A}
        for n in sorted(A):
            body.append(["adapted", f"${n}$"] + [fmt(m, A[n].get(m)) for m in ms])
            recs.append(dict(flow=table, mesh="adapted", N=n, **{m: A[n].get(m) for m in ms},
                             cells=A[n]["cells"], wall_clock=A[n]["wall_clock"]))
        if len(A) >= 2:
            o = []
            for m in ms:
                pts = [(math.log(hs[n]), math.log(abs(A[n][m]))) for n in sorted(A)
                       if A[n].get(m) not in (None, 0) and m not in ("periodVsLamb", "oscDampingRate",
                                                                    "kappaGrowth", "l2MagUPrime", "oscL2MagU")]
                if any(abs(A[n][m]) < FLOOR for n in sorted(A) if A[n].get(m) is not None):
                    pts = []   # a value at round-off has no order
                seq = [abs(A[n][m]) for n in sorted(A) if A[n].get(m) is not None]
                if any(b >= a for a, b in zip(seq, seq[1:])):
                    pts = []   # no order for a sequence that does not decrease monotonically
                if len(pts) >= 2:
                    xm = sum(p[0] for p in pts) / len(pts)
                    ym = sum(p[1] for p in pts) / len(pts)
                    den = sum((p[0] - xm) ** 2 for p in pts)
                    o.append(f"${sum((p[0] - xm) * (p[1] - ym) for p in pts) / den:.2f}$")
                else:
                    o.append(m1.EMDASH)
            body.append(["", "order"] + o)
        for n in sorted(U):
            if n not in A:
                continue
            fr = A[n]["cells"] / n ** 3 if A[n].get("cells") else None
            body.append(["adapted / uniform", f"${n}$ (${fr:.2f}$)" if fr else f"${n}$"]
                        + [ratio(A[n].get(m), U[n].get(m), 4)
                           if (U[n].get(m) is not None and abs(U[n][m]) >= FLOOR) else m1.EMDASH
                           for m in ms])
            recs.append(dict(flow=table, mesh="uniform", N=n, **{m: U[n].get(m) for m in ms},
                             cells=U[n]["cells"], wall_clock=U[n]["wall_clock"]))
        write(out, f"droplets_{table}", sorted({k for r in recs for k in r}),
              [r for r in recs if r["flow"] == table], "ll" + "r" * len(ms),
              [["mesh", "$N_f$"] + [TEXHEAD[m] for m in ms]], body,
              f"Studies {study(tag, 'Amr', 60, curv_tag)[:-6]}*; curvature {curv_tag}; metrics at T (make_gate_summary)."
              f" Order: least-squares slope over the adapted rungs. No ratio and no order for a value"
              f" below {FLOOR:g} (round-off).")
        written += 1
    return written > 0


def table_balance(sd, out):
    """The balance controls: qvDrop*AmrN60 (AMR_BALANCE yes) against qvDrop*AmrN60NoBalance."""
    recs, body = [], []
    for tag, flow in (("Stat", "stationary"), ("Osc", "oscillating"), ("Trans", "translating")):
        a = [c for c in cases(sd, f"qvDrop{tag}AmrN60") if completed(c, TP)]
        b = [c for c in cases(sd, f"qvDrop{tag}AmrN60NoBalance") if completed(c, TP)]
        if not a or not b:
            continue
        va, vb = drop_metrics(a[0]), drop_metrics(b[0])
        worst, which = 0.0, ""
        for m in METRICS[flow]:
            x, y = va.get(m), vb.get(m)
            if x is None or y is None or abs(y) < 1e-7:
                continue   # a value at round-off (volume and velocity of the stationary droplet)
            d = abs(x - y) / abs(y)
            if d > worst:
                worst, which = d, m
        recs.append({"flow": flow, "largest_rel_change": worst, "metric": which,
                     "wall_yes": va["wall_clock"], "wall_no": vb["wall_clock"],
                     "speedup": vb["wall_clock"] / va["wall_clock"] if va["wall_clock"] else None})
        body.append([flow, num(worst, 1), f"${vb['wall_clock']:.0f}$", f"${va['wall_clock']:.0f}$",
                     f"${vb['wall_clock'] / va['wall_clock']:.2f}$"])
    if not recs:
        return False
    write(out, "balance", list(recs[0].keys()), recs, "lrrrr",
          [["droplet", "largest change", r"\multicolumn{2}{c}{wall clock (s)}", "speed-up"],
           ["", "(relative)", "without", "with", ""]], body,
          "Studies qvDrop*AmrN60 (balance) and qvDrop*AmrN60NoBalance; N_f = 60, 16 processes; "
          "largest relative change of the metrics of the droplet tables at T whose value is at least 1e-7.")
    return True


def table_static_both(sd, out):
    """Static curvature, relative L2 error of both foot-point deliveries."""
    recs, body = [], []
    for shape, st in (("sphere", "qvCurvatureSphere"), ("ellipsoid", "qvCurvatureEllipsoid")):
        for c in cases(sd, st):
            n = m1.n_cells(tok(c))
            row = {"shape": shape, "N": n}
            for model, key in (("solverCellFootEvalFace", "cell"), ("solverFootEvalFace", "face")):
                hit = [r for r in rows(c, m1.CURV_CSV) if r.get("MODEL") == model
                       and f(r.get("FOOT_POINT")) is not None and int(f(r["FOOT_POINT"])) == 0]
                if hit:
                    r = hit[-1]
                    row[key] = f(r["E_L2"]) / f(r["KAPPA_EXACT"])
            recs.append(row)
    if not recs:
        return False
    by = {(r["shape"], r["N"]): r for r in recs}
    for n in sorted({r["N"] for r in recs}):
        s_, e_ = by.get(("sphere", n), {}), by.get(("ellipsoid", n), {})
        body.append([f"${n}$", num(s_.get("cell")), num(s_.get("face")), num(e_.get("cell")), num(e_.get("face"))])
    write(out, "static_both", ["shape", "N", "cell", "face"], recs, "rcccc",
          [["", r"\multicolumn{2}{c}{sphere}", r"\multicolumn{2}{c}{ellipsoid}"],
           ["$N$", "per cell", "per face", "per cell", "per face"]], body,
          "Studies qvCurvatureSphere, qvCurvatureEllipsoid; relative L2 error of the face curvature, "
          "rows solverCellFootEvalFace/0 and solverFootEvalFace/0.",
          cmid=r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("studies")
    ap.add_argument("out")
    ap.add_argument("--curvature", choices=("cell", "face"), default="cell")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tag = "Cell" if a.curvature == "cell" else "Face"
    for name, fn in (("translation_exact", lambda: table_translation_exact(a.studies, a.out)),
                     ("rotation", lambda: table_rotation(a.studies, a.out)),
                     ("kinematic_ladders", lambda: table_kinematic_ladders(a.studies, a.out)),
                     ("static_geometry", lambda: table_static_geometry(a.studies, a.out, a.curvature)),
                     ("amr_translation", lambda: table_amr_translation(a.studies, a.out)),
                     ("amr_deformation", lambda: table_amr_deformation(a.studies, a.out)),
                     ("droplet_decision", lambda: table_droplet_decision(a.studies, a.out)),
                     ("droplets", lambda: table_droplets(a.studies, a.out, tag)),
                     ("balance", lambda: table_balance(a.studies, a.out)),
                     ("static_both", lambda: table_static_both(a.studies, a.out))):
        try:
            ok = fn()
            note(f"{name}: {'written' if ok else 'no data'}")
        except Exception as e:  # a missing study must not stop the other tables
            note(f"{name}: FAILED {type(e).__name__}: {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
