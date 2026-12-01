#!/usr/bin/env python3
"""Every table of the pre-print "A semi-Lagrangian level-set method with a quadratic
least-squares fit on cubic meshes" (docs/sl-amr/sl-amr-article), from the raw study output.

    python3 workflow/scripts/make_sl_amr_tables.py [--studies-dir studies/slAmr] [--out DIR]
    python3 workflow/scripts/make_sl_amr_tables.py --self-test [--out DIR]

INPUT. A study is a folder <studies-dir>/<study>/ with one folder per case, <case>_0000k/.
Every case folder holds `case_params.json` (written by workflow/scripts/materialize.py:
{"case", "mesh", "mode", "np", "gitCommit", "tokens": {TOKEN: value, ...}}; a flat
{TOKEN: value} file is read as well) and the CSV files named below. A case folder with a
dot in its name (moved aside) is not a case of the study. A missing study, case or file is
skipped with a printed note; the paper skips a table whose .tex file does not exist.

OUTPUT, default docs/sl-amr/sl-amr-article/data/tables (paths.tables_dir("sl-amr")). For
every table a `.csv` (the numbers, full precision) and a `.tex` (a booktabs `tabular` only,
no float; the first line is a provenance comment). Numbers are written as
$1.23\\times10^{-4}$, orders with two decimals, an em-dash where an order is not defined.

THE OBSERVED ORDER between two consecutive rungs is p = ln(e_1/e_2)/ln(h_1/h_2) (h is the
cell size, or the time step in table T2). It is computed for L1 and L2 quantities only,
never for a maximum norm. The cell size is h = 1/N, N = the token N_CELLS (cells per unit
length), unless the CSV carries its own h (psiError.csv: H; leiaTestFaceCurvature.csv:
DELTA_X).

TABLES.

T1  translation_exact      studies paperTranslationExact3Dserial, paperTranslationExact3Dnp4
    (case 3Dtranslation, N = 32, 64). File psiError.csv (workflow/scripts/sl_psi_error.py),
    header TIME,H,N_INTERFACE,E_L1,E_L2,E_ALL_L1,E_ALL_L2,E_ALL_MAX,E_WALL_L1,E_WALL_L2:
    |psi - psi_e| in units of h over the interface cells (|r - R| < h), all cells and the
    first cell layer at the boundary. Columns: N, processes (1 or 4, from the study name),
    E_ALL_L1, E_ALL_L2, E_ALL_MAX. The maximum is printed here because this is an exactness
    test (the expected value is round-off), not a convergence statement; no order.

T2  rotation_dt            study wallTensorRotationCellGradDt3D (N = 128, three DELTA_T),
    psiError.csv: dt, steps = round(END_TIME/dt) (END_TIME = 2 pi), E_L1, E_L2 (interface
    cells), E_WALL_L1, and the observed order IN dt of E_L1 and E_WALL_L1. If the study
    quadSphereRotationUniformDt3D is present with psiError.csv, the same columns follow in
    a block marked "standard boundary data, Gauss gradient in the departure point": that
    study differs from the method in TWO components, the fit of the wall cells
    (cubicLatticeQuadraticWeightedLeastSquares with the boundary-face values at inflow only)
    and the foot integrator (taylor, the Gauss gradient of the velocity, instead of
    taylorCellGradient). If the study wallTensorRotationDt3D is present (the interpolant of
    the paper with the foot integrator taylor), it is printed between the two as the block
    that separates the two components. A block whose study is absent is left out.

T3  rotation_ladder        studies wallTensorRotationLadderN72, ...N102, ...N144 (one case
    each), psiError.csv: N, h, dt, the ABSOLUTE errors h*E_L1, h*E_L2 (interface cells) and
    h*E_WALL_L1 with the observed orders in h.

T4  shear, T5 deformation  studies paperShear3D, paperDeformation3D. Arms: the number of
    rescaling events, token SL_RESCALE_EVENTS = 0 | 1 | 2 (source scheduledRescaling, events
    at t_k = k T/(n + 1): none; T/2; T/3 and 2T/3). Fallbacks for older studies: SL_SOURCE
    none = 0 events; otherwise the count of numbers in SL_RESCALE_TIMES. N_CELLS in
    (32, 64, 128). Per case
      leiaSemiLagrangeLevelSetFoam.csv, last row: E_GEOM_ALPHA_REL (shape error, relative),
          E_VOL_ALPHA_REL (relative volume error);
      gradPsiError.csv: E_NARROW_L1_GRAD_PSI, E_NARROW_L2_GRAD_PSI, NARROW_MIN_MAG_GRAD_PSI,
          NARROW_MAX_MAG_GRAD_PSI in the last row and in the row closest to T/2 (the
          reversed flows have their largest deformation at T/2; T = END_TIME).
    Table: per arm and N the shape error at T with its order, the volume error at T with its
    order, the band gradient error (L1) at T/2 and at T. The CSV has in addition the L2 band
    error, the extrema of |grad psi|, the run maximum of the band error, and per event the
    largest one-step drop factor of the band error in the five steps around the event
    (EVENT_DROP_k = e_before/e_after). A case whose last time is not END_TIME is printed with
    a cross and takes no part in an order. Arms that the workflow rendered more than once
    (inert axes) are reported once; the spread of the copies is printed.
    `shear_gradient_history.csv`, `deformation_gradient_history.csv`: for the finest rung
    TIME and one column per arm (none, once, twice) with E_NARROW_L1_GRAD_PSI, for the
    pgfplots figure of the band error over time. The rows are thinned to --history-rows
    (default 600); the rows next to every event are kept, so the drop stays one step wide.
    A missing arm is a column of nan.

T6  curvature_sphere, T7 curvature_ellipsoid   studies paperCurvatureSphere3D (case
    3Ddeformation, arms PROFILE = quadraticSphere | signedDistance) and
    paperCurvatureEllipsoid3D (case ellipsoidDroplet3D, arms PSI_SURFACE = implicitEllipsoid |
    signedDistanceEllipsoid), serial, N = 32, 50, 80, 128. File leiaTestFaceCurvature.csv,
    header MODEL,FOOT_POINT,N_ACTIVE_FACES,DELTA_X,KAPPA_EXACT,E_L1,E_L2,E_LINF,E_L2_FORCEW,
    N_ZERO_FACES,N_FOOT_FAIL, one row per curvature model. Rows of the paper:
      quadratic arms   MODEL solverFootEvalFace,      FOOT_POINT 0 (the fit curvature
                       evaluated at the foot point);
      distance arms    MODEL solverCellCentreInverse, FOOT_POINT 1 (the parallel-surface
                       correction).
    HOW THE APPLICATION NORMALISES (applications/test/leiaTestMeanCurvature/
    leiaTestMeanCurvature.C, addFaceRow): over the ACTIVE internal faces, |snGrad(alpha)| >
    1e-8 of its maximum, with e_f = |kappa_f - kappa_exact(x_f)| and the face area |S_f|,
        E_L1 = sum_f |S_f| e_f / sum_f |S_f|,   E_L2 = sqrt(sum_f |S_f| e_f^2 / sum_f |S_f|).
    Both are ABSOLUTE (unit 1/length). kappa_exact(x_f) is the curvature of the interface:
    2/R for the sphere; for both ellipsoid arms the sum of the principal curvatures of the
    ellipsoid at the point closest to the face centre. The column KAPPA_EXACT is 2/R for the
    sphere and, for the ellipsoid, the |S_f|-weighted mean of kappa_exact over the active
    faces (one number for prints; the errors do not use it).
    Therefore: T6 prints E_L1/KAPPA_EXACT and E_L2/KAPPA_EXACT (relative errors); T7 prints
    the absolute E_L1 and E_L2, because the reference curvature depends on the position (the
    CSV also has them relative to the mean, for orientation). E_LINF is not reported.
    NO ORDER AT ROUND-OFF: where the error of a rung or of the rung before it is below
    --order-floor (default 1e-6) times KAPPA_EXACT, the order is not defined (an em-dash;
    column AT_FLOOR = 1 in the CSV). The quadratic arms are expected there: the fit
    reproduces a quadratic, and what is left is the tolerance of the foot-point iteration
    and round-off, which does not converge with h.

T8  volume_fraction        the same curvature cases, file leiaSetFields.csv, header
    H,VOL_ALPHA_0 (applications/utilities/preProcessing/leiaSetFields: h and the phase volume
    sum_c alpha_c |Omega_c| of the Detrixhe-Aslam volume fractions; no exact volume in the
    file). The relative volume error is computed here, |VOL_ALPHA_0 - V_e|/V_e, with
    V_e = 4/3 pi R^3 (sphere) and 4/3 pi a b c (ellipsoid). R and the half-axes are taken, in
    this order, from --sphere-radius / --ellipsoid-axes, from tokens (SURFACE_R; SURFACE_A,
    SURFACE_B, SURFACE_C), from the rendered <case>/system/fvSolution (implicitSurface:
    radius, axes), and last from the values of the case templates (R = 0.15, cases/
    3Ddeformation; axes 0.21 0.15 0.107, cases/ellipsoidDroplet3D), with a printed note.
    Table: N, the relative volume error with its order for sphere and ellipsoid, quadratic
    and distance arm.

--self-test builds a small synthetic studies tree in a temporary folder (both forms of
case_params.json, errors with a known order, a duplicated arm, an unfinished run, a missing
study) and runs every table on it. Without --out the tables go to the temporary folder and
are deleted; the repository's data/tables is never written by the self-test.
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import shutil
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import paths  # noqa: E402
    _DEFAULT_OUT = os.path.relpath(paths.tables_dir("sl-amr", make=False))
except Exception:  # the script also runs from a copy without the repository around it
    _DEFAULT_OUT = "docs/sl-amr/sl-amr-article/data/tables"

SOLVER_CSV = "leiaSemiLagrangeLevelSetFoam.csv"
GRAD_CSV = "gradPsiError.csv"
PSI_CSV = "psiError.csv"
CURV_CSV = "leiaTestFaceCurvature.csv"
INIT_CSV = "leiaSetFields.csv"
EMDASH = "---"
CROSS = r"$\times$"
ME = "workflow/scripts/make_sl_amr_tables.py"

EXACT_STUDIES = (("paperTranslationExact3Dserial", 1), ("paperTranslationExact3Dnp4", 4))
ROT_DT_STUDY = "wallTensorRotationCellGradDt3D"
ROT_DT_BASELINE = "quadSphereRotationUniformDt3D"
ROT_DT_GAUSS = "wallTensorRotationDt3D"
# (study, block label). The first one is the method of the paper. The other two take the
# velocity gradient of the departure point from the Gauss theorem (SL_FOOT_INTEGRATOR
# taylor); the last one has, in addition, the least-squares fit with the boundary-face
# values as data at inflow only in the wall cells ("standard boundary data").
ROT_DT_BLOCKS = (
    (ROT_DT_STUDY, "tensor interpolant at the walls"),
    (ROT_DT_GAUSS, "tensor interpolant at the walls, Gauss gradient in the departure point"),
    (ROT_DT_BASELINE, "standard boundary data, Gauss gradient in the departure point"),
)
ROT_LADDER = ("wallTensorRotationLadderN72", "wallTensorRotationLadderN102",
              "wallTensorRotationLadderN144")
RESCALE_STUDIES = (("shear", "paperShear3D"), ("deformation", "paperDeformation3D"))
CURV_SPHERE = "paperCurvatureSphere3D"
CURV_ELLIPSOID = "paperCurvatureEllipsoid3D"
# arm -> (MODEL, FOOT_POINT) of leiaTestFaceCurvature.csv
CURV_ROW = {"quadratic": ("solverFootEvalFace", 0), "distance": ("solverCellCentreInverse", 1)}
SPHERE_ARM = {"quadraticSphere": "quadratic", "signedDistance": "distance"}
ELLIPSOID_ARM = {"implicitEllipsoid": "quadratic", "signedDistanceEllipsoid": "distance"}
DEFAULT_R = 0.15                       # cases/3Ddeformation/system/fvSolution.template
DEFAULT_AXES = (0.21, 0.15, 0.107)     # cases/ellipsoidDroplet3D/system/fvSolution.template
ARM_NAME = {0: "none", 1: "once", 2: "twice"}
ARM_TEX = {0: "none", 1: r"$T/2$", 2: r"$T/3$, $2T/3$"}
ORDER_FLOOR = 1.0e-6                   # relative curvature error below which no order is given


# ----------------------------------------------------------------------------- helpers

def note(msg):
    print(f"[sl-amr tables] {msg}")


def _rel(path):
    """The path relative to the working directory if it is below it, else absolute."""
    rel = os.path.relpath(path)
    return os.path.abspath(path) if rel.startswith("..") else rel


def _f(x):
    """A finite float or None."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def load_params(case_dir):
    """(tokens, meta) of a case; tokens is flat. Reads the nested form of materialize.py
    ({"tokens": {...}, "np": ...}) and a flat {TOKEN: value} file."""
    with open(os.path.join(case_dir, "case_params.json")) as fh:
        meta = json.load(fh)
    tokens = None
    for key in ("tokens", "params", "parameters", "values"):
        if isinstance(meta.get(key), dict):
            tokens = dict(meta[key])
            break
    if tokens is None:
        tokens = {k: v for k, v in meta.items() if not isinstance(v, (dict, list))}
    # a token value may be a one-element list in a hand-written file
    for k, v in list(tokens.items()):
        if isinstance(v, list) and len(v) == 1:
            tokens[k] = v[0]
    return tokens, meta


def study_cases(studies_dir, study):
    """Sorted case folders of a study, [] with a note if the study is absent."""
    sdir = os.path.join(studies_dir, study)
    if not os.path.isdir(sdir):
        note(f"study {study}: not in {studies_dir}, skipped")
        return []
    out = []
    for p in sorted(glob.glob(os.path.join(sdir, "*", "case_params.json"))):
        case = os.path.dirname(p)
        if "." in os.path.basename(case):
            continue
        out.append(case)
    if not out:
        note(f"study {study}: no case with case_params.json, skipped")
    return out


def read_csv(path):
    """Rows of a CSV as dicts with stripped keys; [] if the file is absent or empty."""
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        rows = []
        for r in csv.DictReader(fh, skipinitialspace=True):
            rows.append({(k or "").strip(): (v.strip() if isinstance(v, str) else v)
                         for k, v in r.items()})
    return rows


def case_csv(case, name):
    rows = read_csv(os.path.join(case, name))
    if not rows:
        note(f"{_rel(case)}: {name} missing or empty, case skipped for this table")
    return rows


def last_row(rows, col):
    """The last row whose column `col` is a finite number."""
    for r in reversed(rows):
        if _f(r.get(col)) is not None:
            return r
    return None


def closest_row_index(rows, time):
    t = np.array([_f(r.get("TIME")) if _f(r.get("TIME")) is not None else np.inf for r in rows])
    return int(np.argmin(np.abs(t - time)))


def order(e1, e2, h1, h2):
    """ln(e1/e2)/ln(h1/h2), or None where it is not defined."""
    vals = (e1, e2, h1, h2)
    if any(v is None for v in vals) or min(e1, e2, h1, h2) <= 0 or h1 == h2:
        return None
    return float(np.log(e1 / e2) / np.log(h1 / h2))


def orders(errs, hs):
    """Observed orders between consecutive entries; the first one is None."""
    out = [None]
    for i in range(1, len(errs)):
        out.append(order(errs[i - 1], errs[i], hs[i - 1], hs[i]))
    return out


def n_cells(tok):
    v = _f(tok.get("N_CELLS"))
    return int(round(v)) if v else None


def git_commits(metas):
    c = sorted({str(m.get("gitCommit", ""))[:10] for m in metas if m.get("gitCommit")})
    return ", ".join(c) if c else "unrecorded"


# ----------------------------------------------------------------------------- writers

def tex_num(x, digits=2):
    r"""$1.23\times10^{-4}$; an em-dash for a missing value."""
    x = _f(x)
    if x is None:
        return EMDASH
    if x == 0:
        return "$0$"
    exp = int(math.floor(math.log10(abs(x))))
    man = x / 10.0 ** exp
    if abs(round(man, digits)) >= 10.0:
        man /= 10.0
        exp += 1
    return f"${man:.{digits}f}\\times10^{{{exp}}}$"


def tex_order(p):
    return EMDASH if p is None or not math.isfinite(p) else f"${p:.2f}$"


def tex_dt(dt, end_time):
    r"""$2\pi/1600$ if the time step divides one revolution, else a number."""
    dt = _f(dt)
    if dt is None:
        return EMDASH
    if end_time and abs(end_time - 2 * math.pi) < 1e-9:
        n = 2 * math.pi / dt
        if abs(n - round(n)) < 1e-6 * n:
            return f"$2\\pi/{int(round(n))}$"
    return tex_num(dt)


def _csv_cell(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return repr(v) if math.isfinite(v) else "nan"
    return str(v)


def write_csv(path, header, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow([_csv_cell(r.get(k)) if isinstance(r, dict) else _csv_cell(r[i])
                        for i, k in enumerate(header)])
    note(f"wrote {_rel(path)}")


def write_tex(path, colspec, head_rows, body, provenance, cmidrules=None, footer=None):
    """A booktabs tabular. body: list of lists of cells, or the string "\\midrule" /
    a full line ending in \\\\ (block headers)."""
    ncol = len(re.sub(r"@\{[^}]*\}", "", colspec))
    lines = [f"% Generated by {ME}; do not edit. {provenance}",
             f"\\begin{{tabular}}{{{colspec}}}", "\\toprule"]
    for i, hr in enumerate(head_rows):
        lines.append(" & ".join(hr) + r" \\")
        if i == 0 and cmidrules:
            lines.append(cmidrules)
    lines.append("\\midrule")
    for row in body:
        lines.append(row if isinstance(row, str) else " & ".join(row) + r" \\")
    if footer:
        lines.append("\\midrule")
        lines.append(f"\\multicolumn{{{ncol}}}{{l}}{{\\footnotesize {footer}}} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    note(f"wrote {_rel(path)}")


def block_header(ncol, text):
    return f"\\multicolumn{{{ncol}}}{{l}}{{\\emph{{{text}}}}} \\\\"


# ----------------------------------------------------------------------------- T1

def table_translation_exact(studies_dir, out):
    recs, metas = [], []
    for study, ranks in EXACT_STUDIES:
        for case in study_cases(studies_dir, study):
            tok, meta = load_params(case)
            row = last_row(case_csv(case, PSI_CSV), "E_ALL_L1")
            if row is None:
                continue
            np_meta = meta.get("np")
            if np_meta is not None and int(np_meta) != ranks:
                note(f"{study}: case_params np = {np_meta}, the study name says {ranks}; "
                     f"the study name is used")
            metas.append(meta)
            recs.append({"study": study, "case": os.path.basename(case), "N": n_cells(tok),
                         "ranks": ranks, "TIME": _f(row.get("TIME")), "H": _f(row.get("H")),
                         "E_ALL_L1": _f(row.get("E_ALL_L1")), "E_ALL_L2": _f(row.get("E_ALL_L2")),
                         "E_ALL_MAX": _f(row.get("E_ALL_MAX")), "E_L1": _f(row.get("E_L1")),
                         "E_L2": _f(row.get("E_L2")), "E_WALL_L1": _f(row.get("E_WALL_L1")),
                         "E_WALL_L2": _f(row.get("E_WALL_L2"))})
    if not recs:
        note("T1 translation_exact: no data, table skipped")
        return False
    recs.sort(key=lambda r: (r["N"] or 0, r["ranks"]))
    write_csv(os.path.join(out, "translation_exact.csv"),
              ["study", "case", "N", "ranks", "TIME", "H", "E_ALL_L1", "E_ALL_L2", "E_ALL_MAX",
               "E_L1", "E_L2", "E_WALL_L1", "E_WALL_L2"], recs)
    body = [[f"${r['N']}$", f"${r['ranks']}$", tex_num(r["E_ALL_L1"]), tex_num(r["E_ALL_L2"]),
             tex_num(r["E_ALL_MAX"])] for r in recs]
    write_tex(os.path.join(out, "translation_exact.tex"), "rrccc",
              [["$N$", "processes", r"$E_{\phi}^{L_1}(C)$", r"$E_{\phi}^{L_2}(C)$",
                r"$E_{\phi}^{\max}(C)$"]], body,
              f"Studies: {', '.join(s for s, _ in EXACT_STUDIES)}; file {PSI_CSV}; "
              f"commits {git_commits(metas)}.")
    return True


# ----------------------------------------------------------------------------- T2

def _rotation_records(studies_dir, study):
    recs, metas = [], []
    for case in study_cases(studies_dir, study):
        tok, meta = load_params(case)
        row = last_row(case_csv(case, PSI_CSV), "E_L1")
        if row is None:
            continue
        dt = _f(tok.get("DELTA_T"))
        end = _f(tok.get("END_TIME")) or 2 * math.pi
        n = n_cells(tok)
        h = _f(row.get("H")) or (1.0 / n if n else None)
        metas.append(meta)
        recs.append({"study": study, "case": os.path.basename(case), "N": n, "h": h, "dt": dt,
                     "END_TIME": end, "steps": int(round(end / dt)) if dt else None,
                     "TIME": _f(row.get("TIME")),
                     "E_L1": _f(row.get("E_L1")), "E_L2": _f(row.get("E_L2")),
                     "E_WALL_L1": _f(row.get("E_WALL_L1")), "E_WALL_L2": _f(row.get("E_WALL_L2")),
                     "E_ALL_L1": _f(row.get("E_ALL_L1")), "E_ALL_L2": _f(row.get("E_ALL_L2"))})
    return recs, metas


def table_rotation_dt(studies_dir, out):
    blocks, metas_all, used = [], [], []
    for study, label in ROT_DT_BLOCKS:
        recs, metas = _rotation_records(studies_dir, study)
        recs = [r for r in recs if r["dt"]]
        if not recs:
            continue
        recs.sort(key=lambda r: -r["dt"])
        dts = [r["dt"] for r in recs]
        for key in ("E_L1", "E_WALL_L1"):
            for r, p in zip(recs, orders([r[key] for r in recs], dts)):
                r["O_" + key] = p
        for r in recs:
            r["boundary_data"] = label
        blocks.append((label, recs))
        metas_all += metas
        used.append(study)
    if not blocks or blocks[0][1][0]["study"] != ROT_DT_STUDY:
        note("T2 rotation_dt: the study of the method is missing, table skipped")
        return False
    write_csv(os.path.join(out, "rotation_dt.csv"),
              ["study", "boundary_data", "case", "N", "dt", "steps", "TIME", "E_L1", "O_E_L1",
               "E_L2", "E_WALL_L1", "O_E_WALL_L1", "E_WALL_L2", "E_ALL_L1", "E_ALL_L2"],
              [r for _, recs in blocks for r in recs])
    body = []
    for i, (label, recs) in enumerate(blocks):
        if len(blocks) > 1:
            if i:
                body.append("\\midrule")
            body.append(block_header(7, label))
        for r in recs:
            body.append([tex_dt(r["dt"], r["END_TIME"]), f"${r['steps']}$", tex_num(r["E_L1"]),
                         tex_order(r["O_E_L1"]), tex_num(r["E_L2"]), tex_num(r["E_WALL_L1"]),
                         tex_order(r["O_E_WALL_L1"])])
    write_tex(os.path.join(out, "rotation_dt.tex"), "lrccccc",
              [[r"$\Delta t$", "steps", r"$E_{\phi}^{L_1}(\mathcal{I})$", r"$\mathcal{O}$",
                r"$E_{\phi}^{L_2}(\mathcal{I})$", r"$E_{\phi}^{L_1}(\mathcal{W})$",
                r"$\mathcal{O}$"]], body,
              f"Studies: {', '.join(used)}; file {PSI_CSV}; orders in the time step; "
              f"commits {git_commits(metas_all)}.")
    return True


# ----------------------------------------------------------------------------- T3

def table_rotation_ladder(studies_dir, out):
    recs, metas = [], []
    for study in ROT_LADDER:
        r, m = _rotation_records(studies_dir, study)
        if len(r) > 1:
            note(f"{study}: {len(r)} cases, one expected; all are used")
        recs += r
        metas += m
    recs = [r for r in recs if r["h"]]
    if not recs:
        note("T3 rotation_ladder: no data, table skipped")
        return False
    recs.sort(key=lambda r: -r["h"])
    hs = [r["h"] for r in recs]
    for key in ("E_L1", "E_L2", "E_WALL_L1"):
        for r in recs:
            r["ABS_" + key] = r[key] * r["h"] if r[key] is not None else None
        for r, p in zip(recs, orders([r["ABS_" + key] for r in recs], hs)):
            r["O_ABS_" + key] = p
    write_csv(os.path.join(out, "rotation_ladder.csv"),
              ["study", "case", "N", "h", "dt", "steps", "TIME", "E_L1", "E_L2", "E_WALL_L1",
               "ABS_E_L1", "O_ABS_E_L1", "ABS_E_L2", "O_ABS_E_L2", "ABS_E_WALL_L1",
               "O_ABS_E_WALL_L1"], recs)
    body = [[f"${r['N']}$", tex_num(r["h"]), tex_dt(r["dt"], r["END_TIME"]),
             tex_num(r["ABS_E_L1"]), tex_order(r["O_ABS_E_L1"]),
             tex_num(r["ABS_E_L2"]), tex_order(r["O_ABS_E_L2"]),
             tex_num(r["ABS_E_WALL_L1"]), tex_order(r["O_ABS_E_WALL_L1"])] for r in recs]
    write_tex(os.path.join(out, "rotation_ladder.tex"), "rllcccccc",
              [["$N$", "$h$", r"$\Delta t$", r"$h\,E_{\phi}^{L_1}(\mathcal{I})$", r"$\mathcal{O}$",
                r"$h\,E_{\phi}^{L_2}(\mathcal{I})$", r"$\mathcal{O}$",
                r"$h\,E_{\phi}^{L_1}(\mathcal{W})$", r"$\mathcal{O}$"]], body,
              f"Studies: {', '.join(ROT_LADDER)}; file {PSI_CSV}; orders in h; "
              f"commits {git_commits(metas)}.")
    return True


# ----------------------------------------------------------------------------- T4, T5

def rescale_events(tok):
    """The number of rescaling events of a case (the arm)."""
    src = str(tok.get("SL_SOURCE", "none")).strip()
    if src in ("none", ""):
        return 0
    times = tok.get("SL_RESCALE_TIMES")
    if src != "scheduledRescaling" and times is not None:
        return len(re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", str(times)))
    ev = _f(tok.get("SL_RESCALE_EVENTS"))
    return int(round(ev)) if ev is not None else 0


def event_times(n_events, end_time):
    return [k * end_time / (n_events + 1) for k in range(1, n_events + 1)]


def _event_drop(times, err, t_event):
    """The largest one-step drop factor e[i-1]/e[i] in the five steps around the event."""
    i0 = int(np.argmin(np.abs(times - t_event)))
    best = None
    for i in range(max(1, i0 - 2), min(len(err), i0 + 3)):
        if err[i] > 0 and np.isfinite(err[i - 1]) and np.isfinite(err[i]):
            f = float(err[i - 1] / err[i])
            best = f if best is None else max(best, f)
    return best


def _history(case):
    """(TIME, E_NARROW_L1_GRAD_PSI) of a case as arrays, finite rows only."""
    t, e = [], []
    for r in read_csv(os.path.join(case, GRAD_CSV)):
        tt, ee = _f(r.get("TIME")), _f(r.get("E_NARROW_L1_GRAD_PSI"))
        if tt is not None and ee is not None:
            t.append(tt)
            e.append(ee)
    return np.array(t), np.array(e)


def table_rescaling(studies_dir, out, name, study, history_rows=600):
    recs, metas, seen = [], [], {}
    for case in study_cases(studies_dir, study):
        tok, meta = load_params(case)
        n, end = n_cells(tok), _f(tok.get("END_TIME"))
        if not n or not end:
            note(f"{_rel(case)}: N_CELLS or END_TIME missing, case skipped")
            continue
        events = rescale_events(tok)
        solver_rows = case_csv(case, SOLVER_CSV)
        last = last_row(solver_rows, "E_GEOM_ALPHA_REL")
        if last is None:
            continue
        rec = {"study": study, "case": os.path.basename(case), "events": events,
               "arm": ARM_NAME.get(events, f"events{events}"), "N": n, "h": 1.0 / n,
               "END_TIME": end, "CFL": _f(tok.get("CFL")), "steps": len(solver_rows),
               "TIME_LAST": _f(last.get("TIME")),
               "E_GEOM_ALPHA_REL": _f(last.get("E_GEOM_ALPHA_REL")),
               "E_VOL_ALPHA_REL": _f(last.get("E_VOL_ALPHA_REL")), "_case": case}
        if rec["E_VOL_ALPHA_REL"] is not None:
            rec["E_VOL_ALPHA_REL"] = abs(rec["E_VOL_ALPHA_REL"])
        rec["complete"] = int(rec["TIME_LAST"] is not None
                              and abs(rec["TIME_LAST"] - end) <= 1e-6 * end)
        if not rec["complete"]:
            note(f"{_rel(case)}: the last time {rec['TIME_LAST']} is not END_TIME "
                 f"{end}; the run is marked with a cross and takes no part in an order")
        grows = read_csv(os.path.join(case, GRAD_CSV))
        if grows and last_row(grows, "E_NARROW_L1_GRAD_PSI") is not None:
            gl = last_row(grows, "E_NARROW_L1_GRAD_PSI")
            ih = closest_row_index(grows, 0.5 * end)
            gh = grows[ih]
            for tag, r in (("HALF", gh), ("END", gl)):
                rec[f"TIME_{tag}"] = _f(r.get("TIME"))
                rec[f"E_GRAD_L1_{tag}"] = _f(r.get("E_NARROW_L1_GRAD_PSI"))
                rec[f"E_GRAD_L2_{tag}"] = _f(r.get("E_NARROW_L2_GRAD_PSI"))
                rec[f"MIN_MAG_GRAD_{tag}"] = _f(r.get("NARROW_MIN_MAG_GRAD_PSI"))
                rec[f"MAX_MAG_GRAD_{tag}"] = _f(r.get("NARROW_MAX_MAG_GRAD_PSI"))
            if ih > 0:
                rec["E_GRAD_L1_BEFORE_HALF"] = _f(grows[ih - 1].get("E_NARROW_L1_GRAD_PSI"))
            t, e = _history(case)
            if len(e):
                rec["E_GRAD_L1_START"] = float(e[0])
                rec["E_GRAD_L1_MAX"] = float(e.max())
                for k, te in enumerate(event_times(events, end), start=1):
                    rec[f"EVENT_DROP_{k}"] = _event_drop(t, e, te)
        else:
            note(f"{_rel(case)}: {GRAD_CSV} missing or empty; no gradient columns")
        key = (events, n)
        if key in seen:
            a, b = seen[key]["E_GEOM_ALPHA_REL"], rec["E_GEOM_ALPHA_REL"]
            spread = abs(a - b) / max(abs(a), 1e-300) if a is not None and b is not None else None
            note(f"{study}: arm {rec['arm']}, N = {n} rendered more than once "
                 f"({seen[key]['case']}, {rec['case']}); relative spread of the shape error "
                 f"{spread}; the first copy is reported")
            continue
        seen[key] = rec
        recs.append(rec)
        metas.append(meta)
    if not recs:
        note(f"{name}: no data, table skipped")
        return False
    recs.sort(key=lambda r: (r["events"], r["N"]))
    for ev in sorted({r["events"] for r in recs}):
        arm = [r for r in recs if r["events"] == ev and r["complete"]]
        hs = [r["h"] for r in arm]
        for key in ("E_GEOM_ALPHA_REL", "E_VOL_ALPHA_REL"):
            for r, p in zip(arm, orders([r[key] for r in arm], hs)):
                r["O_" + key] = p
    header = ["study", "case", "arm", "events", "N", "h", "CFL", "END_TIME", "steps", "complete",
              "TIME_LAST", "E_GEOM_ALPHA_REL", "O_E_GEOM_ALPHA_REL", "E_VOL_ALPHA_REL",
              "O_E_VOL_ALPHA_REL", "TIME_HALF", "E_GRAD_L1_HALF", "E_GRAD_L1_BEFORE_HALF",
              "E_GRAD_L2_HALF", "MIN_MAG_GRAD_HALF", "MAX_MAG_GRAD_HALF", "TIME_END",
              "E_GRAD_L1_END", "E_GRAD_L2_END", "MIN_MAG_GRAD_END", "MAX_MAG_GRAD_END",
              "E_GRAD_L1_START", "E_GRAD_L1_MAX", "EVENT_DROP_1", "EVENT_DROP_2"]
    write_csv(os.path.join(out, f"{name}.csv"), header, recs)
    body, crossed = [], False
    for i, ev in enumerate(sorted({r["events"] for r in recs})):
        if i:
            body.append("\\midrule")
        for j, r in enumerate([r for r in recs if r["events"] == ev]):
            label = ARM_TEX.get(ev, f"{ev} events") if j == 0 else ""
            if r["complete"]:
                cells = [tex_num(r["E_GEOM_ALPHA_REL"]), tex_order(r.get("O_E_GEOM_ALPHA_REL")),
                         tex_num(r["E_VOL_ALPHA_REL"]), tex_order(r.get("O_E_VOL_ALPHA_REL")),
                         tex_num(r.get("E_GRAD_L1_HALF")), tex_num(r.get("E_GRAD_L1_END"))]
            else:
                crossed = True
                cells = [CROSS, EMDASH, CROSS, EMDASH, tex_num(r.get("E_GRAD_L1_HALF")), CROSS]
            body.append([label, f"${r['N']}$"] + cells)
    write_tex(os.path.join(out, f"{name}.tex"), "lrcccccc",
              [["rescaling at", "$N$", r"$E_g(T)$", r"$\mathcal{O}(E_g)$", r"$E_v(T)$",
                r"$\mathcal{O}(E_v)$", r"$E_{\nabla}(T/2)$", r"$E_{\nabla}(T)$"]], body,
              f"Study: {study}; files {SOLVER_CSV} (last row), {GRAD_CSV} (rows at T/2 and T); "
              f"commits {git_commits(metas)}.",
              footer=(CROSS + ": the run did not reach $T$.") if crossed else None)
    _gradient_history(out, name, recs, history_rows)
    return True


def _gradient_history(out, name, recs, history_rows):
    """TIME and the band gradient error (L1) of every arm on the finest rung."""
    n_fine = max(r["N"] for r in recs)
    arms = {r["events"]: r for r in recs if r["N"] == n_fine}
    hist = {}
    for ev, r in arms.items():
        t, e = _history(r["_case"])
        if len(t):
            hist[ev] = (t, e)
    if not hist:
        note(f"{name}_gradient_history: no {GRAD_CSV} on the finest rung, file skipped")
        return
    ref = max(hist, key=lambda ev: len(hist[ev][0]))
    t_ref = hist[ref][0]
    cols = {}
    for ev, (t, e) in hist.items():
        if len(t) == len(t_ref) and np.allclose(t, t_ref, rtol=0, atol=1e-9):
            cols[ev] = e
        else:
            note(f"{name}_gradient_history: the time levels of arm {ARM_NAME.get(ev, ev)} differ "
                 f"from those of arm {ARM_NAME.get(ref, ref)}; linear interpolation in time")
            cols[ev] = np.interp(t_ref, t, e, left=np.nan, right=np.nan)
    # thinning: a uniform stride, plus the rows around every event of every arm
    keep = set(range(0, len(t_ref), max(1, int(math.ceil(len(t_ref) / max(history_rows, 2))))))
    keep.add(len(t_ref) - 1)
    end = arms[ref]["END_TIME"]
    for ev in hist:
        for te in event_times(ev, end):
            i0 = int(np.argmin(np.abs(t_ref - te)))
            keep.update(i for i in range(i0 - 3, i0 + 4) if 0 <= i < len(t_ref))
    idx = sorted(keep)
    names = [ARM_NAME.get(ev, f"events{ev}") for ev in (0, 1, 2)]
    names += [ARM_NAME.get(ev, f"events{ev}") for ev in sorted(hist) if ev not in (0, 1, 2)]
    evs = [0, 1, 2] + [ev for ev in sorted(hist) if ev not in (0, 1, 2)]
    rows = []
    for i in idx:
        rows.append([float(t_ref[i])] + [float(cols[ev][i]) if ev in cols else float("nan")
                                         for ev in evs])
    write_csv(os.path.join(out, f"{name}_gradient_history.csv"), ["TIME"] + names, rows)
    note(f"{name}_gradient_history: N = {n_fine}, {len(idx)} of {len(t_ref)} rows")


# ----------------------------------------------------------------------------- T6, T7

def _curvature_records(studies_dir, study, arm_token, arm_map):
    recs, metas = [], []
    for case in study_cases(studies_dir, study):
        tok, meta = load_params(case)
        arm = arm_map.get(str(tok.get(arm_token, "")).strip())
        n = n_cells(tok)
        if arm is None or not n:
            note(f"{_rel(case)}: {arm_token} = {tok.get(arm_token)!r} is not an arm of "
                 f"the paper ({', '.join(arm_map)}), case skipped")
            continue
        rec = {"study": study, "case": os.path.basename(case), "arm": arm, "N": n, "h": 1.0 / n,
               arm_token: tok.get(arm_token), "_case": case, "_tok": tok}
        model, foot = CURV_ROW[arm]
        rows = read_csv(os.path.join(case, CURV_CSV))
        hit = [r for r in rows if r.get("MODEL") == model
               and _f(r.get("FOOT_POINT")) is not None and int(_f(r["FOOT_POINT"])) == foot]
        if hit:
            r = hit[-1]
            kref = _f(r.get("KAPPA_EXACT"))
            rec.update({"MODEL": model, "FOOT_POINT": foot, "DELTA_X": _f(r.get("DELTA_X")),
                        "N_ACTIVE_FACES": _f(r.get("N_ACTIVE_FACES")), "KAPPA_EXACT": kref,
                        "E_L1": _f(r.get("E_L1")), "E_L2": _f(r.get("E_L2")),
                        "N_ZERO_FACES": _f(r.get("N_ZERO_FACES")),
                        "N_FOOT_FAIL": _f(r.get("N_FOOT_FAIL"))})
            if rec["DELTA_X"]:
                rec["h"] = rec["DELTA_X"]
            for key in ("E_L1", "E_L2"):
                rec[key + "_REL"] = rec[key] / kref if rec[key] is not None and kref else None
        else:
            note(f"{_rel(case)}: no row MODEL {model}, FOOT_POINT {foot} in "
                 f"{CURV_CSV}; no curvature entry")
        recs.append(rec)
        metas.append(meta)
    recs.sort(key=lambda r: (r["arm"] != "quadratic", r["N"]))
    return recs, metas


def table_curvature(studies_dir, out, name, study, arm_token, arm_map, relative,
                    floor=ORDER_FLOOR):
    recs, metas = _curvature_records(studies_dir, study, arm_token, arm_map)
    recs = [r for r in recs if r.get("E_L1") is not None]
    if not recs:
        note(f"{name}: no data, table skipped")
        return False
    k1, k2 = ("E_L1_REL", "E_L2_REL") if relative else ("E_L1", "E_L2")
    for arm in ("quadratic", "distance"):
        sel = [r for r in recs if r["arm"] == arm]
        hs = [r["h"] for r in sel]
        for r in sel:
            r["AT_FLOOR"] = int(r.get("E_L2_REL") is not None and r["E_L2_REL"] < floor)
        for key in ("E_L1", "E_L2"):
            # the order of the relative and of the absolute error is the same for the sphere;
            # for the ellipsoid it is the order of the absolute error
            for i, (r, p) in enumerate(zip(sel, orders([r[key] for r in sel], hs))):
                at_floor = r["AT_FLOOR"] or (i > 0 and sel[i - 1]["AT_FLOOR"])
                r["O_" + key] = None if at_floor else p
        if any(r["AT_FLOOR"] for r in sel):
            note(f"{name}: arm {arm}, N = {[r['N'] for r in sel if r['AT_FLOOR']]}: the error is "
                 f"below {floor:g} of the reference curvature; no order is given there")
    write_csv(os.path.join(out, f"{name}.csv"),
              ["study", "case", "arm", arm_token, "MODEL", "FOOT_POINT", "N", "h",
               "N_ACTIVE_FACES", "KAPPA_EXACT", "E_L1", "E_L2", "E_L1_REL", "E_L2_REL", "O_E_L1",
               "O_E_L2", "AT_FLOOR", "N_ZERO_FACES", "N_FOOT_FAIL"], recs)
    by = {(r["arm"], r["N"]): r for r in recs}
    body = []
    for n in sorted({r["N"] for r in recs}):
        row = [f"${n}$"]
        for arm in ("quadratic", "distance"):
            r = by.get((arm, n), {})
            row += [tex_num(r.get(k1)), tex_order(r.get("O_E_L1")),
                    tex_num(r.get(k2)), tex_order(r.get("O_E_L2"))]
        body.append(row)
    e1, e2 = r"$E_{\kappa}^{L_1}$", r"$E_{\kappa}^{L_2}$"
    write_tex(os.path.join(out, f"{name}.tex"), "rcccccccc",
              [["", r"\multicolumn{4}{c}{quadratic level set}",
                r"\multicolumn{4}{c}{signed distance}"],
               ["$N$", e1, r"$\mathcal{O}$", e2, r"$\mathcal{O}$",
                e1, r"$\mathcal{O}$", e2, r"$\mathcal{O}$"]], body,
              f"Study: {study}; file {CURV_CSV}, rows solverFootEvalFace/0 (quadratic) and "
              f"solverCellCentreInverse/1 (distance); "
              f"{'relative to KAPPA_EXACT' if relative else 'absolute errors'}; "
              f"commits {git_commits(metas)}.",
              cmidrules=r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    return True


# ----------------------------------------------------------------------------- T8

def _rendered_entry(case, key, count):
    """`key` of levelSet.implicitSurface in the rendered system/fvSolution, as floats."""
    path = os.path.join(case, "system", "fvSolution")
    if not os.path.isfile(path):
        return None
    text = open(path, errors="replace").read()
    m = re.search(r"implicitSurface\s*\{(.*?)\}", text, re.S)
    if not m:
        return None
    num = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"
    pat = rf"\b{key}\s+\(?\s*(" + r"\s+".join([num] * count) + r")\s*\)?\s*;"
    mm = re.search(pat, m.group(1))
    return [float(x) for x in mm.group(1).split()] if mm else None


def _sphere_volume(rec, radius):
    src = "--sphere-radius"
    if radius is None:
        radius, src = _f(rec["_tok"].get("SURFACE_R")), "token SURFACE_R"
    if radius is None:
        v = _rendered_entry(rec["_case"], "radius", 1)
        radius, src = (v[0], "system/fvSolution") if v else (None, "")
    if radius is None:
        radius, src = DEFAULT_R, "the case template (default)"
    return 4.0 / 3.0 * math.pi * radius ** 3, f"R = {radius} from {src}"


def _ellipsoid_volume(rec, axes):
    src = "--ellipsoid-axes"
    if axes is None:
        t = [_f(rec["_tok"].get(k)) for k in ("SURFACE_A", "SURFACE_B", "SURFACE_C")]
        axes, src = (t, "tokens SURFACE_A/B/C") if all(t) else (None, "")
    if axes is None:
        axes, src = _rendered_entry(rec["_case"], "axes", 3), "system/fvSolution"
    if axes is None:
        axes, src = list(DEFAULT_AXES), "the case template (default)"
    return 4.0 / 3.0 * math.pi * axes[0] * axes[1] * axes[2], f"axes = {tuple(axes)} from {src}"


def table_volume_fraction(studies_dir, out, radius=None, axes=None):
    recs, metas, sources = [], [], set()
    for shape, study, token, amap, exact in (
            ("sphere", CURV_SPHERE, "PROFILE", SPHERE_ARM, lambda r: _sphere_volume(r, radius)),
            ("ellipsoid", CURV_ELLIPSOID, "PSI_SURFACE", ELLIPSOID_ARM,
             lambda r: _ellipsoid_volume(r, axes))):
        rr, mm = _curvature_records(studies_dir, study, token, amap)
        metas += mm
        for r in rr:
            row = last_row(read_csv(os.path.join(r["_case"], INIT_CSV)), "VOL_ALPHA_0")
            if row is None:
                note(f"{_rel(r['_case'])}: {INIT_CSV} without VOL_ALPHA_0, "
                     f"case skipped for T8")
                continue
            v_exact, src = exact(r)
            sources.add(f"{shape}: {src}")
            v0 = _f(row["VOL_ALPHA_0"])
            recs.append({"shape": shape, "study": study, "case": r["case"], "arm": r["arm"],
                         "N": r["N"], "h": 1.0 / r["N"], "H": _f(row.get("H")), "VOL_ALPHA_0": v0,
                         "VOL_EXACT": v_exact, "E_VOL_SIGNED_REL": (v0 - v_exact) / v_exact,
                         "E_VOL_REL": abs(v0 - v_exact) / v_exact})
    if not recs:
        note("T8 volume_fraction: no leiaSetFields.csv with VOL_ALPHA_0, table skipped")
        return False
    for s in sorted(sources):
        note(f"T8 exact volume, {s}")
    groups = [(s, a) for s in ("sphere", "ellipsoid") for a in ("quadratic", "distance")]
    for g in groups:
        sel = sorted([r for r in recs if (r["shape"], r["arm"]) == g], key=lambda r: r["N"])
        for r, p in zip(sel, orders([r["E_VOL_REL"] for r in sel], [r["h"] for r in sel])):
            r["O_E_VOL_REL"] = p
    recs.sort(key=lambda r: (groups.index((r["shape"], r["arm"])), r["N"]))
    write_csv(os.path.join(out, "volume_fraction.csv"),
              ["shape", "arm", "study", "case", "N", "h", "H", "VOL_ALPHA_0", "VOL_EXACT",
               "E_VOL_SIGNED_REL", "E_VOL_REL", "O_E_VOL_REL"], recs)
    by = {(r["shape"], r["arm"], r["N"]): r for r in recs}
    body = []
    for n in sorted({r["N"] for r in recs}):
        row = [f"${n}$"]
        for g in groups:
            r = by.get(g + (n,), {})
            row += [tex_num(r.get("E_VOL_REL")), tex_order(r.get("O_E_VOL_REL"))]
        body.append(row)
    write_tex(os.path.join(out, "volume_fraction.tex"), "rcccccccc",
              [["", r"\multicolumn{4}{c}{sphere}", r"\multicolumn{4}{c}{ellipsoid}"],
               ["", r"\multicolumn{2}{c}{quadratic}", r"\multicolumn{2}{c}{distance}",
                r"\multicolumn{2}{c}{quadratic}", r"\multicolumn{2}{c}{distance}"],
               ["$N$"] + [r"$E_v$", r"$\mathcal{O}$"] * 4], body,
              f"Studies: {CURV_SPHERE}, {CURV_ELLIPSOID}; file {INIT_CSV} (VOL_ALPHA_0) against "
              f"the exact volume ({'; '.join(sorted(sources))}); commits {git_commits(metas)}.",
              cmidrules=r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    return True


# ----------------------------------------------------------------------------- driver

# ----------------------------------------------------------------------------- T9, T10
# Per flow: the studies of the ladder. A later study adds rungs only; a rung that an earlier
# study has (the N = 64 control of the N = 256 studies) is not replaced.
# The shear ladder is the run with the wall treatment and exact inflow data (exactShearWall3D,
# exactShearWallN256; since 2026-12-01). The ladder with the unit-cube fit and zero-gradient
# face data (paperShearUnitCube3D, paperShearUnitCubeN256) is retracted as evidence: that
# configuration is unstable where the flow enters the domain, and its rung N = 256 is
# destroyed (shape error 2.44; retraction log 2026-12-01, STATUS 11.47 E2). The deformation
# flow has no flow through the boundary and keeps the unit-cube fit.
LADDER_STUDIES = (("shear flow", ("exactShearWall3D", "exactShearWallN256")),
                  ("deformation flow", ("paperDeformationUnitCube3D",
                                        "paperDeformationUnitCubeN256")))
PROFILE_ARM = {"quadraticSphere": "quadratic", "signedDistance": "distance"}


def _final_errors(case):
    rows = case_csv(case, SOLVER_CSV)
    last = last_row(rows, "E_GEOM_ALPHA_REL") if rows else None
    if last is None:
        return None
    ev = _f(last.get("E_VOL_ALPHA_REL"))
    return {"TIME": _f(last.get("TIME")), "E_GEOM_ALPHA_REL": _f(last.get("E_GEOM_ALPHA_REL")),
            "E_VOL_ALPHA_REL": abs(ev) if ev is not None else None}


def _grad_errors(case):
    """gradError.csv of workflow/scripts/sl_grad_error.py: the error of the fit gradient
    against the exact gradient at T, interface cells."""
    rows = case_csv(case, "gradError.csv")
    last = last_row(rows, "E_L1") if rows else None
    if last is None:
        return None
    return {"TIME": _f(last.get("TIME")), "E_L1": _f(last.get("E_L1")),
            "E_L2": _f(last.get("E_L2"))}


def table_advection_ladders(studies_dir, out):
    """T9: the shear and the deformation ladder with the unit-cube fit and the standard
    boundary data, arms: the quadratic level set and the signed distance (token PROFILE).
    Shape error E_GEOM_ALPHA_REL and volume error |E_VOL_ALPHA_REL| at T with the observed
    orders between consecutive rungs."""
    head = [["", r"\multicolumn{4}{c}{shape error $\Eg$}",
             r"\multicolumn{4}{c}{volume error $\Ev$}"],
            ["$N$", "quadratic", "order", "distance", "order",
             "quadratic", "order", "distance", "order"]]
    return _ladder_table(studies_dir, out, "advection_ladders", _final_errors,
                         ("E_GEOM_ALPHA_REL", "E_VOL_ALPHA_REL"), head)


def table_gradient_ladders(studies_dir, out):
    """T11: the same ladders, the error of the fit gradient against the exact gradient at
    T (gradError.csv, E_L1 and E_L2 over the interface cells) with the observed orders."""
    head = [["", r"\multicolumn{4}{c}{$\Egrad^{L_1}(\mathcal{I})$}",
             r"\multicolumn{4}{c}{$\Egrad^{L_2}(\mathcal{I})$}"],
            ["$N$", "quadratic", "order", "distance", "order",
             "quadratic", "order", "distance", "order"]]
    return _ladder_table(studies_dir, out, "gradient_ladders", _grad_errors,
                         ("E_L1", "E_L2"), head)


def _ladder_table(studies_dir, out, name, getter, keys, head):
    recs, metas, body = [], [], []
    for flow, studies in LADDER_STUDIES:
        arms, study_of = {}, {}
        for study in studies:
            for case in study_cases(studies_dir, study):
                tok, meta = load_params(case)
                n, end = n_cells(tok), _f(tok.get("END_TIME"))
                arm = PROFILE_ARM.get(str(tok.get("PROFILE")))
                fe = getter(case)
                if not n or arm is None or fe is None:
                    continue
                if end and abs(fe["TIME"] - end) > 1e-6 * end:
                    note(f"{_rel(case)}: not at END_TIME, skipped")
                    continue
                if n in arms.get(arm, {}):
                    continue
                metas.append(meta)
                arms.setdefault(arm, {})[n] = fe
                study_of[(arm, n)] = study
        if not arms:
            continue
        ns = sorted({n for a in arms.values() for n in a})
        body.append(block_header(9, flow))
        prev = {}
        for n in ns:
            row = [f"${n}$"]
            for key in keys:
                for arm in ("quadratic", "distance"):
                    e = arms.get(arm, {}).get(n, {}).get(key)
                    pe, pn = prev.get((arm, key), (None, None))
                    o = order(pe, e, 1.0 / pn, 1.0 / n) if pe and e and pn else None
                    row += [tex_num(e), tex_order(o)]
                    recs.append({"flow": flow, "study": study_of.get((arm, n), ""),
                                 "arm": arm, "N": n,
                                 "h": 1.0 / n, "metric": key, "value": e, "order": o})
                    if e:
                        prev[(arm, key)] = (e, n)
            body.append(row)
    if not recs:
        note(f"{name}: no data, table skipped")
        return False
    write_csv(os.path.join(out, f"{name}.csv"),
              ["flow", "study", "arm", "N", "h", "metric", "value", "order"], recs)
    write_tex(os.path.join(out, f"{name}.tex"), "rrrrrrrrr", head, body,
              f"studies {', '.join(s for _, ss in LADDER_STUDIES for s in ss)}; "
              f"commits {git_commits(metas)}",
              cmidrules=r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    return True


# The error against the EXACT field at T/2 and at T (endReference characteristic): the shear
# flow with the wall treatment and exact inflow data, the deformation flow with the
# unit-cube fit. Only the plain scheme (pointValue) enters.
EXACT_REF_STUDIES = (("shear flow", ("exactShearWall3D", "exactShearWallN256")),
                 ("deformation flow", ("exactDeformation3D",)))


def _half_and_final(case):
    """Shape error at the report time next to T/2 and at T of a run with the exact reference."""
    rows = case_csv(case, SOLVER_CSV)
    last = last_row(rows, "E_GEOM_ALPHA_REL") if rows else None
    if last is None:
        return None
    t_end = _f(last.get("TIME"))
    mid = [r for r in rows if _f(r.get("TIME")) is not None and _f(r.get("E_GEOM_ALPHA_REL")) is not None
           and abs(_f(r["TIME"]) - 0.5 * t_end) < 0.05 * t_end]
    if not mid:
        return None
    half = min(mid, key=lambda r: abs(_f(r["TIME"]) - 0.5 * t_end))
    return {"TIME": t_end, "T_HALF": _f(half["TIME"]), "E_HALF": _f(half["E_GEOM_ALPHA_REL"]),
            "E_FINAL": _f(last["E_GEOM_ALPHA_REL"])}


def table_exact_ladders(studies_dir, out):
    """T12: the shape error against the exact field at T/2 and at T with the observed orders,
    arms: the quadratic level set and the signed distance."""
    recs, metas, body = [], [], []
    for flow, studies in EXACT_REF_STUDIES:
        arms, study_of = {}, {}
        for study in studies:
            for case in study_cases(studies_dir, study):
                tok, meta = load_params(case)
                if str(tok.get("SL_SCHEME", "pointValue")) != "pointValue":
                    continue
                n, end = n_cells(tok), _f(tok.get("END_TIME"))
                arm = PROFILE_ARM.get(str(tok.get("PROFILE")))
                fe = _half_and_final(case)
                if not n or arm is None or fe is None:
                    continue
                if end and abs(fe["TIME"] - end) > 1e-6 * end:
                    note(f"{_rel(case)}: not at END_TIME, skipped")
                    continue
                if n in arms.get(arm, {}):
                    continue
                metas.append(meta)
                arms.setdefault(arm, {})[n] = fe
                study_of[(arm, n)] = study
        if not arms:
            continue
        ns = sorted({n for a in arms.values() for n in a})
        body.append(block_header(9, flow))
        prev = {}
        for n in ns:
            row = [f"${n}$"]
            for arm in ("quadratic", "distance"):
                for key in ("E_HALF", "E_FINAL"):
                    e = arms.get(arm, {}).get(n, {}).get(key)
                    pe, pn = prev.get((arm, key), (None, None))
                    o = order(pe, e, 1.0 / pn, 1.0 / n) if pe and e and pn else None
                    row += [tex_num(e), tex_order(o)]
                    recs.append({"flow": flow, "study": study_of.get((arm, n), ""), "arm": arm,
                                 "N": n, "h": 1.0 / n, "metric": key,
                                 "time": arms.get(arm, {}).get(n, {}).get(
                                     "T_HALF" if key == "E_HALF" else "TIME"),
                                 "value": e, "order": o})
                    if e:
                        prev[(arm, key)] = (e, n)
            body.append(row)
    if not recs:
        note("exact_ladders: no data, table skipped")
        return False
    write_csv(os.path.join(out, "exact_ladders.csv"),
              ["flow", "study", "arm", "N", "h", "metric", "time", "value", "order"], recs)
    head = [["", r"\multicolumn{4}{c}{quadratic level set}",
             r"\multicolumn{4}{c}{signed distance}"],
            ["$N$", r"$\Eg(T/2)$", "order", r"$\Eg(T)$", "order",
             r"$\Eg(T/2)$", "order", r"$\Eg(T)$", "order"]]
    write_tex(os.path.join(out, "exact_ladders.tex"), "rrrrrrrrr", head, body,
              f"studies {', '.join(s for _, ss in EXACT_REF_STUDIES for s in ss)}; "
              f"commits {git_commits(metas)}",
              cmidrules=r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}")
    return True


PROBE_STUDIES = ("paperRescaleProbeShear3D", "paperRescaleProbeDeformation3D",
                 "paperRescaleProbeRegion3D")


def table_rescaling_probe(studies_dir, out, end_time=0.75):
    """T10: one rescaling event at T/2 of the flows with the short period T = end_time,
    N = 64, unit-cube fit: shape error without the event and with it, for the region of the
    map (the band of 3 layers, or the whole domain) and its order. A negative result."""
    cell, metas, recs = {}, [], []
    for study in PROBE_STUDIES:
        flow = "deformation" if "Deformation" in study else "shear"
        for case in study_cases(studies_dir, study):
            tok, meta = load_params(case)
            end = _f(tok.get("END_TIME"))
            if end is None or abs(end - end_time) > 1e-9:
                continue
            arm = PROFILE_ARM.get(str(tok.get("PROFILE")))
            fe = _final_errors(case)
            if arm is None or fe is None:
                continue
            ev = rescale_events(tok)
            layers = int(_f(tok.get("SL_RESCALE_BAND_LAYERS")) or 3)
            order_ = str(tok.get("SL_RESCALE_ORDER", "second"))
            key = "none" if ev == 0 else f"{'band' if layers <= 3 else 'domain'}-{order_}"
            metas.append(meta)
            cell[(flow, arm, key)] = fe["E_GEOM_ALPHA_REL"]
            recs.append({"flow": flow, "study": study, "arm": arm, "END_TIME": end,
                         "events": ev, "bandLayers": layers, "order": order_, "variant": key,
                         "E_GEOM_ALPHA_REL": fe["E_GEOM_ALPHA_REL"],
                         "E_VOL_ALPHA_REL": fe["E_VOL_ALPHA_REL"]})
    if not recs:
        note("rescaling_probe: no data, table skipped")
        return False
    write_csv(os.path.join(out, "rescaling_probe.csv"),
              ["flow", "study", "arm", "END_TIME", "events", "bandLayers", "order", "variant",
               "E_GEOM_ALPHA_REL", "E_VOL_ALPHA_REL"], recs)
    cols = ("none", "band-first", "band-second", "domain-first", "domain-second")
    body = []
    for flow in ("shear", "deformation"):
        for arm in ("quadratic", "distance"):
            if not any((flow, arm, c) in cell for c in cols):
                continue
            body.append([flow, arm] + [tex_num(cell.get((flow, arm, c))) for c in cols])
    head = [["", "", "", r"\multicolumn{2}{c}{band of 3 layers}",
             r"\multicolumn{2}{c}{whole domain}"],
            ["flow", "level set", "no event", "first order", "second order",
             "first order", "second order"]]
    write_tex(os.path.join(out, "rescaling_probe.tex"), "llrrrrr", head, body,
              f"studies {', '.join(PROBE_STUDIES)}; commits {git_commits(metas)}",
              cmidrules=r"\cmidrule(lr){4-5}\cmidrule(lr){6-7}")
    return True



def make_all(studies_dir, out, history_rows=600, radius=None, axes=None, floor=ORDER_FLOOR,
             research=False):
    done = {
        "translation_exact": table_translation_exact(studies_dir, out),
        "rotation_dt": table_rotation_dt(studies_dir, out),
        "rotation_ladder": table_rotation_ladder(studies_dir, out),
    }
    # The rescaling studies are not part of the pre-print (supervisor, 2026-11-30); their
    # tables are written only with --research.
    if research:
        for name, study in RESCALE_STUDIES:
            done[name] = table_rescaling(studies_dir, out, name, study, history_rows)
        done["rescaling_probe"] = table_rescaling_probe(studies_dir, out)
    done["curvature_sphere"] = table_curvature(studies_dir, out, "curvature_sphere", CURV_SPHERE,
                                               "PROFILE", SPHERE_ARM, relative=True,
                                               floor=floor)
    done["curvature_ellipsoid"] = table_curvature(studies_dir, out, "curvature_ellipsoid",
                                                  CURV_ELLIPSOID, "PSI_SURFACE", ELLIPSOID_ARM,
                                                  relative=False, floor=floor)
    done["volume_fraction"] = table_volume_fraction(studies_dir, out, radius, axes)
    done["advection_ladders"] = table_advection_ladders(studies_dir, out)
    done["gradient_ladders"] = table_gradient_ladders(studies_dir, out)
    done["exact_ladders"] = table_exact_ladders(studies_dir, out)
    note("tables written: " + (", ".join(k for k, v in done.items() if v) or "none")
         + "; skipped: " + (", ".join(k for k, v in done.items() if not v) or "none"))
    return done


# ----------------------------------------------------------------------------- self-test

def _mk_case(root, study, case, index, tokens, files, nested=True, np_=1):
    d = os.path.join(root, study, f"{case}_{index:05d}")
    os.makedirs(d)
    tokens = {k: str(v) for k, v in tokens.items()}
    meta = ({"case": case, "mesh": "hex", "np": np_, "index": index, "gitCommit": "selftest000",
             "tokens": tokens} if nested else tokens)
    with open(os.path.join(d, "case_params.json"), "w") as fh:
        json.dump(meta, fh)
    for fname, (header, rows) in files.items():
        os.makedirs(os.path.dirname(os.path.join(d, fname)), exist_ok=True)
        with open(os.path.join(d, fname), "w") as fh:
            fh.write(",".join(header) + "\n")
            for r in rows:
                fh.write(",".join(repr(float(x)) if isinstance(x, float) else str(x) for x in r) + "\n")
    return d


PSI_HEADER = ["TIME", "H", "N_INTERFACE", "E_L1", "E_L2", "E_ALL_L1", "E_ALL_L2", "E_ALL_MAX",
              "E_WALL_L1", "E_WALL_L2"]
CURV_HEADER = ["MODEL", "FOOT_POINT", "N_ACTIVE_FACES", "DELTA_X", "KAPPA_EXACT", "E_L1", "E_L2",
               "E_LINF", "E_L2_FORCEW", "N_ZERO_FACES", "N_FOOT_FAIL"]
SOLVER_HEADER = ["TIME", "DELTA_X", "L_INF_E_PSI", "E_VOL_ALPHA", "E_VOL_ALPHA_REL",
                 "E_VOL_ALPHA_SIGNED", "E_VOL_ALPHA_SIGNED_REL", "E_GEOM_ALPHA",
                 "E_GEOM_ALPHA_REL", "E_BOUND_ALPHA", "ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME",
                 "MAX_CFL", "MAX_ABS_SUM_VOL_FLUXES"]
GRAD_HEADER = ["TIME", "MAX_DELTA_X", "MEAN_DELTA_X", "E_MAX_GRAD_PSI", "E_MEAN_GRAD_PSI",
               "E_NARROW_MAX_GRAD_PSI", "E_NARROW_MEAN_GRAD_PSI", "E_L1_GRAD_PSI",
               "E_L2_GRAD_PSI", "E_NARROW_L1_GRAD_PSI", "E_NARROW_L2_GRAD_PSI",
               "MAX_MAG_GRAD_PSI", "MEAN_MAG_GRAD_PSI", "NARROW_MAX_MAG_GRAD_PSI",
               "NARROW_MEAN_MAG_GRAD_PSI", "MIN_MAG_GRAD_PSI", "NARROW_MIN_MAG_GRAD_PSI",
               "NARROW_MIN_R", "NARROW_MEAN_R", "NARROW_MAX_R"]


def _synthetic_tree(root, drop=()):
    """Errors with known orders: psi in the rotation second order in dt and in h; shape
    second order, volume third order; curvature second order (distance arms)."""
    two_pi = 2 * math.pi
    # T1, nested (serial) and flat (np4) parameter files
    for study, ranks, nested in (("paperTranslationExact3Dserial", 1, True),
                                 ("paperTranslationExact3Dnp4", 4, False)):
        for i, n in enumerate((32, 64)):
            e = 2.0e-10 * n / 32
            _mk_case(root, study, "3Dtranslation", i, {"N_CELLS": n, "END_TIME": 1.6, "CFL": 0.5},
                     {PSI_CSV: (PSI_HEADER, [[1.6, 1.0 / n, 0, float("nan"), float("nan"), e,
                                              1.5 * e, 7 * e, e, 1.4 * e]])},
                     nested=nested, np_=ranks)
    # T2: E = a dt^2 in units of h; the baseline first order in the wall cells
    for study, wall_order in ((ROT_DT_STUDY, 2), (ROT_DT_GAUSS, 1), (ROT_DT_BASELINE, 1)):
        for i, steps in enumerate((1600, 3200, 6400)):
            dt = two_pi / steps
            e = 16.8 * dt ** 2
            w = 18.0 * dt ** 2 if wall_order == 2 else 2.4 * dt
            _mk_case(root, study, "3DsphereRotation", i,
                     {"N_CELLS": 128, "DELTA_T": repr(dt), "END_TIME": repr(two_pi)},
                     {PSI_CSV: (PSI_HEADER, [[two_pi, 1 / 128, 9000, e, 1.15 * e, 2 * e, 2.2 * e,
                                              7 * e, w, 1.3 * w]])})
    # T3: absolute error b h^2 -> E (in h) = b h
    for study, n in zip(ROT_LADDER, (72, 102, 144)):
        h = 1.0 / n
        _mk_case(root, study, "3DsphereRotation", 0,
                 {"N_CELLS": n, "DELTA_T": repr(two_pi / (1600 * n / 128)),
                  "END_TIME": repr(two_pi)},
                 {PSI_CSV: (PSI_HEADER, [[two_pi, h, 5000, 0.03 * h, 0.035 * h, 0.06 * h,
                                          0.07 * h, 0.2 * h, 0.032 * h, 0.04 * h]])})
    # T4, T5: three arms x three rungs; one arm rendered twice, one run unfinished
    for name, study in RESCALE_STUDIES:
        index = 0
        for ev in (0, 1, 2):
            for n in (32, 64, 128):
                h, end = 1.0 / n, 3.0
                steps = 4 * n
                t = np.linspace(end / steps, end, steps)
                grad = 0.3 * h / 0.15 + 0.4 * np.sin(math.pi * t / end) ** 2 * (32.0 / n)
                for te in event_times(ev, end):
                    grad = np.where(t >= te - 1e-12, grad * 0.2, grad)
                if name == "deformation" and ev == 2 and n == 128:
                    t, grad = t[: steps // 2], grad[: steps // 2]       # an unfinished run
                srows = [[float(tt), h, 0.0, 0.0, 0.7 * h ** 3 * (1 + 0.1 * ev) * tt / end, 0.0,
                          0.0, 0.0, 3.0 * h ** 2 * (1 + 0.05 * ev) * tt / end, 0.0, 1.0, 1.0, 0.3,
                          0.0] for tt in t]
                grows = []
                for tt, g in zip(t, grad):
                    row = [0.0] * len(GRAD_HEADER)
                    row[0] = float(tt)
                    row[GRAD_HEADER.index("E_NARROW_L1_GRAD_PSI")] = float(g)
                    row[GRAD_HEADER.index("E_NARROW_L2_GRAD_PSI")] = float(1.2 * g)
                    row[GRAD_HEADER.index("NARROW_MIN_MAG_GRAD_PSI")] = float(1 - 2 * g)
                    row[GRAD_HEADER.index("NARROW_MAX_MAG_GRAD_PSI")] = float(1 + 2 * g)
                    grows.append(row)
                copies = 2 if (ev == 0 and n == 32) else 1               # an inert axis
                for _ in range(copies):
                    _mk_case(root, study, "3D" + name, index,
                             {"N_CELLS": n, "END_TIME": end, "CFL": 0.3,
                              "SL_SOURCE": "scheduledRescaling", "SL_RESCALE_EVENTS": ev,
                              "PROFILE": "quadraticSphere"},
                             {SOLVER_CSV: (SOLVER_HEADER, srows), GRAD_CSV: (GRAD_HEADER, grows)},
                             np_=16)
                    index += 1
    # T6-T8
    r_sph, axes = 0.15, DEFAULT_AXES
    v_sph = 4 / 3 * math.pi * r_sph ** 3
    v_ell = 4 / 3 * math.pi * axes[0] * axes[1] * axes[2]
    for study, case, token, amap, vol, kref in (
            (CURV_SPHERE, "3Ddeformation", "PROFILE", SPHERE_ARM, v_sph, 2 / r_sph),
            (CURV_ELLIPSOID, "ellipsoidDroplet3D", "PSI_SURFACE", ELLIPSOID_ARM, v_ell, 13.1)):
        if study in drop:
            continue
        index = 0
        for value, arm in amap.items():
            for n in (32, 50, 80, 128):
                h = 1.0 / n
                rows = []
                for model, foot in (("quadraticCellCentre", 0), ("solverFootEvalFace", 0),
                                    ("solverCellCentreInverse", 1),
                                    ("solverCellCentreInverseNoK", 1)):
                    if arm == "quadratic" and model == "solverFootEvalFace":
                        e = 3.0e-9
                    else:
                        e = 900.0 * h ** 2
                    rows.append([model, foot, 6 * n * n // 10, h, kref, e, 1.2 * e, 5 * e,
                                 1.1 * e, 0, 0])
                tokens = {"N_CELLS": n, token: value}
                files = {CURV_CSV: (CURV_HEADER, rows),
                         INIT_CSV: (["H", "VOL_ALPHA_0"], [[h, vol * (1 - 0.8 * h ** 2)]])}
                if study == CURV_ELLIPSOID:
                    files["system/fvSolution"] = (
                        ["levelSet { implicitSurface { type x; center (0.35 0.35 0.35); "
                         "axes (0.21 0.15 0.107); } }"], [])
                _mk_case(root, study, case, index, tokens, files)
                index += 1


def _check_tex(path):
    text = open(path).read()
    assert text.count("\\begin{tabular}") == 1 and text.count("\\end{tabular}") == 1, path
    assert "\\toprule" in text and "\\bottomrule" in text, path
    widths = {ln.count("&") + sum(int(m) - 1 for m in re.findall(r"\\multicolumn\{(\d+)\}", ln))
              for ln in text.splitlines() if ln.rstrip().endswith("\\\\")}
    assert len(widths) == 1, f"{path}: rows of different width {widths}"
    assert "nan" not in text.lower().replace("\\nabla", ""), path


def _col(path, key, **where):
    out = []
    for r in read_csv(path):
        if all(r.get(k) == str(v) for k, v in where.items()):
            out.append(_f(r.get(key)))
    return out


def self_test(out=None, history_rows=600):
    tmp = tempfile.mkdtemp(prefix="slAmrSelfTest_")
    try:
        studies = os.path.join(tmp, "studies", "slAmr")
        _synthetic_tree(studies)
        tables = out or os.path.join(tmp, "tables")
        done = make_all(studies, tables, history_rows, research=True)
        # the synthetic tree has no unit-cube ladder and no rescaling probe studies (T9, T10)
        core = {k: v for k, v in done.items() if k not in ("advection_ladders", "gradient_ladders", "exact_ladders", "rescaling_probe")}
        assert all(core.values()), f"a table was skipped on the full tree: {done}"
        names = ["translation_exact", "rotation_dt", "rotation_ladder", "shear", "deformation",
                 "curvature_sphere", "curvature_ellipsoid", "volume_fraction"]
        for n in names:
            for ext in ("csv", "tex"):
                assert os.path.isfile(os.path.join(tables, f"{n}.{ext}")), f"{n}.{ext} missing"
            _check_tex(os.path.join(tables, f"{n}.tex"))
        p = lambda n: os.path.join(tables, n)  # noqa: E731
        close = lambda xs, v: all(x is not None and abs(x - v) < 1e-9 for x in xs)  # noqa: E731
        # formatting
        assert tex_num(1.234e-4) == r"$1.23\times10^{-4}$" and tex_num(9.999e-5) == r"$1.00\times10^{-4}$"
        assert tex_num(None) == EMDASH and tex_order(None) == EMDASH and tex_order(1.987) == "$1.99$"
        # T1: four rows, ranks from the study name, flat and nested parameter files
        assert _col(p("translation_exact.csv"), "ranks") == [1.0, 4.0, 1.0, 4.0]
        assert "mathcal{O}" not in open(p("translation_exact.tex")).read()
        # T2: order 2 in dt for the method; the baseline's wall cells order 1; steps
        assert close(_col(p("rotation_dt.csv"), "O_E_L1", study=ROT_DT_STUDY)[1:], 2.0)
        assert close(_col(p("rotation_dt.csv"), "O_E_WALL_L1", study=ROT_DT_BASELINE)[1:], 1.0)
        assert _col(p("rotation_dt.csv"), "steps", study=ROT_DT_STUDY) == [1600, 3200, 6400]
        t2 = open(p("rotation_dt.tex")).read()
        assert "standard boundary data" in t2 and r"$2\pi/1600$" in t2
        assert t2.count("\\emph{") == 3                 # the three blocks
        # T3: absolute errors second order in h
        for key in ("O_ABS_E_L1", "O_ABS_E_L2", "O_ABS_E_WALL_L1"):
            assert close(_col(p("rotation_ladder.csv"), key)[1:], 2.0), key
        # T4/T5: orders, the duplicate reported once, the unfinished run crossed
        for name in ("shear", "deformation"):
            rows = read_csv(p(f"{name}.csv"))
            assert len(rows) == 9, (name, len(rows))
            assert close(_col(p(f"{name}.csv"), "O_E_GEOM_ALPHA_REL", arm="none")[1:], 2.0)
            assert close(_col(p(f"{name}.csv"), "O_E_VOL_ALPHA_REL", arm="once")[1:], 3.0)
            drops = _col(p(f"{name}.csv"), "EVENT_DROP_1", arm="once")
            assert all(d is not None and 4.5 < d < 5.5 for d in drops), drops
            hist = read_csv(p(f"{name}_gradient_history.csv"))
            assert list(hist[0].keys()) == ["TIME", "none", "once", "twice"]
            assert len(hist) <= history_rows + 40
        assert CROSS in open(p("deformation.tex")).read()
        assert CROSS not in open(p("shear.tex")).read()
        assert _col(p("deformation.csv"), "complete", arm="twice", N=128) == [0.0]
        assert _col(p("deformation.csv"), "O_E_GEOM_ALPHA_REL", arm="twice", N=128) == [None]
        # the unfinished arm leaves nan in the history, which pgfplots skips
        assert any(r["twice"] == "nan" for r in read_csv(p("deformation_gradient_history.csv")))
        # T6/T7: relative for the sphere, absolute for the ellipsoid, the right rows
        assert close(_col(p("curvature_sphere.csv"), "O_E_L2", arm="distance")[1:], 2.0)
        # the quadratic arm is at round-off: no order
        assert _col(p("curvature_sphere.csv"), "O_E_L2", arm="quadratic") == [None] * 4
        assert _col(p("curvature_ellipsoid.csv"), "AT_FLOOR", arm="quadratic") == [1.0] * 4
        assert close(_col(p("curvature_sphere.csv"), "E_L1_REL", arm="quadratic"), 3.0e-9 * 0.15 / 2)
        assert set(r["MODEL"] for r in read_csv(p("curvature_ellipsoid.csv"))) == {
            "solverFootEvalFace", "solverCellCentreInverse"}
        assert tex_num(900.0 / 128 ** 2) in open(p("curvature_ellipsoid.tex")).read()
        # T8: second order, the ellipsoid axes from the rendered fvSolution
        assert close(_col(p("volume_fraction.csv"), "O_E_VOL_REL", shape="ellipsoid",
                          arm="distance")[1:], 2.0)
        assert len(read_csv(p("volume_fraction.csv"))) == 16
        # old-style arms: SL_SOURCE none / SL_RESCALE_TIMES
        assert rescale_events({"SL_SOURCE": "none", "SL_RESCALE_EVENTS": "2"}) == 0
        assert rescale_events({"SL_SOURCE": "rescalingAtTimes", "SL_RESCALE_TIMES": "(1.0 2.0)"}) == 2
        assert rescale_events({"SL_SOURCE": "scheduledRescaling", "SL_RESCALE_EVENTS": "1"}) == 1
        # missing studies: the tables are skipped, the others are written, T8 is partial
        studies2 = os.path.join(tmp, "studies2", "slAmr")
        _synthetic_tree(studies2, drop=(CURV_ELLIPSOID,))
        shutil.rmtree(os.path.join(studies2, ROT_DT_BASELINE))
        shutil.rmtree(os.path.join(studies2, "paperTranslationExact3Dnp4"))
        shutil.rmtree(os.path.join(studies2, "paperShear3D"))
        tables2 = os.path.join(tmp, "tables2")
        done2 = make_all(studies2, tables2, history_rows=100, research=True)
        hist2 = read_csv(os.path.join(tables2, "deformation_gradient_history.csv"))
        assert len(hist2) <= 140, len(hist2)          # thinned, the rows at the events kept
        e_once = [_f(r["once"]) for r in hist2]
        assert max(a / b for a, b in zip(e_once[:-1], e_once[1:])) > 4.5
        assert not done2["curvature_ellipsoid"] and not done2["shear"], done2
        assert not os.path.exists(os.path.join(tables2, "shear.tex"))
        assert not os.path.exists(os.path.join(tables2, "shear_gradient_history.csv"))
        assert done2["volume_fraction"] and done2["rotation_dt"] and done2["translation_exact"]
        assert "standard boundary data" not in open(os.path.join(tables2, "rotation_dt.tex")).read()
        _check_tex(os.path.join(tables2, "volume_fraction.tex"))
        assert EMDASH in open(os.path.join(tables2, "volume_fraction.tex")).read()
        # an empty studies folder: nothing is written, nothing fails
        done3 = make_all(os.path.join(tmp, "nothing"), os.path.join(tmp, "tables3"))
        assert not any(done3.values())
        print("SELF-TEST PASS: 8 tables, 2 histories, orders, skips"
              + (f"; tables kept in {out}" if out else ""))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--studies-dir", default=os.path.join("studies", "slAmr"))
    ap.add_argument("--out", default=None, help=f"output folder (default {_DEFAULT_OUT})")
    ap.add_argument("--history-rows", type=int, default=600,
                    help="rows of the gradient histories after thinning (default 600)")
    ap.add_argument("--sphere-radius", type=float, default=None,
                    help="radius for the exact volume of T8 (default: tokens, the rendered case, 0.15)")
    ap.add_argument("--ellipsoid-axes", type=float, nargs=3, default=None, metavar=("A", "B", "C"),
                    help="half-axes for the exact volume of T8 (default: tokens, the rendered "
                         "case, 0.21 0.15 0.107)")
    ap.add_argument("--order-floor", type=float, default=ORDER_FLOOR,
                    help="relative curvature error below which no order is given (default 1e-6)")
    ap.add_argument("--research", action="store_true",
                    help="also write the tables of the rescaling studies (not in the pre-print)")
    ap.add_argument("--self-test", action="store_true",
                    help="run every table on a synthetic studies tree in a temporary folder")
    a = ap.parse_args()
    if a.self_test:
        self_test(a.out, a.history_rows)
        return
    make_all(a.studies_dir, a.out or _DEFAULT_OUT, a.history_rows, a.sphere_radius,
             a.ellipsoid_axes, a.order_floor, research=a.research)


if __name__ == "__main__":
    main()
