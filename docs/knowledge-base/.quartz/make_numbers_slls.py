#!/usr/bin/env python3
"""Writes docs/knowledge-base/numbers/slls.csv: the numbers of the semi-Lagrangian level set that sessions quote most.

    python3 docs/knowledge-base/.quartz/make_numbers_slls.py        (from the repository root; writes the whole file)

One value for each row, read from the curated files of docs/sl-amr. The values that exist only in a table of STATUS.md are
in the list STATUS_ROWS below, with the item that holds them. Standard library only. Change this script, never the csv.
Two normalizations of the shape error exist, and they differ by up to a factor of 2 at T/2:
  "shape error over V0"  sum |alpha - alpha_exact| V_c / V0, V0 = 4/3 pi 0.15^3 (cfl_errors.csv; the form of the VOF papers)
  "shape error"          the same sum over the volume of the reference on the same mesh and instant (tables of the pre-print)
"""
import csv
import math
import os
import re

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
DATA = "docs/sl-amr/sl-amr-article/data/"
T1, T2, TOL = DATA + "tables/", DATA + "tables-v2/", DATA + "tolerance/"
CFL = "docs/sl-amr/rotating-frame/data/cfl_errors.csv"
QUADRIC = "docs/sl-amr/rotating-frame/data/quadric_roots_ladder.txt"
OUT = "docs/knowledge-base/numbers/slls.csv"
HEAD = ["quantity", "value", "unit", "case", "mesh", "config", "date", "source"]

ONE = "SLLS, one configuration"
PLAIN = ONE + ", plain transport"
EARLIER = "SLLS, earlier configuration (locator gradientLine, band without travel)"
SHEAR, DEFO = "reversed shear 3D", "reversed deformation 3D"
TURNED = "reversed deformation 3D in the turning frame"
REST, TRANS, BUBBLE = "droplet at rest 3D", "translating droplet 3D", "rising bubble 3D, case A"
OSC10, OSC05 = "oscillating droplet 3D, amplitude 10 %", "oscillating droplet 3D, amplitude 5 %"
rows = []


def add(quantity, value, unit, case, n, config, date, source):
    if value in ("", None):
        return
    mesh = n if isinstance(n, str) and not n.isdigit() else f"N {int(n)}"
    rows.append([quantity, value if isinstance(value, str) else f"{value:.4g}", unit, case, mesh, config, date, source])


def read(path):
    with open(os.path.join(ROOT, path), encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def short(x, digits=4):
    return f"{float(x):.{digits}g}"


def order(e1, e2, n1, n2):
    return f"{math.log(float(e1) / float(e2)) / math.log(float(n2) / float(n1)):.2f}"


# ---------------------------------------------------------------- (a) kinematic ladders
def cfl():
    flow = {"shear": SHEAR, "deformation": DEFO, "turned": TURNED}
    last = {}
    for r in read(CFL):
        if r["CFL"] == "0.6":    # between the other two; read the file
            continue
        case, at, n = flow[r["FLOW"]], r["INSTANT"], r["N_CELLS"]
        conf = f"{PLAIN}, CFL {r['CFL']}"
        add(f"shape error over V0 at {at}", short(r["SHAPE_OVER_V0"]), "1", case, n, conf, "2026-12-29", CFL)
        if at == "T" or r["CFL"] == "0.3":
            add(f"volume error over V0 at {at} (signed)", short(r["VOLUME_OVER_V0"]), "1", case, n, conf, "2026-12-29", CFL)
        k = (case, at, r["CFL"])
        if k in last:
            add(f"order of the shape error over V0 at {at}", order(last[k][1], r["SHAPE_OVER_V0"], last[k][0], n), "1",
                case, f"N {last[k][0]} to {n}", conf, "2026-12-29", CFL)
        last[k] = (n, r["SHAPE_OVER_V0"])
        if at == "T" and r["CFL"] == "0.3":
            add("run time", short(r["SECONDS_16_RANKS"]), "s", case, n, conf + f", 16 ranks, {r['STEPS']} steps", "2026-12-29", CFL)


def ladders():
    src, last = T1 + "kinematic_ladders.csv", {}
    for r in read(src):
        case, n = (SHEAR if r["flow"].startswith("shear") else DEFO), int(r["N"])
        conf = PLAIN + ", CFL 0.3"
        if n == 256:   # these two runs have an older class for the wall cells (STATUS 11.56 item 1)
            conf = f"SLLS, older wall class ({r['study']}), plain transport, CFL 0.3"
        for q, k in (("shape error at T/2", "half"), ("shape error at T", "final"), ("volume error at T (absolute)", "vol")):
            add(q, short(r[k]), "1", case, n, conf, "2026-12-31", src)
            if (case, k) in last:
                m, e = last[case, k]
                add("order of the " + q.replace(" (absolute)", ""), order(e, r[k], m, n), "1", case, f"N {m} to {n}", conf, "2026-12-31", src)
            last[case, k] = (n, r[k])


def rotation():
    src, last = T1 + "rotation_ladder.csv", None
    case = "rotation 3D, one turn, step refined with the mesh"
    for r in read(src):
        for q, k in (("level-set error at T, L1, interface cells", "ABS_E_L1"), ("level-set error at T, L2, interface cells", "ABS_E_L2"),
                     ("level-set error at T, L1, wall cells", "ABS_E_WALL_L1")):
            add(q, short(r[k]), "length", case, r["N"], PLAIN, "2026-12-31", src)
            if last:
                add("order of the " + q, order(last[k], r[k], last["N"], r["N"]) if "L1" in q else "", "1", case, f"N {last['N']} to {r['N']}", PLAIN, "2026-12-31", src)
        last = r
    src = T1 + "rotation_dt.csv"
    conf = {"the method": PLAIN, "Gauss gradient in the departure point": "SLLS, foot integrator taylor (Gauss gradient)",
            "standard boundary data, Gauss gradient": "SLLS, foot integrator taylor, standard boundary data"}
    for r in read(src):
        case = f"rotation 3D, one turn, fixed mesh, {r['steps']} steps"
        c = conf[r["boundary_data"]]
        d = "2026-12-31" if c == PLAIN else "2026-11-26"
        add("level-set error at T, L1, interface cells", short(r["E_L1"]), "h", case, r["N"], c, d, src)
        if r["O_E_L1"]:
            add("order in time of the level-set error at T, L1, interface cells", f"{float(r['O_E_L1']):.2f}", "1", case, r["N"], c, d, src)
    # shape and volume error of the rotation: the block of the arm detrixheAslam (the phase indicator of the method)
    txt = open(os.path.join(ROOT, QUADRIC), encoding="utf-8").read().split("== rotation:")[1]
    m = re.search(r"detrixheAslam\s+T\s+t = [^|]*\| shape (.*?) \| order (.*?) \| volume (.*)", txt)
    shape, vol, ns = m.group(1).split(), m.group(3).split(), (72, 102, 144)
    case = "rotation 3D, one turn, step refined with the mesh"
    for i, n in enumerate(ns):
        add("shape error over V0 at T", short(shape[i]), "1", case, n, PLAIN, "2026-12-30", QUADRIC)
        add("volume error over V0 at T (signed)", short(vol[i]), "1", case, n, PLAIN, "2026-12-30", QUADRIC)
        if i:
            add("order of the shape error over V0 at T", order(shape[i - 1], shape[i], ns[i - 1], n), "1", case,
                f"N {ns[i - 1]} to {n}", PLAIN, "2026-12-30", QUADRIC)


def number(s):
    m = re.search(r"([-+]?[\d.]+)(?:\\times10\^\{(-?\d+)\})?", s)
    return f"{float(m.group(1)) * 10 ** int(m.group(2) or 0):.4g}"


def translation():
    src = T2 + "amr_translation.tex"
    last = {}
    for line in open(os.path.join(ROOT, src), encoding="utf-8"):
        c = [x.strip() for x in line.rstrip("\\\n ").split("&")]
        if len(c) != 6 or c[1] not in ("uniform", "adapted"):
            continue
        n, case = re.sub(r"\D", "", c[0]), f"translation 3D, {c[1]} mesh"
        for q, k in (("shape error at T/2", 2), ("shape error at T", 3), ("volume error at T (absolute)", 4)):
            v = number(c[k])
            add(q, v, "1", case, n, PLAIN, "2026-12-31", src)
            if k < 4 and (case, k) in last:
                m, e = last[case, k]
                add("order of the " + q, order(e, v, m, n), "1", case, f"N {m} to {n}", PLAIN, "2026-12-31", src)
            last[case, k] = (n, v)
        add("cells of the adapted mesh over the uniform mesh" if c[1] == "adapted" else "", number(c[5]) if c[1] == "adapted" else "", "1",
            case, n, PLAIN, "2026-12-31", src)
    src = T1 + "translation_exact.csv"
    for r in read(src):
        if r["ranks"] != "1":    # equal in five digits
            continue
        add("level-set error at T, L2, all cells", short(r["E_ALL_L2"]), "h", "translation 3D of a quadratic (exact gate)", r["N"],
            PLAIN + ", 1 rank", "2026-12-31", src)


def amr_deformation():
    src = T1 + "amr_deformation.csv"
    for r in read(src):
        if r["mesh"] != "coarsening":
            continue
        for q, k in (("shape error at T/2", "half"), ("shape error at T", "final"), ("shape error at T/2, adapted over uniform", "half_ratio"),
                     ("shape error at T, adapted over uniform", "final_ratio"), ("cells of the adapted mesh over the uniform mesh", "cells_fraction")):
            add(q, short(r[k]), "1", DEFO + ", adapted mesh", r["N_f"], PLAIN, "2026-12-31", src)


def static():
    src = T1 + "static_geometry.csv"
    for r in read(src):
        case = f"static {r['shape']} 3D"
        for q, k in (("relative curvature error, L2", "E_L2_REL"), ("volume error", "E_VOL")):
            add(q, short(r[k]), "1", case, r["N"], ONE, "2026-12-31", src)


# ---------------------------------------------------------------- (b) two-phase cases
COLS = (("decay rate", "oscDampingRate", "1/s"), ("period over the period of Lamb, minus 1", "periodVsLamb", "1"),
        ("L2 velocity at the end", "oscL2MagU", "m/s"), ("L2 velocity error at the end", "l2MagUPrime", "m/s"),
        ("shape error of the droplet", "shapeError", "1"), ("pressure jump error", "pressureJumpError", "1"),
        ("volume error at the end", "volumeError", "1"), ("cells", "cells", "1"))


def droplets():
    for name, case in (("stationary", REST), ("translating", TRANS), ("oscillating", OSC10), ("oscillating05", OSC05)):
        new = {(r["mesh"], r["N"]) for r in read(T2 + f"droplets_{name}.csv")}
        for path, conf, date in ((T2, ONE, "2026-12-31"), (T1, EARLIER, "2026-12-28")):
            for r in read(path + f"droplets_{name}.csv"):
                if path == T1 and (r["mesh"], r["N"]) in new:
                    continue    # the one configuration has this mesh
                for q, k, unit in COLS:
                    if r.get(k):
                        add(q, short(r[k]), unit, f"{case}, {r['mesh']} mesh", r["N"], conf, date, path + f"droplets_{name}.csv")


def comparison():
    src = T2 + "comparison_numbers.csv"
    case = {"stat": REST, "trans": TRANS, "osc10": OSC10, "osc05": OSC05, "bubble": BUBBLE}
    solver = {"slls": ONE, "bas": "Basilisk", "ifh": "interFlow, height functions, 0.23 of the common step"}
    for r in read(src):
        s, c = r["RUN"].split("_")
        q, unit = r["QUANTITY"], "m/s"
        m = re.fullmatch(r"(max|L2)_(\d+)ms", q)
        if m:
            q = ("largest velocity" if m.group(1) == "max" else "L2 velocity") + (" error" if c == "trans" else "") + f" at {m.group(2)} ms"
        elif q == "decay_rate":
            q, unit = "decay rate", "1/s"
        elif q == "rise_error":
            q, unit = "error of the rise velocity at t = 3", "%"
        elif q == "volume_error":
            q, unit = "largest volume error", "%"
        else:
            continue
        conf = "interFlow" if (s, c) == ("ifh", "bubble") else solver[s]
        if (s, c) == ("slls", "trans"):    # equal in every digit to data/tables: the uniform run p2TransUniN80 had not ended
            conf = EARLIER
        add(q, str(float(r["VALUE"]) + 0.0), unit, case[c] + " (comparison of three solvers)", "64" if c == "bubble" else "80", conf,
            "2026-12-31" if s == "slls" else "2026-12-28", src)


def bubble():
    src = T2 + "one_configuration_bubble.csv"
    cols = (("error of the rise velocity at t = 1", "rise1"), ("error of the rise velocity at t = 3", "rise3"),
            ("error of the center of mass at t = 3", "center3"),
            ("error of the sphericity at t = 3", "sphericity3"),
            ("largest volume error", "volume_largest"))
    for r in read(src):
        for q, k in cols:
            add(q, r[k], "%", BUBBLE, r["N"], ONE, "2026-12-31", src)


def variants():
    src = T1 + "momentum_variants.csv"
    for r in read(src):
        if r["table"] != "decay" or r["scheme"] == "two-gradients" or (r["flux_correction"] == "yes" and r["scheme"] == "upwind" and r["N"] != "136"):
            continue
        conf = (EARLIER if r["flux_correction"] == "yes" else "SLLS, earlier configuration, no flux correction") + f", momentum {r['scheme']}"
        add("decay rate", r["value"], "1/s", (OSC10 if r["row"] == "10" else OSC05) + ", adapted mesh", r["N"], conf, "2026-12-28", src)


def runs():
    src = T2 + "one_configuration_runs.csv"
    kind = {"Bubble": BUBBLE, "Osc05": OSC05, "Osc10": OSC10, "Stat": REST, "Trans": TRANS}
    for r in read(src):
        if r["state"] != "COMPLETED":
            continue
        m = re.match(r"p2(Bubble|Osc05|Osc10|Stat|Trans)(Amr|Uni|A)N(\d+)(Bin)?(T100)?$", r["study"])
        if not m:           # a tolerance study: its values are in tolerance()
            continue
        case = kind[m.group(1)] + {"Amr": ", adapted mesh", "Uni": ", uniform mesh", "A": ""}[m.group(2)]
        conf = f"{ONE}, {r['ranks']} ranks, {r['steps']} steps"
        add("run time", r["execution_time_s"], "s", case, m.group(3), conf, "2026-12-31", src)


# ---------------------------------------------------------------- (d) tolerance of the pressure solver, droplet at rest
def tolerance():
    for tol, tmax in (("1e-09", 0.1), ("1e-11", 1.0), ("1e-13", 1.0)):
        src = TOL + f"rest_N60_tol{tol}.txt"
        s = [[float(x) for x in l.split()] for l in open(os.path.join(ROOT, src), encoding="utf-8") if l.strip()]
        for a, b in ((0.02, 0.1), (0.1, 0.2), (0.9, 1.0)):
            w = [r for r in s if a <= r[0] <= b]
            if b > tmax or not w:
                continue
            for q, k in (("largest velocity", 1), ("L2 velocity", 2)):
                add(f"{q}, mean of the stored steps from {a * 1e3:.0f} to {b * 1e3:.0f} ms", sum(r[k] for r in w) / len(w), "m/s",
                    REST + ", adapted mesh, tolerance study", "60", f"SLLS, pressure tolerance {tol}", "2026-12-31", src)


# ---------------------------------------------------------------- values that only a table of STATUS.md holds
US = "core-microseconds"
STATUS_ROWS = []


def status(source, date, *lines):
    STATUS_ROWS.extend((*l, date, source) for l in lines)


_c = "cost for each cell and step"
status("STATUS 11.49 item 212", "2026-12-31",
       (_c, "2.7", US, DEFO, 32, PLAIN + ", 8 ranks; includes the diagnostics of the test"),
       (_c, "2.5", US, DEFO, 64, PLAIN + ", 8 ranks; includes the diagnostics of the test"),
       (_c, "12.8", US, DEFO, 32, "SLLS with the velocity extension, 8 ranks"),
       (_c, "14.6", US, DEFO, 64, "SLLS with the velocity extension, 8 ranks"),
       (_c, "28.7", US, TURNED, 32, PLAIN + ", 16 ranks; INCLUDES the exact inflow data of the test, not a cost of the method"),
       (_c, "17.1", US, TURNED, 64, PLAIN + ", 16 ranks; INCLUDES the exact inflow data of the test, not a cost of the method"),
       (_c, "7.1", US, TURNED, 128, PLAIN + ", 16 ranks; INCLUDES the exact inflow data of the test, not a cost of the method"),
       (_c, "1.35", US, TURNED, 128, "interFlow plicRDF, 16 ranks"),
       (_c, "0.67", US, TURNED, 128, "interFlow isoAlpha (isoAdvector), 16 ranks"),
       ("cost of the velocity extension for each band cell and step", "42", US, DEFO, 64, "SLLS with the velocity extension, 8 ranks"),
       ("run time", "84", "s", DEFO, 64, PLAIN + ", 8 ranks"),
       ("run time", "500", "s", DEFO, 64, "SLLS with the velocity extension, 8 ranks"))
status("STATUS 11.53 item 13", "2026-12-31",
       (_c, "2.42", US, DEFO + ", first 300 steps", 64, PLAIN + ", diagnostics in every step, 8 ranks"),
       (_c, "1.70", US, DEFO + ", first 300 steps", 64, PLAIN + ", diagnostics at write times, 8 ranks"),
       (_c, "13.79", US, DEFO + ", first 300 steps", 64, "SLLS with the velocity extension and the carried foot point, diagnostics in every step, 8 ranks"),
       (_c, "13.56", US, DEFO + ", first 300 steps", 64, "SLLS with the velocity extension and the carried foot point, diagnostics at write times, 8 ranks"))
for _conf, _n, _v in (("SLLS, adapted mesh, mesh change in every step, 16 ranks", 128, ("0.994", "1.427", "5.746e-3", "1421295", "17169")),
                      ("SLLS, adapted mesh, mesh change in every third step, 16 ranks", 128, ("0.994", "1.427", "5.742e-3", "1421827", "8636")),
                      ("SLLS, uniform mesh, 16 ranks", 128, ("0.934", "1.380", "", "2097152", "3816"))):
    status("STATUS 11.49 item 208", "2026-12-30",
           ("shape error over V0 at T/2", _v[0], "1", TURNED + " (AMR cost)", _n, _conf), ("shape error over V0 at T", _v[1], "1", TURNED + " (AMR cost)", _n, _conf),
           ("volume error at T", _v[2], "1", TURNED + " (AMR cost)", _n, _conf), ("largest cell count", _v[3], "1", TURNED + " (AMR cost)", _n, _conf),
           ("run time", _v[4], "s", TURNED + " (AMR cost)", _n, _conf))
for _n, _p, _i, _wp, _wi in ((32, "0.743", "0.701", "12", "4"), (64, "0.367", "0.294", "107", "41"), (128, "0.131", "0.121", "1058", "525")):
    status("STATUS 11.49 item 192", "2026-12-30",
           ("shape error over V0 at T", _p, "1", TURNED, _n, "interFlow plicRDF, maxAlphaCo 0.3"),
           ("shape error over V0 at T", _i, "1", TURNED, _n, "interFlow isoAlpha (isoAdvector), maxAlphaCo 0.3"),
           ("run time", _wp, "s", TURNED, _n, "interFlow plicRDF, maxAlphaCo 0.3, 16 ranks"),
           ("run time", _wi, "s", TURNED, _n, "interFlow isoAlpha (isoAdvector), maxAlphaCo 0.3, 16 ranks"))
for _m, _p, _i in (("N 32 to 64", "1.02", "1.26"), ("N 64 to 128", "1.49", "1.28")):
    status("STATUS 11.49 item 192", "2026-12-30",
           ("order of the shape error over V0 at T", _p, "1", TURNED, _m, "interFlow plicRDF, maxAlphaCo 0.3"),
           ("order of the shape error over V0 at T", _i, "1", TURNED, _m, "interFlow isoAlpha (isoAdvector), maxAlphaCo 0.3"))
status("STATUS 11.49 item 179", "2026-12-30",
       ("shape error over V0 at T/2", "0.628", "1", TURNED, 256, PLAIN + ", CFL 0.3"),
       ("shape error over V0 at T", "0.986", "1", TURNED, 256, PLAIN + ", CFL 0.3"),
       ("volume error over V0 at T (signed)", "0.188", "1", TURNED, 256, PLAIN + ", CFL 0.3"),
       ("order of the shape error over V0 at T", "0.48", "1", TURNED, "N 128 to 256", PLAIN + ", CFL 0.3"),
       ("shape error over V0 at T", "0.016", "1", TURNED, 256, "plicRDF, published value (Table 6 of arXiv:2611.30464), maxAlphaCo 0.2"),
       ("run time", "21419", "s", TURNED, 256, PLAIN + ", 48 ranks"))
for _item, _n, _table in (
        ("STATUS 11.51 item 9", 60, (("1e-09", "6.31e-12", "6.30e-12", "8.8e-11", "0.867", "970"), ("1e-10", "6.31e-13", "6.31e-13", "8.8e-12", "0.867", "968"),
                                     ("1e-11", "6.33e-14", "6.32e-14", "8.8e-13", "0.869", "962"), ("1e-12", "7.66e-15", "8.22e-15", "1.0e-13", "0.868", "728"),
                                     ("1e-13", "4.54e-15", "4.30e-15", "9.0e-14", "0.823", "756"), ("1e-14", "4.01e-15", "5.70e-15", "1.2e-13", "2.00", "759"))),
        ("STATUS 11.51 item 11", 80, (("1e-09", "5.48e-12", "5.40e-12", "1.00e-10", "0.947", "1728"), ("1e-10", "5.47e-13", "5.44e-13", "1.00e-11", "0.948", "1714"),
                                      ("1e-11", "5.51e-14", "5.72e-14", "9.9e-13", "0.947", "1657"), ("1e-13", "1.55e-14", "1.64e-14", "1.9e-13", "0.988", "2068")))):
    for _t, _, _b, _c1, _, _w in _table:
        _conf, _case = f"SLLS, pressure tolerance {_t}, 16 ranks", REST + ", adapted mesh, tolerance study"
        status(_item, "2026-12-30", ("L2 velocity, mean from 100 to 200 ms", _b, "m/s", _case, _n, _conf),
               ("largest velocity, mean from 100 to 200 ms", _c1, "m/s", _case, _n, _conf),
               ("run time", _w, "s", _case, _n, _conf))


def main():
    for part in (cfl, ladders, rotation, translation, amr_deformation, static, droplets, comparison, bubble, variants, runs, tolerance):
        part()
    for r in STATUS_ROWS:
        add(*r)
    seen = set()
    for r in rows:
        k = (r[0], *r[3:6], r[7])
        if k in seen:
            raise SystemExit(f"two values for one row: {k}")
        seen.add(k)
    first = {}    # rows of one group together, for the output of `kb.py num`
    for i, r in enumerate(rows):
        first.setdefault((r[0], r[2], r[3], *r[5:]), i)
    rows.sort(key=lambda r: first[(r[0], r[2], r[3], *r[5:])])
    os.makedirs(os.path.dirname(os.path.join(ROOT, OUT)), exist_ok=True)
    with open(os.path.join(ROOT, OUT), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEAD)
        w.writerows(rows)
    print(f"{OUT}: {len(rows)} rows")


if __name__ == "__main__":
    main()
