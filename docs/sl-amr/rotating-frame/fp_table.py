#!/usr/bin/env python3
"""fp_table.py STUDIES_DIR [OTHER_STUDIES_DIR]: the read-out of STATUS.md 11.52 items 18 and 19 (studies fp*: the four
advection tests of the pre-print without an extension, C0; with movingClosestPointTrace and the end of the gradient
line, C1; with the foot point locator, F).

For every case: the shape error and the signed volume error over the initial volume V0 (first row of E_VOL_ALPHA /
E_VOL_ALPHA_REL) at the row nearest to half of the last time and at the last row, the steps, the wall clock, the ranks,
and from the solver log the counters of the foot point locator at the middle and the last step. With
OTHER_STUDIES_DIR: the largest relative difference of every column but the timing between the cases fpGate* of the
two trees (0 = equal)."""
import sys, os, glob, csv, json, re
D = sys.argv[1]; F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")


def arm(p):
    if p.get("VELOCITY_EXTENSION", "none") == "none": return "C0"
    return "F" if p.get("VE_TRACE_LOCATOR", "").startswith("footPoint") else "C1"


def foot(log):
    rows = []
    for line in open(log, errors="replace"):
        m = re.search(r"; (footPoint\w+): (\d+) cells with a start, (\d+) converged, (\d+) stalled below \S+ h, (\d+) not converged, (\d+) stopped, (\d+) farther"
                      r".*?for one cell (\S+) steps of \(FP1\).*?, (\S+) Newton steps with the Hessian, (\d+) cells back to \(FP1\); shift from the start"
                      r" to the foot point: mean (\S+) h, largest (\S+) h", line)
        if m: rows.append(m.groups()[1:])
    if not rows: return ""
    out = []
    last = [l for l in open(log, errors="replace") if "CPU seconds of all ranks so far" in l]
    if last:
        m = re.search(r"start points (\S+), foot points (\S+)", last[-1]); w = re.search(r"warm starts taken (\d+), refused (\d+), (\d+) changes by the neighbour test in (\d+) sweeps, (\d+) cold starts", last[-1])
        out.append("CPU seconds of all ranks: start points %s, foot points %s" % m.groups() + ("; last step: warm %s, refused %s, neighbour %s in %s sweeps, cold %s" % w.groups() if w else ""))
    for name, i in (("mid", len(rows)//2), ("end", len(rows) - 1)):
        r = rows[i]
        out.append("%s: start %s, converged %s, stalled %s, not converged %s, stopped %s, farther %s; FP1 %.2f, Newton %.2f, back %s; shift mean %.3f largest %.2f h" % (
            name, r[0], r[1], r[2], r[3], r[4], r[5], float(r[6]), float(r[7]), r[8], float(r[9]), float(r[10])))
    return "\n        ".join(out)


def largest(a, b):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m


for study in sorted(glob.glob(D + "/fp*/")):
    rowsOf = {}
    for c in sorted(glob.glob(study + "*_0*/")):
        if not os.path.exists(c + F): continue
        rows = list(csv.DictReader(open(c + F)))
        if len(rows) < 2: continue
        p = json.load(open(c + "case_params.json"))["tokens"]; rowsOf[(int(p["N_CELLS"]), arm(p))] = (rows, c, p)
    if not rowsOf: continue
    print("==", os.path.basename(study.rstrip("/")))
    for (n, a), (rows, c, p) in sorted(rowsOf.items()):
        r0 = rows[0]; V0 = float(r0["E_VOL_ALPHA"])/float(r0["E_VOL_ALPHA_REL"]) if float(r0["E_VOL_ALPHA_REL"]) else float("nan")
        if not V0 == V0:
            r1 = rows[-1]; V0 = float(r1["E_VOL_ALPHA"])/float(r1["E_VOL_ALPHA_REL"]) if float(r1["E_VOL_ALPHA_REL"]) else float("nan")
        T = float(rows[-1]["TIME"]); h = min(rows, key=lambda r: abs(float(r["TIME"]) - T/2)); e = rows[-1]
        log = c + "log.leiaSemiLagrangeLevelSetFoam"; steps = sum(1 for l in open(log, errors="replace") if l.startswith("Time = ")) if os.path.exists(log) else 0
        launch = open(c + ".leia_launch").read() if os.path.exists(c + ".leia_launch") else ""
        m = re.search(r"^np=(\d+)", launch, re.M); np = int(m.group(1)) if m else 0
        # the cost: core-microseconds for one cell and one step (the wall clock of the solver times the ranks)
        cells = len(open(c + "0/psi").read().split("internalField", 1)[1].split("(", 1)[1].split(")", 1)[0].split()) if os.path.exists(c + "0/psi") else 0
        wall = float(e["ELAPSED_CLOCK_TIME"]); cost = 1e6*wall*np/max(cells*max(steps, 1), 1)
        print("  N %3d %-2s t = %.4g: shape %.3e volume %+.3e | t = %.4g: shape %.3e volume %+.3e | %d steps, %.0f s, %d ranks, %d cells, %.1f core-us per cell and step | %s" % (
            n, a, float(h["TIME"]), float(h["E_GEOM_ALPHA"])/V0, float(h["E_VOL_ALPHA_SIGNED"])/V0, T, float(e["E_GEOM_ALPHA"])/V0,
            float(e["E_VOL_ALPHA_SIGNED"])/V0, steps, wall, np, cells, cost, os.path.basename(c.rstrip("/"))))
        k = foot(log) if a == "F" and os.path.exists(log) else ""
        if k: print("        " + k)
if len(sys.argv) > 2:
    for study in sorted(glob.glob(D + "/fpGate*/")):
        name = os.path.basename(study.rstrip("/"))
        for c in sorted(glob.glob(study + "*_0*/")):
            o = sys.argv[2] + "/" + name + "/" + os.path.basename(c.rstrip("/")) + "/" + F
            if os.path.exists(c + F) and os.path.exists(o):
                print("gate %s: %.1e" % (name, largest(list(csv.DictReader(open(c + F))), list(csv.DictReader(open(o))))))
