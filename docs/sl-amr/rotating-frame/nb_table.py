#!/usr/bin/env python3
"""nb_table.py STUDIES_DIR [OTHER_STUDIES_DIR]: the read-out of STATUS.md 11.54 (studies nb*: the narrow band with a rebuilt
outside in the four advection tests).

Arms from the tokens: B<p> = the extension in a band of 6 + p layers with `outside physical` and psi outside rebuilt;
P<p> = that band without the rebuild; R<p> = the extension in every cell and psi outside a band of 6 + p layers rebuilt;
C0, F = the gates (no extension, the foot point in every cell). For every case, as fp_table.py: the shape error and the
signed volume error over the initial volume V0 at the row nearest to half of the last time and at the last row, steps,
wall clock, ranks, core-microseconds for one cell and step; and from the lines `interfaceBandRebuild:` of the solver log
the band cells (first, largest, last step), the largest count of cells at the sign guard, and the mean count of sweeps.
With OTHER_STUDIES_DIR: the largest relative difference of every column but the timing between the cases nbGate<Test>C0
and nbGate<Test>F and the cases fp<Test>Control and fp<Test>Foot at N = 32 of that tree (0 = equal)."""
import sys, os, glob, csv, json, re
D = sys.argv[1]; F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")


def arm(p):
    birth = p.get("SL_FAR_FIELD", "transported") == "interfaceBandRebuild" and p.get("SL_FAR_FIELD_OUTSIDE", "rebuilt") == "birthGuard"
    if p.get("VELOCITY_EXTENSION", "none") == "none": return "C0G" if birth else "C0"
    if birth: return ("G%d" % (int(p["SL_FAR_FIELD_BAND_LAYERS"]) - 6)) if int(p["SL_FAR_FIELD_BAND_LAYERS"]) >= 6 else "GL%s" % p["SL_FAR_FIELD_BAND_LAYERS"]
    rebuilt = p.get("SL_FAR_FIELD", "transported") == "interfaceBandRebuild"
    banded = p.get("VE_TRACE_OUTSIDE", "inner") == "physical"
    if banded: return ("B%d" if rebuilt else "P%d") % (int(p["VE_TRACE_BAND_LAYERS"]) - 6)
    if rebuilt and p.get("SL_FAR_FIELD_OUTSIDE", "rebuilt") == "signGuard": return "S%d" % (int(p["SL_FAR_FIELD_BAND_LAYERS"]) - 6)
    return "R%d" % (int(p["SL_FAR_FIELD_BAND_LAYERS"]) - 6) if rebuilt else "F"


def rebuild(log):
    b, g, s = [], [], []
    for l in open(log, errors="replace"):
        m = re.match(r"interfaceBandRebuild: (\d+) band cells, (\d+) cells outside rebuilt from (\d+) owners in (\d+) sweeps, (\d+) with the sign guard", l)
        if m: b.append(int(m.group(1))); s.append(int(m.group(4))); g.append(int(m.group(5)))
    if b: return "band cells first %d, largest %d, last %d; sign guard largest %d; sweeps mean %.1f" % (b[0], max(b), b[-1], max(g), sum(s)/len(s))
    n = [int(m.group(1)) for m in (re.search(r"birthGuard: \d+ cells outside the band of the last step, (\d+) of them", l) for l in open(log, errors="replace")) if m]
    return "birth guard: %d cells in all, in %d of %d steps, largest %d in a step" % (sum(n), sum(1 for x in n if x), len(n), max(n)) if n else ""


def largest(a, b):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m


for study in sorted(glob.glob(D + "/nb*/")):
    for c in sorted(glob.glob(study + "*_0*/")):
        if not os.path.exists(c + F): continue
        rows = list(csv.DictReader(open(c + F)))
        if len(rows) < 2: continue
        p = json.load(open(c + "case_params.json"))["tokens"]; n = int(p["N_CELLS"]); a = arm(p)
        r0 = rows[0]; V0 = float(r0["E_VOL_ALPHA"])/float(r0["E_VOL_ALPHA_REL"]) if float(r0["E_VOL_ALPHA_REL"]) else float("nan")
        if not V0 == V0:
            r1 = rows[-1]; V0 = float(r1["E_VOL_ALPHA"])/float(r1["E_VOL_ALPHA_REL"]) if float(r1["E_VOL_ALPHA_REL"]) else float("nan")
        T = float(rows[-1]["TIME"]); h = min(rows, key=lambda r: abs(float(r["TIME"]) - T/2)); e = rows[-1]
        log = c + "log.leiaSemiLagrangeLevelSetFoam"; steps = sum(1 for l in open(log, errors="replace") if l.startswith("Time = "))
        launch = open(c + ".leia_launch").read() if os.path.exists(c + ".leia_launch") else ""
        m = re.search(r"^np=(\d+)", launch, re.M); np = int(m.group(1)) if m else 0
        st = re.search(r"^state=(\S+)", launch, re.M)
        cells = len(open(c + "0/psi").read().split("internalField", 1)[1].split("(", 1)[1].split(")", 1)[0].split()) if os.path.exists(c + "0/psi") else 0
        wall = float(e["ELAPSED_CLOCK_TIME"]); cost = 1e6*wall*np/max(cells*max(steps, 1), 1)
        print("%-26s N %3d %-3s t = %.4g: shape %.3e volume %+.3e | t = %.4g: shape %.3e volume %+.3e | %d steps, %.0f s, %d ranks, %.1f core-us per cell and step | %s | %s" % (
            os.path.basename(study.rstrip("/")), n, a, float(h["TIME"]), float(h["E_GEOM_ALPHA"])/V0, float(h["E_VOL_ALPHA_SIGNED"])/V0, T,
            float(e["E_GEOM_ALPHA"])/V0, float(e["E_VOL_ALPHA_SIGNED"])/V0, steps, wall, np, cost, st.group(1) if st else "?", rebuild(log)))
if len(sys.argv) > 2:
    for study in sorted(glob.glob(D + "/nbGate*/")):
        name = os.path.basename(study.rstrip("/")); other = "fp" + (name[6:-2] + "Control" if name.endswith("C0") else name[6:-1] + "Foot")
        for c in sorted(glob.glob(study + "*_0*/")):
            p = json.load(open(c + "case_params.json"))["tokens"]
            for o in sorted(glob.glob(sys.argv[2] + "/" + other + "/*_0*/")):
                q = json.load(open(o + "case_params.json"))["tokens"]
                if q["N_CELLS"] == p["N_CELLS"] and q.get("VELOCITY_EXTENSION") == p.get("VELOCITY_EXTENSION") and os.path.exists(c + F) and os.path.exists(o + F):
                    print("gate %s against %s: %.1e" % (name, other, largest(list(csv.DictReader(open(c + F))), list(csv.DictReader(open(o + F))))))
