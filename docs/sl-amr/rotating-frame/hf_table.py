#!/usr/bin/env python3
"""hf_table.py STUDIES_DIR [OTHER_STUDIES_DIR]: the read-out of STATUS.md 11.57 (studies hf*: the narrow band with a harmonic
far field in the four advection tests, no velocity extension).

Arms from the tokens: C0 = psi outside transported; H<p> = farField interfaceBandHarmonic with a band of 6 + p layers;
L<order>P<p> = farField interfaceBandLinear (studies hn*).
For every case: the signed volume error and the shape error over the initial volume V0 at the row nearest to half of the
last time and at the last row, steps, wall clock, ranks, core-microseconds for one cell and step; from the lines
`interfaceBandHarmonic:` of the solver log: band cells (smallest, largest) and their share of all cells, iterations for one
solve (mean, largest), the sum of the CPU seconds of the solve, the largest counts of cells beyond the data and of cells
with a changed sign, the sum of the cells of layer 0 born outside the last band, the mismatch in the first layer outside
(first step, mean), and the smallest |psi| outside before and after the solve over the run.
From CASE/exactError.csv (sl_exact_field.py), if it exists: N_SPUR and N_LOST at the row nearest to T/2.
With OTHER_STUDIES_DIR: the largest relative difference of every column but the timing between hf<Test>C0 at N = 32 and
fp<Test>Control (the case without an extension) of that tree (0 = equal)."""
import sys, os, glob, csv, json, re
D = sys.argv[1]; F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")
PAT = re.compile(r"interfaceBandHarmonic: (\d+) band cells fixed, (\d+) cells outside solved in (\d+) iterations .*?, (\d+) cells beyond the data, (\d+) cells changed their sign; "
                 r"smallest \|psi\| outside before (\S+) after (\S+) .*?mismatch in the first layer outside (\S+) layers .*?; (\d+) cells of layer 0 born .*?CPU \S+ s, sum (\S+) s and (\d+) iterations in (\d+) calls")


PATL = re.compile(r"interfaceBandLinear: (\d+) band cells, (\d+) cells outside continued from \d+ owners in \d+ sweeps, order \d: (\d+) back to order 1, (\d+) cells against the bound, "
                  r"(\d+) cells without an owner, \d+ owners without a quadratic, (\d+) cells changed their sign; .*?smallest \|psi\| outside before (\S+) after (\S+); "
                  r"mismatch in the first layer outside (\S+) layers .*?; (\d+) cells of layer 0 born .*?CPU \S+ s, sum (\S+) s in (\d+) calls")


def arm(p):
    ff = p.get("SL_FAR_FIELD", "transported")
    if ff == "interfaceBandHarmonic": return "H%d" % (int(p["SL_FAR_FIELD_BAND_LAYERS"]) - 6)
    if ff == "interfaceBandLinear": return "L%sP%d" % (p.get("SL_FAR_FIELD_ORDER", "1"), int(p["SL_FAR_FIELD_BAND_LAYERS"]) - 6)
    return "C0"


def linear(log):
    r = [m.groups() for m in (PATL.search(l) for l in open(log, errors="replace")) if m]
    if not r: return ""
    band = [int(x[0]) for x in r]; tot = int(r[0][0]) + int(r[0][1]); mis = [float(x[8]) for x in r]
    return ("band cells %d to %d (%.0f to %.0f %%); back to order 1 largest %d of %d outside; against the bound largest %d; without an owner largest %d; sign changed sum %d; "
            "born %d; edge mismatch first %.2e, mean %.2e layers; continuation CPU %.0f s; smallest |psi| outside before %.2e, after %.2e" % (
                min(band), max(band), 100.0*min(band)/tot, 100.0*max(band)/tot, max(int(x[2]) for x in r), tot - max(band), max(int(x[3]) for x in r), max(int(x[4]) for x in r),
                sum(int(x[5]) for x in r), sum(int(x[9]) for x in r), mis[0], sum(mis)/len(mis), float(r[-1][10]), min(float(x[6]) for x in r), min(float(x[7]) for x in r)))


def harmonic(log):
    r = [m.groups() for m in (PAT.search(l) for l in open(log, errors="replace")) if m]
    if not r: return ""
    band = [int(x[0]) for x in r]; tot = int(r[0][0]) + int(r[0][1]); it = [int(x[2]) for x in r]; mis = [float(x[7]) for x in r]
    return ("band cells %d to %d (%.0f to %.0f %%); iterations mean %.1f, largest %d; solve CPU %.0f s; beyond the data largest %d; sign changed largest %d; "
            "born %d; edge mismatch first %.2f, mean %.2f layers; smallest |psi| outside before %.2e, after %.2e" % (
                min(band), max(band), 100.0*min(band)/tot, 100.0*max(band)/tot, sum(it)/len(it), max(it), float(r[-1][9]), max(int(x[3]) for x in r),
                max(int(x[4]) for x in r), sum(int(x[8]) for x in r), mis[0], sum(mis)/len(mis), min(float(x[5]) for x in r), min(float(x[6]) for x in r)))


def wrong(c, thalf):
    f = c + "exactError.csv"
    if not os.path.exists(f): return ""
    rows = list(csv.DictReader(open(f)))
    if not rows: return ""
    h = min(rows, key=lambda r: abs(float(r["TIME"]) - thalf))
    return "at t = %.3g: N_SPUR %s, N_LOST %s, cells of the exact liquid %s" % (float(h["TIME"]), h.get("N_SPUR", "?"), h.get("N_LOST", "?"), h.get("N_EXACT", h.get("VOL_E", "?")))


def largest(a, b):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m


for study in sorted(glob.glob(D + "/h[fn]*/")):
    for c in sorted(glob.glob(study + "*_0*/")):
        if not os.path.exists(c + F): continue
        rows = list(csv.DictReader(open(c + F)))
        if len(rows) < 2: continue
        p = json.load(open(c + "case_params.json"))["tokens"]; n = int(p["N_CELLS"]); a = arm(p)
        V0 = float("nan")
        for r in (rows[0], rows[-1]):
            if float(r["E_VOL_ALPHA_REL"]): V0 = float(r["E_VOL_ALPHA"])/float(r["E_VOL_ALPHA_REL"]); break
        T = float(rows[-1]["TIME"]); h = min(rows, key=lambda r: abs(float(r["TIME"]) - T/2)); e = rows[-1]
        log = c + "log.leiaSemiLagrangeLevelSetFoam"; steps = sum(1 for l in open(log, errors="replace") if l.startswith("Time = "))
        launch = open(c + ".leia_launch").read() if os.path.exists(c + ".leia_launch") else ""
        m = re.search(r"^np=(\d+)", launch, re.M); np_ = int(m.group(1)) if m else 0
        st = re.search(r"^state=(\S+)", launch, re.M)
        cells = len(open(c + "0/psi").read().split("internalField", 1)[1].split("(", 1)[1].split(")", 1)[0].split()) if os.path.exists(c + "0/psi") else 0
        wall = float(e["ELAPSED_CLOCK_TIME"]); cost = 1e6*wall*np_/max(cells*max(steps, 1), 1)
        print("%-22s N %3d %-3s t = %.4g: volume %+.3e shape %.3e | t = %.4g: volume %+.3e shape %.3e | %d steps, %.0f s, %d ranks, %.1f core-us per cell and step | %s | %s | %s" % (
            os.path.basename(study.rstrip("/")), n, a, float(h["TIME"]), float(h["E_VOL_ALPHA_SIGNED"])/V0, float(h["E_GEOM_ALPHA"])/V0, T,
            float(e["E_VOL_ALPHA_SIGNED"])/V0, float(e["E_GEOM_ALPHA"])/V0, steps, wall, np_, cost, st.group(1) if st else "?", wrong(c, T/2), harmonic(log) or linear(log)))
if len(sys.argv) > 2:
    for study in sorted(glob.glob(D + "/h[fn]*C0/")):
        name = os.path.basename(study.rstrip("/")); other = "fp" + name[2:-2].replace("Gate", "").replace("W", "") + "Control"
        for c in sorted(glob.glob(study + "*_0*/")):
            p = json.load(open(c + "case_params.json"))["tokens"]
            for o in sorted(glob.glob(sys.argv[2] + "/" + other + "/*_0*/")):
                q = json.load(open(o + "case_params.json"))["tokens"]
                if q["N_CELLS"] == p["N_CELLS"] and q.get("VELOCITY_EXTENSION") == "none" and os.path.exists(c + F) and os.path.exists(o + F):
                    print("gate %s N %s against %s: %.1e" % (name, p["N_CELLS"], other, largest(list(csv.DictReader(open(c + F))), list(csv.DictReader(open(o + F))))))
