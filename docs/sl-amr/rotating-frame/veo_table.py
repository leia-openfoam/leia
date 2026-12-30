#!/usr/bin/env python3
"""veo_table.py STUDIES_DIR [REFERENCE_STUDIES_DIR]: the read-out of STATUS.md 11.52 (studies veo*).

For every case of the studies STUDIES_DIR/veo*: the arm (velocity extension, chain of locators, band layers, outside),
the shape error and the signed volume error over V0 at T/2 (the row nearest to it) and at the last row, the wall clock,
and from the solver log the counters of the extension at the middle step and at the last step: band cells with a point,
cells without one, and the line of movingClosestPointTraceJumpReport (band cells without a point, faces between a cell
with a point and a cell without one, mean |du| of the extended and of the physical velocity over the band faces and
over those faces). Then the identity gates: G1 and G2 against the study veDeformation of REFERENCE_STUDIES_DIR, G3
inside veoControl; the largest relative difference of every column but the two timing columns (0 = equal)."""
import sys, os, glob, csv, json, math, re
V0 = 4/3*math.pi*.15**3; D = sys.argv[1]; REF = sys.argv[2] if len(sys.argv) > 2 else None
F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME"); JUMP = "movingClosestPointTraceJumpReport"
SHORT = {"none": "none", "movingClosestPointTrace": "present", JUMP: "report"}


def arm(p):
    ve = p.get("VELOCITY_EXTENSION", "none")
    if ve == "none": return "C0 none"
    chain = [p.get(k, "none") for k in ("VE_TRACE_LOCATOR", "VE_TRACE_INNER", "VE_TRACE_INNER2")]
    chain = [c for c in chain if c != "none"]
    s = SHORT.get(ve, ve) + " " + "(".join(chain) + ")"*(len(chain) - 1)
    if chain[0] == "interfaceBandFilled": s += " layers %s outside %s" % (p.get("VE_TRACE_BAND_LAYERS"), p.get("VE_TRACE_OUTSIDE"))
    return s


def cases(path):
    out = {}
    for c in sorted(glob.glob(path + "/*_0*/")):
        if not os.path.exists(c + F): continue
        p = json.load(open(c + "case_params.json"))["tokens"]; rows = list(csv.DictReader(open(c + F)))
        if rows: out[(arm(p), int(p["N_CELLS"]))] = (rows, c)
    return out


def largest(a, b):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m


def counters(case):
    log = case + "log.leiaSemiLagrangeLevelSetFoam"
    if not os.path.exists(log): return ""
    band, jump = [], []
    for line in open(log, errors="replace"):
        if line.startswith("closestPointTrace jump:"):
            m = re.search(r": (\d+) cells, (\d+) without a point; (\d+) faces, mean \|du\| extended (\S+), physical (\S+), largest \S+ \S+ (\d+) faces"
                          r" between a cell with a point and a cell without, mean \|du\| there extended (\S+), physical (\S+)", line)
            if m: jump.append(m.groups())
        elif line.startswith("closestPointTrace: ") and "band cells" in line:
            m = re.search(r": (\d+) band cells, (\d+) without a point", line); f = re.search(r"(\d+) filled in (\d+) sweeps, (\d+) left", line)
            band.append(m.groups() + (f.groups() if f else ()))
    out = []
    for name, i in (("mid", len(band)//2), ("end", len(band) - 1)):
        if not band: break
        s = "%s: %s with a point, %s without" % ((name,) + band[i][:2])
        if len(band[i]) > 2: s += ", %s filled, %s left" % (band[i][2], band[i][4])
        if jump and len(jump) == len(band):
            j = jump[i]
            s += "; band %s cells, %s without; %s faces mean du %.3g (physical %.3g); %s mixed faces mean du %.3g (physical %.3g)" % (
                j[0], j[1], j[2], float(j[3].rstrip(",")), float(j[4].rstrip(",")), j[5], float(j[6].rstrip(",")), float(j[7]))
        out.append(s)
    return "\n        ".join(out)


S = {}
for study in sorted(glob.glob(D + "/veo*/")):
    name = os.path.basename(study.rstrip("/")); S[name] = cases(study.rstrip("/"))
    if not S[name]: continue
    print("==", name)
    for (a, n), (rows, c) in sorted(S[name].items(), key=lambda kv: (kv[0][1], kv[0][0])):
        T = float(rows[-1]["TIME"]); h = min(rows, key=lambda r: abs(float(r["TIME"]) - 1.5)); e = rows[-1]
        print("  N %3d %-80s T/2: shape %.4f volume %+.4f | t = %.4g: shape %.5f volume %+.5f | %.0f s | %s" % (
            n, a, float(h["E_GEOM_ALPHA"])/V0, float(h["E_VOL_ALPHA_SIGNED"])/V0, T, float(e["E_GEOM_ALPHA"])/V0,
            float(e["E_VOL_ALPHA_SIGNED"])/V0, float(e["ELAPSED_CLOCK_TIME"]), os.path.basename(c.rstrip("/"))))
        k = counters(c)
        if k: print("        " + k)
C = S.get("veoControl", {})
if REF:
    R = {}
    for c in sorted(glob.glob(REF + "/veDeformation/*_0*/")):
        if os.path.exists(c + F):
            p = json.load(open(c + "case_params.json"))["tokens"]; R[(p.get("VELOCITY_EXTENSION", "none"), int(p["N_CELLS"]))] = list(csv.DictReader(open(c + F)))
    for (a, n), (rows, c) in sorted(C.items()):
        ve = "none" if a.startswith("C0") else ("movingClosestPointTrace" if a.startswith("present") else None)
        if ve and (ve, n) in R: print("%s N %d, %s against veDeformation of the reference tree: %.1e" % ("G1" if ve == "none" else "G2", n, a, largest(rows, R[(ve, n)])))
for (a, n), (rows, c) in sorted(C.items()):
    if a.startswith("report"):
        b = [k for k in C if k[1] == n and k[0].startswith("present")]
        if b: print("G3 N %d, the arm with the report against the arm without: %.1e" % (n, largest(rows, C[b[0]][0])))
