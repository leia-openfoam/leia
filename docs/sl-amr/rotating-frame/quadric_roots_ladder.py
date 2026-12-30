#!/usr/bin/env python3
"""quadric_roots_ladder.py STUDIES_DIR [REFERENCE_STUDIES_DIR]: the read-out of STATUS 11.49 item 180 from the studies qr*.

Two arms in every study: PHASE_INDICATOR detrixheAslam | quadricRoots. For each flow and arm: the shape error and the
signed volume error at T/2 and at T with the observed order. Shear and deformation: over V0 = 4 pi R^3 / 3, R = 0.15
(the measure of rotating_frame_table.py); rotation: the relative columns of the solver.
K0: the columns that read psi only, and every other CSV file of the case, are equal between the two arms.
K1: the arm detrixheAslam equals the reference study of the earlier tree in every column but the timing.
Counters of the class from the solver log; wall clock of the two arms."""
import sys, os, glob, csv, json, math, re
R = 0.15; V0 = 4/3*math.pi*R**3; D = sys.argv[1]; REF = sys.argv[2] if len(sys.argv) > 2 else None
F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME"); PSI = ("TIME", "DELTA_X", "MAX_CFL", "MAX_ABS_SUM_VOL_FLUXES")   # not L_INF_E_PSI: its cell set depends on alpha (STATUS 11.49 item 183)
def cases(path):
    out = {}
    for c in sorted(glob.glob(path + "/*_0*/")):
        if not os.path.exists(c + F): continue
        p = json.load(open(c + "case_params.json"))["tokens"]; rows = list(csv.DictReader(open(c + F)))
        if rows: out[(str(p.get("PHASE_INDICATOR")), int(p["N_CELLS"]))] = (c, rows)
    return out
def largest(a, b, keys=None):
    if len(a) != len(b): return float("inf")
    m = 0.0
    for x, y in zip(a, b):
        for k in (keys or x):
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m
def counters(c):
    logs = glob.glob(c + "log.leiaSemiLagrangeLevelSetFoam"); m = [0, 0, 0, 0]; n = 0
    for l in logs:
        for line in open(l, errors="ignore"):
            if line.startswith("quadricRoots: cut cells"):
                v = [int(x) for x in re.findall(r"\d+", line)]; n += 1; m = [max(a, b) for a, b in zip(m, (v[1], v[2], v[3], v[4] if len(v) > 4 else 0))]
    return n, m
GROUPS = (("turned", ("qrTurned", "qrTurnedN128"), ("rfWall", "rfWallN128"), False), ("deformation", ("qrDeformation",), ("rfNull",), False),
          ("shear", ("qrShear",), ("cflShearNull",), False), ("rotation", ("qrRotationN72", "qrRotationN102", "qrRotationN144"), (), True))
for name, studies, refs, rel in GROUPS:
    S = {}; [S.update(cases(f"{D}/{s}")) for s in studies]
    if not S: continue
    Ns = sorted({n for (_, n) in S}); print(f"== {name}: N {Ns}")
    for n in Ns:
        if ("detrixheAslam", n) in S and ("quadricRoots", n) in S:
            (ca, a), (cb, b) = S[("detrixheAslam", n)], S[("quadricRoots", n)]
            other = [os.path.basename(f) for f in glob.glob(ca + "*.csv") if os.path.basename(f) not in (F, "leiaSetFields.csv")]
            same = [f for f in other if os.path.exists(cb + f) and open(ca + f).read() == open(cb + f).read()]
            cnt, m = counters(cb); wa, wb = float(a[-1]["ELAPSED_CLOCK_TIME"]), float(b[-1]["ELAPSED_CLOCK_TIME"])
            print(f"  N {n}: K0 psi columns, largest difference {largest(a, b, PSI):.1e}; other CSV files equal {len(same)} of {len(other)} {sorted(set(other) - set(same))}; "
                  f"rows {len(a)}, {len(b)}; class lines {cnt}, largest: linear fits {m[0]}, constant fits {m[1]}, linear roots {m[2]}, cut cells at a patch {m[3]}; wall clock {wa:.0f} s, {wb:.0f} s (ratio {wb/max(wa, 1e-9):.2f})")
    if REF:
        Rf = {}; [Rf.update(cases(f"{REF}/{s}")) for s in refs]
        for n in Ns:
            if ("detrixheAslam", n) in S and ("detrixheAslam", n) in Rf: print(f"  N {n}: K1 detrixheAslam against the earlier tree, largest relative difference {largest(S[('detrixheAslam', n)][1], Rf[('detrixheAslam', n)][1]):.2e}")
    for arm in ("detrixheAslam", "quadricRoots"):
        ns = [n for n in Ns if (arm, n) in S]
        if not ns: continue
        T = float(S[(arm, ns[0])][1][-1]["TIME"]); half = [min(S[(arm, n)][1], key=lambda r: abs(float(r["TIME"]) - T/2)) for n in ns]; end = [S[(arm, n)][1][-1] for n in ns]
        for tag, rs in (("T/2", half), ("T", end)):
            e = [float(r["E_GEOM_ALPHA_REL"]) if rel else float(r["E_GEOM_ALPHA"])/V0 for r in rs]; v = [float(r["E_VOL_ALPHA_SIGNED_REL"]) if rel else float(r["E_VOL_ALPHA_SIGNED"])/V0 for r in rs]
            o = [(math.log(x/y)/math.log(q/p) if x > 0 and y > 0 else float("nan")) for x, y, p, q in zip(e, e[1:], ns, ns[1:])]
            print(f"  {arm:14s} {tag:3s} t = {', '.join('%.4f' % float(r["TIME"]) for r in rs)} | shape {' '.join(f'{x:.4e}' for x in e)} | order {' '.join(f'{x:.2f}' for x in o)} | volume {' '.join(f'{x:+.4e}' for x in v)}")
