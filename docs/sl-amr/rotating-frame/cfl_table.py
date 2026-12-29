#!/usr/bin/env python3
"""cfl_table.py STUDIES_DIR DEFORM_STUDIES_DIR [OUT.csv]: errors over the CFL number (STATUS 11.49 item 166).
Shape = E_GEOM_ALPHA/V0, volume = signed E_VOL_ALPHA/V0, at T/2 and T; orders between neighbouring meshes."""
import sys, os, glob, csv, json, math
D, DEF = sys.argv[1:3]; F = "leiaSemiLagrangeLevelSetFoam.csv"; V0 = 4/3*math.pi*0.15**3; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")
STEPS = {}
def cases(path):
    out = {}
    for c in sorted(glob.glob(path + "/*_0*/")):
        p = json.load(open(c + "case_params.json"))["tokens"]
        if p["SL_SCHEME"] != "pointValue" or p["SL_RECONSTRUCTION"] != "cubicLatticeWallTensorInteriorStart": continue
        k = float(p["CFL"]), int(p["N_CELLS"]); out[k] = list(csv.DictReader(open(c + F)))
        L = [x for x in open(c + "log.leiaSemiLagrangeLevelSetFoam", errors="replace")]
        STEPS[os.path.abspath(path).split("/")[-1], k] = sum(x.startswith("Time = ") for x in L), float([x for x in L if x.startswith("ExecutionTime")][-1].split()[2])
    return out
def same(a, b): return len(a) == len(b) and all(x[k] == y[k] for x, y in zip(a, b) for k in x if k not in TIMING)
null, ref = cases(D + "/cflShearNull"), cases(DEF + "/dfmShear")
for k in null: print(f"control cflShearNull CFL {k[0]} N {k[1]}: {'IDENTICAL' if same(null[k], ref[k]) else 'DIFFERS'} ({len(null[k])} written rows)")
rows = []
for flow, base in (("shear", [DEF + "/dfmShear"]), ("deformation", [DEF + "/dfmDeformation"]), ("turned", [D + "/rfWall", D + "/rfWallN128"])):
    S = {}; T = {}
    for p in base + [f"{D}/cfl{flow.capitalize()}", f"{D}/cfl{flow.capitalize()}N128"]:
        S.update(cases(p)); T.update({k: v for (q, k), v in STEPS.items() if q == p.split("/")[-1]})
    for tag in ("T/2", "T"):
        for cfl in (.3, .6, .9):
            Ns = [n for n in (32, 64, 128) if (cfl, n) in S]
            r = [min(S[cfl, n], key=lambda q: abs(float(q["TIME"]) - 1.5)) if tag == "T/2" else S[cfl, n][-1] for n in Ns]
            e = [float(q["E_GEOM_ALPHA"])/V0 for q in r]; v = [float(q["E_VOL_ALPHA_SIGNED"])/V0 for q in r]; st = [T[cfl, n][0] for n in Ns]; cpu = [T[cfl, n][1] for n in Ns]
            o = [math.log2(a/b) for a, b in zip(e, e[1:])]
            print(f"{flow:12s} {tag:3s} CFL {cfl} N {Ns} t {' '.join('%.3f' % float(q['TIME']) for q in r)} steps {st} seconds {[round(x) for x in cpu]} | shape {' '.join('%.4f' % x for x in e)} | order {' '.join('%.2f' % x for x in o)} | volume {' '.join('%+.4f' % x for x in v)}")
            for i, n in enumerate(Ns): rows.append([flow, tag, cfl, n, st[i], cpu[i], f"{e[i]:.6g}", f"{v[i]:.6g}", f"{o[i-1]:.3f}" if i else ""])
if len(sys.argv) > 3:
    w = csv.writer(open(sys.argv[3], "w")); w.writerow("FLOW INSTANT CFL N_CELLS STEPS SECONDS_16_RANKS SHAPE_OVER_V0 VOLUME_OVER_V0 ORDER_SHAPE".split()); w.writerows(rows)
