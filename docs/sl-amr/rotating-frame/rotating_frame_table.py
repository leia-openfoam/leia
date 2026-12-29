#!/usr/bin/env python3
"""rotating_frame_table.py STUDIES_DIR [REFERENCE_STUDY_DIR]: the read-out of STATUS 11.49 item 157 from the studies rf*.
Controls first (byte identity, turns 0, 4 ranks, the rotation alone), then the ladder against the prototype and plicRDF."""
import sys, os, glob, csv, json, math
R = 0.15; V0 = 4/3*math.pi*R**3; D = sys.argv[1]; REF = sys.argv[2] if len(sys.argv) > 2 else None
PROTO = {32: 2.21, 64: 1.90, 128: 1.36, 256: 0.983}
RDF = {n: e/V0 for n, e in {32: 1.053e-2, 64: 5.326e-3, 128: 1.917e-3, 256: 2.239e-4}.items()}
F = "leiaSemiLagrangeLevelSetFoam.csv"; TIMING = ("ELAPSED_CPU_TIME", "ELAPSED_CLOCK_TIME")
def cases(path, **want):
    out = {}
    for c in sorted(glob.glob(path + "/*_0*/")):
        p = json.load(open(c + "case_params.json")); p = p["tokens"]
        get = lambda k: str(p.get(k, ""))
        if all(get(k) == v for k, v in want.items()) and os.path.exists(c + F):
            rows = list(csv.DictReader(open(c + F)))
            if rows: out[int(get("N_CELLS"))] = rows
    return out
def largest(a, b):
    m = 0.0
    if len(a) != len(b): return float("inf")
    for x, y in zip(a, b):
        for k in x:
            if k in TIMING: continue
            u, v = float(x[k]), float(y[k]); m = max(m, abs(u - v)/max(abs(u), abs(v), 1e-300) if u != v else 0)
    return m
def err(r):                                   # shape and signed volume error over V0
    return float(r["E_GEOM_ALPHA"])/V0, float(r["E_VOL_ALPHA_SIGNED"])/V0
def ladder(name, c):
    Ns = sorted(c); half = [min(c[n], key=lambda r: abs(float(r["TIME"]) - 1.5)) for n in Ns]; end = [c[n][-1] for n in Ns]
    for tag, rs in (("T/2", half), ("T", end)):
        e = [err(r)[0] for r in rs]; v = [err(r)[1] for r in rs]
        o = [(math.log(a/b)/math.log(m/n) if a > 0 and b > 0 else float("nan")) for a, b, n, m in zip(e, e[1:], Ns, Ns[1:])]
        print(f"{name:14s} {tag:3s} t = {', '.join(r['TIME'] for r in rs)} | N {Ns} | shape {' '.join(f'{x:.4f}' for x in e)} | order {' '.join(f'{x:.2f}' for x in o)} | volume {' '.join(f'{x:+.4f}' for x in v)}")
    return dict(zip(Ns, (err(r)[0] for r in end)))
S = {s: cases(f"{D}/{s}") for s in ("rfNull", "rfTurns0", "rfNp4", "rfWallRigid", "rfWall", "rfWallN128", "rfWallN256", "rfWallHalfStep")}
if REF:
    ref = cases(REF, SL_SCHEME="pointValue", SL_RECONSTRUCTION="cubicLatticeWallTensorInteriorStart")
    for s in ("rfNull", "rfTurns0"):
        for n in S[s]: print(f"control {s} N {n}: largest relative difference to the flow without the frame {largest(S[s][n], ref[n]):.2e}")
np4 = sorted(glob.glob(D + "/rfDeformation*"))
if S["rfNp4"] and np4 and 32 in cases(np4[0]): print(f"control rfNp4: 4 against 16 ranks, largest relative difference {largest(S['rfNp4'][32], cases(np4[0])[32]):.2e}")
if S["rfWallRigid"]:
    e = ladder("rfWallRigid", S["rfWallRigid"])
    print("  ratio to the prototype", " ".join(f"{e[n]/p:.2f}" for n, p in ((32, .134), (64, .0286), (128, .0047)) if n in e))
L = {**S["rfWall"], **S["rfWallN128"], **S["rfWallN256"]}
if L:
    e = ladder("rfWall", L)
    for n in e: print(f"  N {n}: solver {e[n]:.3f}, prototype {PROTO[n]:.3f} (ratio {e[n]/PROTO[n]:.2f}), plicRDF {RDF[n]:.3f} (ratio {e[n]/RDF[n]:.1f})")
if S["rfWallHalfStep"]: ladder("rfWallHalfStep", S["rfWallHalfStep"])
