#!/usr/bin/env python3
"""Round F (docs/davof/REPORT-fan.md): writes roundF/queue.txt, one job per line:
job|ntasks|SPECS with SPECS = space-separated name:srcdir:np:keys:init:ref (see rf.sbatch).
Checks that every source and reference directory exists and that the plicRDF and KCXL sources of a
perturbed case hold the same mesh. usage: rf_specs.py (run in $W). Text only, no computation."""
import hashlib, os, sys
W = "/work/scratch/tm83tomy/davof/agents/iterlin"
FAN = "cellCut=fan"
COR = "isoFluxIntegration=corrected"
DIA = "advectDiag=true"

# stored KCXL run directories (round KCXL), by case and rank count
K = {
    "M2_D_pert_N64": {8: "roundKCXL/a1/M2_D_pert_N64_KCXL"},
    "M2_S3_pert_N64": {8: "roundKCXL/a1/M2_S3_pert_N64_KCXL"},
    "M3_S3_poly_N64": {8: "roundKCXL/a1/M3_S3_poly_N64_KCXL"},
    "M3_S3_poly_N64_co0.2": {8: "roundKCXL/a1/M3_S3_poly_N64_co0.2_KCXL"},
    "S1_N64": {8: "roundKCXL/a1/S1_N64_KCXL"},
    "S3_N64_co0.5": {8: "roundKCXL/a1/S3_N64_co0.5_KCXL"},
    "D_N64": {8: "roundKCXL/a2/D_N64_KCXL"},
    "D_N64_co0.2": {8: "roundKCXL/a2/D_N64_co0.2_KCXL"},
    "M2_D_pert_N64_co0.2": {8: "roundKCXL/a2/M2_D_pert_N64_co0.2_KCXL"},
    "M2_S3_pert_N64_co0.2": {8: "roundKCXL/a2/M2_S3_pert_N64_co0.2_KCXL"},
    "S3_N64_co0.2": {8: "roundKCXL/a2/S3_N64_co0.2_KCXL"},
    "D2_T2_N128": {4: "roundKCXL/a3/D2_T2_N128_KCXL"},
    "D2_T2_N64": {4: "roundKCXL/a3/D2_T2_N64_KCXL"},
    "D2_T4_N128": {4: "roundKCXL/a3/D2_T4_N128_KCXL"},
    "D2_T4_N64": {4: "roundKCXL/a3/D2_T4_N64_KCXL"},
    "D2_T8_N256": {1: "roundKCXL/a3/D2_T8_N256_KCXL_np1", 4: "roundKCXL/s0/D2_T8_N256_KCXL_np4"},
    "M2_D_pert_N32": {1: "roundKCXL/a3/M2_D_pert_N32_KCXL"},
    "M2_S3_pert_N32": {1: "roundKCXL/a3/M2_S3_pert_N32_KCXL"},
    "M3_S3_poly_N32": {1: "roundKCXL/a3/M3_S3_poly_N32_KCXL"},
    "S1_N32": {1: "roundKCXL/a3/S1_N32_KCXL"},
    "S3_N32_co0.2": {1: "roundKCXL/a3/S3_N32_co0.2_KCXL"},
    "S3_N32_co0.5": {1: "roundKCXL/a3/S3_N32_co0.5_KCXL"},
}
BANDED = ["D_N32", "D_N32_co0.2", "M1_2D_N128", "M1_2D_N128_co0.2", "M1_2D_N64", "M1_2D_N64_co0.2"]
for c in BANDED:
    K[c] = {n: "roundKCXL/a4/%s_KCXL_np%d" % (c, n) for n in (1, 2, 4, 8)}
K["M1_2D_N64"][4] = "roundKCXL/s0/M1_2D_N64_KCXL_np4"

# stored plicRDF (six bounding passes) run directories, cases.tsv column 5, with the stored rank count
PL = {
    "M2_S3_pert_N32": ("roundR/M2_S3_pert_N32/PLIC6", 1),
    "M2_D_pert_N32": ("roundR/M2_D_pert_N32/PLIC6", 1),
    "M2_S3_pert_N64": ("kgrad/M2_S3_pert_N64/PLIC6", 8),
    "M2_D_pert_N64": ("kgrad/M2_D_pert_N64/PLIC6", 8),
    "M2_S3_pert_N64_co0.2": ("roundR/M2_S3_pert_N64_co0.2/PLIC6", 8),
    "M2_D_pert_N64_co0.2": ("roundC/M2_D_pert_N64_co0.2/PLIC6", 8),
    "M3_S3_poly_N32": ("roundR/M3_S3_poly_N32/PLIC6", 1),
    "M3_S3_poly_N64": ("kgrad/M3_S3_poly_N64/PLIC6", 8),
    "S3_N32_co0.5": ("roundR/S3_N32_co0.5/PLIC6", 1),
    "D_N32": ("roundR/D_N32/PLIC6", 1),
    "S3_N64_co0.5": ("kgrad/S3_N64_co0.5/PLIC6", 8),
}
# fan runs of the investigation (branch davof-inv-warpedcut) with the same rank count: gate (b)
INVREF = {
    ("M2_D_pert_N32", 1): "inv-warpedcut/j1/Dp32_F",
    ("S3_N32_co0.5", 1): "inv-warpedcut/j1/S3h32_F",
    ("M3_S3_poly_N32", 1): "inv-warpedcut/j1/poly32_F",
    ("M2_S3_pert_N64", 8): "inv-warpedcut/j2/S3p64_F",
    ("M2_D_pert_N64", 8): "inv-warpedcut/j3/Dp64_F",
    ("M3_S3_poly_N64", 8): "inv-warpedcut/j3/poly64_F",
    ("D_N64", 8): "inv-warpedcut/j4/DN64_F",
}


def ksrc(case, np):
    """the stored KCXL directory of the case: the one of this rank count, else any (np is set by the job)"""
    d = K[case]
    return d[np] if np in d else d[sorted(d)[0]]


def spec(name, src, np, keys, init, ref):
    return "%s:%s:%d:%s:%s:%s" % (name, src, np, "+".join(keys) if keys else "-", init, ref)


def init_new(case):
    return "dsol" if "_D_" in case else "sol"


jobs = []  # (job, ntasks, [specs])

# Stage 0: keys off, the new main build against the stored runs
jobs.append(("s0a", 1, [spec(c + "_K0_np1", ksrc(c, 1), 1, [], "std", "src") for c in
                         ("S3_N32_co0.5", "M2_S3_pert_N32", "M3_S3_poly_N32", "D_N32", "M1_2D_N64")]
             + [spec(c + "_P0_np1", PL[c][0], 1, [], "std", "src") for c in ("S3_N32_co0.5", "M2_S3_pert_N32", "D_N32")]))
jobs.append(("s0b", 8, [spec("S3_N64_co0.5_K0_np8", ksrc("S3_N64_co0.5", 8), 8, [], "std", "src"),
                         spec("M2_S3_pert_N64_K0_np8", ksrc("M2_S3_pert_N64", 8), 8, [], "std", "src"),
                         spec("D2_T2_N64_K0_np4", ksrc("D2_T2_N64", 4), 4, [], "std", "src"),
                         spec("M2_S3_pert_N64_P0_np8", PL["M2_S3_pert_N64"][0], 8, [], "std", "src")]))


def fan(case, np):
    return spec("%s_F_np%d" % (case, np), ksrc(case, np), np, [FAN], "std", INVREF.get((case, np), "-"))


# Part A: the fan cut on the matrix, stored setup
jobs.append(("A1", 8, [fan(c, 8) for c in ("S1_N64", "S3_N64_co0.5", "S3_N64_co0.2", "D_N64", "D_N64_co0.2",
                                              "M3_S3_poly_N64", "M3_S3_poly_N64_co0.2")]))
jobs.append(("A2", 8, [fan(c, 8) for c in ("M2_S3_pert_N64", "M2_D_pert_N64", "M2_S3_pert_N64_co0.2", "M2_D_pert_N64_co0.2")]
             + [fan(c, 4) for c in ("D2_T2_N64", "D2_T2_N128", "D2_T4_N64", "D2_T4_N128", "D2_T8_N256")]))
jobs.append(("A3", 1, [fan(c, 1) for c in ("S1_N32", "S3_N32_co0.2", "S3_N32_co0.5", "M3_S3_poly_N32", "M2_S3_pert_N32",
                                              "M2_D_pert_N32", "D2_T8_N256")] + [fan(c, 1) for c in BANDED]))
jobs.append(("A4", 8, [fan(c, n) for n in (2, 4, 8) for c in BANDED]))


# Part B: the perturbed cases in the new setup (corrected flux integration, phi from a vector potential)
#   runs of the investigation in the same setup and rank count (its own binaries, with one more print key):
#   the new main build must reproduce them
NEWREF = {
    ("M2_S3_pert_N64", "P", 1): "inv-warpedcut/s3/S3p64_P_sc1",
    ("M2_S3_pert_N64", "P", 4): "inv-warpedcut/s3/S3p64_P_sc4",
    ("M2_S3_pert_N64", "P", 8): "inv-warpedcut/s3/S3p64_P_sc8",
    ("M2_S3_pert_N64", "K", 1): "inv-warpedcut/s3/S3p64_K_sc1",
    ("M2_S3_pert_N64", "K", 8): "inv-warpedcut/s3/S3p64_K_sc8",
    ("M2_S3_pert_N64", "F", 8): "inv-warpedcut/s3/S3p64_F_sc8",
    ("M2_D_pert_N64", "P", 8): "inv-warpedcut/d1/Dp64_P_dsolc",
    ("M2_D_pert_N64", "K", 8): "inv-warpedcut/d1/Dp64_K_dsolc",
    ("M2_D_pert_N64", "F", 8): "inv-warpedcut/d1/Dp64_F_dsolc",
    ("M2_D_pert_N32", "P", 1): "inv-warpedcut/d1/Dp32_P_dsolc",
    ("M2_D_pert_N32", "K", 1): "inv-warpedcut/d1/Dp32_K_dsolc",
    ("M2_D_pert_N32", "F", 1): "inv-warpedcut/d1/Dp32_F_dsolc",
}


def new(case, row, np, extra=(), tag="c"):
    src = PL[case][0] if row == "P" else ksrc(case, np)
    keys = ([FAN] if row == "F" else []) + [DIA, COR] + list(extra)
    ref = NEWREF.get((case, row, np), "-") if not extra else "-"
    return spec("%s_%s%s_np%d" % (case, row, tag, np), src, np, keys, init_new(case), ref)


N32 = ("M2_S3_pert_N32", "M2_D_pert_N32")
jobs.append(("B1", 1, [new(c, r, 1) for c in N32 for r in "PKF"] + [new("M2_S3_pert_N64", r, 1) for r in "PKF"]))
jobs.append(("B2", 1, [new("M2_D_pert_N64", "P", 1)]))
jobs.append(("B3", 1, [new("M2_D_pert_N64", r, 1) for r in "KF"]))
jobs.append(("B4", 2, [new(c, r, 2) for c in N32 for r in "PKF"] + [new("M2_S3_pert_N64", r, 2) for r in "PKF"]))
jobs.append(("B5", 2, [new("M2_D_pert_N64", r, 2) for r in "PKF"]))
jobs.append(("B6", 4, [new(c, r, 4) for c in N32 + ("M2_S3_pert_N64", "M2_D_pert_N64") for r in "PKF"]))
jobs.append(("B7", 8, [new(c, r, 8) for c in N32 + ("M2_S3_pert_N64", "M2_D_pert_N64") for r in "PKF"]))
jobs.append(("B8", 8, [new(c, r, 8) for c in ("M2_S3_pert_N64_co0.2", "M2_D_pert_N64_co0.2") for r in "PKF"]))
# polyhedral meshes: does the corrected flux integration act (triangle count), results against the stored runs
jobs.append(("B9", 8, [spec("M3_S3_poly_N32_Pc_np1", PL["M3_S3_poly_N32"][0], 1, [DIA, COR], "std", "src"),
                        spec("M3_S3_poly_N32_Kc_np1", ksrc("M3_S3_poly_N32", 1), 1, [DIA, COR], "std", "src"),
                        spec("M3_S3_poly_N64_Pc_np8", PL["M3_S3_poly_N64"][0], 8, [DIA, COR], "std", "src"),
                        spec("M3_S3_poly_N64_Kc_np8", ksrc("M3_S3_poly_N64", 8), 8, [DIA, COR], "std", "src")]))

# Part C: twelve bounding passes on the perturbed shear N 64, corrected flux integration
C = "M2_S3_pert_N64"


def c12(row, np):
    return new(C, row, np, extra=["NAB12"], tag="c12")


def p12std(np):
    return spec("%s_Pc12std_np%d" % (C, np), PL[C][0], np, [DIA, COR, "NAB12"], "std", "-")


jobs.append(("C1", 1, [c12(r, 1) for r in "PKF"]))
jobs.append(("C2", 1, [p12std(1)]))
jobs.append(("C3", 2, [c12(r, 2) for r in "PKF"] + [p12std(2)]))
jobs.append(("C4", 8, [c12(r, n) for n in (4, 8) for r in "PKF"] + [p12std(4), p12std(8)]))


# Part T: timing, the rows interleaved three times in one job, 8 ranks, no print keys
def timing(case, newsetup):
    out = []
    for i in (1, 2, 3):
        for row in "KFP":
            src = PL[case][0] if row == "P" else ksrc(case, 8)
            keys = ([FAN] if row == "F" else []) + ([COR] if newsetup else [])
            out.append(spec("%s_%s_r%d" % (case, row + ("c" if newsetup else ""), i), src, 8, keys,
                            init_new(case) if newsetup else "std", "-"))
    return out


jobs.append(("T1", 8, timing("M2_S3_pert_N64", True)))
jobs.append(("T2", 8, timing("M2_D_pert_N64", True)))
jobs.append(("T3", 8, timing("S3_N64_co0.5", False)))
jobs.append(("T4", 8, timing("M3_S3_poly_N64", False)))

# checks
bad = 0
names = set()
for job, n, specs in jobs:
    for s in specs:
        name, src, np, keys, init, ref = s.split(":")
        if name in names:
            print("DUPLICATE name", name); bad += 1
        names.add(name)
        if int(np) > n:
            print("np above ntasks", job, name); bad += 1
        for need in ("system/fvSolution", "system/controlDict", "0.org", "constant"):
            if not os.path.exists(os.path.join(W, src, need)):
                print("MISSING", src, need); bad += 1
        if init == "sol" and not os.path.exists(os.path.join(W, src, "log.initShear")):
            print("NO log.initShear for init sol", src); bad += 1
        if init == "dsol" and "setFlow" not in open(os.path.join(W, src, "system/fvSolution")).read():
            print("NO setFlow for init dsol", src); bad += 1
        r = src if ref == "src" else (None if ref == "-" else ref)
        if r and not os.path.exists(os.path.join(W, r, "log.davofAdvectorFoam")):
            print("MISSING reference log", r); bad += 1


def md5(p):
    for q in (p, p + ".gz"):
        if os.path.exists(q):
            return hashlib.md5(open(q, "rb").read()).hexdigest()[:8]
    return "none"


for c in PL:
    if "pert" in c or "poly" in c:
        a = md5(os.path.join(W, PL[c][0], "constant/polyMesh/points"))
        b = md5(os.path.join(W, ksrc(c, PL[c][1]), "constant/polyMesh/points"))
        print("MESH %s plicRDF %s KCXL %s %s" % (c, a, b, "equal" if a == b and a != "none" else "DIFFERENT"))
        if a != b or a == "none":
            bad += 1
with open(os.path.join(W, "roundF/queue.txt"), "w") as fh:
    for job, n, specs in jobs:
        fh.write("%s|%d|%s\n" % (job, n, " ".join(specs)))
print("jobs %d runs %d problems %d" % (len(jobs), len(names), bad))
for job, n, specs in jobs:
    print("%-4s ntasks %d runs %2d" % (job, n, len(specs)))
sys.exit(1 if bad else 0)
