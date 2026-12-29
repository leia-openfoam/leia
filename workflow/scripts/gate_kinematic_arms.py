#!/usr/bin/env python3
"""Tables of the kinematic arms of the 2D method gate with derived variants (STATUS 11.49 item 143).

    gate_kinematic_arms.py --studies studies --base methodGate2D_baseline --arms B=,P=P143,X=X143 --out <dir>

Reads <studies>/<base>_{exact1D,shear,seamNp1,seamNp8}<suffix>/<case>_0000i and writes
<out>/methodGate2D_kinematic_{exact1D,shear,seam}.csv. L2 and integral metrics, no L_inf.
exact1D: interface position from the phase volume (cross section 0.05^2, exact 0.25 e^t).
shear (reversed): gradient at T/2, shape at T, volume at both. Order: least squares over
the ladder; pairwise orders next to it. Standard library only.
"""
import argparse
import csv
import glob
import json
import math
import os


def rows(path):
    with open(path) as f:
        return [{k: float(v) if v not in ("", None) else math.nan for k, v in r.items()} for r in csv.DictReader(f)]


def at(rs, t):
    """The row nearest to t, as in make_gate_summary.py; more than one time step away is an error."""
    i = min(range(len(rs)), key=lambda k: abs(rs[k]["TIME"] - t))
    r, j = rs[i], max(i, 1)
    if abs(r["TIME"] - t) > rs[j]["TIME"] - rs[j-1]["TIME"]:
        raise SystemExit(f"no row at t = {t}: nearest {r['TIME']}")
    return r


def order(h, e):
    if any(not x > 0 for x in e):
        return math.nan
    x, y = [math.log(v) for v in h], [math.log(v) for v in e]
    mx, my = sum(x)/len(x), sum(y)/len(y)
    return sum((a - mx)*(b - my) for a, b in zip(x, y))/sum((a - mx)**2 for a in x)


def cases(root):
    out = []
    for d in sorted(glob.glob(os.path.join(root, "*_0000?"))):
        t = json.load(open(os.path.join(d, "case_params.json")))["tokens"]
        a = rows(os.path.join(d, "leiaSemiLagrangeLevelSetFoam.csv"))
        g = rows(os.path.join(d, "gradPsiError.csv"))
        out.append((int(t["N_CELLS"]), float(t["END_TIME"]), a, g))
    return sorted(out, key=lambda c: c[0])


def shear(c):
    N, T, a, g = c
    return {"N": N, "shape_T": at(a, T)["E_GEOM_ALPHA_REL"], "volume_T": abs(at(a, T)["E_VOL_ALPHA_REL"]),
            "volume_half": abs(at(a, T/2)["E_VOL_ALPHA_REL"]), "volume_half_signed": at(a, T/2)["E_VOL_ALPHA_SIGNED_REL"],
            "gradL2_half": at(g, T/2)["E_NARROW_L2_GRAD_PSI"], "gradL2_0": at(g, 0)["E_NARROW_L2_GRAD_PSI"],
            "gradMean_half": at(g, T/2)["NARROW_MEAN_MAG_GRAD_PSI"]}


def exact1d(c):
    N, T, a, g = c
    dx = at(a, T)["E_VOL_ALPHA"]/0.05**2
    return {"N": N, "gradMean": at(g, T)["NARROW_MEAN_MAG_GRAD_PSI"], "position_error": abs(dx - 0.25*(math.e**T - 1))}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--studies", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--arms", required=True)
    ap.add_argument("--out", required=True)
    o = ap.parse_args()
    arms = [s.split("=") for s in o.arms.split(",")]
    root = lambda arm, suf: os.path.join(o.studies, f"{o.base}_{arm}{suf}")
    os.makedirs(o.out, exist_ok=True)
    for arm, fn, metrics in (("exact1D", exact1d, ["position_error"]),
                             ("shear", shear, ["shape_T", "volume_T", "volume_half", "gradL2_half"])):
        res = []
        for name, suf in arms:
            v = [fn(c) for c in cases(root(arm, suf))]
            for i, r in enumerate(v):
                r = {"arm": name, **r}
                for m in metrics:
                    r["pairOrder_" + m] = "" if i == 0 else math.log(v[i-1][m]/v[i][m])/math.log(v[i]["N"]/v[i-1]["N"]) if v[i][m] > 0 else ""
                    r["order_" + m] = order([1/q["N"] for q in v], [q[m] for q in v]) if i == len(v) - 1 else ""
                res.append(r)
        write(os.path.join(o.out, f"methodGate2D_kinematic_{arm}.csv"), res)
    res = []
    for name, suf in arms:
        ref = shear(cases(root("shear", suf))[0])
        for np_ in (1, 8):
            v = shear(cases(root(f"seamNp{np_}", suf))[0])
            res.append({"arm": name, "N": v["N"], "ranks": f"{np_} vs 4",
                        **{m: abs(v[m] - ref[m])/abs(ref[m]) for m in ("shape_T", "volume_T", "volume_half", "gradL2_half")}})
    write(os.path.join(o.out, "methodGate2D_kinematic_seam.csv"), res)


def write(path, res):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0]), lineterminator="\n")
        w.writeheader()
        for r in res:
            w.writerow({k: f"{v:.5g}" if isinstance(v, float) else v for k, v in r.items()})
    print(path)
    print(open(path).read())


if __name__ == "__main__":
    main()
