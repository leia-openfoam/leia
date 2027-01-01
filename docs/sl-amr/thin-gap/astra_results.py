#!/usr/bin/env python3
"""Check the rank comparison and print the cube results from astra_measure.py.

python3 astra_results.py LOCAL.csv REMOTE/*.csv > ASTRA-TABLES.md
python3 astra_results.py --gas LOCAL.csv GAS*.csv PLAIN128*.csv > GAS-TABLES.md
python3 astra_results.py --trough TROUGH*.csv PLAIN*.csv > TROUGH-TABLES.md
python3 astra_results.py --pair PAIR*.csv PLAIN*.csv > PAIR-TABLES.md
python3 astra_results.py --projection [--small] PROJECTION*.csv PLAIN*.csv > PROJECTION-TABLES.md
All selected inputs are disjoint partial tables. A missing comparison stops the read-out.
"""
import csv
import math
import sys
from pathlib import Path


LEVELS = ((32, 8), (64, 8), (128, 96))


def load(paths, arm_name="mixed"):
    rows = {}
    for path in paths:
        with Path(path).open() as stream:
            for row in csv.DictReader(stream):
                flow = row["flow"][2:]
                arm = {"cubicLatticeWallTensorKeptInflow": "plain",
                       "residualUpwind": "mixed", "gasResidual": "gas",
                       "gasTrough": "trough", "materialPair": "pair",
                       "materialProjection": "projection"}[row["model"]]
                if arm not in ("plain", arm_name):
                    continue
                n, ranks = int(row["N"]), int(row["ranks"])
                horizon = 1.6 if flow == "translation" else 3.
                when = "T" if float(row["time"]) == horizon else "T/2"
                if when == "T/2":
                    assert flow != "translation"
                    assert abs(float(row["time"]) - horizon/2) <= 1/math.sqrt(n)
                key = flow, when, arm, n, ranks
                assert key not in rows, key
                rows[key] = {k: float(v) for k, v in row.items()
                             if k not in ("flow", "model", "study")}
                r = rows[key]
                r["excess"] = (r["shape"] + r["volume"])/2
                r["missing"] = (r["shape"] - r["volume"])/2
    return rows


def check(rows, arm_name="mixed", levels=LEVELS):
    assert set(int(k[3]) for k in rows) == {n for n, ranks in levels}
    for n, ranks in levels:
        for flow in ("deformation", "shear", "translation"):
            for when in (("T",) if flow == "translation" else ("T/2", "T")):
                assert (flow, when, arm_name, n, ranks) in rows
    for (flow, when, arm, n, ranks), a in rows.items():
        assert all(map(math.isfinite, a.values()))
        b = rows[flow, when, "plain", n, 8 if n < 128 else 96]
        for field in ("steps", "time", "exact"):
            assert a[field] == b[field], (field, a, b)
        assert a["bound"] <= 1e-12
        assert min(a["excess"], a["missing"]) >= -1e-12
        if flow != "translation":
            ref = lambda r: r["liquid"] - r["volume"]
            assert abs(ref(a) - ref(b)) < 1e-6, (a, b)
        if arm == arm_name and n <= 64:
            c = rows[flow, when, arm, n, 4]
            for field in ("generated", "lost"):
                assert a[field] == c[field], (field, a, c)
            for field in ("shape", "volume"):
                tol = 1e-13 if flow == "translation" else 1e-10
                assert abs(a[field] - c[field]) < tol, (field, a, c)
    for n, ranks in levels:
        for arm in ("plain", arm_name):
            t = rows["translation", "T", arm, n, ranks]
            assert t["shape"] < 1e-10 and t["generated"] == t["lost"] == 0
    if arm_name == "mixed":
        for n in (32, 64):
            t = rows["translation", "T", arm_name, n, 8]
            assert abs(t["shape"] - {32: 1.509e-11, 64: 3.204e-11}[n]) < 1e-13
    base = rows["deformation", "T/2", "plain", 64, 8]
    test = rows["deformation", "T/2", arm_name, 64, 8]
    if arm_name in ("gas", "trough", "pair", "projection"):
        assert test["lost"] <= base["lost"]
        assert test["missing"] <= base["missing"]
    assert 2*test["generated"] < base["generated"]
    assert abs(test["volume"]) < abs(base["volume"])
    if arm_name in ("trough", "pair", "projection"):
        for n, ranks in levels:
            a = rows["deformation", "T/2", arm_name, n, ranks]
            b = rows["deformation", "T/2", "plain", n, ranks]
            for key in ("generated", "lost", "excess", "missing"):
                assert a[key] < b[key], (key, a, b)
            if arm_name in ("pair", "projection"):
                a = rows["deformation", "T", arm_name, n, ranks]
                b = rows["deformation", "T", "plain", n, ranks]
                for key in ("generated", "lost"):
                    assert a[key] <= b[key], (key, a, b)
    for when in ("T/2", "T"):
        assert (rows["shear", when, arm_name, 64, 8]["shape"] <=
                2*rows["shear", when, "plain", 64, 8]["shape"])


def order(a, b, field):
    x, y = abs(a[field]), abs(b[field])
    if not x or not y:
        return "n/a"
    power = 3 if field in ("generated", "lost") else 0
    return f"{math.log2(x/y) + power:.2f}"


def tables(rows, arm_name="mixed", levels=LEVELS):
    source, model = {"mixed": ("139bad5f", "residualUpwind"),
                     "gas": ("579938c4", "gasResidual"),
                     "trough": ("194a0507", "gasTrough"),
                     "pair": ("4ebf3b62", "materialPair"),
                     "projection": ("ba18d986", "materialProjection")}[arm_name]
    print(f"""# Transport of a quadratic sphere on uniform hexahedra

The solver source is {source}. The plain arm uses
`cubicLatticeWallTensorKeptInflow` and the {arm_name} arm uses `{model}`.
Columns G and L count generated and lost liquid centers. The exact column
counts negative reference samples. Shape is the L1 volume fraction error.
Volume is the signed difference from the reference at the same time.
Both use the initial volume in the reversed flows and the remaining exact
volume at T in translation. V/V₀ compares computed liquid directly with
the initial volume. In translation the sphere leaves the box.

The gradient columns give the mean and root mean square of the norm of
the difference of the two fitted gradients, over |ψ_exact| < h on complete
stencils. The same fit acts on the computed and the traced reference data.
For each error the order is log₂ of the coarse to fine ratio of magnitudes.
G and L use the corresponding cell volumes before taking this ratio.
Zero counts have no logarithmic order. Round-off orders have no accuracy
interpretation. The four-rank checks are in ASTRA-LOG.md.

In deformation, excess and missing liquid integrate the positive and
negative parts of the local volume fraction error, divided by V₀.
Their sum gives shape and their difference gives signed volume error.
The reference column gives the volume of the traced indicator over V₀.""")
    if levels != LEVELS:
        print("\n**Incomplete solver ladder.** The 128³ solver results are missing. "
              "Orders below describe only the 32³ to 64³ interval. "
              "See ASTRA-LOG.md for the separate prototype tests.")
    if arm_name in ("pair", "projection"):
        print(f"\nThe {arm_name} arm uses the cubicLatticeTensorInterpolant reconstruction "
              f"and {model} correction. On physical wall stencils the "
              "scalar uses the original wall update.")
    if arm_name == "gas":
        print("\nThe plain controls at N = 32 and 64 come from 139bad5f. "
              "At N = 128 both arms use 579938c4.")
    for flow in ("deformation", "shear", "translation"):
        for when in (("T",) if flow == "translation" else ("T/2", "T")):
            print(f"\n## {flow.capitalize()} at {when}\n")
            print("| Arm | N | Ranks | Steps | t | Exact | G | L | Shape | Volume | V/V₀ | Gradient L1 | Gradient L2 |")
            print("|" + "---|"*13)
            orders = []
            for arm in ("plain", arm_name):
                prev = None
                for n, ranks in levels:
                    r = rows[flow, when, arm, n, ranks]
                    print(f"| {arm} | {n} | {ranks} | {r['steps']:.0f} | {r['time']:.7g} | "
                          f"{r['exact']:.0f} | {r['generated']:.0f} | {r['lost']:.0f} | "
                          f"{r['shape']:.6g} | {r['volume']:+.6g} | {r['liquid']:.6g} | "
                          f"{r['gradL1']:.5g} | {r['gradL2']:.5g} |")
                    if prev:
                        cols = ("generated", "lost", "shape", "volume", "gradL1", "gradL2")
                        p = " | ".join(order(prev, r, k) for k in cols)
                        orders.append(f"| {arm} | {n//2} to {n} | {p} |")
                    prev = r
            print("\n| Arm | N | p(G) | p(L) | p(shape) | p(volume) | p(gradient L1) | p(gradient L2) |")
            print("|" + "---|"*8)
            print("\n".join(orders))
            if flow != "deformation":
                continue
            print("\n| Arm | N | Reference | Excess | Missing | p(excess) | p(missing) |")
            print("|" + "---|"*7)
            for arm in ("plain", arm_name):
                prev = None
                for n, ranks in levels:
                    r = rows[flow, when, arm, n, ranks]
                    p = " | ".join(order(prev, r, k) if prev else "–"
                                   for k in ("excess", "missing"))
                    print(f"| {arm} | {n} | {r['liquid']-r['volume']:.6g} | "
                          f"{r['excess']:.6g} | {r['missing']:.6g} | {p} |")
                    prev = r


if __name__ == "__main__":
    paths = sys.argv[1:]
    name = "mixed"
    if paths and paths[0] in ("--gas", "--trough", "--pair", "--projection"):
        name = paths[0][2:]
        paths = paths[1:]
    levels = LEVELS
    if paths and paths[0] == "--small":
        levels = LEVELS[:2]
        paths = paths[1:]
    data = load(paths, name)
    check(data, name, levels)
    tables(data, name, levels)
