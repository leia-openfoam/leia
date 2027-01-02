#!/usr/bin/env python3
"""Compare the paired static and blastAMR runs on the intermediate ladder.

Run in the clone root. Read only the measurement files written by
astra_measure.py and astra_amr.py and the matching solver CSV files.
No interpolation between writes. Use the actual reference at each write.
"""
import argparse
import csv
from math import log, pi
from pathlib import Path

root = Path("studies")
volume = 4*pi*0.15**3/3
sizes = (32, 48, 64)
flows = ("Deformation", "Shear", "Translation")
arms = ("Plain", "Projection")


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def measurements(adaptive, flow, arm, n, ranks):
    if adaptive:
        file = f"astra-m-{arm}-{flow}{n}r{ranks}M3.csv"
        # M4 adds end-time C and V without changing the stepping law.
        final = file.replace("M3.csv", "M4.csv")
        if (root/final).is_file():
            file = final
        elif flow == "Shear" and arm == "Projection" and n == 64:
            # The M3 write omitted C,V and the mesh changed on its last step.
            return {}
    else:
        file = f"astra-{arm}{flow}{n}r{ranks}Flux.csv"
    if not (root/file).exists():
        return {}
    rows = read(root/file)
    assert len(rows) == (1 if flow == "Translation" else 2), file
    data = {}
    for r in rows:
        assert int(r["ranks"]) == ranks and int(r.get("finest", r.get("N"))) == n
        assert r["flow"] == "3D"+flow.lower() and float(r["bound"]) <= 1e-12
        t = float(r["time"])
        stage = "T" if flow == "Translation" or t > 2 else "half"
        assert stage not in data
        if adaptive:
            shape, signed = float(r["shape"]), float(r["signed"])
            seconds, relative = float(r["seconds"]), float(r["shapeRel"])
        else:
            idx = {32: 0, 48: 0, 64: 1}[n]
            case = root/"slAmr"/r["study"]/f'{r["flow"]}_{idx:05}'
            history = read(case/"leiaSemiLagrangeLevelSetFoam.csv")
            a = min(history, key=lambda a: abs(float(a["TIME"])-t))
            assert abs(float(a["TIME"])-t) < 1e-4
            t = float(a["TIME"])
            shape = float(a["E_GEOM_ALPHA"])/volume
            signed = float(a["E_VOL_ALPHA_SIGNED"])/volume
            seconds = float(a["ELAPSED_CLOCK_TIME"])
            relative = float(a["E_GEOM_ALPHA_REL"])
        g, l = int(r["generated"]), int(r["lost"])
        data[stage] = dict(time=t, steps=int(r["steps"]), ranks=ranks,
                           cells=int(r.get("cells", n**3*(1+(flow == "Translation")))),
                           fine=int(r.get("fine", n**3*(1+(flow == "Translation")))),
                           exact=int(r["exact"]), G=g, L=l,
                           Gvol=float(r.get("genFine", g))/n**3/volume,
                           Lvol=float(r.get("lostFine", l))/n**3/volume,
                           shape=shape, signed=signed, relative=relative,
                           L1=float(r["gradL1"]), L2=float(r["gradL2"]),
                           seconds=seconds)
    return data


def order(a, b, ratio):
    if a*b == 0:
        return "—"
    return f"{log(abs(a/b))/log(ratio):.2f}"


def output(adaptive, flow, partial):
    print("##", "blastAMR" if adaptive else "Uniform", flow.lower()+"\n")
    rows = {}
    checks = []
    for n in sizes:
        cases = {(arm, rank): measurements(adaptive, flow, arm, n, rank)
                 for arm in arms for rank in (4, 8)}
        rank = next((p for p in (8, 4) if all(cases[arm, p] for arm in arms)), None)
        if rank is None:
            if partial:
                continue
            raise RuntimeError(f"Unpaired {adaptive=} {flow} {n}")
        for stage, a in cases["Plain", rank].items():
            b = cases["Projection", rank][stage]
            assert a["steps"] == b["steps"] and abs(a["time"]-b["time"]) < 1e-9, (a, b)
            if not partial:
                if flow == "Deformation":
                    assert all(b[k] < a[k] for k in ("Gvol", "Lvol", "shape"))
                    if stage == "half":
                        assert abs(b["signed"]) < abs(a["signed"])
                        if n == 64:
                            assert 2*b["Gvol"] < a["Gvol"]
                elif flow == "Shear":
                    assert b["shape"] <= 2*a["shape"]
                else:
                    assert a["G"] == a["L"] == b["G"] == b["L"] == 0
                assert cases["Projection", 4] and cases["Projection", 8]
            for arm, r in zip(arms, (a, b)):
                rows[stage, arm, n] = r
            if cases["Projection", 4] and cases["Projection", 8]:
                x = cases["Projection", 4][stage]
                y = cases["Projection", 8][stage]
                if not partial:
                    assert all(x[k] == y[k] for k in ("steps","G","L","cells","fine"))
                    assert all(abs(x[k]-y[k]) < 1e-10 for k in
                               ("time","shape","signed","relative"))
                checks.append((n, stage, x, y))
    if not rows:
        return
    print("| N | MPI | Step count | t | Arm | Cells | Finest | G/L | G volume | L volume | Shape | Signed | Relative shape | Gradient L1 | Gradient L2 | s |")
    print("|" + "---|"*16)
    for (stage, arm, n), r in rows.items():
        print(f"| {n} | {r['ranks']} | {r['steps']} | {r['time']:.8g} | {arm} | "
              f"{r['cells']} | {r['fine']} | {r['G']}/{r['L']} | "
              f"{r['Gvol']:.5g} | {r['Lvol']:.5g} | {r['shape']:.6g} | "
              f"{r['signed']:+.6g} | {r['relative']:.6g} | "
              f"{r['L1']:.5g} | {r['L2']:.5g} | {r['seconds']:g} |")
    if flow != "Translation" and len(rows) == 12:
        print("\n| Write | Arm | N | G volume | L volume | Shape | Absolute signed | Gradient L1 | Gradient L2 |")
        print("|" + "---|"*9)
        for stage in ("half", "T"):
            for arm in arms:
                for lo, hi in zip(sizes, sizes[1:]):
                    a, b = rows[stage, arm, lo], rows[stage, arm, hi]
                    rates = [order(a[k], b[k], hi/lo) for k in
                             ("Gvol", "Lvol", "shape", "signed", "L1", "L2")]
                    print(f"| {stage} | {arm} | {lo}–{hi} | " + " | ".join(rates) + " |")
    if checks:
        print("\n| N | Write | Steps 4/8 | Time difference | Δ cells | Δ G | Δ L | Δ shape | Δ signed | Δ gradient L2 |")
        print("|" + "---|"*10)
        for n, stage, x, y in checks:
            delta = [f"{x[k]-y[k]:.3g}" for k in
                     ("time", "cells", "G", "L", "shape", "signed", "L2")]
            print(f"| {n} | {stage} | {x['steps']}/{y['steps']} | " + " | ".join(delta) + " |")
    print()


def physical(adaptive, partial):
    print("##", "blastAMR" if adaptive else "Uniform", "forward quadrature\n")
    print("Liquid and the positive (excess) and negative (missing) parts of the")
    print("cellwise volume discrepancy are fractions of the initial sphere volume.")
    print("The last columns subtract the coarser estimates from the finer ones.")
    print("At N = 32 and 64 use 96 and 192 samples per diameter and 100 and")
    print("200 RK4 steps. At 48 use 144 and 288 with 150 and 300 steps to")
    print("align the sampling lattice with the cell faces at return.\n")
    print("| N | t | Arm | Liquid | Excess | Missing | Shape | Δ excess | Δ missing |")
    print("|" + "---|"*9)
    for n in sizes:
        tables = []
        for m in ((144, 288) if n == 48 else (96, 192)):
            name = (f"astra-amr-volume-{n}-{m}-{100*m//96}.csv" if adaptive else
                    f"astra-flux-vol-{n}-{m}.csv")
            if not (root/name).exists() and partial:
                break
            tables.append(read(root/name))
        if len(tables) != 2:
            continue
        a, b = tables
        assert len(a) == len(b)
        for table in (a, b):
            for op in arms:
                assert sum(op in r["study"] for r in table) == 2
            for y in (r for r in table if "Projection" in r["study"]):
                x = next(r for r in table if r["study"] == y["study"].replace("Projection","Plain")
                         and r.get("time",r.get("t")) == y.get("time",y.get("t")))
                assert all(float(y[k]) < float(x[k]) for k in ("excess","missing"))
        for x, y in zip(a, b):
            assert x["study"] == y["study"]
            assert int(y["samples"]) == (12508816 if n == 48 else 3706160)
            assert int(y.get("finest", y.get("N"))) == n
            t = y.get("time", y.get("t"))
            assert t == x.get("time", x.get("t"))
            arm = next(op for op in (*arms, "Tensor") if op in y["study"])
            liquid = float(y.get("volume", y.get("liquid")))
            e, m = float(y["excess"]), float(y["missing"])
            assert abs(liquid-1-e+m) < 1e-10
            print(f"| {n} | {float(t):.7g} | {arm} | {liquid:.6f} | {e:.6f} | "
                  f"{m:.6f} | {e+m:.6f} | {e-float(x['excess']):+.6f} | "
                  f"{m-float(x['missing']):+.6f} |")
    if not adaptive:
        print()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial", action="store_true", help="omit unpaired resolutions")
    args = parser.parse_args()
    print("""# Intermediate cubic ladder

Uniform cubes and cubes refined twice by blastAMR. N is the inverse
finest spacing. G/L count wrong center signs. Sign volumes sum whole
cell volumes, including any coarse cells, and divide by the initial
sphere volume. These are separate from integrated phase errors.
Shape and signed compare the numerical indicator with the indicator
of the traced field, in units of the initial analytical sphere volume.
Relative shape divides by the traced indicator volume at the write.
Use that column for translation through the outlet. Gradient errors
use complete fine stencils in the reference shell. Seconds accumulate
from startup. Each time is the actual solver write nearest the target.

Orders use log(error ratio) divided by log(resolution ratio).
A dash means at least one error vanished. No order is fitted to translation.
Rank differences are projection on four ranks minus eight.
The resolution ratios are 1.5 and 4/3. These short intervals
measure sensitivity, without establishing an asymptotic order.
""")
    for adaptive in (False, True):
        for flow in flows:
            output(adaptive, flow, args.partial)
        physical(adaptive, args.partial)
