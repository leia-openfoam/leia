#!/usr/bin/env python3
"""The kinematic solver on an adapted mesh: the metric vector of a reversed flow per case.

Usage:
  make_amr_kinematic_table.py <case dir> [<case dir> ...] [--ref <case dir> ...] [--out <csv>]

Per case (leiaSemiLagrangeLevelSetFoam.csv, gradPsiError.csv, log.leiaSemiLagrangeLevelSetFoam):
the state (workflow/scripts/foam_log_state.sh), the steps, the shape error E_GEOM_ALPHA_REL and
the volume error |E_VOL_ALPHA_REL| at T/2 and T (the row nearest to T/2, and the last
row), the band gradient error E_NARROW_L2_GRAD_PSI at T/2 (a reversed flow: the gradient is read
at T/2), the redistributions in the time loop ("Distributing the mesh" after the first
"Time = " line), the steps with a seed cell below the finest level, the mean cell count after a
mesh change, and the wall clock (ELAPSED_CLOCK_TIME of the last row).
With --ref, every case is also printed as a ratio to the reference case of the same finest
size (MEAN_DELTA_X of the uniform reference equal to the finest size of the case). L1 and L2
norms only; no L_inf. CLAUDE.md "Reversed flow: read the right instant".
"""
import argparse
import csv
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))


def rows(path):
    with open(path) as f:
        return [{k: float(v) for k, v in r.items() if v not in ("", None)} for r in csv.DictReader(f)]


def at(rs, t):
    """The row whose TIME is nearest to t. Until 2026-12-08 this was the first row with
    TIME >= t; a T/2 write at 1.4986 (the 1/256 runs) was then skipped and the row at T was
    reported as the value at T/2."""
    return min(rs, key=lambda r: abs(r["TIME"] - t)) if rs else {}


def case_vector(d):
    out = {"case": d}
    log = os.path.join(d, "log.leiaSemiLagrangeLevelSetFoam")
    st = subprocess.run(["bash", os.path.join(HERE, "foam_log_state.sh"), log],
                        capture_output=True, text=True).stdout.split()
    out["state"] = st[0] if st else "MISSING"
    csvp = os.path.join(d, "leiaSemiLagrangeLevelSetFoam.csv")
    if not os.path.exists(csvp) or os.path.getsize(csvp) == 0:
        return out          # a case that has not run (or not written a row) yet
    m = rows(csvp)
    g = rows(os.path.join(d, "gradPsiError.csv")) if os.path.exists(os.path.join(d, "gradPsiError.csv")) else []
    if not m:
        return out
    T = m[-1]["TIME"]
    half, fin = at(m, 0.5 * T), m[-1]
    out.update({
        "T": T, "h": fin.get("DELTA_X"),
        "shapeHalf": half.get("E_GEOM_ALPHA_REL"), "shapeT": fin.get("E_GEOM_ALPHA_REL"),
        "volumeHalf": abs(half.get("E_VOL_ALPHA_REL", float("nan"))),
        "volumeT": abs(fin.get("E_VOL_ALPHA_REL", float("nan"))),
        "gradBandHalf": at(g, 0.5 * T).get("E_NARROW_L2_GRAD_PSI") if g else None,
        "wallClock": fin.get("ELAPSED_CLOCK_TIME"),
    })
    if os.path.exists(log):
        on, nred, nseed, cells, nsteps = False, 0, 0, [], 0
        with open(log, errors="replace") as f:
            for line in f:
                if line.startswith("Time = "):
                    on = True
                    nsteps += 1
                if on and "Distributing the mesh" in line:
                    nred += 1
                if on and "seed cells below the finest level" in line:
                    mm = re.search(r"seed cells below the finest level (\d+)", line)
                    if mm and int(mm.group(1)) > 0:
                        nseed += 1
                mm = re.search(r"(?:Un)?[Rr]efined from \d+ to (\d+) cells", line)
                if mm:
                    cells.append(int(mm.group(1)))
        out.update({"steps": nsteps, "redistributions": nred, "seedBelowFinestSteps": nseed,
                    "meanCells": sum(cells) / len(cells) if cells else None})
    return out


def fmt(v):
    if v is None:
        return "-"
    if isinstance(v, float):
        return "%.5g" % v
    return str(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs="+")
    ap.add_argument("--ref", nargs="*", default=[])
    ap.add_argument("--out")
    a = ap.parse_args()
    keys = ["state", "steps", "h", "shapeHalf", "shapeT", "volumeHalf", "volumeT", "gradBandHalf",
            "redistributions", "seedBelowFinestSteps", "meanCells", "wallClock"]
    refs = [case_vector(r) for r in a.ref]
    table = []
    for d in a.cases:
        v = case_vector(d)
        table.append(v)
        print(os.path.basename(os.path.dirname(d.rstrip("/"))) + "/" + os.path.basename(d.rstrip("/")))
        print("   " + "  ".join("%s %s" % (k, fmt(v.get(k))) for k in keys))
        for r in refs:
            if r.get("h") and v.get("h") and abs(r["h"] - v["h"]) < 1e-12:
                ratios = {k: (v[k] / r[k]) if (v.get(k) and r.get(k)) else None
                          for k in ("shapeHalf", "shapeT", "volumeHalf", "volumeT", "gradBandHalf")}
                print("   / uniform h = %s: %s  (uniform wall clock %s)" % (
                    fmt(r["h"]), "  ".join("%s %s" % (k, fmt(x)) for k, x in ratios.items()),
                    fmt(r.get("wallClock"))))
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["case"] + keys + ["T"], extrasaction="ignore")
            w.writeheader()
            for v in table:
                w.writerow(v)


if __name__ == "__main__":
    main()
