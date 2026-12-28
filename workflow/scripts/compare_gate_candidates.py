#!/usr/bin/env python3
"""Compare the candidates of a method gate with ONE OF THEM as the reference (STATUS 11.49 item 135).

The gate compares every candidate with `baseline`, the repository default. The candidates OM1K0, OM1K0LU and OM1K0PLU
are variants of OM1, so their pre-registered limits (header of config/candidates/OM1K0.yaml) are against OM1:
  L1  every case COMPLETED;
  L2  at the finest rung no error above 1.1 times the reference, no least-squares order more than 0.3 lower; a value
      below its floor (velocity 1e-8 m/s, relative volume and bounds 1e-6) passes;
  L3  droplet at rest, every rung: L2 of the velocity at T at most 1.2 times the value at T/2, or below 1e-8 m/s;
  L4  |decay rate - Lamb| at the finest rung at most <target ratio of the candidate file> times the reference; with a
      second-order convection scheme (not `upwind`) the rate is also at most 0.5 1/s below Lamb;
  L5  seam of the gate.

Usage (after make_gate_summary.py for every candidate):
  compare_gate_candidates.py --summary-root studies/methodGate2D_summary --reference OM1
      --candidates OM1K0+OM1K0LU+OM1K0PLU [--show baseline] [--out <file.csv>]
Exit code 0: the comparison ran (a FAIL is a result). 2: the reference is incomplete, no verdict.
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import richardson  # noqa: E402

FLOOR = {"l2MagUPrime": 1e-8, "meanMagUPrime": 1e-8, "volumeError": 1e-6, "volumeErrorHalf": 1e-6, "boundsError": 1e-6}
METRICS = ["shapeError", "gradientBandError", "gradientDistBandError", "volumeError", "volumeErrorHalf", "boundsError",
           "meanMagUPrime", "l2MagUPrime", "pressureJumpError", "curvatureError", "travelledFractionError", "qError"]
OSC = ["oscDampingRate", "dampingError", "oscPeriod", "lambPeriod"]
FLOW_CSV = "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"


def num(x):
    return float(x) if x not in ("", None) else None


def load(root, cand):
    with open(os.path.join(root, cand, "summary.csv")) as fh:
        rows = list(csv.DictReader(fh))
    with open(os.path.join(root, cand, "seam.csv")) as fh:
        seam = list(csv.DictReader(fh))
    with open(os.path.join(root, cand, "candidate.json")) as fh:
        meta = json.load(fh)
    for r in rows:
        r["N"], r["h"] = int(r["N"]), float(r["h"])
    return {"rows": sorted(rows, key=lambda r: r["N"]), "seam": seam, "meta": meta}


def order(rows, metric):
    v = [num(r.get(metric)) for r in rows]
    return richardson.lsq_order([r["h"] for r in rows], v) if len(v) > 1 and all(v) else None


def rest_growth(case_dir):
    """(L2 at T/2, L2 at T, mean over the third quarter, mean over the last quarter) of the droplet at rest."""
    with open(os.path.join(REPO, case_dir, FLOW_CSV)) as fh:
        ts = [(float(r["TIME"]), float(r["l2MagUPrime"])) for r in csv.DictReader(fh)]
    end = ts[-1][0]
    half = min(ts, key=lambda p: abs(p[0] - 0.5*end))[1]
    q3 = [u for t, u in ts if 0.5*end < t <= 0.75*end]
    q4 = [u for t, u in ts if t > 0.75*end]
    return half, ts[-1][1], sum(q3)/max(len(q3), 1), sum(q4)/max(len(q4), 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary-root", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--candidates", required=True, help="'+'-separated")
    ap.add_argument("--show", default="", help="'+'-separated, shown and not scored")
    ap.add_argument("--out", default=None, help="CSV of the table")
    a = ap.parse_args()
    ref, cands = a.reference, a.candidates.split("+")
    names = [n for n in a.show.split("+") if n] + [ref] + cands
    data = {n: load(a.summary_root, n) for n in names}
    fail = {n: [] for n in names}
    table = []

    for arm in dict.fromkeys(r["arm"] for r in data[ref]["rows"]):
        rows = {n: [r for r in data[n]["rows"] if r["arm"] == arm] for n in names}
        print(f"\n== {arm}, N = {' '.join(str(r['N']) for r in rows[ref])}")
        for n in names:
            bad = [f"N={r['N']} {r['state']}" for r in rows[n] if r["state"] != "COMPLETED"]
            if bad or not rows[n]:
                fail[n].append(f"L1 {arm}: {', '.join(bad) or 'no case'}")
        for m in METRICS + (OSC if arm == "oscillating" else []):
            if all(num(r.get(m)) is None for n in names for r in rows[n]):
                continue
            for n in names:
                v = [num(r.get(m)) for r in rows[n]]
                p = order(rows[n], m) if m in METRICS and m != "boundsError" else None
                txt = ["" if x is None else f"{x:.4g}" for x in v]
                print(f"  {m:23s} {n:9s} " + " ".join(f"{t or '-':>10s}" for t in txt)
                      + (f"   order {p:.2f}" if p is not None else ""))
                table.append({"arm": arm, "metric": m, "candidate": n, "N": " ".join(str(r["N"]) for r in rows[n]),
                              "values": " ".join(t or "-" for t in txt), "order": "" if p is None else f"{p:.2f}"})
            if m not in METRICS or not rows[ref]:
                continue
            x0, p0 = num(rows[ref][-1].get(m)), order(rows[ref], m)
            for n in cands:
                x = num(rows[n][-1].get(m)) if rows[n] else None
                if x is None or x0 is None or x <= FLOOR.get(m, 0.0):
                    continue
                if x > 1.1*x0:
                    fail[n].append(f"L2 {arm} {m} at N={rows[n][-1]['N']}: {x:.3g} against {x0:.3g}"
                                   + (f" (ratio {x/x0:.2f})" if x0 else ""))
                p = order(rows[n], m)
                if m != "boundsError" and None not in (p, p0) and p < p0 - 0.3:
                    fail[n].append(f"L2 {arm} {m}: order {p:.2f} against {p0:.2f}")

    print("\n== at rest: L2 of the velocity at T/2, at T, mean of quarter 3, mean of quarter 4")
    for n in names:
        for r in data[n]["rows"]:
            if r["arm"] != "stationary" or r["state"] != "COMPLETED":
                continue
            half, end, q3, q4 = rest_growth(r["caseDir"])
            print(f"  {n:9s} N={r['N']:4d} {half:.3e} {end:.3e} {q3:.3e} {q4:.3e}")
            if end > 1.2*half and end > FLOOR["l2MagUPrime"]:
                fail[n].append(f"L3 at rest N={r['N']}: {end:.3g} at T against {half:.3g} at T/2")

    osc = {n: [r for r in data[n]["rows"] if r["arm"] == "oscillating"] for n in names}
    for n in cands:
        limit = float(data[n]["meta"]["target"]["ratioToBaselineAtFinest"])
        c, b = (osc[n] or [{}])[-1], (osc[ref] or [{}])[-1]
        e, e0 = num(c.get("dampingError")), num(b.get("dampingError"))
        if e is None or not e0:
            fail[n].append("L4 decay rate not available")
            continue
        print(f"decay rate {n} N={c['N']}: {num(c['oscDampingRate']):.3f} 1/s, Lamb {num(c['lambDamping']):.3f}, "
              f"error ratio to {ref} {e/e0:.3f} (limit {limit})")
        if e/e0 > limit:
            fail[n].append(f"L4 error ratio of the decay rate {e/e0:.2f} above {limit}")
        if (data[n]["meta"]["tokens"].get("MOMENTUM_DIV_SCHEME") != "upwind"
                and num(c["oscDampingRate"]) < num(c["lambDamping"]) - 0.5):
            fail[n].append(f"L4 decay rate {num(c['oscDampingRate']):.2f} more than 0.5 1/s below Lamb")

    for n in names:
        for s in data[n]["seam"]:
            if s.get("verdict") in ("FAIL", "MISSING"):
                fail[n].append(f"L5 {s.get('decomposition')} {s.get('csv', '')} {s.get('verdict')} "
                               f"{s.get('worstColumn', '')} {s.get('maxColumnScaledDiff', '')}")

    print(f"\n== limits against {ref}")
    invalid = any(x.startswith("L1") for x in fail[ref])
    for n in names:
        head = ("shown only" if n not in cands + [ref] else "reference, " + ("INCOMPLETE" if invalid else "complete")
                if n == ref else "NO VERDICT" if invalid else "FAIL" if fail[n] else "PASS")
        print(f"{n}: {head}")
        for x in fail[n]:
            print(f"   {x}")
    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(table[0]))
            w.writeheader()
            w.writerows(table)
    return 2 if invalid else 0


if __name__ == "__main__":
    sys.exit(main())
