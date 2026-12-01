#!/usr/bin/env python3
"""Join the static curvature gate on banded meshes with its uniform twin.

Usage: make_curvature_band_table.py <band study dir> <uniform study dir> [model]

Reads, per case, case_params.json (N_CELLS, REFINE_BAND_CELLS),
refinedBand.csv (fineLayersWorst, bufferCellsL1, nCells) and the row of the
model (default solverCellCentreInverse, FOOT_POINT 1) of
leiaTestFaceCurvature.csv. Prints one CSV row per case with the ratio of
E_L1, E_L2 and E_L2_FORCEW to the uniform twin at the same N_CELLS, and the
fitted order of each error over the three finest rungs, per band width.
L_inf is not printed: it is not a criterion (CLAUDE.md).
"""
import csv, glob, json, math, os, sys


def model_row(case, model):
    with open(os.path.join(case, "leiaTestFaceCurvature.csv")) as f:
        for r in csv.DictReader(f):
            if r["MODEL"] == model and r["FOOT_POINT"] == "1":
                return r
    raise SystemExit(f"no row {model} in {case}")


def cases(study):
    out = []
    for c in sorted(glob.glob(os.path.join(study, "*_[0-9]*"))):
        if not os.path.isfile(os.path.join(c, "leiaTestFaceCurvature.csv")):
            continue
        p = json.load(open(os.path.join(c, "case_params.json")))
        p = p.get("tokens", p.get("values", p))
        out.append((c, int(p["N_CELLS"]), int(p.get("REFINE_BAND_CELLS", 0))))
    return out


def order(ns, es):
    xs = [math.log(1.0 / n) for n in ns]
    ys = [math.log(e) for e in es]
    xm, ym = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - xm) * (y - ym) for x, y in zip(xs, ys)) / sum((x - xm) ** 2 for x in xs)


def main():
    band, uni = sys.argv[1], sys.argv[2]
    model = sys.argv[3] if len(sys.argv) > 3 else "solverCellCentreInverse"
    keys = ("E_L1", "E_L2", "E_L2_FORCEW")
    u = {}
    for c, n, _ in cases(uni):
        u[n] = model_row(c, model)
    print("band,N,cells,fineLayersWorst,bufferCellsL1,activeFaces,activeFacesUniform,"
          + ",".join(f"{k},{k}_over_uniform" for k in keys))
    per = {}
    for c, n, b in cases(band):
        r = model_row(c, model)
        rb = next(csv.DictReader(open(os.path.join(c, "refinedBand.csv"))))
        per.setdefault(b, []).append((n, r))
        print(f"{b},{n},{rb['nCells']},{float(rb['fineLayersWorst']):.2f},"
              f"{float(rb['bufferCellsL1']):.2f},{r['N_ACTIVE_FACES']},{u[n]['N_ACTIVE_FACES']},"
              + ",".join(f"{float(r[k]):.6e},{float(r[k]) / float(u[n][k]):.6f}" for k in keys))
    print("\nfitted order over the three finest rungs")
    print("arm," + ",".join(keys))
    ns = sorted(u)[-3:]
    print("uniform," + ",".join(f"{order(ns, [float(u[n][k]) for n in ns]):.3f}" for k in keys))
    for b in sorted(per):
        rows = sorted(per[b])[-3:]
        print(f"band {b}," + ",".join(
            f"{order([n for n, _ in rows], [float(r[k]) for _, r in rows]):.3f}" for k in keys))


if __name__ == "__main__":
    main()
