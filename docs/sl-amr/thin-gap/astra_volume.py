#!/usr/bin/env python3
"""Compare completed solver fields to counts from astra_volume.cpp.

Pass a single histogram for one N and one or more matching case directories.
Shape, missing and excess here all use the analytic initial sphere volume.
"""
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from astra_measure import G, scripts, solver


def readout(file, cases):
    when = {32: "1.49674", 48: "1.516747", 64: "1.497592", 128: "1.501541"}
    n = int(file.stem.split("-")[-1])
    counts = np.fromfile(file, dtype=np.uint64).reshape((2, n**3))
    total = int(counts[0].sum())
    assert total == counts[1].sum() and total > 0
    cells = n**3 * (4*np.pi/3) * .15**3
    for case in cases:
        state = subprocess.check_output([scripts/"foam_log_state.sh", case/f"log.{solver}"], text=True)
        assert state.startswith("COMPLETED")
        tokens = json.loads((case/"case_params.json").read_text())["tokens"]
        assert case.name.startswith("3Ddeformation_") and int(tokens["N_CELLS"]) == n
        assert tokens["PROFILE"] == "quadraticSphere" and float(tokens["END_TIME"]) == 3
        fs = (case/"system/fvSolution").read_text()
        assert np.allclose(list(map(float, re.search(r"\bcenter\s*\(([^)]*)\)", fs)[1].split())), [.35]*3)
        assert float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs)[1]) == .15
        for time, count in zip((when[n], "3"), counts):
            alpha = G.read_scalar(case/time/"alpha").ravel()
            assert alpha.size == n**3 and np.isfinite(alpha).all()
            assert ((alpha >= -1e-12) & (alpha <= 1+1e-12)).all()
            delta = alpha / cells - count / total
            excess, missing = np.maximum(delta, 0).sum(), np.maximum(-delta, 0).sum()
            yield dict(file=file.name, study=case.parent.name, N=n, t=time, samples=total,
                       liquid=alpha.sum()/cells, excess=excess, missing=missing,
                       shape=excess+missing, signed=excess-missing)


if __name__ == "__main__":
    writer = None
    for row in readout(Path(sys.argv[1]), list(map(Path, sys.argv[2:]))):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
