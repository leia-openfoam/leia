#!/usr/bin/env python3
"""Check a circle or polyhedral shear regression from astra_case.sh.

Run from the root of the clone. The log reader may return nonzero for
divergence. A failed launch, absent solution or timeout is not a result.
"""
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from astra_measure import G, scripts, solver


def check(case):
    state = subprocess.run([scripts/"foam_log_state.sh", case/f"log.{solver}"],
                           text=True, stdout=subprocess.PIPE).stdout.strip()
    assert state.startswith(("COMPLETED", "DIVERGED")), state
    steps, ranks = [int(re.search(key+r"=(\d+)", state)[1]) for key in ("steps", "nprocs")]
    assert steps > 0
    tokens = json.loads((case/"case_params.json").read_text())["tokens"]
    circle = case.name.startswith("2Dtranslation")
    assert circle or case.name.startswith("3Dshear")
    fs = (case/"system/fvSolution").read_text()
    assert re.search(r"^\s*reconstruction\s+"+tokens["SL_RECONSTRUCTION"]+";", fs, re.M)
    if tokens.get("SL_CORRECTION") in ("materialPair", "materialProjection"):
        assert re.search(r"^\s*correction\s+"+tokens["SL_CORRECTION"]+";", fs, re.M)
    boundary = (case/"constant/polyMesh/boundary").read_text()
    names = r"^\s*(\w+)\s*\n\s*\{"
    patches = set(re.findall(names, boundary, re.M)) - {"FoamFile"}
    assert patches == {"left","right","back","front","top","bottom"}, patches
    for field in ("psi", "alpha", "U"):
        text = (case/"0"/field).read_text().split("boundaryField")[-1]
        assert patches <= set(re.findall(names, text, re.M)), (case, field, patches)
    p = G.read_scalar(case/"0/psi")
    nc = p.size
    assert np.isfinite(p).all() and p.min() < 0 < p.max()
    with (case/f"{solver}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert float(rows[0]["TIME"]) == 0
    print(case.parent.name, case.name, state.split()[0], f"{steps} steps on {ranks} ranks,",
          nc, "cells,", int((p < 0).sum()), "initial liquid centers.")
    if circle:
        assert nc == int(tokens["N_CELLS"])**2
    else:
        pin = float(re.search(r"\bmaxCellSize\s+([^;]+);", (case/"system/meshDict").read_text())[1])
        assert pin == float(tokens["MAX_CELL_SIZE"])
        schemes = (case/"system/fvSchemes").read_text()
        assert "Gauss linear corrected;" in schemes and re.search(r"default\s+corrected;", schemes)
        assert not re.search(r"\borthogonal;", schemes)
        assert re.search(r"nNonOrthogonalCorrectors\s+1;", fs)
        print(f"Pin {pin:g}, corrected schemes and one non-orthogonal corrector.")
    if state.startswith("COMPLETED"):
        assert float(rows[-1]["TIME"]) == float(tokens["END_TIME"])
        for r in rows[1:]:
            print("At t =", r["TIME"], "shape/reference", r["E_GEOM_ALPHA_REL"],
                  "signed/reference", r["E_VOL_ALPHA_SIGNED_REL"],
                  "bound", r["E_BOUND_ALPHA"]+".")
    else:
        assert not circle
        print("Last CSV time", rows[-1]["TIME"]+".")


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        check(Path(arg))
