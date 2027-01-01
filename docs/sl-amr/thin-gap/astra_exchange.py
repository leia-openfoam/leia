#!/usr/bin/env python3
"""Compare the center sign errors of two completed 3D deformation runs."""
import json
import re
import sys
import subprocess
from pathlib import Path

import numpy as np
from astra_measure import G, E, scripts, solver


def samples(case):
    state = subprocess.check_output([scripts/"foam_log_state.sh", case/f"log.{solver}"], text=True)
    assert state.startswith("COMPLETED")
    tokens = json.loads((case/"case_params.json").read_text())["tokens"]
    n, horizon = int(tokens["N_CELLS"]), float(tokens["END_TIME"])
    assert case.name.startswith("3Ddeformation_")
    assert tokens["PROFILE"] == "quadraticSphere" and horizon == 3
    fs = (case/"system/fvSolution").read_text()
    center = tuple(map(float, re.search(r"\bcenter\s*\(([^)]*)\)", fs)[1].split()))
    radius = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs)[1])
    assert np.allclose(center, [.35]*3) and radius == .15
    writes = [p for p in case.iterdir() if re.fullmatch(r"[0-9.e+-]+", p.name)
              and float(p.name) > 0 and (p/"psi").exists()]
    for t in (horizon/2, horizon):
        folder = min(writes, key=lambda p: abs(float(p.name)-t))
        time = float(folder.name)
        assert abs(time-t) <= (1/np.sqrt(n) if t < horizon else 1e-6)
        field = G.read_scalar(folder/"psi")
        assert np.isfinite(field).all() and field.size == n**3
        yield n, time, field.reshape((n, n, n)) < 0


def compare(a, b):
    for (n, t, p), (m, u, q) in zip(samples(a), samples(b)):
        assert (n, t) == (m, u)
        # For both error counts we need the truth only on the disagreement set.
        k, j, i = np.where(p != q)
        x = (np.array([i, j, k])+.5)/n
        if t != 3:
            x = E.trace_back(x, E.v0_deformation, 3/np.pi*np.sin(np.pi*t/3), .005)
        truth = G.exact("quadraticSphere", x[:, None, None, :], np.array([.35]*3), .15)[0].ravel() < 0
        assert truth.shape == i.shape
        old = p[k, j, i]
        print(n, t, "removed false", (old & ~truth).sum(), "added false",
              (~old & ~truth).sum(), "recovered", (~old & truth).sum(),
              "new losses", (old & truth).sum())


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
