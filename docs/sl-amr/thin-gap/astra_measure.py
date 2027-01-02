#!/usr/bin/env python3
"""Read reconstructed cube studies. Run from the repository root with case directories.

Uses the same written times and RK4 reference as value_bound_liquid_table.py.
For translation the solver compares against the end state even at earlier times.
Only its final shape and volume errors are meaningful.
"""
import csv
import json
import re
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

scripts = Path.cwd() / "workflow" / "scripts"
sys.path.insert(0, str(scripts))
import sl_exact_field as E
import sl_grad_error as G

solver = "leiaSemiLagrangeLevelSetFoam"


@lru_cache(maxsize=3)
def reference(flow, n, shape, center, radius, time, horizon):
    coord = [(np.arange(k) + 0.5) / n for k in shape]
    out = np.empty(shape)
    # Small blocks keep the trajectory work arrays local.
    dz = max(1, 32768 // (shape[1]*shape[2]))
    for k in range(0, shape[0], dz):
        z, y, x = np.meshgrid(coord[0][k:k+dz], *coord[1:], indexing="ij")
        a = np.stack([x, y, z])
        if flow == "3Dtranslation":
            a[0] -= time
        elif time not in (0, horizon):
            v = {"3Ddeformation": E.v0_deformation, "3Dshear": E.v0_shear}[flow]
            a = E.trace_back(a, v, horizon/np.pi*np.sin(np.pi*time/horizon), .005)
        out[k:k+dz] = G.exact("quadraticSphere", a, np.array(center), radius)[0]
    return out


def measure(case):
    flow = case.name.rsplit("_", 1)[0]
    state = subprocess.check_output([scripts/"foam_log_state.sh", case/f"log.{solver}"], text=True)
    assert state.startswith("COMPLETED")
    steps, ranks = [int(re.search(key+r"=(\d+)", state)[1]) for key in ("steps", "nprocs")]
    tokens = json.loads((case/"case_params.json").read_text())["tokens"]
    n, horizon = int(tokens["N_CELLS"]), float(tokens["END_TIME"])
    fs = (case/"system/fvSolution").read_text()
    center = tuple(map(float, re.search(r"\bcenter\s*\(([^)]*)\)", fs)[1].split()))
    radius = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs)[1])
    recon = re.search(r"^\s*reconstruction\s+(\w+);", fs, re.M)[1]
    assert tokens["PROFILE"] == "quadraticSphere" and recon == tokens["SL_RECONSTRUCTION"]
    correction = tokens.get("SL_CORRECTION")
    if correction in ("materialPair", "materialProjection"):
        assert recon in ("cubicLatticeTensorInterpolant", "quadraticFaceJump")
        assert re.search(r"^\s*correction\s+"+correction+";", fs, re.M)
        recon = correction
    boundary = (case/"constant/polyMesh/boundary").read_text()
    patches = set(re.findall(r"^\s*(\w+)\s*\n\s*\{", boundary, re.M)) - {"FoamFile"}
    for field in ("psi", "alpha", "U"):
        text = (case/"0"/field).read_text().split("boundaryField")[-1]
        assert patches <= set(re.findall(r"^\s*(\w+)\s*\n\s*\{", text, re.M)), (case, field, patches)
    shape = n, n, (2*n if flow == "3Dtranslation" else n)
    exact = lambda t: reference(flow, n, shape, center, radius, t, horizon)
    assert np.allclose(G.read_scalar(case/"0/psi").reshape(shape), exact(0), atol=1e-8, rtol=0)
    initial = G.read_scalar(case/"0/alpha").sum()
    assert initial > 0
    with (case/f"{solver}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert float(rows[-1]["TIME"]) == horizon
    times = [d for d in case.iterdir() if re.fullmatch(r"[0-9.e+-]+", d.name)
             and float(d.name) > 0 and (d/"psi").exists()]
    targets = (horizon,) if flow == "3Dtranslation" else (horizon/2, horizon)
    for target in targets:
        folder = min(times, key=lambda x: abs(float(x.name)-target))
        t = float(folder.name)
        # Adaptive steps grow near the flow reversal.
        assert abs(t-target) <= (1/np.sqrt(n) if target < horizon else 1e-6)
        row = min(rows, key=lambda r: abs(float(r["TIME"])-t))
        assert abs(float(row["TIME"])-t) < 1e-4
        p = G.read_scalar(folder/"psi").reshape(shape)
        ex = exact(t)
        assert np.isfinite(p).all()
        ge, ok = G.fit_gradient(ex, 1/n)
        g, _ = G.fit_gradient(p, 1/n)
        # Exact material shell, excluding cells with an incomplete stencil.
        shell = ok & (np.abs(ex) < 1/n)
        err = np.linalg.norm(g-ge, axis=0)[shell]
        v0 = max(float(r["E_GEOM_ALPHA"])/float(r["E_GEOM_ALPHA_REL"])
                 for r in rows if float(r["E_GEOM_ALPHA_REL"]) > 0)
        liquid = G.read_scalar(folder/"alpha").sum()/initial
        out = dict(study=case.parent.name, flow=flow, model=recon, N=n, ranks=ranks,
                   steps=steps, time=t, exact=int((ex < 0).sum()),
                   generated=int(((p < 0) & (ex >= 0)).sum()),
                   lost=int(((p >= 0) & (ex < 0)).sum()),
                   shape=float(row["E_GEOM_ALPHA"])/v0,
                   volume=float(row["E_VOL_ALPHA_SIGNED"])/v0,
                   liquid=liquid, bound=float(row["E_BOUND_ALPHA"]),
                   gradL1=err.mean(), gradL2=np.sqrt(np.mean(err**2)))
        yield out


if __name__ == "__main__":
    writer = None
    for arg in sys.argv[1:]:
        for row in measure(Path(arg)):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()
