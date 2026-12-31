#!/usr/bin/env python3
"""Locate large final |psi| on the generated ASCII polyhedral meshes."""
from collections import defaultdict
from pathlib import Path
import math
import re
import sys

import numpy as np

sys.path.insert(0, str(Path.cwd()/"workflow/scripts"))
from sl_grad_error import read_scalar


def entries(path):
    _, n, body = re.split(r"\n\s*(\d+)\s*\n\(\s*\n", path.read_text(), 1)
    lines = body.split("\n)")[0].splitlines()
    assert len(lines) == int(n)
    return lines


def inspect(case):
    mesh = case/"constant/polyMesh"
    border = (mesh/"boundary").read_text()
    patches = set(re.findall(r"^\s*(\w+)\s*\n\s*\{", border, re.M)) - {"FoamFile"}
    for field in ("psi", "alpha", "U"):
        text = (case/"0"/field).read_text().split("boundaryField")[-1]
        assert patches <= set(re.findall(r"^\s*(\w+)\s*\n\s*\{", text, re.M))
    internal = min(map(int, re.findall(r"startFace\s+(\d+)", border)))
    psi = read_scalar(case/"3/psi")
    owner = list(map(int, entries(mesh/"owner")))
    other = list(map(int, entries(mesh/"neighbour")[:internal]))
    assert len(other) == internal
    vertices = [set() for _ in psi]
    boundary = np.zeros(len(psi), bool)
    for i, face in enumerate(entries(mesh/"faces")):
        n, pts = face.rstrip(")").split("(")
        pts = list(map(int, pts.split()))
        assert len(pts) == int(n)
        vertices[owner[i]].update(pts)
        if i < internal:
            vertices[other[i]].update(pts)
        else:
            boundary[owner[i]] = True
    assert i+1 == len(owner) and all(vertices)
    cells = defaultdict(set)
    for c, pts in enumerate(vertices):
        for p in pts:
            cells[p].add(c)
    small = np.array([len(set().union(*(cells[p] for p in pts)))-1 <= 9
                      for pts in vertices])
    top = np.argsort(-np.abs(psi))[:math.ceil(.01*len(psi))]
    for label, ix in (("all", np.arange(len(psi))), ("top", top)):
        print(case.name, label, len(ix), "small", small[ix].sum(),
              "boundary", boundary[ix].sum(), "liquid", (psi[ix] < 0).sum())
    if small.any():
        print("enrichment", small[top].mean()/small.mean())


if __name__ == "__main__":
    for directory in sys.argv[1:]:
        inspect(Path(directory))
