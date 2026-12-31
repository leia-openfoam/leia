#!/usr/bin/env python3
"""The blocks of the kinematic tables in the form of the arXiv version, from the data of the studies k1* (STATUS 11.56).

    make_sl_amr_k1_blocks.py [docs/sl-amr/sl-amr-article/data/tables-v2]

The folder holds the CSV files that workflow/scripts/make_sl_amr_k1_tables.py wrote from the studies k1* (ONE
configuration). This script runs workflow/scripts/make_sl_amr_arxiv_blocks.py on that folder (the method only, no rows
of variants, one table for each static interface: static_sphere, static_ellipsoid, rotation_dt, amr_translation,
amr_deformation) and then writes the names of the studies of the CSV files into the first line of the two blocks whose
first line names the studies of the arXiv version."""
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "../../docs/sl-amr/sl-amr-article/data/tables-v2")
subprocess.run([sys.executable, os.path.join(HERE, "make_sl_amr_arxiv_blocks.py"), out], check=True)


def studies(name, keep):
    rows = [r for r in csv.DictReader(open(os.path.join(out, name))) if keep(r)]
    return sorted({r["study"] for r in rows})


for tex, old, names in (
        ("amr_translation.tex", "qvAmrTranslationUniform, qvAmrTranslation",
         studies("amr_translation.csv", lambda r: r["coarsening"] in ("uniform", "yes"))),
        ("amr_deformation.tex", "qvDeformation, qvAmrDeformationB16B32",
         studies("amr_deformation.csv", lambda r: r["mesh"] in ("uniform", "coarsening") and r["N_f"] in ("64", "128")))):
    p = os.path.join(out, tex); t = open(p).read()
    assert old in t.split("\n")[0], (tex, t.split("\n")[0])
    assert all(n.startswith("k1") for n in names), names
    open(p, "w").write(t.replace(old, ", ".join(names), 1))
    print(tex, "studies:", ", ".join(names))
for tex in ("static_sphere.tex", "static_ellipsoid.tex", "rotation_dt.tex", "amr_translation.tex", "amr_deformation.tex"):
    first = open(os.path.join(out, tex)).read().split("\n")[0]
    assert "qv" not in first and "ppv4" not in first and "wallTensor" not in first, first
