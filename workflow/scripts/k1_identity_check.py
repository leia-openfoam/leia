#!/usr/bin/env python3
"""Bit identity of the studies k1* with earlier studies of the same configuration (STATUS 11.56).

    k1_identity_check.py <new studies dir> <new study> <old studies dir> <old study> [TOKEN=value ...]

For every case of the new study the case of the old study with the same N_CELLS (and the given tokens, which select one
arm of an old study with several arms) is compared, column by column of leiaSemiLagrangeLevelSetFoam.csv, with
workflow/scripts/compare_metrics_csv.py at tolerance 0; the two timing columns are skipped. Prints one line for each pair."""
import glob
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def tokens(c):
    d = json.load(open(os.path.join(c, "case_params.json")))
    t = d.get("tokens", d)
    return {k: (v[0] if isinstance(v, list) and len(v) == 1 else v) for k, v in t.items()}


new_sd, new, old_sd, old = sys.argv[1:5]
want = dict(a.split("=", 1) for a in sys.argv[5:])
olds = [(c, tokens(c)) for c in sorted(glob.glob(os.path.join(old_sd, old, "*_0*")))]
bad = 0
for c in sorted(glob.glob(os.path.join(new_sd, new, "*_0*"))):
    t = tokens(c)
    hit = [o for o, to in olds if str(to.get("N_CELLS")) == str(t.get("N_CELLS")) and all(str(to.get(k)) == v for k, v in want.items())]
    if len(hit) != 1:
        print(f"{new} N = {t.get('N_CELLS')}: {len(hit)} cases of {old} match"); bad += 1; continue
    r = subprocess.run([sys.executable, os.path.join(HERE, "compare_metrics_csv.py"), os.path.join(c, "leiaSemiLagrangeLevelSetFoam.csv"),
                        os.path.join(hit[0], "leiaSemiLagrangeLevelSetFoam.csv"), "--tol", "0", "--skip", "ELAPSED_CPU_TIME,ELAPSED_CLOCK_TIME"],
                       capture_output=True, text=True)
    last = (r.stdout.strip().splitlines() or [""])[-1]
    print(f"{new} N = {t.get('N_CELLS')} against {old}/{os.path.basename(hit[0])}: rc {r.returncode}  {last[:160]}")
    bad += r.returncode != 0
sys.exit(1 if bad else 0)
