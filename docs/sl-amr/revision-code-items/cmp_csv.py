#!/usr/bin/env python3
"""cmp_csv.py A.csv B.csv: the largest relative difference over the columns that both files have, timing columns excluded."""
import csv, sys
a = list(csv.DictReader(open(sys.argv[1]))); b = list(csv.DictReader(open(sys.argv[2])))
common = [k for k in a[0] if k in b[0] and "ELAPSED" not in k and "CLOCK" not in k and "CPU" not in k]
only = sorted(set(a[0]) ^ set(b[0]))
if len(a) != len(b): print(f"ROWS DIFFER {len(a)} {len(b)}"); sys.exit(1)
m = 0.0; where = ""
for i, (x, y) in enumerate(zip(a, b)):
    for k in common:
        if x[k] != y[k]:
            try: u, v = float(x[k]), float(y[k]); d = abs(u - v)/max(abs(u), abs(v), 1e-300)
            except ValueError: d = 1.0
            if d > m: m = d; where = f"row {i} column {k}: {x[k]} {y[k]}"
print(f"rows {len(a)}, common columns {len(common)}, columns in one file only {only}, largest relative difference {m:.3e} {where}")
