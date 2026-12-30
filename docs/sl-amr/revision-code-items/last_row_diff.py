#!/usr/bin/env python3
"""last_row_diff.py A.csv B.csv: the last rows of two metric files, per column that differs: value A, value B, relative difference.
Timing columns are skipped. Prints the row counts and the last times first."""
import csv, sys
a = list(csv.DictReader(open(sys.argv[1]))); b = list(csv.DictReader(open(sys.argv[2])))
x, y = a[-1], b[-1]; first = list(x)[0]
print(f"rows {len(a)} {len(b)}; last {first} {x[first]} {y[first]}")
out = []
for k in x:
    if k not in y or "ELAPSED" in k or x[k] == y[k]: continue
    try: u, v = float(x[k]), float(y[k]); d = abs(u - v)/max(abs(u), abs(v), 1e-300)
    except ValueError: continue
    out.append((d, k, u, v))
same = sum(1 for k in x if k in y and x[k] == y[k])
print(f"columns equal {same}, columns that differ {len(out)}")
for d, k, u, v in sorted(out, reverse=True): print(f"{k:28s} {u: .6e} {v: .6e} rel {d:.2e}")
