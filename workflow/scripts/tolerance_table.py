#!/usr/bin/env python3
"""tolerance_table.py STUDIES_DIR OUT_PREFIX STUDY...: the read-out of STATUS 11.51 for runs of the coupled solver.

For each study (its first case folder): steps, end time, the means of the largest and of the L2 error velocity over the
windows given with --windows (default 0.02:0.1 0.1:0.2, seconds), the value of chosen columns at the end, the linear-
solver work from the log (iterations of p_rgh and of the momentum components per time step, and the share of the
pressure solves without an iteration), the wall clock and the CPU hours (ClockTime times the ranks).
Writes OUT_PREFIX.csv (one row for each study) and OUT_PREFIX_history.csv (run,t_ms,umax,ul2; thinned; the input of
plot_max_velocity.py). Standard library only (the cluster python has no numpy)."""
import sys, os, glob, csv, re, argparse
ap = argparse.ArgumentParser(); ap.add_argument("studies"); ap.add_argument("out"); ap.add_argument("study", nargs="+")
ap.add_argument("--windows", nargs="*", default=["0.02:0.1", "0.1:0.2"]); ap.add_argument("--end-columns", nargs="*", default=["pLaplace", "kErrL2Band", "phaseVolumeRelError", "zeroSetRadialL2", "centroidError"])
a = ap.parse_args(); F = "leiaSemiLagrangianLevelSetTwoPhaseFoam.csv"; L = "log.leiaSemiLagrangianLevelSetTwoPhaseFoam"
W = [tuple(float(x) for x in w.split(":")) for w in a.windows]; rows = []; hist = []
mean = lambda v: sum(v)/len(v) if v else float("nan")
for s in a.study:
    cs = sorted(glob.glob(f"{a.studies}/{s}/*_0*/"))
    if not cs or not os.path.exists(cs[0] + F): rows.append({"study": s, "state": "no result"}); continue
    c = cs[0]; r = [x for x in csv.DictReader(open(c + F)) if None not in x.values() and "" not in x.values()]   # a running solver leaves a last row that is not complete
    t = [float(x["TIME"]) for x in r]; um = [float(x["maxMagUPrime"]) for x in r]; u2 = [float(x["l2MagUPrime"]) for x in r]
    d = {"study": s, "steps": len(r), "t_end": t[-1]}
    for lo, hi in W:
        k = [i for i, x in enumerate(t) if lo <= x <= hi]; d[f"umax_{lo}_{hi}"] = mean([um[i] for i in k]); d[f"ul2_{lo}_{hi}"] = mean([u2[i] for i in k]); d[f"umax_top_{lo}_{hi}"] = max([um[i] for i in k], default=float("nan"))
    for col in a.end_columns:
        if col in r[-1]: d[col] = float(r[-1][col])
    nP = itP = zero = 0; itU = 0; nU = 0; clock = cpu = float("nan"); ranks = 0
    for line in open(c + L, errors="ignore"):
        if "Solving for p_rgh" in line:
            n = int(line.rsplit("No Iterations", 1)[1]); nP += 1; itP += n; zero += n == 0
        elif "Solving for U" in line and "Uext" not in line:
            itU += int(line.rsplit("No Iterations", 1)[1]); nU += 1
        elif line.startswith("ExecutionTime"):
            m = re.findall(r"=\s*([-+0-9.eE]+)\s*s", line); cpu, clock = float(m[0]), float(m[1])
        elif line.startswith("nProcs"): ranks = int(line.split(":")[1])
    steps = max(len(r), 1)
    d.update(p_solves_per_step=nP/steps, p_iter_per_step=itP/steps, p_share_no_iteration=zero/max(nP, 1), u_iter_per_step=itU/steps, wall_clock_s=clock, ranks=ranks, cpuh=clock*max(ranks, 1)/3600)
    rows.append(d); step = max(1, len(r)//600)
    hist += [(s, 1e3*t[i], um[i], u2[i]) for i in range(0, len(r), step)]
keys = []
for d in rows:
    for k in d:
        if k not in keys: keys.append(k)
with open(a.out + ".csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); [w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in d.items()}) for d in rows]
with open(a.out + "_history.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["run", "t_ms", "umax", "ul2"]); [w.writerow([s, f"{t:.5g}", f"{x:.5g}", f"{y:.5g}"]) for s, t, x, y in hist]
for d in rows: print(" | ".join(f"{k} {(f'{v:.4g}' if isinstance(v, float) else v)}" for k, v in d.items()))
