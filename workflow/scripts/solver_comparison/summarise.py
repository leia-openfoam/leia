#!/usr/bin/env python3
"""The tables of the three-solver droplet comparison (STATUS.md 11.49 item 88) from the finished runs.

Usage: summarise.py <runs dir> <out dir>
Reads metrics.json, wall.txt and the solver log of every run <runs dir>/{m,w,c,k}_<arm>_<case> (m: the first set, w: the wall check, k: the common
capillary time step, c: R/h = 10,
x50, x33, x23: interFlow at 0.5, 0.333, 0.232 of the common step (y50 ...: the same at R/h = 10), l, l23: at rest to 100 ms, ll, ll23: to 200 ms,
s1 to s3: timing repeats of a segment without output, o1: the same with snapshots); writes
  solver_comparison_errors.csv   one row per run, the metrics of droplet_metrics.py
  solver_comparison_cost.csv     one row per run: ranks, wall clock, CPU hours, steps, s per step, cell steps
and prints both. rateLS: the slope of ln(E_peak) over all peaks by least squares, divided by -2 (the peaks of Basilisk
alternate, so a rate between one odd and one even peak carries the alternation). Loop time: Basilisk's own timer; for
OpenFOAM ClockTime(last) - ClockTime(first step), scaled by n/(n - 1) (ExecutionTime for less than
400 steps). The wall clock is that of the whole mpirun.
dt: the differences of the solver's own time values after the first 5 % of the time; dtMeanOverCapillary: the mean over
the common step sqrt(rho_m h^3/(pi sigma)). Two arms have the same step if this ratio is within 2 % of 1."""
import csv, glob, json, os, re, sys
import numpy as np
runs, out = sys.argv[1:3]
E, K = [], []
for d in sorted(glob.glob(os.path.join(runs, "[mwcksoxyl]*_*"))):
    if not os.path.isfile(os.path.join(d, "wall.txt")):
        continue
    w = dict(re.findall(r"(\w+)=(\S+)", open(os.path.join(d, "wall.txt")).read()))
    n = int(w["N"])**3; np_ = int(w["ranks"]); wall = float(w["wall"])
    if os.path.exists(os.path.join(d, "steps.csv")):
        r = list(csv.DictReader(open(os.path.join(d, "steps.csv"))))
        steps, loop, tEnd, io = int(r[-1]["step"]), float(r[-1]["wall"]), float(r[-1]["t"]), float(r[-1]["io"])
        tt = np.array([float(x["t"]) for x in r])
    else:
        log = open(glob.glob(os.path.join(d, "log.interFlow")) and os.path.join(d, "log.interFlow")
                   or os.path.join(d, "log.leiaSemiLagrangianLevelSetTwoPhaseFoam"), errors="replace").read()
        ct = [float(x) for x in re.findall(r"ClockTime = (\S+) s", log)]
        tm = [float(x) for x in re.findall(r"^Time = (\S+)", log, flags=re.M)]
        if len(ct) < 2:
            continue
        if len(ct) < 400:      # ClockTime has a resolution of 1 s; the pinned ranks wait actively, so CPU time = wall clock
            ct = [float(x) for x in re.findall(r"ExecutionTime = (\S+) s", log)]
        steps, tEnd, io = len(ct), tm[-1], float("nan")
        loop = (ct[-1] - ct[0])*steps/(steps - 1); tt = np.array([0.0] + tm)
    name = os.path.basename(d); h = float(w["L"])/int(w["N"])
    dts = np.diff(tt)[tt[1:] > 0.05*tEnd]             # the start-up ramps lie in the first 5 % of the time
    lim = np.sqrt((998.2 + 1.19)/2*h**3/(np.pi*0.07274))
    K.append(dict(run=name, arm=w["arm"], case=w["case"], N=w["N"], R_h="%.2f" % (1e-3*int(w["N"])/float(w["L"])), ranks=np_,
                  segment=w["segment"], cells=n, h_um="%.1f" % (h*1e6), tEnd_ms="%.3f" % (tEnd*1e3), steps=steps, dtMean_s="%.4e" % dts.mean(), dtMin_s="%.4e" % dts.min(),
                  dtMax_s="%.4e" % dts.max(), dtMeanOverCapillary="%.3f" % (dts.mean()/lim),
                  wall_s="%.1f" % wall, loop_s="%.1f" % loop, output_s="%.1f" % io, cpuHours="%.4f" % (np_*wall/3600),
                  sPerStep="%.4f" % (loop/steps), wallPerMs_s="%.3f" % (loop/(tEnd*1e3)),
                  cellStepsPerSecondRank="%.3e" % (n*steps/loop/np_)))
    f = os.path.join(d, "metrics.json")
    if os.path.exists(f):
        m = json.load(open(f))
        if len(m.get("peaks_nJ", [])) >= 3:
            m["rateLS"] = -np.polyfit(np.array(m["peaks_ms"])*1e-3, np.log(m["peaks_nJ"]), 1)[0]/2
        m = {k: (" ".join("%.4g" % x for x in v) if isinstance(v, list) else "%.5g" % v if isinstance(v, float) else v)
             for k, v in m.items()}
        E.append(dict(run=name, **m))
os.makedirs(out, exist_ok=True)
for tab, fn in ((E, "solver_comparison_errors.csv"), (K, "solver_comparison_cost.csv")):
    keys = list(dict.fromkeys(k for r in tab for k in r))
    with open(os.path.join(out, fn), "w") as fh:
        c = csv.DictWriter(fh, keys, lineterminator="\n"); c.writeheader(); c.writerows(tab)
    print("==", fn); print(open(os.path.join(out, fn)).read())
