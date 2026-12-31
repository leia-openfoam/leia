#!/usr/bin/env python3
"""The curated numbers of the coupled results of the pre-print from the studies of ONE configuration (STATUS.md 11.55).

    make_sl_amr_one_configuration_numbers.py <studies dir> <tables dir> [<prefix, default p2>] [--variants]
    make_sl_amr_one_configuration_numbers.py --check <studies dir> NAME=study ...     prints the numbers of single studies (validation on older runs)

Run where the studies are (FE host, in the container, from the root of the tree). It reads the solver CSV of every finished
study <prefix><run><variant> and writes into <tables dir>:
  momentum_variants.csv    the rows of sec:variants (decay rates of the kinetic-energy peaks, velocities at rest and in translation,
                           the errors of the bubble); then make_sl_amr_variants_table.py writes decay_variants.tex and scheme_cases.tex
  comparison_numbers.csv   the rows slls_* are replaced, the rows of Basilisk and interFlow are kept; then
                           make_sl_amr_comparison_table.py table ... writes comparison.tex
  one_configuration_rest_series.csv   RUN,TIME,maxMagUPrime,l2MagUPrime for make_sl_amr_rest_figure.py
  one_configuration_bubble.csv        the rows of tab:bubble (the table is written by hand in ms.tex)
  one_configuration_runs.csv          every study: state, steps, ranks, execution time, CPU hours
  one_configuration_prose_numbers.csv  values that the text states and no table prints (translating and resting droplet)
  one_configuration_max_velocity.csv  run,t_ms,umax,ul2 of every finished study (also the tolerance study t2*), at most 500 points
                                      for each run, for plot_max_velocity.py (droplets: the velocity relative to the exact one)
Without --variants the file momentum_variants.csv is not touched (the variant studies are on hold, STATUS 11.55 item 6).
A study that is not finished gives no row; the old row of the CSV is then KEPT and listed on stdout as NOT REGENERATED.
Definitions (unchanged): decay rate = ln(E_1/E_n)/(2 (t_n - t_1)) between the first and the last peak of the kinetic energy
(make_sl_amr_v5_tables.ke_rate); at rest: l2MagUPrime of the last row (0.1 s); translating: the means of l2MagUPrime and
maxMagUPrime over the rows with 0.01 s <= t <= 0.05 s (the last 40 ms); bubble: rising_bubble/bubble_case_a_errors.py."""
import csv
import glob
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "rising_bubble"))
TP = "leiaSemiLagrangianLevelSetTwoPhaseFoam"
VAR = {("yes", "upwind"): "", ("yes", "linear-upwind"): "LU", ("no", "upwind"): "NoFC", ("no", "linear-upwind"): "NoFCLU",
       ("no", "two-gradients"): "NoFCPhaseLU"}


def case_dir(sd, study):
    c = sorted(glob.glob(os.path.join(sd, study, "*_0*/")))
    return c[0] if c else None


def state(c):
    f = os.path.join(c, "log." + TP)
    if not os.path.isfile(f):
        return "MISSING"
    return subprocess.run(["bash", os.path.join(HERE, "foam_log_state.sh"), f], capture_output=True, text=True).stdout.split()[0]


def rows(c):
    return [r for r in csv.DictReader(open(os.path.join(c, TP + ".csv"))) if r.get("TIME") not in (None, "") and None not in r.values()]


def done(sd, study):
    c = case_dir(sd, study)
    return c if c and state(c) == "COMPLETED" else None


def ke_rate(c, w=40):
    s = [(float(r["TIME"]), float(r["kineticEnergy"])) for r in rows(c)]
    e = [x[1] for x in s]
    k = [i for i in range(w, len(e) - w) if e[i] == max(e[i - w:i + w + 1]) and e[i] > e[i - w] and e[i] > e[i + w]]
    import math
    return math.log(e[k[0]] / e[k[-1]]) / (2 * (s[k[-1]][0] - s[k[0]][0])) if len(k) > 1 else None


def rest_l2(c):
    return float(rows(c)[-1]["l2MagUPrime"])


def trans_means(c):
    r = [x for x in rows(c) if 0.01 <= float(x["TIME"]) <= 0.05 + 1e-9]
    return (sum(float(x["l2MagUPrime"]) for x in r) / len(r), sum(float(x["maxMagUPrime"]) for x in r) / len(r))


def bubble_errors(c):
    """rising_bubble/bubble_case_a_errors.py for one case folder of the workflow; writes run.json and series.csv into it."""
    import numpy as np
    import bubble_metrics
    from compare_bubble import TUREK
    tok = json.load(open(os.path.join(c, "case_params.json")))["tokens"]
    if not os.path.isfile(os.path.join(c, "series.csv")):
        json.dump({"arm": "slls", "case": "A", "N": int(tok["N_CELLS"]), "dims": 3, "solver": TP,
                   "ranks": len(glob.glob(os.path.join(c, "processor[0-9]*")))}, open(os.path.join(c, "run.json"), "w"))
        bubble_metrics.main([c.rstrip("/")])
    s = np.atleast_1d(np.genfromtxt(os.path.join(c, "series.csv"), delimiter=",", names=True))
    m = sorted(glob.glob(os.path.join(c, "postProcessing/bubbleMeans/0/*.dat")))
    h = np.array([[float(x) for x in re.sub(r"[()]", " ", l).split()] for l in open(m[0]) if not l.startswith("#")])
    e = {}
    for q in ("rise", "cy", "sphericity"):
        for t in (1.0, 3.0):
            T, v = (s["t"], s[q]) if q == "sphericity" else (h[:, 0], h[:, 2 if q == "rise" else 5])
            r = TUREK[t][q]
            e[f"{q}{int(t)}"] = 100 * (np.interp(t, T, v) - r) / (r - 0.5 if q == "cy" else r)
    v = 100 * s["volErr"]
    e["volume"] = float(v[np.argmax(np.abs(v))])
    return e


def run_info(c):
    log = open(os.path.join(c, "log." + TP), errors="ignore").read()
    ex = re.findall(r"ExecutionTime = ([0-9.]+) s", log)
    m = re.search(r"^nProcs\s*:\s*(\d+)", log, flags=re.M)      # the banner of the solver; the processor folders are removed after the run
    n = int(m.group(1)) if m else len(glob.glob(os.path.join(c, "processor[0-9]*")))
    steps = len(re.findall(r"^Time = ", log, flags=re.M))
    t = float(ex[-1]) if ex else float("nan")
    return dict(steps=steps, ranks=n, execution_time_s=t, cpu_hours=round(t * n / 3600, 2))


if __name__ == "__main__":
    if sys.argv[1] == "--check":
        sd = sys.argv[2]
        for spec in sys.argv[3:]:
            name, study = spec.split("=")
            c = case_dir(sd, study)
            out = [name, study, state(c)]
            r = rows(c)
            if "Osc" in study:
                out.append("decay %.4f" % ke_rate(c))
            elif "Trans" in study:
                out.append("trans l2_mean %.3e max_mean %.3e" % trans_means(c))
            elif "Stat" in study:
                out.append("rest l2 %.3e max %.3e at %s" % (rest_l2(c), float(r[-1]["maxMagUPrime"]), r[-1]["TIME"]))
            elif "Bubble" in study:
                out.append(" ".join("%s %.2f" % kv for kv in bubble_errors(c).items()))
            print(" | ".join(out))
        sys.exit(0)
    variants = "--variants" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--variants"]
    sd, td = args[0:2]
    P = args[2] if len(args) > 2 else "p2"
    kept = []
    # ---- momentum_variants.csv
    f = os.path.join(td, "momentum_variants.csv")
    old = list(csv.DictReader(open(f))) if variants else []
    new = []
    for r in old:
        v = VAR[(r["flux_correction"], r["scheme"])]
        if r["table"] == "decay":
            study = f"{P}Osc{'10' if r['row'] == '10' else '05'}AmrN{r['N']}{v}"
            c = done(sd, study)
            val = "%.2f" % ke_rate(c) if c else None
        elif r["row"] == "rest":
            study = f"{P}StatAmrN80BinT100{v}"
            c = done(sd, study)
            val = "%.2e" % rest_l2(c) if c else None
        elif r["row"] == "trans":
            study = f"{P}TransAmrN80{v}"
            c = done(sd, study)
            val = ("%.3e" % trans_means(c)[0 if r["quantity"] == "l2_mean" else 1]) if c else None
        else:
            study = f"{P}BubbleAN64{v}"
            c = done(sd, study)
            val = ("%.2f" % bubble_errors(c)[{"rise1": "rise1", "rise3": "rise3", "center3": "cy3", "volume": "volume"}[r["quantity"]]]) if c else None
        if val is None:
            kept.append(("momentum_variants", study, r["study"]))
            new.append(r)
        else:
            new.append({**r, "value": val, "study": study})
    if variants:
        w = csv.DictWriter(open(f, "w"), fieldnames=list(old[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(new)
    # ---- comparison_numbers.csv (the rows slls_*)
    f = os.path.join(td, "comparison_numbers.csv")
    old = list(csv.reader(open(f)))
    src = {"slls_stat": f"{P}StatUniN80Bin", "slls_trans": f"{P}TransUniN80", "slls_osc10": f"{P}Osc10UniN80", "slls_osc05": f"{P}Osc05UniN80"}   # uniform meshes, N_f = 80 (caption of tab:comparison)
    got = {}
    for name, study in src.items():
        c = done(sd, study)
        if not c:
            kept.append(("comparison_numbers", study, name))
            continue
        o = subprocess.run([sys.executable, os.path.join(HERE, "make_sl_amr_comparison_table.py"), "numbers",
                            f"{name}={os.path.join(c, TP + '.csv')}"], capture_output=True, text=True).stdout
        got[name] = [l.split(",") for l in o.strip().split("\n") if l.startswith(name + ",")]
    c = done(sd, f"{P}BubbleAN64")
    if c:
        e = bubble_errors(c)
        got["slls_bubble"] = [["slls_bubble", "rise_error", "%.2f" % e["rise3"]], ["slls_bubble", "volume_error", "%.2f" % e["volume"]]]
    else:
        kept.append(("comparison_numbers", f"{P}BubbleAN64", "slls_bubble"))
    out, seen = [], set()
    for r in old:
        if r[0] in got:
            if r[0] not in seen:
                out += got[r[0]]
                seen.add(r[0])
        else:
            out.append(r)
    csv.writer(open(f, "w"), lineterminator="\n").writerows(out)
    # ---- the series of the rest figure
    with open(os.path.join(td, "one_configuration_rest_series.csv"), "w") as fh:
        fh.write("RUN,TIME,maxMagUPrime,l2MagUPrime\n")
        for study in (f"{P}StatUniN80Bin", f"{P}StatAmrN80Bin", f"{P}StatUniN104Bin"):
            c = done(sd, study)
            if not c:
                kept.append(("rest_velocity", study, "the committed points"))
                continue
            last = -1.0
            for r in rows(c):
                t = float(r["TIME"])
                if t - last >= 2.5e-4:       # every 0.25 ms; the figure script thins to 1.5 ms
                    fh.write(f"{study},{r['TIME']},{r['maxMagUPrime']},{r['l2MagUPrime']}\n")
                    last = t
    # ---- the bubble table
    with open(os.path.join(td, "one_configuration_bubble.csv"), "w") as fh:
        fh.write("study,N,rise1,rise3,center1,center3,sphericity1,sphericity3,volume_largest\n")
        for n in (32, 48, 64):
            for v in ("", "OldLevel", "OldLevelHalfDt", "LU", "NoFC", "NoFCLU"):
                study = f"{P}BubbleAN{n}{v}"
                c = done(sd, study)
                if c:
                    e = bubble_errors(c)
                    fh.write("%s,%d,%s\n" % (study, n, ",".join("%.2f" % e[k] for k in ("rise1", "rise3", "cy1", "cy3", "sphericity1", "sphericity3", "volume"))))
    # ---- every run
    with open(os.path.join(td, "one_configuration_runs.csv"), "w") as fh:
        fh.write("study,state,steps,ranks,execution_time_s,cpu_hours\n")
        for d in sorted(glob.glob(os.path.join(sd, P + "*")) + glob.glob(os.path.join(sd, "t2*"))):
            if "_VOID_" in d or "_STOPPED_" in d:
                continue
            c = case_dir(sd, os.path.basename(d))
            if not c or not os.path.isfile(os.path.join(c, "log." + TP)):
                continue
            i = run_info(c)
            fh.write("%s,%s,%d,%d,%.1f,%.2f\n" % (os.path.basename(d), state(c), i["steps"], i["ranks"], i["execution_time_s"], i["cpu_hours"]))
    # ---- the largest velocity over time of every finished study
    with open(os.path.join(td, "one_configuration_max_velocity.csv"), "w") as fh:
        fh.write("run,t_ms,umax,ul2\n")
        for d in sorted(glob.glob(os.path.join(sd, P + "*")) + glob.glob(os.path.join(sd, "t2*"))):
            study = os.path.basename(d)
            c = None if ("_VOID_" in d or "_STOPPED_" in d) else done(sd, study)
            if not c:
                continue
            r = rows(c)
            ku, kl = ("maxMagUPrime", "l2MagUPrime") if "maxMagUPrime" in r[0] and "Bubble" not in study else ("maxMagU", "meanMagU")
            step = max(1, len(r) // 500)
            for x in r[::step]:
                fh.write("%s,%.4f,%s,%s\n" % (study, 1e3 * float(x["TIME"]), x[ku], x.get(kl, "")))
    # ---- numbers of the prose that no table prints (one_configuration_prose_numbers.csv)
    with open(os.path.join(td, "one_configuration_prose_numbers.csv"), "w") as fh:
        fh.write("quantity,value,study\n")
        for study in sorted(os.path.basename(d) for d in glob.glob(os.path.join(sd, P + "Trans*"))):
            c = None if ("_VOID_" in study or "_STOPPED_" in study) else done(sd, study)
            if c:
                r = rows(c)
                fh.write("largest L2 error velocity of the run,%.4e,%s\n" % (max(float(x["l2MagUPrime"]) for x in r), study))
                fh.write("largest velocity error of the run after 1 ms,%.4e,%s\n" % (max(float(x["maxMagUPrime"]) for x in r if float(x["TIME"]) > 1e-3), study))
                fh.write("L2 error velocity at 0.02 s,%.4e,%s\n" % (float(min(r, key=lambda x: abs(float(x["TIME"]) - 0.02))["l2MagUPrime"]), study))
        for study in (f"{P}StatAmrN80Bin", f"{P}StatUniN80Bin", f"{P}StatUniN104Bin"):
            c = done(sd, study)
            if c:
                r = rows(c)
                fh.write("largest velocity at the end (t = %s),%.4e,%s\n" % (r[-1]["TIME"], float(r[-1]["maxMagUPrime"]), study))
                late = [float(x["maxMagUPrime"]) for x in r if float(x["TIME"]) > 0.02]
                fh.write("largest velocity after 20 ms: smallest and largest,%.3e %.3e,%s\n" % (min(late), max(late), study))
    for k in kept:
        print("NOT REGENERATED: %s: %s is not finished; kept: %s" % k)
