#!/usr/bin/env python3
"""Writes config/slAmr/tol*.yaml (STATUS 11.51): the coupled cases of the one method (om*) with tighter absolute
tolerances of the linear solvers. One variable for each arm: P_RGH_TOLERANCE (p_rgh and p_rghFinal; present 1e-09) or
U_TOLERANCE (U and UFinal; present 1e-08). Every other setting is the one of the base study. 16 ranks.

CORRECTION 2026-12-30 (STATUS 11.49 item 207): the bases omTransAmrN60 and omBubbleAN32 are configs of 2026-12-28
with older classes; the studies tolTrans60* and tolBubble32* are therefore not runs of the one method. The bases
omStatAmr* and omOsc10AmrN60 are runs of the one method. make_tolerance_one_method_configs.py writes the repeat.

    make_tolerance_configs.py
"""
import re
HEAD = """# WRITTEN BY workflow/scripts/make_tolerance_configs.py from {base}.yaml. {what}
# The arm: P_RGH_TOLERANCE {p} (present 1e-09), U_TOLERANCE {u} (present 1e-08). One variable against the arm A.
# Prediction, thresholds and what falsifies them: STATUS.md 11.51 (written before the first run).
"""
def write(name, base, what, p="1e-09", u="1e-08", end=None, runtime=None, np=None):
    s = open(f"config/slAmr/{base}.yaml").read(); b = s[s.index("study_name:"):]
    b = re.sub(r"study_name: .*", "study_name: " + name, b)
    for k, v in (("P_RGH_TOLERANCE", p), ("U_TOLERANCE", u)):
        b = re.sub(rf"\n  {k}: .*", "", b).replace("axes_override:\n", f"axes_override:\n  {k}: ['{v}']\n")
    if end: b, n = re.subn(r"END_TIME: .*", f"END_TIME: ['{end}']", b); assert n == 1
    if runtime: b = re.sub(r"solve_runtime: .*", f"solve_runtime: {runtime}", b)
    if np: b = re.sub(r"\nnp: .*", f"\nnp: {np}", b)
    b = re.sub(r"keep_fields: .*", "keep_fields: last", b)      # the file quota of the scratch file system
    open(f"config/slAmr/{name}.yaml", "w").write(HEAD.format(base=base, what=what, p=p, u=u) + b)
ARMS = {"A": ("1e-09", "1e-08", "the present tolerances"), "B": ("1e-09", "1e-08", "the present tolerances again (noise floor of two equal runs)"),
        "P10": ("1e-10", "1e-08", "pressure 10 times tighter"), "P100": ("1e-11", "1e-08", "pressure 100 times tighter"),
        "U10": ("1e-09", "1e-09", "momentum 10 times tighter"), "U100": ("1e-09", "1e-10", "momentum 100 times tighter"),
        "Both": ("1e-11", "1e-10", "pressure and momentum 100 times tighter")}
for n, base in ((60, "omStatAmrN60Bin"), (80, "omStatAmrN80BinT100")):      # the droplet at rest to 200 ms (the criterion reads 100 to 200 ms)
    for a, (p, u, what) in ARMS.items(): write(f"tolStat{n}{a}", base, f"Droplet at rest, N_f = {n}, binary start: {what}.", p, u, end="0.2", runtime=2880)
for tag, base, label in (("Trans60", "omTransAmrN60", "Translating droplet, N_f = 60"), ("Osc60", "omOsc10AmrN60", "Oscillating droplet, 10 %, N_f = 60"), ("Bubble32", "omBubbleAN32", "Rising bubble, case A, N = 32")):
    for a in ("A", "B", "Both"): write(f"tol{tag}{a}", base, f"{label}: {ARMS[a][2]}.", ARMS[a][0], ARMS[a][1])
# The 4-rank check of the clone before the study: the tightest arm and the present arm for 2 ms on 4 ranks
for a in ("A", "Both"): write(f"tolStat60{a}Np4", "omStatAmrN60Bin", f"4-rank check, droplet at rest, 2 ms: {ARMS[a][2]}.", ARMS[a][0], ARMS[a][1], end="0.002", np=4)
# The extension of STATUS 11.51 item 7: the pressure tolerance down to 1e-14 at N_f = 60 (where is the floor), and N_f = 80
for a, p in (("P1e3", "1e-12"), ("P1e4", "1e-13"), ("P1e5", "1e-14")):
    for n, base in ((60, "omStatAmrN60Bin"), (80, "omStatAmrN80BinT100")):
        write(f"tolStat{n}{a}", base, f"Droplet at rest, N_f = {n}, binary start: pressure tolerance {p}.", p, "1e-08", end="0.2", runtime=2880)
# Item 8: two more decades at N_f = 60, to find the level where the tolerance is not reachable
for a, p in (("P1e7", "1e-16"), ("P1e9", "1e-18")): write(f"tolStat60{a}", "omStatAmrN60Bin", f"Droplet at rest, N_f = 60, binary start: pressure tolerance {p}.", p, "1e-08", end="0.2", runtime=2880)
# Item 9: the other cases with the candidate of the study, the pressure tolerance 1e-13 alone
for tag, base, label in (("Trans60", "omTransAmrN60", "Translating droplet, N_f = 60"), ("Osc60", "omOsc10AmrN60", "Oscillating droplet, 10 %, N_f = 60"), ("Bubble32", "omBubbleAN32", "Rising bubble, case A, N = 32")):
    write(f"tol{tag}P1e4", base, f"{label}: pressure tolerance 1e-13.", "1e-13", "1e-08")
# Item 12: the floor over 1 s (does the largest velocity grow?), with the arm 1e-11 as the control
for a, p in (("P100Long", "1e-11"), ("P1e4Long", "1e-13")): write(f"tolStat60{a}", "omStatAmrN60Bin", f"Droplet at rest, N_f = 60, binary start, 1 s: pressure tolerance {p}.", p, "1e-08", end="1.0", runtime=2880)
