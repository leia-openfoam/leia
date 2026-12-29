#!/usr/bin/env python3
"""The gates of STATUS.md 11.49 items 148 (fi*: faster code, equal bits) and 149 (mp*: the locator gradientLineMovedPoints).

    make_moved_points_configs.py        (writes config/slAmr/{fi,mp}*.yaml from the configs of items 145 and 146)
fi*: only the name changes. mp*: the name and VE_TRACE_LOCATOR."""
import re
SRC = {"Shear2D": "tieShear2D", "Shear2DNp1": "tieShear2DNp1", "Shear2DNp8": "tieShear2DNp8", "Trans2D": "tieTrans2D", "BubbleAN32": "tieBubbleAN32",
       "BubbleAN48": "tieBubbleAN48", "BubbleAN64": "omBubbleAN64", "Osc10AmrN60": "omOsc10AmrN60", "Osc10AmrN80": "omOsc10AmrN80",
       "StatAmrN60Bin": "omStatAmrN60Bin", "TransAmrN80": "omTransAmrN80"}
FI = ("Shear2D", "Trans2D", "BubbleAN32", "BubbleAN48", "BubbleAN64", "Osc10AmrN60", "Osc10AmrN80", "StatAmrN60Bin", "TransAmrN80")
for r, src in SRC.items():
    s = open(f"config/slAmr/{src}.yaml").read()
    s = s[s.index("study_name:"):]
    for p in ("fi", "mp") if r in FI else ("mp",):
        t, n = re.subn(r"^study_name: .*$", f"study_name: {p}{r}", s, flags=re.M)
        assert n == 1
        if p == "mp":
            t, n = re.subn(r"(VE_TRACE_LOCATOR:\s*(?:\[|\n\s*- )'?)gradientLineStiffExact", r"\1gradientLineMovedPoints", t)
            assert n == 1, r
            if not r.startswith(("Shear2D", "Trans2D")):     # frozen after the diagnosis, before these gates ran
                t, n = re.subn(r"^axes_override:\s*$", "axes_override:\n  VE_TRACE_LOST: ['follow']\n  VE_TRACE_BEND: ['0.01']", t, flags=re.M)
                assert n == 1, r
        head = ("# %s with faster code for the fit along the interface and the split of the line search. Limit: every bit of the metrics (STATUS 11.49 item 148).\n" if p == "fi" else
                "# %s with the locator gradientLineMovedPoints and nothing else changed. Prediction, limits and what falsifies: STATUS 11.49 item 149.\n") % src
        open(f"config/slAmr/{p}{r}.yaml", "w").write(head + t)

# the diagnosis of item 149: (lost, bend) of the arms; X is the baseline in the same tree (inertness of the two tokens)
ARMS = {"A": ("follow", "1e30"), "B": ("freeze", "0.1"), "C": ("follow", "0.1"), "D": ("follow", "0.01")}
base = open("config/slAmr/mpShear2D.yaml").read()
base = base[base.index("study_name:"):]
for a, (lost, bend) in ARMS.items():
    t = base.replace("study_name: mpShear2D", f"study_name: mpDiag{a}Shear2D")
    t, n = re.subn(r"^axes_override:\s*$", f"axes_override:\n  VE_TRACE_LOST:\n  - {lost}\n  VE_TRACE_BEND:\n  - '{bend}'", t, flags=re.M)
    assert n == 1
    open(f"config/slAmr/mpDiag{a}Shear2D.yaml", "w").write(f"# Arm {a} of the diagnosis of the moved points: lost {lost}, bend {bend}. Hypotheses and predictions: STATUS 11.49 item 149.\n" + t)
t = open("config/slAmr/fiShear2D.yaml").read().replace("study_name: fiShear2D", "study_name: mpDiagXShear2D")
open("config/slAmr/mpDiagXShear2D.yaml", "w").write(t)

# second pair of the droplet N = 80 for the scatter of the clock
for p in ("fi", "mp"):
    t = open(f"config/slAmr/{p}Osc10AmrN80.yaml").read()
    open(f"config/slAmr/{p}Osc10AmrN80R2.yaml", "w").write(t.replace(f"study_name: {p}Osc10AmrN80", f"study_name: {p}Osc10AmrN80R2"))
