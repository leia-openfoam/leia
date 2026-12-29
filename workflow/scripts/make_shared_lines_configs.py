#!/usr/bin/env python3
"""Configs of the gate and the timing of the shared lines (STATUS.md 11.49 item 150).

    make_shared_lines_configs.py      (writes config/slAmr/sh*.yaml)
sh<case><ranks><R|M>: the lines of each rank alone (R) or shared by the machine (M); Mp: with the moved points."""
import re
SRC = {("Osc", 4): "scOscN80Np4", ("Osc", 16): "scOscN80Np16", ("Bub", 16): "scBubN64Np16", ("Bub", 24): "scBubN64Np24"}
FULL = {"OscFull": "fiOsc10AmrN80", "BubFull": "fiBubbleAN64", "TransFull": "fiTransAmrN80"}
def write(name, src, group, moved):
    s = open(f"config/slAmr/{src}.yaml").read(); s = s[s.index("study_name:"):]
    s = re.sub(r"^study_name: .*$", f"study_name: {name}", s, flags=re.M)
    add = f"axes_override:\n  VE_TRACE_GROUP: ['{group}']\n"
    if moved:
        s, n = re.subn("gradientLineStiffExact", "gradientLineMovedPoints", s); assert n == 1, (name, n)
        add += "  VE_TRACE_LOST: ['follow']\n  VE_TRACE_BEND: ['0.01']\n"
    s, n = re.subn(r"^axes_override:\s*\n", add, s, flags=re.M); assert n == 1
    open(f"config/slAmr/{name}.yaml", "w").write(f"# SHARED LINES (STATUS.md 11.49 item 150): {src}, VE_TRACE_GROUP {group}{', moved points' if moved else ''}. Limit and prediction: item 150.\n" + s)
for (c, p), src in SRC.items():
    for g in ("rank", "machine"):
        for m in (False, True): write(f"sh{c}{p}{g[0].upper()}{'Mp' if m else ''}", src, g, m)
for c, src in FULL.items():
    for g in ("rank", "machine"): write(f"sh{c}{g[0].upper()}", src, g, False)
    write(f"sh{c}MMp", src, "machine", True)
for c in ("Osc", "Bub"): write(f"sh{c}16MTwoNodes", SRC[(c, 16)], "machine", False)     # OpenFOAM sees two machines of 8 ranks
