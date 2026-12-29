#!/usr/bin/env python3
"""The gates of STATUS.md 11.49 items 148 (fi*: faster code, equal bits) and 149 (mp*: the locator gradientLineMovedPoints).

    make_moved_points_configs.py        (writes config/slAmr/{fi,mp}*.yaml from the configs of items 145 and 146)
fi*: only the name changes. mp*: the name and VE_TRACE_LOCATOR."""
import re
SRC = {"Shear2D": "tieShear2D", "Shear2DNp1": "tieShear2DNp1", "Shear2DNp8": "tieShear2DNp8", "Trans2D": "tieTrans2D", "BubbleAN32": "tieBubbleAN32",
       "BubbleAN48": "tieBubbleAN48", "BubbleAN64": "omBubbleAN64", "Osc10AmrN60": "omOsc10AmrN60", "Osc10AmrN80": "omOsc10AmrN80",
       "StatAmrN60Bin": "omStatAmrN60Bin", "TransAmrN80": "omTransAmrN80"}
FI = ("Shear2D", "Trans2D", "BubbleAN32", "Osc10AmrN60", "Osc10AmrN80")
for r, src in SRC.items():
    s = open(f"config/slAmr/{src}.yaml").read()
    s = s[s.index("study_name:"):]
    for p in ("fi", "mp") if r in FI else ("mp",):
        t, n = re.subn(r"^study_name: .*$", f"study_name: {p}{r}", s, flags=re.M)
        assert n == 1
        if p == "mp":
            t, n = re.subn(r"(VE_TRACE_LOCATOR:\s*(?:\[|\n\s*- )'?)gradientLineStiffExact", r"\1gradientLineMovedPoints", t)
            assert n == 1, r
        head = ("# %s with faster code for the fit along the interface and the split of the line search. Limit: every bit of the metrics (STATUS 11.49 item 148).\n" if p == "fi" else
                "# %s with the locator gradientLineMovedPoints and nothing else changed. Prediction, limits and what falsifies: STATUS 11.49 item 149.\n") % src
        open(f"config/slAmr/{p}{r}.yaml", "w").write(head + t)
