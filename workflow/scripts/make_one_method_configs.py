#!/usr/bin/env python3
"""The coupled cases of the pre-print with the settings of the one method since 2026-12-29 (STATUS 11.49 item 146).

    make_one_method_configs.py            (writes config/slAmr/om*.yaml from the configs mv* of the pre-print)
Three tokens change against mv*: VE_TRACE_LOCATOR gradientLineStiffExact, SL_REFINEMENT_BAND interfaceStencilAndWallsTravel (adapted
runs) and SL_MESH_TRANSFER quadraticFitInteriorExtended (item 121, already the transfer of the translating droplet). 16 ranks in every run."""
import re
RUNS = {"StatAmrN60Bin": 1200, "StatAmrN80BinT100": 1200, "StatAmrN104Bin": 1200, "TransAmrN80": 720, "BubbleAN64": 720,
        **{f"Osc{a}AmrN{n}": 900 for a in ("05", "10") for n in (60, 80, 104)}}
HEAD = """# THE ONE METHOD WITH ITS SETTINGS SINCE 2026-12-29 (decision of the supervisor; STATUS 11.49 item 146, pre-registered there).
# mv{0} with the exact gradient line and, on an adapted mesh, the travel band and the extended transfer; 16 ranks. Written by make_one_method_configs.py.
"""
for r, t in RUNS.items():
    s = open(f"config/slAmr/mv{r}.yaml").read()
    s = "\n".join(l for l in s.split("\n") if not l.startswith("#"))
    for a, b in ((r"^study_name: .*$", f"study_name: om{r}"), (r"^np: .*$", "np: 16"), (r"^solve_runtime: .*$", f"solve_runtime: {t}"),
                 (r"^(  VE_TRACE_LOCATOR: ).*$", r"\1['gradientLineStiffExact']"), (r"^(  SL_REFINEMENT_BAND: ).*$", r"\1['interfaceStencilAndWallsTravel']"),
                 (r"^(  SL_MESH_TRANSFER: ).*$", r"\1['quadraticFitInteriorExtended']")):
        s, n = re.subn(a, b, s, flags=re.M)
        assert n == 1 or "Bubble" in r, (r, a, n)
    if "PHASE_INDICATOR" not in s:   # config/config.yaml sweeps two indicators
        s = s.replace("axes_override:\n", "axes_override:\n  PHASE_INDICATOR: ['detrixheAslam']\n", 1)
    if r == "Osc10AmrN104":   # the fields of the animation and of the figure
        s = s.replace("keep_fields: last", "keep_fields: all")
    open(f"config/slAmr/om{r}.yaml", "w").write(HEAD.format(r) + s)
