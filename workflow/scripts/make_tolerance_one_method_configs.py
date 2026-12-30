#!/usr/bin/env python3
"""The pressure tolerance on the translating droplet and the rising bubble WITH THE ONE METHOD (STATUS 11.49 item 207).

    make_tolerance_one_method_configs.py     (writes config/slAmr/tolOm*.yaml from omTransAmrN80 and omBubbleAN64)
The studies tolTrans60* and tolBubble32* of STATUS 11.51 were written from omTransAmrN60 and omBubbleAN32, which are configs of
2026-12-28 with older classes (cubicLatticeWallTensorKeptInflow, closestPointTrace, gradientLine). They do not test the method of
the pre-print. These studies repeat the two arms (present tolerance, 1e-13) on the one-method runs of the pre-print. 16 ranks."""
BASES = {"Trans80": "omTransAmrN80", "Bubble64": "omBubbleAN64"}
ARMS = {"A": "1e-09", "P1e4": "1e-13"}
HEAD = """# WRITTEN BY workflow/scripts/make_tolerance_one_method_configs.py from {0}.yaml (the one method, settings since 2026-12-29).
# The arm: P_RGH_TOLERANCE {1} (present 1e-09), U_TOLERANCE 1e-08 (present). One variable against the arm A of the same binaries.
# Prediction and what falsifies it: STATUS.md 11.49 item 207 (written before the run).
"""
for k, base in BASES.items():
    s = "\n".join(l for l in open(f"config/slAmr/{base}.yaml").read().split("\n") if not l.startswith("#"))
    assert "P_RGH_TOLERANCE" not in s and "U_TOLERANCE" not in s, base
    for arm, tol in ARMS.items():
        name = f"tolOm{k}{arm}"
        t = s.replace(f"study_name: {base}", f"study_name: {name}")
        assert t != s
        t = t.replace("axes_override:\n", f"axes_override:\n  U_TOLERANCE: ['1e-08']\n  P_RGH_TOLERANCE: ['{tol}']\n", 1)
        open(f"config/slAmr/{name}.yaml", "w").write(HEAD.format(base, tol) + t)
        print(name)
