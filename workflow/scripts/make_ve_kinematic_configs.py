#!/usr/bin/env python3
"""Writes config/slAmr/ve*.yaml (STATUS 11.49 item 189): the deformation flow, plain and in the turning frame, in the
kinematic solver with and without the velocity extension of the two-phase method (two arms of one study).
Every other setting is the one of the base study (rfWall, rfNull). 8 ranks."""
import re
def write(name, base, what, cells, arms="none', 'movingClosestPointTrace", np=8, pad=None):
    s = open(f"config/slAmr/{base}.yaml").read(); b = s[s.index("study_name:"):]
    b = re.sub(r"study_name: .*", "study_name: " + name, b); b = re.sub(r"\nnp: .*", f"\nnp: {np}", b)
    b = re.sub(r"N_CELLS: .*", "N_CELLS: [" + ", ".join(f"'{n}'" for n in cells) + "]", b)
    ve = [("VELOCITY_EXTENSION", arms), ("VE_TRACE_LOCATOR", "gradientLineStiffExact"), ("VE_TRACE_LAYERS", "1000"), ("VE_TRACE_LOST", "follow"),
          ("VE_TRACE_GROUP", "machine"), ("VE_TRACE_BEND", "0.1"), ("VE_TRACE_SAMPLER", "cellPoint"), ("VE_TRACE_PROJECTION", "fullVector")]
    for k, v in ve: b = re.sub(rf"\n  {k}: .*", "", b).replace("axes_override:\n", f"axes_override:\n  {k}: ['{v}']\n")
    if pad is not None: b = b.replace("axes_override:\n", f"axes_override:\n  DOMAIN_PAD_XY: ['{pad}']\n")
    open(f"config/slAmr/{name}.yaml", "w").write(f"# WRITTEN BY workflow/scripts/make_ve_kinematic_configs.py from {base}.yaml. {what}\n"
        "# Two arms: VELOCITY_EXTENSION none | movingClosestPointTrace. Predictions, controls and what falsifies them: STATUS.md 11.49 item 189.\n" + b)
write("veTurned", "rfWall", "Deformation flow in the turning frame.", (32, 64))
write("veDeformation", "rfNull", "Deformation flow, reversed, no flow through the walls.", (32, 64))
# N = 128, the arm with the extension only (16 ranks); the arms without it are rfWallN128 and the detrixheAslam arm of qrDeformation
write("veTurnedN128", "rfWall", "Deformation flow in the turning frame, N = 128, the arm with the extension.", (128,), arms="movingClosestPointTrace", np=16)
write("veDeformationN128", "rfNull", "Deformation flow, reversed, N = 128, the arm with the extension.", (128,), arms="movingClosestPointTrace", np=16)
# The turning frame in a box that is wider by 0.25 on each side along x and y (STATUS 11.49 item 195): no interface near a wall with inflow
write("veWide", "rfWall", "Deformation flow in the turning frame, the box wider by 0.25 on each side along x and y.", (32, 64), np=16, pad="0.25")
write("veWidePad0", "rfWall", "Control: the token DOMAIN_PAD_XY 0 gives the runs of rfWall in every byte.", (32,), arms="none", np=16, pad="0")
