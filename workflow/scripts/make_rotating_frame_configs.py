#!/usr/bin/env python3
"""Writes config/slAmr/rf*.yaml (STATUS 11.49 item 157): the 3D deformation flow in a turning frame, with the controls.
The method settings are those of dfmDeformation (the present step); only the problem changes."""
import re
s = open("config/slAmr/dfmDeformation.yaml").read(); body = s[s.index("study_name:"):]
body = body.replace("['pointValue', 'pointValueBackAndForth']", "['pointValue']")
body = body.replace("['cubicLatticeWallTensorInteriorStart', 'cubicLatticeTensorInterpolant']", "['cubicLatticeWallTensorInteriorStart']")
def write(name, what, cells, np=16, **axes):
    b = re.sub(r"study_name: .*", "study_name: " + name, body); b = re.sub(r"\nnp: .*", f"\nnp: {np}", b)
    b = re.sub(r"N_CELLS: .*", "N_CELLS: [" + ", ".join(f"'{n}'" for n in cells) + "]", b)
    for k, v in axes.items():
        b = re.sub(rf"\n  {k}: .*", "", b).replace("axes_override:\n", f"axes_override:\n  {k}: ['{v}']\n")
    open(f"config/slAmr/{name}.yaml", "w").write(f"# WRITTEN BY workflow/scripts/make_rotating_frame_configs.py. {what}\n"
        "# Predictions, limits and what falsifies them: STATUS.md 11.49 item 157.\n" + b)
F = dict(VELOCITY_MODEL="rotatingFrame")
write("rfDeformation", "Deformation flow, one turn of the frame (frame A of arXiv:2611.30464).", (32, 64, 128), **F)
write("rfDeformationN256", "As rfDeformation, the finest mesh.", (256,), np=48, **F)
write("rfNp4", "Control: 4 ranks against 16.", (32,), np=4, **F)
write("rfTurns0", "Control: no turn, against the flow without the frame.", (32, 64), FRAME_TURNS="0", **F)
write("rfRigid", "Control: the rotation alone.", (32, 64, 128), FRAME_FLOW="translation", **F)
write("rfWall", "Control: exact values on the walls instead of the kept values.", (32, 64), BC="characteristicProfile", **F)
write("rfHalfStep", "Control: half the time step.", (64,), CFL="0.15", **F)
write("rfNull", "Inertness: the flow without the frame, against dfmDeformation in every byte.", (32, 64))
