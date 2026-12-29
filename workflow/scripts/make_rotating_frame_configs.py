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
X = dict(BC="characteristicProfile", **F)      # the flow enters through the walls: exact values there
write("rfWall", "Deformation flow, one turn of the frame (frame A of arXiv:2611.30464), exact inflow values.", (32, 64), **X)
write("rfWallN128", "As rfWall.", (128,), **X)
write("rfWallN256", "As rfWall, the finest mesh.", (256,), np=48, **X)
write("rfWallRigid", "Control: the rotation alone, exact inflow values.", (32, 64, 128), FRAME_FLOW="translation", **X)
write("rfWallHalfStep", "Control: half the time step, exact inflow values.", (64,), CFL="0.15", **X)
write("rfNp4", "Control: 4 ranks against 16.", (32,), np=4, **F)
write("rfTurns0", "Control: no turn, against the flow without the frame.", (32, 64), FRAME_TURNS="0", **F)
write("rfNull", "Inertness: the flow without the frame, against dfmDeformation in every byte.", (32, 64))

# Errors over the CFL number (STATUS 11.49 item 166); CFL 0.3 exists: dfmDeformation, dfmShear, rfWall, rfWallN128
C = "0.6', '0.9"
for n, cells in (("", (32, 64)), ("N128", (128,))):
    write("cflTurned" + n, "Errors over the CFL number: deformation flow, turning frame, exact inflow values (item 166).", cells, CFL=C, **X)
    write("cflDeformation" + n, "Errors over the CFL number: deformation flow (item 166).", cells, CFL=C)
s = open("config/slAmr/dfmShear.yaml").read(); body = s[s.index("study_name:"):]
body = body.replace("['cubicLatticeWallTensorInteriorStart', 'cubicLatticeTensorInterpolant']", "['cubicLatticeWallTensorInteriorStart']")
for n, cells in (("", (32, 64)), ("N128", (128,))): write("cflShear" + n, "Errors over the CFL number: shear flow (item 166).", cells, CFL=C)
write("cflShearNull", "Control: equals dfmShear in every byte (item 166).", (32, 64))
