#!/usr/bin/env python3
"""Writes config/slAmr/veo*.yaml (STATUS.md 11.52): the velocity extension in the kinematic solver with the points of
the EXACT level set (exactFlowLevelSet, a diagnostic), with no band cell without a point (interfaceBandFilled) and
with the closest points of the EXACT interface (exactFlowInterfaceMarkers, a diagnostic).
Reversed deformation flow (settings of rfNull) and, as the unit gate, the rigid motion in the turning frame (rfWallRigid).
One study for each arm group, because the workflow builds the product of the axes. Run from the root of the clone."""
import re

JUMP = "movingClosestPointTraceJumpReport"
ERR = "movingClosestPointTraceErrorReport"
STIFF = "gradientLineStiffExact"
# arm group -> (velocity extensions, locator, inner, inner2, band layers, outside)
ARMS = {
    "Control":      (["none", "movingClosestPointTrace", JUMP], STIFF, "none", "none", ["6"], "inner"),
    "Oracle":       ([JUMP], "exactFlowLevelSet", STIFF, "none", ["6"], "inner"),
    "Fill":         ([JUMP], "interfaceBandFilled", STIFF, "none", ["6", "8", "10"], "inner"),
    "FillPhysical": ([JUMP], "interfaceBandFilled", STIFF, "none", ["10"], "physical"),
    "OracleFill":   ([JUMP], "interfaceBandFilled", "exactFlowLevelSet", STIFF, ["10"], "inner"),
    # E3 (STATUS.md 11.52 item 6): the closest point of the exact interface (material markers) in every cell
    "Markers":      ([JUMP], "exactFlowInterfaceMarkers", "none", "none", ["6"], "inner"),
    # E4 (STATUS.md 11.52 item 10): the closest point on the quadratic of an interface cell of its own level set, every cell
    "Quadric":      ([JUMP], "interfaceCellQuadric", "none", "none", ["6"], "inner"),
    # the foot point on the own zero set (STATUS.md 11.52 item 16; Hartmann 2003): the start is the end of the gradient
    # line, or the point of a neighbour for every cell without one (band of 1000 layers = every cell)
    "FootParabola": ([JUMP], "footPointTangentParabola", "interfaceBandFilled", STIFF, ["1000"], "inner"),
    "FootNewton":   ([JUMP], "footPointNewton", "interfaceBandFilled", STIFF, ["1000"], "inner"),
}


def quoted(values):
    return "[" + ", ".join("'%s'" % v for v in values) + "]"


def write(name, base, what, group, cells, np=8, extensions=None, layers=None, keep=None, end=None, extra=None):
    ve, locator, inner, inner2, band, outside = ARMS[group]
    ve = extensions or ve
    band = layers or band
    s = open("config/slAmr/%s.yaml" % base).read()
    b = s[s.index("study_name:"):]
    b = re.sub(r"study_name: .*", "study_name: " + name, b)
    b = re.sub(r"\nnp: .*", "\nnp: %d" % np, b)
    b = re.sub(r"N_CELLS: .*", "N_CELLS: " + quoted(cells), b)
    if keep: b = re.sub(r"keep_fields: .*", "keep_fields: " + keep, b)
    if end: b = re.sub(r"END_TIME: .*", "END_TIME: ['%s']" % end, b)
    tokens = [("VELOCITY_EXTENSION", ve), ("VE_TRACE_LOCATOR", [locator]), ("VE_TRACE_INNER", [inner]),
              ("VE_TRACE_INNER2", [inner2]), ("VE_TRACE_BAND_LAYERS", band), ("VE_TRACE_OUTSIDE", [outside]),
              ("VE_TRACE_LAYERS", ["1000"]), ("VE_TRACE_LOST", ["follow"]), ("VE_TRACE_GROUP", ["machine"]),
              ("VE_TRACE_BEND", ["0.1"]), ("VE_TRACE_SAMPLER", ["cellPoint"]), ("VE_TRACE_PROJECTION", ["fullVector"])]
    tokens += [(k, [v]) for k, v in (extra or {}).items()]
    for key, values in reversed(tokens):
        b = re.sub(r"\n  %s: .*" % key, "", b)
        b = b.replace("axes_override:\n", "axes_override:\n  %s: %s\n" % (key, quoted(values)))
    open("config/slAmr/%s.yaml" % name, "w").write(
        "# WRITTEN BY workflow/scripts/make_ve_oracle_configs.py from %s.yaml. %s\n"
        "# Arm group %s. Predictions, gates and what falsifies them: STATUS.md 11.52 item 4 (pre-registered 2026-12-30).\n"
        % (base, what, group) + b)


for g in ARMS:
    if g == "Quadric": continue
    write("veo" + g, "veDeformation", "Deformation flow, reversed, no flow through the walls.", g, (32, 64))
    # the unit gate U1: the rigid motion in the turning frame; the fill with the derived count and with the widest pad
    write("veoRigid" + g, "rfWallRigid", "Unit gate: the rigid motion in the turning frame.", g, (32, 64),
          extensions=["none", "movingClosestPointTrace"] if g == "Control" else None,
          layers=["6", "10"] if g == "Fill" else None)
# the 4-rank check at N = 32 against the 8 ranks of the studies above
write("veoNp4Control", "veDeformation", "4-rank check of the arm C2.", "Control", (32,), np=4, extensions=[JUMP])
write("veoNp4Oracle", "veDeformation", "4-rank check of the arm E1.", "Oracle", (32,), np=4)
write("veoNp4Fill", "veDeformation", "4-rank check of the arm E2 with 10 layers.", "Fill", (32,), np=4, layers=["10"])
write("veoNp4OracleFill", "veDeformation", "4-rank check of the arm E12.", "OracleFill", (32,), np=4)
write("veoNp4Markers", "veDeformation", "4-rank check of the arm E3.", "Markers", (32,), np=4)
# the turning frame in the wide box (settings of veWide, 16 ranks; STATUS.md 11.52 item 8)
write("veoWideControl", "veWide", "Turning frame in the wide box, the controls.", "Control", (32, 64), np=16,
      extensions=["none", "movingClosestPointTrace"])
write("veoWideFill", "veWide", "Turning frame in the wide box, the fill with 10 layers.", "Fill", (32, 64), np=16, layers=["10"])
write("veoWideMarkers", "veWide", "Turning frame in the wide box, the closest points of the exact interface.", "Markers", (32, 64), np=16)
# the fields at T/2 kept, for workflow/scripts/sl_exact_field.py (where the liquid with the wrong sign is; STATUS.md 11.52 item 8)
write("veoFieldsControl", "veDeformation", "Reversed flow, the controls, the fields at T/2 kept.", "Control", (32, 64),
      extensions=["none", "movingClosestPointTrace"], keep="all")
write("veoFieldsMarkers", "veDeformation", "Reversed flow, the closest points of the exact interface, the fields at T/2 kept.",
      "Markers", (32, 64), keep="all")
# the identity of the wide-box controls against veWide of the reference tree, at N = 32 (the N = 64 controls are those of veWide)
write("veoWideControlN32", "veWide", "Turning frame in the wide box, the controls at N = 32 (identity against veWide).", "Control", (32,),
      np=16, extensions=["none", "movingClosestPointTrace"])
# the table of errors against the exact extended velocity (STATUS.md 11.52 item 9): the present extension with the report;
# N = 128 for the first step only (the sphere at t = 0)
write("veoError", "veDeformation", "Reversed flow, the present extension with the error table.", "Control", (32, 64), extensions=[ERR])
write("veoErrorN128", "veDeformation", "The error table at t = 0 at N = 128 (a run of a few steps).", "Control", (128,),
      extensions=[ERR], end="0.0001")
# E4: the existing locator interfaceCellQuadric with layers 1000 (a point for every cell that the sweeps reach)
write("veoQuadric", "veDeformation", "Reversed flow, the closest point on the quadratic of an interface cell.", "Quadric", (32, 64))
write("veoWideQuadricN32", "veWide", "Turning frame in the wide box, N = 32, the closest point on the quadratic of an interface cell.",
      "Quadric", (32,), np=16)
# the third mesh for E3 (STATUS.md 11.52 item 15): reversed flow on 16 ranks, wide box on 24 ranks, and the wide-box run
# without an extension on 8 ranks (no control at N = 128 exists for the wide box)
write("veoMarkersN128", "veDeformation", "Reversed flow, N = 128, the closest points of the exact interface.", "Markers", (128,), np=16)
write("veoWideMarkersN128", "veWide", "Turning frame in the wide box, N = 128, the closest points of the exact interface.",
      "Markers", (128,), np=24)
write("veoWideControlN128", "veWide", "Turning frame in the wide box, N = 128, no extension.", "Control", (128,), np=8,
      extensions=["none"])
# the foot point locators: the wide box, 4 ranks, and the pure translation of the quadratic sphere (rotatingFrame with
# no turn and the velocity (0.1 0.1 0.1); the walls give the exact values where the flow enters)
TRANS = {"FRAME_TURNS": "0", "FRAME_SPEED": "0.1"}
write("veoTransControl", "rfWallRigid", "Unit gate: the translating quadratic sphere, the controls.", "Control", (32, 64),
      extensions=["none", "movingClosestPointTrace"], extra=TRANS)
for g in ("FootParabola", "FootNewton"):
    write("veoWide" + g, "veWide", "Turning frame in the wide box, the foot point on the own zero set.", g, (32, 64), np=16)
    write("veoNp4" + g, "veDeformation", "4-rank check of the foot point locator.", g, (32,), np=4)
    write("veoTrans" + g, "rfWallRigid", "Unit gate: the translating quadratic sphere, the foot point locator.", g, (32, 64),
          extra=TRANS)
