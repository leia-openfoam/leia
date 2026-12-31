#!/usr/bin/env python3
"""Writes config/slAmr/fp*.yaml (STATUS.md 11.52 item 18): the four advection tests of the pre-print with no extension
(C0), with movingClosestPointTrace and the end of the gradient line (C1), and with the foot point locator footPointNewton
(F, the start from interfaceBandFilled over the gradient lines, every cell). Settings of qvTranslationExactNp4,
qvRotationN72, qvShear, qvDeformation; 8 ranks at N = 32, 64 and 16 ranks at N = 128. Run from the root of the clone."""
import re

STIFF = "gradientLineStiffExact"


def quoted(v):
    return "[" + ", ".join("'%s'" % x for x in v) + "]"


def write(name, base, what, ve, locator, inner, inner2, band, cells, np, keep=None):
    s = open("config/slAmr/%s.yaml" % base).read()
    b = s[s.index("study_name:"):]
    b = re.sub(r"study_name: .*", "study_name: " + name, b)
    b = re.sub(r"\nnp: .*", "\nnp: %d" % np, b)
    b = re.sub(r"N_CELLS: .*", "N_CELLS: " + quoted(cells), b)
    if keep: b = re.sub(r"keep_fields: .*", "keep_fields: " + keep, b)
    tokens = [("VELOCITY_EXTENSION", ve), ("VE_TRACE_LOCATOR", [locator]), ("VE_TRACE_INNER", [inner]),
              ("VE_TRACE_INNER2", [inner2]), ("VE_TRACE_BAND_LAYERS", [band]), ("VE_TRACE_OUTSIDE", ["inner"]),
              ("VE_TRACE_LAYERS", ["1000"]), ("VE_TRACE_LOST", ["follow"]), ("VE_TRACE_GROUP", ["machine"]),
              ("VE_TRACE_BEND", ["0.1"]), ("VE_TRACE_SAMPLER", ["cellPoint"]), ("VE_TRACE_PROJECTION", ["fullVector"])]
    for k, v in reversed(tokens):
        b = re.sub(r"\n  %s: .*" % k, "", b)
        b = b.replace("axes_override:\n", "axes_override:\n  %s: %s\n" % (k, quoted(v)))
    open("config/slAmr/%s.yaml" % name, "w").write(
        "# WRITTEN BY workflow/scripts/make_foot_advection_configs.py from %s.yaml (the study of the pre-print). %s\n"
        "# Predictions and what falsifies them: STATUS.md 11.52 item 18 (pre-registered 2026-12-31).\n" % (base, what) + b)


for tag, base in (("Translation", "qvTranslationExactNp4"), ("Rotation", "qvRotationN72"), ("Shear", "qvShear"),
                  ("Deformation", "qvDeformation")):
    for suffix, cells, np in (("", ("32", "64"), 8), ("N128", ("128",), 16)):
        # the controls at N = 128 on 8 ranks: only two sets of 16 cores of one NUMA node were free in the night of 2026-12-31
        write("fp%sControl%s" % (tag, suffix), base, tag + ": C0 and C1.", ["none", "movingClosestPointTrace"], STIFF,
              "none", "none", "6", cells, 8)
        write("fp%sFoot%s" % (tag, suffix), base, tag + ": the foot point locator.", ["movingClosestPointTrace"],
              "footPointNewton", "interfaceBandFilled", STIFF, "1000", cells, np)
write("fpDeformationFootNp4", "qvDeformation", "Deformation: the foot point locator on 4 ranks.",
      ["movingClosestPointTrace"], "footPointNewton", "interfaceBandFilled", STIFF, "1000", ("32",), 4)
# the gate of the template change of 2026-12-31: C0 at N = 32, run in the tree before and in the tree after the change
for tag, base in (("Translation", "qvTranslationExactNp4"), ("Rotation", "qvRotationN72"), ("Shear", "qvShear")):
    write("fpGate" + tag, base, tag + ": C0 at N = 32, the gate of the template change.", ["none"], STIFF, "none", "none",
          "6", ("32",), 8)
# the warm start of the foot point locator (STATUS.md 11.52 item 20): arm Fw, and the gate W0 (F at N = 32 in the new tree)
for tag, base in (("Translation", "qvTranslationExactNp4"), ("Rotation", "qvRotationN72"), ("Shear", "qvShear"),
                  ("Deformation", "qvDeformation")):
    write("fp%sWarm" % tag, base, tag + ": the foot point locator with the warm start.", ["movingClosestPointTrace"],
          "footPointNewtonWarm", "interfaceBandFilled", STIFF, "1000", ("32", "64"), 8)
write("fpDeformationWarmNp4", "qvDeformation", "Deformation: the warm start on 4 ranks.", ["movingClosestPointTrace"],
      "footPointNewtonWarm", "interfaceBandFilled", STIFF, "1000", ("32",), 4)
write("fpGateDeformationFoot", "qvDeformation", "Deformation: F at N = 32, the gate of the division of the class.",
      ["movingClosestPointTrace"], "footPointNewton", "interfaceBandFilled", STIFF, "1000", ("32",), 8)
# the fields at T/2 kept (suffix K), for the liquid and gas components and the Euler characteristic of
# workflow/scripts/liquid_components.py at T/2 and at T (STATUS.md 11.52 item 19): shear and deformation, every arm
for tag, base in (("Shear", "qvShear"), ("Deformation", "qvDeformation")):
    write("fp%sControlK" % tag, base, tag + ": C0 and C1, fields kept.", ["none", "movingClosestPointTrace"], STIFF, "none",
          "none", "6", ("32", "64"), 8, keep="all")
    for arm, locator in (("Foot", "footPointNewton"), ("Warm", "footPointNewtonWarm")):
        write("fp%s%sK" % (tag, arm), base, tag + ": %s, fields kept." % locator, ["movingClosestPointTrace"], locator,
              "interfaceBandFilled", STIFF, "1000", ("32", "64"), 8, keep="all")
# the controls at N = 128 on 16 ranks (suffix R16): on 8 ranks C1 needs about 6 h (measured rate, 2026-12-31 00:08 UTC)
for tag, base in (("Shear", "qvShear"), ("Deformation", "qvDeformation")):
    write("fp%sControlN128R16" % tag, base, tag + ": C0 and C1 at N = 128, 16 ranks.", ["none", "movingClosestPointTrace"],
          STIFF, "none", "none", "6", ("128",), 16)
# C0 and C1 at N = 128 as single studies on 8 ranks (the two free sets of 8 cores of the night of 2026-12-31)
for tag, base in (("Shear", "qvShear"), ("Deformation", "qvDeformation")):
    write("fp%sC0N128" % tag, base, tag + ": C0 at N = 128, 8 ranks.", ["none"], STIFF, "none", "none", "6", ("128",), 8)
    write("fp%sC1N128" % tag, base, tag + ": C1 at N = 128, 8 ranks.", ["movingClosestPointTrace"], STIFF, "none", "none",
          "6", ("128",), 8)
write("fpShearC1N128R16", "qvShear", "Shear: C1 at N = 128, 16 ranks.", ["movingClosestPointTrace"], STIFF, "none", "none", "6",
      ("128",), 16)
