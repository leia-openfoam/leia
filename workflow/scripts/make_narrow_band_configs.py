#!/usr/bin/env python3
"""The narrow band with a rebuilt outside in the four advection tests (STATUS.md 11.54).

    make_narrow_band_configs.py      (writes config/slAmr/nb*.yaml from the studies fp*Foot.yaml of STATUS 11.52 item 18)

Arms, each from the arm F (`footPointNewton` in every cell, studies fp*Foot) with tokens only:
  B, pad p   the velocity extension in a band of 6 + p layers (VE_TRACE_BAND_LAYERS, VE_TRACE_OUTSIDE physical; the lines of
             the start search are at most ceil(sqrt(3) (6 + p)) + 2 cells long, the diagonal of the band), and psi outside the
             band rebuilt from the band (SL_FAR_FIELD interfaceBandRebuild, SL_FAR_FIELD_BAND_LAYERS 6 + p). p = 0, 2, 4.
  P, pad 2   the band of B without the rebuild (SL_FAR_FIELD transported): the control that shows what the rebuild does.
  gates      nbGate<Test>C0 and nbGate<Test>F: C0 and F at N = 32 in this tree, against the tree of 11.52 at tolerance 0.
6 layers: 3 that the curvature of the force reads, 1 of travel, 1 of the fit at the foot, 1 of the velocity gradient of the
foot integrator (STATUS 11.52 item 3). 8 ranks; `keep_fields: all` for the topology at T/2."""
import math, re
TESTS = ("Translation", "Rotation", "Shear", "Deformation")
HEAD = """# WRITTEN BY workflow/scripts/make_narrow_band_configs.py from {0}.yaml. {1}
# Prediction and what falsifies it: STATUS.md 11.54 (written before the run).
"""


def base(name):
    return "\n".join(l for l in open(f"config/slAmr/{name}.yaml").read().split("\n") if not l.startswith("#"))


def setv(s, key, val):
    s, n = re.subn(rf"^(  {key}: ).*$", rf"\1['{val}']", s, flags=re.M)
    if n == 0:
        s = s.replace("axes_override:\n", f"axes_override:\n  {key}: ['{val}']\n", 1)
    return s


def write(name, s, src, what, ncells=None, fields=True):
    s = re.sub(r"^study_name: .*$", f"study_name: {name}", s, flags=re.M)
    if ncells: s = re.sub(r"^(  N_CELLS: ).*$", rf"\1{ncells}", s, flags=re.M)
    if fields: s = s.replace("keep_fields: last", "keep_fields: all")
    open(f"config/slAmr/{name}.yaml", "w").write(HEAD.format(src, what) + s)
    print(name)


for t in TESTS:
    f = base(f"fp{t}Foot")
    for pad in (0, 2, 4):
        n = 6 + pad
        s = f
        for k, v in (("VE_TRACE_BAND_LAYERS", n), ("VE_TRACE_OUTSIDE", "physical"), ("VE_TRACE_LAYERS", math.ceil(math.sqrt(3) * n) + 2),
                     ("SL_FAR_FIELD", "interfaceBandRebuild"), ("SL_FAR_FIELD_BAND_LAYERS", n)):
            s = setv(s, k, v)
        rot = "['32']" if t == "Rotation" else None       # the rotation is read at N = 32 only (gate G1)
        write(f"nb{t}BandP{pad}", s, f"fp{t}Foot", f"Arm B, pad {pad}: the extension in a band of {n} layers, psi outside rebuilt from the band.", ncells=rot)
        if pad == 2:
            if t != "Rotation":
                write(f"nb{t}BandP2N128", s, f"fp{t}Foot", f"Arm B, pad 2, N = 128.", ncells="['128']", fields=False)
            write(f"nb{t}BandP2Np4", re.sub(r"^np: .*$", "np: 4", s, flags=re.M), f"fp{t}Foot", "Arm B, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
            p = setv(setv(s, "SL_FAR_FIELD", "transported"), "SL_FAR_FIELD_BAND_LAYERS", 6)
            write(f"nb{t}PhysP2", p, f"fp{t}Foot", "Arm P, pad 2: the band of B without the rebuild (psi outside transported with the physical velocity).", ncells=rot)
    # Arm R (STATUS 11.54 item 6): the arm F (the extension in EVERY cell, no jump of the transport velocity at a band edge)
    # with psi outside a band of 6 + p layers rebuilt. One variable against F: the rebuild.
    for pad in (0, 2, 4):
        s = setv(setv(f, "SL_FAR_FIELD", "interfaceBandRebuild"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad)
        write(f"nb{t}RebuildP{pad}", s, f"fp{t}Foot", f"Arm R, pad {pad}: the arm F with psi outside a band of {6 + pad} layers rebuilt from the band.", ncells=("['32']" if t == "Rotation" else None))
        if pad == 2:
            write(f"nb{t}RebuildP2Np4", re.sub(r"^np: .*$", "np: 4", s, flags=re.M), f"fp{t}Foot", "Arm R, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
            if t != "Rotation":
                write(f"nb{t}RebuildP2N128", s, f"fp{t}Foot", "Arm R, pad 2, N = 128.", ncells="['128']", fields=False)
    # Arm S (STATUS 11.54 item 7): the arm F with the sign guard outside a band of 6 + p layers and nothing else.
    for pad in (0, 2, 4):
        s = setv(setv(setv(f, "SL_FAR_FIELD", "interfaceBandRebuild"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad), "SL_FAR_FIELD_OUTSIDE", "signGuard")
        write(f"nb{t}SignP{pad}", s, f"fp{t}Foot", f"Arm S, pad {pad}: the arm F; outside a band of {6 + pad} layers a psi with the other sign than its owner takes the value of the owner.", ncells=("['32']" if t == "Rotation" else None))
        if pad == 2:
            write(f"nb{t}SignP2Np4", re.sub(r"^np: .*$", "np: 4", s, flags=re.M), f"fp{t}Foot", "Arm S, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
            if t != "Rotation":
                write(f"nb{t}SignP2N128", s, f"fp{t}Foot", "Arm S, pad 2, N = 128.", ncells="['128']", fields=False)
    # Arm G (STATUS 11.54 item 8): the arm F; a cell outside the band of the last step that changes its sign takes its psi back.
    for pad in (0, 2):
        s = setv(setv(setv(f, "SL_FAR_FIELD", "interfaceBandRebuild"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad), "SL_FAR_FIELD_OUTSIDE", "birthGuard")
        write(f"nb{t}BirthP{pad}", s, f"fp{t}Foot", f"Arm G, pad {pad}: the arm F with the birth guard outside a band of {6 + pad} layers.", ncells=("['32']" if t == "Rotation" else None))
        if pad == 2:
            write(f"nb{t}BirthP2Np4", re.sub(r"^np: .*$", "np: 4", s, flags=re.M), f"fp{t}Foot", "Arm G, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
            if t != "Rotation":
                write(f"nb{t}BirthP2N128", re.sub(r"^np: .*$", "np: 16", s, flags=re.M), f"fp{t}Foot", "Arm G, pad 2, N = 128, 16 ranks.", ncells="['128']", fields=False)
    # Arm G with the smallest band that the rule allows (STATUS 11.54 item 9): 2 layers, from the Courant number below 1.
    if t in ("Shear", "Deformation"):
        s = setv(setv(setv(f, "SL_FAR_FIELD", "interfaceBandRebuild"), "SL_FAR_FIELD_BAND_LAYERS", 2), "SL_FAR_FIELD_OUTSIDE", "birthGuard")
        write(f"nb{t}BirthL2", s, f"fp{t}Foot", "Arm G with a band of 2 layers: the arm F with the birth guard outside the layers that an interface can reach in one step.")
    # the same guard on the run WITHOUT an extension (C0 with the birth guard, pad 2)
    c0 = base(f"fp{t}Control"); c0 = re.sub(r"^(  VELOCITY_EXTENSION: ).*$", r"\1['none']", c0, flags=re.M)
    c0 = setv(setv(setv(c0, "SL_FAR_FIELD", "interfaceBandRebuild"), "SL_FAR_FIELD_BAND_LAYERS", 8), "SL_FAR_FIELD_OUTSIDE", "birthGuard")
    write(f"nb{t}BirthC0P2", c0, f"fp{t}Control", "The run without an extension with the birth guard outside a band of 8 layers.", ncells=("['32']" if t == "Rotation" else None))
    write(f"nbGate{t}F", f, f"fp{t}Foot", "Gate: the arm F at N = 32 in this tree.", ncells="['32']", fields=False)
    c = base(f"fp{t}Control")
    c = re.sub(r"^(  VELOCITY_EXTENSION: ).*$", r"\1['none']", c, flags=re.M)
    write(f"nbGate{t}C0", c, f"fp{t}Control", "Gate: the arm C0 (no extension) at N = 32 in this tree.", ncells="['32']", fields=False)
