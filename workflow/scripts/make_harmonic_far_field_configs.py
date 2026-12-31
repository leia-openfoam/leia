#!/usr/bin/env python3
"""The narrow band with a harmonic far field in the four advection tests (STATUS.md 11.57).

    make_harmonic_far_field_configs.py     (writes config/slAmr/hf*.yaml from the studies fp*Control.yaml of STATUS 11.52 item 18)

No velocity extension in any arm. Arms, tokens only:
  C0         the plain transport (SL_FAR_FIELD transported), N = 32 and 64, fields kept: the control on the same binaries
             and the identity gate against the tree of STATUS 11.52 (hf<Test>C0).
  H, pad p   SL_FAR_FIELD interfaceBandHarmonic with SL_FAR_FIELD_BAND_LAYERS 6 + p, p = 0, 2, 4 (hf<Test>P<p>):
             the cells of the layers 0 .. 6 + p keep the transported psi, psi in every other cell solves laplacian(psi) = 0.
             6 = 3 layers that the curvature reads + 1 layer for the departure point + 1 layer for the fit there
             (STATUS 11.52 item 3, without the layer of the velocity gradient of an extension) + 1 layer (supervisor).
  Np4        H, pad 2, N = 32 on 4 ranks.  N128: H and C0, pad 2, N = 128 (shear and deformation).
8 ranks; `keep_fields: all` for the topology and the wrong-sign counts at T/2."""
import re
TESTS = ("Translation", "Rotation", "Shear", "Deformation")
HEAD = """# WRITTEN BY workflow/scripts/make_harmonic_far_field_configs.py from {0}.yaml. {1}
# Prediction and what falsifies it: STATUS.md 11.57 (written before the run).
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
    c0 = setv(base(f"fp{t}Control"), "VELOCITY_EXTENSION", "none")
    assert "'movingClosestPointTrace'" not in c0
    write(f"hf{t}C0", c0, f"fp{t}Control", "Arm C0: the plain transport, no velocity extension, psi outside transported.")
    for pad in (0, 2, 4):
        s = setv(setv(c0, "SL_FAR_FIELD", "interfaceBandHarmonic"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad)
        write(f"hf{t}P{pad}", s, f"fp{t}Control", f"Arm H, pad {pad}: the plain transport; psi outside a band of {6 + pad} layers is the harmonic continuation of the band.")
        if pad == 2:
            write(f"hf{t}P2Np4", re.sub(r"^np: .*$", "np: 4", s, flags=re.M), f"fp{t}Control", "Arm H, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
            if t in ("Shear", "Deformation"):
                write(f"hf{t}P2N128", s, f"fp{t}Control", "Arm H, pad 2, N = 128.", ncells="['128']", fields=False)
                write(f"hf{t}C0N128", c0, f"fp{t}Control", "Arm C0, N = 128, the control of hf*P2N128 on the same binaries.", ncells="['128']", fields=False)
