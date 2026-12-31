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
  W          the translation arms again with PURGE_WRITE 0 (hfTranslationW*): every written time is kept, for the error by
             cell layer and by time (hf_layers.py); the steps and the results at T equal those of hfTranslation*.
  Gamg       H, pad 2, with SL_FAR_FIELD_HARMONIC_SOLVER GAMG (deformation, N = 64 and 128): the cost of the solve with multigrid.
  Gate       hfGate<Test>C0: C0 at N = 32 after the template change that adds the solver token, against hf<Test>C0.
  hl*        the blocks on Lichtenberg (order of the supervisor, 2026-12-31), ONE mesh and one arm for each study, so that every
             case is its own job: the four tests at N = 128 on 16 ranks (C0, P0, P2, P4); the deformation flow with GAMG at
             N = 64 and 128; N = 32 on 4 ranks and N = 64 on 16 ranks (a rank without band cells); the turning frame in the
             wide box (DOMAIN_PAD_XY 0.25, study veWide) at N = 64 (16 ranks) and N = 128 (32 ranks); N = 256 (48 ranks).
  hn*        the continuation with the slope of the band (SL_FAR_FIELD interfaceBandLinear, SL_FAR_FIELD_ORDER 1 | 2; STATUS 11.57
             item 5): hn<Test>L<order>P<pad>, N = 32 and 64, the translation with every written time kept; hnGate<Test>C0.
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
                write(f"hf{t}P2N128", s, f"fp{t}Control", "Arm H, pad 2, N = 128.", ncells="['128']")
                write(f"hf{t}C0N128", c0, f"fp{t}Control", "Arm C0, N = 128, the control of hf*P*N128 on the same binaries.", ncells="['128']")
        if pad == 0 and t in ("Shear", "Deformation"):
            write(f"hf{t}P0N128", s, f"fp{t}Control", "Arm H, pad 0, N = 128.", ncells="['128']")

# the translation with every written time kept (STATUS 11.57 item 3): the error by layer before the sphere reaches the outflow
c0 = setv(setv(base("fpTranslationControl"), "VELOCITY_EXTENSION", "none"), "PURGE_WRITE", "0")
write("hfTranslationWC0", c0, "fpTranslationControl", "Arm C0 with every written time kept.")
for pad in (0, 2, 4):
    s = setv(setv(c0, "SL_FAR_FIELD", "interfaceBandHarmonic"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad)
    write(f"hfTranslationWP{pad}", s, "fpTranslationControl", f"Arm H, pad {pad}, with every written time kept.")

# the solve with multigrid, and the gates of the template change that adds its token (STATUS 11.57, H3)
d = setv(setv(setv(setv(base("fpDeformationControl"), "VELOCITY_EXTENSION", "none"), "SL_FAR_FIELD", "interfaceBandHarmonic"), "SL_FAR_FIELD_BAND_LAYERS", 8), "SL_FAR_FIELD_HARMONIC_SOLVER", "GAMG")
write("hfDeformationP2Gamg", d, "fpDeformationControl", "Arm H, pad 2, the harmonic solve with GAMG.", ncells="['64']", fields=False)
write("hfDeformationP2GamgN128", d, "fpDeformationControl", "Arm H, pad 2, the harmonic solve with GAMG, N = 128.", ncells="['128']", fields=False)
for t_ in TESTS:
    write(f"hfGate{t_}C0", setv(base(f"fp{t_}Control"), "VELOCITY_EXTENSION", "none"), f"fp{t_}Control", "Gate of the template change: C0 at N = 32.", ncells="['32']", fields=False)


# ---- Lichtenberg (STATUS 11.57 item 4): one case for each study ----
def setnp(s, n):
    return re.sub(r"^np: .*$", f"np: {n}", s, flags=re.M)


def harm(s, pad, solver=None):
    s = setv(setv(s, "SL_FAR_FIELD", "interfaceBandHarmonic"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad)
    return setv(s, "SL_FAR_FIELD_HARMONIC_SOLVER", solver) if solver else s


for t_ in TESTS:
    c0 = setv(base(f"fp{t_}Control"), "VELOCITY_EXTENSION", "none")
    keep = t_ in ("Shear", "Deformation")
    for arm, s in [("C0", c0)] + [(f"P{p}", harm(c0, p)) for p in (0, 2, 4)]:
        write(f"hl{t_}{arm}N128", setnp(s, 16), f"fp{t_}Control", f"Lichtenberg: arm {arm}, N = 128, 16 ranks.", ncells="['128']", fields=keep)
    if keep:
        for arm, s in (("C0", c0), ("P2", harm(c0, 2))):
            write(f"hl{t_}{arm}N256", setnp(s, 48), f"fp{t_}Control", f"Lichtenberg: arm {arm}, N = 256, 48 ranks.", ncells="['256']", fields=True)
d0 = setv(base("fpDeformationControl"), "VELOCITY_EXTENSION", "none")
write("hlDeformationP2GamgN64", harm(d0, 2, "GAMG"), "fpDeformationControl", "Lichtenberg: arm H, pad 2, GAMG, N = 64, 8 ranks.", ncells="['64']", fields=True)
write("hlDeformationP2GamgN128", setnp(harm(d0, 2, "GAMG"), 16), "fpDeformationControl", "Lichtenberg: arm H, pad 2, GAMG, N = 128, 16 ranks.", ncells="['128']", fields=True)
write("hlDeformationP2N32R4", setnp(harm(d0, 2), 4), "fpDeformationControl", "Lichtenberg: arm H, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
write("hlDeformationP2N32R8", harm(d0, 2), "fpDeformationControl", "Lichtenberg: arm H, pad 2, N = 32 on 8 ranks (against R4).", ncells="['32']", fields=False)
write("hlDeformationP2N64R16", setnp(harm(d0, 2), 16), "fpDeformationControl", "Lichtenberg: arm H, pad 2, N = 64 on 16 ranks (ranks without band cells).", ncells="['64']", fields=False)
write("hlDeformationP2N64R8", harm(d0, 2), "fpDeformationControl", "Lichtenberg: arm H, pad 2, N = 64 on 8 ranks (against R16).", ncells="['64']", fields=False)
w0 = setv(base("veWide"), "VELOCITY_EXTENSION", "none")
for n, ranks in ((64, 16), (128, 32)):
    for arm, s in [("C0", w0)] + [(f"P{p}", harm(w0, p)) for p in (0, 2, 4)]:
        write(f"hlWide{arm}N{n}", setnp(s, ranks), "veWide", f"Lichtenberg: the turning frame in the wide box, arm {arm}, N = {n}, {ranks} ranks.", ncells=f"['{n}']", fields=True)


# ---- the continuation with the slope of the band (STATUS 11.57 item 5) ----
def lin(s, order, pad):
    return setv(setv(setv(s, "SL_FAR_FIELD", "interfaceBandLinear"), "SL_FAR_FIELD_BAND_LAYERS", 6 + pad), "SL_FAR_FIELD_ORDER", order)


for t_ in TESTS:
    c0 = setv(base(f"fp{t_}Control"), "VELOCITY_EXTENSION", "none")
    if t_ == "Translation": c0 = setv(c0, "PURGE_WRITE", "0")
    write(f"hnGate{t_}C0", setv(base(f"fp{t_}Control"), "VELOCITY_EXTENSION", "none"), f"fp{t_}Control", "Gate: C0 at N = 32 in the tree of the linear continuation.", ncells="['32']", fields=False)
    for order in (1, 2):
        for pad in (0, 2, 4):
            write(f"hn{t_}L{order}P{pad}", lin(c0, order, pad), f"fp{t_}Control", f"Arm L{order}, pad {pad}: psi outside a band of {6 + pad} layers continues the band with its slope, order {order}.")
        write(f"hn{t_}L{order}P2Np4", setnp(lin(c0, order, 2), 4), f"fp{t_}Control", f"Arm L{order}, pad 2, N = 32 on 4 ranks.", ncells="['32']", fields=False)
        if t_ in ("Shear", "Deformation"):
            write(f"hn{t_}L{order}P2N128", lin(c0, order, 2), f"fp{t_}Control", f"Arm L{order}, pad 2, N = 128, 8 ranks.", ncells="['128']", fields=True)
            write(f"hn{t_}L{order}P2N128R16", setnp(lin(c0, order, 2), 16), f"fp{t_}Control", f"Arm L{order}, pad 2, N = 128, 16 ranks.", ncells="['128']", fields=True)
for n, ranks in ((64, 16), (128, 32)):
    for order in (1, 2):
        write(f"hnWideL{order}P2N{n}", setnp(lin(w0, order, 2), ranks), "veWide", f"The turning frame in the wide box, arm L{order}, pad 2, N = {n}, {ranks} ranks.", ncells=f"['{n}']", fields=True)

# N = 128 with GAMG (STATUS 11.57 item 9): PCG needs about 300 iterations for each step at N = 128 and the runs do not end in the day
for t_ in ("Shear", "Deformation"):
    c0 = setv(base(f"fp{t_}Control"), "VELOCITY_EXTENSION", "none")
    for pad in (0, 2):
        if t_ == "Deformation" and pad == 2: continue      # hfDeformationP2GamgN128 is written above; it keeps its fields below
        write(f"hf{t_}P{pad}GamgN128", harm(c0, pad, "GAMG"), f"fp{t_}Control", f"Arm H, pad {pad}, GAMG, N = 128, 8 ranks.", ncells="['128']")
write("hfDeformationP2GamgN128", harm(setv(base("fpDeformationControl"), "VELOCITY_EXTENSION", "none"), 2, "GAMG"), "fpDeformationControl", "Arm H, pad 2, GAMG, N = 128, 8 ranks.", ncells="['128']")
