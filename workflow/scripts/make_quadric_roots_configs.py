#!/usr/bin/env python3
"""Writes config/slAmr/qr*.yaml (STATUS 11.49 item 180): the kinematic ladder with the two phase indicators
detrixheAslam (default) and quadricRoots in one study, so that both arms have one tree and one set of binaries.
Every other setting is the setting of the base study. The level-set function is the quadratic one in every study."""
import re
def write(name, base, what, cells=None, recon=None):
    s = open(f"config/slAmr/{base}.yaml").read(); b = s[s.index("study_name:"):]
    b = re.sub(r"study_name: .*", "study_name: " + name, b)
    assert "PHASE_INDICATOR: ['detrixheAslam']" in b and "PROFILE: ['quadraticSphere']" in b, base
    b = b.replace("PHASE_INDICATOR: ['detrixheAslam']", "PHASE_INDICATOR: ['detrixheAslam', 'quadricRoots']")
    if cells: b = re.sub(r"N_CELLS: .*", "N_CELLS: [" + ", ".join(f"'{n}'" for n in cells) + "]", b)
    if recon: b = re.sub(r"SL_RECONSTRUCTION: .*", f"SL_RECONSTRUCTION: ['{recon}']", b)
    open(f"config/slAmr/{name}.yaml", "w").write(f"# WRITTEN BY workflow/scripts/make_quadric_roots_configs.py from {base}.yaml. {what}\n"
        "# Two arms: PHASE_INDICATOR detrixheAslam | quadricRoots. Predictions, controls and what falsifies them: STATUS.md 11.49 item 180.\n" + b)
write("qrTurned", "rfWall", "Deformation flow in the turning frame, exact inflow values. Also the smoke run of the class on 16 ranks.")
write("qrTurnedN128", "rfWallN128", "As qrTurned.")
write("qrDeformation", "rfNull", "Deformation flow.", cells=(32, 64, 128))
write("qrShear", "cflShearNull", "Shear flow.", cells=(32, 64, 128))
for n in (72, 102, 144):
    write(f"qrRotationN{n}", f"qvRotationN{n}", "Rotation of the sphere near the walls; the reconstruction of the present method.", recon="cubicLatticeWallTensorInteriorStart")
