#!/usr/bin/env python3
"""Writes config/slAmr/amrTurnedF*.yaml (STATUS 11.49 item 188): the deformation flow in the turning frame on a dynamic
mesh (blastAMR), to drive the resolution of the sheet. F<n> = the finest cell is 1/n. Every setting is the one of
rfWall.yaml (the present method, exact inflow values); the mesh settings are the defaults of the one method
(band interfaceStencilAndWallsTravel, guard 5, transfer quadraticFitInteriorExtended), pinned here."""
import re
s = open("config/slAmr/rfWall.yaml").read(); body = s[s.index("study_name:"):]
def write(name, base, levels, np, what, interval="1", band="interfaceStencilAndWallsTravel"):
    b = re.sub(r"study_name: .*", "study_name: " + name, body); b = re.sub(r"\nnp: .*", f"\nnp: {np}", b)
    b = re.sub(r"N_CELLS: .*", f"N_CELLS: ['{base}']", b)
    for k, v in (("DYNAMIC_MESH", "blastAMRgraded"), ("SL_MESH_TRANSFER", "quadraticFitInteriorExtended"), ("AMR_MAX_LEVEL", levels),
                 ("SL_REFINEMENT_BAND", band), ("SL_REFINEMENT_BAND_GUARD_LAYERS", "5"), ("AMR_ADAPT_INTERVAL", interval)):
        b = re.sub(rf"\n  {k}: .*", "", b).replace("axes_override:\n", f"axes_override:\n  {k}: ['{v}']\n")
    b = re.sub(r"keep_fields: .*", "keep_fields: processors", b)
    open(f"config/slAmr/{name}.yaml", "w").write(f"# WRITTEN BY workflow/scripts/make_amr_turned_configs.py from rfWall.yaml. {what}\n"
        f"# Base mesh {base}^3, {levels} levels: the finest cell is 1/{base*2**levels}. Predictions, controls and what falsifies them: STATUS.md 11.49 item 188.\n" + b)
write("amrTurnedF128", 32, 2, 16, "Smoke run and control against the uniform mesh N = 128 (rfWallN128).")
write("amrTurnedF256", 64, 2, 16, "Control against the uniform mesh N = 256 (rfWallN256).")
write("amrTurnedF512", 128, 2, 48, "The finest cell 1/512.")
# The cost of the mesh changes (STATUS 11.49 item 204): the same run with an adaptation in every third step
write("amrTurnedF128I3", 32, 2, 16, "As amrTurnedF128 with AMR_ADAPT_INTERVAL 3 (floor(1/CFL)): the band holds one layer of travel for 3 steps at CFL 0.3.", interval="3")
# amrTurnedF128I3 was a LAUNCH FAILURE: the band interfaceStencilAndWallsTravel needs refineInterval 1 (STATUS 11.49 item 205).
# The same test with the band without the travel rule, which takes ceil(refineInterval maxCo) = 1 layer of travel for 3 steps:
write("amrTurnedF128W3", 32, 2, 16, "As amrTurnedF128 with the band interfaceStencilAndWalls and AMR_ADAPT_INTERVAL 3.", interval="3", band="interfaceStencilAndWalls")
