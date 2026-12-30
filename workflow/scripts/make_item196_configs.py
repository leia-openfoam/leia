#!/usr/bin/env python3
"""Writes the gate and discriminator configs of STATUS 11.50 (the code items of the pre-print revision, 2026-12-30).

gate196Kin       the deformation flow in the turning frame, N = 32, 8 ranks: the settings of rfWall. Identity gate of the
                 new log counters and of the hooks (default path) against the stored study rfWall.
gate196Amr       the same flow on a dynamic mesh, base 16, 2 levels, T = 0.6, 8 ranks: identity gate of the fit with
                 restricted and ghost data (default rows) between the old and the new binaries.
gate196TwoPhase  the droplet at rest on a dynamic mesh (mvStatAmrN60Bin, the study of the pre-print), 2 ms, 8 ranks: identity gate of the
                 two-phase solver; the new column pLaplacePureCells.
gate196Unit      the rendered case for leiaTestMeshTransfer -averages (item 2): as gate196Amr with blastAMR and the band interface.
avg196Trans      item 2: the translating droplet of mvTransAmrN60 to t = 0.02 s, 8 ranks, mesh transfer quadraticFit and
                 quadraticFitAverageRows.
acc196Rf         item 1: rfWall (N = 32, 64) with cubicLatticeWallTensorInteriorStartPointAcceleration, 8 ranks.
acc196Dt<k>      item 1: rigid rotation with omega(t) = cos(pi t/T), T = 2 pi, N = 32, exact values on the walls
                 (characteristicProfile), time steps 2 pi/(400 2^k), two arms of the wall treatment."""
import re, math
def body(name): s = open(f"config/slAmr/{name}.yaml").read(); return s[s.index("study_name:"):]
def setaxes(b, **axes):
    for k, v in axes.items():
        b = re.sub(rf"\n  {k}: .*", "", b).replace("axes_override:\n", f"axes_override:\n  {k}: ['{v}']\n")
    return b
def write(name, b, what, np=8):
    b = re.sub(r"study_name: .*", "study_name: " + name, b); b = re.sub(r"\nnp: .*", f"\nnp: {np}", b)
    open(f"config/slAmr/{name}.yaml", "w").write(f"# WRITTEN BY workflow/scripts/make_item196_configs.py. {what}\n# Read-outs and predictions: STATUS.md section 11.50.\n" + b)
write("gate196Kin", setaxes(body("rfWall"), N_CELLS="32"), "Identity gate, kinematic, static mesh.")
write("gate196Amr", setaxes(body("amrTurnedF128"), N_CELLS="16", END_TIME="0.6"), "Identity gate, kinematic, dynamic mesh.")
write("gate196TwoPhase", setaxes(body("mvStatAmrN60Bin"), END_TIME="0.002", WRITE_INTERVAL="0.001"), "Identity gate, two-phase solver, dynamic mesh.")
write("gate196Unit", setaxes(body("amrTurnedF128"), N_CELLS="16", END_TIME="0.6", DYNAMIC_MESH="blastAMR", SL_REFINEMENT_BAND="interface"),
      "The case of the unit test leiaTestMeshTransfer -averages (item 2): base 16, blastAMR, the band interface.")
write("avg196Trans", setaxes(body("mvTransAmrN60"), END_TIME="0.02", SL_MESH_TRANSFER="quadraticFit', 'quadraticFitAverageRows"),
      "Item 2, the effect of the rows of cell averages in the two-phase solver: the translating droplet of the pre-print on a dynamic mesh, two transfers.")
write("acc196Rf", setaxes(body("rfWall"), SL_RECONSTRUCTION="cubicLatticeWallTensorInteriorStartPointAcceleration"),
      "Item 1, the effect of the boundary-point acceleration on the deformation flow in the turning frame (rfWall, N = 32 and 64).")
rot = body("qvRotationN72")
for k in range(5):
    b = setaxes(rot, N_CELLS="32", DELTA_T=repr(2*math.pi/(400*2**k)), OSCILLATION="on", BC="characteristicProfile",
                SL_RECONSTRUCTION="cubicLatticeWallTensorInteriorStart', 'cubicLatticeWallTensorInteriorStartPointAcceleration", REPORT_WRITE_ONLY="true")
    write(f"acc196Dt{k}", b, f"Item 1, the acceleration of a boundary point: time step 2 pi / {400*2**k}.")
