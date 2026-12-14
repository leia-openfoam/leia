#!/usr/bin/env python3
"""Write every study config of the pre-print verification (version 3, 2026-12-15) from ONE
method definition.

    python3 workflow/scripts/make_sl_amr_v3_configs.py [--check]

The supervisor, 2026-12-15: "make sure we are everywhere using quadratic level set function
and our best curvature model. we need to have the same setup of the method for all
verification cases, and not method parameters adjusted for a study."

THE METHOD (one dictionary, METHOD_SL below, used by every study of the pre-print):
  * the quadratic level set (PROFILE quadraticSphere, or quadraticEllipsoid for the
    ellipsoids), never the signed distance;
  * the unit-cube fit with the tensor wall treatment, whose inflow rule keeps the boundary
    value where the case gives no datum (cubicLatticeWallTensorKeptInflow; on a patch that
    fixes the value it is the class cubicLatticeWallTensor), the boundary faces as data at
    inflow only, the foot taylorCellGradient, no limiter, no bound, no clipping, the phase
    indicator of Detrixhe and Aslam, CFL 0.3 (the global default of cases/default.parameter);
  * on an adapted mesh: blastAMRgraded, two levels, the band interfaceStencilAndWalls with
    5 guard layers, the quadratic-fit transfer, adaptation in every step, coarsening on,
    load balancing on (imbalance 0.2);
  * in the coupled solver: the curvature CURVATURE (set below after the decision runs
    qvDrop*, both arms written while it is open) delivered through the registered face field.

PROBLEM DATA (case, resolution, end time, velocity, boundary data of psi, the time step of a
time-step study) varies per study. A comparison arm (no coarsening, one level, a uniform
mesh, a second curvature model in the decision runs) changes exactly one named token and says
so in its study name. --check verifies that the method tokens of every written config equal
METHOD_SL except the named arm tokens, and exits non-zero otherwise.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "config", "slAmr")

# The level-set method, shared by EVERY study.
METHOD_SL = {
    "ADVECTION": "semiLagrangian",
    "SL_SCHEME": "pointValue",
    "SL_RECONSTRUCTION": "cubicLatticeWallTensorKeptInflow",
    "SL_FOOT_INTEGRATOR": "taylorCellGradient",
    "SL_STENCIL": "point",
    "SL_STENCIL_BOUNDARY_FACES": "inflowOnly",
    "SL_LIMITER": "none",
    "SL_VALUE_BOUND": "none",
    "SL_CLIP": "false",
    "SL_SOURCE": "none",
    "SDPLS_SOURCE": "noSource",
    "SOURCE_SCHEME": "explicit",
    "PHASE_INDICATOR": "detrixheAslam",
}
# The kinematic solver only (the coupled solver has its own trace velocity and time step).
METHOD_KIN = {
    "SL_TRACE_VELOCITY": "projectedFlux",
    "FLUX_PROJECTION": "none",
    "CFL": "0.3",
}
METHOD_AMR = {
    "DYNAMIC_MESH": "blastAMRgraded",
    "SL_REFINEMENT_BAND": "interfaceStencilAndWalls",
    "SL_REFINEMENT_BAND_GUARD_LAYERS": "5",
    "SL_MESH_TRANSFER": "quadraticFit",
    "AMR_ADAPT_INTERVAL": "1",
    "AMR_UNREFINE": "true",
    "AMR_BALANCE": "yes",
    "AMR_ALLOWABLE_IMBALANCE": "0.2",
}
METHOD_STATIC = {"DYNAMIC_MESH": "staticMesh", "SL_MESH_TRANSFER": "none"}
# The coupled solver (the configuration of the droplet runs since 2026-12-12, dropDec*).
METHOD_NS = {
    "SURFACE_TENSION_FORCE": "reconstructedCurvature",
    "FACE_CURVATURE_SOURCE": "registered",
    "MASS_FLUX": "rhoLENT",
    "MASS_FLUX_ALPHAF_SOURCE": "donorPlane",
    "MASS_FLUX_ALPHAF_TIME_LEVEL": "new",
    "MASS_FLUX_BOUND_RHO": "true",
    "MASS_FLUX_PROJECT": "false",
    "MOMENTUM_DDT_SCHEME": "backward",
    "RHO_DDT_SCHEME": "backward",
    "MOMENTUM_DIV_SCHEME": "upwind",
    "N_OUTER_CORRECTORS": "3",
    "PSI_OUTER_CORRECTORS": "yes",
    "CAPILLARY_FORCE_CENTRING": "endStep",
    "CAPILLARY_DT_COEFF": "0.010861",
    "PSI_FILTER": "none",
}
# The two foot-point curvature models of the decision runs; CURVATURE is the adopted one.
CURVATURE_ARMS = {"Cell": "cellFootPointEvaluatedFace", "Face": "footPointEvaluatedFace"}
CURVATURE = "cellFootPointEvaluatedFace"   # PROVISIONAL until the decision runs qvDrop*N80* (D4)

# Tokens that an arm may change (and then names in its study name).
ARM_TOKENS = {"AMR_UNREFINE", "AMR_MAX_LEVEL", "REFINE_LEVELS", "DYNAMIC_MESH",
              "SL_MESH_TRANSFER", "CURVATURE_EXTENSION"}

COMMON_HEADER = """# ============================================================================
# PRE-PRINT VERIFICATION, version 3 (2026-12-15). WRITTEN BY
# workflow/scripts/make_sl_amr_v3_configs.py -- edit the script, not this file.
# Supervisor, 2026-12-15: the quadratic level set and the best curvature model everywhere,
# the same method setup for every verification case, no method parameter set per study.
# The method tokens below are METHOD_SL (+ METHOD_KIN, METHOD_AMR or METHOD_STATIC, or
# METHOD_NS) of the script; only problem data and the named arm tokens differ per study.
"""


def yaml_list(v):
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(f"'{x}'" for x in v) + "]"
    return f"['{v}']"


def write(name, case, solver, np_, mode, axes, header, keep="last", runtime=600,
          setfields="-alphaName alpha"):
    lines = [COMMON_HEADER.rstrip("\n")]
    for h in header.strip("\n").splitlines():
        lines.append("# " + h if h else "#")
    lines.append("# " + "=" * 76)
    lines += [f"study_name: {name}", f"case: {case}", "mesh: hex", f"mode: {mode}",
              f"np: {np_}", f"solver: {solver}", "theme: sl-amr",
              f"solve_runtime: {runtime}", f'setfields_args: "{setfields}"',
              "axes_override:"]
    for k, v in axes.items():
        lines.append(f"  {k}: {yaml_list(v)}")
    lines += ["collapse_other_axes: true", "export_slides: false",
              f"keep_fields: {keep}", "studies_dir: studies/slAmr", ""]
    path = os.path.join(OUT, name + ".yaml")
    with open(path, "w") as fh:
        fh.write("\n".join(lines))
    return path, axes


def kin(extra_method, problem):
    axes = dict(METHOD_SL)
    axes.update(METHOD_KIN)
    axes.update(extra_method)
    axes.update(problem)
    return axes


def ns(curv, problem, adapted=True):
    axes = dict(METHOD_SL)
    axes.update(METHOD_NS)
    axes["CURVATURE_EXTENSION"] = curv
    if adapted:
        axes.update({k: v for k, v in METHOD_AMR.items()})
        axes["REFINE_LEVELS"] = "2"
    else:
        axes["DYNAMIC_MESH"] = "staticMesh"
    axes.update(problem)
    return axes


DROP_PROBLEM = {
    "stationaryDroplet3D": ("Stat", {"PROFILE": "quadraticSphere", "DOMAIN_LENGTH": "0.006",
                                     "END_TIME": "0.025", "WRITE_INTERVAL": "0.0025"}),
    "oscillatingDroplet3D": ("Osc", {"PROFILE": "quadraticEllipsoid", "DOMAIN_LENGTH": "0.006",
                                     "END_TIME": "0.025", "WRITE_INTERVAL": "0.0025"}),
    "translatingDroplet3D": ("Trans", {"PROFILE": "quadraticSphere", "DROPLET_OFFSET_X": "-1.5e-3",
                                       "DOMAIN_LENGTH": "0.006", "END_TIME": "0.02",
                                       "WRITE_INTERVAL": "0.002", "TRANSLATION_SPEED": "0.05"}),
}

DECISION_HEADER = """THE CURVATURE DECISION RUNS (supervisor 2026-12-15: "start the token change and the six runs").
Question: with the quadratic level set, which foot-point curvature model is the method's
curvature? Arms: Cell = cellFootPointEvaluatedFace (the fit curvature at the foot point of
each support cell, then interpolated to the faces), Face = footPointEvaluatedFace (per
face). Both deliver the face field kappaStableFootFace (FACE_CURVATURE_SOURCE registered).
Reference: the signed-distance runs dropDec*AmrWall (cellCentreInverse, same mesh, same
solver settings, 16 ranks, FE host, 2026-12-12/14).
PRE-REGISTERED READ-OUT (2026-12-15, before the run), every gated metric at T:
  D1  all six runs complete.
  D2  translating droplet: the curvature error at T is at most 3 times its t = 0 value in at
      least one arm (signed distance: 19.7 / 20.2 times). FALSIFIED above 10 times in both.
  D3  stationary and oscillating droplet: shape, volume, pressure-jump and curvature errors,
      the period and the damping within 1.5 times of the signed-distance runs.
  D4  the adopted model is the arm that passes D2 and D3 with the smaller translating
      curvature error at T; if neither passes D2, the arm with the smaller growth, and the
      supervisor decides."""


def main(check=False):
    written = []
    # ---------------------------------------------------------------- decision runs
    for case, (tag, prob) in DROP_PROBLEM.items():
        for arm, curv in CURVATURE_ARMS.items():
            p = dict(prob, N_CELLS="80")
            written.append(write(f"qvDrop{tag}N80{arm}", case,
                                 "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16, "parallel",
                                 ns(curv, p), DECISION_HEADER,
                                 setfields="-alphaName alpha.water"))
    # ---------------------------------------------------------------- droplet ladders
    if CURVATURE is not None:
        for case, (tag, prob) in DROP_PROBLEM.items():
            for n, adapted in (("60", True), ("104", True), ("60", False), ("80", False)):
                mesh = "Amr" if adapted else "Uni"
                p = dict(prob, N_CELLS=n)
                np_ = 32 if (tag == "Trans" and n == "104" and adapted) else 16
                written.append(write(
                    f"qvDrop{tag}{mesh}N{n}", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam",
                    np_, "parallel", ns(CURVATURE, p, adapted=adapted),
                    f"""The droplet ladder of the method (curvature {CURVATURE}, adopted by the decision runs
qvDrop*N80*). Rungs N = 60, 80, 104 on the adapted mesh (N = 80: qvDrop{tag}N80<arm>), the
uniform mesh at N = 60 and 80 (DYNAMIC_MESH staticMesh is the arm token).
PREDICTION: adapted / uniform within 1 % in every gated metric at N = 60 and 80; observed
order of the shape error and of the curvature error over the adapted ladder at least 1.5.""",
                    setfields="-alphaName alpha.water", runtime=900))
            p = dict(prob, N_CELLS="60")
            axes = ns(CURVATURE, p)
            axes["AMR_BALANCE"] = "no"
            written.append(write(
                f"qvDrop{tag}AmrN60NoBalance", case, "leiaSemiLagrangianLevelSetTwoPhaseFoam", 16,
                "parallel", axes,
                """Control arm of qvDrop*AmrN60: AMR_BALANCE no (no redistribution of the cells).
PREDICTION: every gated metric within 1e-4 relative of the balanced run; the balanced run is
not slower.""", setfields="-alphaName alpha.water", runtime=900))
    # ---------------------------------------------------------------- kinematic
    written.append(write(
        "qvTranslationExactSerial", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 1, "serial",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "N_CELLS": ["32", "64"],
                            "END_TIME": "1.6", "OSCILLATION": "off",
                            "END_REFERENCE": "translate", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        """The sphere leaves through the outflow wall (exactness of the transport of a quadratic).
PREDICTION: E_L1 and E_L2 of psi below 1e-8 at N = 32 and 64 (CFL 0.5 before: 2.4e-10 to
8.5e-10); serial and 4 ranks equal to 1e-12."""))
    written.append(write(
        "qvTranslationExactNp4", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 4, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "N_CELLS": ["32", "64"],
                            "END_TIME": "1.6", "OSCILLATION": "off",
                            "END_REFERENCE": "translate", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        "The 4-rank twin of qvTranslationExactSerial (same prediction)."))
    # rotation: the step law of CFL 0.3 as a fixed step (dt = 2 pi / n, one revolution)
    for n, steps in ((72, 1500), (102, 2125), (144, 3000)):
        written.append(write(
            f"qvRotationN{n}", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
            kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                                "DELTA_T": repr(6.283185307179586 / steps), "N_CELLS": str(n),
                                "END_TIME": "6.283185307179586", "OSCILLATION": "off",
                                "END_REFERENCE": "none", "PROFILE": "quadraticSphere",
                                "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
            f"""Rigid rotation along the walls, one revolution, N = {n}, dt = 2 pi/{steps} (the CFL 0.3 of
the method as a fixed step; the earlier ladder ran at 0.5). PREDICTION: observed order of
E_L1 and E_L2 of psi over the ladder N = 72, 102, 144 at least 1.8 (before: 2.00)."""))
    # rotation: time-step study at N = 128 (the step is the axis of the study)
    written.append(write(
        "qvRotationDt", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                            "DELTA_T": ["0.003926990816987241", "0.001963495408493621",
                                        "0.0009817477042468104"],
                            "N_CELLS": "128", "END_TIME": "6.283185307179586",
                            "OSCILLATION": "off", "END_REFERENCE": "none",
                            "PROFILE": "quadraticSphere", "PURGE_WRITE": "2",
                            "REPORT_WRITE_ONLY": "false"}),
        """Time-step study at N = 128 (DELTA_T is the axis). PREDICTION: order in dt of E_L1 at least
1.8 (before: 2.0)."""))
    written.append(write(
        "qvRotationDtIdentity", "3DsphereRotation", "leiaSemiLagrangeLevelSetFoam", 48, "parallel",
        kin(METHOD_STATIC, {"BC": "rigidMotionProfile", "ADJUST_TIME_STEP": "no",
                            "DELTA_T": "0.003926990816987241", "N_CELLS": "128",
                            "END_TIME": "6.283185307179586", "OSCILLATION": "off",
                            "END_REFERENCE": "none", "PROFILE": "quadraticSphere",
                            "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "false"}),
        """Identity check of the time-step study: the coarsest step of wallTensorRotationCellGradDt3D
(cubicLatticeWallTensor, 48 ranks, 2026-11-30) with the class of the method. The rotation
fixes psi on every inflow face (rigidMotionProfile), where cubicLatticeWallTensorKeptInflow
runs the code of cubicLatticeWallTensor. PREDICTION: psiError.csv equal in every L1 and L2
column; then the pre-print takes the three steps of wallTensorRotationCellGradDt3D."""))
    for flow, case in (("Shear", "3Dshear"), ("Deformation", "3Ddeformation")):
        bc = {"BC": "characteristicProfile"} if flow == "Shear" else {}
        written.append(write(
            f"qv{flow}", case, "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
            kin(METHOD_STATIC, dict(bc, N_CELLS=["32", "64", "128"], END_TIME="3.0",
                                    PROFILE="quadraticSphere", END_REFERENCE="characteristic",
                                    SL_RESCALE_EVENTS="0", PURGE_WRITE="2",
                                    REPORT_WRITE_ONLY="true")),
            f"""The {flow.lower()} flow, reversed at T/2, uniform mesh. PREDICTION: {'bit-identical to exactShearWall3D (quadraticSphere arm): the shear case fixes psi on every inflow face, so the kept-inflow rule never acts' if flow == 'Shear' else 'shape and volume error at T within 10 % of paperDeformationUnitCube3D (the velocity vanishes on the walls, so the wall treatment changes the far field only)'}."""))
    written.append(write(
        "qvDeformationN256", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", 96, "parallel",
        kin(METHOD_STATIC, dict(N_CELLS="256", END_TIME="3.0", PROFILE="quadraticSphere",
                                END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0",
                                PURGE_WRITE="2", REPORT_WRITE_ONLY="true")),
        "The rung N = 256 of qvDeformation (same prediction).", runtime=900))
    # AMR translation with oscillating velocity
    amr = dict(METHOD_AMR, AMR_MAX_LEVEL="2")
    written.append(write(
        "qvAmrTranslation", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 16, "parallel",
        kin(amr, {"BC": "characteristicProfile", "N_CELLS": ["16", "32"], "END_TIME": "1.9",
                  "OSCILLATION": "on", "END_REFERENCE": "characteristic",
                  "PROFILE": "quadraticSphere", "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "true"}),
        """Refinement and coarsening without strain: the sphere translates back and forth, two
levels on base N = 16 and 32 (finest 64 and 128). PREDICTION: e_psi^max below 1e-4 and the
shape error at T below 1e-4 at both resolutions (before, cubicLatticeWallTensor with the same
band: 8.5e-6 / 3.3e-5 at 64, 2.3e-6 / 1.1e-5 at 128).""", keep="processors"))
    written.append(write(
        "qvAmrTranslationNoCoarsening", "3Dtranslation", "leiaSemiLagrangeLevelSetFoam", 16,
        "parallel",
        kin(dict(amr, AMR_UNREFINE="false"),
            {"BC": "characteristicProfile", "N_CELLS": ["16", "32"], "END_TIME": "1.9",
             "OSCILLATION": "on", "END_REFERENCE": "characteristic",
             "PROFILE": "quadraticSphere", "PURGE_WRITE": "2", "REPORT_WRITE_ONLY": "true"}),
        "Control arm of qvAmrTranslation: AMR_UNREFINE false (no coarsening).", keep="processors"))
    # AMR deformation
    for base, np_ in ((["16", "32"], 16), (["64"], 48)):
        tag = "B" + "B".join(base)
        written.append(write(
            f"qvAmrDeformation{tag}", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", np_,
            "parallel",
            kin(amr, dict(N_CELLS=base, END_TIME="3.0", PROFILE="quadraticSphere",
                          END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0",
                          PURGE_WRITE="2", REPORT_WRITE_ONLY="true")),
            """The deformation flow on adapted meshes, two levels (finest = 4 x base). PREDICTION:
shape error at T within 1.3 times the uniform mesh of the same finest size (qvDeformation,
qvDeformationN256) at every rung (before, interval 3 and the band without the wall zone:
1.02, 1.11, 1.77).""", keep="processors", runtime=900))
    written.append(write(
        "qvAmrDeformationNoCoarseningB16B32", "3Ddeformation", "leiaSemiLagrangeLevelSetFoam", 16,
        "parallel",
        kin(dict(amr, AMR_UNREFINE="false"),
            dict(N_CELLS=["16", "32"], END_TIME="3.0", PROFILE="quadraticSphere",
                 END_REFERENCE="characteristic", SL_RESCALE_EVENTS="0", PURGE_WRITE="2",
                 REPORT_WRITE_ONLY="true")),
        "Control arm of qvAmrDeformation: AMR_UNREFINE false (no coarsening).", keep="processors"))
    # static curvature and volume fraction
    for shape, case, prob in (
            ("Sphere", "3Ddeformation", {"PROFILE": "quadraticSphere"}),
            ("Ellipsoid", "ellipsoidDroplet3D", {"PROFILE": "quadraticEllipsoid",
                                                 "PSI_SURFACE": "signedDistanceEllipsoid"})):
        ax = dict(METHOD_SL)
        ax.update(prob)
        ax.update({"N_CELLS": ["32", "50", "80", "128"], "DIV": "linear", "PURGE_WRITE": "2"})
        written.append(write(
            f"qvCurvature{shape}", case, "leiaTestMeanCurvature", 1, "serial", ax,
            f"""Static {shape.lower()}: the curvature of the method (rows solverCellFootEvalFace and
solverFootEvalFace of leiaTestFaceCurvature.csv) and the volume fraction (leiaSetFields.csv).
PREDICTION: curvature L1 and L2 below 1e-6 relative at every N (a quadric is reproduced);
volume fraction second order."""))
    if check:
        bad = 0
        for path, axes in written:
            for k, v in METHOD_SL.items():
                if axes.get(k) != v and k not in ARM_TOKENS:
                    print(f"{os.path.basename(path)}: {k} = {axes.get(k)} != {v}")
                    bad += 1
        print(f"{len(written)} configs, {bad} deviations from METHOD_SL")
        return 1 if bad else 0
    for path, _ in written:
        print(os.path.relpath(path, REPO))
    return 0


if __name__ == "__main__":
    sys.exit(main(check="--check" in sys.argv))
