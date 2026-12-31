#!/usr/bin/env python3
"""The kinematic and static studies of the pre-print with ONE configuration (STATUS 11.56, 2026-12-31).

    make_one_configuration_kinematic_configs.py      (writes config/slAmr/k1*.yaml from the studies that the tables used)

Order of the supervisor (2026-12-31): "We need to make sure all results are computed with the single best version of the
method." and, on the velocity extension in these tests: "we keep the extension code and method, but we do not use it here."

THE ONE CONFIGURATION of the kinematic solver: no velocity extension (VELOCITY_EXTENSION none, the default);
SL_SCHEME pointValue; SL_RECONSTRUCTION cubicLatticeWallTensorInteriorStart; SL_FOOT_INTEGRATOR taylorCellGradient;
PHASE_INDICATOR detrixheAslam; the quadratic initial level set; on an adapted mesh SL_REFINEMENT_BAND
interfaceStencilAndWallsTravel with 5 guard layers and SL_MESH_TRANSFER quadraticFitInteriorExtended.
The source studies (qv*, ppv4*, exactShearWallN256, wallTensorRotation*) used cubicLatticeWallTensorKeptInflow or
cubicLatticeWallTensor, and on adapted meshes the band interfaceStencilAndWalls and the transfer quadraticFit.

Two studies are ABLATIONS of the time-step table of the rotation and are not the method; they change the settings that
the table names and nothing else: k1RotationDtGauss (SL_FOOT_INTEGRATOR taylor) and k1RotationDtStandard
(SL_RECONSTRUCTION cubicLatticeQuadraticWeightedLeastSquares and SL_FOOT_INTEGRATOR taylor).

Every run uses the cores of one NUMA node of the FE host: 16 ranks for the shear and the deformation flow (N = 256
included), for the time-step study of the rotation and for the adapted meshes (the caption of the adapted tables states
16 processes), 12 ranks for the ladder of the rotation (a set of 12 cores that was free for an hour on 2026-12-31),
1 and 4 for the exact translation, 1 for the static tests.

ON HOLD since 2026-12-31 (decision of the supervisor: the pre-print shows the results of the method only, no discarded
variants): k1RotationDtGauss, k1RotationDtStandard, k1AmrTranslationNoCoarsening, k1AmrDeformationNoCoarsening. Their
configs are written; they run only if the main session confirms that the variant rows stay. The predictions are in STATUS.md 11.56, written before the first run."""
import yaml

ONE = {"SL_SCHEME": "pointValue", "SL_RECONSTRUCTION": "cubicLatticeWallTensorInteriorStart",
       "SL_FOOT_INTEGRATOR": "taylorCellGradient", "PHASE_INDICATOR": "detrixheAslam"}
ADAPTED = {"SL_REFINEMENT_BAND": "interfaceStencilAndWallsTravel", "SL_REFINEMENT_BAND_GUARD_LAYERS": "5",
           "SL_MESH_TRANSFER": "quadraticFitInteriorExtended"}
# name: (source study, ranks or None = as the source, changes of axes beyond the one configuration, keep_fields or None, runtime minutes)
STUDIES = {
    "k1TranslationExactSerial": ("qvTranslationExactSerial", None, {}, None, 120),
    "k1TranslationExactNp4": ("qvTranslationExactNp4", None, {}, None, 120),
    "k1CurvatureSphere": ("ppv4CurvatureSphere", None, {}, None, 240),
    "k1CurvatureEllipsoid": ("ppv4CurvatureEllipsoid", None, {}, None, 240),
    "k1Shear": ("qvShear", 16, {}, "all", 600),
    "k1Deformation": ("qvDeformation", 16, {}, "all", 600),
    "k1RotationN72": ("qvRotationN72", 12, {}, None, 600),
    "k1RotationN102": ("qvRotationN102", 12, {}, None, 600),
    "k1RotationN144": ("qvRotationN144", 12, {}, None, 900),
    "k1RotationDt": ("wallTensorRotationCellGradDt3D", 16, {}, None, 900),
    "k1AmrTranslationUniform": ("qvAmrTranslationUniform", 16, {}, None, 600),
    "k1AmrTranslation": ("qvAmrTranslation", 16, ADAPTED, None, 600),
    "k1AmrTranslationNoCoarsening": ("qvAmrTranslationNoCoarsening", 16, ADAPTED, None, 600),
    "k1AmrDeformation": ("qvAmrDeformationB16B32", 16, ADAPTED, None, 900),
    "k1AmrDeformationNoCoarsening": ("qvAmrDeformationNoCoarseningB16B32", 16, ADAPTED, None, 900),
    "k1ShearN256": ("exactShearWallN256", 16, {}, None, 2880),
    "k1DeformationN256": ("qvDeformationN256", 16, {}, None, 2880),
    "k1RotationDtGauss": ("wallTensorRotationDt3D", 12, {"SL_FOOT_INTEGRATOR": "taylor"}, None, 900),
    "k1RotationDtStandard": ("quadSphereRotationUniformDt3D", 12,
                             {"SL_RECONSTRUCTION": "cubicLatticeQuadraticWeightedLeastSquares", "SL_FOOT_INTEGRATOR": "taylor"}, None, 900),
}
HEAD = """# WRITTEN BY workflow/scripts/make_one_configuration_kinematic_configs.py from {src}.yaml.
# The kinematic and static results of the pre-print with ONE configuration (STATUS.md 11.56; predictions there, written
# before the first run). {what}
"""


def one(v):
    return v[0] if isinstance(v, list) else v


if __name__ == "__main__":
    for name, (src, ranks, extra, keep, runtime) in STUDIES.items():
        c = yaml.safe_load(open(f"config/slAmr/{src}.yaml"))
        ax = c["axes_override"]
        changed = []
        for k, v in {**ONE, **extra}.items():
            old = ax.get(k)
            if old is None and k not in extra and k != "SL_RECONSTRUCTION":
                continue          # the case default holds
            if [str(x) for x in (old if isinstance(old, list) else [old])] != [v]:
                changed.append(f"{k} {one(old)} -> {v}")
            ax[k] = [v]
        assert "VELOCITY_EXTENSION" not in ax, src
        c["study_name"] = name
        if ranks is not None and c.get("mode") == "parallel":
            if c.get("np") != ranks:
                changed.append(f"np {c.get('np')} -> {ranks}")
            c["np"] = ranks
        if keep:
            c["keep_fields"] = keep
        c["solve_runtime"] = runtime
        if name in ("k1RotationDtGauss", "k1RotationDtStandard"):
            what = ("A VARIANT ON PURPOSE for the time-step table of the rotation, NOT the method: only "
                    + " and ".join(f"{k} {v}" for k, v in extra.items()) + " differ"
                    + ("s" if len(extra) == 1 else "") + " from the one configuration. Against the source study: "
                    + ("; ".join(changed) if changed else "no token changes") + ".")
        else:
            what = "The one configuration. Against the source study: " + ("; ".join(changed) if changed else "no token changes") + "."
        body = yaml.safe_dump(c, sort_keys=False, default_flow_style=None, width=1000)
        open(f"config/slAmr/{name}.yaml", "w").write(HEAD.format(src=src, what=what) + body)
        print(f"{name:32s} <- {src:36s} {'; '.join(changed)}")
