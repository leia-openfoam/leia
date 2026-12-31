#!/usr/bin/env python3
"""Every coupled run of the sl-amr pre-print with ONE configuration (STATUS.md 11.55, order of the supervisor of 2026-12-31).

    make_one_configuration_configs.py            writes config/slAmr/p2*.yaml and prints the token audit
    make_one_configuration_configs.py --list     prints the study names, one line for each group

The one configuration: the settings of the one method since 2026-12-29 (STATUS 11.49 item 146, make_one_method_configs.py:
VE_TRACE_LOCATOR gradientLineStiffExact; on adapted meshes SL_REFINEMENT_BAND interfaceStencilAndWallsTravel and
SL_MESH_TRANSFER quadraticFitInteriorExtended), with the linear-solver tolerances P_RGH_TOLERANCE 1e-09 and U_TOLERANCE
1e-08 written out (the present values; the supervisor decided on 2026-12-31 that a tighter pressure tolerance is shown for
the droplet at rest only and is not a setting of the method, STATUS 11.55 item 5). 16 ranks in every run on an adapted
mesh, on the uniform meshes with N_f = 104 and for the bubble with N = 64; 8 ranks on the other static meshes (the bubble
with N = 32 and 48, the uniform droplet meshes with N_f = 60 and 80): the cores of the campaign are two sets of 16 and two
sets of 8.
The first form of this script wrote the studies p1* with P_RGH_TOLERANCE 1e-13; they are VOID (never results) and are
removed from the repository.
Every study is written from the config mv<run> of the pre-print (version 5, one method, one build) by the SAME rule, under
the new prefix p2, and its method tokens are compared with the table METHOD below: a run that differs in a token that is
not its declared variant stops this script. No config is reused by its name (STATUS 11.49 item 207: several om* files hold
an older configuration).
A VARIANT changes exactly the tokens of its entry in VARIANTS against the one configuration (sec:variants of the pre-print
and the diagnostic sentences of the text)."""
import re
import sys

N = (60, 80, 104)
TOL = {"P_RGH_TOLERANCE": "1e-09", "U_TOLERANCE": "1e-08"}
ONE = {"VE_TRACE_LOCATOR": "gradientLineStiffExact"}
ONE_AMR = {"SL_REFINEMENT_BAND": "interfaceStencilAndWallsTravel", "SL_MESH_TRANSFER": "quadraticFitInteriorExtended"}
# the method tokens of the one configuration that every droplet config must carry with these values
METHOD = {"ADVECTION": "semiLagrangian", "SL_SCHEME": "pointValue", "SL_RECONSTRUCTION": "cubicLatticeWallTensorInteriorStart",
          "SL_FOOT_INTEGRATOR": "taylorCellGradient", "SL_STENCIL": "point", "SL_STENCIL_BOUNDARY_FACES": "inflowOnly",
          "SL_LIMITER": "none", "SL_VALUE_BOUND": "none", "SL_CLIP": "false", "SL_SOURCE": "none", "SDPLS_SOURCE": "noSource",
          "SOURCE_SCHEME": "explicit", "PHASE_INDICATOR": "detrixheAslam", "SURFACE_TENSION_FORCE": "reconstructedCurvature",
          "FACE_CURVATURE_SOURCE": "registered", "MASS_FLUX": "rhoLENT", "MASS_FLUX_ALPHAF_SOURCE": "donorPlane",
          "MASS_FLUX_ALPHAF_TIME_LEVEL": "new", "MASS_FLUX_BOUND_RHO": "true", "MASS_FLUX_PROJECT": "false",
          "MOMENTUM_DDT_SCHEME": "backward", "RHO_DDT_SCHEME": "backward", "MOMENTUM_DIV_SCHEME": "upwind",
          "N_OUTER_CORRECTORS": "2", "PSI_OUTER_CORRECTORS": "yes", "CAPILLARY_FORCE_CENTRING": "endStep",
          "CAPILLARY_DT_COEFF": "0.010861", "PSI_FILTER": "none", "VISCOSITY_FACE_MODEL": "geo_lin",
          "CURVATURE_EXTENSION": "cellFootPointEvaluatedFace", "GEOMETRY_FIT": "cubicLatticeHessianConvex",
          "VELOCITY_EXTENSION": "movingClosestPointTrace", "VE_TRACE_LOCATOR": "gradientLineStiffExact", "VE_TRACE_LAYERS": "1000",
          "VE_TRACE_SAMPLER": "forceConjugate", "CURVATURE_TRACE": "tangentialFit", "VE_TRACE_PROJECTION": "fullVector",
          "PRESSURE_FACE_COEFFICIENT": "meanDensity", "ADDED_MASS_MOMENTUM": "true", "TIME_STEP_RULE": "smallestLimit",
          "P_RGH_TOLERANCE": "1e-09", "U_TOLERANCE": "1e-08"}
METHOD_AMR = {"DYNAMIC_MESH": "blastAMRgraded", "SL_REFINEMENT_BAND": "interfaceStencilAndWallsTravel",
              "SL_REFINEMENT_BAND_GUARD_LAYERS": "5", "SL_MESH_TRANSFER": "quadraticFitInteriorExtended", "AMR_ADAPT_INTERVAL": "1",
              "AMR_UNREFINE": "true", "AMR_BALANCE": "yes", "AMR_ALLOWABLE_IMBALANCE": "0.2", "REFINE_LEVELS": "2"}
# the bubble configs of the pre-print name fewer tokens (the others come from the parameter files); these must agree
METHOD_BUBBLE = {k: METHOD[k] for k in ("SL_RECONSTRUCTION", "SL_STENCIL_BOUNDARY_FACES", "SL_FOOT_INTEGRATOR", "GEOMETRY_FIT",
                                        "CURVATURE_EXTENSION", "FACE_CURVATURE_SOURCE", "SOURCE_SCHEME", "PRESSURE_FACE_COEFFICIENT",
                                        "VELOCITY_EXTENSION", "VE_TRACE_LOCATOR", "VE_TRACE_LAYERS", "VE_TRACE_SAMPLER",
                                        "VE_TRACE_PROJECTION", "ADDED_MASS_MOMENTUM", "CURVATURE_TRACE", "TIME_STEP_RULE",
                                        "N_OUTER_CORRECTORS", "PHASE_INDICATOR", "P_RGH_TOLERANCE", "U_TOLERANCE")}
VARIANTS = {"": {},
            "LU": {"MOMENTUM_DIV_SCHEME": "linearUpwind gradU"},                                  # linear-upwind scheme
            "NoFC": {"MOMENTUM_DDT_SCHEME": "backward; ddt(U) backward 0"},                        # without the flux correction
            "NoFCLU": {"MOMENTUM_DDT_SCHEME": "backward; ddt(U) backward 0", "MOMENTUM_DIV_SCHEME": "linearUpwind gradU"},
            "NoFCPhaseLU": {"MOMENTUM_DDT_SCHEME": "backward; ddt(U) backward 0", "MOMENTUM_DIV_SCHEME": "phaseLinearUpwind gradU alphaf"},
            "NoFit": {"CURVATURE_TRACE": "none", "VE_TRACE_SAMPLER": "cellPoint"},                 # without the fit along the interface
            "OldLevel": {"VELOCITY_EXTENSION": "closestPointTrace"},                               # extended velocity of the old time level
            "OldLevelHalfDt": {"VELOCITY_EXTENSION": "closestPointTrace", "TIME_STEP_CAPILLARY_FACTOR": "0.5", "TIME_STEP_COURANT": "0.25"},
            "Ascii": {"WRITE_FORMAT": "ascii"},
            "KeptBoundary": {"PSI_BOUNDARY": "zeroGradient"},
            # the tolerance study of the droplet at rest (prefix t2): NOT a setting of the method (STATUS 11.55 item 5)
            **{f"Tol1e-{k}": {"P_RGH_TOLERANCE": f"1e-{k}"} for k in ("09", "10", "11", "12", "13")}}                                      # no prescribed level set where the flow enters                                                   # start fields with 8 digits

# group -> [(run of the pre-print = name of mv<run>.yaml, variant, end time or None)]
G = {}
G["tables_rest"] = [(f"StatAmrN{n}Bin" if n != 80 else "StatAmrN80BinT100", "", None) for n in N] + [(f"StatUniN{n}Bin", "", None) for n in N]
G["tables_translating"] = [(f"Trans{m}N{n}", "", None) for m in ("Amr", "Uni") for n in N]
G["tables_oscillating"] = [(f"Osc10{m}N{n}", "", None) for m in ("Amr", "Uni") for n in N] + [(f"Osc05AmrN{n}", "", None) for n in N]
G["figure_rest"] = [("StatAmrN80Bin", "", None)]                                                 # to 0.2 s
G["bubble"] = [(f"BubbleAN{n}", "", None) for n in (32, 48, 64)]
G["variants_cases"] = [(r, v, None) for v in ("LU", "NoFC", "NoFCLU") for r in ("StatAmrN80BinT100", "TransAmrN80", "BubbleAN64")]
G["variants_decay"] = ([(f"Osc{a}AmrN{n}", "LU", None) for a in ("10", "05") for n in (80, 104)]
                       + [(f"Osc{a}AmrN{n}", "NoFC", None) for a in ("10", "05") for n in N]
                       + [(f"Osc10AmrN{n}", "NoFCLU", None) for n in (80, 104)] + [(f"Osc05AmrN{n}", "NoFCLU", None) for n in N]
                       + [(f"Osc05AmrN{n}", "NoFCPhaseLU", None) for n in N])
G["variants_decay_N136"] = ([(f"Osc{a}AmrN136", v, None) for a in ("10", "05") for v in ("", "NoFC")]
                            + [("Osc05AmrN136", "NoFCLU", None), ("Osc05AmrN136", "NoFCPhaseLU", None)])
# the comparison with Basilisk and interFlow reads uniform meshes with N_f = 80 (caption of tab:comparison); the pre-print
# had no uniform run of the 5 % oscillation: it is the 10 % config with the axes of the 5 % ellipsoid (mvOsc05AmrN80)
G["comparison"] = [("Osc05UniN80", "", None)]
BASES = {"Osc05UniN80": ("Osc10UniN80", {"DROPLET_AXIS_X": "1.05e-3", "DROPLET_AXIS_Y": "0.9759001e-3", "DROPLET_AXIS_Z": "0.9759001e-3"})}
G["text_diagnostics"] = ([("StatUniN80Bin", "NoFit", None), ("Osc10AmrN80", "NoFit", None), ("Osc05AmrN80", "NoFit", None),
                          ("StatAmrN80BinT100", "Ascii", None)]
                         + [(f"BubbleAN{n}", "OldLevel", None) for n in (32, 48, 64)] + [("BubbleAN48", "OldLevelHalfDt", None)])
def ranks(run):
    return 8 if re.search(r"BubbleAN(32|48)|UniN(60|80)", run) else 16


# the runs behind further sentences of sec:variants and sec:droplets (other meshes of the variants, the kept boundary values)
G["text_diagnostics_2"] = ([("TransAmrN60", "NoFC", None), ("TransAmrN104", "NoFC", None), ("BubbleAN32", "NoFC", None), ("BubbleAN48", "NoFC", None),
                            ("StatAmrN80Bin", "NoFC", None), ("TransAmrN60", "NoFCLU", None), ("TransAmrN104", "NoFCLU", None),
                            ("TransAmrN80", "NoFCPhaseLU", None), ("BubbleAN48", "NoFCLU", None), ("BubbleAN48", "NoFCPhaseLU", None),
                            ("TransAmrN80", "KeptBoundary", None)])
# the tolerance study of the droplet at rest, adapted mesh, binary start, to 0.2 s; N_f = 80 with 1e-09 is p2StatAmrN80Bin
G["tolerance_ladder"] = ([("StatAmrN60BinT200", f"Tol1e-{k}", None) for k in ("09", "10", "11", "12", "13")]
                         + [("StatAmrN80Bin", f"Tol1e-{k}", None) for k in ("10", "11", "12", "13")])
BASES["StatAmrN60BinT200"] = ("StatAmrN60Bin", {"END_TIME": "0.2"})
HEAD = """# THE ONE CONFIGURATION OF THE PRE-PRINT (order of the supervisor, 2026-12-31; STATUS 11.55, pre-registered there).
# mv{0} with the settings of the one method since 2026-12-29 and the tolerances 1e-09 (p_rgh) and 1e-08 (U) written out; {2} ranks{1}.
# Written by workflow/scripts/make_one_configuration_configs.py. Do not edit.
"""


def tokens(s):
    return {m.group(1): m.group(2) for m in re.finditer(r"^  ([A-Z0-9_]+): \['(.*)'\]\s*$", s, flags=re.M)}


def setk(s, key, val):
    s2, n = re.subn(rf"^(  {key}: ).*$", lambda m: m.group(1) + f"['{val}']", s, flags=re.M)
    return s2 if n else s.replace("axes_override:\n", f"axes_override:\n  {key}: ['{val}']\n", 1)


def write(run, variant):
    base, problem = BASES.get(run, (run, {}))
    s = "\n".join(l for l in open(f"config/slAmr/mv{base}.yaml").read().split("\n") if not l.lstrip().startswith("#"))
    for k, v in problem.items():
        s = setk(s, k, v)
    name = f"{'t2' if variant.startswith('Tol') else 'p2'}{run}{variant}"
    s = re.sub(r"^study_name: .*$", f"study_name: {name}", s, flags=re.M)
    s = re.sub(r"^np: .*$", f"np: {ranks(run)}", s, flags=re.M)
    s = re.sub(r"^solve_runtime: .*$", "solve_runtime: 2880", s, flags=re.M)
    amr = "blastAMRgraded" in s
    for k, v in {**ONE, **(ONE_AMR if amr else {}), **TOL}.items():
        s = setk(s, k, v)
    if "PHASE_INDICATOR" not in s:   # config/config.yaml sweeps two indicators
        s = setk(s, "PHASE_INDICATOR", "detrixheAslam")
    for k, v in VARIANTS[variant].items():
        s = setk(s, k, v)
    t = tokens(s)
    want = dict(METHOD_BUBBLE if "Bubble" in run else {**METHOD, **(METHOD_AMR if amr else {"DYNAMIC_MESH": "staticMesh"})})
    want.update(VARIANTS[variant])
    bad = {k: (t.get(k), v) for k, v in want.items() if t.get(k) != v}
    assert not bad, (name, bad)
    extra = sorted(k for k in t if k not in want)
    open(f"config/slAmr/{name}.yaml", "w").write(
        HEAD.format(run, ("; VARIANT " + variant + ": " + ", ".join(f"{k} {v}" for k, v in VARIANTS[variant].items())) if variant else "", ranks(run)) + s)
    return name, extra


if __name__ == "__main__":
    seen = {}
    for g, runs in G.items():
        names = []
        for run, variant, _ in runs:
            if (run, variant) not in seen:
                seen[(run, variant)] = write(run, variant)
            names.append(seen[(run, variant)][0])
        print(g + ": " + " ".join(names))
    if "--list" not in sys.argv:
        prob = sorted({k for _, e in seen.values() for k in e})
        print(f"{len(seen)} studies; every method token equals the table METHOD (or METHOD_BUBBLE) plus its variant.")
        print("tokens outside the method table (problem data and output):", " ".join(prob))
