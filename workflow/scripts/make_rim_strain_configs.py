#!/usr/bin/env python3
"""Writes config/slAmr/rimStrain{None,Ext}N*.yaml (STATUS 11.49 item 97)."""
import re
HEAD = '# ============================================================================\n# THE STRAIN TEST OF THE VELOCITY EXTENSION AT A SHARP RIM (2026-12-27, STATUS 11.49 item 97; supervisor: "yes, build the\n# grad(psi)-tracing locator and run both tests, but using our own implementation"). WRITTEN BY\n# workflow/scripts/make_rim_strain_configs.py -- edit the script, not this file.\n# Case cases/oscillatingStrain3D with the STEADY strain u = A0 (2x, -y, -z), A0 = -1 1/s, from t = 0 to 0.4 s: the sphere\n# R = 1/6 becomes an oblate ellipsoid with the half axes R exp(-0.8) and R exp(0.4) (ratio 3.32, radius of the rim\n# 0.135 R: 1.4, 1.8, 2.3 and 3.1 cells at N = 60, 80, 104, 136). Quadratic psi. One way, no force.\n# EXACT: the interface is that ellipsoid for every arm, because every arm moves it with the same velocity.\n# An extension that is constant along the lines of grad(psi) keeps |grad psi| = 1 on the interface.\n# ARMS: no extension; closestPointTrace with interfaceCellQuadric (the present setup), interfaceCellQuadricFocal, gradientLine.\n# The layers are 1000 (no width) in every arm. The sampler is cellPoint: it is exact for this linear velocity, and the\n# kinematic solver has no face fraction for fluxBalance.\n# READ-OUT: workflow/scripts/rim_strain_readout.py at t = 0.4: rms of ln|grad psi| on the interface, at the rim and\n# elsewhere; the rms distance of the interface to the exact ellipsoid; the relative volume error.\n# PRE-REGISTERED (before the runs):\n#   T1 gradientLine: rms of ln|grad psi| at the rim at most 0.05 at N = 104 and falling with N.\n#   T2 interfaceCellQuadric and Focal: rms of ln|grad psi| at the rim at least 4 times that of gradientLine at N = 104.\n#   T3 the shape and the volume error of gradientLine are not above those of interfaceCellQuadric, with an order >= 1.5 (L2).\n#   FALSIFIED if T1 fails: the numbers of item 96 (exact psi and velocity) then do not carry over to the solver.\n#   HOW IT COULD PASS FOR THE WRONG REASON: gradientLine has no points at the rim and the cells keep the raw velocity. Check: the\n#   count of cells without a point in the log, and the arm without extension, whose exact |grad psi| on the interface\n#   goes from exp(-0.4) to exp(0.8).\n# ============================================================================\n'
AXES = "axes_override:\n  ADVECTION: ['semiLagrangian']\n  SL_SCHEME: ['pointValue']\n  SL_RECONSTRUCTION: ['cubicLatticeWallTensorKeptInflow']\n  SL_FOOT_INTEGRATOR: ['taylorCellGradient']\n  SL_STENCIL: ['point']\n  SL_STENCIL_BOUNDARY_FACES: ['inflowOnly']\n  SL_LIMITER: ['none']\n  SL_VALUE_BOUND: ['none']\n  SL_CLIP: ['false']\n  SL_SOURCE: ['none']\n  SDPLS_SOURCE: ['noSource']\n  SOURCE_SCHEME: ['explicit']\n  PHASE_INDICATOR: ['detrixheAslam']\n  SL_TRACE_VELOCITY: ['projectedFlux']\n  FLUX_PROJECTION: ['none']\n  CFL: ['0.3']\n  DYNAMIC_MESH: ['staticMesh']\n  SL_MESH_TRANSFER: ['none']\n  N_CELLS: ['80']\n  END_TIME: ['6']\n  BC: ['zeroGradient']\n  END_REFERENCE: ['none']\n  PROFILE: ['quadraticSphere', 'signedDistance']\n  OSC_STRAIN_DT: ['0.001736111111111']\n  OSC_STRAIN_WRITE_STEPS: ['288']\n  PURGE_WRITE: ['0']\n  REPORT_WRITE_ONLY: ['true']\ncollapse_other_axes: true\nexport_slides: false\nkeep_fields: all\nstudies_dir: studies/slAmr\n"


def write(name, n, np, arms):
    dt = 0.4/round(0.4/(0.3/n))       # the velocity at the walls is at most 1 m/s: Co <= 0.3
    steps = round(0.4/dt)
    ax = AXES
    for key, val in (("N_CELLS", n), ("END_TIME", 0.4), ("OSC_STRAIN_DT", "%.12e" % dt),
                     ("OSC_STRAIN_WRITE_STEPS", steps), ("PROFILE", None)):
        lines = ax.split("\n")
        k = [i for i, l in enumerate(lines) if l.startswith("  " + key + ":")][0]
        lines[k] = "  %s: ['%s']" % (key, "quadraticSphere" if val is None else val)
        ax = "\n".join(lines)
    extra = "  OSC_STRAIN_A: ['-1']\n  OSC_STRAIN_OSCILLATION: ['off']\n" + arms
    ax = ax.replace("collapse_other_axes", extra + "collapse_other_axes")
    top = ("study_name: %s\ncase: oscillatingStrain3D\nmesh: hex\nmode: parallel\nnp: %d\n"
           "solver: leiaSemiLagrangeLevelSetFoam\ntheme: sl-amr\nsolve_runtime: 60\n"
           "setfields_args: \"-alphaName alpha\"\n" % (name, np))
    open("config/slAmr/%s.yaml" % name, "w").write(HEAD + top + ax)


for n, np in ((60, 8), (80, 8), (104, 16), (136, 16)):
    write("rimStrainNoneN%d" % n, n, np, "  VELOCITY_EXTENSION: ['none']\n")
    write("rimStrainExtN%d" % n, n, np,
          "  VELOCITY_EXTENSION: ['closestPointTrace']\n  VE_TRACE_LAYERS: ['1000']\n"
          "  VE_TRACE_SAMPLER: ['cellPoint']\n  VE_TRACE_PROJECTION: ['fullVector']\n"
          "  VE_TRACE_LOCATOR: ['interfaceCellQuadric', 'interfaceCellQuadricFocal', 'gradientLine']\n")


# STATUS 11.49 item 104: the time step at N = 80, both velocities at one interface against each at its own
HEAD104 = """# ============================================================================
# THE TIME ORDER OF THE VELOCITY EXTENSION (2026-12-27, STATUS 11.49 item 104). WRITTEN BY
# workflow/scripts/make_rim_strain_configs.py -- edit the script, not this file.
# The steady strain of rimStrain* (u = A0 (2x, -y, -z), A0 = -1 1/s, t = 0 to 0.4 s, R = 1/6, quadratic psi) at N = 80
# with %d steps. The volume is constant. ARMS: %s.
# DERIVED: closestPointTrace takes u^{n+1} at the interface of t^n; the volume then drifts by
#   dV/V = -dt/2 oint (u.n) d(u.n)/dn dS / V, integrated over the ellipsoids to 0.4 s: -0.4906 1/s * dt.
#   Steps 54, 107, 214 (dt 7.407, 3.738, 1.869 ms): V(54) - V(107) = -1.80e-3, V(107) - V(214) = -9.2e-4.
# READ-OUT: rim_strain_readout.py, column volume; differences between time steps, so the mesh error cancels.
# PRE-REGISTERED: O1 closestPointTrace: both differences within 20 %% of the derived ones.
#   O2 movingClosestPointTrace: both below 10 %% of them in size. O3 the shape error is not larger than that of
#   closestPointTrace at any step. FALSIFIED if O1 fails (the derivation is wrong) or O2 fails (the repair is).
#   WRONG REASON: cells keep the raw velocity. Check: "one of the two points" and "without a point" in the log; the
#   arm without extension is of second order and has no such drift.
# ============================================================================
"""
for steps in (54, 107, 214):
    for tag, ve in (("None", "none"), ("Fix", "closestPointTrace"), ("Mov", "movingClosestPointTrace")):
        name = "rimStrainDt%d%s" % (steps, tag)
        write(name, 80, 16, "  VELOCITY_EXTENSION: ['%s']\n  VE_TRACE_LAYERS: ['1000']\n"
              "  VE_TRACE_SAMPLER: ['cellPoint']\n  VE_TRACE_PROJECTION: ['fullVector']\n"
              "  VE_TRACE_LOCATOR: ['interfaceCellQuadricFocal']\n" % ve)
        p = "config/slAmr/%s.yaml" % name; t = open(p).read().replace(HEAD, HEAD104 % (steps, ve))
        t = re.sub(r"OSC_STRAIN_DT: .*", "OSC_STRAIN_DT: ['%.12e']" % (0.4/steps), t)
        t = re.sub(r"OSC_STRAIN_WRITE_STEPS: .*", "OSC_STRAIN_WRITE_STEPS: ['%d']" % steps, t)
        open(p, "w").write(t)
