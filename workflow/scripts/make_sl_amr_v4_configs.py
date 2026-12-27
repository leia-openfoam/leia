#!/usr/bin/env python3
"""The study configs of the droplet and curvature tests of the pre-print, version 4 (2026-12-27): the method
of version 3 (make_sl_amr_v3_configs.py) plus the final setup of STATUS 11.49 item 87. ONE method for every case.

    python3 workflow/scripts/make_sl_amr_v4_configs.py

Writes config/slAmr/ppv4*.yaml. Problem data only vary: case, resolution, amplitude, adapted or uniform mesh.
The kinematic tests of version 3 keep their configs: the prescribed-velocity solver has no momentum equation, and the
transport step (fit, foot, walls, mesh transfer) is unchanged by the final setup (byte-identical when it is not selected)."""
import os
import make_sl_amr_v3_configs as v3

FINAL = {
    "CURVATURE_EXTENSION": "cellFootPointEvaluatedFace",
    "GEOMETRY_FIT": "cubicLatticeHessianConvex",
    "VELOCITY_EXTENSION": "closestPointTrace",
    "VE_TRACE_LOCATOR": "interfaceCellQuadric",
    "VE_TRACE_LAYERS": "1000",
    "VE_TRACE_SAMPLER": "fluxBalance",
    "VE_TRACE_PROJECTION": "fullVector",
    "PRESSURE_FACE_COEFFICIENT": "meanDensity",
    "ADDED_MASS_MOMENTUM": "true",
}
# The time step of every new run of the final setup (supervisor, 2026-12-27: "yes, switch the time-step rule on for all final
# setup runs"): the pre-processor leiaSetTimeStep, two outer iterations. The studies below with a step of their own keep it:
# they are finished, or the step is what they test.
STEP = {"TIME_STEP_RULE": "smallestLimit", "N_OUTER_CORRECTORS": "2"}
HEAD = """PRE-PRINT, VERSION 4: droplets with the final setup (STATUS 11.49 items 78 to 87, 91), 2026-12-27.
Supervisor: "yes, start the droplet runs and rewrite the droplet part"; Lamb's droplet is the last case.
PRE-REGISTERED READ-OUT (before the runs):
  stationary: PASS at the order of 1e-8 m/s (supervisor, 2026-12-27) on every mesh.
  translating: velocity error, curvature error, centroid and volume at most the values of version 3 at every
    rung; the orders of the shape and the volume error are reported.
  oscillating: decay rate within 1.5 1/s of Lamb's 5.0 at N_f = 80 and 104 for both amplitudes (item 87, uniform
    N = 80: 4.5 and 5.5); period within 1 %; volume error below version 3 (2.1e-3 to 2.4e-3).
  adapted against uniform: every metric above 1e-7 within 1 % (version 3: 0.1 %). NOT KNOWN before: the oscillating
    droplet with the final setup never ran on an adapted mesh. FALSIFIED if the decay rate differs by more than 0.5 1/s.
How it could pass for a wrong reason: the capillary source of about 1 1/s and the upwind work cancel in part at 5 %
(item 86); the budget of one run per amplitude is reported with the rate."""
HEAD_RULE = """STATUS 11.49 item 115: """ + HEAD.split("\n", 1)[0] + """
The repetition of the runs ppv4{Osc10,Osc05,Stat,Trans}{Amr,Uni}N{60,80,104} with the time step of leiaSetTimeStep (the
capillary limit of Basilisk binds, 4.3 times the step before) and two outer iterations.
PRE-REGISTERED READ-OUT: as those runs, and against them: decay rate at most 1 1/s higher at N = 60, 0.5 at N = 80 and 0.25
  at N = 104 (measured before on adapted meshes: +0.82, +0.39, +0.14); every other error within 10 %, except the centroid
  error of the translating droplet at N = 104 (measured 4.2e-8 m against 2.7e-8 m). The stationary droplet: PASS at the
  order of 1e-8 m/s; it is known that N = 80 ends at 3e-7 m/s (item 115), so this rung is expected to FAIL."""
CASES = {
    "Stat": ("stationaryDroplet3D", {"PROFILE": "quadraticSphere", "DOMAIN_LENGTH": "0.006", "END_TIME": "0.025",
                                     "WRITE_INTERVAL": "0.0025"}),
    "Trans": ("translatingDroplet3D", {"PROFILE": "quadraticSphere", "DROPLET_OFFSET_X": "-1.5e-3", "DOMAIN_LENGTH": "0.006",
                                       "END_TIME": "0.02", "WRITE_INTERVAL": "0.002", "TRANSLATION_SPEED": "0.05"}),
    "Osc10": ("oscillatingDroplet3D", {"PROFILE": "quadraticEllipsoid", "DOMAIN_LENGTH": "0.006", "END_TIME": "0.025",
                                       "WRITE_INTERVAL": "0.0025"}),
    "Osc05": ("oscillatingDroplet3D", {"PROFILE": "quadraticEllipsoid", "DOMAIN_LENGTH": "0.006", "END_TIME": "0.025",
                                       "WRITE_INTERVAL": "0.0025", "DROPLET_AXIS_X": "1.05e-3",
                                       "DROPLET_AXIS_Y": "0.9759001e-3", "DROPLET_AXIS_Z": "0.9759001e-3"}),
}
# ranks and minutes: from item 82 (uniform N = 80, 16 ranks: 1.9 h; N = 104: 2206 steps in 2.6 h), with a margin
SIZE = {("Amr", 60): (16, 360), ("Amr", 80): (16, 720), ("Amr", 104): (32, 900),
        ("Uni", 60): (16, 360), ("Uni", 80): (32, 720), ("Uni", 104): (48, 1200)}
SOLVER = "leiaSemiLagrangianLevelSetTwoPhaseFoam"


NEWTON = """STATUS 11.49 item 93: the closest-point search with Newton's method (VE_TRACE_LOCATOR
interfaceCellQuadricNewton), N = 60, adapted mesh. Baseline: the study of the same name without `Newton`.
One difference: the locator. PREDICTION: oscillating: decay rate within 0.05 1/s and every energy peak within
0.2 % of the baseline; stationary: 1e-8 m/s or less; translating: every error within 5 % of the baseline.
FALSIFIED if one of them fails: the points near the interface or the end of the band then matter more than the replica shows."""


LINE = """STATUS 11.49 item 97: the trace point at the end of the line of grad(psi) (VE_TRACE_LOCATOR gradientLine), N = 60,
adapted mesh. Baseline: the study of the same name without `Line`. One difference: the locator; no width in both.
WHY: one method for every case (supervisor, 2026-12-27). A locator that the rising bubble needs must keep the droplets.
PREDICTION: oscillating: decay rate within 0.05 1/s and every energy peak within 0.5 % of the baseline; stationary:
1e-8 m/s or less; translating: every error at most 5 % above the baseline.
FALSIFIED if one of them fails: gradientLine is then not the one locator for all cases."""

FOCAL = LINE.replace("the trace point at the end of the line of grad(psi) (VE_TRACE_LOCATOR gradientLine)",
                     "the band ends at the focal points (VE_TRACE_LOCATOR interfaceCellQuadricFocal)").replace("`Line`", "`Focal`")
FOCAL = FOCAL.replace("gradientLine is then", "interfaceCellQuadricFocal is then")


SPEED = """STATUS 11.49 item 98: the time step and the outer iterations as a cost (supervisor, 2026-12-27: "we cannot be so slow"),
N = 60, adapted mesh. Baseline: the study of the same name without `Speed<arm>`. Arms: Dt2 = the capillary time step
times 2, DtB = the step of Basilisk, sqrt(rho_m h^3/(pi sigma)), rho_m = (rho_1 + rho_2)/2 (4.31 times ours; supervisor: "time
steps should be the same"), Out2, Out1 = 2 and 1 outer iterations in place of 3, DtBOut2 = both.
The Dt arms have MAX_CO 0.5 in place of 0.1, so that the Courant number does not set the step.
A setting that passes becomes a candidate for EVERY case, never for one case.
PASS (all three droplets): oscillating: COMPLETED, decay rate within 0.25 1/s and period within 0.2 % of the baseline, volume
error at most 2 times; stationary: 1e-8 m/s or less at the end; translating: velocity, centroid, volume and shape error at
most 1.2 times the baseline. NOT KNOWN: the stability at DtB (explicit capillary limit, no margin) and at one outer iteration."""


COMMON = """STATUS 11.49 item 98, SECOND PART: the mesh ladder at the capillary time step of Basilisk with 2 outer iterations,
adapted mesh, N = 60 (ppv4SpeedDtBOut2*), 80, 104 (R/h = 10, 13.3, 17.3). dt = sqrt(rho_m h^3/(pi sigma)) falls with h^1.5.
WHY: at N = 60 this step raises the decay rate of the oscillating droplet from 7.04 to 7.84 1/s (criterion 0.25 1/s: FAILED).
PREDICTION: the difference to the runs at the small step (ppv4*AmrN80, N104) falls with the step: at most 0.65 1/s at N = 80 and
0.5 1/s at N = 104; period within 0.2 %; volume error at most 2 times. FALSIFIED if the difference does not fall: then the
time error is not a matter of resolution and the larger step needs a repair before it is used.
stationary: 1e-8 m/s or less. translating: velocity, centroid, volume and shape error at most 1.2 times the small step."""


ONE = """STATUS 11.49 item 98, THIRD PART: the capillary time step of Basilisk with ONE outer iteration (and two pressure correctors),
adapted mesh, N = 60, 80, 104; baseline: ppv4SpeedDtBOut2* at the same N.
WHY: almost all work of a step is done once for each outer iteration (profile of 2026-12-27), so this halves the cost.
PREDICTION: oscillating: rate within 0.25 1/s, period within 0.2 %, volume error at most 2 times; stationary: 1e-8 m/s or less;
translating: velocity, centroid, volume and shape error at most 1.2 times; wall clock at most 0.6 times.
FALSIFIED by a growth of the velocity at any N, or by a rate that differs by more than 0.5 1/s."""


EXACT = """STATUS 11.49 item 109, gate (4): the locator gradientLineExact (one search for droplets and bubble) at the capillary time
step of Basilisk with 2 outer iterations, adapted mesh. Baseline: ppv4SpeedDtBOut2* at the same N (locator interfaceCellQuadric).
PASS: oscillating: decay rate within 0.05 1/s; stationary: 1e-8 m/s or less (N = 60), 1e-6 m/s or less (N = 80, baseline 3e-7);
translating: velocity, centroid, volume and shape error at most 1.1 times. Wall clock is reported, not a criterion.
FALSIFIED as the one search for all cases if any of them fails."""

FLOW = """STATUS 11.49 item 113: the wall zone for each wall (band interfaceStencilAndFlowWalls: one level in the zone of a wall
with flow through it, the local zone on every other wall) against one level at every wall (interfaceStencilAndWalls), with
the step of Basilisk, 2 outer iterations and the locator gradientLineExact. Baseline: ppv4SpeedDtBOut2Exact* at the same N.
PREDICTION: translating droplet (it starts next to the inflow wall): at N = 80 about 195 000 cells at the start instead of
348 000, wall clock at most 0.75 times on an exclusive node. Oscillating and stationary: the zone has one level from the
bulk band alone, so every column is equal at tolerance 0 (except the wall clocks).
PASS: translating: L2 of the false velocity, centroid, volume and shape error at most 1.05 times the baseline at N = 60, 80
and 104, and no seed cell below the finest level after the initial adaptation.
FALSIFIED by a false sign change at a wall, by an error above 1.05 times at any N, or by a difference of the other two cases.
How it could pass for a wrong reason: the band stays one level everywhere (the log prints the level of each wall)."""

FLOWQ = """STATUS 11.49 item 113, second part (2026-12-27): the wall zone for each wall with the present locator interfaceCellQuadric.
WHY: on exclusive nodes the locator gradientLineExact is slower for the translating droplet (322 s against 263 s at N = 60, 998 s
against 840 s at N = 80) while the oscillating and the stationary droplet take the same time within 6 %.
PREDICTION: the extra cost of the line search comes from the zone cells far from the interface, so with the smaller zone the two
locators agree within 10 % in wall clock. FALSIFIED if the difference stays above 10 %. The errors: as in ppv4SpeedDtBOut2ExactFlow*."""

LIMIT = """STATUS 11.49 item 115: the capillary limit of OUR scheme with the final setup, as a multiple of the limit of Basilisk
dt_B = sqrt(rho_m h^3/(pi sigma)). Arms: 1.5, 2 and 3 times dt_B, N = 60, adapted mesh, 2 outer iterations.
DERIVED: the shortest wave k = pi/h has omega dt_B = pi/sqrt(2) = 2.2; an explicit two-level scheme is stable up to 2. A curvature
from a fit over 27 cells damps this wave, so the limit of the scheme can be larger.
PREDICTION: 1.5 is stable, 3 is not. STABLE = the run completes, the stationary droplet ends at 1e-8 m/s or less, and the
decay rate of the oscillating droplet differs by at most 1 1/s from 7.8 (the value at dt_B). The rule of the time step may
take a factor above 1 only if both droplets are stable at it at N = 60 AND 80."""

CORR = """STATUS 11.49 item 100: where the pressure solves of a step go, at the capillary time step of Basilisk, adapted mesh.
Now: two pressure correctors in every outer iteration, each with two solves (one non-orthogonal corrector, which the
refined mesh needs). Arms: Out1C3, Out1C4 = one outer iteration with three or four correctors; Out2C1 = two outer
iterations with one corrector each (half the solves of Out2).
WHY: with one outer iteration the false velocity of the translating droplet is 2.3e-4 m/s after the first step, with two
4.3e-6, with three 4.2e-7: the pressure lags behind the force that moves with the interface. A corrector repeats the
pressure and the velocity without the transport, the extension and the curvature.
PREDICTION: false velocity of the translating droplet after 1 and 19 steps, Out1C3 at least 5 times below Out1, Out1C4 below
Out1C3; Out2C1 within a factor of 2 of Out2. FALSIFIED if Out1C4 is not below Out1 by a factor of 5: then the error comes
from the lag of the transport or of the momentum matrix, and one outer iteration is not enough.
PASS as in item 98 (all three droplets).
AMENDED before any solver ran: the first arms had no non-orthogonal corrector; materialize.py refuses that on a refined mesh."""


MOV = """STATUS 11.49 item 104: each trace velocity at the interface of its own time (VELOCITY_EXTENSION movingClosestPointTrace) at
the capillary time step of Basilisk, adapted mesh, one or two outer iterations. Baseline: ppv4SpeedDtB{Out1,Out2}* at the
same N. One difference: the class of the extension.
WHY: closestPointTrace takes u^{n+1} at the interface of t^n: a normal error dt^2/2 (u.n) d(u.n)/dn per step, first order in time.
MEASURED before (oscillating, N = 60, relative volume change at 25 ms): one outer iteration -1.08e-4 at 10.9 us and -3.44e-4 at
46.8 us; two -3.4e-5 and +3.3e-6.
PREDICTION: oscillating, one outer iteration, N = 60: the volume change at 25 ms lies within 1.0e-4 of the small-step value
-3.4e-5 (now 3.1e-4 away); two outer iterations: within 5e-5 of it. Rate and period within 0.25 1/s and 0.2 % of the
baseline. Stationary: 1e-8 m/s or less. Translating: every error at most 1.1 times the baseline (u.n is constant along n).
FALSIFIED if the distance of the arm with one outer iteration falls by less than a factor of 2: the drift then has another cause."""


def main():
    names = []
    for tag, (case, problem) in CASES.items():
        for mesh in ("Amr", "Uni"):
            if tag == "Osc05" and mesh == "Uni":
                continue                      # the 5 % arm on uniform meshes is measured in items 83, 86, 87
            for n in (60, 80, 104):
                axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=(mesh == "Amr"))
                axes.update(FINAL)
                np_, runtime = SIZE[(mesh, n)]
                name = f"ppv4{tag}{mesh}N{n}"
                v3.write(name, case, SOLVER, np_, "parallel", axes, HEAD, runtime=runtime,
                         setfields="-alphaName alpha.water")
                names.append(name)
    # The same ladder with the time-step rule, for the repetition of the droplet runs (STATUS 11.49 item 115).
    for tag, (case, problem) in CASES.items():
        for mesh in ("Amr", "Uni"):
            if tag == "Osc05" and mesh == "Uni":
                continue
            for n in (60, 80, 104):
                axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=(mesh == "Amr"))
                axes.update(FINAL, **STEP)
                np_, runtime = SIZE[(mesh, n)]
                if tag == "Stat":   # the viscous time D^2/nu of the water drop (supervisor, 2026-12-27; Popinet's end time)
                    axes.update(END_TIME="4.0", WRITE_INTERVAL="0.4"); runtime = 1440
                name = f"ppv4Rule{tag}{mesh}N{n}"
                v3.write(name, case, SOLVER, np_, "parallel", axes, HEAD_RULE, runtime=runtime,
                         setfields="-alphaName alpha.water")
                names.append(name)
    # The smoke on 4 ranks (about 30 steps) and the two cases of the profile (about 200 steps, 16 ranks).
    short = "NOT a result of the pre-print: %s. Read-out: COMPLETED, step count, finite metrics."
    for tag, mesh, n, np_, t_end, why in (
            ("Osc10", "Amr", 60, 4, "3.3e-4", "smoke on 4 ranks"), ("Trans", "Amr", 60, 4, "3.3e-4", "smoke on 4 ranks"),
            ("Stat", "Uni", 60, 4, "3.3e-4", "smoke on 4 ranks"),
            ("Osc10", "Uni", 80, 16, "1.42e-3", "the profile of STATUS 11.49 item 91"),
            ("Osc10", "Amr", 80, 16, "1.42e-3", "the profile of STATUS 11.49 item 91"),
            ("Trans", "Amr", 80, 16, "7.1e-4", "the identity gates since STATUS 11.49 item 99")):
        case, problem = CASES[tag]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=(mesh == "Amr"))
        axes.update(FINAL, END_TIME=t_end, WRITE_INTERVAL=t_end)
        name = f"ppv4{'Smoke' if np_ == 4 else 'Prof'}{tag}{mesh}N{n}"
        v3.write(name, case, SOLVER, np_, "parallel", axes, short % why, runtime=30, setfields="-alphaName alpha.water")
        names.append(name)
    # STATUS 11.49 item 93: the full horizon with the Newton locator, against ppv4{Osc10,Stat,Trans}AmrN60.
    for tag in ("Osc10", "Stat", "Trans"):
        case, problem = CASES[tag]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="60"), adapted=True)
        axes.update(FINAL, VE_TRACE_LOCATOR="interfaceCellQuadricNewton")
        np_, runtime = SIZE[("Amr", 60)]
        name = f"ppv4Newton{tag}AmrN60"
        v3.write(name, case, SOLVER, np_, "parallel", axes, NEWTON, runtime=runtime, setfields="-alphaName alpha.water")
        names.append(name)
    # STATUS 11.49 item 97: the gradient-line locator on the droplets: a smoke on 4 ranks and the full horizon.
    # The same three runs with interfaceCellQuadricFocal, the other candidate for the one locator of every case.
    for arm, tag, smoke in (("Line", "Trans", True), ("Line", "Osc10", False), ("Line", "Stat", False), ("Line", "Trans", False),
                            ("Focal", "Osc10", False), ("Focal", "Stat", False), ("Focal", "Trans", False)):
        case, problem = CASES[tag]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="60"), adapted=True)
        axes.update(FINAL, VE_TRACE_LOCATOR={"Line": "gradientLine", "Focal": "interfaceCellQuadricFocal"}[arm])
        np_, runtime = SIZE[("Amr", 60)]
        if smoke:
            axes.update(END_TIME="3.3e-4", WRITE_INTERVAL="3.3e-4")
            np_, runtime = 4, 30
        name = f"ppv4{arm}{'Smoke' if smoke else ''}{tag}AmrN60"
        v3.write(name, case, SOLVER, np_, "parallel", axes, short % "smoke on 4 ranks, item 97" if smoke else LINE if arm == "Line" else FOCAL,
                 runtime=runtime, setfields="-alphaName alpha.water")
        names.append(name)
    # STATUS 11.49 item 98: larger time step, fewer outer iterations.
    arms = {"Dt2": {"CAPILLARY_DT_COEFF": "0.021722", "MAX_CO": "0.5"}, "DtB": {"CAPILLARY_DT_COEFF": "0.046762", "MAX_CO": "0.5"},
            "Out2": {"N_OUTER_CORRECTORS": "2"}, "Out1": {"N_OUTER_CORRECTORS": "1"},
            "DtBOut2": {"CAPILLARY_DT_COEFF": "0.046762", "MAX_CO": "0.5", "N_OUTER_CORRECTORS": "2"}}
    for arm, change in arms.items():
        for tag in ("Osc10", "Stat", "Trans"):
            case, problem = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="60"), adapted=True)
            axes.update(FINAL)
            axes.update(change)
            np_, runtime = SIZE[("Amr", 60)]
            name = f"ppv4Speed{arm}{tag}AmrN60"
            v3.write(name, case, SOLVER, np_, "parallel", axes, SPEED, runtime=runtime, setfields="-alphaName alpha.water")
            names.append(name)
    for n in (80, 104):
        for tag in ("Osc10", "Stat", "Trans"):
            case, problem = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
            axes.update(FINAL)
            axes.update(arms["DtBOut2"])
            np_, runtime = SIZE[("Amr", n)]
            name = f"ppv4SpeedDtBOut2{tag}AmrN{n}"
            v3.write(name, case, SOLVER, np_, "parallel", axes, COMMON, runtime=runtime, setfields="-alphaName alpha.water")
            names.append(name)
    for n in (60, 80, 104):
        for tag in ("Osc10", "Stat", "Trans"):
            case, problem = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
            axes.update(FINAL)
            axes.update(arms["DtBOut2"], N_OUTER_CORRECTORS="1")
            np_, runtime = SIZE[("Amr", n)]
            name = f"ppv4SpeedDtBOut1{tag}AmrN{n}"
            v3.write(name, case, SOLVER, np_, "parallel", axes, ONE, runtime=runtime, setfields="-alphaName alpha.water")
            names.append(name)
    for arm, change in (("Out1C3", {"N_OUTER_CORRECTORS": "1", "N_PRESSURE_CORRECTORS": "3"}),
                        ("Out1C4", {"N_OUTER_CORRECTORS": "1", "N_PRESSURE_CORRECTORS": "4"}),
                        ("Out2C1", {"N_OUTER_CORRECTORS": "2", "N_PRESSURE_CORRECTORS": "1"})):
        for tag, n in (("Osc10", 60), ("Stat", 60), ("Trans", 60), ("Trans", 80)):
            case, problem = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
            axes.update(FINAL)
            axes.update(arms["DtB"], **change)
            np_, runtime = SIZE[("Amr", n)]
            name = f"ppv4SpeedDtB{arm}{tag}AmrN{n}"
            v3.write(name, case, SOLVER, np_, "parallel", axes, CORR, runtime=runtime, setfields="-alphaName alpha.water")
            names.append(name)
    for tag, n, outer in (("Osc10", 60, 1), ("Osc10", 60, 2), ("Osc10", 80, 1), ("Osc10", 80, 2), ("Stat", 60, 2), ("Trans", 60, 2)):
        case, problem = CASES[tag]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
        axes.update(FINAL)
        axes.update(arms["DtB"], N_OUTER_CORRECTORS=str(outer), VELOCITY_EXTENSION="movingClosestPointTrace")
        np_, runtime = SIZE[("Amr", n)]
        name = f"ppv4SpeedDtBOut{outer}Mov{tag}AmrN{n}"
        v3.write(name, case, SOLVER, np_, "parallel", axes, MOV, runtime=runtime, setfields="-alphaName alpha.water")
        names.append(name)
    for tag, n in (("Osc10", 60), ("Stat", 60), ("Trans", 60), ("Osc10", 80), ("Stat", 80), ("Trans", 80)):
        case, problem = CASES[tag]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
        axes.update(FINAL)
        axes.update(arms["DtBOut2"], VE_TRACE_LOCATOR="gradientLineExact")
        np_, runtime = SIZE[("Amr", n)]
        name = f"ppv4SpeedDtBOut2Exact{tag}AmrN{n}"
        v3.write(name, case, SOLVER, np_, "parallel", axes, EXACT, runtime=runtime, setfields="-alphaName alpha.water")
        names.append(name)
    for band, short_name, runs in (("interfaceStencilAndWalls", "", (("Trans", 104),)),
                                   ("interfaceStencilAndFlowWalls", "Flow", (("Osc10", 60), ("Stat", 60), ("Trans", 60),
                                                                            ("Trans", 80), ("Trans", 104)))):
        for tag, n in runs:
            case, problem = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
            axes.update(FINAL)
            axes.update(arms["DtBOut2"], VE_TRACE_LOCATOR="gradientLineExact", SL_REFINEMENT_BAND=band)
            np_, runtime = SIZE[("Amr", n)]
            name = f"ppv4SpeedDtBOut2Exact{short_name}{tag}AmrN{n}"
            v3.write(name, case, SOLVER, np_, "parallel", axes, FLOW, runtime=runtime, setfields="-alphaName alpha.water")
            names.append(name)
    # Item 113, added 2026-12-27 after the clean timing: on exclusive nodes gradientLineExact is slower than
    # interfaceCellQuadric for the translating droplet (N = 60: 322 s against 263 s, N = 80: 998 s against 840 s).
    for n in (60, 80):
        case, problem = CASES["Trans"]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS=str(n)), adapted=True)
        axes.update(FINAL)
        axes.update(arms["DtBOut2"], SL_REFINEMENT_BAND="interfaceStencilAndFlowWalls")
        name = f"ppv4SpeedDtBOut2FlowTransAmrN{n}"
        v3.write(name, case, SOLVER, 16, "parallel", axes, FLOWQ, runtime=SIZE[("Amr", n)][1], setfields="-alphaName alpha.water")
        names.append(name)
    # STATUS 11.49 item 101: the profile of the candidate setting, about 200 steps of the step of Basilisk.
    for mesh in ("Uni", "Amr"):
        case, problem = CASES["Osc10"]
        axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="80"), adapted=(mesh == "Amr"))
        axes.update(FINAL, END_TIME="6.1e-3", WRITE_INTERVAL="6.1e-3")
        axes.update(arms["DtBOut2"])
        name = f"ppv4ProfDtBOut2Osc10{mesh}N80"
        v3.write(name, case, SOLVER, 16, "parallel", axes, short % "the profile of STATUS 11.49 item 101", runtime=30,
                 setfields="-alphaName alpha.water")
        names.append(name)
    # STATUS 11.49 item 111: the translating droplet costs three times more per step than the oscillating one.
    case, problem = CASES["Trans"]
    axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="80"), adapted=True)
    axes.update(FINAL, END_TIME="6.1e-3", WRITE_INTERVAL="6.1e-3")
    axes.update(arms["DtBOut2"], VE_TRACE_LOCATOR="gradientLineExact")
    name = "ppv4ProfDtBOut2ExactTransAmrN80"
    v3.write(name, case, SOLVER, 16, "parallel", axes, short % "the profile of STATUS 11.49 item 111", runtime=30,
             setfields="-alphaName alpha.water")
    names.append(name)
    for tagf, fac, n_l in (("15", 1.5, 60), ("20", 2.0, 60), ("30", 3.0, 60), ("15", 1.5, 80), ("20", 2.0, 80)):
        for tag in ("Osc10", "Stat"):
            case_l, problem_l = CASES[tag]
            axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem_l, N_CELLS=str(n_l)), adapted=True)
            axes.update(FINAL)
            axes.update(arms["DtBOut2"], CAPILLARY_DT_COEFF="%.7g" % (fac*0.0467617674))
            name = f"ppv4StepLimit{tagf}{tag}AmrN{n_l}"
            v3.write(name, case_l, SOLVER, 16, "parallel", axes, LIMIT, runtime=60, setfields="-alphaName alpha.water")
            names.append(name)
    # STATUS 11.49 item 114: what is left of the cost of the translating droplet with the wall zone for each wall.
    axes = v3.ns(FINAL["CURVATURE_EXTENSION"], dict(problem, N_CELLS="80"), adapted=True)
    axes.update(FINAL, END_TIME="6.1e-3", WRITE_INTERVAL="6.1e-3")
    axes.update(arms["DtBOut2"], SL_REFINEMENT_BAND="interfaceStencilAndFlowWalls")
    name = "ppv4ProfDtBOut2FlowTransAmrN80"
    v3.write(name, case, SOLVER, 16, "parallel", axes, short % "the profile of STATUS 11.49 item 114", runtime=30,
             setfields="-alphaName alpha.water")
    names.append(name)
    print(" ".join(names))


if __name__ == "__main__":
    main()
