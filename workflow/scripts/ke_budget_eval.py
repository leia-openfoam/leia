#!/usr/bin/env python3
"""Evaluate the kinetic-energy budgets of item 49 (2026-12-19, STATUS 11.49), written by leiaKineticEnergyBudget.

Per run: dE_k/dt and dE_s/dt by central differences of the written times; the residual
    R = dE_k/dt - (P_conv + P_mass + P_press + P_visc + P_sigma);
the time integrals (trapezoid) W_x of every power over the written window; the capillary mismatch
    W_cap = W_sigma + Delta E_s   (zero if the force does exactly the work that the surface energy releases);
and the exact identity of the mechanical energy M = E_k + E_s over the window:
    Delta M = W_conv + W_mass + W_press + W_visc + W_cap + W_R.
B1: |W_R| <= 0.2 |Delta M|. B2: per pair (run, reference), the differences of the W_x against the difference of Delta M.
B0 (level-set runs, --solver-csv): E_k against the solver's kineticEnergy and P_sigma against its capillaryPowerCell
at the written times. Phi (2 mu D:D) is reported as W_Phi for comparison with -W_visc. W_capPress = W_cap + W_press: in the balanced-force
formulation the discrete pressure gradient cancels most of the capillary force, so the two are read together as well.

Usage: ke_budget_eval.py name=<keBudget.csv>[:<solver csv>][,sol=<csv>][,vol=<csv|volFieldValue.dat>][,psigma=solver] ... --ref <name>
vol: E_s is taken at constant volume, E_s (V0/V)^(2/3). psigma=solver: P_sigma from the solver CSV.
"""
import argparse
import csv
import numpy as np
trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

ap = argparse.ArgumentParser()
ap.add_argument("runs", nargs="+")
ap.add_argument("--ref")
a = ap.parse_args()
TERMS = ["Pconv", "Pmass", "Ppress", "Pvisc", "Psigma", "Phi"]
res = {}
for spec in a.runs:
    name, rest = spec.split("=", 1)
    parts = rest.split(",")
    kef = parts[0].split(":")[0]
    sol = parts[0].split(":")[1] if ":" in parts[0] else ""
    opts = dict(p.split("=", 1) for p in parts[1:])
    sol = opts.get("sol", sol)
    rows = list(csv.DictReader(open(kef)))
    t = np.array([float(r["TIME"]) for r in rows])
    d = {k: np.array([float(r[k]) for r in rows]) for k in ["Ek", "Es"] + TERMS}
    notes = []
    if opts.get("psigma") == "solver":
        # the face curvature of the force is not a written field (faceCurvatureSource model): take the solver's own
        # capillaryPowerCell, the same definition (sum U.reconstruct(G) V; B0 of the per-cell arm: equal to 4e-8)
        srows = list(csv.DictReader(open(sol)))
        st = np.array([float(r["TIME"]) for r in srows])
        sp = np.array([float(r["capillaryPowerCell"]) for r in srows])
        d["Psigma"] = np.array([sp[int(np.argmin(abs(st - ti)))] for ti in t])
        notes.append("P_sigma from the solver CSV (capillaryPowerCell)")
    if "vol" in opts:
        # surface energy at constant volume: E_s (V0/V)^(2/3); a volume error changes E_s without any force work
        vf = opts["vol"]
        if vf.endswith(".csv"):
            vr = list(csv.DictReader(open(vf)))
            vt = np.array([float(r["TIME"]) for r in vr]); vv = np.array([float(r["phaseVolume"]) for r in vr])
        else:
            arr = np.loadtxt(vf, comments="#"); vt, vv = arr[:, 0], arr[:, 1]
        V = np.interp(t, vt, vv)
        d["Es_raw"] = d["Es"].copy()
        d["Es"] = d["Es"]*(V[0]/V)**(2.0/3.0)
        notes.append(f"E_s at constant volume (V/V0 - 1 at the end {V[-1]/V[0] - 1:+.2e}; raw Delta E_s {d['Es_raw'][-1] - d['Es_raw'][0]:+.3e} J)")
    dEk = np.gradient(d["Ek"], t)
    dEs = np.gradient(d["Es"], t)
    R = dEk - (d["Pconv"] + d["Pmass"] + d["Ppress"] + d["Pvisc"] + d["Psigma"])
    W = {k: trapz(d[k], t) for k in TERMS}
    W["R"] = trapz(R, t)
    W["cap"] = W["Psigma"] + (d["Es"][-1] - d["Es"][0])
    W["capPress"] = W["cap"] + W["Ppress"]   # balanced force: the pressure gradient cancels most of the force
    dM = (d["Ek"][-1] + d["Es"][-1]) - (d["Ek"][0] + d["Es"][0])
    ident = W["Pconv"] + W["Pmass"] + W["Ppress"] + W["Pvisc"] + W["cap"] + W["R"]
    res[name] = dict(t=t, W=W, dM=dM, ident=ident, Ek0=d["Ek"][0], M0=d["Ek"][0] + d["Es"][0])
    print(f"== {name}: {len(t)} times, t = {t[0]:.6g} ... {t[-1]:.6g} s" + ("; " + "; ".join(notes) if notes else ""))
    print(f"   Delta M = {dM:+.4e} J (M0 = {res[name]['M0']:.6e} J; identity check {ident - dM:+.2e})")
    for k in ["Pconv", "Pmass", "Ppress", "Pvisc", "cap", "capPress", "R", "Psigma", "Phi"]:
        print(f"   W_{k:7s} = {W[k]:+.4e} J   ({W[k]/dM if dM else float('nan'):+.3f} of Delta M)")
    print(f"   B1 |W_R|/|Delta M| = {abs(W['R'])/abs(dM) if dM else float('nan'):.3f}")
    if sol:
        srows = list(csv.DictReader(open(sol)))
        st = np.array([float(r["TIME"]) for r in srows])
        ske = np.array([float(r["kineticEnergy"]) for r in srows])
        spc = np.array([float(r["capillaryPowerCell"]) for r in srows])
        ek_err, ps_err = 0.0, 0.0
        for i, ti in enumerate(t):
            j = int(np.argmin(abs(st - ti)))
            if abs(st[j] - ti) > 1e-9:
                continue
            ek_err = max(ek_err, abs(d["Ek"][i] - ske[j])/abs(ske[j]))
            ps_err = max(ps_err, abs(d["Psigma"][i] - spc[j])/max(np.max(abs(spc)), 1e-300))
        print(f"   B0 largest |E_k - solver|/E_k = {ek_err:.2e}; largest |P_sigma - solver|/max|P_sigma| = {ps_err:.2e}")
if a.ref:
    r0 = res[a.ref]
    for name, r in res.items():
        if name == a.ref:
            continue
        ddM = r["dM"] - r0["dM"]
        print(f"== B2 {name} minus {a.ref}: difference of Delta M = {ddM:+.4e} J")
        for k in ["Pconv", "Pmass", "Ppress", "Pvisc", "cap", "capPress", "R"]:
            dk = r["W"][k] - r0["W"][k]
            print(f"   dW_{k:6s} = {dk:+.4e} J   ({dk/ddM if ddM else float('nan'):+.3f} of the difference)")
