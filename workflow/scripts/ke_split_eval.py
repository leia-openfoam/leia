#!/usr/bin/env python3
"""The split of the capillary-pressure work and the l = 2 response of the delivered face curvature
(STATUS 11.49 item 50, 2026-12-20). Input: keBudget.csv files of leiaKineticEnergyBudget with the columns
PsigmaFace ... u4.

  python3 ke_split_eval.py name=keBudget.csv [name2=...] [--t0 s] [--omega0 rad/s]

THE WINDOW (corrected 2026-12-20, before any reading was recorded): the diffuse area sigma sum |grad alpha| V is not
accurate enough for the change of the surface energy (the area excess of the 10 % mode is 0.36 % of the area; on the
heightFunction run the diffuse area gives dE_s = -1.16e-9 J where the l = 2 moment gives -1.5e-9 J or more). The window
therefore starts and ends at a zero crossing of the shape amplitude eps (the nearest written time; the surface-energy
excess there is below 0.3 % of the mode energy), so that dE_s = 0 and no area measure is needed:
dE_k = W_visc + W_conv + W_mass + W_sigma + W_press between two crossings. Rates: gamma_x = -W_x/(4 int E_k dt)
(the mode energy is twice the mean kinetic energy over whole half periods); their sum is the decay rate of E_k at the
crossings. --diffuse 1 gives the old window (t >= t0, dE_s from the diffuse area at constant volume).

Per run:
  1. Checks: |W_press,face| / |W_sigma,face| (S1), max |P_sigma,interp - P_sigma| / max |P_sigma|.
  2. Works (J): W_capPress = W_sigma + W_press + dE_s (cell velocity; dE_s at constant volume,
     E_s (V0/V)^(2/3)); part (i) = W_sigma,face + dE_s (face flux); part (ii) = W_capPress - (i) - W_press,face;
     the part of (i) from the smooth l <= 4 curvature, W_sigma,smooth + dE_s, and the rest.
  3. The mode: eps = 5 Q20/(4 pi R^5), R from V_w. Regression of d2eps/dt2 on eps and deps/dt gives the measured
     omega_m and gamma_m. Regression of the delivered moment, sign(k0) k2 R = c0 + ca eps + caa eps^2 + cv deps/dt.
     Linear theory: ca = 4. With the pressure jump sigma kappa, the mode equation is
     d2eps/dt2 = -omega0^2 (k2 R/4) - 2 gamma_rest deps/dt, so the curvature predicts
     omega_m = omega0 sqrt(ca/4) and gamma_m = omega0^2 cv/8 + gamma_rest.
  4. Rates: gamma_x = gamma_m W_x/dM with dM = the change of E_k + E_s (constant volume).
"""
import csv, sys
import numpy as np

trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opt = {}
it = iter(sys.argv[1:])
for a in it:
    if a.startswith("--"):
        opt[a[2:]] = float(next(it))
t0 = opt.get("t0", 0.0)
sigma = opt.get("sigma", 0.07274)
# Lamb with both densities: omega0^2 = l (l+1) (l-1) (l+2) sigma / (R^3 ((l+1) rho_i + l rho_o)), l = 2
rho_i, rho_o = opt.get("rhoi", 998.2), opt.get("rhoo", 1.19)

def lsq(A, y):
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ c
    return c, np.sqrt(np.mean(r**2))

out = {}
for spec in args:
    name, f = spec.split("=", 1)
    rows = list(csv.DictReader(open(f)))
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    s = d["TIME"] >= t0
    d = {k: v[s] for k, v in d.items()}
    R_ = (3*d["Vw"]/(4*np.pi))**(1.0/3.0)
    eps_ = 5*d["Q20"]/(4*np.pi*R_**5)
    zc = np.where(eps_[:-1]*eps_[1:] < 0)[0]
    zc = np.array([j if abs(eps_[j]) < abs(eps_[j+1]) else j+1 for j in zc])
    diffuse = opt.get("diffuse", 0) == 1
    if not diffuse:
        d = {k: v[zc[0]:zc[-1]+1] for k, v in d.items()}
        zc = zc - zc[0]
    t = d["TIME"]
    V0 = d["Vw"][0]
    EsC = d["Es"]*(V0/d["Vw"])**(2.0/3.0) if diffuse else 0*d["Es"]
    W = {k: trapz(d[k], t) for k in ["Psigma", "Ppress", "PsigmaFace", "PpressFace", "PsigmaSmooth", "PsigmaInterp",
                                      "Pvisc", "Pconv", "Pmass"]}
    dEs = EsC[-1] - EsC[0]
    dM = d["Ek"][-1] - d["Ek"][0] + dEs
    capPress = W["Psigma"] + W["Ppress"] + dEs
    part1 = W["PsigmaFace"] + dEs
    part2 = capPress - part1 - W["PpressFace"]
    smooth = W["PsigmaSmooth"] + dEs
    rough = W["PsigmaFace"] - W["PsigmaSmooth"]
    # the mode
    R = (3*d["Vw"]/(4*np.pi))**(1.0/3.0)
    eps = 5*d["Q20"]/(4*np.pi*R**5)
    de = np.gradient(eps, t)
    dde = np.gradient(de, t)
    i = slice(2, -2)
    c, _ = lsq(np.c_[np.ones_like(eps[i]), eps[i], de[i]], dde[i])
    om_m = np.sqrt(-c[1]); gam_m = -c[2]/2
    Rm = R.mean()
    om0 = opt.get("omega0", np.sqrt(24*sigma/(Rm**3*(3*rho_i + 2*rho_o))))
    sg = np.sign(d["k0"].mean())
    y = sg*d["k2"]*R
    ck, rk = lsq(np.c_[np.ones_like(eps[i]), eps[i], eps[i]**2, de[i]], y[i])
    ca, cv = ck[1], ck[3]
    # the same for the rms-free check of the kinematics: u2 against R deps/dt
    cu, _ = lsq(np.c_[de[i]*R[i]], d["u2"][i])
    intEk = trapz(d["Ek"], t)
    rate = lambda w: -w/(4*intEk)
    if not diffuse:
        Ekz = d["Ek"][zc]; tz = t[zc]
        gE = -np.polyfit(tz, np.log(Ekz), 1)[0]/2
        gam_m = gE
    out[name] = dict(dM=dM, capPress=capPress, part1=part1, part2=part2, smooth=smooth, rough=rough, gam=gam_m,
                     rate=rate)
    print(f"== {name}: {len(t)} times, t = {t[0]:.6g} ... {t[-1]:.6g} s; R = {Rm:.6e} m, omega0 = {om0:.2f} rad/s")
    print(f"   checks: |W_press,face|/|W_sigma,face| = {abs(W['PpressFace'])/abs(W['PsigmaFace']):.1e}; "
          f"max|P_sigma,interp - P_sigma|/max|P_sigma| = {np.max(abs(d['PsigmaInterp']-d['Psigma']))/np.max(abs(d['Psigma'])):.1e}; "
          f"u2/(R deps/dt) = {cu[0]:.3f}")
    print(f"   mode: omega_m = {om_m:.2f} rad/s (period {2*np.pi/om_m*1e3:.3f} ms, {100*(om0/om_m-1):+.2f} % against omega0), "
          f"gamma_m = {gam_m:.2f} 1/s; eps(first) = {eps[0]:+.4f}")
    if not diffuse:
        print("   zero crossings of eps at t (ms): " + " ".join(f"{x*1e3:.3f}" for x in tz)
              + "; E_k there (1e-9 J): " + " ".join(f"{x*1e9:.4f}" for x in Ekz))
        print(f"   decay rate of E_k at the crossings, -(1/2) d ln E_k/dt = {gE:.2f} 1/s; "
              f"sum of the rates -dE_k/(4 int E_k dt) = {rate(dM):.2f} 1/s")
    print(f"   dM = {dM:+.4e} J; dE_s = {dEs:+.4e} J ({'diffuse area, constant volume' if diffuse else 'zero by the window'})")
    for k, v in [("W_cap + W_press (cell velocity)", capPress), ("(i)  W_sigma,face + dE_s (face flux)", part1),
                 ("(ii) cell velocity minus face flux", part2), ("(i) smooth curvature l <= 4", smooth),
                 ("(i) rest of the curvature", rough), ("W_visc", W["Pvisc"]), ("W_conv", W["Pconv"]),
                 ("W_mass", W["Pmass"]), ("residual dM - sum", dM - capPress - W["Pvisc"] - W["Pconv"] - W["Pmass"])]:
        print(f"   {k:38s} = {v:+.4e} J  ({v/dM:+.3f} of dM, rate {rate(v):+7.2f} 1/s)")
    if "PhiW" in d:
        print("   by region (W water, I interface cells, A1 air within 1.3 R, A2 air beyond), rates = int/(4 int E_k dt):")
        for lab, key, sgn in [("dissipation 2 mu D:D", "Phi", 1.0), ("-U.V_h(U) (viscous work)", "Pvisc", -1.0)]:
            print(f"     {lab:26s} " + "  ".join(f"{r} {sgn*trapz(d[key+r], t)/(4*intEk):+6.2f}" for r in ["W", "I", "A1", "A2"])
                  + f"   all {sgn*trapz(d[key] , t)/(4*intEk):+6.2f} 1/s")
        print("     kinetic energy share       " + "  ".join(f"{r} {trapz(d['Ek'+r], t)/intEk:6.3f}" for r in ["W", "I", "A1", "A2"]))
        # per half period: is a sink proportional to the mode energy, or a constant power?
        hp = []
        for a, b in zip(zc[:-1], zc[1:]):
            sl = slice(a, b+1); dt_ = t[b]-t[a]
            hp.append([trapz(d["Ek"][sl], t[sl])/dt_] + [trapz(d[k][sl], t[sl])/dt_ for k in
                      ["Pvisc", "Pconv", "PsigmaFace", "Psigma", "Ppress", "PhiI", "PhiW", "PhiA1"]])
        hp = np.array(hp)
        print("     per half period: mean E_k (1e-9 J), then rates -P/(4 E_k) for W_visc, W_conv, (i), (ii), and Phi_I, Phi_W, Phi_A1:")
        for r in hp:
            ii = (r[4]+r[5]) - r[3]
            print(f"       {r[0]*1e9:6.3f}   {-r[1]/(4*r[0]):+6.2f} {-r[2]/(4*r[0]):+6.2f} {-r[3]/(4*r[0]):+7.2f} {-ii/(4*r[0]):+6.2f}"
                  f"   {r[6]/(4*r[0]):+6.2f} {r[7]/(4*r[0]):+6.2f} {r[8]/(4*r[0]):+6.2f}")
    print(f"   curvature response: k0 R = {sg*np.mean(d['k0']*R):.4f} (2), ca = {ca:.4f} (4), caa = {ck[2]:+.2f}, "
          f"cv = {cv:+.3e} s, rms of the fit {rk:.2e}; kRms R = {np.mean(d['kRms']*R):.3f}")
    print(f"   predicted from the curvature: period {100*(1/np.sqrt(ca/4)-1):+.2f} % against omega0 "
          f"(measured {100*(om0/om_m-1):+.2f} %); damping omega0^2 cv/8 = {om0**2*cv/8:+.2f} 1/s; "
          f"gamma_m - omega0^2 cv/8 = {gam_m-om0**2*cv/8:.2f} 1/s")
names = list(out)
if len(names) > 1:
    ref = names[-1]
    for n in names[:-1]:
        a, b = out[n], out[ref]
        dd = a["capPress"] - b["capPress"]
        print(f"== {n} minus {ref}: difference of W_cap + W_press = {dd:+.4e} J; part (i) {(a['part1']-b['part1'])/dd:+.3f}, "
              f"part (ii) {(a['part2']-b['part2'])/dd:+.3f} of it")
