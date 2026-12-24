#!/usr/bin/env python3
"""The delivered face curvature against the exact curvature of the fitted ellipsoid (STATUS 11.49 item 52,
2026-12-20). Input per run: the folder with keBudget.csv and kappaError.csv of leiaKineticEnergyBudget.

  python3 kappa_error_eval.py [--h=<cell size, default 0.006/80>] [--omega0=<rad/s, default 764.6>] name=folder [name2=folder2 ...]

dk = sign(k0) kappa_f - kappa_ell at the interface faces (kappa_ell: mean curvature of the ellipsoid with the second
moments of alpha, at the closest point of the face centre). Printed per run:
  1. the history at every 12th written time: eps, the weighted mean, rms and P2 moment of dk (times R), the rms
     distance of the face centres to the ellipsoid in cells;
  2. regressions of the rms and of the P2 moment of dk on |eps - eps(0)|, eps, deps/dt;
  3. between the first and the last zero crossing of eps: the face-flux capillary work of the exact curvature and of
     the error, as rates -W/(4 int E_k dt), and the error rate per bin: nn = |n . n_f| (4 bins), |mu| (5 bins),
     direction of the motion (out, in), |alpha_N - alpha_P| (4 bins), signed distance of the face centre in cells
     (-1..-0.5, -0.5..0, 0..0.5, 0.5..1); with the mean and the rms of dk R in each bin.
"""
import csv, sys
import numpy as np
trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

def load(f):
    rows = list(csv.DictReader(open(f)))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}

H_CELL = 0.006/80          # the cell size of the printed column distRms/h; --h=<value> for another mesh
OMEGA0 = 764.6             # Lamb's angular frequency of the printed damping of cv; --omega0=<value> for another case
for spec in sys.argv[1:]:
    if spec.startswith("--h="):
        H_CELL = float(spec[4:]); continue
    if spec.startswith("--omega0="):
        OMEGA0 = float(spec[9:]); continue
    name, folder = spec.split("=", 1)
    b = load(folder + "/keBudget.csv"); e = load(folder + "/kappaError.csv")
    assert np.allclose(b["TIME"], e["TIME"])
    t = b["TIME"]
    R = (3*b["Vw"]/(4*np.pi))**(1/3.0)
    eps = 5*b["Q20"]/(4*np.pi*R**5)
    de = np.gradient(eps, t)
    h = H_CELL
    print(f"== {name}: {len(t)} times; check P_ex + P_err = P_sigma,face: max rel. difference "
          f"{np.max(abs(e['PexFace']+e['PerrFace']-b['PsigmaFace']))/np.max(abs(b['PsigmaFace'])):.1e}")
    print("   t (ms)    eps    a1/R    dkMean R  dkRms R   dk2 R    dk4 R   k2 R(deliv)  distRms/h")
    for i in range(0, len(t), 12):
        print(f"   {t[i]*1e3:6.2f} {eps[i]:+.4f} {e['a1'][i]/R[i]:.4f}  {e['dkMean'][i]*R[i]:+.4f}  {e['dkRms'][i]*R[i]:.4f}  "
              f"{e['dk2'][i]*R[i]:+.4f}  {e['dk4'][i]*R[i]:+.4f}   {abs(b['k2'][i])*R[i]*np.sign(b['k2'][i]*b['k0'][i]):+.4f}     {e['distRms'][i]/h:.3f}")
    A = np.c_[np.ones_like(t), abs(eps-eps[0]), abs(eps), t]
    c, *_ = np.linalg.lstsq(A, e["dkRms"]*R, rcond=None)
    print(f"   dkRms R = {c[0]:.4f} + {c[1]:.3f} |eps - eps0| + {c[2]:.3f} |eps| + {c[3]:.2f} t")
    A = np.c_[np.ones_like(t), eps, eps-eps[0], de, eps**2]
    c, *_ = np.linalg.lstsq(A[:, [0, 1, 3, 4]], e["dk2"]*R, rcond=None)
    print(f"   dk2 R = {c[0]:+.4f} {c[1]:+.4f} eps {c[2]:+.3e} deps/dt {c[3]:+.3f} eps^2   (exact stiffness 4 eps: "
          f"relative stiffness error {c[1]/4:+.3f}; damping omega0^2 cv/8 = {OMEGA0**2*c[2]/8:+.2f} 1/s)")
    zc = np.where(eps[:-1]*eps[1:] < 0)[0]
    zc = [j if abs(eps[j]) < abs(eps[j+1]) else j+1 for j in zc]
    s = slice(zc[0], zc[-1]+1)
    iEk = trapz(b["Ek"][s], t[s])
    rate = lambda y: -trapz(y[s], t[s])/(4*iEk)
    print(f"   between zero crossings {t[zc[0]]*1e3:.2f} and {t[zc[-1]]*1e3:.2f} ms, rates in 1/s: face-flux work of the exact "
          f"curvature {rate(e['PexFace']):+.2f}, of the error {rate(e['PerrFace']):+.2f} (its P0, P2, P4 part {rate(e['PerrSmooth']):+.2f})")
    for lab, key, n, names in [("nn = |n.n_f|", "NN", 4, ["0-.25", ".25-.5", ".5-.75", ".75-1"]),
                               ("|mu|", "MU", 5, ["0-.2", ".2-.4", ".4-.6", ".6-.8", ".8-1"]),
                               ("motion", "DIR", 2, ["out", "in"]),
                               ("|dAlpha|", "DA", 4, ["0-.25", ".25-.5", ".5-.75", ".75-1"]),
                               ("distance/h", "DS", 4, ["-1..-.5", "-.5..0", "0...5", ".5..1"])]:
        print(f"   by {lab}: " + "; ".join(
            f"{names[j]}: rate {rate(e[f'Perr{key}{j}']):+.2f}, weight {np.mean(e[f'w{key}{j}'][s]/e['wSum'][s]):.2f}, "
            f"mean {np.mean(e[f'dk{key}{j}'][s]*R[s]):+.4f}, rms {np.mean(e[f'rms{key}{j}'][s]*R[s]):.4f}" for j in range(n)))
    # per half period
    print("   per half period, rates: exact curvature, error, error smooth part; and mean dkRms R:")
    for a, c2 in zip(zc[:-1], zc[1:]):
        ss = slice(a, c2+1); ie = trapz(b["Ek"][ss], t[ss])
        r = lambda y: -trapz(y[ss], t[ss])/(4*ie)
        print(f"     {t[a]*1e3:6.2f}-{t[c2]*1e3:6.2f} ms: {r(e['PexFace']):+7.2f} {r(e['PerrFace']):+7.2f} {r(e['PerrSmooth']):+7.2f}   {np.mean(e['dkRms'][ss]*R[ss]):.4f}")
