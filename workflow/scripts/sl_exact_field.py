#!/usr/bin/env python3
"""Error of the level-set field of a reversed prescribed flow against the EXACT field, at
every written time (also T/2, where the reversal cancels nothing).

    sl_exact_field.py <case> [--ds 0.005]      writes <case>/exactError.csv, one row per time
    sl_exact_field.py --self-test

EXACT FIELD. The prescribed velocity is v(x, t) = v0(x) cos(pi t / T) (velocityModel::
oscillationFactor, tau = endTime), so that the flow map over [0, t] is the flow of the
steady field v0 over the pseudo-time s(t) = (T / pi) sin(pi t / T). The level-set
function is constant along the characteristics:

    phi_e(x, t) = phi_0(X),   dX/ds = -v0(X) from X(0) = x to s(t)   (classical RK4, step ds).

v0: deformation3D and shear3D of src/leiaLevelSet/velocityModel/prescribedVelocityModels.C
(the case name selects it). phi_0: the profile of sl_grad_error.py (quadraticSphere or
signedDistance, centre and radius from system/fvSolution).

MEASURES per time, on the uniform mesh of N^3 cubes (cell order as in sl_grad_error.py):
  thickness classes of the exact phase P = {phi_e < 0}: S1 = the cells of P whose 26
      neighbours are all in P (the phase is at least 3 cells thick there), S2 = the same
      for S1; THIN = P without S1. Columns VOL_E (cells of P times h^3), THIN_FRAC =
      |THIN| / |P|, S2_FRAC.
  wrong sign: N_LOST (phi > 0 in P), N_SPUR (phi < 0 outside P); NEAR_THIN_FRAC = the
      share of both that lies in THIN or within 2 cells of it.
  VOL_NUM = cells with phi < 0 times h^3.
  displacement delta = |phi - phi_e| / (|g_e| h), g_e = the fit gradient of the exact
      field, over the interface cells I = {|phi_e| < |g_e| h}: mean and root mean square,
      for all of I, for I_RES (not within 2 cells of THIN) and for I_THIN (the rest).
  gradient: e = |g - g_e| / |g_e| over the same three sets (mean).
"""
import json, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G


def v0_deformation(X):
    x, y, z = X; pi = np.pi
    return np.stack([2*np.sin(2*pi*y)*np.sin(pi*x)**2*np.sin(2*pi*z),
                     -np.sin(2*pi*x)*np.sin(pi*y)**2*np.sin(2*pi*z),
                     -np.sin(2*pi*x)*np.sin(2*pi*y)*np.sin(pi*z)**2])


def v0_shear(X, R=0.5, Umax=1.0, x0=0.5, y0=0.5):
    x, y, z = X; pi = np.pi
    r = np.sqrt((x - x0)**2 + (y - y0)**2)
    return np.stack([np.sin(2*pi*y)*np.sin(pi*x)**2, -np.sin(2*pi*x)*np.sin(pi*y)**2,
                     Umax*(1 - r/R)**2])


def trace_back(X, v0, s, ds):
    """X(s) of dX/ds = -v0(X), classical RK4 with n = ceil(s/ds) equal steps."""
    n = max(1, int(np.ceil(abs(s)/ds))); d = -s/n
    for _ in range(n):
        k1 = v0(X); k2 = v0(X + 0.5*d*k1); k3 = v0(X + 0.5*d*k2); k4 = v0(X + d*k3)
        X = X + (d/6.0)*(k1 + 2*k2 + 2*k3 + k4)
    return X


def exact_field(N, t, T, v0, profile, c, R, ds):
    h = 1.0/N; x = (np.arange(N) + 0.5)*h
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
    P0 = trace_back(np.stack([X, Y, Z]), v0, (T/np.pi)*np.sin(np.pi*t/T), ds)
    pe, _, _ = G.exact(profile, P0, c, R)
    return pe


def erode(m):
    """Cells of m whose 26 neighbours are all in m (the domain boundary counts as outside)."""
    p = np.pad(m, 1, constant_values=False); out = np.ones_like(m)
    for dz in (0, 1, 2):
        for dy in (0, 1, 2):
            for dx in (0, 1, 2):
                out &= p[dz:dz + m.shape[0], dy:dy + m.shape[1], dx:dx + m.shape[2]]
    return out


def dilate(m):
    return ~erode(~np.pad(m, 1, constant_values=False))[1:-1, 1:-1, 1:-1]


def measures(psi, pe):
    N = psi.shape[0]; h = 1.0/N
    P = pe < 0; S1 = erode(P); S2 = erode(S1); thin = P & ~S1
    near = dilate(dilate(thin))
    lost = (psi > 0) & P; spur = (psi < 0) & ~P; wrong = lost | spur
    ge, ok = G.fit_gradient(pe, h); g, _ = G.fit_gradient(psi, h)
    gn = np.sqrt((ge**2).sum(0))
    I = (np.abs(pe) < gn*h) & ok
    delta = np.abs(psi - pe)/np.maximum(gn, 1e-300)/h
    e = np.sqrt(((g - ge)**2).sum(0))/np.maximum(gn, 1e-300)
    sets = {"": I, "_RES": I & ~near, "_THIN": I & near}
    out = {"H": h, "VOL_E": P.sum()*h**3, "VOL_NUM": (psi < 0).sum()*h**3,
           "THIN_FRAC": thin.sum()/max(P.sum(), 1), "S2_FRAC": S2.sum()/max(P.sum(), 1),
           "N_LOST": int(lost.sum()), "N_SPUR": int(spur.sum()),
           "NEAR_THIN_FRAC": (wrong & near).sum()/max(wrong.sum(), 1)}
    for k, m in sets.items():
        out["N_I" + k] = int(m.sum())
        out["DELTA_L1" + k] = float(delta[m].mean()) if m.any() else float("nan")
        out["DELTA_L2" + k] = float(np.sqrt((delta[m]**2).mean())) if m.any() else float("nan")
        out["EGRAD_L1" + k] = float(e[m].mean()) if m.any() else float("nan")
    return out


def main():
    if sys.argv[1] == "--self-test":
        return self_test()
    case = sys.argv[1].rstrip("/")
    ds = float(sys.argv[sys.argv.index("--ds") + 1]) if "--ds" in sys.argv else 0.005
    name = os.path.basename(case)
    v0 = v0_deformation if "deformation" in name.lower() else v0_shear if "shear" in name.lower() else None
    if v0 is None:
        raise SystemExit(f"sl_exact_field: no velocity for the case {name}")
    profile = str(G.find_token(json.load(open(f"{case}/case_params.json")), "PROFILE"))
    fs = open(f"{case}/system/fvSolution").read()
    c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float)
    R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    times = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d)
                    and os.path.exists(f"{case}/{d}/psi")], key=float)
    T = float(times[-1]); rows = []
    for t in times:
        v = G.read_scalar(f"{case}/{t}/psi"); N = round(len(v)**(1/3))
        assert N**3 == len(v)
        psi = v.reshape(N, N, N)
        pe = exact_field(N, float(t), T, v0, profile, c, R, ds)
        m = measures(psi, pe); m["TIME"] = float(t); m["PROFILE"] = profile; rows.append(m)
        np.save(f"{case}/exact_psi_{t}.npy", pe.astype(np.float64))
    names = ["TIME", "PROFILE"] + [k for k in rows[0] if k not in ("TIME", "PROFILE")]
    with open(f"{case}/exactError.csv", "w") as f:
        f.write(",".join(names) + "\n")
        for m in rows:
            f.write(",".join(m[k] if isinstance(m[k], str) else repr(float(m[k])) for k in names) + "\n")
    print(open(f"{case}/exactError.csv").read().strip())


def self_test():
    c = np.array([0.35, 0.35, 0.35]); R = 0.15; N = 24; T = 3.0
    h = 1.0/N; x = (np.arange(N) + 0.5)*h
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij"); X0 = np.stack([X, Y, Z])
    for v0 in (v0_deformation, v0_shear):
        s = (T/np.pi)*np.sin(np.pi*1.5/T)
        back = trace_back(X0, v0, s, 0.005); fwd = trace_back(back, v0, -s, 0.005)
        assert np.abs(fwd - X0).max() < 1e-8, np.abs(fwd - X0).max()          # reversibility
        assert np.abs(trace_back(X0, v0, s, 0.0025) - back).max() < 1e-7      # step halving
    # at t = T the pseudo-time is zero: the exact field is the initial profile
    pe = exact_field(N, T, T, v0_deformation, "quadraticSphere", c, R, 0.005)
    p0, _, _ = G.exact("quadraticSphere", X0, c, R)
    assert np.abs(pe - p0).max() < 1e-12
    m = measures(p0, p0)
    assert m["N_LOST"] == 0 and m["N_SPUR"] == 0 and m["DELTA_L1"] == 0.0 and m["EGRAD_L1"] < 1e-12
    assert 0.0 < m["THIN_FRAC"] < 1.0 and abs(m["VOL_E"] - 4/3*np.pi*R**3) < 0.1*4/3*np.pi*R**3
    # erosion and dilation
    b = np.zeros((9, 9, 9), bool); b[2:7, 2:7, 2:7] = True
    assert erode(b).sum() == 27 and dilate(erode(b)).sum() == 125
    print("SELF-TEST PASS: reversibility, step halving, t = T, measures, erosion")


if __name__ == "__main__":
    main()
