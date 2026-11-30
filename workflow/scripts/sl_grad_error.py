#!/usr/bin/env python3
"""Error of the gradient of the level-set function against the EXACT gradient, for a case
whose exact field at the last written time is the initial sphere (reversed flows at t = T).

    sl_grad_error.py <case>            writes <case>/gradError.csv
    sl_grad_error.py --self-test

WHY (supervisor, 2026-12-01). The metric of gradPsiErrorCSV, | |grad psi| - 1 |, is an
error only for a signed distance. The level-set function of the pre-print is not a
distance, so the error is formed against the exact gradient:

    e_c = | g_c - grad psi_e(x_c) | / | grad psi_e(x_c) |,

    g_c = the gradient of the quadratic fit of cell c (the first three coefficients of the
          anchored weighted least-squares quadratic on the 26 point neighbours, weights
          1/|d|^2, the fit of cubicLatticeQuadraticWeightedLeastSquares), evaluated here
          from the written field psi,
    psi_e = the initial profile: quadraticSphere (|x - c|^2 - R^2)/(2 R), gradient
          (x - c)/R; signedDistance |x - c| - R, gradient (x - c)/|x - c|.

Norms over the interface cells I = {c : | |x_c - c| - R | < h}: E_L1 = mean(e),
E_L2 = sqrt(mean(e^2)). No maximum norm. The same norms of |psi - psi_e|/h are written as
EPSI_*. The columns E0_* and EPSI0_* are the same errors of the field at time 0: E0 is the
truncation error of the fit gradient on the exact field (zero for the quadratic profile),
and EPSI0 checks the reading of the case (cell order, centre, radius, profile).

INPUT. A uniform mesh of N^3 cubes on the unit cube from one blockMesh block, so that
cell i + N (j + N k) has the centre ((i + 1/2) h, (j + 1/2) h, (k + 1/2) h); the script
stops if the field at time 0 does not equal the exact profile at these centres within
1e-8 h (the fields are written with 12 digits). <case>/case_params.json gives PROFILE;
system/fvSolution gives the first `center (...)` and `radius`. The cells of the first
layer at the domain boundary have no complete stencil and are left out; the script stops
if an interface cell is one of them.

PRE-REGISTERED READ-OUT (2026-12-01, before the first run on the ladder studies
paperShearUnitCube3D and paperDeformationUnitCube3D, N = 32, 64, 128):
  G1  E0_L1 of the quadratic arm is below 1e-8 on every rung (the fit gradient is exact
      for a quadratic field; this also checks the script).
  G2  shear flow, both arms: the order of E_L1 between N = 64 and N = 128 is >= 1.8.
  G3  deformation flow, both arms: the order of E_L1 between N = 64 and N = 128 is below
      1.5 (the same under-resolution as in the shape error).
  FALSIFIED: G2 if an order is below 1.5 (the gradient does not converge where the shape
  does); G3 is a prediction, and an order >= 1.8 falsifies the statement that the
  gradient follows the shape error in this flow.

RESULT (MEASURED 2026-12-01, FE host, image, fields of the runs of 92d8b077; N = 32, 64,
128). E_L1 at T, shear: quadratic 3.65e-2, 5.26e-3, 6.62e-4 (orders 2.79, 2.99);
distance 9.64e-2, 2.73e-2, 4.07e-3 (orders 1.82, 2.75). Deformation: quadratic 4.76e-1,
3.36e-1, 2.14e-1 (orders 0.50, 0.65); distance 3.16e-1, 1.95e-1, 1.16e-1 (orders 0.69,
0.75); E_L2 of the quadratic arm does not fall (6.63e-1, 7.51e-1, 7.57e-1).
G1 PASS (E0_L1 <= 7.1e-13; the field at time 0 equals the exact profile within 6.4e-10 h).
G2 PASS. G3 PASS: the gradient does not converge in the deformation flow on these meshes.
"""
import itertools, json, os, re, sys
import numpy as np


def basis(s):
    s = np.atleast_2d(np.asarray(s, float))
    return np.stack([s[:, 0], s[:, 1], s[:, 2], .5*s[:, 0]**2, .5*s[:, 1]**2, .5*s[:, 2]**2,
                     s[:, 0]*s[:, 1], s[:, 0]*s[:, 2], s[:, 1]*s[:, 2]], axis=1)


def gradient_stencil():
    """Offsets (26 x 3, in cell sizes) and the 3 x 26 matrix G with
    g_c = (1/h) sum_m G[:, m] (psi_m - psi_c)."""
    offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=3) if any(o)], float)
    w = 1.0/np.sum(offs**2, axis=1)
    B = basis(offs)
    A = np.linalg.solve((B*w[:, None]).T @ B, (B*w[:, None]).T)      # 9 x 26
    return offs.astype(int), A[:3]


def fit_gradient(psi, h):
    """psi[k, j, i] on N^3 cells; returns g[3, k, j, i] and the mask of the cells with a
    complete stencil."""
    offs, G = gradient_stencil()
    g = np.zeros((3,) + psi.shape)
    for (ox, oy, oz), col in zip(offs, G.T):
        d = np.roll(psi, shift=(-oz, -oy, -ox), axis=(0, 1, 2)) - psi
        for a in range(3):
            if col[a] != 0.0:
                g[a] += col[a]*d
    ok = np.zeros(psi.shape, bool); ok[1:-1, 1:-1, 1:-1] = True
    return g/h, ok


def exact(profile, X, c, R):
    """psi_e and grad psi_e at the points X[3, ...]."""
    d = X - c.reshape(3, 1, 1, 1); r = np.sqrt((d**2).sum(axis=0))
    if profile == "quadraticSphere":
        return (r*r - R*R)/(2*R), d/R, r
    if profile == "signedDistance":
        return r - R, d/np.maximum(r, 1e-300), r
    raise SystemExit(f"sl_grad_error: profile {profile} has no exact gradient here")


def errors(psi, profile, c, R):
    N = psi.shape[0]; h = 1.0/N
    x = (np.arange(N) + 0.5)*h
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
    pe, ge, r = exact(profile, np.stack([X, Y, Z]), c, R)
    g, ok = fit_gradient(psi, h)
    I = np.abs(r - R) < h
    if (I & ~ok).any():
        raise SystemExit("sl_grad_error: an interface cell has no complete stencil")
    e = np.sqrt(((g - ge)**2).sum(axis=0))/np.sqrt((ge**2).sum(axis=0))
    ep = np.abs(psi - pe)/h
    l1 = lambda v: float(v[I].mean()); l2 = lambda v: float(np.sqrt((v[I]**2).mean()))
    return {"H": h, "N_INTERFACE": int(I.sum()), "E_L1": l1(e), "E_L2": l2(e),
            "EPSI_L1": l1(ep), "EPSI_L2": l2(ep), "EPSI_ALL_MAX": float(ep.max())}


def read_scalar(path):
    s = open(path).read(); b = s[s.index("internalField"):]
    m = re.search(r"nonuniform\s+List<scalar>\s*(\d+)\s*\(", b); n = int(m.group(1))
    v = np.array(b[m.end():b.index(")", m.end())].split(), dtype=float)
    assert len(v) == n, (path, len(v), n)
    return v


def find_token(obj, key):
    if isinstance(obj, dict):
        if key in obj and not isinstance(obj[key], (dict, list)):
            return obj[key]
        for v in obj.values():
            r = find_token(v, key)
            if r is not None:
                return r
    elif isinstance(obj, list):
        for v in obj:
            r = find_token(v, key)
            if r is not None:
                return r
    return None


def main():
    if sys.argv[1] == "--self-test":
        return self_test()
    case = sys.argv[1]
    profile = str(find_token(json.load(open(f"{case}/case_params.json")), "PROFILE"))
    fs = open(f"{case}/system/fvSolution").read()
    c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float)
    R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    times = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d)], key=float)
    out = {}
    for tag, t in (("0", times[0]), ("T", times[-1])):
        v = read_scalar(f"{case}/{t}/psi"); N = round(len(v)**(1/3))
        assert N**3 == len(v), f"{len(v)} cells: not a cube of cells"
        out[tag] = errors(v.reshape(N, N, N), profile, c, R); out[tag]["TIME"] = float(t)
    if float(times[0]) != 0.0 or out["0"]["EPSI_ALL_MAX"] > 1e-8:
        raise SystemExit(f"sl_grad_error: the field at time {times[0]} is not the exact "
                         f"{profile} (largest error {out['0']['EPSI_ALL_MAX']:.3e} h): "
                         "wrong cell order, centre, radius or profile")
    a, b = out["0"], out["T"]
    names = ["TIME", "H", "N_INTERFACE", "PROFILE", "CX", "CY", "CZ", "R", "E0_L1", "E0_L2",
             "EPSI0_ALL_MAX", "E_L1", "E_L2", "EPSI_L1", "EPSI_L2"]
    row = [b["TIME"], b["H"], b["N_INTERFACE"], profile, c[0], c[1], c[2], R, a["E_L1"],
           a["E_L2"], a["EPSI_ALL_MAX"], b["E_L1"], b["E_L2"], b["EPSI_L1"], b["EPSI_L2"]]
    with open(f"{case}/gradError.csv", "w") as f:
        f.write(",".join(names) + "\n")
        f.write(",".join(x if isinstance(x, str) else repr(float(x)) if not isinstance(x, int)
                         else str(x) for x in row) + "\n")
    print(open(f"{case}/gradError.csv").read().strip())


def self_test():
    c = np.array([0.35, 0.75, 0.25]); R = 0.15; res = {}
    for prof in ("quadraticSphere", "signedDistance"):
        for N in (32, 64):
            h = 1.0/N; x = (np.arange(N) + 0.5)*h
            Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
            pe, _, _ = exact(prof, np.stack([X, Y, Z]), c, R)
            res[(prof, N)] = errors(pe, prof, c, R)
    q = max(res[("quadraticSphere", N)]["E_L1"] for N in (32, 64))
    o = np.log2(res[("signedDistance", 32)]["E_L1"]/res[("signedDistance", 64)]["E_L1"])
    assert q < 1e-11, q
    assert 1.7 < o < 2.3, o
    # a quadratic field shifted by 0.3 h along x: its gradient differs by 0.3 h/R, and
    # |grad psi_e| = r/R, so that e_c = 0.3 h/r_c in every cell
    N = 32; h = 1.0/N; x = (np.arange(N) + 0.5)*h
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
    pe, _, _ = exact("quadraticSphere", np.stack([X - 0.3*h, Y, Z]), c, R)
    _, _, r = exact("quadraticSphere", np.stack([X, Y, Z]), c, R)
    s = errors(pe, "quadraticSphere", c, R)["E_L1"]
    ref = float((0.3*h/r[np.abs(r - R) < h]).mean())
    assert abs(s - ref) < 1e-11, (s, ref)
    print(f"SELF-TEST PASS: quadratic exact ({q:.1e}), distance order {o:.2f}, "
          f"shifted quadratic {s:.6e} = mean(0.3 h/r)")


if __name__ == "__main__":
    main()
