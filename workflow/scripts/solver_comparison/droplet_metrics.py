#!/usr/bin/env python3
"""The error metrics of the three-solver droplet comparison (STATUS.md 11.49 item 88), one definition for every solver.

Input: the cell values of the volume fraction alpha, the velocity U and the pressure p on the uniform N^3 mesh of the
box [0, L]^3, about every 0.1 ms: from the snapshots of cases/basilisk/droplet3D/droplet3D.c or from the decomposed
binary fields of an OpenFOAM run (p = p_rgh, no gravity). No metric is taken from a solver's own log.
R = 1 mm, U0 = 0 or (0.05, 0, 0) m/s, c0 the initial centre, h = L/N, V the cell volume.

Per snapshot (series.csv):
  uMax, uL2     max |U - U0|; sqrt(sum |U - U0|^2 V/L^3), m/s
  dp            mean p over the cells with r < R - 2h (from the moving exact centre) minus mean p over r > R + 2h, Pa
  volErr        V_liq/V_exact - 1, V_exact = 4/3 pi R^3;   volDrift  V_liq/V_liq(0) - 1
  shape         sum |alpha - alpha_ex| V/(4 pi R^2), m: the mean distance between the surfaces; alpha_ex is the volume
                fraction of the exact sphere of the liquid's own volume, centred at its own centroid (shape alone; the
                solvers cut the initial sphere with linear pieces and start 0.4 to 0.5 % below V_exact, volErr)
  shapePos      the same with the sphere at c0 + U0 t (shape and position)
  centroid      |centroid of the liquid - c0 - U0 t|, m
  eps           5 M2/(4 pi R^5), M2 = sum alpha (x^2 - (y^2 + z^2)/2) V about the centroid: the l = 2 amplitude relative
                to R, to first order
  ek            sum 1/2 rho |U|^2 V, rho = alpha rho_w + (1 - alpha) rho_a, J
alpha_ex: the height of the sphere above 16 x 16 Gauss points of the cell face normal to the largest component of the
radius, clipped to the cell (exact in one direction).

Oscillating cases: peaks of ek with a parabola through the largest sample and its two neighbours, a peak being the
maximum over +-0.3 ms; rate(i, j) = ln(E_i/E_j)/(2 (t_j - t_i)) as in ke_peaks_rate.py; the period is twice the mean
distance of the peaks. References: Lamb 5.0 1/s and 8.2325 ms.

Usage: droplet_metrics.py <run dir> [<run dir> ...]    (reads wall.txt for arm, case, N and L; writes series.csv,
metrics.json into each run dir and prints one line)
"""
import glob, json, os, re, sys
import numpy as np

R, U0, SIGMA, RW, RA = 1e-3, 0.05, 0.07274, 998.2, 1.19
VEX = 4/3*np.pi*R**3
GX, GW = np.polynomial.legendre.leggauss(16)
GX, GW = GX/2, GW/2


def alpha_exact(C, h, c, R):
    """The volume fraction of the sphere (radius R, centre c) in the cells with centres C and edge h."""
    d = np.abs(C - c)
    r = np.sqrt((d**2).sum(1))
    a = (r < R).astype(float)
    m = np.nonzero(np.abs(r - R) < 0.9*h)[0]          # half diagonal 0.866 h
    D = np.sort(d[m], axis=1)                         # the largest component last; the sphere is symmetric
    X = D[:, 0, None, None] + h*GX[None, :, None]
    Y = D[:, 1, None, None] + h*GX[None, None, :]
    q = R*R - X**2 - Y**2
    s = np.sqrt(np.maximum(q, 0))
    lo, hi = (D[:, 2] - h/2)[:, None, None], (D[:, 2] + h/2)[:, None, None]
    ln = np.clip(np.minimum(hi, s) - np.maximum(lo, -s), 0, None)*(q > 0)
    a[m] = (ln*GW[None, :, None]*GW[None, None, :]).sum((1, 2))/h
    return a


def foam_field(path, n):
    """The internal field of an OpenFOAM file, ascii or binary (float64)."""
    b = open(path, "rb").read()
    i = b.index(b"internalField")
    head = b[i:i + 120]
    k = 3 if b"volVectorField" in b[:i] else 1
    if b"nonuniform" not in head:
        v = re.search(rb"uniform\s+\(?([^;)]*)\)?;", head).group(1).split()
        return np.tile(np.array(v, float), (n, 1)).squeeze()
    s = b.index(b"(", b.index(b"List<", i)) + 1
    if b"binary" in b[:i]:
        v = np.frombuffer(b, "<f8", n*k, s)
    else:
        v = np.array(b[s:b.index(b"\n)\n", s)].replace(b"(", b" ").replace(b")", b" ").split(), float)
    return v.reshape(n, k).squeeze()


def foam_labels(path):
    b = open(path, "rb").read()
    m = re.search(rb"\n(\d+)\s*\(", b[b.index(b"}"):])
    n = int(m.group(1)); s = b.index(b"}") + m.end()
    if b"binary" in b[:b.index(b"}")]:
        return np.frombuffer(b, "<i4", n, s)
    return np.array(b[s:b.index(b")", s)].split(), int)


def snapshots(d, N):
    f = os.path.join(d, "snap_times.csv")
    if os.path.exists(f):
        for row in open(f):
            k, t = row.split(",")
            v = np.fromfile(os.path.join(d, "snap_%05d.bin" % int(k))).reshape(-1, 5)
            yield float(t), v[:, 0], v[:, 1:4], v[:, 4]
        return
    P = sorted(glob.glob(os.path.join(d, "processor[0-9]*")))
    A = [foam_labels(os.path.join(p, "constant/polyMesh/cellProcAddressing")) for p in P]
    T = sorted((t for t in os.listdir(P[0]) if re.fullmatch(r"[0-9.e+-]+", t)), key=float)
    for t in T:
        g = dict()
        for name, k in (("alpha.water", 1), ("U", 3), ("p_rgh", 1)):
            v = np.empty((N**3, k)).squeeze()
            for p, a in zip(P, A):
                v[a] = foam_field(os.path.join(p, t, name), len(a))
            g[name] = v
        yield float(t), g["alpha.water"], g["U"], g["p_rgh"]


def analyse(d):
    w = dict(re.findall(r"(\w+)=(\S+)", open(os.path.join(d, "wall.txt")).read()))
    N, L, case = int(w["N"]), float(w["L"]), w["case"]
    h = L/N; V = h**3
    g = (np.arange(N) + 0.5)*h
    C = np.stack([np.tile(g, N*N), np.tile(np.repeat(g, N), N), np.repeat(g, N*N)], 1)   # x fastest
    c0 = np.array([1.875e-3*L/4.8e-3 if case == "trans" else L/2, L/2, L/2])
    u0 = np.array([U0 if case == "trans" else 0, 0, 0])
    S = []
    for t, a, U, p in snapshots(d, N):
        ce = c0 + u0*t
        r = np.sqrt(((C - ce)**2).sum(1))
        du2 = ((U - u0)**2).sum(1)
        vol = a.sum()*V
        cg = (a[:, None]*C).sum(0)*V/vol
        X = C - cg
        rv = (3*vol/(4*np.pi))**(1/3)
        S.append(dict(t=t, uMax=np.sqrt(du2.max()), uL2=np.sqrt(du2.mean()),
                      dp=p[r < R - 2*h].mean() - p[r > R + 2*h].mean(), volErr=vol/VEX - 1, vol=vol,
                      shape=np.abs(a - alpha_exact(C, h, cg, rv)).sum()*V/(4*np.pi*R**2),
                      shapePos=np.abs(a - alpha_exact(C, h, ce, rv)).sum()*V/(4*np.pi*R**2),
                      centroid=np.sqrt(((cg - ce)**2).sum()),
                      eps=5*(a*(X[:, 0]**2 - (X[:, 1]**2 + X[:, 2]**2)/2)).sum()*V/(4*np.pi*R**5),
                      ek=0.5*((a*RW + (1 - a)*RA)*(U**2).sum(1)).sum()*V))
    s = {k: np.array([x[k] for x in S]) for k in S[0]}
    s["volDrift"] = s["vol"]/s["vol"][0] - 1
    np.savetxt(os.path.join(d, "series.csv"), np.stack(list(s.values()), 1), delimiter=",", header=",".join(s),
               comments="", fmt="%.8e")
    t = s["t"]; q = t > 0.5*t[-1]                                                    # second half of the run
    m = dict(arm=w["arm"], case=case, N=N, L=L, R_h=R/h, samples=len(t), tEnd=t[-1],
             uMax_max=s["uMax"][1:].max(), uMax_end=s["uMax"][-1], uMax_late=s["uMax"][q].mean(),
             uL2_max=s["uL2"][1:].max(), uL2_end=s["uL2"][-1], uL2_late=s["uL2"][q].mean(),
             dpErr_late=abs(s["dp"][q].mean()/(2*SIGMA/R) - 1), volErr0=s["volErr"][0],
             volDrift_max=np.abs(s["volDrift"]).max(), shape0=s["shape"][0], shape_max=s["shape"].max(),
             shape_end=s["shape"][-1], shapePos_end=s["shapePos"][-1], centroid_end=s["centroid"][-1])
    if case.startswith("osc"):
        e, n = s["ek"], max(1, int(round(3e-4/np.median(np.diff(t)))))
        pk = []
        for i in range(n, len(e) - n):
            if e[i] == e[i - n:i + n + 1].max():
                a2, a1, a0 = np.polyfit(t[i - 1:i + 2] - t[i], e[i - 1:i + 2]/e[i], 2)
                pk.append((t[i] - a1/(2*a2), e[i]*(a0 - a1*a1/(4*a2))))
        rate = lambda i, j: float(np.log(pk[i][1]/pk[j][1])/(2*(pk[j][0] - pk[i][0])))
        m["peaks_nJ"] = [round(x[1]*1e9, 4) for x in pk]; m["peaks_ms"] = [round(x[0]*1e3, 4) for x in pk]
        if len(pk) >= 3: m["rate13"] = rate(0, 2)
        if len(pk) >= 6: m["rate16"] = rate(0, 5)
        if len(pk) >= 2: m["period_ms"] = 2e3*(pk[-1][0] - pk[0][0])/(len(pk) - 1)
        z = [t[i] - s["eps"][i]*(t[i + 1] - t[i])/(s["eps"][i + 1] - s["eps"][i])
             for i in range(len(t) - 1) if s["eps"][i]*s["eps"][i + 1] < 0]
        if len(z) >= 2: m["period_cross_ms"] = 2e3*(z[-1] - z[0])/(len(z) - 1)
    json.dump(m, open(os.path.join(d, "metrics.json"), "w"), indent=1, default=float)
    print(json.dumps(m, default=float))


for d in sys.argv[1:]:
    analyse(d)
