#!/usr/bin/env python3
"""Where the grid-scale defect of psi next to the interface is, per stored state (STATUS 11.49 item 68, 2026-12-25).
Uniform cubic mesh of n^3 cells in a box of side L, drop centre in the box centre, mode axis x. Serial fields.

  python3 sl_psi_defect_locate.py <case> <time> [<time> ...] [--n 80] [--L 0.006] [--R 1e-3] [--elements] [--worst K] [--track x,y,z] [--ucase <case>]

DEFINITIONS (fixed before the read-out).
  roughness of a cell   rho_c = (psi_c - Q_c(x_c)) / (|g_c| h), with Q_c the UNANCHORED, unweighted least-squares
                        quadric of the 27 lattice values around c. The stencil is zero for every cubic polynomial, so
                        rho_c of a smooth field is O(h^3 psi''''/|g|); it is the displacement of the level set in the
                        cell, in cells, that no quadric of the 27 values explains.
  layer of a cell       from d = psi_c/|g_c| in cells (g_c: the production fit), liquid negative:
                        L3 [-3.5,-2.5) L2 [-2.5,-1.5) L1 [-1.5,-0.5) Im [-0.5,0) Ip [0,0.5) G1 [0.5,1.5) G2 G3.
  position class        five bins of |cos(theta)| = |x|/|x_c| of width 0.2 (equal areas of the sphere): bin 0 is the
                        equator, bin 4 the poles; the nodal circle of P2 (0.577) is in bin 2, the largest tangential
                        velocity of the mode (0.707) in bin 3.
  orientation class     from the largest component m of the unit normal: face (m > 0.9), edge (0.65 to 0.9),
                        corner (m < 0.65).
  position residual     the radius of the closest point of the cells that hold their own closest point, minus its
                        least-squares fit with 1, P2, P4, P6 (of cos(theta)), the cubic harmonics K4 and K6 and
                        P2 K4; in cells. It is the part of the interface POSITION at grid scale.
  curvature residual    kappa R of the same cells minus its fit with 1, P2, P4 (the read-out of item 67), and minus
                        the fit with the seven functions above.
  velocity roughness    the same 27-point stencil on each component of U, as a vector size in m/s.

Printed per time, one line per key (numbers only, for a table):
  ROUGH   t  rms rho x 1e3 of L3 L2 L1 Im Ip G1 G2 G3
  GPROF   t  the mean of ln|g| (production fit gradient) of the cells of the position bins 2 and 3 per layer
             L3 ... G3, minus the mean of L3; then the standard deviation of ln|g| per layer
  RSHARE  t  side(liq = Im + L1 | gas = Ip + G1)  share of sum(rho^2) in the five position bins | face edge corner
  CELLS   t  side  share of the cells in the same eight classes
  KRES    t  kind  rms (1,P2,P4)  rms (seven functions)  share of the squared residual in the five position bins
  POS     t  rms of the position residual x 1e3 (cells), share in the five position bins
  ALPHA   t  share of the own cells with min(alpha, 1 - alpha) < 0.1, their share of the squared curvature residual
  UROUGH  t  rms |r_U| of L1 Im Ip G1 (m/s), rms |U| of the same cells
  WORSTP  t  (with --worst K) the K own cells with the largest position residual: residual x 1e3 (cells), x/R,
             distance d (cells), unit normal, curvature residual (seven functions), roughness x 1e3
  TAIL    t  side  share of sum(rho^2) of the side that the 1 % of its cells with the largest |rho| hold
  TRACK   t  (with --track x,y,z in units of R) the cell that holds this point: roughness x 1e3, distance d
             (cells), |U| (m/s) if stored
  SRC     t  the kinematic source of the roughness, S_c = -Rs[u . g]_c / (|g_c| h) in cells per second (Rs: the
             roughness stencil, u the cell velocity, g the production fit gradient of the cell: u_c . g_c is the
             first-order increment of the semi-Lagrangian step), and its part A_c = -(Rs[u]_c . g_c)/(|g_c| h)
             from the roughness of the velocity alone: rms S of L1 and Im, rms A of L1 and Im. With --ucase the
             velocity is read from another case (the coupled run that a replay follows).
  TRACKS  t  S and A of the tracked cell
  WORSTR  t  the K cells of layer L1 with the largest roughness: roughness x 1e3, x/R, d, unit normal
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curvature_linear_response as clr

a = sys.argv[1:]
opt = {"n": 80, "L": 0.006, "R": 1e-3, "worst": 0}
track = None
ucase = None
elements = "--elements" in a
a = [x for x in a if x != "--elements"]
pos = []
i = 0
while i < len(a):
    if a[i] == "--ucase":
        ucase = a[i + 1]; i += 2
    elif a[i] == "--track":
        track = [float(x) for x in a[i + 1].split(",")]; i += 2
    elif a[i].startswith("--"):
        opt[a[i][2:]] = float(a[i + 1]); i += 2
    else:
        pos.append(a[i]); i += 1
case, times = pos[0], pos[1:]
n, L, R = int(opt["n"]), opt["L"], opt["R"]
h = L/n
ax = (np.arange(n) + .5)*h - L/2
X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")

def body(tn, name):
    p = os.path.join(case, tn, name)
    if not os.path.isfile(p):
        return None
    txt = open(p).read(); i = txt.index("internalField")
    if "nonuniform" not in txt[i:i + 60]:
        return None
    j = txt.index("(", i); k = txt.index("\n)\n", j)
    return txt[j + 1:k]

def rd(tn, name):
    b = body(tn, name)
    return None if b is None else np.array(b.split(), float).reshape(n, n, n).transpose(2, 1, 0)

def rdv(tn, name):
    global case
    keep = case
    if ucase is not None:
        case = ucase
    b = body(tn, name)
    case = keep
    if b is None:
        return None
    return np.array(b.replace("(", " ").replace(")", " ").split(), float).reshape(n, n, n, 3).transpose(2, 1, 0, 3)

# the roughness stencil: value minus the unanchored least-squares quadric at the centre
OFF27 = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
o = np.array(OFF27, float)
A = np.stack([np.ones(27), o[:, 0], o[:, 1], o[:, 2], .5*o[:, 0]**2, .5*o[:, 1]**2, .5*o[:, 2]**2,
              o[:, 0]*o[:, 1], o[:, 0]*o[:, 2], o[:, 1]*o[:, 2]], 1)
WC = np.linalg.solve(A.T @ A, A.T)[0]             # the centre value of the fit as a sum over the 27 values

def rough(f):
    r = np.zeros_like(f)
    s = (slice(1, n - 1),)*3
    acc = np.zeros_like(f[s])
    for w, (di, dj, dk) in zip(WC, OFF27):
        acc += w*f[1 + di:n - 1 + di, 1 + dj:n - 1 + dj, 1 + dk:n - 1 + dk]
    r[s] = f[s] - acc
    return r

LAY = [("L3", -3.5, -2.5), ("L2", -2.5, -1.5), ("L1", -1.5, -0.5), ("Im", -0.5, 0.0), ("Ip", 0.0, 0.5),
       ("G1", 0.5, 1.5), ("G2", 1.5, 2.5), ("G3", 2.5, 3.5)]

def shares(w, cb, oc):
    tot = max(w.sum(), 1e-300)
    return [w[cb == b].sum()/tot for b in range(5)] + [w[oc == b].sum()/tot for b in range(3)]

def fmt(v):
    return " ".join("%.3f" % x for x in v)

np.seterr(all="ignore")
for tn in times:
    psi = rd(tn, "psi")
    if psi is None:
        print("SKIP %s (no psi)" % tn); continue
    t = float(tn)*1e3
    sgn = 1.0 if psi[n//2, n//2, n//2] < 0 else -1.0
    p = sgn*psi
    gx, gy, gz = np.gradient(p, h)
    gm0 = np.sqrt(gx*gx + gy*gy + gz*gz)
    inner = np.zeros(p.shape, bool); inner[4:n - 4, 4:n - 4, 4:n - 4] = True
    idx = np.argwhere(inner & (np.abs(p) <= 4.5*h*gm0))
    pc, g, H = clr.fit(p, idx, h)
    gm = np.linalg.norm(g, axis=1)
    d = pc/np.maximum(gm, 1e-300)/h
    rr = rough(p)[tuple(idx.T)]/np.maximum(gm, 1e-300)/h
    xc = np.stack([X[tuple(idx.T)], Y[tuple(idx.T)], Z[tuple(idx.T)]], 1)
    co = xc[:, 0]/np.linalg.norm(xc, axis=1)
    cb = np.minimum((np.abs(co)/0.2).astype(int), 4)
    nrm = g/np.maximum(gm, 1e-300)[:, None]
    m = np.abs(nrm).max(axis=1)
    oc = np.where(m > 0.9, 0, np.where(m >= 0.65, 1, 2))
    lay = {nm: (d >= lo) & (d < hi) for nm, lo, hi in LAY}
    print("ROUGH %.4f " % t + " ".join("%.3f" % (1e3*np.sqrt(np.mean(rr[lay[nm]]**2))) for nm, _, _ in LAY))
    band = (cb == 2) | (cb == 3)
    lg = np.log(np.maximum(gm, 1e-300))
    print("GPROF %.4f " % t + " ".join("%.4f" % (lg[lay[nm] & band].mean() - lg[lay["L3"] & band].mean()) for nm, _, _ in LAY)
          + "  rms " + " ".join("%.4f" % lg[lay[nm] & band].std() for nm, _, _ in LAY))
    for side, sel in (("liq", lay["Im"] | lay["L1"]), ("gas", lay["Ip"] | lay["G1"])):
        print("RSHARE %.4f %s " % (t, side) + fmt(shares(rr[sel]**2, cb[sel], oc[sel])))
        print("CELLS %.4f %s " % (t, side) + fmt(shares(np.ones(sel.sum()), cb[sel], oc[sel])))
        q = np.sort(rr[sel]**2)[::-1]
        print("TAIL %.4f %s %.3f" % (t, side, q[:max(len(q)//100, 1)].sum()/max(q.sum(), 1e-300)))
    if track is not None:
        ti = tuple(int(np.floor((v*R + L/2)/h)) for v in track)
        w = np.where((idx == np.array(ti)).all(axis=1))[0]
        if len(w):
            print("TRACK %.4f %+.2f %+.2f" % (t, 1e3*rr[w[0]], d[w[0]]))

    # the cells that hold their own closest point
    near = np.abs(d) < 1.0
    ii = idx[near]
    s = clr.foot(pc[near], g[near], H[near])
    own = np.max(np.abs(s), axis=1) <= 0.5*h*(1 + 1e-9)
    xo = xc[near][own] + s[own]
    ro = np.linalg.norm(xo, axis=1); u = xo/ro[:, None]
    c1 = u[:, 0]
    P2 = .5*(3*c1**2 - 1); P4 = (35*c1**4 - 30*c1**2 + 3)/8; P6 = (231*c1**6 - 315*c1**4 + 105*c1**2 - 5)/16
    K4 = (u**4).sum(axis=1) - 0.6
    K6 = (u[:, 0]*u[:, 1]*u[:, 2])**2 + K4/22 - 1.0/105
    B3 = np.stack([np.ones(len(c1)), P2, P4], 1)
    B7 = np.stack([np.ones(len(c1)), P2, P4, P6, K4, K6, P2*K4], 1)
    cbo = np.minimum((np.abs(c1)/0.2).astype(int), 4)
    oco = oc[near][own]
    kinds = [("percell", clr.kappa_of(g[near] + np.einsum("nij,nj->ni", H[near], s), H[near])[own]*R)]
    if elements:
        pe, ge, He = clr.fit_elemq(p, ii, h, None, 2, 1.0, 1.0, False); se = clr.foot(pe, ge, He)
        kinds.append(("element", clr.kappa_of(ge + np.einsum("nij,nj->ni", He, se), He)[own]*R))
    res3 = None
    for nm, kk in kinds:
        ok = np.isfinite(kk)
        r3 = np.zeros(len(kk)); r7 = np.zeros(len(kk))
        r3[ok] = kk[ok] - B3[ok] @ np.linalg.lstsq(B3[ok], kk[ok], rcond=None)[0]
        r7[ok] = kk[ok] - B7[ok] @ np.linalg.lstsq(B7[ok], kk[ok], rcond=None)[0]
        if res3 is None:
            res3 = r3
        print("KRES %.4f %s %.4f %.4f " % (t, nm, np.sqrt(np.mean(r3[ok]**2)), np.sqrt(np.mean(r7[ok]**2)))
              + fmt(shares(r7**2, cbo, oco)[:5]) + " n %d" % ok.sum())
    rp = (ro - B7 @ np.linalg.lstsq(B7, ro, rcond=None)[0])/h
    print("POS %.4f %.3f " % (t, 1e3*np.sqrt(np.mean(rp**2))) + fmt(shares(rp**2, cbo, oco)[:5]))

    if int(opt["worst"]) > 0:
        r7pc = np.zeros(len(rp)); kk = kinds[0][1]; ok = np.isfinite(kk)
        r7pc[ok] = kk[ok] - B7[ok] @ np.linalg.lstsq(B7[ok], kk[ok], rcond=None)[0]
        xn = xc[near][own]; dn = d[near][own]; nn = nrm[near][own]; rn = rr[near][own]
        for w in np.argsort(np.abs(rp))[::-1][:int(opt["worst"])]:
            print("WORSTP %.4f %+.2f  x/R %+.3f %+.3f %+.3f  d %+.2f  n %+.2f %+.2f %+.2f  kres %+.3f  rough %+.2f"
                  % (t, 1e3*rp[w], *(xn[w]/R), dn[w], *nn[w], r7pc[w], 1e3*rn[w]))
        l1 = np.where(lay["L1"])[0]
        for w in l1[np.argsort(np.abs(rr[l1]))[::-1][:int(opt["worst"])]]:
            print("WORSTR %.4f %+.2f  x/R %+.3f %+.3f %+.3f  d %+.2f  n %+.2f %+.2f %+.2f"
                  % (t, 1e3*rr[w], *(xc[w]/R), d[w], *nrm[w]))
    al = rd(tn, "alpha.water")
    if al is not None:
        ao = al[tuple(ii.T)][own]
        small = np.minimum(ao, 1 - ao) < 0.1
        print("ALPHA %.4f %.3f %.3f" % (t, small.mean(), (res3[small]**2).sum()/max((res3**2).sum(), 1e-300)))
    U = rdv(tn, "U")
    if U is not None:
        ru = np.sqrt(sum(rough(U[..., q])[tuple(idx.T)]**2 for q in range(3)))
        um = np.linalg.norm(U[tuple(idx.T)], axis=1)
        sel = lay["L1"] | lay["Im"] | lay["Ip"] | lay["G1"]
        F = np.full(p.shape, np.nan); F[tuple(idx.T)] = np.einsum("ni,ni->n", U[tuple(idx.T)], g)
        S = -rough(F)[tuple(idx.T)]/np.maximum(gm, 1e-300)/h
        Av = -np.stack([rough(U[..., q])[tuple(idx.T)] for q in range(3)], 1)
        Aa = np.einsum("ni,ni->n", Av, g)/np.maximum(gm, 1e-300)/h
        okS = np.isfinite(S)
        print("SRC %.4f " % t + " ".join("%.3f" % np.sqrt(np.mean(S[lay[nm] & okS]**2)) for nm in ("L1", "Im"))
              + " " + " ".join("%.3f" % np.sqrt(np.mean(Aa[lay[nm]]**2)) for nm in ("L1", "Im")))
        if track is not None and len(w):
            print("TRACKS %.4f %+.3f %+.3f" % (t, S[w[0]], Aa[w[0]]))
        print("UROUGH %.4f " % t + " ".join("%.3e" % np.sqrt(np.mean(ru[lay[nm]]**2)) for nm in ("L1", "Im", "Ip", "G1"))
              + " %.3e" % np.sqrt(np.mean(um[sel]**2)))
    sys.stdout.flush()
