#!/usr/bin/env python3
"""Linear response of the curvature deliveries to a prescribed displacement of the level set (2026-12-17,
STATUS 11.49 item 34, supervisor: "do both, start N_f = 224 and the linear-response derivation").

A frozen sphere psi0 = (r^2 - R^2)/(2R) (the quadratic level set) on a cubic lattice of spacing h. The
production fit is reproduced: the anchored weighted least-squares quadratic on the 26 lattice neighbours,
weights 1/|xi|^2 in the normal equations, basis (xi_a, xi_a^2/2, xi_a xi_b) (the 9 x 26 unit operator of
cubicLatticeQuadraticWeightedLeastSquaresReconstruction). A displacement field xi gives
psi = psi0 - eps xi.grad(psi0) = psi0 - eps (r/R) xi_r; only xi_r enters. The deliveries:
  cell   per-cell foot point: the curvature of the cell's quadric at the closest point of its zero set
         (cellFootPointEvaluatedFace), face value = mean of the two cells (uniform mesh: fvc::interpolate);
  ps     parallel-surface inverse at the cell centre with the Gaussian term (cellCentreInverse);
  ht     the Hessian interpolated trilinearly from the 8 centres of the box anchored at c towards the foot
         point, extrapolating where |s_j| > h, gradient of the own fit at the foot point (HT);
  hc     the same with the 8 centres of the box that contains the foot point (HC).
The face weight is |alpha_o - alpha_n| (the CSF delta), alpha by sub-sampling psi0. The exact response of the
zero set to xi_r = P_l(cos theta) on r = R: d kappa = (l - 1)(l + 2)/R^2 P_l. Read-out per delivery: the
stiffness ratio S = <dk_f, dk_ex>_w / <dk_ex, dk_ex>_w and the relative rms of the rest.

Fields xi_r (axisymmetric, xi_r(R) = P_l):
  smoothIn   (r/R)^(l-1) P_l on both sides (the interior potential flow continued outwards);
  kinked     (r/R)^(l-1) P_l inside, (R/r)^(l+2) P_l outside (the potential flows of the two phases);
  layer<d>   the kinked field with the jump of d xi_r/dr spread over a layer of thickness d (in units of R):
             xi_r = w xi_in + (1 - w) xi_out, w = (1 - tanh((r - R)/d))/2;
  gauge      d psi = psi0 P_l (the zero set does not move; the exact response is 0).
PRE-REGISTERED (2026-12-17, before the first run; HYPOTHESIS H-kink): the mode-2 flow has a different normal strain
in the two phases (inside -(l-1)/R, outside +(l+2)/R times the displacement), so the transported level set gets a
kink of d|grad psi|/dn at the interface; the per-cell delivery extrapolates its quadric across the kink by up to
1.5 h and converts it into a curvature error that does not fall with h while h exceeds the viscous layer.
  K1 smoothIn: every delivery has |S - 1| falling with h (order 1 or more over R/h = 13.3 to 29.3).
  K2 kinked: per cell, |S - 1| at R/h = 29.3 is at least 0.7 times its value at R/h = 13.3 (no convergence), and
     S_cell - S_ps lies between +0.03 and +0.12 at R/h = 13.3 to 22.7 (the measured period gap of 2.4 to 3.4 % is a
     stiffness gap of about 6 %; positive = stiffer = shorter period, as measured). FALSIFIED if the per-cell error
     falls at order 0.7 or more, or if |S_cell - S_ps| < 0.015 at R/h = 13.3.
  K3 layer0.051 (the water-side Stokes layer, 0.051 mm on R = 1 mm): the per-cell |S - 1| falls by at least 2 times
     from R/h = 13.3 to 29.3 (the layer becomes resolved, h/delta = 1.5 to 0.67).
  K4 gauge (zero set fixed, exact response 0): reported per delivery as rest/ref against the mode-2 response.
Usage: curvature_linear_response.py [--rh 10,13.3,...] [--l 2] [--fields ...] [--out csv]"""
import argparse, csv, sys
import numpy as np

def unit_operator():
    B, w = [], []
    off = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if i == j == k == 0:
                    continue
                x = np.array([i, j, k], float)
                off.append((i, j, k))
                B.append([x[0], x[1], x[2], .5*x[0]**2, .5*x[1]**2, .5*x[2]**2, x[0]*x[1], x[0]*x[2], x[1]*x[2]])
                w.append(1.0/(x @ x))
    B = np.array(B); W = np.diag(w)
    P = np.linalg.solve(B.T @ W @ B, B.T @ W)   # 9 x 26
    return P, off

P, OFF = unit_operator()

def fit(psi, idx, h):
    """g (n,3) and H (n,3,3) of the cells idx (n,3) of the lattice array psi."""
    pc = psi[idx[:, 0], idx[:, 1], idx[:, 2]]
    r = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] - pc for o in OFF], axis=1)
    q = r @ P.T
    g = q[:, :3]/h
    H = np.zeros((len(idx), 3, 3))
    H[:, 0, 0], H[:, 1, 1], H[:, 2, 2] = q[:, 3], q[:, 4], q[:, 5]
    H[:, 0, 1] = H[:, 1, 0] = q[:, 6]; H[:, 0, 2] = H[:, 2, 0] = q[:, 7]; H[:, 1, 2] = H[:, 2, 1] = q[:, 8]
    return pc, g, H/h**2

OFFA = np.array(OFF, float)                       # (26, 3) lattice offsets
BQ = np.stack([OFFA[:, 0], OFFA[:, 1], OFFA[:, 2], .5*OFFA[:, 0]**2, .5*OFFA[:, 1]**2, .5*OFFA[:, 2]**2,
               OFFA[:, 0]*OFFA[:, 1], OFFA[:, 0]*OFFA[:, 2], OFFA[:, 1]*OFFA[:, 2]], 1)
WQ = 1.0/np.einsum("ij,ij->i", OFFA, OFFA)
import os
JTERMS = [int(x) for x in os.environ.get("JTERMS", "0,1,2,3").split(",")]
RIDGE = 1e-6                                      # ridge on the jump coefficients (lattice units); inert for a quadric


def fit_jump(psi, idx, h):
    """Jump-aware fit: the quadric Q of the cell's own side, plus, on the lattice points beyond the cell's own
    linear interface plane, H(d) (b0 d + b1 (t1.xi) d + b2 (t2.xi) d + c d^2). Returns Q's g and H."""
    pc, g, H = fit(psi, idx, h)
    gl = g*h                                       # lattice-unit gradient of the plain fit
    gm = np.linalg.norm(gl, axis=1)
    nrm = gl/gm[:, None]
    a = np.where(np.abs(nrm[:, 0:1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    t1 = np.cross(nrm, a); t1 /= np.linalg.norm(t1, axis=1)[:, None]; t2 = np.cross(nrm, t1)
    r = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in OFF], axis=1) - pc[:, None]
    dpl = (pc[:, None] + gl @ OFFA.T)/gm[:, None]   # distance of every lattice point to the plane (lattice units)
    side_c = np.sign(pc)[:, None]
    opp = (np.sign(dpl) != side_c) & (np.abs(dpl) > 0)
    hd = np.where(opp, dpl, 0.0)
    out_g = np.zeros_like(g); out_H = np.zeros_like(H)
    for i in range(len(idx)):
        allj = [hd[i], hd[i]*(OFFA @ t1[i]), hd[i]*(OFFA @ t2[i]), hd[i]*dpl[i]]
        Bj = np.concatenate([BQ, np.stack([allj[k] for k in JTERMS], 1)], 1)
        A = (Bj.T*WQ) @ Bj
        A[9:, 9:] += RIDGE*np.eye(len(JTERMS))
        q = np.linalg.solve(A, (Bj.T*WQ) @ r[i])
        out_g[i] = q[:3]/h
        Hq = np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])
        out_H[i] = Hq/h**2
    return pc, out_g, out_H


OS_EPS = float(os.environ.get("OS_EPS", "0.05"))   # weight floor of the opposite side (one global constant)
OS_TAU = float(os.environ.get("OS_TAU", "0.5"))    # width of the smooth side step, lattice units


def fit_own_side(psi, idx, h):
    """Own-side weighted quadric: weights 1/|xi|^2 times eps + (1 - eps) (1 + tanh(s_c d_j / tau))/2, with d_j the
    distance of lattice point j to the cell's own linear interface plane (plain fit), s_c the sign of psi_c."""
    pc, g, H = fit(psi, idx, h)
    gl = g*h
    gm = np.linalg.norm(gl, axis=1)
    dpl = (pc[:, None] + gl @ OFFA.T)/gm[:, None]
    sc = np.where(pc >= 0, 1.0, -1.0)[:, None]
    wside = OS_EPS + (1 - OS_EPS)*.5*(1 + np.tanh(sc*dpl/OS_TAU))
    r = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in OFF], axis=1) - pc[:, None]
    out_g = np.zeros_like(g); out_H = np.zeros_like(H)
    for i in range(len(idx)):
        w = WQ*wside[i]
        q = np.linalg.solve((BQ.T*w) @ BQ, (BQ.T*w) @ r[i])
        out_g[i] = q[:3]/h
        out_H[i] = np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])/h**2
    return pc, out_g, out_H


SP_MIN = int(os.environ.get("SP_MIN", "3"))        # fewest lattice points on either side for the side scaling


def fit_side(psi, idx, h, nterms):
    """Side-scaled fit (2026-12-20, STATUS 11.49 item 53). The zero set of psi does not change under psi -> F(psi)
    with F monotone and F(0) = 0. A transported level set has a kink of its gradient AT its zero set, psi = F(q)
    with q smooth and F piecewise smooth. The inverse map on the positive side is written with the data themselves,
    q = psi + gamma1 psi+ + gamma2 (psi+)^2/|g|, psi+ = max(psi, 0), which is LINEAR in (gamma1, gamma2): the anchored
    quadric of q and the gammas are one weighted least-squares problem with 9 + nterms unknowns. The kink sits on
    the sign change of the data, not on a plane of the fit. Returns the centre value, g and H of q."""
    pc, g, H = fit(psi, idx, h)
    gm = np.linalg.norm(g*h, axis=1)               # lattice-unit gradient of the plain fit
    val = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in OFF], axis=1)
    out_pc = pc.copy(); out_g = g.copy(); out_H = H.copy()
    for i in range(len(idx)):
        npos = int(np.sum(val[i] > 0)) + int(pc[i] > 0)
        if npos < SP_MIN or 27 - npos < SP_MIN:
            continue
        pp = np.maximum(val[i], 0); pcp = max(pc[i], 0)
        cols = [-(pp - pcp)]
        if nterms > 1:
            cols.append(-(pp**2 - pcp**2)/gm[i])
        Bj = np.concatenate([BQ, np.stack(cols, 1)], 1)
        q = np.linalg.solve((Bj.T*WQ) @ Bj, (Bj.T*WQ) @ (val[i] - pc[i]))
        gam = q[9:]
        out_pc[i] = pc[i] + gam[0]*pcp + (gam[1]*pcp**2/gm[i] if nterms > 1 else 0.0)
        out_g[i] = q[:3]/h
        out_H[i] = np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])/h**2
    return out_pc, out_g, out_H


def side_gamma(psi, idx, h):
    """gamma1 of the one-term side-scaled fit per cell (0 where the fit is the plain one)."""
    pc, g, H = fit(psi, idx, h)
    qc, gq, Hq = fit_side(psi, idx, h, 1)
    pcp = np.maximum(pc, 0)
    gam = np.where(pcp > 0, (qc - pc)/np.where(pcp > 0, pcp, 1), np.nan)
    # cells with psi_c <= 0 do not show gamma in the centre value: recover it from the gradient ratio is not exact,
    # so refit the positive-part column directly
    val = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in OFF], axis=1)
    out = np.zeros(len(idx))
    for i in range(len(idx)):
        npos = int(np.sum(val[i] > 0)) + int(pc[i] > 0)
        if npos < SP_MIN or 27 - npos < SP_MIN:
            continue
        pp = np.maximum(val[i], 0); p0 = max(pc[i], 0)
        Bj = np.concatenate([BQ, (-(pp - p0))[:, None]], 1)
        out[i] = np.linalg.solve((Bj.T*WQ) @ Bj, (Bj.T*WQ) @ (val[i] - pc[i]))[9]
    return out


def wide_operator(m, wpow, side=False):
    """offsets and basis of the anchored quadric on the (2m+1)^3 - 1 lattice neighbours, weights 1/|xi|^wpow."""
    off = [(i, j, k) for i in range(-m, m+1) for j in range(-m, m+1) for k in range(-m, m+1) if (i, j, k) != (0, 0, 0)]
    O = np.array(off, float)
    B = np.stack([O[:, 0], O[:, 1], O[:, 2], .5*O[:, 0]**2, .5*O[:, 1]**2, .5*O[:, 2]**2,
                  O[:, 0]*O[:, 1], O[:, 0]*O[:, 2], O[:, 1]*O[:, 2]], 1)
    w = 1.0/np.einsum("ij,ij->i", O, O)**(wpow/2.0)
    return off, B, w

_WIDE = {}

def fit_wide(psi, idx, h, m=2, wpow=2, side=False):
    """Anchored weighted least-squares quadric on the (2m+1)^3 lattice block (2026-12-20, item 53): the same model as
    the production fit on a wider block, so a lower noise gain of the second derivatives. side: with the side
    scaling column -(psi+ - psi_c+) (fit_side with one term)."""
    key = (m, wpow)
    if key not in _WIDE:
        _WIDE[key] = wide_operator(m, wpow)
    off, B, w = _WIDE[key]
    pc = psi[idx[:, 0], idx[:, 1], idx[:, 2]]
    val = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in off], axis=1)
    n = len(idx)
    out_pc = pc.copy(); g = np.zeros((n, 3)); H = np.zeros((n, 3, 3))
    P = np.linalg.solve((B.T*w) @ B, B.T*w)
    q = (val - pc[:, None]) @ P.T
    if side:
        Q = np.eye(len(off)) - B @ P                  # residual projector of the weighted fit
        pp = np.maximum(val, 0) - np.maximum(pc, 0)[:, None]
        rb = (val - pc[:, None]) @ Q.T; rp = pp @ Q.T
        npos = np.sum(val > 0, axis=1) + (pc > 0)
        ok = (npos >= SP_MIN) & (len(off) + 1 - npos >= SP_MIN)
        den = np.einsum("ij,j,ij->i", rp, w, rp)
        gam = np.where(ok & (den > 0), -np.einsum("ij,j,ij->i", rp, w, rb)/np.where(den > 0, den, 1), 0.0)
        q = (val - pc[:, None] + gam[:, None]*pp) @ P.T
        out_pc = pc + gam*np.maximum(pc, 0)
    g = q[:, :3]/h
    H[:, 0, 0], H[:, 1, 1], H[:, 2, 2] = q[:, 3], q[:, 4], q[:, 5]
    H[:, 0, 1] = H[:, 1, 0] = q[:, 6]; H[:, 0, 2] = H[:, 2, 0] = q[:, 7]; H[:, 1, 2] = H[:, 2, 1] = q[:, 8]
    return out_pc, g, H/h**2


def kappa_of(g, H):
    gg = np.einsum("ni,ni->n", g, g); gHg = np.einsum("ni,nij,nj->n", g, H, g)
    return (np.trace(H, axis1=1, axis2=2)*gg - gHg)/gg**1.5

def gauss_of(g, H):
    adj = np.zeros_like(H)
    for a in range(3):
        for b in range(3):
            m = np.delete(np.delete(H, b, axis=1), a, axis=2)
            adj[:, a, b] = (-1)**(a+b)*(m[:, 0, 0]*m[:, 1, 1] - m[:, 0, 1]*m[:, 1, 0])
    gg = np.einsum("ni,ni->n", g, g)
    return np.einsum("ni,nij,nj->n", g, adj, g)/gg**2

def foot(pc, g, H):
    """closest point s of the quadric pc + g.s + s.H.s/2 = 0 to s = 0: s = -lam (I + lam H)^-1 g."""
    lam = pc/np.einsum("ni,ni->n", g, g)
    I = np.eye(3)[None]
    for _ in range(30):
        M = I + lam[:, None, None]*H
        Minv = np.linalg.inv(M)
        s = -lam[:, None]*np.einsum("nij,nj->ni", Minv, g)
        q = pc + np.einsum("ni,ni->n", g, s) + .5*np.einsum("ni,nij,nj->n", s, H, s)
        ds = -np.einsum("nij,nj->ni", Minv, g + np.einsum("nij,nj->ni", H, s))   # d s / d lam
        dq = np.einsum("ni,ni->n", g + np.einsum("nij,nj->ni", H, s), ds)
        lam = lam - q/dq
    return s

def rd_kappa(psi, idx, h, variant):
    """Curvature from a RECONSTRUCTED DISTANCE (2026-12-24, STATUS 11.49 item 64). psi > 0 outside.
    Every band cell (the support cells idx and two lattice layers around them) gets a signed distance d:
      own   the distance of its centre to the zero set of ITS OWN quadric (closest point, Newton);
      plane the distance to the tangent plane of the NEAREST interface element; an element is the closest point of a
            cell whose closest point lies in the cell, with the unit normal of the quadric there (the RDF of
            TwoPhaseFlow built from the level set and not from PLIC elements).
    The curvature of the level set of d through the cell centre is taken with finite-volume operators on d:
      L  the 7-point Laplacian of d (compact; d is a distance, so its Laplacian is the mean curvature);
      W  -div of the normalised central gradient (the stencil of interFoam and of the RDF model: 5 points per
         direction, zero response at the two-cell wavelength).
    It is carried to the interface with the parallel-surface relation of a sphere, kappa/(1 - d kappa/2).
    variant = rd[s][P](L|W): s = the side-scaled fit (two terms) in place of the production fit, P = plane."""
    cut = "C" in variant or "A" in variant      # elements: every cell that the tangent plane at its closest point cuts
    avg = "A" in variant                          # distance: mean over the elements within 2.5 h, weights (n.dx)^2/|dx|^2
    side = variant.startswith("rds"); plane = "P" in variant or cut; wide = variant.endswith("W")
    shp = psi.shape
    band = np.zeros(shp, bool); band[tuple(idx.T)] = True
    for _ in range(2):
        b2 = band.copy()
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for c in (-1, 0, 1):
                    b2 |= np.roll(band, (a, b, c), (0, 1, 2))
        band = b2
    bidx = np.argwhere(band)
    pc, g, H = (fit_side(psi, bidx, h, 2) if side else fit(psi, bidx, h))
    sft = foot(pc, g, H)
    dist = np.sign(pc)*np.linalg.norm(sft, axis=1)
    if plane:
        nall = g + np.einsum("nij,nj->ni", H, sft)
        nall /= np.linalg.norm(nall, axis=1)[:, None]
        if cut:
            el = np.abs(dist) <= 0.5*h*np.abs(nall).sum(1)*(1 + 1e-9)
        else:
            el = np.max(np.abs(sft), axis=1) <= 0.5*h*(1 + 1e-9)
        xe = (bidx[el]*h + sft[el]); ne = nall[el]
        xb = bidx*h
        dist = np.empty(len(bidx))
        for a in range(0, len(bidx), 1000):
            dx = xb[a:a+1000, None, :] - xe[None, :, :]
            d2 = (dx**2).sum(-1)
            j = np.argmin(d2, axis=1)
            dn = np.einsum("nmi,mi->nm", dx, ne)
            near = dn[np.arange(len(j)), j]
            if avg:
                w = np.where(d2 < (2.5*h)**2, dn**2/np.maximum(d2, 1e-300), 0.0)
                sw = w.sum(1)
                near = np.where(sw > 0, (w*dn).sum(1)/np.maximum(sw, 1e-300), near)
            dist[a:a+1000] = near
    D = np.full(shp, np.nan); D[tuple(bidx.T)] = dist
    i, j, k = idx.T
    if wide:
        def nrm(ii, jj, kk):
            gx = np.stack([D[ii+1, jj, kk] - D[ii-1, jj, kk], D[ii, jj+1, kk] - D[ii, jj-1, kk],
                           D[ii, jj, kk+1] - D[ii, jj, kk-1]], 1)/(2*h)
            return gx/np.linalg.norm(gx, axis=1)[:, None]
        kc = ((nrm(i+1, j, k)[:, 0] - nrm(i-1, j, k)[:, 0]) + (nrm(i, j+1, k)[:, 1] - nrm(i, j-1, k)[:, 1])
              + (nrm(i, j, k+1)[:, 2] - nrm(i, j, k-1)[:, 2]))/(2*h)
    else:
        kc = (D[i+1, j, k] + D[i-1, j, k] + D[i, j+1, k] + D[i, j-1, k] + D[i, j, k+1] + D[i, j, k-1] - 6*D[i, j, k])/h**2
    dc = D[i, j, k]
    return kc/(1 - .5*dc*kc)

OFF5 = [(i, j, k) for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3) if (i, j, k) != (0, 0, 0)]
OFF5A = np.array(OFF5, float)
BQ5 = np.stack([OFF5A[:, 0], OFF5A[:, 1], OFF5A[:, 2], .5*OFF5A[:, 0]**2, .5*OFF5A[:, 1]**2, .5*OFF5A[:, 2]**2,
                OFF5A[:, 0]*OFF5A[:, 1], OFF5A[:, 0]*OFF5A[:, 2], OFF5A[:, 1]*OFF5A[:, 2]], 1)
WQ5 = 1.0/np.einsum("ij,ij->i", OFF5A, OFF5A)


def fit_liquid(psi, idx, h, stats=None):
    """LIQUID-SIDE fit (2026-12-24, STATUS 11.49 item 67). psi < 0 is the liquid (the phase with the smooth normal
    strain). A cell with psi_c < 0: the anchored weighted quadric through the points of its 5 x 5 x 5 lattice block
    with psi < 0 only, weights 1/|xi|^2. (The liquid half of the 3 x 3 x 3 block of a mesh-aligned interface has two
    layers and does not determine a quadric: condition 1e17.) The plain fit if the normal matrix has a condition
    above 1e6. A cell with psi_c >= 0: the quadric of its nearest lattice neighbour with psi < 0 (the smallest |xi|
    in the 3 x 3 x 3 block, then the smallest |psi|), written about the centre of the cell; the plain fit if it has
    no such neighbour. Every value is the quadric of ONE liquid-side cell, so the fit is exact for a quadric."""
    pc, g, H = fit(psi, idx, h)
    n = len(idx)
    vals = np.stack([psi[idx[:, 0]+o[0], idx[:, 1]+o[1], idx[:, 2]+o[2]] for o in OFF], axis=1)
    cnt = dict(fb=0, none=0)
    def one_sided(cidx):
        v = np.array([psi[cidx[0]+o[0], cidx[1]+o[1], cidx[2]+o[2]] for o in OFF5]); c0 = psi[cidx[0], cidx[1], cidx[2]]
        m = v < 0
        if m.sum() >= 12:
            A = (BQ5[m].T*WQ5[m]) @ BQ5[m]
            if np.linalg.cond(A) < 1e6:
                q = np.linalg.solve(A, (BQ5[m].T*WQ5[m]) @ (v[m] - c0))
                return c0, q[:3]/h, np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])/h**2
        cnt["fb"] += 1
        v3 = np.array([psi[cidx[0]+o[0], cidx[1]+o[1], cidx[2]+o[2]] for o in OFF])
        q = P @ (v3 - c0)
        return c0, q[:3]/h, np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])/h**2
    cache = {}
    order = np.argsort(np.einsum("ij,ij->i", OFFA, OFFA), kind="stable")
    for i in range(n):
        if pc[i] < 0:
            key = tuple(idx[i])
            if key not in cache: cache[key] = one_sided(idx[i])
            pc[i], g[i], H[i] = cache[key]
        else:
            best = None
            for j in order:
                if vals[i, j] < 0:
                    r2 = OFFA[j] @ OFFA[j]
                    if best is None or (r2 == best[0] and abs(vals[i, j]) < best[1]): best = (r2, abs(vals[i, j]), j)
                    elif r2 > best[0]: break
            if best is None:
                cnt["none"] += 1; continue
            j = best[2]; key = tuple(idx[i] + np.array(OFF[j]))
            if key not in cache: cache[key] = one_sided(np.array(key))
            cL, gL, HL = cache[key]
            dx = -OFFA[j]*h
            pc[i] = cL + gL @ dx + .5*dx @ HL @ dx; g[i] = gL + HL @ dx; H[i] = HL
    if stats is not None: stats.update(fallback=cnt["fb"], none=cnt["none"], n=n)
    return pc, g, H

OFF7 = [(i, j, k) for i in range(-3, 4) for j in range(-3, 4) for k in range(-3, 4)]
OFF7A = np.array(OFF7, float)
BQ7 = np.stack([np.ones(len(OFF7)), OFF7A[:, 0], OFF7A[:, 1], OFF7A[:, 2], .5*OFF7A[:, 0]**2, .5*OFF7A[:, 1]**2,
                .5*OFF7A[:, 2]**2, OFF7A[:, 0]*OFF7A[:, 1], OFF7A[:, 0]*OFF7A[:, 2], OFF7A[:, 1]*OFF7A[:, 2]], 1)
WQ7 = 1.0/(np.einsum("ij,ij->i", OFF7A, OFF7A) + 1.0)
EXCL = None      # lattice mask of the cells whose data the deep fits do not read (set by the caller: the support cells)


def fit_deep(psi, idx, h, liquid_only=True, skip=True, stats=None):
    """DEEP fit (2026-12-24, STATUS 11.49 item 67): for EVERY cell the weighted quadric (10 coefficients, not
    anchored) about its centre through the points of its 7 x 7 x 7 lattice block that have psi < 0 (the liquid) and,
    with skip, are not cells of the force support (EXCL: the cells whose faces carry the jump of density and
    viscosity, where the one-field velocity mixes the two phases). Weights 1/(|xi|^2 + 1). Exact for a quadric.
    The plain fit where the normal matrix has a condition above 1e8 (counted)."""
    pc, g, H = fit(psi, idx, h)
    nfb = 0
    for i in range(len(idx)):
        c = idx[i]
        blk = psi[c[0]-3:c[0]+4, c[1]-3:c[1]+4, c[2]-3:c[2]+4].reshape(-1)
        m = (blk < 0) if liquid_only else np.ones(len(blk), bool)
        if skip:
            m &= ~EXCL[c[0]-3:c[0]+4, c[1]-3:c[1]+4, c[2]-3:c[2]+4].reshape(-1)
        if m.sum() >= 20:
            A = (BQ7[m].T*WQ7[m]) @ BQ7[m]
            if np.linalg.cond(A) < 1e8:
                q = np.linalg.solve(A, (BQ7[m].T*WQ7[m]) @ blk[m])
                pc[i] = q[0]; g[i] = q[1:4]/h
                H[i] = np.array([[q[4], q[7], q[8]], [q[7], q[5], q[9]], [q[8], q[9], q[6]]])/h**2
                continue
        nfb += 1
    if stats is not None: stats.update(fallback=nfb, n=len(idx))
    return pc, g, H

OFF27 = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]


def fit_elemq(psi, idx, h, stats=None, block=1, wnorm=1.0, wpow=1.0, liquid=False):
    """ELEMENT QUADRIC (2026-12-24, STATUS 11.49 item 67): the curvature of a cell from the INTERFACE ELEMENTS of its
    lattice block only. An element of a cell: the closest point x_e of the cell centre on the zero set of the cell's
    own quadric (the production fit), if that point lies in the cell, with the unit normal n_e of the quadric there.
    Per cell c: the implicit quadric Q(y) = a + b.y + y.H.y/2, y about the cell centre in lattice units, fitted by
    weighted least squares to the elements of the (2 block + 1)^3 block: Q(y_e) = 0 and (I - n_e n_e^T) grad Q(y_e) = 0
    (weight wnorm), with the normalisation b.n_ref = 1 (n_ref the mean element normal), 9 unknowns. Weights
    1/(|xi_e|^2 + 1), xi_e the lattice offset of the owner of the element. Returns the value, gradient and Hessian of
    Q at the cell centre, so the foot-point evaluation of the per-cell delivery applies. Exact if every element lies
    on one quadric. It reads NO value of psi off the interface beyond what fixes each element. The plain fit where
    fewer than 6 elements exist (counted)."""
    shp = psi.shape
    need = np.zeros(shp, bool); need[tuple(idx.T)] = True
    for _ in range(block):
        b2 = need.copy()
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for c in (-1, 0, 1):
                    b2 |= np.roll(need, (a, b, c), (0, 1, 2))
        need = b2
    bidx = np.argwhere(need)
    if liquid:
        # item 67: elements from the LIQUID side only: cells with psi < 0, the anchored quadric through the points of
        # their 5 x 5 x 5 block with psi < 0 (weights 1/|xi|^2); gas-side values never enter
        bidx = bidx[psi[tuple(bidx.T)] < 0]
        pcb = psi[tuple(bidx.T)].copy(); gb = np.zeros((len(bidx), 3)); Hb = np.zeros((len(bidx), 3, 3)); okb = np.zeros(len(bidx), bool)
        for i, c in enumerate(bidx):
            v = psi[c[0]-2:c[0]+3, c[1]-2:c[1]+3, c[2]-2:c[2]+3].reshape(-1); v = np.delete(v, 62)
            m = v < 0
            if m.sum() < 12: continue
            A = (BQ5[m].T*WQ5[m]) @ BQ5[m]
            if np.linalg.cond(A) > 1e8: continue
            q = np.linalg.solve(A, (BQ5[m].T*WQ5[m]) @ (v[m] - pcb[i]))
            gb[i] = q[:3]/h; Hb[i] = np.array([[q[3], q[6], q[7]], [q[6], q[4], q[8]], [q[7], q[8], q[5]]])/h**2; okb[i] = True
        bidx = bidx[okb]; pcb = pcb[okb]; gb = gb[okb]; Hb = Hb[okb]
    else:
        pcb, gb, Hb = fit(psi, bidx, h)
    sb = foot(pcb, gb, Hb)
    hold = np.max(np.abs(sb), axis=1) <= 0.5*h*(1 + 1e-9)
    nb = gb + np.einsum("nij,nj->ni", Hb, sb); nb /= np.linalg.norm(nb, axis=1)[:, None]
    EH = np.zeros(shp, bool); EX = np.zeros(shp + (3,)); EN = np.zeros(shp + (3,))
    EH[tuple(bidx.T)] = hold; EX[tuple(bidx.T)] = sb/h; EN[tuple(bidx.T)] = nb
    pc, g, H = fit(psi, idx, h)
    offs = [(i, j, k) for i in range(-block, block+1) for j in range(-block, block+1) for k in range(-block, block+1)]
    nfb = 0
    for i in range(len(idx)):
        c = idx[i]
        ys, ns, ws = [], [], []
        for o in offs:
            q = (c[0]+o[0], c[1]+o[1], c[2]+o[2])
            if EH[q]:
                ys.append(np.array(o, float) + EX[q]); ns.append(EN[q]); ws.append((o[0]*o[0] + o[1]*o[1] + o[2]*o[2] + 1.0)**(-wpow))
        if len(ys) < 6:
            nfb += 1; continue
        ys = np.array(ys); ns = np.array(ns); ws = np.sqrt(np.array(ws))
        nref = ns.sum(0); nref /= np.linalg.norm(nref)
        a0 = np.array([1.0, 0, 0]) if abs(nref[0]) < 0.9 else np.array([0, 1.0, 0])
        t1 = np.cross(nref, a0); t1 /= np.linalg.norm(t1); t2 = np.cross(nref, t1)
        rows, rhs = [], []
        for y, n, w in zip(ys, ns, ws):
            quad = [.5*y[0]**2, .5*y[1]**2, .5*y[2]**2, y[0]*y[1], y[0]*y[2], y[1]*y[2]]
            rows.append(w*np.array([1.0, t1 @ y, t2 @ y] + quad)); rhs.append(-w*(nref @ y))
            Pn = np.eye(3) - np.outer(n, n)
            # grad Q = nref + t1 b1 + t2 b2 + H y ; H y columns for (xx, yy, zz, xy, xz, yz)
            Hy = np.array([[y[0], 0, 0, y[1], y[2], 0], [0, y[1], 0, y[0], 0, y[2]], [0, 0, y[2], 0, y[0], y[1]]])
            M = np.concatenate([np.zeros((3, 1)), (Pn @ t1)[:, None], (Pn @ t2)[:, None], Pn @ Hy], 1)
            for r in range(3):
                rows.append(w*wnorm*M[r]); rhs.append(-w*wnorm*(Pn @ nref)[r])
        th, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
        bvec = nref + th[1]*t1 + th[2]*t2
        Hq = np.array([[th[3], th[6], th[7]], [th[6], th[4], th[8]], [th[7], th[8], th[5]]])
        pc[i] = th[0]*h; g[i] = bvec; H[i] = Hq/h
    if stats is not None: stats.update(fallback=nfb, n=len(idx))
    return pc, g, H

def _eq_rows(y):
    """rows of the value and of the gradient of Q(y) = a + b.y + y.H.y/2 in q = (a, b, Hxx, Hyy, Hzz, Hxy, Hxz, Hyz)."""
    r0 = np.array([1.0, y[0], y[1], y[2], .5*y[0]**2, .5*y[1]**2, .5*y[2]**2, y[0]*y[1], y[0]*y[2], y[1]*y[2]])
    G = np.array([[0, 1.0, 0, 0, y[0], 0, 0, y[1], y[2], 0], [0, 0, 1.0, 0, 0, y[1], 0, y[0], 0, y[2]],
                  [0, 0, 0, 1.0, 0, 0, y[2], 0, y[0], y[1]]])
    return r0, G


def fit_elemq2(psi, idx, h, stats=None):
    """The element quadric as the solver builds it (cubicLatticeElementQuadric, STATUS 11.49 item 67): two sums over
    the 3 x 3 x 3 block. (1) Every cell j sums the normal equations of the elements of its block about its own centre,
    M1_j = sum_e w(xi_e) (r0^T r0 + (P_e G)^T (P_e G)), w = 1/(|xi|^2 + 1). (2) Every cell c sums the M1 of its block,
    moved to its own centre, M2_c = sum_j w(xi_j) T(xi_j)^T M1_j T(xi_j). The quadric is the minimiser of q^T M2 q with
    b.n_ref = 1, n_ref the normal of the cell's own production fit at its closest point: q = M2^-1 c / (c^T M2^-1 c)
    with a ridge of 1e-12 of the mean diagonal. Fewer than 12 elements in the sum: the plain fit."""
    shp = psi.shape
    need1 = np.zeros(shp, bool); need1[tuple(idx.T)] = True
    def dil(m):
        b2 = m.copy()
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for c in (-1, 0, 1):
                    b2 |= np.roll(m, (a, b, c), (0, 1, 2))
        return b2
    need1 = dil(need1); need2 = dil(need1)
    b2idx = np.argwhere(need2)
    pcb, gb, Hb = fit(psi, b2idx, h)
    sb = foot(pcb, gb, Hb)
    hold = np.max(np.abs(sb), axis=1) <= 0.5*h*(1 + 1e-9)
    nb = gb + np.einsum("nij,nj->ni", Hb, sb); nb /= np.linalg.norm(nb, axis=1)[:, None]
    EH = np.zeros(shp, bool); EX = np.zeros(shp + (3,)); EN = np.zeros(shp + (3,))
    EH[tuple(b2idx.T)] = hold; EX[tuple(b2idx.T)] = sb/h; EN[tuple(b2idx.T)] = nb
    b1idx = np.argwhere(need1)
    M1 = {}; N1 = {}
    for c in b1idx:
        M = np.zeros((10, 10)); ne = 0
        for o in OFF27:
            q = (c[0]+o[0], c[1]+o[1], c[2]+o[2])
            if not EH[q]: continue
            y = np.array(o, float) + EX[q]; n = EN[q]
            r0, G = _eq_rows(y); PG = G - np.outer(n, n @ G)
            M += (np.outer(r0, r0) + PG.T @ PG)/(o[0]*o[0] + o[1]*o[1] + o[2]*o[2] + 1.0); ne += 1
        M1[tuple(c)] = M; N1[tuple(c)] = ne
    pc, g, H = fit(psi, idx, h)
    s0 = foot(pc, g, H)
    n0 = g + np.einsum("nij,nj->ni", H, s0); n0 /= np.linalg.norm(n0, axis=1)[:, None]
    nfb = 0
    for i in range(len(idx)):
        c = idx[i]; M = np.zeros((10, 10)); ne = 0
        for o in OFF27:
            q = (c[0]+o[0], c[1]+o[1], c[2]+o[2])
            if N1[q] == 0: continue
            r0, G = _eq_rows(np.array(o, float))
            T = np.zeros((10, 10)); T[0] = r0; T[1:4] = G; T[4:, 4:] = np.eye(6)
            M += (T.T @ M1[q] @ T)/(o[0]*o[0] + o[1]*o[1] + o[2]*o[2] + 1.0); ne += N1[q]
        if ne < 12:
            nfb += 1; continue
        cv = np.zeros(10); cv[1:4] = n0[i]
        M += 1e-12*np.trace(M)/10*np.eye(10)
        q = np.linalg.solve(M, cv); q /= (cv @ q)
        pc[i] = q[0]*h; g[i] = q[1:4]
        H[i] = np.array([[q[4], q[7], q[8]], [q[7], q[5], q[9]], [q[8], q[9], q[6]]])/h
    if stats is not None: stats.update(fallback=nfb, n=len(idx))
    return pc, g, H

class Case:
    def __init__(self, rh, R=1.0, shift=(0.31, 0.17, 0.43)):
        self.h = h = R/rh; self.R = R
        n = int(np.ceil((R + 8*h)/h))*2 + 1
        self.n = n
        ax = (np.arange(n) - n//2)*h
        self.c0 = np.array(shift)*h
        X, Y, Z = np.meshgrid(ax - self.c0[0], ax - self.c0[1], ax - self.c0[2], indexing="ij")
        self.X, self.Y, self.Z = X, Y, Z
        self.r = np.sqrt(X**2 + Y**2 + Z**2)
        self.ct = np.where(self.r > 0, Z/np.maximum(self.r, 1e-300), 1.0)
        self.psi0 = (self.r**2 - R**2)/(2*R)
        # alpha by 4^3 sub-sampling of psi0 < 0 in the cells near the interface
        alpha = (self.r < R).astype(float)
        band = np.abs(self.r - R) < 1.0*h
        sub = (np.arange(4) + .5)/4 - .5
        cnt = np.zeros_like(alpha)
        for a in sub:
            for b in sub:
                for c in sub:
                    cnt += ((X + a*h)**2 + (Y + b*h)**2 + (Z + c*h)**2 < R**2)
        alpha[band] = cnt[band]/64.0
        self.alpha = alpha
        # active faces (|delta alpha| > 0) in the three directions, the support cells
        faces = []
        sup = np.zeros_like(alpha, bool)
        for d in range(3):
            sl0 = [slice(2, n-3)]*3; sl1 = [slice(2, n-3)]*3
            sl1[d] = slice(3, n-2)
            w = np.abs(alpha[tuple(sl0)] - alpha[tuple(sl1)])
            ii = np.argwhere(w > 1e-12) + 2
            jj = ii.copy(); jj[:, d] += 1
            faces.append((ii, jj, w[w > 1e-12]))
            sup[ii[:, 0], ii[:, 1], ii[:, 2]] = True; sup[jj[:, 0], jj[:, 1], jj[:, 2]] = True
        self.faces = faces
        self.sup = np.argwhere(sup)
        self.supmap = -np.ones(alpha.shape, int)
        self.supmap[sup] = np.arange(len(self.sup))

    def xi_r(self, field, l, Pl):
        r, R = self.r, self.R
        if field == "gauge":
            return None
        xin = (r/R)**(l - 1)*Pl
        xout = (R/np.maximum(r, 1e-300))**(l + 2)*Pl
        if field == "flat":                      # item 65: a displacement that does not depend on r
            return Pl
        if field == "smoothIn":
            return xin
        if field == "smoothOut":
            return xout
        if field == "kinked":
            return np.where(r < R, xin, xout)
        if field.startswith("layer"):
            d = float(field[5:])
            w = .5*(1 - np.tanh((r - R)/d))
            return w*xin + (1 - w)*xout
        raise ValueError(field)

    def deliver(self, psi, kind):
        h = self.h
        idx = self.sup
        if kind.startswith("rd"):
            return rd_kappa(psi, idx, h, kind)
        global EXCL
        if kind in ("liqd", "liqn", "alld"):
            EXCL = np.zeros(psi.shape, bool); EXCL[tuple(idx.T)] = True
        pc, g, H = {"eql": lambda a, b, c: fit_elemq(a, b, c, None, 2, 1.0, 1.0, True), "eq5p2": lambda a, b, c: fit_elemq(a, b, c, None, 2, 1.0, 2.0), "eq5p3": lambda a, b, c: fit_elemq(a, b, c, None, 2, 1.0, 3.0),
                    "eq5n3": lambda a, b, c: fit_elemq(a, b, c, None, 2, 3.0, 1.0), "eq5p2n3": lambda a, b, c: fit_elemq(a, b, c, None, 2, 3.0, 2.0),
                    "eq5p4": lambda a, b, c: fit_elemq(a, b, c, None, 2, 1.0, 4.0),
                    "eq2": fit_elemq2, "eq": fit_elemq, "eq5": lambda a, b, c: fit_elemq(a, b, c, None, 2),
                    "eqp": lambda a, b, c: fit_elemq(a, b, c, None, 1, 0.0),
                    "liq": fit_liquid, "liqd": fit_deep, "liqn": lambda a, b, c: fit_deep(a, b, c, True, False),
                    "alld": lambda a, b, c: fit_deep(a, b, c, False, True), "jump": fit_jump, "os": fit_own_side, "sp1": lambda a, b, c: fit_side(a, b, c, 1),
                    "sp2": lambda a, b, c: fit_side(a, b, c, 2),
                    "w5": lambda a, b, c: fit_wide(a, b, c, 2, 2), "w5s": lambda a, b, c: fit_wide(a, b, c, 2, 2, True),
                    "w5u": lambda a, b, c: fit_wide(a, b, c, 2, 0),
                    "w3s": lambda a, b, c: fit_wide(a, b, c, 1, 2, True)}.get(kind, fit)(psi, idx, h)
        if kind.startswith("eq5") or kind in ("eql", "eq2", "eq", "eqp", "liq", "liqd", "liqn", "alld", "jump", "os", "sp1", "sp2", "w5", "w5s", "w5u", "w3s"):
            kind = "cell"
        if kind == "ps":
            k = kappa_of(g, H); K = gauss_of(g, H)
            gm = np.linalg.norm(g, axis=1); n = g/gm[:, None]
            hnn = np.einsum("ni,nij,nj->n", n, H, n)
            D = gm**2 - 2*pc*hnn
            d = 2*pc/(gm + np.sqrt(np.maximum(D, 0)))
            return (k - 2*K*d)/(1 - d*k + K*d**2)
        s = foot(pc, g, H)
        gs = g + np.einsum("nij,nj->ni", H, s)
        if kind == "cell":
            return kappa_of(gs, H)
        # Hessians of the lattice cells around: fit every cell of the box set
        xs = s/h
        if kind == "ht":
            sg = np.where(xs >= 0, 1, -1)
            base = idx.copy(); t = np.abs(xs); step = sg
        else:  # hc: the box that contains the foot point
            fl = np.floor(xs).astype(int)
            base = idx + fl; t = xs - fl; step = np.ones_like(fl)
        Hi = np.zeros_like(H)
        if kind == "hcp":     # item 81: the point is moved onto the zero set of the INTERPOLATED quadrics (3 Newton steps)
            x = xs.copy()
            for _ in range(3):
                fl = np.floor(x).astype(int); t = x - fl; Pi = np.zeros(len(x)); Gi = np.zeros_like(g)
                for a in (0, 1):
                    for b in (0, 1):
                        for c in (0, 1):
                            o = np.array([a, b, c]); w = np.prod(np.where(o, t, 1 - t), 1); pk, gk, Hk = fit(psi, idx + fl + o, h); r = (t - o)*h
                            Pi += w*(pk + np.einsum("ni,ni->n", gk, r) + .5*np.einsum("ni,nij,nj->n", r, Hk, r)); Gi += w[:, None]*(gk + np.einsum("nij,nj->ni", Hk, r))
                x = x - (Pi/np.einsum("ni,ni->n", Gi, Gi))[:, None]*Gi/h
            fl = np.floor(x).astype(int); base = idx + fl; t = x - fl; step = np.ones_like(fl)
        Gs = np.zeros_like(g)    # item 81 (hcg, hcp): the gradient at the interface point from the same eight fits
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1):
                    kk = base + step*np.array([a, b, c])
                    _, gk, Hk = fit(psi, kk, h)
                    wgt = (t[:, 0] if a else 1 - t[:, 0])*(t[:, 1] if b else 1 - t[:, 1])*(t[:, 2] if c else 1 - t[:, 2])
                    Hi += wgt[:, None, None]*Hk
                    if kind in ("hcg", "hcp"): Gs += wgt[:, None]*(gk + np.einsum("nij,nj->ni", Hk, (t - np.array([a, b, c]))*h))
        return kappa_of(Gs if kind in ("hcg", "hcp") else gs, Hi)

    def faces_of(self, kc, fmode=""):
        """fmode (item 66): which of the two cells of a face gives the face value: "" the mean; cut the cell that
        holds its closest point; near the cell nearer to the zero set; in / out the cell with psi0 < 0 / > 0; cross / lin (item 79) see below."""
        out_k, out_w, out_x = [], [], []
        if fmode and not hasattr(self, "_s0"):
            pc0, g0, H0 = fit(self.psi0, self.sup, self.h)
            s0 = foot(pc0, g0, H0)
            self._s0 = (pc0, np.linalg.norm(s0, axis=1), np.max(np.abs(s0), axis=1) <= 0.5*self.h*(1 + 1e-9))
        for ii, jj, w in self.faces:
            a = self.supmap[ii[:, 0], ii[:, 1], ii[:, 2]]; b = self.supmap[jj[:, 0], jj[:, 1], jj[:, 2]]
            wa = np.full(len(a), .5)
            if fmode:
                pc0, dist0, cut0 = self._s0
                if fmode == "cut":
                    wa = np.where(cut0[a] == cut0[b], .5, cut0[a].astype(float))
                elif fmode in ("cross", "lin"):
                    # item 79 (2026-12-26): the value at the zero set on the line of the two centres, linear in the signed
                    # distance: wa = |d_b|/(|d_a| + |d_b|) where the zero set crosses the line. Else the mean (cross) or
                    # the linear extrapolation to d = 0 bounded by |wa - 1/2| <= 1 (lin)
                    da = np.sign(pc0[a])*dist0[a]; db = np.sign(pc0[b])*dist0[b]; dd = np.where(np.abs(db - da) < 1e-12, 1e-12, db - da)
                    wl = db/dd; crs = da*db < 0
                    wa = np.where(crs, wl, .5 if fmode == "cross" else np.clip(wl, -.5, 1.5))
                elif fmode == "near":
                    wa = (dist0[a] <= dist0[b]).astype(float)
                else:
                    ina = pc0[a] < 0; inb = pc0[b] < 0
                    wa = np.where(ina == inb, .5, (ina if fmode == "in" else ~ina).astype(float))
            out_k.append(wa*kc[a] + (1 - wa)*kc[b]); out_w.append(w)
            xa = np.stack([self.X[tuple(ii.T)], self.Y[tuple(ii.T)], self.Z[tuple(ii.T)]], 1)
            xb = np.stack([self.X[tuple(jj.T)], self.Y[tuple(jj.T)], self.Z[tuple(jj.T)]], 1)
            out_x.append(.5*(xa + xb))
        return np.concatenate(out_k), np.concatenate(out_w), np.concatenate(out_x)


def run(rh, l, fields, kinds, eps=1e-7):
    C = Case(rh)
    R = C.R
    Pl = np.polynomial.legendre.legval(C.ct, [0]*l + [1])
    rows = []
    base = {k: C.deliver(C.psi0, k.partition("@")[0]) for k in kinds}
    _, wf, xf = C.faces_of(np.zeros(len(C.sup)))
    rf = np.linalg.norm(xf, axis=1); ctf = xf[:, 2]/rf
    Plf = np.polynomial.legendre.legval(ctf, [0]*l + [1])
    for field in fields:
        xr = C.xi_r(field, l, Pl)
        dpsi = C.psi0*Pl if field == "gauge" else -(C.r/R)*xr
        dkex = np.zeros_like(Plf) if field == "gauge" else (l - 1)*(l + 2)/R**2*Plf
        for kind in kinds:
            bk, _, fm = kind.partition("@")
            kp = C.deliver(C.psi0 + eps*dpsi, bk); km = C.deliver(C.psi0 - eps*dpsi, bk)
            dk = (kp - km)/(2*eps)
            dkf, _, _ = C.faces_of(dk, fm)
            ref = (l - 1)*(l + 2)/R**2*Plf
            S = np.sum(wf*dkf*ref)/np.sum(wf*ref*ref)
            rest = dkf - S*ref
            rel = np.sqrt(np.sum(wf*rest**2)/np.sum(wf*ref**2))
            base_err = np.sqrt(np.sum(wf*(C.faces_of(base[kind])[0] - 2/R)**2)/np.sum(wf))*R/2
            rows.append(dict(rh=rh, l=l, field=field, kind=kind, S=S, restRel=rel, baseErr=base_err,
                             nSup=len(C.sup), nFace=len(wf)))
            print("R/h=%5.1f l=%d %-11s %-4s  S=%+.4f  rest/ref=%.3e  base|dk|=%.1e" %
                  (rh, l, field, kind, S, rel, base_err), flush=True)
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rh", default="10,13.3,17.3,22.7,29.3")
    ap.add_argument("--l", default="2")
    ap.add_argument("--fields", default="smoothIn,kinked,gauge")
    ap.add_argument("--kinds", default="cell,ps,ht,hc")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    allrows = []
    for l in [int(x) for x in a.l.split(",")]:
        for rh in [float(x) for x in a.rh.split(",")]:
            allrows += run(rh, l, a.fields.split(","), a.kinds.split(","))
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(allrows[0].keys())); w.writeheader(); w.writerows(allrows)
