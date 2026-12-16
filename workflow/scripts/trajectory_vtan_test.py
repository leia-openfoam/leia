#!/usr/bin/env python3
"""Delta_s V from the velocity gradient along the trajectory: static test on the transported states
(2026-12-16, supervisor: "Estimate Delta_s V from the velocity gradient along the trajectory").

CONTEXT (STATUS 11.49 item 25). The first-order level-set-family map of the curvature,
    kappa_Sigma ~ kappa_c + psi_c (Delta_s V + |A|^2 V),   V = 1/|grad psi|,
keeps 51 to 62 % of the power deficit of the per-cell delivery on the transported oscillating droplet,
when Delta_s V comes from the Hessian of the quadratic fit. The distance model drops Delta_s V and keeps
the power. Delta_s V of the fitted quadric uses H only; the true Delta_s V of a transported psi also holds
third derivatives of psi, which a 27-point quadratic fit does not have.

DERIVED. Dpsi/Dt = 0 gives D(grad psi)/Dt = -(grad u)^T grad psi, so D ln|grad psi|/Dt = -n.(grad u).n and
D ln V/Dt = +n.(grad u).n: V follows the normal strain rate along the characteristic. Exactly, with the
inverse deformation gradient G = dX0/dx of the backward characteristic map x -> X0:
    grad psi(x, t) = G^T grad psi0(X0),
so V(x, t) = 1/|G^T grad psi0(X0)| needs the velocity and its gradient along the trajectory and the INITIAL
psi only. Delta_s V then needs second derivatives of V, not third derivatives of psi: a perturbation e of V
enters the map as psi_c e/h^2 = O(e/h), against O(e_psi/h^2) for the fit's Delta_s V.

METHOD OF THE TEST (offline, no solver run). The field run qvDropOscN80CellFields wrote U every 0.25 ms
(uniform N = 80). For each state time t_k and each cell centre x needed:
  1. integrate backward from t_k to 0: dX/ds = u(X, s), dG/ds = (grad u)(X, s) G, X(t_k) = x, G(t_k) = I;
     u trilinear in space between cell centres, linear in time between the writes; grad u by central
     differences of the written U; RK4 with 16 steps per write interval (--substeps);
  2. psi0 is the global quadric fitted to the written psi at t = 0 (exact for the quadratic profile);
  3. V_traj = 1/|G^T grad psi0(X0)|; psi_char = psi0(X0) (the characteristic solution, a diagnostic of how far
     the discrete psi has moved from it);
  4. per support cell: the production-type anchored quadratic fit of V_traj over the 26 neighbours gives
     grad V and Hess V; Delta_s V = tr(Hess V) - n.(Hess V).n - kappa_c n.grad V, with n, kappa_c, psi_c from the
     production fit of psi at the centre (as in level_set_family_map_test.py).
ARMS (columns of the dump, face value = mean of the two cells):
  pyLsf1Traj   kappa_c + psi_c (Delta_s V_traj + |A|^2 V_fit)    ONE variable against pyLsf1 (item 25)
  pyLsf1TrajV  kappa_c + psi_c (Delta_s V_traj + |A|^2 V_traj)   V of the |A|^2 term from the trajectory too

PRE-REGISTERED READ-OUT (2026-12-16, before the run; STATUS 11.49 item 26), power error in % of the initial
power by axisym_reference_curvature.py on the five states 0, 0.5, 1, 2, 3 ms:
  C0 control at t = 0 (G = I, V_traj exact): pyLsf1Traj within 0.2 %-points of pyLsf1.
  C1 integration: at 3 ms, half the substep changes the rms of Delta_s V_traj by less than 5 %.
  H  hypothesis "the fit's Delta_s V is biased on the transported psi": SUPPORTED if |pyLsf1Traj| stays
     within 2.5 % at every state (like the parallel surface) with a relative L2 at 2 and 3 ms not above
     pyLsf1's (1.65e-2, 2.30e-2). FALSIFIED if pyLsf1Traj stays within 1.5 %-points of pyLsf1 at 2 and 3 ms
     (-4.26, -5.34): then the trajectory and the fit agree on Delta_s V. Anything between is reported.
  How it could pass for the wrong reason: V_traj describes the characteristic solution, not the discrete
     psi. The script prints rms(psi_char - psi_c)/(|g| h); if that is O(1) cells, V_traj belongs to another
     field and a pass is not read as a property of the discrete psi.

Usage: trajectory_vtan_test.py --n 80 --length 0.006 --case <study case dir> --times t1 t2 ...
           --dump-in <name in cs/cell_<t>/> --dump-out <name> --cs <dir with cell_<t>/0/psi and dumps>
"""
import argparse
import csv
import os
import re

import numpy as np

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "lsf", os.path.join(os.path.dirname(os.path.abspath(__file__)), "level_set_family_map_test.py"))
lsf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lsf)


def read_field(path, ncells, ncomp):
    with open(path) as fh:
        txt = fh.read()
    i = txt.index("internalField")
    mu = re.compile(r"internalField\s+uniform\s+\(?([^;]*?)\)?\s*;").match(txt, i)
    if mu:
        v = np.array(mu.group(1).split(), dtype=float)
        return np.tile(v, (ncells, 1)) if ncomp > 1 else np.full(ncells, v[0])
    m = re.compile(r"\n(\d+)\s*\n\(").search(txt, i)
    start = m.end()
    end = txt.index("\n)\n", start)
    body = txt[start:end]
    if ncomp > 1:
        body = body.replace("(", " ").replace(")", " ")
    return np.array(body.split(), dtype=float)[: ncells*ncomp].reshape(ncells, ncomp) if ncomp > 1 \
        else np.array(body.split(), dtype=float)[:ncells]


def read_labels(path):
    with open(path) as fh:
        txt = fh.read()
    m = re.compile(r"\n(\d+)\s*\n\(").search(txt)
    nl = int(m.group(1))
    return np.array(txt[m.end():].split(None, nl)[:nl], dtype=np.int64)


def read_velocity(case, t, n, h, mode, mesh_cache={}):
    """The trace velocity at the cell centres, array [k, j, i, 3]. mode U: the written cell velocity.
    mode phi: fvc::reconstruct(phi) of the solver's projectedFlux trace; on the uniform hex mesh of a single
    blockMesh block it is u_x = (phi_west + phi_east)/(2 h^2), likewise for y and z (owner < neighbour, so the
    face normal of an internal face points in +x, +y or +z)."""
    nc = n**3
    if mode == "U":
        return read_field(os.path.join(case, t, "U"), nc, 3).reshape(n, n, n, 3)
    if "own" not in mesh_cache:
        own = read_labels(os.path.join(case, "constant", "polyMesh", "owner"))
        nei = read_labels(os.path.join(case, "constant", "polyMesh", "neighbour"))
        mesh_cache["own"], mesh_cache["nei"] = own[:len(nei)], nei
    own, nei = mesh_cache["own"], mesh_cache["nei"]
    if not os.path.exists(os.path.join(case, t, "phi")):      # t = 0: no flux written, U is uniform zero
        return read_field(os.path.join(case, t, "U"), nc, 3).reshape(n, n, n, 3)
    phi = read_field(os.path.join(case, t, "phi"), len(nei), 1)
    u = np.zeros((nc, 3))
    cnt = np.zeros((nc, 3))
    for comp, step in enumerate((1, n, n*n)):
        sel = (nei - own) == step
        np.add.at(u[:, comp], own[sel], phi[sel]); np.add.at(cnt[:, comp], own[sel], 1)
        np.add.at(u[:, comp], nei[sel], phi[sel]); np.add.at(cnt[:, comp], nei[sel], 1)
    u = u/np.maximum(cnt, 1)/h**2
    return u.reshape(n, n, n, 3)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--case", required=True)
    ap.add_argument("--cs", required=True)
    ap.add_argument("--times", nargs="+", required=True)
    ap.add_argument("--dump-in", default="dumpLsf.csv")
    ap.add_argument("--dump-out", default="dumpTraj.csv")
    ap.add_argument("--substeps", type=int, default=16)
    ap.add_argument("--stride", type=int, default=1, help="use every stride-th write of U (sampling test)")
    ap.add_argument("--velocity", default="U", choices=["U", "phi"], help="U, or reconstruct(phi) as the solver's trace")
    ap.add_argument("--save", default="", help="write Delta_s V per support cell to <cs>/cell_<t>/<save>.npz")
    a = ap.parse_args()
    n, L = a.n, a.length
    h = L/n
    nc = n**3
    wtimes = sorted([d for d in os.listdir(a.case) if re.fullmatch(r"[0-9.e+-]+", d)], key=float)[::a.stride]
    tw = np.array([float(t) for t in wtimes])
    print("write times:", " ".join(wtimes))
    # velocity and its gradient at every write, arrays [k, j, i, 12]
    UG = []
    for t in wtimes:
        U = read_velocity(a.case, t, n, h, a.velocity)   # [k, j, i, comp]
        gr = np.zeros((n, n, n, 3, 3))
        for comp in range(3):
            dz, dy, dx = np.gradient(U[..., comp], h)
            gr[..., comp, 0], gr[..., comp, 1], gr[..., comp, 2] = dx, dy, dz      # (grad u)_{comp, dir}
        UG.append(np.concatenate([U, gr.reshape(n, n, n, 9)], axis=-1))
    UG = np.array(UG)
    # psi0: the global quadric of the written t = 0 field
    p0 = read_field(os.path.join(a.case, wtimes[0], "psi"), nc, 1).reshape(n, n, n)
    kk, jj, ii = np.meshgrid(np.arange(n), np.arange(n), np.arange(n), indexing="ij")
    Xc = np.stack([(ii + 0.5)*h, (jj + 0.5)*h, (kk + 0.5)*h], axis=-1)
    band = np.abs(p0) < 0.5*np.max(np.abs(p0))*0.1
    Xb = Xc[band] - L/2
    x, y, z = Xb.T
    M = np.stack([np.ones_like(x), x, y, z, x*x, y*y, z*z, x*y, x*z, y*z], axis=1)
    cq, *_ = np.linalg.lstsq(M, p0[band], rcond=None)
    res = M @ cq - p0[band]
    print(f"psi0 quadric: {band.sum()} cells, rms residual {np.sqrt(np.mean(res**2)):.3e} "
          f"(max |psi0| in the band {np.max(np.abs(p0[band])):.3e})")
    A0 = np.array([[2*cq[4], cq[7], cq[8]], [cq[7], 2*cq[5], cq[9]], [cq[8], cq[9], 2*cq[6]]])
    b0 = cq[1:4]

    def psi0(X):
        d = X - L/2
        return cq[0] + d @ b0 + 0.5*np.einsum("ni,ij,nj->n", d, A0, d)

    def gpsi0(X):
        return b0 + (X - L/2) @ A0

    def interp(Xp, w):
        """Trilinear interpolation of UG[w] at points Xp (cell-centred grid, clamped)."""
        q = Xp/h - 0.5
        q = np.clip(q, 0, n - 1 - 1e-9)
        i0 = np.floor(q).astype(int)
        f = q - i0
        out = 0
        for dk in (0, 1):
            for dj in (0, 1):
                for di in (0, 1):
                    wgt = (f[:, 0] if di else 1 - f[:, 0])*(f[:, 1] if dj else 1 - f[:, 1])*(f[:, 2] if dk else 1 - f[:, 2])
                    out = out + wgt[:, None]*UG[w][i0[:, 2] + dk, i0[:, 1] + dj, i0[:, 0] + di]
        return out

    def field_at(Xp, s):
        k = int(np.clip(np.searchsorted(tw, s) - 1, 0, len(tw) - 2))
        th = (s - tw[k])/(tw[k + 1] - tw[k])
        v = (1 - th)*interp(Xp, k) + th*interp(Xp, k + 1)
        return v[:, :3], v[:, 3:].reshape(-1, 3, 3)

    def backward(Xp, tk, sub):
        X = Xp.copy()
        G = np.tile(np.eye(3), (len(X), 1, 1))
        kend = int(np.argmin(np.abs(tw - tk)))
        for k in range(kend, 0, -1):
            ds = -(tw[k] - tw[k - 1])/sub
            s = tw[k]
            for _ in range(sub):
                def f(Xv, Gv, sv):
                    u, gu = field_at(Xv, sv)
                    return u, np.einsum("nij,njk->nik", gu, Gv)
                k1x, k1g = f(X, G, s)
                k2x, k2g = f(X + 0.5*ds*k1x, G + 0.5*ds*k1g, s + 0.5*ds)
                k3x, k3g = f(X + 0.5*ds*k2x, G + 0.5*ds*k2g, s + 0.5*ds)
                k4x, k4g = f(X + ds*k3x, G + ds*k3g, s + ds)
                X = X + ds*(k1x + 2*k2x + 2*k3x + k4x)/6
                G = G + ds*(k1g + 2*k2g + 2*k3g + k4g)/6
                s = s + ds
        return X, G

    nb26 = np.array([(dk, dj, di) for dk in (-1, 0, 1) for dj in (-1, 0, 1) for di in (-1, 0, 1)
                     if (dk, dj, di) != (0, 0, 0)])
    D26 = nb26[:, ::-1].astype(float)
    xx, yy, zz = D26[:, 0], D26[:, 1], D26[:, 2]
    M9 = np.stack([xx, yy, zz, xx*xx, yy*yy, zz*zz, xx*yy, xx*zz, yy*zz], axis=-1)
    sw = 1.0/np.linalg.norm(D26, axis=1)
    P9 = np.linalg.pinv(M9*sw[:, None])          # 9 x 26, applied to sw*(f - f_c)

    def fit9(fc, fn):
        c = P9 @ (sw*(fn - fc))
        g = c[:3]/h
        H = np.array([[2*c[3], c[6], c[7]], [c[6], 2*c[4], c[8]], [c[7], c[8], 2*c[5]]])/h**2
        return g, H

    for t in a.times:
        cdir = os.path.join(a.cs, "cell_" + t)
        psi = read_field(os.path.join(cdir, "0", "psi"), nc, 1).reshape(n, n, n)
        rows = list(csv.DictReader(open(os.path.join(cdir, a.dump_in))))
        faces = []
        cells = set()
        for q in rows:
            X = np.array([float(q["x"]), float(q["y"]), float(q["z"])])
            frac = np.abs(X/h - np.round(X/h))
            ax = int(np.argmin(frac))
            cl = X.copy(); cl[ax] -= 0.5*h
            cr = X.copy(); cr[ax] += 0.5*h
            il = tuple(np.floor(cl/h).astype(int)[::-1])
            ir = tuple(np.floor(cr/h).astype(int)[::-1])
            faces.append((il, ir))
            cells.update([il, ir])
        support = sorted(cells)
        need = set()
        for c in support:
            need.add(c)
            for o in nb26:
                need.add(tuple(np.array(c) + o))
        need = sorted(need)
        pos = {c: m for m, c in enumerate(need)}
        Xn = np.array([[(c[2] + 0.5)*h, (c[1] + 0.5)*h, (c[0] + 0.5)*h] for c in need])
        tk = float(t)
        results = {}
        for sub in ([a.substeps, 2*a.substeps] if t == a.times[-1] else [a.substeps]):
            X0, G0 = backward(Xn, tk, sub)
            gp = np.einsum("nji,nj->ni", G0, gpsi0(X0))           # G^T grad psi0
            Vt = 1.0/np.linalg.norm(gp, axis=1)
            pchar = psi0(X0)
            lap_fit, lap_traj, k1, k1V, Vfitc = [], [], {}, {}, []
            for c in support:
                cidx = [pos[tuple(np.array(c) + o)] for o in nb26]
                pc = psi[c]
                g, H = fit9(pc, np.array([psi[tuple(np.array(c) + o)] for o in nb26]))
                lapsV, A2V, kc = lsf.map_terms(g, H)
                gm = np.linalg.norm(g)
                nn = g/gm
                gV, HV = fit9(Vt[pos[c]], Vt[cidx])
                lapT = np.trace(HV) - nn @ HV @ nn - kc*(nn @ gV)
                A2 = A2V*gm                                  # |A|^2
                k1[c] = kc + pc*(lapT + A2V)
                k1V[c] = kc + pc*(lapT + A2*Vt[pos[c]])
                lap_fit.append(lapsV); lap_traj.append(lapT); Vfitc.append(1.0/gm)
            lap_fit, lap_traj, Vfitc = map(np.array, (lap_fit, lap_traj, Vfitc))
            sidx = np.array([pos[c] for c in support])
            gmean = np.mean(1.0/Vfitc)
            results[sub] = (k1, k1V, lap_fit, lap_traj)
            pc_arr = np.array([psi[c] for c in support])
            print(f"t = {t}, substeps {sub}: {len(support)} support cells, {len(need)} cells integrated")
            print(f"   V_traj vs 1/|g_fit| at the centres: relative rms {np.sqrt(np.mean((Vt[sidx]/Vfitc - 1)**2)):.3e}")
            print(f"   psi_char - psi_c: rms {np.sqrt(np.mean((pchar[sidx] - pc_arr)**2))/gmean/h:.4f} h "
                  f"(in units of h |g|), max {np.max(np.abs(pchar[sidx] - pc_arr))/gmean/h:.4f} h")
            print(f"   Delta_s V: fit rms {np.sqrt(np.mean(lap_fit**2)):.4e}, trajectory rms "
                  f"{np.sqrt(np.mean(lap_traj**2)):.4e}, rms difference {np.sqrt(np.mean((lap_fit - lap_traj)**2)):.4e}, "
                  f"corr {np.corrcoef(lap_fit, lap_traj)[0, 1]:+.3f}")
        if a.save:
            np.savez(os.path.join(cdir, a.save + ".npz"), cells=np.array(support),
                     lap_fit=results[a.substeps][2], lap_traj=results[a.substeps][3])
        if len(results) == 2:
            l1, l2 = results[a.substeps][3], results[2*a.substeps][3]
            print(f"   C1: rms Delta_s V_traj changes by {abs(np.sqrt(np.mean(l2**2))/np.sqrt(np.mean(l1**2)) - 1)*100:.3f} % "
                  f"with half the substep (rms difference {np.sqrt(np.mean((l1 - l2)**2)):.3e})")
        k1, k1V = results[a.substeps][0], results[a.substeps][1]
        for q, (il, ir) in zip(rows, faces):
            q["pyLsf1Traj_fp0"] = 0.5*(k1[il] + k1[ir])
            q["pyLsf1TrajV_fp0"] = 0.5*(k1V[il] + k1V[ir])
        if not a.dump_out:
            continue
        with open(os.path.join(cdir, a.dump_out), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
