#!/usr/bin/env python3
"""R1: where does the adapted mesh lose the forward-backward cancellation of the deformation flow?

Usage:
  amr_reversibility_r1.py <adapted case> <uniform case> --out <dir> [--base-n 32] [--levels 2]
                          [--T 3.0] [--far 100000] [--jobs 12]

Both cases are the 3D deformation flow (quadraticSphere, centre 0.35, radius 0.15, T = 3), run in
parallel, with psi written every k steps by function objects (the adapted case also writes the
cell centres C and the cell volumes V). Nothing is reconstructed: the script reads the processor
directories. The uniform case needs 0/C (serial writeCellCentres before decomposePar) and
processor*/constant/polyMesh/cellProcAddressing.

QUESTION (supervisor 2026-12-04). On the uniform mesh the errors of the forward half of the
reversed flow cancel to a large part in the backward half. On the adapted mesh they cancel less.
Which part of the operator sequence breaks the cancellation: the merge (restriction R) of a group
of cells, the transport on the coarse cells, or the refinement (prolongation P) when the interface
comes back? R then P is not the identity on a field that is not quadratic at the coarse scale.

PARCELS. The exact psi is constant along a trajectory; the flow map over [0, t] is the flow of
v0 over the pseudo-time s(t) = (T/pi) sin(pi t/T) (sl_exact_field.py), so a parcel at x at t = 0
is at x again at T. Two sets of parcels, at centres of the finest lattice (h_f = 1/(base_n 2^L)):
  NEAR  the centres with |psi_0| < 6 h_f (the interface and the cells its stencils read);
  FAR   --far random centres of the whole domain (fixed seed).
At every written time t_k each parcel is at X(t_k). The script reads the psi of the cell that
contains X(t_k), on the adapted and on the uniform mesh, and its error against the exact psi AT
THAT CELL CENTRE: e = psi_h(c) - psi_e(c, t_k).

TIME STEP (amendment of 2026-12-04, before the data): both runs use the SAME FIXED time step,
dt = 3/3200 (Co <= 0.3 at the finest size), so that their writes fall at the same instants. With
the CFL law of the study (maxCo 0.3) the two meshes take different time steps, and a first test
showed that interpolating the uniform parcel errors in time averages the errors of different
cells and biases the uniform error low (those runs were stopped and marked _VOID_). The script
still interpolates linearly in time if the written times differ (then it prints the largest
mismatch); with equal steps the weights are 0 or 1. Second amendment (2026-12-04, before a valid
read-out): the adapted solver advances the time index by 15 in its initial adaptation, so its
function objects write at the steps 5 + 20 k; the uniform run writes every 5 steps, and only its
writes at the adapted times are read (mismatch 0). The adapted case gets C and V at T by
postProcess.

READ-OUTS (pre-registered in the header of this file and in STATUS 11.47 U8, before the runs):
  R1-0 control: the shape error at T of the two runs (solver CSV). With the CFL law the ratio
       is 1.111 (config/slAmr/amrDeformationNoUnrefineB16B32.yaml); with the fixed step it is
       reported, and R1 is meaningful only if it is >= 1.05.
  R1-A mesh asymmetry (reported): the volume share where level(x, t) differs from
       level(x, T - t), split into "finer in the forward half" and "finer in the backward half".
  R1-B where the excess is: a NEAR parcel is in group G1 if the 7^3 block of finest cells around
       X(t_k) contains a cell below the finest level at some written time (a stencil of the fit
       read a coarse cell), else G0. PREDICTION: at least 80 % of the excess
       sum(|e_a(T)| - |e_u(T)|) over the NEAR parcels is carried by G1, and G0 has
       mean |e_a(T)| / mean |e_u(T)| <= 1.02.
  R1-C map against transport (FAR and NEAR parcels): every interval (t_{k-1}, t_k) is classed by
       the level of the containing adapted cell: fine (finest at both), coarse (the same level
       below the finest at both), merge (level fell), refine (level rose). Ratio
       R = sum |e_a,k - e_a,k-1| / sum |e_u,k - e_u,k-1| per class. PREDICTION: R_coarse >= 3
       (the coarse transport commits the error) and R_merge <= 1.5 R_coarse (the merge map adds
       little). FALSIFIED (map dominates) if R_merge > 3 R_coarse.
  R1-D cancellation (reported): per parcel |e(T)| / |e(t_half)| (t_half the written time
       nearest T/2), the median per group and mesh; the uniform mesh shows how much cancels.
  R1-E false crossings (reported): FAR parcels with sign(psi_h) != sign(psi_e) and
       |psi_e| > 4 h_f at some written time, adapted against uniform.
FALSIFIED as a whole if R1-B fails: then the excess does not come from the coarse regions.

R1-H (pre-registered 2026-12-04 after R1-B failed and R1g, guard 9, left the ratio at 1.319):
  the path is ADVECTION of fluid that was merged. Two flags per finest lattice point, carried
  with the exact flow map from write to write (nearest lattice point at the earlier write):
      everFine(x, t_k) = fine now, or everFine at the foot at t_{k-1};
      merged(x, t_k)   = merged at the foot, or (not fine now and everFine at the foot).
  merged marks fluid that was in a finest cell at an earlier write and in a coarser cell later.
  Such fluid is fine again when the band comes back, so the level test of R1-B does not see it.
  Exposure of a NEAR parcel: E3 = the number of writes at which the 3^3 block of finest cells
  around X(t_k) (the stencil of the fit) contains merged fluid; E7 the same for the 7^3 block.
  PREDICTION: the parcels with E7 > 0 carry at least 80 % of the excess at T, the parcels with
  E7 = 0 have mean |e_a(T)| / mean |e_u(T)| <= 1.05, and the ratio grows with E3 (bins 0,
  1-10, 11-40, > 40 writes). FALSIFIED if the parcels with E7 = 0 are at least 20 % of the NEAR
  parcels and have a ratio >= 1.25: then returned merged fluid is not the path either.

Output: <out>/r1_summary.txt, <out>/r1_intervals.csv, <out>/r1_asymmetry.csv, <out>/r1_timeseries.csv
(R1-T: the mean parcel errors of both meshes at every write).
"""
import argparse
import os
import re
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deformation_event_fields import read_list  # noqa: E402
from sl_exact_field import v0_deformation, trace_back  # noqa: E402

C0 = np.array([0.35, 0.35, 0.35])
R0 = 0.15
DS = 0.005


def read_scalar(path, n):
    """A scalar internalField; a processor whose cells are all equal has `uniform <v>`."""
    txt = open(path, errors="replace").read(4096)
    m = re.search(r"internalField\s+uniform\s+([^;\s]+)\s*;", txt)
    if m:
        return np.full(n, float(m.group(1)))
    return read_list(path)


def psi0(X):
    d = X - C0.reshape(3, 1)
    return ((d**2).sum(axis=0) - R0*R0)/(2*R0)


def s_of(t, T):
    return (T/np.pi)*np.sin(np.pi*t/T)


def exact(P, t, T):
    """Exact psi at the points P[3, n] at time t."""
    return psi0(trace_back(P.copy(), v0_deformation, s_of(t, T), DS))


def forward(X0, t, T):
    """Positions at time t of the parcels that are at X0[3, n] at t = 0."""
    return trace_back(X0.copy(), v0_deformation, -s_of(t, T), DS)


def proc_dirs(case):
    return sorted((os.path.join(case, d) for d in os.listdir(case) if d.startswith("processor")),
                  key=lambda p: int(p.rsplit("processor", 1)[1]))


def times_of(case, need):
    p0 = proc_dirs(case)[0]
    out = []
    for d in os.listdir(p0):
        try:
            t = float(d)
        except ValueError:
            continue
        if t > 0 and all(os.path.exists(os.path.join(p0, d, f)) for f in need):
            out.append((t, d))
    return sorted(out)


# ------------------------------------------------------------------ globals of the workers
G = {}


def init_worker(cfg):
    G.update(cfg)


def lattice_index(X, nf):
    i = np.clip(np.floor(X*nf).astype(np.int64), 0, nf - 1)
    return i[0] + nf*(i[1] + nf*i[2])


def min_filter7(a):
    """Minimum over the 7^3 block (separable, clamped at the walls)."""
    out = a
    for ax in range(3):
        m = out.copy()
        n = out.shape[ax]
        for sh in (1, 2, 3):
            lo = np.take(out, np.r_[np.zeros(sh, int), np.arange(n - sh)], axis=ax)
            hi = np.take(out, np.r_[np.arange(sh, n), np.full(sh, n - 1)], axis=ax)
            m = np.minimum(m, np.minimum(lo, hi))
        out = m
    return out


def max_filter(a, r):
    """Maximum over the (2r+1)^3 block (separable, clamped at the walls)."""
    out = a
    for ax in range(3):
        m = out.copy()
        n = out.shape[ax]
        for sh in range(1, r + 1):
            lo = np.take(out, np.r_[np.zeros(sh, int), np.arange(n - sh)], axis=ax)
            hi = np.take(out, np.r_[np.arange(sh, n), np.full(sh, n - 1)], axis=ax)
            m = np.maximum(m, np.maximum(lo, hi))
        out = m
    return out


def adapted_time(item):
    t, d = item
    nf, L, T = G["nf"], G["L"], G["T"]
    psi, C, V = [], [], []
    for p in G["aprocs"]:
        psi.append(read_list(os.path.join(p, d, "psi")))
        C.append(read_list(os.path.join(p, d, "C"), vector=True))
        V.append(read_scalar(os.path.join(p, d, "V"), len(psi[-1])))
    psi = np.concatenate(psi); C = np.concatenate(C); V = np.concatenate(V)
    hf = 1.0/nf
    hc = np.cbrt(V)
    lev = np.clip(np.rint(L - np.log2(hc/hf)).astype(int), 0, L)
    k = 2**(L - lev)                                     # finest cells per edge
    lo = np.rint((C - 0.5*hc[:, None])/hf).astype(np.int64)
    idx = np.full(nf**3, -1, np.int64)
    for kk in np.unique(k):
        sel = np.where(k == kk)[0]
        o = np.arange(kk)
        for a in o:
            for b in o:
                for c in o:
                    ii = (lo[sel, 0] + a) + nf*((lo[sel, 1] + b) + nf*(lo[sel, 2] + c))
                    idx[ii] = sel
    if (idx < 0).any():
        raise SystemExit(f"t = {d}: {int((idx < 0).sum())} finest cells not covered")
    lev3 = lev[idx].reshape(nf, nf, nf).astype(np.int8)    # [k, j, i]
    nbmin = min_filter7(lev3).reshape(-1)
    res = {"t": t, "lev": lev3.reshape(-1)}
    for name, X0 in (("near", G["near"]), ("far", G["far"])):
        X = forward(X0, t, T)
        li = lattice_index(X, nf)
        cell = idx[li]
        cc = C[cell].T
        pe = exact(cc, t, T)
        res[name] = {"lev": lev[cell].astype(np.int8), "nb": nbmin[li],
                     "e": psi[cell] - pe, "psi": psi[cell], "pe": pe}
    return res


def uniform_time(item):
    t, d = item
    nf, T = G["nf"], G["T"]
    psi = np.empty(nf**3)
    for p, addr in zip(G["uprocs"], G["uaddr"]):
        psi[addr] = read_list(os.path.join(p, d, "psi"))
    res = {"t": t}
    for name, X0 in (("near", G["near"]), ("far", G["far"])):
        X = forward(X0, t, T)
        li = lattice_index(X, nf)
        cc = G["uC"][li].T
        pe = exact(cc, t, T)
        res[name] = {"e": psi[li] - pe, "psi": psi[li], "pe": pe}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("adapted")
    ap.add_argument("uniform")
    ap.add_argument("--out", required=True)
    ap.add_argument("--base-n", type=int, default=32)
    ap.add_argument("--levels", type=int, default=2)
    ap.add_argument("--T", type=float, default=3.0)
    ap.add_argument("--far", type=int, default=100000)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--tmax", type=float, default=None, help="only times <= tmax (a test on a running case)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    nf = a.base_n*2**a.levels
    hf = 1.0/nf

    # uniform lattice: cell order of blockMesh (x fastest); checked against 0/C
    uC = read_list(os.path.join(a.uniform, "0", "C"), vector=True)
    x = (np.arange(nf) + 0.5)*hf
    Z, Y, X = np.meshgrid(x, x, x, indexing="ij")
    lat = np.stack([X.reshape(-1), Y.reshape(-1), Z.reshape(-1)], axis=1)
    if uC.shape != lat.shape or np.abs(uC - lat).max() > 1e-9:
        raise SystemExit("uniform cell order is not the lattice order")
    uprocs = proc_dirs(a.uniform)
    uaddr = [read_list(os.path.join(p, "constant", "polyMesh", "cellProcAddressing"), dtype=np.int64)
             for p in uprocs]

    p0 = psi0(lat.T)
    near = lat[np.abs(p0) < 6*hf].T.copy()
    rng = np.random.default_rng(20261204)
    far = lat[rng.choice(len(lat), size=a.far, replace=False)].T.copy()
    near_d = np.abs(psi0(near))/hf                       # distance class in finest cells

    aprocs = proc_dirs(a.adapted)
    at = times_of(a.adapted, ("psi", "C", "V"))
    ut = times_of(a.uniform, ("psi",))
    # only the uniform writes at the adapted times (the uniform run may write more often)
    tas = np.array([x[0] for x in at])
    ut = [x for x in ut if np.abs(tas - x[0]).min() < 1e-6]
    if a.tmax is not None:
        at = [x for x in at if x[0] <= a.tmax]; ut = [x for x in ut if x[0] <= a.tmax + 0.05]
    cfg = {"nf": nf, "L": a.levels, "T": a.T, "near": near, "far": far, "aprocs": aprocs,
           "uprocs": uprocs, "uaddr": uaddr, "uC": lat}
    with Pool(a.jobs, initializer=init_worker, initargs=(cfg,)) as pool:
        A = pool.map(adapted_time, at)
        U = pool.map(uniform_time, ut)
    ta = np.array([r["t"] for r in A]); tu = np.array([r["t"] for r in U])
    # the uniform parcel values at every adapted time, linear in time between the two uniform
    # writes around it (the two runs take different time steps, so their writes differ)
    def at_time(t):
        j = int(np.clip(np.searchsorted(tu, t) - 1, 0, len(tu) - 2))
        w = float(np.clip((t - tu[j])/(tu[j + 1] - tu[j]), 0.0, 1.0))
        r = {"t": t}
        for name in ("near", "far"):
            r[name] = {k: (1 - w)*U[j][name][k] + w*U[j + 1][name][k] for k in ("e", "psi", "pe")}
        return r
    pu = [at_time(t) for t in ta]
    lines = [f"R1: adapted {a.adapted} ({len(A)} times), uniform {a.uniform} ({len(U)} times), "
             f"finest h = 1/{nf}; NEAR {near.shape[1]} parcels, FAR {far.shape[1]}",
             "largest mismatch of the written times adapted - uniform: %.3g (interpolated linearly)" % max(np.abs(tu[np.clip(np.searchsorted(tu, t), 0, len(tu) - 1)] - t) for t in ta)]

    # R1-A mesh asymmetry
    rows = []
    for k, r in enumerate(A):
        if r["t"] > a.T/2:
            continue
        j = int(np.argmin(np.abs(ta - (a.T - r["t"]))))
        la, lb = r["lev"], A[j]["lev"]
        rows.append((r["t"], ta[j], (la > lb).mean(), (la < lb).mean(), (la < a.levels).mean(), (lb < a.levels).mean()))
    with open(os.path.join(a.out, "r1_asymmetry.csv"), "w") as f:
        f.write("t,t_mirror,finer_forward,finer_backward,coarse_share_t,coarse_share_mirror\n")
        for row in rows:
            f.write(",".join("%.6g" % v for v in row) + "\n")
    if rows:
        ff = np.array([r[2] for r in rows]); fb = np.array([r[3] for r in rows])
        lines.append("R1-A volume share with level(t) != level(T - t): finer forward mean %.4f max %.4f; "
                     "finer backward mean %.4f max %.4f (%d pairs)" % (ff.mean(), ff.max(), fb.mean(), fb.max(), len(rows)))

    # R1-B groups of the NEAR parcels
    nb_hist = np.stack([r["near"]["nb"] for r in A])          # [time, parcel]
    G1 = (nb_hist < a.levels).any(axis=0)
    eaT = np.abs(A[-1]["near"]["e"]); euT = np.abs(pu[-1]["near"]["e"])
    exc = eaT - euT
    lines.append("R1-B at t = %.6g (uniform %.6g): NEAR parcels G1 %d, G0 %d" % (A[-1]["t"], pu[-1]["t"], G1.sum(), (~G1).sum()))
    tot = exc.sum()
    for nm, s in (("all", np.ones_like(G1)), ("G0", ~G1), ("G1", G1)):
        if s.any():
            lines.append("   %-3s mean|e_a(T)| %.4e  mean|e_u(T)| %.4e  ratio %.4f  excess share %.3f" %
                         (nm, eaT[s].mean(), euT[s].mean(), eaT[s].mean()/euT[s].mean(), exc[s].sum()/tot if tot != 0 else np.nan))
    for lo, hi in ((0, 1), (1, 3), (3, 6)):
        s = (near_d >= lo) & (near_d < hi)
        for nm, g in (("G0", s & ~G1), ("G1", s & G1)):
            if g.any():
                lines.append("   |psi_0| in [%d, %d) h_f %s: %6d parcels, ratio %.4f" % (lo, hi, nm, g.sum(), eaT[g].mean()/euT[g].mean()))
    lines.append("   total excess sum(|e_a| - |e_u|) = %.4e" % tot)

    # R1-T time history of the parcel errors (when does the excess appear?)
    with open(os.path.join(a.out, "r1_timeseries.csv"), "w") as f:
        f.write("t,near_ea,near_eu,near_ratio,near01_ratio,farfine_ea,farfine_eu,farfine_ratio,"
                "farcoarse_ea,farcoarse_eu,farcoarse_ratio,far_coarse_share\n")
        n01 = near_d < 1
        for r, q in zip(A, pu):
            ea, eu = np.abs(r["near"]["e"]), np.abs(q["near"]["e"])
            fa, fu = np.abs(r["far"]["e"]), np.abs(q["far"]["e"])
            fine = r["far"]["lev"] == a.levels
            row = [r["t"], ea.mean(), eu.mean(), ea.mean()/eu.mean(), ea[n01].mean()/eu[n01].mean(),
                   fa[fine].mean(), fu[fine].mean(), fa[fine].mean()/fu[fine].mean(),
                   fa[~fine].mean() if (~fine).any() else np.nan, fu[~fine].mean() if (~fine).any() else np.nan,
                   fa[~fine].mean()/fu[~fine].mean() if (~fine).any() else np.nan, (~fine).mean()]
            f.write(",".join("%.6g" % v for v in row) + "\n")
    lines.append("R1-T near ratio mean|e_a|/mean|e_u| at t = " + ", ".join(
        "%.2f: %.3f" % (A[k]["t"], np.abs(A[k]["near"]["e"]).mean()/np.abs(pu[k]["near"]["e"]).mean())
        for k in [int(np.argmin(np.abs(ta - x*a.T))) for x in (0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0)]))

    # R1-H history flags (fluid that was fine and then coarse), carried with the exact flow map
    latT = lat.T.copy()
    everFine = merged = None
    E3 = np.zeros(near.shape[1], int); E7 = np.zeros(near.shape[1], int)
    share = []
    for k, r in enumerate(A):
        fineNow = r["lev"] == a.levels
        if k == 0:
            everFine = fineNow.copy(); merged = np.zeros_like(fineNow)
        else:
            Y = trace_back(latT.copy(), v0_deformation, s_of(r["t"], a.T) - s_of(A[k - 1]["t"], a.T), DS)
            li = lattice_index(Y, nf)
            efp, mgp = everFine[li], merged[li]
            merged = mgp | (~fineNow & efp)
            everFine = fineNow | efp
        m = merged.reshape(nf, nf, nf).astype(np.uint8)
        lp = lattice_index(forward(near, r["t"], a.T), nf)
        E3 += max_filter(m, 1).reshape(-1)[lp]
        E7 += max_filter(m, 3).reshape(-1)[lp]
        share.append((r["t"], merged.mean(), (merged & fineNow).mean()))
    kh0 = int(np.argmin(np.abs(ta - a.T/2)))
    lines.append("R1-H volume share of merged fluid: at T/2 %.4f (of it in finest cells again %.4f), at T %.4f (%.4f)" %
                 (share[kh0][1], share[kh0][2], share[-1][1], share[-1][2]))
    H1 = E7 > 0
    for nm, sel in (("E7 = 0", ~H1), ("E7 > 0", H1)):
        if sel.any():
            lines.append("   %s: %6d parcels (%.3f), ratio %.4f, excess share %.3f" %
                         (nm, sel.sum(), sel.mean(), eaT[sel].mean()/euT[sel].mean(), exc[sel].sum()/tot if tot != 0 else np.nan))
    for lo, hi in ((0, 1), (1, 11), (11, 41), (41, 10**9)):
        sel = (E3 >= lo) & (E3 < hi)
        if sel.any():
            lines.append("   E3 in [%d, %s): %6d parcels, mean|e_a(T)| %.4e, mean|e_u(T)| %.4e, ratio %.4f" %
                         (lo, "inf" if hi > 10**8 else str(hi), sel.sum(), eaT[sel].mean(), euT[sel].mean(), eaT[sel].mean()/euT[sel].mean()))
    cc = np.corrcoef(E3, exc)[0, 1] if E3.std() > 0 else np.nan
    lines.append("   correlation of E3 with the excess |e_a| - |e_u| at T: %.3f" % cc)

    # R1-C intervals
    with open(os.path.join(a.out, "r1_intervals.csv"), "w") as f:
        f.write("set,class,n,sum_de_adapted,sum_de_uniform,ratio\n")
        for name in ("near", "far"):
            la = np.stack([r[name]["lev"] for r in A]).astype(int)
            ea = np.stack([r[name]["e"] for r in A]); eu = np.stack([q[name]["e"] for q in pu])
            dA = np.abs(np.diff(ea, axis=0)); dU = np.abs(np.diff(eu, axis=0))
            l0, l1 = la[:-1], la[1:]
            cls = {"fine": (l0 == a.levels) & (l1 == a.levels),
                   "coarse": (l0 == l1) & (l0 < a.levels),
                   "merge": l1 < l0, "refine": l1 > l0}
            Rc = {}
            for c, m in cls.items():
                n = int(m.sum())
                sa, su = dA[m].sum(), dU[m].sum()
                Rc[c] = sa/su if su > 0 else np.nan
                f.write("%s,%s,%d,%.6e,%.6e,%.4f\n" % (name, c, n, sa, su, Rc[c]))
            lines.append("R1-C %s: " % name + ", ".join("R_%s %.3f (n %d)" % (c, Rc[c], int(cls[c].sum())) for c in cls))
            # R1-D cancellation
            kh = int(np.argmin(np.abs(ta - a.T/2)))
            for mesh, E in (("adapted", ea), ("uniform", eu)):
                ratio = np.abs(E[-1])/np.maximum(np.abs(E[kh]), 1e-300)
                if name == "near":
                    lines.append("R1-D near %s: median |e(T)|/|e(T/2)| G0 %.4f G1 %.4f" %
                                 (mesh, np.median(ratio[~G1]) if (~G1).any() else np.nan, np.median(ratio[G1]) if G1.any() else np.nan))
                else:
                    lines.append("R1-D far  %s: median |e(T)|/|e(T/2)| %.4f" % (mesh, np.median(ratio)))
            if name == "far":
                pa = np.stack([r[name]["psi"] for r in A]); pe = np.stack([r[name]["pe"] for r in A])
                qa = np.stack([q[name]["psi"] for q in pu]); qe = np.stack([q[name]["pe"] for q in pu])
                wa = ((np.sign(pa) != np.sign(pe)) & (np.abs(pe) > 4*hf)).any(axis=0)
                wu = ((np.sign(qa) != np.sign(qe)) & (np.abs(qe) > 4*hf)).any(axis=0)
                lines.append("R1-E far parcels with a false sign (|psi_e| > 4 h_f) at some time: adapted %d, uniform %d" % (wa.sum(), wu.sum()))
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(a.out, "r1_summary.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
