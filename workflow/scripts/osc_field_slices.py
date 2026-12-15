#!/usr/bin/env python3
"""Field analysis of the oscillating droplet (2026-12-15, the field runs qvDropOscN80*Fields).

Reads the reconstructed ascii fields of a uniform single-block blockMesh case (cell index
i + N j + N^2 k, x fastest) and writes, per arm and instant:
  * slices through the drop centre (plane z = centre): alpha, kappa (cell field), |U|,
    p_rgh, and the non-mode velocity |U - U_fit|;
  * profiles along the interface: for the interface cells (0.02 < alpha < 0.98) the cell
    curvature, the normal velocity u.n and the capillary power density
    kappa (U . grad alpha) in bins of the polar angle about the long (x) axis;
  * the mode fit: inside the drop (alpha > 0.999 and r < 0.8 R) Lamb's mode-2 velocity is a
    LINEAR field u = A (x - c) with A traceless and symmetric (DERIVED: the interior
    solution of the n = 2 mode is grad(r^2 P2), a linear field). The script fits a general
    linear field by least squares and reports the fitted A, the kinetic energy of the fit
    and of the residual (the velocity that is not mode 2), inside and in the interface band.

Usage: osc_field_slices.py --out DIR --n 80 --length 0.006 arm=CASE_DIR [arm=CASE_DIR ...]
       --times 0.0005 0.001 ...
"""
import argparse
import os
import re

import numpy as np
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl-leia")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_internal(path, ncells):
    with open(path) as fh:
        txt = fh.read()
    m = re.search(r"internalField\s+(uniform|nonuniform)", txt)
    if m.group(1) == "uniform":
        val = txt[m.end():txt.index(";", m.end())].strip()
        if val.startswith("("):
            v = np.array([float(x) for x in val.strip("()").split()])
            return np.tile(v, (ncells, 1))
        return np.full(ncells, float(val))
    start = txt.index("(", txt.index("List<", m.end())) + 1
    # the list length precedes the "(", the data end at the matching ")" before ";"
    end = txt.index("\n)\n", start)
    body = txt[start:end]
    if "(" in body[:200]:
        arr = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float)
        return arr.reshape(-1, 3)
    return np.array(body.split(), dtype=float)


def time_dir(case, t):
    best = None
    for d in os.listdir(case):
        try:
            v = float(d)
        except ValueError:
            continue
        if best is None or abs(v - t) < abs(best[0] - t):
            best = (v, d)
    return os.path.join(case, best[1]), best[0]


def load_state(case, t, n):
    d, tv = time_dir(case, t)
    nc = n**3
    f = {}
    for name in ("alpha.water", "kappa", "p_rgh", "psi"):
        p = os.path.join(d, name)
        if os.path.exists(p):
            f[name] = read_internal(p, nc).reshape(n, n, n)   # [k, j, i]
    f["U"] = read_internal(os.path.join(d, "U"), nc).reshape(n, n, n, 3)
    return f, tv


def mode_fit(x, y, z, U, alpha, c, R):
    r = np.sqrt((x - c[0])**2 + (y - c[1])**2 + (z - c[2])**2)
    inside = (alpha > 0.999) & (r < 0.8*R)
    X = np.stack([x[inside] - c[0], y[inside] - c[1], z[inside] - c[2],
                  np.ones(inside.sum())], axis=1)
    A = np.zeros((3, 3)); b = np.zeros(3)
    for i in range(3):
        coef, *_ = np.linalg.lstsq(X, U[..., i][inside], rcond=None)
        A[i] = coef[:3]; b[i] = coef[3]
    Ufit = np.stack([A[i, 0]*(x - c[0]) + A[i, 1]*(y - c[1]) + A[i, 2]*(z - c[2]) + b[i]
                     for i in range(3)], axis=-1)
    return A, b, Ufit, inside


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=80)
    ap.add_argument("--length", type=float, default=0.006)
    ap.add_argument("--radius", type=float, default=1e-3)
    ap.add_argument("--times", type=float, nargs="+", required=True)
    ap.add_argument("arms", nargs="+")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    n, L, R = a.n, a.length, a.radius
    h = L/n
    xc = (np.arange(n) + 0.5)*h
    z3, y3, x3 = np.meshgrid(xc, xc, xc, indexing="ij")
    c = np.array([L/2, L/2, L/2])
    kc = n//2   # the plane z = c lies on a face plane for even n: average the two layers
    arms = [s.split("=", 1) for s in a.arms]
    nbins = 12
    report = open(os.path.join(a.out, "report.txt"), "w")

    def say(s):
        print(s); report.write(s + "\n")

    for t in a.times:
        keep_arm = {}
        fig, ax = plt.subplots(len(arms), 5, figsize=(22, 4.4*len(arms)), squeeze=False)
        fig2, ax2 = plt.subplots(1, 3, figsize=(18, 4.6))
        for ia, (arm, case) in enumerate(arms):
            f, tv = load_state(case, t, n)
            al, U = f["alpha.water"], f["U"]
            A, b, Ufit, inside = mode_fit(x3, y3, z3, U, al, c, R)
            res = U - Ufit
            V = h**3
            rho = 1000.0
            band = (al > 0.02) & (al < 0.98)
            ke_fit_in = 0.5*rho*V*np.sum(np.sum(Ufit**2, -1)[inside])
            ke_res_in = 0.5*rho*V*np.sum(np.sum(res**2, -1)[inside])
            ke_res_band = 0.5*rho*V*np.sum(np.sum(res**2, -1)[band])
            ke_band = 0.5*rho*V*np.sum(np.sum(U**2, -1)[band])
            say(f"t={tv*1e3:.3f} ms {arm}: A diag ({A[0,0]:+.4e} {A[1,1]:+.4e} {A[2,2]:+.4e}) "
                f"off ({A[0,1]:+.2e} {A[0,2]:+.2e} {A[1,2]:+.2e}) trace {np.trace(A):+.2e} | "
                f"KE fit(inside) {ke_fit_in:.3e} residual(inside) {ke_res_in:.3e} "
                f"({ke_res_in/max(ke_fit_in,1e-300):.2e}) | band: KE {ke_band:.3e} "
                f"non-mode {ke_res_band:.3e} ({ke_res_band/max(ke_band,1e-300):.2e})")
            # interface profiles
            gz, gy, gx = np.gradient(al, h)
            udg = U[..., 0]*gx + U[..., 1]*gy + U[..., 2]*gz
            dx, dy, dz = x3 - c[0], y3 - c[1], z3 - c[2]
            rr = np.sqrt(dx**2 + dy**2 + dz**2)
            cth = dx/np.maximum(rr, 1e-300)
            bi = np.minimum(((cth + 1)/2*nbins).astype(int), nbins - 1)
            kap = f.get("kappa")
            P = (kap if kap is not None else 0*al)*udg*V
            # vorticity: the mode flow is irrotational (DERIVED, Lamb's inviscid mode), so the
            # vorticity in the band is made by the non-gradient part of the capillary force
            # (and by the viscous boundary layer of the mode)
            dUz = [np.gradient(U[..., i], h) for i in range(3)]   # dUz[i][axis], axis 0 = z
            wx = dUz[2][1] - dUz[1][0]
            wy = dUz[0][0] - dUz[2][2]
            wz = dUz[1][2] - dUz[0][1]
            wmag = np.sqrt(wx**2 + wy**2 + wz**2)
            # kappa scatter: residual of a smooth fit in cos^2(theta) (degree 4) over the band;
            # the drop is axisymmetric about x (the fitted A has equal y and z entries)
            if kap is not None and band.any():
                q = cth[band]**2
                M = np.stack([q**k for k in range(5)], axis=1)
                co, *_ = np.linalg.lstsq(M, kap[band], rcond=None)
                dk = np.full(al.shape, np.nan)
                dk[band] = kap[band] - M @ co
            else:
                dk = np.full(al.shape, np.nan)
            keep_arm[arm] = dict(U=U, wmag=wmag, dk=dk, al=al)
            say(f"   band: rms vorticity {np.sqrt(np.mean(wmag[band]**2)):.3e} 1/s, "
                f"rms kappa scatter about the smooth fit {np.sqrt(np.nanmean(dk[band]**2)):.2f} 1/m")
            prof_k, prof_ks, prof_P, prof_res = [], [], [], []
            prof_w, prof_dk = [], []
            for k in range(nbins):
                m = band & (bi == k)
                prof_k.append(np.mean(kap[m]) if kap is not None and m.any() else np.nan)
                prof_ks.append(np.std(kap[m]) if kap is not None and m.any() else np.nan)
                prof_P.append(np.sum(P[m]))
                prof_res.append(np.sqrt(np.mean(np.sum(res**2, -1)[m])) if m.any() else np.nan)
                prof_w.append(np.sqrt(np.mean(wmag[m]**2)) if m.any() else np.nan)
                prof_dk.append(np.sqrt(np.nanmean(dk[m]**2)) if m.any() else np.nan)
            cb = (np.arange(nbins) + 0.5)/nbins*2 - 1
            say("   bins cos(theta):        " + " ".join("%+7.2f" % v for v in cb))
            say("   kappa mean (1/m):       " + " ".join("%7.1f" % v for v in prof_k))
            say("   kappa std  (1/m):       " + " ".join("%7.1f" % v for v in prof_ks))
            say("   power kappa U.grad(a):  " + " ".join("%+.1e" % v for v in prof_P))
            say("   rms non-mode |u| (m/s): " + " ".join("%.1e" % v for v in prof_res))
            say("   rms vorticity (1/s):    " + " ".join("%.1e" % v for v in prof_w))
            say("   rms kappa scatter (1/m):" + " ".join("%7.1f" % v for v in prof_dk))
            ax2[0].plot(cb, prof_k, "o-", label=arm)
            ax2[1].plot(cb, prof_dk, "o-", label=arm)
            ax2[2].plot(cb, prof_w, "o-", label=arm)
            # slices (average the two layers about the centre plane)
            def sl(q):
                return 0.5*(q[kc - 1] + q[kc])
            als = sl(al)
            ext = [0, L*1e3, 0, L*1e3]
            win = [c[0]*1e3 - 1.6, c[0]*1e3 + 1.6, c[1]*1e3 - 1.6, c[1]*1e3 + 1.6]
            panels = [("alpha", als, "viridis"),
                      ("kappa (band)", np.where((sl(al) > 0.02) & (sl(al) < 0.98),
                                                sl(kap) if kap is not None else 0*als, np.nan), "coolwarm"),
                      ("|U| (m/s)", np.sqrt(np.sum(sl(U)**2, -1)), "magma"),
                      ("p_rgh (Pa)", sl(f["p_rgh"]) if "p_rgh" in f else 0*als, "cividis"),
                      ("|vorticity| (1/s)", sl(wmag), "magma")]
            for ip, (title, q, cm) in enumerate(panels):
                axx = ax[ia, ip]
                if title.startswith("kappa"):
                    im = axx.imshow(q, origin="lower", extent=ext, cmap=cm,
                                    vmin=np.nanpercentile(q, 2), vmax=np.nanpercentile(q, 98))
                else:
                    im = axx.imshow(q, origin="lower", extent=ext, cmap=cm)
                axx.contour(xc*1e3, xc*1e3, als, levels=[0.5], colors="w", linewidths=0.8)
                if title.startswith("|U|"):
                    s = 3
                    Us = sl(U)
                    axx.quiver(xc[::s]*1e3, xc[::s]*1e3, Us[::s, ::s, 0], Us[::s, ::s, 1],
                               color="c", scale=None, width=0.002)
                axx.set_xlim(win[:2]); axx.set_ylim(win[2:])
                axx.set_title(f"{arm}: {title}, t = {tv*1e3:.2f} ms", fontsize=10)
                fig.colorbar(im, ax=axx, fraction=0.046)
        for k, tt in enumerate(["cell kappa mean in the band (1/m)",
                                "rms kappa scatter about the smooth fit (1/m)",
                                "rms vorticity in the band (1/s)"]):
            ax2[k].set_title(f"{tt}, t = {t*1e3:.2f} ms")
            ax2[k].set_xlabel("cos(polar angle about x)")
            ax2[k].legend()
        # zoom on the upper-right quadrant: kappa scatter, vorticity, velocity difference of the arms
        if len(arms) >= 2:
            (a1, _), (a2, _) = arms[0], arms[1]
            A1, A2 = keep_arm[a1], keep_arm[a2]
            def sl2(q):
                return 0.5*(q[kc - 1] + q[kc])
            fig3, ax3 = plt.subplots(1, 5, figsize=(26, 5.2))
            zw = [c[0]*1e3 - 0.2, c[0]*1e3 + 1.4, c[1]*1e3 - 0.2, c[1]*1e3 + 1.4]
            ext = [0, L*1e3, 0, L*1e3]
            vk = np.nanpercentile(np.abs(np.concatenate([A1["dk"][np.isfinite(A1["dk"])],
                                                         A2["dk"][np.isfinite(A2["dk"])]])), 98)
            vw = max(np.percentile(sl2(A1["wmag"]), 99.5), np.percentile(sl2(A2["wmag"]), 99.5))
            dU = A1["U"] - A2["U"]
            items = [(f"{a1}: kappa - smooth fit (1/m)", sl2(A1["dk"]), "coolwarm", -vk, vk),
                     (f"{a2}: kappa - smooth fit (1/m)", sl2(A2["dk"]), "coolwarm", -vk, vk),
                     (f"{a1}: |vorticity| (1/s)", sl2(A1["wmag"]), "magma", 0, vw),
                     (f"{a2}: |vorticity| (1/s)", sl2(A2["wmag"]), "magma", 0, vw),
                     (f"|U_{a1} - U_{a2}| (m/s)", np.sqrt(np.sum(sl2(dU)**2, -1)), "magma", None, None)]
            for k, (tt, q, cm, lo, hi) in enumerate(items):
                im = ax3[k].imshow(q, origin="lower", extent=ext, cmap=cm, vmin=lo, vmax=hi)
                ax3[k].contour(xc*1e3, xc*1e3, sl2(A1["al"]), levels=[0.5], colors="k", linewidths=0.8)
                ax3[k].contour(xc*1e3, xc*1e3, sl2(A2["al"]), levels=[0.5], colors="g",
                               linewidths=0.8, linestyles="--")
                if k >= 2:
                    Us = sl2(A1["U"] if k == 2 else (A2["U"] if k == 3 else dU))
                    ax3[k].quiver(xc*1e3, xc*1e3, Us[..., 0], Us[..., 1], color="c", width=0.002)
                ax3[k].set_xlim(zw[:2]); ax3[k].set_ylim(zw[2:])
                ax3[k].set_title(f"{tt}, t = {t*1e3:.2f} ms", fontsize=10)
                ax3[k].set_xlabel("x (mm)"); ax3[k].set_ylabel("y (mm)")
                fig3.colorbar(im, ax=ax3[k], fraction=0.046)
            fig3.tight_layout()
            fig3.savefig(os.path.join(a.out, f"zoom_t{t*1e3:.2f}ms.png"), dpi=90)
            plt.close(fig3)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f"slices_t{t*1e3:.2f}ms.png"), dpi=90)
        fig2.tight_layout(); fig2.savefig(os.path.join(a.out, f"profiles_t{t*1e3:.2f}ms.png"), dpi=90)
        plt.close(fig); plt.close(fig2)
    report.close()


if __name__ == "__main__":
    main()
