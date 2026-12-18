#!/usr/bin/env python3
"""The h_nn channel (2026-12-18, STATUS 11.49 item 36): regress the cell-level response difference per cell minus
parallel surface on kappa0 d delta(h_nn)/|g| in the linear-response model (curvature_linear_response.py).
Run from the clone root: python3 workflow/scripts/curvature_hnn_channel.py"""
import sys, numpy as np
sys.path.insert(0, "workflow/scripts")
import curvature_linear_response as M
for rh in (13.3, 22.7):
    C = M.Case(rh); R = 1.0; l = 2
    Pl = np.polynomial.legendre.legval(C.ct, [0]*l + [1])
    for field in ("layer0.1", "layer0.2", "smoothIn"):
        dpsi = -(C.r/R)*C.xi_r(field, l, Pl); eps = 1e-7
        def parts(psi):
            pc, g, H = M.fit(psi, C.sup, C.h)
            gm = np.linalg.norm(g, axis=1); n = g/gm[:, None]
            hnn = np.einsum("ni,nij,nj->n", n, H, n)
            return pc, gm, hnn
        dk = {}
        for kind in ("cell", "ps"):
            dk[kind] = (C.deliver(C.psi0 + eps*dpsi, kind) - C.deliver(C.psi0 - eps*dpsi, kind))/(2*eps)
        pc0, gm0, h0 = parts(C.psi0)
        _, _, hp = parts(C.psi0 + eps*dpsi); _, _, hm = parts(C.psi0 - eps*dpsi)
        dh = (hp - hm)/(2*eps)
        d = pc0/gm0
        x = (2/R)*d*dh/gm0          # kappa0 * d * delta(h_nn)/|g|
        y = dk["cell"] - dk["ps"]
        c = np.polyfit(x, y, 1)
        r = np.corrcoef(x, y)[0, 1]
        print("R/h=%4.1f %-9s corr(cell-ps, k0 d dh_nn/|g|)=%.3f slope=%.3f  rms(cell-ps)=%.3e rms(x)=%.3e" % (rh, field, r, c[0], y.std(), x.std()))
