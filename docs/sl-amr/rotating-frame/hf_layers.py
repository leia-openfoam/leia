#!/usr/bin/env python3
"""hf_layers.py CASE [CASE ...]: the error of psi by cell layer in the exact translation of a quadratic sphere (STATUS.md 11.57, gate H0).

For every written time of a case of `3Dtranslation` (uniform cubes, the box 2 x 1 x 1 or the unit cube, velocity and sphere from system/fvSolution):
psi_e(x, t) = psi_0(x - v t), the layers of the EXACT interface (layer 0: a sign change of psi_e across a face; layer k: a point
neighbour of layer k - 1), and in each layer the mean of |psi - psi_e| / (|grad psi_e| h): the displacement of the level set in
cells. One line for each time with the layers 0 to 12, then the largest value of each layer over the times. numpy only."""
import sys, os, re, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))
import sl_grad_error as G

LMAX = 12
for case in sys.argv[1:]:
    case = case.rstrip("/")
    fs = open(f"{case}/system/fvSolution").read()
    c = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float)
    R = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    v = np.array(re.search(r"\bvelocity\s*\(([^)]*)\)", fs).group(1).split(), float)
    tok = json.load(open(f"{case}/case_params.json"))["tokens"]
    times = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{case}/{d}/psi")], key=float)
    print(f"{case}: N {tok['N_CELLS']}, far field {tok.get('SL_FAR_FIELD', 'transported')}, band layers {tok.get('SL_FAR_FIELD_BAND_LAYERS', '-')}; "
          f"mean |psi - psi_e| / (|grad psi_e| h) in the layers 0 .. {LMAX} of the exact interface")
    worst = np.zeros(LMAX + 1)
    for t in times:
        try:
            p = G.read_scalar(f"{case}/{t}/psi")
        except Exception:
            continue
        N = round((p.size/2)**(1/3)); nx = 2*N
        if 2*N**3 != p.size:
            N = round(p.size**(1/3)); nx = N; assert N**3 == p.size
        h = 1.0/N; p = p.reshape(N, N, nx)
        x = (np.arange(nx) + 0.5)*h; y = (np.arange(N) + 0.5)*h; Z, Y, X = np.meshgrid(y, y, x, indexing="ij")
        pe, ge, r = G.exact("quadraticSphere", np.stack([X, Y, Z]), c + v*float(t), R)
        s = pe < 0; cut = np.zeros_like(s); sh = s.shape
        for a in range(3):
            d = np.diff(s.astype(np.int8), axis=a) != 0
            lo = [slice(None)]*3; hi = [slice(None)]*3; lo[a] = slice(0, sh[a] - 1); hi[a] = slice(1, sh[a])
            cut[tuple(lo)] |= d; cut[tuple(hi)] |= d
        if not cut.any():
            print(f"   t = {float(t):.3f}: no interface in the domain"); continue
        lay = np.where(cut, 0, -1); cur = cut.copy()
        for k in range(1, LMAX + 1):
            q = np.pad(cur, 1)
            grown = np.zeros_like(cur)
            for i in (0, 1, 2):
                for j in (0, 1, 2):
                    for l in (0, 1, 2):
                        grown |= q[i:i + sh[0], j:j + sh[1], l:l + sh[2]]
            lay[grown & (lay < 0)] = k; cur = grown
        e = np.abs(p - pe)/(np.sqrt((ge**2).sum(axis=0))*h)
        row = np.array([e[lay == k].mean() if (lay == k).any() else 0.0 for k in range(LMAX + 1)])
        worst = np.maximum(worst, row)
        print(f"   t = {float(t):.3f}: " + " ".join(f"{x:.1e}" for x in row))
    print("   largest over the times: " + " ".join(f"{x:.1e}" for x in worst))
