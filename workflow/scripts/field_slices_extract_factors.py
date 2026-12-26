#!/usr/bin/env python3
"""(STATUS 11.49 items 72 and 73, 2026-12-26) Second set: slices of alpha.water, U, psi, p_rgh and of the FACE curvature kappaStableFootFace of a
decomposed uniform 80^3 droplet case, read from the processor fields (cellProcAddressing, faceProcAddressing and the
owner/neighbour lists of the serial mesh).
  python3 field_slices_extract_factors.py <case dir> <out.npz> <t max in s>
Slice A: the x-y plane of the cell layer k = 40. Slice B: the y-z plane of the cell layer i = 42 (x/R = +0.1875).
Window: the cell indices 16 to 63 in both in-plane directions. Only the states of every 20 steps.
Face values of slice B: kYB[k, j] is kappa_f of the y-normal face between the cells (i = 42, j, k) and (42, j + 1, k);
kZB[k, j] of the z-normal face between (42, j, k) and (42, j, k + 1). The cell label is c = i + 80 j + 6400 k, and an
internal face of the serial mesh has neighbour - owner = 1, 80 or 6400."""
import os, re, sys
import numpy as np
from multiprocessing import Pool

n = 80; LO, HI = 16, 64; KA, IB = 40, 42
case, out, tmax = sys.argv[1], sys.argv[2], float(sys.argv[3])
procs = sorted([d for d in os.listdir(case) if d.startswith("processor")], key=lambda s: int(s[9:]))
DT20 = 20*7.05443e-6

def body(path):
    txt = open(path).read()
    i = txt.index("internalField")
    j = txt.index("\n", i)
    head = txt[i:j]
    if "nonuniform" not in head:
        val = head.split("uniform", 1)[1].strip().rstrip(";")
        return ("uniform", np.array(val.replace("(", " ").replace(")", " ").split(), dtype=float), txt)
    start = txt.index("(", j) + 1
    end = txt.index("\n)\n", start)
    return ("list", np.array(txt[start:end].replace("(", " ").replace(")", " ").split(), dtype=float), txt)

def labels(path):
    txt = open(path).read()
    i = txt.index("\n(\n") + 3
    return np.array(txt[i:txt.index("\n)\n", i)].split(), dtype=np.int64)

def patches(path):
    txt = open(path).read()
    txt = txt[txt.index("\n(\n"):]
    res = []
    for name, blk in re.findall(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", txt):
        res.append((name, int(re.search(r"nFaces\s+(\d+);", blk).group(1)), int(re.search(r"startFace\s+(\d+);", blk).group(1))))
    return res

def patch_values(txt, name, nf):
    b = txt.index("boundaryField")
    i = txt.index("\n    " + name + "\n", b)
    e = txt.index("\n    }", i)
    blk = txt[i:e]
    if "value" not in blk or nf == 0:
        return np.zeros(nf)
    v = blk[blk.index("value") + 5:]
    if "nonuniform" not in v:
        return np.full(nf, float(v.split("uniform", 1)[1].strip().rstrip(";").split()[0]))
    if "(" not in v or re.search(r"List<scalar>\s*0\s*\(\s*\)", v):
        return np.zeros(nf)
    s = v.index("(") + 1
    return np.array(v[s:v.rindex(")")].split(), dtype=float)

own = labels(os.path.join(case, "constant/polyMesh/owner")); nei = labels(os.path.join(case, "constant/polyMesh/neighbour"))
nInt = len(nei)
assert set(np.unique(nei - own[:nInt])) <= {1, n, n*n}
ADDR = [labels(os.path.join(case, p, "constant/polyMesh/cellProcAddressing")) for p in procs]
FACE = []
for p in procs:
    gf = np.abs(labels(os.path.join(case, p, "constant/polyMesh/faceProcAddressing"))) - 1
    FACE.append((gf, patches(os.path.join(case, p, "constant/polyMesh/boundary"))))

def one(t):
    N = n**3
    al = np.zeros(N); ps = np.zeros(N); pr = np.zeros(N); U = np.zeros((N, 3))
    kf = np.zeros(nInt); seen = np.zeros(nInt, dtype=bool)
    for p, addr, (gf, pat) in zip(procs, ADDR, FACE):
        for nm, arr in (("alpha.water", al), ("psi", ps), ("p_rgh", pr)):
            kind, a, _ = body(os.path.join(case, p, t, nm))
            arr[addr] = a[0] if kind == "uniform" else a
        kind, u, _ = body(os.path.join(case, p, t, "U"))
        U[addr] = u if kind == "uniform" else u.reshape(-1, 3)
        kind, a, txt = body(os.path.join(case, p, t, "kappaStableFootFace"))
        nIntP = pat[0][2]                               # start face of the first patch = internal faces of the processor mesh
        vals = np.zeros(len(gf))
        vals[:nIntP] = a[0] if kind == "uniform" else a
        for name, nf, sf in pat:
            vals[sf:sf + nf] = patch_values(txt, name, nf)
        m = gf < nInt
        kf[gf[m]] = vals[m]; seen[gf[m]] = True
    assert seen.all()
    o = own[:nInt]; d = nei - o
    kY = np.zeros(N); kZ = np.zeros(N)
    kY[o[d == n]] = kf[d == n]; kZ[o[d == n*n]] = kf[d == n*n]
    sh = (n, n, n)                                      # (z, y, x)
    al, ps, pr, kY, kZ = (x.reshape(sh) for x in (al, ps, pr, kY, kZ)); U = U.reshape(n, n, n, 3)
    mag = np.sqrt((U**2).sum(-1))
    # check of the face indexing: kappa_f R on the y-normal faces that the zero set crosses (whole domain)
    cr = ps[:, :-1, :]*ps[:, 1:, :] < 0
    kc = kY[:, :-1, :][cr]*1e-3
    f32 = np.float32
    return (float(t),
            al[KA, LO:HI, LO:HI].astype(f32), U[KA, LO:HI, LO:HI, :].astype(f32), ps[KA, LO:HI, LO:HI].astype(f32),
            al[LO:HI, LO:HI, IB].astype(f32), U[LO:HI, LO:HI, IB, :].astype(f32), ps[LO:HI, LO:HI, IB].astype(f32),
            pr[LO:HI, LO:HI, IB].astype(f32), kY[LO:HI, LO:HI, IB].astype(f32), kZ[LO:HI, LO:HI, IB].astype(f32),
            float(mag.max()), (int(cr.sum()), float(kc.mean()), float(kc.std()), int((kc == 0).sum())))

times = sorted([d for d in os.listdir(os.path.join(case, procs[0])) if d.replace(".", "").isdigit()], key=float)
keep = [t for t in times if float(t) <= tmax and abs(float(t)/DT20 - round(float(t)/DT20)) < 1e-3
        and os.path.exists(os.path.join(case, procs[0], t, "kappaStableFootFace"))]
with Pool(8) as pool:
    res = pool.map(one, keep)
names = ["alphaA", "UA", "psiA", "alphaB", "UB", "psiB", "pB", "kYB", "kZB"]
np.savez_compressed(out, t=np.array([r[0] for r in res]), umaxGlobal=np.array([r[10] for r in res]),
                    lo=LO, hi=HI, kA=KA, iB=IB, n=n, h=0.006/n, **{nm: np.stack([r[1 + q] for r in res]) for q, nm in enumerate(names)})
print("frames", len(res), "t", res[0][0], "to", res[-1][0], "->", out)
for q in (0, 1, 16, 28, 36, len(res) - 1):
    if q >= len(res): continue          # a short run has fewer frames
    c = res[q][11]
    print("check t=%.5f: y-faces that the zero set crosses %d, kappa_f R mean %.4f std %.4f, of them with kappa_f = 0: %d" % (res[q][0], c[0], c[1], c[2], c[3]))
