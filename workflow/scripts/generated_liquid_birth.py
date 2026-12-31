#!/usr/bin/env python3
"""generated_liquid_birth.py CASE OUTPREFIX [--jobs 8]: where and when the generated liquid of the reversed deformation
flow is born (STATUS.md 11.58: question, classes, thresholds).      generated_liquid_birth.py --self-test

Reads CASE/<time>/psi (N^3 cubes of the unit box, serial fields) at every written time up to T/2. The exact psi comes
from the characteristics (sl_exact_field.py) and is evaluated at ANY point, so that a sheet thinner than a cell is seen.
Writes OUTPREFIX_history.csv (counts for each time), OUTPREFIX_cells.csv (one row for each SPUR cell at T/2),
OUTPREFIX_summary.txt (the tables) and OUTPREFIX_slice{1,2,3}.png. All lengths are in cells. Diagnostic only."""
import csv, json, os, re, sys
from multiprocessing import Pool
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sl_grad_error as G, sl_exact_field as E

REACH = 3.0                                   # cells, the reach of the classes
CLASSES = ("GAP", "ONE LAYER", "RIM", "FAR", "INSIDE")
THICK = ("below 1", "1 to 2", "2 to 3", "above 3", "none within 3")
ALIGN = ("aligned > 0.9", "between", "oblique < 0.75")
CFG = {}


def pseudo(t):
    return (CFG["T"]/np.pi)*np.sin(np.pi*t/CFG["T"])


def _phi_chunk(a):
    P, s = a
    X = E.trace_back(P, CFG["v0"], s, 0.005) if s else P
    v = (((X - CFG["c"][:, None])**2).sum(0) - CFG["R"]**2)/(2*CFG["R"])
    return np.where(((P < 0) | (P > 1)).any(0), np.inf, v)        # outside of the box: no liquid


def phi(P, t):
    """Exact psi at the points P[3, ...] at time t."""
    s = pseudo(t); Q = P.reshape(3, -1); n = Q.shape[1]
    ch = [(Q[:, i:i + 40000], s) for i in range(0, n, 40000)]
    r = CFG["pool"].map(_phi_chunk, ch, chunksize=1) if CFG.get("pool") and len(ch) > 1 else [_phi_chunk(a) for a in ch]
    return (np.concatenate(r) if r else np.zeros(0)).reshape(P.shape[1:])


def normal(P, t, h):
    e = 1e-3*h
    D = np.stack([P + e*np.eye(3)[a][:, None] for a in range(3)] + [P - e*np.eye(3)[a][:, None] for a in range(3)], 2)
    f = phi(D, t); g = np.stack([f[:, a] - f[:, a + 3] for a in range(3)])/(2*e)
    m = np.sqrt((g**2).sum(0))
    return g/np.maximum(m, 1e-300), m


def first(m):
    """Index of the first True along the last axis; -1 without one."""
    return np.where(m.any(-1), m.argmax(-1), -1)


SUB = 4
_r = np.arange(-SUB*3, SUB*3) + 0.5
_O = np.stack(np.meshgrid(_r, _r, _r, indexing="ij")).reshape(3, -1)/SUB
_d = np.sqrt((_O**2).sum(0)); _k = np.argsort(_d, kind="stable"); _k = _k[_d[_k] <= REACH]
OFF, OFFD = _O[:, _k], _d[_k]                 # offsets of the quarter-cell points around a point, sorted by distance


def nearest_liquid(P, t, h):
    """Distance to and direction of the nearest exact liquid on points with a spacing of a quarter of a cell."""
    n = P.shape[1]; dist = np.full(n, np.inf); dirn = np.zeros((3, n)); todo = np.arange(n); a = 0
    for b in (200, 800, 2500, OFF.shape[1]):
        if not todo.size:
            break
        f = phi(P[:, todo, None] + h*OFF[:, None, a:b], t) < 0
        i = first(f); hit = i >= 0
        dist[todo[hit]] = OFFD[a + i[hit]]; dirn[:, todo[hit]] = OFF[:, a + i[hit]]/OFFD[a + i[hit]]
        todo = todo[~hit]; a = b
    return dist, dirn


def classify(P, t, h):
    """Class of the points P[3, n] and the nearest sheet part at time t."""
    n = P.shape[1]; g, gm = normal(P, t, h); pe = phi(P, t)
    L = np.arange(1, int(REACH*10) + 1)/10.0
    dist, dirn = nearest_liquid(P, t, h)

    def line(d):
        q = lambda sg: first(phi(P[:, :, None] + sg*h*d[:, :, None]*L, t) < 0)
        return q(1.0), q(-1.0)
    up, dn = line(g)
    use = (up < 0) & (dn < 0) & np.isfinite(dist)                 # the normal line misses the liquid: line to the nearest
    if use.any():
        d2 = np.where(use, dirn, g); u2, w2 = line(d2)
        up, dn, ln = np.where(use, u2, up), np.where(use, w2, dn), d2
    else:
        ln = g
    inside = pe < 0; gap = (up >= 0) & (dn >= 0) & ~inside
    # the same from the cell centres alone: the cells that the normal line crosses
    j = lambda sg: np.clip(np.floor((P[:, :, None] + sg*h*g[:, :, None]*L)/h).astype(int), 0, CFG["N"] - 1)
    le = CFG["le"]; c = lambda k: le[k[2], k[1], k[0]].any(-1)
    gap_cell = c(j(1.0)) & c(j(-1.0)) & ~inside
    # upper bound: liquid on both sides along any of 13 directions
    anygap = np.zeros(n, bool)
    for v in OFF13:
        a, b = line(np.repeat(np.array(v)[:, None], n, 1)); anygap |= (a >= 0) & (b >= 0)
    # the nearest sheet part: entry point, its normal, thickness, middle, trough
    iu, idn = np.where(up < 0, 999, up), np.where(dn < 0, 999, dn)
    has = (np.minimum(iu, idn) < 999) | inside | np.isfinite(dist)
    side = np.where(iu < idn, 1.0, -1.0); k = np.minimum(iu, idn)
    step = np.where(k < 999, side*L[np.minimum(k, L.size - 1)], 0.0)
    A = P + h*ln*step
    near = (k >= 999) & np.isfinite(dist); A = np.where(near, P + h*dirn*np.where(near, dist, 0), A)
    A = np.where(inside, P, A)
    m, _ = normal(A, t, h)
    S = np.arange(0, 71)*0.05
    fi = phi(A[:, :, None] - h*m[:, :, None]*S, t); fo = phi(A[:, :, None] + h*m[:, :, None]*S, t)
    ei = first(fi >= 0); eo = first(fo >= 0); li = np.where(ei < 0, 3.5, S[ei]); lo = np.where(eo < 0, 3.5, S[eo])
    thick = np.where(has, li + lo, np.nan)
    trough = np.minimum(fi.min(-1, where=np.cumsum(fi >= 0, -1) == 0, initial=np.inf), fo.min(-1, where=np.cumsum(fo >= 0, -1) == 0, initial=np.inf))
    M = A + h*m*(lo - li)/2
    # rim: a tangential direction without liquid within 1.5 cells of the tangent plane
    a0 = np.eye(3)[np.abs(m).argmin(0)].T; t1 = np.cross(m, a0, axis=0); t1 /= np.sqrt((t1**2).sum(0)); t2 = np.cross(m, t1, axis=0)
    Z = np.arange(-15, 16)/10.0; rim = np.zeros(n, bool)
    for w in np.arange(8)*np.pi/4:
        q = np.cos(w)*t1 + np.sin(w)*t2
        for s in (1.0, 2.0, 3.0):
            rim |= ~(phi(M[:, :, None] + h*(s*q[:, :, None] + m[:, :, None]*Z), t) < 0).any(-1)
    far = ~has
    cl = np.where(inside, 4, np.where(far, 3, np.where(gap, 0, np.where(rim, 2, 1))))
    amax = np.where(has, np.abs(m).max(0), np.nan)
    return dict(cls=cl, dist=dist, gap_cell=gap_cell, anygap=anygap, rim=rim & has, thick=thick, amax=amax,
                trough=np.where(has, trough, np.nan), pe=pe, gm=gm)


OFF13 = [(np.array(v)/np.linalg.norm(v)) for w in np.ndindex(3, 3, 3) for v in [tuple(k - 1 for k in w)] if v > (0, 0, 0)]


def thick_bin(x):
    return np.where(np.isnan(x), 4, np.digitize(np.nan_to_num(x, nan=0.0), [1, 2, 3]))


def align_bin(x):
    return np.where(x > 0.9, 0, np.where(x < 0.75, 2, 1))


def fit_matrix():
    offs = np.array([o for o in np.ndindex(3, 3, 3)], float) - 1; offs = offs[(offs != 0).any(1)]
    w = 1.0/(offs**2).sum(1); B = G.basis(offs)
    return offs.astype(int), np.linalg.solve((B*w[:, None]).T @ B, (B*w[:, None]).T)


def fit_value(psi, P, h):
    """The computed psi at the points P with the anchored quadratic fit of the cell that holds the point."""
    N = psi.shape[0]; offs, A = fit_matrix(); i = np.clip(np.floor(P/h).astype(int), 1, N - 2)
    xi = P/h - (i + 0.5); p0 = psi[i[2], i[1], i[0]]
    d = np.stack([psi[i[2] + o[2], i[1] + o[1], i[0] + o[0]] - p0 for o in offs])
    return p0 + (G.basis(xi.T)*(A @ d).T).sum(1)


def cell_distance(spur, le):
    """Distance in cells from every SPUR cell to the nearest cell centre in the exact liquid (index space)."""
    a = np.argwhere(spur).astype(float); b = np.argwhere(le).astype(float)
    return np.concatenate([np.sqrt(((a[i:i + 500, None] - b[None])**2).sum(-1).min(1)) for i in range(0, len(a), 500)])


def pct(k, n):
    return " | ".join(f"{100*(k == i).mean():.1f}" if len(k) else "-" for i in range(n))


def setup(case):
    fs = open(f"{case}/system/fvSolution").read()
    CFG["c"] = np.array(re.search(r"\bcenter\s*\(([^)]*)\)", fs).group(1).split(), float)
    CFG["R"] = float(re.search(r"\bradius\s+([0-9.eE+-]+)\s*;", fs).group(1))
    CFG["T"] = float(re.search(r"^endTime\s+([0-9.eE+-]+)\s*;", open(f"{case}/system/controlDict").read(), re.M).group(1))
    CFG["v0"] = E.v0_deformation
    assert str(G.find_token(json.load(open(f"{case}/case_params.json")), "PROFILE")) == "quadraticSphere"


def centres(idx, h):
    return (idx[:, ::-1].T + 0.5)*h                               # argwhere order (z, y, x) to (x, y, z)


def by_time(tb, P_of, times, h, les):
    """classify() at the birth time of every cell; P_of(k) = positions of all cells at the time k."""
    out = None
    for k in np.unique(tb):
        m = tb == k; CFG["le"] = les[k]; r = classify(P_of(k)[:, m], times[k], h)
        out = out or {q: np.zeros(tb.size, v.dtype) for q, v in r.items()}
        for q, v in r.items():
            out[q][m] = v
    return out


def main():
    case, pre = sys.argv[1].rstrip("/"), sys.argv[2]
    jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 8
    setup(case)
    names = sorted([d for d in os.listdir(case) if re.fullmatch(r"[0-9.e+-]+", d) and os.path.exists(f"{case}/{d}/psi")], key=float)
    end = min(names, key=lambda d: abs(float(d) - CFG["T"]/2)); names = [d for d in names if float(d) <= float(end)]
    times = [float(d) for d in names]; psis = []
    for d in names:
        v = G.read_scalar(f"{case}/{d}/psi"); N = round(v.size**(1/3)); assert N**3 == v.size; psis.append(v.reshape(N, N, N))
    h = 1.0/N; CFG["N"] = N; CFG["pool"] = Pool(jobs)
    x = (np.arange(N) + 0.5)*h; Z, Y, X = np.meshgrid(x, x, x, indexing="ij"); C = np.stack([X, Y, Z])
    pes = [phi(C, t) for t in times]; les = [p < 0 for p in pes]
    out = []; say = lambda s="": out.append(s)
    with open(pre + "_history.csv", "w") as f:
        f.write("TIME,N_EXACT,N_COMPUTED,N_SPUR,N_LOST,SPUR_ALSO_AT_THALF\n"); spE = (psis[-1] < 0) & ~les[-1]
        for t, p, le in zip(times, psis, les):
            s = (p < 0) & ~le
            f.write(f"{t!r},{le.sum()},{(p < 0).sum()},{s.sum()},{((p >= 0) & le).sum()},{(s & spE).sum()}\n")
    spur = spE; idx = np.argwhere(spur); P = centres(idx, h); n = len(idx); K = len(times) - 1
    say(f"N {N}, T/2 read at t = {times[-1]}, {len(times)} written times; SPUR {n}, LOST {((psis[-1] >= 0) & les[-1]).sum()}, exact liquid cells {les[-1].sum()}")
    CFG["le"] = les[-1]; r = classify(P, times[-1], h); dc = cell_distance(spur, les[-1])
    say("\n(a) distance of the SPUR cells to the exact liquid, % at <= 1, <= 2, <= 3, > 3 cells")
    q = lambda d: " | ".join(f"{100*v:.1f}" for v in np.diff([0, *[(d <= k + 1e-9).mean() for k in (1, 2, 3)], 1]))
    say(f"to the nearest exact-liquid cell centre: {q(dc)}\nto the nearest exact liquid point (quarter-cell points): {q(r['dist'])}")
    say("\n(b) class at T/2, %: " + " | ".join(CLASSES[:4])); say(pct(r["cls"], 4))
    say(f"GAP from the cell centres alone {100*r['gap_cell'].mean():.1f}; GAP upper bound (any of 13 directions) {100*r['anygap'].mean():.1f}; rim inside GAP: {100*(r['rim'] & (r['cls'] == 0)).mean():.1f}")
    psi_s = psis[-1][spur]
    say("\n(d) psi of the SPUR cells at T/2, quartiles 25 50 75 for each class: psi | exact psi | exact trough of the nearest sheet | psi / trough")
    for i in range(4):
        m = r["cls"] == i
        if m.any():
            f3 = lambda v: " ".join(f"{a:.3g}" for a in np.nanpercentile(v, (25, 50, 75))) if np.isfinite(v).any() else "none"
            say(f"{CLASSES[i]} ({m.sum()}): {f3(psi_s[m])} | {f3(r['pe'][m])} | {f3(r['trough'][m])} | {f3(psi_s[m]/r['trough'][m])}")
    # (c) births
    neg = np.stack([p[spur] < 0 for p in psis]); alive = np.cumprod(neg[::-1], 0)[::-1]; tb = alive.argmax(0)
    XM = [None]*(K + 1); XM[K] = P
    for k in range(K, 0, -1):
        XM[k - 1] = E.trace_back(XM[k], CFG["v0"], pseudo(times[k]) - pseudo(times[k - 1]), 0.005)
    val = np.stack([fit_value(p, XM[k], h) for k, p in enumerate(psis)])
    val[K] = psi_s; alive = np.cumprod(val[::-1] < 0, 0)[::-1]; tm = alive.argmax(0)
    rc = by_time(tb, lambda k: P, times, h, les); rm = by_time(tm, lambda k: XM[k], times, h, les)
    ref = {}
    for k in np.unique(np.concatenate([tb, tm, [K]])):
        ge, ok = G.fit_gradient(pes[k], h); I = np.argwhere(ok & (np.abs(pes[k]) < 0.5*h*np.sqrt((ge**2).sum(0))))
        I = I[::max(1, len(I)//4000)]; Q = centres(I, h); nn, _ = normal(Q, times[k], h); S = np.arange(1, 71)*0.05
        ins = phi(Q, times[k]) < 0                                # thickness from the cells on the liquid side
        a = first(phi(Q[:, ins, None] - h*nn[:, ins, None]*S, times[k]) >= 0); th = np.where(a < 0, 3.5, S[a])
        ref[k] = (thick_bin(th), align_bin(np.abs(nn).max(0)))
    for lab, tt, rr in (("CELL", tb, rc), ("MATERIAL", tm, rm)):
        say(f"\n(c) births, definition {lab}: quartiles of the birth time 10 25 50 75 90 %: " + " ".join(f"{v:.3f}" for v in np.percentile(np.array(times)[tt], (10, 25, 50, 75, 90))))
        say("class at birth, %: " + " | ".join(CLASSES)); say(pct(rr["cls"], 5))
        wt = np.bincount(tt, minlength=K + 1)/n
        rf = lambda j, m: " | ".join(f"{100*sum(wt[k]*(ref[k][j] == i).mean() for k in ref):.1f}" for i in range(m))
        say("sheet thickness at birth, %: " + " | ".join(THICK)); say(pct(thick_bin(rr["thick"]), 5)); say("the exact interface at the same times: " + rf(0, 5))
        g = ~np.isnan(rr["amax"]); b = align_bin(rr["amax"][g])
        say("normal of the sheet at birth, %: " + " | ".join(ALIGN)); say(pct(b, 3)); say("the exact interface at the same times: " + rf(1, 3))
        R0 = sum(wt[k]*(ref[k][1] == 2).mean() for k in ref)/sum(wt[k]*(ref[k][1] == 0).mean() for k in ref)
        say(f"ratio oblique / aligned over the ratio of the interface: {(b == 2).sum()/max((b == 0).sum(), 1)/R0:.2f}")
        say("class at T/2 against the birth thickness, counts (rows " + ", ".join(CLASSES[:4]) + ")")
        for i in range(4):
            say(" | ".join(str(((r["cls"] == i) & (thick_bin(rr["thick"]) == j)).sum()) for j in range(5)))
    with open(pre + "_cells.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("I,J,K,CLASS,DIST_CELL,DIST_POINT,PSI,PSI_EXACT,TROUGH_EXACT,T_BIRTH_CELL,CLASS_CELL,THICK_CELL,NMAX_CELL,T_BIRTH_MAT,CLASS_MAT,THICK_MAT,NMAX_MAT".split(","))
        for a in range(n):
            g = lambda v: f"{v:.4g}"
            w.writerow([*idx[a][::-1], CLASSES[r["cls"][a]], g(dc[a]), g(r["dist"][a]), g(psi_s[a]), g(r["pe"][a]), g(r["trough"][a]),
                        g(times[tb[a]]), CLASSES[rc["cls"][a]], g(rc["thick"][a]), g(rc["amax"][a]), g(times[tm[a]]), CLASSES[rm["cls"][a]], g(rm["thick"][a]), g(rm["amax"][a])])
    open(pre + "_summary.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
    pictures(pre, spur, idx, r["cls"], psis[-1], times[-1], N)


def pictures(pre, spur, idx, cls, psi, t, N):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap; from matplotlib.patches import Patch; from matplotlib.lines import Line2D
    M = np.full(spur.shape, np.nan); M[spur] = cls; M[(psi < 0) & ~spur] = 4; M[(psi >= 0) & CFG["le"]] = 5
    cols = ["#d95f02", "#1f77b4", "#e6ab02", "#7b3294", "#bdbdbd", "#111111"]
    lab = ["generated: gap", "generated: one layer", "generated: rim", "generated: far", "computed and exact liquid", "lost liquid"]
    cnt = spur.sum((0, 2)).astype(float); js = []
    for _ in range(3):
        j = int(cnt.argmax()); js.append(j); cnt[max(0, j - N//16):j + N//16 + 1] = -1
    h = 1.0/N; xf = (np.arange(8*N) + 0.5)/(8*N)
    for a, j in enumerate(sorted(js)):
        ZZ, XX = np.meshgrid(xf, xf, indexing="ij"); pf = phi(np.stack([XX, np.full_like(XX, (j + 0.5)*h), ZZ]), t)
        fig, ax = plt.subplots(figsize=(8, 7.6), dpi=100)
        ax.imshow(M[:, j, :], origin="lower", extent=(0, 1, 0, 1), cmap=ListedColormap(cols), vmin=-0.5, vmax=5.5, interpolation="nearest")
        ax.contour(xf, xf, pf, [0], colors="k", linewidths=1.1)
        I = np.argwhere(~np.isnan(M[:, j, :])); lo = np.maximum(I.min(0) - 3, 0)*h; hi = np.minimum(I.max(0) + 4, N)*h
        ax.set_xlim(lo[1], hi[1]); ax.set_ylim(lo[0], hi[0]); ax.set_xlabel("x"); ax.set_ylabel("z")
        ax.set_title(f"N = {N}, t = {t:.3f}, slice y = {(j + 0.5)*h:.3f}")
        ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(cols, lab)] + [Line2D([], [], color="k", label="exact interface")],
                  loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=3, fontsize=9, frameon=False)
        fig.tight_layout(); fig.savefig(f"{pre}_slice{a + 1}.png"); plt.close(fig)


def self_test():
    """The classes on fields with a known answer, at t = 0 (no trace): two plates, one plate, the edge of a plate."""
    global phi
    N = 32; h = 1.0/N; CFG.update(N=N, T=3.0, le=np.zeros((N, N, N), bool)); keep = phi
    w = np.array([1.0, 2.0, 2.0])/3.0                              # oblique normal
    s = lambda P: np.tensordot(w, P - 0.5, axes=1)/h               # distance to the middle plane in cells
    plate = lambda P, a, b: np.maximum(a - s(P), s(P) - b)
    u = np.array([2.0, 1.0, -2.0])/3.0; e = lambda P: np.tensordot(u, P - 0.5, axes=1)/h
    p0 = np.full((3, 1), 0.5)
    try:
        phi = lambda P, t: np.minimum(plate(P, -3.0, -1.2), plate(P, 1.0, 2.5)); r = classify(p0, 0.0, h)
        assert r["cls"][0] == 0 and abs(r["thick"][0] - 1.5) < 0.16 and abs(r["amax"][0] - 2/3) < 1e-6, r
        phi = lambda P, t: plate(P, 1.0, 2.5); r = classify(p0, 0.0, h); assert r["cls"][0] == 1, r
        phi = lambda P, t: np.maximum(plate(P, 1.0, 2.5), e(P) - 1.5); r = classify(p0, 0.0, h); assert r["cls"][0] == 2, r
        phi = lambda P, t: plate(P, 3.6, 5.0); r = classify(p0, 0.0, h); assert r["cls"][0] == 3 and np.isnan(r["thick"][0]), r
        phi = lambda P, t: plate(P, -1.0, 1.5); r = classify(p0, 0.0, h); assert r["cls"][0] == 4 and abs(r["thick"][0] - 2.5) < 0.16, r
    finally:
        phi = keep
    x = (np.arange(N) + 0.5)*h; Z, Y, X = np.meshgrid(x, x, x, indexing="ij"); f = lambda P: P[0]**2 + 2*P[1]*P[2] - P[2]
    Q = np.random.default_rng(1).uniform(0.1, 0.9, (3, 50)); assert np.abs(fit_value(f(np.stack([X, Y, Z])), Q, h) - f(Q)).max() < 1e-12
    assert len(OFF13) == 13
    print("SELF-TEST PASS: gap, one layer, rim, far, inside, thickness, the fit of a quadratic")


if __name__ == "__main__":
    self_test() if sys.argv[1] == "--self-test" else main()
