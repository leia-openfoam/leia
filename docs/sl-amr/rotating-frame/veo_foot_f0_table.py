import sys, os, math
D = sys.argv[1]
def read(n, shape, L):
    out = {}
    for line in open("%s/%s/log.%s.%s" % (D, n, shape, L)):
        if line.startswith("footPoint layer "):
            w = line.split(); out[int(w[2])] = (int(w[3]), int(w[4]), float(w[5]), float(w[6]), float(w[7]))
    return out
LS = ("gradientLineStiffExact", "footPointTangentParabola", "footPointNewton")
for shape in ("ellipsoid", "sphere"):
    T = {(n, L): read(n, shape, L) for n in ("N32", "N64", "N32p4") for L in LS}
    print("==", shape, ": layer | mean distance to the closest point in cells at N = 32, 64 for:", ", ".join(LS))
    for k in range(-4, 13):
        print("%3d | " % k + " | ".join("%.2e %.2e" % (T[("N32", L)].get(k, (0, 0, float("nan")))[2], T[("N64", L)].get(k, (0, 0, float("nan")))[2]) for L in LS))
    g = T[("N32", LS[0])], T[("N64", LS[0])]
    print("gradient line, equal distance (layer k at N = 32, 2k at N = 64): error in length units of h32, and the ratio")
    for k in range(1, 7):
        a, b = g[0][k][2], g[1][2*k][2]/2
        print("  k %d, %d: %.3e %.3e ratio %.2f; order in k at N = 32 from k to 2k: %s" % (k, 2*k, a, b, a/b, "%.2f" % math.log2(g[0][2*k][2]/g[0][k][2]) if 2*k in g[0] else "-"))
    print("gradient line, order at a fixed layer between N = 32 and 64:", " ".join("%d: %.2f" % (k, math.log2(g[0][k][2]/g[1][k][2])) for k in range(1, 13)))
    for L in LS:
        a, b = T[("N32", L)], T[("N32p4", L)]
        print("4 ranks against serial, %s: largest difference of the mean %.1e, cells differ in %d layers, without a point %d / %d" % (
            L, max(abs(a[k][2] - b[k][2]) for k in a), sum(a[k][0] != b[k][0] for k in a), sum(v[1] for v in a.values()), sum(v[1] for v in b.values())))
    print("largest value in a layer (information):", " ".join("%s %.1e %.1e" % (L[:12], max(T[("N32", L)][k][3] for k in range(-2, 13)), max(T[("N64", L)][k][3] for k in range(-2, 13))) for L in LS))
