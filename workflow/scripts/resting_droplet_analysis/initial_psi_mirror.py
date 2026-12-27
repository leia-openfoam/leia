import sys, numpy as np
for a in sys.argv[1:]:
    f, N = a.rsplit(":", 1); N = int(N); b = open(f).read(); i = b.index("internalField"); t = b[i:b.index("boundaryField", i)]
    p = np.array(t[t.index("(\n") + 2:t.rindex(")")].split(), float).reshape(N, N, N); h = 6e-3 / N
    g = (np.arange(N) + .5 - N / 2) * h; z, y, x = np.meshgrid(g, g, g, indexing="ij"); r = np.sqrt(x**2 + y**2 + z**2); m = abs(r - 1e-3) < 3 * h
    print(f, "values in the band %d" % m.sum())
    for d, n in ((2, "x"), (1, "y"), (0, "z")):
        q = (p - np.flip(p, d)); lo = np.take(q, range(N // 2), d); ml = np.take(m, range(N // 2), d)
        print("   mirror %s: different pairs %d of %d, mean difference/h %.2e, rms/h %.2e" % (n, (lo[ml] != 0).sum(), ml.sum(), lo[ml].mean() / h, np.sqrt((lo[ml]**2).mean()) / h))
