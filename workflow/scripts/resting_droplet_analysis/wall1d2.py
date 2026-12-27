import numpy as np
exec(open(__file__.replace("wall1d2", "wall1d")).read().split("for wall in")[0])
C = .05 * 3.0373e-5 / 7.5e-5; N = 80; x = np.arange(N) + .5; c0 = 20.; f = lambda p, s: ((p - c0 - s)**2 - 13.3333**2) / 26.6667; M = mat(N, C)
for nOuter in (1, 2, 3):
    v = np.r_[f(x, 0), f(0, 0), f(80, 0)]
    for k in range(1, 133):
        old = v.copy(); w = v[N:].copy()
        for o in range(nOuter): v = M @ np.r_[old[:N], w]; w = v[N:].copy()    # cells restart from psi^n, the wall values do not
        if k in (66, 132): e = v[:N] - f(x, k * C); print(nOuter, "outer, t = %.2f ms, cells 72-79:" % (k * 3.0373e-2), " ".join("%8.1e" % q for q in e[72:]), " inflow cells 0-3:", " ".join("%8.1e" % q for q in e[:4]))
