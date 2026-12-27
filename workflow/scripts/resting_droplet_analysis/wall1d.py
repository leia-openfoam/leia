# 1D model: interior = quadratic through i-1,i,i+1; wall cell = quadratic through {wall,0,1}; outflow wall value advected in the same interpolant.
import numpy as np
def L3(n, x): return [np.prod([(x - n[k]) / (n[i] - n[k]) for k in range(3) if k != i]) for i in range(3)]
def mat(N, C, wall="tensor", inflow="kept"):
    M = np.zeros((N + 2, N + 2))            # 0..N-1 cells, N inflow wall value, N+1 outflow wall value
    for i in range(1, N - 1): M[i, [i - 1, i, i + 1]] = L3([-1, 0, 1], -C)
    M[0, [N, 0, 1]] = L3([-.5, 0, 1], -C); M[N, N] = 1
    n = [.5, 0, -1]; ids = [N + 1, N - 1, N - 2]
    if wall == "tensor": M[N - 1, ids] = L3(n, -C); M[N + 1, ids] = L3(n, .5 - C)
    if wall == "zeroGradient": M[N - 1, N - 1] = 1 - C; M[N - 1, N - 2] = C   # upwind fallback
    if wall == "patchDatum":  w = L3(n, -C); M[N - 1, N - 1] = w[1] + w[0]; M[N - 1, N - 2] = w[2]
    return M
for wall in ("tensor", "patchDatum", "zeroGradient"):
    for C in (.0202, .1, .5): 
        r = np.abs(np.linalg.eigvals(mat(80, C, wall))); M = mat(80, C, wall)
        x = np.arange(80) + .5; ex = lambda s: ((x - 20 - s)**2 - 13.33**2) / 26.67; f = lambda p, s: ((p - 20 - s)**2 - 13.33**2) / 26.67
        v = np.r_[ex(0), f(0, 0), f(80, 0)]; out = []
        for k in range(1, 1001):
            v = M @ v
            if k in (66, 330, 660, 1000): e = v[:80] - ex(k * C); s = np.abs(np.diff(e, 4)) / 16; out.append("%d: wall cell %.1e, sawtooth max %.1e at %d, cell 52 %.0e" % (k, e[79], s[30:].max(), s[30:].argmax() + 32, s[50]))
        print(wall, "Co", C, "largest |eigenvalue| - 1 = %.1e" % (r.max() - 1), " | ".join(out))
