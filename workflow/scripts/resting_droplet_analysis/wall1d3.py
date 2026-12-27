import numpy as np
exec(open(__file__.replace("wall1d3", "wall1d")).read().split("for wall in")[0])
for N, dt in ((80, 3.0373e-5), (104, 2.05e-5)):
    h = 6e-3 / N; C = .05 * dt / h; R = 1e-3 / h; c0 = 1.5e-3 / h; x = np.arange(N) + .5; f = lambda p, s: ((p - c0 - s)**2 - R**2) / (2 * R); M = mat(N, C)
    v = np.r_[f(x, 0), f(0, 0), f(N, 0)]; print(f"N = {N}, Co = {C:.4f}, corrected outflow")
    for k in range(1, int(60e-3 / dt) + 1):
        v = M @ v; t = k * dt
        if any(abs(t - q) < dt / 2 for q in (5e-3, .01, .02, .03, .04, .05, .06)):
            e = v[:N] - f(x, k * C); d2 = np.abs(np.diff(e, 2)); i = int(c0 + k * C - R); j = int(c0 + k * C + R)
            print("  t = %4.0f ms: psi error / h at the rear %.1e, front %.1e; error of the curvature term (second difference times R) within 3 cells of the rear %.1e, front %.1e" % (1e3 * t, abs(e[i]), abs(e[min(j, N-1)]), R * d2[max(i - 4, 0):i + 3].max(), R * d2[j - 4:j + 3].max()))
