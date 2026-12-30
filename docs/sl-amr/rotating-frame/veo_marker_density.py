"""Spacing of the markers of exactFlowInterfaceMarkers at the largest stretch of the deformation flow (t = T/2, T = 3).
M Fibonacci points of the sphere R = 0.15 at (0.35, 0.35, 0.35) moved with v0 over s = T/pi (classical RK4, ds = 0.005).
Spacing = the distance of a point of the exact surface (20000 other material points) to the nearest marker."""
import sys, numpy as np
def v0(X):
    x, y, z = X.T; pi = np.pi
    return np.stack([2*np.sin(2*pi*y)*np.sin(pi*x)**2*np.sin(2*pi*z), -np.sin(2*pi*x)*np.sin(pi*y)**2*np.sin(2*pi*z),
                     -np.sin(2*pi*x)*np.sin(2*pi*y)*np.sin(pi*z)**2], 1)
def move(X, s, ds=0.005):
    n = int(np.ceil(s/ds)); d = s/n
    for _ in range(n):
        k1 = v0(X); k2 = v0(X + .5*d*k1); k3 = v0(X + .5*d*k2); k4 = v0(X + d*k3); X = X + d/6*(k1 + 2*k2 + 2*k3 + k4)
    return X
def fib(M):
    i = np.arange(M); z = 1 - (2*i + 1)/M; r = np.sqrt(1 - z*z); g = np.pi*(3 - 5**.5)
    return np.stack([r*np.cos(g*i), r*np.sin(g*i), z], 1)
c = np.array([.35, .35, .35]); R = .15; s = 3/np.pi
rng = np.random.default_rng(1); Q = rng.normal(size=(20000, 3)); Q /= np.linalg.norm(Q, axis=1)[:, None]; q = move(c + R*Q, s)
try:
    from scipy.spatial import cKDTree
except Exception:
    cKDTree = None
for M in [int(a) for a in sys.argv[1:]]:
    x = move(c + R*fib(M), s)
    if cKDTree is not None:
        d = cKDTree(x).query(q)[0]
    else:
        d = np.concatenate([np.sqrt(((q[i:i + 200, None, :] - x[None, :, :])**2).sum(2).min(1)) for i in range(0, len(q), 200)])
    for N in (64, 128):
        print("M %7d, N %3d: spacing at t = 0 %.3f cells; at T/2 the distance of a surface point to the nearest marker: mean %.3f, median %.3f, 95 %% %.3f, 99 %% %.3f, largest %.3f cells"
              % (M, N, np.sqrt(4*np.pi*R*R/M)*N, d.mean()*N, np.median(d)*N, np.percentile(d, 95)*N, np.percentile(d, 99)*N, d.max()*N))
