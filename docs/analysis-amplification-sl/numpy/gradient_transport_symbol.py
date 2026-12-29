#!/usr/bin/env python3
"""Growth factor of the step that carries psi and h grad(psi) (cubic least squares, STATUS.md 11.49 item 152); constant velocity.
Prints the largest spectral radius and the largest norm of powers over wave vectors and Courant vectors, for G and for the present step V."""
import itertools, numpy as np
rng = np.random.default_rng(1); O = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float)
def B(z): x, y, w = z; return np.array([x,y,w,x*x/2,y*y/2,w*w/2,x*y,x*w,y*w,x**3,y**3,w**3,x*x*y,x*x*w,y*y*x,y*y*w,w*w*x,w*w*y,x*y*w])
def D(z):
    x, y, w = z
    return np.array([[1,0,0,x,0,0,y,w,0,3*x*x,0,0,2*x*y,2*x*w,y*y,0,w*w,0,y*w],[0,1,0,0,y,0,x,0,w,0,3*y*y,0,x*x,0,2*y*x,2*y*w,0,w*w,x*w],[0,0,1,0,0,w,0,x,y,0,0,3*w*w,0,x*x,0,y*y,2*w*x,2*w*y,x*y]], float)
def op(G):
    nc = 19 if G else 9; A, W, s = [], [], []
    for m, o in enumerate(O):
        q = o @ o
        if q: A.append(B(o)[:nc]); W.append(1/q); s.append((m, 0))
        if G:
            for d in range(3): A.append(D(o)[d][:nc]); W.append(1/q if q else 1); s.append((m, d+1))
    A = np.array(A); W = np.array(W); return np.linalg.solve(A.T @ (W[:, None]*A), A.T*W), s, nc
th = np.concatenate([rng.uniform(-np.pi, np.pi, (4000, 3)), rng.uniform(-.8, .8, (1500, 3)), np.array(list(itertools.product((0, np.pi/2, np.pi), repeat=3)))])
for G in (False, True):
    M, s, nc = op(G); nf = 4 if G else 1; E = np.exp(1j*th @ O.T); C = np.zeros((len(th), nc, nf), complex)
    for r, (m, f) in enumerate(s):
        C[:, :, f] += E[:, m, None]*M[None, :, r]
        if f == 0: C[:, :, 0] -= M[None, :, r]
    for co in (.1, .3, .5, .75, 1.):
        rad = pw = 0
        for d in [(1,0,0), (1,1,0), (1,1,1), *rng.uniform(-1, 1, (25, 3))]:
            z = -co*np.array(d, float); K = np.zeros((len(th), nf, nf), complex); K[:, 0, 0] = 1; K[:, 0] += np.einsum('m,tmf->tf', B(z)[:nc], C)
            if G: K[:, 1:] = np.einsum('am,tmf->taf', D(z)[:, :nc], C)
            rad = max(rad, np.abs(np.linalg.eigvals(K)).max()); Q = np.linalg.matrix_power(K, 200); pw = max(pw, np.linalg.norm(Q, axis=(1, 2)).max())
        print("G" if G else "V", f"Co per component <= {co}: largest spectral radius - 1 = {rad-1:+.2e}, largest norm of the 200th power {pw:.2f}")
