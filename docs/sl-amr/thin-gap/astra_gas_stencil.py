#!/usr/bin/env python3
"""Check one translated foot on exact local data from a deformed sphere.

The displacement before this step is manufactured. Both maps have unit
Jacobian and an all-gas stencil. This tests the local formula, independent
of a time history, the boundary treatment and adaptive mesh transfer.
"""
import numpy as np
from ridge_fit_deformation import XI, basis, operator

r = 0.15 * 64
d = 0.25
delta = 0.26
nodes = np.vstack((np.zeros(3), XI))
step = np.array([d, 0., 0.])
fit = operator("H", 0.)
off = basis(step) @ fit
plain = np.r_[1.-off.sum(), off]
x, y, z = nodes.T
tensor = np.where((y == 0) & (z == 0),
                  np.where(x == 0, 1.-d*d, d*(d+x)/2), 0.)


def labels(p, transverse, k):
    s, t, u = np.moveaxis(p, -1, 0)
    s = s - d
    u = r + delta + u/4
    if transverse:
        s = s - k*t*t
    else:
        u = u + k*s*s
    return np.stack((s, 4*t, u), axis=-1)


def dot(a, b):
    return np.sum(a*b, axis=-1)


def sphere(a):
    return (dot(a, a) - r*r)/(2*r)


def check(name, transverse, k):
    # Evaluate a full stencil of updated M to obtain its fitted gradient.
    p = nodes[:, None, :] + nodes[None, :, :]
    a = labels(p, transverse, k)
    q = sphere(a)
    assert np.all(q[0] > 0)
    direct = q @ tensor
    displacement = a-p
    gsum = (a+p)/r
    covariance = dot(displacement, gsum) @ tensor - dot(
        tensor @ displacement, tensor @ gsum)
    mapped = direct - covariance/2
    exact = sphere(labels(nodes+step, transverse, k))
    grad = fit[:3] @ (mapped[1:] - mapped[0])
    projected = direct[0] + (mapped[0]-direct[0])/(1+dot(grad, grad))
    true = exact[0]
    value = plain @ q[0]
    print(name, "exact, fit, tensor, map, projection",
          *(f"{v:.10g}" for v in (true, value, direct[0], mapped[0], projected)))
    np.testing.assert_allclose(mapped, exact, rtol=0, atol=1e-10)
    mixed = 7/13
    bias = k*d*mixed/r if transverse else 3*k*k*d*d*(1-d*d)/(2*r)
    np.testing.assert_allclose(value, true-bias, rtol=0, atol=1e-10)
    np.testing.assert_allclose(direct[0], true if transverse else true-bias,
                               rtol=0, atol=1e-10)
    predicted = [-k*mixed/r if transverse else 0., 0.,
                 (r+delta+(0 if transverse else k*mixed))/(4*r)]
    np.testing.assert_allclose(grad, predicted, rtol=0, atol=1e-10)
    assert (value < 0) == (k > 0)
    assert (projected < 0) == (k > 0 and not transverse)


if __name__ == "__main__":
    check("affine", False, 0)
    check("transverse", True, 20)
    check("aligned", False, 20)
