#!/usr/bin/env python3
"""Does the mesh have to resolve a Navier slip length? (STATUS 11.59 item 39; statement of the supervisor: no, the wall shear stress.)

1. Channel 0 < y < 1, -u'' = pi^2 sin(pi y), slip u = lam du/dy at y = 0, no slip at y = 1. Exact
   u = sin(pi y) + lam pi (1 - y)/(1 + lam), stress pi/(1 + lam) on the slip wall. (With slip on both walls the
   force balance alone fixes the stress, and the test says nothing about lam.)
   Cell-centred finite volumes, wall gradient from the half cell.
2. Contact line: a MODEL stress 1/(r + lam), lam = 0.01, its integral over 0 < r < 1 from cells of size h. Not a solution of the flow.
"""
from math import log, pi, sin, sqrt


def channel(n, lam):
    h = 1/n
    wall = 1/(lam + h/2)
    b = [(1/h if i else wall) + (1/h if i < n - 1 else 2/h) for i in range(n)]
    d = [pi**2*sin(pi*(i + .5)*h)*h for i in range(n)]
    for i in range(1, n):
        m = -1/h/b[i-1]
        b[i] += m/h
        d[i] -= m*d[i-1]
    u = [0]*n
    u[-1] = d[-1]/b[-1]
    for i in range(n - 2, -1, -1):
        u[i] = (d[i] + u[i+1]/h)/b[i]
    e = sqrt(sum((u[i] - sin(pi*(i + .5)*h) - lam*pi*(1 - (i + .5)*h)/(1 + lam))**2 for i in range(n))/n)
    return e, abs(u[0]*wall*(1 + lam)/pi - 1)


print('channel: lam/h, L2 error of u, relative error of the wall stress, for N = 16, 32, 64')
for lam in (1e-4, 1e-3, 1e-2, 1e-1):
    print('  lam = %g:' % lam, ' | '.join('%.3g %.2e %.2e' % ((lam*n,) + channel(n, lam)) for n in (16, 32, 64)))
print('contact line model: cells per lam, error of the wall force in %')
for k in (.1, .2, .5, 1, 2, 5):
    n = round(k/.01)
    print('  %g: %.1f' % (k, 100*(sum(1/((i + .5) + .01*n) for i in range(n))/log(101) - 1)))
