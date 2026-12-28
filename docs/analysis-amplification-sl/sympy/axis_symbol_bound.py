#!/usr/bin/env python3
"""Bound of the interior symbol for a velocity along a mesh axis: |G| <= 1 for 0 <= Co <= 1 (exact rational arithmetic).

The 26-point least-squares quadratic (weights 1/|xi|^2) on a lattice of cubes, evaluated at xi_d = (-Co, 0, 0), has the symbol
G = 1 - i Co D1 + Co^2 D2 / 2 with x_i = cos(theta_i). |G|^2 - 1 = Co^2 (D1^2 + D2 + Co^2 D2^2/4) <= Co^2 (D1^2 + D2 + D2^2/4), and
-(D1^2 + D2 + D2^2/4) has only nonnegative Bernstein coefficients on [-1,1]^3. The Lean proof with this certificate is
formal/SlTransportProofs/SlTransportProofs/AxisSymbol.lean. The script exits with 1 if a statement fails.

    python3 axis_symbol_bound.py [--certificate]      (--certificate prints the sum of the Bernstein terms of the Lean proof)
"""
import itertools
import sys
from math import comb

import sympy as sp

R = sp.Rational
x = sp.symbols("x y z")
s = sp.symbols("s1:4")
nb = [k for k in itertools.product((-1, 0, 1), repeat=3) if any(k)]
B = sp.Matrix([[k[0], k[1], k[2], R(k[0]**2, 2), R(k[1]**2, 2), R(k[2]**2, 2), k[0]*k[1], k[0]*k[2], k[1]*k[2]] for k in nb])
W = sp.diag(*[R(1, sum(a*a for a in k)) for k in nb])
A = (B.T*W*B).inv()*B.T*W


def mode(k):
    e = sp.Integer(1)
    for a in range(3):
        e *= 1 if k[a] == 0 else x[a] + sp.I*k[a]*s[a]
    return sp.expand(e) - 1


q = (A*sp.Matrix([mode(k) for k in nb])).applyfunc(sp.expand)
D1, D2 = sp.factor(sp.expand(q[0]/sp.I)), sp.factor(q[3])
print("D1 =", D1)
print("D2 =", D2)
N = sp.expand(-((1 - x[0]**2)*sp.cancel(D1/s[0])**2 + D2 + D2**2/4))
a = sp.symbols("a b c")                                   # x = 2a-1, y = 1-2b, z = 1-2c, the unit cube
P = dict(sp.Poly(sp.expand(N.subs(dict(zip(x, (2*a[0] - 1, 1 - 2*a[1], 1 - 2*a[2]))), simultaneous=True)), *a).terms())
bern = {}
for i in itertools.product(range(3), repeat=3):
    bern[i] = sum(P.get(k, 0)*sp.prod([R(comb(i[n], k[n]), comb(2, k[n])) for n in range(3)])
                  for k in itertools.product(*[range(j + 1) for j in i]))
print("Bernstein coefficients: smallest %s, largest %s" % (min(bern.values()), max(bern.values())))
C = sp.symbols("Co", positive=True)
line = sp.factor(sp.expand(((1 + C**2*D2/2)**2 + C**2*(1 - x[0]**2)*sp.cancel(D1/s[0])**2 - 1).subs({x[1]: 1, x[2]: 1})))
print("|G|^2 - 1 at theta_2 = theta_3 = 0:", line)
terms = []
for (i, j, k), v in bern.items():
    if v:
        f = []
        for hi, lo, n in (("(1+x)", "(1-x)", i), ("(1-y)", "(1+y)", j), ("(1-z)", "(1+z)", k)):
            f += [hi]*n + [lo]*(2 - n)
        terms.append("(%s)*(%s)" % (R(v*492804)*comb(2, i)*comb(2, j)*comb(2, k)/64, "*".join(f)))
ok = min(bern.values()) >= 0 and sp.expand(sum(map(sp.sympify, terms)) - 492804*N) == 0 \
    and sp.expand(line - C**2*(C**2 - 1)*(1 - x[0])**2) == 0
if "--certificate" in sys.argv:
    print("\n+ ".join(terms))
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
