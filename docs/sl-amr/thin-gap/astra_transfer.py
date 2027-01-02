#!/usr/bin/env python3
"""A single refinement and one departure on cubic cells.

Sample an affine incompressible material map. In this unit test the
level set, initial gradient and all transported fields have degree at
most two. Measure the error of copying the additional fields alone.
"""
import itertools
import numpy as np


def quadratic(x):
    return (((x-.35)**2).sum(axis=-1)-.15**2)/.3


def displacement(x, shear):
    a = np.zeros_like(x)
    a[...,0] = .125 + shear*(x[...,1]-.5)
    return a


def run(n, shear):
    x = np.moveaxis((np.indices((2*n,)*3)+.5)/(2*n), 0,-1)
    parent = (np.floor(x*n)+.5)/n
    d = np.array([-.13,.21,.08])
    target = quadratic(x[1:-1,1:-1,1:-1]+d/(2*n)
                       +displacement(x[1:-1,1:-1,1:-1]+d/(2*n),shear))
    def interp(f):
        y = np.zeros_like(f[1:-1,1:-1,1:-1])
        for r in itertools.product((-1,0,1),repeat=3):
            w = np.prod([a*(a+j)/2 if j else 1-a*a for j,a in zip(r,d)])
            y += w*f[tuple(slice(1+j,2*n-1+j) for j in r)]
        return y
    def inner(a,b):
        return np.einsum("...i,...i->...",a,b)
    p = interp(quadratic(x+displacement(x,shear)))
    for kind in ("copy","jet"):
        delta = displacement(parent,shear)
        g0 = (parent-.35)/.15
        g = g0 + delta/.15
        if kind=="jet":
            # Analytic Taylor increments only for this unit test.
            r = x-parent
            diff = np.zeros_like(delta)
            diff[...,0] = shear*r[...,1]
            delta += diff
            g0 += r/.15
            g += (r+diff)/.15
        c = interp(inner(delta,g+g0))-inner(interp(delta),interp(g+g0))
        pair = p-c/4
        rms = lambda y: np.mean(y*y)**.5
        print(n,shear,kind,"direct",rms(p-target),"pair",rms(pair-target),
              "D",rms(delta-displacement(x,shear)),"G0",rms(g0-(x-.35)/.15),
              "wrong signs",np.count_nonzero(pair*target<0))


if __name__=="__main__":
    for shear in (0.,1.):
        for n in (16,32,64):
            run(n,shear)
