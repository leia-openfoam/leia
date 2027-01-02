#!/usr/bin/env python3
"""Cubic wall-transfer unit test for an oblique point in a translating sphere.

The simple outflow face has no imposed datum. At an edge two such
faces meet. Fit the scalar in the parent and its face neighbors,
then compare the eight child predictions with the exact quadratic.
"""
import itertools
import numpy as np


def q(x):
    return (np.sum((x-[1.6,.5,.5])**2,axis=-1)-.15**2)/.3


def fit(c,h):
    delta = np.array(list(itertools.product((-1,0,1), repeat=3)))
    keep = (delta!=0).any(axis=1)&(c+h*delta<[2.,1.,1.]).all(axis=1)
    r = delta[keep]
    x,y,z = r.T
    mat = np.column_stack((r,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z))
    b = q(c+h*r)-q(c)
    w = 1/np.linalg.norm(r,axis=1)
    full = np.linalg.matrix_rank(mat)==9
    if not full:
        mat = mat[:,:3]
    coeff = np.linalg.lstsq(mat*w[:,None],b*w,rcond=None)[0]
    g = coeff[:3]/h
    H = np.zeros((3,3))
    if full:
        a,b,c,u,v,w = coeff[3:]/h**2
        H = np.array([[a,u,v],[u,b,w],[v,w,c]])
    return g,H,full


def compare(n,faces):
    h = 2/n
    end = np.array([2.,1.,1.])
    c = end-h*np.where(np.arange(3)<faces,.5,n//4-.5)
    g,H,full = fit(c,h)
    assert not full
    children = h*np.array(list(itertools.product((-.25,.25),repeat=3)))
    def error(g,H):
        values = q(c)+children@g+.5*np.sum((children@H)*children,axis=1)
        return np.mean((values-q(c+children))**2)**.5
    base = error(g,H)
    gs,hs = [],[]
    for shift in np.vstack((np.eye(3),-np.eye(3)))*h:
        if np.any(c+shift>end):
            continue
        a,A,full = fit(c+shift,h)
        if full:
            gs.append(a-A@shift)
            hs.append(A)
    if gs:
        g,H = np.mean(gs,axis=0),np.mean(hs,axis=0)
    print(n,faces,len(gs),f"{base:.8g}",f"{error(g,H):.8g}")


if __name__=="__main__":
    print("finest missing_normals full_neighbors quadraticFit interiorExtended")
    for n in (32,48,64):
        for count in (1,2,3):
            compare(n,count)
