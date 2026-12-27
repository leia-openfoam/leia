#!/usr/bin/env python3
"""How far does an error at the edge of the velocity-extension band reach towards the interface? (STATUS 11.49 item 92)

Usage: extension_band_width.py        prints two tables: error in the layers 0 to 3 / error just outside the band
DERIVED model, no solver run: a field that varies along the interface normal only, a planar interface, one Courant number."""
# Quadratic fit for a field that varies only along the interface normal: the 26-neighbour weighted fit reproduces the
# quadratic through the 3 layers, so one step is p + g s + H s^2/2 (Lax-Wendroff). Frame of the mesh; the interface moves
# with Courant number C. Outside the band (|offset| > W) each step adds a unit error (raw minus extended velocity).
import numpy as np
def run(C,W,P,grow):
    n=int(round(P/C)); N=int(P+160); x=np.arange(N,dtype=float); e=np.zeros(N); x0=70.
    for k in range(n):
        g=np.zeros(N);H=np.zeros(N); g[1:-1]=(e[2:]-e[:-2])/2; H[1:-1]=e[2:]-2*e[1:-1]+e[:-2]
        e=e-C*g+C*C/2*H; x0+=C
        d=np.abs(x-x0)-W
        e+=C*np.where(d>0,(np.minimum(d,5) if grow else 1.0),0)   # error per cell travelled
        e[0]=e[1]; e[-1]=e[-2]
    o=x-x0; far=P*(1.0)            # size of the error just outside the edge after path P
    return max(abs(e[np.abs(o)<=3.0]))/far
# check: fit reduction, 3D weights
import itertools
D=np.array([d for d in itertools.product((-1,0,1),repeat=3) if any(d)],float); w=1/(D**2).sum(1)
A=np.c_[D,D**2/2,D[:,0]*D[:,1],D[:,0]*D[:,2],D[:,1]*D[:,2]]; M=np.linalg.solve(A.T@(w[:,None]*A),A.T*w)
v=np.random.rand(3); p=v[(D[:,0]+1).astype(int)]-v[1]; c=M@p
print("fit reduces to 3 points:",np.allclose([c[0],c[3]],[(v[2]-v[0])/2,v[2]-2*v[1]+v[0]]),"other coefficients",abs(np.delete(c,[0,3])).max())
for grow in (0,1):
  print("error outside:", "grows linearly from the edge" if grow else "jump at the edge","; table = error in layers 0-3 / error outside")
  for C in (0.05,0.25,0.5):
    for P in (5,20,80,320):
        print(f" Co {C:4} path {P:4} cells: "+"  ".join(f"W{W}:{run(C,W,P,grow):.0e}" for W in (4,5,6,8,10,12,16)))
