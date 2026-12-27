#!/usr/bin/env python3
"""Two ways to give a cell the velocity of an interface point (STATUS 11.49 item 95): the closest point, or the point where the line of
grad(psi) through the cell meets the interface. psi is a quadratic, not a distance. Rate of |grad psi| along the flow: -n.(grad u).n,
n = grad(psi)/|grad(psi)|. DERIVED, 2D ellipse with half axes A, B in cells; interface velocity = the strain (x,-y), so the raw rate is up to 1."""
import numpy as np
A,B=16.,5.
psi=lambda x:.5*B*(x[0]**2/A**2+x[1]**2/B**2-1)
g=lambda x:np.array([B*x[0]/A**2,x[1]/B])
def closest(x):            # nearest boundary point: fine scan, then Newton on the angle
    t=np.linspace(0,2*np.pi,2001); t=t[np.argmin((A*np.cos(t)-x[0])**2+(B*np.sin(t)-x[1])**2)]
    for _ in range(30):
        c,s=np.cos(t),np.sin(t); F=(A*c-x[0])*(-A*s)+(B*s-x[1])*(B*c)
        J=A*A*s*s+B*B*c*c-(A*c-x[0])*A*c-(B*s-x[1])*B*s; t-=F/J if abs(J)>1e-12 else 0
    return np.array([A*np.cos(t),B*np.sin(t)])
def line(x):               # lines of grad(psi): (x,y) -> (x e^{B t/A^2}, y e^{t/B}); psi = 0 by bisection
    f=lambda t:psi((x[0]*np.exp(B*t/A**2),x[1]*np.exp(t/B)))
    lo,hi=-400.,400.
    for _ in range(200):
        m=.5*(lo+hi); lo,hi=(m,hi) if f(m)<0 else (lo,m)
    return np.array([x[0]*np.exp(B*lo/A**2),x[1]*np.exp(lo/B)])
u=lambda p:np.array([p[0],-p[1]])
def rate(x,pt,e=1e-4):
    n=g(x); n=n/np.linalg.norm(n); return -(n@(u(pt(x+e*n))-u(pt(x-e*n))))/(2*e)
print("ellipse 16 : 5 cells, rim radius 1.6 cells; rms of the rate over the cells per distance (raw velocity field: rms in the last column)")
rng=np.random.default_rng(1)
for name,sel in(("at the rim",lambda p:abs(p[0])>.93*A),("elsewhere",lambda p:abs(p[0])<=.93*A)):
  for side in(1,-1):
    out=[]
    for d in(.5,1.5,2.5,4.5):
        R=[[],[],[]]
        for t in np.linspace(.01,2*np.pi+.01,400,endpoint=False):
            p=np.array([A*np.cos(t),B*np.sin(t)])
            if not sel(p): continue
            n=g(p);n/=np.linalg.norm(n);x=p+side*d*n
            if side<0 and (psi(x)>=0 or abs(np.linalg.norm(x-closest(x))-d)>1e-6): continue   # past the medial axis
            m=g(x);m/=np.linalg.norm(m)
            R[0].append(rate(x,closest));R[1].append(rate(x,line));R[2].append(m@np.array([-m[0],m[1]]))
        out.append("%.1f: "%d+(" / ".join("%.0e"%np.sqrt(np.mean(np.square(r))) for r in R)+" (n=%d)"%len(R[0]) if R[0] else "none"))
    print(f"{name:10} {'outside' if side>0 else 'inside '} distance: closest / grad line / raw |  "+"  |  ".join(out))
