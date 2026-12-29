#!/usr/bin/env python3
"""check_frame_map.py: the departure map of deform_proto.cpp, FRAME=rot, LAW=time, followed over the whole period without interpolation.
Every point must return to its start (exact end state of frame A); the error must fall with dt^2. Second output: how the path of the liquid
splits into motion normal to and along the interface, with and without the rotation (normal from the exact deformation gradient)."""
import numpy as np
pi=np.pi; T=3.
def vC(y):
    x,yy,z=y; s=lambda a:np.sin(pi*a)**2; d=lambda a:pi*np.sin(2*pi*a); g=lambda a:np.sin(2*pi*a); e=lambda a:2*pi*np.cos(2*pi*a)
    v=np.array([2*s(x)*g(yy)*g(z),-g(x)*s(yy)*g(z),-g(x)*g(yy)*s(z)])
    J=np.array([[2*d(x)*g(yy)*g(z),2*s(x)*e(yy)*g(z),2*s(x)*g(yy)*e(z)],[-e(x)*s(yy)*g(z),-g(x)*d(yy)*g(z),-g(x)*s(yy)*e(z)],[-e(x)*g(yy)*s(z),-g(x)*e(yy)*s(z),-g(x)*g(yy)*d(z)]])
    return v,J,np.einsum('ab...,b...->a...',J,v)
def foot(X,n,m,rot):
    S=lambda k:T/pi*np.sin(pi*k/m); ds=S(n)-S(n-1); z1,z0=(2*pi*n/m,2*pi*(n-1)/m) if rot else (0,0)
    a,b=X[0]-.5,X[1]-.5; y=np.array([np.cos(z1)*a+np.sin(z1)*b+.5,-np.sin(z1)*a+np.cos(z1)*b+.5,X[2]])
    v,J,C=vC(y); p=y-ds*v+.5*ds*ds*C; a,b=p[0]-.5,p[1]-.5
    return np.array([np.cos(z0)*a-np.sin(z0)*b+.5,np.sin(z0)*a+np.cos(z0)*b+.5,p[2]])
r=np.random.default_rng(1).normal(size=(3,4000)); r/=np.linalg.norm(r,axis=0); X0=.35+.15*r
for rot in (0,1):
    for m in (1046,2092,4184):
        X=X0.copy(); 
        for n in range(m,0,-1): X=foot(X,n,m,rot)
        print(f"rotation {rot} steps {m}: mean distance to the start after the whole loop {np.linalg.norm(X-X0,axis=0).mean():.3e}")
# path normal to the interface: normal n ~ F^-T N, area ~ |F^-T N|; weight = area
m=2092
for rot in (0,1):
    y=X0.copy(); A=np.broadcast_to(np.eye(3)[:,:,None],(3,3,y.shape[1])).copy(); nn=0; tt=0; w0=0
    for k in range(m//2):
        t=(k+.5)*T/m; c=np.cos(pi*t/T); v,J,_=vC(y); y=y+T/m*c*v; A=A-T/m*c*np.einsum('ab...,bc...->ac...',A,J)
        n=np.einsum('ab...,a...->b...',A,r); a=np.linalg.norm(n,axis=0); n=n/a
        U=c*v+(2*pi/T*np.array([-(y[1]-.5),y[0]-.5,0*y[0]]) if rot else 0); un=np.abs((U*n).sum(0)); ut=np.sqrt(np.maximum((U*U).sum(0)-un**2,0))
        nn+=T/m*(un*a).sum()/a.sum(); tt+=T/m*(ut*a).sum()/a.sum()
    print(f"rotation {rot}: path of the interface until T/2, mean over its area, box lengths: normal {nn:.3f}, tangential {tt:.3f}")
