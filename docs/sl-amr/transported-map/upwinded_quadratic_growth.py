# Growth, damping and phase error of one step: the quadratic fit, its upwinded forms, linear upwind (STATUS 11.59 item 23). Rows hq and hl of map_transport.cpp = "faces at t + dt/2".
import numpy as np, itertools
O=np.array(list(itertools.product((-1,0,1),repeat=3))); r2=(O**2).sum(1); W=np.where(r2>0,1/np.maximum(r2,1),0)
bas=lambda d:np.array([d[...,0],d[...,1],d[...,2],d[...,0]**2/2,d[...,1]**2/2,d[...,2]**2/2,d[...,0]*d[...,1],d[...,0]*d[...,2],d[...,1]*d[...,2]])
A=bas(O.astype(float)).T; B=np.linalg.solve(A.T@(W[:,None]*A),A.T*W)   # 9 x 27
def incr(th,d):   # Fourier symbol of P_c(d) - psi_c for the fit of the cell, th: (...,3)
    ph=np.exp(1j*th@O.T)-1; return ph@B.T@bas(np.array(d,float))
def cell(th,d): return 1+incr(th,d)
def near(th,d,s):  # P_u(x_d) - P_u(x_c), the fit of the neighbour at offset s
    s=np.array(s,float); return np.exp(1j*th@s)*(incr(th,np.array(d)-s)-incr(th,-s))
def upstream(th,d): # mean over the axes, weight |d_a|/sum|d|, of the upstream neighbours
    d=np.array(d,float); t=np.abs(d).sum(); out=0
    for a in range(3):
        if d[a]!=0: e=np.zeros(3); e[a]=np.sign(d[a]); out=out+abs(d[a])/t*near(th,d,e)
    return out
def nearestup(th,d): # neighbour in the direction of the displacement (rounded d/max|d|)
    d=np.array(d,float); return near(th,d,np.round(d/np.abs(d).max()))
def linup(th,d):   # Gauss linearUpwind, semi-discrete, exact in time; d = -u dt
    L=0
    for a in range(3):
        c=-d[a]; 
        if c==0: continue
        s=np.sign(c); z=np.exp(-1j*s*th[...,a]); L=L-abs(c)*((1-z)+.25*((1/z-z)-(1-z*z)))
    return np.exp(L)

gauss=lambda th:np.stack([1j*np.sin(th[...,a]) for a in range(3)],-1)
coefs=lambda th:(np.exp(1j*th@O.T)-1)@B.T      # 9 coefficients of the fit of the cell
def faceup(th,d,grad,quad,lam=1.):  # sum over the axes of |d_a| (value at the upstream face from the upstream cell - value at the downstream face from the cell); lam blends with the central form
    d=np.array(d,float); c=coefs(th); g=gauss(th) if grad=='gauss' else c[...,:3]; H=c[...,3:6]; out=0
    for a in range(3):
        if d[a]==0: continue
        s=np.sign(d[a]); z=np.exp(1j*s*th[...,a]); w=s*g[...,a]/2; q=H[...,a]/8 if quad else 0
        own_dn=1-w+q; up_up=z*(1-w+q); own_up=1+w+q; dn_dn=(1/z)*(1+w+q)
        out=out+abs(d[a])*((1+lam)/2*(up_up-own_dn)+(1-lam)/2*(own_up-dn_dn))
    return out
def timeterm(th,d): c=coefs(th); b=bas(np.array(d,float)); return c[...,3:]@b[3:]
mk=lambda gr,qu,lam=1.:(lambda th,d:1+faceup(th,d,gr,qu,lam)+timeterm(th,d))
def jump(th,d,c0):   # present step plus c0 |d_a| times the jump of the two polynomials at the faces
    d=np.array(d,float); c=coefs(th); out=0
    for a in range(3):
        for s in (1,-1): z=np.exp(1j*s*th[...,a]); w=s*c[...,a]/2; q=c[...,3+a]/8; out=out+abs(d[a])*c0*(z*(1-w+q)-(1+w+q))
    return 1+incr(th,d)+out

def pol(c,x): return 1+c@bas(np.array(x,float))
def half(th,d,lin=False):   # sum_a |d_a| (P_up(x_up + d/2) - P_c(x_dn + d/2))
    d=np.array(d,float); c=coefs(th).copy(); out=1
    if lin: c[...,3:]=0
    for a in range(3):
        if d[a]==0: continue
        s=np.sign(d[a]); e=np.zeros(3); e[a]=s; z=np.exp(1j*th@e); out=out+abs(d[a])*(z*pol(c,-e/2+d/2)-pol(c,-e/2+d/2))
    return out
def halfT(th,d):   # the same without the half step along the face normal direction a only in the cross directions removed (transverse part only through the own step)
    d=np.array(d,float); c=coefs(th); out=1
    for a in range(3):
        if d[a]==0: continue
        s=np.sign(d[a]); e=np.zeros(3); e[a]=s; z=np.exp(1j*th@e); u=np.zeros(3); u[a]=d[a]; out=out+abs(d[a])*(z*pol(c,-e/2+u/2)-pol(c,-e/2+u/2))
    b=bas(d); return out+c[...,6:]@b[6:]
S={'cell (present)':cell,'faces at t (up2)':mk('fit',1),'faces at t + dt/2, quadratic':half,'faces at t + dt/2, linear':lambda th,d:half(th,d,True),'normal half step, own cross terms':halfT,'linear upwind':linup}
g=np.linspace(-np.pi,np.pi,19); TH=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
rng=np.random.default_rng(1); dirs=[np.array(v,float)/np.abs(v).max() for v in ((1,0,0),(1,1,0),(1,1,1),(1,.5,.25),(1,.3,0))]+[v/np.abs(v).max() for v in rng.normal(size=(12,3))]
print('largest growth factor |G| over all modes and 17 directions, for the Courant number max_a |d_a|')
for n,f in S.items(): print('%-40s'%n,'  '.join('%.2f: %.4f'%(C,max(np.abs(f(TH,C*v)).max() for v in dirs)) for C in (.02,.1,.3,.4,.5,.6,.8,1.)))
print('\nthe same against the sum of the |d_a|')
for n,f in S.items(): print('%-40s'%n,'  '.join('%.2f: %.4f'%(C,max(np.abs(f(TH,C*v/np.abs(v).sum())).max() for v in dirs)) for C in (.3,.5,.7,.9,1.)))
print('\nafter a transport over 20 cells along an axis, C = 0.05 and 0.3: amplitude and position error (cells) of a wave of L cells')
for n,f in S.items():
    row=[]
    for C in (.05,.3):
        for L in (4,6,8,12):
            k=2*np.pi/L; G=f(np.array([k,0,0.]),[-C,0,0]); m=20/C; row.append('%4.2f %+6.2f'%(abs(G)**m,(np.angle(G)+k*C)*m/k))
    print('%-40s'%n,' | '.join(row))
