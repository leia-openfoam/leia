#!/usr/bin/env python3
"""Symbol of the interpolation arms of deform_proto.cpp on the uniform lattice (S1 of PREREGISTRATION.md).
G(theta) for a departure point z (cells) = sum of the weights of the data times exp(i theta.o). For every arm: largest |G| over the
waves and over z in [-0.5,0.5]^3, the damping and the phase error of waves of 8 and 12 cells over 100 cells of travel at Co 0.3."""
import itertools, numpy as np
O=np.array(list(itertools.product((-1,0,1),repeat=3)),float); q=np.abs(O).sum(1).astype(int); o3=O
def B(z): x,y,w=z.T if z.ndim>1 else z; return np.stack([x,y,w,x*x/2,y*y/2,w*w/2,x*y,x*w,y*w],-1)
def fit(f,e,c):
    w=np.array([0,f,e,c])[q]; b=B(O); return np.linalg.solve(b.T@(w[:,None]*b),b.T*w)      # 9 x 27
FIT={"lsq":fit(1,1/2,1/3),"w4":fit(1,1/4,1/9),"iso":fit(1,1/4,1/16)}
def Bm(z):
    x,y,w=z.T if z.ndim>1 else z; return np.concatenate([B(z),np.stack([x*x*y,x*x*w,y*y*x,y*y*w,w*w*x,w*w*y,x*y*w],-1)],-1)
_w=np.array([0,1,1/2,1/3])[q]; _b=Bm(O); MIX=np.linalg.solve(_b.T@(_w[:,None]*_b),_b.T*_w)
def G_fit(M,z,E):                                      # E: waves x 27, exp(i theta.o); data psi_o - psi_c
    return 1+(E-1)@(M.T@B(z))
def G_tensor(z,th,n):
    r=1
    for a in range(3):
        s=np.arange(-n,n+1); L=np.array([np.prod([(z[a]-t)/(k-t) for t in s if t!=k]) for k in s]); r=r*(np.exp(1j*np.outer(th[:,a],s))@L)
    return r
def cubmon(z): x,y,w=np.atleast_2d(z).T; return np.stack([x**3/6,y**3/6,w**3/6,x*x*y/2,x*x*w/2,y*y*x/2,y*y*w/2,w*w*x/2,w*w*y/2,x*y*w],-1)
def G_cubic(z,E):
    M=FIT["lsq"]; c=(E-1)@M.T                          # waves x 9, coefficients (amplitude of the wave at the cell)
    D=E@M[:3].T                                        # slope of a wave field along x,y,z (rows sum to a derivative; constant removed)
    D=D-(M[:3].sum(1))                                 # value of the own cell
    H=c[:,3:]                                          # xx yy zz xy xz yz
    d=lambda a,h: D[:,a]*H[:,h]
    t=np.stack([d(0,0),d(1,1),d(2,2),(d(1,0)+2*d(0,3))/3,(d(2,0)+2*d(0,4))/3,(d(0,1)+2*d(1,3))/3,(d(2,1)+2*d(1,5))/3,(d(0,2)+2*d(2,4))/3,(d(1,2)+2*d(2,5))/3,(d(0,5)+d(1,4)+d(2,3))/3],-1)
    data=(E-1)-t@cubmon(O).T
    return 1+t@cubmon(z)[0]+data@(M.T@B(z))
def G(arm,z,th,E):
    if arm in FIT: return G_fit(FIT[arm],z,E)
    if arm=="mix": return 1+(E-1)@(MIX.T@Bm(z))
    if arm=="tensor": return G_tensor(z,th,1)
    if arm=="lag5": return G_tensor(z,th,2)
    return G_cubic(z,E)
n=24; a=np.linspace(-np.pi,np.pi,n+1)[:-1]; TH=np.stack(np.meshgrid(a,a,a,indexing="ij"),-1).reshape(-1,3); EE=np.exp(1j*TH@O.T)
rng=np.random.default_rng(1); Z=[np.array(z) for z in itertools.product((0,.05,.15,.3,.5),repeat=3)]+list(rng.uniform(-.5,.5,(60,3)))
dirs=rng.normal(size=(200,3)); dirs/=np.linalg.norm(dirs,axis=1)[:,None]; ud=rng.normal(size=(40,3)); ud/=np.linalg.norm(ud,axis=1)[:,None]
print("arm     max|G|   at Co<=.05   | rms phase error (cells) and mean amplitude after 100 cells, waves of 8 | 12 | 16 cells")
if __name__=="__main__":
  for arm in ("lsq","w4","iso","mix","tensor","cubic","lag5"):
    m=max(np.abs(G(arm,z,TH,EE)).max() for z in Z); ms=max(np.abs(G(arm,z,TH,EE)).max() for z in Z if np.abs(z).max()<=.05)
    s=f"{arm:7s} {m:.6f} {ms:.6f}"
    for L in (8,12,16):
        th=2*np.pi/L*dirs; E=np.exp(1j*th@O.T); pe=[];am=[]
        for u in ud:
            z=-.3*u; g=G(arm,z,th,E); nst=100/.3; ph=np.angle(g*np.exp(-1j*th@z)); pe.append(ph*nst/(2*np.pi/L)); am.append(np.abs(g)**nst)
        s+=f" | {np.sqrt(np.mean(np.square(pe))):7.3f} {np.mean(am):.3f}"
    print(s)
