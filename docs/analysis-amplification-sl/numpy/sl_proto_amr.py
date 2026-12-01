#!/usr/bin/env python3
"""AMR EMULATION (2026-12-01): sl_proto_amr.py N steps lsq quad plain L [r [sign|dist [L2]]]
L2 > 0: graded, L finest layers, then L2 finest cell sizes at the ratio 2, then the ratio r.
seed dist: the band also holds every cell with |psi|/|grad psi| <= L cells.

RESULT (MEASURED 2026-12-01, laptop; N = 64, 1046 steps, lsq, quad, plain; sign-mismatch
volume / V0 at T/2 | T; cell count / uniform count, mean over the run):
  uniform (L = 0)                    1.221 | 0.1114   1
  L = 6,  r = 4                      1.295 | 0.1875   0.30    (solver: 1.64 times uniform)
  L = 12, r = 4                      1.240 | 0.1430   0.59
  L = 6,  r = 2                      1.225 | 0.1284   0.33
  L = 3,  r = 2                      1.264 | 0.1414   0.23
  L = 12, r = 2                      1.218 | 0.1263   0.59
  L = 6,  r = 4, L2 = 6              1.232 | 0.1460   0.32
  L = 6,  r = 4, L2 = 12             1.220 | 0.1314   0.34
  L = 6,  r = 4, L2 = 24             1.223 | 0.1352   0.37
  L = 6,  r = 4, seed dist           1.236 | 0.1422   0.71

After every step the cells outside the band (the cells with a sign change among their 26
neighbours, dilated L-1 times, completed to whole blocks of r^3 cells, r = 4) are replaced
by the coarse representation P psi: block means, and in each block the quadratic of the
least-squares fit of the block means with its block mean removed. P is exact for a quadratic
field and P P = P. It models the loss of information outside the band, not the coarse step.
L = 0: no replacement (the plain run).
Numpy prototype of the semi-Lagrangian step on a uniform cubic mesh (laptop, N <= 64):
the deformation flow with the exact velocity, to compare interpolants at the departure point.
    sl_proto.py N steps interp profile      interp: lsq | tensor ; profile: quad | dist
Not the solver: the departure point uses the analytic velocity and gradient, the boundary
is edge-padded (the velocity is zero on the boundary). Prints the errors at T/2 and T."""
import sys, itertools, numpy as np
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))
import sl_exact_field as E, sl_grad_error as G
N=int(sys.argv[1]); steps=int(sys.argv[2]); interp=sys.argv[3]; prof={"quad":"quadraticSphere","dist":"signedDistance"}[sys.argv[4]]
T=3.0; h=1/N; dt=T/steps; c=np.array([0.35,0.35,0.35]); R=0.15
x=(np.arange(N)+.5)*h; Z,Y,X=np.meshgrid(x,x,x,indexing="ij"); P=np.stack([X,Y,Z])
psi,_,_=G.exact(prof,P,c,R); psi0=psi.copy()
offs=np.array([o for o in itertools.product((-1,0,1),repeat=3) if any(o)],int)
w=1/np.sum(offs.astype(float)**2,axis=1); Bm=G.basis(offs.astype(float)); A=np.linalg.solve((Bm*w[:,None]).T@Bm,(Bm*w[:,None]).T)
v0=E.v0_deformation
def gradv(Pt,eps=1e-6):
    Gd=np.zeros((3,3)+Pt.shape[1:])
    for j in range(3):
        d=np.zeros_like(Pt); d[j]=eps; Gd[j]=(v0(Pt+d)-v0(Pt-d))/(2*eps)
    return Gd
V=v0(P); GV=gradv(P); conv0=np.einsum('j...,ji...->i...',V,GV)       # (v0.grad)v0
def nb(p,o):                                                          # neighbour at offset o=(ox,oy,oz) of the padded field
    return p[1+o[2]:N+1+o[2], 1+o[1]:N+1+o[1], 1+o[0]:N+1+o[0]]
def lag(s): return (s*(s-1)/2, 1-s*s, s*(s+1)/2)
def evalat(psi,xi):
    p=np.pad(psi,1,mode="edge")
    if interp=="lsq":
        coef=np.zeros((9,)+psi.shape)
        for m,o in enumerate(offs):
            d=nb(p,o)-psi
            for i in range(9):
                if A[i,m]!=0: coef[i]+=A[i,m]*d
        b=[xi[0],xi[1],xi[2],.5*xi[0]**2,.5*xi[1]**2,.5*xi[2]**2,xi[0]*xi[1],xi[0]*xi[2],xi[1]*xi[2]]
        return psi+sum(bi*ci for bi,ci in zip(b,coef))
    Lx,Ly,Lz=lag(xi[0]),lag(xi[1]),lag(xi[2]); out=np.zeros_like(psi)
    for i,j,k in itertools.product(range(3),repeat=3):
        out+=Lx[i]*Ly[j]*Lz[k]*nb(p,(i-1,j-1,k-1))
    return out
def report(tag,psi,pe):
    ge,ok=G.fit_gradient(pe,h); gn=np.sqrt((ge**2).sum(0)); I=(np.abs(pe)<gn*h)&ok
    d=np.abs(psi-pe)/np.maximum(gn,1e-300)/h
    mism=((psi<0)!=(pe<0)).sum()*h**3/(4/3*np.pi*R**3)
    print(f"{tag}: N={N} steps={steps} {interp} {mode} {sys.argv[4]}: sign-mismatch volume / V0 = {mism:.4f}; displacement in I: mean {d[I].mean():.3f} h, median {np.median(d[I]):.3f} h; volume(psi<0)/V0 = {(psi<0).sum()*h**3/(4/3*np.pi*R**3):.3f} (exact {(pe<0).sum()*h**3/(4/3*np.pi*R**3):.3f})",flush=True)
def step(psi,t1):
    f1=np.cos(np.pi*t1/T); f0=np.cos(np.pi*(t1-dt)/T)
    xi=(-V*f1*dt+0.5*dt*dt*(V*(f1-f0)/dt+conv0*f1*f1))/h              # departure point of the step t^n -> t^{n+1}, in h
    if mode=="plain": return evalat(psi,xi)
    xib=(V*f0*dt+0.5*dt*dt*(V*(f1-f0)/dt+conv0*f0*f0))/h              # arrival point: the step back, t^{n+1} -> t^n
    fwd=evalat(psi,xi); back=evalat(fwd,xib)
    if mode=="bfecc": return evalat(psi+0.5*(psi-back),xi)
    if mode=="maccormack": return fwd+0.5*(psi-back)
mode=sys.argv[5] if len(sys.argv)>5 else "plain"
L=int(sys.argv[6]) if len(sys.argv)>6 else 0; r=int(sys.argv[7]) if len(sys.argv)>7 else 4
seed=sys.argv[8] if len(sys.argv)>8 else "sign"
L2=int(sys.argv[9]) if len(sys.argv)>9 else 0                        # graded: L2 layers (fine cells) of ratio 2 around the fine band
assert N%r==0
def qbasis(r):
    xf=(np.arange(r)+0.5)/r-0.5                                        # fine centres in a block, in block sizes
    XI=np.stack(np.meshgrid(xf,xf,xf,indexing="ij")[::-1])            # (x,y,z) offsets, arrays [k,j,i]
    qb=[XI[0],XI[1],XI[2],.5*XI[0]**2,.5*XI[1]**2,.5*XI[2]**2,XI[0]*XI[1],XI[0]*XI[2],XI[1]*XI[2]]
    return [b-b.mean() for b in qb]                                    # block mean removed (zero for the odd terms)
QB={rr:qbasis(rr) for rr in (2,4,8) if N%rr==0}
def coarse(psi,r=r):
    Nc=N//r; qb=QB[r]
    C=psi.reshape(Nc,r,Nc,r,Nc,r).mean(axis=(1,3,5)); p=np.pad(C,1,mode="edge")
    coef=np.zeros((9,)+C.shape)
    for m,o in enumerate(offs):
        d=p[1+o[2]:Nc+1+o[2],1+o[1]:Nc+1+o[1],1+o[0]:Nc+1+o[0]]-C
        for i in range(9):
            if A[i,m]!=0: coef[i]+=A[i,m]*d
    out=np.repeat(np.repeat(np.repeat(C,r,0),r,1),r,2)
    for i in range(9):
        out+=np.kron(coef[i],np.ones((r,r,r)))*np.tile(qb[i],(Nc,Nc,Nc))
    return out
def band(psi,L=L,r=r):
    Nc=N//r
    p=np.pad(psi,1,mode="edge"); lo=psi.copy(); hi=psi.copy()
    for o in offs:
        q=nb(p,o); lo=np.minimum(lo,q); hi=np.maximum(hi,q)
    m=(lo<=0)&(hi>=0)
    for _ in range(L-1): m=E.dilate(m)
    if seed=="dist":                                                   # in addition: the cells whose estimated distance |psi|/|grad psi| is below L cells
        g,_=G.fit_gradient(psi,h); m=m|(np.abs(psi)<=L*h*np.sqrt((g**2).sum(0)))
    mb=m.reshape(Nc,r,Nc,r,Nc,r).any(axis=(1,3,5))
    return np.repeat(np.repeat(np.repeat(mb,r,0),r,1),r,2)
nfine=[]
half=steps//2
for n in range(1,steps+1):
    psi=step(psi,n*dt)
    if L>0:
        m=band(psi)
        if L2>0:
            m2=band(psi,L+L2,r); psi=np.where(m,psi,np.where(m2,coarse(psi,2),coarse(psi,r))); nfine.append(m.mean()+(m2&~m).mean()/8)
        else:
            psi=np.where(m,psi,coarse(psi)); nfine.append(m.mean()+(~m).mean()/r**3)
    if n==half: report("T/2",psi,E.exact_field(N,n*dt,T,v0,prof,c,R,0.01))
report("T  ",psi,psi0)
if L>0: print(f"L={L} r={r} seed={seed}: L2={L2}: cell count / uniform count, mean {np.mean(nfine):.3f}, max {np.max(nfine):.3f}")
