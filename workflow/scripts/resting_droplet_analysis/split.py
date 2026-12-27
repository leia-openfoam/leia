import sys
src=open(__import__("os").environ["RD"]+"/leak.py").read().split("z=np.where(")[0]; exec(src)
B=[];w=[];OFF=[(i,j,k) for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1) if (i,j,k)!=(0,0,0)]
for o in OFF:
    x=np.array(o,float); B.append([*x,.5*x[0]**2,.5*x[1]**2,.5*x[2]**2,x[0]*x[1],x[0]*x[2],x[1]*x[2]]); w.append(1/(x@x))
B=np.array(B);W=np.diag(w);PP=np.linalg.solve(B.T@W@B,B.T@W)
band=np.zeros((N,N,N),bool); idx=np.stack(np.meshgrid(*[np.arange(N)]*3,indexing="ij"),-1); band=np.abs(np.linalg.norm(idx-N/2+.5,axis=-1)-R)<3.2
def kapcell(psi):   # curvature (1/h) of the cells with the Hessian at the closest point; lattice units
    A=psi[G3]; D=np.zeros((9,)+A.shape)
    for m,o in enumerate(OFF):
        d=np.roll(A,(-o[0],-o[1],-o[2]),(0,1,2))-A
        for q in range(9):
            if PP[q,m]: D[q]+=PP[q,m]*d
    g=np.moveaxis(D[:3],0,-1); Hs=np.zeros(A.shape+(3,3))
    for q,(i,j) in enumerate(((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))): Hs[...,i,j]=Hs[...,j,i]=D[3+q]
    ii=np.argwhere(np.abs(np.linalg.norm(idx-N/2+.5,axis=-1)-R)<2.0); t=tuple(ii.T); gc=g[t];Hc=Hs[t];pc=A[t]; s=np.zeros((len(ii),3))
    for it in range(60):    # closest point on the own quadric
        gs=gc+np.einsum("nij,nj->ni",Hc,s); val=pc+(gc*s).sum(1)+.5*np.einsum("ni,nij,nj->n",s,Hc,s); a=((s*gs).sum(1)-val)/(gs**2).sum(1); s=a[:,None]*gs
    gs=gc+np.einsum("nij,nj->ni",Hc,s); f=ii+s; l=np.floor(f).astype(int); u=f-l; Hf=0
    for a in(0,1):
        for b in(0,1):
            for d in(0,1): Hf=Hf+((u[:,0] if a else 1-u[:,0])*(u[:,1] if b else 1-u[:,1])*(u[:,2] if d else 1-u[:,2]))[:,None,None]*Hs[l[:,0]+a,l[:,1]+b,l[:,2]+d]
    G=(gs**2).sum(1); k=(np.trace(Hf,axis1=1,axis2=2)*G-np.einsum("ni,nij,nj->n",gs,Hf,gs))/G**1.5
    out=np.full(nc,np.nan); out[G3[t]]=k/h; return out
b_=T[-1]; tr=T[1] if len(T)>3 else T[0]; p0=internal(f"{c}/{tr}/psi"); p1=internal(f"{c}/{b_}/psi"); al=internal(f"{c}/{b_}/alpha.water"); ph=internal(f"{c}/{b_}/phi"); kf=internal(f"{c}/{b_}/kappaStableFootFace")
dA=al[nb]-al[ow]; j=np.where(dA!=0)[0]; q=(abs(r-R)<.6)&(abs(r-R)>.3); s0=np.median((p1/(r-R))[q]); slope=s0*r/R
sk=np.sign(kf[j].mean()); k0=kapcell(p0); k1=kapcell(p1); face=lambda v:(v[ow[j]]+v[nb[j]])/2; sg0=np.sign(face(k0).mean())
kp=sk*kf[j]-2000; kr=sg0*(face(k1)-face(k0)); print("== ",c.split("/")[0]," replica against solver: corr %.3f rms %.2e %.2e"%(np.corrcoef(kp,kr)[0,1],kr.std(),kp.std()))
dp=p1-p0; eta=-dp/slope; en=interp(eta,n*R*(1) if False else np.where((r>1)[:,None],n*R,R*np.array([1,0,0]))); en=np.where(np.abs(r-R)<5,en,0); pn=-en*slope; pg=dp-pn; pg=np.where(np.abs(r-R)<5,pg,0)
kn=sg0*(face(kapcell(p0+pn))-face(k0)); kg=sg0*(face(kapcell(p0+pg))-face(k0)); wt=abs(dA[j]); ef=face(en)*h; sig=.0728
zz=np.abs(r-R)<1.5; print("  rms of the change of psi, in h, |d|<1.5h: normal-constant %.2e, rest %.2e"%tuple(np.sqrt((v[zz]**2).mean())/abs(s0) for v in (pn,pg)))
for nm,v in (("all of psi",kr),("displacement, constant along the normal",kn),("rest: change of psi off the interface",kg)):
    v=v-(wt*v).sum()/wt.sum(); print(f"  {nm:42s} rms k' {np.sqrt((wt*v*v).sum()/wt.sum()):.2e} restoring h^2 {(wt*v*ef).sum()/(wt*ef*ef).sum()*h*h:+.3f} corr with displacement {(wt*v*ef).sum()/np.sqrt((wt*v*v).sum()*(wt*ef*ef).sum()):+.2f} power {(sig*v*dA[j]*ph[j]).sum():+.2e} W")
