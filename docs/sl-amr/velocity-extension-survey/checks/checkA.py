# Candidate A: moving least squares at every target (present) against polynomials
# stored at the support points and blended (Shepard weights). Sphere, h = 1.
import numpy as np, sys
from scipy.spatial import cKDTree
rng=np.random.default_rng(1)
def frame(n):
    k=np.argmin(abs(n)); t=np.zeros(3); t[k]=1; t-=t@n*n; t/=np.linalg.norm(t); return t,np.cross(n,t)
def fit(p,X,Nn,w0,tree,rho=3.):
    j=np.array(tree.query_ball_point(p,rho)); q=((X[j]-p)**2).sum(1)/rho**2
    om=w0[j]*(1-q)**2; n=((1-q)**2)@(w0[j,None]*Nn[j]); n/=np.linalg.norm(n)
    t1,t2=frame(n); y=(X[j]-p)/rho; s=y@t1; t=y@t2
    B=np.stack([np.ones_like(s),s,t,s*s,s*t,t*t],1)
    M=B.T@(om[:,None]*B); C=np.linalg.solve(M,(om[:,None]*B).T)   # 6 x near
    return j,C,t1,t2
def run(R,ntar=1500):
    c=np.array([.31,.17,.43]); m=int(R)+4
    g=np.arange(-m,m)+.5; P=np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
    d=np.linalg.norm(P-c,axis=1)-R
    # support cells: cells near the surface, weight falls to 0 at 1.5 h (as |N_c|)
    sel=abs(d)<1.5; P=P[sel]; d=d[sel]; X=c+(P-c)*(R/(R+d))[:,None]; Nn=(X-c)/R
    w0=np.maximum(1-abs(d)/1.5,1e-3); tree=cKDTree(X)
    f=lambda x:(lambda u:u[:,0]*u[:,1]+u[:,2]**3-.4*u[:,0]+np.sin(3*u[:,1]*u[:,2]))((x-c)/R)
    v=f(X); z=rng.standard_normal(len(X)); A=[fit(p,X,Nn,w0,tree) for p in X]
    near=np.mean([len(a[0]) for a in A])
    def coef(val): return np.array([a[1]@val[a[0]] for a in A])
    cv,cz=coef(v),coef(z); T1=np.array([a[2] for a in A]); T2=np.array([a[3] for a in A])
    tar=rng.standard_normal((ntar,3)); tar=c+R*tar/np.linalg.norm(tar,axis=1)[:,None]
    def ev(p,j,cf):
        y=(p-X[j])/3.; s=(y*T1[j]).sum(1); t=(y*T2[j]).sum(1)
        return (np.stack([np.ones_like(s),s,t,s*s,s*t,t*t],1)*cf[j]).sum(1)
    out={}
    def mls(val): return np.array([ (lambda a:a[1][0]@val[a[0]])(fit(p,X,Nn,w0,tree)) for p in tar])
    ex=f(tar); mv,mz=mls(v),mls(z)
    print(f"R/h={R}: support {len(X)}, points in the fit {near:.0f}, covering radius {tree.query(tar)[0].max():.2f} h")
    r=lambda a:np.sqrt(np.mean(a**2))
    print(f"  present MLS   : error {r(mv-ex):.3e}  noise gain {r(mz):.3f}")
    for name,rb,sing in (("nearest",0,0),("Shepard sqrt3 h",3**.5,0),("Renka sqrt3 h",3**.5,1),("Renka 1.0 h*",1.,1)):
        bv,bz,nb=[],[],[]
        for p in tar:
            if rb==0: j=np.array([tree.query(p)[1]]); w=np.ones(1)
            else:
                j=np.array(tree.query_ball_point(p,rb))
                if len(j)==0: j=np.array([tree.query(p)[1]])
                dd=np.linalg.norm(X[j]-p,axis=1); w=((1-dd/rb)/np.maximum(dd,1e-12))**2 if sing else (1-dd**2/rb**2)**2
                if len(j)==1: w=np.ones(1)
            w=w/w.sum(); bv.append(w@ev(p,j,cv)); bz.append(w@ev(p,j,cz)); nb.append(len(j))
        bv,bz=np.array(bv),np.array(bz)
        print(f"  {name:16s}: error {r(bv-ex):.3e}  to MLS {r(bv-mv):.3e}  noise gain {r(bz):.3f}  noise to MLS {r(bz-mz):.3f}  polynomials {np.mean(nb):.1f}")
for R in (6.67,10,13.33,20,26.7): run(R)
