import sys
src=open(__import__("os").environ["RD"]+"/recon.py").read().split("for a,b_ in")[0]; exec(src)
N=80; I=np.rint(X+N/2-.5).astype(int); G3=np.zeros((N,N,N),dtype=int); G3[I[:,0],I[:,1],I[:,2]]=np.arange(nc)
def interp(F,P):
    g=P+N/2-.5; l=np.floor(g).astype(int); w=g-l; o=0
    for a in (0,1):
        for b in (0,1):
            for d in (0,1):
                W=(w[:,0] if a else 1-w[:,0])*(w[:,1] if b else 1-w[:,1])*(w[:,2] if d else 1-w[:,2]); v=F[G3[l[:,0]+a,l[:,1]+b,l[:,2]+d]]; o=o+(W[:,None]*v if v.ndim>1 else W*v)
    return o
z=np.where(abs(r-R)<.87)[0]; nz=n[z]; P=nz*R
pairs=[(T[-3],T[-2]),(T[-2],T[-1])] if len(T)>3 else [(T[0],T[-1])]
for a,b_ in pairs:
    ph=internal(f"{c}/{b_}/phi"); u=recon(ph); U=vec(f"{c}/{b_}/U"); p0=internal(f"{c}/{T[1] if len(T)>3 else T[0]}/psi"); p1=internal(f"{c}/{b_}/psi")
    q=(abs(r-R)<.6)&(abs(r-R)>.3); s=np.median((p1/(r-R))[q])/h; eta=-(p1-p0)[z]/s   # outward displacement, m
    M=np.stack([np.ones(len(z)),*nz.T],1); fit=lambda v:v-M@np.linalg.lstsq(M,v,rcond=None)[0]; eta=fit(eta)
    print("t",b_,"cells",len(z),"rms displacement %.2e h (modes 0, 1 removed)"%(np.sqrt((eta**2).mean())/h))
    if len(T)>3:
        pa=internal(f"{c}/{a}/psi"); mv=fit(-(p1-pa)[z]/s)/(float(b_)-float(a)); print("  measured mean speed over the interval, rms %.2e, projected rate %.0f 1/s"%(np.sqrt((mv**2).mean()),(mv@eta)/(eta@eta)))
    for nm,V in (("recon(phi)",u),("U",U)):
        A=fit((interp(V,P)*nz).sum(1)); B=fit(interp((V*n).sum(1),P)); ut=np.linalg.norm(interp(V,P)-A[:,None]*nz,axis=1)
        for k,v in (("vector, then normal part ",A),("normal speed of the cells",B)):
            print(f"  {nm:10s} {k}: rms {np.sqrt((v**2).mean()):.2e} projected rate {(v@eta)/(eta@eta):+7.0f} 1/s corr with displacement {np.corrcoef(v,eta)[0,1]:+.2f}")
        print(f"  {nm:10s} A - B rms {np.sqrt(((A-B)**2).mean()):.2e}, tangential rms {np.sqrt((ut**2).mean()):.2e}")
