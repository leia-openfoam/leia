import sys,os,re,numpy as np
sys.argv=["x",sys.argv[1]]
src=open(__import__("os").environ["RD"]+"/../curvature_growth_pattern.py").read().split("a = argparse")[0]; exec(src)
c=sys.argv[1]; P=c+"/constant/polyMesh/"
pts=listfile(P+"points",True); nb=listfile(P+"neighbour"); owA=listfile(P+"owner"); ow=owA[:nb.size]
b=body(P+"faces"); b=b[b.index(b"}")+1:]; m=re.search(rb"\n(\d+)\s*\n\(",b)
f=np.array(re.findall(rb"4\((\d+) (\d+) (\d+) (\d+)\)",b[m.end():]),dtype=int); xf=pts[f].mean(1); h=7.5e-5; cen=pts.mean(0)
nc=owA.max()+1; X=np.zeros((nc,3)); k=np.zeros(nc); np.add.at(X,owA,xf); np.add.at(k,owA,1); np.add.at(X,nb,xf[:nb.size]); np.add.at(k,nb,1); X=(X/k[:,None]-cen)/h
def vec(p):
    b=body(p); i=b.index(b"internalField"); j=b.index(b"(",i); e=b.index(b"\n)",j); return np.array(b[j+1:e].replace(b"(",b" ").replace(b")",b" ").split(),dtype=float).reshape(-1,3)
T=sorted((t for t in os.listdir(c) if re.fullmatch(r"[0-9.]+",t)),key=float); t1=T[-1]; t0=T[-2]; tr=T[1]
R=13.3333; r=np.linalg.norm(X,axis=1); sgn=lambda q:np.sort(np.abs(q))[::-1]
al=internal(f"{c}/{t1}/alpha.water"); kf=internal(f"{c}/{t1}/kappaStableFootFace"); U=vec(f"{c}/{t1}/U"); psi=internal(f"{c}/{t1}/psi"); ps0=internal(f"{c}/{tr}/psi")
s=np.sign(kf[al[ow]!=al[nb]].mean()); xfi=(xf[:nb.size]-cen)/h
on=al[ow]!=al[nb]; e=np.where(on,kf-2000*s,0); w=np.abs(al[ow]-al[nb]); F=e*w
g=np.gradient if 0 else None
dpsi=psi-ps0; gm=2*R/ (r*0+R) # scale below by the slope at the interface
sl=np.median(np.abs(ps0[(abs(r-R)<1)&(abs(r-R)>.5)]/(r-R)[(abs(r-R)<1)&(abs(r-R)>.5)])); q=dpsi/sl
rows=lambda name,v,idx,x: print(name,"\n"+"\n".join(f"   {v[i]:+.3e} at {np.round(x[i],1)} dist {np.linalg.norm(x[i])-R:+.2f}" for i in idx))
print("t",t1,"ref psi",tr)
o=np.argsort(-abs(F))[:10]; print("force-weighted e*dAlpha; L2 share of the largest 5 % of force faces:",round((np.sort(F[on]**2)[::-1][:on.sum()//20].sum()/(F**2).sum()),2)); print("\n".join(f"   F {F[i]:+.2e} e {e[i]:+.2e} dAlpha {w[i]:.3f} face {np.round(xfi[i],1)} dist {np.linalg.norm(xfi[i])-R:+.2f}" for i in o))
um=np.linalg.norm(U,axis=1); o=np.argsort(-um)[:8]; print("largest |U|"); print("\n".join(f"   {um[i]:.2e} U {np.round(U[i]/um[i],2)} cell {X[i].round(1)} dist {r[i]-R:+.2f} alpha {al[i]:.5f}" for i in o))
nb3=abs(r-R)<3; q=np.where(nb3,q-q[nb3].mean(),0); o=np.argsort(-abs(q))[:10]; print("largest psi change in cells, |dist|<3h (mean removed)"); print("\n".join(f"   {q[i]:+.2e} cell {X[i].round(1)} dist {r[i]-R:+.2f} alpha {al[i]:.5f}" for i in o))
for lo in np.arange(-3,3,.5):
    z=(r-R>=lo)&(r-R<lo+.5); print(f"   shell {lo:+.1f}: rms psi change {np.sqrt((q[z]**2).mean()):.2e} rms U {np.sqrt((um[z]**2).mean()):.2e}")
for site in ((6.5,10.5,6.5),(6.5,11.5,6.5),(7.5,10.5,5.5)):
    i=np.where((np.abs(np.sort(np.abs(X),1)-np.sort(site))<.01).all(1))[0]; print("class",site,"n",len(i),"dist %+.2f"%(r[i[0]]-R),"alpha %.5f"%al[i[0]],"psi change",np.array2string(q[i],precision=1))
