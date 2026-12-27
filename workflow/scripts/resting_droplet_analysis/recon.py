import sys
src=open(__import__("os").environ["RD"]+"/cells.py").read().split('T=sorted(')[0]; exec(src)
T=sorted((t for t in os.listdir(c) if re.fullmatch(r"[0-9.]+",t)),key=float); R=13.3333
r=np.linalg.norm(X,axis=1); n=X/r[:,None]; ni=nb.size
Sf=np.cross(pts[f[:,2]]-pts[f[:,0]],pts[f[:,3]]-pts[f[:,1]])/2; ax=np.abs(Sf).argmax(1); sg=np.sign(Sf[np.arange(len(ax)),ax])
def recon(ph):   # internal faces only; walls are far away
    u=np.zeros((nc,3)); v=ph/h**2*sg[:ni]/2; np.add.at(u,(ow,ax[:ni]),v); np.add.at(u,(nb,ax[:ni]),v); return u
for a,b_ in ((T[-3],T[-2]),(T[-2],T[-1])):
    U=vec(f"{c}/{b_}/U"); ph=internal(f"{c}/{b_}/phi"); u=recon(ph); al=internal(f"{c}/{b_}/alpha.water"); Ue=vec(f"{c}/{b_}/Uext")
    p0=internal(f"{c}/{a}/psi"); p1=internal(f"{c}/{b_}/psi"); z=(abs(r-R)<.6)&(abs(r-R)>.3); sl=np.median(np.abs(p1[z]/(r-R)[z]))/h
    uf=(U[ow]+U[nb])/2; uf=uf[np.arange(ni),ax[:ni]]*sg[:ni]*h*h
    dt=float(b_)-float(a); G=172; vn=-(p1-p0)/sl*np.sign((p1[z]*(r-R)[z]).mean())*G/(1-np.exp(-G*dt)) # normal speed at b_ from the growing psi
    print("t",b_)
    for lo in np.arange(-2,2.5,.5):
        q=(r-R>=lo)&(r-R<lo+.5); m=lambda w:np.sqrt((w[q]**2).mean())
        print(f"  shell {lo:+.1f} rms: U {m(np.linalg.norm(U,axis=1)):.2e} recon(phi) {m(np.linalg.norm(u,axis=1)):.2e} | normal: U {m((U*n).sum(1)):.2e} recon {m((u*n).sum(1)):.2e} Uext {m((Ue*n).sum(1)):.2e} from psi {m(vn):.2e}")
    o=np.argsort(-np.linalg.norm(U,axis=1))[:6]
    for i in o: print("  cell",X[i].round(1),f"alpha {al[i]:.4f} U {U[i]} recon {u[i]} Un {U[i]@n[i]:+.2e} rn {u[i]@n[i]:+.2e} psi speed {vn[i]:+.2e}")
    j=np.where(on:=(al[ow]!=al[nb]))[0]; print("  force faces rms: phi/h2 %.2e  mean of U.S %.2e  difference %.2e"%tuple(np.sqrt((w[j]**2).mean())/h**2 for w in (ph,uf,ph-uf)))
