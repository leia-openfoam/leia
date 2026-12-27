# item 116: the same chain with the RECORDED update velocity (record_update_steps.sbatch). argv: case with the reference psi, record dir, growth rate
import sys; ARGS=list(sys.argv); G=float(ARGS[3])
src=open(__import__("os").environ["RD"]+"/split.py").read().split("b_=T[-1]; tr=")[0]; exec(src)
ref=c; ref_t=T[1]; Tf=T[-2:]; p0=internal(f"{ref}/{ref_t}/psi"); pg0,pg1=(internal(f"{ref}/{t}/psi") for t in Tf); kf_=internal(f"{ref}/{Tf[1]}/kappaStableFootFace")
q=(abs(r-R)<.6)&(abs(r-R)>.3); s0=np.median((p0/(r-R))[q]); slope=s0*r/R/h   # psi per m
rec={}
for a in ("fluxBalance","cellPoint"):
    d=f"{ARGS[2]}/{a}"; t=sorted((x for x in os.listdir(d) if re.fullmatch(r"0\.0\d+",x)),key=float); rec[a]=(d,t)
d,t=rec["fluxBalance"]; print("steps",t[0],"...",t[-1],len(t)); fld=lambda a,k,nme,v=True:(vec if v else internal)(f"{rec[a][0]}/{rec[a][1][k]}/{nme}")
sh=[(-3,-2),(-2,-1),(-1,0),(0,1),(1,2),(2,3)]
print("(A) level-set change of ONE step against the recorded velocity (second pass: mean of new and old slot), normal speed in m/s")
for a in rec:
  for k in (7,):
    pa=fld(a,k-1,"psi",False); pb=fld(a,k,"psi",False); dt=float(rec[a][1][k])-float(rec[a][1][k-1]); vp=-(pb-pa)/slope/dt; tr=.5*(fld(a,k,"slRecUnew2")+fld(a,k,"slRecUold1")); vt=(tr*n).sum(1)
    print(f"  {a} step {k}: "+" | ".join(f"{lo}..{hi}: {np.sqrt((vp[z]**2).mean()):.2e} {np.sqrt((vt[z]**2).mean()):.2e} corr {np.corrcoef(vp[z],vt[z])[0,1]:+.4f} slope {(vp[z]@vt[z])/(vt[z]@vt[z]):+.3f}" for lo,hi in sh for z in [(r-R>=lo)&(r-R<hi)]))
# the linear mode: step speed against the growing displacement
a="fluxBalance"; k=len(t)-1; pa=fld(a,k-4,"psi",False); pb=fld(a,k,"psi",False); vs=-(pb-pa)/slope/(float(t[k])-float(t[k-4])); em=-(pb-p0)/slope; z=abs(r-R)<2.5
print("(M) growing displacement rms %.2e h; speed of the last 4 steps rms %.2e; projected rate %.0f 1/s, corr %+.3f; from the 5 ms pair of the source run %.0f 1/s"%(np.sqrt((em[z]**2).mean())/h,np.sqrt((vs[z]**2).mean()),(vs[z]@em[z])/(em[z]@em[z]),np.corrcoef(vs[z],em[z])[0,1],np.log(np.linalg.norm((pg1-p0)[z])/np.linalg.norm((pg0-p0)[z]))/(float(Tf[1])-float(Tf[0]))))
al=fld(a,k,"alpha.water",False); ph=fld(a,k,"phi",False); kf=fld(a,k,"kappaStableFootFace",False); U=fld(a,k,"U"); dA=al[nb]-al[ow]; j=np.where(dA!=0)[0]
sk=np.sign(kf[j].mean()); k0=kapcell(p0); face=lambda v:(v[ow[j]]+v[nb[j]])/2; sg0=np.sign(face(k0).mean()); f0=face(k0); wt=abs(dA[j]); sig=.0728; bb=np.abs(r-R)<4.5
def Kh(eta): return sg0*(face(kapcell(p0-np.where(bb,eta,0)*slope))-f0)
def show(nm,v): v=v-(wt*v).sum()/wt.sum(); print(f"    {nm:66s} power {(sig*v*dA[j]*ph[j]).sum():+.2e} W  rms k' {np.sqrt((wt*v*v).sum()/wt.sum()):.2e} 1/m")
print("(B) power into the flow"); show("solver curvature error",sk*kf[j]-2000); show("replica: accumulated displacement x G",Kh(em)); show("replica: speed of the last 4 steps / G",Kh(vs/G))
# parts of the sampled velocity: the FIRST recorded step of both arms starts from the same U
uf=fld("fluxBalance",1,"slRecUold1"); uc=fld("cellPoint",1,"slRecUold1"); ii=np.where(bb)[0]; P=n[ii]*R
def conv(F,kind):
    g=P+N/2-.5; l=np.floor(g).astype(int); s=g-l; W=dict(linear=np.stack([0*s,1-s,s,0*s]),cubic=np.stack([-.5*s+s**2-.5*s**3,1-2.5*s**2+1.5*s**3,.5*s+2*s**2-1.5*s**3,-.5*s**2+.5*s**3]))[kind]; o=0
    for a_ in range(4):
        for b_ in range(4):
            for d_ in range(4): o=o+(W[a_][:,0]*W[b_][:,1]*W[d_][:,2])[:,None]*F[G3[l[:,0]+a_-1,l[:,1]+b_-1,l[:,2]+d_-1]]
    v=np.zeros(nc); v[ii]=(o*n[ii]).sum(1); return v
U0=vec(f"{ref}/{Tf[1]}/U"); vf=(uf*n).sum(1); vc=(uc*n).sum(1); L_=conv(U0,"linear"); C_=conv(U0,"cubic"); rm=lambda v:np.sqrt((v[z]**2).mean())
print("(C) parts of the sampled normal speed at 50 ms, rms: fluxBalance %.2e = cellPoint %.2e + correction %.2e; trilinear %.2e tricubic %.2e; speed from psi %.2e"%(rm(vf),rm(vc),rm(vf-vc),rm(L_),rm(C_),rm(vs)))
print("    corr with the speed of psi: fluxBalance %+.3f cellPoint %+.3f correction %+.3f trilinear %+.3f tricubic %+.3f"%tuple(np.corrcoef(v[z],vs[z])[0,1] for v in (vf,vc,vf-vc,L_,C_)))
for nm,v in (("fluxBalance (used)",vf),("  its cellPoint part",vc),("  its flux-balance correction",vf-vc),("trilinear",L_),("tricubic",C_),("cellPoint - tricubic",vc-C_),("fluxBalance - tricubic",vf-C_)): show(nm+" / G",Kh(v/G))
# (D) by wavelength: the displacement that the solver makes, split by spherical harmonics; exact response k'=(l-1)(l+2) eta/R^2 against ours
sy=open(__import__("os").environ["RD"]+"/chain.py").read(); exec(sy[sy.index("def Ylm"):sy.index("bb=np.where(")])
LM=30; bi=np.where(bb)[0]; Yb,ls=Ylm(n[bi],LM); xm=(X[ow[j]]+X[nb[j]])/2; Yf,_=Ylm(xm/np.linalg.norm(xm,axis=1)[:,None],LM); inn=z[bi]; e=vs/G; prev=None
print("(D) speed of the last 4 steps / G split by wavelength")
for L in (6,10,16,21,30):
    use=ls<=L; cf=np.linalg.lstsq(Yb[inn][:,use],e[bi][inn],rcond=None)[0]; es=np.zeros(nc); es[bi]=Yb[:,use]@cf; l=ls[use]; kx=Yf[:,use]@(cf*(l-1)*(l+2))/(R*h)**2; ks=Kh(es); er=np.where(bb,e-es,0)
    print(f"  l <= {L}, wavelength above {2*np.pi*R/L:.1f} h, rest {rm(er)/rm(e):.3f} of the rms"); show("smooth part, exact curvature",kx); show("smooth part, our curvature",ks); show("rest, our curvature",Kh(er))

