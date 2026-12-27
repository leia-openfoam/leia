# item 116: signs and power per wavelength in the own mode of each setup (last recorded steps). power = work rate of the curvature response of the step speed v/G
import sys; ARGS=list(sys.argv)
src=open(__import__("os").environ["RD"]+"/split.py").read().split("b_=T[-1]; tr=")[0]; exec(src)
p0=internal(f"{c}/{T[1]}/psi"); q=(abs(r-R)<.6)&(abs(r-R)>.3); s0=np.median((p0/(r-R))[q]); slope=s0*r/R/h; k0=kapcell(p0)
sy=open(__import__("os").environ["RD"]+"/chain.py").read(); exec(sy[sy.index("def Ylm"):sy.index("bb=np.where(")])
LM=30; bb=np.abs(r-R)<4.5; bi=np.where(bb)[0]; z=abs(r-R)<2.5; Yb,ls=Ylm(n[bi],LM); inn=z[bi]; Q=np.linalg.pinv(Yb[inn]); bands=[(2,3),(4,6),(7,10),(11,13),(14,16),(17,20),(21,30)]
print("bands l:",bands,"shortest wavelength",[round(2*np.pi*R/b[1],1) for b in bands])
for sp in ARGS[2:]:
    d,G=sp.split(":"); G=float(G); t=sorted((x for x in os.listdir(d) if re.fullmatch(r"0\.0\d+",x)),key=float); g=lambda k,nme,v=True:(vec if v else internal)(f"{d}/{t[k]}/{nme}")
    k=len(t)-1; vs=-(g(k,"psi",False)-g(k-6,"psi",False))/slope/(float(t[k])-float(t[k-6])); al=g(k,"alpha.water",False); ph=g(k,"phi",False); kf=g(k,"kappaStableFootFace",False)
    dA=al[nb]-al[ow]; j=np.where(dA!=0)[0]; wt=abs(dA[j]); face=lambda v:(v[ow[j]]+v[nb[j]])/2; sg0=np.sign(face(k0).mean()); f0=face(k0); xm=(X[ow[j]]+X[nb[j]])/2; Yf,_=Ylm(xm/np.linalg.norm(xm,axis=1)[:,None],LM)
    def P(eta): v=sg0*(face(kapcell(p0-np.where(bb,eta,0)*slope))-f0); v=v-(wt*v).sum()/wt.sum(); return (.0728*v*dA[j]*ph[j]).sum()
    W=-Yf.T@(ph[j]*dA[j])/(R*h)**2; v=Q@vs[bi][inn]; tot=P(vs/G); print(f"{d}: steps {len(t)-1}, power of the step speed {tot:+.2e} W"); co=0; rest=vs.copy()
    for lo,hi in [(0,1)]+bands:
        i=(ls>=lo)&(ls<=hi); e=np.zeros(nc); e[bi]=Yb[:,i]@v[i]; rest=rest-e; print(f"   l {lo:2d}-{hi:2d} >= {2*np.pi*R/hi:5.1f} h: corr with the flux {(W[i]@v[i])/np.sqrt((W[i]@W[i])*(v[i]@v[i])):+.2f}, share of the power {P(e/G)/tot:+.2f}")
    print(f"   rest (below 2.8 h): share of the power {P(np.where(bb,rest,0)/G)/tot:+.2f}")
