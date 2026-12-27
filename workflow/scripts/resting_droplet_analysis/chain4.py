# item 116: sign of the update velocity against the flux, per wavelength, step by step. argv: case with the reference psi, record dirs...
import sys; ARGS=list(sys.argv)
src=open(__import__("os").environ["RD"]+"/split.py").read().split("b_=T[-1]; tr=")[0]; exec(src)
p0=internal(f"{c}/{T[1]}/psi"); q=(abs(r-R)<.6)&(abs(r-R)>.3); s0=np.median((p0/(r-R))[q]); slope=s0*r/R/h
sy=open(__import__("os").environ["RD"]+"/chain.py").read(); exec(sy[sy.index("def Ylm"):sy.index("bb=np.where(")])
LM=20; z=np.where(abs(r-R)<2.5)[0]; Yb,ls=Ylm(n[z],LM); Q=np.linalg.pinv(Yb); bands=[(2,3),(4,6),(7,10),(11,13),(14,16),(17,20)]
print("bands l:",bands,"wavelength of the upper end",[round(2*np.pi*R/b[1],1) for b in bands])
for rd in ARGS[2:]:
  for a in ("fluxBalance","cellPoint"):
    d=f"{rd}/{a}"; t=sorted((x for x in os.listdir(d) if re.fullmatch(r"0\.0\d+",x)),key=float); print(rd,a)
    pp=None
    for k in (1,2,3,5,7,10):
        g=lambda nme,v=True:(vec if v else internal)(f"{d}/{t[k]}/{nme}")
        al=g("alpha.water",False); ph=g("phi",False); dA=al[nb]-al[ow]; j=np.where(dA!=0)[0]; xm=(X[ow[j]]+X[nb[j]])/2; Yf,_=Ylm(xm/np.linalg.norm(xm,axis=1)[:,None],LM); W=-Yf.T@(ph[j]*dA[j])/(R*h)**2
        o=[]
        for nme in ("slRecUold1","slRecUnew2"):
            v=Q@(g(nme)*n).sum(1)[z]; o.append(" ".join(f"{(W[i]@v[i])/np.sqrt((W[i]@W[i])*(v[i]@v[i])):+.2f}" for lo,hi in bands for i in [(ls>=lo)&(ls<=hi)])); amp=" ".join(f"{np.sqrt((v[i]@v[i])/(W[i]@W[i])):.2f}" for lo,hi in bands for i in [(ls>=lo)&(ls<=hi)])
        U=g("U"); F=(interp(U,n[z]*R)*n[z]).sum(1); v=Q@F; u=" ".join(f"{(W[i]@v[i])/np.sqrt((W[i]@W[i])*(v[i]@v[i])):+.2f}" for lo,hi in bands for i in [(ls>=lo)&(ls<=hi)])
        print(f"  step {k:2d} old slot {o[0]} | second pass {o[1]} | size against the flux {amp} | trilinear of U {u}")
