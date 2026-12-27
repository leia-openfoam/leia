# STATUS 11.49 item 116: which link of U -> Uext -> psi -> kappa -> force feeds the growth (offline, linear stage).
# (A) DERIVED: d psi/dt = -Uext.grad(psi0); check it. (B) split the displacement eta(n) by spherical harmonics l <= L (wavelength 2 pi R/L) and take the
# power of the curvature response of each part; exact response of a smooth part: k' = (l-1)(l+2) eta/R^2.
# PREDICTION: (A) correlation > 0.95, ratio 0.9 to 1.1. (B) the exact response of the smooth part takes energy out (power < 0) and the part with wavelengths below 4 h puts it in.
import sys; ARGS=list(sys.argv)
src=open(__import__("os").environ["RD"]+"/split.py").read().split("dp=p1-p0;")[0]; exec(src)
G=float(ARGS[2])
ta,tb=T[-2],T[-1]; pa=internal(f"{c}/{ta}/psi"); D=float(tb)-float(ta); Ue=vec(f"{c}/{tb}/Uext"); Uo=vec(f"{c}/{tb}/UextOld"); U=vec(f"{c}/{tb}/U")
print("== chain",c.split("/")[0],ta,tb,"G",G,"s0*r/R slope sign",np.sign(s0))
vpsi=-(p1-pa)/(slope/h)*G/(1-np.exp(-G*D)); vn=(Ue*n).sum(1); bn=np.abs(r-R)<5
sam=np.zeros(nc); ii=np.where(bn)[0]; sam[ii]=(interp(U,n[ii]*R)*n[ii]).sum(1)
print("(A) normal speed from the change of psi, from Uext, from a linear interpolation of U at the closest point; rms m/s")
for lo in (-4,-3,-2,-1,0,1,2,3):
    q=(r-R>=lo)&(r-R<lo+1); m=lambda v:np.sqrt((v[q]**2).mean()); cc=lambda a,b:np.corrcoef(a[q],b[q])[0,1]
    print(f"  shell {lo:+d}: psi {m(vpsi):.2e} Uext {m(vn):.2e} linear {m(sam):.2e} | corr psi-Uext {cc(vpsi,vn):+.3f} slope {(vpsi[q]@vn[q])/(vn[q]@vn[q]):+.3f} | corr Uext-linear {cc(vn,sam):+.3f}")
def Ylm(P,L):   # real spherical harmonics, normalised Legendre recursion
    x,y,zz=P.T; ct=zz; st=np.sqrt(np.maximum(1-ct**2,1e-30)); ph_=np.arctan2(y,x); A={}; A[0,0]=np.full(len(P),np.sqrt(1/(4*np.pi)))
    for m in range(1,L+1): A[m,m]=np.sqrt((2*m+1)/(2*m))*st*A[m-1,m-1]
    for m in range(0,L): A[m+1,m]=np.sqrt(2*m+3)*ct*A[m,m]
    for m in range(0,L+1):
        for l in range(m+2,L+1): A[l,m]=np.sqrt((4*l*l-1)/(l*l-m*m))*(ct*A[l-1,m]-np.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1))*A[l-2,m])
    C=[];ls=[]
    for l in range(L+1):
        C.append(A[l,0]); ls.append(l)
        for m in range(1,l+1): C+= [np.sqrt(2)*A[l,m]*np.cos(m*ph_),np.sqrt(2)*A[l,m]*np.sin(m*ph_)]; ls+=[l,l]
    return np.stack(C,1),np.array(ls)
bb=np.where(np.abs(r-R)<4.5)[0]; fitc=np.where(np.abs(r-R)<2.5)[0]; wt=abs(dA[j]); sig=.0728; f0=face(k0); xm=(X[ow[j]]+X[nb[j]])/2; nf=xm/np.linalg.norm(xm,axis=1)[:,None]
def pw(v): v=v-(wt*v).sum()/wt.sum(); return (sig*v*dA[j]*ph[j]).sum(),np.sqrt((wt*v*v).sum()/wt.sum())
def Kh(eta): d=np.zeros(nc); d[bb]=-eta[bb]*slope[bb]/h; return sg0*(face(kapcell(p0+d))-f0)     # eta in m
def show(nm,v): a,b=pw(v); print(f"    {nm:58s} power {a:+.2e} W  rms k' {b:.2e} 1/m")
LM=36; Yb,ls=Ylm(n[bb],LM); pos=np.searchsorted(bb,fitc); Yf,_=Ylm(nf,LM)
dpt=p1-p0
print("(B) power into the flow of the curvature response"); show("solver curvature error",sk*kf[j]-2000); show("replica, saved change of psi",Kh(-dpt/(slope/h)))
for nm,e in (("saved change of psi",-dpt/(slope/h)),("Uext/G",vn/G),("linear interpolation of U /G",sam/G)):
    print("  displacement from",nm,"rms %.2e h"%(np.sqrt((e[fitc]**2).mean())/h)); show("all",Kh(e))
    for L in (10,16,21,28,36):
        use=ls<=L; cf=np.linalg.lstsq(Yb[pos][:,use],e[fitc],rcond=None)[0]; es=np.zeros(nc); es[bb]=Yb[:,use]@cf; l=ls[use]; R_=R*h
        kx=Yf[:,use]@(cf*(l-1)*(l+2))/R_**2; ks=Kh(es); er=np.where(np.abs(r-R)<4.5,e-es,0)
        rs=np.sqrt((er[fitc]**2).mean())/np.sqrt((e[fitc]**2).mean()); print(f"   l <= {L} (wavelength {2*np.pi*R/L:.1f} h), rest {rs:.2f} of the rms")
        show("smooth part, exact curvature",kx); show("smooth part, error of our curvature",ks-kx); show("rest, our curvature",Kh(er))
