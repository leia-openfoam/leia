import re,sys,gzip,numpy as np
f,N=sys.argv[1],int(sys.argv[2]); s=(gzip.open(f) if f.endswith("gz") else open(f,"rb")).read(); i=s.index(b"internalField"); m=re.match(rb"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(",s[i:]); n=int(m.group(1)); j=i+m.end()
v=np.frombuffer(s[j:j+8*n],float) if re.search(rb"format\s+binary",s[:1200]) else np.array(s[j:s.index(b")",j)].split(),float)
A=v.reshape(N,N,N); x=(np.arange(N)+.5)/N; Z,Y,X=np.meshgrid(x,x,x,indexing="ij"); r2=(X-.35)**2+(Y-.35)**2+(Z-.35)**2; e=(r2-.0225)/.3; d=A-e; V0=4/3*np.pi*.15**3*N**3
bad=(A<0)&(e>0); miss=(A>=0)&(e<0); wall=np.minimum(np.minimum(np.minimum(X,1-X),np.minimum(Y,1-Y)),np.minimum(Z,1-Z))*N
print(f.split("/")[-1],"false/V0 %.4f missing/V0 %.4f | false >2 cells outside %.4f, within 4 cells of a wall %.4f"%(bad.sum()/V0,miss.sum()/V0,(bad&(np.sqrt(r2)>.15+2/N)).sum()/V0,(bad&(wall<4)).sum()/V0))
near=abs(e)<2/N; print("  mean |psi error| near the interface %.3f h; by distance to the axis:"%(abs(d[near]).mean()*N))
rho=np.hypot(X-.5,Y-.5)
for a,b in ((0,.2),(.2,.3),(.3,.4),(.4,.5),(.5,.6),(.6,.71)): q=(rho>=a)&(rho<b); print("   %.1f-%.1f: mean |error| %.3f h, max %.2f h"%(a,b,abs(d[q]).mean()*N,abs(d[q]).max()*N))
if bad.any(): print("  false cells: distance to the axis %.3f to %.3f, z %.3f to %.3f"%(rho[bad].min(),rho[bad].max(),Z[bad].min(),Z[bad].max()))
