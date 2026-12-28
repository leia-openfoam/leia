# growth factor of one step psi_new(c) = P_n(x_c - d - x_n) with the anchored 26-point quadratic fit of cell n; displacement d = Co * direction (cells)
import itertools, numpy as np
O=np.array([o for o in itertools.product((-1,0,1),repeat=3) if any(o)]); W=1./(O**2).sum(1)
B=lambda p: np.array([p[0],p[1],p[2],p[0]**2/2,p[1]**2/2,p[2]**2/2,p[0]*p[1],p[0]*p[2],p[1]*p[2]])
A=np.array([B(o.astype(float)) for o in O]); P=np.linalg.solve(A.T@(W[:,None]*A),A.T*W)
k=np.linspace(-np.pi,np.pi,25); K=np.array(list(itertools.product(k,k,k)))
E=np.exp(1j*K@O.T)-1
def G(n,d,anch):   # polynomial of the cell at offset n, at the foot -d. anch: value of the own cell kept, only the derivatives of P_n
    f=lambda q: np.exp(1j*K@n)*(1+E@(B(q)@P)); q=-d-n
    return f(q) if not anch else 1+f(q)-f(-n.astype(float))
rng=np.random.default_rng(1); D=rng.normal(size=(40,3)); D/=np.linalg.norm(D,axis=1)[:,None]; D=np.vstack([D,np.eye(3),-np.eye(3)])
for co in (.02,.1,.3):
    for anch in (0,1):
        r={}
        for name,sel in (("own",lambda n,d:not n.any()),("upstream",lambda n,d:(n@d)<-1e-12),("downstream",lambda n,d:(n@d)>1e-12)):
            m=0
            for u in D:
                for n in [np.zeros(3,int)]+[o for o in O if (o**2).sum()==1]:
                    if sel(n,u): m=max(m,np.abs(G(n,co*u,anch)).max())
            r[name]=m
        print("Co %.2f %s"%(co,"anchored at the own value" if anch else "value of P_n            "),"  ".join("%s %.4f"%x for x in r.items()))
