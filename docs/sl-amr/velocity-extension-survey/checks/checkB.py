# Candidate B: exact gradient lines near the interface, marched points beyond.
# psi = sum (x_i/a_i)^2 - 1, gradient line x_i(t) = x_i0 exp(2 t/a_i^2): exact points. h = 1.
import numpy as np, itertools, sys
def study(axes,N,box,quad=True,snap=True,near=4*3**.5,shift=(.31,.17,.43)):
    dim=len(axes); a=np.array(axes,float); hbox=box; h=2*hbox/N
    g=-hbox+(np.arange(N)+.5)*h; X=np.stack(np.meshgrid(*[g]*dim,indexing='ij'),-1).reshape(-1,dim)
    X=X+np.array(shift[:dim])*h; n=len(X); k=2/a**2
    psi=lambda x:(x**2/a**2).sum(-1)-1
    # exact point: solve psi(x exp(k t))=0 by bisection in t
    lo=np.full(n,-40.*a.max()**2); hi=-lo; 
    f=lambda t:((X*np.exp(np.clip(k*t[:,None],-300,300)))**2/a**2).sum(1)-1
    for _ in range(200):
        m=.5*(lo+hi); s=f(m)<0; lo=np.where(s,m,lo); hi=np.where(s,hi,m)
    T=.5*(lo+hi); P=X*np.exp(k*T[:,None]); Ps=psi(X)
    ns=60; u=np.linspace(0,1,ns); xs=X[:,None,:]*np.exp(k*(u[None,:]*T[:,None])[...,None])
    L=np.linalg.norm(np.diff(xs,axis=1),axis=2).sum(1)/h
    st=N**np.arange(dim)[::-1]; off=np.array(list(itertools.product((-1,0,1),repeat=dim)))
    I=np.stack(np.unravel_index(np.arange(n),(N,)*dim),1); inn=((I>0)&(I<N-1)).all(1)
    known=L<=near; far=~known; p=np.where(known[:,None],P,np.nan)
    # donor position: first point on the exact line whose whole stencil is nearer
    y=X.copy(); cell=np.arange(n); todo=far.copy(); steps=np.zeros(n)
    s=np.zeros(n)
    def stencil(c): return c[:,None]+(off@st)[None,:]
    while todo.any():
        c=np.where(todo)[0]; sp=np.linalg.norm(k*y[c],axis=1)      # |dx/dt|=|k y|
        dt=np.sign(T[c])*.5*h/sp; s[c]+=dt; y[c]=X[c]*np.exp(k*s[c][:,None]); steps[c]+=1
        i=np.floor((y[c]-X[0])/h+.5).astype(int); ok=((i>0)&(i<N-1)).all(1); i=np.clip(i,1,N-2)
        cc=(i*st).sum(1); sc=stencil(cc)
        good=ok&(abs(Ps[sc])<abs(Ps[c])[:,None]).all(1)&(Ps[sc]*Ps[c][:,None]>0).all(1)
        end=abs(s[c])>=abs(T[c])                                   # reached the interface itself
        cell[c[good]]=cc[good]; hit=c[end&~good]; p[hit]=P[hit]; known[hit]=True; far[hit]=False
        todo[c[good|end]]=False
    # rounds in the causal order
    B2=[(d,d2) for d in range(dim) for d2 in range(d,dim)]
    def basis(z): return np.concatenate([np.ones(z.shape[:-1]+(1,)),z]+([np.stack([z[...,i]*z[...,j] for i,j in B2],-1)] if quad else []),-1)
    A=basis(off.astype(float)); pinv=np.linalg.pinv(A)
    rounds=0; guard=0
    todo=np.where(far&~known)[0]
    while len(todo):
        sc=stencil(cell[todo]); rdy=known[sc].all(1); c=todo[rdy]
        if len(c)==0: print('stall',len(todo)); break
        rounds+=1; z=(y[c]-X[cell[c]])/h; w=basis(z)@pinv; pp=np.einsum('ij,ijk->ik',w,p[sc[rdy]])
        d=np.linalg.norm(p[sc[rdy]]-p[cell[c]][:,None,:],axis=2).max(1)/h
        bad=d>2*dim**.5                                              # neighbour points diverge: follow the line
        if snap:
            for _ in range(6): gr=k*pp; pp=pp-(psi(pp)/(gr**2).sum(1))[:,None]*gr
        pp[bad]=P[c][bad]; guard+=bad.sum(); steps[c[bad]]=np.maximum(steps[c[bad]],L[c[bad]]/.6)
        p[c]=pp; known[c]=True; todo=todo[~rdy]
    e=np.linalg.norm(p-P,axis=1)/h; m=far
    return dict(h=h,near=(~far).sum(),far=m.sum(),guard=guard,L2=np.sqrt(np.mean(e[m]**2)),L1=e[m].mean(),q99=np.quantile(e[m],.99),rounds=rounds,steps=steps[m].mean(),Lm=L[m].mean())
for name,axes,box,Ns in (("ellipse 2:1",(1,.5),2.,(40,80,160,320)),("ellipsoid 1.3:1:0.8",(1.3,1,.8),2.5,(33,49,73))):
    for quad,snap in ((0,0),(0,1),(1,0),(1,1)):
        print(name,'quadratic' if quad else 'linear','snap' if snap else 'no snap'); old=None
        for N in Ns:
            r=study(axes,N,box,quad,snap); o='' if old is None else f" order of e*h {np.log(old['L2']*old['h']/(r['L2']*r['h']))/np.log(old['h']/r['h']):.2f}"
            print(f"  b/h={min(axes)/r['h']:.1f} near {r['near']} far {r['far']} guard {r['guard']} | error in cells L2 {r['L2']:.2e} L1 {r['L1']:.2e}{o} | rounds {r['rounds']}, half-cell steps {r['steps']:.1f} against line {r['Lm']:.1f} cells"); old=r
