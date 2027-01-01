# Exact leading errors (divided by h^2) of the flux form for a variable velocity, 3D polynomials with rational arithmetic, all velocity components > 0 near the origin.
# Part 1, values at the cell centres, velocity at the face centres: error = sum_a (q-1/12) v_a psi_aaa + q v_a,a psi_aa + v_a,aa psi_a / 8.
# Part 2, mode e3 (cell means, mean face velocity, covariance on the face), solenoidal velocity: the error divided by h^2 goes to zero, divided by h^3 to a constant.
from fractions import Fraction as F
import random
random.seed(3); O=(F(0),)*3
def poly(deg): return {(i,j,k):F(random.randint(-5,5)) for i in range(deg+1) for j in range(deg+1-i) for k in range(deg+1-i-j)}
def ev(p,x): return sum(c*x[0]**m[0]*x[1]**m[1]*x[2]**m[2] for m,c in p.items())
def d(p,a):
    r={}
    for m,c in p.items():
        if m[a]: n=list(m); n[a]-=1; r[tuple(n)]=r.get(tuple(n),0)+c*m[a]
    return r
def add(p,q,s=1):
    r=dict(p)
    for m,c in q.items(): r[m]=r.get(m,0)+s*c
    return r
def mul(p,q):
    r={}
    for m,c in p.items():
        for n,e in q.items(): k=tuple(a+b for a,b in zip(m,n)); r[k]=r.get(k,0)+c*e
    return r
def mean(p,x,h,fixed=None): # mean over the cube with centre x; over the face with normal 'fixed' through x
    def I(n,c,a): return c**n if a==fixed else ((c+h/2)**(n+1)-(c-h/2)**(n+1))/((n+1)*h)
    return sum(c*I(m[0],x[0],0)*I(m[1],x[1],1)*I(m[2],x[2],2) for m,c in p.items())
def P(x,a,s): y=list(x); y[a]+=s; return tuple(y)
psi=poly(4); v=[{**poly(3),(0,0,0):F(20)} for _ in range(3)]
def err1(q,h):
    def face(a,x): u=ev(psi,P(x,a,h)); c=ev(psi,x); w=ev(psi,P(x,a,-h)); return c+F(1,4)*(u-w)+q*(u-2*c+w)
    s=sum((ev(v[a],P(O,a,h/2))*(face(a,O)-ev(psi,O))-ev(v[a],P(O,a,-h/2))*(face(a,P(O,a,-h))-ev(psi,O)))/h for a in range(3))
    return (s-sum(ev(v[a],O)*ev(d(psi,a),O) for a in range(3)))/h**2
for q in (F(0),F(1,12),F(1,8)):
    pred=sum((q-F(1,12))*ev(v[a],O)*ev(d(d(d(psi,a),a),a),O)+q*ev(d(v[a],a),O)*ev(d(d(psi,a),a),O)+F(1,8)*ev(d(d(v[a],a),a),O)*ev(d(psi,a),O) for a in range(3))
    m=float(err1(q,F(1,100000))); print('q =',q,'derived',round(float(pred),4),'measured',round(m,4)); assert abs(m-float(pred))<1e-2
A=[poly(4) for _ in range(3)]; w=[{**add(d(A[(a+2)%3],(a+1)%3),d(A[(a+1)%3],(a+2)%3),-1),(0,0,0):F(20)} for a in range(3)]; assert not any(add(add(d(w[0],0),d(w[1],1)),d(w[2],2)).values())
def err2(h,cov=1,mf=1):
    M=lambda x: mean(psi,x,h)
    def flux(a,x): # through the face x + h/2 e_a, upstream cell x
        y=P(x,a,h/2); u=lambda z: mean(w[a],z,h,a) if mf else ev(w[a],z); c,p,n=M(x),M(P(x,a,h)),M(P(x,a,-h)); r=u(y)*(c+(p-n)/4+(p-2*c+n)/12)
        for b in range(3):
            if b!=a: r+=cov*F(1,12)*(u(P(y,b,h))-u(P(y,b,-h)))/2*((M(P(x,b,h))-M(P(x,b,-h)))/2+((M(P(P(x,a,h),b,h))-M(P(P(x,a,h),b,-h)))-(M(P(P(x,a,-h),b,h))-M(P(P(x,a,-h),b,-h))))/8)
        return r
    ex=mean(add(add(mul(w[0],d(psi,0)),mul(w[1],d(psi,1))),mul(w[2],d(psi,2))),O,h)
    return (sum(flux(a,O)-flux(a,P(O,a,-h)) for a in range(3))/h-ex)
for n in (10,100,1000): h=F(1,n); print('e3, h = 1/%d: error/h^2'%n,round(float(err2(h)/h**2),5),' error/h^3',round(float(err2(h)/h**3),3),' without covariance: error/h^2',round(float(err2(h,0)/h**2),4))
assert abs(err2(F(1,1000))*1000**2)<.5<abs(err2(F(1,1000),0)*1000**2)
print('PASS')
