# sphere R/h=13.3, volume fractions by 8^3 sub-sampling; N_c as in tangentialInterfaceFit::support; x = projection on the sphere
import numpy as np
R=13.33; c=np.array([.13,.27,.41]); n=34; s=(np.arange(8)+.5)/8-.5
i=np.arange(n)-n//2+.5; X,Y,Z=np.meshgrid(i,i,i,indexing="ij")
a=np.zeros((n,)*3)
for u in s:
  for v in s:
    for w in s: a+=((X+u-c[0])**2+(Y+v-c[1])**2+(Z+w-c[2])**2<R*R)/512.
N=np.zeros((n,n,n,3))
for d in range(3):
  D=.5*np.diff(a,axis=d); lo=[slice(None)]*3; hi=[slice(None)]*3; lo[d]=slice(0,-1); hi[d]=slice(1,None)
  N[tuple(lo)+(d,)]+=D; N[tuple(hi)+(d,)]+=D
m=np.linalg.norm(N,axis=-1); P=np.stack([X,Y,Z],-1)-c; k=m>1e-9
Nk=N[k]; Pk=P[k]; mk=m[k]; e=Pk/np.linalg.norm(Pk,axis=1)[:,None]; x=R*e
cos=-(Nk*e).sum(1)/mk
print("data points",len(mk),"cos(N,-n)<0.5:",(cos<.5).sum(),"<0:",(cos<0).sum(),"largest |N| among cos<0.5:",mk[cos<.5].max() if (cos<.5).any() else 0)
q=((x[:,None]-x[None])**2).sum(-1)/9
j0=np.argmin(q,1); near=q<1
for name,N0 in (("closest point",Nk[j0]),("weighted mean",((near*(1-q)**2)[:,:,None]*Nk[None]).sum(1)),("level-set normal",-e)):
  out=near&((Nk[None]*N0[:,None]).sum(-1)<=0)
  w=(near*(1-q)**2*mk[None]); print("%-17s left out %6d of %d pairs, largest share of the weight at one target %.2e"%(name,out.sum(),near.sum(),(w*out).sum(1).__truediv__(w.sum(1)).max()))
