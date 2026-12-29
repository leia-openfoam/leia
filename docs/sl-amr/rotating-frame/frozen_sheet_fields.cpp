// exact fields of the frozen sheet: N OUT PAD [only the gradient]. OUT/psi_<s>.bin (cell centres with PAD cells around the box, x fastest), OUT/surface.bin (x n thickness of surface points)
// independent check of the rotated-frame test: velocity in the laboratory frame U = Omega x r + cos(pi t/T) R u(R^T x),
// departure point RK4 in time with substeps, quadratic LSQ fit by QR-free normal equations, boundary layer exact or clamped
#include <cstdio>
#include <cmath>
#include <vector>
#include <cstdlib>
#include <algorithm>
using namespace std; typedef double D; const D pi=M_PI,T=3,R=.15; 
static void u0(const D*x,D*u){D a=x[0],b=x[1],c=x[2];u[0]=2*pow(sin(pi*a),2)*sin(2*pi*b)*sin(2*pi*c);u[1]=-sin(2*pi*a)*pow(sin(pi*b),2)*sin(2*pi*c);u[2]=-sin(2*pi*a)*sin(2*pi*b)*pow(sin(pi*c),2);}
static int ROT=1;
static void U(D t,const D*x,D*u){D th=ROT*2*pi*t/T,om=ROT*2*pi/T,c=cos(th),s=sin(th),X=x[0]-.5,Y=x[1]-.5;D y[3]={c*X+s*Y+.5,-s*X+c*Y+.5,x[2]},w[3];u0(y,w);D q=cos(pi*t/T);
 u[0]=q*(c*w[0]-s*w[1])-om*Y;u[1]=q*(s*w[0]+c*w[1])+om*X;u[2]=q*w[2];}
static void rk(D t,D dt,D*x){D a[3],b[3],c[3],d[3],y[3];U(t,x,a);for(int i=0;i<3;++i)y[i]=x[i]+.5*dt*a[i];U(t+.5*dt,y,b);for(int i=0;i<3;++i)y[i]=x[i]+.5*dt*b[i];U(t+.5*dt,y,c);for(int i=0;i<3;++i)y[i]=x[i]+dt*c[i];U(t+dt,y,d);for(int i=0;i<3;++i)x[i]+=dt/6*(a[i]+2*b[i]+2*c[i]+d[i]);}
static D psi0(const D*x){D r=0;for(int i=0;i<3;++i)r+=pow(x[i]-.35,2);return (r-R*R)/(2*R);}
static D exact(D t,D*x){int m=max(1,(int)ceil(t/.02));for(int k=0;k<m;++k)rk(t-k*t/m,-t/m,x);return psi0(x);}
static D cut(D q,D a,D b,D c){D m[3]={fabs(a)+1e-14,fabs(b)+1e-14,fabs(c)+1e-14};D L=m[0]+m[1]+m[2],e=L/2-q;if(e<=0)return 0;if(e>=L)return 1;for(D&v:m)v=max(v,1e-6*L);L=m[0]+m[1]+m[2];e=min(e,L);D s=0;for(int k=0;k<8;++k){D g=e;int n=0;for(int j=0;j<3;++j)if(k>>j&1){g-=m[j];++n;}if(g>0)s+=(n%2?-1:1)*g*g*g;}return min(1.,max(0.,s/(6*m[0]*m[1]*m[2])));}

int main(int c,char**v){int N=atoi(v[1]),P=atoi(v[3]),L=N+2*P;ROT=0;D h=1./N,q3=1/sqrt(3.),n0[3]={-q3,-q3,q3};
 if(c<=4)for(D s:{0.,.05,.1,.2}){vector<D>p((size_t)L*L*L);
  #pragma omp parallel for schedule(dynamic)
  for(int k=0;k<L;++k)for(int j=0;j<L;++j)for(int i=0;i<L;++i){D x[3]={(i-P+.5)*h-s*n0[0],(j-P+.5)*h-s*n0[1],(k-P+.5)*h-s*n0[2]};p[((size_t)k*L+j)*L+i]=exact(1.5,x);}
  char nm[400];snprintf(nm,400,"%s/psi_%03d.bin",v[2],(int)lround(1000*s));FILE*o=fopen(nm,"wb");fwrite(p.data(),8,p.size(),o);fclose(o);}
 {vector<D>g((size_t)3*L*L*L);   // gradient of psi at the start (h times), OUT/grad_000.bin
  #pragma omp parallel for schedule(dynamic)
  for(int k=0;k<L;++k)for(int j=0;j<L;++j)for(int i=0;i<L;++i)for(int l=0;l<3;++l){D a[3]={(i-P+.5)*h,(j-P+.5)*h,(k-P+.5)*h},b[3]={a[0],a[1],a[2]};a[l]+=1e-5;b[l]-=1e-5;g[l*(size_t)L*L*L+((size_t)k*L+j)*L+i]=h*(exact(1.5,a)-exact(1.5,b))/2e-5;}
  char nm[400];snprintf(nm,400,"%s/grad_000.bin",v[2]);FILE*o=fopen(nm,"wb");fwrite(g.data(),8,g.size(),o);fclose(o);if(c>4)return 0;}
 // surface points: zero crossings on the lines of a grid of 1/160, then the thickness along the inner normal
 const int n=160;D lo=.17,hi=.9;int m=(int)((hi-lo)*n);vector<D>f((size_t)m*m*m);auto F=[&](int i,int j,int k)->D&{return f[((size_t)k*m+j)*m+i];};
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<m;++k)for(int j=0;j<m;++j)for(int i=0;i<m;++i){D x[3]={lo+(D)i/n,lo+(D)j/n,lo+(D)k/n};F(i,j,k)=exact(1.5,x);}
 vector<D>pt;for(int k=0;k<m-1;++k)for(int j=0;j<m-1;++j)for(int i=0;i<m-1;++i)for(int l=0;l<3;++l){D a=F(i,j,k),b=F(i+(l==0),j+(l==1),k+(l==2));if(a*b<0){D x[3]={lo+(D)i/n,lo+(D)j/n,lo+(D)k/n};x[l]+=a/(a-b)/n;pt.insert(pt.end(),x,x+3);}}
 size_t M=pt.size()/3;vector<D>o(7*M);
 #pragma omp parallel for schedule(dynamic,64)
 for(size_t t=0;t<M;++t){D x[3]={pt[3*t],pt[3*t+1],pt[3*t+2]},g[3];
  for(int it=0;it<3;++it){D gg=0;for(int l=0;l<3;++l){D a[3]={x[0],x[1],x[2]},b[3]={x[0],x[1],x[2]};a[l]+=1e-5;b[l]-=1e-5;g[l]=(exact(1.5,a)-exact(1.5,b))/2e-5;gg+=g[l]*g[l];}D y[3]={x[0],x[1],x[2]},e=exact(1.5,y);for(int l=0;l<3;++l)x[l]-=e*g[l]/gg;if(it==2)for(int l=0;l<3;++l)g[l]/=sqrt(gg);}
  D th=.4,ds=.0005;for(D r=ds;r<.4;r+=r<.02?ds:.002){D y[3]={x[0]-r*g[0],x[1]-r*g[1],x[2]-r*g[2]};if(exact(1.5,y)>0){th=r;break;}}
  for(int l=0;l<3;++l){o[7*t+l]=x[l];o[7*t+3+l]=g[l];}o[7*t+6]=th;}
 char nm[400];snprintf(nm,400,"%s/surface.bin",v[2]);FILE*u=fopen(nm,"wb");fwrite(o.data(),8,o.size(),u);fclose(u);printf("N %d surface points %zu\n",N,M);}
