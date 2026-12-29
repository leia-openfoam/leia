// rigid shift of the frozen exact field at T/2, volume fraction of the reference from sub-cells of 1/256 or finer, of the level set from the quadratic fit in each cell.
// N OUT TENSOR(0|1) OBLIQUE(0|1): OUT = -: only the transport error; else writes OUT/ref_<position in 1e-3>.bin (doubles, x fastest) and prints the errors of the level set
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
int main(int c,char**v){int N=atoi(v[1]),ten=atoi(v[3]);ROT=0;int dir=atoi(v[4]);D h=1./N;size_t M=N*N*N;auto id=[&](int i,int j,int k){i=min(max(i,0),N-1);j=min(max(j,0),N-1);k=min(max(k,0),N-1);return (size_t)(k*N+j)*N+i;};
 vector<D>p(M),q(M);
 #pragma omp parallel for
 for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};p[id(i,j,k)]=exact(1.5,x);}
 // LSQ: closed form of the normal equations, weights 1/d^2, solved numerically once
 int O[26][3],m=0;for(int k=-1;k<2;++k)for(int j=-1;j<2;++j)for(int i=-1;i<2;++i)if(i||j||k){O[m][0]=i;O[m][1]=j;O[m][2]=k;++m;}
 auto B=[](const D*z,D*b){b[0]=z[0];b[1]=z[1];b[2]=z[2];b[3]=z[0]*z[0];b[4]=z[1]*z[1];b[5]=z[2]*z[2];b[6]=z[0]*z[1];b[7]=z[1]*z[2];b[8]=z[0]*z[2];};
 D A[9][35]={};for(m=0;m<26;++m){D z[3]={(D)O[m][0],(D)O[m][1],(D)O[m][2]},b[9];B(z,b);D w=1/(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);for(int a=0;a<9;++a){for(int e=0;e<9;++e)A[a][e]+=w*b[a]*b[e];A[a][9+m]=w*b[a];}}
 for(int a=0;a<9;++a){D f=A[a][a];for(int e=0;e<35;++e)A[a][e]/=f;for(int r=0;r<9;++r)if(r!=a){D g=A[r][a];for(int e=0;e<35;++e)A[r][e]-=g*A[a][e];}}

 D n0[3]={0,0,1};if(dir){n0[0]=-1/sqrt(3.);n0[1]=-1/sqrt(3.);n0[2]=1/sqrt(3.);}
 auto fx=[&](D s,D*x){for(int l=0;l<3;++l)x[l]-=s*n0[l];return exact(1.5,x);};
 D V0=4./3*pi*R*R*R;
 // one fine grid of the spacing 1/256 or finer over the box of the sheet, central differences (one-sided ones lose 3 % of the volume)
 auto reference=[&](D s){vector<D>a(M);const int m=max(4,256/N),n=N*m;const D hs=1./n,lo[3]={.19,.18,.18},hi[3]={.89,.78,.78};long b[3],w[3];
  for(int l=0;l<3;++l){b[l]=(long)floor((lo[l]+s*n0[l])*n);w[l]=(long)ceil((hi[l]+s*n0[l])*n)-b[l];}
  vector<D>f(w[0]*w[1]*w[2]);auto F=[&](long i,long j,long k)->D&{return f[(k*w[1]+j)*w[0]+i];};bool edge=false;
  #pragma omp parallel for schedule(dynamic) reduction(||:edge)
  for(long k=0;k<w[2];++k)for(long j=0;j<w[1];++j)for(long i=0;i<w[0];++i){D x[3]={(b[0]+i+.5)*hs,(b[1]+j+.5)*hs,(b[2]+k+.5)*hs};D v=F(i,j,k)=fx(s,x);if(v<0&&(!i||!j||!k||i==w[0]-1||j==w[1]-1||k==w[2]-1))edge=true;}
  if(edge){puts("the sheet leaves the box");exit(1);}
  for(long k=1;k<w[2]-1;++k)for(long j=1;j<w[1]-1;++j)for(long i=1;i<w[0]-1;++i){D t=cut(F(i,j,k),(F(i+1,j,k)-F(i-1,j,k))/2,(F(i,j+1,k)-F(i,j-1,k))/2,(F(i,j,k+1)-F(i,j,k-1))/2);
   if(t>0)a[id((b[0]+i)/m,(b[1]+j)/m,(b[2]+k)/m)]+=t/(m*m*m);}
  char nm[400];snprintf(nm,400,"%s/ref_%03d.bin",v[2],(int)lround(s*1000));FILE*o=fopen(nm,"wb");fwrite(a.data(),8,M,o);fclose(o);return a;};
 auto rep=[&](D s,const char*tag){vector<D>ex;
  D e=0,V=0,Ve=0,fa=0,mi=0;const int m=4;
  auto al=[&](vector<D>&f,int i,int j,int k){D q=f[id(i,j,k)];if(!i||!j||!k||i==N-1||j==N-1||k==N-1)return (D)(q<0);  // volume fraction from the quadratic fit of the cell, 4^3 sub-cells
   D g[9]={},big=0;for(int o=0;o<26;++o){D w=f[id(i+O[o][0],j+O[o][1],k+O[o][2])]-q;big=max(big,fabs(w));for(int c=0;c<9;++c)g[c]+=A[c][9+o]*w;}if(fabs(q)>3*big)return (D)(q<0);D t=0;
   for(int r=0;r<m;++r)for(int e=0;e<m;++e)for(int d=0;d<m;++d){D z[3]={(d+.5)/m-.5,(e+.5)/m-.5,(r+.5)/m-.5},b[9];B(z,b);D v=q;for(int c=0;c<9;++c)v+=g[c]*b[c];
    t+=cut(v,(g[0]+2*g[3]*z[0]+g[6]*z[1]+g[8]*z[2])/m,(g[1]+2*g[4]*z[1]+g[6]*z[0]+g[7]*z[2])/m,(g[2]+2*g[5]*z[2]+g[7]*z[1]+g[8]*z[0])/m);}return t/(m*m*m);};
  {vector<D>y(M);  // against the volume fraction that the fit gives with the exact psi
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};y[id(i,j,k)]=fx(s,x);}
   D o=0,fo=0;for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D d=al(p,i,j,k)-al(y,i,j,k);o+=fabs(d);fo+=max(d,0.);}
   printf("transportOnly%s %s N %d %s position %.3f shape %.4f false %.4f missing %.4f\n",ten?"27":"",dir?"oblique":"alongz",N,tag,s,o*h*h*h/V0,fo*h*h*h/V0,(o-fo)*h*h*h/V0);fflush(stdout);if(v[2][0]=='-')return;ex=reference(s);}
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D a=al(p,i,j,k),b=ex[id(i,j,k)];e+=fabs(a-b);fa+=max(a-b,0.);mi+=max(b-a,0.);V+=a;Ve+=b;}
  D c=h*h*h/V0;printf("levelset%s %s N %d %s position %.3f shape %.4f false %.4f missing %.4f volume %.4f exactVolume %.4f\n",ten?"27":"",dir?"oblique":"alongz",N,tag,s,e*c,fa*c,mi*c,V*c,Ve*c);fflush(stdout);};
 D ds=.1*h;if(dir)ds=.1*h*sqrt(3.);  // Courant number 0.1 for each direction
 const D L=.2;int nq=(int)ceil(L/4/ds);ds=L/4/nq;
 auto step=[&](D s,D sg){
  #pragma omp parallel for schedule(static)
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};size_t I=id(i,j,k);bool bd=!i||!j||!k||i==N-1||j==N-1||k==N-1;
   if(bd){q[I]=fx(s,x);continue;}
   D z[3];for(int l=0;l<3;++l)z[l]=-sg*ds*n0[l]/h;D r=0;
   if(ten){D L[3][3];for(int l=0;l<3;++l){L[l][0]=z[l]*(z[l]-1)/2;L[l][1]=1-z[l]*z[l];L[l][2]=z[l]*(z[l]+1)/2;}for(int a=0;a<3;++a)for(int b=0;b<3;++b)for(int e=0;e<3;++e)r+=L[0][a]*L[1][b]*L[2][e]*p[id(i+a-1,j+b-1,k+e-1)];}
   else{D b[9];B(z,b);r=p[I];for(int m=0;m<26;++m){D g=0;for(int a=0;a<9;++a)g+=b[a]*A[a][9+m];r+=g*(p[id(i+O[m][0],j+O[m][1],k+O[m][2])]-p[I]);}}
   q[I]=r;}
  p.swap(q);};
 rep(0,"start");
 D s=0;for(int Q=1;Q<=4;++Q){for(int n=0;n<nq;++n){s+=ds;step(s,1);}if(Q!=3)rep(s,"out");}
 for(int n=0;n<4*nq;++n){s-=ds;step(s,-1);}rep(max(s,0.),"back");}
