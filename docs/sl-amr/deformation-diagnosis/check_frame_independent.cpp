// g++ -Ofast -march=native -fopenmp check_frame_independent.cpp -o own; ./own N steps TENSOR(0|1) ROTATION(0|1) EXACT_WALLS(0|1)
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
int main(int c,char**v){int N=atoi(v[1]),ns=atoi(v[2]),ten=atoi(v[3]);ROT=atoi(v[4]);int exb=atoi(v[5]);D h=1./N;size_t M=N*N*N;auto id=[&](int i,int j,int k){i=min(max(i,0),N-1);j=min(max(j,0),N-1);k=min(max(k,0),N-1);return (size_t)(k*N+j)*N+i;};
 { // does the liquid leave the box?
  D rm=0;long out=0,tot=0;for(int a=0;a<40;++a)for(int b=0;b<40;++b)for(int e=0;e<40;++e){D x[3]={.2+.3*(a+.5)/40,.2+.3*(b+.5)/40,.2+.3*(e+.5)/40};if(psi0(x)>0)continue;++tot;bool o=false;for(int n=0;n<150;++n){rk(n*T/300,T/300,x);D r=hypot(x[0]-.5,x[1]-.5);rm=max(rm,r);for(int l=0;l<3;++l)o|=x[l]<0||x[l]>1;}out+=o;}
  if(N==32)printf("rot %d: largest distance from the axis %.3f; share of the liquid that leaves the box at some time %.4f\n",ROT,rm,(D)out/tot);}
 vector<D>p(M),q(M);
 #pragma omp parallel for
 for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};p[id(i,j,k)]=psi0(x);}
 // LSQ: closed form of the normal equations, weights 1/d^2, solved numerically once
 int O[26][3],m=0;for(int k=-1;k<2;++k)for(int j=-1;j<2;++j)for(int i=-1;i<2;++i)if(i||j||k){O[m][0]=i;O[m][1]=j;O[m][2]=k;++m;}
 auto B=[](const D*z,D*b){b[0]=z[0];b[1]=z[1];b[2]=z[2];b[3]=z[0]*z[0];b[4]=z[1]*z[1];b[5]=z[2]*z[2];b[6]=z[0]*z[1];b[7]=z[1]*z[2];b[8]=z[0]*z[2];};
 D A[9][35]={};for(m=0;m<26;++m){D z[3]={(D)O[m][0],(D)O[m][1],(D)O[m][2]},b[9];B(z,b);D w=1/(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);for(int a=0;a<9;++a){for(int e=0;e<9;++e)A[a][e]+=w*b[a]*b[e];A[a][9+m]=w*b[a];}}
 for(int a=0;a<9;++a){D f=A[a][a];for(int e=0;e<35;++e)A[a][e]/=f;for(int r=0;r<9;++r)if(r!=a){D g=A[r][a];for(int e=0;e<35;++e)A[r][e]-=g*A[a][e];}}
 auto rep=[&](D t,const char*tag){vector<D>ex(M);
  #pragma omp parallel for schedule(dynamic)
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};ex[id(i,j,k)]=t>2.999?psi0(x):exact(t,x);}
  D e=0,V=0,Ve=0;auto al=[&](vector<D>&f,int i,int j,int k){D q=f[id(i,j,k)],n[6]={f[id(i-1,j,k)],f[id(i+1,j,k)],f[id(i,j-1,k)],f[id(i,j+1,k)],f[id(i,j,k-1)],f[id(i,j,k+1)]};bool b=0;D s=q;for(D w:n){b|=w*q<=0;s+=w;}return b?cut(s/7,(n[1]-n[0])/2,(n[3]-n[2])/2,(n[5]-n[4])/2):(D)(q<0);};
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D a=al(p,i,j,k),b=al(ex,i,j,k);e+=fabs(a-b);V+=a;Ve+=b;}
  D V0=4./3*pi*R*R*R;printf("%s N %d steps %d %s rot %d wall %s: shape/V0 %.3f volume/V0 %.3f (exact field %.3f)\n",tag,N,ns,ten?"tensor":"lsq",ROT,exb?"exact":"clamped",e*h*h*h/V0,V*h*h*h/V0,Ve*h*h*h/V0);fflush(stdout);};
 D dt=T/ns;for(int n=1;n<=ns;++n){D t=n*dt;
  #pragma omp parallel for schedule(dynamic)
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};size_t I=id(i,j,k);bool bd=!i||!j||!k||i==N-1||j==N-1||k==N-1;
   if(bd&&exb){q[I]=exact(t,x);continue;}
   D y[3]={x[0],x[1],x[2]};rk(t,-dt,y);D z[3];for(int l=0;l<3;++l)z[l]=(y[l]-x[l])/h;D r=0;
   if(ten){D L[3][3];for(int l=0;l<3;++l){L[l][0]=z[l]*(z[l]-1)/2;L[l][1]=1-z[l]*z[l];L[l][2]=z[l]*(z[l]+1)/2;}for(int a=0;a<3;++a)for(int b=0;b<3;++b)for(int e=0;e<3;++e)r+=L[0][a]*L[1][b]*L[2][e]*p[id(i+a-1,j+b-1,k+e-1)];}
   else{D b[9];B(z,b);r=p[I];for(int m=0;m<26;++m){D g=0;for(int a=0;a<9;++a)g+=b[a]*A[a][9+m];r+=g*(p[id(i+O[m][0],j+O[m][1],k+O[m][2])]-p[I]);}}
   q[I]=r;}
  p.swap(q);if(2*n==ns)rep(t,"T/2");}
 rep(T,"T  ");}
