// the departure points as a field: N STEPS K RULE ROT [LIMIT]. d = (departure point at the time of the base - cell centre)/h, moved each step with the present fit;
// psi = the present fit of the base at the departure point. The base is renewed after K steps (K > 0), or, with K = 0,
// when |d(neighbour) - d(cell)| >= RULE (in cells) for one of the 26 neighbours of a cell at the interface,
// or (LIMIT > 0) when |d| >= LIMIT cells for a cell at the interface: the bounded version, STATUS 11.49 item 169.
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
static D exact(D t,D*x){int m=max(1,(int)ceil(t/.03));for(int k=0;k<m;++k)rk(t-k*t/m,-t/m,x);return psi0(x);}
static D cut(D q,D a,D b,D c){D m[3]={fabs(a)+1e-14,fabs(b)+1e-14,fabs(c)+1e-14};D L=m[0]+m[1]+m[2],e=L/2-q;if(e<=0)return 0;if(e>=L)return 1;for(D&v:m)v=max(v,1e-6*L);L=m[0]+m[1]+m[2];e=min(e,L);D s=0;for(int k=0;k<8;++k){D g=e;int n=0;for(int j=0;j<3;++j)if(k>>j&1){g-=m[j];++n;}if(g>0)s+=(n%2?-1:1)*g*g*g;}return min(1.,max(0.,s/(6*m[0]*m[1]*m[2])));}
int main(int c,char**v){int N=atoi(v[1]),ns=atoi(v[2]),K=atoi(v[3]);const D rule=atof(v[4]);ROT=atoi(v[5]);const D limit=c>6?atof(v[6]):0;D reach=0;const int ten=0,exb=1;D h=1./N;size_t M=N*N*N;auto id=[&](int i,int j,int k){i=min(max(i,0),N-1);j=min(max(j,0),N-1);k=min(max(k,0),N-1);return (size_t)(k*N+j)*N+i;};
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
  D V0=4./3*pi*R*R*R;printf("%s N %d steps %d K %d rule %g limit %g rot %d wall %s: shape/V0 %.3f volume/V0 %.3f (exact field %.3f)\n",tag,N,ns,K,rule,limit,ROT,exb?"exact":"clamped",e*h*h*h/V0,V*h*h*h/V0,Ve*h*h*h/V0);fflush(stdout);};
 D dt=T/ns;vector<D>d(3*M,0.),e(3*M);vector<D>base=p;int nb=0,renewals=0;D far=0;vector<int>len;
 auto fit=[&](const vector<D>&f,int st,int o,const int*c,const D*b){size_t J=id(c[0],c[1],c[2]);D f0=f[st*J+o],r=f0;for(int m=0;m<26;++m){D g=0;for(int a=0;a<9;++a)g+=b[a]*A[a][9+m];r+=g*(f[st*id(c[0]+O[m][0],c[1]+O[m][1],c[2]+O[m][2])+o]-f0);}return r;};
 auto place=[&](const D*y,int*c,D*b){D z[3];for(int l=0;l<3;++l){c[l]=min(max((int)floor(y[l]/h),1),N-2);z[l]=y[l]/h-c[l]-.5;}B(z,b);};
 for(int n=1;n<=ns;++n){D t=n*dt,tb=nb*dt;
  #pragma omp parallel for schedule(dynamic) reduction(max:far)
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};size_t I=id(i,j,k);bool bd=!i||!j||!k||i==N-1||j==N-1||k==N-1;
   D y[3]={x[0],x[1],x[2]};int c[3];D b[9],X[3];rk(t,-dt,y);bool out=y[0]<0||y[1]<0||y[2]<0||y[0]>1||y[1]>1||y[2]>1;
   if(bd||out){for(int l=0;l<3;++l)X[l]=x[l];for(int q=n;q>nb;--q)rk(q*dt,-dt,X);}   // at the walls: the exact path, as the inflow gives it
   else{place(y,c,b);for(int l=0;l<3;++l)X[l]=y[l]+h*fit(d,3,l,c,b);}
   D f2=0;for(int l=0;l<3;++l){e[3*I+l]=(X[l]-x[l])/h;f2+=pow(e[3*I+l],2);}far=max(far,f2);
   if(X[0]<0||X[1]<0||X[2]<0||X[0]>1||X[1]>1||X[2]>1)q[I]=exact(tb,X);else{place(X,c,b);q[I]=fit(base,1,0,c,b);}}
  d.swap(e);p.swap(q);bool renew=K>0?(n-nb)==K:false;
  if(!K){D g=0,gp=0;
   #pragma omp parallel for reduction(max:g,gp)
   for(int k=1;k<N-1;++k)for(int j=1;j<N-1;++j)for(int i=1;i<N-1;++i){size_t I=id(i,j,k);bool s=false;D m2=0;for(int m=0;m<26;++m){size_t Q=id(i+O[m][0],j+O[m][1],k+O[m][2]);s|=p[I]*p[Q]<=0;D r=0;for(int l=0;l<3;++l)r+=pow(d[3*Q+l]-d[3*I+l],2);m2=max(m2,r);}if(s){g=max(g,m2);D r=0;for(int l=0;l<3;++l)r+=pow(d[3*I+l],2);gp=max(gp,r);}}
   renew=(rule>0&&sqrt(g)>=rule)||(limit>0&&sqrt(gp)>=limit);reach=max(reach,sqrt(gp));}
  if(2*n==ns)rep(t,"T/2");
  if(renew){len.push_back(n-nb);nb=n;++renewals;
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i)if(!i||!j||!k||i==N-1||j==N-1||k==N-1){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};p[id(i,j,k)]=exact(t,x);}
   base=p;fill(d.begin(),d.end(),0.);}}
 rep(T,"T  ");sort(len.begin(),len.end());printf("   renewals %d, steps between them %d to %d, median %d, largest path %.1f cells, at the interface %.1f cells\n",renewals,len.size()?len[0]:0,len.size()?len.back():0,len.size()?len[len.size()/2]:0,sqrt(far),reach);}
