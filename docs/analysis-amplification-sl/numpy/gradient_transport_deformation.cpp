// Transport of psi AND grad(psi) in the reversed 3D deformation flow (STATUS.md 11.49 item 152, pre-registered 2026-12-29).
//   g++ -O3 -march=native -fopenmp gradient_transport_deformation.cpp -o gtd ; ./gtd N steps V|G
// Uniform cubic mesh, exact velocity, no solver. V: the present step, quadratic through the value of the cell, least
// squares on 26 values, weights 1/|o|^2. G: the unknowns are psi and h grad(psi); cubic through the value of the cell (19
// coefficients), least squares on 26 values and 27 gradients, the same weights (1 for the own gradient); then
//   psi^{n+1}(x) = P(x_d),  grad(psi)^{n+1}(x) = (d x_d/d x)^T grad(P)(x_d)   (Nave, Rosales, Seibold 2010).
// Errors against the exact field on 256^3 points, each cell with its own polynomial.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm>
using namespace std; typedef array<double,3> P3;
static const double pi=M_PI, T=3, R=0.15, c0=0.35;
static P3 v0(const P3&x){double s[3],d[3];for(int i=0;i<3;++i){s[i]=sin(pi*x[i]);d[i]=sin(2*pi*x[i]);}return {2*s[0]*s[0]*d[1]*d[2],-d[0]*s[1]*s[1]*d[2],-d[0]*d[1]*s[2]*s[2]};}
static void grad(P3(*f)(const P3&),const P3&x,double G[3][3]){const double e=1e-5;for(int j=0;j<3;++j){P3 a=x,b=x;a[j]+=e;b[j]-=e;P3 A=f(a),B=f(b);for(int i=0;i<3;++i)G[i][j]=(A[i]-B[i])/(2*e);}}
static P3 conv(const P3&x){double G[3][3];grad(v0,x,G);P3 v=v0(x),r;for(int i=0;i<3;++i)r[i]=G[i][0]*v[0]+G[i][1]*v[1]+G[i][2]*v[2];return r;}
static double sphere(const P3&x){double q=0;for(int i=0;i<3;++i)q+=(x[i]-c0)*(x[i]-c0);return (q-R*R)/(2*R);}
static double exact(P3 x,double s){int n=max(1,(int)ceil(s/0.01));double h=-s/n;for(int k=0;k<n;++k){P3 a=v0(x),y,b,c,d;for(int i=0;i<3;++i)y[i]=x[i]+.5*h*a[i];b=v0(y);for(int i=0;i<3;++i)y[i]=x[i]+.5*h*b[i];c=v0(y);for(int i=0;i<3;++i)y[i]=x[i]+h*c[i];d=v0(y);for(int i=0;i<3;++i)x[i]+=h/6*(a[i]+2*b[i]+2*c[i]+d[i]);}return sphere(x);}
static const int NC=19;
static void basis(const double*z,double*b){double x=z[0],y=z[1],w=z[2];double q[NC]={x,y,w,x*x/2,y*y/2,w*w/2,x*y,x*w,y*w,x*x*x,y*y*y,w*w*w,x*x*y,x*x*w,y*y*x,y*y*w,w*w*x,w*w*y,x*y*w};copy(q,q+NC,b);}
static void dbasis(const double*z,double D[3][NC]){double x=z[0],y=z[1],w=z[2];double a[NC]={1,0,0,x,0,0,y,w,0,3*x*x,0,0,2*x*y,2*x*w,y*y,0,w*w,0,y*w},b[NC]={0,1,0,0,y,0,x,0,w,0,3*y*y,0,x*x,0,2*y*x,2*y*w,0,w*w,x*w},c[NC]={0,0,1,0,0,w,0,x,y,0,0,3*w*w,0,x*x,0,y*y,2*w*x,2*w*y,x*y};copy(a,a+NC,D[0]);copy(b,b+NC,D[1]);copy(c,c+NC,D[2]);}
int main(int argc,char**argv){
  const int N=atoi(argv[1]),steps=atoi(argv[2]);const bool G=argv[3][0]=='G';const int nc=G?19:9,nf=G?4:1;const double h=1./N;const long n3=(long)N*N*N;
  // operator: coefficients = sum over 27 cells and nf fields; the value datum is psi_nb - psi_c
  vector<array<int,3>> off;for(int k=-1;k<2;++k)for(int j=-1;j<2;++j)for(int i=-1;i<2;++i)off.push_back({i,j,k});
  vector<vector<double>> rows;vector<double> wt;vector<pair<int,int>> src;
  for(int m=0;m<27;++m){double z[3]={(double)off[m][0],(double)off[m][1],(double)off[m][2]},q=z[0]*z[0]+z[1]*z[1]+z[2]*z[2];double b[NC],D[3][NC];basis(z,b);dbasis(z,D);
    if(q>0){rows.push_back(vector<double>(b,b+nc));wt.push_back(1/q);src.push_back({m,0});}
    if(G)for(int d=0;d<3;++d){rows.push_back(vector<double>(D[d],D[d]+nc));wt.push_back(q>0?1/q:1);src.push_back({m,d+1});}}
  int nr=rows.size();vector<vector<double>> A(nc,vector<double>(nc+nr,0));
  for(int a=0;a<nc;++a){for(int b=0;b<nc;++b)for(int r=0;r<nr;++r)A[a][b]+=wt[r]*rows[r][a]*rows[r][b];for(int r=0;r<nr;++r)A[a][nc+r]=wt[r]*rows[r][a];}
  for(int p=0;p<nc;++p){int q=p;for(int a=p;a<nc;++a)if(fabs(A[a][p])>fabs(A[q][p]))q=a;swap(A[p],A[q]);if(fabs(A[p][p])<1e-9){puts("SINGULAR");return 1;}double f=1/A[p][p];for(auto&v:A[p])v*=f;for(int a=0;a<nc;++a)if(a!=p){double g=A[a][p];for(int b=0;b<nc+nr;++b)A[a][b]-=g*A[p][b];}}
  vector<double> M(nc*nr);for(int a=0;a<nc;++a)for(int r=0;r<nr;++r)M[a*nr+r]=A[a][nc+r];
  vector<double> F(nf*n3),Fn(nf*n3),Vel(3*n3),Cv(3*n3),dV(9*n3),dC(9*n3);
  auto id=[&](int i,int j,int k){i=min(max(i,0),N-1);j=min(max(j,0),N-1);k=min(max(k,0),N-1);return ((long)k*N+j)*N+i;};
  #pragma omp parallel for
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){long c=id(i,j,k);P3 x={(i+.5)*h,(j+.5)*h,(k+.5)*h};F[nf*c]=sphere(x);if(G)for(int d=0;d<3;++d)F[nf*c+1+d]=h*(x[d]-c0)/R;
    P3 v=v0(x),q=conv(x);double g[3][3],e[3][3];grad(v0,x,g);grad(conv,x,e);for(int a=0;a<3;++a){Vel[3*c+a]=v[a];Cv[3*c+a]=q[a];for(int b=0;b<3;++b){dV[9*c+3*a+b]=g[a][b];dC[9*c+3*a+b]=e[a][b];}}}
  auto coef=[&](int i,int j,int k,double*co){double d[110];long c=id(i,j,k);long nb[27];for(int m=0;m<27;++m)nb[m]=id(i+off[m][0],j+off[m][1],k+off[m][2]);
    for(int r=0;r<nr;++r){int f=src[r].second;d[r]=F[nf*nb[src[r].first]+f]-(f?0:F[nf*c]);}
    for(int a=0;a<nc;++a){double s=0;const double*m=&M[a*nr];
      #pragma omp simd reduction(+:s)
      for(int r=0;r<nr;++r)s+=m[r]*d[r];co[a]=s;}return F[nf*c];};
  const double V0=4./3*pi*R*R*R;const int S=256;
  auto report=[&](const char*tag,double s){double mis=0,vol=0,ve=0,mc=0;
    #pragma omp parallel for reduction(+:mis,vol,ve,mc) schedule(dynamic)
    for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){double co[NC];double p=coef(i,j,k,co);P3 xc={(i+.5)*h,(j+.5)*h,(k+.5)*h};mc+=((p<0)!=(exact(xc,s)<0));int q=S/N;
      for(int a=0;a<q;++a)for(int b=0;b<q;++b)for(int c=0;c<q;++c){double z[3]={(c+.5)/q-.5,(b+.5)/q-.5,(a+.5)/q-.5};double B[NC];basis(z,B);double u=p;for(int m=0;m<nc;++m)u+=B[m]*co[m];
        double e=exact({xc[0]+h*z[0],xc[1]+h*z[1],xc[2]+h*z[2]},s);mis+=((u<0)!=(e<0));vol+=(u<0);ve+=(e<0);}}
    double d=1./((double)S*S*S);printf("%s %s N=%d steps=%d: mismatch/V0 %.4e  volume/V0 %.4f (exact on the samples %.4f)  cell centres %.4e\n",tag,argv[3],N,steps,mis*d/V0,vol*d/V0,ve*d/V0,mc*h*h*h/V0);fflush(stdout);};
  auto S_of=[&](int n){return T/pi*sin(pi*n/steps);};
  for(int n=1;n<=steps;++n){double ds=S_of(n)-S_of(n-1);
    #pragma omp parallel for
    for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){long c=id(i,j,k);double co[NC],z[3];double p=coef(i,j,k,co);for(int a=0;a<3;++a)z[a]=(-ds*Vel[3*c+a]+.5*ds*ds*Cv[3*c+a])/h;
      double B[NC];basis(z,B);for(int m=0;m<nc;++m)p+=B[m]*co[m];Fn[nf*c]=p;
      if(G){double D[3][NC],g[3]={0,0,0};dbasis(z,D);for(int a=0;a<3;++a)for(int m=0;m<nc;++m)g[a]+=D[a][m]*co[m];for(int b=0;b<3;++b){double s=0;for(int a=0;a<3;++a)s+=((a==b)-ds*dV[9*c+3*a+b]+.5*ds*ds*dC[9*c+3*a+b])*g[a];Fn[nf*c+1+b]=s;}}}
    F.swap(Fn);if(n==steps/2)report("T/2",T/pi);if(n==steps)report("T  ",0);}
}
