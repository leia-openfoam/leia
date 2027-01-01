// One-way replay of a recorded two-phase run (rising bubble, box N x 2N x N cells) with the transports of map_transport.cpp.
// g++ -O3 -march=native -fopenmp bubble_replay.cpp -o bubble_replay
//   bubble_replay convert <case dir> <N> <out.bin>          displacement of every cell and step from slRecUnew<last pass>, slRecUold1, slRecord.csv
//   bubble_replay selftest <N> <out.bin>                    the same file for a rigid translation (every transport must be exact)
//   bubble_replay deformation <N> <out.bin>                 the deformation flow to T/2 with the steps of map_transport.cpp; replay with SPHERE="0.15 0.35 0.35 0.35"
//   bubble_replay <out.bin> psi|map|rule|hq|hl|lu <times, comma separated>
// The displacement is that of the solver (taylorCellGradient): D = -u dt + dt^2/2 ((u - u_old)/dt + u.grad u). There is no feedback on the flow.
// psi: the present method (one weighted least-squares quadratic of psi). map: the transported map alone (restart when |grad xi - I| > 1 within 3 layers
// of the gas, tested every 5 steps; 4 kept maps, then the fold into 27 values per cell). rule: both, the smaller accumulated error estimate (ERR=2).
// Reference: every sub-point is traced back through all displacement fields (linear or cubic interpolation) to the quadratic of t = 0.
// PRE-REGISTERED, 2027-01-01 (STATUS 11.59 item 22), N = 48 and 64:
//  C1 control: the volume of 'psi' follows the solver within 1 percentage point up to t = 3. If not, the replay is not valid.
//  C2 the exact transport changes the volume by less than 2 percentage points up to t = 3 (the offline rates of 11.49 item 125).
//  R1 'rule' keeps the volume within 2 percentage points of the exact transport at t = 3, and its shape error Em is at most half of that of 'psi'.
//  FALSIFIED if 'rule' gains more than half of what 'psi' gains above the exact transport: then the map does not repair the real case, and no solver class is written.
//  LIMITS: the velocity belongs to the bubble of the solver with its false gas; one-way only. Wrong reason to pass: a rule that loses the skirt; read lost and false volume separately.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <glob.h>
using namespace std; typedef vector<double> V; struct P3 { double x, y, z; };
static int NX, NY, NZ, O[27][3], off[27]; static double Bop[9][27], R, X0[3];
static inline long id(int i,int j,int k) { return (long(i)*(NY+2)+j)*(NZ+2)+k; }      // ghosts 0 and N+1; centre of cell i at i - 1/2 (cells)
static inline long in(int i,int j,int k) { return (long(i-1)*NY+j-1)*NZ+k-1; }
static inline double q(const P3& p) { double x=p.x-X0[0],y=p.y-X0[1],z=p.z-X0[2]; return (x*x+y*y+z*z-R*R)/(2*R); }
static inline int cl(double x,int n) { return min(n,max(1,int(floor(x))+1)); }
static void setup() { int m=0; for (int i=-1;i<2;i++) for (int j=-1;j<2;j++) for (int k=-1;k<2;k++,m++) { O[m][0]=i; O[m][1]=j; O[m][2]=k; off[m]=id(1+i,1+j,1+k)-id(1,1,1); }
  double A[27][9], M[9][18]={}; for (m=0;m<27;m++) { double x=O[m][0],y=O[m][1],z=O[m][2],a[9]={x,y,z,.5*x*x,.5*y*y,.5*z*z,x*y,x*z,y*z},r=x*x+y*y+z*z,w=r>0?1/r:0; memcpy(A[m],a,sizeof a); for (int i=0;i<9;i++) for (int j=0;j<9;j++) M[i][j]+=w*a[i]*a[j]; }
  for (int i=0;i<9;i++) M[i][9+i]=1;
  for (int i=0;i<9;i++) { int p=i; for (int r=i;r<9;r++) if (fabs(M[r][i])>fabs(M[p][i])) p=r; swap(M[i],M[p]); double d=M[i][i]; for (int j=0;j<18;j++) M[i][j]/=d; for (int r=0;r<9;r++) if (r!=i) { double f=M[r][i]; for (int j=0;j<18;j++) M[r][j]-=f*M[i][j]; } }
  for (int i=0;i<9;i++) for (m=0;m<27;m++) { double r=O[m][0]*O[m][0]+O[m][1]*O[m][1]+O[m][2]*O[m][2],w=r>0?1/r:0,s=0; for (int j=0;j<9;j++) s+=M[i][9+j]*A[m][j]; Bop[i][m]=s*w; } }
static inline void basis(double x,double y,double z,double* b) { b[0]=x;b[1]=y;b[2]=z;b[3]=.5*x*x;b[4]=.5*y*y;b[5]=.5*z*z;b[6]=x*y;b[7]=x*z;b[8]=y*z; }
static inline void weights(double x,double y,double z,double* w) { double b[9],s=0; basis(x,y,z,b); for (int m=0;m<27;m++) { w[m]=0; for (int i=0;i<9;i++) w[m]+=b[i]*Bop[i][m]; s+=w[m]; } w[13]=1-(s-w[13]); }
static void ghosts(V& f) { int n[3]={NX,NY,NZ}; for (int a=0;a<3;a++) { int b=(a+1)%3,c=(a+2)%3; for (int u=0;u<n[b]+2;u++) for (int v=0;v<n[c]+2;v++) { auto I=[&](int w){ int x[3]; x[a]=w; x[b]=u; x[c]=v; return id(x[0],x[1],x[2]); }; int N=n[a];
      f[I(0)]=3*f[I(1)]-3*f[I(2)]+f[I(3)]; f[I(N+1)]=3*f[I(N)]-3*f[I(N-1)]+f[I(N-2)]; } } }
#define CELLS for (int i=1;i<=NX;i++) for (int j=1;j<=NY;j++) for (int k=1;k<=NZ;k++)
#define PAR _Pragma("omp parallel for collapse(2) schedule(dynamic,16)") CELLS

// ---------------------------------------------------------------- the recorded run
static string slurp(const string& f) { ifstream s(f,ios::binary); if (!s) { fprintf(stderr,"cannot read %s\n",f.c_str()); exit(1); } stringstream b; b<<s.rdbuf(); return b.str(); }
static vector<int> labels(const string& f) { string s=slurp(f); if (s.find("label=32")==string::npos||s.find("binary")==string::npos) { fprintf(stderr,"format of %s\n",f.c_str()); exit(1); } size_t p=s.find("// * *"); p=s.find('\n',p); while (!isdigit(s[p])) p++; int n=atoi(&s[p]); p=s.find('(',p)+1; vector<int> a(n); memcpy(a.data(),&s[p],4L*n); return a; }
static V vectors(const string& f,long n) { string s=slurp(f); size_t p=s.find("internalField"); if (s.compare(p,27,"internalField   nonuniform ")) { double x,y,z; if (sscanf(&s[p],"internalField uniform (%lf %lf %lf)",&x,&y,&z)!=3) { fprintf(stderr,"field of %s\n",f.c_str()); exit(1); } V a(3*n); for (long i=0;i<n;i++) { a[3*i]=x; a[3*i+1]=y; a[3*i+2]=z; } return a; }
  size_t e=s.find('\n',p); long m=atol(&s[e+1]); if (m!=n) { fprintf(stderr,"size of %s: %ld, %ld\n",f.c_str(),m,n); exit(1); } p=s.find('(',e)+1; V a(3*n); memcpy(a.data(),&s[p],24*n); return a; }
static bool exists(const string& f) { return bool(ifstream(f)); }
static void head(FILE* o,int N,int ns) { int h[4]={N,2*N,N,ns}; fwrite(h,4,4,o); }
static int convert(const string& d,int N,const char* out) { NX=N; NY=2*N; NZ=N; long n=long(NX)*NY*NZ; vector<vector<int>> ad; for (int p=0;;p++) { string f=d+"/processor"+to_string(p)+"/constant/polyMesh/cellProcAddressing"; if (!exists(f)) break; ad.push_back(labels(f)); } size_t sum=0; for (auto& a:ad) sum+=a.size(); if ((long)sum!=n) { fprintf(stderr,"cells %zu of %ld\n",sum,n); return 1; }
  ifstream c(d+"/slRecord.csv"); string l; getline(c,l); struct St { int it,pass,same; double t,dt; }; vector<St> st; while (getline(c,l)) { for (char& x:l) if (x==',') x=' '; stringstream s(l); St a; double sc; s>>a.it>>a.t>>a.dt>>a.pass>>sc>>a.same; if (sc!=1) { fprintf(stderr,"dtScale %g\n",sc); return 1; } if (!st.empty()&&st.back().it==a.it) st.back()=a; else st.push_back(a); }
  glob_t g; vector<pair<double,string>> tm; glob((d+"/processor0/[0-9]*").c_str(),0,0,&g); for (size_t i=0;i<g.gl_pathc;i++) { string s=g.gl_pathv[i]; s=s.substr(s.rfind('/')+1); tm.push_back({atof(s.c_str()),s}); }
  FILE* o=fopen(out,"wb"); head(o,N,st.size()); for (auto& s:st) fwrite(&s.t,8,1,o); double um=0;
  vector<vector<float>> D(st.size()); const double h=1./N; int bad=0;
  const int B=48; for (size_t s0=0;s0<st.size();s0+=B) {
    #pragma omp parallel for schedule(dynamic) reduction(max:um) reduction(+:bad)
    for (size_t s=s0;s<min(st.size(),s0+B);s++) { string t; double best=1e9; for (auto& x:tm) if (fabs(x.first-st[s].t)<best) { best=fabs(x.first-st[s].t); t=x.second; } if (best>.1*st[s].dt) { bad++; continue; }
      V u(3*n),w(3*n); for (size_t p=0;p<ad.size();p++) { string b=d+"/processor"+to_string(p)+"/"+t+"/"; string on=st[s].same?"slRecUold1":"slRecUold"+to_string(st[s].pass); V a=vectors(b+"slRecUnew"+to_string(st[s].pass),ad[p].size()),e=vectors(b+on,ad[p].size());
        for (size_t i=0;i<ad[p].size();i++) { long g=ad[p][i],x=g%NX,y=(g/NX)%NY,z=g/NX/NY,I=(x*NY+y)*NZ+z; for (int r=0;r<3;r++) { u[3*I+r]=a[3*i+r]; w[3*I+r]=e[3*i+r]; } } }
      auto& F=D[s]; F.resize(3*n); double dt=st[s].dt; int nn[3]={NX,NY,NZ}; long sd[3]={long(NY)*NZ,NZ,1}; CELLS { long I=in(i,j,k); int x[3]={i,j,k}; for (int r=0;r<3;r++) { double a=(u[3*I+r]-w[3*I+r])/dt; for (int e=0;e<3;e++) { long hi=x[e]<nn[e]?I+sd[e]:I,lo=x[e]>1?I-sd[e]:I; a+=u[3*I+e]*(u[3*hi+r]-u[3*lo+r])/(h*((hi!=I)+(lo!=I))); }
          F[3*I+r]=(-u[3*I+r]*dt+.5*a*dt*dt)/h; um=max(um,fabs(double(F[3*I+r]))); } } }
    for (size_t s=s0;s<min(st.size(),s0+B);s++) { fwrite(D[s].data(),4,D[s].size(),o); vector<float>().swap(D[s]); } }
  fclose(o); printf("steps %zu, missing %d, last time %.6f, passes %d, largest displacement %.3f cells\n",st.size(),bad,st.back().t,st.back().pass,um); return bad>0; }
static int selftest(int N,const char* out) { NX=N; NY=2*N; NZ=N; int ns=60; FILE* o=fopen(out,"wb"); head(o,N,ns); for (int s=0;s<ns;s++) { double t=(s+1)*.01; fwrite(&t,8,1,o); } vector<float> F(3L*NX*NY*NZ); for (size_t i=0;i<F.size();i+=3) { F[i]=-.0625f; F[i+1]=-.25f; F[i+2]=.03125f; } for (int s=0;s<ns;s++) fwrite(F.data(),4,F.size(),o); fclose(o); return 0; }

static int deformation(int N,const char* out) { NX=N; NY=2*N; NZ=N; const double h=1./N,S=3/M_PI; auto vel=[](double x,double y,double z){ const double p=M_PI; return P3{2*pow(sin(p*x),2)*sin(2*p*y)*sin(2*p*z),-sin(2*p*x)*pow(sin(p*y),2)*sin(2*p*z),-sin(2*p*x)*sin(2*p*y)*pow(sin(p*z),2)}; };
  double vm=0; CELLS { P3 u=vel((i-.5)*h,(j-.5)*h,(k-.5)*h); vm=max(vm,fabs(u.x)+fabs(u.y)+fabs(u.z)); } int ns=ceil(S/(.3*h/vm)); double dt=S/ns; FILE* o=fopen(out,"wb"); head(o,N,ns); for (int s=0;s<ns;s++) { double t=(s+1)*dt; fwrite(&t,8,1,o); } vector<float> F(3L*NX*NY*NZ);
  CELLS { double x=(i-.5)*h,y=(j-.5)*h,z=(k-.5)*h; P3 u=vel(x,y,z),g[3]; for (int a=0;a<3;a++) { double e[3]={0,0,0}; e[a]=h; P3 b=vel(x+e[0],y+e[1],z+e[2]),c=vel(x-e[0],y-e[1],z-e[2]); g[a]={(b.x-c.x)/(2*h),(b.y-c.y)/(2*h),(b.z-c.z)/(2*h)}; } auto D=[&](double P3::*m){ return float((-(u.*m)*dt+.5*dt*dt*(u.x*g[0].*m+u.y*g[1].*m+u.z*g[2].*m))/h); }; long I=3*in(i,j,k); F[I]=D(&P3::x); F[I+1]=D(&P3::y); F[I+2]=D(&P3::z); }
  for (int s=0;s<ns;s++) fwrite(F.data(),4,F.size(),o); fclose(o); return 0; }

int main(int ac,char** av) { string a1=av[1]; if (a1=="deformation") return deformation(atoi(av[2]),av[3]); if (a1=="convert") return convert(av[2],atoi(av[3]),av[4]); if (a1=="selftest") return selftest(atoi(av[2]),av[3]);
  FILE* fi=fopen(av[1],"rb"); int H[4]; if (!fi||fread(H,4,4,fi)!=4) return 1; NX=H[0]; NY=H[1]; NZ=H[2]; const int ns=H[3]; V tm(ns); if (fread(tm.data(),8,ns,fi)!=(size_t)ns) return 1; const long n=long(NX)*NY*NZ,G=long(NX+2)*(NY+2)*(NZ+2); vector<vector<float>> D(ns); for (auto& d:D) { d.resize(3*n); if (fread(d.data(),4,3*n,fi)!=size_t(3*n)) return 1; } fclose(fi);
  // WALLFADE=w: the displacement goes to zero over the w cells next to a wall (smooth step), the same for every method and for the exact transport. The extended
  // velocity blows through the walls and this program has no wall treatment; no interface comes that close (column "near wall" of the exact gas must be 0).
  const double wf=getenv("WALLFADE")?atof(getenv("WALLFADE")):0; if (wf>0) for (auto& d:D) {
    #pragma omp parallel for collapse(2)
    CELLS { double w=min({i-.5,NX-i+.5,j-.5,NY-j+.5,k-.5,NZ-k+.5}); w=min(1.,max(0.,(w-.5)/wf)); w=w*w*(3-2*w); for (int a=0;a<3;a++) d[3*in(i,j,k)+a]*=w; } }
  const double N=NX; R=.25*N; X0[0]=.5*N; X0[1]=.5*N; X0[2]=.5*N; if (getenv("SPHERE")) { sscanf(getenv("SPHERE"),"%lf %lf %lf %lf",&R,X0,X0+1,X0+2); R*=N; for (double& x:X0) x*=N; } setup(); const string mode=av[2]; const int fup=mode=="hq"?1:mode=="hl"?2:mode=="lu"?3:0; const bool um=mode!="psi"&&!fup,up=mode!="map",err=mode=="rule"; vector<double> tout; { stringstream s(av[3]); string t; while (getline(s,t,',')) tout.push_back(atof(t.c_str())); }
  const double V0=4./3*M_PI*R*R*R; const long st[3]={long(NY+2)*(NZ+2),NZ+2,1}; const int nn[3]={NX,NY,NZ};
  V psi(up?G:0),pn(up?G:0),ep(err?G:0),em(err?G:0),e1(err?G:0),e2(err?G:0),cf(err?36*G:9*G); vector<V> f(um?3:0,V(G)),g(um?3:0,V(G)); vector<vector<V>> chain; V lm; vector<char> fm(err?G:0,0); int nre=0,nfold=0;
  auto reset=[&]() { for (int i=0;i<NX+2;i++) for (int j=0;j<NY+2;j++) for (int k=0;k<NZ+2;k++) { long I=id(i,j,k); f[0][I]=i-.5; f[1][I]=j-.5; f[2][I]=k-.5; } }; if (um) reset();
  for (int i=0;i<NX+2&&up;i++) for (int j=0;j<NY+2;j++) for (int k=0;k<NZ+2;k++) psi[id(i,j,k)]=q({i-.5,j-.5,k-.5});
  auto at=[&](const V& F,long I,const double* w) { double r=0; for (int m=0;m<27;m++) r+=w[m]*F[I+off[m]]; return r; };
  auto full=[&](P3 p) { double w[27]; for (size_t l=chain.size();l-->0;) { int i=cl(p.x,NX),j=cl(p.y,NY),k=cl(p.z,NZ); weights(p.x-i+.5,p.y-j+.5,p.z-k+.5,w); long I=id(i,j,k); p={at(chain[l][0],I,w),at(chain[l][1],I,w),at(chain[l][2],I,w)}; }
    if (!lm.empty()) { int i=cl(p.x,NX),j=cl(p.y,NY),k=cl(p.z,NZ); weights(3*(p.x-i+.5),3*(p.y-j+.5),3*(p.z-k+.5),w); const double* L=&lm[81*in(i,j,k)]; p={0,0,0}; for (int m=0;m<27;m++) { p.x+=w[m]*L[3*m]; p.y+=w[m]*L[3*m+1]; p.z+=w[m]*L[3*m+2]; } } return p; };
  auto Q=[&](long I,const double* w) { return q(full({at(f[0],I,w),at(f[1],I,w),at(f[2],I,w)})); }; double w0[27]={}; w0[13]=1;
  auto coef=[&](const V& F,long I,double* b) { for (int a=0;a<9;a++) { b[a]=0; for (int m=0;m<27;m++) b[a]+=Bop[a][m]*(F[I+off[m]]-F[I]); } };
  auto lin=[&](const V& F,double x,double y,double z) { double p[3]={x+.5,y+.5,z+.5},s=0; int i[3]; for (int a=0;a<3;a++) { p[a]=min(double(nn[a]),max(1.,p[a])); i[a]=min(nn[a]-1,int(p[a])); p[a]-=i[a]; } for (int t=0;t<8;t++) s+=((t>>2)?p[0]:1-p[0])*(((t>>1)&1)?p[1]:1-p[1])*((t&1)?p[2]:1-p[2])*F[id(i[0]+(t>>2),i[1]+((t>>1)&1),i[2]+(t&1))]; return s; };
  // trace a point back from step s to t = 0; cubic: tensor Lagrange with 4 points
  auto trace=[&](P3 p,int s,bool cubic) { for (;s>=0;s--) { const float* F=D[s].data(); double x[3]={p.x+.5,p.y+.5,p.z+.5},w[3][4],d[3]={0,0,0}; int b[3]; const int K=cubic?4:2; for (int a=0;a<3;a++) { x[a]=min(double(nn[a]),max(1.,x[a])); int i=min(nn[a]-1,int(x[a])); double t=x[a]-i; if (cubic) { i=min(nn[a]-3,max(1,i-1)); t=x[a]-i-1; w[a][0]=-t*(t-1)*(t-2)/6; w[a][1]=(t+1)*(t-1)*(t-2)/2; w[a][2]=-(t+1)*t*(t-2)/2; w[a][3]=(t+1)*t*(t-1)/6; } else { w[a][0]=1-t; w[a][1]=t; } b[a]=i; }
      for (int i=0;i<K;i++) for (int j=0;j<K;j++) for (int k=0;k<K;k++) { double c=w[0][i]*w[1][j]*w[2][k]; const float* L=F+3*in(b[0]+i,b[1]+j,b[2]+k); d[0]+=c*L[0]; d[1]+=c*L[1]; d[2]+=c*L[2]; } p={p.x+d[0],p.y+d[1],p.z+d[2]}; } return q(p); };
  size_t io=0; printf("# %s, N = %d, %d steps to t = %.4f; volumes in %% of the initial volume\n| N | method | t | gas volume seen by the mesh | gas volume, exact transport, linear / cubic | Es | false gas | lost gas | Em | restarts | folds | cells on the map %% | gas within 6 cells of a wall, method / exact |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|\n",mode.c_str(),NX,ns,tm[ns-1]);
  for (int s=0;s<ns;s++) { const float* F=D[s].data(); if (um) for (auto& x:f) ghosts(x); if (up) ghosts(psi);
    if (err) { ghosts(ep); ghosts(em); PAR { long I=id(i,j,k); for (int e=0;e<4;e++) coef(e<3?f[e]:psi,I,&cf[36*I+9*e]); }
      PAR { long I=id(i,j,k); const float* L=F+3*in(i,j,k); double dl=sqrt(L[0]*L[0]+L[1]*L[1]+L[2]*L[2]); int x[3]={i,j,k}; double r2[4];
        for (int e=0;e<4;e++) { const V& A=e<3?f[e]:psi; const double* b=&cf[36*I+9*e]; double t2=0; for (int m=0;m<27;m++) { double B[9],t=A[I+off[m]]-A[I]; basis(O[m][0],O[m][1],O[m][2],B); for (int a=0;a<9;a++) t-=B[a]*b[a]; t2+=t*t; } r2[e]=t2/26; double s2=0; int c=0;
          for (int a=0;a<3;a++) for (int t=-1;t<2;t+=2) { if (x[a]+t<1||x[a]+t>nn[a]) continue; long J=I+t*st[a]; const double* g1=&cf[36*J+9*e]; double d=A[I]+.5*t*b[a]+.125*b[3+a]-A[J]+.5*t*g1[a]-.125*g1[3+a]; s2+=d*d; c++; } r2[e]+=s2/c; }
        const double* C=&cf[36*I]; double c[3][3]; for (int a=0;a<3;a++) for (int b=0;b<3;b++) { int a1=(a+1)%3,a2=(a+2)%3,b1=(b+1)%3,b2=(b+2)%3; c[a][b]=C[9*a1+b1]*C[9*a2+b2]-C[9*a1+b2]*C[9*a2+b1]; } double det=C[0]*c[0][0]+C[1]*c[0][1]+C[2]*c[0][2],gn=0; for (int a=0;a<3;a++) { double t=(c[a][0]*C[27]+c[a][1]*C[28]+c[a][2]*C[29])/(fabs(det)+1e-300); gn+=t*t; }
        double X=i-.5+L[0],Y=j-.5+L[1],Z=k-.5+L[2],m1=lin(em,X,Y,Z)+dl*sqrt(r2[0]+r2[1]+r2[2])*sqrt(gn),p1=lin(ep,X,Y,Z)+dl*sqrt(r2[3]); e1[I]=m1; fm[I]=p1>m1; e2[I]=min(p1,m1); } swap(em,e1); swap(ep,e2); }
    if (fup) { PAR { long I=id(i,j,k); coef(psi,I,&cf[9*I]); } // hq, hl: psi_c + sum_a |d_a| (P_up(x_up + d/2) - P_c(x_dn + d/2)), map_transport.cpp; lu: Gauss linearUpwind with the cell displacement as the velocity, SSP-RK3
      if (fup<3) { PAR { long I=id(i,j,k); const float* L=F+3*in(i,j,k); int x[3]={i,j,k}; const double* c=&cf[9*I]; double r=psi[I]; for (int a=0;a<3;a++) { int t=L[a]>0?1:-1,y=x[a]+t; double z[3]={L[0]/2.,L[1]/2.,L[2]/2.}; z[a]-=.5*t; auto pol=[&](const double* b){ double s=b[0]*z[0]+b[1]*z[1]+b[2]*z[2]; if (fup==1) s+=.5*(b[3]*z[0]*z[0]+b[4]*z[1]*z[1]+b[5]*z[2]*z[2])+b[6]*z[0]*z[1]+b[7]*z[0]*z[2]+b[8]*z[1]*z[2]; return s; };
            if (y<1||y>nn[a]) { double e0=pol(c); z[a]+=t; r+=fabs(double(L[a]))*(pol(c)-e0); continue; } long J=I+t*st[a]; r+=fabs(double(L[a]))*(psi[J]+pol(&cf[9*J])-psi[I]-pol(c)); } pn[I]=r; } swap(psi,pn); }
      else { V A=psi; for (int q1=0;q1<3;q1++) { ghosts(psi); PAR { long I=id(i,j,k); const float* L=F+3*in(i,j,k); int x[3]={i,j,k}; double r=0; for (int a=0;a<3;a++) { int t=L[a]>0?1:-1,y=x[a]+t; double g0=.5*(psi[I+st[a]]-psi[I-st[a]]); if (y<1||y>nn[a]) { r+=L[a]*g0; continue; } long J=I+t*st[a]; r+=fabs(double(L[a]))*(psi[J]-.25*t*(psi[J+st[a]]-psi[J-st[a]])-psi[I]+.5*t*g0); }
            pn[I]=q1==0?psi[I]+r:q1==1?.75*A[I]+.25*(psi[I]+r):A[I]/3+2./3*(psi[I]+r); } swap(psi,pn); } } }
    else {
    PAR { long I=id(i,j,k); const float* L=F+3*in(i,j,k); double w[27]; weights(L[0],L[1],L[2],w); if (um) for (int a=0;a<3;a++) g[a][I]=at(f[a],I,w); if (up) pn[I]=at(psi,I,w); }
    if (um) for (int a=0;a<3;a++) swap(f[a],g[a]);
    if (err) { PAR { long I=id(i,j,k); if (fm[I]) pn[I]=Q(I,w0); } } if (up) swap(psi,pn); }
    if (um&&(s+1)%5==0) { for (auto& x:f) ghosts(x); vector<char> A(G,0),B; PAR { long I=id(i,j,k); A[I]=(up?psi[I]:Q(I,w0))<0; } for (int l=0;l<3;l++) { B=A; PAR { long I=id(i,j,k); for (int a=0;a<3;a++) if (B[I+st[a]]||B[I-st[a]]) A[I]=1; } }
      double mx=0; 
      #pragma omp parallel for collapse(3) reduction(max:mx)
      CELLS { long I=id(i,j,k); if (!A[I]) continue; double e=0; for (int a=0;a<3;a++) for (int b=0;b<3;b++) { double t=(f[a][I+st[b]]-f[a][I-st[b]])/2-(a==b); e+=t*t; } mx=max(mx,e); }
      if (mx>1) { nre++; chain.push_back(f); if (chain.size()>4) { nfold++; V b(81*n); PAR for (int m=0;m<27;m++) { P3 p=full({i-.5+O[m][0]/3.,j-.5+O[m][1]/3.,k-.5+O[m][2]/3.}); double* L=&b[81*in(i,j,k)+3*m]; L[0]=p.x; L[1]=p.y; L[2]=p.z; }
          if (err) PAR { const double* L=&b[81*in(i,j,k)]; double num=0; for (int a=0;a<3;a++) { double t[9]={}; for (int u=0;u<9;u++) for (int m=0;m<27;m++) t[u]+=Bop[u][m]*(L[3*m+a]-L[39+a]); for (int m=0;m<27;m++) { double B1[9],e=L[3*m+a]-L[39+a]; basis(O[m][0],O[m][1],O[m][2],B1); for (int u=0;u<9;u++) e-=t[u]*B1[u]; num+=e*e; } } double x=L[39]-X0[0],y=L[40]-X0[1],z=L[41]-X0[2]; em[id(i,j,k)]+=sqrt(num/26)*sqrt(x*x+y*y+z*z)/R; }
          lm.swap(b); chain.clear(); } reset(); } }
    bool last=s==ns-1; if (io<tout.size()&&(tm[s]>=tout[io]-1e-9||last)) { while (io<tout.size()&&tm[s]>=tout[io]-1e-9) io++; if (um) for (auto& x:f) ghosts(x); if (up) ghosts(psi); V P(G),E(G); PAR { long I=id(i,j,k); P[I]=up?psi[I]:Q(I,w0); E[I]=trace({i-.5,j-.5,k-.5},s,false); } ghosts(P); ghosts(E);
      const int K=4; const double vs=1./(K*K*K); double Vm=0,VE=0,VC=0,Es=0,Fa=0,Lo=0,Em=0,Wp=0,We=0; long nc=0,nmap=0;
      #pragma omp parallel for collapse(2) schedule(dynamic,4) reduction(+:Vm,VE,VC,Es,Fa,Lo,Em,Wp,We,nc,nmap)
      CELLS { long I=id(i,j,k); if (min({i,NX+1-i,j,NY+1-j,k,NZ+1-k})<=6) { Wp+=P[I]<0; We+=E[I]<0; } int np=0,ne=0; double gp=0,ge=0; for (int m=0;m<27;m++) { np+=P[I+off[m]]<0; ne+=E[I+off[m]]<0; gp=max(gp,fabs(P[I+off[m]]-P[I])); ge=max(ge,fabs(E[I+off[m]]-E[I])); }
        if ((np==0||np==27)&&(ne==0||ne==27)&&(np>0)==(ne>0)&&fabs(P[I])>2*gp&&fabs(E[I])>2*ge) { double a=np>0; Vm+=a; VE+=a; VC+=a; continue; } nc++; if (err&&fm[I]) nmap++;
        double a[8]={},b[8]={}; for (int u=0;u<8;u++) for (int t=0;t<8;t++) { long J=id(i+((u>>2)&1)-((t>>2)&1),j+((u>>1)&1)-((t>>1)&1),k+(u&1)-(t&1)); a[u]+=P[J]/8; b[u]+=E[J]/8; } int na=0,nb=0;
        for (int A=0;A<K;A++) for (int B=0;B<K;B++) for (int C=0;C<K;C++) { double x=(A+.5)/K,y=(B+.5)/K,z=(C+.5)/K,pa=0,pb=0,w[27]; for (int u=0;u<8;u++) { double c=((u>>2)&1?x:1-x)*((u>>1)&1?y:1-y)*(u&1?z:1-z); pa+=c*a[u]; pb+=c*b[u]; } na+=pa<0; nb+=pb<0;
          weights(x-.5,y-.5,z-.5,w); bool sp=(um&&(!err||fm[I])?Q(I,w):at(psi,I,w))<0; P3 X={i-1+x,j-1+y,k-1+z}; bool sl=trace(X,s,false)<0,sc=trace(X,s,true)<0; VE+=sl*vs; VC+=sc*vs; Es+=(sp!=sc)*vs; Fa+=(sp&&!sc)*vs; Lo+=(!sp&&sc)*vs; }
        Vm+=na*vs; Em+=abs(na-nb)*vs; }
      printf("| %d | %s | %.4f | %+.2f | %+.2f / %+.2f | %.4f | %.4f | %.4f | %.4f | %d | %d | %.1f | %.4f / %.4f |\n",NX,mode.c_str(),tm[s],100*(Vm/V0-1),100*(VE/V0-1),100*(VC/V0-1),Es/V0,Fa/V0,Lo/V0,Em/V0,nre,nfold,100.*nmap/max(1L,nc),Wp/V0,We/V0); fflush(stdout); } } }
