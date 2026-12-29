// Diagnosis of the reversed 3D deformation flow: representation error against transport error (see PREREGISTRATION.md).
//   g++ -Ofast -march=native -fopenmp deform_proto.cpp -o dp
//   ./dp truth DIR            exact volume fractions at T/2 on N = 32..256 from a 512^3 planar cut -> DIR/alphaT_<N>.f64, DIR/fine512.u8
//   [LAW=time] ./dp run DIR N steps ARM [save]   transport with the exact velocity; ARM = lsq | mix | w4 | iso | tensor | cubic | lag5 | exact, each also with the suffix +bf (back and forth)
//   FRAME=rot (with LAW=time): one rotation about the vertical axis on top, frame A of arXiv:2611.30464; FLOW=0: rotation only
//   FRAME=1: translation of one box length along (1,1,1) on top, periodic, not retraced
//   START=half: start at T/2 from the exact field
// No solver. Uniform cubes, analytic velocity, departure point of the prototype sl_proto_amr.py. Phase indicator = the one of the
// solver: plane = least squares over the cell and its 6 face neighbours, cut of the cube, cells with a sign change over a face.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <omp.h>
using namespace std; typedef vector<double> Vd;
static const double pi=M_PI,T=3,R=0.15,c0=0.35,V0=4./3*pi*R*R*R;
static inline void vel(double x,double y,double z,double&u,double&v,double&w){double a=sin(pi*x),b=sin(pi*y),c=sin(pi*z),A=cos(pi*x),B=cos(pi*y),C=cos(pi*z);
  double sx=2*a*A,sy=2*b*B,sz=2*c*C;u=2*a*a*sy*sz;v=-sx*b*b*sz;w=-sx*sy*c*c;}
static const bool SINE=getenv("PSI0")!=nullptr; // PSI0=sin: smooth periodic initial field
static inline double sphere(double x,double y,double z){x-=c0;y-=c0;z-=c0;if(SINE){x=sin(pi*x)/pi;y=sin(pi*y)/pi;z=sin(pi*z)/pi;}return (x*x+y*y+z*z-R*R)/(2*R);}
// exact psi on a row of points (SIMD), pseudo-time s
static void exactRow(int n,double*x,double*y,double*z,double s,double*out){int m=max(1,(int)ceil(s/0.02));double h=-s/m;
  for(int k=0;k<m;++k){
    #pragma omp simd
    for(int i=0;i<n;++i){double a,b,c,d,e,f,g,p,q,r,o,t;vel(x[i],y[i],z[i],a,b,c);vel(x[i]+.5*h*a,y[i]+.5*h*b,z[i]+.5*h*c,d,e,f);
      vel(x[i]+.5*h*d,y[i]+.5*h*e,z[i]+.5*h*f,g,p,q);vel(x[i]+h*g,y[i]+h*p,z[i]+h*q,r,o,t);
      x[i]+=h/6*(a+2*d+2*g+r);y[i]+=h/6*(b+2*e+2*p+o);z[i]+=h/6*(c+2*f+2*q+t);}}
  for(int i=0;i<n;++i)out[i]=sphere(x[i],y[i],z[i]);}
static Vd exactField(int N,double s){Vd F((size_t)N*N*N);double h=1./N;
  #pragma omp parallel for collapse(2) schedule(dynamic,8)
  for(int k=0;k<N;++k)for(int j=0;j<N;++j){vector<double>x(N),y(N,(j+.5)*h),z(N,(k+.5)*h);for(int i=0;i<N;++i)x[i]=(i+.5)*h;exactRow(N,&x[0],&y[0],&z[0],s,&F[((size_t)k*N+j)*N]);}
  return F;}
// volume fraction {q + a|x|+b|y|+c|z| < 0} of the unit cube centred at 0
static double cut(double q,double a,double b,double c){double m[3]={fabs(a),fabs(b),fabs(c)};double L=m[0]+m[1]+m[2];if(L<1e-300)return q<0;double e=-q+.5*L;if(e<=0)return 0;if(e>=L)return 1;
  double eps=1e-7*L;for(double&v:m)v=max(v,eps);L=m[0]+m[1]+m[2];e=min(e,L);auto p=[](double t){return t>0?t*t*t:0;};
  double v=p(e)-p(e-m[0])-p(e-m[1])-p(e-m[2])+p(e-m[0]-m[1])+p(e-m[0]-m[2])+p(e-m[1]-m[2]);return min(1.,max(0.,v/(6*m[0]*m[1]*m[2])));}
struct Mesh{int N;inline size_t id(int i,int j,int k)const{i=min(max(i,0),N-1);j=min(max(j,0),N-1);k=min(max(k,0),N-1);return((size_t)k*N+j)*N+i;}};
// phase indicator of the solver (mean7 = true) or the same plane anchored at the cell value (mean7 = false)
static Vd indicator(const Mesh&M,const Vd&p,bool mean7=true){int N=M.N;Vd a(p.size());
  #pragma omp parallel for
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);double q=p[c],n[6]={p[M.id(i-1,j,k)],p[M.id(i+1,j,k)],p[M.id(i,j-1,k)],p[M.id(i,j+1,k)],p[M.id(i,j,k-1)],p[M.id(i,j,k+1)]};
    bool b=false;double s=q;for(double v:n){b|=q*v<=0;s+=v;}a[c]=b?cut(mean7?s/7:q,.5*(n[1]-n[0]),.5*(n[3]-n[2]),.5*(n[5]-n[4])):(q<0);}
  return a;}
static double sum(const Vd&a){double s=0;
  #pragma omp parallel for reduction(+:s)
  for(size_t i=0;i<a.size();++i)s+=a[i];return s;}
static double L1(const Vd&a,const Vd&b){double s=0;
  #pragma omp parallel for reduction(+:s)
  for(size_t i=0;i<a.size();++i)s+=fabs(a[i]-b[i]);return s;}
static void save(string f,const void*p,size_t n){FILE*F=fopen(f.c_str(),"wb");fwrite(p,1,n,F);fclose(F);}
static bool load(string f,Vd&v){FILE*F=fopen(f.c_str(),"rb");if(!F)return false;size_t r=fread(&v[0],8,v.size(),F);fclose(F);return r==v.size();}
// anchored quadratic least squares on 26 neighbours: 9 x 26 matrix for weights by class (face, edge, corner)
static int OF[27][3];static double A9[16][27];static int NB=9;
static void b9(const double*z,double*b){b[0]=z[0];b[1]=z[1];b[2]=z[2];b[3]=.5*z[0]*z[0];b[4]=.5*z[1]*z[1];b[5]=.5*z[2]*z[2];b[6]=z[0]*z[1];b[7]=z[0]*z[2];b[8]=z[1]*z[2];
  if(NB==16){double x=z[0],y=z[1],w=z[2];b[9]=x*x*y;b[10]=x*x*w;b[11]=y*y*x;b[12]=y*y*w;b[13]=w*w*x;b[14]=w*w*y;b[15]=x*y*w;}}
static void buildFit(double wf,double we,double wc){int m=0;for(int k=-1;k<2;++k)for(int j=-1;j<2;++j)for(int i=-1;i<2;++i){OF[m][0]=i;OF[m][1]=j;OF[m][2]=k;++m;}
  const int n=NB,c=n+27;static double G[16][43];memset(G,0,sizeof G);double B[27][16],w[27];for(m=0;m<27;++m){double z[3]={(double)OF[m][0],(double)OF[m][1],(double)OF[m][2]};int q=abs(OF[m][0])+abs(OF[m][1])+abs(OF[m][2]);w[m]=q==0?0:q==1?wf:q==2?we:wc;b9(z,B[m]);}
  for(int a=0;a<n;++a){for(int b=0;b<n;++b)for(m=0;m<27;++m)G[a][b]+=w[m]*B[m][a]*B[m][b];for(m=0;m<27;++m)G[a][n+m]=w[m]*B[m][a];}
  for(int p=0;p<n;++p){int q=p;for(int a=p;a<n;++a)if(fabs(G[a][p])>fabs(G[q][p]))q=a;swap_ranges(G[p],G[p]+c,G[q]);double f=1/G[p][p];for(double&v:G[p])v*=f;for(int a=0;a<n;++a)if(a!=p){double g=G[a][p];for(int b=0;b<c;++b)G[a][b]-=g*G[p][b];}}
  for(int a=0;a<n;++a)for(m=0;m<27;++m)A9[a][m]=G[a][n+m];}
int main(int argc,char**argv){string mode=argv[1],dir=argv[2];
 if(mode=="truth"){const int S=512;double s=T/pi,h=1./S;Vd c=exactField(128,s);Mesh m{128};
  vector<unsigned char> need(c.size(),0);
  #pragma omp parallel for
  for(int k=0;k<128;++k)for(int j=0;j<128;++j)for(int i=0;i<128;++i){size_t q=m.id(i,j,k);double d=0;for(int K=-1;K<2;++K)for(int J=-1;J<2;++J)for(int I=-1;I<2;++I)d=max(d,fabs(c[m.id(i+I,j+J,k+K)]-c[q]));need[q]=fabs(c[q])<=2*d;}
  // fine values with one halo: blocks of 4^3 fine cells, 6^3 points
  vector<unsigned char> fine((size_t)S*S*S);Vd bl(c.size());double tot=0;
  #pragma omp parallel for schedule(dynamic,16) reduction(+:tot)
  for(size_t q=0;q<c.size();++q){int I=q%128,J=(q/128)%128,K=q/16384;double sum=0;double p[216],x[216],y[216],z[216];
    if(need[q]){for(int k=0;k<6;++k)for(int j=0;j<6;++j)for(int i=0;i<6;++i){int r=(k*6+j)*6+i;x[r]=(4*I+i-.5)*h;y[r]=(4*J+j-.5)*h;z[r]=(4*K+k-.5)*h;}exactRow(216,x,y,z,s,p);}
    for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i){double a;if(need[q]){int r=((k+1)*6+j+1)*6+i+1;a=cut(p[r],.5*(p[r+1]-p[r-1]),.5*(p[r+6]-p[r-6]),.5*(p[r+36]-p[r-36]));}else a=c[q]<0;
      sum+=a;fine[(((size_t)4*K+k)*S+4*J+j)*S+4*I+i]=(unsigned char)lround(255*a);}
    bl[q]=sum/64;tot+=sum;}
  printf("exact phase volume from the 512^3 cut / V0 = %.6f\n",tot*h*h*h/V0);save(dir+"/fine512.u8",&fine[0],fine.size());
  for(int N:{256,128,64,32}){int r=S/N;Vd a((size_t)N*N*N,0);for(int k=0;k<S;++k)for(int j=0;j<S;++j)for(int i=0;i<S;++i)a[(((size_t)k/r)*N+j/r)*N+i/r]+=fine[((size_t)k*S+j)*S+i]/255./(r*r*r);save(dir+"/alphaT_"+to_string(N)+".f64",&a[0],8*a.size());}
  return 0;}
 const int N=atoi(argv[3]),steps=atoi(argv[4]);string arm=argv[5];const string label=arm+(getenv("START")?"-half":"")+(getenv("FRAME")?(string(getenv("FRAME"))=="rot"?"-rot":"-frame"):"")+(getenv("FLOW")?"-rigid":"")+(SINE?"-sin":"");const bool bf=arm.size()>3&&arm.substr(arm.size()-3)=="+bf";if(bf)arm=arm.substr(0,arm.size()-3);Mesh M{N};size_t n3=(size_t)N*N*N;double h=1./N;
 Vd aT(n3);bool haveT=load(dir+"/alphaT_"+to_string(N)+".f64",aT);
 if(arm=="mix")NB=16;
 if(arm=="w4")buildFit(1,.25,1./9);else if(arm=="iso")buildFit(1,.25,1./16);else buildFit(1,.5,1./3);
 Vd p(n3),q(n3),V[3],C[3];for(int a=0;a<3;++a){V[a].resize(n3);C[a].resize(n3);}
 #pragma omp parallel for
 for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);double x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h},v[3],e=1e-5;p[c]=sphere(x[0],x[1],x[2]);vel(x[0],x[1],x[2],v[0],v[1],v[2]);
   double cc[3]={0,0,0};for(int d=0;d<3;++d){double a[3]={x[0],x[1],x[2]},b[3]={x[0],x[1],x[2]},A[3],B[3];a[d]+=e;b[d]-=e;vel(a[0],a[1],a[2],A[0],A[1],A[2]);vel(b[0],b[1],b[2],B[0],B[1],B[2]);for(int l=0;l<3;++l)cc[l]+=v[d]*(A[l]-B[l])/(2*e);}
   for(int l=0;l<3;++l){V[l][c]=v[l];C[l][c]=cc[l];}}
 Vd a0=indicator(M,p);double vol0=sum(a0);
 Vd co[9];Vd th[10];if(arm=="cubic"){for(auto&v:co)v.resize(n3);for(auto&v:th)v.resize(n3);}
 // time-step law: the solver keeps the Courant number, i.e. equal steps of the pseudo-time (default); LAW=time: equal steps of t
 const bool eqTime=getenv("LAW")&&string(getenv("LAW"))=="time";
 auto S_of=[&](int n){return eqTime?T/pi*sin(pi*n/steps):T/pi*(1-fabs(1-2.*n/steps));};
 auto report=[&](const char*tag,double s){Vd e=exactField(N,s),ai=indicator(M,p),ae=indicator(M,e),aa=indicator(M,p,false),ea=indicator(M,e,false);double v3=h*h*h/V0;double vn=sum(ai),ve=sum(ae);
   // displacement of the interface: |psi - psi_e| / |grad psi_e| over the cells next to the exact interface, L1 and L2, in h
   double d1=0,d2=0;long nI=0;
   #pragma omp parallel for reduction(+:d1,d2,nI)
   for(int k=1;k<N-1;++k)for(int j=1;j<N-1;++j)for(int i=1;i<N-1;++i){size_t c=M.id(i,j,k);double g=0;for(size_t o:{(size_t)1,(size_t)N,(size_t)N*N}){double t=.5*(e[c+o]-e[c-o]);g+=t*t;}g=sqrt(g);if(fabs(e[c])<g){double d=fabs(p[c]-e[c])/g;d1+=d;d2+=d*d;++nI;}}
   printf("%s %-6s N=%d steps=%d | against exact field: shape/Vref %.4e shape/V0 %.4e volErr/Vref %+.4e | volume/V0start: num %.4f exactField %.4f | displacement L1 %.3f L2 %.3f h",tag,label.c_str(),N,steps,L1(ai,ae)/ve,L1(ai,ae)*v3,vn/ve-1,vn/vol0,ve/vol0,d1/nI,sqrt(d2/nI));
   if(haveT&&s>0.1)printf(" | against TRUE fractions, /V0: num %.4f exactField %.4f | anchored plane: num %.4f (vol %.4f) exactField %.4f (vol %.4f)",L1(ai,aT)*v3,L1(ae,aT)*v3,L1(aa,aT)*v3,sum(aa)*v3,L1(ea,aT)*v3,sum(ea)*v3);
   puts("");fflush(stdout);
   if(argc>6)save(dir+"/psi_"+label+"_"+to_string(N)+(s>0.1?"_half":"_end")+".f64",&p[0],8*n3);};
 if(arm=="exact"){p=exactField(N,T/pi);report("T/2",T/pi);return 0;}
 const int w=(arm=="lag5"||arm=="cubic")?2:1;const int W=N+2*w;Vd P((size_t)W*W*W);
 double tm=omp_get_wtime();
 const bool rot=getenv("FRAME")&&string(getenv("FRAME"))=="rot", frame=getenv("FRAME")!=nullptr&&!rot; const double flow=getenv("FLOW")?atof(getenv("FLOW")):1; Vd RD[3]; if(rot)for(auto&r:RD)r.resize(n3); double z1=0,z0=0;   // positions of the frame at the new and the old level of the step (same in x, y, z)
 auto interp=[&](Vd&p,Vd&q,double ds){   // q(x) = fit of p at the departure point of the pseudo-time step ds
  auto pad=[&](const Vd&f,Vd&g){
   #pragma omp parallel for
   for(int k=0;k<W;++k)for(int j=0;j<W;++j)for(int i=0;i<W;++i)g[((size_t)k*W+j)*W+i]=f[M.id(i-w,j-w,k-w)];};
  if(frame){auto w3=[&](int i){return ((i%N)+N)%N;};
   #pragma omp parallel for
   for(int k=0;k<W;++k)for(int j=0;j<W;++j)for(int i=0;i<W;++i)P[((size_t)k*W+j)*W+i]=p[((size_t)w3(k-w)*N+w3(j-w))*N+w3(i-w)];
   // the velocity is a product of functions of one coordinate: tables of sin^2(pi x), sin(2 pi x) and their derivatives
   static Vd q,dq,g,dg; q.resize(N);dq.resize(N);g.resize(N);dg.resize(N);
   for(int i=0;i<N;++i){double x=(i+.5)*h-z1;q[i]=sin(pi*x)*sin(pi*x);dq[i]=pi*sin(2*pi*x);g[i]=sin(2*pi*x);dg[i]=2*pi*cos(2*pi*x);}
   #pragma omp parallel for
   for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);
    double v[3]={2*q[i]*g[j]*g[k],-g[i]*q[j]*g[k],-g[i]*g[j]*q[k]};
    double J[3][3]={{2*dq[i]*g[j]*g[k],2*q[i]*dg[j]*g[k],2*q[i]*g[j]*dg[k]},{-dg[i]*q[j]*g[k],-g[i]*dq[j]*g[k],-g[i]*q[j]*dg[k]},{-dg[i]*g[j]*q[k],-g[i]*dg[j]*q[k],-g[i]*g[j]*dq[k]}};
    for(int l=0;l<3;++l){V[l][c]=v[l];C[l][c]=J[l][0]*v[0]+J[l][1]*v[1]+J[l][2]*v[2];}}}
  else pad(p,P);
  if(rot){ // frame A of arXiv:2611.30464: rotation by z1 (new level) and z0 (old level) about (0.5,0.5); displacement of the departure point in cells
   Vd qz(N),dqz(N),gz(N),dgz(N);for(int k=0;k<N;++k){double x=(k+.5)*h;qz[k]=sin(pi*x)*sin(pi*x);dqz[k]=pi*sin(2*pi*x);gz[k]=sin(2*pi*x);dgz[k]=2*pi*cos(2*pi*x);}
   const double c1=cos(z1),s1=sin(z1),c_0=cos(z0),s0=sin(z0);
   #pragma omp parallel for
   for(int j=0;j<N;++j)for(int i=0;i<N;++i){const double X=(i+.5)*h-.5,Y=(j+.5)*h-.5,y0=c1*X+s1*Y,y1=-s1*X+c1*Y,a=y0+.5,b=y1+.5;
    const double qa=sin(pi*a)*sin(pi*a),da=pi*sin(2*pi*a),ga=sin(2*pi*a),ea=2*pi*cos(2*pi*a),qb=sin(pi*b)*sin(pi*b),db=pi*sin(2*pi*b),gb=sin(2*pi*b),eb=2*pi*cos(2*pi*b);
    for(int k=0;k<N;++k){const size_t c=M.id(i,j,k);const double v[3]={2*qa*gb*gz[k],-ga*qb*gz[k],-ga*gb*qz[k]};
     const double J[3][3]={{2*da*gb*gz[k],2*qa*eb*gz[k],2*qa*gb*dgz[k]},{-ea*qb*gz[k],-ga*db*gz[k],-ga*qb*dgz[k]},{-ea*gb*qz[k],-ga*eb*qz[k],-ga*gb*dqz[k]}};
     double d[3];const double e=flow*ds;for(int l=0;l<3;++l)d[l]=-e*v[l]+.5*e*e*(J[l][0]*v[0]+J[l][1]*v[1]+J[l][2]*v[2]);
     const double p0=y0+d[0],p1=y1+d[1];RD[0][c]=(c_0*p0-s0*p1-X)/h;RD[1][c]=(s0*p0+c_0*p1-Y)/h;RD[2][c]=d[2]/h;}}}
  long o[27];for(int m=0;m<27;++m)o[m]=((long)OF[m][2]*W+OF[m][1])*W+OF[m][0];
  auto foot=[&](size_t c,double*z){if(rot){for(int a=0;a<3;++a)z[a]=RD[a][c];return;}for(int a=0;a<3;++a)z[a]=(-ds*V[a][c]+.5*ds*ds*C[a][c]-(z1-z0))/h;};
  if(arm=="cubic"){ // pass 1: Hessian of the present fit; pass 2: third derivatives = least-squares slopes of the Hessian over the 26 neighbours, symmetrised; pass 3: refit of the data minus the cubic
   #pragma omp parallel for
   for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);const double*u=&P[((size_t)(k+w)*W+j+w)*W+i+w];double d[27];for(int m=0;m<27;++m)d[m]=u[o[m]]-u[0];for(int a=3;a<9;++a){double t=0;for(int m=0;m<27;++m)t+=A9[a][m]*d[m];co[a][c]=t;}}
   // slope of a field f in direction d with the linear rows of the same fit
   #pragma omp parallel for
   for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);double D[3][9]={};for(int m=0;m<27;++m){size_t b=M.id(i+OF[m][0],j+OF[m][1],k+OF[m][2]);for(int d=0;d<3;++d){double t=A9[d][m];if(t!=0)for(int a=3;a<9;++a)D[d][a]+=t*co[a][b];}}
     // H indices: 3 xx,4 yy,5 zz,6 xy,7 xz,8 yz
     th[0][c]=D[0][3];th[1][c]=D[1][4];th[2][c]=D[2][5];th[3][c]=(D[1][3]+2*D[0][6])/3;th[4][c]=(D[2][3]+2*D[0][7])/3;th[5][c]=(D[0][4]+2*D[1][6])/3;th[6][c]=(D[2][4]+2*D[1][8])/3;th[7][c]=(D[0][5]+2*D[2][7])/3;th[8][c]=(D[1][5]+2*D[2][8])/3;th[9][c]=(D[0][8]+D[1][7]+D[2][6])/3;}
  }
  #pragma omp parallel for
  for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){size_t c=M.id(i,j,k);const double*u=&P[((size_t)(k+w)*W+j+w)*W+i+w];double z[3];foot(c,z);double r;
   if(arm=="tensor"||arm=="lag5"){double L[3][5];if(w==1)for(int a=0;a<3;++a){double s=z[a];L[a][0]=.5*s*(s-1);L[a][1]=1-s*s;L[a][2]=.5*s*(s+1);}
     else for(int a=0;a<3;++a){double s=z[a];L[a][0]=(s+1)*s*(s-1)*(s-2)/24;L[a][1]=-(s+2)*s*(s-1)*(s-2)/6;L[a][2]=(s+2)*(s+1)*(s-1)*(s-2)/4;L[a][3]=-(s+2)*(s+1)*s*(s-2)/6;L[a][4]=(s+2)*(s+1)*s*(s-1)/24;}
     r=0;int q=2*w+1;for(int C1=0;C1<q;++C1)for(int B=0;B<q;++B){double t=0;const double*e=u+((long)(C1-w)*W+(B-w))*W-w;for(int A=0;A<q;++A)t+=L[0][A]*e[A];r+=t*L[1][B]*L[2][C1];}}
   else{double b[16];b9(z,b);double d[27];for(int m=0;m<27;++m)d[m]=u[o[m]]-u[0];r=u[0];
     if(arm=="cubic"){double t[10];for(int a=0;a<10;++a)t[a]=th[a][c];auto cub=[&](double x,double y,double y2){return (x*x*x*t[0]+y*y*y*t[1]+y2*y2*y2*t[2])/6+.5*(x*x*y*t[3]+x*x*y2*t[4]+y*y*x*t[5]+y*y*y2*t[6]+y2*y2*x*t[7]+y2*y2*y*t[8])+x*y*y2*t[9];};
       for(int m=0;m<27;++m)d[m]-=cub(OF[m][0],OF[m][1],OF[m][2]);r+=cub(z[0],z[1],z[2]);}
     for(int m=0;m<27;++m){double g=0;for(int a=0;a<NB;++a)g+=b[a]*A9[a][m];r+=g*d[m];}}
   q[c]=r;}
 };
 const bool startHalf=getenv("START")&&string(getenv("START"))=="half"; // start at T/2 from the exact field
 if(startHalf)p=exactField(N,T/pi);
 Vd f1,f2;if(bf){f1.resize(n3);f2.resize(n3);}
 for(int n=startHalf?steps/2+1:1;n<=steps;++n){double ds=S_of(n)-S_of(n-1);const double a=frame?double(n-1)/steps:rot?2*pi*(n-1)/steps:0,b=frame?double(n)/steps:rot?2*pi*n/steps:0;z0=a;z1=b;
  if(bf){interp(p,f1,ds);z1=a;z0=b;interp(f1,f2,-ds);z1=b;z0=a;
   #pragma omp parallel for
   for(size_t c=0;c<n3;++c)f1[c]=p[c]+.5*(p[c]-f2[c]);
   interp(f1,q,ds);}
  else interp(p,q,ds);
  p.swap(q);
  if(n==steps/2&&!frame&&!rot)report("T/2",T/pi);
  if(n==steps/2&&rot){Vd r(p);for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i)p[M.id(i,j,k)]=r[M.id(N-1-i,N-1-j,k)];report("T/2",flow?T/pi:0);p=r;} // rotated by pi: back into the frame of the flow, cell centre on cell centre
if(n==steps)report("T  ",0);}
 printf("time %.1f s on %d threads\n",omp_get_wtime()-tm,omp_get_max_threads());}
