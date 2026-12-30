// one_step_check.cpp: the error of ONE step of the exact field against its cubic Taylor term (STATUS 11.49 item 182).
//   one_step_check N t [DIV [DIV2]]     the reversed 3D deformation flow, the step that ends at the time t
//   one_step_check control              the two controls
// The step: psi^1_c = P_c(x_p), P_c the fit of the method in the arrival cell c (27 cells, weights 1/d^2, anchored at the
// cell value), x_p the exact departure point. psi is constant on a path, so the error of the step is
//   e1 = P_c(x_p) - g(x_p),   g = the exact psi at t - dt.
// The cubic term: g = quadratic + c + ..., c(d) = (1/6) T d d d, T the third derivatives of g at the cell centre;
//   e3 = F[c](xi) - c(xi),   xi = (x_p - x_c)/h,   F = the same fit applied to the values of c at the 26 neighbours.
// T, the gradient and the Hessian of g at x_c: an unweighted least-squares fit of a full cubic (20 coefficients) to g on
// 5 x 5 x 5 points with the spacing h/DIV about x_c (DIV = 8: the points lie within h/4 of the centre). DIV2 repeats it.
// The linear arm: the anchored linear least-squares fit on the same 26 neighbours and weights.
// The time step: the solver adjusts dt to the Courant number 0.3 (sum over the directions of |u_l| dt / h, largest cell).
// Here dt is the value for which the largest sum of |xi_l| of the step that ends at t is 0.3 (bisection, 40^3 points).
// A cut cell: the exact psi at t has both signs on the 8 corners and the centre of the cell.
// The sheet thickness of a cut cell: the length of the liquid interval on the line through x_c along grad g
// (steps of h/16, search up to 9 h; no end found: class 'above 8').
// NOT PRE-REGISTERED, added after the first run: (1) the row '4 or more' (the classes '4 to 8' and 'above 8' together, the
// set of the criterion C1); (2) a second thickness, on the line along the eigenvector of the largest |eigenvalue| of the
// Hessian of g ('H:' rows). Reason: at the middle surface of a sheet grad g is tangential to the sheet, so the line along
// grad g measures the length of the sheet and puts such a cell into the class 'above 8'.
#include <cstdio>
#include <cmath>
#include <vector>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <functional>
using namespace std; typedef double D; const D pi=M_PI,T=3,R=.15;
static void u0(const D*x,D*u){D a=x[0],b=x[1],c=x[2];u[0]=2*pow(sin(pi*a),2)*sin(2*pi*b)*sin(2*pi*c);u[1]=-sin(2*pi*a)*pow(sin(pi*b),2)*sin(2*pi*c);u[2]=-sin(2*pi*a)*sin(2*pi*b)*pow(sin(pi*c),2);}
static void U(D t,const D*x,D*u){u0(x,u);D q=cos(pi*t/T);for(int i=0;i<3;++i)u[i]*=q;}
static void rk(D t,D dt,D*x){D a[3],b[3],c[3],d[3],y[3];U(t,x,a);for(int i=0;i<3;++i)y[i]=x[i]+.5*dt*a[i];U(t+.5*dt,y,b);for(int i=0;i<3;++i)y[i]=x[i]+.5*dt*b[i];U(t+.5*dt,y,c);for(int i=0;i<3;++i)y[i]=x[i]+dt*c[i];U(t+dt,y,d);for(int i=0;i<3;++i)x[i]+=dt/6*(a[i]+2*b[i]+2*c[i]+d[i]);}
static D psi0(const D*x){D r=0;for(int i=0;i<3;++i)r+=pow(x[i]-.35,2);return (r-R*R)/(2*R);}
static void back(D t1,D t0,D*x){int m=max(1,(int)ceil((t1-t0)/.01));D s=(t1-t0)/m;for(int k=0;k<m;++k)rk(t1-k*s,-s,x);}   // the path from t1 back to t0
static D exact(D t,const D*x0){D x[3]={x0[0],x0[1],x0[2]};back(t,0,x);return psi0(x);}
static void B9(const D*z,D*b){b[0]=z[0];b[1]=z[1];b[2]=z[2];b[3]=z[0]*z[0];b[4]=z[1]*z[1];b[5]=z[2]*z[2];b[6]=z[0]*z[1];b[7]=z[1]*z[2];b[8]=z[0]*z[2];}
static void B20(const D*z,D*b){D x=z[0],y=z[1],w=z[2];b[0]=1;b[1]=x;b[2]=y;b[3]=w;b[4]=x*x;b[5]=y*y;b[6]=w*w;b[7]=x*y;b[8]=y*w;b[9]=x*w;
 b[10]=x*x*x;b[11]=y*y*y;b[12]=w*w*w;b[13]=x*x*y;b[14]=x*x*w;b[15]=x*y*y;b[16]=y*y*w;b[17]=x*w*w;b[18]=y*w*w;b[19]=x*y*w;}
static int O[26][3];static D A[9][35],AL[3][26],P20[20][125];
static void operators(){int m=0;for(int k=-1;k<2;++k)for(int j=-1;j<2;++j)for(int i=-1;i<2;++i)if(i||j||k){O[m][0]=i;O[m][1]=j;O[m][2]=k;++m;}
 memset(A,0,sizeof A);D S[3][29]={};
 for(m=0;m<26;++m){D z[3]={(D)O[m][0],(D)O[m][1],(D)O[m][2]},b[9];B9(z,b);D w=1/(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);
  for(int a=0;a<9;++a){for(int e=0;e<9;++e)A[a][e]+=w*b[a]*b[e];A[a][9+m]=w*b[a];}
  for(int a=0;a<3;++a){for(int e=0;e<3;++e)S[a][e]+=w*z[a]*z[e];S[a][3+m]=w*z[a];}}
 for(int a=0;a<9;++a){D f=A[a][a];for(int e=0;e<35;++e)A[a][e]/=f;for(int r=0;r<9;++r)if(r!=a){D g=A[r][a];for(int e=0;e<35;++e)A[r][e]-=g*A[a][e];}}
 for(int a=0;a<3;++a){D f=S[a][a];for(int e=0;e<29;++e)S[a][e]/=f;for(int r=0;r<3;++r)if(r!=a){D g=S[r][a];for(int e=0;e<29;++e)S[r][e]-=g*S[a][e];}}
 for(int a=0;a<3;++a)for(m=0;m<26;++m)AL[a][m]=S[a][3+m];
 static D M[20][145];memset(M,0,sizeof M);int s=0;                                  // the cubic of 125 points, coordinates -2..2
 for(int k=-2;k<3;++k)for(int j=-2;j<3;++j)for(int i=-2;i<3;++i,++s){D z[3]={(D)i,(D)j,(D)k},b[20];B20(z,b);for(int a=0;a<20;++a){for(int e=0;e<20;++e)M[a][e]+=b[a]*b[e];M[a][20+s]=b[a];}}
 for(int a=0;a<20;++a){int p=a;for(int r=a+1;r<20;++r)if(fabs(M[r][a])>fabs(M[p][a]))p=r;if(p!=a)for(int e=0;e<145;++e)swap(M[a][e],M[p][e]);
  D f=M[a][a];for(int e=0;e<145;++e)M[a][e]/=f;for(int r=0;r<20;++r)if(r!=a){D g=M[r][a];for(int e=0;e<145;++e)M[r][e]-=g*M[a][e];}}
 for(int a=0;a<20;++a)for(s=0;s<125;++s)P20[a][s]=M[a][20+s];}
typedef function<D(const D*)> Field;
// the local cubic of g about xc in CELL units: gr (gradient times h), cc (the 10 cubic coefficients times h^3)
static void cubic(const Field&g,const D*xc,D h,int div,D*gr,D*cc,D*hs=nullptr){D v[125],c[20]={};int s=0;D de=h/div;
 for(int k=-2;k<3;++k)for(int j=-2;j<3;++j)for(int i=-2;i<3;++i,++s){D x[3]={xc[0]+i*de,xc[1]+j*de,xc[2]+k*de};v[s]=g(x);}
 for(int a=0;a<20;++a)for(s=0;s<125;++s)c[a]+=P20[a][s]*v[s];
 for(int l=0;l<3;++l)gr[l]=c[1+l]*div;for(int q=0;q<10;++q)cc[q]=c[10+q]*div*div*div;if(hs)for(int q=0;q<6;++q)hs[q]=c[4+q]*div*div;}
static D cub(const D*cc,const D*z){D b[20];B20(z,b);D r=0;for(int q=0;q<10;++q)r+=cc[q]*b[10+q];return r;}
struct Cell{D e1,e3,e3b,el,gm,th;int cls,cls2;};
// one cell: the values f0 and f[26] of g at the centre and the neighbours, the offset xi, g at the departure point
static Cell one(const Field&g,const D*xc,D h,const D*f,D f0,const D*xi,D gp,int div,int div2){Cell r;D b[9];B9(xi,b);D wq[26];
 for(int m=0;m<26;++m){wq[m]=0;for(int a=0;a<9;++a)wq[m]+=b[a]*A[a][9+m];}
 D q=f0,l=f0;for(int m=0;m<26;++m){q+=wq[m]*(f[m]-f0);for(int a=0;a<3;++a)l+=xi[a]*AL[a][m]*(f[m]-f0);}
 r.e1=q-gp;r.el=l-gp;D gr[3],cc[10];cubic(g,xc,h,div,gr,cc);
 auto e3=[&](const D*c){D s=-cub(c,xi);for(int m=0;m<26;++m){D z[3]={(D)O[m][0],(D)O[m][1],(D)O[m][2]};s+=wq[m]*cub(c,z);}return s;};
 r.e3=e3(cc);r.e3b=r.e3;if(div2){D g2[3],c2[10];cubic(g,xc,h,div2,g2,c2);r.e3b=e3(c2);}
 r.gm=sqrt(gr[0]*gr[0]+gr[1]*gr[1]+gr[2]*gr[2]);r.th=-1;r.cls=4;r.cls2=4;
 auto classify=[&](const D*n,D&th){int cl=4;th=-1;D ds=h/16,cap=9*h;auto at=[&](D s){D x[3]={xc[0]+s*n[0],xc[1]+s*n[1],xc[2]+s*n[2]};return g(x);};
  D s1=0,s2=-1;bool in=f0<0,ok=in;
  if(in){D sp=-1;for(D s=ds;s<=cap;s+=ds)if(at(s)>=0){sp=s;break;}for(D s=ds;s<=cap;s+=ds)if(at(-s)>=0){s2=s;break;}if(sp<0||s2<0)cl=3;else th=(sp+s2)/h;}
  else{for(D s=ds;s<=2*h;s+=ds)if(at(-s)<0){s1=s;ok=true;break;}if(ok){for(D s=s1+ds;s<=s1+cap;s+=ds)if(at(-s)>=0){s2=s;break;}if(s2<0)cl=3;else th=(s2-s1)/h;}}
  if(th>=0)cl=th<2?0:th<4?1:th<8?2:3;return cl;};
 if(r.gm>0){D n[3]={gr[0]/r.gm,gr[1]/r.gm,gr[2]/r.gm};r.cls=classify(n,r.th);
  D hs[6],g2[3],c2[10];cubic(g,xc,h,div,g2,c2,hs);D H[3][3]={{2*hs[0],hs[3],hs[5]},{hs[3],2*hs[1],hs[4]},{hs[5],hs[4],2*hs[2]}},w[3]={.57,.61,.55};
  for(int it=0;it<200;++it){D y[3]={},z[3]={};for(int a=0;a<3;++a)for(int e=0;e<3;++e)y[a]+=H[a][e]*w[e];for(int a=0;a<3;++a)for(int e=0;e<3;++e)z[a]+=H[a][e]*y[e];D m=sqrt(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);if(m<=0)break;for(int a=0;a<3;++a)w[a]=z[a]/m;}
  D sg=w[0]*gr[0]+w[1]*gr[1]+w[2]*gr[2];if(sg<0)for(D&x:w)x=-x;D th2;r.cls2=classify(w,th2);}
 return r;}
static void report(const char*tag,vector<Cell>&c,bool second){const char*nm[12]={"below 2","2 to 4","4 to 8","above 8","no liquid found","all cut cells","4 or more","H: below 2","H: 2 to 4","H: 4 to 8","H: above 8","H: no liquid"};
 for(int k=0;k<12;++k){D s1=0,sd=0,sl=0,sb=0,s3=0;vector<D>dq,dl;for(auto&x:c)if(k==5||(k<5&&x.cls==k)||(k==6&&(x.cls==2||x.cls==3))||(k>6&&x.cls2==k-7)){s1+=fabs(x.e1);sd+=fabs(x.e1-x.e3);sl+=fabs(x.el);sb+=fabs(x.e3-x.e3b);s3+=fabs(x.e3);if(x.gm>0){dq.push_back(fabs(x.e1)/x.gm);dl.push_back(fabs(x.el)/x.gm);}}
  size_t n=dq.size();if(!n){printf("%s | %-15s | cells %7d\n",tag,nm[k],0);continue;}auto mean=[&](vector<D>&v){D s=0;for(D x:v)s+=x;return s/v.size();};auto med=[&](vector<D>&v){nth_element(v.begin(),v.begin()+v.size()/2,v.end());return v[v.size()/2];};
  D mq=mean(dq),ml=mean(dl);D eq=med(dq),el=med(dl);
  printf("%s | %-15s | cells %7zu | cubic term explains %6.3f | step displacement, quadratic fit: mean %.3e median %.3e h | linear fit: mean %.3e median %.3e h | sum|e1| linear/quadratic %7.2f",tag,nm[k],n,1-sd/s1,mq,eq,ml,el,sl/s1);
  if(second)printf(" | sum|e3(DIV) - e3(DIV2)|/sum|e3| %.1e",sb/s3);printf("\n");}fflush(stdout);}
int main(int c,char**v){operators();
 if(c>1&&!strcmp(v[1],"control")){int N=16;D h=1./N,xi[3]={.3,-.2,.1};
  D k3[10]={3.1,-2.3,1.7,.9,-4.2,2.6,-1.1,3.3,.4,-2.8};
  Field quad=[](const D*x){return psi0(x);};
  Field cubf=[&](const D*x){D z[3]={x[0]-.41,x[1]-.52,x[2]-.47},b[20];B20(z,b);D r=psi0(x);for(int q=0;q<10;++q)r+=40*k3[q]*b[10+q];return r;};
  for(int a=0;a<2;++a){const Field&g=a?cubf:quad;D m1=0,m13=0,mf=0;
   for(int k=2;k<N-2;++k)for(int j=2;j<N-2;++j)for(int i=2;i<N-2;++i){D xc[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h},f[26],xp[3];for(int m=0;m<26;++m){D x[3]={xc[0]+O[m][0]*h,xc[1]+O[m][1]*h,xc[2]+O[m][2]*h};f[m]=g(x);}
    for(int l=0;l<3;++l)xp[l]=xc[l]+xi[l]*h;D f0=g(xc);Cell r=one(g,xc,h,f,f0,xi,g(xp),8,0);m1=max(m1,fabs(r.e1));m13=max(m13,fabs(r.e1-r.e3));mf=max(mf,fabs(f0));}
   printf("control %s field, N 16, offset (0.3 -0.2 0.1) cells: largest |e1| %.2e, largest |e1 - e3| %.2e, largest |psi| %.2e\n",a?"quadratic + cubic":"quadratic (rigid translation)",m1,m13,mf);}
  return 0;}
 int N=atoi(v[1]);D t=atof(v[2]);int div=c>3?atoi(v[3]):8,div2=c>4?atoi(v[4]):0;D h=1./N;
 // dt: the largest sum of |xi_l| over 40^3 points is 0.3
 auto co=[&](D dt){D m=0;
  #pragma omp parallel for reduction(max:m) collapse(2)
  for(int k=0;k<40;++k)for(int j=0;j<40;++j)for(int i=0;i<40;++i){D x[3]={(i+.5)/40,(j+.5)/40,(k+.5)/40},y[3]={x[0],x[1],x[2]};back(t,t-dt,y);m=max(m,(fabs(y[0]-x[0])+fabs(y[1]-x[1])+fabs(y[2]-x[2]))/h);}return m;};
 D lo=0,hi=.2;for(int it=0;it<40;++it){D md=.5*(lo+hi);if(co(md)<.3)lo=md;else hi=md;}D dt=.5*(lo+hi),t0=t-dt;
 Field g=[&](const D*x){return exact(t0,x);};
 size_t L=N+1;vector<D>G((size_t)N*N*N),E(L*L*L),Ec((size_t)N*N*N);
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){D x[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h};G[((size_t)k*N+j)*N+i]=exact(t0,x);Ec[((size_t)k*N+j)*N+i]=exact(t,x);}
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<=N;++k)for(int j=0;j<=N;++j)for(int i=0;i<=N;++i){D x[3]={i*h,j*h,k*h};E[((size_t)k*L+j)*L+i]=exact(t,x);}
 vector<int>cut;for(int k=1;k<N-1;++k)for(int j=1;j<N-1;++j)for(int i=1;i<N-1;++i){D lo2=Ec[((size_t)k*N+j)*N+i],hi2=lo2;for(int a=0;a<8;++a){D e=E[((size_t)(k+(a>>2&1))*L+j+(a>>1&1))*L+i+(a&1)];lo2=min(lo2,e);hi2=max(hi2,e);}if(lo2<0&&hi2>=0)cut.push_back((k*N+j)*N+i);}
 vector<Cell>res(cut.size());D ximax=0;
 #pragma omp parallel for schedule(dynamic,16) reduction(max:ximax)
 for(size_t q=0;q<cut.size();++q){int I=cut[q],i=I%N,j=I/N%N,k=I/N/N;D xc[3]={(i+.5)*h,(j+.5)*h,(k+.5)*h},f[26],xp[3]={xc[0],xc[1],xc[2]},xi[3];
  for(int m=0;m<26;++m)f[m]=G[((size_t)(k+O[m][2])*N+j+O[m][1])*N+i+O[m][0]];back(t,t0,xp);for(int l=0;l<3;++l){xi[l]=(xp[l]-xc[l])/h;ximax=max(ximax,fabs(xi[l]));}
  res[q]=one(g,xc,h,f,G[I],xi,g(xp),div,div2);}
 char tag[200];snprintf(tag,200,"N %3d t %.4f dt %.5f",N,t,dt);printf("%s: largest Courant number of the step %.3f, largest |xi_l| %.3f, cut cells %zu, spacing of the cubic h/%d%s\n",tag,co(dt),ximax,cut.size(),div,div2?" and the second spacing":"");
 report(tag,res,div2>0);}
