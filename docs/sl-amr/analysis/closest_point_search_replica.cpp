// STATUS 11.49 item 93: replica of interfaceCellQuadricLocator::locate on one rank, for a drop with a 10 % mode 2 shape: counts and variants.
// g++ -O3 -std=c++17 closest_point_search_replica.cpp -o s; run mode 0 first (it writes the reference), for example: ./s 0 13.33; ./s 13 13.33
// mode = sum of: 1 Newton, 2 pruning, 4 the rule of the radius of curvature, 8 only the cells with a change offer their quadratic,
// 16 (with 4) the rule of the focal points. Third argument (item 95): half axis c in cells of a flat ellipsoid R, R, c: ./s 0 16 5
#include <cstdio>
#include <vector>
#include <cmath>
#include <chrono>
#include <cstring>
#include <algorithm>
using namespace std; typedef double D;
struct V{D x,y,z;}; V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};} V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};}
V operator*(D s,V a){return{s*a.x,s*a.y,s*a.z};} D dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;} D mag(V a){return sqrt(dot(a,a));}
V cr(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct S{D a,b,c,d,e,f;}; V mul(S h,V v){return{h.a*v.x+h.b*v.y+h.c*v.z,h.b*v.x+h.d*v.y+h.e*v.z,h.c*v.x+h.e*v.y+h.f*v.z};}
const D h=1,VS=1e-300; long nSolve=0,nIt=0,n200=0,nFail=0; long nFar=0;bool rule=false,sgn=false;
bool check(V a,D ps,V g,S H,V d){V gr=g+mul(H,d);D P=ps+dot(g,d)+.5*dot(d,mul(H,d));bool s=fabs(P)<1e-10*h*mag(g);
 bool n=mag(d-a)<1e-12*h||mag(cr(d-a,gr))<1e-8*mag(d-a)*mag(gr);return s&&n;}
bool foot0(V a,D ps,V g,S H,V&d){d=a;int it=0;for(;it<200;++it){V gr=g+mul(H,d);D P=ps+dot(g,d)+.5*dot(d,mul(H,d));D g2=dot(gr,gr);
 if(g2<VS){nIt+=it;return false;}V dn=d-(P/g2)*gr;V gn=g+mul(H,dn);dn=a+(dot(dn-a,gn)/max(dot(gn,gn),VS))*gn;D st=mag(dn-d);d=dn;if(st<1e-14*h)break;}
 nIt+=it+1;if(it==200)++n200;bool ok=check(a,ps,g,H,d);if(!ok)++nFail;return ok;}
// Newton on d(l)=(I+lH)^-1(a-l g), P(d(l))=0; two steps of the old iteration first, so that it follows the same branch
bool foot1(V a,D ps,V g,S H,V&d){d=a;int it=0;D l=0;for(int k=0;k<2;++k,++it){V gr=g+mul(H,d);D P=ps+dot(g,d)+.5*dot(d,mul(H,d));D g2=dot(gr,gr);if(g2<VS)return false;
 V dn=d-(P/g2)*gr;V gn=g+mul(H,dn);l=-dot(dn-a,gn)/max(dot(gn,gn),VS);d=a-l*gn;}
 bool conv=false;for(int k=0;k<20;++k,++it){S M{1+l*H.a,l*H.b,l*H.c,1+l*H.d,l*H.e,1+l*H.f};V r=a-l*g;D c0=M.d*M.f-M.e*M.e,c1=M.c*M.e-M.b*M.f,c2=M.b*M.e-M.c*M.d;D det=M.a*c0+M.b*c1+M.c*c2;
  if(!(det>1e-3))break;S I{c0/det,c1/det,c2/det,(M.a*M.f-M.c*M.c)/det,(M.b*M.c-M.a*M.e)/det,(M.a*M.d-M.b*M.b)/det};d=mul(I,r);V gr=g+mul(H,d);D P=ps+dot(g,d)+.5*dot(d,mul(H,d));
  D dl=P/dot(gr,mul(I,gr));l+=dl;if(fabs(dl)*mag(gr)<1e-14*h){conv=true;break;}}
 nIt+=it;if(!(conv&&check(a,ps,g,H,d))){++nFail;return false;}
 if(!rule)return true;V n=g+mul(H,d);D gm=mag(n);n=(1/gm)*n;V t=fabs(n.x)<.6?V{1,0,0}:V{0,1,0};t=t-dot(t,n)*n;t=(1/mag(t))*t;V b=cr(n,t);
 D p=dot(t,mul(H,t)),q=dot(b,mul(H,b)),r=dot(t,mul(H,b));D e=.5*fabs(p+q)+sqrt(.25*(p-q)*(p-q)+r*r);if(sgn){D e1=.5*(p+q)+sqrt(.25*(p-q)*(p-q)+r*r),e2=p+q-e1;if(1+l*e1<=0||1+l*e2<=0){++nFar;return false;}return true;}if(fabs(l)*e>=1){++nFar;return false;}return true;}
int main(int c,char**v){
int mode=atoi(v[1]);rule=mode&4;sgn=mode&16;D R0=atof(v[2]);int m=int(R0*3);if(m*2>84)m=42;int N=2*m;int nc=N*N*N;auto id=[&](int i,int j,int k){return i+N*(j+N*k);};
 D A=R0,cc=c>3?atof(v[3]):0;auto psi=[&](V x){if(cc>0)return .5*cc*((x.x*x.x+x.y*x.y)/A/A+x.z*x.z/cc/cc-1);D r=mag(x)+1e-30;D cz=x.z/r;D R=R0*(1+.1*.5*(3*cz*cz-1));return (r*r-R*R)/(2*R0);};
 vector<V>C(nc);vector<D>ps(nc);for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){V x{i-m+.5+.13,j-m+.5-.21,k-m+.5+.07};C[id(i,j,k)]=x;ps[id(i,j,k)]=psi(x);}
 vector<char>src(nc,0);int st[3]={1,N,N*N};vector<pair<int,int>>F;for(int k=0;k<N;++k)for(int j=0;j<N;++j)for(int i=0;i<N;++i){int a=id(i,j,k);int q[3]={i,j,k};for(int s=0;s<3;++s)if(q[s]<N-1){F.push_back({a,a+st[s]});if(ps[a]*ps[a+st[s]]<=0)src[a]=src[a+st[s]]=1;}}
 vector<int>ss(nc,-1),so,stt(nc,0);vector<vector<int>>T(nc);vector<D>cur(nc,1e300);vector<V>xp(nc),G(nc);vector<S>HH(nc);vector<D>dm(nc,0);int ns=0;
 for(int a=0;a<nc;++a)if(src[a]){++ns;V x=C[a];D e=1;auto p=[&](D i,D j,D k){return psi(x+V{i,j,k});};G[a]={(p(e,0,0)-p(-e,0,0))/2,(p(0,e,0)-p(0,-e,0))/2,(p(0,0,e)-p(0,0,-e))/2};D z=ps[a];
  HH[a]={p(e,0,0)-2*z+p(-e,0,0),(p(e,e,0)-p(e,-e,0)-p(-e,e,0)+p(-e,-e,0))/4,(p(e,0,e)-p(e,0,-e)-p(-e,0,e)+p(-e,0,-e))/4,p(0,e,0)-2*z+p(0,-e,0),(p(0,e,e)-p(0,e,-e)-p(0,-e,e)+p(0,-e,-e))/4,p(0,0,e)-2*z+p(0,0,-e)};}
 long offered=0,pruned=0;auto t0=chrono::steady_clock::now();
 auto tr=[&](int a,int s){++offered;for(int t:T[a])if(t==s)return false;T[a].push_back(s);
  if((mode&2)&&stt[a]==1&&dm[s]>cur[a]+1e-9){++pruned;return false;}
  ++nSolve;V aa=C[a]-C[s],d;bool ok=(mode&1)?foot1(aa,ps[s],G[s],HH[s],d):foot0(aa,ps[s],G[s],HH[s],d);if(!ok){if(!stt[a])stt[a]=3;return false;}
  D mm=mag(d);if(mm>=2*h){if(stt[a]==0||stt[a]==3)stt[a]=4;return false;}
  bool tie=fabs(mm-cur[a])<=1e-12&&stt[a]==1;bool fi=false;if(tie){V x=C[s],y=C[ss[a]];fi=x.x<y.x-1e-9||(fabs(x.x-y.x)<=1e-9&&(x.y<y.y-1e-9||(fabs(x.y-y.y)<=1e-9&&x.z<y.z-1e-9)));}
  if(mm<cur[a]-1e-12||fi){cur[a]=mm;xp[a]=C[s]+d;stt[a]=1;ss[a]=s;return true;}return false;};
 if(mode&2)for(int a=0;a<nc;++a)if(src[a]){V d;if(foot0({0,0,0},ps[a],G[a],HH[a],d))dm[a]=mag(d);}
 vector<int>nwl;vector<char>on(F.size(),0);vector<vector<int>>cf(nc);for(int q=0;q<(int)F.size();++q){cf[F[q].first].push_back(q);cf[F[q].second].push_back(q);}t0=chrono::steady_clock::now();
 int sw=0;for(;sw<100;++sw){so=ss;long ch=0;if(!sw){for(int a=0;a<nc;++a)if(src[a]&&tr(a,a)){++ch;nwl.push_back(a);}}else if(!(mode&8)){for(auto&f:F){if(so[f.second]>=0&&tr(f.first,so[f.second]))++ch;if(so[f.first]>=0&&tr(f.second,so[f.first]))++ch;}}
 else{vector<int>fs;vector<char>nw(nc,0);for(int a:nwl){nw[a]=1;for(int q:cf[a])if(!on[q]){on[q]=1;fs.push_back(q);}}sort(fs.begin(),fs.end());nwl.clear();
  for(int q:fs){on[q]=0;auto f=F[q];if(nw[f.second]&&tr(f.first,so[f.second])){++ch;nwl.push_back(f.first);}if(nw[f.first]&&tr(f.second,so[f.first])){++ch;nwl.push_back(f.second);}}
  sort(nwl.begin(),nwl.end());nwl.erase(unique(nwl.begin(),nwl.end()),nwl.end());}
 if(!ch&&sw)break;}
 D t=chrono::duration<D>(chrono::steady_clock::now()-t0).count();int nb=0,b3=0,b4=0;for(int x:stt){nb+=x==1;b3+=x==3;b4+=x==4;}
 printf("mode %d R/h %.1f cells %d src %d band %d noconv %d trust %d sweeps %d | offered %ld solves %ld (%.1f per band cell) pruned %ld | iterations %.1f per solve, at the limit 200: %.1f %%, failed %.1f %% | beyond the radius %ld | %.2f s\n",mode,R0,nc,ns,nb,b3,b4,sw+1,offered,nSolve,D(nSolve)/nb,pruned,D(nIt)/nSolve,100.*n200/nSolve,100.*nFail/nSolve,nFar,t);
 {// distance of every cell to the ellipsoid by a fine scan in the meridian plane; share without a point per layer, near the rim and elsewhere
  long n[2][9]={},m0[2][9]={};if(cc>0)for(int a=0;a<nc;++a){D rr=hypot(C[a].x,C[a].y),z=C[a].z;D b=1e9,bt=0;for(int k=0;k<=720;++k){D t=-M_PI/2+M_PI*k/720;D q=hypot(rr-A*cos(t),z-cc*sin(t));if(q<b){b=q;bt=t;}}
   int L=int(b);if(L>8)continue;int rim=fabs(A*cos(bt))>A*.93;++n[rim][L];m0[rim][L]+=stt[a]!=1;}
  if(cc>0)for(int q=1;q>=0;--q){printf("   cells without a point, %s, distance 0-1,1-2,... cells:",q?"at the rim ":"elsewhere  ");for(int L=0;L<9;++L)printf(" %.0f%%",100.*m0[q][L]/max(1l,n[q][L]));printf("\n");}}
 char fn[40];sprintf(fn,"out%d_%d.bin",mode,int(R0));FILE*o=fopen(fn,"wb");fwrite(ss.data(),4,nc,o);fwrite(stt.data(),4,nc,o);fwrite(xp.data(),24,nc,o);fclose(o);
 if(mode){sprintf(fn,"out0_%d.bin",int(R0));o=fopen(fn,"rb");if(o){vector<int>s2(nc),t2(nc);vector<V>x2(nc);size_t r=fread(s2.data(),4,nc,o);r+=fread(t2.data(),4,nc,o);r+=fread(x2.data(),24,nc,o);long ds=0,dt=0,db=0;D dx=0;for(int a=0;a<nc;++a){ds+=s2[a]!=ss[a];dt+=t2[a]!=stt[a];if(stt[a]==1&&t2[a]==1){db+=memcmp(&x2[a],&xp[a],24)!=0;dx=max(dx,mag(x2[a]-xp[a]));}}printf("   against mode 0: other source %ld, other status %ld, points with other bits %ld, largest distance %.1e h\n",ds,dt,db,dx);int only0=0,only1=0;long far6=0,n6=0;D mx=0;for(int a=0;a<nc;++a){only0+=t2[a]==1&&stt[a]!=1;only1+=t2[a]!=1&&stt[a]==1;if(t2[a]==1&&stt[a]==1&&mag(x2[a]-C[a])<6){++n6;far6+=mag(x2[a]-xp[a])>1e-10;mx=max(mx,mag(x2[a]-xp[a]));}}printf("   only in old band %d, only in new band %d | within 6 h of the interface: %ld cells, %ld moved by more than 1e-10 h, largest %.1e h\n",only0,only1,n6,far6,mx);}}
}
