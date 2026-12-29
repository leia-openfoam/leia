// Kernel cost: present fit at every target against nodal fits + blend.
// Same operations as tangentialInterfaceFit::build after item 148 (box lists).
#include <algorithm>
#include <cstdio>
#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <random>
#include <chrono>
using namespace std; typedef array<double,3> V; typedef array<int,3> B3;
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
struct Cand{vector<int> id; vector<double> x,y,z;};
struct Boxes{ double r; map<B3,vector<int>> b; map<B3,Cand> l; const vector<V>&X;
 Boxes(const vector<V>&X_,double r_):r(r_),X(X_){for(size_t i=0;i<X.size();++i)b[of(X[i])].push_back(i);}
 B3 of(const V&p){return {(int)floor(p[0]/r),(int)floor(p[1]/r),(int)floor(p[2]/r)};}
 const Cand& around(const V&p){B3 k=of(p);auto it=l.find(k);if(it!=l.end())return it->second;Cand&c=l[k];
  for(int a=-1;a<2;++a)for(int e=-1;e<2;++e)for(int g=-1;g<2;++g){auto q=b.find({k[0]+a,k[1]+e,k[2]+g});if(q!=b.end())for(int i:q->second){c.id.push_back(i);c.x.push_back(X[i][0]);c.y.push_back(X[i][1]);c.z.push_back(X[i][2]);}}
  return c;}};
struct Node{V t1,t2; int s,e;};
// rows: nr = 1 (value only) or 6 (all coefficients)
void fit(const V&p,Boxes&bx,const vector<V>&N,double rho,int nr,vector<int>&ri,vector<double>&rw,Node&nd){
 const Cand&c=bx.around(p);int n=c.id.size();static vector<double>D;if((int)D.size()<n)D.resize(n);
 for(int i=0;i<n;++i){double dx=c.x[i]-p[0],dy=c.y[i]-p[1],dz=c.z[i]-p[2];D[i]=(dx*dx+dy*dy+dz*dz)/(rho*rho);}
 static vector<int>nr_;static vector<double>om;static vector<array<double,6>>B;nr_.clear();om.clear();B.clear();V m{0,0,0};
 for(int i=0;i<n;++i)if(D[i]<1){int j=c.id[i];double q=(1-D[i])*(1-D[i]);nr_.push_back(j);om.push_back(q*sqrt(N[j][0]*N[j][0]+N[j][1]*N[j][1]+N[j][2]*N[j][2]));for(int k=0;k<3;++k)m[k]+=q*N[j][k];}
 double a=sqrt(m[0]*m[0]+m[1]*m[1]+m[2]*m[2]);for(double&x:m)x/=a;int k=0;for(int q=1;q<3;++q)if(fabs(m[q])<fabs(m[k]))k=q;
 V t{0,0,0};t[k]=1;double tn=m[k];for(int q=0;q<3;++q)t[q]-=tn*m[q];a=sqrt(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]);for(double&x:t)x/=a;
 V u{m[1]*t[2]-m[2]*t[1],m[2]*t[0]-m[0]*t[2],m[0]*t[1]-m[1]*t[0]};nd.t1=t;nd.t2=u;
 double M[6][6]={};for(size_t q=0;q<nr_.size();++q){const V&x=bx.X[nr_[q]];double y0=(x[0]-p[0])/rho,y1=(x[1]-p[1])/rho,y2=(x[2]-p[2])/rho;double s=y0*t[0]+y1*t[1]+y2*t[2],r=y0*u[0]+y1*u[1]+y2*u[2];B.push_back({1,s,r,s*s,s*r,r*r});for(int i=0;i<6;++i){double w=om[q]*B[q][i];for(int j=0;j<=i;++j)M[i][j]+=w*B[q][j];}}
 double L[6][6];for(int i=0;i<6;++i)for(int j=0;j<=i;++j){double v=M[i][j];for(int q=0;q<j;++q)v-=L[i][q]*L[j][q];L[i][j]=(i==j)?sqrt(v):v/L[j][j];}
 double Z[6][6];for(int r=0;r<nr;++r){double y[6];for(int i=0;i<6;++i){y[i]=(i==r);for(int q=0;q<i;++q)y[i]-=L[i][q]*y[q];y[i]/=L[i][i];}for(int i=5;i>=0;--i){double v=y[i];for(int q=i+1;q<6;++q)v-=L[q][i]*Z[r][q];Z[r][i]=v/L[i][i];}}
 nd.s=ri.size();for(size_t q=0;q<nr_.size();++q){ri.push_back(nr_[q]);for(int r=0;r<nr;++r){double v=0;for(int i=0;i<6;++i)v+=Z[r][i]*B[q][i];rw.push_back(om[q]*v);}}nd.e=ri.size();}
int main(){double R=13.33,rho=3,rb=sqrt(3.);V c{.31,.17,.43};vector<V>X,N,T;int m=20;
 for(int i=-m;i<m;++i)for(int j=-m;j<m;++j)for(int k=-m;k<m;++k){V p{i+.5-c[0],j+.5-c[1],k+.5-c[2]};double r=sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]);if(fabs(r-R)<1.5){double w=max(1-fabs(r-R)/1.5,1e-3);X.push_back({p[0]*R/r,p[1]*R/r,p[2]*R/r});N.push_back({w*p[0]/r,w*p[1]/r,w*p[2]/r});}}
 int nT=150000;mt19937 g(1);normal_distribution<double>nd;vector<pair<double,V>>tt;for(int i=0;i<nT;++i){V p{nd(g),nd(g),nd(g)};double r=sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]);for(double&x:p)x*=R/r;T.push_back(p);}
 // targets in the order of boxes, as neighbouring cells give near points
 sort(T.begin(),T.end(),[](const V&a,const V&b){auto k=[](const V&p){return array<int,3>{(int)floor(p[0]),(int)floor(p[1]),(int)floor(p[2])};};return k(a)<k(b);});
 vector<V>U(X.size());for(size_t i=0;i<X.size();++i)U[i]={X[i][0]*X[i][1],X[i][2],X[i][0]};
 for(int rep=0;rep<3;++rep){
 double t0=now();double sum=0;{Boxes bx(X,rho);vector<int>ri;vector<double>rw;vector<Node>nn(nT);for(int i=0;i<nT;++i)fit(T[i],bx,N,rho,1,ri,rw,nn[i]);for(int i=0;i<nT;++i){V v{0,0,0};for(int q=nn[i].s;q<nn[i].e;++q)for(int k=0;k<3;++k)v[k]+=rw[q]*U[ri[q]][k];sum+=v[0];}}
 double t1=now();double sb=0;double t2,t3;{Boxes bx(X,rho);int n=X.size();vector<int>ri;vector<double>rw;vector<Node>nn(n);for(int i=0;i<n;++i)fit(X[i],bx,N,rho,6,ri,rw,nn[i]);
  vector<array<double,18>>C(n);for(int i=0;i<n;++i){auto&a=C[i];a.fill(0);for(int q=nn[i].s;q<nn[i].e;++q)for(int r=0;r<6;++r)for(int k=0;k<3;++k)a[3*r+k]+=rw[6*q+r]*U[ri[q]][k];}
  t2=now();Boxes b2(X,rb);for(int i=0;i<nT;++i){const V&p=T[i];const Cand&cd=b2.around(p);V v{0,0,0};double W=0;for(size_t q=0;q<cd.id.size();++q){double dx=p[0]-cd.x[q],dy=p[1]-cd.y[q],dz=p[2]-cd.z[q];double d2=dx*dx+dy*dy+dz*dz;if(d2>=rb*rb)continue;double d=sqrt(d2)+1e-300;double w=1/d-1/rb;w*=w;int j=cd.id[q];const Node&e=nn[j];double s=(dx*e.t1[0]+dy*e.t1[1]+dz*e.t1[2])/rho,r=(dx*e.t2[0]+dy*e.t2[1]+dz*e.t2[2])/rho;const auto&a=C[j];double b[6]={1,s,r,s*s,s*r,r*r};W+=w;for(int k=0;k<3;++k){double y=0;for(int h=0;h<6;++h)y+=b[h]*a[3*h+k];v[k]+=w*y;}}sb+=v[0]/W;}t3=now();}
 printf("support %zu targets %d: present %.3f s; nodal fits %.4f s + blend %.3f s = %.3f s; ratio %.3f (%g %g)\n",X.size(),nT,t1-t0,t2-t1,t3-t2,t3-t1,(t3-t1)/(t1-t0),sum/nT,sb/nT);}
}
