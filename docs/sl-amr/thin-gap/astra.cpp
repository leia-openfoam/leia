#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

// Cube prototype only. Build from the repository root with
// g++ -O3 -march=native -fopenmp docs/sl-amr/thin-gap/astra.cpp -o studies/astra
// OMP_NUM_THREADS=8 studies/astra 32 deformation residual
// Predictions, limits and falsifiers are in ASTRA-LOG.md.
using V = std::array<double,3>;
using Field = std::vector<double>;
constexpr double pi = 3.141592653589793, R = .15;
V operator+(V a,V b) {return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V operator*(double t,V a) {return {t*a[0],t*a[1],t*a[2]};}
double dot(V a,V b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double profile(V x,bool shear)
{
    V r=x+(shear ? V{-.35,-.75,-.25} : V{-.35,-.35,-.35});
    return (dot(r,r)-R*R)/(2*R);
}
V velocity(V a,bool shear)
{
    auto [x,y,z]=a;
    double sx=sin(pi*x), sy=sin(pi*y), u=sx*sx*sin(2*pi*y), v=-sy*sy*sin(2*pi*x);
    if (shear)
    {
        double f=1-2*sqrt((x-.5)*(x-.5)+(y-.5)*(y-.5));
        return {u,v,f*f};
    }
    double sz=sin(pi*z);
    return {2*u*sin(2*pi*z),v*sin(2*pi*z),-sz*sz*sin(2*pi*x)*sin(2*pi*y)};
}
V trace(V x,double dt,bool shear)
{
    V a=velocity(x,shear), b=velocity(x+(.5*dt)*a,shear);
    V c=velocity(x+(.5*dt)*b,shear), d=velocity(x+dt*c,shear);
    return x+(dt/6)*(a+2.*(b+c)+d);
}
struct Row {V x; double w; int index;};
using Stencil = std::array<Row,26>;
enum Arm {plain,residual,spacing,moment,ratio,slope,mixed,gasFit,gasTensor,gasScale,gasReach,gasFace,gasMoment,peak,trough,rise,fall,varianceFace,variancePoint};

// The nine normal equations split by parity. For basis x_i^2 the
// 3x3 block has diagonal 26/3 and off-diagonal 14/3.
double step(const double* p,V d,const Stencil& st,Arm arm,double h)
{
    double gx=0,gy=0,gz=0,xx=0,yy=0,zz=0,xy=0,xz=0,yz=0;
    double energy=0, up=0, s=0;
    for (auto r:st)
    {
        auto [x,y,z]=r.x;
        double q=p[r.index]-*p, wq=r.w*q;
        gx+=x*wq; gy+=y*wq; gz+=z*wq;
        xx+=x*x*wq; yy+=y*y*wq; zz+=z*z*wq;
        xy+=x*y*wq; xz+=x*z*wq; yz+=y*z*wq;
        energy+=q*wq;
        double u=std::max(0.,dot(d,r.x))*r.w;
        s+=u;
        up+=q*u;
    }
    const double g=3./26, m=3./14, t=(xx+yy+zz)*14/54;
    double a=(xx-t)/4, b=(yy-t)/4, c=(zz-t)/4;
    auto [x,y,z]=d;
    double inc=g*(x*gx+y*gy+z*gz)+a*x*x+b*y*y+c*z*z+m*(x*y*xy+x*z*xz+y*z*yz);
    if (arm==plain || energy==0 || s==0) return *p+inc;
    double explained=g*(gx*gx+gy*gy+gz*gz)+a*xx+b*yy+c*zz+m*(xy*xy+xz*xz+yz*yz);
    double frac=std::max(0.,1-explained/energy);
    if (arm!=residual)
    {
        double rss=0;
        for (auto r:st)
        {
            auto [i,j,k]=r.x;
            double fit=g*(i*gx+j*gy+k*gz)+a*i*i+b*j*j+c*k*k+m*(i*j*xy+i*k*xz+j*k*yz);
            double diff=p[r.index]-*p-fit;
            rss+=r.w*diff*diff;
        }
        frac=arm==ratio ? rss/(44./3*h*h+rss) : std::min(1.,rss/(44./3*h*h));
        double slope2=g*g*(gx*gx+gy*gy+gz*gz);
        if (arm==slope) frac=rss/(rss+44./3*(h*h+slope2));
        if (arm==mixed) frac=rss/(rss+44./3*h*sqrt(h*h+slope2));
    }
    double length=sqrt(dot(d,d));
    double low=std::min(1.,length)*up/s;
    if (arm==moment) low=std::min(1./s,3./13)*up;
    return *p+inc+frac*(low-inc);
}
// Prototype only. Lagrange weights on consecutive cell centres.
template<int M>
int rowWeights(double s, double (&w)[M])
{
    int first=M==3 ? -1 : M==4 && s>=0 ? -1 : -2;
    for (int i=0;i<M;i++)
    {
        w[i]=1;
        for (int j=0;j<M;j++)
            if (i!=j) w[i]*=(s-(first+j))/(i-j);
    }
    return first;
}

template<int M>
double product(const double* p,V d,int l)
{
    double u[M],v[M],w[M];
    int i0=rowWeights(d[0],u),j0=rowWeights(d[1],v),k0=rowWeights(d[2],w);
    double r=0;
    for (int i=0;i<M;i++)
    {
        double plane=0;
        for (int j=0;j<M;j++)
        {
            const double* z=p+((i0+i)*l+j0+j)*l+k0;
            double line=0;
            for (int k=0;k<M;k++) line+=w[k]*z[k];
            plane+=v[j]*line;
        }
        r+=u[i]*plane;
    }
    return r;
}

template<int M>
bool symbol()
{
    double excess=0,defect=0;
    for (int s=-64;s<=64;s++)
    {
        double w[M],x=s/128.;
        int a=rowWeights(x,w);
        for (int k=0;k<M;k++)
        {
            double q=0;
            for (int j=0;j<M;j++) q+=w[j]*pow(a+j,k);
            defect=std::max(defect,fabs(q-pow(x,k)));
        }
        for (int m=0;m<=1024;m++)
        {
            double re=0,im=0;
            for (int j=0;j<M;j++)
            {
                double phase=(a+j)*m*pi/1024;
                re+=w[j]*cos(phase);
                im+=w[j]*sin(phase);
            }
            excess=std::max(excess,hypot(re,im)-1);
        }
    }
    printf("degree=%d polynomial=%.4g excess=%.4g\n",M-1,defect,excess);
    return excess<1e-12 && defect<1e-12;
}

double gasStep(const double* p,V d,const Stencil& st,Arm arm,double h,int l,double* blend=nullptr)
{
    if (blend) *blend=0;
    double high=arm==gasFit ? step(p,d,st,plain,h) : product<3>(p,d,l);
    double lo=*p;
    for (auto r:st) lo=std::min(lo,p[r.index]);
    if (arm==gasReach ? (*p<0 || high<0) : lo<0) return high;
    double gx=0,gy=0,gz=0,xx=0,yy=0,zz=0,xy=0,xz=0,yz=0;
    double up=0,s=0;
    for (auto r:st)
    {
        auto [x,y,z]=r.x;
        double q=p[r.index]-*p, wq=r.w*q;
        gx+=x*wq; gy+=y*wq; gz+=z*wq;
        xx+=x*x*wq; yy+=y*y*wq; zz+=z*z*wq;
        xy+=x*y*wq; xz+=x*z*wq; yz+=y*z*wq;
        double u=std::max(0.,dot(d,r.x))*r.w;
        s+=u;
        up+=q*u;
    }
    const double g=3./26, m=3./14, t=(xx+yy+zz)*14/54;
    double a=(xx-t)/4,b=(yy-t)/4,c=(zz-t)/4;
    double rss=0;
    for (auto r:st)
    {
        auto [i,j,k]=r.x;
        double fit=g*(i*gx+j*gy+k*gz)+a*i*i+b*j*j+c*k*k+m*(i*j*xy+i*k*xz+j*k*yz);
        double diff=p[r.index]-*p-fit;
        rss+=r.w*diff*diff;
    }
    double slope2=g*g*(gx*gx+gy*gy+gz*gz);
    double frac=rss/(rss+44./3*h*sqrt(h*h+slope2));
    if (arm>=gasScale) frac=rss/(rss+44./3*h*h);
    if (arm>=varianceFace) frac=rss/(rss+(44./3)*h*h/12);
    double low=*p+(s>0 ? std::min(1.,sqrt(dot(d,d)))*up/s : 0);
    if (arm==gasMoment && s>0) low=*p+std::min(1./s,3./13)*up;
    if (arm==gasFace || arm==varianceFace)
    {
        low=*p;
        int offset=l*l;
        for (auto v:d)
        {
            low+=fabs(v)*(p[v>=0 ? offset : -offset]-*p);
            offset/=l;
        }
    }
    if ((arm==peak && low>=high) || (arm==trough && low<=high)
     || (arm==rise && high<=*p) || (arm==fall && high>=*p)) return high;
    if (blend) *blend=frac;
    return high+frac*(low-high);
}

// Affine denominator fit. All coordinates here are in units of h.
// Quadratic fits on the physical point stencil define the two residuals.
struct QFit
{
    double gx=0,gy=0,gz=0,a=0,b=0,c=0,xy=0,xz=0,yz=0;
    void add(V r,double f)
    {
        auto [x,y,z]=r;
        gx+=x*f;gy+=y*f;gz+=z*f;
        a+=x*x*f;b+=y*y*f;c+=z*z*f;
        xy+=x*y*f;xz+=x*z*f;yz+=y*z*f;
    }
    void solve()
    {
        gx*=3./26;gy*=3./26;gz*=3./26;
        double t=(a+b+c)*14/54;
        a=(a-t)/4;b=(b-t)/4;c=(c-t)/4;
        xy*=3./14;xz*=3./14;yz*=3./14;
    }
    double operator()(V r) const
    {
        auto [x,y,z]=r;
        return x*(gx+x*a+y*xy+z*xz)+y*(gy+y*b+z*yz)+z*(gz+z*c);
    }
};
double rationalStep(const double* p,V d,const Stencil& st,int l,int method)
{
    QFit q,m;
    bool wet=*p<0;
    for (auto r:st)
    {
        q.add(r.x,r.w*(p[r.index]-*p));
        wet|=p[r.index]<0;
    }
    q.solve();
    bool tensor=method!=1;
    double high=tensor ? product<3>(p,d,l) : *p+q(d);
    if (method==4 && wet) return high;
    V v=method==3 ? d : V{q.gx,q.gy,q.gz};
    double extent=fabs(v[0])+fabs(v[1])+fabs(v[2]);
    if (extent==0) return high;
    v=(1./extent)*v;
    double delta[27]={};
    for (auto r:st)
    {
        double f=dot(v,r.x)*(p[r.index]-*p);
        m.add(r.x,r.w*f);
        auto [x,y,z]=r.x;
        delta[13+int(9*x+3*y+z)]=f;
    }
    m.solve();
    double rho=0,norm=0;
    for (auto r:st)
    {
        auto [x,y,z]=r.x;
        double e=p[r.index]-*p-q(r.x);
        double t=delta[13+int(9*x+3*y+z)]-m(r.x);
        rho+=r.w*e*t;
        norm+=r.w*(e*e+t*t);
    }
    double b=norm>0 ? -rho/norm : 0;
    double moment=tensor ? product<3>(delta+13,d,3) : m(d);
    double s=dot(v,d);
    return high+b*(moment-s*(high-*p))/(1+b*s);
}

// The only initial data here are the sampled field and center positions.
// Take the gradient at an interior neighbor and extend with its fitted H
// over the last half-open layer. No analytic gradient enters the update.
struct Material
{
    V a{},g{};
    QFit initial{};
    V g0{};
};
using Map=std::vector<Material>;
void initMap(int n,const Stencil& st,const Field& p,Map& a)
{
    int l=n+2;
    #pragma omp parallel for
    for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
    {
        int f=(i*l+j)*l+k;
        auto inner=[=](int z){return std::min(n-1,std::max(2,z));};
        int v=(inner(i)*l+inner(j))*l+inner(k);
        QFit h;
        for(auto r:st) h.add(r.x,r.w*(p[v+r.index]-p[v]));
        h.solve();
        double x=i-inner(i),y=j-inner(j),z=k-inner(k);
        a[f].a={(i-.5)/n,(j-.5)/n,(k-.5)/n};
        a[f].g=n*V{h.gx+2*h.a*x+h.xy*y+h.xz*z,
                   h.gy+2*h.b*y+h.xy*x+h.yz*z,
                   h.gz+2*h.c*z+h.xz*x+h.yz*y};
        a[f].initial=h;
        a[f].g0=a[f].g;
    }
}
// Return the signed second central moment of position and material
// gradient at the same foot, using differences to avoid origin dependence.
double materialStep(int f,V d,const Map& a,Map& next,int n,bool wall,bool tangential,bool polar=false)
{
    int l=n+2;
    const auto& c=a[f];
    next[f].initial=c.initial;
    next[f].g0=c.g0;
    if (wall && !tangential)
    {
        auto [x,y,z]=d;
        auto h=c.initial;
        next[f].a=c.a+(1./n)*d;
        next[f].g=c.g+n*V{2*h.a*x+h.xy*y+h.xz*z,
                          2*h.b*y+h.xy*x+h.yz*z,
                          2*h.c*z+h.xz*x+h.yz*y};
        return 0;
    }
    V da{},dg{},dx{},dy{};
    double m=0,u[3],v[3],w[3];
    rowWeights(d[0],u); rowWeights(d[1],v); rowWeights(d[2],w);
    for(int i=-1;i<=1;i++) for(int j=-1;j<=1;j++) for(int k=-1;k<=1;k++)
    {
        double wt=u[i+1]*v[j+1]*w[k+1];
        int b=f+((i*l+j)*l+k);
        V r{};
        if(wall)
        {
            auto shift=[=](int z){return z==0 ? -1 : z==n+1 ? 1 : 0;};
            int x=shift(f/(l*l)+i),y=shift((f/l)%l+j),z=shift(f%l+k);
            b-=(x*l+y)*l+z;
            r={double(x),double(y),double(z)};
        }
        V x=a[b].a+(-1.)*c.a,y=a[b].g+(-1.)*c.g;
        if(wall)
        {
            auto [i,j,k]=r;
            auto h=c.initial;
            x=x+(1./n)*r;
            y=y+n*V{2*h.a*i+h.xy*j+h.xz*k,
                    2*h.b*j+h.xy*i+h.yz*k,
                    2*h.c*k+h.xz*i+h.yz*j};
        }
        da=da+wt*x; dg=dg+wt*y;
        if (polar)
        {
            x=x+(-1./n)*V{double(i),double(j),double(k)};
            y=y+(a[b].g0+(-1.)*c.g0);
        }
        dx=dx+wt*x; dy=dy+wt*y;
        m+=wt*dot(x,y);
    }
    next[f].a=c.a+da;
    next[f].g=c.g+dg;
    return wall ? 0 : m-dot(dx,dy);
}

// Store differences from the reported value. Advance both estimates
// with the same operator. The wall cells share one boundary history.
class Projection
{
    Field pairOffset, directOffset, direct, mapped;
    int n,l;
public:
    Projection(int N,bool active)
    : pairOffset(active ? (N+2)*(N+2)*(N+2) : 0), directOffset(pairOffset),
      direct(pairOffset), mapped(pairOffset), n(N), l(n+2) {}

    const Field& mapEstimate() const { return mapped; }
    const Field& directDifference() const { return directOffset; }

    void restore(Field& p)
    {
        #pragma omp parallel for
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
        {
            int f=(i*l+j)*l+k;
            direct[f]=p[f]+directOffset[f];
            p[f]+=pairOffset[f];
        }
    }

    template<class Foot>
    void project(Field& p,Foot foot,const Stencil& st,const Map* reference=nullptr)
    {
        #pragma omp parallel for
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
        {
            int f=(i*l+j)*l+k;
            bool wall=i==1 || i==n || j==1 || j==n || k==1 || k==n;
            double a=wall ? p[f] : product<3>(&direct[f],foot(f),l);
            directOffset[f]=a;
            mapped[f]=2*p[f]-a;
        }
        #pragma omp parallel for
        for(int i=2;i<n;i++) for(int j=2;j<n;j++) for(int k=2;k<n;k++)
        {
            int f=(i*l+j)*l+k;
            V grad{};
            for(auto r:st) grad=grad+(r.w*(mapped[f+r.index]-mapped[f]))*r.x;
            grad=(3.*n/26)*grad;
            if(reference) grad=grad+(-1.)*(*reference)[f].g;
            double a=directOffset[f];
            double value=a+(mapped[f]-a)/(1+dot(grad,grad));
            pairOffset[f]=p[f]-value;
            directOffset[f]=a-value;
            p[f]=value;
        }
        // Zero both offsets on physical walls.
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++)
            for(int k:{1,n})
            {
                directOffset[(i*l+j)*l+k]=0;
                directOffset[(i*l+k)*l+j]=0;
                directOffset[(k*l+i)*l+j]=0;
            }
    }
};

// Finite-volume upwind transport of the two residuals at walls only.
// On a polyhedron the positive part of d.Sf/V weights each face.
// No exterior residual is prescribed. Use its owner on boundary faces.
void wallFlux(int f,V d,const Map& a,Map& next,int n)
{
    int l=n+2;
    int ds[3]={l*l,l,1}, index[3]={f/(l*l),(f/l)%l,f%l};
    for(int k=0;k<3;k++)
    {
        int side=d[k]>0 ? 1 : -1;
        if(index[k]+side<1 || index[k]+side>n) continue;
        int j=f+side*ds[k];
        V shift{};
        shift[k]=double(side)/n;
        V diff=a[j].a+(-1.)*(a[f].a+shift);
        V dg=(a[j].g+(-1.)*a[j].g0)+(-1.)*(a[f].g+(-1.)*a[f].g0);
        next[f].a=next[f].a+fabs(d[k])*diff;
        next[f].g=next[f].g+fabs(d[k])*dg;
    }
}

#ifndef ASTRA_LIBRARY
int main(int argc,char** argv)
{
    if (argc==2 && std::string(argv[1])=="symbol") return symbol<4>() && symbol<5>() ? 0 : 1;
    if (argc!=4 && argc!=5) return 1;
    int n=atoi(argv[1]), l=n+2;
    std::string flow=argv[2], method=argv[3];
    bool shear=flow=="shear";
    bool translation=flow=="translate";
    bool relative=method=="projectDisp";
    bool positive=method=="projectPositive", negative=method=="projectNegative";
    if ((positive || negative) && (argc!=5 || flow!="deformation")) return 1;
    bool flux=method=="projectFlux" || relative || positive || negative;
    bool project=flux || method=="project" || method=="projectWall";
    bool tangential=method=="materialWall" || method=="projectWall";
    Projection projection(n,project && n>=4);
    bool polar=project || method=="polar";
    bool material=polar || method=="material" || method=="materialWall";
    int rational=method=="rationalFit" ? 1 : method=="rationalTensor" ? 2 :
                 method=="rationalFoot" ? 3 : method=="rationalGas" ? 4 : 0;
    if ((!shear && flow!="deformation" && !(translation && material)) || n<4) return 1;
    Arm arm;
    bool roundTrip=(method=="gasRound" || method=="tensorTrip" || method=="wetTrip" || method=="faceTrip" || method=="momentTrip"
        || method=="varianceFaceTrip" || method=="variancePointTrip" || method=="troughTrip") && !shear;
    const bool labelTrip=method=="labelTrip" && !shear;
    const bool pairMap=method=="pairFit" || method=="pairTensor";
    if (argc==5 && !pairMap && !project && method!="plain") return 1;
    const bool labels=pairMap || labelTrip || method=="labelFit" || method=="labelTensor";
    bool tensorPass=(method=="parentSplit" && !shear) || method=="labelTensor" || method=="pairTensor" || labelTrip;
    const bool follow=(method=="gasSplit" || method=="troughSplit") && !shear;
    const bool split=!labels && (tensorPass || follow || method=="split" || method=="cubicSplit" || method=="quarticSplit") && !shear;
    const int degree=(method=="cubic" || method=="cubicSplit") ? 3 :
                     (method=="quartic" || method=="quarticSplit") ? 4 : 0;
    const bool single=method=="one" && !shear;
    if (follow) arm=method=="troughSplit" ? trough : gasScale;
    else if (method=="plain" || material || rational || labels || split || single || degree) arm=plain;
    else if (method=="residual") arm=residual;
    else if (method=="spacing") arm=spacing;
    else if (method=="ratio") arm=ratio;
    else if (method=="moment") arm=moment;
    else if (method=="slope") arm=slope;
    else if (method=="mixed") arm=mixed;
    else if (method=="gasFit") arm=gasFit;
    else if (method=="gasTensor") arm=gasTensor;
    else if (method=="gasMoment" || method=="momentTrip") arm=gasMoment;
    else if (method=="gasFace" || method=="faceTrip") arm=gasFace;
    else if (method=="peak") arm=peak;
    else if (method=="trough" || method=="troughTrip") arm=trough;
    else if (method=="rise") arm=rise;
    else if (method=="fall") arm=fall;
    else if (method=="varianceFace" || method=="varianceFaceTrip") arm=varianceFace;
    else if (method=="variancePoint" || method=="variancePointTrip") arm=variancePoint;
    else if (method=="gasScale" || roundTrip) arm=gasScale;
    else if (method=="gasReach") arm=gasReach;
    else return 1;
    Stencil st;
    int k=0;
    for (int i=-1;i<=1;i++) for (int j=-1;j<=1;j++) for (int z=-1;z<=1;z++)
    {
        V r{double(i),double(j),double(z)};
        if (dot(r,r)) st[k++]={r,1./dot(r,r),(i*l+j)*l+z};
    }
    Field p(l*l*l), q(p), ref(p);
    auto poly=[](V v){auto [x,y,z]=v;return .2+x-2*y+3*z+x*x-y*y+2*z*z+2*x*y+x*z-3*y*z;};
    double* t=p.data()+l*l+l+1;
    *t=poly(V{});
    for (auto r:st) t[r.index]=poly(r.x);
    V test{.1,-.12,.08};
    double err=fabs(step(t,test,st,arm,1./n)-poly(test));
    if (degree)
    {
        t=p.data()+2*(l*l+l+1);
        for (int i=-2;i<=2;i++) for (int j=-2;j<=2;j++) for (int k=-2;k<=2;k++)
            t[(i*l+j)*l+k]=poly(V{double(i),double(j),double(k)});
        err=fabs((degree==3 ? product<4>(t,test,l) : product<5>(t,test,l))-poly(test));
    }
    if (tensorPass) err=fabs(product<3>(t,test,l)-poly(test));
    if (arm>=gasFit)
    {
        *t+=20;
        for (auto r:st) t[r.index]+=20;
        err=fabs(gasStep(t,test,st,arm,1./n,l)-(20+poly(test)));
    }
    if (rational)
    {
        *t+=20;
        for (auto r:st) t[r.index]+=20;
        err=fabs(rationalStep(t,test,st,l,rational)-(20+poly(test)));
    }
    if (material)
    {
        Map a(p.size()),b(a);
        for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
            p[(i*l+j)*l+z]=poly({(i-.5)/n,(j-.5)/n,(z-.5)/n});
        initMap(n,st,p,a);
        int f=(2*l+2)*l+2;
        double v=materialStep(f,test,a,b,n,false,false,polar);
        err=fabs(product<3>(&p[f],test,l)-.25*v-poly(a[f].a+(1./n)*test));
        if (fabs(v)>1e-12) return 2;
    }
    if (!(err<1e-12)) return 2;
    if (translation)
    {
        Map a(p.size()),b(a);
        initMap(n,st,p,a);
        V ds{.13,-.09,.08};
        for (int it=0;it<n;it++)
        {
            if (project) projection.restore(p);
            // Prescribe the translating quadratic only for exterior samples.
            #pragma omp parallel for
            for(int i=0;i<l;i++) for(int j=0;j<l;j++) for(int k=0;k<l;k++)
            {
                if (i*j*k && i<=n && j<=n && k<=n) continue;
                V x{(i-.5)/n,(j-.5)/n,(k-.5)/n};
                p[(i*l+j)*l+k]=poly(x+(double(it)/n)*ds);
            }
            #pragma omp parallel for
            for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
            {
                int f=(i*l+j)*l+k;
                bool wall=i==1 || i==n || j==1 || j==n || k==1 || k==n;
                double v=materialStep(f,ds,a,b,n,wall,tangential,polar);
                if (flux && wall) wallFlux(f,ds,a,b,n);
                q[f]=product<3>(&p[f],ds,l)-.25*v;
            }
            p.swap(q);
            a.swap(b);
            if (project) projection.project(p,[&](int){return ds;},st,relative ? &a : nullptr);
        }
        double mean=0,ms=0;
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
        {
            V x{(i-.5)/n,(j-.5)/n,(k-.5)/n};
            double e=p[(i*l+j)*l+k]-poly(x+ds);
            mean+=fabs(e); ms+=e*e;
        }
        mean/=n*n*n;
        ms=sqrt(ms/(n*n*n));
        printf("%d %s steps=%d mean=%.8g rms=%.8g\n",n,argv[3],n,mean,ms);
        return (mean<1e-12 && ms<1e-12) ? 0 : 6;
    }
    double vmax=0, S=3/pi;
    auto coord=[=](int i,int j,int z){return V{(i-.5)/n,(j-.5)/n,(z-.5)/n};};
    #pragma omp parallel for reduction(max:vmax)
    for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
    {
        int f=(i*l+j)*l+z;
        V a=coord(i,j,z), v=velocity(a,shear);
        vmax=std::max(vmax,fabs(v[0])+fabs(v[1])+fabs(v[2]));
        p[f]=profile(a,shear);
        // Keep the full exact signs. The two split runs supply B and M
        // only. Recombine with the full weight in astra_provenance.py.
        if (positive) p[f]=std::max(0.,p[f]);
        if (negative) p[f]=std::min(0.,p[f]);
        for (int it=0;it<200;it++) a=trace(a,-S/200,shear);
        ref[f]=profile(a,shear);
    }
    int steps=ceil(S*vmax*n/.3);
    std::vector<V> d(p.size()),opposite(roundTrip || labelTrip ? p.size() : 0);
    // Shear is invariant under translation in z. Store the backtraced
    // positions at z=0 to prescribe the exact exterior ghost data.
    std::vector<V> inlet(shear ? (steps+1)*l*l : 0);
    if (shear)
    {
        #pragma omp parallel for
        for (int i=0;i<l;i++) for (int j=0;j<l;j++)
        {
            V a=coord(i,j,0);
            for (int it=0;it<=steps;it++)
            {
                inlet[(it*l+i)*l+j]=a;
                a=trace(a,-S/steps,true);
            }
        }
    }
    // Reference-map diagnostic. Interpolate each component with the
    // same scheme and prescribed boundary trajectories. The analytic
    // profile is used only to isolate the error of the transported map.
    Map oldMap, newMap;
    if (material)
    {
        oldMap.resize(p.size());
        newMap.resize(p.size());
        initMap(n,st,p,oldMap);
    }
    Field direct;
    if (pairMap) direct=p;
    std::array<Field,3> label;
    if (labels)
    {
        for (auto& f:label) f.resize(p.size());
        for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
        {
            V x=coord(i,j,z);
            for (int k=0;k<3;k++) label[k][(i*l+j)*l+z]=x[k];
        }
    }
    Field gas, liquid, blend(follow ? p.size() : 0);
    if (split)
    {
        gas=p;
        liquid=p;
        for (auto& f:gas) f=std::max(f,0.);
        for (auto& f:liquid) f=std::min(f,0.);
    }
    for (int sign:{1,-1})
    {
        #pragma omp parallel for
        for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
        {
            int f=(i*l+j)*l+z;
            V x=coord(i,j,z);
            d[f]=n*(trace(x,-sign*S/steps,shear)+(-1.)*x);
            if (roundTrip || labelTrip) opposite[f]=n*(trace(x,sign*S/steps,false)+(-1.)*x);
            if (sign<0) ref[f]=profile(x,shear);
        }
        auto advance = [&](Field& p, int it, int component=-1)
        {
            auto ghost=[&](int f,int a){p[f]=3*(p[f+a]-p[f+2*a])+p[f+3*a];};
            for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
            {
                ghost(j*l+z,l*l); ghost(((n+1)*l+j)*l+z,-l*l);
            }
            for (int i=0;i<l;i++) for (int z=1;z<=n;z++)
            {
                ghost(i*l*l+z,l); ghost((i*l+n+1)*l+z,-l);
            }
            for (int i=0;i<l;i++) for (int j=0;j<l;j++)
            {
                int f=(i*l+j)*l;
                ghost(f,1); ghost(f+n+1,-1);
                if (shear)
                {
                    V a=inlet[(((sign>0 ? it : steps-it)*l)+i)*l+j];
                    if (sign<0) a[2]+=(n+1.)/n;
                    p[f+(sign>0 ? 0 : n+1)]=component<0 ? profile(a,true) : a[component];
                }
            }
            #pragma omp parallel for
            for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
            {
                int f=(i*l+j)*l+z;
                if (material)
                {
                    bool wall=i==1 || i==n || j==1 || j==n || z==1 || z==n;
                    double v=materialStep(f,d[f],oldMap,newMap,n,wall,tangential,polar);
                    if (flux && wall) wallFlux(f,d[f],oldMap,newMap,n);
                    q[f]=product<3>(&p[f],d[f],l)-.25*v;
                }
                else if (rational) q[f]=rationalStep(&p[f],d[f],st,l,rational);
                else if (tensorPass) q[f]=product<3>(&p[f],d[f],l);
                else if (follow && (&p==&gas || &p==&liquid))
                {
                    // Apply exactly the decisions taken on the total field.
                    double high=product<3>(&p[f],d[f],l),up=0,sum=0;
                    if (blend[f]>0) for (auto r:st)
                    {
                        double u=std::max(0.,dot(d[f],r.x))*r.w;
                        sum+=u;
                        up+=(p[f+r.index]-p[f])*u;
                    }
                    double co=std::min(1.,sqrt(dot(d[f],d[f])));
                    double low=p[f]+(sum>0 ? co*up/sum : 0);
                    q[f]=high+blend[f]*(low-high);
                }
                else if (arm>=gasFit) q[f]=gasStep(&p[f],d[f],st,arm,1./n,l,follow ? &blend[f] : nullptr);
                else if (!degree) q[f]=step(&p[f],d[f],st,arm,1./n);
                else if (i<=2 || i>=n-1 || j<=2 || j>=n-1 || z<=2 || z>=n-1)
                    q[f]=product<3>(&p[f],d[f],l);
                else if (degree==3) q[f]=product<4>(&p[f],d[f],l);
                else q[f]=product<5>(&p[f],d[f],l);
            }
            if (material) oldMap.swap(newMap);
            p.swap(q);
        };
        if (single)
        {
            // Trace the old samples and check the sign independently
            // by following the foot for the rest of the trajectory.
            int mismatches=0;
            const double ds=-S*(1.-1./steps)/200;
            #pragma omp parallel for reduction(+:mismatches)
            for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
            {
                const int f=(i*l+j)*l+z;
                V a=coord(i,j,z), b=a+(1./n)*d[f];
                for (int it=0;it<200;it++)
                {
                    a=trace(a,ds,false);
                    b=trace(b,ds,false);
                }
                p[f]=profile(a,false);
                mismatches+=(profile(b,false)<0)!=(ref[f]<0);
            }
            printf("N=%d step=%d mismatches=%d\n",n,steps,mismatches);
            if (mismatches) return 5;
            for (Arm testArm:{plain,mixed})
            {
                arm=testArm;
                advance(p,0); // q now holds the old data, including ghosts
                int spur=0,lost=0,dry=0,inside=0,above=0;
                for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
                {
                    const int f=(i*l+j)*l+z;
                    if (!std::isfinite(p[f])) return 3;
                    lost+=p[f]>=0 && ref[f]<0;
                    if (p[f]>=0 || ref[f]<0) continue;
                    ++spur;
                    double low=q[f], high=q[f];
                    for (auto r:st)
                    {
                        low=std::min(low,q[f+r.index]);
                        high=std::max(high,q[f+r.index]);
                    }
                    above+=p[f]>high;
                    dry+=low>=0;
                    inside+=p[f]>=low;
                }
                printf("%s SPUR=%d LOST=%d allGas=%d atOrAboveMin=%d aboveMax=%d\n",
                       arm==plain ? "plain" : "mixed",spur,lost,dry,inside,above);
                p.swap(q);
            }
            return 0;
        }
        for (int it=0;it<steps;it++)
        {
            if (labels)
            {
                if (pairMap) advance(direct,it);
                for (int k=0;k<3;k++)
                {
                    if (labelTrip)
                    {
                        Field old=label[k];
                        advance(label[k],it,k);
                        d.swap(opposite);
                        advance(label[k],it,k);
                        d.swap(opposite);
                        #pragma omp parallel for
                        for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
                        {
                            int f=(i*l+j)*l+z;
                            bool wall=i==1 || i==n || j==1 || j==n || z==1 || z==n;
                            label[k][f]=wall ? old[f] : 1.5*old[f]-.5*label[k][f];
                        }
                    }
                    advance(label[k],it,k);
                }
                continue;
            }
            if (roundTrip)
            {
                Field old=p;
                tensorPass=method!="gasRound";
                advance(p,it);
                d.swap(opposite);
                advance(p,it);
                d.swap(opposite);
                tensorPass=false;
                #pragma omp parallel for
                for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
                {
                    int f=(i*l+j)*l+z;
                    bool keep=i==1 || i==n || j==1 || j==n || z==1 || z==n;
                    if (method=="wetTrip" && !keep)
                    {
                        double lo=old[f];
                        for (auto r:st) lo=std::min(lo,old[f+r.index]);
                        keep=lo>=0;
                    }
                    p[f]=keep ? old[f] : 1.5*old[f]-.5*p[f];
                }
            }
            if (project) projection.restore(p);
            advance(p,it);
            if (project) projection.project(p,[&](int f){return d[f];},st,relative ? &oldMap : nullptr);
            if (split)
            {
                advance(gas,it);
                advance(liquid,it);
            }
        }
        if (argc==5)
        {
            // Diagnostics may compare equivalent estimates at the writes
            // without repeating a single step or changing any trajectory.
            auto file=std::string(argv[4])+(sign>0 ? "-half.bin" : "-end.bin");
            FILE* out=std::fopen(file.c_str(),"wbx");
            if (!out) return 7;
            std::vector<const Field*> fields{&ref};
            if (project) fields.insert(fields.end(),{&p,&projection.mapEstimate(),&projection.directDifference()});
            else if (!pairMap) fields.push_back(&p);
            else fields.insert(fields.end(),{&direct,&label[0],&label[1],&label[2]});
            for (const Field* a:fields)
                for (int i=1;i<=n;i++) for (int j=1;j<=n;j++)
                    if (std::fwrite(&(*a)[(i*l+j)*l+1],sizeof(double),n,out)!=size_t(n))
                        return 7;
            if (std::fclose(out)) return 7;
        }
        int spur=0,lost=0,exact=0,below=0;
        double depth=0, band=0;
        for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
        {
            int f=(i*l+j)*l+z;
            if (labels) p[f]=profile({label[0][f],label[1][f],label[2][f]},shear);
            if (pairMap) p[f]=.5*(direct[f]+p[f]);
            if (!std::isfinite(p[f])) return 3;
            spur+=p[f]<0 && ref[f]>=0;
            lost+=p[f]>=0 && ref[f]<0;
            exact+=ref[f]<0;
            below+=p[f]<-1.0001*R/2;
            depth=std::max(depth,-2*p[f]/R);
            if (fabs(ref[f])<1./n) band+=fabs(p[f]-ref[f]);
        }
        printf("%d %s %s %s steps/half=%d unit=%.2g SPUR=%d LOST=%d exact=%d depth=%.3g below=%d bandSum=%.14g\n",
            n,argv[2],argv[3],sign>0?"half":"end",steps,err,spur,lost,exact,depth,below,band);
        fflush(stdout);
        if (split)
        {
            double discrepancy=0;
            int negative=0, alone=0, dominant=0;
            for (int i=1;i<=n;i++) for (int j=1;j<=n;j++) for (int z=1;z<=n;z++)
            {
                int f=(i*l+j)*l+z;
                discrepancy+=fabs(p[f]-gas[f]-liquid[f]);
                if (p[f]<0 && ref[f]>=0)
                {
                    negative+=gas[f]<0;
                    alone+=liquid[f]>=0 && gas[f]<0;
                    dominant+=-gas[f]>fabs(liquid[f]);
                }
            }
            discrepancy/=n*n*n;
            printf("negativeGas=%d nonnegativeLiquid=%d dominantGas=%d discrepancy=%.6g\n",
                   negative,alone,dominant,discrepancy);
            return discrepancy<1e-12 ? 0 : 4;
        }
    }
}
#endif
