// Cube diagnostic for the spatial gradient and a piecewise quadratic.
// Build in the clone root with g++ -O3 -march=native -fopenmp -std=c++17
// docs/sl-amr/thin-gap/astra_jet.cpp -o studies/astra-jet
// OMP_NUM_THREADS=8 studies/astra-jet 32 deformation spline studies/example
// python3 docs/sl-amr/thin-gap/astra_graph.py 32 studies/example HISTOGRAM
#define ASTRA_LIBRARY
#include "astra.cpp"
#undef ASTRA_LIBRARY

enum Kind {Tensor, Spline, Cubic, LinearSpline, LinearCubic};

struct Jet
{
    double p;
    V g;  // gradient in local cell units
};

struct RowJet
{
    double v, dv, a, b, da, db;
};

// Three rows for the axis through the arrival point, in lattice order.
// (a,b) is the edge defect over the base, (da,db) its derivative.
void edge(double d, Kind kind, RowJet* e)
{
    const double sign=d<0 ? -1 : 1, s=fabs(d);
    const bool linear=kind==LinearSpline || kind==LinearCubic;
    const bool cubic=kind==Cubic || kind==LinearCubic;
    const int up=1+int(sign);
    if (linear)
    {
        e[1]={1-s,-sign,0,0,0,0};
        e[up]={s,sign,0,0,0,0};
    }
    else
    {
        e[0]={.5*d*(d-1),d-.5,0,0,0,0};
        e[1]={1-d*d,-2*d,0,0,0,0};
        e[2]={.5*d*(d+1),d+.5,0,0,0,0};
    }
    if (kind==Tensor) return;
    if (s>.5) std::abort();
    for (int i=0;i<3;i++)
    {
        e[i].a=-e[i].v;
        e[i].da=-e[i].dv;
    }
    const double lambda=cubic ? s*s*(3-2*s) : 2*s*s;
    const double dlambda=sign*(cubic ? 6*s*(1-s) : 4*s);
    e[1].a+=1-lambda;
    e[up].a+=lambda;
    e[1].da-=dlambda;
    e[up].da+=dlambda;
    e[1].b=sign*(cubic ? s*(1-s)*(1-s) : s*(1-1.5*s));
    e[up].b=sign*(cubic ? -s*s*(1-s) : -.5*s*s);
    e[1].db=cubic ? (1-s)*(1-3*s) : 1-3*s;
    e[up].db=cubic ? s*(3*s-2) : -s;
}

// Sum the base interpolation and one correction in each direction.
// The transverse factors are the same in all terms. Differentiate
// before evaluating at the foot, including the transverse terms.
Jet evaluate(const Jet* centre,V d,int l,Kind kind)
{
    RowJet x[3]{},y[3]{},z[3]{};
    edge(d[0],kind,x);
    edge(d[1],kind,y);
    edge(d[2],kind,z);
    Jet t{};
    for(int i=0;i<3;i++) for(int j=0;j<3;j++)
    {
        const auto& X=x[i];
        const auto& Y=y[j];
        const Jet* row=centre+((i-1)*l+j-1)*l;
        const double q=X.v*Y.v, qx=X.dv*Y.v, qy=X.v*Y.dv;
        const double u=q+X.a*Y.v+X.v*Y.a;
        const double ux=qx+X.da*Y.v+X.dv*Y.a;
        const double uy=qy+X.a*Y.dv+X.v*Y.da;
        for(int k=0;k<3;k++)
        {
            const Jet& a=row[k-1];
            const auto& Z=z[k];
            const double b=Z.a*a.p+Z.b*a.g[2];
            const double db=Z.da*a.p+Z.db*a.g[2];
            const double v=u*a.p+X.b*Y.v*a.g[0]+X.v*Y.b*a.g[1];
            const double vx=ux*a.p+X.db*Y.v*a.g[0]+X.dv*Y.b*a.g[1];
            const double vy=uy*a.p+X.b*Y.dv*a.g[0]+X.v*Y.db*a.g[1];
            t.p+=Z.v*v+q*b;
            t.g[0]+=Z.v*vx+qx*b;
            t.g[1]+=Z.v*vy+qy*b;
            t.g[2]+=Z.dv*v+q*db;
        }
    }
    return t;
}

double exactness(Kind kind)
{
    auto poly=[](V x)
    {
        auto [a,b,c]=x;
        return Jet{.1+a*a-2*b*b+c*c+a*b+b*c-a*c+3*a+2*b-c,
            {2*a+b-c+3,-4*b+a+c+2,2*c+b-a-1}};
    };
    Jet a[27];
    for(int i=0;i<27;i++) a[i]=poly({double(i/9-1),double(i/3%3-1),double(i%3-1)});
    double err=0;
    for(double x:{-.25,0.,.04}) for(double y:{0.,.11}) for(double z:{.02,-.16})
    {
        V d{x,y,z};
        Jet v=evaluate(a+13,d,3,kind),w=poly(d);
        V r=v.g+(-1.)*w.g;
        err+=(v.p-w.p)*(v.p-w.p)+dot(r,r);
    }
    return sqrt(err/48);
}

int main(int argc,char** argv)
{
    if(argc!=5 && argc!=6) return 1;
    const int axis=argc==6 ? atoi(argv[5]) : -1;
    if(axis < -1 || axis>8) return 1;
    const int n=atoi(argv[1]),l=n+2;
    const std::string flow=argv[2], prefix=argv[4];
    std::string method=argv[3];
    bool trip=method.find("Trip")!=std::string::npos;
    if(trip) method.resize(method.size()-4);
    const bool shear=flow=="shear";
    if(n<8 || n>160 || (!shear && flow!="deformation")) return 1;
    Kind kind;
    if(method=="tensor") kind=Tensor;
    else if(method=="spline") kind=Spline;
    else if(method=="cubic") kind=Cubic;
    else if(method=="linearSpline") kind=LinearSpline;
    else if(method=="linearCubic") kind=LinearCubic;
    else return 1;

    const double rms=exactness(kind),S=3/pi;
    printf("polynomial %.7g\n",rms);
    if(!(rms<1.e-12)) return 2;
    auto id=[=](int i,int j,int k){return (i*l+j)*l+k;};
    auto coord=[=](int i,int j,int k){return V{(i-.5)/n,(j-.5)/n,(k-.5)/n};};
    const int stride[3]={l*l,l,1};
    const int first[6]={0,0,0,1,1,2}, second[6]={0,1,2,1,2,2};
    auto label=[&](V x)
    {
        if(axis<0) return profile(x,shear);
        return axis<3 ? x[axis] : x[first[axis-3]]*x[second[axis-3]];
    };
    if(axis>2 && kind!=Tensor) return 1;
    const V centre=shear ? V{.35,.75,.25} : V{.35,.35,.35};
    std::vector<Jet> a(l*l*l),b(a);
    std::vector<V> d(a.size());
    std::vector<V> backward(trip?a.size():0);
    std::vector<Jet> saved(trip?a.size():0);
    if(trip && shear) return 1; // Exterior history for the reverse step is unavailable.
    Field ref(a.size());
    double vmax=0;
    #pragma omp parallel for reduction(max:vmax)
    for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
    {
        const int f=id(i,j,k);
        V x=coord(i,j,k),v=velocity(x,shear);
        vmax=std::max(vmax,fabs(v[0])+fabs(v[1])+fabs(v[2]));
        a[f]={profile(x,shear),(1./(R*n))*(x+(-1.)*centre)};
        if(axis>=0)
        {
            a[f]={label(x),V{}};
            if(axis<3) a[f].g[axis]=1./n;
        }
        for(int r=0;r<200;r++) x=trace(x,-S/200,shear);
        ref[f]=label(x);
    }
    const int steps=std::ceil(n*S*vmax/.3);
    std::vector<V> inlet(shear ? (steps+1)*l*l : 0);
    if(shear)
    {
        #pragma omp parallel for
        for(int i=0;i<l;i++) for(int j=0;j<l;j++)
        {
            V x=coord(i,j,0);
            for(int r=0;r<=steps;r++)
            {
                inlet[(r*l+i)*l+j]=x;
                x=trace(x,-S/steps,true);
            }
        }
    }
    for(int sign:{1,-1})
    {
        #pragma omp parallel for
        for(int i=0;i<l;i++) for(int j=0;j<l;j++) for(int k=0;k<l;k++)
        {
            int f=id(i,j,k);
            V x=coord(i,j,k);
            d[f]=n*(trace(x,-sign*S/steps,shear)+(-1.)*x);
            if(trip) backward[f]=n*(trace(x,sign*S/steps,false)+(-1.)*x);
            if(sign<0) ref[f]=label(x);
        }
        auto advance = [&](int it,const std::vector<V>& d)
        {
            auto ghost=[&](int f,int h){a[f].p=3*(a[f+h].p-a[f+2*h].p)+a[f+3*h].p;};
            for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
            {
                ghost(id(0,j,k),l*l);
                ghost(id(n+1,j,k),-l*l);
            }
            for(int i=0;i<l;i++) for(int k=1;k<=n;k++)
            {
                ghost(id(i,0,k),l);
                ghost(id(i,n+1,k),-l);
            }
            for(int i=0;i<l;i++) for(int j=0;j<l;j++)
            {
                ghost(id(i,j,0),1);
                ghost(id(i,j,n+1),-1);
                if(shear)
                {
                    V x=inlet[((sign>0 ? it : steps-it)*l+i)*l+j];
                    if(sign<0) x[2]+=(n+1.)/n;
                    a[id(i,j,sign>0?0:n+1)].p=label(x);
                }
            }
            #pragma omp parallel for
            for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
            {
                int f=id(i,j,k);
                bool wall=i==1 || i==n || j==1 || j==n || k==1 || k==n;
                Jet t=evaluate(&a[f],d[f],l,wall ? Tensor : kind);
                b[f].p=t.p;
                for(int r=0;r<3;r++)
                {
                    int h=stride[r];
                    V delta=.5*(d[f+h]+(-1.)*d[f-h]);
                    b[f].g[r]=t.g[r]+dot(t.g,delta);
                }
            }
            a.swap(b);
        };
        for(int it=0;it<steps;it++)
        {
            if(trip)
            {
                saved=a;
                advance(it,d);
                advance(it,backward);
                #pragma omp parallel for
                for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
                {
                    int f=id(i,j,k);
                    bool wall=i==1 || i==n || j==1 || j==n || k==1 || k==n;
                    a[f]=wall ? saved[f] : Jet{1.5*saved[f].p-.5*a[f].p,
                        1.5*saved[f].g+(-.5)*a[f].g};
                }
            }
            advance(it,d);
        }

        int generated=0,lost=0;
        double sq=0;
        auto file=prefix+(sign>0 ? "-half.bin" : "-end.bin");
        FILE* out=fopen(file.c_str(),"wb");
        if(!out) return 4;
        for(int r=0;r<2;r++) for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
        {
            int f=id(i,j,k);
            if(!std::isfinite(a[f].p+dot(a[f].g,a[f].g))) return 3;
            if(r)
            {
                generated+=a[f].p<0 && ref[f]>=0;
                lost+=a[f].p>=0 && ref[f]<0;
                sq+=(a[f].p-ref[f])*(a[f].p-ref[f]);
            }
            double v=r?a[f].p:ref[f];
            if(fwrite(&v,sizeof(v),1,out)!=1) return 4;
        }
        if(fclose(out)) return 4;
        printf("N %d steps %d G/L %d/%d rms %.7g\n",n,steps,generated,lost,sqrt(sq/(n*n*n)));
        fflush(stdout);
    }
}
