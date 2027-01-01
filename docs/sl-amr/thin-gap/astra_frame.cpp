// Prototype on the non-retraced path in deformation-diagnosis, frame A.
// g++ -O3 -march=native -fopenmp astra_frame.cpp -o astra_frame
// astra_frame N steps rigid|deform prefix
// python3 astra_frame.py N prefix
// Clamped exterior samples for every arm, as in deform_proto.cpp.
// The analytic map composition at the two writes is a diagnostic only.
#define ASTRA_LIBRARY
#include "astra.cpp"
#undef ASTRA_LIBRARY

struct alignas(32) Values
{
    double s[4];
};

struct Wave
{
    double q,g,dq,dg;
    Wave(double x)
    {
        double a=sin(pi*x);
        q=a*a;
        g=sin(2*pi*x);
        dq=pi*g;
        dg=2*pi*cos(2*pi*x);
    }
};

inline V departure(double X,double Y,double u,double v,
    Wave a,Wave b,Wave c,double ds,double co,double si,int n)
{
    // Second-order Taylor displacement for the unrotated flow.
    double r=2*a.q*b.g*c.g, s=-a.g*b.q*c.g, t=-a.g*b.g*c.q;
    double x=u-ds*r+ds*ds*(a.dq*b.g*c.g*r+a.q*b.dg*c.g*s+a.q*b.g*c.dg*t);
    double y=v-ds*s-.5*ds*ds*(a.dg*b.q*c.g*r+a.g*b.dq*c.g*s+a.g*b.q*c.dg*t);
    double z=-ds*t-.5*ds*ds*(a.dg*b.g*c.q*r+a.g*b.dg*c.q*s+a.g*b.g*c.dq*t);
    return {n*(co*x-si*y-X),n*(si*x+co*y-Y),n*z};
}

inline Values interp(const Values* a,V d,int l)
{
    double x[3],y[3],z[3];
    rowWeights(d[0],x);
    rowWeights(d[1],y);
    rowWeights(d[2],z);
    Values p{};
    for(int i=0;i<3;i++) for(int j=0;j<3;j++)
    {
        const Values* row=a+((i-1)*l+j-1)*l;
        double w=x[i]*y[j];
        for(int k=0;k<4;k++)
            p.s[k]+=w*(z[0]*row[-1].s[k]+z[1]*row[0].s[k]+z[2]*row[1].s[k]);
    }
    return p;
}

int main(int argc,char** argv)
{
    if(argc!=5) return 1;
    int n=atoi(argv[1]), l=n+2, steps=atoi(argv[2]);
    bool rigid=std::string(argv[3])=="rigid";
    if(n<4 || n>256 || steps<2 || steps%2 ||
       (!rigid && std::string(argv[3])!="deform")) return 1;
    double h=1./n;
    auto id=[=](int i,int j,int k){return (i*l+j)*l+k;};
    auto coord=[=](int i){return (i-.5)*h;};
    Stencil st;
    int m=0;
    for(int i=-1;i<=1;i++) for(int j=-1;j<=1;j++) for(int k=-1;k<=1;k++)
    {
        V r{double(i),double(j),double(k)};
        if (dot(r,r)) st[m++]={r,1./dot(r,r),id(i,j,k)};
    }
    std::vector<Wave> z;
    for(int k=0;k<l;k++) z.emplace_back(coord(k));
    Field p(l*l*l),q(p);
    std::vector<Values> a(p.size()),b(a.size());
    for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
    {
        int f=id(i,j,k);
        double x=coord(i), y=coord(j), z=coord(k);
        p[f]=profile({x,y,z},false);
        a[f]={{p[f],x,y,z}};
    }
    for(int it=1;it<=steps;it++)
    {
        // Constant continuation of the closest sample, also at edges.
        auto pad=[&](int i,int j,int k)
        {
            auto pin=[=](int x){return std::max(1,std::min(n,x));};
            int f=id(i,j,k),g=id(pin(i),pin(j),pin(k));
            p[f]=p[g];
            a[f]=a[g];
        };
        for(int i=0;i<l;i++) for(int j=0;j<l;j++)
            for(int k:{0,n+1}) {pad(i,j,k);pad(i,k,j);pad(k,i,j);}
        double t=pi*it/steps,t0=pi*(it-1)/steps;
        double ds=rigid ? 0 : 3/pi*(sin(t)-sin(t0));
        double co=cos(2*t0),si=sin(2*t0),ct=cos(2*t),stn=sin(2*t);
        #pragma omp parallel for
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++)
        {
            double X=coord(i)-.5,Y=coord(j)-.5;
            double u=ct*X+stn*Y,v=-stn*X+ct*Y;
            Wave x(u+.5),y(v+.5);
            for(int k=1;k<=n;k++)
            {
                V d=departure(X,Y,u,v,x,y,z[k],ds,co,si,n);
                int f=id(i,j,k);
                b[f]=interp(&a[f],d,l);
                q[f]=step(&p[f],d,st,plain,h);
            }
        }
        p.swap(q);
        a.swap(b);
        if(2*it!=steps && it!=steps) continue;
        // Put both writes in the reference frame for the comparison.
        bool half=2*it==steps;
        std::string file=std::string(argv[4])+(half ? "-half.bin" : "-end.bin");
        FILE* out=std::fopen(file.c_str(),"wbx");
        if(!out) return 2;
        Field data(6*n*n*n);
        #pragma omp parallel for
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++) for(int k=1;k<=n;k++)
        {
            V x{coord(i),coord(j),coord(k)};
            if(half && !rigid) for(int r=0;r<200;r++) x=trace(x,-3/(200*pi),false);
            int f=id(half ? n+1-i : i,half ? n+1-j : j,k);
            int g=((i-1)*n+j-1)*n+k-1;
            data[g]=profile(x,false);
            data[n*n*n+g]=p[f];
            for(int k=0;k<4;k++) data[(2+k)*n*n*n+g]=a[f].s[k];
        }
        if(std::fwrite(data.data(),sizeof(double),data.size(),out)!=data.size()
           || std::fclose(out)) return 3;
        printf("N=%d step=%d %s\n",n,it,file.c_str());
        fflush(stdout);
    }
}
