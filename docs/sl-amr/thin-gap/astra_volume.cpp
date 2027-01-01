// Independent check of liquid volume by transport of quadrature points.
// Build with g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp
// Usage: astra_volume samplesPerDiameter rkSteps prefix N t [N t ...]
// Each file prefix-N.bin holds two N^3 arrays of unsigned 64-bit counts,
// in x-fastest order, at the requested time and after the return.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

constexpr double pi = 3.141592653589793;
using Count = unsigned long long;
struct Target
{
    int n;
    double s;
    std::vector<Count> count;
};

inline void velocity(double x,double y,double z,double& u,double& v,double& w)
{
    double a=sin(pi*x), b=sin(pi*y), c=sin(pi*z);
    double p=sin(2*pi*x), q=sin(2*pi*y), r=sin(2*pi*z);
    u=2*a*a*q*r;
    v=-p*b*b*r;
    w=-p*q*c*c;
}

void advance(double* x,double* y,double* z,int size,double dt)
{
    #pragma omp simd
    for(int k=0;k<size;k++)
    {
        double a,b,c,d,e,f,g,h,i,j,m,n;
        double X=x[k],Y=y[k],Z=z[k];
        velocity(X,Y,Z,a,b,c);
        velocity(X+.5*dt*a,Y+.5*dt*b,Z+.5*dt*c,d,e,f);
        velocity(X+.5*dt*d,Y+.5*dt*e,Z+.5*dt*f,g,h,i);
        velocity(X+dt*g,Y+dt*h,Z+dt*i,j,m,n);
        x[k]=X+dt/6*(a+2*(d+g)+j);
        y[k]=Y+dt/6*(b+2*(e+h)+m);
        z[k]=Z+dt/6*(c+2*(f+i)+n);
    }
}

void sample(Target& r,double* x,double* y,double* z,int size,bool original)
{
    int n=r.n;
    for(int k=0;k<size;k++)
    {
        if(!(0<=x[k] && x[k]<1 && 0<=y[k] && y[k]<1 && 0<=z[k] && z[k]<1))
            std::abort();
        int a=x[k]*n,b=y[k]*n,c=z[k]*n;
        auto id=((original*n+c)*n+b)*n+a;
        #pragma omp atomic update
        ++r.count[id];
    }
}

int main(int argc,char** argv)
{
    if(argc<6 || argc%2) return 2;
    int m=std::atoi(argv[1]), steps=std::atoi(argv[2]);
    if(m<2 || m>1024 || steps<1) return 2;
    std::vector<Target> targets;
    for(int a=4;a<argc;a+=2)
    {
        int n=std::atoi(argv[a]);
        double t=std::atof(argv[a+1]);
        if(n<4 || n>256 || !(1<t && t<2)) return 2;
        targets.push_back({n,3/pi*sin(pi*t/3),std::vector<Count>(2*n*n*n)});
    }
    std::sort(targets.begin(),targets.end(),[](auto& a,auto& b){return a.s<b.s;});
    double dt=targets.front().s/steps;
    Count total=0;
    #pragma omp parallel for schedule(dynamic,8) reduction(+:total)
    for(int row=0;row<m*m;row++)
    {
        // Midpoints in the initial bounding cube. The liquid moves
        // with a divergence-free velocity and all samples retain weight.
        int j=2*(row%m)+1-m,l=2*(row/m)+1-m;
        double x[1024],y[1024],z[1024];
        int size=0;
        for(int i=1-m;i<m;i+=2)
        {
            if(i*i+j*j+l*l>=m*m) continue;
            x[size]=.35+.15*i/m;
            y[size]=.35+.15*j/m;
            z[size]=.35+.15*l/m;
            ++size;
        }
        if(!size) continue;
        total+=size;
        for(auto& r:targets) sample(r,x,y,z,size,true);
        for(int a=0;a<steps;a++) advance(x,y,z,size,dt);
        double s=targets.front().s;
        for(auto& r:targets)
        {
            if(r.s>s) advance(x,y,z,size,r.s-s);
            s=r.s;
            sample(r,x,y,z,size,false);
        }
    }
    std::printf("m=%d steps=%d samples=%llu initial volume ratio=%.10g\n",
                m,steps,total,6.*total/(pi*m*m*m));
    for(auto& r:targets)
    {
        auto path=std::string(argv[3])+"-"+std::to_string(r.n)+".bin";
        FILE* file=std::fopen(path.c_str(),"wbx");
        if(!file || std::fwrite(r.count.data(),sizeof(Count),r.count.size(),file)!=r.count.size()
                 || std::fclose(file)) return 3;
    }
}
