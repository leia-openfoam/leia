// Floating-point test of newtonCellQuadricLocator::footOn before and after the fix of STATUS 11.49 item 95 (copies of both versions).
// 4e6 random inputs with extreme gradients and Hessians, the traps on. Build: g++ -std=c++17 -O2 -fnon-call-exceptions -DOPENFOAM=2606 -DWM_DP
// -DWM_LABEL_SIZE=32 -DNoRepository -I$FOAM_SRC/OpenFOAM/lnInclude -I$FOAM_SRC/OSspecific/POSIX/lnInclude <file> -L$FOAM_LIBBIN -lOpenFOAM -ldl
#include "vector.H"
#include "symmTensor.H"
#include "tensor.H"
#include <fenv.h>
#include <csetjmp>
#include <csignal>
#include <random>
#include <cstdio>
using namespace Foam;
static scalar H0=1; static scalar h(){return H0;}
static bool inBand(scalar l,scalar a,scalar b){return 1+l*a>0&&1+l*b>0;}
bool footOld
(
    const vector& a,
    const scalar ps,
    const vector& g,
    const symmTensor& H,
    vector& d
)
{
    auto value = [&](const vector& x)
    {
        return ps + (g & x) + 0.5*(x & (H & x));
    };

    // the start value: two fixed-point steps
    scalar l = 0;
    d = a;
    for (label k = 0; k < 2; ++k)
    {
        const vector gr(g + (H & d));
        const scalar gr2 = magSqr(gr);
        if (gr2 < VSMALL) { return false; }
        const vector e(d - (value(d)/gr2)*gr);
        const vector grE(g + (H & e));
        l = ((a - e) & grE)/max(magSqr(grE), VSMALL);
        d = a - l*grE;
    }

    // Newton's method for P(d(l)) = 0
    bool converged = false;
    for (label k = 0; k < 20 && !converged; ++k)
    {
        const symmTensor M(symmTensor::I + l*H);
        const scalar D = det(M);
        if (!(D > 1e-3)) { return false; }   // at or beyond the centre of curvature
        const symmTensor Mi(inv(M, D));
        d = Mi & (a - l*g);
        const vector gr(g + (H & d));
        const scalar slope = gr & (Mi & gr);
        if (!(slope > VSMALL)) { return false; }
        const scalar dl = value(d)/slope;
        l += dl;
        converged = mag(dl)*mag(gr) < 1e-14*h();
    }
    if (!converged) { return false; }

    const vector n(g + (H & d));
    const scalar magN = mag(n);
    if (mag(value(d)) >= 1e-10*h()*mag(g)) { return false; }

    // the largest |eigenvalue| of H on the tangent plane, from the trace and
    // the determinant of the 2 x 2 block, without a basis of the plane
    const symmTensor T(symmTensor::I - sqr(n/magN));
    const symmTensor Ht(symm(T & H & T));
    const scalar half = 0.5*tr(Ht);
    const scalar root = Foam::sqrt(max(0.5*magSqr(Ht) - sqr(half), scalar(0)));
    return inBand(l, half - root, half + root);
}


bool footNew
(
    const vector& a,
    const scalar ps,
    const vector& g,
    const symmTensor& H,
    vector& d
)
{
    auto value = [&](const vector& x)
    {
        return ps + (g & x) + 0.5*(x & (H & x));
    };

    // An iterate without a meaning gives no point: a gradient that vanishes
    // against that of the fit (a critical point of P), or an offset of more than
    // 1e10 cells or radii of curvature. No solution is near these limits. They
    // stop the iteration before a product overflows (STATUS 11.49 item 95).
    const scalar minGr2 = 1e-20*magSqr(g);
    const scalar sizeH = mag(H) + mag(g)/h();
    if (!(magSqr(g) > VSMALL)) { return false; }

    // the start value: two fixed-point steps
    scalar l = 0;
    d = a;
    for (label k = 0; k < 2; ++k)
    {
        const vector gr(g + (H & d));
        const scalar gr2 = magSqr(gr);
        if (!(gr2 > minGr2)) { return false; }
        const vector e(d - (value(d)/gr2)*gr);
        const vector grE(g + (H & e));
        if (!(magSqr(grE) > minGr2)) { return false; }
        l = ((a - e) & grE)/magSqr(grE);
        d = a - l*grE;
    }

    // Newton's method for P(d(l)) = 0
    bool converged = false;
    for (label k = 0; k < 20 && !converged; ++k)
    {
        if (!(mag(l)*sizeH < 1e10)) { return false; }
        const symmTensor M(symmTensor::I + l*H);
        const scalar D = det(M);
        if (!(D > 1e-3)) { return false; }   // at or beyond the centre of curvature
        const symmTensor Mi(inv(M, D));
        d = Mi & (a - l*g);
        const vector gr(g + (H & d));
        const scalar slope = gr & (Mi & gr);
        if (!(slope > minGr2)) { return false; }
        const scalar dl = value(d)/slope;
        l += dl;
        converged = mag(dl)*mag(gr) < 1e-14*h();
    }
    if (!converged) { return false; }

    const vector n(g + (H & d));
    const scalar magN = mag(n);
    if (mag(value(d)) >= 1e-10*h()*mag(g) || !(sqr(magN) > minGr2)) { return false; }

    // the largest |eigenvalue| of H on the tangent plane, from the trace and
    // the determinant of the 2 x 2 block, without a basis of the plane
    const symmTensor T(symmTensor::I - sqr(n/magN));
    const symmTensor Ht(symm(T & H & T));
    const scalar half = 0.5*tr(Ht);
    const scalar root = Foam::sqrt(max(0.5*magSqr(Ht) - sqr(half), scalar(0)));
    return inBand(l, half - root, half + root);
}



static sigjmp_buf jb; static void hnd(int){siglongjmp(jb,1);}
int main(){signal(SIGFPE,hnd);feenableexcept(FE_DIVBYZERO|FE_INVALID|FE_OVERFLOW);std::mt19937_64 g(7);std::normal_distribution<double>N;std::uniform_real_distribution<double>U;
long n=4000000,xo=0,xn=0,okO=0,okN=0,dif=0,lost=0;double worst=0;for(long i=0;i<n;++i){H0=(i%2)?1.:1./32;const int kind=i%5;
 double sa=std::pow(10.,kind==4?6*U(g)-3:2*U(g)-1),sh=std::pow(10.,kind==4?20*U(g)-17:4*U(g)-3),sg=std::pow(10.,kind==4?20*U(g)-18:2*U(g)-1);
 vector a(N(g),N(g),N(g));a*=sa*H0;vector gg(N(g),N(g),N(g));gg*=sg;symmTensor H(N(g),N(g),N(g),N(g),N(g),N(g));H*=sg*sh/H0;if(kind==3)H=symmTensor(sg/H0/8,0,0,sg/H0/8,0,sg/H0/8);
 double ps=N(g)*mag(gg)*H0; if(kind==2){a=vector(a.x(),0,0);gg=vector(gg.x(),0,0);}
 vector d1(Zero),d2(Zero);volatile bool o=false,w=false,fo=false;
 if(!sigsetjmp(jb,1)){o=footOld(a,ps,gg,H,d1);}else{++xo;fo=true;feclearexcept(FE_ALL_EXCEPT);feenableexcept(FE_DIVBYZERO|FE_INVALID|FE_OVERFLOW);}
 if(!sigsetjmp(jb,1)){w=footNew(a,ps,gg,H,d2);}else{++xn;feclearexcept(FE_ALL_EXCEPT);feenableexcept(FE_DIVBYZERO|FE_INVALID|FE_OVERFLOW);}
 okO+=o;okN+=w;if(!fo&&o&&!w)++lost;if(!fo&&o!=w)++dif;if(o&&w)worst=std::max(worst,double(mag(d1-d2)));}
printf("inputs %ld | exceptions: before %ld, after %ld | points found: before %ld, after %ld | decisions that changed %ld (points lost %ld) | largest change of a point %.1e\n",n,xo,xn,okO,okN,dif,lost,worst);}
