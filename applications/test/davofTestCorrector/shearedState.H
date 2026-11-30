/*---------------------------------------------------------------------------*\
    leia :: davof :: davofTestCorrector :: shearedState.H
    (2026-11-30, branch davof-iso-locate; test application only)
-------------------------------------------------------------------------------
Description
    The exact interface of the 3D shear flow of the cases isoShear3D at the
    pseudo-time s = (T/pi) sin(pi t/T) of a run with the period T.

    T1. The flow map. The velocity of the case is u(x, t) = u0(x) cos(pi t/T)
    (davofInitShearFlow3D.C, function shearField; the time factor is applied
    by davofAdvectorFoam), with
        u0 =  sin(2 pi y) sin^2(pi x),
        v0 = -sin(2 pi x) sin^2(pi y),
        w0 =  umax (1 - r/R)^2,   r = sqrt((x - 1/2)^2 + (y - 1/2)^2),
    umax = 1, R = 1/2. The material point that is at x at the pseudo-time s
    was at X0(x; s) at s = 0: dX/ds' = -u0(X), X(0) = x, integrated from 0
    to s with the classical RK4 and steps of at most 0.002 in s.
    The implicit function has the sign convention of the sphere
    implicitFunction of the application (liquid positive):
        psi(x; s) = R_sphere - |X0(x; s) - c|.
    The exact normal is the unit vector of the gradient of psi, the same
    convention as sphereImplicitFunction::grad = origin - p (pointing into
    the liquid), from central differences with the spacing 1e-6.

    T2. The exact volume fraction on axis-aligned hexahedra: see
    computeAlpha below.
\*---------------------------------------------------------------------------*/
#ifndef shearedState_H
#define shearedState_H

#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <vector>
#include <algorithm>
#include <omp.h>

namespace davofShear
{

struct Flow
{
    double cx, cy, cz, R;       // the sphere of the case
    double maxStep = 0.002;     // largest RK4 step in s

    static inline void u0(const double x, const double y, double* u)
    {
        const double pi = 3.14159265358979323846;
        const double sx = std::sin(pi*x), sy = std::sin(pi*y);
        const double r = std::sqrt((x - 0.5)*(x - 0.5) + (y - 0.5)*(y - 0.5));
        const double q = 1 - r/0.5;
        u[0] = std::sin(2*pi*y)*sx*sx;
        u[1] = -std::sin(2*pi*x)*sy*sy;
        u[2] = 1.0*q*q;
    }

    // dX/ds' = sign*u0(X) from 0 to s; sign = -1: the back trace X0(x; s)
    void integrate(const double x[3], const double s, const int sign, double X[3]) const
    {
        X[0] = x[0]; X[1] = x[1]; X[2] = x[2];
        if (s <= 0) return;
        const int n = std::max(1, int(std::ceil(s/maxStep - 1e-12)));
        const double ds = s/n;
        for (int i = 0; i < n; ++i)
        {
            double k1[3], k2[3], k3[3], k4[3];
            u0(X[0], X[1], k1);
            u0(X[0] + 0.5*ds*sign*k1[0], X[1] + 0.5*ds*sign*k1[1], k2);
            u0(X[0] + 0.5*ds*sign*k2[0], X[1] + 0.5*ds*sign*k2[1], k3);
            u0(X[0] + ds*sign*k3[0], X[1] + ds*sign*k3[1], k4);
            // u0 and v0 do not depend on z: only x, y enter the stages
            for (int c = 0; c < 3; ++c)
            {
                X[c] += sign*ds/6.0*(k1[c] + 2*k2[c] + 2*k3[c] + k4[c]);
            }
        }
    }

    double psi(const double x[3], const double s) const
    {
        double X[3];
        integrate(x, s, -1, X);
        const double dx = X[0] - cx, dy = X[1] - cy, dz = X[2] - cz;
        return R - std::sqrt(dx*dx + dy*dy + dz*dz);
    }

    // value, central-difference gradient (spacing 1e-6) of psi
    void gradient(const double x[3], const double s, double g[3], const double e = 1e-6) const
    {
        for (int c = 0; c < 3; ++c)
        {
            double xp[3] = {x[0], x[1], x[2]}, xm[3] = {x[0], x[1], x[2]};
            xp[c] += e; xm[c] -= e;
            g[c] = (psi(xp, s) - psi(xm, s))/(2*e);
        }
    }

    // the exact unit normal (into the liquid) and the first-order distance
    // |psi|/|grad psi| to the exact interface
    void normal(const double x[3], const double s, double n[3], double& dist) const
    {
        double g[3];
        gradient(x, s, g);
        const double m = std::sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
        for (int c = 0; c < 3; ++c) n[c] = g[c]/m;
        dist = std::fabs(psi(x, s))/m;
    }
};

// Fraction of the box with the sides w[3] centred at the origin where
// a.xi <= b (exact: the inclusion-exclusion formula of the cut of a box by a plane)
inline double boxPlaneFraction(const double a[3], const double w[3], const double b)
{
    double ap[3], s = 0, m = 0;
    for (int i = 0; i < 3; ++i) { ap[i] = std::fabs(a[i])*w[i]; m += ap[i]*ap[i]; }
    m = std::sqrt(m);
    if (m == 0) return b >= 0 ? 1.0 : 0.0;
    for (int i = 0; i < 3; ++i) { ap[i] = std::max(ap[i]/m, 1e-6); s += ap[i]; }
    const double c = b/m + 0.5*s;      // the plane in the unit cube [0,1]^3: ap.eta <= c
    if (c <= 0) return 0.0;
    if (c >= s) return 1.0;
    double sum = 0;
    for (int k = 0; k < 8; ++k)
    {
        double d = c, sg = 1;
        for (int i = 0; i < 3; ++i) if (k & (1 << i)) { d -= ap[i]; sg = -sg; }
        if (d > 0) sum += sg*d*d*d;
    }
    const double v = sum/(6.0*ap[0]*ap[1]*ap[2]);
    return std::min(1.0, std::max(0.0, v));
}

// the recursive bisection of one box cell
struct CellIntegrator
{
    const Flow& F;
    double s;
    double lo[3], h[3];
    int Lf;                // leaf division (power of 2): leaf size h/Lf
    int D;                 // depth of the leaves
    int M;                 // lattice points per direction 2 Lf + 1
    std::unordered_map<std::uint64_t, double> cache;
    long nEval = 0;

    CellIntegrator(const Flow& f, double s_, const double lo_[3], const double h_[3], int Lf_)
    : F(f), s(s_), Lf(Lf_)
    {
        for (int c = 0; c < 3; ++c) { lo[c] = lo_[c]; h[c] = h_[c]; }
        D = 0; while ((1 << D) < Lf) ++D;
        M = 2*Lf + 1;
        cache.reserve(1 << 14);
    }

    double sample(int i, int j, int k)
    {
        const std::uint64_t key = std::uint64_t(i) + M*(std::uint64_t(j) + M*std::uint64_t(k));
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
        const double x[3] =
        {
            lo[0] + h[0]*i/(2.0*Lf), lo[1] + h[1]*j/(2.0*Lf), lo[2] + h[2]*k/(2.0*Lf)
        };
        const double v = F.psi(x, s);
        ++nEval;
        cache.emplace(key, v);
        return v;
    }

    // fraction of liquid (psi > 0) of the lattice box [i0, i0+size] x ...
    double rec(int i0, int j0, int k0, int size, int depth)
    {
        const int hs = size/2;
        if (depth >= 2)
        {
            bool pos = false, neg = false;
            for (int a = 0; a <= 2; ++a) for (int b = 0; b <= 2; ++b) for (int c = 0; c <= 2; ++c)
            {
                if (sample(i0 + a*hs, j0 + b*hs, k0 + c*hs) > 0) pos = true; else neg = true;
            }
            if (pos && !neg) return 1.0;
            if (neg && !pos) return 0.0;
        }
        if (depth == D)
        {
            // the leaf with both signs: the plane through the leaf centre with the
            // value and the central-difference gradient of psi there
            const double xc[3] =
            {
                lo[0] + h[0]*(i0 + hs)/(2.0*Lf), lo[1] + h[1]*(j0 + hs)/(2.0*Lf),
                lo[2] + h[2]*(k0 + hs)/(2.0*Lf)
            };
            const double pc = sample(i0 + hs, j0 + hs, k0 + hs);
            double g[3];
            F.gradient(xc, s, g);
            nEval += 6;
            const double a[3] = {-g[0], -g[1], -g[2]};   // psi > 0  <=>  -g.xi < pc
            const double w[3] = {h[0]/Lf, h[1]/Lf, h[2]/Lf};
            return boxPlaneFraction(a, w, pc);
        }
        double sum = 0;
        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) for (int c = 0; c < 2; ++c)
        {
            sum += rec(i0 + a*hs, j0 + b*hs, k0 + c*hs, hs, depth + 1);
        }
        return sum/8.0;
    }

    double alpha() { return rec(0, 0, 0, 2*Lf, 0); }
};

// T2: the exact volume fraction of the sheared sphere on boxes cells
// (lo, h per cell; the face neighbours of the cell by cellNb).
// Candidate cells: both signs among the 5 x 5 x 5 lattice of psi (corners
// included) of the cell, plus the face neighbours of those; every other
// cell is 0 or 1 by the sign of psi at the cell centre (liquid: psi > 0).
// The cells far from the interface skip the lattice test by a screen on the
// local gradient of psi from the cell centres (|psi_c| > 2 g_max half-diagonal).
inline void computeAlpha
(
    const Flow& F, const double s, const int Lf,
    const std::vector<double>& lo, const std::vector<double>& hh,      // 3 per cell
    const std::vector<std::vector<int>>& nb,                           // face neighbours
    const bool noScreen,
    std::vector<double>& alpha,
    long& nNear, long& nCand, long& nCandPlus, long& nEvalTotal
)
{
    const int nC = int(lo.size()/3);
    alpha.assign(nC, 0.0);
    std::vector<double> psic(nC), gloc(nC, 0.0), gmax(nC, 0.0);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < nC; ++i)
    {
        const double x[3] =
        {
            lo[3*i] + 0.5*hh[3*i], lo[3*i + 1] + 0.5*hh[3*i + 1], lo[3*i + 2] + 0.5*hh[3*i + 2]
        };
        psic[i] = F.psi(x, s);
    }
    // local gradient scale: the largest slope among the face neighbours, per axis
    for (int i = 0; i < nC; ++i)
    {
        double sl[3] = {0, 0, 0};
        for (int j : nb[i])
        {
            const double dx = std::fabs(lo[3*j] - lo[3*i]), dy = std::fabs(lo[3*j + 1] - lo[3*i + 1]),
                         dz = std::fabs(lo[3*j + 2] - lo[3*i + 2]);
            const double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            const int ax = (dx > dy && dx > dz) ? 0 : (dy > dz ? 1 : 2);
            sl[ax] = std::max(sl[ax], std::fabs(psic[j] - psic[i])/d);
        }
        gloc[i] = std::sqrt(sl[0]*sl[0] + sl[1]*sl[1] + sl[2]*sl[2]);
    }
    for (int i = 0; i < nC; ++i)
    {
        double m = gloc[i];
        for (int j : nb[i]) m = std::max(m, gloc[j]);
        gmax[i] = m;
    }
    std::vector<char> cand(nC, 0), near(nC, 0), sub(nC, 0);
    nNear = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:nNear)
    for (int i = 0; i < nC; ++i)
    {
        const double hd = 0.5*std::sqrt(hh[3*i]*hh[3*i] + hh[3*i + 1]*hh[3*i + 1] + hh[3*i + 2]*hh[3*i + 2]);
        if (!noScreen && std::fabs(psic[i]) > 2.0*gmax[i]*hd) continue;
        ++nNear;
        near[i] = 1;
        bool pos = false, neg = false;
        for (int a = 0; a <= 4 && !(pos && neg); ++a)
        for (int b = 0; b <= 4 && !(pos && neg); ++b)
        for (int c = 0; c <= 4 && !(pos && neg); ++c)
        {
            const double x[3] = {lo[3*i] + hh[3*i]*a/4.0, lo[3*i + 1] + hh[3*i + 1]*b/4.0, lo[3*i + 2] + hh[3*i + 2]*c/4.0};
            if (F.psi(x, s) > 0) pos = true; else neg = true;
        }
        if (pos && neg) cand[i] = 1;
    }
    nCand = 0; nCandPlus = 0;
    for (int i = 0; i < nC; ++i) if (cand[i]) { ++nCand; sub[i] = 1; for (int j : nb[i]) sub[j] = 1; }
    std::vector<int> list;
    for (int i = 0; i < nC; ++i) if (sub[i]) list.push_back(i);
    nCandPlus = long(list.size());
    for (int i = 0; i < nC; ++i) if (!sub[i]) alpha[i] = psic[i] > 0 ? 1.0 : 0.0;
    long ne = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:ne)
    for (int q = 0; q < int(list.size()); ++q)
    {
        const int i = list[q];
        const double l3[3] = {lo[3*i], lo[3*i + 1], lo[3*i + 2]}, h3[3] = {hh[3*i], hh[3*i + 1], hh[3*i + 2]};
        CellIntegrator ci(F, s, l3, h3, Lf);
        alpha[i] = ci.alpha();
        ne += ci.nEval;
    }
    nEvalTotal = ne;
}

} // End namespace davofShear

#endif
