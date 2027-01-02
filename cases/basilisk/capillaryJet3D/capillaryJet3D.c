/**
# Capillary breakup of a liquid jet, 3D, in Basilisk (the control of cases/capillaryJet3D)

Popinet, J. Comput. Phys. 228 (2009), section 6.5, La = 238.34: a quarter of the jet in the unit box, symmetry at
x = +-1/2, y = -1/2, z = -1/2, outflow with p = 0 at y = 1/2 and z = 1/2. Uniform multigrid3D grid with the cells of our
runs, no adaptation. Shape, start velocity (Rayleigh's mode in the liquid, the decaying mode in the gas, leiaSetJetVelocity)
and physical data are those of cases/capillaryJet3D. Time step: the limit of tension.h and CFL 0.5, as released.

  ./capillaryJet3D <N> <end time in T> <TOLERANCE> [liquidFunction]

liquidFunction: the gas starts with the function of the liquid, I_0(k r) and I_1(k r), as in the paper (u = grad(phi) in the whole domain).
PRE-REGISTERED before its first run (2027-01-02), N = 64, all else equal: if the start velocity of the gas causes the later breakup, the
breakup moves from 12.45 T to 12.20 T or earlier. FALSIFIED if it moves by less than 0.1 T.

QUESTION. Our jet breaks at 13.14, 12.95, 12.85, 12.75 T (quarter, N = 32, 48, 64, 96), the paper (adaptive, up to 2^10 cells) at 12.1 T.
PRE-REGISTERED before the first run (2027-01-02): if the uniform mesh causes the delay, Basilisk at N = 64 breaks between 12.55
and 13.15 T, i.e. within 0.3 T of our run. FALSIFIED if it breaks before 12.4 T: the delay then belongs to our method.
Between 12.4 and 12.55 T: not decided.

Output jet_basilisk.csv every 0.05 T: t/T, r_max, r_min (radius of the circle with the liquid area of a layer of cells, the end planes
by the even parabola (9 R_0 - R_1)/8), connected (every layer has a cell with f > 0.5: the criterion of capillary_jet_table.py, psi < 0 in
a cell centre), volume of the quarter, largest speed.

Compile: CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -disable-dimensions -O3 capillaryJet3D.c -o capillaryJet3D -lm
*/
#include "grid/multigrid3D.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "tension.h"

#define R0 0.2
#define EPS 0.02
#define KW pi

double TS, TENDS, tout = 0.;
bool liquidFunction = false;

static double besselI (int n, double x)
{
  double term = n ? x/2. : 1., sum = term;
  for (int m = 1; m < 60; m++)
    term *= sq(x/2.)/(m*(m + n)), sum += term;
  return sum;
}

static double besselK (int n, double x)   // trapezoidal rule of the integral of exp(-x cosh s) cosh(n s)
{
  double sum = 0.5*exp(-x), ds = 0.01;
  for (double s = ds; s < 12.; s += ds)
    sum += exp(-x*cosh(s))*cosh(n*s);
  return sum*ds;
}

u.n[top] = neumann(0.);
p[top] = dirichlet(0.);
pf[top] = dirichlet(0.);
u.n[front] = neumann(0.);
p[front] = dirichlet(0.);
pf[front] = dirichlet(0.);

int main (int argc, char * argv[])
{
  if (argc < 4) return 1;
  size (1.);
  origin (-0.5, -0.5, -0.5);
  init_grid (atoi (argv[1]));
  TENDS = atof (argv[2]);
  TOLERANCE = atof (argv[3]);
  liquidFunction = argc > 4 && !strcmp (argv[4], "liquidFunction");
  rho1 = 1., rho2 = 1.2/998.;
  mu1 = sqrt (R0/238.34), mu2 = mu1*1.8e-5/1.003e-3;
  f.sigma = 1.;
  TS = sqrt (cube(R0));
  run();
}

event init (t = 0)
{
  fraction (f, R0*(1. + EPS*sin(KW*x)) - sqrt (sq(y + 0.5) + sq(z + 0.5)));
  double a = KW*R0, c = sqrt (besselI(1,a)/besselI(0,a)*a*(1. - a*a)/cube(R0));
  double Bl = EPS*R0*c/besselI(1,a), Bg = EPS*R0*c/besselK(1,a);
  foreach() {
    double yy = y + 0.5, zz = z + 0.5, r = sqrt (yy*yy + zz*zz);
    bool liquid = liquidFunction || r < R0*(1. + EPS*sin(KW*x));
    double us = liquid ? Bl*besselI(0,KW*r)*cos(KW*x) : - Bg*besselK(0,KW*r)*cos(KW*x);
    double ur = liquid ? Bl*besselI(1,KW*r)*sin(KW*x) :   Bg*besselK(1,KW*r)*sin(KW*x);
    u.x[] = us, u.y[] = ur*yy/r, u.z[] = ur*zz/r;
  }
  if (pid() == 0)
    fprintf (stderr, "ranks %d cells %ld nu %.7g Rayleigh*T %.5f liquidFunction %d\n", npe(), (long) grid->tn, mu1, c*TS, liquidFunction);
}

event record (i++; i < 100000000)
{
  if (t/TS >= tout*(1. - 1e-12)) {
    double * A = calloc (2*N, sizeof(double)), vol = 0., um = 0.;
    foreach (serial) {
      int k = (x + 0.5)*N;
      A[k] += f[]*sq(Delta);
      if (f[] > 0.5) A[N + k] += 1.;
      vol += f[]*dv();
      um = max (um, sqrt (sq(u.x[]) + sq(u.y[]) + sq(u.z[])));
    }
    MPI_Allreduce (MPI_IN_PLACE, A, 2*N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (MPI_IN_PLACE, &vol, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (MPI_IN_PLACE, &um, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    double rmax = 0., rmin = HUGE;
    int connected = 1;
    for (int k = 0; k < N; k++) {
      double r = sqrt (4.*A[k]/pi);
      rmax = max (rmax, r), rmin = min (rmin, r);
      if (A[N + k] == 0.) connected = 0;
    }
    double e0 = (9.*sqrt (4.*A[0]/pi) - sqrt (4.*A[1]/pi))/8.;
    double e1 = (9.*sqrt (4.*A[N-1]/pi) - sqrt (4.*A[N-2]/pi))/8.;
    rmax = max (rmax, max (e0, e1)), rmin = min (rmin, min (e0, e1));
    if (pid() == 0) {
      FILE * fp = fopen ("jet_basilisk.csv", i ? "a" : "w");
      if (!i) fprintf (fp, "T_STAR,R_MAX,R_MIN,CONNECTED,VOLUME,MAX_U,STEP,DT\n");
      fprintf (fp, "%.6f,%.9f,%.9f,%d,%.12f,%.6f,%d,%.6e\n", t/TS, rmax, rmin, connected, vol, um, i, dt);
      fclose (fp);
    }
    free (A);
    while (tout <= t/TS*(1. + 1e-12)) tout += 0.05;
  }
  if (t/TS >= TENDS) {
    if (pid() == 0) fprintf (stderr, "End steps %d t/T %.4f\n", i, t/TS);
    return 1;
  }
}
