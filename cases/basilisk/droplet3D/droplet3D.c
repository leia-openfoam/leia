/**
# Water droplet in air, 3D: at rest, translating or oscillating (STATUS.md 11.49 item 88)

The Basilisk arm of the three-solver comparison. SI units, uniform multigrid3D grid, cubic box [0, L0]^3, no
gravity. The physical data are those of the leia cases oscillatingDroplet3D and translatingDroplet3D.

  ./droplet3D <case> <L0> <N> <end time> <TOLERANCE> <largest dt, 0 = none> <snapshot interval, 0 = none> [<steps>]

case: stat (sphere at rest), trans (sphere in a uniform stream of 0.05 m/s along x), osc5, osc10 (spheroid of the
sphere's volume with a long half axis of 1.05 and 1.10 mm along x).

Walls: the default symmetry condition (free slip). trans: inflow at x = 0, outflow with p = 0 at x = L0.

The snapshots hold f, u.x, u.y, u.z, p of every cell (float64, x runs fastest, then y, then z), the same layout that
workflow/scripts/solver_comparison/droplet_metrics.py builds from the OpenFOAM fields. Every error is computed from
them by that script; this file computes none. A snapshot is taken at the first step at or after each multiple of the
interval, so the time step is not changed by the output.

Compile (qcc of the image): CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -disable-dimensions -O3 \
  [-DCONSERVING=1] droplet3D.c -o droplet3D -lm
*/

#include "grid/multigrid3D.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#if CONSERVING
#include "navier-stokes/conserving.h"
#endif
#include "tension.h"

#define RADIUS 1e-3
#define U0 0.05

double AX = RADIUS, AY = RADIUS, XC, YC, TEND, DTSNAP = 0., UIN = 0., tsnap = 0., tio = 0.;
int nsnap = 0, NSTEPS = 0;
bool translating = false;
timer loopTimer;

int main (int argc, char * argv[])
{
  if (argc < 8) {
    fprintf (stderr, "usage: see the header of droplet3D.c\n");
    return 1;
  }
  if (!strcmp (argv[1], "trans")) translating = true, UIN = U0;
  else if (!strcmp (argv[1], "osc5")) AX = 1.05e-3;
  else if (!strcmp (argv[1], "osc10")) AX = 1.1e-3;
  else if (strcmp (argv[1], "stat")) return 1;
  AY = sqrt (cube(RADIUS)/AX);
  size (atof (argv[2]));
  init_grid (atoi (argv[3]));
  TEND = atof (argv[4]);
  TOLERANCE = atof (argv[5]);
  if (atof (argv[6]) > 0.) DT = atof (argv[6]);
  DTSNAP = atof (argv[7]);
  if (argc > 8) NSTEPS = atoi (argv[8]);
  YC = L0/2.;
  XC = translating ? 1.875e-3*L0/4.8e-3 : L0/2.;
  rho1 = 998.2, rho2 = 1.19;
  mu1 = rho1*1e-6, mu2 = rho2*1.53e-5;
  f.sigma = 0.07274;
  if (translating) {
    u.n[left] = dirichlet (U0);
    u.t[left] = dirichlet (0.);
    u.r[left] = dirichlet (0.);
    f[left] = 0.;
    u.n[right] = neumann (0.);
    p[right] = dirichlet (0.);
    pf[right] = dirichlet (0.);
  }
  run();
}

event init (t = 0)
{
  fraction (f, 1. - sq((x - XC)/AX) - sq((y - YC)/AY) - sq((z - YC)/AY));
  foreach()
    u.x[] = UIN;
  if (pid() == 0)
    fprintf (stderr, "ranks %d cells %ld h %.9g R/h %.4f dimensions %d %d %d\n",
             npe(), (long) grid->tn, L0/N, RADIUS*N/L0, Dimensions.x, Dimensions.y, Dimensions.z);
  loopTimer = timer_start();
}

static void snapshot (void)
{
  long n = (long) N*N*N;
  double * v = calloc (5*n, sizeof(double));
  foreach (serial) {
    long c = 5*((long)(x/Delta) + N*((long)(y/Delta) + (long) N*(long)(z/Delta)));
    v[c] = f[], v[c+1] = u.x[], v[c+2] = u.y[], v[c+3] = u.z[], v[c+4] = p[];
  }
  MPI_Reduce (pid() ? v : MPI_IN_PLACE, v, 5*n, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  if (pid() == 0) {
    char name[40];
    sprintf (name, "snap_%05d.bin", nsnap);
    FILE * fp = fopen (name, "w");
    fwrite (v, sizeof(double), 5*n, fp);
    fclose (fp);
    fp = fopen ("snap_times.csv", nsnap ? "a" : "w");
    fprintf (fp, "%d,%.12e\n", nsnap, t);
    fclose (fp);
  }
  free (v);
  nsnap++;
}

/**
One line for each step: the wall clock and the solver iterations. The snapshots are timed separately. The
upper limit of i keeps the time loop alive (events of the form i++ alone do not). */

event record (i++; i < 100000000)
{
  if (DTSNAP > 0. && t >= tsnap*(1. - 1e-12)) {
    timer tm = timer_start();
    snapshot();
    MPI_Barrier (MPI_COMM_WORLD);
    tio += timer_elapsed (tm);
    while (tsnap <= t*(1. + 1e-12)) tsnap += DTSNAP;
  }
  if (pid() == 0) {
    static FILE * fp = NULL;
    if (!fp) {
      fp = fopen ("steps.csv", "w");
      fprintf (fp, "step,t,dt,mgpf,mgu,mgp,wall,io\n");
    }
    fprintf (fp, "%d,%.9e,%.6e,%d,%d,%d,%.4f,%.4f\n", i, t, dt, mgpf.i, mgu.i, mgp.i, timer_elapsed (loopTimer), tio);
    if (i % 50 == 0) fflush (fp);
  }
  if (t >= TEND || (NSTEPS > 0 && i >= NSTEPS)) {
    if (pid() == 0)
      fprintf (stderr, "End steps %d t %.9e loop %.3f s io %.3f s\n", i, t, timer_elapsed (loopTimer), tio);
    return 1;
  }
}
