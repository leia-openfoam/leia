/**
# Rising bubble, 3D and 2D (STATUS.md 11.49 item 90)

The Basilisk arm of the rising-bubble comparison. Uniform multigrid, the box [-0.5, 0.5] x [0, 2] (x [-0.5, 0.5]), y is
the rise direction. The bubble, R = 0.25, starts at rest at y = 0.5. Data (Hysing et al. 2009; Adelsberger et al. 2014):

  case 1 (A in 3D): liquid rho 1000 mu 10, gas rho 100 mu 1,  sigma 24.5, g = 0.98
  case 2 (B in 3D): liquid rho 1000 mu 10, gas rho 1 mu 0.1, sigma 1.96, g = 0.98

  ./risingBubble <case 1|2> <side walls noslip|slip> <N per unit length> <end time> <TOLERANCE> <largest dt, 0 = none>
                 <snapshot interval, 0 = none> <g> [<steps>]

The bottom and the top are no-slip. The solver settings follow Basilisk's own test of this benchmark (src/test/rising.c):
TOLERANCE 1e-4, FILTERED 1 (smoothed density and viscosity jump) in case 2.

Macros: THREED=1 (3D, else 2D), REDUCED=1 (gravity as an interfacial force, reduced.h; else the body force of rising.c),
CONSERVING=1 (navier-stokes/conserving.h, momentum-conserving advection), FILTERED=1.

Ranks: the box holds 1 x 2 x 1 cubes, so Basilisk takes 2 x 8^i ranks in 3D (2, 16, 128) and 2 x 4^i in 2D (2, 8, 32).

Snapshots: the gas fraction 1 - f, the velocity and p of every cell (float32, x fastest, then y, then z), the layout that
workflow/scripts/rising_bubble/bubble_metrics.py builds from the OpenFOAM fields. steps.csv has for every step the gas
volume, the gas-weighted centroid and rise velocity, and the largest velocity component.

Compile (qcc of the image): CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -disable-dimensions -O3 -DTHREED=1 \
  -DREDUCED=1 risingBubble.c -o risingBubble -lm
*/

#if THREED
#include "grid/multigrid3D.h"
#else
#include "grid/multigrid.h"
#endif
#include "navier-stokes/centered.h"
#include "two-phase.h"
#if CONSERVING
#include "navier-stokes/conserving.h"
#endif
#include "tension.h"
#if REDUCED
#include "reduced.h"
#endif

double TEND, DTSNAP = 0., GRAV = 0.98, tsnap = 0., tio = 0.;
int nsnap = 0, NSTEPS = 0;
timer loopTimer;

int main (int argc, char * argv[])
{
  if (argc < 9) {
    fprintf (stderr, "usage: see the header of risingBubble.c\n");
    return 1;
  }
  int c = atoi (argv[1]);
  if (c != 1 && c != 2) return 1;
#if THREED
  dimensions (nx = 1, ny = 2, nz = 1);
#else
  dimensions (nx = 1, ny = 2);
#endif
  size (1.);
#if THREED
  origin (-0.5, 0., -0.5);
#else
  origin (-0.5, 0.);
#endif
  init_grid (atoi (argv[3]));
  TEND = atof (argv[4]);
  TOLERANCE = atof (argv[5]);
  if (atof (argv[6]) > 0.) DT = atof (argv[6]);
  DTSNAP = atof (argv[7]);
  GRAV = atof (argv[8]);
  if (argc > 9) NSTEPS = atoi (argv[9]);

  // f = 1 in the liquid
  rho1 = 1000., mu1 = 10.;
  if (c == 1) rho2 = 100., mu2 = 1., f.sigma = 24.5;
  else        rho2 = 1., mu2 = 0.1, f.sigma = 1.96;

  u.t[bottom] = dirichlet (0.);
  u.t[top]    = dirichlet (0.);
#if THREED
  u.r[bottom] = dirichlet (0.);
  u.r[top]    = dirichlet (0.);
#endif
  if (!strcmp (argv[2], "noslip")) {
    u.t[left]  = dirichlet (0.);
    u.t[right] = dirichlet (0.);
#if THREED
    u.r[left]  = dirichlet (0.);
    u.r[right] = dirichlet (0.);
    u.t[front] = dirichlet (0.);
    u.r[front] = dirichlet (0.);
    u.t[back]  = dirichlet (0.);
    u.r[back]  = dirichlet (0.);
#endif
  }
  else if (strcmp (argv[2], "slip")) return 1;
#if REDUCED
  G.y = -GRAV;
  Z.y = 0.;
#else
  a = new face vector;
#endif
  run();
}

event init (t = 0)
{
  fraction (f, sq(x) + sq(y - 0.5) + sq(z) - sq(0.25));
  if (pid() == 0)
    fprintf (stderr, "ranks %d cells %ld h %.9g N %d dimensions %d %d %d L0 %g\n",
             npe(), (long) grid->tn, L0/N, N, Dimensions.x, Dimensions.y,
#if THREED
             Dimensions.z,
#else
             0,
#endif
             L0);
  loopTimer = timer_start();
}

#if !REDUCED
event acceleration (i++)
{
  face vector av = a;
  foreach_face(y)
    av.y[] -= GRAV;
}
#endif

static void snapshot (void)
{
  long nz = 1;
#if THREED
  nz = N;
#endif
  long n = 2l*N*N*nz;
  float * v = calloc (5*n, sizeof(float));
  foreach (serial) {
    long kz = 0;
#if THREED
    kz = (long)((z - Z0)/Delta);
#endif
    long c = 5*((long)((x - X0)/Delta) + N*((long)((y - Y0)/Delta) + 2l*N*kz));
    v[c] = 1. - f[], v[c+1] = u.x[], v[c+2] = u.y[], v[c+4] = p[];
#if THREED
    v[c+3] = u.z[];
#endif
  }
  MPI_Reduce (pid() ? v : MPI_IN_PLACE, v, 5*n, MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);
  if (pid() == 0) {
    char name[40];
    sprintf (name, "snap_%05d.bin", nsnap);
    FILE * fp = fopen (name, "w");
    fwrite (v, sizeof(float), 5*n, fp);
    fclose (fp);
    fp = fopen ("snap_times.csv", nsnap ? "a" : "w");
    fprintf (fp, "%d,%.12e\n", nsnap, t);
    fclose (fp);
  }
  free (v);
  nsnap++;
}

/**
One line for each step. The snapshots are timed separately and are taken at the first step at or after each multiple of
the interval, so that the output does not change the time step. The upper limit of i keeps the time loop alive. */

event record (i++; i < 100000000)
{
  if (DTSNAP > 0. && t >= tsnap*(1. - 1e-12)) {
    timer tm = timer_start();
    snapshot();
    MPI_Barrier (MPI_COMM_WORLD);
    tio += timer_elapsed (tm);
    while (tsnap <= t*(1. + 1e-12)) tsnap += DTSNAP;
  }
  double V = 0., cx = 0., cy = 0., cz = 0., vy = 0., um = 0.;
  foreach (reduction(+:V) reduction(+:cx) reduction(+:cy) reduction(+:cz) reduction(+:vy) reduction(max:um)) {
    double g = (1. - f[])*dv();
    V += g, cx += g*x, cy += g*y, cz += g*z, vy += g*u.y[];
    double m = 0.;
    foreach_dimension()
      m += sq(u.x[]);
    if (m > um) um = m;
  }
  if (pid() == 0) {
    static FILE * fp = NULL;
    if (!fp) {
      fp = fopen ("steps.csv", "w");
      fprintf (fp, "step,t,dt,volume,cx,cy,cz,riseVelocity,maxU,mgpf,mgu,mgp,wall,io\n");
    }
    fprintf (fp, "%d,%.9e,%.6e,%.12e,%.9e,%.9e,%.9e,%.9e,%.6e,%d,%d,%d,%.4f,%.4f\n", i, t, dt, V, cx/V, cy/V, cz/V, vy/V,
             sqrt(um), mgpf.i, mgu.i, mgp.i, timer_elapsed (loopTimer), tio);
    if (i % 50 == 0) fflush (fp);
  }
  if (t >= TEND*(1. - 1e-12) || (NSTEPS > 0 && i >= NSTEPS)) {
    if (pid() == 0)
      fprintf (stderr, "End steps %d t %.9e loop %.3f s io %.3f s\n", i, t, timer_elapsed (loopTimer), tio);
    return 1;
  }
}
