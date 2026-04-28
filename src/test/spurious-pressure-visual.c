/**
# Spurious currents visual comparison: split vs unsplit pressure projection
*/

#ifndef SPLIT_PRESSURE
#define SPLIT_PRESSURE 0
#endif

#define JACOBI 1

#include "navier-stokes/centered.h"
#include "vof.h"
#include "tension.h"

scalar c[], * interfaces = {c};

#define DIAMETER 0.8
#define LAPLACE 120.
#define MU sqrt(DIAMETER/LAPLACE)

static const double tau_quarter = 0.25;
static const double tau_half = 0.5;
static const double tau_full = 1.0;

static const char * scheme_name()
{
  return pressure_poisson_split ? "split" : "unsplit";
}

static double to_time (double tau)
{
  return tau*sq(DIAMETER)/MU;
}

static void write_snapshot (double tau)
{
  scalar speed[];
  foreach()
    speed[] = norm(u);

  char name[128];
  sprintf (name, "%s-snapshot-%.2f.dat", scheme_name(), tau);
  FILE * fp = fopen (name, "w");
  output_field ({c, speed}, fp, n = 256, linear = true);
  fclose (fp);

  sprintf (name, "%s-interface-%.2f.dat", scheme_name(), tau);
  fp = fopen (name, "w");
  output_facets (c, fp);
  fclose (fp);
}

int main()
{
  pressure_poisson_split = SPLIT_PRESSURE;

  DT = HUGE [0];
  TOLERANCE = 1e-6 [*];
  stokes = true;
  c.sigma = 1.;
  N = 1 << 5;

  mu[] = {MU, MU};

  run();
}

event init (i = 0)
{
  fraction (c, sq(DIAMETER/2.) - sq(x) - sq(y));
}

event logfile (i++; t <= to_time(tau_full))
{
  scalar un[];
  foreach()
    un[] = norm(u);

  static FILE * fp = NULL;
  if (!fp) {
    char name[128];
    sprintf (name, "%s-umax.dat", scheme_name());
    fp = fopen (name, "w");
  }

  fprintf (fp, "%g %g\n", MU*t/sq(DIAMETER), normf(un).max);
  fflush (fp);
}

event snap0 (t = 0) { write_snapshot (0.); }
event snap1 (t = to_time(tau_quarter)) { write_snapshot (tau_quarter); }
event snap2 (t = to_time(tau_half)) { write_snapshot (tau_half); }
event snap3 (t = to_time(tau_full)) { write_snapshot (tau_full); }
