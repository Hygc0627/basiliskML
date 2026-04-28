/**
# Capillary wave visual comparison: split vs unsplit pressure projection
*/

#ifndef SPLIT_PRESSURE
#define SPLIT_PRESSURE 0
#endif

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "vof.h"
#include "tension.h"

scalar f[], * interfaces = {f};

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

static const double omega0 = 11.1366559937;
static const double t_quarter = 0.1410563081802304;
static const double t_half = 0.2821126163604608;
static const double t_full = 0.5642252327209216;

static const char * scheme_name()
{
  return pressure_poisson_split ? "split" : "unsplit";
}

static void write_snapshot (double tnow)
{
  scalar speed[];
  foreach()
    speed[] = norm(u);

  char name[128];
  sprintf (name, "%s-snapshot-%.3f.dat", scheme_name(), tnow);
  FILE * fp = fopen (name, "w");
  output_field ({f, speed}, fp, n = 256, linear = true);
  fclose (fp);

  sprintf (name, "%s-interface-%.3f.dat", scheme_name(), tnow);
  fp = fopen (name, "w");
  output_facets (f, fp);
  fclose (fp);
}

int main()
{
  pressure_poisson_split = SPLIT_PRESSURE;

  size (2. [1]);
  Y0 = -L0/2.;
  f.sigma = 1.;
  TOLERANCE = 1e-6 [*];
  mu[] = {0.0182571749236, 0.0182571749236};
  N = 128;

  run();
}

event init (t = 0)
{
  double k = 2., a = 0.01;
  fraction (f, y - a*cos (k*pi*x));
}

event vof (i++, first);

event amplitude (t += 3.04290519077e-3; t <= 2.2426211256)
{
  scalar pos[];
  position (f, pos, {0,1 [0]});
  double max = statsf(pos).max;

  static FILE * fp = NULL;
  if (!fp) {
    char name[128];
    sprintf (name, "%s-amplitude.dat", scheme_name());
    fp = fopen (name, "w");
  }

  fprintf (fp, "%g %g %g\n", t, omega0*t, max);
  fflush (fp);
}

event snap0 (t = 0) { write_snapshot (t); }
event snap1 (t = t_quarter) { write_snapshot (t); }
event snap2 (t = t_half) { write_snapshot (t); }
event snap3 (t = t_full) { write_snapshot (t); }
