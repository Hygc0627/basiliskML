/**
# Gravity wave visual comparison: split vs unsplit pressure projection
*/

#ifndef SPLIT_PRESSURE
#define SPLIT_PRESSURE 0
#endif

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "reduced.h"

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

static const double omega0 = 16.032448313657;
static const double t_quarter = 0.09803566777714074;
static const double t_half = 0.19607133555428148;
static const double t_full = 0.39214267110856295;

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

  L0 = 2.;
  Y0 = -L0/2.;
  G.y = 50.;
  rho1 = 1., rho2 = 0.1;
  mu1 = mu2 = 0.0182571749236;
  TOLERANCE = 1e-6 [*];
  N = 128;

  run();
}

event init (t = 0)
{
  fraction (f, y - 0.01*cos (2.*pi*x));
}

event vof (i++, first);

event amplitude (t += 0.00225584983639310905; t <= 1.66481717925811447992)
{
  scalar pos[];
  position (f, pos, {0,1});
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

event snap0 (t = 0)
{
  write_snapshot (t);
}

event snap1 (t = t_quarter)
{
  write_snapshot (t);
}

event snap2 (t = t_half)
{
  write_snapshot (t);
}

event snap3 (t = t_full)
{
  write_snapshot (t);
}
