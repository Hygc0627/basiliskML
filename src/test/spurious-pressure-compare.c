/**
# Spurious currents: split vs unsplit pressure projection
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
#define MU sqrt(DIAMETER/LAPLACE)
#define TMAX (sq(DIAMETER)/MU)

int LEVEL;
double LAPLACE;
double DC = 0.;
scalar cn[];

static const char * scheme_name()
{
  return pressure_poisson_split ? "split" : "unsplit";
}

int main()
{
  pressure_poisson_split = SPLIT_PRESSURE;

  DT = HUGE [0];
  TOLERANCE = 1e-6 [*];
  stokes = true;
  c.sigma = 1.;

  LEVEL = 5;
  N = 1 << LEVEL;
  for (LAPLACE = 120; LAPLACE <= 1200; LAPLACE *= 10)
    run();
}

event init (i = 0)
{
  mu[] = {MU, MU};
  fraction (c, sq(DIAMETER/2.) - sq(x) - sq(y));
  foreach()
    cn[] = c[];
}

event logfile (i++; t <= TMAX)
{
  double dc = change (c, cn);
  if (i > 1 && dc < DC)
    return 1;
}

event error (t = end)
{
  double vol = statsf(c).sum;
  double radius = sqrt(4.*vol/pi);

  scalar cref[];
  fraction (cref, sq(DIAMETER/2.) - sq(x) - sq(y));

  double ekmax = 0.;
  scalar un[], ec[], kappa[];
  curvature (c, kappa);
  foreach() {
    un[] = norm(u);
    ec[] = c[] - cref[];
    if (kappa[] != nodata) {
      double ek = fabs (kappa[] - 1./radius);
      if (ek > ekmax)
	ekmax = ek;
    }
  }

  norm ne = normf (ec);
  fprintf (stderr, "RESULT spurious %s %d %g %g %g %g %g %g\n",
	   scheme_name(), LEVEL, LAPLACE,
	   normf(un).max*sqrt(DIAMETER),
	   ne.avg, ne.rms, ne.max, ekmax);
}
