/**
# Gravity wave: split vs unsplit pressure projection
*/

#ifndef SPLIT_PRESSURE
#define SPLIT_PRESSURE 0
#endif

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "reduced.h"
#include "prosperetti-gravity.h"

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

double se = 0.;
int ne = 0;

static const char * scheme_name()
{
  return pressure_poisson_split ? "split" : "unsplit";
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

  for (N = 16; N <= 128; N *= 2) {
    se = 0., ne = 0;
    run();
  }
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
  se += sq(max - prosperetti[ne][1]);
  ne++;
}

event error (t = end)
  fprintf (stderr, "RESULT gravity %s %g %g\n",
	   scheme_name(), N/L0, sqrt(se/ne)/0.01);
