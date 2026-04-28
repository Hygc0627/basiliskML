/**
# Capillary wave: split vs unsplit pressure projection
*/

#ifndef SPLIT_PRESSURE
#define SPLIT_PRESSURE 0
#endif

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "vof.h"
#include "tension.h"
#include "prosperetti.h"

scalar f[], * interfaces = {f};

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

  size (2. [1]);
  Y0 = -L0/2.;
  f.sigma = 1.;
  TOLERANCE = 1e-6 [*];
  mu[] = {0.0182571749236, 0.0182571749236};

  for (N = 16; N <= 128; N *= 2) {
    se = 0., ne = 0;
    run();
  }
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
  se += sq(max - prosperetti[ne][1]);
  ne++;
}

event error (t = end)
  fprintf (stderr, "RESULT capwave %s %g %g\n",
	   scheme_name(), N/L0, sqrt(se/ne)/0.01);
