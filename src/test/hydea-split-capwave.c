/**
# Capillary wave with HyDEA-initialized split pressure Poisson solve

This variant of the built-in capillary-wave two-phase test uses a
192x192 multigrid mesh for compatibility with the HyDEA model. The
split pressure Poisson equation is solved by PETSc CG+ICC, with HyDEA
used only to initialize the pressure vector.
*/

#define BASILISK_USE_PETSC4PY_PROJECT 1
#define BASILISK_USE_PETSC4PY_SPLIT_POISSON 1

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "tension.h"

#ifndef HYDEA_SPLIT_CAPWAVE_STEPS
# define HYDEA_SPLIT_CAPWAVE_STEPS 5
#endif

#ifndef HYDEA_RHO1
# define HYDEA_RHO1 1.
#endif

#ifndef HYDEA_RHO2
# define HYDEA_RHO2 10.
#endif

uf.n[left]   = 0.;
uf.n[right]  = 0.;
uf.n[top]    = 0.;
uf.n[bottom] = 0.;

p[left]   = neumann(0.);
p[right]  = neumann(0.);
p[top]    = neumann(0.);
p[bottom] = neumann(0.);

pf[left]   = neumann(0.);
pf[right]  = neumann(0.);
pf[top]    = neumann(0.);
pf[bottom] = neumann(0.);

int main()
{
  pressure_poisson_split = true;

  dimensions (nx = 3, ny = 3);
  size (2. [1]);
  Y0 = -L0/2.;
  init_grid (192);
  rho1 = HYDEA_RHO1;
  rho2 = HYDEA_RHO2;
  mu1 = mu2 = 0.0182571749236;
  f.sigma = 1.;
  TOLERANCE = 1e-6 [*];
  run();
}

event init (t = 0)
{
  double k = 2., a = 0.01;
  fraction (f, y - a*cos (k*pi*x));
}

event vof (i++, first);

event logfile (i++; i <= HYDEA_SPLIT_CAPWAVE_STEPS)
{
  fprintf (stderr, "HYDEA_SPLIT_CAPWAVE i=%d t=%g mgp.i=%d mgp.resa=%g\n",
           i, t, mgp.i, mgp.resa);
}

#ifdef HYDEA_OUTPUT_FIELDS
event snapshot (i = HYDEA_SPLIT_CAPWAVE_STEPS)
{
  scalar rhof[];
  foreach()
    rhof[] = rho1*f[] + rho2*(1. - f[]);
  boundary ({rhof});

  char name[128];
  sprintf (name, "hydea_capwave_rho%g_%g_i%d_f.matrix",
           rho1, rho2, i);
  output_matrix (f, n = N, linear = true, file = name);
  sprintf (name, "hydea_capwave_rho%g_%g_i%d_rho.matrix",
           rho1, rho2, i);
  output_matrix (rhof, n = N, linear = true, file = name);
  sprintf (name, "hydea_capwave_rho%g_%g_i%d_p.matrix",
           rho1, rho2, i);
  output_matrix (p, n = N, linear = true, file = name);
}
#endif

event stop (i = HYDEA_SPLIT_CAPWAVE_STEPS)
{
  scalar pos[];
  position (f, pos, {0,1 [0]});
  fprintf (stderr, "RESULT hydea_split_capwave N=%d maxpos=%g mgp.i=%d res=%g\n",
           N, statsf(pos).max, mgp.i, mgp.resa);
}
