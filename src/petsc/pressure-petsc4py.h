#ifndef BASILISK_PRESSURE_PETSC4PY_H
#define BASILISK_PRESSURE_PETSC4PY_H

/**
# petsc4py pressure projection backend

Phase 1 backend for the incompressible pressure projection. The
pressure Poisson system is assembled on the Basilisk side and solved
through an embedded Python module using petsc4py. The current
limitations are the same as the C/PETSc backend: serial, uniform
Cartesian/multigrid grids without embedded boundaries. */

#pragma autolink -L$BASILISK/petsc -lbasilisk_petsc4py_bridge -L/home/user/miniconda3/envs/ML4CFD/lib -lpython3.11 -lpthread -ldl -lutil -lm -lpetsc

#include <stdlib.h>
#include <string.h>

#include "petsc/solver.h"

#ifndef PROJECT_SOLVER
# define PROJECT_SOLVER project_petsc4py
#endif

mgstats project_multigrid (face vector uf, scalar p,
                           (const) face vector alpha = unityf,
                           double dt = 1.,
                           int nrelax = 4);

static scalar petsc4py_rowid[];
static bool petsc4py_rowid_ready = false;
static int petsc4py_rowid_nrows = -1;
static int petsc4py_pressure_nrows = 0, petsc4py_pressure_maxnnz = 0;
static int * petsc4py_pressure_ia = NULL, * petsc4py_pressure_ja = NULL;
static double * petsc4py_pressure_av = NULL, * petsc4py_pressure_rhs = NULL;
static double * petsc4py_pressure_solution = NULL;

static void petsc4py_pressure_index_rows (void)
{
  int row = 0;
  foreach (serial)
    petsc4py_rowid[] = row++;
  boundary ({petsc4py_rowid});
  petsc4py_rowid_ready = true;
  petsc4py_rowid_nrows = row;
  petsc4py_rowid.nodump = true;
}

static void petsc4py_pressure_ensure_buffers (int nrows)
{
  int maxnnz = nrows*(2*dimension + 1);
  if (nrows == petsc4py_pressure_nrows && maxnnz == petsc4py_pressure_maxnnz)
    return;

  int * ia = (int *) realloc (petsc4py_pressure_ia, (nrows + 1)*sizeof(int));
  int * ja = (int *) realloc (petsc4py_pressure_ja, maxnnz*sizeof(int));
  double * av = (double *) realloc (petsc4py_pressure_av, maxnnz*sizeof(double));
  double * rhs = (double *) realloc (petsc4py_pressure_rhs, nrows*sizeof(double));
  double * solution = (double *) realloc (petsc4py_pressure_solution, nrows*sizeof(double));
  if (!ia || !ja || !av || !rhs || !solution) {
    fprintf (ferr, "petsc4py pressure backend: allocation failure\n");
    fflush (ferr);
    free (ia), free (ja), free (av), free (rhs), free (solution);
    exit (1);
  }

  petsc4py_pressure_ia = ia;
  petsc4py_pressure_ja = ja;
  petsc4py_pressure_av = av;
  petsc4py_pressure_rhs = rhs;
  petsc4py_pressure_solution = solution;
  petsc4py_pressure_nrows = nrows;
  petsc4py_pressure_maxnnz = maxnnz;
  memset (petsc4py_pressure_solution, 0, nrows*sizeof(double));
}

static void petsc4py_pressure_bc_affine (Point point, Point neighbor, scalar p,
                                         int boundary_id,
                                         double * coeff, double * shift)
{
  double saved = p[];
  p[] = 0.;
  *shift = p.boundary[boundary_id] ?
    p.boundary[boundary_id] (point, neighbor, p, NULL) : 0.;
  p[] = 1.;
  {
    double unit = p.boundary[boundary_id] ?
      p.boundary[boundary_id] (point, neighbor, p, NULL) : 1.;
    *coeff = unit - *shift;
  }
  p[] = saved;
}

static void petsc4py_pressure_add_face (scalar p, Point point, Point neighbor,
                                        scalar rowid, int boundary_id,
                                        bool boundary,
                                        double alpha_face, double invsqDelta,
                                        int row,
                                        int * cols, double * vals,
                                        int * ncols, double * diag, double * rhs)
{
  if (!boundary || p.boundary[boundary_id] == periodic_bc) {
    int col = (int) rowid[neighbor.i - point.i,
                          neighbor.j - point.j
#if dimension > 2
                          , neighbor.k - point.k
#endif
                          ];
    *diag += alpha_face*invsqDelta;
    if (col != row) {
      cols[*ncols] = col;
      vals[*ncols] = - alpha_face*invsqDelta;
      (*ncols)++;
    }
  }
  else {
    double coeff, shift;
    petsc4py_pressure_bc_affine (point, neighbor, p, boundary_id, &coeff, &shift);
    *diag += alpha_face*(1. - coeff)*invsqDelta;
    *rhs  += alpha_face*shift*invsqDelta;
  }
}

trace
mgstats project_petsc4py (face vector uf, scalar p,
                          (const) face vector alpha = unityf,
                          double dt = 1.,
                          int nrelax = 4)
{
  NOT_UNUSED (nrelax);

#if TREE || EMBED || AXI
  fprintf (ferr,
           "petsc4py pressure backend: unsupported grid or geometry; "
           "falling back to Basilisk multigrid projection\n");
  fflush (ferr);
  return project_multigrid (uf, p, alpha, dt, nrelax);
#else
  if (npe() != 1) {
    fprintf (ferr,
             "petsc4py pressure backend: MPI Basilisk runs are not supported in Phase 1; "
             "falling back to Basilisk multigrid projection\n");
    fflush (ferr);
    return project_multigrid (uf, p, alpha, dt, nrelax);
  }

  int nrows = 0;
  foreach (serial)
    nrows++;
  if (!petsc4py_rowid_ready || petsc4py_rowid_nrows != nrows)
    petsc4py_pressure_index_rows();

  petsc4py_pressure_ensure_buffers (nrows);
  memset (petsc4py_pressure_rhs, 0, nrows*sizeof(double));

  int nnz = 0;
  petsc4py_pressure_ia[0] = 0;
  foreach (serial) {
    int row = (int) petsc4py_rowid[];
    int cols[2*dimension + 1];
    double vals[2*dimension + 1];
    int ncols = 0;
    double invsqDelta = 1./sq(Delta);
    double diag = 0.;
    double row_rhs = 0.;

    foreach_dimension()
      row_rhs -= (uf.x[1] - uf.x[])/(dt*Delta);

    Point lower = point, upper = point;
    lower.i--, upper.i++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, left,
                                is_boundary (lower), alpha.x[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, right,
                                is_boundary (upper), alpha.x[1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#if dimension > 1
    lower = upper = point;
    lower.j--, upper.j++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, bottom,
                                is_boundary (lower), alpha.y[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, top,
                                is_boundary (upper), alpha.y[0,1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#endif
#if dimension > 2
    lower = upper = point;
    lower.k--, upper.k++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, back,
                                is_boundary (lower), alpha.z[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, front,
                                is_boundary (upper), alpha.z[0,0,1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#endif

    cols[ncols] = row;
    vals[ncols] = diag;
    ncols++;

    for (int i = 0; i < ncols; i++) {
      petsc4py_pressure_ja[nnz] = cols[i];
      petsc4py_pressure_av[nnz] = vals[i];
      nnz++;
    }
    petsc4py_pressure_ia[row + 1] = nnz;
    petsc4py_pressure_rhs[row] = row_rhs;
  }

  BasiliskPetscSolveInfo info = {0};
  int ierr = basilisk_petsc4py_solve_csr (nrows,
                                          petsc4py_pressure_ia,
                                          petsc4py_pressure_ja,
                                          petsc4py_pressure_av,
                                          petsc4py_pressure_rhs,
                                          petsc4py_pressure_solution,
                                          &info);
  if (ierr) {
    fprintf (ferr,
             "petsc4py pressure backend: solver failed with ierr=%d; "
             "falling back to Basilisk multigrid projection\n", ierr);
    fflush (ferr);
    return project_multigrid (uf, p, alpha, dt, nrelax);
  }

  foreach (serial) {
    int row = (int) petsc4py_rowid[];
    p[] = petsc4py_pressure_solution[row];
  }
  boundary ({p});

  foreach_face()
    uf.x[] -= dt*alpha.x[]*face_gradient_x (p, 0);

  mgstats mgp = {0};
  mgp.i = info.iterations;
  mgp.resa = info.residual;
  mgp.resb = info.residual;
  mgp.nrelax = 0;
  mgp.minlevel = depth();
  return mgp;
#endif
}

trace
mgstats poisson_petsc4py (scalar p, scalar b,
                          (const) face vector alpha = unityf,
                          int nrelax = 4)
{
  NOT_UNUSED (nrelax);

#if TREE || EMBED || AXI
  fprintf (ferr,
           "petsc4py pressure backend: unsupported grid or geometry; "
           "cannot solve split Poisson with petsc4py\n");
  fflush (ferr);
  exit (1);
#else
  if (npe() != 1) {
    fprintf (ferr,
             "petsc4py pressure backend: MPI Basilisk runs are not supported in Phase 1; "
             "cannot solve split Poisson with petsc4py\n");
    fflush (ferr);
    exit (1);
  }

  int nrows = 0;
  foreach (serial)
    nrows++;
  if (!petsc4py_rowid_ready || petsc4py_rowid_nrows != nrows)
    petsc4py_pressure_index_rows();

  petsc4py_pressure_ensure_buffers (nrows);
  memset (petsc4py_pressure_rhs, 0, nrows*sizeof(double));

  int nnz = 0;
  petsc4py_pressure_ia[0] = 0;
  foreach (serial) {
    int row = (int) petsc4py_rowid[];
    int cols[2*dimension + 1];
    double vals[2*dimension + 1];
    int ncols = 0;
    double invsqDelta = 1./sq(Delta);
    double diag = 0.;
    double row_rhs = b[];

    Point lower = point, upper = point;
    lower.i--, upper.i++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, left,
                                is_boundary (lower), alpha.x[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, right,
                                is_boundary (upper), alpha.x[1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#if dimension > 1
    lower = upper = point;
    lower.j--, upper.j++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, bottom,
                                is_boundary (lower), alpha.y[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, top,
                                is_boundary (upper), alpha.y[0,1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#endif
#if dimension > 2
    lower = upper = point;
    lower.k--, upper.k++;
    petsc4py_pressure_add_face (p, point, lower, petsc4py_rowid, back,
                                is_boundary (lower), alpha.z[], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
    petsc4py_pressure_add_face (p, point, upper, petsc4py_rowid, front,
                                is_boundary (upper), alpha.z[0,0,1], invsqDelta,
                                row, cols, vals, &ncols, &diag, &row_rhs);
#endif

    cols[ncols] = row;
    vals[ncols] = diag;
    ncols++;

    for (int i = 0; i < ncols; i++) {
      petsc4py_pressure_ja[nnz] = cols[i];
      petsc4py_pressure_av[nnz] = vals[i];
      nnz++;
    }
    petsc4py_pressure_ia[row + 1] = nnz;
    petsc4py_pressure_rhs[row] = row_rhs;
  }

  BasiliskPetscSolveInfo info = {0};
  int ierr = basilisk_petsc4py_solve_csr (nrows,
                                          petsc4py_pressure_ia,
                                          petsc4py_pressure_ja,
                                          petsc4py_pressure_av,
                                          petsc4py_pressure_rhs,
                                          petsc4py_pressure_solution,
                                          &info);
  if (ierr) {
    fprintf (ferr,
             "petsc4py pressure backend: solver failed with ierr=%d; "
             "cannot solve split Poisson with petsc4py\n", ierr);
    fflush (ferr);
    exit (1);
  }

  foreach (serial) {
    int row = (int) petsc4py_rowid[];
    p[] = petsc4py_pressure_solution[row];
  }
  boundary ({p});

  mgstats mgp = {0};
  mgp.i = info.iterations;
  mgp.resa = info.residual;
  mgp.resb = info.residual;
  mgp.nrelax = 0;
  mgp.minlevel = depth();
  return mgp;
#endif
}

#endif
