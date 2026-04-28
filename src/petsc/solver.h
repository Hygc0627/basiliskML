#ifndef BASILISK_PETSC_SOLVER_H
#define BASILISK_PETSC_SOLVER_H

typedef struct {
  int iterations;
  double residual;
} BasiliskPetscSolveInfo;

int basilisk_petsc_solve_csr (int n,
                              const int * ia,
                              const int * ja,
                              const double * a,
                              const double * rhs,
                              double * x,
                              BasiliskPetscSolveInfo * info);

int basilisk_petsc4py_solve_csr (int n,
                                 const int * ia,
                                 const int * ja,
                                 const double * a,
                                 const double * rhs,
                                 double * x,
                                 BasiliskPetscSolveInfo * info);

#endif
